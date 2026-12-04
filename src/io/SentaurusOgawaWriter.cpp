#include "SentaurusTdrSnapshot.h"

#include <zstd.h>

#include <bit>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <type_traits>

namespace vela {
namespace {

using Offset = std::uint64_t;
using Bytes = std::vector<char>;

constexpr Offset dataBit = Offset{1} << 63;
constexpr std::size_t maxBytes = 128 * 1024 * 1024;

template <typename T>
void append(Bytes& bytes, T value)
{
    if constexpr (std::is_same_v<T, double>) {
        append(bytes, std::bit_cast<std::uint64_t>(value));
    } else {
        using Unsigned = std::make_unsigned_t<T>;
        const auto bits = static_cast<Unsigned>(value);
        for (std::size_t i = 0; i < sizeof(T); ++i) {
            bytes.push_back(static_cast<char>((bits >> (8 * i)) & 0xff));
        }
    }
}

Bytes stringBytes(std::string_view value)
{
    Bytes bytes(value.begin(), value.end());
    bytes.push_back('\0');
    return bytes;
}

class Archive {
public:
    Archive() : bytes_{'O', 'g', 'a', 'w', 'a', '\xff', '\0', '\1'}
    {
        append(bytes_, Offset{0}); // Ogawa archive root
        append(bytes_, Offset{0}); // TDR object directory
    }

    Offset data(std::span<const char> bytes) { return block(bytes.size(), bytes) | dataBit; }
    Offset data(std::string_view value) { return data(std::span{value.data(), value.size()}); }
    Offset group(std::initializer_list<Offset> children)
    {
        return group(std::span{children.begin(), children.size()});
    }

    Offset group(std::span<const Offset> children)
    {
        Bytes entries;
        for (auto child : children) append(entries, child);
        return block(children.size(), entries);
    }

    void finish(const std::string& filename, Offset collection, std::string_view directory)
    {
        Bytes descriptor;
        appendObjectName(descriptor, "collection");
        // The top-level object has an empty compound property group (offset zero).
        const auto archive = group({Offset{0}, collection, data(descriptor)});
        const auto metadata = data(std::string_view(
            "application=Vela sd-sim;compression_filter=ODC-1;encryption_filter=none;version=1.0.0"));
        Bytes sampling;
        append(sampling, std::uint32_t{1});
        append(sampling, 1.0);
        append(sampling, std::uint32_t{1});
        append(sampling, 0.0);
        const auto root = group({version(0), version(10800), archive, metadata,
                                 data(sampling), data(std::string_view("\x15interpretation=vector"))});
        Bytes pointers;
        append(pointers, root);
        append(pointers, data(directory) & ~dataBit);
        std::ranges::copy(pointers, bytes_.begin() + 8);
        if (std::filesystem::exists(filename)) {
            throw std::runtime_error("Ogawa TDR: output already exists");
        }
        std::ofstream out(filename, std::ios::binary);
        out.write(bytes_.data(), static_cast<std::streamsize>(bytes_.size()));
        out.close();
        if (!out) {
            throw std::runtime_error("Ogawa TDR: cannot write '" + filename + "'");
        }
    }

    static void appendObjectName(Bytes& descriptor, std::string_view name)
    {
        append(descriptor, tdr::count32(name.size()));
        const auto text = stringBytes(name);
        descriptor.insert(descriptor.end(), text.begin(), text.end());
    }

private:
    Offset version(std::int32_t value)
    {
        Bytes bytes;
        append(bytes, value);
        return data(bytes);
    }

    Offset block(Offset count, std::span<const char> bytes)
    {
        const Offset offset = bytes_.size();
        if (offset > maxBytes - sizeof(Offset) || bytes.size() > maxBytes - offset - sizeof(Offset)) {
            throw std::runtime_error("Ogawa TDR: archive exceeds 128 MiB");
        }
        append(bytes_, count);
        bytes_.insert(bytes_.end(), bytes.begin(), bytes.end());
        return offset;
    }

    Bytes bytes_;
};

// Alembic property encoding for the scalar PODs and ODC-1 arrays used by TDR v17.
enum class Pod : unsigned char {
    Compound = 0x00, Boolean = 0x01, Bytes = 0x22, Int = 0x61, IntArray = 0x62,
    Long = 0x81, Double = 0xb1, DoubleArray = 0xb2, Text = 0xc1,
};

class Record {
public:
    explicit Record(Archive& archive) : archive_(archive) {}

    void boolean(std::string_view name, bool value) { scalar(name, Pod::Boolean, std::uint8_t{value}); }
    void integer(std::string_view name, std::int32_t value) { scalar(name, Pod::Int, value); }
    void wide(std::string_view name, std::size_t value) { scalar(name, Pod::Long, Offset{value}); }
    void number(std::string_view name, double value) { scalar(name, Pod::Double, value); }

    void text(std::string_view name, std::string_view value)
    {
        add(name, Pod::Text, archive_.group({archive_.data(stringBytes(value))}));
    }

    template <typename Range>
    void array(std::string_view name, Pod type, const Range& values, unsigned char extent = 0)
    {
        Bytes raw;
        if (values.size() > maxBytes / sizeof(typename Range::value_type)) {
            throw std::runtime_error("Ogawa TDR: array exceeds 128 MiB");
        }
        raw.reserve(values.size() * sizeof(typename Range::value_type));
        for (const auto value : values) append(raw, value);
        Bytes encoded;
        encoded.reserve(8 + ZSTD_compressBound(raw.size()));
        append(encoded, Offset{raw.size()});
        encoded.resize(encoded.capacity());
        const auto size = ZSTD_compress(encoded.data() + 8, encoded.size() - 8,
                                        raw.data(), raw.size(), 3);
        if (ZSTD_isError(size)) {
            throw std::runtime_error("Ogawa TDR: Zstandard compression failed");
        }
        encoded.resize(8 + size);
        add(name, type, archive_.group({archive_.data(encoded), dataBit}), extent);
    }

    void unit(std::string_view name)
    {
        const auto& unit = tdr::findUnit(name);
        text("unit:name", unit.name);
        text("unit:long name", unit.longName);
        number("unit:significand", unit.significand);
        array("unit:exponent", Pod::IntArray, unit.exponents());
    }

    void compound(std::string_view name, Offset value) { add(name, Pod::Compound, value); }

    Offset finish()
    {
        entries_.push_back(archive_.data(descriptor_));
        return archive_.group(entries_);
    }

private:
    template <typename T>
    void scalar(std::string_view name, Pod type, T value)
    {
        Bytes data;
        append(data, value);
        add(name, type, archive_.group({archive_.data(data)}));
    }

    void add(std::string_view name, Pod type, Offset ref, unsigned char extent = 0)
    {
        if (type == Pod::Compound) {
            append(descriptor_, std::uint32_t{0});
        } else {
            const char rank = extent ? '\x28' : '\x1c';
            const char metadata = extent ? '\x10' : '\0';
            const char array = (static_cast<unsigned char>(type) & 3) == 2 ? '\x10' : '\0';
            descriptor_.insert(descriptor_.end(), {static_cast<char>(type), rank, metadata, array, '\1'});
        }
        descriptor_.push_back(static_cast<char>(name.size()));
        descriptor_.insert(descriptor_.end(), name.begin(), name.end());
        entries_.push_back(ref);
    }

    Archive& archive_;
    Bytes descriptor_;
    std::vector<Offset> entries_;
};

class Object {
public:
    explicit Object(Archive& archive) : properties(archive), archive_(archive) {}
    Record properties;

    void child(std::string_view name, Offset ref)
    {
        Archive::appendObjectName(descriptor_, name);
        children_.push_back(ref);
    }

    Offset finish()
    {
        std::vector<Offset> entries{properties.finish()};
        entries.insert(entries.end(), children_.begin(), children_.end());
        if (!descriptor_.empty()) {
            entries.push_back(archive_.data(descriptor_));
        }
        return archive_.group(entries);
    }

private:
    Archive& archive_;
    Bytes descriptor_;
    std::vector<Offset> children_;
};

Offset writeGeometry(Archive& archive, const SentaurusTdrInventory& snapshot,
                     const std::vector<std::vector<std::int32_t>>& elements)
{
    Object geometry(archive);
    auto& p = geometry.properties;
    p.integer("type", 1);
    p.integer("dimension", 2);
    p.text("name", "geometry_0");
    p.wide("number of vertices", snapshot.vertices.size());
    p.integer("number of regions", tdr::count32(snapshot.regions.size()));
    p.integer("number of states", 1);
    p.unit("um");
    p.text("coordname_0", "X");
    p.text("coordname_1", "Y");
    p.number("eta", 0);
    const std::array<double, 3> offset{};
    p.array("offset", Pod::DoubleArray, offset);
    p.number("phi", 0);
    for (const char* key : {"number of atoms", "number of bonds multi", "number of molecules multi",
                            "number of bonds", "number of molecules"}) {
        p.wide(key, 0);
    }
    std::vector<double> xy;
    xy.reserve(2 * snapshot.vertices.size());
    for (const auto& point : snapshot.vertices) {
        xy.push_back(point.x);
        xy.push_back(point.y);
    }
    p.array("vertex", Pod::DoubleArray, xy, 2);

    Object reference(archive);
    reference.properties.integer("ncsx_in_rcs", 0);
    reference.properties.integer("ncsy_in_rcs", 1);
    reference.properties.integer("ncsz_in_rcs", 2);
    reference.properties.boolean("ucs", true);
    geometry.child("reference coordinate system", reference.finish());

    for (const auto& region : snapshot.regions) {
        Object object(archive);
        auto& r = object.properties;
        r.integer("type", static_cast<std::int32_t>(region.type));
        r.text("name", region.name);
        r.integer("number of parts", 1);
        if (region.type == SentaurusTdrRegionType::Material) {
            r.text("material", region.material);
            r.integer("material type", 0);
            r.boolean("is atomistic", false);
            r.boolean("is multi_lattice", false);
        } else {
            r.integer("bulk 0", region.adjacent_regions.front());
            if (region.adjacent_regions.size() == 2) r.integer("bulk 1", region.adjacent_regions.back());
        }
        Record part(archive);
        part.array("elements_0", Pod::IntArray, elements[region.index]);
        part.integer("number of elements", tdr::count32(tdr::elementCount(region)));
        part.text("name", "part_0");
        r.compound("elements_0", part.finish());
        geometry.child("region_" + std::to_string(region.index), object.finish());
    }

    Object state(archive);
    state.properties.text("name", "state_0");
    state.properties.integer("number of datasets", tdr::count32(snapshot.fields.size()));
    for (const char* key : {"number of datasets atomistic", "number of geom datasets",
                            "number of geom datasets multi_lattice", "number of overlays",
                            "number of plots", "number of string streams", "number of xy plots"}) {
        state.properties.integer(key, 0);
    }
    for (const auto& field : snapshot.fields) {
        Object object(archive);
        auto& properties = object.properties;
        properties.integer("location type", 0);
        properties.text("name", field.name);
        properties.text("quantity", field.name);
        properties.wide("number of values", field.value_count);
        properties.integer("structure type", field.component_count == 2 ? 1 : 0);
        properties.integer("value type", 2);
        if (field.component_count == 2) properties.integer("number of rows", 2);
        properties.number("conversion factor", 1.0);
        properties.unit(field.unit);
        properties.integer("region", field.region_index);
        properties.array("values", Pod::DoubleArray, field.values);
        state.child("dataset_" + std::to_string(field.index), object.finish());
    }
    geometry.child("state_0", state.finish());

    Object transformation(archive);
    transformation.properties.integer("type", 0);
    const std::array<double, 9> identity{1, 0, 0, 0, 1, 0, 0, 0, 1};
    transformation.properties.array("A", Pod::DoubleArray, identity);
    transformation.properties.array("b", Pod::DoubleArray, offset);
    geometry.child("transformation", transformation.finish());
    return geometry.finish();
}

// TDR readers use an additional object directory after the Ogawa archive. This
// text archive lists objects in physical order and children by name.
std::string objectDirectory(const SentaurusTdrInventory& snapshot)
{
    struct Entry {
        std::string name;
        std::size_t parent;
        std::map<std::string, std::size_t> children;
    };
    std::vector<Entry> entries{{"/", 0, {}}};
    const auto add = [&](std::size_t parent, const std::string& name) {
        const auto index = entries.size();
        entries[parent].children.emplace(name, index);
        entries.push_back({name, parent, {}});
        return index;
    };

    const auto collection = add(0, "collection");
    add(collection, "pi");
    const auto geometry = add(collection, "geometry_0");
    add(geometry, "reference coordinate system");
    for (const auto& region : snapshot.regions) {
        add(geometry, "region_" + std::to_string(region.index));
    }
    const auto state = add(geometry, "state_0");
    for (const auto& field : snapshot.fields) {
        add(state, "dataset_" + std::to_string(field.index));
    }
    add(geometry, "transformation");

    const auto names = [](std::ostream& stream, std::string_view name) {
        stream << name.size() << ' ' << name << ' ' << name.size() << ' ' << name;
    };
    std::ostringstream directory;
    directory << "22 serialization::archive 18 0 0 0 0 1 0 0 0 0 0 0 0 " << entries.size()
              << " 0 0 0 2 0 0 0 0 -1 1 / 0  0 1 ";
    names(directory, entries[collection].name);
    for (std::size_t i = 1; i < entries.size(); ++i) {
        const auto& entry = entries[i];
        directory << ' ' << entry.children.size() + 1 << " 0 0 " << entry.parent << ' ';
        names(directory, entry.name);
        for (const auto& [name, index] : entry.children) {
            directory << " 0 " << index << ' ';
            names(directory, name);
        }
    }
    return directory.str();
}

} // namespace

void writeSentaurusOgawaTdr(const std::string& filename, const SentaurusTdrInventory& snapshot)
{
    const auto elements = tdr::prepareSnapshot(snapshot);
    Archive archive;
    Object collection(archive);
    collection.properties.integer("TDR HDF5 version", 17);
    collection.properties.integer("last geometry index", -1);
    collection.properties.text("vis version", "0.2.5");
    collection.properties.integer("number of geometries", 1);
    for (const char* key : {"number of blobs", "number of geometric column geometries",
                            "encryption mode", "number of plots"}) {
        collection.properties.integer(key, 0);
    }
    constexpr std::string_view producer = ";1;4;6;Vela sd-sim;Ogawa TDR v17;Vela field snapshot;";
    Object pi(archive);
    pi.properties.integer("size", tdr::count32(producer.size()));
    pi.properties.array("data", Pod::Bytes, producer);
    collection.child("pi", pi.finish());
    collection.child("geometry_0", writeGeometry(archive, snapshot, elements));
    archive.finish(filename, collection.finish(), objectDirectory(snapshot));
}

} // namespace vela
