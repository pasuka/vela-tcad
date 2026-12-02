#include "vela/io/SentaurusTdrReader.h"

#include <zstd.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <map>
#include <set>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace vela {
namespace {

using Bytes = std::span<const char>;
using Ref = std::uint64_t;
using Properties = std::map<std::string, Ref, std::less<>>;

constexpr Ref dataBit = Ref{1} << 63;
constexpr std::size_t maxBytes = 128 * 1024 * 1024;

void require(bool condition, std::string_view message)
{
    if (!condition) {
        throw std::runtime_error("Ogawa TDR: " + std::string(message));
    }
}

template <class UInt>
UInt littleEndian(Bytes bytes, std::size_t offset)
{
    require(offset <= bytes.size() && sizeof(UInt) <= bytes.size() - offset, "truncated integer");
    UInt value = 0;
    for (std::size_t i = 0; i < sizeof(UInt); ++i) {
        value |= static_cast<UInt>(static_cast<unsigned char>(bytes[offset + i])) << (8 * i);
    }
    return value;
}

Ref lookup(const Properties& properties, std::string_view name)
{
    const auto found = properties.find(name);
    if (found == properties.end()) {
        throw std::runtime_error("Ogawa TDR: missing '" + std::string(name) + "'");
    }
    return found->second;
}

struct Object {
    Properties properties;
    Properties children;
};

class OgawaArchive {
public:
    explicit OgawaArchive(const std::string& filename)
    {
        std::ifstream input(filename, std::ios::binary | std::ios::ate);
        const auto size = input.tellg();
        require(size >= 16 && size <= static_cast<std::streamoff>(maxBytes),
                "invalid or unsupported file size (limit 128 MiB)");
        bytes_.resize(static_cast<std::size_t>(size));
        input.seekg(0);
        require(static_cast<bool>(input.read(bytes_.data(), size)), "failed to read archive");
        require(std::string_view(bytes_.data(), 8) == std::string_view("Ogawa\xff\x00\x01", 8),
                "expected a closed Ogawa version 1 archive");
    }

    Object collection() const
    {
        const auto root = group(littleEndian<Ref>(bytes_, 8));
        require(root.size() == 6, "unrecognized archive header");
        const auto metadata = block(root[3]);
        std::string_view entries(metadata.data(), metadata.size());
        bool compressed = false;
        bool unencrypted = false;
        bool knownVersion = false;
        while (!entries.empty()) {
            const auto end = entries.find(';');
            const auto entry = entries.substr(0, end);
            compressed |= entry == "compression_filter=ODC-1";
            unencrypted |= entry == "encryption_filter=none";
            knownVersion |= entry == "version=1.0.0";
            entries.remove_prefix(std::min(entries.size(), entry.size() + 1));
        }
        require(compressed && unencrypted && knownVersion, "expected unencrypted TDR layout 1.0.0 with ODC-1");
        const auto archive = group(root[2]);
        require(archive.size() == 3, "unrecognized archive object");
        return object(archive[1], true);
    }

    std::vector<Ref> group(Ref ref) const
    {
        const auto offset = checkedOffset(ref);
        const Ref count = littleEndian<Ref>(bytes_, offset);
        const auto start = offset + sizeof(Ref);
        require(count <= (bytes_.size() - start) / sizeof(Ref), "group exceeds file");
        std::vector<Ref> children;
        children.reserve(static_cast<std::size_t>(count));
        for (std::size_t i = 0; i < count; ++i) {
            children.push_back(littleEndian<Ref>(bytes_, start + i * sizeof(Ref)));
        }
        return children;
    }

    Ref single(Ref ref) const
    {
        const auto children = group(ref);
        require(children.size() == 1, "expected one property sample");
        return children.front();
    }

    Properties record(Ref ref) const
    {
        const auto children = group(ref);
        require(!children.empty(), "missing property descriptors");
        const auto descriptor = block(children.back());
        Properties result;
        std::size_t index = 0;
        std::size_t cursor = 0;
        while (cursor < descriptor.size()) {
            const auto prefix = littleEndian<std::uint32_t>(descriptor, cursor);
            if (prefix != 0) {
                require(descriptor.size() - cursor >= 5 &&
                        (descriptor[cursor + 1] == '\x1c' || descriptor[cursor + 1] == '\x28') &&
                        descriptor[cursor + 4] == '\x01', "unsupported property descriptor");
            }
            cursor += prefix == 0 ? 4 : 5;
            require(cursor < descriptor.size() && index < children.size() - 1, "truncated property descriptor");
            const auto size = static_cast<unsigned char>(descriptor[cursor++]);
            require(size != 0 && size <= descriptor.size() - cursor, "invalid property name length");
            const auto inserted = result.emplace(std::string(descriptor.data() + cursor, size), children[index++]);
            require(inserted.second, "duplicate property name");
            cursor += size;
        }
        require(index == children.size() - 1, "property names do not match samples");
        return result;
    }

    Object object(Ref ref, bool collection = false) const
    {
        const auto children = group(ref);
        require(children.size() >= (collection ? 3u : 2u), "missing TDR object table");
        auto descriptor = block(children.back());
        std::size_t index = 1;
        if (collection) {
            constexpr std::string_view prefix("\x02\x00\x00\x00pi\x00", 7);
            require(std::string_view(descriptor.data(), descriptor.size()).starts_with(prefix),
                    "unrecognized TDR collection descriptor");
            descriptor = descriptor.subspan(prefix.size());
            ++index;
        }
        Object result{record(children.front()), {}};
        while (!descriptor.empty()) {
            const auto size = littleEndian<std::uint32_t>(descriptor, 0);
            descriptor = descriptor.subspan(4);
            require(size != 0 && size < descriptor.size() && descriptor[size] == '\0' &&
                    index < children.size() - 1, "invalid TDR object name");
            const auto inserted = result.children.emplace(std::string(descriptor.data(), size), children[index++]);
            require(inserted.second, "duplicate TDR object name");
            descriptor = descriptor.subspan(static_cast<std::size_t>(size) + 1);
        }
        require(index == children.size() - 1, "object names do not match samples");
        return result;
    }

    template <class T, class UInt>
    T scalar(const Properties& properties, std::string_view name) const
    {
        const auto bytes = block(single(lookup(properties, name)));
        require(bytes.size() == sizeof(UInt), "scalar has unexpected width");
        return std::bit_cast<T>(littleEndian<UInt>(bytes, 0));
    }

    std::int32_t integer(const Properties& properties, std::string_view name) const
    {
        return scalar<std::int32_t, std::uint32_t>(properties, name);
    }

    std::uint64_t count(const Properties& properties, std::string_view name) const
    {
        return scalar<std::uint64_t, std::uint64_t>(properties, name);
    }

    double number(const Properties& properties, std::string_view name) const
    {
        return scalar<double, std::uint64_t>(properties, name);
    }

    std::string string(const Properties& properties, std::string_view name) const
    {
        const auto bytes = block(single(lookup(properties, name)));
        require(!bytes.empty() && bytes.back() == '\0' &&
                std::find(bytes.begin(), bytes.end() - 1, '\0') == bytes.end() - 1, "invalid string sample");
        return std::string(bytes.data(), bytes.size() - 1);
    }

    std::vector<char> array(Ref ref, std::size_t width) const
    {
        const auto samples = group(ref);
        require(samples.size() == 2 && samples[1] == dataBit, "unsupported array sample layout");
        const auto encoded = block(samples[0]);
        require(encoded.size() >= 12 && littleEndian<std::uint32_t>(encoded, 8) == 0xfd2fb528,
                "unsupported ODC-1 array encoding");
        const auto size = littleEndian<Ref>(encoded, 0);
        require(size <= maxBytes && size % width == 0, "invalid decompressed array size (limit 128 MiB)");
        std::vector<char> data(static_cast<std::size_t>(size));
        const auto payload = encoded.subspan(8);
        const auto written = ZSTD_decompress(data.data(), data.size(), payload.data(), payload.size());
        require(!ZSTD_isError(written) && written == data.size(), "Zstandard array decompression failed");
        return data;
    }

    std::vector<double> numbers(const Properties& properties, std::string_view name, Ref count,
                                std::size_t components = 1) const
    {
        const auto data = array(lookup(properties, name), sizeof(double));
        require(count <= maxBytes / sizeof(double) / components &&
                data.size() / sizeof(double) == count * components, "array size differs from declared count");
        std::vector<double> values;
        values.reserve(data.size() / sizeof(double));
        for (std::size_t offset = 0; offset < data.size(); offset += sizeof(double)) {
            const auto value = std::bit_cast<double>(littleEndian<std::uint64_t>(data, offset));
            require(std::isfinite(value), "non-finite array value");
            values.push_back(value);
        }
        return values;
    }

private:
    std::size_t checkedOffset(Ref ref) const
    {
        require(ref >= 16 && ref <= bytes_.size() - sizeof(Ref), "offset outside file");
        return static_cast<std::size_t>(ref);
    }

    Bytes block(Ref ref) const
    {
        require((ref & dataBit) != 0, "expected a data block");
        const auto offset = checkedOffset(ref & ~dataBit);
        const auto size = littleEndian<Ref>(bytes_, offset);
        const auto start = offset + sizeof(Ref);
        require(size <= bytes_.size() - start, "data block exceeds file");
        return Bytes(bytes_).subspan(start, static_cast<std::size_t>(size));
    }

    std::vector<char> bytes_;
};

std::size_t readElements(const OgawaArchive& archive, const Properties& properties, std::size_t vertexCount,
                         SentaurusTdrRegion& region)
{
    const auto part = archive.record(lookup(properties, "elements_0"));
    const auto count = archive.integer(part, "number of elements");
    require(count >= 0, "invalid element count");
    const auto elements = archive.array(lookup(part, "elements_0"), sizeof(std::uint32_t));
    std::set<std::size_t> nodes;
    std::size_t offset = 0;
    for (int i = 0; i < count; ++i) {
        const auto kind = littleEndian<std::uint32_t>(elements, offset);
        require(kind <= 2, "unsupported element type");
        offset += sizeof(std::uint32_t);
        std::array<std::size_t, 3> connectivity{};
        for (std::size_t j = 0; j <= kind; ++j) {
            const auto node = littleEndian<std::uint32_t>(elements, offset);
            offset += sizeof(std::uint32_t);
            const auto end = connectivity.begin() + j;
            require(node < vertexCount && std::find(connectivity.begin(), end, node) == end,
                    "invalid element connectivity");
            connectivity[j] = node;
            nodes.insert(node);
        }
        if (kind == 2) {
            region.triangles.push_back(connectivity);
        } else if (kind == 1) {
            region.edges.push_back({connectivity[0], connectivity[1]});
        } else {
            region.points.push_back(connectivity[0]);
        }
    }
    require(offset == elements.size(), "element count does not consume connectivity array");
    return nodes.size();
}

} // namespace

SentaurusTdrInventory readOgawaTdr(const std::string& filename)
{
    const OgawaArchive archive(filename);
    const auto collection = archive.collection();
    require(archive.integer(collection.properties, "TDR HDF5 version") == 17 &&
            archive.integer(collection.properties, "number of geometries") == 1,
            "expected Sentaurus TDR version 17 with one geometry");
    const auto geometry = archive.object(lookup(collection.children, "geometry_0"));
    const auto& properties = geometry.properties;
    const auto vertexCount = archive.count(properties, "number of vertices");
    const auto regionCount = archive.integer(properties, "number of regions");
    require(archive.integer(properties, "dimension") == 2 && vertexCount > 0 && regionCount > 0 &&
            static_cast<std::size_t>(regionCount) <= geometry.children.size() &&
            archive.integer(properties, "number of states") == 1, "expected one 2-D geometry and one state");

    SentaurusTdrInventory inventory;
    inventory.coordinate_unit = archive.string(properties, "unit:name");
    require(inventory.coordinate_unit == "um" && archive.number(properties, "unit:significand") == 1.0 &&
            archive.string(properties, "coordname_0") == "X" && archive.string(properties, "coordname_1") == "Y" &&
            archive.number(properties, "eta") == 0.0 && archive.number(properties, "phi") == 0.0 &&
            archive.numbers(properties, "offset", 3) == std::vector<double>{0.0, 0.0, 0.0},
            "unsupported coordinate unit or transform");
    const auto xy = archive.numbers(properties, "vertex", vertexCount, 2);
    inventory.vertices.reserve(static_cast<std::size_t>(vertexCount));
    for (std::size_t i = 0; i < xy.size(); i += 2) {
        inventory.vertices.push_back({xy[i], xy[i + 1]});
    }

    std::vector<std::size_t> regionNodeCounts;
    std::set<std::string> names;
    for (int index = 0; index < regionCount; ++index) {
        const auto ref = lookup(geometry.children, "region_" + std::to_string(index));
        const auto children = archive.group(ref);
        const auto data = children.size() == 1 ? archive.record(children.front()) : archive.object(ref).properties;
        const auto type = archive.integer(data, "type");
        require(type >= 0 && type <= 2 && archive.integer(data, "number of parts") == 1,
                "expected material, contact or interface regions with one part each");
        SentaurusTdrRegion region;
        region.index = index;
        region.type = static_cast<SentaurusTdrRegionType>(type);
        region.name = archive.string(data, "name");
        require(names.insert(region.name).second, "duplicate region name");
        if (data.contains("material")) {
            region.material = archive.string(data, "material");
        }
        if (data.contains("material type")) {
            region.material_type = archive.integer(data, "material type");
        }
        for (const char* name : {"bulk 0", "bulk 1"}) {
            if (data.contains(name)) {
                region.adjacent_regions.push_back(archive.integer(data, name));
            }
        }
        regionNodeCounts.push_back(readElements(archive, data, inventory.vertices.size(), region));
        require(type == 0 ? !region.triangles.empty() :
                region.triangles.empty() && (!region.edges.empty() || !region.points.empty()),
                "unexpected region element layout");
        inventory.regions.push_back(std::move(region));
    }

    const auto state = archive.object(lookup(geometry.children, "state_0"));
    const auto fieldCount = archive.integer(state.properties, "number of datasets");
    require(fieldCount >= 0 && static_cast<std::size_t>(fieldCount) <= state.children.size(),
            "dataset count exceeds state");
    for (int index = 0; index < fieldCount; ++index) {
        const auto data = archive.record(archive.single(lookup(state.children, "dataset_" + std::to_string(index))));
        const auto region = archive.integer(data, "region");
        const auto count = archive.count(data, "number of values");
        const auto location = archive.integer(data, "location type");
        const auto layout = archive.integer(data, "structure type");
        require(region >= 0 && region < regionCount, "dataset has invalid region index");
        require((layout == 0 || layout == 1) && archive.integer(data, "value type") == 2 &&
                archive.number(data, "conversion factor") == 1.0, "unsupported dataset representation");
        const auto type = inventory.regions[region].type;
        require((location == 0 && type == SentaurusTdrRegionType::Material &&
                 (count == vertexCount || count == regionNodeCounts[region])) ||
                (location == 4 && type == SentaurusTdrRegionType::Contact && count == 1 && layout == 0),
                "unsupported dataset location or indexing");
        SentaurusTdrField field;
        field.index = index;
        field.name = archive.string(data, "name");
        field.region_index = region;
        field.location_type = location;
        field.unit = archive.string(data, "unit:name");
        field.component_count = layout == 0 ? 1 : 2;
        field.values = archive.numbers(data, "values", count, field.component_count);
        field.value_count = static_cast<std::size_t>(count);
        inventory.fields.push_back(std::move(field));
    }
    return inventory;
}

} // namespace vela
