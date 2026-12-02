#include "vela/io/SentaurusTdrWriter.h"

#include <hdf5.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <set>
#include <span>
#include <stdexcept>
#include <string_view>

namespace vela {
namespace {

void check(herr_t status, std::string_view what)
{
    if (status < 0) {
        throw std::runtime_error("HDF5 TDR: " + std::string(what));
    }
}

// Owns an HDF5 identifier while preserving checked close for the completed file.
class Handle {
public:
    Handle(hid_t value, herr_t (*close)(hid_t), std::string_view what)
        : value_(value), close_(close)
    {
        if (value_ < 0) {
            check(-1, what);
        }
    }

    Handle(const Handle&) = delete;
    Handle& operator=(const Handle&) = delete;
    ~Handle() { if (value_ >= 0) close_(value_); }
    operator hid_t() const { return value_; }

    void finish()
    {
        check(close_(value_), "cannot close TDR");
        value_ = -1;
    }

private:
    hid_t value_;
    herr_t (*close_)(hid_t);
};

Handle group(hid_t parent, const std::string& name)
{
    return {H5Gcreate2(parent, name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
            H5Gclose, name};
}

void attribute(hid_t object, const char* name, hid_t fileType, hid_t memType,
               const void* data, hsize_t length = 0)
{
    const Handle space(length ? H5Screate_simple(1, &length, nullptr) : H5Screate(H5S_SCALAR),
                       H5Sclose, name);
    const Handle entry(H5Acreate2(object, name, fileType, space, H5P_DEFAULT, H5P_DEFAULT),
                       H5Aclose, name);
    check(H5Awrite(entry, memType, data), name);
}

std::int32_t count32(std::size_t value)
{
    if (value > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
        throw std::runtime_error("HDF5 TDR: index or count exceeds v16 range");
    }
    return static_cast<std::int32_t>(value);
}

void integer(hid_t object, const char* name, std::int32_t value)
{
    attribute(object, name, H5T_STD_I32LE, H5T_NATIVE_INT32, &value);
}

void wide(hid_t object, const char* name, std::size_t value)
{
    const auto number = static_cast<std::int64_t>(value);
    attribute(object, name, H5T_STD_I64LE, H5T_NATIVE_INT64, &number);
}

void number(hid_t object, const char* name, double value)
{
    attribute(object, name, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, &value);
}

void text(hid_t object, const char* name, const std::string& value)
{
    const Handle type(H5Tcopy(H5T_C_S1), H5Tclose, name);
    check(H5Tset_size(type, std::max<std::size_t>(1, value.size())), name);
    check(H5Tset_strpad(type, H5T_STR_NULLTERM), name);
    attribute(object, name, type, type, value.c_str());
}

void dataset(hid_t parent, const char* name, hid_t fileType, hid_t memType,
             const void* data, hsize_t size)
{
    if (!size) {
        throw std::runtime_error("HDF5 TDR: empty data array");
    }
    const Handle space(H5Screate_simple(1, &size, nullptr), H5Sclose, name);
    const Handle properties(H5Pcreate(H5P_DATASET_CREATE), H5Pclose, name);
    if (size > 64 && H5Zfilter_avail(H5Z_FILTER_DEFLATE) > 0) {
        const auto chunk = std::min<hsize_t>(size, 16384);
        check(H5Pset_chunk(properties, 1, &chunk), name);
        check(H5Pset_deflate(properties, 4), name);
    }
    const Handle entry(H5Dcreate2(parent, name, fileType, space, H5P_DEFAULT, properties,
                                  H5P_DEFAULT), H5Dclose, name);
    check(H5Dwrite(entry, memType, H5S_ALL, H5S_ALL, H5P_DEFAULT, data), name);
}

struct Unit {
    std::string_view input;
    const char* name;
    const char* longName;
    int decimalScale;
    std::array<int, 5> powers; // m, s, kg, A, K
    double significand = 1.0;
};

constexpr Unit units[] = {
    {"um", "um", "micrometer", -6, {1}},
    {"V", "V", "volt", 0, {2, -3, 1, -1}},
    {"cm^-3", "cm^-3", "cm^-3", 6, {-3}},
    {"V/cm", "V*cm^-1", "V*cm^-1", 2, {1, -3, 1, -1}},
    {"A/cm^2", "A*cm^-2", "A*cm^-2", 4, {-2, 0, 0, 1}},
    {"cm^2/(V*s)", "cm^2*V^-1*s^-1", "cm^2*V^-1*s^-1", -4, {0, 2, -1, 1}},
    {"cm/s", "cm*s^-1", "cm*s^-1", -2, {1, -1}},
    {"cm^-3*s^-1", "cm^-3*s^-1", "cm^-3*s^-1", 6, {-3, -1}},
    {"cm^-1", "cm^-1", "cm^-1", 2, {-1}},
    {"1", "1", "dimensionless", 0, {}},
    {"eV", "eV", "electron volt", -19, {2, -2, 1}, 1.6021892},
};

void writeUnit(hid_t object, std::string_view name)
{
    const auto found = std::ranges::find(units, name, &Unit::input);
    if (found == std::end(units)) {
        throw std::runtime_error("HDF5 TDR: unsupported unit '" + std::string(name) + "'");
    }
    const auto& unit = *found;
    std::array<std::int32_t, 15> exponents{unit.decimalScale, 0, 1, 0, 1, 0, 1,
                                         0, 1, 0, 1, 0, 1, 0, 1};
    for (std::size_t i = 0; i < unit.powers.size(); ++i) {
        exponents[1 + 2 * i] = unit.powers[i];
    }
    text(object, "unit:name", unit.name);
    text(object, "unit:long name", unit.longName);
    number(object, "unit:significand", unit.significand);
    attribute(object, "unit:exponent", H5T_STD_I32LE, H5T_NATIVE_INT32,
              exponents.data(), exponents.size());
}

void writeVertices(hid_t geometry, const std::vector<SentaurusTdrVertex>& vertices)
{
    for (const auto& vertex : vertices) {
        if (!std::isfinite(vertex.x) || !std::isfinite(vertex.y)) {
            throw std::runtime_error("HDF5 TDR: non-finite vertex coordinate");
        }
    }
    const Handle fileType(H5Tcreate(H5T_COMPOUND, 2 * sizeof(double)), H5Tclose, "vertex dtype");
    const Handle memType(H5Tcreate(H5T_COMPOUND, sizeof(SentaurusTdrVertex)), H5Tclose, "vertex dtype");
    check(H5Tinsert(fileType, "x", 0, H5T_IEEE_F64LE), "vertex x");
    check(H5Tinsert(fileType, "y", sizeof(double), H5T_IEEE_F64LE), "vertex y");
    check(H5Tinsert(memType, "x", HOFFSET(SentaurusTdrVertex, x), H5T_NATIVE_DOUBLE), "vertex x");
    check(H5Tinsert(memType, "y", HOFFSET(SentaurusTdrVertex, y), H5T_NATIVE_DOUBLE), "vertex y");
    dataset(geometry, "vertex", fileType, memType, vertices.data(), vertices.size());
}

std::size_t writeRegion(hid_t geometry, const SentaurusTdrRegion& region, std::size_t vertices,
                        std::span<const SentaurusTdrRegion> regions)
{
    const auto output = group(geometry, "region_" + std::to_string(region.index));
    text(output, "name", region.name);
    integer(output, "type", static_cast<std::int32_t>(region.type));
    integer(output, "number of parts", 1);
    if (region.type == SentaurusTdrRegionType::Material) {
        text(output, "material", region.material);
        // Match TDX's DF-ISE-to-v16 export. Native source classifications can
        // depend on producer-specific metadata absent from a field snapshot.
        integer(output, "material type", 0);
        integer(output, "is atomistic", 0);
        integer(output, "is multi_lattice", 0);
    } else {
        const std::size_t expected = region.type == SentaurusTdrRegionType::Contact ? 1 : 2;
        if (region.adjacent_regions.size() != expected) {
            throw std::runtime_error("HDF5 TDR: invalid adjacent regions for " + region.name);
        }
        for (std::size_t i = 0; i < expected; ++i) {
            const auto adjacent = region.adjacent_regions[i];
            if (adjacent < 0 || static_cast<std::size_t>(adjacent) >= regions.size() ||
                regions[adjacent].type != SentaurusTdrRegionType::Material) {
                throw std::runtime_error("HDF5 TDR: invalid bulk region for " + region.name);
            }
            integer(output, i == 0 ? "bulk 0" : "bulk 1", adjacent);
        }
    }

    if (region.type == SentaurusTdrRegionType::Material ? region.triangles.empty()
        || !region.edges.empty() || !region.points.empty() : !region.triangles.empty()) {
        throw std::runtime_error("HDF5 TDR: unexpected elements in " + region.name);
    }
    std::vector<std::int32_t> elements;
    std::set<std::size_t> nodes;
    const auto append = [&](std::span<const std::size_t> ids) {
        elements.push_back(count32(ids.size() - 1));
        for (const auto id : ids) {
            if (id >= vertices) {
                throw std::runtime_error("HDF5 TDR: invalid vertex index in " + region.name);
            }
            elements.push_back(count32(id));
            nodes.insert(id);
        }
    };
    for (const auto& triangle : region.triangles) append(triangle);
    for (const auto& edge : region.edges) append(edge);
    for (const auto point : region.points) append(std::span{&point, 1});
    dataset(output, "elements_0", H5T_STD_I32LE, H5T_NATIVE_INT32,
            elements.data(), elements.size());
    const Handle data(H5Dopen2(output, "elements_0", H5P_DEFAULT), H5Dclose, "elements_0");
    text(data, "name", "part_0");
    integer(data, "number of elements",
            count32(region.triangles.size() + region.edges.size() + region.points.size()));
    return nodes.size();
}

void writeField(hid_t state, const SentaurusTdrField& field)
{
    const auto output = group(state, "dataset_" + std::to_string(field.index));
    text(output, "name", field.name);
    text(output, "quantity", field.name);
    integer(output, "region", field.region_index);
    integer(output, "location type", 0); // vertex
    integer(output, "structure type", field.component_count == 2 ? 1 : 0);
    integer(output, "value type", 2); // binary64
    if (field.component_count == 2) {
        integer(output, "number of rows", 2);
    }
    wide(output, "number of values", field.value_count);
    number(output, "conversion factor", 1.0);
    writeUnit(output, field.unit);
    dataset(output, "values", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE,
            field.values.data(), field.values.size());
}

} // namespace

void writeSentaurusHdf5Tdr(const std::string& filename, const SentaurusTdrInventory& snapshot)
{
    if (snapshot.coordinate_unit != "um" || snapshot.vertices.empty() || snapshot.regions.empty() ||
        snapshot.fields.empty()) {
        throw std::runtime_error("HDF5 TDR: expected micrometre vertices, regions and nodal fields");
    }
    Handle file(H5Fcreate(filename.c_str(), H5F_ACC_EXCL, H5P_DEFAULT, H5P_DEFAULT),
                H5Fclose, "cannot create '" + filename + "'");
    {
        const auto collection = group(file, "collection");
        integer(collection, "TDR HDF5 version", 16);
        integer(collection, "number of geometries", 1);
        for (const char* key : {"encryption mode", "number of blobs", "number of geometric column geometries",
                                "number of plots"}) {
            integer(collection, key, 0);
        }
        // The v16 reader expects the producer record even for unencrypted files.
        const auto producer = group(collection, "pi");
        constexpr std::string_view producerInfo = ";1;4;6;Vela sd-sim;HDF5 TDR v16;Vela field snapshot;";
        integer(producer, "size", count32(producerInfo.size()));
        dataset(producer, "data", H5T_STD_I8LE, H5T_NATIVE_INT8,
                producerInfo.data(), producerInfo.size());

        const auto geometry = group(collection, "geometry_0");
        text(geometry, "name", "geometry_0");
        text(geometry, "coordname_0", "X");
        text(geometry, "coordname_1", "Y");
        integer(geometry, "dimension", 2);
        integer(geometry, "type", 1); // mixed element geometry
        integer(geometry, "number of regions", count32(snapshot.regions.size()));
        integer(geometry, "number of states", 1);
        wide(geometry, "number of vertices", snapshot.vertices.size());
        for (const char* key : {"number of atoms", "number of bonds", "number of bonds multi",
                                "number of molecules", "number of molecules multi"}) {
            wide(geometry, key, 0);
        }
        number(geometry, "eta", 0);
        number(geometry, "phi", 0);
        writeUnit(geometry, "um");
        const std::array<double, 3> offset{};
        dataset(geometry, "offset", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, offset.data(), offset.size());
        const auto reference = group(geometry, "reference coordinate system");
        integer(reference, "ncsx_in_rcs", 0);
        integer(reference, "ncsy_in_rcs", 1);
        integer(reference, "ncsz_in_rcs", 2);
        const auto transformation = group(geometry, "transformation");
        integer(transformation, "type", 0);
        const std::array<double, 9> identity{1, 0, 0, 0, 1, 0, 0, 0, 1};
        dataset(transformation, "A", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE,
                identity.data(), identity.size());
        dataset(transformation, "b", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, offset.data(), offset.size());
        writeVertices(geometry, snapshot.vertices);

        std::vector<std::size_t> regionNodes;
        std::set<std::string> names;
        for (const auto& region : snapshot.regions) {
            if (region.index != count32(regionNodes.size()) || region.name.empty() ||
                !names.insert(region.name).second ||
                (region.type != SentaurusTdrRegionType::Material &&
                 region.type != SentaurusTdrRegionType::Contact &&
                 region.type != SentaurusTdrRegionType::Interface)) {
                throw std::runtime_error("HDF5 TDR: invalid region identity");
            }
            regionNodes.push_back(writeRegion(geometry, region, snapshot.vertices.size(), snapshot.regions));
        }

        const auto state = group(geometry, "state_0");
        text(state, "name", "state_0");
        integer(state, "number of datasets", count32(snapshot.fields.size()));
        for (const char* key : {"number of datasets atomistic", "number of geom datasets",
                                "number of geom datasets multi_lattice", "number of overlays",
                                "number of plots", "number of string streams", "number of xy plots"}) {
            integer(state, key, 0);
        }
        std::set<std::pair<int, std::string>> seen;
        for (std::size_t i = 0; i < snapshot.fields.size(); ++i) {
            const auto& field = snapshot.fields[i];
            if (field.index != count32(i) || field.region_index < 0 ||
                static_cast<std::size_t>(field.region_index) >= regionNodes.size() ||
                snapshot.regions[field.region_index].type != SentaurusTdrRegionType::Material ||
                field.location_type != 0 || field.name.empty() ||
                !seen.emplace(field.region_index, field.name).second ||
                field.value_count != regionNodes[field.region_index] ||
                (field.component_count != 1 && field.component_count != 2) ||
                field.values.size() != field.value_count * field.component_count ||
                !std::ranges::all_of(field.values, [](double value) { return std::isfinite(value); })) {
                throw std::runtime_error("HDF5 TDR: invalid nodal dataset " + field.name);
            }
            writeField(state, field);
        }
    }
    file.finish();
}

} // namespace vela
