#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers.hpp>

#include "vela/io/SentaurusTdrReader.h"
#include "vela/io/SentaurusTdrWriter.h"
#include "vela/io/VtuWriter.h"

#include <hdf5.h>
#include <nlohmann/json.hpp>

#include <array>
#include <filesystem>
#include <fstream>
#include <atomic>
#include <chrono>
#include <sstream>
#include <string>
#include <vector>

using namespace vela;

namespace {

std::filesystem::path uniqueTempPath(const std::string& stem, const std::string& extension)
{
    static std::atomic<unsigned int> counter{0};
    const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto id = counter.fetch_add(1, std::memory_order_relaxed);
    return std::filesystem::temp_directory_path() /
        (stem + "_" + std::to_string(now) + "_" + std::to_string(id) + extension);
}

std::filesystem::path uniqueTempDirectory(const std::string& stem)
{
    return uniqueTempPath(stem, "");
}

struct Vertex2D {
    double x;
    double y;
};

struct SyntheticField {
    std::string name;
    std::vector<double> values;
};

void writeStringAttribute(hid_t object, const char* name, const std::string& value)
{
    hid_t type = H5Tcopy(H5T_C_S1);
    H5Tset_size(type, value.size());
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate2(object, name, type, space, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(attr, type, value.data());
    H5Aclose(attr);
    H5Sclose(space);
    H5Tclose(type);
}

void writeIntAttribute(hid_t object, const char* name, int value)
{
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate2(object, name, H5T_NATIVE_INT, space, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(attr, H5T_NATIVE_INT, &value);
    H5Aclose(attr);
    H5Sclose(space);
}

void writeSizeAttribute(hid_t object, const char* name, hsize_t value)
{
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate2(object, name, H5T_NATIVE_HSIZE, space, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(attr, H5T_NATIVE_HSIZE, &value);
    H5Aclose(attr);
    H5Sclose(space);
}

hid_t createGroup(hid_t parent, const char* name)
{
    return H5Gcreate2(parent, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
}

void writeIntDataset(hid_t group, const char* name, const std::vector<int>& values)
{
    hsize_t dims[] = {values.size()};
    hid_t space = H5Screate_simple(1, dims, nullptr);
    hid_t dataset = H5Dcreate2(group, name, H5T_NATIVE_INT, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(dataset, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data());
    H5Dclose(dataset);
    H5Sclose(space);
}

void writeDoubleDatasetWithAttrs(hid_t group,
                                 const char* datasetName,
                                 const std::vector<double>& values,
                                 const std::string& name,
                                 int region,
                                 hsize_t numberOfValues,
                                 const std::string& unit)
{
    hsize_t dims[] = {values.size()};
    hid_t space = H5Screate_simple(1, dims, nullptr);
    hid_t dataset = H5Dcreate2(group, datasetName, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data());
    writeStringAttribute(dataset, "name", name);
    writeIntAttribute(dataset, "region", region);
    writeSizeAttribute(dataset, "number of values", numberOfValues);
    writeStringAttribute(dataset, "unit", unit);
    H5Dclose(dataset);
    H5Sclose(space);
}

std::filesystem::path writeSyntheticTdr(const std::vector<SyntheticField>& dopingFields = {
    {"PhosphorusActiveConcentration", {1.0e17, 2.0e17, 3.0e17, 4.0e17}},
    {"BoronActiveConcentration", {0.0, 0.0, 1.0e16, 1.0e16}},
}, const std::string& coordinateUnit = "um", bool includeInsulatorDoping = false)
{
    const auto path = uniqueTempPath("vela_synthetic_sentaurus", ".tdr");
    std::error_code ec;
    std::filesystem::remove(path, ec);

    hid_t file = H5Fcreate(path.string().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    hid_t collection = createGroup(file, "collection");
    hid_t geometry = createGroup(collection, "geometry_0");
    writeStringAttribute(geometry, "unit:name", coordinateUnit);

    const std::vector<Vertex2D> vertices = {
        {0.0, 0.0},
        {1.0, 0.0},
        {1.0, 1.0},
        {0.0, 1.0},
    };
    hsize_t vertexDims[] = {vertices.size()};
    hid_t vertexSpace = H5Screate_simple(1, vertexDims, nullptr);
    hid_t vertexType = H5Tcreate(H5T_COMPOUND, sizeof(Vertex2D));
    H5Tinsert(vertexType, "x", HOFFSET(Vertex2D, x), H5T_NATIVE_DOUBLE);
    H5Tinsert(vertexType, "y", HOFFSET(Vertex2D, y), H5T_NATIVE_DOUBLE);
    hid_t vertexDataset = H5Dcreate2(geometry, "vertex", vertexType, vertexSpace,
                                     H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(vertexDataset, vertexType, H5S_ALL, H5S_ALL, H5P_DEFAULT, vertices.data());
    H5Dclose(vertexDataset);
    H5Tclose(vertexType);
    H5Sclose(vertexSpace);

    hid_t silicon = createGroup(geometry, "region_0");
    writeStringAttribute(silicon, "name", "Silicon_1");
    writeStringAttribute(silicon, "material", "Silicon");
    writeIntAttribute(silicon, "material type", 1);
    writeIntAttribute(silicon, "type", 0);
    writeSizeAttribute(silicon, "number of elements", 2);
    writeIntDataset(silicon, "elements_0", {2, 0, 1, 2, 2, 0, 2, 3});
    H5Gclose(silicon);

    hid_t drain = createGroup(geometry, "region_1");
    writeStringAttribute(drain, "name", "drain");
    writeIntAttribute(drain, "type", 1);
    writeSizeAttribute(drain, "number of elements", 2);
    writeIntDataset(drain, "elements_0", {1, 1, 2, 1, 2, 3});
    H5Gclose(drain);

    hid_t iface = createGroup(geometry, "region_2");
    writeStringAttribute(iface, "name", "Oxide_1+Silicon_1");
    writeIntAttribute(iface, "type", 2);
    writeSizeAttribute(iface, "number of elements", 3);
    writeIntDataset(iface, "elements_0", {0, 0, 0, 3, 1, 2, 3});
    H5Gclose(iface);

    if (includeInsulatorDoping) {
        hid_t oxide = createGroup(geometry, "region_3");
        writeStringAttribute(oxide, "name", "Oxide_1");
        writeStringAttribute(oxide, "material", "Oxide");
        writeIntAttribute(oxide, "material type", 0);
        writeIntAttribute(oxide, "type", 0);
        writeSizeAttribute(oxide, "number of elements", 2);
        writeIntDataset(oxide, "elements_0", {2, 0, 1, 2, 2, 0, 2, 3});
        H5Gclose(oxide);
    }

    hid_t state = createGroup(geometry, "state_0");
    int datasetIndex = 0;
    for (const auto& field : dopingFields) {
        const std::string datasetName = "dataset_" + std::to_string(datasetIndex++);
        hid_t dataset = createGroup(state, datasetName.c_str());
        writeDoubleDatasetWithAttrs(dataset, "values", field.values, field.name, 0, 4, "cm^-3");
        H5Gclose(dataset);
    }
    if (includeInsulatorDoping) {
        const std::string donorName = "dataset_" + std::to_string(datasetIndex++);
        hid_t donor = createGroup(state, donorName.c_str());
        writeDoubleDatasetWithAttrs(
            donor, "values", {9.0e20, 9.0e20, 9.0e20, 9.0e20},
            "PActive", 3, 4, "cm^-3");
        H5Gclose(donor);
        const std::string acceptorName = "dataset_" + std::to_string(datasetIndex++);
        hid_t acceptor = createGroup(state, acceptorName.c_str());
        writeDoubleDatasetWithAttrs(
            acceptor, "values", {8.0e20, 8.0e20, 8.0e20, 8.0e20},
            "BActive", 3, 4, "cm^-3");
        H5Gclose(acceptor);
    }
    hid_t d2 = createGroup(state, ("dataset_" + std::to_string(datasetIndex++)).c_str());
    writeDoubleDatasetWithAttrs(d2, "values", {0.0, 1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0},
                                "ElectricField", 0, 4, "V*cm^-1");
    H5Gclose(d2);
    hid_t d3 = createGroup(state, ("dataset_" + std::to_string(datasetIndex++)).c_str());
    writeDoubleDatasetWithAttrs(d3, "values", {5.0}, "ContactExternalVoltage", 1, 1, "V");
    H5Gclose(d3);
    hid_t d4 = createGroup(state, ("dataset_" + std::to_string(datasetIndex++)).c_str());
    writeDoubleDatasetWithAttrs(d4, "values", {2.5e-3}, "ContactCurrentFlux", 1, 1, "A");
    H5Gclose(d4);
    hid_t d5 = createGroup(state, ("dataset_" + std::to_string(datasetIndex++)).c_str());
    writeDoubleDatasetWithAttrs(d5, "values", {7.0, 8.0, 9.0}, "MismatchedScalar", 0, 3, "1");
    H5Gclose(d5);
    hid_t d6 = createGroup(state, ("dataset_" + std::to_string(datasetIndex++)).c_str());
    writeIntAttribute(d6, "location type", 3);
    writeDoubleDatasetWithAttrs(d6, "values", {10.0, 20.0, 30.0, 40.0},
                                "CellCurrent", 0, 2, "A*cm^-2");
    H5Gclose(d6);
    H5Gclose(state);

    H5Gclose(geometry);
    H5Gclose(collection);
    H5Fclose(file);
    return path;
}

std::filesystem::path writeSyntheticTwoRegionCompensatedTdr()
{
    const auto path = uniqueTempPath("vela_synthetic_sentaurus_two_region_compensated", ".tdr");
    std::error_code ec;
    std::filesystem::remove(path, ec);

    hid_t file = H5Fcreate(path.string().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    hid_t collection = createGroup(file, "collection");
    hid_t geometry = createGroup(collection, "geometry_0");

    const std::vector<Vertex2D> vertices = {
        {0.0, 0.0},
        {1.0, 0.0},
        {0.0, 1.0},
        {-1.0, 1.0},
        {1.0, 1.0},
    };
    hsize_t vertexDims[] = {vertices.size()};
    hid_t vertexSpace = H5Screate_simple(1, vertexDims, nullptr);
    hid_t vertexType = H5Tcreate(H5T_COMPOUND, sizeof(Vertex2D));
    H5Tinsert(vertexType, "x", HOFFSET(Vertex2D, x), H5T_NATIVE_DOUBLE);
    H5Tinsert(vertexType, "y", HOFFSET(Vertex2D, y), H5T_NATIVE_DOUBLE);
    hid_t vertexDataset = H5Dcreate2(geometry, "vertex", vertexType, vertexSpace,
                                     H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(vertexDataset, vertexType, H5S_ALL, H5S_ALL, H5P_DEFAULT, vertices.data());
    H5Dclose(vertexDataset);
    H5Tclose(vertexType);
    H5Sclose(vertexSpace);

    hid_t nregion = createGroup(geometry, "region_0");
    writeStringAttribute(nregion, "name", "NRegion");
    writeStringAttribute(nregion, "material", "Silicon");
    writeIntAttribute(nregion, "type", 0);
    writeSizeAttribute(nregion, "number of elements", 2);
    writeIntDataset(nregion, "elements_0", {2, 0, 1, 2, 2, 0, 2, 4});
    H5Gclose(nregion);

    hid_t pregion = createGroup(geometry, "region_1");
    writeStringAttribute(pregion, "name", "PRegion");
    writeStringAttribute(pregion, "material", "Silicon");
    writeIntAttribute(pregion, "type", 0);
    writeSizeAttribute(pregion, "number of elements", 1);
    writeIntDataset(pregion, "elements_0", {2, 0, 2, 3});
    H5Gclose(pregion);

    hid_t state = createGroup(geometry, "state_0");
    hid_t d0 = createGroup(state, "dataset_0");
    writeDoubleDatasetWithAttrs(d0, "values", {1.0e17, 1.0e17, 1.0e17, 1.0e17},
                                "PhosphorusActiveConcentration", 0, 4, "cm^-3");
    H5Gclose(d0);
    hid_t d1 = createGroup(state, "dataset_1");
    writeDoubleDatasetWithAttrs(d1, "values", {1.0e17, 1.0e17, 1.0e17},
                                "BoronActiveConcentration", 1, 3, "cm^-3");
    H5Gclose(d1);
    H5Gclose(state);

    H5Gclose(geometry);
    H5Gclose(collection);
    H5Fclose(file);
    return path;
}

std::filesystem::path writeSyntheticTwoRegionAmbiguousCompensatedTdr()
{
    const auto path = uniqueTempPath("vela_synthetic_sentaurus_two_region_ambiguous_compensated", ".tdr");
    std::error_code ec;
    std::filesystem::remove(path, ec);

    hid_t file = H5Fcreate(path.string().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    hid_t collection = createGroup(file, "collection");
    hid_t geometry = createGroup(collection, "geometry_0");

    const std::vector<Vertex2D> vertices = {
        {0.0, 0.0},
        {1.0, 0.0},
        {0.0, 1.0},
        {-1.0, 1.0},
        {1.0, 1.0},
    };
    hsize_t vertexDims[] = {vertices.size()};
    hid_t vertexSpace = H5Screate_simple(1, vertexDims, nullptr);
    hid_t vertexType = H5Tcreate(H5T_COMPOUND, sizeof(Vertex2D));
    H5Tinsert(vertexType, "x", HOFFSET(Vertex2D, x), H5T_NATIVE_DOUBLE);
    H5Tinsert(vertexType, "y", HOFFSET(Vertex2D, y), H5T_NATIVE_DOUBLE);
    hid_t vertexDataset = H5Dcreate2(geometry, "vertex", vertexType, vertexSpace,
                                     H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(vertexDataset, vertexType, H5S_ALL, H5S_ALL, H5P_DEFAULT, vertices.data());
    H5Dclose(vertexDataset);
    H5Tclose(vertexType);
    H5Sclose(vertexSpace);

    hid_t nregion = createGroup(geometry, "region_0");
    writeStringAttribute(nregion, "name", "NRegion");
    writeStringAttribute(nregion, "material", "Silicon");
    writeIntAttribute(nregion, "type", 0);
    writeSizeAttribute(nregion, "number of elements", 2);
    writeIntDataset(nregion, "elements_0", {2, 0, 1, 2, 2, 0, 2, 4});
    H5Gclose(nregion);

    hid_t pregion = createGroup(geometry, "region_1");
    writeStringAttribute(pregion, "name", "PRegion");
    writeStringAttribute(pregion, "material", "Silicon");
    writeIntAttribute(pregion, "type", 0);
    writeSizeAttribute(pregion, "number of elements", 1);
    writeIntDataset(pregion, "elements_0", {2, 0, 2, 3});
    H5Gclose(pregion);

    hid_t state = createGroup(geometry, "state_0");
    hid_t d0 = createGroup(state, "dataset_0");
    writeDoubleDatasetWithAttrs(d0, "values", {1.0e17, 1.0e17, 1.0e17, 0.0},
                                "DopingConcentration", 0, 4, "cm^-3");
    H5Gclose(d0);
    hid_t d1 = createGroup(state, "dataset_1");
    writeDoubleDatasetWithAttrs(d1, "values", {-1.0e17, -1.0e17, -1.0e17},
                                "DopingConcentration", 1, 3, "cm^-3");
    H5Gclose(d1);
    hid_t d2 = createGroup(state, "dataset_2");
    writeDoubleDatasetWithAttrs(d2, "values", {1.0e17, 1.0e17, 1.0e17, 0.0},
                                "PhosphorusActiveConcentration", 0, 4, "cm^-3");
    H5Gclose(d2);
    hid_t d3 = createGroup(state, "dataset_3");
    writeDoubleDatasetWithAttrs(d3, "values", {1.0e17, 1.0e17, 1.0e17},
                                "BoronActiveConcentration", 1, 3, "cm^-3");
    H5Gclose(d3);
    H5Gclose(state);

    H5Gclose(geometry);
    H5Gclose(collection);
    H5Fclose(file);
    return path;
}

std::filesystem::path writeSyntheticPermutedVertexFieldTdr()
{
    const auto path = uniqueTempPath("vela_synthetic_sentaurus_permuted_vertex_field", ".tdr");
    std::error_code ec;
    std::filesystem::remove(path, ec);

    hid_t file = H5Fcreate(path.string().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    hid_t collection = createGroup(file, "collection");
    hid_t geometry = createGroup(collection, "geometry_0");

    const std::vector<Vertex2D> vertices = {
        {0.0, 0.0},
        {1.0, 0.0},
        {0.0, 1.0},
        {1.0, 1.0},
    };
    hsize_t vertexDims[] = {vertices.size()};
    hid_t vertexSpace = H5Screate_simple(1, vertexDims, nullptr);
    hid_t vertexType = H5Tcreate(H5T_COMPOUND, sizeof(Vertex2D));
    H5Tinsert(vertexType, "x", HOFFSET(Vertex2D, x), H5T_NATIVE_DOUBLE);
    H5Tinsert(vertexType, "y", HOFFSET(Vertex2D, y), H5T_NATIVE_DOUBLE);
    hid_t vertexDataset = H5Dcreate2(geometry, "vertex", vertexType, vertexSpace,
                                     H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(vertexDataset, vertexType, H5S_ALL, H5S_ALL, H5P_DEFAULT, vertices.data());
    H5Dclose(vertexDataset);
    H5Tclose(vertexType);
    H5Sclose(vertexSpace);

    hid_t silicon = createGroup(geometry, "region_0");
    writeStringAttribute(silicon, "name", "Silicon_1");
    writeStringAttribute(silicon, "material", "Silicon");
    writeIntAttribute(silicon, "type", 0);
    writeSizeAttribute(silicon, "number of elements", 2);
    writeIntDataset(silicon, "elements_0", {2, 2, 0, 1, 2, 2, 3, 0});
    H5Gclose(silicon);

    hid_t state = createGroup(geometry, "state_0");
    hid_t d0 = createGroup(state, "dataset_0");
    writeDoubleDatasetWithAttrs(d0, "values", {10.0, 20.0, 30.0, 40.0},
                                "ElectricField", 0, 4, "V*cm^-1");
    H5Gclose(d0);
    H5Gclose(state);

    H5Gclose(geometry);
    H5Gclose(collection);
    H5Fclose(file);
    return path;
}

std::filesystem::path writeSyntheticPermutedPartialRegionFieldTdr()
{
    const auto path = uniqueTempPath(
        "vela_synthetic_sentaurus_permuted_partial_region_field", ".tdr");
    std::error_code ec;
    std::filesystem::remove(path, ec);

    hid_t file = H5Fcreate(path.string().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    hid_t collection = createGroup(file, "collection");
    hid_t geometry = createGroup(collection, "geometry_0");

    const std::vector<Vertex2D> vertices = {
        {-1.0, -1.0},
        {0.0, 0.0},
        {1.0, 0.0},
        {0.0, 1.0},
        {1.0, 1.0},
    };
    hsize_t vertexDims[] = {vertices.size()};
    hid_t vertexSpace = H5Screate_simple(1, vertexDims, nullptr);
    hid_t vertexType = H5Tcreate(H5T_COMPOUND, sizeof(Vertex2D));
    H5Tinsert(vertexType, "x", HOFFSET(Vertex2D, x), H5T_NATIVE_DOUBLE);
    H5Tinsert(vertexType, "y", HOFFSET(Vertex2D, y), H5T_NATIVE_DOUBLE);
    hid_t vertexDataset = H5Dcreate2(geometry, "vertex", vertexType, vertexSpace,
                                     H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(vertexDataset, vertexType, H5S_ALL, H5S_ALL, H5P_DEFAULT, vertices.data());
    H5Dclose(vertexDataset);
    H5Tclose(vertexType);
    H5Sclose(vertexSpace);

    hid_t silicon = createGroup(geometry, "region_0");
    writeStringAttribute(silicon, "name", "Silicon_1");
    writeStringAttribute(silicon, "material", "Silicon");
    writeIntAttribute(silicon, "type", 0);
    writeSizeAttribute(silicon, "number of elements", 2);
    // First-occurrence order is 3,1,2,4; Sentaurus nodal values below follow
    // ascending global vertex ids 1,2,3,4.
    writeIntDataset(silicon, "elements_0", {2, 3, 1, 2, 2, 3, 4, 1});
    H5Gclose(silicon);

    hid_t state = createGroup(geometry, "state_0");
    hid_t dataset = createGroup(state, "dataset_0");
    writeDoubleDatasetWithAttrs(dataset, "values", {10.0, 20.0, 30.0, 40.0},
                                "ElectrostaticPotential", 0, 4, "V");
    H5Gclose(dataset);
    H5Gclose(state);

    H5Gclose(geometry);
    H5Gclose(collection);
    H5Fclose(file);
    return path;
}

std::string readFile(const std::filesystem::path& path)
{
    std::ifstream input(path);
    return std::string(std::istreambuf_iterator<char>(input), {});
}

std::vector<std::vector<std::string>> readCsvRows(const std::filesystem::path& path)
{
    std::vector<std::vector<std::string>> rows;
    std::ifstream input(path);
    std::string line;
    bool first = true;
    while (std::getline(input, line)) {
        if (first) {
            first = false;
            continue;
        }
        if (line.empty()) {
            continue;
        }
        std::vector<std::string> cells;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, ',')) {
            cells.push_back(cell);
        }
        rows.push_back(std::move(cells));
    }
    return rows;
}

std::filesystem::path exportSyntheticDopingCsv(const std::vector<SyntheticField>& dopingFields,
                                               const std::filesystem::path& outDir)
{
    const auto path = writeSyntheticTdr(dopingFields);
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string());
    return outDir / "doping.csv";
}

} // namespace

TEST_CASE("SentaurusTdrReader reads mesh regions contacts and state datasets", "[sentaurus][tdr]")
{
    const auto path = writeSyntheticTdr();

    SentaurusTdrReader reader;
    const SentaurusTdrInventory inventory = reader.readInventory(path.string());

    REQUIRE(inventory.vertices.size() == 4);
    REQUIRE(inventory.coordinate_unit == "um");
    REQUIRE(inventory.regions.size() == 3);
    REQUIRE(inventory.fields.size() == 7);

    const auto& silicon = inventory.regions.at(0);
    REQUIRE(silicon.name == "Silicon_1");
    REQUIRE(silicon.material == "Silicon");
    REQUIRE(silicon.type == SentaurusTdrRegionType::Material);
    REQUIRE(silicon.triangles.size() == 2);
    REQUIRE(silicon.triangles.at(0) == std::array<std::size_t, 3>{0, 1, 2});

    const auto& contact = inventory.regions.at(1);
    REQUIRE(contact.type == SentaurusTdrRegionType::Contact);
    REQUIRE(contact.edges.size() == 2);

    const auto& interface = inventory.regions.at(2);
    REQUIRE(interface.type == SentaurusTdrRegionType::Interface);
    REQUIRE(interface.edges.size() == 1);
    REQUIRE(interface.points.size() == 2);

    const auto* electricField = inventory.findField("ElectricField", 0);
    REQUIRE(electricField != nullptr);
    REQUIRE(electricField->component_count == 2);
    REQUIRE(electricField->values.size() == 8);

    const auto* cellCurrent = inventory.findField("CellCurrent", 0);
    REQUIRE(cellCurrent != nullptr);
    REQUIRE(cellCurrent->location_type == 3);
    REQUIRE(cellCurrent->component_count == 2);
    REQUIRE(cellCurrent->value_count == 2);

    const auto* contactVoltage = inventory.findField("ContactExternalVoltage", 1);
    REQUIRE(contactVoltage != nullptr);
    REQUIRE(contactVoltage->values.at(0) == Catch::Approx(5.0));
}

TEST_CASE("SentaurusTdrReader converts explicit centimeter coordinates to micrometers",
          "[sentaurus][tdr][units]")
{
    const auto path = writeSyntheticTdr({}, "cm");
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_cm_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string());

    const auto rows = readCsvRows(outDir / "nodes.csv");
    REQUIRE(rows.size() == 4);
    REQUIRE(std::stod(rows[1][1]) == Catch::Approx(1.0e4));
    REQUIRE(std::stod(rows[2][2]) == Catch::Approx(1.0e4));
    const auto metadata = nlohmann::json::parse(readFile(outDir / "metadata.json"));
    REQUIRE(metadata["source_coordinate_unit"] == "cm");
    REQUIRE(metadata["export_coordinate_unit"] == "um");
    REQUIRE(metadata["coordinate_scale_to_um"].get<double>() == Catch::Approx(1.0e4));
}

TEST_CASE("SentaurusTdrReader qualifies a complete device input contract",
          "[sentaurus][tdr][qualification]")
{
    const auto path = writeSyntheticTdr({
        {"PActive", {1.0e17, 2.0e17, 3.0e17, 4.0e17}},
        {"AsActive", {5.0e16, 6.0e16, 7.0e16, 8.0e16}},
        {"BActive", {1.0e16, 2.0e16, 3.0e16, 4.0e16}},
    }, "cm");
    SentaurusTdrReader reader;
    const auto inventory = reader.readInventory(path.string());
    SentaurusTdrQualificationContract contract;
    contract.requiredContactNames = {"drain"};
    contract.allowedMaterials = {"Silicon"};
    contract.semiconductorMaterials = {"Silicon"};
    contract.acceptedCoordinateUnits = {"cm", "um"};
    contract.acceptedDopingUnits = {"cm^-3"};

    const auto report = reader.qualify(inventory, contract);

    REQUIRE(report.passed);
    REQUIRE(report.checks.size() == 6);
    for (const auto& check : report.checks) {
        REQUIRE(check.passed);
    }
}

TEST_CASE("SentaurusTdrReader qualification fails closed on missing contacts and doping",
          "[sentaurus][tdr][qualification]")
{
    const auto path = writeSyntheticTdr({
        {"PActive", {1.0e17, 2.0e17, 3.0e17, 4.0e17}},
    }, "cm");
    SentaurusTdrReader reader;
    const auto inventory = reader.readInventory(path.string());
    SentaurusTdrQualificationContract contract;
    contract.requiredContactNames = {"source", "drain", "gate", "substrate"};
    contract.allowedMaterials = {"Silicon"};
    contract.semiconductorMaterials = {"Silicon"};
    contract.acceptedCoordinateUnits = {"cm"};
    contract.acceptedDopingUnits = {"cm^-3"};

    const auto report = reader.qualify(inventory, contract);

    REQUIRE_FALSE(report.passed);
    const auto failed = [&](const std::string& code) {
        return std::any_of(report.checks.begin(), report.checks.end(), [&](const auto& check) {
            return check.code == code && !check.passed;
        });
    };
    REQUIRE(failed("geometry.contacts"));
    REQUIRE(failed("doping.coverage"));
}

TEST_CASE("SentaurusTdrReader imports short active names only from semiconductor regions",
          "[sentaurus][tdr][doping]")
{
    const auto path = writeSyntheticTdr({
        {"PActive", {1.0e17, 2.0e17, 3.0e17, 4.0e17}},
        {"AsActive", {5.0e16, 6.0e16, 7.0e16, 8.0e16}},
        {"BActive", {1.0e16, 2.0e16, 3.0e16, 4.0e16}},
    }, "um", true);
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_short_active_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string());

    const auto rows = readCsvRows(outDir / "doping.csv");
    REQUIRE(rows.size() == 4);
    REQUIRE(std::stod(rows[0][1]) == Catch::Approx(1.5e17));
    REQUIRE(std::stod(rows[0][2]) == Catch::Approx(1.0e16));
    REQUIRE(std::stod(rows[3][1]) == Catch::Approx(4.8e17));
    REQUIRE(std::stod(rows[3][2]) == Catch::Approx(4.0e16));
}

TEST_CASE("SentaurusTdrReader exports neutral reference TCAD CSV files", "[sentaurus][tdr]")
{
    const auto path = writeSyntheticTdr();
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string());

    REQUIRE(std::filesystem::is_regular_file(outDir / "nodes.csv"));
    REQUIRE(std::filesystem::is_regular_file(outDir / "elements.csv"));
    REQUIRE(std::filesystem::is_regular_file(outDir / "contacts.csv"));
    REQUIRE(std::filesystem::is_regular_file(outDir / "doping.csv"));
    REQUIRE(std::filesystem::is_regular_file(outDir / "fields" / "ElectricField_region0.csv"));
    REQUIRE(std::filesystem::is_regular_file(
        outDir / "fields" / "CellCurrent_region0_cells.csv"));
    REQUIRE(std::filesystem::is_regular_file(outDir / "metadata.json"));
    REQUIRE(std::filesystem::is_regular_file(outDir / "field_manifest.json"));

    const std::string contacts = readFile(outDir / "contacts.csv");
    REQUIRE(contacts.find("drain,1;2;3,1-2;2-3,Silicon_1") != std::string::npos);

    const auto dopingRows = readCsvRows(outDir / "doping.csv");
    REQUIRE(dopingRows.size() == 4);
    REQUIRE(dopingRows[0].size() == 3);
    REQUIRE(dopingRows[3].size() == 3);
    REQUIRE(std::stod(dopingRows[0][0]) == Catch::Approx(0.0));
    REQUIRE(std::stod(dopingRows[0][1]) == Catch::Approx(1.0e17));
    REQUIRE(std::stod(dopingRows[0][2]) == Catch::Approx(0.0));
    REQUIRE(std::stod(dopingRows[3][0]) == Catch::Approx(3.0));
    REQUIRE(std::stod(dopingRows[3][1]) == Catch::Approx(4.0e17));
    REQUIRE(std::stod(dopingRows[3][2]) == Catch::Approx(1.0e16));

    const auto dopingMetadata = nlohmann::json::parse(readFile(outDir / "doping_metadata.json"));
    REQUIRE(dopingMetadata["compensated_nodes"]["count"].get<int>() == 0);

    const std::string metadata = readFile(outDir / "metadata.json");
    REQUIRE(metadata.find("\"vertex_count\": 4") != std::string::npos);
    REQUIRE(metadata.find("\"dataset_count\": 7") != std::string::npos);

    const auto manifest = nlohmann::json::parse(readFile(outDir / "field_manifest.json"));
    REQUIRE(manifest["fields"].size() == 7);
    const auto electric = std::find_if(
        manifest["fields"].begin(), manifest["fields"].end(),
        [](const nlohmann::json& field) {
            return field["name"] == "ElectricField";
        });
    REQUIRE(electric != manifest["fields"].end());
    REQUIRE((*electric)["unit"] == "V*cm^-1");
    REQUIRE((*electric)["components"] == 2);
    REQUIRE((*electric)["global_node_mapping"] == "global_vertex_order");
    REQUIRE((*electric)["mapping_status"] == "complete");

    const auto mismatch = std::find_if(
        manifest["fields"].begin(), manifest["fields"].end(),
        [](const nlohmann::json& field) {
            return field["name"] == "MismatchedScalar";
        });
    REQUIRE(mismatch != manifest["fields"].end());
    REQUIRE((*mismatch)["mapping_status"] == "partial");
    REQUIRE((*mismatch)["warnings"][0].get<std::string>().find("value_count 3 does not match region node count 4")
            != std::string::npos);

    const auto cellCurrent = std::find_if(
        manifest["fields"].begin(), manifest["fields"].end(),
        [](const nlohmann::json& field) {
            return field["name"] == "CellCurrent";
        });
    REQUIRE(cellCurrent != manifest["fields"].end());
    REQUIRE((*cellCurrent)["location_type"] == 3);
    REQUIRE((*cellCurrent)["support_kind"] == "cell");
    REQUIRE((*cellCurrent)["global_node_mapping"] == "region_cell_order");
    REQUIRE((*cellCurrent)["mapping_status"] == "complete");
    REQUIRE((*cellCurrent)["csv_file"] == "CellCurrent_region0_cells.csv");

    const auto cellRows =
        readCsvRows(outDir / "fields" / "CellCurrent_region0_cells.csv");
    REQUIRE(cellRows.size() == 2);
    REQUIRE(cellRows[0][0] == "0");
    REQUIRE(std::stod(cellRows[0][1]) == Catch::Approx(10.0));
    REQUIRE(std::stod(cellRows[0][2]) == Catch::Approx(20.0));
    REQUIRE(cellRows[1][0] == "1");
    REQUIRE(std::stod(cellRows[1][1]) == Catch::Approx(30.0));
    REQUIRE(std::stod(cellRows[1][2]) == Catch::Approx(40.0));
}

TEST_CASE("SentaurusTdrReader explicitly converts SProcess centimetre geometry to micrometres",
          "[sentaurus][tdr]")
{
    const auto path = writeSyntheticTdr();
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_export_cm");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrReader reader;
    SentaurusTdrExportOptions options;
    options.coordinateUnit = "cm";
    reader.exportNeutral(path.string(), outDir.string(), options);

    const auto rows = readCsvRows(outDir / "nodes.csv");
    REQUIRE(rows.size() == 4);
    REQUIRE(std::stod(rows[1][1]) == Catch::Approx(1.0e4));
    REQUIRE(std::stod(rows[2][2]) == Catch::Approx(1.0e4));
    const auto metadata = nlohmann::json::parse(readFile(outDir / "metadata.json"));
    REQUIRE(metadata["source_coordinate_unit"] == "cm");
    REQUIRE(metadata["exported_coordinate_unit"] == "um");
    REQUIRE(metadata["coordinate_to_um_scale"].get<double>() == Catch::Approx(1.0e4));
}

TEST_CASE("SentaurusTdrReader preserves small scalar field differences in CSV export",
          "[sentaurus][tdr]")
{
    const double qf0 = 0.08801770000038178;
    const double qf1 = qf0 + 1.0e-12;
    const auto path = writeSyntheticTdr({
        {"eQuasiFermiPotential", {qf0, qf1, qf0, qf1}},
    });
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_precision_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string());

    const auto rows = readCsvRows(outDir / "fields" / "eQuasiFermiPotential_region0.csv");
    REQUIRE(rows.size() == 4);
    REQUIRE(std::stod(rows[0][1]) == Catch::Approx(qf0).margin(1.0e-17));
    REQUIRE(std::stod(rows[1][1]) == Catch::Approx(qf1).margin(1.0e-17));
    REQUIRE(std::stod(rows[1][1]) - std::stod(rows[0][1]) ==
            Catch::Approx(1.0e-12).epsilon(1.0e-5));
}

TEST_CASE("SentaurusTdrReader exports full vertex fields in global vertex order", "[sentaurus][tdr]")
{
    const auto path = writeSyntheticPermutedVertexFieldTdr();
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_permuted_vertex_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string());

    const auto rows = readCsvRows(outDir / "fields" / "ElectricField_region0.csv");
    REQUIRE(rows.size() == 4);
    REQUIRE(rows[0][0] == "0");
    REQUIRE(std::stod(rows[0][1]) == Catch::Approx(10.0));
    REQUIRE(rows[1][0] == "1");
    REQUIRE(std::stod(rows[1][1]) == Catch::Approx(20.0));
    REQUIRE(rows[2][0] == "2");
    REQUIRE(std::stod(rows[2][1]) == Catch::Approx(30.0));
    REQUIRE(rows[3][0] == "3");
    REQUIRE(std::stod(rows[3][1]) == Catch::Approx(40.0));

    const auto manifest = nlohmann::json::parse(readFile(outDir / "field_manifest.json"));
    REQUIRE(manifest["fields"][0]["global_node_mapping"] == "global_vertex_order");
    REQUIRE(manifest["fields"][0]["mapping_status"] == "complete");
}

TEST_CASE("SentaurusTdrReader exports partial-region fields in ascending global vertex order",
          "[sentaurus][tdr][region-node-order]")
{
    const auto path = writeSyntheticPermutedPartialRegionFieldTdr();
    const auto outDir = uniqueTempDirectory(
        "vela_synthetic_sentaurus_permuted_partial_region_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string());

    const auto rows = readCsvRows(
        outDir / "fields" / "ElectrostaticPotential_region0.csv");
    REQUIRE(rows.size() == 4);
    for (std::size_t row = 0; row < rows.size(); ++row) {
        REQUIRE(rows[row][0] == std::to_string(row + 1));
        REQUIRE(std::stod(rows[row][1]) == Catch::Approx(10.0 * (row + 1)));
    }

    const auto manifest = nlohmann::json::parse(readFile(outDir / "field_manifest.json"));
    REQUIRE(manifest["fields"][0]["global_node_mapping"] == "region_node_order");
    REQUIRE(manifest["fields"][0]["region_node_ordering"] ==
            "ascending_global_vertex_id");
    REQUIRE(manifest["fields"][0]["mapping_status"] == "complete");
}

TEST_CASE("SentaurusTdrReader reports compensated dopant nodes", "[sentaurus][tdr]")
{
    const auto path = writeSyntheticTdr({
        {"PhosphorusActiveConcentration", {1.0e17, 1.0e17, 3.0e17, 4.0e17}},
        {"BoronActiveConcentration", {0.0, 1.0e17, 1.0e16, 1.0e16}},
    });
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_compensated_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string());

    const auto metadata = nlohmann::json::parse(readFile(outDir / "doping_metadata.json"));
    REQUIRE(metadata["compensated_nodes"]["count"].get<int>() == 1);
    REQUIRE(metadata["compensated_nodes"]["nodes"][0]["node_id"].get<int>() == 1);
    REQUIRE(metadata["compensated_nodes"]["nodes"][0]["donors_cm3"].get<double>() ==
            Catch::Approx(1.0e17));
    REQUIRE(metadata["compensated_nodes"]["nodes"][0]["acceptors_cm3"].get<double>() ==
            Catch::Approx(1.0e17));
    REQUIRE(metadata["compensated_nodes"]["nodes"][0]["policy"].get<std::string>() == "reported");
}

TEST_CASE("SentaurusTdrReader resolves compensated dopant nodes from signed aggregate doping",
          "[sentaurus][tdr]")
{
    const auto path = writeSyntheticTdr({
        {"DopingConcentration", {1.0e17, 1.0e17, 3.0e17, 4.0e17}},
        {"PhosphorusActiveConcentration", {1.0e17, 1.0e17, 3.0e17, 4.0e17}},
        {"BoronActiveConcentration", {0.0, 1.0e17, 1.0e16, 1.0e16}},
    });
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_resolved_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrExportOptions options;
    options.compensatedDopingPolicy = "dominant_signed_region";
    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string(), options);

    const auto rows = readCsvRows(outDir / "doping.csv");
    REQUIRE(rows.size() >= 2);
    const double donor1 = std::stod(rows[1][1]);
    const double acceptor1 = std::stod(rows[1][2]);
    REQUIRE(donor1 == Catch::Approx(1.0e17));
    REQUIRE(acceptor1 == Catch::Approx(0.0));
    const auto metadata = nlohmann::json::parse(readFile(outDir / "doping_metadata.json"));
    REQUIRE(metadata["compensated_nodes"]["count"].get<int>() == 1);
    REQUIRE(metadata["compensated_nodes"]["nodes"][0]["policy"].get<std::string>() ==
            "dominant_signed_region");
    REQUIRE(metadata["compensated_nodes"]["nodes"][0]["resolved"].get<bool>());
    REQUIRE(metadata["compensated_nodes"]["nodes"][0]["resolved_donors_cm3"].get<double>() ==
            Catch::Approx(1.0e17));
    REQUIRE(metadata["compensated_nodes"]["nodes"][0]["resolved_acceptors_cm3"].get<double>() ==
            Catch::Approx(0.0));
}

TEST_CASE("SentaurusTdrReader keeps compensated dopant nodes when signed aggregate doping is zero",
          "[sentaurus][tdr]")
{
    const auto path = writeSyntheticTdr({
        {"DopingConcentration", {1.0e17, 0.0, 1.0e17, 1.0e17}},
        {"PhosphorusActiveConcentration", {1.0e17, 1.0e17, 1.0e17, 1.0e17}},
        {"BoronActiveConcentration", {0.0, 1.0e17, 0.0, 0.0}},
    });
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_zero_net_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrExportOptions options;
    options.compensatedDopingPolicy = "dominant_signed_region";
    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string(), options);

    const auto rows = readCsvRows(outDir / "doping.csv");
    REQUIRE(rows.size() >= 2);
    REQUIRE(std::stod(rows[1][0]) == Catch::Approx(1.0));
    REQUIRE(std::stod(rows[1][1]) == Catch::Approx(1.0e17));
    REQUIRE(std::stod(rows[1][2]) == Catch::Approx(1.0e17));

    const auto metadata = nlohmann::json::parse(readFile(outDir / "doping_metadata.json"));
    REQUIRE(metadata["compensated_nodes"]["count"].get<int>() == 1);
    REQUIRE(metadata["compensated_nodes"]["nodes"][0]["node_id"].get<int>() == 1);
    REQUIRE_FALSE(metadata["compensated_nodes"]["nodes"][0]["resolved"].get<bool>());
    REQUIRE(metadata["compensated_nodes"]["nodes"][0]["resolution_source"].get<std::string>() ==
            "signed_aggregate_zero");
}

TEST_CASE("SentaurusTdrReader resolves compensated junction nodes from neighbouring region sign",
          "[sentaurus][tdr]")
{
    const auto path = writeSyntheticTwoRegionCompensatedTdr();
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_region_resolved_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrExportOptions options;
    options.compensatedDopingPolicy = "dominant_signed_region";
    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string(), options);

    const auto dopingRows = readCsvRows(outDir / "doping.csv");
    REQUIRE(dopingRows.size() == 5);
    REQUIRE(std::stod(dopingRows[0][0]) == Catch::Approx(0.0));
    REQUIRE(std::stod(dopingRows[0][1]) == Catch::Approx(1.0e17));
    REQUIRE(std::stod(dopingRows[0][2]) == Catch::Approx(0.0));
    REQUIRE(std::stod(dopingRows[2][0]) == Catch::Approx(2.0));
    REQUIRE(std::stod(dopingRows[2][1]) == Catch::Approx(1.0e17));
    REQUIRE(std::stod(dopingRows[2][2]) == Catch::Approx(0.0));

    const auto metadata = nlohmann::json::parse(readFile(outDir / "doping_metadata.json"));
    REQUIRE(metadata["compensated_nodes"]["count"].get<int>() == 2);
    for (const auto& node : metadata["compensated_nodes"]["nodes"]) {
        REQUIRE(node["resolved"].get<bool>());
        REQUIRE(node["resolved_donors_cm3"].get<double>() == Catch::Approx(1.0e17));
        REQUIRE(node["resolved_acceptors_cm3"].get<double>() == Catch::Approx(0.0));
    }
}

TEST_CASE("SentaurusTdrReader records signed compensated junction ties",
          "[sentaurus][tdr]")
{
    const auto path = writeSyntheticTwoRegionAmbiguousCompensatedTdr();
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_region_unresolved_export");
    std::error_code ec;
    std::filesystem::remove_all(outDir, ec);

    SentaurusTdrExportOptions options;
    options.compensatedDopingPolicy = "dominant_signed_region";
    SentaurusTdrReader reader;
    reader.exportNeutral(path.string(), outDir.string(), options);

    const auto dopingRows = readCsvRows(outDir / "doping.csv");
    REQUIRE(dopingRows.size() == 5);
    REQUIRE(std::stod(dopingRows[0][0]) == Catch::Approx(0.0));
    REQUIRE(std::stod(dopingRows[0][1]) == Catch::Approx(1.0e17));
    REQUIRE(std::stod(dopingRows[0][2]) == Catch::Approx(0.0));
    REQUIRE(std::stod(dopingRows[2][0]) == Catch::Approx(2.0));
    REQUIRE(std::stod(dopingRows[2][1]) == Catch::Approx(1.0e17));
    REQUIRE(std::stod(dopingRows[2][2]) == Catch::Approx(0.0));

    const auto metadata = nlohmann::json::parse(readFile(outDir / "doping_metadata.json"));
    REQUIRE(metadata["compensated_nodes"]["count"].get<int>() == 2);
    for (const auto& node : metadata["compensated_nodes"]["nodes"]) {
        REQUIRE(node["resolved"].get<bool>());
        REQUIRE(node["signed_doping_tie"].get<bool>());
        REQUIRE(node["resolution_source"].get<std::string>() ==
                "signed_aggregate_tie_first_region");
    }
}

TEST_CASE("SentaurusTdrReader exports legacy aggregate dopant fields", "[sentaurus][tdr]")
{
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_export_legacy");
    const auto dopingCsv = exportSyntheticDopingCsv({
        {"DonorConcentration", {1.0e17, 2.0e17, 3.0e17, 4.0e17}},
        {"AcceptorConcentration", {0.0, 0.0, 1.0e16, 1.0e16}},
    }, outDir);

    const auto rows = readCsvRows(dopingCsv);
    REQUIRE(rows.size() == 4);
    REQUIRE(rows[0].size() == 3);
    REQUIRE(std::stod(rows[0][0]) == Catch::Approx(0.0));
    REQUIRE(std::stod(rows[0][1]) == Catch::Approx(1.0e17));
    REQUIRE(std::stod(rows[0][2]) == Catch::Approx(0.0));
    REQUIRE(std::stod(rows[3][0]) == Catch::Approx(3.0));
    REQUIRE(std::stod(rows[3][1]) == Catch::Approx(4.0e17));
    REQUIRE(std::stod(rows[3][2]) == Catch::Approx(1.0e16));
}

TEST_CASE("Every VTU catalogue field can be exported as a planar TDR field", "[sentaurus][tdr]")
{
    SentaurusTdrInventory snapshot{
        .coordinate_unit = "um",
        .vertices = {{0, 0}, {1, 0}, {0, 1}},
        .regions = {{.index = 0, .name = "R.Si", .material = "Silicon", .material_type = 1,
                     .type = SentaurusTdrRegionType::Material, .triangles = {{0, 1, 2}}}},
    };
    for (const auto& spec : tdrFieldCatalogue()) {
        // The VTU third vector component is zero padding on the planar mesh.
        REQUIRE((spec.components == 1 || spec.components == 3));
        const std::size_t count = spec.components == 3 ? 2 : 1;
        snapshot.fields.push_back({
            .index = static_cast<int>(snapshot.fields.size()), .name = spec.tdrName,
            .region_index = 0, .location_type = 0, .unit = spec.unit,
            .value_count = 3, .component_count = count, .values = std::vector<double>(3 * count, 1.0)});
    }
    REQUIRE_FALSE(snapshot.fields.empty());
    for (const auto writer : {writeSentaurusHdf5Tdr,
#ifdef VELA_ENABLE_OGAWA_TDR
                              writeSentaurusOgawaTdr,
#endif
                              }) {
        const auto path = uniqueTempPath("vela_catalogue", ".tdr");
        writer(path.string(), snapshot);
        const auto actual = SentaurusTdrReader{}.readInventory(path.string());
        std::filesystem::remove(path);
        REQUIRE(actual.fields.size() == snapshot.fields.size());
        for (std::size_t i = 0; i < actual.fields.size(); ++i) {
            CAPTURE(snapshot.fields[i].name);
            CHECK(actual.fields[i].name == snapshot.fields[i].name);
            CHECK_FALSE(actual.fields[i].unit.empty());
            CHECK(actual.fields[i].component_count == snapshot.fields[i].component_count);
            CHECK(actual.fields[i].values == snapshot.fields[i].values);
        }
        auto invalid = snapshot;
        invalid.fields.front().unit = "unknown-unit";
        CHECK_THROWS_WITH(writer(path.string(), invalid), "TDR: unsupported unit 'unknown-unit'");
        CHECK_FALSE(std::filesystem::exists(path));
    }
}

TEST_CASE("HDF5 TDR writer preserves regional nodal fields and boundary topology", "[sentaurus][tdr]")
{
    SentaurusTdrInventory original{
        .coordinate_unit = "um",
        .vertices = {{0, 0}, {1, 0}, {1, 1}, {0, 1}},
        .regions = {
            {.index = 0, .name = "R.Si", .material = "Silicon", .material_type = 1,
             .type = SentaurusTdrRegionType::Material, .triangles = {{0, 1, 2}}},
            {.index = 1, .name = "R.Ox", .material = "Oxide", .material_type = 0,
             .type = SentaurusTdrRegionType::Material, .triangles = {{0, 2, 3}}},
            {.index = 2, .name = "anode", .type = SentaurusTdrRegionType::Contact,
             .edges = {{0, 1}}, .adjacent_regions = {0}},
            {.index = 3, .name = "R.Si+R.Ox", .type = SentaurusTdrRegionType::Interface,
             .edges = {{0, 2}}, .adjacent_regions = {0, 1}},
        },
        .fields = {
            {.index = 0, .name = "ElectrostaticPotential", .region_index = 0, .location_type = 0,
             .unit = "V", .value_count = 3, .values = {-0.5, 2.125, 3.25}},
            {.index = 1, .name = "DopingConcentration", .region_index = 0, .location_type = 0,
             .unit = "cm^-3", .value_count = 3, .values = {1e17, 1e16, -2e16}},
            {.index = 2, .name = "ElectricField", .region_index = 1, .location_type = 0,
             .unit = "V/cm", .value_count = 3, .component_count = 2, .values = {1, -2, 3, -4, 5, -6}},
            {.index = 3, .name = "eLifetime", .region_index = 0, .location_type = 0,
             .unit = "s", .value_count = 3, .values = {1e-9, 2e-6, 3e-5}},
            {.index = 4, .name = "LatticeTemperature", .region_index = 0, .location_type = 0,
             .unit = "K", .value_count = 3, .values = {300, 310, 320}},
        },
    };
    const auto path = uniqueTempPath("vela_hdf5_plot", ".tdr");
    writeSentaurusHdf5Tdr(path.string(), original);
    const auto file = H5Fopen(path.string().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    REQUIRE(file >= 0);
    CHECK(H5Lexists(file, "/collection/pi/data", H5P_DEFAULT) > 0);
    const auto checkUnit = [file](const char* dataset, const std::array<int, 15>& expected) {
        const auto exponent = H5Aopen_by_name(file, dataset, "unit:exponent", H5P_DEFAULT, H5P_DEFAULT);
        REQUIRE(exponent >= 0);
        const auto space = H5Aget_space(exponent);
        REQUIRE(space >= 0);
        REQUIRE(H5Sget_simple_extent_npoints(space) == 15);
        std::array<int, 15> powers{};
        REQUIRE(H5Aread(exponent, H5T_NATIVE_INT, powers.data()) >= 0);
        H5Sclose(space);
        H5Aclose(exponent);
        CHECK(powers == expected);
    };
    // Unscaled seconds and kelvin, each with just one nonzero SI base power.
    checkUnit("/collection/geometry_0/state_0/dataset_3", {0, 0, 1, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1});
    checkUnit("/collection/geometry_0/state_0/dataset_4", {0, 0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 0, 1, 0, 1});
    H5Fclose(file);
    const auto actual = SentaurusTdrReader{}.readInventory(path.string());
    std::filesystem::remove(path);
    REQUIRE(actual.coordinate_unit == "um");
    REQUIRE(actual.vertices.size() == 4);
    REQUIRE(actual.regions.size() == 4);
    CHECK(actual.regions[0].material == "Silicon");
    CHECK(actual.regions[0].material_type == 0);
    CHECK(actual.regions[1].triangles == original.regions[1].triangles);
    CHECK(actual.regions[2].edges == original.regions[2].edges);
    CHECK(actual.regions[3].adjacent_regions == std::vector<int>{0, 1});
    REQUIRE(actual.fields.size() == original.fields.size());
    CHECK(actual.fields[3].unit == "s");
    CHECK(actual.fields[4].unit == "K");
    CHECK(actual.fields[0].unit == "V");
    CHECK(actual.fields[1].unit == "cm^-3");
    CHECK(actual.fields[2].unit == "V*cm^-1");
    CHECK(actual.fields[2].component_count == 2);
    for (std::size_t i = 0; i < actual.fields.size(); ++i) {
        CHECK(actual.fields[i].values == original.fields[i].values);
    }
}

TEST_CASE("SentaurusTdrReader sums active dopant species when no aggregate field is present", "[sentaurus][tdr]")
{
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_export_sum_active");
    const auto dopingCsv = exportSyntheticDopingCsv({
        {"PhosphorusActiveConcentration", {1.0e17, 2.0e17, 3.0e17, 4.0e17}},
        {"ArsenicActiveConcentration", {5.0e16, 6.0e16, 7.0e16, 8.0e16}},
        {"BoronActiveConcentration", {1.0e16, 2.0e16, 3.0e16, 4.0e16}},
        {"AluminumActiveConcentration", {2.0e16, 3.0e16, 4.0e16, 5.0e16}},
    }, outDir);

    const auto rows = readCsvRows(dopingCsv);
    REQUIRE(rows.size() == 4);
    REQUIRE(std::stod(rows[0][0]) == Catch::Approx(0.0));
    REQUIRE(std::stod(rows[0][1]) == Catch::Approx(1.5e17));
    REQUIRE(std::stod(rows[0][2]) == Catch::Approx(3.0e16));
    REQUIRE(std::stod(rows[3][0]) == Catch::Approx(3.0));
    REQUIRE(std::stod(rows[3][1]) == Catch::Approx(4.8e17));
    REQUIRE(std::stod(rows[3][2]) == Catch::Approx(9.0e16));
}

TEST_CASE("SentaurusTdrReader accepts SProcess abbreviated active dopant fields", "[sentaurus][tdr]")
{
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_export_sprocess_active");
    const auto dopingCsv = exportSyntheticDopingCsv({
        {"PActive", {1.0e17, 2.0e17, 3.0e17, 4.0e17}},
        {"AsActive", {5.0e16, 6.0e16, 7.0e16, 8.0e16}},
        {"BActive", {1.0e16, 2.0e16, 3.0e16, 4.0e16}},
        {"NetActive", {1.4e17, 2.4e17, 3.4e17, 4.4e17}},
    }, outDir);

    const auto rows = readCsvRows(dopingCsv);
    REQUIRE(rows.size() == 4);
    REQUIRE(std::stod(rows[0][1]) == Catch::Approx(1.5e17));
    REQUIRE(std::stod(rows[0][2]) == Catch::Approx(1.0e16));
    REQUIRE(std::stod(rows[3][1]) == Catch::Approx(4.8e17));
    REQUIRE(std::stod(rows[3][2]) == Catch::Approx(4.0e16));
}

TEST_CASE("SentaurusTdrReader prefers aggregate dopant totals over active species for the same region", "[sentaurus][tdr]")
{
    const auto outDir = uniqueTempDirectory("vela_synthetic_sentaurus_export_prefer_aggregate");
    const auto dopingCsv = exportSyntheticDopingCsv({
        {"DonorConcentration", {1.0e17, 2.0e17, 3.0e17, 4.0e17}},
        {"PhosphorusActiveConcentration", {9.0e17, 9.0e17, 9.0e17, 9.0e17}},
        {"AcceptorConcentration", {0.0, 0.0, 1.0e16, 1.0e16}},
        {"BoronActiveConcentration", {9.0e16, 9.0e16, 9.0e16, 9.0e16}},
    }, outDir);

    const auto rows = readCsvRows(dopingCsv);
    REQUIRE(rows.size() == 4);
    REQUIRE(std::stod(rows[0][0]) == Catch::Approx(0.0));
    REQUIRE(std::stod(rows[0][1]) == Catch::Approx(1.0e17));
    REQUIRE(std::stod(rows[0][2]) == Catch::Approx(0.0));
    REQUIRE(std::stod(rows[3][0]) == Catch::Approx(3.0));
    REQUIRE(std::stod(rows[3][1]) == Catch::Approx(4.0e17));
    REQUIRE(std::stod(rows[3][2]) == Catch::Approx(1.0e16));
}
