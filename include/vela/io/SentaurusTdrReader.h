#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace vela {

enum class SentaurusTdrRegionType {
    Material = 0,
    Contact = 1,
    Interface = 2,
    Other = 99,
};

struct SentaurusTdrVertex {
    double x = 0.0;
    double y = 0.0;
};

struct SentaurusTdrRegion {
    int index = -1;
    std::string name;
    std::string material;
    int material_type = -1;
    SentaurusTdrRegionType type = SentaurusTdrRegionType::Other;
    std::vector<std::array<std::size_t, 3>> triangles;
    std::vector<std::array<std::size_t, 2>> edges;
    std::vector<std::size_t> points;
    std::vector<int> adjacent_regions;
};

struct SentaurusTdrField {
    int index = -1;
    std::string name;
    int region_index = -1;
    int location_type = -1;
    std::string unit;
    std::size_t value_count = 0;
    std::size_t component_count = 1;
    std::vector<double> values;
};

struct SentaurusTdrInventory {
    std::string coordinate_unit;
    std::vector<SentaurusTdrVertex> vertices;
    std::vector<SentaurusTdrRegion> regions;
    std::vector<SentaurusTdrField> fields;

    const SentaurusTdrField* findField(const std::string& name, int regionIndex) const;
};

struct SentaurusTdrExportOptions {
    std::string compensatedDopingPolicy = "reported";
    /// Unit carried by the raw TDR geometry dataset. Neutral nodes are always
    /// exported in micrometres. SDevice TDR commonly uses um; SProcess TDR
    /// commonly uses cm. An empty override uses the geometry's unit metadata.
    std::string coordinateUnit;
};

struct SentaurusTdrQualificationContract {
    std::vector<std::string> requiredContactNames;
    bool requireExactContactSet = true;
    std::vector<std::string> allowedMaterials;
    std::vector<std::string> semiconductorMaterials;
    std::vector<std::string> acceptedCoordinateUnits;
    std::vector<std::string> acceptedDopingUnits;
    bool requireCompleteSemiconductorDoping = true;
};

struct SentaurusTdrQualificationCheck {
    std::string code;
    bool passed = false;
    std::string message;
};

struct SentaurusTdrQualificationReport {
    bool passed = false;
    std::vector<SentaurusTdrQualificationCheck> checks;
};

class SentaurusTdrReader {
public:
    SentaurusTdrInventory readInventory(const std::string& filename) const;
    SentaurusTdrQualificationReport qualify(
        const SentaurusTdrInventory& inventory,
        const SentaurusTdrQualificationContract& contract) const;
    void exportNeutral(const std::string& filename, const std::string& outputDirectory) const;
    void exportNeutral(const std::string& filename,
                       const std::string& outputDirectory,
                       const SentaurusTdrExportOptions& options) const;
};

} // namespace vela
