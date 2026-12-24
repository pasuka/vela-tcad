#pragma once

#include "vela/io/SentaurusTdrWriter.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <set>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace vela::tdr {

inline std::int32_t count32(std::size_t value)
{
    if (value > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
        throw std::runtime_error("TDR: index or count exceeds format range");
    }
    return static_cast<std::int32_t>(value);
}

struct Unit {
    std::string_view input;
    const char* name;
    const char* longName;
    int decimalScale;
    std::array<int, 5> powers; // m, s, kg, A, K
    double significand = 1.0;

    std::array<std::int32_t, 15> exponents() const
    {
        std::array<std::int32_t, 15> result{decimalScale, 0, 1, 0, 1, 0, 1,
                                         0, 1, 0, 1, 0, 1, 0, 1};
        for (std::size_t i = 0; i < powers.size(); ++i) {
            result[1 + 2 * i] = powers[i];
        }
        return result;
    }
};

inline const Unit& findUnit(std::string_view name)
{
    static constexpr Unit units[] = {
        {"um", "um", "micrometer", -6, {1}},
        {"s", "s", "second", 0, {0, 1}},
        {"K", "K", "kelvin", 0, {0, 0, 0, 0, 1}},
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
    const auto found = std::ranges::find(units, name, &Unit::input);
    if (found == std::end(units)) {
        throw std::runtime_error("TDR: unsupported unit '" + std::string(name) + "'");
    }
    return *found;
}

inline std::size_t elementCount(const SentaurusTdrRegion& region)
{
    return region.triangles.size() + region.edges.size() + region.points.size();
}

inline std::vector<std::vector<std::int32_t>> prepareSnapshot(const SentaurusTdrInventory& snapshot)
{
    if (snapshot.coordinate_unit != "um" || snapshot.vertices.empty() || snapshot.regions.empty() ||
        snapshot.fields.empty()) {
        throw std::runtime_error("TDR: expected micrometre vertices, regions and nodal fields");
    }
    count32(snapshot.vertices.size());
    count32(snapshot.regions.size());
    count32(snapshot.fields.size());
    for (const auto& vertex : snapshot.vertices) {
        if (!std::isfinite(vertex.x) || !std::isfinite(vertex.y)) {
            throw std::runtime_error("TDR: non-finite vertex coordinate");
        }
    }

    std::vector<std::vector<std::int32_t>> elements;
    std::vector<std::size_t> regionNodes;
    std::set<std::string> names;
    for (const auto& region : snapshot.regions) {
        const bool material = region.type == SentaurusTdrRegionType::Material;
        const bool contact = region.type == SentaurusTdrRegionType::Contact;
        const bool interface = region.type == SentaurusTdrRegionType::Interface;
        if (region.index != count32(elements.size()) || region.name.empty() ||
            region.name.find('\0') != std::string::npos || !names.insert(region.name).second ||
            (!material && !contact && !interface)) {
            throw std::runtime_error("TDR: invalid region identity");
        }
        if (!elementCount(region) ||
            (material ? region.triangles.empty() || !region.edges.empty() || !region.points.empty()
                      : !region.triangles.empty())) {
            throw std::runtime_error("TDR: unexpected elements in " + region.name);
        }
        const std::size_t expected = material ? 0 : contact ? 1 : 2;
        const std::set<int> adjacent(region.adjacent_regions.begin(), region.adjacent_regions.end());
        if (region.adjacent_regions.size() != expected || adjacent.size() != expected ||
            std::ranges::any_of(adjacent, [&](int index) {
                return index < 0 || static_cast<std::size_t>(index) >= snapshot.regions.size() ||
                       snapshot.regions[index].type != SentaurusTdrRegionType::Material;
            })) {
            throw std::runtime_error("TDR: invalid adjacent regions for " + region.name);
        }
        auto& encoded = elements.emplace_back();
        std::set<std::size_t> nodes;
        const auto append = [&](std::span<const std::size_t> ids) {
            encoded.push_back(count32(ids.size() - 1));
            for (std::size_t i = 0; i < ids.size(); ++i) {
                const auto id = ids[i];
                const auto previous = ids.first(i);
                if (id >= snapshot.vertices.size() || std::ranges::find(previous, id) != previous.end()) {
                    throw std::runtime_error("TDR: invalid vertex index in " + region.name);
                }
                encoded.push_back(count32(id));
                nodes.insert(id);
            }
        };
        for (const auto& triangle : region.triangles) append(triangle);
        for (const auto& edge : region.edges) append(edge);
        for (const auto point : region.points) append(std::span{&point, 1});
        regionNodes.push_back(nodes.size());
    }

    std::set<std::pair<int, std::string>> seen;
    for (std::size_t i = 0; i < snapshot.fields.size(); ++i) {
        const auto& field = snapshot.fields[i];
        if (field.index != count32(i) || field.region_index < 0 ||
            static_cast<std::size_t>(field.region_index) >= regionNodes.size() ||
            snapshot.regions[field.region_index].type != SentaurusTdrRegionType::Material ||
            field.location_type != 0 || field.name.empty() || field.name.find('\0') != std::string::npos ||
            !seen.emplace(field.region_index, field.name).second ||
            field.value_count != regionNodes[field.region_index] ||
            (field.component_count != 1 && field.component_count != 2) ||
            field.values.size() % field.component_count != 0 ||
            field.values.size() / field.component_count != field.value_count ||
            !std::ranges::all_of(field.values, [](double value) { return std::isfinite(value); })) {
            throw std::runtime_error("TDR: invalid nodal dataset " + field.name);
        }
        findUnit(field.unit);
    }
    return elements;
}

} // namespace vela::tdr
