#include "vela/equation/ExtendedMetalConductivity.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace vela {

long double ExtendedMetalResistivity::atTemperature(long double temperature_K) const
{
    const auto delta_K = temperature_K - 273.L;
    const auto rho = reference_ohm_cm *
        std::fma(delta_K, std::fma(delta_K, quadratic_per_K2, linear_per_K), 1.L);
    if (!std::isfinite(temperature_K) || temperature_K <= 0 ||
        !std::isfinite(reference_ohm_cm) || reference_ohm_cm <= 0 ||
        !std::isfinite(rho) || rho <= 0)
        throw std::invalid_argument("Invalid finite metal temperature or resistivity");
    return rho;
}

ExtendedMetalConductivity::ExtendedMetalConductivity(
    std::span<const std::array<long double, 2>> coordinates_um,
    std::span<const ExtendedMetalTriangle> triangles)
{
    if (coordinates_um.empty() || triangles.empty())
        throw std::invalid_argument("Finite metal conductivity requires vertices and triangles");
    std::map<std::pair<Index, Index>, long double> links;
    for (const auto& triangle : triangles) {
        const auto& nodes = triangle.nodes;
        if (nodes[0] >= coordinates_um.size() || nodes[1] >= coordinates_um.size() ||
            nodes[2] >= coordinates_um.size() || !std::isfinite(triangle.resistivity_ohm_cm) ||
            triangle.resistivity_ohm_cm <= 0)
            throw std::invalid_argument("Invalid finite metal triangle or resistivity");
        const auto& a = coordinates_um[nodes[0]];
        const auto& b = coordinates_um[nodes[1]];
        const auto& c = coordinates_um[nodes[2]];
        const auto twiceArea = std::abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
        if (!std::isfinite(twiceArea) || twiceArea <= 0)
            throw std::invalid_argument("Degenerate finite metal triangle");
        const std::array gradientNumerators{
            std::array{b[1] - c[1], c[0] - b[0]},
            std::array{c[1] - a[1], a[0] - c[0]},
            std::array{a[1] - b[1], b[0] - a[0]},
        };
        // Conductivity in S/cm integrated per micrometer of device depth.
        const auto sheet = 1e-4L / (2.L * triangle.resistivity_ohm_cm * twiceArea);
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            for (std::size_t j = i + 1; j < nodes.size(); ++j) {
                const auto weight = -sheet * (gradientNumerators[i][0] * gradientNumerators[j][0] +
                                               gradientNumerators[i][1] * gradientNumerators[j][1]);
                links[std::minmax(nodes[i], nodes[j])] += weight;
            }
        }
    }
    std::vector<Eigen::Triplet<long double>> entries;
    entries.reserve(4 * links.size());
    links_.reserve(links.size());
    for (const auto& [edge, weight] : links) {
        if (!std::isfinite(weight))
            throw std::invalid_argument("Nonfinite metal conductance");
        if (weight == 0)
            continue;
        const auto [a, b] = edge;
        links_.push_back({a, b, weight});
        entries.emplace_back(a, a, weight);
        entries.emplace_back(a, b, -weight);
        entries.emplace_back(b, a, -weight);
        entries.emplace_back(b, b, weight);
    }
    jacobian_.resize(coordinates_um.size(), coordinates_um.size());
    jacobian_.setFromTriplets(entries.begin(), entries.end());
}

ExtendedVector ExtendedMetalConductivity::residual(
    const ExtendedVector& drop_V, const ExtendedVector& injection_A_per_um) const
{
    if (drop_V.size() != jacobian_.cols() || injection_A_per_um.size() != jacobian_.rows() ||
        !drop_V.allFinite() || !injection_A_per_um.allFinite())
        throw std::invalid_argument("Invalid finite metal voltage or current vector");
    ExtendedVector result = -injection_A_per_um;
    for (const auto& link : links_) {
        const auto current = link.conductance_S_per_um * (drop_V[link.from] - drop_V[link.to]);
        result[link.from] += current;
        result[link.to] -= current;
    }
    return result;
}

} // namespace vela
