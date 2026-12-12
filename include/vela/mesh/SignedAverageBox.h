#pragma once

#include "vela/mesh/DeviceMesh.h"
#include <array>
#include <cmath>
#include <stdexcept>

namespace vela::detail {

// Signed circumcentric shares in the caller's squared length units.
// An obtuse triangle may contribute negative weights. Keep the mixed
// Voronoi policy and edge-intersection geometry separate from this formula.
enum class TriangleAreaCheck { RequireNondegenerate, AlreadyChecked };

inline std::array<Real, 3> signedAverageBoxShares(
    const Real (&x)[3], const Real (&y)[3], TriangleAreaCheck check)
{
    std::array<Real, 3> measures{};
    const auto squaredDistance = [&](int a, int b) {
        const Real dx = x[b] - x[a];
        const Real dy = y[b] - y[a];
        return dx * dx + dy * dy;
    };
    const auto cotangent = [&](int vertex, int a, int b) {
        const Real uax = x[a] - x[vertex];
        const Real uay = y[a] - y[vertex];
        const Real ubx = x[b] - x[vertex];
        const Real uby = y[b] - y[vertex];
        const Real cross = std::abs(uax * uby - uay * ubx);
        if (check == TriangleAreaCheck::RequireNondegenerate && cross <= 1.0e-300)
            throw std::invalid_argument(
                "degenerate triangle cannot form signed AverageBox measure");
        return (uax * ubx + uay * uby) / cross;
    };
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;
        const int k = (i + 2) % 3;
        measures[static_cast<std::size_t>(i)] = 0.125 * (
            squaredDistance(i, k) * cotangent(j, i, k) +
            squaredDistance(i, j) * cotangent(k, i, j));
    }
    return measures;
}

inline std::array<Real, 3> signedAverageBoxTriangleNodeMeasures(
    const DeviceMesh& mesh, const Cell& cell)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        throw std::invalid_argument("signed AverageBox node measures require a Tri3 cell");
    Real x[3], y[3];
    for (int i = 0; i < 3; ++i) {
        const auto& node = mesh.getNode(cell.node_ids[i]);
        x[i] = node.x;
        y[i] = node.y;
    }
    return signedAverageBoxShares(x, y, TriangleAreaCheck::RequireNondegenerate);
}

} // namespace vela::detail
