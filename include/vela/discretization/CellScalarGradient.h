#pragma once

#include "vela/core/ArithmeticPrecision.h"
#include "vela/mesh/DeviceMesh.h"
#include <cmath>
#include <vector>

namespace vela::detail {

struct CellScalarGradientCache {
    std::vector<Point2> gradients;
    std::vector<Real> areas;
    std::vector<bool> valid;
};

template <typename ValueAt>
inline Point2 cellScalarGradient(
    const DeviceMesh& mesh,
    const Cell&       cell,
    ValueAt&&         valueAt,
    bool&             valid,
    Real&             area)
{
    valid = false;
    area = 0.0;
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        return Point2::Zero();

    const Index n0 = cell.node_ids[0];
    const Index n1 = cell.node_ids[1];
    const Index n2 = cell.node_ids[2];
    const Node& p0 = mesh.getNode(n0);
    const Node& p1 = mesh.getNode(n1);
    const Node& p2 = mesh.getNode(n2);
    const Real dx10 = p1.x - p0.x;
    const Real dy10 = p1.y - p0.y;
    const Real dx20 = p2.x - p0.x;
    const Real dy20 = p2.y - p0.y;
    const Real det = dx10 * dy20 - dy10 * dx20;
    if (std::abs(det) <= 1.0e-300)
        return Point2::Zero();

    const Real dv10 = valueAt(n1) - valueAt(n0);
    const Real dv20 = valueAt(n2) - valueAt(n0);
    valid = true;
    area = 0.5 * std::abs(det);
    return Point2{
        (dv10 * dy20 - dv20 * dy10) / det,
        (dx10 * dv20 - dx20 * dv10) / det,
    };
}

template <typename ValueAt>
inline CellScalarGradientCache computeCellScalarGradientCache(
    const DeviceMesh& mesh,
    ValueAt&&         valueAt)
{
    CellScalarGradientCache cache;
    cache.gradients.assign(static_cast<std::size_t>(mesh.numCells()), Point2::Zero());
    cache.areas.assign(static_cast<std::size_t>(mesh.numCells()), 0.0);
    cache.valid.assign(static_cast<std::size_t>(mesh.numCells()), false);

    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        bool valid = false;
        Real area = 0.0;
        cache.gradients[cellId] = cellScalarGradient(
            mesh, mesh.getCell(cellId), valueAt, valid, area);
        cache.areas[cellId] = area;
        cache.valid[cellId] = valid;
    }
    return cache;
}

// Keep reference differences and increments separate until after subtracting
// a cell-local anchor. Materializing reference + increment as Real first loses
// sub-ULP QF variations in a biased frame, before the gradient can see them.
template <typename ReferenceAt, typename IncrementAt>
inline Point2 cellReferencedScalarGradient(
    const DeviceMesh& mesh, const Cell& cell,
    ReferenceAt&& referenceAt, IncrementAt&& incrementAt,
    bool& valid, Real& area)
{
    if (cell.node_ids.empty()) {
        valid = false;
        area = 0.0;
        return Point2::Zero();
    }
    const Index anchor = cell.node_ids.front();
    return cellScalarGradient(mesh, cell, [&](Index node) {
        return static_cast<Real>(
            (static_cast<vela::ArithmeticReal>(referenceAt(node)) -
             static_cast<vela::ArithmeticReal>(referenceAt(anchor))) +
            (static_cast<vela::ArithmeticReal>(incrementAt(node)) -
             static_cast<vela::ArithmeticReal>(incrementAt(anchor))));
    }, valid, area);
}

template <typename ValueAt>
inline Point2 edgeAveragedCellScalarGradient(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    ValueAt&&                              valueAt,
    bool&                                  valid)
{
    valid = false;
    if (edgeId >= edgeCells.size())
        return Point2::Zero();

    Point2 weightedGradient = Point2::Zero();
    Real totalArea = 0.0;
    for (const Index cellId : edgeCells[edgeId]) {
        bool cellValid = false;
        Real area = 0.0;
        const Point2 gradient = cellScalarGradient(
            mesh, mesh.getCell(cellId), valueAt, cellValid, area);
        if (!cellValid || area <= 0.0)
            continue;
        weightedGradient += area * gradient;
        totalArea += area;
    }

    if (totalArea <= 0.0)
        return Point2::Zero();
    valid = true;
    return weightedGradient / totalArea;
}

inline Point2 edgeAveragedCellScalarGradient(
    const std::vector<std::vector<Index>>& edgeCells,
    Index                                  edgeId,
    const CellScalarGradientCache&         cache,
    bool&                                  valid)
{
    valid = false;
    if (edgeId >= edgeCells.size())
        return Point2::Zero();

    Point2 weightedGradient = Point2::Zero();
    Real totalArea = 0.0;
    for (const Index cellId : edgeCells[edgeId]) {
        if (cellId >= cache.valid.size() || !cache.valid[cellId])
            continue;
        const Real area = cache.areas[cellId];
        if (area <= 0.0)
            continue;
        weightedGradient += area * cache.gradients[cellId];
        totalArea += area;
    }

    if (totalArea <= 0.0)
        return Point2::Zero();
    valid = true;
    return weightedGradient / totalArea;
}

} // namespace vela::detail
