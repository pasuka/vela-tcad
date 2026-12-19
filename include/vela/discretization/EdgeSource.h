#pragma once

#include "vela/mesh/DeviceMesh.h"
#include <algorithm>
#include <string_view>
#include <vector>

namespace vela::detail {

// Select where an integrated edge source enters the control-volume rows.
// The physical generation model and the choice of derivative are independent.
enum class EdgeSourceSupport { Directional, EqualEndpoints, AdjacentCells };

inline EdgeSourceSupport edgeSourceSupport(std::string_view mapping)
{
    if (mapping == "cell_F_cell_alpha_cell_G_to_node")
        return EdgeSourceSupport::AdjacentCells;
    if (mapping == "edge_F_edge_alpha_edge_G_to_node")
        return EdgeSourceSupport::EqualEndpoints;
    return EdgeSourceSupport::Directional;
}

struct EdgeSourceWeights {
    Real electronNode0 = 0.5;
    Real electronNode1 = 0.5;
    Real holeNode0 = 0.5;
    Real holeNode1 = 0.5;

    static EdgeSourceWeights fromProjections(Real electronDot, Real holeDot)
    {
        const Real n0 = std::clamp(0.5 + 0.5 * electronDot, 0.0, 1.0);
        const Real p1 = std::clamp(0.5 + 0.5 * holeDot, 0.0, 1.0);
        return {n0, 1.0 - n0, 1.0 - p1, p1};
    }
};

// Perturbing one carrier can leave the other carrier's contribution frozen.
// Keep both raw integrals so an area distribution never has to undo a split.
struct EdgeSourceShares {
    Real electron = 0.0, hole = 0.0;
    Real electronNode0 = 0.0, electronNode1 = 0.0;
    Real holeNode0 = 0.0, holeNode1 = 0.0;

    void setElectron(Real integral, const EdgeSourceWeights& weights)
    {
        electron = integral;
        electronNode0 = weights.electronNode0 * integral;
        electronNode1 = weights.electronNode1 * integral;
    }

    void setHole(Real integral, const EdgeSourceWeights& weights)
    {
        hole = integral;
        holeNode0 = weights.holeNode0 * integral;
        holeNode1 = weights.holeNode1 * integral;
    }

    Real total() const { return electron + hole; }
    Real node0() const { return electronNode0 + holeNode0; }
    Real node1() const { return electronNode1 + holeNode1; }
};

// Area shares depend only on geometry. Apply the same linear map to an
// integrated rate or its derivative. Preserve the original order of sums.
template<class Area, class Add>
inline void distributeCellSource(const DeviceMesh& mesh, const std::vector<Index>& cells,
                                 Index node0, Index node1, Real integral, Area area, Add add)
{
    if (integral == 0.0) return;
    Real areaSum = 0.0;
    for (Index cellId : cells) {
        if (cellId < mesh.numCells())
            areaSum += area(mesh, mesh.getCell(cellId));
    }
    if (areaSum <= 0.0) {
        add(node0, 0.5 * integral);
        add(node1, 0.5 * integral);
        return;
    }
    for (Index cellId : cells) {
        if (cellId >= mesh.numCells()) continue;
        const Cell& cell = mesh.getCell(cellId);
        if (cell.node_ids.empty()) continue;
        const Real cellShare = integral * area(mesh, cell) / areaSum;
        const Real nodeShare = cellShare / static_cast<Real>(cell.node_ids.size());
        for (Index node : cell.node_ids)
            add(node, nodeShare);
    }
}

} // namespace vela::detail
