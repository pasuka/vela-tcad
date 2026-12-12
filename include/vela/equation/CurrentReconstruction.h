#pragma once

#include "vela/equation/FiniteVolumeGeometry.h"
#include "vela/discretization/Tri3CurrentReconstruction.h"
#include <limits>

namespace vela::detail {

inline Real cellSmoothedEdgeFluxMagnitude(
    Index                                  edgeId,
    const std::vector<Real>&               rawEdgeFlux,
    const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<std::vector<Index>>& cellEdges)
{
    if (edgeId >= edgeCells.size())
        return 0.0;
    Real edgeSum = 0.0;
    int adjacentCellCount = 0;
    for (Index cellId : edgeCells[edgeId]) {
        if (cellId >= cellEdges.size())
            continue;
        Real cellSum = 0.0;
        int cellEdgeCount = 0;
        for (Index otherEdgeId : cellEdges[cellId]) {
            if (otherEdgeId >= rawEdgeFlux.size())
                continue;
            cellSum += rawEdgeFlux[otherEdgeId];
            ++cellEdgeCount;
        }
        if (cellEdgeCount <= 0)
            continue;
        edgeSum += cellSum / static_cast<Real>(cellEdgeCount);
        ++adjacentCellCount;
    }
    if (adjacentCellCount <= 0)
        return edgeId < rawEdgeFlux.size() ? rawEdgeFlux[edgeId] : 0.0;
    return edgeSum / static_cast<Real>(adjacentCellCount);
}

inline Point2 cellVectorCurrent(
    Index                                  cellId,
    const std::vector<Real>&               signedEdgeFlux,
    const std::vector<std::vector<Index>>& cellEdges,
    const DeviceMesh&                      mesh)
{
    if (cellId >= cellEdges.size())
        return Point2::Zero();

    Real a00 = 0.0;
    Real a01 = 0.0;
    Real a11 = 0.0;
    Real b0 = 0.0;
    Real b1 = 0.0;
    int used = 0;
    for (Index edgeId : cellEdges[cellId]) {
        if (edgeId >= signedEdgeFlux.size())
            continue;
        const Edge& edge = mesh.getEdge(edgeId);
        if (edge.length <= 1.0e-30)
            continue;
        const Node& n0 = mesh.getNode(edge.n0);
        const Node& n1 = mesh.getNode(edge.n1);
        const Real tx = (n1.x - n0.x) / edge.length;
        const Real ty = (n1.y - n0.y) / edge.length;
        const Real flux = signedEdgeFlux[edgeId];
        a00 += tx * tx;
        a01 += tx * ty;
        a11 += ty * ty;
        b0 += tx * flux;
        b1 += ty * flux;
        ++used;
    }

    const Real det = a00 * a11 - a01 * a01;
    const Real scale = std::max({std::abs(a00 * a11), std::abs(a01 * a01), Real{1.0}});
    if (used < 2 || std::abs(det) <= 1.0e-24 * scale)
        return Point2::Zero();

    const Real jx = (b0 * a11 - b1 * a01) / det;
    const Real jy = (a00 * b1 - a01 * b0) / det;
    return Point2{jx, jy};
}

inline Real cellVectorCurrentMagnitude(
    Index                                  cellId,
    const std::vector<Real>&               signedEdgeFlux,
    const std::vector<std::vector<Index>>& cellEdges,
    const DeviceMesh&                      mesh)
{
    return cellVectorCurrent(cellId, signedEdgeFlux, cellEdges, mesh).norm();
}

/// Average the constant current vectors reconstructed in cells adjacent to an
/// edge. SG fluxes use the particle-flux convention; callers negate the
/// electron vector when a conventional electron-current direction is needed.
inline Point2 edgeAveragedCellVectorCurrent(
    Index                                  edgeId,
    const std::vector<Real>&               signedEdgeFlux,
    const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<std::vector<Index>>& cellEdges,
    const DeviceMesh&                      mesh)
{
    if (edgeId >= edgeCells.size())
        return Point2::Zero();
    Point2 sum = Point2::Zero();
    int count = 0;
    for (Index cellId : edgeCells[edgeId]) {
        const Point2 current = cellVectorCurrent(
            cellId, signedEdgeFlux, cellEdges, mesh);
        if (current.squaredNorm() <= 0.0)
            continue;
        sum += current;
        ++count;
    }
    if (count > 0)
        return sum / static_cast<Real>(count);
    if (edgeId >= signedEdgeFlux.size() || edgeId >= mesh.numEdges())
        return Point2::Zero();
    const Edge& edge = mesh.getEdge(edgeId);
    if (edge.length <= 1.0e-30)
        return Point2::Zero();
    const Node& n0 = mesh.getNode(edge.n0);
    const Node& n1 = mesh.getNode(edge.n1);
    return signedEdgeFlux[edgeId] *
        Point2{(n1.x - n0.x) / edge.length, (n1.y - n0.y) / edge.length};
}

inline Real cellVectorReconstructedEdgeFluxMagnitude(
    Index                                  edgeId,
    const std::vector<Real>&               signedEdgeFlux,
    const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<std::vector<Index>>& cellEdges,
    const DeviceMesh&                      mesh)
{
    if (edgeId >= edgeCells.size())
        return 0.0;
    Real edgeSum = 0.0;
    int adjacentCellCount = 0;
    for (Index cellId : edgeCells[edgeId]) {
        const Real cellMagnitude = cellVectorCurrentMagnitude(
            cellId, signedEdgeFlux, cellEdges, mesh);
        if (cellMagnitude <= 0.0)
            continue;
        edgeSum += cellMagnitude;
        ++adjacentCellCount;
    }
    if (adjacentCellCount <= 0)
        return edgeId < signedEdgeFlux.size() ? std::abs(signedEdgeFlux[edgeId]) : 0.0;
    return edgeSum / static_cast<Real>(adjacentCellCount);
}


template <typename FluxAccessor, typename ActiveAccessor, typename WeightAccessor>
inline Point2 nodalWeightedLeastSquaresCurrentVector(
    Index                                  node,
    const std::vector<std::vector<Index>>& nodeEdges,
    const DeviceMesh&                      mesh,
    FluxAccessor&&                         signedFlux,
    ActiveAccessor&&                       activeEdge,
    WeightAccessor&&                       edgeWeight)
{
    if (node >= nodeEdges.size())
        return Point2::Zero();
    Real a00 = 0.0;
    Real a01 = 0.0;
    Real a11 = 0.0;
    Real b0 = 0.0;
    Real b1 = 0.0;
    Real fallbackWeight = 0.0;
    Point2 fallback = Point2::Zero();
    int used = 0;
    for (Index edgeId : nodeEdges[node]) {
        if (!activeEdge(edgeId))
            continue;
        const Edge& edge = mesh.getEdge(edgeId);
        if (edge.length <= 1.0e-30)
            continue;
        const Node& node0 = mesh.getNode(edge.n0);
        const Node& node1 = mesh.getNode(edge.n1);
        const Point2 tangent{
            (node1.x - node0.x) / edge.length,
            (node1.y - node0.y) / edge.length};
        const Real weight = edgeWeight(edgeId);
        if (!(weight > 0.0) || !std::isfinite(weight))
            continue;
        const Real flux = signedFlux(edgeId);
        a00 += weight * tangent.x() * tangent.x();
        a01 += weight * tangent.x() * tangent.y();
        a11 += weight * tangent.y() * tangent.y();
        b0 += weight * tangent.x() * flux;
        b1 += weight * tangent.y() * flux;
        fallback += weight * flux * tangent;
        fallbackWeight += weight;
        ++used;
    }
    const Real determinant = a00 * a11 - a01 * a01;
    const Real scale = std::max({
        std::abs(a00 * a11), std::abs(a01 * a01), Real{1.0e-300}});
    if (used >= 2 && std::abs(determinant) > 1.0e-24 * scale) {
        return Point2{
            (b0 * a11 - b1 * a01) / determinant,
            (a00 * b1 - a01 * b0) / determinant};
    }
    if (fallbackWeight > 0.0)
        return fallback / fallbackWeight;
    return Point2::Zero();
}

/// Recover a nodal current vector from all active incident SG edge-flux
/// projections.  The edge-length weight is the discrete analogue of the
/// element support used when Sentaurus interpolates current density to mesh
/// vertices.  A one-dimensional boundary stencil falls back to its resolved
/// tangential projection instead of returning zero.
template <typename FluxAccessor, typename ActiveAccessor>
inline Point2 nodalLeastSquaresCurrentVector(
    Index                                  node,
    const std::vector<std::vector<Index>>& nodeEdges,
    const DeviceMesh&                      mesh,
    FluxAccessor&&                         signedFlux,
    ActiveAccessor&&                       activeEdge)
{
    return nodalWeightedLeastSquaresCurrentVector(
        node, nodeEdges, mesh,
        std::forward<FluxAccessor>(signedFlux),
        std::forward<ActiveAccessor>(activeEdge),
        [&](Index edgeId) { return mesh.getEdge(edgeId).length; });
}

/// Recover a diagnostic nodal current from the conservative SG fluxes crossing
/// the box-method dual faces.  Weighting the edge-normal projection by the
/// corresponding dual-face length is the boundary-L2 fit of the finite-volume
/// current trace.  The authoritative conservative quantities remain the SG
/// line fluxes; this vector is their vertex representation for field output.
template <typename FluxAccessor, typename ActiveAccessor>
inline Point2 nodalDualFaceSgCurrentVector(
    Index                                  node,
    const std::vector<std::vector<Index>>& nodeEdges,
    const DeviceMesh&                      mesh,
    FluxAccessor&&                         signedFlux,
    ActiveAccessor&&                       activeEdge)
{
    return nodalWeightedLeastSquaresCurrentVector(
        node, nodeEdges, mesh,
        std::forward<FluxAccessor>(signedFlux),
        std::forward<ActiveAccessor>(activeEdge),
        [&](Index edgeId) { return mesh.getEdge(edgeId).couple; });
}

/// Recover a diagnostic nodal current by first fitting one constant vector in
/// every triangle from its three SG edge projections, then area-averaging the
/// incident cell vectors at each vertex.  This deliberately uses the edge
/// opposite a target vertex and therefore has a wider support than the direct
/// nodal fit above.  The SG edge fluxes remain the conservative oracle; this
/// helper changes only their point-field representation.
template <typename FluxAccessor, typename ActiveAccessor>
inline std::vector<Point2> cellFirstAreaWeightedSgCurrentVectors(
    const DeviceMesh& mesh,
    FluxAccessor&&    signedFlux,
    ActiveAccessor&&  activeEdge)
{
    const auto& edgeCells = buildEdgeCellMap(mesh);
    const auto cellEdges = buildCellEdgeMap(edgeCells, mesh);
    std::vector<Point2> sums(
        static_cast<std::size_t>(mesh.numNodes()), Point2::Zero());
    std::vector<Real> weights(
        static_cast<std::size_t>(mesh.numNodes()), 0.0);

    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        const Cell& cell = mesh.getCell(cellId);
        if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
            continue;

        Real a00 = 0.0;
        Real a01 = 0.0;
        Real a11 = 0.0;
        Real b0 = 0.0;
        Real b1 = 0.0;
        int used = 0;
        for (Index edgeId : cellEdges[static_cast<std::size_t>(cellId)]) {
            if (!activeEdge(edgeId))
                continue;
            const Edge& edge = mesh.getEdge(edgeId);
            if (!(edge.length > 1.0e-30) ||
                !(edge.couple > 0.0) || !std::isfinite(edge.couple)) {
                continue;
            }
            const Node& node0 = mesh.getNode(edge.n0);
            const Node& node1 = mesh.getNode(edge.n1);
            const Real tx = (node1.x - node0.x) / edge.length;
            const Real ty = (node1.y - node0.y) / edge.length;
            const Real projection = signedFlux(edgeId);
            if (!std::isfinite(projection))
                continue;
            const Real weight = edge.couple;
            a00 += weight * tx * tx;
            a01 += weight * tx * ty;
            a11 += weight * ty * ty;
            b0 += weight * tx * projection;
            b1 += weight * ty * projection;
            ++used;
        }

        const Real determinant = a00 * a11 - a01 * a01;
        const Real matrixScale = std::max({
            std::abs(a00 * a11), std::abs(a01 * a01), Real{1.0e-300}});
        if (used < 2 ||
            std::abs(determinant) <= 1.0e-24 * matrixScale) {
            continue;
        }
        const Point2 cellCurrent{
            (b0 * a11 - b1 * a01) / determinant,
            (a00 * b1 - a01 * b0) / determinant};

        const Node& first = mesh.getNode(cell.node_ids[0]);
        const Node& second = mesh.getNode(cell.node_ids[1]);
        const Node& third = mesh.getNode(cell.node_ids[2]);
        const Real area = 0.5 * std::abs(
            (second.x - first.x) * (third.y - first.y) -
            (second.y - first.y) * (third.x - first.x));
        if (!(area > 0.0) || !std::isfinite(area))
            continue;
        for (Index nodeId : cell.node_ids) {
            sums[static_cast<std::size_t>(nodeId)] += area * cellCurrent;
            weights[static_cast<std::size_t>(nodeId)] += area;
        }
    }

    for (Index node = 0; node < mesh.numNodes(); ++node) {
        const Real weight = weights[static_cast<std::size_t>(node)];
        if (weight > 0.0)
            sums[static_cast<std::size_t>(node)] /= weight;
    }
    return sums;
}

struct EdgeAveragedNodalCurrent {
    Point2 vector = Point2::Zero();
    Real magnitude = 0.0;
};

template <typename FluxAccessor, typename ActiveAccessor>
inline EdgeAveragedNodalCurrent edgeAveragedNodalCurrent(
    Index                                  edgeId,
    const std::vector<std::vector<Index>>& nodeEdges,
    const DeviceMesh&                      mesh,
    FluxAccessor&&                         signedFlux,
    ActiveAccessor&&                       activeEdge)
{
    if (edgeId >= mesh.numEdges())
        return {};
    const Edge& edge = mesh.getEdge(edgeId);
    const Point2 current0 = nodalLeastSquaresCurrentVector(
        edge.n0, nodeEdges, mesh, signedFlux, activeEdge);
    const Point2 current1 = nodalLeastSquaresCurrentVector(
        edge.n1, nodeEdges, mesh, signedFlux, activeEdge);
    return {
        0.5 * (current0 + current1),
        0.5 * (current0.norm() + current1.norm())};
}

template <typename FluxAccessor, typename ActiveAccessor>
inline Point2 edgeAveragedNodalCurrentVector(
    Index                                  edgeId,
    const std::vector<std::vector<Index>>& nodeEdges,
    const DeviceMesh&                      mesh,
    FluxAccessor&&                         signedFlux,
    ActiveAccessor&&                       activeEdge)
{
    return edgeAveragedNodalCurrent(
        edgeId, nodeEdges, mesh,
        std::forward<FluxAccessor>(signedFlux),
        std::forward<ActiveAccessor>(activeEdge)).vector;
}

template <typename FluxAccessor, typename ActiveAccessor>
inline Real edgeAveragedNodalCurrentMagnitude(
    Index                                  edgeId,
    const std::vector<std::vector<Index>>& nodeEdges,
    const DeviceMesh&                      mesh,
    FluxAccessor&&                         signedFlux,
    ActiveAccessor&&                       activeEdge)
{
    return edgeAveragedNodalCurrent(
        edgeId, nodeEdges, mesh,
        std::forward<FluxAccessor>(signedFlux),
        std::forward<ActiveAccessor>(activeEdge)).magnitude;
}


inline Index edgeIdForNodePair(
    const DeviceMesh&          mesh,
    const std::vector<Index>&  candidateEdges,
    Index                      a,
    Index                      b)
{
    for (Index edgeId : candidateEdges) {
        if (edgeId >= mesh.numEdges())
            continue;
        const Edge& edge = mesh.getEdge(edgeId);
        if ((edge.n0 == a && edge.n1 == b) || (edge.n0 == b && edge.n1 == a))
            return edgeId;
    }
    return mesh.numEdges();
}

inline Point2 cellCentroid(const DeviceMesh& mesh, const Cell& cell)
{
    Point2 centroid = Point2::Zero();
    if (cell.node_ids.empty())
        return centroid;
    for (Index nodeId : cell.node_ids) {
        const Node& node = mesh.getNode(nodeId);
        centroid += Point2{node.x, node.y};
    }
    return centroid / static_cast<Real>(cell.node_ids.size());
}

inline Point2 medianDualFaceNormal(
    const DeviceMesh& mesh,
    const Cell&       cell,
    Index             ownerNode,
    Index             neighborNode)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() < 3)
        return Point2::Zero();
    const Node& owner = mesh.getNode(ownerNode);
    const Node& neighbor = mesh.getNode(neighborNode);
    const Point2 centroid = cellCentroid(mesh, cell);
    const Point2 midpoint{0.5 * (owner.x + neighbor.x), 0.5 * (owner.y + neighbor.y)};
    const Point2 segment = midpoint - centroid;
    const Real length = segment.norm();
    if (length <= 1.0e-30)
        return Point2::Zero();
    Point2 normal{segment.y() / length, -segment.x() / length};
    const Point2 towardNeighbor{neighbor.x - owner.x, neighbor.y - owner.y};
    if (normal.dot(towardNeighbor) < 0.0)
        normal = -normal;
    return normal;
}

inline Real medianDualFaceLength(const DeviceMesh& mesh, const Cell& cell, Index a, Index b)
{
    const Node& na = mesh.getNode(a);
    const Node& nb = mesh.getNode(b);
    const Point2 centroid = cellCentroid(mesh, cell);
    const Point2 midpoint{0.5 * (na.x + nb.x), 0.5 * (na.y + nb.y)};
    return (midpoint - centroid).norm();
}

inline Real medianDualCellVectorCurrentMagnitude(
    Index                                  cellId,
    const std::vector<Real>&               signedEdgeFlux,
    const std::vector<std::vector<Index>>& cellEdges,
    const DeviceMesh&                      mesh)
{
    if (cellId >= mesh.numCells() || cellId >= cellEdges.size())
        return 0.0;
    const Cell& cell = mesh.getCell(cellId);
    if (cell.type != CellType::Tri3 || cell.node_ids.size() < 3)
        return 0.0;

    Real a00 = 0.0;
    Real a01 = 0.0;
    Real a11 = 0.0;
    Real b0 = 0.0;
    Real b1 = 0.0;
    Real absSum = 0.0;
    int used = 0;
    for (int k = 0; k < 3; ++k) {
        const Index owner = cell.node_ids[static_cast<std::size_t>(k)];
        const Index neighbor = cell.node_ids[static_cast<std::size_t>((k + 1) % 3)];
        const Index edgeId = edgeIdForNodePair(mesh, cellEdges[cellId], owner, neighbor);
        if (edgeId >= signedEdgeFlux.size())
            continue;
        const Point2 normal = medianDualFaceNormal(mesh, cell, owner, neighbor);
        const Real normalNorm = normal.norm();
        if (normalNorm <= 1.0e-30)
            continue;
        const Edge& edge = mesh.getEdge(edgeId);
        const Real orientation = (edge.n0 == owner && edge.n1 == neighbor) ? 1.0 : -1.0;
        const Real flux = orientation * signedEdgeFlux[edgeId];
        const Real weight = std::max(medianDualFaceLength(mesh, cell, owner, neighbor), Real{1.0e-300});
        const Real nx = normal.x() / normalNorm;
        const Real ny = normal.y() / normalNorm;
        a00 += weight * nx * nx;
        a01 += weight * nx * ny;
        a11 += weight * ny * ny;
        b0 += weight * nx * flux;
        b1 += weight * ny * flux;
        absSum += std::abs(flux);
        ++used;
    }

    const Real det = a00 * a11 - a01 * a01;
    const Real scale = std::max({std::abs(a00 * a11), std::abs(a01 * a01), Real{1.0}});
    if (used < 2 || std::abs(det) <= 1.0e-24 * scale)
        return used > 0 ? absSum / static_cast<Real>(used) : 0.0;
    const Real jx = (b0 * a11 - b1 * a01) / det;
    const Real jy = (a00 * b1 - a01 * b0) / det;
    return std::sqrt(jx * jx + jy * jy);
}

inline Real medianDualFaceVectorReconstructedEdgeFluxMagnitude(
    Index                                  edgeId,
    const std::vector<Real>&               signedEdgeFlux,
    const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<std::vector<Index>>& cellEdges,
    const DeviceMesh&                      mesh)
{
    if (edgeId >= edgeCells.size())
        return 0.0;
    Real edgeSum = 0.0;
    int adjacentCellCount = 0;
    for (Index cellId : edgeCells[edgeId]) {
        const Real cellMagnitude = medianDualCellVectorCurrentMagnitude(
            cellId, signedEdgeFlux, cellEdges, mesh);
        if (cellMagnitude <= 0.0)
            continue;
        edgeSum += cellMagnitude;
        ++adjacentCellCount;
    }
    if (adjacentCellCount <= 0)
        return edgeId < signedEdgeFlux.size() ? std::abs(signedEdgeFlux[edgeId]) : 0.0;
    return edgeSum / static_cast<Real>(adjacentCellCount);
}

} // namespace vela::detail
