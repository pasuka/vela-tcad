#pragma once

#include "vela/equation/FiniteVolumeGeometry.h"
#include "vela/equation/AvalancheOptions.h"
#include "vela/discretization/Tri3Operators.h"
#include "vela/discretization/Tri3CurrentReconstruction.h"

namespace vela::detail {

inline Real triangleSignedDoubleArea(const Point2& a, const Point2& b, const Point2& c)
{
    return (b.x() - a.x()) * (c.y() - a.y()) -
           (c.x() - a.x()) * (b.y() - a.y());
}

inline Point2 meshPoint(const DeviceMesh& mesh, Index node)
{
    const Node& n = mesh.getNode(node);
    return Point2{n.x, n.y};
}

inline int tri3LocalEdgeIndex(const Cell& cell, Index edgeNode0, Index edgeNode1)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        return -1;
    for (int local = 0; local < 3; ++local) {
        const Index a = cell.node_ids[static_cast<std::size_t>(local)];
        const Index b = cell.node_ids[static_cast<std::size_t>((local + 1) % 3)];
        if ((a == edgeNode0 && b == edgeNode1) ||
            (a == edgeNode1 && b == edgeNode0)) {
            return local;
        }
    }
    return -1;
}

inline Real angleBetween(const Point2& a, const Point2& b)
{
    const Real denom = a.norm() * b.norm();
    if (denom <= 1.0e-300)
        return 0.0;
    const Real cosTheta = std::clamp(a.dot(b) / denom, -1.0, 1.0);
    return std::acos(cosTheta);
}

inline std::array<Real, 3> geniusTri3TruncatedPartialVolumes(
    const DeviceMesh& mesh,
    const Cell&       cell)
{
    const std::array<Index, 3> ids = {
        cell.node_ids[0], cell.node_ids[1], cell.node_ids[2]};
    const std::array<Point2, 3> p = {
        meshPoint(mesh, ids[0]), meshPoint(mesh, ids[1]), meshPoint(mesh, ids[2])};
    const Real lengthScale = std::max({
        (p[0] - p[1]).norm(), (p[1] - p[2]).norm(), (p[2] - p[0]).norm()});
    const Real distanceTolerance =
        64.0 * std::numeric_limits<Real>::epsilon() * lengthScale;
    const Real det = triangleSignedDoubleArea(p[0], p[1], p[2]);
    if (std::abs(det) <= 1.0e-300)
        return {};

    const Real a2 = p[0].squaredNorm();
    const Real b2 = p[1].squaredNorm();
    const Real c2 = p[2].squaredNorm();
    const Real invDenom = 1.0 / (2.0 * det);
    const Point2 circumcenter{
        (a2 * (p[1].y() - p[2].y()) +
         b2 * (p[2].y() - p[0].y()) +
         c2 * (p[0].y() - p[1].y())) * invDenom,
        (a2 * (p[2].x() - p[1].x()) +
         b2 * (p[0].x() - p[2].x()) +
         c2 * (p[1].x() - p[0].x())) * invDenom};

    constexpr int sideNodes[3][2] = {{0, 1}, {1, 2}, {2, 0}};
    std::array<Real, 3> lengths = {0.0, 0.0, 0.0};
    std::array<Real, 3> dt = {0.0, 0.0, 0.0};
    int obtuseEdge = -1;
    for (int local = 0; local < 3; ++local) {
        const Point2& p1 = p[sideNodes[local][0]];
        const Point2& p2 = p[sideNodes[local][1]];
        const Point2& p3 = p[(2 + local) % 3];
        const Point2 sideCenter = 0.5 * (p1 + p2);
        lengths[static_cast<std::size_t>(local)] = (p1 - p2).norm();
        const Real rawDistance = (sideCenter - circumcenter).norm();
        const Real cotangent = clampNearRightCotangent(
            (p1 - p3).dot(p2 - p3) / std::abs(det));
        const Real distance =
            cotangent == 0.0 || rawDistance <= distanceTolerance ? 0.0 : rawDistance;
        if (cotangent < 0.0) {
            dt[static_cast<std::size_t>(local)] = -distance;
            obtuseEdge = local;
        } else {
            dt[static_cast<std::size_t>(local)] = distance;
        }
    }

    if (obtuseEdge >= 0) {
        const int obtuseNode = (2 + obtuseEdge) % 3;
        const Point2& p1 = p[sideNodes[obtuseEdge][0]];
        const Point2& p2 = p[sideNodes[obtuseEdge][1]];
        const Point2& p3 = p[obtuseNode];
        const Real theta1 = angleBetween(p2 - p1, p3 - p1);
        const Real theta2 = angleBetween(p1 - p2, p3 - p2);
        const Real cos1 = std::cos(theta1);
        const Real cos2 = std::cos(theta2);
        const Point2 preEdgeCenter = 0.5 * (p1 + p3);
        const Point2 posEdgeCenter = 0.5 * (p2 + p3);
        dt[static_cast<std::size_t>(obtuseEdge)] = 0.0;
        if (std::abs(cos1) > 1.0e-300 && (p2 - p1).norm() > 1.0e-300) {
            const Point2 m1 = p1 + (p2 - p1).normalized() *
                ((preEdgeCenter - p1).norm() / cos1);
            dt[static_cast<std::size_t>((obtuseEdge + 2) % 3)] =
                (preEdgeCenter - m1).norm();
        }
        if (std::abs(cos2) > 1.0e-300 && (p1 - p2).norm() > 1.0e-300) {
            const Point2 m2 = p2 + (p1 - p2).normalized() *
                ((posEdgeCenter - p2).norm() / cos2);
            dt[static_cast<std::size_t>((obtuseEdge + 1) % 3)] =
                (posEdgeCenter - m2).norm();
        }
    }

    std::array<Real, 3> volumes{};
    for (std::size_t i = 0; i < volumes.size(); ++i)
        volumes[i] = 0.5 * lengths[i] * std::max(0.0, dt[i]);
    return volumes;
}

inline Real geniusTri3TruncatedPartialVolumeWithEdge(
    const DeviceMesh& mesh,
    const Cell&       cell,
    Index             edgeNode0,
    Index             edgeNode1)
{
    const int localEdge = tri3LocalEdgeIndex(cell, edgeNode0, edgeNode1);
    if (localEdge < 0)
        return 0.0;
    return geniusTri3TruncatedPartialVolumes(mesh, cell)[static_cast<std::size_t>(localEdge)];
}

inline std::array<Real, 3> tri3ElementEdgeBoxPartialVolumes(
    const DeviceMesh& mesh,
    const Cell&       cell)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3) {
        throw std::invalid_argument(
            "element-edge GSS/Laux reconstruction requires a Tri3 cell");
    }
    auto partialVolumes = geniusTri3TruncatedPartialVolumes(mesh, cell);
    const Real exactArea = 0.5 * std::abs(triangleSignedDoubleArea(
        meshPoint(mesh, cell.node_ids[0]),
        meshPoint(mesh, cell.node_ids[1]),
        meshPoint(mesh, cell.node_ids[2])));
    const Real truncatedArea =
        partialVolumes[0] + partialVolumes[1] + partialVolumes[2];
    const Real closureTolerance =
        128.0 * std::numeric_limits<Real>::epsilon() * exactArea;
    if (exactArea > 0.0 && truncatedArea > 0.0 &&
        std::abs(truncatedArea - exactArea) > closureTolerance) {
        const Real conservativeScale = exactArea / truncatedArea;
        for (Real& partialVolume : partialVolumes)
            partialVolume *= conservativeScale;
    }
    return partialVolumes;
}

inline std::array<Real, 3> tri3ElementVertexBoxMeasures(
    const std::array<Real, 3>& edgePartialVolumes)
{
    std::array<Real, 3> vertexMeasures{};
    for (int localEdge = 0; localEdge < 3; ++localEdge) {
        const Real halfMeasure =
            0.5 * edgePartialVolumes[static_cast<std::size_t>(localEdge)];
        vertexMeasures[static_cast<std::size_t>(localEdge)] += halfMeasure;
        vertexMeasures[static_cast<std::size_t>((localEdge + 1) % 3)] +=
            halfMeasure;
    }
    return vertexMeasures;
}

inline std::array<Real, 3> tri3ElementVertexBoxMeasures(
    const DeviceMesh& mesh,
    const Cell&       cell)
{
    return tri3ElementVertexBoxMeasures(tri3ElementEdgeBoxPartialVolumes(mesh, cell));
}

// Delaunay transfer can redistribute edge coefficients between cells. Before
// using their vertex measures for a cell source, close their sum to that cell's
// geometric area and reject materially negative weights.
inline std::array<Real, 3> conservativeCoefficientBoxMeasures(
    const DeviceMesh& mesh, Index cellId)
{
    const auto& cell = mesh.getCell(cellId);
    const Real area = 0.5 * std::abs(triangleSignedDoubleArea(
        meshPoint(mesh, cell.node_ids[0]), meshPoint(mesh, cell.node_ids[1]),
        meshPoint(mesh, cell.node_ids[2])));
    auto weights = cellBoxNodeMeasures(mesh, cellId);
    Real sum = 0.0;
    for (Real& weight : weights) {
        if (!std::isfinite(weight) || weight < -128.0 * std::numeric_limits<Real>::epsilon() * area)
            throw std::invalid_argument("Avalanche coefficient box requires nonnegative vertex measures");
        weight = std::max(weight, 0.0);
        sum += weight;
    }
    if (!(area > 0.0 && sum > 0.0 && std::isfinite(sum)))
        throw std::invalid_argument("Avalanche coefficient box requires positive cell area and measure");
    for (Real& weight : weights)
        weight *= area / sum;
    return weights;
}

inline Point2 gssLauxTri3CurrentVector(
    const DeviceMesh&          mesh,
    const Cell&                cell,
    const std::array<Real, 3>& signedEdgeCurrent,
    const std::array<Real, 3>& partialVolumes)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3) {
        throw std::invalid_argument(
            "element-edge GSS/Laux reconstruction requires a Tri3 cell");
    }

    std::array<std::array<Real, 2>, 3> tangents;
    std::array<Real, 3> lengths;
    for (std::size_t edge = 0; edge < tangents.size(); ++edge) {
        const Point2 delta = meshPoint(mesh, cell.node_ids[(edge + 1) % 3]) -
            meshPoint(mesh, cell.node_ids[edge]);
        lengths[edge] = delta.norm();
        if (lengths[edge] <= 1e-30)
            throw std::invalid_argument("degenerate triangle edge cannot reconstruct a current vector");
        tangents[edge] = {delta.x() / lengths[edge], delta.y() / lengths[edge]};
    }
    const auto current = gssLauxCurrent(tangents, lengths, partialVolumes, signedEdgeCurrent);
    return {current[0], current[1]};
}

inline Point2 gssLauxTri3CurrentVector(
    const DeviceMesh&          mesh,
    const Cell&                cell,
    const std::array<Real, 3>& signedEdgeCurrent)
{
    return gssLauxTri3CurrentVector(
        mesh, cell, signedEdgeCurrent, tri3ElementEdgeBoxPartialVolumes(mesh, cell));
}

// A continuous trajectory belongs to a single triangle, even if its
// driving field is reconstructed at a vertex shared by several regions.
inline const ImpactIonizationModel& cellIonizationLaw(
    const ImpactIonizationModelConfig& config, const ImpactIonizationModel& parent,
    const DeviceMesh& mesh, const Cell& cell)
{
    if (config.regionalModels.empty()) return parent;
    const auto it = config.regionalModels.find(mesh.getRegion(cell.region_id).name);
    return it == config.regionalModels.end() ? parent : *it->second;
}

// A shared SG flux has a single driving field for each carrier. Integrate
// alpha(F) on each side of the edge, using the same support as the source.
// For nodal Plot data the support is the barycentric node control volume.
template<class Measure>
inline Real regionalIonizationCoefficient(
    const ImpactIonizationModelConfig& config, const ImpactIonizationModel& parent,
    const DeviceMesh& mesh, const std::vector<Index>& cells,
    Real field, bool electron, Measure measure)
{
    const auto evaluate = [&](const ImpactIonizationModel& law) {
        return electron ? law.electronCoefficient(field) : law.holeCoefficient(field);
    };
    Real weighted = 0, total = 0;
    for (Index id : cells) {
        const auto& cell = mesh.getCell(id);
        const Real weight = measure(cell);
        weighted += weight * evaluate(cellIonizationLaw(config, parent, mesh, cell));
        total += weight;
    }
    return total > 0 ? weighted / total : 0;
}

inline Real edgeIonizationCoefficient(
    const ImpactIonizationModelConfig& config, const ImpactIonizationModel& parent,
    const std::vector<std::vector<Index>>& edgeCells, const DeviceMesh& mesh,
    Index edgeId, Real field, bool electron)
{
    if (config.regionalModels.empty())
        return electron ? parent.electronCoefficient(field) : parent.holeCoefficient(field);
    const auto& edge = mesh.getEdge(edgeId);
    return regionalIonizationCoefficient(config, parent, mesh, edgeCells.at(edgeId), field, electron,
        [&](const Cell& cell) {
            return geniusTri3TruncatedPartialVolumeWithEdge(mesh, cell, edge.n0, edge.n1);
        });
}

inline Real nodeIonizationCoefficient(
    const ImpactIonizationModelConfig& config, const ImpactIonizationModel& parent,
    const std::vector<std::vector<Index>>& nodeCells, const DeviceMesh& mesh,
    Index nodeId, Real field, bool electron)
{
    if (config.regionalModels.empty())
        return electron ? parent.electronCoefficient(field) : parent.holeCoefficient(field);
    return regionalIonizationCoefficient(config, parent, mesh, nodeCells.at(nodeId), field, electron,
        [&](const Cell& cell) {
            return std::abs(triangleSignedDoubleArea(meshPoint(mesh, cell.node_ids[0]),
                meshPoint(mesh, cell.node_ids[1]), meshPoint(mesh, cell.node_ids[2]))) / 6;
        });
}

inline Real geniusTruncatedEdgeSourceVolume(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId)
{
    if (edgeId >= mesh.numEdges() || edgeId >= edgeCells.size())
        return 0.0;
    const Edge& edge = mesh.getEdge(edgeId);
    Real volume = 0.0;
    for (Index cellId : edgeCells[edgeId]) {
        if (cellId >= mesh.numCells())
            continue;
        volume += geniusTri3TruncatedPartialVolumeWithEdge(
            mesh, mesh.getCell(cellId), edge.n0, edge.n1);
    }
    return volume;
}

/// Conservative counterpart of the legacy Genius truncated edge support.
/// Each transport triangle first normalizes its three truncated edge pieces
/// to the exact triangle area, then contributes the piece belonging to the
/// queried edge. Non-transport cells are excluded so a Si/oxide interface
/// cannot add oxide area to IntegrSemiconductor AvalancheGeneration.
inline Real geniusConservativeEdgeSourceVolume(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    const std::vector<Material>&           cellMaterials,
    Index                                  edgeId)
{
    if (edgeId >= mesh.numEdges() || edgeId >= edgeCells.size())
        return 0.0;
    const Edge& edge = mesh.getEdge(edgeId);
    Real volume = 0.0;
    for (Index cellId : edgeCells[edgeId]) {
        if (cellId >= mesh.numCells() || cellId >= cellMaterials.size())
            continue;
        const Material& material = cellMaterials[cellId];
        if (!(material.ni > 0.0 || material.mun > 0.0 || material.mup > 0.0))
            continue;
        const Cell& cell = mesh.getCell(cellId);
        const int localEdge = tri3LocalEdgeIndex(cell, edge.n0, edge.n1);
        if (localEdge < 0)
            continue;
        const auto partialVolumes = tri3ElementEdgeBoxPartialVolumes(mesh, cell);
        volume += partialVolumes[static_cast<std::size_t>(localEdge)];
    }
    return volume;
}

inline Real avalancheSourceEdgeArea(
    const ImpactIonizationModelConfig&     config,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    const std::vector<Material>*           cellMaterials = nullptr)
{
    if (edgeId >= mesh.numEdges())
        return 0.0;
    const Edge& edge = mesh.getEdge(edgeId);
    Real area = 0.0;
    if (config.sourceVolumeFactor > 0.0) {
        area = config.sourceVolumeFactor * edge.length * edge.couple;
    } else if (config.sourceVolumePolicy == "genius_truncated") {
        area = geniusTruncatedEdgeSourceVolume(edgeCells, mesh, edgeId);
    } else if (config.sourceVolumePolicy == "genius_conservative") {
        if (cellMaterials == nullptr) {
            throw std::invalid_argument(
                "genius_conservative avalanche source volume requires cell materials");
        }
        area = geniusConservativeEdgeSourceVolume(
            edgeCells, mesh, *cellMaterials, edgeId);
    } else {
        area = avalancheSourceVolumeFactor(config) * edge.length * edge.couple;
    }
    return area * config.sourceGeometryScale;
}

} // namespace vela::detail
