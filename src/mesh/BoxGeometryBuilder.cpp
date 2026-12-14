#include "vela/mesh/BoxGeometryBuilder.h"
#include "vela/mesh/ClippedVoronoi.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/mesh/DelaunayBox.h"
#include "vela/mesh/AverageBox.h"
#include "vela/mesh/MeshEntity.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace vela {

namespace {

constexpr Real kDegenerateTol = 1.0e-30;
constexpr Real kPi = 3.141592653589793238462643383279502884;
constexpr Real kDelaunayCotangentTolerance = 1.0e-12;

std::pair<Index, Index> edgeKey(Index a, Index b)
{
    if (a > b) std::swap(a, b);
    return {a, b};
}

Real angleDegreesAt(const Node& a, const Node& b, const Node& c)
{
    const Real ux = b.x - a.x;
    const Real uy = b.y - a.y;
    const Real vx = c.x - a.x;
    const Real vy = c.y - a.y;
    const Real ul = std::sqrt(ux * ux + uy * uy);
    const Real vl = std::sqrt(vx * vx + vy * vy);
    if (ul < kDegenerateTol || vl < kDegenerateTol)
        return 0.0;

    const Real cosTheta = std::clamp((ux * vx + uy * vy) / (ul * vl), -1.0, 1.0);
    return std::acos(cosTheta) * 180.0 / kPi;
}

Real cotangentAtOppositeVertex(const Node& a, const Node& b, const Node& opp)
{
    const Real ux = a.x - opp.x;
    const Real uy = a.y - opp.y;
    const Real vx = b.x - opp.x;
    const Real vy = b.y - opp.y;

    const Real cross = ux * vy - uy * vx;
    if (std::abs(cross) < kDegenerateTol)
        return 0.0;

    const Real dot = ux * vx + uy * vy;
    return dot / std::abs(cross);
}

Real distanceSquared(const Node& a, const Node& b)
{
    const Real dx = b.x - a.x;
    const Real dy = b.y - a.y;
    return dx * dx + dy * dy;
}

std::array<Real, 3> triangleCotangents(const std::array<const Node*, 3>& nodes,
                                      Index& clampedCount)
{
    std::array<Real, 3> cotangents{};
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const Real raw = cotangentAtOppositeVertex(*nodes[(i + 1) % 3],
                                                  *nodes[(i + 2) % 3], *nodes[i]);
        cotangents[i] = clampNearRightCotangent(raw);
        if (raw != cotangents[i])
            ++clampedCount;
    }
    return cotangents;
}

std::array<Real, 3> mixedVoronoiShares(const std::array<const Node*, 3>& nodes,
                                       const std::array<Real, 3>&       cotangents,
                                       Real                             area,
                                       bool                             clamped)
{
    const auto minimumCotangent = std::min_element(cotangents.begin(), cotangents.end());
    if (*minimumCotangent < 0.0) {
        std::array<Real, 3> shares = {area * 0.25, area * 0.25, area * 0.25};
        shares[std::distance(cotangents.begin(), minimumCotangent)] = area * 0.5;
        return shares;
    }

    std::array<Real, 3> shares = {0.0, 0.0, 0.0};
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;
        const int k = (i + 2) % 3;
        const Real cotJ = cotangents[j];
        const Real cotK = cotangents[k];
        shares[static_cast<std::size_t>(i)] =
            0.125 *
            (distanceSquared(*nodes[static_cast<std::size_t>(i)],
                             *nodes[static_cast<std::size_t>(k)]) * cotJ +
             distanceSquared(*nodes[static_cast<std::size_t>(i)],
                             *nodes[static_cast<std::size_t>(j)]) * cotK);
        if (shares[static_cast<std::size_t>(i)] < 0.0)
            shares[static_cast<std::size_t>(i)] = 0.0;
    }
    if (clamped) {
        // The near-right projection slightly changes the sum of the shares.
        const Real scale = area / (shares[0] + shares[1] + shares[2]);
        for (Real& share : shares)
            share *= scale;
    }
    return shares;
}

void warnNegativeCotangent(Index cellId, Index n0, Index n1, Real cot)
{
    std::cerr << "Vela warning: negative cotangent contribution " << cot
              << " for edge (" << n0 << ", " << n1 << ") in cell "
              << cellId << "; applying configured edge coupling policy.\n";
}

} // namespace

Real BoxGeometryBuilder::triangleArea(const Node& a, const Node& b, const Node& c)
{
    return 0.5 * std::abs((b.x - a.x) * (c.y - a.y) -
                          (c.x - a.x) * (b.y - a.y));
}

Real BoxGeometryBuilder::triangleArea(const DeviceMesh& mesh, const Cell& cell)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() < 3)
        return 0.0;
    return triangleArea(mesh.getNode(cell.node_ids[0]),
                        mesh.getNode(cell.node_ids[1]),
                        mesh.getNode(cell.node_ids[2]));
}

std::array<Real,3> BoxGeometryBuilder::mixedVoronoiVertexVolumes(const DeviceMesh& mesh,const Cell& cell)
{
    if (cell.type!=CellType::Tri3 || cell.node_ids.size()!=3)
        throw std::invalid_argument("Mixed-Voronoi vertex volumes require Tri3 cells");
    const auto& a=mesh.getNode(cell.node_ids[0]);
    const auto& b=mesh.getNode(cell.node_ids[1]);
    const auto& c=mesh.getNode(cell.node_ids[2]);
    const Real area=triangleArea(a,b,c);
    if (area<=kDegenerateTol) return {};
    const std::array<const Node*, 3> nodes = {&a, &b, &c};
    Index clampedCount = 0;
    const auto cotangents = triangleCotangents(nodes, clampedCount);
    return mixedVoronoiShares(nodes, cotangents, area, clampedCount != 0);
}

std::array<Real,3> BoxGeometryBuilder::circumcentricVertexVolumes(
    const DeviceMesh& mesh, const Cell& cell)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        throw std::invalid_argument("Circumcentric vertex volumes require Tri3 cells");
    const auto& a = mesh.getNode(cell.node_ids[0]);
    const auto& b = mesh.getNode(cell.node_ids[1]);
    const auto& c = mesh.getNode(cell.node_ids[2]);
    if (!(triangleArea(a,b,c) > kDegenerateTol))
        throw std::invalid_argument("Circumcentric vertex volumes require nondegenerate cells");
    const std::array<const Node*,3> nodes = {&a,&b,&c};
    std::array<Real,3> shares{};
    for (int i=0;i<3;++i) {
        const auto& p=*nodes[i];const auto& q=*nodes[(i+1)%3];const auto& r=*nodes[(i+2)%3];
        shares[i]=0.125*(distanceSquared(p,r)*cotangentAtOppositeVertex(p,r,q)+
                          distanceSquared(p,q)*cotangentAtOppositeVertex(p,q,r));
    }
    return shares;
}

std::array<Real, 3> BoxGeometryBuilder::clippedVoronoiVertexVolumes(
    const DeviceMesh& mesh, const Cell& cell)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        throw std::invalid_argument("Clipped Voronoi volumes require Tri3 cells");
    std::array<Point2, 3> corners;
    for (std::size_t i = 0; i < corners.size(); ++i) {
        const auto& node = mesh.getNode(cell.node_ids[i]);
        corners[i] = {node.x, node.y};
    }
    return detail::clippedVoronoiTriangleAreas(corners);
}

void BoxGeometryBuilder::build(DeviceMesh& mesh)
{
    (void)buildWithReport(mesh, Options{});
}

void BoxGeometryBuilder::build(DeviceMesh& mesh, const Options& options)
{
    (void)buildWithReport(mesh, options);
}

GeometryBuildReport BoxGeometryBuilder::buildWithReport(DeviceMesh& mesh)
{
    return buildWithReport(mesh, Options{});
}

GeometryBuildReport BoxGeometryBuilder::buildWithReport(DeviceMesh& mesh, const Options& options)
{
    const auto& supplied = options.poissonCellEdgeCoefficients;
    const bool cellMaterial = options.poissonPermittivityPolicy ==
        PoissonPermittivityPolicy::CellMaterial;
    const bool transfer = options.cellBoxPolicy == CellBoxPolicy::DelaunayTransfer;
    const bool average = options.cellBoxPolicy == CellBoxPolicy::AverageIntersection;
    if ((transfer || average) && (!cellMaterial || !supplied.empty()))
        throw std::invalid_argument("Generated cell box requires cell_material and cannot combine with supplied cell coefficients.");
    const auto generated = average ? buildAverageCellBox(mesh) :
        transfer ? buildDelaunayCellBox(mesh) : DelaunayBoxResult{};
    if (!supplied.empty() && (!cellMaterial || supplied.size() != mesh.numCells()))
        throw std::invalid_argument("Poisson cell coefficients require cell_material policy and one record per cell.");
    if (cellMaterial) {
        for (Index i = 0; i < mesh.numCells(); ++i) {
            const auto& cell = mesh.getCell(i);
            if (cell.id != i || cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
                throw std::invalid_argument("Cell-material Poisson assembly requires indexed Tri3 cells.");
            if (triangleArea(mesh, cell) <= kDegenerateTol)
                throw std::invalid_argument("Cell-material Poisson assembly rejects degenerate cells.");
            if (!supplied.empty()) {
                for (std::size_t k = 0; k < 3; ++k) {
                    if (supplied[i].nodeIds[k] != cell.node_ids[k])
                        throw std::invalid_argument("Poisson cell coefficient node order does not match mesh.");
                    if (!std::isfinite(supplied[i].coefficients[k]) || supplied[i].coefficients[k] < 0.0)
                        throw std::invalid_argument("Poisson cell coefficients must be finite and nonnegative.");
                }
            }
        }
    }
    std::vector<std::array<Real, 3>> poissonCoefficients(mesh.numCells());
    if (mesh.edges_.empty() && !mesh.cells_.empty())
        mesh.buildEdgesOnly();

    GeometryBuildReport report;
    report.transferredCellBoxEdges = generated.transferredEdges;
    report.totalCells = mesh.cells_.size();

    bool hasEdgeLength = false;
    for (const auto& edge : mesh.edges_) {
        if (!hasEdgeLength || edge.length < report.minEdgeLength) {
            report.minEdgeLength = edge.length;
            hasEdgeLength = true;
        }
    }

    for (auto& node : mesh.nodes_)
        node.volume = 0.0;
    for (auto& edge : mesh.edges_) {
        edge.couple = 0.0;
        edge.transport_couple = -1.0;
    }

    std::map<std::pair<Index, Index>, Index> edgeMap;
    for (Index e = 0; e < mesh.edges_.size(); ++e)
        edgeMap[edgeKey(mesh.edges_[e].n0, mesh.edges_[e].n1)] = e;

    std::vector<Real> assembledRawCouples(mesh.edges_.size(), 0.0);
    std::vector<Real> assembledCotangents(mesh.edges_.size(), 0.0);
    std::vector<Real> assembledFallbackCouples(mesh.edges_.size(), 0.0);
    std::vector<Index> assembledNegativeContributions(mesh.edges_.size(), 0);

    bool hasAngle = false;
    for (const auto& cell : mesh.cells_) {
        if (cell.type != CellType::Tri3 || cell.node_ids.size() < 3)
            continue;

        const Index ids[3] = {cell.node_ids[0], cell.node_ids[1], cell.node_ids[2]};
        const Node& n0 = mesh.getNode(ids[0]);
        const Node& n1 = mesh.getNode(ids[1]);
        const Node& n2 = mesh.getNode(ids[2]);
        const Real area = triangleArea(n0, n1, n2);
        if (area <= kDegenerateTol) {
            ++report.degenerateCells;
            continue;
        }

        const std::array<Real, 3> angles = {
            angleDegreesAt(n0, n1, n2),
            angleDegreesAt(n1, n2, n0),
            angleDegreesAt(n2, n0, n1),
        };
        const std::array<const Node*, 3> nodes = {&n0, &n1, &n2};
        Index clampedCount = 0;
        const auto cotangents = triangleCotangents(nodes, clampedCount);
        report.clampedCotangentCount += clampedCount;
        const bool clamped = clampedCount != 0;
        if (options.requireNonObtuse &&
            *std::min_element(cotangents.begin(), cotangents.end()) < 0.0) {
            const Real maxCellAngle = *std::max_element(angles.begin(), angles.end());
            std::ostringstream os;
            os << "BoxGeometryBuilder: mesh_geometry.require_non_obtuse rejected cell "
               << cell.id << " with maximum angle " << maxCellAngle << " degrees.";
            throw std::runtime_error(os.str());
        }
        for (Real angle : angles) {
            if (!hasAngle) {
                report.minAngleDegrees = angle;
                report.maxAngleDegrees = angle;
                hasAngle = true;
            } else {
                report.minAngleDegrees = std::min(report.minAngleDegrees, angle);
                report.maxAngleDegrees = std::max(report.maxAngleDegrees, angle);
            }
        }

        if (options.nodeVolumePolicy == NodeVolumePolicy::MixedVoronoi) {
            const auto shares = mixedVoronoiShares(nodes, cotangents, area, clamped);
            for (int k = 0; k < 3; ++k)
                mesh.nodes_.at(ids[k]).volume += shares[static_cast<std::size_t>(k)];
        } else {
            const Real nodeShare = area / 3.0;
            for (Index id : ids)
                mesh.nodes_.at(id).volume += nodeShare;
        }

        for (int k = 0; k < 3; ++k) {
            const Index a = ids[k];
            const Index b = ids[(k + 1) % 3];

            auto it = edgeMap.find(edgeKey(a, b));
            if (it == edgeMap.end()) {
                std::ostringstream os;
                os << "BoxGeometryBuilder: missing edge (" << a << ", " << b << ")";
                throw std::runtime_error(os.str());
            }

            Edge& edge = mesh.edges_.at(it->second);
            if (edge.length < kDegenerateTol)
                continue;

            const Real cot = cotangents[(k + 2) % 3];

            Real localCouple = 0.5 * cot * edge.length;
            if (cot < 0.0) {
                ++report.negativeCotangentCount;
                if (options.warnOnNegativeCotangent)
                    warnNegativeCotangent(cell.id, a, b, cot);

                if (options.edgeCouplingPolicy ==
                    EdgeCouplingPolicy::LocalPositiveFallback &&
                    options.fallbackNegativeCotangent) {
                    localCouple = area / (3.0 * edge.length);
                    ++report.fallbackCount;
                } else if (options.edgeCouplingPolicy ==
                           EdgeCouplingPolicy::LocalPositiveFallback) {
                    localCouple = 0.0;
                }
            }

            if (options.edgeCouplingPolicy ==
                EdgeCouplingPolicy::AssembledDelaunayFallback) {
                assembledRawCouples[it->second] += 0.5 * cot * edge.length;
                assembledCotangents[it->second] += cot;
                assembledFallbackCouples[it->second] += area / (3.0 * edge.length);
                if (cot < 0.0)
                    ++assembledNegativeContributions[it->second];
            } else {
                if (localCouple < 0.0)
                    localCouple = 0.0;
                edge.couple += localCouple;
            }
            if (cellMaterial)
                poissonCoefficients.at(cell.id)[k] = supplied.empty()
                    ? std::max(localCouple, Real{0}) / edge.length : supplied.at(cell.id).coefficients[k];
        }
    }

    if (options.edgeCouplingPolicy ==
        EdgeCouplingPolicy::AssembledDelaunayFallback) {
        for (Index edgeId = 0; edgeId < mesh.edges_.size(); ++edgeId) {
            Edge& edge = mesh.edges_[edgeId];
            if (assembledCotangents[edgeId] >= -kDelaunayCotangentTolerance) {
                edge.couple = std::max(assembledRawCouples[edgeId], 0.0);
                if (assembledNegativeContributions[edgeId] > 0)
                    ++report.edgeAggregationRepairCount;
                continue;
            }

            ++report.aggregatedNegativeEdgeCount;
            if (options.fallbackNegativeCotangent) {
                edge.couple = assembledFallbackCouples[edgeId];
                ++report.fallbackCount;
            } else {
                edge.couple = 0.0;
            }
        }
    }

    if (transfer || average) poissonCoefficients = generated.coefficients;
    mesh.poissonPermittivityPolicy_ = options.poissonPermittivityPolicy;
    mesh.poissonCellEdgeCoefficients_ = std::move(poissonCoefficients);
    for (const auto& node : mesh.nodes_)
        report.nodeVolumeSum += node.volume;
    return report;
}

} // namespace vela
