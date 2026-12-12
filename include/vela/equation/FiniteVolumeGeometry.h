#pragma once

#include "vela/equation/InterfaceAssemblyConfig.h"
#include "vela/equation/CellMaterials.h"
#include "vela/core/ArithmeticPrecision.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/mesh/BoxGeometryBuilder.h"
#include "vela/mesh/SignedAverageBox.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace vela::detail {

inline Real triangleArea(const DeviceMesh& mesh, const Cell& cell)
{
    if (cell.node_ids.size() < 3) return 0.0;

    const Node& a = mesh.getNode(cell.node_ids[0]);
    const Node& b = mesh.getNode(cell.node_ids[1]);
    const Node& c = mesh.getNode(cell.node_ids[2]);

    return 0.5 * std::abs((b.x - a.x) * (c.y - a.y) -
                          (c.x - a.x) * (b.y - a.y));
}


/// Return precomputed per-node control-volume areas.
inline std::vector<Real> computeNodeVolumes(const DeviceMesh& mesh)
{
    const Index N = mesh.numNodes();
    std::vector<Real> vol(N, 0.0);
    for (Index i = 0; i < N; ++i)
        vol[i] = mesh.getNode(i).volume;
    return vol;
}

/// Return precomputed per-edge box coupling lengths.
inline std::vector<Real> computeEdgeCouplings(const DeviceMesh& mesh)
{
    const Index E = mesh.numEdges();
    std::vector<Real> couple(E, 0.0);
    for (Index e = 0; e < E; ++e)
        couple[e] = mesh.getEdge(e).couple;
    return couple;
}

/// Return carrier-transport couplings, honoring explicit per-edge diagnostic
/// overrides while leaving the mesh electrostatic geometry untouched.
inline Real transportEdgeCouple(const Edge& edge)
{
    return edge.transport_couple >= 0.0
        ? edge.transport_couple
        : edge.couple;
}

inline std::vector<Real> computeTransportEdgeCouplings(const DeviceMesh& mesh)
{
    const Index E = mesh.numEdges();
    std::vector<Real> couple(E, 0.0);
    for (Index e = 0; e < E; ++e)
        couple[e] = transportEdgeCouple(mesh.getEdge(e));
    return couple;
}

/// Return a per-node max adjacent-edge scalar-gradient magnitude [scalar unit/m].
inline std::vector<Real> computeNodeScalarGradientMagnitudes(const VectorXd& value,
                                                            const DeviceMesh& mesh)
{
    std::vector<Real> maxField(mesh.numNodes(), 0.0);
    for (Index e = 0; e < mesh.numEdges(); ++e) {
        const Edge& edge = mesh.getEdge(e);
        if (edge.length <= 1.0e-30)
            continue;
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real edgeField = std::abs((value(j) - value(i)) / edge.length);
        maxField[edge.n0] = std::max(maxField[edge.n0], edgeField);
        maxField[edge.n1] = std::max(maxField[edge.n1], edgeField);
    }
    return maxField;
}


/// Build edge -> adjacent cell ids map.
inline const std::vector<std::vector<Index>>& buildEdgeCellMap(const DeviceMesh& mesh)
{
    return mesh.edgeCells();
}

/// Return one triangle's positive box-couple contribution to an edge.
/// This mirrors BoxGeometryBuilder's default cotangent plus barycentric
/// fallback policy, but keeps the contribution region-local for interface
/// assembly diagnostics.
inline Real cellLocalEdgeCoupling(const DeviceMesh& mesh,
                                  Index cellId,
                                  Index edgeId)
{
    const Cell& cell = mesh.getCell(cellId);
    const Edge& edge = mesh.getEdge(edgeId);
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3 ||
        edge.length <= 1.0e-30) {
        return 0.0;
    }

    Index opposite = mesh.numNodes();
    bool hasNode0 = false;
    bool hasNode1 = false;
    for (Index node : cell.node_ids) {
        hasNode0 = hasNode0 || node == edge.n0;
        hasNode1 = hasNode1 || node == edge.n1;
        if (node != edge.n0 && node != edge.n1)
            opposite = node;
    }
    if (!hasNode0 || !hasNode1 || opposite >= mesh.numNodes())
        return 0.0;

    const Node& a = mesh.getNode(edge.n0);
    const Node& b = mesh.getNode(edge.n1);
    const Node& o = mesh.getNode(opposite);
    const Real uX = a.x - o.x;
    const Real uY = a.y - o.y;
    const Real vX = b.x - o.x;
    const Real vY = b.y - o.y;
    const Real cross = std::abs(uX * vY - uY * vX);
    if (cross <= 1.0e-300)
        return 0.0;
    const Real cotangent = clampNearRightCotangent((uX * vX + uY * vY) / cross);
    if (cotangent < 0.0)
        return triangleArea(mesh, cell) / (3.0 * edge.length);
    return 0.5 * cotangent * edge.length;
}

inline Real cellBoxEdgeCoefficient(const DeviceMesh& mesh, Index cellId, Index edgeId)
{
    if (mesh.poissonPermittivityPolicy() != BoxGeometryBuilder::PoissonPermittivityPolicy::CellMaterial)
        throw std::invalid_argument("Element box transport requires cell_material geometry.");
    const auto& cell=mesh.getCell(cellId);const auto& edge=mesh.getEdge(edgeId);
    for (std::size_t k=0;k<3;++k) {
        const Index a=cell.node_ids[k],b=cell.node_ids[(k+1)%3];
        if ((a==edge.n0 && b==edge.n1)||(a==edge.n1 && b==edge.n0))
            return mesh.poissonCellEdgeCoefficients(cellId)[k];
    }
    throw std::logic_error("Element box edge/cell mismatch.");
}

// M(T,i) = 1/4 sum_{j in T} g(T,ij) |xi-xj|^2 in coordinate area units.
// These are averaging weights only; no equation source volume is changed.
inline std::array<Real,3> cellBoxNodeMeasures(const DeviceMesh& mesh,Index cellId)
{
    if (mesh.poissonPermittivityPolicy() != BoxGeometryBuilder::PoissonPermittivityPolicy::CellMaterial)
        throw std::invalid_argument("Element box measures require cell_material geometry.");
    const auto& cell=mesh.getCell(cellId);const auto& g=mesh.poissonCellEdgeCoefficients(cellId);
    std::array<vela::ArithmeticReal,3> measures{};
    for(std::size_t k=0;k<3;++k) {
        const auto& a=mesh.getNode(cell.node_ids[k]);const auto& b=mesh.getNode(cell.node_ids[(k+1)%3]);
        const vela::ArithmeticReal dx=(vela::ArithmeticReal)b.x-a.x,dy=(vela::ArithmeticReal)b.y-a.y;
        const vela::ArithmeticReal value=g[k]*(dx*dx+dy*dy)/4;
        measures[k]+=value;measures[(k+1)%3]+=value;
    }
    return {static_cast<Real>(measures[0]),static_cast<Real>(measures[1]),static_cast<Real>(measures[2])};
}


/// Sum only transport-material cell contributions to every primal edge.
inline std::vector<Real> computeTransportEdgeCouplings(
    const DeviceMesh& mesh,
    const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<Material>& cellMaterials)
{
    std::vector<Real> coupling(mesh.numEdges(), 0.0);
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        for (Index cellId : edgeCells.at(edgeId)) {
            const Material& material = cellMaterials.at(cellId);
            if (material.ni <= 0.0 && material.mun <= 0.0 &&
                material.mup <= 0.0) {
                continue;
            }
            coupling[edgeId] += cellLocalEdgeCoupling(mesh, cellId, edgeId);
        }
    }
    return coupling;
}

/// Sum barycentric node-volume shares only over transport-material cells.
// One effective geometry for assembly, terminal integration and diagnostics.
inline std::vector<Real> computeEffectiveTransportEdgeCouplings(
    const DeviceMesh& mesh, const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<Material>& cellMaterials,
    const RegionResolvedInterfaceAssemblyConfig& config)
{
    const auto& ratios = config.transportEdgeCouplingRatios;
    if (config.poissonChargeNodeVolume != "inherit" && config.poissonChargeNodeVolume != "signed_transport")
        throw std::invalid_argument("Unknown Poisson charge volume policy.");
    if (config.poissonChargeNodeVolume != "inherit" &&
        (config.poissonElectronTransportNodeVolume || config.poissonHoleTransportNodeVolume || config.poissonDopantTransportNodeVolume))
        throw std::invalid_argument("Charge volume policy conflicts with per-term volume flags.");
    if (config.transportEdgeGeometry != "inherit" && config.transportEdgeGeometry != "element_box")
        throw std::invalid_argument("Unknown transport edge geometry.");
    if (config.transportEdgeGeometry == "element_box") {
        if (config.transportEdgeCoupling || !ratios.empty())
            throw std::invalid_argument("element_box transport conflicts with legacy edge flag or explicit ratios.");
        std::vector<Real> result(mesh.numEdges(),0.);
        for(Index e=0;e<mesh.numEdges();++e)
            for(Index c:edgeCells.at(e)) {
                const auto& mat=cellMaterials.at(c);
                if(mat.ni>0 || mat.mun>0 || mat.mup>0)
                    result[e]+=cellBoxEdgeCoefficient(mesh,c,e)*mesh.getEdge(e).length;
            }
        return result;
    }
    if (!ratios.empty() && (config.transportEdgeCoupling ||
                           ratios.size() != mesh.edges().size()))
        throw std::invalid_argument("Transport edge ratios require one value per mesh edge and cannot combine with transport_edge_coupling.");
    auto result = config.transportEdgeCoupling
        ? computeTransportEdgeCouplings(mesh, edgeCells, cellMaterials)
        : computeTransportEdgeCouplings(mesh);
    for (std::size_t e = 0; e < ratios.size(); ++e) {
        if (!std::isfinite(ratios[e]) || ratios[e] < 0.0)
            throw std::invalid_argument("Transport edge ratios must be finite and nonnegative.");
        result[e] *= ratios[e];
    }
    return result;
}

inline std::vector<Real> computeTransportNodeVolumes(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials)
{
    std::vector<Real> volume(mesh.numNodes(), 0.0);
    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        const Material& material = cellMaterials.at(cellId);
        if (material.ni <= 0.0 && material.mun <= 0.0 &&
            material.mup <= 0.0) {
            continue;
        }
        const Cell& cell = mesh.getCell(cellId);
        const Real share = triangleArea(mesh, cell) / 3.0;
        for (Index node : cell.node_ids)
            volume.at(node) += share;
    }
    return volume;
}

/// Sum signed AverageBox shares only over transport-material cells.
inline std::vector<Real> computeTransportSignedAverageBoxNodeVolumes(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials)
{
    std::vector<Real> volume(mesh.numNodes(), 0.0);
    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        const Material& material = cellMaterials.at(cellId);
        if (material.ni <= 0.0 && material.mun <= 0.0 &&
            material.mup <= 0.0) {
            continue;
        }
        const Cell& cell = mesh.getCell(cellId);
        const auto measures = signedAverageBoxTriangleNodeMeasures(mesh, cell);
        for (std::size_t local = 0; local < 3; ++local)
            volume.at(cell.node_ids[local]) += measures[local];
    }
    return volume;
}


/// Replace historical node volumes by signed transport measures only on a
/// diagnostic topology support.  The boundary/contact scope contains every
/// external-boundary node plus the complete one-ring of every contact node.
inline std::vector<Real> computeScopedTransportSignedAverageBoxNodeVolumes(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials,
    const std::string& scope)
{
    const auto signedVolume =
        computeTransportSignedAverageBoxNodeVolumes(mesh, cellMaterials);
    if (scope == "all_transport_nodes")
        return signedVolume;
    if (scope != "external_boundary_contact_support") {
        throw std::invalid_argument(
            "signed AverageBox node-volume scope must be "
            "'all_transport_nodes' or "
            "'external_boundary_contact_support'");
    }

    std::vector<Real> volume = computeNodeVolumes(mesh);
    std::vector<bool> selected(mesh.numNodes(), false);
    const auto& edgeCells = buildEdgeCellMap(mesh);
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const Edge& edge = mesh.getEdge(edgeId);
        if (edgeCells.at(edgeId).size() == 1) {
            selected.at(edge.n0) = true;
            selected.at(edge.n1) = true;
        }
    }
    std::vector<bool> contactNodes(mesh.numNodes(), false);
    for (const Contact& contact : mesh.contacts()) {
        for (Index node : contact.node_ids)
            contactNodes.at(node) = true;
    }
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const Edge& edge = mesh.getEdge(edgeId);
        if (contactNodes.at(edge.n0) || contactNodes.at(edge.n1)) {
            selected.at(edge.n0) = true;
            selected.at(edge.n1) = true;
        }
    }
    for (Index node = 0; node < mesh.numNodes(); ++node) {
        if (selected.at(node))
            volume.at(node) = signedVolume.at(node);
    }
    return volume;
}

/// Return sum_c epsilon_c * couple_c for one edge [F].
inline Real regionResolvedPermittivityCoupling(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    const std::vector<std::vector<Index>>& edgeCells,
    Index edgeId)
{
    Real weighted = 0.0;
    for (Index cellId : edgeCells.at(edgeId)) {
        const Cell& cell = mesh.getCell(cellId);
        const Region& region = mesh.getRegion(cell.region_id);
        const Real epsilon =
            matdb.getMaterial(region.material).eps_r * constants::eps0;
        weighted += epsilon * cellLocalEdgeCoupling(mesh, cellId, edgeId);
    }
    return weighted;
}

inline std::vector<std::vector<Index>> buildCellEdgeMap(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh)
{
    std::vector<std::vector<Index>> cellEdges(static_cast<std::size_t>(mesh.numCells()));
    for (Index edgeId = 0; edgeId < edgeCells.size(); ++edgeId) {
        for (Index cellId : edgeCells[edgeId]) {
            if (cellId < mesh.numCells())
                cellEdges[static_cast<std::size_t>(cellId)].push_back(edgeId);
        }
    }
    return cellEdges;
}


inline std::vector<std::vector<Index>> buildNodeEdgeMap(
    const DeviceMesh& mesh)
{
    std::vector<std::vector<Index>> nodeEdges(
        static_cast<std::size_t>(mesh.numNodes()));
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const Edge& edge = mesh.getEdge(edgeId);
        nodeEdges[edge.n0].push_back(edgeId);
        nodeEdges[edge.n1].push_back(edgeId);
    }
    return nodeEdges;
}


/// Build node -> adjacent cell ids map.
inline std::vector<std::vector<Index>> buildNodeCellMap(const DeviceMesh& mesh)
{
    std::vector<std::vector<Index>> nodeCells(mesh.numNodes());
    for (Index c = 0; c < mesh.numCells(); ++c) {
        const Cell& cell = mesh.getCell(c);
        for (Index nodeId : cell.node_ids)
            nodeCells[nodeId].push_back(c);
    }
    return nodeCells;
}

// ---------------------------------------------------------------------------
// Material helpers
// ---------------------------------------------------------------------------

/// Return the average value of a material property over edge-adjacent cells.
/// Falls back to @p fallback only when the edge has no adjacent cells.
/// Throws if any adjacent cell references an unknown material.
inline Real edgeAvgMaterialProp(
    const std::vector<Index>& cells,
    const DeviceMesh&          mesh,
    const MaterialDatabase&    matdb,
    Real Material::*           prop,
    Real                       fallback)
{
    if (cells.empty()) return fallback;
    Real sum = 0.0;
    for (Index c : cells) {
        const auto& region = mesh.getRegion(mesh.getCell(c).region_id);
        sum += matdb.getMaterial(region.material).*prop;
    }
    return sum / static_cast<Real>(cells.size());
}

} // namespace vela::detail
