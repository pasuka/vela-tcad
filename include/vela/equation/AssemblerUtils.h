#pragma once
#include "vela/core/ArithmeticPrecision.h"
#include "vela/equation/IalTransport.h"

/**
 * @file AssemblerUtils.h
 * @brief Shared FVM assembly helpers used by PoissonAssembler and DDAssembler.
 *
 * All functions are free (non-member) to avoid duplication between assemblers.
 * Include this header from assembler .cpp files; do not expose it as part of
 * the public library API.
 */

#include "vela/core/Types.h"
#include "vela/core/PopulationDomainError.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/core/UnitScaling.h"
#include "vela/equation/ChargeSpec.h"
#include "vela/equation/DDAssembler.h"
#include "vela/equation/PoissonChargeVolume.h"
#include "vela/equation/Tri3LocalForwardAD.h"
#include "vela/discretization/ScharfetterGummel.h"
#include "vela/discretization/SgFluxArithmetic.h"
#include "vela/discretization/Tri3Operators.h"
#include "vela/discretization/Tri3CurrentReconstruction.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/numerics/SplitCoordinate.h"
#include "vela/mesh/ContactCell.h"
#include "vela/mesh/BoxGeometryBuilder.h"
#include "vela/material/Material.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/physics/DopingModel.h"
#include "vela/physics/ImpactIonizationModel.h"
#include "vela/physics/MobilityModel.h"
#include "vela/physics/ElementLombardi.h"
#include "vela/physics/BandgapNarrowing.h"
#include "vela/physics/CarrierStatistics.h"
#include "vela/physics/BandToBandTunnelingModel.h"
#include <Eigen/Sparse>
#include <algorithm>
#include <cstddef>
#include <functional>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <cmath>
#include <stdexcept>
#include <limits>
#include <string>
#include <string_view>
#include <utility>
#include <type_traits>
#include <optional>

namespace vela::detail {

inline Real physicalPotentialCentralDifferenceStep(
    Real physicalValue, Real potentialScale, Real relativeStep)
{
    return relativeStep * std::max(potentialScale, std::abs(physicalValue));
}


// ---------------------------------------------------------------------------
// Fixed and interface charge helpers
// ---------------------------------------------------------------------------

struct RegionPairKey {
    std::string first;
    std::string second;

    bool operator==(const RegionPairKey& other) const
    {
        return first == other.first && second == other.second;
    }
};

struct RegionPairKeyHash {
    std::size_t operator()(const RegionPairKey& key) const
    {
        const std::hash<std::string> hash;
        std::size_t seed = hash(key.first);
        seed ^= hash(key.second) + 0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U);
        return seed;
    }
};

inline RegionPairKey makeRegionPairKey(std::string a, std::string b)
{
    if (b < a)
        std::swap(a, b);
    return RegionPairKey{std::move(a), std::move(b)};
}

inline Real triangleArea(const DeviceMesh& mesh, const Cell& cell)
{
    if (cell.node_ids.size() < 3) return 0.0;

    const Node& a = mesh.getNode(cell.node_ids[0]);
    const Node& b = mesh.getNode(cell.node_ids[1]);
    const Node& c = mesh.getNode(cell.node_ids[2]);

    return 0.5 * std::abs((b.x - a.x) * (c.y - a.y) -
                          (c.x - a.x) * (b.y - a.y));
}

inline std::unordered_map<std::string, Real> fixedChargeByRegion(
    const std::vector<RegionFixedChargeSpec>& fixedCharges,
    const std::string& context)
{
    std::unordered_map<std::string, Real> fixedByRegion;
    for (const auto& spec : fixedCharges) {
        const auto [_, inserted] = fixedByRegion.emplace(spec.region, spec.fixedCharge);
        if (!inserted)
            throw std::invalid_argument(
                context + ": duplicate fixed_charge_m3 for region '" + spec.region + "'.");
    }
    return fixedByRegion;
}

inline std::unordered_map<RegionPairKey, Real, RegionPairKeyHash> sheetChargeByRegionPair(
    const std::vector<InterfaceSheetChargeSpec>& sheetCharges)
{
    std::unordered_map<RegionPairKey, Real, RegionPairKeyHash> sheetByRegionPair;
    for (const auto& spec : sheetCharges)
        sheetByRegionPair[makeRegionPairKey(spec.region0, spec.region1)] += spec.totalSheetCharge();
    return sheetByRegionPair;
}

inline VectorXd computeFixedAndInterfaceChargeRhs(
    const DeviceMesh& mesh,
    const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<RegionFixedChargeSpec>& fixedCharges,
    const std::vector<InterfaceSheetChargeSpec>& sheetCharges,
    const std::string& context,
    Real chargeAreaFactor = 1.0,
    Real chargeLineFactor = 1.0)
{
    VectorXd contribution = VectorXd::Zero(static_cast<int>(mesh.numNodes()));

    const auto fixedByRegion = fixedChargeByRegion(fixedCharges, context);
    if (!fixedByRegion.empty()) {
        for (Index c = 0; c < mesh.numCells(); ++c) {
            const Cell& cell = mesh.getCell(c);
            const Region& region = mesh.getRegion(cell.region_id);
            auto it = fixedByRegion.find(region.name);
            if (it == fixedByRegion.end()) continue;

            const Real nodeCharge = constants::q * it->second * triangleArea(mesh, cell) *
                chargeAreaFactor / 3.0;
            for (Index nid : cell.node_ids)
                contribution(static_cast<int>(nid)) += nodeCharge;
        }
    }

    const auto sheetByRegionPair = sheetChargeByRegionPair(sheetCharges);
    if (!sheetByRegionPair.empty()) {
        for (Index e = 0; e < mesh.numEdges(); ++e) {
            const auto& cells = edgeCells[e];
            if (cells.size() != 2) continue;

            const Region& r0 = mesh.getRegion(mesh.getCell(cells[0]).region_id);
            const Region& r1 = mesh.getRegion(mesh.getCell(cells[1]).region_id);
            const auto it = sheetByRegionPair.find(makeRegionPairKey(r0.name, r1.name));
            if (it == sheetByRegionPair.end()) continue;

            const Edge& edge = mesh.getEdge(e);
            const Real endpointCharge = constants::q * it->second * edge.length *
                chargeLineFactor * 0.5;
            contribution(static_cast<int>(edge.n0)) += endpointCharge;
            contribution(static_cast<int>(edge.n1)) += endpointCharge;
        }
    }

    return contribution;
}

inline void addFixedAndInterfaceChargeToRhs(
    const DeviceMesh& mesh,
    const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<RegionFixedChargeSpec>& fixedCharges,
    const std::vector<InterfaceSheetChargeSpec>& sheetCharges,
    VectorXd& rhs,
    const std::string& context,
    Real chargeAreaFactor = 1.0,
    Real chargeLineFactor = 1.0)
{
    rhs += computeFixedAndInterfaceChargeRhs(
        mesh, edgeCells, fixedCharges, sheetCharges, context,
        chargeAreaFactor, chargeLineFactor);
}

// ---------------------------------------------------------------------------
// Geometry helpers
// ---------------------------------------------------------------------------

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

/// Return a per-node Sentaurus-like cell-gradient electric-field magnitude [V/m].
inline std::vector<Real> computeNodeElectricFields(const VectorXd& psi, const DeviceMesh& mesh, Real fieldFactor = 1.0);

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

inline void validateElementBoxMobilityContext(const DeviceMesh& mesh,
    const MobilityModelConfig& mobility,const RegionResolvedInterfaceAssemblyConfig& assembly)
{
    if (mobility.edgeAveraging == "legacy" || mobility.edgeAveraging == "auto")
        return;
    const bool modelSupported =
        (mobility.edgeAveraging=="element_box" && (mobility.model=="constant" || mobility.model=="masetti")) ||
        (mobility.edgeAveraging=="element_box_phumob" && mobility.model=="phumob") ||
        (mobility.edgeAveraging == "element_box_masetti" && mobility.model == "masetti_field_lombardi") ||
        usesElementDistanceLombardi(mobility) || usesMasettiElementHighField(mobility);
    if(!modelSupported ||
       mobility.dopingConcentrationBasis!="total_impurity" ||
       assembly.transportEdgeGeometry!="element_box" ||
       mesh.poissonPermittivityPolicy()!=BoxGeometryBuilder::PoissonPermittivityPolicy::CellMaterial)
        throw std::invalid_argument("Box mobility requires a supported mobility profile, nodal total_impurity, element_box transport, and cell_material geometry.");
    if(usesElementDistanceLombardi(mobility) && (!mobility.surface.surfaceRegion.empty() || !mobility.surface.surfaceInterface.empty()))
        throw std::invalid_argument("Element Lombardi custom interface selectors are not qualified");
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

/// Return the signed circumcentric (Sentaurus AverageBox) shares of a Tri3 cell.
inline std::array<Real, 3> signedAverageBoxTriangleNodeMeasures(
    const DeviceMesh& mesh,
    const Cell& cell)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3) {
        throw std::invalid_argument(
            "signed AverageBox node measures require a Tri3 cell");
    }

    const std::array<const Node*, 3> nodes = {
        &mesh.getNode(cell.node_ids[0]),
        &mesh.getNode(cell.node_ids[1]),
        &mesh.getNode(cell.node_ids[2])};
    const auto squaredDistance = [&](int a, int b) {
        const Real dx = nodes[static_cast<std::size_t>(b)]->x -
                        nodes[static_cast<std::size_t>(a)]->x;
        const Real dy = nodes[static_cast<std::size_t>(b)]->y -
                        nodes[static_cast<std::size_t>(a)]->y;
        return dx * dx + dy * dy;
    };
    const auto cotangent = [&](int vertex, int a, int b) {
        const Node& center = *nodes[static_cast<std::size_t>(vertex)];
        const Node& first = *nodes[static_cast<std::size_t>(a)];
        const Node& second = *nodes[static_cast<std::size_t>(b)];
        const Real uX = first.x - center.x;
        const Real uY = first.y - center.y;
        const Real vX = second.x - center.x;
        const Real vY = second.y - center.y;
        const Real cross = std::abs(uX * vY - uY * vX);
        if (cross <= 1.0e-300) {
            throw std::invalid_argument(
                "degenerate triangle cannot form signed AverageBox measure");
        }
        return (uX * vX + uY * vY) / cross;
    };

    std::array<Real, 3> measures{};
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;
        const int k = (i + 2) % 3;
        measures[static_cast<std::size_t>(i)] = 0.125 * (
            squaredDistance(i, k) * cotangent(j, i, k) +
            squaredDistance(i, j) * cotangent(k, i, j));
    }
    return measures;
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

// Independent SRH measure; never rewrites Poisson, mesh or other sources.
inline std::vector<Real> computeSrhNodeVolumes(
    const DeviceMesh& mesh, const std::vector<Material>& materials,
    const std::vector<Real>& legacy, const RegionResolvedInterfaceAssemblyConfig& config)
{
    const Real f = config.srhSignedTransportVolumeFraction;
    if (!std::isfinite(f) || std::abs(f) > 1.0)
        throw std::invalid_argument("SRH volume fraction must be finite and in [-1,1].");
    if (f == 0.0) return legacy;
    if (config.transportNodeVolume || config.transportSignedAverageBoxNodeVolume)
        throw std::invalid_argument("SRH-only volume cannot combine with global continuity volume flags.");
    const auto target = computeTransportSignedAverageBoxNodeVolumes(mesh, materials);
    auto result = legacy;
    for (Index i=0; i<mesh.numNodes(); ++i) {
        result[i] = f == 1.0 ? target[i] : legacy[i] + f*(target[i]-legacy[i]);
        if (!std::isfinite(result[i]) || result[i] < 0.0)
            throw std::invalid_argument("SRH blended node volume must be finite and nonnegative.");
    }
    return result;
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


/// Build one temperature-adjusted material per mesh cell for hot-path reuse.
inline std::vector<Material> buildCellMaterials(const DeviceMesh&       mesh,
                                                const MaterialDatabase& matdb,
                                                Real                    temperature_K)
{
    std::vector<Material> materials;
    materials.reserve(mesh.numCells());
    for (Index c = 0; c < mesh.numCells(); ++c) {
        const auto& region = mesh.getRegion(mesh.getCell(c).region_id);
        materials.push_back(matdb.getMaterial(region.material, temperature_K));
    }
    return materials;
}


inline Real cellCentroidPotential(const DeviceMesh& mesh, const VectorXd& psi, Index cellId)
{
    const Cell& cell = mesh.getCell(cellId);
    if (cell.node_ids.empty())
        return std::numeric_limits<Real>::quiet_NaN();

    Real sum = 0.0;
    for (Index nodeId : cell.node_ids)
        sum += psi(static_cast<int>(nodeId));
    return sum / static_cast<Real>(cell.node_ids.size());
}

inline std::pair<Real, Real> cellCentroid(const DeviceMesh& mesh, Index cellId)
{
    const Cell& cell = mesh.getCell(cellId);
    if (cell.node_ids.empty())
        return {std::numeric_limits<Real>::quiet_NaN(),
                std::numeric_limits<Real>::quiet_NaN()};

    Real x = 0.0;
    Real y = 0.0;
    for (Index nodeId : cell.node_ids) {
        const Node& node = mesh.getNode(nodeId);
        x += node.x;
        y += node.y;
    }
    const Real invCount = 1.0 / static_cast<Real>(cell.node_ids.size());
    return {x * invCount, y * invCount};
}

inline Real estimateSurfaceNormalField(const std::vector<Index>& cells,
                                       const DeviceMesh& mesh,
                                       const VectorXd& psi,
                                       Index edgeId,
                                       Index cellId)
{
    const Edge& edge = mesh.getEdge(edgeId);
    if (edge.length <= 1.0e-30)
        return std::numeric_limits<Real>::quiet_NaN();

    const Node& n0 = mesh.getNode(edge.n0);
    const Node& n1 = mesh.getNode(edge.n1);
    const Real normalX = -(n1.y - n0.y) / edge.length;
    const Real normalY =  (n1.x - n0.x) / edge.length;

    const auto [cx, cy] = cellCentroid(mesh, cellId);
    const Real cellPhi = cellCentroidPotential(mesh, psi, cellId);
    if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cellPhi))
        return std::numeric_limits<Real>::quiet_NaN();

    Real maxField = std::numeric_limits<Real>::quiet_NaN();
    for (Index otherCellId : cells) {
        if (otherCellId == cellId)
            continue;
        const auto [ox, oy] = cellCentroid(mesh, otherCellId);
        const Real otherPhi = cellCentroidPotential(mesh, psi, otherCellId);
        if (!std::isfinite(ox) || !std::isfinite(oy) || !std::isfinite(otherPhi))
            continue;
        const Real normalDistance = std::abs((ox - cx) * normalX + (oy - cy) * normalY);
        if (normalDistance <= 1.0e-30)
            continue;
        const Real field = std::abs((otherPhi - cellPhi) / normalDistance);
        if (!std::isfinite(maxField) || field > maxField)
            maxField = field;
    }
    if (std::isfinite(maxField))
        return maxField;

    const Real edgePhi = 0.5 * (psi(static_cast<int>(edge.n0)) + psi(static_cast<int>(edge.n1)));
    const Real mx = 0.5 * (n0.x + n1.x);
    const Real my = 0.5 * (n0.y + n1.y);
    const Real normalDistance = std::abs((cx - mx) * normalX + (cy - my) * normalY);
    if (normalDistance <= 1.0e-30)
        return std::numeric_limits<Real>::quiet_NaN();
    return std::abs((cellPhi - edgePhi) / normalDistance);
}

inline Real estimateSurfaceDistance(const DeviceMesh& mesh,
                                    Index edgeId,
                                    Index cellId)
{
    const Edge& edge = mesh.getEdge(edgeId);
    if (edge.length <= 1.0e-30)
        return std::numeric_limits<Real>::quiet_NaN();
    const Node& n0 = mesh.getNode(edge.n0);
    const Node& n1 = mesh.getNode(edge.n1);
    const Real normalX = -(n1.y - n0.y) / edge.length;
    const Real normalY =  (n1.x - n0.x) / edge.length;
    const auto [cx, cy] = cellCentroid(mesh, cellId);
    const Real mx = 0.5 * (n0.x + n1.x);
    const Real my = 0.5 * (n0.y + n1.y);
    return std::abs((cx - mx) * normalX + (cy - my) * normalY);
}

template <typename ValueAt>
inline Point2 cellScalarGradient(
    const DeviceMesh& mesh,
    const Cell&       cell,
    ValueAt&&         valueAt,
    bool&             valid,
    Real&             area);

inline std::pair<Real, Real> nearestSurfaceFieldAndDistanceForCell(
    const DeviceMesh& mesh,
    const std::vector<std::vector<Index>>& edgeCells,
    const VectorXd& psi,
    Index cellId,
    const MobilityModelConfig& mobilityConfig,
    Real fieldFactor)
{
    const Cell& cell = mesh.getCell(cellId);
    const Region& region = mesh.getRegion(cell.region_id);
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        return {std::numeric_limits<Real>::quiet_NaN(),
                std::numeric_limits<Real>::quiet_NaN()};
    const Node& p0 = mesh.getNode(cell.node_ids[0]);
    const Node& p1 = mesh.getNode(cell.node_ids[1]);
    const Node& p2 = mesh.getNode(cell.node_ids[2]);
    const Real dx10 = p1.x - p0.x;
    const Real dy10 = p1.y - p0.y;
    const Real dx20 = p2.x - p0.x;
    const Real dy20 = p2.y - p0.y;
    const Real det = dx10 * dy20 - dy10 * dx20;
    if (std::abs(det) <= 1.0e-300)
        return {std::numeric_limits<Real>::quiet_NaN(),
                std::numeric_limits<Real>::quiet_NaN()};
    const Real dv10 = psi(static_cast<int>(cell.node_ids[1])) -
        psi(static_cast<int>(cell.node_ids[0]));
    const Real dv20 = psi(static_cast<int>(cell.node_ids[2])) -
        psi(static_cast<int>(cell.node_ids[0]));
    const Point2 gradient{
        (dv10 * dy20 - dv20 * dy10) / det,
        (dx10 * dv20 - dx20 * dv10) / det};

    Real nearestDistance = std::numeric_limits<Real>::infinity();
    Real nearestField = std::numeric_limits<Real>::quiet_NaN();
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const Edge& edge = mesh.getEdge(edgeId);
        std::vector<std::string> adjacentRegions;
        for (Index candidateCell : edgeCells.at(edgeId))
            adjacentRegions.push_back(
                mesh.getRegion(mesh.getCell(candidateCell).region_id).name);
        if (!surfaceMobilityAppliesToRegionPair(
                mobilityConfig, region.name, adjacentRegions))
            continue;
        const Node& a = mesh.getNode(edge.n0);
        const Node& b = mesh.getNode(edge.n1);
        if (edge.length <= 1.0e-30)
            continue;
        const Point2 normal{-(b.y - a.y) / edge.length,
                             (b.x - a.x) / edge.length};
        const auto [cx, cy] = cellCentroid(mesh, cellId);
        const Real abx = b.x - a.x;
        const Real aby = b.y - a.y;
        const Real projection = std::clamp(
            ((cx - a.x) * abx + (cy - a.y) * aby) /
                (edge.length * edge.length),
            0.0, 1.0);
        const Real nearestX = a.x + projection * abx;
        const Real nearestY = a.y + projection * aby;
        const Real distance = std::hypot(cx - nearestX, cy - nearestY);
        if (distance < nearestDistance) {
            nearestDistance = distance;
            // IALMob uses the gradient of true interface distance. Beyond a
            // finite segment endpoint this is radial, not its line normal.
            const Point2 distanceGradient = isIALMobilityModel(mobilityConfig) && distance > 0.0
                ? Point2{(cx - nearestX) / distance, (cy - nearestY) / distance}
                : normal;
            nearestField = std::abs(gradient.dot(distanceGradient)) * fieldFactor;
        }
    }
    return {nearestField, nearestDistance};
}

inline bool isTransportMaterial(const Material& material);

inline void updateElementHighFieldGeometry(MobilityModelConfig& config,
    const DeviceMesh& mesh,const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<Material>& materials) {
    const bool partialLayer = usesElementHighField(config);
    const bool interfaceParallel = config.usesInterfaceParallelHighField();
    if ((!partialLayer && !usesMasettiElementHighField(config)) ||
        config.highFieldCells.size() == mesh.numCells()) return;
    if (!config.jacobianFieldDerivatives ||
        (config.highFieldDrivingForce != "quasi_fermi_gradient" && !(partialLayer && interfaceParallel)))
        throw std::invalid_argument("Element HFS requires a supported driving force and full derivatives");
    if (interfaceParallel && (config.surface.cellNormalX.size() != mesh.numCells() ||
                             config.surface.cellNormalY.size() != mesh.numCells()))
        throw std::invalid_argument("Interface-parallel HFS requires initialized surface geometry");
    const auto cellEdges = partialLayer ? buildCellEdgeMap(edgeCells,mesh)
                                       : std::vector<std::vector<Index>>{};
    const auto contact = contactNodeMask(mesh);
    config.highFieldCells.resize(mesh.numCells());
    for(Index cid=0;cid<mesh.numCells();++cid) {
        if(!isTransportMaterial(materials.at(cid)))continue;
        if(partialLayer && materials.at(cid).temperature_K.value_or(300.)!=300.)
            throw std::invalid_argument("Element HFS currently qualifies 300 K only");
        const auto& cell=mesh.getCell(cid);auto& out=config.highFieldCells[cid];
        if(cell.node_ids.size()!=3)throw std::invalid_argument("Element HFS requires triangles");
        out.contact=cellTouchesContact(cell,contact);
        const auto& a=mesh.getNode(cell.node_ids[0]);const auto& b=mesh.getNode(cell.node_ids[1]);const auto& c=mesh.getNode(cell.node_ids[2]);
        Real x1=b.x-a.x,y1=b.y-a.y,x2=c.x-a.x,y2=c.y-a.y,det=x1*y2-x2*y1;
        if(det==0.)throw std::invalid_argument("Degenerate HFS cell");
        Point2 g1{y2/det,-x2/det},g2{-y1/det,x1/det};
        const Real f = config.surface.coordinateFieldFactor;
        if (interfaceParallel) {
            // Reuse the P1 gradient of the true interface distance used by
            // element Enormal. Renormalizing it changes the response at corners.
            const Point2 normal{config.surface.cellNormalX[cid], config.surface.cellNormalY[cid]};
            const Point2 h1 = g1 - normal * normal.dot(g1);
            const Point2 h2 = g2 - normal * normal.dot(g2);
            out.interfaceStencil = {h1.x()*f, h1.y()*f, h2.x()*f, h2.y()*f};
        }
        // PartialLayer: intersect all true boundary tangents. A contact vertex
        // overrides the projection and selects the complete electric gradient.
        bool projected=false,corner=false;Point2 tangent=Point2::Zero();
        if(partialLayer && !out.contact)for(Index e:cellEdges[cid]) {
            int transport=0;for(Index k:edgeCells[e])if(isTransportMaterial(materials[k]))++transport;
            if(transport!=1)continue;
            const auto& edge=mesh.getEdge(e);const auto& p=mesh.getNode(edge.n0);const auto& q=mesh.getNode(edge.n1);
            Point2 t{q.x-p.x,q.y-p.y};t.normalize();
            if(projected && std::abs(t.x()*tangent.y()-t.y()*tangent.x())>1e-12)corner=true;
            tangent=t;projected=true;
        }
        if(corner){g1.setZero();g2.setZero();}
        else if(projected){g1=tangent*tangent.dot(g1);g2=tangent*tangent.dot(g2);}
        out.stencil={g1.x()*f,g1.y()*f,g2.x()*f,g2.y()*f};
    }
}

struct ElementHighFieldDrive {
    Real field = 0.;
    std::array<Real, 3> derivative{};
    bool electric = false;
};
inline ElementHighFieldDrive elementHighFieldDrive(const MobilityModelConfig& config,
    const DeviceMesh& mesh,Index cid,const VectorXd& psi,const VectorXd* qf) {
    const auto& g=config.highFieldCells.at(cid);const auto& cell=mesh.getCell(cid);
    const bool interfaceParallel = config.usesInterfaceParallelHighField();
    const bool useElectric = interfaceParallel ||
        (g.contact && config.useElectricFieldAtGradQfContacts(true));
    if(!useElectric && (!qf || qf->size()!=psi.size()))throw std::invalid_argument("Element HFS requires live physical quasi-Fermi potentials");
    const auto& z=useElectric?psi:*qf;auto i=cell.node_ids[0],j=cell.node_ids[1],k=cell.node_ids[2];
    const auto& s = interfaceParallel ? g.interfaceStencil : g.stencil;
    const auto [gx, gy] = tri3Gradient(std::array<Real, 3>{z(i), z(j), z(k)}, s);
    ElementHighFieldDrive out;out.electric=useElectric;out.field=std::hypot(gx,gy);
    const bool differentiable = usesMasettiElementHighField(config)
        ? out.field > 0.0 : out.field >= 100. / config.internalFieldToVPerM;
    if (differentiable) {
        out.derivative[1]=(gx*s[0]+gy*s[1])/out.field;
        out.derivative[2]=(gx*s[2]+gy*s[3])/out.field;
        out.derivative[0]=-out.derivative[1]-out.derivative[2];
    }
    return out;
}

inline void updateSurfaceMobilityCellGeometry(
    MobilityModelConfig& config,
    const DeviceMesh& mesh,
    const std::vector<std::vector<Index>>& edgeCells,
    const VectorXd& psi,
    Real fieldFactor,
    const std::vector<Material>* cellMaterials = nullptr)
{
    if (!isSurfaceMobilityModel(config))
        return;
    if (config.surface.cellNormalX.size() != mesh.numCells() ||
        config.surface.cellNormalY.size() != mesh.numCells() ||
        config.surface.cellDistances.size() != mesh.numCells()) {
        config.surface.cellNormalX.assign(
            mesh.numCells(), std::numeric_limits<Real>::quiet_NaN());
        config.surface.cellNormalY.assign(
            mesh.numCells(), std::numeric_limits<Real>::quiet_NaN());
        config.surface.cellDistances.assign(
            mesh.numCells(), std::numeric_limits<Real>::quiet_NaN());
        struct InterfaceSegment {
            Real ax;
            Real ay;
            Real bx;
            Real by;
            Real nx;
            Real ny;
            std::vector<std::string> regions;
        };
        std::vector<InterfaceSegment> interfaces;
        for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
            const Edge& edge = mesh.getEdge(edgeId);
            std::vector<std::string> regions;
            for (Index adjacentCell : edgeCells.at(edgeId))
                regions.push_back(mesh.getRegion(
                    mesh.getCell(adjacentCell).region_id).name);
            if (regions.size() < 2 || edge.length <= 1.0e-30)
                continue;
            // With no explicit selector, Sentaurus Enormal uses the nearest
            // semiconductor/insulator interface.  Do not treat boundaries
            // between two transport regions as surface-scattering geometry.
            if (config.surface.surfaceInterface.empty() &&
                cellMaterials != nullptr) {
                bool hasTransport = false;
                bool hasInsulator = false;
                for (Index adjacentCell : edgeCells.at(edgeId)) {
                    const Material& material = cellMaterials->at(
                        static_cast<std::size_t>(adjacentCell));
                    const bool transport = material.mun > 0.0 || material.mup > 0.0;
                    hasTransport = hasTransport || transport;
                    hasInsulator = hasInsulator || !transport;
                }
                if (!hasTransport || !hasInsulator)
                    continue;
            }
            // A configured interface is an exact physical selector, not only
            // a per-cell applicability test.  Filter the geometry candidates
            // here so internal same-region edges do not participate in the
            // nearest-interface search.  This also changes the preprocessing
            // cost from O(cells * all_edges) to O(cells * selected_interface).
            if (!config.surface.surfaceInterface.empty()) {
                if (config.surface.surfaceInterface.size() != 2)
                    throw std::invalid_argument(
                        "surface mobility surface_interface must contain exactly two region names.");
                const std::string& interfaceA =
                    config.surface.surfaceInterface.at(0);
                const std::string& interfaceB =
                    config.surface.surfaceInterface.at(1);
                const bool hasA = std::find(
                    regions.begin(), regions.end(), interfaceA) != regions.end();
                const bool hasB = std::find(
                    regions.begin(), regions.end(), interfaceB) != regions.end();
                if (!hasA || !hasB)
                    continue;
            }
            const Node& a = mesh.getNode(edge.n0);
            const Node& b = mesh.getNode(edge.n1);
            interfaces.push_back({
                a.x, a.y, b.x, b.y,
                -(b.y - a.y) / edge.length,
                 (b.x - a.x) / edge.length,
                std::move(regions)});
        }
        if(usesElementDistanceLombardi(config)) {
            if(interfaces.empty())throw std::invalid_argument("Element Lombardi requires a semiconductor-insulator interface");
            config.surface.nodeDistances.assign(mesh.numNodes(),std::numeric_limits<Real>::infinity());
            for(Index n=0;n<mesh.numNodes();++n) {
                const auto& point=mesh.getNode(n);
                for(const auto& s:interfaces) {
                    Real dx=s.bx-s.ax,dy=s.by-s.ay;
                    Real t=std::clamp(((point.x-s.ax)*dx+(point.y-s.ay)*dy)/(dx*dx+dy*dy),0.,1.);
                    config.surface.nodeDistances[n]=std::min(config.surface.nodeDistances[n],std::hypot(point.x-s.ax-t*dx,point.y-s.ay-t*dy));
                }
            }
        }
        // Applicability depends on the region and fixed interface selectors,
        // not on the cell. Preserve interface order for nearest-distance ties.
        std::unordered_map<Index,std::vector<const InterfaceSegment*>> interfacesByRegion;
        for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
            const Region& region = mesh.getRegion(mesh.getCell(cellId).region_id);
            if(usesElementDistanceLombardi(config)) {
                const auto& cell=mesh.getCell(cellId);
                if(cell.type!=CellType::Tri3 || cell.node_ids.size()!=3)throw std::invalid_argument("Element Lombardi requires triangles");
                const auto& p0=mesh.getNode(cell.node_ids[0]);const auto& p1=mesh.getNode(cell.node_ids[1]);const auto& p2=mesh.getNode(cell.node_ids[2]);
                Real x1=p1.x-p0.x,y1=p1.y-p0.y,x2=p2.x-p0.x,y2=p2.y-p0.y,det=x1*y2-x2*y1;
                if(std::abs(det)<1e-300)throw std::invalid_argument("Degenerate element Lombardi triangle");
                const auto& distance=config.surface.nodeDistances;
                Real d0=distance[cell.node_ids[0]],d1=distance[cell.node_ids[1]]-d0,d2=distance[cell.node_ids[2]]-d0;
                config.surface.cellNormalX[cellId]=(d1*y2-d2*y1)/det;
                config.surface.cellNormalY[cellId]=(x1*d2-x2*d1)/det;
                config.surface.cellDistances[cellId]=d0+(d1+d2)/3;
                continue;
            }
            const auto [cx, cy] = cellCentroid(mesh, cellId);
            Real nearest = std::numeric_limits<Real>::infinity();
            const Index regionId=mesh.getCell(cellId).region_id;
            auto [applicable,inserted]=interfacesByRegion.try_emplace(regionId);
            if(inserted)for(const auto& segment:interfaces)
                if(surfaceMobilityAppliesToRegionPair(config,region.name,segment.regions))
                    applicable->second.push_back(&segment);
            for (const InterfaceSegment* candidate : applicable->second) {
                const InterfaceSegment& segment=*candidate;
                const Real abx = segment.bx - segment.ax;
                const Real aby = segment.by - segment.ay;
                const Real length2 = abx * abx + aby * aby;
                const Real projection = std::clamp(
                    ((cx - segment.ax) * abx + (cy - segment.ay) * aby) /
                        length2,
                    0.0, 1.0);
                const Real nearestX = segment.ax + projection * abx;
                const Real nearestY = segment.ay + projection * aby;
                const Real distance = std::hypot(cx - nearestX, cy - nearestY);
                if (distance < nearest) {
                    nearest = distance;
                    const bool distanceNormal = isIALMobilityModel(config) && distance > 0.0;
                    config.surface.cellNormalX[cellId] = distanceNormal
                        ? (cx - nearestX) / distance : segment.nx;
                    config.surface.cellNormalY[cellId] = distanceNormal
                        ? (cy - nearestY) / distance : segment.ny;
                    config.surface.cellDistances[cellId] = distance;
                }
            }
        }
    }
    if (usesElementHighField(config)) {
        if (!cellMaterials)
            throw std::invalid_argument("HFS requires material geometry");
        updateElementHighFieldGeometry(config, mesh, edgeCells, *cellMaterials);
    }
    config.surface.cellNormalFields.assign(
        mesh.numCells(), std::numeric_limits<Real>::quiet_NaN());
    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        if (!std::isfinite(config.surface.cellNormalX[cellId]) ||
            !std::isfinite(config.surface.cellNormalY[cellId]))
            continue;
        bool validGradient = false;
        Real doubleArea = 0.0;
        const Point2 gradient = cellScalarGradient(
            mesh, mesh.getCell(cellId), [&](Index node) {
                return psi(static_cast<int>(node));
            }, validGradient, doubleArea);
        if (!validGradient)
            continue;
        config.surface.cellNormalFields[cellId] = std::abs(
            gradient.x() * config.surface.cellNormalX[cellId] +
            gradient.y() * config.surface.cellNormalY[cellId]) * fieldFactor;
    }
}

inline Real liveSurfaceNormalFieldForCell(
    const MobilityModelConfig& config,
    const DeviceMesh& mesh,
    const VectorXd& psi,
    Index cellId,
    const VectorXd* psiLow = nullptr)
{
    if (cellId >= config.surface.cellNormalX.size() ||
        cellId >= config.surface.cellNormalY.size() ||
        !std::isfinite(config.surface.cellNormalX[cellId]) ||
        !std::isfinite(config.surface.cellNormalY[cellId])) {
        return std::numeric_limits<Real>::quiet_NaN();
    }
    const Cell& cell = mesh.getCell(cellId);
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        return std::numeric_limits<Real>::quiet_NaN();
    const Node& p0 = mesh.getNode(cell.node_ids[0]);
    const Node& p1 = mesh.getNode(cell.node_ids[1]);
    const Node& p2 = mesh.getNode(cell.node_ids[2]);
    const Real dx10 = p1.x - p0.x;
    const Real dy10 = p1.y - p0.y;
    const Real dx20 = p2.x - p0.x;
    const Real dy20 = p2.y - p0.y;
    const Real det = dx10 * dy20 - dy10 * dx20;
    if (std::abs(det) <= 1.0e-300)
        return std::numeric_limits<Real>::quiet_NaN();
    if (psiLow) {
        using numerics::SplitCoordinate;
        const auto drop = [&](Index to) {
            const Index from = cell.node_ids[0];
            return SplitCoordinate::sum(psi[to], -psi[from])
                .added(SplitCoordinate::sum((*psiLow)[to], -(*psiLow)[from]));
        };
        const Real nx = config.surface.cellNormalX[cellId];
        const Real ny = config.surface.cellNormalY[cellId];
        const auto alongFirst = SplitCoordinate::sum(dy20 * nx, -dx20 * ny);
        const auto alongSecond = SplitCoordinate::sum(dx10 * ny, -dy10 * nx);
        // Round the projected field only after combining the two potential drops.
        return std::abs(drop(cell.node_ids[1]).multiplied(alongFirst)
            .added(drop(cell.node_ids[2]).multiplied(alongSecond))
            .divided(det).scaled(config.surface.coordinateFieldFactor).hi);
    }
    const Real dv10 = psi(static_cast<int>(cell.node_ids[1])) -
        psi(static_cast<int>(cell.node_ids[0]));
    const Real dv20 = psi(static_cast<int>(cell.node_ids[2])) -
        psi(static_cast<int>(cell.node_ids[0]));
    const Real gradientX = (dv10 * dy20 - dv20 * dy10) / det;
    const Real gradientY = (dx10 * dv20 - dx20 * dv10) / det;
    return std::abs(
        gradientX * config.surface.cellNormalX[cellId] +
        gradientY * config.surface.cellNormalY[cellId]) *
        config.surface.coordinateFieldFactor;
}

inline Real cellAverageTotalImpurity(const DeviceMesh& mesh,
                                     const DopingModel& doping,
                                     Index cellId)
{
    const Cell& cell = mesh.getCell(cellId);
    if (cell.node_ids.empty())
        return 0.0;
    Real sum = 0.0;
    for (Index nodeId : cell.node_ids)
        sum += doping.totalImpurity(nodeId);
    return sum / static_cast<Real>(cell.node_ids.size());
}

inline Real edgeMobilityDopingConcentration(
    const DeviceMesh& mesh,
    const DopingModel& doping,
    const Edge& edge,
    Index cellId,
    const MobilityModelConfig* config)
{
    const std::string_view basis = config != nullptr
        ? std::string_view(config->dopingConcentrationBasis)
        : "net_doping";
    if (basis == "total_impurity") {
        return 0.5 * (doping.totalImpurity(edge.n0) +
                      doping.totalImpurity(edge.n1));
    }
    if (basis == "cell_reconstructed_total_impurity")
        return cellAverageTotalImpurity(mesh, doping, cellId);
    return 0.5 * (doping.netDoping(edge.n0) + doping.netDoping(edge.n1));
}

inline Real nodeMobilityDopingConcentration(
    const DeviceMesh& mesh,
    const DopingModel& doping,
    Index nodeId,
    Index cellId,
    const MobilityModelConfig* config)
{
    const std::string_view basis = config != nullptr
        ? std::string_view(config->dopingConcentrationBasis)
        : "net_doping";
    if (basis == "total_impurity")
        return doping.totalImpurity(nodeId);
    if (basis == "cell_reconstructed_total_impurity")
        return cellAverageTotalImpurity(mesh, doping, cellId);
    return doping.netDoping(nodeId);
}

/** Endpoint carrier populations used by state-dependent edge mobility. */
struct EdgeMobilityCarrierState {
    Real electron0 = 0.0;
    Real electron1 = 0.0;
    Real hole0 = 0.0;
    Real hole1 = 0.0;
    // Full live nodal populations are required by the cell-average candidate.
    const VectorXd* electrons = nullptr;
    const VectorXd* holes = nullptr;
    const VectorXd* phin = nullptr;
    const VectorXd* phip = nullptr;
    // Explicit cell fields preserve split/compensated and perturbed operands
    // that cannot be represented by a rounded global quasi-Fermi vector.
    const std::function<Real(Index)>* cellHighField = nullptr;
    bool overrideCellHighField = false;
};

template <class ValueAt>
inline Real localHighFieldMagnitude(const DeviceMesh& mesh, const Cell& cell,
                                    ValueAt&& valueAt, Real fieldFactor)
{
    bool valid = false;
    Real area = 0.;
    const Point2 gradient = cellScalarGradient(mesh, cell, std::forward<ValueAt>(valueAt), valid, area);
    if (!valid)
        throw std::invalid_argument("Cell-local high-field mobility requires a nondegenerate triangle.");
    return gradient.norm() * fieldFactor;
}

inline bool usesHighFieldMobility(const MobilityModelConfig& config)
{
    return config.model == "constant_field" ||
           config.model == "constant_field_lombardi" ||
           config.model == "caughey_thomas_field" ||
           config.model == "masetti_field" ||
           config.model == "caughey_thomas_field_surface" ||
           config.model == "masetti_field_surface" ||
           config.model == "masetti_field_lombardi" ||
           config.model == "ialmob_field" || config.model == "phumob_field" ||
           config.model == "phumob_field_lombardi";
}

inline Real cellHighFieldDrive(const MobilityModelConfig& config,
                               const DeviceMesh& mesh, const Cell& cell,
                               CarrierType carrier, Real edgeDrive,
                               const EdgeMobilityCarrierState* state,
                               const VectorXd* psi = nullptr)
{
    if (!config.usesCellLocalHighField() || !usesHighFieldMobility(config) ||
        (state && state->overrideCellHighField))
        return edgeDrive;
    if (psi && config.useElectricFieldAtGradQfContacts() &&
        std::any_of(mesh.contacts().begin(), mesh.contacts().end(), [&](const auto& contact) {
            return std::any_of(cell.node_ids.begin(), cell.node_ids.end(), [&](Index node) {
                return std::find(contact.node_ids.begin(), contact.node_ids.end(), node) != contact.node_ids.end();
            });
        }))
        return localHighFieldMagnitude(mesh, cell, [&](Index node) {
            return (*psi)(static_cast<Eigen::Index>(node));
        }, config.surface.coordinateFieldFactor);
    if (state && state->cellHighField)
        return (*state->cellHighField)(cell.id);
    const VectorXd* quasiFermi = state
        ? (carrier == CarrierType::Electron ? state->phin : state->phip) : nullptr;
    if (!quasiFermi || quasiFermi->size() != static_cast<Eigen::Index>(mesh.numNodes()))
        throw std::invalid_argument("Cell-local high-field mobility requires nodal quasi-Fermi potentials.");
    return localHighFieldMagnitude(mesh, cell, [&](Index node) {
        return (*quasiFermi)(static_cast<Eigen::Index>(node));
    }, config.surface.coordinateFieldFactor);
}

// Derivatives of the plain PhuMob legacy endpoint average. Geometry weights
// and field/surface limits belong to different constitutive policies.
inline PhuMobLogDensityDerivatives edgePhuMobLogDensityDerivatives(
    const std::vector<std::vector<Index>>& edgeCells, const DeviceMesh& mesh,
    const DopingModel& doping, const std::vector<Material>& cellMaterials,
    Index edgeId, CarrierType carrier, const MobilityModelConfig& config,
    const EdgeMobilityCarrierState& populations)
{
    const auto& edge = mesh.getEdge(edgeId);
    PhuMobScalarState state{
        0.5 * (doping.donors(edge.n0) + doping.donors(edge.n1)),
        0.5 * (doping.acceptors(edge.n0) + doping.acceptors(edge.n1)),
        0.5 * (populations.electron0 + populations.electron1),
        0.5 * (populations.hole0 + populations.hole1), 300.0};
    PhuMobLogDensityDerivatives result;
    std::size_t count = 0;
    for (Index cell : edgeCells[edgeId]) {
        const auto& material = cellMaterials.at(cell);
        if ((carrier == CarrierType::Electron ? material.mun : material.mup) <= 0.0)
            continue;
        state.temperature_K = material.temperature_K.value_or(300.0);
        const auto value = evaluatePhuMobLogDensityDerivatives(carrier, state, config.phuMob);
        result.electrons += value.electrons;
        result.holes += value.holes;
        ++count;
    }
    if (count) { result.electrons /= count; result.holes /= count; }
    return result;
}

/// Return vertex-weighted mobility in one transport triangle.
inline Real elementBoxCellMobility(const DeviceMesh& mesh,const DopingModel& doping,
    const MobilityModel& mobility,const Material& material,Index cid,CarrierType carrier,
    const MobilityModelConfig* config=nullptr,const EdgeMobilityCarrierState* populations=nullptr,
    const VectorXd* psi=nullptr, Real* masettiFieldDerivative=nullptr)
{
    if (config && std::find(config->constantMaterials.begin(), config->constantMaterials.end(), material.name)
            != config->constantMaterials.end())
        return carrier == CarrierType::Electron ? material.mun : material.mup;
    const bool phumob=config && config->edgeAveraging=="element_box_phumob";
    if(phumob && (!populations || !populations->electrons || !populations->holes ||
        populations->electrons->size()!=mesh.numNodes() || populations->holes->size()!=mesh.numNodes()))
        throw std::invalid_argument("element_box_phumob requires complete live nodal electron and hole densities.");
    const auto measures=cellBoxNodeMeasures(mesh,cid);const auto& cell=mesh.getCell(cid);
    if (config && usesMasettiElementHighField(*config)) {
        if (!psi || !populations)
            throw std::invalid_argument("Element Masetti high field requires live potential and carrier quasi-Fermi fields.");
        const auto drive = elementHighFieldDrive(*config, mesh, cid, *psi,
            carrier == CarrierType::Electron ? populations->phin : populations->phip);
        const auto& params = carrier == CarrierType::Electron ? config->electronField : config->holeField;
        ArithmeticReal weightedDerivative = 0.0;
        const auto value = tri3VertexAverage<ArithmeticReal, ArithmeticReal>(measures, [&](std::size_t k) {
            const Real impurity = doping.totalImpurity(cell.node_ids[k]);
            const auto evaluate = [&](Real field) {
                return carrier == CarrierType::Electron
                    ? mobility.electronMobility(material, impurity, 0.0, 0.0, field)
                    : mobility.holeMobility(material, impurity, 0.0, 0.0, field);
            };
            const Real limited = evaluate(drive.field);
            if (masettiFieldDerivative && drive.field > 0.0 && limited > 0.0) {
                const Real power = std::pow(evaluate(0.0) * drive.field / params.saturationVelocity,
                                            params.beta);
                const Real fraction = power <= 1.0 ? power / (1.0 + power) : 1.0 / (1.0 + 1.0 / power);
                weightedDerivative -= static_cast<ArithmeticReal>(measures[k]) *
                    limited * fraction / drive.field;
            }
            return limited;
        });
        if (masettiFieldDerivative) {
            const ArithmeticReal volume = static_cast<ArithmeticReal>(measures[0]) + measures[1] + measures[2];
            *masettiFieldDerivative = volume > 0 ? static_cast<Real>(weightedDerivative / volume) : 0.0;
        }
        return static_cast<Real>(value);
    }
    return static_cast<Real>(tri3VertexAverage<ArithmeticReal, ArithmeticReal>(measures, [&](std::size_t k) {
        const Index node=cell.node_ids[k];
        const Real impurity=doping.totalImpurity(node);
        Real mu=phumob
            ? ((carrier==CarrierType::Electron ? material.mun : material.mup)<=0.0 ? 0.0 :
                evaluatePhuMobScalar(carrier,{doping.donors(node),doping.acceptors(node),
                    (*populations->electrons)(node),(*populations->holes)(node),
                    material.temperature_K.value_or(300.0)},config->phuMob).mobility)
            : carrier==CarrierType::Electron
            ? mobility.electronMobility(material,impurity,0.,0.)
            : mobility.holeMobility(material,impurity,0.,0.);
        if(config && usesElementDistanceLombardi(*config)) {
            if(!psi || config->surface.nodeDistances.size()!=mesh.numNodes())throw std::invalid_argument("Element Lombardi requires live potential and vertex distances");
            const Real field=liveSurfaceNormalFieldForCell(*config,mesh,*psi,cid);
            mu=evaluateElementLombardi(mu,field,config->surface.nodeDistances[node],impurity,
                material.temperature_K.value_or(300.),carrier==CarrierType::Electron?config->electronLombardi:config->holeLombardi,*config).mobility;
        }
        if(config && usesElementHighField(*config)) {
            const auto drive=elementHighFieldDrive(*config,mesh,cid,*psi,carrier==CarrierType::Electron?populations->phin:populations->phip);
            mu=evaluateElementCanali(mu,drive.field,carrier==CarrierType::Electron?config->electronField:config->holeField,100./config->internalFieldToVPerM).mobility;
        }
        return mu;
    }));
}

inline Real elementBoxEdgeMobility(const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh& mesh,const DopingModel& doping,const MobilityModel& mobility,
    const std::vector<Material>& cellMaterials,Index edgeId,CarrierType carrier,
    const MobilityModelConfig& config,const EdgeMobilityCarrierState* populations=nullptr,const VectorXd* psi=nullptr)
{
    const bool supported=usesElementDistanceLombardi(config) || (config.edgeAveraging=="element_box_phumob" && config.model=="phumob") ||
        (config.edgeAveraging=="element_box" && (config.model=="constant" || config.model=="masetti")) ||
        usesMasettiElementHighField(config);
    if (!supported || config.dopingConcentrationBasis!="total_impurity")
        throw std::invalid_argument("Unsupported element box mobility model or doping basis.");
    vela::ArithmeticReal weighted=0,geometry=0;
    for(Index cid:edgeCells.at(edgeId)) {
        const auto& material=cellMaterials.at(cid);
        if(material.ni<=0 && material.mun<=0 && material.mup<=0) continue;
        const Real g=cellBoxEdgeCoefficient(mesh,cid,edgeId);
        if(g==0) continue;
        weighted+=(vela::ArithmeticReal)g*elementBoxCellMobility(mesh,doping,mobility,material,cid,carrier,&config,populations,psi);geometry+=g;
    }
    return geometry>0?static_cast<Real>(weighted/geometry):0.;
}

struct ElementBoxPhuMobDerivative {
    Index node;
    Real electrons; // d(edge mobility)/d(log n_node)
    Real holes;     // d(edge mobility)/d(log p_node)
    Real potential=0.; // d(edge mobility)/d(psi_node), holding populations fixed
    Real quasiFermi=0.; // direct derivative for the selected carrier
};

inline std::vector<ElementBoxPhuMobDerivative> elementBoxMasettiFieldDerivatives(
    const std::vector<std::vector<Index>>& edgeCells, const DeviceMesh& mesh,
    const DopingModel& doping, const MobilityModel& mobility, const std::vector<Material>& materials,
    Index edgeId, CarrierType carrier, const MobilityModelConfig& config,
    const VectorXd& psi, const VectorXd& phin, const VectorXd& phip)
{
    std::vector<ElementBoxPhuMobDerivative> result;
    ArithmeticReal geometry = 0.0;
    const EdgeMobilityCarrierState state{0., 0., 0., 0., nullptr, nullptr, &phin, &phip};
    for (Index cid : edgeCells.at(edgeId)) {
        const auto& material = materials.at(cid);
        if (!isTransportMaterial(material)) continue;
        const Real coefficient = cellBoxEdgeCoefficient(mesh, cid, edgeId);
        if (coefficient == 0.0) continue;
        geometry += coefficient;
        Real response = 0.0;
        elementBoxCellMobility(mesh, doping, mobility, material, cid, carrier, &config, &state, &psi, &response);
        const auto drive = elementHighFieldDrive(config, mesh, cid, psi,
            carrier == CarrierType::Electron ? &phin : &phip);
        const auto& cell = mesh.getCell(cid);
        for (std::size_t k = 0; k < 3; ++k) {
            const Real derivative = coefficient * response * drive.derivative[k];
            result.push_back({cell.node_ids[k], 0.0, 0.0,
                drive.electric ? derivative : 0.0, drive.electric ? 0.0 : derivative});
        }
    }
    if (geometry <= 0.0) return {};
    for (auto& term : result) {
        term.potential = static_cast<Real>(term.potential / geometry);
        term.quasiFermi = static_cast<Real>(term.quasiFermi / geometry);
    }
    return result;
}

inline std::vector<ElementBoxPhuMobDerivative> elementBoxPhuMobDerivatives(
    const std::vector<std::vector<Index>>& edgeCells,const DeviceMesh& mesh,
    const DopingModel& doping,const std::vector<Material>& materials,Index edgeId,
    CarrierType carrier,const MobilityModelConfig& config,const VectorXd& n,const VectorXd& p,const VectorXd* psi=nullptr,const VectorXd* phin=nullptr,const VectorXd* phip=nullptr)
{
    vela::ArithmeticReal geometry=0;
    for(Index cid:edgeCells.at(edgeId)) {
        const auto& mat=materials.at(cid);
        if(mat.ni<=0 && mat.mun<=0 && mat.mup<=0) continue;
        geometry+=cellBoxEdgeCoefficient(mesh,cid,edgeId);
    }
    std::vector<ElementBoxPhuMobDerivative> result;
    if(!(geometry>0)) return result;
    for(Index cid:edgeCells.at(edgeId)) {
        const auto& mat=materials.at(cid);
        if((carrier==CarrierType::Electron?mat.mun:mat.mup)<=0) continue;
        if (std::find(config.constantMaterials.begin(), config.constantMaterials.end(), mat.name)
                != config.constantMaterials.end()) continue;
        const Real g=cellBoxEdgeCoefficient(mesh,cid,edgeId);
        if(g==0) continue;
        const auto measures=cellBoxNodeMeasures(mesh,cid);
        const vela::ArithmeticReal volume=(vela::ArithmeticReal)measures[0]+measures[1]+measures[2];
        if(!(volume>0)) throw std::invalid_argument("PhuMob cell volume must be positive.");
        for(std::size_t k=0;k<3;++k) {
            const Index node=mesh.getCell(cid).node_ids[k];
            auto derivative=evaluatePhuMobLogDensityDerivatives(carrier,
                {doping.donors(node),doping.acceptors(node),n(node),p(node),
                 mat.temperature_K.value_or(300.0)},config.phuMob);
            const vela::ArithmeticReal weight=(vela::ArithmeticReal)g*measures[k]/volume/geometry;
            if(usesElementDistanceLombardi(config)) {
                if(!psi)throw std::invalid_argument("Element Lombardi Jacobian requires live potential");
                const auto& cell=mesh.getCell(cid);const Real field=liveSurfaceNormalFieldForCell(config,mesh,*psi,cid);
                Real mu=evaluatePhuMobScalar(carrier,{doping.donors(node),doping.acceptors(node),n(node),p(node),mat.temperature_K.value_or(300.)},config.phuMob).mobility;
                const auto correction=evaluateElementLombardi(mu,field,config.surface.nodeDistances[node],doping.totalImpurity(node),mat.temperature_K.value_or(300.),carrier==CarrierType::Electron?config.electronLombardi:config.holeLombardi,config);
                ElementCanaliValue hfs{correction.mobility,1.,0.};
                if(usesElementHighField(config)) {
                    const auto drive=elementHighFieldDrive(config,mesh,cid,*psi,carrier==CarrierType::Electron?phin:phip);
                    hfs=evaluateElementCanali(correction.mobility,drive.field,carrier==CarrierType::Electron?config.electronField:config.holeField,100./config.internalFieldToVPerM);
                    for(int z=0;z<3;++z) {
                        const Real d=static_cast<Real>(weight*hfs.fieldDerivative*drive.derivative[z]);
                        result.push_back({cell.node_ids[z],0.,0.,drive.electric?d:0.,drive.electric?0.:d});
                    }
                }
                derivative.electrons*=correction.bulkDerivative*hfs.lowDerivative;derivative.holes*=correction.bulkDerivative*hfs.lowDerivative;
                const auto& p0=mesh.getNode(cell.node_ids[0]);const auto& p1=mesh.getNode(cell.node_ids[1]);const auto& p2=mesh.getNode(cell.node_ids[2]);
                Real x1=p1.x-p0.x,y1=p1.y-p0.y,x2=p2.x-p0.x,y2=p2.y-p0.y,det=x1*y2-x2*y1;
                Real a=(y2*config.surface.cellNormalX[cid]-x2*config.surface.cellNormalY[cid])/det*config.surface.coordinateFieldFactor;
                Real b=(-y1*config.surface.cellNormalX[cid]+x1*config.surface.cellNormalY[cid])/det*config.surface.coordinateFieldFactor;
                Real signedField=((*psi)(cell.node_ids[1])-(*psi)(cell.node_ids[0]))*a+((*psi)(cell.node_ids[2])-(*psi)(cell.node_ids[0]))*b;
                const Real sign=signedField>0?1.:(signedField<0?-1.:0.);
                const std::array<Real,3> ds{{-a-b,a,b}};
                for(int z=0;z<3;++z)result.push_back({cell.node_ids[z],0.,0.,static_cast<Real>(weight*hfs.lowDerivative*correction.fieldDerivative*sign*ds[z])});
            }
            result.push_back({node,static_cast<Real>(weight*derivative.electrons),
                                   static_cast<Real>(weight*derivative.holes)});
        }
    }
    return result;
}

inline Real edgeMobility(const std::vector<std::vector<Index>>& edgeCells,
                         const DeviceMesh&                       mesh,
                         const DopingModel&                      doping,
                         const MobilityModel&                    mobility,
                         const std::vector<Material>&            cellMaterials,
                         Index                                   edgeId,
                         CarrierType                             carrier,
                         Real                                    electricField,
                         const MobilityModelConfig*              mobilityConfig = nullptr,
                         const VectorXd*                         psi = nullptr,
                         const EdgeMobilityCarrierState*         carrierState = nullptr,
                         const VectorXd*                         psiLow = nullptr)
{
    if (mobilityConfig && (mobilityConfig->edgeAveraging=="element_box" || mobilityConfig->edgeAveraging=="element_box_phumob"))
        return elementBoxEdgeMobility(edgeCells,mesh,doping,mobility,cellMaterials,edgeId,carrier,*mobilityConfig,carrierState,psi);
    if (mobilityConfig != nullptr && mobilityConfig->model == "ialmob")
        return ialEdgeMobility(*mobilityConfig,edgeId,carrier,psi==nullptr);
    const auto& cells = edgeCells[edgeId];
    if (cells.empty()) return 0.0;

    const Edge& edge = mesh.getEdge(edgeId);
    const bool densityDependent = mobilityConfig && !isPhuMobModel(*mobilityConfig) && mobilityDependsOnCarrierDensity(*mobilityConfig);
    if (densityDependent && !carrierState)
        throw std::invalid_argument("density-dependent edge mobility requires electron and hole fields");

    const bool surfaceEnabled =
        mobilityConfig != nullptr && isSurfaceMobilityModel(*mobilityConfig);
    const std::string_view model = mobilityConfig != nullptr
        ? std::string_view(mobilityConfig->model) : std::string_view{};
    const bool lombardi = model == "constant_lombardi" ||
        model == "constant_field_lombardi" ||
        model == "masetti_lombardi" || model == "masetti_field_lombardi" ||
        model == "phumob_lombardi" || model == "phumob_field_lombardi";
    std::vector<std::string> adjacentRegionNames;
    if (surfaceEnabled && !lombardi) {
        adjacentRegionNames.reserve(cells.size());
        for (Index c : cells)
            adjacentRegionNames.push_back(mesh.getRegion(mesh.getCell(c).region_id).name);
    }

    const bool vertexMasetti = mobilityConfig && usesVertexSampledMasetti(*mobilityConfig);
    const bool boxMasetti = vertexMasetti && mobilityConfig->edgeAveraging == "element_box_masetti";
    Real sum = 0.0;
    Real boxWeight = 0.0;
    Index contributingCells = 0;
    for (Index c : cells) {
        const Material& material = cellMaterials.at(static_cast<std::size_t>(c));
        const Real baseMobility = (carrier == CarrierType::Electron) ? material.mun : material.mup;
        if (baseMobility <= 0.0)
            continue;

        // Average only transport-capable cells.  This keeps oxide-only
        // edges pinned while preserving lateral semiconductor transport on
        // edges that lie along a semiconductor/oxide interface. Surface
        // mobility is enabled only on configured regions/interfaces; when no
        // normal-field estimate is available the NaN field disables the surface
        // factor while preserving any high-field velocity saturation.
        const Region& region = mesh.getRegion(mesh.getCell(c).region_id);
        const bool surfaceApplies = surfaceEnabled &&
            (lombardi
                ? (mobilityConfig->surface.surfaceRegion.empty() ||
                   mobilityConfig->surface.surfaceRegion == region.name)
                : surfaceMobilityAppliesToRegionPair(
                    *mobilityConfig, region.name, adjacentRegionNames));
        Real surfaceNormalField = std::numeric_limits<Real>::quiet_NaN();
        if (surfaceApplies && psi != nullptr) {
            // Re-evaluate the projected field from the live potential.  The
            // cached normal/distance are geometric; caching the field itself
            // would omit Enormal derivatives from the Newton Jacobian.
            surfaceNormalField = liveSurfaceNormalFieldForCell(
                *mobilityConfig, mesh, *psi, c, psiLow);
            if (!std::isfinite(surfaceNormalField)) {
                surfaceNormalField = estimateSurfaceNormalField(
                    cells, mesh, *psi, edgeId, c) *
                    mobilityConfig->surface.coordinateFieldFactor;
            }
        }
        const Real surfaceDistance = surfaceApplies
            ? (c < mobilityConfig->surface.cellDistances.size()
                ? mobilityConfig->surface.cellDistances[c]
                : estimateSurfaceDistance(mesh, edgeId, c))
            : std::numeric_limits<Real>::quiet_NaN();
        const auto& cell = mesh.getCell(c);
        const Real cellDrive = mobilityConfig
            ? cellHighFieldDrive(*mobilityConfig, mesh, cell, carrier, electricField, carrierState, psi)
            : electricField;
        if (vertexMasetti && cell.type == CellType::Tri3) {
            const Real edgeWeight = boxMasetti ? cellBoxEdgeCoefficient(mesh, c, edgeId) : 1.0;
            if (edgeWeight == 0.0)
                continue;
            const auto measures = boxMasetti ? cellBoxNodeMeasures(mesh, c) : std::array<Real, 3>{1.0, 1.0, 1.0};
            if (cell.node_ids.size() != measures.size())
                throw std::invalid_argument("Vertex Masetti requires a Tri3 cell with three vertices.");
            const auto evaluateVertex = [&](std::size_t k) {
                const Real impurity = nodeMobilityDopingConcentration(mesh, doping, cell.node_ids[k], c, mobilityConfig);
                return carrier == CarrierType::Electron
                    ? mobility.electronMobility(material, impurity, 0.0, 0.0,
                        cellDrive, surfaceNormalField, surfaceDistance)
                    : mobility.holeMobility(material, impurity, 0.0, 0.0,
                        cellDrive, surfaceNormalField, surfaceDistance);
            };
            if (boxMasetti) {
                sum += edgeWeight * tri3VertexAverage<Real>(measures, evaluateVertex);
                boxWeight += edgeWeight;
            } else {
                for (std::size_t k = 0; k < measures.size(); ++k) {
                    const Real vertexMobility = evaluateVertex(k);
                    if (vertexMobility > 0.0) {
                        // Same order as the cached scalar kernel and field derivative.
                        sum += vertexMobility;
                        ++contributingCells;
                    }
                }
            }
            continue;
        }
        const Real mobilityDoping = edgeMobilityDopingConcentration(
            mesh, doping, edge, c, mobilityConfig);
        const Real donors = 0.5 * (
            doping.donors(edge.n0) + doping.donors(edge.n1));
        const Real acceptors = 0.5 * (
            doping.acceptors(edge.n0) + doping.acceptors(edge.n1));
        const Real electronDensity = carrierState != nullptr
            ? 0.5 * (carrierState->electron0 + carrierState->electron1)
            : 0.0;
        const Real holeDensity = carrierState != nullptr
            ? 0.5 * (carrierState->hole0 + carrierState->hole1)
            : 0.0;
        const bool phuMob = mobilityConfig != nullptr &&
            isPhuMobModel(*mobilityConfig);
        const Real modelMobility = densityDependent ? 0.0 : (carrier == CarrierType::Electron)
            ? (phuMob
                ? mobility.electronMobilityWithIonizedImpurities(
                    material, donors, acceptors, electronDensity, holeDensity,
                    cellDrive, surfaceNormalField, surfaceDistance)
                : mobility.electronMobility(
                    material, mobilityDoping, 0.0, 0.0,
                    cellDrive, surfaceNormalField, surfaceDistance))
            : (phuMob
                ? mobility.holeMobilityWithIonizedImpurities(
                    material, donors, acceptors, electronDensity, holeDensity,
                    cellDrive, surfaceNormalField, surfaceDistance)
                : mobility.holeMobility(
                    material, mobilityDoping, 0.0, 0.0,
                    cellDrive, surfaceNormalField, surfaceDistance));
        const auto evaluate = [&](Real electrons, Real holes, Index node) {
            const MobilityDopants dopants{doping.donors(node), doping.acceptors(node)};
            return carrier == CarrierType::Electron
                ? mobility.electronMobility(material, mobilityDoping, electrons, holes,
                    cellDrive, surfaceNormalField, surfaceDistance, dopants)
                : mobility.holeMobility(material, mobilityDoping, electrons, holes,
                    cellDrive, surfaceNormalField, surfaceDistance, dopants);
        };
        // Use endpoint mobility averaging, as in the cell source kernels.
        // Retain the established edge doping and normal-field reconstruction.
        const Real endpointMobility = densityDependent
            ? 0.5 * (evaluate(carrierState->electron0, carrierState->hole0, edge.n0) +
                     evaluate(carrierState->electron1, carrierState->hole1, edge.n1))
            : 0.0;
        const Real selectedMobility = densityDependent ? endpointMobility : modelMobility;
        if (selectedMobility <= 0.0)
            continue;

        sum += selectedMobility;
        ++contributingCells;
    }
    if (boxMasetti)
        return boxWeight > 0.0 ? sum / boxWeight : 0.0;
    if (contributingCells == 0)
        return 0.0;
    return sum / static_cast<Real>(contributingCells);
}

// Compatibility adapter for SLOT diagnostics supplying complete carrier fields.
inline Real edgeMobilityFromCarrierFields(const std::vector<std::vector<Index>>& edgeCells,
                         const DeviceMesh& mesh, const DopingModel& doping,
                         const MobilityModel& mobility, const std::vector<Material>& materials,
                         Index edgeId, CarrierType carrier, Real electricField,
                         const MobilityModelConfig* config, const VectorXd* psi,
                         const VectorXd* n, const VectorXd* p, const VectorXd* phin = nullptr,
                         const VectorXd* phip = nullptr)
{
    if (!n || !p || n->size() != static_cast<int>(mesh.numNodes()) ||
        p->size() != static_cast<int>(mesh.numNodes()))
        throw std::invalid_argument("edge mobility requires complete carrier fields");
    const auto& edge = mesh.getEdge(edgeId);
    const EdgeMobilityCarrierState state{(*n)(edge.n0), (*n)(edge.n1),
        (*p)(edge.n0), (*p)(edge.n1), n, p, phin, phip,
        nullptr, phin == nullptr && phip == nullptr};
    return edgeMobility(edgeCells, mesh, doping, mobility, materials, edgeId,
                        carrier, electricField, config, psi, &state);
}

/// Return average model mobility [m^2/V/s] over semiconductor cells adjacent to a node.
inline Real nodeMobility(const std::vector<std::vector<Index>>& nodeCells,
                         const DeviceMesh&                     mesh,
                         const DopingModel&                    doping,
                         const MobilityModel&                  mobility,
                         const std::vector<Material>&          cellMaterials,
                         Index                                 nodeId,
                         CarrierType                           carrier,
                         Real                                  drivingField,
                         const MobilityModelConfig*            mobilityConfig = nullptr,
                         Real electronDensity = 0.0,
                         Real holeDensity = 0.0)
{
    const auto& cells = nodeCells[nodeId];
    if (cells.empty())
        return 0.0;

    Real sum = 0.0;
    Index contributingCells = 0;
    for (Index c : cells) {
        const Material& material = cellMaterials.at(static_cast<std::size_t>(c));
        const Real baseMobility = (carrier == CarrierType::Electron) ? material.mun : material.mup;
        if (baseMobility <= 0.0)
            continue;
        const bool hasSurfaceGeometry =
            mobilityConfig != nullptr &&
            c < mobilityConfig->surface.cellNormalFields.size() &&
            c < mobilityConfig->surface.cellDistances.size() &&
            std::isfinite(mobilityConfig->surface.cellNormalFields[c]) &&
            std::isfinite(mobilityConfig->surface.cellDistances[c]);
        const Real surfaceNormalField = hasSurfaceGeometry
            ? mobilityConfig->surface.cellNormalFields[c]
            : std::numeric_limits<Real>::quiet_NaN();
        const Real surfaceDistance = hasSurfaceGeometry
            ? mobilityConfig->surface.cellDistances[c]
            : std::numeric_limits<Real>::quiet_NaN();
        const Real mobilityDoping = nodeMobilityDopingConcentration(
            mesh, doping, nodeId, c, mobilityConfig);
        const MobilityDopants dopants{doping.donors(nodeId), doping.acceptors(nodeId)};
        const Real modelMobility = (carrier == CarrierType::Electron)
            ? mobility.electronMobility(
                material, mobilityDoping, electronDensity, holeDensity, drivingField,
                surfaceNormalField, surfaceDistance, dopants)
            : mobility.holeMobility(
                material, mobilityDoping, electronDensity, holeDensity, drivingField,
                surfaceNormalField, surfaceDistance, dopants);
        if (modelMobility <= 0.0)
            continue;
        sum += modelMobility;
        ++contributingCells;
    }
    if (contributingCells == 0)
        return 0.0;
    return sum / static_cast<Real>(contributingCells);
}

inline Real interpolatedAvalancheDrivingField(const ImpactIonizationModelConfig& config,
                                              Real                               drivingField,
                                              Real                               electricField,
                                              Real                               carrierDensity,
                                              Real                               referenceDensity)
{
    if (config.debugRawVanOverstraeten ||
        config.drivingForceInterpolation != "quasi_fermi_to_electric_field" ||
        referenceDensity <= 0.0) {
        return drivingField;
    }
    const Real carrier = std::max(carrierDensity, 0.0);
    const Real weight = carrier / (carrier + referenceDensity);
    return weight * drivingField + (1.0 - weight) * electricField;
}

inline Real electronAvalancheDrivingField(const ImpactIonizationModelConfig& config,
                                          Real                               drivingField,
                                          Real                               electricField,
                                          Real                               electronDensity)
{
    return interpolatedAvalancheDrivingField(
        config,
        drivingField,
        electricField,
        electronDensity,
        config.electronDrivingForceRefDensity);
}

inline Real holeAvalancheDrivingField(const ImpactIonizationModelConfig& config,
                                      Real                               drivingField,
                                      Real                               electricField,
                                      Real                               holeDensity)
{
    return interpolatedAvalancheDrivingField(
        config,
        drivingField,
        electricField,
        holeDensity,
        config.holeDrivingForceRefDensity);
}

inline bool usesCurrentAlignedAvalancheDrivingForce(
    const ImpactIonizationModelConfig& config)
{
    return config.drivingForce == "grad_potential_parallel_j" ||
           config.drivingForce == "effective_field_parallel_j" ||
           config.drivingForce == "eparallel";
}

inline bool usesSentaurusEparallelAvalancheDrivingForce(
    const ImpactIonizationModelConfig& config)
{
    return config.drivingForce == "eparallel";
}

inline bool usesQuasiFermiAvalancheDrivingForce(
    const ImpactIonizationModelConfig& config)
{
    return config.debugRawVanOverstraeten ||
           config.drivingForce == "quasi_fermi_gradient";
}

inline Real parallelCurrentAvalancheDrivingField(Real signedDrivingField,
                                                Real signedCurrentProxy)
{
    if (!std::isfinite(signedDrivingField) || !std::isfinite(signedCurrentProxy) ||
        std::abs(signedCurrentProxy) <= 0.0) {
        return 0.0;
    }
    const Real currentSign = signedCurrentProxy > 0.0 ? 1.0 : -1.0;
    return std::max(signedDrivingField * currentSign, 0.0);
}

/// Sentaurus Eparallel drive: the non-negative electric-field component in
/// the direction of the conventional carrier current, E dot J / |J|.
inline Real sentaurusEparallelAvalancheDrivingField(
    const Point2& electricField,
    const Point2& conventionalCurrent)
{
    if (!electricField.allFinite() || !conventionalCurrent.allFinite())
        return 0.0;
    const Real currentMagnitude = conventionalCurrent.norm();
    if (currentMagnitude <= 1.0e-300)
        return 0.0;
    return std::max(
        electricField.dot(conventionalCurrent) / currentMagnitude, 0.0);
}

/// Resolves the legacy SG edge-current avalanche source-volume factor used in
/// `factor * h * edge.couple`. A finite `source_volume_factor` overrides the
/// named `source_volume_policy` preset; `0` falls back to the preset.
inline Real avalancheSourceVolumeFactor(const ImpactIonizationModelConfig& config)
{
    if (config.sourceVolumeFactor > 0.0)
        return config.sourceVolumeFactor;
    return config.sourceVolumePolicy == "edge_box" ? 1.0 : 0.5;
}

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

inline bool usesIalElementAvalancheSource(const ImpactIonizationModelConfig& config)
{
    return config.currentApproximation=="ialmob_element_density_grad_qf";
}

inline bool usesPhuMobElementAvalancheSource(const ImpactIonizationModelConfig& config)
{
    return config.currentApproximation=="phumob_element_density_grad_qf" ||
           config.currentApproximation=="phumob_element_sg_best_vertex";
}

/// Validates the impact-ionization configuration shared by the Gummel and
/// Newton solver config loaders. `context` is prefixed to any thrown message.
inline void validateImpactIonizationDrivingForce(const ImpactIonizationModelConfig& config,
                                                 const char* context)
{
    const bool observedIal=usesIalElementAvalancheSource(config);
    const bool phumobElement=usesPhuMobElementAvalancheSource(config);
    if (config.sgVertexReferenceLengthUm) {
        const Real length = *config.sgVertexReferenceLengthUm;
        if (config.currentApproximation != "phumob_element_sg_best_vertex" ||
            !(length > 0.) || !std::isfinite(length))
            throw std::invalid_argument(std::string(context) +
                ": sg_vertex_reference_length_um requires a positive finite length and phumob_element_sg_best_vertex");
    }
    if (config.sgBernoulliReferenceDensityCm3 || config.sgBernoulliUseMaterialNi) {
        const Real reference = config.sgBernoulliReferenceDensityCm3.value_or(1.);
        if (config.currentApproximation != "phumob_element_sg_best_vertex" ||
            (config.sgBernoulliUseMaterialNi && config.sgBernoulliReferenceDensityCm3) ||
            !(reference > 0.) || !std::isfinite(reference * 1e6))
            throw std::invalid_argument(std::string(context) +
                ": sg_bernoulli_reference_density_cm3 requires a positive finite concentration or material_ni, and phumob_element_sg_best_vertex");
    }
    const bool laggedPhuMobSgSource =
        config.currentApproximation=="phumob_element_sg_best_vertex" &&
        config.sourceJacobianMode=="frozen";
    if (phumobElement &&
        (config.model!="van_overstraeten" || config.generation!="current_density" ||
         config.drivingForce!="quasi_fermi_gradient" ||
         config.quasiFermiGradientDiscretization!="cell_gradient" ||
         config.sourceMappingMode!="element_vertex_box_measure" ||
         (config.sourceJacobianMode!="local_ad" && !laggedPhuMobSgSource) ||
         config.ialmobBoundaryFieldProjection ||
         config.drivingForceInterpolation!="none" ||
         config.electronDrivingForceRefDensity!=0. || config.holeDrivingForceRefDensity!=0. ||
         config.quasiFermiCarrierTruncation!=0. || config.sourceVolumeFactor!=0. ||
         config.sourceGeometryScale!=1. || config.edgeSourcePartition!="symmetric" ||
         config.currentMagnitudeMode!="edge_scalar_abs" || config.sourceVolumePolicy!="genius_truncated" ||
         config.debugRawVanOverstraeten || config.temperature_K!=300. || config.referenceTemperature_K!=300. ||
         (!config.gradQfContactField && config.contactElectricFieldFallback &&
          (config.contactElectricFieldFallbackScope!="contact_node_cell" ||
           config.contactElectricFieldFallbackMode!="cell_gradient_magnitude"))))
        throw std::invalid_argument(std::string(context)+": PhuMob source requires its explicit 300 K GradQF profile, with frozen tangents supported only for SG");
    if (observedIal &&
        (config.model!="van_overstraeten" || config.generation!="current_density" ||
         config.drivingForce!="quasi_fermi_gradient" ||
         config.quasiFermiGradientDiscretization!="cell_gradient" ||
         config.sourceMappingMode!="element_vertex_box_measure" ||
         config.sourceJacobianMode!="local_ad" ||
         !config.ialmobBoundaryFieldProjection ||
         config.contactElectricFieldFallbackScope!="contact_node_cell" ||
         config.contactElectricFieldFallbackMode!="cell_gradient_magnitude" ||
         config.drivingForceInterpolation!="none" ||
         config.electronDrivingForceRefDensity!=0. || config.holeDrivingForceRefDensity!=0. ||
         config.quasiFermiCarrierTruncation!=0. || config.sourceVolumeFactor!=0. ||
           config.sourceGeometryScale!=1. || config.edgeSourcePartition!="symmetric" ||
           config.currentMagnitudeMode!="edge_scalar_abs" || config.sourceVolumePolicy!="genius_truncated" ||
         config.debugRawVanOverstraeten || config.temperature_K!=300. ||
         config.referenceTemperature_K!=300.))
        throw std::invalid_argument(std::string(context)+": observed IALMob source requires its explicit 300 K GradQF/local_ad profile");
    if (config.ialmobBoundaryFieldProjection &&
        ((!observedIal && config.currentApproximation != "element_edge_sg_gss_laux") ||
         config.generation != "current_density" ||
         config.drivingForce != "quasi_fermi_gradient")) {
        throw std::invalid_argument(std::string(context) +
            ": ialmob_boundary_field_projection requires element-edge SG/GSS-Laux "
            "current-density avalanche with a quasi-Fermi-gradient drive.");
    }
    if (config.couplingMode != "self_consistent" &&
        config.couplingMode != "postprocess_only") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.coupling_mode must be 'self_consistent' or "
            "'postprocess_only'.");
    }
    const bool configuredCurrentAlignedDrivingForce =
        usesCurrentAlignedAvalancheDrivingForce(config);
    const bool currentAlignedDrivingForce =
        !config.debugRawVanOverstraeten && configuredCurrentAlignedDrivingForce;
    if (config.contactElectricFieldFallbackScope != "contact_node_cell" &&
        config.contactElectricFieldFallbackScope != "contact_boundary_face") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.contact_electric_field_fallback_scope must be "
            "'contact_node_cell' or 'contact_boundary_face'.");
    }

    const bool validContactFallbackMode =
        config.contactElectricFieldFallbackMode == "cell_gradient_magnitude" ||
        config.contactElectricFieldFallbackMode == "face_normal" ||
        config.contactElectricFieldFallbackMode == "one_sided" ||
        config.contactElectricFieldFallbackMode == "distance_weighted_blend";
    if (!validContactFallbackMode) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.contact_electric_field_fallback_mode must be "
            "'cell_gradient_magnitude', 'face_normal', 'one_sided', or "
            "'distance_weighted_blend'.");
    }
    if (config.contactElectricFieldFallbackMode != "cell_gradient_magnitude" &&
        config.contactElectricFieldFallbackScope != "contact_boundary_face") {
        throw std::invalid_argument(
            std::string(context) +
            ": contact-face fallback modes require scope 'contact_boundary_face'.");
    }

    if (!config.gradQfContactField && config.contactElectricFieldFallback &&
        (config.drivingForce != "quasi_fermi_gradient" ||
         config.quasiFermiGradientDiscretization != "cell_gradient" ||
         config.generation != "current_density" ||
         (config.sourceMappingMode != "triangle_gss_gradqf_truncated" &&
          config.sourceMappingMode != "element_vertex_box_measure"))) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.contact_electric_field_fallback requires "
            "current-density GradQF with cell_gradient and a triangle or "
            "element-vertex-box source mapping.");
    }

    if (config.drivingForce != "electric_field" &&
        config.drivingForce != "quasi_fermi_gradient" &&
        !configuredCurrentAlignedDrivingForce) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.driving_force must be 'electric_field', "
            "'quasi_fermi_gradient', 'grad_potential_parallel_j', "
            "'effective_field_parallel_j', or 'eparallel'.");
    }
    if (config.generation != "carrier_density" &&
        config.generation != "current_density") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.generation must be 'carrier_density' or "
            "'current_density'.");
    }
    if (config.currentApproximation != "mobility_density_gradient" &&
        config.currentApproximation != "density_gradient" &&
        config.currentApproximation != "grad_qf" &&
        config.currentApproximation != "cell_reconstructed" &&
        config.currentApproximation != "psi_gradient_proxy" &&
        config.currentApproximation != "cell_current_reconstructed" &&
        config.currentApproximation != "cell_vector_current_reconstructed" &&
        config.currentApproximation != "nodal_vector_current_reconstructed" &&
        config.currentApproximation != "element_edge_sg_gss_laux" &&
        config.currentApproximation != "ialmob_element_density_grad_qf" &&
        config.currentApproximation != "phumob_element_density_grad_qf" &&
        config.currentApproximation != "phumob_element_sg_best_vertex" &&
        config.currentApproximation != "conserved_total_current") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.current_approximation must be "
            "'mobility_density_gradient', 'density_gradient', 'grad_qf', "
            "'cell_reconstructed', 'psi_gradient_proxy', 'cell_current_reconstructed', "
            "'cell_vector_current_reconstructed', 'nodal_vector_current_reconstructed', "
            "'element_edge_sg_gss_laux', "
            "or 'conserved_total_current'.");
    }
    if (config.currentMagnitudeMode != "edge_scalar_abs" &&
        config.currentMagnitudeMode != "dual_face_vector_mag") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.current_magnitude_mode must be "
            "'edge_scalar_abs' or 'dual_face_vector_mag'.");
    }
    if (config.eparallelFieldRecovery != "edge_adjacent_cells" &&
        config.eparallelFieldRecovery != "nodal_vertex_star") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.eparallel_field_recovery must be "
            "'edge_adjacent_cells' or 'nodal_vertex_star'.");
    }
    if (config.eparallelFieldRecovery == "nodal_vertex_star" &&
        !usesSentaurusEparallelAvalancheDrivingForce(config)) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.eparallel_field_recovery='nodal_vertex_star' "
            "requires driving_force='eparallel'.");
    }
    if (config.cellReconstructedMidpointDensity != "bernoulli" &&
        config.cellReconstructedMidpointDensity != "arithmetic" &&
        config.cellReconstructedMidpointDensity != "gss_logistic") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.cell_reconstructed_midpoint_density must be "
            "'bernoulli', 'arithmetic', or 'gss_logistic'.");
    }
    if (config.drivingForceInterpolation != "none" &&
        config.drivingForceInterpolation != "quasi_fermi_to_electric_field") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.driving_force_interpolation.mode must be "
            "'none' or 'quasi_fermi_to_electric_field'.");
    }
    const bool eparallelVectorCurrent =
        usesSentaurusEparallelAvalancheDrivingForce(config) &&
        (config.currentApproximation == "cell_vector_current_reconstructed" ||
         config.currentApproximation == "nodal_vector_current_reconstructed");
    if (currentAlignedDrivingForce &&
        (config.generation != "current_density" ||
         (config.currentApproximation != "density_gradient" &&
          config.currentApproximation != "grad_qf" &&
          !eparallelVectorCurrent))) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization current-aligned driving forces require "
            "generation='current_density' with current_approximation='density_gradient', "
            "'grad_qf', or Sentaurus Eparallel with "
            "'cell_vector_current_reconstructed' or "
            "'nodal_vector_current_reconstructed'.");
    }
    if (config.drivingForceInterpolation != "none" &&
        config.drivingForce != "quasi_fermi_gradient" &&
        !config.debugRawVanOverstraeten) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.driving_force_interpolation requires "
            "driving_force='quasi_fermi_gradient'.");
    }
    if (config.quasiFermiGradientDiscretization != "edge_difference" &&
        config.quasiFermiGradientDiscretization != "cell_gradient") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.quasi_fermi_gradient_discretization must be "
            "'edge_difference' or 'cell_gradient'.");
    }
    if (config.quasiFermiGradientDiscretization == "cell_gradient" &&
        config.drivingForce != "quasi_fermi_gradient" &&
        !config.debugRawVanOverstraeten) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.quasi_fermi_gradient_discretization='cell_gradient' "
            "requires driving_force='quasi_fermi_gradient'.");
    }
    if (!std::isfinite(config.electronDrivingForceRefDensity) ||
        !std::isfinite(config.holeDrivingForceRefDensity) ||
        config.electronDrivingForceRefDensity < 0.0 ||
        config.holeDrivingForceRefDensity < 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization driving-force reference densities must be "
            "finite and non-negative.");
    }
    if (!std::isfinite(config.sourceGeometryScale) ||
        config.sourceGeometryScale <= 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.source_geometry_scale must be positive and finite.");
    }
    if (config.sourceVolumePolicy != "genius_truncated" &&
        config.sourceVolumePolicy != "genius_conservative" &&
        config.sourceVolumePolicy != "edge_half_box" &&
        config.sourceVolumePolicy != "edge_box") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.source_volume_policy must be 'genius_truncated', "
            "'genius_conservative', 'edge_half_box', or 'edge_box'.");
    }
    if (config.sourceVolumeFactor != 0.0 &&
        (!std::isfinite(config.sourceVolumeFactor) ||
         config.sourceVolumeFactor < 0.5 ||
         config.sourceVolumeFactor > 1.0)) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.source_volume_factor must be 0 or within [0.5, 1.0].");
    }
    if (config.sourceMappingMode != "node_F_node_alpha_node_G" &&
        config.sourceMappingMode != "edge_F_edge_alpha_edge_G_to_node" &&
        config.sourceMappingMode != "cell_F_cell_alpha_cell_G_to_node" &&
        config.sourceMappingMode != "nodal_eparallel_p1" &&
        config.sourceMappingMode != "triangle_gss_gradqf_truncated" &&
        config.sourceMappingMode != "element_vertex_box_measure") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.source_mapping_mode must be 'node_F_node_alpha_node_G', "
            "'edge_F_edge_alpha_edge_G_to_node', 'cell_F_cell_alpha_cell_G_to_node', "
            "'nodal_eparallel_p1', 'triangle_gss_gradqf_truncated', or "
            "'element_vertex_box_measure'.");
    }
    if (config.sourceJacobianMode != "local_ad" &&
        config.sourceJacobianMode != "finite_difference" &&
        config.sourceJacobianMode != "frozen") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.source_jacobian must be "
            "'local_ad', 'finite_difference', or 'frozen'.");
    }
    if (config.sourceMappingMode == "nodal_eparallel_p1" &&
        (config.couplingMode != "postprocess_only" ||
         config.drivingForce != "eparallel" ||
         config.generation != "current_density" ||
         config.currentApproximation != "nodal_vector_current_reconstructed" ||
         config.eparallelFieldRecovery != "nodal_vertex_star")) {
        throw std::invalid_argument(
            std::string(context) +
            ": nodal_eparallel_p1 requires postprocess_only current-density "
            "eparallel with nodal_vector_current_reconstructed and "
            "eparallel_field_recovery='nodal_vertex_star'.");
    }
    const bool elementEdgeGssLauxRequested =
        config.currentApproximation == "element_edge_sg_gss_laux" ||
        (config.sourceMappingMode == "element_vertex_box_measure" && !observedIal && !phumobElement);
    if (elementEdgeGssLauxRequested &&
        (config.generation != "current_density" ||
         (config.drivingForce != "quasi_fermi_gradient" &&
          config.drivingForce != "electric_field") ||
         config.currentApproximation != "element_edge_sg_gss_laux" ||
         (config.drivingForce == "quasi_fermi_gradient" &&
          config.quasiFermiGradientDiscretization != "cell_gradient") ||
         config.sourceMappingMode != "element_vertex_box_measure")) {
        throw std::invalid_argument(
            std::string(context) +
            ": element_edge_sg_gss_laux requires the canonical element-box configuration.");
    }
    if (config.sourceMappingMode == "triangle_gss_gradqf_truncated" &&
        (config.generation != "current_density" ||
         config.drivingForce != "quasi_fermi_gradient" ||
         config.currentApproximation != "cell_reconstructed" ||
         config.currentMagnitudeMode != "edge_scalar_abs" ||
         config.cellReconstructedMidpointDensity != "gss_logistic" ||
         config.quasiFermiGradientDiscretization != "cell_gradient" ||
         config.sourceVolumePolicy != "genius_truncated" ||
         config.sourceVolumeFactor != 0.0 ||
         config.sourceGeometryScale != 1.0 ||
         config.edgeSourcePartition != "symmetric" ||
         config.drivingForceInterpolation != "none" ||
         config.minimumField != 0.0 ||
         config.electronDrivingForceRefDensity != 0.0 ||
         config.holeDrivingForceRefDensity != 0.0)) {
        throw std::invalid_argument(
            std::string(context) +
            ": triangle_gss_gradqf_truncated requires the canonical GSS GradQf configuration.");
    }
    if (config.cellReconstructedMidpointDensity == "gss_logistic" &&
        config.sourceMappingMode != "triangle_gss_gradqf_truncated") {
        throw std::invalid_argument(
            std::string(context) +
            ": cell_reconstructed_midpoint_density='gss_logistic' requires "
            "source_mapping_mode='triangle_gss_gradqf_truncated'.");
    }
    if (config.edgeSourcePartition != "symmetric" &&
        config.edgeSourcePartition != "qf_gradient") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.edge_source_partition must be 'symmetric' or 'qf_gradient'.");
    }
    if (!std::isfinite(config.quasiFermiCarrierTruncation) ||
        config.quasiFermiCarrierTruncation < 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.quasi_fermi_carrier_truncation must be non-negative and finite.");
    }
    if (!std::isfinite(config.minimumField) || config.minimumField < 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.minimum_field_V_m must be non-negative and finite.");
    }
    if (!std::isfinite(config.aScale) || config.aScale <= 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.A_scale must be positive and finite.");
    }
    if (config.aScale != 1.0 && config.model != "van_overstraeten") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.A_scale requires model='van_overstraeten'.");
    }
    if (!std::isfinite(config.bScale) || config.bScale <= 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.B_scale must be positive and finite.");
    }
    if (config.bScale != 1.0 && config.model != "van_overstraeten") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.B_scale requires model='van_overstraeten'.");
    }
    if (config.debugRawVanOverstraeten && config.model != "van_overstraeten") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.debug_raw_vanoverstraeten requires model='van_overstraeten'.");
    }
}

inline bool usesTriangleGssAvalancheSource(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.sourceMappingMode == "triangle_gss_gradqf_truncated";
}

inline bool usesElementEdgeGssLauxAvalancheSource(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "element_edge_sg_gss_laux" &&
           config.sourceMappingMode == "element_vertex_box_measure";
}

inline bool usesElementLocalAvalancheSource(const ImpactIonizationModelConfig& config)
{
    return usesElementEdgeGssLauxAvalancheSource(config) || usesIalElementAvalancheSource(config) || usesPhuMobElementAvalancheSource(config);
}

inline bool usesDensityGradientAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "density_gradient";
}

inline bool usesCellReconstructedAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "cell_reconstructed";
}

inline bool usesPsiGradientProxyAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "psi_gradient_proxy";
}

inline bool usesCellCurrentReconstructedAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "cell_current_reconstructed";
}

inline bool usesCellVectorCurrentReconstructedAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "cell_vector_current_reconstructed";
}

inline bool usesNodalVectorCurrentReconstructedAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "nodal_vector_current_reconstructed";
}

/// Avalanche source driven by the conserved total-current magnitude |F_p-F_n|
/// on each edge instead of the per-carrier local-density SG flux. The total
/// charge current is divergence-free in the converged state, so it does not
/// collapse on the depleted side of a reverse-biased junction where the
/// per-carrier flux (and hence the generation seed) otherwise vanishes.
inline bool usesConservedTotalCurrentAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "conserved_total_current";
}

inline Real conservedTotalCurrentFluxMagnitude(Real electronContinuityFlux,
                                               Real holeContinuityFlux)
{
    return std::abs(holeContinuityFlux - electronContinuityFlux);
}

inline Real reconstructedAvalancheCurrentDensityMagnitude(Real mobility,
                                                         Real carrierDensity,
                                                         Real drivingField)
{
    if (mobility <= 0.0)
        return 0.0;
    return mobility * std::max(carrierDensity, 0.0) * std::abs(drivingField);
}

inline Real selectAvalancheCurrentFluxProxy(
    const ImpactIonizationModelConfig& config,
    Real rawFluxMagnitude,
    Real reconstructedFluxMagnitude,
    Real mobility,
    Real midpointDensity,
    Real impactField,
    Real electricField,
    Real conservedTotalFluxMagnitude)
{
    const bool reconstructedCurrent =
        config.currentMagnitudeMode == "dual_face_vector_mag" ||
        usesCellCurrentReconstructedAvalancheCurrent(config) ||
        usesCellVectorCurrentReconstructedAvalancheCurrent(config) ||
        usesNodalVectorCurrentReconstructedAvalancheCurrent(config);
    if (reconstructedCurrent)
        return reconstructedFluxMagnitude;
    if (usesPsiGradientProxyAvalancheCurrent(config)) {
        return reconstructedAvalancheCurrentDensityMagnitude(
            mobility, midpointDensity, electricField);
    }
    if (usesCellReconstructedAvalancheCurrent(config)) {
        return reconstructedAvalancheCurrentDensityMagnitude(
            mobility, midpointDensity, impactField);
    }
    if (usesConservedTotalCurrentAvalancheCurrent(config))
        return conservedTotalFluxMagnitude;
    return rawFluxMagnitude;
}

/// Fermi/logistic weight aux2(x) = 1 / (1 + exp(x)); numerically stable.
inline Real avalancheMidpointAux2(Real x)
{
    if (x >= 0.0)
        return 1.0 / (1.0 + std::exp(x));
    const Real ex = std::exp(x);
    return 1.0 / (1.0 + ex);
}

/// Bernoulli/exponentially weighted edge-midpoint carrier density:
///   n_mid = n_i * aux2((V_i - V_j) / (2 Vt)) + n_j * aux2((V_j - V_i) / (2 Vt))
/// with aux2(x) = 1/(1+exp(x)); the two weights sum to 1. For electrons pass the
/// electrostatic potentials as (V_i, V_j); for holes swap them so the potential
/// enters with the opposite sign.
inline Real bernoulliWeightedMidpointDensity(Real density_i,
                                             Real density_j,
                                             Real potential_i,
                                             Real potential_j,
                                             Real Vt)
{
    if (Vt <= 0.0)
        return 0.5 * (density_i + density_j);
    const Real arg = (potential_i - potential_j) / (2.0 * Vt);
    const Real weight_i = avalancheMidpointAux2(arg);
    const Real weight_j = avalancheMidpointAux2(-arg);
    return density_i * weight_i + density_j * weight_j;
}

inline Real cellReconstructedAvalancheMidpointDensity(
    const ImpactIonizationModelConfig& config,
    Real density_i,
    Real density_j,
    Real potential_i,
    Real potential_j,
    Real Vt)
{
    if (config.cellReconstructedMidpointDensity == "arithmetic")
        return 0.5 * (density_i + density_j);
    return bernoulliWeightedMidpointDensity(density_i, density_j, potential_i, potential_j, Vt);
}

inline Real gssElectronAvalancheMidpointDensity(
    Real density_i,
    Real density_j,
    Real potential_i,
    Real potential_j,
    Real Vt)
{
    if (Vt <= 0.0)
        return 0.5 * (density_i + density_j);
    const Real arg = (potential_j - potential_i) / (2.0 * Vt);
    return density_i * avalancheMidpointAux2(arg) +
           density_j * avalancheMidpointAux2(-arg);
}

inline Real gssHoleAvalancheMidpointDensity(
    Real density_i,
    Real density_j,
    Real potential_i,
    Real potential_j,
    Real Vt)
{
    if (Vt <= 0.0)
        return 0.5 * (density_i + density_j);
    const Real arg = (potential_i - potential_j) / (2.0 * Vt);
    return density_i * avalancheMidpointAux2(arg) +
           density_j * avalancheMidpointAux2(-arg);
}

inline bool usesEdgeCurrentAvalancheSource(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           (config.currentApproximation == "density_gradient" ||
            config.currentApproximation == "grad_qf" ||
            config.currentApproximation == "cell_reconstructed" ||
            config.currentApproximation == "psi_gradient_proxy" ||
            config.currentApproximation == "cell_current_reconstructed" ||
            config.currentApproximation == "cell_vector_current_reconstructed" ||
            config.currentApproximation == "nodal_vector_current_reconstructed" ||
            config.currentApproximation == "element_edge_sg_gss_laux" ||
            config.currentApproximation == "ialmob_element_density_grad_qf" ||
            usesPhuMobElementAvalancheSource(config) ||
            config.currentApproximation == "conserved_total_current");
}

inline bool usesDirectionalEdgeAvalancheSourcePartition(
    const ImpactIonizationModelConfig& config)
{
    return usesEdgeCurrentAvalancheSource(config) &&
           (config.currentApproximation == "grad_qf" ||
            config.edgeSourcePartition == "qf_gradient");
}

inline bool usesQuasiFermiCarrierTruncation(const ImpactIonizationModelConfig& config)
{
    return !config.debugRawVanOverstraeten &&
           config.quasiFermiCarrierTruncation > 0.0;
}

inline bool usesCellGradientQuasiFermiAvalancheDrive(
    const ImpactIonizationModelConfig& config)
{
    return usesQuasiFermiAvalancheDrivingForce(config) &&
           config.quasiFermiGradientDiscretization == "cell_gradient";
}

inline bool cellTouchesContact(const DeviceMesh& mesh, const Cell& cell)
{
    for (const Contact& contact : mesh.contacts()) {
        for (Index contactNode : contact.node_ids) {
            for (Index cellNode : cell.node_ids) {
                if (contactNode == cellNode)
                    return true;
            }
        }
    }
    return false;
}

inline bool cellTouchesContactBoundaryFace(
    const DeviceMesh& mesh,
    const Cell& cell)
{
    for (const Contact& contact : mesh.contacts()) {
        std::size_t contactVertexCount = 0;
        for (Index cellNode : cell.node_ids) {
            for (Index contactNode : contact.node_ids) {
                if (cellNode == contactNode) {
                    ++contactVertexCount;
                    break;
                }
            }
        }
        if (contactVertexCount >= 2)
            return true;
    }
    return false;
}

struct ContactBoundaryFaceGeometry {
    std::array<std::size_t, 2> faceLocalNodes{};
    std::size_t oppositeLocalNode = 0;
    Point2 unitNormal = Point2::Zero();
    Point2 faceMidpoint = Point2::Zero();
    Real oppositeToFaceMidpointDistance = 0.0;
    Real normalHeight = 0.0;
    Real centroidElectricWeight = 0.0;
};

inline bool contactBoundaryFaceGeometry(
    const DeviceMesh& mesh,
    const Cell& cell,
    ContactBoundaryFaceGeometry& geometry)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        return false;
    for (const Contact& contact : mesh.contacts()) {
        std::array<bool, 3> onContact{};
        for (std::size_t local = 0; local < 3; ++local) {
            onContact[local] = std::find(
                contact.node_ids.begin(), contact.node_ids.end(),
                cell.node_ids[local]) != contact.node_ids.end();
        }
        for (std::size_t local = 0; local < 3; ++local) {
            const std::size_t next = (local + 1) % 3;
            if (!onContact[local] || !onContact[next])
                continue;
            if (!contact.edge_node_ids.empty()) {
                const Index first = cell.node_ids[local];
                const Index second = cell.node_ids[next];
                const bool exactEdge = std::any_of(
                    contact.edge_node_ids.begin(), contact.edge_node_ids.end(),
                    [&](const std::array<Index, 2>& edge) {
                        return (edge[0] == first && edge[1] == second) ||
                            (edge[0] == second && edge[1] == first);
                    });
                if (!exactEdge)
                    continue;
            }
            const std::size_t opposite = (local + 2) % 3;
            const Point2 face0 = meshPoint(mesh, cell.node_ids[local]);
            const Point2 face1 = meshPoint(mesh, cell.node_ids[next]);
            const Point2 oppositePoint =
                meshPoint(mesh, cell.node_ids[opposite]);
            const Point2 tangent = face1 - face0;
            const Real faceLength = tangent.norm();
            if (faceLength <= 1.0e-30)
                return false;
            geometry.faceLocalNodes = {local, next};
            geometry.oppositeLocalNode = opposite;
            geometry.unitNormal =
                Point2{-tangent.y() / faceLength, tangent.x() / faceLength};
            geometry.faceMidpoint = 0.5 * (face0 + face1);
            const Point2 oppositeOffset =
                oppositePoint - geometry.faceMidpoint;
            geometry.oppositeToFaceMidpointDistance = oppositeOffset.norm();
            geometry.normalHeight =
                std::abs(oppositeOffset.dot(geometry.unitNormal));
            if (geometry.oppositeToFaceMidpointDistance <= 1.0e-30 ||
                geometry.normalHeight <= 1.0e-30) {
                return false;
            }
            const Point2 centroid = (face0 + face1 + oppositePoint) / 3.0;
            const Real centroidDistance =
                std::abs((centroid - geometry.faceMidpoint)
                             .dot(geometry.unitNormal));
            geometry.centroidElectricWeight = std::clamp(
                1.0 - centroidDistance / geometry.normalHeight, 0.0, 1.0);
            return true;
        }
    }
    return false;
}

inline bool cellUsesContactElectricFieldFallback(
    const ImpactIonizationModelConfig& config,
    const DeviceMesh& mesh,
    const Cell& cell)
{
    return config.useElectricFieldAtGradQfContacts() &&
           (config.contactElectricFieldFallbackScope == "contact_boundary_face"
                ? cellTouchesContactBoundaryFace(mesh, cell)
                : cellTouchesContact(mesh, cell));
}

inline Real contactElectricFallbackImpactField(
    const ImpactIonizationModelConfig& config,
    const DeviceMesh& mesh,
    const Cell& cell,
    const Point2& electricGradient,
    Real quasiFermiField,
    const std::function<Real(Index)>& potential,
    Real fieldFactor)
{
    const Real electricMagnitude = electricGradient.norm() * fieldFactor;
    if (config.contactElectricFieldFallbackMode == "cell_gradient_magnitude")
        return electricMagnitude;

    ContactBoundaryFaceGeometry geometry;
    if (!contactBoundaryFaceGeometry(mesh, cell, geometry))
        return quasiFermiField;
    const Real faceNormalField =
        std::abs(electricGradient.dot(geometry.unitNormal)) * fieldFactor;
    if (config.contactElectricFieldFallbackMode == "face_normal")
        return faceNormalField;

    const Index face0 = cell.node_ids[geometry.faceLocalNodes[0]];
    const Index face1 = cell.node_ids[geometry.faceLocalNodes[1]];
    const Index opposite = cell.node_ids[geometry.oppositeLocalNode];
    const Real oneSidedField = std::abs(
        potential(opposite) - 0.5 * (potential(face0) + potential(face1))) /
        geometry.oppositeToFaceMidpointDistance * fieldFactor;
    if (config.contactElectricFieldFallbackMode == "one_sided")
        return oneSidedField;

    return geometry.centroidElectricWeight * faceNormalField +
           (1.0 - geometry.centroidElectricWeight) * quasiFermiField;
}


inline bool edgeTouchesContactElement(const DeviceMesh& mesh,
                                      const std::vector<std::vector<Index>>& edgeCells,
                                      Index edgeId,
                                      const std::vector<bool>& contactNodes)
{
    const Edge& edge = mesh.getEdge(edgeId);
    if (contactNodes[static_cast<std::size_t>(edge.n0)] ||
        contactNodes[static_cast<std::size_t>(edge.n1)]) {
        return true;
    }
    if (edgeId >= edgeCells.size())
        return false;
    for (Index cellId : edgeCells[edgeId]) {
        const Cell& cell = mesh.getCell(cellId);
        for (Index nodeId : cell.node_ids) {
            if (nodeId < mesh.numNodes() &&
                contactNodes[static_cast<std::size_t>(nodeId)]) {
                return true;
            }
        }
    }
    return false;
}

inline Real edgeHighFieldDrivingField(bool qfDrivingForce,
                                      Real qfField,
                                      Real electricField,
                                      const std::vector<std::vector<Index>>& edgeCells,
                                      const DeviceMesh& mesh,
                                      Index edgeId,
                                      const std::vector<bool>& contactNodes,
                                      bool useContactElectricField = true)
{
    if (!qfDrivingForce)
        return electricField;
    if (useContactElectricField && edgeTouchesContactElement(mesh, edgeCells, edgeId, contactNodes))
        return electricField;
    return qfField;
}

inline Real electronQfForAvalancheGradient(Real psi,
                                           Real phin,
                                           Real electronDensity,
                                           Real intrinsicDensity,
                                           Real Vt,
                                           const ImpactIonizationModelConfig& config)
{
    if (!usesQuasiFermiCarrierTruncation(config) || intrinsicDensity <= 0.0)
        return phin;
    const Real carrier = std::max(
        std::max(electronDensity, 0.0),
        config.quasiFermiCarrierTruncation * intrinsicDensity);
    return psi - Vt * std::log(carrier / intrinsicDensity);
}

inline Real holeQfForAvalancheGradient(Real psi,
                                       Real phip,
                                       Real holeDensity,
                                       Real intrinsicDensity,
                                       Real Vt,
                                       const ImpactIonizationModelConfig& config)
{
    if (!usesQuasiFermiCarrierTruncation(config) || intrinsicDensity <= 0.0)
        return phip;
    const Real carrier = std::max(
        std::max(holeDensity, 0.0),
        config.quasiFermiCarrierTruncation * intrinsicDensity);
    return psi + Vt * std::log(carrier / intrinsicDensity);
}

struct EdgeAvalancheDirectionalWeights {
    Real electronNode0 = 0.5;
    Real electronNode1 = 0.5;
    Real holeNode0 = 0.5;
    Real holeNode1 = 0.5;
};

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

struct NodalScalarGradientCache {
    std::vector<Point2> gradients;
    std::vector<bool> valid;
};

inline bool isTransportMaterial(const Material& material);

/// Recover a P1 nodal gradient over the complete transport-material vertex
/// star.  Sentaurus exposes vertex fields after this wider recovery rather
/// than retaining the two-cell stencil local to an individual edge.
inline NodalScalarGradientCache computeTransportNodalScalarGradientCache(
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    const std::vector<Material>&           cellMaterials,
    const CellScalarGradientCache&         cellCache)
{
    NodalScalarGradientCache output;
    output.gradients.assign(mesh.numNodes(), Point2::Zero());
    output.valid.assign(mesh.numNodes(), false);
    for (Index node = 0; node < mesh.numNodes(); ++node) {
        if (node >= nodeCells.size())
            continue;
        Point2 weightedGradient = Point2::Zero();
        Real totalArea = 0.0;
        for (const Index cellId : nodeCells[node]) {
            if (cellId >= cellMaterials.size() ||
                cellId >= cellCache.valid.size() ||
                !cellCache.valid[cellId] ||
                !isTransportMaterial(cellMaterials[cellId])) {
                continue;
            }
            const Real area = cellCache.areas[cellId];
            if (area <= 0.0)
                continue;
            weightedGradient += area * cellCache.gradients[cellId];
            totalArea += area;
        }
        if (totalArea > 0.0) {
            output.gradients[node] = weightedGradient / totalArea;
            output.valid[node] = true;
        }
    }
    return output;
}

inline Point2 edgeAveragedNodalScalarGradient(
    const DeviceMesh&                mesh,
    Index                            edgeId,
    const NodalScalarGradientCache&  cache,
    bool&                            valid)
{
    valid = false;
    if (edgeId >= mesh.numEdges())
        return Point2::Zero();
    const Edge& edge = mesh.getEdge(edgeId);
    Point2 gradient = Point2::Zero();
    Real count = 0.0;
    for (const Index node : {edge.n0, edge.n1}) {
        if (node >= cache.valid.size() || !cache.valid[node])
            continue;
        gradient += cache.gradients[node];
        count += 1.0;
    }
    if (count <= 0.0)
        return Point2::Zero();
    valid = true;
    return gradient / count;
}

inline Point2 eparallelElectricGradientForEdge(
    const ImpactIonizationModelConfig&       config,
    const std::vector<std::vector<Index>>&   edgeCells,
    const DeviceMesh&                        mesh,
    Index                                    edgeId,
    const CellScalarGradientCache&           cellCache,
    const NodalScalarGradientCache&          nodalCache,
    bool&                                    valid)
{
    if (config.eparallelFieldRecovery == "nodal_vertex_star") {
        return edgeAveragedNodalScalarGradient(
            mesh, edgeId, nodalCache, valid);
    }
    return edgeAveragedCellScalarGradient(
        edgeCells, edgeId, cellCache, valid);
}

inline std::vector<Real> computeNodeCellGradientMagnitudes(
    const std::vector<std::vector<Index>>& nodeCells,
    const CellScalarGradientCache&         cache)
{
    std::vector<Point2> gradients(nodeCells.size(), Point2::Zero());
    for (std::size_t node = 0; node < nodeCells.size(); ++node) {
        Point2 weightedGradient = Point2::Zero();
        Real totalArea = 0.0;
        for (const Index cellId : nodeCells[node]) {
            if (cellId >= cache.valid.size() || !cache.valid[cellId])
                continue;
            const Real area = cache.areas[cellId];
            if (area <= 0.0)
                continue;
            weightedGradient += area * cache.gradients[cellId];
            totalArea += area;
        }
        if (totalArea > 0.0)
            gradients[node] = weightedGradient / totalArea;
    }
    std::vector<Real> fields(nodeCells.size(), 0.0);
    for (std::size_t node = 0; node < nodeCells.size(); ++node)
        fields[node] = gradients[node].norm();
    return fields;
}

template <typename ValueAt>
inline std::vector<Real> computeNodeCellGradientMagnitudes(
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    ValueAt&&                              valueAt)
{
    return computeNodeCellGradientMagnitudes(
        nodeCells, computeCellScalarGradientCache(mesh, valueAt));
}

template <typename ValueAt>
inline std::vector<Point2> computeNodeWeightedLeastSquaresGradients(
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    ValueAt&&                              valueAt)
{
    std::vector<std::unordered_set<Index>> nodeNeighbors(mesh.numNodes());
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const Edge& edge = mesh.getEdge(edgeId);
        nodeNeighbors[edge.n0].insert(edge.n1);
        nodeNeighbors[edge.n1].insert(edge.n0);
    }

    std::vector<Point2> fields(mesh.numNodes(), Point2::Zero());
    const CellScalarGradientCache fallbackCache = computeCellScalarGradientCache(
        mesh, [&](Index node) { return valueAt(node); });

    for (Index nodeId = 0; nodeId < mesh.numNodes(); ++nodeId) {
        const Node& center = mesh.getNode(nodeId);
        const Real centerValue = valueAt(nodeId);
        Real sxx = 0.0;
        Real sxy = 0.0;
        Real syy = 0.0;
        Real sxv = 0.0;
        Real syv = 0.0;

        for (const Index neighborId : nodeNeighbors[nodeId]) {
            const Node& neighbor = mesh.getNode(neighborId);
            const Real dx = neighbor.x - center.x;
            const Real dy = neighbor.y - center.y;
            const Real distance = std::hypot(dx, dy);
            if (distance <= 1.0e-30)
                continue;
            const Real weight = 1.0 / distance;
            const Real dv = valueAt(neighborId) - centerValue;
            sxx += weight * dx * dx;
            sxy += weight * dx * dy;
            syy += weight * dy * dy;
            sxv += weight * dx * dv;
            syv += weight * dy * dv;
        }

        const Real det = sxx * syy - sxy * sxy;
        if (std::abs(det) <= 1.0e-60) {
            Point2 weightedGradient = Point2::Zero();
            Real totalArea = 0.0;
            for (const Index cellId : nodeCells[nodeId]) {
                if (cellId >= fallbackCache.valid.size() || !fallbackCache.valid[cellId])
                    continue;
                const Real area = fallbackCache.areas[cellId];
                if (area <= 0.0)
                    continue;
                weightedGradient += area * fallbackCache.gradients[cellId];
                totalArea += area;
            }
            if (totalArea > 0.0)
                fields[nodeId] = weightedGradient / totalArea;
            continue;
        }

        const Real gradX = (sxv * syy - syv * sxy) / det;
        const Real gradY = (sxx * syv - sxy * sxv) / det;
        fields[nodeId] = Point2{gradX, gradY};
    }
    return fields;
}

template <typename ValueAt>
inline std::vector<Real> computeNodeWeightedLeastSquaresGradientMagnitudes(
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    ValueAt&&                              valueAt)
{
    const std::vector<Point2> gradients = computeNodeWeightedLeastSquaresGradients(
        mesh, nodeCells, std::forward<ValueAt>(valueAt));
    std::vector<Real> fields(gradients.size(), 0.0);
    for (std::size_t node = 0; node < gradients.size(); ++node)
        fields[node] = gradients[node].norm();
    return fields;
}

inline std::vector<Real> computeNodeElectricFields(const VectorXd& psi, const DeviceMesh& mesh, Real fieldFactor)
{
    const std::vector<std::vector<Index>> nodeCells = buildNodeCellMap(mesh);
    std::vector<Real> fields = computeNodeWeightedLeastSquaresGradientMagnitudes(
        mesh, nodeCells, [&](Index node) { return psi(static_cast<int>(node)); });
    for (Real& field : fields)
        field *= fieldFactor;
    return fields;
}

inline Real bandToBandGenerationRateInternal(
    const BandToBandTunnelingModel& model,
    const PhysicalUnitSystem& unitSystem,
    Real electricFieldInternal)
{
    const Real field_V_per_m =
        unitSystem.internalElectricFieldToVPerM(electricFieldInternal);
    const Real generation_m3_per_s = model.generationRate(field_V_per_m);
    return unitSystem.m3ToInternalConcentration(generation_m3_per_s);
}

inline bool isTransportMaterial(const Material& material)
{
    return material.ni > 0.0 || material.mun > 0.0 || material.mup > 0.0;
}

/// Restrict nodal SRH/Auger to explicitly selected materials, preserving the
/// existing node volumes. Mixed semiconductor ownership needs a separate
/// material-local source integration contract and is rejected here.
inline std::vector<bool> recombinationNodeMask(const DeviceMesh& mesh,
    const std::vector<Material>& materials,const std::vector<std::string>& selected)
{
    std::vector<bool> active(mesh.numNodes(),selected.empty());
    if (selected.empty()) return active;
    std::unordered_set<std::string> names(selected.begin(),selected.end()),found;
    if (names.count("") || names.size()!=selected.size())
        throw std::invalid_argument("recombination_materials must contain unique nonempty names");
    std::vector<bool> excluded(mesh.numNodes(),false);
    for (const auto& cell:mesh.cells()) {
        const auto& name=mesh.getRegion(cell.region_id).material;
        const bool enabled=names.count(name)!=0;
        if (enabled) found.insert(name);
        if (!isTransportMaterial(materials.at(cell.id))) continue;
        for (Index node:cell.node_ids) {
            if (enabled) active[node]=true; else excluded[node]=true;
        }
    }
    if (found!=names) throw std::invalid_argument("Unknown recombination material");
    for (Index i=0;i<mesh.numNodes();++i)
        if (active[i]&&excluded[i])
            throw std::invalid_argument("Mixed semiconductor recombination ownership is unsupported");
    return active;
}

/// Return the control-volume area used only for mobile and ionized-dopant
/// charge in Poisson. Barycentric and mixed-Voronoi material ownership are
/// explicit independent policies; neither changes continuity source volumes.
inline std::vector<Real> computePoissonChargeVolumes(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials,
    PoissonChargeVolumePolicy policy)
{
    if (policy == PoissonChargeVolumePolicy::Global)
        return computeNodeVolumes(mesh);
    if (cellMaterials.size() != mesh.numCells()) {
        throw std::invalid_argument(
            "computePoissonChargeVolumes: cell material count does not match mesh.");
    }

    bool allCellsTransport = true;
    for (const Material& material : cellMaterials)
        allCellsTransport = allCellsTransport && isTransportMaterial(material);
    // Preserve the legacy arithmetic and bit pattern on a one-material
    // semiconductor mesh instead of recomputing an equivalent area sum.
    if (allCellsTransport && policy != PoissonChargeVolumePolicy::MaterialLocalCircumcentric &&
        policy != PoissonChargeVolumePolicy::MaterialLocalBox)
        return computeNodeVolumes(mesh);

    std::vector<Real> volume(mesh.numNodes(), 0.0);
    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        if (!isTransportMaterial(cellMaterials[cellId]))
            continue;
        const Cell& cell = mesh.getCell(cellId);
        if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3) {
            throw std::invalid_argument(
                "computePoissonChargeVolumes: material_local supports Tri3 cells only.");
        }
        const Real share = triangleArea(mesh, cell) / 3.0;
        const auto shares = policy == PoissonChargeVolumePolicy::MaterialLocalBox
            ? cellBoxNodeMeasures(mesh,cell.id)
            : policy == PoissonChargeVolumePolicy::MaterialLocalCircumcentric
            ? BoxGeometryBuilder::circumcentricVertexVolumes(mesh,cell)
            : policy == PoissonChargeVolumePolicy::MaterialLocalMixedVoronoi
            ? BoxGeometryBuilder::mixedVoronoiVertexVolumes(mesh,cell)
            : std::array<Real,3>{share,share,share};
        for (std::size_t k=0;k<3;++k)
            volume.at(static_cast<std::size_t>(cell.node_ids[k])) += shares[k];
    }
    if (policy == PoissonChargeVolumePolicy::MaterialLocalCircumcentric ||
        policy == PoissonChargeVolumePolicy::MaterialLocalBox) {
        for (const auto& cell : mesh.cells()) {
            if (!isTransportMaterial(cellMaterials.at(cell.id))) continue;
            for (Index node : cell.node_ids)
                if (!(volume.at(node)>0.0) || !std::isfinite(volume.at(node)))
                    throw std::invalid_argument("Circumcentric transport node volume must be positive and finite");
        }
    }
    return volume;
}

/// SRH/Auger integration measure only. Semiconductor shares at dielectric
/// interfaces exclude the dielectric area; flux, charge and avalanche retain
/// their independently selected measures. Mixed semiconductor source ownership
/// is checked by recombinationNodeMask.
inline std::vector<Real> recombinationNodeVolumes(const DeviceMesh& mesh,
    const std::vector<Material>& materials, const std::string& policy)
{
    if (policy == "legacy_node") return computeNodeVolumes(mesh);
    if (policy == "material_local_box")
        return computePoissonChargeVolumes(mesh,materials,
            PoissonChargeVolumePolicy::MaterialLocalBox);
    if (policy == "material_local_circumcentric")
        return computePoissonChargeVolumes(mesh,materials,
            PoissonChargeVolumePolicy::MaterialLocalCircumcentric);
    if (policy != "material_local_mixed_voronoi")
        throw std::invalid_argument("Unsupported recombination_volume_policy");
    if (materials.size() != mesh.numCells())
        throw std::invalid_argument("Recombination cell material count mismatch");
    std::vector<Real> volume(mesh.numNodes(), 0.0);
    for (const auto& cell : mesh.cells()) {
        if (!isTransportMaterial(materials.at(cell.id))) continue;
        if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
            throw std::invalid_argument("Material-local recombination requires Tri3 cells");
        const auto shares = BoxGeometryBuilder::mixedVoronoiVertexVolumes(mesh,cell);
        for (std::size_t k=0;k<3;++k) volume.at(cell.node_ids[k]) += shares[k];
    }
    return volume;
}

inline std::vector<Real> cellHighFieldMagnitudes(
    const CellScalarGradientCache& gradients, Real fieldFactor)
{
    std::vector<Real> result(gradients.gradients.size(), 0.0);
    for (Index cell = 0; cell < result.size(); ++cell)
        if (gradients.valid[cell])
            result[cell] = gradients.gradients[cell].norm() * fieldFactor;
    return result;
}

template <typename ReferenceAt, typename IncrementAt>
inline std::vector<Real> cellReferencedHighFieldMagnitudes(
    const DeviceMesh& mesh,
    ReferenceAt&& referenceAt, IncrementAt&& incrementAt, Real fieldFactor)
{
    CellScalarGradientCache gradients;
    gradients.gradients.resize(mesh.numCells());
    gradients.areas.resize(mesh.numCells());
    gradients.valid.resize(mesh.numCells());
    for (Index cell = 0; cell < mesh.numCells(); ++cell) {
        bool valid = false;
        Real area = 0.0;
        gradients.gradients[cell] = cellReferencedScalarGradient(
            mesh, mesh.getCell(cell), referenceAt, incrementAt, valid, area);
        gradients.areas[cell] = area;
        gradients.valid[cell] = valid;
    }
    return cellHighFieldMagnitudes(gradients, fieldFactor);
}

template <typename ValueAt>
inline Real contactCellElectricFieldMagnitudeForMobility(
    const MobilityModelConfig&               config,
    const DeviceMesh&                        mesh,
    const std::vector<std::vector<Index>>&   edgeCells,
    const std::vector<Material>&             cellMaterials,
    Index                                    edgeId,
    ValueAt&&                                potentialAt,
    Real                                     fieldFactor,
    Real                                     fallbackField,
    bool*                                    applied = nullptr,
    const std::vector<bool>*                 contactNodes = nullptr)
{
    if (applied != nullptr)
        *applied = false;
    if (!config.useElectricFieldAtGradQfContacts() ||
        edgeId >= edgeCells.size()) {
        return fallbackField;
    }

    Point2 weightedGradient = Point2::Zero();
    Real totalArea = 0.0;
    for (const Index cellId : edgeCells[edgeId]) {
        if (cellId >= cellMaterials.size() ||
            !isTransportMaterial(cellMaterials[cellId])) {
            continue;
        }
        const Cell& cell = mesh.getCell(cellId);
        const bool touchesContact = contactNodes != nullptr
            ? cellTouchesContact(cell, *contactNodes)
            : cellTouchesContact(mesh, cell);
        if (!touchesContact)
            continue;
        bool valid = false;
        Real area = 0.0;
        const Point2 gradient = cellScalarGradient(
            mesh, cell, potentialAt, valid, area);
        if (!valid || area <= 0.0)
            continue;
        weightedGradient += area * gradient;
        totalArea += area;
    }
    if (totalArea <= 0.0)
        return fallbackField;
    if (applied != nullptr)
        *applied = true;
    return (weightedGradient / totalArea).norm() * fieldFactor;
}

inline std::vector<Real> contactCellElectricFieldEdgeMagnitudesForMobility(
    const MobilityModelConfig&               config,
    const DeviceMesh&                        mesh,
    const std::vector<std::vector<Index>>&   edgeCells,
    const std::vector<Material>&             cellMaterials,
    const VectorXd&                          potential,
    Real                                     fieldFactor)
{
    // A valid contact field can be exactly zero. A negative entry means no sample.
    std::vector<Real> fields(mesh.numEdges(), -1.0);
    if (!config.useElectricFieldAtGradQfContacts()) {
        return fields;
    }
    const std::vector<bool> contactNodes = contactNodeMask(mesh);
    const CellScalarGradientCache gradients = computeCellScalarGradientCache(
        mesh, [&](Index node) { return potential(static_cast<int>(node)); });
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        if (edgeId >= edgeCells.size())
            continue;
        Point2 weightedGradient = Point2::Zero();
        Real totalArea = 0.0;
        for (const Index cellId : edgeCells[edgeId]) {
            if (cellId >= cellMaterials.size() ||
                !isTransportMaterial(cellMaterials[cellId]) ||
                cellId >= gradients.valid.size() || !gradients.valid[cellId] ||
                gradients.areas[cellId] <= 0.0 ||
                !cellTouchesContact(mesh.getCell(cellId), contactNodes)) {
                continue;
            }
            const Real area = gradients.areas[cellId];
            weightedGradient += area * gradients.gradients[cellId];
            totalArea += area;
        }
        if (totalArea > 0.0)
            fields[edgeId] = (weightedGradient / totalArea).norm() * fieldFactor;
    }
    return fields;
}

inline Real mobilityHighFieldDrivingField(
    const MobilityModelConfig& config,
    Index edgeId,
    Real quasiFermiField,
    Real electricField,
    const std::vector<Real>& contactElectricFields)
{
    if (config.highFieldDrivingForce != "quasi_fermi_gradient")
        return electricField;
    if (config.useElectricFieldAtGradQfContacts() &&
        edgeId < contactElectricFields.size() &&
        contactElectricFields[edgeId] >= 0.0) {
        return contactElectricFields[edgeId];
    }
    return quasiFermiField;
}

/**
 * Integrate local BTBT generation over semiconductor triangles and lump one
 * third of each cell source to its vertices.  Computing the field per
 * semiconductor cell is important at shared Si/oxide nodes: an unrestricted
 * nodal least-squares gradient mixes the oxide field into a silicon-only
 * material model and can exponentially over-predict E2 generation.
 */
inline std::vector<Real> bandToBandGenerationNodeSourceIntegrals(
    const BandToBandTunnelingModel& model,
    const PhysicalUnitSystem&       unitSystem,
    const DeviceMesh&               mesh,
    const std::vector<Material>&    cellMaterials,
    const VectorXd&                 psi,
    Real                            fieldFactor)
{
    std::vector<Real> sources(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    if (!model.enabled())
        return sources;

    const CellScalarGradientCache gradients = computeCellScalarGradientCache(
        mesh, [&](Index node) { return psi(static_cast<int>(node)); });
    if (model.config().sourceIntegration == "transport_node_lumped") {
        std::vector<std::unordered_set<Index>> transportNeighbors(mesh.numNodes());
        std::vector<std::vector<Index>> transportNodeCells(mesh.numNodes());
        std::vector<Real> transportNodeAreas(mesh.numNodes(), 0.0);

        for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
            if (cellId >= cellMaterials.size() ||
                !isTransportMaterial(cellMaterials[cellId]) ||
                cellId >= gradients.valid.size() || !gradients.valid[cellId] ||
                gradients.areas[cellId] <= 0.0) {
                continue;
            }
            const Cell& cell = mesh.getCell(cellId);
            if (cell.node_ids.empty())
                continue;
            const Real lumpedArea = gradients.areas[cellId] /
                static_cast<Real>(cell.node_ids.size());
            for (const Index node : cell.node_ids) {
                transportNodeCells[node].push_back(cellId);
                transportNodeAreas[node] += lumpedArea;
                for (const Index neighbor : cell.node_ids) {
                    if (neighbor != node)
                        transportNeighbors[node].insert(neighbor);
                }
            }
        }

        for (Index nodeId = 0; nodeId < mesh.numNodes(); ++nodeId) {
            if (transportNodeAreas[nodeId] <= 0.0)
                continue;
            const Node& center = mesh.getNode(nodeId);
            const Real centerValue = psi(static_cast<int>(nodeId));
            Real sxx = 0.0;
            Real sxy = 0.0;
            Real syy = 0.0;
            Real sxv = 0.0;
            Real syv = 0.0;
            for (const Index neighborId : transportNeighbors[nodeId]) {
                const Node& neighbor = mesh.getNode(neighborId);
                const Real dx = neighbor.x - center.x;
                const Real dy = neighbor.y - center.y;
                const Real distance = std::hypot(dx, dy);
                if (distance <= 1.0e-30)
                    continue;
                const Real weight = 1.0 / distance;
                const Real dv = psi(static_cast<int>(neighborId)) - centerValue;
                sxx += weight * dx * dx;
                sxy += weight * dx * dy;
                syy += weight * dy * dy;
                sxv += weight * dx * dv;
                syv += weight * dy * dv;
            }

            Point2 gradient = Point2::Zero();
            const Real det = sxx * syy - sxy * sxy;
            if (std::abs(det) > 1.0e-60) {
                gradient.x() = (sxv * syy - syv * sxy) / det;
                gradient.y() = (sxx * syv - sxy * sxv) / det;
            } else {
                Real totalArea = 0.0;
                for (const Index cellId : transportNodeCells[nodeId]) {
                    const Real area = gradients.areas[cellId];
                    gradient += area * gradients.gradients[cellId];
                    totalArea += area;
                }
                if (totalArea > 0.0)
                    gradient /= totalArea;
            }
            const Real generation = bandToBandGenerationRateInternal(
                model, unitSystem, gradient.norm() * fieldFactor);
            sources[nodeId] = generation * transportNodeAreas[nodeId];
        }
        return sources;
    }

    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        if (cellId >= cellMaterials.size() ||
            !isTransportMaterial(cellMaterials[cellId]) ||
            cellId >= gradients.valid.size() || !gradients.valid[cellId]) {
            continue;
        }
        const Cell& cell = mesh.getCell(cellId);
        if (cell.node_ids.empty() || gradients.areas[cellId] <= 0.0)
            continue;
        const Real generation = bandToBandGenerationRateInternal(
            model, unitSystem, gradients.gradients[cellId].norm() * fieldFactor);
        const Real lumped = generation * gradients.areas[cellId] /
            static_cast<Real>(cell.node_ids.size());
        for (Index node : cell.node_ids)
            sources[node] += lumped;
    }
    return sources;
}

inline std::vector<Real> transportNodeLumpedAreas(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials)
{
    std::vector<Real> areas(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    const CellScalarGradientCache geometry = computeCellScalarGradientCache(
        mesh, [](Index) { return 0.0; });
    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        if (cellId >= cellMaterials.size() ||
            !isTransportMaterial(cellMaterials[cellId]) ||
            cellId >= geometry.valid.size() || !geometry.valid[cellId]) {
            continue;
        }
        const Cell& cell = mesh.getCell(cellId);
        if (cell.node_ids.empty())
            continue;
        const Real lumped = geometry.areas[cellId] /
            static_cast<Real>(cell.node_ids.size());
        for (Index node : cell.node_ids)
            areas[node] += lumped;
    }
    return areas;
}

inline Real edgeQuasiFermiCoefficientField(
    const ImpactIonizationModelConfig&     config,
    Real                                   edgeQfField,
    Real                                   electricField,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    const std::vector<bool>&               contactNodes,
    const CellScalarGradientCache&         qfGradientCache,
    Real                                   fieldFactor)
{
    if (usesCellGradientQuasiFermiAvalancheDrive(config)) {
        if (config.useElectricFieldAtGradQfContacts() &&
            edgeTouchesContactElement(mesh, edgeCells, edgeId, contactNodes))
            return electricField;
        bool validGradient = false;
        const Point2 gradient = edgeAveragedCellScalarGradient(
            edgeCells, edgeId, qfGradientCache, validGradient);
        return validGradient ? gradient.norm() * fieldFactor : edgeQfField;
    }
    if (config.debugRawVanOverstraeten)
        return edgeQfField;
    return edgeHighFieldDrivingField(
        true, edgeQfField, electricField, edgeCells, mesh, edgeId, contactNodes,
        config.useElectricFieldAtGradQfContacts(true));
}

inline std::vector<Real> computeElectronAvalancheNodeQuasiFermiDrivingFields(
    const ImpactIonizationModelConfig&     config,
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    const VectorXd&                        psi,
    const VectorXd&                        phin,
    const VectorXd&                        n,
    const std::vector<Real>&               ni,
    Real                                   Vt,
    Real                                   fieldFactor = 1.0)
{
    std::vector<Real> fields = !usesCellGradientQuasiFermiAvalancheDrive(config)
        ? computeNodeScalarGradientMagnitudes(phin, mesh)
        : computeNodeCellGradientMagnitudes(
            mesh, nodeCells, [&](Index node) {
                const int idx = static_cast<int>(node);
                return electronQfForAvalancheGradient(
                    psi(idx), phin(idx), n(idx), ni[node], Vt, config);
            });
    for (Real& field : fields)
        field *= fieldFactor;
    return fields;
}

inline std::vector<Real> computeHoleAvalancheNodeQuasiFermiDrivingFields(
    const ImpactIonizationModelConfig&     config,
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    const VectorXd&                        psi,
    const VectorXd&                        phip,
    const VectorXd&                        p,
    const std::vector<Real>&               ni,
    Real                                   Vt,
    Real                                   fieldFactor = 1.0)
{
    std::vector<Real> fields = !usesCellGradientQuasiFermiAvalancheDrive(config)
        ? computeNodeScalarGradientMagnitudes(phip, mesh)
        : computeNodeCellGradientMagnitudes(
            mesh, nodeCells, [&](Index node) {
                const int idx = static_cast<int>(node);
                return holeQfForAvalancheGradient(
                    psi(idx), phip(idx), p(idx), ni[node], Vt, config);
            });
    for (Real& field : fields)
        field *= fieldFactor;
    return fields;
}

template <typename ValueAt>
inline Real edgeMinusGradientUnitDot(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    ValueAt&&                              valueAt)
{
    const Edge& edge = mesh.getEdge(edgeId);
    const Node& n0 = mesh.getNode(edge.n0);
    const Node& n1 = mesh.getNode(edge.n1);
    if (edge.length <= 1.0e-30)
        return 0.0;

    bool validGradient = false;
    const Point2 gradient = edgeAveragedCellScalarGradient(
        edgeCells, mesh, edgeId, valueAt, validGradient);
    if (!validGradient)
        return 0.0;

    const Point2 minusGradient = -gradient;
    const Real gradientNorm = minusGradient.norm();
    if (gradientNorm <= 1.0e-300)
        return 0.0;

    const Point2 edgeUnit{(n1.x - n0.x) / edge.length, (n1.y - n0.y) / edge.length};
    return std::clamp(edgeUnit.dot(minusGradient / gradientNorm), -1.0, 1.0);
}

inline Real edgeMinusGradientUnitDot(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    const CellScalarGradientCache&         cache)
{
    const Edge& edge = mesh.getEdge(edgeId);
    const Node& n0 = mesh.getNode(edge.n0);
    const Node& n1 = mesh.getNode(edge.n1);
    if (edge.length <= 1.0e-30)
        return 0.0;

    bool validGradient = false;
    const Point2 gradient = edgeAveragedCellScalarGradient(
        edgeCells, edgeId, cache, validGradient);
    if (!validGradient)
        return 0.0;

    const Point2 minusGradient = -gradient;
    const Real gradientNorm = minusGradient.norm();
    if (gradientNorm <= 1.0e-300)
        return 0.0;

    const Point2 edgeUnit{(n1.x - n0.x) / edge.length, (n1.y - n0.y) / edge.length};
    return std::clamp(edgeUnit.dot(minusGradient / gradientNorm), -1.0, 1.0);
}

inline EdgeAvalancheDirectionalWeights edgeAvalancheDirectionalWeights(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    const CellScalarGradientCache&         electronGradientCache,
    const CellScalarGradientCache&         holeGradientCache)
{
    EdgeAvalancheDirectionalWeights weights;
    const Real electronDot = edgeMinusGradientUnitDot(
        edgeCells, mesh, edgeId, electronGradientCache);
    const Real holeDot = edgeMinusGradientUnitDot(
        edgeCells, mesh, edgeId, holeGradientCache);

    weights.electronNode0 = std::clamp(0.5 + 0.5 * electronDot, 0.0, 1.0);
    weights.electronNode1 = 1.0 - weights.electronNode0;
    weights.holeNode1 = std::clamp(0.5 + 0.5 * holeDot, 0.0, 1.0);
    weights.holeNode0 = 1.0 - weights.holeNode1;
    return weights;
}

template <typename ElectronQfAt, typename HoleQfAt>
inline EdgeAvalancheDirectionalWeights edgeAvalancheDirectionalWeights(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    ElectronQfAt&&                         electronQfAt,
    HoleQfAt&&                             holeQfAt)
{
    EdgeAvalancheDirectionalWeights weights;
    const Real electronDot = edgeMinusGradientUnitDot(
        edgeCells, mesh, edgeId, electronQfAt);
    const Real holeDot = edgeMinusGradientUnitDot(
        edgeCells, mesh, edgeId, holeQfAt);

    weights.electronNode0 = std::clamp(0.5 + 0.5 * electronDot, 0.0, 1.0);
    weights.electronNode1 = 1.0 - weights.electronNode0;
    weights.holeNode1 = std::clamp(0.5 + 0.5 * holeDot, 0.0, 1.0);
    weights.holeNode0 = 1.0 - weights.holeNode1;
    return weights;
}

struct TriangleGssAvalancheSourceRecord {
    Index cellId = 0;
    int localEdge = -1;
    Index edgeId = 0;
    Index node0 = 0;
    Index node1 = 0;
    Real edgeLength = 0.0;
    Real truncatedPartialVolume = 0.0;
    Real electronCellQfField = 0.0;
    Real holeCellQfField = 0.0;
    Real electronImpactField = 0.0;
    Real holeImpactField = 0.0;
    Real electronEdgeQfField = 0.0;
    Real holeEdgeQfField = 0.0;
    Real electronMidpointDensity = 0.0;
    Real holeMidpointDensity = 0.0;
    Real electronMobilityDrivingField = 0.0;
    Real holeMobilityDrivingField = 0.0;
    Real electronLowFieldMobility = 0.0;
    Real holeLowFieldMobility = 0.0;
    Real electronMobility = 0.0;
    Real holeMobility = 0.0;
    Real electronAlpha = 0.0;
    Real holeAlpha = 0.0;
    Real electronFluxProxy = 0.0;
    Real holeFluxProxy = 0.0;
    Real electronSourceIntegral = 0.0;
    Real holeSourceIntegral = 0.0;
    Real edgeSourceIntegral = 0.0;
    Real node0SourceIntegral = 0.0;
    Real node1SourceIntegral = 0.0;
};

inline Real triangleGssEndpointAveragedMobility(
    const MobilityModelConfig&    mobilityConfig,
    const MobilityModel&          mobility,
    const DeviceMesh&             mesh,
    const DopingModel&            doping,
    const std::vector<Material>&  cellMaterials,
    const VectorXd&               n,
    const VectorXd&               p,
    Index                         cellId,
    Index                         node0,
    Index                         node1,
    CarrierType                   carrier,
    Real                          drivingField,
    const VectorXd*               psi = nullptr,
    const std::vector<Index>*     cellEdgeIds = nullptr,
    Real                          fieldFactor = 1.0)
{
    const Material& material = cellMaterials.at(static_cast<std::size_t>(cellId));
    const auto [surfaceField, surfaceDistance] = [&]() -> std::pair<Real, Real> {
        if (!isSurfaceMobilityModel(mobilityConfig)) return {0.0, 0.0};
        const auto& surface = mobilityConfig.surface;
        if (cellId < surface.cellNormalFields.size() && cellId < surface.cellDistances.size()) {
            Real normalField = surface.cellNormalFields[cellId];
            // Geometry is invariant, but the trial potential must update Enormal.
            if (psi && cellId < surface.cellNormalX.size() && cellId < surface.cellNormalY.size()) {
                bool valid = false;
                Real area = 0.0;
                const Point2 gradient = cellScalarGradient(mesh, mesh.getCell(cellId),
                    [&](Index node) { return (*psi)(node); }, valid, area);
                if (valid)
                    normalField = std::abs(gradient.x() * surface.cellNormalX[cellId] +
                        gradient.y() * surface.cellNormalY[cellId]) * surface.coordinateFieldFactor;
            }
            return {normalField, surface.cellDistances[cellId]};
        }
        return psi && cellEdgeIds ? nearestSurfaceFieldAndDistanceForCell(
            mesh, buildEdgeCellMap(mesh), *psi, cellId, mobilityConfig, fieldFactor)
            : std::pair<Real, Real>{0.0, 0.0};
    }();
    const auto atNode = [&](Index node) {
        const Real mobilityDoping = nodeMobilityDopingConcentration(
            mesh, doping, node, cellId, &mobilityConfig);
        const MobilityDopants dopants{doping.donors(node), doping.acceptors(node)};
        return carrier == CarrierType::Electron
            ? mobility.electronMobility(
                material, mobilityDoping, n(static_cast<int>(node)),
                p(static_cast<int>(node)), drivingField,
                surfaceField, surfaceDistance, dopants)
            : mobility.holeMobility(
                material, mobilityDoping, n(static_cast<int>(node)),
                p(static_cast<int>(node)), drivingField,
                surfaceField, surfaceDistance, dopants);
    };
    return 0.5 * (atNode(node0) + atNode(node1));
}

inline std::vector<TriangleGssAvalancheSourceRecord>
triangleGssAvalancheSourceRecordsForCell(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<Index>&          cellEdgeIds,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    Index                              cellId,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    Real                               Vt,
    Real                               fieldFactor = 1.0)
{
    const Cell& cell = mesh.getCell(cellId);
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3) {
        throw std::invalid_argument(
            "triangle GSS avalanche source requires Tri3 cells; unsupported cell " +
            std::to_string(cellId));
    }

    // Keep the primal triangle-GSS source on exactly the same material
    // support as its local-AD/finite-difference Jacobian.  Doping-based
    // mobility models can otherwise return a finite mobility for an
    // insulator cell whose vertices are shared with silicon, which creates a
    // nonzero oxide-side avalanche residual with no corresponding Jacobian
    // contribution.
    const Material& material =
        cellMaterials.at(static_cast<std::size_t>(cellId));
    if (material.ni <= 0.0 ||
        (material.mun <= 0.0 && material.mup <= 0.0)) {
        return {};
    }

    bool electronGradientValid = false;
    bool holeGradientValid = false;
    Real electronDoubleArea = 0.0;
    Real holeDoubleArea = 0.0;
    const Point2 electronGradient =
        cellScalarGradient(mesh, cell, [&](Index node) {
            return phin(static_cast<int>(node));
        }, electronGradientValid, electronDoubleArea);
    const Point2 holeGradient =
        cellScalarGradient(mesh, cell, [&](Index node) {
            return phip(static_cast<int>(node));
        }, holeGradientValid, holeDoubleArea);
    if (!electronGradientValid || !holeGradientValid)
        return {};

    const Real electronCellField = electronGradient.norm() * fieldFactor;
    const Real holeCellField = holeGradient.norm() * fieldFactor;
    Real electronImpactField = electronCellField;
    Real holeImpactField = holeCellField;
    if (cellUsesContactElectricFieldFallback(config, mesh, cell)) {
        bool electricGradientValid = false;
        Real electricDoubleArea = 0.0;
        const Point2 electricGradient =
            cellScalarGradient(mesh, cell, [&](Index node) {
                return psi(static_cast<int>(node));
            }, electricGradientValid, electricDoubleArea);
        if (!electricGradientValid)
            return {};
        const auto potential = [&](Index node) {
            return psi(static_cast<int>(node));
        };
        electronImpactField = contactElectricFallbackImpactField(
            config, mesh, cell, electricGradient, electronCellField,
            potential, fieldFactor);
        holeImpactField = contactElectricFallbackImpactField(
            config, mesh, cell, electricGradient, holeCellField,
            potential, fieldFactor);
    }
    const Real electronAlpha = impact.electronCoefficient(electronImpactField);
    const Real holeAlpha = impact.holeCoefficient(holeImpactField);
    std::vector<TriangleGssAvalancheSourceRecord> records;
    records.reserve(3);

    for (int localEdge = 0; localEdge < 3; ++localEdge) {
        const Index node0 = cell.node_ids[static_cast<std::size_t>(localEdge)];
        const Index node1 =
            cell.node_ids[static_cast<std::size_t>((localEdge + 1) % 3)];
        Index edgeId = mesh.numEdges();
        for (Index candidate : cellEdgeIds) {
            const Edge& edge = mesh.getEdge(candidate);
            if ((edge.n0 == node0 && edge.n1 == node1) ||
                (edge.n0 == node1 && edge.n1 == node0)) {
                edgeId = candidate;
                break;
            }
        }
        if (edgeId >= mesh.numEdges())
            throw std::runtime_error("triangle GSS avalanche source could not map a cell edge");
        const Edge& edge = mesh.getEdge(edgeId);
        if (edge.length <= 1.0e-30)
            continue;

        TriangleGssAvalancheSourceRecord record;
        record.cellId = cellId;
        record.localEdge = localEdge;
        record.edgeId = edgeId;
        record.node0 = node0;
        record.node1 = node1;
        record.edgeLength = edge.length;
        record.truncatedPartialVolume =
            geniusTri3TruncatedPartialVolumeWithEdge(
                mesh, cell, node0, node1) * config.sourceGeometryScale;
        record.electronCellQfField = electronCellField;
        record.holeCellQfField = holeCellField;
        record.electronImpactField = electronImpactField;
        record.holeImpactField = holeImpactField;
        record.electronEdgeQfField =
            std::abs(phin(static_cast<int>(node1)) - phin(static_cast<int>(node0))) /
            edge.length * fieldFactor;
        record.holeEdgeQfField =
            std::abs(phip(static_cast<int>(node1)) - phip(static_cast<int>(node0))) /
            edge.length * fieldFactor;
        record.electronMidpointDensity = gssElectronAvalancheMidpointDensity(
            n(static_cast<int>(node0)), n(static_cast<int>(node1)),
            psi(static_cast<int>(node0)), psi(static_cast<int>(node1)), Vt);
        record.holeMidpointDensity = gssHoleAvalancheMidpointDensity(
            p(static_cast<int>(node0)), p(static_cast<int>(node1)),
            psi(static_cast<int>(node0)), psi(static_cast<int>(node1)), Vt);
        record.electronMobilityDrivingField = record.electronEdgeQfField;
        record.holeMobilityDrivingField = record.holeEdgeQfField;
        record.electronLowFieldMobility = triangleGssEndpointAveragedMobility(
            mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId, node0, node1,
            CarrierType::Electron, 0.0, &psi, &cellEdgeIds, fieldFactor);
        record.holeLowFieldMobility = triangleGssEndpointAveragedMobility(
            mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId, node0, node1,
            CarrierType::Hole, 0.0, &psi, &cellEdgeIds, fieldFactor);
        record.electronMobility = triangleGssEndpointAveragedMobility(
            mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId, node0, node1,
            CarrierType::Electron, record.electronEdgeQfField,
            &psi, &cellEdgeIds, fieldFactor);
        record.holeMobility = triangleGssEndpointAveragedMobility(
            mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId, node0, node1,
            CarrierType::Hole, record.holeEdgeQfField,
            &psi, &cellEdgeIds, fieldFactor);
        record.electronAlpha = electronAlpha;
        record.holeAlpha = holeAlpha;
        record.electronFluxProxy = record.electronMobility *
            record.electronMidpointDensity * record.electronEdgeQfField;
        record.holeFluxProxy = record.holeMobility *
            record.holeMidpointDensity * record.holeEdgeQfField;
        record.electronSourceIntegral = electronAlpha *
            record.electronFluxProxy * record.truncatedPartialVolume;
        record.holeSourceIntegral = holeAlpha *
            record.holeFluxProxy * record.truncatedPartialVolume;
        record.edgeSourceIntegral =
            record.electronSourceIntegral + record.holeSourceIntegral;
        record.node0SourceIntegral = 0.5 * record.edgeSourceIntegral;
        record.node1SourceIntegral = 0.5 * record.edgeSourceIntegral;
        records.push_back(record);
    }
    return records;
}

inline std::vector<TriangleGssAvalancheSourceRecord>
triangleGssAvalancheSourceRecords(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    const std::vector<Real>&,
    Real                               Vt,
    Real                               fieldFactor = 1.0)
{
    std::vector<TriangleGssAvalancheSourceRecord> records;
    const auto cellEdges = buildCellEdgeMap(edgeCells, mesh);
    records.reserve(static_cast<std::size_t>(mesh.numCells()) * 3);

    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        auto cellRecords = triangleGssAvalancheSourceRecordsForCell(
            config, impact, mobilityConfig, mobility,
            cellEdges.at(static_cast<std::size_t>(cellId)),
            mesh, doping, cellMaterials, cellId, psi, phin, phip, n, p, Vt,
            fieldFactor);
        records.insert(records.end(), cellRecords.begin(), cellRecords.end());
    }
    return records;
}

inline std::optional<Point2> ialAvalancheBoundaryTangent(
    const ImpactIonizationModelConfig& impact,
    const MobilityModelConfig& mobility, Index cellId);

#include "vela/equation/ElementEdgeGssLauxAD.inl"
#include "vela/equation/IalElementAvalancheAssembly.inl"

struct ElementEdgeGssLauxAvalancheSourceRecord {
    Index cellId = 0;
    std::array<Index, 3> edgeIds{};
    std::array<Real, 3> edgeLengths{};
    std::array<Real, 3> edgePartialVolumes{};
    std::array<Real, 3> vertexMeasures{};
    std::array<Real, 3> electronMobilities{};
    std::array<Real, 3> holeMobilities{};
    std::array<Real, 3> electronLowFieldMobilities{};
    std::array<Real, 3> holeLowFieldMobilities{};
    std::array<Real, 3> electronMobilityDrivingFields{};
    std::array<Real, 3> holeMobilityDrivingFields{};
    std::array<Real, 3> electronSignedEdgeFlux{};
    std::array<Real, 3> holeSignedEdgeFlux{};
    Point2 electronCurrentVector = Point2::Zero();
    Point2 holeCurrentVector = Point2::Zero();
    Real electronImpactField = 0.0;
    Real holeImpactField = 0.0;
    Real electronAlpha = 0.0;
    Real holeAlpha = 0.0;
    std::array<Real, 3> electronSourceIntegrals{};
    std::array<Real, 3> holeSourceIntegrals{};
    std::array<Real, 3> combinedSourceIntegrals{};
};

inline std::optional<Point2> ialAvalancheBoundaryTangent(
    const ImpactIonizationModelConfig& impact,
    const MobilityModelConfig& mobility, Index cellId)
{
    if (!impact.ialmobBoundaryFieldProjection) return std::nullopt;
    if (mobility.model != "ialmob" || !mobility.ialmobGeometry) {
        throw std::invalid_argument(
            "ialmob_boundary_field_projection requires prepared element IALMob geometry");
    }
    const auto& geometry = *mobility.ialmobGeometry;
    const int support = geometry.cellSupportIndex.at(cellId);
    if (support < 0) return std::nullopt;
    const auto& cell = geometry.cells.at(static_cast<std::size_t>(support)).geometry;
    if (!cell.partialBoundaryLayer) return std::nullopt;
    return Point2{cell.boundaryTangent[0], cell.boundaryTangent[1]};
}

inline ElementEdgeGssLauxAvalancheSourceRecord
elementEdgeGssLauxAvalancheSourceRecordForCell(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<Index>&          cellEdgeIds,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    Index                              cellId,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    const std::vector<Real>&           ni,
    Real                               Vt,
    Real                               fieldFactor = 1.0,
    bool                               populationFlux = false)
{
    if (!usesElementEdgeGssLauxAvalancheSource(config)) {
        throw std::invalid_argument(
            "element-edge GSS/Laux record requires its canonical configuration");
    }
    const Cell& cell = mesh.getCell(cellId);
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3) {
        throw std::invalid_argument(
            "element-edge GSS/Laux avalanche source requires Tri3 cells");
    }

    ElementEdgeGssLauxAvalancheSourceRecord record;
    record.cellId = cellId;
    record.edgePartialVolumes = tri3ElementEdgeBoxPartialVolumes(mesh, cell);
    record.vertexMeasures = tri3ElementVertexBoxMeasures(mesh, cell);
    // Match the transport support used by the source Jacobian. A doping-based
    // surface model can return positive mobility in an insulator; silicon
    // densities on shared vertices must not generate avalanche inside it.
    const Material& material = cellMaterials.at(static_cast<std::size_t>(cellId));
    if (material.ni <= 0.0 || (material.mun <= 0.0 && material.mup <= 0.0))
        return record;

    bool electricGradientValid = false;
    Real electricDoubleArea = 0.0;
    const Point2 electricGradient =
        cellScalarGradient(mesh, cell, [&](Index node) {
            return psi(static_cast<int>(node));
        }, electricGradientValid, electricDoubleArea);
    bool electronGradientValid = false;
    bool holeGradientValid = false;
    Real electronDoubleArea = 0.0;
    Real holeDoubleArea = 0.0;
    const Point2 electronGradient =
        cellScalarGradient(mesh, cell, [&](Index node) {
            return phin(static_cast<int>(node));
        }, electronGradientValid, electronDoubleArea);
    const Point2 holeGradient =
        cellScalarGradient(mesh, cell, [&](Index node) {
            return phip(static_cast<int>(node));
        }, holeGradientValid, holeDoubleArea);
    if (!electricGradientValid || !electronGradientValid ||
        !holeGradientValid) {
        throw std::invalid_argument(
            "degenerate triangle cannot evaluate avalanche driving fields");
    }

    const bool useContactFallback =
        cellUsesContactElectricFieldFallback(config, mesh, cell);
    const auto boundaryTangent = ialAvalancheBoundaryTangent(config, mobilityConfig, cellId);
    const Real electronQfField = (boundaryTangent
        ? std::abs(electronGradient.dot(*boundaryTangent)) : electronGradient.norm()) * fieldFactor;
    const Real holeQfField = (boundaryTangent
        ? std::abs(holeGradient.dot(*boundaryTangent)) : holeGradient.norm()) * fieldFactor;
    if (config.drivingForce == "electric_field") {
        record.electronImpactField = electricGradient.norm() * fieldFactor;
        record.holeImpactField = record.electronImpactField;
    } else if (useContactFallback) {
        const auto potential = [&](Index node) {
            return psi(static_cast<int>(node));
        };
        record.electronImpactField = contactElectricFallbackImpactField(
            config, mesh, cell, electricGradient, electronQfField,
            potential, fieldFactor);
        record.holeImpactField = contactElectricFallbackImpactField(
            config, mesh, cell, electricGradient, holeQfField,
            potential, fieldFactor);
    } else {
        record.electronImpactField = electronQfField;
        record.holeImpactField = holeQfField;
    }
    record.electronAlpha =
        impact.electronCoefficient(record.electronImpactField);
    record.holeAlpha =
        impact.holeCoefficient(record.holeImpactField);

    IalElementMobilityResult ialCell;
    if (mobilityConfig.model=="ialmob") {
        std::array<IalElementVertexState,3> state;
        for (std::size_t k=0;k<3;++k) {
            const auto i=cell.node_ids[k];const Real factor=mobilityConfig.internalConcentrationToM3;
            state[k]={psi[i],phin[i],phip[i],doping.donors(i)*factor,doping.acceptors(i)*factor,
                n[i]*factor,p[i]*factor};
        }
        ialCell=evaluateIalTransportCell(mobilityConfig,cellId,state,false);
    }

    for (int localEdge = 0; localEdge < 3; ++localEdge) {
        const std::size_t local = static_cast<std::size_t>(localEdge);
        const Index node0 = cell.node_ids[local];
        const Index node1 =
            cell.node_ids[static_cast<std::size_t>((localEdge + 1) % 3)];
        const Index edgeId =
            edgeIdForNodePair(mesh, cellEdgeIds, node0, node1);
        if (edgeId >= mesh.numEdges()) {
            throw std::runtime_error(
                "element-edge GSS/Laux source could not map a cell edge");
        }
        const Real edgeLength =
            (meshPoint(mesh, node1) - meshPoint(mesh, node0)).norm();
        if (edgeLength <= 1.0e-30) {
            throw std::invalid_argument(
                "degenerate triangle edge cannot evaluate an SG current");
        }
        const Real electricEdgeField =
            std::abs(
                psi(static_cast<int>(node1)) -
                psi(static_cast<int>(node0))) /
            edgeLength * fieldFactor;
        const bool qfMobility =
            mobilityConfig.highFieldDrivingForce == "quasi_fermi_gradient";
        record.edgeIds[local] = edgeId;
        record.edgeLengths[local] = edgeLength;

        const Real electronEdgeField =
            std::abs(
                phin(static_cast<int>(node1)) -
                phin(static_cast<int>(node0))) /
            edgeLength * fieldFactor;
        const Real holeEdgeField =
            std::abs(
                phip(static_cast<int>(node1)) -
                phip(static_cast<int>(node0))) /
            edgeLength * fieldFactor;
        const Real electronMobilityDrive =
            qfMobility
            ? (mobilityConfig.usesCellLocalHighField()
                ? electronGradient.norm() * fieldFactor
                : electronEdgeField)
            : electricEdgeField;
        const Real holeMobilityDrive =
            qfMobility
            ? (mobilityConfig.usesCellLocalHighField()
                ? holeGradient.norm() * fieldFactor
                : holeEdgeField)
            : electricEdgeField;
        const Real electronLowFieldMobility = mobilityConfig.model=="ialmob" ? ialCell.electronLowField.value :
            triangleGssEndpointAveragedMobility(
                mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId,
                node0, node1, CarrierType::Electron, 0.0,
                &psi, &cellEdgeIds, fieldFactor);
        const Real holeLowFieldMobility = mobilityConfig.model=="ialmob" ? ialCell.holeLowField.value :
            triangleGssEndpointAveragedMobility(
                mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId,
                node0, node1, CarrierType::Hole, 0.0,
                &psi, &cellEdgeIds, fieldFactor);
        const Real electronMobility = mobilityConfig.model=="ialmob" ? ialCell.electron.value :
            triangleGssEndpointAveragedMobility(
                mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId,
                node0, node1, CarrierType::Electron,
                electronMobilityDrive, &psi, &cellEdgeIds, fieldFactor);
        const Real holeMobility = mobilityConfig.model=="ialmob" ? ialCell.hole.value :
            triangleGssEndpointAveragedMobility(
                mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId,
                node0, node1, CarrierType::Hole,
                holeMobilityDrive, &psi, &cellEdgeIds, fieldFactor);
        record.electronLowFieldMobilities[local] = electronLowFieldMobility;
        record.holeLowFieldMobilities[local] = holeLowFieldMobility;
        record.electronMobilityDrivingFields[local] = electronMobilityDrive;
        record.holeMobilityDrivingFields[local] = holeMobilityDrive;
        record.electronMobilities[local] = electronMobility;
        record.holeMobilities[local] = holeMobility;
        record.electronSignedEdgeFlux[local] =
            electronMobility <= 0.0 ? 0.0
            : populationFlux
            ? sgBoltzmannPopulationContinuityFlux(
                n(static_cast<int>(node0)), n(static_cast<int>(node1)),
                ni.at(node0), ni.at(node1),
                (psi(static_cast<int>(node1)) - psi(static_cast<int>(node0))),
                Vt, electronMobility * Vt * fieldFactor / edgeLength, true)
            : sgElectronContinuityFluxFromQuasiFermiVariableNi(
                ni.at(node0), ni.at(node1),
                psi(static_cast<int>(node0)), psi(static_cast<int>(node1)),
                phin(static_cast<int>(node0)), phin(static_cast<int>(node1)),
                Vt, electronMobility * Vt * fieldFactor / edgeLength);
        record.holeSignedEdgeFlux[local] =
            holeMobility <= 0.0 ? 0.0
            : populationFlux
            ? sgBoltzmannPopulationContinuityFlux(
                p(static_cast<int>(node0)), p(static_cast<int>(node1)),
                ni.at(node0), ni.at(node1),
                -(psi(static_cast<int>(node1)) - psi(static_cast<int>(node0))),
                Vt, holeMobility * Vt * fieldFactor / edgeLength, true)
            : sgHoleContinuityFluxFromQuasiFermiVariableNi(
                ni.at(node0), ni.at(node1),
                psi(static_cast<int>(node0)), psi(static_cast<int>(node1)),
                phip(static_cast<int>(node0)), phip(static_cast<int>(node1)),
                Vt, holeMobility * Vt * fieldFactor / edgeLength);
    }

    record.electronCurrentVector = gssLauxTri3CurrentVector(
        mesh, cell, record.electronSignedEdgeFlux);
    record.holeCurrentVector = gssLauxTri3CurrentVector(
        mesh, cell, record.holeSignedEdgeFlux);
    std::array<Real, 3> localPsi{};
    std::array<Real, 3> localPhin{};
    std::array<Real, 3> localPhip{};
    std::array<Real, 3> localElectronDensity{};
    std::array<Real, 3> localHoleDensity{};
    std::array<Real, 3> localIntrinsicDensity{};
    for (std::size_t localNode = 0; localNode < 3; ++localNode) {
        const Index node = cell.node_ids[localNode];
        localPsi[localNode] = psi(static_cast<int>(node));
        localPhin[localNode] = phin(static_cast<int>(node));
        localPhip[localNode] = phip(static_cast<int>(node));
        localElectronDensity[localNode] = n(static_cast<int>(node));
        localHoleDensity[localNode] = p(static_cast<int>(node));
        localIntrinsicDensity[localNode] = ni.at(node);
    }
    if (isSurfaceMobilityModel(mobilityConfig) || mobilityConfig.model=="ialmob") {
        const Real electronGeneration = record.electronAlpha *
            record.electronCurrentVector.norm();
        const Real holeGeneration = record.holeAlpha *
            record.holeCurrentVector.norm();
        const auto vertexMeasures = tri3ElementVertexBoxMeasures(mesh, cell);
        for (std::size_t localNode = 0; localNode < 3; ++localNode) {
            const Real measure = vertexMeasures[localNode] *
                config.sourceGeometryScale;
            record.electronSourceIntegrals[localNode] =
                electronGeneration * measure;
            record.holeSourceIntegrals[localNode] =
                holeGeneration * measure;
            record.combinedSourceIntegrals[localNode] =
                record.electronSourceIntegrals[localNode] +
                record.holeSourceIntegrals[localNode];
        }
    } else {
        const auto sharedSourceIntegrals =
            elementEdgeGssLauxAvalancheSourceIntegralsLocal<Real>(
                config, mobilityConfig, mobility, cellEdgeIds, mesh, doping,
                cellMaterials, cellId, localPsi, localPhin, localPhip,
                localElectronDensity, localHoleDensity, localIntrinsicDensity,
                Vt, fieldFactor, populationFlux);
        for (std::size_t localNode = 0; localNode < 3; ++localNode) {
            record.electronSourceIntegrals[localNode] =
                sharedSourceIntegrals.electron[localNode];
            record.holeSourceIntegrals[localNode] =
                sharedSourceIntegrals.hole[localNode];
            record.combinedSourceIntegrals[localNode] =
                sharedSourceIntegrals.combined[localNode];
        }
    }
    return record;
}

inline std::vector<ElementEdgeGssLauxAvalancheSourceRecord>
elementEdgeGssLauxAvalancheSourceRecords(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    const std::vector<Real>&           ni,
    Real                               Vt,
    Real                               fieldFactor = 1.0,
    bool                               populationFlux = false)
{
    const auto cellEdges = buildCellEdgeMap(edgeCells, mesh);
    std::vector<ElementEdgeGssLauxAvalancheSourceRecord> records;
    records.reserve(static_cast<std::size_t>(mesh.numCells()));
    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        records.push_back(
            elementEdgeGssLauxAvalancheSourceRecordForCell(
                config, impact, mobilityConfig, mobility,
                cellEdges.at(static_cast<std::size_t>(cellId)),
                mesh, doping, cellMaterials, cellId, psi, phin, phip, n, p,
                ni, Vt, fieldFactor, populationFlux));
    }
    return records;
}

struct SgEdgeCurrentAvalancheSourceRecord {
    Index edgeId = 0;
    Index node0 = 0;
    Index node1 = 0;
    Real edgeLength = 0.0;
    Real edgeCouple = 0.0;
    Real edgeAreaProxy = 0.0;
    Real electricField = 0.0;
    Point2 electricFieldVector = Point2::Zero();
    Point2 electronCurrentVector = Point2::Zero();
    Point2 holeCurrentVector = Point2::Zero();
    Real electronImpactField = 0.0;
    Real holeImpactField = 0.0;
    Real electronAlpha = 0.0;
    Real holeAlpha = 0.0;
    Real electronMobility = 0.0;
    Real holeMobility = 0.0;
    Real electronLowFieldMobility = 0.0;
    Real holeLowFieldMobility = 0.0;
    Real electronMobilityDrivingField = 0.0;
    Real holeMobilityDrivingField = 0.0;
    Real electronRawFluxProxy = 0.0;
    Real holeRawFluxProxy = 0.0;
    Real electronRawSignedFluxProxy = 0.0;
    Real holeRawSignedFluxProxy = 0.0;
    Real electronReconstructedFluxProxy = 0.0;
    Real holeReconstructedFluxProxy = 0.0;
    Real electronFluxProxy = 0.0;
    Real holeFluxProxy = 0.0;
    Real electronFinalOverRawFluxProxy = 0.0;
    Real holeFinalOverRawFluxProxy = 0.0;
    Real electronSourceIntegral = 0.0;
    Real holeSourceIntegral = 0.0;
    Real edgeSourceIntegral = 0.0;
    Real electronNode0SourceIntegral = 0.0;
    Real electronNode1SourceIntegral = 0.0;
    Real holeNode0SourceIntegral = 0.0;
    Real holeNode1SourceIntegral = 0.0;
    Point2 node0ElectricFieldVector = Point2::Zero();
    Point2 node1ElectricFieldVector = Point2::Zero();
    Point2 electronNode0CurrentVector = Point2::Zero();
    Point2 electronNode1CurrentVector = Point2::Zero();
    Point2 holeNode0CurrentVector = Point2::Zero();
    Point2 holeNode1CurrentVector = Point2::Zero();
    Real electronNode0ImpactField = 0.0;
    Real electronNode1ImpactField = 0.0;
    Real holeNode0ImpactField = 0.0;
    Real holeNode1ImpactField = 0.0;
    Real electronNode0Alpha = 0.0;
    Real electronNode1Alpha = 0.0;
    Real holeNode0Alpha = 0.0;
    Real holeNode1Alpha = 0.0;
    Real node0SourceIntegral = 0.0;
    Real node1SourceIntegral = 0.0;
    bool electronSgUsesFermiDirac = false;
    Real electronSgGeneralizedEinsteinFactor = 1.0;
    Real electronSgGeneralizedBernoulliArgument = 0.0;
    bool holeSgUsesFermiDirac = false;
    Real holeSgGeneralizedEinsteinFactor = 1.0;
    Real holeSgGeneralizedBernoulliArgument = 0.0;
    SgElectronVariableNiFluxDecomposition electronSgFluxDecomposition;
    Real electronSgProductionSignedFluxNative = 0.0;
    Real electronSgReconstructionRelativeError = 0.0;
    Real electronSgProductionVsReferenceRelativeError = 0.0;
    Real electronSgStableVsReferenceRelativeError = 0.0;
    bool electronSgDiagnosticsCollected = false;
};

struct SgAvalancheSourceComponentIntegrals {
    std::vector<Real> electron;
    std::vector<Real> hole;
    std::vector<Real> combined;
};

inline std::vector<SgEdgeCurrentAvalancheSourceRecord> sgEdgeCurrentAvalancheSourceRecords(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    const std::vector<Real>&           ni,
    Real                               Vt,
    Real                               fieldFactor = 1.0,
    bool                               collectElectronSgDiagnostics = false,
    const CarrierStatisticsConfig&     carrierStatistics = {},
    const std::vector<Real>&           Nc = {},
    const std::vector<Real>&           Nv = {},
    bool                               populationFlux = false)
{
    std::vector<SgEdgeCurrentAvalancheSourceRecord> records;
    records.reserve(mesh.numEdges());
    const bool qfImpact = usesQuasiFermiAvalancheDrivingForce(config);
    const bool currentAlignedImpact =
        !config.debugRawVanOverstraeten && usesCurrentAlignedAvalancheDrivingForce(config);
    const bool sentaurusEparallelImpact =
        !config.debugRawVanOverstraeten &&
        usesSentaurusEparallelAvalancheDrivingForce(config);
    const bool cellCurrentReconstructedCurrent = usesCellCurrentReconstructedAvalancheCurrent(config);
    const bool cellVectorCurrentReconstructedCurrent = usesCellVectorCurrentReconstructedAvalancheCurrent(config);
    const bool nodalVectorCurrentReconstructedCurrent =
        usesNodalVectorCurrentReconstructedAvalancheCurrent(config);
    const bool dualFaceVectorCurrentMagnitude = config.currentMagnitudeMode == "dual_face_vector_mag";
    const bool usesReconstructedSgCurrent =
        cellCurrentReconstructedCurrent ||
        cellVectorCurrentReconstructedCurrent ||
        nodalVectorCurrentReconstructedCurrent ||
        dualFaceVectorCurrentMagnitude;
    const bool needsFullEdgeFlux =
        usesReconstructedSgCurrent || sentaurusEparallelImpact;
    const bool directionalEdgePartition = usesDirectionalEdgeAvalancheSourcePartition(config);
    const bool qfMobility = mobilityConfig.highFieldDrivingForce == "quasi_fermi_gradient";
    const bool fermiDirac = usesFermiDirac(carrierStatistics);
    if (fermiDirac && (Nc.size() != mesh.numNodes() || Nv.size() != mesh.numNodes())) {
        throw std::invalid_argument(
            "sgEdgeCurrentAvalancheSourceRecords: Fermi-Dirac statistics require "
            "per-node Nc and Nv vectors.");
    }
    const std::vector<bool> contactNodes = contactNodeMask(mesh);
    const CellScalarGradientCache electronQfGradientCache = computeCellScalarGradientCache(
        mesh, [&](Index node) {
            const int idx = static_cast<int>(node);
            return electronQfForAvalancheGradient(
                psi(idx), phin(idx), n(idx), ni[node], Vt, config);
        });
    const CellScalarGradientCache holeQfGradientCache = computeCellScalarGradientCache(
        mesh, [&](Index node) {
            const int idx = static_cast<int>(node);
            return holeQfForAvalancheGradient(
                psi(idx), phip(idx), p(idx), ni[node], Vt, config);
        });
    const CellScalarGradientCache electricGradientCache =
        computeCellScalarGradientCache(mesh, [&](Index node) {
            return psi(static_cast<int>(node));
        });
    const bool nodalVertexStarEparallel = sentaurusEparallelImpact &&
        config.eparallelFieldRecovery == "nodal_vertex_star";
    const NodalScalarGradientCache nodalElectricGradientCache =
        nodalVertexStarEparallel
        ? computeTransportNodalScalarGradientCache(
              mesh, buildNodeCellMap(mesh), cellMaterials, electricGradientCache)
        : NodalScalarGradientCache{};
    const std::vector<std::vector<Index>> cellEdges =
        buildCellEdgeMap(edgeCells, mesh);
    const std::vector<std::vector<Index>> nodeEdges = buildNodeEdgeMap(mesh);

    struct EdgeSgFluxEvaluation {
        Real continuityFlux = 0.0;
        Real generalizedEinsteinFactor = 1.0;
        Real bernoulliArgument = 0.0;
    };
    const auto electronEdgeSgFlux = [&](const Edge& edge, Real mobilityValue) {
        EdgeSgFluxEvaluation evaluation;
        if (!(mobilityValue > 0.0) || !(edge.length > 1.0e-30))
            return evaluation;
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real coefficient = mobilityValue * Vt * fieldFactor / edge.length;
        if (!fermiDirac) {
            evaluation.bernoulliArgument = (psi(j) - psi(i)) / Vt
                + std::log(ni[edge.n0] / ni[edge.n1]);
            evaluation.continuityFlux = populationFlux
                ? sgBoltzmannPopulationContinuityFlux(
                    n(i), n(j), ni[edge.n0], ni[edge.n1],
                    psi(j) - psi(i), Vt, coefficient, true)
                : sgElectronContinuityFluxFromQuasiFermiVariableNi(
                ni[edge.n0], ni[edge.n1], psi(i), psi(j), phin(i), phin(j),
                Vt, coefficient);
            return evaluation;
        }
        if (!(ni[edge.n0] > 0.0) || !(ni[edge.n1] > 0.0) ||
            !(Nc[edge.n0] > 0.0) || !(Nc[edge.n1] > 0.0))
            return evaluation;
        const Real eta0 = (psi(i) - phin(i)) / Vt
            + std::log(ni[edge.n0] / Nc[edge.n0]);
        const Real eta1 = (psi(j) - phin(j)) / Vt
            + std::log(ni[edge.n1] / Nc[edge.n1]);
        const Real driftPotential = psi(j) - psi(i) + Vt * std::log(
            (ni[edge.n1] / Nc[edge.n1]) / (ni[edge.n0] / Nc[edge.n0]));
        evaluation.generalizedEinsteinFactor =
            sgGeneralizedEinsteinFactor(n(i), n(j), eta0, eta1);
        evaluation.bernoulliArgument = driftPotential /
            (Vt * evaluation.generalizedEinsteinFactor);
        evaluation.continuityFlux = sgElectronFermiDiracContinuityFlux(
            n(i), n(j), eta0, eta1, driftPotential, phin(i), phin(j),
            Vt, coefficient);
        return evaluation;
    };
    const auto holeEdgeSgFlux = [&](const Edge& edge, Real mobilityValue) {
        EdgeSgFluxEvaluation evaluation;
        if (!(mobilityValue > 0.0) || !(edge.length > 1.0e-30))
            return evaluation;
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real coefficient = mobilityValue * Vt * fieldFactor / edge.length;
        if (!fermiDirac) {
            evaluation.bernoulliArgument = (psi(j) - psi(i)) / Vt
                + std::log(ni[edge.n0] / ni[edge.n1]);
            evaluation.continuityFlux = populationFlux
                ? sgBoltzmannPopulationContinuityFlux(
                    p(i), p(j), ni[edge.n0], ni[edge.n1],
                    psi(i) - psi(j), Vt, coefficient, true)
                : sgHoleContinuityFluxFromQuasiFermiVariableNi(
                ni[edge.n0], ni[edge.n1], psi(i), psi(j), phip(i), phip(j),
                Vt, coefficient);
            return evaluation;
        }
        if (!(ni[edge.n0] > 0.0) || !(ni[edge.n1] > 0.0) ||
            !(Nv[edge.n0] > 0.0) || !(Nv[edge.n1] > 0.0))
            return evaluation;
        const Real eta0 = (phip(i) - psi(i)) / Vt
            + std::log(ni[edge.n0] / Nv[edge.n0]);
        const Real eta1 = (phip(j) - psi(j)) / Vt
            + std::log(ni[edge.n1] / Nv[edge.n1]);
        const Real driftPotential = psi(j) - psi(i) + Vt * std::log(
            (ni[edge.n0] / Nv[edge.n0]) / (ni[edge.n1] / Nv[edge.n1]));
        evaluation.generalizedEinsteinFactor =
            sgGeneralizedEinsteinFactor(p(i), p(j), eta0, eta1);
        evaluation.bernoulliArgument = driftPotential /
            (Vt * evaluation.generalizedEinsteinFactor);
        evaluation.continuityFlux = sgHoleFermiDiracContinuityFlux(
            p(i), p(j), eta0, eta1, driftPotential, phip(i), phip(j),
            Vt, coefficient);
        return evaluation;
    };

    std::vector<Real> rawElectronFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<Real> rawHoleFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<Real> rawSignedElectronFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<Real> rawSignedHoleFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<Real> reconstructedElectronFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<Real> reconstructedHoleFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<bool> activeElectronEdge(static_cast<std::size_t>(mesh.numEdges()), false);
    std::vector<bool> activeHoleEdge(static_cast<std::size_t>(mesh.numEdges()), false);
    std::vector<Point2> nodalElectronCurrent;
    std::vector<Point2> nodalHoleCurrent;
    if (needsFullEdgeFlux) {
        for (Index e = 0; e < mesh.numEdges(); ++e) {
            const Edge& edge = mesh.getEdge(e);
            const Real h = edge.length;
            if (h <= 1.0e-30 || edge.couple <= 0.0)
                continue;
            const int i = static_cast<int>(edge.n0);
            const int j = static_cast<int>(edge.n1);
            const Real psi_i = psi(i);
            const Real psi_j = psi(j);
            const Real phin_i = phin(i);
            const Real phin_j = phin(j);
            const Real phip_i = phip(i);
            const Real phip_j = phip(j);
            const Real electronQf_i = electronQfForAvalancheGradient(
                psi_i, phin_i, n(i), ni[edge.n0], Vt, config);
            const Real electronQf_j = electronQfForAvalancheGradient(
                psi_j, phin_j, n(j), ni[edge.n1], Vt, config);
            const Real holeQf_i = holeQfForAvalancheGradient(
                psi_i, phip_i, p(i), ni[edge.n0], Vt, config);
            const Real holeQf_j = holeQfForAvalancheGradient(
                psi_j, phip_j, p(j), ni[edge.n1], Vt, config);
            const Real electricField = std::abs((psi_j - psi_i) / h) * fieldFactor;
            const Real electronQfField = std::abs((electronQf_j - electronQf_i) / h) * fieldFactor;
            const Real holeQfField = std::abs((holeQf_j - holeQf_i) / h) * fieldFactor;
            const Real electronMobilityField = (qfMobility ? electronQfField : electricField);
            const Real holeMobilityField = (qfMobility ? holeQfField : electricField);
            const Real mun = edgeMobilityFromCarrierFields(
                edgeCells, mesh, doping, mobility, cellMaterials, e, CarrierType::Electron,
                electronMobilityField, &mobilityConfig, &psi, &n, &p, &phin, &phip);
            if (mun > 0.0) {
                const Real signedFlux = electronEdgeSgFlux(edge, mun).continuityFlux;
                rawSignedElectronFlux[static_cast<std::size_t>(e)] = signedFlux;
                rawElectronFlux[static_cast<std::size_t>(e)] = std::abs(signedFlux);
                activeElectronEdge[static_cast<std::size_t>(e)] = true;
            }
            const Real mup = edgeMobilityFromCarrierFields(
                edgeCells, mesh, doping, mobility, cellMaterials, e, CarrierType::Hole,
                holeMobilityField, &mobilityConfig, &psi, &n, &p, &phin, &phip);
            if (mup > 0.0) {
                const Real signedFlux = holeEdgeSgFlux(edge, mup).continuityFlux;
                rawSignedHoleFlux[static_cast<std::size_t>(e)] = signedFlux;
                rawHoleFlux[static_cast<std::size_t>(e)] = std::abs(signedFlux);
                activeHoleEdge[static_cast<std::size_t>(e)] = true;
            }
        }

        if (nodalVectorCurrentReconstructedCurrent) {
            nodalElectronCurrent.resize(
                static_cast<std::size_t>(mesh.numNodes()), Point2::Zero());
            nodalHoleCurrent.resize(
                static_cast<std::size_t>(mesh.numNodes()), Point2::Zero());
            const auto electronFlux = [&](Index edgeId) {
                return rawSignedElectronFlux[static_cast<std::size_t>(edgeId)];
            };
            const auto holeFlux = [&](Index edgeId) {
                return rawSignedHoleFlux[static_cast<std::size_t>(edgeId)];
            };
            const auto electronActive = [&](Index edgeId) {
                return activeElectronEdge[static_cast<std::size_t>(edgeId)];
            };
            const auto holeActive = [&](Index edgeId) {
                return activeHoleEdge[static_cast<std::size_t>(edgeId)];
            };
            for (Index node = 0; node < mesh.numNodes(); ++node) {
                nodalElectronCurrent[static_cast<std::size_t>(node)] =
                    nodalLeastSquaresCurrentVector(
                        node, nodeEdges, mesh, electronFlux, electronActive);
                nodalHoleCurrent[static_cast<std::size_t>(node)] =
                    nodalLeastSquaresCurrentVector(
                        node, nodeEdges, mesh, holeFlux, holeActive);
            }
        }

        if (usesReconstructedSgCurrent) {
            for (Index e = 0; e < mesh.numEdges(); ++e) {
                reconstructedElectronFlux[static_cast<std::size_t>(e)] = dualFaceVectorCurrentMagnitude
                    ? medianDualFaceVectorReconstructedEdgeFluxMagnitude(
                        e, rawSignedElectronFlux, edgeCells, cellEdges, mesh)
                    : (nodalVectorCurrentReconstructedCurrent
                        ? 0.5 * (
                            nodalElectronCurrent[mesh.getEdge(e).n0].norm() +
                            nodalElectronCurrent[mesh.getEdge(e).n1].norm())
                        : (cellVectorCurrentReconstructedCurrent
                            ? cellVectorReconstructedEdgeFluxMagnitude(
                                e, rawSignedElectronFlux, edgeCells, cellEdges, mesh)
                            : cellSmoothedEdgeFluxMagnitude(
                                e, rawElectronFlux, edgeCells, cellEdges)));
                reconstructedHoleFlux[static_cast<std::size_t>(e)] = dualFaceVectorCurrentMagnitude
                    ? medianDualFaceVectorReconstructedEdgeFluxMagnitude(
                        e, rawSignedHoleFlux, edgeCells, cellEdges, mesh)
                    : (nodalVectorCurrentReconstructedCurrent
                        ? 0.5 * (
                            nodalHoleCurrent[mesh.getEdge(e).n0].norm() +
                            nodalHoleCurrent[mesh.getEdge(e).n1].norm())
                        : (cellVectorCurrentReconstructedCurrent
                            ? cellVectorReconstructedEdgeFluxMagnitude(
                                e, rawSignedHoleFlux, edgeCells, cellEdges, mesh)
                            : cellSmoothedEdgeFluxMagnitude(
                                e, rawHoleFlux, edgeCells, cellEdges)));
            }
        }
    }

    for (Index e = 0; e < mesh.numEdges(); ++e) {
        const Edge& edge = mesh.getEdge(e);
        const Real h = edge.length;
        if (h <= 1.0e-30 || edge.couple <= 0.0)
            continue;

        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real psi_i = psi(i);
        const Real psi_j = psi(j);
        const Real phin_i = phin(i);
        const Real phin_j = phin(j);
        const Real phip_i = phip(i);
        const Real phip_j = phip(j);

        const Real electronQf_i = electronQfForAvalancheGradient(
            psi_i, phin_i, n(i), ni[edge.n0], Vt, config);
        const Real electronQf_j = electronQfForAvalancheGradient(
            psi_j, phin_j, n(j), ni[edge.n1], Vt, config);
        const Real holeQf_i = holeQfForAvalancheGradient(
            psi_i, phip_i, p(i), ni[edge.n0], Vt, config);
        const Real holeQf_j = holeQfForAvalancheGradient(
            psi_j, phip_j, p(j), ni[edge.n1], Vt, config);
        const Real electricField = std::abs((psi_j - psi_i) / h) * fieldFactor;
        const Real electronQfField = std::abs((electronQf_j - electronQf_i) / h) * fieldFactor;
        const Real holeQfField = std::abs((holeQf_j - holeQf_i) / h) * fieldFactor;
        const Real electronCoefficientField = qfImpact
            ? edgeQuasiFermiCoefficientField(
                config, electronQfField, electricField, edgeCells, mesh, e,
                contactNodes, electronQfGradientCache, fieldFactor)
            : electricField;
        const Real holeCoefficientField = qfImpact
            ? edgeQuasiFermiCoefficientField(
                config, holeQfField, electricField, edgeCells, mesh, e,
                contactNodes, holeQfGradientCache, fieldFactor)
            : electricField;
        const Real electronMobilityField = (qfMobility ? electronQfField : electricField);
        const Real holeMobilityField = (qfMobility ? holeQfField : electricField);

        const Real nAvg = 0.5 * (n(i) + n(j));
        const Real pAvg = 0.5 * (p(i) + p(j));
        const Real nMid = cellReconstructedAvalancheMidpointDensity(
            config, n(i), n(j), psi_i, psi_j, Vt);
        const Real pMid = cellReconstructedAvalancheMidpointDensity(
            config, p(i), p(j), psi_j, psi_i, Vt);
        const Real signedElectricField01 = -(psi_j - psi_i) / h * fieldFactor;

        const Real edgeArea = avalancheSourceEdgeArea(
            config, edgeCells, mesh, e, &cellMaterials);
        SgEdgeCurrentAvalancheSourceRecord record;
        record.edgeId = e;
        record.node0 = edge.n0;
        record.node1 = edge.n1;
        record.edgeLength = h;
        record.edgeCouple = edge.couple;
        record.edgeAreaProxy = edgeArea;
        record.electricField = electricField;
        if (sentaurusEparallelImpact) {
            bool validElectricGradient = false;
            const Point2 electricGradient = eparallelElectricGradientForEdge(
                config,
                edgeCells,
                mesh,
                e,
                electricGradientCache,
                nodalElectricGradientCache,
                validElectricGradient);
            if (validElectricGradient) {
                record.electricFieldVector = -fieldFactor * electricGradient;
            } else {
                const Node& node0 = mesh.getNode(edge.n0);
                const Node& node1 = mesh.getNode(edge.n1);
                record.electricFieldVector = signedElectricField01 *
                    Point2{(node1.x - node0.x) / h, (node1.y - node0.y) / h};
            }
            // SG electron flux is a particle flux; conventional Jn points in
            // the opposite direction. Hole particle flux and Jp are aligned.
            if (nodalVectorCurrentReconstructedCurrent) {
                record.electronCurrentVector = -0.5 * (
                    nodalElectronCurrent[edge.n0] +
                    nodalElectronCurrent[edge.n1]);
                record.holeCurrentVector = 0.5 * (
                    nodalHoleCurrent[edge.n0] +
                    nodalHoleCurrent[edge.n1]);
            } else {
                record.electronCurrentVector = -edgeAveragedCellVectorCurrent(
                    e, rawSignedElectronFlux, edgeCells, cellEdges, mesh);
                record.holeCurrentVector = edgeAveragedCellVectorCurrent(
                    e, rawSignedHoleFlux, edgeCells, cellEdges, mesh);
            }
        }
        record.electronMobilityDrivingField = electronMobilityField;
        record.holeMobilityDrivingField = holeMobilityField;

        const Real mun = edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, mobility, cellMaterials, e, CarrierType::Electron,
            electronMobilityField, &mobilityConfig, &psi, &n, &p, &phin, &phip);
        record.electronMobility = mun;
        record.electronLowFieldMobility = edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, mobility, cellMaterials, e,
            CarrierType::Electron, 0.0, &mobilityConfig, &psi, &n, &p);
        const Real mup = edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, mobility, cellMaterials, e, CarrierType::Hole,
            holeMobilityField, &mobilityConfig, &psi, &n, &p, &phin, &phip);
        record.holeMobility = mup;
        record.holeLowFieldMobility = edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, mobility, cellMaterials, e,
            CarrierType::Hole, 0.0, &mobilityConfig, &psi, &n, &p);
        constexpr bool IncludeElectronNiGradientDrift = true;
        const Real electronContinuityCoefficient =
            mun > 0.0 ? mun * Vt * fieldFactor / h : 0.0;
        const EdgeSgFluxEvaluation electronSg = electronEdgeSgFlux(edge, mun);
        const EdgeSgFluxEvaluation holeSg = holeEdgeSgFlux(edge, mup);
        const Real electronContinuityFlux01 = electronSg.continuityFlux;
        const Real holeContinuityFlux01 = holeSg.continuityFlux;
        record.electronSgUsesFermiDirac = fermiDirac;
        record.electronSgGeneralizedEinsteinFactor =
            electronSg.generalizedEinsteinFactor;
        record.electronSgGeneralizedBernoulliArgument =
            electronSg.bernoulliArgument;
        record.holeSgUsesFermiDirac = fermiDirac;
        record.holeSgGeneralizedEinsteinFactor =
            holeSg.generalizedEinsteinFactor;
        record.holeSgGeneralizedBernoulliArgument = holeSg.bernoulliArgument;
        // SG continuity fluxes use the particle-flux convention, so the
        // physical charge-current magnitude is |F_p - F_n|.
        const Real conservedTotalFluxMagnitude =
            conservedTotalCurrentFluxMagnitude(
                electronContinuityFlux01, holeContinuityFlux01);
        if (collectElectronSgDiagnostics && !fermiDirac && !populationFlux) {
            record.electronSgDiagnosticsCollected = true;
            record.electronSgFluxDecomposition =
                sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
                    ni[edge.n0],
                    ni[edge.n1],
                    psi_i,
                    psi_j,
                    phin_i,
                    phin_j,
                    Vt,
                    electronContinuityCoefficient,
                    IncludeElectronNiGradientDrift);
            record.electronSgProductionSignedFluxNative = electronContinuityFlux01;
            const Real electronSgReconstructionScale = std::max({
                std::abs(record.electronSgProductionSignedFluxNative),
                std::abs(record.electronSgFluxDecomposition.reconstructedFlux),
                std::abs(record.electronSgFluxDecomposition.coef)
                    * (std::abs(record.electronSgFluxDecomposition.leftTerm)
                       + std::abs(record.electronSgFluxDecomposition.rightTerm)),
                Real{1.0e-300}});
            record.electronSgReconstructionRelativeError =
                std::abs(record.electronSgProductionSignedFluxNative
                         - record.electronSgFluxDecomposition.reconstructedFlux)
                / electronSgReconstructionScale;

            const Real referenceScale = std::max({
                std::abs(record.electronSgProductionSignedFluxNative),
                record.electronSgFluxDecomposition.highPrecisionReferenceTermScale,
                Real{1.0e-300}});
            const vela::ArithmeticReal referenceScaleLong =
                static_cast<vela::ArithmeticReal>(referenceScale);
            const vela::ArithmeticReal referenceFluxLong = static_cast<vela::ArithmeticReal>(
                record.electronSgFluxDecomposition.highPrecisionReferenceFlux);
            record.electronSgProductionVsReferenceRelativeError =
                static_cast<Real>(std::abs(
                    static_cast<vela::ArithmeticReal>(
                        record.electronSgProductionSignedFluxNative)
                    - referenceFluxLong) / referenceScaleLong);
            record.electronSgStableVsReferenceRelativeError =
                static_cast<Real>(std::abs(
                    static_cast<vela::ArithmeticReal>(
                        record.electronSgFluxDecomposition.stableFactorizedFlux)
                    - referenceFluxLong) / referenceScaleLong);
        } else if (collectElectronSgDiagnostics) {
            // The legacy left/right decomposition is specific to the
            // Boltzmann variable-ni formula.  Fermi-Dirac diagnostics expose
            // the generalized Einstein factor and Bernoulli argument.  Keep
            // the endpoint and algebraic fields populated so edge-audit CSVs
            // remain useful across both statistics modes.
            record.electronSgDiagnosticsCollected = true;
            record.electronSgProductionSignedFluxNative =
                electronContinuityFlux01;
            auto& decomposition = record.electronSgFluxDecomposition;
            decomposition.ni0 = ni[edge.n0];
            decomposition.ni1 = ni[edge.n1];
            decomposition.n0 = n(i);
            decomposition.n1 = n(j);
            decomposition.psi0 = psi_i;
            decomposition.psi1 = psi_j;
            decomposition.phin0 = phin_i;
            decomposition.phin1 = phin_j;
            decomposition.eta = electronSg.bernoulliArgument;
            const SGEdgeWeights generalizedWeights =
                sgEdgeWeights(electronSg.bernoulliArgument, 1.0);
            decomposition.bernoulliMinusEta = generalizedWeights.b_minus;
            decomposition.bernoulliEta = generalizedWeights.b_plus;
            decomposition.coef = electronContinuityCoefficient
                * electronSg.generalizedEinsteinFactor;
            decomposition.leftTerm = generalizedWeights.b_minus * n(i);
            decomposition.rightTerm = generalizedWeights.b_plus * n(j);
            decomposition.signedDifference =
                decomposition.leftTerm - decomposition.rightTerm;
            decomposition.reconstructedFlux =
                decomposition.coef * decomposition.signedDifference;
            decomposition.stableFactorizedFlux = electronContinuityFlux01;
            decomposition.highPrecisionReferenceFlux = electronContinuityFlux01;
            decomposition.includeNiGradientDrift = true;
            decomposition.flatQuasiFermiShortCircuit = phin_i == phin_j;
        }

        if (mun > 0.0) {
            record.electronImpactField = sentaurusEparallelImpact
                ? sentaurusEparallelAvalancheDrivingField(
                    record.electricFieldVector, record.electronCurrentVector)
                : (currentAlignedImpact
                    ? parallelCurrentAvalancheDrivingField(
                        signedElectricField01, electronContinuityFlux01)
                    : electronAvalancheDrivingField(
                        config, electronCoefficientField, electricField, nAvg));
            record.electronRawSignedFluxProxy = electronContinuityFlux01;
            record.electronRawFluxProxy = std::abs(electronContinuityFlux01);
            record.electronReconstructedFluxProxy = usesReconstructedSgCurrent
                ? reconstructedElectronFlux[static_cast<std::size_t>(e)]
                : record.electronRawFluxProxy;
            record.electronFluxProxy = selectAvalancheCurrentFluxProxy(
                config,
                record.electronRawFluxProxy,
                record.electronReconstructedFluxProxy,
                mun,
                nMid,
                record.electronImpactField,
                electricField,
                conservedTotalFluxMagnitude);
            record.electronFinalOverRawFluxProxy = record.electronRawFluxProxy > 0.0
                ? record.electronFluxProxy / record.electronRawFluxProxy
                : 0.0;
            record.electronAlpha = impact.electronCoefficient(record.electronImpactField);
            record.electronSourceIntegral =
                record.electronAlpha * record.electronFluxProxy * edgeArea;
            record.edgeSourceIntegral += record.electronSourceIntegral;
        }

        if (mup > 0.0) {
            record.holeImpactField = sentaurusEparallelImpact
                ? sentaurusEparallelAvalancheDrivingField(
                    record.electricFieldVector, record.holeCurrentVector)
                : (currentAlignedImpact
                    ? parallelCurrentAvalancheDrivingField(
                        signedElectricField01, holeContinuityFlux01)
                    : holeAvalancheDrivingField(
                        config, holeCoefficientField, electricField, pAvg));
            record.holeRawSignedFluxProxy = holeContinuityFlux01;
            record.holeRawFluxProxy = std::abs(holeContinuityFlux01);
            record.holeReconstructedFluxProxy = usesReconstructedSgCurrent
                ? reconstructedHoleFlux[static_cast<std::size_t>(e)]
                : record.holeRawFluxProxy;
            record.holeFluxProxy = selectAvalancheCurrentFluxProxy(
                config,
                record.holeRawFluxProxy,
                record.holeReconstructedFluxProxy,
                mup,
                pMid,
                record.holeImpactField,
                electricField,
                conservedTotalFluxMagnitude);
            record.holeFinalOverRawFluxProxy = record.holeRawFluxProxy > 0.0
                ? record.holeFluxProxy / record.holeRawFluxProxy
                : 0.0;
            record.holeAlpha = impact.holeCoefficient(record.holeImpactField);
            record.holeSourceIntegral =
                record.holeAlpha * record.holeFluxProxy * edgeArea;
            record.edgeSourceIntegral += record.holeSourceIntegral;
        }

        EdgeAvalancheDirectionalWeights weights;
        if (directionalEdgePartition) {
            weights = edgeAvalancheDirectionalWeights(
                edgeCells,
                mesh,
                e,
                electronQfGradientCache,
                holeQfGradientCache);
        }
        record.electronNode0SourceIntegral =
            weights.electronNode0 * record.electronSourceIntegral;
        record.electronNode1SourceIntegral =
            weights.electronNode1 * record.electronSourceIntegral;
        record.holeNode0SourceIntegral =
            weights.holeNode0 * record.holeSourceIntegral;
        record.holeNode1SourceIntegral =
            weights.holeNode1 * record.holeSourceIntegral;
        record.node0SourceIntegral =
            record.electronNode0SourceIntegral + record.holeNode0SourceIntegral;
        record.node1SourceIntegral =
            record.electronNode1SourceIntegral + record.holeNode1SourceIntegral;
        records.push_back(record);
    }
    if (config.sourceMappingMode == "nodal_eparallel_p1") {
        std::vector<Point2> electricGradient(mesh.numNodes(), Point2::Zero());
        for (Index node = 0; node < mesh.numNodes(); ++node) {
            if (node < nodalElectricGradientCache.valid.size() &&
                nodalElectricGradientCache.valid[node]) {
                electricGradient[node] =
                    fieldFactor * nodalElectricGradientCache.gradients[node];
            }
        }
        std::vector<Real> nodeMeasure(mesh.numNodes(), 0.0);
        for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
            if (cellId >= cellMaterials.size() ||
                !isTransportMaterial(cellMaterials[cellId])) {
                continue;
            }
            const Cell& cell = mesh.getCell(cellId);
            if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
                continue;
            const Real share = triangleArea(mesh, cell) / 3.0;
            for (const Index node : cell.node_ids)
                nodeMeasure[node] += share;
        }

        std::vector<Real> electronNodeSource(mesh.numNodes(), 0.0);
        std::vector<Real> holeNodeSource(mesh.numNodes(), 0.0);
        std::vector<Real> electronNodeDrive(mesh.numNodes(), 0.0);
        std::vector<Real> holeNodeDrive(mesh.numNodes(), 0.0);
        std::vector<Real> electronNodeAlpha(mesh.numNodes(), 0.0);
        std::vector<Real> holeNodeAlpha(mesh.numNodes(), 0.0);
        for (Index node = 0; node < mesh.numNodes(); ++node) {
            const Point2 electricField = -electricGradient[node];
            const Point2 electronCurrent = -nodalElectronCurrent[node];
            const Point2 holeCurrent = nodalHoleCurrent[node];
            electronNodeDrive[node] = sentaurusEparallelAvalancheDrivingField(
                electricField, electronCurrent);
            holeNodeDrive[node] = sentaurusEparallelAvalancheDrivingField(
                electricField, holeCurrent);
            electronNodeAlpha[node] =
                impact.electronCoefficient(electronNodeDrive[node]);
            holeNodeAlpha[node] =
                impact.holeCoefficient(holeNodeDrive[node]);
            electronNodeSource[node] = electronNodeAlpha[node] *
                electronCurrent.norm() * nodeMeasure[node];
            holeNodeSource[node] = holeNodeAlpha[node] *
                holeCurrent.norm() * nodeMeasure[node];
        }

        std::vector<Real> nodeEdgeMeasure(mesh.numNodes(), 0.0);
        for (const auto& record : records) {
            const Real halfMeasure = 0.5 * record.edgeAreaProxy;
            nodeEdgeMeasure[record.node0] += halfMeasure;
            nodeEdgeMeasure[record.node1] += halfMeasure;
        }
        for (auto& record : records) {
            const Real halfMeasure = 0.5 * record.edgeAreaProxy;
            const Real weight0 = nodeEdgeMeasure[record.node0] > 0.0
                ? halfMeasure / nodeEdgeMeasure[record.node0] : 0.0;
            const Real weight1 = nodeEdgeMeasure[record.node1] > 0.0
                ? halfMeasure / nodeEdgeMeasure[record.node1] : 0.0;
            record.electronNode0SourceIntegral =
                weight0 * electronNodeSource[record.node0];
            record.electronNode1SourceIntegral =
                weight1 * electronNodeSource[record.node1];
            record.holeNode0SourceIntegral = weight0 * holeNodeSource[record.node0];
            record.holeNode1SourceIntegral = weight1 * holeNodeSource[record.node1];
            record.node0ElectricFieldVector = -electricGradient[record.node0];
            record.node1ElectricFieldVector = -electricGradient[record.node1];
            record.electronNode0CurrentVector = -nodalElectronCurrent[record.node0];
            record.electronNode1CurrentVector = -nodalElectronCurrent[record.node1];
            record.holeNode0CurrentVector = nodalHoleCurrent[record.node0];
            record.holeNode1CurrentVector = nodalHoleCurrent[record.node1];
            record.electronNode0ImpactField = electronNodeDrive[record.node0];
            record.electronNode1ImpactField = electronNodeDrive[record.node1];
            record.holeNode0ImpactField = holeNodeDrive[record.node0];
            record.holeNode1ImpactField = holeNodeDrive[record.node1];
            record.electronNode0Alpha = electronNodeAlpha[record.node0];
            record.electronNode1Alpha = electronNodeAlpha[record.node1];
            record.holeNode0Alpha = holeNodeAlpha[record.node0];
            record.holeNode1Alpha = holeNodeAlpha[record.node1];
            record.electronSourceIntegral =
                record.electronNode0SourceIntegral + record.electronNode1SourceIntegral;
            record.holeSourceIntegral =
                record.holeNode0SourceIntegral + record.holeNode1SourceIntegral;
            record.node0SourceIntegral =
                record.electronNode0SourceIntegral + record.holeNode0SourceIntegral;
            record.node1SourceIntegral =
                record.electronNode1SourceIntegral + record.holeNode1SourceIntegral;
            record.edgeSourceIntegral =
                record.electronSourceIntegral + record.holeSourceIntegral;
        }
    }
    return records;
}

inline void addCellMappedEdgeSourceToNodes(
    std::vector<Real>&                       target,
    const std::vector<std::vector<Index>>&   edgeCells,
    const DeviceMesh&                        mesh,
    const SgEdgeCurrentAvalancheSourceRecord& record,
    Real                                     sourceIntegral)
{
    if (record.edgeId >= edgeCells.size() || sourceIntegral == 0.0)
        return;
    const auto& cells = edgeCells[record.edgeId];
    Real areaSum = 0.0;
    for (Index cellId : cells) {
        if (cellId < mesh.numCells())
            areaSum += triangleArea(mesh, mesh.getCell(cellId));
    }
    if (areaSum <= 0.0) {
        if (record.node0 < target.size()) target[record.node0] += 0.5 * sourceIntegral;
        if (record.node1 < target.size()) target[record.node1] += 0.5 * sourceIntegral;
        return;
    }
    for (Index cellId : cells) {
        if (cellId >= mesh.numCells())
            continue;
        const Cell& cell = mesh.getCell(cellId);
        if (cell.node_ids.empty())
            continue;
        const Real cellShare = sourceIntegral * triangleArea(mesh, cell) / areaSum;
        const Real nodeShare = cellShare / static_cast<Real>(cell.node_ids.size());
        for (Index nodeId : cell.node_ids) {
            if (nodeId < target.size())
                target[nodeId] += nodeShare;
        }
    }
}

inline void addMappedEdgeSourceToNodes(
    const ImpactIonizationModelConfig&       config,
    std::vector<Real>&                       target,
    const std::vector<std::vector<Index>>&   edgeCells,
    const DeviceMesh&                        mesh,
    const SgEdgeCurrentAvalancheSourceRecord& record,
    Real                                     node0DirectionalSource,
    Real                                     node1DirectionalSource,
    Real                                     sourceIntegral)
{
    if (config.sourceMappingMode == "cell_F_cell_alpha_cell_G_to_node") {
        addCellMappedEdgeSourceToNodes(target, edgeCells, mesh, record, sourceIntegral);
        return;
    }
    if (config.sourceMappingMode == "edge_F_edge_alpha_edge_G_to_node") {
        if (record.node0 < target.size()) target[record.node0] += 0.5 * sourceIntegral;
        if (record.node1 < target.size()) target[record.node1] += 0.5 * sourceIntegral;
        return;
    }
    if (record.node0 < target.size()) target[record.node0] += node0DirectionalSource;
    if (record.node1 < target.size()) target[record.node1] += node1DirectionalSource;
}
inline SgAvalancheSourceComponentIntegrals sgEdgeCurrentAvalancheSourceComponentIntegrals(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    const std::vector<Real>&           ni,
    Real                               Vt,
    Real                               fieldFactor = 1.0,
    const CarrierStatisticsConfig&     carrierStatistics = {},
    const std::vector<Real>&           Nc = {},
    const std::vector<Real>&           Nv = {},
    bool                               populationFlux = false)
{
    SgAvalancheSourceComponentIntegrals source;
    source.electron.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    source.hole.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    source.combined.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    const auto records = sgEdgeCurrentAvalancheSourceRecords(
        config,
        impact,
        mobilityConfig,
        mobility,
        edgeCells,
        mesh,
        doping,
        cellMaterials,
        psi,
        phin,
        phip,
        n,
        p,
        ni,
        Vt,
        fieldFactor,
        false,
        carrierStatistics,
        Nc,
        Nv,
        populationFlux);
    for (const auto& record : records) {
        addMappedEdgeSourceToNodes(
            config, source.electron, edgeCells, mesh, record,
            record.electronNode0SourceIntegral,
            record.electronNode1SourceIntegral,
            record.electronSourceIntegral);
        addMappedEdgeSourceToNodes(
            config, source.hole, edgeCells, mesh, record,
            record.holeNode0SourceIntegral,
            record.holeNode1SourceIntegral,
            record.holeSourceIntegral);
        addMappedEdgeSourceToNodes(
            config, source.combined, edgeCells, mesh, record,
            record.node0SourceIntegral,
            record.node1SourceIntegral,
            record.edgeSourceIntegral);
    }
    return source;
}

inline SgAvalancheSourceComponentIntegrals
currentDensityAvalancheSourceComponentIntegrals(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    const std::vector<Real>&           ni,
    Real                               Vt,
    Real                               fieldFactor = 1.0,
    const CarrierStatisticsConfig&     carrierStatistics = {},
    const std::vector<Real>&           Nc = {},
    const std::vector<Real>&           Nv = {},
    bool                               populationFlux = false)
{
    if (usesIalElementAvalancheSource(config) || usesPhuMobElementAvalancheSource(config)) {
        SgAvalancheSourceComponentIntegrals source;
        source.electron.assign(mesh.numNodes(),0.);
        source.hole.assign(mesh.numNodes(),0.);
        source.combined.assign(mesh.numNodes(),0.);
        for (const auto& cell:mesh.cells()) {
            if (mesh.getRegion(cell.region_id).material!="Si") continue;
            std::array<Real,3> lp,lfn,lfp,ln,lh;
            for (std::size_t i=0;i<3;++i) {
                const auto id=cell.node_ids.at(i);
                lp[i]=psi[id];lfn[i]=phin[id];lfp[i]=phip[id];ln[i]=n[id];lh[i]=p[id];
            }
            const auto local=usesPhuMobElementAvalancheSource(config)
                ? phumobElementAvalancheSourceIntegralsLocal(config,mobilityConfig,mesh,doping,cellMaterials,cell.id,lp,lfn,lfp,ln,lh)
                : ialElementAvalancheSourceIntegralsLocal(config,mobilityConfig,mesh,doping,cell.id,lp,lfn,lfp,ln,lh);
            for (std::size_t i=0;i<3;++i) {
                const auto id=cell.node_ids[i];source.electron[id]+=local.electron[i];
                source.hole[id]+=local.hole[i];source.combined[id]+=local.combined[i];
            }
        }
        return source;
    }
    if (usesElementEdgeGssLauxAvalancheSource(config)) {
        SgAvalancheSourceComponentIntegrals source;
        source.electron.assign(
            static_cast<std::size_t>(mesh.numNodes()), 0.0);
        source.hole.assign(
            static_cast<std::size_t>(mesh.numNodes()), 0.0);
        source.combined.assign(
            static_cast<std::size_t>(mesh.numNodes()), 0.0);
        const auto records = elementEdgeGssLauxAvalancheSourceRecords(
            config, impact, mobilityConfig, mobility, edgeCells, mesh, doping,
            cellMaterials, psi, phin, phip, n, p, ni, Vt, fieldFactor, populationFlux);
        for (const auto& record : records) {
            const Cell& cell = mesh.getCell(record.cellId);
            for (std::size_t localNode = 0; localNode < 3; ++localNode) {
                const Index node = cell.node_ids[localNode];
                source.electron[node] +=
                    record.electronSourceIntegrals[localNode];
                source.hole[node] +=
                    record.holeSourceIntegrals[localNode];
                source.combined[node] +=
                    record.combinedSourceIntegrals[localNode];
            }
        }
        return source;
    }

    if (!usesTriangleGssAvalancheSource(config)) {
        return sgEdgeCurrentAvalancheSourceComponentIntegrals(
            config, impact, mobilityConfig, mobility, edgeCells, mesh, doping,
            cellMaterials, psi, phin, phip, n, p, ni, Vt, fieldFactor,
            carrierStatistics, Nc, Nv, populationFlux);
    }

    SgAvalancheSourceComponentIntegrals source;
    source.electron.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    source.hole.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    source.combined.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    const auto records = triangleGssAvalancheSourceRecords(
        config, impact, mobilityConfig, mobility, edgeCells, mesh, doping,
        cellMaterials, psi, phin, phip, n, p, ni, Vt, fieldFactor);
    for (const auto& record : records) {
        const Real electronNodeSource = 0.5 * record.electronSourceIntegral;
        const Real holeNodeSource = 0.5 * record.holeSourceIntegral;
        source.electron[record.node0] += electronNodeSource;
        source.electron[record.node1] += electronNodeSource;
        source.hole[record.node0] += holeNodeSource;
        source.hole[record.node1] += holeNodeSource;
        source.combined[record.node0] += record.node0SourceIntegral;
        source.combined[record.node1] += record.node1SourceIntegral;
    }
    return source;
}

inline std::vector<Real> currentDensityAvalancheSourceIntegrals(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    const std::vector<Real>&           ni,
    Real                               Vt,
    Real                               fieldFactor = 1.0,
    const CarrierStatisticsConfig&     carrierStatistics = {},
    const std::vector<Real>&           Nc = {},
    const std::vector<Real>&           Nv = {},
    bool                               populationFlux = false)
{
    return currentDensityAvalancheSourceComponentIntegrals(
        config, impact, mobilityConfig, mobility, edgeCells, mesh, doping,
        cellMaterials, psi, phin, phip, n, p, ni, Vt, fieldFactor,
        carrierStatistics, Nc, Nv, populationFlux).combined;
}

inline std::vector<Real> sgEdgeCurrentAvalancheSourceIntegrals(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    const std::vector<Real>&           ni,
    Real                               Vt,
    Real                               fieldFactor = 1.0,
    const CarrierStatisticsConfig&     carrierStatistics = {},
    const std::vector<Real>&           Nc = {},
    const std::vector<Real>&           Nv = {})
{
    std::vector<Real> source(mesh.numNodes(), 0.0);
    const auto records = sgEdgeCurrentAvalancheSourceRecords(
        config,
        impact,
        mobilityConfig,
        mobility,
        edgeCells,
        mesh,
        doping,
        cellMaterials,
        psi,
        phin,
        phip,
        n,
        p,
        ni,
        Vt,
        fieldFactor,
        false,
        carrierStatistics,
        Nc,
        Nv);
    for (const auto& record : records) {
        addMappedEdgeSourceToNodes(
            config, source, edgeCells, mesh, record,
            record.node0SourceIntegral,
            record.node1SourceIntegral,
            record.edgeSourceIntegral);
    }
    return source;
}

inline Real impactIonizationGenerationRate(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<std::vector<Index>>& nodeCells,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    Index                              nodeId,
    Real                               electricField,
    Real                               electronDrivingField,
    Real                               holeDrivingField,
    Real                               n,
    Real                               p)
{
    if (config.generation != "current_density")
        return impact.generationRate(electricField, n, p);

    const Real electronImpactField = electronAvalancheDrivingField(
        config, electronDrivingField, electricField, n);
    const Real holeImpactField = holeAvalancheDrivingField(
        config, holeDrivingField, electricField, p);
    const Real alphaN = impact.electronCoefficient(electronImpactField);
    const Real alphaP = impact.holeCoefficient(holeImpactField);
    const Real mun = nodeMobility(
        nodeCells, mesh, doping, mobility, cellMaterials, nodeId, CarrierType::Electron,
        electronImpactField, &mobilityConfig, n, p);
    const Real mup = nodeMobility(
        nodeCells, mesh, doping, mobility, cellMaterials, nodeId, CarrierType::Hole,
        holeImpactField, &mobilityConfig, n, p);
    return alphaN * mun * std::max(n, 0.0) * std::abs(electronImpactField) +
           alphaP * mup * std::max(p, 0.0) * std::abs(holeImpactField);
}

/// Return average dielectric constant [F/m] for edge @p edgeId.
inline Real edgeEpsilon(const std::vector<std::vector<Index>>& edgeCells,
                        const DeviceMesh&                       mesh,
                        const MaterialDatabase&                 matdb,
                        Index                                   edgeId)
{
    return edgeAvgMaterialProp(edgeCells[edgeId], mesh, matdb,
                               &Material::eps_r, 1.0) * constants::eps0;
}

/// Physical Poisson edge coefficient [F/m in 2-D], shared by all assemblers.
/// Cell-material mode sums epsilon_cell * (d/l)_cell before any row scaling.
inline Real poissonEdgeCoefficient(const DeviceMesh& mesh,
                                   const MaterialDatabase& matdb,
                                   const std::vector<std::vector<Index>>& edgeCells,
                                   Index edgeId,
                                   bool legacyRegionResolved = false)
{
    const auto& edge = mesh.getEdge(edgeId);
    const bool cellMaterial = mesh.poissonPermittivityPolicy() ==
        BoxGeometryBuilder::PoissonPermittivityPolicy::CellMaterial;
    if (cellMaterial && legacyRegionResolved)
        throw std::invalid_argument("cell_material conflicts with legacy poisson_edge_coupling flag.");
    if (edge.length <= 1.0e-30) return 0.0;
    if (!cellMaterial)
        return legacyRegionResolved
            ? regionResolvedPermittivityCoupling(mesh, matdb, edgeCells, edgeId) / edge.length
            : edgeEpsilon(edgeCells, mesh, matdb, edgeId) * edge.couple / edge.length;

    Real result = 0.0;
    for (Index cellId : edgeCells.at(edgeId)) {
        const auto& cell = mesh.getCell(cellId);
        const Real epsilon = constants::eps0 *
            matdb.getMaterial(mesh.getRegion(cell.region_id).material).eps_r;
        if (!(epsilon > 0.0) || !std::isfinite(epsilon))
            throw std::invalid_argument("Cell-material permittivity must be positive and finite.");
        bool found = false;
        for (std::size_t k = 0; k < 3; ++k) {
            const Index a = cell.node_ids[k], b = cell.node_ids[(k + 1) % 3];
            if ((a == edge.n0 && b == edge.n1) || (a == edge.n1 && b == edge.n0)) {
                result += epsilon * mesh.poissonCellEdgeCoefficients(cellId)[k];
                found = true;
                break;
            }
        }
        if (!found) throw std::logic_error("Poisson edge/cell adjacency mismatch.");
    }
    if (!std::isfinite(result)) throw std::invalid_argument("Nonfinite Poisson edge coefficient.");
    return result;
}

// ---------------------------------------------------------------------------
// Per-node ni vector
// ---------------------------------------------------------------------------

/// Build per-node intrinsic concentration vector from the material database.
/// At semiconductor/insulator interfaces, prefer the transport-capable material
/// so an ordering where oxide cells precede silicon cells cannot assign ni=0 to
/// an Ohmic contact or semiconductor interface node.  Preserve first-found
/// semantics between materials of the same transport class.
inline std::vector<Real> buildNodeNi(const DeviceMesh&       mesh,
                                     const MaterialDatabase& matdb,
                                     Real                    temperature_K = constants::T0)
{
    const Index N = mesh.numNodes();
    std::vector<Real> ni_v(N, 0.0);
    std::vector<bool> found(N, false);
    std::vector<bool> transportFound(N, false);
    for (Index c = 0; c < mesh.numCells(); ++c) {
        const auto& cell   = mesh.getCell(c);
        const auto& region = mesh.getRegion(cell.region_id);
        const Material material = matdb.getMaterial(region.material, temperature_K);
        const Real ni_mat = material.ni;
        const bool isTransportMaterial =
            material.ni > 0.0 || material.mun > 0.0 || material.mup > 0.0;
        for (Index nid : cell.node_ids) {
            if (!found[nid] || (!transportFound[nid] && isTransportMaterial)) {
                ni_v[nid]  = ni_mat;
                found[nid] = true;
                transportFound[nid] = isTransportMaterial;
            }
        }
    }
    return ni_v;
}

/// Material reference for disconnected, isothermal semiconductor components.
/// A shared semiconductor node cannot have two different intrinsic references;
/// this implementation does not approximate a heterojunction interface law.
inline std::vector<Real> buildNodeIntrinsicReference(
    const DeviceMesh& mesh, const MaterialDatabase& matdb, Real temperature_K)
{
    std::vector<Real> result(mesh.numNodes(),0.);
    std::vector<bool> found(mesh.numNodes(),false);
    for (const auto& cell:mesh.cells()) {
        const auto material=matdb.getMaterial(mesh.getRegion(cell.region_id).material,temperature_K);
        if (!isTransportMaterial(material)) continue;
        const Real offset=material.intrinsic_reference_potential_V;
        if (!std::isfinite(offset)) throw std::invalid_argument("Nonfinite intrinsic reference");
        if (offset!=0. && std::abs(temperature_K-300.)>1e-8)
            throw std::invalid_argument("Intrinsic reference currently requires isothermal 300 K");
        for (Index node:cell.node_ids) {
            if (found[node] && result[node]!=offset)
                throw std::invalid_argument("Mixed semiconductor intrinsic references are unsupported");
            found[node]=true;result[node]=offset;
        }
    }
    return result;
}

/// Carrier-specific Boltzmann prefactors. Their product remains ni^2, so the
/// physical intrinsic density used by recombination is never changed.
inline std::vector<Real> carrierReferencePrefactor(
    const std::vector<Real>& ni,const std::vector<Real>& offsets,Real vt,bool electrons)
{
    std::vector<Real> result=ni;
    for (std::size_t i=0;i<ni.size();++i) {
        if (offsets.at(i)==0. || ni[i]==0.) continue;
        result[i]*=std::exp((electrons?-1.:1.)*offsets[i]/vt);
        if (!(result[i]>0.) || !std::isfinite(result[i]))
            throw std::invalid_argument("Intrinsic reference overflows carrier prefactor");
    }
    return result;
}

/// Build per-node effective conduction/valence density of states.  Shared
/// semiconductor/insulator nodes use the transport-capable material, matching
/// buildNodeNi ownership semantics.
inline std::vector<Real> buildNodeDensityOfStates(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    Real temperature_K,
    bool electrons)
{
    const Index N = mesh.numNodes();
    std::vector<Real> values(N, 0.0);
    std::vector<bool> found(N, false);
    std::vector<bool> transportFound(N, false);
    for (Index c = 0; c < mesh.numCells(); ++c) {
        const auto& cell = mesh.getCell(c);
        const auto& region = mesh.getRegion(cell.region_id);
        const Material material = matdb.getMaterial(region.material, temperature_K);
        const bool transport = material.ni > 0.0 || material.mun > 0.0 || material.mup > 0.0;
        const auto& property = electrons ? material.Nc_m3 : material.Nv_m3;
        const Real value = property.value_or(0.0);
        for (Index node : cell.node_ids) {
            if (!found[node] || (!transportFound[node] && transport)) {
                values[node] = value;
                found[node] = true;
                transportFound[node] = transport;
            }
        }
    }
    return values;
}

/// Validate that the doping model has one entry per mesh node.
inline void validateDopingMeshSize(const DeviceMesh& mesh,
                                   const DopingModel& doping,
                                   const std::string& context)
{
    if (doping.numNodes() != mesh.numNodes())
        throw std::invalid_argument(
            context + ": doping model size does not match mesh node count.");
}

inline std::vector<SgBandOffset> buildSeparateSgBandOffsets(
    const DeviceMesh& mesh, const DopingModel& doping, const std::vector<Material>& materials,
    const BandgapNarrowingConfig& config, Real thermalVoltage)
{
    if (!config.sentaurusSgAffinity_eV)
        return {};
    const Real affinity = *config.sentaurusSgAffinity_eV;
    if (!std::isfinite(affinity) || affinity <= 0.0 || config.model != "old_slotboom" ||
        config.fermiStatisticsCorrection || !(thermalVoltage > 0.0))
        throw std::invalid_argument("Separate SG bands require finite affinity and classical OldSlotboom.");
    for (const auto& cell : mesh.cells())
        if (isTransportMaterial(materials.at(cell.id)) &&
            mesh.getRegion(cell.region_id).material != "Si")
            throw std::invalid_argument("Separate SG bands require a silicon transport region.");
    const auto narrowing = makeBandgapNarrowingModel(config);
    const Real base = affinity / thermalVoltage;
    std::vector<SgBandOffset> result(mesh.numNodes());
    for (Index node = 0; node < mesh.numNodes(); ++node) {
        const Real delta = narrowing->deltaEg(doping.totalImpurity(node), 0.0, 0.0);
        result[node] = {base + (0.5 * delta) / thermalVoltage, delta / thermalVoltage};
    }
    return result;
}

/// Build per-node effective intrinsic concentration including bandgap narrowing.
inline std::vector<Real> buildEffectiveNodeNi(const DeviceMesh&       mesh,
                                              const MaterialDatabase& matdb,
                                              const DopingModel&      doping,
                                              const BandgapNarrowingConfig& config,
                                              Real                    thermalVoltage,
                                              CarrierStatisticsModel statistics = CarrierStatisticsModel::FermiDirac)
{
    const Real temperature_K = thermalVoltage * constants::q / constants::kb;
    std::vector<Real> ni_v = buildNodeNi(mesh, matdb, temperature_K);
    const auto bgn = makeBandgapNarrowingModel(config);
    std::vector<Real> Nc300;
    std::vector<Real> Nv300;
    if (config.fermiStatisticsCorrection) {
        Nc300 = buildNodeDensityOfStates(mesh, matdb, constants::T0, true);
        Nv300 = buildNodeDensityOfStates(mesh, matdb, constants::T0, false);
    }
    const Real thermalVoltage300 = constants::kb * constants::T0 / constants::q;
    for (Index i = 0; i < mesh.numNodes(); ++i) {
        Real delta = bgn->deltaEg(doping.totalImpurity(i), 0.0, 0.0);
        if (config.fermiStatisticsCorrection && ni_v[i] > 0.0) {
            delta += fermiStatisticsBandgapCorrection(
                doping.donors(i), doping.acceptors(i), Nc300[i], Nv300[i],
                thermalVoltage300, statistics);
        }
        ni_v[i] = effectiveIntrinsicDensity(ni_v[i], thermalVoltage, delta);
    }
    return ni_v;
}

/// Validate inputs before building effective intrinsic concentrations.
inline std::vector<Real> buildValidatedEffectiveNodeNi(
    const std::string&             context,
    const DeviceMesh&              mesh,
    const MaterialDatabase&        matdb,
    const DopingModel&             doping,
    const BandgapNarrowingConfig&  bandgapNarrowingConfig,
    Real                           thermalVoltage,
    CarrierStatisticsModel statistics = CarrierStatisticsModel::FermiDirac)
{
    validateDopingMeshSize(mesh, doping, context);
    return buildEffectiveNodeNi(
        mesh,
        matdb,
        doping,
        bandgapNarrowingConfig,
        thermalVoltage, statistics);
}

// ---------------------------------------------------------------------------
// Dirichlet boundary conditions
// ---------------------------------------------------------------------------

/**
 * @brief Apply strong Dirichlet BCs (row-replacement) to a sparse system.
 *
 * For each constrained node i with prescribed value v:
 *   1. Reduce rhs(k) by A(k,i)*v for all free rows k.
 *   2. Zero column i and row i.
 *   3. Set A(i,i) = 1, rhs(i) = v.
 *
 * The diagonal A(i,i) = 1 is always set explicitly via coeffRef so that
 * the constraint is enforced even if node i had no prior stiffness entries
 * (e.g. insulator nodes in continuity assemblies where all adjacent edges
 * were skipped due to zero mobility).
 */
template<class Scalar>
void applyDirichletBC(Eigen::SparseMatrix<Scalar>& A,
                      Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& b,
                      const std::unordered_map<Index, std::type_identity_t<Scalar>>& bcs)
{
    A.makeCompressed();

    // Step 1: propagate prescribed values into free-node RHS
    for (const auto& [nodeId, value] : bcs) {
        const int i = static_cast<int>(nodeId);
        for (typename Eigen::SparseMatrix<Scalar>::InnerIterator it(A, i); it; ++it) {
            const int k = static_cast<int>(it.row());
            if (k == i) continue;
            if (bcs.count(static_cast<Index>(k)) == 0)
                b(k) -= it.value() * value;
        }
    }

    // Step 2 & 3: zero Dirichlet rows/cols
    std::unordered_set<int> dirichletSet;
    for (const auto& [nodeId, _] : bcs)
        dirichletSet.insert(static_cast<int>(nodeId));

    for (int col = 0; col < A.outerSize(); ++col) {
        const bool colIsDirichlet = dirichletSet.count(col) > 0;
        for (typename Eigen::SparseMatrix<Scalar>::InnerIterator it(A, col); it; ++it) {
            const int  row          = static_cast<int>(it.row());
            const bool rowIsDirichlet = dirichletSet.count(row) > 0;
            if (rowIsDirichlet || colIsDirichlet)
                it.valueRef() = (row == col) ? 1.0 : 0.0;
        }
    }
    A.prune(Scalar{0});

    // Explicitly ensure A(i,i) = 1 even if the node had no prior entries.
    for (const auto& [nodeId, value] : bcs) {
        const int i = static_cast<int>(nodeId);
        A.coeffRef(i, i) = 1.0;
        b(i) = value;
    }
}

} // namespace vela::detail
