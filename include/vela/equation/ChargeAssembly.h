#pragma once

#include "vela/equation/FiniteVolumeGeometry.h"
#include "vela/equation/ChargeSpec.h"
#include "vela/equation/PoissonChargeVolume.h"
#include <Eigen/Sparse>
#include <functional>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace vela::detail {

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
    for (const auto& spec : sheetCharges) {
        if (spec.region0.empty() || spec.region1.empty() || spec.region0 == spec.region1)
            throw std::invalid_argument("Interface charge requires two distinct regions");
        auto& total = sheetByRegionPair[makeRegionPairKey(spec.region0, spec.region1)];
        total += spec.totalSheetCharge();
        if (!std::isfinite(total))
            throw std::invalid_argument("Nonfinite total interface charge");
    }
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

inline std::vector<Real> continuityNodeVolumes(
    const DeviceMesh& mesh, const std::vector<Material>& materials,
    const RegionResolvedInterfaceAssemblyConfig& config)
{
    if (config.transportSignedAverageBoxNodeVolume)
        return computeScopedTransportSignedAverageBoxNodeVolumes(
            mesh, materials, config.transportSignedAverageBoxNodeVolumeScope);
    if (config.transportNodeVolume)
        return computeTransportNodeVolumes(mesh, materials);
    return computeNodeVolumes(mesh);
}

// Global coupled charge inherits the selected continuity measure. Individual
// transport overrides affect Poisson only. Signed charge overrides all three.
inline std::vector<PoissonNodeVolumes> coupledChargeVolumes(
    const DeviceMesh& mesh, const std::vector<Material>& materials,
    const std::vector<Real>& continuity, const RegionResolvedInterfaceAssemblyConfig& config,
    PoissonChargeVolumePolicy policy)
{
    const bool signedCharge = config.poissonChargeNodeVolume == "signed_transport";
    const bool e = !signedCharge && config.poissonElectronTransportNodeVolume;
    const bool h = !signedCharge && config.poissonHoleTransportNodeVolume;
    const bool d = !signedCharge && config.poissonDopantTransportNodeVolume;
    std::vector<Real> local, transport;
    if (signedCharge)
        local = computeTransportSignedAverageBoxNodeVolumes(mesh, materials);
    else if (policy != PoissonChargeVolumePolicy::Global)
        local = computePoissonChargeVolumes(mesh, materials, policy);
    const auto& common = local.empty() ? continuity : local;
    const bool reuse = config.transportNodeVolume && !config.transportSignedAverageBoxNodeVolume;
    if ((e || h || d) && !reuse)
        transport = computeTransportNodeVolumes(mesh, materials);
    const auto& selected = reuse ? continuity : transport;
    std::vector<PoissonNodeVolumes> result(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i)
        result[i] = {e ? selected[i] : common[i], h ? selected[i] : common[i],
                     d ? selected[i] : common[i]};
    return result;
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
