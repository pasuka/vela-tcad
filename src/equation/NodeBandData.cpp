#include "vela/equation/NodeBandData.h"
#include "vela/equation/CellMaterials.h"
#include <cmath>
#include <utility>
#include <stdexcept>

namespace vela::detail {

namespace {

// Every scalar property uses the same ownership rule at oxide interfaces.
// Keep the first material encountered within a transport class.
template <typename Assign>
void visitNodeMaterials(const DeviceMesh& mesh, const MaterialDatabase& matdb,
                        Real temperature_K, Assign assign)
{
    const Index N = mesh.numNodes();
    std::vector<bool> found(N, false);
    std::vector<bool> transportFound(N, false);
    for (Index c = 0; c < mesh.numCells(); ++c) {
        const auto& cell = mesh.getCell(c);
        const auto& region = mesh.getRegion(cell.region_id);
        const Material material = matdb.getMaterial(region.material, temperature_K);
        const bool transport = isTransportMaterial(material);
        for (Index node : cell.node_ids) {
            if (!found[node] || (!transportFound[node] && transport)) {
                assign(node, material);
                found[node] = true;
                transportFound[node] = transport;
            }
        }
    }
}

} // namespace

NodeBandData::NodeBandData(
    const std::string& context, const DeviceMesh& mesh,
    const MaterialDatabase& matdb, const DopingModel& doping,
    const BandgapNarrowingConfig& config, Real vt, Real temperature_K,
    CarrierStatisticsModel statistics)
    : NodeBandData(mesh, matdb, temperature_K, vt,
          buildValidatedEffectiveNodeNi(context, mesh, matdb, doping, config, vt, statistics))
{}

NodeBandData::NodeBandData(
    const DeviceMesh& mesh, const MaterialDatabase& matdb, Real temperature_K,
    Real vt, std::vector<Real> effectiveNi)
    : ni(std::move(effectiveNi)),
      reference(buildNodeIntrinsicReference(mesh, matdb, temperature_K)),
      niElectron(carrierReferencePrefactor(ni, reference, vt, true)),
      niHole(carrierReferencePrefactor(ni, reference, vt, false)),
      Nc(mesh.numNodes()), Nv(mesh.numNodes())
{
    if (ni.size() != mesh.numNodes())
        throw std::invalid_argument("Effective intrinsic density must have one entry per node");
    visitNodeMaterials(mesh, matdb, temperature_K, [&](Index node, const Material& material) {
        Nc[node] = material.Nc_m3.value_or(0.0);
        Nv[node] = material.Nv_m3.value_or(0.0);
    });
}

std::vector<Real> buildNodeNi(const DeviceMesh& mesh, const MaterialDatabase& matdb,
                              Real temperature_K)
{
    std::vector<Real> ni(mesh.numNodes());
    visitNodeMaterials(mesh, matdb, temperature_K, [&](Index node, const Material& material) {
        ni[node] = material.ni;
    });
    return ni;
}

/// Material reference for disconnected, isothermal semiconductor components.
/// A shared semiconductor node cannot have two different intrinsic references;
/// this implementation does not approximate a heterojunction interface law.
std::vector<Real> buildNodeIntrinsicReference(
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
std::vector<Real> carrierReferencePrefactor(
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
std::vector<Real> buildNodeDensityOfStates(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    Real temperature_K,
    bool electrons)
{
    std::vector<Real> values(mesh.numNodes());
    visitNodeMaterials(mesh, matdb, temperature_K, [&](Index node, const Material& material) {
        values[node] = (electrons ? material.Nc_m3 : material.Nv_m3).value_or(0.0);
    });
    return values;
}

/// Validate that the doping model has one entry per mesh node.
void validateDopingMeshSize(const DeviceMesh& mesh,
                                   const DopingModel& doping,
                                   const std::string& context)
{
    if (doping.numNodes() != mesh.numNodes())
        throw std::invalid_argument(
            context + ": doping model size does not match mesh node count.");
}

std::vector<SgBandOffset> buildSeparateSgBandOffsets(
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
std::vector<Real> buildEffectiveNodeNi(const DeviceMesh&       mesh,
                                              const MaterialDatabase& matdb,
                                              const DopingModel&      doping,
                                              const BandgapNarrowingConfig& config,
                                              Real                    thermalVoltage,
                                              CarrierStatisticsModel statistics)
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
std::vector<Real> buildValidatedEffectiveNodeNi(
    const std::string&             context,
    const DeviceMesh&              mesh,
    const MaterialDatabase&        matdb,
    const DopingModel&             doping,
    const BandgapNarrowingConfig&  bandgapNarrowingConfig,
    Real                           thermalVoltage,
    CarrierStatisticsModel statistics)
{
    validateDopingMeshSize(mesh, doping, context);
    return buildEffectiveNodeNi(
        mesh,
        matdb,
        doping,
        bandgapNarrowingConfig,
        thermalVoltage, statistics);
}

} // namespace vela::detail
