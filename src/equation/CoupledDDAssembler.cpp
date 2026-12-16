#include "CoupledDDParallel.h"
#include "CoupledDDTransport.h"
#include "vela/equation/experimental/ResidualAudit.h"
#include "vela/equation/ExtendedPoissonResidual.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/equation/LegacyPopulationRuntime.h"
#include "vela/equation/BvMethodsCoupledRuntime.h"
#include "vela/physics/NonlocalPathSourceAssembly.h"
#include "vela/equation/BVProcessProbe.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/discretization/Bernoulli.h"
#include "vela/discretization/ElementQfGradient.h"
#include <optional>
#include "vela/equation/ChargeAssembly.h"
#include "vela/equation/EdgeAvalanche.h"
#include "vela/equation/BandToBandSource.h"
#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace vela {

using detail::addCompensated;
using detail::populationDensityEtaSlope;
using detail::referencedValueRelativeTo;
using assembly::runJacobianRanges;
using assembly::igbtAssemblyWorkers;
using assembly::EdgeDispatcher;

namespace {

void validateAssemblyAudit(const CoupledDDAssemblyAuditOptions& options, Index count)
{
    if (options.edgeOrder.empty()) return;
    if (options.edgeOrder.size() != static_cast<std::size_t>(count))
        throw std::invalid_argument("assembly audit requires a full edge permutation");
    std::vector<bool> seen(count, false);
    for (Index edge : options.edgeOrder) {
        if (edge < 0 || edge >= count || seen[edge])
            throw std::invalid_argument("assembly audit has an invalid or duplicate edge");
        seen[edge] = true;
    }
}

bool transportMobilityDependsOnPotentials(const MobilityModelConfig& config)
{
    // PhuMob depends on both carrier populations even without a high-field
    // drive.  Those density derivatives are always part of the Newton
    // Jacobian; jacobianFieldDerivatives controls only the optional field term.
    if (isPhuMobModel(config))
        return true;
    if (!config.jacobianFieldDerivatives)
        return false;
    if (config.useElectricFieldAtGradQfContacts())
        return true;
    return config.model == "ialmob" || config.model == "constant_field" ||
           config.model == "constant_field_lombardi" ||
           config.model == "caughey_thomas_field" ||
           config.model == "masetti_field" ||
           config.model == "caughey_thomas_field_surface" ||
           isSurfaceMobilityModel(config);
}

std::string fnv1a64(std::string_view text)
{
    std::uint64_t hash = 14695981039346656037ULL;
    for (const unsigned char value : text) {
        hash ^= value;
        hash *= 1099511628211ULL;
    }
    std::ostringstream output;
    output << std::hex << std::setfill('0') << std::setw(16) << hash;
    return output.str();
}

std::string directSgActiveBranchFingerprint(
    const std::string& configurationFingerprint,
    const ImpactIonizationModelConfig& impact,
    const std::vector<bool>& contactNodes,
    const std::vector<detail::SgEdgeCurrentAvalancheSourceRecord>& records)
{
    const bool reconstructedCurrent =
        impact.currentMagnitudeMode != "edge_scalar_abs" ||
        detail::usesCellCurrentReconstructedAvalancheCurrent(impact) ||
        detail::usesCellVectorCurrentReconstructedAvalancheCurrent(impact);
    const bool directionalPartition =
        detail::usesDirectionalEdgeAvalancheSourcePartition(impact);

    std::string canonical = configurationFingerprint;
    canonical.reserve(configurationFingerprint.size() + records.size() * 34);
    for (const auto& record : records) {
        const bool contactAdjacent =
            contactNodes.at(static_cast<std::size_t>(record.node0)) ||
            contactNodes.at(static_cast<std::size_t>(record.node1));
        for (int carrierIndex = 0; carrierIndex < 2; ++carrierIndex) {
            const bool electron = carrierIndex == 0;
            const Real mobility = electron
                ? record.electronMobility
                : record.holeMobility;
            const Real alpha = electron
                ? record.electronAlpha
                : record.holeAlpha;
            const Real directedFlux = electron
                ? record.electronRawSignedFluxProxy
                : record.holeRawSignedFluxProxy;

            std::ostringstream branches;
            branches << "support=sg_edge"
                     << ";carrier=" << (electron ? "electron" : "hole")
                     << ";coupling=" << impact.couplingMode
                     << ";contact=" << (contactAdjacent ? 1 : 0)
                     << ";zero_measure=" << (record.edgeAreaProxy <= 0.0 ? 1 : 0)
                     << ";zero_mobility=" << (mobility <= 0.0 ? 1 : 0)
                     << ";zero_alpha=" << (alpha <= 0.0 ? 1 : 0)
                     << ";reconstructed_current="
                     << (reconstructedCurrent ? 1 : 0)
                     << ";directional_partition="
                     << (directionalPartition ? 1 : 0)
                     << ";source_mapping=" << impact.sourceMappingMode
                     << ";source_volume=" << impact.sourceVolumePolicy
                     << ";qf_discretization="
                     << impact.quasiFermiGradientDiscretization
                     << ";contact_fallback_mode="
                     << impact.contactElectricFieldFallbackMode
                     << ";qf_carrier_floor="
                     << (impact.quasiFermiCarrierTruncation > 0.0 ? 1 : 0)
                     << ";minimum_field_cutoff="
                     << (impact.minimumField > 0.0 ? 1 : 0)
                     << ";refdens_interpolation="
                     << ((impact.electronDrivingForceRefDensity > 0.0 ||
                          impact.holeDrivingForceRefDensity > 0.0) ? 1 : 0)
                     << ";flux_sign="
                     << (directedFlux > 0.0
                            ? "positive"
                            : (directedFlux < 0.0 ? "negative" : "zero"));
            if (electron && record.electronSgDiagnosticsCollected) {
                const auto& sg = record.electronSgFluxDecomposition;
                branches
                    << ";sg_flat_qf_short_circuit="
                    << (sg.flatQuasiFermiShortCircuit ? 1 : 0)
                    << ";sg_node0_clamped_low="
                    << (sg.node0ExponentClampedLow ? 1 : 0)
                    << ";sg_node0_clamped_high="
                    << (sg.node0ExponentClampedHigh ? 1 : 0)
                    << ";sg_node1_clamped_low="
                    << (sg.node1ExponentClampedLow ? 1 : 0)
                    << ";sg_node1_clamped_high="
                    << (sg.node1ExponentClampedHigh ? 1 : 0)
                    << ";sg_ni_gradient_drift="
                    << (sg.includeNiGradientDrift ? 1 : 0);
            }
            canonical.push_back('|');
            canonical += fnv1a64(
                configurationFingerprint + ";" + branches.str());
        }
    }
    return fnv1a64(canonical);
}

} // namespace

CoupledDDAssembler::CoupledDDAssembler(const DeviceMesh& mesh,
                                       const MaterialDatabase& matdb,
                                       const DopingModel& doping,
                                       double Vt,
                                       double taun,
                                       double taup)
    : CoupledDDAssembler(mesh, matdb, doping, Vt, taun, taup, {}, {})
{}

CoupledDDAssembler::CoupledDDAssembler(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    double Vt,
    double taun,
    double taup,
    std::vector<RegionFixedChargeSpec> fixedCharges,
    std::vector<InterfaceSheetChargeSpec> sheetCharges)
    : CoupledDDAssembler(mesh,
                         matdb,
                         doping,
                         Vt,
                         MobilityModelConfig{},
                         recombinationModelConfig({"srh"}, taun, taup),
                         BandgapNarrowingConfig{},
                         ImpactIonizationModelConfig{},
                         std::move(fixedCharges),
                         std::move(sheetCharges))
{}

CoupledDDAssembler::CoupledDDAssembler(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    double Vt,
    const MobilityModelConfig& mobilityConfig,
    const RecombinationModelConfig& recombinationConfig,
    const BandgapNarrowingConfig& bandgapNarrowingConfig,
    const ImpactIonizationModelConfig& impactIonizationConfig,
    std::vector<RegionFixedChargeSpec> fixedCharges,
    std::vector<InterfaceSheetChargeSpec> sheetCharges,
    DDScalingSpec scaling,
    CarrierDiagonalFloorRegularizationConfig carrierDiagonalFloor,
    CarrierStatisticsConfig carrierStatistics,
    DensityGradientQuantumPotentialConfig electronQuantumPotential)
    : mesh_(mesh)
    , matdb_(matdb)
    , doping_(doping)
    , Vt_(Vt)
    , mobilityConfig_(mobilityConfig)
    , mobility_(makeMobilityModel(mobilityConfig))
    , recombinationConfig_(recombinationConfig)
    , regionalSources_(mesh, recombinationConfig)
    , recombination_(recombinationConfig)
    , bandgapNarrowingConfig_(bandgapNarrowingConfig)
    , impactIonizationConfig_(impactIonizationConfig)
    , impactIonization_(makeImpactIonizationModel(impactIonizationConfig))
    , impactIonizationEnabled_(impactIonizationConfig.model != "none")
    , impactIonizationCoupled_(
          impactIonizationConfig.model != "none" &&
          impactIonizationConfig.couplingMode == "self_consistent")
    , bgnEnabled_(bandgapNarrowingConfig.model != "none")
    , compensatedEqualNiFlux_(
          bandgapNarrowingConfig.equalNiFluxEvaluation ==
              "compensated_log_expm1")
    , carrierStatistics_(carrierStatistics)
    , electronQuantumPotentialConfig_(electronQuantumPotential)
    , electronTransport_(carrierStatisticsModel(carrierStatistics), electronQuantumPotential)
    , electronQuantumPotential_V_(VectorXd::Zero(static_cast<int>(mesh.numNodes())))
    , bands_("CoupledDDAssembler", mesh, matdb, doping, bandgapNarrowingConfig,
             Vt, Vt * constants::q / constants::kb, carrierStatisticsModel(carrierStatistics))
    , cellMaterials_(detail::buildCellMaterials(
          mesh,
          matdb,
          Vt * constants::q / constants::kb))
    , edgeCells_(detail::buildEdgeCellMap(mesh))
    , nodeCells_(detail::buildNodeCellMap(mesh))
    , cellEdges_(detail::buildCellEdgeMap(edgeCells_, mesh))
    , nodeEdges_(detail::buildNodeEdgeMap(mesh))
    , contactNodes_(detail::contactNodeMask(mesh))
    , vol_(scaling.regionResolvedInterfaceAssembly
                   .transportSignedAverageBoxNodeVolume
          ? detail::computeScopedTransportSignedAverageBoxNodeVolumes(
                mesh,
                cellMaterials_,
                scaling.regionResolvedInterfaceAssembly
                    .transportSignedAverageBoxNodeVolumeScope)
          : scaling.regionResolvedInterfaceAssembly.transportNodeVolume
                ? detail::computeTransportNodeVolumes(mesh, cellMaterials_)
                : detail::computeNodeVolumes(mesh))
    , srhVol_(detail::computeSrhNodeVolumes(mesh, cellMaterials_, vol_, scaling.regionResolvedInterfaceAssembly))
    , poissonElectronVol_(
          scaling.regionResolvedInterfaceAssembly.poissonChargeNodeVolume == "signed_transport"
              ? detail::computeTransportSignedAverageBoxNodeVolumes(mesh, cellMaterials_)
              : scaling.regionResolvedInterfaceAssembly
                  .poissonElectronTransportNodeVolume
              ? detail::computeTransportNodeVolumes(mesh, cellMaterials_)
              : scaling.poissonChargeVolumePolicy == PoissonChargeVolumePolicy::Global
                  ? vol_ : detail::computePoissonChargeVolumes(mesh, cellMaterials_, scaling.poissonChargeVolumePolicy))
    , poissonHoleVol_(
          scaling.regionResolvedInterfaceAssembly.poissonChargeNodeVolume == "signed_transport"
              ? detail::computeTransportSignedAverageBoxNodeVolumes(mesh, cellMaterials_)
              : scaling.regionResolvedInterfaceAssembly
                  .poissonHoleTransportNodeVolume
              ? detail::computeTransportNodeVolumes(mesh, cellMaterials_)
              : scaling.poissonChargeVolumePolicy == PoissonChargeVolumePolicy::Global
                  ? vol_ : detail::computePoissonChargeVolumes(mesh, cellMaterials_, scaling.poissonChargeVolumePolicy))
    , poissonDopantVol_(
          scaling.regionResolvedInterfaceAssembly.poissonChargeNodeVolume == "signed_transport"
              ? detail::computeTransportSignedAverageBoxNodeVolumes(mesh, cellMaterials_)
              : scaling.regionResolvedInterfaceAssembly
                  .poissonDopantTransportNodeVolume
              ? detail::computeTransportNodeVolumes(mesh, cellMaterials_)
              : scaling.poissonChargeVolumePolicy == PoissonChargeVolumePolicy::Global
                  ? vol_ : detail::computePoissonChargeVolumes(mesh, cellMaterials_, scaling.poissonChargeVolumePolicy))
    , couple_(detail::computeEffectiveTransportEdgeCouplings(
          mesh, edgeCells_, cellMaterials_, scaling.regionResolvedInterfaceAssembly))
    , poissonChargeVol_(detail::computePoissonChargeVolumes(
          mesh, cellMaterials_, scaling.poissonChargeVolumePolicy))
    , poissonCouple_(detail::computeEdgeCouplings(mesh))
    , fixedInterfaceChargeRhs_(detail::computeFixedAndInterfaceChargeRhs(
          mesh,
          edgeCells_,
          fixedCharges,
          sheetCharges,
          "CoupledDDAssembler",
          scaling.enabled ? scaling.chargeAreaFactor : 1.0,
          scaling.enabled ? scaling.chargeLineFactor : 1.0))
    , scaling_(scaling)
    , carrierDiagonalFloor_(carrierDiagonalFloor)
{
    if (mobilityConfig_.usesCellLocalHighField())
        mobilityConfig_.surface.coordinateFieldFactor =
            scaling_.enabled ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    // LegacyPopulationRuntime assembles through a quasi-Fermi-coordinate view
    // bound to the authoritative electron and hole populations.
    if (bandgapNarrowingConfig_.sentaurusSgAffinity_eV) {
        if (scaling_.coupledOperator != "legacy" || usesFermiDirac_ || electronQuantumPotentialConfig_.enabled ||
            mobilityConfig_.carrierCurrentDiscretization != "scharfetter_gummel_edge" ||
            mobilityConfig_.edgeAveraging != "element_box_phumob")
            throw std::invalid_argument("Separate SG bands require classical PhuMob population transport.");
        impactIonizationConfig_.sgBandOffsets =
            std::make_shared<const std::vector<detail::SgBandOffset>>(
                detail::buildSeparateSgBandOffsets(mesh_, doping_, cellMaterials_,
                                                   bandgapNarrowingConfig_, Vt_));
    }
    if (carrierStatistics_.sgFormulation == FermiSgFormulation::EffectivePotential &&
        (carrierStatistics_.model != "fermi_dirac" ||
         (scaling_.coupledOperator == "legacy" && impactIonizationEnabled_)))
        throw std::invalid_argument(
            "Effective-potential SG requires integral Fermi statistics and disables standard DD impact ionization.");
    recombinationNodes_=detail::recombinationNodeMask(mesh_,cellMaterials_,recombinationConfig.activeMaterials);
    recombinationVol_=detail::recombinationNodeVolumes(mesh_,cellMaterials_,recombinationConfig.volumePolicy);
    if (recombinationConfig.volumePolicy == "legacy_node")
        recombinationVol_ = srhVol_;
    else if (scaling_.regionResolvedInterfaceAssembly.srhSignedTransportVolumeFraction != 0.0)
        throw std::invalid_argument("Material source volumes cannot be combined with signed SRH interpolation");
    for (const auto& cell:mesh_.cells()) {
        if (cellMaterials_[cell.id].intrinsic_reference_potential_V==0.) continue;
        if (electronQuantumPotentialConfig_.enabled)
            throw std::invalid_argument("Intrinsic reference quantum coupling is not supported");
        if (impactIonizationEnabled_ &&
            ((mobilityConfig_.model!="ialmob" && !detail::usesPhuMobElementAvalancheSource(impactIonizationConfig_)) ||
             !detail::usesElementLocalAvalancheSource(impactIonizationConfig_) ||
             mesh_.getRegion(cell.region_id).material=="Si"))
            throw std::invalid_argument("Intrinsic reference avalanche requires Si-only element IALMob source");
    }
    detail::validateElementBoxMobilityContext(mesh_,mobilityConfig_,scaling_.regionResolvedInterfaceAssembly);
    if (detail::usesPhuMobElementAvalancheSource(impactIonizationConfig_) &&
        (!usesElementHighField(mobilityConfig_) || !mobilityConfig_.jacobianFieldDerivatives ||
         electronQuantumPotentialConfig_.enabled ||
         std::find(mobilityConfig_.constantMaterials.begin(),mobilityConfig_.constantMaterials.end(),"Si")!=mobilityConfig_.constantMaterials.end()))
        throw std::invalid_argument("PhuMob element avalanche requires classical Si PhuMob/Lombardi/HFS with complete derivatives");
    if (scaling_.stateVariables != "potential_quasi_fermi" && scaling_.stateVariables != "potential_density")
        throw std::invalid_argument("unknown coupled state_variables");
    if((scaling_.populationSgCurrent!="quasi_fermi" && scaling_.populationSgCurrent!="band_population") ||
       (scaling_.populationSgCurrent!="quasi_fermi"&&!usesPopulationState()))
        throw std::invalid_argument("invalid population SG arithmetic mode");
    if (usesLegacyPopulationState() && scaling_.populationSgCurrent != "quasi_fermi")
        throw std::invalid_argument("Legacy population coordinates require quasi-Fermi SG physics");
    if (mobilityConfig_.edgeAveraging=="element_box_phumob" &&
        impactIonizationConfig_.model!="none" && !detail::usesPhuMobElementAvalancheSource(impactIonizationConfig_))
        throw std::invalid_argument("element_box_phumob avalanche requires phumob_element_density_grad_qf.");
    if (bandgapNarrowingConfig_.equalNiFluxEvaluation !=
            "legacy_factor_difference" &&
        bandgapNarrowingConfig_.equalNiFluxEvaluation !=
            "compensated_log_expm1") {
        throw std::invalid_argument(
            "CoupledDDAssembler: equal_ni_flux_evaluation must be "
            "'legacy_factor_difference' or 'compensated_log_expm1'.");
    }
    if (scaling_.regionResolvedInterfaceAssembly.srhSignedTransportVolumeFraction != 0.0 &&
        (!recombination_.srhEnabled() || recombination_.augerEnabled()))
        throw std::invalid_argument("Independent SRH volume requires SRH enabled and Auger disabled.");
    carrierStatisticsModel_ = carrierStatisticsModel(carrierStatistics_);
    usesFermiDirac_ = usesFermiDirac(carrierStatisticsModel_);
    effectiveBandSg_ = carrierStatistics_.transport == "effective_band_sg";
    if (effectiveBandSg_ && (electronQuantumPotentialConfig_.enabled ||
            mobilityConfig_.carrierCurrentDiscretization == "element_qf_gradient"))
        throw std::invalid_argument("effective_band_sg requires classical edge SG transport (no quantum correction).");
    if (usesFermiDirac_) {
        for (Index node = 0; node < mesh_.numNodes(); ++node) {
            if (bands_.ni[node] > 0.0 && (!(bands_.Nc[node] > 0.0) || !(bands_.Nv[node] > 0.0))) {
                throw std::invalid_argument(
                    "CoupledDDAssembler: Fermi-Dirac statistics require Nc_m3 and Nv_m3 "
                    "for every transport node.");
            }
        }
    }
    if (scaling_.enabled) {
        const auto isPositiveFinite = [](Real value) {
            return value > 0.0 && std::isfinite(value);
        };
        if (!isPositiveFinite(scaling_.V0) ||
            !isPositiveFinite(scaling_.C0) ||
            !isPositiveFinite(scaling_.mu0) ||
            !isPositiveFinite(scaling_.D0) ||
            !isPositiveFinite(scaling_.L0) ||
            !isPositiveFinite(scaling_.permittivityReference_F_per_m)) {
            throw std::invalid_argument(
                "CoupledDDAssembler: scaling references must be positive and finite when scaling is enabled.");
        }
    }
    if (carrierDiagonalFloor_.enabled) {
        if (carrierDiagonalFloor_.scale < 0.0 ||
            !std::isfinite(carrierDiagonalFloor_.scale)) {
            throw std::invalid_argument(
                "CoupledDDAssembler: carrier diagonal floor scale must be non-negative and finite.");
        }
        if (carrierDiagonalFloor_.minorityDensityRatio < 0.0 ||
            !std::isfinite(carrierDiagonalFloor_.minorityDensityRatio)) {
            throw std::invalid_argument(
                "CoupledDDAssembler: carrier diagonal floor minority density ratio must be non-negative and finite.");
        }
    }
    surfaceMobilityEnabled_ = isSurfaceMobilityModel(mobilityConfig_);
    if (mobilityConfig_.carrierCurrentDiscretization ==
            "element_qf_gradient" && surfaceMobilityEnabled_) {
        throw std::invalid_argument(
            "CoupledDDAssembler: element_qf_gradient does not yet support "
            "surface mobility.");
    }
    if (mobilityConfig_.carrierCurrentDiscretization ==
            "element_qf_gradient" && impactIonizationCoupled_) {
        throw std::invalid_argument(
            "CoupledDDAssembler: element_qf_gradient must be qualified "
            "without coupled impact ionization.");
    }
    highFieldMobilityEnabled_ = detail::usesHighFieldMobility(mobilityConfig_);
    detail::prepareCarrierFieldProjectors(mobilityConfig_, mesh_, edgeCells_, cellMaterials_);
    if (usesMasettiElementHighField(mobilityConfig_)) {
        if (usesFermiDirac_ || impactIonizationEnabled_ || electronQuantumPotentialConfig_.enabled ||
            usesBvMethodsOperator())
            throw std::invalid_argument("Element Masetti high field requires classical Boltzmann SG without avalanche or quantum potential.");
        detail::updateElementHighFieldGeometry(mobilityConfig_, mesh_, edgeCells_, cellMaterials_);
    }
    qfMobilityEnabled_ =
        mobilityConfig_.highFieldDrivingForce == "quasi_fermi_gradient";
    vectorQfMobilityEnabled_ = mobilityConfig_.usesCellLocalHighField();
    transportMobilityDerivativeEnabled_ =
        transportMobilityDependsOnPotentials(mobilityConfig_);
    if (mobilityConfig_.dopingConcentrationBasis == "total_impurity") {
        mobilityDopingBasis_ = MobilityDopingBasis::TotalImpurity;
    } else if (mobilityConfig_.dopingConcentrationBasis ==
               "cell_reconstructed_total_impurity") {
        mobilityDopingBasis_ =
            MobilityDopingBasis::CellReconstructedTotalImpurity;
    }
    if (mobilityConfig_.hasRegionalMobility()) {
        if (!mobilityConfig_.supportsRegionalMobility())
            throw std::invalid_argument("Regional mobility requires constant or Masetti SG transport");
        for (const auto& [name, law] : mobilityConfig_.regionTransport) {
            if (std::count_if(mesh_.regions().begin(), mesh_.regions().end(),
                    [&](const Region& r) { return r.name == name && r.material == "Si"; }) != 1)
                throw std::invalid_argument("Invalid regional transport target: " + name);
        }
        for (const auto& [name, pair] : mobilityConfig_.regionMobility) {
            const auto count = std::count_if(mesh_.regions().begin(), mesh_.regions().end(),
                [&](const Region& r) { return r.name == name && r.material == "Si"; });
            if (count != 1 || !(pair[0] > 0 && pair[1] > 0) ||
                !std::isfinite(pair[0]) || !std::isfinite(pair[1]))
                throw std::invalid_argument("Invalid regional mobility or silicon target: " + name);
        }
    }
    buildEdgeAssemblyKernels();
    buildNodalCurrentReconstructionKernels();
}

void CoupledDDAssembler::setExtendedPoissonResidual(bool enabled)
{
    if (enabled && (usesFermiDirac_ || electronQuantumPotentialConfig_.enabled ||
                    (electronQuantumPotential_V_.size() && !electronQuantumPotential_V_.isZero(0.0))))
        throw std::invalid_argument("Extended Poisson residual requires classical Boltzmann carriers without a quantum potential.");
    extendedPoissonResidual_ = enabled;
}

VectorXd CoupledDDAssembler::residual(const VectorXd& x,
                                      const CoupledDDBoundaryConditions& bcs) const
{
    return residualImpl(x, bcs, nullptr);
}

VectorXd CoupledDDAssembler::auditAssemblyResidual(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
    const CoupledDDAssemblyAuditOptions& options) const
{
    validateAssemblyAudit(options, mesh_.numEdges());
    return residualImpl(x, bcs, nullptr, &options);
}

std::vector<CoupledDDCarrierTermDiagnostic> CoupledDDAssembler::auditAssemblyCarrierTerms(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
    const CoupledDDAssemblyAuditOptions& options) const
{
    validateAssemblyAudit(options, mesh_.numEdges());
    return carrierContinuityTermDiagnosticsImpl(x, bcs, nullptr, impactIonizationCoupled_, &options);
}

VectorXd CoupledDDAssembler::poissonDirichletReactionChargePerMeter(
    const VectorXd& x) const
{
    // An empty BC map leaves the assembled Poisson rows untouched.  Carrier
    // boundary terms are irrelevant to the first N entries, so this calls the
    // exact production Poisson assembly rather than reconstructing gradients.
    const VectorXd unconstrained = residualImpl(
        x, CoupledDDBoundaryConditions{}, nullptr);
    const int N = static_cast<int>(mesh_.numNodes());
    VectorXd reaction = unconstrained.head(N);
    if (scaling_.enabled) {
        reaction *= scaling_.permittivityReference_F_per_m * scaling_.V0;
    }
    return reaction;
}

VectorXd CoupledDDAssembler::feedbackSubstitutionResidual(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    const CoupledDDFeedbackStateSubstitution& substitution) const
{
    return residualImpl(x, bcs, &substitution);
}

void CoupledDDAssembler::validateExperimentalNonlocalState(const VectorXd& x,
    const experimental::TunnelingSourceAssembly& assembly,
    const experimental::TunnelingBandState& state,
    const CoupledDDFeedbackStateSubstitution* frozen) const
{
    assembly.requireResolved(state);
    if (state.nodes.size()!=mesh_.numNodes() || x.size()!=3*static_cast<int>(mesh_.numNodes()) ||
        recombination_.bandToBandEnabled() || splitRuntime())
        throw std::invalid_argument("N4 diagnostic size, double-counted E2 or unsupported split residual");
    if(frozen && (!frozen->replaceElectronDensity || !frozen->replaceHoleDensity ||
        frozen->replaceElectronQuasiFermi || frozen->replaceHoleQuasiFermi || frozen->replaceTransportMobility ||
        frozen->electronDensity.size()!=static_cast<int>(mesh_.numNodes()) || frozen->holeDensity.size()!=static_cast<int>(mesh_.numNodes())))
        throw std::invalid_argument("N4 frozen audit requires both populations and unchanged QF/mobility");
    const VectorXd n=frozen?frozen->electronDensity:electronDensity(x),p=frozen?frozen->holeDensity:holeDensity(x);
    const Real q=experimental::tunnelingElementaryCharge(assembly.constants);
    const Real scale=scaling_.enabled ? scaling_.V0 : 1;
    const Real densityScale=scaling_.enabled ? scaling_.unitSystem.concentrationM3PerInternal() : 1;
    auto same=[](Real a,Real b) {
        return std::isfinite(a) && std::isfinite(b) &&
            std::abs(a-b)<=128*std::numeric_limits<Real>::epsilon()*(std::abs(a)+std::abs(b));
    };
    const auto& sourceMesh=assembly.sourceMesh;
    const Real lengthScale=scaling_.enabled ? scaling_.unitSystem.lengthMPerInternal() : 1;
    if (sourceMesh.cells.size()!=mesh_.numCells())
        throw std::invalid_argument("N4 source/actual residual mesh cell count differs");
    for (Index i=0;i<sourceMesh.positions_m.size();++i) {
        const auto& node=mesh_.getNode(i);
        if (!same(sourceMesh.positions_m[i].x(),node.x*lengthScale) ||
            !same(sourceMesh.positions_m[i].y(),node.y*lengthScale))
            throw std::invalid_argument("N4 source/actual residual mesh coordinates differ");
    }
    for (Index i=0;i<sourceMesh.cells.size();++i) {
        const auto& source=sourceMesh.cells[i];const auto& cell=mesh_.getCell(i);
        if (cell.node_ids.size()!=3 || source.region!=cell.region_id ||
            !std::equal(source.nodes.begin(),source.nodes.end(),cell.node_ids.begin()) ||
            (source.semiconductor && (source.material!=sourceMesh.siliconMaterial ||
                (cellMaterials_[i].name!="Si" && cellMaterials_[i].name!="Silicon"))))
            throw std::invalid_argument("N4 source/actual residual mesh topology or material differs");
    }
    for (Index i=0;i<state.nodes.size();++i) {
        const auto& node=state.nodes[i];if (!node.semiconductor) continue;
        const Real temperature=Vt_*constants::q/constants::kb;
        const Real temperatureAllowance=4*(std::nextafter(temperature,std::numeric_limits<Real>::infinity())-temperature);
        if (!std::isfinite(node.temperature_K) || std::abs(node.temperature_K-temperature)>temperatureAllowance)
            throw std::invalid_argument("N4 source temperature differs from actual residual state");
        if (!same(node.electrons_per_m3,n(i)*densityScale) || !same(node.holes_per_m3,p(i)*densityScale) ||
            !same(node.electronFermi_J,-q*(electronQuasiFermiReferenceAt(i)+scale*x(phinOffset()+i))) ||
            !same(node.holeFermi_J,-q*(holeQuasiFermiReferenceAt(i)+scale*x(phipOffset()+i))))
            throw std::invalid_argument("N4 source population/QF differs from actual residual state");
    }
}

VectorXd CoupledDDAssembler::experimentalNonlocalResidual(const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,const experimental::TunnelingSourceAssembly& assembly,
    const experimental::TunnelingBandState& state) const {
    validateExperimentalNonlocalState(x,assembly,state,nullptr);
    return residualImpl(x,bcs,nullptr,nullptr,&assembly.sources);
}

VectorXd CoupledDDAssembler::experimentalNonlocalFrozenResidual(const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,const experimental::TunnelingSourceAssembly& assembly,
    const experimental::TunnelingBandState& state,const CoupledDDFeedbackStateSubstitution& frozen) const {
    validateExperimentalNonlocalState(x,assembly,state,&frozen);
    return residualImpl(x,bcs,&frozen,nullptr,&assembly.sources);
}

std::array<Real, 3> CoupledDDAssembler::dopingWellContinuity(
    const VectorXd& x, const std::vector<bool>& well) const
{
    if (well.size() != mesh_.numNodes() ||
        usesBvMethodsOperator() || splitRuntime() ||
        mobilityConfig_.carrierCurrentDiscretization == "element_qf_gradient")
        throw std::invalid_argument("Doping-well current requires the legacy edge SG operator");
    if (const auto population = std::dynamic_pointer_cast<LegacyPopulationRuntime>(coupledStateRuntime()))
        return population->dopingWellContinuity(x, well);
    std::array<Real, 3> continuity{};
    residualImpl(x, {}, nullptr, nullptr, nullptr, &well, &continuity);
    return continuity;
}

SGEdgeFlux CoupledDDAssembler::sgFlux(CarrierType carrier) const
{
    return {carrier, Vt_, {bgnEnabled_, compensatedEqualNiFlux_}};
}

VectorXd CoupledDDAssembler::residualImpl(
    const VectorXd& state,
    const CoupledDDBoundaryConditions& bcs,
    const CoupledDDFeedbackStateSubstitution* substitution,
    const CoupledDDAssemblyAuditOptions* audit,
    const experimental::NonlocalPairSources* nonlocal,
    const std::vector<bool>* terminalWell,
    std::array<Real, 3>* wellContinuity) const
{
    if (mobilityConfig_.model == "ialmob" && substitution != nullptr)
        throw std::invalid_argument("IALMob feedback-substitution diagnostics are not qualified");

    if(auto runtime=coupledStateRuntime()) {
        if(substitution || nonlocal)throw std::invalid_argument("BVMethods feedback/nonlocal substitution unqualified");
        return runtime->residual(state,bcs);
    }
    if(auto split=splitRuntime()) {
        if(substitution || nonlocal)throw std::invalid_argument("Split DD feedback/nonlocal substitution is unqualified");
        return split->residual(state,bcs);
    }
    const VectorXd qf = usesLegacyPopulationState() ? legacyPopulationQfCoordinates(state) : VectorXd{};
    const VectorXd& x = usesLegacyPopulationState() ? qf : state;
    ScopedPerformanceTimer timer("dd.residual");
    incrementPerformanceCounter("dd.residual_calls");
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    experimental::ResidualAuditScope::begin(3*N);
    if (x.size() != 3 * N)
        throw std::invalid_argument("CoupledDDAssembler::residualImpl: vector size mismatch.");

    const bool frozenTransportMobility =
        substitution != nullptr && substitution->replaceTransportMobility;
    if (frozenTransportMobility) {
        if (mobilityConfig_.carrierCurrentDiscretization == "element_qf_gradient" ||
            impactIonizationCoupled_) {
            throw std::invalid_argument(
                "Frozen transport mobility diagnostic requires edge SG and uncoupled avalanche.");
        }
        const auto validMobility = [&](const VectorXd& values) {
            return values.size() == static_cast<int>(mesh_.numEdges()) &&
                values.allFinite() && (values.array() >= 0.0).all();
        };
        if (!validMobility(substitution->electronEdgeMobility) ||
            !validMobility(substitution->holeEdgeMobility)) {
            throw std::invalid_argument(
                "Frozen transport mobility diagnostic requires finite nonnegative edge mobilities.");
        }
    }

    const TransportState fields(*this, state, x, substitution);
    const auto& n = fields.n;
    const auto& p = fields.p;
    const auto& psi = fields.psi;
    const auto& phinPhysical = fields.phin;
    const auto& phipPhysical = fields.phip;
    const Real potentialScale = fields.potentialScale;
    const Real fieldFactor = fields.fieldFactor;
    const AvalancheFields avalanche(*this, impactIonizationCoupled_, psi, phinPhysical, phipPhysical,
                                   n, p, fieldFactor);
    const std::vector<Real> bandToBandSourceIntegrals =
        recombination_.bandToBandEnabled()
        ? detail::bandToBandGenerationNodeSourceIntegrals(
              recombination_.bandToBand(), scaling_.unitSystem, mesh_,
              cellMaterials_, psi, fieldFactor)
        : std::vector<Real>{};
    const bool qfMobility = qfMobilityEnabled_;
    const bool elementQfCurrent =
        mobilityConfig_.carrierCurrentDiscretization ==
            "element_qf_gradient";
    const Real chargeAreaFactor = scaling_.enabled ? scaling_.chargeAreaFactor : 1.0;
    const Real sourceIntegralFactor = scaling_.enabled
        ? scaling_.unitSystem.continuitySourceIntegralFactor()
        : 1.0;
    const bool sgCurrentAvalanche = avalanche.edgeCurrent;
    std::vector<Real> sgAvalancheSourceIntegrals;
    if (sgCurrentAvalanche) {
        const bool directSgSource = !avalanche.element && !avalanche.triangle;
        if (directSgSource) {
            const auto records = detail::sgEdgeCurrentAvalancheSourceRecords(
                impactIonizationConfig_,
                *impactIonization_,
                mobilityConfig_,
                *mobility_,
                edgeCells_,
                mesh_,
                doping_,
                cellMaterials_,
                psi,
                phinPhysical,
                phipPhysical,
                n,
                p,
                bands_.ni,
                Vt_,
                fieldFactor,
                true,
                carrierStatistics_,
                bands_.Nc,
                bands_.Nv,
                usesLegacyPopulationState());
            sgAvalancheSourceIntegrals.assign(
                static_cast<std::size_t>(mesh_.numNodes()), 0.0);
            for (const auto& record : records) {
                detail::addMappedEdgeSourceToNodes(
                    impactIonizationConfig_,
                    sgAvalancheSourceIntegrals,
                    edgeCells_,
                    mesh_,
                    record,
                    record.node0SourceIntegral,
                    record.node1SourceIntegral,
                    record.edgeSourceIntegral);
            }
            if (substitution == nullptr) {
                cachedActiveBranchFingerprintState_ = x;
                cachedActiveBranchFingerprint_ =
                    directSgActiveBranchFingerprint(
                        impactIonizationConfigurationFingerprint(),
                        impactIonizationConfig_,
                        contactNodes_,
                        records);
                hasCachedActiveBranchFingerprint_ = true;
            }
        } else {
            sgAvalancheSourceIntegrals =
                detail::currentDensityAvalancheSourceIntegrals(
                    impactIonizationConfig_,
                    *impactIonization_,
                    mobilityConfig_,
                    *mobility_,
                    edgeCells_,
                    mesh_,
                    doping_,
                    cellMaterials_,
                    psi,
                    phinPhysical,
                    phipPhysical,
                    n,
                    p,
                    bands_.ni,
                    Vt_,
                    fieldFactor,
                    carrierStatistics_,
                    bands_.Nc,
                    bands_.Nv,
                    usesLegacyPopulationState());
        }
    }

    VectorXd r = VectorXd::Zero(3 * N);
    const bool compensated = audit && audit->compensated;
    VectorXd compensation = compensated ? VectorXd::Zero(3 * N) : VectorXd{};
    auto add = [&](int row, Real value) {
        if (compensated) addCompensated(r(row), compensation(row), value);
        else r(row) += value;
        experimental::ResidualAuditScope::operation(row, '+', [&]() -> Real { return value; });
    };
    std::vector<bool> hasElectronContribution(static_cast<std::size_t>(N), false);
    std::vector<bool> hasHoleContribution(static_cast<std::size_t>(N), false);
    std::array<Real, 2> wellFlux{}, wellFluxCompensation{};
    Real wellSource = 0.0;
    Real wellSourceCompensation = 0.0;
    const auto addWellSource = [&](Index node, Real value) {
        if (terminalWell && (*terminalWell)[node])
            addCompensated(wellSource, wellSourceCompensation, value);
    };

    const auto& edgeCells = edgeCells_;
    const auto& poissonChargeVol = poissonChargeVol_;
    const auto& couple = couple_;
    const auto& poissonCouple = poissonCouple_;

    const auto evaluateResidualEdge = [&](Index ordinal, const auto& addEdge,
                                          const auto& markElectron, const auto& markHole) {
        const Index e = audit && !audit->edgeOrder.empty() ? audit->edgeOrder[ordinal] : ordinal;
        const Edge& edge = mesh_.getEdge(e);
        const EdgeAssemblyKernel& edgeKernel = edgeAssemblyKernels_[e];
        const Real h = edge.length;
        if (h < 1.0e-30) return;

        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const int wellOrientation = terminalWell
            ? int((*terminalWell)[i]) - int((*terminalWell)[j]) : 0;
        const auto values = fields.edge(e);
        const ContinuityEdge transport{*this, edgeKernel, x, potentialScale, values.psi};

        // The existing kernel uses a strict length guard. Preserve the generic
        // residual's inclusive endpoint at exactly 1e-30 coordinate units.
        const Real G = h > 1.0e-30
            ? edgeKernel.poissonCoupling
            : poissonConductance(e);
        const Real psiFlux = G * (values.psi.left - values.psi.right);
        addEdge(psiOffset() + i, psiFlux);
        addEdge(psiOffset() + j, -(psiFlux));

        if (elementQfCurrent)
            return;
        const Real mun = frozenTransportMobility
            ? substitution->electronEdgeMobility(static_cast<int>(e))
            : fields.mobility(e, CarrierType::Electron, values);
        if (mun > 0.0) {
            markElectron(i, j);

            const Real coef = mun * Vt_ * fieldFactor * couple[e] / h;
            const Real nFlux = transport.flux(CarrierType::Electron,
                values.electronRelative, values.phin, {n(i), n(j)}, values.electronDrop, coef);
            addEdge(phinOffset() + i, nFlux);
            addEdge(phinOffset() + j, -(nFlux));
            if (wellOrientation)
                addCompensated(wellFlux[0], wellFluxCompensation[0], wellOrientation * nFlux);
        }

        const Real mup = frozenTransportMobility
            ? substitution->holeEdgeMobility(static_cast<int>(e))
            : fields.mobility(e, CarrierType::Hole, values);
        if (mup > 0.0) {
            markHole(i, j);

            const Real coef = mup * Vt_ * fieldFactor * couple[e] / h;
            const Real pFlux = transport.flux(CarrierType::Hole,
                values.holeRelative, values.phip, {p(i), p(j)}, values.holeDrop, coef);
            addEdge(phipOffset() + i, pFlux);
            addEdge(phipOffset() + j, -(pFlux));
            if (wellOrientation)
                addCompensated(wellFlux[1], wellFluxCompensation[1], wellOrientation * pFlux);
        }
    };
    const auto markElectron = [&](int i, int j) {
        hasElectronContribution[static_cast<std::size_t>(i)] = true;
        hasElectronContribution[static_cast<std::size_t>(j)] = true;
    };
    const auto markHole = [&](int i, int j) {
        hasHoleContribution[static_cast<std::size_t>(i)] = true;
        hasHoleContribution[static_cast<std::size_t>(j)] = true;
    };
    const Index edgeWorkers = (!audit && !terminalWell && !substitution && !nonlocal &&
        !vectorQfMobilityEnabled_ && !elementQfCurrent && !impactIonizationEnabled_)
        ? igbtAssemblyWorkers(mobilityConfig_) : 1;
    {
        ScopedPerformanceTimer edgeTimer("dd.residual_edges");
        if (edgeWorkers > 1) {
            struct EdgeValues {
                std::array<std::pair<int, Real>, 6> values;
                std::size_t count = 0;
                std::optional<std::pair<int, int>> electron, hole;
            };
            std::vector<EdgeValues> buffered(mesh_.numEdges());
            runJacobianRanges(buffered.size(), edgeWorkers, [&](Index, Index begin, Index end) {
                for (Index id = begin; id < end; ++id) {
                    auto& out = buffered[id];
                    evaluateResidualEdge(id,
                        [&](int row, Real value) { out.values.at(out.count++) = {row, value}; },
                        [&](int i, int j) { out.electron = std::pair{i, j}; },
                        [&](int i, int j) { out.hole = std::pair{i, j}; });
                }
            }, EdgeDispatcher::JThread, activePerformanceProfiler() != nullptr,
               "igbt.residual_threads_observed");
            for (const auto& out : buffered) {
                if (out.electron) markElectron(out.electron->first, out.electron->second);
                if (out.hole) markHole(out.hole->first, out.hole->second);
                for (std::size_t index = 0; index < out.count; ++index) {
                    const auto& [row, value] = out.values[index];
                    add(row, value);
                }
            }
            incrementPerformanceCounter("igbt.parallel_residual_calls");
        } else {
            for (Index ordinal = 0; ordinal < mesh_.numEdges(); ++ordinal)
                evaluateResidualEdge(ordinal, add, markElectron, markHole);
        }
    }

    if (elementQfCurrent) {
        for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
            const Cell& cell = mesh_.getCell(cellId);
            if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3 ||
                !detail::isTransportMaterial(cellMaterials_[cellId])) {
                continue;
            }

            bool electronGradientValid = false;
            bool holeGradientValid = false;
            Real electronArea = 0.0;
            Real holeArea = 0.0;
            const Point2 electronGradient = detail::cellScalarGradient(
                mesh_, cell,
                [&](Index node) { return phinPhysical(static_cast<int>(node)); },
                electronGradientValid, electronArea);
            const Point2 holeGradient = detail::cellScalarGradient(
                mesh_, cell,
                [&](Index node) { return phipPhysical(static_cast<int>(node)); },
                holeGradientValid, holeArea);
            if (!electronGradientValid || !holeGradientValid)
                continue;

            Real averageElectronDensity = 0.0;
            Real averageHoleDensity = 0.0;
            Real mobilityDoping = 0.0;
            for (const Index node : cell.node_ids) {
                averageElectronDensity += n(static_cast<int>(node));
                averageHoleDensity += p(static_cast<int>(node));
                mobilityDoping += mobilityDopingBasis_ == MobilityDopingBasis::TotalImpurity
                    ? doping_.totalImpurity(node) : doping_.netDoping(node);
            }
            averageElectronDensity /= 3.0;
            averageHoleDensity /= 3.0;
            mobilityDoping /= 3.0;
            if (mobilityDopingBasis_ ==
                MobilityDopingBasis::CellReconstructedTotalImpurity) {
                mobilityDoping = detail::cellAverageTotalImpurity(
                    mesh_, doping_, cellId);
            }
            const Real electricField = detail::cellScalarGradient(
                mesh_, cell,
                [&](Index node) { return psi(static_cast<int>(node)); },
                electronGradientValid, electronArea).norm() * fieldFactor;
            const Real electronDrive = qfMobility
                ? electronGradient.norm() * fieldFactor : electricField;
            const Real holeDrive = qfMobility
                ? holeGradient.norm() * fieldFactor : electricField;
            const Material& material = cellMaterials_[cellId];
            const Real mun = mobility_->electronMobility(
                material, mobilityDoping, averageElectronDensity,
                averageHoleDensity, electronDrive);
            const Real mup = mobility_->holeMobility(
                material, mobilityDoping, averageElectronDensity,
                averageHoleDensity, holeDrive);
            const auto current = elementQfGradientCellCurrent(
                mesh_, cell,
                [&](Index node) { return phinPhysical(static_cast<int>(node)); },
                [&](Index node) { return phipPhysical(static_cast<int>(node)); },
                [&](Index node) { return n(static_cast<int>(node)); },
                [&](Index node) { return p(static_cast<int>(node)); },
                mun, mup, fieldFactor);
            if (!current.valid)
                continue;
            for (int local = 0; local < 3; ++local) {
                const int node = static_cast<int>(
                    cell.node_ids[static_cast<std::size_t>(local)]);
                if (mun > 0.0) {
                    { r(phinOffset() + node) +=
                        current.electronResidual[static_cast<std::size_t>(local)]; experimental::ResidualAuditScope::operation(phinOffset() + node, '+', [&]() -> Real { return current.electronResidual[static_cast<std::size_t>(local)]; }); }
                    hasElectronContribution[static_cast<std::size_t>(node)] = true;
                }
                if (mup > 0.0) {
                    { r(phipOffset() + node) +=
                        current.holeResidual[static_cast<std::size_t>(local)]; experimental::ResidualAuditScope::operation(phipOffset() + node, '+', [&]() -> Real { return current.holeResidual[static_cast<std::size_t>(local)]; }); }
                    hasHoleContribution[static_cast<std::size_t>(node)] = true;
                }
            }
        }
    }

    for (Index i = 0; i < Nidx; ++i) {
        const int ii = static_cast<int>(i);
        // Diagnostic charge-term volume splits are deliberately confined to
        // Poisson. All continuity/source and transport assembly retains the
        // production node volume.
        add(psiOffset() + ii, -constants::q * p(ii) * poissonHoleVol_[i] * chargeAreaFactor);
        const Real dopingCharge = doping_.hasDecimalNodeDoping()
            ? static_cast<Real>(-constants::arithmeticConstants<ArithmeticReal>().q *
                                doping_.netDopingForAssembly(i) * poissonDopantVol_[i] * chargeAreaFactor)
            : -constants::q * doping_.netDoping(i) * poissonDopantVol_[i] * chargeAreaFactor;
        add(psiOffset() + ii, dopingCharge);
        add(psiOffset() + ii, constants::q * n(ii) * poissonElectronVol_[i] * chargeAreaFactor);

        const Real ni = bands_.ni[i];
        if (ni <= 0.0)
            continue;

        if (recombination_.srhEnabled() || recombination_.augerEnabled()) {
            const Real R = fields.recombination(i);
            if (R != 0.0) {
                add(phinOffset() + ii, R * recombinationVol_[i] * sourceIntegralFactor);
                add(phipOffset() + ii, R * recombinationVol_[i] * sourceIntegralFactor);
                addWellSource(i, R * recombinationVol_[i] * sourceIntegralFactor);
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }

        if (recombination_.bandToBandEnabled()) {
            const Real source = bandToBandSourceIntegrals[i] * sourceIntegralFactor;
            if (source != 0.0) {
                add(phinOffset() + ii, -(source));
                add(phipOffset() + ii, -(source));
                addWellSource(i, -source);
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }

        if (nonlocal) {
            // N4 events are already physical SI integrals, unlike the local
            // source integrals above which use internal density and area.
            const Real factor=scaling_.enabled ? sourceIntegralFactor /
                (scaling_.unitSystem.concentrationM3PerInternal()*scaling_.unitSystem.areaM2PerInternal()) : 1;
            const Real electron=nonlocal->electronIntegrals_per_m_s[i]*factor;
            const Real hole=nonlocal->holeIntegrals_per_m_s[i]*factor;
            { r(phinOffset()+ii)-=electron; experimental::ResidualAuditScope::operation(phinOffset()+ii, '-', [&]() -> Real { return electron; }); }
            { r(phipOffset()+ii)-=hole; experimental::ResidualAuditScope::operation(phipOffset()+ii, '-', [&]() -> Real { return hole; }); }
            hasElectronContribution[i]=hasElectronContribution[i] || electron!=0;
            hasHoleContribution[i]=hasHoleContribution[i] || hole!=0;
        }

        if (impactIonizationCoupled_ && sgCurrentAvalanche) {
            const Real source = sgAvalancheSourceIntegrals[i] * sourceIntegralFactor;
            if (source != 0.0) {
                add(phinOffset() + ii, -(source));
                add(phipOffset() + ii, -(source));
                addWellSource(i, -source);
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        } else if (impactIonizationCoupled_) {
            const Real G = fields.avalanche(i, avalanche);
            if (G != 0.0) {
                add(phinOffset() + ii, -(G * vol_[i] * sourceIntegralFactor));
                add(phipOffset() + ii, -(G * vol_[i] * sourceIntegralFactor));
                addWellSource(i, -(G * vol_[i] * sourceIntegralFactor));
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }
    }

    if (wellContinuity) {
        const Real source = wellSource + wellSourceCompensation;
        for (std::size_t carrier = 0; carrier < wellFlux.size(); ++carrier)
            (*wellContinuity)[carrier] = wellFlux[carrier] + wellFluxCompensation[carrier] + source;
        (*wellContinuity)[2] = static_cast<Real>(
            (static_cast<ArithmeticReal>(wellFlux[1]) - wellFlux[0]) +
            (static_cast<ArithmeticReal>(wellFluxCompensation[1]) - wellFluxCompensation[0]));
        return {};
    }

    // Both continuity rows use outward particle flux. A positive excess
    // density therefore adds an outward thermionic flux for either carrier.
    // boundaryMeasure is the nodal half-edge length on the contact.  The
    // generic factor maps input velocity/concentration units onto the same
    // native line-flux units as the SG edge terms (it is one in both public
    // unit systems, but keeping the expression documents the dimensional
    // contract).
    const Real thermionicSurfaceFactor = scaling_.enabled
        ? scaling_.unitSystem.velocityMPerSPerInternal()
            * scaling_.unitSystem.concentrationM3PerInternal()
            / scaling_.unitSystem.currentDensityAM2PerInternal()
        : 1.0;
    for (const auto& [node, boundary] : bcs.thermionic) {
        const int ii = static_cast<int>(node);
        const Real measureFactor = boundary.boundaryMeasure * thermionicSurfaceFactor;
        add(phinOffset() + ii, boundary.electronVelocity
            * (n(ii) - boundary.electronEquilibriumDensity) * measureFactor);
        add(phipOffset() + ii, boundary.holeVelocity
            * (p(ii) - boundary.holeEquilibriumDensity) * measureFactor);
        hasElectronContribution[static_cast<std::size_t>(ii)] = true;
        hasHoleContribution[static_cast<std::size_t>(ii)] = true;
    }

    if (compensated) r += compensation;

    // Insulating nodes such as SiO2 (mun = mup = ni = 0) can have no
    // transport or recombination contribution in the continuity equations.
    // Pin those otherwise unconstrained quasi-Fermi unknowns to avoid zero
    // residual/Jacobian rows. Explicit boundary conditions below take
    // precedence over this internal gauge constraint.
    for (Index i = 0; i < Nidx; ++i) {
        const int ii = static_cast<int>(i);
        if (!hasElectronContribution[static_cast<std::size_t>(ii)])
            { r(phinOffset() + ii) =
                x(phinOffset() + ii)
                + electronQuasiFermiReferenceAt(i) / potentialScale; experimental::ResidualAuditScope::operation(phinOffset() + ii, '=', [&]() -> Real { return x(phinOffset() + ii)
                + electronQuasiFermiReferenceAt(i) / potentialScale; }); }
        if (!hasHoleContribution[static_cast<std::size_t>(ii)])
            { r(phipOffset() + ii) =
                x(phipOffset() + ii)
                + holeQuasiFermiReferenceAt(i) / potentialScale; experimental::ResidualAuditScope::operation(phipOffset() + ii, '=', [&]() -> Real { return x(phipOffset() + ii)
                + holeQuasiFermiReferenceAt(i) / potentialScale; }); }
    }

    for (int i = 0; i < N; ++i)
        { r(psiOffset() + i) -= fixedInterfaceChargeRhs_(i); experimental::ResidualAuditScope::operation(psiOffset() + i, '-', [&]() -> Real { return fixedInterfaceChargeRhs_(i); }); }

    if (scaling_.enabled) {
        const Real poissonScale =
            scaling_.permittivityReference_F_per_m * scaling_.V0;
        const Real continuityScale = scaling_.C0 * scaling_.D0;
        for (int i = 0; i < N; ++i) {
            { r(psiOffset() + i) /= poissonScale; experimental::ResidualAuditScope::operation(psiOffset() + i, '/', [&]() -> Real { return poissonScale; }); }
            { r(phinOffset() + i) /= continuityScale; experimental::ResidualAuditScope::operation(phinOffset() + i, '/', [&]() -> Real { return continuityScale; }); }
            { r(phipOffset() + i) /= continuityScale; experimental::ResidualAuditScope::operation(phipOffset() + i, '/', [&]() -> Real { return continuityScale; }); }
        }
    }

    if (scaling_.enabled) {
        for (Index i = 0; i < Nidx; ++i) {
            const int ii = static_cast<int>(i);
            if (!hasElectronContribution[static_cast<std::size_t>(ii)])
                { r(phinOffset() + ii) =
                    x(phinOffset() + ii)
                    + electronQuasiFermiReferenceAt(i) / potentialScale; experimental::ResidualAuditScope::operation(phinOffset() + ii, '=', [&]() -> Real { return x(phinOffset() + ii)
                    + electronQuasiFermiReferenceAt(i) / potentialScale; }); }
            if (!hasHoleContribution[static_cast<std::size_t>(ii)])
                { r(phipOffset() + ii) =
                    x(phipOffset() + ii)
                    + holeQuasiFermiReferenceAt(i) / potentialScale; experimental::ResidualAuditScope::operation(phipOffset() + ii, '=', [&]() -> Real { return x(phipOffset() + ii)
                    + holeQuasiFermiReferenceAt(i) / potentialScale; }); }
        }
    }

    // Boundary-condition maps are independent so multi-terminal MOS callers can
    // pin electrostatic potential, electron quasi-Fermi potential, and hole
    // quasi-Fermi potential on the source/drain/body nodes selected by contact
    // name without relying on contact order.

    if (extendedPoissonResidual_) {
        if (usesFermiDirac_ || electronQuantumPotentialConfig_.enabled ||
            (electronQuantumPotential_V_.size() && !electronQuantumPotential_V_.isZero(0.0)) ||
            substitution != nullptr || !bcs.thermionic.empty())
            throw std::runtime_error("Extended Poisson residual requires classical Boltzmann carriers without quantum potential, feedback substitutions, or thermionic contacts");
        const auto pr=poisson_precision::evaluate(poissonArithmeticModel(x,bcs));
        for(int i=0;i<N;++i)r(i)=static_cast<Real>(pr[i]);
    }

    for (const auto& [node, value] : bcs.psi)
        { r(psiOffset() + static_cast<int>(node)) = x(psiOffset() + static_cast<int>(node)) - value; experimental::ResidualAuditScope::operation(psiOffset() + static_cast<int>(node), '=', [&]() -> Real { return x(psiOffset() + static_cast<int>(node)) - value; }); }
    for (const auto& [node, value] : bcs.phin)
        { r(phinOffset() + static_cast<int>(node)) =
            x(phinOffset() + static_cast<int>(node))
            - (value - electronQuasiFermiReferenceAt(node) / potentialScale); experimental::ResidualAuditScope::operation(phinOffset() + static_cast<int>(node), '=', [&]() -> Real { return x(phinOffset() + static_cast<int>(node))
            - (value - electronQuasiFermiReferenceAt(node) / potentialScale); }); }
    for (const auto& [node, value] : bcs.phip)
        { r(phipOffset() + static_cast<int>(node)) =
            x(phipOffset() + static_cast<int>(node))
            - (value - holeQuasiFermiReferenceAt(node) / potentialScale); experimental::ResidualAuditScope::operation(phipOffset() + static_cast<int>(node), '=', [&]() -> Real { return x(phipOffset() + static_cast<int>(node))
            - (value - holeQuasiFermiReferenceAt(node) / potentialScale); }); }

    if (usesLegacyPopulationState()) {
        // Fix the ohmic densities at the same prescribed potential and QFs.
        // Keep the original voltage-scaled row units without subtracting
        // nearly equal reconstructed quasi-Fermi values at the contacts.
        const Real vtScaled = Vt_ / potentialScale;
        for (const auto& [node, value] : bcs.phin) {
            const Real target = legacyPopulationContactTarget(node, value, bcs, true);
            r(phinOffset() + node) = -vtScaled *
                ((n(node) - target) / populationDensityEtaSlope(target, bands_.Nc[node], carrierStatisticsModel_));
        }
        for (const auto& [node, value] : bcs.phip) {
            const Real target = legacyPopulationContactTarget(node, value, bcs, false);
            r(phipOffset() + node) = vtScaled *
                ((p(node) - target) / populationDensityEtaSlope(target, bands_.Nv[node], carrierStatisticsModel_));
        }
    }

    experimental::ResidualAuditScope::end(r);
    return r;
}

poisson_precision::Model CoupledDDAssembler::poissonArithmeticModel(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs) const
{
    const int N=static_cast<int>(mesh_.numNodes());
    if(x.size()!=3*N || !x.allFinite())
        throw std::invalid_argument("Poisson arithmetic export requires finite three-block coordinates");
    if(usesFermiDirac_ || electronQuantumPotentialConfig_.enabled ||
       (electronQuantumPotential_V_.size() && !electronQuantumPotential_V_.isZero(0.0)) ||
       !bcs.thermionic.empty() || splitDDEnabled_)
        throw std::invalid_argument("Poisson arithmetic export requires classical Boltzmann coordinates without split transport, quantum or thermionic contacts");
    const Real potentialScale=scaling_.enabled?scaling_.V0:1.;
    const Real chargeAreaFactor=scaling_.enabled?scaling_.chargeAreaFactor:1.;
    const auto n=electronDensity(x),p=holeDensity(x);
    poisson_precision::Model model;model.nodes.reserve(N);
    for(int i=0;i<N;++i)model.nodes.push_back({x(i)*potentialScale,n(i),p(i),x(i),x(N+i),x(2*N+i),potentialScale,
        electronQuasiFermiReferenceAt(i),holeQuasiFermiReferenceAt(i),bands_.niElectron[i],bands_.niHole[i],Vt_,
        doping_.netDoping(i),poissonElectronVol_[i],poissonHoleVol_[i],poissonDopantVol_[i],constants::q,
        chargeAreaFactor,scaling_.enabled?scaling_.permittivityReference_F_per_m*scaling_.V0:1.,fixedInterfaceChargeRhs_(i)});
    model.edges.reserve(mesh_.numEdges());
    for(Index e=0;e<mesh_.numEdges();++e) {
        const auto& edge=mesh_.getEdge(e);if(edge.length<1e-30)continue;
        model.edges.push_back({static_cast<int>(edge.n0),static_cast<int>(edge.n1),edgeAssemblyKernels_[e].poissonCoupling});
    }
    for(const auto& [node,value]:bcs.psi)model.dirichlet.emplace_back(static_cast<int>(node),value);
    return model;
}

Real CoupledDDAssembler::separateSgBandArgument(
    Index i, Index j, Real psi0, Real psi1, bool electron) const
{
    const auto& bands = *impactIonizationConfig_.sgBandOffsets;
    return sgFlux(electron ? CarrierType::Electron : CarrierType::Hole)
        .bandArgument({psi0, psi1}, bands[i], bands[j]);
}

Real CoupledDDAssembler::legacyPopulationContinuityFlux(
    Index i, Index j, Real psi0, Real psi1, Real population0, Real population1,
    Real coefficient, bool electron) const
{
    const auto sg = sgFlux(electron ? CarrierType::Electron : CarrierType::Hole);
    if (impactIonizationConfig_.sgBandOffsets) {
        const Real argument = separateSgBandArgument(i, j, psi0, psi1, electron);
        return sg.populationFromDrift({population0, population1}, {argument, 0.0}, coefficient);
    }
    return sg.population({population0, population1}, {bands_.ni[i], bands_.ni[j]}, psi1 - psi0, coefficient);
}

SparseMatrixd CoupledDDAssembler::finiteDifferenceJacobian(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    Real relativeStep) const
{
    if (relativeStep <= 0.0)
        throw std::invalid_argument(
            "CoupledDDAssembler::finiteDifferenceJacobian: relativeStep must be positive.");

    const int M = x.size();
    const VectorXd r0 = residual(x, bcs);
    std::vector<Eigen::Triplet<double>> triplets;
    // Heuristic: for a 2-D mesh with M = 3*N unknowns and sparse connectivity
    // (average ~6-7 neighbours per node), the Jacobian has O(N * 7 * 9) ~= 63*N
    // non-zeros.  Reserving M * 7 avoids the M^2 allocation that would OOM for
    // any realistically-sized mesh while still keeping reallocations rare.
    triplets.reserve(static_cast<std::size_t>(M) * 7);

    // Minimum absolute perturbation to prevent h == 0 when x(col) == 0.
    constexpr Real minAbsStep = 1.0e-15;

    for (int col = 0; col < M; ++col) {
        const Real h = std::max(relativeStep * std::max(1.0, std::abs(x(col))), minAbsStep);
        VectorXd xp = x;
        xp(col) += h;
        const VectorXd rp = residual(xp, bcs);
        const VectorXd dr = (rp - r0) / h;
        for (int row = 0; row < M; ++row) {
            if (dr(row) != 0.0)
                triplets.emplace_back(row, col, dr(row));
        }
    }

    SparseMatrixd J(M, M);
    J.setFromTriplets(triplets.begin(), triplets.end());
    return J;
}

std::string CoupledDDAssembler::impactIonizationConfigurationFingerprint() const
{
    const auto base=bvProcessConfigurationFingerprint(mobilityConfig_, impactIonizationConfig_);
    return scaling_.coupledOperator=="legacy" ? base : base+";coupled_operator="+scaling_.coupledOperator+";statistics="+carrierStatistics_.model;
}

std::string CoupledDDAssembler::impactIonizationActiveBranchFingerprint(
    const VectorXd& x) const
{
    ScopedPerformanceTimer timer("dd.active_branch_fingerprint");
    incrementPerformanceCounter("dd.active_branch_fingerprint_calls");
    if (hasCachedActiveBranchFingerprint_ &&
        cachedActiveBranchFingerprintState_.size() == x.size() &&
        (cachedActiveBranchFingerprintState_.array() == x.array()).all()) {
        incrementPerformanceCounter(
            "dd.active_branch_fingerprint_cache_hits");
        return cachedActiveBranchFingerprint_;
    }
    incrementPerformanceCounter("dd.active_branch_fingerprint_cache_misses");
    const CoupledDDState state = unpack(x);
    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;

    DDSolution solution;
    solution.psi = state.psi * potentialScale;
    solution.phin = state.phin * potentialScale;
    solution.phip = state.phip * potentialScale;
    for (Index i=0;i<mesh_.numNodes();++i) {
        solution.phin[i]=referencedValueRelativeTo(electronQuasiFermiReferenceAt(i),solution.phin[i],0.);
        solution.phip[i]=referencedValueRelativeTo(holeQuasiFermiReferenceAt(i),solution.phip[i],0.);
    }
    solution.n = electronDensity(x);
    solution.p = holeDensity(x);

    const BVProcessProbeResult probe = evaluateBVProcessProbe(
        mesh_,
        doping_,
        solution,
        mobilityConfig_,
        impactIonizationConfig_,
        bandgapNarrowingConfig_,
        matdb_,
        Vt_ * constants::q / constants::kb,
        scaling_.enabled ? scaling_.fieldFromCoordinateDeltaFactor : 1.0);

    std::string canonical = probe.configurationFingerprint;
    for (const BVProcessProbeRecord& record : probe.records) {
        canonical.push_back('|');
        canonical += record.activeBranchFingerprint;
    }
    cachedActiveBranchFingerprintState_ = x;
    cachedActiveBranchFingerprint_ = fnv1a64(canonical);
    hasCachedActiveBranchFingerprint_ = true;
    return cachedActiveBranchFingerprint_;
}

} // namespace vela
