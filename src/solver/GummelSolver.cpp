#include "vela/solver/GummelSolver.h"
#include "vela/post/BoxCurrentProjection.h"
#include "vela/discretization/ScharfetterGummel.h"
#include "vela/boundary/BoundaryCondition.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/core/RuntimeLog.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/equation/ChargeAssembly.h"
#include "vela/equation/EdgeAvalanche.h"
#include "vela/equation/BandToBandSource.h"
#include "vela/equation/NodeBandData.h"
#include "vela/equation/CoupledDDAssembler.h"
#include "vela/equation/DDAssembler.h"
#include "vela/solver/LinearSolver.h"
#include "vela/physics/CarrierStatistics.h"
#include "vela/io/VTKWriter.h"
#include "vela/io/VtuWriter.h"
#include "vela/io/RegionalFields.h"
#include "vela/post/RegionalAvalanche.h"
#include "vela/post/ContactCurrent.h"
#include "vela/post/ElectricFieldDiagnostics.h"
#include "vela/post/PathIonizationIntegral.h"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <limits>
#include <optional>

namespace vela {



// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

namespace {

void parseImpactIonizationDrivingForceInterpolation(
    const nlohmann::json& value,
    const UnitScalingConfig& scaling,
    ImpactIonizationModelConfig& config,
    const char* context)
{
    if (!value.contains("driving_force_interpolation"))
        return;

    const auto& interpolation = value.at("driving_force_interpolation");
    if (interpolation.is_string()) {
        config.drivingForceInterpolation = interpolation.get<std::string>();
        return;
    }
    if (!interpolation.is_object()) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.driving_force_interpolation must be a string or object.");
    }

    config.drivingForceInterpolation = interpolation.value(
        "mode", config.drivingForceInterpolation);
    if (interpolation.contains("electron_ref_density_m3")) {
        config.electronDrivingForceRefDensity = scaling.concentrationToInternal(
            interpolation.at("electron_ref_density_m3").get<Real>());
    }
    if (interpolation.contains("hole_ref_density_m3")) {
        config.holeDrivingForceRefDensity = scaling.concentrationToInternal(
            interpolation.at("hole_ref_density_m3").get<Real>());
    }
}

Real ohmicContactNetDoping(const DopingModel& doping,
                           const Contact& contact,
                           Index nodeId)
{
    const Real local = doping.netDoping(nodeId);
    if (contact.node_ids.empty())
        return local;

    Real sum = 0.0;
    for (Index nid : contact.node_ids)
        sum += doping.netDoping(nid);
    const Real mean = sum / static_cast<Real>(contact.node_ids.size());

    // Imported compensated/tie nodes can have a flipped node-owned sign at one
    // contact endpoint. Preserve local values when polarity matches, but align
    // opposite-sign outliers with the contact-local mean for Ohmic BC setup.
    if (mean == 0.0 || local == 0.0)
        return mean != 0.0 ? mean : local;
    if ((local > 0.0 && mean > 0.0) || (local < 0.0 && mean < 0.0))
        return local;
    return mean;
}

Real maxRelativePermittivityAcrossRegions(const DeviceMesh& mesh,
                                          const MaterialDatabase& matdb,
                                          Real temperature_K)
{
    Real maxEpsr = 0.0;
    for (const Region& region : mesh.regions()) {
        const Material& material = matdb.getMaterial(region.material, temperature_K);
        maxEpsr = std::max(maxEpsr, material.eps_r);
    }
    return std::max(maxEpsr, 1.0);
}

} // anonymous namespace


GummelConfig gummelConfigFromJson(const nlohmann::json& json, UnitScalingConfig scaling)
{
    if (json.contains("region_physics"))
        throw std::invalid_argument("region_physics requires Newton");
    GummelConfig cfg;
    cfg.inputScaling = scaling;
    cfg.maxIter = json.value("max_iter", cfg.maxIter);
    cfg.reltol = json.value("reltol", cfg.reltol);
    cfg.abstol = json.value("abstol", cfg.abstol);
    cfg.carrierConvergenceNorm = json.value(
        "gummel_carrier_convergence_norm", cfg.carrierConvergenceNorm);
    if (cfg.carrierConvergenceNorm != "l2" &&
        cfg.carrierConvergenceNorm != "componentwise") {
        throw std::invalid_argument(
            "gummelConfigFromJson: gummel_carrier_convergence_norm must be "
            "'l2' or 'componentwise'.");
    }
    cfg.temperature_K = json.value("temperature_K", cfg.temperature_K);
    if (json.contains("carrier_statistics")) {
        const auto& statistics = json.at("carrier_statistics");
        if (statistics.is_object()) {
            const auto formulation = statistics.value("sg_formulation", "auto");
            if (formulation != "auto" && formulation != "generalized_einstein")
                throw std::invalid_argument("Gummel supports only generalized-Einstein SG.");
        }
        if (statistics.is_string())
            cfg.carrierStatistics.model = statistics.get<std::string>();
        else if (statistics.is_object()) {
            cfg.carrierStatistics.model = statistics.value("model", cfg.carrierStatistics.model);
            cfg.carrierStatistics.transport = statistics.value("transport", cfg.carrierStatistics.transport);
        }
        else
            throw std::invalid_argument(
                "gummelConfigFromJson: carrier_statistics must be a string or object.");
    }
    if (json.contains("statistics"))
        cfg.carrierStatistics.model = json.at("statistics").get<std::string>();
    cfg.dampingPsi = json.value("damping_psi", cfg.dampingPsi);
    cfg.equilibriumQuasiFermiLock = json.value(
        "equilibrium_quasi_fermi_lock", cfg.equilibriumQuasiFermiLock);
    if (json.contains("taun") && json.contains("tau_n_s"))
        throw std::invalid_argument("Specify only one of taun and tau_n_s");
    cfg.taun = json.value("tau_n_s", json.value("taun", cfg.taun));
    if (json.contains("taup") && json.contains("tau_p_s"))
        throw std::invalid_argument("Specify only one of taup and tau_p_s");
    cfg.taup = json.value("tau_p_s", json.value("taup", cfg.taup));
    if (json.contains("srh_doping_dependence")) {
        cfg.srhDopingDependence = srhDopingDependenceConfigFromJson(
            json.at("srh_doping_dependence"), scaling);
    }
    cfg.srhDopingDependence.temperature_K = cfg.temperature_K;
    // The compiled Auger defaults are SI literals; express them in the active
    // internal unit before applying any deck override, which is already
    // written in internal units.
    cfg.augerCn = scaling.unitSystem().m6PerSToInternalAugerCoefficient(cfg.augerCn);
    cfg.augerCp = scaling.unitSystem().m6PerSToInternalAugerCoefficient(cfg.augerCp);
    cfg.augerCn = scaling.augerCoefficientToInternal(
        json.value("auger_cn_m6_per_s", cfg.augerCn));
    cfg.augerCp = scaling.augerCoefficientToInternal(
        json.value("auger_cp_m6_per_s", cfg.augerCp));
    cfg.augerWithGeneration = json.value("auger_with_generation", cfg.augerWithGeneration);
    cfg.augerExcessProduct = json.value(
        "auger_excess_product", cfg.augerExcessProduct);
    cfg.recombinationVolumePolicy = json.value("recombination_volume_policy", cfg.recombinationVolumePolicy);
    if (cfg.recombinationVolumePolicy != "legacy_node" &&
        cfg.recombinationVolumePolicy != "material_local_mixed_voronoi" &&
        cfg.recombinationVolumePolicy != "material_local_circumcentric" &&
        cfg.recombinationVolumePolicy != "material_local_box")
        throw std::invalid_argument("Unsupported recombination_volume_policy");
    if (json.contains("recombination_materials"))
        cfg.recombinationMaterials=json.at("recombination_materials").get<std::vector<std::string>>();
    if (json.contains("auger_density_dependence"))
        cfg.augerDensityDependence = augerDensityDependenceConfigFromJson(
            json.at("auger_density_dependence"), scaling);
    cfg.carrierFloor = json.value("carrier_floor_m3", cfg.carrierFloor);
    if (json.contains("mobility"))
        cfg.mobility = mobilityModelConfigFromJson(json.at("mobility"), scaling);
    if (json.contains("bandgap_narrowing")) {
        const auto& value = json.at("bandgap_narrowing");
        if (value.is_string()) {
            cfg.bandgapNarrowing =
                bandgapNarrowingConfig(value.get<std::string>(), scaling);
        } else if (value.is_object()) {
            cfg.bandgapNarrowing = bandgapNarrowingConfig(
                value.value("model", cfg.bandgapNarrowing.model), scaling);
            if (value.contains("reference_doping_m3")) {
                cfg.bandgapNarrowing.referenceDoping = scaling.concentrationToInternal(
                    value.at("reference_doping_m3").get<Real>());
            }
            cfg.bandgapNarrowing.coefficient = value.value(
                "coefficient_eV", cfg.bandgapNarrowing.coefficient);
            cfg.bandgapNarrowing.smoothing = value.value(
                "smoothing", cfg.bandgapNarrowing.smoothing);
            cfg.bandgapNarrowing.offset = value.value(
                "offset_eV", cfg.bandgapNarrowing.offset);
            cfg.bandgapNarrowing.fermiStatisticsCorrection = value.value(
                "fermi_statistics_correction",
                cfg.bandgapNarrowing.fermiStatisticsCorrection);
            if (value.contains("sentaurus_sg_affinity_eV"))
                throw std::invalid_argument("Separate SG bands require the coupled Newton solver.");
            cfg.bandgapNarrowing.equalNiFluxEvaluation = value.value(
                "equal_ni_flux_evaluation",
                cfg.bandgapNarrowing.equalNiFluxEvaluation);
        } else {
            throw std::invalid_argument(
                "gummelConfigFromJson: bandgap_narrowing must be a string or object.");
        }
    }

    if (json.contains("recombination")) {
        const auto& value = json.at("recombination");
        if (value.is_array())
            cfg.recombination = value.get<std::vector<std::string>>();
        else if (value.is_string())
            cfg.recombination = {value.get<std::string>()};
        else
            throw std::invalid_argument(
                "gummelConfigFromJson: recombination must be a string or string array.");
    }
    if (json.contains("band_to_band")) {
        cfg.bandToBand = bandToBandTunnelingConfigFromJson(
            json.at("band_to_band"), "gummelConfigFromJson");
    }


    if (json.contains("impact_ionization")) {
        const auto& value = json.at("impact_ionization");
        if (value.is_string()) {
            cfg.impactIonization = impactIonizationModelConfig(
                value.get<std::string>(), scaling);
            cfg.impactIonization.temperature_K = cfg.temperature_K;
        } else if (value.is_object()) {
            cfg.impactIonization = impactIonizationModelConfig(
                value.value("model", cfg.impactIonization.model), scaling);
            cfg.impactIonization.couplingMode = value.value(
                "coupling_mode", cfg.impactIonization.couplingMode);
            cfg.impactIonization.parameterSet = value.value(
                "parameter_set", cfg.impactIonization.parameterSet);
            cfg.impactIonization.drivingForce = value.value(
                "driving_force", cfg.impactIonization.drivingForce);
            cfg.impactIonization.generation = value.value(
                "generation", cfg.impactIonization.generation);
            cfg.impactIonization.currentApproximation = value.value(
                "current_approximation", cfg.impactIonization.currentApproximation);
            if (value.contains("sg_vertex_reference_length_um"))
                cfg.impactIonization.sgVertexReferenceLengthUm = value.at("sg_vertex_reference_length_um").get<Real>();
            if (value.contains("sg_bernoulli_reference_density_cm3")) {
                const auto& reference = value.at("sg_bernoulli_reference_density_cm3");
                if (reference == "material_ni")
                    cfg.impactIonization.sgBernoulliUseMaterialNi = true;
                else
                    cfg.impactIonization.sgBernoulliReferenceDensityCm3 = reference.get<Real>();
            }
            cfg.impactIonization.currentMagnitudeMode = value.value(
                "current_magnitude_mode", cfg.impactIonization.currentMagnitudeMode);
            cfg.impactIonization.eparallelFieldRecovery = value.value(
                "eparallel_field_recovery", cfg.impactIonization.eparallelFieldRecovery);
            cfg.impactIonization.cellReconstructedMidpointDensity = value.value(
                "cell_reconstructed_midpoint_density",
                cfg.impactIonization.cellReconstructedMidpointDensity);
            cfg.impactIonization.quasiFermiGradientDiscretization = value.value(
                "quasi_fermi_gradient_discretization",
                cfg.impactIonization.quasiFermiGradientDiscretization);
            cfg.impactIonization.contactElectricFieldFallback = value.value(
                "contact_electric_field_fallback",
                cfg.impactIonization.contactElectricFieldFallback);
            cfg.impactIonization.ialmobBoundaryFieldProjection = value.value(
                "ialmob_boundary_field_projection",
                cfg.impactIonization.ialmobBoundaryFieldProjection);
            cfg.impactIonization.contactElectricFieldFallbackScope = value.value(
                "contact_electric_field_fallback_scope",
                cfg.impactIonization.contactElectricFieldFallbackScope);
            cfg.impactIonization.contactElectricFieldFallbackMode = value.value(
                "contact_electric_field_fallback_mode",
                cfg.impactIonization.contactElectricFieldFallbackMode);
            parseImpactIonizationDrivingForceInterpolation(
                value, scaling, cfg.impactIonization, "gummelConfigFromJson");
            cfg.impactIonization.sourceGeometryScale = value.value(
                "source_geometry_scale", cfg.impactIonization.sourceGeometryScale);
            cfg.impactIonization.sourceVolumePolicy = value.value(
                "source_volume_policy", cfg.impactIonization.sourceVolumePolicy);
            cfg.impactIonization.sourceVolumeFactor = value.value(
                "source_volume_factor", cfg.impactIonization.sourceVolumeFactor);
            cfg.impactIonization.sourceMappingMode = value.value(
                "source_mapping_mode", cfg.impactIonization.sourceMappingMode);
            cfg.impactIonization.sourceJacobianMode = value.value(
                "source_jacobian", cfg.impactIonization.sourceJacobianMode);
            cfg.impactIonization.edgeSourcePartition = value.value(
                "edge_source_partition", cfg.impactIonization.edgeSourcePartition);
            cfg.impactIonization.quasiFermiCarrierTruncation = value.value(
                "quasi_fermi_carrier_truncation",
                cfg.impactIonization.quasiFermiCarrierTruncation);
            cfg.impactIonization.quasiFermiCarrierTruncation = value.value(
                "quasi_fermi_carrier_trucation",
                cfg.impactIonization.quasiFermiCarrierTruncation);
            cfg.impactIonization.minimumField = scaling.electricFieldToInternal(value.value(
                "minimum_field_V_m", cfg.impactIonization.minimumField));
            cfg.impactIonization.debugRawVanOverstraeten = value.value(
                "debug_raw_vanoverstraeten",
                cfg.impactIonization.debugRawVanOverstraeten);
            cfg.impactIonization.aScale = value.value(
                "A_scale", cfg.impactIonization.aScale);
            cfg.impactIonization.bScale = value.value(
                "B_scale", cfg.impactIonization.bScale);
            if (value.contains("electron_A_m_inv")) {
                cfg.impactIonization.electronA = scaling.inverseLengthToInternal(
                    value.at("electron_A_m_inv").get<Real>());
            }
            if (value.contains("electron_B_V_m")) {
                cfg.impactIonization.electronB = scaling.electricFieldToInternal(
                    value.at("electron_B_V_m").get<Real>());
            }
            if (value.contains("hole_A_m_inv")) {
                cfg.impactIonization.holeA = scaling.inverseLengthToInternal(
                    value.at("hole_A_m_inv").get<Real>());
            }
            if (value.contains("hole_B_V_m")) {
                cfg.impactIonization.holeB = scaling.electricFieldToInternal(
                    value.at("hole_B_V_m").get<Real>());
            }
            if (value.contains("electron_a_low_m_inv")) {
                cfg.impactIonization.electronALow = scaling.inverseLengthToInternal(
                    value.at("electron_a_low_m_inv").get<Real>());
            }
            if (value.contains("electron_a_high_m_inv")) {
                cfg.impactIonization.electronAHigh = scaling.inverseLengthToInternal(
                    value.at("electron_a_high_m_inv").get<Real>());
            }
            if (value.contains("electron_b_low_V_m")) {
                cfg.impactIonization.electronBLow = scaling.electricFieldToInternal(
                    value.at("electron_b_low_V_m").get<Real>());
            }
            if (value.contains("electron_b_high_V_m")) {
                cfg.impactIonization.electronBHigh = scaling.electricFieldToInternal(
                    value.at("electron_b_high_V_m").get<Real>());
            }
            if (value.contains("hole_a_low_m_inv")) {
                cfg.impactIonization.holeALow = scaling.inverseLengthToInternal(
                    value.at("hole_a_low_m_inv").get<Real>());
            }
            if (value.contains("hole_a_high_m_inv")) {
                cfg.impactIonization.holeAHigh = scaling.inverseLengthToInternal(
                    value.at("hole_a_high_m_inv").get<Real>());
            }
            if (value.contains("hole_b_low_V_m")) {
                cfg.impactIonization.holeBLow = scaling.electricFieldToInternal(
                    value.at("hole_b_low_V_m").get<Real>());
            }
            if (value.contains("hole_b_high_V_m")) {
                cfg.impactIonization.holeBHigh = scaling.electricFieldToInternal(
                    value.at("hole_b_high_V_m").get<Real>());
            }
            if (value.contains("switch_field_V_m")) {
                cfg.impactIonization.switchField = scaling.electricFieldToInternal(
                    value.at("switch_field_V_m").get<Real>());
            }
            cfg.impactIonization.phononEnergy = value.value(
                "phonon_energy_eV", cfg.impactIonization.phononEnergy);
            cfg.impactIonization.referenceTemperature_K = value.value(
                "reference_temperature_K", cfg.impactIonization.referenceTemperature_K);
            cfg.impactIonization.temperature_K = value.value(
                "temperature_K", cfg.temperature_K);
            cfg.impactIonization.carrierVelocity = value.value(
                "carrier_velocity_m_s", cfg.impactIonization.carrierVelocity);
        } else {
            throw std::invalid_argument(
                "gummelConfigFromJson: impact_ionization must be a string or object.");
        }
    }
    const auto contactField = gradQfContactFieldFromString(
        json.value("grad_qf_contact_field", std::string{"electric_field"}));
    cfg.mobility.gradQfContactField = contactField;
    cfg.impactIonization.gradQfContactField = contactField;
    detail::validateImpactIonizationDrivingForce(cfg.impactIonization, "gummelConfigFromJson");
    (void)BandToBandTunnelingModel(cfg.bandToBand);

    if (!std::isfinite(cfg.temperature_K) || cfg.temperature_K <= 0.0)
        throw std::invalid_argument("gummelConfigFromJson: temperature_K must be positive.");
    (void)usesFermiDirac(cfg.carrierStatistics);
    if (cfg.carrierFloor < 0.0 || !std::isfinite(cfg.carrierFloor))
        throw std::invalid_argument(
            "gummelConfigFromJson: carrier_floor_m3 must be non-negative and finite.");
    if (cfg.augerExcessProduct != "generalized_fermi" &&
        cfg.augerExcessProduct != "classical_np") {
        throw std::invalid_argument(
            "gummelConfigFromJson: auger_excess_product must be "
            "'generalized_fermi' or 'classical_np'.");
    }

    return cfg;
}

// ---------------------------------------------------------------------------
// runGummel
// ---------------------------------------------------------------------------

namespace {

DDSolution runGummelImpl(const DeviceMesh&                          mesh,
                         const MaterialDatabase&                     matdb,
                         const DopingModel&                          doping,
                         const std::unordered_map<std::string, Real>& contactBiases,
                         const ContactSpecsMap&                       contactSpecs,
                         const GummelConfig&                          cfg,
                         const DDSolution*                           initialGuess,
                         std::vector<RegionFixedChargeSpec>           fixedCharges,
                         std::vector<InterfaceSheetChargeSpec>        sheetCharges)
{
    const Index  N   = mesh.numNodes();
    const double Vt  = thermalVoltageForInputs(cfg.temperature_K, cfg.unitScalingRefs);

    // Per-node effective ni, including optional bandgap narrowing.
    std::vector<double> ni_v = detail::buildValidatedEffectiveNodeNi(
        "runGummel", mesh, matdb, doping, cfg.bandgapNarrowing, Vt);
    const auto intrinsicReference = detail::buildNodeIntrinsicReference(mesh,matdb,cfg.temperature_K);
    const auto niElectron = detail::carrierReferencePrefactor(ni_v,intrinsicReference,Vt,true);
    const auto niHole = detail::carrierReferencePrefactor(ni_v,intrinsicReference,Vt,false);
    const std::vector<Real> Nc = detail::buildNodeDensityOfStates(
        mesh, matdb, cfg.temperature_K, true);
    const std::vector<Real> Nv = detail::buildNodeDensityOfStates(
        mesh, matdb, cfg.temperature_K, false);
    if (usesFermiDirac(cfg.carrierStatistics)) {
        for (Index node = 0; node < N; ++node) {
            if (ni_v[node] > 0.0 && (!(Nc[node] > 0.0) || !(Nv[node] > 0.0))) {
                throw std::invalid_argument(
                    "runGummel: Fermi-Dirac statistics require Nc_m3 and Nv_m3 "
                    "for every transport node.");
            }
        }
    }

    const bool useScaledUnknowns = cfg.inputScaling.isUnitScaling();
    DDScalingSpec ddScaling;
    ddScaling.poissonChargeVolumePolicy = cfg.poissonChargeVolumePolicy;
    ddScaling.poissonPerCellPermittivity = cfg.poissonPerCellPermittivity;
    if (useScaledUnknowns) {
        const Real epsRef = constants::eps0 *
            maxRelativePermittivityAcrossRegions(mesh, matdb, cfg.temperature_K);
        const Real niFloor = std::max(*std::max_element(ni_v.begin(), ni_v.end()), 1.0);
        const UnitScalingSystem::AutoInputs autoInputs = UnitScalingSystem::autoInputsFrom(
            mesh, doping, matdb, niFloor);
        const UnitScalingSystem scalingSystem = UnitScalingSystem::fromInputs(
            cfg.temperature_K, epsRef, autoInputs, cfg.unitScalingRefs, cfg.inputScaling.unitSystem());

        ddScaling.enabled = true;
        ddScaling.V0 = scalingSystem.V0();
        ddScaling.C0 = scalingSystem.C0();
        ddScaling.mu0 = scalingSystem.mu0();
        ddScaling.D0 = scalingSystem.D0();
        ddScaling.L0 = scalingSystem.L0();
        ddScaling.permittivityReference_F_per_m = epsRef;
        ddScaling.unitSystem = cfg.inputScaling.unitSystem();
        ddScaling.chargeAreaFactor = cfg.inputScaling.unitSystem().chargeAreaFactor();
        ddScaling.chargeLineFactor = cfg.inputScaling.unitSystem().chargeLineFactor();
        ddScaling.fieldFromCoordinateDeltaFactor = cfg.inputScaling.unitSystem().fieldFromCoordinateDeltaFactor();
        ddScaling.currentDensityLineIntegralFactor =
            cfg.inputScaling.unitSystem().currentDensityAM2PerInternal() *
            cfg.inputScaling.unitSystem().lengthMPerInternal();
    }

    // Look up a contact-region material for Schottky barrier helpers.
    auto contactMaterial = [&](const Contact& contact) -> std::optional<Material> {
        if (contact.region_id < mesh.numRegions()) {
            const Region& region = mesh.getRegion(contact.region_id);
            if (matdb.hasMaterial(region.material))
                return matdb.getMaterial(region.material, cfg.temperature_K);
        }
        // Fallback: pick any cell that contains a contact node.
        for (Index c = 0; c < mesh.numCells(); ++c) {
            const Cell& cell = mesh.getCell(c);
            for (Index nid : cell.node_ids) {
                for (Index cnid : contact.node_ids) {
                    if (nid == cnid) {
                        const Region& region = mesh.getRegion(cell.region_id);
                        if (matdb.hasMaterial(region.material))
                            return matdb.getMaterial(region.material, cfg.temperature_K);
                    }
                }
            }
        }
        return std::nullopt;
    };

    // ------------------------------------------------------------------
    // Build contact Dirichlet BCs
    // ------------------------------------------------------------------
    //   Ohmic (default):
    //     psi_contact  = V_bias + Vt * ln(n_eq / ni)
    //     n_contact    = n_eq
    //     p_contact    = ni^2 / n_eq
    //     phin = phip  = V_bias
    //   Metal gate:
    //     psi_contact = effective electrostatic gate potential
    //     no carrier-density or quasi-Fermi Dirichlet rows
    //   Schottky (prototype Dirichlet barrier):
    //     ContactState from computeSchottkyContactState()
    // ------------------------------------------------------------------
    std::unordered_map<Index, Real> psiBC;
    std::unordered_map<Index, Real> nBC;
    std::unordered_map<Index, Real> pBC;
    std::unordered_map<Index, Real> phinBC;
    std::unordered_map<Index, Real> phipBC;

    for (Index c = 0; c < mesh.numContacts(); ++c) {
        const Contact& contact = mesh.getContact(c);
        auto it = contactBiases.find(contact.name);
        if (it == contactBiases.end()) continue;
        const double Vbias = it->second;

        auto specIt = contactSpecs.find(contact.name);
        const ContactBoundarySpec* spec =
            (specIt != contactSpecs.end()) ? &specIt->second : nullptr;
        const bool isSchottky =
            spec != nullptr && spec->type == ContactType::Schottky;
        const bool isMetalGate =
            spec != nullptr && spec->type == ContactType::MetalGate;

        if (isMetalGate) {
            for (Index nid : contact.node_ids)
                psiBC[nid] = Vbias;
            continue;
        }

        if (isSchottky) {
            for (Index nid : contact.node_ids)
                if (intrinsicReference[nid] != 0.0)
                    throw std::invalid_argument(
                        "Nonzero intrinsic reference with Schottky contacts is unsupported");
            if (spec->emissionModel == "thermionic_robin") {
                throw std::runtime_error(
                    "runGummel: Schottky contact '" + contact.name +
                    "' uses emission_model='thermionic_robin', which requires "
                    "the coupled Newton solver.");
            }
            ContactBoundarySpec effSpec = *spec;
            effSpec.bias = Vbias; // honour the swept bias point

            const auto materialOpt = contactMaterial(contact);
            const Real bandgap_eV = materialOpt && materialOpt->bandgap_eV
                ? *materialOpt->bandgap_eV
                : std::numeric_limits<Real>::quiet_NaN();
            const auto partition = materialOpt ? materialOpt->schottky_bgn_to_affinity : std::nullopt;
            const bool intrinsicReference = materialOpt && materialOpt->schottky_affinity_eV.has_value();
            const Real affinity_eV = materialOpt
                ? materialOpt->schottky_affinity_eV.value_or(
                    materialOpt->electron_affinity_eV.value_or(std::numeric_limits<Real>::quiet_NaN()))
                : std::numeric_limits<Real>::quiet_NaN();
            std::optional<BennettWilsonBandgapNarrowing> schottkyNarrowing;
            if (partition) {
                if (cfg.bandgapNarrowing.model != "bennett_wilson" ||
                    usesFermiDirac(cfg.carrierStatistics))
                    throw std::invalid_argument("Schottky band-edge mapping requires Boltzmann Bennett-Wilson.");
                schottkyNarrowing.emplace(cfg.bandgapNarrowing);
            }
            const Real NcVal = materialOpt && materialOpt->Nc_m3
                ? *materialOpt->Nc_m3 : 0.0;
            const Real NvVal = materialOpt && materialOpt->Nv_m3
                ? *materialOpt->Nv_m3 : 0.0;

            for (Index nid : contact.node_ids) {
                const double ni_node = ni_v[nid];
                const double Ndop = doping.netDoping(nid);
                const Real deltaEg = schottkyNarrowing
                    ? schottkyNarrowing->deltaEg(doping.totalImpurity(nid), 0., 0.) : 0.;
                const ContactState state = computeSchottkyContactState(
                    effSpec, ni_node, NcVal, NvVal,
                    bandgap_eV, affinity_eV, Ndop, cfg.temperature_K, partition, deltaEg, intrinsicReference);
                psiBC [nid] = state.psi;
                nBC   [nid] = state.n;
                pBC   [nid] = state.p;
                phinBC[nid] = state.phin;
                phipBC[nid] = state.phip;
            }
            continue;
        }

        for (Index nid : contact.node_ids) {
            const double ni_node  = ni_v[nid];
            const double Ndop     = ohmicContactNetDoping(doping, contact, nid);
            const EquilibriumCarrierState equilibrium = equilibriumCarrierState(
                Ndop, ni_node, Nc[nid], Nv[nid], Vt, cfg.carrierStatistics);

            psiBC [nid] = Vbias + equilibrium.potential + intrinsicReference[nid];
            nBC   [nid] = equilibrium.n;
            pBC   [nid] = equilibrium.p;
            phinBC[nid] = Vbias;
            phipBC[nid] = Vbias;
        }
    }

    const auto scalePotential = [&](Real value) {
        return useScaledUnknowns ? (value / ddScaling.V0) : value;
    };
    const auto scaleCarrier = [&](Real value) {
        return useScaledUnknowns ? (value / ddScaling.C0) : value;
    };

    std::unordered_map<Index, Real> psiBCSolve;
    std::unordered_map<Index, Real> nBCSolve;
    std::unordered_map<Index, Real> pBCSolve;
    std::unordered_map<Index, Real> phinBCSolve;
    std::unordered_map<Index, Real> phipBCSolve;
    psiBCSolve.reserve(psiBC.size());
    nBCSolve.reserve(nBC.size());
    pBCSolve.reserve(pBC.size());
    phinBCSolve.reserve(phinBC.size());
    phipBCSolve.reserve(phipBC.size());
    for (const auto& [nid, val] : psiBC) psiBCSolve[nid] = scalePotential(val);
    for (const auto& [nid, val] : nBC) nBCSolve[nid] = scaleCarrier(val);
    for (const auto& [nid, val] : pBC) pBCSolve[nid] = scaleCarrier(val);
    for (const auto& [nid, val] : phinBC) phinBCSolve[nid] = scalePotential(val);
    for (const auto& [nid, val] : phipBC) phipBCSolve[nid] = scalePotential(val);

    std::optional<Real> equilibriumQfLock;
    if (cfg.equilibriumQuasiFermiLock) {
        const auto acceptLockValue = [&](Real value) {
            if (!equilibriumQfLock.has_value()) {
                equilibriumQfLock = value;
                return;
            }
            if (std::abs(value - *equilibriumQfLock) > 1.0e-12) {
                throw std::invalid_argument(
                    "runGummel: equilibrium_quasi_fermi_lock requires all "
                    "transport-contact quasi-Fermi biases to be equal.");
            }
        };
        for (const auto& [nid, value] : phinBCSolve) {
            (void)nid;
            acceptLockValue(value);
        }
        for (const auto& [nid, value] : phipBCSolve) {
            (void)nid;
            acceptLockValue(value);
        }
        if (!equilibriumQfLock.has_value()) {
            throw std::invalid_argument(
                "runGummel: equilibrium_quasi_fermi_lock requires at least "
                "one transport contact.");
        }
    }


    // ------------------------------------------------------------------
    // Initial guess: solve linear Poisson (no carriers) for psi
    // ------------------------------------------------------------------
    const MobilityModelConfig mobilityConfig = cfg.mobility;
    RecombinationModelConfig recombinationConfig =
        recombinationModelConfig(
            cfg.recombination, cfg.taun, cfg.taup, cfg.srhDopingDependence);
    recombinationConfig.activeMaterials = cfg.recombinationMaterials;
    recombinationConfig.volumePolicy = cfg.recombinationVolumePolicy;
    recombinationConfig.augerCn = cfg.augerCn;
    recombinationConfig.augerCp = cfg.augerCp;
    recombinationConfig.augerDensityDependence = cfg.augerDensityDependence;
    recombinationConfig.augerWithGeneration = cfg.augerWithGeneration;
    recombinationConfig.augerExcessProduct = cfg.augerExcessProduct;
    recombinationConfig.bandToBand = cfg.bandToBand;
    DDAssembler assembler(
        mesh,
        matdb,
        doping,
        Vt,
        mobilityConfig,
        recombinationConfig,
        cfg.bandgapNarrowing,
        cfg.impactIonization,
        fixedCharges,
        sheetCharges,
        ddScaling,
        cfg.carrierStatistics);

    VectorXd psi_init  = VectorXd::Zero(static_cast<int>(N));
    VectorXd n_init    = VectorXd::Zero(static_cast<int>(N));
    VectorXd p_init    = VectorXd::Zero(static_cast<int>(N));
    VectorXd phin      = VectorXd::Zero(static_cast<int>(N));
    VectorXd phip      = VectorXd::Zero(static_cast<int>(N));

    const bool useInitialGuess = initialGuess != nullptr &&
        initialGuess->psi.size() == static_cast<int>(N) &&
        initialGuess->phin.size() == static_cast<int>(N) &&
        initialGuess->phip.size() == static_cast<int>(N) &&
        initialGuess->n.size() == static_cast<int>(N) &&
        initialGuess->p.size() == static_cast<int>(N);

    if (useInitialGuess) {
        if (useScaledUnknowns) {
            psi_init = initialGuess->psi / ddScaling.V0;
            phin = initialGuess->phin / ddScaling.V0;
            phip = initialGuess->phip / ddScaling.V0;
            n_init = initialGuess->n / ddScaling.C0;
            p_init = initialGuess->p / ddScaling.C0;
        } else {
            psi_init = initialGuess->psi;
            phin = initialGuess->phin;
            phip = initialGuess->phip;
            n_init = initialGuess->n;
            p_init = initialGuess->p;
        }
    } else {
        // Override contact nodes before solving an initial Poisson problem.
        for (const auto& [nid, val] : psiBCSolve)
            psi_init(static_cast<int>(nid)) = val;

        // Solve initial Poisson (no free carriers)
        {
            VectorXd n_zero = VectorXd::Zero(static_cast<int>(N));
            VectorXd p_zero = VectorXd::Zero(static_cast<int>(N));
            assembler.assemblePoissonWithCarriers(n_zero, p_zero, psi_init);
            assembler.applyDirichlet(psiBCSolve);
            LinearSolver ls;
            psi_init = ls.solve(assembler.matrix(), assembler.rhs());
        }

        for (const auto& [nid, val] : phinBCSolve) phin(static_cast<int>(nid)) = val;
        for (const auto& [nid, val] : phipBCSolve) phip(static_cast<int>(nid)) = val;

        for (Index i = 0; i < N; ++i) {
            const int    ii     = static_cast<int>(i);
            const double ni_i   = ni_v[i];
            const double psiSi = useScaledUnknowns ? psi_init(ii) * ddScaling.V0 : psi_init(ii);
            const double phinSi = useScaledUnknowns ? phin(ii) * ddScaling.V0 : phin(ii);
            const double phipSi = useScaledUnknowns ? phip(ii) * ddScaling.V0 : phip(ii);
            const double nSi = electronDensity(
                niElectron[i], Nc[i], psiSi, phinSi, Vt, cfg.carrierStatistics);
            const double pSi = holeDensity(
                niHole[i], Nv[i], psiSi, phipSi, Vt, cfg.carrierStatistics);
            n_init(ii) = useScaledUnknowns ? (nSi / ddScaling.C0) : nSi;
            p_init(ii) = useScaledUnknowns ? (pSi / ddScaling.C0) : pSi;
        }
    }

    // Enforce the new bias point's Ohmic contact values even when the
    // previous bias point is used as the initial guess.
    for (const auto& [nid, val] : psiBCSolve)  psi_init(static_cast<int>(nid)) = val;
    for (const auto& [nid, val] : phinBCSolve) phin(static_cast<int>(nid)) = val;
    for (const auto& [nid, val] : phipBCSolve) phip(static_cast<int>(nid)) = val;
    for (const auto& [nid, val] : nBCSolve)    n_init(static_cast<int>(nid)) = val;
    for (const auto& [nid, val] : pBCSolve)    p_init(static_cast<int>(nid)) = val;
    if (equilibriumQfLock.has_value()) {
        phin.setConstant(*equilibriumQfLock);
        phip.setConstant(*equilibriumQfLock);
    }

    // ------------------------------------------------------------------
    // Working copies
    // ------------------------------------------------------------------
    VectorXd psi = psi_init;
    VectorXd n   = n_init;
    VectorXd p   = p_init;

    LinearSolver ls;
    int iters = 0;
    bool converged = false;
    const double carrierFloorSolve = useScaledUnknowns
        ? cfg.carrierFloor / ddScaling.C0
        : cfg.carrierFloor;

    // ------------------------------------------------------------------
    // Gummel iteration
    // ------------------------------------------------------------------
    for (int iter = 0; iter < cfg.maxIter; ++iter) {
        ++iters;

        // ---- a. Solve Poisson with current carriers ----
        assembler.assemblePoissonWithCarriers(n, p, psi);
        assembler.applyDirichlet(psiBCSolve);
        VectorXd psi_new = ls.solve(assembler.matrix(), assembler.rhs());

        // Damped update: compute full correction then apply with damping factor
        const VectorXd dpsi         = psi_new - psi;
        const VectorXd dpsi_applied = cfg.dampingPsi * dpsi;
        psi += dpsi_applied;

        VectorXd n_new;
        VectorXd p_new;
        if (equilibriumQfLock.has_value()) {
            n_new.resize(static_cast<int>(N));
            p_new.resize(static_cast<int>(N));
            for (Index i = 0; i < N; ++i) {
                const int ii = static_cast<int>(i);
                const double psiSi = useScaledUnknowns
                    ? psi(ii) * ddScaling.V0 : psi(ii);
                const double qfSi = useScaledUnknowns
                    ? *equilibriumQfLock * ddScaling.V0
                    : *equilibriumQfLock;
                const double nSi = electronDensity(
                    niElectron[i], Nc[i], psiSi, qfSi, Vt,
                    cfg.carrierStatistics);
                const double pSi = holeDensity(
                    niHole[i], Nv[i], psiSi, qfSi, Vt,
                    cfg.carrierStatistics);
                n_new(ii) = useScaledUnknowns ? nSi / ddScaling.C0 : nSi;
                p_new(ii) = useScaledUnknowns ? pSi / ddScaling.C0 : pSi;
            }
            for (const auto& [nid, val] : nBCSolve)
                n_new(static_cast<int>(nid)) = val;
            for (const auto& [nid, val] : pBCSolve)
                p_new(static_cast<int>(nid)) = val;
        } else {
            // ---- b. Solve electron continuity for n ----
            assembler.assembleElectronContinuity(psi, n, p);
            assembler.applyDirichlet(nBCSolve);
            n_new = ls.solve(assembler.matrix(), assembler.rhs());

            // Enforce positivity and keep quasi-Fermi reconstruction well-defined.
            for (Index i = 0; i < N; ++i) {
                const int ii = static_cast<int>(i);
                if (nBCSolve.find(i) == nBCSolve.end() && n_new(ii) < carrierFloorSolve)
                    n_new(ii) = carrierFloorSolve;
            }

            // ---- c. Solve hole continuity for p ----
            assembler.assembleHoleContinuity(psi, n_new, p);
            assembler.applyDirichlet(pBCSolve);
            p_new = ls.solve(assembler.matrix(), assembler.rhs());

            for (Index i = 0; i < N; ++i) {
                const int ii = static_cast<int>(i);
                if (pBCSolve.find(i) == pBCSolve.end() && p_new(ii) < carrierFloorSolve)
                    p_new(ii) = carrierFloorSolve;
            }
        }

        // ---- d. Update quasi-Fermi potentials ----
        for (Index i = 0; i < N && !equilibriumQfLock.has_value(); ++i) {
            const int    ii   = static_cast<int>(i);
            const double ni_i = ni_v[i];
            const double psiSi = useScaledUnknowns ? psi(ii) * ddScaling.V0 : psi(ii);
            const double nSi = useScaledUnknowns ? n_new(ii) * ddScaling.C0 : n_new(ii);
            const double pSi = useScaledUnknowns ? p_new(ii) * ddScaling.C0 : p_new(ii);
            if (ni_i > 0.0 && nSi > 0.0) {
                const double phinSi = electronQuasiFermiPotential(
                    niElectron[i], Nc[i], psiSi, nSi, Vt, cfg.carrierStatistics);
                phin(ii) = useScaledUnknowns ? (phinSi / ddScaling.V0) : phinSi;
            }
            if (ni_i > 0.0 && pSi > 0.0) {
                const double phipSi = holeQuasiFermiPotential(
                    niHole[i], Nv[i], psiSi, pSi, Vt, cfg.carrierStatistics);
                phip(ii) = useScaledUnknowns ? (phipSi / ddScaling.V0) : phipSi;
            }
        }
        // Restore Dirichlet quasi-Fermi values at contacts
        for (const auto& [nid, val] : phinBCSolve) phin(static_cast<int>(nid)) = val;
        for (const auto& [nid, val] : phipBCSolve) phip(static_cast<int>(nid)) = val;

        // ---- e. Convergence check ----
        // Base residuals on the actual applied updates so that damping < 1
        // does not prevent detection of convergence.
        const double dpsi_norm = dpsi_applied.norm();
        const double psi_norm  = psi.norm();
        const double rel_err   = (psi_norm > 1.0e-30)
                                     ? dpsi_norm / psi_norm
                                     : dpsi_norm;

        const VectorXd dn = n_new - n;
        const double dn_norm = dn.norm();
        const double n_norm  = n.norm();
        const double rel_n   = (n_norm > 1.0e-30) ? dn_norm / n_norm : dn_norm;

        const VectorXd dp = p_new - p;
        const double dp_norm = dp.norm();
        const double p_norm  = p.norm();
        const double rel_p   = (p_norm > 1.0e-30) ? dp_norm / p_norm : dp_norm;

        if (runtimeLogAllows(RuntimeLogProfile::Debug)) {
            runtimeLogInfo(
                "gummel_iteration: iter=" + std::to_string(iter + 1) +
                " rel_psi=" + std::to_string(rel_err) +
                " rel_n=" + std::to_string(rel_n) +
                " rel_p=" + std::to_string(rel_p) +
                " abs_psi=" + std::to_string(dpsi_norm) +
                " abs_n=" + std::to_string(dn_norm) +
                " abs_p=" + std::to_string(dp_norm));
        }
        const auto componentwiseRelativeUpdate = [carrierFloorSolve](
                const VectorXd& updated, const VectorXd& previous) {
            double maximum = 0.0;
            for (int i = 0; i < updated.size(); ++i) {
                const double scale = std::max({
                    std::abs(updated(i)), std::abs(previous(i)),
                    carrierFloorSolve});
                maximum = std::max(
                    maximum, std::abs(updated(i) - previous(i)) / scale);
            }
            return maximum;
        };
        const double carrier_rel_n =
            cfg.carrierConvergenceNorm == "componentwise"
            ? componentwiseRelativeUpdate(n_new, n)
            : rel_n;
        const double carrier_rel_p =
            cfg.carrierConvergenceNorm == "componentwise"
            ? componentwiseRelativeUpdate(p_new, p)
            : rel_p;

        n = n_new;
        p = p_new;

        const bool relativeConverged =
            rel_err < cfg.reltol &&
            carrier_rel_n < cfg.reltol && carrier_rel_p < cfg.reltol;
        const bool absoluteConverged = cfg.abstol > 0.0 &&
            dpsi_norm <= cfg.abstol && dn_norm <= cfg.abstol && dp_norm <= cfg.abstol;
        if (relativeConverged || absoluteConverged) {
            converged = true;
            break;
        }
    }

    DDSolution sol;
    if (useScaledUnknowns) {
        sol.psi = psi * ddScaling.V0;
        sol.phin = phin * ddScaling.V0;
        sol.phip = phip * ddScaling.V0;
        sol.n = n * ddScaling.C0;
        sol.p = p * ddScaling.C0;
    } else {
        sol.psi   = psi;
        sol.phin  = phin;
        sol.phip  = phip;
        sol.n     = n;
        sol.p     = p;
    }
    sol.iters = iters;
    sol.converged = converged;
    return sol;
}

} // anonymous namespace

DDSolution runGummel(const DeviceMesh&                          mesh,
                     const MaterialDatabase&                     matdb,
                     const DopingModel&                          doping,
                     const std::unordered_map<std::string, Real>& contactBiases,
                     const GummelConfig&                          cfg)
{
    ContactSpecsMap emptySpecs;
    return runGummelImpl(mesh, matdb, doping, contactBiases, emptySpecs, cfg, nullptr, {}, {});
}

DDSolution runGummel(const DeviceMesh&                          mesh,
                     const MaterialDatabase&                     matdb,
                     const DopingModel&                          doping,
                     const std::unordered_map<std::string, Real>& contactBiases,
                     const GummelConfig&                          cfg,
                     const DDSolution&                           initialGuess)
{
    ContactSpecsMap emptySpecs;
    return runGummelImpl(mesh, matdb, doping, contactBiases, emptySpecs, cfg, &initialGuess, {}, {});
}

DDSolution runGummel(const DeviceMesh&                          mesh,
                     const MaterialDatabase&                     matdb,
                     const DopingModel&                          doping,
                     const std::unordered_map<std::string, Real>& contactBiases,
                     const ContactSpecsMap&                       contactSpecs,
                     const GummelConfig&                          cfg)
{
    return runGummelImpl(mesh, matdb, doping, contactBiases, contactSpecs, cfg, nullptr, {}, {});
}

DDSolution runGummel(const DeviceMesh&                          mesh,
                     const MaterialDatabase&                     matdb,
                     const DopingModel&                          doping,
                     const std::unordered_map<std::string, Real>& contactBiases,
                     const ContactSpecsMap&                       contactSpecs,
                     const GummelConfig&                          cfg,
                     const DDSolution&                           initialGuess)
{
    return runGummelImpl(mesh, matdb, doping, contactBiases, contactSpecs, cfg, &initialGuess, {}, {});
}

DDSolution runGummel(const DeviceMesh&                          mesh,
                     const MaterialDatabase&                     matdb,
                     const DopingModel&                          doping,
                     const std::unordered_map<std::string, Real>& contactBiases,
                     const ContactSpecsMap&                       contactSpecs,
                     const GummelConfig&                          cfg,
                     std::vector<RegionFixedChargeSpec>           fixedCharges,
                     std::vector<InterfaceSheetChargeSpec>        sheetCharges)
{
    return runGummelImpl(
        mesh, matdb, doping, contactBiases, contactSpecs, cfg, nullptr,
        std::move(fixedCharges), std::move(sheetCharges));
}

DDSolution runGummel(const DeviceMesh&                          mesh,
                     const MaterialDatabase&                     matdb,
                     const DopingModel&                          doping,
                     const std::unordered_map<std::string, Real>& contactBiases,
                     const ContactSpecsMap&                       contactSpecs,
                     const GummelConfig&                          cfg,
                     const DDSolution&                           initialGuess,
                     std::vector<RegionFixedChargeSpec>           fixedCharges,
                     std::vector<InterfaceSheetChargeSpec>        sheetCharges)
{
    return runGummelImpl(
        mesh, matdb, doping, contactBiases, contactSpecs, cfg, &initialGuess,
        std::move(fixedCharges), std::move(sheetCharges));
}


namespace {

std::vector<Point3> cellFieldVectorsVcm(const std::vector<CellField2>& fields, Real scaleToVcm)
{
    std::vector<Point3> out(fields.size(), Point3::Zero());
    for (std::size_t i = 0; i < fields.size(); ++i)
        out[i] = Point3{fields[i].vector.x() * scaleToVcm, fields[i].vector.y() * scaleToVcm, 0.0};
    return out;
}

std::vector<Real> cellFieldMagnitudesVcm(const std::vector<CellField2>& fields, Real scaleToVcm)
{
    std::vector<Real> out(fields.size(), 0.0);
    for (std::size_t i = 0; i < fields.size(); ++i)
        out[i] = fields[i].magnitude * scaleToVcm;
    return out;
}

std::vector<Point3> nodeFieldVectorsVcm(const std::vector<NodeField2>& fields, Real scaleToVcm)
{
    std::vector<Point3> out(fields.size(), Point3::Zero());
    for (std::size_t i = 0; i < fields.size(); ++i)
        out[i] = Point3{fields[i].vector.x() * scaleToVcm, fields[i].vector.y() * scaleToVcm, 0.0};
    return out;
}

std::vector<Real> nodeFieldMagnitudesVcm(const std::vector<NodeField2>& fields, Real scaleToVcm)
{
    std::vector<Real> out(fields.size(), 0.0);
    for (std::size_t i = 0; i < fields.size(); ++i)
        out[i] = fields[i].magnitude * scaleToVcm;
    return out;
}

/**
 * Legacy ``.vtk`` sink that can be switched off.  The DD exporter computes
 * its diagnostic arrays once; in legacy mode every array is appended to the
 * ``.vtk`` file as before, in ``vtu`` mode the calls are no-ops and the
 * TDR-named subset is written by ``writeTdrVtu`` at the end.
 */
class DDVtkSink {
public:
    DDVtkSink(const std::string& filename, const DeviceMesh& mesh, bool legacy)
    {
        if (legacy) {
            legacy_.emplace(filename, mesh);
            legacy_->write();
        }
    }
    void addNodeScalar(const std::string& name, const std::vector<Real>& values)
    {
        if (legacy_) legacy_->addNodeScalar(name, values);
    }
    void addNodeVector(const std::string& name, const std::vector<Point3>& values)
    {
        if (legacy_) legacy_->addNodeVector(name, values);
    }
    void addCellScalar(const std::string& name, const std::vector<Real>& values)
    {
        if (legacy_) legacy_->addCellScalar(name, values);
    }
    void addCellVector(const std::string& name, const std::vector<Point3>& values)
    {
        if (legacy_) legacy_->addCellVector(name, values);
    }

private:
    std::optional<VTKWriter> legacy_;
};

void writeRecoveredElectricFields(DDVtkSink& writer,
                                  const DeviceMesh& mesh,
                                  const DDSolution& sol,
                                  const UnitScalingConfig& scaling)
{
    const Real scaleToVcm = scaling.unitSystem().fieldFromCoordinateDeltaFactor() *
        scaling.unitSystem().electricFieldVPerMPerInternal() / 100.0;
    const auto cellElectric = computeCellElectricField(mesh, sol.psi);
    const auto cellElectronQf = computeCellGradElectronQuasiFermi(mesh, sol.phin);
    const auto cellHoleQf = computeCellGradHoleQuasiFermi(mesh, sol.phip);
    writer.addCellVector("CellElectricField", cellFieldVectorsVcm(cellElectric, scaleToVcm));
    writer.addCellScalar("CellElectricFieldMagnitude", cellFieldMagnitudesVcm(cellElectric, scaleToVcm));
    writer.addCellVector("CellGradElectronQuasiFermi", cellFieldVectorsVcm(cellElectronQf, scaleToVcm));
    writer.addCellScalar("CellGradElectronQuasiFermiMagnitude", cellFieldMagnitudesVcm(cellElectronQf, scaleToVcm));
    writer.addCellVector("CellGradHoleQuasiFermi", cellFieldVectorsVcm(cellHoleQf, scaleToVcm));
    writer.addCellScalar("CellGradHoleQuasiFermiMagnitude", cellFieldMagnitudesVcm(cellHoleQf, scaleToVcm));

    const auto area = computeNodeElectricFieldAreaAverage(mesh, sol.psi);
    const auto ls1d = computeNodeElectricFieldLeastSquares(
        mesh, sol.psi, ElectricFieldLeastSquaresWeight::InverseDistance);
    const auto ls1d2 = computeNodeElectricFieldLeastSquares(
        mesh, sol.psi, ElectricFieldLeastSquaresWeight::InverseDistanceSquared);
    const auto circum1d = computeNodeElectricFieldCircumcenterRecovery(
        mesh, sol.psi, ElectricFieldCircumcenterWeight::InverseDistance);
    const auto circumArea1d = computeNodeElectricFieldCircumcenterRecovery(
        mesh, sol.psi, ElectricFieldCircumcenterWeight::AreaOverDistance);
    const auto spr = computeNodeElectricFieldSPR(mesh, sol.psi);

    writer.addNodeScalar("NodeElectricField_AreaAverage", nodeFieldMagnitudesVcm(area, scaleToVcm));
    writer.addNodeVector("NodeElectricField_AreaAverageVector", nodeFieldVectorsVcm(area, scaleToVcm));
    writer.addNodeScalar("NodeElectricField_LS_1overD", nodeFieldMagnitudesVcm(ls1d, scaleToVcm));
    writer.addNodeVector("NodeElectricField_LS_1overDVector", nodeFieldVectorsVcm(ls1d, scaleToVcm));
    writer.addNodeScalar("NodeElectricField_LS_1overD2", nodeFieldMagnitudesVcm(ls1d2, scaleToVcm));
    writer.addNodeVector("NodeElectricField_LS_1overD2Vector", nodeFieldVectorsVcm(ls1d2, scaleToVcm));
    writer.addNodeScalar("NodeElectricField_Circumcenter1overD", nodeFieldMagnitudesVcm(circum1d, scaleToVcm));
    writer.addNodeVector("NodeElectricField_Circumcenter1overDVector", nodeFieldVectorsVcm(circum1d, scaleToVcm));
    writer.addNodeScalar("NodeElectricField_CircumcenterAreaOverD", nodeFieldMagnitudesVcm(circumArea1d, scaleToVcm));
    writer.addNodeVector("NodeElectricField_CircumcenterAreaOverDVector", nodeFieldVectorsVcm(circumArea1d, scaleToVcm));
    writer.addNodeScalar("NodeElectricField_SPR", nodeFieldMagnitudesVcm(spr, scaleToVcm));
    writer.addNodeVector("NodeElectricField_SPRVector", nodeFieldVectorsVcm(spr, scaleToVcm));
}

} // namespace
// ---------------------------------------------------------------------------
// writeDDSolutionVTK
// ---------------------------------------------------------------------------

// Oriented conventional SG current times edge length. The logarithmic
// density difference includes the intrinsic-density drift via quasi-Fermi
// differences. Use expm1 near balance and bounded Bernoulli factors elsewhere.
static Real boxCurrentDrop(Real a, Real b, Real deltaF, Real chargeSign,
                           Real thermalVoltage, Real mobility)
{
    if (!(a > 0. && b > 0.))
        throw std::domain_error("Box current output requires positive populations");
    const Real y = chargeSign * deltaF / thermalVoltage;
    const Real eta = (std::log(b) - std::log(a)) - y;
    const auto w = sgEdgeWeights(eta, 1.);
    const Real term = std::abs(y) < .5 ? w.b_plus * b * std::expm1(-y)
                                       : w.b_minus * a - w.b_plus * b;
    return chargeSign * constants::q * thermalVoltage * mobility * term;
}

static Point3 boxCurrentVector(const DeviceMesh& mesh, Index cid,
                               const PhysicalUnitSystem& units, Real thermalVoltage,
                               Real mobility, Real chargeSign, const VectorXd& density,
                               const VectorXd& qf)
{
    const auto& ids = mesh.getCell(cid).node_ids;
    std::array<std::array<Real, 2>, 3> xy{};
    std::array<Real, 3> drop{}, coupling{};
    const auto& faces = mesh.poissonCellEdgeCoefficients(cid);
    for (int k = 0; k < 3; ++k) {
        const Index i = ids[k], j = ids[(k + 1) % 3];
        const auto& p = mesh.getNode(i);
        xy[k] = {units.internalLengthToMeters(p.x), units.internalLengthToMeters(p.y)};
        coupling[k] = faces[k];
        drop[k] = boxCurrentDrop(units.internalConcentrationToM3(density[i]),
                                 units.internalConcentrationToM3(density[j]),
                                 qf[j] - qf[i], chargeSign, thermalVoltage, mobility);
    }
    const auto x1 = xy[1][0] - xy[0][0], x2 = xy[2][0] - xy[0][0];
    const auto y1 = xy[1][1] - xy[0][1], y2 = xy[2][1] - xy[0][1];
    const Real det = x1 * y2 - y1 * x2;
    if (!std::isfinite(det) || det == 0.)
        throw std::domain_error("Box current output requires nondegenerate triangles");
    const std::array gradient{y2 / det, -x2 / det, -y1 / det, x1 / det};
    const auto current = detail::projectBoxCurrent(xy, coupling, std::abs(det) * .5, gradient, drop);
    return Point3{current[0] * 1.e-4, current[1] * 1.e-4, 0.}; // A/cm^2
}

void writeDDSolutionVTK(const std::string& filename,
                        const DeviceMesh&  mesh,
                        const DopingModel& doping,
                        const DDSolution&  sol,
                        UnitScalingConfig scaling)
{
    const Index N = mesh.numNodes();

    DDVtkSink writer(filename, mesh, true);
    writeRecoveredElectricFields(writer, mesh, sol, scaling);

    auto toVec = [&](const VectorXd& v) {
        std::vector<Real> out(N);
        for (Index i = 0; i < N; ++i)
            out[i] = v(static_cast<int>(i));
        return out;
    };

    writer.addNodeScalar("Potential",            toVec(sol.psi));
    writer.addNodeScalar("ElectronQuasiFermi",   toVec(sol.phin));
    writer.addNodeScalar("HoleQuasiFermi",       toVec(sol.phip));
    writer.addNodeScalar("Electrons",            toVec(sol.n));
    writer.addNodeScalar("Holes",                toVec(sol.p));

    std::vector<Real> netDop(N);
    for (Index i = 0; i < N; ++i)
        netDop[i] = doping.netDoping(i);
    writer.addNodeScalar("NetDoping", netDop);
}

void writeDDSolutionVTK(const std::string& filename,
                        const DeviceMesh& mesh,
                        const MaterialDatabase& matdb,
                        const DopingModel& doping,
                        const DDSolution& sol,
                        const MobilityModelConfig& mobilityConfig,
                        const RecombinationModelConfig& recombinationConfig,
                        const ImpactIonizationModelConfig& impactIonizationConfig,
                        const BandgapNarrowingConfig& bandgapNarrowingConfig,
                        Real temperature_K,
                        UnitScalingConfig scaling,
                        const CarrierStatisticsConfig& carrierStatistics,
                        const std::vector<CoupledDDEdgeFluxDiagnostic>*
                            sgEdgeFluxDiagnostics,
                        bool writeCellFirstSgCurrentDiagnostics,
                        const DDSolutionVtkOptions* vtkOptions)
{
    const Index N = mesh.numNodes();
    const bool exportTdrVtu = vtkOptions != nullptr && vtkOptions->format == "vtu";
    if (vtkOptions != nullptr && vtkOptions->format != "vtu" && vtkOptions->format != "legacy") {
        throw std::invalid_argument(
            "writeDDSolutionVTK: vtk format must be 'legacy' or 'vtu', got '" + vtkOptions->format + "'.");
    }
    DDVtkSink writer(filename, mesh, !exportTdrVtu);
    writeRecoveredElectricFields(writer, mesh, sol, scaling);

    auto toVec = [&](const VectorXd& v) {
        std::vector<Real> out(N);
        for (Index i = 0; i < N; ++i)
            out[i] = v(static_cast<int>(i));
        return out;
    };

    writer.addNodeScalar("Potential",            toVec(sol.psi));
    writer.addNodeScalar("ElectronQuasiFermi",   toVec(sol.phin));
    writer.addNodeScalar("HoleQuasiFermi",       toVec(sol.phip));
    writer.addNodeScalar("Electrons",            toVec(sol.n));
    writer.addNodeScalar("Holes",                toVec(sol.p));

    std::vector<Real> netDop(N);
    for (Index i = 0; i < N; ++i)
        netDop[i] = doping.netDoping(i);
    writer.addNodeScalar("NetDoping", netDop);

    const auto nodeCells = detail::buildNodeCellMap(mesh);
    const PhysicalUnitSystem& units = scaling.unitSystem();
    const Real fieldFactor = units.fieldFromCoordinateDeltaFactor();
    const Real scaleToVcm = units.electricFieldVPerMPerInternal() / 100.0;
    const std::vector<Point2> electricFieldGradient_V_m =
        detail::computeNodeWeightedLeastSquaresGradients(
            mesh, nodeCells, [&](Index node) { return sol.psi(static_cast<int>(node)); }, exportTdrVtu);
    const bool hasReferencedElectronQf =
        sol.phinIncrement.size() == sol.phin.size();
    const bool hasReferencedHoleQf =
        sol.phipIncrement.size() == sol.phip.size();
    const VectorXd& electronQfForDifferences =
        hasReferencedElectronQf ? sol.phinIncrement : sol.phin;
    const VectorXd& holeQfForDifferences =
        hasReferencedHoleQf ? sol.phipIncrement : sol.phip;
    const std::vector<Point2> electronQfGradientVector_V_m =
        detail::computeNodeWeightedLeastSquaresGradients(
            mesh, nodeCells, [&](Index node) {
                return electronQfForDifferences(static_cast<int>(node));
            }, exportTdrVtu);
    const std::vector<Point2> holeQfGradientVector_V_m =
        detail::computeNodeWeightedLeastSquaresGradients(
            mesh, nodeCells, [&](Index node) {
                return holeQfForDifferences(static_cast<int>(node));
            }, exportTdrVtu);
    std::vector<Real> electricField_V_m(N, 0.0);
    std::vector<Real> electronQfGradient_V_m(N, 0.0);
    std::vector<Real> holeQfGradient_V_m(N, 0.0);
    for (Index i = 0; i < N; ++i) {
        electricField_V_m[i] = electricFieldGradient_V_m[i].norm() * fieldFactor;
        electronQfGradient_V_m[i] = electronQfGradientVector_V_m[i].norm() * fieldFactor;
        holeQfGradient_V_m[i] = holeQfGradientVector_V_m[i].norm() * fieldFactor;
    }
    const bool qfMobility =
        mobilityConfig.highFieldDrivingForce == "quasi_fermi_gradient";
    const std::vector<Real>& electronMobilityDrive_V_m = qfMobility
        ? electronQfGradient_V_m
        : electricField_V_m;
    const std::vector<Real>& holeMobilityDrive_V_m = qfMobility
        ? holeQfGradient_V_m
        : electricField_V_m;

    std::vector<Real> electricField_V_cm(N, 0.0);
    std::vector<Point3> electricFieldVector_V_cm(N, Point3::Zero());
    std::vector<Point3> electronQfGradientVector_V_cm(N, Point3::Zero());
    std::vector<Point3> holeQfGradientVector_V_cm(N, Point3::Zero());
    for (Index i = 0; i < N; ++i) {
        electricField_V_cm[i] = electricField_V_m[i] * scaleToVcm;
        electricFieldVector_V_cm[i] = Point3{
            -electricFieldGradient_V_m[i].x() * fieldFactor * scaleToVcm,
            -electricFieldGradient_V_m[i].y() * fieldFactor * scaleToVcm,
            0.0};
        electronQfGradientVector_V_cm[i] = Point3{
            -electronQfGradientVector_V_m[i].x() * fieldFactor * scaleToVcm,
            -electronQfGradientVector_V_m[i].y() * fieldFactor * scaleToVcm,
            0.0};
        holeQfGradientVector_V_cm[i] = Point3{
            -holeQfGradientVector_V_m[i].x() * fieldFactor * scaleToVcm,
            -holeQfGradientVector_V_m[i].y() * fieldFactor * scaleToVcm,
            0.0};
    }
    writer.addNodeScalar("ElectricField", electricField_V_cm);
    writer.addNodeVector("ElectricFieldVector", electricFieldVector_V_cm);
    writer.addNodeVector(
        "ElectronGradQuasiFermiVector", electronQfGradientVector_V_cm);
    writer.addNodeVector(
        "HoleGradQuasiFermiVector", holeQfGradientVector_V_cm);

    const Real Vt = constants::kb * temperature_K / constants::q;
    const std::unique_ptr<BandgapNarrowing> bgn =
        makeBandgapNarrowingModel(bandgapNarrowingConfig);
    const auto& edgeCells = detail::buildEdgeCellMap(mesh);
    const std::vector<Material> cellMaterials =
        detail::buildCellMaterials(mesh, matdb, temperature_K);
    MobilityModelConfig resolvedMobilityConfig = mobilityConfig;
    const bool hasIalMobility = resolvedMobilityConfig.model == "ialmob";
    if (hasIalMobility) {
        const ContactCurrent transport(mesh, matdb, doping, resolvedMobilityConfig,
            temperature_K, {}, bandgapNarrowingConfig, carrierStatistics);
        resolvedMobilityConfig = transport.prepareMobility(sol);
    }
    std::vector<Real> nodeSurfaceNormalField_V_cm(N, 0.0);
    if (isSurfaceMobilityModel(resolvedMobilityConfig)) {
        auto& surface = resolvedMobilityConfig.surface;
        auto* cache = exportTdrVtu ? vtkOptions->surfaceGeometryCache : nullptr;
        // Cache geometry only for the legacy exporter interface selection.
        // Element-local high-field mobility uses the material-aware geometry.
        const bool materialGeometry = usesElementHighField(resolvedMobilityConfig) ||
            !surface.regionPairs.empty();
        const bool needsGeometry =
            surface.cellNormalX.size() != mesh.numCells() ||
            surface.cellNormalY.size() != mesh.numCells() ||
            surface.cellDistances.size() != mesh.numCells();
        const bool canCache = cache != nullptr && needsGeometry &&
            !usesElementDistanceLombardi(resolvedMobilityConfig) && !materialGeometry;
        const bool cacheHit = canCache && cache->mesh == &mesh &&
            cache->surfaceRegion == surface.surfaceRegion &&
            cache->surfaceInterface == surface.surfaceInterface;
        if (cacheHit) {
            surface.cellNormalX = cache->cellNormalX;
            surface.cellNormalY = cache->cellNormalY;
            surface.cellDistances = cache->cellDistances;
        }

        // Legacy eEnormal plots on all-semiconductor meshes project onto
        // region boundaries, even though they are not scattering surfaces.
        const bool legacyProjection = !materialGeometry &&
            surface.surfaceRegion.empty() && surface.surfaceInterface.empty() &&
            !usesElementDistanceLombardi(resolvedMobilityConfig) &&
            std::all_of(cellMaterials.begin(), cellMaterials.end(),
                        [](const Material& m) { return detail::isTransportMaterial(m); });
        detail::updateSurfaceMobilityCellGeometry(
            resolvedMobilityConfig, mesh, edgeCells, sol.psi,
            surface.coordinateFieldFactor, legacyProjection ? nullptr : &cellMaterials);

        if (canCache && !cacheHit) {
            *cache = {&mesh, surface.surfaceRegion, surface.surfaceInterface,
                      surface.cellNormalX, surface.cellNormalY, surface.cellDistances};
        }

        // Export the exact normal electric field used by the surface-mobility
        // model. CellSurfaceNormalField is the native discretization;
        // SurfaceNormalField is its area-weighted nodal reconstruction for
        // direct comparison with Sentaurus eEnormal vertex data.
        std::vector<Real> cellSurfaceNormalField_V_cm(
            mesh.numCells(), std::numeric_limits<Real>::quiet_NaN());
        std::vector<Real> cellParallel(mesh.numCells(), 0.0);
        std::vector<Real> active(mesh.numCells(), 0.0);
        std::vector<Real> nodeSurfaceNormalWeight(N, 0.0);
        for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
            if (cellId >= resolvedMobilityConfig.surface.cellNormalFields.size())
                continue;
            const Real normalField =
                resolvedMobilityConfig.surface.cellNormalFields[cellId];
            if (!std::isfinite(normalField))
                continue;
            const Real normalField_V_cm = normalField * scaleToVcm;
            cellSurfaceNormalField_V_cm[cellId] = normalField_V_cm;
            const Cell& cell = mesh.getCell(cellId);
            bool valid = false;
            Real area = 0;
            const auto gradient = detail::cellScalarGradient(mesh, cell,
                [&](Index node) { return sol.psi(node); }, valid, area);
            if (valid && !legacyProjection && detail::isTransportMaterial(cellMaterials[cellId])) {
                active[cellId] = 1;
                const Point2 normal{surface.cellNormalX[cellId], surface.cellNormalY[cellId]};
                cellParallel[cellId] = detail::parallelProjection(gradient, normal).norm()
                    * surface.coordinateFieldFactor * scaleToVcm;
            }
            const Real weight = detail::triangleArea(mesh, cell);
            for (const Index node : cell.node_ids) {
                nodeSurfaceNormalField_V_cm[node] += normalField_V_cm * weight;
                nodeSurfaceNormalWeight[node] += weight;
            }
        }
        for (Index node = 0; node < N; ++node) {
            if (nodeSurfaceNormalWeight[node] > 0.0)
                nodeSurfaceNormalField_V_cm[node] /= nodeSurfaceNormalWeight[node];
        }
        writer.addCellScalar(
            "CellSurfaceNormalField", cellSurfaceNormalField_V_cm);
        writer.addCellScalar("CellSurfaceParallelField", cellParallel);
        writer.addCellScalar("CellSurfaceActive", active);
        writer.addNodeScalar(
            "SurfaceNormalField", nodeSurfaceNormalField_V_cm);
    }
    writer.addNodeScalar("ElectronEnormal", nodeSurfaceNormalField_V_cm);
    writer.addNodeScalar("HoleEnormal", nodeSurfaceNormalField_V_cm);
    const RecombinationModel recombination(recombinationConfig);
    const std::unique_ptr<ImpactIonizationModel> impact =
        makeImpactIonizationModel(impactIonizationConfig);
    const std::unique_ptr<MobilityModel> mobility =
        makeMobilityModel(resolvedMobilityConfig);
    const auto nodalMobility = [&](Index node, CarrierType carrier, Real drivingField, bool lowField) {
        if (!hasIalMobility)
            return detail::nodeMobility(nodeCells, mesh, doping, *mobility, cellMaterials, node,
                carrier, drivingField, &resolvedMobilityConfig, sol.n[node], sol.p[node]);
        const auto& geometry = *resolvedMobilityConfig.ialmobGeometry;
        const auto& transport = *resolvedMobilityConfig.ialmobState;
        Real sum = 0;
        std::size_t cells = 0;
        for (auto cell : nodeCells[node]) {
            Real value = 0;
            const auto support = geometry.cellSupportIndex.at(cell);
            if (support >= 0) {
                const auto& cellMobility = transport.cells.at(support);
                const auto& electron = lowField ? cellMobility.electronLowField : cellMobility.electron;
                const auto& hole = lowField ? cellMobility.holeLowField : cellMobility.hole;
                value = (carrier == CarrierType::Electron ? electron : hole).value;
            } else {
                const auto& constants = resolvedMobilityConfig.ialmob->constantMaterialMobility;
                const auto it = constants.find(mesh.getRegion(mesh.getCell(cell).region_id).material);
                if (it != constants.end())
                    value = it->second[carrier == CarrierType::Electron ? 0 : 1] * 1e-4 /
                        resolvedMobilityConfig.internalMobilityToM2PerVS;
            }
            if (value > 0) {
                sum += value;
                ++cells;
            }
        }
        return cells == 0 ? Real{0} : sum / static_cast<Real>(cells);
    };
    const auto recombinationMask=detail::recombinationNodeMask(mesh,cellMaterials,recombinationConfig.activeMaterials);
    const std::vector<Real> effectiveNi = detail::buildValidatedEffectiveNodeNi(
        "writeDDSolutionVTK",
        mesh,
        matdb,
        doping,
        bandgapNarrowingConfig,
        Vt);
    const std::vector<Real> densityOfStatesNc =
        detail::buildNodeDensityOfStates(mesh, matdb, temperature_K, true);
    const std::vector<Real> densityOfStatesNv =
        detail::buildNodeDensityOfStates(mesh, matdb, temperature_K, false);
    writer.addNodeScalar("EffectiveIntrinsicDensity", effectiveNi);
    writer.addNodeScalar("IntrinsicReferencePotential",
        detail::buildNodeIntrinsicReference(mesh,matdb,temperature_K));
    const bool qfImpact =
        detail::usesQuasiFermiAvalancheDrivingForce(impactIonizationConfig);
    const std::vector<Real> electronImpactQfGradient_V_m = qfImpact
        ? detail::computeElectronAvalancheNodeQuasiFermiDrivingFields(
            impactIonizationConfig, mesh, nodeCells, sol.psi, sol.phin, sol.n,
            effectiveNi, Vt, fieldFactor)
        : std::vector<Real>{};
    const std::vector<Real> holeImpactQfGradient_V_m = qfImpact
        ? detail::computeHoleAvalancheNodeQuasiFermiDrivingFields(
            impactIonizationConfig, mesh, nodeCells, sol.psi, sol.phip, sol.p,
            effectiveNi, Vt, fieldFactor)
        : std::vector<Real>{};
    const std::vector<Real>& electronDrivingField_V_m = qfImpact
        ? electronImpactQfGradient_V_m
        : electricField_V_m;
    const std::vector<Real>& holeDrivingField_V_m = qfImpact
        ? holeImpactQfGradient_V_m
        : electricField_V_m;

    std::vector<Material> nodeMaterials(N);
    std::vector<bool> seen(N, false);
    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        const Cell& cell = mesh.getCell(cellId);
        const Region& region = mesh.getRegion(cell.region_id);
        if (!matdb.hasMaterial(region.material))
            continue;
        const Material material = matdb.getMaterial(region.material, temperature_K);
        for (Index nodeId : cell.node_ids) {
            if (!seen[nodeId]) {
                nodeMaterials[nodeId] = material;
                seen[nodeId] = true;
            }
        }
    }

    std::vector<Real> srh(N, 0.0);
    std::vector<Real> srh_cm3_s(N, 0.0);
    const auto srhRate = [&](const RecombinationModel& model, Index i, const GeneralizedSrhCarrierState& state) {
        return model.srhRateGeneralizedFromExcessProduct(
            state.excessProduct, sol.n(i), sol.p(i), effectiveNi[i], effectiveNi[i],
            state.electronDegeneracy, state.holeDegeneracy,
            model.srhDopingConcentration(doping.donors(i), doping.acceptors(i)));
    };
    const auto augerRate = [&](const RecombinationModel& model, Index i, const GeneralizedSrhCarrierState& state) {
        return model.usesClassicalAugerExcessProduct()
            ? model.augerRate(sol.n(i), sol.p(i), effectiveNi[i])
            : model.augerRateFromExcessProduct(state.excessProduct, sol.n(i), sol.p(i));
    };
    std::vector<GeneralizedSrhCarrierState> regionalStates(
        exportTdrVtu && !recombinationConfig.regions.empty() ? N : 0);
    std::vector<Real> auger(N, 0.0);
    std::vector<Real> auger_cm3_s(N, 0.0);
    std::vector<Real> spaceCharge_cm3(N, 0.0);
    std::vector<Real> bandGap_eV(N, std::numeric_limits<Real>::quiet_NaN());
    std::vector<Real> bandgapNarrowing_eV(
        N, std::numeric_limits<Real>::quiet_NaN());
    std::vector<Real> electronAffinity_eV(
        N, std::numeric_limits<Real>::quiet_NaN());
    std::vector<Real> conductionBandEnergy_eV(
        N, std::numeric_limits<Real>::quiet_NaN());
    std::vector<Real> valenceBandEnergy_eV(
        N, std::numeric_limits<Real>::quiet_NaN());
    std::vector<Real> bandToBandGeneration(N, 0.0);
    std::vector<Real> avalanche(N, 0.0);
    std::vector<Real> electronMobility(N, 0.0);
    std::vector<Real> holeMobility(N, 0.0);
    std::vector<Real> electronMobility_cm2_V_s(N, 0.0);
    std::vector<Real> holeMobility_cm2_V_s(N, 0.0);
    std::vector<Real> electronLowFieldMobility(N, 0.0);
    std::vector<Real> holeLowFieldMobility(N, 0.0);
    std::vector<Real> electronHighFieldDrive_V_cm(N, 0.0);
    std::vector<Real> holeHighFieldDrive_V_cm(N, 0.0);
    std::vector<Real> electronMobilityLimiter(N, 0.0);
    std::vector<Real> holeMobilityLimiter(N, 0.0);
    std::vector<Point3> electronDriftCurrentDensity_A_cm2(N, Point3::Zero());
    std::vector<Point3> electronDiffusionCurrentDensity_A_cm2(N, Point3::Zero());
    std::vector<Point3> electronCurrentDensity_A_cm2(N, Point3::Zero());
    std::vector<Point3> holeDriftCurrentDensity_A_cm2(N, Point3::Zero());
    std::vector<Point3> holeDiffusionCurrentDensity_A_cm2(N, Point3::Zero());
    std::vector<Point3> holeCurrentDensity_A_cm2(N, Point3::Zero());
    std::vector<Point3> totalCurrentDensity_A_cm2(N, Point3::Zero());
    std::vector<Real> electronVelocity(N, 0.0);
    std::vector<Real> holeVelocity(N, 0.0);
    std::vector<Real> electronAlphaAvalanche(N, 0.0);
    std::vector<Real> holeAlphaAvalanche(N, 0.0);
    std::vector<Real> electronImpactIonizationDrive(N, 0.0);
    std::vector<Real> holeImpactIonizationDrive(N, 0.0);
    std::vector<Real> electronIonIntegral(N, 0.0);
    std::vector<Real> holeIonIntegral(N, 0.0);
    std::vector<Real> meanIonIntegral(N, 0.0);
    const std::vector<Real> bandToBandSourceIntegrals =
        detail::bandToBandGenerationNodeSourceIntegrals(
            recombination.bandToBand(), scaling.unitSystem(), mesh,
            cellMaterials, sol.psi, fieldFactor);
    const std::vector<Real> transportNodeAreas =
        detail::transportNodeLumpedAreas(mesh, cellMaterials);
    const bool triangleGssAvalanche =
        detail::usesTriangleGssAvalancheSource(impactIonizationConfig);
    const std::vector<detail::TriangleGssAvalancheSourceRecord>
        triangleGssAvalancheRecords = triangleGssAvalanche
        ? detail::triangleGssAvalancheSourceRecords(
            impactIonizationConfig,
            *impact,
            resolvedMobilityConfig,
            *mobility,
            edgeCells,
            mesh,
            doping,
            cellMaterials,
            sol.psi,
            sol.phin,
            sol.phip,
            sol.n,
            sol.p,
            effectiveNi,
            Vt,
            fieldFactor)
        : std::vector<detail::TriangleGssAvalancheSourceRecord>{};
    const std::vector<detail::SgEdgeCurrentAvalancheSourceRecord> sgAvalancheRecords =
        detail::usesEdgeCurrentAvalancheSource(impactIonizationConfig)
            && !triangleGssAvalanche && !detail::usesIalElementAvalancheSource(impactIonizationConfig)
        ? detail::sgEdgeCurrentAvalancheSourceRecords(
            impactIonizationConfig,
            *impact,
            resolvedMobilityConfig,
            *mobility,
            edgeCells,
            mesh,
            doping,
            cellMaterials,
            sol.psi,
            sol.phin,
            sol.phip,
            sol.n,
            sol.p,
            effectiveNi,
            Vt,
            fieldFactor,
            false,
            carrierStatistics,
            densityOfStatesNc,
            densityOfStatesNv,
            sol.stateVariables == "potential_density")
        : std::vector<detail::SgEdgeCurrentAvalancheSourceRecord>{};
    // The SG source is integrated over transport-material vertex boxes.
    // Use that same support to report a volumetric rate in the TDR fields.
    std::vector<Real> avalancheBoxAreas;
    if (exportTdrVtu && resolvedMobilityConfig.usesInterfaceParallelHighField() &&
        detail::usesEdgeCurrentAvalancheSource(impactIonizationConfig) &&
        impactIonizationConfig.currentApproximation == "phumob_element_sg_best_vertex" &&
        impactIonizationConfig.sourceMappingMode == "element_vertex_box_measure" &&
        impactIonizationConfig.sourceVolumePolicy == "genius_truncated") {
        avalancheBoxAreas.assign(N, 0.);
        for (Index cid = 0; cid < mesh.numCells(); ++cid) {
            if (!detail::isTransportMaterial(cellMaterials[cid])) continue;
            const auto measures = detail::cellBoxNodeMeasures(mesh, cid);
            const Cell& cell = mesh.getCell(cid);
            for (std::size_t k = 0; k < measures.size(); ++k)
                avalancheBoxAreas[cell.node_ids[k]] += measures[k];
        }
    }
    const std::vector<Real> currentDensityAvalancheSourceIntegrals =
        detail::usesEdgeCurrentAvalancheSource(impactIonizationConfig)
        ? detail::currentDensityAvalancheSourceIntegrals(
            impactIonizationConfig,
            *impact,
            resolvedMobilityConfig,
            *mobility,
            edgeCells,
            mesh,
            doping,
            cellMaterials,
            sol.psi,
            sol.phin,
            sol.phip,
            sol.n,
            sol.p,
            effectiveNi,
            Vt,
            fieldFactor,
            carrierStatistics,
            densityOfStatesNc,
            densityOfStatesNv,
            sol.stateVariables == "potential_density")
        : std::vector<Real>{};
    for (Index i = 0; i < N; ++i) {
        const int row = static_cast<int>(i);
        const Real n = sol.n(row);
        const Real p = sol.p(row);
        const Real deltaEg = bgn->deltaEg(doping.totalImpurity(i), n, p);
        spaceCharge_cm3[i] = units.internalConcentrationToM3(
            p - n + doping.netDoping(i)) / 1.0e6;
        bandgapNarrowing_eV[i] = deltaEg;
        if (nodeMaterials[i].bandgap_eV.has_value() &&
            nodeMaterials[i].electron_affinity_eV.has_value()) {
            const Real affinity =
                *nodeMaterials[i].electron_affinity_eV + 0.5 * deltaEg;
            const Real materialBandgap = *nodeMaterials[i].bandgap_eV;
            const Real transportBandgap = materialBandgap - deltaEg;
            electronAffinity_eV[i] = affinity;
            bandGap_eV[i] = materialBandgap;
            // Vela uses zero as the global band-energy origin. Sentaurus
            // band energies are compared after removing their arbitrary
            // constant origin.
            conductionBandEnergy_eV[i] = -sol.psi(row) - affinity;
            valenceBandEnergy_eV[i] =
                conductionBandEnergy_eV[i] - transportBandgap;
        }
        // Use the same effective intrinsic density as the solver.  Rebuilding
        // it from DeltaEg alone drops the optional Fermi-statistics BGN
        // correction and makes exported SRH/Auger fields inconsistent with
        // the continuity equations even though EffectiveIntrinsicDensity is
        // exported correctly above.
        const Real ni = effectiveNi[i];
        // Match the cancellation-free source used by CoupledDDAssembler.
        // Re-forming n*p-ni^2 from rounded output densities can create a
        // completely artificial SRH rate in deep depletion.  Referenced
        // quasi-Fermi increments retain the sub-ulp carrier imbalance even
        // when the absolute contact bias is tens of volts.
        const Real electronQf = electronQfForDifferences(row)
            + (hasReferencedElectronQf
                ? sol.electronQuasiFermiReferenceAt(row) : 0.0);
        const Real holeQf = holeQfForDifferences(row)
            + (hasReferencedHoleQf
                ? sol.holeQuasiFermiReferenceAt(row) : 0.0);
        const GeneralizedSrhCarrierState srhState =
            generalizedSrhCarrierState(
                n, p, ni, densityOfStatesNc[i], densityOfStatesNv[i],
                holeQf - electronQf, Vt, carrierStatistics);
        if (!regionalStates.empty()) regionalStates[i] = srhState;
        srh[i] = srhRate(recombination, i, srhState);
        if (!recombinationMask[i]) srh[i]=0.;
        srh_cm3_s[i] =
            srh[i] * units.concentrationM3PerInternal() / 1.0e6;
        auger[i] = augerRate(recombination, i, srhState);
        if (!recombinationMask[i]) auger[i]=0.;
        auger_cm3_s[i] =
            auger[i] * units.concentrationM3PerInternal() / 1.0e6;
        bandToBandGeneration[i] = transportNodeAreas[i] > 0.0
            ? bandToBandSourceIntegrals[i] / transportNodeAreas[i]
            : 0.0;
        if (detail::usesEdgeCurrentAvalancheSource(impactIonizationConfig)) {
            const Real area = avalancheBoxAreas.empty() ? mesh.getNode(i).volume : avalancheBoxAreas[i];
            avalanche[i] = area > 0.0 ? currentDensityAvalancheSourceIntegrals[i] / area : 0.0;
        } else {
            avalanche[i] = detail::impactIonizationGenerationRate(
                impactIonizationConfig,
                *impact,
                resolvedMobilityConfig,
                *mobility,
                nodeCells,
                mesh,
                doping,
                cellMaterials,
                i,
                electricField_V_m[i],
                electronDrivingField_V_m[i],
                holeDrivingField_V_m[i],
                n,
                p);
        }
        const Real electronImpactField = detail::electronAvalancheDrivingField(
            impactIonizationConfig, electronDrivingField_V_m[i], electricField_V_m[i], n);
        const Real holeImpactField = detail::holeAvalancheDrivingField(
            impactIonizationConfig, holeDrivingField_V_m[i], electricField_V_m[i], p);
        electronImpactIonizationDrive[i] = std::abs(electronImpactField);
        holeImpactIonizationDrive[i] = std::abs(holeImpactField);
        electronAlphaAvalanche[i] = detail::nodeIonizationCoefficient(
            impactIonizationConfig, *impact, nodeCells, mesh, i, electronImpactField, true);
        holeAlphaAvalanche[i] = detail::nodeIonizationCoefficient(
            impactIonizationConfig, *impact, nodeCells, mesh, i, holeImpactField, false);
        const Real electronMobilityField = electronMobilityDrive_V_m[i];
        const Real holeMobilityField = holeMobilityDrive_V_m[i];
        electronHighFieldDrive_V_cm[i] = electronMobilityField * scaleToVcm;
        holeHighFieldDrive_V_cm[i] = holeMobilityField * scaleToVcm;
        // Only the legacy VTK writer exports low-field mobility and its limiter.
        if (!exportTdrVtu) {
            electronLowFieldMobility[i] = nodalMobility(i, CarrierType::Electron, 0.0, true);
            holeLowFieldMobility[i] = nodalMobility(i, CarrierType::Hole, 0.0, true);
        }
        electronMobility[i] = nodalMobility(i, CarrierType::Electron, electronMobilityField, false);
        holeMobility[i] = nodalMobility(i, CarrierType::Hole, holeMobilityField, false);
        electronMobility_cm2_V_s[i] =
            units.internalMobilityToM2PerVS(electronMobility[i]) * 1.0e4;
        holeMobility_cm2_V_s[i] =
            units.internalMobilityToM2PerVS(holeMobility[i]) * 1.0e4;
        if (electronLowFieldMobility[i] > 0.0)
            electronMobilityLimiter[i] = electronMobility[i] / electronLowFieldMobility[i];
        if (holeLowFieldMobility[i] > 0.0)
            holeMobilityLimiter[i] = holeMobility[i] / holeLowFieldMobility[i];
        const Real electronDriftScale = constants::q * electronMobility[i] * n / 1.0e4;
        const Real holeDriftScale = constants::q * holeMobility[i] * p / 1.0e4;
        electronDriftCurrentDensity_A_cm2[i] = Point3{
            electronDriftScale * electricFieldGradient_V_m[i].x(),
            electronDriftScale * electricFieldGradient_V_m[i].y(),
            0.0};
        electronCurrentDensity_A_cm2[i] = Point3{
            electronDriftScale * electronQfGradientVector_V_m[i].x(),
            electronDriftScale * electronQfGradientVector_V_m[i].y(),
            0.0};
        electronDiffusionCurrentDensity_A_cm2[i] =
            electronCurrentDensity_A_cm2[i] - electronDriftCurrentDensity_A_cm2[i];
        holeDriftCurrentDensity_A_cm2[i] = Point3{
            holeDriftScale * electricFieldGradient_V_m[i].x(),
            holeDriftScale * electricFieldGradient_V_m[i].y(),
            0.0};
        holeCurrentDensity_A_cm2[i] = Point3{
            holeDriftScale * holeQfGradientVector_V_m[i].x(),
            holeDriftScale * holeQfGradientVector_V_m[i].y(),
            0.0};
        holeDiffusionCurrentDensity_A_cm2[i] =
            holeCurrentDensity_A_cm2[i] - holeDriftCurrentDensity_A_cm2[i];
        totalCurrentDensity_A_cm2[i] = electronCurrentDensity_A_cm2[i] + holeCurrentDensity_A_cm2[i];
        electronVelocity[i] = electronMobility[i] * std::abs(electronImpactField);
        holeVelocity[i] = holeMobility[i] * std::abs(holeImpactField);
    }

    const Real alphaLengthUnitFactor =
        scaling.unitSystem().inverseLengthMInvPerInternal() *
        scaling.unitSystem().lengthMPerInternal();
    if (!triangleGssAvalancheRecords.empty()) {
        for (const auto& record : triangleGssAvalancheRecords) {
            const Real halfLength =
                0.5 * record.edgeLength * alphaLengthUnitFactor;
            electronIonIntegral[record.node0] += record.electronAlpha * halfLength;
            electronIonIntegral[record.node1] += record.electronAlpha * halfLength;
            holeIonIntegral[record.node0] += record.holeAlpha * halfLength;
            holeIonIntegral[record.node1] += record.holeAlpha * halfLength;
        }
    } else if (!sgAvalancheRecords.empty()) {
        for (const auto& record : sgAvalancheRecords) {
            const Real halfLength =
                0.5 * record.edgeLength * alphaLengthUnitFactor;
            electronIonIntegral[record.node0] += record.electronAlpha * halfLength;
            electronIonIntegral[record.node1] += record.electronAlpha * halfLength;
            holeIonIntegral[record.node0] += record.holeAlpha * halfLength;
            holeIonIntegral[record.node1] += record.holeAlpha * halfLength;
        }
    } else {
        for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
            const Edge& edge = mesh.getEdge(edgeId);
            const Real halfLength =
                0.5 * edge.length * alphaLengthUnitFactor;
            const Real electronAlpha =
                0.5 * (electronAlphaAvalanche[edge.n0] + electronAlphaAvalanche[edge.n1]);
            const Real holeAlpha =
                0.5 * (holeAlphaAvalanche[edge.n0] + holeAlphaAvalanche[edge.n1]);
            electronIonIntegral[edge.n0] += electronAlpha * halfLength;
            electronIonIntegral[edge.n1] += electronAlpha * halfLength;
            holeIonIntegral[edge.n0] += holeAlpha * halfLength;
            holeIonIntegral[edge.n1] += holeAlpha * halfLength;
        }
    }
    for (Index i = 0; i < N; ++i) {
        meanIonIntegral[i] = 0.5 * (electronIonIntegral[i] + holeIonIntegral[i]);
    }
    std::vector<PathIonizationSegment> pathIonizationSamples;
    if (!sgAvalancheRecords.empty()) {
        pathIonizationSamples.reserve(sgAvalancheRecords.size());
        for (const auto& record : sgAvalancheRecords) {
            pathIonizationSamples.push_back({
                record.edgeId,
                record.node0,
                record.node1,
                scaling.unitSystem().internalLengthToMeters(record.edgeLength),
                scaling.unitSystem().internalInverseLengthToMInv(record.electronAlpha),
                scaling.unitSystem().internalInverseLengthToMInv(record.holeAlpha),
                scaling.unitSystem().internalElectricFieldToVPerM(
                    std::abs(record.electricField))});
        }
    } else if (!triangleGssAvalancheRecords.empty()) {
        pathIonizationSamples.reserve(triangleGssAvalancheRecords.size());
        for (const auto& record : triangleGssAvalancheRecords) {
            pathIonizationSamples.push_back({
                record.edgeId,
                record.node0,
                record.node1,
                scaling.unitSystem().internalLengthToMeters(record.edgeLength),
                scaling.unitSystem().internalInverseLengthToMInv(record.electronAlpha),
                scaling.unitSystem().internalInverseLengthToMInv(record.holeAlpha),
                scaling.unitSystem().internalElectricFieldToVPerM(std::max(
                    std::abs(record.electronImpactField),
                    std::abs(record.holeImpactField)))});
        }
    } else {
        pathIonizationSamples.reserve(mesh.numEdges());
        for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
            const Edge& edge = mesh.getEdge(edgeId);
            if (!(edge.length > 0.0))
                continue;
            pathIonizationSamples.push_back({
                edgeId,
                edge.n0,
                edge.n1,
                scaling.unitSystem().internalLengthToMeters(edge.length),
                scaling.unitSystem().internalInverseLengthToMInv(
                    0.5 * (electronAlphaAvalanche[edge.n0] +
                           electronAlphaAvalanche[edge.n1])),
                scaling.unitSystem().internalInverseLengthToMInv(
                    0.5 * (holeAlphaAvalanche[edge.n0] +
                           holeAlphaAvalanche[edge.n1])),
                scaling.unitSystem().internalElectricFieldToVPerM(
                    std::abs(sol.psi(static_cast<int>(edge.n1)) -
                             sol.psi(static_cast<int>(edge.n0))) / edge.length)});
        }
    }
    const PathIonizationAnalysis pathIonization = analyzeIonizationPaths(
        static_cast<std::size_t>(N), sol.psi, pathIonizationSamples);
    writer.addNodeScalar("SRHRecombination", srh);
    writer.addNodeScalar("SRHRecombinationCm3PerS", srh_cm3_s);
    writer.addNodeScalar("AugerRecombination", auger);
    writer.addNodeScalar("AugerRecombinationCm3PerS", auger_cm3_s);
    writer.addNodeScalar("SpaceCharge", spaceCharge_cm3);
    writer.addNodeScalar("BandGap", bandGap_eV);
    writer.addNodeScalar("BandgapNarrowing", bandgapNarrowing_eV);
    writer.addNodeScalar("ElectronAffinity", electronAffinity_eV);
    writer.addNodeScalar("ConductionBandEnergy", conductionBandEnergy_eV);
    writer.addNodeScalar("ValenceBandEnergy", valenceBandEnergy_eV);
    writer.addNodeScalar("Band2BandGeneration", bandToBandGeneration);
    writer.addNodeScalar("AvalancheGeneration", avalanche);
    writer.addNodeVector("J_n_drift", electronDriftCurrentDensity_A_cm2);
    writer.addNodeVector("J_n_diffusion", electronDiffusionCurrentDensity_A_cm2);
    writer.addNodeVector("J_n_total", electronCurrentDensity_A_cm2);
    writer.addNodeVector("J_p_drift", holeDriftCurrentDensity_A_cm2);
    writer.addNodeVector("J_p_diffusion", holeDiffusionCurrentDensity_A_cm2);
    writer.addNodeVector("J_p_total", holeCurrentDensity_A_cm2);
    writer.addNodeVector("ElectronCurrentDensityVector", electronCurrentDensity_A_cm2);
    writer.addNodeVector("HoleCurrentDensityVector", holeCurrentDensity_A_cm2);
    writer.addNodeVector("TotalCurrentDensityVector", totalCurrentDensity_A_cm2);
    std::vector<Point3> sentaurusElectronCurrentDensity_A_cm2(
        N, Point3::Zero());
    std::vector<Point3> sentaurusHoleCurrentDensity_A_cm2(
        N, Point3::Zero());
    std::vector<Point3> sentaurusTotalCurrentDensity_A_cm2(
        N, Point3::Zero());
    std::vector<Real> sentaurusElectronEparallel_V_cm(N, 0.0);
    std::vector<Real> sentaurusHoleEparallel_V_cm(N, 0.0);
    for (Index node = 0; node < N; ++node) {
        // At the VTK boundary n/p, mobility and GradQuasiFermi are already in
        // cm^-3, cm^2/(V*s), and V/cm. Reconstruct conventional current in
        // A/cm^2 directly in those output units. The legacy current vectors
        // above retain their historical internal-unit diagnostic semantics.
        sentaurusElectronCurrentDensity_A_cm2[node] =
            electronQfGradientVector_V_cm[node] *
            (constants::q * electronMobility_cm2_V_s[node] *
             units.internalConcentrationToM3(sol.n(static_cast<int>(node))) / 1.0e6);
        sentaurusHoleCurrentDensity_A_cm2[node] =
            holeQfGradientVector_V_cm[node] *
            (constants::q * holeMobility_cm2_V_s[node] *
             units.internalConcentrationToM3(sol.p(static_cast<int>(node))) / 1.0e6);
        sentaurusTotalCurrentDensity_A_cm2[node] =
            sentaurusElectronCurrentDensity_A_cm2[node] +
            sentaurusHoleCurrentDensity_A_cm2[node];
        const Real electronCurrentMagnitude =
            sentaurusElectronCurrentDensity_A_cm2[node].norm();
        const Real holeCurrentMagnitude =
            sentaurusHoleCurrentDensity_A_cm2[node].norm();
        if (electronCurrentMagnitude > 0.0) {
            sentaurusElectronEparallel_V_cm[node] = std::abs(
                electricFieldVector_V_cm[node].dot(
                    sentaurusElectronCurrentDensity_A_cm2[node]) /
                electronCurrentMagnitude);
        }
        if (holeCurrentMagnitude > 0.0) {
            sentaurusHoleEparallel_V_cm[node] = std::abs(
                electricFieldVector_V_cm[node].dot(
                    sentaurusHoleCurrentDensity_A_cm2[node]) /
                holeCurrentMagnitude);
        }
    }
    writer.addNodeVector(
        "SentaurusElectronCurrentDensityVector",
        sentaurusElectronCurrentDensity_A_cm2);
    writer.addNodeVector(
        "SentaurusHoleCurrentDensityVector",
        sentaurusHoleCurrentDensity_A_cm2);
    writer.addNodeVector(
        "SentaurusTotalCurrentDensityVector",
        sentaurusTotalCurrentDensity_A_cm2);
    writer.addNodeScalar(
        "SentaurusElectronEparallel", sentaurusElectronEparallel_V_cm);
    writer.addNodeScalar(
        "SentaurusHoleEparallel", sentaurusHoleEparallel_V_cm);
    writer.addNodeVector(
        "NodeReconstructedElectronCurrentDensityVector",
        electronCurrentDensity_A_cm2);
    writer.addNodeVector(
        "NodeReconstructedHoleCurrentDensityVector",
        holeCurrentDensity_A_cm2);
    writer.addNodeVector(
        "NodeReconstructedTotalCurrentDensityVector",
        totalCurrentDensity_A_cm2);
    if (sgEdgeFluxDiagnostics != nullptr) {
        std::vector<Real> electronProjection_A_cm2(
            static_cast<std::size_t>(mesh.numEdges()), 0.0);
        std::vector<Real> holeProjection_A_cm2(
            static_cast<std::size_t>(mesh.numEdges()), 0.0);
        std::vector<bool> activeElectron(
            static_cast<std::size_t>(mesh.numEdges()), false);
        std::vector<bool> activeHole(
            static_cast<std::size_t>(mesh.numEdges()), false);
        for (const CoupledDDEdgeFluxDiagnostic& edge : *sgEdgeFluxDiagnostics) {
            if (edge.edgeId >= mesh.numEdges())
                throw std::out_of_range(
                    "writeDDSolutionVTK: SG diagnostic edge is outside the mesh.");
            const Real dualFace_m =
                units.internalLengthToMeters(edge.couple_m);
            if (!(dualFace_m > 0.0))
                continue;
            const std::size_t edgeId = static_cast<std::size_t>(edge.edgeId);
            electronProjection_A_cm2[edgeId] =
                -constants::q * edge.electronParticleLineFlux_per_m_s /
                dualFace_m / 1.0e4;
            holeProjection_A_cm2[edgeId] =
                constants::q * edge.holeParticleLineFlux_per_m_s /
                dualFace_m / 1.0e4;
            activeElectron[edgeId] = std::isfinite(
                electronProjection_A_cm2[edgeId]);
            activeHole[edgeId] = std::isfinite(
                holeProjection_A_cm2[edgeId]);
        }
        const auto nodeEdges = detail::buildNodeEdgeMap(mesh);
        std::vector<Point3> dualFaceElectronCurrent_A_cm2(
            N, Point3::Zero());
        std::vector<Point3> dualFaceHoleCurrent_A_cm2(
            N, Point3::Zero());
        std::vector<Point3> dualFaceTotalCurrent_A_cm2(
            N, Point3::Zero());
        for (Index node = 0; node < N; ++node) {
            const Point2 electron = detail::nodalDualFaceSgCurrentVector(
                node, nodeEdges, mesh,
                [&](Index edgeId) {
                    return electronProjection_A_cm2[static_cast<std::size_t>(edgeId)];
                },
                [&](Index edgeId) {
                    return activeElectron[static_cast<std::size_t>(edgeId)];
                });
            const Point2 hole = detail::nodalDualFaceSgCurrentVector(
                node, nodeEdges, mesh,
                [&](Index edgeId) {
                    return holeProjection_A_cm2[static_cast<std::size_t>(edgeId)];
                },
                [&](Index edgeId) {
                    return activeHole[static_cast<std::size_t>(edgeId)];
                });
            dualFaceElectronCurrent_A_cm2[node] =
                Point3{electron.x(), electron.y(), 0.0};
            dualFaceHoleCurrent_A_cm2[node] =
                Point3{hole.x(), hole.y(), 0.0};
            dualFaceTotalCurrent_A_cm2[node] =
                dualFaceElectronCurrent_A_cm2[node] +
                dualFaceHoleCurrent_A_cm2[node];
        }
        writer.addNodeVector(
            "DualFaceSgElectronCurrentDensityVector",
            dualFaceElectronCurrent_A_cm2);
        writer.addNodeVector(
            "DualFaceSgHoleCurrentDensityVector",
            dualFaceHoleCurrent_A_cm2);
        writer.addNodeVector(
            "DualFaceSgTotalCurrentDensityVector",
            dualFaceTotalCurrent_A_cm2);
        if (writeCellFirstSgCurrentDiagnostics) {
            const auto cellFirstElectron =
                detail::cellFirstAreaWeightedSgCurrentVectors(
                    mesh,
                    [&](Index edgeId) {
                        return electronProjection_A_cm2[
                            static_cast<std::size_t>(edgeId)];
                    },
                    [&](Index edgeId) {
                        return activeElectron[static_cast<std::size_t>(edgeId)];
                    });
            const auto cellFirstHole =
                detail::cellFirstAreaWeightedSgCurrentVectors(
                    mesh,
                    [&](Index edgeId) {
                        return holeProjection_A_cm2[
                            static_cast<std::size_t>(edgeId)];
                    },
                    [&](Index edgeId) {
                        return activeHole[static_cast<std::size_t>(edgeId)];
                    });
            std::vector<Point3> cellFirstElectron_A_cm2(
                N, Point3::Zero());
            std::vector<Point3> cellFirstHole_A_cm2(
                N, Point3::Zero());
            std::vector<Point3> cellFirstTotal_A_cm2(
                N, Point3::Zero());
            for (Index node = 0; node < N; ++node) {
                cellFirstElectron_A_cm2[node] = Point3{
                    cellFirstElectron[node].x(),
                    cellFirstElectron[node].y(),
                    0.0};
                cellFirstHole_A_cm2[node] = Point3{
                    cellFirstHole[node].x(),
                    cellFirstHole[node].y(),
                    0.0};
                cellFirstTotal_A_cm2[node] =
                    cellFirstElectron_A_cm2[node] +
                    cellFirstHole_A_cm2[node];
            }
            writer.addNodeVector(
                "CellFirstSgElectronCurrentDensityVector",
                cellFirstElectron_A_cm2);
            writer.addNodeVector(
                "CellFirstSgHoleCurrentDensityVector",
                cellFirstHole_A_cm2);
            writer.addNodeVector(
                "CellFirstSgTotalCurrentDensityVector",
                cellFirstTotal_A_cm2);
        }
    }
    writer.addNodeScalar("ElectronMobility", electronMobility);
    writer.addNodeScalar("HoleMobility", holeMobility);
    writer.addNodeScalar("ElectronMobilityCm2PerVs", electronMobility_cm2_V_s);
    writer.addNodeScalar("HoleMobilityCm2PerVs", holeMobility_cm2_V_s);
    writer.addNodeScalar(
        "NodeReconstructedElectronMobility", electronMobility);
    writer.addNodeScalar(
        "NodeReconstructedHoleMobility", holeMobility);
    writer.addNodeScalar("ElectronVelocity", electronVelocity);
    writer.addNodeScalar("HoleVelocity", holeVelocity);
    writer.addNodeScalar("ElectronAlphaAvalanche", electronAlphaAvalanche);
    writer.addNodeScalar("HoleAlphaAvalanche", holeAlphaAvalanche);
    writer.addNodeScalar("ElectronImpactIonizationDrive", electronImpactIonizationDrive);
    writer.addNodeScalar("HoleImpactIonizationDrive", holeImpactIonizationDrive);
    writer.addNodeScalar("ElectronIonIntegral", electronIonIntegral);
    writer.addNodeScalar("HoleIonIntegral", holeIonIntegral);
    writer.addNodeScalar("MeanIonIntegral", meanIonIntegral);
    writer.addNodeScalar(
        "ElectronPathIonIntegral", pathIonization.electronNodeValues);
    writer.addNodeScalar(
        "HolePathIonIntegral", pathIonization.holeNodeValues);
    writer.addNodeScalar(
        "MeanPathIonIntegral", pathIonization.meanNodeValues);
    writer.addNodeScalar(
        "LocalElectronAlphaLengthProxy", electronIonIntegral);
    writer.addNodeScalar(
        "LocalHoleAlphaLengthProxy", holeIonIntegral);
    writer.addNodeScalar(
        "LocalMeanAlphaLengthProxy", meanIonIntegral);
    writer.addNodeScalar("ElectronLowFieldMobility", electronLowFieldMobility);
    writer.addNodeScalar("HoleLowFieldMobility", holeLowFieldMobility);
    writer.addNodeScalar("ElectronHighFieldDrive", electronHighFieldDrive_V_cm);
    writer.addNodeScalar("HoleHighFieldDrive", holeHighFieldDrive_V_cm);
    writer.addNodeScalar("ElectronEparallel", electronHighFieldDrive_V_cm);
    writer.addNodeScalar("HoleEparallel", holeHighFieldDrive_V_cm);
    writer.addNodeScalar("ElectronMobilityLimiter", electronMobilityLimiter);
    writer.addNodeScalar("HoleMobilityLimiter", holeMobilityLimiter);

    if (!exportTdrVtu)
        return;

    // ------------------------------------------------------------------
    // TDR-named XML export (contract C6, docs/sentaurus_sdevice_workflow.md
    // section 3.3).  Every array is converted to the Appendix F unit listed
    // in tdrFieldCatalogue(); requested names that this build cannot provide
    // are reported through vtkOptions->skippedFields instead of being written.
    // ------------------------------------------------------------------
    TdrFieldSelection selection(vtkOptions->fields);
    VtuWriter vtu(mesh, vtkOptions->binary ? VtuWriter::Encoding::Binary
                                           : VtuWriter::Encoding::Ascii);
    for (const auto& [name, text] : vtkOptions->fieldDataStrings)
        vtu.addFieldString(name, text);
    for (const auto& [name, value] : vtkOptions->fieldDataValues)
        vtu.addFieldValue(name, value);

    const Real concentrationToCm3 = units.concentrationM3PerInternal() / 1.0e6;
    auto concentration = [&](const std::vector<Real>& internal) {
        std::vector<Real> out(internal.size());
        for (std::size_t i = 0; i < internal.size(); ++i)
            out[i] = internal[i] * concentrationToCm3;
        return out;
    };
    auto magnitudes = [&](const std::vector<Point3>& vectors) {
        std::vector<Real> out(vectors.size());
        for (std::size_t i = 0; i < vectors.size(); ++i)
            out[i] = vectors[i].norm();
        return out;
    };
    auto unitOf = [](const std::string& tdrName) {
        const TdrFieldSpec* spec = tdrFieldSpec(tdrName);
        return spec != nullptr ? spec->unit : std::string("1");
    };
    auto scalar = [&](const std::string& tdrName, const std::vector<Real>& values) {
        if (!selection.wantsScalar(tdrName))
            return;
        vtu.addPointScalar(tdrName, unitOf(tdrName), values);
        selection.markProvided(tdrName, false);
    };
    auto vector = [&](const std::string& tdrName, const std::vector<Point3>& values) {
        // Sentaurus writes one data set per name; the vector form carries the
        // magnitude implicitly, so a request for both yields the vector only.
        if (selection.wantsVector(tdrName)) {
            vtu.addPointVector(tdrName, unitOf(tdrName), values);
            selection.markProvided(tdrName, true);
            selection.markProvided(tdrName, false);
        } else if (selection.wantsScalar(tdrName)) {
            vtu.addPointScalar(tdrName, unitOf(tdrName), magnitudes(values));
            selection.markProvided(tdrName, false);
        }
    };

    std::vector<Real> donors_internal(N, 0.0);
    std::vector<Real> acceptors_internal(N, 0.0);
    for (Index i = 0; i < N; ++i) {
        donors_internal[i] = doping.donors(i);
        acceptors_internal[i] = doping.acceptors(i);
    }
    std::vector<Real> electronVelocity_cm_s(N, 0.0);
    std::vector<Real> holeVelocity_cm_s(N, 0.0);
    std::vector<Real> totalRecombination_cm3_s(N, 0.0);
    std::vector<Real> effectiveBandGap_eV(N, std::numeric_limits<Real>::quiet_NaN());
    std::vector<Real> bandToBandGeneration_cm3_s = concentration(bandToBandGeneration);
    std::vector<Real> avalanche_cm3_s = concentration(avalanche);
    std::vector<Real> electronAlpha_cm(N, 0.0);
    std::vector<Real> holeAlpha_cm(N, 0.0);
    for (Index i = 0; i < N; ++i) {
        // v = mu * F with mu in cm^2/(V s) and the impact-ionization drive in V/cm.
        electronVelocity_cm_s[i] =
            electronMobility_cm2_V_s[i] * electronImpactIonizationDrive[i] * scaleToVcm;
        holeVelocity_cm_s[i] =
            holeMobility_cm2_V_s[i] * holeImpactIonizationDrive[i] * scaleToVcm;
        totalRecombination_cm3_s[i] = srh_cm3_s[i] + auger_cm3_s[i] -
            bandToBandGeneration_cm3_s[i] - avalanche_cm3_s[i];
        effectiveBandGap_eV[i] = bandGap_eV[i] - bandgapNarrowing_eV[i];
        electronAlpha_cm[i] = units.internalInverseLengthToMInv(electronAlphaAvalanche[i]) / 100.0;
        holeAlpha_cm[i] = units.internalInverseLengthToMInv(holeAlphaAvalanche[i]) / 100.0;
    }

    scalar("ElectrostaticPotential", toVec(sol.psi));
    if (vtkOptions->electronQuantumPotentialEnabled && selection.wantsScalar("eQuantumPotential") &&
        sol.electronQuantumPotential.size() == static_cast<Eigen::Index>(N) &&
        sol.electronQuantumPotential.allFinite())
        scalar("eQuantumPotential", toVec(sol.electronQuantumPotential));
    scalar("eQuasiFermiPotential", toVec(sol.phin));
    scalar("hQuasiFermiPotential", toVec(sol.phip));
    scalar("eDensity", concentration(toVec(sol.n)));
    scalar("hDensity", concentration(toVec(sol.p)));
    scalar("DopingConcentration", concentration(netDop));
    scalar("DonorConcentration", concentration(donors_internal));
    scalar("AcceptorConcentration", concentration(acceptors_internal));
    scalar("SpaceCharge", spaceCharge_cm3);
    if (vtkOptions->averageBoxElectricField &&
        (selection.wantsVector("ElectricField") || selection.wantsScalar("ElectricField"))) {
        const auto recovered = computeNodeElectricFieldAverageBox(mesh, sol.psi);
        std::vector<Point3> display(N);
        for (Index i = 0; i < N; ++i) {
            const auto field = fieldForMaterialOrPrimary(mesh, recovered[i], "Si");
            const Real scale = fieldFactor * scaleToVcm;
            display[i] = Point3{field.x() * scale, field.y() * scale, 0.0};
        }
        vector("ElectricField", display);
    } else {
        vector("ElectricField", electricFieldVector_V_cm);
    }
    // Export the element transport mobility separately from the historical
    // nodal fields used by the current and velocity diagnostics above.
    const bool box = vtkOptions->boxTransport;
    if (box) {
        const auto& averaging = resolvedMobilityConfig.edgeAveraging;
        if ((averaging != "element_box_phumob" && averaging != "element_box") ||
            carrierStatistics.model != "boltzmann")
            throw std::invalid_argument("Box VTU output requires element box transport and Boltzmann statistics");
        if (usesMasettiElementHighField(resolvedMobilityConfig))
            detail::updateElementHighFieldGeometry(resolvedMobilityConfig, mesh, edgeCells, cellMaterials);
    }
    const bool currents = box && (selection.wantsVector("eCurrentDensity") ||
        selection.wantsVector("hCurrentDensity") || selection.wantsVector("TotalCurrentDensity") ||
        selection.wantsVector("ConductionCurrentDensity") || selection.wantsScalar("eCurrentDensity") ||
        selection.wantsScalar("hCurrentDensity") || selection.wantsScalar("TotalCurrentDensity") ||
        selection.wantsScalar("ConductionCurrentDensity"));
    if (currents || ((box || resolvedMobilityConfig.edgeAveraging == "element_box_phumob") &&
        (selection.wantsScalar("eMobility") || selection.wantsScalar("hMobility")))) {
        const detail::EdgeMobilityCarrierState state{
            0., 0., 0., 0., &sol.n, &sol.p, &sol.phin, &sol.phip};
        std::vector<Real> weights(N), electrons(N), holes(N);
        std::vector<Real> volume(currents ? N : 0);
        std::vector<Point3> jn(volume.size(), Point3::Zero()), jp(volume.size(), Point3::Zero());
        std::array<detail::PhuMobNodeTable, 2> samples;
        const bool phumob = resolvedMobilityConfig.edgeAveraging == "element_box_phumob";
        if (phumob)
            for (auto& table : samples) table.resize(N, resolvedMobilityConfig);
        for (Index cid = 0; cid < mesh.numCells(); ++cid) {
            const Material& material = cellMaterials[cid];
            if (!detail::isTransportMaterial(material)) continue;
            const Cell& cell = mesh.getCell(cid);
            const Real area = detail::triangleArea(mesh, cell);
            if (!(area > 0.) || !std::isfinite(area))
                throw std::invalid_argument("VTU mobility requires positive finite triangle areas");
            const Real w = 1. / area;
            auto value = [&](CarrierType carrier) {
                const Real mu = detail::elementBoxCellMobility(
                    mesh, doping, *mobility, material, cid, carrier,
                    &resolvedMobilityConfig, &state, &sol.psi, nullptr,
                    phumob ? &samples[carrier == CarrierType::Electron ? 0 : 1] : nullptr);
                return units.internalMobilityToM2PerVS(mu) * 1.e4;
            };
            const Real mn = value(CarrierType::Electron), mp = value(CarrierType::Hole);
            if (currents) {
                const auto n = boxCurrentVector(mesh, cid, units, Vt, mn * 1.e-4, -1., sol.n, electronQfForDifferences);
                const auto p = boxCurrentVector(mesh, cid, units, Vt, mp * 1.e-4, 1., sol.p, holeQfForDifferences);
                const auto measure = detail::cellBoxNodeMeasures(mesh, cid);
                for (int k = 0; k < 3; ++k) {
                    const auto i = cell.node_ids[k];
                    volume[i] += measure[k];
                    jn[i] += measure[k] * n;
                    jp[i] += measure[k] * p;
                }
            }
            for (Index i : cell.node_ids) {
                weights[i] += w;
                electrons[i] += w * mn;
                holes[i] += w * mp;
            }
        }
        for (Index i = 0; i < N; ++i) {
            if (currents) {
                if (volume[i] > 0.) {
                    jn[i] /= volume[i];
                    jp[i] /= volume[i];
                }
                sentaurusElectronCurrentDensity_A_cm2[i] = jn[i];
                sentaurusHoleCurrentDensity_A_cm2[i] = jp[i];
                sentaurusTotalCurrentDensity_A_cm2[i] = jn[i] + jp[i];
            }
            if (weights[i] == 0.) continue;
            electronMobility_cm2_V_s[i] = electrons[i] / weights[i];
            holeMobility_cm2_V_s[i] = holes[i] / weights[i];
        }
    }
    vector("eCurrentDensity", sentaurusElectronCurrentDensity_A_cm2);
    vector("hCurrentDensity", sentaurusHoleCurrentDensity_A_cm2);
    vector("TotalCurrentDensity", sentaurusTotalCurrentDensity_A_cm2);
    vector("ConductionCurrentDensity", sentaurusTotalCurrentDensity_A_cm2);
    const bool sideMobility = !regionalStates.empty() && resolvedMobilityConfig.hasRegionalMobility();
    // Even a common ionization law can give different local source integrals
    // on either side when the transport model changes at the interface.
    const bool sideAvalanche = !regionalStates.empty() && impactIonizationConfig.model != "none";
    // Retain the original nodal projection for VTU viewers. Region-aware
    // consumers use the side values below, including at shared vertices.
    scalar("eMobility", electronMobility_cm2_V_s);
    scalar("hMobility", holeMobility_cm2_V_s);
    scalar("eVelocity", electronVelocity_cm_s);
    scalar("hVelocity", holeVelocity_cm_s);
    if (selection.wantsScalar("eLifetime") || selection.wantsScalar("hLifetime") ||
        !regionalStates.empty()) {
        const auto& active = recombinationConfig.activeMaterials;
        const RegionalFields regional(mesh, cellMaterials, recombinationConfig, [&](const Region& region) {
            return active.empty() || std::find(active.begin(), active.end(), region.material) != active.end();
        });
        regional.lifetimes(vtu, selection, recombination, [&](const RecombinationModel& model, Index i) {
            const auto impurity = model.srhDopingConcentration(doping.donors(i), doping.acceptors(i));
            return std::array{model.electronLifetime(impurity), model.holeLifetime(impurity)};
        });
        if (!regionalStates.empty()) {
            const auto scale = units.concentrationM3PerInternal() / 1.e6;
            const auto enabled = [](const auto&) { return true; };
            if (sideMobility && (selection.wantsScalar("eMobility") || selection.wantsScalar("hMobility"))) {
                std::vector<std::vector<Index>> adjacent(N);
                for (const auto name : {"eMobility", "hMobility"}) {
                    const bool electron = name[0] == 'e';
                    regional.publish(vtu, selection, recombination, name, enabled, [&](const auto&, Index i, Index r) {
                        auto& ids = adjacent[i];
                        ids.clear();
                        for (const auto cell : nodeCells[i])
                            if (mesh.getCell(cell).region_id == r) ids.push_back(cell);
                        const auto mu = detail::nodeMobility(adjacent, mesh, doping, *mobility, cellMaterials, i,
                            electron ? CarrierType::Electron : CarrierType::Hole,
                            electron ? electronMobilityDrive_V_m[i] : holeMobilityDrive_V_m[i],
                            &resolvedMobilityConfig, sol.n[i], sol.p[i]);
                        return units.internalMobilityToM2PerVS(mu) * 1.e4;
                    });
                }
            }
            std::map<std::pair<Index, Index>, Real> integrals;
            if (sideAvalanche && (selection.wantsScalar("AvalancheGeneration") ||
                                  selection.wantsScalar("TotalRecombination")))
                integrals = detail::regionalAvalancheIntegrals(mesh, edgeCells, impactIonizationConfig,
                                                                *impact, sgAvalancheRecords);
            const auto generation = [&](Index i, Index r) {
                if (!sideAvalanche) return avalanche_cm3_s[i];
                const auto it = integrals.find({r, i});
                return it == integrals.end() ? 0. : it->second / regional.nodeVolume(r, i, mesh) * scale;
            };
            if (sideAvalanche) {
                regional.publish(vtu, selection, recombination, "AvalancheGeneration", enabled,
                    [&](const auto&, Index i, Index r) { return generation(i, r); });
                for (const auto name : {"eAlphaAvalanche", "hAlphaAvalanche"}) {
                    regional.publish(vtu, selection, recombination, name, enabled, [&](const auto&, Index i, Index r) {
                        const auto& cell = mesh.getCell(mesh.getRegion(r).cell_ids.at(0));
                        const auto& law = detail::cellIonizationLaw(impactIonizationConfig, *impact, mesh, cell);
                        const auto alpha = name[0] == 'e' ? law.electronCoefficient(electronImpactIonizationDrive[i])
                                                         : law.holeCoefficient(holeImpactIonizationDrive[i]);
                        return units.internalInverseLengthToMInv(alpha) / 100.;
                    });
                }
            }
            regional.publish(vtu, selection, recombination, "srhRecombination",
                [](const auto& model) { return model.srhEnabled(); },
                [&](const auto& model, Index i, Index) { return srhRate(model, i, regionalStates[i]) * scale; });
            regional.publish(vtu, selection, recombination, "AugerRecombination",
                [](const auto& model) { return model.augerEnabled(); },
                [&](const auto& model, Index i, Index) { return augerRate(model, i, regionalStates[i]) * scale; });
            regional.publish(vtu, selection, recombination, "TotalRecombination",
                enabled, [&](const auto& model, Index i, Index r) {
                    return (srhRate(model, i, regionalStates[i]) + augerRate(model, i, regionalStates[i])) * scale
                        - bandToBandGeneration_cm3_s[i] - generation(i, r);
                });
        }
    }
    if (regionalStates.empty()) {
        scalar("srhRecombination", srh_cm3_s);
        scalar("AugerRecombination", auger_cm3_s);
    }
    scalar("Band2BandGeneration", bandToBandGeneration_cm3_s);
    scalar("AvalancheGeneration", avalanche_cm3_s);
    if (regionalStates.empty()) scalar("TotalRecombination", totalRecombination_cm3_s);
    scalar("eAlphaAvalanche", electronAlpha_cm);
    scalar("hAlphaAvalanche", holeAlpha_cm);
    scalar("eIonIntegral", electronIonIntegral);
    scalar("hIonIntegral", holeIonIntegral);
    scalar("MeanIonIntegral", meanIonIntegral);
    scalar("BandGap", bandGap_eV);
    scalar("BandgapNarrowing", bandgapNarrowing_eV);
    scalar("EffectiveBandGap", effectiveBandGap_eV);
    scalar("ElectronAffinity", electronAffinity_eV);
    scalar("ConductionBandEnergy", conductionBandEnergy_eV);
    scalar("ValenceBandEnergy", valenceBandEnergy_eV);
    if (selection.wantsScalar("IntrinsicDensity"))
        scalar("IntrinsicDensity", concentration(detail::buildNodeNi(mesh, matdb, temperature_K)));
    if (selection.wantsScalar("LatticeTemperature"))
        scalar("LatticeTemperature", std::vector<Real>(N, temperature_K));
    scalar("EffectiveIntrinsicDensity", concentration(effectiveNi));
    scalar("eEffectiveStateDensity", concentration(densityOfStatesNc));
    scalar("hEffectiveStateDensity", concentration(densityOfStatesNv));
    scalar("eEparallel", electronHighFieldDrive_V_cm);
    scalar("hEparallel", holeHighFieldDrive_V_cm);
    scalar("eEnormal", nodeSurfaceNormalField_V_cm);
    scalar("hEnormal", nodeSurfaceNormalField_V_cm);
    vector("eGradQuasiFermi", electronQfGradientVector_V_cm);
    vector("hGradQuasiFermi", holeQfGradientVector_V_cm);

    if (vtkOptions->skippedFields != nullptr) {
        for (const std::string& name : selection.skipped())
            vtkOptions->skippedFields->push_back(name);
    }
    vtu.write(filename);
}

} // namespace vela
