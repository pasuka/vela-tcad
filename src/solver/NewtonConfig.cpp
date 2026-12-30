#include "vela/solver/NewtonSolver.h"
#include "RegionalPhysicsRules.h"
#include "vela/equation/AvalancheOptions.h"
#include "vela/physics/CarrierStatistics.h"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vela {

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

std::string normalizeToken(std::string value)
{
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char ch) {
        if (ch == '-' || std::isspace(ch))
            return static_cast<char>('_');
        return static_cast<char>(std::tolower(ch));
    });
    return value;
}

std::string canonicalContactBoundaryReconstruction(const std::string& raw)
{
    const std::string mode = normalizeToken(raw);
    if (mode == "dominant_signed_contact_mean" || mode == "dominant_signed_region")
        return "dominant_signed_contact_mean";
    if (mode == "legacy_node_local" || mode == "node_local")
        return "legacy_node_local";
    throw std::invalid_argument(
        "newtonConfigFromJson: contact_boundary_reconstruction must be "
        "'dominant_signed_contact_mean' or 'legacy_node_local'.");
}

std::string canonicalMinorityRelaxationContactSide(const std::string& raw)
{
    const std::string mode = normalizeToken(raw);
    if (mode == "p_contact_only" || mode == "p_contact" || mode == "p")
        return "p_contact_only";
    if (mode == "n_contact_only" || mode == "n_contact" || mode == "n")
        return "n_contact_only";
    if (mode == "both_contacts" || mode == "both" || mode == "all_contacts")
        return "both_contacts";
    throw std::invalid_argument(
        "newtonConfigFromJson: "
        "contact_boundary_minority_electron_relaxation_contact_side must be "
        "'p_contact_only', 'n_contact_only', or 'both_contacts'.");
}

Real clampMinorityRelaxationStrength(Real value)
{
    if (!std::isfinite(value) || value < 0.0 || value > 1.0) {
        throw std::invalid_argument(
            "newtonConfigFromJson: contact_boundary_minority_electron_relaxation_strength "
            "must be finite and lie in [0, 1].");
    }
    return value;
}

void validateResidualWeights(
    Real psi,
    Real phin,
    Real phip,
    const char* context)
{
    const bool allFinite = std::isfinite(psi) && std::isfinite(phin) && std::isfinite(phip);
    const bool allNonnegative = psi >= 0.0 && phin >= 0.0 && phip >= 0.0;
    const bool anyEnabled = psi > 0.0 || phin > 0.0 || phip > 0.0;
    if (!allFinite || !allNonnegative || !anyEnabled) {
        throw std::invalid_argument(
            std::string(context)
            + ": residual_weights values must be finite, nonnegative, "
              "and leave at least one block enabled.");
    }
}

void resolveFermiSgDefault(NewtonConfig& config)
{
    auto& statistics = config.carrierStatistics;
    if (statistics.sgFormulation != FermiSgFormulation::Automatic)
        return;
    const bool classicalFermi = statistics.model == "fermi_dirac" &&
        config.coupledOperator == "legacy" && config.impactIonization.model == "none" &&
        !config.electronQuantumPotential.enabled;
    statistics.sgFormulation = classicalFermi
        ? FermiSgFormulation::EffectivePotential
        : FermiSgFormulation::GeneralizedEinstein;
}

// One coordinate policy for JSON, direct C++ construction and CMD execution.
// Positive populations and equation gates are not QF trust-region controls.
void resolvePopulationDefaults(NewtonConfig& c) {
    if(c.stateVariables.empty())c.stateVariables=c.coupledOperator=="bvmethods_tri3_qf"?"potential_density":"potential_quasi_fermi";
    const bool population=c.stateVariables=="potential_density";
    const bool bvPopulation=population && c.coupledOperator=="bvmethods_tri3_qf";
    if(c.populationMinimumDensity_cm3==-1.)c.populationMinimumDensity_cm3=bvPopulation?1e-100:0.;
    if(c.populationDerivativeRecovery.empty())c.populationDerivativeRecovery=bvPopulation?"after_protection":"full";
    if(c.primaryVariableCoordinates.empty())c.primaryVariableCoordinates=bvPopulation?"unit":"physical";
    if(c.populationStoppingRule.empty())c.populationStoppingRule=bvPopulation?"native_approx":"legacy";
    if(c.primaryVariableCoordinates!="physical"&&c.primaryVariableCoordinates!="unit")
        throw std::invalid_argument("primary_variable_coordinates must be physical or unit");
    if(c.populationStoppingRule!="legacy"&&c.populationStoppingRule!="native_approx")
        throw std::invalid_argument("population_stopping_rule must be legacy or native_approx");
    if(!population&&(c.primaryVariableCoordinates!="physical"||c.populationStoppingRule!="legacy"))
        throw std::invalid_argument("Unit primary coordinates and native_approx stopping require potential_density");
}

void validatePopulationNumerics(const NewtonConfig& c)
{
    if (c.coupledOperator != "bvmethods_tri3_qf" && c.bvMethodsNumerics != BvMethodsNumericalOptions{})
        throw std::invalid_argument("bvmethods_numerics requires bvmethods_tri3_qf");
    if (c.coupledOperator == "bvmethods_tri3_qf" && c.populationSgCurrent == "band_population" &&
        (c.carrierStatistics.model != "fermi_dirac_joyce_dixon" ||
         c.bvMethodsNumerics.avalancheCurrent != BvMethodsAvalancheCurrent::RepresentativeVertex))
        throw std::invalid_argument("band_population requires Joyce-Dixon and representative-vertex avalanche current");
    if (c.populationLinearDefect != "mp100" && c.populationLinearDefect != "eft")
        throw std::invalid_argument("population_linear_defect must be mp100 or eft");
    if (c.populationLinearDefect == "eft" &&
        (c.stateVariables != "potential_density" || c.coupledOperator != "legacy" ||
         c.primaryVariableCoordinates != "unit"))
        throw std::invalid_argument("population_linear_defect=eft requires legacy Unit population coordinates");
    if(c.populationWriteback!="independent" && c.populationWriteback!="boltzmann_psi_compensated")
        throw std::invalid_argument("unknown population_writeback");
    if(c.populationWriteback!="independent" &&
       (c.stateVariables!="potential_density" || c.coupledOperator!="legacy" ||
        c.carrierStatistics.model!="boltzmann"))
        throw std::invalid_argument("population_writeback compensation requires legacy Boltzmann potential_density");
    if (c.compensatedPopulationState &&
        (c.stateVariables != "potential_density" || c.coupledOperator != "legacy" ||
         (c.carrierStatistics.model != "boltzmann" &&
          c.electronQuantumPotential.couplingMode != "monolithic_box" &&
          !(c.carrierStatistics.model == "fermi_dirac" &&
            c.carrierStatistics.sgFormulation == FermiSgFormulation::EffectivePotential &&
            !c.electronQuantumPotential.enabled && c.impactIonization.model == "none")) ||
         !c.inputScaling.isUnitScaling() || c.primaryVariableCoordinates != "unit" ||
         c.contactBoundaryMinorityElectronRelaxation))
        throw std::invalid_argument(
            "Compensated population requires legacy Unit density coordinates and no minority-contact relaxation; classical transport requires Boltzmann statistics or effective-potential integral Fermi-Dirac without avalanche");
    if (c.electronQuantumPotential.couplingMode == "monolithic_box") {
        const auto& dg = c.electronQuantumPotential;
        if (c.coupledOperator != "legacy" || c.splitDDState ||
            (c.stateVariables == "potential_density" &&
             (c.primaryVariableCoordinates != "unit" || !c.inputScaling.isUnitScaling())) ||
            !dg.enabled || !dg.includeInsulators || dg.globalDiscretization != "sentaurus_box" ||
            dg.formulation != "potential_based" || dg.transportCoupling != "direct_band_edge" ||
            c.blockAbsoluteConvergence.mode == "enforce" ||
            c.carrierRowConvergence.mode == "enforce" || c.globalContinuityClosure.mode == "enforce" ||
            c.impactIonization.model != "none" || c.bandToBand.model != "none")
            throw std::invalid_argument("monolithic_box requires legacy DD with the global fitted DG box, no avalanche/BTBT or enforced DD block diagnostics, and Unit scaling for population coordinates");
    }
    const bool pairedAvalancheInitialization =
        c.poissonElectronInitialization &&
        c.impactIonization.model == "van_overstraeten" &&
        c.impactIonization.drivingForce == "quasi_fermi_gradient" &&
        c.impactIonization.currentApproximation == "phumob_element_sg_best_vertex" &&
        c.impactIonization.sourceJacobianMode == "local_ad" &&
        c.mobility.model == "phumob_field_lombardi" &&
        c.mobility.edgeAveraging == "element_box_phumob" &&
        c.mobility.usesInterfaceParallelHighField();
    if (c.poissonElectronInitialization &&
        (c.stateVariables != "potential_density" || c.coupledOperator != "legacy" ||
         c.primaryVariableCoordinates != "unit" || !c.inputScaling.isUnitScaling() ||
         c.carrierStatistics.model != "boltzmann" || c.compensatedPopulationState ||
         c.splitDDState || c.electronQuantumPotential.enabled ||
         (c.impactIonization.model != "none" && !pairedAvalancheInitialization) ||
         c.bandToBand.model != "none" || c.populationWriteback != "independent" || c.populationStoppingRule != "native_approx" ||
         c.blockAbsoluteConvergence.mode == "enforce" || c.carrierRowConvergence.mode == "enforce" ||
         c.globalContinuityClosure.mode == "enforce"))
        throw std::invalid_argument("poisson_electron_initialization requires classical legacy Boltzmann "
            "Unit population Newton without BTBT or enforced continuity gates. Only the interface-parallel PhuMob paired SG avalanche profile is supported");
    if (c.stateVariables != "potential_density")
        return;
    for(double v:{c.populationMinimumDensity_cm3,c.populationPredictorLowDensity_cm3})
        if(!std::isfinite(v)||v<0.)throw std::invalid_argument("population density limits must be finite and nonnegative");
    if((c.populationMinimumDensity_cm3!=0.||c.populationPredictorLowDensity_cm3!=0.||c.populationUpdate.minimumDensity!=0.)&&c.stateVariables!="potential_density")
        throw std::invalid_argument("population density limits require potential_density");
    validatePopulationUpdate(c.populationUpdate);
    const auto reject=[](bool active,const char* option) {
        if(active)throw std::invalid_argument(std::string("potential_density does not support ")+option);
    };
    reject(c.splitDDState ||
        (c.electronQuantumPotential.enabled && c.electronQuantumPotential.couplingMode != "monolithic_box"),
        "split or quantum state formulations");
    const bool legacyFieldRecovery = c.populationDerivativeRecovery == "after_protection" &&
        c.mobility.model == "constant_field" && c.mobility.jacobianFieldDerivatives &&
        c.impactIonization.model == "none" && c.primaryVariableCoordinates == "unit" &&
        c.populationUpdate.protection == "local_nonpositive" && !c.lineSearch &&
        !c.bankRose.enabled && !c.electronQuantumPotential.enabled;
    reject(c.coupledOperator=="legacy" && (c.populationSgCurrent!="quasi_fermi" ||
        (c.populationDerivativeRecovery!="full" && !legacyFieldRecovery)), "unsupported legacy SG or derivative recovery");
    reject(c.poissonResidualPrecision!="double" || c.populationStepFraction!=0.,
        "QF Poisson arithmetic or QF population-step control");
    reject(c.bankRose.enabled && (c.coupledOperator != "legacy" ||
        c.carrierStatistics.model != "boltzmann" || c.primaryVariableCoordinates != "unit" ||
        c.compensatedPopulationState || c.electronQuantumPotential.enabled ||
        (c.impactIonization.model != "none" && !pairedAvalancheInitialization) ||
        c.populationStoppingRule != "native_approx"),
        "Bank-Rose outside the classical Unit fixed-voltage path");
    reject(c.globalContinuityClosure.linearSystemStabilization!="off" ||
        c.globalContinuityClosure.feasibilityRestoration!="off", "QF closure replacement/restoration");
    reject(c.quasiFermiUpdateLimit_V!=0. || c.quasiFermiUpdateLimitMinority_V!=0.,"QF voltage update caps");
    reject(c.maxUpdate!=0.,"max_update on mixed potential/concentration units");
    reject(c.quasiFermiReference!="none" || c.quasiFermiRecenterOnInitialState || c.quasiFermiRecenterOnStall,
        "QF reference/recentering");
    reject(c.quasiFermiUpdateLimitMode!="componentwise_poisson_recorrect" ||
        c.quasiFermiTrustRegionGrowthFactor!=1. || c.quasiFermiTrustRegionMaxMultiplier!=1. ||
        c.quasiFermiTrustRegionExpansionThreshold!=.75 || c.quasiFermiTrustRegionShrinkFactor!=1. ||
        c.quasiFermiTrustRegionMinMultiplier!=1.,"QF trust-region controls");
    reject(c.contactMajorityQfBranchDropLimit_V!=0.,"contact-majority QF branch stopping");
    reject(c.carrierRowRecovery.mode!="off" || c.continuityRowScaling.enabled ||
        c.carrierRegularizationScale!=0. || c.carrierDiagonalFloor.enabled,
        "legacy carrier recovery/scaling/regularization");
    reject(c.linearEquilibration.mode!="off", "legacy linear_equilibration (population columns have their own scaling)");
    reject(c.jacobian!="analytic", "legacy finite-difference Jacobian selection");
    reject(c.stableMeritComparison || c.carrierRowQualifiedStallAcceptance,
        "legacy merit/stall acceptance");
    reject(c.lineSearch && c.lineSearchMode!="merit", "legacy block_filter line search");
}

void validateNumericalPrecisionOptions(const NewtonConfig& cfg)
{
    validateBankRoseConfig(cfg.bankRose);
    if (cfg.bankRose.enabled && (cfg.lineSearch || cfg.lineSearchMode != "merit" ||
        cfg.dampingFactor != 1.0 || cfg.stableMeritComparison))
        throw std::invalid_argument("bank_rose requires line_search=false, line_search_mode=merit, "
            "damping_factor=1 and stable_merit_comparison=false; its decrease test must not be replaced.");
    if (cfg.poissonResidualPrecision != "double" && cfg.poissonResidualPrecision != "binary128")
        throw std::invalid_argument("poisson_residual_precision must be double or binary128.");
    if (cfg.poissonResidualPrecision == "binary128" &&
        (cfg.carrierStatistics.model != "boltzmann" || cfg.electronQuantumPotential.enabled))
        throw std::invalid_argument("binary128 Poisson residual requires classical Boltzmann statistics without a quantum potential.");
    if (cfg.stableMeritComparison &&
        (cfg.lineSearchMode != "merit" || cfg.globalContinuityClosure.mode != "off"))
        throw std::invalid_argument("stable_merit_comparison requires merit line search and global continuity merit off.");
}
} // namespace

RecombinationModelConfig NewtonConfig::sourceConfig() const
{
    auto result = recombinationModelConfig(recombination, taun, taup, srhDopingDependence);
    result.activeMaterials = recombinationMaterials;
    result.volumePolicy = recombinationVolumePolicy;
    result.augerCn = augerCn;
    result.augerCp = augerCp;
    result.augerDensityDependence = augerDensityDependence;
    result.augerWithGeneration = augerWithGeneration;
    result.augerExcessProduct = augerExcessProduct;
    result.bandToBand = bandToBand;
    result.regions = regionalRecombination;
    return result;
}

// Use the same unit conversions and validation as the parent solver. Local
// blocks can replace coefficients, never change the global discretization.
static void requireRegionNumber(const nlohmann::json& value, const std::string& key, bool zero)
{
    if (!value.is_number() || !std::isfinite(value.get<Real>()) ||
        (zero ? value.get<Real>() < 0 : value.get<Real>() <= 0))
        throw std::invalid_argument("Invalid regional coefficient: " + key);
}

static void parseRegionalTransport(const nlohmann::json& parent, const nlohmann::json& local,
                                   const std::string& name, NewtonConfig& cfg, UnitScalingConfig scaling)
{
    if (!local.is_object() || local.empty())
        throw std::invalid_argument("Regional mobility requires coefficients");
    const auto& global = cfg.mobility.model;
    const auto model = local.value("model", global);
    if ((model != "constant" && model != "constant_field" && model != "masetti" && model != "masetti_field") ||
        (model.starts_with("masetti") && !global.starts_with("masetti")) ||
        (model.ends_with("_field") && !global.ends_with("_field")))
        throw std::invalid_argument("Regional mobility model outside solver selection: " + model);
    auto merged = parent.value("mobility", nlohmann::json::object());
    if (merged.is_string()) merged = nlohmann::json{{"model", model}};
    for (const auto& [key, value] : local.items()) {
        if (key == "model") continue;
        if (!key.starts_with("electron_") && !key.starts_with("hole_"))
            throw std::invalid_argument("Missing mobility carrier: " + key);
        const auto field = key.substr(key.find('_') + 1);
        const bool zero = field == "mumin1_m2_V_s" || field == "mumin2_m2_V_s" ||
                          field == "mu1_m2_V_s" || field == "pc_m3";
        const bool masetti = zero || field == "mu_const_m2_V_s" || field == "cr_m3" ||
                             field == "cs_m3" || field == "masetti_alpha" || field == "masetti_beta";
        const bool saturation = field == "saturation_velocity_m_s" || field == "field_beta";
        if (!(masetti && model.starts_with("masetti")) && !(saturation && model.ends_with("_field")))
            throw std::invalid_argument("Unknown or inactive regional mobility parameter: " + key);
        requireRegionNumber(value, key, zero);
        merged[key] = value;
    }
    const auto law = mobilityModelConfigFromJson(merged, scaling);
    cfg.mobility.regionTransport.emplace(name, RegionMobilityParameters{
        model.starts_with("masetti"), model.ends_with("_field"),
        {law.electronMasetti, law.holeMasetti}, {law.electronField, law.holeField}});
}

static SRHDopingDependenceConfig regionalLifetime(const nlohmann::json& row,
                                                  const NewtonConfig& cfg)
{
    auto result = cfg.srhDopingDependence;
    if (!row.contains("srh_doping_dependence")) return result;
    auto local = row.at("srh_doping_dependence");
    if (!local.is_object() || local.empty())
        throw std::invalid_argument("Expected regional SRH parameters");
    auto readExponent = [&](const char* name, Real& exponent) {
        if (!local.contains(name)) return;
        const auto& value = local.at(name);
        if (!result.temperatureDependence || !value.is_number() || !std::isfinite(value.get<Real>()))
            throw std::invalid_argument("Regional SRH exponent requires active temperature dependence and a finite number");
        exponent = value.get<Real>();
        local.erase(name);
    };
    readExponent("electron_temperature_exponent", result.electronTemperatureExponent);
    readExponent("hole_temperature_exponent", result.holeTemperatureExponent);
    if (local.empty()) return result;
    if (!result.enabled)
        throw std::invalid_argument("Regional SRH coefficients require SRH(DopingDep)");
    if (!local.value("enabled", true)) {
        if (local.size() != 1)
            throw std::invalid_argument("Disabled regional SRH doping law cannot have coefficients");
        result.enabled = false;
        return result;
    }
    for (const auto& [carrier, coefficients] : local.items()) {
        if (carrier == "enabled") continue;
        if ((carrier != "electron" && carrier != "hole") || !coefficients.is_object() || coefficients.empty())
            throw std::invalid_argument("Expected regional electron or hole lifetime parameters");
        auto& law = carrier == "electron" ? result.electron : result.hole;
        for (const auto& [key, v] : coefficients.items()) {
            requireRegionNumber(v, key, key == "tau_min_s");
            if (key == "tau_min_s") law.tauMin = v.get<Real>();
            else if (key == "tau_max_s") law.tauMax = v.get<Real>();
            else if (key == "reference_doping_m3") law.referenceDoping = v.get<Real>();
            else if (key == "gamma") law.gamma = v.get<Real>();
            else throw std::invalid_argument("Unknown regional SRH coefficient: " + key);
        }
        if (law.tauMin > law.tauMax)
            throw std::invalid_argument("Regional SRH tau_min_s exceeds tau_max_s");
    }
    return result;
}

// Both scopes arrive in SI after format-2 deck normalization.
static void applyIonizationCoefficients(ImpactIonizationModelConfig& law,
    const nlohmann::json& block, UnitScalingConfig scaling, bool regional)
{
    using Law = ImpactIonizationModelConfig;
    struct Term { const char* key; Real Law::*member; bool inverseLength; };
    static constexpr Term terms[] = {
        {"electron_a_low_m_inv", &Law::electronALow, true},
        {"electron_a_high_m_inv", &Law::electronAHigh, true},
        {"hole_a_low_m_inv", &Law::holeALow, true},
        {"hole_a_high_m_inv", &Law::holeAHigh, true},
        {"electron_b_low_V_m", &Law::electronBLow, false},
        {"electron_b_high_V_m", &Law::electronBHigh, false},
        {"hole_b_low_V_m", &Law::holeBLow, false},
        {"hole_b_high_V_m", &Law::holeBHigh, false},
        {"switch_field_V_m", &Law::switchField, false},
    };
    std::size_t recognized = block.contains("model") ? 1 : 0;
    for (const auto& term : terms) {
        if (!block.contains(term.key)) continue;
        const auto& value = block.at(term.key);
        if (regional) requireRegionNumber(value, term.key, term.inverseLength);
        law.*(term.member) = term.inverseLength
            ? scaling.inverseLengthToInternal(value.get<Real>())
            : scaling.electricFieldToInternal(value.get<Real>());
        ++recognized;
    }
    if (regional && recognized != block.size())
        throw std::invalid_argument("Unknown regional impact_ionization coefficient or discretization");
}

static void parseRegionalIonization(const nlohmann::json& local, const std::string& name,
    const ImpactIonizationModelConfig& parent, NewtonConfig& cfg, UnitScalingConfig scaling)
{
    if (parent.model != "van_overstraeten" || !local.is_object() || local.empty())
        throw std::invalid_argument("Regional impact_ionization requires active Van Overstraeten");
    auto law = parent;
    law.model = local.value("model", parent.model);
    if (law.model == "none") {
        if (local.size() != 1)
            throw std::invalid_argument("Disabled regional avalanche cannot have coefficients");
    } else if (law.model == parent.model) {
        applyIonizationCoefficients(law, local, scaling, true);
    } else {
        throw std::invalid_argument("Unsupported regional impact_ionization model");
    }
    cfg.impactIonization.regionalModels.emplace(name, makeImpactIonizationModel(law));
}

static void parseRegionPhysics(const nlohmann::json& parent, NewtonConfig& cfg, UnitScalingConfig scaling)
{
    const auto& rows = parent.at("region_physics");
    if (!rows.is_array() || rows.empty())
        throw std::invalid_argument("region_physics must be a nonempty array");
    // Keep the parent free of previously resolved regional overrides.
    const auto impact = cfg.impactIonization;
    static const auto rules = nlohmann::json::parse(detail::regionalPhysicsRules);
    const auto require = [](const char* group, const char* key, const nlohmann::json& actual) {
        const auto& allowed = rules.at(group).at(key);
        if (std::find(allowed.begin(), allowed.end(), actual) == allowed.end())
            throw std::invalid_argument(std::string("region_physics: ") + group + "." + key +
                " must be one of " + allowed.dump());
    };
    if (impact.model != "none") {
        require("impact_ionization", "model", impact.model);
        require("impact_ionization", "parameter_set", impact.parameterSet);
        require("impact_ionization", "generation", impact.generation);
        require("impact_ionization", "current_approximation", impact.currentApproximation);
        require("impact_ionization", "current_magnitude_mode", impact.currentMagnitudeMode);
        require("impact_ionization", "driving_force", impact.drivingForce);
        require("impact_ionization", "quasi_fermi_gradient_discretization", impact.quasiFermiGradientDiscretization);
        require("impact_ionization", "source_volume_policy", impact.sourceVolumePolicy);
        require("impact_ionization", "source_volume_factor", impact.sourceVolumeFactor);
        require("impact_ionization", "source_mapping_mode", impact.sourceMappingMode);
        require("impact_ionization", "source_jacobian", impact.sourceJacobianMode);
    }
    require("transport", "state_variables", cfg.stateVariables);
    if (cfg.stateVariables == "potential_density" &&
        (cfg.primaryVariableCoordinates != "unit" || parent.value("arithmetic_precision", "double") != "double" ||
         cfg.mobility.model != "constant" || impact.model != "none"))
        throw std::invalid_argument(
            "region_physics with potential_density requires double Unit coordinates, "
            "constant mobility and no avalanche");
    require("transport", "coupled_operator", cfg.coupledOperator);
    require("transport", "split_dd_state", cfg.splitDDState);
    if (impact.model != "none" && impact.temperature_K != cfg.temperature_K)
        throw std::invalid_argument("region_physics requires one isothermal avalanche temperature");
    require("transport", "recombination_volume_policy", cfg.recombinationVolumePolicy);
    if (cfg.electronQuantumPotential.enabled || usesFermiDirac(cfg.carrierStatistics) ||
        !cfg.mobility.supportsRegionalMobility() || cfg.carrierDiagonalFloor.enabled ||
        cfg.bandToBand.model != "none" || !cfg.recombinationMaterials.empty())
        throw std::invalid_argument("region_physics requires classical isothermal Newton with constant or Masetti SG mobility");
    for (const auto& row : rows) {
        if (!row.is_object() || !row.contains("name") || !row.at("name").is_string())
            throw std::invalid_argument("region_physics requires named region objects");
        const std::string name = row.at("name").get<std::string>();
        if (name.empty() || cfg.regionalRecombination.contains(name))
            throw std::invalid_argument("Empty or duplicate region_physics target: " + name);
        for (auto it = row.begin(); it != row.end(); ++it) {
            const auto& key = it.key();
            if (key == "mobility") {
                parseRegionalTransport(parent, it.value(), name, cfg, scaling);
                continue;
            }
            if (key == "impact_ionization") {
                parseRegionalIonization(it.value(), name, impact, cfg, scaling);
                continue;
            }
            if (key == "srh_doping_dependence") continue;
            if (key != "name" && key != "recombination" && key != "tau_n_s" && key != "tau_p_s" &&
                key != "auger_cn_m6_per_s" && key != "auger_cp_m6_per_s" && key != "mun" && key != "mup")
                throw std::invalid_argument("Unknown region_physics parameter: " + key);
            if (key != "name" && key != "recombination") {
                const bool auger = key.starts_with("auger_");
                if (!it->is_number() || !std::isfinite(it->get<Real>()) ||
                    (auger ? it->get<Real>() < 0 : it->get<Real>() <= 0))
                    throw std::invalid_argument("Invalid region_physics parameter: " + key);
            }
        }
        if (row.contains("recombination") && !row.at("recombination").is_array())
            throw std::invalid_argument("Regional recombination must be a list");
        const auto mechanisms = row.value("recombination", cfg.recombination);
        for (const auto& model : mechanisms) {
            if ((model != "srh" && model != "auger") ||
                std::find(cfg.recombination.begin(), cfg.recombination.end(), model) == cfg.recombination.end())
                throw std::invalid_argument("Region source outside solver.recombination: " + model);
        }
        const auto lifetime = regionalLifetime(row, cfg);
        if (lifetime.enabled && (row.contains("tau_n_s") || row.contains("tau_p_s")))
            throw std::invalid_argument("Use regional SRH tau_max_s for doping-dependent lifetimes");
        const auto local = cfg.mobility.regionTransport.find(name);
        const bool masetti = local == cfg.mobility.regionTransport.end()
            ? cfg.mobility.model.starts_with("masetti") : local->second.dopingDependent;
        if (masetti && row.contains("mun"))
            throw std::invalid_argument("Use regional Masetti mu_const for lattice mobility");
        cfg.regionalRecombination.emplace(name, RegionRecombinationConfig{
            mechanisms, row.value("tau_n_s", cfg.taun), row.value("tau_p_s", cfg.taup),
            row.value("auger_cn_m6_per_s", cfg.augerCn), row.value("auger_cp_m6_per_s", cfg.augerCp),
            lifetime});
        if (row.contains("mun") != row.contains("mup"))
            throw std::invalid_argument("region_physics requires both carrier mobilities");
        if (row.contains("mun"))
            cfg.mobility.regionMobility[name] = {row.at("mun").get<Real>(), row.at("mup").get<Real>()};
    }
}

NewtonConfig newtonConfigFromJson(const nlohmann::json& json, UnitScalingConfig scaling)
{
    NewtonConfig cfg;
    cfg.inputScaling = scaling;
    cfg.maxIter = json.value("max_iter", cfg.maxIter);
    cfg.reltol = json.value("reltol", cfg.reltol);
    cfg.abstol = json.value("abstol", cfg.abstol);
    cfg.temperature_K = json.value("temperature_K", cfg.temperature_K);
    if (json.contains("electron_quantum_potential")) {
        const auto& value = json.at("electron_quantum_potential");
        if (value.is_boolean()) {
            cfg.electronQuantumPotential.enabled = value.get<bool>();
        } else if (value.is_object()) {
            cfg.electronQuantumPotential.enabled = value.value(
                "enabled", cfg.electronQuantumPotential.enabled);
            cfg.electronQuantumPotential.couplingMode = value.value(
                "coupling_mode", cfg.electronQuantumPotential.couplingMode);
            cfg.electronQuantumPotential.transportCoupling = value.value(
                "transport_coupling",
                cfg.electronQuantumPotential.transportCoupling);
            cfg.electronQuantumPotential.transportCouplingWeight = value.value(
                "transport_coupling_weight",
                cfg.electronQuantumPotential.transportCouplingWeight);
            cfg.electronQuantumPotential.formulation = value.value(
                "formulation", cfg.electronQuantumPotential.formulation);
            cfg.electronQuantumPotential.gamma = value.value(
                "gamma", cfg.electronQuantumPotential.gamma);
            cfg.electronQuantumPotential.effectiveMassRatio = value.value(
                "effective_mass_ratio", cfg.electronQuantumPotential.effectiveMassRatio);
            if (value.contains("coefficient_mass_ratio")) {
                cfg.electronQuantumPotential.coefficientMassRatio =
                    value.at("coefficient_mass_ratio").get<Real>();
            }
            cfg.electronQuantumPotential.includeInsulators = value.value(
                "include_insulators", cfg.electronQuantumPotential.includeInsulators);
            cfg.electronQuantumPotential.insulatorGamma = value.value(
                "insulator_gamma", cfg.electronQuantumPotential.insulatorGamma);
            cfg.electronQuantumPotential.insulatorEffectiveMassRatio = value.value(
                "insulator_effective_mass_ratio",
                cfg.electronQuantumPotential.insulatorEffectiveMassRatio);
            if (value.contains("insulator_coefficient_mass_ratio")) {
                cfg.electronQuantumPotential.insulatorCoefficientMassRatio =
                    value.at("insulator_coefficient_mass_ratio").get<Real>();
            }
            cfg.electronQuantumPotential.interfaceBoundary = value.value(
                "interface_boundary", cfg.electronQuantumPotential.interfaceBoundary);
            cfg.electronQuantumPotential.theta = value.value(
                "theta", cfg.electronQuantumPotential.theta);
            cfg.electronQuantumPotential.conductionBandNarrowingFraction = value.value(
                "conduction_band_narrowing_fraction",
                cfg.electronQuantumPotential.conductionBandNarrowingFraction);
            cfg.electronQuantumPotential.maxIterations = value.value(
                "max_iterations", cfg.electronQuantumPotential.maxIterations);
            cfg.electronQuantumPotential.outerMaxIterations = value.value(
                "outer_max_iterations", cfg.electronQuantumPotential.outerMaxIterations);
            cfg.electronQuantumPotential.relativeTolerance = value.value(
                "relative_tolerance", cfg.electronQuantumPotential.relativeTolerance);
            cfg.electronQuantumPotential.absoluteTolerance_V = value.value(
                "absolute_tolerance_V", cfg.electronQuantumPotential.absoluteTolerance_V);
            if (value.contains("outer_absolute_tolerance_V")) {
                cfg.electronQuantumPotential.outerAbsoluteTolerance_V =
                    value.at("outer_absolute_tolerance_V").get<Real>();
            }
            cfg.electronQuantumPotential.damping = value.value(
                "damping", cfg.electronQuantumPotential.damping);
            cfg.electronQuantumPotential.maxUpdate_V = value.value(
                "max_update_V", cfg.electronQuantumPotential.maxUpdate_V);
            cfg.electronQuantumPotential.outerAcceleration = value.value(
                "outer_acceleration", cfg.electronQuantumPotential.outerAcceleration);
            cfg.electronQuantumPotential.outerRelaxation = value.value(
                "outer_relaxation", cfg.electronQuantumPotential.outerRelaxation);
            cfg.electronQuantumPotential.outerRelaxationMin = value.value(
                "outer_relaxation_min", cfg.electronQuantumPotential.outerRelaxationMin);
            cfg.electronQuantumPotential.outerRelaxationMax = value.value(
                "outer_relaxation_max", cfg.electronQuantumPotential.outerRelaxationMax);
            cfg.electronQuantumPotential.residualDiagnosticPrefix = value.value(
                "residual_diagnostic_prefix",
                cfg.electronQuantumPotential.residualDiagnosticPrefix);
            cfg.electronQuantumPotential.residualDiagnosticUseInitialState = value.value(
                "residual_diagnostic_use_initial_state",
                cfg.electronQuantumPotential.residualDiagnosticUseInitialState);
            cfg.electronQuantumPotential.globalDiscretization = value.value(
                "global_discretization",
                cfg.electronQuantumPotential.globalDiscretization);
            cfg.electronQuantumPotential.sentaurusInterfaceInsulatorHalfJumpOffset =
                value.value(
                    "sentaurus_interface_insulator_half_jump_offset",
                    cfg.electronQuantumPotential.
                        sentaurusInterfaceInsulatorHalfJumpOffset);
            cfg.electronQuantumPotential.sentaurusInterfaceSiliconHalfJumpOffset =
                value.value("sentaurus_interface_silicon_half_jump_offset",
                    cfg.electronQuantumPotential.
                        sentaurusInterfaceSiliconHalfJumpOffset);
            cfg.electronQuantumPotential.sentaurusInterfacePolysiliconHalfJumpOffset =
                value.value("sentaurus_interface_polysilicon_half_jump_offset",
                    cfg.electronQuantumPotential.
                        sentaurusInterfacePolysiliconHalfJumpOffset);
            cfg.electronQuantumPotential.sentaurusInterfaceSiliconReactionWeight =
                value.value("sentaurus_interface_silicon_reaction_weight",
                    cfg.electronQuantumPotential.
                        sentaurusInterfaceSiliconReactionWeight);
            cfg.electronQuantumPotential.sentaurusInterfacePolysiliconReactionWeight =
                value.value("sentaurus_interface_polysilicon_reaction_weight",
                    cfg.electronQuantumPotential.
                        sentaurusInterfacePolysiliconReactionWeight);
            cfg.electronQuantumPotential.
                sentaurusInterfaceInsulatorAtSiliconReactionWeight =
                value.value(
                    "sentaurus_interface_insulator_at_silicon_reaction_weight",
                    cfg.electronQuantumPotential.
                        sentaurusInterfaceInsulatorAtSiliconReactionWeight);
            cfg.electronQuantumPotential.
                sentaurusInterfaceInsulatorAtPolysiliconReactionWeight =
                value.value(
                    "sentaurus_interface_insulator_at_polysilicon_reaction_weight",
                    cfg.electronQuantumPotential.
                        sentaurusInterfaceInsulatorAtPolysiliconReactionWeight);
            cfg.electronQuantumPotential.sentaurusInterfaceSiliconReactionOffset_V =
                value.value("sentaurus_interface_silicon_reaction_offset_V",
                    cfg.electronQuantumPotential.
                        sentaurusInterfaceSiliconReactionOffset_V);
            cfg.electronQuantumPotential.
                sentaurusInterfacePolysiliconReactionOffset_V =
                value.value("sentaurus_interface_polysilicon_reaction_offset_V",
                    cfg.electronQuantumPotential.
                        sentaurusInterfacePolysiliconReactionOffset_V);
            cfg.electronQuantumPotential.
                sentaurusInterfaceInsulatorAtSiliconReactionOffset_V =
                value.value(
                    "sentaurus_interface_insulator_at_silicon_reaction_offset_V",
                    cfg.electronQuantumPotential.
                        sentaurusInterfaceInsulatorAtSiliconReactionOffset_V);
            cfg.electronQuantumPotential.
                sentaurusInterfaceInsulatorAtPolysiliconReactionOffset_V =
                value.value(
                    "sentaurus_interface_insulator_at_polysilicon_reaction_offset_V",
                    cfg.electronQuantumPotential.
                        sentaurusInterfaceInsulatorAtPolysiliconReactionOffset_V);
            cfg.electronQuantumPotential.
                sentaurusInsulatorReentrantCornerReactionWeight =
                value.value(
                    "sentaurus_insulator_reentrant_corner_reaction_weight",
                    cfg.electronQuantumPotential.
                        sentaurusInsulatorReentrantCornerReactionWeight);
            cfg.electronQuantumPotential.oxideBoundary = value.value(
                "oxide_boundary", cfg.electronQuantumPotential.oxideBoundary);
            cfg.electronQuantumPotential.oxideQuantumMassRatio = value.value(
                "oxide_quantum_mass_ratio",
                cfg.electronQuantumPotential.oxideQuantumMassRatio);
            cfg.electronQuantumPotential.oxideBarrierMassRatio = value.value(
                "oxide_barrier_mass_ratio",
                cfg.electronQuantumPotential.oxideBarrierMassRatio);
            cfg.electronQuantumPotential.oxideBarrierHeight_V = value.value(
                "oxide_barrier_height_V",
                cfg.electronQuantumPotential.oxideBarrierHeight_V);
        } else {
            throw std::invalid_argument(
                "newtonConfigFromJson: electron_quantum_potential must be a boolean or object.");
        }
    }
    if (json.contains("carrier_statistics")) {
        const auto& statistics = json.at("carrier_statistics");
        if (statistics.is_string())
            cfg.carrierStatistics.model = statistics.get<std::string>();
        else if (statistics.is_object()) {
            cfg.carrierStatistics.model = statistics.value("model", cfg.carrierStatistics.model);
            const auto formulation = statistics.value("sg_formulation", "auto");
            if (formulation == "effective_potential")
                cfg.carrierStatistics.sgFormulation = FermiSgFormulation::EffectivePotential;
            else if (formulation == "generalized_einstein")
                cfg.carrierStatistics.sgFormulation = FermiSgFormulation::GeneralizedEinstein;
            else if (formulation != "auto")
                throw std::invalid_argument("Unknown carrier_statistics.sg_formulation: " + formulation);
            cfg.carrierStatistics.transport = statistics.value("transport", cfg.carrierStatistics.transport);
        }
        else
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_statistics must be a string or object.");
    }
    if (json.contains("statistics"))
        cfg.carrierStatistics.model = json.at("statistics").get<std::string>();
    cfg.dampingFactor = json.value("damping_factor", cfg.dampingFactor);
    if(json.contains("population_step_control")) {
        const auto& p=json.at("population_step_control");
        const auto mode=p.value("mode",std::string("legacy"));
        if(mode!="legacy"&&mode!="fraction_to_boundary")
            throw std::invalid_argument("population_step_control mode must be legacy or fraction_to_boundary");
        cfg.populationStepFraction=mode=="legacy"?0.:p.value("fraction",.99);
        if(mode!="legacy"&&(!(cfg.populationStepFraction>0.&&cfg.populationStepFraction<1.)||!std::isfinite(cfg.populationStepFraction)))
            throw std::invalid_argument("population step fraction must be finite and strictly between zero and one");
    }
    cfg.lineSearch = json.value("line_search", cfg.lineSearch);
    cfg.lineSearchMode = json.value("line_search_mode", cfg.lineSearchMode);
    if (json.contains("bank_rose")) {
        const auto& br = json.at("bank_rose");
        if (!br.is_object()) throw std::invalid_argument("bank_rose must be an object.");
        const std::vector<std::string> keys{"enabled", "not_damped", "omega", "initial_K",
            "seed_K", "growth", "decay", "min_damping", "max_trials"};
        for (auto it = br.begin(); it != br.end(); ++it)
            if (std::find(keys.begin(), keys.end(), it.key()) == keys.end())
                throw std::invalid_argument("Unknown bank_rose key: " + it.key());
        for (const auto* key : {"not_damped", "max_trials"})
            if (br.contains(key) && !br.at(key).is_number_integer())
                throw std::invalid_argument(std::string("bank_rose.") + key + " must be an integer.");
        cfg.bankRose.enabled = br.value("enabled", cfg.bankRose.enabled);
        cfg.bankRose.notDamped = br.value("not_damped", cfg.bankRose.notDamped);
        cfg.bankRose.sufficientDecrease = br.value("omega", cfg.bankRose.sufficientDecrease);
        cfg.bankRose.initialK = br.value("initial_K", cfg.bankRose.initialK);
        cfg.bankRose.seedK = br.value("seed_K", cfg.bankRose.seedK);
        cfg.bankRose.growth = br.value("growth", cfg.bankRose.growth);
        cfg.bankRose.decay = br.value("decay", cfg.bankRose.decay);
        cfg.bankRose.minDamping = br.value("min_damping", cfg.bankRose.minDamping);
        cfg.bankRose.maxTrials = br.value("max_trials", cfg.bankRose.maxTrials);
    }
    cfg.returnBestFeasibleOnFailure = json.value(
        "return_best_feasible_on_failure", cfg.returnBestFeasibleOnFailure);
    cfg.residualFilterGamma = json.value(
        "residual_filter_gamma", cfg.residualFilterGamma);
    cfg.residualFilterEnvelopeFactor = json.value(
        "residual_filter_envelope_factor", cfg.residualFilterEnvelopeFactor);
    cfg.verbose = json.value("verbose", cfg.verbose);
    cfg.warmStart = json.value("warm_start", cfg.warmStart);
    cfg.contactPreprojection = json.value("contact_preprojection", cfg.contactPreprojection);
    cfg.diagnostics = json.value("diagnostics", cfg.diagnostics);
    cfg.diagnostics = json.value("diagnostic_history", cfg.diagnostics);
    cfg.progressDirectory = json.value("progress_directory", std::string{});
    cfg.captureLinearSystem = json.value("capture_linear_system", false);
    cfg.softTimeLimitSeconds = json.value("soft_time_limit_seconds", 0.0);
    cfg.diagnosticStopPolicy = json.value("diagnostic_stop_policy", std::string("off"));
    if (cfg.diagnosticStopPolicy != "off" && cfg.diagnosticStopPolicy != "row_trend_v1")
        throw std::invalid_argument("diagnostic_stop_policy must be off or row_trend_v1");
    if (!std::isfinite(cfg.softTimeLimitSeconds) || cfg.softTimeLimitSeconds < 0)
        throw std::invalid_argument("soft_time_limit_seconds must be finite and nonnegative");
    cfg.maxUpdate = json.value("max_update", cfg.maxUpdate);
    cfg.quasiFermiUpdateLimit_V = json.value(
        "quasi_fermi_update_limit_V",
        cfg.quasiFermiUpdateLimit_V);
    cfg.quasiFermiUpdateLimitMinority_V = json.value(
        "quasi_fermi_update_limit_minority_V",
        cfg.quasiFermiUpdateLimitMinority_V);
    cfg.quasiFermiUpdateLimitMode = json.value(
        "quasi_fermi_update_limit_mode",
        cfg.quasiFermiUpdateLimitMode);
    cfg.quasiFermiTrustRegionGrowthFactor = json.value(
        "quasi_fermi_trust_region_growth_factor",
        cfg.quasiFermiTrustRegionGrowthFactor);
    cfg.quasiFermiTrustRegionMaxMultiplier = json.value(
        "quasi_fermi_trust_region_max_multiplier",
        cfg.quasiFermiTrustRegionMaxMultiplier);
    cfg.quasiFermiTrustRegionExpansionThreshold = json.value(
        "quasi_fermi_trust_region_expansion_threshold",
        cfg.quasiFermiTrustRegionExpansionThreshold);
    cfg.quasiFermiTrustRegionShrinkFactor = json.value(
        "quasi_fermi_trust_region_shrink_factor",
        cfg.quasiFermiTrustRegionShrinkFactor);
    cfg.quasiFermiTrustRegionMinMultiplier = json.value(
        "quasi_fermi_trust_region_min_multiplier",
        cfg.quasiFermiTrustRegionMinMultiplier);
    cfg.linearRefinementIterations = json.value("linear_refinement_iterations", 0);
    cfg.populationLinearDefect = json.value("population_linear_defect", cfg.populationLinearDefect);
    cfg.reuseFixedVoltageBorderedAnalysis =
        json.value("reuse_fixed_voltage_bordered_analysis", cfg.reuseFixedVoltageBorderedAnalysis);
    if (json.contains("legacy_edge_jacobian_steps")) {
        const auto& steps = json.at("legacy_edge_jacobian_steps");
        if (!steps.is_object()) throw std::invalid_argument("legacy_edge_jacobian_steps must be an object");
        cfg.legacyTransportJacobianStep = steps.value("transport", cfg.legacyTransportJacobianStep);
        cfg.legacyAvalancheJacobianStep = steps.value("avalanche", cfg.legacyAvalancheJacobianStep);
    }
    if (!std::isfinite(cfg.legacyTransportJacobianStep) || cfg.legacyTransportJacobianStep <= 0.0 ||
        !std::isfinite(cfg.legacyAvalancheJacobianStep) || cfg.legacyAvalancheJacobianStep <= 0.0)
        throw std::invalid_argument("legacy_edge_jacobian_steps must be finite and positive");
    cfg.poissonResidualPrecision = json.value("poisson_residual_precision", cfg.poissonResidualPrecision);
    cfg.stableMeritComparison = json.value("stable_merit_comparison", cfg.stableMeritComparison);
    cfg.splitDDState = json.value("split_dd_state",cfg.splitDDState);
    cfg.coupledOperator = json.value("coupled_operator",cfg.coupledOperator);
    if (json.contains("bvmethods_numerics")) {
        const auto& options = json.at("bvmethods_numerics");
        if (cfg.coupledOperator != "bvmethods_tri3_qf" || !options.is_object())
            throw std::invalid_argument("bvmethods_numerics requires a BVMethods options object");
        for (const auto& [name, value] : options.items()) {
            if (name == "avalanche_weights" && value == "coefficient_box")
                cfg.bvMethodsNumerics.avalancheWeights = BvMethodsAvalancheWeights::CoefficientBox;
            else if (name == "avalanche_current" && value == "gss_laux")
                cfg.bvMethodsNumerics.avalancheCurrent = BvMethodsAvalancheCurrent::GssLaux;
            else if (name == "avalanche_switch" && value == "sharp")
                cfg.bvMethodsNumerics.avalancheSwitch = BvMethodsAvalancheSwitch::Sharp;
            else if (!(name == "avalanche_weights" && value == "truncated_box") &&
                     !(name == "avalanche_current" && value == "representative_vertex") &&
                     !(name == "avalanche_switch" && value == "smooth"))
                throw std::invalid_argument("Invalid BVMethods numerical option: " + name);
        }
    }
    cfg.stateVariables = json.value("state_variables",cfg.stateVariables);
    cfg.primaryVariableCoordinates=json.value("primary_variable_coordinates",cfg.primaryVariableCoordinates);
    cfg.populationStoppingRule=json.value("population_stopping_rule",cfg.populationStoppingRule);
    cfg.poissonElectronInitialization=json.value("poisson_electron_initialization", false);
    cfg.compensatedPopulationState = json.value("compensated_population_state", false);
    resolvePopulationDefaults(cfg);
    if(json.contains("population_physical_acceptance_mode") || json.contains("population_rhs_convergence")) {
        if(cfg.populationStoppingRule!="native_approx" || cfg.compensatedPopulationState)
            throw std::invalid_argument("population acceptance controls require uncompensated native_approx");
        auto& mode=cfg.populationPhysicalAcceptanceMode;
        mode=json.value("population_physical_acceptance_mode",mode);
        if(mode!="auto" && mode!="report" && mode!="enforce")
            throw std::invalid_argument("population_physical_acceptance_mode must be auto, report or enforce");
    }
    if(json.contains("population_rhs_convergence")) {
        const auto& controls=json.at("population_rhs_convergence");
        if(!controls.is_object() || controls.empty() || cfg.primaryVariableCoordinates!="unit")
            throw std::invalid_argument("population_rhs_convergence requires nonempty controls and unit coordinates");
        auto& c=cfg.populationRhs;
        c.enabled=true;
        for(const auto& [name,value]:controls.items()) {
            if(name=="rhs_and_update_convergence" || name=="check_rhs_after_update") {
                if(!value.is_boolean())throw std::invalid_argument(name+" must be boolean");
                (name=="rhs_and_update_convergence"?c.requireBoth:c.checkAfterUpdate)=value.get<bool>();
                continue;
            }
            if(!value.is_number() || !(value.get<Real>()>0.) || !std::isfinite(value.get<Real>()))
                throw std::invalid_argument(name+" must be finite and positive");
            const Real v=value.get<Real>();
            if(name=="rhs_min")c.minimum=v;
            else if(name=="rhs_min_factor" && v<=1.)c.minimumFactor=v;
            else if(name=="rhs_factor")c.growth=v;
            else if(name=="rhs_max_q")c.maximumQ=v;
            else if(name=="update_max")c.updateMaximum=v;
            else if(name=="update_increase")c.updateGrowth=v;
            else throw std::invalid_argument("unknown or invalid population_rhs_convergence field: "+name);
        }
    }
    if (json.contains("population_update_convergence")) {
        const auto& metric = json.at("population_update_convergence");
        if (cfg.stateVariables != "potential_density" || cfg.populationStoppingRule != "native_approx")
            throw std::invalid_argument("population_update_convergence requires potential_density and native_approx");
        if (!metric.is_object())
            throw std::invalid_argument("population_update_convergence must be an object");
        for (auto field = metric.begin(); field != metric.end(); ++field) {
            if (field.key() != "digits" && field.key() != "potential_reference_V" &&
                field.key() != "electron_reference_cm3" && field.key() != "hole_reference_cm3")
                throw std::invalid_argument("unknown population_update_convergence field: " + field.key());
        }
        if (metric.contains("digits") && !metric.at("digits").is_number_integer())
            throw std::invalid_argument("population_update_convergence digits must be an integer");
        auto& update = cfg.populationUpdateConvergence;
        update.digits = metric.value("digits", update.digits);
        update.potentialReference_V = metric.value("potential_reference_V", update.potentialReference_V);
        update.electronReference_cm3 = metric.value("electron_reference_cm3", update.electronReference_cm3);
        update.holeReference_cm3 = metric.value("hole_reference_cm3", update.holeReference_cm3);
        validateDensityUpdateConvergence(update);
    }
    cfg.populationSgCurrent=json.value("population_sg_current",cfg.populationSgCurrent);
    cfg.populationSgBootstrapLinearization=json.value("population_sg_bootstrap_linearization",cfg.populationSgBootstrapLinearization);
    cfg.populationWriteback=json.value("population_writeback",cfg.populationWriteback);
    if(cfg.stateVariables=="potential_density" && cfg.coupledOperator=="legacy" &&
       (!json.contains("coupled_operator") || !json.contains("carrier_statistics")))
        throw std::invalid_argument("legacy potential_density requires explicit operator and carrier statistics");
    if((cfg.populationSgCurrent!="quasi_fermi" && cfg.populationSgCurrent!="band_population") ||
       (cfg.populationSgCurrent!="quasi_fermi" && cfg.stateVariables!="potential_density"))
        throw std::invalid_argument("population_sg_current requires band_population/potential_density or quasi_fermi");
    if(json.contains("population_update")) {
        const auto& p=json.at("population_update");
        if(!p.is_object())throw std::invalid_argument("population_update must be an object");
        for(auto it=p.begin();it!=p.end();++it)
            if(it.key()!="protection" && it.key()!="local_retained_fraction" && it.key()!="fraction_tau" && it.key()!="minimum_density_cm3" && it.key()!="minimum_density_m3")
                throw std::invalid_argument("unknown population_update field: "+it.key());
        cfg.populationUpdate.protection=p.value("protection",cfg.populationUpdate.protection);
        cfg.populationUpdate.localRetainedFraction=p.value("local_retained_fraction",cfg.populationUpdate.localRetainedFraction);
        cfg.populationUpdate.fractionTau=p.value("fraction_tau",cfg.populationUpdate.fractionTau);
        if(p.contains("minimum_density_cm3")&&!p["minimum_density_cm3"].is_number())throw std::invalid_argument("minimum_density_cm3 must be numeric");
        if(p.contains("minimum_density_cm3")&&p.contains("minimum_density_m3"))throw std::invalid_argument("duplicate population minimum density units");
        if(p.contains("minimum_density_m3")&&!p["minimum_density_m3"].is_number())throw std::invalid_argument("minimum_density_m3 must be numeric");
        cfg.populationMinimumDensity_cm3=p.contains("minimum_density_m3")?scaling.concentrationToSI(p["minimum_density_m3"].get<double>())/1e6:p.value("minimum_density_cm3",cfg.populationMinimumDensity_cm3);
    }
    if(json.contains("population_predictor_low_density_limit_cm3")&&!json["population_predictor_low_density_limit_cm3"].is_number())throw std::invalid_argument("population predictor density limit must be numeric");
    if(json.contains("population_predictor_low_density_limit_cm3")&&json.contains("population_predictor_low_density_limit_m3"))throw std::invalid_argument("duplicate predictor density limit units");
    if(json.contains("population_predictor_low_density_limit_m3")&&!json["population_predictor_low_density_limit_m3"].is_number())throw std::invalid_argument("population predictor density limit must be numeric");
    cfg.populationPredictorLowDensity_cm3=json.contains("population_predictor_low_density_limit_m3")?scaling.concentrationToSI(json["population_predictor_low_density_limit_m3"].get<double>())/1e6:json.value("population_predictor_low_density_limit_cm3",0.);
    for(double v:{cfg.populationMinimumDensity_cm3,cfg.populationPredictorLowDensity_cm3})
        if(!std::isfinite(v)||v<0.)throw std::invalid_argument("population density limits must be finite and nonnegative");
    if(cfg.populationPredictorLowDensity_cm3!=0. && cfg.stateVariables!="potential_density")
        throw std::invalid_argument("population predictor density limit requires potential_density");
    if(cfg.populationSgBootstrapLinearization!="unchanged" &&
       (cfg.populationSgBootstrapLinearization!="floor_adjacent_edges" ||
        cfg.stateVariables!="potential_density" || cfg.coupledOperator!="bvmethods_tri3_qf" ||
        cfg.populationSgCurrent!="quasi_fermi" || !(cfg.populationMinimumDensity_cm3>0.)))
        throw std::invalid_argument("population_sg_bootstrap_linearization floor_adjacent_edges requires BVMethods potential_density, quasi_fermi SG and positive minimum_density_cm3");
    validatePopulationUpdate(cfg.populationUpdate);
    cfg.populationDerivativeRecovery=json.value("population_derivative_recovery",cfg.populationDerivativeRecovery);
    if(cfg.populationDerivativeRecovery!="full" && cfg.populationDerivativeRecovery!="automatic" && cfg.populationDerivativeRecovery!="after_protection")
        throw std::invalid_argument("population_derivative_recovery must be full, automatic or after_protection");
    if(cfg.populationDerivativeRecovery!="full" && cfg.stateVariables!="potential_density")
        throw std::invalid_argument("automatic population derivative recovery requires potential_density");
    if(cfg.stateVariables!="potential_quasi_fermi" && cfg.stateVariables!="potential_density")
        throw std::invalid_argument("unknown state_variables");
    if(cfg.stateVariables=="potential_density") {
        const auto method=json.value("method",std::string{"newton"});
        const bool frozenLegacy = cfg.coupledOperator == "legacy" &&
            (method == "frozen_state" || method == "diagnostic_state_replay");
        if (method != "newton" && method != "poisson_only" && !frozenLegacy)
            throw std::invalid_argument("potential_density requires Newton, Poisson initialization, or legacy frozen replay");
    }
    if(json.contains("population_update") && cfg.stateVariables!="potential_density")
        throw std::invalid_argument("population_update requires potential_density state_variables");
    if(cfg.coupledOperator!="legacy" && cfg.coupledOperator!="bvmethods_tri3_qf")
        throw std::invalid_argument("Unknown coupled_operator; expected legacy or bvmethods_tri3_qf");
    cfg.linearFactorRefinementSteps = json.value("linear_factor_refinement_steps", 0);
    if (cfg.linearFactorRefinementSteps < 0 || cfg.linearFactorRefinementSteps > 3 ||
        (cfg.linearFactorRefinementSteps && cfg.linearRefinementIterations))
        throw std::invalid_argument("linear_factor_refinement_steps requires 0..3 and a separate MP100 refinement arm.");
    if(json.contains("split_contact_bias_low_V")) {
        cfg.splitContactBiasLow_V=json.at("split_contact_bias_low_V").get<std::unordered_map<std::string,Real>>();
        if(!cfg.splitDDState && !cfg.splitContactBiasLow_V.empty())throw std::invalid_argument("Contact low parts require split_dd_state");
        for(const auto& [name,low]:cfg.splitContactBiasLow_V)
            if(name.empty() || !std::isfinite(low))throw std::invalid_argument("Invalid contact low part");
    }
    cfg.exactDirichletUpdates = json.value("exact_dirichlet_updates", cfg.exactDirichletUpdates);
    if (cfg.linearRefinementIterations < 0 || cfg.linearRefinementIterations > 10)
        throw std::invalid_argument("linear_refinement_iterations must be between 0 and 10.");
    cfg.stallResidualFloor = json.value("stall_residual_floor", cfg.stallResidualFloor);
    cfg.poissonLineSearchStallResidualFloor = json.value(
        "poisson_line_search_stall_residual_floor",
        cfg.poissonLineSearchStallResidualFloor);
    cfg.poissonLineSearchStallRelativeIncrease = json.value(
        "poisson_line_search_stall_relative_increase",
        cfg.poissonLineSearchStallRelativeIncrease);
    cfg.poissonLineSearchStallCarrierResidualFloor = json.value(
        "poisson_line_search_stall_carrier_residual_floor",
        cfg.poissonLineSearchStallCarrierResidualFloor);
    cfg.poissonLineSearchStallContactMajorityQfDropLimit_V = json.value(
        "poisson_line_search_stall_contact_majority_qf_drop_limit_V",
        cfg.poissonLineSearchStallContactMajorityQfDropLimit_V);
    if (json.contains("block_absolute_convergence")) {
        const auto& value = json.at("block_absolute_convergence");
        if (!value.is_object()) {
            throw std::invalid_argument(
                "newtonConfigFromJson: block_absolute_convergence must be an object.");
        }
        cfg.blockAbsoluteConvergence.mode = value.value(
            "mode", cfg.blockAbsoluteConvergence.mode);
        cfg.blockAbsoluteConvergence.psiResidualCeiling = value.value(
            "psi_residual_ceiling", cfg.blockAbsoluteConvergence.psiResidualCeiling);
        cfg.blockAbsoluteConvergence.electronResidualCeiling = value.value(
            "electron_residual_ceiling",
            cfg.blockAbsoluteConvergence.electronResidualCeiling);
        cfg.blockAbsoluteConvergence.holeResidualCeiling = value.value(
            "hole_residual_ceiling", cfg.blockAbsoluteConvergence.holeResidualCeiling);
    }
    cfg.contactMajorityQfBranchDropLimit_V = json.value(
        "contact_majority_qf_branch_drop_limit_V",
        cfg.contactMajorityQfBranchDropLimit_V);
    cfg.contactMajorityQfBranchGuardContacts = json.value(
        "contact_majority_qf_branch_guard_contacts",
        cfg.contactMajorityQfBranchGuardContacts);
    cfg.carrierRowQualifiedStallAcceptance = json.value(
        "carrier_row_qualified_stall_acceptance",
        cfg.carrierRowQualifiedStallAcceptance);
    cfg.carrierRegularizationScale = json.value(
        "carrier_regularization_scale",
        cfg.carrierRegularizationScale);
    auto parseCarrierDiagonalFloor = [&](const nlohmann::json& value) {
        if (value.is_boolean()) {
            cfg.carrierDiagonalFloor.enabled = value.get<bool>();
            return;
        }
        if (!value.is_object()) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_diagonal_floor must be a boolean or object.");
        }
        cfg.carrierDiagonalFloor.enabled = value.value(
            "enabled", cfg.carrierDiagonalFloor.enabled);
        cfg.carrierDiagonalFloor.scale = value.value(
            "scale", cfg.carrierDiagonalFloor.scale);
        cfg.carrierDiagonalFloor.minorityDensityRatio = value.value(
            "minority_density_ratio", cfg.carrierDiagonalFloor.minorityDensityRatio);
    };
    if (json.contains("carrier_diagonal_floor_regularization"))
        parseCarrierDiagonalFloor(json.at("carrier_diagonal_floor_regularization"));
    if (json.contains("carrier_diagonal_floor"))
        parseCarrierDiagonalFloor(json.at("carrier_diagonal_floor"));
    if (json.contains("region_resolved_interface_assembly")) {
        const auto& value = json.at("region_resolved_interface_assembly");
        if (value.is_boolean()) {
            const bool enabled = value.get<bool>();
            cfg.regionResolvedInterfaceAssembly.poissonEdgeCoupling = enabled;
            cfg.regionResolvedInterfaceAssembly.transportEdgeCoupling = enabled;
            cfg.regionResolvedInterfaceAssembly.transportNodeVolume = enabled;
            cfg.regionResolvedInterfaceAssembly
                .transportSignedAverageBoxNodeVolume = false;
            cfg.regionResolvedInterfaceAssembly
                .poissonElectronTransportNodeVolume = false;
            cfg.regionResolvedInterfaceAssembly
                .poissonHoleTransportNodeVolume = false;
            cfg.regionResolvedInterfaceAssembly
                .poissonDopantTransportNodeVolume = false;
        } else if (value.is_object()) {
            auto& assembly = cfg.regionResolvedInterfaceAssembly;
            const bool enabled = value.value("enabled", false);
            assembly.srhSignedTransportVolumeFraction = value.value("srh_signed_transport_volume_fraction", 0.0);
            if (!std::isfinite(assembly.srhSignedTransportVolumeFraction) ||
                std::abs(assembly.srhSignedTransportVolumeFraction) > 1.0)
                throw std::invalid_argument("srh_signed_transport_volume_fraction must be finite and in [-1,1].");
            assembly.poissonChargeNodeVolume = value.value("poisson_charge_node_volume", "inherit");
            assembly.transportEdgeGeometry = value.value("transport_edge_geometry", "inherit");
            if (assembly.transportEdgeGeometry != "inherit" && assembly.transportEdgeGeometry != "element_box")
                throw std::invalid_argument("transport_edge_geometry must be inherit or element_box.");
            assembly.transportEdgeCouplingRatios = value.value(
                "transport_edge_coupling_ratios", std::vector<Real>{});
            assembly.poissonEdgeCoupling = value.value(
                "poisson_edge_coupling", enabled);
            assembly.transportEdgeCoupling = value.value(
                "transport_edge_coupling", enabled);
            assembly.transportNodeVolume = value.value(
                "transport_node_volume", enabled);
            assembly.transportSignedAverageBoxNodeVolume = value.value(
                "transport_signed_average_box_node_volume", false);
            assembly.transportSignedAverageBoxNodeVolumeScope = value.value(
                "transport_signed_average_box_node_volume_scope",
                assembly.transportSignedAverageBoxNodeVolumeScope);
            assembly.poissonElectronTransportNodeVolume = value.value(
                "poisson_electron_transport_node_volume", false);
            assembly.poissonHoleTransportNodeVolume = value.value(
                "poisson_hole_transport_node_volume", false);
            assembly.poissonDopantTransportNodeVolume = value.value(
                "poisson_dopant_transport_node_volume", false);
            if (assembly.poissonChargeNodeVolume != "inherit" &&
                assembly.poissonChargeNodeVolume != "signed_transport")
                throw std::invalid_argument("poisson_charge_node_volume must be inherit or signed_transport.");
            if (assembly.poissonChargeNodeVolume != "inherit" &&
                (assembly.poissonElectronTransportNodeVolume || assembly.poissonHoleTransportNodeVolume ||
                 assembly.poissonDopantTransportNodeVolume))
                throw std::invalid_argument("Charge volume policy cannot combine with per-term volume flags.");
            if (!assembly.transportEdgeCouplingRatios.empty() && assembly.transportEdgeCoupling)
                throw std::invalid_argument("Explicit transport ratios cannot combine with transport_edge_coupling.");
            for (Real ratio : assembly.transportEdgeCouplingRatios)
                if (!std::isfinite(ratio) || ratio < 0)
                    throw std::invalid_argument("Transport ratios must be finite and nonnegative.");
            if (assembly.transportSignedAverageBoxNodeVolumeScope !=
                    "all_transport_nodes" &&
                assembly.transportSignedAverageBoxNodeVolumeScope !=
                    "external_boundary_contact_support") {
                throw std::invalid_argument(
                    "newtonConfigFromJson: "
                    "transport_signed_average_box_node_volume_scope must be "
                    "'all_transport_nodes' or "
                    "'external_boundary_contact_support'.");
            }
            if (assembly.transportNodeVolume &&
                assembly.transportSignedAverageBoxNodeVolume) {
                throw std::invalid_argument(
                    "newtonConfigFromJson: transport_node_volume and "
                    "transport_signed_average_box_node_volume are mutually "
                    "exclusive.");
            }
        } else {
            throw std::invalid_argument(
                "newtonConfigFromJson: region_resolved_interface_assembly "
                "must be a boolean or object.");
        }
    }
    if (json.contains("local_update_diagnostics")) {
        const auto& value = json.at("local_update_diagnostics");
        if (value.is_boolean()) {
            cfg.localUpdateDiagnostics.enabled = value.get<bool>();
        } else if (value.is_object()) {
            cfg.localUpdateDiagnostics.enabled = value.value(
                "enabled", cfg.localUpdateDiagnostics.enabled);
            cfg.localUpdateDiagnostics.csvFile = value.value(
                "csv_file", cfg.localUpdateDiagnostics.csvFile);
            cfg.localUpdateDiagnostics.nodes = value.value(
                "nodes", cfg.localUpdateDiagnostics.nodes);
            cfg.localUpdateDiagnostics.firstIterations = value.value(
                "first_iterations", cfg.localUpdateDiagnostics.firstIterations);
            cfg.localUpdateDiagnostics.everyIterations = value.value(
                "every_iterations", cfg.localUpdateDiagnostics.everyIterations);
        } else {
            throw std::invalid_argument(
                "newtonConfigFromJson: local_update_diagnostics must be a boolean or object.");
        }
        if (cfg.localUpdateDiagnostics.firstIterations < 0) {
            throw std::invalid_argument(
                "newtonConfigFromJson: local_update_diagnostics.first_iterations must be non-negative.");
        }
        if (cfg.localUpdateDiagnostics.everyIterations <= 0) {
            throw std::invalid_argument(
                "newtonConfigFromJson: local_update_diagnostics.every_iterations must be positive.");
        }
        if (cfg.localUpdateDiagnostics.enabled &&
            cfg.localUpdateDiagnostics.csvFile.empty()) {
            throw std::invalid_argument(
                "newtonConfigFromJson: enabled local_update_diagnostics requires csv_file.");
        }
    }
    if (json.contains("carrier_row_convergence")) {
        const auto& value = json.at("carrier_row_convergence");
        if (value.is_boolean()) {
            cfg.carrierRowConvergence.mode = value.get<bool>() ? "report" : "off";
        } else if (value.is_object()) {
            cfg.carrierRowConvergence.mode = value.value(
                "mode", cfg.carrierRowConvergence.mode);
            if (value.contains("enabled") && !value.at("enabled").get<bool>())
                cfg.carrierRowConvergence.mode = "off";
            cfg.carrierRowConvergence.epsRow = value.value(
                "eps_row", cfg.carrierRowConvergence.epsRow);
            cfg.carrierRowConvergence.scaleFloor = value.value(
                "scale_floor", cfg.carrierRowConvergence.scaleFloor);
            cfg.carrierRowConvergence.floorLimitedAction = value.value(
                "floor_limited_action", cfg.carrierRowConvergence.floorLimitedAction);
            cfg.carrierRowConvergence.minSourceScaleFraction = value.value(
                "min_source_scale_fraction", cfg.carrierRowConvergence.minSourceScaleFraction);
            cfg.carrierRowConvergence.minSourceScale = value.value(
                "min_source_scale", cfg.carrierRowConvergence.minSourceScale);
            cfg.carrierRowConvergence.minSourceGlobalFraction = value.value(
                "min_source_global_fraction",
                cfg.carrierRowConvergence.minSourceGlobalFraction);
            cfg.carrierRowConvergence.minCarrierDensity_m3 = value.value(
                "min_carrier_density_m3", cfg.carrierRowConvergence.minCarrierDensity_m3);
            cfg.carrierRowConvergence.minFluxScaleFraction = value.value(
                "min_flux_scale_fraction", cfg.carrierRowConvergence.minFluxScaleFraction);
            cfg.carrierRowConvergence.minFluxScale = value.value(
                "min_flux_scale", cfg.carrierRowConvergence.minFluxScale);
            cfg.carrierRowConvergence.minEnforceMaxIter = value.value(
                "min_newton_max_iter", cfg.carrierRowConvergence.minEnforceMaxIter);
            cfg.carrierRowConvergence.diagnosticCsvFile = value.value(
                "diagnostic_csv", cfg.carrierRowConvergence.diagnosticCsvFile);
            cfg.carrierRowConvergence.traceCsvFile = value.value(
                "trace_csv", cfg.carrierRowConvergence.traceCsvFile);
            cfg.carrierRowConvergence.traceNodes = value.value(
                "trace_nodes", cfg.carrierRowConvergence.traceNodes);
            cfg.carrierRowConvergence.traceFirstIterations = value.value(
                "trace_first_iterations", cfg.carrierRowConvergence.traceFirstIterations);
            cfg.carrierRowConvergence.traceEveryIterations = value.value(
                "trace_every_iterations", cfg.carrierRowConvergence.traceEveryIterations);
            if (value.contains("recovery")) {
                const auto& recovery = value.at("recovery");
                if (recovery.is_string()) {
                    cfg.carrierRowRecovery.mode = recovery.get<std::string>();
                } else if (recovery.is_object()) {
                    cfg.carrierRowRecovery.mode = recovery.value(
                        "mode", cfg.carrierRowRecovery.mode);
                    cfg.carrierRowRecovery.maxAttempts = recovery.value(
                        "max_attempts", cfg.carrierRowRecovery.maxAttempts);
                    cfg.carrierRowRecovery.maxCycles = recovery.value(
                        "max_cycles", cfg.carrierRowRecovery.maxCycles);
                    cfg.carrierRowRecovery.densityChangeReltol = recovery.value(
                        "density_change_reltol", cfg.carrierRowRecovery.densityChangeReltol);
                } else if (recovery.is_boolean()) {
                    cfg.carrierRowRecovery.mode = recovery.get<bool>() ? "gummel_density" : "off";
                } else {
                    throw std::invalid_argument(
                        "newtonConfigFromJson: carrier_row_convergence.recovery must be a string, boolean, or object.");
                }
            }
        } else {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence must be a boolean or object.");
        }
        if (cfg.carrierRowConvergence.mode != "off" &&
            cfg.carrierRowConvergence.mode != "report" &&
            cfg.carrierRowConvergence.mode != "enforce") {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.mode must be 'off', 'report', or 'enforce'.");
        }
        if (cfg.carrierRowConvergence.floorLimitedAction != "enforce" &&
            cfg.carrierRowConvergence.floorLimitedAction != "report")
            throw std::invalid_argument("newtonConfigFromJson: invalid floor_limited_action");
        if (!(cfg.carrierRowConvergence.epsRow > 0.0) ||
            !std::isfinite(cfg.carrierRowConvergence.epsRow)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.eps_row must be positive and finite.");
        }
        if (cfg.carrierRowConvergence.scaleFloor < 0.0 ||
            !std::isfinite(cfg.carrierRowConvergence.scaleFloor)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.scale_floor must be finite and nonnegative.");
        }
        if (cfg.carrierRowConvergence.minSourceScaleFraction < 0.0 ||
            !std::isfinite(cfg.carrierRowConvergence.minSourceScaleFraction)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.min_source_scale_fraction must be finite and nonnegative.");
        }
        if (cfg.carrierRowConvergence.minSourceScale < 0.0 ||
            !std::isfinite(cfg.carrierRowConvergence.minSourceScale)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.min_source_scale must be finite and nonnegative.");
        }
        if (cfg.carrierRowConvergence.minSourceGlobalFraction < 0.0 ||
            !std::isfinite(cfg.carrierRowConvergence.minSourceGlobalFraction)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.min_source_global_fraction must be finite and nonnegative.");
        }
        if (cfg.carrierRowConvergence.minCarrierDensity_m3 < 0.0 ||
            !std::isfinite(cfg.carrierRowConvergence.minCarrierDensity_m3)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.min_carrier_density_m3 must be finite and nonnegative.");
        }
        if (cfg.carrierRowConvergence.minFluxScaleFraction < 0.0 ||
            !std::isfinite(cfg.carrierRowConvergence.minFluxScaleFraction)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.min_flux_scale_fraction must be finite and nonnegative.");
        }
        if (cfg.carrierRowConvergence.minFluxScale < 0.0 ||
            !std::isfinite(cfg.carrierRowConvergence.minFluxScale)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.min_flux_scale must be finite and nonnegative.");
        }
        if (cfg.carrierRowRecovery.mode != "off" &&
            cfg.carrierRowRecovery.mode != "gummel_density") {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.recovery.mode must be 'off' or 'gummel_density'.");
        }
        if (cfg.carrierRowRecovery.maxAttempts < 0) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.recovery.max_attempts must be nonnegative.");
        }
        if (cfg.carrierRowRecovery.maxCycles < 0) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.recovery.max_cycles must be nonnegative.");
        }
        if (cfg.carrierRowRecovery.densityChangeReltol < 0.0 ||
            !std::isfinite(cfg.carrierRowRecovery.densityChangeReltol)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: carrier_row_convergence.recovery.density_change_reltol must be finite and nonnegative.");
        }
        if (cfg.carrierRowConvergence.mode == "enforce" &&
            cfg.maxIter < cfg.carrierRowConvergence.minEnforceMaxIter) {
            cfg.maxIter = cfg.carrierRowConvergence.minEnforceMaxIter;
        }
    }
    if (json.contains("continuity_row_scaling")) {
        const auto& value = json.at("continuity_row_scaling");
        if (value.is_boolean()) {
            cfg.continuityRowScaling.enabled = value.get<bool>();
        } else if (value.is_object()) {
            cfg.continuityRowScaling.enabled =
                value.value("enabled", cfg.continuityRowScaling.enabled);
            cfg.continuityRowScaling.fluxFraction =
                value.value("flux_fraction", cfg.continuityRowScaling.fluxFraction);
            cfg.continuityRowScaling.scaleFloor =
                value.value("scale_floor", cfg.continuityRowScaling.scaleFloor);
            cfg.continuityRowScaling.minSourceScale =
                value.value("min_source_scale", cfg.continuityRowScaling.minSourceScale);
            cfg.continuityRowScaling.minWeight =
                value.value("min_weight", cfg.continuityRowScaling.minWeight);
            cfg.continuityRowScaling.maxWeight =
                value.value("max_weight", cfg.continuityRowScaling.maxWeight);
        } else {
            throw std::invalid_argument(
                "newtonConfigFromJson: continuity_row_scaling must be a boolean or object.");
        }
        if (cfg.continuityRowScaling.fluxFraction < 0.0 ||
            !std::isfinite(cfg.continuityRowScaling.fluxFraction) ||
            cfg.continuityRowScaling.scaleFloor <= 0.0 ||
            !std::isfinite(cfg.continuityRowScaling.scaleFloor) ||
            cfg.continuityRowScaling.minSourceScale < 0.0 ||
            !std::isfinite(cfg.continuityRowScaling.minSourceScale) ||
            cfg.continuityRowScaling.minWeight <= 0.0 ||
            !std::isfinite(cfg.continuityRowScaling.minWeight) ||
            cfg.continuityRowScaling.maxWeight < cfg.continuityRowScaling.minWeight ||
            !std::isfinite(cfg.continuityRowScaling.maxWeight)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: invalid continuity_row_scaling bounds.");
        }
    }
    if (json.contains("linear_equilibration")) {
        const auto& value = json.at("linear_equilibration");
        if (value.is_boolean()) {
            cfg.linearEquilibration.mode =
                value.get<bool>() ? "l2_row_column" : "off";
        } else if (value.is_string()) {
            cfg.linearEquilibration.mode = value.get<std::string>();
        } else if (value.is_object()) {
            cfg.linearEquilibration.mode = value.value(
                "mode", cfg.linearEquilibration.mode);
            if (value.contains("enabled") && !value.at("enabled").get<bool>())
                cfg.linearEquilibration.mode = "off";
        } else {
            throw std::invalid_argument(
                "newtonConfigFromJson: linear_equilibration must be a boolean, string, or object.");
        }
        if (cfg.linearEquilibration.mode != "off" &&
            cfg.linearEquilibration.mode != "l2_row_column") {
            throw std::invalid_argument(
                "newtonConfigFromJson: linear_equilibration.mode must be 'off' or 'l2_row_column'.");
        }
    }
    if (json.contains("global_continuity_closure")) {
        const auto& value = json.at("global_continuity_closure");
        if (value.is_boolean()) {
            cfg.globalContinuityClosure.mode = value.get<bool>() ? "report" : "off";
        } else if (value.is_object()) {
            cfg.globalContinuityClosure.mode =
                value.value("mode", cfg.globalContinuityClosure.mode);
            if (value.contains("enabled") && !value.at("enabled").get<bool>())
                cfg.globalContinuityClosure.mode = "off";
            cfg.globalContinuityClosure.tolerance =
                value.value("tolerance", cfg.globalContinuityClosure.tolerance);
            cfg.globalContinuityClosure.sourceFloor =
                value.value("source_floor", cfg.globalContinuityClosure.sourceFloor);
            cfg.globalContinuityClosure.absoluteTolerance = value.value(
                "absolute_tolerance",
                cfg.globalContinuityClosure.absoluteTolerance);
            cfg.globalContinuityClosure.linearSystemStabilization = value.value(
                "linear_system_stabilization",
                cfg.globalContinuityClosure.linearSystemStabilization);
            cfg.globalContinuityClosure.feasibilityRestoration = value.value(
                "feasibility_restoration",
                cfg.globalContinuityClosure.feasibilityRestoration);
            cfg.globalContinuityClosure.restorationPhysicalRowsOnly = value.value(
                "restoration_physical_rows_only", cfg.globalContinuityClosure.restorationPhysicalRowsOnly);
            cfg.globalContinuityClosure.roundoffAudit = value.value(
                "roundoff_audit", cfg.globalContinuityClosure.roundoffAudit);
            cfg.globalContinuityClosure.auditJsonlFile = value.value(
                "audit_jsonl_file", cfg.globalContinuityClosure.auditJsonlFile);
            cfg.globalContinuityClosure.restorationJacobian = value.value(
                "restoration_jacobian", cfg.globalContinuityClosure.restorationJacobian);
            cfg.globalContinuityClosure.feasibilityRestorationFactor = value.value(
                "feasibility_restoration_factor",
                cfg.globalContinuityClosure.feasibilityRestorationFactor);
        } else {
            throw std::invalid_argument(
                "newtonConfigFromJson: global_continuity_closure must be a boolean or object.");
        }
        if (cfg.globalContinuityClosure.mode != "off" &&
            cfg.globalContinuityClosure.mode != "report" &&
            cfg.globalContinuityClosure.mode != "enforce") {
            throw std::invalid_argument(
                "newtonConfigFromJson: global_continuity_closure.mode must be 'off', 'report', or 'enforce'.");
        }
        if (!(cfg.globalContinuityClosure.tolerance > 0.0) ||
            !std::isfinite(cfg.globalContinuityClosure.tolerance) ||
            cfg.globalContinuityClosure.sourceFloor < 0.0 ||
            !std::isfinite(cfg.globalContinuityClosure.sourceFloor) ||
            cfg.globalContinuityClosure.absoluteTolerance < 0.0 ||
            !std::isfinite(cfg.globalContinuityClosure.absoluteTolerance)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: invalid global_continuity_closure bounds.");
        }
        if (cfg.globalContinuityClosure.linearSystemStabilization != "off" &&
            cfg.globalContinuityClosure.linearSystemStabilization !=
                "replace_free_row_sum") {
            throw std::invalid_argument(
                "newtonConfigFromJson: global_continuity_closure.linear_system_stabilization must be 'off' or 'replace_free_row_sum'.");
        }
        if (cfg.globalContinuityClosure.linearSystemStabilization != "off" &&
            cfg.continuityRowScaling.enabled) {
            throw std::invalid_argument(
                "newtonConfigFromJson: global continuity row stabilization and continuity_row_scaling cannot be enabled together.");
        }
        if (cfg.globalContinuityClosure.feasibilityRestoration != "off" &&
            cfg.globalContinuityClosure.feasibilityRestoration !=
                "linear_qf_projection" &&
            cfg.globalContinuityClosure.feasibilityRestoration !=
                "final_linear_qf_projection") {
            throw std::invalid_argument(
                "newtonConfigFromJson: global_continuity_closure.feasibility_restoration must be 'off', 'linear_qf_projection', or 'final_linear_qf_projection'.");
        }
        if (cfg.globalContinuityClosure.restorationJacobian != "stabilized" &&
            cfg.globalContinuityClosure.restorationJacobian != "physical")
            throw std::invalid_argument("restoration_jacobian must be stabilized or physical.");
        if (!(cfg.globalContinuityClosure.feasibilityRestorationFactor > 0.0) ||
            cfg.globalContinuityClosure.feasibilityRestorationFactor > 1.0 ||
            !std::isfinite(
                cfg.globalContinuityClosure.feasibilityRestorationFactor)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: global_continuity_closure.feasibility_restoration_factor must be in (0, 1].");
        }
    }
    cfg.finiteDifferenceStep = json.value("finite_difference_step", cfg.finiteDifferenceStep);
    cfg.jacobian = json.value("jacobian", cfg.jacobian);
    cfg.quasiFermiReference =
        json.value("quasi_fermi_reference", cfg.quasiFermiReference);
    cfg.poissonOnlyQuasiFermiInitialization = json.value(
        "poisson_only_quasi_fermi_initialization",
        cfg.poissonOnlyQuasiFermiInitialization);
    cfg.quasiFermiRecenterOnInitialState = json.value(
        "quasi_fermi_recenter_on_initial_state",
        cfg.quasiFermiRecenterOnInitialState);
    cfg.quasiFermiRecenterOnStall = json.value(
        "quasi_fermi_recenter_on_stall", cfg.quasiFermiRecenterOnStall);
    cfg.residualNorm = json.value("residual_norm", cfg.residualNorm);
    cfg.contactBoundaryReconstruction =
        json.value("contact_boundary_reconstruction", cfg.contactBoundaryReconstruction);
    cfg.contactBoundaryMinorityElectronRelaxation = json.value(
        "contact_boundary_minority_electron_relaxation",
        cfg.contactBoundaryMinorityElectronRelaxation);
    cfg.contactBoundaryMinorityElectronRelaxationBiasThreshold_V = json.value(
        "contact_boundary_minority_electron_relaxation_bias_threshold_V",
        cfg.contactBoundaryMinorityElectronRelaxationBiasThreshold_V);
    cfg.contactBoundaryMinorityElectronRelaxationTwoTerminalOnly = json.value(
        "contact_boundary_minority_electron_relaxation_two_terminal_only",
        cfg.contactBoundaryMinorityElectronRelaxationTwoTerminalOnly);
    cfg.contactBoundaryMinorityElectronRelaxationContactSide = json.value(
        "contact_boundary_minority_electron_relaxation_contact_side",
        cfg.contactBoundaryMinorityElectronRelaxationContactSide);
    cfg.contactBoundaryMinorityElectronRelaxationStrength = json.value(
        "contact_boundary_minority_electron_relaxation_strength",
        cfg.contactBoundaryMinorityElectronRelaxationStrength);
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
    cfg.srhDopingDependence.densityCoupling = json.value(
        "srh_density_coupling", cfg.srhDopingDependence.densityCoupling);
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
            if (value.contains("sentaurus_sg_affinity_eV")) {
                cfg.bandgapNarrowing.sentaurusSgAffinity_eV =
                    value.at("sentaurus_sg_affinity_eV").get<Real>();
            }
            cfg.bandgapNarrowing.equalNiFluxEvaluation = value.value(
                "equal_ni_flux_evaluation",
                cfg.bandgapNarrowing.equalNiFluxEvaluation);
        } else {
            throw std::invalid_argument(
                "newtonConfigFromJson: bandgap_narrowing must be a string or object.");
        }
    }
    if (json.contains("residual_weights")) {
        const auto& weights = json.at("residual_weights");
        cfg.residualWeightPsi = weights.value("psi", cfg.residualWeightPsi);
        cfg.residualWeightPhin = weights.value("phin", cfg.residualWeightPhin);
        cfg.residualWeightPhip = weights.value("phip", cfg.residualWeightPhip);
    }
    if (json.contains("residual_scales")) {
        const auto& scales = json.at("residual_scales");
        cfg.residualScalePsi = scales.value("psi", cfg.residualScalePsi);
        cfg.residualScalePhin = scales.value("phin", cfg.residualScalePhin);
        cfg.residualScalePhip = scales.value("phip", cfg.residualScalePhip);
    }
    if (json.contains("recombination")) {
        const auto& value = json.at("recombination");
        if (value.is_array())
            cfg.recombination = value.get<std::vector<std::string>>();
        else if (value.is_string())
            cfg.recombination = {value.get<std::string>()};
        else
            throw std::invalid_argument(
                "newtonConfigFromJson: recombination must be a string or string array.");
    }
    if (json.contains("band_to_band")) {
        cfg.bandToBand = bandToBandTunnelingConfigFromJson(
            json.at("band_to_band"), "newtonConfigFromJson");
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
                value, scaling, cfg.impactIonization, "newtonConfigFromJson");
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
            applyIonizationCoefficients(cfg.impactIonization, value, scaling, false);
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
                "newtonConfigFromJson: impact_ionization must be a string or object.");
        }
    }
    const auto contactField = gradQfContactFieldFromString(
        json.value("grad_qf_contact_field", std::string{"electric_field"}));
    cfg.mobility.gradQfContactField = contactField;
    cfg.impactIonization.gradQfContactField = contactField;
    detail::validateImpactIonizationDrivingForce(cfg.impactIonization, "newtonConfigFromJson");
    (void)BandToBandTunnelingModel(cfg.bandToBand);

    if (cfg.jacobian != "analytic" && cfg.jacobian != "finite_difference")
        throw std::invalid_argument(
            "newtonConfigFromJson: jacobian must be 'analytic' or 'finite_difference'.");
    if (cfg.srhDopingDependence.densityCoupling != "quantum" &&
        cfg.srhDopingDependence.densityCoupling != "sentaurus_default" &&
        !cfg.srhDopingDependence.usesQuantumBandEdge()) {
        throw std::invalid_argument(
            "newtonConfigFromJson: srh_density_coupling must be 'quantum', "
            "'sentaurus_default', or 'quantum_band_edge'.");
    }
    if (cfg.srhDopingDependence.usesQuantumBandEdge() &&
        (!cfg.electronQuantumPotential.enabled ||
         cfg.electronQuantumPotential.transportCoupling != "direct_band_edge")) {
        throw std::invalid_argument(
            "newtonConfigFromJson: quantum_band_edge SRH requires enabled "
            "electron quantum potential with direct_band_edge transport coupling.");
    }
    if (cfg.augerExcessProduct != "generalized_fermi" &&
        cfg.augerExcessProduct != "classical_np") {
        throw std::invalid_argument(
            "newtonConfigFromJson: auger_excess_product must be "
            "'generalized_fermi' or 'classical_np'.");
    }
    if (cfg.quasiFermiReference != "none" &&
        cfg.quasiFermiReference != "contact_majority" &&
        cfg.quasiFermiReference != "contact_basin" &&
        cfg.quasiFermiReference != "contact_nearest_state") {
        throw std::invalid_argument(
            "newtonConfigFromJson: quasi_fermi_reference must be 'none', "
            "'contact_majority', 'contact_basin', or 'contact_nearest_state'.");
    }
    if (cfg.poissonOnlyQuasiFermiInitialization != "contact_basin" &&
        cfg.poissonOnlyQuasiFermiInitialization != "preserve_initial") {
        throw std::invalid_argument(
            "newtonConfigFromJson: poisson_only_quasi_fermi_initialization "
            "must be 'contact_basin' or 'preserve_initial'.");
    }
    if (cfg.maxUpdate < 0.0 || !std::isfinite(cfg.maxUpdate))
        throw std::invalid_argument(
            "newtonConfigFromJson: max_update must be non-negative and finite.");
    if (cfg.quasiFermiUpdateLimit_V < 0.0 || !std::isfinite(cfg.quasiFermiUpdateLimit_V))
        throw std::invalid_argument(
            "newtonConfigFromJson: quasi_fermi_update_limit_V must be non-negative and finite.");
    if (cfg.quasiFermiUpdateLimitMinority_V < 0.0 ||
        !std::isfinite(cfg.quasiFermiUpdateLimitMinority_V))
        throw std::invalid_argument(
            "newtonConfigFromJson: quasi_fermi_update_limit_minority_V must be non-negative and finite.");
    if (cfg.quasiFermiUpdateLimitMode != "componentwise_poisson_recorrect" &&
        cfg.quasiFermiUpdateLimitMode != "uniform_trust_region") {
        throw std::invalid_argument(
            "newtonConfigFromJson: quasi_fermi_update_limit_mode must be "
            "'componentwise_poisson_recorrect' or 'uniform_trust_region'.");
    }
    if (cfg.quasiFermiTrustRegionGrowthFactor < 1.0 ||
        !std::isfinite(cfg.quasiFermiTrustRegionGrowthFactor)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: quasi_fermi_trust_region_growth_factor "
            "must be finite and at least one.");
    }
    if (cfg.quasiFermiTrustRegionMaxMultiplier < 1.0 ||
        !std::isfinite(cfg.quasiFermiTrustRegionMaxMultiplier)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: quasi_fermi_trust_region_max_multiplier "
            "must be finite and at least one.");
    }
    if (!(cfg.quasiFermiTrustRegionExpansionThreshold > 0.0) ||
        cfg.quasiFermiTrustRegionExpansionThreshold > 1.0 ||
        !std::isfinite(cfg.quasiFermiTrustRegionExpansionThreshold)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: quasi_fermi_trust_region_expansion_threshold "
            "must be finite and in (0,1].");
    }
    if (!(cfg.quasiFermiTrustRegionShrinkFactor > 0.0) ||
        cfg.quasiFermiTrustRegionShrinkFactor > 1.0 ||
        !std::isfinite(cfg.quasiFermiTrustRegionShrinkFactor)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: quasi_fermi_trust_region_shrink_factor "
            "must be finite and in (0,1].");
    }
    if (!(cfg.quasiFermiTrustRegionMinMultiplier > 0.0) ||
        cfg.quasiFermiTrustRegionMinMultiplier >
            cfg.quasiFermiTrustRegionMaxMultiplier ||
        !std::isfinite(cfg.quasiFermiTrustRegionMinMultiplier)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: quasi_fermi_trust_region_min_multiplier "
            "must be finite, positive, and no greater than the maximum multiplier.");
    }
    if (cfg.stallResidualFloor < 0.0 || !std::isfinite(cfg.stallResidualFloor))
        throw std::invalid_argument(
            "newtonConfigFromJson: stall_residual_floor must be non-negative and finite.");
    if (cfg.poissonLineSearchStallResidualFloor < 0.0 ||
        !std::isfinite(cfg.poissonLineSearchStallResidualFloor))
        throw std::invalid_argument(
            "newtonConfigFromJson: poisson_line_search_stall_residual_floor must be non-negative and finite.");
    if (cfg.poissonLineSearchStallRelativeIncrease < 0.0 ||
        !std::isfinite(cfg.poissonLineSearchStallRelativeIncrease))
        throw std::invalid_argument(
            "newtonConfigFromJson: poisson_line_search_stall_relative_increase must be non-negative and finite.");
    if (cfg.poissonLineSearchStallCarrierResidualFloor < 0.0 ||
        !std::isfinite(cfg.poissonLineSearchStallCarrierResidualFloor))
        throw std::invalid_argument(
            "newtonConfigFromJson: poisson_line_search_stall_carrier_residual_floor must be non-negative and finite.");
    if (cfg.poissonLineSearchStallContactMajorityQfDropLimit_V < 0.0 ||
        !std::isfinite(cfg.poissonLineSearchStallContactMajorityQfDropLimit_V))
        throw std::invalid_argument(
            "newtonConfigFromJson: poisson_line_search_stall_contact_majority_qf_drop_limit_V must be non-negative and finite.");
    if (cfg.blockAbsoluteConvergence.mode != "off" &&
        cfg.blockAbsoluteConvergence.mode != "enforce") {
        throw std::invalid_argument(
            "newtonConfigFromJson: block_absolute_convergence.mode must be 'off' or 'enforce'.");
    }
    const auto validateBlockCeiling = [](Real value, const char* name) {
        if (value < 0.0 || !std::isfinite(value)) {
            throw std::invalid_argument(
                std::string("newtonConfigFromJson: block_absolute_convergence.") +
                name + " must be non-negative and finite.");
        }
    };
    validateBlockCeiling(
        cfg.blockAbsoluteConvergence.psiResidualCeiling,
        "psi_residual_ceiling");
    validateBlockCeiling(
        cfg.blockAbsoluteConvergence.electronResidualCeiling,
        "electron_residual_ceiling");
    validateBlockCeiling(
        cfg.blockAbsoluteConvergence.holeResidualCeiling,
        "hole_residual_ceiling");
    if (cfg.blockAbsoluteConvergence.mode == "enforce" &&
        (!(cfg.blockAbsoluteConvergence.psiResidualCeiling > 0.0) ||
         !(cfg.blockAbsoluteConvergence.electronResidualCeiling > 0.0) ||
         !(cfg.blockAbsoluteConvergence.holeResidualCeiling > 0.0))) {
        throw std::invalid_argument(
            "newtonConfigFromJson: enforced block_absolute_convergence requires positive psi, electron, and hole ceilings.");
    }
    if (cfg.contactMajorityQfBranchDropLimit_V < 0.0 ||
        !std::isfinite(cfg.contactMajorityQfBranchDropLimit_V)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: contact_majority_qf_branch_drop_limit_V must be non-negative and finite.");
    }
    if (cfg.carrierRegularizationScale < 0.0 || !std::isfinite(cfg.carrierRegularizationScale))
        throw std::invalid_argument(
            "newtonConfigFromJson: carrier_regularization_scale must be non-negative and finite.");
    if (cfg.carrierDiagonalFloor.scale < 0.0 ||
        !std::isfinite(cfg.carrierDiagonalFloor.scale))
        throw std::invalid_argument(
            "newtonConfigFromJson: carrier_diagonal_floor scale must be non-negative and finite.");
    if (cfg.carrierDiagonalFloor.minorityDensityRatio < 0.0 ||
        !std::isfinite(cfg.carrierDiagonalFloor.minorityDensityRatio))
        throw std::invalid_argument(
            "newtonConfigFromJson: carrier_diagonal_floor minority_density_ratio must be non-negative and finite.");
    if (cfg.localUpdateDiagnostics.firstIterations < 0)
        throw std::invalid_argument(
            "newtonConfigFromJson: local_update_diagnostics.first_iterations must be non-negative.");
    if (cfg.localUpdateDiagnostics.everyIterations <= 0)
        throw std::invalid_argument(
            "newtonConfigFromJson: local_update_diagnostics.every_iterations must be positive.");
    if (cfg.localUpdateDiagnostics.enabled && cfg.localUpdateDiagnostics.csvFile.empty())
        throw std::invalid_argument(
            "newtonConfigFromJson: enabled local_update_diagnostics requires csv_file.");
    if (cfg.finiteDifferenceStep <= 0.0 || !std::isfinite(cfg.finiteDifferenceStep))
        throw std::invalid_argument(
            "newtonConfigFromJson: finite_difference_step must be positive and finite.");
    if (cfg.residualNorm != "block" && cfg.residualNorm != "l2")
        throw std::invalid_argument(
            "newtonConfigFromJson: residual_norm must be 'block' or 'l2'.");
    if (cfg.lineSearchMode != "merit" &&
        cfg.lineSearchMode != "block_filter" &&
        cfg.lineSearchMode != "block_closure_filter")
        throw std::invalid_argument(
            "newtonConfigFromJson: line_search_mode must be 'merit', "
            "'block_filter', or 'block_closure_filter'.");
    if (!(cfg.residualFilterGamma > 0.0) ||
        !(cfg.residualFilterGamma < 1.0) ||
        !std::isfinite(cfg.residualFilterGamma)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: residual_filter_gamma must be finite and in (0,1).");
    }
    if (cfg.residualFilterEnvelopeFactor < 1.0 ||
        !std::isfinite(cfg.residualFilterEnvelopeFactor)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: residual_filter_envelope_factor must be finite and at least one.");
    }
    cfg.contactBoundaryReconstruction =
        canonicalContactBoundaryReconstruction(cfg.contactBoundaryReconstruction);
    cfg.contactBoundaryMinorityElectronRelaxationContactSide =
        canonicalMinorityRelaxationContactSide(
            cfg.contactBoundaryMinorityElectronRelaxationContactSide);
    cfg.contactBoundaryMinorityElectronRelaxationStrength =
        clampMinorityRelaxationStrength(
            cfg.contactBoundaryMinorityElectronRelaxationStrength);
    if (!std::isfinite(cfg.contactBoundaryMinorityElectronRelaxationBiasThreshold_V)
        || cfg.contactBoundaryMinorityElectronRelaxationBiasThreshold_V < 0.0) {
        throw std::invalid_argument(
            "newtonConfigFromJson: "
            "contact_boundary_minority_electron_relaxation_bias_threshold_V "
            "must be finite and non-negative.");
    }
    validateResidualWeights(
        cfg.residualWeightPsi,
        cfg.residualWeightPhin,
        cfg.residualWeightPhip,
        "newtonConfigFromJson");
    if (!std::isfinite(cfg.temperature_K) || cfg.temperature_K <= 0.0)
        throw std::invalid_argument("newtonConfigFromJson: temperature_K must be positive.");
    if (cfg.electronQuantumPotential.couplingMode != "outer" &&
        cfg.electronQuantumPotential.couplingMode != "frozen" &&
        cfg.electronQuantumPotential.couplingMode != "monolithic_box") {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential.coupling_mode "
            "must be 'outer', 'frozen', or 'monolithic_box'.");
    }
    if (cfg.electronQuantumPotential.transportCoupling != "direct_band_edge" &&
        cfg.electronQuantumPotential.transportCoupling !=
            "sentaurus_exponential") {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential."
            "transport_coupling must be 'direct_band_edge' or "
            "'sentaurus_exponential'.");
    }
    if (!(cfg.electronQuantumPotential.transportCouplingWeight >= 0.0) ||
        !(cfg.electronQuantumPotential.transportCouplingWeight <= 1.0) ||
        !std::isfinite(
            cfg.electronQuantumPotential.transportCouplingWeight)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential."
            "transport_coupling_weight must be finite and in [0,1].");
    }
    if (cfg.electronQuantumPotential.formulation != "potential_based" &&
        cfg.electronQuantumPotential.formulation != "density_based") {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential.formulation "
            "must be 'potential_based' or 'density_based'.");
    }
    if (!(cfg.electronQuantumPotential.maxUpdate_V >= 0.0) ||
        !std::isfinite(cfg.electronQuantumPotential.maxUpdate_V)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential.max_update_V "
            "must be finite and non-negative.");
    }
    (void)densityGradientCoefficientVm2(
        cfg.electronQuantumPotential.gamma,
        cfg.electronQuantumPotential.coefficientMassRatio.value_or(
            cfg.electronQuantumPotential.effectiveMassRatio));
    (void)densityGradientCoefficientVm2(
        cfg.electronQuantumPotential.insulatorGamma,
        cfg.electronQuantumPotential.insulatorCoefficientMassRatio.value_or(
            cfg.electronQuantumPotential.insulatorEffectiveMassRatio));
    if (cfg.electronQuantumPotential.interfaceBoundary != "homogeneous_neumann" &&
        cfg.electronQuantumPotential.interfaceBoundary != "sentaurus_step") {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential.interface_boundary "
            "must be 'homogeneous_neumann' or 'sentaurus_step'.");
    }
    if (cfg.electronQuantumPotential.globalDiscretization !=
            "exponential_fitted" &&
        cfg.electronQuantumPotential.globalDiscretization != "p1_direct" &&
        cfg.electronQuantumPotential.globalDiscretization != "cvfem_full" &&
        cfg.electronQuantumPotential.globalDiscretization !=
            "p1_lambda_direct" &&
        cfg.electronQuantumPotential.globalDiscretization !=
            "gss_potentiallike_fitted" &&
        cfg.electronQuantumPotential.globalDiscretization !=
            "sentaurus_box" &&
        cfg.electronQuantumPotential.globalDiscretization !=
            "conservative_sqrt_fitted" &&
        cfg.electronQuantumPotential.globalDiscretization !=
            "gss_density_fitted") {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential."
            "global_discretization must be 'exponential_fitted', "
            "'p1_direct', 'cvfem_full', 'p1_lambda_direct', "
            "'gss_potentiallike_fitted', 'sentaurus_box', "
            "'conservative_sqrt_fitted', or "
            "'gss_density_fitted'.");
    }
    for (const Real offset : {
             cfg.electronQuantumPotential.
                 sentaurusInterfaceInsulatorHalfJumpOffset,
             cfg.electronQuantumPotential.sentaurusInterfaceSiliconHalfJumpOffset,
             cfg.electronQuantumPotential.
                 sentaurusInterfacePolysiliconHalfJumpOffset}) {
        if (!std::isfinite(offset) || std::abs(offset) > 1.0) {
            throw std::invalid_argument(
                "newtonConfigFromJson: sentaurus_box interface half-jump "
                "offsets must be finite and have absolute value at most one.");
        }
    }
    for (const Real weight : {
             cfg.electronQuantumPotential.sentaurusInterfaceSiliconReactionWeight,
             cfg.electronQuantumPotential.sentaurusInterfacePolysiliconReactionWeight,
             cfg.electronQuantumPotential.
                 sentaurusInterfaceInsulatorAtSiliconReactionWeight,
             cfg.electronQuantumPotential.
                 sentaurusInterfaceInsulatorAtPolysiliconReactionWeight}) {
        if (!(weight > 0.0) || !std::isfinite(weight)) {
            throw std::invalid_argument(
                "newtonConfigFromJson: sentaurus_box interface reaction "
                "weights must be finite and positive.");
        }
    }
    for (const Real offset : {
             cfg.electronQuantumPotential.
                 sentaurusInterfaceSiliconReactionOffset_V,
             cfg.electronQuantumPotential.
                 sentaurusInterfacePolysiliconReactionOffset_V,
             cfg.electronQuantumPotential.
                 sentaurusInterfaceInsulatorAtSiliconReactionOffset_V,
             cfg.electronQuantumPotential.
                 sentaurusInterfaceInsulatorAtPolysiliconReactionOffset_V}) {
        if (!std::isfinite(offset) || std::abs(offset) > 1.0) {
            throw std::invalid_argument(
                "newtonConfigFromJson: sentaurus_box interface reaction "
                "offsets must be finite and have absolute value at most one V.");
        }
    }
    const Real insulatorCornerWeight = cfg.electronQuantumPotential.
        sentaurusInsulatorReentrantCornerReactionWeight;
    if (!(insulatorCornerWeight > 0.0) ||
        !std::isfinite(insulatorCornerWeight)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: sentaurus_box insulator re-entrant "
            "corner reaction weight must be finite and positive.");
    }
    if (cfg.electronQuantumPotential.oxideBoundary != "none" &&
        cfg.electronQuantumPotential.oxideBoundary != "devsim_wkb") {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential."
            "oxide_boundary must be 'none' or 'devsim_wkb'.");
    }
    if (cfg.electronQuantumPotential.includeInsulators &&
        cfg.electronQuantumPotential.oxideBoundary != "none") {
        throw std::invalid_argument(
            "newtonConfigFromJson: explicit insulator density-gradient solve "
            "cannot be combined with an oxide WKB truncation boundary.");
    }
    if (!(cfg.electronQuantumPotential.oxideQuantumMassRatio > 0.0) ||
        !(cfg.electronQuantumPotential.oxideBarrierMassRatio > 0.0) ||
        !(cfg.electronQuantumPotential.oxideBarrierHeight_V > 0.0)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential oxide WKB "
            "masses and barrier height must be positive.");
    }
    if (!(cfg.electronQuantumPotential.theta > 0.0) ||
        !std::isfinite(cfg.electronQuantumPotential.theta)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential.theta must be "
            "finite and positive.");
    }
    if (cfg.electronQuantumPotential.conductionBandNarrowingFraction < 0.0 ||
        cfg.electronQuantumPotential.conductionBandNarrowingFraction > 1.0 ||
        !std::isfinite(
            cfg.electronQuantumPotential.conductionBandNarrowingFraction)) {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential."
            "conduction_band_narrowing_fraction must be finite in [0,1].");
    }
    if (cfg.electronQuantumPotential.outerAbsoluteTolerance_V.has_value() &&
        (!(cfg.electronQuantumPotential.outerAbsoluteTolerance_V.value() >= 0.0) ||
         !std::isfinite(
             cfg.electronQuantumPotential.outerAbsoluteTolerance_V.value()))) {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential."
            "outer_absolute_tolerance_V must be finite and non-negative.");
    }
    if (cfg.electronQuantumPotential.outerAcceleration != "none" &&
        cfg.electronQuantumPotential.outerAcceleration != "aitken") {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential.outer_acceleration "
            "must be 'none' or 'aitken'.");
    }
    if (!(cfg.electronQuantumPotential.outerRelaxation > 0.0) ||
        !std::isfinite(cfg.electronQuantumPotential.outerRelaxation) ||
        !(cfg.electronQuantumPotential.outerRelaxationMin > 0.0) ||
        !std::isfinite(cfg.electronQuantumPotential.outerRelaxationMin) ||
        !(cfg.electronQuantumPotential.outerRelaxationMax >=
          cfg.electronQuantumPotential.outerRelaxationMin) ||
        !std::isfinite(cfg.electronQuantumPotential.outerRelaxationMax) ||
        cfg.electronQuantumPotential.outerRelaxation <
            cfg.electronQuantumPotential.outerRelaxationMin ||
        cfg.electronQuantumPotential.outerRelaxation >
            cfg.electronQuantumPotential.outerRelaxationMax) {
        throw std::invalid_argument(
            "newtonConfigFromJson: electron_quantum_potential outer relaxation "
            "must be finite, positive, and within [outer_relaxation_min, "
            "outer_relaxation_max].");
    }
    (void)usesFermiDirac(cfg.carrierStatistics);
    if(cfg.coupledOperator=="bvmethods_tri3_qf") {
        if(cfg.splitDDState || cfg.electronQuantumPotential.enabled)
            throw std::invalid_argument("BVMethods profile requires ordinary classical QF coordinates");
        if (!usesFermiDirac(cfg.carrierStatistics))
            throw std::invalid_argument("BVMethods profile requires explicit Fermi statistics");
    } else if(cfg.carrierStatistics.model=="fermi_dirac_joyce_dixon" &&
              (cfg.coupledOperator!="legacy" || cfg.stateVariables!="potential_density" ||
               cfg.carrierStatistics.transport!="effective_band_sg")) {
        throw std::invalid_argument(
            "Legacy Joyce-Dixon Newton requires potential_density with effective_band_sg");
    }

    resolveFermiSgDefault(cfg);
    validatePopulationNumerics(cfg);
    validateNumericalPrecisionOptions(cfg);
    if (json.contains("region_physics")) {
        const auto precision = json.value("arithmetic_precision", "double");
        if (precision != "double" &&
            (precision != "extended80" || compiledArithmeticPrecision != ArithmeticPrecision::Extended80 ||
             json.value("require_end_to_end_precision", true) || json.contains("extended80_stage_profile")))
            throw std::invalid_argument(
                "region_physics requires double or the extended80 runner with explicit "
                "require_end_to_end_precision=false and no specialized stage profile");
        parseRegionPhysics(json, cfg, scaling);
    }
    return cfg;
}

NewtonSolver::NewtonSolver(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    const std::unordered_map<std::string, Real>& contactBiases,
    NewtonConfig cfg,
    std::vector<RegionFixedChargeSpec> fixedCharges,
    std::vector<InterfaceSheetChargeSpec> sheetCharges,
    ContactSpecsMap contactSpecs)
    : mesh_(mesh)
    , matdb_(matdb)
    , doping_(doping)
    , contactBiases_(contactBiases)
    , contactSpecs_(std::move(contactSpecs))
    , cfg_(cfg)
    , fixedCharges_(std::move(fixedCharges))
    , sheetCharges_(std::move(sheetCharges))
{
    resolvePopulationDefaults(cfg_);
    resolveFermiSgDefault(cfg_);
    validateNumericalPrecisionOptions(cfg_);
    if (cfg_.linearFactorRefinementSteps < 0 || cfg_.linearFactorRefinementSteps > 3 ||
        (cfg_.linearFactorRefinementSteps && (cfg_.linearRefinementIterations || cfg_.splitDDState ||
         cfg_.continuityRowScaling.enabled || cfg_.linearEquilibration.mode != "off")))
        throw std::invalid_argument("guarded factor refinement requires a separate unscaled three-block Newton arm");
    if((cfg_.populationSgCurrent!="quasi_fermi" && cfg_.populationSgCurrent!="band_population") ||
       (cfg_.populationSgCurrent!="quasi_fermi" && cfg_.stateVariables!="potential_density"))
        throw std::invalid_argument("invalid population SG arithmetic mode");
    if(cfg_.stateVariables!="potential_quasi_fermi" && cfg_.stateVariables!="potential_density")
        throw std::invalid_argument("unknown state_variables");
    if(cfg_.populationSgBootstrapLinearization!="unchanged" &&
       (cfg_.populationSgBootstrapLinearization!="floor_adjacent_edges" ||
        cfg_.stateVariables!="potential_density" || cfg_.coupledOperator!="bvmethods_tri3_qf" ||
        cfg_.populationSgCurrent!="quasi_fermi" || !(cfg_.populationMinimumDensity_cm3>0.)))
        throw std::invalid_argument("population_sg_bootstrap_linearization floor_adjacent_edges requires BVMethods potential_density, quasi_fermi SG and positive minimum_density_cm3");
    if((cfg_.populationDerivativeRecovery!="full"&&cfg_.populationDerivativeRecovery!="automatic"&&cfg_.populationDerivativeRecovery!="after_protection") ||
       (cfg_.populationDerivativeRecovery!="full"&&cfg_.stateVariables!="potential_density"))
        throw std::invalid_argument("invalid population derivative recovery mode");
    validatePopulationNumerics(cfg_);
    if (!std::isfinite(cfg_.legacyTransportJacobianStep) || cfg_.legacyTransportJacobianStep <= 0.0 ||
        !std::isfinite(cfg_.legacyAvalancheJacobianStep) || cfg_.legacyAvalancheJacobianStep <= 0.0)
        throw std::invalid_argument("NewtonSolver: legacy edge Jacobian steps must be finite and positive");
    if (cfg_.linearRefinementIterations < 0 || cfg_.linearRefinementIterations > 10)
        throw std::invalid_argument("NewtonSolver: linear_refinement_iterations must be between 0 and 10.");
    if (cfg_.jacobian != "analytic" && cfg_.jacobian != "finite_difference")
        throw std::invalid_argument(
            "NewtonSolver: jacobian must be 'analytic' or 'finite_difference'.");
    if (cfg_.quasiFermiReference != "none" &&
        cfg_.quasiFermiReference != "contact_majority" &&
        cfg_.quasiFermiReference != "contact_basin" &&
        cfg_.quasiFermiReference != "contact_nearest_state") {
        throw std::invalid_argument(
            "NewtonSolver: quasi_fermi_reference must be 'none', "
            "'contact_majority', 'contact_basin', or 'contact_nearest_state'.");
    }
    if (cfg_.poissonOnlyQuasiFermiInitialization != "contact_basin" &&
        cfg_.poissonOnlyQuasiFermiInitialization != "preserve_initial") {
        throw std::invalid_argument(
            "NewtonSolver: poisson_only_quasi_fermi_initialization must be "
            "'contact_basin' or 'preserve_initial'.");
    }
    if (cfg_.quasiFermiRecenterOnInitialState &&
        (!cfg_.warmStart || cfg_.quasiFermiReference == "none")) {
        throw std::invalid_argument(
            "NewtonSolver: quasi_fermi_recenter_on_initial_state requires "
            "warm_start=true and a non-'none' quasi_fermi_reference.");
    }
    if (cfg_.residualNorm != "block" && cfg_.residualNorm != "l2")
        throw std::invalid_argument(
            "NewtonSolver: residual_norm must be 'block' or 'l2'.");
    if (cfg_.linearEquilibration.mode != "off" &&
        cfg_.linearEquilibration.mode != "l2_row_column") {
        throw std::invalid_argument(
            "NewtonSolver: linear_equilibration.mode must be 'off' or 'l2_row_column'.");
    }
    if (cfg_.lineSearchMode != "merit" &&
        cfg_.lineSearchMode != "block_filter" &&
        cfg_.lineSearchMode != "block_closure_filter")
        throw std::invalid_argument(
            "NewtonSolver: line_search_mode must be 'merit', 'block_filter', "
            "or 'block_closure_filter'.");
    if (cfg_.quasiFermiUpdateLimitMode != "componentwise_poisson_recorrect" &&
        cfg_.quasiFermiUpdateLimitMode != "uniform_trust_region") {
        throw std::invalid_argument(
            "NewtonSolver: quasi_fermi_update_limit_mode must be "
            "'componentwise_poisson_recorrect' or 'uniform_trust_region'.");
    }
    if (cfg_.quasiFermiTrustRegionGrowthFactor < 1.0 ||
        !std::isfinite(cfg_.quasiFermiTrustRegionGrowthFactor) ||
        cfg_.quasiFermiTrustRegionMaxMultiplier < 1.0 ||
        !std::isfinite(cfg_.quasiFermiTrustRegionMaxMultiplier) ||
        !(cfg_.quasiFermiTrustRegionExpansionThreshold > 0.0) ||
        cfg_.quasiFermiTrustRegionExpansionThreshold > 1.0 ||
        !std::isfinite(cfg_.quasiFermiTrustRegionExpansionThreshold) ||
        !(cfg_.quasiFermiTrustRegionShrinkFactor > 0.0) ||
        cfg_.quasiFermiTrustRegionShrinkFactor > 1.0 ||
        !std::isfinite(cfg_.quasiFermiTrustRegionShrinkFactor) ||
        !(cfg_.quasiFermiTrustRegionMinMultiplier > 0.0) ||
        cfg_.quasiFermiTrustRegionMinMultiplier >
            cfg_.quasiFermiTrustRegionMaxMultiplier ||
        !std::isfinite(cfg_.quasiFermiTrustRegionMinMultiplier)) {
        throw std::invalid_argument(
            "NewtonSolver: invalid quasi-Fermi trust-region expansion controls.");
    }
    if (!(cfg_.residualFilterGamma > 0.0) ||
        !(cfg_.residualFilterGamma < 1.0) ||
        !std::isfinite(cfg_.residualFilterGamma) ||
        cfg_.residualFilterEnvelopeFactor < 1.0 ||
        !std::isfinite(cfg_.residualFilterEnvelopeFactor)) {
        throw std::invalid_argument(
            "NewtonSolver: invalid block residual-filter controls.");
    }
    if (cfg_.stallResidualFloor < 0.0 || !std::isfinite(cfg_.stallResidualFloor)) {
        throw std::invalid_argument(
            "NewtonSolver: stall_residual_floor must be non-negative and finite.");
    }
    if (cfg_.poissonLineSearchStallResidualFloor < 0.0 ||
        !std::isfinite(cfg_.poissonLineSearchStallResidualFloor)) {
        throw std::invalid_argument(
            "NewtonSolver: poisson_line_search_stall_residual_floor must be non-negative and finite.");
    }
    if (cfg_.poissonLineSearchStallRelativeIncrease < 0.0 ||
        !std::isfinite(cfg_.poissonLineSearchStallRelativeIncrease)) {
        throw std::invalid_argument(
            "NewtonSolver: poisson_line_search_stall_relative_increase must be non-negative and finite.");
    }
    if (cfg_.poissonLineSearchStallCarrierResidualFloor < 0.0 ||
        !std::isfinite(cfg_.poissonLineSearchStallCarrierResidualFloor)) {
        throw std::invalid_argument(
            "NewtonSolver: poisson_line_search_stall_carrier_residual_floor must be non-negative and finite.");
    }
    if (cfg_.poissonLineSearchStallContactMajorityQfDropLimit_V < 0.0 ||
        !std::isfinite(cfg_.poissonLineSearchStallContactMajorityQfDropLimit_V)) {
        throw std::invalid_argument(
            "NewtonSolver: poisson_line_search_stall_contact_majority_qf_drop_limit_V must be non-negative and finite.");
    }
    if (cfg_.blockAbsoluteConvergence.mode != "off" &&
        cfg_.blockAbsoluteConvergence.mode != "enforce") {
        throw std::invalid_argument(
            "NewtonSolver: block_absolute_convergence.mode must be 'off' or 'enforce'.");
    }
    const auto validBlockCeiling = [](Real value) {
        return value >= 0.0 && std::isfinite(value);
    };
    if (!validBlockCeiling(cfg_.blockAbsoluteConvergence.psiResidualCeiling) ||
        !validBlockCeiling(cfg_.blockAbsoluteConvergence.electronResidualCeiling) ||
        !validBlockCeiling(cfg_.blockAbsoluteConvergence.holeResidualCeiling) ||
        (cfg_.blockAbsoluteConvergence.mode == "enforce" &&
         (!(cfg_.blockAbsoluteConvergence.psiResidualCeiling > 0.0) ||
          !(cfg_.blockAbsoluteConvergence.electronResidualCeiling > 0.0) ||
          !(cfg_.blockAbsoluteConvergence.holeResidualCeiling > 0.0)))) {
        throw std::invalid_argument(
            "NewtonSolver: invalid block_absolute_convergence ceilings.");
    }
    if (cfg_.contactMajorityQfBranchDropLimit_V < 0.0 ||
        !std::isfinite(cfg_.contactMajorityQfBranchDropLimit_V)) {
        throw std::invalid_argument(
            "NewtonSolver: contact_majority_qf_branch_drop_limit_V must be non-negative and finite.");
    }
    for (const std::string& requestedContact :
         cfg_.contactMajorityQfBranchGuardContacts) {
        const bool exists = std::any_of(
            mesh_.contacts().begin(), mesh_.contacts().end(),
            [&](const Contact& contact) {
                return contact.name == requestedContact;
            });
        if (!exists) {
            throw std::invalid_argument(
                "NewtonSolver: contact_majority_qf_branch_guard_contacts contains unknown contact '" +
                requestedContact + "'.");
        }
    }
    if (cfg_.carrierRegularizationScale < 0.0 ||
        !std::isfinite(cfg_.carrierRegularizationScale)) {
        throw std::invalid_argument(
            "NewtonSolver: carrier_regularization_scale must be non-negative and finite.");
    }
    if (cfg_.carrierDiagonalFloor.scale < 0.0 ||
        !std::isfinite(cfg_.carrierDiagonalFloor.scale)) {
        throw std::invalid_argument(
            "NewtonSolver: carrier_diagonal_floor scale must be non-negative and finite.");
    }
    if (cfg_.carrierDiagonalFloor.minorityDensityRatio < 0.0 ||
        !std::isfinite(cfg_.carrierDiagonalFloor.minorityDensityRatio)) {
        throw std::invalid_argument(
            "NewtonSolver: carrier_diagonal_floor minority_density_ratio must be non-negative and finite.");
    }
    if (cfg_.localUpdateDiagnostics.firstIterations < 0 ||
        cfg_.localUpdateDiagnostics.everyIterations <= 0 ||
        (cfg_.localUpdateDiagnostics.enabled &&
         cfg_.localUpdateDiagnostics.csvFile.empty())) {
        throw std::invalid_argument(
            "NewtonSolver: invalid local_update_diagnostics configuration.");
    }
    validateResidualWeights(
        cfg_.residualWeightPsi,
        cfg_.residualWeightPhin,
        cfg_.residualWeightPhip,
        "NewtonSolver");
}

} // namespace vela
