#include "DCSweepConfigParsing.h"
#include "vela/core/ArithmeticStageInput.h"
#include "vela/simulation/AdaptiveVoltageStepControl.h"
#include "vela/simulation/BoundaryControl.h"
#include "vela/boundary/BoundaryCondition.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/simulation/DCSweepPredictor.h"
#include "vela/simulation/DCSweepStepControl.h"
#include "vela/simulation/ConfigParsing.h"
#include "vela/io/CsvUtils.h"
#include "vela/physics/DopingModel.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <unordered_set>

namespace vela::sweep_detail {

std::string solverMethodName(SolverMethod method)
{
    switch (method) {
        case SolverMethod::Gummel:
            return "gummel";
        case SolverMethod::Newton:
            return "newton";
        case SolverMethod::PoissonOnly:
            return "poisson_only";
        case SolverMethod::FrozenState:
            return "frozen_state";
        case SolverMethod::GummelNewton:
            return "gummel_newton";
    }
    return "gummel";
}

static std::string sanitizedColumnToken(std::string value)
{
    for (char& ch : value) {
        const unsigned char uch = static_cast<unsigned char>(ch);
        if (!std::isalnum(uch))
            ch = '_';
        else
            ch = static_cast<char>(std::tolower(uch));
    }
    if (value.empty())
        value = "terminal";
    return value;
}

std::string terminalChargeName(const TerminalChargeConfig& cfg, std::size_t index)
{
    if (!cfg.name.empty())
        return sanitizedColumnToken(cfg.name);
    if (!cfg.contact.empty())
        return sanitizedColumnToken(cfg.contact);
    return "terminal" + std::to_string(index + 1);
}

std::string capacitanceMnemonic(const std::string& sweepContact, const std::string& terminalName)
{
    return "C" + sanitizedColumnToken(sweepContact) + "_" + sanitizedColumnToken(terminalName);
}

static std::filesystem::path resolveConfigPath(const std::filesystem::path& cfgDir,
                                        const std::string& path)
{
    std::filesystem::path fp(path);
    if (fp.is_relative())
        fp = cfgDir / fp;
    return fp;
}

static long long parseNodeDopingNodeId(const std::string& nodeIdText)
{
    std::size_t consumed = 0;
    long long parsedNodeId = 0;
    try {
        parsedNodeId = std::stoll(nodeIdText, &consumed);
    } catch (const std::exception&) {
        throw std::runtime_error(
            "DCSweep: node_doping_file has invalid node id '" + nodeIdText + "'");
    }
    if (consumed != nodeIdText.size()) {
        throw std::runtime_error(
            "DCSweep: node_doping_file has invalid node id '" + nodeIdText + "'");
    }
    return parsedNodeId;
}

static Real parseNodeDopingConcentration(const std::string& value,
                                  const std::string& column,
                                  long long nodeId,
                                  UnitScalingConfig scaling)
{
    std::size_t consumed = 0;
    Real parsed = 0.0;
    try {
        parsed = std::stod(value, &consumed);
    } catch (const std::exception&) {
        throw std::runtime_error(
            "DCSweep: node_doping_file has invalid " + column + " '" + value +
            "' for node id " + std::to_string(nodeId));
    }
    if (consumed != value.size()) {
        throw std::runtime_error(
            "DCSweep: node_doping_file has invalid " + column + " '" + value +
            "' for node id " + std::to_string(nodeId));
    }
    if (!std::isfinite(parsed)) {
        throw std::runtime_error(
            "DCSweep: node_doping_file has non-finite " + column + " '" + value +
            "' for node id " + std::to_string(nodeId));
    }
    return scaling.concentrationToInternal(parsed);
}

static TerminalChargeConfig terminalChargeConfigFromJson(const nlohmann::json& chargeCfg,
                                                  const DCSweepConfig& sweep,
                                                  std::size_t index,
                                                  UnitScalingConfig scaling)
{
    TerminalChargeConfig config;
    config.name = chargeCfg.value("name", std::string{});
    config.contact = chargeCfg.value("contact", sweep.chargeContact.empty() ? sweep.contact : sweep.chargeContact);
    config.regions = chargeCfg.value("regions", sweep.chargeRegions);
    config.contactRadius = chargeCfg.contains("contact_radius")
        ? scaling.lengthToInternal(chargeCfg.at("contact_radius").get<Real>())
        : sweep.chargeContactRadius;
    config.includeMobileCharge = chargeCfg.value("include_mobile_charge", config.includeMobileCharge);
    config.includeIonizedDopants = chargeCfg.value("include_ionized_dopants", config.includeIonizedDopants);
    config.perMeter = chargeCfg.value("per_meter", sweep.chargePerMeter);
    config.depth_m = chargeCfg.contains("depth_m")
        ? scaling.lengthToInternal(chargeCfg.at("depth_m").get<Real>())
        : sweep.chargeDepth_m;
    if (config.name.empty())
        config.name = terminalChargeName(config, index);
    if (!config.perMeter && config.depth_m <= 0.0)
        throw std::invalid_argument("DCSweep: sweep terminal charge depth_m must be positive.");
    return config;
}

DDSolutionValidationOptions validationOptionsFromJson(const nlohmann::json& cfg)
{
    DDSolutionValidationOptions options;
    const auto validation = cfg.value("validation", nlohmann::json::object());
    options.carrierFloor = validation.value("carrier_floor", options.carrierFloor);
    options.enforceMinimumCarrierDensity =
        validation.value("enforce_minimum_carrier_density", options.enforceMinimumCarrierDensity);
    options.minimumCarrierDensity =
        validation.value("minimum_carrier_density", options.minimumCarrierDensity);
    options.checkContactQuasiFermiBias =
        validation.value("check_contact_quasi_fermi_bias", options.checkContactQuasiFermiBias);
    options.contactPotentialAbsTolerance =
        validation.value("contact_potential_abs_tolerance", options.contactPotentialAbsTolerance);
    options.contactPotentialRelTolerance =
        validation.value("contact_potential_rel_tolerance", options.contactPotentialRelTolerance);
    if (options.carrierFloor < 0.0)
        throw std::invalid_argument("DCSweep: validation.carrier_floor must be non-negative.");
    if (options.enforceMinimumCarrierDensity && options.minimumCarrierDensity < 0.0)
        throw std::invalid_argument(
            "DCSweep: validation.minimum_carrier_density must be non-negative.");
    if (options.contactPotentialAbsTolerance < 0.0 ||
        options.contactPotentialRelTolerance < 0.0) {
        throw std::invalid_argument(
            "DCSweep: validation contact tolerances must be non-negative.");
    }
    return options;
}


static std::string normalizedSolverMethod(const nlohmann::json& cfg)
{
    std::string method = "gummel";
    if (cfg.contains("solver")) {
        const auto& solver = cfg.at("solver");
        if (solver.contains("method"))
            method = solver.at("method").get<std::string>();
        else if (solver.contains("type"))
            method = solver.at("type").get<std::string>();
    }

    std::transform(method.begin(), method.end(), method.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    return method;
}

SolverMethod solverMethodFromJson(const nlohmann::json& cfg)
{
    const std::string method = normalizedSolverMethod(cfg);
    if (method == "gummel")
        return SolverMethod::Gummel;
    if (method == "newton")
        return SolverMethod::Newton;
    if (method == "poisson_only" || method == "aba_poisson")
        return SolverMethod::PoissonOnly;
    if (method == "frozen_state" || method == "diagnostic_state_replay")
        return SolverMethod::FrozenState;
    if (method == "gummel_newton" || method == "hybrid")
        return SolverMethod::GummelNewton;
    throw std::invalid_argument(
        "DCSweep: solver.method/type must be 'gummel', 'newton', "
        "'poisson_only', 'frozen_state', or 'gummel_newton'.");
}

HybridHandoffConfig hybridHandoffConfigFromJson(const nlohmann::json& solverJson)
{
    HybridHandoffConfig hybrid;
    if (!solverJson.contains("handoff"))
        return hybrid;

    const auto& handoff = solverJson.at("handoff");
    if (!handoff.is_object())
        throw std::invalid_argument("DCSweep: solver.handoff must be an object.");

    const std::string fallback = handoff.value("fallback", std::string("none"));
    if (fallback == "none") {
        hybrid.fallbackToGummelOnNewtonFailure = false;
    } else if (fallback == "gummel_on_newton_failure") {
        hybrid.fallbackToGummelOnNewtonFailure = true;
    } else {
        throw std::invalid_argument(
            "DCSweep: solver.handoff.fallback must be 'none' or "
            "'gummel_on_newton_failure'.");
    }

    hybrid.requireGummelConvergence =
        handoff.value("require_gummel_convergence", hybrid.requireGummelConvergence);
    if (handoff.contains("gummel_max_iter")) {
        hybrid.gummelMaxIter = handoff.at("gummel_max_iter").get<int>();
        if (hybrid.gummelMaxIter < 0)
            throw std::invalid_argument(
                "DCSweep: solver.handoff.gummel_max_iter must be non-negative.");
    }
    if (handoff.contains("newton_max_iter")) {
        hybrid.newtonMaxIter = handoff.at("newton_max_iter").get<int>();
        if (hybrid.newtonMaxIter < 0)
            throw std::invalid_argument(
                "DCSweep: solver.handoff.newton_max_iter must be non-negative.");
    }
    return hybrid;
}

static bool isAllowedSweepPredictorField(const std::string& field)
{
    return field == "psi" || field == "phin" || field == "phip";
}

static void parseSweepContinuationConfig(const nlohmann::json& sweepJson,
                                  DCSweepConfig&        sweep)
{
    if (const auto mode = detail::configuredDCSweepPredictorMode(sweepJson)) {
        sweep.continuation.predictor.mode = *mode;
        sweep.continuation.predictorConfigured = true;
    }
    if (!sweepJson.contains("continuation"))
        return;
    const auto& continuation = sweepJson.at("continuation");

    if (continuation.contains("predictor")) {
        const auto& predictor = continuation.at("predictor");
        if (predictor.contains("fields")) {
            const auto& fields = predictor.at("fields");
            if (!fields.is_array())
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.predictor.fields must be an array.");
            sweep.continuation.predictor.fields.clear();
            for (const auto& entry : fields) {
                const std::string field = entry.get<std::string>();
                if (!isAllowedSweepPredictorField(field)) {
                    throw std::invalid_argument(
                        "DCSweep: sweep.continuation.predictor.fields entries must be "
                        "'psi', 'phin', or 'phip'.");
                }
                sweep.continuation.predictor.fields.push_back(field);
            }
        }
        sweep.continuation.predictor.retryFromAcceptedOnFailure =
            predictor.value("retry_from_accepted_on_failure", false);
        sweep.continuation.predictor.stabilizePopulationExtrapolation =
            predictor.value("stabilize_population_extrapolation", false);
        if (sweep.continuation.predictor.stabilizePopulationExtrapolation &&
            !sweep.continuation.predictor.retryFromAcceptedOnFailure)
            throw std::invalid_argument("DCSweep: stabilize_population_extrapolation requires retry_from_accepted_on_failure.");
        sweep.continuation.predictor.maxExtrapolationRatio = predictor.value(
            "max_extrapolation_ratio",
            sweep.continuation.predictor.maxExtrapolationRatio);
        if (!std::isfinite(sweep.continuation.predictor.maxExtrapolationRatio) ||
            sweep.continuation.predictor.maxExtrapolationRatio < 1.0) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.predictor.max_extrapolation_ratio "
                "must be finite and at least 1.");
        }
        if (sweep.continuation.predictor.mode != "none" &&
            sweep.continuation.predictor.fields.empty()) {
            sweep.continuation.predictor.fields = {"psi", "phin", "phip"};
        }
    }

    if (continuation.contains("branch_acceptance")) {
        const auto& branchAcceptance = continuation.at("branch_acceptance");
        if (!branchAcceptance.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance must be an object.");
        sweep.continuation.branchAcceptance.terminalCurrentConsistency =
            branchAcceptance.value(
                "terminal_current_consistency",
                sweep.continuation.branchAcceptance.terminalCurrentConsistency);
        sweep.continuation.branchAcceptance.minTerminalCurrentRatio =
            branchAcceptance.value(
                "min_terminal_current_ratio",
                sweep.continuation.branchAcceptance.minTerminalCurrentRatio);
        if (!std::isfinite(sweep.continuation.branchAcceptance.minTerminalCurrentRatio) ||
            sweep.continuation.branchAcceptance.minTerminalCurrentRatio < 0.0) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance.min_terminal_current_ratio "
                "must be finite and non-negative.");
        }
        sweep.continuation.branchAcceptance.terminalKcl =
            branchAcceptance.value(
                "terminal_kcl",
                sweep.continuation.branchAcceptance.terminalKcl);
        if (branchAcceptance.contains("terminal_kcl_contacts")) {
            const auto& contacts = branchAcceptance.at("terminal_kcl_contacts");
            if (!contacts.is_array()) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.branch_acceptance."
                    "terminal_kcl_contacts must be an array.");
            }
            sweep.continuation.branchAcceptance.terminalKclContacts =
                contacts.get<std::vector<std::string>>();
        }
        sweep.continuation.branchAcceptance.minCurrentToKclRatio =
            branchAcceptance.value(
                "min_current_to_kcl_ratio",
                sweep.continuation.branchAcceptance.minCurrentToKclRatio);
        if (sweep.continuation.branchAcceptance.terminalKcl &&
            (!std::isfinite(
                 sweep.continuation.branchAcceptance.minCurrentToKclRatio) ||
             sweep.continuation.branchAcceptance.minCurrentToKclRatio <= 0.0)) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance."
                "min_current_to_kcl_ratio must be finite and positive when "
                "terminal_kcl is enabled.");
        }
        sweep.continuation.branchAcceptance.psiPhinJump =
            branchAcceptance.value(
                "psi_phin_jump",
                sweep.continuation.branchAcceptance.psiPhinJump);
        if (branchAcceptance.contains("max_psi_phin_jump_V")) {
            sweep.continuation.branchAcceptance.maxPsiPhinJump_V =
                branchAcceptance.at("max_psi_phin_jump_V").get<Real>();
        }
        if (sweep.continuation.branchAcceptance.psiPhinJump &&
            (!std::isfinite(sweep.continuation.branchAcceptance.maxPsiPhinJump_V) ||
             sweep.continuation.branchAcceptance.maxPsiPhinJump_V < 0.0)) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance.max_psi_phin_jump_V "
                "must be finite and non-negative when psi_phin_jump is enabled.");
        }
        sweep.continuation.branchAcceptance.carrierDensityJump =
            branchAcceptance.value(
                "carrier_density_jump",
                sweep.continuation.branchAcceptance.carrierDensityJump);
        if (branchAcceptance.contains("max_electron_density_jump_dex")) {
            sweep.continuation.branchAcceptance.maxElectronDensityJumpDex =
                branchAcceptance.at("max_electron_density_jump_dex").get<Real>();
        }
        if (branchAcceptance.contains("max_electron_density_jump_p95_abs_dex")) {
            sweep.continuation.branchAcceptance.maxElectronDensityJumpP95AbsDex =
                branchAcceptance.at("max_electron_density_jump_p95_abs_dex").get<Real>();
        }
        if (sweep.continuation.branchAcceptance.carrierDensityJump &&
            (!std::isfinite(sweep.continuation.branchAcceptance.maxElectronDensityJumpDex) ||
             sweep.continuation.branchAcceptance.maxElectronDensityJumpDex < 0.0)) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance.max_electron_density_jump_dex "
                "must be finite and non-negative when carrier_density_jump is enabled.");
        }
        if (sweep.continuation.branchAcceptance.carrierDensityJump &&
            branchAcceptance.contains("max_electron_density_jump_p95_abs_dex") &&
            (!std::isfinite(sweep.continuation.branchAcceptance.maxElectronDensityJumpP95AbsDex) ||
             sweep.continuation.branchAcceptance.maxElectronDensityJumpP95AbsDex < 0.0)) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance."
                "max_electron_density_jump_p95_abs_dex "
                "must be finite and non-negative when carrier_density_jump is enabled.");
        }
    }

    if (continuation.contains("arclength")) {
        const auto& arclength = continuation.at("arclength");
        if (!arclength.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.arclength must be an object.");
        SweepArclengthConfig& cfg = sweep.continuation.arclength;
        cfg.enabled = arclength.value("enabled", cfg.enabled);
        cfg.predictor = arclength.value("predictor", cfg.predictor);
        if (cfg.predictor != "tangent") {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.arclength.predictor must be 'tangent'.");
        }
        cfg.core.enabled = cfg.enabled;
        cfg.core.initialStep = arclength.value("initial_step", cfg.core.initialStep);
        cfg.core.minStep = arclength.value("min_step", cfg.core.minStep);
        cfg.core.maxStep = arclength.value("max_step", cfg.core.maxStep);
        cfg.core.growthFactor = arclength.value("growth_factor", cfg.core.growthFactor);
        cfg.core.shrinkFactor = arclength.value("shrink_factor", cfg.core.shrinkFactor);
        cfg.core.maxCorrectorIterations =
            arclength.value("max_corrector_iterations", cfg.core.maxCorrectorIterations);
        cfg.core.correctorTolerance =
            arclength.value("corrector_tolerance", cfg.core.correctorTolerance);
        cfg.core.maxStepRetries = arclength.value("max_step_retries", cfg.core.maxStepRetries);
        cfg.core.parameterScale = arclength.value("parameter_scale", cfg.core.parameterScale);
        cfg.core.stateWeight = arclength.value("state_weight", cfg.core.stateWeight);
        cfg.core.dampingFactor = arclength.value("damping_factor", cfg.core.dampingFactor);
        cfg.core.maxLineSearchSteps =
            arclength.value("max_line_search_steps", cfg.core.maxLineSearchSteps);
        cfg.core.lineSearchRelativeIncreaseTolerance = arclength.value(
            "line_search_relative_increase_tolerance",
            cfg.core.lineSearchRelativeIncreaseTolerance);
        cfg.core.maxParameterUpdate =
            arclength.value("max_parameter_update", cfg.core.maxParameterUpdate);
        cfg.biasFiniteDifferenceStep_V =
            arclength.value("bias_finite_difference_step_V", cfg.biasFiniteDifferenceStep_V);
        cfg.sourceJacobianMode =
            arclength.value("source_jacobian", cfg.sourceJacobianMode);
        cfg.initialSecantStateFile =
            arclength.value("initial_secant_state_file", cfg.initialSecantStateFile);
        if (arclength.contains("initial_secant_bias_V")) {
            cfg.initialSecantBias_V = arclength.at("initial_secant_bias_V").get<Real>();
        }

        if (cfg.enabled) {
            auto requirePositive = [&](Real value, const char* key) {
                if (!std::isfinite(value) || value <= 0.0) {
                    throw std::invalid_argument(
                        std::string("DCSweep: sweep.continuation.arclength.") + key +
                        " must be finite and positive when arclength continuation is enabled.");
                }
            };
            requirePositive(cfg.core.initialStep, "initial_step");
            requirePositive(cfg.core.minStep, "min_step");
            requirePositive(cfg.core.maxStep, "max_step");
            requirePositive(cfg.core.parameterScale, "parameter_scale");
            requirePositive(cfg.biasFiniteDifferenceStep_V, "bias_finite_difference_step_V");
            if (!cfg.sourceJacobianMode.empty() &&
                cfg.sourceJacobianMode != "frozen" &&
                cfg.sourceJacobianMode != "local_ad" &&
                cfg.sourceJacobianMode != "finite_difference") {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.source_jacobian must be "
                    "'frozen', 'local_ad', or 'finite_difference'.");
            }
            const bool haveSecantFile = !cfg.initialSecantStateFile.empty();
            const bool haveSecantBias = std::isfinite(cfg.initialSecantBias_V);
            if (haveSecantFile != haveSecantBias) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength initial_secant_state_file "
                    "and initial_secant_bias_V must be supplied together.");
            }
            if (haveSecantBias && cfg.initialSecantBias_V == sweep.start) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.initial_secant_bias_V "
                    "must differ from sweep.start.");
            }
            if (!std::isfinite(cfg.core.stateWeight) || cfg.core.stateWeight < 0.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.state_weight must be finite "
                    "and non-negative.");
            }
            if (!std::isfinite(cfg.core.dampingFactor) ||
                cfg.core.dampingFactor <= 0.0 || cfg.core.dampingFactor > 1.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.damping_factor must be in (0, 1].");
            }
            if (cfg.core.maxLineSearchSteps < 0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.max_line_search_steps "
                    "must be non-negative.");
            }
            if (!std::isfinite(cfg.core.lineSearchRelativeIncreaseTolerance) ||
                cfg.core.lineSearchRelativeIncreaseTolerance < 0.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength."
                    "line_search_relative_increase_tolerance must be finite and "
                    "non-negative.");
            }
            if (!std::isfinite(cfg.core.maxParameterUpdate) ||
                cfg.core.maxParameterUpdate < 0.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.max_parameter_update "
                    "must be finite and non-negative.");
            }
            if (cfg.core.minStep > cfg.core.maxStep) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.min_step must not exceed max_step.");
            }
            if (cfg.core.initialStep < cfg.core.minStep ||
                cfg.core.initialStep > cfg.core.maxStep) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.initial_step must lie within "
                    "[min_step, max_step].");
            }
            if (!std::isfinite(cfg.core.growthFactor) || cfg.core.growthFactor < 1.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.growth_factor must be finite "
                    "and at least 1.");
            }
            if (!std::isfinite(cfg.core.shrinkFactor) ||
                cfg.core.shrinkFactor <= 0.0 || cfg.core.shrinkFactor >= 1.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.shrink_factor must be in (0, 1).");
            }
            if (cfg.core.maxCorrectorIterations <= 0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.max_corrector_iterations "
                    "must be positive.");
            }
            if (!std::isfinite(cfg.core.correctorTolerance) ||
                cfg.core.correctorTolerance <= 0.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.corrector_tolerance "
                    "must be finite and positive.");
            }
            if (cfg.core.maxStepRetries < 0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.max_step_retries "
                    "must be non-negative.");
            }
        }
    }
}

DCSweepConfig dcSweepConfigFromJson(const nlohmann::json& cfg,
                                    const std::filesystem::path& cfgDir,
                                    UnitScalingConfig scaling)
{
    const auto& j = cfg.at("sweep");
    DCSweepConfig sweep;
    if (cfg.contains("decimal_stage_controls"))
        sweep.arithmeticVoltageControls.emplace();
    const auto loadControl = [&](const std::string& name, Real compatibility,
                                 ArithmeticReal ArithmeticSweepVoltageControls::*field) {
        if (sweep.arithmeticVoltageControls)
            (*sweep.arithmeticVoltageControls).*field = stageControl(cfg, "sweep", name, compatibility);
        return compatibility;
    };
    const auto readBiasPoints = [&](const char* key, bool requirePoints,
                                    std::vector<ArithmeticReal> ArithmeticSweepVoltageControls::*field) {
        const std::string label = std::string("sweep.") + key;
        const nlohmann::json* decimals = nullptr;
        if (cfg.contains("decimal_stage_controls")) {
            const auto& metadata = cfg.at("decimal_stage_controls").at("sweep");
            if (metadata.contains(key))
                decimals = &metadata.at(key);
        }
        std::vector<Real> biases;
        if (!j.contains(key) && !decimals)
            return biases;
        if (!j.contains(key) || !j.at(key).is_array())
            throw std::invalid_argument("DCSweep: " + label + " must be an array of numbers.");
        const auto& points = j.at(key);
        if (requirePoints && points.empty())
            throw std::invalid_argument("DCSweep: " + label + " must not be empty.");
        if (decimals && (!decimals->is_array() || decimals->size() != points.size()))
            throw std::invalid_argument("decimal_stage_controls size differs from deck for " + label);
        biases.reserve(points.size());
        for (std::size_t i = 0; i < points.size(); ++i) {
            const auto& entry = points.at(i);
            if (!entry.is_number() || !std::isfinite(entry.get<Real>()))
                throw std::invalid_argument("DCSweep: " + label + " entries must be finite numbers.");
            const Real compatibility = entry.get<Real>();
            if (sweep.arithmeticVoltageControls)
                ((*sweep.arithmeticVoltageControls).*field).push_back(decimals
                    ? decimalStageControl(decimals->at(i), label + "[" + std::to_string(i) + "]", compatibility)
                    : ArithmeticReal(compatibility));
            biases.push_back(compatibility);
        }
        return biases;
    };
    sweep.scaling = scaling;
    sweep.mode = curveSweepModeFromString(j.value("mode", std::string("iv")));
    sweep.contact = j.at("contact").get<std::string>();
    using VoltageControls = ArithmeticSweepVoltageControls;
    sweep.start = loadControl("start", j.at("start").get<Real>(), &VoltageControls::start);
    sweep.stop = loadControl("stop", j.at("stop").get<Real>(), &VoltageControls::stop);
    sweep.step = loadControl("step", j.at("step").get<Real>(), &VoltageControls::step);
    sweep.biasPoints = readBiasPoints("bias_points", true, &VoltageControls::biasPoints);
    if (j.contains("voltage_goals")) {
        const auto& goals = j.at("voltage_goals");
        if (!goals.is_array() || goals.empty() || sweep.start == sweep.stop)
            throw std::invalid_argument("DCSweep: voltage_goals require a nonzero primary ramp and a nonempty list.");
        for (const auto& goal : goals) {
            if (goal.size() != 3 || !goal.contains("contact") ||
                !goal.contains("start_V") || !goal.contains("stop_V"))
                throw std::invalid_argument("DCSweep: voltage goal requires contact, start_V and stop_V.");
            auto& target = sweep.voltageGoals.emplace_back(
                goal.at("contact").get<std::string>(), goal.at("start_V").get<Real>(), goal.at("stop_V").get<Real>());
            if (target.contact.empty() || !std::isfinite(target.start_V) || !std::isfinite(target.stop_V))
                throw std::invalid_argument("DCSweep: voltage goal requires a named contact and finite endpoints.");
        }
    }
    const Real nominalStep = std::abs(sweep.step);
    sweep.shrinkFactor = loadControl("shrink_factor", j.value("shrink_factor", sweep.shrinkFactor),
                                    &VoltageControls::shrinkFactor);
    sweep.growthFactor = loadControl("growth_factor", j.value("growth_factor", sweep.growthFactor),
                                    &VoltageControls::growthFactor);
    sweep.stepGrowthMode = j.value("step_growth_mode", sweep.stepGrowthMode);
    sweep.stopBelowMinimumStep = j.value("stop_below_minimum_step", false);
    sweep.preserveStepAfterOutputClip = j.value("preserve_step_after_output_clip", false);
    if (sweep.stepGrowthMode != "fixed" && sweep.stepGrowthMode != "newton_iterations") {
        throw std::invalid_argument(
            "DCSweep: sweep.step_growth_mode must be 'fixed' or 'newton_iterations'.");
    }
    sweep.maxRetries = j.value("max_retries", sweep.maxRetries);
    sweep.initialStep = loadControl("initial_step", j.value("initial_step", nominalStep),
                                    &VoltageControls::initialStep);
    sweep.minStep = loadControl("min_step", j.value("min_step", nominalStep * std::pow(sweep.shrinkFactor, sweep.maxRetries)),
                                &VoltageControls::minStep);
    sweep.maxStep = loadControl("max_step", j.value("max_step", nominalStep), &VoltageControls::maxStep);
    sweep.stopOnFailure = j.value("stop_on_failure", sweep.stopOnFailure);
    sweep.currentContact = j.value("current_contact", sweep.contact);
    sweep.writeVtk = j.value("write_vtk", cfg.value("write_vtk", false));
    sweep.csvFile = j.value("csv_file", cfg.value("output_csv", sweep.csvFile));
    sweep.vtkPrefix = j.value("vtk_prefix", cfg.value("output_vtk_prefix", std::string("dc_sweep")));
    sweep.vtkFormat = j.value("vtk_format", sweep.vtkFormat);
    if (sweep.vtkFormat != "legacy" && sweep.vtkFormat != "vtu")
        throw std::invalid_argument("DCSweep: sweep.vtk_format must be 'legacy' or 'vtu'.");
    if (j.contains("vtk_fields")) {
        const auto& fields = j.at("vtk_fields");
        if (!fields.is_array())
            throw std::invalid_argument("DCSweep: sweep.vtk_fields must be an array of strings.");
        for (const auto& entry : fields) {
            if (!entry.is_string() || entry.get<std::string>().empty())
                throw std::invalid_argument("DCSweep: sweep.vtk_fields entries must be non-empty strings.");
            sweep.vtkFields.push_back(entry.get<std::string>());
        }
    }
    sweep.vtkBinary = j.value("vtk_binary", sweep.vtkBinary);
    sweep.vtkBoxTransport = j.value("vtk_box_transport", false);
    sweep.vtkAverageBoxElectricField = j.value("vtk_average_box_electric_field", false);
    if (j.contains("vtk_field_data")) {
        const auto& metadata = j.at("vtk_field_data");
        if (!metadata.is_object())
            throw std::invalid_argument("DCSweep: sweep.vtk_field_data must be an object.");
        const std::unordered_set<std::string> reserved = {
            "VelaVersion", "SweepContact", "Bias_V", "PointIndex", "Converged",
            "GoalReached", "goal_reached", sweep.contact + "_OuterVoltage_V",
            sweep.contact + "_InnerVoltage_V"};
        for (const auto& [name, value] : metadata.items()) {
            const auto letter = [](unsigned char c) {
                return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
            };
            if (name.empty() || !letter(name.front()) ||
                !std::all_of(name.begin(), name.end(), [&](unsigned char c) {
                    return letter(c) || (c >= '0' && c <= '9');
                }) || reserved.contains(name) || name.ends_with("_TotalCurrent_A_per_um"))
                throw std::invalid_argument("DCSweep: invalid or reserved vtk_field_data key '" + name + "'.");
            if (value.is_string()) {
                sweep.vtkFieldDataStrings.emplace_back(name, value.get<std::string>());
            } else if (value.is_number() && std::isfinite(value.get<Real>())) {
                sweep.vtkFieldDataValues.emplace_back(name, value.get<Real>());
            } else {
                throw std::invalid_argument("DCSweep: vtk_field_data values must be strings or finite numbers.");
            }
        }
        sweep.vtkFieldDataEnabled = true;
    }
    sweep.vtkBiasPoints = readBiasPoints("vtk_bias_points", false, &VoltageControls::vtkBiasPoints);
    sweep.mandatoryBiasPoints = readBiasPoints("required_bias_points", false, &VoltageControls::vtkBiasPoints);
    sweep.mandatoryBiasPoints.insert(sweep.mandatoryBiasPoints.end(),
        sweep.vtkBiasPoints.begin(), sweep.vtkBiasPoints.end());
    sweep.csvAllContacts = j.value("csv_all_contacts", sweep.csvAllContacts);
    sweep.dopingWellCurrent = j.value("doping_well_current", false);
    sweep.initialStateFile = j.value("initial_state_file", std::string{});
    sweep.writeSecantFile = j.value("write_secant_file", std::string{});
    sweep.resumeSecantFile = j.value("resume_secant_file", std::string{});
    sweep.writeStateFile = j.value("write_state_file", std::string{});
    sweep.frozenStateComputeCurrent =
        j.value("frozen_state_compute_current", sweep.frozenStateComputeCurrent);
    if (j.contains("frozen_supply_voltage_V")) {
        const auto& supply = j.at("frozen_supply_voltage_V");
        if (!supply.is_number() || !std::isfinite(supply.get<Real>()))
            throw std::invalid_argument("DCSweep: frozen_supply_voltage_V must be a finite terminal voltage.");
        sweep.frozenSupplyVoltage_V = supply.get<Real>();
    }
    if (j.contains("initialization")) {
        const auto& init = j.at("initialization");
        if (!init.is_object())
            throw std::invalid_argument("DCSweep: sweep.initialization must be an object.");
        sweep.initialization.mode = init.value("mode", std::string("none"));
        if (sweep.initialization.mode != "none" &&
            sweep.initialization.mode != "poisson_block") {
            throw std::invalid_argument(
                "DCSweep: sweep.initialization.mode must be 'none' or 'poisson_block'.");
        }
        sweep.initialization.diagnosticCsv =
            init.value("diagnostic_csv", std::string{});
        sweep.initialization.poissonMaxIter = init.value("poisson_max_iter", 0);
        if (sweep.initialization.poissonMaxIter < 0 ||
            (sweep.initialization.poissonMaxIter > 0 &&
             sweep.initialization.mode != "poisson_block")) {
            throw std::invalid_argument(
                "DCSweep: initialization.poisson_max_iter must be non-negative and requires poisson_block.");
        }
        sweep.initialization.writeStateFile =
            init.value("write_state_file", std::string{});
    }
    if (!sweep.initialStateFile.empty() &&
        sweep.initialization.mode == "poisson_block") {
        throw std::invalid_argument(
            "DCSweep: sweep.initialization.mode='poisson_block' cannot be combined with initial_state_file.");
    }
    if (j.contains("external_circuit")) {
        const auto& circuit = j.at("external_circuit");
        if (!circuit.is_object())
            throw std::invalid_argument("DCSweep: sweep.external_circuit must be an object.");
        const std::string mode = circuit.value("mode", std::string("series_resistor"));
        if (mode != "series_resistor" && mode != "prescribed_current")
            throw std::invalid_argument(
                "DCSweep: sweep.external_circuit.mode must be series_resistor or prescribed_current.");
        sweep.externalResistor.prescribedCurrent = mode == "prescribed_current";
        sweep.externalResistor.enabled = circuit.value("enabled", true);
        sweep.externalResistor.solver =
            circuit.value("solver", sweep.externalResistor.solver);
        if (sweep.externalResistor.solver != "nested_scalar" &&
            sweep.externalResistor.solver != "coupled_newton") {
            throw std::invalid_argument(
                "DCSweep: sweep.external_circuit.solver must be "
                "'nested_scalar' or 'coupled_newton'.");
        }
        if (circuit.contains("coupled_current")) {
            const auto& mode = circuit.at("coupled_current");
            if (!sweep.externalResistor.enabled || sweep.externalResistor.solver != "coupled_newton" ||
                (mode != "direct" && mode != "doping_well"))
                throw std::invalid_argument("coupled_current requires coupled_newton and direct or doping_well");
            sweep.externalResistor.coupledCurrent = mode.get<std::string>();
        }
        sweep.externalResistor.coupledStepControl = detail::externalResistorStepControl(circuit);
        const bool quasistationary = sweep.externalResistor.solver == "coupled_newton" &&
            sweep.externalResistor.coupledStepControl == "quasistationary";
        if (quasistationary) {
            sweep.stepGrowthMode = "newton_iterations";
            sweep.externalResistor.coupledInitialOuterStep_V = sweep.initialStep;
            sweep.externalResistor.coupledMinOuterStep_V = sweep.minStep > 0.0
                ? sweep.minStep : sweep.externalResistor.coupledMinOuterStep_V;
            sweep.externalResistor.coupledMaxOuterStep_V = sweep.maxStep;
            sweep.externalResistor.coupledOuterGrowthFactor = sweep.growthFactor;
            sweep.externalResistor.coupledOuterShrinkFactor = sweep.shrinkFactor;
            sweep.externalResistor.coupledMaxStepRetries = std::numeric_limits<int>::max();
        }
        const auto compatibility = circuit.at("resistance_ohm_um").get<Real>();
        sweep.externalResistor.resistance_ohm_um = compatibility;
        if (cfg.contains("decimal_stage_controls")) {
            sweep.externalResistor.decimalResistance_ohm_um =
                stageControl(cfg, "sweep", "resistance_ohm_um", compatibility);
        }
        sweep.externalResistor.currentDirection =
            circuit.value("current_direction", 1.0);
        sweep.externalResistor.initialInnerVoltage_V =
            circuit.value("initial_inner_voltage_V", sweep.start);
        sweep.externalResistor.residualTolerance_V =
            circuit.value("residual_tolerance_V", 1.0e-6);
        sweep.externalResistor.loadLineConvergenceMode =
            circuit.value("load_line_convergence_mode", std::string{"enforce"});
        sweep.externalResistor.physicalAcceptanceMode=circuit.value("physical_acceptance_mode",std::string{"auto"});
        if(sweep.externalResistor.physicalAcceptanceMode!="auto" &&
           sweep.externalResistor.physicalAcceptanceMode!="enforce" && sweep.externalResistor.physicalAcceptanceMode!="report")
            throw std::invalid_argument("physical_acceptance_mode must be enforce or report");
        sweep.externalResistor.voltageTolerance_V =
            circuit.value("voltage_tolerance_V", 1.0e-8);
        sweep.externalResistor.maxInnerVoltageStep_V =
            circuit.value("max_inner_voltage_step_V", 0.1);
        sweep.externalResistor.maxBracketSteps =
            circuit.value("max_bracket_steps", 200);
        const int inheritedNewtonBudget=sweep.externalResistor.solver=="coupled_newton"
            ? cfg.value("solver",nlohmann::json::object()).value("max_iter",20):40;
        sweep.externalResistor.maxIterations =
            circuit.value("max_iterations",inheritedNewtonBudget);
        sweep.externalResistor.coupledEquationTolerance = circuit.value(
            "coupled_equation_tolerance",
            sweep.externalResistor.coupledEquationTolerance);
        if (circuit.contains("coupled_update_convergence")) {
            const auto& metric = circuit.at("coupled_update_convergence");
            if (!metric.is_object())
                throw std::invalid_argument("coupled_update_convergence must be an object");
            auto& update = sweep.externalResistor.coupledUpdateConvergence;
            update.mode = metric.value("mode", update.mode);
            update.digits = metric.value("digits", update.digits);
            update.potentialReference_V = metric.value("potential_reference_V", update.potentialReference_V);
            update.electronReference_cm3 = metric.value("electron_reference_cm3", update.electronReference_cm3);
            update.holeReference_cm3 = metric.value("hole_reference_cm3", update.holeReference_cm3);
            update.contactReference_V = metric.value("contact_reference_V", update.contactReference_V);
            update.diagnosticCsv = metric.value("diagnostic_csv", update.diagnosticCsv);
            validateDensityUpdateConvergence(update);
            if (update.mode != "off" && sweep.externalResistor.solver != "coupled_newton")
                throw std::invalid_argument("coupled_update_convergence requires coupled_newton");
        }
        sweep.externalResistor.coupledVoltageCoefficient = circuit.value(
            "coupled_voltage_coefficient",
            sweep.externalResistor.prescribedCurrent ? 0.0 : 1.0);
        if (sweep.externalResistor.prescribedCurrent &&
            (sweep.externalResistor.solver != "coupled_newton" ||
             sweep.externalResistor.coupledStepControl != "quasistationary" ||
             sweep.externalResistor.coupledVoltageCoefficient != 0.0 ||
             sweep.initialStateFile.empty()))
            throw std::invalid_argument("DCSweep: prescribed_current requires coupled Newton, "
                                        "Quasistationary controls, and an accepted restart state.");
        sweep.externalResistor.currentDirectionalStep = circuit.value(
            "current_directional_step",
            sweep.externalResistor.currentDirectionalStep);
        sweep.externalResistor.coupledDampingFactor = circuit.value(
            "coupled_damping_factor",
            sweep.externalResistor.coupledDampingFactor);
        sweep.externalResistor.coupledMaxLineSearchSteps = circuit.value(
            "coupled_max_line_search_steps",
            sweep.externalResistor.coupledMaxLineSearchSteps);
        sweep.externalResistor.coupledInitialOuterStep_V = circuit.value(
            "coupled_initial_outer_step_V",
            sweep.externalResistor.coupledInitialOuterStep_V);
        sweep.externalResistor.coupledMinOuterStep_V = circuit.value(
            "coupled_min_outer_step_V",
            sweep.externalResistor.coupledMinOuterStep_V);
        sweep.externalResistor.coupledMaxOuterStep_V = circuit.value(
            "coupled_max_outer_step_V",
            sweep.externalResistor.coupledMaxOuterStep_V);
        sweep.externalResistor.coupledOuterGrowthFactor = circuit.value(
            "coupled_outer_growth_factor",
            sweep.externalResistor.coupledOuterGrowthFactor);
        sweep.externalResistor.coupledOuterShrinkFactor = circuit.value(
            "coupled_outer_shrink_factor",
            sweep.externalResistor.coupledOuterShrinkFactor);
        sweep.externalResistor.coupledMaxStepRetries = circuit.value(
            "coupled_max_step_retries",
            sweep.externalResistor.coupledMaxStepRetries);
        if (circuit.contains("coupled_continuation")) {
            const auto& continuation = detail::stepObject(circuit, "coupled_continuation");
            for (const auto& item : continuation.items())
                if (item.key() != "enabled" && item.key() != "inner_step_control" &&
                    item.key() != "retry_from_accepted")
                    throw std::invalid_argument("unknown coupled_continuation setting: " + item.key());
            sweep.externalResistor.coupledContinuationEnabled = continuation.value("enabled", false);
            sweep.externalResistor.coupledRetryAcceptedSeed = continuation.value("retry_from_accepted", true);
            if (sweep.externalResistor.coupledContinuationEnabled) {
                if (sweep.externalResistor.solver != "coupled_newton")
                    throw std::invalid_argument("coupled_continuation requires coupled_newton");
                auto limit = detail::resolveInnerStepLimit(cfg, continuation);
                const std::string prefix = "manifest.";
                if (limit.source.rfind(prefix, 0) == 0)
                    limit.source.replace(0, prefix.size(), "sweep.external_circuit.coupled_continuation.");
                sweep.externalResistor.coupledPredictedInnerStep_V = limit.volts;
                sweep.externalResistor.coupledInnerStepSource = std::move(limit.source);
                sweep.externalResistor.coupledInnerStepReason = std::move(limit.reason);
            }
        }
        sweep.externalResistor.coupledApplyDeviceUpdateLimit = circuit.value(
            "coupled_apply_device_update_limit",
            sweep.externalResistor.coupledApplyDeviceUpdateLimit);
        sweep.externalResistor.coupledPositiveDensityUpdates = circuit.value(
            "coupled_positive_density_updates",
            sweep.externalResistor.coupledPositiveDensityUpdates);
        sweep.externalResistor.coupledLineSearchMode = circuit.value(
            "coupled_line_search_mode",
            sweep.externalResistor.coupledLineSearchMode);
        sweep.externalResistor.coupledLinearSolver = circuit.value(
            "coupled_linear_solver",
            sweep.externalResistor.coupledLinearSolver);
        sweep.externalResistor.coupledExtendedPrecisionFallback = circuit.value(
            "coupled_extended_precision_fallback", false);
        if(sweep.externalResistor.coupledExtendedPrecisionFallback &&
           sweep.externalResistor.coupledLinearSolver!="direct_bordered")
            throw std::invalid_argument("coupled_extended_precision_fallback requires direct_bordered");
        sweep.externalResistor.coupledQfRecenter = circuit.value("coupled_qf_recenter", false);
        if (sweep.externalResistor.coupledQfRecenter &&
            (!sweep.externalResistor.enabled || sweep.externalResistor.solver != "coupled_newton"))
            throw std::invalid_argument("coupled_qf_recenter requires an enabled coupled_newton circuit");
        sweep.externalResistor.coupledPreserveContactPotential = circuit.value(
            "coupled_preserve_contact_potential", false);
        if (sweep.externalResistor.coupledPreserveContactPotential &&
            (sweep.externalResistor.solver != "coupled_newton" ||
             sweep.externalResistor.coupledLinearSolver != "direct_bordered"))
            throw std::invalid_argument(
                "coupled_preserve_contact_potential requires coupled_newton and direct_bordered");
        sweep.externalResistor.coupledFilterGamma = circuit.value(
            "coupled_filter_gamma",
            sweep.externalResistor.coupledFilterGamma);
        sweep.externalResistor.coupledFilterEnvelopeFactor = circuit.value(
            "coupled_filter_envelope_factor",
            sweep.externalResistor.coupledFilterEnvelopeFactor);
        sweep.externalResistor.coupledStatePredictor = circuit.value(
            "coupled_state_predictor", std::string("none"));
        if (sweep.externalResistor.coupledStatePredictor != "none" &&
            sweep.externalResistor.coupledStatePredictor != "constant" &&
            sweep.externalResistor.coupledStatePredictor != "tangent")
            throw std::invalid_argument("coupled_state_predictor must be none, constant, or tangent");
        sweep.externalResistor.coupledLinearizationAudit = circuit.value(
            "coupled_linearization_audit",
            sweep.externalResistor.coupledLinearizationAudit);
        sweep.externalResistor.coupledDiagnosticMinUpdates = circuit.value(
            "coupled_diagnostic_min_updates", 0);
        if (sweep.externalResistor.coupledDiagnosticMinUpdates < 0 ||
            sweep.externalResistor.coupledDiagnosticMinUpdates > 3)
            throw std::invalid_argument("coupled_diagnostic_min_updates must be in [0,3]");
        if (circuit.contains("coupled_inexact_device_forcing")) {
            const auto& forcing =
                circuit.at("coupled_inexact_device_forcing");
            if (!forcing.is_object()) {
                throw std::invalid_argument(
                    "DCSweep: external_circuit.coupled_inexact_device_forcing "
                    "must be an object.");
            }
            sweep.externalResistor.coupledInexactDeviceForcingEnabled =
                forcing.value("enabled", true);
            sweep.externalResistor.coupledInexactDeviceToleranceMax =
                forcing.value(
                    "max_equation_tolerance",
                    sweep.externalResistor.coupledEquationTolerance);
            sweep.externalResistor.coupledInexactLoadActivationRatio =
                forcing.value("load_activation_ratio", 10.0);
            sweep.externalResistor.coupledInexactZeroConvergedResidual =
                forcing.value("zero_converged_residual", false);
        }
    }
    if (j.contains("fixed_contact_current")) {
        const auto& fixed = j.at("fixed_contact_current");
        sweep.fixedCurrentContact = fixed.at("contact").get<std::string>();
        sweep.fixedCurrent_A_per_um = fixed.at("value_A_per_um").get<Real>();
        if (sweep.fixedCurrentContact.empty() || !std::isfinite(sweep.fixedCurrent_A_per_um)) {
            throw std::invalid_argument("DCSweep: fixed_contact_current requires a named contact and a finite current.");
        }
    }
    if (j.contains("voltage_to_current")) {
        const auto& control = j.at("voltage_to_current");
        if (!control.is_object())
            throw std::invalid_argument("DCSweep: sweep.voltage_to_current must be an object.");
        sweep.voltageToCurrent.enabled = control.value("enabled", true);
        sweep.voltageToCurrent.switchVoltage_V =
            control.at("switch_voltage_V").get<Real>();
        sweep.voltageToCurrent.currentDirection =
            control.value("current_direction", 1.0);
        sweep.voltageToCurrent.currentPoints_A_per_um =
            control.at("current_points_A_per_um").get<std::vector<Real>>();
        sweep.voltageToCurrent.currentTolerance_A_per_um =
            control.value("current_tolerance_A_per_um", 1.0e-10);
        sweep.voltageToCurrent.voltageTolerance_V =
            control.value("voltage_tolerance_V", 1.0e-8);
        sweep.voltageToCurrent.maxInnerVoltageStep_V =
            control.value("max_inner_voltage_step_V", 0.05);
        sweep.voltageToCurrent.maxBracketSteps =
            control.value("max_bracket_steps", 200);
            sweep.voltageToCurrent.maxIterations =
                control.value("max_iterations", 40);
    }
    if (j.contains("boundary_control")) {
        const auto& persistence = j.at("boundary_control");
        if (!persistence.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.boundary_control must be an object.");
        sweep.boundaryControl.evaluationCsv =
            persistence.value("evaluation_csv", std::string{});
        sweep.boundaryControl.checkpointDirectory =
            persistence.value("checkpoint_directory", std::string{});
        sweep.boundaryControl.resume = persistence.value("resume", false);
        sweep.boundaryControl.predictorMaxStepFactor =
            persistence.value("predictor_max_step_factor", 4.0);
        sweep.boundaryControl.preferredMaxEvaluations =
            persistence.value("preferred_max_evaluations", 3);
        sweep.boundaryControl.adaptiveDeviceContinuation = persistence.value(
            "adaptive_device_continuation", false);
        sweep.boundaryControl.adaptiveOuterContinuation = persistence.value(
            "adaptive_outer_continuation", false);
    }
    if (sweep.externalResistor.enabled && sweep.voltageToCurrent.enabled)
        throw std::invalid_argument(
            "DCSweep: external_circuit and voltage_to_current are mutually exclusive.");
    if (sweep.boundaryControl.adaptiveOuterContinuation &&
        (!sweep.externalResistor.enabled ||
         sweep.externalResistor.solver != "nested_scalar"))
        throw std::invalid_argument(
            "DCSweep: adaptive_outer_continuation requires nested_scalar external_circuit.");
    const auto validateDirection = [](Real value, const char* field) {
        if (!std::isfinite(value) || (value != 1.0 && value != -1.0))
            throw std::invalid_argument(std::string("DCSweep: ") + field + " must be +1 or -1.");
    };
    if (sweep.externalResistor.enabled) {
        const auto& loadMode = sweep.externalResistor.loadLineConvergenceMode;
        if ((loadMode != "enforce" && loadMode != "report" && loadMode != "off") ||
            (loadMode != "enforce" && sweep.externalResistor.solver != "coupled_newton"))
            throw std::invalid_argument(
                "DCSweep: load_line_convergence_mode must be enforce, report or off. off requires coupled_newton. report requires coupled_newton.");
        validateDirection(sweep.externalResistor.currentDirection,
                          "sweep.external_circuit.current_direction");
        if (!std::isfinite(sweep.externalResistor.resistance_ohm_um) ||
            sweep.externalResistor.resistance_ohm_um <= 0.0) {
            throw std::invalid_argument(
                "DCSweep: sweep.external_circuit.resistance_ohm_um must be finite and positive.");
        }
        if (sweep.externalResistor.coupledPositiveDensityUpdates &&
            sweep.externalResistor.solver != "coupled_newton") {
            throw std::invalid_argument(
                "coupled_positive_density_updates requires external_circuit.solver='coupled_newton'.");
        }
        if (sweep.externalResistor.solver == "coupled_newton") {
            if (!(sweep.externalResistor.coupledEquationTolerance > 0.0) ||
                !std::isfinite(sweep.externalResistor.coupledEquationTolerance) ||
                !(sweep.externalResistor.currentDirectionalStep > 0.0) ||
                !std::isfinite(sweep.externalResistor.currentDirectionalStep) ||
                !(sweep.externalResistor.coupledDampingFactor > 0.0) ||
                sweep.externalResistor.coupledDampingFactor > 1.0 ||
                !std::isfinite(sweep.externalResistor.coupledDampingFactor) ||
                sweep.externalResistor.coupledMaxLineSearchSteps < 0 ||
                sweep.externalResistor.coupledInitialOuterStep_V < 0.0 ||
                !std::isfinite(sweep.externalResistor.coupledInitialOuterStep_V) ||
                !(sweep.externalResistor.coupledMinOuterStep_V > 0.0) ||
                !std::isfinite(sweep.externalResistor.coupledMinOuterStep_V) ||
                sweep.externalResistor.coupledMaxOuterStep_V < 0.0 ||
                !std::isfinite(sweep.externalResistor.coupledMaxOuterStep_V) ||
                sweep.externalResistor.coupledOuterGrowthFactor < 1.0 ||
                !std::isfinite(sweep.externalResistor.coupledOuterGrowthFactor) ||
                !(sweep.externalResistor.coupledOuterShrinkFactor > 0.0) ||
                sweep.externalResistor.coupledOuterShrinkFactor >= 1.0 ||
                !std::isfinite(sweep.externalResistor.coupledOuterShrinkFactor) ||
                sweep.externalResistor.coupledMaxStepRetries < 0 ||
                (sweep.externalResistor.coupledLineSearchMode != "merit" &&
                 sweep.externalResistor.coupledLineSearchMode != "report_only" &&
                 sweep.externalResistor.coupledLineSearchMode != "full_step" &&
                 sweep.externalResistor.coupledLineSearchMode !=
                     "residual_filter") ||
                (sweep.externalResistor.coupledLinearSolver != "schur" &&
                 sweep.externalResistor.coupledLinearSolver !=
                     "direct_bordered" &&
                 sweep.externalResistor.coupledLinearSolver !=
                     "direct_bordered_qr" &&
                 sweep.externalResistor.coupledLinearSolver != "auto") ||
                !(sweep.externalResistor.coupledFilterGamma > 0.0) ||
                sweep.externalResistor.coupledFilterGamma >= 1.0 ||
                !std::isfinite(sweep.externalResistor.coupledFilterGamma) ||
                sweep.externalResistor.coupledFilterEnvelopeFactor < 1.0 ||
                !std::isfinite(
                    sweep.externalResistor.coupledFilterEnvelopeFactor) ||
                (sweep.externalResistor.coupledInexactDeviceForcingEnabled &&
                 (!(sweep.externalResistor.coupledInexactDeviceToleranceMax >=
                        sweep.externalResistor.coupledEquationTolerance) ||
                  !std::isfinite(
                      sweep.externalResistor.coupledInexactDeviceToleranceMax) ||
                  !(sweep.externalResistor.coupledInexactLoadActivationRatio >
                        0.0) ||
                  !std::isfinite(
                      sweep.externalResistor.coupledInexactLoadActivationRatio)))) {
                throw std::invalid_argument(
                    "DCSweep: coupled external-circuit Newton controls are invalid.");
            }
        }
    }
    if (sweep.voltageToCurrent.enabled) {
        validateDirection(sweep.voltageToCurrent.currentDirection,
                          "sweep.voltage_to_current.current_direction");
        if (sweep.voltageToCurrent.currentPoints_A_per_um.empty())
            throw std::invalid_argument(
                "DCSweep: sweep.voltage_to_current.current_points_A_per_um must not be empty.");
        for (Real current : sweep.voltageToCurrent.currentPoints_A_per_um) {
            if (!std::isfinite(current) || current < 0.0)
                throw std::invalid_argument(
                    "DCSweep: voltage-to-current targets must be finite and non-negative.");
        }
    }
    if (!std::isfinite(sweep.boundaryControl.predictorMaxStepFactor) ||
        sweep.boundaryControl.predictorMaxStepFactor < 1.0) {
        throw std::invalid_argument(
            "DCSweep: sweep.boundary_control.predictor_max_step_factor "
            "must be finite and at least one.");
    }
    if (sweep.boundaryControl.preferredMaxEvaluations <= 0) {
        throw std::invalid_argument(
            "DCSweep: sweep.boundary_control.preferred_max_evaluations must be positive.");
    }
    sweep.writeStateEveryPointPrefix =
        j.value("write_state_every_point_prefix", std::string{});
    sweep.writeStateEveryAcceptedStepPrefix =
        j.value("write_state_every_accepted_step_prefix", std::string{});
    parseSweepContinuationConfig(j, sweep);

    const auto chargeCfg = j.value("terminal_charge", nlohmann::json::object());
    sweep.chargeContact = chargeCfg.value("contact", j.value("charge_contact", sweep.contact));
    sweep.chargeRegions = chargeCfg.value("regions", j.value("charge_regions", std::vector<std::string>{}));
    sweep.chargeContactRadius = scaling.lengthToInternal(
        chargeCfg.value("contact_radius", j.value("charge_contact_radius", 0.0)));
    sweep.chargePerMeter = chargeCfg.value("per_meter", j.value("charge_per_meter", true));
    sweep.chargeDepth_m = scaling.lengthToInternal(
        chargeCfg.value("depth_m", j.value("charge_depth_m", 1.0)));

    sweep.storedChargeEnabled = j.contains("stored_charge");
    const auto storedCfg = j.value("stored_charge", nlohmann::json::object());
    sweep.storedCharge.regions = storedCfg.value("regions", std::vector<std::string>{});
    sweep.storedCharge.perMeter = storedCfg.value("per_meter", true);
    sweep.storedCharge.depth_m = scaling.lengthToInternal(storedCfg.value("depth_m", 1.0));

    const auto diagnosticsCfg = j.value("diagnostics", nlohmann::json::object());
    if (diagnosticsCfg.contains("terminal_balance")) {
        const auto& terminalBalanceCfg = diagnosticsCfg.at("terminal_balance");
        if (!terminalBalanceCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.terminal_balance must be an object.");
        sweep.diagnostics.terminalBalance.enabled =
            terminalBalanceCfg.value("enabled", sweep.diagnostics.terminalBalance.enabled);
        sweep.diagnostics.terminalBalance.contacts =
            terminalBalanceCfg.value("contacts", std::vector<std::string>{});
        sweep.diagnostics.terminalBalance.csvFile =
            terminalBalanceCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("srh_balance")) {
        const auto& srhBalanceCfg = diagnosticsCfg.at("srh_balance");
        if (!srhBalanceCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.srh_balance must be an object.");
        auto& parsed = sweep.diagnostics.srhBalance;
        parsed.enabled = srhBalanceCfg.value("enabled", parsed.enabled);
        parsed.material = srhBalanceCfg.value("material", parsed.material);
        parsed.drainContact =
            srhBalanceCfg.value("drain_contact", parsed.drainContact);
        parsed.substrateContact =
            srhBalanceCfg.value("substrate_contact", parsed.substrateContact);
        parsed.kclContacts =
            srhBalanceCfg.value("kcl_contacts", std::vector<std::string>{});
        parsed.csvFile = srhBalanceCfg.value("csv_file", std::string{});
        parsed.resolutionMarginRatio = srhBalanceCfg.value(
            "resolution_margin_ratio", parsed.resolutionMarginRatio);
        if (parsed.material.empty() ||
            !std::isfinite(parsed.resolutionMarginRatio) ||
            parsed.resolutionMarginRatio <= 0.0) {
            throw std::invalid_argument(
                "DCSweep: srh_balance material must be non-empty and "
                "resolution_margin_ratio must be finite and positive.");
        }
    }
    if (diagnosticsCfg.contains("contact_edge")) {
        const auto& contactEdgeCfg = diagnosticsCfg.at("contact_edge");
        if (!contactEdgeCfg.is_object())
            throw std::invalid_argument("DCSweep: sweep.diagnostics.contact_edge must be an object.");
        sweep.diagnostics.contactEdge.enabled =
            contactEdgeCfg.value("enabled", sweep.diagnostics.contactEdge.enabled);
        sweep.diagnostics.contactEdge.contacts =
            contactEdgeCfg.value("contacts", std::vector<std::string>{});
        sweep.diagnostics.contactEdge.csvFile =
            contactEdgeCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("transport")) {
        const auto& transportCfg = diagnosticsCfg.at("transport");
        if (!transportCfg.is_object())
            throw std::invalid_argument("DCSweep: sweep.diagnostics.transport must be an object.");
        sweep.diagnostics.transport.enabled =
            transportCfg.value("enabled", sweep.diagnostics.transport.enabled);
    }
    if (diagnosticsCfg.contains("continuity_balance")) {
        const auto& continuityCfg = diagnosticsCfg.at("continuity_balance");
        if (!continuityCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.continuity_balance must be an object.");
        sweep.diagnostics.continuityBalance.enabled =
            continuityCfg.value("enabled", sweep.diagnostics.continuityBalance.enabled);
        sweep.diagnostics.continuityBalance.contacts =
            continuityCfg.value("contacts", std::vector<std::string>{});
        sweep.diagnostics.continuityBalance.csvFile =
            continuityCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("sg_avalanche_edges")) {
        const auto& sgAvalancheCfg = diagnosticsCfg.at("sg_avalanche_edges");
        if (!sgAvalancheCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.sg_avalanche_edges must be an object.");
        sweep.diagnostics.sgAvalancheEdges.enabled =
            sgAvalancheCfg.value("enabled", sweep.diagnostics.sgAvalancheEdges.enabled);
        sweep.diagnostics.sgAvalancheEdges.csvFile =
            sgAvalancheCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("path_ionization_integrals")) {
        const auto& pathCfg = diagnosticsCfg.at("path_ionization_integrals");
        if (!pathCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.path_ionization_integrals must be an object.");
        auto& parsed = sweep.diagnostics.pathIonizationIntegrals;
        parsed.enabled = pathCfg.value("enabled", parsed.enabled);
        parsed.csvFile = pathCfg.value("csv_file", std::string{});
        parsed.segmentsCsvFile =
            pathCfg.value("segments_csv_file", std::string{});
        parsed.maxPaths = pathCfg.value("max_paths", parsed.maxPaths);
        parsed.breakRank = pathCfg.value("break_rank", parsed.breakRank);
        parsed.breakValue = pathCfg.value("break_value", parsed.breakValue);
        parsed.drivingForce = pathCfg.value("driving_force", parsed.drivingForce);
        const auto pathField = [&](const char* key, Real defaultValue) {
            if (!pathCfg.contains(key))
                return defaultValue;
            const Real value = pathCfg.at(key).get<Real>();
            return scaling.isDeckFormatVersion2() ? Real{100.0} * value : value;
        };
        parsed.stopField_V_per_m = pathField("stop_field_V_per_m", parsed.stopField_V_per_m);
        parsed.electronStopField_V_per_m = pathField(
            "electron_stop_field_V_per_m", parsed.electronStopField_V_per_m);
        parsed.holeStopField_V_per_m = pathField(
            "hole_stop_field_V_per_m", parsed.holeStopField_V_per_m);
        parsed.meanDefinition = pathCfg.value(
            "mean_definition", parsed.meanDefinition);
        parsed.breakOrdering = pathCfg.value(
            "break_ordering", parsed.breakOrdering);
        parsed.tracingMode =
            pathCfg.value("tracing_mode", parsed.tracingMode);
        parsed.pathRetention =
            pathCfg.value("path_retention", parsed.pathRetention);
        parsed.seedMode = pathCfg.value("seed_mode", parsed.seedMode);
        parsed.tracingVector =
            pathCfg.value("tracing_vector", parsed.tracingVector);
        parsed.tracingCurrentRelativeFloor = pathCfg.value(
            "tracing_current_relative_floor",
            parsed.tracingCurrentRelativeFloor);
        parsed.tracingQfRelativeFloor = pathCfg.value(
            "tracing_qf_relative_floor", parsed.tracingQfRelativeFloor);
        parsed.tracingDirection =
            pathCfg.value("tracing_direction", parsed.tracingDirection);
        parsed.seedField_V_per_m = pathField("seed_field_V_per_m", parsed.seedField_V_per_m);
        if (pathCfg.contains("seed_peak_window_V_per_m")) {
            const Real window = pathField("seed_peak_window_V_per_m", 0.0);
            if (!std::isfinite(window) || window < 0.0 || parsed.tracingMode != "continuous_cell")
                throw std::invalid_argument(
                    "DCSweep: seed peak window must be finite and non-negative and requires continuous_cell.");
            parsed.seedPeakWindow_V_per_m = window;
        }
        if (!std::isfinite(parsed.breakValue) || parsed.breakValue <= 0.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.break_value must be positive and finite.");
        }
        if (!std::isfinite(parsed.stopField_V_per_m) ||
            parsed.stopField_V_per_m < 0.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.stop_field_V_per_m "
                "must be finite and non-negative.");
        }
        if (!std::isfinite(parsed.electronStopField_V_per_m) ||
            parsed.electronStopField_V_per_m < 0.0 ||
            !std::isfinite(parsed.holeStopField_V_per_m) ||
            parsed.holeStopField_V_per_m < 0.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals carrier stop fields "
                "must be finite and non-negative.");
        }
        if (parsed.meanDefinition != "carrier_integral_arithmetic" &&
            parsed.meanDefinition != "carrier_alpha_length_arithmetic") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.mean_definition must be "
                "'carrier_integral_arithmetic' or "
                "'carrier_alpha_length_arithmetic'.");
        }
        if (parsed.breakOrdering != "path_mean" &&
            parsed.breakOrdering != "carrier_integrals") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.break_ordering must be "
                "'path_mean' or 'carrier_integrals'.");
        }
        if (parsed.tracingMode != "edge_graph" &&
            parsed.tracingMode != "continuous_cell") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.tracing_mode must be "
                "'edge_graph' or 'continuous_cell'.");
        }
        if (parsed.pathRetention != "all_seed_trajectories" &&
            parsed.pathRetention != "numbered_peak_groups" &&
            parsed.pathRetention != "distinct_local_maxima" &&
            parsed.pathRetention != "corridor_deduplicated") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.path_retention must be "
                "'all_seed_trajectories', 'numbered_peak_groups', "
                "'distinct_local_maxima', or 'corridor_deduplicated'.");
        }
        if (parsed.seedMode != "cell_local_maxima" &&
            parsed.seedMode != "nodal_local_maxima") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.seed_mode must be "
                "'cell_local_maxima' or 'nodal_local_maxima'.");
        }
        if (parsed.tracingVector != "electric_field" &&
            parsed.tracingVector != "electron_current" &&
            parsed.tracingVector != "hole_current" &&
            parsed.tracingVector != "electron_qf_gradient" &&
            parsed.tracingVector != "hole_qf_gradient" &&
            parsed.tracingVector != "cell_electric_field" &&
            parsed.tracingVector != "electric_field_rk4" &&
            parsed.tracingVector != "sentaurus_eparallel_adaptive") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.tracing_vector must be "
                "'electric_field', 'electron_current', 'hole_current', "
                "'electron_qf_gradient', 'hole_qf_gradient', "
                "'cell_electric_field', 'electric_field_rk4', or "
                "'sentaurus_eparallel_adaptive'.");
        }
        if (!std::isfinite(parsed.tracingCurrentRelativeFloor) ||
            parsed.tracingCurrentRelativeFloor < 0.0 ||
            parsed.tracingCurrentRelativeFloor > 1.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals."
                "tracing_current_relative_floor must be finite and in [0,1].");
        }
        if (!std::isfinite(parsed.tracingQfRelativeFloor) ||
            parsed.tracingQfRelativeFloor < 0.0 ||
            parsed.tracingQfRelativeFloor > 1.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals."
                "tracing_qf_relative_floor must be finite and in [0,1].");
        }
        if (parsed.tracingDirection != "bidirectional" &&
            parsed.tracingDirection != "along_vector" &&
            parsed.tracingDirection != "opposite_vector") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.tracing_direction must be "
                "'bidirectional', 'along_vector', or 'opposite_vector'.");
        }
        if (!std::isfinite(parsed.seedField_V_per_m) ||
            parsed.seedField_V_per_m < 0.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.seed_field_V_per_m "
                "must be finite and non-negative.");
        }
        if (parsed.drivingForce != "solver" &&
            parsed.drivingForce != "electric_field" &&
            parsed.drivingForce != "quasi_fermi_gradient" &&
            parsed.drivingForce != "grad_potential_parallel_j" &&
            parsed.drivingForce != "effective_field_parallel_j" &&
            parsed.drivingForce != "eparallel") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.driving_force must be "
                "'solver', 'electric_field', 'quasi_fermi_gradient', "
                "'grad_potential_parallel_j', 'effective_field_parallel_j', "
                "or 'eparallel'.");
        }
    }
    if (diagnosticsCfg.contains("triangle_gss_sources")) {
        const auto& triangleCfg = diagnosticsCfg.at("triangle_gss_sources");
        if (!triangleCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.triangle_gss_sources must be an object.");
        sweep.diagnostics.triangleGssSources.enabled =
            triangleCfg.value("enabled", sweep.diagnostics.triangleGssSources.enabled);
        sweep.diagnostics.triangleGssSources.csvFile =
            triangleCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("bv_process_probe")) {
        const auto& probeCfg = diagnosticsCfg.at("bv_process_probe");
        if (!probeCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.bv_process_probe must be an object.");
        sweep.diagnostics.bvProcessProbe.enabled =
            probeCfg.value("enabled", sweep.diagnostics.bvProcessProbe.enabled);
        sweep.diagnostics.bvProcessProbe.csvFile =
            probeCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("avalanche_internal_source_current_audit")) {
        const auto& auditCfg = diagnosticsCfg.at("avalanche_internal_source_current_audit");
        if (!auditCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.avalanche_internal_source_current_audit must be an object.");
        sweep.diagnostics.avalancheInternalSourceCurrentAudit.enabled =
            auditCfg.value("enabled", sweep.diagnostics.avalancheInternalSourceCurrentAudit.enabled);
        sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile =
            auditCfg.value("csv_file", std::string{});
        sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile =
            auditCfg.value("summary_file", std::string{});
    }
    if (diagnosticsCfg.contains("release_bv_config_audit")) {
        const auto& auditCfg = diagnosticsCfg.at("release_bv_config_audit");
        if (!auditCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.release_bv_config_audit must be an object.");
        sweep.diagnostics.releaseBVConfigAudit.enabled =
            auditCfg.value("enabled", sweep.diagnostics.releaseBVConfigAudit.enabled);
        sweep.diagnostics.releaseBVConfigAudit.csvFile =
            auditCfg.value("csv_file", std::string{});
        sweep.diagnostics.releaseBVConfigAudit.summaryFile =
            auditCfg.value("summary_file", std::string{});
        sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceAScale =
            auditCfg.value(
                "diagnostic_reference_A_scale",
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceAScale);
        sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceBScale =
            auditCfg.value(
                "diagnostic_reference_B_scale",
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceBScale);
        sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceSourceMappingMode =
            auditCfg.value(
                "diagnostic_reference_source_mapping_mode",
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceSourceMappingMode);
        sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceQGFull_A_per_um =
            auditCfg.value(
                "diagnostic_reference_qG_full_A_per_um",
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceQGFull_A_per_um);
        sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceQGJunction_A_per_um =
            auditCfg.value(
                "diagnostic_reference_qG_junction_A_per_um",
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceQGJunction_A_per_um);
    }
    if (diagnosticsCfg.contains("terminal_current_method_compare")) {
        const auto& compareCfg = diagnosticsCfg.at("terminal_current_method_compare");
        if (!compareCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.terminal_current_method_compare must be an object.");
        sweep.diagnostics.terminalCurrentMethodCompare.enabled =
            compareCfg.value("enabled", sweep.diagnostics.terminalCurrentMethodCompare.enabled);
        sweep.diagnostics.terminalCurrentMethodCompare.contacts =
            compareCfg.value("contacts", std::vector<std::string>{});
        sweep.diagnostics.terminalCurrentMethodCompare.csvFile =
            compareCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("poisson_dirichlet_reaction")) {
        const auto& reactionCfg = diagnosticsCfg.at("poisson_dirichlet_reaction");
        if (!reactionCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.poisson_dirichlet_reaction must be an object.");
        sweep.diagnostics.poissonDirichletReaction.enabled =
            reactionCfg.value("enabled", sweep.diagnostics.poissonDirichletReaction.enabled);
        sweep.diagnostics.poissonDirichletReaction.contacts =
            reactionCfg.value("contacts", std::vector<std::string>{});
        sweep.diagnostics.poissonDirichletReaction.csvFile =
            reactionCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("newton_history")) {
        const auto& newtonHistoryCfg = diagnosticsCfg.at("newton_history");
        if (!newtonHistoryCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.newton_history must be an object.");
        sweep.diagnostics.newtonHistory.enabled =
            newtonHistoryCfg.value("enabled", sweep.diagnostics.newtonHistory.enabled);
        sweep.diagnostics.newtonHistory.csvFile =
            newtonHistoryCfg.value("csv_file", std::string{});
        sweep.diagnostics.newtonHistory.attemptsCsvFile =
            newtonHistoryCfg.value("attempts_csv_file", std::string{});
        sweep.diagnostics.newtonHistory.iterationsCsvFile =
            newtonHistoryCfg.value("iterations_csv_file", std::string{});
        sweep.diagnostics.newtonHistory.rejectedStateDirectory =
            newtonHistoryCfg.value(
                "rejected_state_directory", std::string{});
    }
    if (diagnosticsCfg.contains("qf_bounds")) {
        const auto& qfBoundsCfg = diagnosticsCfg.at("qf_bounds");
        if (!qfBoundsCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.qf_bounds must be an object.");
        sweep.diagnostics.qfBounds.enabled =
            qfBoundsCfg.value("enabled", sweep.diagnostics.qfBounds.enabled);
        sweep.diagnostics.qfBounds.mode = qfBoundsViolationModeFromString(
            qfBoundsCfg.value(
                "mode",
                toString(sweep.diagnostics.qfBounds.mode)));
        sweep.diagnostics.qfBounds.margin_V =
            qfBoundsCfg.value("margin_V", sweep.diagnostics.qfBounds.margin_V);
        sweep.diagnostics.qfBounds.minCarrierDensity_m3 =
            qfBoundsCfg.value(
                "min_carrier_density_m3",
                sweep.diagnostics.qfBounds.minCarrierDensity_m3);
        sweep.diagnostics.qfBounds.checkBandBending =
            qfBoundsCfg.value(
                "check_band_bending",
                sweep.diagnostics.qfBounds.checkBandBending);
        sweep.diagnostics.qfBounds.builtInPotential_V =
            qfBoundsCfg.value(
                "built_in_potential_V",
                sweep.diagnostics.qfBounds.builtInPotential_V);
        sweep.diagnostics.qfBounds.csvFile =
            qfBoundsCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("contact_current_qf_floor")) {
        const auto& qfFloorCfg = diagnosticsCfg.at("contact_current_qf_floor");
        if (!qfFloorCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.contact_current_qf_floor must be an object.");
        sweep.diagnostics.contactCurrentQfFloor.enabled =
            qfFloorCfg.value("enabled", sweep.diagnostics.contactCurrentQfFloor.enabled);
        sweep.diagnostics.contactCurrentQfFloor.contacts =
            qfFloorCfg.value("contacts", std::vector<std::string>{});
    }
    const auto contactCurrentReportingCfg =
        j.value("contact_current_reporting", nlohmann::json::object());
    if (!contactCurrentReportingCfg.is_object())
        throw std::invalid_argument(
            "DCSweep: sweep.contact_current_reporting must be an object.");
    if (contactCurrentReportingCfg.contains("endpoint_qf_floor")) {
        const auto& qfFloorCfg = contactCurrentReportingCfg.at("endpoint_qf_floor");
        if (!qfFloorCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.contact_current_reporting.endpoint_qf_floor "
                "must be an object.");
        sweep.diagnostics.contactCurrentQfFloor.enabled =
            qfFloorCfg.value("enabled", sweep.diagnostics.contactCurrentQfFloor.enabled);
        sweep.diagnostics.contactCurrentQfFloor.contacts =
            qfFloorCfg.value("contacts", sweep.diagnostics.contactCurrentQfFloor.contacts);
    }

    if (j.contains("terminal_charges")) {
        const auto& charges = j.at("terminal_charges");
        if (!charges.is_array())
            throw std::invalid_argument("DCSweep: sweep.terminal_charges must be an array.");
        if (charges.empty())
            throw std::invalid_argument("DCSweep: sweep.terminal_charges must not be empty.");
        std::unordered_set<std::string> names;
        for (std::size_t i = 0; i < charges.size(); ++i) {
            TerminalChargeConfig config =
                terminalChargeConfigFromJson(charges.at(i), sweep, i, scaling);
            const std::string name = terminalChargeName(config, i);
            if (!names.insert(name).second)
                throw std::invalid_argument("DCSweep: duplicate terminal_charges name '" + name + "'.");
            config.name = name;
            sweep.terminalCharges.push_back(std::move(config));
        }
    } else {
        sweep.terminalCharges.push_back(
            terminalChargeConfigFromJson(chargeCfg, sweep, 0, scaling));
    }

    const auto bvCfg = j.value("breakdown", nlohmann::json::object());
    sweep.breakdown.maxElectricField_V_per_m = scaling.unitSystem().vPerMToInternalElectricField(
        bvCfg.value("max_electric_field_V_per_m",
                    j.value("breakdown_max_electric_field_V_per_m", 0.0)));
    sweep.breakdown.currentJumpRatio = bvCfg.value("current_jump_ratio", j.value("breakdown_current_jump_ratio", 0.0));
    sweep.breakdown.nonConvergenceBreakdown = bvCfg.value("non_convergence", j.value("breakdown_on_non_convergence", true));
    {
        auto optionalCriterion = [&](const char* key, Real fallback) {
            if (!bvCfg.contains(key))
                return fallback;
            const auto& entry = bvCfg.at(key);
            if (!entry.is_number() || !std::isfinite(entry.get<Real>()))
                throw std::invalid_argument(std::string("DCSweep: sweep.breakdown.") + key + " must be a finite number.");
            return entry.get<Real>();
        };
        sweep.breakdown.currentAbs_A_per_um = optionalCriterion("current_abs_A_per_um", 0.0);
        if (sweep.breakdown.currentAbs_A_per_um < 0.0)
            throw std::invalid_argument("DCSweep: sweep.breakdown.current_abs_A_per_um must be non-negative.");
        sweep.breakdown.currentMin_A_per_um =
            optionalCriterion("current_min_A_per_um", std::numeric_limits<Real>::quiet_NaN());
        sweep.breakdown.currentMax_A_per_um =
            optionalCriterion("current_max_A_per_um", std::numeric_limits<Real>::quiet_NaN());
        auto& stop = sweep.breakdown;
        stop.voltageContact = bvCfg.value("voltage_contact", std::string{});
        stop.voltageAbs_V = optionalCriterion("voltage_abs_V", 0);
        stop.voltageMin_V = optionalCriterion("voltage_min_V", stop.voltageMin_V);
        stop.voltageMax_V = optionalCriterion("voltage_max_V", stop.voltageMax_V);
        const bool voltageLimits = stop.voltageAbs_V > 0 || std::isfinite(stop.voltageMin_V) ||
                                   std::isfinite(stop.voltageMax_V);
        if (voltageLimits != !stop.voltageContact.empty() ||
            (bvCfg.contains("voltage_abs_V") && stop.voltageAbs_V <= 0) || stop.voltageMin_V >= stop.voltageMax_V)
            throw std::invalid_argument("DCSweep: invalid voltage break criterion or missing contact.");
        sweep.breakdown.currentContact = bvCfg.value("current_contact", sweep.currentContact);
        if (sweep.breakdown.hasCurrentCriteria() && sweep.breakdown.currentContact.empty())
            throw std::invalid_argument("DCSweep: sweep.breakdown current criteria require a current contact.");
    }

    auto resolve = [&](std::string path) {
        std::filesystem::path fp(path);
        if (fp.is_relative())
            fp = cfgDir / fp;
        return fp.string();
    };
    sweep.csvFile = resolve(sweep.csvFile);
    if (!sweep.externalResistor.coupledUpdateConvergence.diagnosticCsv.empty())
        sweep.externalResistor.coupledUpdateConvergence.diagnosticCsv =
            resolve(sweep.externalResistor.coupledUpdateConvergence.diagnosticCsv);
    sweep.vtkPrefix = resolve(sweep.vtkPrefix);
    if (!sweep.initialStateFile.empty())
        sweep.initialStateFile = resolve(sweep.initialStateFile);
    if (!sweep.writeSecantFile.empty())
        sweep.writeSecantFile = resolve(sweep.writeSecantFile);
    if (!sweep.resumeSecantFile.empty())
        sweep.resumeSecantFile = resolve(sweep.resumeSecantFile);
    if (!sweep.continuation.arclength.initialSecantStateFile.empty()) {
        sweep.continuation.arclength.initialSecantStateFile =
            resolve(sweep.continuation.arclength.initialSecantStateFile);
    }
    if (!sweep.writeStateFile.empty())
        sweep.writeStateFile = resolve(sweep.writeStateFile);
    if (!sweep.initialization.diagnosticCsv.empty())
        sweep.initialization.diagnosticCsv = resolve(sweep.initialization.diagnosticCsv);
    if (!sweep.initialization.writeStateFile.empty())
        sweep.initialization.writeStateFile = resolve(sweep.initialization.writeStateFile);
    if (!sweep.writeStateEveryPointPrefix.empty())
        sweep.writeStateEveryPointPrefix = resolve(sweep.writeStateEveryPointPrefix);
    if (!sweep.writeStateEveryAcceptedStepPrefix.empty())
        sweep.writeStateEveryAcceptedStepPrefix =
            resolve(sweep.writeStateEveryAcceptedStepPrefix);
    const bool boundaryControlEnabled =
        sweep.externalResistor.enabled || sweep.voltageToCurrent.enabled;
    if (boundaryControlEnabled) {
        const std::filesystem::path outputPath(sweep.csvFile);
        if (sweep.boundaryControl.evaluationCsv.empty()) {
            sweep.boundaryControl.evaluationCsv =
                (outputPath.parent_path() / "boundary_control_evaluations.csv").string();
        } else {
            sweep.boundaryControl.evaluationCsv =
                resolve(sweep.boundaryControl.evaluationCsv);
        }
        if (sweep.boundaryControl.checkpointDirectory.empty()) {
            sweep.boundaryControl.checkpointDirectory =
                (outputPath.parent_path() / "boundary_control_checkpoints").string();
        } else {
            sweep.boundaryControl.checkpointDirectory =
                resolve(sweep.boundaryControl.checkpointDirectory);
        }
    }
    if (sweep.diagnostics.terminalBalance.enabled) {
        if (sweep.diagnostics.terminalBalance.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.terminalBalance.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_terminal_balance.csv")).string();
        } else {
            sweep.diagnostics.terminalBalance.csvFile = resolve(sweep.diagnostics.terminalBalance.csvFile);
        }
    }
    if (sweep.diagnostics.srhBalance.enabled) {
        if (sweep.diagnostics.srhBalance.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.srhBalance.csvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_srh_balance.csv")).string();
        } else {
            sweep.diagnostics.srhBalance.csvFile =
                resolve(sweep.diagnostics.srhBalance.csvFile);
        }
    }
    if (sweep.diagnostics.contactEdge.enabled) {
        if (sweep.diagnostics.contactEdge.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.contactEdge.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_contact_edges.csv")).string();
        } else {
            sweep.diagnostics.contactEdge.csvFile = resolve(sweep.diagnostics.contactEdge.csvFile);
        }
    }
    if (sweep.diagnostics.continuityBalance.enabled) {
        if (sweep.diagnostics.continuityBalance.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.continuityBalance.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_continuity_balance.csv")).string();
        } else {
            sweep.diagnostics.continuityBalance.csvFile =
                resolve(sweep.diagnostics.continuityBalance.csvFile);
        }
    }
    if (sweep.diagnostics.sgAvalancheEdges.enabled) {
        if (sweep.diagnostics.sgAvalancheEdges.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.sgAvalancheEdges.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_sg_avalanche_edges.csv")).string();
        } else {
            sweep.diagnostics.sgAvalancheEdges.csvFile =
                resolve(sweep.diagnostics.sgAvalancheEdges.csvFile);
        }
    }
    if (sweep.diagnostics.pathIonizationIntegrals.enabled) {
        if (sweep.diagnostics.pathIonizationIntegrals.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.pathIonizationIntegrals.csvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_path_ionization_integrals.csv")).string();
        } else {
            sweep.diagnostics.pathIonizationIntegrals.csvFile =
                resolve(sweep.diagnostics.pathIonizationIntegrals.csvFile);
        }
        if (sweep.diagnostics.pathIonizationIntegrals.segmentsCsvFile.empty()) {
            const std::filesystem::path summaryPath(
                sweep.diagnostics.pathIonizationIntegrals.csvFile);
            sweep.diagnostics.pathIonizationIntegrals.segmentsCsvFile =
                (summaryPath.parent_path() /
                 (summaryPath.stem().string() + "_segments.csv")).string();
        } else {
            sweep.diagnostics.pathIonizationIntegrals.segmentsCsvFile =
                resolve(sweep.diagnostics.pathIonizationIntegrals.segmentsCsvFile);
        }
    }
    if (sweep.diagnostics.triangleGssSources.enabled) {
        if (sweep.diagnostics.triangleGssSources.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.triangleGssSources.csvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_triangle_gss_sources.csv")).string();
        } else {
            sweep.diagnostics.triangleGssSources.csvFile =
                resolve(sweep.diagnostics.triangleGssSources.csvFile);
        }
    }
    if (sweep.diagnostics.bvProcessProbe.enabled) {
        if (sweep.diagnostics.bvProcessProbe.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.bvProcessProbe.csvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_bv_process_probe.csv")).string();
        } else {
            sweep.diagnostics.bvProcessProbe.csvFile =
                resolve(sweep.diagnostics.bvProcessProbe.csvFile);
        }
    }
    if (sweep.diagnostics.avalancheInternalSourceCurrentAudit.enabled) {
        const std::filesystem::path csvPath(sweep.csvFile);
        if (sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile.empty()) {
            sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile =
                (csvPath.parent_path() / "avalanche_internal_source_current_audit.csv").string();
        } else {
            sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile =
                resolve(sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile);
        }
        if (sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile.empty()) {
            sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile =
                (csvPath.parent_path() / "avalanche_internal_source_current_audit_summary.md").string();
        } else {
            sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile =
                resolve(sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile);
        }
    }
    if (sweep.diagnostics.releaseBVConfigAudit.enabled) {
        const std::filesystem::path csvPath(sweep.csvFile);
        if (sweep.diagnostics.releaseBVConfigAudit.csvFile.empty()) {
            sweep.diagnostics.releaseBVConfigAudit.csvFile =
                (csvPath.parent_path() / "release_bv_config_audit.csv").string();
        } else {
            sweep.diagnostics.releaseBVConfigAudit.csvFile =
                resolve(sweep.diagnostics.releaseBVConfigAudit.csvFile);
        }
        if (sweep.diagnostics.releaseBVConfigAudit.summaryFile.empty()) {
            sweep.diagnostics.releaseBVConfigAudit.summaryFile =
                (csvPath.parent_path() / "release_bv_config_audit_summary.md").string();
        } else {
            sweep.diagnostics.releaseBVConfigAudit.summaryFile =
                resolve(sweep.diagnostics.releaseBVConfigAudit.summaryFile);
        }
    }
    if (sweep.diagnostics.terminalCurrentMethodCompare.enabled) {
        if (sweep.diagnostics.terminalCurrentMethodCompare.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.terminalCurrentMethodCompare.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_terminal_current_method_compare.csv")).string();
        } else {
            sweep.diagnostics.terminalCurrentMethodCompare.csvFile =
                resolve(sweep.diagnostics.terminalCurrentMethodCompare.csvFile);
        }
    }
    if (sweep.diagnostics.poissonDirichletReaction.enabled) {
        if (sweep.diagnostics.poissonDirichletReaction.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.poissonDirichletReaction.csvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_poisson_dirichlet_reaction.csv")).string();
        } else {
            sweep.diagnostics.poissonDirichletReaction.csvFile =
                resolve(sweep.diagnostics.poissonDirichletReaction.csvFile);
        }
    }
    if (sweep.diagnostics.newtonHistory.enabled) {
        const std::filesystem::path csvPath(sweep.csvFile);
        if (sweep.diagnostics.newtonHistory.csvFile.empty()) {
            sweep.diagnostics.newtonHistory.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_newton_history.csv")).string();
        } else {
            sweep.diagnostics.newtonHistory.csvFile =
                resolve(sweep.diagnostics.newtonHistory.csvFile);
        }
        if (sweep.diagnostics.newtonHistory.attemptsCsvFile.empty()) {
            sweep.diagnostics.newtonHistory.attemptsCsvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_newton_attempts.csv")).string();
        } else {
            sweep.diagnostics.newtonHistory.attemptsCsvFile =
                resolve(sweep.diagnostics.newtonHistory.attemptsCsvFile);
        }
        if (sweep.diagnostics.newtonHistory.iterationsCsvFile.empty()) {
            sweep.diagnostics.newtonHistory.iterationsCsvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_newton_iterations.csv")).string();
        } else {
            sweep.diagnostics.newtonHistory.iterationsCsvFile =
                resolve(sweep.diagnostics.newtonHistory.iterationsCsvFile);
        }
        if (!sweep.diagnostics.newtonHistory.rejectedStateDirectory.empty()) {
            sweep.diagnostics.newtonHistory.rejectedStateDirectory =
                resolve(sweep.diagnostics.newtonHistory.rejectedStateDirectory);
        }
    }

    if (sweep.diagnostics.qfBounds.enabled) {
        if (sweep.diagnostics.qfBounds.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.qfBounds.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_qf_bounds.csv")).string();
        } else {
            sweep.diagnostics.qfBounds.csvFile =
                resolve(sweep.diagnostics.qfBounds.csvFile);
        }
    }
    if (sweep.step == 0.0)
        throw std::invalid_argument("DCSweep: sweep.step must be non-zero.");
    if ((sweep.stop - sweep.start) * sweep.step < 0.0)
        throw std::invalid_argument("DCSweep: sweep.step sign must move start toward stop.");
    if (!std::isfinite(sweep.initialStep) || sweep.initialStep <= 0.0)
        throw std::invalid_argument("DCSweep: sweep.initial_step must be finite and positive.");
    if (sweep.minStep <= 0.0)
        throw std::invalid_argument("DCSweep: sweep.min_step must be positive.");
    if (sweep.maxStep <= 0.0)
        throw std::invalid_argument("DCSweep: sweep.max_step must be positive.");
    if (sweep.minStep > sweep.maxStep)
        throw std::invalid_argument("DCSweep: sweep.min_step must not exceed sweep.max_step.");
    if (sweep.initialStep < sweep.minStep || sweep.initialStep > sweep.maxStep)
        throw std::invalid_argument(
            "DCSweep: sweep.initial_step must lie within [min_step, max_step].");
    if (!std::isfinite(sweep.growthFactor) || sweep.growthFactor < 1.0)
        throw std::invalid_argument("DCSweep: sweep.growth_factor must be finite and at least 1.");
    if (sweep.shrinkFactor <= 0.0 || sweep.shrinkFactor >= 1.0)
        throw std::invalid_argument("DCSweep: sweep.shrink_factor must be greater than 0 and less than 1.");
    if (sweep.maxRetries < 0)
        throw std::invalid_argument("DCSweep: sweep.max_retries must be non-negative.");
    if (sweep.mode == CurveSweepMode::BVReverse && sweep.start * sweep.stop < 0.0)
        throw std::invalid_argument("DCSweep: bv_reverse sweeps must stay on one reverse-bias polarity side.");
    if (!sweep.chargePerMeter && sweep.chargeDepth_m <= 0.0)
        throw std::invalid_argument("DCSweep: sweep terminal charge depth_m must be positive.");
    if (sweep.storedChargeEnabled && !sweep.storedCharge.perMeter && sweep.storedCharge.depth_m <= 0.0)
        throw std::invalid_argument("DCSweep: sweep stored_charge depth_m must be positive.");
    if (!std::isfinite(sweep.diagnostics.qfBounds.margin_V) || sweep.diagnostics.qfBounds.margin_V < 0.0)
        throw std::invalid_argument("DCSweep: sweep.diagnostics.qf_bounds.margin_V must be finite and non-negative.");
    if (!std::isfinite(sweep.diagnostics.qfBounds.minCarrierDensity_m3) ||
        sweep.diagnostics.qfBounds.minCarrierDensity_m3 < 0.0) {
        throw std::invalid_argument(
            "DCSweep: sweep.diagnostics.qf_bounds.min_carrier_density_m3 "
            "must be finite and non-negative.");
    }
    if (!std::isfinite(sweep.diagnostics.qfBounds.builtInPotential_V) || sweep.diagnostics.qfBounds.builtInPotential_V < 0.0)
        throw std::invalid_argument("DCSweep: sweep.diagnostics.qf_bounds.built_in_potential_V must be finite and non-negative.");
    return sweep;
}

DopingModel dopingFromJson(const DeviceMesh& mesh,
                           const nlohmann::json& cfg,
                           const std::filesystem::path& cfgDir,
                           UnitScalingConfig scaling)
{
    const bool decimalInput = cfg.value("node_doping_decimal_input", false);
    if (decimalInput && !cfg.contains("node_doping_file"))
        throw std::invalid_argument("DCSweep: node_doping_decimal_input requires node_doping_file.");
    if (cfg.contains("node_doping_file")) {
        const std::filesystem::path path =
            resolveConfigPath(cfgDir, cfg.at("node_doping_file").get<std::string>());
        std::ifstream input(path);
        if (!input.is_open())
            throw std::runtime_error("DCSweep: cannot open node_doping_file: " + path.string());

        std::string line;
        if (!std::getline(input, line))
            throw std::runtime_error("DCSweep: node_doping_file is empty: " + path.string());

        const std::vector<std::string> header = splitCsvLine(
            line,
            "DCSweep: node_doping_file does not support quoted fields.");
        std::unordered_map<std::string, std::size_t> columns;
        for (std::size_t i = 0; i < header.size(); ++i)
            columns[header.at(i)] = i;
        for (const std::string& required : {"node_id", "donors_cm3", "acceptors_cm3"}) {
            if (!columns.contains(required))
                throw std::runtime_error(
                    "DCSweep: node_doping_file missing required column '" + required + "'.");
        }

        DopingModel model(mesh.numNodes());
        std::vector<bool> seen(static_cast<std::size_t>(mesh.numNodes()), false);
        while (std::getline(input, line)) {
            if (trimCsvToken(line).empty())
                continue;
            const std::vector<std::string> row = splitCsvLine(
                line,
                "DCSweep: node_doping_file does not support quoted fields.");
            const auto requireColumn = [&](const std::string& name) -> const std::string& {
                const std::size_t index = columns.at(name);
                if (index >= row.size())
                    throw std::runtime_error(
                        "DCSweep: node_doping_file row missing column '" + name + "'.");
                return row.at(index);
            };

            const std::string& nodeIdText = requireColumn("node_id");
            const long long parsedNodeId = parseNodeDopingNodeId(nodeIdText);
            if (parsedNodeId < 0 ||
                static_cast<std::size_t>(parsedNodeId) >= static_cast<std::size_t>(mesh.numNodes())) {
                throw std::runtime_error(
                    "DCSweep: node_doping_file references missing node id " +
                    std::to_string(parsedNodeId));
            }
            const Index nodeId = static_cast<Index>(parsedNodeId);
            const std::size_t nodeIndex = static_cast<std::size_t>(parsedNodeId);
            if (seen.at(nodeIndex)) {
                throw std::runtime_error(
                    "DCSweep: node_doping_file has duplicate row for node id " +
                    std::to_string(parsedNodeId));
            }
            seen.at(nodeIndex) = true;
            const auto& donorText = requireColumn("donors_cm3");
            const auto& acceptorText = requireColumn("acceptors_cm3");
            if (decimalInput) {
                model.setNodeDopingFromDecimal(nodeId, donorText, acceptorText,
                                                scaling.concentrationToInternal(1.0));
            } else {
                const Real donors = parseNodeDopingConcentration(donorText, "donors_cm3", parsedNodeId, scaling);
                const Real acceptors = parseNodeDopingConcentration(acceptorText, "acceptors_cm3", parsedNodeId, scaling);
                model.setNodeDoping(nodeId, donors, acceptors);
            }
        }
        for (std::size_t nodeId = 0; nodeId < seen.size(); ++nodeId) {
            if (!seen.at(nodeId)) {
                throw std::runtime_error(
                    "DCSweep: node_doping_file missing row for node id " +
                    std::to_string(nodeId));
            }
        }
        return model;
    }

    const std::vector<RegionDopingSpec> specs = parseDopingSpecs(cfg, scaling);
    return DopingModel::fromMeshAndRegions(mesh, specs);
}

ContactConfig contactConfigFromJson(const nlohmann::json& cfg)
{
    // Route legacy ``contacts[]`` parsing through the unified boundary parser
    // so the optional ``type`` field is recognised and normalised.  For the
    // DD/Gummel paths the bias map preserves the historical semantics:
    // ohmic contacts apply the raw bias, while Dirichlet/MetalGate use the
    // same effective potential expression as the Poisson driver.  Schottky
    // contacts route through a barrier-aware ``ContactSpecsMap`` and use the
    // raw bias so the swept value reaches the metal Fermi level.  Floating
    // contacts have no DD physics yet and are rejected so a misconfigured
    // deck fails loudly instead of silently downgrading.
    ContactConfig out;
    for (const auto& spec : parseContactBoundarySpecs(cfg)) {
        switch (spec.type) {
            case ContactType::Ohmic:
                out.biases[spec.name] = spec.bias;
                break;
            case ContactType::Dirichlet:
                out.biases[spec.name] = effectivePoissonDirichletPotential(spec);
                break;
            case ContactType::MetalGate:
                out.biases[spec.name] = effectivePoissonDirichletPotential(spec);
                out.specs[spec.name] = spec;
                break;
            case ContactType::Schottky:
                out.biases[spec.name] = spec.bias;
                out.specs[spec.name] = spec;
                break;
            case ContactType::Floating:
                throw std::runtime_error(
                    "DCSweep: contact '" + spec.name + "' has type '" +
                    toString(spec.type) + "' which is not yet implemented "
                    "for drift-diffusion sweeps. Use ohmic or schottky for now.");
        }
    }
    return out;
}

static std::string lowercaseAscii(std::string value)
{
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char ch) {
        return static_cast<char>(std::tolower(ch));
    });
    return value;
}

std::string canonicalContactName(const DeviceMesh& mesh,
                                 const std::string& requested,
                                 const std::string& context)
{
    for (const Contact& contact : mesh.contacts()) {
        if (contact.name == requested)
            return requested;
    }

    const std::string requestedLower = lowercaseAscii(requested);
    std::optional<std::string> match;
    for (const Contact& contact : mesh.contacts()) {
        if (lowercaseAscii(contact.name) != requestedLower)
            continue;
        if (match.has_value()) {
            throw std::runtime_error(
                "DCSweep: " + context + " contact '" + requested +
                "' matches multiple mesh contacts by case-insensitive name.");
        }
        match = contact.name;
    }
    if (match.has_value())
        return *match;

    throw std::runtime_error(
        "DCSweep: " + context + " references unknown contact '" + requested + "'.");
}

static void canonicalizeContactNameInPlace(const DeviceMesh& mesh,
                                    std::string& contactName,
                                    const std::string& context)
{
    contactName = canonicalContactName(mesh, contactName, context);
}

static void canonicalizeContactListInPlace(const DeviceMesh& mesh,
                                    std::vector<std::string>& contacts,
                                    const std::string& context)
{
    for (std::string& contactName : contacts)
        canonicalizeContactNameInPlace(mesh, contactName, context);
}

void canonicalizeContactConfigInPlace(const DeviceMesh& mesh,
                                      ContactConfig& contactConfig)
{
    std::unordered_map<std::string, Real> canonicalBiases;
    for (const auto& [name, bias] : contactConfig.biases) {
        const std::string canonicalName =
            canonicalContactName(mesh, name, "contacts[]");
        if (canonicalBiases.contains(canonicalName)) {
            throw std::runtime_error(
                "DCSweep: contacts[] contains duplicate aliases for mesh contact '" +
                canonicalName + "'.");
        }
        canonicalBiases.emplace(canonicalName, bias);
    }
    contactConfig.biases = std::move(canonicalBiases);

    ContactSpecsMap canonicalSpecs;
    for (auto& [name, spec] : contactConfig.specs) {
        const std::string canonicalName =
            canonicalContactName(mesh, name, "contacts[]");
        if (canonicalSpecs.contains(canonicalName)) {
            throw std::runtime_error(
                "DCSweep: contacts[] contains duplicate Schottky aliases for mesh contact '" +
                canonicalName + "'.");
        }
        spec.name = canonicalName;
        canonicalSpecs.emplace(canonicalName, std::move(spec));
    }
    contactConfig.specs = std::move(canonicalSpecs);
}

void canonicalizeSweepContactsInPlace(const DeviceMesh& mesh,
                                      DCSweepConfig& sweep)
{
    canonicalizeContactNameInPlace(mesh, sweep.contact, "sweep.contact");
    canonicalizeContactNameInPlace(mesh, sweep.currentContact, "sweep.current_contact");
    if (sweep.breakdown.hasCurrentCriteria())
        canonicalizeContactNameInPlace(mesh, sweep.breakdown.currentContact, "sweep.breakdown.current_contact");
    if (!sweep.breakdown.voltageContact.empty())
        canonicalizeContactNameInPlace(mesh, sweep.breakdown.voltageContact, "sweep.breakdown.voltage_contact");
    if (!sweep.voltageGoals.empty()) {
        if (sweep.mode != CurveSweepMode::IV || sweep.externalResistor.enabled ||
            sweep.voltageToCurrent.enabled || !sweep.fixedCurrentContact.empty() ||
            sweep.continuation.arclength.enabled || !sweep.biasPoints.empty())
            throw std::invalid_argument("DCSweep: voltage_goals require an ordinary IV voltage ramp.");
        std::unordered_set<std::string> names{sweep.contact};
        for (auto& goal : sweep.voltageGoals) {
            canonicalizeContactNameInPlace(mesh, goal.contact, "sweep.voltage_goals.contact");
            if (!names.insert(goal.contact).second)
                throw std::invalid_argument("DCSweep: duplicate voltage goal for " + goal.contact);
        }
    }
    if (!sweep.fixedCurrentContact.empty()) {
        canonicalizeContactNameInPlace(mesh, sweep.fixedCurrentContact, "sweep.fixed_contact_current.contact");
    }
    canonicalizeContactNameInPlace(mesh, sweep.chargeContact, "sweep.terminal_charge.contact");
    for (TerminalChargeConfig& terminalCharge : sweep.terminalCharges) {
        canonicalizeContactNameInPlace(
            mesh, terminalCharge.contact, "sweep.terminal_charges.contact");
    }
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.terminalBalance.contacts,
        "sweep.diagnostics.terminal_balance.contacts");
    canonicalizeContactListInPlace(
        mesh, sweep.continuation.branchAcceptance.terminalKclContacts,
        "sweep.continuation.branch_acceptance.terminal_kcl_contacts");
    if (sweep.diagnostics.srhBalance.enabled) {
        canonicalizeContactNameInPlace(
            mesh, sweep.diagnostics.srhBalance.drainContact,
            "sweep.diagnostics.srh_balance.drain_contact");
        canonicalizeContactNameInPlace(
            mesh, sweep.diagnostics.srhBalance.substrateContact,
            "sweep.diagnostics.srh_balance.substrate_contact");
        canonicalizeContactListInPlace(
            mesh, sweep.diagnostics.srhBalance.kclContacts,
            "sweep.diagnostics.srh_balance.kcl_contacts");
    }
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.contactEdge.contacts,
        "sweep.diagnostics.contact_edge.contacts");
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.continuityBalance.contacts,
        "sweep.diagnostics.continuity_balance.contacts");
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.terminalCurrentMethodCompare.contacts,
        "sweep.diagnostics.terminal_current_method_compare.contacts");
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.poissonDirichletReaction.contacts,
        "sweep.diagnostics.poisson_dirichlet_reaction.contacts");
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.contactCurrentQfFloor.contacts,
        "sweep.diagnostics.contact_current_qf_floor.contacts");
}

} // namespace vela::sweep_detail
