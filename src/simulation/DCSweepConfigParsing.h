#pragma once

#include "vela/simulation/DCSweep.h"
#include "vela/solver/SolutionValidation.h"
#include <nlohmann/json.hpp>
#include <unordered_map>

namespace vela::sweep_detail {

enum class SolverMethod {
    Gummel,
    Newton,
    PoissonOnly,
    FrozenState,
    GummelNewton,
};

struct HybridHandoffConfig {
    bool fallbackToGummelOnNewtonFailure = false;
    bool requireGummelConvergence = true;
    int gummelMaxIter = -1;
    int newtonMaxIter = -1;
};

struct ContactConfig {
    std::unordered_map<std::string, Real> biases;
    ContactSpecsMap specs;
};

std::string solverMethodName(SolverMethod method);

std::string terminalChargeName(const TerminalChargeConfig& cfg, std::size_t index);

std::string capacitanceMnemonic(const std::string& sweepContact, const std::string& terminalName);

DDSolutionValidationOptions validationOptionsFromJson(const nlohmann::json& cfg);

SolverMethod solverMethodFromJson(const nlohmann::json& cfg);

HybridHandoffConfig hybridHandoffConfigFromJson(const nlohmann::json& solverJson);

DCSweepConfig dcSweepConfigFromJson(const nlohmann::json& cfg,
                                    const std::filesystem::path& cfgDir,
                                    UnitScalingConfig scaling);

DopingModel dopingFromJson(const DeviceMesh& mesh,
                           const nlohmann::json& cfg,
                           const std::filesystem::path& cfgDir,
                           UnitScalingConfig scaling);

ContactConfig contactConfigFromJson(const nlohmann::json& cfg);

std::string canonicalContactName(const DeviceMesh& mesh,
                                 const std::string& requested,
                                 const std::string& context);

void canonicalizeContactConfigInPlace(const DeviceMesh& mesh,
                                      ContactConfig& contactConfig);

void canonicalizeSweepContactsInPlace(const DeviceMesh& mesh,
                                      DCSweepConfig& sweep);

} // namespace vela::sweep_detail
