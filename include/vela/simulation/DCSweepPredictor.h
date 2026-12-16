#pragma once

#include "vela/simulation/DCSweep.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/solver/PopulationState.h"
#include "vela/numerics/ExpansionProductSum.h"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vela::detail {

inline bool dcsweepModeExtrapolates(const std::string& mode)
{
    return mode == "linear" || mode == "secant";
}

inline bool isAllowedSweepPredictorMode(const std::string& mode)
{
    return mode == "none" || mode == "constant" || dcsweepModeExtrapolates(mode);
}

inline std::optional<std::string> configuredDCSweepPredictorMode(const nlohmann::json& sweep)
{
    std::optional<std::string> legacy;
    if (sweep.contains("predictor")) {
        const auto& value = sweep.at("predictor");
        if (value.is_boolean())
            legacy = value.get<bool>() ? "linear" : "none";
        else if (value.is_string())
            legacy = value.get<std::string>();
        else
            throw std::invalid_argument("DCSweep: sweep.predictor must be a mode string or a boolean.");

        if (*legacy == "disabled" || *legacy == "off")
            legacy = "none";
        if (!isAllowedSweepPredictorMode(*legacy))
            throw std::invalid_argument(
                "DCSweep: unsupported sweep.predictor mode. Use sweep.continuation.predictor.mode.");
    }

    if (!sweep.contains("continuation"))
        return legacy;
    const auto& continuation = sweep.at("continuation");
    if (!continuation.is_object())
        throw std::invalid_argument("DCSweep: sweep.continuation must be an object.");
    if (!continuation.contains("predictor"))
        return legacy;
    const auto& predictor = continuation.at("predictor");
    if (!predictor.is_object())
        throw std::invalid_argument("DCSweep: sweep.continuation.predictor must be an object.");
    for (const auto& item : predictor.items()) {
        const auto& key = item.key();
        if (key != "mode" && key != "fields" && key != "max_extrapolation_ratio" &&
            key != "retry_from_accepted_on_failure" && key != "stabilize_population_extrapolation")
            throw std::invalid_argument("DCSweep: unknown sweep.continuation.predictor field: " + key);
    }
    if (predictor.contains("mode") && !predictor.at("mode").is_string())
        throw std::invalid_argument("DCSweep: sweep.continuation.predictor.mode must be a string.");

    const auto mode = predictor.value("mode", legacy.value_or("none"));
    if (!isAllowedSweepPredictorMode(mode))
        throw std::invalid_argument(
            "DCSweep: sweep.continuation.predictor.mode must be 'none', 'constant', 'linear', or 'secant'.");
    return mode;
}

inline void requireMatchingFieldSize(const VectorXd& previous,
                                     const VectorXd& current,
                                     const char*     fieldName)
{
    if (previous.size() != current.size()) {
        throw std::invalid_argument(
            std::string("DCSweep predictor: field size mismatch for ") + fieldName);
    }
}

inline bool predictorUsesField(const std::vector<std::string>& fields,
                               const std::string&              field)
{
    return std::find(fields.begin(), fields.end(), field) != fields.end();
}

inline std::vector<std::string> effectivePredictorFields(const SweepPredictorConfig& config)
{
    if (!config.fields.empty())
        return config.fields;
    if (config.mode == "none" || config.mode == "constant")
        return {};
    return {"psi", "phin", "phip"};
}

inline Real maxPsiPhinJump(const DDSolution& previous, const DDSolution& current)
{
    if (previous.psi.size() != current.psi.size() ||
        previous.phin.size() != current.phin.size() ||
        previous.psi.size() != previous.phin.size() ||
        current.psi.size() != current.phin.size()) {
        throw std::invalid_argument(
            "DCSweep: psi-phin branch acceptance requires matching psi/phin field sizes.");
    }

    Real maxJump = 0.0;
    for (int i = 0; i < current.psi.size(); ++i) {
        const Real previousExponent = previous.psi(i) - previous.phin(i);
        const Real currentExponent = current.psi(i) - current.phin(i);
        const Real jump = std::abs(currentExponent - previousExponent);
        if (std::isfinite(jump))
            maxJump = std::max(maxJump, jump);
        else
            return std::numeric_limits<Real>::infinity();
    }
    return maxJump;
}

struct ElectronDensityJumpStats {
    Real medianDex = 0.0;
    Real p95AbsDex = 0.0;
    Real maxAbsDex = 0.0;
    Real maxSignedDex = 0.0;
    Index maxNode = -1;
};

inline ElectronDensityJumpStats electronDensityJumpStats(const DDSolution& previous,
                                                         const DDSolution& current)
{
    requireMatchingFieldSize(previous.n, current.n, "electron density");
    std::vector<Real> signedJumps;
    signedJumps.reserve(static_cast<std::size_t>(current.n.size()));
    ElectronDensityJumpStats stats;
    const Real eps = std::numeric_limits<Real>::min();
    for (int i = 0; i < current.n.size(); ++i) {
        const Real before = std::max(std::abs(previous.n(i)), eps);
        const Real after = std::max(std::abs(current.n(i)), eps);
        const Real jump = std::log10(after) - std::log10(before);
        if (!std::isfinite(jump)) {
            stats.medianDex = std::numeric_limits<Real>::infinity();
            stats.p95AbsDex = std::numeric_limits<Real>::infinity();
            stats.maxAbsDex = std::numeric_limits<Real>::infinity();
            stats.maxSignedDex = jump;
            stats.maxNode = i;
            return stats;
        }
        signedJumps.push_back(jump);
        const Real absJump = std::abs(jump);
        if (stats.maxNode == std::numeric_limits<Index>::max() ||
            absJump > stats.maxAbsDex) {
            stats.maxAbsDex = absJump;
            stats.maxSignedDex = jump;
            stats.maxNode = i;
        }
    }
    if (signedJumps.empty())
        return stats;

    auto medianValues = signedJumps;
    std::sort(medianValues.begin(), medianValues.end());
    const std::size_t n = medianValues.size();
    stats.medianDex = (n % 2 == 0)
        ? 0.5 * (medianValues[n / 2 - 1] + medianValues[n / 2])
        : medianValues[n / 2];

    std::vector<Real> absValues;
    absValues.reserve(signedJumps.size());
    for (Real value : signedJumps)
        absValues.push_back(std::abs(value));
    std::sort(absValues.begin(), absValues.end());
    const std::size_t p95Index = std::min(
        absValues.size() - 1,
        static_cast<std::size_t>(std::ceil(0.95 * static_cast<Real>(absValues.size()))) - 1);
    stats.p95AbsDex = absValues[p95Index];
    return stats;
}

inline std::string electronDensityJumpAcceptanceFailure(
    const SweepBranchAcceptanceConfig& config,
    const ElectronDensityJumpStats&    stats)
{
    if (!std::isfinite(stats.p95AbsDex) ||
        stats.p95AbsDex > config.maxElectronDensityJumpP95AbsDex) {
        return "electron_density_p95_jump_exceeded";
    }
    if (!std::isfinite(stats.maxAbsDex) ||
        stats.maxAbsDex > config.maxElectronDensityJumpDex) {
        return "electron_density_jump_exceeded";
    }
    return {};
}

inline DDSolution predictDCSweepInitialState(const SweepPredictorConfig& config,
                                             const DDSolution*           previous,
                                             const DDSolution&           current,
                                             Real                       previousBias,
                                             Real                       currentBias,
                                             Real                       targetBias,
                                             int                        retryCount = 0,
                                             Real                       populationLowDensityLimit = 0.0)
{
    DDSolution predicted = current;
    if (config.mode == "none" || config.mode == "constant" ||
        previous == nullptr || retryCount > 0) {
        return predicted;
    }

    const Real denominator = currentBias - previousBias;
    if (denominator == 0.0)
        return predicted;

    const Real unclampedRatio = (targetBias - currentBias) / denominator;
    const Real maxRatio = std::max(config.maxExtrapolationRatio, 1.0);
    const Real ratio = std::clamp(unclampedRatio, -maxRatio, maxRatio);
    const std::vector<std::string> fields = effectivePredictorFields(config);

    if(previous->packedLow.size()!=0 || current.packedLow.size()!=0)
        return predictSplitDDState(*previous,current,ratio,
            {predictorUsesField(fields,"psi"),predictorUsesField(fields,"phin"),predictorUsesField(fields,"phip")});

    if (current.stateVariables == "potential_density") {
        if (previous->stateVariables != current.stateVariables)
            return current;
        const int count = static_cast<int>(current.psi.size());
        const auto pack = [count](const DDSolution& state) {
            if (state.psi.size() != count || state.n.size() != count || state.p.size() != count)
                throw std::invalid_argument("DCSweep predictor: population field size mismatch");
            VectorXd values(3 * count);
            values << state.psi, state.n, state.p;
            return values;
        };
        if (current.populationLow.size() || previous->populationLow.size()) {
            if (current.populationLow.size() != 3*count || previous->populationLow.size() != 3*count)
                return current;
            const VectorXd before = pack(*previous);
            const VectorXd now = pack(current);
            VectorXd values = now;
            const char* names[] = {"psi","phin","phip"};
            for (int block = 0; block < 3; ++block) {
                if (!predictorUsesField(fields,names[block]))
                    continue;
                for (int i = block*count; i < (block+1)*count; ++i) {
                    experimental::ExpansionProductSum sum;
                    sum.add(now[i]);
                    sum.add(current.populationLow[i]);
                    sum.addProduct({ratio,0.},now[i]);
                    sum.addProduct({-ratio,0.},before[i]);
                    sum.addProduct({ratio,0.},current.populationLow[i]);
                    sum.addProduct({-ratio,0.},previous->populationLow[i]);
                    const auto value = sum.parts();
                    if (block > 0 && value.high <= 0.)
                        continue;
                    values[i] = value.high;
                    predicted.populationLow[i] = value.low;
                }
            }
            predicted.psi = values.head(count);
            predicted.n = values.segment(count,count);
            predicted.p = values.tail(count);
            return predicted;
        }
        try {
            const VectorXd values = predictPopulation(
                pack(*previous), pack(current), ratio, populationLowDensityLimit);
            if (predictorUsesField(fields, "psi")) {
                predicted.psi = values.head(count);
                predicted.populationPsi.resize(0);
                if (current.electronQuantumPotentialLike.size() == count &&
                    previous->electronQuantumPotentialLike.size() == count) {
                    predicted.electronQuantumPotentialLike =
                        current.electronQuantumPotentialLike + ratio *
                        (current.electronQuantumPotentialLike - previous->electronQuantumPotentialLike);
                }
                if (current.dgElectrostaticPotentialLow_V.size() == count &&
                    previous->dgElectrostaticPotentialLow_V.size() == count) {
                    for (int i = 0; i < count; ++i) {
                        experimental::ExpansionProductSum sum;
                        sum.add(current.psi[i]);
                        sum.add(current.dgElectrostaticPotentialLow_V[i]);
                        sum.addProduct(ratio, current.psi[i]);
                        sum.addProduct(-ratio, previous->psi[i]);
                        sum.addProduct(ratio, current.dgElectrostaticPotentialLow_V[i]);
                        sum.addProduct(-ratio, previous->dgElectrostaticPotentialLow_V[i]);
                        const auto value = sum.parts();
                        predicted.psi[i] = value.high;
                        predicted.dgElectrostaticPotentialLow_V[i] = value.low;
                    }
                }
            }
            if (predictorUsesField(fields, "phin")) {
                for (int i = 0; i < count; ++i)
                    if (previous->n(i) != current.n(i))
                        predicted.n(i) = values(count + i);
            }
            if (predictorUsesField(fields, "phip")) {
                for (int i = 0; i < count; ++i)
                    if (previous->p(i) != current.p(i))
                        predicted.p(i) = values(2 * count + i);
            }
            return predicted;
        } catch (const std::domain_error&) {
            return current;
        }
    }

    if (predictorUsesField(fields, "psi")) {
        requireMatchingFieldSize(previous->psi, current.psi, "psi");
        predicted.psi = current.psi + ratio * (current.psi - previous->psi);
    }
    if (predictorUsesField(fields, "phin")) {
        requireMatchingFieldSize(previous->phin, current.phin, "phin");
        predicted.phin = current.phin + ratio * (current.phin - previous->phin);
    }
    if (predictorUsesField(fields, "phip")) {
        requireMatchingFieldSize(previous->phip, current.phip, "phip");
        predicted.phip = current.phip + ratio * (current.phip - previous->phip);
    }

    return predicted;
}

/// Bias coordinates of accepted device states. The caller owns the current
/// solution. Trials and retries only read this history, so a failed probe
/// cannot replace the last accepted secant pair.
class DCSweepHistory {
public:
    bool initialized() const { return currentBias_.has_value(); }
    Real currentBias() const { return currentBias_.value_or(0.0); }
    Real previousBias() const { return previousBias_; }
    const DDSolution* previous() const { return previous_ ? &*previous_ : nullptr; }

    void setBias(Real bias) { currentBias_ = bias; }

    void accept(const DDSolution& previousState, Real previousBias, Real bias)
    {
        if (initialized()) {
            previous_ = previousState;
            previousBias_ = previousBias;
        }
        setBias(bias);
    }

    void acceptBoundary(DDSolution& current, const DDSolution*& seed, Real& seedBias,
                        DDSolution&& accepted, Real bias, bool sameBias)
    {
        if (seed && !sameBias)
            accept(*seed, seedBias, bias);
        else
            setBias(bias);
        current = std::move(accepted);
        seed = &current;
        seedBias = bias;
    }

    DDSolution predict(const SweepPredictorConfig& config, const DDSolution& current,
                       Real targetBias, int retryCount, Real lowDensityLimit) const
    {
        return predictDCSweepInitialState(config, previous(), current, previousBias(),
                                          currentBias(), targetBias, retryCount, lowDensityLimit);
    }

private:
    std::optional<DDSolution> previous_;
    Real previousBias_ = 0.0;
    std::optional<Real> currentBias_;
};

} // namespace vela::detail
