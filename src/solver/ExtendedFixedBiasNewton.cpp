#include "vela/solver/ExtendedFixedBiasNewton.h"

#include "vela/simulation/BorderedLoadLineSystem.h"
#include "vela/simulation/ExtendedBorderedLoadLine.h"
#include "vela/simulation/LoadLineResidual.h"
#include "vela/solver/DerivativeRecovery.h"
#include <cmath>
#include <stdexcept>

namespace vela {
namespace {

BasicDensityUpdateError<long double> physicalUpdateError(
    const ExtendedPopulationState& state, const ExtendedVector& direction,
    const ExtendedPopulationDeviceSystem& frame, const ExtendedFixedBiasUpdateReferences& config,
    const ExtendedSeriesResistorNewtonConfig* circuit, long double voltageDirection)
{
    const auto nodes = static_cast<Eigen::Index>(frame.electronFree.size());
    DensityUpdateAccumulator<long double> metric(config.digits);
    const auto densityToCm3 = state.concentrationScale_m3 * 1e-6L;
    for (Eigen::Index node = 0; node < nodes; ++node) {
        metric.add(0, state.coordinates[node] * state.potentialScale_V,
                   direction[node] * state.potentialScale_V, config.potential_V);
        if (frame.electronFree[node])
            metric.add(1, state.coordinates[nodes + node] * densityToCm3,
                       direction[nodes + node] * densityToCm3, config.electron_cm3);
        if (frame.holeFree[node])
            metric.add(2, state.coordinates[2 * nodes + node] * densityToCm3,
                       direction[2 * nodes + node] * densityToCm3, config.hole_cm3);
    }
    const auto quantumCount = state.quantumPotential_V.size();
    for (Eigen::Index i = 0; i < quantumCount; ++i)
        metric.add(0, state.quantumPotential_V[i], direction[3 * nodes + i], config.potential_V);
    for (Eigen::Index i = 0; i < state.metalFermiDrop_V.size(); ++i)
        metric.add(0, state.metalFermiDrop_V[i], direction[3 * nodes + quantumCount + i], config.potential_V);
    if (circuit)
        for (std::size_t i = 0; i < circuit->contactAliases; ++i)
            metric.add(3, state.deviceBias_V, voltageDirection, circuit->contactReference_V);
    return metric.finish();
}

ExtendedFixedBiasNewtonResult solveExtendedPopulationNewton(
    const ExtendedPopulationState& seed, const ExtendedFixedBiasNewtonConfig& config,
    const ExtendedSeriesResistorNewtonConfig* circuit,
    const ExtendedSeriesResistorAssembly& assemble,
    const ExtendedSeriesResistorAssembly& assembleAfterLocalProtection = {})
{
    const auto populationCount = seed.coordinates.size();
    const auto quantumCount = seed.quantumPotential_V.size();
    const auto metalCount = seed.metalFermiDrop_V.size();
    const auto count = populationCount + quantumCount + metalCount;
    const auto nodes = populationCount / 3;
    const auto validPositive = [](long double value) { return std::isfinite(value) && value > 0; };
    if (!assemble || populationCount <= 0 || populationCount % 3 || !seed.coordinates.allFinite() ||
        (quantumCount && quantumCount != 2 * nodes) || !seed.quantumPotential_V.allFinite() ||
        !seed.metalFermiDrop_V.allFinite() ||
        !validPositive(seed.potentialScale_V) || !validPositive(seed.concentrationScale_m3) ||
        !std::isfinite(seed.deviceBias_V) || !std::isfinite(seed.supplyBias_V) ||
        config.maxUpdates < 1 || config.maxBacktracks < 0 || config.refinementCorrections < 0 ||
        !validPositive(config.damping) || config.damping > 1 ||
        !validPositive(config.maxLinearBackwardError) || !validPositive(config.maxScaledLinearDefect) ||
        config.updateError.digits < 0 || config.updateError.digits > 15 ||
        !validPositive(config.updateError.potential_V) || !validPositive(config.updateError.electron_cm3) ||
        !validPositive(config.updateError.hole_cm3) ||
        (circuit && config.afterLocalProtectionJacobian) ||
        (config.scaledResidualTolerance && (circuit || !validPositive(*config.scaledResidualTolerance))) ||
        (config.rhsGrowth && (!circuit || !validPositive(config.rhsGrowth->factor) || config.rhsGrowth->factor < 1)))
        throw std::invalid_argument("Invalid extended fixed-bias Newton settings");
    validatePopulationUpdate(config.protection);

    ExtendedFixedBiasNewtonResult result;
    result.state = seed;
    auto frame = assemble(result.state);
    const auto validFrame = [&](const ExtendedSeriesResistorFrame& evaluation) {
        const auto& current = evaluation.device;
        if (circuit && (current.voltageDerivative.size() != count || !current.voltageDerivative.allFinite() ||
            evaluation.portDerivative.size() != count || !evaluation.portDerivative.allFinite() ||
            !std::isfinite(evaluation.current_A_per_um)))
            return false;
        if (evaluation.conservativePort && (evaluation.conservativePort->derivative.size() != count ||
            !evaluation.conservativePort->derivative.allFinite() ||
            !std::isfinite(evaluation.conservativePort->current_A_per_um)))
            return false;
        return current.residual.size() == count && current.residual.allFinite() &&
            current.jacobian.rows() == count && current.jacobian.cols() == count &&
            std::ssize(current.electronFree) == nodes && std::ssize(current.holeFree) == nodes;
    };
    if (!validFrame(frame))
        throw std::invalid_argument("Invalid extended fixed-bias assembly");

    const ExtendedVector zero = ExtendedVector::Zero(count);
    const auto loadResidual = [&](const ExtendedPopulationState& state, long double current) {
        return circuit ? ArithmeticLoadLineResidual::evaluate(1.L, state.deviceBias_V,
            circuit->direction * circuit->resistance_ohm_um, current, state.supplyBias_V).voltage_V : 0.L;
    };
    const auto linearizedLoadResidual = [&](const ExtendedPopulationState& state,
                                            const ExtendedSeriesResistorFrame& evaluation) {
        return loadResidual(state, evaluation.conservativePort ? evaluation.conservativePort->current_A_per_um
                                                               : evaluation.current_A_per_um);
    };
    ExtendedVector rhsGrowthScale;
    derivative_recovery::PostProtectionRecovery postProtection(
        config.afterLocalProtectionJacobian || assembleAfterLocalProtection);
    bool updateCriterionSatisfied = false;
    for (int update = 0; update < config.maxUpdates; ++update) {
        const bool useRecoveryJacobian = postProtection.omitForLinearization();
        if (useRecoveryJacobian && config.afterLocalProtectionJacobian) {
            auto replacement = config.afterLocalProtectionJacobian(result.state);
            if (replacement.rows() != count || replacement.cols() != count)
                throw std::invalid_argument("Invalid fixed-bias recovery Jacobian dimensions");
            frame.device.jacobian = std::move(replacement);
        }
        ExtendedVector columns = ExtendedVector::Ones(count + 1);
        for (Eigen::Index i = nodes; i < populationCount; ++i)
            if (result.state.coordinates[i] > 0)
                columns[i] = result.state.coordinates[i];
        columns.segment(populationCount, quantumCount + metalCount).setConstant(seed.potentialScale_V);
        columns[count] = seed.potentialScale_V;
        auto eliminate = frame.device.prescribedPopulationRows;
        if (circuit && circuit->eliminateContactPotentials) {
            const auto& fixed = frame.device.retainedIndependentPotentialRows;
            const auto& driven = frame.device.drivenPotentialRows;
            eliminate.insert(eliminate.end(), fixed.begin(), fixed.end());
            eliminate.insert(eliminate.end(), driven.begin(), driven.end());
        }
        eliminate.insert(eliminate.end(), frame.device.prescribedAlgebraicRows.begin(),
                         frame.device.prescribedAlgebraicRows.end());
        const auto load = linearizedLoadResidual(result.state, frame);
        const auto& portDerivative = frame.conservativePort ? frame.conservativePort->derivative : frame.portDerivative;
        ExtendedVector circuitRow = circuit
            ? ExtendedVector((circuit->direction * circuit->resistance_ohm_um) * portDerivative)
            : zero;
        auto system = detail::buildBorderedLoadLineSystem(frame.device.jacobian, frame.device.residual,
            circuit ? frame.device.voltageDerivative : zero, circuitRow, 1.L, load,
            columns, eliminate, result.failure, circuit != nullptr && frame.device.coupledRestorationRows.empty());
        if (!system)
            return result;
        const auto scaledNorm = [&](const ExtendedVector& residual) {
            return residual.cwiseProduct(system->rowScale.head(count)).cwiseAbs().maxCoeff();
        };
        result.scaledResidual = scaledNorm(frame.device.residual);
        ExtendedVector meritScale;
        if (config.lineSearch && config.lineSearchUsesDensityReferences) {
            meritScale = system->rowScale.head(count);
            const auto densityToCm3 = result.state.concentrationScale_m3 * 1e-6L;
            for (Eigen::Index i = 0; i < nodes; ++i) {
                const auto limitRowScale = [&](Eigen::Index row, long double reference) {
                    const auto weight = std::abs(frame.device.jacobian.coeff(row, row)) *
                        (reference / densityToCm3);
                    if (std::isfinite(weight) && weight > 1.L / meritScale[row])
                        meritScale[row] = 1.L / weight;
                };
                if (frame.device.electronFree[i])
                    limitRowScale(nodes + i, config.updateError.electron_cm3);
                if (frame.device.holeFree[i])
                    limitRowScale(2 * nodes + i, config.updateError.hole_cm3);
            }
        }
        const auto lineSearchNorm = [&](const ExtendedVector& residual) {
            return meritScale.size() == 0 ? scaledNorm(residual)
                : residual.cwiseProduct(meritScale).cwiseAbs().maxCoeff();
        };
        const auto initialMerit = meritScale.size() == 0 ? result.scaledResidual
            : lineSearchNorm(frame.device.residual);
        const auto residualAccepted = [&] {
            return !config.scaledResidualTolerance || result.scaledResidual <= *config.scaledResidualTolerance;
        };
        const auto physicsAccepted = [&] {
            return !config.physicalAcceptance || config.physicalAcceptance(frame.device);
        };
        if (update == 0 && config.scaledResidualTolerance && residualAccepted() && physicsAccepted()) {
            result.certifiedSeed = true;
            result.contactCurrents = std::move(frame.contactCurrents);
            result.converged = true;
            return result;
        }
        if (config.rhsGrowth && !result.rhsGrowth) {
            // Keep the initial augmented row scaling fixed throughout this supply trial.
            rhsGrowthScale = system->rowScale;
            const auto initial = system->rhs.cwiseAbs().maxCoeff();
            result.rhsGrowth = ExtendedRhsGrowthReport{initial, initial, std::nullopt};
        }
        const auto goal = (circuit || config.refineToLinearGoal) ? std::optional{ExtendedLinearAccuracyGoal{
            config.maxLinearBackwardError, config.maxScaledLinearDefect}} : std::nullopt;
        const auto linear = solveExtendedBorderedSystem(*system, eliminate,
            frame.device.retainedIndependentPotentialRows, config.refinementCorrections, goal,
            config.linearDefectMethod, frame.device.coupledRestorationRows, config.linearFactorCache);
        result.factoredDimension = linear.factoredDimension;
        result.linearBackwardError = linear.backwardError;
        result.worstLinearBackwardRow = linear.worstBackwardRow;
        result.scaledLinearDefect = linear.scaledResidualInfinityNorm;
        result.rawScaledLinearDefect = linear.rawScaledResidualInfinityNorm;
        if (!std::isfinite(result.linearBackwardError) ||
            result.linearBackwardError > config.maxLinearBackwardError ||
            !std::isfinite(result.scaledLinearDefect) ||
            result.scaledLinearDefect > config.maxScaledLinearDefect) {
            result.failure = "extended fixed-bias linear precision check failed";
            return result;
        }
        const ExtendedVector direction = linear.update.head(count);
        const auto residualBefore = result.scaledResidual;
        long double acceptedLoadResidual = 0.L;
        bool accepted = false;
        std::size_t protectedElectrons = 0, protectedHoles = 0;
        const int maxBacktracks = config.lineSearch ? config.maxBacktracks : 0;
        for (int attempt = 0; attempt <= maxBacktracks; ++attempt) {
            auto trial = result.state;
            BasicPopulationTrial<long double> protectedTrial;
            try {
                const ExtendedVector populationDirection = direction.head(populationCount);
                const auto alpha = std::ldexp(config.damping, -attempt);
                if (config.projectEquilibriumPopulations) {
                    protectedTrial.alpha = alpha;
                    trial.coordinates.head(nodes) += alpha * populationDirection.head(nodes);
                } else {
                    protectedTrial = makePopulationTrial(result.state.coordinates, populationDirection,
                        alpha, frame.device.electronFree, frame.device.holeFree, config.protection,
                        config.exactProtection ? &*config.exactProtection : nullptr);
                    trial.coordinates = std::move(protectedTrial.state);
                }
                trial.quantumPotential_V += protectedTrial.alpha * direction.segment(populationCount, quantumCount);
                trial.metalFermiDrop_V += protectedTrial.alpha * direction.tail(metalCount);
                if (!trial.quantumPotential_V.allFinite() || !trial.metalFermiDrop_V.allFinite())
                    continue;
                if (config.projectEquilibriumPopulations)
                    config.projectEquilibriumPopulations(trial);
                if (circuit)
                    trial.deviceBias_V += protectedTrial.alpha * linear.update[count];
                const bool protectedWrite = !protectedTrial.protectedElectrons.empty()
                    || !protectedTrial.protectedHoles.empty();
                const auto& assembleNext = assembleAfterLocalProtection && postProtection.omitForCandidate(protectedWrite)
                    ? assembleAfterLocalProtection : assemble;
                auto next = assembleNext(trial);
                if (!validFrame(next))
                    continue;
                const auto merit = lineSearchNorm(next.device.residual);
                const auto nextLoad = loadResidual(trial, next.current_A_per_um);
                auto error = physicalUpdateError(trial, direction, next.device, config.updateError,
                                                 circuit, linear.update[count]);
                if (!std::isfinite(nextLoad))
                    continue;
                if (circuit)
                    trial.drainCurrent_A_per_um = next.current_A_per_um;
                const bool stationary = initialMerit == 0 && merit == 0 && error.valid && error.rms == 0;
                if (!std::isfinite(merit) || (config.lineSearch && merit >= initialMerit && !stationary))
                    continue;
                const auto trialScaledResidual = meritScale.size() == 0 ? merit : scaledNorm(next.device.residual);
                if (!std::isfinite(trialScaledResidual))
                    continue;
                result.state = std::move(trial);
                frame = std::move(next);
                result.updateError = error;
                result.scaledResidual = trialScaledResidual;
                result.acceptedAlpha = protectedTrial.alpha;
                acceptedLoadResidual = nextLoad;
                ++result.updates;
                protectedElectrons = protectedTrial.protectedElectrons.size();
                protectedHoles = protectedTrial.protectedHoles.size();
                if (auto& growth = result.rhsGrowth) {
                    const auto norm = std::max(
                        frame.device.residual.cwiseProduct(rhsGrowthScale.head(count)).cwiseAbs().maxCoeff(),
                        std::abs(linearizedLoadResidual(result.state, frame) * rhsGrowthScale[count]));
                    growth->peakNorm = std::max(growth->peakNorm, norm);
                    if (!growth->firstExceededUpdate && growth->initialNorm > 0 &&
                        norm / growth->initialNorm > config.rhsGrowth->factor) {
                        growth->firstExceededUpdate = result.updates;
                        if (config.rhsGrowth->enforce) {
                            result.failure = "rhs_growth_limit";
                            return result;
                        }
                    }
                }
                accepted = true;
                break;
            } catch (const std::domain_error&) {
                // Re-evaluate the original tangent at the next trial damping.
            }
        }
        if (!accepted) {
            result.failure = "extended fixed-bias line search rejected update";
            return result;
        }
        if (config.observeAcceptedUpdate)
            config.observeAcceptedUpdate(result.state, {result.updates, useRecoveryJacobian,
                protectedElectrons, protectedHoles, result.acceptedAlpha, result.updateError.rms,
                residualBefore, result.scaledResidual, frame.device.residual,
                frame.current_A_per_um, acceptedLoadResidual});
        postProtection.acceptWrite(protectedElectrons || protectedHoles);
        updateCriterionSatisfied = result.updateError.valid && result.updateError.rms < 1 &&
            (!circuit || !circuit->enforceLoadLine ||
             std::abs(acceptedLoadResidual) <= circuit->tolerance_V);
        if (updateCriterionSatisfied && residualAccepted() && physicsAccepted()) {
            result.contactCurrents = std::move(frame.contactCurrents);
            result.converged = true;
            return result;
        }
    }
    result.failure = updateCriterionSatisfied && config.physicalAcceptance
        ? "extended fixed-bias physical acceptance failed"
        : "extended fixed-bias Newton iteration budget exhausted";
    return result;
}

} // namespace

ExtendedFixedBiasNewtonResult solveExtendedFixedBiasNewton(
    const ExtendedPopulationState& seed, const ExtendedFixedBiasNewtonConfig& config,
    const ExtendedFixedBiasAssembly& assemble)
{
    if (!assemble)
        throw std::invalid_argument("Missing extended fixed-bias assembly");
    return solveExtendedPopulationNewton(seed, config, nullptr, [&](const auto& state) {
        return ExtendedSeriesResistorFrame{assemble(state), {}, 0.L};
    });
}

ExtendedFixedBiasNewtonResult solveExtendedSeriesResistorNewton(
    const ExtendedPopulationState& seed, const ExtendedFixedBiasNewtonConfig& config,
    const ExtendedSeriesResistorNewtonConfig& circuit,
    const ExtendedSeriesResistorAssembly& assemble,
    const ExtendedSeriesResistorAssembly& assembleAfterLocalProtection)
{
    if (config.lineSearch || config.projectEquilibriumPopulations ||
        !std::isfinite(circuit.resistance_ohm_um) || circuit.resistance_ohm_um <= 0 ||
        !std::isfinite(circuit.tolerance_V) || circuit.tolerance_V <= 0 ||
        !std::isfinite(circuit.contactReference_V) || circuit.contactReference_V <= 0 ||
        !circuit.contactAliases || (circuit.direction != 1 && circuit.direction != -1) ||
        (assembleAfterLocalProtection && config.protection.protection != "local_nonpositive"))
        throw std::invalid_argument("Unsupported extended series-resistor Newton settings");
    return solveExtendedPopulationNewton(seed, config, &circuit, assemble, assembleAfterLocalProtection);
}

} // namespace vela
