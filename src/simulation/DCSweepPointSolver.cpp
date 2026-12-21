#include "DCSweepPointSolver.h"
#include "DCSweepDiagnostics.h"
#include "vela/simulation/BoundaryControl.h"
#include "vela/simulation/DCSweepStepControl.h"
#include "vela/boundary/BoundaryCondition.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/solver/SolutionValidation.h"
#include "vela/solver/LinearSystemSample.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_set>

namespace vela::sweep_detail {

static const Contact& requireContactByName(const DeviceMesh& mesh, const std::string& contactName)
{
    for (const Contact& contact : mesh.contacts()) {
        if (contact.name == contactName)
            return contact;
    }
    throw std::runtime_error(
        "DCSweep: contact_current_qf_floor references unknown contact '" +
        contactName + "'.");
}

ContactCurrentEdgeOverrides buildContactCurrentQfFloorOverrides(
    const DeviceMesh& mesh,
    const DDSolution& initial,
    const std::vector<std::string>& contacts)
{
    ContactCurrentEdgeOverrides overrides;
    if (initial.phip.size() != static_cast<int>(mesh.numNodes()))
        return overrides;

    for (const std::string& contactName : contacts) {
        const Contact& contact = requireContactByName(mesh, contactName);
        const std::unordered_set<Index> contactNodes(
            contact.node_ids.begin(), contact.node_ids.end());
        for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
            const Edge& edge = mesh.getEdge(edgeId);
            const bool n0Contact = contactNodes.contains(edge.n0);
            const bool n1Contact = contactNodes.contains(edge.n1);
            if (n0Contact == n1Contact)
                continue;

            const Real drop =
                initial.phip(static_cast<int>(edge.n1)) -
                initial.phip(static_cast<int>(edge.n0));
            if (std::isfinite(drop) && drop != 0.0)
                overrides.holeQuasiFermiDropByEdge[edgeId] = drop;
        }
    }
    return overrides;
}

std::unordered_map<std::string, Real> SweepPointSolver::transportContactBiases(
    const std::unordered_map<std::string, Real>& allBiases) const
{
    std::unordered_map<std::string, Real> filtered;
    for (const auto& [name, bias] : allBiases) {
        const auto specIt = contactSpecs.find(name);
        if (specIt != contactSpecs.end()) {
            const auto& spec = specIt->second;
            // A thermionic Robin contact constrains carrier flux, so its
            // quasi-Fermi potentials need not equal the applied voltage.
            if (spec.type == ContactType::MetalGate ||
                (spec.type == ContactType::Schottky && spec.emissionModel == "thermionic_robin")) {
                continue;
            }
        }
        filtered.emplace(name, bias);
    }
    return filtered;
}

std::unordered_map<std::string, Real> SweepPointSolver::biasesAt(
    Real voltage, std::optional<Real> fixedCurrentVoltage) const
{
    // Derive all boundaries from this trial, without mutating accepted biases.
    auto biases = baseBiases;
    auto apply = [&](const std::string& name, Real applied) {
        const auto spec = contactSpecs.find(name);
        if (spec != contactSpecs.end() && spec->second.type == ContactType::MetalGate) {
            auto gate = spec->second;
            gate.bias = applied;
            applied = effectivePoissonDirichletPotential(gate);
        }
        biases[name] = applied;
    };
    apply(sweep.contact, voltage);
    for (const auto& goal : sweep.voltageGoals)
        apply(goal.contact, goal.at(voltage, sweep.start, sweep.stop));
    if (fixedCurrentVoltage)
        biases.at(sweep.fixedCurrentContact) = *fixedCurrentVoltage;
    return biases;
}

static void recordNewtonDiagnostics(SolvePointAttempt& attempt, const NewtonResult& result)
{
    attempt.newtonFailureDiagnostics = result.failureDiagnostics;
    attempt.newtonHistory = result.history;
    attempt.newtonTrace = result.trace;
    attempt.bestNewtonSolution = result.bestSolution;
    attempt.hasBestNewtonSolution = result.hasBestSolution;
    attempt.bestNewtonIteration = result.bestIteration;
    attempt.bestNewtonResidualNorm = result.bestResidualNorm;
    attempt.bestNewtonContactMajorityQfDrop =
        result.bestContactMajorityQfDrop;
    attempt.initialResidualNorm = result.initialResidualNorm;
    attempt.finalResidualNorm = result.finalResidualNorm;
    attempt.newtonConvergenceReason = result.convergenceReason;
    attempt.finalBlockResiduals = result.finalBlockNorms;
}

static void recordCoupledDiagnostics(SolvePointAttempt& attempt, const NewtonResult& result)
{
    recordNewtonDiagnostics(attempt, result);
    attempt.carrierRowViolations = static_cast<int>(
        result.finalCarrierRowConvergence.violations.size());
    attempt.carrierRowMaxRatio = result.finalCarrierRowConvergence.maxRatio;
    attempt.globalContinuityClosure = result.finalGlobalContinuityClosure;
    attempt.carrierRowRecoveryAttempted = result.carrierRowRecovery.attempted;
    attempt.carrierRowRecoveryElectronRows = result.carrierRowRecovery.electronRowsUpdated;
    attempt.carrierRowRecoveryHoleRows = result.carrierRowRecovery.holeRowsUpdated;
    attempt.carrierRowRecoveryDensityPasses = result.carrierRowRecovery.densityPasses;
    attempt.carrierRowRecoveryCycles = result.carrierRowRecovery.cyclesAttempted;
    attempt.carrierRowRecoveryMaxDensityRelativeChange = result.carrierRowRecovery.maxDensityRelativeChange;
    attempt.carrierRowRecoveryMaxPsiDelta_V = result.carrierRowRecovery.maxPsiDelta_V;
    attempt.carrierRowRecoveryMaxDensityRatio = result.carrierRowRecovery.maxCarrierDensityRatio;
}

SolvePointAttempt SweepPointSolver::resumeAccepted(const DDSolution& state)
{
    return solveDevicePoint(sweep.start, &state, false, std::nullopt, false, true);
}

SolvePointAttempt SweepPointSolver::solveDevicePoint(
    Real voltage, const DDSolution* initial, bool allowContactCurrentQfFloorCapture,
    std::optional<Real> fixedCurrentVoltage, bool stabilizePredictor, bool resume)
{
    ScopedPerformanceTimer timer("dc.solve_point");
    incrementPerformanceCounter("dc.solve_point_calls");
    auto biases = biasesAt(voltage, fixedCurrentVoltage);
    try {
        bool solverConverged = false;
        DDSolution sol;
        SolvePointAttempt attempt;
        attempt.fixedCurrentVoltage = fixedCurrentVoltage;
        attempt.attemptId = nextNonlinearAttemptId++;
        attempt.initialStateHash =
            initial != nullptr ? ddSolutionStateHash(*initial)
                               : std::string("solver_default");
        if (initial != nullptr &&
            !sweep.diagnostics.newtonHistory.rejectedStateDirectory.empty()) {
            attempt.initialSolution = *initial;
            attempt.hasInitialSolution = true;
        }
        if ((sweep.diagnostics.contactCurrentQfFloor.enabled ||
             sweep.diagnostics.terminalCurrentMethodCompare.enabled) &&
            allowContactCurrentQfFloorCapture &&
            initial != nullptr) {
            attempt.contactCurrentOverrides = buildContactCurrentQfFloorOverrides(
                mesh, *initial, contactCurrentQfFloorContacts);
        }
        if (resume || solverMethod == SolverMethod::FrozenState) {
            if (initial == nullptr) {
                throw std::invalid_argument(
                    "DCSweep: frozen_state replay requires an initial state at every point.");
            }
            sol = *initial;
            sol.converged = true;
            sol.iters = 0;
            solverConverged = true;
            attempt.solverMethod = resume ? "newton" : "frozen_state";
            attempt.gummelIterations = 0;
            attempt.newtonIterations = 0;
            attempt.handoffStage = resume ? "accepted_secant" : "diagnostic_state_replay";
            attempt.newtonConvergenceReason = resume ? "accepted_endpoint" : "frozen_state_no_solve";
        } else if (solverMethod == SolverMethod::Newton) {
            // Keep the shared solver configuration untouched for same-voltage retries.
            std::optional<NewtonConfig> predictedConfig;
            if (stabilizePredictor && initial) {
                using Policy = derivative_recovery::PredictorPolicy;
                predictedConfig.emplace(newton);
                const auto contact = contactSpecs.find(sweep.contact);
                predictedConfig->predictorPolicy =
                    contact != contactSpecs.end() && contact->second.type == ContactType::MetalGate
                    ? Policy::FreezeFirstAndRetryOnStall : Policy::RetryOnStall;
            }
            NewtonResult result = initial != nullptr
                ? runNewton(mesh, matdb, doping, biases, *initial, predictedConfig ? *predictedConfig : newton,
                            fixedChargeSpecs, sheetChargeSpecs, contactSpecs)
                : runNewton(mesh, matdb, doping, biases, newton,
                            fixedChargeSpecs, sheetChargeSpecs, contactSpecs);
            solverConverged = result.converged;
            attempt.solverMethod = "newton";
            attempt.gummelIterations = 0;
            attempt.newtonIterations = result.iters;
            attempt.handoffStage = solverConverged ? "newton" : "newton_failed";
            recordCoupledDiagnostics(attempt, result);
            if (!solverConverged) {
                attempt.failureReason = result.failureDiagnostics.failureReason.empty()
                    ? "newton_non_convergence"
                    : result.failureDiagnostics.failureReason;
            }
            sol = std::move(result.solution);
        } else if (solverMethod == SolverMethod::PoissonOnly) {
            // Sentaurus ABA initializes with a coupled equilibrium solve,
            // then advances bias with only the nonlinear Poisson equation.
            NewtonResult result;
            if (singlePointPoisson && voltage == sweep.start && !fixedCurrentVoltage) {
                result = std::move(*singlePointPoisson);
                singlePointPoisson.reset();
            } else {
                result = initial != nullptr
                    ? runNewtonPoissonOnly(mesh, matdb, doping, biases, *initial, newton,
                        fixedChargeSpecs, sheetChargeSpecs, contactSpecs)
                    : runNewton(mesh, matdb, doping, biases, newton,
                        fixedChargeSpecs, sheetChargeSpecs, contactSpecs);
            }
            solverConverged = result.converged;
            attempt.solverMethod = "poisson_only";
            attempt.gummelIterations = 0;
            attempt.newtonIterations = result.iters;
            attempt.handoffStage = initial == nullptr
                ? (solverConverged ? "poisson_only_initial_coupled"
                                   : "poisson_only_initial_coupled_failed")
                : (solverConverged ? "poisson_only" : "poisson_only_failed");
            recordNewtonDiagnostics(attempt, result);
            if (!solverConverged) {
                attempt.failureReason = result.failureDiagnostics.failureReason.empty()
                    ? "poisson_only_non_convergence"
                    : result.failureDiagnostics.failureReason;
            }
            sol = std::move(result.solution);
        } else if (solverMethod == SolverMethod::GummelNewton) {
            attempt.solverMethod = "gummel_newton";

            NewtonConfig handoffNewton = newton;
            handoffNewton.warmStart = true;
            if (hybrid.newtonMaxIter >= 0)
                handoffNewton.maxIter = hybrid.newtonMaxIter;
            if (handoffNewton.carrierRowConvergence.mode == "enforce" &&
                handoffNewton.maxIter < handoffNewton.carrierRowConvergence.minEnforceMaxIter) {
                handoffNewton.maxIter = handoffNewton.carrierRowConvergence.minEnforceMaxIter;
            }

            DDSolution gummelInitial;
            DDSolutionValidationResult gummelValidation;
            NewtonResult result;
            if (hybrid.gummelMaxIter == 0) {
                attempt.gummelIterations = 0;
                result = initial != nullptr
                    ? runNewton(mesh, matdb, doping, biases, *initial,
                                handoffNewton, fixedChargeSpecs, sheetChargeSpecs,
                                contactSpecs)
                    : runNewton(mesh, matdb, doping, biases,
                                handoffNewton, fixedChargeSpecs, sheetChargeSpecs,
                                contactSpecs);
                recordCoupledDiagnostics(attempt, result);
            } else {
                GummelConfig initializerGummel = gummel;
                if (hybrid.gummelMaxIter >= 0)
                    initializerGummel.maxIter = hybrid.gummelMaxIter;
                gummelInitial = initial != nullptr
                    ? runGummel(mesh, matdb, doping, biases, contactSpecs, initializerGummel, *initial,
                                fixedChargeSpecs, sheetChargeSpecs)
                    : runGummel(mesh, matdb, doping, biases, contactSpecs, initializerGummel,
                                fixedChargeSpecs, sheetChargeSpecs);
                attempt.gummelIterations = gummelInitial.iters;

                if (!gummelInitial.converged && hybrid.requireGummelConvergence) {
                    attempt.ok = false;
                    attempt.solution = std::move(gummelInitial);
                    attempt.handoffStage = "gummel_failed";
                    attempt.failureReason = "gummel_non_convergence";
                    return attempt;
                }

                gummelValidation = validateDDSolution(
                    gummelInitial, mesh, transportContactBiases(biases),
                    validationOptions);
                if (!gummelValidation.valid) {
                    attempt.ok = false;
                    attempt.solution = std::move(gummelInitial);
                    attempt.handoffStage = "gummel_validation_failed";
                    attempt.failureReason = "gummel_validation_failed";
                    attempt.validationDiagnostics = gummelValidation.diagnosticsString();
                    return attempt;
                }

                result = runNewton(mesh, matdb, doping, biases, gummelInitial,
                                   handoffNewton, fixedChargeSpecs, sheetChargeSpecs,
                                   contactSpecs);
                recordCoupledDiagnostics(attempt, result);
                const bool acceptedNewton =
                    result.converged && !(hybrid.newtonMaxIter == 0 && result.iters == 0);
                if (!acceptedNewton && hybrid.fallbackToGummelOnNewtonFailure) {
                    if (!gummelInitial.converged) {
                        attempt.ok = false;
                        attempt.solution = std::move(gummelInitial);
                        attempt.newtonIterations = result.iters;
                        attempt.handoffStage = "gummel_fallback_rejected";
                        attempt.failureReason = "gummel_non_convergence";
                        attempt.validationDiagnostics =
                            gummelValidation.diagnosticsString();
                        return attempt;
                    }
                    attempt.ok = true;
                    attempt.solution = std::move(gummelInitial);
                    attempt.newtonIterations = result.iters;
                    attempt.handoffStage = "gummel_fallback";
                    attempt.validationDiagnostics = gummelValidation.diagnosticsString();
                    return attempt;
                }
            }
            solverConverged =
                result.converged && !(hybrid.newtonMaxIter == 0 && result.iters == 0);
            attempt.newtonIterations = result.iters;
            attempt.handoffStage = solverConverged ? "newton" : "newton_failed";
            if (!solverConverged) {
                attempt.failureReason = result.failureDiagnostics.failureReason.empty()
                    ? "newton_non_convergence"
                    : result.failureDiagnostics.failureReason;
            }
            sol = std::move(result.solution);
        } else {
            sol = initial != nullptr
                ? runGummel(mesh, matdb, doping, biases, contactSpecs, gummel, *initial, fixedChargeSpecs, sheetChargeSpecs)
                : runGummel(mesh, matdb, doping, biases, contactSpecs, gummel, fixedChargeSpecs, sheetChargeSpecs);
            solverConverged = sol.converged;
            attempt.solverMethod = "gummel";
            attempt.gummelIterations = sol.iters;
            attempt.newtonIterations = 0;
            attempt.handoffStage = solverConverged ? "gummel" : "gummel_failed";
        }


        const DDSolutionValidationResult validation =
            validateDDSolution(
                sol, mesh, transportContactBiases(biases), validationOptions);
        attempt.ok = solverConverged && validation.valid;
        attempt.solution = std::move(sol);
        attempt.validationDiagnostics = validation.diagnosticsString();
        if (!solverConverged && attempt.failureReason.empty())
            attempt.failureReason = "non_convergence";
        else if (!validation.valid)
            attempt.failureReason = "validation_failed";
        return attempt;
    } catch (const std::exception& ex) {
        std::throw_with_nested(std::runtime_error(
            "DCSweep: solver threw at voltage " + formatReal(voltage) +
            " V: " + ex.what()));
    } catch (const LinearSystemSample::Complete&) {
        // A diagnostic stage replay deliberately stops before a Newton update.
        throw;
    } catch (...) {
        std::throw_with_nested(std::runtime_error(
            "DCSweep: solver threw an unknown exception at voltage " +
            formatReal(voltage) + " V."));
    }
}

SolvePointAttempt SweepPointSolver::solvePoint(
    Real voltage, const DDSolution* initial, bool allowContactCurrentQfFloorCapture, bool stabilizePredictor)
{
    if (sweep.fixedCurrentContact.empty()) {
        return solveDevicePoint(voltage, initial, allowContactCurrentQfFloorCapture, std::nullopt, stabilizePredictor);
    }

    // Eliminate the current-constrained terminal voltage with a scalar root.
    // Every device trial holds the swept terminal at its requested voltage.
    detail::MonotoneBoundaryRootConfig rootConfig;
    rootConfig.maxStep = 0.001;
    rootConfig.residualTolerance = std::max(1e-18, std::abs(sweep.fixedCurrent_A_per_um) * 1e-4);
    SolvePointAttempt trial;
    int deviceSolves = 0;
    int newtonIterations = 0;
    const auto solveTrial = [&](const DDSolution* seed, bool capture, Real terminalVoltage) {
        auto attempt = solveDevicePoint(voltage, seed, capture, terminalVoltage);
        ++deviceSolves;
        newtonIterations += attempt.newtonIterations;
        return attempt;
    };
    try {
        const auto root = detail::solveMonotoneBoundaryRoot(
            baseBiases.at(sweep.fixedCurrentContact), rootConfig, [&](Real terminalVoltage) {
                const DDSolution* seed = trial.ok ? &trial.solution : initial;
                auto candidate = solveTrial(seed, allowContactCurrentQfFloorCapture, terminalVoltage);
                if (!candidate.ok && trial.ok) {
                    // Retry a difficult current-root probe along the held
                    // terminal's voltage, with the same swept voltage.
                    const Real start = *trial.fixedCurrentVoltage;
                    const Real span = std::abs(terminalVoltage - start);
                    if (span > 1e-6) {
                        detail::DCSweepStepControlConfig steps;
                        steps.start = start;
                        steps.stop = terminalVoltage;
                        steps.step = terminalVoltage - start;
                        steps.initialStep = std::max<Real>(1e-6, 0.5 * span);
                        steps.minStep = 1e-6;
                        steps.maxStep = span;
                        steps.growthFactor = 1.5;
                        steps.shrinkFactor = 0.5;
                        steps.maxRetries = 12;
                        steps.stopOnFailure = true;
                        detail::runDCSweepStepControl(steps,
                            [&](Real intermediateVoltage, Real, int) {
                                candidate = solveTrial(&trial.solution, false, intermediateVoltage);
                                if (candidate.ok) {
                                    trial = std::move(candidate);
                                    return true;
                                }
                                return false;
                            }, [](const auto&) {});
                        if (std::abs(*trial.fixedCurrentVoltage - terminalVoltage) <= 1e-12) {
                            candidate = std::move(trial);
                        }
                    }
                }
                trial = std::move(candidate);
                if (!trial.ok) {
                    throw std::runtime_error("device trial at " + formatReal(terminalVoltage)
                                             + " V failed: " + trial.failureReason);
                }
                const auto measured = contactCurrent.compute(trial.solution, sweep.fixedCurrentContact);
                return currentPerInternalDepthToAPerUm(sweep.scaling, measured.totalCurrent)
                    - sweep.fixedCurrent_A_per_um;
            });
        if (!root.converged || std::abs(root.residual) > rootConfig.residualTolerance) {
            throw std::runtime_error("current residual exceeds tolerance");
        }
    } catch (const std::runtime_error& error) {
        trial.ok = false;
        trial.failureReason = std::string("fixed_contact_current: ") + error.what();
    }
    trial.fixedCurrentDeviceSolves = deviceSolves;
    trial.fixedCurrentNewtonIterations = newtonIterations;
    return trial;
}

} // namespace vela::sweep_detail
