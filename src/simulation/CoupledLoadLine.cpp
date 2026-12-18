#include "vela/simulation/CoupledLoadLine.h"

namespace vela {

namespace {
// Only abandon an extrapolated seed if both the equation residual and the
// undamped population corrections have stopped improving. The sweep retries
// the same target from its last accepted solution with the normal tangent.
bool populationPredictorStalled(const CoupledLoadLineResult& result, int completed)
{
    if (completed < 12) return false;
    const auto& trace = result.trace;
    const auto populationStep = [&](int i) -> Real {
        const auto& dx = trace[i].rawStateUpdate;
        return dx.size() >= 3 ? dx.tail(2 * (dx.size() / 3)).cwiseAbs().maxCoeff() : 0.;
    };
    const Real first = populationStep(0);
    if (!(first > 0.)) return false;
    for (int j = 1; j <= 3; ++j)
        if (populationStep(completed - j) < first) return false;
    const auto minimumResidual = [&](int end) {
        Real best = trace[end].equationResidualNorm;
        for (int j = 1; j < 4; ++j)
            best = std::min(best, trace[end - j].equationResidualNorm);
        return best;
    };
    return minimumResidual(completed) >= 0.5 * minimumResidual(completed - 4);
}
} // namespace

CoupledLoadLineNewton::CoupledLoadLineNewton(ArclengthSystem system,
                      CurrentFunctional current,
                      CoupledLoadLineConfig config,
                      ArclengthScalarFunctional currentLinearization,
                      DensityUpdateErrorEvaluator updateErrorEvaluator,
                      CoupledLoadLineCallbacks callbacks)
    : system_(std::move(system))
    , current_(std::move(current))
    , config_(std::move(config))
    , currentLinearization_(std::move(currentLinearization))
    , updateErrorEvaluator_(std::move(updateErrorEvaluator))
    , callbacks_(std::move(callbacks))
{
    validateDensityUpdateConvergence(config_.updateConvergence);
    if (config_.bankRose.enabled &&
        (!system_.makeTrial || !system_.equationNorm || system_.automaticDerivativeRecovery ||
         system_.postProtectionDerivativeRecovery || config_.voltageCoefficient != 1.0 ||
         config_.lineSearchMode != "full_step" || config_.dampingFactor != 1.0))
        throw std::invalid_argument("Population Bank-Rose requires the fixed-voltage trial policy");
    if (config_.extendedPrecisionFallback &&
        (config_.linearSolver != "direct_bordered" ||
         std::numeric_limits<long double>::digits <= std::numeric_limits<Real>::digits))
        throw std::invalid_argument("extended precision fallback requires direct_bordered and wider long double");
    if(config_.minimumOriginalCorrections<0 || config_.minimumOriginalCorrections>8 ||
       (config_.minimumOriginalCorrections>0 && config_.linearSolver!="direct_bordered"))
        throw std::invalid_argument("minimum original corrections require direct_bordered and a count in [0,8]");
    if(system_.postProtectionDerivativeRecovery &&
       (system_.automaticDerivativeRecovery || !system_.protectedJacobian ||
        !system_.protectedJacobianInColumns || !system_.makeTrial ||
        config_.linearSolver!="direct_bordered"))
        throw std::invalid_argument("post-protection derivatives require population direct_bordered and cannot use automatic recovery");
    if(system_.automaticDerivativeRecovery && (!system_.bootstrapJacobian ||
        config_.linearSolver!="direct_bordered" || config_.lineSearchMode!="full_step"))
        throw std::invalid_argument("automatic derivative recovery requires bootstrap Jacobian, direct_bordered and full_step");
    if (config_.updateConvergence.mode != "off" && !updateErrorEvaluator_)
        throw std::invalid_argument("coupled update convergence requires a density evaluator");
    if (!system_.residual || !system_.parameterDerivative ||
        !system_.solveJacobian || !current_) {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: residual, parameter derivative, Jacobian "
            "solve, and current callbacks are required.");
    }
    if (config_.maxIterations <= 0 || config_.maxLineSearchSteps < 0 ||
        config_.diagnosticMinUpdates < 0 || config_.diagnosticMinUpdates > 3 ||
        config_.diagnosticMinUpdates > config_.maxIterations) {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: iteration limits are invalid.");
    }
    if (config_.directRefinementSteps < 0 || config_.directRefinementSteps > 8 ||
        (config_.directRefinementSteps > 0 &&
         config_.linearSolver != "direct_bordered" &&
         config_.linearSolver != "direct_bordered_qr")) {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: directRefinementSteps requires an explicit "
            "direct solver and a count in [0,8].");
    }
    requirePositive(config_.equationTolerance, "equationTolerance");
    requirePositive(config_.loadLineTolerance_V, "loadLineTolerance_V");
    requirePositive(config_.currentDirectionalStep, "currentDirectionalStep");
    requirePositive(config_.dampingFactor, "dampingFactor");
    requirePositive(config_.maxVoltageUpdate_V, "maxVoltageUpdate_V");
    if (!std::isfinite(config_.voltageCoefficient)) {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: voltageCoefficient must be finite.");
    }
    if (config_.dampingFactor > 1.0) {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: dampingFactor must not exceed 1.");
    }
    if (config_.lineSearchMode != "merit" &&
        config_.lineSearchMode != "full_step" &&
        config_.lineSearchMode != "report_only" &&
        config_.lineSearchMode != "residual_filter") {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: lineSearchMode must be 'merit' or "
            "'residual_filter', 'full_step', or 'report_only'.");
    }
    if (config_.linearSolver != "schur" &&
        config_.linearSolver != "direct_bordered" &&
        config_.linearSolver != "direct_bordered_qr" &&
        config_.linearSolver != "auto") {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: linearSolver must be 'schur', "
            "'direct_bordered', 'direct_bordered_qr', or 'auto'.");
    }
    if ((config_.linearSolver == "direct_bordered" ||
         config_.linearSolver == "direct_bordered_qr") &&
        (!system_.jacobian || !currentLinearization_.linearize)) {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: direct_bordered requires direct Jacobian "
            "assembly and current-linearization callbacks.");
    }
    requirePositive(config_.filterGamma, "filterGamma");
    requirePositive(config_.filterEnvelopeFactor, "filterEnvelopeFactor");
    if (config_.filterGamma >= 1.0 || config_.filterEnvelopeFactor < 1.0) {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: residual-filter controls are invalid.");
    }
    if (config_.inexactDeviceForcingEnabled &&
        (!(config_.inexactDeviceToleranceMax >= config_.equationTolerance) ||
         !std::isfinite(config_.inexactDeviceToleranceMax) ||
         !(config_.inexactLoadActivationRatio > 0.0) ||
         !std::isfinite(config_.inexactLoadActivationRatio))) {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: inexact device-forcing controls are invalid.");
    }
}

CoupledLoadLineResult CoupledLoadLineNewton::solve(const ArclengthState& initial,
                            Real outerVoltage_V,
                            Real resistance_ohm_um,
                            const derivative_recovery::DerivativeSwitch* initialHistory,
                            const std::function<void(int, const ArclengthState&)>&
                                acceptedUpdateObserver,
                            const std::function<void(const CoupledLoadLineTrial&,
                                const ArclengthState&)>& trialObserver) const
{
    if (initial.x.size() <= 0 || !initial.x.allFinite() ||
        !std::isfinite(initial.lambda)) {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: initial state must be finite and non-empty.");
    }
    if (!(resistance_ohm_um > 0.0) || !std::isfinite(resistance_ohm_um) ||
        !std::isfinite(outerVoltage_V)) {
        throw std::invalid_argument(
            "CoupledLoadLineNewton: outer voltage and resistance are invalid.");
    }
    if (config_.bankRose.enabled && initial.lambda != outerVoltage_V)
        throw std::invalid_argument("Population Bank-Rose requires an initial state at the target voltage");

    CoupledLoadLineResult result;
    result.state = initial;
    if(initialHistory && !system_.automaticDerivativeRecovery)
        throw std::invalid_argument("derivative history requires automatic recovery");
    result.derivativeHistory.emplace(initialHistory ? *initialHistory :
        derivative_recovery::DerivativeSwitch{});
    auto& recovery=*result.derivativeHistory;
    Real anchoredEquationEnvelopeScale =
        std::numeric_limits<Real>::quiet_NaN();
    Real anchoredLoadEnvelopeScale =
        std::numeric_limits<Real>::quiet_NaN();
    bool repeatIteration = false;
    derivative_recovery::PostProtectionRecovery postProtection(system_.postProtectionDerivativeRecovery);
    BankRoseDamping bankRose(config_.bankRose);
    std::optional<std::unique_ptr<LinearSolver>> retainedPardiso;
    const char* reuseAnalysis=std::getenv("VELA_BVMETHODS_REUSE_BORDERED_ANALYSIS");
    if (config_.reuseBorderedAnalysis ||
        (config_.bvMethodsEftDefect && reuseAnalysis && std::string_view(reuseAnalysis)=="1"))
        retainedPardiso.emplace();
    for (int iter = 0; iter <= config_.maxIterations; iter += repeatIteration ? 0 : 1) {
        const bool observeAccepted = !repeatIteration;
        repeatIteration = false;
        if (observeAccepted && iter > 0 && acceptedUpdateObserver)
            acceptedUpdateObserver(iter, result.state);
        VectorXd f;
        Real current = std::numeric_limits<Real>::quiet_NaN();
        try {
            f = system_.residual(result.state.x, result.state.lambda);
            current = current_(result.state.x, result.state.lambda);
        } catch (const std::exception& error) {
            result.failureReason =
                std::string("residual evaluation failed: ") + error.what();
            return result;
        }
        result.equationResidualNorm = system_.equationNorm?system_.equationNorm(f):infinityNorm(f);
        Eigen::Index maxResidualIndex = -1;
        if (f.size() > 0)
            f.cwiseAbs().maxCoeff(&maxResidualIndex);
        result.directedCurrent_A_per_um = current;
        result.loadLineResidual_V = callbacks_.canonicalLoadResidual
            ? callbacks_.canonicalLoadResidual(result.state)
            : LoadLineResidual::evaluate(config_.voltageCoefficient, result.state.lambda,
                resistance_ohm_um, current, outerVoltage_V).voltage_V;
        result.effectiveEquationTolerance =
            coupledEffectiveEquationTolerance(
                config_, result.loadLineResidual_V);
        if (iter == 0) {
            anchoredEquationEnvelopeScale = std::max(
                Real{1.0}, result.equationResidualNorm /
                    result.effectiveEquationTolerance);
            anchoredLoadEnvelopeScale = std::max(
                Real{1.0}, std::abs(result.loadLineResidual_V) /
                    config_.loadLineTolerance_V);
        }
        result.merit = normalizedMerit(
            result.equationResidualNorm, result.loadLineResidual_V);
        result.iterations = iter;
        result.trace.push_back({
            iter,
            result.state.lambda,
            result.equationResidualNorm,
            maxResidualIndex,
            result.effectiveEquationTolerance,
            result.loadLineResidual_V,
            result.merit});
        if (!std::isfinite(result.merit)) {
            result.failureReason = "non-finite coupled residual";
            return result;
        }
        result.trace.back().updateError = result.updateError;
        result.trace.back().derivativeMode=system_.automaticDerivativeRecovery
            ?derivative_recovery::derivativeModeName(recovery.mode()):"full";
        result.trace.back().derivativeReason=system_.automaticDerivativeRecovery
            ?recovery.reason:"configured_full_derivatives";
        // The residual branch belongs to the complete bordered system.
        // A report-only *additional* load gate must not remove its only excitation.
        const bool residualConverged = result.equationResidualNorm <=
            result.effectiveEquationTolerance &&
            std::abs(result.loadLineResidual_V) <= config_.loadLineTolerance_V;
        const bool updateConverged = config_.updateConvergence.mode == "enforce" &&
            result.updateError.valid && result.updateError.rms < 1.;
        const bool joint=config_.updateConvergence.mode=="enforce_joint";
        const bool zeroAnchor=iter==0&&outerVoltage_V==0.&&initial.lambda==0.;
        const bool stopping=joint?residualConverged&&(zeroAnchor||
            (result.updateError.valid&&result.updateError.rms<1.)):(residualConverged||updateConverged);
        const bool loadAccepted = std::isfinite(result.loadLineResidual_V) &&
            (!config_.enforceLoadLineConvergence ||
             std::abs(result.loadLineResidual_V) <= config_.loadLineTolerance_V);
        if(iter >= config_.diagnosticMinUpdates && callbacks_.stoppingRule) {
            const auto reason=callbacks_.stoppingRule(result.state,f,result);
            if(!result.failureReason.empty())return result;
            if (!reason.empty() && loadAccepted) {
                result.converged = true;
                result.convergenceReason = reason;
                return result;
            }
        }
        if (iter >= config_.diagnosticMinUpdates && !callbacks_.stoppingRule && stopping && loadAccepted &&
            (!system_.convergenceSatisfied || system_.convergenceSatisfied(result.state.x,result.state.lambda))) {
            result.inexactConvergenceUsed =
                residualConverged && result.equationResidualNorm > config_.equationTolerance;
            result.converged = true;
            result.convergenceReason = joint?"coupled_residual_and_density_update":
                (residualConverged ? "coupled_residuals" : "coupled_density_update");
            return result;
        }
        if (iter == config_.maxIterations)
            break;

        using Policy = derivative_recovery::PredictorPolicy;
        if (system_.postProtectionDerivativeRecovery && config_.predictorPolicy != Policy::None &&
            populationPredictorStalled(result, iter)) {
            result.failureReason = "extrapolated population iteration stalled";
            return result;
        }
        const bool freezeFirst = iter == 0 && config_.predictorPolicy == Policy::FreezeFirstAndRetryOnStall;
        bool fullDerivative=system_.postProtectionDerivativeRecovery ? !freezeFirst && !postProtection.omitForLinearization() :
            (!system_.automaticDerivativeRecovery || recovery.requestFull(
                residualConverged && loadAccepted));
        result.trace.back().derivativeMode=system_.automaticDerivativeRecovery
            ?derivative_recovery::derivativeModeName(recovery.mode()):"full";
        result.trace.back().derivativeReason=system_.automaticDerivativeRecovery?recovery.reason:"configured_full_derivatives";
        if(system_.postProtectionDerivativeRecovery) {
            result.trace.back().derivativeMode = freezeFirst ? "predictor_omitted" :
                fullDerivative ? "full" : "post_protection_omitted";
            result.trace.back().derivativeReason = freezeFirst ? "extrapolated_gate_seed" :
                fullDerivative ? "full_entry_or_unprotected_writeback" : "previous_writeback_population_protected";
        }
        auto selectedJacobian=fullDerivative?system_.jacobian:
            (system_.postProtectionDerivativeRecovery?system_.protectedJacobian:system_.bootstrapJacobian);

        VectorXd fLambda;
        try {
            fLambda = system_.parameterDerivative(
                result.state.x, result.state.lambda);
        } catch (const std::exception& error) {
            result.failureReason =
                std::string("parameter derivative failed: ") + error.what();
            return result;
        }
        VectorXd deltaState;
        Real deltaVoltage = 0.0;
        bool updateSolved = false;
        const bool zeroDeviceResidual =
            config_.zeroConvergedDeviceResidual &&
            result.equationResidualNorm <=
                coupledLinearizedDeviceTolerance(
                    config_, result.loadLineResidual_V);
        result.trace.back().deviceResidualZeroed = zeroDeviceResidual;
        const VectorXd linearizedDeviceResidual =
            zeroDeviceResidual
            ? VectorXd::Zero(f.size())
            : f;
        const bool canSolveDirect = system_.jacobian &&
            currentLinearization_.linearize;
        if (config_.linearSolver == "direct_bordered" ||
            config_.linearSolver == "direct_bordered_qr" ||
            (config_.linearSolver == "auto" && canSolveDirect)) {
            updateSolved = solveDirectBorderedUpdate(
                result.state,
                linearizedDeviceResidual,
                fLambda, result.loadLineResidual_V,
                resistance_ohm_um, deltaState, deltaVoltage,
                result.failureReason,selectedJacobian,fullDerivative,retainedPardiso?&*retainedPardiso:nullptr,
                config_.reportModelQuality?&result.trace.back():nullptr);
            if (!updateSolved && system_.automaticDerivativeRecovery && !fullDerivative &&
                recovery.probeAfterBootstrapLinearFailure()) {
                auto& trace=result.trace.back();
                trace.bootstrapLinearFailureReason=result.failureReason.empty()
                    ? "bootstrap bordered Jacobian solve failed" : result.failureReason;
                // Retry without an update, predictor, limiter or outer-step change.
                fullDerivative=true;selectedJacobian=system_.jacobian;
                trace.derivativeMode=derivative_recovery::derivativeModeName(recovery.mode());
                trace.derivativeReason=recovery.reason;
                result.failureReason.clear();
                updateSolved=solveDirectBorderedUpdate(result.state,
                    linearizedDeviceResidual,fLambda,result.loadLineResidual_V,
                    resistance_ohm_um,deltaState,deltaVoltage,
                    result.failureReason,selectedJacobian,true,retainedPardiso?&*retainedPardiso:nullptr,
                    config_.reportModelQuality?&result.trace.back():nullptr);
                if(!updateSolved) {
                    result.failureReason="bootstrap linear solve failed: "+trace.bootstrapLinearFailureReason+
                        "; full Jacobian retry failed: "+result.failureReason;
                    return result;
                }
            }
            if (!updateSolved &&
                (config_.linearSolver == "direct_bordered" ||
                 config_.linearSolver == "direct_bordered_qr" ||
                 LinearSolver::selectedBackend() == "pardiso_mkl")) {
                if (result.failureReason.empty()) {
                    result.failureReason =
                        "direct bordered coupled Jacobian solve failed";
                }
                if(system_.automaticDerivativeRecovery && fullDerivative) {
                    recovery.fullCandidate({});result.failureReason.clear();continue;
                }
                return result;
            }
        }
        if (!updateSolved) {
            updateSolved = solveSchurUpdate(
                result.state, linearizedDeviceResidual, fLambda,
                result.loadLineResidual_V,
                resistance_ohm_um, deltaState, deltaVoltage,
                result.failureReason);
        }
        if (!updateSolved)
            return result;
        if(callbacks_.validatePhysicalDirection) {
            try {
                if(!callbacks_.validatePhysicalDirection(result.state,deltaState,deltaVoltage,
                    fullDerivative,result.trace.back(),result.failureReason))return result;
            } catch(const std::exception& e) {
                result.failureReason=std::string("physical direction audit failed: ")+e.what();return result;
            }
        }
        if (!deltaState.allFinite() || !std::isfinite(deltaVoltage)) {
            result.failureReason = "non-finite coupled Newton update";
            return result;
        }
        SparseMatrixd auditJacobian;
        ArclengthScalarLinearization auditCurrent;
        bool hasAuditLinearization = false;
        if (config_.linearizationAuditEnabled && system_.jacobian &&
            currentLinearization_.linearize) {
            try {
                const SparseMatrixd jacobian =
                    selectedJacobian(result.state.x, result.state.lambda);
                const ArclengthScalarLinearization currentLinearization =
                    currentLinearization_.linearize(
                        result.state.x, result.state.lambda);
                auditJacobian = jacobian;
                auditCurrent = currentLinearization;
                hasAuditLinearization = true;
                result.trace.back().rawStateUpdate = deltaState;
                result.trace.back().rawPredictedDeviceResidual =
                    f + jacobian * deltaState + fLambda * deltaVoltage;
                // Evaluate the original, unscaled system in vela::ArithmeticReal.
                // This is a diagnostic, never an acceptance override.
                std::vector<vela::ArithmeticReal> sums(f.size()), denominators(f.size());
                for (Eigen::Index i = 0; i < f.size(); ++i) {
                    const vela::ArithmeticReal term = static_cast<vela::ArithmeticReal>(fLambda(i)) * deltaVoltage;
                    sums[i] = static_cast<vela::ArithmeticReal>(linearizedDeviceResidual(i)) + term;
                    denominators[i] = std::abs(static_cast<vela::ArithmeticReal>(linearizedDeviceResidual(i))) + std::abs(term);
                }
                for (int k = 0; k < jacobian.outerSize(); ++k)
                    for (SparseMatrixd::InnerIterator e(jacobian, k); e; ++e) {
                        const vela::ArithmeticReal term = static_cast<vela::ArithmeticReal>(e.value()) * deltaState(e.col());
                        sums[e.row()] += term;
                        denominators[e.row()] += std::abs(term);
                    }
                vela::ArithmeticReal error = 0;
                for (Eigen::Index i = 0; i < f.size(); ++i)
                    if (denominators[i] > 0)
                        error = std::max(error, std::abs(sums[i]) / denominators[i]);
                const vela::ArithmeticReal voltageTerm =
                    (static_cast<vela::ArithmeticReal>(config_.voltageCoefficient) +
                     static_cast<vela::ArithmeticReal>(resistance_ohm_um) * currentLinearization.parameterDerivative) * deltaVoltage;
                vela::ArithmeticReal loadSum = result.loadLineResidual_V + voltageTerm;
                vela::ArithmeticReal loadDenom = std::abs(static_cast<vela::ArithmeticReal>(result.loadLineResidual_V)) + std::abs(voltageTerm);
                for (Eigen::Index i = 0; i < deltaState.size(); ++i) {
                    const vela::ArithmeticReal term = static_cast<vela::ArithmeticReal>(resistance_ohm_um) *
                        currentLinearization.stateDerivative(i) * deltaState(i);
                    loadSum += term;
                    loadDenom += std::abs(term);
                }
                if (loadDenom > 0) error = std::max(error, std::abs(loadSum) / loadDenom);
                result.trace.back().componentwiseBackwardError = static_cast<Real>(error);
                const VectorXd deviceLinearizationResidual =
                    jacobian * deltaState + fLambda * deltaVoltage +
                    linearizedDeviceResidual;
                const VectorXd analyticDeviceJvp =
                    jacobian * deltaState + fLambda * deltaVoltage;
                const Real directionMagnitude = std::max(
                    infinityNorm(deltaState), std::abs(deltaVoltage));
                VectorXd finiteDifferenceDeviceJvp =
                    VectorXd::Zero(analyticDeviceJvp.size());
                if (directionMagnitude > 0.0) {
                    const Real epsilon =
                        config_.currentDirectionalStep / directionMagnitude;
                    const VectorXd fPlus = system_.residual(
                        result.state.x + epsilon * deltaState,
                        result.state.lambda + epsilon * deltaVoltage);
                    const VectorXd fMinus = system_.residual(
                        result.state.x - epsilon * deltaState,
                        result.state.lambda - epsilon * deltaVoltage);
                    finiteDifferenceDeviceJvp =
                        (fPlus - fMinus) / (2.0 * epsilon);
                }
                const Real analyticCurrentDirectional =
                    currentLinearization.stateDerivative.dot(deltaState) +
                    currentLinearization.parameterDerivative * deltaVoltage;
                const Real finiteDifferenceCurrentDirectional =
                    directionalCurrentDerivative(
                        result.state, deltaState, deltaVoltage);
                result.trace.back().deviceLinearizationResidualNorm =
                    infinityNorm(deviceLinearizationResidual);
                result.trace.back().circuitLinearizationResidual =
                    result.loadLineResidual_V +
                    config_.voltageCoefficient * deltaVoltage +
                    resistance_ohm_um * analyticCurrentDirectional;
                result.trace.back().analyticCurrentDirectionalDerivative =
                    analyticCurrentDirectional;
                result.trace.back().finiteDifferenceCurrentDirectionalDerivative =
                    finiteDifferenceCurrentDirectional;
                result.trace.back().currentDirectionalRelativeError =
                    std::abs(
                        analyticCurrentDirectional -
                        finiteDifferenceCurrentDirectional) /
                    std::max(
                        {std::abs(analyticCurrentDirectional),
                         std::abs(finiteDifferenceCurrentDirectional),
                         Real{1.0e-30}});
                result.trace.back().deviceJvpAnalyticNorm =
                    infinityNorm(analyticDeviceJvp);
                result.trace.back().deviceJvpFiniteDifferenceNorm =
                    infinityNorm(finiteDifferenceDeviceJvp);
                result.trace.back().deviceJvpErrorNorm = infinityNorm(
                    analyticDeviceJvp - finiteDifferenceDeviceJvp);
                const VectorXd deviceJvpError =
                    analyticDeviceJvp - finiteDifferenceDeviceJvp;
                Eigen::Index deviceJvpErrorIndex = -1;
                if (deviceJvpError.size() > 0)
                    deviceJvpError.cwiseAbs().maxCoeff(
                        &deviceJvpErrorIndex);
                result.trace.back().deviceJvpErrorIndex =
                    deviceJvpErrorIndex;
                if (deviceJvpErrorIndex >= 0) {
                    result.trace.back().deviceJvpAnalyticAtError =
                        analyticDeviceJvp(deviceJvpErrorIndex);
                    result.trace.back().deviceJvpFiniteDifferenceAtError =
                        finiteDifferenceDeviceJvp(deviceJvpErrorIndex);
                }
                result.trace.back().deviceJvpRelativeError =
                    result.trace.back().deviceJvpErrorNorm /
                    std::max(
                        {result.trace.back().deviceJvpAnalyticNorm,
                         result.trace.back().deviceJvpFiniteDifferenceNorm,
                         Real{1.0e-30}});
            } catch (const std::exception&) {
                // The audit is diagnostic-only and must not change the
                // nonlinear solver's accept/reject behavior.
            }
        }
        Eigen::Index rawStateUpdateIndex = -1;
        result.trace.back().rawStateUpdateNorm =
            deltaState.cwiseAbs().maxCoeff(&rawStateUpdateIndex);
        result.trace.back().rawStateUpdateIndex = rawStateUpdateIndex;
        result.trace.back().rawVoltageUpdate_V = deltaVoltage;
        if(system_.makeTrial)result.trace.back().rawStateUpdate=deltaState;
        VectorXd rawMetricDirection;
        const Real rawMetricVoltageDirection = deltaVoltage;
        if (config_.updateConvergence.mode != "off") rawMetricDirection = deltaState;
        if (config_.applyVoltageUpdateLimit &&
            std::abs(deltaVoltage) > config_.maxVoltageUpdate_V) {
            const Real scale =
                config_.maxVoltageUpdate_V / std::abs(deltaVoltage);
            deltaState *= scale;
            deltaVoltage *= scale;
        }
        if (config_.applyDeviceUpdateLimit && system_.limitUpdate)
            system_.limitUpdate(result.state.x, deltaState, deltaVoltage);
        result.trace.back().limitedStateUpdateNorm = callbacks_.physicalStepNorm ? callbacks_.physicalStepNorm(deltaState) : infinityNorm(deltaState);
        result.trace.back().proposedVoltageUpdate_V = deltaVoltage;

        if (config_.bankRose.enabled) {
            ArclengthTrial candidate;
            auto search = bankRose.search(
                iter + 1, result.state.x, deltaState, f,
                [&](const VectorXd& x) { return system_.residual(x, candidate.state.lambda); },
                [&](const VectorXd&, const VectorXd&) {
                    return std::isfinite(candidate.state.lambda) &&
                        std::abs(candidate.state.lambda - outerVoltage_V) <= config_.loadLineTolerance_V;
                },
                system_.equationNorm,
                [&](const VectorXd&, const VectorXd&, Real alpha) {
                    candidate = system_.makeTrial(result.state, deltaState, deltaVoltage, alpha);
                    return candidate.state.x;
                },
                config_.recordBankRoseHistory);
            auto& trace = result.trace.back();
            trace.bankRoseAttempts = search.attempts;
            trace.bankRoseHistory = std::move(search.history);
            result.lineSearchAttempts += search.attempts;
            if (!search.accepted) {
                result.failureReason = search.failureReason;
                return result;
            }
            if (config_.updateConvergence.mode != "off") {
                try {
                    result.updateError = updateErrorEvaluator_(result.state.x, rawMetricDirection,
                        candidate.state.x, candidate.state.lambda, rawMetricVoltageDirection);
                } catch (const std::exception&) {
                    result.updateError = {};
                }
            }
            trace.acceptedAlpha = search.damping;
            trace.populationEffectiveAlpha = candidate.effectiveAlpha;
            trace.protectedElectrons = candidate.protectedElectrons;
            trace.protectedHoles = candidate.protectedHoles;
            result.state = std::move(candidate.state);
            postProtection.acceptWrite(trace.protectedElectrons > 0 || trace.protectedHoles > 0);
            continue;
        }

        bool accepted = false;
        const bool reportOnly = config_.lineSearchMode == "report_only";
        const bool fullStepMode = reportOnly || config_.lineSearchMode == "full_step";
        ArclengthState fullStep;
        VectorXd fullStepResidual;
        Real fullStepLoad = std::numeric_limits<Real>::quiet_NaN();
        bool fullStepValid = false;
        Real alpha = fullStepMode ? 1.0 : config_.dampingFactor;
        for (int lineSearch = 0;
             lineSearch <= config_.maxLineSearchSteps;
             ++lineSearch) {
            ++result.lineSearchAttempts;
            ArclengthState trial;
            trial.lambda = result.state.lambda + alpha * deltaVoltage;
            CoupledLoadLineTrial observation;
            bool evaluated = false;
            try {
                if(system_.makeTrial) {
                    const auto candidate=system_.makeTrial(result.state,deltaState,deltaVoltage,alpha);
                    trial=candidate.state;
                    result.trace.back().populationEffectiveAlpha=candidate.effectiveAlpha;
                    result.trace.back().protectedElectrons=candidate.protectedElectrons;
                    result.trace.back().protectedHoles=candidate.protectedHoles;
                }
                else {
                trial.x = system_.trialState
                    ? system_.trialState(result.state.x, deltaState, alpha)
                    : VectorXd(result.state.x + alpha * deltaState);
                }
                const VectorXd trialF =
                    system_.residual(trial.x, trial.lambda);
                const Real trialCurrent = current_(trial.x, trial.lambda);
                const Real trialLoadResidual = callbacks_.canonicalLoadResidual
                    ? callbacks_.canonicalLoadResidual(trial)
                    : LoadLineResidual::evaluate(config_.voltageCoefficient,trial.lambda,
                        resistance_ohm_um,trialCurrent,outerVoltage_V).voltage_V;
                const Real trialEquationResidual = system_.equationNorm?system_.equationNorm(trialF):infinityNorm(trialF);
                const Real trialMerit = normalizedMerit(trialEquationResidual, trialLoadResidual);
                if (fullStepMode && lineSearch == 0) {
                    result.trace.back().fullStepMerit = trialMerit;
                    fullStepResidual = trialF;
                    fullStepLoad = trialLoadResidual;
                    fullStepValid = trial.x.allFinite() &&
                        std::isfinite(trial.lambda) && trialF.allFinite() &&
                        std::isfinite(trialMerit);
                    if (!fullStepValid) break;
                    fullStep = trial;
                }
                if (trialMerit < result.trace.back().bestTrialMerit) {
                    Eigen::Index trialResidualIndex = -1;
                    if (trialF.size() > 0)
                        trialF.cwiseAbs().maxCoeff(&trialResidualIndex);
                    result.trace.back().bestTrialMerit = trialMerit;
                    result.trace.back().bestTrialEquationResidualNorm =
                        trialEquationResidual;
                    result.trace.back().bestTrialEquationResidualIndex =
                        trialResidualIndex;
                    result.trace.back().bestTrialLoadLineResidual_V =
                        trialLoadResidual;
                }
                const bool filterAccepted =
                    config_.lineSearchMode == "residual_filter" &&
                    residualFilterAccepts(
                        result.equationResidualNorm,
                        result.loadLineResidual_V,
                        trialEquationResidual,
                        trialLoadResidual,
                        alpha,
                        anchoredEquationEnvelopeScale,
                        anchoredLoadEnvelopeScale);
                const bool acceptedByPolicy =
                    config_.lineSearchMode == "residual_filter"
                    ? filterAccepted
                    : trialMerit < result.merit;
                observation.iteration = iter;
                observation.lineSearch = lineSearch;
                observation.alpha = alpha;
                observation.equationResidual = trialEquationResidual;
                if (trialF.size() > 0)
                    trialF.cwiseAbs().maxCoeff(&observation.equationResidualIndex);
                observation.loadResidual_V = trialLoadResidual;
                observation.merit = trialMerit;
                observation.accepted = std::isfinite(trialMerit) && acceptedByPolicy;
                evaluated = true;
                if (hasAuditLinearization) {
                    try {
                        CoupledLoadLineResult::IterationTrace::TrialAudit audit;
                        audit.alpha = alpha;
                        audit.accepted = std::isfinite(trialMerit) &&
                            (fullStepMode ? lineSearch == 0 : acceptedByPolicy);
                        audit.appliedStateUpdate = trial.x - result.state.x;
                        audit.appliedVoltageUpdate_V = trial.lambda - result.state.lambda;
                        audit.predictedDeviceResidual = f + auditJacobian * audit.appliedStateUpdate +
                            fLambda * audit.appliedVoltageUpdate_V;
                        audit.actualDeviceResidual = trialF;
                        audit.predictedLoadResidual_V = result.loadLineResidual_V +
                            config_.voltageCoefficient * audit.appliedVoltageUpdate_V + resistance_ohm_um *
                            (auditCurrent.stateDerivative.dot(audit.appliedStateUpdate) +
                             auditCurrent.parameterDerivative * audit.appliedVoltageUpdate_V);
                        audit.actualLoadResidual_V = trialLoadResidual;
                        result.trace.back().trials.push_back(std::move(audit));
                    } catch (const std::exception&) {
                        // Audit allocation must not reject a valid trial.
                    }
                }
                if (observation.accepted)
                    result.trace.back().reportedAlpha = alpha;
            } catch (const std::exception&) {
                if (fullStepMode && lineSearch == 0) break;
                // Backtracking will try a smaller finite state.
            }
            // Do not swallow observer/export errors as numerical rejections.
            if (evaluated && trialObserver) trialObserver(observation, trial);
            if (evaluated && fullStepMode &&
                (observation.accepted || !reportOnly)) break;
            if (evaluated && observation.accepted) {
                if (config_.updateConvergence.mode != "off") {
                    try {
                        result.updateError = updateErrorEvaluator_(result.state.x,
                            rawMetricDirection, trial.x, trial.lambda, rawMetricVoltageDirection);
                    } catch (const std::exception&) {
                        // Invalid reports never authorize update-based convergence.
                        result.updateError = {};
                    }
                }
                result.state = std::move(trial);
                result.trace.back().acceptedAlpha = alpha;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if (fullStepMode && fullStepValid) {
            // Evaluate once, against the actual protected candidate. A rejected
            // candidate report is diagnostic only and never authorizes stopping.
            DensityUpdateError candidateError;
            if(config_.updateConvergence.mode!="off") {
                try { candidateError=updateErrorEvaluator_(result.state.x,
                    rawMetricDirection,fullStep.x,fullStep.lambda,rawMetricVoltageDirection); }
                catch(const std::exception&) { candidateError={}; }
            }
            result.trace.back().candidateUpdateError=candidateError;
            if(config_.reportModelQuality) {
                // Independent observation; diagnostic failure cannot reject or apply a step.
                auto& trace=result.trace.back();
                try {
                    const auto observation=protectedBootstrapObservation(result.state,fullStep,f,fLambda,
                        result.loadLineResidual_V,fullStepResidual,fullStepLoad,resistance_ohm_um,
                        selectedJacobian,fullDerivative);
                    const auto quality=derivative_recovery::derivativeQuality(observation,.1);
                    trace.modelReportBefore=observation.before;
                    trace.modelReportPredicted=observation.modelAfter;
                    trace.modelReportActual=observation.after;
                    trace.modelReportValid=observation.valid;
                    trace.modelReportReliable=quality.reliable;
                    if(quality.reliable)trace.modelReportRatio=quality.ratio;
                } catch(const std::exception&) { /* report unavailable, numerical policy unchanged */ }
            }
            if(system_.automaticDerivativeRecovery && !fullDerivative && config_.bootstrapModelGuardEnabled) {
                auto& trace=result.trace.back();
                bool needsReview=true;
                try {
                    const auto observation=protectedBootstrapObservation(result.state,fullStep,f,fLambda,
                        result.loadLineResidual_V,fullStepResidual,fullStepLoad,resistance_ohm_um,selectedJacobian);
                    trace.bootstrapModelBefore=observation.before;
                    trace.bootstrapModelAfter=observation.modelAfter;
                    trace.candidateResidualNorm=system_.equationNorm?system_.equationNorm(fullStepResidual):infinityNorm(fullStepResidual);
                    trace.candidateLoadResidual_V=fullStepLoad;
                    const auto quality=derivative_recovery::derivativeQuality(observation,.1);
                    if(quality.reliable)trace.candidateModelRatio=quality.ratio;
                    // An already feasible residual must still pass the original RMS gate.
                    // Else a non-decreasing/noise-level prediction needs a same-state full probe.
                    needsReview=!observation.physicalGates && !quality.reliable;
                    if(needsReview)trace.bootstrapModelFailureReason="protected_bootstrap_prediction_not_decreasing";
                } catch(const std::exception& error) {
                    trace.bootstrapModelFailureReason=std::string("bootstrap_model_evaluation_failed: ")+error.what();
                }
                if(needsReview) {
                    trace.candidateRejectedByRecovery=true;result.updateError={};
                    if(recovery.probeAfterBootstrapModelFailure()) {
                        trace.bootstrapModelRetry=true;trace.derivativeReason=recovery.reason;
                        repeatIteration=true;continue;
                    }
                    result.failureReason="protected bootstrap prediction did not decrease after same-state full review";
                    return result;
                }
            }
            if(system_.automaticDerivativeRecovery && fullDerivative) {
                const auto coordinates=linearizationCoordinates(result.state);
                const bool relative=(coordinates.array()!=1.).any();
                const auto j=relative?system_.jacobianInColumns(result.state.x,result.state.lambda,coordinates.head(result.state.x.size())):
                    selectedJacobian(result.state.x,result.state.lambda);
                const auto port=relative?currentLinearization_.linearizeInColumns(result.state.x,result.state.lambda,coordinates.head(result.state.x.size())):
                    currentLinearization_.linearize(result.state.x,result.state.lambda);
                const VectorXd applied=(fullStep.x-result.state.x).cwiseQuotient(coordinates.head(result.state.x.size()));
                const Real dv=fullStep.lambda-result.state.lambda;
                const VectorXd model=f+j*applied+fLambda*dv;
                const VectorXd actual=system_.residual(fullStep.x,fullStep.lambda);
                const Real actualLoad=callbacks_.canonicalLoadResidual ? callbacks_.canonicalLoadResidual(fullStep) :
                    LoadLineResidual::evaluate(config_.voltageCoefficient,fullStep.lambda,resistance_ohm_um,
                        current_(fullStep.x,fullStep.lambda),outerVoltage_V).voltage_V;
                const Real modelLoad=result.loadLineResidual_V+config_.voltageCoefficient*dv+
                    resistance_ohm_um*(port.stateDerivative.dot(applied)+port.parameterDerivative*dv);
                const auto phi=[&](const VectorXd& r,Real load) {
                    return .5*(r.squaredNorm()/(config_.equationTolerance*config_.equationTolerance)+
                        std::pow(load/config_.loadLineTolerance_V,2));
                };
                derivative_recovery::DerivativeObservation observation;
                observation.valid=actual.allFinite()&&std::isfinite(actualLoad);
                observation.physicalGates=infinityNorm(actual)<=coupledEffectiveEquationTolerance(config_,actualLoad) &&
                    std::isfinite(actualLoad) &&
                        std::abs(actualLoad)<=config_.loadLineTolerance_V &&
                    (!system_.convergenceSatisfied||system_.convergenceSatisfied(fullStep.x,fullStep.lambda));
                observation.before=phi(f,result.loadLineResidual_V);
                observation.after=phi(actual,actualLoad);observation.modelAfter=phi(model,modelLoad);
                result.trace.back().candidateResidualNorm=system_.equationNorm?system_.equationNorm(actual):infinityNorm(actual);
                result.trace.back().candidateLoadResidual_V=actualLoad;
                result.trace.back().candidateModelRatio=derivative_recovery::derivativeQuality(observation,.1).ratio;
                if(!recovery.fullCandidate(observation)) {
                    result.trace.back().candidateRejectedByRecovery=true;
                    result.trace.back().derivativeReason=recovery.reason;result.updateError={};continue;
                }
            }
            result.updateError=candidateError;
            result.state = std::move(fullStep);
            result.trace.back().acceptedAlpha = 1.0;
            accepted = true;
            if(system_.automaticDerivativeRecovery && !fullDerivative)recovery.bootstrapApplied();
        }
        if (!accepted) {
            if(system_.automaticDerivativeRecovery && fullDerivative) {
                recovery.fullCandidate({});result.updateError={};continue;
            }
            const auto& trace = result.trace.back();
            result.failureReason =
                std::string(fullStepMode ? "coupled full step invalid; proposed_delta_inner_V=" :
                "coupled line search rejected update; proposed_delta_inner_V=") +
                diagnosticReal(trace.proposedVoltageUpdate_V) +
                "; best_trial_equation_residual=" +
                diagnosticReal(trace.bestTrialEquationResidualNorm) +
                "; best_trial_equation_residual_index=" +
                std::to_string(trace.bestTrialEquationResidualIndex) +
                "; best_trial_load_residual_V=" +
                diagnosticReal(trace.bestTrialLoadLineResidual_V) +
                "; best_trial_merit=" +
                diagnosticReal(trace.bestTrialMerit) +
                "; raw_state_update_inf=" +
                diagnosticReal(trace.rawStateUpdateNorm) +
                "; raw_state_update_index=" +
                std::to_string(trace.rawStateUpdateIndex) +
                "; raw_delta_inner_V=" +
                diagnosticReal(trace.rawVoltageUpdate_V) +
                "; limited_state_update_inf=" +
                diagnosticReal(trace.limitedStateUpdateNorm);
            return result;
        }
        // A rejected candidate must not change the next linearization.
        // Only the accepted trial's actual protected writeback controls it,
        // including when the caller explicitly uses a line search.
        postProtection.acceptWrite(
            result.trace.back().protectedElectrons > 0 || result.trace.back().protectedHoles > 0);
        if(system_.automaticDerivativeRecovery)recovery.stateAdvanced();
    }
    result.failureReason = "coupled Newton iteration budget exhausted";
    return result;
}

} // namespace vela
