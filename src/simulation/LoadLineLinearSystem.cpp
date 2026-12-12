#include "vela/simulation/CoupledLoadLine.h"
#include "vela/core/RuntimeLog.h"
#include <Eigen/SparseLU>

namespace vela {

Real CoupledLoadLineNewton::directionalCurrentDerivative(const ArclengthState& state,
                                   const VectorXd& deltaState,
                                   Real deltaVoltage) const
{
    const Real magnitude = std::max(
        infinityNorm(deltaState), std::abs(deltaVoltage));
    if (!(magnitude > 0.0))
        return 0.0;
    const Real epsilon = config_.currentDirectionalStep / magnitude;
    const VectorXd plusState = state.x + epsilon * deltaState;
    const VectorXd minusState = state.x - epsilon * deltaState;
    const Real plus = current_(
        plusState, state.lambda + epsilon * deltaVoltage);
    const Real minus = current_(
        minusState, state.lambda - epsilon * deltaVoltage);
    return (plus - minus) / (2.0 * epsilon);
}

bool CoupledLoadLineNewton::solveSchurUpdate(const ArclengthState& state,
                      const VectorXd& f,
                      const VectorXd& fLambda,
                      Real loadResidual,
                      Real resistance,
                      VectorXd& deltaState,
                      Real& deltaVoltage,
                      std::string& failureReason) const
{
    VectorXd a(state.x.size());
    VectorXd z(state.x.size());
    const bool pairSolved = system_.solveJacobianPair
        ? system_.solveJacobianPair(
              state.x, state.lambda, -f, fLambda, a, z)
        : (system_.solveJacobian(state.x, state.lambda, -f, a) &&
           system_.solveJacobian(state.x, state.lambda, fLambda, z));
    if (!pairSolved) {
        failureReason = "device Jacobian solve failed";
        return false;
    }
    const Real currentAlongA = directionalCurrentDerivative(state, a, 0.0);
    const Real currentAlongZ = directionalCurrentDerivative(state, z, 0.0);
    const VectorXd zero = VectorXd::Zero(state.x.size());
    const Real currentAlongVoltage =
        directionalCurrentDerivative(state, zero, 1.0);
    const Real denominator = config_.voltageCoefficient +
        resistance * currentAlongVoltage -
        resistance * currentAlongZ;
    if (!std::isfinite(denominator) ||
        std::abs(denominator) <=
            100.0 * std::numeric_limits<Real>::epsilon()) {
        failureReason = "singular coupled load-line denominator";
        return false;
    }
    deltaVoltage =
        (-loadResidual - resistance * currentAlongA) / denominator;
    deltaState = a - z * deltaVoltage;
    return deltaState.allFinite() && std::isfinite(deltaVoltage);
}

VectorXd CoupledLoadLineNewton::linearizationCoordinates(const ArclengthState& state) const {
    VectorXd t=VectorXd::Ones(state.x.size()+1);
    if(!system_.columnScales||!system_.jacobianInColumns||
       !system_.bootstrapJacobianInColumns||!currentLinearization_.linearizeInColumns)return t;
    const auto s=system_.columnScales(state);
    if(s.size()!=t.size()||!s.allFinite()||(s.array()<=0.).any())throw std::invalid_argument("invalid population column coordinates");
    // Keep the established ordinary-state arithmetic exactly. Extreme
    // carrier columns alone use relative increments; x remains physical.
    for(Eigen::Index i=0;i<state.x.size();++i)
        if(s[i]<std::sqrt(std::numeric_limits<Real>::min()))t[i]=s[i];
    return t;
}

    bool CoupledLoadLineNewton::solveDirectBorderedUpdate(const ArclengthState& state,
                                   const VectorXd& f,
                                   const VectorXd& fLambda,
                                   Real loadResidual,
                                   Real resistance,
                                   VectorXd& deltaState,
                                   Real& deltaVoltage,
                                   std::string& failureReason,
                                   const std::function<SparseMatrixd(const VectorXd&,Real)>& selectedJacobian,bool fullDerivative,
                                   std::unique_ptr<LinearSolver>* retainedPardiso,
                                   CoupledLoadLineResult::IterationTrace* report) const
    {
        if(report) {
            report->extendedLinearRefinementUsed=false;
            report->extendedLinearRefinementCorrections=0;
            report->linearGateAbsolute=report->linearGateAbsoluteTolerance=
                report->linearGateBackward=report->linearGateBackwardTolerance=
                    std::numeric_limits<Real>::quiet_NaN();
        }
        if (!system_.jacobian || !currentLinearization_.linearize) {
            failureReason = "direct bordered callbacks are unavailable";
            return false;
        }
        const Eigen::Index n = state.x.size();
        const VectorXd coordinates=linearizationCoordinates(state);
        const bool relative=(coordinates.array()!=1.).any();
        const auto& direct=fullDerivative?system_.jacobianInColumns:
            (system_.postProtectionDerivativeRecovery?system_.protectedJacobianInColumns:system_.bootstrapJacobianInColumns);
        const SparseMatrixd deviceJacobian=relative?direct(state.x,state.lambda,coordinates.head(n)):
            selectedJacobian(state.x,state.lambda);
        auto prescribed=system_.prescribedRows?system_.prescribedRows(state.x,state.lambda):diagonalConstraintRows(deviceJacobian);
        const ArclengthScalarLinearization currentLinearization=relative?
            currentLinearization_.linearizeInColumns(state.x,state.lambda,coordinates.head(n)):
            currentLinearization_.linearize(state.x,state.lambda);
        VectorXd physicalColumns=system_.columnScales?system_.columnScales(state):VectorXd::Ones(n+1);
        if(physicalColumns.size()==n+1)physicalColumns.array()/=coordinates.array();
        if(physicalColumns.size()!=n+1 || !physicalColumns.allFinite() || (physicalColumns.array()<=0.).any()) {
            failureReason="invalid physical column scales";return false;
        }
        if (deviceJacobian.rows() != n || deviceJacobian.cols() != n ||
            f.size() != n || fLambda.size() != n ||
            currentLinearization.stateDerivative.size() != n ||
            !currentLinearization.stateDerivative.allFinite() ||
            !std::isfinite(currentLinearization.parameterDerivative)) {
            std::ostringstream detail;
            detail << "direct bordered dimensions or current derivative are invalid: state=" << n
                   << " J=" << deviceJacobian.rows() << "x" << deviceJacobian.cols()
                   << " f=" << f.size() << " F_V=" << fLambda.size()
                   << " I_x=" << currentLinearization.stateDerivative.size()
                   << " I_x_finite=" << currentLinearization.stateDerivative.allFinite()
                   << " I_V_finite=" << std::isfinite(currentLinearization.parameterDerivative);
            failureReason = detail.str();
            return false;
        }

        const VectorXd circuitStateDerivative = config_.decimalResistance
            ? currentLinearization.stateDerivative.unaryExpr([&](Real derivative) {
                return LoadLineResidual::currentDerivative(resistance, derivative, config_.decimalResistance);
            }).eval()
            : (resistance * currentLinearization.stateDerivative).eval();
        const Real circuitVoltageDerivative = LoadLineResidual::voltageDerivative(
            config_.voltageCoefficient, resistance, currentLinearization.parameterDerivative,
            config_.decimalResistance);
        if (!circuitStateDerivative.allFinite() ||
            !std::isfinite(circuitVoltageDerivative)) {
            failureReason = "direct bordered circuit row is non-finite";
            return false;
        }

        const auto system = detail::buildBorderedLoadLineSystem(
            deviceJacobian, f, fLambda, circuitStateDerivative, circuitVoltageDerivative,
            loadResidual, physicalColumns, prescribed, failureReason);
        if (!system) return false;
        const auto& [rawAugmented, rowScaledAugmented, augmented, rawRhs,
                     rhs, rowScale, columnScale] = *system;
        VectorXd scaledUpdate;
        bool updateUsesColumnScaling = true;
        std::vector<std::string> backendDiagnostics;
        const auto recordCandidate = [&](const std::string& backend,
                                         const SparseMatrixd& matrix,
                                         const VectorXd& candidate) {
            const Real residual = candidate.size() == matrix.cols() &&
                    candidate.allFinite()
                ? infinityNorm(matrix * candidate - rhs)
                : std::numeric_limits<Real>::infinity();
            const Real updateNorm = candidate.size() > 0 && candidate.allFinite()
                ? infinityNorm(candidate)
                : std::numeric_limits<Real>::infinity();
            std::ostringstream detail;
            detail << backend << "_residual=" << std::scientific
                   << std::setprecision(9) << residual
                   << "," << backend << "_update_inf=" << updateNorm;
            backendDiagnostics.push_back(detail.str());
            return residual;
        };
        if (config_.linearSolver == "direct_bordered_qr") {
            if (solveSpqrSystem(rowScaledAugmented, rhs, scaledUpdate)) {
                const Real spqrResidual = recordCandidate(
                    "spqr", rowScaledAugmented, scaledUpdate);
                const Real spqrTolerance = 1.0e-8 *
                    std::max(Real{1.0}, infinityNorm(rhs));
                if (!std::isfinite(spqrResidual) ||
                    spqrResidual > spqrTolerance) {
                    scaledUpdate.resize(0);
                } else {
                    updateUsesColumnScaling = false;
                }
            } else {
                backendDiagnostics.emplace_back("spqr_failed");
            }
        }
        // An explicit PARDISO selection must reach the full bordered matrix,
        // including refinement solves, rather than only auxiliary device solves.
        // Keep the historical default and the explicit QR policy unchanged.
        std::unique_ptr<LinearSolver> localPardiso;
        auto& pardiso=retainedPardiso?*retainedPardiso:localPardiso;
        std::unique_ptr<LinearSolver> primaryUmfpack;
        const char* backendOverride = std::getenv("VELA_LINEAR_SOLVER");
        if (config_.linearSolver != "direct_bordered_qr" &&
            LinearSolver::selectedBackend() == "pardiso_mkl") {
            try {
                // A retained solver still compares the exact reduced sparsity.
                // Recompute numeric factors for each distinct Newton update.
                if (pardiso) pardiso->clearNumericCache();
                else pardiso = std::make_unique<LinearSolver>("pardiso_mkl");
                scaledUpdate = pardiso->solve(augmented, rhs, prescribed);
                recordCandidate("pardiso_mkl", augmented, scaledUpdate);
            } catch (const std::exception& error) {
                failureReason = std::string("direct bordered PARDISO failed: ") + error.what();
                return false;
            }
        } else if (config_.linearSolver == "direct_bordered" &&
                   backendOverride && std::string_view(backendOverride) == "umfpack") {
            try {
                primaryUmfpack = std::make_unique<LinearSolver>("umfpack");
                scaledUpdate = primaryUmfpack->solve(augmented, rhs, prescribed);
                recordCandidate("umfpack", augmented, scaledUpdate);
                incrementPerformanceCounter("linear.bordered_umfpack_primary");
            } catch (const std::exception& error) {
                failureReason = std::string("direct bordered UMFPACK failed: ") + error.what();
                return false;
            }
        }
        LinearSolver lu("sparselu");
        if (scaledUpdate.size() != n + 1) {
            try {
                scaledUpdate = lu.solve(augmented,rhs,prescribed);
                recordCandidate("eigen_lu", augmented, scaledUpdate);
            } catch (const std::exception&) {
                scaledUpdate.resize(0);
            }
        }
        if (scaledUpdate.size() != n + 1) {
            if (solveUmfPackSystem(augmented, rhs, scaledUpdate)) {
                const Real umfpackResidual = recordCandidate(
                    "umfpack", augmented, scaledUpdate);
                const Real umfpackTolerance = 1.0e-8 *
                    std::max(Real{1.0}, infinityNorm(rhs));
                if (!std::isfinite(umfpackResidual) ||
                    umfpackResidual > umfpackTolerance) {
                    scaledUpdate.resize(0);
                }
            } else {
                backendDiagnostics.emplace_back("umfpack_failed");
                scaledUpdate.resize(0);
            }
            if (scaledUpdate.size() != n + 1 &&
                solveSpqrSystem(rowScaledAugmented, rhs, scaledUpdate)) {
                const Real spqrResidual = recordCandidate(
                    "spqr", rowScaledAugmented, scaledUpdate);
                const Real spqrTolerance = 1.0e-8 *
                    std::max(Real{1.0}, infinityNorm(rhs));
                if (!std::isfinite(spqrResidual) ||
                    spqrResidual > spqrTolerance) {
                    scaledUpdate.resize(0);
                } else {
                    updateUsesColumnScaling = false;
                }
            } else if (scaledUpdate.size() != n + 1) {
                backendDiagnostics.emplace_back("spqr_failed");
            }
            if (scaledUpdate.size() != n + 1) {
                Eigen::SparseLU<SparseMatrixd> relaxedPivotLu;
                relaxedPivotLu.setPivotThreshold(1.0e-2);
                relaxedPivotLu.compute(augmented);
                if (relaxedPivotLu.info() == Eigen::Success) {
                    scaledUpdate = relaxedPivotLu.solve(rhs);
                    recordCandidate("relaxed_eigen_lu", augmented, scaledUpdate);
                    if (relaxedPivotLu.info() != Eigen::Success)
                        scaledUpdate.resize(0);
                } else {
                    backendDiagnostics.emplace_back("relaxed_eigen_lu_failed");
                }
            }
            if (scaledUpdate.size() != n + 1) {
                // Static-pivot regularization is applied only to obtain a
                // factorization.  The update is subsequently audited against
                // the original, unregularized bordered matrix.
                for (const Real shift : {1.0e-14, 1.0e-12, 1.0e-10}) {
                    SparseMatrixd regularized = augmented;
                    for (Eigen::Index diagonal = 0; diagonal <= n; ++diagonal)
                        regularized.coeffRef(diagonal, diagonal) += shift;
                    regularized.makeCompressed();
                    Eigen::SparseLU<SparseMatrixd> regularizedLu;
                    regularizedLu.compute(regularized);
                    if (regularizedLu.info() != Eigen::Success)
                        continue;
                    VectorXd candidate = regularizedLu.solve(rhs);
                    if (regularizedLu.info() != Eigen::Success ||
                        !candidate.allFinite()) {
                        continue;
                    }
                    std::ostringstream shiftName;
                    shiftName << "shift_" << std::scientific
                              << std::setprecision(1) << shift;
                    const Real candidateResidual = recordCandidate(
                        shiftName.str(), augmented, candidate);
                    const Real candidateTolerance = 1.0e-8 *
                        std::max(Real{1.0}, infinityNorm(rhs));
                    if (std::isfinite(candidateResidual) &&
                        candidateResidual <= candidateTolerance) {
                        scaledUpdate = std::move(candidate);
                        break;
                    }
                }
            }
            if (scaledUpdate.size() != n + 1) {
                Eigen::Index currentDerivativeNonzeros = 0;
                for (Eigen::Index i = 0; i < n; ++i) {
                    if (currentLinearization.stateDerivative(i) != 0.0)
                        ++currentDerivativeNonzeros;
                }
                std::ostringstream detail;
                detail << "direct bordered factorization failed; n=" << n + 1
                       << "; nnz=" << augmented.nonZeros()
                       << "; rhs_inf=" << std::scientific
                       << std::setprecision(9) << infinityNorm(rhs)
                       << "; current_derivative_nnz="
                       << currentDerivativeNonzeros
                       << "; current_derivative_inf="
                       << infinityNorm(currentLinearization.stateDerivative);
                for (const std::string& backend : backendDiagnostics)
                    detail << "; " << backend;
                failureReason = detail.str();
                return false;
            }
        }
        if (scaledUpdate.size() != n + 1 || !scaledUpdate.allFinite()) {
            failureReason =
                "direct bordered linear solve returned a non-finite update";
            return false;
        }
        const Real linearResidual =
            updateUsesColumnScaling
            ? infinityNorm(augmented * scaledUpdate - rhs)
            : infinityNorm(rowScaledAugmented * scaledUpdate - rhs);
        const Real linearTolerance = 1.0e-8 *
            std::max(Real{1.0}, infinityNorm(rhs));
        if(report) {
            report->linearGateAbsolute=linearResidual;
            report->linearGateAbsoluteTolerance=linearTolerance;
            report->linearGateBackward=report->linearGateBackwardTolerance=std::numeric_limits<Real>::quiet_NaN();
        }
        if (!std::isfinite(linearResidual) ||
            (linearResidual > linearTolerance && config_.directRefinementSteps==0 && !system_.makeTrial && !config_.extendedPrecisionFallback)) {
            failureReason = "direct bordered linear solve residual too large: " + diagnosticReal(linearResidual);
            return false;
        }
        VectorXd update = updateUsesColumnScaling
            ? VectorXd(columnScale.array() * scaledUpdate.array())
            : scaledUpdate;
        if (config_.directRefinementSteps > 0 || config_.minimumOriginalCorrections>0 || system_.makeTrial || config_.extendedPrecisionFallback) {
            // Always measure the original system, including a candidate obtained
            // from a regularized factorization or the row-scaled QR path.
            const auto evaluateDefect = config_.linearDefectEvaluator(bool(pardiso));
            const int minimumCorrections = config_.minimumOriginalCorrections;
            const VectorXd originalResidual = -rawRhs;
            std::optional<linear_refinement::PreparedMpDefect<Real>> prepared;
            // A mandatory correction will check another direction against this same matrix.
            if (evaluateDefect == linear_refinement::highPrecisionDefect && minimumCorrections > 0)
                prepared.emplace(rawAugmented);
            const auto calculateDefect = [&](const VectorXd& direction) {
                if (prepared)
                    return prepared->evaluate(originalResidual, direction);
                return evaluateDefect(rawAugmented, originalResidual, direction);
            };
            auto defect = calculateDefect(update);
            constexpr Real backwardTolerance = 1.0e-10;
            const auto reportDefect=[&]() {
                if(report) {
                    report->linearGateAbsolute=infinityNorm(defect.values.cwiseProduct(rowScale));
                    report->linearGateBackward=defect.backwardMax;
                    report->linearGateBackwardTolerance=backwardTolerance;
                }
            };
            reportDefect();
            const auto defectScore=[&](const auto& d){return std::max(d.backwardMax/backwardTolerance,
                infinityNorm(d.values.cwiseProduct(rowScale))/linearTolerance);};
            if (minimumCorrections>0 || defectScore(defect)>1.) {
                LinearSolver correctionLu("sparselu");
                // Population columns span many decades. Its mandatory
                // original-system accuracy audit also requires an automatic
                // correction budget; keep legacy QF defaults unchanged.
                const int corrections=system_.makeTrial
                    ? std::max({3,config_.directRefinementSteps,minimumCorrections}):
                      std::max(config_.directRefinementSteps,minimumCorrections);
                for (int k = 0; k < corrections &&
                     (k<minimumCorrections || defectScore(defect)>1.); ++k) {
                    const VectorXd correctionRhs = -defect.values.cwiseProduct(rowScale);
                    VectorXd correction;
                    try {
                        LinearSolver& refinementSolver = pardiso ? *pardiso
                            : (primaryUmfpack ? *primaryUmfpack : correctionLu);
                        correction = refinementSolver.solve(augmented, correctionRhs, prescribed);
                    } catch (const std::exception& error) {
                        failureReason = std::string("direct bordered refinement failed: ") + error.what();
                        return false;
                    }
                    if (!correction.allFinite()) {
                        failureReason = "direct bordered refinement correction failed";
                        return false;
                    }
                    VectorXd candidate = update + correction.cwiseProduct(columnScale);
                    if (!candidate.allFinite()) {
                        failureReason = "direct bordered refinement update is non-finite";
                        return false;
                    }
                    auto next = calculateDefect(candidate);
                    if (k>=minimumCorrections && defectScore(next) >= defectScore(defect))
                        break;
                    update = std::move(candidate);
                    defect = std::move(next);
                    reportDefect();
                }
            }
#if defined(VELA_HAS_UMFPACK) && !defined(VELA_ARITHMETIC_EXTENDED80)
            if (pardiso && minimumCorrections > 0 &&
                !config_.extendedPrecisionFallback && defectScore(defect) > 1.0) {
                // A fresh binary64 factorization can recover weak rows after
                // PARDISO refinement stalls. Audit the same bordered equations.
                incrementPerformanceCounter("linear.bordered_umfpack_recovery_attempts");
                try {
                    LinearSolver independent("umfpack");
                    VectorXd candidate = columnScale.cwiseProduct(
                        independent.solve(augmented, rhs, prescribed));
                    auto next = calculateDefect(candidate);
                    if (defectScore(next) <= 1.0) {
                        runtimeLogInfo("direct bordered UMFPACK accuracy recovery: PARDISO backward error=" +
                            diagnosticReal(defect.backwardMax) +
                            " UMFPACK backward error=" + diagnosticReal(next.backwardMax));
                        update = std::move(candidate);
                        defect = std::move(next);
                        reportDefect();
                        incrementPerformanceCounter("linear.bordered_umfpack_recovery_accepted");
                    }
                } catch (const std::exception&) {
                    // Keep the audited PARDISO direction and its failure diagnostics.
                }
            }
#endif
            if (config_.extendedPrecisionFallback && defectScore(defect)>1.) {
                // Re-factor the same equilibrated matrix in a wider type. Keep
                // affine substitution and public directions binary64, and audit
                // every candidate against the original unscaled matrix.
                // Intermediate candidates may be worse; only the best audited
                // direction is published, after a bounded correction chain.
                try {
                    LinearSolver extended("sparselu_long_double");
                    VectorXd candidate=columnScale.cwiseProduct(extended.solve(augmented,rhs,prescribed));
                    for(int k=0;k<=8;++k) {
                        if(!candidate.allFinite()) break;
                        auto next=linear_refinement::highPrecisionDefect(rawAugmented,-rawRhs,candidate);
                        if(defectScore(next)<defectScore(defect)) {
                            update=candidate;defect=next;reportDefect();
                            if(report) {report->extendedLinearRefinementUsed=true;report->extendedLinearRefinementCorrections=k;}
                        }
                        if(defectScore(defect)<=1. || k==8) break;
                        const VectorXd correctionRhs=-next.values.cwiseProduct(rowScale);
                        candidate+=columnScale.cwiseProduct(extended.solve(augmented,correctionRhs,prescribed));
                    }
                } catch(const std::exception& error) {
                    // A failed recovery cannot certify a direction; retain the
                    // original defect and let the unchanged gates reject it.
                    backendDiagnostics.push_back(std::string("extended_refinement_failed=")+error.what());
                }
            }
            if (config_.extendedPrecisionFallback && system_.makeTrial && pardiso &&
                defectScore(defect) > 1.) {
                // A correction rounded back to the public coordinates can
                // temporarily worsen the largest weak-row defect. Try an
                // independent factorization and audit each candidate against
                // the original matrix before publishing it.
                try {
                    LinearSolver independent("sparselu");
                    VectorXd candidate = update;
                    auto candidateDefect = defect;
                    for (int k = 1; k <= 12 && defectScore(defect) > 1.; ++k) {
                        const VectorXd correctionRhs =
                            -candidateDefect.values.cwiseProduct(rowScale);
                        candidate += columnScale.cwiseProduct(
                            independent.solve(augmented, correctionRhs, prescribed));
                        if (!candidate.allFinite()) break;
                        candidateDefect = calculateDefect(candidate);
                        if (defectScore(candidateDefect) < defectScore(defect)) {
                            update = candidate;
                            defect = candidateDefect;
                            reportDefect();
                            backendDiagnostics.push_back("independent_refinement_corrections=" +
                                std::to_string(k));
                        }
                    }
                } catch (const std::exception& error) {
                    backendDiagnostics.push_back(std::string("independent_refinement_failed=") +
                        error.what());
                }
            }
            if (defect.backwardMax > backwardTolerance) {
                std::ostringstream detail;
                detail << "direct bordered refinement did not meet componentwise accuracy: "
                       << std::scientific << defect.backwardMax;
                Eigen::Index worstRow=0;
                defect.componentwiseBackwardErrors.maxCoeff(&worstRow);
                detail << "; worst_row=" << worstRow
                       << "; absolute_defect=" << defect.values[worstRow];
                try {
                    linear_refinement::exportFailedSystem(rawAugmented, rawRhs,
                        update, rowScale, columnScale, defect);
                } catch (const std::exception& error) {
                    detail << "; forensic_export_failed=" << error.what();
                }
                failureReason = detail.str();
                return false;
            }
            const Real refinedScaledResidual =
                infinityNorm(defect.values.cwiseProduct(rowScale));
            if (!std::isfinite(refinedScaledResidual) ||
                refinedScaledResidual > linearTolerance) {
                failureReason = "direct bordered refined residual exceeds the scaled tolerance";
                return false;
            }
        }
        // Backward error above is in the directly assembled column basis.
        // Publish physical population increments to update protection and RMS.
        update.array()*=coordinates.array();
        if(!update.allFinite()){failureReason="relative population direction cannot be represented in physical coordinates";return false;}
        deltaState = update.head(n);
        deltaVoltage = update(n);
        return true;
    }

} // namespace vela
