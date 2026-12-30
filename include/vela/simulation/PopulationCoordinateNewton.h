#pragma once

#include "vela/simulation/PrimaryVariableCoordinates.h"
#include "vela/solver/PopulationAcceptance.h"

namespace vela {

/// Production population-coordinate entry. The Newton algorithm remains the
/// single CoupledLoadLineNewton implementation. BVMethods can select an
/// equivalent defect calculation for the PARDISO bordered path.
class PopulationCoordinateNewton {
public:
    // An outer physical audit may request another Newton step at this bias.
    // It still owns final acceptance, including the last iteration.
    using ContinuityCorrection = std::function<bool(const ArclengthState&)>;

    PopulationCoordinateNewton(ArclengthSystem system,
        CoupledLoadLineNewton::CurrentFunctional current,CoupledLoadLineConfig config,
        ArclengthScalarFunctional port={},DensityUpdateErrorEvaluator metric={},
        PrimaryVariableScales references={},bool unit=false,bool approximateNativeStop=false,
        ApproximateNativeRhsScales mapping={},
        std::optional<ArithmeticReal> decimalResistance_ohm_um=std::nullopt,
        PopulationRhsConvergence controls={}, ContinuityCorrection needsContinuityCorrection={})
        :system_(std::move(system)),port_(std::move(port)),config_(std::move(config)),
         metric_(std::move(metric)),references_(std::move(references)),unit_(unit),
         approximateNativeStop_(approximateNativeStop),mapping_(mapping),
         decimalResistance_ohm_um_(decimalResistance_ohm_um),controls_(controls),
         needsContinuityCorrection_(std::move(needsContinuityCorrection))
    {
        if (decimalResistance_ohm_um_ &&
            (!std::isfinite(*decimalResistance_ohm_um_) || *decimalResistance_ohm_um_ <= 0))
            throw std::invalid_argument("Decimal load-line resistance must be finite and positive");
        if(!port_.value)port_.value=std::move(current);
        if(unit_ && (!system_.makeTrial || !system_.columnScales || !system_.prescribedRows ||
                     config_.linearSolver!="direct_bordered"))
            throw std::invalid_argument("Unit primary coordinates require a directly bordered population system");
        if(approximateNativeStop_ && !metric_)
            throw std::invalid_argument("approximate native stopping requires a physical update metric");
        if(approximateNativeStop_ && config_.updateConvergence.mode=="off")
            config_.updateConvergence.mode="report";
    }

    ArclengthState secantPredict(const ArclengthState& previous,const ArclengthState& current,
                                Real target,Real resistance) const {
        return CoupledLoadLineNewton(system_,port_.value,config_,port_,metric_)
            .secantPredict(previous,current,target,resistance);
    }

    CoupledLoadLineNewton::TangentPrediction tangentPredict(const ArclengthState& parent,
        Real target,Real resistance) const {
        return CoupledLoadLineNewton(system_,port_.value,config_,port_,metric_)
            .tangentPredict(parent,target,resistance);
    }

    CoupledLoadLineResult solve(const ArclengthState& initial,Real target,Real resistance,
        const std::function<void(int,const ArclengthState&)>& accepted,
        const std::function<void(const CoupledLoadLineTrial&,const ArclengthState&)>& trial = {}) const {
        return solve(initial,target,resistance,nullptr,accepted,trial);
    }

    CoupledLoadLineResult solve(const ArclengthState& initial,Real target,Real resistance,
        const derivative_recovery::DerivativeSwitch* history=nullptr,
        const std::function<void(int,const ArclengthState&)>& accepted={},
        const std::function<void(const CoupledLoadLineTrial&,const ArclengthState&)>& trial={}) const {
        auto references=references_;
        if(!unit_)references={VectorXd::Ones(initial.x.size()),1.,1.};
        references.validate(initial.x.size());
        const PrimaryVariableCoordinates coordinates(references);
        const auto port=unit_?coordinates.port(port_):port_;
        const auto metric=unit_?coordinates.metric(metric_):metric_;
        auto config=config_;
        config.loadLineTolerance_V/=references.voltage;
        config.maxVoltageUpdate_V/=references.voltage;
        if (decimalResistance_ohm_um_)
            config.decimalResistance = *decimalResistance_ohm_um_ *
                static_cast<ArithmeticReal>(references.current) / static_cast<ArithmeticReal>(references.voltage);

        // Only the latest physical state is cached. A new target owns a fresh
        // cache, preventing stale accepted-state histories from authorizing stop.
        ArclengthState loadState;bool loadValid=false;LoadLineResidual load{0.};
        const auto physicalLoad=[&](const ArclengthState& state)->LoadLineResidual {
            const bool same=loadValid && state.x.size()==loadState.x.size() &&
                std::memcmp(state.x.data(),loadState.x.data(),state.x.size()*sizeof(Real))==0 &&
                std::memcmp(&state.lambda,&loadState.lambda,sizeof(Real))==0;
            if(!same) {
                loadState=state;
                load=LoadLineResidual::evaluate(config_.voltageCoefficient,state.lambda,
                    resistance,port_.value(state.x,state.lambda),target,decimalResistance_ohm_um_);
                loadValid=true;
            }
            return load;
        };
        // The Unit solve and the physical audit start from the same unscaled
        // derivatives. Cache them at the exact state and bias for this target.
        // Direct assembly in extreme relative columns still uses its own path.
        ArclengthState assemblyState;
        bool assemblyValid=false,fullValid=false,approximateValid=false,residualValid=false;
        bool jacobianValid=false,parameterDerivativeValid=false;
        SparseMatrixd fullBorder,approximateBorder,physicalJacobian;
        VectorXd physicalResidual,physicalParameterDerivative;
        const auto atAssemblyState=[&](const VectorXd& x, Real bias) {
            const bool same=assemblyValid && x.size()==assemblyState.x.size() &&
                std::memcmp(x.data(),assemblyState.x.data(),x.size()*sizeof(Real))==0 &&
                std::memcmp(&bias,&assemblyState.lambda,sizeof(Real))==0;
            if(!same) {
                assemblyState={x,bias};assemblyValid=true;
                fullValid=approximateValid=residualValid=false;
                jacobianValid=parameterDerivativeValid=false;
            }
        };
        auto physicalSystem = system_;
        // The standard stop (including quasi-Fermi coordinates) uses the
        // system gate. Only native_approx has a separate stopping rule below.
        if (!approximateNativeStop_ && needsContinuityCorrection_) {
            physicalSystem.convergenceSatisfied =
                [this, prior=system_.convergenceSatisfied](const VectorXd& x, Real bias) {
                    return (!prior || prior(x, bias)) &&
                           !needsContinuityCorrection_(ArclengthState{x, bias});
                };
        }
        if (unit_) {
            physicalSystem.jacobian = [&](const VectorXd& x, Real bias) {
                atAssemblyState(x, bias);
                if (!jacobianValid) {
                    physicalJacobian = system_.jacobian(x, bias);
                    jacobianValid = true;
                }
                return physicalJacobian;
            };
            physicalSystem.parameterDerivative = [&](const VectorXd& x, Real bias) {
                atAssemblyState(x, bias);
                if (!parameterDerivativeValid) {
                    physicalParameterDerivative = system_.parameterDerivative(x, bias);
                    parameterDerivativeValid = true;
                }
                return physicalParameterDerivative;
            };
        }
        const auto device=unit_?coordinates.system(physicalSystem):physicalSystem;
        const auto physicalBorder=[&](const ArclengthState& state,bool full)->const SparseMatrixd& {
            atAssemblyState(state.x,state.lambda);
            auto& valid=full?fullValid:approximateValid;
            auto& matrix=full?fullBorder:approximateBorder;
            if(!valid) {matrix=border(physicalSystem,state,resistance,full);valid=true;}
            return matrix;
        };
        CoupledLoadLineCallbacks hooks;
        hooks.canonicalLoadResidual=[&](const ArclengthState& state) {
            return physicalLoad(coordinates.physical(state)).inVoltageUnits(references.voltage);
        };
        hooks.physicalStepNorm=[&](const VectorXd& step) {
            return coordinates.physical(step).cwiseAbs().maxCoeff();
        };
        if(unit_)hooks.validatePhysicalDirection=[&](const ArclengthState& state,
            const VectorXd& dx,Real dv,bool full,CoupledLoadLineResult::IterationTrace& trace,
            std::string& reason) {
            const auto physical=coordinates.physical(state);
            const auto& A=physicalBorder(physical,full);
            if(!residualValid) {
                physicalResidual=system_.residual(physical.x,physical.lambda);residualValid=true;
            }
            VectorXd b(A.rows());b.head(physical.x.size())=-physicalResidual;
            b[b.size()-1]=physicalLoad(physical).physicalRhs();
            VectorXd direction(b.size());direction.head(dx.size())=coordinates.physical(dx);
            direction[dx.size()]=dv*references.voltage;
            const auto calculateDefect = config.linearDefectEvaluator(
                config.linearSolver != "direct_bordered_qr" &&
                LinearSolver::selectedBackend() == "pardiso_mkl");
            const auto defect=calculateDefect(A,-b,direction);
            const auto rows=auditRows(A,b,system_.columnScales(physical));
            trace.physicalLinearAbsolute=defect.values.cwiseProduct(rows).cwiseAbs().maxCoeff();
            trace.physicalLinearBackward=defect.backwardMax;
            const bool pass=std::isfinite(trace.physicalLinearAbsolute) &&
                trace.physicalLinearAbsolute<=1e-8 && trace.physicalLinearBackward<=1e-10;
            if(!pass)reason="original physical linear precision gate failed";
            return pass;
        };
        std::optional<CoupledLoadLineResult> fallback;
        CoupledLoadLineResult::RejectedCorrection candidate;
        Real lastRhs=std::numeric_limits<Real>::quiet_NaN(),lastError=lastRhs;
        if(approximateNativeStop_)hooks.stoppingRule=[&](const ArclengthState& state,
            const VectorXd& f,CoupledLoadLineResult& result) {
            const auto physical=coordinates.physical(state);
            atAssemblyState(physical.x,physical.lambda);
            physicalResidual=f;residualValid=true;
            const Real L=physicalLoad(physical).voltage_V;
            if(!physical.x.allFinite() || !std::isfinite(physical.lambda) || !f.allFinite() || !std::isfinite(L))
                return std::string{};
            const Real error=result.updateError.valid?result.updateError.rms:
                std::numeric_limits<Real>::quiet_NaN();
            Real mapped=std::numeric_limits<Real>::quiet_NaN();
            if(mapping_.available()) {
                // Mapping is diagnostic, not a qualified native RHSMin branch.
                // A missing/invalid map never authorizes residual-based stop.
                try {
                    const auto& A=physicalBorder(physical,true);
                    VectorXd rhs(f.size()+1);rhs.head(f.size())=-f;rhs[f.size()]=-L;
                    const auto reduced=eliminateLinearConstraints(A,rhs,
                        system_.prescribedRows(physical.x,physical.lambda));
                    mapped=0.;
                    for(int i=0;i<reduced.rhs.size();++i) {
                        const int row=reduced.kept[i];
                        if(row==f.size() && !mapping_.includeLoad)continue;
                        if(!std::isfinite(reduced.rhs[i])) {
                            mapped=std::numeric_limits<Real>::quiet_NaN();
                            break;
                        }
                        const Real scale=row==f.size()?mapping_.load:
                            (row<f.size()/3?mapping_.poisson:mapping_.carrier);
                        mapped=std::max(mapped,std::abs(reduced.rhs[i])*scale);
                    }
                } catch(const std::exception&) {mapped=std::numeric_limits<Real>::quiet_NaN();}
            }
            result.trace.back().mappedRhsNorm=mapped;
            const auto decision=populationStop(controls_,mapped,error,lastRhs,lastError);
            lastRhs=mapped;
            lastError=error;
            result.failureReason=decision.failure;
            const bool loadAccepted = !config.enforceLoadLineConvergence ||
                std::abs(result.loadLineResidual_V) <= config.loadLineTolerance_V;
            const bool canContinue = result.iterations < config.maxIterations;
            // Never save an unqualified fallback or replace a qualified one
            // with a lower RHS that violates the independent continuity gates.
            const bool needsCorrection = needsContinuityCorrection_ && !decision.reason.empty() &&
                loadAccepted && (canContinue || fallback) && needsContinuityCorrection_(physical);
            if(fallback) {
                candidate.stop=decision.reason;
                candidate.mappedRhs=mapped;
                candidate.loadResidual_V=L;
                candidate.updateRms=error;
                // Limit the optional correction to one step and retain a qualified state.
                if(decision.reason.empty() || !(mapped<fallback->trace.back().mappedRhsNorm) ||
                   !loadAccepted || needsCorrection)
                    result.failureReason="optional_rhs_correction_rejected";
                return decision.reason;
            }
            if (needsCorrection) return std::string{};
            if(controls_.checkAfterUpdate && decision.reason=="native_approx_update" &&
               canContinue && loadAccepted) {
                fallback=result;
                fallback->converged=true;
                fallback->convergenceReason=decision.reason;
                return std::string{};
            }
            return decision.reason;
        };
        std::function<void(int,const ArclengthState&)> acceptedPhysical;
        if(accepted)acceptedPhysical=[&](int iteration,const ArclengthState& state) {
            if(!fallback)accepted(iteration,coordinates.physical(state));
        };
        std::function<void(const CoupledLoadLineTrial&,const ArclengthState&)> trialPhysical;
        if(trial)trialPhysical=[&](const CoupledLoadLineTrial& info,const ArclengthState& state) {
            auto physicalInfo=info;physicalInfo.loadResidual_V*=references.voltage;
            trial(physicalInfo,coordinates.physical(state));
        };
        auto result=CoupledLoadLineNewton(device,port.value,config,port,metric,std::move(hooks)).solve(
            unit_?coordinates.scaled(initial):initial,target/references.voltage,
            resistance*references.current/references.voltage,history,acceptedPhysical,trialPhysical);
        if(fallback) {
            if(!result.converged) {
                candidate.failure=std::move(result.failureReason);
                result=std::move(*fallback);
                result.rejectedCorrection=std::move(candidate);
                result.convergenceReason+="_correction_reverted";
            } else {
                if(accepted)accepted(result.iterations,coordinates.physical(result.state));
                result.convergenceReason+="_correction_kept";
            }
        }
        if(unit_)result=coordinates.physical(std::move(result));
        result.loadLineResidual_V=physicalLoad(result.state).voltage_V;
        return result;
    }

private:
    SparseMatrixd border(const ArclengthSystem& system, const ArclengthState& state,Real R,bool full) const {
        const int n=state.x.size();
        const auto J=full?system.jacobian(state.x,state.lambda):
            (system.postProtectionDerivativeRecovery?system.protectedJacobian(state.x,state.lambda):
                system.bootstrapJacobian(state.x,state.lambda));
        const auto f=system.parameterDerivative(state.x,state.lambda);
        const auto port=port_.linearize(state.x,state.lambda);
        std::vector<Eigen::Triplet<Real>> entries;
        for(int k=0;k<J.outerSize();++k)for(SparseMatrixd::InnerIterator t(J,k);t;++t)entries.emplace_back(t.row(),t.col(),t.value());
        for(int i=0;i<n;++i) {
            if(f[i])entries.emplace_back(i,n,f[i]);
            if (port.stateDerivative[i])
                entries.emplace_back(n,i,LoadLineResidual::currentDerivative(
                    R,port.stateDerivative[i],decimalResistance_ohm_um_));
        }
        entries.emplace_back(n,n,LoadLineResidual::voltageDerivative(
            config_.voltageCoefficient,R,port.parameterDerivative,decimalResistance_ohm_um_));
        SparseMatrixd A(n+1,n+1);A.setFromTriplets(entries.begin(),entries.end());return A;
    }
    static VectorXd auditRows(const SparseMatrixd& A,const VectorXd& b,const VectorXd& columns) {
        if(columns.size()!=b.size() || !columns.allFinite() || (columns.array()<=0.).any())
            throw std::invalid_argument("invalid physical audit columns");
        VectorXd scale=b.cwiseAbs();
        for(int k=0;k<A.outerSize();++k)for(SparseMatrixd::InnerIterator t(A,k);t;++t)
            scale[t.row()]=std::max(scale[t.row()],std::abs(t.value()*columns[t.col()]));
        if(!scale.allFinite() || (scale.array()<=0.).any())throw std::runtime_error("invalid physical audit row scales");
        return scale.cwiseInverse();
    }
    ArclengthSystem system_;
    ArclengthScalarFunctional port_;
    CoupledLoadLineConfig config_;
    DensityUpdateErrorEvaluator metric_;
    PrimaryVariableScales references_;
    bool unit_,approximateNativeStop_;
    ApproximateNativeRhsScales mapping_;
    std::optional<ArithmeticReal> decimalResistance_ohm_um_;
    PopulationRhsConvergence controls_;
    ContinuityCorrection needsContinuityCorrection_;
};

} // namespace vela
