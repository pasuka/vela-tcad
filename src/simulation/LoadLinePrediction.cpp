#include "vela/simulation/CoupledLoadLine.h"

namespace vela {

CoupledLoadLineNewton::TangentPrediction CoupledLoadLineNewton::tangentPredict(const ArclengthState& parent,
                                  Real targetOuter, Real resistance) const
{
    TangentPrediction result;
    result.state = parent;
    result.reason = "invalid_input";
    if (parent.x.size() == 0 || !parent.x.allFinite() ||
        !std::isfinite(parent.lambda) || !std::isfinite(targetOuter) ||
        !std::isfinite(resistance) || resistance <= 0.0)
        return result;
    try {
        const Real parentResidual = infinityNorm(system_.residual(parent.x, parent.lambda));
        result.deviceResidual = parentResidual;
        result.reason = "parent_outside_device_tolerance";
        if (!std::isfinite(parentResidual) || parentResidual > config_.equationTolerance)
            return result;
        const Real parentOuter = config_.voltageCoefficient * parent.lambda +
            resistance * current_(parent.x, parent.lambda);
        const Real du = targetOuter - parentOuter;
        result.outerIncrement = du;
        result.reason = "zero_or_invalid_supply_increment";
        if (!std::isfinite(du) || std::abs(du) <= config_.loadLineTolerance_V)
            return result;
        VectorXd dx;
        Real dv = 0.0;
        std::string failure;
        // Always use the complete bordered system: the device-only
        // Jacobian can be singular on a perfectly regular load-line branch.
        if (!solveDirectBorderedUpdate(parent, VectorXd::Zero(parent.x.size()),
                system_.parameterDerivative(parent.x, parent.lambda), -du,
                resistance, dx, dv, failure, system_.jacobian, true, nullptr)) {
            result.reason = "linear_solve_failed: " + failure;
            return result;
        }
        result.innerPerOuter = dv / du;
        if (std::abs(dv) > config_.maxVoltageUpdate_V) {
            const Real scale = config_.maxVoltageUpdate_V / std::abs(dv);
            dx *= scale;
            dv *= scale;
        }
        if (system_.limitUpdate)
            system_.limitUpdate(parent.x, dx, dv);
        const Real initialMerit = std::max(parentResidual / config_.equationTolerance,
            std::abs(du) / config_.loadLineTolerance_V);
        result.reason = "no_improving_predictor";
        for (int trial = 0; trial < config_.maxLineSearchSteps; ++trial) {
            const Real alpha = std::ldexp(1.0, -trial);
            ArclengthState guess{parent.x + alpha * dx, parent.lambda + alpha * dv};
            if (!guess.x.allFinite() || !std::isfinite(guess.lambda))
                continue;
            const Real residual = infinityNorm(system_.residual(guess.x, guess.lambda));
            const Real load = config_.voltageCoefficient * guess.lambda +
                resistance * current_(guess.x, guess.lambda) - targetOuter;
            const Real merit = std::max(residual / config_.equationTolerance,
                std::abs(load) / config_.loadLineTolerance_V);
            if (std::isfinite(residual) && std::isfinite(load) && merit < initialMerit) {
                result.applied = true;
                result.reason = "tangent_applied";
                result.state = std::move(guess);
                result.alpha = alpha;
                result.voltageIncrement = result.state.lambda - parent.lambda;
                result.stateIncrementInf = infinityNorm(result.state.x - parent.x);
                result.deviceResidual = residual;
                return result;
            }
        }
    } catch (const std::exception& error) {
        result.reason = std::string("predictor_exception: ") + error.what();
    }
    return result;
}

ArclengthState CoupledLoadLineNewton::secantPredict(const ArclengthState& previous,
                             const ArclengthState& current,
                             Real targetOuterVoltage_V,
                             Real resistance_ohm_um) const
{
    ArclengthState predicted = current;
    if (previous.x.size() != current.x.size() || current.x.size() <= 0)
        return predicted;
    const Real previousOuter = config_.voltageCoefficient * previous.lambda +
        resistance_ohm_um *
        current_(previous.x, previous.lambda);
    const Real currentOuter = config_.voltageCoefficient * current.lambda +
        resistance_ohm_um *
        current_(current.x, current.lambda);
    const Real outerDifference = currentOuter - previousOuter;
    if (!std::isfinite(previousOuter) || !std::isfinite(currentOuter) ||
        !std::isfinite(outerDifference) ||
        std::abs(outerDifference) <=
            100.0 * std::numeric_limits<Real>::epsilon()) {
        return predicted;
    }
    const Real ratio =
        (targetOuterVoltage_V - currentOuter) / outerDifference;
    if (!std::isfinite(ratio) || std::abs(ratio) > 4.0)
        return predicted;
    VectorXd stateIncrement = ratio * (current.x - previous.x);
    Real voltageIncrement =
        ratio * (current.lambda - previous.lambda);
    // Reuse the device's quasi-Fermi trust region for the predictor.  A
    // perfectly finite secant can otherwise extrapolate a low-density node
    // into a regime where both continuity derivatives underflow.  Scale
    // the complete bordered increment together so the branch direction is
    // retained rather than clipping individual state components.
    if (system_.limitUpdate)
        system_.limitUpdate(current.x, stateIncrement, voltageIncrement);
    predicted.x = current.x + stateIncrement;
    if (system_.predictState) {
        try { predicted.x=system_.predictState(previous.x,current.x,ratio); }
        catch(const std::exception&) { return current; }
        if(predicted.x.size()!=current.x.size())return current;
    }
    predicted.lambda = current.lambda + voltageIncrement;
    if (!predicted.x.allFinite() || !std::isfinite(predicted.lambda))
        return current;
    // Only police predictors extrapolated from an already converged
    // device state.  A secant that moves such a state far outside the
    // device residual envelope is not a useful globalization seed; fall
    // back to the last accepted point and let bordered Newton construct a
    // local tangent instead.
    try {
        const Real referenceTolerance =
            config_.inexactDeviceForcingEnabled
            ? config_.inexactDeviceToleranceMax
            : config_.equationTolerance;
        const Real currentResidual = infinityNorm(
            system_.residual(current.x, current.lambda));
        if (currentResidual <= referenceTolerance) {
            const Real predictedResidual = infinityNorm(
                system_.residual(predicted.x, predicted.lambda));
            const Real allowedResidual = config_.filterEnvelopeFactor *
                std::max(referenceTolerance, currentResidual);
            if (!std::isfinite(predictedResidual) ||
                predictedResidual > allowedResidual) {
                return current;
            }
        }
    } catch (const std::exception&) {
        return current;
    }
    return predicted;
}

derivative_recovery::DerivativeObservation CoupledLoadLineNewton::protectedBootstrapObservation(
    const ArclengthState& before,const ArclengthState& candidate,
    const VectorXd& f,const VectorXd& fVoltage,Real load,
    const VectorXd& actual,Real actualLoad,Real resistance,
    const std::function<SparseMatrixd(const VectorXd&,Real)>& selectedJacobian,
    bool fullDerivative) const
{
    const auto coordinates=linearizationCoordinates(before);
    const bool relative=(coordinates.array()!=1.).any();
    const auto& columns=fullDerivative?system_.jacobianInColumns:
        (system_.postProtectionDerivativeRecovery?system_.protectedJacobianInColumns:system_.bootstrapJacobianInColumns);
    const auto j=relative?columns(before.x,before.lambda,coordinates.head(before.x.size())):
        selectedJacobian(before.x,before.lambda);
    const auto port=relative?currentLinearization_.linearizeInColumns(before.x,before.lambda,coordinates.head(before.x.size())):
        currentLinearization_.linearize(before.x,before.lambda);
    const VectorXd applied=(candidate.x-before.x).cwiseQuotient(coordinates.head(before.x.size()));
    const Real dv=candidate.lambda-before.lambda;
    VectorXd model;
    Real predictedLoad;
    if(fullDerivative) {
        // Match the existing automatic Full-candidate formula and arithmetic.
        model=f+j*applied+fVoltage*dv;
        predictedLoad=load+config_.voltageCoefficient*dv+
            resistance*(port.stateDerivative.dot(applied)+port.parameterDerivative*dv);
    } else {
        // Preserve assembled coefficients; weak bootstrap rows require stable accumulation.
        using MP=linear_refinement::MP;
        std::vector<MP> sums(f.size());
        for(Eigen::Index i=0;i<f.size();++i)sums[i]=MP(f[i])+MP(fVoltage[i])*MP(dv);
        for(int c=0;c<j.outerSize();++c)for(SparseMatrixd::InnerIterator z(j,c);z;++z)
            sums[z.row()]+=MP(z.value())*MP(applied[z.col()]);
        model.resize(f.size());
        for(Eigen::Index i=0;i<f.size();++i)model[i]=static_cast<Real>(sums[i]);
        const VectorXd circuit=resistance*port.stateDerivative;
        MP modelLoad=MP(load)+MP(config_.voltageCoefficient+resistance*port.parameterDerivative)*MP(dv);
        for(Eigen::Index i=0;i<applied.size();++i)modelLoad+=MP(circuit[i])*MP(applied[i]);
        predictedLoad=static_cast<Real>(modelLoad);
    }
    const auto phi=[&](const VectorXd& r,Real l){return .5*(r.squaredNorm()/(config_.equationTolerance*config_.equationTolerance)+
        std::pow(l/config_.loadLineTolerance_V,2));};
    if(!model.allFinite() || !std::isfinite(predictedLoad))
        throw std::runtime_error("nonfinite protected bootstrap model");
    derivative_recovery::DerivativeObservation o;
    o.valid=actual.allFinite()&&std::isfinite(actualLoad);
    o.before=phi(f,load);o.after=phi(actual,actualLoad);o.modelAfter=phi(model,predictedLoad);
    o.physicalGates=infinityNorm(actual)<=coupledEffectiveEquationTolerance(config_,actualLoad) &&
        std::isfinite(actualLoad)&&std::abs(actualLoad)<=config_.loadLineTolerance_V &&
        (!system_.convergenceSatisfied||system_.convergenceSatisfied(candidate.x,candidate.lambda));
    return o;
}

} // namespace vela
