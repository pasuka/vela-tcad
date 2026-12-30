#include "vela/simulation/PopulationCoordinateNewton.h"
#include "vela/solver/PopulationState.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
using namespace vela;

namespace {
ArclengthSystem linearPopulationSystem() {
    ArclengthSystem s;
    s.residual=[](const VectorXd& x,Real v){VectorXd f(3);f<<x[0]-v,x[1]/1e20-2.,x[2]/.01-3.;return f;};
    s.parameterDerivative=[](const VectorXd&,Real){VectorXd f(3);f<<-1.,0.,0.;return f;};
    s.jacobian=[](const VectorXd&,Real){SparseMatrixd j(3,3);j.insert(0,0)=1.;j.insert(1,1)=1e-20;j.insert(2,2)=100.;return j;};
    s.solveJacobian=[](const VectorXd&,Real,const VectorXd& b,VectorXd& y){y=b;y[1]*=1e20;y[2]/=100.;return true;};
    s.columnScales=[](const ArclengthState& x){VectorXd d(4);d<<std::abs(x.x[0])+.025,std::abs(x.x[1]),std::abs(x.x[2]),std::abs(x.lambda)+.025;return d;};
    s.prescribedRows=[](const VectorXd&,Real){return std::vector<int>{};};
    s.makeTrial=[](const ArclengthState& before,const VectorXd& dx,Real dv,Real alpha){
        const auto p=makePopulationTrial(before.x,dx,alpha,{true},{true},PopulationUpdateConfig{});
        return ArclengthTrial{{p.state,before.lambda+p.alpha*dv},p.alpha,
            static_cast<int>(p.protectedElectrons.size()),static_cast<int>(p.protectedHoles.size())};
    };
    return s;
}
ArclengthScalarFunctional linearPort() {
    ArclengthScalarFunctional p;
    p.value=[](const VectorXd& x,Real v){return 1e-7*x[0]+1e-9*x[1]/1e20+1e-9*x[2]/.01+2e-8*v;};
    p.linearize=[](const VectorXd&,Real){ArclengthScalarLinearization a;a.stateDerivative.resize(3);a.stateDerivative<<1e-7,1e-29,1e-7;a.parameterDerivative=2e-8;return a;};
    return p;
}
PrimaryVariableScales refs(){VectorXd d(3);d<<.025,1e20,1e20;return {d,.025,3e-5};}
}

TEST_CASE("Unit primary coordinates preserve physical equations and circuit chain rule",
          "[coupled_load_line][primary_coordinates]") {
    const auto s=linearPopulationSystem();const auto p=linearPort();
    PrimaryVariableCoordinates b(refs());const auto mapped=b.system(s);const auto port=b.port(p);
    ArclengthState x{VectorXd(3),2.};x.x<<1.,1e20,.01;
    const auto u=b.scaled(x);const auto restored=b.physical(u);
    REQUIRE((mapped.residual(u.x,u.lambda)-s.residual(restored.x,restored.lambda)).norm()==0.);
    const auto J=mapped.jacobian(u.x,u.lambda);VectorXd du(3);du<<.5,.25,1e-22;
    const VectorXd expected=s.jacobian(restored.x,restored.lambda)*b.physical(du);
    REQUIRE((J*du-expected).norm()<1e-14);
    REQUIRE((mapped.parameterDerivative(u.x,u.lambda)-s.parameterDerivative(restored.x,restored.lambda)*.025).norm()==0.);
    const auto a=p.linearize(restored.x,restored.lambda),z=port.linearize(u.x,u.lambda);
    REQUIRE((z.stateDerivative.cwiseProduct(du)*3e-5-a.stateDerivative.cwiseProduct(b.physical(du))).norm()<1e-25);
    REQUIRE(z.parameterDerivative*3e-5==Catch::Approx(a.parameterDerivative*.025));
    VectorXd raw(3);raw<<0.,-2e20,-.02;
    const auto t=s.makeTrial(restored,raw,0.,1.);
    const auto mt=mapped.makeTrial(u,b.scaled(raw),0.,1.);
    REQUIRE(mt.protectedElectrons==t.protectedElectrons);
    REQUIRE(mt.protectedHoles==t.protectedHoles);
    const auto actual=b.physical(mt.state);
    REQUIRE(actual.x[1]==Catch::Approx(t.state.x[1]));
    REQUIRE(actual.x[2]==Catch::Approx(t.state.x[2]));
}

TEST_CASE("Standard coupled stop can defer a residual-qualified seed for continuity",
          "[coupled_load_line][primary_coordinates][continuity]") {
    auto s=linearPopulationSystem();
    const auto port=linearPort();
    CoupledLoadLineConfig c;
    c.linearSolver="direct_bordered";
    c.lineSearchMode="full_step";
    c.maxIterations=1;
    ArclengthState seed{VectorXd(3),1.};
    seed.x<<1.,2e20,.03+1e-12;
    const auto control=PopulationCoordinateNewton(s,port.value,c,port).solve(seed,2.25,1e7);
    REQUIRE(control.converged);
    REQUIRE(control.iterations==0);
    int calls=0;
    const auto needsCorrection=[&](const ArclengthState& state) {
        ++calls;
        return std::abs(state.x[2]-.03)>1e-14;
    };
    const auto solve=[&] {
        return PopulationCoordinateNewton(s,port.value,c,port,{},refs(),false,false,
            {},std::nullopt,{},needsCorrection).solve(seed,2.25,1e7);
    };
    const auto result=solve();
    INFO(result.failureReason);
    REQUIRE(result.converged);
    CHECK(result.iterations==1);
    CHECK(std::abs(result.state.x[2]-.03)<1e-14);
    CHECK(calls==2);
    // An existing device gate retains veto power even at the iteration cap.
    s.convergenceSatisfied=[](const VectorXd&,Real){return false;};
    calls=0;
    const auto rejected=solve();
    CHECK_FALSE(rejected.converged);
    CHECK(rejected.iterations==1);
    CHECK(calls==0);
}

TEST_CASE("Unit population solve audits the original system and shares physical load RHS",
          "[coupled_load_line][primary_coordinates]") {
    const auto s=linearPopulationSystem();const auto p=linearPort();
    CoupledLoadLineConfig c;c.linearSolver="direct_bordered";c.lineSearchMode="full_step";
    c.applyDeviceUpdateLimit=false;c.applyVoltageUpdateLimit=false;c.voltageCoefficient=2.;
    c.maxIterations=4;c.equationTolerance=1e-10;c.minimumOriginalCorrections=1;
    ArclengthState seed{VectorXd(3),1.};seed.x<<1.,1e20,.01;
    const auto original=PopulationCoordinateNewton(s,p.value,c,p,{},refs(),false).solve(seed,10.,1e7);
    const auto unit=PopulationCoordinateNewton(s,p.value,c,p,{},refs(),true).solve(seed,10.,1e7);
    INFO(original.failureReason);INFO(unit.failureReason);
    REQUIRE(original.converged);REQUIRE(unit.converged);
    REQUIRE(unit.state.lambda==Catch::Approx((10.-.05)/3.2).margin(1e-12));
    REQUIRE(unit.state.lambda==Catch::Approx(original.state.lambda).margin(1e-12));
    REQUIRE(unit.state.x[1]/1e20==Catch::Approx(2.));
    REQUIRE(unit.state.x[2]==Catch::Approx(.03));
    const auto L=LoadLineResidual::evaluate(2.,unit.state.lambda,1e7,p.value(unit.state.x,unit.state.lambda),10.);
    REQUIRE(unit.loadLineResidual_V==L.voltage_V);
    int audits=0;
    for(const auto& t:unit.trace)if(std::isfinite(t.physicalLinearAbsolute)) {
        ++audits;REQUIRE(t.physicalLinearAbsolute<=1e-8);REQUIRE(t.physicalLinearBackward<=1e-10);
    }
    REQUIRE(audits>0);
    REQUIRE(seed.x[1]==1e20);
}

TEST_CASE("Unavailable native RHS mapping cannot authorize stopping without a valid E",
          "[coupled_load_line][primary_coordinates]") {
    auto s=linearPopulationSystem();auto p=linearPort();
    CoupledLoadLineConfig c;c.linearSolver="direct_bordered";c.lineSearchMode="full_step";c.maxIterations=1;
    c.equationTolerance=1e-30;
    c.enforceLoadLineConvergence=false;
    ArclengthState seed{VectorXd(3),1.};seed.x<<1.,1e20,.01;
    DensityUpdateErrorEvaluator metric=[](const VectorXd&,const VectorXd&,const VectorXd&,Real,Real){DensityUpdateError e;e.valid=false;e.rms=0.;return e;};
    auto result=PopulationCoordinateNewton(s,p.value,c,p,metric,refs(),false,true,{}).solve(seed,10.,1e7);
    REQUIRE_FALSE(result.converged);
    metric=[](const VectorXd&,const VectorXd&,const VectorXd&,Real,Real){DensityUpdateError e;e.valid=true;e.rms=.5;return e;};
    result=PopulationCoordinateNewton(s,p.value,c,p,metric,refs(),false,true,{}).solve(seed,10.,1e7);
    REQUIRE(result.converged);REQUIRE(result.convergenceReason=="native_approx_update");
    REQUIRE(std::isnan(result.trace.back().mappedRhsNorm));
    REQUIRE_FALSE(ApproximateNativeRhsScales{}.available());
}

TEST_CASE("Native population updates respect the enforced load-line tolerance",
          "[coupled_load_line][primary_coordinates]") {
    const auto system = linearPopulationSystem();
    ArclengthScalarFunctional port;
    port.value = [](const VectorXd&, Real voltage) { return 1e-7 * voltage * voltage; };
    port.linearize = [](const VectorXd& state, Real voltage) {
        ArclengthScalarLinearization result;
        result.stateDerivative = VectorXd::Zero(state.size());
        result.parameterDerivative = 2e-7 * voltage;
        return result;
    };
    const DensityUpdateErrorEvaluator metric =
        [](const VectorXd&, const VectorXd&, const VectorXd&, Real, Real) {
            DensityUpdateError error;
            error.valid = true;
            error.rms = 0.5;
            return error;
        };
    CoupledLoadLineConfig config;
    config.linearSolver = "direct_bordered";
    config.lineSearchMode = "full_step";
    config.applyDeviceUpdateLimit = false;
    config.applyVoltageUpdateLimit = false;
    config.maxIterations = 8;
    ArclengthState seed{VectorXd(3), 1.};
    seed.x << 1., 2e20, .03;

    config.enforceLoadLineConvergence = false;
    const auto report = PopulationCoordinateNewton(
        system, port.value, config, port, metric, refs(), true, true).solve(seed, 10., 1e7);
    INFO(report.failureReason);
    REQUIRE(report.converged);
    REQUIRE(report.iterations == 1);
    REQUIRE(std::abs(report.loadLineResidual_V) > config.loadLineTolerance_V);

    config.enforceLoadLineConvergence = true;
    const auto enforce = PopulationCoordinateNewton(
        system, port.value, config, port, metric, refs(), true, true).solve(seed, 10., 1e7);
    INFO(enforce.failureReason);
    REQUIRE(enforce.converged);
    REQUIRE(enforce.iterations > report.iterations);
    REQUIRE(std::abs(enforce.loadLineResidual_V) <= config.loadLineTolerance_V);
}

TEST_CASE("Unit stopping and physical audit share exact assemblies within one target only",
          "[coupled_load_line][primary_coordinates]") {
    auto s=linearPopulationSystem();const auto p=linearPort();
    int jacobians=0,residuals=0,parameterDerivatives=0;
    const auto J=s.jacobian;const auto F=s.residual;const auto dF=s.parameterDerivative;
    s.jacobian=[&](const VectorXd& x,Real v){++jacobians;return J(x,v);};
    s.residual=[&](const VectorXd& x,Real v){++residuals;return F(x,v);};
    s.parameterDerivative=[&](const VectorXd& x,Real v){++parameterDerivatives;return dF(x,v);};
    CoupledLoadLineConfig c;c.linearSolver="direct_bordered";c.lineSearchMode="full_step";
    c.applyDeviceUpdateLimit=false;c.applyVoltageUpdateLimit=false;c.maxIterations=2;
    c.minimumOriginalCorrections=1;
    DensityUpdateErrorEvaluator metric=[](const VectorXd&,const VectorXd&,const VectorXd&,Real,Real){
        DensityUpdateError e;e.valid=true;e.rms=.5;return e;
    };
    ArclengthState seed{VectorXd(3),1.};seed.x<<1.,1e20,.01;
    PopulationCoordinateNewton solver(s,p.value,c,p,metric,refs(),true,true,{1.,1.,1.});
    for(double target:{10.,11.}) {
        const int beforeJ=jacobians,beforeF=residuals,beforeDF=parameterDerivatives;
        const auto result=solver.solve(seed,target,1e7);
        INFO(result.failureReason);REQUIRE(result.converged);
        REQUIRE(result.iterations==1);
        // Initial and final assemblies are shared across the Unit solve,
        // physical audit and mapped stopping check.
        REQUIRE(jacobians-beforeJ==2);
        REQUIRE(parameterDerivatives-beforeDF==2);
        REQUIRE(residuals-beforeF==3);
        REQUIRE(result.trace.front().physicalLinearAbsolute<=1e-8);
        REQUIRE(result.trace.front().physicalLinearBackward<=1e-10);
        REQUIRE(std::abs(result.state.lambda+1e7*p.value(result.state.x,result.state.lambda)-target)<1e-12);
    }
}

TEST_CASE("Population observers receive physical states without changing a solve",
          "[coupled_load_line][primary_coordinates][diagnostic]") {
    const auto s=linearPopulationSystem();const auto p=linearPort();
    CoupledLoadLineConfig c;c.linearSolver="direct_bordered";c.lineSearchMode="full_step";
    c.applyDeviceUpdateLimit=false;c.applyVoltageUpdateLimit=false;c.voltageCoefficient=2.;
    c.maxIterations=4;c.equationTolerance=1e-10;c.minimumOriginalCorrections=1;
    ArclengthState seed{VectorXd(3),1.};seed.x<<1.,1e20,.01;
    for(bool unit:{false,true}) {
        PopulationCoordinateNewton solver(s,p.value,c,p,{},refs(),unit);
        const auto off=solver.solve(seed,10.,1e7);
        int accepted=0,trials=0;
        const auto on=solver.solve(seed,10.,1e7,
            [&](int iteration,const ArclengthState& state) {
                ++accepted;CHECK(iteration==accepted);
                CHECK(state.x[1]==Catch::Approx(2e20));
            },
            [&](const CoupledLoadLineTrial& info,const ArclengthState& state) {
                ++trials;
                CHECK(state.x[1]>1e19);
                const auto load=LoadLineResidual::evaluate(2.,state.lambda,1e7,p.value(state.x,state.lambda),10.);
                CHECK(info.loadResidual_V==Catch::Approx(load.voltage_V).margin(1e-12));
            });
        REQUIRE(on.converged);REQUIRE(off.converged);
        CHECK(on.iterations==off.iterations);CHECK(accepted==on.iterations);CHECK(trials>0);
        CHECK((on.state.x.array()==off.state.x.array()).all());
        CHECK(on.state.lambda==off.state.lambda);
    }
}

TEST_CASE("Population acceptance distinguishes configured and effective modes",
          "[primary_coordinates]") {
    for(bool active:{false,true}) {
        CHECK(effectiveGateMode("off",active)=="off");
        CHECK(effectiveGateMode("report",active)=="report");
        CHECK(effectiveGateMode("enforce",active)==(active?"enforce":"report"));
    }
}

TEST_CASE("Population RHS limits distinguish a joint stop from the absolute floor",
          "[primary_coordinates]") {
    PopulationRhsConvergence c;
    c.enabled=true;
    c.minimum=1e-10;
    c.requireBoth=true;
    const auto nan=std::numeric_limits<Real>::quiet_NaN();
    CHECK(populationStop(c,1e-10,.1,nan,nan).reason.empty());
    CHECK(populationStop(c,1e-11,1.,nan,nan).reason.empty());
    CHECK(populationStop(c,1e-11,.5,nan,nan).reason=="native_approx_both");
    CHECK(populationStop(c,1e-17,nan,nan,nan).reason=="native_approx_rhs_floor");
    CHECK(populationStop(c,nan,.5,nan,nan).failure=="native_rhs_mapping_unavailable");
    c.requireBoth=false;
    CHECK(populationStop(c,1e-11,1.,nan,nan).reason=="native_approx_mapped_rhs");
    c.growth=5.;
    c.maximumQ=100.;
    c.updateMaximum=10.;
    c.updateGrowth=2.;
    CHECK(populationStop(c,101.,.1,nan,nan).failure=="native_rhs_max_q");
    CHECK(populationStop(c,6.,.1,1.,nan).failure=="native_rhs_factor");
    CHECK(populationStop(c,1e-11,11.,1.,nan).failure=="native_update_max");
    CHECK(populationStop(c,1e-11,3.,1.,1.).failure=="native_update_increase");
}

TEST_CASE("Native stopping can defer an update at the same bias in physical coordinates",
          "[primary_coordinates][coupled_load_line]") {
    const auto s = linearPopulationSystem();
    const auto p = linearPort();
    CoupledLoadLineConfig c;
    c.linearSolver = "direct_bordered";
    c.lineSearchMode = "full_step";
    c.maxIterations = 3;
    c.dampingFactor = .5;
    c.enforceLoadLineConvergence = false;
    ArclengthState seed{VectorXd(3), 1.};
    seed.x << 1., 1e20, .01;
    DensityUpdateErrorEvaluator metric = [](const VectorXd&, const VectorXd&, const VectorXd&, Real, Real) {
        DensityUpdateError e;
        e.valid = true;
        e.rms = .5;
        return e;
    };
    auto solve = [&](PopulationCoordinateNewton::ContinuityCorrection review) {
        return PopulationCoordinateNewton(s, p.value, c, p, metric, refs(), true, true,
            {}, std::nullopt, {}, std::move(review)).solve(seed, 10., 1e7);
    };
    const auto baseline = solve({});
    REQUIRE(baseline.converged);
    REQUIRE(baseline.iterations == 1);
    const auto corrected = solve([&](const ArclengthState& state) {
        // The gate sees the actual protected population, not a scaled coordinate.
        return state.x[1] <= baseline.state.x[1];
    });
    INFO(corrected.failureReason);
    REQUIRE(corrected.converged);
    CHECK(corrected.iterations == 2);
    CHECK(std::abs(corrected.state.x[1] - 2e20) < std::abs(baseline.state.x[1] - 2e20));
    CHECK(corrected.equationResidualNorm < baseline.equationResidualNorm);
    // At exhaustion the outer physical audit still owns rejection.
    const auto last = solve([](const ArclengthState&) { return true; });
    CHECK(last.iterations == c.maxIterations);
}

TEST_CASE("Optional population RHS correction cannot lose a converged state",
          "[primary_coordinates]") {
    auto s=linearPopulationSystem();
    auto p=linearPort();
    CoupledLoadLineConfig c;
    c.linearSolver="direct_bordered";
    c.lineSearchMode="full_step";
    c.maxIterations=2;
    c.dampingFactor=.5;
    c.enforceLoadLineConvergence=false;
    ArclengthState seed{VectorXd(3),1.};seed.x<<1.,1e20,.01;
    PopulationRhsConvergence limits;
    limits.enabled=true;
    limits.checkAfterUpdate=true;
    limits.minimum=1e-25;
    auto attempt=[&](bool reject, Real densityCeiling=std::numeric_limits<Real>::infinity()) {
        int calls=0,observed=0;
        DensityUpdateErrorEvaluator metric=[&](const VectorXd&,const VectorXd&,const VectorXd&,Real,Real){
            DensityUpdateError e;e.valid=true;e.rms=(++calls>1 && reject)?2.:.5;return e;
        };
        auto result=PopulationCoordinateNewton(s,p.value,c,p,metric,refs(),false,true,
            {1.,1.,1.},std::nullopt,limits,[&](const ArclengthState& state) {
                return state.x[1] > densityCeiling;
            }).solve(seed,10.,1e7,
                [&](int,const ArclengthState&){++observed;});
        REQUIRE(result.converged);
        CHECK(result.iterations==observed);
        return result;
    };
    const auto kept=attempt(false),reverted=attempt(true);
    REQUIRE(kept.state.x[1] > reverted.state.x[1]);
    const auto invalid=attempt(false, (kept.state.x[1] + reverted.state.x[1]) / 2);
    REQUIRE(invalid.rejectedCorrection);
    CHECK(invalid.convergenceReason.ends_with("_correction_reverted"));
    CHECK(invalid.state.x == reverted.state.x);
    CHECK(kept.convergenceReason.ends_with("_correction_kept"));
    CHECK(reverted.convergenceReason.ends_with("_correction_reverted"));
    CHECK(kept.trace.back().mappedRhsNorm<reverted.trace.back().mappedRhsNorm);
    c.maxIterations=1;
    const auto baseline=attempt(false);
    CHECK(baseline.convergenceReason=="native_approx_update");
    CHECK((reverted.state.x-baseline.state.x).norm()==0.);
    CHECK(reverted.state.lambda==baseline.state.lambda);
    CHECK_FALSE(kept.rejectedCorrection);
    CHECK_FALSE(baseline.rejectedCorrection);
    REQUIRE(reverted.rejectedCorrection);
    CHECK(reverted.rejectedCorrection->stop.empty());
    CHECK(reverted.rejectedCorrection->updateRms==2.);
}

TEST_CASE("A valid update stop cannot retain a correction with growing RHS",
          "[primary_coordinates][coupled_load_line]") {
    auto s=linearPopulationSystem();
    // For t = p/.01 - 1 the cubic Newton orbit is 0 -> 1 -> 0.
    // Both updates qualify, but the second doubles the residual.
    const auto residual=s.residual;
    const auto jacobian=s.jacobian;
    s.residual=[=](const VectorXd& x,Real v) {
        auto f=residual(x,v);
        const Real t=x[2]/.01-1.;
        f[2]=t*t*t-2.*t+2.;
        return f;
    };
    s.jacobian=[=](const VectorXd& x,Real v) {
        auto j=jacobian(x,v);
        const Real t=x[2]/.01-1.;
        j.coeffRef(2,2)=(3.*t*t-2.)/.01;
        return j;
    };
    const auto port=linearPort();
    CoupledLoadLineConfig config;
    config.linearSolver="direct_bordered";
    config.lineSearchMode="full_step";
    config.maxIterations=2;
    config.enforceLoadLineConvergence=false;
    PopulationRhsConvergence limits;
    limits.enabled=true;
    limits.checkAfterUpdate=true;
    DensityUpdateErrorEvaluator metric=[](const VectorXd&,const VectorXd&,const VectorXd&,Real,Real) {
        DensityUpdateError e;
        e.valid=true;
        e.rms=.5;
        return e;
    };
    ArclengthState seed{VectorXd(3),1.};
    seed.x<<1.,2e20,.01;
    // At the first iterate V=1 and R*I=1.24, so voltage limiting stays inactive.
    int observed=0;
    auto result=PopulationCoordinateNewton(s,port.value,config,port,metric,refs(),false,true,
        {1.,1.,1.},std::nullopt,limits).solve(seed,2.24,1e7,
            [&](int,const ArclengthState&){++observed;});
    REQUIRE(result.converged);
    CHECK(result.convergenceReason=="native_approx_update_correction_reverted");
    CHECK(result.iterations==1);
    CHECK(observed==1);
    CHECK(result.state.x[2]==Catch::Approx(.02));
    CHECK(result.trace.back().mappedRhsNorm==Catch::Approx(1.));
    REQUIRE(result.rejectedCorrection);
    const auto& trial=*result.rejectedCorrection;
    CHECK(trial.failure=="optional_rhs_correction_rejected");
    CHECK(trial.stop=="native_approx_update");
    CHECK(trial.mappedRhs==Catch::Approx(2.));
    CHECK(trial.updateRms==.5);
    CHECK(std::abs(trial.loadResidual_V)<1e-10);
}
