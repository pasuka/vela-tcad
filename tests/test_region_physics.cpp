#include "vela/solver/NewtonSolver.h"
#include "vela/io/RegionalFields.h"
#include "vela/solver/GummelSolver.h"
#include "vela/post/RegionalAvalanche.h"
#include <filesystem>
#include <limits>
#include <fstream>
#include <random>
#include <sstream>
#include "vela/equation/AvalancheGeometry.h"
#include "vela/equation/DrivingFields.h"
#include "vela/post/PathIonizationIntegral.h"
#include <algorithm>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

using namespace vela;

namespace {

DeviceMesh twoRegions(const char* right = "Si")
{
    // Triangles share the vertical edge. The right cell has three times
    // the left cell's area, so a half-and-half source split would be wrong.
    DeviceMesh mesh;
    constexpr Real h = 1.e-6;
    mesh.addNode(Node{0, 0., 0.});
    mesh.addNode(Node{1, 0., h});
    mesh.addNode(Node{2, -h, 0.});
    mesh.addNode(Node{3, 3*h, h});
    mesh.addCell(Cell{0, CellType::Tri3, 0, {0,1,2}});
    mesh.addCell(Cell{1, CellType::Tri3, 1, {1,0,3}});
    mesh.addRegion(Region{0, "left", "Si", {0}});
    mesh.addRegion(Region{1, "right", right, {1}});
    mesh.buildEdges();
    return mesh;
}

nlohmann::json localSolver()
{
    return nlohmann::json::parse(R"({
        "recombination": ["srh", "auger"],
        "region_physics": [
            {"name":"left","recombination":["srh"],"tau_n_s":2e-9,"tau_p_s":3e-9,"mun":0.12,"mup":0.04},
            {"name":"right","recombination":["auger"],"auger_cn_m6_per_s":2e-40,
             "auger_cp_m6_per_s":3e-40,"mun":0.06,"mup":0.02}
        ]
    })");
}

} // namespace

TEST_CASE("Regional mixed arithmetic requires an explicit compatible runner", "[region_physics]")
{
    auto solver = localSolver();
    solver["arithmetic_precision"] = "extended80";
    REQUIRE_THROWS_AS(newtonConfigFromJson(solver), std::invalid_argument);
    solver["require_end_to_end_precision"] = true;
    REQUIRE_THROWS_AS(newtonConfigFromJson(solver), std::invalid_argument);
    solver["require_end_to_end_precision"] = false;
    if constexpr (compiledArithmeticPrecision == ArithmeticPrecision::Extended80)
        REQUIRE(newtonConfigFromJson(solver).regionalRecombination.size() == 2);
    else
        REQUIRE_THROWS_AS(newtonConfigFromJson(solver), std::invalid_argument);
    solver["extended80_stage_profile"] = "unsupported";
    REQUIRE_THROWS_AS(newtonConfigFromJson(solver), std::invalid_argument);
    solver.erase("extended80_stage_profile");
    solver["arithmetic_precision"] = "other";
    REQUIRE_THROWS_AS(newtonConfigFromJson(solver), std::invalid_argument);
}

TEST_CASE("Regional SRH retains sub-ulp trap terms before rounding the rate and slope", "[region_physics]")
{
    auto solver = localSolver();
    auto& row = solver["region_physics"][0];
    row["tau_n_s"] = row["tau_p_s"] = 1.;
    const auto cfg = newtonConfigFromJson(solver);
    const auto mesh = twoRegions();
    const detail::RegionalRecombination local(mesh, cfg.sourceConfig());
    const auto& law = local.model(0);
    // Both carrier densities are one. Adding half a binary64 ulp to
    // each density rounds away in double, but affects the final reciprocal.
    constexpr Real trap = 0x1p-53;
    const auto expected = compiledArithmeticPrecision == ArithmeticPrecision::Extended80
        ? std::nextafter(0.5, 0.) : 0.5;
    CHECK(law.srhRateGeneralizedFromExcessProduct(1., 1., 1., trap, trap, 1., 1., 0.) == expected);
    const auto tangent = law.srhRateGeneralizedDerivativesFromExcessProduct(
        1., 1., 1., trap, trap, 1., 1., 0.);
    CHECK(tangent.dRateDExcess == expected);
    // Global QF law remains on its original arithmetic in both binaries.
    auto global = cfg.sourceConfig();
    global.taun = global.taup = 1.;
    CHECK(RecombinationModel(global).srhRateFromExcessProduct(1., 1., 1., trap, 0.) == 0.5);
}

TEST_CASE("Regional source integration preserves asymmetric cell measures and local laws", "[region_physics]")
{
    const auto mesh = twoRegions();
    const auto cfg = newtonConfigFromJson(localSolver());
    const auto rc = cfg.sourceConfig();
    const detail::RegionalRecombination local(mesh, rc);
    const RecombinationModel global(rc);
    const RecombinationPoint point{2.e23,2.e23,4.e23,1.e16,3.e25,1.e25,
        0.8,0.02585,CarrierStatisticsModel::Boltzmann,0.,0.,0.};
    const auto left = local.localRate(2, global, point);
    const auto right = local.localRate(3, global, point);
    REQUIRE(left > 0);
    REQUIRE(right > 0);
    REQUIRE(left != Catch::Approx(right));
    REQUIRE(local.model(0).srhEnabled());
    REQUIRE_FALSE(local.model(0).augerEnabled());
    REQUIRE_FALSE(local.model(1).srhEnabled());
    REQUIRE(local.model(1).config().augerCp == 3.e-40);
    for (Index i : {0, 1})
        CHECK(local.localRate(i, global, point) == Catch::Approx((left + 3*right)/4));
    Real integral = 0;
    for (Index i = 0; i < mesh.numNodes(); ++i)
        integral += mesh.getNode(i).volume * local.localRate(i, global, point);
    CHECK(integral == Catch::Approx(0.5e-12*left + 1.5e-12*right));
}

TEST_CASE("Regional SG mobility and recombination agree with the residual and its tangent", "[region_physics]")
{
    const auto mesh = twoRegions();
    const MaterialDatabase materials;
    const DopingModel doping(mesh.numNodes());
    const auto cfg = newtonConfigFromJson(localSolver());
    const Real vt = constants::kb * 300 / constants::q;
    CoupledDDAssembler dd(mesh, materials, doping, vt, cfg.mobility, cfg.sourceConfig());
    VectorXd x(12);
    x << .01,.02,.03,.04, -.35,-.34,-.32,-.33, .31,.32,.33,.30;
    const auto fluxes = dd.sgEdgeFluxDiagnostics(x, {});
    bool shared = false, left = false, right = false;
    for (const auto& edge : fluxes) {
        if (edge.couple_m <= 0) continue;
        const auto end = std::max(edge.node0, edge.node1);
        const Real mu = end == 2 ? .12 : end == 3 ? .06 : .09;
        CHECK(edge.electronMobility_m2_V_s == Catch::Approx(mu));
        CHECK(edge.holeMobility_m2_V_s == Catch::Approx(mu/3));
        shared |= end == 1;
        left |= end == 2;
        right |= end == 3;
    }
    REQUIRE(shared);
    REQUIRE(left);
    REQUIRE(right);
    const auto rows = dd.carrierContinuityTermDiagnostics(x, {});
    const VectorXd residual = dd.residual(x, {});
    Real net = 0, magnitude = 0;
    for (const auto& row : rows) {
        CHECK(row.electronRecombination == row.holeRecombination);
        CHECK(row.electronRecombination > 0);
        CHECK(residual[4+row.nodeId] == Catch::Approx(row.electronFlux + row.electronRecombination));
        net += row.electronFlux;
        magnitude += std::abs(row.electronFlux);
    }
    CHECK(std::abs(net) < magnitude * 1.e-13);
    const auto jacobian = dd.assembleJacobian(x, {}, false);
    // Resolve weak cross-carrier derivatives against the much larger SG flux.
    const Real h = 1.e-4 * vt;
    for (int k = 0; k < x.size(); ++k) {
        VectorXd dx = VectorXd::Zero(x.size());
        dx[k] = h;
        const VectorXd fd = (dd.residual(x+dx, {}) - dd.residual(x-dx, {})) / (2*h);
        const VectorXd analytic = jacobian.col(k);
        for (int offset : {4, 8}) {
            CAPTURE(k, offset);
            const Real scale = fd.segment(offset,4).norm();
            CHECK((fd-analytic).segment(offset,4).norm() <= 2.e-6 * scale);
        }
    }
}

TEST_CASE("Regional population continuity balances SG flux and has a consistent tangent",
          "[region_physics][population]")
{
    auto json = localSolver();
    json["state_variables"] = "potential_density";
    json["primary_variable_coordinates"] = "unit";
    json["coupled_operator"] = "legacy";
    json["carrier_statistics"] = {{"model", "boltzmann"}};
    const auto cfg = newtonConfigFromJson(json);
    const auto mesh = twoRegions();
    const MaterialDatabase materials;
    const DopingModel doping(mesh.numNodes());
    DDScalingSpec scaling;
    scaling.stateVariables = cfg.stateVariables;
    scaling.enabled = true;
    scaling.V0 = constants::Vt_300;
    scaling.C0 = 1.e21;
    scaling.D0 = .01;
    CoupledDDAssembler dd(mesh, materials, doping, constants::Vt_300, cfg.mobility,
                          cfg.sourceConfig(), {}, {}, {}, {}, scaling);
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(4, 0.01, 0.04);
    state.n = VectorXd::LinSpaced(4, 2.e21, 6.e21);
    state.p = VectorXd::LinSpaced(4, 5.e21, 1.e21);
    const VectorXd x = dd.pack(state);
    const auto rows = dd.carrierContinuityTermDiagnostics(x, {});
    const VectorXd residual = dd.residual(x, {});
    REQUIRE(rows.size() == 4);
    for (const auto& row : rows) {
        CHECK(row.electronRecombination > 0.);
        CHECK(row.electronRecombination == row.holeRecombination);
        CHECK(residual[4+row.nodeId] == Catch::Approx(row.electronFlux + row.electronRecombination));
        CHECK(residual[8+row.nodeId] == Catch::Approx(row.holeFlux + row.holeRecombination));
    }
    const auto J = dd.assembleJacobian(x, {}, false);
    VectorXd dx = x;
    dx.head(4) *= -0.5;
    dx.tail(4) *= -1.;
    const Real h = 1.e-5;
    const VectorXd fd = (dd.residual(x+h*dx, {}) - dd.residual(x-h*dx, {})) / (2*h);
    const VectorXd analytic = J*dx;
    // The packed assembler stores psi/V0. The compensated API takes volts.
    const VectorXd psiV = dd.unpack(x).psi * scaling.V0;
    const VectorXd low = VectorXd::Zero(12);
    SparseMatrixd compensatedJ;
    const auto physical = dd.compensatedPopulationDiagnostics(
        psiV, state.n, state.p, low, {}, false, &compensatedJ);
    for (const auto& row : rows) {
        const auto& term = physical.unconstrainedTerms.at(row.nodeId);
        CHECK(term.electronRecombination == Catch::Approx(row.electronRecombination).epsilon(1.e-11));
        CHECK(term.electronFlux == Catch::Approx(row.electronFlux).epsilon(1.e-11));
        CHECK(term.holeFlux == Catch::Approx(row.holeFlux).epsilon(1.e-11));
    }
    // Isolate the regional sources. The same high population on both sides
    // gives zero excess until the sub-ULP correction is included.
    const Real ni = dd.intrinsicDensity().at(0);
    const VectorXd equilibrium = VectorXd::Constant(4, ni);
    VectorXd tail = VectorXd::Zero(12);
    tail.segment(4,4).setConstant(ni * std::numeric_limits<Real>::epsilon() / 8.);
    REQUIRE(ni + tail[4] == ni);
    const auto excess = dd.compensatedPopulationDiagnostics(
        VectorXd::Zero(4), equilibrium, equilibrium, tail, {}, false);
    const auto deficit = dd.compensatedPopulationDiagnostics(
        VectorXd::Zero(4), equilibrium, equilibrium, -tail, {}, false);
    for (int node : {0, 1, 2}) {
        CHECK(excess.unconstrainedTerms[node].electronRecombination > 0.);
        CHECK(deficit.unconstrainedTerms[node].electronRecombination < 0.);
    }
    // The right-only vertex uses Auger, which may suppress generation.
    CHECK(excess.unconstrainedTerms[3].electronRecombination > 0.);

    // Compensated Newton uses relative population corrections. Perturb both
    // densities independently so a missing Auger or SRH derivative is visible.
    const VectorXd direction = VectorXd::LinSpaced(12, -.7, 1.);
    const auto shifted = [&](Real step) {
        return dd.compensatedPopulationDiagnostics(
            psiV + scaling.V0 * step * direction.head(4),
            state.n + step * state.n.cwiseProduct(direction.segment(4, 4)),
            state.p + step * state.p.cwiseProduct(direction.tail(4)), low, {}, false).residual;
    };
    const VectorXd centered = (shifted(h) - shifted(-h)) / (2*h);
    const VectorXd tangent = compensatedJ * direction;
    for (int block : {0,4,8}) {
        CHECK((tangent-centered).segment(block,4).norm() <= 2.e-6 * centered.segment(block,4).norm());
        CAPTURE(block);
        REQUIRE(fd.segment(block,4).norm() > 0.);
        CHECK((fd-analytic).segment(block,4).norm() <= 2.e-6 * fd.segment(block,4).norm());
    }
}

TEST_CASE("Regional configuration rejects invalid inputs and inactive solver paths", "[region_physics]")
{
    auto json = localSolver();
    auto& row = json["region_physics"][0];
    SECTION("conflicting lifetime aliases") { json["taun"] = 1.e-6; json["tau_n_s"] = 2.e-6; }
    SECTION("incompatible volume") { json["recombination_volume_policy"] = "material_local_box"; }
    SECTION("duplicate") { row["name"] = "right"; }
    SECTION("nonpositive lifetime") { row["tau_n_s"] = 0; }
    SECTION("incomplete mobility") { row.erase("mup"); }
    SECTION("unknown parameter") { row["tau_bad"] = 1.e-9; }
    SECTION("negative Auger coefficient") { row["auger_cn_m6_per_s"] = -1; }
    SECTION("population without Unit coordinates") {
        json["state_variables"] = "potential_density";
        json["coupled_operator"] = "legacy";
        json["carrier_statistics"] = {{"model", "boltzmann"}};
    }
    SECTION("regional population with field-dependent transport") {
        json["state_variables"] = "potential_density";
        json["primary_variable_coordinates"] = "unit";
        json["coupled_operator"] = "legacy";
        json["carrier_statistics"] = {{"model", "boltzmann"}};
        json["mobility"] = {{"model", "masetti"}};
    }
    SECTION("unsupported source") { row["recombination"] = {"avalanche"}; }
    SECTION("unknown mesh region") {
        row["name"] = "missing";
        auto cfg = newtonConfigFromJson(json);
        REQUIRE_THROWS_AS(detail::RegionalRecombination(twoRegions(), cfg.sourceConfig()), std::invalid_argument);
        return;
    }
    REQUIRE_THROWS_AS(newtonConfigFromJson(json), std::invalid_argument);
}

TEST_CASE("Regional deck preserves TCAD units and inherits the global lifetime", "[region_physics]")
{
    const auto deck = nlohmann::json::parse(R"({
        "format_version":2,
        "solver":{"recombination":["srh","auger"], "tau_n_s":4e-7, "tau_p_s":7e-8,
            "region_physics":[{"name":"left","mun_cm2_V_s":810,"mup_cm2_V_s":300,
                "tau_n_s":2e-8,"auger_cn_cm6_per_s":5e-31}]}
    })");
    const auto cfg = newtonConfigFromJson(canonicalizeDeck(deck).at("solver"), parseUnitScalingConfig(deck));
    CHECK(cfg.taun == 4e-7);
    CHECK(cfg.regionalRecombination.at("left").taup == 7e-8);
    CHECK(cfg.regionalRecombination.at("left").taun == 2e-8);
    CHECK(cfg.regionalRecombination.at("left").augerCn == 5e-31);
    CHECK(cfg.mobility.regionMobility.at("left")[0] == 810);
}

TEST_CASE("Local SRH lifetime scaling partitions the integrated loss by area", "[region_physics]")
{
    const auto mesh = twoRegions();
    auto json = localSolver();
    auto& right = json["region_physics"][1];
    right["recombination"] = {"srh"};
    right["tau_n_s"] = 8.e-9;
    right["tau_p_s"] = 12.e-9;
    const auto rc = newtonConfigFromJson(json).sourceConfig();
    const detail::RegionalRecombination local(mesh, rc);
    const RecombinationModel global(rc);
    const RecombinationPoint point{1.e22, 1.e22, 1.e22, 1.e16, 3.e25, 1.e25,
        0.02585 * std::log(1.e12), 0.02585, CarrierStatisticsModel::Boltzmann, 0., 0., 0.};
    const auto leftRate = local.localRate(2, global, point);
    REQUIRE(leftRate > 0);
    CHECK(local.localRate(3, global, point) == Catch::Approx(leftRate / 4));
    CHECK(local.localRate(0, global, point) == Catch::Approx(leftRate * 7 / 16));
}

namespace {

nlohmann::json nonlinearSolver()
{
    return nlohmann::json::parse(R"({
        "recombination":["srh"],
        "srh_doping_dependence":{"enabled":true,"concentration_basis":"total_impurity",
            "electron":{"tau_min_s":0,"tau_max_s":1e-8,"reference_doping_m3":1e22,"gamma":1},
            "hole":{"tau_min_s":0,"tau_max_s":1e-8,"reference_doping_m3":1e22,"gamma":1}},
        "mobility":{"model":"masetti_field","high_field_driving_force":"quasi_fermi_gradient",
            "doping_concentration_basis":"total_impurity","electron_mu_const_m2_V_s":0.12,
            "electron_mumin1_m2_V_s":0,"electron_mumin2_m2_V_s":0,"electron_mu1_m2_V_s":0,
            "electron_cr_m3":1e22,"electron_masetti_alpha":1,"electron_saturation_velocity_m_s":600,
            "electron_field_beta":1},
        "region_physics":[
            {"name":"left","mobility":{"hole_saturation_velocity_m_s":1500}},
            {"name":"right","mobility":{"electron_cr_m3":3e22,"electron_saturation_velocity_m_s":1800},
             "srh_doping_dependence":{"electron":{"reference_doping_m3":3e22},
                                     "hole":{"reference_doping_m3":3e22}}}
        ]
    })");
}

} // namespace

TEST_CASE("Regional SRH uses local doping laws including on the shared boundary", "[region_physics]")
{
    const auto mesh = twoRegions();
    const auto rc = newtonConfigFromJson(nonlinearSolver()).sourceConfig();
    const detail::RegionalRecombination local(mesh, rc);
    const RecombinationModel global(rc);
    const RecombinationPoint point{1.e22, 1.e22, 1.e22, 1.e16, 3.e25, 1.e25,
        0.02585 * std::log(1.e12), 0.02585, CarrierStatisticsModel::Boltzmann, 0., 8.e21, 2.e21};
    CHECK(local.model(0).electronLifetime(0) == Catch::Approx(1.e-8));
    CHECK(local.model(1).holeLifetime(1.e22) == Catch::Approx(7.5e-9));
    const Real rate = local.localRate(2, global, point);
    REQUIRE(rate > 0.);
    CHECK(local.localRate(3, global, point) == Catch::Approx(rate * 2 / 3));
    CHECK(local.localRate(0, global, point) == Catch::Approx(rate * 0.75));
}

TEST_CASE("Regional Masetti and Canali samples preserve edge flux and Jacobian", "[region_physics]")
{
    auto json = nonlinearSolver();
    SECTION("quasi-Fermi drive") {}
    SECTION("electrostatic drive") { json["mobility"]["high_field_driving_force"] = "electric_field"; }
    const auto mesh = twoRegions();
    MaterialDatabase materials;
    DopingModel doping(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i) doping.setNodeDoping(i, 8.e21, 2.e21);
    const auto cfg = newtonConfigFromJson(json);
    const Real vt = constants::kb * 300 / constants::q;
    CoupledDDAssembler dd(mesh, materials, doping, vt, cfg.mobility, cfg.sourceConfig());
    VectorXd x(12);
    x << .01,.02,.03,.04, -.35,-.34,-.32,-.33, .31,.32,.33,.30;
    bool found = false;
    for (const auto& edge : dd.sgEdgeFluxDiagnostics(x, {})) {
        if (std::max(edge.node0, edge.node1) != 1) continue;
        // At 10 kV/m, low-field mobilities 0.06 and 0.09 become
        // 0.03 and 0.06. Averaging before saturation would be wrong.
        CHECK(edge.electronMobility_m2_V_s == Catch::Approx(.045));
        found = true;
    }
    REQUIRE(found);
    const auto jacobian = dd.assembleJacobian(x, {}, false);
    const Real h = 1.e-4 * vt;
    for (int k = 0; k < x.size(); ++k) {
        VectorXd dx = VectorXd::Zero(x.size());
        dx[k] = h;
        const VectorXd fd = (dd.residual(x+dx, {}) - dd.residual(x-dx, {})) / (2*h);
        const VectorXd analytic = jacobian.col(k);
        for (int offset : {4, 8}) {
            CAPTURE(k, offset);
            CHECK((fd-analytic).segment(offset,4).norm() <= 2.e-6 * fd.segment(offset,4).norm());
        }
    }
}

TEST_CASE("Regional nonlinear coefficients reject inactive or invalid laws", "[region_physics]")
{
    auto json = nonlinearSolver();
    auto& row = json["region_physics"][1];
    SECTION("wrong model") { json["mobility"]["model"] = "constant"; }
    SECTION("negative velocity") { row["mobility"]["hole_saturation_velocity_m_s"] = -1; }
    SECTION("unknown mobility key") { row["mobility"]["electron_cr"] = 1; }
    SECTION("nonpositive exponent") { row["mobility"]["electron_masetti_beta"] = 0; }
    SECTION("thermal lifetime with inactive law") { json["srh_doping_dependence"]["enabled"] = false; }
    SECTION("lifetime bounds") { row["srh_doping_dependence"]["hole"]["tau_min_s"] = 1.e-5; }
    SECTION("ambiguous lifetime") { row["tau_n_s"] = 1.e-6; }
    REQUIRE_THROWS_AS(newtonConfigFromJson(json), std::invalid_argument);
}

TEST_CASE("Regional model selection bypasses saturation and doping only on the requested side", "[region_physics]")
{
    const auto mesh = twoRegions();
    auto json = nonlinearSolver();
    auto& left = json["region_physics"][0];
    left["mobility"] = {{"model", "constant"}};
    left["mun"] = 0.12;
    left["mup"] = 0.04;
    left["srh_doping_dependence"] = {{"enabled", false}};
    left["tau_n_s"] = 2.e-8;
    const auto cfg = newtonConfigFromJson(json);
    const detail::RegionalRecombination local(mesh, cfg.sourceConfig());
    CHECK(local.model(0).electronLifetime(1.e22) == Catch::Approx(2.e-8));
    CHECK(local.model(1).electronLifetime(1.e22) == Catch::Approx(7.5e-9));

    MaterialDatabase materials;
    DopingModel doping(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i) doping.setNodeDoping(i, 1.e22, 0.);
    const Real vt = constants::kb * 300 / constants::q;
    CoupledDDAssembler dd(mesh, materials, doping, vt, cfg.mobility, cfg.sourceConfig());
    VectorXd x(12);
    x << .01,.02,.03,.04, -.35,-.34,-.32,-.33, .31,.32,.33,.30;
    bool shared = false;
    for (const auto& edge : dd.sgEdgeFluxDiagnostics(x, {})) {
        if (std::max(edge.node0, edge.node1) != 1) continue;
        CHECK(edge.electronMobility_m2_V_s == Catch::Approx((.12 + .06) / 2));
        shared = true;
    }
    REQUIRE(shared);
    const auto jacobian = dd.assembleJacobian(x, {}, false);
    const Real h = 1.e-4 * vt;
    VectorXd dx = VectorXd::Zero(x.size());
    dx[4] = h;
    const VectorXd fd = (dd.residual(x+dx, {}) - dd.residual(x-dx, {})) / (2*h);
    CHECK(jacobian.coeff(5, 4) == Catch::Approx(fd[5]).epsilon(2.e-6));
}

namespace {

nlohmann::json regionalAvalanche()
{
    auto solver = localSolver();
    // Lower the critical fields for a well-resolved signal on this micron mesh.
    solver["impact_ionization"] = {
        {"model", "van_overstraeten"}, {"generation", "current_density"},
        {"current_approximation", "density_gradient"}, {"driving_force", "electric_field"},
        {"electron_b_low_V_m", 1.e4}, {"hole_b_low_V_m", 1.5e4}};
    solver["region_physics"][0]["impact_ionization"] = {
        {"electron_a_low_m_inv", 1.e6}, {"hole_a_low_m_inv", 2.e6}};
    solver["region_physics"][1]["impact_ionization"] = {{"model", "none"}};
    return solver;
}

} // namespace

TEST_CASE("Regional avalanche partitions SG edge and nodal support by cell area", "[region_physics]")
{
    const auto mesh = twoRegions();
    const auto cfg = newtonConfigFromJson(regionalAvalanche());
    const auto& av = cfg.impactIonization;
    const auto parent = makeImpactIonizationModel(av);
    const auto nodes = detail::buildNodeCellMap(mesh);
    const auto& edges = detail::buildEdgeCellMap(mesh);
    const Real field = 1.e4;
    for (bool electron : {true, false}) {
        const Real alpha = electron ? 1.e6 * std::exp(-1.) : 2.e6 * std::exp(-1.5);
        auto atNode = [&](Index i) {
            return detail::nodeIonizationCoefficient(av, *parent, nodes, mesh, i, field, electron);
        };
        CHECK(atNode(2) == Catch::Approx(alpha));
        CHECK(atNode(3) == 0);
        CHECK(atNode(0) == Catch::Approx(alpha / 4));
        bool shared = false;
        for (Index e = 0; e < mesh.numEdges(); ++e) {
            if (edges[e].size() != 2) continue;
            shared = true;
            CHECK(detail::edgeIonizationCoefficient(av, *parent, edges, mesh, e, field, electron)
                  == Catch::Approx(alpha / 4));
        }
        REQUIRE(shared);
    }
}

TEST_CASE("Regional avalanche Jacobian differentiates the active SG source only", "[region_physics]")
{
    const auto mesh = twoRegions();
    const MaterialDatabase materials;
    const DopingModel doping(mesh.numNodes());
    auto solver = regionalAvalanche();
    SECTION("quasi-Fermi drive") { solver["impact_ionization"]["driving_force"] = "quasi_fermi_gradient"; }
    SECTION("electric field drive") {}
    const auto cfg = newtonConfigFromJson(solver);
    const Real vt = constants::kb * 300 / constants::q;
    CoupledDDAssembler on(mesh, materials, doping, vt, cfg.mobility, cfg.sourceConfig(), {}, cfg.impactIonization);
    CoupledDDAssembler off(mesh, materials, doping, vt, cfg.mobility, cfg.sourceConfig());
    VectorXd x(12);
    x << .01,.02,.03,.04, -.35,-.34,-.32,-.33, .31,.32,.33,.30;
    const VectorXd source = on.impactIonizationSourceResidual(x, {});
    REQUIRE(source.norm() > 0);
    CHECK(source[6] < 0);
    CHECK(source[7] == 0);
    CHECK((source.segment(4,4) - source.segment(8,4)).norm() == 0);
    CHECK((on.residual(x,{}) - off.residual(x,{}) - source).norm() < source.norm()*1.e-10);
    const SparseMatrixd tangent = on.assembleJacobian(x, {}, false) - off.assembleJacobian(x, {}, false);
    constexpr Real step = 2.e-7;
    for (int col = 0; col < 12; ++col) {
        CAPTURE(col);
        const VectorXd delta = step * VectorXd::Unit(12, col);
        const VectorXd fd = (on.impactIonizationSourceResidual(x+delta,{}) -
                             on.impactIonizationSourceResidual(x-delta,{})) / (2*step);
        const VectorXd jac = tangent.col(col);
        CHECK((fd-jac).norm() <= 1.e-5*fd.norm() + 1.e-8*source.norm());
    }
}

TEST_CASE("Regional impact ionization normalizes carrier coefficients once", "[region_physics]")
{
    const auto deck = nlohmann::json::parse(R"({
        "format_version":2, "solver":{
          "impact_ionization":{"model":"van_overstraeten","generation":"current_density",
             "current_approximation":"density_gradient","electron_b_high_V_per_cm":6e5},
          "region_physics":[{"name":"left","impact_ionization":{
             "switch_field_V_per_cm":2e5,"electron_a_high_cm_inv":9e5,
             "electron_a_low_cm_inv":0,"hole_b_low_V_per_cm":1e5}}]
        }
    })");
    const auto cfg = newtonConfigFromJson(canonicalizeDeck(deck).at("solver"), parseUnitScalingConfig(deck));
    const auto& law = *cfg.impactIonization.regionalModels.at("left");
    CHECK(law.electronCoefficient(1.e5) == 0);
    CHECK(law.electronCoefficient(3.e5) == Catch::Approx(9.e5*std::exp(-2.)));
    CHECK(law.holeCoefficient(1.e5) == Catch::Approx(1.582e6*std::exp(-1.)));
}

TEST_CASE("Regional avalanche rejects unsupported operators and invalid coefficients", "[region_physics]")
{
    auto solver = regionalAvalanche();
    auto& parent = solver["impact_ionization"];
    auto& local = solver["region_physics"][0]["impact_ionization"];
    SECTION("missing parent") { solver.erase("impact_ionization"); }
    SECTION("unavailable model") { local["model"] = "selberherr"; }
    SECTION("inactive local law") { local["model"] = "none"; }
    SECTION("negative prefactor") { local["electron_a_low_m_inv"] = -1; }
    SECTION("zero field") { local["hole_b_high_V_m"] = 0; }
    SECTION("switch field") { local["switch_field_V_m"] = -1; }
    SECTION("unknown operand") { local["scale"] = 2; }
    SECTION("different support") { parent["source_volume_policy"] = "edge_box"; }
    SECTION("element operator") { parent["current_approximation"] = "cell_reconstructed"; }
    REQUIRE_THROWS_AS(newtonConfigFromJson(solver), std::invalid_argument);
}

TEST_CASE("A path crossing a disabled region accumulates only the active length", "[region_physics]")
{
    const auto mesh = twoRegions();
    auto solver = regionalAvalanche();
    // Equal alpha_n and alpha_p make the coupled path integral exactly alpha * L.
    solver["impact_ionization"]["hole_b_low_V_m"] = 1.e4;
    solver["region_physics"][0]["impact_ionization"]["hole_a_low_m_inv"] = 1.e6;
    const auto cfg = newtonConfigFromJson(solver);
    const auto& av = cfg.impactIonization;
    const auto parent = makeImpactIonizationModel(av);
    std::vector<PathIonizationSegment> path(2);
    for (Index i = 0; i < path.size(); ++i) {
        const auto& law = detail::cellIonizationLaw(av, *parent, mesh, mesh.getCell(i));
        path[i].length = (i == 0 ? 1.e-6 : 3.e-6);
        path[i].electronAlpha = law.electronCoefficient(1.e4);
        path[i].holeAlpha = law.holeCoefficient(1.e4);
    }
    CHECK(path[1].electronAlpha == 0.);
    CHECK(path[1].holeAlpha == 0.);
    for (int order = 0; order < 2; ++order) {
        const auto integral = integrateIonizationPath(path);
        CHECK(integral.electron == Catch::Approx(std::exp(-1.)));
        CHECK(integral.hole == Catch::Approx(std::exp(-1.)));
        std::reverse(path.begin(), path.end());
    }
}

TEST_CASE("Isothermal silicon populations invert and differentiate over four temperatures",
          "[isothermal][statistics]")
{
    const MaterialDatabase database;
    for (Real t : {250., 300., 350., 400.}) {
        CAPTURE(t);
        const Real vt = constants::kb * t / constants::q;
        const auto si = database.getMaterial("Si", t);
        const Real ni = si.ni, nc = *si.Nc_m3, nv = *si.Nv_m3;
        const auto ref = database.getMaterial("Si");
        CHECK(nc / *ref.Nc_m3 == Catch::Approx(std::pow(t / 300., 1.5)).epsilon(1.e-10));
        CHECK(nv / *ref.Nv_m3 == Catch::Approx(std::pow(t / 300., 1.5)).epsilon(1.e-10));
        CHECK(ni == Catch::Approx(std::sqrt(nc * nv) * std::exp(-*si.bandgap_eV / (2 * vt))).epsilon(1.e-8));
        for (const auto model : {"boltzmann", "fermi_dirac"}) {
            CarrierStatisticsConfig cfg;
            cfg.model = model;
            for (Real eta : {-22., -2., 0., 5.}) {
                CAPTURE(model, eta);
                const Real qn = vt * (std::log(ni / nc) - eta);
                const Real qp = vt * (eta - std::log(ni / nv));
                auto n = [&](Real x) { return electronDensity(ni, nc, 0., x, vt, cfg); };
                auto p = [&](Real x) { return holeDensity(ni, nv, 0., x, vt, cfg); };
                CHECK(electronQuasiFermiPotential(ni, nc, 0., n(qn), vt, cfg) == Catch::Approx(qn).margin(1.e-10));
                CHECK(holeQuasiFermiPotential(ni, nv, 0., p(qp), vt, cfg) == Catch::Approx(qp).margin(1.e-10));
                const Real h = vt * 1.e-4;
                CHECK(-electronDensityDerivativeEta(ni, nc, 0., qn, vt, cfg) / vt ==
                      Catch::Approx((n(qn + h) - n(qn - h)) / (2 * h)).epsilon(1.e-5));
                CHECK(holeDensityDerivativeEta(ni, nv, 0., qp, vt, cfg) / vt ==
                      Catch::Approx((p(qp + h) - p(qp - h)) / (2 * h)).epsilon(1.e-5));
                if (eta == -22.) {
                    CHECK(n(qn) == Catch::Approx(nc * std::exp(eta)).epsilon(1.e-8));
                    CHECK(p(qp) == Catch::Approx(nv * std::exp(eta)).epsilon(1.e-8));
                }
            }
            for (Real net : {-1.e26, 1.e26}) {
                const auto eq = equilibriumCarrierState(net, ni, nc, nv, vt, cfg);
                CHECK(eq.n - eq.p == Catch::Approx(net).epsilon(1.e-8));
                CHECK(eq.n > 0.);
                CHECK(eq.p > 0.);
            }
        }
    }
}

TEST_CASE("Regional SRH lifetime and ionization use the same lattice temperature",
          "[region_physics][isothermal]")
{
    for (Real t : {250., 300., 350., 400.}) {
        CAPTURE(t);
        auto json = regionalAvalanche();
        json["temperature_K"] = t;
        json["srh_doping_dependence"] = {{"enabled", false}, {"temperature_dependence", true},
            {"electron_temperature_exponent", -1.5}, {"hole_temperature_exponent", 2.}};
        json["region_physics"][0]["srh_doping_dependence"] = {{"electron_temperature_exponent", -1.}};
        const auto cfg = newtonConfigFromJson(json);
        CHECK(cfg.regionalRecombination.at("right").srhDopingDependence.electronTemperatureExponent == -1.5);
        const auto& left = cfg.regionalRecombination.at("left");
        auto law = cfg.sourceConfig();
        law.regions.clear();
        law.taun = left.taun;
        law.taup = left.taup;
        law.srhDopingDependence = left.srhDopingDependence;
        const RecombinationModel srh(law);
        CHECK(srh.electronLifetime(0.) == Catch::Approx(2.e-9 * 300. / t).epsilon(1.e-8));
        CHECK(srh.holeLifetime(0.) == Catch::Approx(3.e-9 * t * t / 90000.).epsilon(1.e-8));
        const Real scale = .063 * constants::q / (2 * constants::kb);
        const Real gamma = std::tanh(scale / 300.) / std::tanh(scale / t);
        const auto& av = cfg.impactIonization;
        CHECK(av.temperature_K == t);
        CHECK(av.regionalModels.at("left")->electronCoefficient(1.e4) ==
              Catch::Approx(1.e6 * gamma * std::exp(-gamma)).epsilon(1.e-8));
        auto inactive = json;
        inactive["srh_doping_dependence"]["temperature_dependence"] = false;
        CHECK_THROWS_AS(newtonConfigFromJson(inactive), std::invalid_argument);
        json["impact_ionization"]["temperature_K"] = t + 1.;
        CHECK_THROWS_AS(newtonConfigFromJson(json), std::invalid_argument);
    }
}

TEST_CASE("Si-side VTU fields are independent of insulator carrier potentials", "[region_physics]")
{
    const auto mesh = twoRegions(GENERATE("Gas", "SiO2"));
    const auto cells = detail::buildNodeCellMap(mesh);
    for (Real ambient : {-12., 0., 5.}) {
        auto potential = [&](Index i) {
            const auto& node = mesh.getNode(i);
            return i == 3 ? ambient : 2. * node.x - 3. * node.y;
        };
        const auto field = detail::computeNodeWeightedLeastSquaresGradients(
            mesh, cells, potential, true);
        for (Index i : {0, 1, 2}) {
            CHECK(field[i].x() == Catch::Approx(2.));
            CHECK(field[i].y() == Catch::Approx(-3.));
        }
    }
}


TEST_CASE("SRH fields preserve interface sides and exclude inactive materials", "[region_physics][vtu]")
{
    auto mesh = twoRegions();
    auto config = newtonConfigFromJson(localSolver()).sourceConfig();
    bool rightEnabled = false;
    SECTION("two distinct lifetimes") {
        auto& right = config.regions.at("right");
        right.mechanisms = {"srh"};
        right.taun = 9.e-9;
        rightEnabled = true;
    }
    SECTION("Auger only on right") {}
    SECTION("dielectric on right") {
        mesh = twoRegions("SiO2");
        config.regions.clear();
        config.taun = 2.e-9;
    }
    const auto materials = detail::buildCellMaterials(mesh, MaterialDatabase{}, 300.);
    const RegionalFields fields(mesh, materials, config, [](const Region&) { return true; });
    VtuWriter writer(mesh);
    TdrFieldSelection selection({"eLifetime"});
    fields.lifetimes(writer, selection, RecombinationModel(config), [](const auto& model, Index) {
        return std::array{model.electronLifetime(0.), model.holeLifetime(0.)};
    });
    REQUIRE(selection.undelivered().empty());
    REQUIRE(writer.pointArrayNames().empty());
    const auto xml = writer.render();
    REQUIRE(xml.find("hLifetime") == std::string::npos);
    for (int side : {0, 1}) {
        const auto name = "RegionPoint:" + std::to_string(side) + ":eLifetime";
        const auto pos = xml.find("Name=\"" + name + "\"");
        if (side && !rightEnabled) {
            REQUIRE(pos == std::string::npos);
            continue;
        }
        REQUIRE(pos != std::string::npos);
        REQUIRE(xml.find("Unit:" + name) != std::string::npos);
        std::istringstream values(xml.substr(xml.find('>', pos) + 1));
        for (int vertex = 0; vertex < 3; ++vertex) {
            double seconds = 0.;
            REQUIRE(static_cast<bool>(values >> seconds));
            CHECK(seconds == Catch::Approx(side == 0 ? 2.e-9 : 9.e-9));
        }
    }
}


TEST_CASE("Regional VTU exports local mobility and conserves the shared SG source", "[region_physics][vtu]")
{
    const auto mesh = twoRegions();
    const auto cfg = newtonConfigFromJson(regionalAvalanche());
    const MaterialDatabase materials;
    const DopingModel doping(mesh.numNodes());
    const auto count = mesh.numNodes();
    DDSolution sol;
    sol.psi = sol.phin = sol.phip = VectorXd::Zero(count);
    sol.psi << .01, .02, .03, .04;
    sol.phin << -.35, -.34, -.32, -.33;
    sol.phip << .31, .32, .33, .30;
    sol.n = sol.p = VectorXd::Constant(count, 1.e22);
    const auto path = std::filesystem::temp_directory_path() /
        ("regional-fields-" + std::to_string(std::random_device{}()) + ".vtu");
    DDSolutionVtkOptions options;
    options.format = "vtu";
    options.fields = {"eMobility", "eLifetime", "AvalancheGeneration", "srhRecombination", "AugerRecombination"};
    std::vector<std::string> skipped;
    options.skippedFields = &skipped;
    writeDDSolutionVTK(path.string(), mesh, materials, doping, sol, cfg.mobility, cfg.sourceConfig(),
                       cfg.impactIonization, {}, 300., {}, {}, nullptr, false, &options);
    std::ifstream file(path);
    const std::string xml{std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
    file.close();
    std::filesystem::remove(path);
    REQUIRE(skipped.empty());
    const auto values = [&](const std::string& name) {
        const auto pos = xml.find("Name=\"" + name + "\"");
        REQUIRE(pos != std::string::npos);
        std::istringstream stream(xml.substr(xml.find('>', pos) + 1));
        std::array<Real, 3> data;
        for (auto& value : data) REQUIRE(static_cast<bool>(stream >> value));
        return data;
    };
    for (auto v : values("RegionPoint:0:eMobility")) CHECK(v == Catch::Approx(1200.));
    for (auto v : values("RegionPoint:1:eMobility")) CHECK(v == Catch::Approx(600.));
    for (auto v : values("RegionPoint:0:eLifetime")) CHECK(v == Catch::Approx(2.e-9));
    CHECK(xml.find("RegionPoint:1:eLifetime") == std::string::npos);
    CHECK(xml.find("RegionPoint:1:srhRecombination") == std::string::npos);
    CHECK(xml.find("RegionPoint:0:AugerRecombination") == std::string::npos);
    for (auto v : values("RegionPoint:1:AvalancheGeneration")) CHECK(v == 0.);
    const auto active = values("RegionPoint:0:AvalancheGeneration");
    CHECK(active[0] + active[1] + active[2] > 0.);
}

TEST_CASE("Directional regional avalanche shares recover the original endpoint integrals", "[region_physics]")
{
    const auto mesh = twoRegions();
    const auto edges = detail::buildEdgeCellMap(mesh);
    const auto av = newtonConfigFromJson(regionalAvalanche()).impactIonization;
    const auto parent = makeImpactIonizationModel(av);
    detail::SgEdgeCurrentAvalancheSourceRecord record;
    const auto shared = std::find_if(edges.begin(), edges.end(), [](const auto& ids) { return ids.size() == 2; });
    REQUIRE(shared != edges.end());
    record.edgeId = static_cast<Index>(shared - edges.begin());
    const auto& edge = mesh.getEdge(record.edgeId);
    record.node0 = edge.n0;
    record.node1 = edge.n1;
    record.electronImpactField = record.holeImpactField = 1.e4;
    record.electronAlpha = detail::edgeIonizationCoefficient(av, *parent, edges, mesh, record.edgeId, 1.e4, true);
    record.holeAlpha = detail::edgeIonizationCoefficient(av, *parent, edges, mesh, record.edgeId, 1.e4, false);
    record.electronNode0SourceIntegral = 3.;
    record.electronNode1SourceIntegral = 7.;
    record.holeNode0SourceIntegral = 11.;
    record.holeNode1SourceIntegral = 1.;
    record.edgeSourceIntegral = 22.;
    const auto parts = detail::regionalAvalancheIntegrals(mesh, edges, av, *parent, {record});
    CHECK(parts.at({0, edge.n0}) == Catch::Approx(14.));
    CHECK(parts.at({0, edge.n1}) == Catch::Approx(8.));
    CHECK(parts.at({1, edge.n0}) == 0.);
    CHECK(parts.at({1, edge.n1}) == 0.);
}
