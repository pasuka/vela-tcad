#include "vela/solver/NewtonSolver.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

using namespace vela;

namespace {

DeviceMesh twoRegions()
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
    mesh.addRegion(Region{1, "right", "Si", {1}});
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
    SECTION("coordinate mismatch") { json["state_variables"] = "potential_density"; }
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
