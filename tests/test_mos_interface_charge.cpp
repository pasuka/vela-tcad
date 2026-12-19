#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <nlohmann/json.hpp>
#include <cmath>

#include "vela/core/PhysicalConstants.h"
#include "vela/core/UnitScaling.h"
#include "vela/equation/CoupledDDAssembler.h"
#include "vela/equation/DDAssembler.h"
#include "vela/equation/ChargeAssembly.h"
#include "vela/equation/SurfaceFields.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/physics/DopingModel.h"
#include "vela/simulation/ConfigParsing.h"

using namespace vela;

namespace {

DeviceMesh makeMOSInterfaceMesh()
{
    DeviceMesh mesh;
    const double L = 1.0e-6;

    Node n0; n0.id = 0; n0.x = 0.0; n0.y = 0.0; mesh.addNode(n0);
    Node n1; n1.id = 1; n1.x = L;   n1.y = 0.0; mesh.addNode(n1);
    Node n2; n2.id = 2; n2.x = 0.0; n2.y = L;   mesh.addNode(n2);
    Node n3; n3.id = 3; n3.x = L;   n3.y = L;   mesh.addNode(n3);

    Cell c0; c0.id = 0; c0.type = CellType::Tri3; c0.region_id = 0; c0.node_ids = {0, 1, 2};
    mesh.addCell(c0);
    Cell c1; c1.id = 1; c1.type = CellType::Tri3; c1.region_id = 1; c1.node_ids = {1, 3, 2};
    mesh.addCell(c1);

    Region silicon; silicon.id = 0; silicon.name = "silicon"; silicon.material = "Si"; silicon.cell_ids = {0};
    mesh.addRegion(silicon);
    Region oxide; oxide.id = 1; oxide.name = "oxide"; oxide.material = "SiO2"; oxide.cell_ids = {1};
    mesh.addRegion(oxide);

    mesh.buildEdges();
    return mesh;
}

DopingModel makeZeroDoping(const DeviceMesh& mesh)
{
    return DopingModel::fromMeshAndRegions(
        mesh,
        {RegionDopingSpec{"silicon", 0.0, 0.0}, RegionDopingSpec{"oxide", 0.0, 0.0}});
}

} // namespace

TEST_CASE("DDAssembler: Poisson substep includes MOS interface sheet charge", "[interface][gummel][charge]")
{
    DeviceMesh mesh = makeMOSInterfaceMesh();
    MaterialDatabase matdb;
    DopingModel doping = makeZeroDoping(mesh);

    const int N = static_cast<int>(mesh.numNodes());
    const VectorXd n = VectorXd::Zero(N);
    const VectorXd p = VectorXd::Zero(N);
    const VectorXd psi = VectorXd::Zero(N);

    DDAssembler neutral(mesh, matdb, doping, constants::Vt_300, 1.0e-7, 1.0e-7);
    neutral.assemblePoissonWithCarriers(n, p, psi);

    const Real sheet = 2.0e15;
    DDAssembler charged(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        1.0e-7,
        1.0e-7,
        {},
        {InterfaceSheetChargeSpec{"silicon", "oxide", sheet}});
    charged.assemblePoissonWithCarriers(n, p, psi);

    const Real expectedEndpointCharge = constants::q * sheet * std::sqrt(2.0) * 1.0e-6 * 0.5;
    REQUIRE(charged.rhs()(1) - neutral.rhs()(1) == Catch::Approx(expectedEndpointCharge).epsilon(1e-12));
    REQUIRE(charged.rhs()(2) - neutral.rhs()(2) == Catch::Approx(expectedEndpointCharge).epsilon(1e-12));
    REQUIRE(charged.rhs()(0) - neutral.rhs()(0) == Catch::Approx(0.0).margin(1e-30));
    REQUIRE(charged.rhs()(3) - neutral.rhs()(3) == Catch::Approx(0.0).margin(1e-30));
}

TEST_CASE("Poisson electron volume overrides leave hole dopant and transport measures intact",
          "[interface][coupled][charge]")
{
    const auto mesh = makeMOSInterfaceMesh();
    const MaterialDatabase materials;
    auto doping = makeZeroDoping(mesh);
    constexpr int node = 1;
    doping.setNodeDoping(node, 1.0e16, 0.0);
    const auto make = [&](bool overrideElectron) {
        DDScalingSpec scaling;
        scaling.regionResolvedInterfaceAssembly.poissonElectronTransportNodeVolume = overrideElectron;
        return CoupledDDAssembler(mesh, materials, doping, constants::Vt_300,
            MobilityModelConfig{}, recombinationModelConfig({"none"}), {}, {}, {}, {}, scaling);
    };
    const auto global = make(false);
    const auto split = make(true);
    CoupledDDState state;
    state.psi = VectorXd::Zero(4);
    state.phin = VectorXd::LinSpaced(4, -0.009, 0.01);
    state.phip = VectorXd::LinSpaced(4, 0.006, -0.008);
    const auto x = global.pack(state);
    const auto before = global.poissonTermDiagnostics(x, {})[node];
    const auto after = split.poissonTermDiagnostics(x, {})[node];
    // Only one of the two equal triangles conducts. Its barycentric share
    // is one third of the silicon area, independent of the mesh dual.
    const Real share = 0.5e-12 / 3.0;
    const Real expected = constants::q * split.electronDensity(x)(node) * share;
    REQUIRE(expected > 0.0);
    REQUIRE(after.electronCharge == Catch::Approx(expected).epsilon(1e-12));
    REQUIRE(before.electronCharge > after.electronCharge);
    REQUIRE(before.holeCharge == after.holeCharge);
    REQUIRE(before.dopingCharge == after.dopingCharge);
    const VectorXd delta = split.residual(x, {}) - global.residual(x, {});
    REQUIRE(delta(node) == Catch::Approx(expected - before.electronCharge).epsilon(1e-12));
    REQUIRE(delta.tail(8).isZero(0.0));
    const auto jac = split.assembleJacobian(x, {});
    REQUIRE(jac.coeff(node, 4 + node) == Catch::Approx(-expected / constants::Vt_300).epsilon(1e-12));
}

TEST_CASE("CoupledDDAssembler: Newton Poisson residual consumes fixed trap occupancy", "[interface][newton][charge]")
{
    DeviceMesh mesh = makeMOSInterfaceMesh();
    MaterialDatabase matdb;
    DopingModel doping = makeZeroDoping(mesh);

    CoupledDDAssembler neutral(mesh, matdb, doping, constants::Vt_300, 1.0e-7, 1.0e-7);
    CoupledDDAssembler trapped(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        1.0e-7,
        1.0e-7,
        {},
        {InterfaceSheetChargeSpec{"silicon", "oxide", 0.0, 0.0, 4.0e15, 0.25}});

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::Zero(N);
    state.phin = VectorXd::Zero(N);
    state.phip = VectorXd::Zero(N);
    CoupledDDBoundaryConditions bcs;

    const VectorXd r0 = neutral.residual(neutral.pack(state), bcs);
    const VectorXd r1 = trapped.residual(trapped.pack(state), bcs);

    const Real effectiveSheet = 1.0e15;
    const Real expectedEndpointResidualShift = -constants::q * effectiveSheet * std::sqrt(2.0) * 1.0e-6 * 0.5;
    REQUIRE(r1(1) - r0(1) == Catch::Approx(expectedEndpointResidualShift).epsilon(1e-12));
    REQUIRE(r1(2) - r0(2) == Catch::Approx(expectedEndpointResidualShift).epsilon(1e-12));
}

TEST_CASE("CoupledDDAssembler: Poisson term diagnostics close production rows",
          "[interface][newton][diagnostic]")
{
    DeviceMesh mesh = makeMOSInterfaceMesh();
    MaterialDatabase matdb;
    DopingModel doping = makeZeroDoping(mesh);
    CoupledDDAssembler assembler(
        mesh, matdb, doping, constants::Vt_300, 1.0e-7, 1.0e-7, {},
        {InterfaceSheetChargeSpec{
            "silicon", "oxide", 2.0e15, 0.0, 4.0e15, 0.25}});

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.05, 0.10);
    state.phin = VectorXd::Zero(N);
    state.phip = VectorXd::Zero(N);
    CoupledDDBoundaryConditions bcs;
    bcs.psi[0] = 0.025;
    const VectorXd x = assembler.pack(state);
    const VectorXd production = assembler.residual(x, bcs);
    const auto rows = assembler.poissonTermDiagnostics(x, bcs);
    VectorXd suppliedN(N);
    VectorXd suppliedP(N);
    for (const auto& row : rows) {
        suppliedN(static_cast<int>(row.nodeId)) =
            row.reconstructedElectronDensity;
        suppliedP(static_cast<int>(row.nodeId)) =
            row.reconstructedHoleDensity;
    }
    const auto mappedRows = assembler.poissonTermDiagnostics(
        x, bcs, suppliedN, suppliedP);

    REQUIRE(rows.size() == static_cast<std::size_t>(N));
    for (const auto& row : rows) {
        const Real componentSum =
            row.dielectricFlux + row.electronCharge + row.holeCharge +
            row.dopingCharge + row.fixedInterfaceCharge +
            row.boundaryReplacement;
        REQUIRE(row.productionResidual == Catch::Approx(
            production(static_cast<int>(row.nodeId))).epsilon(1.0e-13));
        REQUIRE(componentSum == Catch::Approx(row.productionResidual)
            .epsilon(1.0e-13).margin(1.0e-30));
        REQUIRE(std::abs(row.closureError) <= 1.0e-30);
    }
    REQUIRE(rows[0].constrained);
    REQUIRE(rows[0].boundaryReplacement != 0.0);
    REQUIRE_FALSE(rows[1].constrained);
    REQUIRE(rows[1].fixedInterfaceCharge != 0.0);
    REQUIRE(rows[2].fixedInterfaceCharge != 0.0);
    for (const auto& row : mappedRows) {
        if (row.intrinsicDensity == 0.0 ||
            row.suppliedElectronDensity <= 0.0 ||
            row.suppliedHoleDensity <= 0.0) {
            REQUIRE_FALSE(row.hasSuppliedCarrierState);
            continue;
        }
        REQUIRE(row.hasSuppliedCarrierState);
        REQUIRE(row.electronQuasiFermiMappingError ==
                Catch::Approx(0.0).margin(2.0e-12));
        REQUIRE(row.holeQuasiFermiMappingError ==
                Catch::Approx(0.0).margin(2.0e-12));
    }
}

TEST_CASE("ConfigParsing: interface trap occupancy outside unit interval is rejected", "[interface][traps][config]")
{
    const nlohmann::json cfg = {
        {"interfaces", {{{"regions", {"silicon", "oxide"}},
                         {"trap_density_m2", 1.0e15},
                         {"trap_occupancy", -0.1}}}}
    };

    REQUIRE_THROWS_WITH(
        parseInterfaceSheetChargeSpecs(cfg),
        Catch::Matchers::ContainsSubstring("trap_occupancy must be in [0, 1]"));
}


TEST_CASE("ConfigParsing: interface region selectors validate preferred and legacy forms", "[interface][config]")
{
    const nlohmann::json preferred = {
        {"interfaces", {{{"regions", {"silicon", "oxide", "metal"}},
                         {"fixed_charge_m2", 1.0e14}}}}
    };
    REQUIRE_THROWS_WITH(
        parseInterfaceSheetChargeSpecs(preferred),
        Catch::Matchers::ContainsSubstring("interface regions must contain exactly two names"));

    const nlohmann::json legacy = {
        {"interfaces", {{{"region0", "silicon"},
                         {"region1", "oxide"},
                         {"sheet_charge_m2", 2.0e14}}}}
    };
    const auto specs = parseInterfaceSheetChargeSpecs(legacy);
    REQUIRE(specs.size() == 1);
    REQUIRE(specs[0].region0 == "silicon");
    REQUIRE(specs[0].region1 == "oxide");
    REQUIRE(specs[0].sheetCharge == Catch::Approx(2.0e14));
}

TEST_CASE("ConfigParsing unit_scaling keeps cm^-2 interface charge internal",
          "[interface][config][scaling]")
{
    const nlohmann::json cfg = {
        {"scaling", {{"mode", "unit_scaling"}}},
        {"interfaces", {{{"regions", {"silicon", "oxide"}},
                         {"sheet_charge_m2", 2.0e11},
                         {"fixed_charge_m2", -3.0e11},
                         {"trap_density_m2", 4.0e11},
                         {"trap_occupancy", 0.25}}}}
    };

    const auto specs = parseInterfaceSheetChargeSpecs(cfg, parseUnitScalingConfig(cfg));
    REQUIRE(specs.size() == 1);
    REQUIRE(specs[0].sheetCharge == Catch::Approx(2.0e11));
    REQUIRE(specs[0].fixedCharge == Catch::Approx(-3.0e11));
    REQUIRE(specs[0].trapDensity == Catch::Approx(4.0e11));
    REQUIRE(specs[0].trapOccupancy == Catch::Approx(0.25));
}

TEST_CASE("ConfigParsing: duplicate region fixed charge sources are rejected", "[interface][config]")
{
    const nlohmann::json cfg = {
        {"doping", {{{"region", "silicon"},
                     {"donors", 0.0},
                     {"acceptors", 0.0},
                     {"fixed_charge_m3", 1.0e20}}}},
        {"regions", {{{"name", "silicon"},
                      {"material", "Si"},
                      {"fixed_charge_m3", 2.0e20}}}}
    };

    REQUIRE_THROWS_WITH(
        parseRegionFixedChargeSpecs(cfg),
        Catch::Matchers::ContainsSubstring("duplicate fixed_charge_m3 for region 'silicon'"));
}

TEST_CASE("ConfigParsing: trap occupancy requires density and is always bounded", "[interface][traps][config]")
{
    const nlohmann::json missingDensity = {
        {"interfaces", {{{"regions", {"silicon", "oxide"}},
                         {"fixed_charge_m2", 1.0e14},
                         {"trap_occupancy", 0.5}}}}
    };
    REQUIRE_THROWS_WITH(
        parseInterfaceSheetChargeSpecs(missingDensity),
        Catch::Matchers::ContainsSubstring("trap_occupancy requires trap_density_m2"));

    const nlohmann::json outOfRangeWithoutCharge = {
        {"interfaces", {{{"regions", {"silicon", "oxide"}},
                         {"trap_density_m2", 1.0e15},
                         {"trap_occupancy", 1.1}}}}
    };
    REQUIRE_THROWS_WITH(
        parseInterfaceSheetChargeSpecs(outOfRangeWithoutCharge),
        Catch::Matchers::ContainsSubstring("trap_occupancy must be in [0, 1]"));
}

TEST_CASE("Interface projections are invariant under rigid transforms and renumbering",
          "[interface][surface][phase16]")
{
    // Two transport regions share different sides of a triangular dielectric.
    // The potential gradient along the local axes is (3,4) V/um.
    for (const auto angle : {0., .37, 1.5707963267948966}) {
        for (const int sign : {-1, 1}) {
            for (const bool flip : {false, true}) {
                CAPTURE(angle, sign, flip);
                DeviceMesh mesh;
                VectorXd psi(5);
                const auto id = [&](Index i) -> Index { return flip ? 4-i : i; };
                const std::array<Point2,5> points{Point2{0,0}, Point2{1,0}, Point2{0,1},
                                                  Point2{0,-1}, Point2{-1,0}};
                for (Index i=0; i<5; ++i) {
                    const auto& p = points[id(i)];
                    Node node;
                    node.id = i;
                    node.x = (std::cos(angle)*p.x() - sign*std::sin(angle)*p.y())*1e-6;
                    node.y = (std::sin(angle)*p.x() + sign*std::cos(angle)*p.y())*1e-6;
                    mesh.addNode(node);
                    psi[i] = 3*p.x() + 4*p.y();
                }
                auto add = [&](Index i, Index a, Index b, Index c) {
                    Cell cell;
                    cell.id=i; cell.region_id=i; cell.type=CellType::Tri3;
                    if (sign < 0) std::swap(a,b);
                    cell.node_ids={id(a),id(b),id(c)};
                    mesh.addCell(cell);
                };
                add(0,0,1,2); add(1,1,0,3); add(2,0,2,4);
                mesh.addRegion({0,"ox","SiO2",{0}});
                mesh.addRegion({1,"bottom","Si",{1}});
                mesh.addRegion({2,"left","Si",{2}});
                mesh.buildEdges();
                const auto edges = detail::buildEdgeCellMap(mesh);
                const auto mats = detail::buildCellMaterials(mesh, MaterialDatabase{}, 300.);
                auto cfg = mobilityModelConfigFromJson(nlohmann::json{
                    {"model","masetti_lombardi"},
                    {"surface", {{"region_pairs", nlohmann::json::array({{"bottom","ox"},{"left","ox"}})}}}});
                detail::updateSurfaceMobilityCellGeometry(cfg,mesh,edges,psi,1.,&mats);
                const Point2 gradient{(3*std::cos(angle)-sign*4*std::sin(angle))*1e6,
                                      (3*std::sin(angle)+sign*4*std::cos(angle))*1e6};
                for (Index i : {1,2}) {
                    const Point2 normal{cfg.surface.cellNormalX[i],cfg.surface.cellNormalY[i]};
                    const Real expected = i==1 ? 4e6 : 3e6;
                    CHECK(cfg.surface.cellNormalFields[i] == Catch::Approx(expected).epsilon(1e-12));
                    CHECK(detail::parallelProjection(gradient,normal).norm() ==
                          Catch::Approx(i==1 ? 3e6 : 4e6).epsilon(1e-12));
                    CHECK(cfg.surface.cellDistances[i] == Catch::Approx(1e-6/3.).epsilon(1e-12));
                    const VectorXd next = 2*psi;
                    CHECK(detail::liveSurfaceNormalFieldForCell(cfg,mesh,next,i) ==
                          Catch::Approx(2*expected).epsilon(1e-12));
                    const auto projected = detail::nearestSurfaceFieldAndDistanceForCell(
                        mesh,edges,psi,i,cfg,1.,&mats);
                    CHECK(projected.first == Catch::Approx(expected).epsilon(1e-12));
                }
                CHECK_FALSE(std::isfinite(cfg.surface.cellNormalFields[0]));
                auto one = mobilityModelConfig("masetti_lombardi");
                one.surface.regionPairs.push_back({"bottom","ox"});
                detail::updateSurfaceMobilityCellGeometry(one,mesh,edges,psi,1.,&mats);
                CHECK_FALSE(std::isfinite(one.surface.cellNormalFields[2]));
                CHECK(one.surface.cellNormalFields[1] == Catch::Approx(4e6));
            }
        }
    }
}

TEST_CASE("Fixed and occupied interface charges share one conservative edge contribution",
          "[interface][phase16]")
{
    const auto mesh = makeMOSInterfaceMesh();
    const auto edges = detail::buildEdgeCellMap(mesh);
    const auto rhs = detail::computeFixedAndInterfaceChargeRhs(mesh, edges, {},
        {{"oxide","silicon",0.,2e15}, {"silicon","oxide",0.,0.,-4e15,.25}}, "interface test");
    const Real expected = constants::q * 1e15 * std::sqrt(2.) * 1e-6;
    CHECK(rhs.sum() == Catch::Approx(expected).epsilon(1e-12));
    CHECK(rhs[1] == Catch::Approx(expected/2));
    CHECK(rhs[2] == Catch::Approx(expected/2));
    CHECK(rhs[0] == 0.);
    CHECK(rhs[3] == 0.);
    CHECK_THROWS(detail::sheetChargeByRegionPair({{"oxide","oxide",1.}}));
}
