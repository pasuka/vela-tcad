#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <nlohmann/json.hpp>

#include "vela/core/PhysicalConstants.h"
#include "vela/core/UnitScaling.h"
#include "vela/equation/AssemblerUtils.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/physics/DopingModel.h"
#include "vela/physics/MobilityModel.h"
#include "vela/physics/SlotIALMobility.h"
#include "vela/solver/GummelSolver.h"

#include <cmath>
#include <unordered_map>
#include <vector>

using namespace vela;

TEST_CASE("IALMob retains compensation and both carrier screening responses", "[mobility][ialmob]")
{
    const Material silicon = MaterialDatabase{}.getMaterial("Si");
    const auto config = mobilityModelConfig("slot_ialmob");
    const IALMobility model(config);
    const Real noInterface = std::numeric_limits<Real>::quiet_NaN();
    const auto donorOnly = model.components(silicon, CarrierType::Electron,
        {1e23, 0}, 1e23, 1e20, noInterface, noInterface);
    const auto compensated = model.components(silicon, CarrierType::Electron,
        {5e22, 5e22}, 1e23, 1e20, noInterface, noInterface);
    CHECK(std::abs(donorOnly.lowField / compensated.lowField - 1.0) > 1e-3);
    const auto injected = model.components(silicon, CarrierType::Electron,
        {1e23, 0}, 1e23, 1e24, noInterface, noInterface);
    CHECK(injected.lowField < donorOnly.lowField);
    CHECK(injected.screening < donorOnly.screening);
    const auto intrinsic = model.components(silicon, CarrierType::Electron,
        {0, 0}, 0, 0, noInterface, noInterface);
    CHECK(intrinsic.lowField == Catch::Approx(config.slotIalMobility.electron.mumax).epsilon(1e-12));
    CHECK_THROWS(model.electronMobility(silicon, 1e23, 1e23, 1e20));
    CHECK_THROWS(model.components(silicon, CarrierType::Electron, {-1, 0}, 1, 1, 0, 0));
}

TEST_CASE("IALMob obeys carrier exchange and interface limits", "[mobility][ialmob][surface]")
{
    const Material silicon = MaterialDatabase{}.getMaterial("Si");
    auto config = mobilityModelConfig("slot_ialmob");
    config.slotIalMobility.hole = config.slotIalMobility.electron;
    config.slotIalMobility.mh_over_m0 = config.slotIalMobility.me_over_m0;
    config.slotIalMobility.nref_A = config.slotIalMobility.nref_D;
    config.slotIalMobility.cref_A = config.slotIalMobility.cref_D;
    config.slotIalMobility.electron.l_crit = config.slotIalMobility.hole.l_crit = 1e-6;
    config.slotIalMobility.electron.l_crit_c = config.slotIalMobility.hole.l_crit_c = 1e-6;
    const IALMobility model(config);
    for (Real field : {0.0, 1e6, 1e8}) {
        const auto electron = model.components(silicon, CarrierType::Electron,
            {3e23, 8e22}, 2e23, 1e24, field, 0);
        const auto hole = model.components(silicon, CarrierType::Hole,
            {8e22, 3e23}, 1e24, 2e23, field, 0);
        CHECK(electron.lowField == Catch::Approx(hole.lowField).epsilon(1e-12));
        CHECK(electron.coulomb3D == Catch::Approx(hole.coulomb3D).epsilon(1e-12));
        CHECK(electron.coulomb2D == Catch::Approx(hole.coulomb2D).epsilon(1e-12));
    }
    const Real noInterface = std::numeric_limits<Real>::quiet_NaN();
    const auto bulk = model.components(silicon, CarrierType::Electron,
        {3e23, 8e22}, 2e23, 1e24, noInterface, noInterface);
    const auto distant = model.components(silicon, CarrierType::Electron,
        {3e23, 8e22}, 2e23, 1e24, 1e8, 1e-6);
    CHECK(distant.lowField == Catch::Approx(bulk.lowField).epsilon(1e-12));
    CHECK(distant.interfaceDamping < 1e-40);
}

TEST_CASE("IALMob source parameters and complete mobility preserve unit scaling", "[mobility][ialmob][units]")
{
    const nlohmann::json input = {
        {"model", "ialmob_field"},
        {"ialmob", {{"electron", {{"mumax", 1417.0}, {"mumin", 56.0},
            {"C", 4.84e4}, {"alpha_sr", 5e-22}, {"lambda", 0.0},
            {"lambda_sr", 0.0}, {"l_crit", 1e-6}, {"l_crit_c", 1e-6}}}}}};
    const auto si = mobilityModelConfigFromJson(input);
    const auto tcad = mobilityModelConfigFromJson(input, UnitScalingConfig{UnitScalingMode::UnitScaling});
    REQUIRE(si.slotIalMobility.electron.C == tcad.slotIalMobility.electron.C);
    REQUIRE(si.slotIalMobility.electron.alpha_sr == tcad.slotIalMobility.electron.alpha_sr);
    const Material material = MaterialDatabase{}.getMaterial("Si");
    const auto units = PhysicalUnitSystem::tcadInternal();
    const auto siModel = makeMobilityModel(si), tcadModel = makeMobilityModel(tcad);
    const Real first = siModel->electronMobility(material, 0, 3e24, 4e23, 1e6, 2e7, 2e-9, {2e23, 8e22});
    const Real second = tcadModel->electronMobility(material, 0,
        units.m3ToInternalConcentration(3e24), units.m3ToInternalConcentration(4e23),
        units.vPerMToInternalElectricField(1e6), units.vPerMToInternalElectricField(2e7),
        units.metersToInternalLength(2e-9),
        {units.m3ToInternalConcentration(2e23), units.m3ToInternalConcentration(8e22)});
    CHECK(first == Catch::Approx(units.internalMobilityToM2PerVS(second)).epsilon(1e-12));
    const Real highDrive = 1e12;
    const Real saturated = siModel->electronMobility(material, 0, 3e24, 4e23,
        highDrive, 2e7, 2e-9, {2e23, 8e22});
    CHECK(saturated * highDrive == Catch::Approx(si.electronField.saturationVelocity).epsilon(1e-4));
    CHECK_THROWS(mobilityModelConfigFromJson(nlohmann::json{
        {"model", "slot_ialmob"}, {"ialmob", {{"auto_orientation", true}}}}));
    CHECK_THROWS(mobilityModelConfigFromJson(nlohmann::json{
        {"model", "slot_ialmob"}, {"ialmob", {{"electron", {{"misspelled_coefficient", 1.0}}}}}}));
}

TEST_CASE("IALMob normal follows true distance around an interface endpoint",
          "[mobility][ialmob][surface][geometry]")
{
    constexpr Real length = 1e-8;
    DeviceMesh mesh;
    const std::array<Point2, 4> points{Point2{0, 0}, Point2{1, 0},
        Point2{-3, 3}, Point2{0, -1}};
    for (Index i = 0; i < points.size(); ++i) {
        Node node; node.id = i; node.x = length * points[i].x(); node.y = length * points[i].y();
        mesh.addNode(node);
    }
    Cell si; si.id = 0; si.type = CellType::Tri3; si.region_id = 0; si.node_ids = {0, 1, 2}; mesh.addCell(si);
    Cell ox; ox.id = 1; ox.type = CellType::Tri3; ox.region_id = 1; ox.node_ids = {1, 0, 3}; mesh.addCell(ox);
    Region silicon; silicon.id = 0; silicon.name = "Silicon_1"; silicon.material = "Si"; silicon.cell_ids = {0}; mesh.addRegion(silicon);
    Region oxide; oxide.id = 1; oxide.name = "Oxide_1"; oxide.material = "SiO2"; oxide.cell_ids = {1}; mesh.addRegion(oxide);
    mesh.buildEdges();
    const auto edgeCells = detail::buildEdgeCellMap(mesh);
    VectorXd psi(4);
    for (Index i = 0; i < mesh.numNodes(); ++i) psi(i) = mesh.getNode(i).x * 1e7;
    auto config = mobilityModelConfig("slot_ialmob");
    config.surface.surfaceInterface = {"Silicon_1", "Oxide_1"};
    // Silicon centroid is (-2/3, 1)*length, nearest to the endpoint (0, 0).
    const auto [field, distance] = detail::nearestSurfaceFieldAndDistanceForCell(
        mesh, edgeCells, psi, 0, config, 1.0);
    CHECK(distance == Catch::Approx(length * std::sqrt(13.0) / 3.0).epsilon(1e-12));
    CHECK(field == Catch::Approx(1e7 * 2.0 / std::sqrt(13.0)).epsilon(1e-12));
    detail::updateSurfaceMobilityCellGeometry(config, mesh, edgeCells, psi, 1.0);
    CHECK(config.surface.cellNormalFields[0] == Catch::Approx(field).epsilon(1e-12));
    CHECK(config.surface.cellDistances[0] == Catch::Approx(distance).epsilon(1e-12));
    for (Index i = 0; i < mesh.numNodes(); ++i) psi(i) = mesh.getNode(i).y * 1e7;
    detail::updateSurfaceMobilityCellGeometry(config, mesh, edgeCells, psi, 1.0);
    CHECK(config.surface.cellNormalFields[0] == Catch::Approx(1e7 * 3.0 / std::sqrt(13.0)).epsilon(1e-12));
    auto legacy = mobilityModelConfig("masetti_lombardi");
    legacy.surface.surfaceInterface = config.surface.surfaceInterface;
    for (Index i = 0; i < mesh.numNodes(); ++i) psi(i) = mesh.getNode(i).x * 1e7;
    detail::updateSurfaceMobilityCellGeometry(legacy, mesh, edgeCells, psi, 1.0);
    CHECK(legacy.surface.cellNormalFields[0] == 0.0);
}

static DeviceMesh makePNMesh()
{
    DeviceMesh mesh;
    const double L = 1.0e-6;

    Node n0; n0.id=0; n0.x=0;  n0.y=0;  mesh.addNode(n0);
    Node n1; n1.id=1; n1.x=L;  n1.y=0;  mesh.addNode(n1);
    Node n2; n2.id=2; n2.x=L;  n2.y=L;  mesh.addNode(n2);
    Node n3; n3.id=3; n3.x=0;  n3.y=L;  mesh.addNode(n3);

    Cell c0; c0.id=0; c0.type=CellType::Tri3; c0.region_id=0; c0.node_ids = {0, 1, 2}; mesh.addCell(c0);
    Cell c1; c1.id=1; c1.type=CellType::Tri3; c1.region_id=1; c1.node_ids = {0, 2, 3}; mesh.addCell(c1);

    Region r0; r0.id=0; r0.name="n_region"; r0.material="Si"; r0.cell_ids={0}; mesh.addRegion(r0);
    Region r1; r1.id=1; r1.name="p_region"; r1.material="Si"; r1.cell_ids={1}; mesh.addRegion(r1);

    Contact anode; anode.id=0; anode.name="anode"; anode.region_id=1; anode.node_ids={0,3}; mesh.addContact(anode);
    Contact cathode; cathode.id=1; cathode.name="cathode"; cathode.region_id=0; cathode.node_ids={1,2}; mesh.addContact(cathode);

    mesh.buildEdges();
    return mesh;
}

static DopingModel makePNDoping(const DeviceMesh& mesh)
{
    std::vector<RegionDopingSpec> specs = {
        {"n_region", 1.0e23, 0.0},
        {"p_region", 0.0, 1.0e23},
    };
    return DopingModel::fromMeshAndRegions(mesh, specs);
}

TEST_CASE("Caughey-Thomas mobility decreases as doping increases", "[mobility]")
{
    MaterialDatabase matdb;
    const Material& si = matdb.getMaterial("Si");
    DopingDependentMobility mobility;

    const Real lowDopingElectron = mobility.electronMobility(si, 1.0e20, 0.0, 0.0);
    const Real highDopingElectron = mobility.electronMobility(si, 1.0e25, 0.0, 0.0);
    const Real lowDopingHole = mobility.holeMobility(si, 1.0e20, 0.0, 0.0);
    const Real highDopingHole = mobility.holeMobility(si, 1.0e25, 0.0, 0.0);

    REQUIRE(highDopingElectron < lowDopingElectron);
    REQUIRE(highDopingHole < lowDopingHole);
    REQUIRE(lowDopingElectron <= si.mun);
    REQUIRE(lowDopingHole <= si.mup);
}

TEST_CASE("Masetti mobility matches Sentaurus silicon DopingDependence formula",
          "[mobility][masetti]")
{
    MaterialDatabase matdb;
    const Material& si = matdb.getMaterial("Si");
    MobilityModelConfig config = mobilityModelConfig("masetti");
    DopingDependentMobility mobility(config);

    const Real netDoping = 1.0e23; // 1e17 cm^-3

    REQUIRE(mobility.electronMobility(si, netDoping, 0.0, 0.0) ==
            Catch::Approx(0.07270544030120773).epsilon(1.0e-12));
    REQUIRE(mobility.holeMobility(si, netDoping, 0.0, 0.0) ==
            Catch::Approx(0.03190980929489245).epsilon(1.0e-12));
}

TEST_CASE("Constant-field mobility applies HighFieldSaturation without doping dependence",
          "[mobility][constant-field]")
{
    MobilityModelConfig config = mobilityModelConfig("constant_field");
    config.electronField = {1.07e5, 1.109};
    config.holeField = {8.37e4, 1.213};
    DopingDependentMobility mobility(config);
    MaterialDatabase matdb;
    const Material& si = matdb.getMaterial("Si");

    const Real field = 2.5e5;
    const auto expected = [field](Real lowField, const FieldMobilityParameters& p) {
        const Real ratio = lowField * field / p.saturationVelocity;
        return lowField /
            std::pow(1.0 + std::pow(ratio, p.beta), 1.0 / p.beta);
    };

    const Real electronLowDoping =
        mobility.electronMobility(si, 1.0e18, 0.0, 0.0, field);
    const Real electronHighDoping =
        mobility.electronMobility(si, 1.0e26, 0.0, 0.0, field);
    const Real holeLowDoping =
        mobility.holeMobility(si, 1.0e18, 0.0, 0.0, field);
    const Real holeHighDoping =
        mobility.holeMobility(si, 1.0e26, 0.0, 0.0, field);

    REQUIRE(electronLowDoping == Catch::Approx(
        expected(si.mun, config.electronField)).epsilon(1.0e-13));
    REQUIRE(electronHighDoping == Catch::Approx(electronLowDoping));
    REQUIRE(holeLowDoping == Catch::Approx(
        expected(si.mup, config.holeField)).epsilon(1.0e-13));
    REQUIRE(holeHighDoping == Catch::Approx(holeLowDoping));
    REQUIRE_NOTHROW(makeMobilityModel(config));
}

TEST_CASE("Constant-field JSON preserves TCAD internal high-field parameters",
          "[mobility][constant-field][json][scaling]")
{
    const nlohmann::json json = {
        {"model", "constant_field"},
        {"electron_saturation_velocity_m_s", 1.07e7},
        {"electron_high_field_beta", 1.109},
        {"hole_saturation_velocity_m_s", 8.37e6},
        {"hole_high_field_beta", 1.213},
    };
    const auto scaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    const MobilityModelConfig config = mobilityModelConfigFromJson(json, scaling);
    DopingDependentMobility mobility(config);
    MaterialDatabase matdb(scaling);
    const Material& si = matdb.getMaterial("Si");

    REQUIRE(config.electronField.saturationVelocity == Catch::Approx(1.07e7));
    REQUIRE(config.holeField.saturationVelocity == Catch::Approx(8.37e6));
    REQUIRE(mobility.electronMobility(si, 1.0e23, 0.0, 0.0) ==
            Catch::Approx(si.mun));
    REQUIRE(mobility.holeMobility(si, 1.0e23, 0.0, 0.0) ==
            Catch::Approx(si.mup));
}

TEST_CASE("JSON mobility object parses Masetti parameters with unit scaling",
          "[mobility][masetti][json][scaling]")
{
    const nlohmann::json json = {
        {"model", "masetti"},
        {"electron_mu_const_m2_V_s", 1417.0},
        {"electron_mumin1_m2_V_s", 52.2},
        {"electron_mumin2_m2_V_s", 52.2},
        {"electron_mu1_m2_V_s", 43.4},
        {"electron_pc_m3", 0.0},
        {"electron_cr_m3", 9.68e16},
        {"electron_cs_m3", 3.43e20},
        {"electron_masetti_alpha", 0.68},
        {"electron_masetti_beta", 2.0},
        {"hole_mu_const_m2_V_s", 470.5},
        {"hole_mumin1_m2_V_s", 44.9},
        {"hole_mumin2_m2_V_s", 0.0},
        {"hole_mu1_m2_V_s", 29.0},
        {"hole_pc_m3", 9.23e16},
        {"hole_cr_m3", 2.23e17},
        {"hole_cs_m3", 6.10e20},
        {"hole_masetti_alpha", 0.719},
        {"hole_masetti_beta", 2.0},
    };

    const MobilityModelConfig cfg = mobilityModelConfigFromJson(
        json, UnitScalingConfig{UnitScalingMode::UnitScaling});

    REQUIRE(cfg.model == "masetti");
    REQUIRE(cfg.highFieldDrivingForce == "electric_field");
    DopingDependentMobility mobility(cfg);
    MaterialDatabase matdb(UnitScalingConfig{UnitScalingMode::UnitScaling});
    const Material& si = matdb.getMaterial("Si");

    REQUIRE(mobility.electronMobility(si, 1.0e17, 0.0, 0.0) ==
            Catch::Approx(727.0544030120773).epsilon(1.0e-12));
    REQUIRE(mobility.holeMobility(si, 1.0e17, 0.0, 0.0) ==
            Catch::Approx(319.0980929489245).epsilon(1.0e-12));
}


TEST_CASE("mobility doping concentration basis parses and validates",
          "[mobility][json][doping-basis]")
{
    const MobilityModelConfig defaultConfig = mobilityModelConfigFromJson(
        nlohmann::json{{"model", "masetti"}});
    REQUIRE(defaultConfig.dopingConcentrationBasis == "net_doping");

    const MobilityModelConfig totalConfig = mobilityModelConfigFromJson(
        nlohmann::json{
            {"model", "masetti"},
            {"doping_concentration_basis", "total_impurity"},
        });
    REQUIRE(totalConfig.dopingConcentrationBasis == "total_impurity");

    const MobilityModelConfig cellConfig = mobilityModelConfigFromJson(
        nlohmann::json{
            {"model", "masetti"},
            {"doping_concentration_basis", "cell_reconstructed_total_impurity"},
        });
    REQUIRE(cellConfig.dopingConcentrationBasis ==
            "cell_reconstructed_total_impurity");

    REQUIRE_THROWS_AS(
        mobilityModelConfigFromJson(nlohmann::json{
            {"model", "masetti"},
            {"doping_concentration_basis", "unsupported"},
        }),
        std::invalid_argument);
}

TEST_CASE("carrier current discretization parses and validates",
          "[mobility][json][element-current]")
{
    const MobilityModelConfig defaultConfig = mobilityModelConfigFromJson(
        nlohmann::json{{"model", "masetti"}});
    REQUIRE(defaultConfig.carrierCurrentDiscretization ==
            "scharfetter_gummel_edge");

    const MobilityModelConfig elementConfig = mobilityModelConfigFromJson(
        nlohmann::json{
            {"model", "masetti"},
            {"carrier_current_discretization", "element_qf_gradient"},
        });
    REQUIRE(elementConfig.carrierCurrentDiscretization ==
            "element_qf_gradient");

    REQUIRE_THROWS_AS(
        mobilityModelConfigFromJson(nlohmann::json{
            {"model", "masetti"},
            {"carrier_current_discretization", "unsupported"},
        }),
        std::invalid_argument);
}

TEST_CASE("JSON solver config selects mobility and recombination models", "[mobility][json]")
{
    const nlohmann::json json = {
        {"mobility", "caughey_thomas"},
        {"recombination", {"srh", "auger"}},
        {"taun", 2.0e-7},
        {"taup", 3.0e-7},
        {"auger_cn_m6_per_s", 3.1e-43},
        {"auger_cp_m6_per_s", 1.2e-43},
        {"auger_excess_product", "classical_np"},
        {"bandgap_narrowing", {
            {"model", "slotboom"},
            {"coefficient_eV", 0.010},
            {"fermi_statistics_correction", true},
            {"equal_ni_flux_evaluation", "compensated_log_expm1"}
        }},
    };

    const GummelConfig cfg = gummelConfigFromJson(json);
    REQUIRE(cfg.mobility.model == "caughey_thomas");
    REQUIRE(cfg.recombination.size() == 2);
    REQUIRE(cfg.recombination[0] == "srh");
    REQUIRE(cfg.recombination[1] == "auger");
    REQUIRE(cfg.taun == Catch::Approx(2.0e-7));
    REQUIRE(cfg.taup == Catch::Approx(3.0e-7));
    REQUIRE(cfg.augerCn == Catch::Approx(3.1e-43));
    REQUIRE(cfg.augerCp == Catch::Approx(1.2e-43));
    REQUIRE(cfg.augerExcessProduct == "classical_np");
    REQUIRE(cfg.bandgapNarrowing.model == "slotboom");
    REQUIRE(cfg.bandgapNarrowing.coefficient == Catch::Approx(0.010));
    REQUIRE(cfg.bandgapNarrowing.fermiStatisticsCorrection);
    REQUIRE(cfg.bandgapNarrowing.equalNiFluxEvaluation ==
            "compensated_log_expm1");

    REQUIRE_THROWS_AS(
        gummelConfigFromJson(nlohmann::json{
            {"auger_excess_product", "unsupported"},
        }),
        std::invalid_argument);
}

TEST_CASE("JSON solver config unit_scaling default mobility and impact parameters are TCAD internal",
          "[mobility][json][scaling]")
{
    const nlohmann::json json = {
        {"mobility", "caughey_thomas"},
        {"impact_ionization", "selberherr"}
    };

    const GummelConfig cfg = gummelConfigFromJson(
        json, UnitScalingConfig{UnitScalingMode::UnitScaling});

    REQUIRE(cfg.mobility.electronCT.muMin == Catch::Approx(52.2));
    REQUIRE(cfg.mobility.electronCT.nRef == Catch::Approx(9.68e16));
    REQUIRE(cfg.mobility.holeCT.muMin == Catch::Approx(44.9));
    REQUIRE(cfg.mobility.holeCT.nRef == Catch::Approx(2.23e17));
    REQUIRE(cfg.impactIonization.electronA == Catch::Approx(7.03e5));
    REQUIRE(cfg.impactIonization.electronB == Catch::Approx(1.231e6));
    REQUIRE(cfg.impactIonization.holeA == Catch::Approx(1.582e6));
    REQUIRE(cfg.impactIonization.holeB == Catch::Approx(2.036e6));
}
TEST_CASE("JSON solver config unit_scaling default Auger coefficients are TCAD internal",
          "[recombination][auger][json][scaling]")
{
    const nlohmann::json json = {
        {"recombination", {"srh", "auger"}}
    };

    const GummelConfig legacy = gummelConfigFromJson(json);
    REQUIRE(legacy.augerCn == Catch::Approx(2.90e-43));
    REQUIRE(legacy.augerCp == Catch::Approx(1.028e-43));

    const GummelConfig scaled = gummelConfigFromJson(
        json, UnitScalingConfig{UnitScalingMode::UnitScaling});
    REQUIRE(scaled.augerCn == Catch::Approx(2.90e-31));
    REQUIRE(scaled.augerCp == Catch::Approx(1.028e-31));
}

TEST_CASE("JSON solver config unit_scaling keeps explicit Auger coefficients internal",
          "[recombination][auger][json][scaling]")
{
    const nlohmann::json json = {
        {"recombination", {"srh", "auger"}},
        {"auger_cn_m6_per_s", 3.1e-31},
        {"auger_cp_m6_per_s", 1.2e-31}
    };

    const GummelConfig scaled = gummelConfigFromJson(
        json, UnitScalingConfig{UnitScalingMode::UnitScaling});
    REQUIRE(scaled.augerCn == Catch::Approx(3.1e-31));
    REQUIRE(scaled.augerCp == Catch::Approx(1.2e-31));
}

TEST_CASE("JSON solver config unit_scaling keeps mobility and field inputs internal",
          "[mobility][json][scaling]")
{
    const nlohmann::json json = {
        {"mobility", {
            {"model", "caughey_thomas_field_surface"},
            {"electron_mu_min_m2_V_s", 52.2},
            {"electron_nref_m3", 9.68e16},
            {"hole_mu_min_m2_V_s", 44.9},
            {"hole_nref_m3", 2.23e17},
            {"surface", {
                {"reference_field_V_per_m", 1.5e4},
                {"theta_electron_m_per_V", 1.0e-6},
                {"theta_hole_m_per_V", 2.0e-6}
            }}
        }},
        {"bandgap_narrowing", {
            {"model", "slotboom"},
            {"reference_doping_m3", 1.0e17}
        }},
        {"impact_ionization", {
            {"model", "selberherr"},
            {"electron_A_m_inv", 7.03e5},
            {"electron_B_V_m", 1.231e6},
            {"hole_A_m_inv", 1.582e6},
            {"hole_B_V_m", 2.036e6}
        }}
    };

    const GummelConfig cfg = gummelConfigFromJson(
        json, UnitScalingConfig{UnitScalingMode::UnitScaling});

    REQUIRE(cfg.mobility.electronCT.muMin == Catch::Approx(52.2));
    REQUIRE(cfg.mobility.electronCT.nRef == Catch::Approx(9.68e16));
    REQUIRE(cfg.mobility.holeCT.muMin == Catch::Approx(44.9));
    REQUIRE(cfg.mobility.holeCT.nRef == Catch::Approx(2.23e17));
    REQUIRE(cfg.mobility.surface.referenceField == Catch::Approx(1.5e4));
    REQUIRE(cfg.mobility.surface.thetaElectron == Catch::Approx(1.0e-6));
    REQUIRE(cfg.mobility.surface.thetaHole == Catch::Approx(2.0e-6));
    REQUIRE(cfg.bandgapNarrowing.referenceDoping == Catch::Approx(1.0e17));
    REQUIRE(cfg.impactIonization.electronA == Catch::Approx(7.03e5));
    REQUIRE(cfg.impactIonization.electronB == Catch::Approx(1.231e6));
    REQUIRE(cfg.impactIonization.holeA == Catch::Approx(1.582e6));
    REQUIRE(cfg.impactIonization.holeB == Catch::Approx(2.036e6));
}

TEST_CASE("JSON mobility object parses high-field quasi-Fermi driving force",
          "[mobility][json][field]")
{
    const MobilityModelConfig cfg = mobilityModelConfigFromJson(nlohmann::json{
        {"model", "masetti_field"},
        {"high_field_driving_force", "quasi_fermi_gradient"},
    });

    REQUIRE(cfg.model == "masetti_field");
    REQUIRE(cfg.highFieldDrivingForce == "quasi_fermi_gradient");
    REQUIRE(cfg.highFieldGradientDiscretization == "edge_projection");
    REQUIRE_FALSE(cfg.contactElectricFieldFallback);
    REQUIRE(cfg.jacobianFieldDerivatives);

    const MobilityModelConfig vectorCfg = mobilityModelConfigFromJson(nlohmann::json{
        {"model", "masetti_field"},
        {"high_field_driving_force", "quasi_fermi_gradient"},
        {"high_field_gradient_discretization", "transport_cell_vector"},
    });
    REQUIRE(vectorCfg.highFieldGradientDiscretization == "transport_cell_vector");

    const MobilityModelConfig contactFallbackCfg = mobilityModelConfigFromJson(
        nlohmann::json{
            {"model", "constant_field"},
            {"high_field_driving_force", "quasi_fermi_gradient"},
            {"contact_electric_field_fallback", true},
            {"contact_electric_field_fallback_scope", "contact_node_cell"},
            {"contact_electric_field_fallback_mode", "cell_gradient_magnitude"},
        });
    REQUIRE(contactFallbackCfg.contactElectricFieldFallback);

    const MobilityModelConfig frozenJacobianCfg = mobilityModelConfigFromJson(nlohmann::json{
        {"model", "masetti_field"},
        {"high_field_driving_force", "quasi_fermi_gradient"},
        {"jacobian_field_derivatives", false},
    });
    REQUIRE(frozenJacobianCfg.model == "masetti_field");
    REQUIRE_FALSE(frozenJacobianCfg.jacobianFieldDerivatives);

    REQUIRE_THROWS_AS(mobilityModelConfigFromJson(nlohmann::json{
        {"model", "masetti_field"},
        {"high_field_driving_force", "electrostatic"},
    }), std::invalid_argument);
    REQUIRE_THROWS_AS(mobilityModelConfigFromJson(nlohmann::json{
        {"model", "masetti_field"},
        {"high_field_gradient_discretization", "unsupported"},
    }), std::invalid_argument);
    REQUIRE_THROWS_AS(mobilityModelConfigFromJson(nlohmann::json{
        {"model", "constant_field"},
        {"contact_electric_field_fallback", true},
    }), std::invalid_argument);
    REQUIRE_THROWS_AS(mobilityModelConfigFromJson(nlohmann::json{
        {"model", "constant_field"},
        {"high_field_driving_force", "quasi_fermi_gradient"},
        {"contact_electric_field_fallback", true},
        {"contact_electric_field_fallback_scope", "contact_boundary_face"},
    }), std::invalid_argument);
}

TEST_CASE("per-triangle quasi-Fermi recovery is orientation independent",
          "[mobility][field][gradient]")
{
    const DeviceMesh mesh = makePNMesh();
    VectorXd quasiFermi(static_cast<int>(mesh.numNodes()));
    for (Index node = 0; node < mesh.numNodes(); ++node) {
        const Node& point = mesh.getNode(node);
        quasiFermi(static_cast<int>(node)) = 3.0 * point.x - 4.0 * point.y;
    }

    const std::vector<Real> fields =
        detail::cellHighFieldMagnitudes(detail::computeCellScalarGradientCache(
            mesh, [&](Index node) { return quasiFermi(node); }), 1.0);

    REQUIRE(fields.size() == mesh.numCells());
    for (const Real field : fields)
        REQUIRE(field == Catch::Approx(5.0).epsilon(1.0e-12));
}

TEST_CASE("contact mobility fallback uses transport-cell electrostatic gradient",
          "[mobility][field][contact]")
{
    const DeviceMesh mesh = makePNMesh();
    const MaterialDatabase matdb;
    const auto edgeCells = detail::buildEdgeCellMap(mesh);
    const auto cellMaterials = detail::buildCellMaterials(mesh, matdb, 300.0);
    VectorXd potential(static_cast<int>(mesh.numNodes()));
    for (Index node = 0; node < mesh.numNodes(); ++node) {
        const Node& point = mesh.getNode(node);
        potential(static_cast<int>(node)) = 2.0 * point.x + 3.0 * point.y;
    }

    MobilityModelConfig config = mobilityModelConfig("constant_field");
    config.highFieldDrivingForce = "quasi_fermi_gradient";
    config.contactElectricFieldFallback = true;
    const std::vector<Real> fields =
        detail::contactCellElectricFieldEdgeMagnitudesForMobility(
            config, mesh, edgeCells, cellMaterials, potential, 1.0);

    REQUIRE(fields.size() == mesh.numEdges());
    for (Index edge = 0; edge < mesh.numEdges(); ++edge) {
        REQUIRE(fields[edge] == Catch::Approx(std::sqrt(13.0)).epsilon(1.0e-12));
        REQUIRE(detail::mobilityHighFieldDrivingField(
                    config, edge, 0.25, 0.5, fields) ==
                Catch::Approx(std::sqrt(13.0)).epsilon(1.0e-12));
    }
}


TEST_CASE("JSON mobility surface interface rejects canonical and alias together",
          "[mobility][json][surface]")
{
    const nlohmann::json json = {
        {"model", "caughey_thomas_surface"},
        {"surface", {
            {"surface_interface", {"channel", "gate_oxide"}},
            {"interface", {"channel", "field_oxide"}}
        }}
    };

    REQUIRE_THROWS_AS(mobilityModelConfigFromJson(json), std::invalid_argument);
}

TEST_CASE("Gummel PN diode runs with configured mobility and recombination", "[mobility][gummel]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    GummelConfig cfg;
    cfg.maxIter = 20;
    cfg.reltol = 1.0e-5;
    cfg.dampingPsi = 0.5;
    cfg.mobility = mobilityModelConfig("caughey_thomas");
    cfg.recombination = {"srh", "auger"};

    std::unordered_map<std::string, Real> biases = {
        {"anode", 0.0},
        {"cathode", 0.0},
    };

    DDSolution sol;
    REQUIRE_NOTHROW(sol = runGummel(mesh, matdb, doping, biases, cfg));
    REQUIRE(sol.iters >= 1);
    for (int i = 0; i < static_cast<int>(mesh.numNodes()); ++i) {
        REQUIRE(std::isfinite(sol.n(i)));
        REQUIRE(std::isfinite(sol.p(i)));
        REQUIRE(sol.n(i) >= 0.0);
        REQUIRE(sol.p(i) >= 0.0);
    }
}

TEST_CASE("Caughey-Thomas field mobility rolls off toward velocity saturation", "[mobility][field]")
{
    MaterialDatabase matdb;
    const Material& si = matdb.getMaterial("Si");
    MobilityModelConfig config = mobilityModelConfig("caughey_thomas_field");
    DopingDependentMobility mobility(config);

    const Real lowField = mobility.electronMobility(si, 1.0e20, 0.0, 0.0, 0.0);
    const Real highField = mobility.electronMobility(si, 1.0e20, 0.0, 0.0, 1.0e8);

    REQUIRE(highField < lowField);
    REQUIRE(highField * 1.0e8 <= config.electronField.saturationVelocity * 1.01);
}

TEST_CASE("Surface limited low field mobility feeds Canali saturation and its derivatives",
          "[mobility][field][surface][composition_order]")
{
    const Material silicon = MaterialDatabase{}.getMaterial("Si");
    // Exercise every non-PhuMob family with both mechanisms active. Comparing
    // only against the bulk value cannot distinguish the two composition orders.
    for (const std::string family : {"constant_field_lombardi",
             "masetti_field_lombardi",
             "caughey_thomas_field_surface", "masetti_field_surface"}) {
        CAPTURE(family);
        auto config = mobilityModelConfig(family);
        config.surface.thetaElectron = 8.0e-8;
        config.surface.thetaHole = 4.0e-8;
        const auto model = makeMobilityModel(config);
        for (const bool electron : {true, false}) {
            CAPTURE(electron);
            const auto evaluate = [&](Real parallel, Real normal) {
                return electron
                    ? model->electronMobility(silicon, 1.0e23, 2.0e21,
                                              1.0e20, parallel, normal, 0.0)
                    : model->holeMobility(silicon, 1.0e23, 2.0e21,
                                          1.0e20, parallel, normal, 0.0);
            };
            const auto& field = electron ? config.electronField : config.holeField;
            const Real parallel = 3.0e6, normal = 2.0e7;
            const Real low = evaluate(0.0, normal);
            const Real power = std::pow(low * parallel / field.saturationVelocity,
                                        field.beta);
            const Real expected = low / std::pow(1.0 + power, 1.0 / field.beta);
            REQUIRE(evaluate(parallel, normal) ==
                    Catch::Approx(expected).epsilon(1.0e-12));
            // Independent chain rule: dCanali/dmu_low and dCanali/dF.
            const Real hn = normal * 1.0e-5, hp = parallel * 1.0e-5;
            const Real dLow = (evaluate(0.0, normal + hn) -
                               evaluate(0.0, normal - hn)) / (2.0 * hn);
            const Real dNormal = dLow *
                std::pow(1.0 + power, -1.0 / field.beta - 1.0);
            const Real dParallel = -expected / parallel * power / (1.0 + power);
            CHECK((evaluate(parallel, normal + hn) -
                   evaluate(parallel, normal - hn)) / (2.0 * hn) ==
                  Catch::Approx(dNormal).epsilon(2.0e-7));
            CHECK((evaluate(parallel + hp, normal) -
                   evaluate(parallel - hp, normal)) / (2.0 * hp) ==
                  Catch::Approx(dParallel).epsilon(2.0e-7));
        }
    }
}

TEST_CASE("Constant mobility composes orthogonally with HFS and Lombardi",
          "[mobility][field][surface][lombardi][factorial]")
{
    const Material silicon = MaterialDatabase{}.getMaterial("Si");
    const auto constant = makeMobilityModel(mobilityModelConfig("constant"));
    const auto field = makeMobilityModel(mobilityModelConfig("constant_field"));
    const auto lombardi = makeMobilityModel(
        mobilityModelConfig("constant_lombardi"));
    const auto combined = makeMobilityModel(
        mobilityModelConfig("constant_field_lombardi"));
    const Real doping = 1.0e23;
    const Real parallelField = 3.0e6;
    const Real normalField = 2.0e7;
    const Real baseline = constant->electronMobility(
        silicon, doping, 2.0e21, 1.0e15, parallelField, normalField, 0.0);
    const Real fieldValue = field->electronMobility(
        silicon, doping, 2.0e21, 1.0e15, parallelField, normalField, 0.0);
    const Real lombardiValue = lombardi->electronMobility(
        silicon, doping, 2.0e21, 1.0e15, parallelField, normalField, 0.0);
    const Real combinedValue = combined->electronMobility(
        silicon, doping, 2.0e21, 1.0e15, parallelField, normalField, 0.0);

    REQUIRE(baseline == Catch::Approx(silicon.mun));
    REQUIRE(fieldValue < baseline);
    REQUIRE(lombardiValue < baseline);
    REQUIRE(combinedValue < fieldValue);
    REQUIRE(combinedValue < lombardiValue);
}

TEST_CASE("High-field mobility defaults match Sentaurus 2018 Silicon parameters",
          "[mobility][field][sentaurus]")
{
    const MobilityModelConfig config = mobilityModelConfig("masetti_field");

    REQUIRE(config.electronField.saturationVelocity == Catch::Approx(1.07e5));
    REQUIRE(config.holeField.saturationVelocity == Catch::Approx(8.37e4));
    REQUIRE(config.electronField.beta == Catch::Approx(1.109));
    REQUIRE(config.holeField.beta == Catch::Approx(1.213));
}

TEST_CASE("High-field mobility preserves physical parity under unit scaling",
          "[mobility][field][scaling]")
{
    const UnitScalingConfig scaling{UnitScalingMode::UnitScaling};
    const MobilityModelConfig legacyConfig =
        mobilityModelConfigFromJson("masetti_field");
    const MobilityModelConfig scaledConfig =
        mobilityModelConfigFromJson("masetti_field", scaling);

    REQUIRE(scaledConfig.electronField.saturationVelocity ==
            Catch::Approx(1.07e7));
    REQUIRE(scaledConfig.holeField.saturationVelocity ==
            Catch::Approx(8.37e6));

    MaterialDatabase legacyMaterials;
    MaterialDatabase scaledMaterials(scaling);
    DopingDependentMobility legacyMobility(legacyConfig);
    DopingDependentMobility scaledMobility(scaledConfig);
    const Real electronLegacy = legacyMobility.electronMobility(
        legacyMaterials.getMaterial("Si"), 1.0e23, 0.0, 0.0, 1.0e7);
    const Real electronScaled = scaledMobility.electronMobility(
        scaledMaterials.getMaterial("Si"), 1.0e17, 0.0, 0.0, 1.0e5);
    const Real holeLegacy = legacyMobility.holeMobility(
        legacyMaterials.getMaterial("Si"), 1.0e23, 0.0, 0.0, 1.0e7);
    const Real holeScaled = scaledMobility.holeMobility(
        scaledMaterials.getMaterial("Si"), 1.0e17, 0.0, 0.0, 1.0e5);

    REQUIRE(scaling.mobilityToSI(electronScaled) ==
            Catch::Approx(electronLegacy).epsilon(1.0e-13));
    REQUIRE(scaling.mobilityToSI(holeScaled) ==
            Catch::Approx(holeLegacy).epsilon(1.0e-13));
}

TEST_CASE("Explicit unit-scaled saturation velocity uses TCAD internal cm per second",
          "[mobility][field][json][scaling]")
{
    const MobilityModelConfig config = mobilityModelConfigFromJson(
        nlohmann::json{
            {"model", "masetti_field"},
            {"electron_saturation_velocity_m_s", 1.23e7},
            {"hole_saturation_velocity_m_s", 7.89e6},
        },
        UnitScalingConfig{UnitScalingMode::UnitScaling});

    REQUIRE(config.electronField.saturationVelocity == Catch::Approx(1.23e7));
    REQUIRE(config.holeField.saturationVelocity == Catch::Approx(7.89e6));
}

TEST_CASE("High-field mobility limiter decomposes limited mobility from low-field mobility",
          "[mobility][field][diagnostics]")
{
    MaterialDatabase matdb;
    const Material& si = matdb.getMaterial("Si");
    MobilityModelConfig config = mobilityModelConfig("masetti_field");
    DopingDependentMobility mobility(config);

    const Real netDoping = 1.0e23;
    const Real lowElectron = mobility.electronMobility(si, netDoping, 0.0, 0.0, 0.0);
    const Real highElectron = mobility.electronMobility(si, netDoping, 0.0, 0.0, 1.0e8);
    const Real lowHole = mobility.holeMobility(si, netDoping, 0.0, 0.0, 0.0);
    const Real highHole = mobility.holeMobility(si, netDoping, 0.0, 0.0, 1.0e8);

    REQUIRE(lowElectron > 0.0);
    REQUIRE(lowHole > 0.0);
    REQUIRE(highElectron < lowElectron);
    REQUIRE(highHole < lowHole);
    REQUIRE(highElectron / lowElectron > 0.0);
    REQUIRE(highElectron / lowElectron < 1.0);
    REQUIRE(highHole / lowHole > 0.0);
    REQUIRE(highHole / lowHole < 1.0);
}

TEST_CASE("Material temperature path updates intrinsic density and mobility", "[mobility][temperature]")
{
    MaterialDatabase matdb;
    const Material si300 = matdb.getMaterial("Si", 300.0);
    const Material si400 = matdb.getMaterial("Si", 400.0);

    REQUIRE(si300.temperature_K.has_value());
    REQUIRE(*si300.temperature_K == Catch::Approx(300.0));
    REQUIRE(si400.ni > si300.ni);
    REQUIRE(si400.mun < si300.mun);
}

TEST_CASE("Lombardi normal field retains sub-ULP potential drops", "[mobility][surface][precision]")
{
    const DeviceMesh mesh = makePNMesh();
    auto config = mobilityModelConfig("masetti_field_lombardi");
    config.surface.cellNormalX = {1.0, 1.0};
    config.surface.cellNormalY = {0.0, 0.0};
    config.surface.coordinateFieldFactor = 1.0;

    const VectorXd potential = VectorXd::Constant(mesh.numNodes(), 1.0);
    VectorXd tail = VectorXd::Zero(mesh.numNodes());
    tail[1] = tail[2] = 3e-17;
    REQUIRE(potential[1] + tail[1] == potential[1]);
    CHECK(detail::liveSurfaceNormalFieldForCell(config, mesh, potential, 0) == 0.0);
    CHECK(detail::liveSurfaceNormalFieldForCell(config, mesh, potential, 0, &tail) ==
          Catch::Approx(3e-11).epsilon(1e-14));
}

TEST_CASE("surface mobility degradation decreases with vertical field", "[mobility][surface]")
{
    MaterialDatabase matdb;
    const Material& si = matdb.getMaterial("Si");
    MobilityModelConfig config = mobilityModelConfig("caughey_thomas_surface");
    config.surface.thetaElectron = 2.0e-8;
    config.surface.thetaHole = 1.0e-8;
    config.surface.beta = 1.0;
    DopingDependentMobility mobility(config);

    const Real lowField = mobility.electronMobility(si, 1.0e20, 0.0, 0.0, 0.0, 0.0);
    const Real highField = mobility.electronMobility(si, 1.0e20, 0.0, 0.0, 0.0, 1.0e8);
    const Real highFieldHole = mobility.holeMobility(si, 1.0e20, 0.0, 0.0, 0.0, 1.0e8);

    REQUIRE(highField < lowField);
    REQUIRE(highFieldHole < mobility.holeMobility(si, 1.0e20, 0.0, 0.0, 0.0, 0.0));
}

TEST_CASE("surface mobility theta zero preserves baseline", "[mobility][surface]")
{
    MaterialDatabase matdb;
    const Material& si = matdb.getMaterial("Si");
    MobilityModelConfig baselineConfig = mobilityModelConfig("caughey_thomas");
    MobilityModelConfig surfaceConfig = mobilityModelConfig("caughey_thomas_surface");
    surfaceConfig.surface.thetaElectron = 0.0;
    surfaceConfig.surface.thetaHole = 0.0;

    DopingDependentMobility baseline(baselineConfig);
    DopingDependentMobility surface(surfaceConfig);

    REQUIRE(surface.electronMobility(si, 1.0e22, 0.0, 0.0, 0.0, 1.0e9) ==
            Catch::Approx(baseline.electronMobility(si, 1.0e22, 0.0, 0.0, 0.0)));
    REQUIRE(surface.holeMobility(si, 1.0e22, 0.0, 0.0, 0.0, 1.0e9) ==
            Catch::Approx(baseline.holeMobility(si, 1.0e22, 0.0, 0.0, 0.0)));
}

TEST_CASE("Masetti field and surface mobility compose", "[mobility][surface][masetti]")
{
    const Material silicon = MaterialDatabase{}.getMaterial("Si");
    MobilityModelConfig bulkConfig = mobilityModelConfig("masetti_field");
    MobilityModelConfig surfaceConfig = bulkConfig;
    surfaceConfig.model = "masetti_field_surface";
    surfaceConfig.surface.thetaElectron = 8.0e-8;
    surfaceConfig.surface.thetaHole = 2.0e-8;

    const auto bulk = makeMobilityModel(bulkConfig);
    const auto surface = makeMobilityModel(surfaceConfig);
    const Real doping = 1.0e23;
    const Real parallelField = 1.0e6;
    const Real normalField = 3.0e7;

    const Real bulkElectron = bulk->electronMobility(
        silicon, doping, 0.0, 0.0, parallelField, normalField);
    const Real surfaceElectron = surface->electronMobility(
        silicon, doping, 0.0, 0.0, parallelField, normalField);
    const Real bulkHole = bulk->holeMobility(
        silicon, doping, 0.0, 0.0, parallelField, normalField);
    const Real surfaceHole = surface->holeMobility(
        silicon, doping, 0.0, 0.0, parallelField, normalField);

    REQUIRE(surfaceElectron > 0.0);
    REQUIRE(surfaceHole > 0.0);
    REQUIRE(surfaceElectron < bulkElectron);
    REQUIRE(surfaceHole < bulkHole);
}

TEST_CASE("Enhanced Lombardi matches the Sentaurus 2018 silicon formula",
          "[mobility][surface][lombardi]")
{
    const Material silicon = MaterialDatabase{}.getMaterial("Si");
    MobilityModelConfig config = mobilityModelConfig("masetti_lombardi");
    const auto bulk = makeMobilityModel(mobilityModelConfig("masetti"));
    const auto lombardi = makeMobilityModel(config);

    const Real doping = 1.0e23;
    const Real normalField = 1.0e7;
    const Real distance = 0.0;
    const Real bulkMobility = bulk->electronMobility(
        silicon, doping, 2.0e21, 1.0e15);
    const auto& lp = config.electronLombardi;
    const Real muAc = lp.B / normalField +
        lp.C * std::pow((doping + lp.N2) / lp.N0, lp.lambda) /
            std::cbrt(normalField);
    const Real exponent = lp.A + lp.alpha * 2.0e21 /
        std::pow(doping + lp.N1, lp.nu);
    const Real inverseMuSr =
        std::pow(normalField / 100.0, exponent) / lp.delta +
        std::pow(normalField, 3.0) / lp.eta;
    const Real expected = 1.0 /
        (1.0 / bulkMobility + 1.0 / muAc + inverseMuSr);

    REQUIRE(lombardi->electronMobility(
                silicon, doping, 2.0e21, 1.0e15, 0.0,
                normalField, distance) == Catch::Approx(expected).epsilon(1.0e-12));
}

TEST_CASE("Enhanced Lombardi interface damping recovers bulk mobility",
          "[mobility][surface][lombardi]")
{
    const Material silicon = MaterialDatabase{}.getMaterial("Si");
    MobilityModelConfig config = mobilityModelConfig("masetti_field_lombardi");
    const auto lombardi = makeMobilityModel(config);
    MobilityModelConfig bulkConfig = config;
    bulkConfig.model = "masetti_field";
    const auto bulk = makeMobilityModel(bulkConfig);

    const Real doping = 5.0e22;
    const Real parallelField = 2.0e6;
    const Real normalField = 2.0e7;
    const Real bulkValue = bulk->electronMobility(
        silicon, doping, 1.0e21, 1.0e14, parallelField);
    const Real atInterface = lombardi->electronMobility(
        silicon, doping, 1.0e21, 1.0e14, parallelField, normalField, 0.0);
    const Real farAway = lombardi->electronMobility(
        silicon, doping, 1.0e21, 1.0e14, parallelField, normalField, 50.0e-8);

    REQUIRE(atInterface < bulkValue);
    REQUIRE(farAway == Catch::Approx(bulkValue).epsilon(1.0e-12));
}

TEST_CASE("Enhanced Lombardi preserves physical results under TCAD unit scaling",
          "[mobility][surface][lombardi][units]")
{
    const Material silicon = MaterialDatabase{}.getMaterial("Si");
    MobilityModelConfig siConfig = mobilityModelConfig("masetti_field_lombardi");
    MobilityModelConfig tcadConfig = mobilityModelConfigFromJson(
        nlohmann::json("masetti_field_lombardi"),
        UnitScalingConfig{UnitScalingMode::UnitScaling});
    const auto siMobility = makeMobilityModel(siConfig);
    const auto tcadMobility = makeMobilityModel(tcadConfig);

    const Real siValue = siMobility->electronMobility(
        silicon, 1.0e23, 2.0e21, 1.0e15, 3.0e6, 2.0e7, 2.0e-9);
    Material tcadSilicon = silicon;
    const auto units = PhysicalUnitSystem::tcadInternal();
    tcadSilicon.mun = units.m2PerVSToInternalMobility(silicon.mun);
    tcadSilicon.mup = units.m2PerVSToInternalMobility(silicon.mup);
    const Real tcadValue = tcadMobility->electronMobility(
        tcadSilicon,
        units.m3ToInternalConcentration(1.0e23),
        units.m3ToInternalConcentration(2.0e21),
        units.m3ToInternalConcentration(1.0e15),
        units.vPerMToInternalElectricField(3.0e6),
        units.vPerMToInternalElectricField(2.0e7),
        units.metersToInternalLength(2.0e-9));

    REQUIRE(units.internalMobilityToM2PerVS(tcadValue) ==
            Catch::Approx(siValue).epsilon(1.0e-12));
}

TEST_CASE("surface mobility rejects invalid parameters", "[mobility][surface]")
{
    MaterialDatabase matdb;
    const Material& si = matdb.getMaterial("Si");
    MobilityModelConfig config = mobilityModelConfig("caughey_thomas_surface");
    config.surface.thetaElectron = -1.0e-8;
    DopingDependentMobility mobility(config);

    REQUIRE_THROWS_AS(
        mobility.electronMobility(si, 1.0e20, 0.0, 0.0, 0.0, 1.0e8),
        std::invalid_argument);
}

TEST_CASE("JSON mobility object parses surface settings", "[mobility][json][surface]")
{
    const nlohmann::json json = {
        {"mobility", {
            {"model", "caughey_thomas_field_surface"},
            {"surface", {
                {"theta_electron_m_per_V", 2.0e-8},
                {"theta_hole_m_per_V", 3.0e-8},
                {"beta", 2.0},
                {"reference_field_V_per_m", 1.0e6},
                {"min_factor", 0.1},
                {"surface_region", "p_body"},
                {"surface_interface", {"p_body", "gate_oxide"}}
            }}
        }}
    };

    const GummelConfig cfg = gummelConfigFromJson(json);
    REQUIRE(cfg.mobility.model == "caughey_thomas_field_surface");
    REQUIRE(cfg.mobility.surface.thetaElectron == Catch::Approx(2.0e-8));
    REQUIRE(cfg.mobility.surface.thetaHole == Catch::Approx(3.0e-8));
    REQUIRE(cfg.mobility.surface.beta == Catch::Approx(2.0));
    REQUIRE(cfg.mobility.surface.referenceField == Catch::Approx(1.0e6));
    REQUIRE(cfg.mobility.surface.minFactor == Catch::Approx(0.1));
    REQUIRE(cfg.mobility.surface.surfaceRegion == "p_body");
    REQUIRE(cfg.mobility.surface.surfaceInterface.size() == 2);
}

TEST_CASE("Field saturation preserves polarity symmetry and model validation",
          "[mobility][field][ialmob]")
{
    const auto silicon = MaterialDatabase{}.getMaterial("Si");
    auto config = mobilityModelConfig("caughey_thomas_field");
    DopingDependentMobility mobility(config);
    const auto holes = [&](Real drive) {
        return mobility.holeMobility(silicon, 1.0e20, 0.0, 0.0, drive);
    };
    CHECK(holes(0.0) > holes(1.0e6));
    CHECK(holes(1.0e6) == holes(-1.0e6));
    config.holeField.beta = 0.0;
    CHECK_THROWS_AS(DopingDependentMobility(config).holeMobility(
        silicon, 1.0e20, 0.0, 0.0, 0.0), std::invalid_argument);

    const auto ial = makeMobilityModel(mobilityModelConfig("ialmob_field"));
    const auto electrons = [&](Real drive) {
        return ial->electronMobility(silicon, 0, 3e24, 4e23, drive, 2e7, 2e-9, {2e23, 8e22});
    };
    CHECK(electrons(0.0) > electrons(1.0e6));
    CHECK(electrons(1.0e6) == electrons(-1.0e6));
    CHECK_THROWS_AS(electrons(std::numeric_limits<Real>::infinity()), std::invalid_argument);
}
