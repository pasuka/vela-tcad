#include "vela/core/PhysicalConstants.h"
#include "vela/core/PerformanceProfiler.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <nlohmann/json.hpp>
#include "vela/mesh/DelaunayBox.h"
#include "vela/mesh/AverageBox.h"
#include "vela/equation/AssemblerUtils.h"
#include "vela/equation/CoupledDDAssembler.h"
#include "vela/equation/DDAssembler.h"
#include "vela/equation/BVProcessProbe.h"
#include "vela/simulation/ConfigParsing.h"
#include "vela/solver/NewtonSolver.h"
#include "vela/solver/GummelSolver.h"
#include <filesystem>
#include <fstream>
#include <sstream>
#include "vela/post/ContactCurrent.h"
#include "vela/equation/SplitDDRuntime.h"

using namespace vela;
namespace {
DeviceMesh pairMesh(double lower=.9,bool boundary=false,bool regionBoundary=false,double upper=.3)
{
    DeviceMesh mesh;
    const std::array<std::array<double,2>,4> points={{{0,0},{1,0},{.5,upper},{.5,-lower}}};
    for(Index i=0;i<4;++i){Node n;n.id=i;n.x=points[i][0]*1e-6;n.y=points[i][1]*1e-6;mesh.addNode(n);}
    for(Index i=0;i<(boundary?1:2);++i){Cell c;c.id=i;c.type=CellType::Tri3;c.region_id=regionBoundary?i:0;c.node_ids=i==0?std::vector<Index>{0,1,2}:std::vector<Index>{1,0,3};mesh.addCell(c);}
    Region r;r.id=0;r.name="Si";r.material="Si";r.cell_ids={0};if(!boundary&&!regionBoundary)r.cell_ids.push_back(1);mesh.addRegion(r);
    if(regionBoundary){r.id=1;r.name="oxide";r.material="SiO2";r.cell_ids={1};mesh.addRegion(r);}
    mesh.buildEdges();return mesh;
}
BoxGeometryBuilder::Options options()
{
    BoxGeometryBuilder::Options o;o.poissonPermittivityPolicy=BoxGeometryBuilder::PoissonPermittivityPolicy::CellMaterial;
    o.cellBoxPolicy=BoxGeometryBuilder::CellBoxPolicy::DelaunayTransfer;return o;
}
MobilityModelConfig mobilityConfig()
{
    MobilityModelConfig c;c.model="masetti";c.dopingConcentrationBasis="total_impurity";c.edgeAveraging="element_box";return c;
}
DDScalingSpec scaling()
{
    DDScalingSpec s;s.regionResolvedInterfaceAssembly.transportEdgeGeometry="element_box";return s;
}
DeviceMesh surfaceMesh(bool firstCellTied = false) {
    const double top = firstCellTied ? 1. : .8;
    DeviceMesh mesh;const std::array<std::array<double,2>,5> xy{{{0,0},{1,0},{.5,top},{.5,-.8},{-.5,.8}}};
    for(Index i=0;i<5;++i){Node n;n.id=i;n.x=xy[i][0]*1e-8;n.y=xy[i][1]*1e-8;mesh.addNode(n);}
    std::array<std::array<Index,3>,3> triangles{{{0,1,2},{0,2,4},{1,0,3}}};
    if (firstCellTied) triangles[0] = {1,2,0};
    for(Index i=0;i<3;++i){Cell cell;cell.id=i;cell.type=CellType::Tri3;cell.region_id=i==2?1:0;cell.node_ids.assign(triangles[i].begin(),triangles[i].end());mesh.addCell(cell);}
    Region si;si.id=0;si.name="Si";si.material="Si";si.cell_ids={0,1};mesh.addRegion(si);
    Region ox;ox.id=1;ox.name="oxide";ox.material="SiO2";ox.cell_ids={2};mesh.addRegion(ox);
    mesh.buildEdges();mesh.buildBoxGeometry(options());Contact contact;contact.name="test";contact.node_ids={1};mesh.addContact(contact);return mesh;
}
MobilityModelConfig elementLombardiConfig() {
    return mobilityModelConfigFromJson(nlohmann::json{{"model","phumob_lombardi"},{"edge_averaging","element_box_phumob"},{"doping_concentration_basis","total_impurity"},{"surface",{{"discretization","element_distance_gradient"}}}});
}
}

TEST_CASE("Box partial layer projects boundary fields and weights the selected saturated mobilities",
          "[element_box_transport][electron_box_partial_layer]")
{
    nlohmann::json input = {{"model", "constant_field"},
        {"high_field_driving_force", "quasi_fermi_gradient"},
        {"high_field_gradient_discretization", "electron_box_partial_layer"},
        {"jacobian_field_derivatives", true}};
    auto cfg = mobilityModelConfigFromJson(input);
    REQUIRE(cfg.usesCellLocalHighField());
    MaterialDatabase db;
    SECTION("Unsupported material law or geometry fails early") {
        input["model"] = "masetti_field";
        REQUIRE_THROWS_AS(mobilityModelConfigFromJson(input), std::invalid_argument);
        auto mesh = pairMesh();
        mesh.buildBoxGeometry();
        REQUIRE_THROWS_AS(detail::prepareCarrierFieldProjectors(cfg, mesh,
            detail::buildEdgeCellMap(mesh), detail::buildCellMaterials(mesh, db, 300.)),
            std::invalid_argument);
    }
    SECTION("Si/oxide tangent, unprojected holes and contact electric field") {
        auto mesh = pairMesh(.9, false, true, .6);
        mesh.buildBoxGeometry(options());
        const auto materials = detail::buildCellMaterials(mesh, db, 300.);
        const auto cells = detail::buildEdgeCellMap(mesh);
        detail::prepareCarrierFieldProjectors(cfg, mesh, cells, materials);
        VectorXd qf(4), psi(4);
        qf << 0., .03, .039, 0.;
        psi << 0., 0., .036, 0.;
        detail::EdgeMobilityCarrierState state;
        state.phin = state.phip = &qf;
        const auto field = [&](CarrierType carrier) {
            return detail::cellHighFieldDrive(cfg, mesh, mesh.getCell(0), carrier, 0., &state, &psi)
                / cfg.surface.coordinateFieldFactor;
        };
        REQUIRE(field(CarrierType::Electron) == Catch::Approx(3e4));
        REQUIRE(field(CarrierType::Hole) == Catch::Approx(5e4));
        cfg.highFieldGradientDiscretization = "box_partial_layer";
        REQUIRE(field(CarrierType::Hole) == Catch::Approx(3e4));
        Contact contact;
        contact.name = "gate";
        contact.node_ids = {2};
        mesh.addContact(contact);
        cfg.gradQfContactField = GradQfContactField::ElectricField;
        detail::prepareCarrierFieldProjectors(cfg, mesh, cells, materials);
        REQUIRE(field(CarrierType::Electron) == Catch::Approx(6e4));
        REQUIRE(field(CarrierType::Hole) == Catch::Approx(6e4));
        const std::vector<bool> contactCells{true, false};
        state.electricDriveCells = &contactCells;
        REQUIRE(field(CarrierType::Electron) == Catch::Approx(6e4));
        psi[2] *= 2.;
        REQUIRE(field(CarrierType::Hole) == Catch::Approx(1.2e5));
        state.overrideCellHighField = true;
        REQUIRE(field(CarrierType::Electron) == 0.);
    }
    auto mesh = pairMesh(.9, false, false, .65);
    mesh.buildBoxGeometry(options());
    DopingModel doping(mesh.numNodes());
    SECTION("Asymmetric dual faces weight electrons after saturation") {
        const auto materials = detail::buildCellMaterials(mesh, db, 300.);
        const auto cells = detail::buildEdgeCellMap(mesh);
        detail::prepareCarrierFieldProjectors(cfg, mesh, cells, materials);
        Index shared = 0;
        while (shared < cells.size() && cells[shared].size() != 2)
            ++shared;
        REQUIRE(shared < cells.size());
        const auto model = makeMobilityModel(cfg);
        const std::function<Real(Index)> drive = [](Index c) { return c == 0 ? 1e5 : 1e7; };
        detail::EdgeMobilityCarrierState state;
        state.cellHighField = &drive;
        const auto mobility = [&](CarrierType carrier) {
            return detail::edgeMobility(cells, mesh, doping, *model, materials, shared,
                carrier, 0., &cfg, nullptr, &state);
        };
        const auto mu = [&](Index c) {
            return model->electronMobility(materials[c], 0., 0., 0., drive(c));
        };
        // Distance from the circumcenter to a unit base in each acute triangle.
        const auto width = [](double h) { return (h*h - .25) / (2*h); };
        const double a = width(.65), b = width(.9);
        REQUIRE(mu(0) > mu(1));
        REQUIRE(mobility(CarrierType::Electron) == Catch::Approx((a*mu(0) + b*mu(1))/(a+b)));
        const Real hole = mobility(CarrierType::Hole);
        cfg.highFieldGradientDiscretization = "transport_cell_vector";
        REQUIRE(mobility(CarrierType::Electron) == Catch::Approx(.5*(mu(0) + mu(1))));
        REQUIRE(mobility(CarrierType::Hole) == hole);
        cfg.highFieldGradientDiscretization = "box_partial_layer";
        const auto muP = [&](Index c) {
            return model->holeMobility(materials[c], 0., 0., 0., drive(c));
        };
        REQUIRE(muP(0) > muP(1));
        REQUIRE(mobility(CarrierType::Hole) == Catch::Approx((a*muP(0) + b*muP(1))/(a+b)));
    }
    SECTION("The decoupled carrier equations use the same electron-only selection") {
        auto legacy = cfg;
        legacy.highFieldGradientDiscretization = "transport_cell_vector";
        DDAssembler current(mesh, db, doping, constants::Vt_300, cfg, recombinationModelConfig({"none"}));
        DDAssembler previous(mesh, db, doping, constants::Vt_300, legacy, recombinationModelConfig({"none"}));
        const VectorXd psi = VectorXd::Zero(4);
        VectorXd density(4);
        density << 1e16, 1e17, 1e19, 1e15;
        current.assembleElectronContinuity(psi, density, density);
        previous.assembleElectronContinuity(psi, density, density);
        REQUIRE((current.matrix() - previous.matrix()).norm() > 0.);
        current.assembleHoleContinuity(psi, density, density);
        previous.assembleHoleContinuity(psi, density, density);
        REQUIRE((current.matrix() - previous.matrix()).norm() == 0.);
    }
    SECTION("Projected hole Jacobian follows the hole flux under a directional perturbation") {
        input["high_field_gradient_discretization"] = "box_partial_layer";
        CoupledDDAssembler dd(mesh, db, doping, constants::Vt_300,
            mobilityModelConfigFromJson(input), recombinationModelConfig({"none"}));
        VectorXd x(12), v = VectorXd::Zero(12);
        x << -.02, -.04, -.08, -.03, .001, .003, .005, .007, .05, -.06, -.09, -.04;
        v.tail(4) << .01, -.03, .02, .04;
        constexpr double h = 1e-5;
        const VectorXd fd = (dd.residual(x + h*v, {}) - dd.residual(x - h*v, {}))/(2*h);
        const VectorXd response = dd.assembleJacobian(x, {}) * v;
        REQUIRE(fd.tail(4).norm() > 0.);
        REQUIRE((response - fd).tail(4).norm() < 1e-5 * fd.tail(4).norm());
    }
    SECTION("Projected field Jacobian matches the electron residual") {
        CoupledDDAssembler dd(mesh, db, doping, constants::Vt_300, cfg, recombinationModelConfig({"none"}));
        VectorXd x(12), v = VectorXd::Zero(12);
        x << .02, .04, .08, .03, -.05, .06, .09, .04, .001, .003, .005, .007;
        v.segment(4,4) << .01, -.03, .02, .04;
        constexpr double h = 1e-5;
        const VectorXd fd = (dd.residual(x + h*v, {}) - dd.residual(x - h*v, {}))/(2*h);
        const VectorXd response = dd.assembleJacobian(x, {}) * v;
        REQUIRE(fd.segment(4,4).norm() > 0.);
        REQUIRE((response - fd).segment(4,4).norm() < 1e-5 * fd.segment(4,4).norm());
    }
}

TEST_CASE("Prepared box Masetti preserves the live-field Fermi residual and Jacobian",
          "[element_box_transport][surface][fermi]")
{
    const auto mesh = surfaceMesh();
    MaterialDatabase db;
    DopingModel doping(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i)
        doping.setNodeDoping(i, 1e23 * (i + 1), 2e22 * (5 - i));
    const auto legacy = mobilityModelConfigFromJson(nlohmann::json{
        {"model", "masetti_field_lombardi"}, {"edge_averaging", "element_box_masetti"},
        {"doping_concentration_basis", "total_impurity"}});
    auto optimized = legacy;
    optimized.prepareBoxMasettiLombardi = true;
    const CarrierStatisticsConfig statistics{"fermi_dirac"};
    CoupledDDAssembler reference(mesh, db, doping, constants::Vt_300, legacy,
        recombinationModelConfig({"srh"}), {}, {}, {}, {}, scaling(), {}, statistics);
    CoupledDDAssembler candidate(mesh, db, doping, constants::Vt_300, optimized,
        recombinationModelConfig({"srh"}), {}, {}, {}, {}, scaling(), {}, statistics);
    VectorXd x(15);
    x << .01, .04, -.1, .02, .2, .003, -.002, -.006, 0., .01, -.002, .01, .008, 0., .002;
    for (Real shiftedPotential : {-.12, .13}) {
        x(2) = shiftedPotential;
        const auto expected = reference.assembleJacobian(x, {});
        const auto actual = candidate.assembleJacobian(x, {});
        REQUIRE((reference.residual(x, {}).array() == candidate.residual(x, {}).array()).all());
        REQUIRE(expected.nonZeros() == actual.nonZeros());
        for (int i = 0; i < expected.outerSize(); ++i) {
            SparseMatrixd::InnerIterator lhs(expected, i), rhs(actual, i);
            for (; lhs && rhs; ++lhs, ++rhs) {
                REQUIRE(lhs.row() == rhs.row());
                REQUIRE(lhs.value() == rhs.value());
            }
            REQUIRE_FALSE(lhs);
            REQUIRE_FALSE(rhs);
        }
    }
}

TEST_CASE("Masetti Jacobian trial reuse follows changes in surface and carrier fields",
          "[element_box_transport][surface][fermi]")
{
    const auto mesh = surfaceMesh();
    MaterialDatabase db;
    DopingModel doping(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i)
        doping.setNodeDoping(i, 1e23 * (i + 1), 2e22 * (5 - i));
    auto cfg = mobilityModelConfigFromJson(nlohmann::json{
        {"model", "masetti_field_lombardi"}, {"edge_averaging", "element_box_masetti"},
        {"doping_concentration_basis", "total_impurity"}, {"jacobian_field_derivatives", false},
        {"high_field_driving_force", "quasi_fermi_gradient"},
        {"high_field_gradient_discretization", "transport_cell_vector"}});
    if (GENERATE(false, true))
        cfg.gradQfContactField = GradQfContactField::ElectricField;
    const CarrierStatisticsConfig statistics{"fermi_dirac"};
    const auto srh = recombinationModelConfig({"srh"});
    CoupledDDAssembler candidate(mesh, db, doping, constants::Vt_300, cfg, srh,
        {}, {}, {}, {}, scaling(), {}, statistics);
    // The prepared kernel independently evaluates every perturbed field.
    cfg.prepareBoxMasettiLombardi = true;
    CoupledDDAssembler reference(mesh, db, doping, constants::Vt_300, cfg, srh,
        {}, {}, {}, {}, scaling(), {}, statistics);
    VectorXd x(15);
    x << .01, .04, -.1, .02, .2, .003, -.002, -.006, 0., .01, -.002, .01, .008, 0., .002;
    for (Real delta : {0., .025, -.025}) {
        x[2] += delta;
        x[6] -= delta;
        x[14] += delta;
        const auto expected = reference.assembleJacobian(x, {});
        PerformanceProfiler profiler({true, "unused.json"});
        ActivePerformanceProfilerScope active(&profiler);
        const auto actual = candidate.assembleJacobian(x, {});
        const auto counters = profiler.toJson().at("counters");
        REQUIRE(counters.value("jacobian.masetti_trial_hits", 0) > 0);
        REQUIRE(counters.value("jacobian.masetti_trial_misses", 0) > 0);
        REQUIRE(actual.nonZeros() == expected.nonZeros());
        REQUIRE((actual - expected).norm() == 0.);
    }
}

TEST_CASE("Doping-well terminal current conserves cut flux and linearizes the same value",
          "[element_box_transport][doping_well_current]")
{
    auto mesh = surfaceMesh();
    Contact drain;
    drain.name = "drain";
    drain.node_ids = {4};
    mesh.addContact(drain);
    MaterialDatabase db;
    DopingModel doping(mesh.numNodes());
    for (Index node : {0, 1})
        doping.setNodeDoping(node, 0.0, 2e22);
    for (Index node : {2, 3, 4})
        doping.setNodeDoping(node, 1e22, 0.0);

    NewtonConfig config;
    config.mobility = mobilityConfig();
    config.regionResolvedInterfaceAssembly = scaling().regionResolvedInterfaceAssembly;
    const bool population = GENERATE(false, true);
    if (population)
        config.stateVariables = "potential_density";
    const NewtonSolver solver(mesh, db, doping, {{"test", 0.0}, {"drain", 0.01}}, config);
    const auto port = solver.makeDopingWellCurrent("test", 1.0);
    REQUIRE(port.nodeCount == 2);
    VectorXd state(15);
    state << .015, .024, .031, .03, .045, -.01, -.008, .002, 0., .01,
             .018, .016, .011, 0., .006;
    if (population) {
        state.segment(5, 5) = VectorXd::LinSpaced(5, 1e20, 2e20);
        state.tail(5) = VectorXd::LinSpaced(5, 4e20, 3e20);
        constexpr Index oxideNode = 3;
        state[5 + oxideNode] = 0.0;
        state[10 + oxideNode] = 0.0;
    }
    const auto current = port.components(state);
    REQUIRE(current[2] == Catch::Approx(current[0] - current[1]).epsilon(1e-12));

    const auto opposite = solver.makeDopingWellCurrent("drain", 1.0);
    REQUIRE(opposite.nodeCount == 2);
    REQUIRE(opposite.components(state)[2] == Catch::Approx(-current[2]).epsilon(1e-12));
    REQUIRE(port.functional.value(state, 0.0) == current[2]);
    const auto jacobian = port.functional.linearize(state, 0.0);
    REQUIRE(jacobian.value == current[2]);
    REQUIRE(jacobian.parameterDerivative == 0.0);
    VectorXd direction = VectorXd::LinSpaced(15, 0.1, 1.0);
    if (population)
        direction.tail(10).array() *= state.tail(10).array();
    const Real step = 1e-7;
    const Real fd = (port.functional.value(state + step * direction, 0.0) -
                     port.functional.value(state - step * direction, 0.0)) / (2.0 * step);
    REQUIRE(jacobian.stateDerivative.dot(direction) == Catch::Approx(fd).epsilon(1e-6));

    Contact shared;
    shared.name = "shared";
    shared.node_ids = {0};
    mesh.addContact(shared);
    const NewtonSolver ambiguous(mesh, db, doping, {{"test", 0.0}, {"drain", 0.01},
                                                   {"shared", 0.0}}, config);
    REQUIRE_THROWS_WITH(ambiguous.makeDopingWellCurrent("test", 1.0),
                        "Doping well touches another contact: shared");
}

TEST_CASE("A shorted source and body collect both wells independent of contact ordering",
          "[element_box_transport][doping_well_current]")
{
    DeviceMesh mesh;
    for (Index i = 0; i < 8; ++i) {
        Node node;
        node.id = i;
        node.x = (i % 4) * 1.e-7;
        node.y = (i / 4) * 1.e-7;
        mesh.addNode(node);
    }
    Region si;
    si.id = 0;
    si.name = si.material = "Si";
    for (Index i = 0; i < 3; ++i) {
        for (auto ids : {std::vector<Index>{i,i+1,i+5}, std::vector<Index>{i,i+5,i+4}}) {
            Cell cell;
            cell.id = si.cell_ids.size();
            cell.type = CellType::Tri3;
            cell.region_id = 0;
            cell.node_ids = ids;
            mesh.addCell(cell);
            si.cell_ids.push_back(cell.id);
        }
    }
    mesh.addRegion(si);
    mesh.buildEdges();
    mesh.buildBoxGeometry(options());
    Contact source, drain;
    source.name = "source";
    source.node_ids = {0,4};
    if (GENERATE(false, true))
        std::reverse(source.node_ids.begin(), source.node_ids.end());
    drain.name = "drain";
    drain.node_ids = {3};
    mesh.addContact(source);
    mesh.addContact(drain);
    MaterialDatabase db;
    DopingModel doping(8);
    for (Index i = 0; i < 8; ++i) {
        const bool donor = i == 0 || i == 1 || i == 3 || i == 7;
        doping.setNodeDoping(i, donor ? 1.e22 : 0., donor ? 0. : 1.e22);
    }
    NewtonConfig config;
    config.stateVariables = "potential_density";
    const NewtonSolver solver(mesh, db, doping, {{"source",0.},{"drain",.01}}, config);
    const auto left = solver.makeDopingWellCurrent("source",1.);
    const auto right = solver.makeDopingWellCurrent("drain",1.);
    REQUIRE(left.nodeCount == 6);
    REQUIRE(right.nodeCount == 2);
    VectorXd state(24);
    state.head(8) = VectorXd::LinSpaced(8, 0., .03);
    state.tail(16) = VectorXd::LinSpaced(16, 1.e20, 3.e20);
    const auto a = left.functional.linearize(state,0.);
    const auto b = right.functional.linearize(state,.01);
    REQUIRE(std::abs(a.value) > 0.);
    REQUIRE(a.value == Catch::Approx(-b.value).epsilon(1.e-12));
    REQUIRE((a.stateDerivative+b.stateDerivative).norm() < 1.e-10*a.stateDerivative.norm());
}

TEST_CASE("Element Lombardi uses the nonunit gradient of true interface distances", "[element_lombardi]") {
    auto mesh=surfaceMesh();MaterialDatabase db;auto cfg=elementLombardiConfig();auto mats=detail::buildCellMaterials(mesh,db,300.);
    VectorXd psi(5);psi<<.01,.04,-.1,.02,.2;
    detail::updateSurfaceMobilityCellGeometry(cfg,mesh,detail::buildEdgeCellMap(mesh),psi,1.,&mats);
    REQUIRE(cfg.surface.nodeDistances[0]==0.);REQUIRE(cfg.surface.nodeDistances[1]==0.);
    REQUIRE(cfg.surface.nodeDistances[4]==Catch::Approx(std::sqrt(.89)*1e-8).epsilon(1e-14));
    REQUIRE(std::abs(std::hypot(cfg.surface.cellNormalX[1],cfg.surface.cellNormalY[1])-1.)>1e-3);
    auto shifted=psi.array()+4.;VectorXd translated=shifted;
    REQUIRE(detail::liveSurfaceNormalFieldForCell(cfg,mesh,translated,1)==Catch::Approx(detail::liveSurfaceNormalFieldForCell(cfg,mesh,psi,1)).epsilon(1e-13));
    REQUIRE_THROWS(mobilityModelConfigFromJson(nlohmann::json{{"model","phumob"},{"surface",{{"discretization","element_distance_gradient"}}}}));
}

TEST_CASE("Element Lombardi complete Jacobian agrees with wide state differences", "[element_lombardi]") {
    auto mesh=surfaceMesh();MaterialDatabase db;DopingModel doping(5);
    for(Index i=0;i<5;++i)doping.setNodeDoping(i,1e23*(i+1),2e22*(5-i));
    auto cfg=elementLombardiConfig();CoupledDDAssembler assembler(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"srh"}),{}, {},{}, {},scaling());
    assembler.enableSplitDDState(true);const Real ni=db.getMaterial("Si",300.).ni;
    for(bool minority:{false,true}) {
        CoupledDDState state;state.psi=VectorXd(5);state.psi<<.01,.04,-.1,.02,.2;state.phin=VectorXd(5);state.phip=VectorXd(5);
        for(int i=0;i<5;++i){state.phin(i)=state.psi(i)-constants::Vt_300*std::log(3e22*(i+1)/ni);state.phip(i)=state.psi(i)+constants::Vt_300*std::log((minority?1e8:2e22)*(5-i)/ni);}
        const auto x=assembler.pack(state);const auto J=assembler.assembleJacobian(x,{});auto runtime=assembler.splitRuntime();
        for(int col=0;col<15;++col)for(double step:{1e-7,1e-12,1e-25}) {
            VectorXd delta=VectorXd::Zero(15);delta(col)=step;VectorXd plus,minus;
            const VectorXd fd=runtime->symmetricDifference(x,delta,{},plus,minus)/step;
            for(int b=0;b<3;++b) {
                const VectorXd analytic=J.col(col).toDense().segment(5*b,5),numeric=fd.segment(5*b,5);
                if(analytic.norm()==0.){REQUIRE(numeric.norm()<1e-80);continue;}
                CAPTURE(minority,col,b,step);
                REQUIRE((analytic-numeric).norm()/analytic.norm()<2e-6);
                for(int row=0;row<5;++row) {
                    CAPTURE(row);
                    const Real magnitude=std::max(std::abs(analytic(row)),std::abs(numeric(row)));
                    if(magnitude==0.)continue;
                    REQUIRE(std::abs(analytic(row)-numeric(row))/magnitude<2e-6);
                }
            }
        }
        if(minority)REQUIRE(J.coeff(5,14)!=0.); // nonlocal hole column: no local SRH term can hide it
        auto r=runtime->residual(x,{});auto hi=x;VectorXd low=VectorXd::Zero(15);
        for(int i=0;i<15;++i){hi(i)=std::nextafter(x(i),INFINITY);low(i)=x(i)-hi(i);}
        runtime->setLow(low);REQUIRE((runtime->residual(hi,{}).array()==r.array()).all());runtime->setLow(VectorXd::Zero(15));
        DDSolution solution;runtime->save(x,solution);ContactCurrent port(mesh,db,doping,cfg,300.,scaling());
        auto actual=port.compute(solution,"test"),reference=port.computeFromResidual(assembler,x,"test");
        REQUIRE(actual.totalCurrent==Catch::Approx(reference.totalCurrent).epsilon(2e-12));
    }
}

TEST_CASE("Element HFS applies the cutoff and differentiates the active Canali branch", "[element_hfs]") {
    FieldMobilityParameters p{1.07e5,1.109};
    for(Real f:{0.,99.9999,100.0001,1e5,1e8}) {
        const Real m=.08;auto v=evaluateElementCanali(m,f,p,100.);
        if(f<100.) {REQUIRE(v.mobility==m);REQUIRE(v.lowDerivative==1.);REQUIRE(v.fieldDerivative==0.);}
        else {
            REQUIRE(v.mobility<m);
            const auto dm=(elementCanali((long double)m+1e-8L,(long double)f,p,100.)-elementCanali((long double)m-1e-8L,(long double)f,p,100.))/2e-8L;
            const auto df=(elementCanali((long double)m,(long double)f+1e-6L,p,100.)-elementCanali((long double)m,(long double)f-1e-6L,p,100.))/2e-6L;
            REQUIRE(std::abs(v.lowDerivative/static_cast<Real>(dm)-1)<1e-8);
            REQUIRE(std::abs(v.fieldDerivative/static_cast<Real>(df)-1)<1e-4);
        }
    }
    REQUIRE(elementCanali(.08,99.9999,p,100.)>elementCanali(.08,100.0001,p,100.));
}

TEST_CASE("Element PhuMob HFS cutoff is a positive physical field in SI and TCAD decks",
          "[element_hfs][cutoff]")
{
    nlohmann::json input{
        {"model","phumob_field_lombardi"}, {"edge_averaging","element_box_phumob"},
        {"high_field_driving_force","electric_field_parallel_to_interface"},
        {"high_field_gradient_discretization","element_vertex_partial_layer"},
        {"doping_concentration_basis","total_impurity"},
        {"surface",{{"discretization","element_distance_gradient"}}}};
    REQUIRE(mobilityModelConfigFromJson(input).elementHighFieldCutoff() == 100.);
    input["high_field_cutoff_V_per_m"] = 50.;
    REQUIRE(mobilityModelConfigFromJson(input).elementHighFieldCutoff() == 50.);
    input.erase("high_field_cutoff_V_per_m");
    input["high_field_cutoff_V_per_cm"] = .5;
    REQUIRE_THROWS(mobilityModelConfigFromJson(input));
    UnitScalingConfig units(UnitScalingMode::UnitScaling);
    units.deckFormatVersion = 2;
    const auto parse = [&] {
        const auto deck = canonicalizeDeck({{"format_version",2},{"solver",{{"mobility",input}}}});
        return mobilityModelConfigFromJson(deck.at("solver").at("mobility"),units);
    };
    const auto cfg = parse();
    REQUIRE(cfg.highFieldCutoffVPerM == 50.);
    REQUIRE(cfg.elementHighFieldCutoff() == Catch::Approx(.5));
    for (const auto& invalid : nlohmann::json::array({0., -1., "0.1", false, nullptr})) {
        input["high_field_cutoff_V_per_cm"] = invalid;
        REQUIRE_THROWS(parse());
    }
    input = {{"model","constant"}, {"high_field_cutoff_V_per_cm",1.}};
    REQUIRE_THROWS(parse());
}

TEST_CASE("Interface-parallel HFS projects the electric field and its Jacobian",
          "[element_hfs][interface_parallel]")
{
    auto mesh = surfaceMesh();
    MaterialDatabase database;
    const auto materials = detail::buildCellMaterials(mesh, database, 300.);
    auto cfg = mobilityModelConfigFromJson(nlohmann::json{
        {"model", "phumob_field_lombardi"},
        {"high_field_driving_force", "electric_field_parallel_to_interface"},
        {"high_field_gradient_discretization", "element_vertex_partial_layer"},
        {"edge_averaging", "element_box_phumob"},
        {"doping_concentration_basis", "total_impurity"},
        {"surface", {{"discretization", "element_distance_gradient"}}}});
    constexpr double tangentField = 2e6, normalField = 5e6;
    VectorXd potential(mesh.numNodes());
    VectorXd qf(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i) {
        const auto& node = mesh.getNode(i);
        potential(i) = tangentField * node.x + normalField * node.y;
        qf(i) = normalField * node.x;
    }
    detail::updateSurfaceMobilityCellGeometry(
        cfg, mesh, detail::buildEdgeCellMap(mesh), potential, 1., &materials);
    const auto drive = detail::elementHighFieldDrive(cfg, mesh, 0, potential, &qf);
    REQUIRE(drive.electric);
    REQUIRE(drive.field == Catch::Approx(tangentField));
    auto gated = cfg;
    gated.highFieldCutoffVPerM = 2. * tangentField;
    const auto inactive = detail::elementHighFieldDrive(gated, mesh, 0, potential, nullptr);
    REQUIRE(inactive.field == drive.field);
    for (const auto slope : inactive.derivative)
        REQUIRE(slope == 0.);
    gated.highFieldCutoffVPerM = drive.field;
    REQUIRE(detail::elementHighFieldDrive(gated, mesh, 0, potential, nullptr).derivative == drive.derivative);

    const double endDistance = std::sqrt(0.89);
    const Point2 cornerNormal{0.8 - endDistance, (0.8 + endDistance) / 1.6};
    const Point2 gradient{tangentField, normalField};
    const double cornerField = (gradient - cornerNormal * cornerNormal.dot(gradient)).norm();
    REQUIRE(detail::elementHighFieldDrive(cfg, mesh, 1, potential, &qf).field ==
            Catch::Approx(cornerField));

    for (std::size_t k = 0; k < 3; ++k) {
        const auto node = mesh.getCell(0).node_ids[k];
        VectorXd plus = potential, minus = potential;
        plus(node) += 1e-7;
        minus(node) -= 1e-7;
        const auto a = detail::elementHighFieldDrive(cfg, mesh, 0, plus, nullptr).field;
        const auto b = detail::elementHighFieldDrive(cfg, mesh, 0, minus, nullptr).field;
        REQUIRE(drive.derivative[k] == Catch::Approx((a - b) / 2e-7).margin(0.02));
    }

    // The preserved GradQF source stencil must not use the HFS interface projection.
    DopingModel doping(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i)
        doping.setNodeDoping(i, 1e23, 1e22);
    ImpactIonizationModelConfig impact;
    impact.model = "van_overstraeten";
    impact.currentApproximation = "phumob_element_sg_best_vertex";
    const std::array<Real, 3> psi{potential(0), potential(1), potential(2)};
    const std::array<Real, 3> fn{qf(0), qf(1), qf(2)};
    const std::array<Real, 3> density{1e23, 1e23, 1e23};
    detail::PhuMobElementAvalancheDiagnostics diagnostics;
    detail::phumobElementAvalancheSourceIntegralsLocal(
        impact, cfg, mesh, doping, materials, 0, psi, fn, fn, density, density, &diagnostics);
    for (std::size_t k = 0; k < 3; ++k) {
        CAPTURE(k);
        REQUIRE(diagnostics.electronHighFieldDrive[k] == Catch::Approx(tangentField));
        REQUIRE(diagnostics.holeHighFieldDrive[k] == Catch::Approx(tangentField));
    }
    REQUIRE(diagnostics.electronDrive == Catch::Approx(normalField));

    auto populationScaling = scaling();
    populationScaling.stateVariables = "potential_density";
    CoupledDDAssembler assembler(mesh, database, doping, constants::Vt_300, cfg,
        recombinationModelConfig({"none"}), {}, {}, {}, {}, populationScaling);
    VectorXd n = VectorXd::LinSpaced(mesh.numNodes(), 1e22, 5e22);
    VectorXd p = VectorXd::LinSpaced(mesh.numNodes(), 2e21, 3e21);
    n(3) = 0.;
    p(3) = 0.;
    const auto x = assembler.packPopulation(potential, n, p);
    const auto jacobian = assembler.assembleJacobian(x, {});
    for (int column = 0; column < x.size(); ++column) {
        VectorXd perturbation = VectorXd::Zero(x.size());
        perturbation(column) = column < mesh.numNodes() ? 1e-7 : x(column) * 1e-6;
        const VectorXd numeric = (assembler.residual(x + perturbation, {}) -
            assembler.residual(x - perturbation, {})) / 2.;
        const VectorXd analytic = jacobian * perturbation;
        for (int block = 1; block < 3; ++block) {
            const auto expected = numeric.segment(block * mesh.numNodes(), mesh.numNodes());
            const auto actual = analytic.segment(block * mesh.numNodes(), mesh.numNodes());
            CAPTURE(column, block);
            REQUIRE((actual - expected).norm() <= 2e-6 * actual.norm() + 1e-8);
        }
    }

    // Node 3 belongs only to oxide. Its carrier exponent does not enter
    // transport and must not invalidate the Jacobian at a large gate drop.
    potential(3) = 30.;
    const auto oxideBias = assembler.packPopulation(potential, n, p);
    REQUIRE_NOTHROW(assembler.assembleJacobian(oxideBias, {}));
}

TEST_CASE("Element HFS matrix includes contact, projected and interior cell chains", "[element_hfs]") {
    DeviceMesh mesh;
    for(int y=-1;y<4;++y)for(int x=0;x<4;++x){Node n;n.id=mesh.numNodes();n.x=x*1e-8;n.y=y*1e-8;mesh.addNode(n);}
    Region si;si.id=0;si.name="Si";si.material="Si";Region ox;ox.id=1;ox.name="oxide";ox.material="SiO2";
    for(int y=0;y<4;++y)for(int x=0;x<3;++x)for(int t=0;t<2;++t) {
        Index a=y*4+x,b=a+1,c=a+4,d=c+1;Cell cell;cell.id=mesh.numCells();cell.type=CellType::Tri3;cell.region_id=y==0?1:0;
        cell.node_ids=t?std::vector<Index>{a,d,c}:std::vector<Index>{a,b,d};
        (y==0?ox:si).cell_ids.push_back(cell.id);mesh.addCell(cell);
    }
    mesh.addRegion(si);mesh.addRegion(ox);mesh.buildEdges();mesh.buildBoxGeometry(options());Contact contact;contact.name="test";contact.node_ids={19};mesh.addContact(contact);
    auto cfg=elementLombardiConfig();cfg.model="phumob_field_lombardi";cfg.highFieldDrivingForce="quasi_fermi_gradient";cfg.highFieldGradientDiscretization="element_vertex_partial_layer";
    MaterialDatabase db;DopingModel doping(20);for(Index i=0;i<20;++i)doping.setNodeDoping(i,1e23*(i+1),2e22*(20-i));
    auto mats=detail::buildCellMaterials(mesh,db,300.);detail::updateElementHighFieldGeometry(cfg,mesh,detail::buildEdgeCellMap(mesh),mats);
    int contacts=0,zeros=0,full=0;
    for(Index cid:si.cell_ids){auto g=cfg.highFieldCells[cid];contacts+=g.contact;zeros+=g.stencil==std::array<Real,4>{};full+=!g.contact&&std::abs(g.stencil[0]*g.stencil[3]-g.stencil[1]*g.stencil[2])>1.;}
    REQUIRE(contacts>0);REQUIRE(zeros>0);REQUIRE(full>0);
    CoupledDDAssembler assembler(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"srh"}),{}, {},{}, {},scaling());assembler.enableSplitDDState(true);
    const Real ni=db.getMaterial("Si",300.).ni;
    for(bool minority:{false,true}) {
        CoupledDDState state;state.psi=VectorXd(20);state.phin=VectorXd(20);state.phip=VectorXd(20);
        for(int i=0;i<20;++i){state.psi(i)=.001*(i*i+i+1);state.phin(i)=state.psi(i)-constants::Vt_300*std::log(3e22*(i+1)/ni);state.phip(i)=state.psi(i)+constants::Vt_300*std::log((minority?1e8:2e22)*(20-i)/ni);}
        auto x=assembler.pack(state);auto J=assembler.assembleJacobian(x,{});auto runtime=assembler.splitRuntime();
        for(int col=0;col<60;++col)for(double step:{1e-7,1e-12,1e-25}) {
            VectorXd delta=VectorXd::Zero(60);delta(col)=step;VectorXd plus,minus;const VectorXd fd=runtime->symmetricDifference(x,delta,{},plus,minus)/step;
            for(int row=0;row<60;++row) {
                const Real an=J.coeff(row,col),scale=std::max(std::abs(an),std::abs(fd(row)));if(scale==0.)continue;
                CAPTURE(minority,col,row,step,an,fd(row));REQUIRE(std::abs(an-fd(row))/scale<2e-6);
            }
        }
        auto r=runtime->residual(x,{});VectorXd hi=x,lo=VectorXd::Zero(60);for(int i=0;i<60;++i){hi(i)=std::nextafter(x(i),INFINITY);lo(i)=x(i)-hi(i);}
        runtime->setLow(lo);REQUIRE((runtime->residual(hi,{}).array()==r.array()).all());runtime->setLow(VectorXd::Zero(60));
        DDSolution solution;runtime->save(x,solution);ContactCurrent port(mesh,db,doping,cfg,300.,scaling());
        REQUIRE(port.compute(solution,"test").totalCurrent==Catch::Approx(port.computeFromResidual(assembler,x,"test").totalCurrent).epsilon(2e-12));
    }
}

TEST_CASE("Zero element surface scattering recovers the unchanged bulk profile", "[element_lombardi]") {
    auto mesh=surfaceMesh();MaterialDatabase db;DopingModel doping(5);for(Index i=0;i<5;++i)doping.setNodeDoping(i,1e23*(i+1),1e22);
    auto cfg=elementLombardiConfig();cfg.electronLombardi.acousticFactor=cfg.holeLombardi.acousticFactor=0.;cfg.electronLombardi.roughnessFactor=cfg.holeLombardi.roughnessFactor=0.;
    auto plain=cfg;plain.model="phumob";plain.surface.discretization="legacy_cell_centroid";
    CoupledDDAssembler surface(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"srh"}),{}, {},{}, {},scaling());
    CoupledDDAssembler bulk(mesh,db,doping,constants::Vt_300,plain,recombinationModelConfig({"srh"}),{}, {},{}, {},scaling());
    surface.enableSplitDDState(true);bulk.enableSplitDDState(true);CoupledDDState s{VectorXd::Constant(5,.01),VectorXd::Constant(5,-.1),VectorXd::Constant(5,.1)};s.psi(2)=.025;s.phin(1)=-.08;
    auto x=surface.pack(s);auto y=bulk.pack(s);auto lhs=surface.residual(x,{}),rhs=bulk.residual(y,{});
    REQUIRE((lhs-rhs).norm()/rhs.norm()<1e-13);
}

TEST_CASE("Delaunay transfer preserves signed edge totals and nodal box measures", "[element_box]")
{
    auto mesh=pairMesh();const auto originalVolumes=detail::computeNodeVolumes(mesh);
    const auto raw=detail::computeTransportSignedAverageBoxNodeVolumes(mesh,detail::buildCellMaterials(mesh,MaterialDatabase{},300));
    mesh.buildBoxGeometry(options());const auto g0=mesh.poissonCellEdgeCoefficients(0),g1=mesh.poissonCellEdgeCoefficients(1);
    const double expected=(.3*.3-.25)/(2*.3)+(.9*.9-.25)/(2*.9);
    REQUIRE(g0[0]==0.);REQUIRE(g1[0]==Catch::Approx(expected).epsilon(1e-13));
    REQUIRE(mesh.lastGeometryBuildReport().transferredCellBoxEdges==1);
    std::array<double,4> total{};
    for(Index c=0;c<2;++c){const auto M=detail::cellBoxNodeMeasures(mesh,c);for(int k=0;k<3;++k)total[mesh.getCell(c).node_ids[k]]+=M[k];}
    for(int i=0;i<4;++i)REQUIRE(total[i]==Catch::Approx(raw[i]).epsilon(1e-13));
    const auto M=detail::cellBoxNodeMeasures(mesh,0);
    REQUIRE(M[0]+M[1]+M[2]>1.5e-13); // transfer changes cell partitions, not global nodal sums
    REQUIRE(detail::computeNodeVolumes(mesh)==originalVolumes);
}

TEST_CASE("Delaunay generation rejects unsupported edges and conflicting inputs", "[element_box]")
{
    auto nondel=pairMesh(.3);REQUIRE_THROWS(nondel.buildBoxGeometry(options()));
    auto boundary=pairMesh(.9,true);REQUIRE_THROWS(boundary.buildBoxGeometry(options()));
    auto material=pairMesh(.9,false,true);REQUIRE_THROWS(material.buildBoxGeometry(options()));
    auto mesh=pairMesh();auto o=options();o.poissonPermittivityPolicy=BoxGeometryBuilder::PoissonPermittivityPolicy::LegacyAverage;
    REQUIRE_THROWS(mesh.buildBoxGeometry(o));o=options();o.poissonCellEdgeCoefficients.resize(2);REQUIRE_THROWS(mesh.buildBoxGeometry(o));
    REQUIRE_THROWS(parseBoxGeometryOptions(nlohmann::json{{"mesh_geometry",{{"cell_box_policy","unknown"}}}}));
}

TEST_CASE("Element Masetti high field uses box support and differentiates population transport",
          "[element_box][masetti_element_hfs]")
{
    auto mesh = pairMesh();
    mesh.buildBoxGeometry(options());
    Contact contact;
    contact.name = "test";
    contact.node_ids = {2};
    mesh.addContact(contact);
    MaterialDatabase db;
    DopingModel doping(4);
    for (Index node = 0; node < 4; ++node)
        doping.setNodeDoping(node, 1e23 * (node + 1), 2e22);
    auto cfg = mobilityModelConfigFromJson(nlohmann::json{
        {"model", "masetti_field"}, {"edge_averaging", "element_box"},
        {"doping_concentration_basis", "total_impurity"},
        {"high_field_driving_force", "quasi_fermi_gradient"},
        {"high_field_gradient_discretization", "element_box_vertex"},
        {"contact_electric_field_fallback", true}});
    const auto cells = detail::buildEdgeCellMap(mesh);
    const auto materials = detail::buildCellMaterials(mesh, db, 300.0);
    detail::updateElementHighFieldGeometry(cfg, mesh, cells, materials);
    const auto model = makeMobilityModel(cfg);
    CoupledDDState physical{
        (VectorXd(4) << -.01, .03, .3, -.06).finished(),
        (VectorXd(4) << -.02, .04, -.2, -.24).finished(),
        (VectorXd(4) << .03, -.035, .1, .09).finished()};
    Index edge = 0;
    while (!(mesh.getEdge(edge).n0 == 0 && mesh.getEdge(edge).n1 == 1)) ++edge;
    REQUIRE(detail::cellBoxEdgeCoefficient(mesh, 0, edge) == 0.0);
    REQUIRE(detail::cellBoxEdgeCoefficient(mesh, 1, edge) > 0.0);
    const detail::EdgeMobilityCarrierState fields{
        0., 0., 0., 0., nullptr, nullptr, &physical.phin, &physical.phip};
    for (auto carrier : {CarrierType::Electron, CarrierType::Hole}) {
        const auto& qf = carrier == CarrierType::Electron ? physical.phin : physical.phip;
        const Real expectedField = std::hypot(qf(1) - qf(0),
            (qf(3) - (qf(0) + qf(1)) / 2.0) / .9) / 1e-6;
        const auto measures = detail::cellBoxNodeMeasures(mesh, 1);
        const auto& parameters = carrier == CarrierType::Electron ? cfg.electronField : cfg.holeField;
        Real expected = 0.0;
        Real low = 0.0;
        for (std::size_t k = 0; k < 3; ++k) {
            const Real impurity = doping.totalImpurity(mesh.getCell(1).node_ids[k]);
            const Real bulk = carrier == CarrierType::Electron
                ? model->electronMobility(materials[1], impurity, 0., 0.)
                : model->holeMobility(materials[1], impurity, 0., 0.);
            const Real scaledField = bulk * expectedField / parameters.saturationVelocity;
            expected += measures[k] * bulk /
                std::pow(1.0 + std::pow(scaledField, parameters.beta), 1.0 / parameters.beta);
            low += measures[k] * bulk;
        }
        REQUIRE(expected < low);
        expected /= measures[0] + measures[1] + measures[2];
        REQUIRE(detail::elementBoxEdgeMobility(cells, mesh, doping, *model, materials, edge,
            carrier, cfg, &fields, &physical.psi) == Catch::Approx(expected).epsilon(1e-13));
    }

    auto populationScaling = scaling();
    populationScaling.stateVariables = "potential_density";
    const auto recombination = recombinationModelConfig({"none"});
    CoupledDDAssembler qf(mesh, db, doping, constants::Vt_300, cfg,
        recombination, {}, {}, {}, {}, scaling());
    CoupledDDAssembler population(mesh, db, doping, constants::Vt_300, cfg,
        recombination, {}, {}, {}, {}, populationScaling);
    const auto q = qf.pack(physical);
    const auto x = population.packPopulation(physical.psi, qf.electronDensity(q), qf.holeDensity(q));
    const auto jacobian = population.assembleJacobian(x, {});
    for (int col = 0; col < x.size(); ++col) {
        VectorXd perturbation = VectorXd::Zero(x.size());
        perturbation(col) = col < 4 ? 1e-7 : 1e-6 * x(col);
        const VectorXd finiteDifference = (population.residual(x + perturbation, {}) -
            population.residual(x - perturbation, {})) / 2.0;
        const VectorXd analytic = jacobian * perturbation;
        for (int block = 1; block <= 2; ++block) {
            CAPTURE(col, block);
            const auto comparison = analytic.segment(4 * block, 4);
            const auto reference = finiteDifference.segment(4 * block, 4);
            REQUIRE((comparison - reference).norm() <= 2e-6 * comparison.norm() + 1e-8);
        }
    }
    DDSolution solution;
    solution.psi = physical.psi;
    solution.phin = physical.phin;
    solution.phip = physical.phip;
    solution.n = qf.electronDensity(q);
    solution.p = qf.holeDensity(q);
    ContactCurrent port(mesh, db, doping, cfg, 300., populationScaling);
    const auto current = port.compute(solution, "test");
    const auto residualCurrent = port.computeFromResidual(population, x, "test");
    REQUIRE(current.electronCurrent == Catch::Approx(residualCurrent.electronCurrent).epsilon(1e-11));
    REQUIRE(current.holeCurrent == Catch::Approx(residualCurrent.holeCurrent).epsilon(1e-11));
}

TEST_CASE("Average intersection recovers Delaunay transfer and removes a non-Delaunay face", "[element_box][average_box]")
{
    auto o=options();o.cellBoxPolicy=BoxGeometryBuilder::CellBoxPolicy::AverageIntersection;
    auto mesh=pairMesh();const auto reference=buildDelaunayCellBox(mesh);
    mesh.buildBoxGeometry(o);
    for(Index c=0;c<mesh.numCells();++c)
        for(int k=0;k<3;++k)
            REQUIRE(mesh.poissonCellEdgeCoefficients(c)[k]==
                Catch::Approx(reference.coefficients[c][k]).margin(1e-14));
    auto nonDelaunay=pairMesh(.3);
    nonDelaunay.buildBoxGeometry(o);
    REQUIRE(nonDelaunay.poissonCellEdgeCoefficients(0)[0]==0.);
    REQUIRE(nonDelaunay.poissonCellEdgeCoefficients(1)[0]==0.);
    // Symmetric diamond: endpoint face lengths / edge length are .3 and
    // 5/6, giving 17/30 after averaging. The diagonal must not conduct.
    for(Index c=0;c<2;++c) {
        for(int k=1;k<3;++k)
            REQUIRE(nonDelaunay.poissonCellEdgeCoefficients(c)[k]==Catch::Approx(17./30.));
        for(auto v:detail::cellBoxNodeMeasures(nonDelaunay,c)) REQUIRE(v>0.);
    }
    // Cocircular limit: both diagonal faces have zero length without an
    // arbitrary coefficient cutoff; oblique edges remain finite.
    // Move the upper vertex too, making the four vertices cocircular.
    // Recreate because DeviceMesh exposes const node access.
    DeviceMesh q;
    for(Index i=0;i<4;++i){Node n;n.id=i;n.x=(i==0?0:i==1?1:.5)*1e-6;n.y=(i==2?.5:i==3?-.5:0)*1e-6;q.addNode(n);}
    for(Index c=0;c<2;++c){Cell t;t.id=c;t.type=CellType::Tri3;t.region_id=0;t.node_ids=c==0?std::vector<Index>{0,1,2}:std::vector<Index>{1,0,3};q.addCell(t);}
    Region reg;reg.id=0;reg.name="Si";reg.material="Si";reg.cell_ids={0,1};q.addRegion(reg);
    q.buildEdges();q.buildBoxGeometry(o);
    REQUIRE(q.poissonCellEdgeCoefficients(0)[0]==0.);
    REQUIRE(q.poissonCellEdgeCoefficients(1)[0]==0.);
    const auto mats=detail::buildCellMaterials(q,MaterialDatabase{},300);
    const auto charge=detail::computePoissonChargeVolumes(q,mats,PoissonChargeVolumePolicy::MaterialLocalBox);
    Real total=0;for(auto v:charge)total+=v;
    REQUIRE(total==Catch::Approx(.5e-12).epsilon(1e-13));
    REQUIRE(detail::recombinationNodeVolumes(q,mats,"material_local_box")==charge);
}

TEST_CASE("Average intersection is invariant to winding and uniform length units", "[element_box][average_box]")
{
    const auto mesh=pairMesh(.3);const auto expected=buildAverageCellBox(mesh);
    DeviceMesh transformed;
    for(const auto& p:mesh.nodes()){auto n=p;n.x=p.x*1e6+3;n.y=p.y*1e6-7;transformed.addNode(n);}
    for(const auto& t:mesh.cells()){auto c=t;std::reverse(c.node_ids.begin(),c.node_ids.end());transformed.addCell(c);}
    const auto actual=buildAverageCellBox(transformed);
    for(Index c=0;c<2;++c)for(int k=0;k<3;++k)
        REQUIRE(actual.coefficients[c][k]==Catch::Approx(expected.coefficients[c][(1-k+3)%3]).margin(1e-13));
    auto o=options();o.cellBoxPolicy=BoxGeometryBuilder::CellBoxPolicy::AverageIntersection;
    o.poissonPermittivityPolicy=BoxGeometryBuilder::PoissonPermittivityPolicy::LegacyAverage;
    REQUIRE_THROWS_AS(transformed.buildBoxGeometry(o),std::invalid_argument);
    o=options();o.cellBoxPolicy=BoxGeometryBuilder::CellBoxPolicy::AverageIntersection;o.poissonCellEdgeCoefficients.resize(2);
    REQUIRE_THROWS_AS(transformed.buildBoxGeometry(o),std::invalid_argument);
    REQUIRE(parseBoxGeometryOptions(nlohmann::json{{"mesh_geometry",{{"cell_box_policy","average_intersection"},{"poisson_permittivity_policy","cell_material"}}}}).cellBoxPolicy==BoxGeometryBuilder::CellBoxPolicy::AverageIntersection);
}

TEST_CASE("Average box charge and recombination exclude dielectric ownership", "[element_box][average_box]")
{
    auto mesh=pairMesh(.3,false,true);auto o=options();
    o.cellBoxPolicy=BoxGeometryBuilder::CellBoxPolicy::AverageIntersection;
    mesh.buildBoxGeometry(o);
    const auto mats=detail::buildCellMaterials(mesh,MaterialDatabase{},300.);
    const auto charge=detail::computePoissonChargeVolumes(mesh,mats,PoissonChargeVolumePolicy::MaterialLocalBox);
    REQUIRE(charge[3]==0.); // exclusively oxide
    REQUIRE(charge[0]==Catch::Approx((17./30.)*.34e-12/4).epsilon(1e-13));
    REQUIRE(charge[1]==Catch::Approx(charge[0]).epsilon(1e-13));
    REQUIRE(charge[2]==Catch::Approx(2*charge[0]).epsilon(1e-13));
    REQUIRE(detail::recombinationNodeVolumes(mesh,mats,"material_local_box")==charge);
    REQUIRE(parsePoissonChargeVolumePolicy({{"discretization",{{"poisson_charge_volume_policy","material_local_box"}}}})==PoissonChargeVolumePolicy::MaterialLocalBox);
    auto invalid=pairMesh();auto cell=invalid.getCell(0);cell.id=2;invalid.addCell(cell);
    REQUIRE_THROWS_AS(buildAverageCellBox(invalid),std::invalid_argument);
}

TEST_CASE("Element box mobility weights nodal Masetti values with actual cell measures", "[element_box]")
{
    auto mesh=pairMesh();mesh.buildBoxGeometry(options());MaterialDatabase db;DopingModel doping(4);
    doping.setNodeDoping(0,1e21,0);doping.setNodeDoping(1,2e24,0);doping.setNodeDoping(2,1e23,0);doping.setNodeDoping(3,1e22,0);
    const auto cfg=mobilityConfig();const auto model=makeMobilityModel(cfg);const auto mats=detail::buildCellMaterials(mesh,db,300);
    const auto ec=detail::buildEdgeCellMap(mesh);
    for(auto carrier:{CarrierType::Electron,CarrierType::Hole}) {
        const auto mat=db.getMaterial("Si");
        auto mu=[&](double n){return carrier==CarrierType::Electron?model->electronMobility(mat,n,0,0):model->holeMobility(mat,n,0,0);};
        // Upper cell g01=0 and equal oblique edges give weights (1/4,1/4,1/2).
        const double expected=.25*mu(1e21)+.25*mu(2e24)+.5*mu(1e23);
        REQUIRE(detail::elementBoxCellMobility(mesh,doping,*model,mat,0,carrier)==Catch::Approx(expected).epsilon(1e-13));
        Index edge=0;while(!(mesh.getEdge(edge).n0==0&&mesh.getEdge(edge).n1==2))++edge;
        REQUIRE(detail::elementBoxEdgeMobility(ec,mesh,doping,*model,mats,edge,carrier,cfg)==Catch::Approx(expected).epsilon(1e-13));
        REQUIRE(std::abs(expected/mu(.25e21+.5e24+.5e23)-1)>1e-3);
    }
    auto bad=cfg;bad.model="masetti_field";REQUIRE_THROWS(detail::validateElementBoxMobilityContext(mesh,bad,scaling().regionResolvedInterfaceAssembly));
    REQUIRE_THROWS(detail::validateElementBoxMobilityContext(mesh,cfg,{}));
    auto s=scaling();s.regionResolvedInterfaceAssembly.transportEdgeCouplingRatios=std::vector<Real>(mesh.numEdges(),1.);
    REQUIRE_THROWS(detail::computeEffectiveTransportEdgeCouplings(mesh,ec,mats,s.regionResolvedInterfaceAssembly));
    REQUIRE_THROWS(mobilityModelConfigFromJson(nlohmann::json{{"model","phumob"},{"edge_averaging","element_box"}}));
}

TEST_CASE("SG continuity retains doping-dependent mobility on edges in the same region",
          "[edge_mobility]")
{
    auto mesh = pairMesh();
    mesh.buildBoxGeometry();
    MaterialDatabase materials;
    DopingModel doping(mesh.numNodes());
    doping.setNodeDoping(0, 1e21, 0.0);
    doping.setNodeDoping(1, 1e21, 0.0);
    doping.setNodeDoping(2, 1e21, 0.0);
    doping.setNodeDoping(3, 2e24, 0.0);
    CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
        mobilityModelConfig("masetti"), recombinationModelConfig({"none"}));
    const CoupledDDState state{VectorXd::Zero(4), VectorXd::LinSpaced(4, 0.01, 0.04),
                               VectorXd::LinSpaced(4, -0.04, -0.01)};
    const auto packed = assembler.pack(state);
    VectorXd flux = VectorXd::Zero(8);
    for (const auto& edge : assembler.sgEdgeFluxDiagnostics(packed, {})) {
        flux[edge.node0] += edge.electronFlux;
        flux[edge.node1] -= edge.electronFlux;
        flux[4 + edge.node0] += edge.holeFlux;
        flux[4 + edge.node1] -= edge.holeFlux;
    }
    const VectorXd continuity = assembler.residual(packed, {}).tail(8);
    REQUIRE(flux.norm() > 0.0);
    CHECK((continuity - flux).norm() <= 1e-13 * flux.norm());
}

TEST_CASE("Element box Newton derivatives retain all state-independent mobility effects", "[element_box]")
{
    auto mesh=pairMesh();mesh.buildBoxGeometry(options());MaterialDatabase db;DopingModel doping(4);
    for(Index i=0;i<4;++i)doping.setNodeDoping(i,1e22*(i+1),0);
    RecombinationModelConfig recombination;
    CoupledDDAssembler a(mesh,db,doping,constants::kb*300/constants::q,mobilityConfig(),recombination,{}, {},{}, {},scaling());
    CoupledDDState state{VectorXd::Zero(4),VectorXd::Zero(4),VectorXd::Zero(4)};
    state.psi<<.01,.015,-.01,.008;state.phin<<.001,-.002,.003,.004;state.phip<<.002,.004,-.002,.003;
    const auto x=a.pack(state);const auto J=a.assembleJacobian(x,{});VectorXd v(12);for(int i=0;i<12;++i)v[i]=std::sin(.4*(i+1));
    const VectorXd analytic=J*v;
    for(double h:{1e-5,5e-6,2.5e-6}) {
        const VectorXd fd=(a.residual(x+h*v,{})-a.residual(x-h*v,{}))/(2*h);
        for(int b=0;b<3;++b)REQUIRE((fd.segment(4*b,4)-analytic.segment(4*b,4)).norm()/analytic.segment(4*b,4).norm()<1e-6);
    }
    REQUIRE_THROWS(DDAssembler(mesh,db,doping,.02585,mobilityConfig(),recombination));
}

TEST_CASE("VTU PhuMob uses inverse triangle areas at shared vertices",
          "[element_box][phumob_box][vtu]") {
    auto mesh = pairMesh(.9, false, false, .3);
    mesh.buildBoxGeometry(options());
    MaterialDatabase db;
    DopingModel doping(4);
    for (Index i = 0; i < 4; ++i)
        doping.setNodeDoping(i, i == 3 ? 5.e24 : 1.e22, 0.);
    DDSolution state;
    state.psi = state.phin = state.phip = VectorXd::Zero(4);
    state.n = VectorXd::Constant(4, 1.e22);
    state.p = VectorXd::Constant(4, 1.e16);
    const auto cfg = mobilityModelConfigFromJson(nlohmann::json{{"model","phumob"},
        {"edge_averaging","element_box_phumob"},{"doping_concentration_basis","total_impurity"}});
    DDSolutionVtkOptions output;
    output.format = "vtu";
    output.fields = {"eMobility","hMobility"};
    const auto path = std::filesystem::temp_directory_path() / "vela_element_box_transport_mu.vtu";
    writeDDSolutionVTK(path.string(), mesh, db, doping, state, cfg,
                       {}, {}, {}, 300., {}, {}, nullptr, false, &output);
    std::ifstream input(path);
    const std::string xml{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    input.close();
    std::filesystem::remove(path);
    for (const std::string name : {"eMobility", "hMobility"}) {
        CAPTURE(name);
        const auto start = xml.find("Name=\"" + name + "\"");
        REQUIRE(start != std::string::npos);
        std::istringstream values(xml.substr(xml.find('>', start) + 1));
        double a, b, top, bottom;
        REQUIRE(bool(values >> a >> b >> top >> bottom));
        REQUIRE(top > bottom);
        const auto carrier = name == "eMobility" ? CarrierType::Electron : CarrierType::Hole;
        const auto uniform = evaluatePhuMobScalar(carrier, {1.e22, 0., 1.e22, 1.e16, 300.}, cfg.phuMob);
        REQUIRE(top == Catch::Approx(uniform.mobility * 1.e4).epsilon(1.e-11));
        REQUIRE(a == Catch::Approx(.75 * top + .25 * bottom).epsilon(1.e-11));
        REQUIRE(b == a);
    }
}

TEST_CASE("PhuMob box candidate requires explicit geometry and complete live populations", "[element_box][phumob_box]")
{
    auto mesh=pairMesh();mesh.buildBoxGeometry(options());MaterialDatabase db;DopingModel doping(4);
    auto cfg=mobilityModelConfigFromJson(nlohmann::json{{"model","phumob"},
        {"edge_averaging","element_box_phumob"},{"doping_concentration_basis","total_impurity"}});
    REQUIRE_NOTHROW(detail::validateElementBoxMobilityContext(mesh,cfg,scaling().regionResolvedInterfaceAssembly));
    REQUIRE_THROWS(mobilityModelConfigFromJson(nlohmann::json{{"model","phumob_lombardi"},{"edge_averaging","element_box_phumob"}}));
    REQUIRE_THROWS(detail::validateElementBoxMobilityContext(mesh,cfg,{}));
    for(Index i=0;i<4;++i)doping.setNodeDoping(i,1e23,2e21);
    const auto model=makeMobilityModel(cfg);const auto mats=detail::buildCellMaterials(mesh,db,300);
    const auto ec=detail::buildEdgeCellMap(mesh);
    VectorXd n=VectorXd::Constant(4,8e22),p=VectorXd::Constant(4,3e20);
    detail::EdgeMobilityCarrierState populations{n(0),n(2),p(0),p(2),&n,&p};
    Index edge=0;while(!(mesh.getEdge(edge).n0==0&&mesh.getEdge(edge).n1==2))++edge;
    REQUIRE_THROWS(detail::elementBoxEdgeMobility(ec,mesh,doping,*model,mats,edge,CarrierType::Electron,cfg));
    const Real first=detail::elementBoxEdgeMobility(ec,mesh,doping,*model,mats,edge,CarrierType::Electron,cfg,&populations);
    // Change only the third vertex, keeping the legacy endpoint state fixed.
    n(1)*=4.;p(1)*=2.;
    const Real second=detail::elementBoxEdgeMobility(ec,mesh,doping,*model,mats,edge,CarrierType::Electron,cfg,&populations);
    const auto scalar=[&](Index i){return evaluatePhuMobScalar(CarrierType::Electron,
        {doping.donors(i),doping.acceptors(i),n(i),p(i),300.},cfg.phuMob).mobility;};
    // The upper cell has independently known box fractions (1/4,1/4,1/2).
    const Real expected=.25*scalar(0)+.25*scalar(1)+.5*scalar(2);
    REQUIRE(std::abs(second/expected-1)<2e-13);
    REQUIRE(std::abs(second/first-1)>1e-3);
    REQUIRE_THROWS(DDAssembler(mesh,db,doping,constants::Vt_300,cfg,{}));
}

TEST_CASE("PhuMob tangents respect different cell temperatures at shared vertices",
          "[element_box][phumob_box]")
{
    auto mesh = pairMesh(.9, false, false, .8);
    mesh.buildBoxGeometry(options());
    MaterialDatabase db;
    DopingModel doping(4);
    for (Index i = 0; i < 4; ++i)
        doping.setNodeDoping(i, 1e23, 2e21);
    auto cfg = mobilityConfig();
    cfg.model = "phumob";
    cfg.edgeAveraging = "element_box_phumob";
    auto materials = detail::buildCellMaterials(mesh, db, 300.);
    materials[1].temperature_K = 355.;
    const auto cells = detail::buildEdgeCellMap(mesh);
    const auto model = makeMobilityModel(cfg);
    const VectorXd n = VectorXd::LinSpaced(4, 8e22, 2e23);
    const VectorXd p = VectorXd::LinSpaced(4, 1e20, 4e21);
    detail::EdgeMobilityCarrierState state;
    state.electrons = &n;
    state.holes = &p;
    for (const auto carrier : {CarrierType::Electron, CarrierType::Hole}) {
        detail::PhuMobNodeTable table;
        table.resize(4, cfg, true);
        for (Index c = 0; c < 2; ++c)
            detail::elementBoxCellMobility(mesh, doping, *model, materials[c], c, carrier,
                &cfg, &state, nullptr, nullptr, &table);
        REQUIRE(table.samples[0].temperature == 355.);
        for (Index e = 0; e < mesh.numEdges(); ++e) {
            const auto expected = detail::elementBoxPhuMobDerivatives(
                cells, mesh, doping, materials, e, carrier, cfg, n, p);
            const auto actual = detail::elementBoxPhuMobDerivatives(
                cells, mesh, doping, materials, e, carrier, cfg, n, p, nullptr, nullptr, nullptr, &table);
            REQUIRE_FALSE(expected.empty());
            REQUIRE(expected.size() == actual.size());
            for (std::size_t k = 0; k < actual.size(); ++k) {
                CHECK(expected[k].node == actual[k].node);
                CHECK(expected[k].electrons == actual[k].electrons);
                CHECK(expected[k].holes == actual[k].holes);
            }
        }
    }
}

TEST_CASE("Element mobility follows the live bias and local temperature on a fixed interface",
          "[phumob_box][element_lombardi][element_hfs]")
{
    const auto mesh = surfaceMesh();
    const auto edges = detail::buildEdgeCellMap(mesh);
    MaterialDatabase db;
    auto materials = detail::buildCellMaterials(mesh, db, 300.);
    DopingModel doping(5);
    for (Index i = 0; i < 5; ++i)
        doping.setNodeDoping(i, 1e23 * (1 + i), 3e21);
    auto cfg = elementLombardiConfig();
    const std::string driveMode = GENERATE("surface_only", "electric_field_parallel_to_interface", "quasi_fermi_gradient");
    if (driveMode == "surface_only") {
        // Element high-field saturation is qualified only at 300 K.
        materials[1].temperature_K = 355.;
    } else {
        cfg.model = "phumob_field_lombardi";
        cfg.highFieldGradientDiscretization = "element_vertex_partial_layer";
        cfg.highFieldDrivingForce = driveMode;
        if (!cfg.usesInterfaceParallelHighField()) {
            cfg.gradQfContactField = GradQfContactField::QuasiFermiGradient;
            cfg.electronInterfaceHfsRefDensity = 5e22;
            cfg.holeInterfaceHfsRefDensity = 7e21;
        }
    }
    const auto model = makeMobilityModel(cfg);
    auto shared = cfg;
    detail::prepareSurfaceMobilityGeometry(shared, mesh, edges, &materials);
    REQUIRE(shared.surface.cellNormalFields.empty());
    const VectorXd qf = VectorXd::LinSpaced(5, -.02, .04);
    for (Real bias : {.03, .16}) {
        const VectorXd psi = VectorXd::LinSpaced(5, 0., bias);
        const VectorXd n = VectorXd::LinSpaced(5, bias * 1e23, 2e23);
        const VectorXd p = VectorXd::LinSpaced(5, 4e22, bias * 1e22);
        const detail::EdgeMobilityCarrierState state{0., 0., 0., 0., &n, &p, &qf, &qf};
        auto fresh = cfg;
        detail::updateSurfaceMobilityCellGeometry(fresh, mesh, edges, psi, 1., &materials);
        detail::updateSurfaceMobilityCellGeometry(shared, mesh, edges, psi, 1., &materials);
        REQUIRE(shared.surface.cellNormalFields == fresh.surface.cellNormalFields);
        for (auto carrier : {CarrierType::Electron, CarrierType::Hole}) {
            const bool electron = carrier == CarrierType::Electron;
            detail::PhuMobNodeTable table;
            table.resize(5, shared, true);
            for (Index c : {0, 0, 1, 0}) {
                const Real temperature = *materials[c].temperature_K;
                const Real normal = detail::liveSurfaceNormalFieldForCell(fresh, mesh, psi, c);
                const auto direct = [&](std::size_t k) {
                    const auto i = mesh.getCell(c).node_ids[k];
                    const Real bulk = evaluatePhuMobScalar(carrier, {doping.donors(i),
                        doping.acceptors(i), n(i), p(i), temperature}, fresh.phuMob).mobility;
                    const auto surface = evaluateElementLombardi(bulk, normal, fresh.surface.nodeDistances[i],
                        doping.totalImpurity(i), temperature, electron ? fresh.electronLombardi : fresh.holeLombardi, fresh);
                    if (driveMode == "surface_only") return surface.mobility;
                    const auto drive = detail::elementHighFieldDrive(fresh, mesh, c, psi, &qf,
                        electron ? n(i) : p(i), fresh.interfaceHfsRefDensity(carrier));
                    return evaluateElementCanali(surface.mobility, drive.field,
                        electron ? fresh.electronField : fresh.holeField, fresh.elementHighFieldCutoff()).mobility;
                };
                const Real expected = static_cast<Real>(detail::tri3VertexAverage<ArithmeticReal, ArithmeticReal>(
                    detail::cellBoxNodeMeasures(mesh, c), direct));
                CHECK(detail::elementBoxCellMobility(mesh, doping, *model, materials[c], c, carrier,
                    &shared, &state, &psi, nullptr, &table) == expected);
            }
            for (Index e = 0; e < mesh.numEdges(); ++e) {
                const auto plain = detail::elementBoxPhuMobDerivatives(
                    edges, mesh, doping, materials, e, carrier, fresh, n, p, &psi, &qf, &qf);
                const auto cached = detail::elementBoxPhuMobDerivatives(
                    edges, mesh, doping, materials, e, carrier, shared, n, p, &psi, &qf, &qf, &table);
                REQUIRE(cached.size() == plain.size());
                for (std::size_t k = 0; k < cached.size(); ++k) {
                    CHECK(cached[k].electrons == plain[k].electrons);
                    CHECK(cached[k].holes == plain[k].holes);
                    CHECK(cached[k].potential == plain[k].potential);
                    CHECK(cached[k].quasiFermi == plain[k].quasiFermi);
                }
            }
        }
    }
}

TEST_CASE("PhuMob box assembly retains a weak third-vertex column and port conservation", "[element_box][phumob_box]")
{
    auto mesh=pairMesh();mesh.buildBoxGeometry(options());
    Contact contact;contact.name="test";contact.node_ids={0};mesh.addContact(contact);
    MaterialDatabase db;DopingModel doping(4);
    for(Index i=0;i<4;++i)doping.setNodeDoping(i,5e27,2e23);
    auto cfg=mobilityConfig();cfg.model="phumob";cfg.edgeAveraging="element_box_phumob";
    const auto rec=recombinationModelConfig({"none"});
    CoupledDDAssembler assembler(mesh,db,doping,constants::Vt_300,cfg,rec,{}, {},{}, {},scaling());
    const Real ni=db.getMaterial("Si",300.).ni;
    CoupledDDState state;
    state.psi=VectorXd(4);state.psi<<0.,.01,-.02,0.;
    state.phin=state.psi.array()-constants::Vt_300*std::log(5e27/ni);
    state.phip=state.psi.array()+constants::Vt_300*std::log(1e3/ni);
    const auto x=assembler.pack(state);const auto J=assembler.assembleJacobian(x,{});
    const auto edges=assembler.sgEdgeFluxDiagnostics(x,{});
    const auto edge=std::find_if(edges.begin(),edges.end(),[](const auto& e){return e.node0==0&&e.node1==1;});
    REQUIRE(edge!=edges.end());
    // Edge 0-3 is at flat quasi-Fermi potential. Thus column p_3 in row n_0
    // only receives mobility coupling through the opposite edge 0-1.
    // Independent triangle cotangents and squared lengths give this fraction.
    const Real diagonalG=(.9*.9-.25)/(2*.9)+(.3*.3-.25)/(2*.3);
    const Real outerG=.5/(2*.9);
    const Real thirdMeasure=2*outerG*(.25+.9*.9)/4;
    const Real volume=2*(diagonalG/4+outerG*(.25+.9*.9)/4)+thirdMeasure;
    const Real hpDerivative=1.8252671486063443e-28;
    const Real expected=edge->electronFlux/edge->electronMobility_m2_V_s*
        hpDerivative*(thirdMeasure/volume)/constants::Vt_300;
    REQUIRE(expected!=0.);
    REQUIRE(std::abs(J.coeff(4,11)/expected-1)<1e-10);
    for(int block:{1,2})for(int col=0;col<12;++col) {
        Real sum=0,scale=0;
        for(int row=4*block;row<4*(block+1);++row){sum+=J.coeff(row,col);scale+=std::abs(J.coeff(row,col));}
        REQUIRE(std::abs(sum)<=5e-15*scale);
    }
    DDSolution solution;solution.psi=state.psi;solution.phin=state.phin;solution.phip=state.phip;
    solution.n=assembler.electronDensity(x);solution.p=assembler.holeDensity(x);
    ContactCurrent port(mesh,db,doping,cfg,300.,scaling());
    const auto actual=port.compute(solution,"test"),reference=port.computeFromResidual(assembler,x,"test");
    REQUIRE(std::abs(actual.totalCurrent/reference.totalCurrent-1)<2e-12);
    // The independent port calculation does not use the residual's table.
    // A neighboring carrier change must invalidate both nodal and cell data.
    auto shifted = state;
    shifted.phin[3] += .025;
    const auto updated = assembler.pack(shifted);
    solution.phin = shifted.phin;
    solution.n = assembler.electronDensity(updated);
    const Real live = port.compute(solution,"test").totalCurrent;
    REQUIRE(live != actual.totalCurrent);
    REQUIRE(live == Catch::Approx(port.computeFromResidual(assembler,updated,"test").totalCurrent).epsilon(2e-12));
    REQUIRE(port.computeFromResidual(assembler,x,"test").totalCurrent == reference.totalCurrent);
    REQUIRE_THROWS(assembler.transportEdgeJacobianDiagnostics(x,{},1e-6));
}

TEST_CASE("PhuMob box full Jacobian columns converge under independent state differences", "[element_box][phumob_box]")
{
    auto mesh=pairMesh();mesh.buildBoxGeometry(options());MaterialDatabase db;DopingModel doping(4);
    for(Index i=0;i<4;++i)doping.setNodeDoping(i,1e23*(i+1),2e22*(4-i));
    auto cfg=mobilityConfig();cfg.model="phumob";cfg.edgeAveraging="element_box_phumob";
    CoupledDDAssembler assembler(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"none"}),{}, {},{}, {},scaling());
    const Real ni=db.getMaterial("Si",300.).ni;
    CoupledDDState state;state.psi=VectorXd(4);state.psi<<.01,.015,-.01,.008;
    state.phin=VectorXd(4);state.phip=VectorXd(4);
    for(int i=0;i<4;++i){
        state.phin(i)=state.psi(i)-constants::Vt_300*std::log(3e22*(i+1)/ni);
        state.phip(i)=state.psi(i)+constants::Vt_300*std::log(2e22*(4-i)/ni);
    }
    const auto x=assembler.pack(state);const auto J=assembler.assembleJacobian(x,{});
    for(int column=0;column<12;++column) {
        VectorXd direction=VectorXd::Zero(12);direction(column)=1.;const VectorXd analytic=J*direction;
        for(Real h:{1e-5,3e-6,1e-6}) {
            const VectorXd fd=(assembler.residual(x+h*direction,{})-assembler.residual(x-h*direction,{}))/(2*h);
            for(int block=0;block<3;++block) {
                const Real scale=analytic.segment(4*block,4).norm();
                if(scale==0.)continue;
                CAPTURE(column,block,h);
                REQUIRE((fd.segment(4*block,4)-analytic.segment(4*block,4)).norm()/scale<2e-6);
            }
        }
    }
}

TEST_CASE("Fermi PhuMob box includes degenerate and opposite-vertex density derivatives", "[element_box][phumob_box][fermi]") {
    const std::string transportMode = GENERATE("generalized_einstein", "effective_band_sg");
    CAPTURE(transportMode);
    const bool average=GENERATE(false,true);
    auto mesh=pairMesh(average?.3:.9);auto geometry=options();
    if(average)geometry.cellBoxPolicy=BoxGeometryBuilder::CellBoxPolicy::AverageIntersection;
    mesh.buildBoxGeometry(geometry);MaterialDatabase db;DopingModel doping(4);
    for(Index i=0;i<4;++i)doping.setNodeDoping(i,1e26*(i+1),2e25);
    auto cfg=mobilityConfig();cfg.model="phumob";cfg.edgeAveraging="element_box_phumob";
    auto scales=scaling();auto sources=recombinationModelConfig({"none"});
    if(average){scales.poissonChargeVolumePolicy=PoissonChargeVolumePolicy::MaterialLocalBox;
        sources=recombinationModelConfig({"srh","auger"});sources.volumePolicy="material_local_box";}
    CoupledDDAssembler assembler(mesh,db,doping,constants::Vt_300,cfg,sources,
        {},{}, {},{},scales,{},CarrierStatisticsConfig{.model = "fermi_dirac", .transport = transportMode});
    const auto mat=db.getMaterial("Si",300.);
    CoupledDDState state{VectorXd(4),VectorXd(4),VectorXd(4)};
    for(int i=0;i<4;++i) {
        state.psi(i)=.02*i;
        state.phin(i)=electronQuasiFermiPotential(mat.ni,*mat.Nc_m3,state.psi(i),1e26*(i+1),constants::Vt_300,CarrierStatisticsConfig{.model = "fermi_dirac", .transport = transportMode});
        state.phip(i)=holeQuasiFermiPotential(mat.ni,*mat.Nv_m3,state.psi(i),2e25*(4-i),constants::Vt_300,CarrierStatisticsConfig{.model = "fermi_dirac", .transport = transportMode});
    }
    const auto x=assembler.pack(state);const auto J=assembler.assembleJacobian(x,{});
    for(int col=0;col<12;++col) {
        VectorXd d=VectorXd::Zero(12);d(col)=1.;
        const VectorXd analytic=J*d;
        for(Real h:{3e-6,1e-6}) {
            const VectorXd fd=(assembler.residual(x+h*d,{})-assembler.residual(x-h*d,{}))/(2*h);
            for(int block=0;block<3;++block) {
                const Real scale=std::max(analytic.segment(4*block,4).norm(),fd.segment(4*block,4).norm());
                if(scale==0.)continue;
                CAPTURE(col,block,h);
                REQUIRE((fd.segment(4*block,4)-analytic.segment(4*block,4)).norm()/scale<2e-5);
            }
        }
    }
}

TEST_CASE("Element PhuMob constant material bypasses density and field scattering", "[element_box][phumob_box]") {
    auto mesh=pairMesh();mesh.buildBoxGeometry(options());MaterialDatabase db;DopingModel doping(4);
    auto cfg=mobilityConfig();cfg.model="phumob";cfg.edgeAveraging="element_box_phumob";cfg.constantMaterials={"Si"};
    const auto model=makeMobilityModel(cfg);const auto mats=detail::buildCellMaterials(mesh,db,300.);
    const auto ec=detail::buildEdgeCellMap(mesh);VectorXd n=VectorXd::Constant(4,1e27),p=VectorXd::Constant(4,1e22);
    detail::EdgeMobilityCarrierState population{n(0),n(1),p(0),p(1),&n,&p};
    for(CarrierType carrier:{CarrierType::Electron,CarrierType::Hole}) {
        const Real mu=detail::elementBoxEdgeMobility(ec,mesh,doping,*model,mats,0,carrier,cfg,&population);
        REQUIRE(mu==Catch::Approx(carrier==CarrierType::Electron?mats[0].mun:mats[0].mup).epsilon(1e-14));
        REQUIRE(detail::elementBoxPhuMobDerivatives(ec,mesh,doping,mats,0,carrier,cfg,n,p).empty());
    }
}

TEST_CASE("PhuMob SG source signals population domain errors without regularizing density", "[element_box][phumob_avalanche]") {
    for (Real p:{0.,-1.,std::numeric_limits<Real>::infinity(),std::numeric_limits<Real>::quiet_NaN()}) {
        REQUIRE_THROWS_AS(detail::phumobSourceLog(p),PopulationDomainError);
        REQUIRE_THROWS_AS(detail::phumobSourceLog(detail::Tri3LocalForwardDual(p)),PopulationDomainError);
    }
    const Real tiny=std::numeric_limits<Real>::min();
    REQUIRE(detail::phumobSourceLog(tiny)==std::log(tiny));
    REQUIRE(detail::phumobSourceLog(1.)==0.);
}

TEST_CASE("Fermi PhuMob element avalanche preserves pair generation and its full Jacobian", "[element_box][fermi][phumob_avalanche]") {
    const std::string transportMode = GENERATE("generalized_einstein", "effective_band_sg");
    CAPTURE(transportMode);
    auto mesh=surfaceMesh();MaterialDatabase db;DopingModel doping(5);
    for(Index i=0;i<5;++i)doping.setNodeDoping(i,2e25*(i+1),1e24);
    auto cfg=elementLombardiConfig();cfg.model="phumob_field_lombardi";
    cfg.highFieldDrivingForce="quasi_fermi_gradient";
    cfg.highFieldGradientDiscretization="element_vertex_partial_layer";
    ImpactIonizationModelConfig impact;impact.model="van_overstraeten";
    impact.contactElectricFieldFallback=GENERATE(false,true);
    CAPTURE(impact.contactElectricFieldFallback);
    impact.generation="current_density";impact.drivingForce="quasi_fermi_gradient";
    impact.currentApproximation=GENERATE("phumob_element_density_grad_qf","phumob_element_sg_best_vertex");
    CAPTURE(impact.currentApproximation);
    impact.quasiFermiGradientDiscretization="cell_gradient";
    impact.sourceMappingMode="element_vertex_box_measure";impact.sourceJacobianMode="local_ad";
    REQUIRE_NOTHROW(detail::validateImpactIonizationDrivingForce(impact,"test"));
    auto invalid=impact;invalid.sourceJacobianMode="finite_difference";
    REQUIRE_THROWS(detail::validateImpactIonizationDrivingForce(invalid,"test"));
    CoupledDDAssembler assembler(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"none"}),
        {},impact, {},{},scaling(),{},CarrierStatisticsConfig{.model = "fermi_dirac", .transport = transportMode});
    ImpactIonizationModelConfig noImpact;
    CoupledDDAssembler transport(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"none"}),
        {},noImpact, {},{},scaling(),{},CarrierStatisticsConfig{.model = "fermi_dirac", .transport = transportMode});
    const auto mat=db.getMaterial("Si",300.);
    CoupledDDState state{VectorXd(5),VectorXd(5),VectorXd(5)};
    for(int i=0;i<5;++i) {
        state.psi(i)=.15*i;
        state.phin(i)=electronQuasiFermiPotential(mat.ni,*mat.Nc_m3,state.psi(i),2e25*(i+1),constants::Vt_300,CarrierStatisticsConfig{.model = "fermi_dirac", .transport = transportMode});
        state.phip(i)=holeQuasiFermiPotential(mat.ni,*mat.Nv_m3,state.psi(i),1e24*(6-i),constants::Vt_300,CarrierStatisticsConfig{.model = "fermi_dirac", .transport = transportMode});
    }
    const auto x=assembler.pack(state),y=transport.pack(state);
    REQUIRE_FALSE(assembler.impactIonizationActiveBranchFingerprint(x).empty());
    const VectorXd source=assembler.residual(x,{})-transport.residual(y,{});
    REQUIRE(source.head(5).norm()==0.);
    REQUIRE(source.segment(5,5).norm()>0.);
    // Assembled carrier equations both use particle continuity, so pair
    // generation enters the two residual blocks with the same sign.
    REQUIRE((source.segment(5,5)-source.tail(5)).norm()/source.segment(5,5).norm()<1e-12);
    REQUIRE(source(8)==0.); REQUIRE(source(13)==0.); // oxide-only vertex
    DDSolution solution;solution.psi=state.psi;solution.phin=state.phin;solution.phip=state.phip;
    solution.n=assembler.electronDensity(x);solution.p=assembler.holeDensity(x);
    const auto probe=evaluateBVProcessProbe(mesh,doping,solution,cfg,impact,{},db,300.,1.);
    auto uncachedProbeConfig=cfg;
    uncachedProbeConfig.highFieldCells.clear();
    const auto uncachedProbe=evaluateBVProcessProbe(mesh,doping,solution,uncachedProbeConfig,impact,{},db,300.,1.);
    REQUIRE(uncachedProbe.records.size()==probe.records.size());
    REQUIRE(uncachedProbe.totalSourceIntegral==Catch::Approx(probe.totalSourceIntegral).epsilon(2e-12));
    REQUIRE(probe.totalSourceIntegral==Catch::Approx(-source.segment(5,5).sum()).epsilon(2e-12));
    for(const auto& record:probe.records) {
        REQUIRE(record.supportKind=="phumob_element_vertex");
        REQUIRE(record.activeBranches.find("flux_sign=not_applicable")!=std::string::npos);
        REQUIRE(std::isfinite(record.lowFieldMobility));
        REQUIRE(record.finalMobility<=record.lowFieldMobility);
        const auto expectedField = impact.contactElectricFieldFallback && record.contactAdjacent
            ? record.electricFieldVector.norm() : (impact.currentApproximation=="phumob_element_sg_best_vertex"
                ? (record.contactAdjacent?record.quasiFermiGradientVector.norm():record.highFieldDrive) : record.quasiFermiGradientVector.norm());
        REQUIRE(record.impactField==Catch::Approx(expectedField).epsilon(2e-12));
        if(impact.currentApproximation=="phumob_element_sg_best_vertex") {
            REQUIRE(record.currentVectorProvenance=="sg_best_vertex_effective_band");
            REQUIRE(record.generationRate==Catch::Approx(record.alpha*record.currentVector.norm()).epsilon(2e-12));
        }
    }
    const auto J=assembler.assembleJacobian(x,{});
    auto sourceJ=J;sourceJ-=transport.assembleJacobian(y,{});
    for(int col=0;col<15;++col) {
        VectorXd d=VectorXd::Zero(15);d(col)=1.;
        for(Real h:{3e-6,1e-6}) {
            const VectorXd fd=(assembler.residual(x+h*d,{})-assembler.residual(x-h*d,{}))/(2*h);
            const VectorXd exact=J*d;
            const VectorXd sourceFd=(assembler.residual(x+h*d,{})-transport.residual(y+h*d,{})
                -assembler.residual(x-h*d,{})+transport.residual(y-h*d,{}))/(2*h);
            const VectorXd sourceExact=sourceJ*d;
            const Real sourceScale=std::max(sourceFd.norm(),sourceExact.norm());
            CAPTURE(impact.currentApproximation,col,h);
            if(sourceScale>1e-30)
                REQUIRE((sourceFd-sourceExact).norm()/sourceScale<5e-5);
            for(int block=0;block<3;++block) {
                const Real size=std::max(fd.segment(5*block,5).norm(),exact.segment(5*block,5).norm());
                if(size==0.)continue;
                CAPTURE(col,block,h);
                REQUIRE((fd.segment(5*block,5)-exact.segment(5*block,5)).norm()/size<3e-5);
            }
        }
    }
}

TEST_CASE("PhuMob material routing leaves PolySilicon at its material mobility with no avalanche", "[element_box][phumob_avalanche]") {
    DeviceMesh mesh;
    for(int cell=0;cell<2;++cell) {
        for(int k=0;k<3;++k) {
            Node node;node.id=mesh.numNodes();node.x=(3*cell+(k==1?1.:k==2?.5:0.))*1e-6;
            node.y=(k==2?.8660254037844386:0.)*1e-6;mesh.addNode(node);
        }
        Cell tri;tri.id=cell;tri.type=CellType::Tri3;tri.region_id=cell;
        tri.node_ids={Index(3*cell),Index(3*cell+1),Index(3*cell+2)};mesh.addCell(tri);
        Region region;region.id=cell;region.name=region.material=cell?"PolySilicon":"Si";
        region.cell_ids={Index(cell)};mesh.addRegion(region);
    }
    mesh.buildEdges();mesh.buildBoxGeometry(options());MaterialDatabase db;
    auto poly=db.getMaterial("Si",300.);poly.name="PolySilicon";poly.mun=.1417;poly.mup=.04705;db.addMaterial(poly);
    auto mats=detail::buildCellMaterials(mesh,db,300.);DopingModel doping(6);
    for(Index i=0;i<6;++i)doping.setNodeDoping(i,3e26,0.);
    auto cfg=mobilityConfig();cfg.model="phumob";cfg.edgeAveraging="element_box_phumob";
    cfg.constantMaterials={"PolySilicon"};const auto model=makeMobilityModel(cfg);
    VectorXd n=VectorXd::Constant(6,3e26),p=VectorXd::Constant(6,1e5);
    detail::EdgeMobilityCarrierState population{n(0),n(1),p(0),p(1),&n,&p};
    for(CarrierType carrier:{CarrierType::Electron,CarrierType::Hole}) {
        const Real constant=carrier==CarrierType::Electron?poly.mun:poly.mup;
        REQUIRE(detail::elementBoxCellMobility(mesh,doping,*model,mats[1],1,carrier,&cfg,&population)==constant);
        REQUIRE(detail::elementBoxCellMobility(mesh,doping,*model,mats[0],0,carrier,&cfg,&population)<constant);
    }
    std::array<Real,3> z{0.,.1,.2},density{3e26,3e26,3e26};
    const auto source=detail::phumobElementAvalancheSourceIntegralsLocal(
        ImpactIonizationModelConfig{},cfg,mesh,doping,mats,1,z,z,z,density,density);
    for(int k=0;k<3;++k) REQUIRE(source.combined[k]==0.);
}

TEST_CASE("Independent SRH area preserves Poisson and uses one residual Jacobian measure", "[srh_volume]") {
    auto mesh=pairMesh();mesh.buildBoxGeometry(options());MaterialDatabase db;DopingModel doping(4);
    auto cfg=mobilityConfig();cfg.model="phumob";cfg.edgeAveraging="element_box_phumob";
    auto rec=recombinationModelConfig({"srh"},1e-12,3e-12);
    auto baseScaling=scaling();baseScaling.regionResolvedInterfaceAssembly.poissonChargeNodeVolume="signed_transport";
    CoupledDDAssembler base(mesh,db,doping,constants::Vt_300,cfg,rec,{}, {},{}, {},baseScaling);
    CoupledDDState state;state.psi=VectorXd::Constant(4,.01);state.phin=VectorXd::Constant(4,-.04);state.phip=VectorXd::Constant(4,.04);
    const auto x=base.pack(state);const auto mats=detail::buildCellMaterials(mesh,db,300.);
    const auto signedVolumes=detail::computeTransportSignedAverageBoxNodeVolumes(mesh,mats);
    for(double fraction:{-.01,0.,.01,1.}) {
        auto spec=baseScaling;spec.regionResolvedInterfaceAssembly.srhSignedTransportVolumeFraction=fraction;
        CoupledDDAssembler candidate(mesh,db,doping,constants::Vt_300,cfg,rec,{}, {},{}, {},spec);
        for(bool split:{false,true}) {
            base.enableSplitDDState(split);candidate.enableSplitDDState(split);
            const auto r0=base.residual(x,{}),r=candidate.residual(x,{});
            REQUIRE((r.head(4)-r0.head(4)).norm()==0.);
            for(int i=0;i<4;++i) {
                const double v=mesh.getNode(i).volume;
                const double ratio=fraction==1.?signedVolumes[i]/v:1.+fraction*(signedVolumes[i]/v-1.);
                for(int block:{1,2})REQUIRE(r(4*block+i)/r0(4*block+i)==Catch::Approx(ratio).epsilon(1e-12));
            }
            const auto J=candidate.assembleJacobian(x,{});
            for(int col=0;col<12;++col) {
                VectorXd d=VectorXd::Zero(12);d(col)=1e-7;
                VectorXd fd;
                if(split){VectorXd a,b;fd=candidate.splitRuntime()->symmetricDifference(x,d,{},a,b)/1e-7;}
                else fd=(candidate.residual(x+d,{})-candidate.residual(x-d,{}))/(2e-7);
                const VectorXd analytic=J.col(col);
                REQUIRE((fd-analytic).norm()/analytic.norm()<2e-6);
            }
        }
    }
    auto invalid=baseScaling;invalid.regionResolvedInterfaceAssembly.srhSignedTransportVolumeFraction=1.;
    REQUIRE_THROWS(CoupledDDAssembler(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"srh","auger"}),{}, {},{}, {},invalid));
    invalid.regionResolvedInterfaceAssembly.transportNodeVolume=true;
    REQUIRE_THROWS(CoupledDDAssembler(mesh,db,doping,constants::Vt_300,cfg,rec,{}, {},{}, {},invalid));
    REQUIRE_THROWS(newtonConfigFromJson(nlohmann::json{{"region_resolved_interface_assembly",{{"srh_signed_transport_volume_fraction",1.01}}}}));
}

TEST_CASE("Element Masetti averages vertex mobility over the cell box",
          "[element_box_transport]")
{
    auto mesh = surfaceMesh();
    MaterialDatabase database;
    const auto materials = detail::buildCellMaterials(mesh, database, 300.0);
    const auto edgeCells = detail::buildEdgeCellMap(mesh);
    DopingModel doping(mesh.numNodes());
    for (Index node = 0; node < mesh.numNodes(); ++node)
        doping.setNodeDoping(node, node == 2 ? 8e24 : 1e22, 0.0);
    const auto config = mobilityModelConfigFromJson(nlohmann::json{
        {"model", "masetti_field_lombardi"}, {"edge_averaging", "element_box_masetti"},
        {"doping_concentration_basis", "total_impurity"}});
    detail::validateElementBoxMobilityContext(mesh, config, scaling().regionResolvedInterfaceAssembly);
    const auto mobility = makeMobilityModel(config);
    for (Index edge = 0; edge < mesh.numEdges(); ++edge) {
        const auto& ends = mesh.getEdge(edge);
        if (ends.n0 != 0 || ends.n1 != 1)
            continue;
        const auto measures = detail::cellBoxNodeMeasures(mesh, 0);
        const Real absent = std::numeric_limits<Real>::quiet_NaN();
        const Real low = mobility->electronMobility(materials[0], 1e22, 0., 0., 0., absent, absent);
        const Real high = mobility->electronMobility(materials[0], 8e24, 0., 0., 0., absent, absent);
        const Real expected = ((measures[0] + measures[1]) * low + measures[2] * high) /
                              (measures[0] + measures[1] + measures[2]);
        REQUIRE(detail::edgeMobility(edgeCells, mesh, doping, *mobility, materials,
                    edge, CarrierType::Electron, 0.0, &config) ==
                Catch::Approx(expected).epsilon(1e-13));
        REQUIRE(expected < low);
        return;
    }
    FAIL("Expected the Si/oxide interface edge");
}

TEST_CASE("Cell-local box Masetti limits each triangle before averaging",
          "[element_box_transport][surface][fermi]")
{
    const auto mesh = surfaceMesh();
    MaterialDatabase database;
    const auto materials = detail::buildCellMaterials(mesh, database, 300.0);
    const auto edgeCells = detail::buildEdgeCellMap(mesh);
    DopingModel doping(mesh.numNodes());
    for (Index node = 0; node < mesh.numNodes(); ++node)
        doping.setNodeDoping(node, 1e23, 0.0);
    auto config = mobilityModelConfigFromJson(nlohmann::json{
        {"model", "masetti_field_lombardi"}, {"edge_averaging", "element_box_masetti"},
        {"doping_concentration_basis", "total_impurity"},
        {"high_field_driving_force", "quasi_fermi_gradient"},
        {"high_field_gradient_discretization", "element_box_cell"},
        {"jacobian_field_derivatives", false}});
    const auto mobility = makeMobilityModel(config);
    VectorXd qf(5);
    qf << 0., 0.3, 0., 0., -0.1;
    const detail::EdgeMobilityCarrierState state{0., 0., 0., 0., nullptr, nullptr, &qf, &qf};
    bool checked = false;
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const auto& edge = mesh.getEdge(edgeId);
        if (edge.n0 != 0 || edge.n1 != 2)
            continue;
        const Real w0 = detail::cellBoxEdgeCoefficient(mesh, 0, edgeId);
        const Real w1 = detail::cellBoxEdgeCoefficient(mesh, 1, edgeId);
        REQUIRE(w0 > 0.);
        REQUIRE(w1 > 0.);
        const Real factor = config.surface.coordinateFieldFactor;
        const Real e0 = std::hypot(3e7, 1.875e7) * factor;
        const Real e1 = std::hypot(1e7, 0.625e7) * factor;
        const Real noSurface = std::numeric_limits<Real>::quiet_NaN();
        const Real mu0 = mobility->electronMobility(
            materials[0], 1e23, 0., 0., e0, noSurface, noSurface);
        const Real mu1 = mobility->electronMobility(
            materials[1], 1e23, 0., 0., e1, noSurface, noSurface);
        const Real expected = (w0 * mu0 + w1 * mu1) / (w0 + w1);
        REQUIRE(detail::edgeMobility(edgeCells, mesh, doping, *mobility, materials, edgeId,
            CarrierType::Electron, 7e7, &config, nullptr, &state) ==
            Catch::Approx(expected).epsilon(1e-12));
        checked = true;
    }
    REQUIRE(checked);

    const CarrierStatisticsConfig statistics{"fermi_dirac"};
    CoupledDDAssembler reference(mesh, database, doping, constants::Vt_300, config,
        recombinationModelConfig({"srh"}), {}, {}, {}, {}, scaling(), {}, statistics);
    config.prepareBoxMasettiLombardi = true;
    CoupledDDAssembler prepared(mesh, database, doping, constants::Vt_300, config,
        recombinationModelConfig({"srh"}), {}, {}, {}, {}, scaling(), {}, statistics);
    VectorXd x = VectorXd::Zero(15);
    x.segment(5, 5) = qf;
    x.tail(5) = -qf;
    const VectorXd expected = reference.residual(x, {});
    REQUIRE((prepared.residual(x, {}) - expected).norm() <= 1e-12 * expected.norm());
    const SparseMatrixd expectedJacobian = reference.assembleJacobian(x, {});
    const SparseMatrixd actualJacobian = prepared.assembleJacobian(x, {});
    REQUIRE((actualJacobian - expectedJacobian).norm() <= 1e-8 * expectedJacobian.norm());
}

TEST_CASE("Default Masetti averages nodal mobility with legacy edge geometry",
          "[element_box_transport]")
{
    auto mesh = pairMesh(0.9, true);
    mesh.buildBoxGeometry();
    MaterialDatabase database;
    const auto materials = detail::buildCellMaterials(mesh, database, 300.0);
    const auto edgeCells = detail::buildEdgeCellMap(mesh);
    DopingModel doping(mesh.numNodes());
    doping.setNodeDoping(0, 1e22, 0.0);
    doping.setNodeDoping(1, 1e22, 0.0);
    doping.setNodeDoping(2, 8e24, 0.0);
    auto config = mobilityModelConfigFromJson("masetti_field");
    REQUIRE(usesVertexSampledMasetti(config));
    const auto mobility = makeMobilityModel(config);
    constexpr Real field = 6e5;
    const auto evaluate = [&](const MobilityModelConfig& policy) {
        return detail::edgeMobility(edgeCells, mesh, doping, *mobility, materials,
            0, CarrierType::Electron, field, &policy);
    };
    const Real low = mobility->electronMobility(materials[0], 1e22, 0.0, 0.0, field);
    const Real high = mobility->electronMobility(materials[0], 8e24, 0.0, 0.0, field);
    REQUIRE(evaluate(config) == Catch::Approx((2.0 * low + high) / 3.0).epsilon(1e-13));

    config.edgeAveraging = "legacy";
    const auto& edge = mesh.getEdge(0);
    const Real midpoint = (doping.netDoping(edge.n0) + doping.netDoping(edge.n1)) / 2.0;
    REQUIRE(evaluate(config) == Catch::Approx(
        mobility->electronMobility(materials[0], midpoint, 0.0, 0.0, field)));

    config.edgeAveraging = "auto";
    config.dopingConcentrationBasis = "cell_reconstructed_total_impurity";
    REQUIRE_FALSE(usesVertexSampledMasetti(config));
}

TEST_CASE("Diagnostic transport QF linearization preserves residuals and source derivatives", "[element_box][diagnostic_qf]") {
    DeviceMesh mesh;
    for(int y=-1;y<4;++y)for(int x=0;x<4;++x){Node n;n.id=mesh.numNodes();n.x=x*1e-8;n.y=y*1e-8;mesh.addNode(n);}
    Region si;si.id=0;si.name="Si";si.material="Si";Region ox;ox.id=1;ox.name="oxide";ox.material="SiO2";
    for(int y=0;y<4;++y)for(int x=0;x<3;++x)for(int t=0;t<2;++t) {
        Index a=y*4+x,b=a+1,c=a+4,d=c+1;Cell cell;cell.id=mesh.numCells();cell.type=CellType::Tri3;cell.region_id=y==0?1:0;
        cell.node_ids=t?std::vector<Index>{a,d,c}:std::vector<Index>{a,b,d};
        (y==0?ox:si).cell_ids.push_back(cell.id);mesh.addCell(cell);
    }
    mesh.addRegion(si);mesh.addRegion(ox);mesh.buildEdges();mesh.buildBoxGeometry(options());Contact contact;contact.name="test";contact.node_ids={19};mesh.addContact(contact);
    MaterialDatabase db;DopingModel doping(20);
    for(Index i=0;i<20;++i)doping.setNodeDoping(i,2e25*(i+1),1e24);
    auto cfg=elementLombardiConfig();cfg.model="phumob_field_lombardi";
    cfg.highFieldDrivingForce="quasi_fermi_gradient";
    cfg.highFieldGradientDiscretization="element_vertex_partial_layer";
    ImpactIonizationModelConfig impact;impact.model="van_overstraeten";
    impact.contactElectricFieldFallback=GENERATE(false,true);
    CAPTURE(impact.contactElectricFieldFallback);
    impact.generation="current_density";impact.drivingForce="quasi_fermi_gradient";
    impact.currentApproximation=GENERATE(std::string("phumob_element_density_grad_qf"),
                                         std::string("phumob_element_sg_best_vertex"));
    impact.quasiFermiGradientDiscretization="cell_gradient";
    impact.sourceMappingMode="element_vertex_box_measure";impact.sourceJacobianMode="local_ad";
    REQUIRE_NOTHROW(detail::validateImpactIonizationDrivingForce(impact,"test"));
    auto laggedImpact=impact;laggedImpact.sourceJacobianMode="frozen";
    const bool sgSource=impact.currentApproximation=="phumob_element_sg_best_vertex";
    if (sgSource)
        REQUIRE_NOTHROW(detail::validateImpactIonizationDrivingForce(laggedImpact,"test"));
    else
        REQUIRE_THROWS(detail::validateImpactIonizationDrivingForce(laggedImpact,"test"));
    CoupledDDAssembler assembler(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"none"}),
        {},impact, {},{},scaling(),{},CarrierStatisticsConfig{"fermi_dirac"});
    ImpactIonizationModelConfig noImpact;
    CoupledDDAssembler transport(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"none"}),
        {},noImpact, {},{},scaling(),{},CarrierStatisticsConfig{"fermi_dirac"});
    const auto mat=db.getMaterial("Si",300.);
    CoupledDDState state{VectorXd(20),VectorXd(20),VectorXd(20)};
    for(int i=0;i<20;++i) {
        state.psi(i)=.15*i;
        state.phin(i)=electronQuasiFermiPotential(mat.ni,*mat.Nc_m3,state.psi(i),2e25*(i+1),constants::Vt_300,CarrierStatisticsConfig{"fermi_dirac"});
        state.phip(i)=holeQuasiFermiPotential(mat.ni,*mat.Nv_m3,state.psi(i),1e24*(21-i),constants::Vt_300,CarrierStatisticsConfig{"fermi_dirac"});
    }
    const auto x=assembler.pack(state),y=transport.pack(state);
    REQUIRE_FALSE(assembler.impactIonizationActiveBranchFingerprint(x).empty());
    const VectorXd residual=assembler.residual(x,{});
    const SparseMatrixd exact=assembler.assembleJacobian(x,{}), exactTransport=transport.assembleJacobian(y,{});
    if (sgSource) {
        CoupledDDAssembler laggedAssembler(mesh,db,doping,constants::Vt_300,cfg,
            recombinationModelConfig({"none"}),{},laggedImpact,{},{},scaling(),{},
            CarrierStatisticsConfig{"fermi_dirac"});
        REQUIRE(laggedAssembler.residual(x,{})==residual);
        const SparseMatrixd laggedJacobian=laggedAssembler.assembleJacobian(x,{});
        const SparseMatrixd expected=assembler.assembleSourceDiagnosticJacobian(x,{},2);
        REQUIRE((laggedJacobian-expected).norm()==0.);
        REQUIRE((laggedJacobian-exact).norm()>0.);
    }
    assembler.setDiagnosticFreezeTransportQfMobility(true);
    transport.setDiagnosticFreezeTransportQfMobility(true);
    REQUIRE((assembler.residual(x,{}).array()==residual.array()).all());
    const SparseMatrixd frozen=assembler.assembleJacobian(x,{}), frozenTransport=transport.assembleJacobian(y,{});
    const SparseMatrixd matched=assembler.assembleSourceDiagnosticJacobian(x,{},1);
    const SparseMatrixd lagged=assembler.assembleSourceDiagnosticJacobian(x,{},2);
    REQUIRE((assembler.residual(x,{}).array()==residual.array()).all());
    REQUIRE((lagged-frozenTransport).norm()<=1e-12*std::max(1.,frozenTransport.norm()));
    const SparseMatrixd sourceMobility=frozen-matched;
    REQUIRE(sourceMobility.norm()>0.);
    REQUIRE(sourceMobility.topRows(20).norm()==0.);
    REQUIRE(sourceMobility.leftCols(20).norm()==0.);
    REQUIRE((SparseMatrixd(sourceMobility.middleRows(20,20))-SparseMatrixd(sourceMobility.bottomRows(20))).norm()
            <=1e-12*sourceMobility.norm());
    CoupledDDBoundaryConditions dbc;dbc.psi[19]=0.;dbc.phin[19]=0.;dbc.phip[19]=0.;
    for(int mode:{0,1,2}) {
        const auto j=assembler.assembleSourceDiagnosticJacobian(x,dbc,mode);
        for(int row:{19,39,59}) {
            REQUIRE(j.coeff(row,row)==1.);
            REQUIRE(VectorXd(j.row(row).transpose()).squaredNorm()==1.);
        }
    }
    REQUIRE_THROWS(assembler.assembleSourceDiagnosticJacobian(x,{},3));
    REQUIRE_THROWS(transport.assembleSourceDiagnosticJacobian(y,{},1));
    const SparseMatrixd removed=exact-frozen, removedTransport=exactTransport-frozenTransport;
    REQUIRE(removed.norm()>0.);
    REQUIRE((removed-removedTransport).norm()/removed.norm()<1e-12);
    REQUIRE(removed.leftCols(20).norm()==0.);
    REQUIRE(removed.topRows(20).norm()==0.);
    for(int col=0;col<60;++col) {
        VectorXd v=removed.col(col);
        REQUIRE(std::abs(v.segment(20,20).sum())<=1e-12*v.norm());
        REQUIRE(std::abs(v.tail(20).sum())<=1e-12*v.norm());
    }
    assembler.setDiagnosticFreezeTransportQfMobility(false);
    REQUIRE((assembler.assembleJacobian(x,{})-exact).norm()==0.);
    auto invalidMobility=cfg;invalidMobility.jacobianFieldDerivatives=false;
    REQUIRE_THROWS(CoupledDDAssembler(mesh,db,doping,constants::Vt_300,invalidMobility,
        recombinationModelConfig({"none"}),{},impact,{}, {},scaling(),{},CarrierStatisticsConfig{"fermi_dirac"}));
}

TEST_CASE("SG source reconstruction retains equilibrium response and affine currents", "[phumob_avalanche][sg_source]") {
    const auto mesh=surfaceMesh();
    auto cell=mesh.getCell(0);
    for(bool electron:{false,true}) for(bool reverse:{false,true}) {
        if(reverse)std::swap(cell.node_ids[1],cell.node_ids[2]);
        std::array<Real,3> density{2e23,2e23,2e23},qf;
        for(int k=0;k<3;++k) {
            const auto& node=mesh.getNode(cell.node_ids[k]);
            qf[k]=2e6*node.x-3e6*node.y;
        }
        for(int best=0;best<3;++best) {
            const auto j=detail::phumobSourceSgVector(mesh,cell,best,density,qf,constants::Vt_300,electron);
            REQUIRE(j[0]==Catch::Approx(-4e29).epsilon(2e-13));
            REQUIRE(j[1]==Catch::Approx(6e29).epsilon(2e-13));
        }
        using D=detail::Tri3LocalForwardDual;
        std::array<D,3> dn{D(2e23),D(2e23),D(2e23)},df;
        for(int k=0;k<3;++k)df[k]=D::variable(0.,k);
        const auto j=detail::phumobSourceSgVector(mesh,cell,0,dn,df,constants::Vt_300,electron);
        const auto gradient=detail::localAdTri3Gradient(mesh,cell,df);
        for(int d=0;d<2;++d) {
            REQUIRE(j[d].value==0.);
            for(int k=0;k<3;++k)
                REQUIRE(j[d].derivative[k]==Catch::Approx(-2e23*gradient[d].derivative[k]).epsilon(2e-13));
        }
    }
    // Extreme QF drop must not overflow expm1; reversal preserves orientation.
    const auto f=detail::phumobSourceSgDrop(1e10,1e20,800.,constants::Vt_300);
    const auto r=detail::phumobSourceSgDrop(1e20,1e10,-800.,constants::Vt_300);
    REQUIRE(std::isfinite(f));REQUIRE(f==-r);
}

TEST_CASE("Paired SG source subtracts products in the requested concentration unit",
          "[phumob_avalanche][sg_source]") {
    using D = detail::Tri3LocalForwardDual;
    constexpr Real reference = 1.4824351e10;
    constexpr Real from = 3026486.156106373;
    constexpr Real to = 447651.0498401759;
    constexpr Real argument = -1.9111435187928585;
    constexpr Real vt = constants::Vt_300;
    const Real dq = argument - std::log(to / from);

    // The rounded signed numerator for the captured edge was three ULPs.
    const Real expected = -3.4924596548080444e-10 * (vt * reference);
    const auto result = detail::phumobPairedSourceSgDrop(from * reference, to * reference,
                                                      dq, vt, reference);
    CHECK(result == expected);
    const auto tangent = detail::phumobPairedSourceSgDrop(D(from * reference), D(to * reference),
                                                        D::variable(dq, 0), vt, reference);
    REQUIRE(tangent.value == result);
    const Real step = 1e-5;
    const auto fluxAt = [&](Real delta) {
        return detail::phumobPairedSourceSgDrop(from * reference, to * reference,
                                               dq + delta, vt, reference);
    };
    CHECK(tangent.derivative[0] == Catch::Approx((fluxAt(step) - fluxAt(-step)) / (2 * step)).epsilon(1e-8));

    const auto equilibrium = detail::phumobPairedSourceSgDrop(D(reference), D(reference),
                                                            D::variable(0., 0), vt, reference);
    CHECK(equilibrium.value == 0.);
    CHECK(equilibrium.derivative[0] == Catch::Approx(vt * reference));
    const auto forward = detail::phumobPairedSourceSgDrop(1e10, 1e20, 800., vt, reference);
    const auto backward = detail::phumobPairedSourceSgDrop(1e20, 1e10, -800., vt, reference);
    CHECK(std::isfinite(forward));
    CHECK(forward == -backward);
}

TEST_CASE("Paired SG source reads the physical concentration reference from a V2 deck",
          "[phumob_avalanche][sg_source]") {
    const std::string key = "sg_bernoulli_reference_density_cm3";
    nlohmann::json source = {
        {"model", "van_overstraeten"}, {"generation", "current_density"},
        {"current_approximation", "phumob_element_sg_best_vertex"},
        {"driving_force", "quasi_fermi_gradient"},
        {"quasi_fermi_gradient_discretization", "cell_gradient"},
        {"source_mapping_mode", "element_vertex_box_measure"}, {"source_jacobian", "local_ad"},
        {key, 1.4824351e10}
    };
    const auto parse = [&] {
        const auto deck = canonicalizeDeck({
            {"format_version", 2}, {"solver", {{"impact_ionization", source}}}
        });
        return newtonConfigFromJson(deck.at("solver")).impactIonization;
    };
    const auto cfg = parse();
    REQUIRE(cfg.sgBernoulliReferenceDensityCm3);
    CHECK(*cfg.sgBernoulliReferenceDensityCm3 == 1.4824351e10);
    source[key] = "material_ni";
    const auto materialReference = parse();
    CHECK(materialReference.sgBernoulliUseMaterialNi);
    CHECK_FALSE(materialReference.sgBernoulliReferenceDensityCm3);
    Material material;
    material.ni = 1.4638805412559162e10;
    CHECK(detail::phumobSgReferenceDensity(materialReference, {}, material) == material.ni);
    source[key] = -1.;
    REQUIRE_THROWS_WITH(parse(), Catch::Matchers::ContainsSubstring(key));
}

TEST_CASE("Reduced population initialization keeps paired avalanche and restricts Bank-Rose",
          "[phumob_avalanche][bank_rose]") {
    const UnitScalingConfig units(UnitScalingMode::UnitScaling);
    nlohmann::json input = {
        {"state_variables","potential_density"}, {"primary_variable_coordinates","unit"},
        {"coupled_operator","legacy"}, {"carrier_statistics",{{"model","boltzmann"}}},
        {"population_stopping_rule","native_approx"}, {"line_search",false},
        {"poisson_electron_initialization",true}, {"bank_rose",{{"enabled",true}}},
        {"mobility", {{"model","phumob_field_lombardi"},
            {"high_field_driving_force","electric_field_parallel_to_interface"},
            {"high_field_gradient_discretization","element_vertex_partial_layer"},
            {"edge_averaging","element_box_phumob"}, {"doping_concentration_basis","total_impurity"},
            {"surface",{{"discretization","element_distance_gradient"}}}}},
        {"impact_ionization", {{"model","van_overstraeten"}, {"generation","current_density"},
            {"current_approximation","phumob_element_sg_best_vertex"},
            {"driving_force","quasi_fermi_gradient"},
            {"quasi_fermi_gradient_discretization","cell_gradient"},
            {"source_mapping_mode","element_vertex_box_measure"}, {"source_jacobian","local_ad"}}}
    };
    const auto parse = [&] { return newtonConfigFromJson(input, units); };
    const auto config = parse();
    REQUIRE(config.bankRose.enabled);
    REQUIRE(config.poissonElectronInitialization);
    REQUIRE(config.impactIonization.model == "van_overstraeten");
    SECTION("full coupled Newton retains the existing Bank-Rose restriction") {
        input["poisson_electron_initialization"] = false;
        REQUIRE_THROWS_AS(parse(), std::invalid_argument);
    }
    SECTION("frozen avalanche source is outside the reduced profile") {
        input["impact_ionization"]["source_jacobian"] = "frozen";
        REQUIRE_THROWS_AS(parse(), std::invalid_argument);
    }
}

TEST_CASE("SG source keeps the first local vertex for an exact maximum-angle tie",
          "[phumob_avalanche][sg_source][sg_vertex_order]") {
    const std::string key = "sg_vertex_reference_length_um";
    nlohmann::json source = {
        {"model", "van_overstraeten"}, {"generation", "current_density"},
        {"current_approximation", "phumob_element_sg_best_vertex"},
        {"driving_force", "quasi_fermi_gradient"},
        {"quasi_fermi_gradient_discretization", "cell_gradient"},
        {"source_mapping_mode", "element_vertex_box_measure"}, {"source_jacobian", "local_ad"}
    };
    const auto parse = [&] {
        const auto deck = canonicalizeDeck({
            {"format_version", 2}, {"solver", {{"impact_ionization", source}}}
        });
        return newtonConfigFromJson(deck.at("solver")).impactIonization;
    };
    const auto legacy = parse();
    CHECK_FALSE(legacy.sgVertexReferenceLengthUm);
    source[key] = 0.;
    REQUIRE_THROWS_WITH(parse(), Catch::Matchers::ContainsSubstring(key));
    source[key] = 1.;
    const auto strict = parse();
    REQUIRE(strict.sgVertexReferenceLengthUm == 1.);

    auto mesh = surfaceMesh(true);
    MaterialDatabase db;
    DopingModel doping(mesh.numNodes());
    auto cfg = elementLombardiConfig();
    cfg.model = "phumob_field_lombardi";
    cfg.highFieldDrivingForce = "quasi_fermi_gradient";
    cfg.highFieldGradientDiscretization = "element_vertex_partial_layer";
    const auto mats = detail::buildCellMaterials(mesh, db, 300.);
    const auto edges = detail::buildEdgeCellMap(mesh);
    detail::updateElementHighFieldGeometry(cfg, mesh, edges, mats);
    detail::updateSurfaceMobilityCellGeometry(
        cfg, mesh, edges, VectorXd::Zero(mesh.numNodes()), 1., &mats);
    const std::array<Real,3> psi{0.,0.,0.}, fn{0.,.2,-.1}, fp{0.,-.1,.2};
    const std::array<Real,3> n{2e25,2e25,2e25}, p{3e20,3e20,3e20};
    detail::PhuMobElementAvalancheDiagnostics diag;
    const auto& triangle = mesh.getCell(0);
    detail::phumobElementAvalancheSourceIntegralsLocal(
        legacy, cfg, mesh, doping, mats, 0, psi, fn, fp, n, p, &diag);
    CHECK(triangle.node_ids[diag.sourceVertex] == 0);
    detail::phumobElementAvalancheSourceIntegralsLocal(
        strict, cfg, mesh, doping, mats, 0, psi, fn, fp, n, p, &diag);
    CHECK(triangle.node_ids[diag.sourceVertex] == 1);

    Cell rotated = triangle;
    rotated.node_ids = {2, 0, 1};
    const auto vertex = detail::phumobFirstMaximumAngleVertex(mesh, rotated, 1e6, 1.);
    CHECK(rotated.node_ids[vertex] == 0);
}

TEST_CASE("SG maximum-angle ties follow the cyclic cell order only on equal scores",
          "[phumob_avalanche][sg_source]") {
    // The two base vertices are tied; the apex is never a candidate.
    for (const double shift : {0., 1e-14, -1e-14}) {
        DeviceMesh mesh;
        for (Index i = 0; i < 3; ++i) {
            Node n;
            n.id = i;
            n.x = i == 2 ? .5 + shift : double(i);
            n.y = i == 2 ? 1. : 0.;
            mesh.addNode(n);
        }
        for (Index start = 0; start < 3; ++start) {
            Cell cell;
            cell.type = CellType::Tri3;
            for (Index j = 0; j < 3; ++j)
                cell.node_ids.push_back((start + j) % 3);
            const auto k = detail::phumobFirstMaximumAngleVertex(mesh, cell, 1., 1.);
            const Index expected = shift == 0. ? (start == 1 ? 1 : 0) : (shift > 0. ? 1 : 0);
            CAPTURE(shift, start);
            CHECK(cell.node_ids[k] == expected);
        }
    }
}

TEST_CASE("SG source applies partial layer projection to current and force", "[phumob_avalanche][sg_source]") {
    auto mesh=surfaceMesh();MaterialDatabase db;DopingModel doping(5);
    auto cfg=elementLombardiConfig();cfg.model="phumob_field_lombardi";
    cfg.highFieldDrivingForce="quasi_fermi_gradient";
    cfg.highFieldGradientDiscretization="element_vertex_partial_layer";
    const auto mats=detail::buildCellMaterials(mesh,db,300.);
    const auto ec=detail::buildEdgeCellMap(mesh);
    VectorXd potential=VectorXd::Zero(5);
    detail::updateElementHighFieldGeometry(cfg,mesh,ec,mats);
    detail::updateSurfaceMobilityCellGeometry(cfg,mesh,ec,potential,1.,&mats);
    // Supply a rank-one x-tangent partial layer. The geometry routine is tested
    // separately; here source current must use that same map as alpha and HFS.
    cfg.highFieldCells[0].contact=false;
    cfg.highFieldCells[0].stencil={1e8,0.,0.,0.};
    ImpactIonizationModelConfig impact;impact.model="van_overstraeten";
    impact.currentApproximation="phumob_element_sg_best_vertex";
    std::array<Real,3> psi{0.,0.,0.},fn{0.,.2,-.1},fp{0.,-.1,.2};
    std::array<Real,3> n{2e25,2e25,2e25},p{3e20,3e20,3e20};
    detail::PhuMobElementAvalancheDiagnostics diag;
    const auto result=detail::phumobElementAvalancheSourceIntegralsLocal(
        impact,cfg,mesh,doping,mats,0,psi,fn,fp,n,p,&diag);
    REQUIRE(diag.electronDrive==Catch::Approx(2e7));
    REQUIRE(diag.holeDrive==Catch::Approx(1e7));
    REQUIRE(diag.electronSgCurrent[1]==0.);REQUIRE(diag.holeSgCurrent[1]==0.);
    REQUIRE(diag.electronSgCurrent[0]==Catch::Approx(-2e25*2e7*diag.electronMobility[0]).epsilon(2e-13));
    REQUIRE(diag.holeSgCurrent[0]==Catch::Approx(3e20*1e7*diag.holeMobility[0]).epsilon(2e-13));
    const auto volume=detail::cellBoxNodeMeasures(mesh,0);
    for(int k=0;k<3;++k) {
        REQUIRE(result.electron[k]/volume[k]==Catch::Approx(result.electron[0]/volume[0]).epsilon(2e-13));
        REQUIRE(result.hole[k]/volume[k]==Catch::Approx(result.hole[0]/volume[0]).epsilon(2e-13));
    }
}

TEST_CASE("Effective band configuration preserves port and residual consistency", "[element_box][fermi][effective_band]")
{
    const std::string mode=GENERATE("generalized_einstein","effective_band_sg");
    const CarrierStatisticsConfig statistics{.model = "fermi_dirac", .transport = mode};
    const nlohmann::json j={{"carrier_statistics",{{"model","fermi_dirac"},{"transport",mode}}}};
    REQUIRE(newtonConfigFromJson(j).carrierStatistics.transport==mode);
    auto bad=j;bad["carrier_statistics"]["transport"]="unknown";
    REQUIRE_THROWS(newtonConfigFromJson(bad));
    bad=j;bad["carrier_statistics"]["model"]="boltzmann";
    if(mode=="effective_band_sg") REQUIRE_THROWS(newtonConfigFromJson(bad));
    auto mesh=pairMesh();mesh.buildBoxGeometry(options());
    Contact contact;contact.name="test";contact.node_ids={0};mesh.addContact(contact);
    MaterialDatabase db;DopingModel doping(4);
    auto cfg=mobilityConfig();cfg.model="phumob";cfg.edgeAveraging="element_box_phumob";
    for(Index i=0;i<4;++i)doping.setNodeDoping(i,1e26,1e24);
    CoupledDDAssembler a(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"none"}),{},{},{},{},scaling(),{},statistics);
    const auto mat=db.getMaterial("Si",300.);
    CoupledDDState s{VectorXd(4),VectorXd(4),VectorXd(4)};
    for(int i=0;i<4;++i){
        s.psi(i)=.02*i;
        s.phin(i)=electronQuasiFermiPotential(mat.ni,*mat.Nc_m3,s.psi(i),1e26*(i+1),constants::Vt_300,statistics);
        s.phip(i)=holeQuasiFermiPotential(mat.ni,*mat.Nv_m3,s.psi(i),2e25*(4-i),constants::Vt_300,statistics);
    }
    const auto x=a.pack(s);
    DDSolution sol;sol.psi=s.psi;sol.phin=s.phin;sol.phip=s.phip;
    sol.n=a.electronDensity(x);sol.p=a.holeDensity(x);
    ContactCurrent port(mesh,db,doping,cfg,300.,scaling(),{},statistics);
    const auto direct=port.compute(sol,"test"), residual=port.computeFromResidual(a,x,"test");
    REQUIRE(direct.electronCurrent==Catch::Approx(residual.electronCurrent).epsilon(2e-12));
    REQUIRE(direct.holeCurrent==Catch::Approx(residual.holeCurrent).epsilon(2e-12));
    REQUIRE(direct.electronDriftCurrent+direct.electronDiffusionCurrent==Catch::Approx(direct.electronCurrent).epsilon(2e-12));
    REQUIRE(direct.holeDriftCurrent+direct.holeDiffusionCurrent==Catch::Approx(direct.holeCurrent).epsilon(2e-12));
    if(mode=="effective_band_sg"){
        DensityGradientQuantumPotentialConfig quantum;quantum.enabled=true;
        REQUIRE_THROWS(ContactCurrent(mesh,db,doping,cfg,300.,scaling(),{},statistics,quantum));
        REQUIRE_THROWS(CoupledDDAssembler(mesh,db,doping,constants::Vt_300,cfg,recombinationModelConfig({"none"}),{},{},{},{},scaling(),{},statistics,quantum));
    }
}

TEST_CASE("Separate SG bands retain the native near-equilibrium electron and hole drift",
          "[element_box_transport][sg_drift]")
{
    constexpr Real psi0 = 19.315567324468834;
    constexpr Real psi1 = 19.290727044502702;
    constexpr Real holeNarrowingDifference = 0.01634382084731012;
    const detail::SgBandOffset band0{159.54857279715642, holeNarrowingDifference};
    const detail::SgBandOffset band1{159.54040088673278, 0.0};
    const Real electron = detail::sgSeparateBandArgument(psi0, psi1, band0, band1, true);
    const Real hole = detail::sgSeparateBandArgument(psi0, psi1, band0, band1, false);
    CHECK(electron == -0.033012190389772655);
    CHECK(hole == 0.016668369542462536);
    CHECK(electron == -detail::sgSeparateBandArgument(psi1, psi0, band1, band0, true));
    CHECK(hole == -detail::sgSeparateBandArgument(psi1, psi0, band1, band0, false));
}

TEST_CASE("Compensated PhuMob preserves interface transport, inactive rows and raw contact flux",
          "[element_box][population][compensated]")
{
    auto mesh = surfaceMesh();
    MaterialDatabase materials;
    DopingModel doping(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i)
        doping.setNodeDoping(i, 1e24 * (i + 1), 1e23);
    const std::string model = GENERATE("phumob", "phumob_lombardi", "phumob_field_lombardi");
    CAPTURE(model);
    auto mobility = model == "phumob"
        ? mobilityModelConfigFromJson(nlohmann::json{{"model", model},
            {"edge_averaging", "element_box_phumob"}, {"doping_concentration_basis", "total_impurity"}})
        : elementLombardiConfig();
    if (model == "phumob_field_lombardi") {
        mobility.model = model;
        mobility.highFieldDrivingForce = "quasi_fermi_gradient";
        mobility.highFieldGradientDiscretization = "element_vertex_partial_layer";
    }
    auto spec = scaling();
    spec.enabled = true;
    spec.V0 = constants::Vt_300;
    spec.C0 = 1e21;
    spec.D0 = .01;
    spec.stateVariables = "potential_density";
    spec.regionResolvedInterfaceAssembly.poissonChargeNodeVolume = "signed_transport";
    const bool bulk = model == "phumob";
    if (!bulk)
        spec.regionResolvedInterfaceAssembly.srhSignedTransportVolumeFraction = 1.;
    BandgapNarrowingConfig narrowing;
    narrowing.model = "old_slotboom";
    auto source = recombinationModelConfig({"srh"});
    if (bulk) {
        const bool withSrh = GENERATE(false, true);
        source = withSrh ? recombinationModelConfig({"srh", "auger"})
                         : recombinationModelConfig({"auger"});
    }
    CoupledDDAssembler dd(mesh, materials, doping, constants::Vt_300, mobility,
        source, narrowing, {}, {}, {}, spec);
    DDSolution state;
    state.psi = VectorXd::LinSpaced(5, 0.04, 0.10);
    state.n = VectorXd::LinSpaced(5, 2e22, 5e22);
    state.p = VectorXd::LinSpaced(5, 5e21, 2e22);
    state.n[3] = state.p[3] = 0.;
    state.populationLow = VectorXd::Zero(15);
    const auto x = dd.packPopulation(state.psi, state.n, state.p);
    const VectorXd ordinary = dd.residual(x, {});
    const auto comp = dd.compensatedPopulationDiagnostics(
        state.psi, state.n, state.p, state.populationLow, {});
    for (const int offset : {0, 5, 10}) {
        CAPTURE(offset);
        const auto block = ordinary.segment<5>(offset);
        REQUIRE(block.norm() > 0.);
        CHECK((comp.residual.segment<5>(offset) - block).norm() < 1.e-11 * block.norm());
    }
    CoupledDDBoundaryConditions gate;
    gate.psi[3] = state.psi[3] / spec.V0;
    SparseMatrixd jacobian;
    const auto constrained = dd.compensatedPopulationDiagnostics(
        state.psi, state.n, state.p, state.populationLow, gate, false, &jacobian);
    CHECK_FALSE(constrained.constrainedTerms[3].electronContinuityActive);
    CHECK_FALSE(constrained.constrainedTerms[3].holeContinuityActive);
    for (const int i : {3, 8, 13}) {
        CHECK(std::abs(constrained.residual[i]) < 1.e-14);
        CHECK(jacobian.coeff(i, i) == 1.);
    }
    if (bulk) {
        // With mobility frozen the opposite-carrier column contains only the
        // derivative of the volume-integrated pair source in log coordinates.
        const auto rate = [&](Real step) {
            VectorXd holes = state.p;
            holes[1] *= std::exp(step);
            const auto trial = dd.compensatedPopulationDiagnostics(
                state.psi, state.n, holes, state.populationLow, {});
            return trial.unconstrainedTerms[1].electronRecombination;
        };
        constexpr Real h = 1.e-5;
        const Real slope = (rate(h) - rate(-h)) / (2. * h);
        REQUIRE(slope > 0.);
        CHECK(jacobian.coeff(6, 11) == Catch::Approx(slope).epsilon(1.e-7));
    }
    // A separate SG affinity must never silently select the intrinsic drift.
    auto separate = narrowing;
    separate.sentaurusSgAffinity_eV = 4.0727403846153845;
    CoupledDDAssembler unsupported(mesh, materials, doping, constants::Vt_300, mobility,
        source, separate, {}, {}, {}, spec);
    CHECK_THROWS_AS(unsupported.compensatedPopulationDiagnostics(
        state.psi, state.n, state.p, state.populationLow, {}), std::invalid_argument);

    ContactCurrent post(mesh, materials, doping, mobility, 300., spec, narrowing);
    const auto port = post.computeCompensatedContacts(state).at("test").totals;
    const auto& row = comp.unconstrainedTerms[1];
    const Real factor = -constants::q * dd.continuityResidualScale();
    CHECK(port.electronCurrent == Catch::Approx(factor * row.electronFlux).epsilon(1.e-12));
    CHECK(port.holeCurrent == Catch::Approx(factor * row.holeFlux).epsilon(1.e-12));
}

TEST_CASE("Separate SG bands linearize both PhuMob population equations",
          "[element_box_transport][sg_drift]")
{
    auto mesh = surfaceMesh();
    MaterialDatabase materials;
    DopingModel doping(5);
    for (Index i = 0; i < 5; ++i)
        doping.setNodeDoping(i, 1e24 * (i + 1), 1e23);
    auto mobility = elementLombardiConfig();
    mobility.model = "phumob_field_lombardi";
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "element_vertex_partial_layer";
    BandgapNarrowingConfig narrowing;
    narrowing.model = "old_slotboom";
    narrowing.sentaurusSgAffinity_eV = 4.0727403846153845;
    auto coordinates = scaling();
    coordinates.stateVariables = "potential_density";
    CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300, mobility,
        recombinationModelConfig({"none"}), narrowing, {}, {}, {}, coordinates);
    const VectorXd psi = VectorXd::LinSpaced(5, 0.04, 0.10);
    VectorXd n = VectorXd::LinSpaced(5, 2e22, 5e22);
    VectorXd p = VectorXd::LinSpaced(5, 5e21, 2e22);
    n(3) = p(3) = 0.0; // Oxide-only vertex has no carrier slots.
    const VectorXd x = assembler.packPopulation(psi, n, p);
    VectorXd direction(15);
    direction << 0.01, -0.02, 0.03, -0.01, 0.02,
        1e21, -2e21, 3e21, 0., -4e21, -1e21, 2e21, -1e21, 0., 4e21;
    constexpr Real h = 1e-5;
    const VectorXd derivative = assembler.assembleJacobian(x, {}) * direction;
    const VectorXd finiteDifference =
        (assembler.residual(x + h * direction, {}) -
         assembler.residual(x - h * direction, {})) / (2 * h);
    for (const int offset : {5, 10}) {
        CAPTURE(offset);
        const auto expected = finiteDifference.segment<5>(offset);
        REQUIRE(expected.norm() > 0.);
        CHECK((derivative.segment<5>(offset) - expected).norm() / expected.norm() < 3e-5);
    }
}

TEST_CASE("Separate SG bands in the PhuMob probe use the saved potential and populations",
          "[element_box][phumob_avalanche][sg_source]")
{
    auto mesh = surfaceMesh();
    MaterialDatabase materials;
    DopingModel doping(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i)
        doping.setNodeDoping(i, 1e24, 1e23);
    auto mobility = elementLombardiConfig();
    mobility.model = "phumob_field_lombardi";
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "element_vertex_partial_layer";
    ImpactIonizationModelConfig impact;
    impact.model = "van_overstraeten";
    impact.generation = "current_density";
    impact.drivingForce = "quasi_fermi_gradient";
    impact.currentApproximation = "phumob_element_sg_best_vertex";
    impact.quasiFermiGradientDiscretization = "cell_gradient";
    impact.sourceMappingMode = "element_vertex_box_measure";
    impact.sourceJacobianMode = "local_ad";
    impact.contactElectricFieldFallback = true;
    impact.sgBernoulliUseMaterialNi = true;
    BandgapNarrowingConfig narrowing;
    narrowing.model = "old_slotboom";
    narrowing.sentaurusSgAffinity_eV = 4.05;

    // Freeze the diagnostic QF inputs to isolate electrostatic drift. At
    // uniform doping and density the SG flux is pure drift on a contact cell.
    DDSolution state;
    state.psi = VectorXd::LinSpaced(5, 0., 0.8);
    state.phin = state.phip = VectorXd::Zero(5);
    state.n = VectorXd::Constant(5, 2e22);
    state.p = VectorXd::Constant(5, 3e21);
    const auto probe = evaluateBVProcessProbe(
        mesh, doping, state, mobility, impact, narrowing, materials, 300., 1.);
    REQUIRE(probe.totalSourceIntegral > 0.);
    int checked = 0;
    for (const auto& record : probe.records) {
        if (!record.contactAdjacent)
            continue;
        const auto density = record.carrier == "electron" ? state.n[0] : state.p[0];
        const auto drift = density * record.finalMobility * record.electricFieldVector.norm();
        REQUIRE(drift > 0.);
        CHECK(record.currentVector.norm() == Catch::Approx(drift).epsilon(2e-12));
        ++checked;
    }
    CHECK(checked > 0);
    state.psi.setZero();
    const auto equilibrium = evaluateBVProcessProbe(
        mesh, doping, state, mobility, impact, narrowing, materials, 300., 1.);
    CHECK(equilibrium.totalSourceIntegral == 0.);
}

TEST_CASE("VTU SG avalanche integrates to the transport source at an oxide interface",
          "[element_box][phumob_avalanche][vtu]")
{
    auto mesh = surfaceMesh();
    MaterialDatabase db;
    DopingModel doping(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i)
        doping.setNodeDoping(i, 1e24, 1e23);
    auto mobility = elementLombardiConfig();
    mobility.model = "phumob_field_lombardi";
    mobility.highFieldDrivingForce = "electric_field_parallel_to_interface";
    mobility.highFieldGradientDiscretization = "element_vertex_partial_layer";
    ImpactIonizationModelConfig impact;
    impact.model = "van_overstraeten";
    impact.generation = "current_density";
    impact.drivingForce = "quasi_fermi_gradient";
    impact.currentApproximation = "phumob_element_sg_best_vertex";
    impact.quasiFermiGradientDiscretization = "cell_gradient";
    impact.sourceMappingMode = "element_vertex_box_measure";
    impact.sourceJacobianMode = "local_ad";
    impact.contactElectricFieldFallback = true;
    DDSolution state;
    state.stateVariables = "potential_density";
    state.psi = VectorXd::LinSpaced(5, 0., 0.8);
    const Real ni = db.getMaterial("Si", 300.).ni;
    state.phin = state.psi.array() - constants::Vt_300 * std::log(2e22 / ni);
    state.phip = state.psi.array() + constants::Vt_300 * std::log(3e21 / ni);
    state.n = VectorXd::Constant(5, 2e22);
    state.p = VectorXd::Constant(5, 3e21);
    const auto probe = evaluateBVProcessProbe(mesh, doping, state, mobility, impact, {}, db, 300., 1.);
    REQUIRE(probe.totalSourceIntegral > 0.);
    std::array<Real, 5> areas{}, sources{};
    for (const auto& record : probe.records) {
        if (record.carrier == "electron")
            areas.at(record.node0) += record.sourceMeasure;
        sources.at(record.node0) += record.sourceIntegral;
    }
    REQUIRE(sources[1] > 0.);
    REQUIRE(areas[3] == 0.);
    DDSolutionVtkOptions output;
    output.format = "vtu";
    output.fields = {"AvalancheGeneration"};
    const auto path = std::filesystem::temp_directory_path() / "vela_phumob_avalanche_box.vtu";
    writeDDSolutionVTK(path.string(), mesh, db, doping, state, mobility,
                       {}, impact, {}, 300., {}, {}, nullptr, false, &output);
    std::ifstream input(path);
    const std::string xml{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    input.close();
    std::filesystem::remove(path);
    const auto start = xml.find("Name=\"AvalancheGeneration\"");
    REQUIRE(start != std::string::npos);
    std::istringstream values(xml.substr(xml.find('>', start) + 1));
    for (std::size_t i = 0; i < areas.size(); ++i) {
        CAPTURE(i);
        double value;
        REQUIRE(bool(values >> value));
        if (areas[i] == 0.)
            CHECK(value == 0.);
        else
            CHECK(value * 1e6 * areas[i] == Catch::Approx(sources[i]).epsilon(1e-10));
    }
}

TEST_CASE("Box VTU current preserves the affine conventional current of both carriers",
          "[element_box][vtu]")
{
    auto mesh = pairMesh();
    mesh.buildBoxGeometry(options());
    MaterialDatabase db;
    DopingModel doping(4);
    DDSolution state;
    state.psi = state.phin = state.phip = VectorXd::Zero(4);
    state.n = VectorXd::Constant(4, 1.e22);
    state.p = VectorXd::Constant(4, 1.e16);
    for (Index i = 0; i < 4; ++i) {
        doping.setNodeDoping(i, 1.e22, 0.);
        const auto& point = mesh.getNode(i);
        state.psi[i] = state.phin[i] = state.phip[i] = 3.e4 * point.x - 5.e4 * point.y;
    }
    const auto cfg = mobilityModelConfigFromJson(nlohmann::json{{"model","phumob"},
        {"edge_averaging","element_box_phumob"},{"doping_concentration_basis","total_impurity"}});
    DDSolutionVtkOptions out;
    out.format = "vtu";
    out.boxTransport = true;
    out.fields = {"eCurrentDensity/Vector", "hCurrentDensity/Vector", "TotalCurrentDensity/Vector"};
    const auto file = std::filesystem::temp_directory_path() / "vela_affine_box_current.vtu";
    writeDDSolutionVTK(file.string(), mesh, db, doping, state, cfg,
                       {}, {}, {}, 300., {}, {}, nullptr, false, &out);
    std::ifstream input(file);
    const std::string xml{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    input.close();
    std::filesystem::remove(file);
    const auto conductivity = [&](CarrierType c, Real density) {
        return constants::q * density * evaluatePhuMobScalar(
            c, {1.e22, 0., 1.e22, 1.e16, 300.}, cfg.phuMob).mobility;
    };
    const Real n = conductivity(CarrierType::Electron, 1.e22);
    const Real p = conductivity(CarrierType::Hole, 1.e16);
    for (const auto& [name, sigma] : std::array{
             std::pair{"eCurrentDensity", n}, std::pair{"hCurrentDensity", p},
             std::pair{"TotalCurrentDensity", n + p}}) {
        CAPTURE(name);
        const auto start = xml.find(std::string("Name=\"") + name + "\"");
        REQUIRE(start != std::string::npos);
        std::istringstream stream(xml.substr(xml.find('>', start) + 1));
        for (int k = 0; k < 4; ++k) {
            double x, y, z;
            REQUIRE(bool(stream >> x >> y >> z));
            CHECK(x == Catch::Approx(-3. * sigma).epsilon(1.e-10));
            CHECK(y == Catch::Approx(5. * sigma).epsilon(1.e-10));
            CHECK(z == 0.);
        }
    }
}
