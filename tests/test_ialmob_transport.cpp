#include "vela/equation/ElectrothermalAssembler.h"
#include "vela/simulation/ElectrothermalSimulation.h"
#include "vela/core/IalKernelProfiling.h"
#include "vela/core/ElectrothermalCostProfile.h"
#include "vela/solver/ElectrothermalIterationControl.h"
#include <sstream>
#include "vela/solver/ElectrothermalTangent.h"
#include <Eigen/SparseLU>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include "vela/equation/IalTransport.h"
#include "vela/equation/BVProcessProbe.h"
#include "vela/equation/CoupledDDAssembler.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/equation/AssemblerUtils.h"
#include "vela/equation/DDAssembler.h"
#include "vela/post/ContactCurrent.h"
#include "vela/solver/GummelSolver.h"
#include "vela/solver/NewtonSolver.h"
#include "vela/core/PhysicalConstants.h"
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <chrono>

using namespace vela;
TEST_CASE("Electrothermal cost diagnostics isolate stages and preserve solutions", "[electrothermal][cost_profile]") {
    using P=ElectrothermalCostProfile;
    ElectrothermalCostScope disabled("off");
    SparseMatrixd matrix(2,2);std::vector<Eigen::Triplet<Real>> entries{{0,0,3.},{0,1,-1.},{1,0,-1.},{1,1,2.}};
    matrix.setFromTriplets(entries.begin(),entries.end());
    VectorXd rhs(2);rhs<<2.,1.;
    for(const auto* mode:{"off","heat","screening","linear"}){
        ElectrothermalCostScope scope(mode);
        experimental::ElectrothermalDirectSolver solver;
        solver.compute(matrix,true);const VectorXd first=solver.solve(rhs);
        solver.compute(matrix,true);const VectorXd second=solver.solve(rhs);
        CHECK((matrix*second-rhs).norm()<1e-13);CHECK((first-second).norm()==0.);
        CHECK(solver.analyses()==1);CHECK(solver.factorizations()==2);
        CHECK(electrothermalCostProfile.calls[P::Symbolic]==(std::string(mode)=="linear"?1:0));
        CHECK(electrothermalCostProfile.calls[P::Numeric]==(std::string(mode)=="linear"?2:0));
        IalMobility model(IalMobility::siliconDefaults(true),true);
        const IalMobilityState state{1e22,1e20,1e21,1e15,1e6,1e-8,350.};
        const auto result=model.evaluate(state);
        CHECK(result.mobility_m2_per_Vs>0.);
        // Construction prepares the 300 K minimum; evaluation solves at 350 K.
        CHECK(electrothermalCostProfile.calls[P::ScreeningRoot]==(std::string(mode)=="screening"?2:0));
        CHECK(electrothermalCostProfile.calls[P::HeatTotal]==0);
    }
    CHECK(electrothermalCostProfile.mode==P::Off);
    CHECK(electrothermalCostProfile.calls[P::Symbolic]==0);
    CHECK_THROWS_AS(ElectrothermalCostScope("invalid"),std::invalid_argument);
    CHECK(electrothermalCostProfile.mode==P::Off);
}
TEST_CASE("Sweep preparation observes exact sources and never caches carrier state", "[electrothermal][preparation_context]") {
    using J=nlohmann::json;
    const auto path=std::filesystem::temp_directory_path()/
        ("vela_preparation_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".json");
    struct Cleanup {std::filesystem::path p;~Cleanup(){std::error_code e;std::filesystem::remove(p,e);}} cleanup{path};
    J mesh={{"regions",J::array({{{"id",0},{"name","silicon"},{"material","Silicon"},{"cell_ids",{0,1}}}})},
        {"nodes",J::array()},{"triangles",J::array({{{"id",0},{"region_id",0},{"node_ids",{0,1,2}}},
            {{"id",1},{"region_id",0},{"node_ids",{0,2,3}}}})},{"contacts",J::array()}};
    for(int i=0;i<4;++i){mesh["nodes"].push_back({{"id",i},{"x",i==1||i==2?1.:0.},{"y",i>=2?1.:0.}});
        mesh["contacts"].push_back({{"id",i},{"region_id",0},{"name",std::array{"source","drain","substrate","gate"}[i]},{"node_ids",{i}}});}
    const auto write=[&](){std::ofstream f(path);f<<mesh.dump();};write();
    J cfg={{"mesh_file",path.string()},{"coordinate_to_metres",1.},
        {"region_conductivity",J::array({{{"region_id",0},{"model","constant"},{"value_W_per_m_K",1.}}})},
        {"thermodes",J::array()},{"silicon_area_m2",{1./3,1./6,1./3,1./6}},
        {"fixed_charge_C_per_m",{0.,0.,0.,0.}},{"donors_m3",{0.,0.,0.,0.}},{"acceptors_m3",{0.,0.,0.,0.}},
        {"mobility_SI",{{"model","constant"}}},{"boundaries",J::array()},
        {"state_interleaved",J::array()},{"edge_geometry",J::array()},
        {"performance_profiling",true},{"diagnostic_newton_max_iterations",0}};
    for(int i=0;i<4;++i)for(int k=0;k<4;++k){const double v=k==3?300.:0.;cfg["state_interleaved"].push_back(v);
        cfg["boundaries"].push_back({{"node",i},{"kind",std::array{"psi","fn","fp","temperature"}[k]},{"value",v}});}
    for(auto e:std::array<std::array<int,2>,5>{{{0,1},{1,2},{0,2},{2,3},{0,3}}})
        cfg["edge_geometry"].push_back({{"nodes",e},{"poisson_F_per_m",1e-10},{"transport_weight",0.}});
    const auto originalCfg=cfg;
    ElectrothermalPreparationContext context;std::ostringstream log;
    const auto compare=[&](bool hit){
        auto actual=solveElectrothermalPoint(cfg,log,&context),expected=solveElectrothermalPoint(cfg,log);
        CHECK(actual["performance"]["static_preparation_reused"]==hit);
        actual.erase("performance");expected.erase("performance");CHECK(actual==expected);
    };
    cfg["reuse_jacobian_structure"]=false;compare(false);compare(true);
    cfg.erase("reuse_jacobian_structure");
    const auto first=solveElectrothermalPoint(cfg,log,&context);
    CHECK(first["performance"]["jacobian_structure_reuse_enabled"]==true);
    CHECK(first["performance"]["jacobian_structure_builds"]==1);
    CHECK(solveElectrothermalPoint(cfg,log,&context)["performance"]["jacobian_structure_builds"]==0);
    context.clear();
    CHECK(solveElectrothermalPoint(cfg,log,&context)["performance"]["jacobian_structure_builds"]==1);
    cfg["reuse_jacobian_structure"]=false;compare(true);
    cfg["reuse_jacobian_structure"]=true;
    CHECK(solveElectrothermalPoint(cfg,log,&context)["performance"]["jacobian_structure_builds"]==1);
    cfg["state_interleaved"][3]=350.;cfg["boundaries"][0]["value"]=.1;compare(true);
    cfg["donors_m3"][0]=1e20;compare(false);compare(true);
    cfg["coordinate_to_metres"]=2.;compare(false);
    cfg["edge_geometry"][0]["poisson_F_per_m"]=2e-10;compare(false);
    // Same path, byte count and timestamp: a metadata-only cache would be stale.
    const auto stamp=std::filesystem::last_write_time(path);const auto size=std::filesystem::file_size(path);
    mesh["nodes"][1]["x"]=2.;write();std::filesystem::last_write_time(path,stamp);
    REQUIRE(std::filesystem::file_size(path)==size);compare(false);compare(true);
    {std::ofstream f(path);f<<"bad mesh";}
    CHECK_THROWS(solveElectrothermalPoint(cfg,log,&context));write();compare(true);
    // Fresh point states, changing bias/temperature, one exact symbolic pattern.
    cfg=originalCfg;cfg["diagnostic_newton_max_iterations"]=8;
    std::vector<std::string> backends{"sparselu_colamd","sparselu_amd"};
#if defined(VELA_HAS_UMFPACK)
    backends.push_back("umfpack");
#endif
    context.clear();
    for(const auto& backend:backends){
        cfg["electrothermal_linear_solver"]=backend;
        const auto checkPoint=[&](bool reused,unsigned analyses){
            auto actual=solveElectrothermalPoint(cfg,log,&context);
            auto expected=solveElectrothermalPoint(cfg,log);
            REQUIRE(actual["diagnostic_stop"]=="diagnostic_scaled_residual");
            REQUIRE(actual["performance"]["factorizations"].get<unsigned>()>0);
            CHECK(actual["performance"]["linear_object_reused"]==reused);
            CHECK(actual["performance"]["symbolic_analyses"]==analyses);
            actual.erase("performance");expected.erase("performance");CHECK(actual==expected);
        };
        cfg["boundaries"][0]["value"]=.04;checkPoint(false,1);
        cfg["boundaries"][0]["value"]=.06;
        cfg["boundaries"][3]["value"]=301.;checkPoint(true,0);
        cfg["reuse_linear_analysis"]=false;checkPoint(false,1);
        cfg.erase("reuse_linear_analysis");checkPoint(false,1);checkPoint(true,0);
        cfg["reuse_sparselu_symbolic"]=false;checkPoint(false,1);
        cfg.erase("reuse_sparselu_symbolic");checkPoint(false,1);
        cfg["edge_geometry"][0]["poisson_F_per_m"]=
            cfg["edge_geometry"][0]["poisson_F_per_m"].get<double>()*1.1;
        checkPoint(false,1);
        cfg["diagnostic_newton_max_iterations"]=0;
        CHECK(solveElectrothermalPoint(cfg,log,&context)["diagnostic_stop"]=="frozen_state");
        cfg["diagnostic_newton_max_iterations"]=8;checkPoint(false,1);
        auto bad=cfg;bad["boundaries"][0]["kind"]="invalid";
        CHECK_THROWS(solveElectrothermalPoint(bad,log,&context));checkPoint(false,1);
        context.clear();checkPoint(false,1);
    }

}
namespace {
struct Fixture {
    DeviceMesh mesh;MaterialDatabase materials;DopingModel doping{6};
    MobilityModelConfig mobility;
    std::filesystem::path path;
    Fixture(bool tcad=false,bool interfaceCorner=false) {
        const UnitScalingConfig inputScaling{tcad?UnitScalingMode::UnitScaling:UnitScalingMode::LegacySI};
        materials=MaterialDatabase(inputScaling);
        const Real L=tcad?.1:1e-7;
        const std::array<std::array<Real,2>,6> xy{{{0,0},{L,0},{L,L},{0,L},{0,2*L},{L,2*L}}};
        for (Index i=0;i<6;++i) {Node n;n.id=i;n.x=xy[i][0];n.y=xy[i][1];mesh.addNode(n);}
        const std::array<std::array<Index,3>,4> ns{{{0,1,2},{0,2,3},{3,2,5},{3,5,4}}};
        for (Index i=0;i<4;++i) {Cell c;c.id=i;c.region_id=i<2?0:1;c.node_ids.assign(ns[i].begin(),ns[i].end());mesh.addCell(c);}
        Region si;si.id=0;si.name="silicon";si.material="Si";si.cell_ids={0,1};mesh.addRegion(si);
        Region ox;ox.id=1;ox.name="oxide";ox.material="SiO2";ox.cell_ids={2,3};mesh.addRegion(ox);
        Contact left;left.id=0;left.name="left";left.node_ids={0,3};left.edge_node_ids={{{0,3}}};
        if (interfaceCorner) {left.node_ids={0};left.edge_node_ids.clear();}
        mesh.addContact(left);
        Contact right;right.id=1;right.name="right";right.node_ids={1,2};right.edge_node_ids={{{1,2}}};mesh.addContact(right);
        Contact bottom;bottom.id=2;bottom.name="non_electrode";bottom.node_ids={0,1};bottom.edge_node_ids={{{0,1}}};mesh.addContact(bottom);
        mesh.buildEdges();
        doping=DopingModel::fromMeshAndRegions(mesh,{{"silicon",tcad?2e17:2e23,tcad?8e16:8e22}});
        using json=nlohmann::json;
        json cells=json::array();
        std::map<std::pair<Index,Index>,Real> sums;
        for (Index i=0;i<2;++i) {
            const std::array<Real,3> coeff{.4+.1*i,.3,.8};
            cells.push_back({{"cell_id",i},{"node_ids",ns[i]},{"vertex_measure_m2",{1e-15,2e-15,2e-15}},{"edge_coefficients",coeff}});
            for (int k=0;k<3;++k) sums[std::minmax(ns[i][k],ns[i][(k+1)%3])]+=coeff[k];
        }
        for (const auto& e:mesh.edges()) mesh.setTransportCouple(e.id,sums[std::minmax(e.n0,e.n1)]*e.length);
        path=std::filesystem::temp_directory_path()/
            ("vela_ialmob_transport_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".json");
        std::ofstream(path)<<json({{"schema","vela.ialmob.transport_geometry.v1"},{"node_count",6},{"cell_count",4},{"cells",cells}});
        mobility=mobilityModelConfigFromJson({{"model","ialmob"},{"high_field_driving_force","quasi_fermi_gradient"},
            {"ialmob",{{"geometry_file",path.string()},{"effective_electrodes",{"left","right"}},
                {"crystal_x",{1,0,0}},{"crystal_y",{0,1,0}},
                {"electron_parameters_cm",{{"100",{{"l_crit",1e-6},{"l_crit_c",1e-6}}}}},
                {"hole_parameters_cm",{{"100",{{"l_crit",1e-6},{"l_crit_c",1e-6}}}}}}}},inputScaling);
    }
    ~Fixture() {std::error_code ec;std::filesystem::remove(path,ec);}
};
}

TEST_CASE("IALMob VTU export uses the live element mobility", "[ialmob][transport][vtu]")
{
    Fixture fixture;
    DDSolution state;
    state.psi = VectorXd::LinSpaced(6, .42, .48);
    state.phin = VectorXd::LinSpaced(6, .01, .03);
    state.phip = VectorXd::LinSpaced(6, .02, .04);
    state.n = VectorXd::Constant(6, 1e20);
    state.p = VectorXd::Constant(6, 2e20);
    const auto path = fixture.path.string() + ".vtu";
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() { std::error_code ec; std::filesystem::remove(path, ec); }
    } cleanup{path};
    DDSolutionVtkOptions options;
    options.format = "vtu";
    options.fields = {"eMobility", "hMobility"};
    options.binary = false;
    writeDDSolutionVTK(path, fixture.mesh, fixture.materials, fixture.doping,
        state, fixture.mobility, {}, {}, {}, 300., {}, {}, nullptr, false, &options);

    const auto prepared = ContactCurrent(fixture.mesh, fixture.materials, fixture.doping,
        fixture.mobility).prepareMobility(state);
    const auto& cells = prepared.ialmobState->cells;
    REQUIRE(cells.size() == 2);
    std::ifstream output(path);
    REQUIRE(output.good());
    const std::string text{std::istreambuf_iterator<char>(output), {}};
    const auto check = [&](const std::string& field, Real expectedAtNodeZero) {
        const auto fieldPosition = text.find("Name=\"" + field + '"');
        REQUIRE(fieldPosition != std::string::npos);
        const auto start = text.find('>', fieldPosition);
        REQUIRE(start != std::string::npos);
        std::istringstream data(text.substr(start + 1));
        std::array<Real, 6> mobility;
        for (auto& value : mobility)
            REQUIRE(static_cast<bool>(data >> value));
        CHECK(mobility[0] == Catch::Approx(expectedAtNodeZero).epsilon(1e-8));
        CHECK(mobility[4] == 0.);
        CHECK(mobility[5] == 0.);
    };
    check("eMobility", 5e3 * (cells[0].electron.value + cells[1].electron.value));
    check("hMobility", 5e3 * (cells[0].hole.value + cells[1].hole.value));
}

TEST_CASE("IALMob population coordinates preserve oxide masks and local physical derivatives", "[ialmob][legacy_population]") {
    for(bool tcad:{false,true}) {
        Fixture f(tcad);const Real vt=constants::Vt_300;
        auto rec=recombinationModelConfig({"srh","auger"});rec.activeMaterials={"Si"};
        const auto bgn=bandgapNarrowingConfig("old_slotboom");
        DDScalingSpec p;p.stateVariables="potential_density";
        CoupledDDAssembler qa(f.mesh,f.materials,f.doping,vt,f.mobility,rec,bgn);
        CoupledDDAssembler pa(f.mesh,f.materials,f.doping,vt,f.mobility,rec,bgn,{},{},{},p);
        CoupledDDState s;s.psi=VectorXd::LinSpaced(6,.02,.04);
        s.phin=VectorXd::Zero(6);s.phip=VectorXd::Zero(6);
        for(int i=0;i<4;++i){s.phin[i]=.001*i;s.phip[i]=-.002*i;}
        const auto x=qa.pack(s);const auto n=qa.electronDensity(x),holes=qa.holeDensity(x);
        const auto y=pa.packPopulation(s.psi,n,holes);
        const auto a=qa.residual(x,{}),b=pa.residual(y,{});
        for(int block=0;block<3;++block) {
            const double denom=std::max(1e-30,a.segment(6*block,6).cwiseAbs().maxCoeff());
            CHECK((a-b).segment(6*block,6).cwiseAbs().maxCoeff()/denom<2e-10);
        }
        REQUIRE(y[6+4]==0.);REQUIRE(y[12+5]==0.);
        auto bad=y;bad[10]=1.;CHECK_THROWS(pa.residual(bad,{}));
        VectorXd d=VectorXd::Zero(18);d.head(6)=VectorXd::LinSpaced(6,-.002,.003);
        d.segment(6,6)=.01*n;d.tail(6)=-.02*holes;
        const auto j=pa.assembleJacobian(y,{});const VectorXd action=j*d;
        for(double h:{1e-3,1e-4}) {
            const VectorXd fd=(pa.residual((y+h*d).eval(),{})-pa.residual((y-h*d).eval(),{}))/(2*h);
            for(int block=0;block<3;++block) {
                const double denom=std::max(1e-30,action.segment(6*block,6).cwiseAbs().maxCoeff());
                CHECK((fd-action).segment(6*block,6).cwiseAbs().maxCoeff()/denom<3e-4);
            }
        }
    }
}

TEST_CASE("IALMob transport feedback approximation retains the physical residual",
          "[ialmob][legacy_population][frozen_feedback]") {
    Fixture f(false);
    auto frozen=f.mobility;frozen.ialmobTransportFeedbackDerivatives=false;
    auto rc=recombinationModelConfig({"srh","auger"});rc.activeMaterials={"Si"};
    auto bgn=bandgapNarrowingConfig("old_slotboom");
    DDScalingSpec scaling;scaling.stateVariables="potential_density";
    CoupledDDAssembler full(f.mesh,f.materials,f.doping,constants::Vt_300,f.mobility,rc,bgn,{},{},{},scaling);
    CoupledDDAssembler approximate(f.mesh,f.materials,f.doping,constants::Vt_300,frozen,rc,bgn,{},{},{},scaling);
    CoupledDDState s;s.psi=VectorXd::LinSpaced(6,.02,.04);
    s.phin=VectorXd::Zero(6);s.phip=VectorXd::Zero(6);
    for(int i=0;i<4;++i){s.phin[i]=.001*i;s.phip[i]=-.002*i;}
    CoupledDDAssembler qf(f.mesh,f.materials,f.doping,constants::Vt_300,f.mobility,rc,bgn);
    const auto x=qf.pack(s);
    const auto y=full.packPopulation(s.psi,qf.electronDensity(x),qf.holeDensity(x));
    const VectorXd r=full.residual(y,{}),a=approximate.residual(y,{});
    REQUIRE((r.array()==a.array()).all());
    const SparseMatrixd j=full.assembleJacobian(y,{}),k=approximate.assembleJacobian(y,{});
    REQUIRE((j-k).norm()>0.);
    REQUIRE((j-k).topRows(6).norm()==0.);
    REQUIRE((full.residual(y,{}).array()==r.array()).all());
    REQUIRE((approximate.residual(y,{}).array()==r.array()).all());
}

TEST_CASE("IALMob population flux retains a packed edge drop below the physical voltage spacing",
          "[ialmob][legacy_population][sg_edge_precision]") {
    Fixture f;
    const Real vt = constants::Vt_300;
    DDScalingSpec scaling;
    scaling.enabled = true;
    scaling.V0 = vt;
    scaling.stateVariables = "potential_density";
    CoupledDDAssembler assembler(f.mesh, f.materials, f.doping, vt, f.mobility,
        recombinationModelConfig({"none"}), {}, {}, {}, {}, scaling);

    Real left = 26.;
    Real right = std::nextafter(left, 27.);
    for (int k = 0; k < 32 && left * vt != right * vt; ++k) {
        left = right;
        right = std::nextafter(left, 27.);
    }
    REQUIRE(left < right);
    REQUIRE(left * vt == right * vt);

    VectorXd x = VectorXd::Zero(18);
    x.head(6).setConstant(left);
    x[1] = x[2] = right;
    x.segment(6, 4).setConstant(1.e20);
    x.segment(12, 4).setConstant(1.e10);
    const auto fields = assembler.populationPhysicalFields(x);
    DDSolution solution;
    solution.stateVariables = scaling.stateVariables;
    solution.populationPsi = x.head(6);
    solution.populationPotentialScale_V = vt;
    solution.psi = fields.psi_V;
    solution.phin = fields.phin_V;
    solution.phip = fields.phip_V;
    solution.n = fields.n;
    solution.p = fields.p;
    REQUIRE(solution.hasConsistentPopulationPotential());

    ContactCurrent current(f.mesh, f.materials, f.doping, f.mobility, 300., scaling);
    const auto edges = current.computeDetailed(solution, "left");
    const auto reaction = current.computeFromResidual(assembler, x, "left");
    REQUIRE(edges.totals.electronCurrent < 0.);
    CHECK(edges.totals.electronCurrent == Catch::Approx(reaction.electronCurrent).epsilon(2.e-12));
    CHECK(edges.totals.holeCurrent == Catch::Approx(reaction.holeCurrent).epsilon(2.e-12));
    for (const auto& edge : edges.edges) {
        const Real drop = x[edge.node1] - x[edge.node0];
        if (drop == 0. || edge.mun <= 0.) continue;
        // Equal endpoint populations give B(-eta) - B(eta) = eta.
        const Real expected = edge.mun * vt / edge.edgeLength_m * solution.n[edge.node0] * drop;
        CHECK(edge.electronContinuityFlux == Catch::Approx(expected).epsilon(2.e-12));
    }
}

TEST_CASE("IALMob keeps isolated poly transport constant and scopes recombination",
          "[ialmob][material_scope][jacobian]")
{
    for (bool tcad:{false,true}) {
      for (Real intrinsicOffset:{0.,0.00793}) {
        Fixture f(tcad);
        const Real length=tcad?.1:1e-7;
        for (Index i=6;i<9;++i) {Node n;n.id=i;n.x=3*length+(i==7?length:0);n.y=i==8?length:0;f.mesh.addNode(n);}
        Cell c;c.id=4;c.region_id=2;c.node_ids={6,7,8};f.mesh.addCell(c);
        Region region;region.id=2;region.name="poly";region.material="PolySilicon";region.cell_ids={4};f.mesh.addRegion(region);
        f.mesh.buildEdges();
        auto geometry=nlohmann::json::parse(std::ifstream(f.path));
        geometry["node_count"]=9;geometry["cell_count"]=5;
        std::ofstream(f.path)<<geometry.dump();
        std::map<std::pair<Index,Index>,Real> weights;
        for(const auto& row:geometry["cells"]) {
            const auto nodes=row["node_ids"].get<std::array<Index,3>>();
            const auto values=row["edge_coefficients"].get<std::array<Real,3>>();
            for(int k=0;k<3;++k) weights[std::minmax(nodes[k],nodes[(k+1)%3])]+=values[k];
        }
        for(const auto& edge:f.mesh.edges()) f.mesh.setTransportCouple(edge.id,
            (edge.n0>=6?.5:weights[std::minmax(edge.n0,edge.n1)])*edge.length);
        auto options=std::make_shared<IalTransportOptions>(*f.mobility.ialmob);
        options->constantMaterialMobility["PolySilicon"]={1417.,470.5};f.mobility.ialmob=options;
        Material poly=f.materials.getMaterial("Si");poly.name="PolySilicon";
        poly.intrinsic_reference_potential_V=intrinsicOffset;
        poly.mun=1417e-4/f.mobility.internalMobilityToM2PerVS;
        poly.mup=470.5e-4/f.mobility.internalMobilityToM2PerVS;
        f.materials.addMaterial(poly);
        f.doping=DopingModel::fromMeshAndRegions(f.mesh,{{"silicon",tcad?2e17:2e23,0.},{"poly",tcad?1e18:1e24,0.}});
        const Real vt=constants::kb*300./constants::q;
        RecombinationModelConfig selected;selected.mechanisms={"srh","auger"};selected.activeMaterials={"Si"};
        RecombinationModelConfig off=selected;off.mechanisms.clear();
        CoupledDDAssembler on(f.mesh,f.materials,f.doping,vt,f.mobility,selected);
        CoupledDDAssembler zero(f.mesh,f.materials,f.doping,vt,f.mobility,off);
        CoupledDDState state;state.psi=VectorXd::Constant(9,.3);state.phin=VectorXd::Zero(9);state.phip=VectorXd::Constant(9,.02);
        state.phin[7]=.003;
        for(int i=6;i<9;++i) state.psi[i]+=intrinsicOffset;
        auto x=on.pack(state);CoupledDDBoundaryConditions bc;
        CHECK(on.electronDensity(x)[7]==Catch::Approx(poly.ni*std::exp((.3-.003)/vt)));
        CHECK(on.holeDensity(x)[7]==Catch::Approx(poly.ni*std::exp((.02-.3)/vt)));
        auto r=on.residual(x,bc),r0=zero.residual(x,bc);
        REQUIRE(r.segment(9+6,3).norm()>0.);
        CHECK(r.segment(9+6,3)==r0.segment(9+6,3));
        CHECK(r.segment(18+6,3)==r0.segment(18+6,3));
        CHECK((r-r0).segment(9,4).norm()>0.);
        const auto jac=on.assembleJacobian(x,bc);
        for (int col:{6,7,8,15,16,17,24,25,26}) {
            auto plus=x,minus=x;plus[col]+=1e-6;minus[col]-=1e-6;
            const VectorXd fd=(on.residual(plus,bc)-on.residual(minus,bc))/(2e-6);
            const VectorXd analytic=jac.col(col);
            CHECK((fd-analytic).norm()/std::max(analytic.norm(),1e-30)<2e-6);
        }
        prepareIalTransportGeometry(f.mobility,f.mesh);
        const auto n=on.electronDensity(x),p=on.holeDensity(x);
        DDAssembler ddOn(f.mesh,f.materials,f.doping,vt,f.mobility,selected);
        DDAssembler ddOff(f.mesh,f.materials,f.doping,vt,f.mobility,off);
        for (bool electron:{false,true}) {
            if (electron) {ddOn.assembleElectronContinuity(state.psi,n,p);ddOff.assembleElectronContinuity(state.psi,n,p);}
            else {ddOn.assembleHoleContinuity(state.psi,n,p);ddOff.assembleHoleContinuity(state.psi,n,p);}
            for(int i=6;i<9;++i) {
                CHECK(ddOn.rhs()[i]==ddOff.rhs()[i]);
                CHECK(ddOn.matrix().coeff(i,i)==ddOff.matrix().coeff(i,i));
            }
        }
        updateIalTransportState(f.mobility,f.mesh,f.doping,state.psi,n,p,state.phin,state.phip);
        for (const auto& edge:f.mesh.edges()) if(edge.n0>=6) {
            CHECK(ialEdgeMobility(f.mobility,edge.id,CarrierType::Electron)==Catch::Approx(poly.mun));
            CHECK(ialEdgeMobility(f.mobility,edge.id,CarrierType::Hole,true)==Catch::Approx(poly.mup));
        }
        // Restoring PolySilicon carriers and its energy reference must not
        // extend the Si-only element avalanche support into the isolated gate.
        auto impact=impactIonizationModelConfig("van_overstraeten",
            UnitScalingConfig{tcad?UnitScalingMode::UnitScaling:UnitScalingMode::LegacySI});
        impact.drivingForce="quasi_fermi_gradient";impact.generation="current_density";
        impact.currentApproximation="element_edge_sg_gss_laux";
        impact.sourceMappingMode="element_vertex_box_measure";
        impact.quasiFermiGradientDiscretization="cell_gradient";
        impact.sourceJacobianMode="local_ad";
        impact.bScale=.0001;impact.aScale=.01;
        DDScalingSpec avScaling;
        if(tcad) {
            avScaling.enabled=true;avScaling.V0=vt;avScaling.C0=1e17;
            avScaling.D0=1000.*vt;avScaling.mu0=1000.;avScaling.L0=.1;
            avScaling.permittivityReference_F_per_m=constants::eps0*11.7;
            avScaling.unitSystem=PhysicalUnitSystem::tcadInternal();
            avScaling.chargeAreaFactor=avScaling.unitSystem.chargeAreaFactor();
            avScaling.chargeLineFactor=avScaling.unitSystem.chargeLineFactor();
            avScaling.fieldFromCoordinateDeltaFactor=avScaling.unitSystem.fieldFromCoordinateDeltaFactor();
            avScaling.currentDensityLineIntegralFactor=avScaling.unitSystem.currentDensityAM2PerInternal()*avScaling.unitSystem.lengthMPerInternal();
        }
        CoupledDDAssembler avalanche(f.mesh,f.materials,f.doping,vt,f.mobility,off,{},impact,{}, {},avScaling);
        auto driven=state;
        for(int i=0;i<4;++i) {
            driven.psi[i]=.48+.012*i;
            driven.phin[i]=.003*i;
            driven.phip[i]=.96-.002*i;
        }
        if(tcad) {driven.psi/=vt;driven.phin/=vt;driven.phip/=vt;}
        const auto drivenX=avalanche.pack(driven);
        const auto avSource=avalanche.impactIonizationSourceResidual(drivenX,bc);
        const auto avJac=avalanche.impactIonizationSourceJacobian(drivenX,bc);
        CAPTURE(tcad,intrinsicOffset);
        REQUIRE(avSource.segment(9,4).norm()>0.);
        for(int node=6;node<9;++node) {
            for(int block=0;block<3;++block) {
                const int row=block*9+node;
                CHECK(avSource[row]==0.);
                CHECK(VectorXd(avJac.row(row)).norm()==0.);
                CHECK(VectorXd(avJac.col(row)).norm()==0.);
                auto plus=drivenX,minus=drivenX;
                plus[row]+=1e-6;minus[row]-=1e-6;
                const VectorXd fd=(avalanche.impactIonizationSourceResidual(plus,bc)
                    -avalanche.impactIonizationSourceResidual(minus,bc))/(2e-6);
                CHECK(fd.norm()==0.);
            }
        }
        const auto mats=detail::buildCellMaterials(f.mesh,f.materials,300.);
        CHECK_THROWS(detail::recombinationNodeMask(f.mesh,mats,{"Missing"}));
        CHECK_THROWS(detail::recombinationNodeMask(f.mesh,mats,{"Si","Si"}));
        CHECK_THROWS(detail::recombinationNodeMask(f.mesh,mats,{""}));
      }
    }
}

TEST_CASE("Material source scope parses in Newton and Gummel", "[material_scope][config]") {
    const nlohmann::json input={{"recombination_materials",{"Si"}}};
    CHECK(newtonConfigFromJson(input).recombinationMaterials==std::vector<std::string>{"Si"});
    CHECK(gummelConfigFromJson(input).recombinationMaterials==std::vector<std::string>{"Si"});
    CHECK(newtonConfigFromJson(nlohmann::json::object()).recombinationMaterials.empty());
    CHECK_THROWS(newtonConfigFromJson({{"recombination_materials",12}}));
    const nlohmann::json local={{"recombination_volume_policy","material_local_mixed_voronoi"}};
    CHECK(newtonConfigFromJson(local).recombinationVolumePolicy=="material_local_mixed_voronoi");
    CHECK(gummelConfigFromJson(local).recombinationVolumePolicy=="material_local_mixed_voronoi");
    CHECK_THROWS(newtonConfigFromJson({{"recombination_volume_policy","typo"}}));
    CHECK_THROWS(gummelConfigFromJson({{"recombination_volume_policy","typo"}}));
}

TEST_CASE("Material-local SRH volume excludes dielectric area and differentiates the same source",
          "[material_scope][source_volume][jacobian]") {
    for(bool tcad:{false,true}) {
        Fixture f(tcad);
        RecombinationModelConfig legacy;legacy.activeMaterials={"Si"};
        legacy.taun=legacy.taup=1e-15; // Resolve source differences above transport roundoff.
        auto local=legacy;local.volumePolicy="material_local_mixed_voronoi";
        auto off=legacy;off.mechanisms.clear();
        const Real vt=constants::kb*300./constants::q;
        CoupledDDAssembler a(f.mesh,f.materials,f.doping,vt,f.mobility,legacy);
        CoupledDDAssembler b(f.mesh,f.materials,f.doping,vt,f.mobility,local);
        CoupledDDAssembler z(f.mesh,f.materials,f.doping,vt,f.mobility,off);
        CoupledDDState state;state.psi=VectorXd::Constant(6,.05);
        state.phin=VectorXd::Zero(6);state.phip=VectorXd::Constant(6,.02);
        const auto x=a.pack(state);CoupledDDBoundaryConditions bc;
        const auto ra=a.residual(x,bc),rb=b.residual(x,bc),rz=z.residual(x,bc);
        const auto materials=detail::buildCellMaterials(f.mesh,f.materials,300.);
        const auto all=detail::recombinationNodeVolumes(f.mesh,materials,"legacy_node");
        const auto si=detail::recombinationNodeVolumes(f.mesh,materials,local.volumePolicy);
        CHECK(rb.head(6)==ra.head(6)); // Charge measure is independent.
        const Real length=tcad?.1:1e-7;
        CHECK(std::accumulate(si.begin(),si.end(),0.)==Catch::Approx(length*length));
        REQUIRE(si[2]<all[2]);REQUIRE(si[3]<all[3]);
        for(int i=0;i<4;++i)for(int offset:{6,12})
            CHECK((rb-rz)[offset+i]==Catch::Approx((ra-rz)[offset+i]*si[i]/all[i]).epsilon(1e-9));
        const auto jac=b.assembleJacobian(x,bc);
        for(int col:{2,3,8,9,14,15}) {
            auto plus=x,minus=x;plus[col]+=1e-6;minus[col]-=1e-6;
            const VectorXd fd=(b.residual(plus,bc)-b.residual(minus,bc))/(2e-6);
            const VectorXd analytic=jac.col(col);
            CHECK((fd-analytic).norm()/std::max(analytic.norm(),1e-30)<2e-6);
        }
        const auto n=a.electronDensity(x),p=a.holeDensity(x);
        DDAssembler da(f.mesh,f.materials,f.doping,vt,f.mobility,legacy);
        DDAssembler db(f.mesh,f.materials,f.doping,vt,f.mobility,local);
        DDAssembler dz(f.mesh,f.materials,f.doping,vt,f.mobility,off);
        for(bool electron:{false,true}) {
            for(auto* dd:{&da,&db,&dz}) {
                if(electron)dd->assembleElectronContinuity(state.psi,n,p);
                else dd->assembleHoleContinuity(state.psi,n,p);
            }
            for(int i=0;i<4;++i) {
                CHECK((db.rhs()-dz.rhs())[i]==Catch::Approx((da.rhs()-dz.rhs())[i]*si[i]/all[i]).epsilon(1e-9));
                CHECK(db.matrix().coeff(i,i)-dz.matrix().coeff(i,i)==Catch::Approx(
                    (da.matrix().coeff(i,i)-dz.matrix().coeff(i,i))*si[i]/all[i]).epsilon(1e-9));
            }
        }
    }
}

TEST_CASE("Material reference keeps Ohmic neutrality and physical quasi-Fermi bias",
          "[material_reference][newton][gummel]") {
    DeviceMesh mesh;
    for(Index i=0;i<3;++i){Node n;n.id=i;n.x=i==1?1e-7:0.;n.y=i==2?1e-7:0.;mesh.addNode(n);}
    Cell cell;cell.id=0;cell.region_id=0;cell.node_ids={0,1,2};mesh.addCell(cell);
    Region region;region.id=0;region.name="body";region.material="Si";region.cell_ids={0};mesh.addRegion(region);
    Contact contact;contact.id=0;contact.name="terminal";contact.node_ids={0,1,2};mesh.addContact(contact);mesh.buildEdges();
    MaterialDatabase db;Material si=db.getMaterial("Si");si.intrinsic_reference_potential_V=.00793;db.addMaterial(si);
    const auto doping=DopingModel::fromMeshAndRegions(mesh,{{"body",1e23,0.}});
    const Real vt=constants::kb*300/constants::q;
    const auto equilibrium=equilibriumCarrierState(1e23,si.ni,*si.Nc_m3,*si.Nv_m3,vt,CarrierStatisticsConfig{});
    const std::unordered_map<std::string,Real> biases{{"terminal",.2}};
    NewtonConfig config;config.recombination.clear();
    const auto result=NewtonSolver(mesh,db,doping,biases,config).solve();
    REQUIRE(result.converged);
    GummelConfig gcfg;gcfg.recombination.clear();
    const auto gummel=runGummel(mesh,db,doping,biases,gcfg);
    REQUIRE(gummel.converged);
    for(const auto* sol:{&result.solution,&gummel})for(int i=0;i<3;++i){
        CHECK(sol->psi[i]==Catch::Approx(.2+equilibrium.potential+.00793));
        CHECK(sol->n[i]==Catch::Approx(equilibrium.n));
        CHECK(sol->p[i]==Catch::Approx(equilibrium.p));
        CHECK(sol->phin[i]==Catch::Approx(.2));CHECK(sol->phip[i]==Catch::Approx(.2));
    }
    CHECK_THROWS(detail::buildNodeIntrinsicReference(mesh,db,350.));
}

TEST_CASE("IALMob Fermi Auger enhancement has a consistent coupled source Jacobian",
          "[ialmob][auger][density_dependence][jacobian]")
{
    Fixture f;
    const Real vt=constants::kb*300./constants::q;
    RecombinationModelConfig active, off;
    active.mechanisms={"auger"};off.mechanisms.clear();
    active.augerDensityDependence={true,3.46667,8.25688,1e24,1e24};
    // Resolve the source derivatives above transport subtraction roundoff.
    active.augerCn*=1e6;active.augerCp*=1e6;
    const CarrierStatisticsConfig stats{"fermi_dirac"};
    CoupledDDAssembler on(f.mesh,f.materials,f.doping,vt,f.mobility,active,{}, {}, {}, {}, {}, {},stats);
    CoupledDDAssembler zero(f.mesh,f.materials,f.doping,vt,f.mobility,off,{}, {}, {}, {}, {}, {},stats);
    CoupledDDState s;s.psi=VectorXd::Zero(6);s.phin=VectorXd::Zero(6);s.phip=VectorXd::Zero(6);
    for(int i=0;i<6;++i){s.psi[i]=.48+.003*i;s.phin[i]=.002*i;s.phip[i]=.96-.002*i;}
    const auto x=on.pack(s);CoupledDDBoundaryConditions bc;
    const auto jac=(on.assembleJacobian(x,bc)-zero.assembleJacobian(x,bc)).eval();
    for(int k=0;k<x.size();++k){
        auto plus=x,minus=x;constexpr Real h=2e-6;plus[k]+=h;minus[k]-=h;
        const VectorXd sourcePlus=on.residual(plus,bc)-zero.residual(plus,bc);
        const VectorXd sourceMinus=on.residual(minus,bc)-zero.residual(minus,bc);
        const VectorXd fd=(sourcePlus-sourceMinus)/(2*h);
        const VectorXd col=VectorXd(jac.col(k));
        INFO("column="<<k);
        CHECK((col-fd).norm()/std::max({col.norm(),fd.norm(),1e-20})<2e-5);
    }
}

TEST_CASE("IALMob full residual Jacobian and terminal currents share live mobility", "[ialmob][jacobian][transport]")
{
    const Real vt=constants::kb*300./constants::q;
    for (bool tcad:{false,true}) {
    Fixture f(tcad);DDScalingSpec scaling;
    if (tcad) {
        scaling.enabled=true;scaling.V0=vt;scaling.C0=1e17;scaling.D0=1000.*vt;
        scaling.mu0=1000.;scaling.L0=.1;
        scaling.permittivityReference_F_per_m=constants::eps0*11.7;
        scaling.unitSystem=PhysicalUnitSystem::tcadInternal();
        scaling.chargeAreaFactor=scaling.unitSystem.chargeAreaFactor();
        scaling.chargeLineFactor=scaling.unitSystem.chargeLineFactor();
        scaling.fieldFromCoordinateDeltaFactor=scaling.unitSystem.fieldFromCoordinateDeltaFactor();
        scaling.currentDensityLineIntegralFactor=scaling.unitSystem.currentDensityAM2PerInternal()*scaling.unitSystem.lengthMPerInternal();
    }
    const Real potentialScale=tcad?vt:1.;
    for (bool fermi:{false,true}) {
        CarrierStatisticsConfig stats;stats.model=fermi?"fermi_dirac":"boltzmann";
        RecombinationModelConfig recombination;recombination.mechanisms.clear();
        CoupledDDAssembler assembler(f.mesh,f.materials,f.doping,vt,f.mobility,recombination, {}, {}, {}, {}, scaling, {},stats);
        CoupledDDState s;s.psi=VectorXd::Zero(6);s.phin=VectorXd::Zero(6);s.phip=VectorXd::Zero(6);
        // Both carrier populations must be resolved by double-precision
        // residual differences, including the cross-carrier mobility columns.
        for (int i=0;i<6;++i) {s.psi[i]=.48+.012*i;s.phin[i]=.003*i;s.phip[i]=.96-.002*i;}
        s.psi/=potentialScale;s.phin/=potentialScale;s.phip/=potentialScale;
        const auto x=assembler.pack(s);CoupledDDBoundaryConditions bc;
        const auto jac=assembler.assembleJacobian(x,bc);
        for (int k=0;k<x.size();++k) {
            auto plus=x,minus=x;const Real step=2e-7/potentialScale;plus[k]+=step;minus[k]-=step;
            const VectorXd fd=(assembler.residual(plus,bc)-assembler.residual(minus,bc))/(2.*step);
            const VectorXd column=VectorXd(jac.col(k));
            for (int block=0;block<3;++block) {
                INFO("TCAD="<<tcad<<" Fermi="<<fermi<<" column="<<k<<" rowblock="<<block);
                const auto a=column.segment(block*6,6).eval(),b=fd.segment(block*6,6).eval();
                CHECK((a-b).norm()/std::max({a.norm(),b.norm(),1e-30})<3e-5);
            }
        }
        // A cross-carrier column must be present even without recombination
        // at a node outside the SG edge: it enters the live IALMob mobility.
        DDSolution solution;solution.psi=s.psi*potentialScale;solution.phin=s.phin*potentialScale;solution.phip=s.phip*potentialScale;
        solution.n=assembler.electronDensity(x);solution.p=assembler.holeDensity(x);
        ContactCurrent current(f.mesh,f.materials,f.doping,f.mobility,300.,scaling, {},stats);
        auto preparedMobility=current.prepareMobility(solution);
        ContactCurrent preparedCurrent(f.mesh,f.materials,f.doping,preparedMobility,300.,scaling, {},stats);
        for (const std::string name:{"left","right"}) {
            const auto edge=current.compute(solution,name);
            const auto cached=preparedCurrent.compute(solution,name);
            CHECK(cached.electronCurrent==edge.electronCurrent);
            CHECK(cached.holeCurrent==edge.holeCurrent);
            auto changed=solution;
            changed.phin[2]+=.01;
            changed.n*=2.;
            changed.electronQfReference_V=16.;
            changed.phinIncrement=changed.phin.array()-16.;
            const auto changedCold=current.compute(changed,name);
            const auto changedPrepared=preparedCurrent.compute(changed,name);
            CHECK(changedPrepared.electronCurrent==changedCold.electronCurrent);
            CHECK(changedPrepared.holeCurrent==changedCold.holeCurrent);
            ContactCurrent referencedCurrent(f.mesh,f.materials,f.doping,
                current.prepareMobility(changed),300.,scaling, {},stats);
            CHECK(referencedCurrent.compute(changed,name).electronCurrent==changedCold.electronCurrent);
            CHECK(referencedCurrent.compute(changed,name).holeCurrent==changedCold.holeCurrent);
            const auto residual=current.computeFromResidual(assembler,x,name);
            CHECK(edge.electronCurrent==Catch::Approx(residual.electronCurrent).epsilon(1e-10).margin(1e-22));
            CHECK(edge.holeCurrent==Catch::Approx(residual.holeCurrent).epsilon(1e-10).margin(1e-22));
        }
        // Boundary rows and the enlarged fixed pattern must remain consistent.
        bc.psi[0]=s.psi[0];bc.phin[0]=s.phin[0];bc.phip[0]=s.phip[0];
        const auto constrained=assembler.assembleJacobian(x,bc);
        for (int row:{0,6,12}) {
            CHECK(constrained.coeff(row,row)==1.);
            for (int col=0;col<18;++col) if (col!=row) CHECK(constrained.coeff(row,col)==0.);
        }
    }
}

}

TEST_CASE("IALMob avalanche differentiates live element mobility in every potential column",
          "[ialmob][impact][element_edge_gss_laux][jacobian]")
{
    const Real vt=constants::kb*300./constants::q;
    for (bool tcad:{false,true}) for (Real referenceDensity:{0.,1e18})
    for (bool boundaryProjection:{false,true}) {
        Fixture f(tcad);
        auto options=std::make_shared<IalTransportOptions>(*f.mobility.ialmob);
        options->element.referenceDensity_m3=referenceDensity;f.mobility.ialmob=options;
        DDScalingSpec scaling;
        if (tcad) {
            scaling.enabled=true;scaling.V0=vt;scaling.C0=1e17;scaling.D0=1000.*vt;
            scaling.mu0=1000.;scaling.L0=.1;scaling.permittivityReference_F_per_m=constants::eps0*11.7;
            scaling.unitSystem=PhysicalUnitSystem::tcadInternal();
            scaling.chargeAreaFactor=scaling.unitSystem.chargeAreaFactor();
            scaling.chargeLineFactor=scaling.unitSystem.chargeLineFactor();
            scaling.fieldFromCoordinateDeltaFactor=scaling.unitSystem.fieldFromCoordinateDeltaFactor();
            scaling.currentDensityLineIntegralFactor=scaling.unitSystem.currentDensityAM2PerInternal()*scaling.unitSystem.lengthMPerInternal();
        }
        auto impact=impactIonizationModelConfig("van_overstraeten",
            UnitScalingConfig{tcad?UnitScalingMode::UnitScaling:UnitScalingMode::LegacySI});
        impact.drivingForce="quasi_fermi_gradient";impact.generation="current_density";
        impact.currentApproximation="element_edge_sg_gss_laux";
        impact.sourceMappingMode="element_vertex_box_measure";
        impact.quasiFermiGradientDiscretization="cell_gradient";impact.sourceJacobianMode="local_ad";
        // Manufactured field scale makes avalanche resolvable on the small
        // fixture. This changes no production coefficient or acceptance gate.
        impact.bScale=.001;impact.aScale=.01;
        impact.ialmobBoundaryFieldProjection=boundaryProjection;
        RecombinationModelConfig off;off.mechanisms.clear();
        CoupledDDAssembler assembler(f.mesh,f.materials,f.doping,vt,f.mobility,off,{},impact,{}, {},scaling);
        const Real scale=tcad?vt:1.;
        CoupledDDState state;state.psi=VectorXd(6);state.phin=VectorXd(6);state.phip=VectorXd(6);
        for(int i=0;i<6;++i){state.psi[i]=(.48+.012*i)/scale;state.phin[i]=.003*i/scale;state.phip[i]=(.96-.002*i)/scale;}
        const auto x=assembler.pack(state);CoupledDDBoundaryConditions bc;
        // Branch diagnostics can be the first consumer, before any live cache.
        CHECK_FALSE(assembler.impactIonizationActiveBranchFingerprint(x).empty());
        // Call the source API before a full residual: geometry must be prepared.
        const auto source=assembler.impactIonizationSourceJacobian(x,bc);
        REQUIRE(source.norm()>0.);
        const auto sourceFd=assembler.impactIonizationSourceFiniteDifferenceJacobian(x,bc,2e-7);
        CHECK((source-sourceFd).norm()/source.norm()<3e-6);
        const auto full=assembler.assembleJacobian(x,bc);
        for(int k=0;k<x.size();++k) {
            auto plus=x,minus=x;const Real h=2e-7/scale;plus[k]+=h;minus[k]-=h;
            const VectorXd fd=(assembler.residual(plus,bc)-assembler.residual(minus,bc))/(2*h);
            const VectorXd sf=(assembler.impactIonizationSourceResidual(plus,bc)-assembler.impactIonizationSourceResidual(minus,bc))/(2*h);
            CAPTURE(tcad,referenceDensity,boundaryProjection,k);
            const VectorXd sc=source.col(k);
            CHECK((sc-sf).norm()/std::max({sc.norm(),sf.norm(),1e-30})<3e-5);
            for(int block=0;block<3;++block) {
                const VectorXd a=VectorXd(full.col(k)).segment(block*6,6),b=fd.segment(block*6,6);
                CHECK((a-b).norm()/std::max({a.norm(),b.norm(),1e-30})<3e-5);
            }
        }
        bc.phin[0]=state.phin[0];bc.phip[0]=state.phip[0];
        const auto constrained=assembler.impactIonizationSourceJacobian(x,bc);
        for(int k=0;k<18;++k){CHECK(constrained.coeff(6,k)==0.);CHECK(constrained.coeff(12,k)==0.);}
        // Oxide nodes have no generation even when interface nodes have carriers.
        const auto residual=assembler.impactIonizationSourceResidual(x,bc);
        for(int i:{4,5,10,11,16,17}) CHECK(residual[i]==0.);
        CHECK_THROWS_AS(assembler.impactIonizationSourceBranchResolvedFiniteDifferenceJacobian(x,bc,1e-7),std::invalid_argument);
        CarrierStatisticsConfig fermi;fermi.model="fermi_dirac";
        CoupledDDAssembler unsupported(f.mesh,f.materials,f.doping,vt,f.mobility,off,{},impact,{}, {},scaling,{},fermi);
        CHECK_THROWS_AS(unsupported.residual(x,bc),std::invalid_argument);
        impact.sourceJacobianMode="frozen";
        CoupledDDAssembler frozen(f.mesh,f.materials,f.doping,vt,f.mobility,off,{},impact,{}, {},scaling);
        CHECK_THROWS_AS(frozen.residual(x,bc),std::invalid_argument);
    }
}

TEST_CASE("IALMob avalanche boundary projection removes normal field without changing current",
          "[ialmob][impact][element_edge_gss_laux]")
{
    Fixture f;
    prepareIalTransportGeometry(f.mobility,f.mesh);
    const auto cellEdges=detail::buildCellEdgeMap(detail::buildEdgeCellMap(f.mesh),f.mesh);
    const auto materials=detail::buildCellMaterials(f.mesh,f.materials,300.);
    const auto mobility=makeMobilityModel(f.mobility);
    auto impact=impactIonizationModelConfig("van_overstraeten");
    impact.drivingForce="quasi_fermi_gradient";impact.generation="current_density";
    impact.currentApproximation="element_edge_sg_gss_laux";
    impact.sourceMappingMode="element_vertex_box_measure";
    impact.quasiFermiGradientDiscretization="cell_gradient";
    impact.bScale=.001;
    const auto model=makeImpactIonizationModel(impact);
    const Real vt=constants::kb*300./constants::q;
    VectorXd psi=VectorXd::Constant(6,.48),fn(6),fp=VectorXd::Constant(6,.96),n(6),p(6);
    std::vector<Real> ni(6,1e16);
    for(int i=0;i<6;++i) fn[i]=f.mesh.getNode(i).y*3e5;
    const auto record=[&]() {
        for(int i=0;i<6;++i) {
            n[i]=ni[i]*std::exp((psi[i]-fn[i])/vt);
            p[i]=ni[i]*std::exp((fp[i]-psi[i])/vt);
        }
        return detail::elementEdgeGssLauxAvalancheSourceRecordForCell(
            impact,*model,f.mobility,*mobility,cellEdges.at(1),f.mesh,f.doping,
            materials,1,psi,fn,fp,n,p,ni,vt);
    };
    const auto original=record();
    REQUIRE(original.electronAlpha>0.);
    impact.ialmobBoundaryFieldProjection=true;
    const auto projected=record();
    CHECK(projected.electronImpactField==0.);
    CHECK(projected.electronAlpha==0.);
    CHECK((projected.electronCurrentVector-original.electronCurrentVector).norm()==0.);
    for(int i=0;i<6;++i) fn[i]+=f.mesh.getNode(i).x*2e5;
    CHECK(record().electronImpactField==Catch::Approx(2e5));
    impact.contactElectricFieldFallback=true;
    const auto contact=record();
    CHECK(contact.electronImpactField==0.);
    impact.gradQfContactField=GradQfContactField::QuasiFermiGradient;
    const auto explicitQf=record();
    CHECK(explicitQf.electronImpactField==Catch::Approx(2e5));
    CHECK((explicitQf.electronCurrentVector-contact.electronCurrentVector).norm()==0.);
}

TEST_CASE("Avalanche boundary projection is opt in and parsed by both solvers", "[ialmob][impact][config]")
{
    CHECK_FALSE(newtonConfigFromJson(nlohmann::json::object()).impactIonization.ialmobBoundaryFieldProjection);
    CHECK_FALSE(gummelConfigFromJson(nlohmann::json::object()).impactIonization.ialmobBoundaryFieldProjection);
    const nlohmann::json cfg={{"impact_ionization",{{"model","van_overstraeten"},
        {"current_approximation","element_edge_sg_gss_laux"},
        {"generation","current_density"},{"driving_force","quasi_fermi_gradient"},
        {"source_mapping_mode","element_vertex_box_measure"},
        {"quasi_fermi_gradient_discretization","cell_gradient"},
        {"ialmob_boundary_field_projection",true}}}};
    CHECK(newtonConfigFromJson(cfg).impactIonization.ialmobBoundaryFieldProjection);
    CHECK(gummelConfigFromJson(cfg).impactIonization.ialmobBoundaryFieldProjection);
    auto impact=impactIonizationModelConfig("van_overstraeten");
    impact.ialmobBoundaryFieldProjection=true;
    CHECK_THROWS_AS(detail::validateImpactIonizationDrivingForce(impact,"test"),std::invalid_argument);
}

TEST_CASE("GradQF contact field has the same JSON policy for Newton and Gummel", "[ialmob][contact_field]") {
    const nlohmann::json input={
        {"mobility",{{"high_field_driving_force","quasi_fermi_gradient"},
                     {"contact_electric_field_fallback",false}}},
        {"impact_ionization",{{"driving_force","quasi_fermi_gradient"},
                              {"contact_electric_field_fallback",false}}}};
    const auto check=[](const auto& config,bool expected) {
        CHECK(config.mobility.useElectricFieldAtGradQfContacts()==expected);
        CHECK(config.impactIonization.useElectricFieldAtGradQfContacts()==expected);
    };
    check(newtonConfigFromJson(input),true);
    check(gummelConfigFromJson(input),true);
    auto explicitQf=input;
    explicitQf["grad_qf_contact_field"]="quasi_fermi_gradient";
    explicitQf["mobility"]["contact_electric_field_fallback"]=true;
    explicitQf["impact_ionization"]["contact_electric_field_fallback"]=true;
    check(newtonConfigFromJson(explicitQf),false);
    check(gummelConfigFromJson(explicitQf),false);
    const auto defaultPolicy=newtonConfigFromJson(input);
    auto otherPolicy=defaultPolicy;
    otherPolicy.mobility.gradQfContactField=GradQfContactField::QuasiFermiGradient;
    otherPolicy.impactIonization.gradQfContactField=GradQfContactField::QuasiFermiGradient;
    CHECK(bvProcessConfigurationFingerprint(defaultPolicy.mobility,defaultPolicy.impactIonization)!=
          bvProcessConfigurationFingerprint(otherPolicy.mobility,otherPolicy.impactIonization));
    explicitQf["grad_qf_contact_field"]="unknown";
    CHECK_THROWS_AS(newtonConfigFromJson(explicitQf),std::invalid_argument);
    CHECK_THROWS_AS(gummelConfigFromJson(explicitQf),std::invalid_argument);
}

TEST_CASE("IALMob transport rejects geometry coupling mismatch", "[ialmob][transport]")
{
    Fixture f;f.mesh.setTransportCouple(0,123.);
    VectorXd psi=VectorXd::Zero(6),n=VectorXd::Constant(6,1e20),p=n;
    CHECK_THROWS_AS(updateIalTransportState(f.mobility,f.mesh,f.doping,psi,n,p,psi,psi),std::invalid_argument);
}

TEST_CASE("IALMob interface termination uses material interface before exterior face", "[ialmob][transport]")
{
    Fixture f(false,true);
    VectorXd psi=VectorXd::Zero(6),n=VectorXd::Constant(6,1e20),p=n;
    updateIalTransportState(f.mobility,f.mesh,f.doping,psi,n,p,psi,psi);
    const auto& g=f.mobility.ialmobGeometry->cells.at(1).geometry;
    CHECK(g.partialBoundaryLayer);
    CHECK(std::abs(g.boundaryTangent[0])==Catch::Approx(1.));
    CHECK(g.boundaryTangent[1]==0.);
}

TEST_CASE("IALMob prepared geometry preserves live state changes across consumers", "[ialmob][transport]")
{
    Fixture f;
    const auto cold = f.mobility;
    prepareIalTransportGeometry(f.mobility,f.mesh);
    REQUIRE(f.mobility.ialmobGeometry);
    CHECK_FALSE(f.mobility.ialmobState);
    auto first=f.mobility,second=f.mobility;
    VectorXd psi=VectorXd::LinSpaced(6,0.,.12);
    VectorXd qn=VectorXd::LinSpaced(6,0.,.03),qp=-qn;
    VectorXd n=VectorXd::Constant(6,2e23),p=VectorXd::Constant(6,8e22);
    updateIalTransportState(first,f.mesh,f.doping,psi,n,p,qn,qp);
    const auto before=first.ialmobState;
    n*=3.;qn*=2.;
    updateIalTransportState(second,f.mesh,f.doping,psi,n,p,qn,qp);
    auto independent=cold;
    updateIalTransportState(independent,f.mesh,f.doping,psi,n,p,qn,qp);
    CHECK(first.ialmobGeometry==second.ialmobGeometry);
    CHECK(first.ialmobState==before);
    CHECK(first.ialmobState!=second.ialmobState);
    bool changed=false;
    for (Index edge=0;edge<f.mesh.numEdges();++edge) {
        for (auto carrier:{CarrierType::Electron,CarrierType::Hole}) {
            const Real fresh=ialEdgeMobility(independent,edge,carrier);
            CHECK(ialEdgeMobility(second,edge,carrier)==fresh);
            changed |= ialEdgeMobility(first,edge,carrier)!=fresh;
        }
    }
    CHECK(changed);
}

TEST_CASE("IALMob temperature state participates in cache and edge mobility", "[ialmob][thermal][transport]") {
    Fixture f;VectorXd psi=VectorXd::LinSpaced(6,.1,.12),fn=VectorXd::LinSpaced(6,0.,.005),fp=VectorXd::Constant(6,.05);
    VectorXd n=VectorXd::Constant(6,1e23),p=VectorXd::Constant(6,1e22),dn=n/.04,dp=p/.04;
    VectorXd t=VectorXd::Constant(6,400.),nt=n*.003,pt=p*.002;
    auto cfg=f.mobility;
    updateIalTransportState(cfg,f.mesh,f.doping,psi,n,p,fn,fp,dn,dp,t,nt,pt);
    auto old=cfg.ialmobState;
    updateIalTransportState(cfg,f.mesh,f.doping,psi,n,p,fn,fp,dn,dp,t,nt,pt);
    CHECK(cfg.ialmobState==old);
    t[0]+=.01; n[0]+=.01*nt[0];p[0]+=.01*pt[0];
    updateIalTransportState(cfg,f.mesh,f.doping,psi,n,p,fn,fp,dn,dp,t,nt,pt);
    CHECK(cfg.ialmobState!=old);
    bool changed=false;
    for(int i=0;i<f.mesh.numEdges();++i)changed=changed||cfg.ialmobState->electronEdges[i]!=old->electronEdges[i];
    CHECK(changed);
    CHECK_THROWS_AS(updateIalTransportState(cfg,f.mesh,f.doping,psi,n,p,fn,fp,dn,dp,{},nt,pt),std::invalid_argument);
}


TEST_CASE("Four-equation operator couples live IALMob current and conservative heat", "[thermal][ialmob][electrothermal]") {
    Fixture f;
    ElectrothermalGeometry g;
    g.siliconArea_m2=VectorXd::Zero(6);g.fixedCharge_C_per_m=VectorXd::Zero(6);
    g.poissonEdge_F_per_m=VectorXd::Zero(f.mesh.numEdges());g.transportWeight=g.poissonEdge_F_per_m;
    for(const auto& cell:f.mesh.cells())if(cell.region_id==0)
        for(Index i:cell.node_ids)g.siliconArea_m2[i]+=1e-14/6.;
    for(const auto& edge:f.mesh.edges()){
        g.poissonEdge_F_per_m[edge.id]=constants::eps0*8.*edge.couple/edge.length;
        g.transportWeight[edge.id]=edge.transport_couple/edge.length;
    }
    // Charge geometry can differ from transport/recombination volumes. Exercise
    // nonuniform explicit native-style measures through every coupled partial.
    g.recombinationArea_m2=g.siliconArea_m2;
    SECTION("Existing charge geometry"){}
    SECTION("Independent nonuniform Poisson edge and charge-volume pair"){
        for(int i=0;i<6;++i)g.siliconArea_m2[i]*=1.+.2*i;
        for(const auto& edge:f.mesh.edges())g.poissonEdge_F_per_m[edge.id]*=1.+.1*edge.id;
    }
    SECTION("Reused thermal high-field partials preserve the full coupled Jacobian"){
        auto options=std::make_shared<IalTransportOptions>(*f.mobility.ialmob);
        options->element.reuseThermalHighField=true;f.mobility.ialmob=options;
    }
    SECTION("Explicit high-field partials preserve the full coupled Jacobian"){
        auto options=std::make_shared<IalTransportOptions>(*f.mobility.ialmob);
        options->element.reuseThermalHighField=true;options->element.explicitHighFieldPartials=true;
        f.mobility.ialmob=options;
    }
    SECTION("Generated low-field and explicit high-field preserve the coupled Jacobian"){
        auto options=std::make_shared<IalTransportOptions>(*f.mobility.ialmob);
        options->element.reuseThermalHighField=true;options->element.explicitHighFieldPartials=true;
        options->element.generatedLowFieldPartials=true;f.mobility.ialmob=options;
    }
    bool reuseStructure=false;
    const auto screening=[&](IalScreeningMethod method){
        auto options=std::make_shared<IalTransportOptions>(*f.mobility.ialmob);
        for(auto& [family,model]:options->electrons)model=model.withScreeningMethod(method);
        for(auto& [family,model]:options->holes)model=model.withScreeningMethod(method);
        f.mobility.ialmob=options;
    };
    SECTION("Tight bracket Newton screening preserves coupled columns"){screening(IalScreeningMethod::Newton);}
    SECTION("Tight bracket Halley screening preserves coupled columns"){screening(IalScreeningMethod::Halley);}
    SECTION("Explicit legacy screening preserves coupled columns"){screening(IalScreeningMethod::Legacy);}
    SECTION("TOMS748 screening preserves coupled columns"){screening(IalScreeningMethod::Toms748);}
    SECTION("Version bound single Newton cutoff preserves coupled columns"){screening(IalScreeningMethod::U202212SingleNewton);}
    SECTION("Cached four-equation structure retains all coupled partials"){reuseStructure=true;}
    LatticeConductivity law;law.model=LatticeConductivity::Model::InverseQuadratic;
    law.numerator=100.;law.denominator={-.0393,.00155,1.82e-6};
    LatticeHeatAssembler heat(f.mesh,1.,{{0,law},{1,law}},{{{0,1},300.,2e6}});
    ElectrothermalAssembler coupled(f.mesh,f.doping,g,heat,f.mobility);
    if(reuseStructure)coupled.setStructureCache(std::make_shared<ElectrothermalAssembler::StructureCache>());
    VectorXd x(24);for(int i=0;i<6;++i){x[4*i]=.48+.012*i;x[4*i+1]=.003*i;x[4*i+2]=.96-.002*i;x[4*i+3]=350.+12.*i;}
    for(int mode:{0,1,2}){
        const bool constrained=mode!=0;
        ElectrothermalBoundary bc;
        if(constrained){bc.neutralContactBias_V={{0,0.}};bc.potential_V={{4,.2}};bc.temperature_K={{5,400.}};}
        if(mode==2)bc.holeRecombination={{0,{1.93e4,1e-7}}};

        const auto base=coupled.assemble(x,bc);
        std::vector<ElectrothermalHoleRowAudit> audit(1);audit[0].node=1;
        const auto observed=coupled.assemble(x,bc,{},{},true,false,false,false,&audit);
        CHECK((observed.residual.array()==base.residual.array()).all());
        CHECK((Eigen::MatrixXd(observed.jacobian).array()==Eigen::MatrixXd(base.jacobian).array()).all());
        Real sum=audit[0].source,absolute=0.;
        for(const auto& e:audit[0].edges){sum+=(e.a==1?1.:-1.)*e.current;absolute+=std::abs(e.current);}
        CHECK(sum==base.residual[6]);CHECK(absolute==base.holeFluxAbs_A_per_m[1]);
        CHECK(audit[0].residual==sum);REQUIRE(!audit[0].edges.empty());
        audit[0].node=6;CHECK_THROWS_AS(coupled.assemble(x,bc,{},{},false,false,false,false,&audit),std::invalid_argument);
        if(mode==2){
            audit[0].node=0;coupled.assemble(x,bc,{},{},false,false,false,false,&audit);
            REQUIRE(audit[0].finiteContact);Real sum=audit[0].source,absolute=0.;
            for(const auto& e:audit[0].edges){sum+=(e.a==0?1.:-1.)*e.current;absolute+=std::abs(e.current);}
            sum+=audit[0].contactOutward;absolute+=std::abs(audit[0].contactOutward);
            CHECK(sum==base.residual[2]);CHECK(absolute==base.holeFluxAbs_A_per_m[0]);
        }
        const auto frozenMu=coupled.assemble(x,bc,{},{},true,false,true,false);
        const auto frozenRec=coupled.assemble(x,bc,{},{},true,false,false,true);
        const auto frozenBoth=coupled.assemble(x,bc,{},{},true,false,true,true);
        for(const auto* frozen:{&frozenMu,&frozenRec,&frozenBoth}) {
            CHECK((frozen->residual.array()==base.residual.array()).all());
            CHECK(frozen->latticeSource_W_per_m==base.latticeSource_W_per_m);
        }
        CHECK((base.jacobian-frozenMu.jacobian).norm()>0.);
        CHECK((base.jacobian-frozenRec.jacobian).norm()>0.);
        CHECK((base.jacobian-frozenMu.jacobian-frozenRec.jacobian+frozenBoth.jacobian).norm()<1e-12*base.jacobian.norm());
        // Omitting a recombination derivative must not change Poisson/heat or
        // any row replaced by a boundary condition. Full Jacobian FD checks
        // below continue to use the complete operator.
        for(int i=0;i<24;++i)if(i%4==0 || i%4==3 || (constrained && i<3 && !(mode==2 && i==2)))
            for(int j=0;j<24;++j)CHECK(base.jacobian.coeff(i,j)==frozenRec.jacobian.coeff(i,j));
        VectorXd eRef(6),hRef(6),referenced=x;
        for(int i=0;i<6;++i){eRef[i]=x[4*i+1];hRef[i]=x[4*i+2];referenced[4*i+1]=0.;referenced[4*i+2]=0.;}
        const auto recentered=coupled.assemble(referenced,bc,eRef,hRef);
        for(int block=0;block<4;++block){Real error=0.,scale=0.;for(int i=0;i<6;++i){const int row=4*i+block;
            error+=std::pow(base.residual[row]-recentered.residual[row],2);scale+=base.residual[row]*base.residual[row];}
            CHECK(std::sqrt(error/std::max(scale,1e-100))<1e-10);}
        for(int k=0;k<24;++k){auto a=referenced,b=referenced;const Real h=k%4==3?.002:1e-6;a[k]+=h;b[k]-=h;
            const VectorXd fd=(coupled.assemble(a,bc,eRef,hRef).residual-coupled.assemble(b,bc,eRef,hRef).residual)/(2.*h);
            const VectorXd exact=recentered.jacobian.col(k);
            for(int block=0;block<4;++block){Real err=0.,scale=0.;for(int i=0;i<6;++i){const int row=4*i+block;
                err+=std::pow(fd[row]-exact[row],2);scale+=fd[row]*fd[row]+exact[row]*exact[row];}
                CHECK(std::sqrt(err/std::max(scale,1e-100))<3e-5);}
        }

        if(!constrained){Real sum=0.;for(int i=0;i<6;++i)sum+=base.residual[4*i+3];
            CHECK(sum==Catch::Approx(base.boundaryHeat_W_per_m-base.latticeSource_W_per_m).epsilon(1e-12));}
        CHECK(std::abs(base.electronOutflow_A_per_m.sum())<1e-10);
        if(mode!=2)CHECK(std::abs(base.holeOutflow_A_per_m.sum())<1e-10);
        for(int k=0;k<24;++k)for(Real fraction:{1.,.25}){
            auto a=x,b=x;Real h=(k%4==3?.002:1e-6)*fraction;a[k]+=h;b[k]-=h;
            const VectorXd fd=(coupled.assemble(a,bc).residual-coupled.assemble(b,bc).residual)/(2.*h);
            const VectorXd exact=base.jacobian.col(k);
            for(int block=0;block<4;++block){Real err=0.,scale=0.;
                for(int i=0;i<6;++i){const int row=4*i+block;err+=std::pow(fd[row]-exact[row],2);scale+=fd[row]*fd[row]+exact[row]*exact[row];}
                INFO("column="<<k<<" block="<<block<<" boundary="<<constrained);
                CHECK(std::sqrt(err/std::max(scale,1e-100))<3e-5);
            }
        }
    }
}

TEST_CASE("Electrothermal preparation reuse refreshes temperature and doping without changing the operator", "[thermal][electrothermal][preparation]") {
    Fixture f;ElectrothermalGeometry g;
    auto fastMobility=f.mobility;
    SECTION("Existing full local evaluation"){}
    SECTION("Node preparation and values-only residual candidates"){
        auto options=std::make_shared<IalTransportOptions>(*f.mobility.ialmob);
        options->element.reuseLocalPreparation=true;options->element.residualValuesOnly=true;
        fastMobility.ialmob=options;
    }
    SECTION("High-field work reused only within one element state"){
        auto options=std::make_shared<IalTransportOptions>(*f.mobility.ialmob);
        options->element.reuseLocalPreparation=true;options->element.residualValuesOnly=true;
        options->element.reuseThermalHighField=true;fastMobility.ialmob=options;
    }
    g.siliconArea_m2=VectorXd::Zero(6);g.fixedCharge_C_per_m=VectorXd::Zero(6);
    g.poissonEdge_F_per_m=VectorXd::Zero(f.mesh.numEdges());g.transportWeight=g.poissonEdge_F_per_m;
    for(const auto& cell:f.mesh.cells())if(cell.region_id==0)for(Index i:cell.node_ids)g.siliconArea_m2[i]+=1e-14/6.;
    for(const auto& edge:f.mesh.edges()){
        g.poissonEdge_F_per_m[edge.id]=constants::eps0*8.*edge.couple/edge.length;
        g.transportWeight[edge.id]=edge.transport_couple/edge.length;
    }
    LatticeConductivity law;law.constant_W_per_m_K=100.;
    LatticeHeatAssembler heat(f.mesh,1.,{{0,law},{1,law}},{{{0,1},300.,2e6}});
    ElectrothermalAssembler plain(f.mesh,f.doping,g,heat,f.mobility),cached(f.mesh,f.doping,g,heat,fastMobility,SiliconThermalPhysics{},.1,.04,true,true,true);
    ElectrothermalBoundary bc;bc.neutralContactBias_V={{0,0.}};bc.holeRecombination={{0,{1.93e4,1e-7}}};
    VectorXd x(24);
    for(Real temperature:{300.,401.,401.,299.,514.}){
        for(int i=0;i<6;++i){x[4*i]=.48+.012*i;x[4*i+1]=.003*i;x[4*i+2]=.96-.002*i;x[4*i+3]=temperature+3.*i;}
        IalKernelProfilingScope profile(true);
        const auto a=plain.assemble(x,bc);const auto beforeWork=ialKernelProfile;
        const auto b=cached.assemble(x,bc);const auto afterWork=ialKernelProfile;
        if(fastMobility.ialmob->element.reuseThermalHighField && afterWork.passes[1]>beforeWork.passes[1]) {
            CHECK(afterWork.highFieldReuses>beforeWork.highFieldReuses);
            CHECK(afterWork.highFieldEvaluations-beforeWork.highFieldEvaluations<beforeWork.highFieldEvaluations);
            CHECK(afterWork.seconds[2]>beforeWork.seconds[2]);
        }
        const auto residualOnly=cached.assemble(x,bc,{},{},false);
        CHECK(residualOnly.jacobian.rows()==0);
        CHECK((b.residual-residualOnly.residual).norm()==0.);
        CHECK((b.electronOutflow_A_per_m-residualOnly.electronOutflow_A_per_m).norm()==0.);
        CHECK((b.holeOutflow_A_per_m-residualOnly.holeOutflow_A_per_m).norm()==0.);
        CHECK((b.electronFluxAbs_A_per_m-residualOnly.electronFluxAbs_A_per_m).norm()==0.);
        CHECK((b.holeFluxAbs_A_per_m-residualOnly.holeFluxAbs_A_per_m).norm()==0.);
        CHECK((b.recombination_A_per_m-residualOnly.recombination_A_per_m).norm()==0.);
        CHECK(b.latticeSource_W_per_m==residualOnly.latticeSource_W_per_m);
        CHECK(b.boundaryHeat_W_per_m==residualOnly.boundaryHeat_W_per_m);
        CHECK((b.jacobian-cached.assemble(x,bc).jacobian).norm()==0.);
        ElectrothermalAssembler partial(f.mesh,f.doping,g,heat,fastMobility,SiliconThermalPhysics{},.1,.04,true,true);
        const auto firstResidual=partial.assemble(x,bc,{},{},false);
        CHECK((b.residual-firstResidual.residual).norm()==0.);
        // A residual cache may lack all derivative columns; the same-state full
        // request must rebuild them, not reuse incomplete derivatives.
        CHECK((b.jacobian-partial.assemble(x,bc).jacobian).norm()==0.);
        CHECK((a.residual-b.residual).norm()==0.);CHECK((a.jacobian-b.jacobian).norm()==0.);
        const auto before=cached.preparationCounts();const auto repeat=cached.assemble(x,bc);
        CHECK((b.residual-repeat.residual).norm()==0.);
        CHECK(cached.preparationCounts()[0]==before[0]);CHECK(cached.preparationCounts()[1]==before[1]);
        for(Real bias:{0.,40.}){
            const auto expected=plain.neutralPotential(0,bias,temperature),actual=cached.neutralPotential(0,bias,temperature);
            CHECK(expected==actual);
            const auto counts=cached.neutralRootCounts();
            CHECK(cached.neutralPotential(0,bias,temperature)==expected);
            CHECK(cached.neutralRootCounts()[0]==counts[0]);
            CHECK(cached.neutralRootCounts()[1]==counts[1]+1);
            const Real adjacent=std::nextafter(temperature,1000.);
            CHECK(cached.neutralPotential(0,bias,adjacent)==plain.neutralPotential(0,bias,adjacent));
            CHECK(cached.neutralRootCounts()[0]==counts[0]+1);
        }
    }
    auto poissonState=x;ElectrothermalBoundary poissonBoundary;
    for(int i=0;i<6;++i){
        poissonState[4*i+1]=poissonState[4*i+2]=0.;poissonState[4*i+3]=300.;
        poissonBoundary.electronQf_V[i]=poissonBoundary.holeQf_V[i]=0.;
        poissonBoundary.temperature_K[i]=300.;
    }
    for(int perturbation=0;perturbation<3;++perturbation){
        auto state=poissonState;
        if(perturbation==1)state[1]=.001;
        if(perturbation==2)state[3]=301.;
        const auto full=plain.assemble(state,poissonBoundary);
        const auto fast=cached.assemble(state,poissonBoundary,{},{},true,true);
        CHECK((full.residual-fast.residual).norm()==0.);
        CHECK((full.jacobian-fast.jacobian).norm()==0.);
        CHECK((full.electronOutflow_A_per_m-fast.electronOutflow_A_per_m).norm()==0.);
        CHECK((full.holeOutflow_A_per_m-fast.holeOutflow_A_per_m).norm()==0.);
        CHECK(full.latticeSource_W_per_m==fast.latticeSource_W_per_m);
        CHECK(full.boundaryHeat_W_per_m==fast.boundaryHeat_W_per_m);
    }
    const auto before=cached.preparationCounts();
    auto tinyQf=poissonState;const VectorXd largeReference=VectorXd::Constant(6,40.);
    for(int i=0;i<6;++i)tinyQf[4*i]+=40.;
    tinyQf[1]=1e-18;
    const auto tinyFull=plain.assemble(tinyQf,poissonBoundary,largeReference,largeReference);
    const auto tinyFast=cached.assemble(tinyQf,poissonBoundary,largeReference,largeReference,true,true);
    CHECK(tinyFull.electronOutflow_A_per_m.norm()>0.);
    CHECK((tinyFull.electronOutflow_A_per_m-tinyFast.electronOutflow_A_per_m).norm()==0.);
    CHECK((tinyFull.residual-tinyFast.residual).norm()==0.);
    f.doping.setNodeDoping(0,f.doping.donors(0)+1e22,f.doping.acceptors(0));
    CHECK(cached.neutralPotential(0,40.,514.)==plain.neutralPotential(0,40.,514.));
    const auto a=plain.assemble(x,bc),b=cached.assemble(x,bc);
    CHECK((a.residual-b.residual).norm()==0.);CHECK((a.jacobian-b.jacobian).norm()==0.);
    CHECK(cached.preparationCounts()[0]==before[0]+1);
    for(int node:{0,2}){
        auto hi=x,lo=x;hi[4*node+3]+=.002;lo[4*node+3]-=.002;
        const VectorXd fd=(cached.assemble(hi,bc).residual-cached.assemble(lo,bc).residual)/.004;
        const VectorXd exact=b.jacobian.col(4*node+3);
        for(int k=0;k<4;++k){Real error=0.,scale=0.;for(int i=0;i<6;++i){int row=4*i+k;
            error+=std::pow(fd[row]-exact[row],2);scale+=fd[row]*fd[row]+exact[row]*exact[row];}
            CHECK(std::sqrt(error/std::max(scale,1e-100))<3e-5);
        }
    }
}

TEST_CASE("Safeguarded neutral Newton preserves charge balance and temperature response", "[thermal][electrothermal][neutral_root]") {
    Fixture f;ElectrothermalGeometry g;
    g.siliconArea_m2=VectorXd::Zero(6);g.siliconArea_m2[0]=1e-14;
    g.fixedCharge_C_per_m=VectorXd::Zero(6);
    g.poissonEdge_F_per_m=VectorXd::Zero(f.mesh.numEdges());g.transportWeight=g.poissonEdge_F_per_m;
    LatticeConductivity law;law.constant_W_per_m_K=100.;
    LatticeHeatAssembler heat(f.mesh,1.,{{0,law},{1,law}},{});
    ElectrothermalAssembler plain(f.mesh,f.doping,g,heat,{},SiliconThermalPhysics{},.1,.04,true);
    ElectrothermalAssembler fast(f.mesh,f.doping,g,heat,{},SiliconThermalPhysics{},.1,.04,true,false,false,true);
    SiliconThermalPhysics physics;
    for(const auto& doping:std::array<std::array<Real,2>,7>{{{0.,0.},{1e19,0.},{1e23,0.},
            {1e26,0.},{0.,1e23},{0.,1e26},{1e24,1e24}}}) {
        f.doping.setNodeDoping(0,doping[0],doping[1]);
        for(Real t:{200.,300.,std::nextafter(300.,400.),450.,600.})for(Real bias:{-40.,-1.,-0.,0.,.375,40.}) {
            INFO("Nd="<<doping[0]<<" Na="<<doping[1]<<" T="<<t<<" bias="<<bias);
            const auto a=plain.neutralPotential(0,bias,t),b=fast.neutralPotential(0,bias,t);
            CHECK(std::abs(a.first-b.first)<=8.*std::numeric_limits<Real>::epsilon()*std::max(1.,std::abs(bias)));
            CHECK(std::abs(a.second-b.second)<=1e-12*std::max(1e-6,std::abs(a.second)));
            const auto state=physics.evaluate({b.first,bias,bias,t,doping[0],doping[1]});
            const Real scale=std::max({state.electrons_m3.value,state.holes_m3.value,doping[0],doping[1],1.});
            CHECK(std::abs(state.electrons_m3.value-state.holes_m3.value-doping[0]+doping[1])/scale<1e-11);
            const Real h=.002;
            const Real fd=(fast.neutralPotential(0,bias,t+h).first-fast.neutralPotential(0,bias,t-h).first)/(2.*h);
            CHECK(std::abs(fd-b.second)<3e-8*std::max(.001,std::abs(b.second)));
        }
    }
    const auto iterations=fast.neutralRootIterationCounts();
    CHECK(iterations[1]>0);CHECK(iterations[2]>0);CHECK(iterations[3]>0);
    // Counts include every derivative check and any original-method fallback.
    CHECK(iterations[0]<73*fast.neutralRootCounts()[0]);
    REQUIRE_THROWS(fast.neutralPotential(0,0.,-1.));
    REQUIRE_THROWS(fast.neutralPotential(4,0.,300.));
}

TEST_CASE("Four-equation silicon resistor closes self-heating and neutral contact temperature response", "[thermal][electrothermal][newton]") {
    bool finiteHoleContact=false;
    SECTION("Ideal contact"){}
    SECTION("Finite hole exchange"){finiteHoleContact=true;}
    DeviceMesh mesh;mesh.addRegion({0,"silicon","Si",{}});
    constexpr int nx=4,ny=2;constexpr Real L=1e-6;
    for(int j=0;j<=ny;++j)for(int i=0;i<=nx;++i)mesh.addNode({mesh.numNodes(),L*i/nx,L*j/ny,0.});
    for(int j=0;j<ny;++j)for(int i=0;i<nx;++i){Index a=j*(nx+1)+i,b=a+1,c=a+nx+1,d=c+1;
        mesh.addCell({mesh.numCells(),CellType::Tri3,0,{a,b,d}});mesh.addCell({mesh.numCells(),CellType::Tri3,0,{a,d,c}});}
    mesh.buildEdges();const Index n=mesh.numNodes();DopingModel doping(n);
    ElectrothermalGeometry g;g.siliconArea_m2=VectorXd::Zero(n);g.fixedCharge_C_per_m=VectorXd::Zero(n);
    g.poissonEdge_F_per_m=VectorXd::Zero(mesh.numEdges());g.transportWeight=g.poissonEdge_F_per_m;
    for(Index i=0;i<n;++i){doping.setNodeDoping(i,1e23,0.);g.siliconArea_m2[i]=mesh.getNode(i).volume;}
    for(const auto& e:mesh.edges()){g.poissonEdge_F_per_m[e.id]=constants::eps0*11.7*e.couple/e.length;g.transportWeight[e.id]=e.couple/e.length;}
    LatticeConductivity law;law.model=LatticeConductivity::Model::InverseQuadratic;law.numerator=100.;law.denominator={-.0393,.00155,1.82e-6};
    std::vector<LatticeThermodeEdge> thermodes;for(int i=0;i<nx;++i)thermodes.push_back({{Index(i),Index(i+1)},300.,2e6});
    ElectrothermalAssembler coupled(mesh,doping,g,LatticeHeatAssembler(mesh,1.,{{0,law}},thermodes),{});
    ElectrothermalBoundary bc;
    for(int j=0;j<=ny;++j){bc.neutralContactBias_V[j*(nx+1)]=0.;bc.neutralContactBias_V[j*(nx+1)+nx]=0.;}
    if(finiteHoleContact)for(int j=0;j<=ny;++j){
        const Real length=L/ny*((j==0 || j==ny)?.5:1.);
        for(Index i:{Index(j*(nx+1)),Index(j*(nx+1)+nx)})bc.holeRecombination[i]={1.93e4,length};
    }
    VectorXd x(4*n);Real psi=coupled.neutralPotential(0,0.,300.).first;
    for(Index i=0;i<n;++i){x[4*i]=psi;x[4*i+1]=0.;x[4*i+2]=0.;x[4*i+3]=300.;}
    // Scale each physical equation separately. This test gate is for a
    // manufactured resistor, not a replacement for LDMOS electrical gates.
    VectorXd scales(4*n);for(Index i=0;i<n;++i){scales[4*i]=1e11;scales[4*i+1]=.01;scales[4*i+2]=.01;scales[4*i+3]=.01;}
    for(const auto& [i,v]:bc.neutralContactBias_V)for(int k=0;k<3;++k)
        if(!(finiteHoleContact && k==2))scales[4*i+k]=1.;
    auto norm=[&](const ElectrothermalAssembly& a){return (a.residual.array()*scales.array()).matrix().norm();};
    REQUIRE(norm(coupled.assemble(x,bc))<1e-8);
    Real previousBias=0.;
    for(Real bias:{.01,.05,.1}){
        CAPTURE(finiteHoleContact,bias);
        // Lift the previous solution with the imposed electrical bias. For
        // this uniform resistor the same affine shift in psi/fn/fp preserves
        // carrier densities and avoids a spurious contact depletion transient.
        for(Index i=0;i<n;++i){
            const Real shift=(bias-previousBias)*mesh.getNode(i).x/L;
            for(int k=0;k<3;++k)x[4*i+k]+=shift;
        }
        for(int j=0;j<=ny;++j)bc.neutralContactBias_V[j*(nx+1)+nx]=bias;
        for(int iteration=0;iteration<35;++iteration){
            auto a=coupled.assemble(x,bc);const Real before=norm(a);if(before<1e-9)break;
            CAPTURE(finiteHoleContact,bias,iteration,before);
            SparseMatrixd jac=a.jacobian;
            for(int k=0;k<jac.outerSize();++k)for(SparseMatrixd::InnerIterator it(jac,k);it;++it)it.valueRef()*=scales[it.row()];
            Eigen::SparseLU<SparseMatrixd> lu;lu.compute(jac);REQUIRE(lu.info()==Eigen::Success);
            VectorXd rhs=-(a.residual.array()*scales.array()).matrix();VectorXd delta=lu.solve(rhs);REQUIRE(lu.info()==Eigen::Success);
            // Keep the standalone Newton driver inside an admissible trial
            // range, as the production solver does. Unbounded QF steps can
            // deplete minority holes before a finite-contact row recovers.
            Real alpha=1.;
            for(Index i=0;i<n;++i){
                for(int k=0;k<3;++k)if(std::abs(delta[4*i+k])>.2)
                    alpha=std::min(alpha,.2/std::abs(delta[4*i+k]));
                if(std::abs(delta[4*i+3])>30.)alpha=std::min(alpha,30./std::abs(delta[4*i+3]));
            }
            CAPTURE(alpha);
            Real bestTrial=std::numeric_limits<Real>::infinity();bool accepted=false;
            std::string lastTrialError;
            for(int trial=0;trial<20;++trial){VectorXd candidate=x+alpha*delta;
                try{const Real value=norm(coupled.assemble(candidate,bc));bestTrial=std::min(bestTrial,value);
                    if(value<before){x=candidate;accepted=true;break;}}
                catch(const std::exception& error){lastTrialError=error.what();}
                alpha*=.5;
            }
            INFO("best trial residual="<<bestTrial<<"; max update="<<delta.cwiseAbs().maxCoeff());
            INFO("last invalid trial: "<<lastTrialError);
            REQUIRE(accepted);
        }
        const auto a=coupled.assemble(x,bc);REQUIRE(norm(a)<1e-9);
        REQUIRE(a.latticeSource_W_per_m>0.);
        REQUIRE(std::abs(a.boundaryHeat_W_per_m-a.latticeSource_W_per_m)/a.latticeSource_W_per_m<1e-8);
        Real peak=300.;for(Index i=0;i<n;++i)peak=std::max(peak,x[4*i+3]);REQUIRE(peak>300.);
        Real left=0.,right=0.;for(int j=0;j<=ny;++j){Index l=j*(nx+1),r=l+nx;
            left+=a.electronOutflow_A_per_m[l]+a.holeOutflow_A_per_m[l];right+=a.electronOutflow_A_per_m[r]+a.holeOutflow_A_per_m[r];}
        REQUIRE(std::abs(left+right)/std::abs(left)<1e-9);
        previousBias=bias;
    }
}

TEST_CASE("Finite Ohmic hole contact preserves equilibrium and sub-ULP exchange", "[thermal][electrothermal][hrec]") {
    Fixture f;
    ElectrothermalGeometry g;g.siliconArea_m2=VectorXd::Zero(6);g.fixedCharge_C_per_m=VectorXd::Zero(6);
    for(const auto& cell:f.mesh.cells())if(cell.region_id==0)for(Index i:cell.node_ids)g.siliconArea_m2[i]+=1e-14/6.;
    g.poissonEdge_F_per_m=VectorXd::Zero(f.mesh.numEdges());g.transportWeight=g.poissonEdge_F_per_m;
    SiliconThermalParameters params;params.srhTau300_s={1e100,1e100};params.augerElectron_m6_per_s={0.,0.,0.};params.augerHole_m6_per_s={0.,0.,0.};
    SiliconThermalPhysics physics(params);LatticeConductivity law;
    ElectrothermalAssembler coupled(f.mesh,f.doping,g,LatticeHeatAssembler(f.mesh,1.,{{0,law},{1,law}},{}),{},physics);
    ElectrothermalBoundary bc;bc.neutralContactBias_V={{0,40.}};bc.holeRecombination={{0,{1.93e4,1e-7}}};
    for(Real t:{300.,515.}){
        VectorXd x=VectorXd::Zero(24),ref=VectorXd::Constant(6,40.);
        const Real psi=coupled.neutralPotential(0,40.,t).first;
        for(int i=0;i<6;++i){x[4*i]=psi;x[4*i+3]=t;}
        const auto eq=coupled.assemble(x,bc,ref,ref);
        CHECK(eq.residual[2]==0.);CHECK(eq.holeOutflow_A_per_m[0]==0.);
        // A finite contact must use its algebraic potential at the current
        // temperature, not a root cached from the previous temperature. At
        // equilibrium the constrained temperature direction also cancels the
        // free-hole residual derivative. Repairing psi must not clamp fp.
        auto heated=x;heated[3]=t+.01;
        const auto target=coupled.neutralPotential(0,40.,heated[3]);
        REQUIRE(target.first!=heated[0]);
        const auto stale=coupled.assemble(heated,bc,ref,ref);
        REQUIRE(stale.residual[0]!=0.);REQUIRE(stale.residual[2]!=0.);
        heated[0]=target.first;
        const auto consistent=coupled.assemble(heated,bc,ref,ref);
        CHECK(consistent.residual[0]==0.);CHECK(consistent.residual[2]==0.);
        CHECK(std::abs(consistent.jacobian.coeff(2,3)+consistent.jacobian.coeff(2,0)*target.second)
            <1e-12*std::max(std::abs(consistent.jacobian.coeff(2,3)),1e-100));
        heated[2]=1e-18;
        CHECK(coupled.assemble(heated,bc,ref,ref).residual[2]!=0.);
        for(Real increment:{-1e-18,1e-18}){
            auto trial=x;trial[2]=increment;const auto a=coupled.assemble(trial,bc,ref,ref);
            REQUIRE(a.holeOutflow_A_per_m[0]!=0.);
            CHECK(a.holeOutflow_A_per_m[0]*increment<0.);
            CHECK(a.residual[2]==Catch::Approx(-a.holeOutflow_A_per_m[0]).epsilon(1e-12));
            CHECK(a.residual[2]==Catch::Approx(eq.jacobian.coeff(2,2)*increment).epsilon(1e-11));
            auto blocked=bc;blocked.holeRecombination[0].velocity_m_per_s=0.;
            CHECK(coupled.assemble(trial,blocked,ref,ref).holeOutflow_A_per_m[0]==0.);
        }
    }
    VectorXd x=VectorXd::Zero(24);for(int i=0;i<6;++i)x[4*i+3]=300.;
    auto bad=bc;bad.holeRecombination[0].velocity_m_per_s=-1.;CHECK_THROWS_AS(coupled.assemble(x,bad),std::invalid_argument);
    bad=bc;bad.holeRecombination[0].boundaryLength_m=0.;CHECK_THROWS_AS(coupled.assemble(x,bad),std::invalid_argument);
    bad=bc;bad.holeQf_V[0]=40.;CHECK_THROWS_AS(coupled.assemble(x,bad),std::invalid_argument);
    bad=bc;bad.neutralContactBias_V.clear();CHECK_THROWS_AS(coupled.assemble(x,bad),std::invalid_argument);
}

TEST_CASE("Electrothermal tangent contact derivative matches fixed-state bias differences", "[thermal][electrothermal][predictor]") {
    Fixture f;
    ElectrothermalGeometry g;g.siliconArea_m2=VectorXd::Zero(6);g.fixedCharge_C_per_m=VectorXd::Zero(6);
    for(const auto& cell:f.mesh.cells())if(cell.region_id==0)for(Index i:cell.node_ids)g.siliconArea_m2[i]+=1e-14/6.;
    g.poissonEdge_F_per_m=VectorXd::Zero(f.mesh.numEdges());g.transportWeight=g.poissonEdge_F_per_m;
    LatticeConductivity law;
    ElectrothermalAssembler coupled(f.mesh,f.doping,g,LatticeHeatAssembler(f.mesh,1.,{{0,law},{1,law}},{}),{});
    for(bool finite:{false,true})for(Real t:{300.,515.})for(Real bias:{0.,40.}) {
        ElectrothermalBoundary bc;bc.neutralContactBias_V={{0,bias}};
        if(finite)bc.holeRecombination={{0,{1.93e4,1e-7}}};
        VectorXd x=VectorXd::Zero(24),ref=VectorXd::Constant(6,bias);
        const Real psi=coupled.neutralPotential(0,bias,t).first;
        for(int i=0;i<6;++i){x[4*i]=psi+.001;x[4*i+2]=.0001;x[4*i+3]=t;}
        const auto derivative=experimental::electrothermalContactBiasDerivative(6,bc,{0});
        constexpr Real h=1e-4;
        auto plus=bc,minus=bc;plus.neutralContactBias_V[0]+=h;minus.neutralContactBias_V[0]-=h;
        const VectorXd difference=(coupled.assemble(x,plus,ref,ref,false).residual-
            coupled.assemble(x,minus,ref,ref,false).residual)/(2*h);
        CHECK((difference-derivative).lpNorm<Eigen::Infinity>()<1e-7);
        CHECK(derivative[2]==(finite?0.:-1.));
        auto bad=bc;bad.potential_V[0]=psi;
        CHECK_THROWS_AS(experimental::electrothermalContactBiasDerivative(6,bad,{0}),std::invalid_argument);
    }
}

TEST_CASE("Observed avalanche geometry rejects mismatched or nonphysical evidence",
          "[ialmob][observed_ialmob][geometry]")
{
    Fixture f;
    using J=nlohmann::json;
    J cells=J::array();
    for (Index id=0;id<2;++id) {
        const auto& cell=f.mesh.getCell(id);
        J coordinates=J::array();
        for (Index node:cell.node_ids) coordinates.push_back({f.mesh.getNode(node).x,f.mesh.getNode(node).y});
        cells.push_back({{"cell_id",id},{"node_ids",cell.node_ids},{"coordinates_m",coordinates},
            {"mobility_vertex",id},{"source_measure_m2",{1e-15,2e-15,2e-15}}});
    }
    const J valid={{"schema","vela.ialmob.observed_avalanche_geometry.v1"},
        {"node_count",6},{"cell_count",4},{"cells",cells}};
    const auto path=std::filesystem::path(f.path.string()+".avalanche");
    struct Cleanup {std::filesystem::path p;~Cleanup(){std::error_code e;std::filesystem::remove(p,e);}} cleanup{path};
    const auto prepare=[&](const J& evidence) {
        std::ofstream(path)<<evidence;
        auto config=f.mobility;
        auto options=std::make_shared<IalTransportOptions>(*config.ialmob);
        options->avalancheGeometryFile=path.string();config.ialmob=options;
        config.ialmobGeometry.reset();prepareIalTransportGeometry(config,f.mesh);
        return config;
    };
    const auto original=prepare(valid);
    auto impact=impactIonizationModelConfig("van_overstraeten");
    auto clipped=valid;
    clipped["source_volume_policy"]="clipped_element_voronoi";
    const auto bound=prepare(clipped);
    REQUIRE(bound.ialmobGeometry->clippedAvalancheMeasures);
    CHECK_FALSE(original.ialmobGeometry->clippedAvalancheMeasures);
    std::array<IalElementVertexState,3> state{};
    IalElementAvalancheOptions volume;
    volume.clippedSourceMeasures=true;
    CHECK_THROWS_WITH(evaluateIalTransportAvalancheCell(original,0,state,volume),
        "ElementVolumeAvalanche requires explicit clipped IALMob source geometry");
    auto incomplete=clipped;
    incomplete["cells"][0]["source_measure_m2"]={1e-15,1e-15,1e-15};
    CHECK_THROWS_WITH(prepare(incomplete),
        "Clipped IALMob avalanche source shares must close to the triangle area");
    const auto fingerprint=bvProcessConfigurationFingerprint(original,impact);
    auto changed=valid;changed["cells"][0]["mobility_vertex"]=2;
    CHECK(bvProcessConfigurationFingerprint(prepare(changed),impact)!=fingerprint);
    changed=valid;changed["cells"][0]["source_measure_m2"][0]=.5e-15;
    CHECK(bvProcessConfigurationFingerprint(prepare(changed),impact)!=fingerprint);
    auto modified=original;auto options=std::make_shared<IalTransportOptions>(*modified.ialmob);
    auto params=options->electrons.at(100).parameters();params.muMax*=1.01;
    options->electrons.insert_or_assign(100,IalMobility(params,true));modified.ialmob=options;
    CHECK(bvProcessConfigurationFingerprint(modified,impact)!=fingerprint);
    CHECK(bvProcessConfigurationFingerprint(prepare(valid),impact)==fingerprint);
    std::vector<J> invalid;
    const auto bad=[&](auto edit){auto value=valid;edit(value);invalid.push_back(value);};
    bad([](J& j){j["node_count"]=6.5;});
    bad([](J& j){j["cell_count"]=3;});
    bad([](J& j){j["cells"].erase(1);});
    bad([](J& j){j["cells"].push_back(j["cells"][0]);});
    bad([](J& j){j["cells"][0]["cell_id"]=-1;});
    bad([](J& j){j["cells"][0]["cell_id"]=2;});
    bad([](J& j){j["cells"][0]["node_ids"]={0,2,1};});
    bad([](J& j){j["cells"][0]["node_ids"][0]=.1;});
    bad([](J& j){j["cells"][0]["coordinates_m"][1][0]=2e-7;});
    bad([](J& j){j["cells"][0]["coordinates_m"][0].push_back(0);});
    bad([](J& j){j["cells"][0]["mobility_vertex"]=3;});
    bad([](J& j){j["cells"][0]["mobility_vertex"]=.5;});
    bad([](J& j){j["cells"][0]["source_measure_m2"]={0,0,0};});
    bad([](J& j){j["cells"][0]["source_measure_m2"]={-1e-15,3e-15,3e-15};});
    bad([](J& j){j["cells"][0]["source_measure_m2"]={1e-14,0,0};});
    bad([](J& j){j["cells"][0]["source_measure_m2"].push_back(0);});
    for (const auto& evidence:invalid) CHECK_THROWS(prepare(evidence));
    const auto parserInput=J{{"geometry_file",f.path.string()},{"effective_electrodes",{"left","right"}},
        {"crystal_x",{1,0,0}},{"crystal_y",{0,1,0}},
        {"electron_parameters_cm",{{"100",J::object()}}},{"hole_parameters_cm",{{"100",J::object()}}}};
    for (const auto& value:{"","relative.json"}) {
        auto input=parserInput;input["avalanche_geometry_file"]=value;
        CHECK_THROWS_AS(ialTransportOptionsFromJson(input),std::invalid_argument);
    }
}

TEST_CASE("Observed IALMob avalanche assembles every live potential column in both unit systems",
          "[ialmob][impact][observed_ialmob][jacobian]")
{
    const Real vt=constants::kb*300./constants::q;
    for (bool tcad:{false,true}) for (bool interfaceCorner:{false,true}) {
        const Real referenceDensity=0.;const bool boundaryProjection=true;
        Fixture f(tcad,interfaceCorner);
        auto options=std::make_shared<IalTransportOptions>(*f.mobility.ialmob);
        options->element.referenceDensity_m3=referenceDensity;
        const auto sourcePath=std::filesystem::path(f.path.string()+".avalanche");
        struct Cleanup {std::filesystem::path p;~Cleanup(){std::error_code e;std::filesystem::remove(p,e);}} cleanup{sourcePath};
        nlohmann::json cells=nlohmann::json::array();
        for(Index id=0;id<2;++id) {
            const auto& c=f.mesh.getCell(id);std::array<std::array<Real,2>,3> coordinates;
            for(int j=0;j<3;++j){const auto& n=f.mesh.getNode(c.node_ids[j]);coordinates[j]={n.x*f.mobility.internalLengthToM,n.y*f.mobility.internalLengthToM};}
            cells.push_back({{"cell_id",id},{"node_ids",c.node_ids},{"coordinates_m",coordinates},
                {"mobility_vertex",id},{"source_measure_m2",{1.1e-15,1.4e-15,2.5e-15}}});
        }
        std::ofstream(sourcePath)<<nlohmann::json({{"schema","vela.ialmob.observed_avalanche_geometry.v1"},
            {"source_volume_policy","clipped_element_voronoi"},{"node_count",6},{"cell_count",4},{"cells",cells}});
        options->avalancheGeometryFile=sourcePath.string();f.mobility.ialmob=options;
        DDScalingSpec scaling;
        if (tcad) {
            scaling.enabled=true;scaling.V0=vt;scaling.C0=1e17;scaling.D0=1000.*vt;
            scaling.mu0=1000.;scaling.L0=.1;scaling.permittivityReference_F_per_m=constants::eps0*11.7;
            scaling.unitSystem=PhysicalUnitSystem::tcadInternal();
            scaling.chargeAreaFactor=scaling.unitSystem.chargeAreaFactor();
            scaling.chargeLineFactor=scaling.unitSystem.chargeLineFactor();
            scaling.fieldFromCoordinateDeltaFactor=scaling.unitSystem.fieldFromCoordinateDeltaFactor();
            scaling.currentDensityLineIntegralFactor=scaling.unitSystem.currentDensityAM2PerInternal()*scaling.unitSystem.lengthMPerInternal();
        }
        auto impact=impactIonizationModelConfig("van_overstraeten",
            UnitScalingConfig{tcad?UnitScalingMode::UnitScaling:UnitScalingMode::LegacySI});
        impact.drivingForce="quasi_fermi_gradient";impact.generation="current_density";
        impact.currentApproximation="ialmob_element_density_grad_qf";
        impact.contactElectricFieldFallback=true;
        impact.sourceMappingMode="element_vertex_box_measure";
        impact.sourceVolumePolicy="clipped_element_voronoi";
        impact.quasiFermiGradientDiscretization="cell_gradient";impact.sourceJacobianMode="local_ad";
        // Manufactured field scale makes avalanche resolvable on the small
        // fixture. This changes no production coefficient or acceptance gate.
        impact.bScale=.001;impact.aScale=.01;
        impact.ialmobBoundaryFieldProjection=boundaryProjection;
        const auto curves=detail::ialElementAvalancheOptionsFromConfig(impact);
        CHECK(curves.electron.lowA_per_m==Catch::Approx(7.03e7*impact.aScale));
        CHECK(curves.electron.lowB_V_per_m==Catch::Approx(1.231e8*impact.bScale));
        RecombinationModelConfig off;off.mechanisms.clear();
        CoupledDDAssembler assembler(f.mesh,f.materials,f.doping,vt,f.mobility,off,{},impact,{}, {},scaling);
        const Real scale=tcad?vt:1.;
        CoupledDDState state;state.psi=VectorXd(6);state.phin=VectorXd(6);state.phip=VectorXd(6);
        for(int i=0;i<6;++i){state.psi[i]=(.48+.012*i)/scale;state.phin[i]=.003*i/scale;state.phip[i]=(.96-.002*i)/scale;}
        const auto x=assembler.pack(state);CoupledDDBoundaryConditions bc;
        // Branch diagnostics can be the first consumer, before any live cache.
        CHECK_FALSE(assembler.impactIonizationActiveBranchFingerprint(x).empty());
        // Call the source API before a full residual: geometry must be prepared.
        const auto source=assembler.impactIonizationSourceJacobian(x,bc);
        REQUIRE(source.norm()>0.);
        const auto sourceFd=assembler.impactIonizationSourceFiniteDifferenceJacobian(x,bc,2e-7);
        CHECK((source-sourceFd).norm()/source.norm()<3e-6);
        const auto full=assembler.assembleJacobian(x,bc);
        {
            auto populationScaling=scaling;
            populationScaling.stateVariables="potential_density";
            CoupledDDAssembler population(f.mesh,f.materials,f.doping,vt,f.mobility,
                off,{},impact,{}, {},populationScaling);
            const auto n=assembler.electronDensity(x),p=assembler.holeDensity(x);
            const auto y=population.packPopulation(state.psi*scale,n,p);
            VectorXd direction=VectorXd::Zero(y.size());
            direction.head(6)=VectorXd::LinSpaced(6,-.002,.003)/scale;
            direction.segment(6,6)=.01*n;
            direction.tail(6)=-.02*p;
            const auto direct=population.impactIonizationSourceJacobian(y,bc);
            const auto jacobian=population.assembleJacobian(y,bc);
            const VectorXd sourceAction=direct*direction;
            const VectorXd action=jacobian*direction;
            REQUIRE(sourceAction.norm()>0.);
            for (const Real h:{1.e-3,1.e-4}) {
                const VectorXd plus=y+h*direction,minus=y-h*direction;
                const VectorXd sourceFdAction=(population.impactIonizationSourceResidual(plus,bc)-
                    population.impactIonizationSourceResidual(minus,bc))/(2.*h);
                const VectorXd fdAction=(population.residual(plus,bc)-population.residual(minus,bc))/(2.*h);
                CHECK((sourceAction-sourceFdAction).norm()/sourceAction.norm()<1e-5);
                for (int block=0;block<3;++block) {
                    const Real norm=action.segment(6*block,6).norm();
                    CHECK((action-fdAction).segment(6*block,6).norm()<2e-5*norm);
                }
            }
        }
        DDSolution physical;
        {
            // Actual IAL/source bundle, including TCAD units and corner cells.
            // Split values must preserve the equations, then respond to a low
            // component that is erased by ordinary absolute-potential storage.
            CoupledDDAssembler split(f.mesh,f.materials,f.doping,vt,f.mobility,off,{},impact,{}, {},scaling);
            split.enableSplitDDState(true);
            auto runtime=split.splitRuntime();const auto ordinary=assembler.residual(x,bc);
            const auto wide=split.residual(x,bc);
            for(int b=0;b<3;++b)CHECK((wide-ordinary).segment(b*6,6).norm()<1e-12*std::max(ordinary.segment(b*6,6).norm(),1e-30));
            const auto terms=split.carrierContinuityTermDiagnostics(x,bc);
            Real generation=0;for(const auto& t:terms)generation+=t.impactCombinedSource;
            CHECK(generation>0.);
            CHECK(generation==Catch::Approx(-assembler.impactIonizationSourceResidual(x,bc).segment(6,6).sum()).epsilon(1e-12));
            VectorXd d=VectorXd::Zero(18);d(0)=0x1p-60;
            const auto y=runtime->candidate(x,d,1.,runtime->low());
            CHECK(y(0)==x(0));CHECK(runtime->low()(0)!=0.);
            VectorXd plus,minus;auto response=runtime->symmetricDifference(y,d,bc,plus,minus);
            CHECK(response.norm()>0.);
            DDSolution checkpoint;runtime->save(y,checkpoint);
            CHECK(checkpoint.hasConsistentSplitPackedState());
            NewtonConfig nc;nc.splitDDState=true;nc.warmStart=true;nc.mobility=f.mobility;
            nc.recombination.clear();nc.impactIonization=impact;nc.quasiFermiReference="contact_nearest_state";
            nc.inputScaling=UnitScalingConfig{tcad?UnitScalingMode::UnitScaling:UnitScalingMode::LegacySI};
            NewtonSolver reader(f.mesh,f.materials,f.doping,{{"left",0.},{"right",.01}},nc);
            // A checkpoint is encoded in the solve's original reference frame.
            // The nearest terminal may change when its final state is read back.
            auto originalFrameConfig=nc;originalFrameConfig.quasiFermiReference="none";
            NewtonSolver originalFrameReader(f.mesh,f.materials,f.doping,
                {{"left",0.},{"right",.01}},originalFrameConfig);
            const auto expectedReadback=originalFrameReader.evaluateResidual(checkpoint);
            const auto nearestReadback=reader.evaluateResidual(checkpoint);
            CHECK((nearestReadback.raw.array()==expectedReadback.raw.array()).all());
            CHECK(checkpoint.hasConsistentSplitPackedState());
            for(const auto* name:{"left","right"})
                CHECK(reader.evaluateStateTerminalCurrent(checkpoint,name,1e-6*nc.inputScaling.unitSystem().currentDensityAM2PerInternal()*nc.inputScaling.unitSystem().lengthMPerInternal())==Catch::Approx(runtime->current(y,name)).epsilon(2e-12));
            const auto r=split.residual(y,bc);
            CoupledDDAssembler reloaded(f.mesh,f.materials,f.doping,vt,f.mobility,off,{},impact,{}, {},scaling);
            reloaded.enableSplitDDState(true);auto rr=reloaded.splitRuntime();auto z=rr->restore(checkpoint);
            CHECK((reloaded.residual(z,bc).array()==r.array()).all());
            const auto local=runtime->terms(y,{});
            for(const auto& t:local)if(t.electronContinuityActive) {
                CHECK(std::abs(t.electronResidual-(t.electronFlux+t.electronRecombination+t.electronImpact))<1e-14*std::max({std::abs(t.electronFlux),std::abs(t.electronImpact),1e-30}));
            }
        }
        physical.psi=state.psi*scale;physical.phin=state.phin*scale;physical.phip=state.phip*scale;
        physical.n=assembler.electronDensity(x);physical.p=assembler.holeDensity(x);
        auto probe=evaluateBVProcessProbe(f.mesh,f.doping,physical,f.mobility,impact,{},f.materials,300.,
            tcad?scaling.fieldFromCoordinateDeltaFactor:1.);
        const auto sourceResidual=assembler.impactIonizationSourceResidual(x,bc);
        auto doubleRate=impact;doubleRate.aScale*=2.;
        CoupledDDAssembler doubled(f.mesh,f.materials,f.doping,vt,f.mobility,off,{},doubleRate,{}, {},scaling);
        const VectorXd doubledSource=doubled.impactIonizationSourceResidual(x,bc);
        CHECK((doubledSource-2.*sourceResidual).norm()/sourceResidual.norm()<1e-12);
        const Real integralScale=tcad?scaling.unitSystem.continuitySourceIntegralFactor()/(scaling.C0*scaling.D0):1.;
        CHECK(sourceResidual.segment(6,6).sum()==Catch::Approx(-probe.totalSourceIntegral*integralScale).epsilon(1e-12));
        CHECK(sourceResidual.segment(12,6).sum()==Catch::Approx(-probe.totalSourceIntegral*integralScale).epsilon(1e-12));
        REQUIRE(probe.records.size()==12);
        for (const auto& record:probe.records) {
            CHECK(record.activeBranches.find("flux_sign=not_applicable")!=std::string::npos);
            CHECK(record.sourceIntegral==Catch::Approx(record.alpha*record.selectedFluxMagnitude*record.sourceMeasure).epsilon(1e-12));
        }
        for(int k=0;k<x.size();++k) {
            auto plus=x,minus=x;const Real h=2e-7/scale;plus[k]+=h;minus[k]-=h;
            const VectorXd fd=(assembler.residual(plus,bc)-assembler.residual(minus,bc))/(2*h);
            const VectorXd positiveSource=assembler.impactIonizationSourceResidual(plus,bc);
            const VectorXd negativeSource=assembler.impactIonizationSourceResidual(minus,bc);
            const VectorXd sf=(positiveSource-negativeSource)/(2*h);
            CAPTURE(tcad,referenceDensity,boundaryProjection,k);
            const VectorXd sc=source.col(k);
            // At a symmetric gradient, an orthogonal direction has zero
            // first derivative. Bound subtraction roundoff by the operands,
            // rather than divide a numerical zero-column error by itself.
            const Real cancellationBound=32*std::numeric_limits<Real>::epsilon()*
                (positiveSource.norm()+negativeSource.norm())/(2*h);
            CHECK((sc-sf).norm()<=3e-5*std::max(sc.norm(),sf.norm())+cancellationBound);
            for(int block=0;block<3;++block) {
                const VectorXd a=VectorXd(full.col(k)).segment(block*6,6),b=fd.segment(block*6,6);
                CHECK((a-b).norm()/std::max({a.norm(),b.norm(),1e-30})<3e-5);
            }
        }
        bc.phin[0]=state.phin[0];bc.phip[0]=state.phip[0];
        const auto constrained=assembler.impactIonizationSourceJacobian(x,bc);
        for(int k=0;k<18;++k){CHECK(constrained.coeff(6,k)==0.);CHECK(constrained.coeff(12,k)==0.);}
        // Oxide nodes have no generation even when interface nodes have carriers.
        const auto residual=assembler.impactIonizationSourceResidual(x,bc);
        for(int i:{4,5,10,11,16,17}) CHECK(residual[i]==0.);
        CHECK_THROWS_AS(assembler.impactIonizationSourceBranchResolvedFiniteDifferenceJacobian(x,bc,1e-7),std::invalid_argument);
        CarrierStatisticsConfig fermi;fermi.model="fermi_dirac";
        CoupledDDAssembler unsupported(f.mesh,f.materials,f.doping,vt,f.mobility,off,{},impact,{}, {},scaling,{},fermi);
        CHECK_THROWS_AS(unsupported.residual(x,bc),std::invalid_argument);
        impact.sourceJacobianMode="frozen";
        CoupledDDAssembler frozen(f.mesh,f.materials,f.doping,vt,f.mobility,off,{},impact,{}, {},scaling);
        CHECK_THROWS_AS(frozen.residual(x,bc),std::invalid_argument);
    }
}

TEST_CASE("Shared IALMob JSON applies default and explicit screening methods to both carriers", "[ialmob][screening_default][config]") {
    using nlohmann::json;
    json options={{"geometry_file",(std::filesystem::temp_directory_path()/"screening_geometry.json").string()},
        {"effective_electrodes",{"gate"}},{"crystal_x",{1,0,0}},{"crystal_y",{0,1,0}},
        {"electron_parameters_cm",{{"100",json::object()}}},{"hole_parameters_cm",{{"100",json::object()}}}};
    const auto check=[&](IalScreeningMethod expected){
        const auto config=mobilityModelConfigFromJson({{"model","ialmob"},
            {"high_field_driving_force","quasi_fermi_gradient"},{"ialmob",options}});
        REQUIRE(config.ialmob);
        CHECK(config.ialmob->electrons.at(100).screeningMethod()==expected);
        CHECK(config.ialmob->holes.at(100).screeningMethod()==expected);
    };
    check(IalScreeningMethod::Halley);
    options["screening_method"]="legacy";check(IalScreeningMethod::Legacy);
    options["screening_method"]="halley";check(IalScreeningMethod::Halley);
    options["screening_method"]="invalid";
    CHECK_THROWS_AS(ialTransportOptionsFromJson(options),std::invalid_argument);
}


TEST_CASE("Electrothermal structure reuse survives zero derivatives temperature and constraint changes", "[electrothermal][structure]") {
    Fixture f;ElectrothermalGeometry g;
    g.siliconArea_m2=VectorXd::Zero(6);g.fixedCharge_C_per_m=VectorXd::Zero(6);
    g.poissonEdge_F_per_m=VectorXd::Zero(f.mesh.numEdges());g.transportWeight=g.poissonEdge_F_per_m;
    for(const auto& cell:f.mesh.cells())if(cell.region_id==0)for(Index i:cell.node_ids)g.siliconArea_m2[i]+=1e-14/6.;
    for(const auto& e:f.mesh.edges()){
        g.poissonEdge_F_per_m[e.id]=constants::eps0*8.*e.couple/e.length;
        g.transportWeight[e.id]=e.transport_couple/e.length;
    }
    LatticeConductivity law;law.model=LatticeConductivity::Model::InverseQuadratic;
    law.numerator=100.;law.denominator={-.0393,.00155,1.82e-6};
    LatticeHeatAssembler heat(f.mesh,1.,{{0,law},{1,law}},{{{0,1},300.,2e6}});
    auto cache=std::make_shared<ElectrothermalAssembler::StructureCache>();
    ElectrothermalAssembler plain(f.mesh,f.doping,g,heat,f.mobility),cached(f.mesh,f.doping,g,heat,f.mobility);
    cached.setStructureCache(cache);
    ElectrothermalBoundary bc;
    VectorXd x(24);for(int i=0;i<6;++i){x[4*i]=.48;x[4*i+1]=0.;x[4*i+2]=0.;x[4*i+3]=300.;}
    const auto check=[&](){
        const auto a=plain.assemble(x,bc),b=cached.assemble(x,bc);
        CHECK((a.residual.array()==b.residual.array()).all());
        CHECK((Eigen::MatrixXd(a.jacobian).array()==Eigen::MatrixXd(b.jacobian).array()).all());
        CHECK((a.electronOutflow_A_per_m.array()==b.electronOutflow_A_per_m.array()).all());
        CHECK((a.holeOutflow_A_per_m.array()==b.holeOutflow_A_per_m.array()).all());
        CHECK(a.latticeSource_W_per_m==b.latticeSource_W_per_m);
        CHECK(a.boundaryHeat_W_per_m==b.boundaryHeat_W_per_m);
        const auto count=cache->coupled->hits;
        ElectrothermalCostScope cost("heat");
        const auto residual=cached.assemble(x,bc,{},{},false);
        CHECK(residual.jacobian.rows()==0);CHECK((residual.residual.array()==b.residual.array()).all());
        CHECK(cache->coupled->hits==count);
        CHECK(electrothermalCostProfile.calls[ElectrothermalCostProfile::HeatTotal]==1);
        CHECK(electrothermalCostProfile.calls[ElectrothermalCostProfile::HeatMatrixFill]>0);
        CHECK(electrothermalCostProfile.calls[ElectrothermalCostProfile::ScreeningRoot]==0);
        return b.jacobian;
    };
    const auto first=check();const Eigen::MatrixXd retained=first;
    const auto nnz=first.nonZeros();
    for(Real temperature:{401.,299.,514.,300.}){
        for(int i=0;i<6;++i){x[4*i]=.48+.012*i;x[4*i+1]=.003*i;x[4*i+2]=.96-.002*i;x[4*i+3]=temperature+3.*i;}
        CHECK(check().nonZeros()==nnz);
    }
    CHECK(cache->coupled->builds==1);CHECK(cache->heat->builds==1);
    CHECK((Eigen::MatrixXd(first).array()==retained.array()).all());
    bc.neutralContactBias_V={{0,0.}};check();CHECK(cache->coupled->builds==2);
    bc.holeRecombination={{0,{1.93e4,1e-7}}};check();CHECK(cache->coupled->builds==3);
    bc.temperature_K={{4,350.}};check();CHECK(cache->coupled->builds==4);
    bc.temperature_K[4]=410.;check();CHECK(cache->coupled->builds==4);
    // A new point assembler may share structure, but never old matrix values.
    ElectrothermalAssembler next(f.mesh,f.doping,g,heat,f.mobility);next.setStructureCache(cache);
    const auto a=next.assemble(x,bc);CHECK(cache->coupled->builds==4);
    CHECK((a.jacobian-check()).norm()==0.);
    g.poissonEdge_F_per_m[0]*=1.1;
    ElectrothermalAssembler changed(f.mesh,f.doping,g,heat,f.mobility),fresh(f.mesh,f.doping,g,heat,f.mobility);
    changed.setStructureCache(cache);
    CHECK((changed.assemble(x,bc).jacobian-fresh.assemble(x,bc).jacobian).norm()==0.);
    CHECK(cache->coupled->builds==5);
    cached.setStructureCache(nullptr);CHECK((cached.assemble(x,bc).jacobian-plain.assemble(x,bc).jacobian).norm()==0.);
}

TEST_CASE("Split IAL retains generalized SRH and density-enhanced Auger", "[ialmob][split][recombination]") {
    Fixture f;
    const Real vt=constants::Vt_300;
    for(bool generation:{false,true})for(bool classical:{false,true})for(const auto* volume:{"legacy_node","material_local_mixed_voronoi"}) {
        RecombinationModelConfig rc;rc.mechanisms={"srh","auger"};rc.activeMaterials={"Si"};
        rc.augerDensityDependence={true,3.46667,8.25688,1e24,1e24};
        rc.volumePolicy=volume;rc.augerWithGeneration=generation;rc.augerExcessProduct=classical?"classical_np":"generalized_fermi";
        CoupledDDAssembler plain(f.mesh,f.materials,f.doping,vt,f.mobility,rc);
        CoupledDDAssembler split(f.mesh,f.materials,f.doping,vt,f.mobility,rc);split.enableSplitDDState(true);
        CoupledDDState s{VectorXd::Constant(6,.48),VectorXd::Constant(6,.01),VectorXd::Constant(6,.011)};
        s.psi(1)+=.002;s.phin(2)+=.0001;s.phip(3)-=.0002;
        auto x=plain.pack(s);auto a=plain.carrierContinuityTermDiagnostics(x,{}),b=split.carrierContinuityTermDiagnostics(x,{});
        for(int i=0;i<4;++i) {
            CAPTURE(generation,classical,i);
            CHECK(b[i].electronRecombination==Catch::Approx(a[i].electronRecombination).epsilon(2e-12).margin(1e-60));
            CHECK(b[i].electronFlux==Catch::Approx(a[i].electronFlux).epsilon(2e-12).margin(1e-60));
        }
        REQUIRE(split.assembleJacobian(x,{}).norm()>0.);
    }
}
