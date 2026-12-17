#include "vela/io/StateArchive.h"
#include "vela/io/ExtendedPopulationArchive.h"
#include <cmath>
#include "vela/io/DDSolutionState.h"
#include "vela/io/StateIdentity.h"
#include "vela/io/ElectrothermalState.h"
#include "vela/io/DDSolutionCsv.h"
#include "vela/numerics/SplitDDState.h"
#include "vela/solver/experimental/PopulationCheckpoint.h"
#include <catch2/catch_test_macros.hpp>
#include <bit>
#include <chrono>
#include <fstream>
#include <iterator>
#include <limits>

TEST_CASE("Thermal record keeps temperature and independent QF increments across archive references", "[state_archive]") {
    const auto root=std::filesystem::temp_directory_path()/
        ("vela_thermal_record_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::filesystem::create_directory(root);
    struct Cleanup {std::filesystem::path p;~Cleanup(){std::error_code e;std::filesystem::remove_all(p,e);}} cleanup{root};
    const nlohmann::json record={{"potential_origin_V",28.},
        {"state_interleaved",{.125,28.,0.,327.25}},
        {"referenced_state_interleaved",{.125,1e-18,-0.,327.25}},
        {"electron_qf_reference_V",{28.}},{"hole_qf_reference_V",{0.}},
        {"temperature_K",{327.25}},{"newton_updates",7}};
    const std::string sha(64,'a');
    const nlohmann::json meta={{"mode","electrothermal"},{"mesh_sha256",sha},{"potential_origin_V",28.}};
    const auto path=root/"output.json";
    const auto packed=vela::packElectrothermalRecord(path,record,meta);
    REQUIRE_FALSE(packed.contains("state_interleaved"));
    REQUIRE_FALSE(packed.contains("temperature_K"));
    const auto restored=vela::unpackElectrothermalRecord(path,packed,1,sha,28.);
    REQUIRE(restored==record);
    REQUIRE(std::bit_cast<std::uint64_t>(restored.at("referenced_state_interleaved")[2].get<double>())==
            std::bit_cast<std::uint64_t>(-0.));
    REQUIRE_THROWS(vela::packElectrothermalRecord(path,record,meta));
    REQUIRE_THROWS(vela::unpackElectrothermalRecord(path,packed,1,std::string(64,'b'),28.));
    REQUIRE_THROWS(vela::unpackElectrothermalRecord(path,packed,1,sha,0.));
    REQUIRE_THROWS(vela::unpackElectrothermalRecord(path,record,1,sha,28.));
    auto corrupt=packed;corrupt["state_archive"]["sha256"]=std::string(64,'0');
    REQUIRE_THROWS(vela::unpackElectrothermalRecord(path,corrupt,1,sha,28.));
}

namespace {
struct Workspace {
    std::filesystem::path root = std::filesystem::temp_directory_path() /
        ("vela_state_contract_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Workspace() { std::filesystem::create_directory(root); }
    ~Workspace() { std::error_code ec; std::filesystem::remove_all(root, ec); }
};
vela::StateArchive example(bool thermal = false) {
    vela::StateArchive s;
    s.nodeCount = 3;
    s.metadata = {{"mode", thermal ? "electrothermal" : "dd"}, {"mesh_sha256", std::string(64, 'a')},
                  {"potential_origin_V", 28.}, {"bias_V", 40.}};
    s.fields = {{"psi", {0., 0.25, -0.5}}, {"phin", {28., 28., 28.}},
        {"phip", {0., -0., 1e-200}}, {"electrons_m3", {1e26, 1e12, 0.}},
        {"holes_m3", {1e-120, 1e23, 1e-30}},
        {"electron_qf_increment_V", {1e-18, -1e-18, 0.}},
        {"electron_qf_reference_V", {28., 28., 28.}},
        {"hole_qf_increment_V", {0., -0., 1e-200}},
        {"hole_qf_reference_V", {0., 0., 0.}}};
    if (thermal) s.fields["temperature_K"] = {300., 327.25, 401.5};
    return s;
}
void equalBits(const vela::StateArchive& a, const vela::StateArchive& b) {
    REQUIRE(a.metadata == b.metadata);
    REQUIRE(a.nodeCount == b.nodeCount);
    REQUIRE(a.fields.size() == b.fields.size());
    for (const auto& [name, values] : a.fields)
        for (std::size_t i = 0; i < values.size(); ++i)
            REQUIRE(std::bit_cast<std::uint64_t>(values[i]) == std::bit_cast<std::uint64_t>(b.fields.at(name)[i]));
}
}

TEST_CASE("HDF5 state retains split QF low bits and temperature", "[state_archive]") {
    Workspace w;
    for (bool thermal : {false, true}) {
        auto s = example(thermal);
        s.fields["electron_quantum_potential_V"] = {0.01, -0.05, 0.};
        vela::writeStateArchive(w.root/"state.h5", s);
        equalBits(s, vela::readStateArchive(w.root/"state.h5", 3, std::string(64, 'a')));
    }
}
TEST_CASE("HDF5 state binds node layout to mesh identity", "[state_archive]") {
    Workspace w;
    vela::writeStateArchive(w.root/"state.h5", example());
    REQUIRE_THROWS(vela::readStateArchive(w.root/"state.h5", 4, std::string(64, 'a')));
    REQUIRE_THROWS(vela::readStateArchive(w.root/"state.h5", 3, std::string(64, 'b')));
    REQUIRE_THROWS(vela::readStateArchive(w.root/"state.h5", 3, ""));
    REQUIRE_THROWS(vela::writeStateArchive(w.root/"state.csv", example()));
}
TEST_CASE("Invalid HDF5 replacement preserves accepted checkpoint", "[state_archive]") {
    Workspace w;
    const auto s = example(true);
    const auto path = w.root/"state.h5";
    vela::writeStateArchive(path, s);
    auto invalid = s;
    invalid.fields.erase("temperature_K");
    REQUIRE_THROWS(vela::writeStateArchive(path, invalid));
    equalBits(s, vela::readStateArchive(path, 3, std::string(64, 'a')));
    invalid = s;
    invalid.fields["psi"][1] = std::numeric_limits<double>::infinity();
    REQUIRE_THROWS(vela::writeStateArchive(path, invalid));
    invalid = s;
    invalid.fields["electron_qf_reference_V"][0] = 0.;
    REQUIRE_THROWS(vela::writeStateArchive(path, invalid));
    equalBits(s, vela::readStateArchive(path, 3, std::string(64, 'a')));
    REQUIRE(std::distance(std::filesystem::directory_iterator(w.root), std::filesystem::directory_iterator{}) == 1);
}
TEST_CASE("Failed HDF5 commit cleans temporary and keeps destination", "[state_archive]") {
    Workspace w;
    const auto target = w.root/"blocked.h5";
    std::filesystem::create_directory(target);
    std::ofstream(target/"marker") << "preserved";
    REQUIRE_THROWS(vela::writeStateArchive(target, example()));
    REQUIRE(std::filesystem::exists(target/"marker"));
    REQUIRE(std::distance(std::filesystem::directory_iterator(w.root), std::filesystem::directory_iterator{}) == 1);
}

TEST_CASE("DD archive preserves solver state without legacy serialization", "[state_archive]") {
    auto source = example();
    source.fields["electron_quantum_potential_V"] = {0.01, -0.05, 0.};
    const auto solution = vela::restoreDDSolution(source);
    equalBits(source, vela::archiveDDSolution(solution, source.metadata));
    auto tiny = solution;
    tiny.phip(0) = std::numeric_limits<double>::denorm_min();
    tiny.phipIncrement(0) = tiny.phip(0);
    REQUIRE(vela::archiveDDSolution(tiny, source.metadata).fields.at("phip")[0] == 0.);
    auto partial = solution;
    partial.holeQfReference.resize(1);
    REQUIRE_THROWS(vela::archiveDDSolution(partial, source.metadata));
}

TEST_CASE("DD HDF5 checkpoint retains all normalized blocks and sub-ULP tails", "[state_archive][split_dd]") {
    Workspace w;
    auto source = example();
    auto solution = vela::restoreDDSolution(source);
    solution.packedPotentialScale_V = .03125;
    solution.packedMeshFingerprint = "test-split-mesh";
    solution.packedState = vela::VectorXd::Constant(9, 1e-18);
    solution.packedState.head(3).setConstant(8.);
    solution.packedLow = vela::VectorXd::Constant(9, 1e-30);
    solution.packedLow(0) = std::numeric_limits<double>::denorm_min();
    for (int i=0; i<3; ++i) {
        solution.psi(i) = solution.splitPotentialAt(0,i);
        solution.phin(i) = solution.splitPotentialAt(1,i);
        solution.phip(i) = solution.splitPotentialAt(2,i);
        solution.phinIncrement(i) = static_cast<double>((vela::split_dd::Wide(solution.packedState(3+i)) +
            vela::split_dd::Wide(solution.packedLow(3+i))) * vela::split_dd::Wide(solution.packedPotentialScale_V));
        solution.phipIncrement(i) = static_cast<double>((vela::split_dd::Wide(solution.packedState(6+i)) +
            vela::split_dd::Wide(solution.packedLow(6+i))) * vela::split_dd::Wide(solution.packedPotentialScale_V));
    }
    REQUIRE(solution.hasConsistentSplitPackedState());
    const auto state = vela::archiveDDSolution(solution, source.metadata);
    vela::writeStateArchive(w.root/"split.h5", state);
    const auto restored = vela::restoreDDSolution(vela::readStateArchive(w.root/"split.h5",3,std::string(64,'a')));
    REQUIRE(restored.hasConsistentSplitPackedState());
    REQUIRE(restored.packedMeshFingerprint == solution.packedMeshFingerprint);
    REQUIRE(restored.packedPotentialScale_V == solution.packedPotentialScale_V);
    for (int i=0;i<9;++i) {
        REQUIRE(std::bit_cast<std::uint64_t>(restored.packedState(i)) == std::bit_cast<std::uint64_t>(solution.packedState(i)));
        REQUIRE(std::bit_cast<std::uint64_t>(restored.packedLow(i)) == std::bit_cast<std::uint64_t>(solution.packedLow(i)));
    }
    for (int i=0;i<3;++i)
        REQUIRE(restored.holeMinusElectronQuasiFermiAt(i) == solution.holeMinusElectronQuasiFermiAt(i));
    // Cross the explicit historical CSV importer as well as the production HDF5 adapter.
    vela::writeDDSolutionStateCsv(w.root/"legacy.csv",solution);
    const auto imported=vela::readDDSolutionStateCsv(w.root/"legacy.csv",3);
    equalBits(state,vela::archiveDDSolution(imported,source.metadata));
    auto stale=solution;stale.psi(0)+=1e-6;
    REQUIRE_THROWS(vela::archiveDDSolution(stale,source.metadata));
    auto bad=state;bad.fields.erase("packed_psi_low");
    REQUIRE_THROWS(vela::writeStateArchive(w.root/"split.h5",bad));
    bad=state;bad.metadata.erase("split_mesh_fingerprint");
    REQUIRE_THROWS(vela::validateStateArchive(bad));
    bad=state;bad.fields.at("packed_psi")[0]+=1.;
    REQUIRE_THROWS(vela::readStateArchive(w.root/"split.h5",3,std::string(64,'b')));
    REQUIRE_THROWS(vela::validateStateArchive(bad));
    equalBits(state,vela::readStateArchive(w.root/"split.h5",3,std::string(64,'a')));
}

TEST_CASE("State SHA256 matches known empty and multiblock vectors", "[state_archive]") {
    REQUIRE(vela::stateSha256("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    REQUIRE(vela::stateSha256("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    REQUIRE(vela::stateSha256(std::string(1000000,'a')) == "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");
}

TEST_CASE("Private population checkpoint preserves internal bits and rejects stale bindings", "[state_archive][population_checkpoint]") {
    Workspace w;
    const vela::UnitScalingConfig scaling{vela::UnitScalingMode::UnitScaling};
    auto solution=vela::restoreDDSolution(example(),scaling);
    // Find an actual internal -> SI -> internal non-involution, not a tolerance assertion.
    double lossy=1.2345678901234567;
    const auto units=scaling.unitSystem();
    for(int i=0;i<10000 && units.m3ToInternalConcentration(units.internalConcentrationToM3(lossy))==lossy;++i)
        lossy=std::nextafter(lossy,2.);
    REQUIRE(units.m3ToInternalConcentration(units.internalConcentrationToM3(lossy))!=lossy);
    solution.n<<lossy,std::numeric_limits<double>::denorm_min(),-0.;
    solution.p<<std::nextafter(lossy,2.),1e-200,1e100;
    const auto archive=vela::archiveDDSolution(solution,example().metadata,scaling);
    const auto sidecar=vela::experimental::populationCheckpoint(solution,archive,scaling);
    vela::writeStateArchive(w.root/"physical.h5",archive);
    const auto disk=vela::readStateArchive(w.root/"physical.h5",3,std::string(64,'a'));
    // JSON text and HDF5 transport both participate in this check.
    const auto parsed=nlohmann::json::parse(sidecar.dump());
    const auto restored=vela::experimental::restorePopulationCheckpoint(disk,parsed,scaling);
    for(int i=0;i<3;++i) {
        REQUIRE(std::bit_cast<std::uint64_t>(solution.n[i])==std::bit_cast<std::uint64_t>(restored.n[i]));
        REQUIRE(std::bit_cast<std::uint64_t>(solution.p[i])==std::bit_cast<std::uint64_t>(restored.p[i]));
    }
    REQUIRE(vela::restoreDDSolution(disk,scaling).n[0]!=solution.n[0]);
    REQUIRE_THROWS(vela::experimental::restorePopulationCheckpoint(disk,parsed));
    auto changed=disk;changed.metadata["bias_V"]=41.;
    REQUIRE_THROWS(vela::experimental::restorePopulationCheckpoint(changed,parsed,scaling));
    changed=disk;changed.fields.at("psi")[0]=.1;
    REQUIRE_THROWS(vela::experimental::restorePopulationCheckpoint(changed,parsed,scaling));
    auto invalid=parsed;invalid["electrons_bits"][0]="0000000000000000";
    REQUIRE_THROWS(vela::experimental::restorePopulationCheckpoint(disk,invalid,scaling));
    // Even a recomputed payload digest cannot bind incompatible SI populations.
    invalid.erase("payload_sha256");invalid["payload_sha256"]=vela::stateSha256(invalid.dump());
    REQUIRE_THROWS(vela::experimental::restorePopulationCheckpoint(disk,invalid,scaling));
    auto stale=solution;stale.psi[0]=.1;
    REQUIRE_THROWS(vela::experimental::populationCheckpoint(stale,disk,scaling));
    stale=solution;stale.p[0]=std::numeric_limits<double>::infinity();
    REQUIRE_THROWS(vela::experimental::populationCheckpoint(stale,disk,scaling));
}
TEST_CASE("State mesh identity distinguishes equal sized meshes and units", "[state_archive]") {
    vela::DeviceMesh a,b;
    a.addNode({0,0.,0.});a.addNode({1,1.,0.});
    b.addNode({0,1.,0.});b.addNode({1,0.,0.});
    REQUIRE(vela::stateMeshIdentity(a) != vela::stateMeshIdentity(b));
    REQUIRE(vela::stateMeshIdentity(a) != vela::stateMeshIdentity(a, vela::UnitScalingConfig{vela::UnitScalingMode::UnitScaling}));
    REQUIRE(vela::stateMeshIdentity(a) == vela::stateMeshIdentity(a));
    REQUIRE_THROWS(vela::stateMeshIdentity(a, 0.));
    REQUIRE_THROWS(vela::stateMeshIdentity(a, std::numeric_limits<double>::infinity()));
}
TEST_CASE("State provenance detects changed model bytes at the same path", "[state_archive]") {
    Workspace w;
    std::ofstream(w.root/"material.json") << "first";
    const nlohmann::json config={{"materials_file","material.json"},
        {"output_state_file","not_created.h5"},{"sweep",{{"initial_state_file","not_loaded.h5"}}}};
    const auto before=vela::stateInputProvenance(config,w.root);
    std::ofstream(w.root/"material.json") << "second";
    const auto after=vela::stateInputProvenance(config,w.root);
    REQUIRE(before.size()==1);
    REQUIRE(before.at("materials_file")!=after.at("materials_file"));
    REQUIRE_THROWS(vela::stateInputProvenance(config,w.root/"missing"));
}

TEST_CASE("Population restart keeps physical carrier bits without QF packed authority", "[state_archive][population_core]") {
    using namespace vela;
    DDSolution s;s.stateVariables="potential_density";
    s.psi=VectorXd::Zero(3);s.phin=VectorXd::Zero(3);s.phip=VectorXd::Zero(3);
    s.n.resize(3);s.p.resize(3);s.n<<1e20,1e-300,0.;s.p<<1e-200,2e23,0.;
    auto metadata=example().metadata;
    const auto archive=archiveDDSolution(s,metadata);
    REQUIRE(archive.metadata.at("state_variables")=="potential_density");
    const auto out=restoreDDSolution(archive);
    REQUIRE(out.stateVariables=="potential_density");
    for(int i=0;i<3;++i){
        REQUIRE(std::bit_cast<std::uint64_t>(out.n[i])==std::bit_cast<std::uint64_t>(s.n[i]));
        REQUIRE(std::bit_cast<std::uint64_t>(out.p[i])==std::bit_cast<std::uint64_t>(s.p[i]));
    }
    s.packedState=VectorXd::Zero(9);
    REQUIRE_THROWS_AS(archiveDDSolution(s,metadata),std::invalid_argument);
}

TEST_CASE("Population archive preserves internal carrier bits across SI transport and validates authority", "[state_archive][population_core]") {
    using namespace vela;Workspace w;DDSolution s;s.stateVariables="potential_density";
    s.psi=VectorXd::Zero(3);s.phin=s.psi;s.phip=s.psi;s.n.resize(3);s.p.resize(3);
    UnitScalingConfig scaling;scaling.physicalUnitSystem=PhysicalUnitSystem::tcadInternal();
    const auto units=scaling.unitSystem();double value=1.2345678901234567;
    for(int i=0;i<10000 && units.m3ToInternalConcentration(units.internalConcentrationToM3(value))==value;++i)value=std::nextafter(value,2.);
    REQUIRE(units.m3ToInternalConcentration(units.internalConcentrationToM3(value))!=value);
    s.n<<value,std::numeric_limits<double>::denorm_min(),0.;s.p<<1e-200,1e20,0.;
    auto a=archiveDDSolution(s,example().metadata,scaling);writeStateArchive(w.root/"population.h5",a);
    const auto disk=readStateArchive(w.root/"population.h5",3,std::string(64,'a'));
    const auto restored=restoreDDSolution(disk,scaling);REQUIRE(restored.populationRestoreMode=="exact_internal");
    for(int i=0;i<3;++i){REQUIRE(std::bit_cast<std::uint64_t>(restored.n[i])==std::bit_cast<std::uint64_t>(s.n[i]));REQUIRE(std::bit_cast<std::uint64_t>(restored.p[i])==std::bit_cast<std::uint64_t>(s.p[i]));}
    const auto si=restoreDDSolution(disk);REQUIRE(si.populationRestoreMode=="converted_units");REQUIRE(si.n[0]==units.internalConcentrationToM3(s.n[0]));
    auto bad=a;bad.fields.at("population_electrons_internal")[0]=0.;REQUIRE_THROWS(validateStateArchive(bad));
    bad=a;bad.fields.erase("population_holes_internal");REQUIRE_THROWS(validateStateArchive(bad));
    bad=a;bad.metadata["state_variables"]="potential_quasi_fermi";REQUIRE_THROWS(validateStateArchive(bad));
    auto legacy=a;legacy.fields.erase("population_electrons_internal");legacy.fields.erase("population_holes_internal");legacy.metadata.erase("population_coordinate_schema");legacy.metadata.erase("population_concentration_m3_per_internal");
    const auto old=restoreDDSolution(legacy,scaling);REQUIRE(old.populationRestoreMode=="legacy_si");REQUIRE(old.n[0]!=s.n[0]);
}

TEST_CASE("Population potential archive retains nonzero normalized bits and validates its reference", "[state_archive][population_core]") {
    using namespace vela;Workspace w;DDSolution s;s.stateVariables="potential_density";
    s.populationPotentialScale_V=.025851999786435535;
    s.populationPsi.resize(3);s.populationPsi<<21.200072448909626,-17.200072448909626,0.;
    s.psi=s.populationPsi*s.populationPotentialScale_V;
    REQUIRE(s.psi[0]/s.populationPotentialScale_V!=s.populationPsi[0]);
    s.phin=VectorXd::Zero(3);s.phip=s.phin;s.n=VectorXd::Ones(3);s.p=s.n;
    REQUIRE(s.hasConsistentPopulationPotential());
    auto a=archiveDDSolution(s,example().metadata);
    writeStateArchive(w.root/"potential.h5",a);
    auto out=restoreDDSolution(readStateArchive(w.root/"potential.h5",3,std::string(64,'a')));
    REQUIRE(out.hasConsistentPopulationPotential());
    REQUIRE(out.populationPotentialScale_V==s.populationPotentialScale_V);
    for(int i=0;i<3;++i)REQUIRE(std::bit_cast<std::uint64_t>(out.populationPsi[i])==std::bit_cast<std::uint64_t>(s.populationPsi[i]));
    for(const char* key:{"population_potential_schema","population_potential_scale_V","population_potential_origin_V","population_potential_unit"}) {
        auto bad=a;bad.metadata.erase(key);REQUIRE_THROWS(validateStateArchive(bad));
    }
    auto bad=a;bad.metadata["potential_origin_V"]=1.;REQUIRE_THROWS(validateStateArchive(bad));
    bad=a;bad.metadata["population_potential_unit"]="mV";REQUIRE_THROWS(validateStateArchive(bad));
    bad=a;bad.metadata["population_potential_scale_V"]=0.;REQUIRE_THROWS(validateStateArchive(bad));
    bad=a;bad.fields["population_psi_normalized"][0]+=1.;REQUIRE_THROWS(validateStateArchive(bad));
    auto shifted=example().metadata;shifted["potential_origin_V"]=out.populationPotentialOrigin_V.value()+1.;
    REQUIRE_THROWS(archiveDDSolution(out,shifted));
    s.psi[0]+=1.;REQUIRE_FALSE(s.hasConsistentPopulationPotential());REQUIRE_THROWS(archiveDDSolution(s,example().metadata));
}

TEST_CASE("Normalized population checkpoint retains exact high and low coordinates", "[state_archive][population]") {
    using namespace vela;
    Workspace w;
    DDSolution s;
    s.stateVariables = "potential_density";
    s.populationPotentialScale_V = .025851999786435535;
    s.populationPsi.resize(3);
    s.populationPsi << 21.200072448909626, -17., 0.;
    s.psi = s.populationPsi * s.populationPotentialScale_V;
    s.phin = s.phip = VectorXd::Zero(3);
    s.n.resize(3);
    s.p.resize(3);
    s.n << 1e19, 1e-12, 0.;
    s.p << 1e-12, 1e19, 0.;
    VectorXd low(9);
    low << 1e-16, -std::numeric_limits<double>::denorm_min(), 0.,
           -1., 1e-30, 0., -1e-30, 1., 0.;
    UnitScalingConfig scaling;
    scaling.physicalUnitSystem = PhysicalUnitSystem::tcadInternal();
    auto a = archiveNormalizedPopulationCheckpoint(s, low, example().metadata, scaling);
    writeStateArchive(w.root/"normalized.h5", a);
    const auto disk = readStateArchive(w.root/"normalized.h5", 3, std::string(64, 'a'));
    const auto out = restoreNormalizedPopulationCheckpoint(disk, scaling);
    REQUIRE(out.solution.populationPsi == s.populationPsi);
    REQUIRE(out.solution.n == s.n);
    REQUIRE(out.solution.p == s.p);
    REQUIRE(out.low == low);
    REQUIRE(out.solution.populationLow.size() == 0);
    const auto next = archiveNormalizedPopulationCheckpoint(out.solution, out.low, disk.metadata, scaling);
    REQUIRE(next.metadata.at("authoritative_fields") == disk.metadata.at("authoritative_fields"));
    REQUIRE(restoreNormalizedPopulationCheckpoint(next, scaling).low == low);
    REQUIRE_THROWS(restoreDDSolution(disk, scaling));
    REQUIRE_THROWS(restoreNormalizedPopulationCheckpoint(disk));
    REQUIRE_THROWS(restoreNormalizedPopulationCheckpoint(archiveDDSolution(s, example().metadata, scaling), scaling));
    REQUIRE_THROWS(archiveNormalizedPopulationCheckpoint(s, low.head(8), example().metadata, scaling));
    for (const char* field : {"population_psi_low_normalized", "population_electrons_low_internal",
                              "population_holes_low_internal"}) {
        auto bad = a;
        bad.fields.erase(field);
        REQUIRE_THROWS(validateStateArchive(bad));
    }
    auto bad = a;
    bad.fields["population_psi_low_V"] = {0., 0., 0.};
    REQUIRE_THROWS(validateStateArchive(bad));
    bad = a;
    bad.metadata["normalized_population_low_schema"] = "invalid";
    REQUIRE_THROWS(validateStateArchive(bad));
    bad = a;
    bad.metadata.erase("authoritative_fields");
    REQUIRE_THROWS(validateStateArchive(bad));
    low[5] = 1e-30;
    REQUIRE_THROWS(archiveNormalizedPopulationCheckpoint(s, low, example().metadata, scaling));
    low[5] = 0.;
    low[0] = 1.;
    REQUIRE_THROWS(archiveNormalizedPopulationCheckpoint(s, low, example().metadata, scaling));
}

TEST_CASE("Compensated population HDF5 restart preserves all low components", "[state_archive][population]") {
    Workspace workspace;
    const auto original = example();
    vela::DDSolution solution;
    solution.stateVariables = "potential_density";
    solution.phin = solution.phip = vela::VectorXd::Zero(3);
    solution.psi.resize(3);
    solution.n.resize(3);
    solution.p.resize(3);
    solution.psi << 1., -1., 0.5;
    solution.n << 1e16, 2e16, 0.;
    solution.p << 2e16, 3e16, 0.;
    solution.populationLow.resize(9);
    solution.populationLow << 1e-30, -1e-30, 1e-30, 1e-12, -1e-12, 0., -1e-12, 1e-12, 0.;
    const auto path = workspace.root/"compensated.h5";
    vela::writeStateArchive(path,vela::archiveDDSolution(solution,original.metadata));
    auto archive = vela::readStateArchive(path,3,std::string(64,'a'));
    const auto restored = vela::restoreDDSolution(archive);
    REQUIRE(restored.psi == solution.psi);
    REQUIRE(restored.n == solution.n);
    REQUIRE(restored.p == solution.p);
    REQUIRE(restored.populationLow == solution.populationLow);
    auto invalid = archive;
    invalid.fields.at("population_holes_low_internal")[2] = 1e-12;
    REQUIRE_THROWS(vela::writeStateArchive(workspace.root/"invalid-compensated.h5", invalid));
    archive.fields.erase("population_holes_low_internal");
    REQUIRE_THROWS(vela::restoreDDSolution(archive));
}

TEST_CASE("Extended population archive preserves low bits and rejects incompatible identity",
          "[state_archive][extended80]") {
    if (std::numeric_limits<long double>::digits != 64 ||
        std::numeric_limits<long double>::max_exponent != 16384) {
        SKIP("80-bit long double is unavailable");
    }
    const auto low = std::ldexp(1.0L, -60);
    const auto tiny = std::numeric_limits<long double>::denorm_min();
    const auto largest = std::numeric_limits<long double>::max();
    Workspace working;
    const auto path = working.root / "extended.h5";
    const auto legacy = working.root / "legacy.h5";
    const vela::ExtendedPopulationArchiveIdentity identity{
        std::string(64, 'a'), std::string(64, 'b'), vela::ExtendedPopulationArchiveRole::Accepted};
    vela::ExtendedPopulationState input;
    input.coordinates.resize(9);
    input.coordinates << 1.0L + low, -0.0L, -largest,
                         1.0L - low, tiny, largest,
                         1.0L, 0.0L, std::numeric_limits<long double>::min();
    input.potentialScale_V = 1.0L + low;
    input.potentialOrigin_V = -low;
    input.concentrationScale_m3 = 1.0L - low;
    input.deviceBias_V = 1.0L + low;
    input.supplyBias_V = 1.0L + 2 * low;
    input.drainCurrent_A_per_um = -tiny;
    vela::writeExtendedPopulationArchive(path, input, identity);
    CHECK(std::distance(std::filesystem::directory_iterator(working.root),
                        std::filesystem::directory_iterator()) == 1);
    const auto result = vela::readExtendedPopulationArchive(path, 3, identity);
    REQUIRE(result.coordinates == input.coordinates);
    CHECK(std::signbit(result.coordinates[1]));
    CHECK_FALSE(std::signbit(result.coordinates[7]));
    CHECK(result.potentialScale_V == input.potentialScale_V);
    CHECK(result.potentialOrigin_V == input.potentialOrigin_V);
    CHECK(result.concentrationScale_m3 == input.concentrationScale_m3);
    CHECK(result.deviceBias_V == input.deviceBias_V);
    CHECK(result.supplyBias_V == input.supplyBias_V);
    CHECK(result.drainCurrent_A_per_um == input.drainCurrent_A_per_um);
    const auto metalPath = working.root / "extended-metal.h5";
    auto metal = input;
    metal.metalFermiDrop_V.resize(3);
    metal.metalFermiDrop_V << -tiny, low * (1.L + low), -0.L;
    vela::writeExtendedPopulationArchive(metalPath, metal, identity);
    const auto recoveredMetal = vela::readExtendedPopulationArchive(metalPath, 3, identity, 3);
    CHECK(recoveredMetal.coordinates == input.coordinates);
    CHECK(recoveredMetal.metalFermiDrop_V == metal.metalFermiDrop_V);
    CHECK(std::signbit(recoveredMetal.metalFermiDrop_V[2]));
    CHECK_THROWS(vela::readExtendedPopulationArchive(metalPath, 3, identity));
    CHECK_THROWS(vela::readExtendedPopulationArchive(metalPath, 3, identity, 2));
    CHECK_THROWS(vela::readExtendedPopulationArchive(path, 3, identity, 3));
    const auto quantumPath = working.root / "extended-quantum.h5";
    auto quantum = metal;
    quantum.quantumPotential_V.resize(6);
    quantum.quantumPotential_V << .05L, -low, 0.L, -.03L, tiny, -0.L;
    vela::writeExtendedPopulationArchive(quantumPath, quantum, identity);
    const auto recoveredQuantum = vela::readExtendedPopulationArchive(quantumPath, 3, identity, 3, true);
    CHECK(recoveredQuantum.coordinates == quantum.coordinates);
    CHECK(recoveredQuantum.metalFermiDrop_V == quantum.metalFermiDrop_V);
    CHECK(recoveredQuantum.quantumPotential_V == quantum.quantumPotential_V);
    CHECK(std::signbit(recoveredQuantum.quantumPotential_V[5]));
    CHECK_THROWS(vela::readExtendedPopulationArchive(quantumPath, 3, identity, 3));
    CHECK_THROWS(vela::readExtendedPopulationArchive(quantumPath, 3, identity, 0, true));
    CHECK_THROWS(vela::readExtendedPopulationArchive(metalPath, 3, identity, 3, true));
    CHECK_THROWS(vela::readExtendedPopulationArchive(path, 2, identity));
    auto mismatched = identity;
    mismatched.meshSha256 = std::string(64, 'c');
    CHECK_THROWS(vela::readExtendedPopulationArchive(path, 3, mismatched));
    mismatched = identity;
    mismatched.inputSha256 = std::string(64, 'c');
    CHECK_THROWS(vela::readExtendedPopulationArchive(path, 3, mismatched));
    mismatched = identity;
    mismatched.role = vela::ExtendedPopulationArchiveRole::Diagnostic;
    CHECK_THROWS(vela::readExtendedPopulationArchive(path, 3, mismatched));
    CHECK_THROWS(vela::readStateArchive(path, 3, identity.meshSha256));
    vela::writeStateArchive(legacy, example());
    CHECK_THROWS(vela::readExtendedPopulationArchive(legacy, 3, identity));
    input.coordinates[3] = -1;
    CHECK_THROWS(vela::writeExtendedPopulationArchive(path, input, identity));
    CHECK(vela::readExtendedPopulationArchive(path, 3, identity).coordinates == result.coordinates);
}
