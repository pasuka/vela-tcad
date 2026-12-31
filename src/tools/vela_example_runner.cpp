#include "vela/io/CsvUtils.h"
#include "vela/equation/DrivingFields.h"
#include "vela/equation/TransportMobility.h"
#include "vela/equation/NodeBandData.h"
#ifdef VELA_ARITHMETIC_EXTENDED80
#include "vela/equation/ChargeAssembly.h"
#include "vela/equation/ElementAvalanche.h"
#endif
#include "vela/equation/BVProcessProbe.h"
#include "vela/io/DDSolutionCsv.h"
#ifdef VELA_ENABLE_HDF5_STATE
#include "vela/io/DDSolutionState.h"
#include "vela/io/StateIdentity.h"
#endif
#include "vela/io/MeshReader.h"
#include "vela/io/ExtendedPopulationArchive.h"
#include "vela/core/ArithmeticPrecision.h"
#include "vela/core/ArithmeticDecimal.h"
#include "vela/material/SemiconductorArithmetic.h"
#include "vela/solver/ContinuityClosureMetric.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/physics/DopingModel.h"
#include "vela/physics/SlotIALMobility.h"
#include "vela/physics/CarrierStatistics.h"
#include "vela/physics/RecombinationModel.h"
#include "vela/post/ContactCurrent.h"
#include "vela/core/RuntimeLog.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/solver/NewtonSolver.h"
#include "vela/solver/SlotPopulationNumerics.h"
#include "vela/numerics/PopulationStepControl.h"
#include "vela/solver/UpdateDiagnostics.h"
#include "vela/solver/LinearSystemSample.h"
#include "vela/solver/LinearSolveTrace.h"
#include "vela/solver/LinearSolver.h"
#ifdef VELA_ARITHMETIC_EXTENDED80
#include "vela/solver/ExtendedFixedBiasNewton.h"
#include "vela/solver/detail/ExtendedLinearPolicy.h"
#include "vela/equation/ExtendedMetalDevice.h"
#include "vela/solver/PopulationState.h"
#include "vela/equation/ExtendedAveragePoissonGeometry.h"
#include "vela/equation/detail/AssemblyThreadBudget.h"
#include "vela/equation/ExtendedPhuMobPopulation.h"
#include "vela/post/ElectricFieldDiagnostics.h"
#include "vela/simulation/DCSweepStepControl.h"
#include "vela/io/VtuWriter.h"
#include "vela/io/RegionalFields.h"
#include "vela/simulation/CoupledLoadLine.h"
#include "vela/core/ArithmeticStageInput.h"
#endif
#include <chrono>
#include "vela/simulation/ConfigParsing.h"
#include "vela/simulation/DCSweep.h"
#include "vela/simulation/CarrierReducedLoadLine.h"
#include "vela/simulation/ElectrothermalSimulation.h"
#include "vela/simulation/PoissonSimulation.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <memory>
#include <nlohmann/json.hpp>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {

void usage(const char* argv0)
{
    std::cerr << "Usage: " << argv0
              << " --config <simulation.json> [--mesh-report] [--log <auto|off|path>] [--log-profile <minimal|default|debug>]\n"
              << "       " << argv0 << " --arithmetic-capabilities\n"
              << "       " << argv0 << " --check-arithmetic-input <arithmetic_input.json>\n"
              << "       " << argv0 << " --config <private-stage.json> --sample-linear-system <new-dir> <min-rows>\n"
#ifdef VELA_ARITHMETIC_EXTENDED80
              << "       " << argv0 << " --check-extended80-initial-stage <simulation.json>\n"
#endif
              << "       " << argv0 << " --verify-extended80-stage-state  (JSON request on stdin)\n"
              << "       " << argv0 << " --dc-worker  (sequential JSON-lines requests on stdin)\n"
              << "       " << argv0 << " --dc-worker-linear-reuse  (alias; reuse is enabled by default)\n"
              << "       " << argv0 << " --dc-worker-no-linear-reuse  (disable cross-request analysis cache)\n";
}

constexpr std::string_view extendedSlotStageProfile = "slot_population_bvds_v1";
constexpr std::string_view extendedSlotFixedBiasProfile = "slot_population_fixed_bias_v1";
constexpr std::string_view extendedSlotPhuMobProfile = "slot_population_phumob_fixed_bias_v1";
constexpr std::string_view extendedTrenchBvProfile = "trenchgate_nmos_bv_v1";
constexpr std::string_view extendedTrenchBvV2 = "trenchgate_nmos_bv_v2";

constexpr bool isExtendedTrenchProfile(std::string_view profile)
{
    return profile == extendedTrenchBvProfile || profile == extendedTrenchBvV2;
}
constexpr std::string_view extendedStiBvProfile = "sti_population_bv_v1";

nlohmann::json arithmeticCapabilities()
{
    using Format = std::numeric_limits<vela::ArithmeticReal>;
    const bool extended = vela::compiledArithmeticPrecision == vela::ArithmeticPrecision::Extended80;
    nlohmann::json result{{"arithmetic_precision", vela::arithmeticPrecisionName(vela::compiledArithmeticPrecision)},
        {"radix", Format::radix}, {"significand_bits", Format::digits}, {"max_exponent", Format::max_exponent},
        {"scope", extended ? "mixed" : "binary64"}, {"end_to_end_linear_backends", nlohmann::json::array()}};
    if (extended)
        result["regional_qf_mixed"] = {{"source_laws", "extended80"}, {"source_reduction", "extended80"},
                                       {"state", "double"}, {"linear_system", "double"}};
#if defined(VELA_ARITHMETIC_EXTENDED80) && defined(VELA_ENABLE_HDF5_STATE)
    result["scoped_extended80_profiles"][extendedSlotStageProfile] = {
        {"linear_backends", {"sparse_lu"}},
        {"input_consumers", {"mesh", "doping", "materials", "temperature", "contacts", "sweep",
                             "ialmob", "state_archive"}}};
    result["scoped_extended80_profiles"][extendedSlotFixedBiasProfile] =
        result["scoped_extended80_profiles"][extendedSlotStageProfile];
    result["scoped_extended80_profiles"][extendedSlotPhuMobProfile] = {
        {"linear_backends", {"sparse_lu"}},
        {"input_consumers", {"mesh", "doping", "materials", "temperature", "contacts", "sweep",
                             "phumob", "state_archive"}}};
    result["scoped_extended80_profiles"][extendedTrenchBvProfile] = {
        {"linear_backends", {"sparse_lu"}},
        {"input_consumers", {"mesh", "doping", "materials", "temperature", "contacts", "sweep",
                             "phumob", "interface_parallel_hfs", "linked_metal_contacts", "state_archive"}}};
    result["scoped_extended80_profiles"][extendedTrenchBvV2] =
        result["scoped_extended80_profiles"][extendedTrenchBvProfile];
    result["scoped_extended80_profiles"][extendedStiBvProfile] = {
        {"linear_backends", {"sparse_lu"}},
        {"input_consumers", {"mesh", "doping", "materials", "temperature", "contacts", "sweep",
                             "phumob", "ialmob", "interface_hfs", "clipped_avalanche_volumes",
                             "linked_metal_contacts", "finite_metal_layout", "state_archive"}}};
#endif
    return result;
}

#include "ArithmeticInputAudit.inl"

void validateArithmeticPrecision(const nlohmann::json& cfg)
{
    const auto name = cfg.contains("solver")
        ? cfg.at("solver").value("arithmetic_precision", std::string("double"))
        : std::string("double");
    if (vela::arithmeticPrecisionFromString(name) != vela::compiledArithmeticPrecision)
        throw std::invalid_argument("solver.arithmetic_precision=" + name +
            (name == "extended80" ? " requires vela_example_runner_extended80"
                                  : " requires vela_example_runner"));
    if (cfg.contains("solver") && cfg.at("solver").value("require_end_to_end_precision", false))
        throw std::invalid_argument(name != "extended80"
            ? "solver.require_end_to_end_precision requires arithmetic_precision=extended80"
            : "End-to-end extended80 is unavailable: this runner uses mixed precision "
              "with binary64 state, linear solver interfaces and archives");
}

struct RuntimeLogOverrideGuard {
    explicit RuntimeLogOverrideGuard(const vela::RuntimeLogCliOverrides& overrides)
    {
        vela::setRuntimeLogCliOverrides(overrides);
    }
    ~RuntimeLogOverrideGuard()
    {
        vela::clearRuntimeLogCliOverrides();
    }
};

nlohmann::json meshReportJson(const vela::GeometryBuildReport& report)
{
    return {
        {"total_cells", report.totalCells},
        {"degenerate_cells", report.degenerateCells},
        {"negative_cotangent_count", report.negativeCotangentCount},
        {"fallback_count", report.fallbackCount},
        {"edge_aggregation_repair_count", report.edgeAggregationRepairCount},
        {"aggregated_negative_edge_count", report.aggregatedNegativeEdgeCount},
        {"clamped_cotangent_count", report.clampedCotangentCount},
        {"min_angle_degrees", report.minAngleDegrees},
        {"max_angle_degrees", report.maxAngleDegrees},
        {"min_edge_length", report.minEdgeLength},
        {"node_volume_sum", report.nodeVolumeSum},
    };
}

nlohmann::json releaseBVConfigAuditJson(const vela::ReleaseBVConfigAuditMetadata& metadata)
{
    return {
        {"model", metadata.model},
        {"coupling_mode", metadata.couplingMode},
        {"driving_force", metadata.drivingForce},
        {"parameter_set", metadata.parameterSet},
        {"A_scale", metadata.aScale},
        {"B_scale", metadata.bScale},
        {"switchField_V_per_cm", metadata.switchField_V_per_cm},
        {"cutoff_minField_V_per_cm", metadata.minimumField_V_per_cm},
        {"smoothing", metadata.smoothing},
        {"RefDens_electron_cm_minus3", metadata.electronRefDens_cm3},
        {"RefDens_hole_cm_minus3", metadata.holeRefDens_cm3},
        {"source_mapping_mode", metadata.sourceMappingMode},
        {"current_magnitude_mode", metadata.currentMagnitudeMode},
        {"lambda_ava", metadata.lambdaAva},
        {"depth_2D_um", metadata.depth2D_um},
        {"current_normalization", metadata.currentNormalization},
        {"qG_normalization", metadata.qGNormalization},
        {"audit_csv", metadata.auditCsvFile},
        {"audit_summary", metadata.auditSummaryFile},
    };
}

std::filesystem::path configDirectory(const std::string& configFile)
{
    const std::filesystem::path path(configFile);
    const std::filesystem::path parent = path.parent_path();
    return parent.empty() ? std::filesystem::current_path() : parent;
}

std::string resolvePath(const std::filesystem::path& baseDir, const std::string& path)
{
    std::filesystem::path resolved(path);
    if (resolved.is_relative())
        resolved = baseDir / resolved;
    return resolved.string();
}

struct NewtonContactConfig {
    std::unordered_map<std::string, vela::Real> biases;
    vela::ContactSpecsMap specs;
};

std::string lowercaseAscii(std::string value)
{
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char ch) {
        return static_cast<char>(std::tolower(ch));
    });
    return value;
}

std::string canonicalContactName(const vela::DeviceMesh& mesh,
                                 const std::string& requested)
{
    for (const vela::Contact& contact : mesh.contacts()) {
        if (contact.name == requested)
            return requested;
    }

    const std::string requestedLower = lowercaseAscii(requested);
    std::string match;
    for (const vela::Contact& contact : mesh.contacts()) {
        if (lowercaseAscii(contact.name) != requestedLower)
            continue;
        if (!match.empty()) {
            throw std::runtime_error(
                "vela_example_runner: contact '" + requested +
                "' matches multiple mesh contacts by case-insensitive name");
        }
        match = contact.name;
    }
    if (!match.empty())
        return match;
    throw std::runtime_error(
        "vela_example_runner: contacts[] references unknown mesh contact '" +
        requested + "'");
}

NewtonContactConfig contactConfigFromJson(const nlohmann::json& cfg,
                                          const vela::DeviceMesh& mesh)
{
    NewtonContactConfig out;
    for (auto spec : vela::parseContactBoundarySpecs(cfg)) {
        const std::string canonicalName = canonicalContactName(mesh, spec.name);
        if (out.biases.contains(canonicalName)) {
            throw std::runtime_error(
                "vela_example_runner: contacts[] contains duplicate aliases for mesh contact '" +
                canonicalName + "'");
        }
        spec.name = canonicalName;
        switch (spec.type) {
            case vela::ContactType::Ohmic:
                out.biases[canonicalName] = spec.bias;
                break;
            case vela::ContactType::Dirichlet:
                out.biases[canonicalName] =
                    vela::effectivePoissonDirichletPotential(spec);
                break;
            case vela::ContactType::MetalGate:
                out.biases[canonicalName] =
                    vela::effectivePoissonDirichletPotential(spec);
                out.specs[canonicalName] = std::move(spec);
                break;
            case vela::ContactType::Schottky:
                out.biases[canonicalName] = spec.bias;
                out.specs[canonicalName] = std::move(spec);
                break;
            case vela::ContactType::Floating:
                throw std::runtime_error(
                    "vela_example_runner: contact '" + canonicalName +
                    "' has unsupported type 'floating' for drift-diffusion diagnostics");
        }
    }
    return out;
}

struct NewtonCliResult {
    vela::DeviceMesh mesh;
    vela::NewtonResult result;
};
nlohmann::json carrierRowConvergenceJson(
    const vela::NewtonCarrierRowConvergenceEvaluation& evaluation)
{
    nlohmann::json violations = nlohmann::json::array();
    for (const auto& row : evaluation.violations) {
        violations.push_back({
            {"node_id", row.nodeId},
            {"carrier", row.carrier},
            {"residual", row.residual},
            {"scale", row.scale},
            {"ratio", row.ratio},
            {"physical_scale", row.physicalScale},
            {"floor_limited", row.floorLimited},
            {"blocks_acceptance", row.blocksAcceptance},
            {"carrier_density_m3", row.carrierDensity_m3},
            {"flux", row.flux},
            {"srh", row.recombination},
            {"impact", row.impact},
            {"density_qualified", row.densityQualified},
            {"flux_qualified", row.fluxQualified},
            {"source_qualified", row.sourceQualified},
        });
    }
    const auto groupJson = [](const vela::NewtonCarrierRowScaleGroup& group) {
        return nlohmann::json{{"row_count", group.rowCount},
            {"violation_count", group.violationCount}, {"max_ratio", group.maxRatio},
            {"max_absolute_residual", group.maxAbsoluteResidual}};
    };
    return {
        {"enabled", evaluation.enabled},
        {"enforced", evaluation.enforced},
        {"satisfied", evaluation.satisfied},
        {"eps_row", evaluation.epsRow},
        {"scale_floor", evaluation.scaleFloor},
        {"floor_limited_action", evaluation.floorLimitedAction},
        {"blocking_violation_count", evaluation.blockingViolationCount},
        {"floor_absolute_limit", evaluation.epsRow * evaluation.scaleFloor},
        {"scale_groups", {{"diagnostic_only", true},
            {"floor_limited", groupJson(evaluation.floorLimited)},
            {"non_floor_limited", groupJson(evaluation.nonFloorLimited)}}},
        {"violation_count", evaluation.violations.size()},
        {"max_ratio", evaluation.maxRatio},
        {"max_ratio_node", evaluation.maxRatioNode},
        {"max_ratio_carrier", evaluation.maxRatioCarrier},
        {"qualified_row_count", evaluation.qualifiedRowCount},
        {"ignored_row_count", evaluation.ignoredRowCount},
        {"violations", std::move(violations)},
    };
}
nlohmann::json globalContinuityClosureJson(
    const vela::NewtonGlobalContinuityClosureEvaluation& evaluation)
{
    const auto carrier = [](const vela::NewtonGlobalContinuityCarrierClosure& value) {
        return nlohmann::json{
            {"qualified", value.qualified},
            {"contact_flux", value.contactFlux},
            {"integrated_source", value.integratedSource},
            {"mismatch", value.mismatch},
            {"ratio", value.ratio},
        };
    };
    return {
        {"enabled", evaluation.enabled},
        {"enforced", evaluation.enforced},
        {"satisfied", evaluation.satisfied},
        {"electron", carrier(evaluation.electron)},
        {"hole", carrier(evaluation.hole)},
    };
}
nlohmann::json carrierRowRecoveryJson(
    const vela::NewtonCarrierRowRecoveryResult& recovery)
{
    return {
        {"attempted", recovery.attempted},
        {"mode", recovery.mode},
        {"electron_rows_updated", recovery.electronRowsUpdated},
        {"hole_rows_updated", recovery.holeRowsUpdated},
        {"density_passes", recovery.densityPasses},
        {"cycles_attempted", recovery.cyclesAttempted},
        {"density_converged", recovery.densityConverged},
        {"max_density_relative_change", recovery.maxDensityRelativeChange},
        {"max_psi_delta_V", recovery.maxPsiDelta_V},
        {"max_carrier_density_ratio", recovery.maxCarrierDensityRatio},
    };
}

nlohmann::json blockResidualsJson(const vela::NewtonBlockResidualInfo& blocks)
{
    return {
        {"psi", blocks.psi},
        {"phin", blocks.phin},
        {"phip", blocks.phip},
        {"combined", blocks.combined},
    };
}

struct NewtonProblem {
    vela::DeviceMesh mesh;
    vela::MaterialDatabase matdb;
    vela::DopingModel doping;
    std::unordered_map<std::string, vela::Real> biases;
    vela::NewtonConfig newton;
    std::vector<vela::RegionFixedChargeSpec> fixedCharges;
    std::vector<vela::InterfaceSheetChargeSpec> sheetCharges;
    vela::ContactSpecsMap contactSpecs;
};

vela::NewtonSolver makeNewtonSolver(const NewtonProblem& problem)
{
    return vela::NewtonSolver(
        problem.mesh,
        problem.matdb,
        problem.doping,
        problem.biases,
        problem.newton,
        problem.fixedCharges,
        problem.sheetCharges,
        problem.contactSpecs);
}

bool writeCellFirstSgCurrentDiagnostics(const nlohmann::json& cfg)
{
    if (!cfg.contains("output_diagnostics"))
        return false;
    const auto& diagnostics = cfg.at("output_diagnostics");
    if (!diagnostics.is_object()) {
        throw std::invalid_argument(
            "output_diagnostics must be an object.");
    }
    return diagnostics.value("cell_first_sg_current_recovery", false);
}

void writeNewtonSolutionVtk(const std::filesystem::path& path,
                            const NewtonProblem& problem,
                            const vela::DDSolution& solution,
                            bool writeCellFirstSgCurrent)
{
    vela::RecombinationModelConfig recombination = problem.newton.sourceConfig();
    const vela::NewtonSolver diagnosticSolver = makeNewtonSolver(problem);
    const std::vector<vela::CoupledDDEdgeFluxDiagnostic> edgeFluxDiagnostics =
        diagnosticSolver.evaluateSgEdgeFluxDiagnostics(solution);
    vela::writeDDSolutionVTK(
        path.string(),
        problem.mesh,
        problem.matdb,
        problem.doping,
        solution,
        problem.newton.mobility,
        recombination,
        problem.newton.impactIonization,
        problem.newton.bandgapNarrowing,
        problem.newton.temperature_K,
        problem.newton.inputScaling,
        problem.newton.carrierStatistics,
        &edgeFluxDiagnostics,
        writeCellFirstSgCurrent);
}

vela::DopingModel readNodeDopingCsv(const std::filesystem::path& path,
                                    vela::Index nodeCount,
                                    vela::UnitScalingConfig scaling,
                                    bool decimalInput);

vela::DDSolution readExternalState(const std::filesystem::path& cfgDir,
                                   const nlohmann::json& cfg,
                                   vela::Index nodeCount);

NewtonProblem loadNewtonProblem(const std::string& configFile, const nlohmann::json& cfg,
                                std::vector<long double>* arithmeticCouples = nullptr)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    const vela::UnitScalingConfig scaling = vela::parseUnitScalingConfig(cfg);

    vela::JsonMeshReader reader;
    vela::DeviceMesh mesh = reader.read(
        resolvePath(cfgDir, cfg.at("mesh_file").get<std::string>()),
        scaling);
    mesh.buildBoxGeometry(vela::parseBoxGeometryOptions(cfg));
    const auto transportProfile = arithmeticCouples
        ? vela::applyCarrierTransportCoupleProfile(mesh, cfg, cfgDir, scaling, *arithmeticCouples)
        : vela::applyCarrierTransportCoupleProfile(mesh, cfg, cfgDir, scaling);
    const vela::PoissonCoupleProfileReport poissonProfile =
        vela::applyPoissonCoupleProfile(mesh, cfg, cfgDir, scaling);

    vela::MaterialDatabase matdb(scaling);
    if (cfg.contains("materials_file"))
        matdb.loadJson(resolvePath(cfgDir, cfg.at("materials_file").get<std::string>()), scaling);

    vela::DopingModel doping = cfg.contains("node_doping_file")
        ? readNodeDopingCsv(
            resolvePath(cfgDir, cfg.at("node_doping_file").get<std::string>()),
            mesh.numNodes(),
            scaling,
            cfg.value("node_doping_decimal_input", false))
        : vela::DopingModel::fromMeshAndRegions(mesh, vela::parseDopingSpecs(cfg, scaling));
    NewtonContactConfig contacts = contactConfigFromJson(cfg, mesh);
    vela::NewtonConfig newton = cfg.contains("solver")
        ? vela::newtonConfigFromJson(cfg.at("solver"), scaling)
        : vela::newtonConfigFromJson(nlohmann::json::object(), scaling);
    newton.unitScalingRefs = vela::parseUnitScalingReferenceConfig(cfg);
    newton.poissonChargeVolumePolicy =
        vela::parsePoissonChargeVolumePolicy(cfg);
    newton.poissonPerCellPermittivity = vela::parsePoissonPerCellPermittivity(cfg);
    vela::validateCarrierTransportCouplePhysics(transportProfile.profile,
        newton.impactIonization, newton.mobility, newton.electronQuantumPotential.enabled);
    if (poissonProfile.profile != "mesh_default" &&
        (newton.impactIonization.model != "none" ||
         vela::isSurfaceMobilityModel(newton.mobility) ||
         newton.electronQuantumPotential.enabled)) {
        throw std::invalid_argument(
            "templates_ldmos_region_averagebox is qualified only with "
            "impact ionization, surface mobility/IALMob, and quantum potential off.");
    }
    std::vector<vela::RegionFixedChargeSpec> fixedCharges =
        vela::parseRegionFixedChargeSpecs(cfg, scaling);
    std::vector<vela::InterfaceSheetChargeSpec> sheetCharges =
        vela::parseInterfaceSheetChargeSpecs(cfg, scaling);

    return NewtonProblem{
        std::move(mesh),
        std::move(matdb),
        std::move(doping),
        std::move(contacts.biases),
        std::move(newton),
        std::move(fixedCharges),
        std::move(sheetCharges),
        std::move(contacts.specs)};
}

#ifdef VELA_ARITHMETIC_EXTENDED80
#include "ExtendedFiniteMetalStage.inl"
#include "ExtendedInitialStage.inl"
#endif

class DDStateCliScope {
public:
    DDStateCliScope(const NewtonProblem& problem, const nlohmann::json& cfg, const std::filesystem::path& directory) {
        const auto format = cfg.value("state_format", std::string("hdf5"));
        if (format != "hdf5")
            throw std::invalid_argument("Unknown state_format");
#ifdef VELA_ENABLE_HDF5_STATE
        if (format == "hdf5")
            scope_ = std::make_unique<vela::DDStateArchiveScope>(nlohmann::json{
                {"mode","dd"},{"mesh_sha256",vela::stateMeshIdentity(problem.mesh, problem.newton.inputScaling)},
                {"potential_origin_V",cfg.value("potential_origin_V",0.)},
                {"source_config_sha256",vela::stateSha256(cfg.dump())},
                {"input_file_sha256",vela::stateInputProvenance(cfg,directory)},
                {"contact_biases_V",problem.biases},
                {"contact_biases_low_V",problem.newton.splitContactBiasLow_V}});
#else
        (void)problem;
        if (format == "hdf5") throw std::invalid_argument("HDF5 state archives not enabled in this build");
#endif
    }
private:
#ifdef VELA_ENABLE_HDF5_STATE
    std::unique_ptr<vela::DDStateArchiveScope> scope_;
#endif
};

NewtonCliResult runNewtonConfig(const std::string& configFile, const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));

    vela::NewtonResult result = vela::runNewton(
        problem.mesh,
        problem.matdb,
        problem.doping,
        problem.biases,
        problem.newton,
        problem.fixedCharges,
        problem.sheetCharges,
        problem.contactSpecs);

    if (cfg.contains("output_vtk")) {
        writeNewtonSolutionVtk(
            resolvePath(cfgDir, cfg.at("output_vtk").get<std::string>()),
            problem,
            result.solution,
            writeCellFirstSgCurrentDiagnostics(cfg));
    }

    return NewtonCliResult{std::move(problem.mesh), std::move(result)};
}

#include "ConvergenceDiagnostics.inl"

nlohmann::json runNewtonSolveFromState(const std::string& configFile,
                                       const nlohmann::json& cfg,
                                       bool diagnosticFreeze = false,
                                       bool zeroUpdateQualification = false)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    if(cfg.contains("convergence_diagnostics_directory") && std::filesystem::exists(
       resolvePath(cfgDir,cfg.at("convergence_diagnostics_directory").get<std::string>())))
        throw std::runtime_error("Convergence diagnostics directory must be new");
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    problem.newton.diagnosticFreezeTransportQfMobility = diagnosticFreeze;
    if (zeroUpdateQualification) {
        // Evaluate the original production qualification with no Newton or
        // post-loop restoration update. Ordinary boundary projection is kept
        // and the returned state is separately audited by the caller.
        problem.newton.maxIter=0;
        problem.newton.globalContinuityClosure.feasibilityRestoration="off";
    }
    if (diagnosticFreeze && (problem.newton.softTimeLimitSeconds <= 0. ||
                            problem.newton.softTimeLimitSeconds > 240.))
        throw std::invalid_argument("diagnostic transport solve requires a soft limit in (0,240] seconds");
    const std::string requestedCurrentContact = cfg.value("current_contact", std::string{});
    if (cfg.contains("current_contact") &&
        (requestedCurrentContact.empty() ||
         problem.biases.find(requestedCurrentContact) == problem.biases.end())) {
        throw std::invalid_argument(
            "newton_solve_from_state: current_contact must name a configured contact");
    }
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution initial =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    vela::NewtonResult result = solver.solve(initial);

    if (cfg.contains("output_state_file")) {
        auto metadata=*vela::activeDDStateArchiveMetadata();
        if (zeroUpdateQualification) {
            metadata["qualified"]=false;
            metadata["state_role"]="zero_update_device_qualification_diagnostic";
        }
        vela::DDStateArchiveScope outputScope(std::move(metadata));
        vela::writeDDSolutionState(
            resolvePath(cfgDir, cfg.at("output_state_file").get<std::string>()),
            result.solution,
            problem.newton.inputScaling);
    }
    if (cfg.contains("output_vtk")) {
        writeNewtonSolutionVtk(
            resolvePath(cfgDir, cfg.at("output_vtk").get<std::string>()),
            problem,
            result.solution,
            writeCellFirstSgCurrentDiagnostics(cfg));
    }

    // On-state terminal current extraction (no re-solve). Computing ContactCurrent
    // directly on the converged solution avoids the state relaxation that a
    // dc_sweep restart introduces, so the reported current belongs to the same
    // state whose node densities are inspected by the branch gate. The scaling and
    // model setup mirror DCSweep so the value is directly comparable to a dc_sweep
    // terminal current.
    vela::DDScalingSpec ddScaling;
    ddScaling.coupledOperator=problem.newton.coupledOperator;
    ddScaling.stateVariables=problem.newton.stateVariables;
    ddScaling.regionResolvedInterfaceAssembly =
        problem.newton.regionResolvedInterfaceAssembly;
    ddScaling.poissonChargeVolumePolicy =
        problem.newton.poissonChargeVolumePolicy;
    ddScaling.poissonPerCellPermittivity = problem.newton.poissonPerCellPermittivity;
    if (problem.newton.inputScaling.isUnitScaling()) {
        const vela::UnitScalingSystem sc = vela::UnitScalingSystem::fromInputs(
            problem.newton.temperature_K,
            (11.7 * vela::constants::eps0),
            vela::UnitScalingSystem::autoInputsFrom(
                problem.mesh, problem.doping, problem.matdb, 1e10),
            vela::UnitScalingReferenceConfig{},
            problem.newton.inputScaling.unitSystem());
        ddScaling.enabled = true;
        ddScaling.V0 = sc.V0();
        ddScaling.C0 = sc.C0();
        ddScaling.mu0 = sc.mu0();
        ddScaling.D0 = sc.D0();
        ddScaling.L0 = sc.L0();
        ddScaling.permittivityReference_F_per_m = (11.7 * vela::constants::eps0);
        ddScaling.unitSystem = problem.newton.inputScaling.unitSystem();
        ddScaling.chargeAreaFactor = problem.newton.inputScaling.unitSystem().chargeAreaFactor();
        ddScaling.chargeLineFactor = problem.newton.inputScaling.unitSystem().chargeLineFactor();
        ddScaling.fieldFromCoordinateDeltaFactor = problem.newton.inputScaling.unitSystem().fieldFromCoordinateDeltaFactor();
        ddScaling.currentDensityLineIntegralFactor =
            problem.newton.inputScaling.unitSystem().currentDensityAM2PerInternal() *
            problem.newton.inputScaling.unitSystem().lengthMPerInternal();
    }
    const vela::ContactCurrent contactCurrent(
        problem.mesh,
        problem.matdb,
        problem.doping,
        problem.newton.mobility,
        problem.newton.temperature_K,
        ddScaling,
        problem.newton.bandgapNarrowing,
        problem.newton.carrierStatistics);

    constexpr vela::Real perMeterToPerMicron = 1.0e-6;
    nlohmann::json contactCurrentsJson = nlohmann::json::object();
    nlohmann::json contactComponentsJson = nlohmann::json::object();
    vela::Real drivenCurrentPerMicron = 0.0;
    vela::Real drivenAbsBias = -1.0;
    std::string drivenContact;
    for (const auto& [name, bias] : problem.biases) {
        const vela::ContactCurrentResult cc =
            contactCurrent.compute(result.solution, name);
        const vela::Real currentPerMicron = cc.totalCurrent * perMeterToPerMicron;
        contactCurrentsJson[name] = currentPerMicron;
        if(cfg.contains("convergence_diagnostics_directory"))
            contactComponentsJson[name]={{"electron",cc.electronCurrent*perMeterToPerMicron},
                {"hole",cc.holeCurrent*perMeterToPerMicron},{"total",currentPerMicron}};
        if ((!requestedCurrentContact.empty() && name == requestedCurrentContact) ||
            (requestedCurrentContact.empty() && std::abs(bias) > drivenAbsBias)) {
            drivenAbsBias = std::abs(bias);
            drivenContact = name;
            drivenCurrentPerMicron = currentPerMicron;
        }
    }

    nlohmann::json status = {
        {"nodes", problem.mesh.numNodes()},
        {"converged", result.converged},
        {"iterations", result.iters},
        {"initial_residual", result.initialResidualNorm},
        {"final_residual", result.finalResidualNorm},
        {"convergence_reason", result.convergenceReason},
        {"failure_reason", result.failureDiagnostics.failureReason},
        {"final_block_residuals", blockResidualsJson(result.finalBlockNorms)},
        {"carrier_row_configured",problem.newton.carrierRowConvergence.mode},
        {"carrier_row_effective",vela::effectiveGateMode(problem.newton.carrierRowConvergence.mode,
            result.finalCarrierRowConvergence.enforced)},
        {"global_continuity_configured",problem.newton.globalContinuityClosure.mode},
        {"global_continuity_effective",vela::effectiveGateMode(problem.newton.globalContinuityClosure.mode,
            result.finalGlobalContinuityClosure.enforced)},
        {"carrier_row_convergence", carrierRowConvergenceJson(result.finalCarrierRowConvergence)},
        {"global_continuity_closure", globalContinuityClosureJson(result.finalGlobalContinuityClosure)},
        {"carrier_row_recovery", carrierRowRecoveryJson(result.carrierRowRecovery)},
        {"contact_currents_A_per_um", contactCurrentsJson},
        {"current_total_A_per_um", drivenCurrentPerMicron},
        {"current_contact", drivenContact},
        {"current_contact_selection", requestedCurrentContact.empty()
            ? "legacy_max_abs_effective_boundary_potential" : "explicit"},
    };
    if (cfg.contains("convergence_diagnostics_directory")) {
        const std::filesystem::path folder=resolvePath(cfgDir,cfg.at("convergence_diagnostics_directory").get<std::string>());
        if(!std::filesystem::create_directory(folder))throw std::runtime_error("Convergence diagnostics directory must be new");
        const auto terms=solver.evaluateCarrierTermDiagnostics(result.solution,true,true);
        auto rowReport=writeWeakRowLedger(folder/"weak_rows.csv",problem,terms);
        status["convergence_report"]={{"schema","vela.convergence_report.v1"},
            {"numerical_stop",{{"solver","coupled_newton"},{"solver_converged_including_device_gates",result.converged},
                {"reason",result.convergenceReason},{"failure_reason",result.failureDiagnostics.failureReason},
                {"residual",result.finalResidualNorm},{"raw_U",nullptr},
                {"absolute_rhs_satisfied",result.finalResidualNorm<=problem.newton.abstol},
                {"absolute_rhs_threshold",problem.newton.abstol},
                {"relative_rhs_threshold",problem.newton.reltol},
                {"relative_rhs_satisfied",result.finalResidualNorm/std::max(result.initialResidualNorm,1e-300)<=problem.newton.reltol},
                {"initial_residual",result.initialResidualNorm},
                {"raw_U_note","SLOT population RMS is not this solver's stopping rule"}}},
            {"device_checks",{{"rows",rowReport},{"closure",globalContinuityClosureJson(result.finalGlobalContinuityClosure)},
                {"contact_currents_A_per_um",contactCurrentsJson},
                {"contact_components_A_per_um",contactComponentsJson},
                {"current_definition","existing ContactCurrent extractor; not a substituted residual reaction or load-line current"},
                {"boundary",{{"evaluated_separately",false},{"note","solver boundary guards remain unchanged"}}},
                {"load_line",{{"evaluated",false},{"reason","owned by external circuit controller"}}},
                {"file_readback",{{"evaluated",false},{"reason","owned by restart controller"}}}}}};
        std::ofstream f(folder/"report.json");f.exceptions(std::ios::badbit|std::ios::failbit);
        f<<status["convergence_report"].dump(2)<<'\n';
    }
    if (problem.newton.bankRose.enabled) {
        status["bank_rose"] = {{"not_damped", problem.newton.bankRose.notDamped},
            {"failure_reason", result.failureDiagnostics.lineSearchFailureReason},
            {"iterations", nlohmann::json::array()}};
        for (const auto& iteration : result.trace) {
            nlohmann::json record = {{"iteration", iteration.iter},
                {"accepted", iteration.lineSearchAccepted},
                {"alpha", iteration.dampingFactor}, {"event", iteration.event},
                {"trials", nlohmann::json::array()}};
            for (const auto& trial : iteration.lineSearchHistory)
                record["trials"].push_back({{"active", trial.bankRoseActive},
                    {"K", trial.bankRoseK}, {"alpha", trial.damping},
                    {"residual_norm", trial.residualNorm}, {"target_norm", trial.targetResidualNorm},
                    {"accepted", trial.accepted}, {"reason", trial.rejectionReason}});
            status["bank_rose"]["iterations"].push_back(std::move(record));
        }
    }
    return status;
}

std::vector<vela::Real> readNodeScalarCsv(const std::filesystem::path& path,
                                          vela::Index nodeCount)
{
    std::ifstream input(path);
    if (!input.is_open())
        throw std::runtime_error("Cannot open scalar field CSV: " + path.string());
    std::string headerLine;
    if (!std::getline(input, headerLine))
        throw std::runtime_error("Empty scalar field CSV: " + path.string());
    const std::vector<std::string> header = vela::splitCsvLine(headerLine);
    std::size_t nodeCol = header.size();
    std::size_t valueCol = header.size();
    for (std::size_t i = 0; i < header.size(); ++i) {
        if (header[i] == "node_id")
            nodeCol = i;
        if (header[i] == "component0")
            valueCol = i;
    }
    if (nodeCol == header.size() || valueCol == header.size())
        throw std::runtime_error(
            "Scalar field CSV must contain node_id and component0 columns: " + path.string());

    std::vector<vela::Real> values(static_cast<std::size_t>(nodeCount), 0.0);
    std::vector<bool> seen(static_cast<std::size_t>(nodeCount), false);
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty())
            continue;
        const std::vector<std::string> cells = vela::splitCsvLine(line);
        if (cells.size() <= std::max(nodeCol, valueCol))
            throw std::runtime_error("Malformed scalar field CSV row: " + path.string());
        const auto node = static_cast<vela::Index>(std::stoll(cells[nodeCol]));
        if (node >= nodeCount)
            throw std::runtime_error("Scalar field CSV node_id out of range: " + path.string());
        if (seen[static_cast<std::size_t>(node)])
            throw std::runtime_error("Scalar field CSV has duplicate node_id: " + path.string());
        values[static_cast<std::size_t>(node)] = std::stod(cells[valueCol]);
        seen[static_cast<std::size_t>(node)] = true;
    }
    for (vela::Index node = 0; node < nodeCount; ++node) {
        if (!seen[static_cast<std::size_t>(node)])
            throw std::runtime_error("Scalar field CSV is missing a node row: " + path.string());
    }
    return values;
}

struct EdgeMobilityDriveOverride {
    std::vector<vela::Real> electronDriveVPerM;
    std::vector<vela::Real> holeDriveVPerM;
};

EdgeMobilityDriveOverride readEdgeMobilityDriveCsv(
    const std::filesystem::path& path,
    vela::Index edgeCount)
{
    std::ifstream input(path);
    if (!input.is_open())
        throw std::runtime_error(
            "Cannot open mobility drive override CSV: " + path.string());
    std::string headerLine;
    if (!std::getline(input, headerLine))
        throw std::runtime_error(
            "Empty mobility drive override CSV: " + path.string());
    const std::vector<std::string> header = vela::splitCsvLine(headerLine);
    const auto columnIndex = [&](const std::string& name) {
        const auto found = std::find(header.begin(), header.end(), name);
        if (found == header.end()) {
            throw std::runtime_error(
                "Mobility drive override CSV must contain " + name +
                ": " + path.string());
        }
        return static_cast<std::size_t>(std::distance(header.begin(), found));
    };
    const std::size_t edgeColumn = columnIndex("edge_id");
    const std::size_t electronColumn = columnIndex("electron_drive_V_m");
    const std::size_t holeColumn = columnIndex("hole_drive_V_m");
    const std::size_t maximumColumn =
        std::max({edgeColumn, electronColumn, holeColumn});

    EdgeMobilityDriveOverride result{
        std::vector<vela::Real>(static_cast<std::size_t>(edgeCount), 0.0),
        std::vector<vela::Real>(static_cast<std::size_t>(edgeCount), 0.0)};
    std::vector<bool> seen(static_cast<std::size_t>(edgeCount), false);
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty())
            continue;
        const std::vector<std::string> cells = vela::splitCsvLine(line);
        if (cells.size() <= maximumColumn) {
            throw std::runtime_error(
                "Malformed mobility drive override CSV row: " + path.string());
        }
        const auto edge = static_cast<vela::Index>(std::stoll(cells[edgeColumn]));
        if (edge >= edgeCount) {
            throw std::runtime_error(
                "Mobility drive override CSV edge_id out of range: " + path.string());
        }
        if (seen[static_cast<std::size_t>(edge)]) {
            throw std::runtime_error(
                "Mobility drive override CSV has duplicate edge_id: " + path.string());
        }
        const vela::Real electron = std::stod(cells[electronColumn]);
        const vela::Real hole = std::stod(cells[holeColumn]);
        if (!std::isfinite(electron) || electron < 0.0 ||
            !std::isfinite(hole) || hole < 0.0) {
            throw std::runtime_error(
                "Mobility drive override values must be finite and nonnegative: " +
                path.string());
        }
        result.electronDriveVPerM[static_cast<std::size_t>(edge)] = electron;
        result.holeDriveVPerM[static_cast<std::size_t>(edge)] = hole;
        seen[static_cast<std::size_t>(edge)] = true;
    }
    for (vela::Index edge = 0; edge < edgeCount; ++edge) {
        if (!seen[static_cast<std::size_t>(edge)]) {
            throw std::runtime_error(
                "Mobility drive override CSV is missing an edge row: " + path.string());
        }
    }
    return result;
}

vela::DopingModel readNodeDopingCsv(const std::filesystem::path& path,
                                    vela::Index nodeCount,
                                    vela::UnitScalingConfig scaling,
                                    bool decimalInput)
{
    std::ifstream input(path);
    if (!input.is_open())
        throw std::runtime_error("Cannot open node_doping_file: " + path.string());
    std::string headerLine;
    if (!std::getline(input, headerLine))
        throw std::runtime_error("node_doping_file is empty: " + path.string());
    const std::vector<std::string> header = vela::splitCsvLine(headerLine);
    std::size_t nodeCol = header.size();
    std::size_t donorsCol = header.size();
    std::size_t acceptorsCol = header.size();
    for (std::size_t i = 0; i < header.size(); ++i) {
        if (header[i] == "node_id")
            nodeCol = i;
        if (header[i] == "donors_cm3")
            donorsCol = i;
        if (header[i] == "acceptors_cm3")
            acceptorsCol = i;
    }
    if (nodeCol == header.size() || donorsCol == header.size() || acceptorsCol == header.size()) {
        throw std::runtime_error(
            "node_doping_file must contain node_id, donors_cm3, and acceptors_cm3 columns: "
            + path.string());
    }

    vela::DopingModel model(nodeCount);
    std::vector<bool> seen(static_cast<std::size_t>(nodeCount), false);
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty())
            continue;
        const std::vector<std::string> cells = vela::splitCsvLine(line);
        if (cells.size() <= std::max({nodeCol, donorsCol, acceptorsCol}))
            throw std::runtime_error("Malformed node_doping_file row: " + path.string());
        const auto node = static_cast<vela::Index>(std::stoll(cells[nodeCol]));
        if (node >= nodeCount)
            throw std::runtime_error("node_doping_file node_id out of range: " + path.string());
        if (seen[static_cast<std::size_t>(node)])
            throw std::runtime_error("node_doping_file has duplicate node_id: " + path.string());
        if (decimalInput) {
            model.setNodeDopingFromDecimal(node, cells[donorsCol], cells[acceptorsCol],
                                           scaling.concentrationToInternal(1.0));
        } else {
            model.setNodeDoping(node, scaling.concentrationToInternal(std::stod(cells[donorsCol])),
                               scaling.concentrationToInternal(std::stod(cells[acceptorsCol])));
        }
        seen[static_cast<std::size_t>(node)] = true;
    }
    for (vela::Index node = 0; node < nodeCount; ++node) {
        if (!seen[static_cast<std::size_t>(node)])
            throw std::runtime_error("node_doping_file is missing a node row: " + path.string());
    }
    return model;
}

vela::DDSolution readExternalState(const std::filesystem::path& cfgDir,
                                   const nlohmann::json& cfg,
                                   vela::Index nodeCount)
{
    if (cfg.contains("state_file")) {
        return vela::readDDSolutionState(
            resolvePath(
                cfgDir, cfg.at("state_file").get<std::string>()),
            nodeCount,
            vela::parseUnitScalingConfig(cfg));
    }
    const std::filesystem::path fieldsDir =
        resolvePath(cfgDir, cfg.at("state_fields_dir").get<std::string>());
    const auto read = [&](const char* field) {
        return readNodeScalarCsv(fieldsDir / (std::string(field) + "_region0.csv"), nodeCount);
    };
    const std::vector<vela::Real> psi = read("ElectrostaticPotential");
    const std::vector<vela::Real> phin = read("eQuasiFermiPotential");
    const std::vector<vela::Real> phip = read("hQuasiFermiPotential");

    const int n = static_cast<int>(nodeCount);
    vela::DDSolution state;
    state.psi.resize(n);
    state.phin.resize(n);
    state.phip.resize(n);
    state.n = vela::VectorXd::Zero(n);
    state.p = vela::VectorXd::Zero(n);
    for (int i = 0; i < n; ++i) {
        state.psi(i) = psi[static_cast<std::size_t>(i)];
        state.phin(i) = phin[static_cast<std::size_t>(i)];
        state.phip(i) = phip[static_cast<std::size_t>(i)];
    }
    return state;
}

nlohmann::json runSrhFixedStateProbe(const std::string& configFile,
                                     const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::Index nodeCount = problem.mesh.numNodes();
    const std::filesystem::path fieldsDir = resolvePath(
        cfgDir, cfg.at("fixed_state_fields_dir").get<std::string>());
    const auto read = [&](const char* field) {
        return readNodeScalarCsv(
            fieldsDir / (std::string(field) + "_region0.csv"), nodeCount);
    };

    const std::vector<vela::Real> electronsCm3 = read("eDensity");
    const std::vector<vela::Real> holesCm3 = read("hDensity");
    const std::vector<vela::Real> sdeviceNiCm3 = read("EffectiveIntrinsicDensity");
    const std::vector<vela::Real> electrostaticPotentialV = read("ElectrostaticPotential");
    const std::vector<vela::Real> electronQfV = read("eQuasiFermiPotential");
    const std::vector<vela::Real> holeQfV = read("hQuasiFermiPotential");
    const std::vector<vela::Real> sdeviceSrhCm3S = read("srhRecombination");

    const vela::UnitScalingConfig scaling = vela::parseUnitScalingConfig(cfg);
    const vela::PhysicalUnitSystem& units = scaling.unitSystem();
    const vela::Real temperatureK = problem.newton.temperature_K;
    const vela::Real thermalVoltageV =
        vela::constants::kb * temperatureK / vela::constants::q;
    const std::vector<vela::Real> productionNi =
        vela::detail::buildValidatedEffectiveNodeNi(
            "srh_fixed_state_probe", problem.mesh, problem.matdb,
            problem.doping, problem.newton.bandgapNarrowing, thermalVoltageV);
    const auto intrinsicReference=vela::detail::buildNodeIntrinsicReference(
        problem.mesh,problem.matdb,temperatureK);
    const auto electronPrefactor=vela::detail::carrierReferencePrefactor(
        productionNi,intrinsicReference,thermalVoltageV,true);
    const auto holePrefactor=vela::detail::carrierReferencePrefactor(
        productionNi,intrinsicReference,thermalVoltageV,false);
    const std::vector<vela::Real> electronDensityOfStates =
        vela::detail::buildNodeDensityOfStates(
            problem.mesh, problem.matdb, temperatureK, true);
    const std::vector<vela::Real> holeDensityOfStates =
        vela::detail::buildNodeDensityOfStates(
            problem.mesh, problem.matdb, temperatureK, false);

    if (!problem.newton.regionalRecombination.empty())
        throw std::invalid_argument("srh_fixed_state_probe requires one global SRH law");
    const vela::RecombinationModel model(vela::recombinationModelConfig(
        {"srh"}, problem.newton.taun, problem.newton.taup,
        problem.newton.srhDopingDependence));

    const std::filesystem::path outputPath =
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>());
    if (!outputPath.parent_path().empty())
        std::filesystem::create_directories(outputPath.parent_path());
    std::ofstream out(outputPath);
    if (!out.is_open())
        throw std::runtime_error(
            "Cannot write SRH fixed-state probe CSV: " + outputPath.string());
    out << std::setprecision(17);
    out << "node_id,x,y,lumped_area_um2,donors_cm3,acceptors_cm3,"
        << "electron_density_cm3,hole_density_cm3,"
        << "qf_reconstructed_electron_density_cm3,"
        << "qf_reconstructed_hole_density_cm3,"
        << "sdevice_ni_eff_cm3,production_ni_eff_cm3,"
        << "electron_qf_V,hole_qf_V,qf_splitting_V,"
        << "electron_degeneracy_sdevice_ni,hole_degeneracy_sdevice_ni,"
        << "generalized_np_closure_ratio,"
        << "sdevice_srh_cm3_s,"
        << "qf_reconstructed_production_ni_generalized_srh_cm3_s,"
        << "exact_np_production_ni_generalized_srh_cm3_s,"
        << "exact_np_production_ni_classical_srh_cm3_s,"
        << "exact_np_sdevice_ni_generalized_srh_cm3_s,"
        << "exact_np_sdevice_ni_classical_srh_cm3_s\n";

    constexpr vela::Real centimetersCubedPerMetersCubed = 1.0e-6;
    constexpr vela::Real centimetersMinus3ToMetersMinus3 = 1.0e6;
    constexpr vela::Real sourceAreaToCurrentPerMicron = 1.0e-12;
    const vela::Real internalLengthUm = units.internalLengthToMeters(1.0) * 1.0e6;
    const vela::Real internalAreaUm2 = internalLengthUm * internalLengthUm;
    auto toInternal = [&](vela::Real valueCm3) {
        return units.m3ToInternalConcentration(
            valueCm3 * centimetersMinus3ToMetersMinus3);
    };
    auto toCm3 = [&](vela::Real internal) {
        return units.internalConcentrationToM3(internal)
            * centimetersCubedPerMetersCubed;
    };

    vela::Real sdeviceIntegral = 0.0;
    vela::Real qfReconstructedIntegral = 0.0;
    vela::Real productionNiGeneralizedIntegral = 0.0;
    vela::Real productionNiClassicalIntegral = 0.0;
    vela::Real sdeviceNiGeneralizedIntegral = 0.0;
    vela::Real sdeviceNiClassicalIntegral = 0.0;
    for (vela::Index node = 0; node < nodeCount; ++node) {
        const std::size_t i = static_cast<std::size_t>(node);
        const vela::Real n = toInternal(electronsCm3[i]);
        const vela::Real p = toInternal(holesCm3[i]);
        const vela::Real niExact = toInternal(sdeviceNiCm3[i]);
        const vela::Real niProduction = productionNi[i];
        const vela::Real splittingV = holeQfV[i] - electronQfV[i];
        const vela::Real qfElectron = vela::electronDensity(
            electronPrefactor[i], electronDensityOfStates[i], electrostaticPotentialV[i],
            electronQfV[i], thermalVoltageV, problem.newton.carrierStatistics);
        const vela::Real qfHole = vela::holeDensity(
            holePrefactor[i], holeDensityOfStates[i], electrostaticPotentialV[i],
            holeQfV[i], thermalVoltageV, problem.newton.carrierStatistics);
        const vela::Real dopingConcentration = model.srhDopingConcentration(
            problem.doping.donors(node), problem.doping.acceptors(node));
        const vela::GeneralizedSrhCarrierState productionState =
            vela::generalizedSrhCarrierState(
                n, p, niProduction, electronDensityOfStates[i],
                holeDensityOfStates[i], splittingV, thermalVoltageV,
                problem.newton.carrierStatistics);
        const vela::GeneralizedSrhCarrierState exactState =
            vela::generalizedSrhCarrierState(
                n, p, niExact, electronDensityOfStates[i],
                holeDensityOfStates[i], splittingV, thermalVoltageV,
                problem.newton.carrierStatistics);
        const vela::GeneralizedSrhCarrierState qfState =
            vela::generalizedSrhCarrierState(
                qfElectron, qfHole, niProduction, electronDensityOfStates[i],
                holeDensityOfStates[i], splittingV, thermalVoltageV,
                problem.newton.carrierStatistics);
        const vela::Real qfReconstructed =
            model.srhRateGeneralizedFromExcessProduct(
                qfState.excessProduct, qfElectron, qfHole,
                niProduction, niProduction,
                qfState.electronDegeneracy,
                qfState.holeDegeneracy, dopingConcentration);
        const vela::Real productionNiGeneralized =
            model.srhRateGeneralizedFromExcessProduct(
                productionState.excessProduct, n, p,
                niProduction, niProduction,
                productionState.electronDegeneracy,
                productionState.holeDegeneracy, dopingConcentration);
        const vela::Real productionNiClassical =
            model.srhRate(n, p, niProduction, dopingConcentration);
        const vela::Real sdeviceNiGeneralized =
            model.srhRateGeneralizedFromExcessProduct(
                exactState.excessProduct, n, p, niExact, niExact,
                exactState.electronDegeneracy,
                exactState.holeDegeneracy, dopingConcentration);
        const vela::Real sdeviceNiClassical =
            model.srhRate(n, p, niExact, dopingConcentration);
        const vela::Real closureRatio = n * p != 0.0
            ? (exactState.equilibriumProduct + exactState.excessProduct) / (n * p)
            : 0.0;
        const vela::Real areaUm2 = problem.mesh.getNode(node).volume * internalAreaUm2;
        const vela::Real productionNiGeneralizedCm3S = toCm3(productionNiGeneralized);
        const vela::Real qfReconstructedCm3S = toCm3(qfReconstructed);
        const vela::Real productionNiClassicalCm3S = toCm3(productionNiClassical);
        const vela::Real sdeviceNiGeneralizedCm3S = toCm3(sdeviceNiGeneralized);
        const vela::Real sdeviceNiClassicalCm3S = toCm3(sdeviceNiClassical);
        const vela::Real currentWeight =
            vela::constants::q * areaUm2 * sourceAreaToCurrentPerMicron;
        sdeviceIntegral += sdeviceSrhCm3S[i] * currentWeight;
        qfReconstructedIntegral += qfReconstructedCm3S * currentWeight;
        productionNiGeneralizedIntegral +=
            productionNiGeneralizedCm3S * currentWeight;
        productionNiClassicalIntegral += productionNiClassicalCm3S * currentWeight;
        sdeviceNiGeneralizedIntegral += sdeviceNiGeneralizedCm3S * currentWeight;
        sdeviceNiClassicalIntegral += sdeviceNiClassicalCm3S * currentWeight;

        const vela::Node& meshNode = problem.mesh.getNode(node);
        out << node << ',' << meshNode.x << ',' << meshNode.y << ',' << areaUm2 << ','
            << toCm3(problem.doping.donors(node)) << ','
            << toCm3(problem.doping.acceptors(node)) << ','
            << electronsCm3[i] << ',' << holesCm3[i] << ','
            << toCm3(qfElectron) << ',' << toCm3(qfHole) << ','
            << sdeviceNiCm3[i] << ',' << toCm3(niProduction) << ','
            << electronQfV[i] << ',' << holeQfV[i] << ',' << splittingV << ','
            << exactState.electronDegeneracy << ','
            << exactState.holeDegeneracy << ',' << closureRatio << ','
            << sdeviceSrhCm3S[i] << ','
            << qfReconstructedCm3S << ','
            << productionNiGeneralizedCm3S << ','
            << productionNiClassicalCm3S << ','
            << sdeviceNiGeneralizedCm3S << ','
            << sdeviceNiClassicalCm3S << '\n';
    }

    nlohmann::json summary = {
        {"nodes", nodeCount},
        {"temperature_K", temperatureK},
        {"integrated_A_per_um", {
            {"sdevice_exported", sdeviceIntegral},
            {"qf_reconstructed_production_ni_generalized", qfReconstructedIntegral},
            {"exact_np_production_ni_generalized", productionNiGeneralizedIntegral},
            {"exact_np_production_ni_classical", productionNiClassicalIntegral},
            {"exact_np_sdevice_ni_generalized", sdeviceNiGeneralizedIntegral},
            {"exact_np_sdevice_ni_classical", sdeviceNiClassicalIntegral},
        }},
    };
    if (cfg.contains("output_summary")) {
        const std::filesystem::path summaryPath = resolvePath(
            cfgDir, cfg.at("output_summary").get<std::string>());
        if (!summaryPath.parent_path().empty())
            std::filesystem::create_directories(summaryPath.parent_path());
        std::ofstream summaryOut(summaryPath);
        if (!summaryOut.is_open())
            throw std::runtime_error(
                "Cannot write SRH fixed-state summary: " + summaryPath.string());
        summaryOut << std::setw(2) << summary << '\n';
    }
    return summary;
}

nlohmann::json writeDdStateVtk(const std::string& configFile,
                               const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const std::filesystem::path outputPath =
        resolvePath(cfgDir, cfg.at("output_vtk").get<std::string>());
    if (!outputPath.parent_path().empty())
        std::filesystem::create_directories(outputPath.parent_path());
    const bool writeCellFirstSgCurrent =
        writeCellFirstSgCurrentDiagnostics(cfg);
    writeNewtonSolutionVtk(
        outputPath, problem, state, writeCellFirstSgCurrent);
    return {
        {"nodes", problem.mesh.numNodes()},
        {"output_vtk", outputPath.string()},
        {"cell_first_sg_current_recovery", writeCellFirstSgCurrent},
    };
}

vela::DDSolution readFeedbackReplacementState(
    const std::filesystem::path& cfgDir,
    const nlohmann::json& cfg,
    vela::Index nodeCount,
    const vela::UnitScalingConfig& scaling)
{
    const std::filesystem::path fieldsDir =
        resolvePath(cfgDir, cfg.at("feedback_state_fields_dir").get<std::string>());
    const auto read = [&](const char* field) {
        return readNodeScalarCsv(fieldsDir / (std::string(field) + "_region0.csv"), nodeCount);
    };
    const std::vector<vela::Real> phin = read("eQuasiFermiPotential");
    const std::vector<vela::Real> phip = read("hQuasiFermiPotential");
    const std::vector<vela::Real> electrons_m3 = read("eDensity_m3");
    const std::vector<vela::Real> holes_m3 = read("hDensity_m3");
    const auto& units = scaling.unitSystem();

    const int n = static_cast<int>(nodeCount);
    vela::DDSolution state;
    state.psi = vela::VectorXd::Zero(n);
    state.phin.resize(n);
    state.phip.resize(n);
    state.n.resize(n);
    state.p.resize(n);
    for (int i = 0; i < n; ++i) {
        state.phin(i) = phin[static_cast<std::size_t>(i)];
        state.phip(i) = phip[static_cast<std::size_t>(i)];
        state.n(i) = units.m3ToInternalConcentration(
            electrons_m3[static_cast<std::size_t>(i)]);
        state.p(i) = units.m3ToInternalConcentration(
            holes_m3[static_cast<std::size_t>(i)]);
    }
    return state;
}

void writeResidualProbeCsv(const std::filesystem::path& path,
                           const vela::DeviceMesh& mesh,
                           const vela::DopingModel& doping,
                           const vela::DDSolution& state,
                           const vela::NewtonResidualEvaluation& residual,
                           const vela::UnitScalingConfig& scaling)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write residual probe CSV: " + path.string());
    out << std::setprecision(17);
    out << "node_id,x,y,psi,phin,phip,psi_residual,phin_residual,phip_residual,"
        << "abs_psi_residual,abs_phin_residual,abs_phip_residual,"
        << "donors_m3,acceptors_m3,net_doping_m3,ni_eff_m3\n";
    const int n = static_cast<int>(mesh.numNodes());
    for (int i = 0; i < n; ++i) {
        const auto nodeId = static_cast<vela::Index>(i);
        const vela::Node& node = mesh.getNode(nodeId);
        const vela::PhysicalUnitSystem& units = scaling.unitSystem();
        const vela::Real rPsi = residual.raw(i);
        const vela::Real rPhin = residual.raw(n + i);
        const vela::Real rPhip = residual.raw(2 * n + i);
        out << nodeId << ','
            << node.x << ','
            << node.y << ','
            << state.psi(i) << ','
            << state.phin(i) << ','
            << state.phip(i) << ','
            << rPsi << ','
            << rPhin << ','
            << rPhip << ','
            << std::abs(rPsi) << ','
            << std::abs(rPhin) << ','
            << std::abs(rPhip) << ','
            << units.internalConcentrationToM3(doping.donors(nodeId)) << ','
            << units.internalConcentrationToM3(doping.acceptors(nodeId)) << ','
            << units.internalConcentrationToM3(doping.netDoping(nodeId)) << ','
            << units.internalConcentrationToM3(
                   residual.intrinsicDensity[static_cast<std::size_t>(nodeId)])
            << '\n';
    }
}

void writePoissonTermProbeCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const vela::DopingModel& doping,
    const vela::DDSolution& state,
    const vela::NewtonPoissonTermEvaluation& evaluation,
    const vela::UnitScalingConfig& scaling)
{
    std::ofstream out(path);
    if (!out.is_open()) {
        throw std::runtime_error(
            "Cannot write Poisson term probe CSV: " + path.string());
    }
    out << std::setprecision(17);
    out << "node_id,x,y,psi,phin,phip,net_doping_m3,"
        << "ni_eff_m3,Nc_m3,Nv_m3,"
        << "input_electron_density_m3,input_hole_density_m3,"
        << "reconstructed_electron_density_m3,reconstructed_hole_density_m3,"
        << "electron_required_qf_V,hole_required_qf_V,"
        << "electron_qf_mapping_error_V,hole_qf_mapping_error_V,"
        << "has_supplied_carrier_state,"
        << "dielectric_flux,electron_charge,hole_charge,doping_charge,"
        << "fixed_interface_charge,unconstrained_residual,"
        << "boundary_replacement,production_residual,closure_error,constrained,dielectric_operand_sum\n";
    const auto& units = scaling.unitSystem();
    for (const auto& row : evaluation.rows) {
        const auto& node = mesh.getNode(row.nodeId);
        const int i = static_cast<int>(row.nodeId);
        out << row.nodeId << ',' << node.x << ',' << node.y << ','
            << state.psi(i) << ',' << state.phin(i) << ',' << state.phip(i) << ','
            << units.internalConcentrationToM3(doping.netDoping(row.nodeId)) << ','
            << units.internalConcentrationToM3(row.intrinsicDensity) << ','
            << units.internalConcentrationToM3(
                   row.electronDensityOfStates) << ','
            << units.internalConcentrationToM3(row.holeDensityOfStates) << ','
            << units.internalConcentrationToM3(state.n(i)) << ','
            << units.internalConcentrationToM3(state.p(i)) << ','
            << units.internalConcentrationToM3(
                   row.reconstructedElectronDensity) << ','
            << units.internalConcentrationToM3(
                   row.reconstructedHoleDensity) << ','
            << row.electronRequiredQuasiFermiPotential << ','
            << row.holeRequiredQuasiFermiPotential << ','
            << row.electronQuasiFermiMappingError << ','
            << row.holeQuasiFermiMappingError << ','
            << (row.hasSuppliedCarrierState ? 1 : 0) << ','
            << row.dielectricFlux << ',' << row.electronCharge << ','
            << row.holeCharge << ',' << row.dopingCharge << ','
            << row.fixedInterfaceCharge << ',' << row.unconstrainedResidual << ','
            << row.boundaryReplacement << ',' << row.productionResidual << ','
            << row.closureError << ',' << (row.constrained ? 1 : 0) << ','
            << row.dielectricOperandSum << '\n';
    }
}

nlohmann::json runNewtonResidualProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state = readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const vela::NewtonResidualEvaluation residual = solver.evaluateResidual(state);
    writeResidualProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh,
        problem.doping,
        state,
        residual,
        problem.newton.inputScaling);

    return {
        {"nodes", problem.mesh.numNodes()},
        {"scaled_state", residual.scaledState},
        {"potential_scale", residual.potentialScale},
        {"block_residuals", {
            {"psi", residual.blockNorms.psi},
            {"phin", residual.blockNorms.phin},
            {"phip", residual.blockNorms.phip},
            {"combined", residual.blockNorms.combined},
        }},
    };
}

nlohmann::json runNewtonPoissonTermProbe(
    const std::string& configFile,
    const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const vela::NewtonPoissonTermEvaluation evaluation =
        solver.evaluatePoissonTerms(state);
    writePoissonTermProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh, problem.doping, state, evaluation,
        problem.newton.inputScaling);

    vela::Real maxClosureError = 0.0;
    vela::Real maxProductionResidual = 0.0;
    vela::Index constrainedRows = 0;
    for (const auto& row : evaluation.rows) {
        maxClosureError = std::max(maxClosureError, std::abs(row.closureError));
        maxProductionResidual = std::max(
            maxProductionResidual, std::abs(row.productionResidual));
        if (row.constrained)
            ++constrainedRows;
    }
    return {
        {"nodes", problem.mesh.numNodes()},
        {"scaled_state", evaluation.scaledState},
        {"potential_scale", evaluation.potentialScale},
        {"constrained_rows", constrainedRows},
        {"max_abs_production_residual", maxProductionResidual},
        {"max_abs_closure_error", maxClosureError},
        {"output_csv", resolvePath(
            cfgDir, cfg.at("output_csv").get<std::string>())}
    };
}

nlohmann::json runPoissonArithmeticModelProbe(
    const std::string& configFile, const nlohmann::json& cfg)
{
    const auto cfgDir=configDirectory(configFile);
    auto problem=loadNewtonProblem(configFile,cfg);
    DDStateCliScope stateScope(problem,cfg,cfgDir);
    const auto state=readExternalState(cfgDir,cfg,problem.mesh.numNodes());
    const auto model=makeNewtonSolver(problem).exportPoissonArithmeticModel(state);
    const std::filesystem::path output=resolvePath(cfgDir,cfg.at("output_model_json").get<std::string>());
    if(std::filesystem::exists(output))
        throw std::runtime_error("Poisson arithmetic model output must be new");
    std::ofstream out(output);out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<model.dump()<<'\n';
    return {{"read_only",true},{"qualified",false},{"accepted_updates",0},
        {"nodes",problem.mesh.numNodes()},{"output_model_json",output.string()}};
}

void writeNewtonStepProbeCsv(const std::filesystem::path& path,
                             const vela::DeviceMesh& mesh,
                             const vela::DopingModel& doping,
                             const vela::DDSolution& state,
                             const vela::NewtonStepEvaluation& step,
                             const vela::UnitScalingConfig& scaling)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write Newton step probe CSV: " + path.string());
    out << std::setprecision(17);
    out << "node_id,x,y,psi,phin,phip,delta_psi_V,delta_phin_V,delta_phip_V,"
        << "delta_psi_minus_phin_V,delta_phip_minus_psi_V,"
        << "trial_psi,trial_phin,trial_phip,trial_electron_density_m3,trial_hole_density_m3,"
        << "psi_residual,phin_residual,phip_residual,"
        << "trial_psi_residual,trial_phin_residual,trial_phip_residual,"
        << "donors_m3,acceptors_m3,net_doping_m3,ni_eff_m3,"
        << "raw_delta_psi_V,raw_delta_phin_V,raw_delta_phip_V,"
        << "raw_linear_defect_psi,raw_linear_defect_phin,raw_linear_defect_phip,"
        << "capped_linear_defect_psi,capped_linear_defect_phin,capped_linear_defect_phip,"
        << "raw_backward_psi,raw_backward_phin,raw_backward_phip,"
        << "capped_backward_psi,capped_backward_phin,capped_backward_phip,"
        << "direction_analytic_psi,direction_analytic_phin,direction_analytic_phip,"
        << "direction_fd_psi,direction_fd_phin,direction_fd_phip,free_electron_row,free_hole_row\n";
    const int n = static_cast<int>(mesh.numNodes());
    for (int i = 0; i < n; ++i) {
        const auto nodeId = static_cast<vela::Index>(i);
        const vela::Node& node = mesh.getNode(nodeId);
        const vela::PhysicalUnitSystem& units = scaling.unitSystem();
        out << nodeId << ','
            << node.x << ','
            << node.y << ','
            << state.psi(i) << ','
            << state.phin(i) << ','
            << state.phip(i) << ','
            << step.deltaPsi(i) << ','
            << step.deltaPhin(i) << ','
            << step.deltaPhip(i) << ','
            << (step.deltaPsi(i) - step.deltaPhin(i)) << ','
            << (step.deltaPhip(i) - step.deltaPsi(i)) << ','
            << step.trialSolution.psi(i) << ','
            << step.trialSolution.phin(i) << ','
            << step.trialSolution.phip(i) << ','
            << units.internalConcentrationToM3(step.trialSolution.n(i)) << ','
            << units.internalConcentrationToM3(step.trialSolution.p(i)) << ','
            << step.residual.raw(i) << ','
            << step.residual.raw(n + i) << ','
            << step.residual.raw(2 * n + i) << ','
            << step.trialResidual.raw(i) << ','
            << step.trialResidual.raw(n + i) << ','
            << step.trialResidual.raw(2 * n + i) << ','
            << units.internalConcentrationToM3(doping.donors(nodeId)) << ','
            << units.internalConcentrationToM3(doping.acceptors(nodeId)) << ','
            << units.internalConcentrationToM3(doping.netDoping(nodeId)) << ','
            << units.internalConcentrationToM3(
                   step.residual.intrinsicDensity[static_cast<std::size_t>(nodeId)])
            << ',' << step.rawDeltaPsi(i) << ',' << step.rawDeltaPhin(i) << ',' << step.rawDeltaPhip(i);
        for (const auto* values : {&step.rawLinearDefect, &step.cappedLinearDefect,
                &step.rawLinearBackwardErrors, &step.cappedLinearBackwardErrors,
                &step.directionalAnalyticChange, &step.directionalFiniteDifferenceChange})
            out << ',' << (*values)(i) << ',' << (*values)(n+i) << ',' << (*values)(2*n+i);
        out << ',' << step.freeElectronRows(i) << ',' << step.freeHoleRows(i) << '\n';
    }
}

#ifdef VELA_ENABLE_HDF5_STATE
std::string densityFileHash(const std::filesystem::path& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot fingerprint density probe input or output");
    return vela::stateSha256(std::string(std::istreambuf_iterator<char>(input), {}));
}

nlohmann::json densityBinding(const std::string& configFile, nlohmann::json cfg)
{
    const auto& metadata = *vela::activeDDStateArchiveMetadata();
    const auto state = resolvePath(configDirectory(configFile), cfg.at("state_file").get<std::string>());
    // Retain all physical settings, including the complete biased contacts list.
    for (const char* key : {"simulation_type", "contact", "linear_system_output_profile",
                            "linear_system_output_dir", "output_csv", "residual_output_csv",
                            "density_flux_output_csv", "carrier_term_probe"})
        cfg.erase(key);
    return {{"identity", {{"state_sha256", densityFileHash(state)},
                          {"mesh_sha256", metadata.at("mesh_sha256")},
                          {"inputs", metadata.at("input_file_sha256")},
                          {"configuration_sha256", vela::stateSha256(cfg.dump())}}},
            {"config_file_sha256", densityFileHash(configFile)}};
}
#endif

nlohmann::json runNewtonLinearSystemProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    const std::string outputProfile = cfg.value("linear_system_output_profile", "full");
    if (outputProfile != "full" && outputProfile != "solve_only" &&
        outputProfile != "frozen_population")
        throw std::runtime_error(
            "linear_system_output_profile must be full, solve_only, or frozen_population");
    const auto cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    problem.newton.diagnosticFreezeTransportQfMobility = cfg.value("diagnostic_freeze_transport_qf_mobility", false);
    DDStateCliScope stateScope(problem, cfg, cfgDir);
    const auto state = [&] {
        // A restart can legitimately change bias. A baseline must reproduce the
        // accepted stage, including fixed contacts and all physical inputs.
        if (!cfg.contains("accepted_stage_file"))
            return readExternalState(cfgDir, cfg, problem.mesh.numNodes());
#ifdef VELA_ENABLE_HDF5_STATE
        if (outputProfile != "frozen_population")
            throw std::invalid_argument("accepted_stage_file requires frozen_population");
        const auto& expected = *vela::activeDDStateArchiveMetadata();
        const auto archive = vela::readStateArchive(
            resolvePath(cfgDir, cfg.at("state_file").get<std::string>()), problem.mesh.numNodes(),
            expected.at("mesh_sha256").get<std::string>());
        const auto& saved = archive.metadata;
        const auto contact = cfg.at("contact").get<std::string>();
        if (saved.at("state_role") != "accepted" || saved.at("state_variables") != "potential_density" ||
            saved.at("bias_contact") != contact || saved.at("bias_V") != problem.biases.at(contact) ||
            saved.at("contact_biases_V") != expected.at("contact_biases_V"))
            throw std::invalid_argument("Frozen population checkpoint does not match accepted contact biases");
        std::ifstream stage(resolvePath(cfgDir, cfg.at("accepted_stage_file").get<std::string>()));
        if (!stage)
            throw std::invalid_argument("Cannot read accepted population stage");
        const auto source = vela::canonicalizeDeck(nlohmann::json::parse(stage));
        if (saved.at("source_config_sha256") != vela::stateSha256(source.dump()) ||
            saved.at("potential_origin_V") != expected.at("potential_origin_V") ||
            saved.at("input_file_sha256") != expected.at("input_file_sha256"))
            throw std::invalid_argument("Frozen population checkpoint does not match stage inputs");
        if (cfg.contains("expected_terminal_row_sha256") &&
            (!saved.contains("terminal_row_sha256") ||
             saved.at("terminal_row_sha256") != cfg.at("expected_terminal_row_sha256")))
            throw std::invalid_argument("Terminal row does not match accepted population checkpoint");
        return vela::restoreDDSolution(archive, problem.newton.inputScaling);
#else
        throw std::invalid_argument("Accepted population stages require HDF5 state support");
#endif
    }();
    const auto solver = makeNewtonSolver(problem);
    const std::filesystem::path directory = resolvePath(cfgDir, cfg.at("linear_system_output_dir").get<std::string>());
    const auto createOutputDirectory = [&] {
        if (!std::filesystem::create_directory(directory))
            throw std::runtime_error("linear-system output directory must be new");
    };
    const auto writeMatrix = [&](const char* name, const vela::SparseMatrixd& matrix) {
        std::ofstream out(directory / name);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << std::setprecision(17) << "%%MatrixMarket matrix coordinate real general\n"
            << matrix.rows() << ' ' << matrix.cols() << ' ' << matrix.nonZeros() << '\n';
        for (int col = 0; col < matrix.outerSize(); ++col)
            for (vela::SparseMatrixd::InnerIterator it(matrix, col); it; ++it)
                out << it.row()+1 << ' ' << it.col()+1 << ' ' << it.value() << '\n';
    };
    if (outputProfile == "frozen_population") {
        if (problem.newton.stateVariables != "potential_density")
            throw std::invalid_argument("frozen_population requires potential_density coordinates");
        const auto contact = cfg.at("contact").get<std::string>();
        const auto bias = problem.biases.at(contact);
        vela::SparseMatrixd matrix;
        vela::VectorXd packed, rhs;
        auto evaluated = state;
        const bool compensated = problem.newton.compensatedPopulationState;
        double potentialScale = 1.;
        if (compensated) {
            auto frozen = solver.frozenCompensatedPopulation(state);
            matrix = std::move(frozen.physicalJacobian);
            rhs = -frozen.residual;
            potentialScale = frozen.potentialScale;
            packed.resize(rhs.size());
            packed << state.psi, state.n, state.p;
        } else {
            if (state.populationLow.size())
                throw std::invalid_argument("Compensated checkpoint requires compensated population settings");
            const auto system = solver.makeArclengthSystem(contact, 1e-4, false, &state);
            packed = solver.packArclengthState(state, &state);
            matrix = system.jacobian(packed, bias);
            rhs = -system.residual(packed, bias);
            evaluated = solver.unpackArclengthState(packed, &state);
        }
        const auto count = evaluated.psi.size();
        const auto& units = problem.newton.inputScaling.unitSystem();
        createOutputDirectory();
        writeMatrix("physical.mtx", matrix);
        std::ofstream out(directory / "vectors.csv");
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << "index,packed,rhs,potential_V,electrons_m3,holes_m3"
            << (compensated ? ",state_low,column_scale" : "") << '\n' << std::setprecision(17);
        for (Eigen::Index i = 0; i < rhs.size(); ++i) {
            const auto node = i % count;
            out << i << ',' << packed(i) << ',' << rhs(i) << ',' << evaluated.psi(node) << ','
                << units.internalConcentrationToM3(evaluated.n(node)) << ','
                << units.internalConcentrationToM3(evaluated.p(node));
            if (compensated)
                out << ',' << state.populationLow[i] << ',' << (i < count ? potentialScale : packed[i]);
            out << '\n';
        }
        out.close();
#ifdef VELA_ENABLE_HDF5_STATE
        if (cfg.contains("state_file")) {
            auto binding = densityBinding(configFile, cfg);
            for (const auto* name : {"physical.mtx", "vectors.csv"})
                binding["artifacts"][name] = densityFileHash(directory / name);
            std::ofstream manifest(directory / "binding.json");
            manifest.exceptions(std::ios::failbit | std::ios::badbit);
            manifest << binding.dump(2);
            manifest.close();
        }
#endif
        return {{"accepted_updates", 0}, {"qualified", false}, {"output_profile", outputProfile},
                {"output_directory", directory.string()}, {"bias_V", bias}};
    }
    const auto result = solver.evaluateLinearSystem(state);
    createOutputDirectory();
    if (outputProfile == "full") {
        writeMatrix("physical.mtx", result.physicalJacobian);
        writeMatrix("regularized.mtx", result.regularizedJacobian);
    }
    writeMatrix("stabilized.mtx", result.solveMatrix);
    std::ofstream out(directory / "vectors.csv");
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << std::setprecision(17) << "index,residual,solve_rhs,direction_internal,direction_V\n";
    for (int i=0; i<result.residual.size(); ++i)
        out << i << ',' << result.residual(i) << ',' << result.solveRhs(i) << ','
            << result.direction(i) << ',' << result.direction(i)*result.potentialScale << '\n';
    return {{"accepted_updates", 0}, {"qualified", false}, {"output_profile", outputProfile},
        {"potential_scale", result.potentialScale}, {"replacement_rows", result.replacementRows},
        {"direction_norm", result.direction.norm()}, {"output_directory", directory.string()}};
}

#include "LoadLineIterationProbe.inl"

nlohmann::json runNewtonStepProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state = readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const vela::NewtonStepEvaluation step = solver.evaluateStep(
        state, cfg.value("directional_audit_scale", 0.0));
    writeNewtonStepProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh,
        problem.doping,
        state,
        step,
        problem.newton.inputScaling);

    return {
        {"nodes", problem.mesh.numNodes()},
        {"scaled_state", step.residual.scaledState},
        {"potential_scale", step.residual.potentialScale},
        {"directional_audit_scale", step.directionalAuditScale},
        {"raw_linear_backward_max", step.rawLinearBackwardErrors.maxCoeff()},
        {"capped_linear_backward_max", step.cappedLinearBackwardErrors.maxCoeff()},
        {"raw_step_norm", step.rawStepNorm},
        {"step_norm", step.stepNorm},
        {"block_residuals", {
            {"psi", step.residual.blockNorms.psi},
            {"phin", step.residual.blockNorms.phin},
            {"phip", step.residual.blockNorms.phip},
            {"combined", step.residual.blockNorms.combined},
        }},
        {"trial_block_residuals", {
            {"psi", step.trialResidual.blockNorms.psi},
            {"phin", step.trialResidual.blockNorms.phin},
            {"phip", step.trialResidual.blockNorms.phip},
            {"combined", step.trialResidual.blockNorms.combined},
        }},
    };
}

std::vector<bool> contactNodeMask(const vela::DeviceMesh& mesh)
{
    std::vector<bool> mask(static_cast<std::size_t>(mesh.numNodes()), false);
    for (const auto& contact : mesh.contacts()) {
        for (const vela::Index nodeId : contact.node_ids) {
            if (nodeId < mask.size())
                mask[static_cast<std::size_t>(nodeId)] = true;
        }
    }
    return mask;
}

void writeNewtonFeedbackSubstitutionProbeCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const vela::DDSolution& state,
    const vela::DDSolution& replacement,
    const std::vector<vela::NewtonFeedbackSubstitutionEvaluation>& evaluations,
    const vela::UnitScalingConfig& scaling)
{
    std::ofstream out(path);
    if (!out.is_open()) {
        throw std::runtime_error(
            "Cannot write Newton feedback-substitution probe CSV: " + path.string());
    }
    out << std::setprecision(17);
    out << "variant,node_id,x,y,is_contact,"
        << "baseline_phin_V,baseline_phip_V,replacement_phin_V,replacement_phip_V,"
        << "replacement_electron_density_m3,replacement_hole_density_m3,"
        << "psi_residual,electron_residual,hole_residual,"
        << "desired_psi_residual,desired_electron_residual,desired_hole_residual,"
        << "delta_psi_V,delta_phin_V,delta_phip_V,"
        << "trial_phin_V,trial_phip_V,"
        << "carrier_only_delta_phin_V,carrier_only_delta_phip_V,"
        << "carrier_only_trial_phin_V,carrier_only_trial_phip_V,"
        << "production_trial_psi_residual,production_trial_electron_residual,"
        << "production_trial_hole_residual,"
        << "electron_flux,electron_recombination,electron_impact,electron_gauge,"
        << "electron_boundary,electron_term_sum,electron_closure_error,"
        << "hole_flux,hole_recombination,hole_impact,hole_gauge,hole_boundary,"
        << "hole_term_sum,hole_closure_error\n";
    const int n = static_cast<int>(mesh.numNodes());
    const std::vector<bool> contacts = contactNodeMask(mesh);
    const auto& units = scaling.unitSystem();
    for (const auto& evaluation : evaluations) {
        if (evaluation.carrierTerms.size() != static_cast<std::size_t>(n))
            throw std::runtime_error("feedback-substitution carrier-term support mismatch.");
        for (int i = 0; i < n; ++i) {
            const auto nodeId = static_cast<vela::Index>(i);
            const vela::Node& node = mesh.getNode(nodeId);
            const auto& term = evaluation.carrierTerms[static_cast<std::size_t>(i)];
            const vela::Real electronTermSum =
                term.electronFlux + term.electronRecombination +
                term.electronImpact + term.electronGauge + term.electronBoundary;
            const vela::Real holeTermSum =
                term.holeFlux + term.holeRecombination +
                term.holeImpact + term.holeGauge + term.holeBoundary;
            const vela::Real electronResidual = evaluation.residual.raw(n + i);
            const vela::Real holeResidual = evaluation.residual.raw(2 * n + i);
            out << evaluation.variant << ','
                << nodeId << ','
                << node.x << ','
                << node.y << ','
                << static_cast<int>(contacts[static_cast<std::size_t>(i)]) << ','
                << state.phin(i) << ','
                << state.phip(i) << ','
                << replacement.phin(i) << ','
                << replacement.phip(i) << ','
                << units.internalConcentrationToM3(replacement.n(i)) << ','
                << units.internalConcentrationToM3(replacement.p(i)) << ','
                << evaluation.residual.raw(i) << ','
                << electronResidual << ','
                << holeResidual << ','
                << evaluation.desiredResidual(i) << ','
                << evaluation.desiredResidual(n + i) << ','
                << evaluation.desiredResidual(2 * n + i) << ','
                << evaluation.deltaPsi(i) << ','
                << evaluation.deltaPhin(i) << ','
                << evaluation.deltaPhip(i) << ','
                << state.phin(i) + evaluation.deltaPhin(i) << ','
                << state.phip(i) + evaluation.deltaPhip(i) << ','
                << evaluation.carrierOnlyDeltaPhin(i) << ','
                << evaluation.carrierOnlyDeltaPhip(i) << ','
                << state.phin(i) + evaluation.carrierOnlyDeltaPhin(i) << ','
                << state.phip(i) + evaluation.carrierOnlyDeltaPhip(i) << ','
                << evaluation.productionTrialResidual.raw(i) << ','
                << evaluation.productionTrialResidual.raw(n + i) << ','
                << evaluation.productionTrialResidual.raw(2 * n + i) << ','
                << term.electronFlux << ','
                << term.electronRecombination << ','
                << term.electronImpact << ','
                << term.electronGauge << ','
                << term.electronBoundary << ','
                << electronTermSum << ','
                << electronTermSum - electronResidual << ','
                << term.holeFlux << ','
                << term.holeRecombination << ','
                << term.holeImpact << ','
                << term.holeGauge << ','
                << term.holeBoundary << ','
                << holeTermSum << ','
                << holeTermSum - holeResidual
                << '\n';
        }
    }
}

nlohmann::json runNewtonFeedbackSubstitutionProbe(
    const std::string& configFile,
    const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::DDSolution replacement = readFeedbackReplacementState(
        cfgDir,
        cfg,
        problem.mesh.numNodes(),
        problem.newton.inputScaling);
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const auto evaluations =
        solver.evaluateFeedbackSubstitutions(state, replacement);
    writeNewtonFeedbackSubstitutionProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh,
        state,
        replacement,
        evaluations,
        problem.newton.inputScaling);

    nlohmann::json variants = nlohmann::json::array();
    for (const auto& evaluation : evaluations) {
        variants.push_back({
            {"variant", evaluation.variant},
            {"replaces_density", evaluation.replacesDensity},
            {"replaces_quasi_fermi", evaluation.replacesQuasiFermi},
            {"raw_step_norm", evaluation.rawStepNorm},
            {"step_norm", evaluation.stepNorm},
            {"carrier_only_raw_step_norm", evaluation.carrierOnlyRawStepNorm},
            {"carrier_only_step_norm", evaluation.carrierOnlyStepNorm},
            {"block_residuals", blockResidualsJson(evaluation.residual.blockNorms)},
            {"production_trial_block_residuals",
             blockResidualsJson(evaluation.productionTrialResidual.blockNorms)},
        });
    }
    return {
        {"nodes", problem.mesh.numNodes()},
        {"variants", variants},
        {"contract", {
            {"baseline_state", "converged_vela_avalanche_on_exact_state"},
            {"replacement_state", "sentaurus_avalanche_on_exact_state"},
            {"jacobian", "single_production_baseline_jacobian"},
            {"boundary_rows", "baseline_preserved"},
            {"substitution", "frozen_residual_operator_inputs"},
            {"production_defaults_changed", false},
        }},
    };
}

void writeNewtonPoissonQfpCrossBlockCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const vela::DDSolution& state,
    const vela::DDSolution& replacement,
    const vela::NewtonPoissonQfpCrossBlockEvaluation& evaluation)
{
    std::ofstream out(path);
    if (!out.is_open()) {
        throw std::runtime_error(
            "Cannot write Poisson-QFP cross-block probe CSV: " + path.string());
    }
    out << std::setprecision(17);
    out << "node_id,x,y,is_contact,baseline_phin_V,baseline_phip_V,"
        << "replacement_phin_V,replacement_phip_V,target_delta_phin_V,"
        << "target_delta_phip_V,psi_residual,electron_residual,hole_residual,"
        << "independent_delta_psi_V,independent_delta_phin_V,"
        << "independent_delta_phip_V,no_psi_qfp_delta_psi_V,"
        << "no_psi_qfp_delta_phin_V,no_psi_qfp_delta_phip_V,"
        << "no_qfp_psi_delta_psi_V,no_qfp_psi_delta_phin_V,"
        << "no_qfp_psi_delta_phip_V,schur_delta_psi_V,schur_delta_phin_V,"
        << "schur_delta_phip_V,full_raw_delta_psi_V,full_raw_delta_phin_V,"
        << "full_raw_delta_phip_V,full_capped_delta_psi_V,"
        << "full_capped_delta_phin_V,full_capped_delta_phip_V,"
        << "psi_qfp_product,qfp_psi_electron_product,qfp_psi_hole_product,"
        << "full_minus_independent_delta_phin_V,"
        << "full_minus_independent_delta_phip_V,"
        << "qfp_fd_direction_phin_V,qfp_fd_direction_phip_V,"
        << "psi_fd_direction_V,B_directional_analytic,"
        << "B_directional_finite_difference,C_directional_electron_analytic,"
        << "C_directional_electron_finite_difference,"
        << "C_directional_hole_analytic,"
        << "C_directional_hole_finite_difference,"
        << "leave_out_transport_boundary_delta_phin_V,"
        << "leave_out_transport_boundary_delta_phip_V,"
        << "leave_out_srh_auger_delta_phin_V,"
        << "leave_out_srh_auger_delta_phip_V,"
        << "leave_out_sg_avalanche_delta_phin_V,"
        << "leave_out_sg_avalanche_delta_phip_V,"
        << "only_transport_boundary_delta_phin_V,"
        << "only_transport_boundary_delta_phip_V,"
        << "only_srh_auger_delta_phin_V,"
        << "only_srh_auger_delta_phip_V,"
        << "only_sg_avalanche_delta_phin_V,"
        << "only_sg_avalanche_delta_phip_V\n";
    const int n = static_cast<int>(mesh.numNodes());
    const std::vector<bool> contacts = contactNodeMask(mesh);
    const auto& transport = evaluation.loopComponents.at(0);
    const auto& recombination = evaluation.loopComponents.at(1);
    const auto& avalanche = evaluation.loopComponents.at(2);
    for (int i = 0; i < n; ++i) {
        const auto nodeId = static_cast<vela::Index>(i);
        const vela::Node& node = mesh.getNode(nodeId);
        out << nodeId << ','
            << node.x << ','
            << node.y << ','
            << static_cast<int>(contacts[static_cast<std::size_t>(i)]) << ','
            << state.phin(i) << ','
            << state.phip(i) << ','
            << replacement.phin(i) << ','
            << replacement.phip(i) << ','
            << evaluation.targetDeltaPhin(i) << ','
            << evaluation.targetDeltaPhip(i) << ','
            << evaluation.residual.raw(i) << ','
            << evaluation.residual.raw(n + i) << ','
            << evaluation.residual.raw(2 * n + i) << ','
            << evaluation.independentDeltaPsi(i) << ','
            << evaluation.independentDeltaPhin(i) << ','
            << evaluation.independentDeltaPhip(i) << ','
            << evaluation.noPsiQfpDeltaPsi(i) << ','
            << evaluation.noPsiQfpDeltaPhin(i) << ','
            << evaluation.noPsiQfpDeltaPhip(i) << ','
            << evaluation.noQfpPsiDeltaPsi(i) << ','
            << evaluation.noQfpPsiDeltaPhin(i) << ','
            << evaluation.noQfpPsiDeltaPhip(i) << ','
            << evaluation.schurDeltaPsi(i) << ','
            << evaluation.schurDeltaPhin(i) << ','
            << evaluation.schurDeltaPhip(i) << ','
            << evaluation.fullRawDeltaPsi(i) << ','
            << evaluation.fullRawDeltaPhin(i) << ','
            << evaluation.fullRawDeltaPhip(i) << ','
            << evaluation.fullCappedDeltaPsi(i) << ','
            << evaluation.fullCappedDeltaPhin(i) << ','
            << evaluation.fullCappedDeltaPhip(i) << ','
            << evaluation.psiQfpProduct(i) << ','
            << evaluation.qfpPsiProduct(i) << ','
            << evaluation.qfpPsiProduct(n + i) << ','
            << evaluation.fullRawDeltaPhin(i)
                - evaluation.independentDeltaPhin(i) << ','
            << evaluation.fullRawDeltaPhip(i)
                - evaluation.independentDeltaPhip(i)
            << ',' << evaluation.qfpFiniteDifferenceDirectionPhin(i)
            << ',' << evaluation.qfpFiniteDifferenceDirectionPhip(i)
            << ',' << evaluation.psiFiniteDifferenceDirection(i)
            << ',' << evaluation.analyticPsiQfpDirectionalDerivative(i)
            << ',' << evaluation.finiteDifferencePsiQfpDirectionalDerivative(i)
            << ',' << evaluation.analyticQfpPsiDirectionalDerivative(i)
            << ',' << evaluation.finiteDifferenceQfpPsiDirectionalDerivative(i)
            << ',' << evaluation.analyticQfpPsiDirectionalDerivative(n + i)
            << ',' << evaluation.finiteDifferenceQfpPsiDirectionalDerivative(n + i)
            << ',' << transport.leaveOutDeltaPhin(i)
            << ',' << transport.leaveOutDeltaPhip(i)
            << ',' << recombination.leaveOutDeltaPhin(i)
            << ',' << recombination.leaveOutDeltaPhip(i)
            << ',' << avalanche.leaveOutDeltaPhin(i)
            << ',' << avalanche.leaveOutDeltaPhip(i)
            << ',' << transport.onlyDeltaPhin(i)
            << ',' << transport.onlyDeltaPhip(i)
            << ',' << recombination.onlyDeltaPhin(i)
            << ',' << recombination.onlyDeltaPhip(i)
            << ',' << avalanche.onlyDeltaPhin(i)
            << ',' << avalanche.onlyDeltaPhip(i)
            << '\n';
    }
}

void writeJacobianBlockEntries(
    std::ofstream& out,
    const std::string& name,
    const vela::SparseMatrixd& block,
    int rowOffset,
    int columnOffset)
{
    for (int column = 0; column < block.outerSize(); ++column) {
        for (vela::SparseMatrixd::InnerIterator it(block, column); it; ++it) {
            out << name << ','
                << it.row() << ','
                << it.col() << ','
                << rowOffset + it.row() << ','
                << columnOffset + it.col() << ','
                << it.value() << '\n';
        }
    }
}

void writeNewtonPoissonQfpJacobianBlocksCsv(
    const std::filesystem::path& path,
    const vela::NewtonPoissonQfpCrossBlockEvaluation& evaluation,
    int nodeCount)
{
    std::ofstream out(path);
    if (!out.is_open()) {
        throw std::runtime_error(
            "Cannot write Poisson-QFP Jacobian block CSV: " + path.string());
    }
    out << std::setprecision(17);
    out << "block,row_local,col_local,row_global,col_global,value\n";
    writeJacobianBlockEntries(
        out, "J_psi_psi", evaluation.jacobianPsiPsi, 0, 0);
    writeJacobianBlockEntries(
        out, "J_psi_qfp", evaluation.jacobianPsiQfp, 0, nodeCount);
    writeJacobianBlockEntries(
        out, "J_qfp_psi", evaluation.jacobianQfpPsi, nodeCount, 0);
    writeJacobianBlockEntries(
        out, "J_qfp_qfp", evaluation.jacobianQfpQfp, nodeCount, nodeCount);
}

nlohmann::json matrixConditionJson(
    const vela::NewtonMatrixConditionEstimate& condition)
{
    return {
        {"rows", condition.rows},
        {"columns", condition.columns},
        {"numerical_rank", condition.numericalRank},
        {"largest_singular_value", condition.largestSingularValue},
        {"smallest_resolved_singular_value",
         condition.smallestResolvedSingularValue},
        {"resolved_condition_number", condition.resolvedConditionNumber},
    };
}

void writeNewtonPoissonQfpSchurLoopCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const vela::NewtonPoissonQfpCrossBlockEvaluation& evaluation)
{
    std::ofstream out(path);
    if (!out.is_open()) {
        throw std::runtime_error(
            "Cannot write Poisson-QFP Schur-loop CSV: " + path.string());
    }
    out << std::setprecision(17);
    out << "matrix,component,row_carrier,row_node,row_x,row_y,"
        << "col_variable,col_carrier,col_node,col_x,col_y,value,sign\n";
    const int n = static_cast<int>(mesh.numNodes());
    const auto writeEntries =
        [&](const std::string& matrixName,
            const std::string& componentName,
            const vela::SparseMatrixd& matrix,
            bool qfpColumns) {
            for (int column = 0; column < matrix.outerSize(); ++column) {
                for (vela::SparseMatrixd::InnerIterator it(
                         matrix, column);
                     it;
                     ++it) {
                    const int rowNode = it.row() % n;
                    const int colNode = it.col() % n;
                    const vela::Node& row =
                        mesh.getNode(static_cast<vela::Index>(rowNode));
                    const vela::Node& columnNode =
                        mesh.getNode(static_cast<vela::Index>(colNode));
                    const std::string rowCarrier =
                        it.row() < n ? "electron" : "hole";
                    const std::string colCarrier = !qfpColumns
                        ? ""
                        : (it.col() < n ? "electron" : "hole");
                    const double value = it.value();
                    out << matrixName << ','
                        << componentName << ','
                        << rowCarrier << ','
                        << rowNode << ','
                        << row.x << ','
                        << row.y << ','
                        << (qfpColumns ? "qfp" : "psi") << ','
                        << colCarrier << ','
                        << colNode << ','
                        << columnNode.x << ','
                        << columnNode.y << ','
                        << value << ','
                        << (value > 0.0 ? "positive"
                                        : (value < 0.0 ? "negative" : "zero"))
                        << '\n';
                }
            }
        };
    writeEntries(
        "C_Ainv_B", "all", evaluation.effectiveSchurLoop, true);
    for (const auto& component : evaluation.loopComponents) {
        writeEntries(
            "C_component",
            component.name,
            component.jacobianQfpPsi,
            false);
        writeEntries(
            "C_Ainv_B_component",
            component.name,
            component.effectiveLoop,
            true);
    }
}

nlohmann::json runNewtonPoissonQfpCrossBlockProbe(
    const std::string& configFile,
    const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::DDSolution replacement = readFeedbackReplacementState(
        cfgDir,
        cfg,
        problem.mesh.numNodes(),
        problem.newton.inputScaling);
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const bool computeConditionEstimates =
        cfg.value("compute_condition_estimates", true);
    const auto evaluation =
        solver.evaluatePoissonQfpCrossBlockDecomposition(
            state, replacement, computeConditionEstimates);
    const std::filesystem::path outputPath =
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>());
    const std::filesystem::path blockPath = cfg.contains("jacobian_blocks_csv")
        ? std::filesystem::path(
            resolvePath(cfgDir, cfg.at("jacobian_blocks_csv").get<std::string>()))
        : outputPath.parent_path() /
            (outputPath.stem().string() + "_jacobian_blocks.csv");
    const std::filesystem::path schurLoopPath = cfg.contains("schur_loop_csv")
        ? std::filesystem::path(
            resolvePath(cfgDir, cfg.at("schur_loop_csv").get<std::string>()))
        : outputPath.parent_path() /
            (outputPath.stem().string() + "_schur_loop.csv");
    writeNewtonPoissonQfpCrossBlockCsv(
        outputPath, problem.mesh, state, replacement, evaluation);
    writeNewtonPoissonQfpJacobianBlocksCsv(
        blockPath,
        evaluation,
        static_cast<int>(problem.mesh.numNodes()));
    writeNewtonPoissonQfpSchurLoopCsv(
        schurLoopPath, problem.mesh, evaluation);

    nlohmann::json componentNorms = nlohmann::json::object();
    for (const auto& component : evaluation.loopComponents) {
        componentNorms[component.name] = {
            {"J_qfp_psi_norm", component.jacobianQfpPsi.norm()},
            {"C_Ainv_B_norm", component.effectiveLoop.norm()},
        };
    }

    nlohmann::json result = {
        {"nodes", problem.mesh.numNodes()},
        {"output_csv", outputPath.string()},
        {"jacobian_blocks_csv", blockPath.string()},
        {"schur_loop_csv", schurLoopPath.string()},
        {"jacobian_block_norms", {
            {"J_psi_psi", evaluation.jacobianPsiPsiNorm},
            {"J_psi_qfp", evaluation.jacobianPsiQfpNorm},
            {"J_qfp_psi", evaluation.jacobianQfpPsiNorm},
            {"J_qfp_qfp", evaluation.jacobianQfpQfpNorm},
        }},
        {"full_linear_closure_norm", evaluation.fullLinearClosureNorm},
        {"schur_closure_norm", evaluation.schurClosureNorm},
        {"schur_relative_closure", evaluation.schurRelativeClosure},
        {"loop_component_closure_norm",
         evaluation.loopComponentClosureNorm},
        {"loop_component_norms", componentNorms},
        {"condition_estimates_computed", computeConditionEstimates},
        {"directional_derivative_check", {
            {"relative_step",
             evaluation.finiteDifferenceRelativeStep},
            {"J_psi_qfp_relative_error",
             evaluation.psiQfpDirectionalDerivativeRelativeError},
            {"J_psi_qfp_analytic_norm",
             evaluation.analyticPsiQfpDirectionalDerivative.norm()},
            {"J_psi_qfp_finite_difference_norm",
             evaluation.finiteDifferencePsiQfpDirectionalDerivative.norm()},
            {"J_qfp_psi_relative_error",
             evaluation.qfpPsiDirectionalDerivativeRelativeError},
            {"J_qfp_psi_analytic_norm",
             evaluation.analyticQfpPsiDirectionalDerivative.norm()},
            {"J_qfp_psi_finite_difference_norm",
             evaluation.finiteDifferenceQfpPsiDirectionalDerivative.norm()},
            {"residual", "production_baseline"},
            {"scheme", "double_symmetric"},
        }},
        {"contract", {
            {"residual", "qfp_only_frozen_substitution"},
            {"jacobian", "single_production_baseline_jacobian"},
            {"partition", "psi_vs_electron_and_hole_qfp"},
            {"effective_loop", "C_A_inverse_B"},
            {"model_components", {
                "transport_boundary",
                "srh_auger",
                "sg_avalanche",
            }},
            {"counterfactuals", {
                "independent_blocks",
                "remove_J_psi_qfp",
                "remove_J_qfp_psi",
                "full_schur",
            }},
            {"boundary_rows", "baseline_preserved"},
            {"production_defaults_changed", false},
        }},
    };
    if (computeConditionEstimates) {
        result["condition_estimates"] = {
            {"J_psi_psi",
             matrixConditionJson(evaluation.jacobianPsiPsiCondition)},
            {"J_psi_psi_l2_equilibrated",
             matrixConditionJson(
                 evaluation.jacobianPsiPsiEquilibratedCondition)},
            {"J_qfp_qfp",
             matrixConditionJson(evaluation.jacobianQfpQfpCondition)},
            {"J_qfp_qfp_l2_equilibrated",
             matrixConditionJson(
                 evaluation.jacobianQfpQfpEquilibratedCondition)},
            {"schur", matrixConditionJson(evaluation.schurCondition)},
            {"schur_l2_equilibrated",
             matrixConditionJson(evaluation.schurEquilibratedCondition)},
            {"C_Ainv_B",
             matrixConditionJson(evaluation.effectiveSchurLoopCondition)},
        };
    }
    return result;
}

bool coordinateInRange(const nlohmann::json& direction,
                       const std::string& axis,
                       vela::Real value)
{
    const std::string minKey = axis + "_min";
    const std::string maxKey = axis + "_max";
    const std::string minUmKey = axis + "_min_um";
    const std::string maxUmKey = axis + "_max_um";
    if (direction.contains(minKey) && value < direction.at(minKey).get<vela::Real>())
        return false;
    if (direction.contains(maxKey) && value > direction.at(maxKey).get<vela::Real>())
        return false;
    if (direction.contains(minUmKey) && value < 1.0e-6 * direction.at(minUmKey).get<vela::Real>())
        return false;
    if (direction.contains(maxUmKey) && value > 1.0e-6 * direction.at(maxUmKey).get<vela::Real>())
        return false;
    return true;
}

struct JvpProbeDirection {
    std::string name;
    std::string mode;
    vela::Real amplitude_V = 0.0;
    vela::DDSolution perturbation;
    int selectedNodes = 0;
    std::vector<vela::Index> selectedNodeIds;
};

JvpProbeDirection makeJvpProbeDirection(const vela::DeviceMesh& mesh,
                                        const nlohmann::json& direction)
{
    JvpProbeDirection probe;
    probe.name = direction.at("name").get<std::string>();
    probe.mode = direction.at("mode").get<std::string>();
    probe.amplitude_V = direction.value("amplitude_V", 1.0e-6);
    if (!std::isfinite(probe.amplitude_V) || probe.amplitude_V == 0.0)
        throw std::invalid_argument("newton_jvp_probe direction amplitude_V must be finite and non-zero.");

    const int n = static_cast<int>(mesh.numNodes());
    probe.perturbation.psi = vela::VectorXd::Zero(n);
    probe.perturbation.phin = vela::VectorXd::Zero(n);
    probe.perturbation.phip = vela::VectorXd::Zero(n);

    std::vector<bool> selected(static_cast<std::size_t>(n), true);
    if (direction.contains("node_ids")) {
        std::fill(selected.begin(), selected.end(), false);
        const int indexBase = direction.value("node_index_base", 0);
        if (indexBase != 0 && indexBase != 1) {
            throw std::invalid_argument(
                "newton_jvp_probe node_index_base must be 0 or 1.");
        }
        for (const auto& encoded : direction.at("node_ids")) {
            const auto decoded = encoded.get<long long>() - indexBase;
            if (decoded < 0 || decoded >= n) {
                throw std::out_of_range(
                    "newton_jvp_probe node id is outside the mesh.");
            }
            selected[static_cast<std::size_t>(decoded)] = true;
        }
        const int adjacentCellRings =
            direction.value("adjacent_cell_rings", 0);
        if (adjacentCellRings < 0) {
            throw std::invalid_argument(
                "newton_jvp_probe adjacent_cell_rings must be non-negative.");
        }
        for (int ring = 0; ring < adjacentCellRings; ++ring) {
            std::vector<bool> expanded = selected;
            for (vela::Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
                const vela::Cell& cell = mesh.getCell(cellId);
                const bool touchesSelection = std::any_of(
                    cell.node_ids.begin(), cell.node_ids.end(),
                    [&](vela::Index node) {
                        return selected.at(static_cast<std::size_t>(node));
                    });
                if (!touchesSelection)
                    continue;
                for (vela::Index node : cell.node_ids)
                    expanded.at(static_cast<std::size_t>(node)) = true;
            }
            selected = std::move(expanded);
        }
    }

    const bool excludeContacts = direction.value("exclude_contacts", true);
    const std::vector<bool> contactNodes = contactNodeMask(mesh);
    for (int i = 0; i < n; ++i) {
        if (!selected[static_cast<std::size_t>(i)])
            continue;
        const vela::Node& node = mesh.getNode(static_cast<vela::Index>(i));
        if (excludeContacts && contactNodes[static_cast<std::size_t>(i)])
            continue;
        if (!coordinateInRange(direction, "x", node.x) ||
            !coordinateInRange(direction, "y", node.y)) {
            continue;
        }

        if (probe.mode == "psi") {
            probe.perturbation.psi(i) = probe.amplitude_V;
        } else if (probe.mode == "phin") {
            probe.perturbation.phin(i) = probe.amplitude_V;
        } else if (probe.mode == "phip") {
            probe.perturbation.phip(i) = probe.amplitude_V;
        } else if (probe.mode == "psi_minus_phin") {
            probe.perturbation.psi(i) = 0.5 * probe.amplitude_V;
            probe.perturbation.phin(i) = -0.5 * probe.amplitude_V;
        } else if (probe.mode == "phip_minus_psi") {
            probe.perturbation.phip(i) = 0.5 * probe.amplitude_V;
            probe.perturbation.psi(i) = -0.5 * probe.amplitude_V;
        } else {
            throw std::invalid_argument(
                "newton_jvp_probe direction mode must be one of psi, phin, phip, "
                "psi_minus_phin, phip_minus_psi.");
        }
        ++probe.selectedNodes;
        probe.selectedNodeIds.push_back(static_cast<vela::Index>(i));
    }
    if (probe.selectedNodes == 0)
        throw std::runtime_error("newton_jvp_probe direction selected no nodes: " + probe.name);
    return probe;
}

vela::Real vectorBlockNorm(const vela::VectorXd& values, int offset, int count)
{
    return values.segment(offset, count).norm();
}

void writeNewtonJvpProbeCsv(const std::filesystem::path& path,
                            const std::vector<nlohmann::json>& rows)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write Newton JVP probe CSV: " + path.string());
    out << std::setprecision(17);
    out << "direction,mode,amplitude_V,selected_nodes,perturbation_norm,"
        << "analytic_norm,finite_difference_norm,absolute_error,relative_error,"
        << "analytic_psi_norm,analytic_phin_norm,analytic_phip_norm,"
        << "finite_difference_psi_norm,finite_difference_phin_norm,finite_difference_phip_norm,"
        << "psi_relative_error,phin_relative_error,phip_relative_error,"
        << "max_error_index,max_error_block,max_error_node,"
        << "analytic_at_max_error,finite_difference_at_max_error\n";
    for (const auto& row : rows) {
        out << row.at("direction").get<std::string>() << ','
            << row.at("mode").get<std::string>() << ','
            << row.at("amplitude_V").get<vela::Real>() << ','
            << row.at("selected_nodes").get<int>() << ','
            << row.at("perturbation_norm").get<vela::Real>() << ','
            << row.at("analytic_norm").get<vela::Real>() << ','
            << row.at("finite_difference_norm").get<vela::Real>() << ','
            << row.at("absolute_error").get<vela::Real>() << ','
            << row.at("relative_error").get<vela::Real>() << ','
            << row.at("analytic_psi_norm").get<vela::Real>() << ','
            << row.at("analytic_phin_norm").get<vela::Real>() << ','
            << row.at("analytic_phip_norm").get<vela::Real>() << ','
            << row.at("finite_difference_psi_norm").get<vela::Real>() << ','
            << row.at("finite_difference_phin_norm").get<vela::Real>() << ','
            << row.at("finite_difference_phip_norm").get<vela::Real>() << ','
            << row.at("psi_relative_error").get<vela::Real>() << ','
            << row.at("phin_relative_error").get<vela::Real>() << ','
            << row.at("phip_relative_error").get<vela::Real>() << ','
            << row.at("max_error_index").get<int>() << ','
            << row.at("max_error_block").get<std::string>() << ','
            << row.at("max_error_node").get<int>() << ','
            << row.at("analytic_at_max_error").get<vela::Real>() << ','
            << row.at("finite_difference_at_max_error").get<vela::Real>()
            << '\n';
    }
}

struct JvpSampleRow {
    std::string name;
    std::string block;
    int node = 0;
    int residualIndex = 0;
};

std::vector<JvpSampleRow> parseJvpSampleRows(const nlohmann::json& cfg,
                                             int nodeCount)
{
    std::vector<JvpSampleRow> rows;
    if (!cfg.contains("sample_rows"))
        return rows;
    if (!cfg.at("sample_rows").is_array()) {
        throw std::invalid_argument(
            "newton_jvp_probe sample_rows must be an array.");
    }
    for (const auto& value : cfg.at("sample_rows")) {
        const std::string block = value.at("block").get<std::string>();
        const int node = value.at("node_id").get<int>();
        if (node < 0 || node >= nodeCount) {
            throw std::out_of_range(
                "newton_jvp_probe sample row node id is outside the mesh.");
        }
        int blockIndex = -1;
        if (block == "psi")
            blockIndex = 0;
        else if (block == "phin")
            blockIndex = 1;
        else if (block == "phip")
            blockIndex = 2;
        else {
            throw std::invalid_argument(
                "newton_jvp_probe sample row block must be psi, phin, or phip.");
        }
        rows.push_back({
            value.value("name", block + "_" + std::to_string(node)),
            block,
            node,
            blockIndex * nodeCount + node,
        });
    }
    return rows;
}

void writeNewtonJvpSampleRowCsv(const std::filesystem::path& path,
                                const std::vector<nlohmann::json>& rows)
{
    std::ofstream out(path);
    if (!out.is_open()) {
        throw std::runtime_error(
            "Cannot write Newton JVP sample-row CSV: " + path.string());
    }
    out << std::setprecision(17);
    out << "direction,direction_mode,amplitude_V,sample_name,row_block,row_node,"
        << "residual_index,base_residual,forward_residual,backward_residual,"
        << "analytic_change,finite_difference_change,analytic_derivative,"
        << "finite_difference_derivative,absolute_derivative_error,"
        << "relative_derivative_error\n";
    for (const auto& row : rows) {
        out << row.at("direction").get<std::string>() << ','
            << row.at("direction_mode").get<std::string>() << ','
            << row.at("amplitude_V").get<vela::Real>() << ','
            << row.at("sample_name").get<std::string>() << ','
            << row.at("row_block").get<std::string>() << ','
            << row.at("row_node").get<int>() << ','
            << row.at("residual_index").get<int>() << ','
            << row.at("base_residual").get<vela::Real>() << ','
            << row.at("forward_residual").get<vela::Real>() << ','
            << row.at("backward_residual").get<vela::Real>() << ','
            << row.at("analytic_change").get<vela::Real>() << ','
            << row.at("finite_difference_change").get<vela::Real>() << ','
            << row.at("analytic_derivative").get<vela::Real>() << ','
            << row.at("finite_difference_derivative").get<vela::Real>() << ','
            << row.at("absolute_derivative_error").get<vela::Real>() << ','
            << row.at("relative_derivative_error").get<vela::Real>()
            << '\n';
    }
}

nlohmann::json runNewtonJvpProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state = readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);

    if (!cfg.contains("directions") || !cfg.at("directions").is_array())
        throw std::invalid_argument("newton_jvp_probe requires a directions array.");

    const int n = static_cast<int>(problem.mesh.numNodes());
    const std::vector<JvpSampleRow> sampleRows = parseJvpSampleRows(cfg, n);
    std::vector<nlohmann::json> rows;
    std::vector<nlohmann::json> sampledRows;
    vela::Real maxRelativeError = 0.0;
    for (const auto& directionConfig : cfg.at("directions")) {
        const JvpProbeDirection direction = makeJvpProbeDirection(
            problem.mesh, directionConfig);
        const vela::NewtonDirectionalDerivativeEvaluation jvp =
            solver.evaluateDirectionalDerivative(
                state, direction.perturbation,
                cfg.value("freeze_transport_mobility", false));
        const vela::VectorXd error = jvp.analyticJv - jvp.finiteDifferenceJv;
        const vela::Real psiFd = vectorBlockNorm(jvp.finiteDifferenceJv, 0, n);
        const vela::Real phinFd = vectorBlockNorm(jvp.finiteDifferenceJv, n, n);
        const vela::Real phipFd = vectorBlockNorm(jvp.finiteDifferenceJv, 2 * n, n);
        const vela::Real psiError = vectorBlockNorm(error, 0, n);
        const vela::Real phinError = vectorBlockNorm(error, n, n);
        const vela::Real phipError = vectorBlockNorm(error, 2 * n, n);
        Eigen::Index maxErrorIndex = -1;
        if (error.size() > 0)
            error.cwiseAbs().maxCoeff(&maxErrorIndex);
        const int maxErrorBlockIndex = maxErrorIndex >= 0
            ? static_cast<int>(maxErrorIndex) / n : -1;
        const int maxErrorNode = maxErrorIndex >= 0
            ? static_cast<int>(maxErrorIndex) % n : -1;
        const std::string maxErrorBlock = maxErrorBlockIndex == 0
            ? "psi" : (maxErrorBlockIndex == 1
                ? "phin" : (maxErrorBlockIndex == 2 ? "phip" : "invalid"));
        maxRelativeError = std::max(maxRelativeError, jvp.relativeError);
        rows.push_back({
            {"direction", direction.name},
            {"mode", direction.mode},
            {"amplitude_V", direction.amplitude_V},
            {"selected_nodes", direction.selectedNodes},
            {"selected_node_ids", direction.selectedNodeIds},
            {"perturbation_norm", jvp.perturbationNorm},
            {"analytic_norm", jvp.analyticNorm},
            {"finite_difference_norm", jvp.finiteDifferenceNorm},
            {"absolute_error", jvp.absoluteError},
            {"relative_error", jvp.relativeError},
            {"analytic_psi_norm", vectorBlockNorm(jvp.analyticJv, 0, n)},
            {"analytic_phin_norm", vectorBlockNorm(jvp.analyticJv, n, n)},
            {"analytic_phip_norm", vectorBlockNorm(jvp.analyticJv, 2 * n, n)},
            {"finite_difference_psi_norm", psiFd},
            {"finite_difference_phin_norm", phinFd},
            {"finite_difference_phip_norm", phipFd},
            {"psi_relative_error", psiError / std::max<vela::Real>(1.0, psiFd)},
            {"phin_relative_error", phinError / std::max<vela::Real>(1.0, phinFd)},
            {"phip_relative_error", phipError / std::max<vela::Real>(1.0, phipFd)},
            {"max_error_index", static_cast<int>(maxErrorIndex)},
            {"max_error_block", maxErrorBlock},
            {"max_error_node", maxErrorNode},
            {"analytic_at_max_error", maxErrorIndex >= 0
                ? jvp.analyticJv(maxErrorIndex) : 0.0},
            {"finite_difference_at_max_error", maxErrorIndex >= 0
                ? jvp.finiteDifferenceJv(maxErrorIndex) : 0.0},
        });

        for (const JvpSampleRow& sample : sampleRows) {
            const int index = sample.residualIndex;
            const vela::Real analyticChange = jvp.analyticJv(index);
            const vela::Real finiteDifferenceChange =
                jvp.finiteDifferenceJv(index);
            const vela::Real analyticDerivative =
                analyticChange / direction.amplitude_V;
            const vela::Real finiteDifferenceDerivative =
                finiteDifferenceChange / direction.amplitude_V;
            const vela::Real absoluteError =
                std::abs(analyticDerivative - finiteDifferenceDerivative);
            const vela::Real reference = std::max(
                std::abs(analyticDerivative),
                std::abs(finiteDifferenceDerivative));
            sampledRows.push_back({
                {"direction", direction.name},
                {"direction_mode", direction.mode},
                {"amplitude_V", direction.amplitude_V},
                {"sample_name", sample.name},
                {"row_block", sample.block},
                {"row_node", sample.node},
                {"residual_index", index},
                {"base_residual", jvp.residual.raw(index)},
                {"forward_residual", jvp.forwardResidual(index)},
                {"backward_residual", jvp.backwardResidual(index)},
                {"analytic_change", analyticChange},
                {"finite_difference_change", finiteDifferenceChange},
                {"analytic_derivative", analyticDerivative},
                {"finite_difference_derivative", finiteDifferenceDerivative},
                {"absolute_derivative_error", absoluteError},
                {"relative_derivative_error",
                 reference > 0.0 ? absoluteError / reference : 0.0},
            });
        }
    }

    writeNewtonJvpProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        rows);
    std::optional<std::filesystem::path> sampleOutputPath;
    if (!sampleRows.empty()) {
        if (!cfg.contains("row_output_csv")) {
            throw std::invalid_argument(
                "newton_jvp_probe row_output_csv is required when sample_rows are provided.");
        }
        sampleOutputPath =
            resolvePath(cfgDir, cfg.at("row_output_csv").get<std::string>());
        if (!sampleOutputPath->parent_path().empty())
            std::filesystem::create_directories(sampleOutputPath->parent_path());
        writeNewtonJvpSampleRowCsv(*sampleOutputPath, sampledRows);
    }
    return {
        {"nodes", problem.mesh.numNodes()},
        {"direction_count", rows.size()},
        {"max_relative_error", maxRelativeError},
        {"sample_row_count", sampleRows.size()},
        {"sample_record_count", sampledRows.size()},
        {"row_output_csv",
         sampleOutputPath.has_value() ? sampleOutputPath->string() : std::string{}},
        {"directions", rows},
    };
}

void writeNewtonBlockStepProbeCsv(const std::filesystem::path& path,
                                  const vela::DeviceMesh& mesh,
                                  const vela::DopingModel& doping,
                                  const vela::DDSolution& state,
                                  const std::vector<vela::NewtonBlockStepEvaluation>& steps)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write Newton block-step probe CSV: " + path.string());
    out << std::setprecision(17);
    out << "mode,node_id,x,y,psi,phin,phip,delta_psi_V,delta_phin_V,delta_phip_V,"
        << "delta_psi_minus_phin_V,delta_phip_minus_psi_V,"
        << "trial_psi,trial_phin,trial_phip,trial_electron_density_m3,trial_hole_density_m3,"
        << "psi_residual,phin_residual,phip_residual,"
        << "trial_psi_residual,trial_phin_residual,trial_phip_residual,"
        << "donors_m3,acceptors_m3,net_doping_m3,ni_eff_m3\n";
    const int n = static_cast<int>(mesh.numNodes());
    for (const auto& step : steps) {
        for (int i = 0; i < n; ++i) {
            const auto nodeId = static_cast<vela::Index>(i);
            const vela::Node& node = mesh.getNode(nodeId);
            out << step.mode << ','
                << nodeId << ','
                << node.x << ','
                << node.y << ','
                << state.psi(i) << ','
                << state.phin(i) << ','
                << state.phip(i) << ','
                << step.deltaPsi(i) << ','
                << step.deltaPhin(i) << ','
                << step.deltaPhip(i) << ','
                << (step.deltaPsi(i) - step.deltaPhin(i)) << ','
                << (step.deltaPhip(i) - step.deltaPsi(i)) << ','
                << step.trialSolution.psi(i) << ','
                << step.trialSolution.phin(i) << ','
                << step.trialSolution.phip(i) << ','
                << step.trialSolution.n(i) << ','
                << step.trialSolution.p(i) << ','
                << step.residual.raw(i) << ','
                << step.residual.raw(n + i) << ','
                << step.residual.raw(2 * n + i) << ','
                << step.trialResidual.raw(i) << ','
                << step.trialResidual.raw(n + i) << ','
                << step.trialResidual.raw(2 * n + i) << ','
                << doping.donors(nodeId) << ','
                << doping.acceptors(nodeId) << ','
                << doping.netDoping(nodeId) << ','
                << step.residual.intrinsicDensity[static_cast<std::size_t>(nodeId)]
                << '\n';
        }
    }
}

nlohmann::json blockStepSummaryJson(const vela::NewtonBlockStepEvaluation& step)
{
    return {
        {"mode", step.mode},
        {"raw_step_norm", step.rawStepNorm},
        {"step_norm", step.stepNorm},
        {"block_residuals", {
            {"psi", step.residual.blockNorms.psi},
            {"phin", step.residual.blockNorms.phin},
            {"phip", step.residual.blockNorms.phip},
            {"combined", step.residual.blockNorms.combined},
        }},
        {"trial_block_residuals", {
            {"psi", step.trialResidual.blockNorms.psi},
            {"phin", step.trialResidual.blockNorms.phin},
            {"phip", step.trialResidual.blockNorms.phip},
            {"combined", step.trialResidual.blockNorms.combined},
        }},
    };
}

nlohmann::json runNewtonBlockStepProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state = readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);

    std::vector<std::string> modes = {"poisson_only", "carrier_only"};
    if (cfg.contains("block_modes")) {
        modes.clear();
        for (const auto& value : cfg.at("block_modes"))
            modes.push_back(value.get<std::string>());
    }
    if (modes.empty())
        throw std::invalid_argument("newton_block_step_probe requires at least one block mode.");

    std::vector<vela::NewtonBlockStepEvaluation> steps;
    std::vector<nlohmann::json> summaries;
    const double damping=cfg.value("block_step_damping",1.0);
    std::vector<int> localRows;
    for(const auto& row : cfg.value("local_carrier_nodes",nlohmann::json::array())) {
        const int node=row.at("node_id").get<int>();
        const auto carrier=row.at("carrier").get<std::string>();
        if(node<0 || node>=static_cast<int>(problem.mesh.numNodes()) ||
           (carrier!="electron" && carrier!="hole"))
            throw std::invalid_argument("Invalid local carrier node");
        localRows.push_back(node+(carrier=="hole" ? static_cast<int>(problem.mesh.numNodes()) : 0));
    }
    for (const std::string& mode : modes) {
        try {
            steps.push_back(solver.evaluateBlockStep(state, mode,damping,localRows));
        } catch (const vela::NewtonBlockNoCandidate& failure) {
            auto status=nlohmann::json::parse(failure.diagnosticsJson);
            const auto fileHash=[](const std::filesystem::path& path) {
                std::ifstream file(path,std::ios::binary);
                if(!file) throw std::runtime_error("Cannot fingerprint failed probe input");
                return vela::stateSha256(std::string(std::istreambuf_iterator<char>(file),{}));
            };
            status["config_sha256"]=fileHash(configFile);
            status["input_file_sha256"]=vela::stateInputProvenance(cfg,cfgDir);
            status["input_file_sha256"]["state_file"]=fileHash(resolvePath(cfgDir,cfg.at("state_file").get<std::string>()));
            const auto path=cfgDir/"numerical_failure.json";
            if(std::filesystem::exists(path)) throw std::runtime_error("Refusing to overwrite failed probe status");
            std::ofstream file(path);
            file.exceptions(std::ios::badbit|std::ios::failbit);
            file << status.dump(2) << '\n';
            file.close();
            throw;
        }
        summaries.push_back(blockStepSummaryJson(steps.back()));
        summaries.back()["damping"]=damping;
        summaries.back()["local_carrier_nodes"]=cfg.value("local_carrier_nodes",nlohmann::json::array());
        if (cfg.contains("output_state_prefix")) {
            const std::filesystem::path trialPath = resolvePath(
                cfgDir, cfg.at("output_state_prefix").get<std::string>()
                            + "_" + mode + ".h5");
            auto metadata = *vela::activeDDStateArchiveMetadata();
            metadata["state_role"] = "block_step_candidate";
            metadata["qualified"] = false;
            metadata["block_mode"] = mode;
            vela::DDStateArchiveScope candidateScope(std::move(metadata));
            vela::writeDDSolutionState(
                trialPath, steps.back().trialSolution, problem.newton.inputScaling);
            summaries.back()["trial_state_file"] = trialPath.string();
        }
    }

    writeNewtonBlockStepProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh,
        problem.doping,
        state,
        steps);

    return {
        {"nodes", problem.mesh.numNodes()},
        {"block_step_count", steps.size()},
        {"block_steps", summaries},
    };
}

void writeNewtonRegularizedCarrierStepProbeCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const vela::DopingModel& doping,
    const vela::DDSolution& state,
    const std::vector<vela::NewtonRegularizedCarrierStepEvaluation>& steps)
{
    std::ofstream out(path);
    if (!out.is_open()) {
        throw std::runtime_error(
            "Cannot write Newton regularized carrier-step probe CSV: " + path.string());
    }
    out << "regularization_scale,node_id,x,y,psi,phin,phip,"
        << "delta_psi_V,delta_phin_V,delta_phip_V,"
        << "delta_psi_minus_phin_V,delta_phip_minus_psi_V,"
        << "trial_psi,trial_phin,trial_phip,trial_electron_density_m3,"
        << "trial_hole_density_m3,"
        << "psi_residual,phin_residual,phip_residual,"
        << "trial_psi_residual,trial_phin_residual,trial_phip_residual,"
        << "donors_m3,acceptors_m3,net_doping_m3,ni_eff_m3,"
        << "raw_step_norm,step_norm,regularization_diagonal_norm\n";
    const int n = static_cast<int>(mesh.numNodes());
    for (const auto& step : steps) {
        for (int i = 0; i < n; ++i) {
            const auto nodeId = static_cast<vela::Index>(i);
            const vela::Node& node = mesh.getNode(nodeId);
            out << step.regularizationScale << ','
                << nodeId << ','
                << node.x << ','
                << node.y << ','
                << state.psi(i) << ','
                << state.phin(i) << ','
                << state.phip(i) << ','
                << step.deltaPsi(i) << ','
                << step.deltaPhin(i) << ','
                << step.deltaPhip(i) << ','
                << (step.deltaPsi(i) - step.deltaPhin(i)) << ','
                << (step.deltaPhip(i) - step.deltaPsi(i)) << ','
                << step.trialSolution.psi(i) << ','
                << step.trialSolution.phin(i) << ','
                << step.trialSolution.phip(i) << ','
                << step.trialSolution.n(i) << ','
                << step.trialSolution.p(i) << ','
                << step.residual.raw(i) << ','
                << step.residual.raw(n + i) << ','
                << step.residual.raw(2 * n + i) << ','
                << step.trialResidual.raw(i) << ','
                << step.trialResidual.raw(n + i) << ','
                << step.trialResidual.raw(2 * n + i) << ','
                << doping.donors(nodeId) << ','
                << doping.acceptors(nodeId) << ','
                << doping.netDoping(nodeId) << ','
                << step.residual.intrinsicDensity[static_cast<std::size_t>(nodeId)] << ','
                << step.rawStepNorm << ','
                << step.stepNorm << ','
                << step.regularizationDiagonalNorm
                << '\n';
        }
    }
}

nlohmann::json regularizedCarrierStepSummaryJson(
    const vela::NewtonRegularizedCarrierStepEvaluation& step)
{
    return {
        {"regularization_scale", step.regularizationScale},
        {"raw_step_norm", step.rawStepNorm},
        {"step_norm", step.stepNorm},
        {"regularization_diagonal_norm", step.regularizationDiagonalNorm},
        {"block_residuals", {
            {"psi", step.residual.blockNorms.psi},
            {"phin", step.residual.blockNorms.phin},
            {"phip", step.residual.blockNorms.phip},
            {"combined", step.residual.blockNorms.combined},
        }},
        {"trial_block_residuals", {
            {"psi", step.trialResidual.blockNorms.psi},
            {"phin", step.trialResidual.blockNorms.phin},
            {"phip", step.trialResidual.blockNorms.phip},
            {"combined", step.trialResidual.blockNorms.combined},
        }},
    };
}

nlohmann::json runNewtonRegularizedCarrierStepProbe(
    const std::string& configFile,
    const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state = readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);

    if (!cfg.contains("regularization_scales"))
        throw std::invalid_argument(
            "newton_regularized_carrier_step_probe requires regularization_scales.");

    std::vector<vela::Real> scales;
    for (const auto& value : cfg.at("regularization_scales"))
        scales.push_back(value.get<vela::Real>());
    if (scales.empty()) {
        throw std::invalid_argument(
            "newton_regularized_carrier_step_probe requires at least one scale.");
    }

    std::vector<vela::NewtonRegularizedCarrierStepEvaluation> steps;
    std::vector<nlohmann::json> summaries;
    for (const vela::Real scale : scales) {
        steps.push_back(solver.evaluateRegularizedCarrierStep(state, scale));
        summaries.push_back(regularizedCarrierStepSummaryJson(steps.back()));
    }

    writeNewtonRegularizedCarrierStepProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh,
        problem.doping,
        state,
        steps);

    return {
        {"nodes", problem.mesh.numNodes()},
        {"regularized_step_count", steps.size()},
        {"regularized_steps", summaries},
    };
}

void writeNewtonCarrierRowProbeCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const vela::DopingModel& doping,
    const vela::NewtonCarrierRowDiagnosticsEvaluation& diagnostics)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write Newton carrier-row probe CSV: " + path.string());
    out << std::setprecision(17);
    out << "node_id,x,y,electron_residual,hole_residual,"
        << "electron_diagonal,hole_diagonal,"
        << "electron_row_abs_sum,hole_row_abs_sum,"
        << "electron_offdiag_abs_sum,hole_offdiag_abs_sum,"
        << "electron_row_l2_norm,hole_row_l2_norm,"
        << "electron_psi_column_abs_sum,electron_phin_column_abs_sum,"
        << "electron_phip_column_abs_sum,electron_contact_column_abs_sum,"
        << "electron_free_column_abs_sum,"
        << "electron_psi_contact_column_abs_sum,electron_psi_free_column_abs_sum,"
        << "electron_phin_contact_column_abs_sum,electron_phin_free_column_abs_sum,"
        << "electron_phip_contact_column_abs_sum,electron_phip_free_column_abs_sum,"
        << "raw_delta_phin_V,raw_delta_phip_V,"
        << "capped_delta_phin_V,capped_delta_phip_V,"
        << "donors_m3,acceptors_m3,net_doping_m3,ni_eff_m3\n";
    for (const auto& row : diagnostics.rows) {
        const vela::Node& node = mesh.getNode(row.nodeId);
        out << row.nodeId << ','
            << node.x << ','
            << node.y << ','
            << row.electronResidual << ','
            << row.holeResidual << ','
            << row.electronDiagonal << ','
            << row.holeDiagonal << ','
            << row.electronRowAbsSum << ','
            << row.holeRowAbsSum << ','
            << row.electronOffdiagAbsSum << ','
            << row.holeOffdiagAbsSum << ','
            << row.electronRowL2Norm << ','
            << row.holeRowL2Norm << ','
            << row.electronPsiColumnAbsSum << ','
            << row.electronPhinColumnAbsSum << ','
            << row.electronPhipColumnAbsSum << ','
            << row.electronContactColumnAbsSum << ','
            << row.electronFreeColumnAbsSum << ','
            << row.electronPsiContactColumnAbsSum << ','
            << row.electronPsiFreeColumnAbsSum << ','
            << row.electronPhinContactColumnAbsSum << ','
            << row.electronPhinFreeColumnAbsSum << ','
            << row.electronPhipContactColumnAbsSum << ','
            << row.electronPhipFreeColumnAbsSum << ','
            << row.rawDeltaPhin_V << ','
            << row.rawDeltaPhip_V << ','
            << row.cappedDeltaPhin_V << ','
            << row.cappedDeltaPhip_V << ','
            << doping.donors(row.nodeId) << ','
            << doping.acceptors(row.nodeId) << ','
            << doping.netDoping(row.nodeId) << ','
            << diagnostics.residual.intrinsicDensity[static_cast<std::size_t>(row.nodeId)]
            << '\n';
    }
}

nlohmann::json runNewtonCarrierRowProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state = readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const vela::NewtonCarrierRowDiagnosticsEvaluation diagnostics =
        solver.evaluateCarrierRowDiagnostics(state);
    writeNewtonCarrierRowProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh,
        problem.doping,
        diagnostics);
    return {
        {"nodes", problem.mesh.numNodes()},
        {"row_count", diagnostics.rows.size()},
        {"scaled_state", diagnostics.residual.scaledState},
        {"potential_scale", diagnostics.potentialScale},
        {"raw_carrier_step_norm", diagnostics.rawCarrierStepNorm},
        {"capped_carrier_step_norm", diagnostics.cappedCarrierStepNorm},
        {"block_residuals", {
            {"psi", diagnostics.residual.blockNorms.psi},
            {"phin", diagnostics.residual.blockNorms.phin},
            {"phip", diagnostics.residual.blockNorms.phip},
            {"combined", diagnostics.residual.blockNorms.combined},
        }},
    };
}

void writeNewtonPoissonLinearProbeCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const vela::DopingModel& doping,
    const vela::NewtonPoissonLinearDiagnosticsEvaluation& diagnostics)
{
    if (!path.parent_path().empty())
        std::filesystem::create_directories(path.parent_path());
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error(
            "Cannot write Newton Poisson-linear probe CSV: " + path.string());
    out << std::setprecision(17);
    out << "node_id,x,y,poisson_residual,diagonal,"
        << "poisson_row_l2_norm,poisson_column_l2_norm,"
        << "full_row_l2_norm,full_column_l2_norm,"
        << "raw_delta_psi_V,equilibrated_delta_psi_V,"
        << "donors_m3,acceptors_m3,net_doping_m3,ni_eff_m3\n";
    for (const auto& row : diagnostics.rows) {
        const vela::Node& node = mesh.getNode(row.nodeId);
        out << row.nodeId << ',' << node.x << ',' << node.y << ','
            << row.residual << ',' << row.diagonal << ','
            << row.poissonRowL2Norm << ',' << row.poissonColumnL2Norm << ','
            << row.fullRowL2Norm << ',' << row.fullColumnL2Norm << ','
            << row.rawDeltaPsi_V << ',' << row.equilibratedDeltaPsi_V << ','
            << doping.donors(row.nodeId) << ','
            << doping.acceptors(row.nodeId) << ','
            << doping.netDoping(row.nodeId) << ','
            << diagnostics.residual.intrinsicDensity[
                static_cast<std::size_t>(row.nodeId)] << '\n';
    }
}

nlohmann::json runNewtonPoissonLinearProbe(
    const std::string& configFile,
    const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const auto focusNode = static_cast<vela::Index>(cfg.at("focus_node").get<int>());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const auto diagnostics =
        solver.evaluatePoissonLinearDiagnostics(state, focusNode);
    const std::filesystem::path outputPath =
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>());
    writeNewtonPoissonLinearProbeCsv(
        outputPath, problem.mesh, problem.doping, diagnostics);

    nlohmann::json patchNodes = nlohmann::json::array();
    for (const vela::Index node : diagnostics.focusPatchNodes)
        patchNodes.push_back(node);
    return {
        {"nodes", problem.mesh.numNodes()},
        {"focus_node", diagnostics.focusNode},
        {"focus_patch_nodes", patchNodes},
        {"focus_patch_raw_condition", matrixConditionJson(
            diagnostics.focusPatchRawCondition)},
        {"focus_patch_l2_equilibrated_condition", matrixConditionJson(
            diagnostics.focusPatchEquilibratedCondition)},
        {"poisson_row_norm_spread", diagnostics.poissonRowNormSpread},
        {"poisson_column_norm_spread", diagnostics.poissonColumnNormSpread},
        {"full_row_norm_spread", diagnostics.fullRowNormSpread},
        {"full_column_norm_spread", diagnostics.fullColumnNormSpread},
        {"raw_step_norm", diagnostics.rawStepNorm},
        {"equilibrated_step_norm", diagnostics.equilibratedStepNorm},
        {"raw_linear_closure_norm", diagnostics.rawLinearClosureNorm},
        {"equilibrated_linear_closure_norm", diagnostics.equilibratedLinearClosureNorm},
        {"raw_relative_linear_closure", diagnostics.rawRelativeLinearClosure},
        {"equilibrated_relative_linear_closure",
            diagnostics.equilibratedRelativeLinearClosure},
        {"relative_step_difference", diagnostics.relativeStepDifference},
        {"block_residuals", {
            {"psi", diagnostics.residual.blockNorms.psi},
            {"phin", diagnostics.residual.blockNorms.phin},
            {"phip", diagnostics.residual.blockNorms.phip},
            {"combined", diagnostics.residual.blockNorms.combined},
        }},
        {"output_csv", outputPath.string()},
    };
}

void writeNewtonCarrierBlockColumnsCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const vela::NewtonCarrierBlockDecompositionEvaluation& diagnostics)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write carrier-block columns CSV: " + path.string());
    out << std::setprecision(17);
    out << "reduced_column,carrier,node_id,x,y,diagonal,column_l2_norm,"
        << "electron_row_l2_norm,hole_row_l2_norm,diagonal_fraction,"
        << "cross_carrier_row_fraction,continuity_row_weight,residual,"
        << "full_delta_qfp_V\n";
    for (const auto& column : diagnostics.columns) {
        const vela::Node& node = mesh.getNode(column.nodeId);
        out << column.reducedColumn << ',' << column.carrier << ','
            << column.nodeId << ',' << node.x << ',' << node.y << ','
            << column.diagonal << ',' << column.columnL2Norm << ','
            << column.electronRowL2Norm << ',' << column.holeRowL2Norm << ','
            << column.diagonalFraction << ',' << column.crossCarrierRowFraction << ','
            << column.continuityRowWeight << ',' << column.residual << ','
            << column.fullDeltaQfp_V << '\n';
    }
}

void writeNewtonCarrierBlockSingularModesCsv(
    const std::filesystem::path& path,
    const vela::NewtonCarrierBlockDecompositionEvaluation& diagnostics)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write carrier-block singular modes CSV: " + path.string());
    out << std::setprecision(17);
    out << "mode_index,singular_value,relative_singular_value,rhs_projection,"
        << "rhs_energy_fraction,step_amplitude,step_energy_fraction,"
        << "transport_jacobian_projection,recombination_jacobian_projection,"
        << "avalanche_diagonal_jacobian_projection,"
        << "avalanche_cross_jacobian_projection,jacobian_projection_closure,"
        << "transport_rhs_projection,recombination_rhs_projection,"
        << "avalanche_rhs_projection,rhs_projection_closure,"
        << "no_cross_carrier_step_amplitude,"
        << "no_recombination_step_amplitude,no_avalanche_step_amplitude,"
        << "transport_only_step_amplitude,"
        << "right_electron_fraction,left_electron_fraction,"
        << "top_right_carrier,top_right_node,top_right_value,"
        << "top_left_carrier,top_left_node,top_left_value\n";
    for (const auto& mode : diagnostics.singularModes) {
        out << mode.modeIndex << ',' << mode.singularValue << ','
            << mode.relativeSingularValue << ',' << mode.rhsProjection << ','
            << mode.rhsEnergyFraction << ',' << mode.stepAmplitude << ','
            << mode.stepEnergyFraction << ','
            << mode.transportJacobianProjection << ','
            << mode.recombinationJacobianProjection << ','
            << mode.avalancheDiagonalJacobianProjection << ','
            << mode.avalancheCrossJacobianProjection << ','
            << mode.jacobianProjectionClosure << ','
            << mode.transportRhsProjection << ','
            << mode.recombinationRhsProjection << ','
            << mode.avalancheRhsProjection << ','
            << mode.rhsProjectionClosure << ','
            << mode.noCrossCarrierStepAmplitude << ','
            << mode.noRecombinationStepAmplitude << ','
            << mode.noAvalancheStepAmplitude << ','
            << mode.transportOnlyStepAmplitude << ','
            << mode.rightElectronFraction << ','
            << mode.leftElectronFraction << ',' << mode.topRightCarrier << ','
            << mode.topRightNode << ',' << mode.topRightValue << ','
            << mode.topLeftCarrier << ',' << mode.topLeftNode << ','
            << mode.topLeftValue << '\n';
    }
}

void writeNewtonCarrierBlockSolveVariantsCsv(
    const std::filesystem::path& path,
    const vela::NewtonCarrierBlockDecompositionEvaluation& diagnostics)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write carrier-block solve variants CSV: " + path.string());
    out << std::setprecision(17);
    out << "variant,scaled_step_norm,physical_step_norm_V,"
        << "relative_difference_from_full,cosine_with_full,"
        << "relative_linear_closure\n";
    for (const auto& variant : diagnostics.solveVariants) {
        out << variant.name << ',' << variant.scaledStepNorm << ','
            << variant.physicalStepNorm_V << ','
            << variant.relativeDifferenceFromFull << ','
            << variant.cosineWithFull << ','
            << variant.relativeLinearClosure << '\n';
    }
}

void writeNewtonCarrierBlockSolveNodesCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const vela::NewtonCarrierBlockDecompositionEvaluation& diagnostics)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write carrier-block solve nodes CSV: " + path.string());
    out << std::setprecision(17);
    out << "variant,node_id,x,y,delta_phin_V,delta_phip_V\n";
    for (const auto& variant : diagnostics.solveVariants) {
        for (int nodeId = 0; nodeId < variant.deltaPhin.size(); ++nodeId) {
            const vela::Node& node = mesh.getNode(static_cast<vela::Index>(nodeId));
            out << variant.name << ',' << nodeId << ',' << node.x << ',' << node.y
                << ',' << variant.deltaPhin(nodeId) << ','
                << variant.deltaPhip(nodeId) << '\n';
        }
    }
}

nlohmann::json runNewtonCarrierBlockDecompositionProbe(
    const std::string& configFile,
    const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const auto diagnostics =
        solver.evaluateCarrierBlockDecomposition(state);
    const std::filesystem::path prefix =
        resolvePath(cfgDir, cfg.at("output_prefix").get<std::string>());
    if (!prefix.parent_path().empty())
        std::filesystem::create_directories(prefix.parent_path());
    const auto suffixed = [&](const std::string& suffix) {
        return std::filesystem::path(prefix.string() + suffix);
    };
    writeNewtonCarrierBlockColumnsCsv(
        suffixed("_columns.csv"), problem.mesh, diagnostics);
    writeNewtonCarrierBlockSingularModesCsv(
        suffixed("_singular_modes.csv"), diagnostics);
    writeNewtonCarrierBlockSolveVariantsCsv(
        suffixed("_solve_variants.csv"), diagnostics);
    writeNewtonCarrierBlockSolveNodesCsv(
        suffixed("_solve_nodes.csv"), problem.mesh, diagnostics);

    nlohmann::json summary = {
        {"nodes", problem.mesh.numNodes()},
        {"free_electron_unknowns", diagnostics.freeElectronUnknowns},
        {"free_hole_unknowns", diagnostics.freeHoleUnknowns},
        {"raw_condition", matrixConditionJson(diagnostics.rawCondition)},
        {"row_scaled_condition", matrixConditionJson(diagnostics.rowScaledCondition)},
        {"l2_equilibrated_condition", matrixConditionJson(diagnostics.l2EquilibratedCondition)},
        {"electron_electron_norm", diagnostics.electronElectronNorm},
        {"electron_hole_norm", diagnostics.electronHoleNorm},
        {"hole_electron_norm", diagnostics.holeElectronNorm},
        {"hole_hole_norm", diagnostics.holeHoleNorm},
        {"cross_carrier_norm_fraction", diagnostics.crossCarrierNormFraction},
        {"recombination_cross_norm", diagnostics.recombinationCrossNorm},
        {"avalanche_cross_norm", diagnostics.avalancheCrossNorm},
        {"transport_cross_norm", diagnostics.transportCrossNorm},
        {"free_column_norm_spread", diagnostics.freeColumnNormSpread},
        {"free_row_norm_spread", diagnostics.freeRowNormSpread},
        {"row_weight_spread", diagnostics.rowWeightSpread},
        {"block_residuals", {
            {"psi", diagnostics.residual.blockNorms.psi},
            {"phin", diagnostics.residual.blockNorms.phin},
            {"phip", diagnostics.residual.blockNorms.phip},
            {"combined", diagnostics.residual.blockNorms.combined},
        }},
    };
    std::ofstream summaryOut(suffixed("_summary.json"));
    if (!summaryOut.is_open())
        throw std::runtime_error("Cannot write carrier-block summary JSON: " +
                                 suffixed("_summary.json").string());
    summaryOut << std::setw(2) << summary << '\n';
    return summary;
}

void writeNewtonCarrierTermProbeCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const vela::DopingModel& doping,
    const vela::NewtonCarrierTermDiagnosticsEvaluation& diagnostics,
    vela::Real electronImpactScale,
    vela::Real holeImpactScale)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write Newton carrier-term probe CSV: " + path.string());
    out << std::setprecision(17);
    out << "node_id,x,y,"
        << "electron_flux,electron_flux_abs_sum,electron_recombination,electron_impact,electron_gauge,electron_boundary,"
        << "electron_term_sum,electron_residual,electron_adjusted_impact,"
        << "electron_adjusted_term_sum,electron_adjusted_residual,"
        << "hole_flux,hole_flux_abs_sum,hole_recombination,hole_impact,hole_gauge,hole_boundary,"
        << "hole_term_sum,hole_residual,hole_adjusted_impact,"
        << "hole_adjusted_term_sum,hole_adjusted_residual,"
        << "impact_electron_source,impact_hole_source,impact_combined_source,"
        << "donors_m3,acceptors_m3,net_doping_m3,ni_eff_m3,"
        << "electron_continuity_active,hole_continuity_active,"
        << "electron_density,hole_density\n";
    for (const auto& row : diagnostics.rows) {
        const vela::Node& node = mesh.getNode(row.nodeId);
        const vela::Real electronSum = row.electronFlux
            + row.electronRecombination
            + row.electronImpact
            + row.electronGauge
            + row.electronBoundary;
        const vela::Real holeSum = row.holeFlux
            + row.holeRecombination
            + row.holeImpact
            + row.holeGauge
            + row.holeBoundary;
        const vela::Real electronAdjustedImpact = row.electronImpact * electronImpactScale;
        const vela::Real holeAdjustedImpact = row.holeImpact * holeImpactScale;
        const vela::Real electronAdjustedSum = row.electronFlux
            + row.electronRecombination
            + electronAdjustedImpact
            + row.electronGauge
            + row.electronBoundary;
        const vela::Real holeAdjustedSum = row.holeFlux
            + row.holeRecombination
            + holeAdjustedImpact
            + row.holeGauge
            + row.holeBoundary;
        out << row.nodeId << ','
            << node.x << ','
            << node.y << ','
            << row.electronFlux << ','
            << row.electronFluxAbsSum << ','
            << row.electronRecombination << ','
            << row.electronImpact << ','
            << row.electronGauge << ','
            << row.electronBoundary << ','
            << electronSum << ','
            << row.electronResidual << ','
            << electronAdjustedImpact << ','
            << electronAdjustedSum << ','
            << electronAdjustedSum << ','
            << row.holeFlux << ','
            << row.holeFluxAbsSum << ','
            << row.holeRecombination << ','
            << row.holeImpact << ','
            << row.holeGauge << ','
            << row.holeBoundary << ','
            << holeSum << ','
            << row.holeResidual << ','
            << holeAdjustedImpact << ','
            << holeAdjustedSum << ','
            << holeAdjustedSum << ','
            << row.impactElectronSource << ','
            << row.impactHoleSource << ','
            << row.impactCombinedSource << ','
            << doping.donors(row.nodeId) << ','
            << doping.acceptors(row.nodeId) << ','
            << doping.netDoping(row.nodeId) << ','
            << diagnostics.residual.intrinsicDensity[static_cast<std::size_t>(row.nodeId)] << ','
            << row.electronContinuityActive << ',' << row.holeContinuityActive << ','
            << row.electronDensity_m3 << ',' << row.holeDensity_m3 << '\n';
    }
}

struct CarrierTermProbeOptions {
    vela::Real electronImpactScale = 1.0;
    vela::Real holeImpactScale = 1.0;
    bool solvedEquationTerms = false;
};

CarrierTermProbeOptions carrierTermProbeOptionsFromJson(const nlohmann::json& cfg)
{
    CarrierTermProbeOptions options;
    if (!cfg.contains("carrier_term_probe"))
        return options;
    const auto& probe = cfg.at("carrier_term_probe");
    if (!probe.is_object())
        throw std::runtime_error("carrier_term_probe must be an object.");
    options.electronImpactScale = probe.value("electron_impact_scale", 1.0);
    options.holeImpactScale = probe.value("hole_impact_scale", 1.0);
    options.solvedEquationTerms = probe.value("solved_equation_terms", false);
    if (!std::isfinite(options.electronImpactScale) || !std::isfinite(options.holeImpactScale))
        throw std::runtime_error("carrier_term_probe impact scales must be finite.");
    return options;
}

vela::NewtonBlockResidualInfo adjustedCarrierTermBlocks(
    const vela::NewtonCarrierTermDiagnosticsEvaluation& diagnostics,
    vela::Real electronImpactScale,
    vela::Real holeImpactScale)
{
    vela::Real phinSq = 0.0;
    vela::Real phipSq = 0.0;
    for (const auto& row : diagnostics.rows) {
        const vela::Real electronResidual = row.electronFlux
            + row.electronRecombination
            + row.electronImpact * electronImpactScale
            + row.electronGauge
            + row.electronBoundary;
        const vela::Real holeResidual = row.holeFlux
            + row.holeRecombination
            + row.holeImpact * holeImpactScale
            + row.holeGauge
            + row.holeBoundary;
        phinSq += electronResidual * electronResidual;
        phipSq += holeResidual * holeResidual;
    }
    const vela::Real psi = diagnostics.residual.blockNorms.psi;
    const vela::Real phin = std::sqrt(phinSq);
    const vela::Real phip = std::sqrt(phipSq);
    return {psi, phin, phip, std::sqrt(psi * psi + phin * phin + phip * phip)};
}

nlohmann::json runCandidateConservationProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope scope(problem, cfg, configDirectory(configFile));
    const auto state = readExternalState(configDirectory(configFile), cfg, problem.mesh.numNodes());
    const auto solver = makeNewtonSolver(problem);
    const auto closure = solver.evaluateFrozenGlobalContinuityClosure(state);
    if (!closure.enabled || !closure.enforced)
        throw std::runtime_error("Candidate conservation requires the final enforce closure policy.");
    auto carrier = [](const auto& c) -> nlohmann::json {
        if (!std::isfinite(c.contactFlux) || !std::isfinite(c.integratedSource) ||
            !std::isfinite(c.mismatch) || !std::isfinite(c.ratio))
            throw std::runtime_error("Nonfinite frozen candidate conservation result.");
        return {{"flux", c.contactFlux}, {"source", c.integratedSource},
            {"mismatch", c.mismatch}, {"ratio", c.ratio},
            {"relative_criterion", c.qualified}, {"satisfied", c.satisfied}};
    };
    nlohmann::json result = {{"schema", "frozen_candidate_conservation_v1"},
        {"role", "initial_guess_only"}, {"device_qualified", false},
        {"packing", "preserve_referenced_contact_low_parts"},
        {"equations", "before_dirichlet_replacement"},
        {"satisfied", closure.satisfied}, {"electron", carrier(closure.electron)},
        {"hole", carrier(closure.hole)},
        {"policy", {{"tolerance", problem.newton.globalContinuityClosure.tolerance},
            {"source_floor", problem.newton.globalContinuityClosure.sourceFloor},
            {"absolute_tolerance", problem.newton.globalContinuityClosure.absoluteTolerance}}}};
    if (cfg.value("candidate_port_diagnostics", false)) {
        // Frozen diagnostics use exactly the residual functional used by the
        // bordered circuit, including referenced QF low parts. They grant no
        // device qualification and are distinct from drift/diffusion columns.
        const auto& units = problem.newton.inputScaling.unitSystem();
        const vela::Real lineFactor = units.currentDensityAM2PerInternal() * units.lengthMPerInternal();
        const vela::Real scale = units.internalCurrentPerDeviceDepthToAPerUm(lineFactor);
        nlohmann::json currents = nlohmann::json::object();
        for (const auto& [name, bias] : problem.biases) {
            currents[name] = solver.evaluateStateTerminalCurrent(state,name,scale);
        }
        result["contact_residual_functional_A_per_um"] = currents;
        const auto residual = solver.evaluateResidual(state);
        result["frozen_block_residuals"] = blockResidualsJson(residual.blockNorms);
    }
    std::ofstream output(resolvePath(configDirectory(configFile), cfg.at("output_csv").get<std::string>()));
    output << result.dump(2) << '\n';
    if (!output) throw std::runtime_error("Cannot write candidate conservation result.");
    // Success means the audit executed, independently of conservation acceptance.
    return {{"converged", true}, {"candidate_conservation", result}};
}

nlohmann::json runPhuMobSourceProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope scope(problem, cfg, configDirectory(configFile));
    if (!vela::detail::usesPhuMobElementAvalancheSource(problem.newton.impactIonization))
        throw std::invalid_argument("phumob_source_probe requires the PhuMob element avalanche profile.");
    const auto cfgDir = configDirectory(configFile);
    std::optional<vela::BVProbePopulationCoordinates> normalizedPopulation;
    const bool useArchivedPopulation = cfg.value("phumob_source_probe_use_archived_population", false);
#ifdef VELA_ENABLE_HDF5_STATE
    std::optional<vela::StateArchive> archive;
#endif
    const auto state = [&] {
        if (!useArchivedPopulation)
            return readExternalState(cfgDir, cfg, problem.mesh.numNodes());
#ifdef VELA_ENABLE_HDF5_STATE
        const auto& metadata = *vela::activeDDStateArchiveMetadata();
        archive = vela::readStateArchive(
            resolvePath(cfgDir, cfg.at("state_file").get<std::string>()), problem.mesh.numNodes(),
            metadata.at("mesh_sha256").get<std::string>());
        if (archive->metadata.at("potential_origin_V") != metadata.at("potential_origin_V"))
            throw std::invalid_argument("HDF5 state reference origin differs; translate the seed explicitly");
        if (!archive->fields.contains("population_electrons_internal") ||
            !archive->fields.contains("population_holes_internal"))
            throw std::invalid_argument("PhuMob SG source probe requires archived population coordinates");
        normalizedPopulation.emplace(vela::BVProbePopulationCoordinates{
            archive->fields.at("population_electrons_internal"),
            archive->fields.at("population_holes_internal"),
            archive->metadata.at("population_concentration_m3_per_internal").get<vela::Real>()});
        return vela::restoreDDSolution(*archive, problem.newton.inputScaling);
#else
        throw std::invalid_argument("Archived PhuMob population coordinates require HDF5 state support");
#endif
    }();
    const auto result = vela::evaluateBVProcessProbe(
        problem.mesh, problem.doping, state, problem.newton.mobility,
        problem.newton.impactIonization, problem.newton.bandgapNarrowing,
        problem.matdb, problem.newton.temperature_K,
        problem.newton.inputScaling.unitSystem().fieldFromCoordinateDeltaFactor(),
        normalizedPopulation ? &*normalizedPopulation : nullptr);
    std::ofstream out(resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()));
    if (!out) throw std::runtime_error("Cannot open PhuMob source probe output.");
    out << std::setprecision(17)
        << "cell_id,node_id,carrier,contact_adjacent,electric_x,electric_y,qf_gradient_x,qf_gradient_y,"
        << "impact_field,alpha,low_field_mobility,final_mobility,density,source_measure,generation_rate,source_integral,current_x,current_y,current_provenance,branch_details,high_field_drive\n";
    for (const auto& r : result.records)
        out << r.cellId << ',' << r.node0 << ',' << r.carrier << ',' << r.contactAdjacent << ','
            << r.electricFieldVector[0] << ',' << r.electricFieldVector[1] << ','
            << r.quasiFermiGradientVector[0] << ',' << r.quasiFermiGradientVector[1] << ','
            << r.impactField << ',' << r.alpha << ',' << r.lowFieldMobility << ','
            << r.finalMobility << ',' << r.midpointDensity << ',' << r.sourceMeasure << ','
            << r.generationRate << ',' << r.sourceIntegral << ',' << r.currentVector[0] << ',' << r.currentVector[1]
            << ',' << r.currentVectorProvenance << ',' << r.productionBranchDetails << ',' << r.highFieldDrive << '\n';
    out.flush();
    if (!out) throw std::runtime_error("Failed writing PhuMob source probe output.");
    return {{"records", result.records.size()}, {"source_integral", result.totalSourceIntegral},
            {"newton_updates", 0}, {"qualified", false},
            {"units", "active solver units; source_measure is coordinate area"},
            {"state_evaluation", "saved fields; no contact projection or Newton repacking"},
            {"archived_population_used", useArchivedPopulation},
            {"split_low_components_used", false},
            {"configuration_fingerprint", result.configurationFingerprint}};
}

nlohmann::json runNewtonCarrierTermProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state = readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const CarrierTermProbeOptions options = carrierTermProbeOptionsFromJson(cfg);
    const vela::NewtonCarrierTermDiagnosticsEvaluation diagnostics =
        solver.evaluateCarrierTermDiagnostics(state, options.solvedEquationTerms,
            cfg.contains("convergence_diagnostics_directory"));
    if(cfg.contains("convergence_diagnostics_directory")) {
        const auto folder=resolvePath(cfgDir,cfg.at("convergence_diagnostics_directory").get<std::string>());
        if(!std::filesystem::create_directory(folder))
            throw std::runtime_error("Convergence diagnostics directory must be new");
        auto report=writeWeakRowLedger(std::filesystem::path(folder)/"weak_rows.csv",problem,diagnostics);
        std::ofstream output(std::filesystem::path(folder)/"rows.json");
        output.exceptions(std::ios::failbit|std::ios::badbit);
        output<<report.dump(2);
    }
    if (cfg.contains("density_flux_output_csv")) {
        const auto path = resolvePath(cfgDir, cfg.at("density_flux_output_csv").get<std::string>());
        if (std::filesystem::exists(path) ||
            std::filesystem::weakly_canonical(path) == std::filesystem::weakly_canonical(
                resolvePath(cfgDir, cfg.at("output_csv").get<std::string>())))
            throw std::invalid_argument("Density flux output requires a new, separate file");
        const bool tri3 = problem.newton.coupledOperator == "bvmethods_tri3_qf";
        if (state.populationLow.size() || state.stateVariables != "potential_density")
            throw std::invalid_argument("Edge samples require uncompensated density coordinates");
        std::ofstream out;
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open(path);
        out << "cell,node0,node1,carrier,flux,flux_A_per_um\n" << std::setprecision(17);
        auto write = [&](vela::Index i, vela::Index j, bool electron, double flux) {
            out << ',' << i << ',' << j << ',' << (electron ? "electron" : "hole")
                << ',' << flux << ',' << flux * diagnostics.continuityResidualToAPerUm << '\n';
        };
        if (tri3) {
            for (const auto& s : solver.evaluateTri3FluxSamples(state)) {
                out << s.cell;
                write(s.node0, s.node1, s.electron, s.flux);
            }
        } else {
            for (const auto& edge : solver.evaluateSgEdgeFluxDiagnostics(state)) {
                write(edge.node0, edge.node1, true, edge.electronFlux);
                write(edge.node0, edge.node1, false, edge.holeFlux);
            }
        }
        out.close();
    }
    writeNewtonCarrierTermProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh,
        problem.doping,
        diagnostics,
        options.electronImpactScale,
        options.holeImpactScale);
    const vela::NewtonBlockResidualInfo adjustedBlocks = adjustedCarrierTermBlocks(
        diagnostics,
        options.electronImpactScale,
        options.holeImpactScale);
    nlohmann::json result = {
        {"nodes", problem.mesh.numNodes()},
        {"row_count", diagnostics.rows.size()},
        {"scaled_state", diagnostics.residual.scaledState},
        {"potential_scale", diagnostics.residual.potentialScale},
        {"carrier_term_probe", {
            {"electron_impact_scale", options.electronImpactScale},
            {"hole_impact_scale", options.holeImpactScale},
            {"solved_equation_terms", options.solvedEquationTerms},
        }},
        {"block_residuals", {
            {"psi", diagnostics.residual.blockNorms.psi},
            {"phin", diagnostics.residual.blockNorms.phin},
            {"phip", diagnostics.residual.blockNorms.phip},
            {"combined", diagnostics.residual.blockNorms.combined},
        }},
        {"adjusted_block_residuals", {
            {"psi", adjustedBlocks.psi},
            {"phin", adjustedBlocks.phin},
            {"phip", adjustedBlocks.phip},
            {"combined", adjustedBlocks.combined},
        }},
    };
#ifdef VELA_ENABLE_HDF5_STATE
    if (state.stateVariables == "potential_density" && cfg.contains("state_file")) {
        auto binding = densityBinding(configFile, cfg);
        binding["csv_sha256"] = densityFileHash(resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()));
        if (cfg.contains("density_flux_output_csv"))
            binding["edges_sha256"] = densityFileHash(
                resolvePath(cfgDir, cfg.at("density_flux_output_csv").get<std::string>()));
        result["binding"] = std::move(binding);
        result["flux_to_A_per_um"] = diagnostics.continuityResidualToAPerUm;
    }
#endif
    return result;
}

void writeSgEdgeFluxProbeCsv(
    const std::filesystem::path& path,
    const std::vector<vela::CoupledDDEdgeFluxDiagnostic>& edges,
    const vela::UnitScalingConfig& scaling)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write SG edge flux probe CSV: " + path.string());
    out << "edge_id,node0,node1,x0,y0,x1,y1,length_m,couple_m,"
        << "net_doping_avg_m3,ni0_m3,ni1_m3,"
        << "electron_density0_m3,electron_density1_m3,"
        << "hole_density0_m3,hole_density1_m3,"
        << "psi0_V,psi1_V,phin0_V,phin1_V,"
        << "phip0_V,phip1_V,electric_field_V_m,electron_mobility_drive_V_m,electron_mobility_field_V_m,"
        << "electron_mobility_m2_V_s,hole_mobility_m2_V_s,"
        << "electron_eta0,electron_eta1,electron_drift_potential_V,"
        << "electron_generalized_einstein_factor,electron_bernoulli_argument,"
        << "electron_quasi_fermi_argument,electron_bernoulli_plus,"
        << "electron_bernoulli_minus,electron_flux,hole_flux,"
        << "electron_scaled_flux_per_couple_m,hole_scaled_flux_per_couple_m,"
        << "electron_particle_line_flux_per_m_s,hole_particle_line_flux_per_m_s,"
        << "electron_particle_flux_density_per_couple_m2_s,"
        << "hole_particle_flux_density_per_couple_m2_s,"
        << "electron_sg_boltzmann_decomposition_available,electron_sg_eta,"
        << "electron_sg_bernoulli_minus_eta,electron_sg_bernoulli_eta,"
        << "electron_sg_left_term_m3,electron_sg_right_term_m3,"
        << "electron_sg_signed_difference_m3,"
        << "electron_sg_reconstructed_flux,electron_sg_stable_flux,"
        << "electron_sg_high_precision_reference_flux,"
        << "electron_sg_high_precision_reference_term_scale,"
        << "electron_sg_log_left_over_right,electron_sg_right_factor_flux,"
        << "electron_sg_phin0_relative_V,electron_sg_phin1_relative_V,"
        << "electron_qf_reference0_V,electron_qf_reference1_V,"
        << "electron_sg_cancellation_condition,"
        << "electron_sg_prefactor0_m3,electron_sg_prefactor1_m3,hole_sg_prefactor0_m3,hole_sg_prefactor1_m3,"
        << "hole_sg_eta,hole_sg_reconstructed_flux,hole_sg_stable_flux,"
        << "hole_sg_high_precision_reference_flux,hole_sg_high_precision_reference_term_scale,split_sg_reference_decimal_digits\n";
    const vela::PhysicalUnitSystem& units = scaling.unitSystem();
    const vela::Real internalLength_m = units.internalLengthToMeters(1.0);
    out << std::setprecision(17);
    for (const auto& edge : edges) {
        out << edge.edgeId << ','
            << edge.node0 << ','
            << edge.node1 << ','
            << units.internalLengthToMeters(edge.x0) << ','
            << units.internalLengthToMeters(edge.y0) << ','
            << units.internalLengthToMeters(edge.x1) << ','
            << units.internalLengthToMeters(edge.y1) << ','
            << units.internalLengthToMeters(edge.length_m) << ','
            << units.internalLengthToMeters(edge.couple_m) << ','
            << units.internalConcentrationToM3(edge.netDopingAvg_m3) << ','
            << units.internalConcentrationToM3(edge.ni0_m3) << ','
            << units.internalConcentrationToM3(edge.ni1_m3) << ','
            << units.internalConcentrationToM3(edge.electronDensity0_m3) << ','
            << units.internalConcentrationToM3(edge.electronDensity1_m3) << ','
            << units.internalConcentrationToM3(edge.holeDensity0_m3) << ','
            << units.internalConcentrationToM3(edge.holeDensity1_m3) << ','
            << edge.psi0_V << ','
            << edge.psi1_V << ','
            << edge.phin0_V << ','
            << edge.phin1_V << ','
            << edge.phip0_V << ','
            << edge.phip1_V << ','
            << units.internalElectricFieldToVPerM(edge.electricField_V_m) << ','
            << units.internalElectricFieldToVPerM(
                edge.electronMobilityDriveInternal) << ','
            << units.internalElectricFieldToVPerM(
                   edge.electronMobilityField_V_m) << ','
            << units.internalMobilityToM2PerVS(edge.electronMobility_m2_V_s) << ','
            << units.internalMobilityToM2PerVS(edge.holeMobility_m2_V_s) << ','
            << edge.electronEta0 << ','
            << edge.electronEta1 << ','
            << edge.electronDriftPotential_V << ','
            << edge.electronGeneralizedEinsteinFactor << ','
            << edge.electronBernoulliArgument << ','
            << edge.electronQuasiFermiArgument << ','
            << edge.electronBernoulliPlus << ','
            << edge.electronBernoulliMinus << ','
            << edge.electronFlux << ','
            << edge.holeFlux << ','
            << edge.electronFluxPerInternalCouple / internalLength_m << ','
            << edge.holeFluxPerInternalCouple / internalLength_m << ','
            << edge.electronParticleLineFlux_per_m_s << ','
            << edge.holeParticleLineFlux_per_m_s << ','
            << edge.electronParticleLineFluxPerInternalCouple_per_m_s
                   / internalLength_m << ','
            << edge.holeParticleLineFluxPerInternalCouple_per_m_s
                   / internalLength_m << ','
            << static_cast<int>(edge.electronSgBoltzmannDecompositionAvailable) << ','
            << edge.electronSgEta << ','
            << edge.electronSgBernoulliMinusEta << ','
            << edge.electronSgBernoulliEta << ','
            << units.internalConcentrationToM3(edge.electronSgLeftTermInternal) << ','
            << units.internalConcentrationToM3(edge.electronSgRightTermInternal) << ','
            << units.internalConcentrationToM3(
                edge.electronSgSignedDifferenceInternal) << ','
            << edge.electronSgReconstructedFluxScaled << ','
            << edge.electronSgStableFluxScaled << ','
            << edge.electronSgHighPrecisionReferenceFluxScaled << ','
            << edge.electronSgHighPrecisionReferenceTermScaleScaled << ','
            << edge.electronSgLogLeftOverRight << ','
            << edge.electronSgRightFactorFluxScaled << ','
            << edge.electronSgPhin0Relative_V << ','
            << edge.electronSgPhin1Relative_V << ','
            << edge.electronQfReference0_V << ','
            << edge.electronQfReference1_V << ','
            << edge.electronSgCancellationCondition << ','
            << units.internalConcentrationToM3(edge.electronSgPopulationPrefactor0Internal) << ','
            << units.internalConcentrationToM3(edge.electronSgPopulationPrefactor1Internal) << ','
            << units.internalConcentrationToM3(edge.holeSgPopulationPrefactor0Internal) << ','
            << units.internalConcentrationToM3(edge.holeSgPopulationPrefactor1Internal) << ','
            << edge.holeSgEta << ',' << edge.holeSgReconstructedFluxScaled << ',' << edge.holeSgStableFluxScaled << ','
            << edge.holeSgHighPrecisionReferenceFluxScaled << ',' << edge.holeSgHighPrecisionReferenceTermScaleScaled << ','
            << edge.splitSgReferenceDecimalDigits << '\n';
    }
}

nlohmann::json runSgEdgeFluxProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state = readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const std::vector<vela::CoupledDDEdgeFluxDiagnostic> edges =
        solver.evaluateSgEdgeFluxDiagnostics(state);
    writeSgEdgeFluxProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        edges,
        problem.newton.inputScaling);
    if(cfg.contains("sg_operand_output_json")) {
        const auto selected=cfg.value("sg_operand_nodes",std::vector<vela::Index>{});
        nlohmann::json records=nlohmann::json::array();
        for(const auto& edge:edges) {
            if(!selected.empty() && std::find(selected.begin(),selected.end(),edge.node0)==selected.end()
               && std::find(selected.begin(),selected.end(),edge.node1)==selected.end())continue;
            if(edge.splitSgOperandsJson.empty())throw std::invalid_argument("Exact SG operand export requires the split runtime");
            auto row=nlohmann::json::parse(edge.splitSgOperandsJson);
            row["edge_id"]=edge.edgeId;row["node0"]=edge.node0;row["node1"]=edge.node1;
            records.push_back(std::move(row));
        }
        if(records.empty())throw std::invalid_argument("SG operand selection has no supported edges");
        const auto path=resolvePath(cfgDir,cfg.at("sg_operand_output_json").get<std::string>());
        std::ofstream out(path);if(!out)throw std::runtime_error("Cannot write SG operand sidecar: "+path);
        out << nlohmann::json{{"schema","vela.split-sg-sidecar.v1"},{"reference_decimal_digits",200},
            {"internal_concentration_to_m3",problem.newton.inputScaling.unitSystem().internalConcentrationToM3(1.)},
            {"records",std::move(records)}}.dump(2) << '\n';
    }
    return {
        {"nodes", problem.mesh.numNodes()},
        {"edge_count", edges.size()},
    };
}

void writeElectronTransportFactorProbeCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const std::vector<vela::CoupledDDElectronTransportFactorDiagnostic>& rows)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error(
            "Cannot write electron transport factor probe CSV: " + path.string());
    out << std::setprecision(17);
    out << "mask,mobility_state,mobility_drive,bernoulli_weights,"
        << "carrier_population,node_id,x,y,electron_flux\n";
    for (const auto& row : rows) {
        const vela::Node& node = mesh.getNode(row.nodeId);
        out << row.mask << ','
            << ((row.mask & 1) != 0) << ','
            << ((row.mask & 2) != 0) << ','
            << ((row.mask & 4) != 0) << ','
            << ((row.mask & 8) != 0) << ','
            << row.nodeId << ',' << node.x << ',' << node.y << ','
            << row.electronFlux << '\n';
    }
}

nlohmann::json runElectronTransportFactorProbe(
    const std::string& configFile,
    const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, cfgDir);
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    nlohmann::json replacementConfig = cfg;
    replacementConfig["state_file"] =
        cfg.at("replacement_state_file").get<std::string>();
    const vela::DDSolution replacement = readExternalState(
        cfgDir, replacementConfig, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const auto rows = solver.evaluateElectronTransportFactorDiagnostics(
        state, replacement);
    writeElectronTransportFactorProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh, rows);
    return {
        {"nodes", problem.mesh.numNodes()},
        {"variant_count", 16},
        {"row_count", rows.size()},
        {"diagnostic_schema", "vela.electron_transport_factor_probe.v1"},
        {"production_defaults_changed", false},
    };
}

void writeElectronTransportSecantFactorProbeCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const std::vector<vela::CoupledDDElectronTransportFactorDiagnostic>& rows)
{
    std::ofstream out(path);
    if (!out.is_open()) {
        throw std::runtime_error(
            "Cannot write electron transport secant-factor probe CSV: "
            + path.string());
    }
    out << std::setprecision(17);
    out << "mask,mobility,sg_secant_conductance,qf_log_imbalance,"
        << "node_id,x,y,electron_flux\n";
    for (const auto& row : rows) {
        const vela::Node& node = mesh.getNode(row.nodeId);
        out << row.mask << ','
            << ((row.mask & 1) != 0) << ','
            << ((row.mask & 2) != 0) << ','
            << ((row.mask & 4) != 0) << ','
            << row.nodeId << ',' << node.x << ',' << node.y << ','
            << row.electronFlux << '\n';
    }
}

void writeElectronTransportSecantFactorEdgeProbeCsv(
    const std::filesystem::path& path,
    const vela::DeviceMesh& mesh,
    const std::vector<vela::CoupledDDElectronTransportSecantEdgeDiagnostic>& rows)
{
    std::vector<std::string> nodeContacts(mesh.numNodes());
    for (const vela::Contact& contact : mesh.contacts()) {
        for (vela::Index node : contact.node_ids) {
            if (!nodeContacts[node].empty())
                nodeContacts[node] += ';';
            nodeContacts[node] += contact.name;
        }
    }
    std::ofstream out(path);
    if (!out.is_open()) {
        throw std::runtime_error(
            "Cannot write electron transport secant-factor edge CSV: "
            + path.string());
    }
    out << std::setprecision(17);
    out << "mask,mobility,sg_secant_conductance,qf_log_imbalance,"
        << "edge_id,node0,node1,node0_contacts,node1_contacts,"
        << "node0_constrained,node1_constrained,x0,y0,x1,y1,"
        << "midpoint_x,midpoint_y,electron_flux\n";
    for (const auto& row : rows) {
        const vela::Node& node0 = mesh.getNode(row.node0);
        const vela::Node& node1 = mesh.getNode(row.node1);
        out << row.mask << ','
            << ((row.mask & 1) != 0) << ','
            << ((row.mask & 2) != 0) << ','
            << ((row.mask & 4) != 0) << ','
            << row.edgeId << ',' << row.node0 << ',' << row.node1 << ','
            << nodeContacts[row.node0] << ',' << nodeContacts[row.node1] << ','
            << row.node0Constrained << ',' << row.node1Constrained << ','
            << node0.x << ',' << node0.y << ',' << node1.x << ',' << node1.y
            << ',' << 0.5 * (node0.x + node1.x)
            << ',' << 0.5 * (node0.y + node1.y)
            << ',' << row.electronFlux << '\n';
    }
}

nlohmann::json runElectronTransportSecantFactorProbe(
    const std::string& configFile,
    const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, cfgDir);
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    nlohmann::json replacementConfig = cfg;
    replacementConfig["state_file"] =
        cfg.at("replacement_state_file").get<std::string>();
    const vela::DDSolution replacement = readExternalState(
        cfgDir, replacementConfig, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const auto evaluation =
        solver.evaluateElectronTransportSecantFactorDiagnostics(
            state, replacement);
    writeElectronTransportSecantFactorProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh, evaluation.nodes);
    if (cfg.contains("edge_output_csv")) {
        writeElectronTransportSecantFactorEdgeProbeCsv(
            resolvePath(cfgDir, cfg.at("edge_output_csv").get<std::string>()),
            problem.mesh, evaluation.edges);
    }
    return {
        {"nodes", problem.mesh.numNodes()},
        {"variant_count", 8},
        {"row_count", evaluation.nodes.size()},
        {"edge_row_count", evaluation.edges.size()},
        {"diagnostic_schema", "vela.electron_transport_secant_factor_probe.v2"},
        {"production_defaults_changed", false},
    };
}

void writeTransportEdgeJacobianProbeCsv(
    const std::filesystem::path& path,
    const std::vector<vela::CoupledDDTransportEdgeJacobianDiagnostic>& records,
    const vela::UnitScalingConfig& scaling)
{
    const vela::PhysicalUnitSystem& units = scaling.unitSystem();
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error(
            "Cannot write transport edge Jacobian probe CSV: " + path.string());
    out << "edge_id,carrier,node0,node1,row_node,column_node,row_endpoint,column_endpoint,"
        << "length_m,couple_m,qfp_drive_V_m,d_qfp_drive_d_column_per_m,"
        << "mobility_m2_V_s,d_mobility_d_column_m2_V2_s,"
        << "bernoulli_node0,bernoulli_node1,carrier_density_node0_m3,"
        << "carrier_density_node1_m3,flux_physical,flux_scaled,row_sign,"
        << "production_frozen_mobility_derivative_physical,"
        << "frozen_mobility_fd_derivative_physical,"
        << "live_mobility_fd_derivative_physical,"
        << "mobility_response_derivative_physical,"
        << "live_minus_frozen_fd_derivative_physical,"
        << "bernoulli_qfp_derivative_physical,"
        << "carrier_population_derivative_physical,"
        << "production_row_derivative_scaled,live_mobility_row_derivative_scaled,"
        << "row_constrained,column_constrained,"
        << "contact_eliminated_production_edge_derivative,contact_identity_entry,"
        << "continuity_row_weight,solver_production_edge_derivative,"
        << "solver_contact_identity_entry\n";
    out << std::setprecision(17);
    for (const auto& record : records) {
        out << record.edgeId << ',' << record.carrier << ','
            << record.node0 << ',' << record.node1 << ','
            << record.rowNode << ',' << record.columnNode << ','
            << record.rowEndpoint << ',' << record.columnEndpoint << ','
            << units.internalLengthToMeters(record.lengthInternal) << ','
            << units.internalLengthToMeters(record.coupleInternal) << ','
            << units.internalElectricFieldToVPerM(record.qfpDriveInternal) << ','
            << units.internalElectricFieldToVPerM(record.dQfpDriveDColumnInternal) << ','
            << units.internalMobilityToM2PerVS(record.mobilityInternal) << ','
            << units.internalMobilityToM2PerVS(record.dMobilityDColumnInternal) << ','
            << record.bernoulliNode0 << ',' << record.bernoulliNode1 << ','
            << units.internalConcentrationToM3(record.carrierDensityNode0Internal) << ','
            << units.internalConcentrationToM3(record.carrierDensityNode1Internal) << ','
            << record.fluxPhysical << ',' << record.fluxScaled << ','
            << record.rowSign << ','
            << record.productionFrozenMobilityDerivativePhysical << ','
            << record.frozenMobilityFiniteDifferenceDerivativePhysical << ','
            << record.liveMobilityFiniteDifferenceDerivativePhysical << ','
            << record.mobilityResponseDerivativePhysical << ','
            << record.liveMinusFrozenFiniteDifferenceDerivativePhysical << ','
            << record.bernoulliQfpDerivativePhysical << ','
            << record.carrierPopulationDerivativePhysical << ','
            << record.productionRowDerivativeScaled << ','
            << record.liveMobilityRowDerivativeScaled << ','
            << static_cast<int>(record.rowConstrained) << ','
            << static_cast<int>(record.columnConstrained) << ','
            << record.contactEliminatedProductionEdgeDerivative << ','
            << record.contactIdentityEntry << ','
            << record.continuityRowWeight << ','
            << record.solverProductionEdgeDerivative << ','
            << record.solverContactIdentityEntry << '\n';
    }
}

nlohmann::json runTransportEdgeJacobianProbe(
    const std::string& configFile,
    const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const vela::Real step = cfg.value("physical_finite_difference_step_V", 1.0e-7);
    const auto records =
        solver.evaluateTransportEdgeJacobianDiagnostics(state, step);
    writeTransportEdgeJacobianProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        records,
        problem.newton.inputScaling);
    return {
        {"nodes", problem.mesh.numNodes()},
        {"record_count", records.size()},
        {"physical_finite_difference_step_V", step},
    };
}

void writeEdgeMobilityProbeCsv(const std::filesystem::path& path,
                               const vela::DeviceMesh& mesh,
                               const vela::DopingModel& doping,
                               const vela::DDSolution& state,
                               const vela::MaterialDatabase& matdb,
                               const vela::NewtonConfig& newton,
                               const EdgeMobilityDriveOverride* driveOverride,
                               const std::string& driveOverrideProvenance)
{
    const auto& edgeCells = vela::detail::buildEdgeCellMap(mesh);
    const auto cellMaterials = vela::detail::buildCellMaterials(
        mesh, matdb, newton.temperature_K);
    vela::detail::validateElementBoxMobilityContext(mesh,newton.mobility,newton.regionResolvedInterfaceAssembly);
    if (vela::usesElementHighField(newton.mobility) || vela::usesMasettiElementHighField(newton.mobility))
        throw std::invalid_argument("Use element_box_probe for element HFS; vertex saturation uses a separate drive per cell.");
    const auto effectiveCoupling = vela::detail::computeEffectiveTransportEdgeCouplings(
        mesh, edgeCells, cellMaterials, newton.regionResolvedInterfaceAssembly);
    vela::MobilityModelConfig mobilityConfig = newton.mobility;
    vela::detail::prepareCarrierFieldProjectors(mobilityConfig, mesh, edgeCells, cellMaterials);
    vela::detail::updateSurfaceMobilityCellGeometry(
        mobilityConfig, mesh, edgeCells, state.psi,
        mobilityConfig.surface.coordinateFieldFactor, &cellMaterials);
    const bool cellLocalDrive = mobilityConfig.usesCellLocalHighField();
    auto lowFieldConfig = mobilityConfig;
    if (cellLocalDrive)
        lowFieldConfig.highFieldGradientDiscretization = "edge_projection";
    const std::unique_ptr<vela::MobilityModel> mobility =
        vela::makeMobilityModel(mobilityConfig);
    const vela::PhysicalUnitSystem& units = newton.inputScaling.unitSystem();
    const vela::Real fieldFactor = units.fieldFromCoordinateDeltaFactor();
    const std::vector<vela::Real> contactElectricFields =
        newton.mobility.useElectricFieldAtGradQfContacts()
        ? vela::detail::contactCellElectricFieldEdgeMagnitudesForMobility(
              newton.mobility, mesh, edgeCells, cellMaterials,
              state.psi, fieldFactor)
        : std::vector<vela::Real>{};

    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error("Cannot write edge mobility probe CSV: " + path.string());
    out << std::setprecision(17);
    out << "edge_id,node0,node1,x0,y0,x1,y1,length_m,couple_m,"
        << "donors_avg_m3,acceptors_avg_m3,net_doping_avg_m3,"
        << "electron_density_avg_m3,hole_density_avg_m3,"
        << "electric_field_V_m,electron_qf_field_V_m,"
        << "hole_qf_field_V_m,electron_mobility_field_V_m,"
        << "hole_mobility_field_V_m,electron_low_field_mobility_m2_V_s,"
        << "hole_low_field_mobility_m2_V_s,electron_final_mobility_m2_V_s,"
        << "hole_final_mobility_m2_V_s,electron_saturation_velocity_m_s,"
        << "hole_saturation_velocity_m_s,electron_field_beta,hole_field_beta,"
        << "electron_high_field_ratio,hole_high_field_ratio,"
        << "electron_limiter_denominator,hole_limiter_denominator,"
        << "electron_mean_mobility_formula_denominator,"
        << "hole_mean_mobility_formula_denominator,"
        << "electron_mobility_limiter,hole_mobility_limiter,"
        << "electron_reconstructed_final_mobility_m2_V_s,"
        << "hole_reconstructed_final_mobility_m2_V_s,"
        << "electron_limiter_reconstruction_error,"
        << "hole_limiter_reconstruction_error,"
        << "electron_mean_mobility_aggregation_error,"
        << "hole_mean_mobility_aggregation_error,drive_provenance,"
        << "adjacent_cell_count\n";

    for (vela::Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const vela::Edge& edge = mesh.getEdge(edgeId);
        const vela::Node& n0 = mesh.getNode(edge.n0);
        const vela::Node& n1 = mesh.getNode(edge.n1);
        const vela::Real length = edge.length;
        if (length <= 0.0)
            continue;
        const int i0 = static_cast<int>(edge.n0);
        const int i1 = static_cast<int>(edge.n1);
        const vela::Real electricField = std::abs(state.psi(i1) - state.psi(i0)) / length * fieldFactor;
        const vela::Real electronQfField = std::abs(state.phin(i1) - state.phin(i0)) / length * fieldFactor;
        const vela::Real holeQfField = std::abs(state.phip(i1) - state.phip(i0)) / length * fieldFactor;
        const vela::Real electronMobilityField = driveOverride
            ? units.vPerMToInternalElectricField(driveOverride->electronDriveVPerM[edgeId])
            :
            vela::detail::mobilityHighFieldDrivingField(
                newton.mobility, edgeId,
                electronQfField,
                electricField, contactElectricFields);
        const vela::Real holeMobilityField = driveOverride
            ? units.vPerMToInternalElectricField(driveOverride->holeDriveVPerM[edgeId])
            :
            vela::detail::mobilityHighFieldDrivingField(
                newton.mobility, edgeId,
                holeQfField,
                electricField, contactElectricFields);
        const vela::detail::EdgeMobilityCarrierState carrierState{
            state.n(i0), state.n(i1), state.p(i0), state.p(i1), &state.n, &state.p,
            &state.phin, &state.phip, nullptr, driveOverride != nullptr};
        const vela::Real electronLowField = vela::detail::edgeMobility(
            edgeCells, mesh, doping, *mobility, cellMaterials, edgeId,
            vela::CarrierType::Electron, 0.0, &lowFieldConfig, &state.psi,
            &carrierState);
        const vela::Real holeLowField = vela::detail::edgeMobility(
            edgeCells, mesh, doping, *mobility, cellMaterials, edgeId,
            vela::CarrierType::Hole, 0.0, &lowFieldConfig, &state.psi,
            &carrierState);
        const vela::Real electronFinal = vela::detail::edgeMobility(
            edgeCells, mesh, doping, *mobility, cellMaterials, edgeId,
            vela::CarrierType::Electron, electronMobilityField,
            &mobilityConfig, &state.psi, &carrierState);
        const vela::Real holeFinal = vela::detail::edgeMobility(
            edgeCells, mesh, doping, *mobility, cellMaterials, edgeId,
            vela::CarrierType::Hole, holeMobilityField,
            &mobilityConfig, &state.psi, &carrierState);
        const vela::Real electronRatio =
            electronLowField * std::abs(electronMobilityField) /
            mobilityConfig.electronField.saturationVelocity;
        const vela::Real holeRatio =
            holeLowField * std::abs(holeMobilityField) /
            mobilityConfig.holeField.saturationVelocity;
        const vela::Real electronMeanFormulaDenominator = std::pow(
            1.0 + std::pow(electronRatio, mobilityConfig.electronField.beta),
            1.0 / mobilityConfig.electronField.beta);
        const vela::Real holeMeanFormulaDenominator = std::pow(
            1.0 + std::pow(holeRatio, mobilityConfig.holeField.beta),
            1.0 / mobilityConfig.holeField.beta);
        const vela::Real electronLimiter =
            electronLowField > 0.0 ? electronFinal / electronLowField : 0.0;
        const vela::Real holeLimiter =
            holeLowField > 0.0 ? holeFinal / holeLowField : 0.0;
        // The production edge mobility is an average of per-cell nonlinear
        // HFS values.  Applying the formula once to the averaged low-field
        // mobility is therefore only a diagnostic approximation.  Report the
        // exact effective edge denominator separately and retain the
        // approximation residual as the aggregation error.
        const vela::Real electronDenominator = electronLimiter > 0.0
            ? 1.0 / electronLimiter : std::numeric_limits<vela::Real>::infinity();
        const vela::Real holeDenominator = holeLimiter > 0.0
            ? 1.0 / holeLimiter : std::numeric_limits<vela::Real>::infinity();
        const vela::Real electronReconstructed = electronLimiter > 0.0
            ? electronLowField / electronDenominator : electronFinal;
        const vela::Real holeReconstructed = holeLimiter > 0.0
            ? holeLowField / holeDenominator : holeFinal;
        const vela::Real electronMeanFormulaReconstructed =
            electronLowField / electronMeanFormulaDenominator;
        const vela::Real holeMeanFormulaReconstructed =
            holeLowField / holeMeanFormulaDenominator;
        const vela::Real donors = 0.5 * (
            doping.donors(edge.n0) + doping.donors(edge.n1));
        const vela::Real acceptors = 0.5 * (
            doping.acceptors(edge.n0) + doping.acceptors(edge.n1));
        const vela::Real netDoping = donors - acceptors;
        const vela::Real electronDensity = 0.5 * (state.n(i0) + state.n(i1));
        const vela::Real holeDensity = 0.5 * (state.p(i0) + state.p(i1));
        const auto relativeError = [](vela::Real actual, vela::Real expected) {
            return std::abs(actual - expected) /
                std::max({std::abs(actual), std::abs(expected), 1.0e-300});
        };
        const std::string driveProvenance = driveOverride
            ? driveOverrideProvenance
            : mobilityConfig.projectsCarrier(false) ? "box_partial_layer_grad_qf"
            : mobilityConfig.usesBoxPartialLayer() ? "electron_box_partial_layer_grad_qf"
            : cellLocalDrive ? "element_box_cell_grad_qf"
            : mobilityConfig.highFieldDrivingForce == "quasi_fermi_gradient"
                ? "edge_projection_grad_qf"
                : "edge_electric_field";

        out << edgeId << ','
            << edge.n0 << ','
            << edge.n1 << ','
            << units.internalLengthToMeters(n0.x) << ','
            << units.internalLengthToMeters(n0.y) << ','
            << units.internalLengthToMeters(n1.x) << ','
            << units.internalLengthToMeters(n1.y) << ','
            << units.internalLengthToMeters(length) << ','
            << units.internalLengthToMeters(effectiveCoupling[edgeId]) << ','
            << units.internalConcentrationToM3(donors) << ','
            << units.internalConcentrationToM3(acceptors) << ','
            << units.internalConcentrationToM3(netDoping) << ','
            << units.internalConcentrationToM3(electronDensity) << ','
            << units.internalConcentrationToM3(holeDensity) << ','
            << units.internalElectricFieldToVPerM(electricField) << ','
            << units.internalElectricFieldToVPerM(electronQfField) << ','
            << units.internalElectricFieldToVPerM(holeQfField) << ','
            << units.internalElectricFieldToVPerM(electronMobilityField) << ','
            << units.internalElectricFieldToVPerM(holeMobilityField) << ','
            << units.internalMobilityToM2PerVS(electronLowField) << ','
            << units.internalMobilityToM2PerVS(holeLowField) << ','
            << units.internalMobilityToM2PerVS(electronFinal) << ','
            << units.internalMobilityToM2PerVS(holeFinal) << ','
            << units.internalVelocityToMPerS(
                mobilityConfig.electronField.saturationVelocity) << ','
            << units.internalVelocityToMPerS(
                mobilityConfig.holeField.saturationVelocity) << ','
            << mobilityConfig.electronField.beta << ','
            << mobilityConfig.holeField.beta << ','
            << electronRatio << ','
            << holeRatio << ','
            << electronDenominator << ','
            << holeDenominator << ','
            << electronMeanFormulaDenominator << ','
            << holeMeanFormulaDenominator << ','
            << electronLimiter << ','
            << holeLimiter << ','
            << units.internalMobilityToM2PerVS(electronReconstructed) << ','
            << units.internalMobilityToM2PerVS(holeReconstructed) << ','
            << relativeError(electronFinal, electronReconstructed) << ','
            << relativeError(holeFinal, holeReconstructed) << ','
            << relativeError(electronFinal, electronMeanFormulaReconstructed) << ','
            << relativeError(holeFinal, holeMeanFormulaReconstructed) << ','
            << driveProvenance << ','
            << edgeCells[edgeId].size()
            << '\n';
    }
}

nlohmann::json runIALMobilityPointProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    const auto directory = configDirectory(configFile);
    const auto config = vela::mobilityModelConfigFromJson(cfg.at("mobility"));
    if (!vela::isIALMobilityModel(config))
        throw std::invalid_argument("ialmob_point_probe requires slot_ialmob or ialmob_field");
    if (cfg.contains("scaling"))
        throw std::invalid_argument("ialmob_point_probe inputs are explicitly SI; omit scaling");
    const vela::IALMobility model(config);
    const auto material = vela::MaterialDatabase{}.getMaterial("Si", cfg.value("temperature_K", 300.0));
    std::ifstream input(resolvePath(directory, cfg.at("points_file").get<std::string>()));
    if (!input) throw std::runtime_error("Cannot read IALMob point inputs");
    nlohmann::json points;
    input >> points;
    if (!points.is_array() || points.empty())
        throw std::invalid_argument("IALMob point inputs must be a nonempty array");
    const std::filesystem::path output = resolvePath(directory, cfg.at("output_csv").get<std::string>());
    std::filesystem::create_directories(output.parent_path());
    std::ofstream out(output);
    if (!out) throw std::runtime_error("Cannot write IALMob point probe");
    out << std::setprecision(17) << "node_id,carrier,mobility_cm2_V_s,low_field_cm2_V_s,"
        "coulomb_3d_cm2_V_s,coulomb_2d_cm2_V_s,coulomb_cm2_V_s,"
        "phonon_3d_cm2_V_s,phonon_2d_cm2_V_s,phonon_cm2_V_s,roughness_cm2_V_s,"
        "screening,F,G,interface_damping,coulomb_damping,bulk_weight\n";
    std::unordered_set<int> seen;
    for (const auto& point : points) {
        const int node = point.at("node_id").get<int>();
        if (node < 0 || !seen.insert(node).second)
            throw std::invalid_argument("IALMob point node ids must be unique and nonnegative");
        const auto number = [&](const std::string& key) {
            const auto value = point.at(key).get<vela::Real>();
            if (!std::isfinite(value) || value < 0.0)
                throw std::invalid_argument("IALMob point value must be finite and nonnegative: " + key);
            return value;
        };
        const vela::MobilityDopants dopants{number("donors_m3"), number("acceptors_m3")};
        const auto n = number("electrons_m3"), p = number("holes_m3");
        const auto distance = number("interface_distance_m");
        for (auto carrier : {vela::CarrierType::Electron, vela::CarrierType::Hole}) {
            const bool electron = carrier == vela::CarrierType::Electron;
            const std::string name = electron ? "electron" : "hole";
            const auto field = number(name + "_driving_field_V_per_m");
            const auto normal = number(name + "_normal_field_V_per_m");
            const auto components = model.components(material, carrier, dopants, n, p, normal, distance);
            const auto mobility = electron ? model.electronMobility(material, 0, n, p, field, normal, distance, dopants) :
                model.holeMobility(material, 0, n, p, field, normal, distance, dopants);
            out << node << ',' << name << ',' << mobility * 1e4 << ',' << components.lowField << ','
                << components.coulomb3D << ',' << components.coulomb2D << ',' << components.coulomb << ','
                << components.phonon3D << ',' << components.phonon2D << ',' << components.phonon << ','
                << components.roughness << ',' << components.screening << ',' << components.F << ',' << components.G << ','
                << components.interfaceDamping << ',' << components.coulombDamping << ',' << components.bulkWeight << '\n';
        }
    }
    return {{"points", points.size()}, {"mobility_model", config.model}, {"input_units", "SI"},
            {"output_mobility_units", "cm2/(V s)"}, {"qualification", "pointwise model evaluation only"}};
}

nlohmann::json runElementBoxProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    NewtonProblem problem=loadNewtonProblem(configFile,cfg);
    const auto& mesh=problem.mesh;auto config=problem.newton.mobility;
    vela::detail::validateElementBoxMobilityContext(mesh,config,problem.newton.regionResolvedInterfaceAssembly);
    if(config.edgeAveraging!="element_box" && config.edgeAveraging!="element_box_phumob")
        throw std::invalid_argument("element_box_probe requires a box mobility policy.");
    const bool masettiElementField=vela::usesMasettiElementHighField(config);
    const bool stateDependent=config.edgeAveraging=="element_box_phumob" || masettiElementField;
    std::unique_ptr<DDStateCliScope> stateScope;
    if(stateDependent)stateScope=std::make_unique<DDStateCliScope>(problem,cfg,configDirectory(configFile));
    const auto state=stateDependent ? readExternalState(configDirectory(configFile),cfg,mesh.numNodes()) : vela::DDSolution{};
    const vela::detail::EdgeMobilityCarrierState populations{0.,0.,0.,0.,&state.n,&state.p,&state.phin,&state.phip};
    const auto materials=vela::detail::buildCellMaterials(mesh,problem.matdb,problem.newton.temperature_K);
    if(masettiElementField)
        vela::detail::updateElementHighFieldGeometry(config,mesh,vela::detail::buildEdgeCellMap(mesh),materials);
    if(vela::usesElementDistanceLombardi(config))
        vela::detail::updateSurfaceMobilityCellGeometry(config,mesh,vela::detail::buildEdgeCellMap(mesh),state.psi,config.surface.coordinateFieldFactor,&materials);
    const auto model=vela::makeMobilityModel(config);
    const auto& units=problem.newton.inputScaling.unitSystem();
    const double length=units.internalLengthToMeters(1.);
    const auto path=resolvePath(configDirectory(configFile),cfg.at("output_csv").get<std::string>());
    std::ofstream out(path);if(!out) throw std::runtime_error("Cannot open element box probe output.");
    out<<std::setprecision(17)<<"cell_id,local_vertex,node_id,coefficient_next,measure_m2,electron_mobility_m2_V_s,hole_mobility_m2_V_s\n";
    for(vela::Index cid=0;cid<mesh.numCells();++cid) {
        const auto& cell=mesh.getCell(cid);const auto measure=vela::detail::cellBoxNodeMeasures(mesh,cid);
        const auto& g=mesh.poissonCellEdgeCoefficients(cid);const auto& material=materials[cid];
        const bool transport=vela::detail::isTransportMaterial(material);
        const double n=transport?vela::detail::elementBoxCellMobility(mesh,problem.doping,*model,material,cid,vela::CarrierType::Electron,&config,&populations,&state.psi):0.;
        const double p=transport?vela::detail::elementBoxCellMobility(mesh,problem.doping,*model,material,cid,vela::CarrierType::Hole,&config,&populations,&state.psi):0.;
        for(std::size_t k=0;k<3;++k)
            out<<cid<<','<<k<<','<<cell.node_ids[k]<<','<<g[k]<<','<<measure[k]*length*length<<','
               <<n*config.internalMobilityToM2PerVS<<','<<p*config.internalMobilityToM2PerVS<<'\n';
    }
    return {{"cells",mesh.numCells()},{"transferred_edges",mesh.lastGeometryBuildReport().transferredCellBoxEdges},
            {"state_evaluation","physical_double_fields"},
            {"input_has_split_state",state.packedLow.size()!=0},
            {"split_low_components_used",false}};
}

nlohmann::json runEdgeMobilityProbe(const std::string& configFile, const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const vela::DDSolution state = readExternalState(cfgDir, cfg, problem.mesh.numNodes());

    std::optional<EdgeMobilityDriveOverride> driveOverride;
    std::string driveOverrideProvenance;
    if (cfg.contains("mobility_drive_override_csv")) {
        driveOverride = readEdgeMobilityDriveCsv(
            resolvePath(
                cfgDir,
                cfg.at("mobility_drive_override_csv").get<std::string>()),
            problem.mesh.numEdges());
        driveOverrideProvenance = cfg.value(
            "mobility_drive_override_provenance",
            std::string("external_edge_drive_csv"));
        if (driveOverrideProvenance.empty()) {
            throw std::invalid_argument(
                "mobility_drive_override_provenance must not be empty");
        }
    }

    writeEdgeMobilityProbeCsv(
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>()),
        problem.mesh,
        problem.doping,
        state,
        problem.matdb,
        problem.newton,
        driveOverride ? &*driveOverride : nullptr,
        driveOverrideProvenance);

    return {
        {"nodes", problem.mesh.numNodes()},
        {"edge_count", problem.mesh.numEdges()},
        {"temperature_K", problem.newton.temperature_K},
        {"mobility_model", problem.newton.mobility.model},
        {"high_field_driving_force", problem.newton.mobility.highFieldDrivingForce},
        {"high_field_gradient_discretization",
         problem.newton.mobility.highFieldGradientDiscretization},
        {"diagnostic_schema", "vela.edge_mobility_probe.v2"},
        {"state_carrier_populations_used", true},
        {"external_mobility_drive_override_used", driveOverride.has_value()},
        {"mobility_drive_override_provenance",
         driveOverride ? driveOverrideProvenance : ""},
    };
}

nlohmann::json runNewtonJacobianBlockProbe(const std::string& configFile,
                                           const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, configDirectory(configFile));
    const std::filesystem::path statePath =
        resolvePath(cfgDir, cfg.at("state_file").get<std::string>());
    const vela::DDSolution state =
        vela::readDDSolutionState(
            statePath,
            problem.mesh.numNodes(),
            problem.newton.inputScaling);
    const vela::Real fdStep = cfg.value("finite_difference_step", 1.0e-7);
    const std::string fdMode =
        cfg.value("finite_difference_mode", std::string("double_symmetric"));
    std::vector<std::string> blocks;
    if (cfg.contains("blocks")) {
        if (!cfg.at("blocks").is_array())
            throw std::invalid_argument("newton_jacobian_block_probe blocks must be an array.");
        for (const auto& value : cfg.at("blocks"))
            blocks.push_back(value.get<std::string>());
    }
    std::vector<vela::Index> columnNodes;
    if (cfg.contains("column_nodes")) {
        if (!cfg.at("column_nodes").is_array()) {
            throw std::invalid_argument(
                "newton_jacobian_block_probe column_nodes must be an array.");
        }
        for (const auto& value : cfg.at("column_nodes"))
            columnNodes.push_back(value.get<vela::Index>());
    }

    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const auto rows =
        solver.evaluateJacobianBlockAudit(
            state, fdStep, blocks, fdMode, columnNodes);

    const std::filesystem::path outputPath =
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>());
    if (!outputPath.parent_path().empty())
        std::filesystem::create_directories(outputPath.parent_path());
    std::ofstream out(outputPath);
    if (!out.is_open())
        throw std::runtime_error("Cannot write jacobian block probe CSV: " + outputPath.string());
    out << "block,analytic_norm,fd_norm,diff_norm,rel_diff,"
        << "analytic_psi_column_norm,fd_psi_column_norm,diff_psi_column_norm,rel_psi_column_diff,"
        << "analytic_phin_column_norm,fd_phin_column_norm,diff_phin_column_norm,rel_phin_column_diff,"
        << "analytic_phip_column_norm,fd_phip_column_norm,diff_phip_column_norm,rel_phip_column_diff,"
        << "analytic_electron_phin_norm,fd_electron_phin_norm,diff_electron_phin_norm,rel_electron_phin_diff,"
        << "analytic_electron_phip_norm,fd_electron_phip_norm,diff_electron_phip_norm,rel_electron_phip_diff,"
        << "analytic_hole_phin_norm,fd_hole_phin_norm,diff_hole_phin_norm,rel_hole_phin_diff,"
        << "analytic_hole_phip_norm,fd_hole_phip_norm,diff_hole_phip_norm,rel_hole_phip_diff\n";
    out << std::setprecision(17);
    for (const auto& row : rows) {
        out << row.block << ','
            << row.analyticNorm << ','
            << row.fdNorm << ','
            << row.diffNorm << ','
            << row.relDiff << ','
            << row.analyticPsiColumnNorm << ','
            << row.fdPsiColumnNorm << ','
            << row.diffPsiColumnNorm << ','
            << row.relPsiColumnDiff << ','
            << row.analyticPhinColumnNorm << ','
            << row.fdPhinColumnNorm << ','
            << row.diffPhinColumnNorm << ','
            << row.relPhinColumnDiff << ','
            << row.analyticPhipColumnNorm << ','
            << row.fdPhipColumnNorm << ','
            << row.diffPhipColumnNorm << ','
            << row.relPhipColumnDiff << ','
            << row.analyticElectronPhinNorm << ','
            << row.fdElectronPhinNorm << ','
            << row.diffElectronPhinNorm << ','
            << row.relElectronPhinDiff << ','
            << row.analyticElectronPhipNorm << ','
            << row.fdElectronPhipNorm << ','
            << row.diffElectronPhipNorm << ','
            << row.relElectronPhipDiff << ','
            << row.analyticHolePhinNorm << ','
            << row.fdHolePhinNorm << ','
            << row.diffHolePhinNorm << ','
            << row.relHolePhinDiff << ','
            << row.analyticHolePhipNorm << ','
            << row.fdHolePhipNorm << ','
            << row.diffHolePhipNorm << ','
            << row.relHolePhipDiff << '\n';
    }

    nlohmann::json result = {
        {"nodes", problem.mesh.numNodes()},
        {"blocks", rows.size()},
        {"column_nodes", columnNodes},
        {"finite_difference_mode", fdMode},
        {"output_csv", outputPath.string()},
    };
    for (const auto& row : rows) {
        if (!row.configurationFingerprint.empty()) {
            result["impact_configuration_fingerprint"] =
                row.configurationFingerprint;
            result["impact_active_branch_fingerprint"] =
                row.activeBranchFingerprint;
            break;
        }
    }
    return result;
}

nlohmann::json qualifyElectronVolumeResponse(
    const std::string& configFile, const nlohmann::json& cfg,
    const NewtonProblem& problem, const vela::NewtonSolver& solver,
    const vela::DDSolution& state, const std::string& contact,
    vela::Real currentScale,
    const vela::NewtonTerminalCurrentAdjointEvaluation& evaluation)
{
    // Diagnostic only: evaluate both operators on the same frozen state.
    // No nonlinear solve and no mutation of the source configuration/state.
    const bool candidate = problem.newton.regionResolvedInterfaceAssembly
        .poissonElectronTransportNodeVolume;
    auto alternateConfig = cfg;
    alternateConfig["solver"]["region_resolved_interface_assembly"]
        ["poisson_electron_transport_node_volume"] = !candidate;
    const NewtonProblem alternate = loadNewtonProblem(configFile, alternateConfig);
    const vela::NewtonSolver alternateSolver = makeNewtonSolver(alternate);
    const vela::VectorXd x = solver.packArclengthState(state);
    const vela::VectorXd alternateX = alternateSolver.packArclengthState(state);
    if ((x - alternateX).lpNorm<Eigen::Infinity>() != 0.0)
        throw std::runtime_error("electron volume probe changed state coordinates");
    const auto system = solver.makeArclengthSystem(contact);
    const auto alternateSystem = alternateSolver.makeArclengthSystem(contact);
    const auto functional = solver.makeArclengthContactCurrentFunctional(
        contact, currentScale);
    const auto alternateFunctional = alternateSolver.makeArclengthContactCurrentFunctional(
        contact, currentScale);
    const vela::Real bias = problem.biases.at(contact);
    const vela::Real sign = candidate ? -1.0 : 1.0;
    const vela::VectorXd residual = system.residual(x, bias);
    const vela::VectorXd source = sign *
        (alternateSystem.residual(x, bias) - residual);
    const vela::Real directTerm = sign *
        (alternateFunctional.value(x, bias) - functional.value(x, bias));
    const vela::SparseMatrixd jacobian = system.jacobian(x, bias);
    vela::VectorXd response;
    if (!system.solveJacobian(x, bias, -source, response))
        throw std::runtime_error("electron volume direct linear solve failed");
    const vela::Real directResponse = evaluation.stateDerivative.dot(response);
    const vela::Real adjointResponse = -evaluation.adjoint.dot(source);
    const auto relative = [](vela::Real error, vela::Real scale) {
        return std::abs(error) / std::max(std::abs(scale), 1.0e-300);
    };
    nlohmann::json checks = nlohmann::json::array();
    const int count = evaluation.nodeCount;
    for (int mode = 0; mode < 4; ++mode) {
        vela::VectorXd direction = vela::VectorXd::Zero(x.size());
        if (mode == 0) {
            direction = response;
        } else {
            for (int node = 0; node < count; ++node)
                direction((mode - 1) * count + node) =
                    std::sin(0.37 * static_cast<double>(node + 1));
            for (const auto& terminal : problem.mesh.contacts())
                for (const auto node : terminal.node_ids)
                    for (int block = 0; block < 3; ++block)
                        direction(block * count + static_cast<int>(node)) = 0.0;
        }
        const vela::Real norm = direction.lpNorm<Eigen::Infinity>();
        if (!(norm > 0.0))
            throw std::runtime_error("empty qualification direction");
        direction /= norm;
        const vela::VectorXd analytic = jacobian * direction;
        const vela::Real gradient = evaluation.stateDerivative.dot(direction);
        for (const vela::Real stepV : {1.0e-5, 5.0e-6}) {
            const vela::Real h = stepV / evaluation.potentialScale_V;
            const vela::VectorXd plus = x + h * direction;
            const vela::VectorXd minus = x - h * direction;
            const vela::VectorXd fd =
                (system.residual(plus, bias) - system.residual(minus, bias)) / (2*h);
            const vela::Real currentFd =
                (functional.value(plus, bias) - functional.value(minus, bias)) / (2*h);
            nlohmann::json row = {
                {"direction", mode == 0 ? "linear_response" :
                    (mode == 1 ? "psi" : (mode == 2 ? "phin" : "phip"))},
                {"step_V", stepV},
                {"jvp_relative_error", relative((fd - analytic).norm(), analytic.norm())},
                {"current_analytic", gradient}, {"current_fd", currentFd},
                {"current_relative_error", relative(currentFd - gradient, gradient)}
            };
            for (int block = 0; block < 3; ++block) {
                row["blocks"][block] = {
                    {"analytic_norm", analytic.segment(block*count, count).norm()},
                    {"difference_norm", (fd - analytic).segment(block*count, count).norm()}
                };
            }
            checks.push_back(row);
        }
    }
    const std::filesystem::path output = resolvePath(configDirectory(configFile),
        cfg.at("electron_volume_response").at("output_csv").get<std::string>());
    if (!output.parent_path().empty())
        std::filesystem::create_directories(output.parent_path());
    std::ofstream out(output);
    if (!out) throw std::runtime_error("cannot write electron volume response ledger");
    out << std::setprecision(17)
        << "node_id,F_poisson,F_electron,F_hole,source_poisson,source_electron,source_hole,"
        << "response_psi_scaled,response_phin_scaled,response_phip_scaled,"
        << "current_contribution_A_per_um\n";
    for (int node = 0; node < count; ++node) {
        out << node;
        for (const auto* vector : {&residual, &source,
                                  static_cast<const vela::VectorXd*>(&response)})
            for (int block = 0; block < 3; ++block)
                out << ',' << (*vector)(block*count + node);
        vela::Real contribution = 0.0;
        for (int block = 0; block < 3; ++block)
            contribution -= evaluation.adjoint(block*count + node) * source(block*count + node);
        out << ',' << contribution << '\n';
    }
    return {
        {"candidate_operator", candidate}, {"source_norm", source.norm()},
        {"continuity_source_norm", source.tail(2*count).norm()},
        {"parameter_direct_current_A_per_um", directTerm},
        {"direct_response_A_per_um", directResponse + directTerm},
        {"adjoint_response_A_per_um", adjointResponse + directTerm},
        {"duality_relative_error", relative(directResponse - adjointResponse, directResponse)},
        {"linear_solve_relative_residual", relative((jacobian*response + source).norm(), source.norm())},
        {"finite_difference_checks", checks}, {"output_csv", output.string()},
        {"new_nonlinear_solves", 0}
    };
}

nlohmann::json runTerminalCurrentAdjointProbe(const std::string& configFile,
                                              const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, cfgDir);
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const std::string requestedContact =
        cfg.value("contact", std::string("drain"));
    const std::string contact =
        canonicalContactName(problem.mesh, requestedContact);
    const vela::PhysicalUnitSystem& units =
        problem.newton.inputScaling.unitSystem();
    const vela::Real defaultCurrentScale =
        units.internalCurrentPerDeviceDepthToAPerUm(
            units.currentDensityAM2PerInternal()
            * units.lengthMPerInternal());
    const vela::Real currentScale = cfg.value(
        "current_scale", defaultCurrentScale);

    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const vela::NewtonTerminalCurrentAdjointEvaluation evaluation =
        solver.evaluateTerminalCurrentAdjoint(state, contact, currentScale);
    if (evaluation.nodeCount != static_cast<int>(problem.mesh.numNodes()))
        throw std::runtime_error("terminal-current adjoint node count mismatch");

    std::vector<std::string> nodeContacts(problem.mesh.numNodes());
    for (const vela::Contact& candidate : problem.mesh.contacts()) {
        for (vela::Index node : candidate.node_ids) {
            if (node >= problem.mesh.numNodes())
                continue;
            if (!nodeContacts[node].empty())
                nodeContacts[node] += ';';
            nodeContacts[node] += candidate.name;
        }
    }

    const std::filesystem::path outputPath =
        resolvePath(cfgDir, cfg.at("output_csv").get<std::string>());
    if (!outputPath.parent_path().empty())
        std::filesystem::create_directories(outputPath.parent_path());
    std::ofstream out(outputPath);
    if (!out.is_open()) {
        throw std::runtime_error(
            "Cannot write terminal-current adjoint CSV: " +
            outputPath.string());
    }
    out << std::setprecision(17);
    out << "node_id,x_m,y_m,net_doping_m3,contacts,"
        << "dI_dpsi_scaled,dI_dphin_scaled,dI_dphip_scaled,"
        << "dI_dpsi_A_per_um_per_V,dI_dphin_A_per_um_per_V,"
        << "dI_dphip_A_per_um_per_V,"
        << "lambda_poisson,lambda_electron,lambda_hole\n";
    const int nodeCount = evaluation.nodeCount;
    for (int node = 0; node < nodeCount; ++node) {
        const vela::Node& meshNode =
            problem.mesh.getNode(static_cast<vela::Index>(node));
        const vela::Real inversePotentialScale =
            1.0 / evaluation.potentialScale_V;
        out << node << ','
            << problem.newton.inputScaling.unitSystem()
                   .internalLengthToMeters(meshNode.x) << ','
            << problem.newton.inputScaling.unitSystem()
                   .internalLengthToMeters(meshNode.y) << ','
            << problem.newton.inputScaling.unitSystem()
                   .internalConcentrationToM3(problem.doping.netDoping(node)) << ','
            << nodeContacts[static_cast<std::size_t>(node)] << ','
            << evaluation.stateDerivative(node) << ','
            << evaluation.stateDerivative(nodeCount + node) << ','
            << evaluation.stateDerivative(2 * nodeCount + node) << ','
            << evaluation.stateDerivative(node) * inversePotentialScale << ','
            << evaluation.stateDerivative(nodeCount + node) * inversePotentialScale << ','
            << evaluation.stateDerivative(2 * nodeCount + node) * inversePotentialScale << ','
            << evaluation.adjoint(node) << ','
            << evaluation.adjoint(nodeCount + node) << ','
            << evaluation.adjoint(2 * nodeCount + node) << '\n';
    }

    nlohmann::json result = {
        {"nodes", problem.mesh.numNodes()},
        {"contact", contact},
        {"contact_bias_V", evaluation.contactBias_V},
        {"current_A_per_um", evaluation.current},
        {"current_scale", currentScale},
        {"potential_scale_V", evaluation.potentialScale_V},
        {"state_derivative_norm", evaluation.stateDerivativeNorm},
        {"adjoint_norm", evaluation.adjointNorm},
        {"adjoint_residual_norm", evaluation.adjointResidualNorm},
        {"adjoint_relative_residual", evaluation.adjointRelativeResidual},
        {"output_csv", outputPath.string()},
        {"diagnostic_schema", "vela.terminal_current_adjoint_probe.v1"},
        {"read_only", true},
    };
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.close();
#ifdef VELA_ENABLE_HDF5_STATE
    if (state.stateVariables == "potential_density" && cfg.contains("state_file")) {
        result["binding"] = densityBinding(configFile, cfg);
        result["binding"]["csv_sha256"] = densityFileHash(outputPath);
    }
#endif
    if (cfg.contains("electron_volume_response"))
        result["electron_volume_response"] = qualifyElectronVolumeResponse(
            configFile, cfg, problem, solver, state, contact, currentScale, evaluation);
    return result;
}

void writeContactCurrentEdgeProbeCsv(
    const std::filesystem::path& path,
    const vela::ContactCurrentDetailedResult& detailed,
    const vela::PhysicalUnitSystem& units)
{
    std::ofstream out(path);
    if (!out.is_open())
        throw std::runtime_error(
            "Cannot write contact-current edge probe CSV: " + path.string());
    out << std::setprecision(17);
    out << "edge_id,node0,node1,length_m,couple_m,outward_sign,"
        << "electron_qf_reference0_V,electron_qf_reference1_V,"
        << "electron_sg_phin0_relative_V,electron_sg_phin1_relative_V,"
        << "electron_sg_psi0_relative_V,electron_sg_psi1_relative_V,"
        << "electron_mobility_drive_V_m,hole_mobility_drive_V_m,"
        << "electron_mobility_m2_V_s,hole_mobility_m2_V_s,"
        << "electron_continuity_flux,hole_continuity_flux,"
        << "electron_current_A_per_um,hole_current_A_per_um,"
        << "total_current_A_per_um\n";
    for (const auto& edge : detailed.edges) {
        out << edge.edgeId << ','
            << edge.node0 << ','
            << edge.node1 << ','
            << edge.edgeLength_m << ','
            << edge.edgeCouple_m << ','
            << edge.outwardSign << ','
            << edge.electronQfReference0 << ','
            << edge.electronQfReference1 << ','
            << edge.electronSgPhin0Relative << ','
            << edge.electronSgPhin1Relative << ','
            << edge.electronSgPsi0Relative << ','
            << edge.electronSgPsi1Relative << ','
            << units.internalElectricFieldToVPerM(
                edge.electronMobilityDriveInternal) << ','
            << units.internalElectricFieldToVPerM(
                edge.holeMobilityDriveInternal) << ','
            << units.internalMobilityToM2PerVS(edge.mun) << ','
            << units.internalMobilityToM2PerVS(edge.mup) << ','
            << edge.electronContinuityFlux << ','
            << edge.holeContinuityFlux << ','
            << edge.electronCurrent * 1.0e-6 << ','
            << edge.holeCurrent * 1.0e-6 << ','
            << edge.totalCurrent * 1.0e-6 << '\n';
    }
}

nlohmann::json runTerminalCurrentFunctionalProbe(const std::string& configFile,
                                                 const nlohmann::json& cfg)
{
    const std::filesystem::path cfgDir = configDirectory(configFile);
    NewtonProblem problem = loadNewtonProblem(configFile, cfg);
    DDStateCliScope stateScope(problem, cfg, cfgDir);
    const vela::DDSolution state =
        readExternalState(cfgDir, cfg, problem.mesh.numNodes());
    const std::string contact = canonicalContactName(
        problem.mesh, cfg.value("contact", std::string("drain")));
    const vela::PhysicalUnitSystem& units =
        problem.newton.inputScaling.unitSystem();
    const vela::Real defaultCurrentScale =
        units.internalCurrentPerDeviceDepthToAPerUm(
            units.currentDensityAM2PerInternal()
            * units.lengthMPerInternal());
    const vela::Real currentScale = cfg.value(
        "current_scale", defaultCurrentScale);
    const vela::NewtonSolver solver = makeNewtonSolver(problem);
    const auto biasIt = problem.biases.find(contact);
    if (biasIt == problem.biases.end()) {
        throw std::runtime_error(
            "terminal-current functional contact has no configured bias: " +
            contact);
    }
    vela::Real current;
    if (problem.newton.splitDDState || state.populationLow.size())
        current=solver.evaluateStateTerminalCurrent(state,contact,currentScale);
    else {
        const auto x=solver.packArclengthState(state);
        const auto functional=solver.makeArclengthContactCurrentFunctional(contact,currentScale);
        current=functional.value(x,biasIt->second);
    }

    vela::DDScalingSpec ddScaling;
    ddScaling.regionResolvedInterfaceAssembly =
        problem.newton.regionResolvedInterfaceAssembly;
    if (problem.newton.inputScaling.isUnitScaling()) {
        const vela::UnitScalingSystem sc = vela::UnitScalingSystem::fromInputs(
            problem.newton.temperature_K,
            (11.7 * vela::constants::eps0),
            vela::UnitScalingSystem::autoInputsFrom(
                problem.mesh, problem.doping, problem.matdb, 1e10),
            vela::UnitScalingReferenceConfig{},
            problem.newton.inputScaling.unitSystem());
        ddScaling.enabled = true;
        ddScaling.V0 = sc.V0();
        ddScaling.C0 = sc.C0();
        ddScaling.mu0 = sc.mu0();
        ddScaling.D0 = sc.D0();
        ddScaling.L0 = sc.L0();
        ddScaling.permittivityReference_F_per_m =
            11.7 * vela::constants::eps0;
        ddScaling.unitSystem = problem.newton.inputScaling.unitSystem();
        ddScaling.chargeAreaFactor = ddScaling.unitSystem.chargeAreaFactor();
        ddScaling.chargeLineFactor = ddScaling.unitSystem.chargeLineFactor();
        ddScaling.fieldFromCoordinateDeltaFactor =
            ddScaling.unitSystem.fieldFromCoordinateDeltaFactor();
        ddScaling.currentDensityLineIntegralFactor =
            ddScaling.unitSystem.currentDensityAM2PerInternal() *
            ddScaling.unitSystem.lengthMPerInternal();
    }
    const vela::ContactCurrent contactCurrent(
        problem.mesh, problem.matdb, problem.doping,
        problem.newton.mobility, problem.newton.temperature_K,
        ddScaling, problem.newton.bandgapNarrowing,
        problem.newton.carrierStatistics,
        problem.newton.electronQuantumPotential);
    const vela::ContactCurrentDetailedResult extracted =
        contactCurrent.computeDetailed(state, contact);
    const vela::Real extractedCurrent =
        extracted.totals.totalCurrent * 1.0e-6;

    std::optional<std::filesystem::path> contactEdgeOutputPath;
    if (cfg.contains("contact_edge_output_csv")) {
        contactEdgeOutputPath = resolvePath(
            cfgDir, cfg.at("contact_edge_output_csv").get<std::string>());
        writeContactCurrentEdgeProbeCsv(
            *contactEdgeOutputPath, extracted, units);
    }

    nlohmann::json result = {
        {"nodes", problem.mesh.numNodes()},
        {"contact", contact},
        {"contact_bias_V", biasIt->second},
        {"current_A_per_um", current},
        {"contact_current_extractor_A_per_um", extractedCurrent},
        {"contact_current_extractor_compensated_A_per_um",
         extracted.precision.totalCurrentCompensated * 1.0e-6},
        {"contact_current_extractor_long_double_A_per_um",
         extracted.precision.totalCurrentLongDoubleReference * 1.0e-6},
        {"contact_current_extractor_electron_A_per_um",
         extracted.totals.electronCurrent * 1.0e-6},
        {"contact_current_extractor_hole_A_per_um",
         extracted.totals.holeCurrent * 1.0e-6},
        {"contact_current_extractor_electron_compensated_A_per_um",
         extracted.precision.electronCurrentCompensated * 1.0e-6},
        {"contact_current_extractor_hole_compensated_A_per_um",
         extracted.precision.holeCurrentCompensated * 1.0e-6},
        {"contact_current_extractor_electron_long_double_A_per_um",
         extracted.precision.electronCurrentLongDoubleReference * 1.0e-6},
        {"contact_current_extractor_hole_long_double_A_per_um",
         extracted.precision.holeCurrentLongDoubleReference * 1.0e-6},
        {"operator_minus_extractor_A_per_um", current - extractedCurrent},
        {"current_scale", currentScale},
        {"diagnostic_schema", "vela.terminal_current_functional_probe.v1"},
        {"read_only", true},
    };
    if (cfg.contains("residual_output_csv")) {
        const vela::NewtonResidualEvaluation residual =
            solver.evaluateResidual(state);
        const std::filesystem::path residualPath = resolvePath(
            cfgDir, cfg.at("residual_output_csv").get<std::string>());
        writeResidualProbeCsv(
            residualPath,
            problem.mesh,
            problem.doping,
            state,
            residual,
            problem.newton.inputScaling);
        result["residual_output_csv"] = residualPath.string();
        result["block_residuals"] = {
            {"psi", residual.blockNorms.psi},
            {"phin", residual.blockNorms.phin},
            {"phip", residual.blockNorms.phip},
            {"combined", residual.blockNorms.combined},
        };
    }
    if (contactEdgeOutputPath.has_value())
        result["contact_edge_output_csv"] = contactEdgeOutputPath->string();
    return result;
}

#include "SlotPopulationMemory.inl"
} // namespace

// One response per request; numerical rejection is a request failure, not an
// instruction to exit. A later request must still load its explicit seed.
int runDCWorker(bool reuseLinearAnalysis = true)
{
    vela::DCSweep sweep(true, reuseLinearAnalysis);
    std::string line;
    while (std::getline(std::cin, line)) {
        nlohmann::json response = {{"returncode", 1}};
        std::ostringstream captured;
        auto* previous = std::cout.rdbuf(captured.rdbuf());
        try {
            const auto request = nlohmann::json::parse(line);
            if (request.value("shutdown", false)) {
                std::cout.rdbuf(previous);
                return 0;
            }
            response["id"] = request.at("id");
            const auto path = request.at("config").get<std::string>();
            std::ifstream input(path);
            if (!input) throw std::runtime_error("Cannot open worker config: " + path);
            auto cfg = vela::canonicalizeDeck(nlohmann::json::parse(input));
            validateArithmeticPrecision(cfg);
            if (cfg.value("simulation_type", std::string("dc_sweep")) != "dc_sweep")
                throw std::invalid_argument("--dc-worker accepts only dc_sweep configs");
            if (request.contains("initial_state_vds_hex"))
                throw std::invalid_argument("VDS1 memory seeds are retired; provide an HDF5 state_file");
            const auto result = sweep.runWithResult(path);
            const bool converged = !result.points.empty() && std::all_of(
                result.points.begin(), result.points.end(),
                [](const auto& point) { return point.converged; });
            if (!converged) sweep.clearLinearContext();
            response.update({{"config", path}, {"converged", converged},
                             {"points", result.points.size()},
                             {"returncode", converged ? 0 : 1}});
        } catch (const std::exception& error) {
            sweep.clearLinearContext();
            response["error"] = error.what();
        }
        std::cout.rdbuf(previous);
        response["stdout"] = captured.str();
        std::cout << response.dump() << std::endl;
    }
    return std::cin.bad() ? 1 : 0;
}

int main(int argc, char** argv)
{
#ifdef VELA_ARITHMETIC_EXTENDED80
    if (argc == 3 && std::string_view(argv[1]) == "--check-extended80-initial-stage") {
        try {
            const auto result = checkExtendedInitialStage(argv[2]);
            std::cout << result.dump() << '\n';
            return result.at("coupled_converged").get<bool>() ? 0 : 1;
        } catch (const std::exception& error) {
            std::cerr << "Extended80 initial stage check failed: " << error.what() << '\n';
            return 2;
        }
    }
#endif
    if (argc == 2 && std::string_view(argv[1]) == "--verify-extended80-stage-state") {
        try {
            std::cout << verifyExtended80StageState(std::cin).dump() << '\n';
            return 0;
        } catch (const std::exception& ex) {
            std::cerr << "Extended80 stage state verification failed: " << ex.what() << '\n';
            return 2;
        }
    }
    if (argc == 3 && std::string_view(argv[1]) == "--check-arithmetic-input") {
        try {
            std::cout << checkArithmeticInput(argv[2]).dump() << '\n';
            return 0;
        } catch (const std::exception& ex) {
            std::cerr << "Arithmetic input check failed: " << ex.what() << '\n';
            return 2;
        }
    }
    if (argc == 2 && std::string_view(argv[1]) == "--arithmetic-capabilities") {
        std::cout << arithmeticCapabilities().dump() << '\n';
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--physical-constants") {
        std::cout << nlohmann::json{{"profile", vela::constants::profileName},
            {"q_C", vela::constants::q}, {"eps0_F_per_m", vela::constants::eps0},
            {"kb_J_per_K", vela::constants::kb}, {"h_J_s", vela::constants::h},
            {"m0_kg", vela::constants::m0}, {"dos_pi", vela::constants::dosPi},
            {"Vt_300_V", vela::constants::Vt_300}}.dump() << '\n';
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--dc-worker")
        return runDCWorker();
    if (argc == 2 && std::string(argv[1]) == "--dc-worker-linear-reuse")
        return runDCWorker(true);
    if (argc == 2 && std::string(argv[1]) == "--dc-worker-no-linear-reuse")
        return runDCWorker(false);
    std::string configFile;
    std::optional<vela::LinearSystemSample> linearSample;
    bool includeMeshReport = false;
    vela::RuntimeLogCliOverrides logOverrides;
    try {
        for (int i = 1; i < argc; ++i) {
            const std::string arg = argv[i];
            if (arg == "--config" && i + 1 < argc) {
                configFile = argv[++i];
            } else if (arg == "--sample-linear-system" && i + 2 < argc && !linearSample) {
                const std::string directory = argv[++i];
                const std::string rows = argv[++i];
                if (rows.empty() || rows.find_first_not_of("0123456789") != std::string::npos)
                    throw std::invalid_argument("Expected positive minimum row count");
                linearSample.emplace(directory, std::stoi(rows));
            } else if (arg == "--mesh-report") {
                includeMeshReport = true;
            } else if (arg == "--log" && i + 1 < argc) {
                const std::string value = argv[++i];
                if (value == "auto") {
                    logOverrides.enabled.reset();
                    logOverrides.file.reset();
                } else if (value == "off") {
                    logOverrides.enabled = false;
                } else {
                    logOverrides.enabled = true;
                    logOverrides.file = value;
                }
            } else if (arg == "--log-profile" && i + 1 < argc) {
                logOverrides.profile = vela::runtimeLogProfileFromString(argv[++i]);
            } else if (arg == "--help" || arg == "-h") {
                usage(argv[0]);
                return 0;
            } else {
                usage(argv[0]);
                return 2;
            }
        }

        if (configFile.empty()) {
            usage(argv[0]);
            return 2;
        }

        RuntimeLogOverrideGuard logOverrideGuard(logOverrides);
        std::ifstream ifs(configFile);
        if (!ifs.is_open()) {
            std::cerr << "Cannot open config file: " << configFile << '\n';
            return 1;
        }

        nlohmann::json cfg;
        ifs >> cfg;
        cfg = vela::canonicalizeDeck(cfg);
        if (linearSample && cfg.value("simulation_type", "") != "dc_sweep")
            throw std::invalid_argument("--sample-linear-system requires an explicit dc_sweep deck");
        std::optional<vela::LinearSolveTrace> linearTrace;
        const auto publishLinearTrace = [&](nlohmann::json& summary) {
            if (linearTrace) {
                summary["linear_solve_trace"] = {
                    {"completed", linearTrace->completed},
                    {"pardiso_thread_limits", linearTrace->pardisoThreadLimits}};
            }
        };
#if defined(VELA_ARITHMETIC_EXTENDED80) && defined(VELA_ENABLE_HDF5_STATE)
        if (const auto solver = cfg.find("solver"); solver != cfg.end() &&
            solver->value("require_end_to_end_precision", false) &&
            (solver->value("extended80_stage_profile", "") == extendedSlotStageProfile ||
             solver->value("extended80_stage_profile", "") == extendedSlotFixedBiasProfile ||
             solver->value("extended80_stage_profile", "") == extendedSlotPhuMobProfile ||
             isExtendedTrenchProfile(solver->value("extended80_stage_profile", "")) ||
             solver->value("extended80_stage_profile", "") == extendedStiBvProfile)) {
            auto runtime = vela::RuntimeLogSession::fromConfig(cfg, configFile, "dc_sweep");
            if (std::getenv("VELA_TRACE_LINEAR_SOLVES"))
                linearTrace.emplace();
            const char* profileFlag = std::getenv("VELA_PROFILE_EXTENDED_SLOT");
            const bool profileSlot = profileFlag && std::string_view(profileFlag) == "1";
            const auto cfgPath = std::filesystem::path(configFile);
            vela::PerformanceProfiler profiler({profileSlot, (cfgPath.parent_path() /
                (cfgPath.stem().string() + "_extended_slot_profile.json")).string()});
            vela::ActivePerformanceProfilerScope active(profileSlot ? &profiler : nullptr);
            auto result = [&] {
                vela::ScopedPerformanceTimer timer("slot.extended.stage");
                return runExtendedSlotStage(configFile, cfg, true);
            }();
            if (profileSlot)
                profiler.writeJson();
            result["config"] = configFile;
            result["simulation_type"] = "dc_sweep";
            const auto converged = result.at("converged").get<bool>();
            runtime.finish(converged, result.at("accepted_points").get<std::size_t>(), converged ? 0 : 1);
            if (linearSample) throw std::runtime_error("No eligible extended linear system");
            publishLinearTrace(result);
            std::cout << result.dump() << '\n';
            return converged ? 0 : 1;
        }
#endif
        if (cfg.contains("sweep") && cfg.at("sweep").contains("external_circuit") &&
            cfg.at("sweep").at("external_circuit").contains("coupled_rhs_growth"))
            throw std::invalid_argument("coupled_rhs_growth requires the extended80 SLOT series-resistor stage");
        validateArithmeticPrecision(cfg);
        const std::string type = cfg.value("simulation_type", cfg.contains("sweep") ? "dc_sweep" : "poisson");
        if (type == "dc_sweep" && std::getenv("VELA_TRACE_LINEAR_SOLVES"))
            linearTrace.emplace();
        std::optional<vela::RuntimeLogSession> runnerLogSession;
        if (type != "dc_sweep" && type != "poisson")
            runnerLogSession = vela::RuntimeLogSession::fromConfig(cfg, configFile, type);

        nlohmann::json status;
        status["config"] = configFile;
        status["arithmetic_precision"] = vela::arithmeticPrecisionName(vela::compiledArithmeticPrecision);
        status["simulation_type"] = type;
        status["converged"] = true;

        if (type == "electrothermal_dc_sweep") {
            const auto result=vela::runElectrothermalSweep(cfg,configFile);
            status["converged"]=result.at("status")=="complete";
            status["sweep_status"]=result.at("status");
            status["points"]=result.at("exact_points").size();
            status["wall_seconds"]=result.at("wall_seconds");
        } else if (type == "dc_sweep") {
            vela::DCSweep sweep;
            const auto result = sweep.runWithResult(configFile);
            bool allConverged = !result.points.empty();
            for (const auto& point : result.points)
                allConverged = allConverged && point.converged;
            status["converged"] = allConverged;
            status["points"] = result.points.size();
            if (result.releaseBVConfigAudit.has_value())
                status["avalanche_config"] =
                    releaseBVConfigAuditJson(*result.releaseBVConfigAudit);
            if (includeMeshReport)
                status["mesh_report"] = meshReportJson(result.mesh.lastGeometryBuildReport());
        } else if (type == "poisson") {
            vela::PoissonSimulation sim;
            const auto result = sim.runWithResult(configFile);
            status["nodes"] = result.potential.size();
            if (includeMeshReport)
                status["mesh_report"] = meshReportJson(result.mesh.lastGeometryBuildReport());
        } else if (type == "newton") {
            const auto result = runNewtonConfig(configFile, cfg);
            status["converged"] = result.result.converged;
            status["nodes"] = result.mesh.numNodes();
            status["iterations"] = result.result.iters;
            status["initial_residual"] = result.result.initialResidualNorm;
            status["final_residual"] = result.result.finalResidualNorm;
            status["convergence_reason"] = result.result.convergenceReason;
            status["failure_reason"] = result.result.failureDiagnostics.failureReason;
            status["final_block_residuals"] = blockResidualsJson(result.result.finalBlockNorms);
            status["carrier_row_convergence"] =
                carrierRowConvergenceJson(result.result.finalCarrierRowConvergence);
            status["global_continuity_closure"] =
                globalContinuityClosureJson(result.result.finalGlobalContinuityClosure);
            status["carrier_row_recovery"] =
                carrierRowRecoveryJson(result.result.carrierRowRecovery);
            if (includeMeshReport)
                status["mesh_report"] = meshReportJson(result.mesh.lastGeometryBuildReport());
        } else if (type == "slot_population_memory") {
            if(cfg.value("solver",nlohmann::json::object()).value("state_variables",std::string{})=="potential_density")
                throw std::invalid_argument("slot_population_memory is a QF-coordinate diagnostic; use the production dc_sweep population path");
            status.update(runSlotPopulationMemory(configFile, cfg));
        } else if (type == "newton_zero_update_qualification_probe") {
            status.update(runNewtonSolveFromState(configFile, cfg, false, true));
        } else if (type == "newton_solve_from_state") {
            status.update(runNewtonSolveFromState(configFile, cfg));
        } else if (type == "newton_residual_probe") {
            status.update(runNewtonResidualProbe(configFile, cfg));
        } else if (type == "newton_poisson_term_probe") {
            status.update(runNewtonPoissonTermProbe(configFile, cfg));
        } else if (type == "poisson_arithmetic_model_probe") {
            status.update(runPoissonArithmeticModelProbe(configFile, cfg));
        } else if (type == "newton_diagnostic_transport_qf_solve") {
            status.update(runNewtonSolveFromState(configFile, cfg, true));
            status["diagnostic_only"] = true;
        } else if (type == "newton_linear_system_probe") {
            status.update(runNewtonLinearSystemProbe(configFile, cfg));
        } else if (type == "newton_step_probe") {
            status.update(runNewtonStepProbe(configFile, cfg));
        } else if (type == "newton_feedback_substitution_probe") {
            status.update(runNewtonFeedbackSubstitutionProbe(configFile, cfg));
        } else if (type == "newton_poisson_qfp_cross_block_probe") {
            status.update(runNewtonPoissonQfpCrossBlockProbe(configFile, cfg));
        } else if (type == "newton_jvp_probe") {
            status.update(runNewtonJvpProbe(configFile, cfg));
        } else if (type == "newton_block_step_probe") {
            status.update(runNewtonBlockStepProbe(configFile, cfg));
        } else if (type == "newton_regularized_carrier_step_probe") {
            status.update(runNewtonRegularizedCarrierStepProbe(configFile, cfg));
        } else if (type == "newton_carrier_row_probe") {
            status.update(runNewtonCarrierRowProbe(configFile, cfg));
        } else if (type == "newton_poisson_linear_probe") {
            status.update(runNewtonPoissonLinearProbe(configFile, cfg));
        } else if (type == "newton_carrier_block_decomposition_probe") {
            status.update(runNewtonCarrierBlockDecompositionProbe(configFile, cfg));
        } else if (type == "newton_load_line_iteration_probe" ||
                   type == "newton_bounded_supply_load_line_iteration_probe" ||
                   type == "newton_zero_supply_load_line_iteration_probe") {
            status.update(runLoadLineIterationProbe(configFile, cfg));
        } else if (type == "newton_candidate_conservation_probe") {
            status.update(runCandidateConservationProbe(configFile, cfg));
        } else if (type == "newton_carrier_term_probe") {
            status.update(runNewtonCarrierTermProbe(configFile, cfg));
        } else if (type == "phumob_source_probe") {
            status.update(runPhuMobSourceProbe(configFile, cfg));
        } else if (type == "srh_fixed_state_probe") {
            status.update(runSrhFixedStateProbe(configFile, cfg));
        } else if (type == "write_dd_state_vtk") {
            status.update(writeDdStateVtk(configFile, cfg));
        } else if (type == "sg_edge_flux_probe") {
            status.update(runSgEdgeFluxProbe(configFile, cfg));
        } else if (type == "electron_transport_factor_probe") {
            status.update(runElectronTransportFactorProbe(configFile, cfg));
        } else if (type == "electron_transport_secant_factor_probe") {
            status.update(runElectronTransportSecantFactorProbe(configFile, cfg));
        } else if (type == "transport_edge_jacobian_probe") {
            status.update(runTransportEdgeJacobianProbe(configFile, cfg));
        } else if (type == "edge_mobility_probe") {
            status.update(runEdgeMobilityProbe(configFile, cfg));
        } else if (type == "ialmob_point_probe") {
            status.update(runIALMobilityPointProbe(configFile, cfg));
        } else if (type == "element_box_probe") {
            status.update(runElementBoxProbe(configFile,cfg));
        } else if (type == "newton_jacobian_block_probe") {
            status.update(runNewtonJacobianBlockProbe(configFile, cfg));
        } else if (type == "terminal_current_adjoint_probe") {
            status.update(runTerminalCurrentAdjointProbe(configFile, cfg));
        } else if (type == "terminal_current_functional_probe") {
            status.update(runTerminalCurrentFunctionalProbe(configFile, cfg));
        } else {
            std::cerr << "Unknown simulation_type: " << type << '\n';
            return 2;
        }

        if (linearSample) throw std::runtime_error("No eligible linear system");
        const bool converged = status.value("converged", false);
        if (runnerLogSession.has_value() && runnerLogSession->active())
            runnerLogSession->finish(converged);
        publishLinearTrace(status);
        std::cout << status.dump() << '\n';
        return converged ? 0 : 1;
    } catch (const vela::LinearSystemSample::Complete&) {
        std::cout << "{\"linear_system_sample\":true,\"stage_completed\":false}\n";
        return 0;
    } catch (const vela::NewtonBlockNoCandidate& ex) {
        std::cerr << "vela_example_runner numerical candidate failure: " << ex.what() << '\n';
        return 3;
    } catch (const std::exception& ex) {
        std::cerr << "vela_example_runner failed: " << ex.what() << '\n';
        return 1;
    }
}
