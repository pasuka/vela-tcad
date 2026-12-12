#include "NewtonInternal.h"
#include "vela/core/ArithmeticPrecision.h"
#include "vela/numerics/WeightedSparseRows.h"
#include "vela/numerics/StableMeritComparison.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/equation/ExtendedPoissonResidual.h"
#include "vela/solver/NewtonSolver.h"
#include "vela/numerics/SplitContactVoltage.h"
#include "vela/simulation/CommonRelativeLinearSolve.h"
#include "vela/simulation/PrimaryVariableCoordinates.h"
#include "vela/solver/experimental/NewtonCapture.h"
#include "vela/solver/experimental/NewtonAudit.h"
#include "vela/core/experimental/CacheAudit.h"
#include "vela/solver/LinearRefinement.h"
#include "vela/solver/ShadowConvergenceDiagnostics.h"
#include "vela/solver/SlotPopulationNumerics.h"
#include "vela/solver/PopulationWriteback.h"
#include "PopulationStepControl.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/core/RuntimeLog.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/equation/FiniteVolumeGeometry.h"
#include "vela/discretization/CellScalarGradient.h"
#include "vela/numerics/ResidualNorm.h"
#include "vela/physics/CarrierStatistics.h"
#include "vela/solver/LinearSolver.h"
#include "vela/solver/detail/ContinuityTermCache.h"
#include "vela/solver/detail/NewtonTrendStop.h"
#include "LinearCapture.h"
#include "vela/io/DDSolutionCsv.h"
#include "vela/io/DDSolutionState.h"
#include <nlohmann/json.hpp>
#include <Eigen/SparseLU>
#include <Eigen/SVD>
#include <algorithm>
#include <array>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <queue>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vela {
using namespace newton_detail;

namespace {

void emitVerboseLine(const std::string& line)
{
    if (runtimeLogEnabled())
        runtimeLogInfo(line);
    else
        std::cout << line << '\n';
}

void emitVerboseErrorLine(const std::string& line)
{
    if (runtimeLogEnabled())
        runtimeLogError(line);
    else
        std::cerr << line << '\n';
}

std::string scientificReal(Real value)
{
    std::ostringstream out;
    out << std::scientific << std::setprecision(9) << value;
    return out.str();
}

NewtonResidualPeak residualPeak(
    const VectorXd& residual,
    Eigen::Index offset,
    Index nodeCount)
{
    NewtonResidualPeak peak;
    peak.nodeId = -1;
    for (Index node = 0; node < nodeCount; ++node) {
        const Real value =
            residual(offset + static_cast<Eigen::Index>(node));
        const Real magnitude = std::abs(value);
        if (peak.nodeId < 0 || magnitude > peak.absoluteResidual) {
            peak.nodeId = node;
            peak.signedResidual = value;
            peak.absoluteResidual = magnitude;
        }
    }
    return peak;
}

void fillNewtonIterationResidualTrace(
    NewtonIterationInfo& info,
    const VectorXd& state,
    const VectorXd& residual,
    const VectorXd& rowWeights,
    Index nodeCount,
    const CoupledDDAssembler& assembler,
    bool captureActiveBranches)
{
    info.blockResiduals = blockResidualInfo(residual, nodeCount);
    info.rowScaledBlockResiduals =
        blockResidualInfo(residual.cwiseProduct(rowWeights), nodeCount);
    info.topPoissonResidual = residualPeak(residual, 0, nodeCount);
    info.topElectronResidual = residualPeak(
        residual, static_cast<Eigen::Index>(nodeCount), nodeCount);
    info.topHoleResidual = residualPeak(
        residual, 2 * static_cast<Eigen::Index>(nodeCount), nodeCount);
    info.sourceJacobianActiveBranchFingerprint = captureActiveBranches
        ? assembler.impactIonizationActiveBranchFingerprint(state)
        : assembler.impactIonizationConfigurationFingerprint();
}

bool isPoissonLineSearchStall(const LineSearchResult& lineSearch,
                              const NewtonBlockResidualInfo& blocks,
                              Real stalledNorm,
                              Real maxContactMajorityQfDrop,
                              const NewtonConfig& cfg)
{
    if (lineSearch.failureReason != "line_search_non_decrease" ||
        !lineSearch.bestRejectedCandidate ||
        !std::isfinite(stalledNorm) ||
        !std::isfinite(lineSearch.bestRejectedResidualNorm) ||
        stalledNorm > cfg.poissonLineSearchStallResidualFloor) {
        return false;
    }

    const Real allowedResidual = cfg.poissonLineSearchStallResidualFloor *
        (1.0 + cfg.poissonLineSearchStallRelativeIncrease);
    if (lineSearch.bestRejectedResidualNorm > allowedResidual)
        return false;

    if (!std::isfinite(blocks.psi) || !std::isfinite(blocks.phin) ||
        !std::isfinite(blocks.phip) || !std::isfinite(blocks.combined)) {
        return false;
    }
    if (blocks.psi > cfg.poissonLineSearchStallResidualFloor)
        return false;
    if (blocks.phin > cfg.poissonLineSearchStallCarrierResidualFloor ||
        blocks.phip > cfg.poissonLineSearchStallCarrierResidualFloor) {
        return false;
    }
    if (cfg.poissonLineSearchStallContactMajorityQfDropLimit_V > 0.0 &&
        (!std::isfinite(maxContactMajorityQfDrop) ||
         maxContactMajorityQfDrop > cfg.poissonLineSearchStallContactMajorityQfDropLimit_V)) {
        return false;
    }

    return blocks.combined <= 0.0 || blocks.psi >= 0.5 * blocks.combined;
}

bool isCarrierRowQualifiedLineSearchStall(
    const LineSearchResult& lineSearch,
    const NewtonBlockResidualInfo& blocks,
    Real stalledNorm,
    Real maxContactMajorityQfDrop,
    const NewtonCarrierRowConvergenceEvaluation& rowEvaluation,
    const NewtonConfig& cfg)
{
    if (!cfg.carrierRowQualifiedStallAcceptance ||
        !rowEvaluation.enforced || !rowEvaluation.satisfied ||
        lineSearch.failureReason != "line_search_non_decrease" ||
        !lineSearch.bestRejectedCandidate ||
        !std::isfinite(stalledNorm) ||
        !(stalledNorm > 0.0) ||
        !std::isfinite(lineSearch.bestRejectedResidualNorm)) {
        return false;
    }
    const Real allowedResidual = stalledNorm *
        (1.0 + cfg.poissonLineSearchStallRelativeIncrease);
    if (lineSearch.bestRejectedResidualNorm > allowedResidual)
        return false;
    // Carrier rows are governed by the enforced source-relative row metric.
    // Retaining an absolute carrier-block ceiling here would reintroduce the
    // scale dependence this opt-in acceptance path is intended to remove.
    if (!std::isfinite(blocks.psi) || !std::isfinite(blocks.phin) ||
        !std::isfinite(blocks.phip) ||
        blocks.psi > cfg.poissonLineSearchStallResidualFloor) {
        return false;
    }
    if (cfg.poissonLineSearchStallContactMajorityQfDropLimit_V > 0.0 &&
        (!std::isfinite(maxContactMajorityQfDrop) ||
         maxContactMajorityQfDrop >
             cfg.poissonLineSearchStallContactMajorityQfDropLimit_V)) {
        return false;
    }
    return true;
}

NewtonCarrierDiagnostics carrierDiagnostics(const CoupledDDAssembler& assembler,
                                            const VectorXd& x)
{
    NewtonCarrierDiagnostics diagnostics;
    const VectorXd n = assembler.electronDensity(x);
    const VectorXd p = assembler.holeDensity(x);
    const std::vector<Real>& ni = assembler.intrinsicDensity();
    diagnostics.minElectronDensity = n.size() > 0
        ? std::numeric_limits<Real>::infinity()
        : 0.0;
    diagnostics.minHoleDensity = p.size() > 0
        ? std::numeric_limits<Real>::infinity()
        : 0.0;

    for (int i = 0; i < n.size(); ++i) {
        if (!std::isfinite(n(i)))
            ++diagnostics.nonfiniteElectronCount;
        else
            diagnostics.minElectronDensity = std::min(diagnostics.minElectronDensity, n(i));
        if (!std::isfinite(p(i)))
            ++diagnostics.nonfiniteHoleCount;
        else
            diagnostics.minHoleDensity = std::min(diagnostics.minHoleDensity, p(i));
        const bool transportCarrierNode = ni[static_cast<std::size_t>(i)] > 0.0;
        if (transportCarrierNode && !(n(i) > 0.0))
            ++diagnostics.nonpositiveElectronCount;
        if (transportCarrierNode && !(p(i) > 0.0))
            ++diagnostics.nonpositiveHoleCount;
    }

    if (!std::isfinite(diagnostics.minElectronDensity))
        diagnostics.minElectronDensity = 0.0;
    if (!std::isfinite(diagnostics.minHoleDensity))
        diagnostics.minHoleDensity = 0.0;
    diagnostics.positiveFinite = diagnostics.nonfiniteElectronCount == 0 &&
        diagnostics.nonfiniteHoleCount == 0 &&
        diagnostics.nonpositiveElectronCount == 0 &&
        diagnostics.nonpositiveHoleCount == 0;
    return diagnostics;
}

std::vector<NewtonTopResidualNode> topPoissonResidualNodes(
    const DeviceMesh& mesh,
    const DopingModel& doping,
    const CoupledDDAssembler& assembler,
    const VectorXd& residual,
    std::size_t limit = 10)
{
    struct RankedNode {
        Index nodeId = 0;
        Real absResidual = 0.0;
    };

    const Index nodeCount = mesh.numNodes();
    std::vector<RankedNode> ranked;
    ranked.reserve(static_cast<std::size_t>(nodeCount));
    for (Index nodeId = 0; nodeId < nodeCount; ++nodeId) {
        const Real value = residual(static_cast<int>(nodeId));
        ranked.push_back({nodeId, std::abs(value)});
    }
    std::sort(ranked.begin(), ranked.end(), [](const RankedNode& a, const RankedNode& b) {
        if (a.absResidual == b.absResidual)
            return a.nodeId < b.nodeId;
        return a.absResidual > b.absResidual;
    });

    const std::vector<Real>& ni = assembler.intrinsicDensity();
    const std::size_t count = std::min(limit, ranked.size());
    std::vector<NewtonTopResidualNode> out;
    out.reserve(count);
    for (std::size_t index = 0; index < count; ++index) {
        const Index nodeId = ranked[index].nodeId;
        const Node& node = mesh.getNode(nodeId);
        const Real poissonResidual = residual(static_cast<int>(nodeId));
        out.push_back({
            nodeId,
            node.x,
            node.y,
            poissonResidual,
            std::abs(poissonResidual),
            doping.donors(nodeId),
            doping.acceptors(nodeId),
            doping.netDoping(nodeId),
            nodeId < static_cast<Index>(ni.size()) ? ni[static_cast<std::size_t>(nodeId)] : 0.0});
    }
    return out;
}

std::vector<NewtonTopCarrierResidualNode> topCarrierResidualNodes(
    const DeviceMesh& mesh,
    const VectorXd& residual,
    Index blockOffset,
    std::size_t limit = 10)
{
    std::vector<NewtonTopCarrierResidualNode> ranked;
    ranked.reserve(static_cast<std::size_t>(mesh.numNodes()));
    for (Index nodeId = 0; nodeId < mesh.numNodes(); ++nodeId) {
        const Node& node = mesh.getNode(nodeId);
        const Real value = residual(static_cast<int>(blockOffset + nodeId));
        ranked.push_back({nodeId, node.x, node.y, value, std::abs(value)});
    }
    std::sort(
        ranked.begin(), ranked.end(),
        [](const NewtonTopCarrierResidualNode& a,
           const NewtonTopCarrierResidualNode& b) {
            if (a.absResidual == b.absResidual)
                return a.nodeId < b.nodeId;
            return a.absResidual > b.absResidual;
        });
    if (ranked.size() > limit)
        ranked.resize(limit);
    return ranked;
}

NewtonFailureDiagnostics buildFailureDiagnostics(
    const DeviceMesh& mesh,
    const DopingModel& doping,
    const CoupledDDAssembler& assembler,
    const VectorXd& x,
    const VectorXd& residual,
    const std::string& failureReason,
    int failedIteration,
    Real residualNorm,
    Real stepNorm,
    Real dampingFactor,
    int lineSearchAttempts,
    const std::string& lineSearchFailureReason,
    Real maxContactMajorityQfDrop = 0.0,
    Real bestRejectedContactMajorityQfDrop = 0.0,
    std::vector<LineSearchIterationInfo> lineSearchHistory = {})
{
    NewtonFailureDiagnostics diagnostics;
    diagnostics.failureReason = failureReason;
    diagnostics.failedIteration = failedIteration;
    diagnostics.residualNorm = residualNorm;
    diagnostics.stepNorm = stepNorm;
    diagnostics.dampingFactor = dampingFactor;
    diagnostics.lineSearchAttempts = lineSearchAttempts;
    diagnostics.lineSearchFailureReason = lineSearchFailureReason;
    diagnostics.blockResiduals = blockResidualInfo(residual, mesh.numNodes());
    diagnostics.carrierDiagnostics = carrierDiagnostics(assembler, x);
    diagnostics.maxContactMajorityQfDrop = maxContactMajorityQfDrop;
    diagnostics.bestRejectedContactMajorityQfDrop = bestRejectedContactMajorityQfDrop;
    diagnostics.lineSearchHistory = std::move(lineSearchHistory);
    diagnostics.topPoissonResidualNodes = topPoissonResidualNodes(mesh, doping, assembler, residual);
    diagnostics.topElectronResidualNodes = topCarrierResidualNodes(
        mesh, residual, mesh.numNodes());
    diagnostics.topHoleResidualNodes = topCarrierResidualNodes(
        mesh, residual, 2 * mesh.numNodes());
    return diagnostics;
}

void printFailureDiagnostics(const NewtonFailureDiagnostics& diagnostics)
{
    emitVerboseErrorLine(
        "  failure_reason=" + diagnostics.failureReason +
        " line_search_reason=" + diagnostics.lineSearchFailureReason +
        " blocks=(" + std::to_string(diagnostics.blockResiduals.psi) + "," +
        std::to_string(diagnostics.blockResiduals.phin) + "," +
        std::to_string(diagnostics.blockResiduals.phip) + ")" +
        " max_contact_majority_qf_drop_V=" +
        std::to_string(diagnostics.maxContactMajorityQfDrop) +
        " best_rejected_contact_majority_qf_drop_V=" +
        std::to_string(diagnostics.bestRejectedContactMajorityQfDrop) +
        " carriers_positive_finite=" +
        std::string(diagnostics.carrierDiagnostics.positiveFinite ? "1" : "0"));
    if (!diagnostics.topPoissonResidualNodes.empty()) {
        const NewtonTopResidualNode& node = diagnostics.topPoissonResidualNodes.front();
        emitVerboseErrorLine(
            "  top_poisson_residual_node=" + std::to_string(node.nodeId) +
            " x=" + std::to_string(node.x) +
            " y=" + std::to_string(node.y) +
            " residual=" + std::to_string(node.poissonResidual) +
            " donors=" + std::to_string(node.donors) +
            " acceptors=" + std::to_string(node.acceptors) +
            " net=" + std::to_string(node.netDoping) +
            " ni_eff=" + std::to_string(node.effectiveIntrinsicDensity));
    }
}

} // namespace

NewtonResult NewtonSolver::solve() const
{
    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    const MobilityModelConfig mobilityConfig = cfg_.mobility;
    RecombinationModelConfig recombinationConfig =
        recombinationModelConfig(
            cfg_.recombination, cfg_.taun, cfg_.taup, cfg_.srhDopingDependence);
    recombinationConfig.activeMaterials = cfg_.recombinationMaterials;
    recombinationConfig.volumePolicy = cfg_.recombinationVolumePolicy;
    recombinationConfig.augerCn = cfg_.augerCn;
    recombinationConfig.augerCp = cfg_.augerCp;
    recombinationConfig.augerDensityDependence = cfg_.augerDensityDependence;
    recombinationConfig.augerWithGeneration = cfg_.augerWithGeneration;
    recombinationConfig.augerExcessProduct = cfg_.augerExcessProduct;
    recombinationConfig.bandToBand = cfg_.bandToBand;
    const DDScalingSpec scaling = buildScalingSpec();
    CoupledDDAssembler assembler(
        mesh_,
        matdb_,
        doping_,
        Vt,
        mobilityConfig,
        recombinationConfig,
        cfg_.bandgapNarrowing,
        cfg_.impactIonization,
        fixedCharges_,
        sheetCharges_,
        scaling,
        cfg_.carrierDiagonalFloor,
        cfg_.carrierStatistics);
    configureAssemblerNumerics(assembler);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    return solve(buildInitialGuess(assembler, bcs));
}

NewtonPoissonBlockInitialization NewtonSolver::buildPoissonBlockInitialization() const
{
    if(cfg_.stateVariables=="potential_density") {
        auto c=cfg_;c.compensatedPopulationState=false;c.stateVariables="potential_quasi_fermi";c.populationDerivativeRecovery="full";c.primaryVariableCoordinates="physical";c.populationStoppingRule="legacy";c.populationSgCurrent="quasi_fermi";c.populationSgBootstrapLinearization="unchanged";
        c.electronQuantumPotential.couplingMode = "outer";
        c.populationLinearDefect = "mp100"; // This temporary solver only initializes Poisson.
        return NewtonSolver(mesh_,matdb_,doping_,contactBiases_,c,fixedCharges_,sheetCharges_,contactSpecs_).buildPoissonBlockInitialization();
    }
    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    const MobilityModelConfig mobilityConfig = cfg_.mobility;
    RecombinationModelConfig recombinationConfig =
        recombinationModelConfig(
            cfg_.recombination, cfg_.taun, cfg_.taup, cfg_.srhDopingDependence);
    recombinationConfig.activeMaterials = cfg_.recombinationMaterials;
    recombinationConfig.volumePolicy = cfg_.recombinationVolumePolicy;
    recombinationConfig.augerCn = cfg_.augerCn;
    recombinationConfig.augerCp = cfg_.augerCp;
    recombinationConfig.augerDensityDependence = cfg_.augerDensityDependence;
    recombinationConfig.augerWithGeneration = cfg_.augerWithGeneration;
    recombinationConfig.augerExcessProduct = cfg_.augerExcessProduct;
    recombinationConfig.bandToBand = cfg_.bandToBand;
    const DDScalingSpec scaling = buildScalingSpec();
    CoupledDDAssembler assembler(
        mesh_,
        matdb_,
        doping_,
        Vt,
        mobilityConfig,
        recombinationConfig,
        cfg_.bandgapNarrowing,
        cfg_.impactIonization,
        fixedCharges_,
        sheetCharges_,
        scaling,
        cfg_.carrierDiagonalFloor,
        cfg_.carrierStatistics);
    configureAssemblerNumerics(assembler);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);

    NewtonPoissonBlockInitialization out;
    out.coldInitial = buildInitialGuess(assembler, bcs);
    const NewtonBlockStepEvaluation step =
        evaluateBlockStep(out.coldInitial, "poisson_only");
    out.poissonBlockInitial = step.trialSolution;
    out.coldBlockResiduals = step.residual.blockNorms;
    out.poissonBlockResiduals = step.trialResidual.blockNorms;
    out.rawStepNorm = step.rawStepNorm;
    out.stepNorm = step.stepNorm;
    return out;
}

NewtonResult NewtonSolver::solvePoissonOnly(const DDSolution& initial) const
{
    if(cfg_.stateVariables=="potential_density") {
        auto c=cfg_;c.compensatedPopulationState=false;c.stateVariables="potential_quasi_fermi";c.populationDerivativeRecovery="full";c.primaryVariableCoordinates="physical";c.populationStoppingRule="legacy";c.populationSgCurrent="quasi_fermi";c.populationSgBootstrapLinearization="unchanged";
        c.electronQuantumPotential.couplingMode = "outer";
        c.populationLinearDefect = "mp100";
        auto result=NewtonSolver(mesh_,matdb_,doping_,contactBiases_,c,fixedCharges_,sheetCharges_,contactSpecs_).solvePoissonOnly(initial);
        // Poisson may solve in QF coordinates, but its checkpoint belongs to
        // the caller's population contract. Keep the computed n/p untouched.
        auto& state=result.solution;state.stateVariables="potential_density";
        state.packedState.resize(0);state.packedLow.resize(0);
        state.phinIncrement.resize(0);state.phipIncrement.resize(0);
        state.electronQfReference.resize(0);state.holeQfReference.resize(0);
        return result;
    }
    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    RecombinationModelConfig recombinationConfig =
        recombinationModelConfig(
            cfg_.recombination, cfg_.taun, cfg_.taup, cfg_.srhDopingDependence);
    recombinationConfig.activeMaterials = cfg_.recombinationMaterials;
    recombinationConfig.volumePolicy = cfg_.recombinationVolumePolicy;
    recombinationConfig.augerCn = cfg_.augerCn;
    recombinationConfig.augerCp = cfg_.augerCp;
    recombinationConfig.augerDensityDependence = cfg_.augerDensityDependence;
    recombinationConfig.augerWithGeneration = cfg_.augerWithGeneration;
    recombinationConfig.augerExcessProduct = cfg_.augerExcessProduct;
    recombinationConfig.bandToBand = cfg_.bandToBand;
    CoupledDDAssembler assembler(
        mesh_, matdb_, doping_, Vt, cfg_.mobility, recombinationConfig,
        cfg_.bandgapNarrowing, cfg_.impactIonization, fixedCharges_,
        sheetCharges_, buildScalingSpec(), cfg_.carrierDiagonalFloor,
        cfg_.carrierStatistics);
    configureAssemblerNumerics(assembler, &initial);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const int N = static_cast<int>(mesh_.numNodes());
    if (initial.psi.size() != N || initial.phin.size() != N ||
        initial.phip.size() != N || initial.n.size() != N ||
        initial.p.size() != N) {
        throw std::invalid_argument(
            "NewtonSolver::solvePoissonOnly: initial state size does not match mesh.");
    }

    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;

    // A nearby ohmic contact across an insulator does not set the carrier
    // reference for this semiconductor. In particular, the polysilicon
    // gate must not seed a 1 V electron quasi-Fermi potential in the channel.
    std::vector<std::vector<Index>> adjacency(N);
    const auto& edgeCells = detail::buildEdgeCellMap(mesh_);
    for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
        const auto& cells = edgeCells[edgeId];
        const bool conducts = std::any_of(cells.begin(), cells.end(), [&](Index cellId) {
            const auto& region = mesh_.getRegion(mesh_.getCell(cellId).region_id);
            return detail::isTransportMaterial(matdb_.getMaterial(region.material, cfg_.temperature_K));
        });
        if (conducts) {
            const auto& edge = mesh_.getEdge(edgeId);
            adjacency[edge.n0].push_back(edge.n1);
            adjacency[edge.n1].push_back(edge.n0);
        }
    }
    const auto noComponent = static_cast<Index>(N);
    std::vector<Index> component(N, noComponent);
    for (Index root = 0; root < noComponent; ++root) {
        if (component[root] != noComponent || adjacency[root].empty())
            continue;
        std::vector<Index> pending{root};
        component[root] = root;
        for (std::size_t i = 0; i < pending.size(); ++i) {
            for (Index neighbor : adjacency[pending[i]]) {
                if (component[neighbor] == noComponent) {
                    component[neighbor] = root;
                    pending.push_back(neighbor);
                }
            }
        }
    }
    struct ContactAnchor {
        Real x = 0.0;
        Real y = 0.0;
        Real bias = 0.0;
        Real meanNetDoping = 0.0;
    };
    std::vector<std::vector<ContactAnchor>> componentAnchors(N);
    for (const Contact& contact : mesh_.contacts()) {
        const auto biasIt = contactBiases_.find(contact.name);
        if (biasIt == contactBiases_.end() || contact.node_ids.empty())
            continue;
        const auto specIt = contactSpecs_.find(contact.name);
        if (specIt != contactSpecs_.end() &&
            specIt->second.type == ContactType::MetalGate) {
            continue;
        }
        std::map<Index, std::pair<ContactAnchor, std::size_t>> anchors;
        for (Index node : contact.node_ids) {
            if (component[node] == noComponent)
                continue;
            auto& [anchor, count] = anchors[component[node]];
            const Node& geometry = mesh_.getNode(node);
            anchor.x += geometry.x;
            anchor.y += geometry.y;
            anchor.meanNetDoping += doping_.netDoping(node);
            ++count;
        }
        for (auto& [owner, entry] : anchors) {
            auto& [anchor, count] = entry;
            const Real inverseCount = 1.0 / static_cast<Real>(count);
            anchor.x *= inverseCount;
            anchor.y *= inverseCount;
            anchor.meanNetDoping *= inverseCount;
            anchor.bias = biasIt->second;
            componentAnchors[owner].push_back(anchor);
        }
    }
    const auto nearestBias = [&](Index node,
                                 bool electron,
                                 Real fallback) {
        if (component[node] == noComponent)
            return fallback;
        const auto& anchors = componentAnchors[component[node]];
        if (anchors.empty())
            return fallback;
        if (std::all_of(anchors.begin(), anchors.end(), [&](const ContactAnchor& anchor) {
                return anchor.bias == anchors.front().bias;
            }))
            return anchors.front().bias;
        const Node& geometry = mesh_.getNode(node);
        Real bestDistance = std::numeric_limits<Real>::infinity();
        Real bestBias = fallback;
        for (const ContactAnchor& anchor : anchors) {
            if (electron ? anchor.meanNetDoping <= 0.0 : anchor.meanNetDoping >= 0.0)
                continue;
            const Real dx = geometry.x - anchor.x;
            const Real dy = geometry.y - anchor.y;
            const Real distance = dx * dx + dy * dy;
            if (distance < bestDistance) {
                bestDistance = distance;
                bestBias = anchor.bias;
            }
        }
        return bestBias;
    };

    VectorXd psi = initial.psi;
    VectorXd phin = initial.phin;
    VectorXd phip = initial.phip;
    if (cfg_.poissonOnlyQuasiFermiInitialization == "contact_basin") {
        for (int i = 0; i < N; ++i) {
            const Index node = static_cast<Index>(i);
            phin(i) = nearestBias(node, true, initial.phin(i));
            phip(i) = nearestBias(node, false, initial.phip(i));
        }
    }
    for (const auto& [node, value] : bcs.psi)
        psi(static_cast<int>(node)) = value * potentialScale;
    for (const auto& [node, value] : bcs.phin)
        phin(static_cast<int>(node)) = value * potentialScale;
    for (const auto& [node, value] : bcs.phip)
        phip(static_cast<int>(node)) = value * potentialScale;

    VectorXd x;
    if (cfg_.poissonOnlyQuasiFermiInitialization == "preserve_initial") {
        DDSolution projected = initial;
        projected.psi = psi;
        projected.phin = phin;
        projected.phip = phip;
        x = packReferencedSolution(assembler, projected, bcs, true);
    } else {
        // Contact-basin initialization intentionally replaces the imported QFs.
        x = assembler.pack({
            psi / potentialScale,
            phin / potentialScale,
            phip / potentialScale});
    }
    VectorXd residual = assembler.residual(x, bcs);
    const auto poissonNorm = [N](const VectorXd& value) {
        return value.head(N).norm();
    };
    const Real initialNorm = poissonNorm(residual);

    NewtonResult result;
    result.initialResidualNorm = initialNorm;
    auto finish = [&](bool converged,
                      const std::string& reason,
                      int iterations,
                      const VectorXd& state,
                      const VectorXd& finalResidual) {
        result.converged = converged;
        result.iters = iterations;
        result.finalResidualNorm = poissonNorm(finalResidual);
        result.finalBlockNorms = blockResidualInfo(finalResidual, mesh_.numNodes());
        result.solution = makeSolution(assembler, state, iterations);
        if (converged) {
            result.convergenceReason = reason;
        } else {
            result.failureDiagnostics.failureReason = reason;
            result.failureDiagnostics.failedIteration = iterations;
            result.failureDiagnostics.residualNorm = result.finalResidualNorm;
            result.failureDiagnostics.blockResiduals = result.finalBlockNorms;
        }
    };

    if (initialNorm <= cfg_.abstol) {
        finish(true, "poisson_only_contact_basin_initial_abstol", 0, x, residual);
        return result;
    }

    LineSearchConfig lineSearchConfig;
    lineSearchConfig.enabled = cfg_.lineSearch;
    lineSearchConfig.initialDamping = cfg_.dampingFactor;
    lineSearchConfig.recordHistory = cfg_.diagnostics;
    BacktrackingLineSearch lineSearch(lineSearchConfig);
    BankRoseDamping bankRose(cfg_.bankRose);
    LinearSolver linearSolver;
    for (int iter = 1; iter <= cfg_.maxIter; ++iter) {
        const auto poissonBlock = [&] {
            if (cfg_.jacobian == "finite_difference")
                return sparseBlock(assembler.finiteDifferenceJacobian(x, bcs, cfg_.finiteDifferenceStep),
                                   0, 0, N, N);
            if (assembler.usesBvMethodsOperator())
                return assembler.assemblePoissonJacobian(x, bcs);
            return sparseBlock(assembler.assembleJacobian(x, bcs), 0, 0, N, N);
        }();
        VectorXd step = VectorXd::Zero(3 * N);
        try {
            step.head(N) = linearSolver.solve(poissonBlock, -residual.head(N));
        } catch (const std::runtime_error&) {
            finish(false, "poisson_only_linear_solve_failed", iter - 1, x, residual);
            return result;
        }
        applyConfiguredStepCaps(step, cfg_, N, potentialScale, doping_);
        const Real rawStepNorm = step.norm();
        auto searched = cfg_.bankRose.enabled ? bankRose.search(
            iter, x, step, residual,
            [&](const VectorXd& candidate) { return assembler.residual(candidate, bcs); },
            [&](const VectorXd& candidate, const VectorXd&) {
                return assembler.hasPositiveFiniteCarriers(candidate);
            }, poissonNorm, {}, cfg_.diagnostics) : lineSearch.search(
            x, step, residual,
            [&](const VectorXd& candidate) { return assembler.residual(candidate, bcs); },
            [&](const VectorXd& candidate, const VectorXd&) {
                return assembler.hasPositiveFiniteCarriers(candidate);
            },
            poissonNorm);
        if (!searched.accepted) {
            // Poisson-only initialization keeps both quasi-Fermi potentials
            // fixed at their contact-basin values.  Once the Poisson block and
            // the induced carrier residuals are below the qualified stall
            // floors, another Newton correction can be dominated by floating-
            // point noise and fail the strict-decrease line search.  Reuse the
            // same bounded stall contract as the coupled solver instead of
            // discarding this physically safe equilibrium state.
            const NewtonBlockResidualInfo stalledBlocks =
                blockResidualInfo(residual, mesh_.numNodes());
            if (isPoissonLineSearchStall(
                    searched, stalledBlocks, poissonNorm(residual), 0.0, cfg_)) {
                finish(
                    true, "poisson_only_line_search_stall_floor", iter - 1,
                    x, residual);
                return result;
            }
            finish(false, "poisson_only_line_search_rejected", iter - 1, x, residual);
            result.failureDiagnostics.stepNorm = rawStepNorm;
            return result;
        }
        x = std::move(searched.x);
        residual = std::move(searched.residual);
        const Real norm = poissonNorm(residual);
        NewtonIterationInfo info;
        info.iter = iter;
        info.residualNorm = norm;
        info.relativeResidualNorm = ResidualNorm::relative(norm, initialNorm);
        info.rawStepNorm = rawStepNorm;
        info.stepNorm = searched.damping * rawStepNorm;
        info.dampingFactor = searched.damping;
        info.lineSearchAttempts = searched.attempts;
        info.lineSearchAccepted = true;
        info.lineSearchHistory = std::move(searched.history);
        info.event = "poisson_only_contact_basin_iteration";
        info.blockResiduals = blockResidualInfo(residual, mesh_.numNodes());
        result.history.push_back(info);
        result.trace.push_back(std::move(info));
        if (norm <= cfg_.abstol ||
            ResidualNorm::relative(norm, initialNorm) <= cfg_.reltol) {
            finish(true, "poisson_only_contact_basin_converged", iter, x, residual);
            return result;
        }
    }
    finish(false, "poisson_only_max_iterations", cfg_.maxIter, x, residual);
    return result;
}

NewtonResult NewtonSolver::solve(const DDSolution& initial) const
{
    if (cfg_.stateVariables == "potential_density" &&
        cfg_.electronQuantumPotential.couplingMode != "monolithic_box")
        return solvePopulation(initial);
    if (cfg_.captureLinearSystem && (cfg_.progressDirectory.empty() || cfg_.splitDDState))
        throw std::invalid_argument("Newton linear capture requires classical progress snapshots");
#ifndef VELA_ENABLE_HDF5_STATE
    if (!cfg_.progressDirectory.empty())
        throw std::invalid_argument("Newton progress snapshots require HDF5 state archives");
#endif
    if (!std::isfinite(cfg_.softTimeLimitSeconds) || cfg_.softTimeLimitSeconds<0.)
        throw std::invalid_argument("Newton soft time limit must be finite and nonnegative");
    if ((!cfg_.progressDirectory.empty() || cfg_.softTimeLimitSeconds > 0) &&
        (cfg_.electronQuantumPotential.enabled || cfg_.carrierRowRecovery.mode != "off"))
        throw std::invalid_argument("Newton progress/time limit requires classical solve without recursive recovery");
    if (cfg_.diagnosticStopPolicy != "off" &&
        (cfg_.diagnosticStopPolicy != "row_trend_v1" || cfg_.progressDirectory.empty() ||
         cfg_.carrierRowConvergence.mode != "enforce" || cfg_.splitDDState ||
         cfg_.blockAbsoluteConvergence.mode != "off"))
        throw std::invalid_argument("row_trend_v1 requires classical packed progress, enforced rows and ordinary residual gates");
    if(initial.packedLow.size()!=0 && !cfg_.splitDDState)throw std::invalid_argument("Split checkpoint requires split_dd_state");
    if(cfg_.splitDDState && (!cfg_.warmStart || cfg_.electronQuantumPotential.enabled || cfg_.carrierRowRecovery.mode!="off" || cfg_.temperature_K!=300.))throw std::invalid_argument("Split DD requires a 300 K classical warm start without Gummel recovery");
    if (cfg_.electronQuantumPotential.enabled) {
        const int nodeCount = static_cast<int>(mesh_.numNodes());
        VectorXd quantumPotential =
            initial.electronQuantumPotential.size() == nodeCount
            ? initial.electronQuantumPotential
            : VectorXd::Zero(nodeCount);
        VectorXd quantumPotentialLike =
            initial.electronQuantumPotentialLike.size() == nodeCount
            ? initial.electronQuantumPotentialLike
            : VectorXd{};
        const bool continuousLambdaState =
            cfg_.electronQuantumPotential.globalDiscretization ==
                "gss_density_fitted" ||
            cfg_.electronQuantumPotential.globalDiscretization ==
                "p1_lambda_direct";
        if (continuousLambdaState)
            quantumPotentialLike.resize(0);
        if (cfg_.electronQuantumPotential.couplingMode == "frozen") {
            NewtonResult result = solveClassicalWithFrozenElectronQuantumPotential(
                initial, quantumPotential);
            result.solution.electronQuantumPotential = quantumPotential;
            result.solution.electronQuantumPotentialLike = quantumPotentialLike;
            if (result.converged)
                result.convergenceReason += "+frozen_electron_density_gradient";
            return result;
        }
        DDSolution outerState = initial;
        NewtonResult last;
        std::vector<DensityGradientOuterIterationInfo> outerHistory;
        VectorXd previousRawUpdate;
        Real previousRelaxation = cfg_.electronQuantumPotential.outerRelaxation;
        const bool potentialBased =
            cfg_.electronQuantumPotential.formulation == "potential_based";
        const Real Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
        std::vector<bool> activeNodes(static_cast<std::size_t>(nodeCount), false);
        std::vector<bool> transportNodes(static_cast<std::size_t>(nodeCount), false);
        std::vector<bool> nodeOwned(static_cast<std::size_t>(nodeCount), false);
        std::vector<bool> nodeTransportOwned(
            static_cast<std::size_t>(nodeCount), false);
        std::vector<bool> cellTransport(
            static_cast<std::size_t>(mesh_.numCells()), false);
        std::vector<Real> cellElectronAffinity_eV(
            static_cast<std::size_t>(mesh_.numCells()), 0.0);
        std::vector<Real> cellQuantumGamma(
            static_cast<std::size_t>(mesh_.numCells()), 0.0);
        std::vector<Real> cellQuantumCoefficientMassRatio(
            static_cast<std::size_t>(mesh_.numCells()), 0.0);
        VectorXd materialCoefficient = VectorXd::Zero(nodeCount);
        VectorXd materialBandDrive = VectorXd::Zero(nodeCount);
        std::vector<Real> cellDosMassDrive_V(
            static_cast<std::size_t>(mesh_.numCells()), 0.0);
        std::unordered_map<Index, Real> quantumDirichlet;
        const bool useSentaurusBox =
            cfg_.electronQuantumPotential.includeInsulators &&
            cfg_.electronQuantumPotential.globalDiscretization == "sentaurus_box";
        for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
            const Cell& cell = mesh_.getCell(cellId);
            const Region& region = mesh_.getRegion(cell.region_id);
            const Material material = matdb_.getMaterial(region.material);
            const bool transport = material.ni > 0.0 && material.mun > 0.0;
            cellTransport[cellId] = transport;
            const Real affinity = material.electron_affinity_eV.value_or(0.0);
            cellElectronAffinity_eV[cellId] = useSentaurusBox
                ? material.electron_quantum_affinity_eV.value_or(affinity)
                : affinity;
            const bool active = transport ||
                cfg_.electronQuantumPotential.includeInsulators;
            if (!active)
                continue;
            const Real gamma = material.electron_quantum_gamma.value_or(
                transport ? cfg_.electronQuantumPotential.gamma
                          : cfg_.electronQuantumPotential.insulatorGamma);
            const Real dosMassRatio =
                material.electron_quantum_dos_mass_ratio.value_or(
                    transport
                        ? cfg_.electronQuantumPotential.effectiveMassRatio
                        : cfg_.electronQuantumPotential.
                            insulatorEffectiveMassRatio);
            const Real coefficientMassRatio =
                material.electron_quantum_coefficient_mass_ratio.value_or(
                    transport
                        ? cfg_.electronQuantumPotential.coefficientMassRatio.
                            value_or(dosMassRatio)
                        : cfg_.electronQuantumPotential.
                            insulatorCoefficientMassRatio.value_or(dosMassRatio));
            cellQuantumGamma[cellId] = gamma;
            cellQuantumCoefficientMassRatio[cellId] = coefficientMassRatio;
            const Real coefficient = densityGradientCoefficientVm2(
                gamma, coefficientMassRatio);
            // Ec/q = -psi-chi.  For xi=eta=1 (semiconductor), the
            // Eq. 231 drive is psi-phin+chi.  In insulators xi=eta=0;
            // the explicit (eta-1)q*grad(phi) term cancels Ec's
            // electrostatic contribution, leaving chi plus the DOS term.
            const Real dosMassDrive =
                1.5 * Vt * std::log(dosMassRatio);
            cellDosMassDrive_V[cellId] = dosMassDrive;
            for (Index node : cell.node_ids) {
                activeNodes[node] = true;
                transportNodes[node] = transportNodes[node] || transport;
                if (!nodeOwned[node] || (transport && !nodeTransportOwned[node])) {
                    materialCoefficient(static_cast<int>(node)) = coefficient;
                    materialBandDrive(static_cast<int>(node)) =
                        cellElectronAffinity_eV[cellId] + dosMassDrive;
                    nodeOwned[node] = true;
                    nodeTransportOwned[node] = transport;
                }
            }
        }
        for (const Contact& contact : mesh_.contacts()) {
            const auto spec = contactSpecs_.find(contact.name);
            if (spec != contactSpecs_.end() &&
                spec->second.type == ContactType::MetalGate &&
                !cfg_.electronQuantumPotential.includeInsulators)
                continue;
            for (Index node : contact.node_ids) {
                if (activeNodes[node])
                    quantumDirichlet[node] = 0.0;
            }
        }
        for (int i = 0; i < nodeCount; ++i) {
            if (!activeNodes[static_cast<std::size_t>(i)])
                quantumPotential(i) = 0.0;
        }

        struct QuantumStepInterfaceDescriptor {
            Index edgeId = 0;
            Index solvedCellId = 0;
            Real solvedAffinity_eV = 0.0;
            Real unsolvedAffinity_eV = 0.0;
        };
        std::vector<QuantumStepInterfaceDescriptor> stepInterfaceDescriptors;
        if (cfg_.electronQuantumPotential.interfaceBoundary == "sentaurus_step") {
            if (cfg_.electronQuantumPotential.includeInsulators) {
                throw std::invalid_argument(
                    "electron_quantum_potential sentaurus_step requires "
                    "include_insulators=false.");
            }
            const auto& edgeCells = detail::buildEdgeCellMap(mesh_);
            for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
                if (edgeCells[edgeId].size() != 2)
                    continue;
                const Index cell0 = edgeCells[edgeId][0];
                const Index cell1 = edgeCells[edgeId][1];
                if (cellTransport[cell0] == cellTransport[cell1])
                    continue;
                const Index solvedCell = cellTransport[cell0] ? cell0 : cell1;
                const Index unsolvedCell = cellTransport[cell0] ? cell1 : cell0;
                stepInterfaceDescriptors.push_back({
                    edgeId,
                    solvedCell,
                    cellElectronAffinity_eV[solvedCell],
                    cellElectronAffinity_eV[unsolvedCell],
                });
            }
        }
        const auto quantumBgn = makeBandgapNarrowingModel(cfg_.bandgapNarrowing);
        // Sentaurus OldSlotboom evaluates the Eq. 231 band drive from total
        // ionized impurity.  Carrier-density dominance belongs to Vela's
        // generic BGN model but must not leak into this quantum equation.
        const auto quantumBandgapNarrowing = [&](Index node, bool transport) {
            return transport
                ? quantumBgn->deltaEg(
                    doping_.totalImpurity(node), 0.0, 0.0)
                : Real{0.0};
        };

        const auto buildBoxInputs = [&](const VectorXd& psi, const VectorXd& phin,
                                        const VectorXd& oldLambda) {
            VectorXd nodeOutputShift(nodeCount);
            for (int i = 0; i < nodeCount; ++i) {
                const Real narrowing = quantumBandgapNarrowing(
                    static_cast<Index>(i), transportNodes[static_cast<std::size_t>(i)]);
                nodeOutputShift(i) = materialBandDrive(i) + psi(i) +
                    cfg_.electronQuantumPotential.conductionBandNarrowingFraction * narrowing;
            }
            std::vector<DensityGradientCellMaterial> cells;
            cells.reserve(mesh_.numCells());
            for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
                const Cell& cell = mesh_.getCell(cellId);
                if (cell.node_ids.size() != 3)
                    continue;
                const bool transport = cellTransport[cellId];
                DensityGradientCellMaterial data;
                data.cellId = cellId;
                data.isTransport = transport;
                data.coefficientVm2 = densityGradientCoefficientVm2(
                    cellQuantumGamma[cellId], cellQuantumCoefficientMassRatio[cellId]);
                for (int local = 0; local < 3; ++local) {
                    const int node = static_cast<int>(cell.node_ids[local]);
                    const Real narrowing = quantumBandgapNarrowing(cell.node_ids[local], transport);
                    // Lambda is reconstructed with the band and DOS data
                    // of this material, including at shared interface nodes.
                    data.materialBandDrive_V[local] = psi(node) +
                        cellElectronAffinity_eV[cellId] + cellDosMassDrive_V[cellId] +
                        cfg_.electronQuantumPotential.conductionBandNarrowingFraction * narrowing;
                    data.dynamicDrivingPotential_V[local] = transport ? -phin(node) : -psi(node);
                    data.initialLambda_V[local] = oldLambda(node);
                }
                cells.push_back(data);
            }
            return std::pair{std::move(cells), std::move(nodeOutputShift)};
        };

        if (cfg_.electronQuantumPotential.couplingMode == "monolithic_box") {
            const VectorXd zero = VectorXd::Zero(nodeCount);
            auto [cells, outputDrive] = buildBoxInputs(zero, zero, zero);
            return solveMonolithicDensityGradientBox(
                initial, std::move(cells), outputDrive, activeNodes, quantumDirichlet);
        }

        for (int outer = 1;
             outer <= cfg_.electronQuantumPotential.outerMaxIterations; ++outer) {
            last = solveClassicalWithFrozenElectronQuantumPotential(
                outerState, quantumPotential);
            if (!last.converged) {
                last.electronQuantumOuterHistory = std::move(outerHistory);
                return last;
            }

            VectorXd classicalDensity(nodeCount);
            VectorXd drivingPotential = VectorXd::Zero(nodeCount);
            if (potentialBased) {
                // For default xi=eta=1 and Boltzmann statistics, Sentaurus'
                // potential formula has auxiliary variable proportional to
                // exp((psi-phin-Lambda)/(2*Vt)).  The normalization constant
                // drops out of the homogeneous DG equation.
                Real referencePotential = -std::numeric_limits<Real>::infinity();
                for (int i = 0; i < nodeCount; ++i) {
                    if (!activeNodes[static_cast<std::size_t>(i)]) {
                        drivingPotential(i) = 0.0;
                        continue;
                    }
                    drivingPotential(i) = materialBandDrive(i);
                    if (transportNodes[static_cast<std::size_t>(i)]) {
                        drivingPotential(i) +=
                            last.solution.psi(i) - last.solution.phin(i);
                    }
                    referencePotential = std::max(referencePotential, drivingPotential(i));
                }
                for (int i = 0; i < nodeCount; ++i) {
                    classicalDensity(i) = activeNodes[static_cast<std::size_t>(i)]
                        ? std::exp(std::clamp(
                            (drivingPotential(i) - referencePotential) / Vt,
                            Real{-700.0}, Real{0.0}))
                        : 0.0;
                }
            } else {
                // Density-based audit form: recover n_classical from the
                // converged density relation before the nonlinear DG solve.
                for (int i = 0; i < nodeCount; ++i) {
                    classicalDensity(i) = last.solution.n(i) * std::exp(std::clamp(
                        quantumPotential(i) / Vt, Real{-700.0}, Real{700.0}));
                }
            }
            std::vector<DensityGradientStepBoundary> stepBoundaries;
            stepBoundaries.reserve(stepInterfaceDescriptors.size());
            for (const auto& descriptor : stepInterfaceDescriptors) {
                const Edge& edge = mesh_.getEdge(descriptor.edgeId);
                const Cell& solvedCell = mesh_.getCell(descriptor.solvedCellId);
                bool gradientValid = false;
                Real solvedCellArea = 0.0;
                const Point2 drivingGradient = detail::cellScalarGradient(
                    mesh_, solvedCell,
                    [&](Index node) {
                        return drivingPotential(static_cast<int>(node));
                    },
                    gradientValid, solvedCellArea);
                const Node& p0 = mesh_.getNode(edge.n0);
                const Node& p1 = mesh_.getNode(edge.n1);
                Point2 centroid = Point2::Zero();
                for (Index node : solvedCell.node_ids) {
                    const Node& point = mesh_.getNode(node);
                    centroid += Point2{point.x, point.y};
                }
                centroid /= static_cast<Real>(solvedCell.node_ids.size());
                const Point2 midpoint{
                    0.5 * (p0.x + p1.x), 0.5 * (p0.y + p1.y)};
                const Point2 outwardDelta = midpoint - centroid;
                Point2 outwardNormal = Point2::Zero();
                if (outwardDelta.norm() > 0.0)
                    outwardNormal = outwardDelta / outwardDelta.norm();
                const Real normalDriveGradient = gradientValid
                    ? drivingGradient.dot(outwardNormal) /
                        cfg_.inputScaling.unitSystem().lengthMPerInternal()
                    : 0.0;
                const auto barrierAt = [&](Index node) {
                    const Real narrowing = quantumBandgapNarrowing(node, true);
                    return descriptor.solvedAffinity_eV -
                        descriptor.unsolvedAffinity_eV +
                        cfg_.electronQuantumPotential.
                            conductionBandNarrowingFraction * narrowing;
                };
                stepBoundaries.push_back({
                    descriptor.edgeId,
                    barrierAt(edge.n0),
                    barrierAt(edge.n1),
                    cfg_.electronQuantumPotential.insulatorEffectiveMassRatio,
                    cfg_.electronQuantumPotential.gamma,
                    cfg_.electronQuantumPotential.theta,
                    1.0,
                    normalDriveGradient,
                });
            }
            DensityGradientQuantumPotentialResult quantum;
            if (cfg_.electronQuantumPotential.includeInsulators) {
                const DDSolution& densityGradientState =
                    cfg_.electronQuantumPotential.residualDiagnosticUseInitialState
                    ? initial : last.solution;
                auto [cellMaterials, nodeOutputShift] = buildBoxInputs(
                    densityGradientState.psi, densityGradientState.phin, quantumPotential);
                if (!continuousLambdaState &&
                    quantumPotentialLike.size() != nodeCount)
                    quantumPotentialLike = quantumPotential - nodeOutputShift;
                quantum = solveElectronDensityGradientPotentialLikeGlobal(
                    mesh_, cellMaterials, nodeOutputShift, activeNodes,
                    quantumDirichlet, Vt, cfg_.inputScaling.unitSystem(),
                    cfg_.electronQuantumPotential, quantumPotential,
                    quantumPotentialLike);
            } else {
                quantum = solveElectronDensityGradientPotential(
                    mesh_, classicalDensity, materialCoefficient,
                    activeNodes, quantumDirichlet, stepBoundaries,
                    Vt,
                    cfg_.inputScaling.unitSystem(), cfg_.electronQuantumPotential,
                    quantumPotential);
            }
            VectorXd rawUpdate = quantum.potential_V - quantumPotential;
            for (int i = 0; i < nodeCount; ++i) {
                if (!activeNodes[static_cast<std::size_t>(i)])
                    rawUpdate(i) = 0.0;
            }
            const Real change = rawUpdate.lpNorm<Eigen::Infinity>();
            Real relaxation = cfg_.electronQuantumPotential.outerRelaxation;
            if (cfg_.electronQuantumPotential.outerAcceleration == "aitken" &&
                previousRawUpdate.size() == rawUpdate.size()) {
                const VectorXd residualDelta = rawUpdate - previousRawUpdate;
                const Real denominator = residualDelta.squaredNorm();
                if (denominator > std::numeric_limits<Real>::min()) {
                    relaxation = std::clamp(
                        -previousRelaxation *
                            previousRawUpdate.dot(residualDelta) / denominator,
                        cfg_.electronQuantumPotential.outerRelaxationMin,
                        cfg_.electronQuantumPotential.outerRelaxationMax);
                }
            }
            const VectorXd appliedUpdate = relaxation * rawUpdate;
            DensityGradientOuterIterationInfo outerInfo;
            outerInfo.iteration = outer;
            outerInfo.innerIterations = quantum.iterations;
            outerInfo.innerConverged = quantum.converged;
            outerInfo.innerResidualInfinityNorm = quantum.residualInfinityNorm;
            outerInfo.innerLastUpdateInfinityNorm_V =
                quantum.lastUpdateInfinityNorm_V;
            outerInfo.innerMaxUpdateNode = quantum.maxUpdateNode;
            outerInfo.innerMaxUpdateNodeValue_V = quantum.maxUpdateNodeValue_V;
            outerInfo.rawChangeInfinityNorm_V = change;
            outerInfo.appliedChangeInfinityNorm_V =
                appliedUpdate.lpNorm<Eigen::Infinity>();
            outerInfo.potentialInfinityNorm_V =
                quantum.potential_V.lpNorm<Eigen::Infinity>();
            outerInfo.relaxation = relaxation;
            outerHistory.push_back(outerInfo);
            if (cfg_.verbose || runtimeLogEnabled()) {
                emitVerboseLine(
                    "Density-gradient outer iter " + std::to_string(outer) +
                    " inner_iters=" + std::to_string(quantum.iterations) +
                    " inner_converged=" + std::to_string(quantum.converged ? 1 : 0) +
                    " inner_residual=" + std::to_string(quantum.residualInfinityNorm) +
                    " inner_last_update_V=" +
                        std::to_string(quantum.lastUpdateInfinityNorm_V) +
                    " inner_max_update_node=" +
                        std::to_string(quantum.maxUpdateNode) +
                    " inner_max_update_signed_V=" +
                        std::to_string(quantum.maxUpdateNodeValue_V) +
                    " raw_change_V=" + scientificReal(change) +
                    " applied_change_V=" +
                        scientificReal(outerInfo.appliedChangeInfinityNorm_V) +
                    " relaxation=" + scientificReal(relaxation) +
                    " potential_max_V=" +
                        scientificReal(outerInfo.potentialInfinityNorm_V));
            }
            const Real scale = std::max<Real>(
                quantum.potential_V.lpNorm<Eigen::Infinity>(), 1.0);
            const Real outerAbsoluteTolerance_V =
                cfg_.electronQuantumPotential.outerAbsoluteTolerance_V.
                    value_or(cfg_.electronQuantumPotential.absoluteTolerance_V);
            const bool outerConverged = quantum.converged &&
                change <= outerAbsoluteTolerance_V +
                    cfg_.electronQuantumPotential.relativeTolerance * scale;
            quantumPotential = outerConverged
                ? std::move(quantum.potential_V)
                : quantumPotential + appliedUpdate;
            if (quantum.potentialLike_V.size() == nodeCount) {
                // The potential-like state is the primary global Eq. 231
                // unknown. Apply the same outer relaxation used for Lambda so
                // the restart remains consistent with the accepted iterate.
                if (quantumPotentialLike.size() != nodeCount)
                    quantumPotentialLike = quantum.potentialLike_V;
                else
                    quantumPotentialLike += relaxation *
                        (quantum.potentialLike_V - quantumPotentialLike);
            } else if (continuousLambdaState) {
                quantumPotentialLike.resize(0);
            }
            previousRawUpdate = rawUpdate;
            previousRelaxation = relaxation;
            outerState = last.solution;
            outerState.electronQuantumPotential = quantumPotential;
            outerState.electronQuantumPotentialLike = quantumPotentialLike;
            if (outerConverged) {
                // One final frozen solve makes the returned carrier state
                // consistent with the converged quantum potential.
                last = solveClassicalWithFrozenElectronQuantumPotential(
                    outerState, quantumPotential);
                last.electronQuantumOuterHistory = std::move(outerHistory);
                last.solution.electronQuantumPotential = quantumPotential;
                last.solution.electronQuantumPotentialLike = quantumPotentialLike;
                if (last.converged)
                    last.convergenceReason += "+electron_density_gradient";
                return last;
            }
        }
        last.solution.electronQuantumPotential = quantumPotential;
        last.solution.electronQuantumPotentialLike = quantumPotentialLike;
        last.electronQuantumOuterHistory = std::move(outerHistory);
        last.converged = false;
        last.failureDiagnostics.failureReason =
            "electron_density_gradient_max_iterations";
        return last;
    }
    return solveClassicalWithFrozenElectronQuantumPotential(
        initial, VectorXd::Zero(static_cast<int>(mesh_.numNodes())));
}

NewtonResult NewtonSolver::solveClassicalWithFrozenElectronQuantumPotential(
    const DDSolution& initial,
    const VectorXd& electronQuantumPotential_V) const
{
    const auto progressStarted = std::chrono::steady_clock::now();
    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    const MobilityModelConfig mobilityConfig = cfg_.mobility;
    RecombinationModelConfig recombinationConfig =
        recombinationModelConfig(
            cfg_.recombination, cfg_.taun, cfg_.taup, cfg_.srhDopingDependence);
    recombinationConfig.activeMaterials = cfg_.recombinationMaterials;
    recombinationConfig.volumePolicy = cfg_.recombinationVolumePolicy;
    recombinationConfig.augerCn = cfg_.augerCn;
    recombinationConfig.augerCp = cfg_.augerCp;
    recombinationConfig.augerDensityDependence = cfg_.augerDensityDependence;
    recombinationConfig.augerWithGeneration = cfg_.augerWithGeneration;
    recombinationConfig.augerExcessProduct = cfg_.augerExcessProduct;
    recombinationConfig.bandToBand = cfg_.bandToBand;
    const DDScalingSpec scaling = buildScalingSpec();
    CoupledDDAssembler assembler(
        mesh_,
        matdb_,
        doping_,
        Vt,
        mobilityConfig,
        recombinationConfig,
        cfg_.bandgapNarrowing,
        cfg_.impactIonization,
        fixedCharges_,
        sheetCharges_,
        scaling,
        cfg_.carrierDiagonalFloor,
        cfg_.carrierStatistics,
        cfg_.electronQuantumPotential);
    assembler.setStructureCache(cfg_.sequentialJacobianStructure);
    assembler.setFermiNodeCache(cfg_.diagnosticFermiNodeCache);
    assembler.setElectronQuantumPotential(electronQuantumPotential_V);
    configureAssemblerNumerics(assembler, cfg_.warmStart ? &initial : nullptr);
    if (cfg_.quasiFermiRecenterOnInitialState) {
        assembler.setQuasiFermiReferenceFields(initial.phin, initial.phip);
    }
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);

    // By default Newton uses a conservative cold start for quasi-Fermi
    // potentials: interior phin/phip are reset to equilibrium values because
    // tiny external-initializer noise can be strongly amplified by the balanced
    // Scharfetter-Gummel flux.  Set warm_start=true to preserve the supplied
    // quasi-Fermi potentials, which is useful for continuation runs where the
    // previous bias point is already a high-quality initial guess.
    VectorXd psiInit = initial.psi;
    VectorXd phinInit = initial.phin;
    VectorXd phipInit = initial.phip;
    const int N = static_cast<int>(mesh_.numNodes());
    if (!cfg_.warmStart) {
        for (int i = 0; i < N; ++i) {
            const Index nid = static_cast<Index>(i);
            if (bcs.phin.find(nid) == bcs.phin.end()) {
                phinInit(i) = 0.0;
                phipInit(i) = 0.0;
            }
        }
    }

    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    for (const auto& [nid, value] : bcs.psi)
        psiInit(static_cast<int>(nid)) = value * potentialScale;
    for (const auto& [nid, value] : bcs.phin)
        phinInit(static_cast<int>(nid)) = value * potentialScale;
    for (const auto& [nid, value] : bcs.phip)
        phipInit(static_cast<int>(nid)) = value * potentialScale;
    VectorXd x = assembler.pack({
        psiInit / potentialScale,
        phinInit / potentialScale,
        phipInit / potentialScale});
    // A restart written by a referenced solve carries the cancellation-free
    // coordinates explicitly.  Repacking only the physical quasi-Fermi
    // potentials would quantize increments smaller than the ULP of a biased
    // contact.  Restore the saved coordinates for unconstrained nodes when
    // their saved references match this assembler's coordinate system. Subtract
    // references first so an unchanged reference preserves the saved increment.
    if (cfg_.warmStart && initial.hasReferencedElectronQuasiFermi()) {
        for (int i = 0; i < N; ++i) {
            const Index node = static_cast<Index>(i);
            const Real reconstructed =
                initial.electronQuasiFermiAt(i);
            const Real consistencyTolerance =
                32.0 * std::numeric_limits<Real>::epsilon() *
                std::max({Real{1.0}, std::abs(initial.phin(i)),
                          std::abs(reconstructed)});
            if (bcs.phin.find(node) == bcs.phin.end() &&
                std::abs(initial.phin(i) - reconstructed) <=
                    consistencyTolerance) {
                const vela::ArithmeticReal repartitioned =
                    (static_cast<vela::ArithmeticReal>(initial.electronQuasiFermiReferenceAt(i)) -
                     static_cast<vela::ArithmeticReal>(assembler.electronQuasiFermiReferenceAt(node))) +
                    static_cast<vela::ArithmeticReal>(initial.phinIncrement(i));
                x(N + i) = static_cast<Real>(
                    repartitioned / static_cast<vela::ArithmeticReal>(potentialScale));
            }
        }
    }
    if (cfg_.warmStart && initial.hasReferencedHoleQuasiFermi()) {
        for (int i = 0; i < N; ++i) {
            const Index node = static_cast<Index>(i);
            const Real reconstructed = initial.holeQuasiFermiAt(i);
            const Real consistencyTolerance =
                32.0 * std::numeric_limits<Real>::epsilon() *
                std::max({Real{1.0}, std::abs(initial.phip(i)),
                          std::abs(reconstructed)});
            if (bcs.phip.find(node) == bcs.phip.end() &&
                std::abs(initial.phip(i) - reconstructed) <=
                    consistencyTolerance) {
                const vela::ArithmeticReal repartitioned =
                    (static_cast<vela::ArithmeticReal>(initial.holeQuasiFermiReferenceAt(i)) -
                     static_cast<vela::ArithmeticReal>(assembler.holeQuasiFermiReferenceAt(node))) +
                    static_cast<vela::ArithmeticReal>(initial.phipIncrement(i));
                x(2 * N + i) = static_cast<Real>(
                    repartitioned / static_cast<vela::ArithmeticReal>(potentialScale));
            }
        }
    }
    if(cfg_.warmStart && initial.packedLow.size()==0 && initial.hasConsistentPackedState() &&
       initial.packedPotentialScale_V==potentialScale) {
        const VectorXd saved=packReferencedSolution(assembler,initial,bcs);
        for(int i=0;i<N;++i) {
            if(!bcs.psi.contains(i))x(i)=saved(i);
            if(!bcs.phin.contains(i))x(N+i)=saved(N+i);
            if(!bcs.phip.contains(i))x(2*N+i)=saved(2*N+i);
        }
    }
    auto splitRuntime=assembler.splitRuntime();
    experimental::NewtonAuditScope::begin(!splitRuntime && !cfg_.electronQuantumPotential.enabled &&
        !cfg_.quasiFermiRecenterOnStall && cfg_.carrierRowRecovery.mode == "off");
    experimental::NewtonCaptureScope::record([&](auto& capture) {
        // Other formulations need their own state/history identity contracts.
        if (capture.initialized || splitRuntime || cfg_.electronQuantumPotential.enabled ||
            cfg_.quasiFermiRecenterOnStall || cfg_.carrierRowRecovery.mode != "off") {
            capture.unsupported = true;
            return;
        }
        capture.potentialScale = potentialScale;
        capture.electronReference = assembler.electronQuasiFermiReferenceField();
        capture.holeReference = assembler.holeQuasiFermiReferenceField();
        capture.initialized = true;
    });
    if(splitRuntime) {
        if(initial.packedLow.size()!=0)x=splitRuntime->restoreForContinuation(initial);
        splitRuntime->applyBoundary(x,bcs);
    }
    // Clear coordinate-keyed terms whenever the optional QF origin changes.
    // Share exact-state equation terms between row scaling and local gates.
    // For the standard assembler the optional natural view is captured before
    // the prescribed rows are replaced, using the same state and sources.
    const char* shareContinuity = std::getenv("VELA_NEWTON_SHARE_CONTINUITY_TERMS");
    const bool shareNaturalTerms = compiledArithmeticPrecision == ArithmeticPrecision::Double &&
        shareContinuity && std::string_view(shareContinuity) == "1" &&
        !splitRuntime && !assembler.usesBvMethodsOperator() && !assembler.usesPopulationState() &&
        cfg_.globalContinuityClosure.mode != "off";
    detail::ContinuityTermCache continuityTerms(assembler, bcs, shareNaturalTerms);
    const auto continuityAt = [&](const VectorXd& state) -> const auto& {
        // The high coordinate alone is not a complete key for a split state.
        if (splitRuntime) continuityTerms.clear();
        return continuityTerms.evaluate(state);
    };
    VectorXd r;
    {
        ScopedPerformanceTimer timer("newton.initial_residual");
        r = assembler.residual(x, bcs);
    }
    VectorXd activeRowWeights;
    {
        ScopedPerformanceTimer timer("newton.row_weights");
        activeRowWeights = continuityRowWeights(
            assembler, x, bcs, cfg_.continuityRowScaling,
            cfg_.continuityRowScaling.enabled ? &continuityAt(x) : nullptr);
    }
    const ResidualBlockNormValue initialBlocks =
        ResidualNorm::computeBlocks(r, mesh_.numNodes());
    const ResidualBlockNormValue residualScales =
        residualScalesFromConfig(cfg_, initialBlocks);
    const ResidualBlockWeights residualWeights = residualWeightsFromConfig(cfg_);
    const auto residualNormFn = [&](const VectorXd& residual) {
        if (cfg_.residualNorm == "l2")
            return residual.norm();
        return ResidualNorm::normalizedBlockL2(
            ResidualNorm::computeBlocks(residual, mesh_.numNodes()),
            residualScales,
            residualWeights);
    };

    const Real initialNorm = residualNormFn(r);

    NewtonResult result;
    result.solution = initial;
    result.initialResidualNorm = initialNorm;
    result.finalResidualNorm = initialNorm;
    result.finalBlockNorms = blockResidualInfo(r, mesh_.numNodes());

    const auto blockAbsoluteConvergenceSatisfied = [&](const VectorXd& residual) {
        if (cfg_.blockAbsoluteConvergence.mode != "enforce")
            return true;
        const NewtonBlockResidualInfo blocks =
            blockResidualInfo(residual, mesh_.numNodes());
        return blocks.psi <=
                   cfg_.blockAbsoluteConvergence.psiResidualCeiling &&
            blocks.phin <=
                   cfg_.blockAbsoluteConvergence.electronResidualCeiling &&
            blocks.phip <=
                   cfg_.blockAbsoluteConvergence.holeResidualCeiling;
    };
    const auto contactMajorityQfBranchDrop = [&](const VectorXd& state,
                                                  int iterations) {
        return maxContactMajorityQuasiFermiDrop(
            makeSolution(assembler, state, iterations),
            cfg_.contactMajorityQfBranchGuardContacts);
    };
    const auto contactMajorityQfBranchAccepts = [&](const VectorXd& state,
                                                    int iterations) {
        if (cfg_.contactMajorityQfBranchDropLimit_V <= 0.0)
            return true;
        const Real drop = contactMajorityQfBranchDrop(state, iterations);
        return std::isfinite(drop) &&
            drop <= cfg_.contactMajorityQfBranchDropLimit_V;
    };
    const auto updateBestAcceptedIterate = [&](const VectorXd& state,
                                               const VectorXd& residual,
                                               int iterations,
                                               Real norm) {
        const Real drop = contactMajorityQfBranchDrop(state, iterations);
        const bool branchEligible =
            cfg_.contactMajorityQfBranchDropLimit_V <= 0.0 ||
            (std::isfinite(drop) &&
             drop <= cfg_.contactMajorityQfBranchDropLimit_V);
        if (!branchEligible || !std::isfinite(norm) ||
            (result.hasBestSolution && !(norm < result.bestResidualNorm))) {
            return;
        }
        result.hasBestSolution = true;
        result.bestIteration = iterations;
        result.bestResidualNorm = norm;
        result.bestBlockNorms = blockResidualInfo(residual, mesh_.numNodes());
        result.bestContactMajorityQfDrop = drop;
        result.bestSolution = makeSolution(assembler, state, iterations);
    };
    updateBestAcceptedIterate(x, r, 0, initialNorm);

    auto carrierRowEval = [&](const VectorXd& state) {
        ScopedPerformanceTimer timer("newton.carrier_row_evaluation");
        if (cfg_.carrierRowConvergence.mode == "off")
            return NewtonCarrierRowConvergenceEvaluation{};
        return evaluateCarrierRowConvergence(
            continuityAt(state),
            cfg_.carrierRowConvergence);
    };
    auto carrierRowsAcceptConvergence = [](const NewtonCarrierRowConvergenceEvaluation& evaluation) {
        return !evaluation.enforced || evaluation.satisfied;
    };
    std::vector<Index> electronContactNodes;
    std::vector<Index> holeContactNodes;
    electronContactNodes.reserve(bcs.phin.size());
    holeContactNodes.reserve(bcs.phip.size());
    for (const auto& [node, _] : bcs.phin)
        electronContactNodes.push_back(node);
    for (const auto& [node, _] : bcs.phip)
        holeContactNodes.push_back(node);
    auto globalClosureEval = [&](const VectorXd& state) {
        ScopedPerformanceTimer timer("newton.global_continuity_evaluation");
        if (cfg_.globalContinuityClosure.mode == "off")
            return NewtonGlobalContinuityClosureEvaluation{};
        if (shareNaturalTerms)
            return evaluateGlobalContinuityClosure(
                continuityTerms.evaluateNatural(state),
                electronContactNodes,
                holeContactNodes,
                cfg_.globalContinuityClosure);
        return evaluateGlobalContinuityClosure(
            assembler.carrierContinuityEquationTermDiagnostics(
                state, naturalCarrierBoundaries(bcs)),
            electronContactNodes,
            holeContactNodes,
            cfg_.globalContinuityClosure);
    };
    auto globalClosureAcceptsConvergence =
        [](const NewtonGlobalContinuityClosureEvaluation& evaluation) {
            return !evaluation.enforced || evaluation.satisfied;
        };
    auto freeCarrierResidualSums = [&](const VectorXd& residual) {
        long double electronSum = 0.0L;
        long double holeSum = 0.0L;
        for (int i = 0; i < N; ++i) {
            const Index node = static_cast<Index>(i);
            if (bcs.phin.find(node) == bcs.phin.end())
                electronSum += static_cast<long double>(residual(N + i));
            if (bcs.phip.find(node) == bcs.phip.end())
                holeSum += static_cast<long double>(residual(2 * N + i));
        }
        return std::array<long double, 2>{electronSum, holeSum};
    };
    Real activeGlobalElectronScale = cfg_.globalContinuityClosure.sourceFloor;
    Real activeGlobalHoleScale = cfg_.globalContinuityClosure.sourceFloor;
    auto globalClosureLineSearchNorm = [&](const VectorXd& residual) {
        const Real baseNorm = residualNormFn(residual);
        // Global closure is a convergence invariant, not an implicit path
        // constraint.  Keep ordinary merit and device-block line searches on
        // the device residual alone.  A caller that deliberately wants
        // closure to shape the nonlinear path must opt in through the
        // block_closure_filter mode.
        if (cfg_.globalContinuityClosure.mode == "off" ||
            cfg_.lineSearchMode != "block_closure_filter")
            return baseNorm;
        const auto sums = freeCarrierResidualSums(residual);
        const Real electronRatio =
            static_cast<Real>(sums[0]) /
            std::max(activeGlobalElectronScale, Real{1.0e-300});
        const Real holeRatio =
            static_cast<Real>(sums[1]) /
            std::max(activeGlobalHoleScale, Real{1.0e-300});
        return std::sqrt(
            baseNorm * baseNorm
            + electronRatio * electronRatio
            + holeRatio * holeRatio);
    };
    auto writeCarrierRowDiagnosticCsv = [&](const NewtonCarrierRowConvergenceEvaluation& evaluation,
                                            int iteration,
                                            const std::string& event) {
        if (!evaluation.enabled || cfg_.carrierRowConvergence.diagnosticCsvFile.empty())
            return;
        const std::filesystem::path path(cfg_.carrierRowConvergence.diagnosticCsvFile);
        if (!path.parent_path().empty())
            std::filesystem::create_directories(path.parent_path());
        const bool writeHeader = !std::filesystem::exists(path);
        std::ofstream out(path, std::ios::app);
        if (writeHeader) {
            out << "event,iteration,node_id,carrier,residual,scale,ratio,carrier_density_m3,"
                << "flux,srh,impact,density_qualified,flux_qualified,source_qualified\n";
        }
        out << std::setprecision(17);
        for (const auto& row : evaluation.violations) {
            out << event << ',' << iteration << ',' << row.nodeId << ',' << row.carrier << ','
                << row.residual << ',' << row.scale << ',' << row.ratio << ','
                << row.carrierDensity_m3 << ',' << row.flux << ','
                << row.recombination << ',' << row.impact << ','
                << (row.densityQualified ? 1 : 0) << ','
                << (row.fluxQualified ? 1 : 0) << ','
                << (row.sourceQualified ? 1 : 0) << '\n';
        }
    };
    auto shouldWriteCarrierRowTrace = [&](int iteration) {
        if (cfg_.carrierRowConvergence.traceCsvFile.empty() ||
            cfg_.carrierRowConvergence.traceNodes.empty())
            return false;
        if (iteration <= cfg_.carrierRowConvergence.traceFirstIterations)
            return true;
        const int every = std::max(1, cfg_.carrierRowConvergence.traceEveryIterations);
        return iteration % every == 0;
    };
    auto writeCarrierRowTraceCsv = [&](const VectorXd& state,
                                       const NewtonCarrierRowConvergenceEvaluation& evaluation,
                                       int iteration,
                                       Real residualNorm,
                                       const std::string& event) {
        if (!evaluation.enabled || !shouldWriteCarrierRowTrace(iteration))
            return;
        const std::filesystem::path path(cfg_.carrierRowConvergence.traceCsvFile);
        if (!path.parent_path().empty())
            std::filesystem::create_directories(path.parent_path());
        const bool writeHeader = !std::filesystem::exists(path);
        std::ofstream out(path, std::ios::app);
        if (writeHeader) {
            out << "event,iteration,residual_norm,node_id,psi_V,phin_V,phip_V,n_m3,p_m3,"
                << "electron_residual,electron_scale,electron_ratio,electron_flux,electron_srh,electron_impact,"
                << "hole_residual,hole_scale,hole_ratio,hole_flux,hole_srh,hole_impact\n";
        }
        const auto terms =
            assembler.carrierContinuityEquationTermDiagnostics(state, bcs);
        const VectorXd n = assembler.electronDensity(state);
        const VectorXd p = assembler.holeDensity(state);
        const CoupledDDState unpacked = assembler.unpack(state);
        auto scaleFor = [&](Real flux, Real recombination, Real impact) {
            return std::max({std::abs(flux), std::abs(recombination), std::abs(impact),
                             std::max<Real>(cfg_.carrierRowConvergence.scaleFloor, 0.0)});
        };
        out << std::setprecision(17);
        for (Index node : cfg_.carrierRowConvergence.traceNodes) {
            if (node < 0 || node >= mesh_.numNodes())
                continue;
            const auto& term = terms[static_cast<std::size_t>(node)];
            const Real eScale = scaleFor(term.electronFluxAbsSum, term.electronRecombination, term.electronImpact);
            const Real hScale = scaleFor(term.holeFluxAbsSum, term.holeRecombination, term.holeImpact);
            const Real eRatio = eScale > 0.0 ? std::abs(term.electronResidual) / eScale : 0.0;
            const Real hRatio = hScale > 0.0 ? std::abs(term.holeResidual) / hScale : 0.0;
            out << event << ',' << iteration << ',' << residualNorm << ',' << node << ','
                << unpacked.psi(static_cast<int>(node)) * potentialScale << ','
                << unpacked.phin(static_cast<int>(node)) * potentialScale << ','
                << unpacked.phip(static_cast<int>(node)) * potentialScale << ','
                << n(static_cast<int>(node)) << ',' << p(static_cast<int>(node)) << ','
                << term.electronResidual << ',' << eScale << ',' << eRatio << ','
                << term.electronFlux << ',' << term.electronRecombination << ',' << term.electronImpact << ','
                << term.holeResidual << ',' << hScale << ',' << hRatio << ','
                << term.holeFlux << ',' << term.holeRecombination << ',' << term.holeImpact << '\n';
        }
    };
    const bool closureAuditEnabled = !cfg_.globalContinuityClosure.auditJsonlFile.empty();
    auto writeClosureAudit = [&](nlohmann::json record) {
        if (!closureAuditEnabled) return;
        const std::filesystem::path path(cfg_.globalContinuityClosure.auditJsonlFile);
        if (!path.parent_path().empty()) std::filesystem::create_directories(path.parent_path());
        std::ofstream out(path, std::ios::app);
        if (!out) throw std::runtime_error("Cannot open global continuity audit: " + path.string());
        record["schema_version"] = 1;
        record["restoration_jacobian"] = cfg_.globalContinuityClosure.restorationJacobian;
        record["restoration_physical_rows_only"] = cfg_.globalContinuityClosure.restorationPhysicalRowsOnly;
        out << record.dump() << '\n';
    };
    auto auditReplacementRows = [&](int iteration, const VectorXd& beforeX,
                                    const VectorXd& beforeR, const VectorXd& afterX,
                                    const VectorXd& afterR) {
        if (!closureAuditEnabled || cfg_.globalContinuityClosure.linearSystemStabilization !=
            "replace_free_row_sum") return;
        std::vector<bool> ec(N, false), hc(N, false);
        for (Index node : electronContactNodes) ec[node] = true;
        for (Index node : holeContactNodes) hc[node] = true;
        const auto selected = selectGlobalContinuityReplacementRows(SparseMatrixd{}, N, ec, hc);
        const auto beforeN = assembler.electronDensity(beforeX);
        const auto beforeP = assembler.holeDensity(beforeX);
        const auto afterN = assembler.electronDensity(afterX);
        const auto afterP = assembler.holeDensity(afterX);
        for (int carrier = 0; carrier < 2; ++carrier) {
            const int row = selected[carrier];
            if (row < 0) continue;
            const int node = row - (carrier + 1) * N;
            auto rank = [&](const VectorXd& residual) {
                int value = 1;
                for (int i = 0; i < N; ++i)
                    if (std::abs(residual((carrier + 1) * N + i)) > std::abs(residual(row))) ++value;
                return value;
            };
            const Real ni = assembler.intrinsicDensity()[node];
            const Real density = carrier == 0 ? afterN(node) : afterP(node);
            const auto& position = mesh_.nodes()[node];
            writeClosureAudit({{"event", "replacement_row"}, {"iteration", iteration},
                {"carrier", carrier == 0 ? "electron" : "hole"}, {"row_index", row},
                {"node_id", node}, {"x_m", scaling.unitSystem.internalLengthToMeters(position.x)},
                {"y_m", scaling.unitSystem.internalLengthToMeters(position.y)},
                {"density_before_internal", carrier == 0 ? beforeN(node) : beforeP(node)},
                {"density_after_internal", density}, {"intrinsic_density_internal", ni},
                {"density_below_intrinsic", density < ni},
                {"residual_before", beforeR(row)}, {"residual_after", afterR(row)},
                {"rank_before", rank(beforeR)}, {"rank_after", rank(afterR)},
                {"top10_before", rank(beforeR) <= 10}, {"top10_after", rank(afterR) <= 10}});
        }
    };
    auto shouldWriteLocalUpdateTrace = [&](int iteration) {
        if (!cfg_.localUpdateDiagnostics.enabled ||
            cfg_.localUpdateDiagnostics.csvFile.empty() ||
            cfg_.localUpdateDiagnostics.nodes.empty()) {
            return false;
        }
        if (iteration <= cfg_.localUpdateDiagnostics.firstIterations)
            return true;
        return iteration % std::max(1, cfg_.localUpdateDiagnostics.everyIterations) == 0;
    };
    auto writeLocalUpdateTraceCsv = [&](int iteration,
                                        const VectorXd& state,
                                        const VectorXd& currentResidual,
                                        const SparseMatrixd& jacobian,
                                        const VectorXd& rawStep,
                                        const VectorXd& cappedStep,
                                        const VectorXd& rawLinearResidual,
                                        const VectorXd& cappedLinearResidual,
                                        const LineSearchResult& lineSearchResult,
                                        const VectorXd& auditBaseLow) {
        if (!shouldWriteLocalUpdateTrace(iteration))
            return;
        ScopedPerformanceTimer diagnosticTimer("newton.local_update_diagnostics");
        const std::filesystem::path path(cfg_.localUpdateDiagnostics.csvFile);
        if (!path.parent_path().empty())
            std::filesystem::create_directories(path.parent_path());
        const bool writeHeader = !std::filesystem::exists(path);
        std::ofstream out(path, std::ios::app);
        if (writeHeader) {
            out << "iteration,node_id,carrier,row_index,line_search_accepted,line_search_attempts,"
                << "reported_damping,selected_damping,best_rejected_candidate,"
                << "qf_reference_V,state_increment_V,state_physical_qf_V,residual,rhs,"
                << "jacobian_diagonal,row_weight,raw_linear_step_V,capped_step_V,applied_step_V,"
                << "raw_linear_residual,capped_linear_residual,selected_trial_residual,"
                << "raw_linear_residual_l2,raw_linear_residual_inf,"
                << "capped_linear_residual_l2,capped_linear_residual_inf,"
                << "current_psi_block,current_electron_block,current_hole_block,"
                << "raw_predicted_psi_block,raw_predicted_electron_block,raw_predicted_hole_block,"
                << "capped_predicted_psi_block,capped_predicted_electron_block,capped_predicted_hole_block,"
                << "selected_psi_block,selected_electron_block,selected_hole_block,"
                << "raw_step_l2,capped_step_l2,applied_step_l2,"
                << "qf_capped_dofs,qf_max_cap_delta_V,"
                << "current_electron_free_sum,current_hole_free_sum,"
                << "selected_electron_free_sum,selected_hole_free_sum,"
                << "qf_update_limit_V,qf_update_limit_minority_V,max_update,"
                << "carrier_regularization_scale,carrier_diagonal_floor_enabled,"
                << "carrier_diagonal_floor_scale,jacobian_inf_norm,raw_step_inf_norm,"
                << "rhs_inf_norm,raw_linear_relative_residual_inf,"
                << "raw_linear_backward_error_inf,raw_linear_componentwise_backward_error,"
                << "componentwise_max_row,componentwise_max_linear_residual,"
                << "componentwise_max_denominator,componentwise_max_rhs,"
                << "selected_coordinate_change_V,selected_high_change_V,low_before_internal,low_after_internal,"
                << "selected_writeback_error_V,complete_coordinate_change_available\n";
        }
        VectorXd appliedStep = VectorXd::Zero(state.size());
        VectorXd selectedResidual = currentResidual;
        Real selectedDamping = 0.0;
        if (lineSearchResult.accepted) {
            appliedStep = lineSearchResult.x - state;
            selectedResidual = lineSearchResult.residual;
            selectedDamping = lineSearchResult.damping;
        } else if (lineSearchResult.bestRejectedCandidate) {
            appliedStep = lineSearchResult.bestRejectedX - state;
            selectedResidual = lineSearchResult.bestRejectedResidual;
            selectedDamping = lineSearchResult.bestRejectedDamping;
        }
        // Rejected split candidates do not retain their low state. Never label
        // their high-only difference a complete applied coordinate change.
        const bool fullChangeAvailable=(lineSearchResult.accepted || lineSearchResult.bestRejectedCandidate) &&
            (!splitRuntime || lineSearchResult.accepted);
        const VectorXd fullChange=(splitRuntime && lineSearchResult.accepted)
            ? splitRuntime->coordinateDelta(lineSearchResult.x,state,auditBaseLow) : appliedStep;
        const VectorXd auditAfterLow=(splitRuntime && lineSearchResult.accepted)?splitRuntime->low():VectorXd{};
        const Real rawLinearResidualInf = rawLinearResidual.size() > 0
            ? rawLinearResidual.lpNorm<Eigen::Infinity>() : 0.0;
        const Real cappedLinearResidualInf = cappedLinearResidual.size() > 0
            ? cappedLinearResidual.lpNorm<Eigen::Infinity>() : 0.0;
        const ResidualBlockNormValue currentBlocks =
            ResidualNorm::computeBlocks(currentResidual, mesh_.numNodes());
        const ResidualBlockNormValue rawPredictedBlocks =
            ResidualNorm::computeBlocks(rawLinearResidual, mesh_.numNodes());
        const ResidualBlockNormValue cappedPredictedBlocks =
            ResidualNorm::computeBlocks(cappedLinearResidual, mesh_.numNodes());
        const ResidualBlockNormValue selectedBlocks =
            ResidualNorm::computeBlocks(selectedResidual, mesh_.numNodes());
        int qfCappedDofs = 0;
        Real qfMaxCapDelta_V = 0.0;
        for (int row = N; row < 3 * N; ++row) {
            const Real difference = std::abs(rawStep(row) - cappedStep(row));
            const Real scale = std::max(
                {Real{1.0}, std::abs(rawStep(row)), std::abs(cappedStep(row))});
            if (difference > 64.0 * std::numeric_limits<Real>::epsilon() * scale)
                ++qfCappedDofs;
            qfMaxCapDelta_V = std::max(
                qfMaxCapDelta_V, difference * potentialScale);
        }
        const auto currentFreeSums = freeCarrierResidualSums(currentResidual);
        const auto selectedFreeSums = freeCarrierResidualSums(selectedResidual);
        VectorXd rowAbsSums = VectorXd::Zero(jacobian.rows());
        VectorXd componentDenominator = currentResidual.cwiseAbs();
        for (int column = 0; column < jacobian.outerSize(); ++column) {
            for (SparseMatrixd::InnerIterator entry(jacobian, column); entry; ++entry) {
                const Real magnitude = std::abs(entry.value());
                rowAbsSums(entry.row()) += magnitude;
                componentDenominator(entry.row()) += magnitude * std::abs(rawStep(entry.col()));
            }
        }
        const Real jacobianInf = rowAbsSums.maxCoeff();
        const Real rawStepInf = rawStep.lpNorm<Eigen::Infinity>();
        const Real rhsInf = currentResidual.lpNorm<Eigen::Infinity>();
        const auto safeRatio = [](Real numerator, Real denominator) {
            return denominator > 0.0 ? numerator / denominator
                : (numerator == 0.0 ? 0.0 : std::numeric_limits<Real>::infinity());
        };
        Real componentBackwardError = 0.0;
        int componentMaxRow = 0;
        for (int row = 0; row < rawLinearResidual.size(); ++row) {
            const Real candidate =
                safeRatio(std::abs(rawLinearResidual(row)), componentDenominator(row));
            if (candidate > componentBackwardError) {
                componentBackwardError = candidate;
                componentMaxRow = row;
            }
        }
        out << std::setprecision(17);
        for (Index node : cfg_.localUpdateDiagnostics.nodes) {
            if (node < 0 || node >= mesh_.numNodes())
                continue;
            for (int carrierBlock = 1; carrierBlock <= 2; ++carrierBlock) {
                const int row = carrierBlock * N + static_cast<int>(node);
                const bool electron = carrierBlock == 1;
                const Real reference = electron
                    ? assembler.electronQuasiFermiReferenceAt(node)
                    : assembler.holeQuasiFermiReferenceAt(node);
                const Real stateIncrement = state(row) * potentialScale;
                const Real rowWeight = row < activeRowWeights.size()
                    ? activeRowWeights(row) : 1.0;
                out << iteration << ',' << node << ','
                    << (electron ? "electron" : "hole") << ',' << row << ','
                    << (lineSearchResult.accepted ? 1 : 0) << ','
                    << lineSearchResult.attempts << ',' << lineSearchResult.damping << ','
                    << selectedDamping << ','
                    << (lineSearchResult.bestRejectedCandidate ? 1 : 0) << ','
                    << reference << ',' << stateIncrement << ','
                    << reference + stateIncrement << ','
                    << currentResidual(row) << ',' << -currentResidual(row) << ','
                    << jacobian.coeff(row, row) << ',' << rowWeight << ','
                    << rawStep(row) * potentialScale << ','
                    << cappedStep(row) * potentialScale << ','
                    << appliedStep(row) * potentialScale << ','
                    << rawLinearResidual(row) << ','
                    << cappedLinearResidual(row) << ','
                    << selectedResidual(row) << ','
                    << rawLinearResidual.norm() << ',' << rawLinearResidualInf << ','
                    << cappedLinearResidual.norm() << ',' << cappedLinearResidualInf << ','
                    << currentBlocks.psi << ',' << currentBlocks.phin << ','
                    << currentBlocks.phip << ',' << rawPredictedBlocks.psi << ','
                    << rawPredictedBlocks.phin << ',' << rawPredictedBlocks.phip << ','
                    << cappedPredictedBlocks.psi << ',' << cappedPredictedBlocks.phin << ','
                    << cappedPredictedBlocks.phip << ',' << selectedBlocks.psi << ','
                    << selectedBlocks.phin << ',' << selectedBlocks.phip << ','
                    << rawStep.norm() << ',' << cappedStep.norm() << ','
                    << appliedStep.norm() << ',' << qfCappedDofs << ','
                    << qfMaxCapDelta_V << ','
                    << static_cast<Real>(currentFreeSums[0]) << ','
                    << static_cast<Real>(currentFreeSums[1]) << ','
                    << static_cast<Real>(selectedFreeSums[0]) << ','
                    << static_cast<Real>(selectedFreeSums[1]) << ','
                    << cfg_.quasiFermiUpdateLimit_V << ','
                    << cfg_.quasiFermiUpdateLimitMinority_V << ','
                    << cfg_.maxUpdate << ',' << cfg_.carrierRegularizationScale << ','
                    << (cfg_.carrierDiagonalFloor.enabled ? 1 : 0) << ','
                    << cfg_.carrierDiagonalFloor.scale << ',' << jacobianInf << ','
                    << rawStepInf << ',' << rhsInf << ','
                    << safeRatio(rawLinearResidualInf, rhsInf) << ','
                    << safeRatio(rawLinearResidualInf, jacobianInf * rawStepInf + rhsInf) << ','
                    << componentBackwardError << ',' << componentMaxRow << ','
                    << rawLinearResidual(componentMaxRow) << ','
                    << componentDenominator(componentMaxRow) << ','
                    << -currentResidual(componentMaxRow) << ',';
                if(fullChangeAvailable)out<<fullChange(row)*potentialScale;
                out<<','<<appliedStep(row)*potentialScale<<',';
                if(auditBaseLow.size()==state.size())out<<auditBaseLow(row);
                out<<',';
                if(auditAfterLow.size()==state.size())out<<auditAfterLow(row);
                out<<',';
                if(fullChangeAvailable)out<<(fullChange(row)-selectedDamping*cappedStep(row))*potentialScale;
                out<<','<<fullChangeAvailable<<'\n';
            }
        }
    };
    auto finishConverged = [&](const std::string& reason,
                               const VectorXd& state,
                               const VectorXd& residual,
                               int iterations,
                               Real norm,
                               const NewtonCarrierRowConvergenceEvaluation& rowEval,
                               const NewtonGlobalContinuityClosureEvaluation& globalEval) {
        updateBestAcceptedIterate(state, residual, iterations, norm);
        result.converged = true;
        result.iters = iterations;
        result.finalResidualNorm = norm;
        result.convergenceReason = reason;
        result.finalBlockNorms = blockResidualInfo(residual, mesh_.numNodes());
        result.finalCarrierRowConvergence = rowEval;
        result.finalGlobalContinuityClosure = globalEval;
        result.solution = makeSolution(assembler, state, iterations);
        writeCarrierRowDiagnosticCsv(rowEval, iterations, reason);
        writeCarrierRowTraceCsv(state, rowEval, iterations, norm, reason);
    };
    const auto contactMajorityQfAcceptsFloor = [&](const VectorXd& state,
                                                    int iterations) {
        if (cfg_.poissonLineSearchStallContactMajorityQfDropLimit_V <= 0.0)
            return true;
        const DDSolution floorSolution =
            makeSolution(assembler, state, iterations);
        const Real drop = maxContactMajorityQuasiFermiDrop(floorSolution);
        return std::isfinite(drop) &&
            drop <= cfg_.poissonLineSearchStallContactMajorityQfDropLimit_V;
    };

    auto retryAfterCarrierRowRecovery = [&](const VectorXd& state,
                                            int iterations,
                                            const NewtonCarrierRowConvergenceEvaluation& rowEval)
        -> std::optional<NewtonResult> {
        if (cfg_.carrierRowRecovery.mode == "off" || cfg_.carrierRowRecovery.maxAttempts <= 0 ||
            cfg_.carrierRowRecovery.maxCycles <= 0 || !rowEval.enabled || rowEval.satisfied ||
            rowEval.violations.empty()) {
            return std::nullopt;
        }
        DDSolution base = makeSolution(assembler, state, iterations);
        std::vector<NewtonCarrierRowConvergenceViolation> blockingRows;
        for (const auto& row : rowEval.violations)
            if (row.blocksAcceptance) blockingRows.push_back(row);
        NewtonCarrierRowRecoveryResult recovery = recoverCarrierRowsWithGummelDensity(
            mesh_, matdb_, doping_, contactBiases_, cfg_, base, blockingRows,
            cfg_.carrierRowRecovery, contactSpecs_);
        if (!recovery.attempted ||
            (recovery.electronRowsUpdated == 0 && recovery.holeRowsUpdated == 0)) {
            return std::nullopt;
        }
        NewtonConfig retryCfg = cfg_;
        retryCfg.carrierRowRecovery.maxCycles = cfg_.carrierRowRecovery.maxCycles - 1;
        retryCfg.warmStart = true;
        NewtonSolver retrySolver(
            mesh_, matdb_, doping_, contactBiases_, retryCfg, fixedCharges_, sheetCharges_,
            contactSpecs_);
        NewtonResult retried = retrySolver.solve(recovery.solution);
        // A recovery retry is part of this solve. Keep all accepted Newton
        // updates in the public work count, including those before recovery.
        retried.iters += iterations;
        retried.solution.iters = retried.iters;
        std::vector<NewtonIterationInfo> combinedTrace = result.trace;
        combinedTrace.insert(
            combinedTrace.end(),
            retried.trace.begin(),
            retried.trace.end());
        retried.trace = std::move(combinedTrace);
        if (retried.carrierRowRecovery.attempted) {
            recovery.electronRowsUpdated += retried.carrierRowRecovery.electronRowsUpdated;
            recovery.holeRowsUpdated += retried.carrierRowRecovery.holeRowsUpdated;
            recovery.densityPasses += retried.carrierRowRecovery.densityPasses;
            recovery.cyclesAttempted += retried.carrierRowRecovery.cyclesAttempted;
            recovery.densityConverged = recovery.densityConverged &&
                retried.carrierRowRecovery.densityConverged;
            recovery.maxDensityRelativeChange = std::max(
                recovery.maxDensityRelativeChange,
                retried.carrierRowRecovery.maxDensityRelativeChange);
            recovery.maxCarrierDensityRatio = std::max(
                recovery.maxCarrierDensityRatio,
                retried.carrierRowRecovery.maxCarrierDensityRatio);
            recovery.maxPsiDelta_V = std::max(
                recovery.maxPsiDelta_V,
                retried.carrierRowRecovery.maxPsiDelta_V);
            recovery.solution = retried.carrierRowRecovery.solution;
        }
        retried.carrierRowRecovery = recovery;
        return retried;
    };


    if (cfg_.verbose) {
        const ResidualBlockNormValue blocks = ResidualNorm::computeBlocks(r, mesh_.numNodes());
        emitVerboseLine(
            "Newton iter 0 residual=" + std::to_string(initialNorm) +
            " step=0 damping=0 blocks=(" +
            std::to_string(blocks.psi) + "," +
            std::to_string(blocks.phin) + "," +
            std::to_string(blocks.phip) + ")");
    }

    NewtonCarrierRowConvergenceEvaluation initialRowEval = carrierRowEval(x);
    NewtonGlobalContinuityClosureEvaluation initialGlobalEval = globalClosureEval(x);
    // A closure-filter run compares all trial iterates against one physical
    // current scale for this bias point. Recomputing the denominator after
    // every accepted step creates a moving target while contact current is
    // being rebalanced, so freeze it from the supplied restart state.
    activeGlobalElectronScale = std::max(
        {std::abs(initialGlobalEval.electron.contactFlux),
         std::abs(initialGlobalEval.electron.integratedSource),
         cfg_.globalContinuityClosure.sourceFloor});
    activeGlobalHoleScale = std::max(
        {std::abs(initialGlobalEval.hole.contactFlux),
         std::abs(initialGlobalEval.hole.integratedSource),
         cfg_.globalContinuityClosure.sourceFloor});
    bool hasBestFeasibleIterate =
        carrierRowsAcceptConvergence(initialRowEval) &&
        globalClosureAcceptsConvergence(initialGlobalEval);
    VectorXd bestFeasibleX = x;
    VectorXd bestFeasibleR = r;
    int bestFeasibleIters = 0;
    Real bestFeasibleNorm = initialNorm;
    NewtonCarrierRowConvergenceEvaluation bestFeasibleRowEval = initialRowEval;
    NewtonGlobalContinuityClosureEvaluation bestFeasibleGlobalEval = initialGlobalEval;
    NewtonIterationInfo initialTrace;
    initialTrace.iter = 0;
    initialTrace.residualNorm = initialNorm;
    initialTrace.relativeResidualNorm = 1.0;
    initialTrace.contactMajorityQfDrop =
        contactMajorityQfBranchDrop(x, 0);
    initialTrace.lineSearchAccepted = true;
    initialTrace.event = "initial";
    initialTrace.carrierRowConvergence = initialRowEval;
    fillNewtonIterationResidualTrace(
        initialTrace, x, r, activeRowWeights, mesh_.numNodes(), assembler,
        cfg_.diagnostics);
    detail::NewtonTrendStop trendStop;
    unsigned linearCaptureSequence = 0;
    std::string pendingTrendStop;
#include "NewtonShadowCapture.inl"
    auto writeProgress = [&](const NewtonIterationInfo& info,
                             const NewtonGlobalContinuityClosureEvaluation& closure,
                             const VectorXd& actualDelta,
                             const VectorXd& rawDirection,
                             const VectorXd& cappedDirection) {
        if (cfg_.progressDirectory.empty()) return;
        ScopedPerformanceTimer snapshotTimer("newton.progress_snapshot");
        const std::filesystem::path folder(cfg_.progressDirectory);
        std::filesystem::create_directories(folder);
        const auto stem = folder / ("iteration_" + std::to_string(info.iter));
        const auto statePath = stem.string() + ".h5";
        const auto jsonPath = stem.string() + ".json";
        if (std::filesystem::exists(statePath) || std::filesystem::exists(jsonPath))
            throw std::runtime_error("Refusing to overwrite Newton progress evidence");
        nlohmann::json doc = {{"schema", "vela.newton_progress.v2"},
            {"qualified", false}, {"iteration", info.iter}, {"event", info.event},
            {"elapsed_s", std::chrono::duration<double>(std::chrono::steady_clock::now()-progressStarted).count()},
            {"residual_norm", info.residualNorm}, {"raw_direction_norm", rawDirection.norm()},
            {"capped_direction_norm", cappedDirection.norm()}, {"potential_scale_V",potentialScale},
            {"applied_update_norm", info.stepNorm}, {"alpha", info.dampingFactor},
            {"line_search_attempts", info.lineSearchAttempts},
            {"blocks", {{"psi",info.blockResiduals.psi},{"phin",info.blockResiduals.phin},{"phip",info.blockResiduals.phip}}},
            {"row_max_ratio",info.carrierRowConvergence.maxRatio},
            {"electron_closure_ratio",closure.electron.ratio}, {"hole_closure_ratio",closure.hole.ratio},
            {"state_file",statePath}, {"violations",nlohmann::json::array()}};
        if (cfg_.bankRose.enabled) {
            doc["bank_rose"] = {{"not_damped", cfg_.bankRose.notDamped},
                {"active", info.iter > cfg_.bankRose.notDamped},
                {"trials", nlohmann::json::array()}};
            for (const auto& trial : info.lineSearchHistory)
                doc["bank_rose"]["trials"].push_back({{"K", trial.bankRoseK},
                    {"alpha", trial.damping}, {"residual_norm", trial.residualNorm},
                    {"target_norm", trial.targetResidualNorm}, {"accepted", trial.accepted},
                    {"reason", trial.rejectionReason}});
        }
        for (const auto& row : info.carrierRowConvergence.violations)
            doc["violations"].push_back({{"node",row.nodeId},{"carrier",row.carrier},
                {"residual",row.residual},{"scale",row.scale},{"ratio",row.ratio},
                {"density_m3",row.carrierDensity_m3}});
        for (int block=0;block<3;++block) {
            Eigen::Index index=0;
            const Real peak=actualDelta.segment(block*N,N).cwiseAbs().maxCoeff(&index);
            doc["actual_update_blocks"][std::to_string(block)]={{"node",index},{"max_abs_internal",peak}};
            const Real rawPeak=rawDirection.segment(block*N,N).cwiseAbs().maxCoeff(&index);
            doc["raw_direction_blocks"][std::to_string(block)]={{"node",index},{"max_abs_internal",rawPeak}};
        }
        int clipped=0,roundedAway=0;
        for(int i=0;i<x.size();++i) {
            if(rawDirection[i]!=cappedDirection[i]) ++clipped;
            if(info.dampingFactor*cappedDirection[i]!=0. && actualDelta[i]==0.) ++roundedAway;
        }
        doc["cap_changed_dofs"]=clipped;doc["requested_nonzero_but_actual_zero_dofs"]=roundedAway;
        if (cfg_.diagnosticStopPolicy == "row_trend_v1") {
            detail::NewtonTrendSample sample;
            sample.iteration=info.iter; sample.alpha=info.dampingFactor;
            sample.rawDirection=rawDirection.norm();
            for (const auto& row:info.carrierRowConvergence.violations) {
                const int offset=row.carrier=="electron" ? 0 : 3;
                sample.rows[offset]+=1;
                sample.rows[offset+1]+=std::max(0.0,std::log10(row.ratio/cfg_.carrierRowConvergence.epsRow));
                sample.rows[offset+2]=std::max(sample.rows[offset+2],row.ratio);
            }
            sample.gates[0]=std::min(info.residualNorm/cfg_.abstol,
                ResidualNorm::relative(info.residualNorm,initialNorm)/cfg_.reltol);
            auto closureRatio=[&](const NewtonGlobalContinuityCarrierClosure& c) {
                if (!closure.enforced || c.satisfied) return 0.0;
                return c.qualified ? c.ratio/cfg_.globalContinuityClosure.tolerance :
                    std::abs(c.mismatch)/cfg_.globalContinuityClosure.absoluteTolerance;
            };
            sample.gates[1]=closureRatio(closure.electron);
            sample.gates[2]=closureRatio(closure.hole);
            if (cfg_.contactMajorityQfBranchDropLimit_V>0)
                sample.gates[3]=info.contactMajorityQfDrop/cfg_.contactMajorityQfBranchDropLimit_V;
            pendingTrendStop=trendStop.observe(sample);
            doc["trend_stop"]={{"policy",cfg_.diagnosticStopPolicy},{"rows_N_E_max",sample.rows},
                {"gates_primary_eclosure_hclosure_qf",sample.gates},
                {"consecutive_stalled_windows",trendStop.consecutiveWindows()},
                {"pending_reason",pendingTrendStop},{"success_checks_have_priority",true}};
        }
        auto metadata = activeDDStateArchiveMetadata() ? *activeDDStateArchiveMetadata() : nlohmann::json::object();
        metadata["state_role"]="newton_iteration_diagnostic";
        metadata["qualified"]=false;
        DDStateArchiveScope scope(std::move(metadata));
        appendShadow(doc, info.iter, rawDirection, cappedDirection, info.dampingFactor, info, closure);
        writeDDSolutionState(statePath, makeSolution(assembler,x,info.iter),cfg_.inputScaling);
        // Unique files: a hard kill can leave an incomplete final file, never corrupt a prior snapshot.
        std::ofstream stream(jsonPath); stream << doc.dump(2) << '\n'; stream.flush();
        if (!stream) throw std::runtime_error("Newton progress write failed");
    };
    writeProgress(initialTrace, initialGlobalEval, VectorXd::Zero(x.size()),
                  VectorXd::Zero(x.size()),VectorXd::Zero(x.size()));
    result.trace.push_back(std::move(initialTrace));
    writeCarrierRowTraceCsv(x, initialRowEval, 0, initialNorm, "initial");
    const bool initialBlockAbsoluteConverged =
        cfg_.blockAbsoluteConvergence.mode == "enforce" &&
        blockAbsoluteConvergenceSatisfied(r);
    const bool initialPrimaryToleranceConverged =
        initialBlockAbsoluteConverged ||
        (cfg_.blockAbsoluteConvergence.mode == "off" &&
         initialNorm <= cfg_.abstol);
    if (initialPrimaryToleranceConverged &&
        carrierRowsAcceptConvergence(initialRowEval) &&
        globalClosureAcceptsConvergence(initialGlobalEval) &&
        contactMajorityQfBranchAccepts(x, 0)) {
        finishConverged(
            initialBlockAbsoluteConverged
                ? "initial_block_abstol"
                : "initial_abstol",
            x, r, 0, initialNorm,
            initialRowEval, initialGlobalEval);
        return result;
    }
    if (initialNorm <= cfg_.stallResidualFloor &&
        blockAbsoluteConvergenceSatisfied(r) &&
        carrierRowsAcceptConvergence(initialRowEval) &&
        globalClosureAcceptsConvergence(initialGlobalEval) &&
        contactMajorityQfBranchAccepts(x, 0) &&
        contactMajorityQfAcceptsFloor(x, 0)) {
        finishConverged(
            "initial_stall_residual_floor", x, r, 0, initialNorm,
            initialRowEval, initialGlobalEval);
        return result;
    }
    if (initialPrimaryToleranceConverged && initialRowEval.enforced &&
        !initialRowEval.satisfied) {
        writeCarrierRowDiagnosticCsv(
            initialRowEval, 0, "carrier_row_convergence_initial_abstol_rejected");
        writeCarrierRowTraceCsv(
            x, initialRowEval, 0, initialNorm,
            "carrier_row_convergence_initial_abstol_rejected");
        if (auto recovered = retryAfterCarrierRowRecovery(x, 0, initialRowEval))
            return *recovered;
    }
    std::unique_ptr<LinearSolver> localLinearSolver;
    if (!cfg_.sequentialLinearSolver) localLinearSolver = std::make_unique<LinearSolver>();
    LinearSolver& linearSolver = cfg_.sequentialLinearSolver
        ? *cfg_.sequentialLinearSolver : *localLinearSolver;
    LineSearchConfig lscfg;
    lscfg.enabled = cfg_.lineSearch;
    lscfg.initialDamping = cfg_.dampingFactor;
    lscfg.recordHistory = cfg_.diagnostics;
    BacktrackingLineSearch lineSearch(lscfg);
    BankRoseDamping bankRose(cfg_.bankRose);

    // Stall-recovery threshold: when the damped Newton step cannot reduce the
    // residual but the residual already sits at or below this normalized floor,
    // the state is effectively solved (the line search is fighting numerical
    // noise) and convergence is reported instead of failing.
    const Real stallResidualFloor = cfg_.stallResidualFloor;


    Real quasiFermiTrustRegionMultiplier = 1.0;
    auto capConfiguredStep = [&](VectorXd& candidateStep,
                                 const SparseMatrixd& jacobian,
                                 const VectorXd& residual) {
        NewtonConfig activeLimits = cfg_;
        activeLimits.quasiFermiUpdateLimit_V *= quasiFermiTrustRegionMultiplier;
        activeLimits.quasiFermiUpdateLimitMinority_V *=
            quasiFermiTrustRegionMultiplier;
        applyConfiguredStepCapsAndPoissonRecorrection(
            candidateStep, jacobian, residual, activeLimits,
            N, potentialScale, doping_);
    };
    auto capConfiguredQfOnly = [&](VectorXd& candidateStep) {
        NewtonConfig activeLimits = cfg_;
        activeLimits.quasiFermiUpdateLimit_V *= quasiFermiTrustRegionMultiplier;
        activeLimits.quasiFermiUpdateLimitMinority_V *=
            quasiFermiTrustRegionMultiplier;
        applyConfiguredQuasiFermiStepCaps(
            candidateStep, activeLimits, N, potentialScale, doping_);
    };
    auto limitPopulationStep = [&](VectorXd& direction) {
        if(cfg_.populationStepFraction==0.)return;
        const auto f=population_step::frame(assembler,x,direction,bcs);
        const auto bound=population_step::relativeFractionToBoundary(
            f.relativeN,f.relativeP,f.active,cfg_.populationStepFraction);
        direction*=bound.alpha;
        if(cfg_.diagnostics)std::clog<<"global_population_step factor="<<std::setprecision(17)
            <<bound.alpha<<" limiting_node="<<bound.limitingNode
            <<" limiting_carrier="<<bound.limitingCarrier<<'\n';
    };

    if (closureAuditEnabled && cfg_.globalContinuityClosure.roundoffAudit) {
        auto audit = auditGlobalContinuityRoundoff(assembler, x, bcs,
            cfg_.globalContinuityClosure, mesh_.numEdges());
        audit["stage"] = "initial";
        writeClosureAudit(std::move(audit));
    }
    auditReplacementRows(0, x, r, x, r);
    VectorXd acceptedX = x;
    VectorXd acceptedR = r;
    int acceptedIters = 0;
    NewtonGlobalContinuityClosureEvaluation activeGlobalEval =
        initialGlobalEval;

    int quasiFermiRecenters = 0;

    for (int iter = 1; iter <= cfg_.maxIter; ++iter) {
        experimental::CacheAuditScope::iteration(iter);
        ScopedPerformanceTimer iterationTimer("newton.iteration");
        if (cfg_.softTimeLimitSeconds > 0 &&
            std::chrono::duration<double>(std::chrono::steady_clock::now()-progressStarted).count() >= cfg_.softTimeLimitSeconds) {
            result.converged=false;
            result.solution=makeSolution(assembler,x,acceptedIters);
            result.iters=acceptedIters;
            result.finalResidualNorm=residualNormFn(r);
            result.finalBlockNorms=result.trace.back().blockResiduals;
            result.finalCarrierRowConvergence=result.trace.back().carrierRowConvergence;
            result.finalGlobalContinuityClosure=activeGlobalEval;
            result.failureDiagnostics.failureReason="soft_time_limit";
            return result;
        }
        {
            ScopedPerformanceTimer timer("newton.row_weights");
            activeRowWeights = continuityRowWeights(
                assembler, x, bcs, cfg_.continuityRowScaling,
                cfg_.continuityRowScaling.enabled ? &continuityAt(x) : nullptr);
        }
        std::filesystem::path linearCaptureFolder;
        VectorXd captureReferences;
        if (cfg_.captureLinearSystem) {
            linearCaptureFolder = std::filesystem::path(cfg_.progressDirectory) /
                ("linear_" + std::to_string(++linearCaptureSequence));
            if (!std::filesystem::create_directory(linearCaptureFolder))
                throw std::runtime_error("Refusing to overwrite Newton linear capture directory");
            captureReferences = VectorXd::Zero(x.size());
            for (int i=0;i<N;++i) {
                captureReferences(N+i)=assembler.electronQuasiFermiReferenceAt(i);
                captureReferences(2*N+i)=assembler.holeQuasiFermiReferenceAt(i);
            }
            std::ofstream metadata(linearCaptureFolder/"identity.json");
            metadata.exceptions(std::ios::badbit|std::ios::failbit);
            metadata << nlohmann::json{{"schema","vela.newton_linear_capture.v1"},
                {"iteration",iter},{"sequence",linearCaptureSequence},{"potential_scale_V",potentialScale},
                {"qualified",false},{"regularization",cfg_.carrierRegularizationScale},
                {"stabilization",cfg_.globalContinuityClosure.linearSystemStabilization}}.dump(2);
        }
        const auto captureVectors = [&](const char* name, const VectorXd& state,
                                       const VectorXd& residual, const VectorXd& direction) {
            if (cfg_.captureLinearSystem)
                detail::captureNewtonVectors((linearCaptureFolder/name).string(),state,residual,direction,captureReferences);
        };
        SparseMatrixd J;
        experimental::AssemblyPopulationCapture capturedPopulation;
        {
            ScopedPerformanceTimer timer("newton.jacobian");
            experimental::AssemblyPopulationCaptureScope populationScope(
                experimental::NewtonCaptureScope::hasCapacity() && cfg_.jacobian != "finite_difference"
                    ? &capturedPopulation : nullptr);
            J = (cfg_.jacobian == "finite_difference")
                ? assembler.finiteDifferenceJacobian(x, bcs, cfg_.finiteDifferenceStep)
                : assembler.assembleJacobian(x, bcs);
            if (cfg_.captureLinearSystem)
                detail::captureNewtonMatrix((linearCaptureFolder/"physical.bin").string(),J);
            addCarrierRowRegularization(J, N, cfg_.carrierRegularizationScale, bcs);
        }
        if (cfg_.captureLinearSystem) {
            detail::captureNewtonMatrix((linearCaptureFolder/"regularized.bin").string(),J);
            SparseMatrixd diagnosticMatrix=J; VectorXd diagnosticRhs=-r;
            if (cfg_.globalContinuityClosure.linearSystemStabilization=="replace_free_row_sum")
                stabilizeGlobalContinuityLinearSystem(diagnosticMatrix,diagnosticRhs,N,electronContactNodes,holeContactNodes);
            detail::captureNewtonMatrix((linearCaptureFolder/"closure_system.bin").string(),diagnosticMatrix);
            captureVectors("assembled.csv",x,r,diagnosticRhs);
        }
        VectorXd step;
        experimental::NewtonAuditScope::system(iter,x,r,J,activeRowWeights);
        experimental::NewtonCaptureScope::record([&](auto& capture) {
            if (capture.iterations.size() >= capture.limit) {
                capture.truncated = true;
                return;
            }
            experimental::NewtonCapturedIteration item;
            item.iteration = iter;
            item.x = x;
            item.residual = r;
            item.rowWeights = activeRowWeights;
            item.jacobian = J;
            item.population = std::move(capturedPopulation);
            capture.iterations.push_back(std::move(item));
        });
        try {
            if (cfg_.globalContinuityClosure.linearSystemStabilization ==
                "replace_free_row_sum") {
                ScopedPerformanceTimer timer(
                    "newton.global_continuity_linear_stabilization");
                step = solveGlobalContinuityStabilizedSystem(
                    linearSolver,
                    J,
                    -r,
                    N,
                    electronContactNodes,
                    holeContactNodes);
            } else {
                step = solveNewtonLinearSystem(J, r, activeRowWeights, cfg_, linearSolver);
            }
            if (cfg_.linearFactorRefinementSteps > 0) {
                ScopedPerformanceTimer timer("newton.guarded_factor_refinement");
                // Audit the actual equations, including the closure replacement.
                // The unmodified initial direction is still the usual Woodbury/direct solve.
                SparseMatrixd solvedMatrix=J;
                VectorXd solvedRhs=-r;
                if (cfg_.globalContinuityClosure.linearSystemStabilization=="replace_free_row_sum")
                    stabilizeGlobalContinuityLinearSystem(solvedMatrix,solvedRhs,N,electronContactNodes,holeContactNodes);
                const auto audit=slot_population::refineWithFactors(
                    solvedMatrix,solvedRhs,step,potentialScale,N,cfg_.linearFactorRefinementSteps,
                    [&](const VectorXd& rhs){return linearSolver.solve(solvedMatrix,rhs);});
                std::cout << "VELA_LINEAR_FACTOR_AUDIT " << nlohmann::json{
                    {"iteration",iter},{"dimension",solvedMatrix.rows()},
                    {"stabilization",cfg_.globalContinuityClosure.linearSystemStabilization},
                    {"corrections",audit.sweeps},{"before_mixed",audit.before.mixedRatio},
                    {"after_mixed",audit.after.mixedRatio},{"block_normwise",audit.after.blockNormwise},
                    {"constraint_error_V",audit.after.constraintV},{"passed",audit.after.accepted}
                }.dump() << std::endl;
                if (!audit.after.accepted)
                    throw std::runtime_error("guarded linear factor refinement exhausted");
            }
            step = refineNewtonStep(J, r, activeRowWeights, cfg_, linearSolver,
                                    std::move(step), CorrectionPolicy::RowScaled);
        } catch (const std::runtime_error&) {
            NewtonIterationInfo failedTrace;
            failedTrace.iter = iter;
            failedTrace.residualNorm = residualNormFn(r);
            failedTrace.relativeResidualNorm =
                ResidualNorm::relative(failedTrace.residualNorm, initialNorm);
            failedTrace.lineSearchAccepted = false;
            failedTrace.event = "linear_solve_failed";
            failedTrace.carrierRowConvergence = carrierRowEval(x);
            fillNewtonIterationResidualTrace(
                failedTrace, x, r, activeRowWeights, mesh_.numNodes(), assembler,
                cfg_.diagnostics);
            result.trace.push_back(std::move(failedTrace));
            result.finalResidualNorm = residualNormFn(acceptedR);
            result.iters = acceptedIters;
            result.solution = makeSolution(assembler, acceptedX, acceptedIters);
            result.failureDiagnostics = buildFailureDiagnostics(
                mesh_,
                doping_,
                assembler,
                acceptedX,
                acceptedR,
                "linear_solve_failed",
                iter,
                result.finalResidualNorm,
                0.0,
                0.0,
                0,
                {});
            if (cfg_.verbose) {
                emitVerboseErrorLine(
                    "Newton failed at iter " + std::to_string(iter) +
                    ": residual=" + std::to_string(residualNormFn(r)) +
                    " damping=0 step=0 (linear solve failed)");
                printFailureDiagnostics(result.failureDiagnostics);
            }
            if (cfg_.returnBestFeasibleOnFailure && hasBestFeasibleIterate) {
                result.iters = bestFeasibleIters;
                result.finalResidualNorm = bestFeasibleNorm;
                result.finalBlockNorms = blockResidualInfo(
                    bestFeasibleR, mesh_.numNodes());
                result.finalCarrierRowConvergence = bestFeasibleRowEval;
                result.finalGlobalContinuityClosure = bestFeasibleGlobalEval;
                result.solution = makeSolution(
                    assembler, bestFeasibleX, bestFeasibleIters);
            }
            return result;
        }

        captureVectors("linear.csv",x,r,step);
        if (shadowCapture) {
            SparseMatrixd auditedMatrix = J;
            VectorXd auditedRhs = -r;
            const bool closureReplaced =
                cfg_.globalContinuityClosure.linearSystemStabilization == "replace_free_row_sum";
            if (closureReplaced)
                stabilizeGlobalContinuityLinearSystem(auditedMatrix, auditedRhs, N,
                    electronContactNodes, holeContactNodes);
            else if (cfg_.continuityRowScaling.enabled) {
                auditedMatrix = leftScaleRows(auditedMatrix, activeRowWeights);
                auditedRhs = auditedRhs.cwiseProduct(activeRowWeights).eval();
            }
            shadowSolvedLinear = shadow_convergence::linearQuality(auditedMatrix, -auditedRhs, step);
            shadowSolvedLinear["matrix_identity"] =
                "returned-coordinate solve equations before exact Dirichlet update; not eliminated PARDISO CSR";
            shadowSolvedLinear["closure_replacement"] = closureReplaced;
            shadowSolvedLinear["continuity_row_scaling"] = !closureReplaced && cfg_.continuityRowScaling.enabled;
            shadowSolvedLinear["linear_equilibration"] = cfg_.linearEquilibration.mode;
            shadowSolvedLinear["configured_regularization"] = cfg_.carrierRegularizationScale;
        }
        experimental::NewtonAuditScope::direction(iter,step);
        experimental::NewtonCaptureScope::record([&](auto& capture) {
            if (capture.truncated || capture.iterations.empty()) return;
            auto& item = capture.iterations.back();
            item.linearDirection = step;
            item.hasLinearDirection = true;
        });

        // These rows are exact identity equations. A sparse direct solve can
        // pollute their zero update with tiny roundoff, creating artificial
        // merit decreases after all physical rows have reached their floor.
        if (cfg_.exactDirichletUpdates) {
            for (const auto& [node, value] : bcs.psi)
                step(static_cast<int>(node)) = -r(static_cast<int>(node));
            for (const auto& [node, value] : bcs.phin)
                step(N + static_cast<int>(node)) = -r(N + static_cast<int>(node));
            for (const auto& [node, value] : bcs.phip)
                step(2 * N + static_cast<int>(node)) = -r(2 * N + static_cast<int>(node));
        }
        const VectorXd rawStep = step;
        captureVectors("raw.csv",x,r,rawStep);
        if (shadowCapture) {
            shadowLinear = shadow_convergence::linearQuality(J, r, rawStep);
            shadowLinear["matrix_identity"] = "pre_closure_replacement J, post_constraint; configured regularization";
            shadowLinear["factorized_system_quality"] =
                shadow_convergence::unavailable("internal eliminated/equilibrated factorization coordinates not captured; see solved_equation_quality");
        }
        const VectorXd rawLinearResidual = J * rawStep + r;
        {
            ScopedPerformanceTimer timer("newton.update_constraints");
            capConfiguredStep(step, J, r);
        }
        if (cfg_.globalContinuityClosure.feasibilityRestoration ==
            "linear_qf_projection") {
            ScopedPerformanceTimer timer(
                "newton.global_continuity_feasibility_restoration");
            VectorXd restoredStep = step;
            if (restoreGlobalContinuityLinearizedStep(
                    restoredStep, J, r, N,
                    electronContactNodes, holeContactNodes)) {
                // The unconstrained rank-2 correction can be large when the
                // two terminal modes are weakly observable. Apply a configured
                // fraction and then reapply the physical QF bounds; this is an
                // inexact restoration that the nonlinear filter must accept.
                step += cfg_.globalContinuityClosure.feasibilityRestorationFactor *
                    (restoredStep - step);
                capConfiguredQfOnly(step);
            }
        }
        limitPopulationStep(step);
        captureVectors("processed.csv",x,r,step);
        VectorXd cappedLinearResidual = J * step + r;
        Real stepNorm = step.norm();
        const Real residualNormBeforeStep = residualNormFn(r);

        const ResidualBlockNormValue currentFilterBlocks =
            ResidualNorm::computeBlocks(r, mesh_.numNodes());
        ResidualBlockNormValue predictedFilterBlocks =
            ResidualNorm::computeBlocks(cappedLinearResidual, mesh_.numNodes());
        const auto closureResidualRatios = [&](const VectorXd& residual) {
            const auto sums = freeCarrierResidualSums(residual);
            return std::array<Real, 2>{
                std::abs(static_cast<Real>(sums[0])) /
                    std::max(activeGlobalElectronScale, Real{1.0e-300}),
                std::abs(static_cast<Real>(sums[1])) /
                    std::max(activeGlobalHoleScale, Real{1.0e-300})};
        };
        const std::array<Real, 2> currentClosureRatios = closureResidualRatios(r);
        std::array<Real, 2> predictedClosureRatios =
            closureResidualRatios(cappedLinearResidual);
        const auto blockFilterAccept = [&](const VectorXd& candidateResidual,
                                           Real alpha) {
            if (cfg_.lineSearchMode != "block_filter" &&
                cfg_.lineSearchMode != "block_closure_filter")
                return false;
            const ResidualBlockNormValue candidateBlocks =
                ResidualNorm::computeBlocks(candidateResidual, mesh_.numNodes());
            const Real current[3] = {
                currentFilterBlocks.psi,
                currentFilterBlocks.phin,
                currentFilterBlocks.phip};
            const Real predicted[3] = {
                predictedFilterBlocks.psi,
                predictedFilterBlocks.phin,
                predictedFilterBlocks.phip};
            const Real candidate[3] = {
                candidateBlocks.psi,
                candidateBlocks.phin,
                candidateBlocks.phip};
            const Real scales[3] = {
                residualScales.psi,
                residualScales.phin,
                residualScales.phip};
            const Real weights[3] = {
                residualWeights.psi,
                residualWeights.phin,
                residualWeights.phip};
            const bool absoluteBlocksEnforced =
                cfg_.blockAbsoluteConvergence.mode == "enforce";
            const Real ceilings[3] = {
                cfg_.blockAbsoluteConvergence.psiResidualCeiling,
                cfg_.blockAbsoluteConvergence.electronResidualCeiling,
                cfg_.blockAbsoluteConvergence.holeResidualCeiling};
            bool carrierImproved = false;
            bool anyImproved = false;
            bool anyActiveImproved = false;
            for (int block = 0; block < 3; ++block) {
                if (weights[block] <= 0.0)
                    continue;
                const Real floor = std::max(
                    cfg_.abstol * scales[block], Real{1.0e-300});
                // An already-qualified block is allowed to move inside its
                // authoritative absolute ceiling while another block is being
                // corrected.  Using only its often sub-ULP initial norm as the
                // envelope makes a Poisson boundary update impossible even
                // though the carrier block remains converged.
                Real envelopeBaseline = absoluteBlocksEnforced
                    ? std::max({scales[block], floor, ceilings[block]})
                    : std::max(scales[block], floor);
                if (cfg_.lineSearchMode == "block_closure_filter")
                    envelopeBaseline = std::max(envelopeBaseline, current[block]);
                const Real envelope = cfg_.residualFilterEnvelopeFactor *
                    envelopeBaseline;
                if (!std::isfinite(candidate[block]) ||
                    candidate[block] > envelope) {
                    return false;
                }
                // A trust-region-limited Newton direction predicts only a
                // fraction of the full residual reduction.  Scale the
                // sufficient-decrease target by that directional linear
                // prediction instead of assuming J*dx = -F after limiting.
                const Real predictedDecrease = std::max(
                    current[block] - predicted[block], Real{0.0});
                const Real required = current[block] -
                    cfg_.residualFilterGamma * alpha * predictedDecrease;
                const bool improved = candidate[block] <= required;
                anyImproved = anyImproved || improved;
                if (block > 0)
                    carrierImproved = carrierImproved || improved;
                const bool active = !absoluteBlocksEnforced ||
                    current[block] > ceilings[block];
                anyActiveImproved = anyActiveImproved || (active && improved);
            }
            if (absoluteBlocksEnforced)
                return anyActiveImproved;
            const bool carrierBlocksEnabled =
                residualWeights.phin > 0.0 || residualWeights.phip > 0.0;
            const bool deviceImproved =
                carrierBlocksEnabled ? carrierImproved : anyImproved;
            if (cfg_.lineSearchMode == "block_filter")
                return deviceImproved;

            const std::array<Real, 2> candidateClosureRatios =
                closureResidualRatios(candidateResidual);
            const Real absoluteClosureTarget =
                cfg_.globalContinuityClosure.absoluteTolerance /
                std::max(cfg_.globalContinuityClosure.sourceFloor, Real{1.0e-300});
            const Real closureTarget = std::max(
                cfg_.globalContinuityClosure.tolerance,
                absoluteClosureTarget);
            bool closureImproved = false;
            for (int carrier = 0; carrier < 2; ++carrier) {
                const Real envelope = cfg_.residualFilterEnvelopeFactor *
                    std::max(currentClosureRatios[carrier], closureTarget);
                if (!std::isfinite(candidateClosureRatios[carrier]) ||
                    candidateClosureRatios[carrier] > envelope) {
                    return false;
                }
                const Real predictedDecrease = std::max(
                    currentClosureRatios[carrier] -
                        predictedClosureRatios[carrier],
                    Real{0.0});
                const Real required = currentClosureRatios[carrier] -
                    cfg_.residualFilterGamma * alpha * predictedDecrease;
                closureImproved = closureImproved ||
                    candidateClosureRatios[carrier] <= required;
            }
            return deviceImproved || closureImproved;
        };

        const auto stableDecrease = [&](const VectorXd& trialResidual, Real) {
            if(cfg_.residualNorm=="l2")return stable_merit::compare(r,trialResidual).accepted;
            return stable_merit::compareBlocks(r,trialResidual,
                {residualScales.psi,residualScales.phin,residualScales.phip},
                {residualWeights.psi,residualWeights.phin,residualWeights.phip}).accepted;
        };
        const bool localRowCorrectionEligible =
            cfg_.lineSearchMode == "block_filter" &&
            cfg_.blockAbsoluteConvergence.mode == "enforce" &&
            cfg_.carrierRowConvergence.mode == "enforce" &&
            blockAbsoluteConvergenceSatisfied(r);
        const NewtonCarrierRowConvergenceEvaluation currentLocalRows =
            localRowCorrectionEligible ? carrierRowEval(x)
                                       : NewtonCarrierRowConvergenceEvaluation{};
        const auto runLineSearch = [&](const VectorXd& trialStep) {
            const VectorXd baseLow = splitRuntime ? splitRuntime->low() : VectorXd{};
            const auto populationFrame=cfg_.populationStepFraction>0.
                ? std::optional<population_step::Frame>(population_step::frame(assembler,x,trialStep,bcs))
                : std::nullopt;
            const auto candidateState = [&](Real alpha) -> VectorXd {
                if(populationFrame) {
                    const VectorXd mapped=population_step::finiteStep(assembler,*populationFrame,trialStep,alpha);
                    if(splitRuntime)return splitRuntime->candidate(x,mapped,1.,baseLow);
                    return x+mapped;
                }
                if (splitRuntime) return splitRuntime->candidate(x, trialStep, alpha, baseLow);
                return x + alpha * trialStep;
            };
            const auto decreaseAccept = [&](const VectorXd& candidateResidual,
                                            Real alpha) {
                // Profiling-only evidence for a full Newton step rejected
                // while the current absolute blocks are already qualified.
                // Observe both gates before deciding; never change acceptance.
                if (activePerformanceProfiler() && localRowCorrectionEligible &&
                    !currentLocalRows.satisfied && alpha == 1.0) {
                    const auto blocks = ResidualNorm::computeBlocks(
                        candidateResidual, mesh_.numNodes());
                    const auto rows = carrierRowEval(candidateState(1.0));
                    const std::string prefix = "newton.local_rows.full_step." +
                        std::to_string(iter) + ".";
                    observePerformanceValue(prefix + "psi", blocks.psi);
                    observePerformanceValue(prefix + "electron", blocks.phin);
                    observePerformanceValue(prefix + "hole", blocks.phip);
                    observePerformanceValue(prefix + "row_ratio", rows.maxRatio);
                    observePerformanceValue(prefix + "current_row_ratio", currentLocalRows.maxRatio);
                    observePerformanceValue(prefix + "block_qualified",
                        blockAbsoluteConvergenceSatisfied(candidateResidual) ? 1.0 : 0.0);
                }
                if (blockFilterAccept(candidateResidual, alpha))
                    return true;
                // Global blocks can already be qualified while a depleted
                // carrier row still needs correction. Preserve every absolute
                // ceiling and require local progress in that otherwise inactive
                // filter; reporting-only rows do not change the search.
                if (!localRowCorrectionEligible || currentLocalRows.satisfied ||
                    !blockAbsoluteConvergenceSatisfied(candidateResidual)) {
                    return false;
                }
                const VectorXd candidate = candidateState(alpha);
                if (!candidate.allFinite())
                    return false;
                const auto candidateRows = carrierRowEval(candidate);
                return std::isfinite(candidateRows.maxRatio) &&
                    candidateRows.maxRatio < currentLocalRows.maxRatio &&
                    candidateRows.maxRatio <=
                        (1.0 - cfg_.residualFilterGamma * alpha) *
                            currentLocalRows.maxRatio;
            };
            auto searched = cfg_.bankRose.enabled ? bankRose.search(
                iter, x, trialStep, r,
                [&](const VectorXd& candidate) { return assembler.residual(candidate, bcs); },
                [&](const VectorXd& candidate, const VectorXd&) {
                    return assembler.hasPositiveFiniteCarriers(candidate);
                }, residualNormFn,
                (splitRuntime||populationFrame) ? BacktrackingLineSearch::CandidateFunction(
                    [&](const VectorXd&, const VectorXd&, Real alpha) { return candidateState(alpha); })
                    : BacktrackingLineSearch::CandidateFunction{},
                cfg_.diagnostics) : lineSearch.search(
                x, trialStep, r,
                [&](const VectorXd& candidate) {
                    return assembler.residual(candidate, bcs);
                },
                [&](const VectorXd& candidate, const VectorXd&) {
                    return assembler.hasPositiveFiniteCarriers(candidate);
                },
                globalClosureLineSearchNorm,
                (cfg_.lineSearchMode == "block_filter" ||
                 cfg_.lineSearchMode == "block_closure_filter")
                    ? BacktrackingLineSearch::DecreaseAcceptFunction(decreaseAccept)
                    : (cfg_.stableMeritComparison
                        ? BacktrackingLineSearch::DecreaseAcceptFunction(stableDecrease)
                        : BacktrackingLineSearch::DecreaseAcceptFunction{}),
                (splitRuntime||populationFrame)?BacktrackingLineSearch::CandidateFunction([&](const VectorXd&,const VectorXd&,Real alpha){return candidateState(alpha);}):BacktrackingLineSearch::CandidateFunction{});
            if(splitRuntime) {
                if(searched.accepted)candidateState(searched.damping);
                else splitRuntime->setLow(baseLow);
            }
            return searched;
        };

        const auto bankRoseBeforeSearch = bankRose;
        const VectorXd auditBaseLow=(splitRuntime && shouldWriteLocalUpdateTrace(iter))?splitRuntime->low():VectorXd{};
        auto ls = runLineSearch(step);
        bool trustRegionContractedThisIteration = false;
        while (!ls.accepted &&
               cfg_.quasiFermiUpdateLimitMode == "uniform_trust_region" &&
               cfg_.quasiFermiTrustRegionShrinkFactor < 1.0 &&
               quasiFermiTrustRegionMultiplier >
                   cfg_.quasiFermiTrustRegionMinMultiplier * (1.0 + 1.0e-12)) {
            const Real contractedMultiplier = std::max(
                cfg_.quasiFermiTrustRegionMinMultiplier,
                quasiFermiTrustRegionMultiplier *
                    cfg_.quasiFermiTrustRegionShrinkFactor);
            if (!(contractedMultiplier < quasiFermiTrustRegionMultiplier))
                break;
            quasiFermiTrustRegionMultiplier = contractedMultiplier;
            trustRegionContractedThisIteration = true;
            step = rawStep;
            {
                ScopedPerformanceTimer timer("newton.update_constraints_retry");
                capConfiguredStep(step, J, r);
            }
            if (cfg_.globalContinuityClosure.feasibilityRestoration ==
                "linear_qf_projection") {
                VectorXd restoredStep = step;
                if (restoreGlobalContinuityLinearizedStep(
                        restoredStep, J, r, N, electronContactNodes,
                        holeContactNodes)) {
                    step +=
                        cfg_.globalContinuityClosure.feasibilityRestorationFactor *
                        (restoredStep - step);
                    capConfiguredQfOnly(step);
                }
            }
            limitPopulationStep(step);
            cappedLinearResidual = J * step + r;
            predictedFilterBlocks = ResidualNorm::computeBlocks(
                cappedLinearResidual, mesh_.numNodes());
            stepNorm = step.norm();
            ls = runLineSearch(step);
        }

        const bool trustRegionBoundaryActive =
            cfg_.quasiFermiUpdateLimitMode == "uniform_trust_region" &&
            stepNorm < rawStep.norm() * (1.0 - 1.0e-12);
        const Real predictedResidualNorm = residualNormFn(cappedLinearResidual);

        // A small damped correction can round to zero while other rows keep
        // making progress, producing a long line-search tail. Repartition the
        // same physical state, then rebuild residuals and retry the direction.
        // This is not an accepted Newton update and never accepts a loose gate.
        bool lostCarrierCorrection = false;
        if (cfg_.quasiFermiRecenterOnStall && quasiFermiRecenters < 8 &&
            cfg_.blockAbsoluteConvergence.mode == "enforce" &&
            currentFilterBlocks.psi <= cfg_.blockAbsoluteConvergence.psiResidualCeiling) {
            const Real alpha = ls.accepted ? ls.damping : 1.0;
            for (int block = 1; block <= 2 && !lostCarrierCorrection; ++block) {
                const auto& boundaries = block == 1 ? bcs.phin : bcs.phip;
                const Real ceiling = block == 1
                    ? cfg_.blockAbsoluteConvergence.electronResidualCeiling
                    : cfg_.blockAbsoluteConvergence.holeResidualCeiling;
                for (int i = 0; i < N; ++i) {
                    const int row = block * N + i;
                    const Real delta = alpha * step(row);
                    if (boundaries.count(static_cast<Index>(i)) == 0 &&
                        std::abs(r(row)) > ceiling / std::sqrt(static_cast<Real>(N)) &&
                        delta != 0.0 && x(row) + delta == x(row)) {
                        lostCarrierCorrection = true;
                        break;
                    }
                }
            }
        }
        if (lostCarrierCorrection) {
            // This search is discarded, not an accepted nonlinear update.
            bankRose = bankRoseBeforeSearch;
            ScopedPerformanceTimer recenterTimer("newton.qf_recenter");
            const bool auditRecenter = cfg_.localUpdateDiagnostics.enabled;
            const VectorXd beforeElectron = auditRecenter ? assembler.electronDensity(x) : VectorXd{};
            const VectorXd beforeHole = auditRecenter ? assembler.holeDensity(x) : VectorXd{};
            const VectorXd beforeResidual = auditRecenter ? r : VectorXd{};
            assembler.recenterQuasiFermiState(x);
            continuityTerms.clear();
            r = assembler.residual(x, bcs);
            if (auditRecenter) {
                const auto densityDifference = [](const VectorXd& before, const VectorXd& after) {
                    return ((after - before).cwiseAbs().array() /
                        before.cwiseAbs().array().max(1.0)).maxCoeff();
                };
                observePerformanceValue("newton.qf_recenter.electron_relative_change",
                    densityDifference(beforeElectron, assembler.electronDensity(x)));
                observePerformanceValue("newton.qf_recenter.hole_relative_change",
                    densityDifference(beforeHole, assembler.holeDensity(x)));
                observePerformanceValue("newton.qf_recenter.residual_absolute_change",
                    (r - beforeResidual).lpNorm<Eigen::Infinity>());
                observePerformanceValue("newton.qf_recenter.jacobian_relative_change",
                    (assembler.assembleJacobian(x, bcs) - J).norm() / std::max(1.0, J.norm()));
            }
            acceptedX = x;
            acceptedR = r;
            activeGlobalEval = globalClosureEval(x);
            ++quasiFermiRecenters;
            incrementPerformanceCounter("newton.qf_recenters");
            incrementPerformanceCounter("newton.qf_recenter_discarded_line_search_trials", ls.attempts);
            // Numeric factorization is performed again on the next iteration;
            // topology and physical bestSolution/history remain valid.
            --iter;
            continue;
        }
        writeLocalUpdateTraceCsv(
            iter, x, r, J, rawStep, step,
            rawLinearResidual, cappedLinearResidual, ls,auditBaseLow);
        experimental::NewtonAuditScope::search(iter,step,ls);
        experimental::NewtonCaptureScope::record([&](auto& capture) {
            if (capture.truncated || capture.iterations.empty()) return;
            auto& item = capture.iterations.back();
            item.protectedDirection = step;
            item.searched = ls;
            item.hasSearch = true;
        });

        if (!ls.accepted) {
            const Real stalledNorm = residualNormFn(acceptedR);
            // Effectively-solved state: the residual already sits at the
            // numerical floor, so the rejected step is only fighting noise.
            // Declaring convergence here avoids spurious failures when the
            // Newton iterate has already reached the achievable precision.
            const NewtonCarrierRowConvergenceEvaluation stalledRowEval = carrierRowEval(acceptedX);
            const NewtonGlobalContinuityClosureEvaluation stalledGlobalEval =
                globalClosureEval(acceptedX);
            const NewtonBlockResidualInfo stalledBlocks = blockResidualInfo(acceptedR, mesh_.numNodes());
            NewtonIterationInfo rejectedTrace;
            rejectedTrace.iter = iter;
            rejectedTrace.residualNorm = stalledNorm;
            rejectedTrace.relativeResidualNorm =
                ResidualNorm::relative(stalledNorm, initialNorm);
            rejectedTrace.contactMajorityQfDrop =
                contactMajorityQfBranchDrop(acceptedX, acceptedIters);
            rejectedTrace.rawStepNorm = stepNorm;
            rejectedTrace.stepNorm = 0.0;
            rejectedTrace.dampingFactor = ls.damping;
            rejectedTrace.lineSearchAttempts = ls.attempts;
            rejectedTrace.lineSearchAccepted = false;
            rejectedTrace.event = ls.failureReason.empty()
                ? "line_search_rejected"
                : ls.failureReason;
            rejectedTrace.carrierRowConvergence = stalledRowEval;
            if (cfg_.diagnostics)
                rejectedTrace.lineSearchHistory = ls.history;
            fillNewtonIterationResidualTrace(
                rejectedTrace,
                acceptedX,
                acceptedR,
                activeRowWeights,
                mesh_.numNodes(),
                assembler,
                cfg_.diagnostics);
            result.trace.push_back(std::move(rejectedTrace));
            const bool stalledBlockAbsoluteConverged =
                cfg_.blockAbsoluteConvergence.mode == "enforce" &&
                blockAbsoluteConvergenceSatisfied(acceptedR);
            if (stalledBlockAbsoluteConverged &&
                carrierRowsAcceptConvergence(stalledRowEval) &&
                globalClosureAcceptsConvergence(stalledGlobalEval) &&
                contactMajorityQfBranchAccepts(acceptedX, acceptedIters)) {
                finishConverged(
                    "block_abstol_line_search_stall", acceptedX, acceptedR,
                    acceptedIters, stalledNorm, stalledRowEval,
                    stalledGlobalEval);
                return result;
            }
            if (stalledNorm <= stallResidualFloor &&
                blockAbsoluteConvergenceSatisfied(acceptedR) &&
                carrierRowsAcceptConvergence(stalledRowEval) &&
                globalClosureAcceptsConvergence(stalledGlobalEval) &&
                contactMajorityQfBranchAccepts(acceptedX, acceptedIters) &&
                contactMajorityQfAcceptsFloor(acceptedX, acceptedIters)) {
                finishConverged("stall_residual_floor", acceptedX, acceptedR,
                                acceptedIters, stalledNorm, stalledRowEval,
                                stalledGlobalEval);
                return result;
            }
            const DDSolution stalledSolution = makeSolution(assembler, acceptedX, acceptedIters);
            const Real stalledContactMajorityQfDrop = maxContactMajorityQuasiFermiDrop(stalledSolution);
            Real bestRejectedContactMajorityQfDrop = std::numeric_limits<Real>::infinity();
            if (ls.bestRejectedCandidate) {
                const VectorXd oldLow=splitRuntime?splitRuntime->low():VectorXd{};
                if(splitRuntime)splitRuntime->candidate(x,step,ls.bestRejectedDamping,oldLow);
                const DDSolution bestRejectedSolution = makeSolution(assembler, ls.bestRejectedX, acceptedIters);
                bestRejectedContactMajorityQfDrop = maxContactMajorityQuasiFermiDrop(bestRejectedSolution);
                if(splitRuntime)splitRuntime->setLow(oldLow);
            }

            if (isPoissonLineSearchStall(ls, stalledBlocks, stalledNorm, stalledContactMajorityQfDrop, cfg_) &&
                blockAbsoluteConvergenceSatisfied(acceptedR) &&
                carrierRowsAcceptConvergence(stalledRowEval) &&
                globalClosureAcceptsConvergence(stalledGlobalEval) &&
                contactMajorityQfBranchAccepts(acceptedX, acceptedIters)) {
                finishConverged("poisson_line_search_stall_floor", acceptedX, acceptedR,
                                acceptedIters, stalledNorm, stalledRowEval,
                                stalledGlobalEval);
                return result;
            }
            if (isCarrierRowQualifiedLineSearchStall(
                    ls, stalledBlocks, stalledNorm,
                    stalledContactMajorityQfDrop, stalledRowEval, cfg_) &&
                blockAbsoluteConvergenceSatisfied(acceptedR) &&
                globalClosureAcceptsConvergence(stalledGlobalEval) &&
                contactMajorityQfBranchAccepts(acceptedX, acceptedIters)) {
                finishConverged(
                    "carrier_row_qualified_stall_floor",
                    acceptedX, acceptedR, acceptedIters, stalledNorm,
                    stalledRowEval, stalledGlobalEval);
                return result;
            }
            if (stalledRowEval.enforced && !stalledRowEval.satisfied) {
                writeCarrierRowDiagnosticCsv(
                    stalledRowEval, acceptedIters,
                    "carrier_row_convergence_line_search_rejected");
                writeCarrierRowTraceCsv(
                    acceptedX, stalledRowEval, acceptedIters, stalledNorm,
                    "carrier_row_convergence_line_search_rejected");
                if (auto recovered =
                        retryAfterCarrierRowRecovery(acceptedX, acceptedIters, stalledRowEval))
                    return *recovered;
            }
            result.finalResidualNorm = stalledNorm;
            result.iters = acceptedIters;
            result.finalBlockNorms = stalledBlocks;
            result.finalCarrierRowConvergence = stalledRowEval;
            result.finalGlobalContinuityClosure = stalledGlobalEval;
            result.solution = makeSolution(assembler, acceptedX, acceptedIters);
            const bool stalledBranchGuardSatisfied =
                contactMajorityQfBranchAccepts(acceptedX, acceptedIters);
            const std::string rejectedFailureReason =
                (stalledGlobalEval.enforced && !stalledGlobalEval.satisfied)
                    ? std::string("global_continuity_closure_line_search_rejected")
                    : (stalledRowEval.enforced && !stalledRowEval.satisfied)
                    ? std::string("carrier_row_convergence_line_search_rejected")
                    : (!stalledBranchGuardSatisfied)
                    ? std::string("contact_majority_qf_branch_guard_line_search_rejected")
                    : (cfg_.blockAbsoluteConvergence.mode == "enforce" &&
                       !blockAbsoluteConvergenceSatisfied(acceptedR))
                    ? std::string("block_absolute_convergence_line_search_rejected")
                    : (ls.failureReason.empty()
                        ? std::string("line_search_rejected")
                        : ls.failureReason);
            result.failureDiagnostics = buildFailureDiagnostics(
                mesh_,
                doping_,
                assembler,
                acceptedX,
                acceptedR,
                rejectedFailureReason,
                iter,
                result.finalResidualNorm,
                stepNorm,
                ls.damping,
                ls.attempts,
                ls.failureReason,
                stalledContactMajorityQfDrop,
                bestRejectedContactMajorityQfDrop,
                std::move(ls.history));
            if (cfg_.verbose) {
                emitVerboseErrorLine(
                    "Newton failed at iter " + std::to_string(iter) +
                    ": residual=" + std::to_string(ls.residualNorm) +
                    " damping=" + std::to_string(ls.damping) +
                    " step=" + std::to_string(stepNorm) +
                    " (line search rejected step; reason=" +
                    result.failureDiagnostics.failureReason + ")");
                printFailureDiagnostics(result.failureDiagnostics);
            }
            if (cfg_.returnBestFeasibleOnFailure && hasBestFeasibleIterate) {
                result.iters = bestFeasibleIters;
                result.finalResidualNorm = bestFeasibleNorm;
                result.finalBlockNorms = blockResidualInfo(
                    bestFeasibleR, mesh_.numNodes());
                result.finalCarrierRowConvergence = bestFeasibleRowEval;
                result.finalGlobalContinuityClosure = bestFeasibleGlobalEval;
                result.solution = makeSolution(
                    assembler, bestFeasibleX, bestFeasibleIters);
            }
            return result;
        }

        auditReplacementRows(iter, x, r, ls.x, ls.residual);
        captureVectors("selected.csv",ls.x,ls.residual,VectorXd(ls.x-x));
        const VectorXd progressDelta = cfg_.progressDirectory.empty() ? VectorXd{} : VectorXd(ls.x-x);
        x = ls.x;
        r = ls.residual;
        acceptedX = x;
        acceptedR = r;
        acceptedIters = iter;

        // Record the norm of the actually applied update (damped step) so that
        // per-iteration metrics are consistent with the accepted solution.
        const Real appliedStepNorm = ls.damping * stepNorm;
        const Real residualNorm = residualNormFn(r);
        updateBestAcceptedIterate(x, r, iter, residualNorm);
        if (cfg_.quasiFermiUpdateLimitMode == "uniform_trust_region" &&
            ls.damping < 1.0 - 1.0e-12 &&
            cfg_.quasiFermiTrustRegionShrinkFactor < 1.0) {
            quasiFermiTrustRegionMultiplier = std::max(
                cfg_.quasiFermiTrustRegionMinMultiplier,
                quasiFermiTrustRegionMultiplier *
                    cfg_.quasiFermiTrustRegionShrinkFactor);
        } else if (!trustRegionContractedThisIteration &&
            trustRegionBoundaryActive && ls.damping >= 1.0 - 1.0e-12 &&
            cfg_.quasiFermiTrustRegionGrowthFactor > 1.0 &&
            quasiFermiTrustRegionMultiplier <
                cfg_.quasiFermiTrustRegionMaxMultiplier) {
            const Real predictedDecrease =
                residualNormBeforeStep - predictedResidualNorm;
            const Real actualDecrease = residualNormBeforeStep - residualNorm;
            if (predictedDecrease >
                    std::numeric_limits<Real>::epsilon() *
                        std::max(residualNormBeforeStep, Real{1.0}) &&
                actualDecrease / predictedDecrease >=
                    cfg_.quasiFermiTrustRegionExpansionThreshold) {
                quasiFermiTrustRegionMultiplier = std::min(
                    cfg_.quasiFermiTrustRegionMaxMultiplier,
                    quasiFermiTrustRegionMultiplier *
                        cfg_.quasiFermiTrustRegionGrowthFactor);
            }
        }
        NewtonIterationInfo info;
        info.iter = iter;
        info.residualNorm = residualNorm;
        info.stepNorm = appliedStepNorm;
        info.dampingFactor = ls.damping;
        info.relativeResidualNorm = ResidualNorm::relative(residualNorm, initialNorm);
        info.contactMajorityQfDrop =
            contactMajorityQfBranchDrop(x, iter);
        info.rawStepNorm = stepNorm;
        info.lineSearchAttempts = ls.attempts;
        info.lineSearchAccepted = ls.accepted;
        info.event = "accepted_iteration";
        fillNewtonIterationResidualTrace(
            info, x, r, activeRowWeights, mesh_.numNodes(), assembler,
            cfg_.diagnostics);
        info.carrierRowConvergence = carrierRowEval(x);
        writeCarrierRowTraceCsv(x, info.carrierRowConvergence, iter, residualNorm, "iteration");
        if (cfg_.diagnostics)
            info.lineSearchHistory = std::move(ls.history);
        result.trace.push_back(info);
        result.history.push_back(std::move(info));
        const NewtonGlobalContinuityClosureEvaluation globalEval =
            globalClosureEval(x);
        activeGlobalEval = globalEval;
        writeProgress(result.history.back(), globalEval, progressDelta,rawStep,step);
        if (carrierRowsAcceptConvergence(
                result.history.back().carrierRowConvergence) &&
            globalClosureAcceptsConvergence(globalEval) &&
            (!hasBestFeasibleIterate || residualNorm < bestFeasibleNorm)) {
            hasBestFeasibleIterate = true;
            bestFeasibleX = x;
            bestFeasibleR = r;
            bestFeasibleIters = iter;
            bestFeasibleNorm = residualNorm;
            bestFeasibleRowEval = result.history.back().carrierRowConvergence;
            bestFeasibleGlobalEval = globalEval;
        }
        if (cfg_.verbose) {
            const NewtonBlockResidualInfo& blocks = result.history.back().blockResiduals;
            long double electronFreeResidualSum = 0.0L;
            long double holeFreeResidualSum = 0.0L;
            for (int i = 0; i < N; ++i) {
                const Index node = static_cast<Index>(i);
                if (bcs.phin.find(node) == bcs.phin.end())
                    electronFreeResidualSum +=
                        static_cast<long double>(r(N + i));
                if (bcs.phip.find(node) == bcs.phip.end())
                    holeFreeResidualSum +=
                        static_cast<long double>(r(2 * N + i));
            }
            const Real electronClosureScale = std::max(
                {std::abs(globalEval.electron.contactFlux),
                 std::abs(globalEval.electron.integratedSource),
                 cfg_.globalContinuityClosure.sourceFloor});
            const Real holeClosureScale = std::max(
                {std::abs(globalEval.hole.contactFlux),
                 std::abs(globalEval.hole.integratedSource),
                 cfg_.globalContinuityClosure.sourceFloor});
            emitVerboseLine(
                "Newton iter " + std::to_string(iter) +
                " residual=" + std::to_string(residualNorm) +
                " step=" + std::to_string(appliedStepNorm) +
                " damping=" + std::to_string(ls.damping) +
                " blocks=(" + std::to_string(blocks.psi) + "," +
                std::to_string(blocks.phin) + "," +
                std::to_string(blocks.phip) + ")" +
                " global_closure=(e=" +
                std::to_string(globalEval.electron.ratio) +
                ",h=" + std::to_string(globalEval.hole.ratio) +
                ",qualified=" +
                std::to_string(globalEval.electron.qualified ? 1 : 0) +
                "/" + std::to_string(globalEval.hole.qualified ? 1 : 0) +
                ",free_residual_ratio=" +
                std::to_string(std::abs(static_cast<Real>(electronFreeResidualSum)) /
                               electronClosureScale) +
                "/" +
                std::to_string(std::abs(static_cast<Real>(holeFreeResidualSum)) /
                               holeClosureScale) +
                ")");
        }

        const Real rel = result.history.back().relativeResidualNorm;
        const bool absoluteConverged = residualNorm <= cfg_.abstol;
        const bool relativeConverged = rel <= cfg_.reltol;
        const bool blockAbsoluteConverged =
            cfg_.blockAbsoluteConvergence.mode == "enforce" &&
            blockAbsoluteConvergenceSatisfied(r);
        const bool primaryToleranceConverged =
            blockAbsoluteConverged ||
            (cfg_.blockAbsoluteConvergence.mode == "off" &&
             (absoluteConverged || relativeConverged));
        const NewtonCarrierRowConvergenceEvaluation& rowEval =
            result.history.back().carrierRowConvergence;
        if (primaryToleranceConverged &&
            carrierRowsAcceptConvergence(rowEval) &&
            globalClosureAcceptsConvergence(globalEval) &&
            contactMajorityQfBranchAccepts(x, iter)) {
            finishConverged(
                blockAbsoluteConverged
                    ? "block_abstol"
                    : (absoluteConverged ? "abstol" : "reltol"),
                x,
                r,
                iter,
                residualNorm,
                rowEval,
                globalEval);
            return result;
        }
        if (cfg_.carrierRowQualifiedStallAcceptance &&
            rowEval.enforced && rowEval.satisfied &&
            residualNorm <= stallResidualFloor &&
            blockAbsoluteConvergenceSatisfied(r) &&
            contactMajorityQfBranchAccepts(x, iter) &&
            globalClosureAcceptsConvergence(globalEval)) {
            const DDSolution floorSolution =
                makeSolution(assembler, x, iter);
            const Real contactMajorityQfDrop =
                maxContactMajorityQuasiFermiDrop(floorSolution);
            if (cfg_.poissonLineSearchStallContactMajorityQfDropLimit_V <= 0.0 ||
                (std::isfinite(contactMajorityQfDrop) &&
                 contactMajorityQfDrop <=
                     cfg_.poissonLineSearchStallContactMajorityQfDropLimit_V)) {
                finishConverged(
                    "carrier_row_qualified_residual_floor", x, r, iter,
                    residualNorm, rowEval, globalEval);
                return result;
            }
        }
        if (cfg_.diagnosticStopPolicy == "row_trend_v1" &&
            (!pendingTrendStop.empty() || iter>=cfg_.maxIter)) {
            // All original success checks above have priority; snapshots already saved.
            result.converged=false;
            result.solution=makeSolution(assembler,x,acceptedIters);
            result.iters=acceptedIters;
            result.finalResidualNorm=residualNorm;
            result.finalBlockNorms=result.history.back().blockResiduals;
            result.finalCarrierRowConvergence=rowEval;
            result.finalGlobalContinuityClosure=globalEval;
            result.failureDiagnostics.failureReason=pendingTrendStop.empty()
                ? "iteration_limit" : pendingTrendStop;
            return result;
        }
    }

    result.iters = acceptedIters;
    result.finalResidualNorm = residualNormFn(acceptedR);
    result.solution = makeSolution(assembler, acceptedX, acceptedIters);
    const NewtonCarrierRowConvergenceEvaluation finalRowEval = carrierRowEval(acceptedX);
    const NewtonGlobalContinuityClosureEvaluation& finalGlobalEval =
        activeGlobalEval;
    result.finalBlockNorms = blockResidualInfo(acceptedR, mesh_.numNodes());
    result.finalCarrierRowConvergence = finalRowEval;
    result.finalGlobalContinuityClosure = finalGlobalEval;
    const Real finalContactMajorityQfDrop =
        maxContactMajorityQuasiFermiDrop(result.solution);
    const bool finalContactMajorityQfAcceptsFloor =
        cfg_.poissonLineSearchStallContactMajorityQfDropLimit_V <= 0.0 ||
        (std::isfinite(finalContactMajorityQfDrop) &&
         finalContactMajorityQfDrop <=
             cfg_.poissonLineSearchStallContactMajorityQfDropLimit_V);
    if (result.finalResidualNorm <= stallResidualFloor &&
        blockAbsoluteConvergenceSatisfied(acceptedR) &&
        carrierRowsAcceptConvergence(finalRowEval) &&
        globalClosureAcceptsConvergence(finalGlobalEval) &&
        contactMajorityQfBranchAccepts(acceptedX, acceptedIters) &&
        finalContactMajorityQfAcceptsFloor) {
        finishConverged("max_iter_stall_residual_floor", acceptedX, acceptedR,
                        acceptedIters, result.finalResidualNorm, finalRowEval,
                        finalGlobalEval);
        return result;
    }

    // Closure is a property of the converged device state, not a required
    // invariant of its Newton path.  When explicitly requested, apply one
    // bounded minimum-norm QF restoration only after the device residual has
    // reached its accepted numerical floor.  Nonlinear backtracking accepts
    // the correction only when closure, carrier rows, and the device floor all
    // pass simultaneously.
    if (cfg_.globalContinuityClosure.feasibilityRestoration ==
            "final_linear_qf_projection" &&
        result.finalResidualNorm <= stallResidualFloor &&
        carrierRowsAcceptConvergence(finalRowEval) &&
        finalGlobalEval.enforced && !finalGlobalEval.satisfied) {
        SparseMatrixd finalJacobian;
        {
            ScopedPerformanceTimer timer(
                "newton.final_global_continuity_restoration_jacobian");
            finalJacobian = (cfg_.jacobian == "finite_difference")
                ? assembler.finiteDifferenceJacobian(
                    acceptedX, bcs, cfg_.finiteDifferenceStep)
                : assembler.assembleJacobian(acceptedX, bcs);
            if (cfg_.globalContinuityClosure.restorationJacobian == "physical") {
                if (cfg_.jacobian != "finite_difference")
                    finalJacobian = assembler.assembleJacobian(acceptedX, bcs, false);
            } else {
                addCarrierRowRegularization(finalJacobian, N, cfg_.carrierRegularizationScale, bcs);
            }
        }
        SparseMatrixd physicalJacobian;
        if (closureAuditEnabled)
            physicalJacobian = cfg_.jacobian == "finite_difference"
                ? assembler.finiteDifferenceJacobian(acceptedX, bcs, cfg_.finiteDifferenceStep)
                : assembler.assembleJacobian(acceptedX, bcs, false);
        auto stepNorms = [](const VectorXd& value) {
            return nlohmann::json{{"l2", value.norm()}, {"linf", value.lpNorm<Eigen::Infinity>()}};
        };
        auto closureJson = [](const NewtonGlobalContinuityClosureEvaluation& value) {
            auto carrier = [](const NewtonGlobalContinuityCarrierClosure& c) {
                return nlohmann::json{{"mismatch", c.mismatch}, {"mode", c.qualified ? "relative" : "absolute"},
                    {"satisfied", c.satisfied}, {"contact_flux", c.contactFlux},
                    {"integrated_source", c.integratedSource}, {"ratio", c.ratio}};
            };
            return nlohmann::json{{"electron", carrier(value.electron)}, {"hole", carrier(value.hole)}};
        };
        auto blocksJson = [&](const VectorXd& value) {
            const auto blocks = ResidualNorm::computeBlocks(value, mesh_.numNodes());
            return nlohmann::json{{"psi", blocks.psi}, {"electron", blocks.phin}, {"hole", blocks.phip}};
        };
        const Real idealAlphaLower = globalContinuityIdealAlphaLowerBound(
            finalGlobalEval, cfg_.globalContinuityClosure);
        VectorXd correction = VectorXd::Zero(acceptedX.size());
        nlohmann::json projection;
        std::vector<CoupledDDCarrierTermDiagnostic> physicalRows;
        if (cfg_.globalContinuityClosure.restorationPhysicalRowsOnly)
            physicalRows = assembler.carrierContinuityEquationTermDiagnostics(acceptedX, {});
        const bool projected = restoreGlobalContinuityLinearizedStep(
            correction, finalJacobian, acceptedR, N, electronContactNodes, holeContactNodes,
            closureAuditEnabled ? &projection : nullptr,
            cfg_.globalContinuityClosure.restorationPhysicalRowsOnly ? &physicalRows : nullptr);
        if (closureAuditEnabled)
            writeClosureAudit({{"event", "final_restoration_trigger"}, {"iteration", acceptedIters},
                {"initial_closure", closureJson(finalGlobalEval)}, {"projection", projection},
                {"raw_step", stepNorms(VectorXd::Zero(acceptedX.size()))},
                {"projected_step", stepNorms(correction)}, {"initial_blocks", blocksJson(acceptedR)},
                {"initial_scalar_residual", result.finalResidualNorm},
                {"initial_carrier_rows_satisfied", carrierRowsAcceptConvergence(finalRowEval)},
                {"ideal_alpha_lower_bound", idealAlphaLower},
                {"carrier_diagonal_floor_enabled", cfg_.carrierDiagonalFloor.enabled},
                {"carrier_diagonal_floor_scale", cfg_.carrierDiagonalFloor.scale},
                {"carrier_regularization_scale", cfg_.carrierRegularizationScale},
                {"rejection_reason", projected ? "none" : "projection_failed"}});
        if (projected) {
            const VectorXd projectedCorrection = correction;
            capConfiguredQfOnly(correction);
            nlohmann::json cappedDofs = nlohmann::json::array();
            Real maxOverLimit = 0;
            if (closureAuditEnabled) {
                for (int row = N; row < 3 * N; ++row) {
                    if (correction(row) == projectedCorrection(row)) continue;
                    const Real over = std::abs(projectedCorrection(row) - correction(row)) * potentialScale;
                    maxOverLimit = std::max(maxOverLimit, over);
                    cappedDofs.push_back({{"node_id", row % N}, {"carrier", row < 2 * N ? "electron" : "hole"},
                        {"over_limit_V", over}});
                }
            }
            const Real correctionNorm = correction.norm();
            Real damping =
                cfg_.globalContinuityClosure.feasibilityRestorationFactor;
            const VectorXd restorationLow=splitRuntime?splitRuntime->low():VectorXd{};
            for (int trial = 0; trial < 13; ++trial, damping *= 0.5) {
                const VectorXd candidateX = splitRuntime
                    ? splitRuntime->candidate(acceptedX,correction,damping,restorationLow)
                    : VectorXd(acceptedX + damping * correction);
                const VectorXd candidateR = assembler.residual(
                    candidateX, bcs);
                const Real candidateNorm = residualNormFn(candidateR);
                // Audit every trial, even those rejected by the scalar gate.
                if (!closureAuditEnabled && (!std::isfinite(candidateNorm) || candidateNorm > stallResidualFloor))
                    continue;
                const NewtonCarrierRowConvergenceEvaluation candidateRowEval = std::isfinite(candidateNorm)
                    ? carrierRowEval(candidateX) : NewtonCarrierRowConvergenceEvaluation{};
                const NewtonGlobalContinuityClosureEvaluation candidateGlobalEval = std::isfinite(candidateNorm)
                    ? globalClosureEval(candidateX) : NewtonGlobalContinuityClosureEvaluation{};
                const std::string rejection = !std::isfinite(candidateNorm) ? "nonfinite_residual"
                    : candidateNorm > stallResidualFloor ? "device_floor"
                    : !blockAbsoluteConvergenceSatisfied(candidateR) ? "block_absolute_convergence"
                    : !carrierRowsAcceptConvergence(candidateRowEval) ? "carrier_rows"
                    : !globalClosureAcceptsConvergence(candidateGlobalEval) ? "global_closure"
                    : !contactMajorityQfBranchAccepts(candidateX, acceptedIters) ? "contact_qf_branch"
                    : !contactMajorityQfAcceptsFloor(candidateX, acceptedIters) ? "contact_qf_floor"
                    : "accepted";
                if (closureAuditEnabled) {
                    const VectorXd applied = candidateX - acceptedX;
                    const VectorXd nominal = damping * correction;
                    std::vector<int> lostRows;
                    for (int row = N; row < 3 * N; ++row)
                        if (nominal(row) != 0.0 && applied(row) == 0.0) lostRows.push_back(row);
                    std::sort(lostRows.begin(), lostRows.end(), [&](int left, int right) {
                        if (std::abs(nominal(left)) != std::abs(nominal(right)))
                            return std::abs(nominal(left)) > std::abs(nominal(right));
                        return left < right;
                    });
                    nlohmann::json largestLost = nlohmann::json::array();
                    for (std::size_t i = 0; i < std::min<std::size_t>(8, lostRows.size()); ++i) {
                        const int row = lostRows[i];
                        largestLost.push_back({{"node_id", row % N},
                            {"carrier", row < 2 * N ? "electron" : "hole"},
                            {"state", acceptedX(row)}, {"nominal_delta", nominal(row)},
                            {"directional_ulp", std::abs(std::nextafter(acceptedX(row),
                                std::copysign(std::numeric_limits<Real>::infinity(), nominal(row))) - acceptedX(row))}});
                    }
                    auto predict = [&](const SparseMatrixd& matrix, const VectorXd& direction) {
                        return globalContinuityLinearizedSums(matrix, acceptedR, direction, N,
                            electronContactNodes, holeContactNodes);
                    };
                    const auto zeroSums = predict(finalJacobian, VectorXd::Zero(acceptedX.size()));
                    const auto physicalSums = predict(physicalJacobian, applied);
                    const std::array<Real, 2> predictedMismatch{
                        finalGlobalEval.electron.mismatch - (physicalSums[0] - zeroSums[0]),
                        finalGlobalEval.hole.mismatch - (physicalSums[1] - zeroSums[1])};
                    writeClosureAudit({{"event", "final_restoration_trial"}, {"iteration", acceptedIters},
                        {"trial", trial}, {"alpha", damping}, {"ideal_alpha_lower_bound", idealAlphaLower},
                        {"ideal_linear_infeasible", damping < idealAlphaLower},
                        {"initial_free_sums", zeroSums}, {"predicted_projected_free_sums", predict(finalJacobian, projectedCorrection)},
                        {"predicted_capped_free_sums", predict(finalJacobian, correction)},
                        {"predicted_nominal_free_sums", predict(finalJacobian, damping * correction)},
                        {"predicted_applied_free_sums", predict(finalJacobian, applied)},
                        {"physical_predicted_applied_free_sums", physicalSums},
                        {"free_sum_inferred_mismatch", predictedMismatch},
                        {"contact_source_vs_free_sum_gap", {
                            candidateGlobalEval.electron.mismatch + freeCarrierResidualSums(candidateR)[0],
                            candidateGlobalEval.hole.mismatch + freeCarrierResidualSums(candidateR)[1]}},
                        {"actual_free_sums", freeCarrierResidualSums(candidateR)},
                        {"actual_closure", closureJson(candidateGlobalEval)},
                        {"scalar_residual", candidateNorm}, {"blocks", blocksJson(candidateR)},
                        {"carrier_rows_satisfied", carrierRowsAcceptConvergence(candidateRowEval)},
                        {"carrier_rows_qualified", candidateRowEval.qualifiedRowCount},
                        {"carrier_rows_max_ratio", candidateRowEval.maxRatio},
                        {"projected_step", stepNorms(projectedCorrection)}, {"capped_step", stepNorms(correction)},
                        {"nominal_step", stepNorms(nominal)}, {"applied_step", stepNorms(applied)},
                        {"electron_nominal_step", stepNorms(nominal.segment(N, N))},
                        {"electron_applied_step", stepNorms(applied.segment(N, N))},
                        {"hole_nominal_step", stepNorms(nominal.segment(2 * N, N))},
                        {"hole_applied_step", stepNorms(applied.segment(2 * N, N))},
                        {"addition_rounding_error", stepNorms(applied - nominal)},
                        {"qf_addition_lost_dofs", lostRows.size()}, {"largest_lost_updates", largestLost},
                        {"capped_dofs", cappedDofs}, {"capped_dof_count", cappedDofs.size()},
                        {"max_over_limit_V", maxOverLimit}, {"poisson_recorrect_applied", false},
                        {"psi_step_before_recorrect", 0.0}, {"psi_step_after_recorrect", 0.0},
                        {"rejection_reason", rejection}});
                }
                if (trial == 0 && closureAuditEnabled && cfg_.globalContinuityClosure.roundoffAudit &&
                    std::isfinite(candidateNorm)) {
                    auto audit = auditGlobalContinuityRoundoff(assembler, candidateX, bcs,
                        cfg_.globalContinuityClosure, mesh_.numEdges());
                    audit["stage"] = "final_trial_alpha1";
                    writeClosureAudit(std::move(audit));
                }
                if (rejection != "accepted") continue;

                NewtonIterationInfo restorationTrace;
                restorationTrace.iter = acceptedIters;
                restorationTrace.event =
                    "final_global_continuity_restoration";
                restorationTrace.residualNorm = candidateNorm;
                restorationTrace.relativeResidualNorm =
                    ResidualNorm::relative(candidateNorm, initialNorm);
                restorationTrace.rawStepNorm = correctionNorm;
                restorationTrace.stepNorm = damping * correctionNorm;
                restorationTrace.dampingFactor = damping;
                restorationTrace.lineSearchAttempts = trial + 1;
                restorationTrace.lineSearchAccepted = true;
                restorationTrace.carrierRowConvergence = candidateRowEval;
                fillNewtonIterationResidualTrace(
                    restorationTrace, candidateX, candidateR,
                    activeRowWeights, mesh_.numNodes(), assembler,
                    cfg_.diagnostics);
                result.trace.push_back(restorationTrace);
                result.history.push_back(std::move(restorationTrace));
                finishConverged(
                    "final_global_continuity_restoration",
                    candidateX, candidateR, acceptedIters, candidateNorm,
                    candidateRowEval, candidateGlobalEval);
                return result;
            }
            if(splitRuntime)splitRuntime->setLow(restorationLow);
        }
    }

    result.converged = false;
    const bool finalBranchGuardSatisfied =
        contactMajorityQfBranchAccepts(acceptedX, acceptedIters);
    const std::string finalFailureReason =
        (finalGlobalEval.enforced && !finalGlobalEval.satisfied)
            ? std::string("global_continuity_closure")
            : (finalRowEval.enforced && !finalRowEval.satisfied)
            ? std::string("carrier_row_convergence")
            : (!finalBranchGuardSatisfied)
            ? std::string("contact_majority_qf_branch_guard")
            : (cfg_.blockAbsoluteConvergence.mode == "enforce" &&
               !blockAbsoluteConvergenceSatisfied(acceptedR))
            ? std::string("block_absolute_convergence")
            : std::string("max_iterations");
    writeCarrierRowDiagnosticCsv(finalRowEval, acceptedIters, finalFailureReason);
    writeCarrierRowTraceCsv(acceptedX, finalRowEval, acceptedIters,
                            result.finalResidualNorm, finalFailureReason);
    if (finalRowEval.enforced && !finalRowEval.satisfied) {
        if (auto recovered = retryAfterCarrierRowRecovery(acceptedX, acceptedIters, finalRowEval))
            return *recovered;
    }
    result.failureDiagnostics = buildFailureDiagnostics(
        mesh_,
        doping_,
        assembler,
        acceptedX,
        acceptedR,
        finalFailureReason,
        cfg_.maxIter,
        result.finalResidualNorm,
        result.history.empty() ? 0.0 : result.history.back().stepNorm,
        result.history.empty() ? 0.0 : result.history.back().dampingFactor,
        result.history.empty() ? 0 : result.history.back().lineSearchAttempts,
        {},
        finalContactMajorityQfDrop);
    if (cfg_.verbose) {
        emitVerboseErrorLine(
            "Newton failed after " + std::to_string(cfg_.maxIter) +
            " iterations: residual=" + std::to_string(result.finalResidualNorm) +
            " damping=" + std::to_string(
                result.history.empty() ? 0.0 : result.history.back().dampingFactor) +
            " step=" + std::to_string(
                result.history.empty() ? 0.0 : result.history.back().stepNorm));
        printFailureDiagnostics(result.failureDiagnostics);
    }
    if (cfg_.returnBestFeasibleOnFailure && hasBestFeasibleIterate) {
        result.iters = bestFeasibleIters;
        result.finalResidualNorm = bestFeasibleNorm;
        result.finalBlockNorms = blockResidualInfo(
            bestFeasibleR, mesh_.numNodes());
        result.finalCarrierRowConvergence = bestFeasibleRowEval;
        result.finalGlobalContinuityClosure = bestFeasibleGlobalEval;
        result.solution = makeSolution(
            assembler, bestFeasibleX, bestFeasibleIters);
    }
    return result;
}

NewtonResult runNewton(const DeviceMesh& mesh,
                       const MaterialDatabase& matdb,
                       const DopingModel& doping,
                       const std::unordered_map<std::string, Real>& contactBiases,
                       const NewtonConfig& cfg)
{
    const auto started = std::chrono::steady_clock::now();
    NewtonResult result = NewtonSolver(mesh, matdb, doping, contactBiases, cfg).solve();
    if (PerformanceProfiler* profiler = activePerformanceProfiler()) {
        profiler->recordNewtonSolve(
            result.converged, result.iters, result.initialResidualNorm,
            result.finalResidualNorm,
            result.converged ? result.convergenceReason
                             : result.failureDiagnostics.failureReason,
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - started));
    }
    return result;
}

NewtonResult runNewton(const DeviceMesh& mesh,
                       const MaterialDatabase& matdb,
                       const DopingModel& doping,
                       const std::unordered_map<std::string, Real>& contactBiases,
                       const DDSolution& initial,
                       const NewtonConfig& cfg)
{
    const auto started = std::chrono::steady_clock::now();
    NewtonResult result =
        NewtonSolver(mesh, matdb, doping, contactBiases, cfg).solve(initial);
    if (PerformanceProfiler* profiler = activePerformanceProfiler()) {
        profiler->recordNewtonSolve(
            result.converged, result.iters, result.initialResidualNorm,
            result.finalResidualNorm,
            result.converged ? result.convergenceReason
                             : result.failureDiagnostics.failureReason,
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - started));
    }
    return result;
}

NewtonResult runNewton(const DeviceMesh& mesh,
                       const MaterialDatabase& matdb,
                       const DopingModel& doping,
                       const std::unordered_map<std::string, Real>& contactBiases,
                       const NewtonConfig& cfg,
                       std::vector<RegionFixedChargeSpec> fixedCharges,
                       std::vector<InterfaceSheetChargeSpec> sheetCharges,
                       ContactSpecsMap contactSpecs)
{
    const auto started = std::chrono::steady_clock::now();
    NewtonResult result = NewtonSolver(
        mesh,
        matdb,
        doping,
        contactBiases,
        cfg,
        std::move(fixedCharges),
        std::move(sheetCharges),
        std::move(contactSpecs)).solve();
    if (PerformanceProfiler* profiler = activePerformanceProfiler()) {
        profiler->recordNewtonSolve(
            result.converged, result.iters, result.initialResidualNorm,
            result.finalResidualNorm,
            result.converged ? result.convergenceReason
                             : result.failureDiagnostics.failureReason,
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - started));
    }
    return result;
}

NewtonResult runNewton(const DeviceMesh& mesh,
                       const MaterialDatabase& matdb,
                       const DopingModel& doping,
                       const std::unordered_map<std::string, Real>& contactBiases,
                       const DDSolution& initial,
                       const NewtonConfig& cfg,
                       std::vector<RegionFixedChargeSpec> fixedCharges,
                       std::vector<InterfaceSheetChargeSpec> sheetCharges,
                       ContactSpecsMap contactSpecs)
{
    const auto started = std::chrono::steady_clock::now();
    NewtonResult result = NewtonSolver(
        mesh,
        matdb,
        doping,
        contactBiases,
        cfg,
        std::move(fixedCharges),
        std::move(sheetCharges),
        std::move(contactSpecs)).solve(initial);
    if (PerformanceProfiler* profiler = activePerformanceProfiler()) {
        profiler->recordNewtonSolve(
            result.converged, result.iters, result.initialResidualNorm,
            result.finalResidualNorm,
            result.converged ? result.convergenceReason
                             : result.failureDiagnostics.failureReason,
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - started));
    }
    return result;
}

NewtonResult runNewtonPoissonOnly(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    const std::unordered_map<std::string, Real>& contactBiases,
    const DDSolution& initial,
    const NewtonConfig& cfg,
    std::vector<RegionFixedChargeSpec> fixedCharges,
    std::vector<InterfaceSheetChargeSpec> sheetCharges,
    ContactSpecsMap contactSpecs)
{
    const auto started = std::chrono::steady_clock::now();
    NewtonResult result = NewtonSolver(
        mesh,
        matdb,
        doping,
        contactBiases,
        cfg,
        std::move(fixedCharges),
        std::move(sheetCharges),
        std::move(contactSpecs)).solvePoissonOnly(initial);
    if (PerformanceProfiler* profiler = activePerformanceProfiler()) {
        profiler->recordNewtonSolve(
            result.converged,
            result.iters,
            result.initialResidualNorm,
            result.finalResidualNorm,
            result.converged ? result.convergenceReason
                             : result.failureDiagnostics.failureReason,
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - started));
    }
    return result;
}

} // namespace vela
