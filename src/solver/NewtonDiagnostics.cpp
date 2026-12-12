#include "NewtonInternal.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/equation/ExtendedPoissonResidual.h"
#include "vela/numerics/SplitContactVoltage.h"
#include "vela/solver/LinearRefinement.h"
#include "vela/solver/SlotPopulationNumerics.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/equation/AvalancheOptions.h"
#include "vela/mesh/ContactCell.h"
#include "vela/physics/CarrierStatistics.h"
#include <nlohmann/json.hpp>
#include <Eigen/SparseLU>
#include <Eigen/SVD>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace vela {

using namespace newton_detail;

namespace {

std::vector<int> jacobianAuditRows(const std::string& block,
                                   int nodeCount,
                                   const CoupledDDBoundaryConditions& bcs = {})
{
    std::vector<int> rows;
    if (block == "poisson") {
        for (int i = 0; i < nodeCount; ++i)
            rows.push_back(i);
    } else if (block == "transport" ||
               block == "srh_auger" ||
               block == "sg_avalanche") {
        for (int i = nodeCount; i < 3 * nodeCount; ++i)
            rows.push_back(i);
    } else if (block == "dirichlet_or_gauge") {
        for (const auto& [node, value] : bcs.psi) {
            (void)value;
            if (node < static_cast<Index>(nodeCount))
                rows.push_back(static_cast<int>(node));
        }
        for (const auto& [node, value] : bcs.phin) {
            (void)value;
            if (node < static_cast<Index>(nodeCount))
                rows.push_back(nodeCount + static_cast<int>(node));
        }
        for (const auto& [node, value] : bcs.phip) {
            (void)value;
            if (node < static_cast<Index>(nodeCount))
                rows.push_back(2 * nodeCount + static_cast<int>(node));
        }
    }
    return rows;
}

Real restrictedSparseNorm(const SparseMatrixd& matrix,
                          const std::vector<int>& rows,
                          int columnStart = 0,
                          int columnCount = -1)
{
    std::vector<char> rowMask(static_cast<std::size_t>(matrix.rows()), 0);
    for (int row : rows) {
        if (row >= 0 && row < matrix.rows())
            rowMask[static_cast<std::size_t>(row)] = 1;
    }
    const int matrixColumns = static_cast<int>(matrix.cols());
    const int columnEnd = columnCount < 0
        ? matrixColumns
        : std::min(matrixColumns, columnStart + columnCount);

    Real sum = 0.0;
    for (int outer = 0; outer < matrix.outerSize(); ++outer) {
        for (SparseMatrixd::InnerIterator it(matrix, outer); it; ++it) {
            if (it.col() >= columnStart && it.col() < columnEnd &&
                rowMask[static_cast<std::size_t>(it.row())]) {
                const Real value = it.value();
                sum += value * value;
            }
        }
    }
    return std::sqrt(sum);
}

NewtonJacobianBlockAuditRow jacobianAuditRow(
    const std::string& block,
    const SparseMatrixd& analytic,
    const SparseMatrixd& fd,
    const std::vector<int>& rows)
{
    const SparseMatrixd diff = analytic - fd;
    NewtonJacobianBlockAuditRow row;
    row.block = block;
    row.analyticNorm = restrictedSparseNorm(analytic, rows);
    row.fdNorm = restrictedSparseNorm(fd, rows);
    row.diffNorm = restrictedSparseNorm(diff, rows);
    const Real referenceNorm = std::max(row.analyticNorm, row.fdNorm);
    row.relDiff = referenceNorm > 0.0 ? row.diffNorm / referenceNorm : 0.0;

    const int nodeCount = analytic.cols() / 3;
    auto setColumnBlock = [&](int blockIndex,
                              Real& analyticNorm,
                              Real& fdNorm,
                              Real& diffNorm,
                              Real& relativeDiff) {
        const int start = blockIndex * nodeCount;
        analyticNorm = restrictedSparseNorm(analytic, rows, start, nodeCount);
        fdNorm = restrictedSparseNorm(fd, rows, start, nodeCount);
        diffNorm = restrictedSparseNorm(diff, rows, start, nodeCount);
        const Real blockReference = std::max(analyticNorm, fdNorm);
        relativeDiff = blockReference > 0.0 ? diffNorm / blockReference : 0.0;
    };
    setColumnBlock(0, row.analyticPsiColumnNorm, row.fdPsiColumnNorm,
                   row.diffPsiColumnNorm, row.relPsiColumnDiff);
    setColumnBlock(1, row.analyticPhinColumnNorm, row.fdPhinColumnNorm,
                   row.diffPhinColumnNorm, row.relPhinColumnDiff);
    setColumnBlock(2, row.analyticPhipColumnNorm, row.fdPhipColumnNorm,
                   row.diffPhipColumnNorm, row.relPhipColumnDiff);

    const auto carrierRows = [&](int blockIndex) {
        const int start = blockIndex * nodeCount;
        const int end = start + nodeCount;
        std::vector<int> selected;
        selected.reserve(rows.size());
        for (const int candidate : rows) {
            if (candidate >= start && candidate < end)
                selected.push_back(candidate);
        }
        return selected;
    };
    const auto setSubBlock = [&](const std::vector<int>& selectedRows,
                                 int columnBlock,
                                 Real& analyticNorm,
                                 Real& fdNorm,
                                 Real& diffNorm,
                                 Real& relativeDiff) {
        const int columnStart = columnBlock * nodeCount;
        analyticNorm = restrictedSparseNorm(
            analytic, selectedRows, columnStart, nodeCount);
        fdNorm = restrictedSparseNorm(fd, selectedRows, columnStart, nodeCount);
        diffNorm = restrictedSparseNorm(diff, selectedRows, columnStart, nodeCount);
        const Real blockReference = std::max(analyticNorm, fdNorm);
        relativeDiff = blockReference > 0.0 ? diffNorm / blockReference : 0.0;
    };
    const std::vector<int> electronRows = carrierRows(1);
    const std::vector<int> holeRows = carrierRows(2);
    setSubBlock(electronRows, 1,
                row.analyticElectronPhinNorm,
                row.fdElectronPhinNorm,
                row.diffElectronPhinNorm,
                row.relElectronPhinDiff);
    setSubBlock(electronRows, 2,
                row.analyticElectronPhipNorm,
                row.fdElectronPhipNorm,
                row.diffElectronPhipNorm,
                row.relElectronPhipDiff);
    setSubBlock(holeRows, 1,
                row.analyticHolePhinNorm,
                row.fdHolePhinNorm,
                row.diffHolePhinNorm,
                row.relHolePhinDiff);
    setSubBlock(holeRows, 2,
                row.analyticHolePhipNorm,
                row.fdHolePhipNorm,
                row.diffHolePhipNorm,
                row.relHolePhipDiff);
    return row;
}

NewtonMatrixConditionEstimate matrixConditionEstimate(
    const Eigen::MatrixXd& matrix)
{
    NewtonMatrixConditionEstimate estimate;
    estimate.rows = static_cast<Index>(matrix.rows());
    estimate.columns = static_cast<Index>(matrix.cols());
    if (matrix.rows() == 0 || matrix.cols() == 0)
        return estimate;

    const Eigen::JacobiSVD<Eigen::MatrixXd> svd(
        matrix, Eigen::ComputeThinU | Eigen::ComputeThinV);
    const VectorXd singular = svd.singularValues();
    if (singular.size() == 0)
        return estimate;
    estimate.largestSingularValue = singular(0);
    const Real threshold =
        std::numeric_limits<Real>::epsilon() *
        static_cast<Real>(std::max(matrix.rows(), matrix.cols())) *
        estimate.largestSingularValue;
    for (int i = 0; i < singular.size(); ++i) {
        if (singular(i) > threshold) {
            ++estimate.numericalRank;
            estimate.smallestResolvedSingularValue = singular(i);
        }
    }
    if (estimate.smallestResolvedSingularValue > 0.0) {
        estimate.resolvedConditionNumber =
            estimate.largestSingularValue /
            estimate.smallestResolvedSingularValue;
    }
    return estimate;
}

Eigen::MatrixXd l2Equilibrated(const Eigen::MatrixXd& matrix)
{
    Eigen::MatrixXd equilibrated = matrix;
    for (int row = 0; row < equilibrated.rows(); ++row) {
        const Real norm = equilibrated.row(row).norm();
        if (norm > 0.0)
            equilibrated.row(row) /= norm;
    }
    for (int column = 0; column < equilibrated.cols(); ++column) {
        const Real norm = equilibrated.col(column).norm();
        if (norm > 0.0)
            equilibrated.col(column) /= norm;
    }
    return equilibrated;
}

Real relativeVectorDifference(
    const VectorXd& left,
    const VectorXd& right)
{
    const Real reference = std::max<Real>(
        1.0, std::max(left.norm(), right.norm()));
    return (left - right).norm() / reference;
}

} // namespace

NewtonResidualEvaluation NewtonSolver::evaluateResidual(const DDSolution& state) const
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
        cfg_.carrierStatistics,
        cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    const VectorXd raw = assembler.residual(x, bcs);
    const NewtonBlockResidualInfo blocks = blockResidualInfo(raw, mesh_.numNodes());

    NewtonResidualEvaluation evaluation;
    evaluation.raw = raw;
    evaluation.blockNorms = blocks;
    evaluation.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.scaledState = assembler.usesScaledState();
    evaluation.potentialScale = potentialScale;
    return evaluation;
}

NewtonPoissonTermEvaluation NewtonSolver::evaluatePoissonTerms(
    const DDSolution& state) const
{
    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    const MobilityModelConfig mobilityConfig = cfg_.mobility;
    RecombinationModelConfig recombinationConfig =
        recombinationModelConfig(
            cfg_.recombination, cfg_.taun, cfg_.taup,
            cfg_.srhDopingDependence);
    recombinationConfig.activeMaterials = cfg_.recombinationMaterials;
    recombinationConfig.volumePolicy = cfg_.recombinationVolumePolicy;
    recombinationConfig.augerCn = cfg_.augerCn;
    recombinationConfig.augerCp = cfg_.augerCp;
    recombinationConfig.augerDensityDependence = cfg_.augerDensityDependence;
    recombinationConfig.augerWithGeneration = cfg_.augerWithGeneration;
    recombinationConfig.bandToBand = cfg_.bandToBand;
    CoupledDDAssembler assembler(
        mesh_, matdb_, doping_, Vt, mobilityConfig, recombinationConfig,
        cfg_.bandgapNarrowing, cfg_.impactIonization, fixedCharges_,
        sheetCharges_, buildScalingSpec(), cfg_.carrierDiagonalFloor,
        cfg_.carrierStatistics, cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);

    NewtonPoissonTermEvaluation evaluation;
    evaluation.rows = assembler.poissonTermDiagnostics(
        x, bcs, state.n, state.p);
    evaluation.scaledState = assembler.usesScaledState();
    evaluation.potentialScale = potentialScale;
    return evaluation;
}

nlohmann::json NewtonSolver::exportPoissonArithmeticModel(const DDSolution& state) const
{
    RecombinationModelConfig recombinationConfig=recombinationModelConfig(
        cfg_.recombination,cfg_.taun,cfg_.taup,cfg_.srhDopingDependence);
    recombinationConfig.activeMaterials=cfg_.recombinationMaterials;
    recombinationConfig.volumePolicy=cfg_.recombinationVolumePolicy;
    recombinationConfig.augerCn=cfg_.augerCn;
    recombinationConfig.augerCp=cfg_.augerCp;
    recombinationConfig.augerDensityDependence=cfg_.augerDensityDependence;
    recombinationConfig.augerWithGeneration=cfg_.augerWithGeneration;
    recombinationConfig.augerExcessProduct=cfg_.augerExcessProduct;
    recombinationConfig.bandToBand=cfg_.bandToBand;
    CoupledDDAssembler assembler(mesh_,matdb_,doping_,thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs),
        cfg_.mobility,recombinationConfig,cfg_.bandgapNarrowing,cfg_.impactIonization,
        fixedCharges_,sheetCharges_,buildScalingSpec(),cfg_.carrierDiagonalFloor,
        cfg_.carrierStatistics,cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler,state);
    configureAssemblerNumerics(assembler,&state);
    const auto bcs=buildBoundaryConditions(assembler);
    const auto x=packReferencedSolution(assembler,state,bcs);
    const auto model=assembler.poissonArithmeticModel(x,bcs);
    nlohmann::json result={{"schema","vela.poisson-arithmetic-model.v1"},
        {"read_only",true},{"qualified",false},{"carrier_quasi_fermi_fixed",true},
        {"density_internal_to_m3",cfg_.inputScaling.unitSystem().internalConcentrationToM3(1.)},
        {"nodes",nlohmann::json::array()},{"edges",nlohmann::json::array()},
        {"dirichlet",nlohmann::json::array()},{"zero_low_residual",nlohmann::json::array()},
        {"zero_low_residual_double",nlohmann::json::array()}};
    for(const auto& a:model.nodes)result["nodes"].push_back({a.psi,a.n,a.p,a.xpsi,a.xn,a.xp,a.potentialScale,
        a.eref,a.href,a.niElectron,a.niHole,a.vt,a.doping,a.voln,a.volp,a.vold,a.q,a.area,a.scale,a.interfaceRhs});
    for(const auto& e:model.edges)result["edges"].push_back({e.i,e.j,e.g});
    for(const auto& [i,value]:model.dirichlet)result["dirichlet"].push_back({i,value});
    const auto values=poisson_precision::evaluate(model);
    for(std::size_t i=0;i<values.size();++i) {
        result["zero_low_residual"].push_back(values[i].str(40,std::ios_base::scientific));
        // Preserve the actual binary64 projection separately: a rounded decimal
        // string can move an exact halfway value to the other side of a tie.
        const auto boundary=bcs.psi.find(static_cast<Index>(i));
        result["zero_low_residual_double"].push_back(boundary==bcs.psi.end()
            ? static_cast<Real>(values[i]) : x(static_cast<int>(i))-boundary->second);
    }
    return result;
}

NewtonLinearSystemEvaluation NewtonSolver::evaluateLinearSystem(const DDSolution& state,
    NewtonLinearSystemEvaluation* mobilityAlternative,int factorRefinementSteps) const
{
    return evaluateSourceDiagnosticPair(state,mobilityAlternative,factorRefinementSteps,0);
}

NewtonLinearSystemEvaluation NewtonSolver::evaluateSourceDiagnosticPair(const DDSolution& state,
    NewtonLinearSystemEvaluation* mobilityAlternative,int factorRefinementSteps,int sourceMode) const
{
    if(sourceMode<0 || sourceMode>2 || (sourceMode && !mobilityAlternative))
        throw std::invalid_argument("source linearization diagnostic requires an explicit paired output");
    if(factorRefinementSteps<0 || factorRefinementSteps>3)throw std::invalid_argument("invalid factor refinement bound");
    const auto t0=std::chrono::steady_clock::now();
    auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();};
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
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    const double prepared=elapsed();
    const VectorXd raw = assembler.residual(x, bcs);
    const SparseMatrixd J = (cfg_.jacobian == "finite_difference")
        ? assembler.finiteDifferenceJacobian(x, bcs, cfg_.finiteDifferenceStep)
        : assembler.assembleJacobian(x, bcs);

    // Match the production pre-cap solve, but never form or accept a trial.
    // Reject unsupported variants rather than silently audit another operator.
    if (cfg_.linearRefinementIterations != 0 || cfg_.continuityRowScaling.enabled ||
        cfg_.linearEquilibration.mode == "l2_row_column")
        throw std::invalid_argument("linear-system probe does not support refinement or row/equilibration scaling");
    const int N = static_cast<int>(mesh_.numNodes());
    NewtonLinearSystemEvaluation result;
    result.physicalJacobian = J;
    result.regularizedJacobian = J;
    addCarrierRowRegularization(result.regularizedJacobian, N, cfg_.carrierRegularizationScale, bcs);
    result.residual = raw;
    result.solveMatrix = result.regularizedJacobian;
    result.solveRhs = -raw;
    result.potentialScale = potentialScale;
    LinearSolver linearSolver;
    if (cfg_.globalContinuityClosure.linearSystemStabilization == "replace_free_row_sum") {
        std::vector<Index> electrons, holes;
        std::vector<bool> ec(N, false), hc(N, false);
        for (const auto& [node, value] : bcs.phin) { electrons.push_back(node); ec[node] = true; }
        for (const auto& [node, value] : bcs.phip) { holes.push_back(node); hc[node] = true; }
        for (int row : selectGlobalContinuityReplacementRows(result.regularizedJacobian, N, ec, hc))
            if (row >= 0) result.replacementRows.push_back(row);
        stabilizeGlobalContinuityLinearSystem(result.solveMatrix, result.solveRhs, N, electrons, holes);
        result.direction = solveGlobalContinuityStabilizedSystem(linearSolver,
            result.regularizedJacobian, -raw, N, electrons, holes);
    } else {
        result.direction = linearSolver.solve(result.regularizedJacobian, -raw);
    }
    if(factorRefinementSteps){
        if(cfg_.globalContinuityClosure.linearSystemStabilization!="off")throw std::invalid_argument("factor audit requires unstabilized system");
        const auto r=slot_population::refineWithFactors(result.solveMatrix,result.solveRhs,result.direction,potentialScale,N,factorRefinementSteps,
            [&](const VectorXd& rhs){return linearSolver.solve(result.solveMatrix,rhs);});
        result.timings["factor_refinement_steps"]=r.sweeps;
        result.timings["factor_refinement_before_mixed"]=r.before.mixedRatio;
        result.timings["factor_refinement_after_mixed"]=r.after.mixedRatio;
    }
    result.timings["shared_prepare_s"]=prepared;
    result.timings["original_assembly_solve_s"]=elapsed()-prepared;
    if(mobilityAlternative){
        const double alternateStart=elapsed();
        if(cfg_.diagnosticFreezeTransportQfMobility || cfg_.jacobian=="finite_difference" ||
           cfg_.carrierRegularizationScale!=0 || cfg_.globalContinuityClosure.linearSystemStabilization!="off")
            throw std::invalid_argument("shared mobility pair requires original analytic unstabilized system");
        assembler.setDiagnosticFreezeTransportQfMobility(true);
        NewtonLinearSystemEvaluation other;
        other.residual=assembler.residual(x,bcs);
        if(!(other.residual.array()==raw.array()).all())
            throw std::runtime_error("shared mobility pair changed RHS");
        other.physicalJacobian=assembler.assembleSourceDiagnosticJacobian(x,bcs,sourceMode);
        other.regularizedJacobian=other.solveMatrix=other.physicalJacobian;
        other.solveRhs=-other.residual;other.potentialScale=potentialScale;
        LinearSolver diagnosticSolver;
        other.direction=diagnosticSolver.solve(other.solveMatrix,other.solveRhs);
        if(factorRefinementSteps){
            const auto r=slot_population::refineWithFactors(other.solveMatrix,other.solveRhs,other.direction,potentialScale,N,factorRefinementSteps,
                [&](const VectorXd& rhs){return diagnosticSolver.solve(other.solveMatrix,rhs);});
            other.timings["factor_refinement_steps"]=r.sweeps;
            other.timings["factor_refinement_before_mixed"]=r.before.mixedRatio;
            other.timings["factor_refinement_after_mixed"]=r.after.mixedRatio;
        }
        *mobilityAlternative=std::move(other);
        result.timings["diagnostic_assembly_solve_s"]=elapsed()-alternateStart;
    }
    return result;
}

NewtonStepEvaluation NewtonSolver::evaluateStep(const DDSolution& state, Real directionalAuditScale) const
{
    if(cfg_.stateVariables=="potential_density")
        throw std::invalid_argument("evaluateStep QF direction fields are not population-coordinate diagnostics; use the population update report");
    if (!std::isfinite(directionalAuditScale) || directionalAuditScale < 0.)
        throw std::invalid_argument("directional audit scale must be finite and nonnegative");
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
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    const VectorXd raw = assembler.residual(x, bcs);
    SparseMatrixd J = (cfg_.jacobian == "finite_difference")
        ? assembler.finiteDifferenceJacobian(x, bcs, cfg_.finiteDifferenceStep)
        : assembler.assembleJacobian(x, bcs);

    const int N = static_cast<int>(mesh_.numNodes());
    addCarrierRowRegularization(J, N, cfg_.carrierRegularizationScale, bcs);
    const VectorXd weights = continuityRowWeights(
        assembler, x, bcs, cfg_.continuityRowScaling);
    LinearSolver linearSolver;
    VectorXd step = solveNewtonLinearSystem(J, raw, weights, cfg_, linearSolver);
    step = refineNewtonStep(J, raw, weights, cfg_, linearSolver, std::move(step),
                            CorrectionPolicy::Reequilibrated);
    if (cfg_.exactDirichletUpdates) {
        for (const auto& [node, value] : bcs.psi) step(node) = -raw(node);
        for (const auto& [node, value] : bcs.phin) step(N + node) = -raw(N + node);
        for (const auto& [node, value] : bcs.phip) step(2 * N + node) = -raw(2 * N + node);
    }
    const VectorXd rawStep = step;
    const Real rawStepNorm = step.norm();

    applyConfiguredStepCapsAndPoissonRecorrection(
        step, J, raw, cfg_, N, potentialScale, doping_);

    const VectorXd trialX = assembler.splitRuntime() ? assembler.splitRuntime()->candidate(x,step,1.,assembler.splitRuntime()->low()) : VectorXd(x + step);
    const VectorXd trialRaw = assembler.residual(trialX, bcs);

    NewtonStepEvaluation evaluation;
    const auto rawDefect = linear_refinement::highPrecisionDefect(J, raw, rawStep);
    const auto cappedDefect = linear_refinement::highPrecisionDefect(J, raw, step);
    evaluation.rawDeltaPsi = rawStep.head(N) * potentialScale;
    evaluation.rawDeltaPhin = rawStep.segment(N, N) * potentialScale;
    evaluation.rawDeltaPhip = rawStep.tail(N) * potentialScale;
    evaluation.rawLinearDefect = rawDefect.values;
    evaluation.cappedLinearDefect = cappedDefect.values;
    evaluation.rawLinearBackwardErrors = rawDefect.componentwiseBackwardErrors;
    evaluation.cappedLinearBackwardErrors = cappedDefect.componentwiseBackwardErrors;
    evaluation.directionalAuditScale = directionalAuditScale;
    evaluation.freeElectronRows = VectorXd::Zero(N);
    evaluation.freeHoleRows = VectorXd::Zero(N);
    for (const auto& terms : assembler.carrierContinuityEquationTermDiagnostics(x, bcs)) {
        const int node = static_cast<int>(terms.nodeId);
        evaluation.freeElectronRows(node) = terms.electronContinuityActive && !bcs.phin.contains(terms.nodeId);
        evaluation.freeHoleRows(node) = terms.holeContinuityActive && !bcs.phip.contains(terms.nodeId);
    }
    if (directionalAuditScale > 0.0) {
        const VectorXd direction = directionalAuditScale * step;
        evaluation.directionalAnalyticChange = J * direction;
        evaluation.directionalFiniteDifferenceChange =
            (0.5 * (assembler.residual((x + direction).eval(), bcs) -
                    assembler.residual((x - direction).eval(), bcs))).eval();
    } else {
        evaluation.directionalAnalyticChange = VectorXd::Zero(3 * N);
        evaluation.directionalFiniteDifferenceChange = VectorXd::Zero(3 * N);
    }
    evaluation.residual.raw = raw;
    evaluation.residual.blockNorms = blockResidualInfo(raw, mesh_.numNodes());
    evaluation.residual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.residual.scaledState = assembler.usesScaledState();
    evaluation.residual.potentialScale = potentialScale;
    evaluation.trialResidual.raw = trialRaw;
    evaluation.trialResidual.blockNorms = blockResidualInfo(trialRaw, mesh_.numNodes());
    evaluation.trialResidual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.trialResidual.scaledState = assembler.usesScaledState();
    evaluation.trialResidual.potentialScale = potentialScale;
    evaluation.trialSolution = makeSolution(assembler, trialX, 1);
    evaluation.deltaPsi = step.segment(0, N) * potentialScale;
    evaluation.deltaPhin = step.segment(N, N) * potentialScale;
    evaluation.deltaPhip = step.segment(2 * N, N) * potentialScale;
    evaluation.rawStepNorm = rawStepNorm;
    evaluation.stepNorm = step.norm();
    return evaluation;
}

std::vector<NewtonFeedbackSubstitutionEvaluation>
NewtonSolver::evaluateFeedbackSubstitutions(
    const DDSolution& state,
    const DDSolution& replacementState) const
{
    const int N = static_cast<int>(mesh_.numNodes());
    const auto requireSize = [N](const VectorXd& values, const char* name) {
        if (values.size() != N) {
            throw std::invalid_argument(
                std::string("NewtonSolver::evaluateFeedbackSubstitutions: ") +
                name + " size mismatch.");
        }
    };
    requireSize(state.psi, "state psi");
    requireSize(state.phin, "state phin");
    requireSize(state.phip, "state phip");
    requireSize(replacementState.phin, "replacement phin");
    requireSize(replacementState.phip, "replacement phip");
    requireSize(replacementState.n, "replacement electron density");
    requireSize(replacementState.p, "replacement hole density");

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
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);

    const VectorXd baselineElectronDensity = assembler.electronDensity(x);
    const VectorXd baselineHoleDensity = assembler.holeDensity(x);
    CoupledDDFeedbackStateSubstitution replacement;
    replacement.electronDensity = replacementState.n;
    replacement.holeDensity = replacementState.p;
    replacement.electronQuasiFermi_V = replacementState.phin;
    replacement.holeQuasiFermi_V = replacementState.phip;

    // Keep every contact value on the baseline state.  The intervention is
    // confined to interior operator inputs, so paired boundary rows are
    // exactly unchanged.
    for (const auto& [node, value] : bcs.phin) {
        (void)value;
        const int i = static_cast<int>(node);
        replacement.electronDensity(i) = baselineElectronDensity(i);
        replacement.electronQuasiFermi_V(i) = state.phin(i);
    }
    for (const auto& [node, value] : bcs.phip) {
        (void)value;
        const int i = static_cast<int>(node);
        replacement.holeDensity(i) = baselineHoleDensity(i);
        replacement.holeQuasiFermi_V(i) = state.phip(i);
    }

    const SparseMatrixd J = (cfg_.jacobian == "finite_difference")
        ? assembler.finiteDifferenceJacobian(x, bcs, cfg_.finiteDifferenceStep)
        : assembler.assembleJacobian(x, bcs);
    const SparseMatrixd carrierBlock =
        sparseBlock(J, N, N, 2 * N, 2 * N);
    VectorXd targetStep = VectorXd::Zero(3 * N);
    targetStep.segment(N, N) =
        (replacement.electronQuasiFermi_V - state.phin) / potentialScale;
    targetStep.segment(2 * N, N) =
        (replacement.holeQuasiFermi_V - state.phip) / potentialScale;
    const VectorXd desiredResidual = -(J * targetStep);

    struct Variant {
        const char* name;
        bool electronDensity;
        bool holeDensity;
        bool electronQuasiFermi;
        bool holeQuasiFermi;
    };
    const std::vector<Variant> variants = {
        {"baseline", false, false, false, false},
        {"electron_density_only", true, false, false, false},
        {"hole_density_only", false, true, false, false},
        {"density_only", true, true, false, false},
        {"electron_qfp_only", false, false, true, false},
        {"hole_qfp_only", false, false, false, true},
        {"qfp_only", false, false, true, true},
        {"density_qfp", true, true, true, true},
    };

    std::vector<NewtonFeedbackSubstitutionEvaluation> evaluations;
    evaluations.reserve(variants.size());
    LinearSolver linearSolver;
    for (const Variant& variant : variants) {
        CoupledDDFeedbackStateSubstitution active = replacement;
        active.replaceElectronDensity = variant.electronDensity;
        active.replaceHoleDensity = variant.holeDensity;
        active.replaceElectronQuasiFermi = variant.electronQuasiFermi;
        active.replaceHoleQuasiFermi = variant.holeQuasiFermi;
        const bool replacesDensity =
            variant.electronDensity || variant.holeDensity;
        const bool replacesQuasiFermi =
            variant.electronQuasiFermi || variant.holeQuasiFermi;

        const VectorXd raw = (replacesDensity || replacesQuasiFermi)
            ? assembler.feedbackSubstitutionResidual(x, bcs, active)
            : assembler.residual(x, bcs);
        const auto terms = (replacesDensity || replacesQuasiFermi)
            ? assembler.feedbackSubstitutionCarrierContinuityTermDiagnostics(
                x, bcs, active)
            : assembler.carrierContinuityTermDiagnostics(x, bcs);
        VectorXd step = linearSolver.solve(J, -raw);
        const Real rawStepNorm = step.norm();
        applyConfiguredStepCapsAndPoissonRecorrection(
            step, J, raw, cfg_, N, potentialScale, doping_);
        VectorXd carrierOnlyStep = VectorXd::Zero(3 * N);
        carrierOnlyStep.segment(N, 2 * N) = linearSolver.solve(
            carrierBlock, -raw.segment(N, 2 * N));
        const Real carrierOnlyRawStepNorm = carrierOnlyStep.norm();
        applyConfiguredStepCaps(
            carrierOnlyStep, cfg_, N, potentialScale, doping_);
        const VectorXd productionTrialRaw = assembler.residual(x + step, bcs);

        NewtonFeedbackSubstitutionEvaluation evaluation;
        evaluation.variant = variant.name;
        evaluation.replacesDensity = replacesDensity;
        evaluation.replacesQuasiFermi = replacesQuasiFermi;
        evaluation.residual.raw = raw;
        evaluation.residual.blockNorms = blockResidualInfo(raw, mesh_.numNodes());
        evaluation.residual.intrinsicDensity = assembler.intrinsicDensity();
        evaluation.residual.scaledState = assembler.usesScaledState();
        evaluation.residual.potentialScale = potentialScale;
        evaluation.productionTrialResidual.raw = productionTrialRaw;
        evaluation.productionTrialResidual.blockNorms =
            blockResidualInfo(productionTrialRaw, mesh_.numNodes());
        evaluation.productionTrialResidual.intrinsicDensity =
            assembler.intrinsicDensity();
        evaluation.productionTrialResidual.scaledState =
            assembler.usesScaledState();
        evaluation.productionTrialResidual.potentialScale = potentialScale;
        evaluation.carrierTerms = terms;
        evaluation.desiredResidual = desiredResidual;
        evaluation.deltaPsi = step.segment(0, N) * potentialScale;
        evaluation.deltaPhin = step.segment(N, N) * potentialScale;
        evaluation.deltaPhip = step.segment(2 * N, N) * potentialScale;
        evaluation.carrierOnlyDeltaPhin =
            carrierOnlyStep.segment(N, N) * potentialScale;
        evaluation.carrierOnlyDeltaPhip =
            carrierOnlyStep.segment(2 * N, N) * potentialScale;
        evaluation.rawStepNorm = rawStepNorm;
        evaluation.stepNorm = step.norm();
        evaluation.carrierOnlyRawStepNorm = carrierOnlyRawStepNorm;
        evaluation.carrierOnlyStepNorm = carrierOnlyStep.norm();
        evaluations.push_back(std::move(evaluation));
    }
    return evaluations;
}

NewtonPoissonQfpCrossBlockEvaluation
NewtonSolver::evaluatePoissonQfpCrossBlockDecomposition(
    const DDSolution& state,
    const DDSolution& replacementState,
    bool computeConditionEstimates) const
{
    const int N = static_cast<int>(mesh_.numNodes());
    const auto requireSize = [N](const VectorXd& values, const char* name) {
        if (values.size() != N) {
            throw std::invalid_argument(
                std::string(
                    "NewtonSolver::evaluatePoissonQfpCrossBlockDecomposition: ") +
                name + " size mismatch.");
        }
    };
    requireSize(state.psi, "state psi");
    requireSize(state.phin, "state phin");
    requireSize(state.phip, "state phip");
    requireSize(replacementState.phin, "replacement phin");
    requireSize(replacementState.phip, "replacement phip");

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
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);

    CoupledDDFeedbackStateSubstitution replacement;
    replacement.electronQuasiFermi_V = replacementState.phin;
    replacement.holeQuasiFermi_V = replacementState.phip;
    replacement.replaceElectronQuasiFermi = true;
    replacement.replaceHoleQuasiFermi = true;
    for (const auto& [node, value] : bcs.phin) {
        (void)value;
        replacement.electronQuasiFermi_V(static_cast<int>(node)) =
            state.phin(static_cast<int>(node));
    }
    for (const auto& [node, value] : bcs.phip) {
        (void)value;
        replacement.holeQuasiFermi_V(static_cast<int>(node)) =
            state.phip(static_cast<int>(node));
    }

    const VectorXd raw =
        assembler.feedbackSubstitutionResidual(x, bcs, replacement);
    const SparseMatrixd J = (cfg_.jacobian == "finite_difference")
        ? assembler.finiteDifferenceJacobian(x, bcs, cfg_.finiteDifferenceStep)
        : assembler.assembleJacobian(x, bcs);
    const SparseMatrixd A = sparseBlock(J, 0, 0, N, N);
    const SparseMatrixd B = sparseBlock(J, 0, N, N, 2 * N);
    const SparseMatrixd C = sparseBlock(J, N, 0, 2 * N, N);
    const SparseMatrixd D = sparseBlock(J, N, N, 2 * N, 2 * N);
    const VectorXd rPsi = raw.segment(0, N);
    const VectorXd rQfp = raw.segment(N, 2 * N);

    LinearSolver linearSolver;
    const VectorXd independentPsi = linearSolver.solve(A, -rPsi);
    const VectorXd independentQfp = linearSolver.solve(D, -rQfp);
    const VectorXd noPsiQfpPsi = independentPsi;
    const VectorXd noPsiQfpQfp =
        linearSolver.solve(D, -rQfp - C * noPsiQfpPsi);
    const VectorXd noQfpPsiQfp = independentQfp;
    const VectorXd noQfpPsiPsi =
        linearSolver.solve(A, -rPsi - B * noQfpPsiQfp);

    const Eigen::MatrixXd denseB = Eigen::MatrixXd(B);
    Eigen::MatrixXd aInverseB(N, 2 * N);
    for (int column = 0; column < 2 * N; ++column)
        aInverseB.col(column) = linearSolver.solve(A, denseB.col(column));
    const Eigen::MatrixXd schur =
        Eigen::MatrixXd(D) - Eigen::MatrixXd(C) * aInverseB;
    const Eigen::MatrixXd effectiveLoop =
        Eigen::MatrixXd(C) * aInverseB;
    SparseMatrixd sparseSchur = schur.sparseView();
    sparseSchur.makeCompressed();
    const VectorXd schurQfp = linearSolver.solve(
        sparseSchur, -rQfp - C * independentPsi);
    const VectorXd schurPsi =
        linearSolver.solve(A, -rPsi - B * schurQfp);

    const VectorXd fullRaw = linearSolver.solve(J, -raw);
    VectorXd fullCapped = fullRaw;
    applyConfiguredStepCapsAndPoissonRecorrection(
        fullCapped, J, raw, cfg_, N, potentialScale, doping_);
    VectorXd schurStep(3 * N);
    schurStep.segment(0, N) = schurPsi;
    schurStep.segment(N, 2 * N) = schurQfp;

    const auto makeDiagnosticAssembler =
        [&](const RecombinationModelConfig& recombination,
            const ImpactIonizationModelConfig& impact) {
            CoupledDDAssembler diagnostic(
                mesh_,
                matdb_,
                doping_,
                Vt,
                mobilityConfig,
                recombination,
                cfg_.bandgapNarrowing,
                impact,
                fixedCharges_,
                sheetCharges_,
                scaling,
                cfg_.carrierDiagonalFloor,
                cfg_.carrierStatistics);
            configureAssemblerNumerics(diagnostic, &state);
            return diagnostic;
        };
    RecombinationModelConfig noRecombination =
        recombinationModelConfig({"none"}, cfg_.taun, cfg_.taup);
    const ImpactIonizationModelConfig noImpact{};
    CoupledDDAssembler transportAssembler =
        makeDiagnosticAssembler(noRecombination, noImpact);
    CoupledDDAssembler recombinationAssembler =
        makeDiagnosticAssembler(recombinationConfig, noImpact);
    CoupledDDAssembler impactAssembler =
        makeDiagnosticAssembler(noRecombination, cfg_.impactIonization);
    const SparseMatrixd transportJ =
        transportAssembler.assembleJacobian(x, bcs);
    const SparseMatrixd recombinationJ =
        recombinationAssembler.assembleJacobian(x, bcs);
    const SparseMatrixd impactJ =
        impactAssembler.assembleJacobian(x, bcs);
    const SparseMatrixd transportC =
        sparseBlock(transportJ, N, 0, 2 * N, N);
    SparseMatrixd recombinationC = sparseBlock(
        recombinationJ - transportJ, N, 0, 2 * N, N);
    SparseMatrixd impactC = sparseBlock(
        impactJ - transportJ, N, 0, 2 * N, N);
    recombinationC.makeCompressed();
    impactC.makeCompressed();

    std::vector<NewtonSchurLoopComponentEvaluation> loopComponents;
    loopComponents.reserve(3);
    SparseMatrixd componentSum(2 * N, N);
    componentSum.setZero();
    const auto addLoopComponent =
        [&](const std::string& name, const SparseMatrixd& componentC) {
            const Eigen::MatrixXd componentLoop =
                Eigen::MatrixXd(componentC) * aInverseB;
            const Eigen::MatrixXd leaveOutC =
                Eigen::MatrixXd(C) - Eigen::MatrixXd(componentC);
            SparseMatrixd leaveOutSchur =
                (Eigen::MatrixXd(D) - leaveOutC * aInverseB).sparseView();
            leaveOutSchur.makeCompressed();
            const VectorXd leaveOutQfp = linearSolver.solve(
                leaveOutSchur,
                -rQfp - leaveOutC * independentPsi);
            SparseMatrixd onlySchur =
                (Eigen::MatrixXd(D)
                 - Eigen::MatrixXd(componentC) * aInverseB).sparseView();
            onlySchur.makeCompressed();
            const VectorXd onlyQfp = linearSolver.solve(
                onlySchur,
                -rQfp - Eigen::MatrixXd(componentC) * independentPsi);

            NewtonSchurLoopComponentEvaluation component;
            component.name = name;
            component.jacobianQfpPsi = componentC;
            component.effectiveLoop = componentLoop.sparseView();
            component.effectiveLoop.makeCompressed();
            component.leaveOutDeltaPhin =
                leaveOutQfp.segment(0, N) * potentialScale;
            component.leaveOutDeltaPhip =
                leaveOutQfp.segment(N, N) * potentialScale;
            component.onlyDeltaPhin =
                onlyQfp.segment(0, N) * potentialScale;
            component.onlyDeltaPhip =
                onlyQfp.segment(N, N) * potentialScale;
            loopComponents.push_back(std::move(component));
            componentSum += componentC;
        };
    addLoopComponent("transport_boundary", transportC);
    addLoopComponent("srh_auger", recombinationC);
    addLoopComponent("sg_avalanche", impactC);
    const Eigen::MatrixXd componentLoopClosure =
        effectiveLoop - Eigen::MatrixXd(componentSum) * aInverseB;

    VectorXd qfpDirection = independentQfp;
    if (qfpDirection.norm() == 0.0) {
        qfpDirection.segment(0, N) =
            (replacement.electronQuasiFermi_V - state.phin) / potentialScale;
        qfpDirection.segment(N, N) =
            (replacement.holeQuasiFermi_V - state.phip) / potentialScale;
    }
    if (qfpDirection.norm() == 0.0) {
        throw std::runtime_error(
            "NewtonSolver::evaluatePoissonQfpCrossBlockDecomposition: "
            "cannot form a non-zero QFP finite-difference direction.");
    }
    qfpDirection.normalize();
    VectorXd psiDirection =
        -linearSolver.solve(A, B * qfpDirection);
    if (psiDirection.norm() == 0.0) {
        throw std::runtime_error(
            "NewtonSolver::evaluatePoissonQfpCrossBlockDecomposition: "
            "cannot form a non-zero Poisson-response finite-difference direction.");
    }
    psiDirection.normalize();
    constexpr Real directionalStep = 1.0e-7;
    VectorXd qfpPerturbation = VectorXd::Zero(3 * N);
    qfpPerturbation.segment(N, 2 * N) = qfpDirection;
    const VectorXd psiQfpFiniteDifference =
        (assembler.residual(x + directionalStep * qfpPerturbation, bcs)
         - assembler.residual(x - directionalStep * qfpPerturbation, bcs))
        / (2.0 * directionalStep);
    VectorXd psiPerturbation = VectorXd::Zero(3 * N);
    psiPerturbation.segment(0, N) = psiDirection;
    const VectorXd qfpPsiFiniteDifference =
        (assembler.residual(x + directionalStep * psiPerturbation, bcs)
         - assembler.residual(x - directionalStep * psiPerturbation, bcs))
        / (2.0 * directionalStep);
    const VectorXd analyticPsiQfp = B * qfpDirection;
    const VectorXd analyticQfpPsi = C * psiDirection;
    const VectorXd finiteDifferencePsiQfp =
        psiQfpFiniteDifference.segment(0, N);
    const VectorXd finiteDifferenceQfpPsi =
        qfpPsiFiniteDifference.segment(N, 2 * N);

    NewtonPoissonQfpCrossBlockEvaluation evaluation;
    evaluation.residual.raw = raw;
    evaluation.residual.blockNorms = blockResidualInfo(raw, mesh_.numNodes());
    evaluation.residual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.residual.scaledState = assembler.usesScaledState();
    evaluation.residual.potentialScale = potentialScale;
    evaluation.jacobianPsiPsi = A;
    evaluation.jacobianPsiQfp = B;
    evaluation.jacobianQfpPsi = C;
    evaluation.jacobianQfpQfp = D;
    evaluation.effectiveSchurLoop = effectiveLoop.sparseView();
    evaluation.effectiveSchurLoop.makeCompressed();
    evaluation.loopComponents = std::move(loopComponents);
    evaluation.targetDeltaPhin =
        replacement.electronQuasiFermi_V - state.phin;
    evaluation.targetDeltaPhip =
        replacement.holeQuasiFermi_V - state.phip;
    evaluation.independentDeltaPsi = independentPsi * potentialScale;
    evaluation.independentDeltaPhin =
        independentQfp.segment(0, N) * potentialScale;
    evaluation.independentDeltaPhip =
        independentQfp.segment(N, N) * potentialScale;
    evaluation.noPsiQfpDeltaPsi = noPsiQfpPsi * potentialScale;
    evaluation.noPsiQfpDeltaPhin =
        noPsiQfpQfp.segment(0, N) * potentialScale;
    evaluation.noPsiQfpDeltaPhip =
        noPsiQfpQfp.segment(N, N) * potentialScale;
    evaluation.noQfpPsiDeltaPsi = noQfpPsiPsi * potentialScale;
    evaluation.noQfpPsiDeltaPhin =
        noQfpPsiQfp.segment(0, N) * potentialScale;
    evaluation.noQfpPsiDeltaPhip =
        noQfpPsiQfp.segment(N, N) * potentialScale;
    evaluation.schurDeltaPsi = schurPsi * potentialScale;
    evaluation.schurDeltaPhin =
        schurQfp.segment(0, N) * potentialScale;
    evaluation.schurDeltaPhip =
        schurQfp.segment(N, N) * potentialScale;
    evaluation.fullRawDeltaPsi =
        fullRaw.segment(0, N) * potentialScale;
    evaluation.fullRawDeltaPhin =
        fullRaw.segment(N, N) * potentialScale;
    evaluation.fullRawDeltaPhip =
        fullRaw.segment(2 * N, N) * potentialScale;
    evaluation.fullCappedDeltaPsi =
        fullCapped.segment(0, N) * potentialScale;
    evaluation.fullCappedDeltaPhin =
        fullCapped.segment(N, N) * potentialScale;
    evaluation.fullCappedDeltaPhip =
        fullCapped.segment(2 * N, N) * potentialScale;
    evaluation.psiQfpProduct = B * schurQfp;
    evaluation.qfpPsiProduct = C * schurPsi;
    evaluation.qfpFiniteDifferenceDirectionPhin =
        qfpDirection.segment(0, N) * potentialScale;
    evaluation.qfpFiniteDifferenceDirectionPhip =
        qfpDirection.segment(N, N) * potentialScale;
    evaluation.psiFiniteDifferenceDirection =
        psiDirection * potentialScale;
    evaluation.analyticPsiQfpDirectionalDerivative = analyticPsiQfp;
    evaluation.finiteDifferencePsiQfpDirectionalDerivative =
        finiteDifferencePsiQfp;
    evaluation.analyticQfpPsiDirectionalDerivative = analyticQfpPsi;
    evaluation.finiteDifferenceQfpPsiDirectionalDerivative =
        finiteDifferenceQfpPsi;
    if (computeConditionEstimates) {
        evaluation.jacobianPsiPsiCondition =
            matrixConditionEstimate(Eigen::MatrixXd(A));
        evaluation.jacobianPsiPsiEquilibratedCondition =
            matrixConditionEstimate(l2Equilibrated(Eigen::MatrixXd(A)));
        evaluation.jacobianQfpQfpCondition =
            matrixConditionEstimate(Eigen::MatrixXd(D));
        evaluation.jacobianQfpQfpEquilibratedCondition =
            matrixConditionEstimate(l2Equilibrated(Eigen::MatrixXd(D)));
        evaluation.schurCondition = matrixConditionEstimate(schur);
        evaluation.schurEquilibratedCondition =
            matrixConditionEstimate(l2Equilibrated(schur));
        evaluation.effectiveSchurLoopCondition =
            matrixConditionEstimate(effectiveLoop);
    }
    evaluation.jacobianPsiPsiNorm = A.norm();
    evaluation.jacobianPsiQfpNorm = B.norm();
    evaluation.jacobianQfpPsiNorm = C.norm();
    evaluation.jacobianQfpQfpNorm = D.norm();
    evaluation.fullLinearClosureNorm = (J * fullRaw + raw).norm();
    evaluation.schurClosureNorm = (J * schurStep + raw).norm();
    evaluation.schurRelativeClosure =
        evaluation.schurClosureNorm / std::max<Real>(raw.norm(), 1.0);
    evaluation.loopComponentClosureNorm = componentLoopClosure.norm();
    evaluation.finiteDifferenceRelativeStep = directionalStep;
    evaluation.psiQfpDirectionalDerivativeRelativeError =
        relativeVectorDifference(analyticPsiQfp, finiteDifferencePsiQfp);
    evaluation.qfpPsiDirectionalDerivativeRelativeError =
        relativeVectorDifference(analyticQfpPsi, finiteDifferenceQfpPsi);
    return evaluation;
}

NewtonDirectionalDerivativeEvaluation NewtonSolver::evaluateDirectionalDerivative(
    const DDSolution& state,
    const DDSolution& physicalPerturbation,
    bool freezeTransportMobility) const
{
    const int N = static_cast<int>(mesh_.numNodes());
    if (state.psi.size() != N || state.phin.size() != N || state.phip.size() != N ||
        physicalPerturbation.psi.size() != N ||
        physicalPerturbation.phin.size() != N ||
        physicalPerturbation.phip.size() != N) {
        throw std::invalid_argument(
            "NewtonSolver::evaluateDirectionalDerivative: state and perturbation sizes "
            "must match the mesh node count.");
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
        cfg_.carrierStatistics,
        cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    // A perturbation is a tangent vector, not a physical state.  In
    // reference coordinates its quasi-Fermi components only scale; they must
    // not be translated by the state's quasi-Fermi reference.
    VectorXd dx(3 * N);
    dx.segment(0, N) = physicalPerturbation.psi / potentialScale;
    dx.segment(N, N) = physicalPerturbation.phin / potentialScale;
    dx.segment(2 * N, N) = physicalPerturbation.phip / potentialScale;
    if (dx.norm() == 0.0)
        throw std::invalid_argument(
            "NewtonSolver::evaluateDirectionalDerivative: perturbation must be non-zero.");

    const VectorXd raw = assembler.residual(x, bcs);
    const SparseMatrixd J = assembler.assembleJacobian(x, bcs);
    const VectorXd analytic = J * dx;
    CoupledDDFeedbackStateSubstitution frozen;
    if (freezeTransportMobility) {
        if (cfg_.mobility.jacobianFieldDerivatives) {
            throw std::invalid_argument(
                "Frozen mobility JVP requires jacobian_field_derivatives=false.");
        }
        frozen.replaceTransportMobility = true;
        frozen.electronEdgeMobility = VectorXd::Zero(mesh_.numEdges());
        frozen.holeEdgeMobility = VectorXd::Zero(mesh_.numEdges());
        for (const auto& edge : assembler.sgEdgeFluxDiagnostics(x, bcs)) {
            frozen.electronEdgeMobility(static_cast<int>(edge.edgeId)) =
                edge.electronMobility_m2_V_s;
            frozen.holeEdgeMobility(static_cast<int>(edge.edgeId)) =
                edge.holeMobility_m2_V_s;
        }
    }
    VectorXd forward, backward, finiteDifference;
    if (auto runtime = assembler.splitRuntime()) {
        if (freezeTransportMobility)
            throw std::invalid_argument("Split DD frozen mobility JVP is unqualified");
        finiteDifference = runtime->symmetricDifference(x, dx, bcs, forward, backward);
    } else {
    forward = freezeTransportMobility
        ? assembler.feedbackSubstitutionResidual(x + dx, bcs, frozen)
        : assembler.residual(x + dx, bcs);
    backward = freezeTransportMobility
        ? assembler.feedbackSubstitutionResidual(x - dx, bcs, frozen)
        : assembler.residual(x - dx, bcs);
    finiteDifference = 0.5 * (forward - backward);
    }
    const VectorXd error = analytic - finiteDifference;

    NewtonDirectionalDerivativeEvaluation evaluation;
    evaluation.residual.raw = raw;
    evaluation.residual.blockNorms = blockResidualInfo(raw, mesh_.numNodes());
    evaluation.residual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.residual.scaledState = assembler.usesScaledState();
    evaluation.residual.potentialScale = potentialScale;
    evaluation.perturbationPsi = physicalPerturbation.psi;
    evaluation.perturbationPhin = physicalPerturbation.phin;
    evaluation.perturbationPhip = physicalPerturbation.phip;
    evaluation.analyticJv = analytic;
    evaluation.finiteDifferenceJv = finiteDifference;
    evaluation.forwardResidual = forward;
    evaluation.backwardResidual = backward;
    evaluation.perturbationNorm = dx.norm();
    evaluation.analyticNorm = analytic.norm();
    evaluation.finiteDifferenceNorm = finiteDifference.norm();
    evaluation.absoluteError = error.norm();
    evaluation.relativeError = evaluation.absoluteError /
        std::max<Real>(1.0, evaluation.finiteDifferenceNorm);
    return evaluation;
}

NewtonBlockStepEvaluation NewtonSolver::evaluateBlockStep(
    const DDSolution& state,
    const std::string& mode,
    Real damping,
    const std::vector<int>& localCarrierRows) const
{
    if (!std::isfinite(damping) || damping <= 0. || damping > 1.)
        throw std::invalid_argument("Block diagnostic damping must be in (0,1]");
    if (mode != "carrier_local" && !localCarrierRows.empty())
        throw std::invalid_argument("Local rows require carrier_local mode");
    if (mode == "carrier_density" && damping != 1.)
        throw std::invalid_argument("Density diagnostic has its own backtracking");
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
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    const VectorXd raw = assembler.residual(x, bcs);
    const SparseMatrixd J = (cfg_.jacobian == "finite_difference")
        ? assembler.finiteDifferenceJacobian(x, bcs, cfg_.finiteDifferenceStep)
        : assembler.assembleJacobian(x, bcs);

    const int N = static_cast<int>(mesh_.numNodes());
    VectorXd step = VectorXd::Zero(3 * N);
    LinearSolver linearSolver;
    if (mode == "carrier_local") {
        // Restricted QF Newton correction. Densities are reconstructed by the
        // same assembler (including Fermi statistics), never by an exp update.
        if (localCarrierRows.empty() || localCarrierRows.size() > 64)
            throw std::invalid_argument("Local carrier diagnostic requires 1..64 DOFs");
        auto sorted = localCarrierRows;
        std::sort(sorted.begin(), sorted.end());
        if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
            throw std::invalid_argument("Duplicate local carrier row");
        const auto terms = assembler.carrierContinuityTermDiagnostics(x,bcs);
        for (const int k : sorted)
            if (k<0 || k>=2*N || (k<N ? bcs.phin.count(k) : bcs.phip.count(k-N)) ||
                !(k<N ? terms[k].electronContinuityActive : terms[k-N].holeContinuityActive))
                throw std::invalid_argument("Local row must be an active noncontact carrier equation");
        const int M = static_cast<int>(sorted.size());
        Eigen::MatrixXd block(M,M);
        VectorXd rhs(M);
        for (int i=0;i<M;++i) {
            const int k=sorted[i];
            if (k<0 || k>=2*N || !(k<N ? terms[k].electronContinuityActive
                                                       : terms[k-N].holeContinuityActive))
                throw std::invalid_argument("Local row must be an active carrier equation");
            rhs[i]=-raw[N+k];
            for (int j=0;j<M;++j) block(i,j)=J.coeff(N+k,N+sorted[j]);
            const Real scale=block.row(i).cwiseAbs().maxCoeff();
            if (!(scale>0.) || !std::isfinite(scale))
                throw std::runtime_error("Invalid local Jacobian row scale");
            block.row(i)/=scale;rhs[i]/=scale;
        }
        const VectorXd delta=linearSolver.solve(block.sparseView(),rhs);
        if (!delta.allFinite() || (block*delta-rhs).norm()>1e-8*std::max(rhs.norm(),Real{1e-30}))
            throw std::runtime_error("Local carrier linear residual check failed");
        for(int i=0;i<M;++i) step[N+sorted[i]]=delta[i];
    } else if (mode == "poisson_only") {
        const SparseMatrixd block = sparseBlock(J, 0, 0, N, N);
        step.segment(0, N) = linearSolver.solve(block, -raw.segment(0, N));
    } else if (mode == "carrier_only" || mode == "carrier_density") {
        if (mode == "carrier_density" &&
            (usesFermiDirac(cfg_.carrierStatistics) || cfg_.electronQuantumPotential.enabled))
            throw std::invalid_argument("carrier_density candidate requires classical Boltzmann densities");
        if (mode == "carrier_density") {
            for (const auto& [node,value] : bcs.phin)
                if (std::abs(raw(N+node)) > 1e-12)
                    throw std::invalid_argument("carrier_density requires projected carrier contact values");
            for (const auto& [node,value] : bcs.phip)
                if (std::abs(raw(2*N+node)) > 1e-12)
                    throw std::invalid_argument("carrier_density requires projected carrier contact values");
        }
        SparseMatrixd block = sparseBlock(J, N, N, 2 * N, 2 * N);
        VectorXd coordinateFactor=VectorXd::Ones(2*N);
        if (mode == "carrier_density") {
            const VectorXd n=assembler.electronDensity(x),p=assembler.holeDensity(x);
            for(int node=0;node<N;++node) if(assembler.intrinsicDensity()[node]>0.) {
                if (!(n[node]>0.) || !(p[node]>0.))
                    throw std::runtime_error("Nonpositive base density in carrier_density");
                coordinateFactor[node]=-Vt/(potentialScale*n[node]);
                coordinateFactor[N+node]=Vt/(potentialScale*p[node]);
            }
            if (!coordinateFactor.allFinite())
                throw std::runtime_error("Nonfinite density coordinate transformation");
            for(int col=0;col<block.outerSize();++col)
                for(SparseMatrixd::InnerIterator entry(block,col);entry;++entry)
                    entry.valueRef()*=coordinateFactor[col];
        }
        const VectorXd solved=linearSolver.solve(block,-raw.segment(N,2*N));
        step.segment(N,2*N)=solved.cwiseProduct(coordinateFactor);
    } else {
        throw std::invalid_argument(
            "NewtonSolver::evaluateBlockStep: mode must be 'poisson_only' "
            "or 'carrier_only', 'carrier_local' or 'carrier_density'.");
    }

    const Real rawStepNorm = step.norm();
    if (mode == "carrier_density") {
        // The linear system above is solved in density coordinates. Freeze
        // physical row scales during backtracking so a larger trial flux cannot
        // artificially reduce the merit. Poisson remains frozen in this probe.
        const auto terms=assembler.carrierContinuityTermDiagnostics(x,bcs);
        VectorXd weights=VectorXd::Zero(2*N);
        for(int node=0;node<N;++node) {
            const auto& t=terms[node];
            if(t.electronContinuityActive) weights[node]=1./std::max({t.electronFluxAbsSum,
                std::abs(t.electronRecombination),std::abs(t.electronImpact),Real{1e-30}});
            if(t.holeContinuityActive) weights[N+node]=1./std::max({t.holeFluxAbsSum,
                std::abs(t.holeRecombination),std::abs(t.holeImpact),Real{1e-30}});
        }
        const auto merit=[&](const VectorXd& residual) {
            return residual.tail(2*N).cwiseProduct(weights).stableNorm();
        };
        const Real initialMerit=merit(raw);
        const VectorXd direction=step;
        bool accepted=false;
        nlohmann::json backtracks=nlohmann::json::array();
        for(int backtrack=0;backtrack<20;++backtrack) {
            const Real alpha=std::ldexp(Real{1.},-backtrack);
            step=alpha*direction;
            int depletionClips=0;
            for(int node=0;node<N;++node) if(assembler.intrinsicDensity()[node]>0.)
                for(int carrier=0;carrier<2;++carrier) {
                    const int row=(carrier+1)*N+node;
                    const Real sign=carrier==0 ? -1. : 1.;
                    const Real relativeChange=sign*step[row]*potentialScale/Vt;
                    if(!std::isfinite(relativeChange))
                        throw std::runtime_error("Nonfinite carrier density Newton candidate");
                    if(relativeChange < -.9) ++depletionClips;
                    // Limit depletion to 90 percent, then map back to physical QF.
                    step[row]=sign*Vt*std::log1p(std::max(relativeChange,Real{-0.9}))/potentialScale;
                }
            const VectorXd beforeCaps=step;
            applyConfiguredStepCaps(step,cfg_,N,potentialScale,doping_);
            int qfClips=0;
            for(int row=N;row<3*N;++row) if(step[row]!=beforeCaps[row]) ++qfClips;
            const Real trialMerit=merit(assembler.residual(x+step,bcs));
            backtracks.push_back({{"alpha",alpha},{"finite",std::isfinite(trialMerit)},
                {"trial_merit",std::isfinite(trialMerit) ? nlohmann::json(trialMerit) : nlohmann::json(nullptr)},
                {"depletion_clips",depletionClips},{"qf_clips",qfClips}});
            if(std::isfinite(trialMerit) && trialMerit<=initialMerit*(1.-1e-4*alpha)) {
                accepted=true;break;
            }
        }
        if(!accepted) {
            if(!std::isfinite(initialMerit))
                throw std::runtime_error("Nonfinite carrier density base merit");
            throw NewtonBlockNoCandidate(nlohmann::json{
                {"schema","vela.block_candidate_failure.v1"},
                {"failure_class","numerical_no_candidate"},{"mode",mode},
                {"initial_merit",initialMerit},{"backtracks",backtracks}}.dump());
        }
    }
    applyConfiguredStepCaps(step, cfg_, N, potentialScale, doping_);
    step *= damping;
    const VectorXd trialX = assembler.splitRuntime() ? assembler.splitRuntime()->candidate(x,step,1.,assembler.splitRuntime()->low()) : VectorXd(x + step);
    const VectorXd trialRaw = assembler.residual(trialX, bcs);

    NewtonBlockStepEvaluation evaluation;
    evaluation.mode = mode;
    evaluation.residual.raw = raw;
    evaluation.residual.blockNorms = blockResidualInfo(raw, mesh_.numNodes());
    evaluation.residual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.residual.scaledState = assembler.usesScaledState();
    evaluation.residual.potentialScale = potentialScale;
    evaluation.trialResidual.raw = trialRaw;
    evaluation.trialResidual.blockNorms = blockResidualInfo(trialRaw, mesh_.numNodes());
    evaluation.trialResidual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.trialResidual.scaledState = assembler.usesScaledState();
    evaluation.trialResidual.potentialScale = potentialScale;
    evaluation.trialSolution = makeSolution(assembler, trialX, 1);
    evaluation.deltaPsi = step.segment(0, N) * potentialScale;
    evaluation.deltaPhin = step.segment(N, N) * potentialScale;
    evaluation.deltaPhip = step.segment(2 * N, N) * potentialScale;
    evaluation.rawStepNorm = rawStepNorm;
    evaluation.stepNorm = step.norm();
    return evaluation;
}

NewtonRegularizedCarrierStepEvaluation NewtonSolver::evaluateRegularizedCarrierStep(
    const DDSolution& state,
    Real regularizationScale) const
{
    if (!std::isfinite(regularizationScale) || regularizationScale < 0.0) {
        throw std::invalid_argument(
            "NewtonSolver::evaluateRegularizedCarrierStep: "
            "regularization scale must be finite and non-negative.");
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
        cfg_.carrierStatistics,
        cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    const VectorXd raw = assembler.residual(x, bcs);
    const SparseMatrixd J = (cfg_.jacobian == "finite_difference")
        ? assembler.finiteDifferenceJacobian(x, bcs, cfg_.finiteDifferenceStep)
        : assembler.assembleJacobian(x, bcs);

    const int N = static_cast<int>(mesh_.numNodes());
    const SparseMatrixd carrierBlock = sparseBlock(J, N, N, 2 * N, 2 * N);
    std::vector<Real> rowAbsSums(static_cast<std::size_t>(2 * N), 0.0);
    for (int col = 0; col < carrierBlock.outerSize(); ++col) {
        for (SparseMatrixd::InnerIterator it(carrierBlock, col); it; ++it) {
            rowAbsSums[static_cast<std::size_t>(it.row())] += std::abs(it.value());
        }
    }

    SparseMatrixd regularizedBlock = carrierBlock;
    Real regularizationDiagonalNormSq = 0.0;
    for (int row = 0; row < 2 * N; ++row) {
        if ((row < N && bcs.phin.contains(row)) ||
            (row >= N && bcs.phip.contains(row - N)))
            continue;
        const Real diagonal = carrierBlock.coeff(row, row);
        const Real sign = diagonal < 0.0 ? -1.0 : 1.0;
        const Real addition =
            sign * regularizationScale * rowAbsSums[static_cast<std::size_t>(row)];
        regularizedBlock.coeffRef(row, row) += addition;
        regularizationDiagonalNormSq += addition * addition;
    }
    regularizedBlock.makeCompressed();

    VectorXd step = VectorXd::Zero(3 * N);
    LinearSolver linearSolver;
    step.segment(N, 2 * N) =
        linearSolver.solve(regularizedBlock, -raw.segment(N, 2 * N));

    const Real rawStepNorm = step.norm();
    applyConfiguredStepCaps(step, cfg_, N, potentialScale, doping_);
    const VectorXd trialX = assembler.splitRuntime() ? assembler.splitRuntime()->candidate(x,step,1.,assembler.splitRuntime()->low()) : VectorXd(x + step);
    const VectorXd trialRaw = assembler.residual(trialX, bcs);

    NewtonRegularizedCarrierStepEvaluation evaluation;
    evaluation.regularizationScale = regularizationScale;
    evaluation.residual.raw = raw;
    evaluation.residual.blockNorms = blockResidualInfo(raw, mesh_.numNodes());
    evaluation.residual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.residual.scaledState = assembler.usesScaledState();
    evaluation.residual.potentialScale = potentialScale;
    evaluation.trialResidual.raw = trialRaw;
    evaluation.trialResidual.blockNorms = blockResidualInfo(trialRaw, mesh_.numNodes());
    evaluation.trialResidual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.trialResidual.scaledState = assembler.usesScaledState();
    evaluation.trialResidual.potentialScale = potentialScale;
    evaluation.trialSolution = makeSolution(assembler, trialX, 1);
    evaluation.deltaPsi = step.segment(0, N) * potentialScale;
    evaluation.deltaPhin = step.segment(N, N) * potentialScale;
    evaluation.deltaPhip = step.segment(2 * N, N) * potentialScale;
    evaluation.rawStepNorm = rawStepNorm;
    evaluation.stepNorm = step.norm();
    evaluation.regularizationDiagonalNorm = std::sqrt(regularizationDiagonalNormSq);
    return evaluation;
}

NewtonCarrierRowDiagnosticsEvaluation NewtonSolver::evaluateCarrierRowDiagnostics(
    const DDSolution& state) const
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
        cfg_.carrierStatistics,
        cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    const VectorXd raw = assembler.residual(x, bcs);
    const SparseMatrixd J = (cfg_.jacobian == "finite_difference")
        ? assembler.finiteDifferenceJacobian(x, bcs, cfg_.finiteDifferenceStep)
        : assembler.assembleJacobian(x, bcs);

    const int N = static_cast<int>(mesh_.numNodes());
    const SparseMatrixd carrierBlock = sparseBlock(J, N, N, 2 * N, 2 * N);
    LinearSolver linearSolver;
    VectorXd rawStep = VectorXd::Zero(3 * N);
    rawStep.segment(N, 2 * N) =
        linearSolver.solve(carrierBlock, -raw.segment(N, 2 * N));
    VectorXd cappedStep = rawStep;
    applyConfiguredStepCaps(cappedStep, cfg_, N, potentialScale, doping_);

    std::vector<Real> electronRowAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> holeRowAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronRowL2Sq(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> holeRowL2Sq(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronPsiColumnAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronPhinColumnAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronPhipColumnAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronContactColumnAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronFreeColumnAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronPsiContactColumnAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronPsiFreeColumnAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronPhinContactColumnAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronPhinFreeColumnAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronPhipContactColumnAbs(static_cast<std::size_t>(N), 0.0);
    std::vector<Real> electronPhipFreeColumnAbs(static_cast<std::size_t>(N), 0.0);
    const std::vector<bool> contactNodes = detail::contactNodeMask(mesh_);
    for (int col = 0; col < J.outerSize(); ++col) {
        for (SparseMatrixd::InnerIterator it(J, col); it; ++it) {
            const int row = static_cast<int>(it.row());
            const Real value = it.value();
            if (row >= N && row < 2 * N) {
                const std::size_t node = static_cast<std::size_t>(row - N);
                const Real absValue = std::abs(value);
                electronRowAbs[node] += absValue;
                electronRowL2Sq[node] += value * value;
                const std::size_t columnNode =
                    static_cast<std::size_t>(col % N);
                const bool contactColumn = contactNodes[columnNode];
                if (col < N) {
                    electronPsiColumnAbs[node] += absValue;
                    (contactColumn ? electronPsiContactColumnAbs
                                   : electronPsiFreeColumnAbs)[node] += absValue;
                } else if (col < 2 * N) {
                    electronPhinColumnAbs[node] += absValue;
                    (contactColumn ? electronPhinContactColumnAbs
                                   : electronPhinFreeColumnAbs)[node] += absValue;
                } else {
                    electronPhipColumnAbs[node] += absValue;
                    (contactColumn ? electronPhipContactColumnAbs
                                   : electronPhipFreeColumnAbs)[node] += absValue;
                }
                if (contactColumn)
                    electronContactColumnAbs[node] += absValue;
                else
                    electronFreeColumnAbs[node] += absValue;
            } else if (row >= 2 * N && row < 3 * N) {
                const std::size_t node = static_cast<std::size_t>(row - 2 * N);
                holeRowAbs[node] += std::abs(value);
                holeRowL2Sq[node] += value * value;
            }
        }
    }

    NewtonCarrierRowDiagnosticsEvaluation evaluation;
    evaluation.residual.raw = raw;
    evaluation.residual.blockNorms = blockResidualInfo(raw, mesh_.numNodes());
    evaluation.residual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.residual.scaledState = assembler.usesScaledState();
    evaluation.residual.potentialScale = potentialScale;
    evaluation.potentialScale = potentialScale;
    evaluation.rawCarrierStepNorm = rawStep.norm();
    evaluation.cappedCarrierStepNorm = cappedStep.norm();
    evaluation.rows.reserve(static_cast<std::size_t>(N));
    for (int i = 0; i < N; ++i) {
        const int eRow = N + i;
        const int hRow = 2 * N + i;
        const Real eDiag = J.coeff(eRow, eRow);
        const Real hDiag = J.coeff(hRow, hRow);
        NewtonCarrierRowDiagnostic row;
        row.nodeId = static_cast<Index>(i);
        row.electronResidual = raw(eRow);
        row.holeResidual = raw(hRow);
        row.electronDiagonal = eDiag;
        row.holeDiagonal = hDiag;
        row.electronRowAbsSum = electronRowAbs[static_cast<std::size_t>(i)];
        row.holeRowAbsSum = holeRowAbs[static_cast<std::size_t>(i)];
        row.electronOffdiagAbsSum = row.electronRowAbsSum - std::abs(eDiag);
        row.holeOffdiagAbsSum = row.holeRowAbsSum - std::abs(hDiag);
        row.electronRowL2Norm =
            std::sqrt(electronRowL2Sq[static_cast<std::size_t>(i)]);
        row.holeRowL2Norm =
            std::sqrt(holeRowL2Sq[static_cast<std::size_t>(i)]);
        row.electronPsiColumnAbsSum =
            electronPsiColumnAbs[static_cast<std::size_t>(i)];
        row.electronPhinColumnAbsSum =
            electronPhinColumnAbs[static_cast<std::size_t>(i)];
        row.electronPhipColumnAbsSum =
            electronPhipColumnAbs[static_cast<std::size_t>(i)];
        row.electronContactColumnAbsSum =
            electronContactColumnAbs[static_cast<std::size_t>(i)];
        row.electronFreeColumnAbsSum =
            electronFreeColumnAbs[static_cast<std::size_t>(i)];
        row.electronPsiContactColumnAbsSum =
            electronPsiContactColumnAbs[static_cast<std::size_t>(i)];
        row.electronPsiFreeColumnAbsSum =
            electronPsiFreeColumnAbs[static_cast<std::size_t>(i)];
        row.electronPhinContactColumnAbsSum =
            electronPhinContactColumnAbs[static_cast<std::size_t>(i)];
        row.electronPhinFreeColumnAbsSum =
            electronPhinFreeColumnAbs[static_cast<std::size_t>(i)];
        row.electronPhipContactColumnAbsSum =
            electronPhipContactColumnAbs[static_cast<std::size_t>(i)];
        row.electronPhipFreeColumnAbsSum =
            electronPhipFreeColumnAbs[static_cast<std::size_t>(i)];
        row.rawDeltaPhin_V = rawStep(N + i) * potentialScale;
        row.rawDeltaPhip_V = rawStep(2 * N + i) * potentialScale;
        row.cappedDeltaPhin_V = cappedStep(N + i) * potentialScale;
        row.cappedDeltaPhip_V = cappedStep(2 * N + i) * potentialScale;
        evaluation.rows.push_back(row);
    }
    return evaluation;
}

NewtonPoissonLinearDiagnosticsEvaluation
NewtonSolver::evaluatePoissonLinearDiagnostics(
    const DDSolution& state,
    Index focusNode) const
{
    const int N = static_cast<int>(mesh_.numNodes());
    if (focusNode < 0 || focusNode >= N)
        throw std::invalid_argument(
            "NewtonSolver::evaluatePoissonLinearDiagnostics: focus node is out of range.");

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
    recombinationConfig.bandToBand = cfg_.bandToBand;
    const DDScalingSpec scaling = buildScalingSpec();
    CoupledDDAssembler assembler(
        mesh_, matdb_, doping_, Vt, mobilityConfig, recombinationConfig,
        cfg_.bandgapNarrowing, cfg_.impactIonization, fixedCharges_,
        sheetCharges_, scaling, cfg_.carrierDiagonalFloor,
        cfg_.carrierStatistics, cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    const VectorXd raw = assembler.residual(x, bcs);
    SparseMatrixd J = (cfg_.jacobian == "finite_difference")
        ? assembler.finiteDifferenceJacobian(x, bcs, cfg_.finiteDifferenceStep)
        : assembler.assembleJacobian(x, bcs);
    addCarrierRowRegularization(J, N, cfg_.carrierRegularizationScale, bcs);

    const VectorXd rowWeights = continuityRowWeights(
        assembler, x, bcs, cfg_.continuityRowScaling);
    const SparseMatrixd productionMatrix = cfg_.continuityRowScaling.enabled
        ? leftScaleRows(J, rowWeights)
        : J;
    VectorXd productionRhs = -raw;
    if (cfg_.continuityRowScaling.enabled)
        productionRhs = -raw.cwiseProduct(rowWeights);

    LinearSolver rawSolver;
    const VectorXd rawStep = rawSolver.solve(productionMatrix, productionRhs);
    const TwoSidedL2EquilibratedSystem equilibrated =
        twoSidedL2Equilibrate(productionMatrix, productionRhs);
    LinearSolver equilibratedSolver;
    const VectorXd equilibratedCoordinates =
        equilibratedSolver.solve(equilibrated.matrix, equilibrated.rhs);
    const VectorXd equilibratedStep =
        equilibratedCoordinates.cwiseProduct(equilibrated.columnScale);

    const VectorXd rawClosure = J * rawStep + raw;
    const VectorXd equilibratedClosure = J * equilibratedStep + raw;
    const Real closureScale = std::max<Real>(1.0, raw.norm());
    const SparseMatrixd poissonBlock = sparseBlock(J, 0, 0, N, N);
    const VectorXd poissonRows = sparseRowL2Norms(poissonBlock);
    const VectorXd poissonColumns = sparseColumnL2Norms(poissonBlock);
    const VectorXd fullRows = sparseRowL2Norms(J);
    const VectorXd fullColumns = sparseColumnL2Norms(J);

    std::vector<Index> patchNodes;
    patchNodes.push_back(focusNode);
    for (SparseMatrixd::InnerIterator entry(poissonBlock, focusNode); entry; ++entry) {
        if (entry.row() != focusNode)
            patchNodes.push_back(static_cast<Index>(entry.row()));
    }
    for (int column = 0; column < poissonBlock.outerSize(); ++column) {
        if (column != focusNode && poissonBlock.coeff(focusNode, column) != 0.0)
            patchNodes.push_back(static_cast<Index>(column));
    }
    std::sort(patchNodes.begin(), patchNodes.end());
    patchNodes.erase(std::unique(patchNodes.begin(), patchNodes.end()), patchNodes.end());

    Eigen::MatrixXd patch = Eigen::MatrixXd::Zero(
        static_cast<int>(patchNodes.size()), static_cast<int>(patchNodes.size()));
    for (int row = 0; row < patch.rows(); ++row) {
        for (int column = 0; column < patch.cols(); ++column) {
            patch(row, column) = poissonBlock.coeff(
                patchNodes[static_cast<std::size_t>(row)],
                patchNodes[static_cast<std::size_t>(column)]);
        }
    }

    NewtonPoissonLinearDiagnosticsEvaluation evaluation;
    evaluation.residual.raw = raw;
    evaluation.residual.blockNorms = blockResidualInfo(raw, mesh_.numNodes());
    evaluation.residual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.residual.scaledState = assembler.usesScaledState();
    evaluation.residual.potentialScale = potentialScale;
    evaluation.focusNode = focusNode;
    evaluation.focusPatchNodes = patchNodes;
    evaluation.focusPatchRawCondition = matrixConditionEstimate(patch);
    evaluation.focusPatchEquilibratedCondition =
        matrixConditionEstimate(l2Equilibrated(patch));
    evaluation.potentialScale = potentialScale;
    evaluation.poissonRowNormSpread = positiveNormSpread(poissonRows);
    evaluation.poissonColumnNormSpread = positiveNormSpread(poissonColumns);
    evaluation.fullRowNormSpread = positiveNormSpread(fullRows);
    evaluation.fullColumnNormSpread = positiveNormSpread(fullColumns);
    evaluation.rawStepNorm = rawStep.norm();
    evaluation.equilibratedStepNorm = equilibratedStep.norm();
    evaluation.rawLinearClosureNorm = rawClosure.norm();
    evaluation.equilibratedLinearClosureNorm = equilibratedClosure.norm();
    evaluation.rawRelativeLinearClosure = rawClosure.norm() / closureScale;
    evaluation.equilibratedRelativeLinearClosure =
        equilibratedClosure.norm() / closureScale;
    evaluation.relativeStepDifference =
        (rawStep - equilibratedStep).norm() /
        std::max<Real>(1.0, std::max(rawStep.norm(), equilibratedStep.norm()));
    evaluation.rows.reserve(static_cast<std::size_t>(N));
    for (int node = 0; node < N; ++node) {
        NewtonPoissonLinearRowDiagnostic row;
        row.nodeId = static_cast<Index>(node);
        row.residual = raw(node);
        row.diagonal = J.coeff(node, node);
        row.poissonRowL2Norm = poissonRows(node);
        row.poissonColumnL2Norm = poissonColumns(node);
        row.fullRowL2Norm = fullRows(node);
        row.fullColumnL2Norm = fullColumns(node);
        row.rawDeltaPsi_V = rawStep(node) * potentialScale;
        row.equilibratedDeltaPsi_V = equilibratedStep(node) * potentialScale;
        evaluation.rows.push_back(row);
    }
    return evaluation;
}

NewtonCarrierBlockDecompositionEvaluation
NewtonSolver::evaluateCarrierBlockDecomposition(const DDSolution& state) const
{
    const int N = static_cast<int>(mesh_.numNodes());
    if (state.psi.size() != N || state.phin.size() != N || state.phip.size() != N) {
        throw std::invalid_argument(
            "NewtonSolver::evaluateCarrierBlockDecomposition: state size must "
            "match the mesh node count.");
    }

    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    const MobilityModelConfig mobilityConfig = cfg_.mobility;
    const DDScalingSpec scaling = buildScalingSpec();
    const auto makeRecombinationConfig =
        [&](const std::vector<std::string>& models) {
            RecombinationModelConfig config =
                recombinationModelConfig(
                    models, cfg_.taun, cfg_.taup, cfg_.srhDopingDependence);
            config.activeMaterials = cfg_.recombinationMaterials;
            config.volumePolicy = cfg_.recombinationVolumePolicy;
            config.augerCn = cfg_.augerCn;
            config.augerCp = cfg_.augerCp;
            config.augerDensityDependence = cfg_.augerDensityDependence;
            config.augerWithGeneration = cfg_.augerWithGeneration;
            config.augerExcessProduct = cfg_.augerExcessProduct;
            if (models.size() != 1 || models.front() != "none")
                config.bandToBand = cfg_.bandToBand;
            return config;
        };
    const RecombinationModelConfig noRecombinationConfig =
        makeRecombinationConfig({"none"});
    const RecombinationModelConfig recombinationConfig =
        makeRecombinationConfig(cfg_.recombination);
    const ImpactIonizationModelConfig noImpactConfig{};
    const auto makeAssembler =
        [&](const RecombinationModelConfig& recombination,
            const ImpactIonizationModelConfig& impact) {
            CoupledDDAssembler assembler(
                mesh_, matdb_, doping_, Vt, mobilityConfig, recombination,
                cfg_.bandgapNarrowing, impact, fixedCharges_, sheetCharges_,
                scaling, cfg_.carrierDiagonalFloor, cfg_.carrierStatistics,
                cfg_.electronQuantumPotential);
            restoreElectronQuantumPotential(assembler, state);
            configureAssemblerNumerics(assembler, &state);
            return assembler;
        };

    CoupledDDAssembler fullAssembler =
        makeAssembler(recombinationConfig, cfg_.impactIonization);
    CoupledDDAssembler noRecombinationAssembler =
        makeAssembler(noRecombinationConfig, cfg_.impactIonization);
    CoupledDDAssembler noImpactAssembler =
        makeAssembler(recombinationConfig, noImpactConfig);
    CoupledDDAssembler transportAssembler =
        makeAssembler(noRecombinationConfig, noImpactConfig);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(fullAssembler);
    const Real potentialScale =
        fullAssembler.usesScaledState() ? fullAssembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(fullAssembler, state, bcs);
    const VectorXd raw = fullAssembler.residual(x, bcs);
    const VectorXd noRecombinationRaw =
        noRecombinationAssembler.residual(x, bcs);
    const VectorXd noImpactRaw = noImpactAssembler.residual(x, bcs);
    const VectorXd transportRaw = transportAssembler.residual(x, bcs);

    const auto carrierBlock = [&](CoupledDDAssembler& assembler) {
        return sparseBlock(
            assembler.assembleJacobian(x, bcs), N, N, 2 * N, 2 * N);
    };
    const SparseMatrixd fullBlock = carrierBlock(fullAssembler);
    const SparseMatrixd noRecombinationBlock =
        carrierBlock(noRecombinationAssembler);
    const SparseMatrixd noImpactBlock = carrierBlock(noImpactAssembler);
    const SparseMatrixd transportBlock = carrierBlock(transportAssembler);
    const VectorXd carrierResidual = raw.segment(N, 2 * N);
    const VectorXd allRowWeights = continuityRowWeights(
        fullAssembler, x, bcs, cfg_.continuityRowScaling);
    const VectorXd carrierRowWeights = allRowWeights.segment(N, 2 * N);

    std::vector<int> freeUnknowns;
    freeUnknowns.reserve(static_cast<std::size_t>(2 * N));
    for (int node = 0; node < N; ++node) {
        if (bcs.phin.find(static_cast<Index>(node)) == bcs.phin.end())
            freeUnknowns.push_back(node);
    }
    const int freeElectronUnknowns = static_cast<int>(freeUnknowns.size());
    for (int node = 0; node < N; ++node) {
        if (bcs.phip.find(static_cast<Index>(node)) == bcs.phip.end())
            freeUnknowns.push_back(N + node);
    }
    const int freeHoleUnknowns =
        static_cast<int>(freeUnknowns.size()) - freeElectronUnknowns;

    const auto reduceMatrix = [&](const SparseMatrixd& matrix) {
        Eigen::MatrixXd reduced = Eigen::MatrixXd::Zero(
            static_cast<int>(freeUnknowns.size()),
            static_cast<int>(freeUnknowns.size()));
        for (int row = 0; row < reduced.rows(); ++row) {
            for (int col = 0; col < reduced.cols(); ++col) {
                reduced(row, col) = matrix.coeff(
                    freeUnknowns[static_cast<std::size_t>(row)],
                    freeUnknowns[static_cast<std::size_t>(col)]);
            }
        }
        return reduced;
    };
    const auto reduceVector = [&](const VectorXd& vector) {
        VectorXd reduced(static_cast<int>(freeUnknowns.size()));
        for (int row = 0; row < reduced.size(); ++row)
            reduced(row) = vector(freeUnknowns[static_cast<std::size_t>(row)]);
        return reduced;
    };
    const Eigen::MatrixXd fullReduced = reduceMatrix(fullBlock);
    const Eigen::MatrixXd noRecombinationReduced =
        reduceMatrix(noRecombinationBlock);
    const Eigen::MatrixXd noImpactReduced = reduceMatrix(noImpactBlock);
    const Eigen::MatrixXd transportReduced = reduceMatrix(transportBlock);
    const Eigen::MatrixXd recombinationReduced =
        noImpactReduced - transportReduced;
    const Eigen::MatrixXd avalancheReduced = fullReduced - noImpactReduced;
    Eigen::MatrixXd avalancheDiagonalReduced = avalancheReduced;
    avalancheDiagonalReduced.block(
        0, freeElectronUnknowns,
        freeElectronUnknowns, freeHoleUnknowns).setZero();
    avalancheDiagonalReduced.block(
        freeElectronUnknowns, 0,
        freeHoleUnknowns, freeElectronUnknowns).setZero();
    const Eigen::MatrixXd avalancheCrossReduced =
        avalancheReduced - avalancheDiagonalReduced;
    const VectorXd transportReducedRhs = -reduceVector(transportRaw.segment(N, 2 * N));
    const VectorXd recombinationReducedRhs = -reduceVector(
        noImpactRaw.segment(N, 2 * N) - transportRaw.segment(N, 2 * N));
    const VectorXd avalancheReducedRhs = -reduceVector(
        raw.segment(N, 2 * N) - noImpactRaw.segment(N, 2 * N));
    const VectorXd reducedRowWeights = reduceVector(carrierRowWeights);
    Eigen::MatrixXd rowScaledReduced = fullReduced;
    for (int row = 0; row < rowScaledReduced.rows(); ++row)
        rowScaledReduced.row(row) *= reducedRowWeights(row);

    NewtonCarrierBlockDecompositionEvaluation evaluation;
    evaluation.residual.raw = raw;
    evaluation.residual.blockNorms = blockResidualInfo(raw, mesh_.numNodes());
    evaluation.residual.intrinsicDensity = fullAssembler.intrinsicDensity();
    evaluation.residual.scaledState = fullAssembler.usesScaledState();
    evaluation.residual.potentialScale = potentialScale;
    evaluation.freeElectronUnknowns = static_cast<Index>(freeElectronUnknowns);
    evaluation.freeHoleUnknowns = static_cast<Index>(freeHoleUnknowns);
    evaluation.rawCondition = matrixConditionEstimate(fullReduced);
    evaluation.rowScaledCondition = matrixConditionEstimate(rowScaledReduced);
    evaluation.l2EquilibratedCondition =
        matrixConditionEstimate(l2Equilibrated(fullReduced));

    const auto subBlockNorm = [&](const Eigen::MatrixXd& matrix,
                                  int rowStart,
                                  int rowCount,
                                  int colStart,
                                  int colCount) {
        if (rowCount == 0 || colCount == 0)
            return Real{0.0};
        return matrix.block(rowStart, colStart, rowCount, colCount).norm();
    };
    evaluation.electronElectronNorm = subBlockNorm(
        fullReduced, 0, freeElectronUnknowns, 0, freeElectronUnknowns);
    evaluation.electronHoleNorm = subBlockNorm(
        fullReduced, 0, freeElectronUnknowns,
        freeElectronUnknowns, freeHoleUnknowns);
    evaluation.holeElectronNorm = subBlockNorm(
        fullReduced, freeElectronUnknowns, freeHoleUnknowns,
        0, freeElectronUnknowns);
    evaluation.holeHoleNorm = subBlockNorm(
        fullReduced, freeElectronUnknowns, freeHoleUnknowns,
        freeElectronUnknowns, freeHoleUnknowns);
    const auto crossNorm = [&](const Eigen::MatrixXd& matrix) {
        return std::hypot(
            subBlockNorm(matrix, 0, freeElectronUnknowns,
                         freeElectronUnknowns, freeHoleUnknowns),
            subBlockNorm(matrix, freeElectronUnknowns, freeHoleUnknowns,
                         0, freeElectronUnknowns));
    };
    evaluation.crossCarrierNormFraction = fullReduced.norm() > 0.0
        ? crossNorm(fullReduced) / fullReduced.norm()
        : 0.0;
    evaluation.recombinationCrossNorm =
        crossNorm(fullReduced - noRecombinationReduced);
    evaluation.avalancheCrossNorm = crossNorm(fullReduced - noImpactReduced);
    evaluation.transportCrossNorm = crossNorm(transportReduced);

    const auto positiveSpread = [](const VectorXd& values) {
        Real smallest = std::numeric_limits<Real>::infinity();
        Real largest = 0.0;
        for (int i = 0; i < values.size(); ++i) {
            if (values(i) > 0.0 && std::isfinite(values(i))) {
                smallest = std::min(smallest, values(i));
                largest = std::max(largest, values(i));
            }
        }
        return std::isfinite(smallest) && smallest > 0.0
            ? largest / smallest
            : Real{0.0};
    };
    VectorXd columnNorms(fullReduced.cols());
    VectorXd rowNorms(fullReduced.rows());
    for (int i = 0; i < fullReduced.cols(); ++i)
        columnNorms(i) = fullReduced.col(i).norm();
    for (int i = 0; i < fullReduced.rows(); ++i)
        rowNorms(i) = fullReduced.row(i).norm();
    evaluation.freeColumnNormSpread = positiveSpread(columnNorms);
    evaluation.freeRowNormSpread = positiveSpread(rowNorms);
    evaluation.rowWeightSpread = positiveSpread(reducedRowWeights);

    LinearSolver linearSolver;
    const auto solve = [&](const std::string& name,
                           const SparseMatrixd& matrix,
                           const VectorXd& equationResidual) {
        NewtonCarrierBlockSolveVariantEvaluation result;
        result.name = name;
        const VectorXd delta = linearSolver.solve(matrix, -equationResidual);
        result.deltaPhin = delta.head(N) * potentialScale;
        result.deltaPhip = delta.tail(N) * potentialScale;
        result.scaledStepNorm = delta.norm();
        result.physicalStepNorm_V = delta.norm() * potentialScale;
        result.relativeLinearClosure = equationResidual.norm() > 0.0
            ? (matrix * delta + equationResidual).norm() /
                equationResidual.norm()
            : (matrix * delta).norm();
        return std::pair<NewtonCarrierBlockSolveVariantEvaluation, VectorXd>{
            std::move(result), delta};
    };
    auto [fullSolve, fullDelta] = solve("full", fullBlock, carrierResidual);
    evaluation.solveVariants.push_back(std::move(fullSolve));
    auto appendVariant = [&](NewtonCarrierBlockSolveVariantEvaluation variant,
                             const VectorXd& delta) {
        const Real fullNorm = fullDelta.norm();
        variant.relativeDifferenceFromFull = fullNorm > 0.0
            ? (delta - fullDelta).norm() / fullNorm
            : delta.norm();
        const Real denominator = delta.norm() * fullNorm;
        variant.cosineWithFull = denominator > 0.0
            ? delta.dot(fullDelta) / denominator
            : 0.0;
        evaluation.solveVariants.push_back(std::move(variant));
    };
    evaluation.solveVariants.front().relativeDifferenceFromFull = 0.0;
    evaluation.solveVariants.front().cosineWithFull = 1.0;

    const SparseMatrixd rowScaledBlock =
        leftScaleRows(fullBlock, carrierRowWeights);
    const VectorXd rowScaledResidual =
        carrierResidual.cwiseProduct(carrierRowWeights);
    auto [rowScaledSolve, rowScaledDelta] =
        solve("row_scaled", rowScaledBlock, rowScaledResidual);
    appendVariant(std::move(rowScaledSolve), rowScaledDelta);

    Eigen::MatrixXd noCrossDense(fullBlock);
    noCrossDense.block(0, N, N, N).setZero();
    noCrossDense.block(N, 0, N, N).setZero();
    SparseMatrixd noCrossBlock = noCrossDense.sparseView();
    auto [noCrossSolve, noCrossDelta] =
        solve("no_cross_carrier", noCrossBlock, carrierResidual);
    appendVariant(std::move(noCrossSolve), noCrossDelta);
    auto [noRecombinationSolve, noRecombinationDelta] =
        solve("no_recombination", noRecombinationBlock, carrierResidual);
    appendVariant(std::move(noRecombinationSolve), noRecombinationDelta);
    auto [noAvalancheSolve, noAvalancheDelta] =
        solve("no_avalanche", noImpactBlock, carrierResidual);
    appendVariant(std::move(noAvalancheSolve), noAvalancheDelta);
    auto [transportSolve, transportDelta] =
        solve("transport_only", transportBlock, carrierResidual);
    appendVariant(std::move(transportSolve), transportDelta);

    evaluation.columns.reserve(freeUnknowns.size());
    for (int reducedColumn = 0;
         reducedColumn < fullReduced.cols(); ++reducedColumn) {
        const int carrierDof =
            freeUnknowns[static_cast<std::size_t>(reducedColumn)];
        const bool electron = carrierDof < N;
        const Real columnNorm = fullReduced.col(reducedColumn).norm();
        const Real electronRows = freeElectronUnknowns > 0
            ? fullReduced.col(reducedColumn).head(freeElectronUnknowns).norm()
            : 0.0;
        const Real holeRows = freeHoleUnknowns > 0
            ? fullReduced.col(reducedColumn).tail(freeHoleUnknowns).norm()
            : 0.0;
        NewtonCarrierBlockColumnDiagnostic column;
        column.carrier = electron ? "electron" : "hole";
        column.nodeId = static_cast<Index>(electron ? carrierDof : carrierDof - N);
        column.reducedColumn = static_cast<Index>(reducedColumn);
        column.diagonal = fullReduced(reducedColumn, reducedColumn);
        column.columnL2Norm = columnNorm;
        column.electronRowL2Norm = electronRows;
        column.holeRowL2Norm = holeRows;
        column.diagonalFraction = columnNorm > 0.0
            ? std::abs(column.diagonal) / columnNorm
            : 0.0;
        column.crossCarrierRowFraction = columnNorm > 0.0
            ? (electron ? holeRows : electronRows) / columnNorm
            : 0.0;
        column.continuityRowWeight = carrierRowWeights(carrierDof);
        column.residual = carrierResidual(carrierDof);
        column.fullDeltaQfp_V = fullDelta(carrierDof) * potentialScale;
        evaluation.columns.push_back(std::move(column));
    }

    if (!freeUnknowns.empty()) {
        const Eigen::JacobiSVD<Eigen::MatrixXd> svd(
            fullReduced, Eigen::ComputeFullU | Eigen::ComputeFullV);
        const VectorXd singular = svd.singularValues();
        const VectorXd reducedRhs = -reduceVector(carrierResidual);
        const VectorXd reducedDelta = reduceVector(fullDelta);
        const VectorXd reducedNoCrossDelta = reduceVector(noCrossDelta);
        const VectorXd reducedNoRecombinationDelta =
            reduceVector(noRecombinationDelta);
        const VectorXd reducedNoAvalancheDelta = reduceVector(noAvalancheDelta);
        const VectorXd reducedTransportDelta = reduceVector(transportDelta);
        const Real rhsEnergy = reducedRhs.squaredNorm();
        const Real stepEnergy = reducedDelta.squaredNorm();
        const Real largest = singular.size() > 0 ? singular(0) : 0.0;
        evaluation.singularModes.reserve(
            static_cast<std::size_t>(singular.size()));
        for (int mode = 0; mode < singular.size(); ++mode) {
            const VectorXd right = svd.matrixV().col(mode);
            const VectorXd left = svd.matrixU().col(mode);
            const Real rhsProjection = left.dot(reducedRhs);
            // Project the step produced by the production sparse solver rather
            // than reconstructing it as U^T b / sigma.  The raw carrier block
            // spans many scale-separated directions below the dense-SVD rank
            // threshold; dropping those modes would hide where the actual
            // Newton update lives.
            const Real stepAmplitude = right.dot(reducedDelta);
            Eigen::Index topRight = 0;
            Eigen::Index topLeft = 0;
            right.cwiseAbs().maxCoeff(&topRight);
            left.cwiseAbs().maxCoeff(&topLeft);
            const int topRightDof =
                freeUnknowns[static_cast<std::size_t>(topRight)];
            const int topLeftDof =
                freeUnknowns[static_cast<std::size_t>(topLeft)];
            NewtonCarrierBlockSingularModeDiagnostic record;
            record.modeIndex = static_cast<Index>(mode);
            record.singularValue = singular(mode);
            record.relativeSingularValue = largest > 0.0
                ? singular(mode) / largest
                : 0.0;
            record.rhsProjection = rhsProjection;
            record.rhsEnergyFraction = rhsEnergy > 0.0
                ? rhsProjection * rhsProjection / rhsEnergy
                : 0.0;
            record.stepAmplitude = stepAmplitude;
            record.stepEnergyFraction = stepEnergy > 0.0
                ? stepAmplitude * stepAmplitude / stepEnergy
                : 0.0;
            record.transportJacobianProjection =
                left.dot(transportReduced * right);
            record.recombinationJacobianProjection =
                left.dot(recombinationReduced * right);
            record.avalancheDiagonalJacobianProjection =
                left.dot(avalancheDiagonalReduced * right);
            record.avalancheCrossJacobianProjection =
                left.dot(avalancheCrossReduced * right);
            record.jacobianProjectionClosure =
                record.transportJacobianProjection +
                record.recombinationJacobianProjection +
                record.avalancheDiagonalJacobianProjection +
                record.avalancheCrossJacobianProjection - singular(mode);
            record.transportRhsProjection = left.dot(transportReducedRhs);
            record.recombinationRhsProjection =
                left.dot(recombinationReducedRhs);
            record.avalancheRhsProjection = left.dot(avalancheReducedRhs);
            record.rhsProjectionClosure =
                record.transportRhsProjection +
                record.recombinationRhsProjection +
                record.avalancheRhsProjection - rhsProjection;
            record.noCrossCarrierStepAmplitude =
                right.dot(reducedNoCrossDelta);
            record.noRecombinationStepAmplitude =
                right.dot(reducedNoRecombinationDelta);
            record.noAvalancheStepAmplitude =
                right.dot(reducedNoAvalancheDelta);
            record.transportOnlyStepAmplitude =
                right.dot(reducedTransportDelta);
            record.rightElectronFraction = freeElectronUnknowns > 0
                ? right.head(freeElectronUnknowns).squaredNorm()
                : 0.0;
            record.leftElectronFraction = freeElectronUnknowns > 0
                ? left.head(freeElectronUnknowns).squaredNorm()
                : 0.0;
            record.topRightCarrier = topRightDof < N ? "electron" : "hole";
            record.topRightNode = static_cast<Index>(
                topRightDof < N ? topRightDof : topRightDof - N);
            record.topRightValue = right(topRight);
            record.topLeftCarrier = topLeftDof < N ? "electron" : "hole";
            record.topLeftNode = static_cast<Index>(
                topLeftDof < N ? topLeftDof : topLeftDof - N);
            record.topLeftValue = left(topLeft);
            evaluation.singularModes.push_back(std::move(record));
        }
    }
    return evaluation;
}

NewtonGlobalContinuityClosureEvaluation NewtonSolver::evaluateFrozenGlobalContinuityClosure(
    const DDSolution& state) const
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
        cfg_.carrierStatistics,
        cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    // Freeze the saved coordinate representation as well as the physical state.
    // Choosing new contact basins can round away a sub-ULP saved increment.
    VectorXd electronReference(mesh_.numNodes()), holeReference(mesh_.numNodes());
    for (Index node = 0; node < mesh_.numNodes(); ++node) {
        electronReference(node) = state.hasReferencedElectronQuasiFermi()
            ? state.electronQuasiFermiReferenceAt(node)
            : assembler.electronQuasiFermiReferenceAt(node);
        holeReference(node) = state.hasReferencedHoleQuasiFermi()
            ? state.holeQuasiFermiReferenceAt(node)
            : assembler.holeQuasiFermiReferenceAt(node);
    }
    assembler.setQuasiFermiReferenceFields(electronReference, holeReference);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    // Empty BCs here preserve the saved contact reference/increment pairs.
    // Real BCs still define which physical rows contribute terminal flux.
    const VectorXd x = packReferencedSolution(assembler, state, {});
    std::vector<Index> ec, hc;
    for (const auto& [node, value] : bcs.phin) ec.push_back(node);
    for (const auto& [node, value] : bcs.phip) hc.push_back(node);
    return evaluateGlobalContinuityClosure(
        assembler.carrierContinuityEquationTermDiagnostics(x, naturalCarrierBoundaries(bcs)),
        ec, hc, cfg_.globalContinuityClosure);
}

NewtonCarrierTermDiagnosticsEvaluation NewtonSolver::evaluateCarrierTermDiagnostics(
    const DDSolution& state,
    bool solvedEquationTerms) const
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
        cfg_.carrierStatistics,
        cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    if (state.populationLow.size()) {
        auto physical = assembler.compensatedPopulationDiagnostics(
            state.psi,state.n,state.p,state.populationLow,bcs);
        NewtonCarrierTermDiagnosticsEvaluation evaluation;
        evaluation.residual.raw = std::move(physical.residual);
        evaluation.residual.blockNorms = blockResidualInfo(evaluation.residual.raw,mesh_.numNodes());
        evaluation.residual.intrinsicDensity = assembler.intrinsicDensity();
        evaluation.residual.scaledState = assembler.usesScaledState();
        evaluation.residual.potentialScale = potentialScale;
        evaluation.rows = solvedEquationTerms ? std::move(physical.constrainedTerms) :
            std::move(physical.unconstrainedTerms);
        return evaluation;
    }
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    const VectorXd raw = assembler.residual(x, bcs);

    NewtonCarrierTermDiagnosticsEvaluation evaluation;
    evaluation.residual.raw = raw;
    evaluation.residual.blockNorms = blockResidualInfo(raw, mesh_.numNodes());
    evaluation.residual.intrinsicDensity = assembler.intrinsicDensity();
    evaluation.residual.scaledState = assembler.usesScaledState();
    evaluation.residual.potentialScale = potentialScale;
    evaluation.rows = solvedEquationTerms
        ? assembler.carrierContinuityEquationTermDiagnostics(x, bcs)
        : assembler.carrierContinuityTermDiagnostics(x, bcs);
    evaluation.continuityResidualToAPerUm = constants::q
        * assembler.continuityResidualScale()
        * (scaling.enabled ? scaling.currentDensityLineIntegralFactor : 1.0)
        * 1.0e-6;
    return evaluation;
}

std::vector<NewtonJacobianBlockAuditRow> NewtonSolver::evaluateJacobianBlockAudit(
    const DDSolution& state,
    Real finiteDifferenceStep,
    std::vector<std::string> blocks,
    const std::string& finiteDifferenceMode,
    std::vector<Index> columnNodes) const
{
    const int N = static_cast<int>(mesh_.numNodes());
    if (state.psi.size() != N || state.phin.size() != N || state.phip.size() != N) {
        throw std::invalid_argument(
            "NewtonSolver::evaluateJacobianBlockAudit: state size must match the mesh node count.");
    }
    if (finiteDifferenceStep <= 0.0 || !std::isfinite(finiteDifferenceStep)) {
        throw std::invalid_argument(
            "NewtonSolver::evaluateJacobianBlockAudit: finite difference step must be positive.");
    }
    if (finiteDifferenceMode != "double_symmetric" &&
        finiteDifferenceMode != "multiprecision_branch_resolved") {
        throw std::invalid_argument(
            "NewtonSolver::evaluateJacobianBlockAudit: unknown finite difference "
            "mode '" + finiteDifferenceMode + "'.");
    }

    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    const MobilityModelConfig mobilityConfig = cfg_.mobility;
    const DDScalingSpec scaling = buildScalingSpec();

    const auto makeRecombinationConfig =
        [&](const std::vector<std::string>& models) {
            RecombinationModelConfig config =
                recombinationModelConfig(
                    models, cfg_.taun, cfg_.taup, cfg_.srhDopingDependence);
            config.activeMaterials = cfg_.recombinationMaterials;
            config.volumePolicy = cfg_.recombinationVolumePolicy;
            config.augerCn = cfg_.augerCn;
            config.augerCp = cfg_.augerCp;
            config.augerDensityDependence = cfg_.augerDensityDependence;
            config.augerWithGeneration = cfg_.augerWithGeneration;
            config.augerExcessProduct = cfg_.augerExcessProduct;
            if (models.size() != 1 || models.front() != "none")
                config.bandToBand = cfg_.bandToBand;
            return config;
        };
    const RecombinationModelConfig noRecombinationConfig =
        makeRecombinationConfig({"none"});
    const RecombinationModelConfig recombinationConfig =
        makeRecombinationConfig(cfg_.recombination);
    const ImpactIonizationModelConfig noImpactConfig{};

    const auto makeAssembler =
        [&](const RecombinationModelConfig& recombination,
            const ImpactIonizationModelConfig& impact) {
            CoupledDDAssembler assembler(
                mesh_,
                matdb_,
                doping_,
                Vt,
                mobilityConfig,
                recombination,
                cfg_.bandgapNarrowing,
                impact,
                fixedCharges_,
                sheetCharges_,
                scaling,
                cfg_.carrierDiagonalFloor,
                cfg_.carrierStatistics,
                cfg_.electronQuantumPotential);
            restoreElectronQuantumPotential(assembler, state);
            configureAssemblerNumerics(assembler, &state);
            return assembler;
        };

    CoupledDDAssembler baseAssembler =
        makeAssembler(noRecombinationConfig, noImpactConfig);
    const CoupledDDBoundaryConditions bcs =
        buildBoundaryConditions(baseAssembler);
    const Real potentialScale =
        baseAssembler.usesScaledState() ? baseAssembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(baseAssembler, state, bcs);
    std::vector<int> selectedColumns;
    if (!columnNodes.empty()) {
        std::sort(columnNodes.begin(), columnNodes.end());
        columnNodes.erase(std::unique(columnNodes.begin(), columnNodes.end()), columnNodes.end());
        selectedColumns.reserve(3 * columnNodes.size());
        for (Index node : columnNodes) {
            if (node >= mesh_.numNodes()) {
                throw std::out_of_range(
                    "NewtonSolver::evaluateJacobianBlockAudit: column node is outside the mesh.");
            }
            for (int block = 0; block < 3; ++block)
                selectedColumns.push_back(block * N + static_cast<int>(node));
        }
    }
    const auto filterSelectedColumns = [&](const SparseMatrixd& matrix) {
        if (selectedColumns.empty())
            return matrix;
        std::vector<Eigen::Triplet<double>> triplets;
        for (int col : selectedColumns) {
            for (SparseMatrixd::InnerIterator entry(matrix, col); entry; ++entry)
                triplets.emplace_back(entry.row(), entry.col(), entry.value());
        }
        SparseMatrixd filtered(matrix.rows(), matrix.cols());
        filtered.setFromTriplets(triplets.begin(), triplets.end());
        return filtered;
    };

    const auto matrixPair =
        [&](CoupledDDAssembler& assembler) {
            if (!selectedColumns.empty()) {
                std::vector<Eigen::Triplet<double>> triplets;
                for (int col : selectedColumns) {
                    const Real step = finiteDifferenceStep * std::max<Real>(1., std::abs(x(col)));
                    VectorXd plus=x, minus=x;
                    plus(col)+=step;minus(col)-=step;
                    const VectorXd rp=assembler.residual(plus,bcs);
                    const VectorXd rm=assembler.residual(minus,bcs);
                    const VectorXd derivative=(rp-rm)/(2.*step);
                    for (int row=0;row<x.size();++row)
                        if (derivative(row)!=0.) triplets.emplace_back(row,col,derivative(row));
                }
                SparseMatrixd reference(x.size(),x.size());
                reference.setFromTriplets(triplets.begin(),triplets.end());
                return std::pair<SparseMatrixd,SparseMatrixd>{
                    filterSelectedColumns(assembler.assembleJacobian(x,bcs)),reference};
            }
            return std::pair<SparseMatrixd, SparseMatrixd>{
                assembler.assembleJacobian(x, bcs),
                assembler.finiteDifferenceJacobian(x, bcs, finiteDifferenceStep),
            };
        };
    const auto matrixDifferencePair =
        [&](CoupledDDAssembler& withTerm,
            CoupledDDAssembler& withoutTerm,
            const std::string& termName) {
            const bool directElementEdgeImpact =
                termName == "sg_avalanche" &&
                detail::usesElementLocalAvalancheSource(
                    cfg_.impactIonization);
            if (directElementEdgeImpact) {
                const SparseMatrixd reference =
                    finiteDifferenceMode == "multiprecision_branch_resolved"
                    ? withTerm
                        .impactIonizationSourceBranchResolvedFiniteDifferenceJacobian(
                            x, bcs, finiteDifferenceStep)
                    : withTerm.impactIonizationSourceFiniteDifferenceJacobian(
                        x, bcs, finiteDifferenceStep);
                return std::pair<SparseMatrixd, SparseMatrixd>{
                    filterSelectedColumns(
                        withTerm.impactIonizationSourceJacobian(x, bcs)),
                    filterSelectedColumns(reference)};
            }
            SparseMatrixd analytic = termName == "srh_auger"
                ? withTerm.recombinationSourceJacobian(x,bcs)
                : SparseMatrixd(withTerm.assembleJacobian(x, bcs) -
                                withoutTerm.assembleJacobian(x, bcs));
            analytic = filterSelectedColumns(analytic);
            const int unknowns = static_cast<int>(x.size());
            auto diagnosticResidual =
                [&](CoupledDDAssembler& assembler,
                    const VectorXd& values,
                    const std::string& selectedTerm) {
                    if (selectedTerm == "sg_avalanche")
                        return assembler.impactIonizationSourceResidual(values, bcs);
                    const auto terms =
                        assembler.carrierContinuityTermDiagnostics(values, bcs);
                    VectorXd residual = VectorXd::Zero(unknowns);
                    for (int node = 0; node < N; ++node) {
                        const auto& term = terms[static_cast<std::size_t>(node)];
                        if (selectedTerm == "sg_avalanche") {
                            residual(N + node) = term.electronImpact;
                            residual(2 * N + node) = term.holeImpact;
                        } else if (selectedTerm == "srh_auger") {
                            residual(N + node) = term.electronRecombination;
                            residual(2 * N + node) = term.holeRecombination;
                        } else {
                            residual(N + node) = term.electronGauge;
                            residual(2 * N + node) = term.holeGauge;
                        }
                    }
                    return residual;
                };
            auto centralDifference =
                [&](auto&& residualEvaluator, Real relativeStep) {
                    std::vector<Eigen::Triplet<double>> triplets;
                    triplets.reserve(static_cast<std::size_t>(unknowns) * 7);
                    std::vector<int> allColumns;
                    const std::vector<int>* columns = &selectedColumns;
                    if (selectedColumns.empty()) {
                        allColumns.resize(static_cast<std::size_t>(unknowns));
                        std::iota(allColumns.begin(), allColumns.end(), 0);
                        columns = &allColumns;
                    }
                    for (int col : *columns) {
                        const Real step = relativeStep *
                            std::max<Real>(1.0, std::abs(x(col)));
                        VectorXd plus = x;
                        VectorXd minus = x;
                        plus(col) += step;
                        minus(col) -= step;
                        // Materialize both residuals before subtracting them.
                        // Some evaluators combine temporary Eigen vectors; keeping
                        // their results alive here prevents a returned lazy
                        // expression from retaining dangling references.
                        const VectorXd plusResidual = residualEvaluator(plus);
                        const VectorXd minusResidual = residualEvaluator(minus);
                        const VectorXd derivative =
                            (plusResidual - minusResidual) / (2.0 * step);
                        for (int row = 0; row < unknowns; ++row) {
                            if (derivative(row) != 0.0)
                                triplets.emplace_back(row, col, derivative(row));
                        }
                    }
                    SparseMatrixd matrix(unknowns, unknowns);
                    matrix.setFromTriplets(triplets.begin(), triplets.end());
                    return matrix;
                };
            auto termResidual = [&](const VectorXd& values) {
                return diagnosticResidual(withTerm, values, termName);
            };
            SparseMatrixd finiteDifference =
                centralDifference(termResidual, finiteDifferenceStep);
            auto gaugeResidual = [&](const VectorXd& values) -> VectorXd {
                VectorXd residual =
                    diagnosticResidual(withTerm, values, "gauge");
                residual -= diagnosticResidual(
                    withoutTerm, values, "gauge");
                return residual;
            };
            if (termName != "srh_auger")
                analytic -= centralDifference(gaugeResidual, finiteDifferenceStep);
            return std::pair<SparseMatrixd, SparseMatrixd>{
                analytic, finiteDifference};
        };

    const std::vector<std::string> defaultBlocks = {
        "poisson",
        "transport",
        "srh_auger",
        "sg_avalanche",
        "dirichlet_or_gauge",
    };
    if (blocks.empty())
        blocks = defaultBlocks;

    const auto wants = [&](const std::string& block) {
        return std::find(blocks.begin(), blocks.end(), block) != blocks.end();
    };
    const bool needsBase =
        wants("poisson") || wants("transport") || wants("dirichlet_or_gauge");
    const bool needsRecombination = wants("srh_auger");
    const bool needsImpact = wants("sg_avalanche");

    std::optional<std::pair<SparseMatrixd, SparseMatrixd>> base;
    std::optional<std::pair<SparseMatrixd, SparseMatrixd>> withRecombination;
    std::optional<std::pair<SparseMatrixd, SparseMatrixd>> withImpact;
    std::string impactConfigurationFingerprint;
    std::string impactActiveBranchFingerprint;
    if (needsBase)
        base = matrixPair(baseAssembler);
    if (needsRecombination) {
        CoupledDDAssembler recombinationAssembler =
            makeAssembler(recombinationConfig, noImpactConfig);
        withRecombination = matrixDifferencePair(
            recombinationAssembler, baseAssembler, "srh_auger");
    }
    if (needsImpact) {
        CoupledDDAssembler impactAssembler =
            makeAssembler(noRecombinationConfig, cfg_.impactIonization);
        impactConfigurationFingerprint =
            impactAssembler.impactIonizationConfigurationFingerprint();
        impactActiveBranchFingerprint =
            impactAssembler.impactIonizationActiveBranchFingerprint(x);
        withImpact = matrixDifferencePair(
            impactAssembler, baseAssembler, "sg_avalanche");
    }

    std::vector<NewtonJacobianBlockAuditRow> rows;
    rows.reserve(blocks.size());
    for (const std::string& block : blocks) {
        if (block == "poisson") {
            rows.push_back(jacobianAuditRow(
                block, base->first, base->second, jacobianAuditRows(block, N)));
        } else if (block == "transport") {
            rows.push_back(jacobianAuditRow(
                block, base->first, base->second, jacobianAuditRows(block, N)));
        } else if (block == "srh_auger") {
            rows.push_back(jacobianAuditRow(
                block,
                withRecombination->first,
                withRecombination->second,
                jacobianAuditRows(block, N)));
        } else if (block == "sg_avalanche") {
            NewtonJacobianBlockAuditRow row = jacobianAuditRow(
                block,
                withImpact->first,
                withImpact->second,
                jacobianAuditRows(block, N));
            row.configurationFingerprint = impactConfigurationFingerprint;
            row.activeBranchFingerprint = impactActiveBranchFingerprint;
            rows.push_back(std::move(row));
        } else if (block == "dirichlet_or_gauge") {
            rows.push_back(jacobianAuditRow(
                block, base->first, base->second, jacobianAuditRows(block, N, bcs)));
        } else {
            throw std::invalid_argument(
                "NewtonSolver::evaluateJacobianBlockAudit: unknown block '" + block + "'.");
        }
    }
    return rows;
}

std::vector<CoupledDDEdgeFluxDiagnostic> NewtonSolver::evaluateSgEdgeFluxDiagnostics(
    const DDSolution& state) const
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
        cfg_.carrierStatistics,
        cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    return assembler.sgEdgeFluxDiagnostics(x, bcs);
}

std::vector<CoupledDDElectronTransportFactorDiagnostic>
NewtonSolver::evaluateElectronTransportFactorDiagnostics(
    const DDSolution& state,
    const DDSolution& replacementState) const
{
    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    RecombinationModelConfig recombinationConfig =
        recombinationModelConfig(
            cfg_.recombination, cfg_.taun, cfg_.taup, cfg_.srhDopingDependence);
    recombinationConfig.augerCn = cfg_.augerCn;
    recombinationConfig.augerCp = cfg_.augerCp;
    recombinationConfig.bandToBand = cfg_.bandToBand;
    CoupledDDAssembler assembler(
        mesh_, matdb_, doping_, Vt, cfg_.mobility, recombinationConfig,
        cfg_.bandgapNarrowing, cfg_.impactIonization, fixedCharges_,
        sheetCharges_, buildScalingSpec(), cfg_.carrierDiagonalFloor,
        cfg_.carrierStatistics, cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const VectorXd baseline = packReferencedSolution(assembler, state, bcs);
    const VectorXd replacement =
        packReferencedSolution(assembler, replacementState, bcs);
    std::vector<CoupledDDElectronTransportFactorDiagnostic> rows =
        assembler.electronTransportFactorDiagnostics(
            baseline, replacement, bcs);
    // Freeze the Shapley endpoints to independently evaluated production
    // equation terms. The fourteen mixed interventions are diagnostic states;
    // evaluating both endpoints on fresh production paths makes their role as
    // authoritative vertices explicit and independent of intervention order.
    const auto baselineTerms = evaluateCarrierTermDiagnostics(state, true).rows;
    const auto replacementTerms =
        evaluateCarrierTermDiagnostics(replacementState, true).rows;
    for (auto& row : rows) {
        if (row.mask == 0)
            row.electronFlux = baselineTerms[row.nodeId].electronFlux;
        else if (row.mask == 15)
            row.electronFlux = replacementTerms[row.nodeId].electronFlux;
    }
    return rows;
}

CoupledDDElectronTransportSecantFactorEvaluation
NewtonSolver::evaluateElectronTransportSecantFactorDiagnostics(
    const DDSolution& state,
    const DDSolution& replacementState) const
{
    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    RecombinationModelConfig recombinationConfig =
        recombinationModelConfig(
            cfg_.recombination, cfg_.taun, cfg_.taup, cfg_.srhDopingDependence);
    recombinationConfig.augerCn = cfg_.augerCn;
    recombinationConfig.augerCp = cfg_.augerCp;
    recombinationConfig.bandToBand = cfg_.bandToBand;
    CoupledDDAssembler assembler(
        mesh_, matdb_, doping_, Vt, cfg_.mobility, recombinationConfig,
        cfg_.bandgapNarrowing, cfg_.impactIonization, fixedCharges_,
        sheetCharges_, buildScalingSpec(), cfg_.carrierDiagonalFloor,
        cfg_.carrierStatistics, cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const VectorXd baseline = packReferencedSolution(assembler, state, bcs);
    const VectorXd replacement =
        packReferencedSolution(assembler, replacementState, bcs);
    CoupledDDElectronTransportSecantFactorEvaluation evaluation =
        assembler.electronTransportSecantFactorDiagnostics(
            baseline, replacement, bcs);
    // Keep both Shapley endpoints authoritative and independent of the mixed
    // secant-factor arithmetic.
    const auto baselineTerms = evaluateCarrierTermDiagnostics(state, true).rows;
    const auto replacementTerms =
        evaluateCarrierTermDiagnostics(replacementState, true).rows;
    for (auto& row : evaluation.nodes) {
        if (row.mask == 0)
            row.electronFlux = baselineTerms[row.nodeId].electronFlux;
        else if (row.mask == 7)
            row.electronFlux = replacementTerms[row.nodeId].electronFlux;
    }
    return evaluation;
}

std::vector<CoupledDDTransportEdgeJacobianDiagnostic>
NewtonSolver::evaluateTransportEdgeJacobianDiagnostics(
    const DDSolution& state,
    Real physicalFiniteDifferenceStep_V) const
{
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
        cfg_.carrierStatistics, cfg_.electronQuantumPotential);
    restoreElectronQuantumPotential(assembler, state);
    configureAssemblerNumerics(assembler, &state);
    const CoupledDDBoundaryConditions bcs = buildBoundaryConditions(assembler);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const VectorXd x = packReferencedSolution(assembler, state, bcs);
    std::vector<CoupledDDTransportEdgeJacobianDiagnostic> records =
        assembler.transportEdgeJacobianDiagnostics(
            x, bcs, physicalFiniteDifferenceStep_V);
    const VectorXd rowWeights = continuityRowWeights(
        assembler, x, bcs, cfg_.continuityRowScaling);
    const int N = static_cast<int>(mesh_.numNodes());
    for (auto& record : records) {
        const int offset = record.carrier == "electron" ? N : 2 * N;
        record.continuityRowWeight =
            rowWeights(offset + static_cast<int>(record.rowNode));
        record.solverProductionEdgeDerivative =
            record.continuityRowWeight *
            record.contactEliminatedProductionEdgeDerivative;
        record.solverContactIdentityEntry =
            record.continuityRowWeight * record.contactIdentityEntry;
    }
    return records;
}

} // namespace vela
