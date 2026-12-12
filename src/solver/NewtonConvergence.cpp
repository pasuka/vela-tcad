#include "NewtonInternal.h"
#include <nlohmann/json.hpp>
#include <Eigen/SparseLU>
#include <Eigen/SVD>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <Eigen/LU>

namespace vela {

namespace newton_detail {

ResidualBlockWeights residualWeightsFromConfig(const NewtonConfig& cfg)
{
    return {cfg.residualWeightPsi, cfg.residualWeightPhin, cfg.residualWeightPhip};
}

ResidualBlockNormValue residualScalesFromConfig(
    const NewtonConfig& cfg,
    const ResidualBlockNormValue& initialBlocks)
{
    ResidualBlockNormValue scales;
    scales.psi = std::max(initialBlocks.psi, 1.0);
    scales.phin = std::max(initialBlocks.phin, 1.0);
    scales.phip = std::max(initialBlocks.phip, 1.0);
    if (cfg.residualScalePsi > 0.0)
        scales.psi = cfg.residualScalePsi;
    if (cfg.residualScalePhin > 0.0)
        scales.phin = cfg.residualScalePhin;
    if (cfg.residualScalePhip > 0.0)
        scales.phip = cfg.residualScalePhip;
    scales.combined = std::sqrt(scales.psi * scales.psi
        + scales.phin * scales.phin
        + scales.phip * scales.phip);
    return scales;
}

NewtonBlockResidualInfo blockResidualInfo(const VectorXd& residual, Index nodeCount)
{
    const ResidualBlockNormValue blocks = ResidualNorm::computeBlocks(residual, nodeCount);
    return {blocks.psi, blocks.phin, blocks.phip, blocks.combined};
}

CoupledDDBoundaryConditions naturalCarrierBoundaries(const CoupledDDBoundaryConditions& bcs)
{
    CoupledDDBoundaryConditions natural;
    natural.thermionic = bcs.thermionic;
    return natural;
}

std::array<int, 2> selectGlobalContinuityReplacementRows(
    const SparseMatrixd&,
    int nodeCount,
    const std::vector<bool>& electronContact,
    const std::vector<bool>& holeContact)
{
    auto firstFreeRow = [&](int rowOffset,
                            const std::vector<bool>& contact) {
        for (int node = 0; node < nodeCount; ++node) {
            if (!contact[static_cast<std::size_t>(node)])
                return rowOffset + node;
        }
        return -1;
    };

    const int electronRow = firstFreeRow(nodeCount, electronContact);
    const int holeRow = firstFreeRow(2 * nodeCount, holeContact);
    return {electronRow, holeRow};
}

} // namespace newton_detail

using namespace newton_detail;

NewtonCarrierRowConvergenceEvaluation evaluateCarrierRowConvergence(
    const std::vector<CoupledDDCarrierTermDiagnostic>& rows,
    const NewtonCarrierRowConvergenceConfig& cfg,
    std::vector<NewtonCarrierRowConvergenceViolation>* activeRowAudit)
{
    if (activeRowAudit) activeRowAudit->clear();
    NewtonCarrierRowConvergenceEvaluation evaluation;
    if (cfg.floorLimitedAction != "enforce" && cfg.floorLimitedAction != "report")
        throw std::invalid_argument("carrier_row_convergence.floor_limited_action must be enforce or report");
    evaluation.enabled = cfg.mode != "off";
    evaluation.enforced = cfg.mode == "enforce";
    evaluation.epsRow = cfg.epsRow;
    evaluation.scaleFloor = std::max<Real>(cfg.scaleFloor, 0.0);
    evaluation.floorLimitedAction = cfg.floorLimitedAction;
    if (!evaluation.enabled)
        return evaluation;

    const Real eps = cfg.epsRow;
    const Real floor = std::max<Real>(cfg.scaleFloor, 0.0);
    Real maxElectronFluxScale = 0.0;
    Real maxHoleFluxScale = 0.0;
    Real maxElectronSourceScale = 0.0;
    Real maxHoleSourceScale = 0.0;
    for (const CoupledDDCarrierTermDiagnostic& row : rows) {
        maxElectronFluxScale = std::max(maxElectronFluxScale, std::abs(row.electronFluxAbsSum));
        maxHoleFluxScale = std::max(maxHoleFluxScale, std::abs(row.holeFluxAbsSum));
        maxElectronSourceScale = std::max(maxElectronSourceScale,
            std::max(std::abs(row.electronRecombination), std::abs(row.electronImpact)));
        maxHoleSourceScale = std::max(maxHoleSourceScale,
            std::max(std::abs(row.holeRecombination), std::abs(row.holeImpact)));
    }
    auto checkCarrier = [&](const CoupledDDCarrierTermDiagnostic& row,
                            const std::string& carrier,
                            bool continuityActive,
                            Real carrierDensity,
                            Real residual,
                            Real flux,
                            Real fluxAbsSum,
                            Real recombination,
                            Real impact,
                            Real maxFluxScale,
                            Real maxSourceScale) {
        if (!continuityActive) {
            ++evaluation.ignoredRowCount;
            return;
        }
        const Real sourceScale = std::max(std::abs(recombination), std::abs(impact));
        const Real physicalScale = std::max(std::abs(fluxAbsSum), sourceScale);
        const bool floorLimited = floor > 0.0 && physicalScale <= floor;
        const Real scale = std::max({std::abs(fluxAbsSum), sourceScale, floor});
        const bool sourceQualified = sourceScale > 0.0 && scale > 0.0 &&
            sourceScale >= cfg.minSourceScale &&
            sourceScale >= cfg.minSourceScaleFraction * scale &&
            sourceScale >= cfg.minSourceGlobalFraction * maxSourceScale;
        const bool densityQualified = cfg.minCarrierDensity_m3 > 0.0 &&
            carrierDensity >= cfg.minCarrierDensity_m3;
        const bool fluxQualificationEnabled =
            cfg.minFluxScale > 0.0 || cfg.minFluxScaleFraction > 0.0;
        const Real fluxThreshold = std::max(
            cfg.minFluxScale,
            cfg.minFluxScaleFraction * maxFluxScale);
        const bool fluxQualified = fluxQualificationEnabled &&
            fluxAbsSum > 0.0 && fluxAbsSum >= fluxThreshold;
        const bool qualified = sourceQualified || densityQualified || fluxQualified;
        const Real ratio = scale > 0.0 ? std::abs(residual) / scale : 0.0;
        if (qualified) {
            ++evaluation.qualifiedRowCount;
            auto& group = floorLimited ? evaluation.floorLimited : evaluation.nonFloorLimited;
            ++group.rowCount;
            group.violationCount += ratio > eps ? 1 : 0;
            group.maxRatio = std::max(group.maxRatio, ratio);
            group.maxAbsoluteResidual = std::max(group.maxAbsoluteResidual, std::abs(residual));
        } else
            ++evaluation.ignoredRowCount;
        if (qualified && ratio > evaluation.maxRatio) {
            evaluation.maxRatio = ratio;
            evaluation.maxRatioNode = row.nodeId;
            evaluation.maxRatioCarrier = carrier;
        }
        if ((qualified && ratio > eps) || activeRowAudit) {
            NewtonCarrierRowConvergenceViolation violation;
            violation.qualified = qualified;
            violation.nodeId = row.nodeId;
            violation.carrier = carrier;
            violation.residual = residual;
            violation.scale = scale;
            violation.ratio = ratio;
            violation.physicalScale = physicalScale;
            violation.floorLimited = floorLimited;
            violation.blocksAcceptance = !(floorLimited && cfg.floorLimitedAction == "report");
            violation.carrierDensity_m3 = carrierDensity;
            violation.flux = flux;
            violation.recombination = recombination;
            violation.impact = impact;
            violation.densityQualified = densityQualified;
            violation.fluxQualified = fluxQualified;
            violation.sourceQualified = sourceQualified;
            if (activeRowAudit) {
                auto audited = violation;
                audited.blocksAcceptance = qualified && ratio > eps && violation.blocksAcceptance;
                activeRowAudit->push_back(std::move(audited));
            }
            if (qualified && ratio > eps) {
                evaluation.blockingViolationCount += violation.blocksAcceptance ? 1 : 0;
                evaluation.violations.push_back(std::move(violation));
            }
        }
    };

    for (const CoupledDDCarrierTermDiagnostic& row : rows) {
        checkCarrier(row, "electron", row.electronContinuityActive,
                     row.electronDensity_m3,
                     row.electronResidual, row.electronFlux,
                     row.electronFluxAbsSum, row.electronRecombination,
                     row.electronImpact, maxElectronFluxScale,
                     maxElectronSourceScale);
        checkCarrier(row, "hole", row.holeContinuityActive,
                     row.holeDensity_m3,
                     row.holeResidual, row.holeFlux,
                     row.holeFluxAbsSum, row.holeRecombination,
                     row.holeImpact, maxHoleFluxScale,
                     maxHoleSourceScale);
    }
    evaluation.satisfied = evaluation.blockingViolationCount == 0;
    return evaluation;
}

NewtonGlobalContinuityClosureEvaluation evaluateGlobalContinuityClosure(
    const std::vector<CoupledDDCarrierTermDiagnostic>& rows,
    const std::vector<Index>& electronContactNodes,
    const std::vector<Index>& holeContactNodes,
    const NewtonGlobalContinuityClosureConfig& cfg)
{
    NewtonGlobalContinuityClosureEvaluation evaluation;
    evaluation.enabled = cfg.mode != "off";
    evaluation.enforced = cfg.mode == "enforce";
    if (!evaluation.enabled)
        return evaluation;

    std::vector<bool> electronContact(rows.size(), false);
    std::vector<bool> holeContact(rows.size(), false);
    for (Index node : electronContactNodes) {
        if (node >= 0 && static_cast<std::size_t>(node) < rows.size())
            electronContact[static_cast<std::size_t>(node)] = true;
    }
    for (Index node : holeContactNodes) {
        if (node >= 0 && static_cast<std::size_t>(node) < rows.size())
            holeContact[static_cast<std::size_t>(node)] = true;
    }

    long double electronContactFlux = 0.0L;
    long double electronIntegratedSource = 0.0L;
    long double holeContactFlux = 0.0L;
    long double holeIntegratedSource = 0.0L;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& row = rows[i];
        // A Dirichlet contact contributes the internal edge flux at the
        // constrained node. A natural contact contributes the opposite of
        // the outward flux added to its active continuity row.
        if (electronContact[i]) {
            electronContactFlux += static_cast<long double>(row.electronFlux);
            evaluation.electron.contactNodeFluxAbsSum += std::abs(row.electronFlux);
        } else {
            electronContactFlux -= static_cast<long double>(row.electronBoundary);
            evaluation.electron.contactNodeFluxAbsSum += std::abs(row.electronBoundary);
            electronIntegratedSource +=
                static_cast<long double>(row.electronRecombination) +
                static_cast<long double>(row.electronImpact);
            evaluation.electron.integratedSourceAbsSum += std::abs(row.electronRecombination + row.electronImpact);
        }
        if (holeContact[i]) {
            holeContactFlux += static_cast<long double>(row.holeFlux);
            evaluation.hole.contactNodeFluxAbsSum += std::abs(row.holeFlux);
        } else {
            holeContactFlux -= static_cast<long double>(row.holeBoundary);
            evaluation.hole.contactNodeFluxAbsSum += std::abs(row.holeBoundary);
            holeIntegratedSource +=
                static_cast<long double>(row.holeRecombination) +
                static_cast<long double>(row.holeImpact);
            evaluation.hole.integratedSourceAbsSum += std::abs(row.holeRecombination + row.holeImpact);
        }
    }
    evaluation.electron.contactFlux = static_cast<Real>(electronContactFlux);
    evaluation.electron.integratedSource =
        static_cast<Real>(electronIntegratedSource);
    evaluation.hole.contactFlux = static_cast<Real>(holeContactFlux);
    evaluation.hole.integratedSource =
        static_cast<Real>(holeIntegratedSource);

    auto finishCarrier = [&](NewtonGlobalContinuityCarrierClosure& carrier) {
        carrier.mismatch = carrier.contactFlux - carrier.integratedSource;
        const Real sourceMagnitude = std::abs(carrier.integratedSource);
        const Real physicalScale =
            std::max(std::abs(carrier.contactFlux), sourceMagnitude);
        carrier.qualified = physicalScale >= cfg.sourceFloor;
        const Real scale = std::max(physicalScale, cfg.sourceFloor);
        carrier.netScale=scale;
        carrier.ratio = scale > 0.0 ? std::abs(carrier.mismatch) / scale : 0.0;
        carrier.satisfied = carrier.qualified
            ? carrier.ratio <= cfg.tolerance
            : std::abs(carrier.mismatch) <= cfg.absoluteTolerance;
        if (!carrier.satisfied)
            evaluation.satisfied = false;
    };
    finishCarrier(evaluation.electron);
    finishCarrier(evaluation.hole);
    return evaluation;
}

bool stabilizeGlobalContinuityLinearSystem(
    SparseMatrixd& matrix,
    VectorXd& rhs,
    int nodeCount,
    const std::vector<Index>& electronContactNodes,
    const std::vector<Index>& holeContactNodes)
{
    if (nodeCount <= 0 || matrix.rows() != 3 * nodeCount ||
        matrix.cols() != 3 * nodeCount || rhs.size() != 3 * nodeCount) {
        throw std::invalid_argument(
            "stabilizeGlobalContinuityLinearSystem: expected a 3N square system.");
    }

    std::vector<bool> electronContact(static_cast<std::size_t>(nodeCount), false);
    std::vector<bool> holeContact(static_cast<std::size_t>(nodeCount), false);
    for (Index node : electronContactNodes) {
        if (node < static_cast<Index>(nodeCount))
            electronContact[static_cast<std::size_t>(node)] = true;
    }
    for (Index node : holeContactNodes) {
        if (node < static_cast<Index>(nodeCount))
            holeContact[static_cast<std::size_t>(node)] = true;
    }

    const std::array<int, 2> replacementRows =
        selectGlobalContinuityReplacementRows(
            matrix, nodeCount, electronContact, holeContact);
    const int electronReplacementRow = replacementRows[0];
    const int holeReplacementRow = replacementRows[1];
    if (electronReplacementRow < 0 && holeReplacementRow < 0)
        return false;

    const int systemSize = 3 * nodeCount;
    std::vector<long double> electronRowSum(
        static_cast<std::size_t>(systemSize), 0.0L);
    std::vector<long double> holeRowSum(
        static_cast<std::size_t>(systemSize), 0.0L);
    for (int outer = 0; outer < matrix.outerSize(); ++outer) {
        for (SparseMatrixd::InnerIterator entry(matrix, outer); entry; ++entry) {
            const int row = entry.row();
            if (row >= nodeCount && row < 2 * nodeCount &&
                !electronContact[static_cast<std::size_t>(row - nodeCount)]) {
                electronRowSum[static_cast<std::size_t>(entry.col())] +=
                    static_cast<long double>(entry.value());
            } else if (row >= 2 * nodeCount && row < 3 * nodeCount &&
                       !holeContact[static_cast<std::size_t>(row - 2 * nodeCount)]) {
                holeRowSum[static_cast<std::size_t>(entry.col())] +=
                    static_cast<long double>(entry.value());
            }
        }
    }

    long double electronRhsSum = 0.0L;
    long double holeRhsSum = 0.0L;
    for (int node = 0; node < nodeCount; ++node) {
        if (!electronContact[static_cast<std::size_t>(node)])
            electronRhsSum += static_cast<long double>(rhs(nodeCount + node));
        if (!holeContact[static_cast<std::size_t>(node)])
            holeRhsSum += static_cast<long double>(rhs(2 * nodeCount + node));
    }

    std::vector<Eigen::Triplet<Real>> triplets;
    triplets.reserve(static_cast<std::size_t>(matrix.nonZeros()) +
                     2U * static_cast<std::size_t>(systemSize));
    for (int outer = 0; outer < matrix.outerSize(); ++outer) {
        for (SparseMatrixd::InnerIterator entry(matrix, outer); entry; ++entry) {
            if (entry.row() != electronReplacementRow &&
                entry.row() != holeReplacementRow) {
                triplets.emplace_back(entry.row(), entry.col(), entry.value());
            }
        }
    }
    auto appendReplacementRow = [&](int row,
                                    const std::vector<long double>& values) {
        if (row < 0)
            return;
        for (int col = 0; col < systemSize; ++col) {
            const Real value =
                static_cast<Real>(values[static_cast<std::size_t>(col)]);
            if (value != 0.0)
                triplets.emplace_back(row, col, value);
        }
    };
    appendReplacementRow(electronReplacementRow, electronRowSum);
    appendReplacementRow(holeReplacementRow, holeRowSum);

    SparseMatrixd stabilized(systemSize, systemSize);
    stabilized.setFromTriplets(triplets.begin(), triplets.end());
    stabilized.makeCompressed();
    matrix = std::move(stabilized);
    if (electronReplacementRow >= 0)
        rhs(electronReplacementRow) = static_cast<Real>(electronRhsSum);
    if (holeReplacementRow >= 0)
        rhs(holeReplacementRow) = static_cast<Real>(holeRhsSum);
    return true;
}

VectorXd solveGlobalContinuityStabilizedSystem(
    LinearSolver& linearSolver,
    const SparseMatrixd& matrix,
    const VectorXd& rhs,
    int nodeCount,
    const std::vector<Index>& electronContactNodes,
    const std::vector<Index>& holeContactNodes)
{
    SparseMatrixd stabilized = matrix;
    VectorXd stabilizedRhs = rhs;
    if (!stabilizeGlobalContinuityLinearSystem(
            stabilized,
            stabilizedRhs,
            nodeCount,
            electronContactNodes,
            holeContactNodes)) {
        return linearSolver.solve(matrix, rhs);
    }

    std::vector<bool> electronContact(static_cast<std::size_t>(nodeCount), false);
    std::vector<bool> holeContact(static_cast<std::size_t>(nodeCount), false);
    for (Index node : electronContactNodes) {
        if (node < static_cast<Index>(nodeCount))
            electronContact[static_cast<std::size_t>(node)] = true;
    }
    for (Index node : holeContactNodes) {
        if (node < static_cast<Index>(nodeCount))
            holeContact[static_cast<std::size_t>(node)] = true;
    }

    const std::array<int, 2> selectedRows =
        selectGlobalContinuityReplacementRows(
            matrix, nodeCount, electronContact, holeContact);
    std::vector<int> replacementRows;
    for (int row : selectedRows) {
        if (row >= 0)
            replacementRows.push_back(row);
    }

    const int systemSize = 3 * nodeCount;
    const int correctionRank = static_cast<int>(replacementRows.size());
    Eigen::MatrixXd rowUpdates = Eigen::MatrixXd::Zero(
        systemSize, correctionRank);
    Eigen::VectorXd rhsUpdates(correctionRank);
    for (int update = 0; update < correctionRank; ++update) {
        const int row = replacementRows[static_cast<std::size_t>(update)];
        rhsUpdates(update) = stabilizedRhs(row) - rhs(row);
        for (int col = 0; col < systemSize; ++col) {
            rowUpdates(col, update) =
                stabilized.coeff(row, col) - matrix.coeff(row, col);
        }
    }

    const VectorXd baseSolution = linearSolver.solve(matrix, rhs);
    Eigen::MatrixXd inverseReplacementColumns(systemSize, correctionRank);
    for (int update = 0; update < correctionRank; ++update) {
        VectorXd unit = VectorXd::Zero(systemSize);
        unit(replacementRows[static_cast<std::size_t>(update)]) = 1.0;
        inverseReplacementColumns.col(update) =
            linearSolver.solve(matrix, unit);
    }

    const Eigen::MatrixXd border =
        Eigen::MatrixXd::Identity(correctionRank, correctionRank) +
        rowUpdates.transpose() * inverseReplacementColumns;
    Eigen::FullPivLU<Eigen::MatrixXd> borderSolver(border);
    if (!borderSolver.isInvertible()) {
        throw std::runtime_error(
            "solveGlobalContinuityStabilizedSystem: singular Woodbury border.");
    }
    const Eigen::VectorXd correction = borderSolver.solve(
        rhsUpdates - rowUpdates.transpose() * baseSolution);
    return baseSolution + inverseReplacementColumns * correction;
}

bool restoreGlobalContinuityLinearizedStep(
    VectorXd& step,
    const SparseMatrixd& matrix,
    const VectorXd& residual,
    int nodeCount,
    const std::vector<Index>& electronContactNodes,
    const std::vector<Index>& holeContactNodes,
    nlohmann::json* diagnostics,
    const std::vector<CoupledDDCarrierTermDiagnostic>* physicalRows)
{
    if (diagnostics)
        *diagnostics = {{"status", "invalid_system"}};
    const int systemSize = 3 * nodeCount;
    if (nodeCount <= 0 || matrix.rows() != systemSize ||
        matrix.cols() != systemSize || residual.size() != systemSize ||
        step.size() != systemSize) {
        return false;
    }

    std::vector<bool> electronContact(static_cast<std::size_t>(nodeCount), false);
    std::vector<bool> holeContact(static_cast<std::size_t>(nodeCount), false);
    for (Index node : electronContactNodes) {
        if (node < static_cast<Index>(nodeCount))
            electronContact[static_cast<std::size_t>(node)] = true;
    }
    for (Index node : holeContactNodes) {
        if (node < static_cast<Index>(nodeCount))
            holeContact[static_cast<std::size_t>(node)] = true;
    }

    if (physicalRows) {
        if (physicalRows->size() != static_cast<std::size_t>(nodeCount)) return false;
        for (int node = 0; node < nodeCount; ++node) {
            electronContact[node] = electronContact[node] || !(*physicalRows)[node].electronContinuityActive;
            holeContact[node] = holeContact[node] || !(*physicalRows)[node].holeContinuityActive;
        }
    }

    std::array<std::vector<long double>, 2> closureRows{
        std::vector<long double>(static_cast<std::size_t>(systemSize), 0.0L),
        std::vector<long double>(static_cast<std::size_t>(systemSize), 0.0L)};
    for (int outer = 0; outer < matrix.outerSize(); ++outer) {
        for (SparseMatrixd::InnerIterator entry(matrix, outer); entry; ++entry) {
            const int row = entry.row();
            const int col = entry.col();
            if (row >= nodeCount && row < 2 * nodeCount &&
                !electronContact[static_cast<std::size_t>(row - nodeCount)]) {
                closureRows[0][static_cast<std::size_t>(col)] +=
                    static_cast<long double>(entry.value());
            } else if (row >= 2 * nodeCount && row < 3 * nodeCount &&
                       !holeContact[static_cast<std::size_t>(row - 2 * nodeCount)]) {
                closureRows[1][static_cast<std::size_t>(col)] +=
                    static_cast<long double>(entry.value());
            }
        }
    }

    // Do not move electrostatic or Dirichlet unknowns. Both free carrier
    // blocks remain active because recombination and avalanche couple the two
    // global continuity rows.
    for (int col = 0; col < systemSize; ++col) {
        const bool freeElectronQf = col >= nodeCount && col < 2 * nodeCount &&
            !electronContact[static_cast<std::size_t>(col - nodeCount)];
        const bool freeHoleQf = col >= 2 * nodeCount && col < 3 * nodeCount &&
            !holeContact[static_cast<std::size_t>(col - 2 * nodeCount)];
        if (!freeElectronQf && !freeHoleQf) {
            closureRows[0][static_cast<std::size_t>(col)] = 0.0L;
            closureRows[1][static_cast<std::size_t>(col)] = 0.0L;
        }
    }

    std::array<long double, 2> rowNorm{0.0L, 0.0L};
    std::array<long double, 2> predictedSum{0.0L, 0.0L};
    for (int carrier = 0; carrier < 2; ++carrier) {
        for (int node = 0; node < nodeCount; ++node) {
            const bool contact = carrier == 0
                ? electronContact[static_cast<std::size_t>(node)]
                : holeContact[static_cast<std::size_t>(node)];
            if (!contact) {
                predictedSum[carrier] += static_cast<long double>(
                    residual((carrier + 1) * nodeCount + node));
            }
        }
        for (int col = 0; col < systemSize; ++col) {
            const long double value =
                closureRows[carrier][static_cast<std::size_t>(col)];
            rowNorm[carrier] = std::hypotl(rowNorm[carrier], value);
            predictedSum[carrier] +=
                value * static_cast<long double>(step(col));
        }
        if (!(rowNorm[carrier] > 0.0L) ||
            !std::isfinite(rowNorm[carrier]) ||
            !std::isfinite(predictedSum[carrier])) {
            return false;
        }
    }

    long double gram00 = 0.0L;
    long double gram01 = 0.0L;
    long double gram11 = 0.0L;
    for (int col = 0; col < systemSize; ++col) {
        const long double a0 =
            closureRows[0][static_cast<std::size_t>(col)] / rowNorm[0];
        const long double a1 =
            closureRows[1][static_cast<std::size_t>(col)] / rowNorm[1];
        gram00 += a0 * a0;
        gram01 += a0 * a1;
        gram11 += a1 * a1;
    }
    const long double determinant = gram00 * gram11 - gram01 * gram01;
    if (diagnostics) {
        // Diagnostic SVD only: preserve the existing projection arithmetic.
        Eigen::MatrixXd normalizedRows(2, systemSize);
        for (int col = 0; col < systemSize; ++col)
            for (int carrier = 0; carrier < 2; ++carrier)
                normalizedRows(carrier, col) = static_cast<Real>(
                    closureRows[carrier][static_cast<std::size_t>(col)] / rowNorm[carrier]);
        Eigen::JacobiSVD<Eigen::MatrixXd> svd(normalizedRows);
        const auto singular = svd.singularValues();
        *diagnostics = {
            {"status", "degenerate_gram"},
            {"row_norms", {static_cast<Real>(rowNorm[0]), static_cast<Real>(rowNorm[1])}},
            {"normalized_gram", {static_cast<Real>(gram00), static_cast<Real>(gram01), static_cast<Real>(gram11)}},
            {"sin_theta", static_cast<Real>(std::sqrt(std::max(0.0L, determinant / (gram00 * gram11))))},
            {"normalized_singular_values", {singular(0), singular(1)}},
            {"normalized_condition_number", singular(1) > 0 ? singular(0) / singular(1) : std::numeric_limits<Real>::infinity()},
            {"predicted_free_sums_before", {static_cast<Real>(predictedSum[0]), static_cast<Real>(predictedSum[1])}}};
    }
    const long double determinantScale =
        std::max(std::abs(gram00 * gram11), 1.0L);
    if (!std::isfinite(determinant) ||
        std::abs(determinant) <=
            64.0L * std::numeric_limits<long double>::epsilon() *
                determinantScale) {
        return false;
    }

    const long double rhs0 = -predictedSum[0] / rowNorm[0];
    const long double rhs1 = -predictedSum[1] / rowNorm[1];
    const long double multiplier0 =
        (rhs0 * gram11 - rhs1 * gram01) / determinant;
    const long double multiplier1 =
        (gram00 * rhs1 - gram01 * rhs0) / determinant;
    if (diagnostics)
        (*diagnostics)["multipliers"] = {static_cast<Real>(multiplier0), static_cast<Real>(multiplier1)};
    VectorXd projected = step;
    for (int col = 0; col < systemSize; ++col) {
        const long double correction =
            closureRows[0][static_cast<std::size_t>(col)] / rowNorm[0] *
                multiplier0 +
            closureRows[1][static_cast<std::size_t>(col)] / rowNorm[1] *
                multiplier1;
        const long double value =
            static_cast<long double>(projected(col)) + correction;
        if (!std::isfinite(value))
            return false;
        projected(col) = static_cast<Real>(value);
    }
    step = std::move(projected);
    if (diagnostics) {
        (*diagnostics)["status"] = "projected";
        std::vector<Index> excludedElectron, excludedHole;
        for (int node = 0; node < nodeCount; ++node) {
            if (electronContact[node]) excludedElectron.push_back(node);
            if (holeContact[node]) excludedHole.push_back(node);
        }
        (*diagnostics)["physical_rows_only"] = physicalRows != nullptr;
        (*diagnostics)["excluded_electron_rows"] = excludedElectron.size();
        (*diagnostics)["excluded_hole_rows"] = excludedHole.size();
        (*diagnostics)["predicted_free_sums_after"] = globalContinuityLinearizedSums(
            matrix, residual, step, nodeCount, excludedElectron, excludedHole);
    }
    return true;
}

std::array<Real, 2> globalContinuityLinearizedSums(
    const SparseMatrixd& matrix, const VectorXd& residual, const VectorXd& step,
    int nodeCount, const std::vector<Index>& electronContactNodes,
    const std::vector<Index>& holeContactNodes)
{
    if (nodeCount <= 0 || matrix.rows() != 3 * nodeCount ||
        matrix.cols() != 3 * nodeCount || residual.size() != 3 * nodeCount ||
        step.size() != 3 * nodeCount)
        throw std::invalid_argument("globalContinuityLinearizedSums: expected a 3N system.");
    std::vector<int> carrierForRow(3 * nodeCount, -1);
    for (int node = 0; node < nodeCount; ++node) {
        carrierForRow[nodeCount + node] = 0;
        carrierForRow[2 * nodeCount + node] = 1;
    }
    for (Index node : electronContactNodes)
        if (node >= 0 && node < nodeCount) carrierForRow[nodeCount + node] = -1;
    for (Index node : holeContactNodes)
        if (node >= 0 && node < nodeCount) carrierForRow[2 * nodeCount + node] = -1;
    std::array<long double, 2> sums{};
    for (int row = nodeCount; row < 3 * nodeCount; ++row)
        if (carrierForRow[row] >= 0) sums[carrierForRow[row]] += residual(row);
    // Sum columns before applying the direction to retain cancellation precision.
    std::array<std::vector<long double>, 2> rows{
        std::vector<long double>(3 * nodeCount), std::vector<long double>(3 * nodeCount)};
    for (int outer = 0; outer < matrix.outerSize(); ++outer)
        for (SparseMatrixd::InnerIterator entry(matrix, outer); entry; ++entry)
            if (carrierForRow[entry.row()] >= 0)
                rows[carrierForRow[entry.row()]][entry.col()] += entry.value();
    for (int carrier = 0; carrier < 2; ++carrier)
        for (int col = 0; col < 3 * nodeCount; ++col)
            sums[carrier] += rows[carrier][col] * static_cast<long double>(step(col));
    return {static_cast<Real>(sums[0]), static_cast<Real>(sums[1])};
}

Real globalContinuityIdealAlphaLowerBound(
    const NewtonGlobalContinuityClosureEvaluation& evaluation,
    const NewtonGlobalContinuityClosureConfig& config)
{
    Real lower = 0.0;
    for (const auto* carrier : {&evaluation.electron, &evaluation.hole}) {
        const Real limit = carrier->qualified
            ? config.tolerance * std::max({std::abs(carrier->contactFlux),
                std::abs(carrier->integratedSource), config.sourceFloor})
            : config.absoluteTolerance;
        if (std::abs(carrier->mismatch) > limit)
            lower = std::max(lower, 1.0 - limit / std::abs(carrier->mismatch));
    }
    return lower;
}

} // namespace vela
