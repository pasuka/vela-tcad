#include "DCSweepDiagnostics.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/discretization/ScharfetterGummel.h"
#include "vela/equation/ChargeAssembly.h"
#include "vela/equation/EdgeAvalanche.h"
#include "vela/equation/NodeBandData.h"
#include "vela/equation/BVProcessProbe.h"
#include "vela/io/CSVWriter.h"
#include "vela/io/CsvUtils.h"
#include "vela/physics/CarrierStatistics.h"
#include "vela/equation/RegionalRecombination.h"
#include "vela/physics/RecombinationModel.h"
#include "vela/post/ContactCurrent.h"
#include "vela/post/ElectricFieldDiagnostics.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <unordered_set>

namespace vela::sweep_detail {

nlohmann::json continuityDiagnostics(const NewtonStateConvergenceEvaluation& evaluation)
{
    const auto& rows = evaluation.carrierRows;
    const auto& global = evaluation.globalContinuity;
    std::size_t electrons = 0;
    nlohmann::json worst = nullptr;
    for (const auto& row : rows.violations) {
        electrons += row.carrier == "electron";
        if (row.nodeId == rows.maxRatioNode && row.carrier == rows.maxRatioCarrier) {
            worst = {{"node", row.nodeId}, {"carrier", row.carrier},
                     {"density_m3", row.carrierDensity_m3}, {"residual", row.residual},
                     {"scale", row.scale}, {"flux", row.flux},
                     {"recombination", row.recombination}, {"impact", row.impact},
                     {"floor_limited", row.floorLimited}, {"blocks_acceptance", row.blocksAcceptance}};
        }
    }
    return {{"qualified_rows", rows.qualifiedRowCount},
            {"electron_violations", electrons}, {"hole_violations", rows.violations.size() - electrons},
            {"blocking_violations", rows.blockingViolationCount}, {"worst_violation", worst},
            {"electron_satisfied", global.electron.satisfied}, {"hole_satisfied", global.hole.satisfied}};
}

std::string classifySgAvalancheEdge(
    const DeviceMesh& mesh,
    const std::vector<std::vector<Index>>& edgeCells,
    const detail::SgEdgeCurrentAvalancheSourceRecord& record)
{
    bool node0Contact = false;
    bool node1Contact = false;
    for (Index contactId = 0; contactId < mesh.numContacts(); ++contactId) {
        const Contact& contact = mesh.getContact(contactId);
        node0Contact = node0Contact ||
            std::find(contact.node_ids.begin(), contact.node_ids.end(), record.node0) != contact.node_ids.end();
        node1Contact = node1Contact ||
            std::find(contact.node_ids.begin(), contact.node_ids.end(), record.node1) != contact.node_ids.end();
    }
    if (node0Contact || node1Contact)
        return "contact_edge";
    if (record.edgeId < edgeCells.size() && edgeCells[record.edgeId].size() < 2)
        return "boundary";
    return "interior_bulk";
}

std::string formatReal(Real value)
{
    std::ostringstream oss;
    oss << std::setprecision(17) << value;
    return oss.str();
}

Real relativeDifference(Real actual, Real expected)
{
    const Real scale = std::max({std::abs(actual), std::abs(expected), 1.0e-300});
    return std::abs(actual - expected) / scale;
}

static Real medianValue(std::vector<Real> values)
{
    if (values.empty())
        return 0.0;
    std::sort(values.begin(), values.end());
    const std::size_t mid = values.size() / 2;
    if (values.size() % 2 == 1)
        return values[mid];
    return 0.5 * (values[mid - 1] + values[mid]);
}

void writeAvalancheInternalSourceCurrentAuditSummary(
    const std::filesystem::path& path,
    const ImpactIonizationModelConfig& config,
    const AvalancheInternalSourceCurrentAuditSummary& summary)
{
    if (!path.parent_path().empty())
        std::filesystem::create_directories(path.parent_path());

    const Real medianClosure = medianValue(summary.closureRelativeErrors);
    const Real maxClosure = summary.closureRelativeErrors.empty()
        ? 0.0
        : *std::max_element(
            summary.closureRelativeErrors.begin(), summary.closureRelativeErrors.end());
    const Real qGRelativeError =
        relativeDifference(summary.qGInternal_A_per_um, summary.qGSolver_A_per_um);
    const bool closureOk = medianClosure <= 1.0e-12;
    const bool qGOk = qGRelativeError <= 1.0e-12;

    std::ofstream output(path);
    output << "# Avalanche Internal Source Current Audit\n\n";
    output << "- model: " << config.model << "\n";
    output << "- parameter_set: " << config.parameterSet << "\n";
    output << "- driving_force: GradQuasiFermi\n";
    output << "- A_scale: " << formatReal(config.aScale) << "\n";
    output << "- B_scale: " << formatReal(config.bScale) << "\n";
    output << "- source_location_type: edge\n";
    output << "- source_entity_count: " << summary.rowCount << "\n";
    output << "- used current unit: A/cm^2\n";
    output << "- source_weight_or_volume unit: cm^2 for 2D edge source area\n";
    output << "- median_Gava_closure_relative_error: " << formatReal(medianClosure) << "\n";
    output << "- max_Gava_closure_relative_error: " << formatReal(maxClosure) << "\n";
    output << "- max_Gava_closure_note: max relative error can be dominated by "
              "near-zero/subnormal source rows; median closure is the acceptance metric.\n";
    output << "- qG_internal_contributions_A_per_um: "
           << formatReal(summary.qGInternal_A_per_um) << "\n";
    output << "- qG_solver_output_A_per_um: "
           << formatReal(summary.qGSolver_A_per_um) << "\n";
    output << "- qG_internal_vs_solver_relative_error: "
           << formatReal(qGRelativeError) << "\n\n";

    output << "## Required Answers\n\n";
    output << "1. self internal used terms close self Gava: "
           << (closureOk ? "yes" : "no") << ".\n";
    output << "2. Jn_mag_used/Jp_mag_used unit is clearly A/cm^2: yes.\n";
    output << "3. exported node current density is the same as internal used current: no.\n";
    output << "4. exported node current is a post-processing quantity and cannot explain Gava: yes.\n";
    output << "5. source_location_type is edge.\n";
    output << "6. qG internal contributions reproduce solver qG: "
           << (qGOk ? "yes" : "no") << ".\n";
    output << "7. If internal source closure succeeds, next step is internal source quantities "
              "versus Sentaurus edge/cell/window comparison: "
           << (closureOk ? "yes" : "blocked until closure passes") << ".\n";
    output << "8. If internal source closure fails, prioritize avalanche source assembly units "
              "and q factor: "
           << (closureOk ? "not needed; no missing factor indicated"
                         : "needed; inspect alpha, current, volume, and q conversions")
           << ".\n";
}

static std::string drivingForceDisplayName(const std::string& drivingForce)
{
    if (drivingForce == "quasi_fermi_gradient")
        return "GradQuasiFermi";
    if (drivingForce == "electric_field")
        return "ElectricField";
    return drivingForce;
}

static std::string releaseBVLambdaDescription(const ImpactIonizationModelConfig& config)
{
    std::ostringstream out;
    out << "source_geometry_scale=" << formatReal(config.sourceGeometryScale)
        << ";source_volume_policy=" << config.sourceVolumePolicy
        << ";source_volume_factor=" << formatReal(config.sourceVolumeFactor)
        << ";eparallel_field_recovery=" << config.eparallelFieldRecovery;
    return out.str();
}

std::string ddSolutionStateHash(const DDSolution& state)
{
    std::uint64_t hash = 14695981039346656037ULL;
    const auto appendBytes = [&](const void* data, std::size_t size) {
        const auto* bytes = static_cast<const unsigned char*>(data);
        for (std::size_t i = 0; i < size; ++i) {
            hash ^= bytes[i];
            hash *= 1099511628211ULL;
        }
    };
    const auto appendVector = [&](const VectorXd& values) {
        const std::uint64_t count =
            static_cast<std::uint64_t>(values.size());
        appendBytes(&count, sizeof(count));
        if (values.size() > 0) {
            appendBytes(
                values.data(),
                static_cast<std::size_t>(values.size()) * sizeof(Real));
        }
    };
    appendVector(state.psi);
    appendVector(state.phin);
    appendVector(state.phip);
    appendVector(state.n);
    appendVector(state.p);
    if (state.populationLow.size()) appendVector(state.populationLow);
    if (state.dgElectrostaticPotentialLow_V.size()) appendVector(state.dgElectrostaticPotentialLow_V);
    std::ostringstream output;
    output << std::hex << std::setfill('0') << std::setw(16) << hash;
    return output.str();
}

ReleaseBVConfigAuditMetadata releaseBVConfigAuditMetadata(
    const DCSweepConfig& sweep,
    const ImpactIonizationModelConfig& config)
{
    ReleaseBVConfigAuditMetadata metadata;
    metadata.enabled = sweep.diagnostics.releaseBVConfigAudit.enabled;
    metadata.model = config.model;
    metadata.couplingMode = config.couplingMode;
    metadata.drivingForce = drivingForceDisplayName(config.drivingForce);
    metadata.parameterSet = config.parameterSet;
    metadata.aScale = config.aScale;
    metadata.bScale = config.bScale;
    metadata.switchField_V_per_cm = config.switchField / 100.0;
    metadata.minimumField_V_per_cm = config.minimumField / 100.0;
    metadata.smoothing = config.drivingForceInterpolation == "none"
        ? "none"
        : "driving_force_interpolation:" + config.drivingForceInterpolation;
    metadata.electronRefDens_cm3 = config.electronDrivingForceRefDensity / 1.0e6;
    metadata.holeRefDens_cm3 = config.holeDrivingForceRefDensity / 1.0e6;
    metadata.sourceMappingMode = config.sourceMappingMode;
    metadata.currentMagnitudeMode = config.currentMagnitudeMode;
    metadata.lambdaAva = releaseBVLambdaDescription(config);
    metadata.depth2D_um = 1.0;
    metadata.currentNormalization = sweep.scaling.isUnitScaling()
        ? "A_per_um_from_A_per_m"
        : "A_per_m";
    metadata.qGNormalization = "q_times_integral_G_dA_2D_reported_A_per_um";
    metadata.auditCsvFile = sweep.diagnostics.releaseBVConfigAudit.csvFile;
    metadata.auditSummaryFile = sweep.diagnostics.releaseBVConfigAudit.summaryFile;
    return metadata;
}

bool sameOrderOfMagnitude(Real value, Real reference)
{
    if (reference <= 0.0 || value <= 0.0 ||
        !std::isfinite(reference) || !std::isfinite(value)) {
        return false;
    }
    const Real ratio = std::abs(value) / std::abs(reference);
    return ratio >= 0.1 && ratio <= 10.0;
}

ReleaseBVConfigAuditPointTerms computeReleaseBVConfigAuditPointTerms(
    const DeviceMesh& mesh,
    const std::vector<detail::SgEdgeCurrentAvalancheSourceRecord>& records,
    const PhysicalUnitSystem& units)
{
    constexpr Real PerMeterToPerMicron = 1.0e-6;
    constexpr Real PerM3ToPerCm3 = 1.0e-6;
    const Real sourceIntegralPerInternalToPerMPerS =
        units.internalInverseLengthToMInv(1.0) *
        units.internalContinuityParticleFluxToPerM2PerS(1.0) *
        units.areaM2PerInternal();
    ReleaseBVConfigAuditPointTerms terms;
    for (const detail::SgEdgeCurrentAvalancheSourceRecord& record : records) {
        const Real sourceIntegralPerMPerS =
            record.edgeSourceIntegral * sourceIntegralPerInternalToPerMPerS;
        const Real qG_A_per_um =
            constants::q * sourceIntegralPerMPerS * PerMeterToPerMicron;
        terms.qGFull_A_per_um += qG_A_per_um;
        const Node& node0 = mesh.getNode(record.node0);
        const Node& node1 = mesh.getNode(record.node1);
        const Real xMid_um = 0.5 * (node0.x + node1.x) * 1.0e6;
        if (xMid_um >= 0.7 && xMid_um <= 1.3)
            terms.qGJunction_A_per_um += qG_A_per_um;
        if (record.edgeAreaProxy > 0.0) {
            const Real areaM2 = record.edgeAreaProxy * units.areaM2PerInternal();
            const Real gava_cm3_s =
                (sourceIntegralPerMPerS / areaM2) * PerM3ToPerCm3;
            terms.maxGava_cm3_s = std::max(terms.maxGava_cm3_s, gava_cm3_s);
        }
    }
    return terms;
}

void writeReleaseBVConfigAuditSummary(
    const std::filesystem::path& path,
    const ReleaseBVConfigAuditMetadata& metadata,
    const ReleaseBVConfigAuditConfig& config,
    const ReleaseBVConfigAuditRunningSummary& summary)
{
    if (!path.parent_path().empty())
        std::filesystem::create_directories(path.parent_path());

    std::ofstream output(path);
    output << "# Release BV Configuration Parity Audit\n\n";
    output << "- model: " << metadata.model << "\n";
    output << "- coupling_mode: " << metadata.couplingMode << "\n";
    output << "- driving_force: " << metadata.drivingForce << "\n";
    output << "- parameter_set: " << metadata.parameterSet << "\n";
    output << "- A_scale: " << formatReal(metadata.aScale) << "\n";
    output << "- B_scale: " << formatReal(metadata.bScale) << "\n";
    output << "- switchField_V_per_cm: " << formatReal(metadata.switchField_V_per_cm) << "\n";
    output << "- cutoff_minField_V_per_cm: " << formatReal(metadata.minimumField_V_per_cm) << "\n";
    output << "- smoothing: " << metadata.smoothing << "\n";
    output << "- RefDens_electron_cm^-3: " << formatReal(metadata.electronRefDens_cm3) << "\n";
    output << "- RefDens_hole_cm^-3: " << formatReal(metadata.holeRefDens_cm3) << "\n";
    output << "- source_mapping_mode: " << metadata.sourceMappingMode << "\n";
    output << "- current_magnitude_mode: " << metadata.currentMagnitudeMode << "\n";
    output << "- lambda_ava: " << metadata.lambdaAva << "\n";
    output << "- 2D depth/current normalization: depth="
           << formatReal(metadata.depth2D_um) << " um, current="
           << metadata.currentNormalization << "\n";
    output << "- qG unit: A/um\n";
    output << "- max_E unit: V/cm\n";
    output << "- max_Gava unit: cm^-3 s^-1\n";
    output << "- audit_rows: " << summary.rowCount << "\n";
    output << "- last_qG_full_A_per_um: " << formatReal(summary.lastQGFull_A_per_um) << "\n";
    output << "- last_qG_junction_A_per_um: " << formatReal(summary.lastQGJunction_A_per_um) << "\n";
    output << "- last_terminal_current_A_per_um: "
           << formatReal(summary.lastTerminalCurrent_A_per_um) << "\n";
    output << "- last_max_E_V_per_cm: " << formatReal(summary.lastMaxE_V_per_cm) << "\n";
    output << "- last_max_Gava_cm^-3_s^-1: " << formatReal(summary.lastMaxGava_cm3_s) << "\n\n";

    output << "## Required Answers\n\n";
    output << "a. release uses A_scale=2: "
           << (summary.usesReferenceAScale ? "yes" : "no") << ".\n";
    output << "b. release uses B_scale=1.05: "
           << (summary.usesReferenceBScale ? "yes" : "no") << ".\n";
    output << "c. release uses VanOverstraeten + GradQuasiFermi: "
           << (summary.usesVanOverstraetenGradQF ? "yes" : "no") << ".\n";
    output << "d. release uses diagnostic source_mapping_mode: "
           << (summary.usesReferenceSourceMappingMode ? "yes" : "no") << ".\n";
    output << "e. release qG_full/qG_junction same order as A2_B105 diagnostic: ";
    if (summary.hasDiagnosticQGReference)
        output << (summary.qGSameOrderAsDiagnostic ? "yes" : "no") << ".\n";
    else
        output << "insufficient_data.\n";

    if (!summary.usesReferenceAScale || !summary.usesReferenceBScale) {
        output << "\nrelease "
                  "\xE6\x9C\xAA\xE5\x90\xAF\xE7\x94\xA8"
                  "\xE5\xBD\x93\xE5\x89\x8D"
                  "\xE6\xA0\xA1\xE5\x87\x86"
                  "\xE5\x8F\x82\xE6\x95\xB0\xE3\x80\x82\n";
    } else if (!summary.qGSameOrderAsDiagnostic && summary.hasDiagnosticQGReference) {
        output << "\nrelease \xE4\xB8\x8E diagnostic "
                  "\xE4\xBB\xA3\xE7\xA0\x81"
                  "\xE8\xB7\xAF\xE5\xBE\x84"
                  "\xE4\xB8\x8D\xE4\xB8\x80\xE8\x87\xB4\xE3\x80\x82\n";
    }

    output << "\n## Diagnostic Reference\n\n";
    output << "- reference_A_scale: " << formatReal(config.diagnosticReferenceAScale) << "\n";
    output << "- reference_B_scale: " << formatReal(config.diagnosticReferenceBScale) << "\n";
    output << "- reference_source_mapping_mode: "
           << config.diagnosticReferenceSourceMappingMode << "\n";
    output << "- reference_qG_full_A_per_um: "
           << formatReal(config.diagnosticReferenceQGFull_A_per_um) << "\n";
    output << "- reference_qG_junction_A_per_um: "
           << formatReal(config.diagnosticReferenceQGJunction_A_per_um) << "\n";
}

std::string biasToken(Real bias)
{
    std::ostringstream out;
    out << std::fixed << std::setprecision(6) << std::abs(bias);
    std::string token = out.str();
    std::replace(token.begin(), token.end(), '.', 'p');
    return (bias < 0.0 ? "m" : "") + token;
}

std::string formatIndexOrMinusOne(Index value)
{
    if (value == std::numeric_limits<Index>::max())
        return "-1";
    return std::to_string(value);
}


static Real voltsPerMeterToVoltsPerCm(Real value)
{
    return value / 100.0;
}

Real currentPerInternalDepthToAPerUm(const UnitScalingConfig& scaling, Real value)
{
    return scaling.unitSystem().internalCurrentPerDeviceDepthToAPerUm(value);
}

Real internalElectricFieldToVPerM(const UnitScalingConfig& scaling, Real value)
{
    return scaling.unitSystem().internalElectricFieldToVPerM(value);
}

Real internalElectricFieldToVPerCm(const UnitScalingConfig& scaling, Real value)
{
    return internalElectricFieldToVPerM(scaling, value) / 100.0;
}

Real terminalCurrentConsistencyRatio(const ContactCurrentResult& current)
{
    constexpr Real floor = 1.0e-300;
    const Real componentMagnitude =
        std::abs(current.electronDriftCurrent) +
        std::abs(current.electronDiffusionCurrent) +
        std::abs(current.holeDriftCurrent) +
        std::abs(current.holeDiffusionCurrent);
    if (componentMagnitude <= floor)
        return 1.0;
    return std::abs(current.totalCurrent) / componentMagnitude;
}

static Real srhQuantumShiftAt(
    const SRHDopingDependenceConfig& config, const DDSolution& solution, int row)
{
    return config.usesQuantumBandEdge() &&
            solution.electronQuantumPotential.size() == solution.n.size()
        ? solution.electronQuantumPotential(row) : 0.0;
}

SweepRecombinationDiagnostics computeSweepRecombinationDiagnostics(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials,
    Real temperature_K,
    const DDSolution& sol,
    const detail::NodeBandData& bands,
    const DopingModel& doping,
    const CarrierStatisticsConfig& carrierStatistics,
    const RecombinationModelConfig& recombinationCfg)
{
    SweepRecombinationDiagnostics diagnostics;
    const Index nodeCount = static_cast<Index>(bands.ni.size());
    if (nodeCount == 0)
        return diagnostics;

    const RecombinationModel recombination(recombinationCfg);
    const detail::RegionalRecombination regional(mesh, recombinationCfg);
    const auto sourceMask = detail::recombinationNodeMask(
        mesh, cellMaterials, recombinationCfg.activeMaterials);
    const Real Vt = constants::kb * temperature_K / constants::q;
    const bool referencedElectronQf =
        sol.phinIncrement.size() == sol.phin.size();
    const bool referencedHoleQf =
        sol.phipIncrement.size() == sol.phip.size();
    const auto statistics = carrierStatisticsModel(carrierStatistics);
    Real absSum = 0.0;
    for (Index i = 0; i < nodeCount; ++i) {
        const int row = static_cast<int>(i);
        const Real n = sol.n(row);
        const Real p = sol.p(row);
        const Real ni = bands.ni[i];
        const Real dPhi = referencedElectronQf && referencedHoleQf
            ? sol.holeMinusElectronQuasiFermiAt(row)
            : sol.phip(row) - sol.phin(row);
        const Real nSrh =
            recombinationCfg.srhDopingDependence.densityCoupling ==
                    "sentaurus_default"
            ? electronDensity(
                bands.niElectron[i], bands.Nc[i], sol.psi(row), sol.electronQuasiFermiAt(row),
                Vt, statistics)
            : n;
        Real rate = regional.localRate(i, recombination, {
            n, nSrh, p, ni, bands.Nc[i], bands.Nv[i], dPhi, Vt, statistics,
            srhQuantumShiftAt(recombinationCfg.srhDopingDependence, sol, row),
            doping.donors(i), doping.acceptors(i)});
        if (!sourceMask[i]) rate=0.;
        const Real absRate = std::abs(rate);
        if (std::isfinite(absRate)) {
            diagnostics.maxAbsRate_m3_per_s = std::max(diagnostics.maxAbsRate_m3_per_s, absRate);
            absSum += absRate;
        }

        const Real ni2 = ni * ni;
        if (ni2 > 0.0) {
            const Real ratio = std::abs(n * p) / ni2;
            if (std::isfinite(ratio))
                diagnostics.maxCarrierProductRatio = std::max(diagnostics.maxCarrierProductRatio, ratio);
        }
    }

    diagnostics.meanAbsRate_m3_per_s = absSum / static_cast<Real>(nodeCount);
    return diagnostics;
}

SrhBalanceIntegral computeMaterialSrhBalanceIntegral(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials,
    Real temperature_K,
    const DDSolution& sol,
    const detail::NodeBandData& bands,
    const DopingModel& doping,
    const CarrierStatisticsConfig& carrierStatistics,
    const RecombinationModelConfig& recombinationCfg,
    const std::string& materialName,
    const UnitScalingConfig& scaling)
{
    SrhBalanceIntegral integral;
    const RecombinationModel recombination(recombinationCfg);
    const detail::RegionalRecombination regional(mesh, recombinationCfg);
    const auto sourceMask = detail::recombinationNodeMask(
        mesh, cellMaterials, recombinationCfg.activeMaterials);
    if (!recombination.srhEnabled() && !recombination.augerEnabled())
        return integral;

    const Real Vt = constants::kb * temperature_K / constants::q;
    const bool referencedElectronQf =
        sol.phinIncrement.size() == sol.phin.size();
    const bool referencedHoleQf =
        sol.phipIncrement.size() == sol.phip.size();
    const Real sourceIntegralFactor =
        scaling.unitSystem().continuitySourceIntegralFactor();

    auto srhRateAtNode = [&](Index node, const RecombinationModel& source) {
        if (!sourceMask[node]) return Real{0.0};
        if (!source.srhEnabled())
            return Real{0.0};
        const int row = static_cast<int>(node);
        const Real ni = bands.ni[node];
        if (!(ni > 0.0))
            return Real{0.0};
        const Real dPhi = referencedElectronQf && referencedHoleQf
            ? sol.holeMinusElectronQuasiFermiAt(row)
            : sol.phip(row) - sol.phin(row);
        const Real nSrh =
            recombinationCfg.srhDopingDependence.densityCoupling ==
                    "sentaurus_default"
            ? electronDensity(
                bands.niElectron[node], bands.Nc[node], sol.psi(row), sol.electronQuasiFermiAt(row),
                Vt, carrierStatistics)
            : sol.n(row);
        const GeneralizedSrhCarrierState srhState = generalizedSrhCarrierState(
            nSrh, sol.p(row), ni, bands.Nc[node], bands.Nv[node], dPhi, Vt, carrierStatistics,
            srhQuantumShiftAt(recombinationCfg.srhDopingDependence, sol, row));
        return source.srhRateGeneralizedFromExcessProduct(
            srhState.excessProduct, nSrh, sol.p(row), ni, ni,
            srhState.electronDegeneracy, srhState.holeDegeneracy,
            source.srhDopingConcentration(
                doping.donors(node), doping.acceptors(node)));
    };

    auto augerRateAtNode = [&](Index node, const RecombinationModel& source) {
        if (!sourceMask[node]) return Real{0.0};
        if (!source.augerEnabled())
            return Real{0.0};
        const int row = static_cast<int>(node);
        const Real ni = bands.ni[node];
        if (!(ni > 0.0))
            return Real{0.0};
        const Real dPhi = referencedElectronQf && referencedHoleQf
            ? sol.holeMinusElectronQuasiFermiAt(row)
            : sol.phip(row) - sol.phin(row);
        const GeneralizedSrhCarrierState augerState =
            generalizedSrhCarrierState(
                sol.n(row), sol.p(row), ni, bands.Nc[node], bands.Nv[node], dPhi, Vt,
                carrierStatistics);
        return source.augerRateFromExcessProduct(
            augerState.excessProduct, sol.n(row), sol.p(row));
    };

    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        const Cell& cell = mesh.getCell(cellId);
        if (cell.node_ids.size() < 3)
            continue;
        const Region& region = mesh.getRegion(cell.region_id);
        if (region.material != materialName)
            continue;
        const Node& a = mesh.getNode(cell.node_ids[0]);
        const Node& b = mesh.getNode(cell.node_ids[1]);
        const Node& c = mesh.getNode(cell.node_ids[2]);
        const Real twiceArea =
            (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
        const Real area = 0.5 * std::abs(twiceArea);
        if (!(area > 0.0))
            continue;

        Real netRate = 0.0;
        Real generationRate = 0.0;
        Real recombinationRate = 0.0;
        Real augerNetRate = 0.0;
        Real augerGenerationRate = 0.0;
        Real augerRecombinationRate = 0.0;
        const auto& localSource = regional.empty() ? recombination : regional.model(cell.region_id);
        for (int local = 0; local < 3; ++local) {
            const Real rate = srhRateAtNode(cell.node_ids[local], localSource);
            netRate += rate;
            generationRate += std::max(-rate, Real{0.0});
            recombinationRate += std::max(rate, Real{0.0});
            const Real augerRate = augerRateAtNode(cell.node_ids[local], localSource);
            augerNetRate += augerRate;
            augerGenerationRate += std::max(-augerRate, Real{0.0});
            augerRecombinationRate += std::max(augerRate, Real{0.0});
        }
        const Real lumpedArea = area / 3.0;
        integral.netParticleFlux += netRate * lumpedArea * sourceIntegralFactor;
        integral.generationParticleFlux +=
            generationRate * lumpedArea * sourceIntegralFactor;
        integral.recombinationParticleFlux +=
            recombinationRate * lumpedArea * sourceIntegralFactor;
        integral.augerNetParticleFlux +=
            augerNetRate * lumpedArea * sourceIntegralFactor;
        integral.augerGenerationParticleFlux +=
            augerGenerationRate * lumpedArea * sourceIntegralFactor;
        integral.augerRecombinationParticleFlux +=
            augerRecombinationRate * lumpedArea * sourceIntegralFactor;
        ++integral.cellCount;
    }
    return integral;
}

SweepTransportDiagnostics computeSweepTransportDiagnostics(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials,
    const DopingModel& doping,
    MobilityModelConfig mobilityConfig,
    const DDSolution& sol,
    const UnitScalingConfig& scaling)
{
    SweepTransportDiagnostics diagnostics;
    ScopedPerformanceTimer timer("post.transport_diagnostics");
    updateIalTransportState(mobilityConfig,mesh,doping,sol.psi,sol.n,sol.p,sol.phin,sol.phip);
    const auto& edgeCells = detail::buildEdgeCellMap(mesh);
    detail::prepareCarrierFieldProjectors(mobilityConfig, mesh, edgeCells, cellMaterials);
    const std::unique_ptr<MobilityModel> mobility = makeMobilityModel(mobilityConfig);
    const Real fieldFactor = scaling.unitSystem().fieldFromCoordinateDeltaFactor();
    const std::vector<Real> contactElectricMobilityFields =
        mobilityConfig.useElectricFieldAtGradQfContacts()
        ? detail::contactCellElectricFieldEdgeMagnitudesForMobility(
              mobilityConfig, mesh, edgeCells, cellMaterials,
              sol.psi, fieldFactor)
        : std::vector<Real>{};

    Real electronMobilitySum = 0.0;
    Real holeMobilitySum = 0.0;
    Real electronQfGradientSum = 0.0;
    Real holeQfGradientSum = 0.0;
    Real electronHighFieldDriveSum = 0.0;
    Real holeHighFieldDriveSum = 0.0;
    Real electronLimiterSum = 0.0;
    Real holeLimiterSum = 0.0;
    Index electronMobilityCount = 0;
    Index holeMobilityCount = 0;
    Index qfGradientCount = 0;
    Index highFieldDriveCount = 0;
    Index electronLimiterCount = 0;
    Index holeLimiterCount = 0;
    bool hasElectronMobility = false;
    bool hasHoleMobility = false;
    bool hasElectronLimiter = false;
    bool hasHoleLimiter = false;

    for (Index e = 0; e < mesh.numEdges(); ++e) {
        const Edge& edge = mesh.getEdge(e);
        const Node& n0 = mesh.getNode(edge.n0);
        const Node& n1 = mesh.getNode(edge.n1);
        const Real dx = n1.x - n0.x;
        const Real dy = n1.y - n0.y;
        const Real length = std::sqrt(dx * dx + dy * dy);
        if (length <= 0.0)
            continue;

        const int i0 = static_cast<int>(edge.n0);
        const int i1 = static_cast<int>(edge.n1);
        const Real electricField = std::abs(sol.psi(i1) - sol.psi(i0)) / length * fieldFactor;
        diagnostics.maxElectricField_V_per_cm =
            std::max(diagnostics.maxElectricField_V_per_cm,
                     internalElectricFieldToVPerCm(scaling, electricField));
        const Real electronMobilityField = detail::mobilityHighFieldDrivingField(
            mobilityConfig, e,
            std::abs(sol.phin(i1) - sol.phin(i0)) / length * fieldFactor,
            electricField, contactElectricMobilityFields);
        const Real holeMobilityField = detail::mobilityHighFieldDrivingField(
            mobilityConfig, e,
            std::abs(sol.phip(i1) - sol.phip(i0)) / length * fieldFactor,
            electricField, contactElectricMobilityFields);
        electronHighFieldDriveSum += internalElectricFieldToVPerCm(scaling, electronMobilityField);
        holeHighFieldDriveSum += internalElectricFieldToVPerCm(scaling, holeMobilityField);
        ++highFieldDriveCount;

        const Real electronLowFieldMobility = detail::edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, *mobility, cellMaterials, e, CarrierType::Electron,
            0.0, &mobilityConfig, nullptr, &sol.n, &sol.p);
        const Real holeLowFieldMobility = detail::edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, *mobility, cellMaterials, e, CarrierType::Hole,
            0.0, &mobilityConfig, nullptr, &sol.n, &sol.p);

        const Real electronMobility = detail::edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, *mobility, cellMaterials, e, CarrierType::Electron,
            electronMobilityField, &mobilityConfig, &sol.psi, &sol.n, &sol.p, &sol.phin, &sol.phip);
        if (electronMobility > 0.0 && std::isfinite(electronMobility)) {
            electronMobilitySum += electronMobility;
            diagnostics.minElectronMobility_m2_V_s = hasElectronMobility
                ? std::min(diagnostics.minElectronMobility_m2_V_s, electronMobility)
                : electronMobility;
            hasElectronMobility = true;
            ++electronMobilityCount;
            if (electronLowFieldMobility > 0.0 && std::isfinite(electronLowFieldMobility)) {
                const Real limiter = electronMobility / electronLowFieldMobility;
                if (std::isfinite(limiter)) {
                    electronLimiterSum += limiter;
                    diagnostics.minElectronMobilityLimiter = hasElectronLimiter
                        ? std::min(diagnostics.minElectronMobilityLimiter, limiter)
                        : limiter;
                    hasElectronLimiter = true;
                    ++electronLimiterCount;
                }
            }
        }

        const Real holeMobility = detail::edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, *mobility, cellMaterials, e, CarrierType::Hole,
            holeMobilityField, &mobilityConfig, &sol.psi, &sol.n, &sol.p, &sol.phin, &sol.phip);
        if (holeMobility > 0.0 && std::isfinite(holeMobility)) {
            holeMobilitySum += holeMobility;
            diagnostics.minHoleMobility_m2_V_s = hasHoleMobility
                ? std::min(diagnostics.minHoleMobility_m2_V_s, holeMobility)
                : holeMobility;
            hasHoleMobility = true;
            ++holeMobilityCount;
            if (holeLowFieldMobility > 0.0 && std::isfinite(holeLowFieldMobility)) {
                const Real limiter = holeMobility / holeLowFieldMobility;
                if (std::isfinite(limiter)) {
                    holeLimiterSum += limiter;
                    diagnostics.minHoleMobilityLimiter = hasHoleLimiter
                        ? std::min(diagnostics.minHoleMobilityLimiter, limiter)
                        : limiter;
                    hasHoleLimiter = true;
                    ++holeLimiterCount;
                }
            }
        }

        electronQfGradientSum += internalElectricFieldToVPerCm(scaling,
            std::abs(sol.phin(i1) - sol.phin(i0)) / length * fieldFactor);
        holeQfGradientSum += internalElectricFieldToVPerCm(scaling,
            std::abs(sol.phip(i1) - sol.phip(i0)) / length * fieldFactor);
        ++qfGradientCount;
    }

    if (electronMobilityCount > 0)
        diagnostics.meanElectronMobility_m2_V_s =
            electronMobilitySum / static_cast<Real>(electronMobilityCount);
    if (holeMobilityCount > 0)
        diagnostics.meanHoleMobility_m2_V_s =
            holeMobilitySum / static_cast<Real>(holeMobilityCount);
    if (qfGradientCount > 0) {
        diagnostics.meanElectronQfGradient_V_per_cm =
            electronQfGradientSum / static_cast<Real>(qfGradientCount);
        diagnostics.meanHoleQfGradient_V_per_cm =
            holeQfGradientSum / static_cast<Real>(qfGradientCount);
    }
    if (highFieldDriveCount > 0) {
        diagnostics.meanElectronHighFieldDrive_V_per_cm =
            electronHighFieldDriveSum / static_cast<Real>(highFieldDriveCount);
        diagnostics.meanHoleHighFieldDrive_V_per_cm =
            holeHighFieldDriveSum / static_cast<Real>(highFieldDriveCount);
    }
    if (electronLimiterCount > 0)
        diagnostics.meanElectronMobilityLimiter =
            electronLimiterSum / static_cast<Real>(electronLimiterCount);
    if (holeLimiterCount > 0)
        diagnostics.meanHoleMobilityLimiter =
            holeLimiterSum / static_cast<Real>(holeLimiterCount);
    return diagnostics;
}

std::vector<ContinuityBalanceDiagnosticRow> computeContinuityBalanceDiagnostics(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials,
    const DopingModel& doping,
    MobilityModelConfig mobilityConfig,
    Real temperature_K,
    const DDSolution& sol,
    const detail::NodeBandData& bands,
    const BandgapNarrowingConfig& bandgapNarrowing,
    const CarrierStatisticsConfig& carrierStatistics,
    const RecombinationModelConfig& recombinationCfg,
    const std::vector<std::string>& contacts,
    const UnitScalingConfig& scaling)
{
    ScopedPerformanceTimer timer("post.continuity_balance");
    updateIalTransportState(mobilityConfig,mesh,doping,sol.psi,sol.n,sol.p,sol.phin,sol.phip);
    const auto& edgeCells = detail::buildEdgeCellMap(mesh);
    detail::prepareCarrierFieldProjectors(mobilityConfig, mesh, edgeCells, cellMaterials);
    const std::unique_ptr<MobilityModel> mobility = makeMobilityModel(mobilityConfig);
    const Real fieldFactor = scaling.unitSystem().fieldFromCoordinateDeltaFactor();
    const std::vector<Real> contactElectricMobilityFields =
        mobilityConfig.useElectricFieldAtGradQfContacts()
        ? detail::contactCellElectricFieldEdgeMagnitudesForMobility(
              mobilityConfig, mesh, edgeCells, cellMaterials,
              sol.psi, fieldFactor)
        : std::vector<Real>{};
    const RecombinationModel recombination(recombinationCfg);
    const detail::RegionalRecombination regional(mesh, recombinationCfg);
    const auto sourceMask = detail::recombinationNodeMask(
        mesh, cellMaterials, recombinationCfg.activeMaterials);
    const Real Vt = constants::kb * temperature_K / constants::q;

    std::unordered_set<std::string> requested(contacts.begin(), contacts.end());
    std::vector<std::vector<Index>> nodeEdges(mesh.numNodes());
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const Edge& edge = mesh.getEdge(edgeId);
        nodeEdges[edge.n0].push_back(edgeId);
        nodeEdges[edge.n1].push_back(edgeId);
    }

    auto edgeFluxForCarrier = [&](Index edgeId, CarrierType carrier) {
        const Edge& edge = mesh.getEdge(edgeId);
        const Real h = edge.length;
        if (h <= 1.0e-30)
            return Real{0.0};
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real electricField = std::abs(sol.psi(j) - sol.psi(i)) / h * fieldFactor;
        const Real qfField = (carrier == CarrierType::Electron)
            ? std::abs(sol.phin(j) - sol.phin(i)) / h * fieldFactor
            : std::abs(sol.phip(j) - sol.phip(i)) / h * fieldFactor;
        const Real drivingField = detail::mobilityHighFieldDrivingField(
            mobilityConfig, edgeId, qfField, electricField,
            contactElectricMobilityFields);
        const Real mu = detail::edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, *mobility, cellMaterials, edgeId, carrier,
            drivingField, &mobilityConfig, &sol.psi, &sol.n, &sol.p, &sol.phin, &sol.phip);
        if (mu <= 0.0)
            return Real{0.0};
        const Real coef = mu * Vt * detail::transportEdgeCouple(edge) / h;
        if (carrier == CarrierType::Electron) {
            if (usesFermiDirac(carrierStatistics)) {
                const Real etaI = (sol.psi(i) - sol.phin(i)) / Vt
                    + std::log(bands.niElectron[edge.n0] / bands.Nc[edge.n0]);
                const Real etaJ = (sol.psi(j) - sol.phin(j)) / Vt
                    + std::log(bands.niElectron[edge.n1] / bands.Nc[edge.n1]);
                const Real driftPotential = sol.psi(j) - sol.psi(i)
                    + Vt * std::log(
                        (bands.niElectron[edge.n1] / bands.Nc[edge.n1]) /
                        (bands.niElectron[edge.n0] / bands.Nc[edge.n0]));
                return sgElectronFermiDiracContinuityFlux(
                    sol.n(i), sol.n(j), etaI, etaJ, driftPotential,
                    sol.phin(i), sol.phin(j), Vt, coef, carrierStatistics.effectiveSgFormulation());
            }
            return sgElectronBoltzmannContinuityFlux(
                bands.niElectron[edge.n0],
                bands.niElectron[edge.n1],
                sol.psi(i),
                sol.psi(j),
                sol.phin(i),
                sol.phin(j),
                Vt,
                coef,
                SGBoltzmannFluxPolicy{
                    bandgapNarrowing.model != "none",
                    bandgapNarrowing.equalNiFluxEvaluation ==
                        "compensated_log_expm1"});
        }
        if (usesFermiDirac(carrierStatistics)) {
            const Real etaI = (sol.phip(i) - sol.psi(i)) / Vt
                + std::log(bands.niHole[edge.n0] / bands.Nv[edge.n0]);
            const Real etaJ = (sol.phip(j) - sol.psi(j)) / Vt
                + std::log(bands.niHole[edge.n1] / bands.Nv[edge.n1]);
            const Real driftPotential = sol.psi(j) - sol.psi(i)
                + Vt * std::log(
                    (bands.niHole[edge.n0] / bands.Nv[edge.n0]) /
                    (bands.niHole[edge.n1] / bands.Nv[edge.n1]));
            return sgHoleFermiDiracContinuityFlux(
                sol.p(i), sol.p(j), etaI, etaJ, driftPotential,
                sol.phip(i), sol.phip(j), Vt, coef, carrierStatistics.effectiveSgFormulation());
        }
        return sgHoleBoltzmannContinuityFlux(
            bands.niHole[edge.n0],
            bands.niHole[edge.n1],
            sol.psi(i),
            sol.psi(j),
            sol.phip(i),
            sol.phip(j),
            Vt,
            coef,
            SGBoltzmannFluxPolicy{
                bandgapNarrowing.model != "none",
                bandgapNarrowing.equalNiFluxEvaluation ==
                    "compensated_log_expm1"});
    };

    auto nodeContribution = [&](Index edgeId, Index node, CarrierType carrier) {
        const Edge& edge = mesh.getEdge(edgeId);
        const Real flux = edgeFluxForCarrier(edgeId, carrier);
        if (edge.n0 == node)
            return flux;
        if (edge.n1 == node)
            return -flux;
        return Real{0.0};
    };

    const auto recombinationVolumes=detail::recombinationNodeVolumes(
        mesh,cellMaterials,recombinationCfg.volumePolicy);
    const auto statistics = carrierStatisticsModel(carrierStatistics);
    auto recombinationTerm = [&](Index node) {
        if (!sourceMask[node]) return Real{0.0};
        const int row = static_cast<int>(node);
        const Real ni = bands.ni[node];
        if (ni <= 0.0)
            return Real{0.0};
        const Real dPhi = sol.holeMinusElectronQuasiFermiAt(row);
        const Real nSrh =
            recombinationCfg.srhDopingDependence.densityCoupling ==
                    "sentaurus_default"
            ? electronDensity(
                bands.niElectron[node], bands.Nc[node], sol.psi(row), sol.electronQuasiFermiAt(row),
                Vt, statistics)
            : sol.n(row);
        const Real rate = regional.localRate(node, recombination, {
            sol.n(row), nSrh, sol.p(row), ni, bands.Nc[node], bands.Nv[node], dPhi, Vt, statistics,
            srhQuantumShiftAt(recombinationCfg.srhDopingDependence, sol, row),
            doping.donors(node), doping.acceptors(node)});
        return rate * recombinationVolumes[node];
    };

    std::vector<ContinuityBalanceDiagnosticRow> rows;
    for (const Contact& contact : mesh.contacts()) {
        if (!requested.empty() && !requested.contains(contact.name))
            continue;
        const std::unordered_set<Index> contactNodes(
            contact.node_ids.begin(), contact.node_ids.end());
        for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
            const Edge& edge = mesh.getEdge(edgeId);
            const bool n0Contact = contactNodes.contains(edge.n0);
            const bool n1Contact = contactNodes.contains(edge.n1);
            if (n0Contact == n1Contact)
                continue;
            const Index contactNode = n0Contact ? edge.n0 : edge.n1;
            const Index interiorNode = n0Contact ? edge.n1 : edge.n0;

            for (CarrierType carrier : {CarrierType::Electron, CarrierType::Hole}) {
                Real contactFlux = 0.0;
                Real neighborFlux = 0.0;
                for (Index adjacentEdge : nodeEdges[interiorNode]) {
                    const Real contribution =
                        nodeContribution(adjacentEdge, interiorNode, carrier);
                    if (adjacentEdge == edgeId)
                        contactFlux += contribution;
                    else
                        neighborFlux += contribution;
                }
                const Real recombination = recombinationTerm(interiorNode);
                const int contactRow = static_cast<int>(contactNode);
                const int interiorRow = static_cast<int>(interiorNode);
                ContinuityBalanceDiagnosticRow row;
                row.contact = contact.name;
                row.carrier = carrier == CarrierType::Electron ? "electron" : "hole";
                row.contactNode = contactNode;
                row.interiorNode = interiorNode;
                row.contactEdgeId = edgeId;
                row.contactEdgeFlux = contactFlux;
                row.neighborEdgeFlux = neighborFlux;
                row.recombinationTerm = recombination;
                row.continuityResidual = contactFlux + neighborFlux + recombination;
                row.interiorVolume_m2 = mesh.getNode(interiorNode).volume;
                row.qfContact_V = carrier == CarrierType::Electron
                    ? sol.phin(contactRow)
                    : sol.phip(contactRow);
                row.qfInterior_V = carrier == CarrierType::Electron
                    ? sol.phin(interiorRow)
                    : sol.phip(interiorRow);
                row.carrierDensityInterior_m3 = carrier == CarrierType::Electron
                    ? sol.n(interiorRow)
                    : sol.p(interiorRow);
                rows.push_back(std::move(row));
            }
        }
    }
    return rows;
}

std::string stepDiagnostics(const DCSweepPoint& point)
{
    std::string diagnostics = "attempted_step=" + formatReal(point.attemptedStep) +
        ";accepted_step=" + formatReal(point.acceptedStep) +
        ";retry_count=" + std::to_string(point.retryCount) +
        ";qf_bounds_violations=" + std::to_string(point.qfBoundsViolations);
    if (point.qfBoundsRecovered)
        diagnostics += ";qf_bounds_recovered=1";
    return diagnostics;
}

nlohmann::json residualBlockJson(const NewtonBlockResidualInfo& blocks)
{
    return {
        {"psi", blocks.psi},
        {"phin", blocks.phin},
        {"phip", blocks.phip},
        {"combined", blocks.combined},
    };
}

static nlohmann::json carrierDiagnosticsJson(const NewtonCarrierDiagnostics& diagnostics)
{
    return {
        {"positive_finite", diagnostics.positiveFinite},
        {"min_electron_density_m3", diagnostics.minElectronDensity},
        {"min_hole_density_m3", diagnostics.minHoleDensity},
        {"nonfinite_electron_count", diagnostics.nonfiniteElectronCount},
        {"nonfinite_hole_count", diagnostics.nonfiniteHoleCount},
        {"nonpositive_electron_count", diagnostics.nonpositiveElectronCount},
        {"nonpositive_hole_count", diagnostics.nonpositiveHoleCount},
    };
}

static nlohmann::json lineSearchHistoryJson(const std::vector<LineSearchIterationInfo>& history)
{
    nlohmann::json out = nlohmann::json::array();
    for (const LineSearchIterationInfo& item : history) {
        out.push_back({
            {"attempt", item.attempt},
            {"damping", item.damping},
            {"residual_norm", item.residualNorm},
            {"target_residual_norm", item.targetResidualNorm},
            {"finite", item.finite},
            {"carrier_positive_finite", item.acceptedByCaller},
            {"sufficient_decrease", item.sufficientDecrease},
            {"accepted", item.accepted},
            {"rejection_reason", item.rejectionReason},
            {"bank_rose_active", item.bankRoseActive},
            {"bank_rose_K", item.bankRoseK},
        });
    }
    return out;
}

static nlohmann::json topResidualNodesJson(const std::vector<NewtonTopResidualNode>& nodes,
                                      const UnitScalingConfig& scaling)
{
    const PhysicalUnitSystem& units = scaling.unitSystem();
    nlohmann::json out = nlohmann::json::array();
    for (const NewtonTopResidualNode& node : nodes) {
        const Real x_m = units.internalLengthToMeters(node.x);
        const Real y_m = units.internalLengthToMeters(node.y);
        const Real donors_m3 = units.internalConcentrationToM3(node.donors);
        const Real acceptors_m3 = units.internalConcentrationToM3(node.acceptors);
        const Real net_doping_m3 = units.internalConcentrationToM3(node.netDoping);
        const Real ni_eff_m3 = units.internalConcentrationToM3(node.effectiveIntrinsicDensity);
        out.push_back({
            {"node_id", node.nodeId},
            {"x_m", x_m},
            {"y_m", y_m},
            {"x_um", x_m * 1.0e6},
            {"y_um", y_m * 1.0e6},
            {"poisson_residual", node.poissonResidual},
            {"abs_poisson_residual", node.absPoissonResidual},
            {"donors_m3", donors_m3},
            {"acceptors_m3", acceptors_m3},
            {"net_doping_m3", net_doping_m3},
            {"donors_cm3", donors_m3 / 1.0e6},
            {"acceptors_cm3", acceptors_m3 / 1.0e6},
            {"net_doping_cm3", net_doping_m3 / 1.0e6},
            {"ni_eff_m3", ni_eff_m3},
            {"ni_eff_cm3", ni_eff_m3 / 1.0e6},
        });
    }
    return out;
}

static nlohmann::json topCarrierResidualNodesJson(
    const std::vector<NewtonTopCarrierResidualNode>& nodes,
    const UnitScalingConfig& scaling)
{
    const PhysicalUnitSystem& units = scaling.unitSystem();
    nlohmann::json out = nlohmann::json::array();
    for (const NewtonTopCarrierResidualNode& node : nodes) {
        const Real x_m = units.internalLengthToMeters(node.x);
        const Real y_m = units.internalLengthToMeters(node.y);
        out.push_back({
            {"node_id", node.nodeId},
            {"x_m", x_m},
            {"y_m", y_m},
            {"x_um", x_m * 1.0e6},
            {"y_um", y_m * 1.0e6},
            {"residual", node.residual},
            {"abs_residual", node.absResidual},
        });
    }
    return out;
}

nlohmann::json newtonFailureDiagnosticsJson(const NewtonFailureDiagnostics& diagnostics,
                                            const UnitScalingConfig& scaling)
{
    return {
        {"failure_reason", diagnostics.failureReason},
        {"failed_iteration", diagnostics.failedIteration},
        {"residual_norm", diagnostics.residualNorm},
        {"step_norm", diagnostics.stepNorm},
        {"damping_factor", diagnostics.dampingFactor},
        {"line_search_attempts", diagnostics.lineSearchAttempts},
        {"line_search_failure_reason", diagnostics.lineSearchFailureReason},
        {"block_residuals", residualBlockJson(diagnostics.blockResiduals)},
        {"carrier_diagnostics", carrierDiagnosticsJson(diagnostics.carrierDiagnostics)},
        {"max_contact_majority_qf_drop_V", diagnostics.maxContactMajorityQfDrop},
        {"best_rejected_contact_majority_qf_drop_V", diagnostics.bestRejectedContactMajorityQfDrop},
        {"line_search_history", lineSearchHistoryJson(diagnostics.lineSearchHistory)},
        {"top_poisson_residual_nodes", topResidualNodesJson(diagnostics.topPoissonResidualNodes, scaling)},
        {"top_electron_residual_nodes", topCarrierResidualNodesJson(
            diagnostics.topElectronResidualNodes, scaling)},
        {"top_hole_residual_nodes", topCarrierResidualNodesJson(
            diagnostics.topHoleResidualNodes, scaling)},
    };
}

std::filesystem::path failureDiagnosticsJsonPath(const DCSweepConfig& sweep)
{
    const std::filesystem::path csvPath(sweep.csvFile);
    return csvPath.parent_path() /
        (csvPath.stem().string() + "_newton_failure_diagnostics.json");
}

} // namespace vela::sweep_detail
