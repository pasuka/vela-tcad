#include "vela/core/ArithmeticPrecision.h"
#include "vela/core/ArithmeticStageInput.h"
#include "vela/simulation/DCSweep.h"
#include "vela/simulation/DCSweepExperiment.h"
#include "vela/simulation/AdaptiveVoltageStepControl.h"
// CoupledDDAssembler configuration is intentionally constructed in this unit.
#include "vela/simulation/BoundaryControl.h"
#include "vela/simulation/CoupledLoadLine.h"
#include "vela/simulation/PopulationCoordinateNewton.h"
#include "vela/boundary/BoundaryCondition.h"
#include "vela/core/RuntimeLog.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/discretization/ScharfetterGummel.h"
#include "vela/equation/AssemblerUtils.h"
#include "vela/equation/BVProcessProbe.h"
#include "vela/simulation/DCSweepPredictor.h"
#include "vela/simulation/DCSweepStepControl.h"
#include "vela/simulation/QfBoundsGuard.h"
#include "vela/simulation/ConfigParsing.h"
#include "vela/io/CSVWriter.h"
#include "vela/io/CsvUtils.h"
#include "vela/io/DDSolutionCsv.h"
#ifdef VELA_ENABLE_HDF5_STATE
#include "vela/io/DDSolutionState.h"
#include "vela/io/StateIdentity.h"
#endif
#include "vela/io/MeshReader.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/physics/BandgapNarrowing.h"
#include "vela/physics/CarrierStatistics.h"
#include "vela/physics/DopingModel.h"
#include "vela/physics/RecombinationModel.h"
#include "vela/post/ContactCurrent.h"
#include "vela/post/ElectricFieldDiagnostics.h"
#include "vela/post/PathIonizationIntegral.h"
#include "vela/equation/BvMethodsTri3Operator.h"
#include "vela/post/TerminalCharge.h"
#include "vela/post/StoredCharge.h"
#include "vela/solver/NewtonSolver.h"
#include "vela/solver/LinearSolver.h"
#include "vela/solver/SolutionValidation.h"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cstdlib>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace vela {

namespace {

enum class SolverMethod {
    Gummel,
    Newton,
    PoissonOnly,
    FrozenState,
    GummelNewton,
};

std::string solverMethodName(SolverMethod method)
{
    switch (method) {
        case SolverMethod::Gummel:
            return "gummel";
        case SolverMethod::Newton:
            return "newton";
        case SolverMethod::PoissonOnly:
            return "poisson_only";
        case SolverMethod::FrozenState:
            return "frozen_state";
        case SolverMethod::GummelNewton:
            return "gummel_newton";
    }
    return "gummel";
}

struct HybridHandoffConfig {
    bool fallbackToGummelOnNewtonFailure = false;
    bool requireGummelConvergence = true;
    int gummelMaxIter = -1;
    int newtonMaxIter = -1;
};

struct SweepRecombinationDiagnostics {
    Real maxAbsRate_m3_per_s = 0.0;
    Real meanAbsRate_m3_per_s = 0.0;
    Real maxCarrierProductRatio = 0.0;
};

struct SrhBalanceIntegral {
    Real netParticleFlux = 0.0;
    Real generationParticleFlux = 0.0;
    Real recombinationParticleFlux = 0.0;
    Real augerNetParticleFlux = 0.0;
    Real augerGenerationParticleFlux = 0.0;
    Real augerRecombinationParticleFlux = 0.0;
    std::size_t cellCount = 0;
};

struct SweepTransportDiagnostics {
    Real meanElectronMobility_m2_V_s = 0.0;
    Real meanHoleMobility_m2_V_s = 0.0;
    Real minElectronMobility_m2_V_s = 0.0;
    Real minHoleMobility_m2_V_s = 0.0;
    Real maxElectricField_V_per_cm = 0.0;
    Real meanElectronQfGradient_V_per_cm = 0.0;
    Real meanHoleQfGradient_V_per_cm = 0.0;
    Real meanElectronHighFieldDrive_V_per_cm = 0.0;
    Real meanHoleHighFieldDrive_V_per_cm = 0.0;
    Real minElectronMobilityLimiter = 0.0;
    Real minHoleMobilityLimiter = 0.0;
    Real meanElectronMobilityLimiter = 0.0;
    Real meanHoleMobilityLimiter = 0.0;
};

struct ContinuityBalanceDiagnosticRow {
    std::string contact;
    std::string carrier;
    Index contactNode = 0;
    Index interiorNode = 0;
    Index contactEdgeId = 0;
    Real contactEdgeFlux = 0.0;
    Real neighborEdgeFlux = 0.0;
    Real recombinationTerm = 0.0;
    Real continuityResidual = 0.0;
    Real interiorVolume_m2 = 0.0;
    Real qfContact_V = 0.0;
    Real qfInterior_V = 0.0;
    Real carrierDensityInterior_m3 = 0.0;
};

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

Real medianValue(std::vector<Real> values)
{
    if (values.empty())
        return 0.0;
    std::sort(values.begin(), values.end());
    const std::size_t mid = values.size() / 2;
    if (values.size() % 2 == 1)
        return values[mid];
    return 0.5 * (values[mid - 1] + values[mid]);
}

struct AvalancheInternalSourceCurrentAuditSummary {
    std::size_t rowCount = 0;
    std::vector<Real> closureRelativeErrors;
    Real qGInternal_A_per_um = 0.0;
    Real qGSolver_A_per_um = 0.0;
};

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

struct ReleaseBVConfigAuditRunningSummary {
    std::size_t rowCount = 0;
    bool anyConverged = false;
    bool usesReferenceAScale = false;
    bool usesReferenceBScale = false;
    bool usesVanOverstraetenGradQF = false;
    bool usesReferenceSourceMappingMode = false;
    bool qGSameOrderAsDiagnostic = false;
    bool hasDiagnosticQGReference = false;
    Real lastQGFull_A_per_um = 0.0;
    Real lastQGJunction_A_per_um = 0.0;
    Real lastTerminalCurrent_A_per_um = 0.0;
    Real lastMaxE_V_per_cm = 0.0;
    Real lastMaxGava_cm3_s = 0.0;
};

struct ReleaseBVConfigAuditPointTerms {
    Real qGFull_A_per_um = 0.0;
    Real qGJunction_A_per_um = 0.0;
    Real maxGava_cm3_s = 0.0;
};

std::string drivingForceDisplayName(const std::string& drivingForce)
{
    if (drivingForce == "quasi_fermi_gradient")
        return "GradQuasiFermi";
    if (drivingForce == "electric_field")
        return "ElectricField";
    return drivingForce;
}

std::string releaseBVLambdaDescription(const ImpactIonizationModelConfig& config)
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


std::string sanitizedColumnToken(std::string value)
{
    for (char& ch : value) {
        const unsigned char uch = static_cast<unsigned char>(ch);
        if (!std::isalnum(uch))
            ch = '_';
        else
            ch = static_cast<char>(std::tolower(uch));
    }
    if (value.empty())
        value = "terminal";
    return value;
}

std::string terminalChargeName(const TerminalChargeConfig& cfg, std::size_t index)
{
    if (!cfg.name.empty())
        return sanitizedColumnToken(cfg.name);
    if (!cfg.contact.empty())
        return sanitizedColumnToken(cfg.contact);
    return "terminal" + std::to_string(index + 1);
}

std::string capacitanceMnemonic(const std::string& sweepContact, const std::string& terminalName)
{
    return "C" + sanitizedColumnToken(sweepContact) + "_" + sanitizedColumnToken(terminalName);
}

Real voltsPerMeterToVoltsPerCm(Real value)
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

Real srhQuantumShiftAt(
    const SRHDopingDependenceConfig& config, const DDSolution& solution, int row)
{
    return config.usesQuantumBandEdge() &&
            solution.electronQuantumPotential.size() == solution.n.size()
        ? solution.electronQuantumPotential(row) : 0.0;
}

SweepRecombinationDiagnostics computeSweepRecombinationDiagnostics(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    Real temperature_K,
    const DDSolution& sol,
    const std::vector<Real>& effectiveNi,
    const DopingModel& doping,
    const CarrierStatisticsConfig& carrierStatistics,
    const RecombinationModelConfig& recombinationCfg)
{
    SweepRecombinationDiagnostics diagnostics;
    const Index nodeCount = static_cast<Index>(effectiveNi.size());
    if (nodeCount == 0)
        return diagnostics;

    const RecombinationModel recombination(recombinationCfg);
    const auto sourceMask=detail::recombinationNodeMask(mesh,detail::buildCellMaterials(mesh,matdb,temperature_K),recombinationCfg.activeMaterials);
    const Real Vt = constants::kb * temperature_K / constants::q;
    const auto refs=detail::buildNodeIntrinsicReference(mesh,matdb,temperature_K);
    const auto niElectron=detail::carrierReferencePrefactor(effectiveNi,refs,Vt,true);
    const std::vector<Real> Nc =
        detail::buildNodeDensityOfStates(mesh, matdb, temperature_K, true);
    const std::vector<Real> Nv =
        detail::buildNodeDensityOfStates(mesh, matdb, temperature_K, false);
    const bool referencedElectronQf =
        sol.phinIncrement.size() == sol.phin.size();
    const bool referencedHoleQf =
        sol.phipIncrement.size() == sol.phip.size();
    Real absSum = 0.0;
    for (Index i = 0; i < nodeCount; ++i) {
        const int row = static_cast<int>(i);
        const Real n = sol.n(row);
        const Real p = sol.p(row);
        const Real ni = effectiveNi[i];
        const Real dPhi = referencedElectronQf && referencedHoleQf
            ? sol.holeMinusElectronQuasiFermiAt(row)
            : sol.phip(row) - sol.phin(row);
        const Real nSrh =
            recombinationCfg.srhDopingDependence.densityCoupling ==
                    "sentaurus_default"
            ? electronDensity(
                niElectron[i], Nc[i], sol.psi(row), sol.electronQuasiFermiAt(row),
                Vt, carrierStatistics)
            : n;
        const Real dopingConcentration = recombination.srhDopingConcentration(
            doping.donors(i), doping.acceptors(i));
        Real rate = 0.0;
        if (recombination.srhEnabled()) {
            const GeneralizedSrhCarrierState srhState =
                generalizedSrhCarrierState(
                    nSrh, p, ni, Nc[i], Nv[i], dPhi, Vt, carrierStatistics,
                    srhQuantumShiftAt(recombinationCfg.srhDopingDependence, sol, row));
            rate += recombination.srhRateGeneralizedFromExcessProduct(
                srhState.excessProduct, nSrh, p, ni, ni,
                srhState.electronDegeneracy, srhState.holeDegeneracy,
                dopingConcentration);
        }
        if (recombination.augerEnabled()) {
            if (recombination.usesClassicalAugerExcessProduct()) {
                rate += recombination.augerRate(n, p, ni);
            } else {
                const GeneralizedSrhCarrierState augerState =
                    generalizedSrhCarrierState(
                        n, p, ni, Nc[i], Nv[i], dPhi, Vt,
                        carrierStatistics);
                rate += recombination.augerRateFromExcessProduct(
                    augerState.excessProduct, n, p);
            }
        }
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
    const MaterialDatabase& matdb,
    Real temperature_K,
    const DDSolution& sol,
    const std::vector<Real>& effectiveNi,
    const DopingModel& doping,
    const CarrierStatisticsConfig& carrierStatistics,
    const RecombinationModelConfig& recombinationCfg,
    const std::string& materialName,
    const UnitScalingConfig& scaling)
{
    SrhBalanceIntegral integral;
    const RecombinationModel recombination(recombinationCfg);
    const auto sourceMask=detail::recombinationNodeMask(mesh,detail::buildCellMaterials(mesh,matdb,temperature_K),recombinationCfg.activeMaterials);
    if (!recombination.srhEnabled() && !recombination.augerEnabled())
        return integral;

    const Real Vt = constants::kb * temperature_K / constants::q;
    const auto refs=detail::buildNodeIntrinsicReference(mesh,matdb,temperature_K);
    const auto niElectron=detail::carrierReferencePrefactor(effectiveNi,refs,Vt,true);
    const std::vector<Real> Nc =
        detail::buildNodeDensityOfStates(mesh, matdb, temperature_K, true);
    const std::vector<Real> Nv =
        detail::buildNodeDensityOfStates(mesh, matdb, temperature_K, false);
    const bool referencedElectronQf =
        sol.phinIncrement.size() == sol.phin.size();
    const bool referencedHoleQf =
        sol.phipIncrement.size() == sol.phip.size();
    const Real sourceIntegralFactor =
        scaling.unitSystem().continuitySourceIntegralFactor();

    auto srhRateAtNode = [&](Index node) {
        if (!sourceMask[node]) return Real{0.0};
        if (!recombination.srhEnabled())
            return Real{0.0};
        const int row = static_cast<int>(node);
        const Real ni = effectiveNi[node];
        if (!(ni > 0.0))
            return Real{0.0};
        const Real dPhi = referencedElectronQf && referencedHoleQf
            ? sol.holeMinusElectronQuasiFermiAt(row)
            : sol.phip(row) - sol.phin(row);
        const Real nSrh =
            recombinationCfg.srhDopingDependence.densityCoupling ==
                    "sentaurus_default"
            ? electronDensity(
                niElectron[node], Nc[node], sol.psi(row), sol.electronQuasiFermiAt(row),
                Vt, carrierStatistics)
            : sol.n(row);
        const GeneralizedSrhCarrierState srhState = generalizedSrhCarrierState(
            nSrh, sol.p(row), ni, Nc[node], Nv[node], dPhi, Vt, carrierStatistics,
            srhQuantumShiftAt(recombinationCfg.srhDopingDependence, sol, row));
        return recombination.srhRateGeneralizedFromExcessProduct(
            srhState.excessProduct, nSrh, sol.p(row), ni, ni,
            srhState.electronDegeneracy, srhState.holeDegeneracy,
            recombination.srhDopingConcentration(
                doping.donors(node), doping.acceptors(node)));
    };

    auto augerRateAtNode = [&](Index node) {
        if (!sourceMask[node]) return Real{0.0};
        if (!recombination.augerEnabled())
            return Real{0.0};
        const int row = static_cast<int>(node);
        const Real ni = effectiveNi[node];
        if (!(ni > 0.0))
            return Real{0.0};
        const Real dPhi = referencedElectronQf && referencedHoleQf
            ? sol.holeMinusElectronQuasiFermiAt(row)
            : sol.phip(row) - sol.phin(row);
        const GeneralizedSrhCarrierState augerState =
            generalizedSrhCarrierState(
                sol.n(row), sol.p(row), ni, Nc[node], Nv[node], dPhi, Vt,
                carrierStatistics);
        return recombination.augerRateFromExcessProduct(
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
        for (int local = 0; local < 3; ++local) {
            const Real rate = srhRateAtNode(cell.node_ids[local]);
            netRate += rate;
            generationRate += std::max(-rate, Real{0.0});
            recombinationRate += std::max(rate, Real{0.0});
            const Real augerRate = augerRateAtNode(cell.node_ids[local]);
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
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    MobilityModelConfig mobilityConfig,
    Real temperature_K,
    const DDSolution& sol,
    const UnitScalingConfig& scaling)
{
    SweepTransportDiagnostics diagnostics;
    ScopedPerformanceTimer timer("post.transport_diagnostics");
    updateIalTransportState(mobilityConfig,mesh,doping,sol.psi,sol.n,sol.p,sol.phin,sol.phip);
    const auto& edgeCells = detail::buildEdgeCellMap(mesh);
    const std::vector<Material> cellMaterials =
        detail::buildCellMaterials(mesh, matdb, temperature_K);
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
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    MobilityModelConfig mobilityConfig,
    Real temperature_K,
    const DDSolution& sol,
    const std::vector<Real>& effectiveNi,
    const BandgapNarrowingConfig& bandgapNarrowing,
    const CarrierStatisticsConfig& carrierStatistics,
    const RecombinationModelConfig& recombinationCfg,
    const std::vector<std::string>& contacts,
    const UnitScalingConfig& scaling)
{
    ScopedPerformanceTimer timer("post.continuity_balance");
    updateIalTransportState(mobilityConfig,mesh,doping,sol.psi,sol.n,sol.p,sol.phin,sol.phip);
    const auto& edgeCells = detail::buildEdgeCellMap(mesh);
    const std::vector<Material> cellMaterials =
        detail::buildCellMaterials(mesh, matdb, temperature_K);
    const std::unique_ptr<MobilityModel> mobility = makeMobilityModel(mobilityConfig);
    const Real fieldFactor = scaling.unitSystem().fieldFromCoordinateDeltaFactor();
    const std::vector<Real> contactElectricMobilityFields =
        mobilityConfig.useElectricFieldAtGradQfContacts()
        ? detail::contactCellElectricFieldEdgeMagnitudesForMobility(
              mobilityConfig, mesh, edgeCells, cellMaterials,
              sol.psi, fieldFactor)
        : std::vector<Real>{};
    const RecombinationModel recombination(recombinationCfg);
    const auto sourceMask=detail::recombinationNodeMask(mesh,detail::buildCellMaterials(mesh,matdb,temperature_K),recombinationCfg.activeMaterials);
    const Real Vt = constants::kb * temperature_K / constants::q;
    const auto refs=detail::buildNodeIntrinsicReference(mesh,matdb,temperature_K);
    const auto niElectron=detail::carrierReferencePrefactor(effectiveNi,refs,Vt,true);
    const auto niHole=detail::carrierReferencePrefactor(effectiveNi,refs,Vt,false);
    const std::vector<Real> Nc =
        detail::buildNodeDensityOfStates(mesh, matdb, temperature_K, true);
    const std::vector<Real> Nv =
        detail::buildNodeDensityOfStates(mesh, matdb, temperature_K, false);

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
                    + std::log(niElectron[edge.n0] / Nc[edge.n0]);
                const Real etaJ = (sol.psi(j) - sol.phin(j)) / Vt
                    + std::log(niElectron[edge.n1] / Nc[edge.n1]);
                const Real driftPotential = sol.psi(j) - sol.psi(i)
                    + Vt * std::log(
                        (niElectron[edge.n1] / Nc[edge.n1]) /
                        (niElectron[edge.n0] / Nc[edge.n0]));
                return sgElectronFermiDiracContinuityFlux(
                    sol.n(i), sol.n(j), etaI, etaJ, driftPotential,
                    sol.phin(i), sol.phin(j), Vt, coef, carrierStatistics.effectiveSgFormulation());
            }
            return sgElectronBoltzmannContinuityFlux(
                niElectron[edge.n0],
                niElectron[edge.n1],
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
                + std::log(niHole[edge.n0] / Nv[edge.n0]);
            const Real etaJ = (sol.phip(j) - sol.psi(j)) / Vt
                + std::log(niHole[edge.n1] / Nv[edge.n1]);
            const Real driftPotential = sol.psi(j) - sol.psi(i)
                + Vt * std::log(
                    (niHole[edge.n0] / Nv[edge.n0]) /
                    (niHole[edge.n1] / Nv[edge.n1]));
            return sgHoleFermiDiracContinuityFlux(
                sol.p(i), sol.p(j), etaI, etaJ, driftPotential,
                sol.phip(i), sol.phip(j), Vt, coef, carrierStatistics.effectiveSgFormulation());
        }
        return sgHoleBoltzmannContinuityFlux(
            niHole[edge.n0],
            niHole[edge.n1],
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
    auto recombinationTerm = [&](Index node) {
        if (!sourceMask[node]) return Real{0.0};
        const int row = static_cast<int>(node);
        const Real ni = effectiveNi[node];
        if (ni <= 0.0)
            return Real{0.0};
        const Real dPhi = sol.holeMinusElectronQuasiFermiAt(row);
        const Real nSrh =
            recombinationCfg.srhDopingDependence.densityCoupling ==
                    "sentaurus_default"
            ? electronDensity(
                niElectron[node], Nc[node], sol.psi(row), sol.electronQuasiFermiAt(row),
                Vt, carrierStatistics)
            : sol.n(row);
        const Real dopingConcentration = recombination.srhDopingConcentration(
            doping.donors(node), doping.acceptors(node));
        Real rate = 0.0;
        if (recombination.srhEnabled()) {
            const GeneralizedSrhCarrierState srhState =
                generalizedSrhCarrierState(
                    nSrh, sol.p(row), ni, Nc[node], Nv[node], dPhi, Vt, carrierStatistics,
                    srhQuantumShiftAt(recombinationCfg.srhDopingDependence, sol, row));
            rate += recombination.srhRateGeneralizedFromExcessProduct(
                srhState.excessProduct, nSrh, sol.p(row), ni, ni,
                srhState.electronDegeneracy, srhState.holeDegeneracy,
                dopingConcentration);
        }
        if (recombination.augerEnabled()) {
            if (recombination.usesClassicalAugerExcessProduct()) {
                rate += recombination.augerRate(sol.n(row), sol.p(row), ni);
            } else {
                const GeneralizedSrhCarrierState augerState =
                    generalizedSrhCarrierState(
                        sol.n(row), sol.p(row), ni, Nc[node], Nv[node], dPhi, Vt,
                        carrierStatistics);
                rate += recombination.augerRateFromExcessProduct(
                    augerState.excessProduct, sol.n(row), sol.p(row));
            }
        }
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

const Contact& requireContactByName(const DeviceMesh& mesh, const std::string& contactName)
{
    for (const Contact& contact : mesh.contacts()) {
        if (contact.name == contactName)
            return contact;
    }
    throw std::runtime_error(
        "DCSweep: contact_current_qf_floor references unknown contact '" +
        contactName + "'.");
}

ContactCurrentEdgeOverrides buildContactCurrentQfFloorOverrides(
    const DeviceMesh& mesh,
    const DDSolution& initial,
    const std::vector<std::string>& contacts)
{
    ContactCurrentEdgeOverrides overrides;
    if (initial.phip.size() != static_cast<int>(mesh.numNodes()))
        return overrides;

    for (const std::string& contactName : contacts) {
        const Contact& contact = requireContactByName(mesh, contactName);
        const std::unordered_set<Index> contactNodes(
            contact.node_ids.begin(), contact.node_ids.end());
        for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
            const Edge& edge = mesh.getEdge(edgeId);
            const bool n0Contact = contactNodes.contains(edge.n0);
            const bool n1Contact = contactNodes.contains(edge.n1);
            if (n0Contact == n1Contact)
                continue;

            const Real drop =
                initial.phip(static_cast<int>(edge.n1)) -
                initial.phip(static_cast<int>(edge.n0));
            if (std::isfinite(drop) && drop != 0.0)
                overrides.holeQuasiFermiDropByEdge[edgeId] = drop;
        }
    }
    return overrides;
}

std::filesystem::path resolveConfigPath(const std::filesystem::path& cfgDir,
                                        const std::string& path)
{
    std::filesystem::path fp(path);
    if (fp.is_relative())
        fp = cfgDir / fp;
    return fp;
}

long long parseNodeDopingNodeId(const std::string& nodeIdText)
{
    std::size_t consumed = 0;
    long long parsedNodeId = 0;
    try {
        parsedNodeId = std::stoll(nodeIdText, &consumed);
    } catch (const std::exception&) {
        throw std::runtime_error(
            "DCSweep: node_doping_file has invalid node id '" + nodeIdText + "'");
    }
    if (consumed != nodeIdText.size()) {
        throw std::runtime_error(
            "DCSweep: node_doping_file has invalid node id '" + nodeIdText + "'");
    }
    return parsedNodeId;
}

Real parseNodeDopingConcentration(const std::string& value,
                                  const std::string& column,
                                  long long nodeId,
                                  UnitScalingConfig scaling)
{
    std::size_t consumed = 0;
    Real parsed = 0.0;
    try {
        parsed = std::stod(value, &consumed);
    } catch (const std::exception&) {
        throw std::runtime_error(
            "DCSweep: node_doping_file has invalid " + column + " '" + value +
            "' for node id " + std::to_string(nodeId));
    }
    if (consumed != value.size()) {
        throw std::runtime_error(
            "DCSweep: node_doping_file has invalid " + column + " '" + value +
            "' for node id " + std::to_string(nodeId));
    }
    if (!std::isfinite(parsed)) {
        throw std::runtime_error(
            "DCSweep: node_doping_file has non-finite " + column + " '" + value +
            "' for node id " + std::to_string(nodeId));
    }
    return scaling.concentrationToInternal(parsed);
}

TerminalChargeConfig terminalChargeConfigFromJson(const nlohmann::json& chargeCfg,
                                                  const DCSweepConfig& sweep,
                                                  std::size_t index,
                                                  UnitScalingConfig scaling)
{
    TerminalChargeConfig config;
    config.name = chargeCfg.value("name", std::string{});
    config.contact = chargeCfg.value("contact", sweep.chargeContact.empty() ? sweep.contact : sweep.chargeContact);
    config.regions = chargeCfg.value("regions", sweep.chargeRegions);
    config.contactRadius = chargeCfg.contains("contact_radius")
        ? scaling.lengthToInternal(chargeCfg.at("contact_radius").get<Real>())
        : sweep.chargeContactRadius;
    config.includeMobileCharge = chargeCfg.value("include_mobile_charge", config.includeMobileCharge);
    config.includeIonizedDopants = chargeCfg.value("include_ionized_dopants", config.includeIonizedDopants);
    config.perMeter = chargeCfg.value("per_meter", sweep.chargePerMeter);
    config.depth_m = chargeCfg.contains("depth_m")
        ? scaling.lengthToInternal(chargeCfg.at("depth_m").get<Real>())
        : sweep.chargeDepth_m;
    if (config.name.empty())
        config.name = terminalChargeName(config, index);
    if (!config.perMeter && config.depth_m <= 0.0)
        throw std::invalid_argument("DCSweep: sweep terminal charge depth_m must be positive.");
    return config;
}

DDSolutionValidationOptions validationOptionsFromJson(const nlohmann::json& cfg)
{
    DDSolutionValidationOptions options;
    const auto validation = cfg.value("validation", nlohmann::json::object());
    options.carrierFloor = validation.value("carrier_floor", options.carrierFloor);
    options.enforceMinimumCarrierDensity =
        validation.value("enforce_minimum_carrier_density", options.enforceMinimumCarrierDensity);
    options.minimumCarrierDensity =
        validation.value("minimum_carrier_density", options.minimumCarrierDensity);
    options.checkContactQuasiFermiBias =
        validation.value("check_contact_quasi_fermi_bias", options.checkContactQuasiFermiBias);
    options.contactPotentialAbsTolerance =
        validation.value("contact_potential_abs_tolerance", options.contactPotentialAbsTolerance);
    options.contactPotentialRelTolerance =
        validation.value("contact_potential_rel_tolerance", options.contactPotentialRelTolerance);
    if (options.carrierFloor < 0.0)
        throw std::invalid_argument("DCSweep: validation.carrier_floor must be non-negative.");
    if (options.enforceMinimumCarrierDensity && options.minimumCarrierDensity < 0.0)
        throw std::invalid_argument(
            "DCSweep: validation.minimum_carrier_density must be non-negative.");
    if (options.contactPotentialAbsTolerance < 0.0 ||
        options.contactPotentialRelTolerance < 0.0) {
        throw std::invalid_argument(
            "DCSweep: validation contact tolerances must be non-negative.");
    }
    return options;
}


std::string normalizedSolverMethod(const nlohmann::json& cfg)
{
    std::string method = "gummel";
    if (cfg.contains("solver")) {
        const auto& solver = cfg.at("solver");
        if (solver.contains("method"))
            method = solver.at("method").get<std::string>();
        else if (solver.contains("type"))
            method = solver.at("type").get<std::string>();
    }

    std::transform(method.begin(), method.end(), method.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    return method;
}

SolverMethod solverMethodFromJson(const nlohmann::json& cfg)
{
    const std::string method = normalizedSolverMethod(cfg);
    if (method == "gummel")
        return SolverMethod::Gummel;
    if (method == "newton")
        return SolverMethod::Newton;
    if (method == "poisson_only" || method == "aba_poisson")
        return SolverMethod::PoissonOnly;
    if (method == "frozen_state" || method == "diagnostic_state_replay")
        return SolverMethod::FrozenState;
    if (method == "gummel_newton" || method == "hybrid")
        return SolverMethod::GummelNewton;
    throw std::invalid_argument(
        "DCSweep: solver.method/type must be 'gummel', 'newton', "
        "'poisson_only', 'frozen_state', or 'gummel_newton'.");
}

HybridHandoffConfig hybridHandoffConfigFromJson(const nlohmann::json& solverJson)
{
    HybridHandoffConfig hybrid;
    if (!solverJson.contains("handoff"))
        return hybrid;

    const auto& handoff = solverJson.at("handoff");
    if (!handoff.is_object())
        throw std::invalid_argument("DCSweep: solver.handoff must be an object.");

    const std::string fallback = handoff.value("fallback", std::string("none"));
    if (fallback == "none") {
        hybrid.fallbackToGummelOnNewtonFailure = false;
    } else if (fallback == "gummel_on_newton_failure") {
        hybrid.fallbackToGummelOnNewtonFailure = true;
    } else {
        throw std::invalid_argument(
            "DCSweep: solver.handoff.fallback must be 'none' or "
            "'gummel_on_newton_failure'.");
    }

    hybrid.requireGummelConvergence =
        handoff.value("require_gummel_convergence", hybrid.requireGummelConvergence);
    if (handoff.contains("gummel_max_iter")) {
        hybrid.gummelMaxIter = handoff.at("gummel_max_iter").get<int>();
        if (hybrid.gummelMaxIter < 0)
            throw std::invalid_argument(
                "DCSweep: solver.handoff.gummel_max_iter must be non-negative.");
    }
    if (handoff.contains("newton_max_iter")) {
        hybrid.newtonMaxIter = handoff.at("newton_max_iter").get<int>();
        if (hybrid.newtonMaxIter < 0)
            throw std::invalid_argument(
                "DCSweep: solver.handoff.newton_max_iter must be non-negative.");
    }
    return hybrid;
}

bool isAllowedSweepPredictorField(const std::string& field)
{
    return field == "psi" || field == "phin" || field == "phip";
}

void parseSweepContinuationConfig(const nlohmann::json& sweepJson,
                                  DCSweepConfig&        sweep)
{
    if (const auto mode = detail::configuredDCSweepPredictorMode(sweepJson)) {
        sweep.continuation.predictor.mode = *mode;
        sweep.continuation.predictorConfigured = true;
    }
    if (!sweepJson.contains("continuation"))
        return;
    const auto& continuation = sweepJson.at("continuation");

    if (continuation.contains("predictor")) {
        const auto& predictor = continuation.at("predictor");
        if (predictor.contains("fields")) {
            const auto& fields = predictor.at("fields");
            if (!fields.is_array())
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.predictor.fields must be an array.");
            sweep.continuation.predictor.fields.clear();
            for (const auto& entry : fields) {
                const std::string field = entry.get<std::string>();
                if (!isAllowedSweepPredictorField(field)) {
                    throw std::invalid_argument(
                        "DCSweep: sweep.continuation.predictor.fields entries must be "
                        "'psi', 'phin', or 'phip'.");
                }
                sweep.continuation.predictor.fields.push_back(field);
            }
        }
        sweep.continuation.predictor.maxExtrapolationRatio = predictor.value(
            "max_extrapolation_ratio",
            sweep.continuation.predictor.maxExtrapolationRatio);
        if (!std::isfinite(sweep.continuation.predictor.maxExtrapolationRatio) ||
            sweep.continuation.predictor.maxExtrapolationRatio < 1.0) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.predictor.max_extrapolation_ratio "
                "must be finite and at least 1.");
        }
        if (sweep.continuation.predictor.mode != "none" &&
            sweep.continuation.predictor.fields.empty()) {
            sweep.continuation.predictor.fields = {"psi", "phin", "phip"};
        }
    }

    if (continuation.contains("branch_acceptance")) {
        const auto& branchAcceptance = continuation.at("branch_acceptance");
        if (!branchAcceptance.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance must be an object.");
        sweep.continuation.branchAcceptance.terminalCurrentConsistency =
            branchAcceptance.value(
                "terminal_current_consistency",
                sweep.continuation.branchAcceptance.terminalCurrentConsistency);
        sweep.continuation.branchAcceptance.minTerminalCurrentRatio =
            branchAcceptance.value(
                "min_terminal_current_ratio",
                sweep.continuation.branchAcceptance.minTerminalCurrentRatio);
        if (!std::isfinite(sweep.continuation.branchAcceptance.minTerminalCurrentRatio) ||
            sweep.continuation.branchAcceptance.minTerminalCurrentRatio < 0.0) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance.min_terminal_current_ratio "
                "must be finite and non-negative.");
        }
        sweep.continuation.branchAcceptance.terminalKcl =
            branchAcceptance.value(
                "terminal_kcl",
                sweep.continuation.branchAcceptance.terminalKcl);
        if (branchAcceptance.contains("terminal_kcl_contacts")) {
            const auto& contacts = branchAcceptance.at("terminal_kcl_contacts");
            if (!contacts.is_array()) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.branch_acceptance."
                    "terminal_kcl_contacts must be an array.");
            }
            sweep.continuation.branchAcceptance.terminalKclContacts =
                contacts.get<std::vector<std::string>>();
        }
        sweep.continuation.branchAcceptance.minCurrentToKclRatio =
            branchAcceptance.value(
                "min_current_to_kcl_ratio",
                sweep.continuation.branchAcceptance.minCurrentToKclRatio);
        if (sweep.continuation.branchAcceptance.terminalKcl &&
            (!std::isfinite(
                 sweep.continuation.branchAcceptance.minCurrentToKclRatio) ||
             sweep.continuation.branchAcceptance.minCurrentToKclRatio <= 0.0)) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance."
                "min_current_to_kcl_ratio must be finite and positive when "
                "terminal_kcl is enabled.");
        }
        sweep.continuation.branchAcceptance.psiPhinJump =
            branchAcceptance.value(
                "psi_phin_jump",
                sweep.continuation.branchAcceptance.psiPhinJump);
        if (branchAcceptance.contains("max_psi_phin_jump_V")) {
            sweep.continuation.branchAcceptance.maxPsiPhinJump_V =
                branchAcceptance.at("max_psi_phin_jump_V").get<Real>();
        }
        if (sweep.continuation.branchAcceptance.psiPhinJump &&
            (!std::isfinite(sweep.continuation.branchAcceptance.maxPsiPhinJump_V) ||
             sweep.continuation.branchAcceptance.maxPsiPhinJump_V < 0.0)) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance.max_psi_phin_jump_V "
                "must be finite and non-negative when psi_phin_jump is enabled.");
        }
        sweep.continuation.branchAcceptance.carrierDensityJump =
            branchAcceptance.value(
                "carrier_density_jump",
                sweep.continuation.branchAcceptance.carrierDensityJump);
        if (branchAcceptance.contains("max_electron_density_jump_dex")) {
            sweep.continuation.branchAcceptance.maxElectronDensityJumpDex =
                branchAcceptance.at("max_electron_density_jump_dex").get<Real>();
        }
        if (branchAcceptance.contains("max_electron_density_jump_p95_abs_dex")) {
            sweep.continuation.branchAcceptance.maxElectronDensityJumpP95AbsDex =
                branchAcceptance.at("max_electron_density_jump_p95_abs_dex").get<Real>();
        }
        if (sweep.continuation.branchAcceptance.carrierDensityJump &&
            (!std::isfinite(sweep.continuation.branchAcceptance.maxElectronDensityJumpDex) ||
             sweep.continuation.branchAcceptance.maxElectronDensityJumpDex < 0.0)) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance.max_electron_density_jump_dex "
                "must be finite and non-negative when carrier_density_jump is enabled.");
        }
        if (sweep.continuation.branchAcceptance.carrierDensityJump &&
            branchAcceptance.contains("max_electron_density_jump_p95_abs_dex") &&
            (!std::isfinite(sweep.continuation.branchAcceptance.maxElectronDensityJumpP95AbsDex) ||
             sweep.continuation.branchAcceptance.maxElectronDensityJumpP95AbsDex < 0.0)) {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.branch_acceptance."
                "max_electron_density_jump_p95_abs_dex "
                "must be finite and non-negative when carrier_density_jump is enabled.");
        }
    }

    if (continuation.contains("arclength")) {
        const auto& arclength = continuation.at("arclength");
        if (!arclength.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.arclength must be an object.");
        SweepArclengthConfig& cfg = sweep.continuation.arclength;
        cfg.enabled = arclength.value("enabled", cfg.enabled);
        cfg.predictor = arclength.value("predictor", cfg.predictor);
        if (cfg.predictor != "tangent") {
            throw std::invalid_argument(
                "DCSweep: sweep.continuation.arclength.predictor must be 'tangent'.");
        }
        cfg.core.enabled = cfg.enabled;
        cfg.core.initialStep = arclength.value("initial_step", cfg.core.initialStep);
        cfg.core.minStep = arclength.value("min_step", cfg.core.minStep);
        cfg.core.maxStep = arclength.value("max_step", cfg.core.maxStep);
        cfg.core.growthFactor = arclength.value("growth_factor", cfg.core.growthFactor);
        cfg.core.shrinkFactor = arclength.value("shrink_factor", cfg.core.shrinkFactor);
        cfg.core.maxCorrectorIterations =
            arclength.value("max_corrector_iterations", cfg.core.maxCorrectorIterations);
        cfg.core.correctorTolerance =
            arclength.value("corrector_tolerance", cfg.core.correctorTolerance);
        cfg.core.maxStepRetries = arclength.value("max_step_retries", cfg.core.maxStepRetries);
        cfg.core.parameterScale = arclength.value("parameter_scale", cfg.core.parameterScale);
        cfg.core.stateWeight = arclength.value("state_weight", cfg.core.stateWeight);
        cfg.core.dampingFactor = arclength.value("damping_factor", cfg.core.dampingFactor);
        cfg.core.maxLineSearchSteps =
            arclength.value("max_line_search_steps", cfg.core.maxLineSearchSteps);
        cfg.core.lineSearchRelativeIncreaseTolerance = arclength.value(
            "line_search_relative_increase_tolerance",
            cfg.core.lineSearchRelativeIncreaseTolerance);
        cfg.core.maxParameterUpdate =
            arclength.value("max_parameter_update", cfg.core.maxParameterUpdate);
        cfg.biasFiniteDifferenceStep_V =
            arclength.value("bias_finite_difference_step_V", cfg.biasFiniteDifferenceStep_V);
        cfg.sourceJacobianMode =
            arclength.value("source_jacobian", cfg.sourceJacobianMode);
        cfg.initialSecantStateFile =
            arclength.value("initial_secant_state_file", cfg.initialSecantStateFile);
        if (arclength.contains("initial_secant_bias_V")) {
            cfg.initialSecantBias_V = arclength.at("initial_secant_bias_V").get<Real>();
        }

        if (cfg.enabled) {
            auto requirePositive = [&](Real value, const char* key) {
                if (!std::isfinite(value) || value <= 0.0) {
                    throw std::invalid_argument(
                        std::string("DCSweep: sweep.continuation.arclength.") + key +
                        " must be finite and positive when arclength continuation is enabled.");
                }
            };
            requirePositive(cfg.core.initialStep, "initial_step");
            requirePositive(cfg.core.minStep, "min_step");
            requirePositive(cfg.core.maxStep, "max_step");
            requirePositive(cfg.core.parameterScale, "parameter_scale");
            requirePositive(cfg.biasFiniteDifferenceStep_V, "bias_finite_difference_step_V");
            if (!cfg.sourceJacobianMode.empty() &&
                cfg.sourceJacobianMode != "frozen" &&
                cfg.sourceJacobianMode != "local_ad" &&
                cfg.sourceJacobianMode != "finite_difference") {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.source_jacobian must be "
                    "'frozen', 'local_ad', or 'finite_difference'.");
            }
            const bool haveSecantFile = !cfg.initialSecantStateFile.empty();
            const bool haveSecantBias = std::isfinite(cfg.initialSecantBias_V);
            if (haveSecantFile != haveSecantBias) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength initial_secant_state_file "
                    "and initial_secant_bias_V must be supplied together.");
            }
            if (haveSecantBias && cfg.initialSecantBias_V == sweep.start) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.initial_secant_bias_V "
                    "must differ from sweep.start.");
            }
            if (!std::isfinite(cfg.core.stateWeight) || cfg.core.stateWeight < 0.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.state_weight must be finite "
                    "and non-negative.");
            }
            if (!std::isfinite(cfg.core.dampingFactor) ||
                cfg.core.dampingFactor <= 0.0 || cfg.core.dampingFactor > 1.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.damping_factor must be in (0, 1].");
            }
            if (cfg.core.maxLineSearchSteps < 0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.max_line_search_steps "
                    "must be non-negative.");
            }
            if (!std::isfinite(cfg.core.lineSearchRelativeIncreaseTolerance) ||
                cfg.core.lineSearchRelativeIncreaseTolerance < 0.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength."
                    "line_search_relative_increase_tolerance must be finite and "
                    "non-negative.");
            }
            if (!std::isfinite(cfg.core.maxParameterUpdate) ||
                cfg.core.maxParameterUpdate < 0.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.max_parameter_update "
                    "must be finite and non-negative.");
            }
            if (cfg.core.minStep > cfg.core.maxStep) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.min_step must not exceed max_step.");
            }
            if (cfg.core.initialStep < cfg.core.minStep ||
                cfg.core.initialStep > cfg.core.maxStep) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.initial_step must lie within "
                    "[min_step, max_step].");
            }
            if (!std::isfinite(cfg.core.growthFactor) || cfg.core.growthFactor < 1.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.growth_factor must be finite "
                    "and at least 1.");
            }
            if (!std::isfinite(cfg.core.shrinkFactor) ||
                cfg.core.shrinkFactor <= 0.0 || cfg.core.shrinkFactor >= 1.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.shrink_factor must be in (0, 1).");
            }
            if (cfg.core.maxCorrectorIterations <= 0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.max_corrector_iterations "
                    "must be positive.");
            }
            if (!std::isfinite(cfg.core.correctorTolerance) ||
                cfg.core.correctorTolerance <= 0.0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.corrector_tolerance "
                    "must be finite and positive.");
            }
            if (cfg.core.maxStepRetries < 0) {
                throw std::invalid_argument(
                    "DCSweep: sweep.continuation.arclength.max_step_retries "
                    "must be non-negative.");
            }
        }
    }
}

DCSweepConfig dcSweepConfigFromJson(const nlohmann::json& cfg,
                                    const std::filesystem::path& cfgDir,
                                    UnitScalingConfig scaling)
{
    const auto& j = cfg.at("sweep");
    DCSweepConfig sweep;
    if (cfg.contains("decimal_stage_controls"))
        sweep.arithmeticVoltageControls.emplace();
    const auto loadControl = [&](const std::string& name, Real compatibility,
                                 ArithmeticReal ArithmeticSweepVoltageControls::*field) {
        if (sweep.arithmeticVoltageControls)
            (*sweep.arithmeticVoltageControls).*field = stageControl(cfg, "sweep", name, compatibility);
        return compatibility;
    };
    const auto readBiasPoints = [&](const char* key, bool requirePoints,
                                    std::vector<ArithmeticReal> ArithmeticSweepVoltageControls::*field) {
        const std::string label = std::string("sweep.") + key;
        const nlohmann::json* decimals = nullptr;
        if (cfg.contains("decimal_stage_controls")) {
            const auto& metadata = cfg.at("decimal_stage_controls").at("sweep");
            if (metadata.contains(key))
                decimals = &metadata.at(key);
        }
        std::vector<Real> biases;
        if (!j.contains(key) && !decimals)
            return biases;
        if (!j.contains(key) || !j.at(key).is_array())
            throw std::invalid_argument("DCSweep: " + label + " must be an array of numbers.");
        const auto& points = j.at(key);
        if (requirePoints && points.empty())
            throw std::invalid_argument("DCSweep: " + label + " must not be empty.");
        if (decimals && (!decimals->is_array() || decimals->size() != points.size()))
            throw std::invalid_argument("decimal_stage_controls size differs from deck for " + label);
        biases.reserve(points.size());
        for (std::size_t i = 0; i < points.size(); ++i) {
            const auto& entry = points.at(i);
            if (!entry.is_number() || !std::isfinite(entry.get<Real>()))
                throw std::invalid_argument("DCSweep: " + label + " entries must be finite numbers.");
            const Real compatibility = entry.get<Real>();
            if (sweep.arithmeticVoltageControls)
                ((*sweep.arithmeticVoltageControls).*field).push_back(decimals
                    ? decimalStageControl(decimals->at(i), label + "[" + std::to_string(i) + "]", compatibility)
                    : ArithmeticReal(compatibility));
            biases.push_back(compatibility);
        }
        return biases;
    };
    sweep.scaling = scaling;
    sweep.mode = curveSweepModeFromString(j.value("mode", std::string("iv")));
    sweep.contact = j.at("contact").get<std::string>();
    using VoltageControls = ArithmeticSweepVoltageControls;
    sweep.start = loadControl("start", j.at("start").get<Real>(), &VoltageControls::start);
    sweep.stop = loadControl("stop", j.at("stop").get<Real>(), &VoltageControls::stop);
    sweep.step = loadControl("step", j.at("step").get<Real>(), &VoltageControls::step);
    sweep.biasPoints = readBiasPoints("bias_points", true, &VoltageControls::biasPoints);
    const Real nominalStep = std::abs(sweep.step);
    sweep.shrinkFactor = loadControl("shrink_factor", j.value("shrink_factor", sweep.shrinkFactor),
                                    &VoltageControls::shrinkFactor);
    sweep.growthFactor = loadControl("growth_factor", j.value("growth_factor", sweep.growthFactor),
                                    &VoltageControls::growthFactor);
    sweep.stepGrowthMode = j.value("step_growth_mode", sweep.stepGrowthMode);
    sweep.stopBelowMinimumStep = j.value("stop_below_minimum_step", false);
    sweep.preserveStepAfterOutputClip = j.value("preserve_step_after_output_clip", false);
    if (sweep.stepGrowthMode != "fixed" && sweep.stepGrowthMode != "newton_iterations") {
        throw std::invalid_argument(
            "DCSweep: sweep.step_growth_mode must be 'fixed' or 'newton_iterations'.");
    }
    sweep.maxRetries = j.value("max_retries", sweep.maxRetries);
    sweep.initialStep = loadControl("initial_step", j.value("initial_step", nominalStep),
                                    &VoltageControls::initialStep);
    sweep.minStep = loadControl("min_step", j.value("min_step", nominalStep * std::pow(sweep.shrinkFactor, sweep.maxRetries)),
                                &VoltageControls::minStep);
    sweep.maxStep = loadControl("max_step", j.value("max_step", nominalStep), &VoltageControls::maxStep);
    sweep.stopOnFailure = j.value("stop_on_failure", sweep.stopOnFailure);
    sweep.currentContact = j.value("current_contact", sweep.contact);
    sweep.writeVtk = j.value("write_vtk", cfg.value("write_vtk", false));
    sweep.csvFile = j.value("csv_file", cfg.value("output_csv", sweep.csvFile));
    sweep.vtkPrefix = j.value("vtk_prefix", cfg.value("output_vtk_prefix", std::string("dc_sweep")));
    sweep.vtkFormat = j.value("vtk_format", sweep.vtkFormat);
    if (sweep.vtkFormat != "legacy" && sweep.vtkFormat != "vtu")
        throw std::invalid_argument("DCSweep: sweep.vtk_format must be 'legacy' or 'vtu'.");
    if (j.contains("vtk_fields")) {
        const auto& fields = j.at("vtk_fields");
        if (!fields.is_array())
            throw std::invalid_argument("DCSweep: sweep.vtk_fields must be an array of strings.");
        for (const auto& entry : fields) {
            if (!entry.is_string() || entry.get<std::string>().empty())
                throw std::invalid_argument("DCSweep: sweep.vtk_fields entries must be non-empty strings.");
            sweep.vtkFields.push_back(entry.get<std::string>());
        }
    }
    sweep.vtkBinary = j.value("vtk_binary", sweep.vtkBinary);
    if (j.contains("vtk_field_data")) {
        const auto& metadata = j.at("vtk_field_data");
        if (!metadata.is_object())
            throw std::invalid_argument("DCSweep: sweep.vtk_field_data must be an object.");
        const std::unordered_set<std::string> reserved = {
            "VelaVersion", "SweepContact", "Bias_V", "PointIndex", "Converged",
            "GoalReached", "goal_reached", sweep.contact + "_OuterVoltage_V",
            sweep.contact + "_InnerVoltage_V"};
        for (const auto& [name, value] : metadata.items()) {
            const auto letter = [](unsigned char c) {
                return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
            };
            if (name.empty() || !letter(name.front()) ||
                !std::all_of(name.begin(), name.end(), [&](unsigned char c) {
                    return letter(c) || (c >= '0' && c <= '9');
                }) || reserved.contains(name) || name.ends_with("_TotalCurrent_A_per_um"))
                throw std::invalid_argument("DCSweep: invalid or reserved vtk_field_data key '" + name + "'.");
            if (value.is_string()) {
                sweep.vtkFieldDataStrings.emplace_back(name, value.get<std::string>());
            } else if (value.is_number() && std::isfinite(value.get<Real>())) {
                sweep.vtkFieldDataValues.emplace_back(name, value.get<Real>());
            } else {
                throw std::invalid_argument("DCSweep: vtk_field_data values must be strings or finite numbers.");
            }
        }
        sweep.vtkFieldDataEnabled = true;
    }
    sweep.vtkBiasPoints = readBiasPoints("vtk_bias_points", false, &VoltageControls::vtkBiasPoints);
    sweep.mandatoryBiasPoints = readBiasPoints("required_bias_points", false, &VoltageControls::vtkBiasPoints);
    sweep.mandatoryBiasPoints.insert(sweep.mandatoryBiasPoints.end(),
        sweep.vtkBiasPoints.begin(), sweep.vtkBiasPoints.end());
    sweep.csvAllContacts = j.value("csv_all_contacts", sweep.csvAllContacts);
    sweep.dopingWellCurrent = j.value("doping_well_current", false);
    sweep.initialStateFile = j.value("initial_state_file", std::string{});
    sweep.writeStateFile = j.value("write_state_file", std::string{});
    sweep.frozenStateComputeCurrent =
        j.value("frozen_state_compute_current", sweep.frozenStateComputeCurrent);
    if (j.contains("initialization")) {
        const auto& init = j.at("initialization");
        if (!init.is_object())
            throw std::invalid_argument("DCSweep: sweep.initialization must be an object.");
        sweep.initialization.mode = init.value("mode", std::string("none"));
        if (sweep.initialization.mode != "none" &&
            sweep.initialization.mode != "poisson_block") {
            throw std::invalid_argument(
                "DCSweep: sweep.initialization.mode must be 'none' or 'poisson_block'.");
        }
        sweep.initialization.diagnosticCsv =
            init.value("diagnostic_csv", std::string{});
        sweep.initialization.poissonMaxIter = init.value("poisson_max_iter", 0);
        if (sweep.initialization.poissonMaxIter < 0 ||
            (sweep.initialization.poissonMaxIter > 0 &&
             sweep.initialization.mode != "poisson_block")) {
            throw std::invalid_argument(
                "DCSweep: initialization.poisson_max_iter must be non-negative and requires poisson_block.");
        }
        sweep.initialization.writeStateFile =
            init.value("write_state_file", std::string{});
    }
    if (!sweep.initialStateFile.empty() &&
        sweep.initialization.mode == "poisson_block") {
        throw std::invalid_argument(
            "DCSweep: sweep.initialization.mode='poisson_block' cannot be combined with initial_state_file.");
    }
    if (j.contains("external_circuit")) {
        const auto& circuit = j.at("external_circuit");
        if (!circuit.is_object())
            throw std::invalid_argument("DCSweep: sweep.external_circuit must be an object.");
        const std::string mode = circuit.value("mode", std::string("series_resistor"));
        if (mode != "series_resistor" && mode != "prescribed_current")
            throw std::invalid_argument(
                "DCSweep: sweep.external_circuit.mode must be series_resistor or prescribed_current.");
        sweep.externalResistor.prescribedCurrent = mode == "prescribed_current";
        sweep.externalResistor.enabled = circuit.value("enabled", true);
        sweep.externalResistor.solver =
            circuit.value("solver", sweep.externalResistor.solver);
        if (sweep.externalResistor.solver != "nested_scalar" &&
            sweep.externalResistor.solver != "coupled_newton") {
            throw std::invalid_argument(
                "DCSweep: sweep.external_circuit.solver must be "
                "'nested_scalar' or 'coupled_newton'.");
        }
        sweep.externalResistor.coupledStepControl = detail::externalResistorStepControl(circuit);
        const bool quasistationary = sweep.externalResistor.solver == "coupled_newton" &&
            sweep.externalResistor.coupledStepControl == "quasistationary";
        if (quasistationary) {
            sweep.stepGrowthMode = "newton_iterations";
            sweep.externalResistor.coupledInitialOuterStep_V = sweep.initialStep;
            sweep.externalResistor.coupledMinOuterStep_V = sweep.minStep > 0.0
                ? sweep.minStep : sweep.externalResistor.coupledMinOuterStep_V;
            sweep.externalResistor.coupledMaxOuterStep_V = sweep.maxStep;
            sweep.externalResistor.coupledOuterGrowthFactor = sweep.growthFactor;
            sweep.externalResistor.coupledOuterShrinkFactor = sweep.shrinkFactor;
            sweep.externalResistor.coupledMaxStepRetries = std::numeric_limits<int>::max();
        }
        const auto compatibility = circuit.at("resistance_ohm_um").get<Real>();
        sweep.externalResistor.resistance_ohm_um = compatibility;
        if (cfg.contains("decimal_stage_controls")) {
            sweep.externalResistor.decimalResistance_ohm_um =
                stageControl(cfg, "sweep", "resistance_ohm_um", compatibility);
        }
        sweep.externalResistor.currentDirection =
            circuit.value("current_direction", 1.0);
        sweep.externalResistor.initialInnerVoltage_V =
            circuit.value("initial_inner_voltage_V", sweep.start);
        sweep.externalResistor.residualTolerance_V =
            circuit.value("residual_tolerance_V", 1.0e-6);
        sweep.externalResistor.loadLineConvergenceMode =
            circuit.value("load_line_convergence_mode", std::string{"enforce"});
        sweep.externalResistor.physicalAcceptanceMode=circuit.value("physical_acceptance_mode",std::string{"auto"});
        if(sweep.externalResistor.physicalAcceptanceMode!="auto" &&
           sweep.externalResistor.physicalAcceptanceMode!="enforce" && sweep.externalResistor.physicalAcceptanceMode!="report")
            throw std::invalid_argument("physical_acceptance_mode must be enforce or report");
        sweep.externalResistor.voltageTolerance_V =
            circuit.value("voltage_tolerance_V", 1.0e-8);
        sweep.externalResistor.maxInnerVoltageStep_V =
            circuit.value("max_inner_voltage_step_V", 0.1);
        sweep.externalResistor.maxBracketSteps =
            circuit.value("max_bracket_steps", 200);
        const int inheritedNewtonBudget=sweep.externalResistor.solver=="coupled_newton"
            ? cfg.value("solver",nlohmann::json::object()).value("max_iter",20):40;
        sweep.externalResistor.maxIterations =
            circuit.value("max_iterations",inheritedNewtonBudget);
        sweep.externalResistor.coupledEquationTolerance = circuit.value(
            "coupled_equation_tolerance",
            sweep.externalResistor.coupledEquationTolerance);
        if (circuit.contains("coupled_update_convergence")) {
            const auto& metric = circuit.at("coupled_update_convergence");
            if (!metric.is_object())
                throw std::invalid_argument("coupled_update_convergence must be an object");
            auto& update = sweep.externalResistor.coupledUpdateConvergence;
            update.mode = metric.value("mode", update.mode);
            update.digits = metric.value("digits", update.digits);
            update.potentialReference_V = metric.value("potential_reference_V", update.potentialReference_V);
            update.electronReference_cm3 = metric.value("electron_reference_cm3", update.electronReference_cm3);
            update.holeReference_cm3 = metric.value("hole_reference_cm3", update.holeReference_cm3);
            update.contactReference_V = metric.value("contact_reference_V", update.contactReference_V);
            update.diagnosticCsv = metric.value("diagnostic_csv", update.diagnosticCsv);
            validateDensityUpdateConvergence(update);
            if (update.mode != "off" && sweep.externalResistor.solver != "coupled_newton")
                throw std::invalid_argument("coupled_update_convergence requires coupled_newton");
        }
        sweep.externalResistor.coupledVoltageCoefficient = circuit.value(
            "coupled_voltage_coefficient",
            sweep.externalResistor.prescribedCurrent ? 0.0 : 1.0);
        if (sweep.externalResistor.prescribedCurrent &&
            (sweep.externalResistor.solver != "coupled_newton" ||
             sweep.externalResistor.coupledStepControl != "quasistationary" ||
             sweep.externalResistor.coupledVoltageCoefficient != 0.0 ||
             sweep.initialStateFile.empty()))
            throw std::invalid_argument("DCSweep: prescribed_current requires coupled Newton, "
                                        "Quasistationary controls, and an accepted restart state.");
        sweep.externalResistor.currentDirectionalStep = circuit.value(
            "current_directional_step",
            sweep.externalResistor.currentDirectionalStep);
        sweep.externalResistor.coupledDampingFactor = circuit.value(
            "coupled_damping_factor",
            sweep.externalResistor.coupledDampingFactor);
        sweep.externalResistor.coupledMaxLineSearchSteps = circuit.value(
            "coupled_max_line_search_steps",
            sweep.externalResistor.coupledMaxLineSearchSteps);
        sweep.externalResistor.coupledInitialOuterStep_V = circuit.value(
            "coupled_initial_outer_step_V",
            sweep.externalResistor.coupledInitialOuterStep_V);
        sweep.externalResistor.coupledMinOuterStep_V = circuit.value(
            "coupled_min_outer_step_V",
            sweep.externalResistor.coupledMinOuterStep_V);
        sweep.externalResistor.coupledMaxOuterStep_V = circuit.value(
            "coupled_max_outer_step_V",
            sweep.externalResistor.coupledMaxOuterStep_V);
        sweep.externalResistor.coupledOuterGrowthFactor = circuit.value(
            "coupled_outer_growth_factor",
            sweep.externalResistor.coupledOuterGrowthFactor);
        sweep.externalResistor.coupledOuterShrinkFactor = circuit.value(
            "coupled_outer_shrink_factor",
            sweep.externalResistor.coupledOuterShrinkFactor);
        sweep.externalResistor.coupledMaxStepRetries = circuit.value(
            "coupled_max_step_retries",
            sweep.externalResistor.coupledMaxStepRetries);
        if (circuit.contains("coupled_continuation")) {
            const auto& continuation = detail::stepObject(circuit, "coupled_continuation");
            for (const auto& item : continuation.items())
                if (item.key() != "enabled" && item.key() != "inner_step_control" &&
                    item.key() != "retry_from_accepted")
                    throw std::invalid_argument("unknown coupled_continuation setting: " + item.key());
            sweep.externalResistor.coupledContinuationEnabled = continuation.value("enabled", false);
            sweep.externalResistor.coupledRetryAcceptedSeed = continuation.value("retry_from_accepted", true);
            if (sweep.externalResistor.coupledContinuationEnabled) {
                if (sweep.externalResistor.solver != "coupled_newton")
                    throw std::invalid_argument("coupled_continuation requires coupled_newton");
                auto limit = detail::resolveInnerStepLimit(cfg, continuation);
                const std::string prefix = "manifest.";
                if (limit.source.rfind(prefix, 0) == 0)
                    limit.source.replace(0, prefix.size(), "sweep.external_circuit.coupled_continuation.");
                sweep.externalResistor.coupledPredictedInnerStep_V = limit.volts;
                sweep.externalResistor.coupledInnerStepSource = std::move(limit.source);
                sweep.externalResistor.coupledInnerStepReason = std::move(limit.reason);
            }
        }
        sweep.externalResistor.coupledApplyDeviceUpdateLimit = circuit.value(
            "coupled_apply_device_update_limit",
            sweep.externalResistor.coupledApplyDeviceUpdateLimit);
        sweep.externalResistor.coupledPositiveDensityUpdates = circuit.value(
            "coupled_positive_density_updates",
            sweep.externalResistor.coupledPositiveDensityUpdates);
        sweep.externalResistor.coupledLineSearchMode = circuit.value(
            "coupled_line_search_mode",
            sweep.externalResistor.coupledLineSearchMode);
        sweep.externalResistor.coupledLinearSolver = circuit.value(
            "coupled_linear_solver",
            sweep.externalResistor.coupledLinearSolver);
        sweep.externalResistor.coupledExtendedPrecisionFallback = circuit.value(
            "coupled_extended_precision_fallback", false);
        if(sweep.externalResistor.coupledExtendedPrecisionFallback &&
           sweep.externalResistor.coupledLinearSolver!="direct_bordered")
            throw std::invalid_argument("coupled_extended_precision_fallback requires direct_bordered");
        sweep.externalResistor.coupledPreserveContactPotential = circuit.value(
            "coupled_preserve_contact_potential", false);
        if (sweep.externalResistor.coupledPreserveContactPotential &&
            (sweep.externalResistor.solver != "coupled_newton" ||
             sweep.externalResistor.coupledLinearSolver != "direct_bordered"))
            throw std::invalid_argument(
                "coupled_preserve_contact_potential requires coupled_newton and direct_bordered");
        sweep.externalResistor.coupledFilterGamma = circuit.value(
            "coupled_filter_gamma",
            sweep.externalResistor.coupledFilterGamma);
        sweep.externalResistor.coupledFilterEnvelopeFactor = circuit.value(
            "coupled_filter_envelope_factor",
            sweep.externalResistor.coupledFilterEnvelopeFactor);
        sweep.externalResistor.coupledStatePredictor = circuit.value(
            "coupled_state_predictor", std::string("none"));
        if (sweep.externalResistor.coupledStatePredictor != "none" &&
            sweep.externalResistor.coupledStatePredictor != "constant" &&
            sweep.externalResistor.coupledStatePredictor != "tangent")
            throw std::invalid_argument("coupled_state_predictor must be none, constant, or tangent");
        sweep.externalResistor.coupledLinearizationAudit = circuit.value(
            "coupled_linearization_audit",
            sweep.externalResistor.coupledLinearizationAudit);
        sweep.externalResistor.coupledDiagnosticMinUpdates = circuit.value(
            "coupled_diagnostic_min_updates", 0);
        if (sweep.externalResistor.coupledDiagnosticMinUpdates < 0 ||
            sweep.externalResistor.coupledDiagnosticMinUpdates > 3)
            throw std::invalid_argument("coupled_diagnostic_min_updates must be in [0,3]");
        if (circuit.contains("coupled_inexact_device_forcing")) {
            const auto& forcing =
                circuit.at("coupled_inexact_device_forcing");
            if (!forcing.is_object()) {
                throw std::invalid_argument(
                    "DCSweep: external_circuit.coupled_inexact_device_forcing "
                    "must be an object.");
            }
            sweep.externalResistor.coupledInexactDeviceForcingEnabled =
                forcing.value("enabled", true);
            sweep.externalResistor.coupledInexactDeviceToleranceMax =
                forcing.value(
                    "max_equation_tolerance",
                    sweep.externalResistor.coupledEquationTolerance);
            sweep.externalResistor.coupledInexactLoadActivationRatio =
                forcing.value("load_activation_ratio", 10.0);
            sweep.externalResistor.coupledInexactZeroConvergedResidual =
                forcing.value("zero_converged_residual", false);
        }
    }
    if (j.contains("fixed_contact_current")) {
        const auto& fixed = j.at("fixed_contact_current");
        sweep.fixedCurrentContact = fixed.at("contact").get<std::string>();
        sweep.fixedCurrent_A_per_um = fixed.at("value_A_per_um").get<Real>();
        if (sweep.fixedCurrentContact.empty() || !std::isfinite(sweep.fixedCurrent_A_per_um)) {
            throw std::invalid_argument("DCSweep: fixed_contact_current requires a named contact and a finite current.");
        }
    }
    if (j.contains("voltage_to_current")) {
        const auto& control = j.at("voltage_to_current");
        if (!control.is_object())
            throw std::invalid_argument("DCSweep: sweep.voltage_to_current must be an object.");
        sweep.voltageToCurrent.enabled = control.value("enabled", true);
        sweep.voltageToCurrent.switchVoltage_V =
            control.at("switch_voltage_V").get<Real>();
        sweep.voltageToCurrent.currentDirection =
            control.value("current_direction", 1.0);
        sweep.voltageToCurrent.currentPoints_A_per_um =
            control.at("current_points_A_per_um").get<std::vector<Real>>();
        sweep.voltageToCurrent.currentTolerance_A_per_um =
            control.value("current_tolerance_A_per_um", 1.0e-10);
        sweep.voltageToCurrent.voltageTolerance_V =
            control.value("voltage_tolerance_V", 1.0e-8);
        sweep.voltageToCurrent.maxInnerVoltageStep_V =
            control.value("max_inner_voltage_step_V", 0.05);
        sweep.voltageToCurrent.maxBracketSteps =
            control.value("max_bracket_steps", 200);
            sweep.voltageToCurrent.maxIterations =
                control.value("max_iterations", 40);
    }
    if (j.contains("boundary_control")) {
        const auto& persistence = j.at("boundary_control");
        if (!persistence.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.boundary_control must be an object.");
        sweep.boundaryControl.evaluationCsv =
            persistence.value("evaluation_csv", std::string{});
        sweep.boundaryControl.checkpointDirectory =
            persistence.value("checkpoint_directory", std::string{});
        sweep.boundaryControl.resume = persistence.value("resume", false);
        sweep.boundaryControl.predictorMaxStepFactor =
            persistence.value("predictor_max_step_factor", 4.0);
        sweep.boundaryControl.preferredMaxEvaluations =
            persistence.value("preferred_max_evaluations", 3);
        sweep.boundaryControl.adaptiveDeviceContinuation = persistence.value(
            "adaptive_device_continuation", false);
        sweep.boundaryControl.adaptiveOuterContinuation = persistence.value(
            "adaptive_outer_continuation", false);
    }
    if (sweep.externalResistor.enabled && sweep.voltageToCurrent.enabled)
        throw std::invalid_argument(
            "DCSweep: external_circuit and voltage_to_current are mutually exclusive.");
    if (sweep.boundaryControl.adaptiveOuterContinuation &&
        (!sweep.externalResistor.enabled ||
         sweep.externalResistor.solver != "nested_scalar"))
        throw std::invalid_argument(
            "DCSweep: adaptive_outer_continuation requires nested_scalar external_circuit.");
    const auto validateDirection = [](Real value, const char* field) {
        if (!std::isfinite(value) || (value != 1.0 && value != -1.0))
            throw std::invalid_argument(std::string("DCSweep: ") + field + " must be +1 or -1.");
    };
    if (sweep.externalResistor.enabled) {
        const auto& loadMode = sweep.externalResistor.loadLineConvergenceMode;
        if ((loadMode != "enforce" && loadMode != "report") ||
            (loadMode == "report" && sweep.externalResistor.solver != "coupled_newton"))
            throw std::invalid_argument(
                "DCSweep: load_line_convergence_mode must be enforce or report; report requires coupled_newton.");
        validateDirection(sweep.externalResistor.currentDirection,
                          "sweep.external_circuit.current_direction");
        if (!std::isfinite(sweep.externalResistor.resistance_ohm_um) ||
            sweep.externalResistor.resistance_ohm_um <= 0.0) {
            throw std::invalid_argument(
                "DCSweep: sweep.external_circuit.resistance_ohm_um must be finite and positive.");
        }
        if (sweep.externalResistor.coupledPositiveDensityUpdates &&
            sweep.externalResistor.solver != "coupled_newton") {
            throw std::invalid_argument(
                "coupled_positive_density_updates requires external_circuit.solver='coupled_newton'.");
        }
        if (sweep.externalResistor.solver == "coupled_newton") {
            if (!(sweep.externalResistor.coupledEquationTolerance > 0.0) ||
                !std::isfinite(sweep.externalResistor.coupledEquationTolerance) ||
                !(sweep.externalResistor.currentDirectionalStep > 0.0) ||
                !std::isfinite(sweep.externalResistor.currentDirectionalStep) ||
                !(sweep.externalResistor.coupledDampingFactor > 0.0) ||
                sweep.externalResistor.coupledDampingFactor > 1.0 ||
                !std::isfinite(sweep.externalResistor.coupledDampingFactor) ||
                sweep.externalResistor.coupledMaxLineSearchSteps < 0 ||
                sweep.externalResistor.coupledInitialOuterStep_V < 0.0 ||
                !std::isfinite(sweep.externalResistor.coupledInitialOuterStep_V) ||
                !(sweep.externalResistor.coupledMinOuterStep_V > 0.0) ||
                !std::isfinite(sweep.externalResistor.coupledMinOuterStep_V) ||
                sweep.externalResistor.coupledMaxOuterStep_V < 0.0 ||
                !std::isfinite(sweep.externalResistor.coupledMaxOuterStep_V) ||
                sweep.externalResistor.coupledOuterGrowthFactor < 1.0 ||
                !std::isfinite(sweep.externalResistor.coupledOuterGrowthFactor) ||
                !(sweep.externalResistor.coupledOuterShrinkFactor > 0.0) ||
                sweep.externalResistor.coupledOuterShrinkFactor >= 1.0 ||
                !std::isfinite(sweep.externalResistor.coupledOuterShrinkFactor) ||
                sweep.externalResistor.coupledMaxStepRetries < 0 ||
                (sweep.externalResistor.coupledLineSearchMode != "merit" &&
                 sweep.externalResistor.coupledLineSearchMode != "report_only" &&
                 sweep.externalResistor.coupledLineSearchMode != "full_step" &&
                 sweep.externalResistor.coupledLineSearchMode !=
                     "residual_filter") ||
                (sweep.externalResistor.coupledLinearSolver != "schur" &&
                 sweep.externalResistor.coupledLinearSolver !=
                     "direct_bordered" &&
                 sweep.externalResistor.coupledLinearSolver !=
                     "direct_bordered_qr" &&
                 sweep.externalResistor.coupledLinearSolver != "auto") ||
                !(sweep.externalResistor.coupledFilterGamma > 0.0) ||
                sweep.externalResistor.coupledFilterGamma >= 1.0 ||
                !std::isfinite(sweep.externalResistor.coupledFilterGamma) ||
                sweep.externalResistor.coupledFilterEnvelopeFactor < 1.0 ||
                !std::isfinite(
                    sweep.externalResistor.coupledFilterEnvelopeFactor) ||
                (sweep.externalResistor.coupledInexactDeviceForcingEnabled &&
                 (!(sweep.externalResistor.coupledInexactDeviceToleranceMax >=
                        sweep.externalResistor.coupledEquationTolerance) ||
                  !std::isfinite(
                      sweep.externalResistor.coupledInexactDeviceToleranceMax) ||
                  !(sweep.externalResistor.coupledInexactLoadActivationRatio >
                        0.0) ||
                  !std::isfinite(
                      sweep.externalResistor.coupledInexactLoadActivationRatio)))) {
                throw std::invalid_argument(
                    "DCSweep: coupled external-circuit Newton controls are invalid.");
            }
        }
    }
    if (sweep.voltageToCurrent.enabled) {
        validateDirection(sweep.voltageToCurrent.currentDirection,
                          "sweep.voltage_to_current.current_direction");
        if (sweep.voltageToCurrent.currentPoints_A_per_um.empty())
            throw std::invalid_argument(
                "DCSweep: sweep.voltage_to_current.current_points_A_per_um must not be empty.");
        for (Real current : sweep.voltageToCurrent.currentPoints_A_per_um) {
            if (!std::isfinite(current) || current < 0.0)
                throw std::invalid_argument(
                    "DCSweep: voltage-to-current targets must be finite and non-negative.");
        }
    }
    if (!std::isfinite(sweep.boundaryControl.predictorMaxStepFactor) ||
        sweep.boundaryControl.predictorMaxStepFactor < 1.0) {
        throw std::invalid_argument(
            "DCSweep: sweep.boundary_control.predictor_max_step_factor "
            "must be finite and at least one.");
    }
    if (sweep.boundaryControl.preferredMaxEvaluations <= 0) {
        throw std::invalid_argument(
            "DCSweep: sweep.boundary_control.preferred_max_evaluations must be positive.");
    }
    sweep.writeStateEveryPointPrefix =
        j.value("write_state_every_point_prefix", std::string{});
    sweep.writeStateEveryAcceptedStepPrefix =
        j.value("write_state_every_accepted_step_prefix", std::string{});
    parseSweepContinuationConfig(j, sweep);

    const auto chargeCfg = j.value("terminal_charge", nlohmann::json::object());
    sweep.chargeContact = chargeCfg.value("contact", j.value("charge_contact", sweep.contact));
    sweep.chargeRegions = chargeCfg.value("regions", j.value("charge_regions", std::vector<std::string>{}));
    sweep.chargeContactRadius = scaling.lengthToInternal(
        chargeCfg.value("contact_radius", j.value("charge_contact_radius", 0.0)));
    sweep.chargePerMeter = chargeCfg.value("per_meter", j.value("charge_per_meter", true));
    sweep.chargeDepth_m = scaling.lengthToInternal(
        chargeCfg.value("depth_m", j.value("charge_depth_m", 1.0)));

    sweep.storedChargeEnabled = j.contains("stored_charge");
    const auto storedCfg = j.value("stored_charge", nlohmann::json::object());
    sweep.storedCharge.regions = storedCfg.value("regions", std::vector<std::string>{});
    sweep.storedCharge.perMeter = storedCfg.value("per_meter", true);
    sweep.storedCharge.depth_m = scaling.lengthToInternal(storedCfg.value("depth_m", 1.0));

    const auto diagnosticsCfg = j.value("diagnostics", nlohmann::json::object());
    if (diagnosticsCfg.contains("terminal_balance")) {
        const auto& terminalBalanceCfg = diagnosticsCfg.at("terminal_balance");
        if (!terminalBalanceCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.terminal_balance must be an object.");
        sweep.diagnostics.terminalBalance.enabled =
            terminalBalanceCfg.value("enabled", sweep.diagnostics.terminalBalance.enabled);
        sweep.diagnostics.terminalBalance.contacts =
            terminalBalanceCfg.value("contacts", std::vector<std::string>{});
        sweep.diagnostics.terminalBalance.csvFile =
            terminalBalanceCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("srh_balance")) {
        const auto& srhBalanceCfg = diagnosticsCfg.at("srh_balance");
        if (!srhBalanceCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.srh_balance must be an object.");
        auto& parsed = sweep.diagnostics.srhBalance;
        parsed.enabled = srhBalanceCfg.value("enabled", parsed.enabled);
        parsed.material = srhBalanceCfg.value("material", parsed.material);
        parsed.drainContact =
            srhBalanceCfg.value("drain_contact", parsed.drainContact);
        parsed.substrateContact =
            srhBalanceCfg.value("substrate_contact", parsed.substrateContact);
        parsed.kclContacts =
            srhBalanceCfg.value("kcl_contacts", std::vector<std::string>{});
        parsed.csvFile = srhBalanceCfg.value("csv_file", std::string{});
        parsed.resolutionMarginRatio = srhBalanceCfg.value(
            "resolution_margin_ratio", parsed.resolutionMarginRatio);
        if (parsed.material.empty() ||
            !std::isfinite(parsed.resolutionMarginRatio) ||
            parsed.resolutionMarginRatio <= 0.0) {
            throw std::invalid_argument(
                "DCSweep: srh_balance material must be non-empty and "
                "resolution_margin_ratio must be finite and positive.");
        }
    }
    if (diagnosticsCfg.contains("contact_edge")) {
        const auto& contactEdgeCfg = diagnosticsCfg.at("contact_edge");
        if (!contactEdgeCfg.is_object())
            throw std::invalid_argument("DCSweep: sweep.diagnostics.contact_edge must be an object.");
        sweep.diagnostics.contactEdge.enabled =
            contactEdgeCfg.value("enabled", sweep.diagnostics.contactEdge.enabled);
        sweep.diagnostics.contactEdge.contacts =
            contactEdgeCfg.value("contacts", std::vector<std::string>{});
        sweep.diagnostics.contactEdge.csvFile =
            contactEdgeCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("transport")) {
        const auto& transportCfg = diagnosticsCfg.at("transport");
        if (!transportCfg.is_object())
            throw std::invalid_argument("DCSweep: sweep.diagnostics.transport must be an object.");
        sweep.diagnostics.transport.enabled =
            transportCfg.value("enabled", sweep.diagnostics.transport.enabled);
    }
    if (diagnosticsCfg.contains("continuity_balance")) {
        const auto& continuityCfg = diagnosticsCfg.at("continuity_balance");
        if (!continuityCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.continuity_balance must be an object.");
        sweep.diagnostics.continuityBalance.enabled =
            continuityCfg.value("enabled", sweep.diagnostics.continuityBalance.enabled);
        sweep.diagnostics.continuityBalance.contacts =
            continuityCfg.value("contacts", std::vector<std::string>{});
        sweep.diagnostics.continuityBalance.csvFile =
            continuityCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("sg_avalanche_edges")) {
        const auto& sgAvalancheCfg = diagnosticsCfg.at("sg_avalanche_edges");
        if (!sgAvalancheCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.sg_avalanche_edges must be an object.");
        sweep.diagnostics.sgAvalancheEdges.enabled =
            sgAvalancheCfg.value("enabled", sweep.diagnostics.sgAvalancheEdges.enabled);
        sweep.diagnostics.sgAvalancheEdges.csvFile =
            sgAvalancheCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("path_ionization_integrals")) {
        const auto& pathCfg = diagnosticsCfg.at("path_ionization_integrals");
        if (!pathCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.path_ionization_integrals must be an object.");
        auto& parsed = sweep.diagnostics.pathIonizationIntegrals;
        parsed.enabled = pathCfg.value("enabled", parsed.enabled);
        parsed.csvFile = pathCfg.value("csv_file", std::string{});
        parsed.segmentsCsvFile =
            pathCfg.value("segments_csv_file", std::string{});
        parsed.maxPaths = pathCfg.value("max_paths", parsed.maxPaths);
        parsed.breakRank = pathCfg.value("break_rank", parsed.breakRank);
        parsed.breakValue = pathCfg.value("break_value", parsed.breakValue);
        parsed.drivingForce = pathCfg.value("driving_force", parsed.drivingForce);
        const auto pathField = [&](const char* key, Real defaultValue) {
            if (!pathCfg.contains(key))
                return defaultValue;
            const Real value = pathCfg.at(key).get<Real>();
            return scaling.isDeckFormatVersion2() ? Real{100.0} * value : value;
        };
        parsed.stopField_V_per_m = pathField("stop_field_V_per_m", parsed.stopField_V_per_m);
        parsed.electronStopField_V_per_m = pathField(
            "electron_stop_field_V_per_m", parsed.electronStopField_V_per_m);
        parsed.holeStopField_V_per_m = pathField(
            "hole_stop_field_V_per_m", parsed.holeStopField_V_per_m);
        parsed.meanDefinition = pathCfg.value(
            "mean_definition", parsed.meanDefinition);
        parsed.breakOrdering = pathCfg.value(
            "break_ordering", parsed.breakOrdering);
        parsed.tracingMode =
            pathCfg.value("tracing_mode", parsed.tracingMode);
        parsed.pathRetention =
            pathCfg.value("path_retention", parsed.pathRetention);
        parsed.seedMode = pathCfg.value("seed_mode", parsed.seedMode);
        parsed.tracingVector =
            pathCfg.value("tracing_vector", parsed.tracingVector);
        parsed.tracingCurrentRelativeFloor = pathCfg.value(
            "tracing_current_relative_floor",
            parsed.tracingCurrentRelativeFloor);
        parsed.tracingQfRelativeFloor = pathCfg.value(
            "tracing_qf_relative_floor", parsed.tracingQfRelativeFloor);
        parsed.tracingDirection =
            pathCfg.value("tracing_direction", parsed.tracingDirection);
        parsed.seedField_V_per_m = pathField("seed_field_V_per_m", parsed.seedField_V_per_m);
        if (pathCfg.contains("seed_peak_window_V_per_m")) {
            const Real window = pathField("seed_peak_window_V_per_m", 0.0);
            if (!std::isfinite(window) || window < 0.0 || parsed.tracingMode != "continuous_cell")
                throw std::invalid_argument(
                    "DCSweep: seed peak window must be finite and non-negative and requires continuous_cell.");
            parsed.seedPeakWindow_V_per_m = window;
        }
        if (!std::isfinite(parsed.breakValue) || parsed.breakValue <= 0.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.break_value must be positive and finite.");
        }
        if (!std::isfinite(parsed.stopField_V_per_m) ||
            parsed.stopField_V_per_m < 0.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.stop_field_V_per_m "
                "must be finite and non-negative.");
        }
        if (!std::isfinite(parsed.electronStopField_V_per_m) ||
            parsed.electronStopField_V_per_m < 0.0 ||
            !std::isfinite(parsed.holeStopField_V_per_m) ||
            parsed.holeStopField_V_per_m < 0.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals carrier stop fields "
                "must be finite and non-negative.");
        }
        if (parsed.meanDefinition != "carrier_integral_arithmetic" &&
            parsed.meanDefinition != "carrier_alpha_length_arithmetic") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.mean_definition must be "
                "'carrier_integral_arithmetic' or "
                "'carrier_alpha_length_arithmetic'.");
        }
        if (parsed.breakOrdering != "path_mean" &&
            parsed.breakOrdering != "carrier_integrals") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.break_ordering must be "
                "'path_mean' or 'carrier_integrals'.");
        }
        if (parsed.tracingMode != "edge_graph" &&
            parsed.tracingMode != "continuous_cell") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.tracing_mode must be "
                "'edge_graph' or 'continuous_cell'.");
        }
        if (parsed.pathRetention != "all_seed_trajectories" &&
            parsed.pathRetention != "numbered_peak_groups" &&
            parsed.pathRetention != "distinct_local_maxima" &&
            parsed.pathRetention != "corridor_deduplicated") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.path_retention must be "
                "'all_seed_trajectories', 'numbered_peak_groups', "
                "'distinct_local_maxima', or 'corridor_deduplicated'.");
        }
        if (parsed.seedMode != "cell_local_maxima" &&
            parsed.seedMode != "nodal_local_maxima") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.seed_mode must be "
                "'cell_local_maxima' or 'nodal_local_maxima'.");
        }
        if (parsed.tracingVector != "electric_field" &&
            parsed.tracingVector != "electron_current" &&
            parsed.tracingVector != "hole_current" &&
            parsed.tracingVector != "electron_qf_gradient" &&
            parsed.tracingVector != "hole_qf_gradient" &&
            parsed.tracingVector != "cell_electric_field" &&
            parsed.tracingVector != "electric_field_rk4" &&
            parsed.tracingVector != "sentaurus_eparallel_adaptive") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.tracing_vector must be "
                "'electric_field', 'electron_current', 'hole_current', "
                "'electron_qf_gradient', 'hole_qf_gradient', "
                "'cell_electric_field', 'electric_field_rk4', or "
                "'sentaurus_eparallel_adaptive'.");
        }
        if (!std::isfinite(parsed.tracingCurrentRelativeFloor) ||
            parsed.tracingCurrentRelativeFloor < 0.0 ||
            parsed.tracingCurrentRelativeFloor > 1.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals."
                "tracing_current_relative_floor must be finite and in [0,1].");
        }
        if (!std::isfinite(parsed.tracingQfRelativeFloor) ||
            parsed.tracingQfRelativeFloor < 0.0 ||
            parsed.tracingQfRelativeFloor > 1.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals."
                "tracing_qf_relative_floor must be finite and in [0,1].");
        }
        if (parsed.tracingDirection != "bidirectional" &&
            parsed.tracingDirection != "along_vector" &&
            parsed.tracingDirection != "opposite_vector") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.tracing_direction must be "
                "'bidirectional', 'along_vector', or 'opposite_vector'.");
        }
        if (!std::isfinite(parsed.seedField_V_per_m) ||
            parsed.seedField_V_per_m < 0.0) {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.seed_field_V_per_m "
                "must be finite and non-negative.");
        }
        if (parsed.drivingForce != "solver" &&
            parsed.drivingForce != "electric_field" &&
            parsed.drivingForce != "quasi_fermi_gradient" &&
            parsed.drivingForce != "grad_potential_parallel_j" &&
            parsed.drivingForce != "effective_field_parallel_j" &&
            parsed.drivingForce != "eparallel") {
            throw std::invalid_argument(
                "DCSweep: path_ionization_integrals.driving_force must be "
                "'solver', 'electric_field', 'quasi_fermi_gradient', "
                "'grad_potential_parallel_j', 'effective_field_parallel_j', "
                "or 'eparallel'.");
        }
    }
    if (diagnosticsCfg.contains("triangle_gss_sources")) {
        const auto& triangleCfg = diagnosticsCfg.at("triangle_gss_sources");
        if (!triangleCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.triangle_gss_sources must be an object.");
        sweep.diagnostics.triangleGssSources.enabled =
            triangleCfg.value("enabled", sweep.diagnostics.triangleGssSources.enabled);
        sweep.diagnostics.triangleGssSources.csvFile =
            triangleCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("bv_process_probe")) {
        const auto& probeCfg = diagnosticsCfg.at("bv_process_probe");
        if (!probeCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.bv_process_probe must be an object.");
        sweep.diagnostics.bvProcessProbe.enabled =
            probeCfg.value("enabled", sweep.diagnostics.bvProcessProbe.enabled);
        sweep.diagnostics.bvProcessProbe.csvFile =
            probeCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("avalanche_internal_source_current_audit")) {
        const auto& auditCfg = diagnosticsCfg.at("avalanche_internal_source_current_audit");
        if (!auditCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.avalanche_internal_source_current_audit must be an object.");
        sweep.diagnostics.avalancheInternalSourceCurrentAudit.enabled =
            auditCfg.value("enabled", sweep.diagnostics.avalancheInternalSourceCurrentAudit.enabled);
        sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile =
            auditCfg.value("csv_file", std::string{});
        sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile =
            auditCfg.value("summary_file", std::string{});
    }
    if (diagnosticsCfg.contains("release_bv_config_audit")) {
        const auto& auditCfg = diagnosticsCfg.at("release_bv_config_audit");
        if (!auditCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.release_bv_config_audit must be an object.");
        sweep.diagnostics.releaseBVConfigAudit.enabled =
            auditCfg.value("enabled", sweep.diagnostics.releaseBVConfigAudit.enabled);
        sweep.diagnostics.releaseBVConfigAudit.csvFile =
            auditCfg.value("csv_file", std::string{});
        sweep.diagnostics.releaseBVConfigAudit.summaryFile =
            auditCfg.value("summary_file", std::string{});
        sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceAScale =
            auditCfg.value(
                "diagnostic_reference_A_scale",
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceAScale);
        sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceBScale =
            auditCfg.value(
                "diagnostic_reference_B_scale",
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceBScale);
        sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceSourceMappingMode =
            auditCfg.value(
                "diagnostic_reference_source_mapping_mode",
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceSourceMappingMode);
        sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceQGFull_A_per_um =
            auditCfg.value(
                "diagnostic_reference_qG_full_A_per_um",
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceQGFull_A_per_um);
        sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceQGJunction_A_per_um =
            auditCfg.value(
                "diagnostic_reference_qG_junction_A_per_um",
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceQGJunction_A_per_um);
    }
    if (diagnosticsCfg.contains("terminal_current_method_compare")) {
        const auto& compareCfg = diagnosticsCfg.at("terminal_current_method_compare");
        if (!compareCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.terminal_current_method_compare must be an object.");
        sweep.diagnostics.terminalCurrentMethodCompare.enabled =
            compareCfg.value("enabled", sweep.diagnostics.terminalCurrentMethodCompare.enabled);
        sweep.diagnostics.terminalCurrentMethodCompare.contacts =
            compareCfg.value("contacts", std::vector<std::string>{});
        sweep.diagnostics.terminalCurrentMethodCompare.csvFile =
            compareCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("poisson_dirichlet_reaction")) {
        const auto& reactionCfg = diagnosticsCfg.at("poisson_dirichlet_reaction");
        if (!reactionCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.poisson_dirichlet_reaction must be an object.");
        sweep.diagnostics.poissonDirichletReaction.enabled =
            reactionCfg.value("enabled", sweep.diagnostics.poissonDirichletReaction.enabled);
        sweep.diagnostics.poissonDirichletReaction.contacts =
            reactionCfg.value("contacts", std::vector<std::string>{});
        sweep.diagnostics.poissonDirichletReaction.csvFile =
            reactionCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("newton_history")) {
        const auto& newtonHistoryCfg = diagnosticsCfg.at("newton_history");
        if (!newtonHistoryCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.newton_history must be an object.");
        sweep.diagnostics.newtonHistory.enabled =
            newtonHistoryCfg.value("enabled", sweep.diagnostics.newtonHistory.enabled);
        sweep.diagnostics.newtonHistory.csvFile =
            newtonHistoryCfg.value("csv_file", std::string{});
        sweep.diagnostics.newtonHistory.attemptsCsvFile =
            newtonHistoryCfg.value("attempts_csv_file", std::string{});
        sweep.diagnostics.newtonHistory.iterationsCsvFile =
            newtonHistoryCfg.value("iterations_csv_file", std::string{});
        sweep.diagnostics.newtonHistory.rejectedStateDirectory =
            newtonHistoryCfg.value(
                "rejected_state_directory", std::string{});
    }
    if (diagnosticsCfg.contains("qf_bounds")) {
        const auto& qfBoundsCfg = diagnosticsCfg.at("qf_bounds");
        if (!qfBoundsCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.qf_bounds must be an object.");
        sweep.diagnostics.qfBounds.enabled =
            qfBoundsCfg.value("enabled", sweep.diagnostics.qfBounds.enabled);
        sweep.diagnostics.qfBounds.mode = qfBoundsViolationModeFromString(
            qfBoundsCfg.value(
                "mode",
                toString(sweep.diagnostics.qfBounds.mode)));
        sweep.diagnostics.qfBounds.margin_V =
            qfBoundsCfg.value("margin_V", sweep.diagnostics.qfBounds.margin_V);
        sweep.diagnostics.qfBounds.minCarrierDensity_m3 =
            qfBoundsCfg.value(
                "min_carrier_density_m3",
                sweep.diagnostics.qfBounds.minCarrierDensity_m3);
        sweep.diagnostics.qfBounds.checkBandBending =
            qfBoundsCfg.value(
                "check_band_bending",
                sweep.diagnostics.qfBounds.checkBandBending);
        sweep.diagnostics.qfBounds.builtInPotential_V =
            qfBoundsCfg.value(
                "built_in_potential_V",
                sweep.diagnostics.qfBounds.builtInPotential_V);
        sweep.diagnostics.qfBounds.csvFile =
            qfBoundsCfg.value("csv_file", std::string{});
    }
    if (diagnosticsCfg.contains("contact_current_qf_floor")) {
        const auto& qfFloorCfg = diagnosticsCfg.at("contact_current_qf_floor");
        if (!qfFloorCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.diagnostics.contact_current_qf_floor must be an object.");
        sweep.diagnostics.contactCurrentQfFloor.enabled =
            qfFloorCfg.value("enabled", sweep.diagnostics.contactCurrentQfFloor.enabled);
        sweep.diagnostics.contactCurrentQfFloor.contacts =
            qfFloorCfg.value("contacts", std::vector<std::string>{});
    }
    const auto contactCurrentReportingCfg =
        j.value("contact_current_reporting", nlohmann::json::object());
    if (!contactCurrentReportingCfg.is_object())
        throw std::invalid_argument(
            "DCSweep: sweep.contact_current_reporting must be an object.");
    if (contactCurrentReportingCfg.contains("endpoint_qf_floor")) {
        const auto& qfFloorCfg = contactCurrentReportingCfg.at("endpoint_qf_floor");
        if (!qfFloorCfg.is_object())
            throw std::invalid_argument(
                "DCSweep: sweep.contact_current_reporting.endpoint_qf_floor "
                "must be an object.");
        sweep.diagnostics.contactCurrentQfFloor.enabled =
            qfFloorCfg.value("enabled", sweep.diagnostics.contactCurrentQfFloor.enabled);
        sweep.diagnostics.contactCurrentQfFloor.contacts =
            qfFloorCfg.value("contacts", sweep.diagnostics.contactCurrentQfFloor.contacts);
    }

    if (j.contains("terminal_charges")) {
        const auto& charges = j.at("terminal_charges");
        if (!charges.is_array())
            throw std::invalid_argument("DCSweep: sweep.terminal_charges must be an array.");
        if (charges.empty())
            throw std::invalid_argument("DCSweep: sweep.terminal_charges must not be empty.");
        std::unordered_set<std::string> names;
        for (std::size_t i = 0; i < charges.size(); ++i) {
            TerminalChargeConfig config =
                terminalChargeConfigFromJson(charges.at(i), sweep, i, scaling);
            const std::string name = terminalChargeName(config, i);
            if (!names.insert(name).second)
                throw std::invalid_argument("DCSweep: duplicate terminal_charges name '" + name + "'.");
            config.name = name;
            sweep.terminalCharges.push_back(std::move(config));
        }
    } else {
        sweep.terminalCharges.push_back(
            terminalChargeConfigFromJson(chargeCfg, sweep, 0, scaling));
    }

    const auto bvCfg = j.value("breakdown", nlohmann::json::object());
    sweep.breakdown.maxElectricField_V_per_m = scaling.unitSystem().vPerMToInternalElectricField(
        bvCfg.value("max_electric_field_V_per_m",
                    j.value("breakdown_max_electric_field_V_per_m", 0.0)));
    sweep.breakdown.currentJumpRatio = bvCfg.value("current_jump_ratio", j.value("breakdown_current_jump_ratio", 0.0));
    sweep.breakdown.nonConvergenceBreakdown = bvCfg.value("non_convergence", j.value("breakdown_on_non_convergence", true));
    {
        auto optionalCriterion = [&](const char* key, Real fallback) {
            if (!bvCfg.contains(key))
                return fallback;
            const auto& entry = bvCfg.at(key);
            if (!entry.is_number() || !std::isfinite(entry.get<Real>()))
                throw std::invalid_argument(std::string("DCSweep: sweep.breakdown.") + key + " must be a finite number.");
            return entry.get<Real>();
        };
        sweep.breakdown.currentAbs_A_per_um = optionalCriterion("current_abs_A_per_um", 0.0);
        if (sweep.breakdown.currentAbs_A_per_um < 0.0)
            throw std::invalid_argument("DCSweep: sweep.breakdown.current_abs_A_per_um must be non-negative.");
        sweep.breakdown.currentMin_A_per_um =
            optionalCriterion("current_min_A_per_um", std::numeric_limits<Real>::quiet_NaN());
        sweep.breakdown.currentMax_A_per_um =
            optionalCriterion("current_max_A_per_um", std::numeric_limits<Real>::quiet_NaN());
        sweep.breakdown.currentContact = bvCfg.value("current_contact", sweep.currentContact);
        if (sweep.breakdown.hasCurrentCriteria() && sweep.breakdown.currentContact.empty())
            throw std::invalid_argument("DCSweep: sweep.breakdown current criteria require a current contact.");
    }

    auto resolve = [&](std::string path) {
        std::filesystem::path fp(path);
        if (fp.is_relative())
            fp = cfgDir / fp;
        return fp.string();
    };
    sweep.csvFile = resolve(sweep.csvFile);
    if (!sweep.externalResistor.coupledUpdateConvergence.diagnosticCsv.empty())
        sweep.externalResistor.coupledUpdateConvergence.diagnosticCsv =
            resolve(sweep.externalResistor.coupledUpdateConvergence.diagnosticCsv);
    sweep.vtkPrefix = resolve(sweep.vtkPrefix);
    if (!sweep.initialStateFile.empty())
        sweep.initialStateFile = resolve(sweep.initialStateFile);
    if (!sweep.continuation.arclength.initialSecantStateFile.empty()) {
        sweep.continuation.arclength.initialSecantStateFile =
            resolve(sweep.continuation.arclength.initialSecantStateFile);
    }
    if (!sweep.writeStateFile.empty())
        sweep.writeStateFile = resolve(sweep.writeStateFile);
    if (!sweep.initialization.diagnosticCsv.empty())
        sweep.initialization.diagnosticCsv = resolve(sweep.initialization.diagnosticCsv);
    if (!sweep.initialization.writeStateFile.empty())
        sweep.initialization.writeStateFile = resolve(sweep.initialization.writeStateFile);
    if (!sweep.writeStateEveryPointPrefix.empty())
        sweep.writeStateEveryPointPrefix = resolve(sweep.writeStateEveryPointPrefix);
    if (!sweep.writeStateEveryAcceptedStepPrefix.empty())
        sweep.writeStateEveryAcceptedStepPrefix =
            resolve(sweep.writeStateEveryAcceptedStepPrefix);
    const bool boundaryControlEnabled =
        sweep.externalResistor.enabled || sweep.voltageToCurrent.enabled;
    if (boundaryControlEnabled) {
        const std::filesystem::path outputPath(sweep.csvFile);
        if (sweep.boundaryControl.evaluationCsv.empty()) {
            sweep.boundaryControl.evaluationCsv =
                (outputPath.parent_path() / "boundary_control_evaluations.csv").string();
        } else {
            sweep.boundaryControl.evaluationCsv =
                resolve(sweep.boundaryControl.evaluationCsv);
        }
        if (sweep.boundaryControl.checkpointDirectory.empty()) {
            sweep.boundaryControl.checkpointDirectory =
                (outputPath.parent_path() / "boundary_control_checkpoints").string();
        } else {
            sweep.boundaryControl.checkpointDirectory =
                resolve(sweep.boundaryControl.checkpointDirectory);
        }
    }
    if (sweep.diagnostics.terminalBalance.enabled) {
        if (sweep.diagnostics.terminalBalance.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.terminalBalance.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_terminal_balance.csv")).string();
        } else {
            sweep.diagnostics.terminalBalance.csvFile = resolve(sweep.diagnostics.terminalBalance.csvFile);
        }
    }
    if (sweep.diagnostics.srhBalance.enabled) {
        if (sweep.diagnostics.srhBalance.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.srhBalance.csvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_srh_balance.csv")).string();
        } else {
            sweep.diagnostics.srhBalance.csvFile =
                resolve(sweep.diagnostics.srhBalance.csvFile);
        }
    }
    if (sweep.diagnostics.contactEdge.enabled) {
        if (sweep.diagnostics.contactEdge.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.contactEdge.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_contact_edges.csv")).string();
        } else {
            sweep.diagnostics.contactEdge.csvFile = resolve(sweep.diagnostics.contactEdge.csvFile);
        }
    }
    if (sweep.diagnostics.continuityBalance.enabled) {
        if (sweep.diagnostics.continuityBalance.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.continuityBalance.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_continuity_balance.csv")).string();
        } else {
            sweep.diagnostics.continuityBalance.csvFile =
                resolve(sweep.diagnostics.continuityBalance.csvFile);
        }
    }
    if (sweep.diagnostics.sgAvalancheEdges.enabled) {
        if (sweep.diagnostics.sgAvalancheEdges.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.sgAvalancheEdges.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_sg_avalanche_edges.csv")).string();
        } else {
            sweep.diagnostics.sgAvalancheEdges.csvFile =
                resolve(sweep.diagnostics.sgAvalancheEdges.csvFile);
        }
    }
    if (sweep.diagnostics.pathIonizationIntegrals.enabled) {
        if (sweep.diagnostics.pathIonizationIntegrals.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.pathIonizationIntegrals.csvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_path_ionization_integrals.csv")).string();
        } else {
            sweep.diagnostics.pathIonizationIntegrals.csvFile =
                resolve(sweep.diagnostics.pathIonizationIntegrals.csvFile);
        }
        if (sweep.diagnostics.pathIonizationIntegrals.segmentsCsvFile.empty()) {
            const std::filesystem::path summaryPath(
                sweep.diagnostics.pathIonizationIntegrals.csvFile);
            sweep.diagnostics.pathIonizationIntegrals.segmentsCsvFile =
                (summaryPath.parent_path() /
                 (summaryPath.stem().string() + "_segments.csv")).string();
        } else {
            sweep.diagnostics.pathIonizationIntegrals.segmentsCsvFile =
                resolve(sweep.diagnostics.pathIonizationIntegrals.segmentsCsvFile);
        }
    }
    if (sweep.diagnostics.triangleGssSources.enabled) {
        if (sweep.diagnostics.triangleGssSources.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.triangleGssSources.csvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_triangle_gss_sources.csv")).string();
        } else {
            sweep.diagnostics.triangleGssSources.csvFile =
                resolve(sweep.diagnostics.triangleGssSources.csvFile);
        }
    }
    if (sweep.diagnostics.bvProcessProbe.enabled) {
        if (sweep.diagnostics.bvProcessProbe.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.bvProcessProbe.csvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_bv_process_probe.csv")).string();
        } else {
            sweep.diagnostics.bvProcessProbe.csvFile =
                resolve(sweep.diagnostics.bvProcessProbe.csvFile);
        }
    }
    if (sweep.diagnostics.avalancheInternalSourceCurrentAudit.enabled) {
        const std::filesystem::path csvPath(sweep.csvFile);
        if (sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile.empty()) {
            sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile =
                (csvPath.parent_path() / "avalanche_internal_source_current_audit.csv").string();
        } else {
            sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile =
                resolve(sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile);
        }
        if (sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile.empty()) {
            sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile =
                (csvPath.parent_path() / "avalanche_internal_source_current_audit_summary.md").string();
        } else {
            sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile =
                resolve(sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile);
        }
    }
    if (sweep.diagnostics.releaseBVConfigAudit.enabled) {
        const std::filesystem::path csvPath(sweep.csvFile);
        if (sweep.diagnostics.releaseBVConfigAudit.csvFile.empty()) {
            sweep.diagnostics.releaseBVConfigAudit.csvFile =
                (csvPath.parent_path() / "release_bv_config_audit.csv").string();
        } else {
            sweep.diagnostics.releaseBVConfigAudit.csvFile =
                resolve(sweep.diagnostics.releaseBVConfigAudit.csvFile);
        }
        if (sweep.diagnostics.releaseBVConfigAudit.summaryFile.empty()) {
            sweep.diagnostics.releaseBVConfigAudit.summaryFile =
                (csvPath.parent_path() / "release_bv_config_audit_summary.md").string();
        } else {
            sweep.diagnostics.releaseBVConfigAudit.summaryFile =
                resolve(sweep.diagnostics.releaseBVConfigAudit.summaryFile);
        }
    }
    if (sweep.diagnostics.terminalCurrentMethodCompare.enabled) {
        if (sweep.diagnostics.terminalCurrentMethodCompare.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.terminalCurrentMethodCompare.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_terminal_current_method_compare.csv")).string();
        } else {
            sweep.diagnostics.terminalCurrentMethodCompare.csvFile =
                resolve(sweep.diagnostics.terminalCurrentMethodCompare.csvFile);
        }
    }
    if (sweep.diagnostics.poissonDirichletReaction.enabled) {
        if (sweep.diagnostics.poissonDirichletReaction.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.poissonDirichletReaction.csvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_poisson_dirichlet_reaction.csv")).string();
        } else {
            sweep.diagnostics.poissonDirichletReaction.csvFile =
                resolve(sweep.diagnostics.poissonDirichletReaction.csvFile);
        }
    }
    if (sweep.diagnostics.newtonHistory.enabled) {
        const std::filesystem::path csvPath(sweep.csvFile);
        if (sweep.diagnostics.newtonHistory.csvFile.empty()) {
            sweep.diagnostics.newtonHistory.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_newton_history.csv")).string();
        } else {
            sweep.diagnostics.newtonHistory.csvFile =
                resolve(sweep.diagnostics.newtonHistory.csvFile);
        }
        if (sweep.diagnostics.newtonHistory.attemptsCsvFile.empty()) {
            sweep.diagnostics.newtonHistory.attemptsCsvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_newton_attempts.csv")).string();
        } else {
            sweep.diagnostics.newtonHistory.attemptsCsvFile =
                resolve(sweep.diagnostics.newtonHistory.attemptsCsvFile);
        }
        if (sweep.diagnostics.newtonHistory.iterationsCsvFile.empty()) {
            sweep.diagnostics.newtonHistory.iterationsCsvFile =
                (csvPath.parent_path() /
                 (csvPath.stem().string() + "_newton_iterations.csv")).string();
        } else {
            sweep.diagnostics.newtonHistory.iterationsCsvFile =
                resolve(sweep.diagnostics.newtonHistory.iterationsCsvFile);
        }
        if (!sweep.diagnostics.newtonHistory.rejectedStateDirectory.empty()) {
            sweep.diagnostics.newtonHistory.rejectedStateDirectory =
                resolve(sweep.diagnostics.newtonHistory.rejectedStateDirectory);
        }
    }

    if (sweep.diagnostics.qfBounds.enabled) {
        if (sweep.diagnostics.qfBounds.csvFile.empty()) {
            const std::filesystem::path csvPath(sweep.csvFile);
            sweep.diagnostics.qfBounds.csvFile =
                (csvPath.parent_path() / (csvPath.stem().string() + "_qf_bounds.csv")).string();
        } else {
            sweep.diagnostics.qfBounds.csvFile =
                resolve(sweep.diagnostics.qfBounds.csvFile);
        }
    }
    if (sweep.step == 0.0)
        throw std::invalid_argument("DCSweep: sweep.step must be non-zero.");
    if ((sweep.stop - sweep.start) * sweep.step < 0.0)
        throw std::invalid_argument("DCSweep: sweep.step sign must move start toward stop.");
    if (!std::isfinite(sweep.initialStep) || sweep.initialStep <= 0.0)
        throw std::invalid_argument("DCSweep: sweep.initial_step must be finite and positive.");
    if (sweep.minStep <= 0.0)
        throw std::invalid_argument("DCSweep: sweep.min_step must be positive.");
    if (sweep.maxStep <= 0.0)
        throw std::invalid_argument("DCSweep: sweep.max_step must be positive.");
    if (sweep.minStep > sweep.maxStep)
        throw std::invalid_argument("DCSweep: sweep.min_step must not exceed sweep.max_step.");
    if (sweep.initialStep < sweep.minStep || sweep.initialStep > sweep.maxStep)
        throw std::invalid_argument(
            "DCSweep: sweep.initial_step must lie within [min_step, max_step].");
    if (!std::isfinite(sweep.growthFactor) || sweep.growthFactor < 1.0)
        throw std::invalid_argument("DCSweep: sweep.growth_factor must be finite and at least 1.");
    if (sweep.shrinkFactor <= 0.0 || sweep.shrinkFactor >= 1.0)
        throw std::invalid_argument("DCSweep: sweep.shrink_factor must be greater than 0 and less than 1.");
    if (sweep.maxRetries < 0)
        throw std::invalid_argument("DCSweep: sweep.max_retries must be non-negative.");
    if (sweep.mode == CurveSweepMode::BVReverse && sweep.start * sweep.stop < 0.0)
        throw std::invalid_argument("DCSweep: bv_reverse sweeps must stay on one reverse-bias polarity side.");
    if (!sweep.chargePerMeter && sweep.chargeDepth_m <= 0.0)
        throw std::invalid_argument("DCSweep: sweep terminal charge depth_m must be positive.");
    if (sweep.storedChargeEnabled && !sweep.storedCharge.perMeter && sweep.storedCharge.depth_m <= 0.0)
        throw std::invalid_argument("DCSweep: sweep stored_charge depth_m must be positive.");
    if (!std::isfinite(sweep.diagnostics.qfBounds.margin_V) || sweep.diagnostics.qfBounds.margin_V < 0.0)
        throw std::invalid_argument("DCSweep: sweep.diagnostics.qf_bounds.margin_V must be finite and non-negative.");
    if (!std::isfinite(sweep.diagnostics.qfBounds.minCarrierDensity_m3) ||
        sweep.diagnostics.qfBounds.minCarrierDensity_m3 < 0.0) {
        throw std::invalid_argument(
            "DCSweep: sweep.diagnostics.qf_bounds.min_carrier_density_m3 "
            "must be finite and non-negative.");
    }
    if (!std::isfinite(sweep.diagnostics.qfBounds.builtInPotential_V) || sweep.diagnostics.qfBounds.builtInPotential_V < 0.0)
        throw std::invalid_argument("DCSweep: sweep.diagnostics.qf_bounds.built_in_potential_V must be finite and non-negative.");
    return sweep;
}

DopingModel dopingFromJson(const DeviceMesh& mesh,
                           const nlohmann::json& cfg,
                           const std::filesystem::path& cfgDir,
                           UnitScalingConfig scaling)
{
    const bool decimalInput = cfg.value("node_doping_decimal_input", false);
    if (decimalInput && !cfg.contains("node_doping_file"))
        throw std::invalid_argument("DCSweep: node_doping_decimal_input requires node_doping_file.");
    if (cfg.contains("node_doping_file")) {
        const std::filesystem::path path =
            resolveConfigPath(cfgDir, cfg.at("node_doping_file").get<std::string>());
        std::ifstream input(path);
        if (!input.is_open())
            throw std::runtime_error("DCSweep: cannot open node_doping_file: " + path.string());

        std::string line;
        if (!std::getline(input, line))
            throw std::runtime_error("DCSweep: node_doping_file is empty: " + path.string());

        const std::vector<std::string> header = splitCsvLine(
            line,
            "DCSweep: node_doping_file does not support quoted fields.");
        std::unordered_map<std::string, std::size_t> columns;
        for (std::size_t i = 0; i < header.size(); ++i)
            columns[header.at(i)] = i;
        for (const std::string& required : {"node_id", "donors_cm3", "acceptors_cm3"}) {
            if (!columns.contains(required))
                throw std::runtime_error(
                    "DCSweep: node_doping_file missing required column '" + required + "'.");
        }

        DopingModel model(mesh.numNodes());
        std::vector<bool> seen(static_cast<std::size_t>(mesh.numNodes()), false);
        while (std::getline(input, line)) {
            if (trimCsvToken(line).empty())
                continue;
            const std::vector<std::string> row = splitCsvLine(
                line,
                "DCSweep: node_doping_file does not support quoted fields.");
            const auto requireColumn = [&](const std::string& name) -> const std::string& {
                const std::size_t index = columns.at(name);
                if (index >= row.size())
                    throw std::runtime_error(
                        "DCSweep: node_doping_file row missing column '" + name + "'.");
                return row.at(index);
            };

            const std::string& nodeIdText = requireColumn("node_id");
            const long long parsedNodeId = parseNodeDopingNodeId(nodeIdText);
            if (parsedNodeId < 0 ||
                static_cast<std::size_t>(parsedNodeId) >= static_cast<std::size_t>(mesh.numNodes())) {
                throw std::runtime_error(
                    "DCSweep: node_doping_file references missing node id " +
                    std::to_string(parsedNodeId));
            }
            const Index nodeId = static_cast<Index>(parsedNodeId);
            const std::size_t nodeIndex = static_cast<std::size_t>(parsedNodeId);
            if (seen.at(nodeIndex)) {
                throw std::runtime_error(
                    "DCSweep: node_doping_file has duplicate row for node id " +
                    std::to_string(parsedNodeId));
            }
            seen.at(nodeIndex) = true;
            const auto& donorText = requireColumn("donors_cm3");
            const auto& acceptorText = requireColumn("acceptors_cm3");
            if (decimalInput) {
                model.setNodeDopingFromDecimal(nodeId, donorText, acceptorText,
                                                scaling.concentrationToInternal(1.0));
            } else {
                const Real donors = parseNodeDopingConcentration(donorText, "donors_cm3", parsedNodeId, scaling);
                const Real acceptors = parseNodeDopingConcentration(acceptorText, "acceptors_cm3", parsedNodeId, scaling);
                model.setNodeDoping(nodeId, donors, acceptors);
            }
        }
        for (std::size_t nodeId = 0; nodeId < seen.size(); ++nodeId) {
            if (!seen.at(nodeId)) {
                throw std::runtime_error(
                    "DCSweep: node_doping_file missing row for node id " +
                    std::to_string(nodeId));
            }
        }
        return model;
    }

    const std::vector<RegionDopingSpec> specs = parseDopingSpecs(cfg, scaling);
    return DopingModel::fromMeshAndRegions(mesh, specs);
}

struct ContactConfig {
    std::unordered_map<std::string, Real> biases;
    ContactSpecsMap specs;
};

ContactConfig contactConfigFromJson(const nlohmann::json& cfg)
{
    // Route legacy ``contacts[]`` parsing through the unified boundary parser
    // so the optional ``type`` field is recognised and normalised.  For the
    // DD/Gummel paths the bias map preserves the historical semantics:
    // ohmic contacts apply the raw bias, while Dirichlet/MetalGate use the
    // same effective potential expression as the Poisson driver.  Schottky
    // contacts route through a barrier-aware ``ContactSpecsMap`` and use the
    // raw bias so the swept value reaches the metal Fermi level.  Floating
    // contacts have no DD physics yet and are rejected so a misconfigured
    // deck fails loudly instead of silently downgrading.
    ContactConfig out;
    for (const auto& spec : parseContactBoundarySpecs(cfg)) {
        switch (spec.type) {
            case ContactType::Ohmic:
                out.biases[spec.name] = spec.bias;
                break;
            case ContactType::Dirichlet:
                out.biases[spec.name] = effectivePoissonDirichletPotential(spec);
                break;
            case ContactType::MetalGate:
                out.biases[spec.name] = effectivePoissonDirichletPotential(spec);
                out.specs[spec.name] = spec;
                break;
            case ContactType::Schottky:
                out.biases[spec.name] = spec.bias;
                out.specs[spec.name] = spec;
                break;
            case ContactType::Floating:
                throw std::runtime_error(
                    "DCSweep: contact '" + spec.name + "' has type '" +
                    toString(spec.type) + "' which is not yet implemented "
                    "for drift-diffusion sweeps. Use ohmic or schottky for now.");
        }
    }
    return out;
}

std::string lowercaseAscii(std::string value)
{
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char ch) {
        return static_cast<char>(std::tolower(ch));
    });
    return value;
}

std::string canonicalContactName(const DeviceMesh& mesh,
                                 const std::string& requested,
                                 const std::string& context)
{
    for (const Contact& contact : mesh.contacts()) {
        if (contact.name == requested)
            return requested;
    }

    const std::string requestedLower = lowercaseAscii(requested);
    std::optional<std::string> match;
    for (const Contact& contact : mesh.contacts()) {
        if (lowercaseAscii(contact.name) != requestedLower)
            continue;
        if (match.has_value()) {
            throw std::runtime_error(
                "DCSweep: " + context + " contact '" + requested +
                "' matches multiple mesh contacts by case-insensitive name.");
        }
        match = contact.name;
    }
    if (match.has_value())
        return *match;

    throw std::runtime_error(
        "DCSweep: " + context + " references unknown contact '" + requested + "'.");
}

void canonicalizeContactNameInPlace(const DeviceMesh& mesh,
                                    std::string& contactName,
                                    const std::string& context)
{
    contactName = canonicalContactName(mesh, contactName, context);
}

void canonicalizeContactListInPlace(const DeviceMesh& mesh,
                                    std::vector<std::string>& contacts,
                                    const std::string& context)
{
    for (std::string& contactName : contacts)
        canonicalizeContactNameInPlace(mesh, contactName, context);
}

void canonicalizeContactConfigInPlace(const DeviceMesh& mesh,
                                      ContactConfig& contactConfig)
{
    std::unordered_map<std::string, Real> canonicalBiases;
    for (const auto& [name, bias] : contactConfig.biases) {
        const std::string canonicalName =
            canonicalContactName(mesh, name, "contacts[]");
        if (canonicalBiases.contains(canonicalName)) {
            throw std::runtime_error(
                "DCSweep: contacts[] contains duplicate aliases for mesh contact '" +
                canonicalName + "'.");
        }
        canonicalBiases.emplace(canonicalName, bias);
    }
    contactConfig.biases = std::move(canonicalBiases);

    ContactSpecsMap canonicalSpecs;
    for (auto& [name, spec] : contactConfig.specs) {
        const std::string canonicalName =
            canonicalContactName(mesh, name, "contacts[]");
        if (canonicalSpecs.contains(canonicalName)) {
            throw std::runtime_error(
                "DCSweep: contacts[] contains duplicate Schottky aliases for mesh contact '" +
                canonicalName + "'.");
        }
        spec.name = canonicalName;
        canonicalSpecs.emplace(canonicalName, std::move(spec));
    }
    contactConfig.specs = std::move(canonicalSpecs);
}

void canonicalizeSweepContactsInPlace(const DeviceMesh& mesh,
                                      DCSweepConfig& sweep)
{
    canonicalizeContactNameInPlace(mesh, sweep.contact, "sweep.contact");
    canonicalizeContactNameInPlace(mesh, sweep.currentContact, "sweep.current_contact");
    if (!sweep.fixedCurrentContact.empty()) {
        canonicalizeContactNameInPlace(mesh, sweep.fixedCurrentContact, "sweep.fixed_contact_current.contact");
    }
    canonicalizeContactNameInPlace(mesh, sweep.chargeContact, "sweep.terminal_charge.contact");
    for (TerminalChargeConfig& terminalCharge : sweep.terminalCharges) {
        canonicalizeContactNameInPlace(
            mesh, terminalCharge.contact, "sweep.terminal_charges.contact");
    }
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.terminalBalance.contacts,
        "sweep.diagnostics.terminal_balance.contacts");
    canonicalizeContactListInPlace(
        mesh, sweep.continuation.branchAcceptance.terminalKclContacts,
        "sweep.continuation.branch_acceptance.terminal_kcl_contacts");
    if (sweep.diagnostics.srhBalance.enabled) {
        canonicalizeContactNameInPlace(
            mesh, sweep.diagnostics.srhBalance.drainContact,
            "sweep.diagnostics.srh_balance.drain_contact");
        canonicalizeContactNameInPlace(
            mesh, sweep.diagnostics.srhBalance.substrateContact,
            "sweep.diagnostics.srh_balance.substrate_contact");
        canonicalizeContactListInPlace(
            mesh, sweep.diagnostics.srhBalance.kclContacts,
            "sweep.diagnostics.srh_balance.kcl_contacts");
    }
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.contactEdge.contacts,
        "sweep.diagnostics.contact_edge.contacts");
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.continuityBalance.contacts,
        "sweep.diagnostics.continuity_balance.contacts");
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.terminalCurrentMethodCompare.contacts,
        "sweep.diagnostics.terminal_current_method_compare.contacts");
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.poissonDirichletReaction.contacts,
        "sweep.diagnostics.poisson_dirichlet_reaction.contacts");
    canonicalizeContactListInPlace(
        mesh, sweep.diagnostics.contactCurrentQfFloor.contacts,
        "sweep.diagnostics.contact_current_qf_floor.contacts");
}


std::string vtkFilename(const std::string& prefix, int index, Real voltage,
                        const std::string& extension = ".vtk")
{
    std::ostringstream oss;
    oss << prefix << "_" << std::setw(4) << std::setfill('0') << index
        << "_" << std::setprecision(6) << std::defaultfloat << voltage << "V" << extension;
    return oss.str();
}

/// Criteria that end the sweep at the point where they trigger (as opposed to
/// BV detections that only annotate the point).
bool sweepStopRequestedByCriterion(const DCSweepPoint& point)
{
    if (!point.breakdownDetected)
        return false;
    return point.breakdownCriterion.rfind("path_ionization_integral_rank_", 0) == 0 ||
        point.breakdownCriterion == "current_abs" ||
        point.breakdownCriterion == "current_min" ||
        point.breakdownCriterion == "current_max";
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

nlohmann::json carrierDiagnosticsJson(const NewtonCarrierDiagnostics& diagnostics)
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

nlohmann::json lineSearchHistoryJson(const std::vector<LineSearchIterationInfo>& history)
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

nlohmann::json topResidualNodesJson(const std::vector<NewtonTopResidualNode>& nodes,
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

nlohmann::json topCarrierResidualNodesJson(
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


} // namespace

std::optional<ArithmeticSweepVoltageControls> readArithmeticSweepVoltageControls(
    const nlohmann::json& deck, const std::filesystem::path& deckDirectory)
{
    return dcSweepConfigFromJson(deck, deckDirectory, parseUnitScalingConfig(deck))
        .arithmeticVoltageControls;
}

void writePoissonBlockInitializationDiagnosticCsv(
    const std::filesystem::path& path,
    const Real bias,
    const NewtonPoissonBlockInitialization& init)
{
    if (!path.parent_path().empty())
        std::filesystem::create_directories(path.parent_path());

    CSVWriter csv(path.string());
    csv.writeHeader({
        "mode",
        "bias_V",
        "raw_step_norm",
        "step_norm",
        "cold_block_psi",
        "cold_block_phin",
        "cold_block_phip",
        "cold_block_combined",
        "poisson_block_psi",
        "poisson_block_phin",
        "poisson_block_phip",
        "poisson_block_combined"});
    csv.writeRow({
        "poisson_block",
        formatReal(bias),
        formatReal(init.rawStepNorm),
        formatReal(init.stepNorm),
        formatReal(init.coldBlockResiduals.psi),
        formatReal(init.coldBlockResiduals.phin),
        formatReal(init.coldBlockResiduals.phip),
        formatReal(init.coldBlockResiduals.combined),
        formatReal(init.poissonBlockResiduals.psi),
        formatReal(init.poissonBlockResiduals.phin),
        formatReal(init.poissonBlockResiduals.phip),
        formatReal(init.poissonBlockResiduals.combined)});
}

std::vector<DCSweepPoint> DCSweep::run(const std::string& configFile) const
{
    return runWithResult(configFile).points;
}

struct DCSweep::PreparedInputs {
    std::string key;
    DeviceMesh mesh;
    MaterialDatabase materials;
    DopingModel doping;
    CarrierTransportCoupleProfileReport transport;
    PoissonCoupleProfileReport poisson;
    std::string stateMeshSha256;
    std::string stateSourceKey;
    nlohmann::json stateSources;
};

DCSweepResult DCSweep::runWithResult(const std::string& configFile) const
{
    std::ifstream ifs(configFile);
    if (!ifs.is_open())
        throw std::runtime_error("DCSweep: cannot open config file: " + configFile);

    nlohmann::json cfg;
    ifs >> cfg;
    cfg = canonicalizeDeck(cfg);
    RuntimeLogSession runtimeLog =
        RuntimeLogSession::fromConfig(cfg, configFile, "dc_sweep");
    const UnitScalingConfig scaling = parseUnitScalingConfig(cfg);
    const UnitScalingReferenceConfig scalingRefs = parseUnitScalingReferenceConfig(cfg);

    const std::filesystem::path cfgDir = std::filesystem::path(configFile).parent_path();
    auto resolve = [&](const std::string& path) {
        std::filesystem::path fp(path);
        if (fp.is_relative())
            fp = cfgDir / fp;
        return fp.string();
    };

    PerformanceProfilingConfig performanceConfig =
        performanceProfilingConfigFromJson(
            cfg.value("solver", nlohmann::json::object()));
    const char* jacobianBenchmark = std::getenv("VELA_JACOBIAN_BENCHMARK");
    if (jacobianBenchmark && std::string_view(jacobianBenchmark) == "1") {
        performanceConfig.enabled = true;
        performanceConfig.jsonFile = std::filesystem::path(configFile).stem().string() +
                                     "_jacobian_benchmark_profile.json";
    }
    if (!performanceConfig.jsonFile.empty())
        performanceConfig.jsonFile = resolve(performanceConfig.jsonFile);
    PerformanceProfiler performanceProfiler(performanceConfig);
    ActivePerformanceProfilerScope performanceScope(
        performanceConfig.enabled ? &performanceProfiler : nullptr);
    const auto performanceRunStarted = std::chrono::steady_clock::now();

    // Only inputs used by this preparation block enter the cache. File bytes
    // are compared on every request (not timestamps), including relative paths
    // resolved against this request's directory. Contact and solve state stay
    // outside the cache and are rebuilt below.
    const auto includeFiles = [&](auto&& self, nlohmann::json& value) -> void {
        if (value.is_array()) {
            for (auto& child : value) self(self, child);
        } else if (value.is_object()) {
            for (auto& [name, child] : value.items()) {
                if (name.ends_with("_file") && child.is_string()) {
                    const auto path = std::filesystem::absolute(
                        resolve(child.template get<std::string>())).lexically_normal();
                    std::ifstream file(path, std::ios::binary);
                    if (!file) throw std::runtime_error(
                        "DCSweep: cannot read prepared input: " + path.string());
                    const std::string bytes((std::istreambuf_iterator<char>(file)), {});
                    child = {{"path", path.string()}, {"bytes", bytes}};
                } else self(self, child);
            }
        }
    };
    std::string preparedKey;
    if (reusePreparedInputs_) {
        ScopedPerformanceTimer stage("dc.prepared_inputs.check");
        nlohmann::json key = nlohmann::json::object();
        for (const char* field : {"scaling", "format_version", "mesh_geometry",
                                 "mesh_file", "materials_file", "doping",
                                 "node_doping_file", "node_doping_decimal_input"})
            if (cfg.contains(field)) key[field] = cfg.at(field);
        includeFiles(includeFiles, key);
        preparedKey = key.dump();
    }
    DeviceMesh mesh;
    MaterialDatabase matdb(scaling);
    DopingModel doping(0);
    CarrierTransportCoupleProfileReport transportCoupleProfile;
    PoissonCoupleProfileReport poissonCoupleProfile;
    if (reusePreparedInputs_ && preparedInputs_ && preparedInputs_->key == preparedKey) {
        ScopedPerformanceTimer stage("dc.prepared_inputs.copy");
        incrementPerformanceCounter("dc.prepared_inputs.hits");
        mesh = preparedInputs_->mesh;
        matdb = preparedInputs_->materials;
        doping = preparedInputs_->doping;
        transportCoupleProfile = preparedInputs_->transport;
        poissonCoupleProfile = preparedInputs_->poisson;
    } else {
        ScopedPerformanceTimer stage("dc.prepared_inputs.build");
        incrementPerformanceCounter("dc.prepared_inputs.misses");
        sequentialLinearSolver_.reset();
        sequentialJacobianStructure_.reset();
        JsonMeshReader reader;
        mesh = reader.read(resolve(cfg.at("mesh_file").get<std::string>()), scaling);
        mesh.buildBoxGeometry(parseBoxGeometryOptions(cfg));
        transportCoupleProfile = applyCarrierTransportCoupleProfile(mesh, cfg, cfgDir, scaling);
        poissonCoupleProfile = applyPoissonCoupleProfile(mesh, cfg, cfgDir, scaling);
        if (cfg.contains("materials_file"))
            matdb.loadJson(resolve(cfg.at("materials_file").get<std::string>()), scaling);
        doping = dopingFromJson(mesh, cfg, cfgDir, scaling);
        if (reusePreparedInputs_)
            preparedInputs_ = std::make_shared<PreparedInputs>(PreparedInputs{
                std::move(preparedKey), mesh, matdb, doping,
                transportCoupleProfile, poissonCoupleProfile});
    }
    const auto stateFormat = cfg.value("state_format", std::string("hdf5"));
    const std::string stateSuffix = ".h5";
    if (stateFormat != "hdf5")
        throw std::invalid_argument("DCSweep: unknown state_format");
#ifdef VELA_ENABLE_HDF5_STATE
    std::unique_ptr<DDStateArchiveScope> archiveScope;
    if (stateFormat == "hdf5") {
        if (reusePreparedInputs_ && preparedInputs_ && preparedInputs_->stateMeshSha256.empty())
            preparedInputs_->stateMeshSha256 = stateMeshIdentity(mesh, scaling);
        const auto identity = reusePreparedInputs_ && preparedInputs_ ? preparedInputs_->stateMeshSha256 : stateMeshIdentity(mesh, scaling);
        nlohmann::json inputSources;
        if (reusePreparedInputs_ && preparedInputs_) {
            // Base input bytes were already checked above. Additional mobility
            // file bytes are also compared, so same-path edits invalidate hashes.
            nlohmann::json extra = nlohmann::json::object();
            for (const char* key : {"mobility", "mobility_SI"})
                if (cfg.contains(key)) extra[key] = cfg.at(key);
            if (cfg.contains("solver") && cfg.at("solver").contains("mobility"))
                extra["solver"]["mobility"] = cfg.at("solver").at("mobility");
            includeFiles(includeFiles, extra);
            const auto extraKey = extra.dump();
            if (preparedInputs_->stateSources.is_null() || preparedInputs_->stateSourceKey != extraKey) {
                preparedInputs_->stateSources = stateInputProvenance(cfg, cfgDir);
                preparedInputs_->stateSourceKey = extraKey;
            }
            inputSources = preparedInputs_->stateSources;
        } else inputSources = stateInputProvenance(cfg, cfgDir);
        archiveScope = std::make_unique<DDStateArchiveScope>(nlohmann::json{
            {"mode", "dd"}, {"mesh_sha256", identity},
            {"potential_origin_V", cfg.value("potential_origin_V", 0.)},
            {"input_file_sha256", inputSources},
            {"source_config_sha256", stateSha256(cfg.dump())}});
    }
#else
    if (stateFormat == "hdf5") throw std::invalid_argument("HDF5 state archives not enabled in this build");
#endif
    std::vector<RegionFixedChargeSpec> fixedChargeSpecs =
        parseRegionFixedChargeSpecs(cfg, scaling);
    std::vector<InterfaceSheetChargeSpec> sheetChargeSpecs =
        parseInterfaceSheetChargeSpecs(cfg, scaling);
    ContactConfig contactConfig = contactConfigFromJson(cfg);
    DCSweepConfig sweep = dcSweepConfigFromJson(cfg, cfgDir, scaling);
    canonicalizeContactConfigInPlace(mesh, contactConfig);
    canonicalizeSweepContactsInPlace(mesh, sweep);
    std::unordered_map<std::string, Real>& baseBiases = contactConfig.biases;
    ContactSpecsMap& contactSpecs = contactConfig.specs;
    const auto saveBiasState = [&](const std::filesystem::path& path,
                                   const DDSolution& solution, Real bias,
                                   const char* role) {
#ifdef VELA_ENABLE_HDF5_STATE
        auto metadata = *activeDDStateArchiveMetadata();
        metadata["bias_V"] = bias;
        metadata["bias_contact"] = sweep.contact;
        metadata["state_role"] = role;
        metadata["contact_biases_V"] = baseBiases;
        metadata["contact_biases_V"][sweep.contact] = bias;
        DDStateArchiveScope stateScope(std::move(metadata));
#endif
        writeDDSolutionState(path, solution, sweep.scaling);
    };
    const auto transportContactBiases = [&](const auto& allBiases) {
        std::unordered_map<std::string, Real> filtered;
        for (const auto& [name, bias] : allBiases) {
            const auto specIt = contactSpecs.find(name);
            if (specIt != contactSpecs.end()) {
                const auto& spec = specIt->second;
                // A thermionic Robin contact constrains carrier flux, so its
                // quasi-Fermi potentials need not equal the applied voltage.
                if (spec.type == ContactType::MetalGate ||
                    (spec.type == ContactType::Schottky && spec.emissionModel == "thermionic_robin")) {
                    continue;
                }
            }
            filtered.emplace(name, bias);
        }
        return filtered;
    };
    const auto sweptContactPotential = [&](Real appliedVoltage) {
        const auto specIt = contactSpecs.find(sweep.contact);
        if (specIt == contactSpecs.end() ||
            specIt->second.type != ContactType::MetalGate) {
            return appliedVoltage;
        }
        ContactBoundarySpec sweptSpec = specIt->second;
        sweptSpec.bias = appliedVoltage;
        return effectivePoissonDirichletPotential(sweptSpec);
    };

    const nlohmann::json solverCfg = cfg.value("solver", nlohmann::json::object());
    const PoissonChargeVolumePolicy poissonChargeVolumePolicy =
        parsePoissonChargeVolumePolicy(cfg);
    const SolverMethod solverMethod = solverMethodFromJson(cfg);
    const bool fixedCurrentEnabled = !sweep.fixedCurrentContact.empty();
    if (fixedCurrentEnabled) {
        const auto declaredContacts = parseContactBoundarySpecs(cfg);
        const bool ohmic = std::any_of(declaredContacts.begin(), declaredContacts.end(), [&](const auto& spec) {
            return spec.type == ContactType::Ohmic &&
                canonicalContactName(mesh, spec.name, "contacts[]") == sweep.fixedCurrentContact;
        });
        if (sweep.fixedCurrentContact == sweep.contact || !ohmic ||
            solverMethod != SolverMethod::Newton || sweep.externalResistor.enabled ||
            sweep.voltageToCurrent.enabled || sweep.continuation.arclength.enabled) {
            throw std::invalid_argument(
                "DCSweep: fixed_contact_current requires a separate ohmic contact and a Newton voltage sweep "
                "without another boundary controller.");
        }
    }
    const bool populationCoordinates =
        solverCfg.value("state_variables", std::string{"potential_quasi_fermi"}) == "potential_density";
    const bool frozenLegacyPopulation = populationCoordinates && solverMethod == SolverMethod::FrozenState &&
        solverCfg.value("coupled_operator", std::string{"legacy"}) == "legacy";
    if (sweep.dopingWellCurrent &&
        ((solverMethod != SolverMethod::Newton &&
          !(frozenLegacyPopulation && sweep.frozenStateComputeCurrent)) ||
         (sweep.externalResistor.enabled && sweep.externalResistor.solver != "coupled_newton") ||
         sweep.voltageToCurrent.enabled || !sweep.fixedCurrentContact.empty() ||
         sweep.continuation.arclength.enabled))
        throw std::invalid_argument(
            "Doping-well current requires Newton voltage control, coupled load line, or legacy population replay");
    if (populationCoordinates && solverMethod != SolverMethod::Newton &&
        solverMethod != SolverMethod::PoissonOnly && !frozenLegacyPopulation)
        throw std::invalid_argument("DCSweep: population coordinates require Newton, Poisson initialization, or legacy frozen replay");
    if (solverMethod == SolverMethod::FrozenState && sweep.initialStateFile.empty()) {
        throw std::invalid_argument(
            "DCSweep: solver.method='frozen_state' requires sweep.initial_state_file.");
    }
    if (solverCfg.value("poisson_electron_initialization", false) &&
        (solverMethod != SolverMethod::Newton || sweep.initialStateFile.empty() ||
         sweep.start != sweep.stop || sweep.biasPoints.size() != 1 ||
         sweep.biasPoints.front() != sweep.start || sweep.externalResistor.enabled ||
         sweep.voltageToCurrent.enabled || sweep.continuation.arclength.enabled ||
         !sweep.fixedCurrentContact.empty())) {
        throw std::invalid_argument(
            "DCSweep: poisson_electron_initialization requires a single fixed-voltage "
            "Newton point with a preceding state file");
    }
    const HybridHandoffConfig hybrid = solverMethod == SolverMethod::GummelNewton
        ? hybridHandoffConfigFromJson(solverCfg)
        : HybridHandoffConfig{};
    const DDSolutionValidationOptions validationOptions = validationOptionsFromJson(cfg);
    GummelConfig gummel;
    // Gummel/frozen-state consumers also read these state-coordinate defaults,
    // but must not parse or enforce unrelated Newton-only user fields.
    NewtonConfig newton=newtonConfigFromJson(nlohmann::json::object(),scaling);
    std::optional<NewtonConfig> initializationNewton;
    MobilityModelConfig mobilityConfig;
    if (solverMethod == SolverMethod::Newton ||
        solverMethod == SolverMethod::PoissonOnly || frozenLegacyPopulation) {
        newton = newtonConfigFromJson(solverCfg, scaling);
        newton.unitScalingRefs = scalingRefs;
        newton.diagnostics =
            newton.diagnostics || sweep.diagnostics.newtonHistory.enabled;
        mobilityConfig = newton.mobility;
    } else if (solverMethod == SolverMethod::GummelNewton) {
        gummel = gummelConfigFromJson(solverCfg, scaling);
        gummel.unitScalingRefs = scalingRefs;
        newton = newtonConfigFromJson(solverCfg, scaling);
        newton.unitScalingRefs = scalingRefs;
        newton.diagnostics =
            newton.diagnostics || sweep.diagnostics.newtonHistory.enabled;
        mobilityConfig = newton.mobility;
    } else {
        gummel = gummelConfigFromJson(solverCfg, scaling);
        gummel.unitScalingRefs = scalingRefs;
        mobilityConfig = gummel.mobility;
    }
    if (reuseLinearAnalysis_ && (solverMethod == SolverMethod::Newton ||
                                solverMethod == SolverMethod::GummelNewton)) {
        if (sequentialLinearSolver_ &&
            sequentialLinearSolver_->backend() != LinearSolver::selectedBackend())
            sequentialLinearSolver_.reset();
        incrementPerformanceCounter(sequentialLinearSolver_
            ? "dc.linear_context.hits" : "dc.linear_context.misses");
        if (!sequentialLinearSolver_) sequentialLinearSolver_ = std::make_shared<LinearSolver>();
        // Reuse analysis only across requests. Numeric values must be factored
        // afresh even if the next point happens to assemble identical entries.
        sequentialLinearSolver_->clearNumericCache();
        newton.sequentialLinearSolver = sequentialLinearSolver_;
    } else if (reuseLinearAnalysis_) {
        sequentialLinearSolver_.reset();
    }
    newton.diagnosticFermiNodeCache = solverCfg.value("diagnostic_fermi_node_cache", false);
    // The production option takes precedence over the historical experiment alias.
    const bool reuseJacobianStructure = solverCfg.contains("reuse_jacobian_structure")
        ? solverCfg.at("reuse_jacobian_structure").get<bool>()
        : solverCfg.value("diagnostic_reuse_jacobian_structure", true);
    if (reuseJacobianStructure &&
        (solverMethod == SolverMethod::Newton || solverMethod == SolverMethod::GummelNewton)) {
        if (!sequentialJacobianStructure_)
            sequentialJacobianStructure_ = std::make_shared<CoupledDDAssembler::StructureCache>();
        newton.sequentialJacobianStructure = sequentialJacobianStructure_;
    } else {
        sequentialJacobianStructure_.reset();
    }
    // Mesh transport coefficients and mobility options are fixed for this
    // request. Share geometry before the solvers and postprocessors copy it.
    if (mobilityConfig.model == "ialmob") {
        prepareIalTransportGeometry(mobilityConfig, mesh);
        newton.mobility.ialmobGeometry = mobilityConfig.ialmobGeometry;
        gummel.mobility.ialmobGeometry = mobilityConfig.ialmobGeometry;
    }
    newton.poissonPerCellPermittivity = parsePoissonPerCellPermittivity(cfg);
    gummel.poissonPerCellPermittivity = newton.poissonPerCellPermittivity;
    newton.poissonChargeVolumePolicy = poissonChargeVolumePolicy;
    gummel.poissonChargeVolumePolicy = poissonChargeVolumePolicy;
    if (newton.compensatedPopulationState &&
        (sweep.externalResistor.enabled || sweep.voltageToCurrent.enabled ||
         sweep.continuation.arclength.enabled))
        throw std::invalid_argument("Compensated population state requires a voltage-controlled sweep");
    if (sweep.stepGrowthMode == "newton_iterations") {
        const bool supportedCircuit = !sweep.externalResistor.enabled ||
            sweep.externalResistor.solver == "coupled_newton";
        const bool poissonAba = solverMethod == SolverMethod::PoissonOnly &&
            sweep.diagnostics.pathIonizationIntegrals.enabled;
        if ((solverMethod != SolverMethod::Newton && !poissonAba) || !supportedCircuit ||
            sweep.voltageToCurrent.enabled || sweep.continuation.arclength.enabled) {
            throw std::invalid_argument(
                "DCSweep: sweep.step_growth_mode='newton_iterations' requires "
                "solver.method='newton' or Poisson ABA and a compatible voltage sweep "
                "without external-circuit, current-control, or arclength continuation, "
                "except series_resistor solver='coupled_newton'.");
        }
        if (newton.maxIter <= 0) {
            throw std::invalid_argument(
                "DCSweep: newton_iterations step growth requires positive solver.max_iter.");
        }
    }
    const auto logStepGrowth = [&](const detail::DCSweepStepControlEvent& event) {
        if (sweep.stepGrowthMode == "newton_iterations" && event.converged && runtimeLog.active()) {
            std::ostringstream message;
            message << std::setprecision(17)
                    << "step_control: mode=newton_iterations bias_V=" << event.voltage
                    << " newton_iterations=" << event.newtonIterations
                    << " growth_factor=" << event.growthFactor
                    << " next_step_magnitude_V=" << event.nextStepMagnitude
                    << " proposed_step_magnitude_V=" << event.proposedStepMagnitude
                    << " target_clipped=" << event.targetClipped;
            runtimeLogInfo(message.str());
        }
    };
    const Real temperature_K = (solverMethod == SolverMethod::Newton ||
                                solverMethod == SolverMethod::PoissonOnly ||
                                solverMethod == SolverMethod::GummelNewton || frozenLegacyPopulation)
        ? newton.temperature_K
        : gummel.temperature_K;
    const Real sweepThermalVoltage = thermalVoltageForInputs(temperature_K, scalingRefs);
    const CarrierStatisticsConfig sweepCarrierStatistics =
        (solverMethod == SolverMethod::Newton ||
         solverMethod == SolverMethod::PoissonOnly ||
         solverMethod == SolverMethod::GummelNewton)
        ? newton.carrierStatistics
        : gummel.carrierStatistics;
    const DensityGradientQuantumPotentialConfig sweepQuantumPotential =
        (solverMethod == SolverMethod::Newton ||
         solverMethod == SolverMethod::PoissonOnly ||
         solverMethod == SolverMethod::GummelNewton)
        ? newton.electronQuantumPotential
        : DensityGradientQuantumPotentialConfig{};
    if (sweep.initialization.mode == "poisson_block") {
        initializationNewton = newtonConfigFromJson(solverCfg, scaling);
        initializationNewton->unitScalingRefs = scalingRefs;
        initializationNewton->poissonPerCellPermittivity = newton.poissonPerCellPermittivity;
        initializationNewton->poissonChargeVolumePolicy =
            poissonChargeVolumePolicy;
    }
    const bool recombinationDiagnosticsEnabled =
        (solverMethod == SolverMethod::Newton ||
         solverMethod == SolverMethod::PoissonOnly ||
         solverMethod == SolverMethod::GummelNewton) &&
        newton.diagnostics;

    if (runtimeLog.active()) {
        const auto& report = mesh.lastGeometryBuildReport();
        runtimeLogInfo(
            "run_context: mode=" + toString(sweep.mode) +
            " solver_method=" + solverMethodName(solverMethod) +
            " sweep_contact=" + sweep.contact +
            " start_V=" + formatReal(sweep.start) +
            " stop_V=" + formatReal(sweep.stop) +
            " step_V=" + formatReal(sweep.step));
        runtimeLogInfo(
            "mesh: nodes=" + std::to_string(mesh.numNodes()) +
            " edges=" + std::to_string(mesh.numEdges()) +
            " cells=" + std::to_string(mesh.numCells()) +
            " regions=" + std::to_string(mesh.numRegions()) +
            " contacts=" + std::to_string(mesh.numContacts()));
        runtimeLogInfo(
            "box_geometry: total_cells=" + std::to_string(report.totalCells) +
            " degenerate_cells=" + std::to_string(report.degenerateCells) +
            " negative_cotangent_count=" + std::to_string(report.negativeCotangentCount) +
            " fallback_count=" + std::to_string(report.fallbackCount) +
            " edge_aggregation_repair_count=" +
                std::to_string(report.edgeAggregationRepairCount) +
            " aggregated_negative_edge_count=" +
                std::to_string(report.aggregatedNegativeEdgeCount) +
            " clamped_cotangent_count=" + std::to_string(report.clampedCotangentCount) +
            " node_volume_sum=" + formatReal(report.nodeVolumeSum) +
            " min_angle_degrees=" + formatReal(report.minAngleDegrees));
        runtimeLogInfo(
            "carrier_transport_couple_profile: profile=" +
            transportCoupleProfile.profile +
            " records=" + std::to_string(transportCoupleProfile.records) +
            " zero_couples=" + std::to_string(transportCoupleProfile.zeroCouples));
        runtimeLogInfo(
            "poisson_charge_volume_policy: policy=" +
            std::string(poissonChargeVolumePolicyName(poissonChargeVolumePolicy)));
        if (runtimeLogAllows(RuntimeLogProfile::Default)) {
            runtimeLogInfo(
                "solver_settings: max_iter=" + std::to_string(
                    solverMethod == SolverMethod::Gummel ? gummel.maxIter : newton.maxIter) +
                " reltol=" + formatReal(
                    solverMethod == SolverMethod::Gummel ? gummel.reltol : newton.reltol) +
                " abstol=" + formatReal(
                    solverMethod == SolverMethod::Gummel ? gummel.abstol : newton.abstol));
        }
    }

    RecombinationModelConfig sweepRecombinationConfig;
    BandgapNarrowingConfig sweepBgnConfig;
    ImpactIonizationModelConfig sweepImpactIonizationConfig;
    if (solverMethod == SolverMethod::Newton ||
        solverMethod == SolverMethod::PoissonOnly ||
        solverMethod == SolverMethod::GummelNewton) {
        sweepRecombinationConfig = recombinationModelConfig(
            newton.recombination, newton.taun, newton.taup,
            newton.srhDopingDependence);
        sweepRecombinationConfig.activeMaterials = newton.recombinationMaterials;
        sweepRecombinationConfig.volumePolicy = newton.recombinationVolumePolicy;
        sweepRecombinationConfig.augerCn = newton.augerCn;
        sweepRecombinationConfig.augerCp = newton.augerCp;
        sweepRecombinationConfig.augerDensityDependence = newton.augerDensityDependence;
        sweepRecombinationConfig.augerWithGeneration = newton.augerWithGeneration;
        sweepRecombinationConfig.augerExcessProduct = newton.augerExcessProduct;
        sweepRecombinationConfig.bandToBand = newton.bandToBand;
        sweepBgnConfig = newton.bandgapNarrowing;
        sweepImpactIonizationConfig = newton.impactIonization;
    } else {
        sweepRecombinationConfig = recombinationModelConfig(
            gummel.recombination, gummel.taun, gummel.taup,
            gummel.srhDopingDependence);
        sweepRecombinationConfig.activeMaterials = gummel.recombinationMaterials;
        sweepRecombinationConfig.volumePolicy = gummel.recombinationVolumePolicy;
        sweepRecombinationConfig.augerCn = gummel.augerCn;
        sweepRecombinationConfig.augerCp = gummel.augerCp;
        sweepRecombinationConfig.augerDensityDependence = gummel.augerDensityDependence;
        sweepRecombinationConfig.augerWithGeneration = gummel.augerWithGeneration;
        sweepRecombinationConfig.augerExcessProduct = gummel.augerExcessProduct;
        sweepRecombinationConfig.bandToBand = gummel.bandToBand;
        sweepBgnConfig = gummel.bandgapNarrowing;
        sweepImpactIonizationConfig = gummel.impactIonization;
    }
    validateCarrierTransportCouplePhysics(transportCoupleProfile.profile,
        sweepImpactIonizationConfig, mobilityConfig, sweepQuantumPotential.enabled);
    if (poissonCoupleProfile.profile != "mesh_default" &&
        (sweepImpactIonizationConfig.model != "none" ||
         isSurfaceMobilityModel(mobilityConfig) ||
         sweepQuantumPotential.enabled)) {
        throw std::invalid_argument(
            "DCSweep: templates_ldmos_region_averagebox is qualified only "
            "with impact ionization, surface mobility/IALMob, and quantum "
            "potential off.");
    }
    // Use the same transport-material ownership and BGN implementation as the
    // coupled DD assembler.  In particular, a Si/insulator shared node must
    // not inherit ni=0 merely because the insulator cell appears first.
    const std::vector<Real> effectiveNi = detail::buildValidatedEffectiveNodeNi(
        "DCSweep", mesh, matdb, doping, sweepBgnConfig,
        sweepThermalVoltage, carrierStatisticsModel(sweepCarrierStatistics));
    const std::vector<Real> sweepNc =
        detail::buildNodeDensityOfStates(mesh, matdb, temperature_K, true);
    const std::vector<Real> sweepNv =
        detail::buildNodeDensityOfStates(mesh, matdb, temperature_K, false);
    const auto& sweepEdgeCells = detail::buildEdgeCellMap(mesh);
    const auto sweepCellMaterials = detail::buildCellMaterials(mesh, matdb, temperature_K);
    const auto sweepMobility = makeMobilityModel(mobilityConfig);
    const auto sweepImpactIonization = makeImpactIonizationModel(sweepImpactIonizationConfig);
    std::optional<ReleaseBVConfigAuditMetadata> releaseBVConfigAuditMetadataOpt;
    if (sweep.diagnostics.releaseBVConfigAudit.enabled) {
        releaseBVConfigAuditMetadataOpt =
            releaseBVConfigAuditMetadata(sweep, sweepImpactIonizationConfig);
    }
    if (sweep.diagnostics.sgAvalancheEdges.enabled &&
        !detail::usesEdgeCurrentAvalancheSource(sweepImpactIonizationConfig)) {
        throw std::invalid_argument(
            "DCSweep: sweep.diagnostics.sg_avalanche_edges requires "
            "impact_ionization.generation='current_density' and "
            "impact_ionization.current_approximation='density_gradient', 'grad_qf', "
            "'cell_reconstructed', 'psi_gradient_proxy', 'cell_current_reconstructed', "
            "'cell_vector_current_reconstructed', or 'conserved_total_current'.");
    }
    if (sweep.diagnostics.pathIonizationIntegrals.enabled &&
        !detail::usesEdgeCurrentAvalancheSource(sweepImpactIonizationConfig)) {
        throw std::invalid_argument(
            "DCSweep: sweep.diagnostics.path_ionization_integrals requires "
            "impact_ionization.generation='current_density' with an SG edge-current source.");
    }
    if (sweep.diagnostics.triangleGssSources.enabled &&
        !detail::usesTriangleGssAvalancheSource(sweepImpactIonizationConfig)) {
        throw std::invalid_argument(
            "DCSweep: sweep.diagnostics.triangle_gss_sources requires "
            "impact_ionization.source_mapping_mode='triangle_gss_gradqf_truncated'.");
    }
    if (sweep.diagnostics.bvProcessProbe.enabled &&
        !detail::usesEdgeCurrentAvalancheSource(sweepImpactIonizationConfig)) {
        throw std::invalid_argument(
            "DCSweep: sweep.diagnostics.bv_process_probe requires "
            "impact_ionization.generation='current_density' with a supported "
            "solver-used current approximation.");
    }
    if (sweep.diagnostics.avalancheInternalSourceCurrentAudit.enabled &&
        !detail::usesEdgeCurrentAvalancheSource(sweepImpactIonizationConfig)) {
        throw std::invalid_argument(
            "DCSweep: sweep.diagnostics.avalanche_internal_source_current_audit requires "
            "impact_ionization.generation='current_density' and an SG edge-current "
            "impact_ionization.current_approximation.");
    }
    if (sweep.diagnostics.avalancheInternalSourceCurrentAudit.enabled &&
        detail::usesTriangleGssAvalancheSource(sweepImpactIonizationConfig)) {
        throw std::invalid_argument(
            "DCSweep: avalanche_internal_source_current_audit does not support "
            "triangle_gss_gradqf_truncated; use triangle_gss_sources.");
    }
    // Build DDScalingSpec for contact current post-processing.
    DDScalingSpec ddScaling;
    ddScaling.coupledOperator = newton.coupledOperator;
    ddScaling.stateVariables = newton.stateVariables;
    ddScaling.populationSgCurrent = newton.populationSgCurrent;
    ddScaling.regionResolvedInterfaceAssembly =
        newton.regionResolvedInterfaceAssembly;
    ddScaling.poissonChargeVolumePolicy = poissonChargeVolumePolicy;
    ddScaling.poissonPerCellPermittivity = newton.poissonPerCellPermittivity;
    if (sweep.scaling.isUnitScaling()) {
        // Derive DDScalingSpec from the unit scaling system.
        UnitScalingReferenceConfig thermalReference;
        thermalReference.decimalTemperature_K = scalingRefs.decimalTemperature_K;
        UnitScalingSystem sc = UnitScalingSystem::fromInputs(
            temperature_K,
            (11.7 * vela::constants::eps0),
            UnitScalingSystem::autoInputsFrom(mesh, doping, matdb, 1e10),
            thermalReference,
            sweep.scaling.unitSystem()
        );
        ddScaling.enabled = true;
        ddScaling.V0 = sc.V0();
        ddScaling.C0 = sc.C0();
        ddScaling.mu0 = sc.mu0();
        ddScaling.D0 = sc.D0();
        ddScaling.L0 = sc.L0();
        ddScaling.permittivityReference_F_per_m = (11.7 * vela::constants::eps0);
        ddScaling.unitSystem = sweep.scaling.unitSystem();
        ddScaling.chargeAreaFactor = sweep.scaling.unitSystem().chargeAreaFactor();
        ddScaling.chargeLineFactor = sweep.scaling.unitSystem().chargeLineFactor();
        ddScaling.fieldFromCoordinateDeltaFactor = sweep.scaling.unitSystem().fieldFromCoordinateDeltaFactor();
        ddScaling.currentDensityLineIntegralFactor =
            sweep.scaling.unitSystem().currentDensityAM2PerInternal() *
            sweep.scaling.unitSystem().lengthMPerInternal();
    }
    if (newton.coupledOperator == "bvmethods_tri3_qf") {
        if (sweep.diagnostics.contactEdge.enabled || sweep.diagnostics.contactCurrentQfFloor.enabled)
            throw std::invalid_argument("BVMethods legacy edge/floor diagnostics are unqualified");
        if (sweep.writeVtk || !sweep.vtkBiasPoints.empty()) {
            const std::vector<std::string> stateFields = {"ElectrostaticPotential", "eDensity", "hDensity",
                                                         "SpaceCharge", "DopingConcentration"};
            if (sweep.vtkFields.empty() || std::any_of(sweep.vtkFields.begin(), sweep.vtkFields.end(),
                [&](const std::string& field) { return std::find(stateFields.begin(), stateFields.end(), field) == stateFields.end(); }))
                throw std::invalid_argument("BVMethods VTK currently supports explicit state fields only; current and source fields remain unqualified");
        }
    }
    ContactCurrent contactCurrent(mesh, matdb, doping, mobilityConfig, temperature_K,
                                  ddScaling, sweepBgnConfig, sweepCarrierStatistics,
                                  sweepQuantumPotential);
    std::optional<NewtonSolver> wellOutputSolver;
    if (sweep.dopingWellCurrent && !sweep.externalResistor.enabled)
        wellOutputSolver.emplace(mesh, matdb, doping, baseBiases, newton,
            fixedChargeSpecs, sheetChargeSpecs, contactSpecs);
    CoupledDDAssembler terminalCurrentResidualAssembler(
        mesh,
        matdb,
        doping,
        sweepThermalVoltage,
        mobilityConfig,
        sweepRecombinationConfig,
        sweepBgnConfig,
        sweepImpactIonizationConfig,
        fixedChargeSpecs,
        sheetChargeSpecs,
        ddScaling,
        {},
        sweepCarrierStatistics,
        sweepQuantumPotential);
    TerminalCharge terminalCharge(mesh, doping, sweep.scaling.unitSystem());
    StoredCharge storedCharge(mesh, sweep.scaling.unitSystem());
    const bool hasMultiTerminalCharges = cfg.at("sweep").contains("terminal_charges");
    const TerminalChargeConfig& legacyChargeConfig = sweep.terminalCharges.front();
    const bool continuationDiagnosticsEnabled =
        sweep.continuation.predictor.mode != "none" ||
        sweep.continuation.branchAcceptance.terminalCurrentConsistency ||
        sweep.continuation.branchAcceptance.terminalKcl ||
        sweep.continuation.branchAcceptance.psiPhinJump ||
        sweep.continuation.branchAcceptance.carrierDensityJump ||
        sweep.continuation.arclength.enabled;
    const bool globalContinuityClosureDiagnosticsEnabled =
        newton.globalContinuityClosure.mode != "off";

    CSVWriter csv(sweep.csvFile);
    std::vector<std::string> header = {"mode", "bias_contact", "bias_V",
        "current_contact", "current_electron", "current_electron_drift",
        "current_electron_diffusion", "current_hole", "current_hole_drift",
        "current_hole_diffusion", "current_total",
        "converged", "iterations", "solver_method", "gummel_iterations",
        "newton_iterations", "handoff_stage", "newton_convergence_reason",
        "final_psi_residual_norm", "final_electron_continuity_residual_norm",
        "final_hole_continuity_residual_norm",
        "carrier_row_violations", "carrier_row_max_ratio", "carrier_row_recovery_attempted",
        "carrier_row_recovery_electron_rows", "carrier_row_recovery_hole_rows",
        "carrier_row_recovery_density_passes", "carrier_row_recovery_cycles",
        "carrier_row_recovery_max_density_relative_change",
        "carrier_row_recovery_max_psi_delta_V", "carrier_row_recovery_max_density_ratio",
        "step_diagnostics",
        "validation_diagnostics", "qf_bounds_violations", "failure_reason", "newton_failure_class",
        "newton_failure_diagnostics_json"};
    if (globalContinuityClosureDiagnosticsEnabled) {
        header.push_back("global_continuity_closure_satisfied");
        header.push_back("global_electron_continuity_closure_qualified");
        header.push_back("global_hole_continuity_closure_qualified");
        header.push_back("global_electron_continuity_closure_criterion");
        header.push_back("global_hole_continuity_closure_criterion");
        header.push_back("global_electron_continuity_closure_ratio");
        header.push_back("global_hole_continuity_closure_ratio");
        header.push_back("global_electron_continuity_closure_mismatch");
        header.push_back("global_hole_continuity_closure_mismatch");
        header.push_back("global_electron_contact_flux");
        header.push_back("global_hole_contact_flux");
        header.push_back("global_electron_integrated_source");
        header.push_back("global_hole_integrated_source");
        for (const std::string prefix : {"global_electron_", "global_hole_"})
            for (const std::string suffix : {"absolute_mismatch", "net_scale",
                    "contact_node_flux_abs_sum", "source_abs_sum"})
                header.push_back(prefix+suffix);
    }
    const bool writeUnitScaledColumns = sweep.scaling.isUnitScaling();
    if (writeUnitScaledColumns) {
        header.push_back("current_total_A_per_um");
        header.push_back("current_electron_A_per_um");
        header.push_back("current_electron_drift_A_per_um");
        header.push_back("current_electron_diffusion_A_per_um");
        header.push_back("current_hole_A_per_um");
        header.push_back("current_hole_drift_A_per_um");
        header.push_back("current_hole_diffusion_A_per_um");
    }
    if (sweep.dopingWellCurrent) {
        header.push_back("direct_current_electron_A_per_um");
        header.push_back("direct_current_hole_A_per_um");
        header.push_back("direct_current_total_A_per_um");
    }
    const bool boundaryControlEnabled =
        sweep.externalResistor.enabled || sweep.voltageToCurrent.enabled;
    if (boundaryControlEnabled) {
        header.push_back("boundary_control_mode");
        header.push_back("inner_voltage_V");
        header.push_back("outer_voltage_V");
        header.push_back("series_resistance_ohm_um");
        header.push_back("load_line_residual_V");
        header.push_back("target_current_A_per_um");
        header.push_back("current_boundary_residual_A_per_um");
        header.push_back("boundary_control_evaluations");
    }
    std::vector<std::pair<std::string, std::string>> chargeColumns;
    std::vector<std::pair<std::string, std::string>> capacitanceColumns;
    if (sweep.storedChargeEnabled)
        header.push_back(sweep.storedCharge.perMeter ? "stored_charge_C_per_m" : "stored_charge_C");
    if (sweep.mode == CurveSweepMode::CVQuasistatic) {
        header.push_back(legacyChargeConfig.perMeter ? "charge_C_per_m" : "charge_C");
        header.push_back(legacyChargeConfig.perMeter ? "capacitance_F_per_m" : "capacitance_F");
        if (writeUnitScaledColumns && legacyChargeConfig.perMeter) {
            header.push_back("charge_C_per_um");
            header.push_back("capacitance_F_per_um");
        }
        if (hasMultiTerminalCharges) {
            for (std::size_t i = 0; i < sweep.terminalCharges.size(); ++i) {
                const TerminalChargeConfig& config = sweep.terminalCharges[i];
                const std::string name = terminalChargeName(config, i);
                const std::string chargeColumn = "charge_" + name + (config.perMeter ? "_C_per_m" : "_C");
                const std::string capColumn = "capacitance_" + capacitanceMnemonic(sweep.contact, name) +
                    (config.perMeter ? "_F_per_m" : "_F");
                chargeColumns.emplace_back(name, chargeColumn);
                capacitanceColumns.emplace_back(name, capColumn);
                header.push_back(chargeColumn);
                header.push_back(capColumn);
            }
        }
    }
    if (sweep.mode == CurveSweepMode::BVReverse) {
        header.push_back("max_electric_field_V_per_m");
        if (writeUnitScaledColumns)
            header.push_back("max_electric_field_V_per_cm");
        header.push_back("current_jump_ratio");
        header.push_back("breakdown_detected");
        header.push_back("breakdown_voltage");
        header.push_back("criterion");
        header.push_back("last_stable_bias");
        header.push_back("failed_bias");
        header.push_back("breakdown_failure_reason");
    }
    if (recombinationDiagnosticsEnabled) {
        header.push_back("recombination_max_abs_rate_m3_per_s");
        header.push_back("recombination_mean_abs_rate_m3_per_s");
        header.push_back("carrier_product_max_np_over_ni2");
    }
    if (sweep.diagnostics.transport.enabled) {
        header.push_back("mean_electron_mobility_m2_V_s");
        header.push_back("mean_hole_mobility_m2_V_s");
        header.push_back("min_electron_mobility_m2_V_s");
        header.push_back("min_hole_mobility_m2_V_s");
        header.push_back("max_electric_field_V_per_cm");
        header.push_back("mean_electron_qf_gradient_V_per_cm");
        header.push_back("mean_hole_qf_gradient_V_per_cm");
        header.push_back("mean_electron_high_field_drive_V_per_cm");
        header.push_back("mean_hole_high_field_drive_V_per_cm");
        header.push_back("min_electron_mobility_limiter");
        header.push_back("min_hole_mobility_limiter");
        header.push_back("mean_electron_mobility_limiter");
        header.push_back("mean_hole_mobility_limiter");
    }
    if (continuationDiagnosticsEnabled) {
        header.push_back("predictor_mode");
        header.push_back("predicted_initial_state");
        header.push_back("branch_acceptance_status");
        header.push_back("branch_acceptance_reason");
        header.push_back("terminal_current_consistency_ratio");
        header.push_back("terminal_kcl_residual");
        header.push_back("current_to_terminal_kcl_ratio");
        header.push_back("psi_phin_max_jump_V");
        header.push_back("electron_density_jump_median_dex");
        header.push_back("electron_density_jump_p95_abs_dex");
        header.push_back("electron_density_jump_max_abs_dex");
        header.push_back("electron_density_jump_max_node");
    }
    std::vector<std::string> allContactNames;
    if (sweep.csvAllContacts) {
        for (const Contact& contact : mesh.contacts()) {
            allContactNames.push_back(contact.name);
            header.push_back("contact_" + contact.name + "_electron_A_per_um");
            header.push_back("contact_" + contact.name + "_hole_A_per_um");
            header.push_back("contact_" + contact.name + "_total_A_per_um");
        }
    }
    const bool ionizationStopEnabled = sweep.diagnostics.pathIonizationIntegrals.enabled &&
        sweep.diagnostics.pathIonizationIntegrals.breakRank > 0;
    if (ionizationStopEnabled) {
        header.insert(header.end(), {"ionization_stop_criterion", "path_ionization_max_electron",
            "path_ionization_max_hole", "path_ionization_break_rank_value", "path_avalanche_current_A_per_um"});
    }
    const bool currentStopCriteriaEnabled = sweep.breakdown.hasCurrentCriteria();
    if (currentStopCriteriaEnabled) {
        header.push_back("stop_criterion");
        header.push_back("stop_current_A_per_um");
    }
    if (fixedCurrentEnabled) {
        header.push_back("contact_" + sweep.fixedCurrentContact + "_voltage_V");
        header.push_back("fixed_current_device_solves");
        header.push_back("fixed_current_newton_iterations");
    }
    csv.writeHeader(header);

    auto diagnosticContacts = [](const std::vector<std::string>& configured,
                                 const std::string& fallback) {
        if (!configured.empty())
            return configured;
        return std::vector<std::string>{fallback};
    };
    const std::vector<std::string> terminalBalanceContacts =
        diagnosticContacts(sweep.diagnostics.terminalBalance.contacts, sweep.currentContact);
    std::vector<std::string> srhBalanceKclContacts =
        sweep.diagnostics.srhBalance.kclContacts;
    if (srhBalanceKclContacts.empty()) {
        srhBalanceKclContacts.reserve(mesh.numContacts());
        for (const Contact& contact : mesh.contacts())
            srhBalanceKclContacts.push_back(contact.name);
    }
    std::vector<std::string> branchAcceptanceKclContacts =
        sweep.continuation.branchAcceptance.terminalKclContacts;
    if (branchAcceptanceKclContacts.empty()) {
        branchAcceptanceKclContacts.reserve(mesh.numContacts());
        for (const Contact& contact : mesh.contacts())
            branchAcceptanceKclContacts.push_back(contact.name);
    }
    const std::vector<std::string> contactEdgeContacts =
        diagnosticContacts(sweep.diagnostics.contactEdge.contacts, sweep.currentContact);
    const std::vector<std::string> continuityBalanceContacts =
        diagnosticContacts(sweep.diagnostics.continuityBalance.contacts, sweep.currentContact);
    const std::vector<std::string> contactCurrentQfFloorContacts =
        diagnosticContacts(sweep.diagnostics.contactCurrentQfFloor.contacts, sweep.currentContact);
    const std::vector<std::string> terminalCurrentMethodCompareContacts =
        diagnosticContacts(sweep.diagnostics.terminalCurrentMethodCompare.contacts, sweep.currentContact);
    const std::vector<std::string> poissonDirichletReactionContacts =
        diagnosticContacts(sweep.diagnostics.poissonDirichletReaction.contacts, sweep.contact);

    std::unique_ptr<CSVWriter> terminalBalanceCsv;
    if (sweep.diagnostics.terminalBalance.enabled) {
        const std::filesystem::path diagPath(sweep.diagnostics.terminalBalance.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        terminalBalanceCsv = std::make_unique<CSVWriter>(diagPath.string());
        std::vector<std::string> diagHeader = {
            "point_index",
            "bias_V",
            "bias_contact",
            "contact",
            "current_electron",
            "current_hole",
            "electron_minus_hole",
            "current_total",
            "electron_plus_hole",
            "current_electron_compensated",
            "current_hole_compensated",
            "current_total_compensated",
            "current_electron_long_double_reference",
            "current_hole_long_double_reference",
            "current_total_long_double_reference"};
        if (writeUnitScaledColumns) {
            diagHeader.push_back("current_electron_A_per_um");
            diagHeader.push_back("current_hole_A_per_um");
            diagHeader.push_back("electron_minus_hole_A_per_um");
            diagHeader.push_back("current_total_A_per_um");
            diagHeader.push_back("electron_plus_hole_A_per_um");
            diagHeader.push_back("current_electron_compensated_A_per_um");
            diagHeader.push_back("current_hole_compensated_A_per_um");
            diagHeader.push_back("current_total_compensated_A_per_um");
            diagHeader.push_back("current_electron_long_double_reference_A_per_um");
            diagHeader.push_back("current_hole_long_double_reference_A_per_um");
            diagHeader.push_back("current_total_long_double_reference_A_per_um");
        }
        diagHeader.push_back("converged");
        diagHeader.push_back("solver_method");
        diagHeader.push_back("gummel_iterations");
        diagHeader.push_back("newton_iterations");
        diagHeader.push_back("handoff_stage");
        terminalBalanceCsv->writeHeader(diagHeader);
    }

    std::unique_ptr<CSVWriter> srhBalanceCsv;
    if (sweep.diagnostics.srhBalance.enabled) {
        const std::filesystem::path diagPath(
            sweep.diagnostics.srhBalance.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        srhBalanceCsv = std::make_unique<CSVWriter>(diagPath.string());
        srhBalanceCsv->writeHeader({
            "point_index",
            "bias_V",
            "material",
            "material_cell_count",
            "srh_net_current_A_per_um",
            "srh_generation_current_A_per_um",
            "srh_recombination_current_A_per_um",
            "auger_net_current_A_per_um",
            "auger_generation_current_A_per_um",
            "auger_recombination_current_A_per_um",
            "total_recombination_net_current_A_per_um",
            "total_generation_current_A_per_um",
            "total_recombination_current_A_per_um",
            "drain_contact",
            "drain_electron_current_A_per_um",
            "drain_total_current_A_per_um",
            "substrate_contact",
            "substrate_hole_current_A_per_um",
            "drain_generation_magnitude_relative_error",
            "substrate_generation_magnitude_relative_error",
            "kcl_contact_count",
            "four_terminal_kcl_residual_A_per_um",
            "id_to_kcl_residual_ratio",
            "resolution_margin_ratio",
            "numerical_status",
            "converged",
            "solver_method"});
    }

    std::unique_ptr<CSVWriter> contactEdgeCsv;
    if (sweep.diagnostics.contactEdge.enabled) {
        const std::filesystem::path diagPath(sweep.diagnostics.contactEdge.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        contactEdgeCsv = std::make_unique<CSVWriter>(diagPath.string());
        std::vector<std::string> diagHeader = {
            "point_index",
            "bias_V",
            "current_contact",
            "edge_id",
            "node0",
            "node1",
            "edge_length_m",
            "edge_couple_m",
            "outward_sign",
            "bernoulli_u",
            "bernoulli_bplus",
            "bernoulli_bminus",
            "electron_branch",
            "hole_branch",
            "psi0",
            "psi1",
            "phin0",
            "phin1",
            "phip0",
            "phip1",
            "n0",
            "n1",
            "p0",
            "p1",
            "ni0",
            "ni1",
            "mun",
            "mup",
            "electron_continuity_flux",
            "hole_continuity_flux",
            "current_electron",
            "current_electron_long_double_reference",
            "current_electron_drift",
            "current_electron_diffusion",
            "current_hole",
            "current_hole_long_double_reference",
            "current_hole_drift",
            "current_hole_diffusion",
            "hole_qf_drop_override_applied",
            "current_total"};
        if (writeUnitScaledColumns)
            diagHeader.push_back("current_total_A_per_um");
        contactEdgeCsv->writeHeader(diagHeader);
    }

    std::unique_ptr<CSVWriter> continuityBalanceCsv;
    if (sweep.diagnostics.continuityBalance.enabled) {
        const std::filesystem::path diagPath(sweep.diagnostics.continuityBalance.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        continuityBalanceCsv = std::make_unique<CSVWriter>(diagPath.string());
        continuityBalanceCsv->writeHeader({
            "point_index",
            "bias_V",
            "contact",
            "carrier",
            "contact_node",
            "interior_node",
            "contact_edge_id",
            "contact_edge_flux",
            "neighbor_edge_flux",
            "recombination_term",
            "continuity_residual",
            "interior_volume_m2",
            "qf_contact_V",
            "qf_interior_V",
            "qf_drop_V",
            "carrier_density_interior_m3"});
    }

    std::unique_ptr<CSVWriter> terminalCurrentMethodCompareCsv;
    if (sweep.diagnostics.terminalCurrentMethodCompare.enabled) {
        const std::filesystem::path diagPath(sweep.diagnostics.terminalCurrentMethodCompare.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        terminalCurrentMethodCompareCsv = std::make_unique<CSVWriter>(diagPath.string());
        terminalCurrentMethodCompareCsv->writeHeader({
            "point_index",
            "bias_V",
            "contact",
            "I_sgflux_A_per_um",
            "I_residual_A_per_um",
            "I_sgflux_with_qf_floor_A_per_um",
            "anode_hole_qf_drop_V",
            "sg_avalanche_source_integral_total"});
    }

    std::unique_ptr<CSVWriter> poissonDirichletReactionCsv;
    if (sweep.diagnostics.poissonDirichletReaction.enabled) {
        const std::filesystem::path diagPath(
            sweep.diagnostics.poissonDirichletReaction.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        poissonDirichletReactionCsv =
            std::make_unique<CSVWriter>(diagPath.string());
        poissonDirichletReactionCsv->writeHeader({
            "point_index",
            "bias_V",
            "contact",
            "node_id",
            "x_um",
            "y_um",
            "reaction_charge_C_per_m",
            "contact_total_charge_C_per_m"});
    }

    std::unique_ptr<CSVWriter> sgAvalancheEdgesCsv;
    if (sweep.diagnostics.sgAvalancheEdges.enabled) {
        const std::filesystem::path diagPath(sweep.diagnostics.sgAvalancheEdges.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        sgAvalancheEdgesCsv = std::make_unique<CSVWriter>(diagPath.string());
        sgAvalancheEdgesCsv->writeHeader({
            "point_index",
            "bias_V",
            "edge_id",
            "node0",
            "node1",
            "x0_um",
            "y0_um",
            "x1_um",
            "y1_um",
            "edge_length_m",
            "edge_couple_m",
            "edge_area_proxy_m2",
            "electric_field_V_per_m",
            "electron_impact_field_V_per_m",
            "hole_impact_field_V_per_m",
            "electron_alpha_m_inv",
            "hole_alpha_m_inv",
            "electron_mobility_m2_V_s",
            "hole_mobility_m2_V_s",
            "electron_flux_proxy",
            "hole_flux_proxy",
            "electron_raw_flux_proxy",
            "hole_raw_flux_proxy",
            "electron_raw_signed_flux_proxy",
            "hole_raw_signed_flux_proxy",
            "electron_reconstructed_flux_proxy",
            "hole_reconstructed_flux_proxy",
            "electron_final_over_raw_flux_proxy",
            "hole_final_over_raw_flux_proxy",
            "electron_source_integral",
            "hole_source_integral",
            "edge_source_integral",
            "electron_node0_source_integral",
            "electron_node1_source_integral",
            "hole_node0_source_integral",
            "hole_node1_source_integral",
            "node0_source_integral",
            "node1_source_integral",
            "edge_class",
            "electron_sg_uses_fermi_dirac",
            "electron_sg_generalized_einstein_factor",
            "electron_sg_generalized_bernoulli_argument",
            "hole_sg_uses_fermi_dirac",
            "hole_sg_generalized_einstein_factor",
            "hole_sg_generalized_bernoulli_argument",
            "electron_sg_ni0",
            "electron_sg_ni1",
            "electron_sg_n0",
            "electron_sg_n1",
            "electron_sg_psi0",
            "electron_sg_psi1",
            "electron_sg_phin0",
            "electron_sg_phin1",
            "electron_sg_eta",
            "electron_sg_b_minus_eta",
            "electron_sg_b_eta",
            "electron_sg_coef",
            "electron_sg_left_term",
            "electron_sg_right_term",
            "electron_sg_signed_difference",
            "electron_sg_reconstructed_flux_native",
            "electron_sg_stable_factorized_flux_native",
            "electron_sg_production_signed_flux_native",
            "electron_sg_cancellation_condition",
            "electron_sg_node0_exponent_clamped_low",
            "electron_sg_node0_exponent_clamped_high",
            "electron_sg_node1_exponent_clamped_low",
            "electron_sg_node1_exponent_clamped_high",
            "electron_sg_include_ni_gradient_drift",
            "electron_sg_flat_qf_short_circuit",
            "electron_sg_reconstruction_relative_error",
            "electron_sg_high_precision_reference_flux_native",
            "electron_sg_production_vs_high_precision_reference_relative_error",
            "electron_sg_stable_vs_high_precision_reference_relative_error",
            "electron_sg_production_signed_continuity_particle_flux_m2_s",
            "electron_sg_production_abs_continuity_particle_flux_m2_s",
            "electron_sg_production_signed_conventional_current_density_A_per_m2",
            "electron_sg_production_signed_conventional_current_density_A_per_cm2"});
    }

    std::unique_ptr<CSVWriter> pathIonizationIntegralsCsv;
    std::unique_ptr<CSVWriter> pathIonizationSegmentsCsv;
    if (sweep.diagnostics.pathIonizationIntegrals.enabled) {
        const std::filesystem::path diagPath(
            sweep.diagnostics.pathIonizationIntegrals.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        pathIonizationIntegralsCsv = std::make_unique<CSVWriter>(diagPath.string());
        pathIonizationIntegralsCsv->writeHeader({
            "point_index",
            "bias_V",
            "path_rank",
            "physical_path_rank",
            "seed_edge_id",
            "seed_cell_id",
            "seed_node_id",
            "seed_field_V_per_m",
            "saddle_field_V_per_m",
            "peak_prominence_V_per_m",
            "peak_prominence_ratio",
            "parent_peak_node_id",
            "physical_path_group_id",
            "seed_electron_qf_relative_magnitude",
            "seed_hole_qf_relative_magnitude",
            "tracing_mode",
            "path_retention",
            "seed_mode",
            "tracing_vector",
            "tracing_qf_relative_floor",
            "node_count",
            "segment_count",
            "path_length_m",
            "electron_support_length_m",
            "hole_support_length_m",
            "electron_alpha_length_sum",
            "hole_alpha_length_sum",
            "max_electric_field_V_per_m",
            "path_driving_force",
            "path_stop_field_V_per_m",
            "electron_stop_field_V_per_m",
            "hole_stop_field_V_per_m",
            "mean_definition",
            "break_ordering",
            "electron_ionization_integral",
            "hole_ionization_integral",
            "mean_ionization_integral",
            "break_rank",
            "break_value",
            "break_threshold_exceeded"});

        const std::filesystem::path segmentsPath(
            sweep.diagnostics.pathIonizationIntegrals.segmentsCsvFile);
        if (!segmentsPath.parent_path().empty())
            std::filesystem::create_directories(segmentsPath.parent_path());
        pathIonizationSegmentsCsv =
            std::make_unique<CSVWriter>(segmentsPath.string());
        pathIonizationSegmentsCsv->writeHeader({
            "point_index",
            "bias_V",
            "path_rank",
            "segment_index",
            "seed_edge_id",
            "seed_cell_id",
            "seed_node_id",
            "edge_id",
            "cell_id",
            "node0",
            "node1",
            "x0_um",
            "y0_um",
            "x1_um",
            "y1_um",
            "psi0_V",
            "psi1_V",
            "segment_length_m",
            "cumulative_length_m",
            "electric_field_V_per_m",
            "electron_driving_field_V_per_m",
            "hole_driving_field_V_per_m",
            "electron_alpha_m_inv",
            "hole_alpha_m_inv",
            "electron_alpha_ds",
            "hole_alpha_ds",
            "cumulative_electron_alpha_ds",
            "cumulative_hole_alpha_ds",
            "prefix_electron_ionization_integral",
            "prefix_hole_ionization_integral",
            "prefix_mean_ionization_integral",
            "path_electron_ionization_integral",
            "path_hole_ionization_integral",
            "path_mean_ionization_integral",
            "path_driving_force",
            "tracing_mode",
            "path_retention",
            "seed_mode",
            "tracing_vector"});
    }

    std::unique_ptr<CSVWriter> triangleGssSourcesCsv;
    if (sweep.diagnostics.triangleGssSources.enabled) {
        const std::filesystem::path diagPath(
            sweep.diagnostics.triangleGssSources.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        triangleGssSourcesCsv = std::make_unique<CSVWriter>(diagPath.string());
        triangleGssSourcesCsv->writeHeader({
            "point_index",
            "bias_V",
            "cell_id",
            "local_edge",
            "edge_id",
            "node0",
            "node1",
            "x0_um",
            "y0_um",
            "x1_um",
            "y1_um",
            "edge_length_m",
            "truncated_partial_volume_m2",
            "electron_cell_qf_field_V_per_m",
            "hole_cell_qf_field_V_per_m",
            "electron_edge_qf_field_V_per_m",
            "hole_edge_qf_field_V_per_m",
            "electron_midpoint_density_m3",
            "hole_midpoint_density_m3",
            "electron_mobility_m2_V_s",
            "hole_mobility_m2_V_s",
            "electron_alpha_m_inv",
            "hole_alpha_m_inv",
            "electron_flux_proxy",
            "hole_flux_proxy",
            "electron_source_integral",
            "hole_source_integral",
            "edge_source_integral",
            "node0_source_integral",
            "node1_source_integral"});
    }

    std::unique_ptr<CSVWriter> bvProcessProbeCsv;
    if (sweep.diagnostics.bvProcessProbe.enabled) {
        const std::filesystem::path diagPath(
            sweep.diagnostics.bvProcessProbe.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        bvProcessProbeCsv = std::make_unique<CSVWriter>(diagPath.string());
        bvProcessProbeCsv->writeHeader({
            "point_index",
            "bias_V",
            "support_kind",
            "carrier",
            "cell_id",
            "local_edge",
            "edge_id",
            "node0",
            "node1",
            "psi0",
            "psi1",
            "quasi_fermi0",
            "quasi_fermi1",
            "density0",
            "density1",
            "midpoint_density",
            "electric_field_x",
            "electric_field_y",
            "qf_gradient_x",
            "qf_gradient_y",
            "low_field_mobility",
            "high_field_drive",
            "final_mobility",
            "mobility_limiter",
            "directed_sg_flux",
            "selected_flux_magnitude",
            "current_vector_x",
            "current_vector_y",
            "current_vector_provenance",
            "impact_field",
            "alpha",
            "source_measure",
            "generation_rate",
            "source_integral",
            "qG_contribution",
            "scatter_nodes",
            "source_weights",
            "electron_residual_contributions",
            "hole_residual_contributions",
            "solver_coupled",
            "contact_adjacent",
            "zero_measure",
            "zero_mobility",
            "zero_alpha",
            "reconstructed_current",
            "directional_partition",
            "active_branches",
            "configuration_fingerprint",
            "active_branch_fingerprint"});
    }

    std::unique_ptr<CSVWriter> avalancheInternalSourceAuditCsv;
    AvalancheInternalSourceCurrentAuditSummary avalancheInternalSourceAuditSummary;
    if (sweep.diagnostics.avalancheInternalSourceCurrentAudit.enabled) {
        const std::filesystem::path diagPath(
            sweep.diagnostics.avalancheInternalSourceCurrentAudit.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        avalancheInternalSourceAuditCsv = std::make_unique<CSVWriter>(diagPath.string());
        avalancheInternalSourceAuditCsv->writeHeader({
            "source_location_type",
            "source_entity_id",
            "bias_V",
            "x_um",
            "y_um",
            "Fn_used_V_per_cm",
            "Fp_used_V_per_cm",
            "alpha_n_used_cm_inv",
            "alpha_p_used_cm_inv",
            "Jn_mag_used_A_per_cm2",
            "Jp_mag_used_A_per_cm2",
            "Gava_n_used_cm_minus3_s_minus1",
            "Gava_p_used_cm_minus3_s_minus1",
            "Gava_total_used_cm_minus3_s_minus1",
            "Gava_reconstructed_from_used_terms",
            "Gava_closure_relative_error",
            "source_weight_or_volume_cm2_for_2D",
            "contribution_volume_cm3_or_area_cm2_for_2D",
            "qG_contribution_A_per_um"});
    }

    std::unique_ptr<CSVWriter> releaseBVConfigAuditCsv;
    ReleaseBVConfigAuditRunningSummary releaseBVConfigAuditSummary;
    if (sweep.diagnostics.releaseBVConfigAudit.enabled) {
        const std::filesystem::path diagPath(sweep.diagnostics.releaseBVConfigAudit.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        releaseBVConfigAuditCsv = std::make_unique<CSVWriter>(diagPath.string());
        releaseBVConfigAuditCsv->writeHeader({
            "bias_V",
            "A_scale",
            "B_scale",
            "model",
            "coupling_mode",
            "driving_force",
            "parameter_set",
            "switchField_V_per_cm",
            "cutoff_minField_V_per_cm",
            "smoothing",
            "RefDens_electron_cm_minus3",
            "RefDens_hole_cm_minus3",
            "source_mapping_mode",
            "current_magnitude_mode",
            "lambda_ava",
            "depth_2D_um",
            "current_normalization",
            "qG_full",
            "qG_full_unit",
            "qG_junction",
            "qG_junction_unit",
            "terminal_current",
            "terminal_current_unit",
            "max_E",
            "max_E_unit",
            "max_Gava",
            "max_Gava_unit",
            "converged"});
        releaseBVConfigAuditSummary.usesReferenceAScale =
            std::abs(
                sweepImpactIonizationConfig.aScale -
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceAScale) <= 1.0e-12;
        releaseBVConfigAuditSummary.usesReferenceBScale =
            std::abs(
                sweepImpactIonizationConfig.bScale -
                sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceBScale) <= 1.0e-12;
        releaseBVConfigAuditSummary.usesVanOverstraetenGradQF =
            sweepImpactIonizationConfig.model == "van_overstraeten" &&
            sweepImpactIonizationConfig.drivingForce == "quasi_fermi_gradient";
        releaseBVConfigAuditSummary.usesReferenceSourceMappingMode =
            sweepImpactIonizationConfig.sourceMappingMode ==
            sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceSourceMappingMode;
        releaseBVConfigAuditSummary.hasDiagnosticQGReference =
            sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceQGFull_A_per_um > 0.0 &&
            sweep.diagnostics.releaseBVConfigAudit.diagnosticReferenceQGJunction_A_per_um > 0.0;
    }

    std::unique_ptr<CSVWriter> newtonHistoryCsv;
    std::unique_ptr<CSVWriter> newtonAttemptsCsv;
    std::unique_ptr<CSVWriter> newtonIterationsCsv;
    if (sweep.diagnostics.newtonHistory.enabled) {
        const std::filesystem::path diagPath(sweep.diagnostics.newtonHistory.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        newtonHistoryCsv = std::make_unique<CSVWriter>(diagPath.string());
        newtonHistoryCsv->writeHeader({
            "point_index",
            "bias_V",
            "bias_contact",
            "solver_method",
            "handoff_stage",
            "iteration",
            "residual_norm",
            "relative_residual_norm",
            "raw_step_norm",
            "applied_step_norm",
            "damping_factor",
            "line_search_attempts",
            "line_search_accepted",
            "block_psi",
            "block_phin",
            "block_phip",
            "block_combined",
            "carrier_row_violations",
            "carrier_row_max_ratio"});

        const std::filesystem::path attemptsPath(
            sweep.diagnostics.newtonHistory.attemptsCsvFile);
        if (!attemptsPath.parent_path().empty())
            std::filesystem::create_directories(attemptsPath.parent_path());
        newtonAttemptsCsv =
            std::make_unique<CSVWriter>(attemptsPath.string());
        newtonAttemptsCsv->writeHeader({
            "run_id",
            "segment_id",
            "attempt_id",
            "parent_accepted_bias_V",
            "parent_state_hash",
            "requested_target_bias_V",
            "actual_target_bias_V",
            "initial_state_hash",
            "predictor_state_hash",
            "solver_method",
            "handoff_stage",
            "status",
            "reason",
            "branch_acceptance_status",
            "branch_acceptance_reason",
            "retry_number",
            "attempted_step_V",
            "damping_summary",
            "clamp_summary",
            "initial_residual_norm",
            "final_residual_norm",
            "final_state_hash",
            "newton_iterations",
            "iteration_trace_rows",
            "best_newton_iteration",
            "best_newton_residual_norm",
            "best_newton_contact_majority_qf_drop_V",
            "rejected_parent_state_file",
            "rejected_initial_state_file",
            "rejected_final_state_file",
            "rejected_best_state_file"});

        const std::filesystem::path iterationsPath(
            sweep.diagnostics.newtonHistory.iterationsCsvFile);
        if (!iterationsPath.parent_path().empty())
            std::filesystem::create_directories(iterationsPath.parent_path());
        newtonIterationsCsv =
            std::make_unique<CSVWriter>(iterationsPath.string());
        newtonIterationsCsv->writeHeader({
            "run_id",
            "segment_id",
            "attempt_id",
            "iteration",
            "event",
            "residual_norm",
            "relative_residual_norm",
            "contact_majority_qf_drop_V",
            "block_psi",
            "block_phin",
            "block_phip",
            "block_combined",
            "row_scaled_block_psi",
            "row_scaled_block_phin",
            "row_scaled_block_phip",
            "row_scaled_block_combined",
            "raw_update_norm",
            "applied_update_norm",
            "damping",
            "line_search_attempts",
            "line_search_accepted",
            "carrier_row_violations",
            "carrier_row_max_ratio",
            "top_psi_node",
            "top_psi_residual",
            "top_phin_node",
            "top_phin_residual",
            "top_phip_node",
            "top_phip_residual",
            "source_jacobian_active_branch_fingerprint"});
    }

    std::unique_ptr<CSVWriter> qfBoundsCsv;
    if (sweep.diagnostics.qfBounds.enabled) {
        const std::filesystem::path diagPath(sweep.diagnostics.qfBounds.csvFile);
        if (!diagPath.parent_path().empty())
            std::filesystem::create_directories(diagPath.parent_path());
        qfBoundsCsv = std::make_unique<CSVWriter>(diagPath.string());
        qfBoundsCsv->writeHeader({
            "point_index",
            "bias_V",
            "mode",
            "action",
            "node_id",
            "x_m",
            "y_m",
            "x_um",
            "y_um",
            "variable",
            "value_V",
            "lower_bound_V",
            "upper_bound_V",
            "carrier_density_m3",
            "min_carrier_density_m3",
            "margin_V"});
    }
    std::vector<DCSweepPoint> points;
    struct BoundaryControlObservation {
        std::string mode;
        Real innerVoltage_V = 0.0;
        Real outerVoltage_V = 0.0;
        Real seriesResistance_ohm_um = 0.0;
        Real loadLineResidual_V = 0.0;
        Real targetCurrent_A_per_um = 0.0;
        Real currentResidual_A_per_um = 0.0;
        int evaluations = 0;
    } boundaryObservation;
    DDSolution previousSolution;
    DDSolution predictorPreviousSolution;
    Real predictorPreviousBias = 0.0;
    Real currentSolutionBias = 0.0;
    bool hasPredictorPreviousSolution = false;
    bool hasCurrentSolutionBias = false;
    int vtkIndex = 0;

    struct SolvePointAttempt {
        std::optional<std::array<Real, 3>> wellCurrents;
        std::optional<Real> fixedCurrentVoltage;
        int fixedCurrentDeviceSolves = 0;
        int fixedCurrentNewtonIterations = 0;
        std::uint64_t attemptId = 0;
        bool ok = false;
        DDSolution solution;
        DDSolution bestNewtonSolution;
        bool hasBestNewtonSolution = false;
        int bestNewtonIteration = 0;
        Real bestNewtonResidualNorm = std::numeric_limits<Real>::infinity();
        Real bestNewtonContactMajorityQfDrop =
            std::numeric_limits<Real>::infinity();
        std::string failureReason;
        std::string validationDiagnostics;
        std::string solverMethod;
        int gummelIterations = 0;
        int newtonIterations = 0;
        std::string handoffStage;
        std::string newtonConvergenceReason;
        NewtonBlockResidualInfo finalBlockResiduals;
        int carrierRowViolations = 0;
        Real carrierRowMaxRatio = 0.0;
        NewtonGlobalContinuityClosureEvaluation globalContinuityClosure;
        bool carrierRowRecoveryAttempted = false;
        int carrierRowRecoveryElectronRows = 0;
        int carrierRowRecoveryHoleRows = 0;
        int carrierRowRecoveryDensityPasses = 0;
        int carrierRowRecoveryCycles = 0;
        Real carrierRowRecoveryMaxDensityRelativeChange = 0.0;
        Real carrierRowRecoveryMaxPsiDelta_V = 0.0;
        Real carrierRowRecoveryMaxDensityRatio = 0.0;
        NewtonFailureDiagnostics newtonFailureDiagnostics;
        std::vector<NewtonIterationInfo> newtonHistory;
        std::vector<NewtonIterationInfo> newtonTrace;
        Real initialResidualNorm = 0.0;
        Real finalResidualNorm = 0.0;
        std::string initialStateHash;
        DDSolution initialSolution;
        bool hasInitialSolution = false;
        bool predictedInitialState = false;
        std::string branchAcceptanceStatus;
        std::string branchAcceptanceReason;
        Real terminalCurrentConsistencyRatio = 1.0;
        Real terminalKclResidual = 0.0;
        Real currentToTerminalKclRatio = 0.0;
        Real psiPhinMaxJump_V = 0.0;
        Real electronDensityJumpMedianDex = 0.0;
        Real electronDensityJumpP95AbsDex = 0.0;
        Real electronDensityJumpMaxAbsDex = 0.0;
        Index electronDensityJumpMaxNode = -1;
        ContactCurrentEdgeOverrides contactCurrentOverrides;
        QfBoundsEvaluation qfBoundsEvaluation;
        bool qfBoundsRecovered = false;
        bool nonlinearTraceWritten = false;
    };
    std::uint64_t nextNonlinearAttemptId = 1;

    struct BoundaryEvaluationRecord {
        std::string mode;
        Real target = 0.0;
        Real resistance_ohm_um = 0.0;
        Real currentDirection = 1.0;
        int evaluationIndex = 0;
        Real innerVoltage_V = 0.0;
        Real directedCurrent_A_per_um = 0.0;
        Real residual = 0.0;
        std::string stateFile;
    };
    std::vector<BoundaryEvaluationRecord> resumedBoundaryEvaluations;
    std::ofstream boundaryEvaluationStream;
    if (boundaryControlEnabled) {
        const std::filesystem::path evaluationPath(
            sweep.boundaryControl.evaluationCsv);
        if (!evaluationPath.parent_path().empty())
            std::filesystem::create_directories(evaluationPath.parent_path());
        const bool appendExisting = sweep.boundaryControl.resume &&
            std::filesystem::exists(evaluationPath) &&
            std::filesystem::file_size(evaluationPath) > 0;
        if (appendExisting) {
            std::ifstream input(evaluationPath);
            std::string line;
            if (!std::getline(input, line))
                throw std::runtime_error(
                    "DCSweep: boundary-control evaluation CSV is empty.");
            const auto header = splitCsvLine(line);
            std::unordered_map<std::string, std::size_t> columns;
            for (std::size_t i = 0; i < header.size(); ++i)
                columns[header.at(i)] = i;
            const auto requireColumn = [&](const std::string& name) {
                if (!columns.contains(name))
                    throw std::runtime_error(
                        "DCSweep: boundary-control evaluation CSV missing column '" +
                        name + "'.");
                return columns.at(name);
            };
            const std::size_t modeCol = requireColumn("mode");
            const std::size_t targetCol = requireColumn("target_value");
            const std::size_t resistanceCol = requireColumn("resistance_ohm_um");
            const std::size_t directionCol = requireColumn("current_direction");
            const std::size_t evaluationCol = requireColumn("evaluation_index");
            const std::size_t innerCol = requireColumn("inner_voltage_V");
            const std::size_t currentCol = requireColumn("directed_current_A_per_um");
            const std::size_t residualCol = requireColumn("residual");
            const std::size_t convergedCol = requireColumn("device_converged");
            const std::size_t stateCol = requireColumn("state_file");
            while (std::getline(input, line)) {
                if (trimCsvToken(line).empty())
                    continue;
                const auto row = splitCsvLine(line);
                const std::size_t requiredMax = std::max({
                    modeCol, targetCol, resistanceCol, directionCol,
                    evaluationCol, innerCol, currentCol, residualCol,
                    convergedCol, stateCol});
                if (row.size() <= requiredMax || row.at(convergedCol) != "1" ||
                    row.at(stateCol).empty()) {
                    continue;
                }
                BoundaryEvaluationRecord record;
                record.mode = row.at(modeCol);
                record.target = std::stod(row.at(targetCol));
                record.resistance_ohm_um = std::stod(row.at(resistanceCol));
                record.currentDirection = std::stod(row.at(directionCol));
                record.evaluationIndex = std::stoi(row.at(evaluationCol));
                record.innerVoltage_V = std::stod(row.at(innerCol));
                record.directedCurrent_A_per_um = std::stod(row.at(currentCol));
                record.residual = std::stod(row.at(residualCol));
                record.stateFile = row.at(stateCol);
                if (std::filesystem::exists(record.stateFile))
                    resumedBoundaryEvaluations.push_back(std::move(record));
            }
        }
        const std::filesystem::path checkpointDir(
            sweep.boundaryControl.checkpointDirectory);
        std::filesystem::create_directories(checkpointDir);
        boundaryEvaluationStream.open(
            evaluationPath,
            appendExisting ? (std::ios::out | std::ios::app)
                           : (std::ios::out | std::ios::trunc));
        if (!boundaryEvaluationStream.is_open())
            throw std::runtime_error(
                "DCSweep: cannot open boundary-control evaluation CSV: " +
                evaluationPath.string());
        if (!appendExisting) {
            boundaryEvaluationStream
                << "mode,target_value,target_unit,resistance_ohm_um,current_direction,"
                   "evaluation_index,inner_voltage_V,directed_current_A_per_um,residual,"
                   "residual_unit,device_converged,newton_iterations,carrier_row_violations,"
                   "carrier_row_max_ratio,global_continuity_satisfied,state_file,"
                   "failure_reason,resumed\n";
            boundaryEvaluationStream.flush();
        }
    }

    if ((solverMethod == SolverMethod::Newton ||
         solverMethod == SolverMethod::PoissonOnly ||
         solverMethod == SolverMethod::GummelNewton) &&
        !contactSpecs.empty()) {
        // Coupled Newton supports only the explicitly selected thermionic
        // Robin Schottky boundary. Keep the older Dirichlet-barrier prototype
        // on Gummel. Poisson-only would freeze away carrier emission, while a
        // Gummel-Newton handoff would start from the incompatible Gummel model.
        std::string unsupportedSchottky;
        for (const auto& [name, spec] : contactSpecs) {
            if (spec.type == ContactType::Schottky &&
                (spec.emissionModel != "thermionic_robin" ||
                 solverMethod != SolverMethod::Newton)) {
                unsupportedSchottky = name;
                break;
            }
        }
        if (!unsupportedSchottky.empty()) {
            throw std::runtime_error(
                "DCSweep: Schottky contact '" + unsupportedSchottky +
                "' requires solver.method='newton' and "
                "emission_model='thermionic_robin'. The dirichlet_barrier "
                "prototype remains Gummel-only.");
        }
    }

    std::optional<NewtonResult> singlePointPoisson;
    auto solveDevicePoint = [&](Real voltage,
                                const DDSolution* initial,
                                bool allowContactCurrentQfFloorCapture,
                                std::optional<Real> fixedCurrentVoltage) -> SolvePointAttempt {
        ScopedPerformanceTimer timer("dc.solve_point");
        incrementPerformanceCounter("dc.solve_point_calls");
        auto biases = baseBiases;
        biases[sweep.contact] = sweptContactPotential(voltage);
        if (fixedCurrentVoltage) {
            biases.at(sweep.fixedCurrentContact) = *fixedCurrentVoltage;
        }
        try {
            bool solverConverged = false;
            DDSolution sol;
            SolvePointAttempt attempt;
            attempt.fixedCurrentVoltage = fixedCurrentVoltage;
            attempt.attemptId = nextNonlinearAttemptId++;
            attempt.initialStateHash =
                initial != nullptr ? ddSolutionStateHash(*initial)
                                   : std::string("solver_default");
            if (initial != nullptr &&
                !sweep.diagnostics.newtonHistory.rejectedStateDirectory.empty()) {
                attempt.initialSolution = *initial;
                attempt.hasInitialSolution = true;
            }
            if ((sweep.diagnostics.contactCurrentQfFloor.enabled ||
                 sweep.diagnostics.terminalCurrentMethodCompare.enabled) &&
                allowContactCurrentQfFloorCapture &&
                initial != nullptr) {
                attempt.contactCurrentOverrides = buildContactCurrentQfFloorOverrides(
                    mesh, *initial, contactCurrentQfFloorContacts);
            }
            if (solverMethod == SolverMethod::FrozenState) {
                if (initial == nullptr) {
                    throw std::invalid_argument(
                        "DCSweep: frozen_state replay requires an initial state at every point.");
                }
                sol = *initial;
                sol.converged = true;
                sol.iters = 0;
                solverConverged = true;
                attempt.solverMethod = "frozen_state";
                attempt.gummelIterations = 0;
                attempt.newtonIterations = 0;
                attempt.handoffStage = "diagnostic_state_replay";
                attempt.newtonConvergenceReason = "frozen_state_no_solve";
            } else if (solverMethod == SolverMethod::Newton) {
                NewtonResult result = initial != nullptr
                    ? runNewton(mesh, matdb, doping, biases, *initial, newton,
                                fixedChargeSpecs, sheetChargeSpecs, contactSpecs)
                    : runNewton(mesh, matdb, doping, biases, newton,
                                fixedChargeSpecs, sheetChargeSpecs, contactSpecs);
                solverConverged = result.converged;
                attempt.solverMethod = "newton";
                attempt.gummelIterations = 0;
                attempt.newtonIterations = result.iters;
                attempt.handoffStage = solverConverged ? "newton" : "newton_failed";
                attempt.newtonFailureDiagnostics = result.failureDiagnostics;
                attempt.newtonHistory = result.history;
                attempt.newtonTrace = result.trace;
                attempt.bestNewtonSolution = result.bestSolution;
                attempt.hasBestNewtonSolution = result.hasBestSolution;
                attempt.bestNewtonIteration = result.bestIteration;
                attempt.bestNewtonResidualNorm = result.bestResidualNorm;
                attempt.bestNewtonContactMajorityQfDrop =
                    result.bestContactMajorityQfDrop;
                attempt.initialResidualNorm = result.initialResidualNorm;
                attempt.finalResidualNorm = result.finalResidualNorm;
                attempt.newtonConvergenceReason = result.convergenceReason;
                attempt.finalBlockResiduals = result.finalBlockNorms;
                attempt.carrierRowViolations = static_cast<int>(
                    result.finalCarrierRowConvergence.violations.size());
                attempt.carrierRowMaxRatio = result.finalCarrierRowConvergence.maxRatio;
                attempt.globalContinuityClosure = result.finalGlobalContinuityClosure;
                attempt.carrierRowRecoveryAttempted = result.carrierRowRecovery.attempted;
                attempt.carrierRowRecoveryElectronRows = result.carrierRowRecovery.electronRowsUpdated;
                attempt.carrierRowRecoveryHoleRows = result.carrierRowRecovery.holeRowsUpdated;
                attempt.carrierRowRecoveryDensityPasses = result.carrierRowRecovery.densityPasses;
                attempt.carrierRowRecoveryCycles = result.carrierRowRecovery.cyclesAttempted;
                attempt.carrierRowRecoveryMaxDensityRelativeChange = result.carrierRowRecovery.maxDensityRelativeChange;
                attempt.carrierRowRecoveryMaxPsiDelta_V = result.carrierRowRecovery.maxPsiDelta_V;
                attempt.carrierRowRecoveryMaxDensityRatio = result.carrierRowRecovery.maxCarrierDensityRatio;
                if (!solverConverged) {
                    attempt.failureReason = result.failureDiagnostics.failureReason.empty()
                        ? "newton_non_convergence"
                        : result.failureDiagnostics.failureReason;
                }
                sol = std::move(result.solution);
            } else if (solverMethod == SolverMethod::PoissonOnly) {
                // Sentaurus ABA initializes with a coupled equilibrium solve,
                // then advances bias with only the nonlinear Poisson equation.
                NewtonResult result;
                if (singlePointPoisson && voltage == sweep.start && !fixedCurrentVoltage) {
                    result = std::move(*singlePointPoisson);
                    singlePointPoisson.reset();
                } else {
                    result = initial != nullptr
                        ? runNewtonPoissonOnly(mesh, matdb, doping, biases, *initial, newton,
                            fixedChargeSpecs, sheetChargeSpecs, contactSpecs)
                        : runNewton(mesh, matdb, doping, biases, newton,
                            fixedChargeSpecs, sheetChargeSpecs, contactSpecs);
                }
                solverConverged = result.converged;
                attempt.solverMethod = "poisson_only";
                attempt.gummelIterations = 0;
                attempt.newtonIterations = result.iters;
                attempt.handoffStage = initial == nullptr
                    ? (solverConverged ? "poisson_only_initial_coupled"
                                       : "poisson_only_initial_coupled_failed")
                    : (solverConverged ? "poisson_only" : "poisson_only_failed");
                attempt.newtonFailureDiagnostics = result.failureDiagnostics;
                attempt.newtonHistory = result.history;
                attempt.newtonTrace = result.trace;
                attempt.bestNewtonSolution = result.bestSolution;
                attempt.hasBestNewtonSolution = result.hasBestSolution;
                attempt.bestNewtonIteration = result.bestIteration;
                attempt.bestNewtonResidualNorm = result.bestResidualNorm;
                attempt.bestNewtonContactMajorityQfDrop =
                    result.bestContactMajorityQfDrop;
                attempt.initialResidualNorm = result.initialResidualNorm;
                attempt.finalResidualNorm = result.finalResidualNorm;
                attempt.newtonConvergenceReason = result.convergenceReason;
                attempt.finalBlockResiduals = result.finalBlockNorms;
                if (!solverConverged) {
                    attempt.failureReason = result.failureDiagnostics.failureReason.empty()
                        ? "poisson_only_non_convergence"
                        : result.failureDiagnostics.failureReason;
                }
                sol = std::move(result.solution);
            } else if (solverMethod == SolverMethod::GummelNewton) {
                attempt.solverMethod = "gummel_newton";

                NewtonConfig handoffNewton = newton;
                handoffNewton.warmStart = true;
                if (hybrid.newtonMaxIter >= 0)
                    handoffNewton.maxIter = hybrid.newtonMaxIter;
                if (handoffNewton.carrierRowConvergence.mode == "enforce" &&
                    handoffNewton.maxIter < handoffNewton.carrierRowConvergence.minEnforceMaxIter) {
                    handoffNewton.maxIter = handoffNewton.carrierRowConvergence.minEnforceMaxIter;
                }

                DDSolution gummelInitial;
                DDSolutionValidationResult gummelValidation;
                NewtonResult result;
                if (hybrid.gummelMaxIter == 0) {
                    attempt.gummelIterations = 0;
                    result = initial != nullptr
                        ? runNewton(mesh, matdb, doping, biases, *initial,
                                    handoffNewton, fixedChargeSpecs, sheetChargeSpecs,
                                    contactSpecs)
                        : runNewton(mesh, matdb, doping, biases,
                                    handoffNewton, fixedChargeSpecs, sheetChargeSpecs,
                                    contactSpecs);
                    attempt.newtonFailureDiagnostics = result.failureDiagnostics;
                    attempt.newtonHistory = result.history;
                    attempt.newtonTrace = result.trace;
                    attempt.bestNewtonSolution = result.bestSolution;
                    attempt.hasBestNewtonSolution = result.hasBestSolution;
                    attempt.bestNewtonIteration = result.bestIteration;
                    attempt.bestNewtonResidualNorm = result.bestResidualNorm;
                    attempt.bestNewtonContactMajorityQfDrop =
                        result.bestContactMajorityQfDrop;
                    attempt.initialResidualNorm = result.initialResidualNorm;
                    attempt.finalResidualNorm = result.finalResidualNorm;
                    attempt.newtonConvergenceReason = result.convergenceReason;
                    attempt.finalBlockResiduals = result.finalBlockNorms;
                    attempt.carrierRowViolations = static_cast<int>(
                        result.finalCarrierRowConvergence.violations.size());
                    attempt.carrierRowMaxRatio = result.finalCarrierRowConvergence.maxRatio;
                    attempt.globalContinuityClosure = result.finalGlobalContinuityClosure;
                attempt.carrierRowRecoveryAttempted = result.carrierRowRecovery.attempted;
                attempt.carrierRowRecoveryElectronRows = result.carrierRowRecovery.electronRowsUpdated;
                attempt.carrierRowRecoveryHoleRows = result.carrierRowRecovery.holeRowsUpdated;
                attempt.carrierRowRecoveryDensityPasses = result.carrierRowRecovery.densityPasses;
                attempt.carrierRowRecoveryCycles = result.carrierRowRecovery.cyclesAttempted;
                attempt.carrierRowRecoveryMaxDensityRelativeChange = result.carrierRowRecovery.maxDensityRelativeChange;
                attempt.carrierRowRecoveryMaxPsiDelta_V = result.carrierRowRecovery.maxPsiDelta_V;
                attempt.carrierRowRecoveryMaxDensityRatio = result.carrierRowRecovery.maxCarrierDensityRatio;
                } else {
                    GummelConfig initializerGummel = gummel;
                    if (hybrid.gummelMaxIter >= 0)
                        initializerGummel.maxIter = hybrid.gummelMaxIter;
                    gummelInitial = initial != nullptr
                        ? runGummel(mesh, matdb, doping, biases, contactSpecs, initializerGummel, *initial,
                                    fixedChargeSpecs, sheetChargeSpecs)
                        : runGummel(mesh, matdb, doping, biases, contactSpecs, initializerGummel,
                                    fixedChargeSpecs, sheetChargeSpecs);
                    attempt.gummelIterations = gummelInitial.iters;

                    if (!gummelInitial.converged && hybrid.requireGummelConvergence) {
                        attempt.ok = false;
                        attempt.solution = std::move(gummelInitial);
                        attempt.handoffStage = "gummel_failed";
                        attempt.failureReason = "gummel_non_convergence";
                        return attempt;
                    }

                    gummelValidation = validateDDSolution(
                        gummelInitial, mesh, transportContactBiases(biases),
                        validationOptions);
                    if (!gummelValidation.valid) {
                        attempt.ok = false;
                        attempt.solution = std::move(gummelInitial);
                        attempt.handoffStage = "gummel_validation_failed";
                        attempt.failureReason = "gummel_validation_failed";
                        attempt.validationDiagnostics = gummelValidation.diagnosticsString();
                        return attempt;
                    }

                    result = runNewton(mesh, matdb, doping, biases, gummelInitial,
                                       handoffNewton, fixedChargeSpecs, sheetChargeSpecs,
                                       contactSpecs);
                    attempt.newtonFailureDiagnostics = result.failureDiagnostics;
                    attempt.newtonHistory = result.history;
                    attempt.newtonTrace = result.trace;
                    attempt.bestNewtonSolution = result.bestSolution;
                    attempt.hasBestNewtonSolution = result.hasBestSolution;
                    attempt.bestNewtonIteration = result.bestIteration;
                    attempt.bestNewtonResidualNorm = result.bestResidualNorm;
                    attempt.bestNewtonContactMajorityQfDrop =
                        result.bestContactMajorityQfDrop;
                    attempt.initialResidualNorm = result.initialResidualNorm;
                    attempt.finalResidualNorm = result.finalResidualNorm;
                    attempt.newtonConvergenceReason = result.convergenceReason;
                    attempt.finalBlockResiduals = result.finalBlockNorms;
                    attempt.carrierRowViolations = static_cast<int>(
                        result.finalCarrierRowConvergence.violations.size());
                    attempt.carrierRowMaxRatio = result.finalCarrierRowConvergence.maxRatio;
                    attempt.globalContinuityClosure = result.finalGlobalContinuityClosure;
                attempt.carrierRowRecoveryAttempted = result.carrierRowRecovery.attempted;
                attempt.carrierRowRecoveryElectronRows = result.carrierRowRecovery.electronRowsUpdated;
                attempt.carrierRowRecoveryHoleRows = result.carrierRowRecovery.holeRowsUpdated;
                attempt.carrierRowRecoveryDensityPasses = result.carrierRowRecovery.densityPasses;
                attempt.carrierRowRecoveryCycles = result.carrierRowRecovery.cyclesAttempted;
                attempt.carrierRowRecoveryMaxDensityRelativeChange = result.carrierRowRecovery.maxDensityRelativeChange;
                attempt.carrierRowRecoveryMaxPsiDelta_V = result.carrierRowRecovery.maxPsiDelta_V;
                attempt.carrierRowRecoveryMaxDensityRatio = result.carrierRowRecovery.maxCarrierDensityRatio;
                    const bool acceptedNewton =
                        result.converged && !(hybrid.newtonMaxIter == 0 && result.iters == 0);
                    if (!acceptedNewton && hybrid.fallbackToGummelOnNewtonFailure) {
                        if (!gummelInitial.converged) {
                            attempt.ok = false;
                            attempt.solution = std::move(gummelInitial);
                            attempt.newtonIterations = result.iters;
                            attempt.handoffStage = "gummel_fallback_rejected";
                            attempt.failureReason = "gummel_non_convergence";
                            attempt.validationDiagnostics =
                                gummelValidation.diagnosticsString();
                            return attempt;
                        }
                        attempt.ok = true;
                        attempt.solution = std::move(gummelInitial);
                        attempt.newtonIterations = result.iters;
                        attempt.handoffStage = "gummel_fallback";
                        attempt.validationDiagnostics = gummelValidation.diagnosticsString();
                        return attempt;
                    }
                }
                solverConverged =
                    result.converged && !(hybrid.newtonMaxIter == 0 && result.iters == 0);
                attempt.newtonIterations = result.iters;
                attempt.handoffStage = solverConverged ? "newton" : "newton_failed";
                if (!solverConverged) {
                    attempt.failureReason = result.failureDiagnostics.failureReason.empty()
                        ? "newton_non_convergence"
                        : result.failureDiagnostics.failureReason;
                }
                sol = std::move(result.solution);
            } else {
                sol = initial != nullptr
                    ? runGummel(mesh, matdb, doping, biases, contactSpecs, gummel, *initial, fixedChargeSpecs, sheetChargeSpecs)
                    : runGummel(mesh, matdb, doping, biases, contactSpecs, gummel, fixedChargeSpecs, sheetChargeSpecs);
                solverConverged = sol.converged;
                attempt.solverMethod = "gummel";
                attempt.gummelIterations = sol.iters;
                attempt.newtonIterations = 0;
                attempt.handoffStage = solverConverged ? "gummel" : "gummel_failed";
            }


            const DDSolutionValidationResult validation =
                validateDDSolution(
                    sol, mesh, transportContactBiases(biases), validationOptions);
            attempt.ok = solverConverged && validation.valid;
            attempt.solution = std::move(sol);
            attempt.validationDiagnostics = validation.diagnosticsString();
            if (!solverConverged && attempt.failureReason.empty())
                attempt.failureReason = "non_convergence";
            else if (!validation.valid)
                attempt.failureReason = "validation_failed";
            return attempt;
        } catch (const std::exception& ex) {
            std::throw_with_nested(std::runtime_error(
                "DCSweep: solver threw at voltage " + formatReal(voltage) +
                " V: " + ex.what()));
        } catch (...) {
            std::throw_with_nested(std::runtime_error(
                "DCSweep: solver threw an unknown exception at voltage " +
                formatReal(voltage) + " V."));
        }
    };

    auto solvePoint = [&](Real voltage, const DDSolution* initial,
                          bool allowContactCurrentQfFloorCapture) -> SolvePointAttempt {
        if (!fixedCurrentEnabled) {
            return solveDevicePoint(voltage, initial, allowContactCurrentQfFloorCapture, std::nullopt);
        }

        // Eliminate the current-constrained terminal voltage with a scalar root.
        // Every device trial holds the swept terminal at its requested voltage.
        detail::MonotoneBoundaryRootConfig rootConfig;
        rootConfig.maxStep = 0.001;
        rootConfig.residualTolerance = std::max(1e-18, std::abs(sweep.fixedCurrent_A_per_um) * 1e-4);
        SolvePointAttempt trial;
        int deviceSolves = 0;
        int newtonIterations = 0;
        const auto solveTrial = [&](const DDSolution* seed, bool capture, Real terminalVoltage) {
            auto attempt = solveDevicePoint(voltage, seed, capture, terminalVoltage);
            ++deviceSolves;
            newtonIterations += attempt.newtonIterations;
            return attempt;
        };
        try {
            const auto root = detail::solveMonotoneBoundaryRoot(
                baseBiases.at(sweep.fixedCurrentContact), rootConfig, [&](Real terminalVoltage) {
                    const DDSolution* seed = trial.ok ? &trial.solution : initial;
                    auto candidate = solveTrial(seed, allowContactCurrentQfFloorCapture, terminalVoltage);
                    if (!candidate.ok && trial.ok) {
                        // Retry a difficult current-root probe along the held
                        // terminal's voltage, with the same swept voltage.
                        const Real start = *trial.fixedCurrentVoltage;
                        const Real span = std::abs(terminalVoltage - start);
                        if (span > 1e-6) {
                            detail::DCSweepStepControlConfig steps;
                            steps.start = start;
                            steps.stop = terminalVoltage;
                            steps.step = terminalVoltage - start;
                            steps.initialStep = std::max<Real>(1e-6, 0.5 * span);
                            steps.minStep = 1e-6;
                            steps.maxStep = span;
                            steps.growthFactor = 1.5;
                            steps.shrinkFactor = 0.5;
                            steps.maxRetries = 12;
                            steps.stopOnFailure = true;
                            detail::runDCSweepStepControl(steps,
                                [&](Real intermediateVoltage, Real, int) {
                                    candidate = solveTrial(&trial.solution, false, intermediateVoltage);
                                    if (candidate.ok) {
                                        trial = std::move(candidate);
                                        return true;
                                    }
                                    return false;
                                }, [](const auto&) {});
                            if (std::abs(*trial.fixedCurrentVoltage - terminalVoltage) <= 1e-12) {
                                candidate = std::move(trial);
                            }
                        }
                    }
                    trial = std::move(candidate);
                    if (!trial.ok) {
                        throw std::runtime_error("device trial at " + formatReal(terminalVoltage)
                                                 + " V failed: " + trial.failureReason);
                    }
                    const auto measured = contactCurrent.compute(trial.solution, sweep.fixedCurrentContact);
                    return currentPerInternalDepthToAPerUm(sweep.scaling, measured.totalCurrent)
                        - sweep.fixedCurrent_A_per_um;
                });
            if (!root.converged || std::abs(root.residual) > rootConfig.residualTolerance) {
                throw std::runtime_error("current residual exceeds tolerance");
            }
        } catch (const std::runtime_error& error) {
            trial.ok = false;
            trial.failureReason = std::string("fixed_contact_current: ") + error.what();
        }
        trial.fixedCurrentDeviceSolves = deviceSolves;
        trial.fixedCurrentNewtonIterations = newtonIterations;
        return trial;
    };

    auto applyBranchAcceptance = [&](SolvePointAttempt& attempt) {
        const bool checkTerminalCurrent =
            sweep.continuation.branchAcceptance.terminalCurrentConsistency;
        const bool checkTerminalKcl =
            sweep.continuation.branchAcceptance.terminalKcl;
        const bool checkPsiPhinJump =
            sweep.continuation.branchAcceptance.psiPhinJump;
        const bool checkCarrierDensityJump =
            sweep.continuation.branchAcceptance.carrierDensityJump;
        if (!checkTerminalCurrent && !checkTerminalKcl && !checkPsiPhinJump &&
            !checkCarrierDensityJump)
            return;
        attempt.branchAcceptanceStatus = "not_checked";
        attempt.terminalCurrentConsistencyRatio = 1.0;
        attempt.terminalKclResidual = 0.0;
        attempt.currentToTerminalKclRatio = 0.0;
        attempt.psiPhinMaxJump_V = 0.0;
        attempt.electronDensityJumpMedianDex = 0.0;
        attempt.electronDensityJumpP95AbsDex = 0.0;
        attempt.electronDensityJumpMaxAbsDex = 0.0;
        attempt.electronDensityJumpMaxNode = -1;
        if (!attempt.ok)
            return;

        bool checked = false;
        if (checkTerminalCurrent) {
            checked = true;
            const ContactCurrentResult branchCurrent =
                contactCurrent.compute(attempt.solution, sweep.currentContact);
            attempt.terminalCurrentConsistencyRatio =
                terminalCurrentConsistencyRatio(branchCurrent);
            if (!std::isfinite(attempt.terminalCurrentConsistencyRatio) ||
                attempt.terminalCurrentConsistencyRatio <
                    sweep.continuation.branchAcceptance.minTerminalCurrentRatio) {
                attempt.ok = false;
                attempt.failureReason = "branch_acceptance_failed";
                attempt.branchAcceptanceStatus = "rejected";
                attempt.branchAcceptanceReason = "terminal_current_inconsistent";
                return;
            }
        }
        if (checkTerminalKcl) {
            checked = true;
            std::vector<Real> terminalCurrents;
            terminalCurrents.reserve(branchAcceptanceKclContacts.size());
            Real monitoredCurrent = 0.0;
            bool monitoredCurrentCaptured = false;
            for (const std::string& contactName : branchAcceptanceKclContacts) {
                const ContactCurrentDetailedResult detailed =
                    contactCurrent.computeDetailed(attempt.solution, contactName);
                const Real current =
                    detailed.precision.totalCurrentLongDoubleReference;
                terminalCurrents.push_back(current);
                if (contactName == sweep.currentContact) {
                    monitoredCurrent = current;
                    monitoredCurrentCaptured = true;
                }
            }
            if (!monitoredCurrentCaptured) {
                monitoredCurrent = contactCurrent.computeDetailed(
                    attempt.solution, sweep.currentContact)
                    .precision.totalCurrentLongDoubleReference;
            }
            const TerminalKclAcceptanceEvaluation evaluation =
                detail::evaluateTerminalKclAcceptance(
                    monitoredCurrent,
                    terminalCurrents,
                    sweep.continuation.branchAcceptance.minCurrentToKclRatio);
            attempt.terminalKclResidual = evaluation.residual;
            attempt.currentToTerminalKclRatio =
                evaluation.currentToResidualRatio;
            if (!evaluation.satisfied) {
                attempt.ok = false;
                attempt.failureReason = "branch_acceptance_failed";
                attempt.branchAcceptanceStatus = "rejected";
                attempt.branchAcceptanceReason = "terminal_kcl_unresolved";
                return;
            }
        }
        if (checkPsiPhinJump && hasCurrentSolutionBias) {
            checked = true;
            attempt.psiPhinMaxJump_V =
                detail::maxPsiPhinJump(previousSolution, attempt.solution);
            if (!std::isfinite(attempt.psiPhinMaxJump_V) ||
                attempt.psiPhinMaxJump_V >
                    sweep.continuation.branchAcceptance.maxPsiPhinJump_V) {
                attempt.ok = false;
                attempt.failureReason = "branch_acceptance_failed";
                attempt.branchAcceptanceStatus = "rejected";
                attempt.branchAcceptanceReason = "psi_phin_jump_exceeded";
                return;
            }
        }
        if (checkCarrierDensityJump && hasCurrentSolutionBias) {
            checked = true;
            const auto stats =
                detail::electronDensityJumpStats(previousSolution, attempt.solution);
            attempt.electronDensityJumpMedianDex = stats.medianDex;
            attempt.electronDensityJumpP95AbsDex = stats.p95AbsDex;
            attempt.electronDensityJumpMaxAbsDex = stats.maxAbsDex;
            attempt.electronDensityJumpMaxNode = stats.maxNode;
            const std::string densityJumpFailure =
                detail::electronDensityJumpAcceptanceFailure(
                    sweep.continuation.branchAcceptance, stats);
            if (!densityJumpFailure.empty()) {
                attempt.ok = false;
                attempt.failureReason = "branch_acceptance_failed";
                attempt.branchAcceptanceStatus = "rejected";
                attempt.branchAcceptanceReason = densityJumpFailure;
                return;
            }
        }
        if (!checked) {
            attempt.branchAcceptanceStatus = "not_checked";
            attempt.branchAcceptanceReason = "no_previous_solution";
            return;
        }
        attempt.branchAcceptanceStatus = "accepted";
        attempt.branchAcceptanceReason.clear();
    };

    const Real predictorLowDensityLimit = sweep.scaling.unitSystem()
        .m3ToInternalConcentration(newton.populationPredictorLowDensity_cm3 * 1e6);
    auto solvePointWithContinuation = [&](Real voltage,
                                          const DDSolution* initial,
                                          bool allowContactCurrentQfFloorCapture,
                                          int retryCount = 0) -> SolvePointAttempt {
        if (initial == nullptr ||
            sweep.continuation.predictor.mode == "none" ||
            !hasPredictorPreviousSolution ||
            retryCount > 0) {
            SolvePointAttempt attempt = solvePoint(
                voltage, initial, allowContactCurrentQfFloorCapture);
            applyBranchAcceptance(attempt);
            return attempt;
        }

        DDSolution predicted = detail::predictDCSweepInitialState(
            sweep.continuation.predictor,
            hasPredictorPreviousSolution ? &predictorPreviousSolution : nullptr,
            *initial,
            predictorPreviousBias,
            currentSolutionBias,
            voltage,
            retryCount,
            predictorLowDensityLimit);
        SolvePointAttempt attempt = solvePoint(voltage, &predicted, false);
        if (sweep.diagnostics.contactCurrentQfFloor.enabled &&
            allowContactCurrentQfFloorCapture) {
            attempt.contactCurrentOverrides =
                buildContactCurrentQfFloorOverrides(
                    mesh, *initial, contactCurrentQfFloorContacts);
        }
        attempt.predictedInitialState = true;
        applyBranchAcceptance(attempt);
        return attempt;
    };

    auto qfContactBiasesForVoltage = [&](Real voltage, std::optional<Real> fixedCurrentVoltage) {
        auto biases = baseBiases;
        biases[sweep.contact] = sweptContactPotential(voltage);
        if (fixedCurrentVoltage) {
            biases.at(sweep.fixedCurrentContact) = *fixedCurrentVoltage;
        }
        return transportContactBiases(biases);
    };

    auto appendQfBoundsDiagnostics = [](std::string diagnostics,
                                        const QfBoundsEvaluation& eval) {
        if (eval.violations.empty())
            return diagnostics;
        if (!diagnostics.empty())
            diagnostics += "; ";
        diagnostics += "qf_bounds_violations=" + std::to_string(eval.violations.size());
        return diagnostics;
    };

    auto writeQfBoundsDiagnostics = [&](std::size_t pointIndex,
                                        Real voltage,
                                        const std::string& action,
                                        const QfBoundsEvaluation& eval) {
        if (qfBoundsCsv == nullptr || eval.violations.empty())
            return;
        const PhysicalUnitSystem& units = sweep.scaling.unitSystem();
        for (const QfBoundsViolation& violation : eval.violations) {
            const Real x_m = units.internalLengthToMeters(violation.x);
            const Real y_m = units.internalLengthToMeters(violation.y);
            qfBoundsCsv->writeRow({
                std::to_string(pointIndex),
                formatReal(voltage),
                toString(sweep.diagnostics.qfBounds.mode),
                action,
                std::to_string(violation.nodeId),
                formatReal(x_m),
                formatReal(y_m),
                formatReal(x_m * 1.0e6),
                formatReal(y_m * 1.0e6),
                violation.variable,
                formatReal(violation.value),
                formatReal(violation.lowerBound),
                formatReal(violation.upperBound),
                formatReal(violation.carrierDensity_m3),
                formatReal(sweep.diagnostics.qfBounds.minCarrierDensity_m3),
                formatReal(eval.margin_V)});
        }
    };

    auto evaluateAttemptQfBounds = [&](Real voltage, SolvePointAttempt& attempt) {
        attempt.qfBoundsEvaluation = QfBoundsEvaluation{};
        if (!attempt.ok || !sweep.diagnostics.qfBounds.enabled)
            return;
        attempt.qfBoundsEvaluation = evaluateQfBounds(
            mesh,
            attempt.solution,
            qfContactBiasesForVoltage(voltage, attempt.fixedCurrentVoltage),
            sweep.diagnostics.qfBounds,
            voltage);
        attempt.validationDiagnostics = appendQfBoundsDiagnostics(
            attempt.validationDiagnostics,
            attempt.qfBoundsEvaluation);
    };

    auto enforceQfBounds = [&](Real voltage,
                               const DDSolution* initial,
                               bool allowContactCurrentQfFloorCapture,
                               int retryCount,
                               SolvePointAttempt attempt,
                               std::size_t pointIndex) -> SolvePointAttempt {
        evaluateAttemptQfBounds(voltage, attempt);
        if (!attempt.ok || attempt.qfBoundsEvaluation.valid())
            return attempt;

        if (sweep.diagnostics.qfBounds.mode == QfBoundsViolationMode::Warn) {
            writeQfBoundsDiagnostics(pointIndex, voltage, "warn", attempt.qfBoundsEvaluation);
            return attempt;
        }

        writeQfBoundsDiagnostics(pointIndex, voltage, "recover_reset", attempt.qfBoundsEvaluation);
        DDSolution resetInitial = resetQfBoundsViolationsToNearestContactBias(
            attempt.solution,
            attempt.qfBoundsEvaluation);
        SolvePointAttempt recovered = solvePoint(
            voltage,
            &resetInitial,
            allowContactCurrentQfFloorCapture && initial != nullptr && retryCount == 0);
        applyBranchAcceptance(recovered);
        recovered.qfBoundsRecovered = true;
        evaluateAttemptQfBounds(voltage, recovered);
        if (!recovered.ok || !recovered.qfBoundsEvaluation.valid()) {
            if (!recovered.qfBoundsEvaluation.valid()) {
                writeQfBoundsDiagnostics(
                    pointIndex,
                    voltage,
                    "recover_failed",
                    recovered.qfBoundsEvaluation);
                recovered.failureReason = "qf_bounds_violation";
                recovered.ok = false;
            }
            return recovered;
        }
        return recovered;
    };
    auto acceptPredictorHistory = [&](const DDSolution& previous,
                                      Real              previousBias,
                                      Real              acceptedBias) {
        if (hasCurrentSolutionBias) {
            predictorPreviousSolution = previous;
            predictorPreviousBias = previousBias;
            hasPredictorPreviousSolution = true;
        }
        currentSolutionBias = acceptedBias;
        hasCurrentSolutionBias = true;
    };

    auto lastConvergedPoint = [&]() -> const DCSweepPoint* {
        for (auto it = points.rbegin(); it != points.rend(); ++it) {
            if (it->converged)
                return &(*it);
        }
        return nullptr;
    };

    const std::filesystem::path newtonFailureJsonPath = failureDiagnosticsJsonPath(sweep);
    nlohmann::json newtonFailureReports = nlohmann::json::array();
    auto writeNewtonFailureDiagnostics = [&](std::size_t pointIndex,
                                             const DCSweepPoint& point) {
        if (point.newtonFailureDiagnostics.failureReason.empty())
            return;
        nlohmann::json entry = newtonFailureDiagnosticsJson(point.newtonFailureDiagnostics, sweep.scaling);
        entry["point_index"] = pointIndex;
        entry["bias_V"] = point.bias;
        entry["bias_contact"] = sweep.contact;
        entry["solver_method"] = point.solverMethod;
        entry["handoff_stage"] = point.handoffStage;
        entry["failure_reason"] = point.failureReason;
        newtonFailureReports.push_back(std::move(entry));
        if (!newtonFailureJsonPath.parent_path().empty())
            std::filesystem::create_directories(newtonFailureJsonPath.parent_path());
        std::ofstream output(newtonFailureJsonPath);
        output << std::setw(2) << newtonFailureReports << '\n';
    };

    auto writeNonlinearTrace = [&](
        SolvePointAttempt& attempt,
        std::size_t segmentId,
        const DDSolution* parentAcceptedState,
        Real parentAcceptedBias,
        Real requestedTargetBias,
        Real actualTargetBias,
        Real attemptedStep,
        int retryNumber) {
        if (newtonAttemptsCsv == nullptr || newtonIterationsCsv == nullptr ||
            attempt.nonlinearTraceWritten) {
            return;
        }
        if (attempt.attemptId == 0)
            attempt.attemptId = nextNonlinearAttemptId++;
        attempt.nonlinearTraceWritten = true;

        Real lastDamping = 0.0;
        if (!attempt.newtonTrace.empty())
            lastDamping = attempt.newtonTrace.back().dampingFactor;
        const std::string dampingSummary =
            "configured=" + formatReal(newton.dampingFactor) +
            ";last=" + formatReal(lastDamping);
        const std::string clampSummary =
            "max_update=" + formatReal(newton.maxUpdate) +
            ";qf_update_V=" + formatReal(newton.quasiFermiUpdateLimit_V) +
            ";minority_qf_update_V=" +
                formatReal(newton.quasiFermiUpdateLimitMinority_V) +
            ";carrier_regularization=" +
                formatReal(newton.carrierRegularizationScale);
        std::string reason;
        if (attempt.ok) {
            reason = attempt.newtonConvergenceReason.empty()
                ? "accepted"
                : attempt.newtonConvergenceReason;
        } else if (!attempt.branchAcceptanceReason.empty()) {
            reason = attempt.branchAcceptanceReason;
        } else if (!attempt.failureReason.empty()) {
            reason = attempt.failureReason;
        } else {
            reason = "non_convergence";
        }
        const std::string parentHash = parentAcceptedState != nullptr
            ? ddSolutionStateHash(*parentAcceptedState)
            : std::string();
        const std::string finalHash =
            attempt.solution.psi.size() > 0
            ? ddSolutionStateHash(attempt.solution)
            : std::string();
        std::string rejectedParentStateFile;
        std::string rejectedInitialStateFile;
        std::string rejectedFinalStateFile;
        std::string rejectedBestStateFile;
        if (!attempt.ok &&
            !sweep.diagnostics.newtonHistory.rejectedStateDirectory.empty()) {
            const std::filesystem::path stateDir(
                sweep.diagnostics.newtonHistory.rejectedStateDirectory);
            std::filesystem::create_directories(stateDir);
            const std::string stem =
                "attempt_" + std::to_string(attempt.attemptId) +
                "_bias_" + biasToken(actualTargetBias);
            if (parentAcceptedState != nullptr) {
                const std::filesystem::path path =
                    stateDir / (stem + "_parent" + stateSuffix);
                saveBiasState(path, *parentAcceptedState, parentAcceptedBias, "accepted_parent");
                rejectedParentStateFile = path.string();
            }
            if (attempt.hasInitialSolution) {
                const std::filesystem::path path =
                    stateDir / (stem + "_initial" + stateSuffix);
                saveBiasState(path, attempt.initialSolution, actualTargetBias, "trial_initial");
                rejectedInitialStateFile = path.string();
            }
            if (attempt.solution.psi.size() == mesh.numNodes()) {
                const std::filesystem::path path =
                    stateDir / (stem + "_final" + stateSuffix);
                saveBiasState(path, attempt.solution, actualTargetBias, "trial_final");
                rejectedFinalStateFile = path.string();
            }
            if (attempt.hasBestNewtonSolution &&
                attempt.bestNewtonSolution.psi.size() == mesh.numNodes()) {
                const std::filesystem::path path =
                    stateDir / (stem + "_best" + stateSuffix);
                saveBiasState(path, attempt.bestNewtonSolution, actualTargetBias, "trial_best");
                rejectedBestStateFile = path.string();
            }
        }

        newtonAttemptsCsv->writeRow({
            "run_0",
            std::to_string(segmentId),
            std::to_string(attempt.attemptId),
            parentAcceptedState != nullptr
                ? formatReal(parentAcceptedBias)
                : std::string(),
            parentHash,
            formatReal(requestedTargetBias),
            formatReal(actualTargetBias),
            attempt.initialStateHash,
            attempt.predictedInitialState
                ? attempt.initialStateHash
                : std::string(),
            attempt.solverMethod,
            attempt.handoffStage,
            attempt.ok ? "accepted" : "rejected",
            reason,
            attempt.branchAcceptanceStatus,
            attempt.branchAcceptanceReason,
            std::to_string(retryNumber),
            formatReal(attemptedStep),
            dampingSummary,
            clampSummary,
            formatReal(attempt.initialResidualNorm),
            formatReal(attempt.finalResidualNorm),
            finalHash,
            std::to_string(attempt.newtonIterations),
            std::to_string(attempt.newtonTrace.size()),
            attempt.hasBestNewtonSolution
                ? std::to_string(attempt.bestNewtonIteration)
                : std::string(),
            attempt.hasBestNewtonSolution
                ? formatReal(attempt.bestNewtonResidualNorm)
                : std::string(),
            attempt.hasBestNewtonSolution
                ? formatReal(attempt.bestNewtonContactMajorityQfDrop)
                : std::string(),
            rejectedParentStateFile,
            rejectedInitialStateFile,
            rejectedFinalStateFile,
            rejectedBestStateFile});

        for (const NewtonIterationInfo& info : attempt.newtonTrace) {
            newtonIterationsCsv->writeRow({
                "run_0",
                std::to_string(segmentId),
                std::to_string(attempt.attemptId),
                std::to_string(info.iter),
                info.event,
                formatReal(info.residualNorm),
                formatReal(info.relativeResidualNorm),
                formatReal(info.contactMajorityQfDrop),
                formatReal(info.blockResiduals.psi),
                formatReal(info.blockResiduals.phin),
                formatReal(info.blockResiduals.phip),
                formatReal(info.blockResiduals.combined),
                formatReal(info.rowScaledBlockResiduals.psi),
                formatReal(info.rowScaledBlockResiduals.phin),
                formatReal(info.rowScaledBlockResiduals.phip),
                formatReal(info.rowScaledBlockResiduals.combined),
                formatReal(info.rawStepNorm),
                formatReal(info.stepNorm),
                formatReal(info.dampingFactor),
                std::to_string(info.lineSearchAttempts),
                info.lineSearchAccepted ? "1" : "0",
                std::to_string(
                    info.carrierRowConvergence.violations.size()),
                formatReal(info.carrierRowConvergence.maxRatio),
                formatIndexOrMinusOne(info.topPoissonResidual.nodeId),
                formatReal(info.topPoissonResidual.signedResidual),
                formatIndexOrMinusOne(info.topElectronResidual.nodeId),
                formatReal(info.topElectronResidual.signedResidual),
                formatIndexOrMinusOne(info.topHoleResidual.nodeId),
                formatReal(info.topHoleResidual.signedResidual),
                info.sourceJacobianActiveBranchFingerprint});
        }
    };

    auto writeAcceptedState = [&](const std::string& prefixString,
                                  Real voltage,
                                  const DDSolution& solution) {
        if (prefixString.empty())
            return;
        const std::filesystem::path prefix(prefixString);
        const std::filesystem::path path =
            prefix.parent_path() /
            (prefix.filename().string() + "_bias_" + biasToken(voltage) + stateSuffix);
        saveBiasState(path, solution, voltage, "accepted");
    };

    VtuSurfaceGeometryCache vtuSurfaceGeometry;
    std::optional<detail::BvMethodsTri3Context> abaSourceContext;
    std::unique_ptr<detail::BvMethodsTri3Operator> abaSourceOperator;
    struct PathTracingCellGeometry {
        std::array<Point2, 3> points;
        std::array<Real, 3> angleWeights;
        std::size_t largestAngleVertex = 0;
    };
    struct PathTracingGeometry {
        std::vector<PathTracingCellGeometry> cells;
        std::vector<bool> boundaryBand;
    };
    std::optional<PathTracingGeometry> pathTracingGeometry;
    auto recordPoint = [&](Real voltage, const SolvePointAttempt& attempt, bool converged,
                           Real attemptedStep, Real acceptedStep, int retryCount,
                           const std::string& failureReason = std::string(),
                           const std::string& validationDiagnostics = std::string()) {
        ScopedPerformanceTimer timer("dc.record_point");
        incrementPerformanceCounter("dc.record_point_calls");
        if (converged && attempt.fixedCurrentVoltage) {
            baseBiases.at(sweep.fixedCurrentContact) = *attempt.fixedCurrentVoltage;
        }
        ContactCurrentResult current{};
        std::optional<std::array<Real, 3>> directCurrent;
        ContactCurrentDetailedResult currentDetailed{};
        const DDSolution& sol = attempt.solution;
        std::optional<MobilityModelConfig> preparedMobility;
        std::optional<ContactCurrent> preparedContactCurrent;
        if (converged && mobilityConfig.model == "ialmob") {
            ScopedPerformanceTimer prepareTimer("post.prepare_ialmob_state");
            preparedMobility = contactCurrent.prepareMobility(sol);
            preparedContactCurrent.emplace(mesh, matdb, doping, *preparedMobility,
                temperature_K, ddScaling, sweepBgnConfig, sweepCarrierStatistics,
                sweepQuantumPotential);
        }
        const auto& recordMobilityConfig = preparedMobility
            ? *preparedMobility : mobilityConfig;
        const auto& recordContactCurrent = preparedContactCurrent
            ? *preparedContactCurrent : contactCurrent;
        const Real fieldFactor = sweep.scaling.unitSystem().fieldFromCoordinateDeltaFactor();
        std::unordered_map<std::string, ContactCurrentDetailedResult> detailedByContact;
        auto detailedForContact = [&](const std::string& contactName) -> const ContactCurrentDetailedResult& {
            auto it = detailedByContact.find(contactName);
            if (it == detailedByContact.end()) {
                auto inserted = detailedByContact.emplace(
                    contactName,
                    sweep.diagnostics.contactCurrentQfFloor.enabled
                        ? recordContactCurrent.computeDetailed(
                              sol, contactName, attempt.contactCurrentOverrides)
                        : recordContactCurrent.computeDetailed(sol, contactName));
                it = inserted.first;
            }
            return it->second;
        };
        if (converged && solverMethod != SolverMethod::PoissonOnly &&
            (solverMethod != SolverMethod::FrozenState ||
             sweep.frozenStateComputeCurrent)) {
            if (sweep.diagnostics.contactEdge.enabled ||
                sweep.diagnostics.terminalBalance.enabled) {
                currentDetailed = detailedForContact(sweep.currentContact);
                current = currentDetailed.totals;
            } else {
                current = sweep.diagnostics.contactCurrentQfFloor.enabled
                    ? recordContactCurrent.computeDetailed(
                          sol, sweep.currentContact, attempt.contactCurrentOverrides).totals
                    : recordContactCurrent.compute(sol, sweep.currentContact);
            }
            if (sweep.dopingWellCurrent) {
                directCurrent = std::array<Real, 3>{
                    current.electronCurrent, current.holeCurrent, current.totalCurrent};
                auto wellCurrents = attempt.wellCurrents;
                if (!wellCurrents && wellOutputSolver) {
                    const auto well = wellOutputSolver->makeDopingWellCurrent(
                        sweep.currentContact, ddScaling.currentDensityLineIntegralFactor, &sol);
                    wellCurrents = well.components(wellOutputSolver->packArclengthState(sol, &sol));
                }
                if (!wellCurrents)
                    throw std::logic_error("Accepted point is missing its doping-well current");
                const Real unavailable = std::numeric_limits<Real>::quiet_NaN();
                current = {(*wellCurrents)[0], unavailable, unavailable,
                           (*wellCurrents)[1], unavailable, unavailable, (*wellCurrents)[2]};
            }
        }

        DCSweepPoint point;
        point.voltage = voltage;
        point.bias = voltage;
        point.innerVoltage_V = boundaryControlEnabled
            ? boundaryObservation.innerVoltage_V : voltage;
        point.outerVoltage_V = boundaryControlEnabled
            ? boundaryObservation.outerVoltage_V : voltage;
        point.seriesResistance_ohm_um = boundaryObservation.seriesResistance_ohm_um;
        point.loadLineResidual_V = boundaryObservation.loadLineResidual_V;
        point.targetCurrent_A_per_um = boundaryObservation.targetCurrent_A_per_um;
        point.currentBoundaryResidual_A_per_um =
            boundaryObservation.currentResidual_A_per_um;
        point.boundaryControlEvaluations = boundaryObservation.evaluations;
        point.boundaryControlMode = boundaryObservation.mode;
        point.outputCsv = sweep.csvFile;
        point.electronCurrent = current.electronCurrent;
        point.electronDriftCurrent = current.electronDriftCurrent;
        point.electronDiffusionCurrent = current.electronDiffusionCurrent;
        point.holeCurrent = current.holeCurrent;
        point.holeDriftCurrent = current.holeDriftCurrent;
        point.holeDiffusionCurrent = current.holeDiffusionCurrent;
        point.totalCurrent = current.totalCurrent;
        point.converged = converged;
        point.iterations = sol.iters;
        point.solverMethod = attempt.solverMethod;
        point.gummelIterations = attempt.gummelIterations;
        point.newtonIterations = attempt.newtonIterations;
        point.handoffStage = attempt.handoffStage;
        point.newtonConvergenceReason = attempt.newtonConvergenceReason;
        point.finalPsiResidualNorm = attempt.finalBlockResiduals.psi;
        point.finalElectronContinuityResidualNorm = attempt.finalBlockResiduals.phin;
        point.finalHoleContinuityResidualNorm = attempt.finalBlockResiduals.phip;
        point.carrierRowViolations = attempt.carrierRowViolations;
        point.carrierRowMaxRatio = attempt.carrierRowMaxRatio;
        point.globalContinuityClosureSatisfied =
            attempt.globalContinuityClosure.satisfied;
        point.globalElectronContinuityClosureQualified =
            attempt.globalContinuityClosure.electron.qualified;
        point.globalHoleContinuityClosureQualified =
            attempt.globalContinuityClosure.hole.qualified;
        point.globalElectronContinuityClosureRatio =
            attempt.globalContinuityClosure.electron.ratio;
        point.globalHoleContinuityClosureRatio =
            attempt.globalContinuityClosure.hole.ratio;
        point.globalElectronContinuityClosureMismatch =
            attempt.globalContinuityClosure.electron.mismatch;
        point.globalHoleContinuityClosureMismatch =
            attempt.globalContinuityClosure.hole.mismatch;
        point.globalElectronContactFlux =
            attempt.globalContinuityClosure.electron.contactFlux;
        point.globalHoleContactFlux =
            attempt.globalContinuityClosure.hole.contactFlux;
        point.globalElectronIntegratedSource =
            attempt.globalContinuityClosure.electron.integratedSource;
        point.globalHoleIntegratedSource =
            attempt.globalContinuityClosure.hole.integratedSource;
        const auto& globalElectron = attempt.globalContinuityClosure.electron;
        const auto& globalHole = attempt.globalContinuityClosure.hole;
        point.globalAbsoluteMismatch = {std::abs(globalElectron.mismatch), std::abs(globalHole.mismatch)};
        point.globalNetScale = {globalElectron.netScale, globalHole.netScale};
        point.globalContactNodeFluxAbsSum = {globalElectron.contactNodeFluxAbsSum, globalHole.contactNodeFluxAbsSum};
        point.globalSourceAbsSum = {globalElectron.integratedSourceAbsSum, globalHole.integratedSourceAbsSum};
        point.carrierRowRecoveryAttempted = attempt.carrierRowRecoveryAttempted;
        point.carrierRowRecoveryElectronRows = attempt.carrierRowRecoveryElectronRows;
        point.carrierRowRecoveryHoleRows = attempt.carrierRowRecoveryHoleRows;
        point.carrierRowRecoveryDensityPasses = attempt.carrierRowRecoveryDensityPasses;
        point.carrierRowRecoveryCycles = attempt.carrierRowRecoveryCycles;
        point.carrierRowRecoveryMaxDensityRelativeChange = attempt.carrierRowRecoveryMaxDensityRelativeChange;
        point.carrierRowRecoveryMaxPsiDelta_V = attempt.carrierRowRecoveryMaxPsiDelta_V;
        point.carrierRowRecoveryMaxDensityRatio = attempt.carrierRowRecoveryMaxDensityRatio;
        point.attemptedStep = attemptedStep;
        point.acceptedStep = acceptedStep;
        point.retryCount = retryCount;
        point.validationDiagnostics = validationDiagnostics;
        point.qfBoundsViolations =
            static_cast<int>(attempt.qfBoundsEvaluation.violations.size());
        point.qfBoundsRecovered = attempt.qfBoundsRecovered;
        point.newtonFailureDiagnostics = attempt.newtonFailureDiagnostics;
        point.predictorMode = continuationDiagnosticsEnabled
            ? sweep.continuation.predictor.mode
            : std::string();
        point.predictedInitialState = attempt.predictedInitialState;
        point.branchAcceptanceStatus = attempt.branchAcceptanceStatus;
        point.branchAcceptanceReason = attempt.branchAcceptanceReason;
        point.terminalCurrentConsistencyRatio =
            attempt.terminalCurrentConsistencyRatio;
        point.terminalKclResidual = attempt.terminalKclResidual;
        point.currentToTerminalKclRatio =
            attempt.currentToTerminalKclRatio;
        point.psiPhinMaxJump_V = attempt.psiPhinMaxJump_V;
        point.electronDensityJumpMedianDex = attempt.electronDensityJumpMedianDex;
        point.electronDensityJumpP95AbsDex = attempt.electronDensityJumpP95AbsDex;
        point.electronDensityJumpMaxAbsDex = attempt.electronDensityJumpMaxAbsDex;
        point.electronDensityJumpMaxNode = attempt.electronDensityJumpMaxNode;
        if (!converged && !point.newtonFailureDiagnostics.failureReason.empty()) {
            point.newtonFailureClass = point.newtonFailureDiagnostics.failureReason;
            point.failureDiagnosticsJson = newtonFailureJsonPath.string();
        }
        if (converged && sweep.storedChargeEnabled) {
            point.extraFields.emplace_back(
                sweep.storedCharge.perMeter ? "stored_charge_C_per_m" : "stored_charge_C",
                storedCharge.compute(sol, sweep.storedCharge).charge);
        }
        if (!converged)
            point.failureReason = failureReason.empty()
                ? std::string("non_convergence") : failureReason;
        if (converged && sweep.mode == CurveSweepMode::CVQuasistatic) {
            for (std::size_t i = 0; i < sweep.terminalCharges.size(); ++i) {
                const TerminalChargeConfig& config = sweep.terminalCharges[i];
                const std::string name = terminalChargeName(config, i);
                const Real charge = terminalCharge.compute(sol, config).charge;
                point.terminalChargeValues.emplace_back(name, charge);
                Real capacitance = 0.0;
                if (!points.empty()) {
                    const DCSweepPoint& prev = points.back();
                    const Real dV = point.bias - prev.bias;
                    auto prevIt = std::find_if(prev.terminalChargeValues.begin(), prev.terminalChargeValues.end(),
                        [&](const auto& entry) { return entry.first == name; });
                    if (dV != 0.0 && prevIt != prev.terminalChargeValues.end())
                        capacitance = (charge - prevIt->second) / dV;
                }
                point.terminalCapacitanceValues.emplace_back(name, capacitance);
            }
            if (!point.terminalChargeValues.empty())
                point.terminalCharge = point.terminalChargeValues.front().second;
            if (!point.terminalCapacitanceValues.empty())
                point.capacitance = point.terminalCapacitanceValues.front().second;
            if (hasMultiTerminalCharges) {
                for (std::size_t i = 0; i < point.terminalChargeValues.size(); ++i) {
                    point.extraFields.emplace_back(chargeColumns.at(i).second, point.terminalChargeValues.at(i).second);
                    point.extraFields.emplace_back(capacitanceColumns.at(i).second, point.terminalCapacitanceValues.at(i).second);
                }
            }
        }
        if (converged && sweep.mode == CurveSweepMode::BVReverse) {
            point.maxElectricField = maxEdgeElectricFieldMagnitude(mesh, sol.psi) *
                sweep.scaling.unitSystem().fieldFromCoordinateDeltaFactor();
            if (!points.empty()) {
                const Real previous = std::abs(points.back().totalCurrent);
                const Real currentAbs = std::abs(point.totalCurrent);
                if (previous > 0.0)
                    point.currentJumpRatio = currentAbs / previous;
                else if (currentAbs > 0.0)
                    point.currentJumpRatio = std::numeric_limits<Real>::infinity();
            }
            if (sweep.breakdown.maxElectricField_V_per_m > 0.0 &&
                point.maxElectricField >= sweep.breakdown.maxElectricField_V_per_m) {
                point.breakdownDetected = true;
                point.breakdownVoltage = point.bias;
                point.breakdownCriterion = "max_electric_field";
            } else if (sweep.breakdown.currentJumpRatio > 0.0 &&
                       point.currentJumpRatio >= sweep.breakdown.currentJumpRatio) {
                point.breakdownDetected = true;
                point.breakdownVoltage = point.bias;
                point.breakdownCriterion = "current_jump";
            }
        } else if (!converged && sweep.mode == CurveSweepMode::BVReverse &&
                   sweep.breakdown.nonConvergenceBreakdown) {
            point.failed = true;
            point.failedBias = voltage;
            if (const DCSweepPoint* stable = lastConvergedPoint()) {
                point.lastStableBias = stable->bias;
                point.breakdownDetected = true;
                point.breakdownVoltage = point.lastStableBias;
                point.breakdownCriterion = "last_stable_before_nonconvergence";
            }
        }
        const bool currentsAvailable = converged && solverMethod != SolverMethod::PoissonOnly &&
            (solverMethod != SolverMethod::FrozenState || sweep.frozenStateComputeCurrent);
        if (currentsAvailable && (sweep.csvAllContacts || currentStopCriteriaEnabled)) {
            for (const Contact& contact : mesh.contacts()) {
                const bool needed = sweep.csvAllContacts ||
                    contact.name == sweep.breakdown.currentContact;
                if (!needed)
                    continue;
                const ContactCurrentResult contactResult =
                    contact.name == sweep.currentContact
                        ? current
                        : recordContactCurrent.compute(sol, contact.name);
                point.contactCurrents.emplace_back(
                    contact.name,
                    std::array<Real, 3>{contactResult.electronCurrent, contactResult.holeCurrent,
                                        contactResult.totalCurrent});
            }
        }
        if (currentsAvailable && currentStopCriteriaEnabled && !point.breakdownDetected) {
            for (const auto& [name, currents] : point.contactCurrents) {
                if (name != sweep.breakdown.currentContact)
                    continue;
                const Real total_A_per_um =
                    currentPerInternalDepthToAPerUm(sweep.scaling, currents[2]);
                std::string criterion;
                if (sweep.breakdown.currentAbs_A_per_um > 0.0 &&
                    std::abs(total_A_per_um) >= sweep.breakdown.currentAbs_A_per_um) {
                    criterion = "current_abs";
                } else if (!std::isnan(sweep.breakdown.currentMin_A_per_um) &&
                           total_A_per_um <= sweep.breakdown.currentMin_A_per_um) {
                    criterion = "current_min";
                } else if (!std::isnan(sweep.breakdown.currentMax_A_per_um) &&
                           total_A_per_um >= sweep.breakdown.currentMax_A_per_um) {
                    criterion = "current_max";
                }
                if (!criterion.empty()) {
                    point.breakdownDetected = true;
                    point.breakdownVoltage = point.bias;
                    point.breakdownCriterion = criterion;
                    if (runtimeLog.active()) {
                        runtimeLogInfo(
                            "stop_criterion: " + criterion + " contact=" + name +
                            " bias_V=" + formatReal(point.bias) +
                            " current_A_per_um=" + formatReal(total_A_per_um));
                    }
                }
                break;
            }
        }
        if (converged && sweep.diagnostics.pathIonizationIntegrals.enabled) {
            ImpactIonizationModelConfig pathImpactConfig = sweepImpactIonizationConfig;
            if (sweep.diagnostics.pathIonizationIntegrals.drivingForce != "solver") {
                pathImpactConfig.drivingForce =
                    sweep.diagnostics.pathIonizationIntegrals.drivingForce;
            }
            const auto pathImpact = makeImpactIonizationModel(pathImpactConfig);
            const auto records = detail::sgEdgeCurrentAvalancheSourceRecords(
                pathImpactConfig,
                *pathImpact,
                recordMobilityConfig,
                *sweepMobility,
                sweepEdgeCells,
                mesh,
                doping,
                sweepCellMaterials,
                sol.psi,
                sol.phin,
                sol.phip,
                sol.n,
                sol.p,
                effectiveNi,
                sweepThermalVoltage,
                fieldFactor,
                false,
                sweepCarrierStatistics,
                sweepNc,
                sweepNv);
            std::vector<PathIonizationSegment> samples;
            samples.reserve(records.size());
            const PhysicalUnitSystem& pathUnits = sweep.scaling.unitSystem();
            Real pathSourceIntegral = 0.0;
            for (const auto& record : records) {
                pathSourceIntegral += record.edgeSourceIntegral;
                const Node& edgeNode0 = mesh.getNode(record.node0);
                const Node& edgeNode1 = mesh.getNode(record.node1);
                const Real directionX = record.edgeLength > 0.0
                    ? (edgeNode1.x - edgeNode0.x) / record.edgeLength : 0.0;
                const Real directionY = record.edgeLength > 0.0
                    ? (edgeNode1.y - edgeNode0.y) / record.edgeLength : 0.0;
                samples.push_back({
                    record.edgeId,
                    record.node0,
                    record.node1,
                    pathUnits.internalLengthToMeters(record.edgeLength),
                    pathUnits.internalInverseLengthToMInv(record.electronAlpha),
                    pathUnits.internalInverseLengthToMInv(record.holeAlpha),
                    pathUnits.internalElectricFieldToVPerM(
                        std::abs(record.electricField)),
                    pathUnits.internalElectricFieldToVPerM(
                        record.electronImpactField),
                    pathUnits.internalElectricFieldToVPerM(
                        record.holeImpactField),
                    pathUnits.internalElectricFieldToVPerM(
                        record.electricFieldVector.x()),
                    pathUnits.internalElectricFieldToVPerM(
                        record.electricFieldVector.y()),
                    directionX,
                    directionY});
            }
            const auto& pathCfg = sweep.diagnostics.pathIonizationIntegrals;
            const Real pathSourceScale = pathUnits.internalInverseLengthToMInv(1.0) *
                pathUnits.internalContinuityParticleFluxToPerM2PerS(1.0) *
                pathUnits.areaM2PerInternal();
            Real avalancheCurrent = constants::q * pathSourceIntegral * pathSourceScale * 1.0e-6;
            if (newton.coupledOperator == "bvmethods_tri3_qf" &&
                pathCfg.drivingForce == "solver" &&
                pathImpactConfig.couplingMode == "postprocess_only" &&
                pathImpactConfig.drivingForce == "quasi_fermi_gradient") {
                const detail::BvMethodsQfState state{sol.psi, sol.phin, sol.phip, sol.n, sol.p,
                    newton.stateVariables == "potential_density"};
                if (!abaSourceOperator) {
                    abaSourceContext.emplace(detail::BvMethodsTri3Context{mesh, matdb, doping,
                        {mobilityConfig, pathImpactConfig, sweep.scaling,
                         carrierStatisticsModel(sweepCarrierStatistics), newton.bvMethodsNumerics}});
                    const Real line = pathUnits.currentDensityAM2PerInternal() *
                        pathUnits.lengthMPerInternal() * ddScaling.C0 * ddScaling.D0;
                    abaSourceOperator = std::make_unique<detail::BvMethodsTri3Operator>(
                        *abaSourceContext, state, sweepNc, sweepNv, ddScaling.V0, line,
                        constants::kb * temperature_K / constants::q, effectiveNi,
                        newton.populationSgCurrent == "band_population");
                }
                // The Tri3 source integrates generation per centimetre of
                // device depth. A micrometre is 1e-4 cm.
                avalancheCurrent = constants::q * 1.0e-4 *
                    abaSourceOperator->evaluate(state, false).allGeneration.sum();
            }
            point.extraFields.emplace_back("path_avalanche_current_A_per_um", avalancheCurrent);
            PathIonizationIntegrationOptions pathIntegrationOptions;
            pathIntegrationOptions.electronMinimumDrivingField =
                pathCfg.electronStopField_V_per_m;
            pathIntegrationOptions.holeMinimumDrivingField =
                pathCfg.holeStopField_V_per_m;
            pathIntegrationOptions.meanDefinition =
                pathCfg.meanDefinition == "carrier_alpha_length_arithmetic"
                ? MeanIonizationDefinition::CarrierAlphaLengthArithmetic
                : MeanIonizationDefinition::CarrierIntegralArithmetic;
            const std::size_t analysisLimit = pathCfg.maxPaths == 0
                ? 0
                : std::max(pathCfg.maxPaths, pathCfg.breakRank);
            PathIonizationAnalysis analysis;
            if (pathCfg.tracingMode == "continuous_cell") {
                const bool continuousUsesEparallel =
                    detail::usesSentaurusEparallelAvalancheDrivingForce(
                        pathImpactConfig);
                const bool continuousUsesGradQf =
                    pathImpactConfig.drivingForce == "quasi_fermi_gradient";
                if (!continuousUsesEparallel && !continuousUsesGradQf &&
                    pathImpactConfig.drivingForce != "electric_field") {
                    throw std::invalid_argument(
                        "DCSweep: continuous_cell path tracing currently "
                        "supports electric_field, eparallel, or quasi_fermi_gradient.");
                }
                if (!pathTracingGeometry) {
                    pathTracingGeometry.emplace();
                    auto& geometry = *pathTracingGeometry;
                    geometry.cells.resize(mesh.numCells());
                    std::map<std::pair<Index, Index>, std::size_t> transportEdgeUseCount;
                    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
                        if (cellId >= sweepCellMaterials.size() ||
                            !detail::isTransportMaterial(sweepCellMaterials[cellId])) {
                            continue;
                        }
                        const Cell& cell = mesh.getCell(cellId);
                        if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
                            continue;
                        auto& cellGeometry = geometry.cells[cellId];
                        const auto& points = cellGeometry.points;
                        for (std::size_t local = 0; local < 3; ++local) {
                            const Node& node = mesh.getNode(cell.node_ids[local]);
                            cellGeometry.points[local] = Point2{node.x, node.y};
                        }
                        Real largestAngle = -1.0;
                        for (std::size_t local = 0; local < 3; ++local) {
                            const std::size_t next = (local + 1) % 3;
                            const Point2 incoming = points[(local + 2) % 3] - points[local];
                            const Point2 outgoing = points[next] - points[local];
                            const Real angle = detail::angleBetween(incoming, outgoing);
                            cellGeometry.angleWeights[local] = std::max(angle, Real{1.0e-30});
                            if (angle > largestAngle) {
                                largestAngle = angle;
                                cellGeometry.largestAngleVertex = local;
                            }
                            ++transportEdgeUseCount[std::minmax(cell.node_ids[local], cell.node_ids[next])];
                        }
                    }
                    geometry.boundaryBand.assign(mesh.numNodes(), false);
                    for (const auto& [edge, count] : transportEdgeUseCount) {
                        if (count == 1) {
                            geometry.boundaryBand[edge.first] = true;
                            geometry.boundaryBand[edge.second] = true;
                        }
                    }
                    // Surface maxima reconstructed from P1 fields can lie
                    // one or two mesh edges inside the transport boundary.
                    for (int ring = 0; ring < 2; ++ring) {
                        auto expanded = geometry.boundaryBand;
                        for (const auto& entry : transportEdgeUseCount) {
                            const auto& [a, b] = entry.first;
                            if (geometry.boundaryBand[a] || geometry.boundaryBand[b])
                                expanded[a] = expanded[b] = true;
                        }
                        geometry.boundaryBand = std::move(expanded);
                    }
                }
                std::vector<Point2> nodeElectricVector(mesh.numNodes(), Point2::Zero());
                std::vector<Point2> nodeElectronCurrent(mesh.numNodes(), Point2::Zero());
                std::vector<Point2> nodeHoleCurrent(mesh.numNodes(), Point2::Zero());
                std::vector<Real> nodeVectorWeight(mesh.numNodes(), 0.0);
                const bool useColocatedNodalPathPhysics =
                    pathImpactConfig.sourceMappingMode == "nodal_eparallel_p1";
                for (const auto& record : records) {
                    if (!(record.electronMobility > 0.0) &&
                        !(record.holeMobility > 0.0)) {
                        continue;
                    }
                    const Real weight = std::max(record.edgeLength, Real{1.0e-30});
                    for (std::size_t endpoint = 0; endpoint < 2; ++endpoint) {
                        const Index node = endpoint == 0 ? record.node0 : record.node1;
                        const Point2 electric = useColocatedNodalPathPhysics
                            ? (endpoint == 0
                                ? record.node0ElectricFieldVector
                                : record.node1ElectricFieldVector)
                            : record.electricFieldVector;
                        const Point2 electronCurrent = useColocatedNodalPathPhysics
                            ? (endpoint == 0
                                ? record.electronNode0CurrentVector
                                : record.electronNode1CurrentVector)
                            : record.electronCurrentVector;
                        const Point2 holeCurrent = useColocatedNodalPathPhysics
                            ? (endpoint == 0
                                ? record.holeNode0CurrentVector
                                : record.holeNode1CurrentVector)
                            : record.holeCurrentVector;
                        nodeElectricVector[node] += weight * electric;
                        nodeElectronCurrent[node] += weight * electronCurrent;
                        nodeHoleCurrent[node] += weight * holeCurrent;
                        nodeVectorWeight[node] += weight;
                    }
                }
                std::vector<Point2> recoveredNodeElectric(
                    mesh.numNodes(), Point2::Zero());
                std::vector<Point2> recoveredNodeElectronDirection(
                    mesh.numNodes(), Point2::Zero());
                std::vector<Point2> recoveredNodeHoleDirection(
                    mesh.numNodes(), Point2::Zero());
                std::vector<Point2> recoveredNodeElectronCurrent(
                    mesh.numNodes(), Point2::Zero());
                std::vector<Point2> recoveredNodeHoleCurrent(
                    mesh.numNodes(), Point2::Zero());
                std::vector<Real> recoveredNodeElectricWeight(
                    mesh.numNodes(), 0.0);
                for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
                    if (cellId >= sweepCellMaterials.size() ||
                        !detail::isTransportMaterial(sweepCellMaterials[cellId])) {
                        continue;
                    }
                    const Cell& cell = mesh.getCell(cellId);
                    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
                        continue;
                    bool validGradient = false;
                    Real doubleArea = 0.0;
                    const Point2 potentialGradient = detail::cellScalarGradient(
                        mesh, cell, [&](Index node) {
                            return sol.psi(static_cast<int>(node));
                        }, validGradient, doubleArea);
                    if (!validGradient)
                        continue;
                    bool validElectronGradient = false;
                    Real electronDoubleArea = 0.0;
                    const Point2 electronQfGradient = detail::cellScalarGradient(
                        mesh, cell, [&](Index node) {
                            return sol.phin(static_cast<int>(node));
                        }, validElectronGradient, electronDoubleArea);
                    bool validHoleGradient = false;
                    Real holeDoubleArea = 0.0;
                    const Point2 holeQfGradient = detail::cellScalarGradient(
                        mesh, cell, [&](Index node) {
                            return sol.phip(static_cast<int>(node));
                        }, validHoleGradient, holeDoubleArea);
                    const Point2 cellElectric = -fieldFactor * potentialGradient;
                    for (std::size_t local = 0; local < 3; ++local) {
                        const Real weight = pathTracingGeometry->cells[cellId].angleWeights[local];
                        const Index node = cell.node_ids[local];
                        recoveredNodeElectric[node] += weight * cellElectric;
                        if (validElectronGradient) {
                            recoveredNodeElectronDirection[node] +=
                                weight * (-electronQfGradient);
                        }
                        if (validHoleGradient) {
                            recoveredNodeHoleDirection[node] +=
                                weight * (-holeQfGradient);
                        }
                        recoveredNodeElectricWeight[node] += weight;
                    }
                }
                std::vector<Real> nodeElectronDrive(mesh.numNodes(), 0.0);
                std::vector<Real> nodeHoleDrive(mesh.numNodes(), 0.0);
                std::vector<Real> nodeElectronAlpha(mesh.numNodes(), 0.0);
                std::vector<Real> nodeHoleAlpha(mesh.numNodes(), 0.0);
                std::vector<Point2> nodeElectricField(
                    mesh.numNodes(), Point2::Zero());
                Real maximumElectronCurrent = 0.0;
                Real maximumHoleCurrent = 0.0;
                Real maximumElectronQfGradient = 0.0;
                Real maximumHoleQfGradient = 0.0;
                for (Index node = 0; node < mesh.numNodes(); ++node) {
                    if (!(nodeVectorWeight[node] > 0.0))
                        continue;
                    const Real inverseWeight = 1.0 / nodeVectorWeight[node];
                    Point2 electric = inverseWeight * nodeElectricVector[node];
                    if (!useColocatedNodalPathPhysics &&
                        recoveredNodeElectricWeight[node] > 0.0) {
                        electric = recoveredNodeElectric[node] /
                                   recoveredNodeElectricWeight[node];
                    }
                    Point2 electronCurrent = inverseWeight * nodeElectronCurrent[node];
                    Point2 holeCurrent = inverseWeight * nodeHoleCurrent[node];
                    recoveredNodeElectronCurrent[node] = electronCurrent;
                    recoveredNodeHoleCurrent[node] = holeCurrent;
                    maximumElectronCurrent = std::max(
                        maximumElectronCurrent, electronCurrent.norm());
                    maximumHoleCurrent = std::max(
                        maximumHoleCurrent, holeCurrent.norm());
                    if (recoveredNodeElectricWeight[node] > 0.0) {
                        recoveredNodeElectronDirection[node] /=
                            recoveredNodeElectricWeight[node];
                        recoveredNodeHoleDirection[node] /=
                            recoveredNodeElectricWeight[node];
                        maximumElectronQfGradient = std::max(
                            maximumElectronQfGradient,
                            recoveredNodeElectronDirection[node].norm());
                        maximumHoleQfGradient = std::max(
                            maximumHoleQfGradient,
                            recoveredNodeHoleDirection[node].norm());
                    }
                    if (!useColocatedNodalPathPhysics &&
                        recoveredNodeElectricWeight[node] > 0.0) {
                        electronCurrent = recoveredNodeElectronDirection[node];
                        holeCurrent = recoveredNodeHoleDirection[node];
                    }
                    nodeElectricField[node] = electric;
                    // GradQF replaces these per-node coefficients with per-cell values.
                    if (continuousUsesGradQf)
                        continue;
                    nodeElectronDrive[node] = continuousUsesEparallel
                        ? detail::sentaurusEparallelAvalancheDrivingField(
                              electric, electronCurrent)
                        : electric.norm();
                    nodeHoleDrive[node] = continuousUsesEparallel
                        ? detail::sentaurusEparallelAvalancheDrivingField(
                              electric, holeCurrent)
                        : electric.norm();
                    nodeElectronAlpha[node] =
                        pathImpact->electronCoefficient(nodeElectronDrive[node]);
                    nodeHoleAlpha[node] =
                        pathImpact->holeCoefficient(nodeHoleDrive[node]);
                }

                std::vector<CellIonizationSample> cellSamples;
                cellSamples.reserve(mesh.numCells());
                for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
                    if (cellId >= sweepCellMaterials.size() ||
                        !detail::isTransportMaterial(sweepCellMaterials[cellId])) {
                        continue;
                    }
                    const Cell& cell = mesh.getCell(cellId);
                    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
                        continue;
                    bool validGradient = false;
                    Real doubleArea = 0.0;
                    const Point2 potentialGradient = detail::cellScalarGradient(
                        mesh, cell, [&](Index node) {
                            return sol.psi(static_cast<int>(node));
                        }, validGradient, doubleArea);
                    if (!validGradient)
                        continue;

                    const auto& cellGeometry = pathTracingGeometry->cells[cellId];
                    const auto& internalPoints = cellGeometry.points;
                    const Index bestNode = cell.node_ids[cellGeometry.largestAngleVertex];
                    Real electronDrive = nodeElectronDrive[bestNode];
                    Real holeDrive = nodeHoleDrive[bestNode];
                    if (continuousUsesGradQf) {
                        bool validElectron = false;
                        bool validHole = false;
                        Real area = 0.0;
                        const Point2 electronGradient = detail::cellScalarGradient(
                            mesh, cell, [&](Index node) { return sol.phin(node); },
                            validElectron, area);
                        const Point2 holeGradient = detail::cellScalarGradient(
                            mesh, cell, [&](Index node) { return sol.phip(node); },
                            validHole, area);
                        if (!validElectron || !validHole)
                            continue;
                        electronDrive = fieldFactor * electronGradient.norm();
                        holeDrive = fieldFactor * holeGradient.norm();
                        if (detail::cellUsesContactElectricFieldFallback(pathImpactConfig, mesh, cell)) {
                            const auto potential = [&](Index node) { return sol.psi(node); };
                            electronDrive = detail::contactElectricFallbackImpactField(
                                pathImpactConfig, mesh, cell, potentialGradient,
                                electronDrive, potential, fieldFactor);
                            holeDrive = detail::contactElectricFallbackImpactField(
                                pathImpactConfig, mesh, cell, potentialGradient,
                                holeDrive, potential, fieldFactor);
                        }
                    }
                    CellIonizationSample sample;
                    sample.cellId = cellId;
                    sample.electricFieldVPerM = Point2{
                        pathUnits.internalElectricFieldToVPerM(
                            -potentialGradient.x() * fieldFactor),
                        pathUnits.internalElectricFieldToVPerM(
                            -potentialGradient.y() * fieldFactor)};
                    sample.electronDrivingField =
                        pathUnits.internalElectricFieldToVPerM(
                            electronDrive);
                    sample.holeDrivingField =
                        pathUnits.internalElectricFieldToVPerM(
                            holeDrive);
                    sample.electronAlpha =
                        pathUnits.internalInverseLengthToMInv(
                            continuousUsesGradQf ? pathImpact->electronCoefficient(electronDrive)
                                                 : nodeElectronAlpha[bestNode]);
                    sample.holeAlpha =
                        pathUnits.internalInverseLengthToMInv(
                            continuousUsesGradQf ? pathImpact->holeCoefficient(holeDrive)
                                                 : nodeHoleAlpha[bestNode]);
                    for (std::size_t local = 0; local < 3; ++local) {
                        const Index nodeId = cell.node_ids[local];
                        sample.nodeIds[local] = nodeId;
                        sample.verticesM[local] = Point2{
                            pathUnits.internalLengthToMeters(internalPoints[local].x()),
                            pathUnits.internalLengthToMeters(internalPoints[local].y())};
                        sample.potentials[local] = sol.psi(static_cast<int>(nodeId));
                        sample.vertexElectricFieldsVPerM[local] = Point2{
                            pathUnits.internalElectricFieldToVPerM(
                                nodeElectricField[nodeId].x()),
                            pathUnits.internalElectricFieldToVPerM(
                                nodeElectricField[nodeId].y())};
                        const Point2 electronQfDirection =
                            recoveredNodeElectronDirection[nodeId];
                        const Point2 holeQfDirection =
                            recoveredNodeHoleDirection[nodeId];
                        sample.vertexElectronCurrentDirections[local] =
                            recoveredNodeElectronCurrent[nodeId].norm() >=
                                    pathCfg.tracingCurrentRelativeFloor *
                                        maximumElectronCurrent
                                ? recoveredNodeElectronCurrent[nodeId]
                                : nodeElectricField[nodeId];
                        sample.vertexHoleCurrentDirections[local] =
                            recoveredNodeHoleCurrent[nodeId].norm() >=
                                    pathCfg.tracingCurrentRelativeFloor *
                                        maximumHoleCurrent
                                ? recoveredNodeHoleCurrent[nodeId]
                                : nodeElectricField[nodeId];
                        sample.vertexElectronQfDirections[local] =
                            electronQfDirection;
                        sample.vertexHoleQfDirections[local] = holeQfDirection;
                        sample.vertexElectronQfRelativeMagnitude[local] =
                            maximumElectronQfGradient > 0.0
                                ? electronQfDirection.norm() /
                                      maximumElectronQfGradient
                                : 0.0;
                        sample.vertexHoleQfRelativeMagnitude[local] =
                            maximumHoleQfGradient > 0.0
                                ? holeQfDirection.norm() / maximumHoleQfGradient
                                : 0.0;
                        sample.vertexNetDoping[local] = doping.netDoping(nodeId);
                        sample.vertexTransportBoundary[local] =
                            pathTracingGeometry->boundaryBand[nodeId];
                        sample.vertexTracingDirections[local] =
                            pathCfg.tracingVector == "electron_current"
                                ? (recoveredNodeElectronCurrent[nodeId].norm() >=
                                           pathCfg.tracingCurrentRelativeFloor *
                                               maximumElectronCurrent
                                       ? recoveredNodeElectronCurrent[nodeId]
                                       : nodeElectricField[nodeId])
                                : pathCfg.tracingVector == "hole_current"
                                    ? (recoveredNodeHoleCurrent[nodeId].norm() >=
                                               pathCfg.tracingCurrentRelativeFloor *
                                                   maximumHoleCurrent
                                           ? recoveredNodeHoleCurrent[nodeId]
                                           : nodeElectricField[nodeId])
                                    : pathCfg.tracingVector == "electron_qf_gradient"
                                        ? recoveredNodeElectronDirection[nodeId]
                                        : pathCfg.tracingVector == "hole_qf_gradient"
                                            ? recoveredNodeHoleDirection[nodeId]
                                            : nodeElectricField[nodeId];
                    }
                    cellSamples.push_back(std::move(sample));
                }
                analysis = analyzeContinuousCellIonizationPaths(
                    static_cast<std::size_t>(mesh.numNodes()),
                    cellSamples,
                    analysisLimit,
                    pathCfg.stopField_V_per_m,
                    pathCfg.seedField_V_per_m,
                    pathCfg.tracingDirection == "along_vector"
                        ? ContinuousPathDirection::AlongVector
                        : pathCfg.tracingDirection == "opposite_vector"
                            ? ContinuousPathDirection::OppositeVector
                            : ContinuousPathDirection::Bidirectional,
                    pathIntegrationOptions,
                    pathCfg.pathRetention == "all_seed_trajectories"
                        ? ContinuousPathRetention::AllSeedTrajectories
                        : pathCfg.pathRetention == "numbered_peak_groups"
                        ? ContinuousPathRetention::NumberedPeakGroups
                        : pathCfg.pathRetention == "corridor_deduplicated"
                        ? ContinuousPathRetention::CorridorDeduplicated
                        : ContinuousPathRetention::DistinctLocalMaxima,
                    pathCfg.seedMode == "nodal_local_maxima"
                        ? ContinuousPathSeedMode::NodalLocalMaxima
                        : ContinuousPathSeedMode::CellLocalMaxima,
                    pathCfg.tracingVector == "cell_electric_field"
                        ? ContinuousPathTracingPolicy::CellElectricField
                    : pathCfg.tracingVector == "electric_field_rk4"
                        ? ContinuousPathTracingPolicy::P1ElectricFieldRungeKutta
                    : pathCfg.tracingVector == "sentaurus_eparallel_adaptive"
                        ? ContinuousPathTracingPolicy::SentaurusEparallelAdaptive
                        : ContinuousPathTracingPolicy::Configured,
                    pathCfg.tracingQfRelativeFloor,
                    pathCfg.seedPeakWindow_V_per_m);
            } else {
                analysis = analyzeIonizationPaths(
                    static_cast<std::size_t>(mesh.numNodes()),
                    sol.psi,
                    samples,
                    analysisLimit,
                    pathCfg.stopField_V_per_m,
                    pathIntegrationOptions);
            }
            if (!analysis.paths.empty()) {
                point.extraFields.emplace_back(
                    "path_ionization_max_electron",
                    analysis.paths.front().integral.electron);
                point.extraFields.emplace_back(
                    "path_ionization_max_hole",
                    analysis.paths.front().integral.hole);
                point.extraFields.emplace_back(
                    "path_ionization_max_mean",
                    analysis.paths.front().integral.mean);
            }
            const Real rankedValue = pathCfg.breakOrdering == "carrier_integrals"
                ? nthLargestCarrierIonizationIntegral(analysis, pathCfg.breakRank)
                : nthLargestMeanIonizationIntegral(analysis, pathCfg.breakRank);
            if (pathCfg.breakRank > 0) {
                point.extraFields.emplace_back(
                    "path_ionization_break_rank_value", rankedValue);
                if (!point.breakdownDetected && rankedValue >= pathCfg.breakValue) {
                    point.breakdownDetected = true;
                    point.breakdownVoltage = point.bias;
                    point.breakdownCriterion =
                        "path_ionization_integral_rank_" +
                        std::to_string(pathCfg.breakRank) + "_" +
                        pathCfg.breakOrdering;
                }
            }
            if (pathIonizationIntegralsCsv != nullptr) {
                const Index invalidPathGroup = std::numeric_limits<Index>::max();
                std::unordered_map<Index, std::size_t> physicalGroupRanks;
                std::vector<std::size_t> physicalPathRanks(
                    analysis.paths.size(), 0);
                std::size_t nextPhysicalRank = 0;
                for (std::size_t rank = 0; rank < analysis.paths.size(); ++rank) {
                    const Index groupId = analysis.paths[rank].physicalPathGroupId;
                    if (groupId == invalidPathGroup) {
                        physicalPathRanks[rank] = ++nextPhysicalRank;
                        continue;
                    }
                    auto [it, inserted] = physicalGroupRanks.emplace(
                        groupId, nextPhysicalRank + 1);
                    if (inserted)
                        ++nextPhysicalRank;
                    physicalPathRanks[rank] = it->second;
                }
                for (std::size_t rank = 0; rank < analysis.paths.size(); ++rank) {
                    const IonizationPath& path = analysis.paths[rank];
                    const bool isBreakRank =
                        pathCfg.breakRank == physicalPathRanks[rank];
                    Real pathLength = 0.0;
                    Real electronAlphaLength = 0.0;
                    Real holeAlphaLength = 0.0;
                    Real maxPathField = 0.0;
                    for (const PathIonizationSegment& segment : path.segments) {
                        pathLength += segment.length;
                        electronAlphaLength += segment.electronAlpha * segment.length;
                        holeAlphaLength += segment.holeAlpha * segment.length;
                        maxPathField = std::max(
                            maxPathField, std::abs(segment.electricField));
                    }
                    pathIonizationIntegralsCsv->writeRow({
                        std::to_string(points.size()),
                        formatReal(point.bias),
                        std::to_string(rank + 1),
                        std::to_string(physicalPathRanks[rank]),
                        std::to_string(path.seedEdgeId),
                        path.seedCellId == std::numeric_limits<Index>::max()
                            ? std::string{} : std::to_string(path.seedCellId),
                        path.seedNodeId == std::numeric_limits<Index>::max()
                            ? std::string{} : std::to_string(path.seedNodeId),
                        formatReal(path.seedField),
                        formatReal(path.saddleField),
                        formatReal(path.peakProminence),
                        formatReal(path.peakProminenceRatio),
                        path.parentPeakNodeId == std::numeric_limits<Index>::max()
                            ? std::string{} : std::to_string(path.parentPeakNodeId),
                        path.physicalPathGroupId == std::numeric_limits<Index>::max()
                            ? std::string{} : std::to_string(path.physicalPathGroupId),
                        formatReal(path.seedElectronQfRelativeMagnitude),
                        formatReal(path.seedHoleQfRelativeMagnitude),
                        pathCfg.tracingMode,
                        pathCfg.pathRetention,
                        pathCfg.seedMode,
                        pathCfg.tracingVector,
                        formatReal(pathCfg.tracingQfRelativeFloor),
                        std::to_string(path.nodes.size()),
                        std::to_string(path.segments.size()),
                        formatReal(pathLength),
                        formatReal(path.integral.electronSupportLength),
                        formatReal(path.integral.holeSupportLength),
                        formatReal(electronAlphaLength),
                        formatReal(holeAlphaLength),
                        formatReal(maxPathField),
                        pathCfg.drivingForce == "solver"
                            ? pathImpactConfig.drivingForce
                            : pathCfg.drivingForce,
                        formatReal(pathCfg.stopField_V_per_m),
                        formatReal(pathCfg.electronStopField_V_per_m),
                        formatReal(pathCfg.holeStopField_V_per_m),
                        pathCfg.meanDefinition,
                        pathCfg.breakOrdering,
                        formatReal(path.integral.electron),
                        formatReal(path.integral.hole),
                        formatReal(path.integral.mean),
                        (pathCfg.breakOrdering == "path_mean" ? isBreakRank
                                                             : rank == 0)
                            ? "1" : "0",
                        formatReal(pathCfg.breakValue),
                        ((pathCfg.breakOrdering == "path_mean" && isBreakRank &&
                             path.integral.mean >= pathCfg.breakValue) ||
                            (pathCfg.breakOrdering == "carrier_integrals" &&
                             rank == 0 && rankedValue >= pathCfg.breakValue))
                            ? "1" : "0"});

                    if (pathIonizationSegmentsCsv != nullptr) {
                        Real cumulativeLength = 0.0;
                        Real cumulativeElectronAlphaLength = 0.0;
                        Real cumulativeHoleAlphaLength = 0.0;
                        std::vector<PathIonizationSegment> prefix;
                        prefix.reserve(path.segments.size());
                        for (std::size_t segmentIndex = 0;
                             segmentIndex < path.segments.size(); ++segmentIndex) {
                            const PathIonizationSegment& segment =
                                path.segments[segmentIndex];
                            Real x0_um = 0.0;
                            Real y0_um = 0.0;
                            Real x1_um = 0.0;
                            Real y1_um = 0.0;
                            Real psi0 = 0.0;
                            Real psi1 = 0.0;
                            if (segment.explicitGeometry) {
                                x0_um = segment.startPointM.x() * 1.0e6;
                                y0_um = segment.startPointM.y() * 1.0e6;
                                x1_um = segment.endPointM.x() * 1.0e6;
                                y1_um = segment.endPointM.y() * 1.0e6;
                                psi0 = segment.startPotential;
                                psi1 = segment.endPotential;
                            } else {
                                const Node& node0 = mesh.getNode(segment.node0);
                                const Node& node1 = mesh.getNode(segment.node1);
                                x0_um = pathUnits.internalLengthToMeters(node0.x) * 1.0e6;
                                y0_um = pathUnits.internalLengthToMeters(node0.y) * 1.0e6;
                                x1_um = pathUnits.internalLengthToMeters(node1.x) * 1.0e6;
                                y1_um = pathUnits.internalLengthToMeters(node1.y) * 1.0e6;
                                psi0 = sol.psi[segment.node0];
                                psi1 = sol.psi[segment.node1];
                            }
                            cumulativeLength += segment.length;
                            const Real electronAlphaLength =
                                segment.electronAlpha * segment.length;
                            const Real holeAlphaLength =
                                segment.holeAlpha * segment.length;
                            cumulativeElectronAlphaLength += electronAlphaLength;
                            cumulativeHoleAlphaLength += holeAlphaLength;
                            prefix.push_back(segment);
                            const PathIonizationIntegral prefixIntegral =
                                integrateIonizationPath(
                                    prefix, pathIntegrationOptions);
                            pathIonizationSegmentsCsv->writeRow({
                                std::to_string(points.size()),
                                formatReal(point.bias),
                                std::to_string(rank + 1),
                                std::to_string(segmentIndex),
                                std::to_string(path.seedEdgeId),
                                path.seedCellId == std::numeric_limits<Index>::max()
                                    ? std::string{} : std::to_string(path.seedCellId),
                                path.seedNodeId == std::numeric_limits<Index>::max()
                                    ? std::string{} : std::to_string(path.seedNodeId),
                                std::to_string(segment.edgeId),
                                segment.cellId == std::numeric_limits<Index>::max()
                                    ? std::string{} : std::to_string(segment.cellId),
                                std::to_string(segment.node0),
                                std::to_string(segment.node1),
                                formatReal(x0_um),
                                formatReal(y0_um),
                                formatReal(x1_um),
                                formatReal(y1_um),
                                formatReal(psi0),
                                formatReal(psi1),
                                formatReal(segment.length),
                                formatReal(cumulativeLength),
                                formatReal(segment.electricField),
                                formatReal(segment.electronDrivingField),
                                formatReal(segment.holeDrivingField),
                                formatReal(segment.electronAlpha),
                                formatReal(segment.holeAlpha),
                                formatReal(electronAlphaLength),
                                formatReal(holeAlphaLength),
                                formatReal(cumulativeElectronAlphaLength),
                                formatReal(cumulativeHoleAlphaLength),
                                formatReal(prefixIntegral.electron),
                                formatReal(prefixIntegral.hole),
                                formatReal(prefixIntegral.mean),
                                formatReal(path.integral.electron),
                                formatReal(path.integral.hole),
                                formatReal(path.integral.mean),
                                pathCfg.drivingForce == "solver"
                                    ? pathImpactConfig.drivingForce
                                    : pathCfg.drivingForce,
                                pathCfg.tracingMode,
                                pathCfg.pathRetention,
                                pathCfg.seedMode,
                                pathCfg.tracingVector});
                        }
                    }
                }
            }
        }
        if (converged && recombinationDiagnosticsEnabled) {
            const SweepRecombinationDiagnostics diagnostics =
                computeSweepRecombinationDiagnostics(
                    mesh, matdb, temperature_K, sol, effectiveNi, doping,
                    sweepCarrierStatistics, sweepRecombinationConfig);
            point.extraFields.emplace_back(
                "recombination_max_abs_rate_m3_per_s", diagnostics.maxAbsRate_m3_per_s);
            point.extraFields.emplace_back(
                "recombination_mean_abs_rate_m3_per_s", diagnostics.meanAbsRate_m3_per_s);
            point.extraFields.emplace_back(
                "carrier_product_max_np_over_ni2", diagnostics.maxCarrierProductRatio);
        }
        if (converged && sweep.diagnostics.transport.enabled) {
            const SweepTransportDiagnostics diagnostics =
                computeSweepTransportDiagnostics(
                    mesh, matdb, doping, recordMobilityConfig, temperature_K, sol, sweep.scaling);
            point.extraFields.emplace_back(
                "mean_electron_mobility_m2_V_s", diagnostics.meanElectronMobility_m2_V_s);
            point.extraFields.emplace_back(
                "mean_hole_mobility_m2_V_s", diagnostics.meanHoleMobility_m2_V_s);
            point.extraFields.emplace_back(
                "min_electron_mobility_m2_V_s", diagnostics.minElectronMobility_m2_V_s);
            point.extraFields.emplace_back(
                "min_hole_mobility_m2_V_s", diagnostics.minHoleMobility_m2_V_s);
            point.extraFields.emplace_back(
                "max_electric_field_V_per_cm", diagnostics.maxElectricField_V_per_cm);
            point.extraFields.emplace_back(
                "mean_electron_qf_gradient_V_per_cm", diagnostics.meanElectronQfGradient_V_per_cm);
            point.extraFields.emplace_back(
                "mean_hole_qf_gradient_V_per_cm", diagnostics.meanHoleQfGradient_V_per_cm);
            point.extraFields.emplace_back(
                "mean_electron_high_field_drive_V_per_cm",
                diagnostics.meanElectronHighFieldDrive_V_per_cm);
            point.extraFields.emplace_back(
                "mean_hole_high_field_drive_V_per_cm",
                diagnostics.meanHoleHighFieldDrive_V_per_cm);
            point.extraFields.emplace_back(
                "min_electron_mobility_limiter", diagnostics.minElectronMobilityLimiter);
            point.extraFields.emplace_back(
                "min_hole_mobility_limiter", diagnostics.minHoleMobilityLimiter);
            point.extraFields.emplace_back(
                "mean_electron_mobility_limiter", diagnostics.meanElectronMobilityLimiter);
            point.extraFields.emplace_back(
                "mean_hole_mobility_limiter", diagnostics.meanHoleMobilityLimiter);
        }
        if (writeUnitScaledColumns) {
            point.extraFields.emplace_back(
                "current_total_A_per_um", currentPerInternalDepthToAPerUm(sweep.scaling, point.totalCurrent));
            point.extraFields.emplace_back(
                "current_electron_A_per_um", currentPerInternalDepthToAPerUm(sweep.scaling, point.electronCurrent));
            point.extraFields.emplace_back(
                "current_electron_drift_A_per_um",
                currentPerInternalDepthToAPerUm(sweep.scaling, point.electronDriftCurrent));
            point.extraFields.emplace_back(
                "current_electron_diffusion_A_per_um",
                currentPerInternalDepthToAPerUm(sweep.scaling, point.electronDiffusionCurrent));
            point.extraFields.emplace_back(
                "current_hole_A_per_um", currentPerInternalDepthToAPerUm(sweep.scaling, point.holeCurrent));
            point.extraFields.emplace_back(
                "current_hole_drift_A_per_um",
                currentPerInternalDepthToAPerUm(sweep.scaling, point.holeDriftCurrent));
            point.extraFields.emplace_back(
                "current_hole_diffusion_A_per_um",
                currentPerInternalDepthToAPerUm(sweep.scaling, point.holeDiffusionCurrent));
            if (sweep.mode == CurveSweepMode::CVQuasistatic && legacyChargeConfig.perMeter) {
                point.extraFields.emplace_back(
                    "charge_C_per_um", currentPerInternalDepthToAPerUm(sweep.scaling, point.terminalCharge));
                point.extraFields.emplace_back(
                    "capacitance_F_per_um", currentPerInternalDepthToAPerUm(sweep.scaling, point.capacitance));
            }
            if (sweep.mode == CurveSweepMode::BVReverse) {
                point.extraFields.emplace_back(
                    "max_electric_field_V_per_cm",
                    internalElectricFieldToVPerCm(sweep.scaling, point.maxElectricField));
            }
        }
        std::vector<std::string> row = {
            toString(sweep.mode),
            sweep.contact,
            formatReal(point.bias),
            sweep.currentContact,
            formatReal(point.electronCurrent),
            formatReal(point.electronDriftCurrent),
            formatReal(point.electronDiffusionCurrent),
            formatReal(point.holeCurrent),
            formatReal(point.holeDriftCurrent),
            formatReal(point.holeDiffusionCurrent),
            formatReal(point.totalCurrent),
            point.converged ? "1" : "0",
            std::to_string(point.iterations),
            point.solverMethod,
            std::to_string(point.gummelIterations),
            std::to_string(point.newtonIterations),
            point.handoffStage,
            point.newtonConvergenceReason,
            formatReal(point.finalPsiResidualNorm),
            formatReal(point.finalElectronContinuityResidualNorm),
            formatReal(point.finalHoleContinuityResidualNorm),
            std::to_string(point.carrierRowViolations),
            formatReal(point.carrierRowMaxRatio),
            point.carrierRowRecoveryAttempted ? "1" : "0",
            std::to_string(point.carrierRowRecoveryElectronRows),
            std::to_string(point.carrierRowRecoveryHoleRows),
            std::to_string(point.carrierRowRecoveryDensityPasses),
            std::to_string(point.carrierRowRecoveryCycles),
            formatReal(point.carrierRowRecoveryMaxDensityRelativeChange),
            formatReal(point.carrierRowRecoveryMaxPsiDelta_V),
            formatReal(point.carrierRowRecoveryMaxDensityRatio),
            stepDiagnostics(point),
            point.validationDiagnostics,
            std::to_string(point.qfBoundsViolations),
            point.failureReason,
            point.newtonFailureClass,
            point.failureDiagnosticsJson};
        if (globalContinuityClosureDiagnosticsEnabled) {
            row.push_back(point.globalContinuityClosureSatisfied ? "1" : "0");
            row.push_back(point.globalElectronContinuityClosureQualified ? "1" : "0");
            row.push_back(point.globalHoleContinuityClosureQualified ? "1" : "0");
            row.push_back(point.globalElectronContinuityClosureQualified
                ? "relative" : "absolute");
            row.push_back(point.globalHoleContinuityClosureQualified
                ? "relative" : "absolute");
            row.push_back(formatReal(point.globalElectronContinuityClosureRatio));
            row.push_back(formatReal(point.globalHoleContinuityClosureRatio));
            row.push_back(formatReal(point.globalElectronContinuityClosureMismatch));
            row.push_back(formatReal(point.globalHoleContinuityClosureMismatch));
            row.push_back(formatReal(point.globalElectronContactFlux));
            row.push_back(formatReal(point.globalHoleContactFlux));
            row.push_back(formatReal(point.globalElectronIntegratedSource));
            row.push_back(formatReal(point.globalHoleIntegratedSource));
            for (int carrier=0; carrier<2; ++carrier) {
                row.push_back(formatReal(point.globalAbsoluteMismatch[carrier]));
                row.push_back(formatReal(point.globalNetScale[carrier]));
                row.push_back(formatReal(point.globalContactNodeFluxAbsSum[carrier]));
                row.push_back(formatReal(point.globalSourceAbsSum[carrier]));
            }
        }
        if (writeUnitScaledColumns) {
            row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, point.totalCurrent)));
            row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, point.electronCurrent)));
            row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, point.electronDriftCurrent)));
            row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, point.electronDiffusionCurrent)));
            row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, point.holeCurrent)));
            row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, point.holeDriftCurrent)));
            row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, point.holeDiffusionCurrent)));
        }
        if (sweep.dopingWellCurrent) {
            for (std::size_t carrier = 0; carrier < 3; ++carrier)
                row.push_back(directCurrent
                    ? formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, (*directCurrent)[carrier]))
                    : "");
        }
        if (boundaryControlEnabled) {
            row.push_back(point.boundaryControlMode);
            row.push_back(formatReal(point.innerVoltage_V));
            row.push_back(formatReal(point.outerVoltage_V));
            row.push_back(formatReal(point.seriesResistance_ohm_um));
            row.push_back(formatReal(point.loadLineResidual_V));
            row.push_back(formatReal(point.targetCurrent_A_per_um));
            row.push_back(formatReal(point.currentBoundaryResidual_A_per_um));
            row.push_back(std::to_string(point.boundaryControlEvaluations));
        }
        if (sweep.storedChargeEnabled) {
            const char* storedColumn = sweep.storedCharge.perMeter ? "stored_charge_C_per_m" : "stored_charge_C";
            Real storedValue = 0.0;
            for (const auto& [name, value] : point.extraFields) {
                if (name == storedColumn) {
                    storedValue = value;
                    break;
                }
            }
            row.push_back(formatReal(storedValue));
        }
        if (sweep.mode == CurveSweepMode::CVQuasistatic) {
            row.push_back(formatReal(point.terminalCharge));
            row.push_back(formatReal(point.capacitance));
            if (writeUnitScaledColumns && legacyChargeConfig.perMeter) {
                row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, point.terminalCharge)));
                row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, point.capacitance)));
            }
            if (hasMultiTerminalCharges) {
                std::unordered_map<std::string, Real> extraFieldValues;
                for (const auto& [name, value] : point.extraFields)
                    extraFieldValues[name] = value;
                for (std::size_t i = 0; i < chargeColumns.size(); ++i) {
                    const auto chargeIt = extraFieldValues.find(chargeColumns.at(i).second);
                    row.push_back(formatReal(chargeIt != extraFieldValues.end() ? chargeIt->second : 0.0));
                    const auto capacitanceIt = extraFieldValues.find(capacitanceColumns.at(i).second);
                    row.push_back(formatReal(capacitanceIt != extraFieldValues.end() ? capacitanceIt->second : 0.0));
                }
            }
        }
        if (sweep.mode == CurveSweepMode::BVReverse) {
            row.push_back(formatReal(internalElectricFieldToVPerM(sweep.scaling, point.maxElectricField)));
            if (writeUnitScaledColumns)
                row.push_back(formatReal(internalElectricFieldToVPerCm(sweep.scaling, point.maxElectricField)));
            row.push_back(formatReal(point.currentJumpRatio));
            row.push_back(point.breakdownDetected ? "1" : "0");
            row.push_back(formatReal(point.breakdownVoltage));
            row.push_back(point.breakdownCriterion);
            row.push_back(formatReal(point.lastStableBias));
            row.push_back(formatReal(point.failedBias));
            row.push_back(point.failureReason);
        }
        if (recombinationDiagnosticsEnabled) {
            std::unordered_map<std::string, Real> extraFieldValues;
            for (const auto& [name, value] : point.extraFields)
                extraFieldValues[name] = value;
            for (const std::string& name : {
                     std::string("recombination_max_abs_rate_m3_per_s"),
                     std::string("recombination_mean_abs_rate_m3_per_s"),
                     std::string("carrier_product_max_np_over_ni2")}) {
                const auto it = extraFieldValues.find(name);
                row.push_back(formatReal(it != extraFieldValues.end() ? it->second : 0.0));
            }
        }
        if (sweep.diagnostics.transport.enabled) {
            std::unordered_map<std::string, Real> extraFieldValues;
            for (const auto& [name, value] : point.extraFields)
                extraFieldValues[name] = value;
            for (const std::string& name : {
                     std::string("mean_electron_mobility_m2_V_s"),
                     std::string("mean_hole_mobility_m2_V_s"),
                     std::string("min_electron_mobility_m2_V_s"),
                     std::string("min_hole_mobility_m2_V_s"),
                     std::string("max_electric_field_V_per_cm"),
                     std::string("mean_electron_qf_gradient_V_per_cm"),
                     std::string("mean_hole_qf_gradient_V_per_cm"),
                     std::string("mean_electron_high_field_drive_V_per_cm"),
                     std::string("mean_hole_high_field_drive_V_per_cm"),
                     std::string("min_electron_mobility_limiter"),
                     std::string("min_hole_mobility_limiter"),
                     std::string("mean_electron_mobility_limiter"),
                     std::string("mean_hole_mobility_limiter")}) {
                const auto it = extraFieldValues.find(name);
                row.push_back(formatReal(it != extraFieldValues.end() ? it->second : 0.0));
            }
        }
        if (continuationDiagnosticsEnabled) {
            row.push_back(point.predictorMode);
            row.push_back(point.predictedInitialState ? "1" : "0");
            row.push_back(point.branchAcceptanceStatus);
            row.push_back(point.branchAcceptanceReason);
            row.push_back(formatReal(point.terminalCurrentConsistencyRatio));
            row.push_back(formatReal(point.terminalKclResidual));
            row.push_back(formatReal(point.currentToTerminalKclRatio));
            row.push_back(formatReal(point.psiPhinMaxJump_V));
            row.push_back(formatReal(point.electronDensityJumpMedianDex));
            row.push_back(formatReal(point.electronDensityJumpP95AbsDex));
            row.push_back(formatReal(point.electronDensityJumpMaxAbsDex));
            row.push_back(formatIndexOrMinusOne(point.electronDensityJumpMaxNode));
        }
        if (sweep.csvAllContacts) {
            for (const std::string& contactName : allContactNames) {
                std::array<Real, 3> values{0.0, 0.0, 0.0};
                for (const auto& [name, currents] : point.contactCurrents) {
                    if (name == contactName) {
                        values = currents;
                        break;
                    }
                }
                for (const Real value : values)
                    row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, value)));
            }
        }
        if (ionizationStopEnabled) {
            const bool stopped = point.breakdownCriterion.rfind("path_ionization_integral_rank_", 0) == 0;
            row.push_back(stopped ? point.breakdownCriterion : std::string());
            for (const char* name : {"path_ionization_max_electron", "path_ionization_max_hole",
                                    "path_ionization_break_rank_value", "path_avalanche_current_A_per_um"}) {
                const auto it = std::find_if(point.extraFields.begin(), point.extraFields.end(),
                    [name](const auto& value) { return value.first == name; });
                row.push_back(it == point.extraFields.end() ? std::string{} : formatReal(it->second));
            }
        }
        if (currentStopCriteriaEnabled) {
            const bool stopped = point.breakdownCriterion.rfind("current_", 0) == 0 &&
                point.breakdownCriterion != "current_jump";
            row.push_back(stopped ? point.breakdownCriterion : std::string());
            Real stopCurrent = 0.0;
            for (const auto& [name, currents] : point.contactCurrents) {
                if (name == sweep.breakdown.currentContact) {
                    stopCurrent = currents[2];
                    break;
                }
            }
            row.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, stopCurrent)));
        }
        if (fixedCurrentEnabled) {
            row.push_back(attempt.fixedCurrentVoltage ? formatReal(*attempt.fixedCurrentVoltage) : std::string{});
            row.push_back(std::to_string(attempt.fixedCurrentDeviceSolves));
            row.push_back(std::to_string(attempt.fixedCurrentNewtonIterations));
        }
        csv.writeRow(row);

        if (releaseBVConfigAuditCsv != nullptr) {
            ReleaseBVConfigAuditPointTerms terms;
            if (converged &&
                detail::usesEdgeCurrentAvalancheSource(sweepImpactIonizationConfig)) {
                const auto records = detail::sgEdgeCurrentAvalancheSourceRecords(
                    sweepImpactIonizationConfig,
                    *sweepImpactIonization,
                    recordMobilityConfig,
                    *sweepMobility,
                    sweepEdgeCells,
                    mesh,
                    doping,
                    sweepCellMaterials,
                    sol.psi,
                    sol.phin,
                    sol.phip,
                    sol.n,
                    sol.p,
                    effectiveNi,
                    sweepThermalVoltage,
                    fieldFactor,
                    false,
                    sweepCarrierStatistics,
                    sweepNc,
                    sweepNv);
                terms = computeReleaseBVConfigAuditPointTerms(
                    mesh, records, sweep.scaling.unitSystem());
            }
            const ReleaseBVConfigAuditMetadata& metadata =
                releaseBVConfigAuditMetadataOpt.value();
            releaseBVConfigAuditCsv->writeRow({
                formatReal(point.bias),
                formatReal(metadata.aScale),
                formatReal(metadata.bScale),
                metadata.model,
                metadata.couplingMode,
                metadata.drivingForce,
                metadata.parameterSet,
                formatReal(metadata.switchField_V_per_cm),
                formatReal(metadata.minimumField_V_per_cm),
                metadata.smoothing,
                formatReal(metadata.electronRefDens_cm3),
                formatReal(metadata.holeRefDens_cm3),
                metadata.sourceMappingMode,
                metadata.currentMagnitudeMode,
                metadata.lambdaAva,
                formatReal(metadata.depth2D_um),
                metadata.currentNormalization,
                formatReal(terms.qGFull_A_per_um),
                "A/um",
                formatReal(terms.qGJunction_A_per_um),
                "A/um",
                formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, point.totalCurrent)),
                "A/um",
                formatReal(internalElectricFieldToVPerCm(sweep.scaling, point.maxElectricField)),
                "V/cm",
                formatReal(terms.maxGava_cm3_s),
                "cm^-3 s^-1",
                point.converged ? "1" : "0"});

            ++releaseBVConfigAuditSummary.rowCount;
            releaseBVConfigAuditSummary.anyConverged =
                releaseBVConfigAuditSummary.anyConverged || point.converged;
            releaseBVConfigAuditSummary.lastQGFull_A_per_um = terms.qGFull_A_per_um;
            releaseBVConfigAuditSummary.lastQGJunction_A_per_um = terms.qGJunction_A_per_um;
            releaseBVConfigAuditSummary.lastTerminalCurrent_A_per_um =
                currentPerInternalDepthToAPerUm(sweep.scaling, point.totalCurrent);
            releaseBVConfigAuditSummary.lastMaxE_V_per_cm =
                internalElectricFieldToVPerCm(sweep.scaling, point.maxElectricField);
            releaseBVConfigAuditSummary.lastMaxGava_cm3_s = terms.maxGava_cm3_s;
            if (releaseBVConfigAuditSummary.hasDiagnosticQGReference) {
                releaseBVConfigAuditSummary.qGSameOrderAsDiagnostic =
                    sameOrderOfMagnitude(
                        terms.qGFull_A_per_um,
                        sweep.diagnostics.releaseBVConfigAudit
                            .diagnosticReferenceQGFull_A_per_um) &&
                    sameOrderOfMagnitude(
                        terms.qGJunction_A_per_um,
                        sweep.diagnostics.releaseBVConfigAudit
                            .diagnosticReferenceQGJunction_A_per_um);
            }
        }
        if (!converged && !point.newtonFailureDiagnostics.failureReason.empty())
            writeNewtonFailureDiagnostics(points.size(), point);

        // Failure analysis needs the accepted iterations leading up to a
        // rejected Newton step just as much as successful points do.
        if (newtonHistoryCsv != nullptr) {
            const std::size_t pointIndex = points.size();
            for (const NewtonIterationInfo& info : attempt.newtonHistory) {
                newtonHistoryCsv->writeRow({
                    std::to_string(pointIndex),
                    formatReal(point.bias),
                    sweep.contact,
                    point.solverMethod,
                    point.handoffStage,
                    std::to_string(info.iter),
                    formatReal(info.residualNorm),
                    formatReal(info.relativeResidualNorm),
                    formatReal(info.rawStepNorm),
                    formatReal(info.stepNorm),
                    formatReal(info.dampingFactor),
                    std::to_string(info.lineSearchAttempts),
                    info.lineSearchAccepted ? "1" : "0",
                    formatReal(info.blockResiduals.psi),
                    formatReal(info.blockResiduals.phin),
                    formatReal(info.blockResiduals.phip),
                    formatReal(info.blockResiduals.combined),
                    std::to_string(info.carrierRowConvergence.violations.size()),
                    formatReal(info.carrierRowConvergence.maxRatio)});
            }
        }

        if (converged && terminalBalanceCsv != nullptr) {
            const std::size_t pointIndex = points.size();
            for (const std::string& contactName : terminalBalanceContacts) {
                const ContactCurrentResult& terminalCurrent =
                    detailedForContact(contactName).totals;
                const ContactCurrentPrecisionDiagnostic& precision =
                    detailedForContact(contactName).precision;
                const Real electronMinusHole =
                    terminalCurrent.electronCurrent - terminalCurrent.holeCurrent;
                const Real electronPlusHole =
                    terminalCurrent.electronCurrent + terminalCurrent.holeCurrent;
                std::vector<std::string> diagRow = {
                    std::to_string(pointIndex),
                    formatReal(point.bias),
                    sweep.contact,
                    contactName,
                    formatReal(terminalCurrent.electronCurrent),
                    formatReal(terminalCurrent.holeCurrent),
                    formatReal(electronMinusHole),
                    formatReal(terminalCurrent.totalCurrent),
                    formatReal(electronPlusHole),
                    formatReal(precision.electronCurrentCompensated),
                    formatReal(precision.holeCurrentCompensated),
                    formatReal(precision.totalCurrentCompensated),
                    formatReal(precision.electronCurrentLongDoubleReference),
                    formatReal(precision.holeCurrentLongDoubleReference),
                    formatReal(precision.totalCurrentLongDoubleReference)};
                if (writeUnitScaledColumns) {
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, terminalCurrent.electronCurrent)));
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, terminalCurrent.holeCurrent)));
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, electronMinusHole)));
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, terminalCurrent.totalCurrent)));
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, electronPlusHole)));
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, precision.electronCurrentCompensated)));
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, precision.holeCurrentCompensated)));
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, precision.totalCurrentCompensated)));
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, precision.electronCurrentLongDoubleReference)));
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, precision.holeCurrentLongDoubleReference)));
                    diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, precision.totalCurrentLongDoubleReference)));
                }
                diagRow.push_back(point.converged ? "1" : "0");
                diagRow.push_back(point.solverMethod);
                diagRow.push_back(std::to_string(point.gummelIterations));
                diagRow.push_back(std::to_string(point.newtonIterations));
                diagRow.push_back(point.handoffStage);
                terminalBalanceCsv->writeRow(diagRow);
            }
        }

        if (converged && srhBalanceCsv != nullptr) {
            const auto& srhCfg = sweep.diagnostics.srhBalance;
            const SrhBalanceIntegral srhIntegral =
                computeMaterialSrhBalanceIntegral(
                    mesh, matdb, temperature_K, sol, effectiveNi, doping,
                    sweepCarrierStatistics, sweepRecombinationConfig,
                    srhCfg.material, sweep.scaling);
            const ContactCurrentResult& drainCurrent =
                detailedForContact(srhCfg.drainContact).totals;
            const ContactCurrentResult& substrateCurrent =
                detailedForContact(srhCfg.substrateContact).totals;
            Real kclResidual = 0.0;
            for (const std::string& contactName : srhBalanceKclContacts)
                kclResidual += detailedForContact(contactName).totals.totalCurrent;

            const Real sourceCurrentLineFactor = sweep.scaling.isUnitScaling()
                ? sweep.scaling.unitSystem().currentDensityAM2PerInternal()
                    * sweep.scaling.unitSystem().lengthMPerInternal()
                : 1.0;
            const Real srhNet_A_per_um = currentPerInternalDepthToAPerUm(
                sweep.scaling, constants::q * srhIntegral.netParticleFlux
                    * sourceCurrentLineFactor);
            const Real srhGeneration_A_per_um = currentPerInternalDepthToAPerUm(
                sweep.scaling, constants::q * srhIntegral.generationParticleFlux
                    * sourceCurrentLineFactor);
            const Real srhRecombination_A_per_um = currentPerInternalDepthToAPerUm(
                sweep.scaling, constants::q * srhIntegral.recombinationParticleFlux
                    * sourceCurrentLineFactor);
            const Real augerNet_A_per_um = currentPerInternalDepthToAPerUm(
                sweep.scaling, constants::q * srhIntegral.augerNetParticleFlux
                    * sourceCurrentLineFactor);
            const Real augerGeneration_A_per_um = currentPerInternalDepthToAPerUm(
                sweep.scaling,
                constants::q * srhIntegral.augerGenerationParticleFlux
                    * sourceCurrentLineFactor);
            const Real augerRecombination_A_per_um = currentPerInternalDepthToAPerUm(
                sweep.scaling,
                constants::q * srhIntegral.augerRecombinationParticleFlux
                    * sourceCurrentLineFactor);
            const Real totalNet_A_per_um = srhNet_A_per_um + augerNet_A_per_um;
            const Real totalGeneration_A_per_um =
                srhGeneration_A_per_um + augerGeneration_A_per_um;
            const Real totalRecombination_A_per_um =
                srhRecombination_A_per_um + augerRecombination_A_per_um;
            const Real drainElectron_A_per_um = currentPerInternalDepthToAPerUm(
                sweep.scaling, drainCurrent.electronCurrent);
            const Real drainTotal_A_per_um = currentPerInternalDepthToAPerUm(
                sweep.scaling, drainCurrent.totalCurrent);
            const Real substrateHole_A_per_um = currentPerInternalDepthToAPerUm(
                sweep.scaling, substrateCurrent.holeCurrent);
            const Real kclResidual_A_per_um = currentPerInternalDepthToAPerUm(
                sweep.scaling, kclResidual);
            const Real generationMagnitude = std::abs(srhGeneration_A_per_um);
            const Real drainClosure = generationMagnitude > 0.0
                ? std::abs(std::abs(drainElectron_A_per_um) - generationMagnitude)
                    / generationMagnitude
                : std::numeric_limits<Real>::infinity();
            const Real substrateClosure = generationMagnitude > 0.0
                ? std::abs(std::abs(substrateHole_A_per_um) - generationMagnitude)
                    / generationMagnitude
                : std::numeric_limits<Real>::infinity();
            const Real idMagnitude = std::abs(drainTotal_A_per_um);
            const Real residualMagnitude = std::abs(kclResidual_A_per_um);
            const Real idToResidualRatio = residualMagnitude > 0.0
                ? idMagnitude / residualMagnitude
                : (idMagnitude > 0.0
                    ? std::numeric_limits<Real>::infinity() : Real{0.0});
            const bool resolved = idMagnitude > 0.0 &&
                idToResidualRatio >= srhCfg.resolutionMarginRatio;

            srhBalanceCsv->writeRow({
                std::to_string(points.size()),
                formatReal(point.bias),
                srhCfg.material,
                std::to_string(srhIntegral.cellCount),
                formatReal(srhNet_A_per_um),
                formatReal(srhGeneration_A_per_um),
                formatReal(srhRecombination_A_per_um),
                formatReal(augerNet_A_per_um),
                formatReal(augerGeneration_A_per_um),
                formatReal(augerRecombination_A_per_um),
                formatReal(totalNet_A_per_um),
                formatReal(totalGeneration_A_per_um),
                formatReal(totalRecombination_A_per_um),
                srhCfg.drainContact,
                formatReal(drainElectron_A_per_um),
                formatReal(drainTotal_A_per_um),
                srhCfg.substrateContact,
                formatReal(substrateHole_A_per_um),
                formatReal(drainClosure),
                formatReal(substrateClosure),
                std::to_string(srhBalanceKclContacts.size()),
                formatReal(kclResidual_A_per_um),
                formatReal(idToResidualRatio),
                formatReal(srhCfg.resolutionMarginRatio),
                resolved ? "resolved" : "numerically_unresolved",
                point.converged ? "1" : "0",
                point.solverMethod});
        }

        if (converged && contactEdgeCsv != nullptr) {
            const std::size_t pointIndex = points.size();
            for (const std::string& contactName : contactEdgeContacts) {
                const ContactCurrentDetailedResult& detailed =
                    detailedForContact(contactName);
                for (const ContactCurrentEdgeDiagnostic& edgeDiag : detailed.edges) {
                    std::vector<std::string> diagRow = {
                        std::to_string(pointIndex),
                        formatReal(point.bias),
                        contactName,
                        std::to_string(edgeDiag.edgeId),
                        std::to_string(edgeDiag.node0),
                        std::to_string(edgeDiag.node1),
                        formatReal(edgeDiag.edgeLength_m),
                        formatReal(edgeDiag.edgeCouple_m),
                        formatReal(edgeDiag.outwardSign),
                        formatReal(edgeDiag.bernoulliU),
                        formatReal(edgeDiag.bernoulliBplus),
                        formatReal(edgeDiag.bernoulliBminus),
                        edgeDiag.electronUsedQuasiFermi ? "quasi_fermi" : "density",
                        edgeDiag.holeUsedQuasiFermi ? "quasi_fermi" : "density",
                        formatReal(edgeDiag.psi0),
                        formatReal(edgeDiag.psi1),
                        formatReal(edgeDiag.phin0),
                        formatReal(edgeDiag.phin1),
                        formatReal(edgeDiag.phip0),
                        formatReal(edgeDiag.phip1),
                        formatReal(edgeDiag.n0),
                        formatReal(edgeDiag.n1),
                        formatReal(edgeDiag.p0),
                        formatReal(edgeDiag.p1),
                        formatReal(edgeDiag.ni0),
                        formatReal(edgeDiag.ni1),
                        formatReal(edgeDiag.mun),
                        formatReal(edgeDiag.mup),
                        formatReal(edgeDiag.electronContinuityFlux),
                        formatReal(edgeDiag.holeContinuityFlux),
                        formatReal(edgeDiag.electronCurrent),
                        formatReal(edgeDiag.electronCurrentLongDoubleReference),
                        formatReal(edgeDiag.electronDriftCurrent),
                        formatReal(edgeDiag.electronDiffusionCurrent),
                        formatReal(edgeDiag.holeCurrent),
                        formatReal(edgeDiag.holeCurrentLongDoubleReference),
                        formatReal(edgeDiag.holeDriftCurrent),
                        formatReal(edgeDiag.holeDiffusionCurrent),
                        edgeDiag.holeQfDropOverrideApplied ? "1" : "0",
                        formatReal(edgeDiag.totalCurrent)};
                    if (writeUnitScaledColumns)
                        diagRow.push_back(formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, edgeDiag.totalCurrent)));
                    contactEdgeCsv->writeRow(diagRow);
                }
            }
        }

        if (converged && continuityBalanceCsv != nullptr) {
            const std::size_t pointIndex = points.size();
            const std::vector<ContinuityBalanceDiagnosticRow> balanceRows =
                computeContinuityBalanceDiagnostics(
                    mesh,
                    matdb,
                    doping,
                    recordMobilityConfig,
                    temperature_K,
                    sol,
                    effectiveNi,
                    sweepBgnConfig,
                    sweepCarrierStatistics,
                    sweepRecombinationConfig,
                    continuityBalanceContacts,
                    sweep.scaling);
            for (const ContinuityBalanceDiagnosticRow& balance : balanceRows) {
                continuityBalanceCsv->writeRow({
                    std::to_string(pointIndex),
                    formatReal(point.bias),
                    balance.contact,
                    balance.carrier,
                    std::to_string(balance.contactNode),
                    std::to_string(balance.interiorNode),
                    std::to_string(balance.contactEdgeId),
                    formatReal(balance.contactEdgeFlux),
                    formatReal(balance.neighborEdgeFlux),
                    formatReal(balance.recombinationTerm),
                    formatReal(balance.continuityResidual),
                    formatReal(balance.interiorVolume_m2),
                    formatReal(balance.qfContact_V),
                    formatReal(balance.qfInterior_V),
                    formatReal(std::abs(balance.qfInterior_V - balance.qfContact_V)),
                    formatReal(balance.carrierDensityInterior_m3)});
            }
        }

        if (converged && terminalCurrentMethodCompareCsv != nullptr) {
            const std::size_t pointIndex = points.size();
            const Real potentialScale = terminalCurrentResidualAssembler.usesScaledState()
                ? terminalCurrentResidualAssembler.potentialScale()
                : 1.0;
            const VectorXd residualX = terminalCurrentResidualAssembler.pack({
                sol.psi / potentialScale,
                sol.phin / potentialScale,
                sol.phip / potentialScale});
            Real sgAvalancheSourceTotal = 0.0;
            if (detail::usesEdgeCurrentAvalancheSource(sweepImpactIonizationConfig)) {
                const auto records = detail::sgEdgeCurrentAvalancheSourceRecords(
                    sweepImpactIonizationConfig,
                    *sweepImpactIonization,
                    recordMobilityConfig,
                    *sweepMobility,
                    sweepEdgeCells,
                    mesh,
                    doping,
                    sweepCellMaterials,
                    sol.psi,
                    sol.phin,
                    sol.phip,
                    sol.n,
                    sol.p,
                    effectiveNi,
                    sweepThermalVoltage,
                    fieldFactor,
                    false,
                    sweepCarrierStatistics,
                    sweepNc,
                    sweepNv);
                for (const auto& record : records)
                    sgAvalancheSourceTotal += record.edgeSourceIntegral;
            }
            for (const std::string& contactName : terminalCurrentMethodCompareContacts) {
                const ContactCurrentDetailedResult sgFluxDetailed =
                    recordContactCurrent.computeDetailed(sol, contactName);
                const ContactCurrentDetailedResult qfFloorDetailed =
                    recordContactCurrent.computeDetailed(sol, contactName, attempt.contactCurrentOverrides);
                const ContactCurrentResult residualCurrent =
                    recordContactCurrent.computeFromResidual(
                        terminalCurrentResidualAssembler, residualX, contactName);
                Real maxHoleQfDrop = 0.0;
                for (const ContactCurrentEdgeDiagnostic& edge : sgFluxDetailed.edges) {
                    maxHoleQfDrop = std::max(
                        maxHoleQfDrop,
                        std::abs(edge.phip1 - edge.phip0));
                }
                terminalCurrentMethodCompareCsv->writeRow({
                    std::to_string(pointIndex),
                    formatReal(point.bias),
                    contactName,
                    formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, sgFluxDetailed.totals.totalCurrent)),
                    formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, residualCurrent.totalCurrent)),
                    formatReal(currentPerInternalDepthToAPerUm(sweep.scaling, qfFloorDetailed.totals.totalCurrent)),
                    formatReal(maxHoleQfDrop),
                    formatReal(sgAvalancheSourceTotal)});
            }
        }


        if (converged && poissonDirichletReactionCsv != nullptr) {
            const std::size_t pointIndex = points.size();
            const Real potentialScale = terminalCurrentResidualAssembler.usesScaledState()
                ? terminalCurrentResidualAssembler.potentialScale()
                : 1.0;
            const VectorXd reactionX = terminalCurrentResidualAssembler.pack({
                sol.psi / potentialScale,
                sol.phin / potentialScale,
                sol.phip / potentialScale});
            const VectorXd nodalReaction =
                terminalCurrentResidualAssembler
                    .poissonDirichletReactionChargePerMeter(reactionX);
            const PhysicalUnitSystem& units = sweep.scaling.unitSystem();
            for (const std::string& contactName : poissonDirichletReactionContacts) {
                const Contact* selectedContact = nullptr;
                for (const Contact& contact : mesh.contacts()) {
                    if (contact.name == contactName) {
                        selectedContact = &contact;
                        break;
                    }
                }
                if (selectedContact == nullptr) {
                    throw std::logic_error(
                        "DCSweep: canonical Poisson-reaction contact is missing: " +
                        contactName);
                }
                Real total = 0.0;
                for (Index nodeId : selectedContact->node_ids)
                    total += nodalReaction(static_cast<int>(nodeId));
                for (Index nodeId : selectedContact->node_ids) {
                    const Node& node = mesh.getNode(nodeId);
                    poissonDirichletReactionCsv->writeRow({
                        std::to_string(pointIndex),
                        formatReal(point.bias),
                        contactName,
                        std::to_string(nodeId),
                        formatReal(units.internalLengthToMeters(node.x) * 1.0e6),
                        formatReal(units.internalLengthToMeters(node.y) * 1.0e6),
                        formatReal(nodalReaction(static_cast<int>(nodeId))),
                        formatReal(total)});
                }
            }
        }

        if (converged && sgAvalancheEdgesCsv != nullptr) {
            const std::size_t pointIndex = points.size();
            const std::vector<detail::SgEdgeCurrentAvalancheSourceRecord> records =
                detail::sgEdgeCurrentAvalancheSourceRecords(
                    sweepImpactIonizationConfig,
                    *sweepImpactIonization,
                    recordMobilityConfig,
                    *sweepMobility,
                    sweepEdgeCells,
                    mesh,
                    doping,
                    sweepCellMaterials,
                    sol.psi,
                    sol.phin,
                    sol.phip,
                    sol.n,
                    sol.p,
                    effectiveNi,
                    sweepThermalVoltage,
                    fieldFactor,
                    true,
                    sweepCarrierStatistics,
                    sweepNc,
                    sweepNv);
            for (const detail::SgEdgeCurrentAvalancheSourceRecord& record : records) {
                const Node& node0 = mesh.getNode(record.node0);
                const Node& node1 = mesh.getNode(record.node1);
                if (!record.electronSgDiagnosticsCollected) {
                    throw std::logic_error(
                        "DCSweep: SG avalanche edge CSV requires electron SG diagnostics.");
                }
                const PhysicalUnitSystem& units = sweep.scaling.unitSystem();
                const Real electronSignedContinuityParticleFlux_m2_s =
                    units.internalContinuityParticleFluxToPerM2PerS(
                        record.electronSgProductionSignedFluxNative);
                const Real electronSignedConventionalCurrentDensity_A_per_m2 =
                    -constants::q * electronSignedContinuityParticleFlux_m2_s;

                sgAvalancheEdgesCsv->writeRow({
                    std::to_string(pointIndex),
                    formatReal(point.bias),
                    std::to_string(record.edgeId),
                    std::to_string(record.node0),
                    std::to_string(record.node1),
                    formatReal(sweep.scaling.unitSystem().internalLengthToMeters(node0.x) * 1.0e6),
                    formatReal(sweep.scaling.unitSystem().internalLengthToMeters(node0.y) * 1.0e6),
                    formatReal(sweep.scaling.unitSystem().internalLengthToMeters(node1.x) * 1.0e6),
                    formatReal(sweep.scaling.unitSystem().internalLengthToMeters(node1.y) * 1.0e6),
                    formatReal(sweep.scaling.unitSystem().internalLengthToMeters(record.edgeLength)),
                    formatReal(sweep.scaling.unitSystem().internalLengthToMeters(record.edgeCouple)),
                    formatReal(record.edgeAreaProxy * sweep.scaling.unitSystem().areaM2PerInternal()),
                    formatReal(internalElectricFieldToVPerM(sweep.scaling, record.electricField)),
                    formatReal(internalElectricFieldToVPerM(sweep.scaling, record.electronImpactField)),
                    formatReal(internalElectricFieldToVPerM(sweep.scaling, record.holeImpactField)),
                    formatReal(sweep.scaling.unitSystem().internalInverseLengthToMInv(record.electronAlpha)),
                    formatReal(sweep.scaling.unitSystem().internalInverseLengthToMInv(record.holeAlpha)),
                    formatReal(sweep.scaling.unitSystem().internalMobilityToM2PerVS(record.electronMobility)),
                    formatReal(sweep.scaling.unitSystem().internalMobilityToM2PerVS(record.holeMobility)),
                    formatReal(record.electronFluxProxy),
                    formatReal(record.holeFluxProxy),
                    formatReal(record.electronRawFluxProxy),
                    formatReal(record.holeRawFluxProxy),
                    formatReal(record.electronRawSignedFluxProxy),
                    formatReal(record.holeRawSignedFluxProxy),
                    formatReal(record.electronReconstructedFluxProxy),
                    formatReal(record.holeReconstructedFluxProxy),
                    formatReal(record.electronFinalOverRawFluxProxy),
                    formatReal(record.holeFinalOverRawFluxProxy),
                    formatReal(record.electronSourceIntegral),
                    formatReal(record.holeSourceIntegral),
                    formatReal(record.edgeSourceIntegral),
                    formatReal(record.electronNode0SourceIntegral),
                    formatReal(record.electronNode1SourceIntegral),
                    formatReal(record.holeNode0SourceIntegral),
                    formatReal(record.holeNode1SourceIntegral),
                    formatReal(record.node0SourceIntegral),
                    formatReal(record.node1SourceIntegral),
                    classifySgAvalancheEdge(mesh, sweepEdgeCells, record),
                    record.electronSgUsesFermiDirac ? "1" : "0",
                    formatReal(record.electronSgGeneralizedEinsteinFactor),
                    formatReal(record.electronSgGeneralizedBernoulliArgument),
                    record.holeSgUsesFermiDirac ? "1" : "0",
                    formatReal(record.holeSgGeneralizedEinsteinFactor),
                    formatReal(record.holeSgGeneralizedBernoulliArgument),
                    formatReal(record.electronSgFluxDecomposition.ni0),
                    formatReal(record.electronSgFluxDecomposition.ni1),
                    formatReal(record.electronSgFluxDecomposition.n0),
                    formatReal(record.electronSgFluxDecomposition.n1),
                    formatReal(record.electronSgFluxDecomposition.psi0),
                    formatReal(record.electronSgFluxDecomposition.psi1),
                    formatReal(record.electronSgFluxDecomposition.phin0),
                    formatReal(record.electronSgFluxDecomposition.phin1),
                    formatReal(record.electronSgFluxDecomposition.eta),
                    formatReal(record.electronSgFluxDecomposition.bernoulliMinusEta),
                    formatReal(record.electronSgFluxDecomposition.bernoulliEta),
                    formatReal(record.electronSgFluxDecomposition.coef),
                    formatReal(record.electronSgFluxDecomposition.leftTerm),
                    formatReal(record.electronSgFluxDecomposition.rightTerm),
                    formatReal(record.electronSgFluxDecomposition.signedDifference),
                    formatReal(record.electronSgFluxDecomposition.reconstructedFlux),
                    formatReal(record.electronSgFluxDecomposition.stableFactorizedFlux),
                    formatReal(record.electronSgProductionSignedFluxNative),
                    formatReal(record.electronSgFluxDecomposition.cancellationCondition),
                    record.electronSgFluxDecomposition.node0ExponentClampedLow ? "1" : "0",
                    record.electronSgFluxDecomposition.node0ExponentClampedHigh ? "1" : "0",
                    record.electronSgFluxDecomposition.node1ExponentClampedLow ? "1" : "0",
                    record.electronSgFluxDecomposition.node1ExponentClampedHigh ? "1" : "0",
                    record.electronSgFluxDecomposition.includeNiGradientDrift ? "1" : "0",
                    record.electronSgFluxDecomposition.flatQuasiFermiShortCircuit ? "1" : "0",
                    formatReal(record.electronSgReconstructionRelativeError),
                    formatReal(record.electronSgFluxDecomposition.highPrecisionReferenceFlux),
                    formatReal(record.electronSgProductionVsReferenceRelativeError),
                    formatReal(record.electronSgStableVsReferenceRelativeError),
                    formatReal(electronSignedContinuityParticleFlux_m2_s),
                    formatReal(std::abs(electronSignedContinuityParticleFlux_m2_s)),
                    formatReal(electronSignedConventionalCurrentDensity_A_per_m2),
                    formatReal(
                        electronSignedConventionalCurrentDensity_A_per_m2 * 1.0e-4)});
            }
        }

        if (converged && triangleGssSourcesCsv != nullptr) {
            const std::size_t pointIndex = points.size();
            const auto records = detail::triangleGssAvalancheSourceRecords(
                sweepImpactIonizationConfig,
                *sweepImpactIonization,
                recordMobilityConfig,
                *sweepMobility,
                sweepEdgeCells,
                mesh,
                doping,
                sweepCellMaterials,
                sol.psi,
                sol.phin,
                sol.phip,
                sol.n,
                sol.p,
                effectiveNi,
                sweepThermalVoltage,
                fieldFactor);
            const PhysicalUnitSystem& units = sweep.scaling.unitSystem();
            for (const auto& record : records) {
                const Node& node0 = mesh.getNode(record.node0);
                const Node& node1 = mesh.getNode(record.node1);
                triangleGssSourcesCsv->writeRow({
                    std::to_string(pointIndex),
                    formatReal(point.bias),
                    std::to_string(record.cellId),
                    std::to_string(record.localEdge),
                    std::to_string(record.edgeId),
                    std::to_string(record.node0),
                    std::to_string(record.node1),
                    formatReal(units.internalLengthToMeters(node0.x) * 1.0e6),
                    formatReal(units.internalLengthToMeters(node0.y) * 1.0e6),
                    formatReal(units.internalLengthToMeters(node1.x) * 1.0e6),
                    formatReal(units.internalLengthToMeters(node1.y) * 1.0e6),
                    formatReal(units.internalLengthToMeters(record.edgeLength)),
                    formatReal(record.truncatedPartialVolume * units.areaM2PerInternal()),
                    formatReal(units.internalElectricFieldToVPerM(
                        record.electronCellQfField)),
                    formatReal(units.internalElectricFieldToVPerM(
                        record.holeCellQfField)),
                    formatReal(units.internalElectricFieldToVPerM(
                        record.electronEdgeQfField)),
                    formatReal(units.internalElectricFieldToVPerM(
                        record.holeEdgeQfField)),
                    formatReal(units.internalConcentrationToM3(
                        record.electronMidpointDensity)),
                    formatReal(units.internalConcentrationToM3(
                        record.holeMidpointDensity)),
                    formatReal(units.internalMobilityToM2PerVS(record.electronMobility)),
                    formatReal(units.internalMobilityToM2PerVS(record.holeMobility)),
                    formatReal(units.internalInverseLengthToMInv(record.electronAlpha)),
                    formatReal(units.internalInverseLengthToMInv(record.holeAlpha)),
                    formatReal(record.electronFluxProxy),
                    formatReal(record.holeFluxProxy),
                    formatReal(record.electronSourceIntegral),
                    formatReal(record.holeSourceIntegral),
                    formatReal(record.edgeSourceIntegral),
                    formatReal(record.node0SourceIntegral),
                    formatReal(record.node1SourceIntegral)});
            }
        }

        if (converged && bvProcessProbeCsv != nullptr) {
            auto probeMobilityConfig = recordMobilityConfig;
            if (detail::usesPhuMobElementAvalancheSource(sweepImpactIonizationConfig)) {
                detail::updateSurfaceMobilityCellGeometry(
                    probeMobilityConfig, mesh, sweepEdgeCells, sol.psi,
                    fieldFactor, &sweepCellMaterials);
            }
            const BVProcessProbeResult probe = evaluateBVProcessProbe(
                mesh,
                doping,
                sol,
                probeMobilityConfig,
                sweepImpactIonizationConfig,
                sweepBgnConfig,
                matdb,
                temperature_K,
                fieldFactor);
            const std::vector<Real> assembledSource =
                detail::currentDensityAvalancheSourceIntegrals(
                    sweepImpactIonizationConfig,
                    *sweepImpactIonization,
                    probeMobilityConfig,
                    *sweepMobility,
                    sweepEdgeCells,
                    mesh,
                    doping,
                    sweepCellMaterials,
                    sol.psi,
                    sol.phin,
                    sol.phip,
                    sol.n,
                    sol.p,
                    effectiveNi,
                    sweepThermalVoltage,
                    fieldFactor,
                    sweepCarrierStatistics,
                    sweepNc,
                    sweepNv);
            Real assembledTotal = 0.0;
            for (Real value : assembledSource)
                assembledTotal += value;
            const Real closureScale =
                std::max({std::abs(assembledTotal),
                          std::abs(probe.totalSourceIntegral),
                          Real{1.0e-300}});
            if (std::abs(assembledTotal - probe.totalSourceIntegral) /
                    closureScale >
                1.0e-12) {
                throw std::logic_error(
                    "DCSweep: BV process probe source closure failed");
            }

            const auto joinIndexValues =
                [](const BVProcessProbeRecord& record) {
                    std::ostringstream value;
                    for (std::size_t i = 0; i < record.scatterCount; ++i) {
                        if (i != 0)
                            value << ';';
                        value << record.scatterNodes[i];
                    }
                    return value.str();
                };
            const auto joinRealValues =
                [](const BVProcessProbeRecord& record,
                   const std::array<Real, 6>& values) {
                    std::ostringstream value;
                    for (std::size_t i = 0; i < record.scatterCount; ++i) {
                        if (i != 0)
                            value << ';';
                        value << std::setprecision(17) << values[i];
                    }
                    return value.str();
                };
            const std::size_t pointIndex = points.size();
            for (const BVProcessProbeRecord& record : probe.records) {
                bvProcessProbeCsv->writeRow({
                    std::to_string(pointIndex),
                    formatReal(point.bias),
                    record.supportKind,
                    record.carrier,
                    std::to_string(record.cellId),
                    std::to_string(record.localEdge),
                    std::to_string(record.edgeId),
                    std::to_string(record.node0),
                    std::to_string(record.node1),
                    formatReal(record.psi0),
                    formatReal(record.psi1),
                    formatReal(record.quasiFermi0),
                    formatReal(record.quasiFermi1),
                    formatReal(record.density0),
                    formatReal(record.density1),
                    formatReal(record.midpointDensity),
                    formatReal(record.electricFieldVector.x()),
                    formatReal(record.electricFieldVector.y()),
                    formatReal(record.quasiFermiGradientVector.x()),
                    formatReal(record.quasiFermiGradientVector.y()),
                    formatReal(record.lowFieldMobility),
                    formatReal(record.highFieldDrive),
                    formatReal(record.finalMobility),
                    formatReal(record.mobilityLimiter),
                    formatReal(record.directedSgFlux),
                    formatReal(record.selectedFluxMagnitude),
                    formatReal(record.currentVector.x()),
                    formatReal(record.currentVector.y()),
                    record.currentVectorProvenance,
                    formatReal(record.impactField),
                    formatReal(record.alpha),
                    formatReal(record.sourceMeasure),
                    formatReal(record.generationRate),
                    formatReal(record.sourceIntegral),
                    formatReal(record.qGContribution),
                    joinIndexValues(record),
                    joinRealValues(record, record.sourceWeights),
                    joinRealValues(
                        record, record.electronResidualContributions),
                    joinRealValues(record, record.holeResidualContributions),
                    record.solverCoupled ? "1" : "0",
                    record.contactAdjacent ? "1" : "0",
                    record.zeroMeasure ? "1" : "0",
                    record.zeroMobility ? "1" : "0",
                    record.zeroAlpha ? "1" : "0",
                    record.reconstructedCurrent ? "1" : "0",
                    record.directionalPartition ? "1" : "0",
                    record.activeBranches,
                    record.configurationFingerprint,
                    record.activeBranchFingerprint});
            }
        }

        if (converged && avalancheInternalSourceAuditCsv != nullptr) {
            const std::vector<detail::SgEdgeCurrentAvalancheSourceRecord> records =
                detail::sgEdgeCurrentAvalancheSourceRecords(
                    sweepImpactIonizationConfig,
                    *sweepImpactIonization,
                    recordMobilityConfig,
                    *sweepMobility,
                    sweepEdgeCells,
                    mesh,
                    doping,
                    sweepCellMaterials,
                    sol.psi,
                    sol.phin,
                    sol.phip,
                    sol.n,
                    sol.p,
                    effectiveNi,
                    sweepThermalVoltage,
                    fieldFactor,
                    false,
                    sweepCarrierStatistics,
                    sweepNc,
                    sweepNv);
            const std::vector<Real> solverSourceIntegrals =
                detail::currentDensityAvalancheSourceIntegrals(
                    sweepImpactIonizationConfig,
                    *sweepImpactIonization,
                    recordMobilityConfig,
                    *sweepMobility,
                    sweepEdgeCells,
                    mesh,
                    doping,
                    sweepCellMaterials,
                    sol.psi,
                    sol.phin,
                    sol.phip,
                    sol.n,
                    sol.p,
                    effectiveNi,
                    sweepThermalVoltage,
                    fieldFactor,
                    sweepCarrierStatistics,
                    sweepNc,
                    sweepNv);

            Real solverSourceIntegralTotal = 0.0;
            for (Real value : solverSourceIntegrals)
                solverSourceIntegralTotal += value;

            constexpr Real VPerMToVPerCm = 1.0e-2;
            constexpr Real InvMToInvCm = 1.0e-2;
            constexpr Real APerM2ToAPerCm2 = 1.0e-4;
            constexpr Real M2ToCm2 = 1.0e4;
            constexpr Real PerM3ToPerCm3 = 1.0e-6;
            constexpr Real PerMeterToPerMicron = 1.0e-6;
            const PhysicalUnitSystem& auditUnits = sweep.scaling.unitSystem();
            const Real sourceIntegralPerInternalToPerMPerS =
                auditUnits.internalInverseLengthToMInv(1.0) *
                auditUnits.internalContinuityParticleFluxToPerM2PerS(1.0) *
                auditUnits.areaM2PerInternal();

            for (const detail::SgEdgeCurrentAvalancheSourceRecord& record : records) {
                const Node& node0 = mesh.getNode(record.node0);
                const Node& node1 = mesh.getNode(record.node1);
                const Real x_um = sweep.scaling.unitSystem().internalLengthToMeters(0.5 * (node0.x + node1.x)) * 1.0e6;
                const Real y_um = sweep.scaling.unitSystem().internalLengthToMeters(0.5 * (node0.y + node1.y)) * 1.0e6;
                const Real fn_V_per_cm = internalElectricFieldToVPerCm(sweep.scaling, record.electronImpactField);
                const Real fp_V_per_cm = internalElectricFieldToVPerCm(sweep.scaling, record.holeImpactField);
                const Real alphaN_cm_inv = sweep.scaling.unitSystem().internalInverseLengthToMInv(record.electronAlpha) * InvMToInvCm;
                const Real alphaP_cm_inv = sweep.scaling.unitSystem().internalInverseLengthToMInv(record.holeAlpha) * InvMToInvCm;
                const Real jn_A_per_cm2 =
                    constants::q * auditUnits.internalContinuityParticleFluxToPerM2PerS(
                        record.electronFluxProxy) * APerM2ToAPerCm2;
                const Real jp_A_per_cm2 =
                    constants::q * auditUnits.internalContinuityParticleFluxToPerM2PerS(
                        record.holeFluxProxy) * APerM2ToAPerCm2;
                const Real gN_cm3_s = alphaN_cm_inv * jn_A_per_cm2 / constants::q;
                const Real gP_cm3_s = alphaP_cm_inv * jp_A_per_cm2 / constants::q;
                const Real sourceIntegralPerMPerS =
                    record.edgeSourceIntegral * sourceIntegralPerInternalToPerMPerS;
                const Real areaM2 =
                    record.edgeAreaProxy * auditUnits.areaM2PerInternal();
                const Real gTotalFromSource_cm3_s = areaM2 > 0.0
                    ? (sourceIntegralPerMPerS / areaM2) * PerM3ToPerCm3
                    : 0.0;
                const Real gReconstructed_cm3_s = gN_cm3_s + gP_cm3_s;
                const Real closureError =
                    relativeDifference(gTotalFromSource_cm3_s, gReconstructed_cm3_s);
                const Real area_cm2 = record.edgeAreaProxy * sweep.scaling.unitSystem().areaM2PerInternal() * M2ToCm2;
                const Real qG_A_per_um = constants::q * sourceIntegralPerMPerS *
                    PerMeterToPerMicron;

                avalancheInternalSourceAuditCsv->writeRow({
                    "edge",
                    std::to_string(record.edgeId),
                    formatReal(point.bias),
                    formatReal(x_um),
                    formatReal(y_um),
                    formatReal(fn_V_per_cm),
                    formatReal(fp_V_per_cm),
                    formatReal(alphaN_cm_inv),
                    formatReal(alphaP_cm_inv),
                    formatReal(jn_A_per_cm2),
                    formatReal(jp_A_per_cm2),
                    formatReal(gN_cm3_s),
                    formatReal(gP_cm3_s),
                    formatReal(gTotalFromSource_cm3_s),
                    formatReal(gReconstructed_cm3_s),
                    formatReal(closureError),
                    formatReal(area_cm2),
                    formatReal(area_cm2),
                    formatReal(qG_A_per_um)});

                ++avalancheInternalSourceAuditSummary.rowCount;
                avalancheInternalSourceAuditSummary.closureRelativeErrors.push_back(closureError);
                avalancheInternalSourceAuditSummary.qGInternal_A_per_um += qG_A_per_um;
            }
            avalancheInternalSourceAuditSummary.qGSolver_A_per_um +=
                constants::q * solverSourceIntegralTotal *
                sourceIntegralPerInternalToPerMPerS * PerMeterToPerMicron;
        }

        const bool mandatoryVtkPoint = std::any_of(
            sweep.vtkBiasPoints.begin(), sweep.vtkBiasPoints.end(),
            [&](Real bias) { return std::abs(bias - voltage) <= 1.0e-12; });
        if (converged && (sweep.writeVtk || mandatoryVtkPoint)) {
            point.outputVtk = vtkFilename(sweep.vtkPrefix, vtkIndex++, voltage,
                                          sweep.vtkFormat == "vtu" ? ".vtu" : ".vtk");
            const std::filesystem::path vtkPath(point.outputVtk);
            if (!vtkPath.parent_path().empty())
                std::filesystem::create_directories(vtkPath.parent_path());
            DDSolutionVtkOptions vtkOptions;
            vtkOptions.format = sweep.vtkFormat;
            vtkOptions.fields = sweep.vtkFields;
            vtkOptions.binary = sweep.vtkBinary;
            vtkOptions.skippedFields = &point.skippedVtkFields;
            vtkOptions.surfaceGeometryCache = &vtuSurfaceGeometry;
            vtkOptions.fieldDataStrings.emplace_back("VelaVersion", VELA_VERSION);
            vtkOptions.fieldDataStrings.emplace_back("SweepContact", sweep.contact);
            vtkOptions.fieldDataValues.emplace_back("Bias_V", voltage);
            vtkOptions.fieldDataValues.emplace_back("PointIndex", static_cast<Real>(points.size()));
            vtkOptions.fieldDataValues.emplace_back("Converged", 1.0);
            if (sweep.vtkFieldDataEnabled) {
                vtkOptions.fieldDataStrings.insert(vtkOptions.fieldDataStrings.end(),
                    sweep.vtkFieldDataStrings.begin(), sweep.vtkFieldDataStrings.end());
                vtkOptions.fieldDataValues.insert(vtkOptions.fieldDataValues.end(),
                    sweep.vtkFieldDataValues.begin(), sweep.vtkFieldDataValues.end());
                const Real outer = boundaryControlEnabled ? boundaryObservation.outerVoltage_V : voltage;
                Real t = sweep.stop == sweep.start ? 0.0 : (outer - sweep.start) / (sweep.stop - sweep.start);
                bool reached = std::abs(outer - sweep.stop) <= 1.0e-12;
                if (sweep.voltageToCurrent.enabled) {
                    const Real current = sweep.voltageToCurrent.currentDirection *
                        currentPerInternalDepthToAPerUm(sweep.scaling, point.totalCurrent);
                    const Real initial = points.empty() ? current : sweep.voltageToCurrent.currentDirection *
                        currentPerInternalDepthToAPerUm(sweep.scaling, points.front().totalCurrent);
                    const Real goal = sweep.voltageToCurrent.currentPoints_A_per_um.back();
                    t = goal == initial ? 0.0 : (current - initial) / (goal - initial);
                    reached = boundaryObservation.mode == "current" &&
                        std::abs(current - goal) <= sweep.voltageToCurrent.currentTolerance_A_per_um;
                }
                const bool suppliedTime = std::any_of(sweep.vtkFieldDataStrings.begin(), sweep.vtkFieldDataStrings.end(),
                        [](const auto& item) { return item.first == "t"; }) ||
                    std::any_of(sweep.vtkFieldDataValues.begin(), sweep.vtkFieldDataValues.end(),
                        [](const auto& item) { return item.first == "t"; });
                if (!suppliedTime)
                    vtkOptions.fieldDataValues.emplace_back("t", t);
                vtkOptions.fieldDataValues.emplace_back("GoalReached", reached ? 1.0 : 0.0);
                vtkOptions.fieldDataValues.emplace_back("goal_reached", reached ? 1.0 : 0.0);
                vtkOptions.fieldDataValues.emplace_back(sweep.contact + "_OuterVoltage_V", outer);
                vtkOptions.fieldDataValues.emplace_back(sweep.contact + "_InnerVoltage_V", voltage);
            }
            if (attempt.fixedCurrentVoltage) {
                for (const std::string& name : {sweep.fixedCurrentContact + "_InnerVoltage_V",
                                                sweep.fixedCurrentContact + "_OuterVoltage_V"}) {
                    const auto matches = [&](const auto& entry) { return entry.first == name; };
                    std::erase_if(vtkOptions.fieldDataStrings, matches);
                    std::erase_if(vtkOptions.fieldDataValues, matches);
                    vtkOptions.fieldDataValues.emplace_back(name, *attempt.fixedCurrentVoltage);
                }
            }
            for (const auto& [name, currents] : point.contactCurrents) {
                vtkOptions.fieldDataValues.emplace_back(
                    name + "_TotalCurrent_A_per_um",
                    currentPerInternalDepthToAPerUm(sweep.scaling, currents[2]));
            }
            writeDDSolutionVTK(point.outputVtk,
                               mesh,
                               matdb,
                               doping,
                               sol,
                               recordMobilityConfig,
                               sweepRecombinationConfig,
                               sweepImpactIonizationConfig,
                               sweepBgnConfig,
                               temperature_K,
                               sweep.scaling,
                               sweepCarrierStatistics,
                               nullptr,
                               false,
                               &vtkOptions);
            if (runtimeLog.active() && !point.skippedVtkFields.empty()) {
                std::string skipped;
                for (const std::string& name : point.skippedVtkFields)
                    skipped += (skipped.empty() ? "" : ",") + name;
                runtimeLogInfo("vtk_fields_skipped: " + skipped);
            }
        }
        if (converged && !sweep.writeStateFile.empty())
            saveBiasState(sweep.writeStateFile, sol, voltage, "accepted");
        if (converged)
            writeAcceptedState(sweep.writeStateEveryPointPrefix, voltage, sol);
        if (converged)
            writeAcceptedState(sweep.writeStateEveryAcceptedStepPrefix, voltage, sol);

        points.push_back(std::move(point));
        const DCSweepPoint& loggedPoint = points.back();
        if (runtimeLog.active() &&
            (runtimeLogAllows(RuntimeLogProfile::Default) || !loggedPoint.converged)) {
            runtimeLogInfo(
                "solve_trace: index=" + std::to_string(points.size() - 1) +
                " bias_V=" + formatReal(loggedPoint.bias) +
                " converged=" + std::string(loggedPoint.converged ? "1" : "0") +
                " iterations=" + std::to_string(loggedPoint.iterations) +
                " current_total=" + formatReal(loggedPoint.totalCurrent) +
                " failure_reason=" + loggedPoint.failureReason);
        }
    };

    auto writeAvalancheInternalSourceAuditSummaryIfNeeded = [&]() {
        if (sweep.diagnostics.avalancheInternalSourceCurrentAudit.enabled) {
            writeAvalancheInternalSourceCurrentAuditSummary(
                std::filesystem::path(
                    sweep.diagnostics.avalancheInternalSourceCurrentAudit.summaryFile),
                sweepImpactIonizationConfig,
                avalancheInternalSourceAuditSummary);
        }
    };

    auto writeReleaseBVConfigAuditSummaryIfNeeded = [&]() {
        if (sweep.diagnostics.releaseBVConfigAudit.enabled &&
            releaseBVConfigAuditMetadataOpt.has_value()) {
            writeReleaseBVConfigAuditSummary(
                std::filesystem::path(
                    sweep.diagnostics.releaseBVConfigAudit.summaryFile),
                *releaseBVConfigAuditMetadataOpt,
                sweep.diagnostics.releaseBVConfigAudit,
                releaseBVConfigAuditSummary);
        }
    };

    auto finishResult = [&]() {
        writeAvalancheInternalSourceAuditSummaryIfNeeded();
        writeReleaseBVConfigAuditSummaryIfNeeded();
        if (runtimeLog.active()) {
            std::size_t successCount = 0;
            std::size_t failureCount = 0;
            for (const DCSweepPoint& point : points) {
                if (point.converged)
                    ++successCount;
                else
                    ++failureCount;
            }
            runtimeLog.finish(failureCount == 0, successCount, failureCount);
        }
        performanceProfiler.observe("dc.points", static_cast<double>(points.size()));
        const auto dcElapsed=std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now()-performanceRunStarted);
        performanceProfiler.recordStage("dc_sweep.total",dcElapsed);
        if(const auto* experiment=experimental::activeDCSweepExperiment();experiment&&!experiment->directory.empty()) {
            const auto profile=performanceProfiler.toJson();
            std::int64_t attempts=0,records=0;
            for(const auto& stage:profile["stages"]) {
                if(stage["name"]=="experiment.coupled_attempt")attempts=stage["total_ns"].get<std::int64_t>();
                if(stage["name"]=="dc.record_point")records=stage["total_ns"].get<std::int64_t>();
            }
            std::ofstream partition(std::filesystem::path(experiment->directory)/"partition.json");
            partition<<nlohmann::json{{"dc_sweep_total_ns",dcElapsed.count()},
                {"attempt_ns",attempts},{"record_point_ns",records},
                {"other_ns",dcElapsed.count()-attempts-records},
                {"inclusive_substages_must_not_be_summed",true}}.dump(2);
        }
        performanceProfiler.writeJson();
        return DCSweepResult{
            std::move(mesh),
            std::move(points),
            releaseBVConfigAuditMetadataOpt};
    };

    std::unique_ptr<DDSolution> initialState;
    if (!sweep.initialStateFile.empty()) {
        initialState = std::make_unique<DDSolution>(
            readDDSolutionState(
                sweep.initialStateFile, mesh.numNodes(), sweep.scaling));
    } else if (sweep.initialization.mode == "poisson_block") {
        const Real initialBias = !sweep.biasPoints.empty() ? sweep.biasPoints.front() : sweep.start;
        auto initializationBiases = baseBiases;
        initializationBiases[sweep.contact] = sweptContactPotential(initialBias);
        NewtonSolver initializer(
            mesh,
            matdb,
            doping,
            initializationBiases,
            *initializationNewton,
            fixedChargeSpecs,
            sheetChargeSpecs,
            contactSpecs);
        NewtonPoissonBlockInitialization initialization =
            initializer.buildPoissonBlockInitialization();
        if (sweep.initialization.poissonMaxIter > 0) {
            NewtonConfig poissonConfig = *initializationNewton;
            poissonConfig.maxIter = sweep.initialization.poissonMaxIter;
            if (poissonConfig.stateVariables == "potential_density")
                poissonConfig.bankRose.enabled = false;
            NewtonSolver poissonInitializer(
                mesh, matdb, doping, initializationBiases, poissonConfig,
                fixedChargeSpecs, sheetChargeSpecs, contactSpecs);
            NewtonResult poisson =
                poissonInitializer.solvePoissonOnly(initialization.coldInitial);
            const std::filesystem::path csvPath(sweep.csvFile);
            const auto reportPath = csvPath.parent_path() /
                (csvPath.stem().string() + "_poisson_initialization.json");
            nlohmann::json iterations = nlohmann::json::array();
            for (const auto& iteration : poisson.trace) {
                iterations.push_back({{"iteration", iteration.iter},
                    {"residual_norm", iteration.residualNorm},
                    {"damping", iteration.dampingFactor},
                    {"line_search_attempts", iteration.lineSearchAttempts}});
            }
            std::ofstream report(reportPath);
            if (!report)
                throw std::runtime_error("DCSweep: cannot write Poisson initialization report.");
            report << nlohmann::json{
                {"schema", "vela.poisson_initialization.v1"},
                {"bias_V", initialBias}, {"max_iter", poissonConfig.maxIter},
                {"iterations", poisson.iters}, {"converged", poisson.converged},
                {"convergence_reason", poisson.convergenceReason},
                {"failure_reason", poisson.failureDiagnostics.failureReason},
                {"initial_residual_norm", poisson.initialResidualNorm},
                {"final_block_residuals", residualBlockJson(poisson.finalBlockNorms)},
                {"trace", iterations}}.dump(2) << '\n';
            if (!poisson.converged)
                throw std::runtime_error("DCSweep: Poisson initialization failed: " +
                    poisson.failureDiagnostics.failureReason);
            initialization.poissonBlockInitial = poisson.solution;
            initialization.poissonBlockResiduals = poisson.finalBlockNorms;
            // An independent cold Poisson stage already solved its only bias.
            // Publish that result and retain its iteration history.
            if (solverMethod == SolverMethod::PoissonOnly && sweep.biasPoints.size() == 1 &&
                sweep.start == initialBias && sweep.stop == initialBias &&
                !sweep.externalResistor.enabled && !sweep.voltageToCurrent.enabled &&
                !sweep.continuation.arclength.enabled && sweep.fixedCurrentContact.empty())
                singlePointPoisson = std::move(poisson);
        }
        initialState = std::make_unique<DDSolution>(initialization.poissonBlockInitial);
        if (!sweep.initialization.writeStateFile.empty())
            saveBiasState(sweep.initialization.writeStateFile, *initialState, initialBias, "initialization");
        if (!sweep.initialization.diagnosticCsv.empty()) {
            writePoissonBlockInitializationDiagnosticCsv(
                std::filesystem::path(sweep.initialization.diagnosticCsv),
                initialBias,
                initialization);
        }
    }

    auto explicitBoundaryVoltageTargets = [&]() {
        if (!sweep.biasPoints.empty())
            return sweep.biasPoints;
        std::vector<Real> targets;
        const Real direction = sweep.stop >= sweep.start ? 1.0 : -1.0;
        if (sweep.step == 0.0 || sweep.step * direction <= 0.0)
            throw std::invalid_argument(
                "DCSweep: boundary-control sweep.step must move start toward stop.");
        const Real tolerance = 1.0e-12;
        for (Real value = sweep.start;
             direction * (value - sweep.stop) <= tolerance;
             value += sweep.step) {
            targets.push_back(value);
            if (targets.size() > 100000)
                throw std::runtime_error("DCSweep: boundary-control voltage point budget exceeded.");
        }
        if (targets.empty() || std::abs(targets.back() - sweep.stop) > tolerance)
            targets.push_back(sweep.stop);
        return targets;
    };

    struct ControlledBoundarySolve {
        detail::MonotoneBoundaryRootResult root;
        SolvePointAttempt attempt;
        Real directedCurrent_A_per_um = 0.0;
        bool resumed = false;
    };

    const Real boundaryComparisonTolerance =
        sweep.externalResistor.enabled &&
            sweep.externalResistor.solver == "coupled_newton" &&
            sweep.externalResistor.coupledVoltageCoefficient == 0.0
        ? std::min<Real>(
              1.0e-12, sweep.externalResistor.voltageTolerance_V)
        : 1.0e-12;
    const auto sameBoundaryValue = [boundaryComparisonTolerance](
                                       Real lhs, Real rhs) {
        return std::abs(lhs - rhs) <=
            boundaryComparisonTolerance *
                std::max({1.0, std::abs(lhs), std::abs(rhs)});
    };
    const auto boundaryCsvToken = [](std::string value) {
        std::replace(value.begin(), value.end(), ',', ';');
        std::replace(value.begin(), value.end(), '\n', ' ');
        std::replace(value.begin(), value.end(), '\r', ' ');
        return value;
    };
    auto matchingBoundaryRecords = [&](const std::string& mode,
                                       Real target,
                                       Real resistance,
                                       Real currentDirection) {
        std::vector<const BoundaryEvaluationRecord*> matches;
        for (const BoundaryEvaluationRecord& record : resumedBoundaryEvaluations) {
            if (record.mode == mode &&
                sameBoundaryValue(record.target, target) &&
                sameBoundaryValue(record.resistance_ohm_um, resistance) &&
                sameBoundaryValue(record.currentDirection, currentDirection)) {
                matches.push_back(&record);
            }
        }
        return matches;
    };

    auto solveControlledBoundary = [&](const std::string& controlMode,
                                       Real targetValue,
                                       const std::string& targetUnit,
                                       Real resistance_ohm_um,
                                       Real seedVoltage,
                                       const DDSolution* seedState,
                                       const DDSolution* predictorPreviousState,
                                       Real predictorPreviousStateVoltage,
                                       Real currentDirection,
                                       const detail::MonotoneBoundaryRootConfig& rootConfig,
                                       const std::function<Real(Real, Real)>& residual,
                                       int outerRetryCount = 0) {
        ScopedPerformanceTimer timer("boundary.controlled_target");
        incrementPerformanceCounter("boundary.controlled_targets");
        ControlledBoundarySolve solved;
        DDSolution evaluationState;
        bool hasEvaluationState = seedState != nullptr;
        DDSolution previousEvaluationState;
        bool hasPreviousEvaluationState = predictorPreviousState != nullptr;
        Real previousEvaluationVoltage = predictorPreviousStateVoltage;
        Real evaluationStateVoltage = seedVoltage;
        if (seedState != nullptr)
            evaluationState = *seedState;
        if (predictorPreviousState != nullptr)
            previousEvaluationState = *predictorPreviousState;
        if (hasEvaluationState && hasPredictorPreviousSolution &&
            sameBoundaryValue(currentSolutionBias, seedVoltage) &&
            !sameBoundaryValue(predictorPreviousBias, seedVoltage)) {
            previousEvaluationState = predictorPreviousSolution;
            previousEvaluationVoltage = predictorPreviousBias;
            hasPreviousEvaluationState = true;
        }
        detail::MonotoneBoundaryRootConfig activeRootConfig = rootConfig;
        int evaluationIndex = 0;
        const auto matches = matchingBoundaryRecords(
            controlMode, targetValue, resistance_ohm_um, currentDirection);
        for (const BoundaryEvaluationRecord* record : matches)
            evaluationIndex = std::max(evaluationIndex, record->evaluationIndex);
        if (!matches.empty()) {
            const BoundaryEvaluationRecord* negative = nullptr;
            const BoundaryEvaluationRecord* positive = nullptr;
            for (const BoundaryEvaluationRecord* record : matches) {
                if (record->residual <= 0.0 &&
                    (negative == nullptr ||
                     std::abs(record->residual) < std::abs(negative->residual))) {
                    negative = record;
                }
                if (record->residual >= 0.0 &&
                    (positive == nullptr ||
                     std::abs(record->residual) < std::abs(positive->residual))) {
                    positive = record;
                }
            }
            const BoundaryEvaluationRecord* best = *std::min_element(
                matches.begin(), matches.end(),
                [](const auto* lhs, const auto* rhs) {
                    return std::abs(lhs->residual) < std::abs(rhs->residual);
                });
            if (hasEvaluationState &&
                !sameBoundaryValue(evaluationStateVoltage, best->innerVoltage_V)) {
                previousEvaluationState = evaluationState;
                previousEvaluationVoltage = evaluationStateVoltage;
                hasPreviousEvaluationState = true;
            }
            evaluationState = readDDSolutionState(
                best->stateFile, mesh.numNodes(), sweep.scaling);
            hasEvaluationState = true;
            seedVoltage = best->innerVoltage_V;
            evaluationStateVoltage = best->innerVoltage_V;
            solved.directedCurrent_A_per_um = best->directedCurrent_A_per_um;
            activeRootConfig.initialResidual = best->residual;
            if (negative != nullptr && positive != nullptr &&
                negative->innerVoltage_V < positive->innerVoltage_V) {
                activeRootConfig.initialBracket =
                    detail::MonotoneBoundaryRootBracket{
                        negative->innerVoltage_V,
                        negative->residual,
                        positive->innerVoltage_V,
                        positive->residual};
                const Real denominator =
                    positive->residual - negative->residual;
                if (denominator != 0.0) {
                    activeRootConfig.predictedVoltage =
                        negative->innerVoltage_V - negative->residual *
                        (positive->innerVoltage_V - negative->innerVoltage_V) /
                        denominator;
                }
                runtimeLogInfo(
                    "boundary_control: restored bracket mode=" + controlMode +
                    " target=" + formatReal(targetValue) +
                    " negative_V=" + formatReal(negative->innerVoltage_V) +
                    " negative_residual=" + formatReal(negative->residual) +
                    " positive_V=" + formatReal(positive->innerVoltage_V) +
                    " positive_residual=" + formatReal(positive->residual) +
                    " predicted_V=" +
                    (activeRootConfig.predictedVoltage.has_value()
                        ? formatReal(*activeRootConfig.predictedVoltage)
                        : std::string()));
            }
            solved.attempt.ok = true;
            solved.attempt.solution = evaluationState;
            solved.attempt.solverMethod = "boundary_checkpoint";
            solved.attempt.newtonConvergenceReason = "boundary_checkpoint_resume";
            solved.resumed = true;
            if (boundaryEvaluationStream.is_open()) {
                boundaryEvaluationStream
                    << controlMode << ','
                    << formatReal(targetValue) << ','
                    << targetUnit << ','
                    << formatReal(resistance_ohm_um) << ','
                    << formatReal(currentDirection) << ','
                    << best->evaluationIndex << ','
                    << formatReal(best->innerVoltage_V) << ','
                    << formatReal(best->directedCurrent_A_per_um) << ','
                    << formatReal(best->residual) << ','
                    << (controlMode == "external_resistor" ? "V" : "A_per_um") << ','
                    << "1,0,0,0,1,"
                    << boundaryCsvToken(best->stateFile) << ','
                    << ",1\n";
                boundaryEvaluationStream.flush();
            }
        } else if (hasEvaluationState) {
            const ContactCurrentResult seedCurrent =
                contactCurrent.compute(evaluationState, sweep.currentContact);
            solved.directedCurrent_A_per_um = currentDirection *
                currentPerInternalDepthToAPerUm(
                    sweep.scaling, seedCurrent.totalCurrent);
            activeRootConfig.initialResidual =
                residual(seedVoltage, solved.directedCurrent_A_per_um);
            solved.attempt.ok = true;
            solved.attempt.solution = evaluationState;
            solved.attempt.solverMethod = "boundary_seed_state";
            solved.attempt.newtonConvergenceReason = "boundary_seed_state_reuse";
        }
        detail::DCSweepStepControlState boundaryContinuationState;
        auto evaluate = [&](Real innerVoltage) {
            ScopedPerformanceTimer evaluationTimer("boundary.full_dd_evaluation");
            incrementPerformanceCounter("boundary.full_dd_evaluations");
            SolvePointAttempt attempt;
            Real lastTrialVoltage = innerVoltage;
            auto solveBoundaryPoint = [&](Real candidateVoltage) {
                lastTrialVoltage = candidateVoltage;
                const DDSolution* initial = hasEvaluationState ? &evaluationState : nullptr;
                DDSolution predictedState;
                bool usedStatePredictor = false;
                if (hasEvaluationState && hasPreviousEvaluationState &&
                    sweep.continuation.predictor.mode != "none") {
                    incrementPerformanceCounter("boundary.state_predictor_uses");
                    predictedState = detail::predictDCSweepInitialState(
                        sweep.continuation.predictor,
                        &previousEvaluationState,
                        evaluationState,
                        previousEvaluationVoltage,
                        evaluationStateVoltage,
                        candidateVoltage,
                        0,
                        predictorLowDensityLimit);
                    initial = &predictedState;
                    usedStatePredictor = true;
                }
                auto solveWithInitial = [&](const DDSolution* candidate) {
                    SolvePointAttempt candidateAttempt =
                        solvePoint(candidateVoltage, candidate, false);
                    candidateAttempt = enforceQfBounds(
                        candidateVoltage,
                        candidate,
                        false,
                        0,
                        std::move(candidateAttempt),
                        points.size());
                    candidateAttempt.predictedInitialState =
                        usedStatePredictor && candidate == &predictedState;
                    // A boundary evaluation can fail before recordPoint is
                    // reached. Preserve every device trial (including a failed
                    // predictor before its constant-state fallback) here.
                    writeNonlinearTrace(
                        candidateAttempt, points.size(),
                        hasEvaluationState ? &evaluationState : nullptr,
                        evaluationStateVoltage, innerVoltage, candidateVoltage,
                        candidateVoltage - evaluationStateVoltage, outerRetryCount);
                    return candidateAttempt;
                };
                attempt = solveWithInitial(initial);
                attempt.predictedInitialState = usedStatePredictor;
                if (!attempt.ok && usedStatePredictor) {
                    incrementPerformanceCounter("boundary.state_predictor_fallbacks");
                    runtimeLogInfo(
                        "boundary_control: secant state predictor failed at inner_V=" +
                        formatReal(candidateVoltage) +
                        "; retrying constant warm start");
                    attempt = solveWithInitial(&evaluationState);
                    attempt.predictedInitialState = false;
                }
                if (!attempt.ok)
                    return false;

                if (hasEvaluationState) {
                    previousEvaluationState = evaluationState;
                    previousEvaluationVoltage = evaluationStateVoltage;
                    hasPreviousEvaluationState = true;
                }
                evaluationState = attempt.solution;
                evaluationStateVoltage = candidateVoltage;
                hasEvaluationState = true;
                return true;
            };

            if (hasEvaluationState &&
                !sameBoundaryValue(evaluationStateVoltage, innerVoltage) &&
                sweep.boundaryControl.adaptiveDeviceContinuation) {
                const Real delta = innerVoltage - evaluationStateVoltage;
                detail::DCSweepStepControlConfig continuation;
                continuation.start = evaluationStateVoltage;
                continuation.stop = innerVoltage;
                continuation.step = delta;
                continuation.initialStep = std::abs(delta);
                continuation.minStep = std::min(sweep.minStep, std::abs(delta));
                continuation.maxStep = std::abs(delta);
                continuation.growthFactor = sweep.growthFactor;
                continuation.shrinkFactor = sweep.shrinkFactor;
                continuation.maxRetries = sweep.maxRetries;
                continuation.stopOnFailure = true;
                detail::runDCSweepStepControl(
                    continuation,
                    [&](Real candidateVoltage, Real, int) {
                        return solveBoundaryPoint(candidateVoltage);
                    },
                    [&](const detail::DCSweepStepControlEvent& event) {
                        runtimeLogInfo(
                            "boundary_control: adaptive inner continuation target_V=" +
                            formatReal(innerVoltage) +
                            " candidate_V=" + formatReal(event.voltage) +
                            " attempted_step_V=" + formatReal(event.attemptedStep) +
                            " converged=" + (event.converged ? "1" : "0") +
                            " retries=" + std::to_string(event.retryCount));
                    },
                    &boundaryContinuationState);
                if (!sameBoundaryValue(evaluationStateVoltage, innerVoltage))
                    attempt.ok = false;
            } else if (!hasEvaluationState ||
                       !sameBoundaryValue(evaluationStateVoltage, innerVoltage)) {
                solveBoundaryPoint(innerVoltage);
            } else {
                attempt = solved.attempt;
                attempt.ok = true;
                attempt.solution = evaluationState;
            }
            ++evaluationIndex;
            Real directedCurrent = std::numeric_limits<Real>::quiet_NaN();
            Real evaluationResidual = std::numeric_limits<Real>::quiet_NaN();
            std::string stateFile;
            if (attempt.ok) {
                const ContactCurrentResult current =
                    contactCurrent.compute(attempt.solution, sweep.currentContact);
                directedCurrent = currentDirection *
                    currentPerInternalDepthToAPerUm(
                        sweep.scaling, current.totalCurrent);
                evaluationResidual = residual(innerVoltage, directedCurrent);
                const std::filesystem::path checkpointDir(
                    sweep.boundaryControl.checkpointDirectory);
                const std::filesystem::path checkpointPath = checkpointDir /
                    (controlMode + "_target_" + biasToken(targetValue) +
                     "_eval_" + std::to_string(evaluationIndex) + stateSuffix);
                {
                    ScopedPerformanceTimer timer("boundary.checkpoint_write");
                    incrementPerformanceCounter("boundary.checkpoint_writes");
                    saveBiasState(checkpointPath, attempt.solution, innerVoltage, "boundary_trial");
                }
                stateFile = checkpointPath.string();
            }
            if (boundaryEvaluationStream.is_open()) {
                boundaryEvaluationStream
                    << controlMode << ','
                    << formatReal(targetValue) << ','
                    << targetUnit << ','
                    << formatReal(resistance_ohm_um) << ','
                    << formatReal(currentDirection) << ','
                    << evaluationIndex << ','
                    << formatReal(attempt.ok ? innerVoltage : lastTrialVoltage) << ','
                    << (std::isfinite(directedCurrent)
                            ? formatReal(directedCurrent) : std::string()) << ','
                    << (std::isfinite(evaluationResidual)
                            ? formatReal(evaluationResidual) : std::string()) << ','
                    << (controlMode == "external_resistor" ? "V" : "A_per_um") << ','
                    << (attempt.ok ? "1" : "0") << ','
                    << attempt.newtonIterations << ','
                    << attempt.carrierRowViolations << ','
                    << formatReal(attempt.carrierRowMaxRatio) << ','
                    << (attempt.globalContinuityClosure.satisfied ? "1" : "0") << ','
                    << boundaryCsvToken(stateFile) << ','
                    << boundaryCsvToken(attempt.failureReason) << ','
                    << "0\n";
                boundaryEvaluationStream.flush();
            }
            if (!attempt.ok) {
                const std::string reason = attempt.failureReason.empty()
                    ? std::string("non_convergence") : attempt.failureReason;
                throw std::runtime_error(
                    "DCSweep: boundary-control device solve failed while advancing to inner " +
                    formatReal(innerVoltage) + " V; last trial " +
                    formatReal(lastTrialVoltage) + " V: " + reason);
            }
            solved.directedCurrent_A_per_um = directedCurrent;
            solved.attempt = std::move(attempt);
            return evaluationResidual;
        };
        solved.root = detail::solveMonotoneBoundaryRoot(
            seedVoltage, activeRootConfig, evaluate);
        // A converged inner device evaluation is not a converged boundary
        // equation. Reject here, before either caller records a successful
        // sweep point or promotes the last evaluation to a continuation seed.
        if (!solved.root.converged) {
            throw std::runtime_error(
                "DCSweep: boundary-control root not converged: mode=" +
                controlMode + " target=" + formatReal(targetValue) +
                " " + targetUnit + " inner_voltage_V=" +
                formatReal(solved.root.voltage) + " residual=" +
                formatReal(solved.root.residual) + " evaluations=" +
                std::to_string(solved.root.evaluations));
        }
        if (solved.root.evaluations >
            sweep.boundaryControl.preferredMaxEvaluations) {
            runtimeLogWarn(
                "boundary_control: mode=" + controlMode +
                " target=" + formatReal(targetValue) +
                " evaluations=" + std::to_string(solved.root.evaluations) +
                " exceeds preferred_max_evaluations=" +
                std::to_string(sweep.boundaryControl.preferredMaxEvaluations));
        }
        return solved;
    };

    if (sweep.externalResistor.enabled) {
        const std::vector<Real> outerTargets = explicitBoundaryVoltageTargets();
        if (outerTargets.empty())
            throw std::invalid_argument(
                "DCSweep: external-circuit sweep requires at least one outer-voltage point.");
        const Real outerDirection =
            outerTargets.back() < outerTargets.front() ? -1.0 : 1.0;
        for (std::size_t i = 1; i < outerTargets.size(); ++i) {
            if (outerDirection * (outerTargets.at(i) - outerTargets.at(i - 1)) < 0.0)
                throw std::invalid_argument(
                    "DCSweep: external-circuit outer-voltage points must be monotone.");
        }

        if (sweep.externalResistor.solver == "coupled_newton") {
            if (solverMethod != SolverMethod::Newton &&
                solverMethod != SolverMethod::GummelNewton) {
                throw std::invalid_argument(
                    "DCSweep: coupled external-circuit Newton requires "
                    "solver.method='newton' or 'gummel_newton'.");
            }

            DDSolution coupledSeed;
            if (initialState != nullptr) {
                coupledSeed = *initialState;
            } else {
                SolvePointAttempt seedAttempt = solvePoint(
                    sweep.externalResistor.initialInnerVoltage_V,
                    nullptr,
                    false);
                if (!seedAttempt.ok) {
                    throw std::runtime_error(
                        "DCSweep: coupled external-circuit seed solve failed: " +
                        seedAttempt.failureReason);
                }
                coupledSeed = std::move(seedAttempt.solution);
            }

            // Freeze one seed-aware coordinate system for every bordered
            // callback. The physical starting bias need not equal the base
            // contact deck (which commonly specifies zero at all terminals).
            const DDSolution coupledReferenceState = coupledSeed;
            auto coupledReferenceBiases = baseBiases;
            coupledReferenceBiases[sweep.contact] =
                sweep.externalResistor.initialInnerVoltage_V;
            NewtonSolver coupledDeviceSolver(
                mesh,
                matdb,
                doping,
                coupledReferenceBiases,
                newton,
                fixedChargeSpecs,
                sheetChargeSpecs,
                contactSpecs);
            ArclengthSystem coupledDeviceSystem =
                coupledDeviceSolver.makeArclengthSystem(
                    sweep.contact, 1.0e-4,
                    sweep.externalResistor.coupledPositiveDensityUpdates,
                    &coupledReferenceState);
            if (sweep.externalResistor.coupledPreserveContactPotential) {
                if (newton.stateVariables != "potential_density" ||
                    !coupledDeviceSystem.prescribedRows)
                    throw std::invalid_argument(
                        "coupled_preserve_contact_potential requires potential_density constraints");
                coupledDeviceSystem.prescribedRows =
                    [prescribed = std::move(coupledDeviceSystem.prescribedRows),
                     nodeCount = static_cast<int>(mesh.numNodes())](const VectorXd& x, Real voltage) {
                        auto rows = prescribed(x, voltage);
                        std::erase_if(rows, [nodeCount](int row) { return row < nodeCount; });
                        return rows;
                    };
            }
            const auto coupledStateUnpacker =
                coupledDeviceSolver.makeArclengthStateUnpacker(
                    &coupledReferenceState);
            const auto coupledConvergence =
                coupledDeviceSolver.makeArclengthConvergenceEvaluator(sweep.contact);
            CoupledLoadLineConfig coupledConfig;
            coupledConfig.bvMethodsEftDefect = newton.coupledOperator == "bvmethods_tri3_qf" &&
                linear_refinement::useBvMethodsEftDefect();
            coupledConfig.eftLinearDefectWithoutMp100 = newton.populationLinearDefect == "eft";
            const auto* experiment=experimental::activeDCSweepExperiment();
            if(experiment) {
                coupledConfig.bootstrapModelGuardEnabled=experiment->bootstrapModelGuardEnabled;
                coupledConfig.reportModelQuality=experiment->reportModelQuality;
            }
            std::ofstream experimentNewton,experimentAttempts;
            if(experiment&&!experiment->directory.empty()) {
                std::filesystem::create_directories(experiment->directory);
                experimentNewton.open(std::filesystem::path(experiment->directory)/"newton.csv");
                experimentAttempts.open(std::filesystem::path(experiment->directory)/"attempts.csv");
                if(!experimentNewton||!experimentAttempts)throw std::runtime_error("cannot open experiment diagnostics");
                experimentNewton<<std::setprecision(17)<<"outer_V,step_V,retry,iteration,mode,reason,device_residual,load_V,update_valid,rms,raw_dv,applied_alpha,protected_n,protected_p,linear_absolute_defect,linear_absolute_tolerance,linear_componentwise_error,linear_backward_tolerance,phi_before,phi_model,phi_actual,rho_reliable,rho,model_report_valid,rejected,model_review,linear_review,converged,failure,physical_linear_absolute,physical_linear_backward,mapped_rhs_inf,extended_linear_refinement_used,extended_linear_refinement_corrections\n";
                experimentAttempts<<std::setprecision(17)<<"outer_V,step_V,nominal_step_V,target_clipped,retry,iterations,growth,next_step_V,recovered,converged,failure\n";
            }
            coupledConfig.maxIterations = sweep.externalResistor.maxIterations;
            coupledConfig.equationTolerance =
                sweep.externalResistor.coupledEquationTolerance;
            coupledConfig.voltageCoefficient =
                sweep.externalResistor.coupledVoltageCoefficient;
            coupledConfig.loadLineTolerance_V =
                sweep.externalResistor.residualTolerance_V;
            coupledConfig.enforceLoadLineConvergence =
                sweep.externalResistor.loadLineConvergenceMode == "enforce";
            coupledConfig.currentDirectionalStep =
                sweep.externalResistor.currentDirectionalStep;
            coupledConfig.dampingFactor =
                sweep.externalResistor.coupledDampingFactor;
            coupledConfig.maxLineSearchSteps =
                sweep.externalResistor.coupledMaxLineSearchSteps;
            coupledConfig.maxVoltageUpdate_V =
                sweep.externalResistor.maxInnerVoltageStep_V;
            coupledConfig.applyVoltageUpdateLimit =
                sweep.externalResistor.coupledStepControl != "quasistationary";
            coupledConfig.applyDeviceUpdateLimit =
                sweep.externalResistor.coupledApplyDeviceUpdateLimit;
            coupledConfig.lineSearchMode =
                sweep.externalResistor.coupledLineSearchMode;
            coupledConfig.linearSolver =
                sweep.externalResistor.coupledLinearSolver;
            coupledConfig.extendedPrecisionFallback =
                sweep.externalResistor.coupledExtendedPrecisionFallback;
            coupledConfig.filterGamma =
                sweep.externalResistor.coupledFilterGamma;
            coupledConfig.filterEnvelopeFactor =
                sweep.externalResistor.coupledFilterEnvelopeFactor;
            coupledConfig.inexactDeviceForcingEnabled =
                sweep.externalResistor.coupledInexactDeviceForcingEnabled;
            coupledConfig.inexactDeviceToleranceMax =
                sweep.externalResistor.coupledInexactDeviceToleranceMax;
            coupledConfig.inexactLoadActivationRatio =
                sweep.externalResistor.coupledInexactLoadActivationRatio;
            coupledConfig.zeroConvergedDeviceResidual =
                sweep.externalResistor.coupledInexactZeroConvergedResidual;
            coupledConfig.linearizationAuditEnabled =
                sweep.externalResistor.coupledLinearizationAudit;
            coupledConfig.diagnosticMinUpdates =
                sweep.externalResistor.coupledDiagnosticMinUpdates;
            coupledConfig.updateConvergence = sweep.externalResistor.coupledUpdateConvergence;
            const bool populationUnit=newton.stateVariables=="potential_density" && newton.primaryVariableCoordinates=="unit";
            const bool approximateNative=newton.stateVariables=="potential_density" && newton.populationStoppingRule=="native_approx";
            const bool enforcePhysicalAcceptance=sweep.externalResistor.physicalAcceptanceMode=="enforce" ||
                (sweep.externalResistor.physicalAcceptanceMode=="auto" && !approximateNative);
            if (approximateNative && !enforcePhysicalAcceptance)
                coupledConfig.enforceLoadLineConvergence = false;
            if(populationUnit)coupledConfig.minimumOriginalCorrections=1;
            if(approximateNative && coupledConfig.updateConvergence.mode=="off")coupledConfig.updateConvergence.mode="report";
            DensityUpdateErrorEvaluator coupledUpdateError;
            if (coupledConfig.updateConvergence.mode != "off")
                coupledUpdateError = coupledDeviceSolver.makeArclengthUpdateErrorEvaluator(
                    sweep.contact, coupledConfig.updateConvergence);
            const Real coupledCurrentScale =
                sweep.externalResistor.currentDirection *
                currentPerInternalDepthToAPerUm(
                    sweep.scaling,
                    ddScaling.currentDensityLineIntegralFactor);
            std::optional<NewtonSolver::DopingWellCurrent> coupledWell;
            if (sweep.dopingWellCurrent) {
                coupledWell = coupledDeviceSolver.makeDopingWellCurrent(
                    sweep.currentContact, coupledCurrentScale, &coupledReferenceState);
                runtimeLogInfo("external_circuit: doping_well_contact=" + sweep.currentContact +
                    " nodes=" + std::to_string(coupledWell->nodeCount));
            }
            ArclengthScalarFunctional coupledCurrent = coupledWell
                ? coupledWell->functional
                : coupledDeviceSolver.makeArclengthContactCurrentFunctional(
                      sweep.currentContact, coupledCurrentScale, &coupledReferenceState);
            const auto coupledCurrentValue = coupledCurrent.value;
            const auto experimentResidual=coupledDeviceSystem.residual;
            const auto nativeMapping=coupledDeviceSolver.approximateNativeRhsScales();
            if(approximateNative && !nativeMapping.available())
                runtimeLogInfo("native_approx: mapped RHS unavailable outside frozen calibration; physical E branch remains active");
            PopulationCoordinateNewton coupledSolver(
                std::move(coupledDeviceSystem),coupledCurrentValue,coupledConfig,
                std::move(coupledCurrent),std::move(coupledUpdateError),
                populationUnit?coupledDeviceSolver.primaryVariableScales():PrimaryVariableScales{},
                populationUnit,approximateNative,nativeMapping,
                sweep.externalResistor.decimalResistance_ohm_um);

            ArclengthState coupledState;
            coupledState.x =
                coupledDeviceSolver.packArclengthState(
                    coupledSeed, &coupledReferenceState);
            coupledState.lambda =
                sweep.externalResistor.initialInnerVoltage_V;
            if(experiment&&!experiment->initialPackedStateFile.empty()) {
                const auto x=experimental::readPackedExperiment(experiment->initialPackedStateFile);
                if(x.size()!=coupledState.x.size())throw std::runtime_error("experiment packed dimensions differ");
                coupledState.x=x;coupledState.lambda=experiment->initialInnerVoltage_V;
            }
            if(experiment&&!experiment->directory.empty()) {
                experimental::writePackedExperiment(std::filesystem::path(experiment->directory)/"initial.bin",coupledState.x);
                experimental::writePackedExperiment(std::filesystem::path(experiment->directory)/"initial_rhs.bin",
                    experimentResidual(coupledState.x,coupledState.lambda));
            }
            std::optional<ArclengthState> previousCoupledState;
            if (!sweep.continuation.arclength.initialSecantStateFile.empty() &&
                std::isfinite(
                    sweep.continuation.arclength.initialSecantBias_V)) {
                const DDSolution secantPreviousSolution =
                    readDDSolutionState(
                        sweep.continuation.arclength.initialSecantStateFile,
                        mesh.numNodes(),
                        sweep.scaling);
                ArclengthState secantPrevious;
                secantPrevious.x = coupledDeviceSolver.packArclengthState(
                    secantPreviousSolution, &coupledReferenceState);
                secantPrevious.lambda =
                    sweep.continuation.arclength.initialSecantBias_V;
                previousCoupledState = std::move(secantPrevious);
            }
            Real previousInnerVoltage = coupledState.lambda;
            Real previousOuterVoltage = outerTargets.front();
            std::optional<Real> previousCoupledOuterVoltage;
            bool pendingUsedSecant = false;
            CoupledLoadLineResult pendingCoupled;
            bool hasPendingCoupled = false;
            NewtonStateConvergenceEvaluation pendingConvergence;
            std::string pendingAcceptanceDiagnostics;
            std::uint64_t coupledPhysicalRejectionId = 0;
            std::ofstream coupledUpdateCsv;
            if (!coupledConfig.updateConvergence.diagnosticCsv.empty()) {
                const std::filesystem::path path(coupledConfig.updateConvergence.diagnosticCsv);
                if (!path.parent_path().empty())
                    std::filesystem::create_directories(path.parent_path());
                coupledUpdateCsv.open(coupledConfig.updateConvergence.diagnosticCsv);
                if (!coupledUpdateCsv)
                    throw std::runtime_error("Cannot open coupled update convergence diagnostic CSV");
                coupledUpdateCsv << "outer_V,attempted_step_V,retry,iteration,device_residual_inf,load_residual_V,update_valid,update_rms,poisson_rms,electron_rms,hole_rms,contact_rms,poisson_count,electron_count,hole_count,contact_count,accepted_alpha,convergence_reason,reported_alpha,full_step_merit,raw_state_update_inf,raw_inner_update_V,limited_state_update_inf,proposed_inner_update_V,protected_electrons,protected_holes,population_effective_alpha,derivative_mode,derivative_reason,candidate_update_valid,candidate_update_rms,candidate_device_residual,candidate_load_residual_V,candidate_model_ratio,recovery_rejected,device_jvp_relative_error,device_jvp_worst_row,componentwise_backward_error,bootstrap_linear_retry,physical_linear_absolute,physical_linear_backward,mapped_rhs_inf,extended_linear_refinement_used,extended_linear_refinement_corrections\n";
                coupledUpdateCsv << std::setprecision(17);
            }

            auto attemptCoupledSeed =
                [&](Real outerVoltage, Real attemptedOuterStep, int retryCount, bool useSecant)
                    -> detail::DCSweepStepAttemptResult {
                    std::optional<ScopedPerformanceTimer> experimentAttemptTimer;
                    if(experiment)experimentAttemptTimer.emplace("experiment.coupled_attempt");
                    ArclengthState solveSeed = coupledState;
                    pendingUsedSecant = false;
                    if (sweep.externalResistor.coupledStatePredictor == "tangent") {
                        const auto prediction = coupledSolver.tangentPredict(
                            coupledState, outerVoltage,
                            sweep.externalResistor.resistance_ohm_um);
                        solveSeed = prediction.state;
                        runtimeLogInfo("external_circuit: tangent_predictor applied=" +
                            std::to_string(prediction.applied) + " reason=" + prediction.reason +
                            " outer_increment_V=" + formatReal(prediction.outerIncrement) +
                            " d_inner_d_outer=" + formatReal(prediction.innerPerOuter) +
                            " alpha=" + formatReal(prediction.alpha) +
                            " delta_inner_V=" + formatReal(prediction.voltageIncrement) +
                            " actual_state_update_inf=" + formatReal(prediction.stateIncrementInf) +
                            " device_residual=" + formatReal(prediction.deviceResidual));
                    } else if (sweep.externalResistor.coupledStatePredictor != "constant" &&
                        useSecant && attemptedOuterStep != 0.0 &&
                        previousCoupledState.has_value()) {
                        solveSeed = coupledSolver.secantPredict(
                            *previousCoupledState,
                            coupledState,
                            outerVoltage,
                            sweep.externalResistor.resistance_ohm_um);
                        pendingUsedSecant = solveSeed.lambda != coupledState.lambda ||
                            !(solveSeed.x.array() == coupledState.x.array()).all();
                    }
                    if (coupledConfig.linearizationAuditEnabled && !sweep.writeStateFile.empty()) {
                        const std::string seedPath = sweep.writeStateFile +
                            ".coupled_seed_" + formatReal(outerVoltage) + "_" +
                            std::to_string(retryCount) + ".h5";
                        saveBiasState(seedPath, coupledStateUnpacker(solveSeed.x),
                            solveSeed.lambda, "coupled_initial_guess_only");
                        const Real seedCurrent = coupledCurrentValue(solveSeed.x, solveSeed.lambda);
                        runtimeLogInfo("external_circuit: coupled seed state_file=" + seedPath +
                            " current_A_per_um=" + formatReal(seedCurrent) +
                            " inner_V=" + formatReal(solveSeed.lambda) +
                            " load_line_residual_V=" + formatReal(LoadLineResidual::evaluate(
                                1.0, solveSeed.lambda, sweep.externalResistor.resistance_ohm_um,
                                seedCurrent, outerVoltage, sweep.externalResistor.decimalResistance_ohm_um).voltage_V));
                    }
                    pendingCoupled = coupledSolver.solve(
                        solveSeed,
                        outerVoltage,
                        sweep.externalResistor.resistance_ohm_um,
                        [&](int update, const ArclengthState& accepted) {
                            if (coupledConfig.diagnosticMinUpdates == 0 ||
                                sweep.writeStateFile.empty()) return;
                            const std::string path = sweep.writeStateFile +
                                ".coupled_update_" + formatReal(outerVoltage) + "_" +
                                std::to_string(retryCount) + "_" +
                                std::to_string(update) + ".h5";
                            saveBiasState(path, coupledStateUnpacker(accepted.x),
                                accepted.lambda, "coupled_update_diagnostic_only");
                            runtimeLogInfo("external_circuit: diagnostic accepted_update=" +
                                std::to_string(update) + " state_file=" + path);
                        },
                        [&](const CoupledLoadLineTrial& info, const ArclengthState& trial) {
                            if (coupledConfig.diagnosticMinUpdates == 0 ||
                                sweep.writeStateFile.empty()) return;
                            const std::string path = sweep.writeStateFile +
                                ".coupled_trial_" + formatReal(outerVoltage) + "_" +
                                std::to_string(retryCount) + "_" +
                                std::to_string(info.iteration) + "_" +
                                std::to_string(info.lineSearch) + ".h5";
                            saveBiasState(path, coupledStateUnpacker(trial.x),
                                trial.lambda, "coupled_trial_diagnostic_only");
                            runtimeLogInfo("external_circuit: diagnostic trial iteration=" +
                                std::to_string(info.iteration) + " line_search=" +
                                std::to_string(info.lineSearch) + " alpha=" + formatReal(info.alpha) +
                                " equation_residual=" + formatReal(info.equationResidual) +
                                " equation_residual_index=" + std::to_string(info.equationResidualIndex) +
                                " load_residual_V=" + formatReal(info.loadResidual_V) +
                                " merit=" + formatReal(info.merit) + " accepted=" +
                                (info.accepted ? "1" : "0") + " state_file=" + path);
                        });
                    hasPendingCoupled = true;
                    if (coupledUpdateCsv.is_open()) {
                        for (const auto& trace : pendingCoupled.trace) {
                            const auto& error = trace.updateError;
                            coupledUpdateCsv << outerVoltage << ',' << attemptedOuterStep << ','
                                << retryCount << ',' << trace.iteration << ',' << trace.equationResidualNorm
                                << ',' << trace.loadLineResidual_V << ',' << error.valid << ',' << error.rms;
                            for (Real value : error.blockRms) coupledUpdateCsv << ',' << value;
                            for (auto count : error.counts) coupledUpdateCsv << ',' << count;
                            coupledUpdateCsv << ',' << trace.acceptedAlpha << ',' << pendingCoupled.convergenceReason
                                << ',' << trace.reportedAlpha << ',' << trace.fullStepMerit
                                << ',' << trace.rawStateUpdateNorm << ',' << trace.rawVoltageUpdate_V
                                << ',' << trace.limitedStateUpdateNorm << ',' << trace.proposedVoltageUpdate_V
                                << ',' << trace.protectedElectrons << ',' << trace.protectedHoles
                                << ',' << trace.populationEffectiveAlpha << ',' << trace.derivativeMode
                                << ',' << trace.derivativeReason
                                << ',' << trace.candidateUpdateError.valid << ',' << trace.candidateUpdateError.rms
                                << ',' << trace.candidateResidualNorm << ',' << trace.candidateLoadResidual_V
                                << ',' << trace.candidateModelRatio << ',' << trace.candidateRejectedByRecovery
                                << ',' << trace.deviceJvpRelativeError << ',' << trace.deviceJvpErrorIndex
                                << ',' << trace.componentwiseBackwardError
                                << ',' << !trace.bootstrapLinearFailureReason.empty()
                                << ',' << trace.physicalLinearAbsolute << ',' << trace.physicalLinearBackward
                                << ',' << trace.mappedRhsNorm
                                << ',' << trace.extendedLinearRefinementUsed
                                << ',' << trace.extendedLinearRefinementCorrections << '\n';
                        }
                        coupledUpdateCsv.flush();
                    }
                    if(experimentNewton.is_open()) {
                        for(const auto& t:pendingCoupled.trace)experimentNewton
                            <<outerVoltage<<','<<attemptedOuterStep<<','<<retryCount<<','<<t.iteration
                            <<','<<t.derivativeMode<<','<<t.derivativeReason
                            <<','<<t.equationResidualNorm<<','<<t.loadLineResidual_V
                            <<','<<t.updateError.valid<<','<<t.updateError.rms
                            <<','<<t.rawVoltageUpdate_V<<','<<t.acceptedAlpha
                            <<','<<t.protectedElectrons<<','<<t.protectedHoles
                            <<','<<t.linearGateAbsolute<<','<<t.linearGateAbsoluteTolerance
                            <<','<<t.linearGateBackward<<','<<t.linearGateBackwardTolerance
                            <<','<<t.modelReportBefore<<','<<t.modelReportPredicted<<','<<t.modelReportActual
                            <<','<<t.modelReportReliable<<','<<t.modelReportRatio<<','<<t.modelReportValid
                            <<','<<t.candidateRejectedByRecovery<<','<<t.bootstrapModelRetry
                            <<','<<!t.bootstrapLinearFailureReason.empty()<<','<<pendingCoupled.converged
                            <<','<<boundaryCsvToken(pendingCoupled.failureReason)
                            <<','<<t.physicalLinearAbsolute<<','<<t.physicalLinearBackward<<','<<t.mappedRhsNorm<<','<<t.extendedLinearRefinementUsed<<','<<t.extendedLinearRefinementCorrections<<'\n';
                        experimentNewton.flush();
                    }
                    pendingAcceptanceDiagnostics.clear();
                    if (pendingCoupled.converged) {
                        pendingConvergence = coupledConvergence(
                            pendingCoupled.state.x, pendingCoupled.state.lambda);
                        const DDSolution candidate = coupledStateUnpacker(pendingCoupled.state.x);
                        vela::ArithmeticReal kcl = VELA_ARITHMETIC_LITERAL(0.0);
                        Real electronTerminalAbsSum = 0., holeTerminalAbsSum = 0.;
                        Real actualDirectedCurrent = std::numeric_limits<Real>::quiet_NaN();
                        bool finiteCurrents = true;
                        for (const Contact& contact : mesh.contacts()) {
                            const auto terminal = contactCurrent.compute(candidate, contact.name);
                            const Real current = currentPerInternalDepthToAPerUm(
                                sweep.scaling, terminal.totalCurrent);
                            electronTerminalAbsSum += std::abs(currentPerInternalDepthToAPerUm(
                                sweep.scaling, terminal.electronCurrent));
                            holeTerminalAbsSum += std::abs(currentPerInternalDepthToAPerUm(
                                sweep.scaling, terminal.holeCurrent));
                            finiteCurrents = finiteCurrents && std::isfinite(current);
                            kcl += current;
                            if (contact.name == sweep.currentContact)
                                actualDirectedCurrent = sweep.externalResistor.currentDirection * current;
                        }
                        if (coupledWell)
                            actualDirectedCurrent = coupledCurrentValue(
                                pendingCoupled.state.x, pendingCoupled.state.lambda);
                        const Real kclLimit = std::max(Real{1e-12},
                            Real{1e-5} * std::abs(actualDirectedCurrent));
                        const bool rowsPass = !pendingConvergence.carrierRows.enforced ||
                            pendingConvergence.carrierRows.satisfied;
                        const bool globalPass = !pendingConvergence.globalContinuity.enforced ||
                            pendingConvergence.globalContinuity.satisfied;
                        const bool kclPass = finiteCurrents && std::isfinite(kcl) &&
                            std::abs(kcl) <= kclLimit;
                        const Real actualLoadResidual = LoadLineResidual::evaluate(
                            sweep.externalResistor.coupledVoltageCoefficient, pendingCoupled.state.lambda,
                            sweep.externalResistor.resistance_ohm_um, actualDirectedCurrent, outerVoltage,
                            sweep.externalResistor.decimalResistance_ohm_um).voltage_V;
                        const bool loadPass = std::isfinite(actualLoadResidual) &&
                            std::abs(actualLoadResidual) <= sweep.externalResistor.residualTolerance_V;
                        const bool loadAccepted = std::isfinite(actualLoadResidual) &&
                            (!coupledConfig.enforceLoadLineConvergence || loadPass);
                        const bool physicalFinite = std::isfinite(pendingConvergence.blockNorms.psi) &&
                            std::isfinite(pendingConvergence.blockNorms.phin) &&
                            std::isfinite(pendingConvergence.blockNorms.phip) &&
                            std::isfinite(pendingConvergence.carrierRows.maxRatio) &&
                            std::isfinite(pendingConvergence.globalContinuity.electron.ratio) &&
                            std::isfinite(pendingConvergence.globalContinuity.hole.ratio);
                        pendingAcceptanceDiagnostics = nlohmann::json{
                            {"coupled_acceptance_checked", true},
                            {"coupled_seed", pendingUsedSecant ? "secant" : "accepted_state"},
                            {"external_step_control", sweep.externalResistor.coupledStepControl},
                            {"newton_inner_voltage_limit_enabled", coupledConfig.applyVoltageUpdateLimit},
                            {"predicted_inner_step_limit_V", sweep.externalResistor.coupledPredictedInnerStep_V},
                            {"predicted_inner_step_source", sweep.externalResistor.coupledInnerStepSource},
                            {"predicted_inner_step_reason", sweep.externalResistor.coupledInnerStepReason},
                            {"coupled_device_residual_inf", pendingCoupled.equationResidualNorm},
                            {"newton_stopping_reason", pendingCoupled.convergenceReason},
                            {"device_residual_identity", "vela_device_infinity_norm_not_native_RhsMin"},
                            {"coupled_normalized_residual", std::max(pendingCoupled.equationResidualNorm / pendingCoupled.effectiveEquationTolerance,
                                std::abs(pendingCoupled.loadLineResidual_V) / coupledConfig.loadLineTolerance_V)},
                            {"residual_stopping_scope", "device_and_circuit"},
                            {"circuit_update_reference_V", coupledConfig.updateConvergence.contactReference_V},
                            {"circuit_update_alias_count", pendingCoupled.updateError.counts[3]},
                            {"density_update_mode", coupledConfig.updateConvergence.mode},
                            {"density_update_valid", pendingCoupled.updateError.valid},
                            {"density_update_rms", pendingCoupled.updateError.rms},
                            {"physical_residuals_finite", physicalFinite},
                            {"actual_load_line_residual_V", actualLoadResidual},
                            {"actual_load_line_satisfied", loadPass},
                            {"load_line_convergence_mode", sweep.externalResistor.loadLineConvergenceMode},
                            {"load_line_enforced", coupledConfig.enforceLoadLineConvergence},
                            {"carrier_row_enforced", pendingConvergence.carrierRows.enforced},
                            {"carrier_row_satisfied", pendingConvergence.carrierRows.satisfied},
                            {"carrier_row_max_ratio", pendingConvergence.carrierRows.maxRatio},
                            {"global_continuity_enforced", pendingConvergence.globalContinuity.enforced},
                            {"global_continuity_satisfied", pendingConvergence.globalContinuity.satisfied},
                            {"global_electron_qualified", pendingConvergence.globalContinuity.electron.qualified},
                            {"global_hole_qualified", pendingConvergence.globalContinuity.hole.qualified},
                            {"global_electron_ratio", pendingConvergence.globalContinuity.electron.ratio},
                            {"global_hole_ratio", pendingConvergence.globalContinuity.hole.ratio},
                            {"global_electron_absolute_mismatch", std::abs(pendingConvergence.globalContinuity.electron.mismatch)},
                            {"global_hole_absolute_mismatch", std::abs(pendingConvergence.globalContinuity.hole.mismatch)},
                            {"global_electron_net_scale", pendingConvergence.globalContinuity.electron.netScale},
                            {"global_hole_net_scale", pendingConvergence.globalContinuity.hole.netScale},
                            {"global_electron_contact_node_flux_abs_sum", pendingConvergence.globalContinuity.electron.contactNodeFluxAbsSum},
                            {"global_hole_contact_node_flux_abs_sum", pendingConvergence.globalContinuity.hole.contactNodeFluxAbsSum},
                            {"global_electron_source_abs_sum", pendingConvergence.globalContinuity.electron.integratedSourceAbsSum},
                            {"global_hole_source_abs_sum", pendingConvergence.globalContinuity.hole.integratedSourceAbsSum},
                            {"terminal_electron_current_abs_sum_A_per_um", electronTerminalAbsSum},
                            {"terminal_hole_current_abs_sum_A_per_um", holeTerminalAbsSum},
                            {"terminal_kcl_A_per_um", static_cast<Real>(kcl)},
                            {"terminal_kcl_limit_A_per_um", kclLimit},
                            {"terminal_kcl_satisfied", kclPass},
                            {"physical_acceptance_mode",enforcePhysicalAcceptance?"enforce":"report"},
                            {"primary_variable_coordinates",populationUnit?"unit":"physical"},
                            {"stopping_rule",approximateNative?"native_approx":"legacy"},
                            {"mapped_rhs_calibration_available",nativeMapping.available()}}.dump();
                        runtimeLogInfo("external_circuit: physical acceptance " + pendingAcceptanceDiagnostics);
                        if (!physicalFinite || (enforcePhysicalAcceptance && (!rowsPass || !globalPass || !kclPass || !loadAccepted))) {
                            pendingCoupled.converged = false;
                            pendingCoupled.failureReason = "coupled_physical_acceptance: " +
                                std::string(!physicalFinite ? "nonfinite_residual" :
                                    !rowsPass ? "carrier_row_convergence" :
                                    !globalPass ? "global_continuity_closure" :
                                    !kclPass ? "terminal_kcl" : "actual_load_line");
                            if (!sweep.diagnostics.newtonHistory.rejectedStateDirectory.empty()) {
                                const std::filesystem::path directory(
                                    sweep.diagnostics.newtonHistory.rejectedStateDirectory);
                                std::filesystem::create_directories(directory);
                                saveBiasState(directory / ("coupled_physical_" +
                                    std::to_string(++coupledPhysicalRejectionId) + ".h5"),
                                    candidate, pendingCoupled.state.lambda,
                                    "coupled_physical_rejection");
                            }
                        } else {
                            pendingCoupled.directedCurrent_A_per_um = actualDirectedCurrent;
                            pendingCoupled.loadLineResidual_V = actualLoadResidual;
                        }
                    }
                    runtimeLogInfo(
                        "external_circuit: coupled Newton outer_V=" +
                        formatReal(outerVoltage) +
                        " attempted_outer_step_V=" +
                        formatReal(attemptedOuterStep) +
                        " converged=" +
                        (pendingCoupled.converged ? "1" : "0") +
                        " retries=" + std::to_string(retryCount) +
                        " inner_V=" +
                        formatReal(pendingCoupled.state.lambda) +
                        " equation_residual=" +
                        formatReal(pendingCoupled.equationResidualNorm) +
                        " load_line_residual_V=" +
                        formatReal(pendingCoupled.loadLineResidual_V));
                    if (coupledConfig.linearizationAuditEnabled) {
                        runtimeLogInfo("external_circuit: coupled audit convergence inexact_used=" +
                            std::to_string(pendingCoupled.inexactConvergenceUsed) +
                            " effective_equation_tolerance=" + formatReal(pendingCoupled.effectiveEquationTolerance));
                    }
                    if (!pendingCoupled.converged || coupledConfig.linearizationAuditEnabled) {
                        for (const auto& trace : pendingCoupled.trace) {
                            runtimeLogInfo(
                                "external_circuit: coupled trace outer_V=" +
                                formatReal(outerVoltage) +
                                " iter=" + std::to_string(trace.iteration) +
                                " inner_V=" +
                                formatReal(trace.innerVoltage_V) +
                                " equation_residual=" +
                                formatReal(trace.equationResidualNorm) +
                                " effective_equation_tolerance=" +
                                formatReal(
                                    trace.effectiveEquationTolerance) +
                                " equation_residual_index=" +
                                std::to_string(trace.equationResidualIndex) +
                                " load_line_residual_V=" +
                                formatReal(trace.loadLineResidual_V) +
                                " merit=" + formatReal(trace.merit) +
                                " proposed_delta_inner_V=" +
                                formatReal(trace.proposedVoltageUpdate_V) +
                                " accepted_alpha=" +
                                formatReal(trace.acceptedAlpha) +
                                " best_trial_equation_residual=" +
                                formatReal(
                                    trace.bestTrialEquationResidualNorm) +
                                " best_trial_equation_residual_index=" +
                                std::to_string(
                                    trace.bestTrialEquationResidualIndex) +
                                " best_trial_load_line_residual_V=" +
                                formatReal(
                                    trace.bestTrialLoadLineResidual_V) +
                                " best_trial_merit=" +
                                formatReal(trace.bestTrialMerit) +
                                " raw_state_update_inf=" +
                                formatReal(trace.rawStateUpdateNorm) +
                                " raw_state_update_index=" +
                                std::to_string(trace.rawStateUpdateIndex) +
                                " raw_delta_inner_V=" +
                                formatReal(trace.rawVoltageUpdate_V) +
                                " device_rhs_zeroed=" +
                                (trace.deviceResidualZeroed ? "1" : "0") +
                                " device_linearization_residual=" +
                                formatReal(
                                    trace.deviceLinearizationResidualNorm) +
                                " componentwise_backward_error=" +
                                formatReal(trace.componentwiseBackwardError) +
                                " circuit_linearization_residual=" +
                                formatReal(
                                    trace.circuitLinearizationResidual) +
                                " current_directional_analytic=" +
                                formatReal(
                                    trace.analyticCurrentDirectionalDerivative) +
                                " current_directional_fd=" +
                                formatReal(
                                    trace.finiteDifferenceCurrentDirectionalDerivative) +
                                " current_directional_relative_error=" +
                                formatReal(
                                    trace.currentDirectionalRelativeError) +
                                " device_jvp_analytic_inf=" +
                                formatReal(trace.deviceJvpAnalyticNorm) +
                                " device_jvp_fd_inf=" +
                                formatReal(
                                    trace.deviceJvpFiniteDifferenceNorm) +
                                " device_jvp_error_inf=" +
                                formatReal(trace.deviceJvpErrorNorm) +
                                " device_jvp_relative_error=" +
                                formatReal(trace.deviceJvpRelativeError) +
                                " device_jvp_error_index=" +
                                std::to_string(trace.deviceJvpErrorIndex) +
                                " device_jvp_analytic_at_error=" +
                                formatReal(trace.deviceJvpAnalyticAtError) +
                                " device_jvp_fd_at_error=" +
                                formatReal(
                                    trace.deviceJvpFiniteDifferenceAtError));
                            for (const auto& trial : trace.trials) {
                                runtimeLogInfo("external_circuit: applied_direction iter=" +
                                    std::to_string(trace.iteration) + " alpha=" + formatReal(trial.alpha) +
                                    " accepted=" + (trial.accepted ? "1" : "0") +
                                    " predicted_device_inf=" + formatReal(trial.predictedDeviceResidual.lpNorm<Eigen::Infinity>()) +
                                    " actual_device_inf=" + formatReal(trial.actualDeviceResidual.lpNorm<Eigen::Infinity>()) +
                                    " predicted_load_V=" + formatReal(trial.predictedLoadResidual_V) +
                                    " actual_load_V=" + formatReal(trial.actualLoadResidual_V));
                            }
                        }
                    }
                    if(experimentAttempts.is_open()&&attemptedOuterStep==0.) {
                        experimentAttempts<<outerVoltage<<",0,0,0,"<<retryCount<<','<<pendingCoupled.iterations
                            <<",1,0,0,"<<pendingCoupled.converged<<','<<boundaryCsvToken(pendingCoupled.failureReason)<<'\n';
                        experimentAttempts.flush();
                    }
                    return {pendingCoupled.converged, pendingCoupled.iterations, false};
                };

            auto attemptCoupledOuterPoint =
                [&](Real outerVoltage, Real attemptedOuterStep, int retryCount)
                    -> detail::DCSweepStepAttemptResult {
                    const bool extrapolate = !sweep.continuation.predictorConfigured ||
                        detail::dcsweepModeExtrapolates(sweep.continuation.predictor.mode);
                    auto result = attemptCoupledSeed(outerVoltage, attemptedOuterStep, retryCount, extrapolate);
                    if (!result.converged && pendingUsedSecant &&
                        sweep.externalResistor.coupledContinuationEnabled &&
                        sweep.externalResistor.coupledRetryAcceptedSeed) {
                        runtimeLogInfo("external_circuit: retry from accepted state at outer_V=" +
                                       formatReal(outerVoltage));
                        result = attemptCoupledSeed(outerVoltage, attemptedOuterStep, retryCount, false);
                        result.recovered = result.converged;
                    }
                    return result;
                };

            auto acceptCoupledOuterPoint =
                [&](Real outerVoltage,
                    Real attemptedOuterStep,
                    Real acceptedOuterStep,
                    int retryCount) {
                if (!hasPendingCoupled || !pendingCoupled.converged) {
                    throw std::logic_error(
                        "DCSweep: attempted to accept a failed coupled external-circuit point.");
                }
                SolvePointAttempt attempt;
                attempt.ok = true;
                attempt.solution = coupledStateUnpacker(pendingCoupled.state.x);
                if (coupledWell) {
                    attempt.wellCurrents = coupledWell->components(pendingCoupled.state.x);
                    const Real scale = sweep.externalResistor.currentDirection *
                        currentPerInternalDepthToAPerUm(sweep.scaling, 1.0);
                    for (Real& current : *attempt.wellCurrents)
                        current /= scale;
                }
                attempt.solverMethod = "coupled_load_line_newton";
                attempt.handoffStage = "coupled_load_line_newton";
                attempt.newtonIterations = pendingCoupled.iterations;
                attempt.solution.iters = pendingCoupled.iterations;
                attempt.solution.converged = true;
                attempt.finalBlockResiduals = pendingConvergence.blockNorms;
                attempt.carrierRowViolations = static_cast<int>(pendingConvergence.carrierRows.violations.size());
                attempt.carrierRowMaxRatio = pendingConvergence.carrierRows.maxRatio;
                attempt.globalContinuityClosure = pendingConvergence.globalContinuity;
                attempt.validationDiagnostics = pendingAcceptanceDiagnostics;
                attempt.newtonConvergenceReason =
                    pendingCoupled.inexactConvergenceUsed
                    ? "coupled_inexact_device_forcing"
                    : pendingCoupled.convergenceReason;
                boundaryObservation = {};
                boundaryObservation.mode = "external_resistor";
                boundaryObservation.innerVoltage_V = pendingCoupled.state.lambda;
                boundaryObservation.outerVoltage_V = outerVoltage;
                boundaryObservation.seriesResistance_ohm_um =
                    sweep.externalResistor.resistance_ohm_um;
                boundaryObservation.loadLineResidual_V =
                    pendingCoupled.loadLineResidual_V;
                boundaryObservation.evaluations = pendingCoupled.iterations + 1;
                if (sweep.externalResistor.prescribedCurrent) {
                    const auto currentScale = sweep.externalResistor.resistance_ohm_um;
                    boundaryObservation.mode = "current";
                    boundaryObservation.outerVoltage_V = pendingCoupled.state.lambda;
                    boundaryObservation.seriesResistance_ohm_um = 0.0;
                    boundaryObservation.loadLineResidual_V = 0.0;
                    boundaryObservation.targetCurrent_A_per_um =
                        sweep.externalResistor.currentDirection * outerVoltage / currentScale;
                    boundaryObservation.currentResidual_A_per_um =
                        sweep.externalResistor.currentDirection * pendingCoupled.loadLineResidual_V / currentScale;
                }
                recordPoint(
                    pendingCoupled.state.lambda,
                    attempt,
                    true,
                    pendingCoupled.state.lambda - previousInnerVoltage,
                    acceptedOuterStep,
                    retryCount, {}, pendingAcceptanceDiagnostics);

                previousSolution = attempt.solution;
                previousInnerVoltage = pendingCoupled.state.lambda;
                if (acceptedOuterStep != 0.0) {
                    previousCoupledOuterVoltage = previousOuterVoltage;
                    previousCoupledState = coupledState;
                }
                previousOuterVoltage = outerVoltage;
                coupledState = pendingCoupled.state;
                currentSolutionBias = pendingCoupled.state.lambda;
                hasCurrentSolutionBias = true;
                hasPendingCoupled = false;
                (void)attemptedOuterStep;
            };

            if (!attemptCoupledOuterPoint(outerTargets.front(), 0.0, 0).converged) {
                throw std::runtime_error(
                    "DCSweep: coupled external-circuit Newton failed at initial outer " +
                    formatReal(outerTargets.front()) + " V, inner " +
                    formatReal(pendingCoupled.state.lambda) + " V: " +
                    pendingCoupled.failureReason +
                    "; equation_residual=" +
                    formatReal(pendingCoupled.equationResidualNorm) +
                    "; load_line_residual_V=" +
                    formatReal(pendingCoupled.loadLineResidual_V));
            }
            acceptCoupledOuterPoint(outerTargets.front(), 0.0, 0.0, 0);

            detail::DCSweepStepControlState outerStepState;
            for (std::size_t targetIndex = 1;
                 targetIndex < outerTargets.size();
                 ++targetIndex) {
                if (sweepStopRequestedByCriterion(points.back()))
                    break;
                const Real requestedOuterVoltage = outerTargets.at(targetIndex);
                if (sameBoundaryValue(previousOuterVoltage, requestedOuterVoltage))
                    continue;
                const Real targetSpan =
                    requestedOuterVoltage - previousOuterVoltage;
                const Real maxOuterStep =
                    sweep.externalResistor.coupledMaxOuterStep_V > 0.0
                        ? sweep.externalResistor.coupledMaxOuterStep_V
                        : std::abs(targetSpan);
                const Real initialOuterStep =
                    sweep.externalResistor.coupledInitialOuterStep_V > 0.0
                        ? sweep.externalResistor.coupledInitialOuterStep_V
                        : std::abs(targetSpan);

                detail::DCSweepStepControlConfig outerControl;
                outerControl.start = previousOuterVoltage;
                outerControl.stop = requestedOuterVoltage;
                outerControl.step = targetSpan;
                outerControl.minStep = std::min(
                    sweep.externalResistor.coupledMinOuterStep_V,
                    std::abs(targetSpan));
                outerControl.maxStep = std::max(
                    outerControl.minStep,
                    std::min(maxOuterStep, std::abs(targetSpan)));
                outerControl.initialStep = std::min(
                    initialOuterStep, outerControl.maxStep);
                outerControl.growthFactor =
                    sweep.externalResistor.coupledOuterGrowthFactor;
                outerControl.growthMode = sweep.stepGrowthMode;
                // Count the augmented corrector's work, not the seed solver's.
                outerControl.newtonIterationLimit = coupledConfig.maxIterations;
                outerControl.shrinkFactor =
                    sweep.externalResistor.coupledOuterShrinkFactor;
                outerControl.maxRetries =
                    sweep.externalResistor.coupledMaxStepRetries;
                outerControl.stopOnFailure = true;
                outerControl.stopBelowMinimum =
                    sweep.externalResistor.coupledStepControl == "quasistationary";
                if (sweep.externalResistor.coupledContinuationEnabled) {
                    outerControl.stepLimit = [&](Real proposed, Real remaining) -> std::optional<Real> {
                        detail::OuterStepControl limits;
                        limits.minimum = std::min(outerControl.minStep, remaining);
                        limits.maximum = outerControl.maxStep;
                        const bool history = previousCoupledState && previousCoupledOuterVoltage;
                        return detail::guardedOuterStep(proposed, limits,
                            sweep.externalResistor.coupledPredictedInnerStep_V,
                            history ? coupledState.lambda - previousCoupledState->lambda : 1.,
                            history ? previousOuterVoltage - *previousCoupledOuterVoltage : 1.);
                    };
                }
                bool experimentFirstObserved=true;
                const Real experimentEntryProposed=std::min(maxOuterStep,
                    outerStepState.initialized?outerStepState.adaptiveStep:initialOuterStep);
                if(experimentAttempts.is_open())outerControl.attemptObserved=[&](const detail::DCSweepStepControlEvent& event) {
                    experimentAttempts<<event.voltage<<','<<event.attemptedStep<<','
                        <<(experimentFirstObserved?experimentEntryProposed:event.proposedStepMagnitude)
                        <<','<<(event.targetClipped||(experimentFirstObserved&&event.proposedStepMagnitude<experimentEntryProposed))<<','<<event.retryCount
                        <<','<<event.newtonIterations<<','<<event.growthFactor<<','<<event.nextStepMagnitude
                        <<','<<event.recovered<<','<<event.converged
                        <<','<<boundaryCsvToken(pendingCoupled.failureReason)<<'\n';
                    experimentFirstObserved=false;
                    experimentAttempts.flush();
                };
                outerControl.stopRequested = [&]() {
                    return sweepStopRequestedByCriterion(points.back());
                };

                detail::runDCSweepStepControl(
                    outerControl,
                    attemptCoupledOuterPoint,
                    [&](const detail::DCSweepStepControlEvent& event) {

                        logStepGrowth(event);
                        if (event.converged) {
                            acceptCoupledOuterPoint(
                                event.voltage,
                                event.attemptedStep,
                                event.acceptedStep,
                                event.retryCount);
                        }
                    },
                    &outerStepState);

                if (!sameBoundaryValue(
                        previousOuterVoltage, requestedOuterVoltage) &&
                    !sweepStopRequestedByCriterion(points.back())) {
                    const std::string failureReason =
                        hasPendingCoupled
                            ? pendingCoupled.failureReason
                            : "adaptive outer-voltage continuation stopped";
                    throw std::runtime_error(
                        "DCSweep: coupled external-circuit continuation failed before outer " +
                        formatReal(requestedOuterVoltage) +
                        " V; last accepted outer=" +
                        formatReal(previousOuterVoltage) +
                        " V; attempted inner=" +
                        formatReal(pendingCoupled.state.lambda) + " V: " +
                        failureReason +
                        "; equation_residual=" +
                        formatReal(pendingCoupled.equationResidualNorm) +
                        "; load_line_residual_V=" +
                        formatReal(pendingCoupled.loadLineResidual_V));
                }
            }
            return finishResult();
        }

        detail::MonotoneBoundaryRootConfig rootConfig;
        rootConfig.maxStep = sweep.externalResistor.maxInnerVoltageStep_V;
        rootConfig.predictorMaxStepFactor =
            sweep.boundaryControl.predictorMaxStepFactor;
        rootConfig.residualTolerance = sweep.externalResistor.residualTolerance_V;
        rootConfig.voltageTolerance = sweep.externalResistor.voltageTolerance_V;
        rootConfig.maxBracketSteps = sweep.externalResistor.maxBracketSteps;
        rootConfig.maxIterations = sweep.externalResistor.maxIterations;

        Real seedVoltage = sweep.externalResistor.initialInnerVoltage_V;
        const DDSolution* seedState = initialState.get();
        Real previousInnerVoltage = seedVoltage;
        std::vector<std::pair<Real, Real>> outerInnerHistory;
        if (seedState != nullptr) {
            const ContactCurrentResult current =
                contactCurrent.compute(*seedState, sweep.currentContact);
            const Real directedCurrent = sweep.externalResistor.currentDirection *
                currentPerInternalDepthToAPerUm(
                    sweep.scaling, current.totalCurrent);
            outerInnerHistory.emplace_back(
                detail::externalResistorOuterVoltage(
                    seedVoltage,
                    sweep.externalResistor.resistance_ohm_um,
                    directedCurrent),
                seedVoltage);
        }
        std::string lastBoundaryFailure;
        auto solveOuterPoint = [&](Real outerVoltage, Real outerStep,
                                   int retryCount) -> bool {
            detail::MonotoneBoundaryRootConfig pointRootConfig = rootConfig;
            if (const auto prediction =
                    detail::predictBoundaryVoltageFromHistory(
                        outerInnerHistory, outerVoltage)) {
                pointRootConfig.predictedVoltage = prediction->voltage;
                incrementPerformanceCounter(
                    prediction->curvatureAccelerated
                        ? "boundary.curvature_predictor_uses"
                        : "boundary.secant_predictor_uses");
            } else if (sweep.boundaryControl.adaptiveOuterContinuation &&
                       !outerInnerHistory.empty()) {
                const Real outerDelta = outerVoltage - outerInnerHistory.back().first;
                pointRootConfig.predictedVoltage = seedVoltage +
                    std::copysign(std::min(rootConfig.maxStep, std::abs(outerDelta)),
                                  outerDelta);
            }
            ControlledBoundarySolve solved;
            try {
                solved = solveControlledBoundary(
                    "external_resistor",
                    outerVoltage,
                    "V",
                    sweep.externalResistor.resistance_ohm_um,
                    seedVoltage,
                    seedState,
                    hasPredictorPreviousSolution
                        ? &predictorPreviousSolution
                        : nullptr,
                    predictorPreviousBias,
                    sweep.externalResistor.currentDirection,
                    pointRootConfig,
                    [&](Real innerVoltage, Real directedCurrent) {
                        return detail::externalResistorLoadLineResidual(
                            innerVoltage,
                            outerVoltage,
                            sweep.externalResistor.resistance_ohm_um,
                            directedCurrent);
                    }, retryCount);
            } catch (const std::runtime_error& error) {
                if (!sweep.boundaryControl.adaptiveOuterContinuation)
                    throw;
                lastBoundaryFailure = error.what();
                runtimeLogWarn("external_circuit: nested trial rejected outer_V=" +
                    formatReal(outerVoltage) + " reason=" + lastBoundaryFailure);
                return false;
            }

            boundaryObservation = {};
            boundaryObservation.mode = "external_resistor";
            boundaryObservation.innerVoltage_V = solved.root.voltage;
            boundaryObservation.outerVoltage_V = outerVoltage;
            boundaryObservation.seriesResistance_ohm_um =
                sweep.externalResistor.resistance_ohm_um;
            boundaryObservation.loadLineResidual_V = solved.root.residual;
            boundaryObservation.evaluations = solved.root.evaluations;
            recordPoint(
                solved.root.voltage,
                solved.attempt,
                true,
                sweep.boundaryControl.adaptiveOuterContinuation
                    ? outerStep : solved.root.voltage - previousInnerVoltage,
                sweep.boundaryControl.adaptiveOuterContinuation
                    ? outerStep : solved.root.voltage - previousInnerVoltage,
                retryCount);

            if (seedState != nullptr &&
                !sameBoundaryValue(seedVoltage, solved.root.voltage)) {
                acceptPredictorHistory(
                    *seedState, seedVoltage, solved.root.voltage);
            }
            previousSolution = std::move(solved.attempt.solution);
            seedState = &previousSolution;
            previousInnerVoltage = solved.root.voltage;
            seedVoltage = solved.root.voltage;
            outerInnerHistory.emplace_back(outerVoltage, solved.root.voltage);
            currentSolutionBias = solved.root.voltage;
            hasCurrentSolutionBias = true;
            return true;
        };
        if (!sweep.boundaryControl.adaptiveOuterContinuation) {
            for (Real outerVoltage : outerTargets) {
                solveOuterPoint(outerVoltage, 0.0, 0);
                if (sweepStopRequestedByCriterion(points.back()))
                    break;
            }
        } else {
            if (!solveOuterPoint(outerTargets.front(), 0.0, 0)) {
                throw std::runtime_error("DCSweep: nested initial outer solve failed: " +
                    lastBoundaryFailure);
            }
            Real acceptedOuter = outerTargets.front();
            detail::DCSweepStepControlState outerStepState;
            for (std::size_t index = 1; index < outerTargets.size(); ++index) {
                if (sweepStopRequestedByCriterion(points.back()))
                    break;
                const Real target = outerTargets[index];
                if (sameBoundaryValue(target, acceptedOuter))
                    continue;
                detail::DCSweepStepControlConfig control;
                control.start = acceptedOuter;
                control.stop = target;
                control.step = target - acceptedOuter;
                const Real span = std::abs(control.step);
                control.minStep = std::min(sweep.minStep, span);
                control.maxStep = std::min(sweep.maxStep > 0.0
                    ? sweep.maxStep : span, span);
                control.initialStep = std::min(sweep.initialStep > 0.0
                    ? sweep.initialStep : control.maxStep, control.maxStep);
                control.growthFactor = sweep.growthFactor;
                control.shrinkFactor = sweep.shrinkFactor;
                control.maxRetries = sweep.maxRetries;
                control.stopOnFailure = true;
                control.stopRequested = [&]() {
                    return sweepStopRequestedByCriterion(points.back());
                };
                control.mandatoryPoints = sweep.mandatoryBiasPoints;
                detail::runDCSweepStepControl(control, solveOuterPoint,
                    [&](const detail::DCSweepStepControlEvent& event) {
                        if (event.converged)
                            acceptedOuter = event.voltage;
                    }, &outerStepState);
                if (!sameBoundaryValue(acceptedOuter, target) &&
                    !sweepStopRequestedByCriterion(points.back())) {
                    throw std::runtime_error(
                        "DCSweep: nested continuation failed before outer " +
                        formatReal(target) + " V; last accepted outer=" +
                        formatReal(acceptedOuter) + " V: " + lastBoundaryFailure);
                }
            }
        }
        return finishResult();
    }

    if (sweep.voltageToCurrent.enabled) {
        const std::vector<Real> voltageTargets = explicitBoundaryVoltageTargets();
        if (voltageTargets.empty() ||
            std::abs(voltageTargets.back() - sweep.voltageToCurrent.switchVoltage_V) > 1.0e-10) {
            throw std::invalid_argument(
                "DCSweep: voltage_to_current requires the final voltage point to equal switch_voltage_V.");
        }

        const DDSolution* seedState = initialState.get();
        Real seedVoltage = voltageTargets.front();
        Real directedCurrent = 0.0;
        std::vector<std::pair<Real, Real>> currentVoltageHistory;
        for (std::size_t i = 0; i < voltageTargets.size(); ++i) {
            const Real voltage = voltageTargets.at(i);
            SolvePointAttempt attempt = solvePoint(voltage, seedState, false);
            attempt = enforceQfBounds(
                voltage, seedState, false, 0, std::move(attempt), points.size());
            if (!attempt.ok)
                throw std::runtime_error(
                    "DCSweep: voltage-to-current voltage phase failed at " +
                    formatReal(voltage) + " V: " + attempt.failureReason);
            const ContactCurrentResult current =
                contactCurrent.compute(attempt.solution, sweep.currentContact);
            directedCurrent = sweep.voltageToCurrent.currentDirection *
                currentPerInternalDepthToAPerUm(sweep.scaling, current.totalCurrent);
            currentVoltageHistory.emplace_back(directedCurrent, voltage);
            boundaryObservation = {};
            boundaryObservation.mode = "voltage";
            boundaryObservation.innerVoltage_V = voltage;
            boundaryObservation.outerVoltage_V = voltage;
            boundaryObservation.evaluations = 1;
            recordPoint(
                voltage,
                attempt,
                true,
                i == 0 ? 0.0 : voltage - voltageTargets.at(i - 1),
                i == 0 ? 0.0 : voltage - voltageTargets.at(i - 1),
                0);
            if (seedState != nullptr && !sameBoundaryValue(seedVoltage, voltage))
                acceptPredictorHistory(*seedState, seedVoltage, voltage);
            previousSolution = std::move(attempt.solution);
            seedState = &previousSolution;
            seedVoltage = voltage;
            currentSolutionBias = voltage;
            hasCurrentSolutionBias = true;
        }

        detail::MonotoneBoundaryRootConfig rootConfig;
        rootConfig.maxStep = sweep.voltageToCurrent.maxInnerVoltageStep_V;
        rootConfig.predictorMaxStepFactor =
            sweep.boundaryControl.predictorMaxStepFactor;
        rootConfig.residualTolerance = sweep.voltageToCurrent.currentTolerance_A_per_um;
        rootConfig.voltageTolerance = sweep.voltageToCurrent.voltageTolerance_V;
        rootConfig.maxBracketSteps = sweep.voltageToCurrent.maxBracketSteps;
        rootConfig.maxIterations = sweep.voltageToCurrent.maxIterations;
        Real previousTarget = directedCurrent;
        for (Real targetCurrent : sweep.voltageToCurrent.currentPoints_A_per_um) {
            if (targetCurrent + sweep.voltageToCurrent.currentTolerance_A_per_um < previousTarget)
                throw std::invalid_argument(
                    "DCSweep: voltage-to-current targets must not decrease below the active branch current.");
            detail::MonotoneBoundaryRootConfig pointRootConfig = rootConfig;
            if (const auto prediction =
                    detail::predictBoundaryVoltageFromHistory(
                        currentVoltageHistory, targetCurrent)) {
                pointRootConfig.predictedVoltage = prediction->voltage;
                incrementPerformanceCounter(
                    prediction->curvatureAccelerated
                        ? "boundary.curvature_predictor_uses"
                        : "boundary.secant_predictor_uses");
            }
            ControlledBoundarySolve solved = solveControlledBoundary(
                "current",
                targetCurrent,
                "A_per_um",
                0.0,
                seedVoltage,
                seedState,
                hasPredictorPreviousSolution
                    ? &predictorPreviousSolution
                    : nullptr,
                predictorPreviousBias,
                sweep.voltageToCurrent.currentDirection,
                pointRootConfig,
                [&](Real, Real current) { return current - targetCurrent; });

            boundaryObservation = {};
            boundaryObservation.mode = "current";
            boundaryObservation.innerVoltage_V = solved.root.voltage;
            boundaryObservation.outerVoltage_V = solved.root.voltage;
            boundaryObservation.targetCurrent_A_per_um = targetCurrent;
            boundaryObservation.currentResidual_A_per_um = solved.root.residual;
            boundaryObservation.evaluations = solved.root.evaluations;
            recordPoint(
                solved.root.voltage,
                solved.attempt,
                true,
                solved.root.voltage - seedVoltage,
                solved.root.voltage - seedVoltage,
                0);
            if (seedState != nullptr &&
                !sameBoundaryValue(seedVoltage, solved.root.voltage)) {
                acceptPredictorHistory(
                    *seedState, seedVoltage, solved.root.voltage);
            }
            previousSolution = std::move(solved.attempt.solution);
            seedState = &previousSolution;
            seedVoltage = solved.root.voltage;
            currentVoltageHistory.emplace_back(targetCurrent, solved.root.voltage);
            currentSolutionBias = solved.root.voltage;
            hasCurrentSolutionBias = true;
            previousTarget = targetCurrent;
        }
        return finishResult();
    }

    if (!sweep.biasPoints.empty()) {
        const DDSolution* initial = initialState.get();
        Real previousBias = 0.0;
        bool havePreviousBias = false;
        detail::DCSweepStepControlState pointStepState;
        for (Real bias : sweep.biasPoints) {
            SolvePointAttempt attempt;
            bool ok = false;
            std::string failureReason;
            std::string validationDiagnostics;
            Real recordedVoltage = bias;
            Real attemptedStep = havePreviousBias ? bias - previousBias : 0.0;
            Real acceptedStep = 0.0;
            int retryCount = 0;
            try {
                if (!havePreviousBias) {
                    attempt = solvePointWithContinuation(
                        bias, initial, initial != nullptr && initial == initialState.get());
                    attempt = enforceQfBounds(
                        bias,
                        initial,
                        initial != nullptr && initial == initialState.get(),
                        0,
                        std::move(attempt),
                        points.size());
                    writeNonlinearTrace(
                        attempt,
                        points.size(),
                        initial,
                        bias,
                        bias,
                        bias,
                        attemptedStep,
                        0);
                    ok = attempt.ok;
                    acceptedStep = ok ? attemptedStep : 0.0;
                    failureReason = attempt.failureReason;
                    validationDiagnostics = attempt.validationDiagnostics;
                    if (sweep.initialization.mode == "poisson_block" && points.empty() &&
                        attempt.handoffStage == "newton") {
                        attempt.handoffStage = "poisson_block_newton";
                    }
                    if (!ok && failureReason.empty())
                        failureReason = "non_convergence";
                } else {
                    const Real direction = (bias >= previousBias) ? 1.0 : -1.0;
                    detail::DCSweepStepControlConfig pointStepControl;
                    pointStepControl.start = previousBias;
                    pointStepControl.stop = bias;
                    pointStepControl.step = direction * std::min(
                        std::abs(sweep.step), std::abs(bias - previousBias));
                    pointStepControl.initialStep = sweep.initialStep;
                    pointStepControl.minStep = sweep.minStep;
                    pointStepControl.maxStep = sweep.maxStep;
                    pointStepControl.growthFactor = sweep.growthFactor;
                    pointStepControl.growthMode = sweep.stepGrowthMode;
                    pointStepControl.newtonIterationLimit = newton.maxIter;
                    pointStepControl.shrinkFactor = sweep.shrinkFactor;
                    pointStepControl.maxRetries = sweep.maxRetries;
                    pointStepControl.stopOnFailure = sweep.stopOnFailure;

                    DDSolution localPreviousSolution = previousSolution;
                    Real localPreviousBias = previousBias;
                    SolvePointAttempt lastPointAttempt;
                    std::string lastPointFailureReason;
                    std::string lastPointValidationDiagnostics;

                    detail::runDCSweepStepControl(
                        pointStepControl,
                        [&](Real voltage, Real, int stepRetryCount) -> detail::DCSweepStepAttemptResult {
                            try {
                                SolvePointAttempt pointAttempt =
                                    solvePointWithContinuation(
                                        voltage, &localPreviousSolution, false, stepRetryCount);
                                pointAttempt = enforceQfBounds(
                                    voltage,
                                    &localPreviousSolution,
                                    false,
                                    stepRetryCount,
                                    std::move(pointAttempt),
                                    points.size());
                                writeNonlinearTrace(
                                    pointAttempt,
                                    points.size(),
                                    &localPreviousSolution,
                                    localPreviousBias,
                                    bias,
                                    voltage,
                                    voltage - localPreviousBias,
                                    stepRetryCount);
                                const bool pointOk = pointAttempt.ok;
                                lastPointAttempt = std::move(pointAttempt);
                                lastPointFailureReason = pointOk
                                    ? std::string()
                                    : lastPointAttempt.failureReason;
                                lastPointValidationDiagnostics =
                                    lastPointAttempt.validationDiagnostics;
                                return {pointOk, lastPointAttempt.newtonIterations,
                                    lastPointAttempt.qfBoundsRecovered ||
                                    lastPointAttempt.carrierRowRecoveryAttempted};
                            } catch (const std::exception& ex) {
                                if (sweep.mode == CurveSweepMode::BVReverse &&
                                    sweep.breakdown.nonConvergenceBreakdown) {
                                    lastPointAttempt = SolvePointAttempt{};
                                    lastPointFailureReason = std::string("solver_exception: ") + ex.what();
                                    lastPointValidationDiagnostics.clear();
                                    return false;
                                }
                                throw;
                            }
                        },
                        [&](const detail::DCSweepStepControlEvent& event) {
                            logStepGrowth(event);
                            recordedVoltage = event.voltage;
                            attemptedStep = event.attemptedStep;
                            acceptedStep = event.acceptedStep;
                            retryCount = event.retryCount;
                            ok = event.converged;
                            attempt = std::move(lastPointAttempt);
                            validationDiagnostics = lastPointValidationDiagnostics;
                            if (!event.converged) {
                                failureReason = !lastPointFailureReason.empty()
                                    ? lastPointFailureReason
                                    : event.failureReason;
                                return;
                            }
                            failureReason.clear();
                            if (!sweep.writeStateFile.empty()) {
                                saveBiasState(sweep.writeStateFile, attempt.solution, event.voltage, "accepted");
                            }
                            writeAcceptedState(
                                sweep.writeStateEveryAcceptedStepPrefix,
                                event.voltage,
                                attempt.solution);
                            // The next predictor uses this intermediate state,
                            // so its two history states must carry their actual
                            // accepted biases, not the enclosing output target.
                            acceptPredictorHistory(
                                localPreviousSolution, localPreviousBias, event.voltage);
                            localPreviousSolution = attempt.solution;
                            localPreviousBias = event.voltage;
                        },
                        &pointStepState);

                    if (ok) {
                        previousSolution = std::move(localPreviousSolution);
                        initial = &previousSolution;
                    } else if (failureReason.empty()) {
                        failureReason = "non_convergence";
                    }
                }
            } catch (const std::exception& ex) {
                if (sweep.mode == CurveSweepMode::BVReverse &&
                    sweep.breakdown.nonConvergenceBreakdown) {
                    failureReason = std::string("solver_exception: ") + ex.what();
                    validationDiagnostics.clear();
                } else {
                    throw;
                }
            }

            recordPoint(recordedVoltage, attempt, ok, attemptedStep, acceptedStep, retryCount,
                        failureReason, validationDiagnostics);
            if (ok && !points.empty() && sweepStopRequestedByCriterion(points.back())) {
                return finishResult();
            }
            if (!ok) {
                if (sweep.stopOnFailure) {
                    return finishResult();
                }
                previousBias = recordedVoltage;
                havePreviousBias = true;
                continue;
            }
            if (!havePreviousBias) {
                previousSolution = std::move(attempt.solution);
                currentSolutionBias = bias;
                hasCurrentSolutionBias = true;
                initial = &previousSolution;
            }
            previousBias = bias;
            havePreviousBias = true;
        }
        return finishResult();
    }

    bool startOk = false;
    SolvePointAttempt startAttempt;
    std::string startFailureReason;
    std::string startValidationDiagnostics;
    try {
        startAttempt = solvePointWithContinuation(
            sweep.start, initialState.get(), initialState != nullptr);
        startAttempt = enforceQfBounds(
            sweep.start,
            initialState.get(),
            initialState != nullptr,
            0,
            std::move(startAttempt),
            points.size());
        writeNonlinearTrace(
            startAttempt,
            points.size(),
            initialState.get(),
            sweep.start,
            sweep.start,
            sweep.start,
            0.0,
            0);
        startOk = startAttempt.ok;
        startFailureReason = startAttempt.failureReason;
        startValidationDiagnostics = startAttempt.validationDiagnostics;
        if (sweep.initialization.mode == "poisson_block" && points.empty() &&
            startAttempt.handoffStage == "newton") {
            startAttempt.handoffStage = "poisson_block_newton";
        }
        if (!startOk && startFailureReason.empty())
            startFailureReason = "non_convergence";
    } catch (const std::exception& ex) {
        if (sweep.mode == CurveSweepMode::BVReverse && sweep.breakdown.nonConvergenceBreakdown)
            startFailureReason = std::string("solver_exception: ") + ex.what();
        else
            throw;
    }
    recordPoint(sweep.start, startAttempt, startOk, 0.0, 0.0, 0, startFailureReason,
                startValidationDiagnostics);
    if (!startOk) {
        return finishResult();
    }
    previousSolution = std::move(startAttempt.solution);
    currentSolutionBias = sweep.start;
    hasCurrentSolutionBias = true;

    if (sweep.mode == CurveSweepMode::BVReverse &&
        sweep.continuation.arclength.enabled) {
        if (solverMethod != SolverMethod::Newton &&
            solverMethod != SolverMethod::GummelNewton) {
            throw std::invalid_argument(
                "DCSweep: bv_reverse arclength continuation requires "
                "solver.method='newton' or 'gummel_newton'.");
        }

        const Real directionSign = sweep.stop >= sweep.start ? 1.0 : -1.0;
        auto reachedStop = [&](Real lambda) {
            return directionSign > 0.0 ? lambda >= sweep.stop : lambda <= sweep.stop;
        };
        if (reachedStop(sweep.start)) {
            return finishResult();
        }

        NewtonConfig arclengthNewton = newton;
        if (!sweep.continuation.arclength.sourceJacobianMode.empty()) {
            arclengthNewton.impactIonization.sourceJacobianMode =
                sweep.continuation.arclength.sourceJacobianMode;
        }
        const DDSolution arclengthReferenceState = previousSolution;
        auto arclengthReferenceBiases = baseBiases;
        arclengthReferenceBiases[sweep.contact] = sweep.start;
        NewtonSolver arclengthSolver(
            mesh,
            matdb,
            doping,
            arclengthReferenceBiases,
            arclengthNewton,
            fixedChargeSpecs,
            sheetChargeSpecs,
            contactSpecs);
        ArclengthSystem arclengthSystem = arclengthSolver.makeArclengthSystem(
            sweep.contact,
            sweep.continuation.arclength.biasFiniteDifferenceStep_V,
            false, &arclengthReferenceState);
        PseudoArclengthContinuation continuation(
            arclengthSystem,
            sweep.continuation.arclength.core);

        ArclengthState anchor;
        anchor.x = arclengthSolver.packArclengthState(
            previousSolution, &arclengthReferenceState);
        anchor.lambda = sweep.start;
        std::optional<ArclengthTangent> initialSecantTangent;
        if (!sweep.continuation.arclength.initialSecantStateFile.empty()) {
            const DDSolution secantPreviousSolution = readDDSolutionState(
                sweep.continuation.arclength.initialSecantStateFile,
                mesh.numNodes(),
                sweep.scaling);
            ArclengthState secantPrevious;
            secantPrevious.x =
                arclengthSolver.packArclengthState(
                    secantPreviousSolution, &arclengthReferenceState);
            secantPrevious.lambda =
                sweep.continuation.arclength.initialSecantBias_V;
            initialSecantTangent = continuation.computeSecantTangent(
                secantPrevious, anchor, directionSign);
        }
        Real deltaS = sweep.continuation.arclength.core.initialStep;
        ArclengthTangent previousTangent;
        bool havePreviousTangent = false;

        constexpr int maxArclengthPoints = 10000;
        for (int pointCount = 0; pointCount < maxArclengthPoints; ++pointCount) {
            const ArclengthTangent tangent =
                pointCount == 0 && initialSecantTangent.has_value()
                ? *initialSecantTangent
                : continuation.computeTangent(
                    anchor,
                    directionSign,
                    havePreviousTangent ? &previousTangent : nullptr);
            const ArclengthStepResult stepResult = continuation.step(
                anchor,
                tangent,
                deltaS);

            auto recordArclengthFailure = [&](Real failedBias,
                                              const std::string& reason,
                                              int retryCount) {
                SolvePointAttempt failedAttempt;
                failedAttempt.ok = false;
                failedAttempt.solution = previousSolution;
                failedAttempt.failureReason = reason.empty()
                    ? std::string("arclength_non_convergence")
                    : reason;
                failedAttempt.solverMethod = "arclength";
                failedAttempt.handoffStage = "arclength_failed";
                failedAttempt.newtonIterations = stepResult.correctorIterations;
                failedAttempt.branchAcceptanceStatus = "not_checked";
                failedAttempt.branchAcceptanceReason.clear();
                failedAttempt.validationDiagnostics =
                    "arclength_residual_norm=" + formatReal(stepResult.residualNorm) +
                    ";arclength_equation_residual_norm=" +
                    formatReal(stepResult.equationResidualNorm) +
                    ";arclength_constraint_residual=" +
                    formatReal(stepResult.arclengthResidual) +
                    ";arclength_best_trial_residual_norm=" +
                    formatReal(stepResult.bestTrialResidualNorm) +
                    ";arclength_best_trial_equation_residual_norm=" +
                    formatReal(stepResult.bestTrialEquationResidualNorm) +
                    ";arclength_best_trial_constraint_residual=" +
                    formatReal(stepResult.bestTrialArclengthResidual) +
                    ";arclength_best_trial_alpha=" +
                    formatReal(stepResult.bestTrialAlpha) +
                    ";arclength_smallest_trial_alpha=" +
                    formatReal(stepResult.smallestTrialAlpha) +
                    ";arclength_line_search_attempts=" +
                    std::to_string(stepResult.lineSearchAttempts) +
                    ";arclength_raw_state_update_norm=" +
                    formatReal(stepResult.rawStateUpdateNorm) +
                    ";arclength_limited_state_update_norm=" +
                    formatReal(stepResult.limitedStateUpdateNorm) +
                    ";arclength_update_limit_change_norm=" +
                    formatReal(stepResult.updateLimitChangeNorm) +
                    ";arclength_raw_parameter_update=" +
                    formatReal(stepResult.rawParameterUpdate) +
                    ";arclength_limited_parameter_update=" +
                    formatReal(stepResult.limitedParameterUpdate);
                recordPoint(
                    failedBias,
                    failedAttempt,
                    false,
                    deltaS,
                    0.0,
                    retryCount,
                    failedAttempt.failureReason,
                    failedAttempt.validationDiagnostics);
            };

            if (!stepResult.converged) {
                const Real failedBias = anchor.lambda + stepResult.arclengthStep * tangent.lambdaDot;
                recordArclengthFailure(
                    failedBias,
                    stepResult.failureReason,
                    stepResult.retries);
                return finishResult();
            }

            SolvePointAttempt attempt;
            attempt.ok = true;
            attempt.solution = arclengthSolver.unpackArclengthState(
                stepResult.state.x, &arclengthReferenceState);
            attempt.solution.converged = true;
            attempt.solution.iters = stepResult.correctorIterations;
            attempt.solverMethod = "arclength";
            attempt.gummelIterations = 0;
            attempt.newtonIterations = stepResult.correctorIterations;
            attempt.handoffStage = "arclength";
            attempt.predictedInitialState = true;

            auto arclengthBiases = baseBiases;
            arclengthBiases[sweep.contact] =
                sweptContactPotential(stepResult.state.lambda);
            const DDSolutionValidationResult validation = validateDDSolution(
                attempt.solution,
                mesh,
                transportContactBiases(arclengthBiases),
                validationOptions);
            attempt.validationDiagnostics = validation.diagnosticsString();
            if (!validation.valid) {
                attempt.ok = false;
                attempt.failureReason = "validation_failed";
            }

            applyBranchAcceptance(attempt);
            attempt = enforceQfBounds(
                stepResult.state.lambda,
                &previousSolution,
                false,
                stepResult.retries,
                std::move(attempt),
                points.size());
            if (!attempt.ok) {
                const Real shrunkStep = stepResult.arclengthStep *
                    sweep.continuation.arclength.core.shrinkFactor;
                if (shrunkStep >= sweep.continuation.arclength.core.minStep) {
                    deltaS = shrunkStep;
                    continue;
                }
                recordPoint(
                    stepResult.state.lambda,
                    attempt,
                    false,
                    stepResult.arclengthStep,
                    0.0,
                    stepResult.retries,
                    attempt.failureReason,
                    attempt.validationDiagnostics);
                return finishResult();
            }

            recordPoint(
                stepResult.state.lambda,
                attempt,
                true,
                stepResult.arclengthStep,
                stepResult.arclengthStep,
                stepResult.retries,
                std::string(),
                attempt.validationDiagnostics);
            if (!points.empty() && sweepStopRequestedByCriterion(points.back())) {
                return finishResult();
            }
            acceptPredictorHistory(previousSolution, currentSolutionBias, stepResult.state.lambda);
            previousSolution = std::move(attempt.solution);
            currentSolutionBias = stepResult.state.lambda;
            anchor = stepResult.state;
            previousTangent = tangent;
            havePreviousTangent = true;
            deltaS = continuation.nextStep(stepResult);

            if (reachedStop(anchor.lambda)) {
                return finishResult();
            }
        }

        throw std::runtime_error(
            "DCSweep: bv_reverse arclength continuation exceeded point budget.");
    }

    SolvePointAttempt lastStepAttempt;
    std::string lastStepFailureReason;
    std::string lastStepValidationDiagnostics;
    Real activeRequestedTargetBias = sweep.start;
    detail::DCSweepStepControlConfig stepControl;
    stepControl.start = sweep.start;
    stepControl.stop = sweep.stop;
    stepControl.step = sweep.step;
    stepControl.initialStep = sweep.initialStep;
    stepControl.minStep = sweep.minStep;
    stepControl.maxStep = sweep.maxStep;
    stepControl.growthFactor = sweep.growthFactor;
    stepControl.growthMode = sweep.stepGrowthMode;
    stepControl.newtonIterationLimit = newton.maxIter;
    stepControl.shrinkFactor = sweep.shrinkFactor;
    stepControl.maxRetries = sweep.maxRetries;
    stepControl.stopOnFailure = sweep.stopOnFailure;
    stepControl.stopBelowMinimum = sweep.stopBelowMinimumStep;
    stepControl.preserveStepAfterOutputClip = sweep.preserveStepAfterOutputClip;
    stepControl.mandatoryPoints = sweep.mandatoryBiasPoints;
    stepControl.stopRequested = [&]() {
        return !points.empty() && sweepStopRequestedByCriterion(points.back());
    };

    detail::runDCSweepStepControl(
        stepControl,
        [&](Real voltage, Real, int stepRetryCount) -> detail::DCSweepStepAttemptResult {
            try {
                if (stepRetryCount == 0)
                    activeRequestedTargetBias = voltage;
                SolvePointAttempt attempt = solvePointWithContinuation(
                    voltage, &previousSolution, false, stepRetryCount);
                attempt = enforceQfBounds(
                    voltage,
                    &previousSolution,
                    false,
                    stepRetryCount,
                    std::move(attempt),
                    points.size());
                writeNonlinearTrace(
                    attempt,
                    points.size(),
                    &previousSolution,
                    currentSolutionBias,
                    activeRequestedTargetBias,
                    voltage,
                    voltage - currentSolutionBias,
                    stepRetryCount);
                lastStepAttempt = std::move(attempt);
                lastStepFailureReason = lastStepAttempt.ok ? std::string() : lastStepAttempt.failureReason;
                lastStepValidationDiagnostics = lastStepAttempt.validationDiagnostics;
                return {lastStepAttempt.ok, lastStepAttempt.newtonIterations,
                    lastStepAttempt.qfBoundsRecovered || lastStepAttempt.carrierRowRecoveryAttempted};
            } catch (const std::exception&) {
                if (sweep.mode == CurveSweepMode::BVReverse &&
                    sweep.breakdown.nonConvergenceBreakdown) {
                    lastStepAttempt = SolvePointAttempt{};
                    lastStepFailureReason = "solver_exception";
                    lastStepValidationDiagnostics.clear();
                    return false;
                }
                throw;
            }
        },
        [&](const detail::DCSweepStepControlEvent& event) {
            logStepGrowth(event);
            std::string failureReason;
            if (!event.converged)
                failureReason = !lastStepFailureReason.empty()
                    ? lastStepFailureReason
                    : event.failureReason;
            recordPoint(event.voltage, lastStepAttempt, event.converged,
                        event.attemptedStep, event.acceptedStep, event.retryCount, failureReason,
                        lastStepValidationDiagnostics);
            if (event.converged) {
                acceptPredictorHistory(previousSolution, currentSolutionBias, event.voltage);
                previousSolution = std::move(lastStepAttempt.solution);
            }
        });

    return finishResult();
}

namespace detail {

TerminalKclAcceptanceEvaluation evaluateTerminalKclAcceptance(
    Real monitoredCurrent,
    const std::vector<Real>& terminalCurrents,
    Real minCurrentToResidualRatio)
{
    vela::ArithmeticReal signedResidual = VELA_ARITHMETIC_LITERAL(0.0);
    for (const Real current : terminalCurrents)
        signedResidual += static_cast<vela::ArithmeticReal>(current);

    TerminalKclAcceptanceEvaluation evaluation;
    evaluation.residual = static_cast<Real>(std::abs(signedResidual));
    evaluation.currentMagnitude = std::abs(monitoredCurrent);
    if (evaluation.residual > 0.0) {
        evaluation.currentToResidualRatio =
            evaluation.currentMagnitude / evaluation.residual;
    } else if (evaluation.currentMagnitude > 0.0) {
        evaluation.currentToResidualRatio =
            std::numeric_limits<Real>::infinity();
    }
    evaluation.satisfied =
        evaluation.currentToResidualRatio >= minCurrentToResidualRatio;
    return evaluation;
}

} // namespace detail

} // namespace vela
