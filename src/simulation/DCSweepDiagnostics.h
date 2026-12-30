#pragma once

#include "vela/simulation/DCSweep.h"
#include <nlohmann/json.hpp>
#include "vela/equation/NodeBandData.h"

namespace vela::detail { struct SgEdgeCurrentAvalancheSourceRecord; }

namespace vela::sweep_detail {

nlohmann::json continuityDiagnostics(const NewtonStateConvergenceEvaluation& evaluation);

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

struct AvalancheInternalSourceCurrentAuditSummary {
    std::size_t rowCount = 0;
    std::vector<Real> closureRelativeErrors;
    Real qGInternal_A_per_um = 0.0;
    Real qGSolver_A_per_um = 0.0;
};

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

std::string classifySgAvalancheEdge(
    const DeviceMesh& mesh,
    const std::vector<std::vector<Index>>& edgeCells,
    const detail::SgEdgeCurrentAvalancheSourceRecord& record);

std::string formatReal(Real value);

Real relativeDifference(Real actual, Real expected);

void writeAvalancheInternalSourceCurrentAuditSummary(
    const std::filesystem::path& path,
    const ImpactIonizationModelConfig& config,
    const AvalancheInternalSourceCurrentAuditSummary& summary);

std::string ddSolutionStateHash(const DDSolution& state);

ReleaseBVConfigAuditMetadata releaseBVConfigAuditMetadata(
    const DCSweepConfig& sweep,
    const ImpactIonizationModelConfig& config);

bool sameOrderOfMagnitude(Real value, Real reference);

ReleaseBVConfigAuditPointTerms computeReleaseBVConfigAuditPointTerms(
    const DeviceMesh& mesh,
    const std::vector<detail::SgEdgeCurrentAvalancheSourceRecord>& records,
    const PhysicalUnitSystem& units);

void writeReleaseBVConfigAuditSummary(
    const std::filesystem::path& path,
    const ReleaseBVConfigAuditMetadata& metadata,
    const ReleaseBVConfigAuditConfig& config,
    const ReleaseBVConfigAuditRunningSummary& summary);

std::string biasToken(Real bias);

std::string formatIndexOrMinusOne(Index value);

Real currentPerInternalDepthToAPerUm(const UnitScalingConfig& scaling, Real value);

Real internalElectricFieldToVPerM(const UnitScalingConfig& scaling, Real value);

Real internalElectricFieldToVPerCm(const UnitScalingConfig& scaling, Real value);

Real terminalCurrentConsistencyRatio(const ContactCurrentResult& current);

SweepRecombinationDiagnostics computeSweepRecombinationDiagnostics(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials,
    Real temperature_K,
    const DDSolution& sol,
    const detail::NodeBandData& bands,
    const DopingModel& doping,
    const CarrierStatisticsConfig& carrierStatistics,
    const RecombinationModelConfig& recombinationCfg);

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
    const UnitScalingConfig& scaling);

SweepTransportDiagnostics computeSweepTransportDiagnostics(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials,
    const DopingModel& doping,
    MobilityModelConfig mobilityConfig,
    const DDSolution& sol,
    const UnitScalingConfig& scaling);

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
    const UnitScalingConfig& scaling);

std::string stepDiagnostics(const DCSweepPoint& point);

nlohmann::json residualBlockJson(const NewtonBlockResidualInfo& blocks);

nlohmann::json newtonFailureDiagnosticsJson(const NewtonFailureDiagnostics& diagnostics,
                                            const UnitScalingConfig& scaling);

std::filesystem::path failureDiagnosticsJsonPath(const DCSweepConfig& sweep);

} // namespace vela::sweep_detail
