#pragma once

#include "vela/equation/NodeBandData.h"

#include "vela/core/ArithmeticPrecision.h"
#include "vela/core/Types.h"
#include "vela/equation/ChargeSpec.h"
#include "vela/equation/DDAssembler.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/material/Material.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/physics/BandgapNarrowing.h"
#include "vela/physics/CarrierStatistics.h"
#include "vela/physics/ElectronTransport.h"
#include "vela/physics/DopingModel.h"
#include "vela/physics/DensityGradientQuantumPotential.h"
#include "vela/physics/ImpactIonizationModel.h"
#include "vela/physics/MobilityModel.h"
#include "vela/equation/RegionalRecombination.h"
#include "vela/physics/RecombinationModel.h"
#include <array>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace vela {

struct SGEdgeFlux;

namespace detail { struct EdgeMobilityCarrierState; }

namespace experimental {
struct TunnelingSourceAssembly;
struct TunnelingBandState;
struct NonlocalPairSources;
}

class SplitDDRuntime;
namespace poisson_precision { struct Model; }
class BvMethodsCoupledRuntime;
class LegacyPopulationRuntime;
class CoupledStateRuntime;

struct CoupledDDState {
    VectorXd psi;
    VectorXd phin;
    VectorXd phip;
    VectorXd n;
    VectorXd p;
};

// Derived physical fields; primary densities are copied without reconstruction.
struct PopulationPhysicalFields {
    VectorXd psi_V, phin_V, phip_V, n, p;
};

struct CoupledDDThermionicBoundary {
    Real electronVelocity = 0.0;
    Real holeVelocity = 0.0;
    Real electronEquilibriumDensity = 0.0;
    Real holeEquilibriumDensity = 0.0;
    Real boundaryMeasure = 0.0;
};

struct CoupledDDBoundaryConditions {
    std::unordered_map<Index, Real> psi;
    std::unordered_map<Index, Real> phin;
    std::unordered_map<Index, Real> phip;
    std::unordered_map<Index, CoupledDDThermionicBoundary> thermionic;
    // Optional normalized tails for the explicit split-DD boundary contract.
    std::unordered_map<Index, Real> psiLow, phinLow, phipLow;
    // Exact neutral densities and built-in potentials for compensated ohmic rows.
    std::unordered_map<Index, std::array<Real, 3>> ohmicPopulation;
    std::unordered_map<Index, Real> ohmicBias;
};

// Diagnostic-only frozen inputs for one-stage feedback substitutions.  The
// production residual/Jacobian path never supplies this object.
struct CoupledDDFeedbackStateSubstitution {
    bool replaceElectronDensity = false;
    bool replaceHoleDensity = false;
    bool replaceElectronQuasiFermi = false;
    bool replaceHoleQuasiFermi = false;
    VectorXd electronDensity;
    VectorXd holeDensity;
    VectorXd electronQuasiFermi_V;
    VectorXd holeQuasiFermi_V;
    // JVP diagnostics: hold each edge's mobility at the unperturbed state.
    bool replaceTransportMobility = false;
    VectorXd electronEdgeMobility;
    VectorXd holeEdgeMobility;
};

struct CoupledDDCarrierTermDiagnostic {
    Index nodeId = 0;
    Real electronDensity_m3 = 0.0;
    Real holeDensity_m3 = 0.0;
    bool electronContinuityActive = true;
    bool holeContinuityActive = true;
    Real electronFlux = 0.0;
    Real holeFlux = 0.0;
    Real electronFluxAbsSum = 0.0;
    Real holeFluxAbsSum = 0.0;
    Real electronRecombination = 0.0;
    Real holeRecombination = 0.0;
    Real electronImpact = 0.0;
    Real holeImpact = 0.0;
    Real impactElectronSource = 0.0;
    Real impactHoleSource = 0.0;
    Real impactCombinedSource = 0.0;
    Real electronGauge = 0.0;
    Real holeGauge = 0.0;
    Real electronBoundary = 0.0;
    Real holeBoundary = 0.0;
    Real electronResidual = 0.0;
    Real holeResidual = 0.0;
};

// One state, one physical evaluation; boundary replacement stays explicit.
struct CoupledDDPhysicalDiagnostics {
    VectorXd residual;
    std::vector<CoupledDDCarrierTermDiagnostic> constrainedTerms, unconstrainedTerms;
};

// Diagnostic-only decomposition of the Poisson row assembled by residual().
// All contribution fields use the production residual's scaled coordinates;
// boundaryReplacement is the amount by which a Dirichlet contact row replaces
// the unconstrained physical equation.
struct CoupledDDPoissonTermDiagnostic {
    Index nodeId = 0;
    Real intrinsicDensity = 0.0;
    Real electronDensityOfStates = 0.0;
    Real holeDensityOfStates = 0.0;
    Real suppliedElectronDensity = 0.0;
    Real suppliedHoleDensity = 0.0;
    Real reconstructedElectronDensity = 0.0;
    Real reconstructedHoleDensity = 0.0;
    Real electronRequiredQuasiFermiPotential = 0.0;
    Real holeRequiredQuasiFermiPotential = 0.0;
    Real electronQuasiFermiMappingError = 0.0;
    Real holeQuasiFermiMappingError = 0.0;
    bool hasSuppliedCarrierState = false;
    Real dielectricFlux = 0.0;
    Real dielectricOperandSum = 0.0;
    Real dielectricFluxAbsSum = 0.0; ///< Sum of absolute individual edge terms, before cancellation.
    Real electronCharge = 0.0;
    Real holeCharge = 0.0;
    Real dopingCharge = 0.0;
    Real fixedInterfaceCharge = 0.0;
    Real unconstrainedResidual = 0.0;
    Real boundaryReplacement = 0.0;
    Real productionResidual = 0.0;
    Real closureError = 0.0;
    bool constrained = false;
};

struct CoupledDDEdgeFluxDiagnostic {
    Index edgeId = 0;
    Index node0 = 0;
    Index node1 = 0;
    Real x0 = 0.0;
    Real y0 = 0.0;
    Real x1 = 0.0;
    Real y1 = 0.0;
    Real length_m = 0.0;
    Real couple_m = 0.0;
    Real netDopingAvg_m3 = 0.0;
    Real ni0_m3 = 0.0;
    Real ni1_m3 = 0.0;
    Real electronDensity0_m3 = 0.0;
    Real electronDensity1_m3 = 0.0;
    Real holeDensity0_m3 = 0.0;
    Real holeDensity1_m3 = 0.0;
    Real psi0_V = 0.0;
    Real psi1_V = 0.0;
    Real phin0_V = 0.0;
    Real phin1_V = 0.0;
    Real phip0_V = 0.0;
    Real phip1_V = 0.0;
    Real electricField_V_m = 0.0;
    // Scalar drive for edge-based mobility. For cell-local GradQF this is an
    // edge diagnostic only, since incident cells have independent drives.
    Real electronMobilityDriveInternal = 0.0;
    Real electronMobilityField_V_m = 0.0;
    Real electronMobility_m2_V_s = 0.0;
    Real holeMobility_m2_V_s = 0.0;
    // Exact dimensionless factors used by the production electron SG branch.
    // For Fermi statistics, eta0/eta1 are reduced chemical potentials and
    // generalizedEinsteinFactor modifies both drift and quasi-Fermi arguments.
    Real electronEta0 = 0.0;
    Real electronEta1 = 0.0;
    Real electronDriftPotential_V = 0.0;
    Real electronGeneralizedEinsteinFactor = 1.0;
    Real electronBernoulliArgument = 0.0;
    Real electronQuasiFermiArgument = 0.0;
    Real electronBernoulliPlus = 1.0;
    Real electronBernoulliMinus = 1.0;
    // Signed Scharfetter-Gummel continuity edge flux (added to node0's residual
    // and subtracted from node1's), identical to the residual edge loop.
    Real electronFlux = 0.0;
    Real holeFlux = 0.0;
    // Diagnostic response to one internal length unit of edge coupling.  This
    // remains defined when the production coupling is zero, allowing a direct
    // fixed-state replay of an external box-coefficient oracle.
    Real electronFluxPerInternalCouple = 0.0;
    Real holeFluxPerInternalCouple = 0.0;
    // The same integrated particle line flux before residual nondimensionalization
    // (particles per metre of out-of-plane depth per second).
    Real electronParticleLineFlux_per_m_s = 0.0;
    Real holeParticleLineFlux_per_m_s = 0.0;
    // Boltzmann variable-ni SG decomposition evaluated with the same endpoint
    // potentials, coefficient, and BGN policy as the production flux.  For an
    // opt-out legacy equal-ni production path, stableFactorizedFlux remains
    // the compensated algebraic reference used by M41 diagnostics.
    bool electronSgBoltzmannDecompositionAvailable = false;
    Real electronSgEta = 0.0;
    Real electronSgBernoulliMinusEta = 0.0;
    Real electronSgBernoulliEta = 0.0;
    Real electronSgLeftTermInternal = 0.0;
    Real electronSgRightTermInternal = 0.0;
    Real electronSgSignedDifferenceInternal = 0.0;
    Real electronSgReconstructedFluxScaled = 0.0;
    Real electronSgStableFluxScaled = 0.0;
    Real electronSgHighPrecisionReferenceFluxScaled = 0.0;
    Real electronSgHighPrecisionReferenceTermScaleScaled = 0.0;
    Real electronSgLogLeftOverRight = 0.0;
    Real electronSgRightFactorFluxScaled = 0.0;
    Real electronSgPhin0Relative_V = 0.0;
    Real electronSgPhin1Relative_V = 0.0;
    Real electronQfReference0_V = 0.0;
    Real electronQfReference1_V = 0.0;
    Real electronSgCancellationCondition = 0.0;
    // Split-runtime diagnostic only. Prefactors use internal concentration units;
    // ni0/ni1 above remain the common intrinsic density for compatibility.
    Real electronSgPopulationPrefactor0Internal = 0.0;
    Real electronSgPopulationPrefactor1Internal = 0.0;
    Real holeSgPopulationPrefactor0Internal = 0.0;
    Real holeSgPopulationPrefactor1Internal = 0.0;
    Real holeSgEta = 0.0;
    Real holeSgReconstructedFluxScaled = 0.0;
    Real holeSgStableFluxScaled = 0.0;
    Real holeSgHighPrecisionReferenceFluxScaled = 0.0;
    Real holeSgHighPrecisionReferenceTermScaleScaled = 0.0;
    // A fresh direct-product evaluation from primitive split coordinates at
    // this decimal precision, with production mobility held fixed. Not an
    // independent mobility/model validation. Zero means unavailable.
    int splitSgReferenceDecimalDigits = 0;
    // Optional probe sidecar payload: binary64 primitive operands, decimal
    // mobility and independently evaluated references. Never used by physics.
    std::string splitSgOperandsJson;

    Real electronParticleLineFluxPerInternalCouple_per_m_s = 0.0;
    Real holeParticleLineFluxPerInternalCouple_per_m_s = 0.0;
};

// Diagnostic-only four-factor evaluation of the production electron transport
// term. `mask` uses bits 0..3 for mobility state, mobility drive, Bernoulli
// weights, and carrier population respectively. Each row is already scaled
// and contact-eliminated exactly like the solved electron continuity equation.
struct CoupledDDElectronTransportFactorDiagnostic {
    int mask = 0;
    Index nodeId = 0;
    Real electronFlux = 0.0;
};

struct CoupledDDElectronTransportSecantEdgeDiagnostic {
    int mask = 0;
    Index edgeId = 0;
    Index node0 = 0;
    Index node1 = 0;
    Real electronFlux = 0.0;
    bool node0Constrained = false;
    bool node1Constrained = false;
};

struct CoupledDDElectronTransportSecantFactorEvaluation {
    std::vector<CoupledDDElectronTransportFactorDiagnostic> nodes;
    std::vector<CoupledDDElectronTransportSecantEdgeDiagnostic> edges;
};

// Diagnostic-only decomposition of one transport edge derivative with respect
// to one same-carrier quasi-Fermi endpoint.  The record is emitted once for
// each endpoint row so contact-row replacement can be audited independently
// from the physical edge operator.
struct CoupledDDTransportEdgeJacobianDiagnostic {
    Index edgeId = 0;
    std::string carrier;
    Index node0 = 0;
    Index node1 = 0;
    Index rowNode = 0;
    Index columnNode = 0;
    int rowEndpoint = 0;
    int columnEndpoint = 0;
    Real lengthInternal = 0.0;
    Real coupleInternal = 0.0;
    Real qfpDriveInternal = 0.0;
    Real dQfpDriveDColumnInternal = 0.0;
    Real mobilityInternal = 0.0;
    Real dMobilityDColumnInternal = 0.0;
    Real bernoulliNode0 = 0.0;
    Real bernoulliNode1 = 0.0;
    Real carrierDensityNode0Internal = 0.0;
    Real carrierDensityNode1Internal = 0.0;
    Real fluxPhysical = 0.0;
    Real fluxScaled = 0.0;
    Real rowSign = 0.0;
    Real productionFrozenMobilityDerivativePhysical = 0.0;
    Real frozenMobilityFiniteDifferenceDerivativePhysical = 0.0;
    Real liveMobilityFiniteDifferenceDerivativePhysical = 0.0;
    Real mobilityResponseDerivativePhysical = 0.0;
    Real liveMinusFrozenFiniteDifferenceDerivativePhysical = 0.0;
    Real bernoulliQfpDerivativePhysical = 0.0;
    Real carrierPopulationDerivativePhysical = 0.0;
    Real productionRowDerivativeScaled = 0.0;
    Real liveMobilityRowDerivativeScaled = 0.0;
    bool rowConstrained = false;
    bool columnConstrained = false;
    Real contactEliminatedProductionEdgeDerivative = 0.0;
    Real contactIdentityEntry = 0.0;
    Real continuityRowWeight = 1.0;
    Real solverProductionEdgeDerivative = 0.0;
    Real solverContactIdentityEntry = 0.0;
};

struct CarrierDiagonalFloorRegularizationConfig {
    bool enabled = false;
    Real scale = 1.0;
    Real minorityDensityRatio = 1.0;
};

/// Diagnostic scatter order and compensated accumulation; default assembly is unchanged.
struct CoupledDDAssemblyAuditOptions {
    std::vector<Index> edgeOrder; ///< Empty means original order; otherwise a full permutation.
    bool compensated = false;
};

enum class BvMethodsTransportPurpose {
    other, terminalValue, terminalLinearization, terminalValidation, contactOutput
};

class CoupledDDAssembler {
    friend class BvMethodsCoupledRuntime;
    friend class LegacyPopulationRuntime;
    mutable std::shared_ptr<CoupledStateRuntime> coupledStateRuntime_;
    bool bvMethodsEvaluationReuse_ = false;
    std::shared_ptr<CoupledStateRuntime> coupledStateRuntime() const;

    struct FixedJacobianData;
public:
    /// Single-owner sequential cache. Stores no numeric Jacobian or state.
    struct StructureCache {
    private:
        friend class CoupledDDAssembler;
        std::vector<std::uint64_t> key;
        std::shared_ptr<const FixedJacobianData> data;
    };
    void setStructureCache(std::shared_ptr<StructureCache> cache) {
        structureCache_ = std::move(cache);
    }
    bool usesBvMethodsOperator() const { return scaling_.coupledOperator=="bvmethods_tri3_qf"; }
    SparseMatrixd populationProtectedJacobian(const VectorXd&,
        const CoupledDDBoundaryConditions&,const VectorXd* columns=nullptr) const;
    SparseMatrixd populationBootstrapJacobian(const VectorXd&,const CoupledDDBoundaryConditions&) const;
    /// Opt-in single-owner sequential reuse of immutable BVMethods kernels.
    /// State keys are bit-exact; boundary replacement is evaluated on every call.
    void setBvMethodsEvaluationReuse(bool enabled) {
        if (enabled != bvMethodsEvaluationReuse_) {
            coupledStateRuntime_.reset(); bvMethodsEvaluationReuse_ = enabled;
        }
    }
    /// Source-free element transport for terminal totals and their derivative.
    VectorXd bvMethodsTransportResidual(const VectorXd& x,
        BvMethodsTransportPurpose purpose=BvMethodsTransportPurpose::other) const;
    SparseMatrixd bvMethodsTransportJacobian(const VectorXd& x) const;
    SparseMatrixd populationJacobianInColumns(const VectorXd&,const CoupledDDBoundaryConditions&,
        const VectorXd& columns,bool approximate=false) const;
    SparseMatrixd bvMethodsTransportJacobianInColumns(const VectorXd&,const VectorXd& columns) const;
    void setFermiNodeCache(bool enabled) { fermiNodeCacheEnabled_ = enabled; }
    // Relative column perturbations for the legacy edge transport/source Jacobian.
    // These do not alter element-box derivatives or the physical residual.
    void setLegacyEdgeJacobianSteps(Real transport, Real avalanche);
    CoupledDDAssembler(const DeviceMesh& mesh,
                       const MaterialDatabase& matdb,
                       const DopingModel& doping,
                       double Vt,
                       double taun,
                       double taup);

    CoupledDDAssembler(const DeviceMesh& mesh,
                       const MaterialDatabase& matdb,
                       const DopingModel& doping,
                       double Vt,
                       double taun,
                       double taup,
                       std::vector<RegionFixedChargeSpec> fixedCharges,
                       std::vector<InterfaceSheetChargeSpec> sheetCharges);

    CoupledDDAssembler(const DeviceMesh& mesh,
                       const MaterialDatabase& matdb,
                       const DopingModel& doping,
                       double Vt,
                       const MobilityModelConfig& mobilityConfig,
                       const RecombinationModelConfig& recombinationConfig,
                       const BandgapNarrowingConfig& bandgapNarrowingConfig = {},
                       const ImpactIonizationModelConfig& impactIonizationConfig = {},
                       std::vector<RegionFixedChargeSpec> fixedCharges = {},
                       std::vector<InterfaceSheetChargeSpec> sheetCharges = {},
                       DDScalingSpec scaling = {},
                       CarrierDiagonalFloorRegularizationConfig carrierDiagonalFloor = {},
                       CarrierStatisticsConfig carrierStatistics = {},
                       DensityGradientQuantumPotentialConfig electronQuantumPotential = {});

    /// Opt-in binary128 Poisson evaluation from packed Boltzmann coordinates.
    void setExtendedPoissonResidual(bool enabled);
    bool usesExtendedPoissonResidual() const { return extendedPoissonResidual_; }
    /// Diagnostic inexact linearization only; does not change residual physics.
    void setDiagnosticFreezeTransportQfMobility(bool enabled) {
        if (enabled && mobilityConfig_.edgeAveraging != "element_box_phumob")
            throw std::invalid_argument("QF mobility diagnostic requires element_box_phumob");
        diagnosticFreezeTransportQfMobility_ = enabled;
    }

    VectorXd pack(const CoupledDDState& state) const;
    CoupledDDState unpack(const VectorXd& x) const;
    /// Initialize only explicitly prescribed coordinates of a fixed-bias population seed.
    void projectPopulationBoundarySeed(VectorXd& seed, const CoupledDDBoundaryConditions& bcs) const;
    bool usesPopulationState() const { return scaling_.stateVariables == "potential_density"; }
    bool usesLegacyPopulationState() const {
        return usesPopulationState() && !usesBvMethodsOperator() &&
            carrierStatisticsModel_ == CarrierStatisticsModel::Boltzmann &&
            (mobilityConfig_.model == "constant" || mobilityConfig_.model == "masetti" ||
             mobilityConfig_.model == "masetti_field");
    }
    /// Physical internal densities; potential fields keep the existing scaled pack contract.
    VectorXd packPopulation(const VectorXd& psi_V, const VectorXd& n, const VectorXd& p) const;
    PopulationPhysicalFields populationPhysicalFields(const VectorXd& x) const;
    CoupledDDPhysicalDiagnostics compensatedPopulationDiagnostics(
        const VectorXd& psi_V, const VectorXd& n, const VectorXd& p,
        const VectorXd& low, const CoupledDDBoundaryConditions& bcs,
        bool includeImpactIonization=true, SparseMatrixd* transportJacobian=nullptr) const;

    /// Store quasi-Fermi unknowns as contact-referenced increments.  The
    /// public CoupledDDState and boundary-condition values remain scaled
    /// absolute potentials; only the internal packed coordinates are shifted.
    void setQuasiFermiReferences(Real electronReference_V,
                                 Real holeReference_V);
    /// Store independent quasi-Fermi reference coordinates at every node.
    /// References are constant coordinate shifts; physical fields and the
    /// assembled equations remain invariant under a consistent repartition.
    void setQuasiFermiReferenceFields(const VectorXd& electronReference_V,
                                     const VectorXd& holeReference_V);
    /// Repartition reference plus increment without discarding the low part.
    /// Callers must invalidate any external caches keyed only by coordinates.
    void recenterQuasiFermiState(VectorXd& state);
    Real electronQuasiFermiReference() const { return electronQfReference_V_; }
    Real holeQuasiFermiReference() const { return holeQfReference_V_; }
    Real electronQuasiFermiReferenceAt(Index node) const;
    Real holeQuasiFermiReferenceAt(Index node) const;
    VectorXd electronQuasiFermiReferenceField() const;
    VectorXd holeQuasiFermiReferenceField() const;

    /// Set a frozen electron quantum correction [V] for one outer
    /// density-gradient iteration.  The coupled unknown count remains 3*N.
    void setElectronQuantumPotential(const VectorXd& potential_V);
    const VectorXd& electronQuantumPotential() const
    {
        return electronQuantumPotential_V_;
    }
    bool electronQuantumPotentialEnabled() const
    {
        return electronQuantumPotentialConfig_.enabled;
    }

    void enableSplitDDState(bool enabled);
    std::shared_ptr<SplitDDRuntime> splitRuntime() const;

    VectorXd residual(const VectorXd& x,
                      const CoupledDDBoundaryConditions& bcs) const;

    /// Export the actual Boltzmann Poisson coefficients for read-only hi/lo
    /// arithmetic diagnostics. Does not enable split transport or change gates.
    poisson_precision::Model poissonArithmeticModel(
        const VectorXd& x, const CoupledDDBoundaryConditions& bcs) const;

    VectorXd auditAssemblyResidual(const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        const CoupledDDAssemblyAuditOptions& options) const;
    std::vector<CoupledDDCarrierTermDiagnostic> auditAssemblyCarrierTerms(
        const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
        const CoupledDDAssemblyAuditOptions& options) const;
    // Frozen N4 diagnostic through the actual residual loop, before gauges,
    // scaling and contact replacement. Not public config/solver dispatch;
    // caller must independently establish the supplied band's constitutive
    // identity. Populations/QFs are checked here; no Jacobian is implied.
    VectorXd experimentalNonlocalResidual(const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        const experimental::TunnelingSourceAssembly&,
        const experimental::TunnelingBandState&) const;
    // Same frozen physical population, preserving QF reference/increment.
    // Explicit substitution audit only; does not qualify the constitutive map.
    VectorXd experimentalNonlocalFrozenResidual(const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        const experimental::TunnelingSourceAssembly&,
        const experimental::TunnelingBandState&,
        const CoupledDDFeedbackStateSubstitution&) const;

    /// Return the physical, unconstrained Poisson residual at every node in
    /// C/m of out-of-plane depth.  At an electrostatic Dirichlet node this is
    /// the algebraic reaction charge which is removed when the production
    /// residual row is replaced by the boundary identity.  A positive value
    /// is positive charge on the Dirichlet electrode.
    VectorXd poissonDirichletReactionChargePerMeter(const VectorXd& x) const;

    VectorXd feedbackSubstitutionResidual(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        const CoupledDDFeedbackStateSubstitution& substitution) const;

    std::vector<CoupledDDPoissonTermDiagnostic> poissonTermDiagnostics(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs) const;
    std::vector<CoupledDDPoissonTermDiagnostic> poissonTermDiagnostics(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        const VectorXd& suppliedElectronDensity,
        const VectorXd& suppliedHoleDensity) const;
    /// Frozen-density audit of the same Poisson row as feedbackSubstitutionResidual.
    /// Both densities must be explicitly replaced; QF/mobility replacements are unsupported.
    std::vector<CoupledDDPoissonTermDiagnostic> feedbackSubstitutionPoissonTermDiagnostics(
        const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
        const CoupledDDFeedbackStateSubstitution& substitution) const;

    SparseMatrixd assembleJacobian(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        bool includeCarrierDiagonalFloor = true) const;

    // Explicit PhuMob diagnostic: 0=full source, 1=omit only source mobility's
    // direct QF field chain, 2=lag all avalanche derivatives. Residual unchanged.
    SparseMatrixd assembleSourceDiagnosticJacobian(const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs, int sourceMode,
        bool includeCarrierDiagonalFloor = true) const;

    /// For supported DG/QF transport, collect the continuity derivatives with
    /// respect to the quantum band shift during the usual DD assembly.
    bool supportsLocalDgTransportTangent() const;
    SparseMatrixd assembleJacobianWithDgTransportTangent(
        const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
        SparseMatrixd& quantumTransport) const;

    /// Assemble the potential block at fixed quasi-Fermi coordinates.
    SparseMatrixd assemblePoissonJacobian(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs) const;

    SparseMatrixd finiteDifferenceJacobian(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        Real relativeStep = 1.0e-6) const;

    // Direct SRH/Auger contribution, avoiding cancellation against transport.
    SparseMatrixd recombinationSourceJacobian(
        const VectorXd& x,const CoupledDDBoundaryConditions& bcs) const;

    // Assemble only the impact-ionization source contribution. These direct
    // paths avoid subtracting two full continuity residuals/Jacobians when the
    // avalanche block is many orders of magnitude smaller than transport.
    VectorXd impactIonizationSourceResidual(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs) const;
    SparseMatrixd impactIonizationSourceJacobian(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs) const;
    SparseMatrixd impactIonizationSourceFiniteDifferenceJacobian(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        Real relativeStep) const;
    // Independent high-precision reference for branch-sensitive source audits.
    // Callers must choose a step below every nonzero active-branch margin.
    // Exact-zero abs/norm branches use the symmetric semismooth derivative.
    SparseMatrixd impactIonizationSourceBranchResolvedFiniteDifferenceJacobian(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        Real relativeStep) const;

    VectorXd electronDensity(const VectorXd& x) const;
    VectorXd holeDensity(const VectorXd& x) const;
    /// Analytic physical-population tangents in the same units as density().
    /// Uses the actual statistics/quantum/reference mapping of the assembler.
    std::pair<VectorXd, VectorXd> carrierDensityTangent(
        const VectorXd& x, const VectorXd& direction) const;
    std::vector<CoupledDDCarrierTermDiagnostic> carrierContinuityTermDiagnostics(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs) const;
    // Terms in the continuity equations actually solved by Newton.  In
    // postprocess_only mode the observable impact-ionization source is omitted
    // so convergence checks and row scaling remain identical to avalanche-off.
    // The standard assembler can also return the same terms before Dirichlet
    // row replacement. Thermionic boundary contributions remain in both views.
    std::vector<CoupledDDCarrierTermDiagnostic> carrierContinuityEquationTermDiagnostics(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        std::vector<CoupledDDCarrierTermDiagnostic>* naturalTerms = nullptr) const;
    CoupledDDPhysicalDiagnostics bvMethodsPhysicalDiagnostics(
        const VectorXd& x,const CoupledDDBoundaryConditions& bcs) const;
    std::vector<CoupledDDCarrierTermDiagnostic>
    feedbackSubstitutionCarrierContinuityTermDiagnostics(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        const CoupledDDFeedbackStateSubstitution& substitution) const;

    std::vector<CoupledDDEdgeFluxDiagnostic> sgEdgeFluxDiagnostics(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs) const;
    std::vector<CoupledDDElectronTransportFactorDiagnostic>
    electronTransportFactorDiagnostics(
        const VectorXd& baseline,
        const VectorXd& replacement,
        const CoupledDDBoundaryConditions& bcs) const;
    CoupledDDElectronTransportSecantFactorEvaluation
    electronTransportSecantFactorDiagnostics(
        const VectorXd& baseline,
        const VectorXd& replacement,
        const CoupledDDBoundaryConditions& bcs) const;
    std::vector<CoupledDDTransportEdgeJacobianDiagnostic>
    transportEdgeJacobianDiagnostics(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        Real physicalFiniteDifferenceStep_V = 1.0e-7) const;

    bool hasPositiveFiniteCarriers(const VectorXd& x) const;
    Index numNodes() const { return mesh_.numNodes(); }
    const std::vector<Real>& intrinsicDensity() const { return bands_.ni; }
    const std::vector<Real>& intrinsicReferencePotential() const { return bands_.reference; }
    const std::vector<Real>& electronReferencePrefactor() const { return bands_.niElectron; }
    const std::vector<Real>& holeReferencePrefactor() const { return bands_.niHole; }
    const std::vector<Real>& electronDensityOfStates() const { return bands_.Nc; }
    const std::vector<Real>& holeDensityOfStates() const { return bands_.Nv; }
    const CarrierStatisticsConfig& carrierStatistics() const { return carrierStatistics_; }
    bool usesScaledState() const { return scaling_.enabled; }
    Real potentialScale() const { return scaling_.V0; }
    Real concentrationScale() const { return scaling_.C0; }
    VectorXd compensatedPopulationPoissonResidual(
        const VectorXd& state, const VectorXd& potentialLow,
        const CoupledDDBoundaryConditions& bcs) const;
    Real populationThermalVoltage_V() const { return Vt_; }
    Real continuityResidualScale() const { return scaling_.enabled ? scaling_.C0 * scaling_.D0 : 1.0; }

    /// Integrated electron and hole continuity terms, followed by their
    /// charge-current combination (hole minus electron). All are unscaled rows.
    std::array<Real, 3> dopingWellContinuity(
        const VectorXd& x, const std::vector<bool>& well) const;
    std::string impactIonizationConfigurationFingerprint() const;
    std::string impactIonizationActiveBranchFingerprint(const VectorXd& x) const;

private:
    SparseMatrixd assembleJacobianImpl(
        const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
        SparseMatrixd* quantumTransport, int sourceMode = 0,
        bool includeCarrierDiagonalFloor = true) const;
    PopulationPhysicalFields populationPhysicalFieldsWithEta(const VectorXd& x,
                                                             VectorXd* fermiEta) const;
    VectorXd legacyPopulationQfCoordinates(const VectorXd& populations,
                                          VectorXd* fermiEta = nullptr) const;
    bool diagnosticFreezeTransportQfMobility_ = false;
    SparseMatrixd legacyPopulationJacobian(const SparseMatrixd& qfJacobian,
                                           const VectorXd& populations,
                                           const VectorXd& fermiEta,
                                           const CoupledDDBoundaryConditions& bcs) const;
    Real legacyPopulationContactTarget(Index node, Real qf,
                                       const CoupledDDBoundaryConditions& bcs, bool electron) const;
    void validateExperimentalNonlocalState(const VectorXd&,
        const experimental::TunnelingSourceAssembly&,
        const experimental::TunnelingBandState&,
        const CoupledDDFeedbackStateSubstitution*) const;
    bool splitDDEnabled_ = false;
    Real legacyTransportJacobianStep_ = 1e-6;
    Real legacyAvalancheJacobianStep_ = 1e-7;
    mutable std::shared_ptr<SplitDDRuntime> splitRuntime_;
    std::shared_ptr<SplitDDRuntime> buildSplitRuntime() const;

    VectorXd residualImpl(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        const CoupledDDFeedbackStateSubstitution* substitution,
        const CoupledDDAssemblyAuditOptions* audit = nullptr,
        const experimental::NonlocalPairSources* nonlocal = nullptr,
        const std::vector<bool>* terminalWell = nullptr,
        std::array<Real, 3>* wellContinuity = nullptr) const;
    std::vector<CoupledDDCarrierTermDiagnostic>
    carrierContinuityTermDiagnosticsImpl(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        const CoupledDDFeedbackStateSubstitution* substitution,
        bool includeImpactIonization,
        const CoupledDDAssemblyAuditOptions* audit = nullptr,
        std::vector<CoupledDDCarrierTermDiagnostic>* naturalTerms = nullptr) const;

    template <typename Scalar>
    SparseMatrixd impactIonizationSourceFiniteDifferenceJacobianImpl(
        const VectorXd& x,
        const CoupledDDBoundaryConditions& bcs,
        Real relativeStep) const;

    int psiOffset() const { return 0; }
    int phinOffset() const { return static_cast<int>(mesh_.numNodes()); }
    int phipOffset() const { return 2 * static_cast<int>(mesh_.numNodes()); }

    using JacobianStorageIndex = SparseMatrixd::StorageIndex;
    static constexpr JacobianStorageIndex invalidJacobianOffset = -1;
    static constexpr std::size_t maxEdgeAvalancheStencilNodes = 8;
    static constexpr std::size_t maxEdgeAvalancheDerivativeColumns =
        3 * maxEdgeAvalancheStencilNodes;
    enum class MobilityDopingBasis : std::uint8_t {
        NetDoping,
        TotalImpurity,
        CellReconstructedTotalImpurity,
    };
    struct TransportState;
    struct AvalancheFields;
    struct ContinuityEdge;
    SGEdgeFlux sgFlux(CarrierType carrier) const;
    struct EdgeAssemblyKernel {
        Index n0 = 0;
        Index n1 = 0;
        Real length = 0.0;
        Real coupling = 0.0;
        Real poissonCoupling = 0.0;
        Point2 tangent = Point2::Zero();
        Real avalancheSourceArea = 0.0;
        Real electronLogNiNc0 = 0.0;
        Real electronLogNiNc1 = 0.0;
        Real electronDriftOffset = 0.0;
        Real holeLogNiNv0 = 0.0;
        Real holeLogNiNv1 = 0.0;
        Real holeDriftOffset = 0.0;
        vela::ArithmeticReal populationIntrinsicLogRatio = VELA_ARITHMETIC_LITERAL(0.0);
        double populationIntrinsicLogRatioTail = 0.;
        bool activeTransport = false;
        std::array<Index, maxEdgeAvalancheStencilNodes> avalancheStencilNodes{};
        std::uint8_t avalancheStencilNodeCount = 0;
        bool touchesTransportContact = false;
        std::vector<Real> electronLowFieldMobilities;
        std::vector<Real> holeLowFieldMobilities;
        std::vector<std::pair<Index, Real>> boxMasettiCells;
    };
    struct BoxMasettiCell {
        std::array<Real, 3> measures{};
        std::array<std::array<DopingDependentMobility::PreparedMasettiLombardi, 3>, 2> samples{};
        std::array<bool, 2> active{};
        bool surfaceApplies = false;
    };
    std::vector<BoxMasettiCell> boxMasettiCells_;
    struct NodalCurrentReconstructionTerm {
        Index edgeId = 0;
        Point2 tangent = Point2::Zero();
        Real weight = 0.0;
    };
    struct NodalCurrentReconstructionKernel {
        std::vector<NodalCurrentReconstructionTerm> terms;
        Real a00 = 0.0;
        Real a01 = 0.0;
        Real a11 = 0.0;
        Real determinant = 0.0;
        Real fallbackWeight = 0.0;
        bool useLeastSquares = false;
    };

    void buildEdgeAssemblyKernels();
    void prepareBoxMasettiCells();
    Real preparedBoxMasettiMobility(Index edgeId, CarrierType carrier,
                                    Real drivingField, const VectorXd* psi,
                                    const detail::EdgeMobilityCarrierState& state) const;
    Real poissonConductance(Index edgeId) const;
    void buildNodalCurrentReconstructionKernels();
    Real cachedEdgeMobility(
        Index edgeId,
        CarrierType carrier,
        Real drivingField,
        const VectorXd* psi,
        Real electron0 = 0.0,
        Real electron1 = 0.0,
        Real hole0 = 0.0,
        Real hole1 = 0.0,
        const VectorXd* electrons = nullptr,
        const VectorXd* holes = nullptr,
        const VectorXd* phin = nullptr, const VectorXd* phip = nullptr,
        const std::function<Real(Index)>* cellHighField = nullptr) const;
    Real electronTransportPotential(Index node, Real psiRelative_V) const;
    Real electronDensityAt(Index node,
                           Real psiRelative_V,
                           Real phinIncrement_V) const;
    Real electronDensityDerivativeEtaAt(Index node,
                                        Real psiRelative_V,
                                        Real phinIncrement_V) const;
    Real poissonChargePotentialDerivative(Index node, Real dnDpsi, Real dpDpsi) const;
    std::vector<CoupledDDPoissonTermDiagnostic> poissonTermDiagnosticsImpl(
        const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
        const VectorXd& suppliedElectronDensity, const VectorXd& suppliedHoleDensity,
        const CoupledDDFeedbackStateSubstitution* substitution) const;
    bool usesSentaurusDefaultSrhDensityCoupling() const;
    Real srhElectronBandEdgeShiftAt(Index node) const;
    Real electronSrhDensityAt(Index node,
                              Real psiRelative_V,
                              Real phinIncrement_V) const;
    Real electronSrhDensityDerivativeEtaAt(Index node,
                                           Real psiRelative_V,
                                           Real phinIncrement_V) const;
    Real nodeRecombinationRate(Index node,
                               Real electronTransportDensity,
                               Real electronSrhDensity,
                               Real holeDensity,
                               Real quasiFermiSplitting_V,
                               const GeneralizedSrhCarrierState* srhState = nullptr,
                               const GeneralizedSrhCarrierState* augerState = nullptr) const;
    struct NodeRecombinationDifferential {
        Real rate=0.;
        std::array<Real,3> derivative{};
    };
    NodeRecombinationDifferential localRecombinationDifferential(
        const RecombinationModel& model, Index node, const VectorXd& x,
        Real n, Real p, bool populationColumns) const;
    NodeRecombinationDifferential nodeRecombinationDifferential(
        Index node,const VectorXd& x,Real n,Real p,bool populationColumns=false) const;
    void rebuildFixedJacobianPattern(
        const std::vector<bool>& constrainedRows,
        bool includeCellStencil,
        std::uint64_t boundarySignature) const;
    JacobianStorageIndex fixedJacobianOffset(int row, int col) const;
    std::vector<std::uint64_t> jacobianStructureKey(
        const std::vector<bool>& constrainedRows, bool includeCellStencil) const;

    const DeviceMesh& mesh_;
    const MaterialDatabase& matdb_;
    const DopingModel& doping_;
    double Vt_;
    void refreshIalMobility(const VectorXd& x, const VectorXd* electrons = nullptr,
                            const VectorXd* holes = nullptr) const;
    mutable MobilityModelConfig mobilityConfig_;
    std::unique_ptr<MobilityModel> mobility_;
    RecombinationModelConfig recombinationConfig_;
    detail::RegionalRecombination regionalSources_;
    RecombinationModel recombination_;
    std::vector<bool> recombinationNodes_;
    std::vector<Real> recombinationVol_;
    BandgapNarrowingConfig bandgapNarrowingConfig_;
    ImpactIonizationModelConfig impactIonizationConfig_;
    std::unique_ptr<ImpactIonizationModel> impactIonization_;
    bool impactIonizationEnabled_ = false;
    bool impactIonizationCoupled_ = false;
    bool bgnEnabled_ = false;
    bool compensatedEqualNiFlux_ = false;
    CarrierStatisticsConfig carrierStatistics_;
    DensityGradientQuantumPotentialConfig electronQuantumPotentialConfig_;
    ElectronTransport electronTransport_;
    VectorXd electronQuantumPotential_V_;
    /// Resolved once in the constructor; hot loops use this instead of the
    /// string-valued configuration. Numerically identical: only the model lookup is hoisted.
    CarrierStatisticsModel carrierStatisticsModel_ = CarrierStatisticsModel::Boltzmann;
    bool usesFermiDirac_ = false;
    bool effectiveBandSg_ = false;
    bool extendedPoissonResidual_ = false;
    detail::NodeBandData bands_;
    mutable VectorXd authoritativeElectronDensity_, authoritativeHoleDensity_;
    Real separateSgBandArgument(Index i, Index j, Real psi0, Real psi1, bool electron) const;
    Real legacyPopulationContinuityFlux(Index i, Index j, Real psi0, Real psi1,
        Real population0, Real population1, Real coefficient, bool electron) const;
    bool usesIalPopulationEdgeSg() const {
        return authoritativeElectronDensity_.size() != 0 && !usesFermiDirac_ &&
            mobilityConfig_.model == "ialmob" &&
            mobilityConfig_.carrierCurrentDiscretization == "scharfetter_gummel_edge";
    }
    std::vector<Material> cellMaterials_;

    // Mesh-derived quantities cached at construction time.
    const std::vector<std::vector<Index>>& edgeCells_;
    std::vector<std::vector<Index>> nodeCells_;
    std::vector<std::vector<Index>> cellEdges_;
    std::vector<std::vector<Index>> nodeEdges_;
    std::vector<bool> contactNodes_;
    // One entry per cell for vector high-field mobility. Only the choice
    // of drive is static. The field itself may be a Jacobian perturbation.
    std::vector<bool> electricDriveCells_;
    std::vector<EdgeAssemblyKernel> edgeAssemblyKernels_;
    // Only allocated for heterogeneous saturation. Each list follows its
    // carrier's positive low-field samples, including every Masetti vertex.
    std::vector<std::array<std::vector<std::optional<FieldMobilityParameters>>, 2>> regionalEdgeFields_;
    const FieldMobilityParameters* sampleField(Index edge, bool electron, std::size_t k) const
    {
        if (regionalEdgeFields_.empty()) return electron ? &mobilityConfig_.electronField : &mobilityConfig_.holeField;
        const auto& field = regionalEdgeFields_[edge][electron ? 0 : 1][k];
        return field ? &*field : nullptr;
    }
    std::vector<NodalCurrentReconstructionKernel>
        nodalCurrentReconstructionKernels_;
    std::vector<Real> vol_;
    std::vector<Real> srhVol_;
    std::vector<PoissonNodeVolumes> poissonVolumes_;
    std::vector<Real> poissonCouple_;
    std::vector<Real> couple_;
    VectorXd fixedInterfaceChargeRhs_;
    DDScalingSpec scaling_;
    CarrierDiagonalFloorRegularizationConfig carrierDiagonalFloor_;
    Real electronQfReference_V_ = 0.0;
    Real holeQfReference_V_ = 0.0;
    VectorXd electronQfReferenceField_V_;
    VectorXd holeQfReferenceField_V_;
    MobilityDopingBasis mobilityDopingBasis_ = MobilityDopingBasis::NetDoping;
    bool surfaceMobilityEnabled_ = false;
    bool highFieldMobilityEnabled_ = false;
    bool qfMobilityEnabled_ = false;
    bool vectorQfMobilityEnabled_ = false;
    bool transportMobilityDerivativeEnabled_ = false;
    mutable bool hasObservedJacobianPattern_ = false;
    mutable std::uint64_t lastObservedJacobianPattern_ = 0;
    mutable bool hasFixedJacobianPattern_ = false;
    mutable std::uint64_t fixedJacobianBoundarySignature_ = 0;
    mutable bool fixedJacobianIncludesCellStencil_ = false;
    struct FixedJacobianData {
        SparseMatrixd pattern;
        std::unordered_map<std::uint64_t, JacobianStorageIndex> offsets;
        std::vector<std::array<JacobianStorageIndex, 36>> edgeScatter;
        std::vector<std::array<JacobianStorageIndex, 4 * maxEdgeAvalancheDerivativeColumns>> avalancheScatter;
        std::vector<std::array<JacobianStorageIndex, 9>> nodeScatter;
        std::vector<std::array<JacobianStorageIndex, 81>> cellScatter;
        std::vector<bool> constrainedRows;
    };
    mutable std::shared_ptr<const FixedJacobianData> fixedJacobian_;
    std::shared_ptr<StructureCache> structureCache_;
    mutable std::vector<std::uint64_t> structureBaseKey_;
    bool fermiNodeCacheEnabled_ = false;
    mutable bool hasCachedActiveBranchFingerprint_ = false;
    mutable VectorXd cachedActiveBranchFingerprintState_;
    mutable std::string cachedActiveBranchFingerprint_;
};

} // namespace vela
