#pragma once

#include "vela/core/Types.h"
#include "vela/core/ArithmeticPrecision.h"
#include "vela/core/UnitScaling.h"
#include "vela/physics/BandToBandTunnelingModel.h"
#include "vela/physics/CarrierStatistics.h"
#include <nlohmann/json_fwd.hpp>
#include <map>
#include <array>
#include <string>
#include <vector>

namespace vela {

struct ClassicalAugerProduct {
    Real value=0.,dN=0.,dP=0.;
};
// The existing population saturation is part of the value function. At its
// kink use the inactive-side derivative, consistently with the excess limiter.
ClassicalAugerProduct classicalAugerProduct(Real n,Real p,Real ni);

struct RecombinationRateDerivatives {
    Real dRateDn = 0.0;      ///< Partial derivative at fixed excess product [s^-1]
    Real dRateDp = 0.0;      ///< Partial derivative at fixed excess product [s^-1]
    Real dRateDExcess = 0.0; ///< Partial derivative wrt n*p-ni^2 [m^3/s]
};

struct GeneralizedRecombinationRateDerivatives {
    Real dRateDn = 0.0; ///< Partial derivative at fixed generalized excess product [s^-1]
    Real dRateDp = 0.0; ///< Partial derivative at fixed generalized excess product [s^-1]
    Real dRateDExcess = 0.0; ///< Partial derivative wrt generalized excess product [m^3/s]
    Real dRateDElectronDegeneracy = 0.0; ///< Partial derivative wrt gamma_n [m^-3 s^-1]
    Real dRateDHoleDegeneracy = 0.0; ///< Partial derivative wrt gamma_p [m^-3 s^-1]
};

struct RecombinationLinearization {
    Real diagonal = 0.0; ///< Coefficient multiplying the solved carrier [s^-1]
    Real rhs = 0.0;      ///< Source contribution moved to the RHS [m^-3 s^-1]
};

struct BoltzmannRecombinationLinearization {
    ArithmeticReal srh = 0, auger = 0;
    ArithmeticReal dSrhDn = 0, dSrhDp = 0, dAugerDn = 0, dAugerDp = 0;
};

struct SRHLifetimeParameters {
    Real tauMin = 0.0;  ///< High-doping lifetime limit [s]
    Real tauMax = 1.0e-7; ///< Low-doping lifetime limit [s]
    Real referenceDoping = 1.0e22; ///< Reference concentration [m^-3]
    Real gamma = 1.0; ///< Doping roll-off exponent [-]
};

struct ArithmeticBoltzmannSourceCoefficients {
    struct Lifetime {
        ArithmeticReal tauMin, tauMax, referenceDoping, gamma;
    };
    ArithmeticReal taun, taup;
    std::array<Lifetime, 2> lifetime;
    std::array<ArithmeticReal, 2> augerCoefficient, enhancement, referenceDensity;
};

struct SRHDopingDependenceConfig {
    bool enabled = false;
    /// ``total_impurity`` uses Nd+Na; ``net_doping`` uses |Nd-Na|.
    std::string concentrationBasis = "total_impurity";
    SRHLifetimeParameters electron{};
    SRHLifetimeParameters hole{};
    bool temperatureDependence = false;
    Real temperature_K = 300.0;
    Real referenceTemperature_K = 300.0;
    Real electronTemperatureExponent = 0.0;
    Real holeTemperatureExponent = 0.0;
    /// SRH density and mass-action treatment under density-gradient correction.
    /// "quantum" uses the transport density. "sentaurus_default" uses the
    /// classical electron density. "quantum_band_edge" includes the frozen
    /// DG shift in the equilibrium product and electron emission term.
    std::string densityCoupling = "quantum";

    bool usesQuantumBandEdge() const { return densityCoupling == "quantum_band_edge"; }
};

struct AugerDensityDependenceConfig {
    bool enabled = false;
    Real electronEnhancement = 0.0;
    Real holeEnhancement = 0.0;
    Real electronReferenceDensity = 1.0e24; ///< Internal concentration units; SI by default.
    Real holeReferenceDensity = 1.0e24;
};

struct RegionRecombinationConfig {
    std::vector<std::string> mechanisms;
    Real taun, taup;       ///< Seconds
    Real augerCn, augerCp; ///< Active internal units
    SRHDopingDependenceConfig srhDopingDependence;
};

using RegionRecombinationMap = std::map<std::string, RegionRecombinationConfig>;

struct RecombinationModelConfig {
    std::vector<std::string> mechanisms = {"srh"};
    Real taun = 1.0e-5; ///< Electron SRH lifetime [s]
    Real taup = 3.0e-6; ///< Hole SRH lifetime [s]

    // Sentaurus 2018 silicon Auger defaults at 300 K [m^6/s], converted from
    // Cn = A + B + C in cm^6/s and Cp = A + B + C in cm^6/s.
    Real augerCn = 2.90e-43;
    Real augerCp = 1.028e-43;
    /// Excess-product model used by Auger under Fermi statistics:
    /// ``generalized_fermi`` preserves the historical Vela behavior;
    /// ``classical_np`` uses n*p-ni_eff^2, matching the conventional model.
    std::string augerExcessProduct = "generalized_fermi";
    bool augerWithGeneration = true; ///< Compatibility default; false clips Auger generation.
    AugerDensityDependenceConfig augerDensityDependence{};
    SRHDopingDependenceConfig srhDopingDependence{};
    BandToBandTunnelingConfig bandToBand{};
    std::string volumePolicy = "legacy_node"; ///< SRH/Auger only; independent of charge/avalanche.
    RegionRecombinationMap regions;
    std::vector<std::string> activeMaterials; ///< Empty: all; otherwise restrict nodal SRH/Auger.
    // Set by RegionalRecombination for resolved side laws only.
    bool regionalArithmetic = false;
};

/// One node in internal solver units. SRH may see a different electron
/// population from Auger when a density-gradient correction is active.
struct RecombinationPoint {
    Real electrons, srhElectrons, holes;
    Real ni, nc, nv;
    Real splitting_V, vt;
    CarrierStatisticsModel statistics;
    Real srhShift_V;
    Real donors, acceptors;
};

class RecombinationModel {
public:
    explicit RecombinationModel(RecombinationModelConfig config = {});
    const RecombinationModelConfig& config() const { return config_; }

    bool srhEnabled() const { return srhEnabled_; }
    const std::vector<std::string>& activeMaterials() const { return config_.activeMaterials; }
    bool augerEnabled() const { return augerEnabled_; }
    bool usesClassicalAugerExcessProduct() const
    {
        return config_.augerExcessProduct == "classical_np";
    }
    bool bandToBandEnabled() const { return bandToBand_.enabled(); }
    const BandToBandTunnelingModel& bandToBand() const { return bandToBand_; }

    /// Local SRH + Auger source before volume weighting. Jacobian assembly
    /// can supply the states already used to compute the derivatives.
    Real localRate(const RecombinationPoint& point,
                   const GeneralizedSrhCarrierState* srhState = nullptr,
                   const GeneralizedSrhCarrierState* augerState = nullptr) const;

    Real electronLifetime(Real dopingConcentration) const;
    std::array<ArithmeticReal, 2> populationLifetimes(
        ArithmeticReal donors, ArithmeticReal acceptors,
        const ArithmeticBoltzmannSourceCoefficients& coefficients) const;
    Real holeLifetime(Real dopingConcentration) const;
    Real srhDopingConcentration(Real donors, Real acceptors) const;
    Real srhRate(Real n, Real p, Real ni,
                 Real dopingConcentration = 0.0) const;
    Real srhRateFromExcessProduct(Real excessProduct,
                                  Real n,
                                  Real p,
                                  Real ni,
                                  Real dopingConcentration = 0.0) const;
    Real srhRateGeneralizedFromExcessProduct(
        Real excessProduct,
        Real n,
        Real p,
        Real n1,
        Real p1,
        Real electronDegeneracy,
        Real holeDegeneracy,
        Real dopingConcentration = 0.0) const;
    Real augerRate(Real n, Real p, Real ni) const;
    Real augerRateFromExcessProduct(Real excessProduct,
                                    Real n,
                                    Real p) const;
    Real totalRate(Real n, Real p, Real ni,
                   Real dopingConcentration = 0.0) const;
    Real totalRateFromExcessProduct(Real excessProduct,
                                    Real n,
                                    Real p,
                                    Real ni,
                                    Real dopingConcentration = 0.0) const;
    Real totalRateGeneralizedFromExcessProduct(
        Real excessProduct,
        Real n,
        Real p,
        Real n1,
        Real p1,
        Real electronDegeneracy,
        Real holeDegeneracy,
        Real dopingConcentration = 0.0) const;
    RecombinationRateDerivatives totalRateDerivativesFromExcessProduct(
        Real excessProduct,
        Real n,
        Real p,
        Real ni,
        Real dopingConcentration = 0.0) const;
    GeneralizedRecombinationRateDerivatives
    srhRateGeneralizedDerivativesFromExcessProduct(
        Real excessProduct,
        Real n,
        Real p,
        Real n1,
        Real p1,
        Real electronDegeneracy,
        Real holeDegeneracy,
        Real dopingConcentration = 0.0) const;
    RecombinationRateDerivatives augerRateDerivativesFromExcessProduct(
        Real excessProduct,
        Real n,
        Real p) const;

    /// Evaluate the classical direct-population source and its derivatives at
    /// fixed effective intrinsic density and impurities. Uses the configured
    /// SRH and Auger branch, including generation clipping and carrier limits.
    BoltzmannRecombinationLinearization boltzmannPopulationLinearization(
        ArithmeticReal n, ArithmeticReal p, ArithmeticReal ni,
        ArithmeticReal donors, ArithmeticReal acceptors) const;
    BoltzmannRecombinationLinearization boltzmannPopulationLinearization(
        ArithmeticReal n, ArithmeticReal p, ArithmeticReal ni,
        ArithmeticReal donors, ArithmeticReal acceptors,
        const ArithmeticBoltzmannSourceCoefficients& coefficients) const;

    BoltzmannRecombinationLinearization fermiPopulationLinearization(
        ArithmeticReal n, ArithmeticReal p, ArithmeticReal ni, ArithmeticReal electronDOS,
        ArithmeticReal holeDOS, ArithmeticReal donors, ArithmeticReal acceptors,
        const ArithmeticBoltzmannSourceCoefficients& coefficients,
        CarrierStatisticsModel model = CarrierStatisticsModel::FermiDirac) const;

    RecombinationLinearization electronLinearization(
        Real n, Real p, Real ni, Real dopingConcentration = 0.0) const;
    RecombinationLinearization holeLinearization(
        Real n, Real p, Real ni, Real dopingConcentration = 0.0) const;

private:
    BoltzmannRecombinationLinearization populationLinearization(
        ArithmeticReal n, ArithmeticReal p, ArithmeticReal ni,
        ArithmeticReal donors, ArithmeticReal acceptors,
        const ArithmeticBoltzmannSourceCoefficients& coefficients,
        ArithmeticReal electronDOS, ArithmeticReal holeDOS, CarrierStatisticsModel model) const;
    Real srhDenominator(Real n, Real p, Real ni,
                        Real dopingConcentration) const;
    Real srhGeneralizedDenominator(
        Real n, Real p, Real n1, Real p1,
        Real electronDegeneracy, Real holeDegeneracy,
        Real dopingConcentration) const;

    RecombinationModelConfig config_;
    BandToBandTunnelingModel bandToBand_;
    bool srhEnabled_ = false;
    bool augerEnabled_ = false;
};

RecombinationModelConfig recombinationModelConfig(
    std::vector<std::string> mechanisms,
    Real taun = 1.0e-5,
    Real taup = 3.0e-6,
    SRHDopingDependenceConfig srhDopingDependence = {});

SRHDopingDependenceConfig srhDopingDependenceConfigFromJson(
    const nlohmann::json& value,
    UnitScalingConfig scaling = {});

AugerDensityDependenceConfig augerDensityDependenceConfigFromJson(
    const nlohmann::json& value, UnitScalingConfig scaling = {});

} // namespace vela
