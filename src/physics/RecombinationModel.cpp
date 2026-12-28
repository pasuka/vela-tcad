#include "vela/physics/RecombinationModel.h"
#include "vela/physics/CarrierStatistics.h"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace vela {

Real RecombinationModel::localRate(
    const RecombinationPoint& point,
    const GeneralizedSrhCarrierState* srhState,
    const GeneralizedSrhCarrierState* augerState) const
{
    const auto& [electronTransportDensity, electronSrhDensity, holeDensity, ni, nc, nv,
                 quasiFermiSplitting_V, vt, statistics, shift, donors, acceptors] = point;
    const Real dopingConcentration = srhDopingConcentration(donors, acceptors);
    GeneralizedSrhCarrierState computedSrh;
    GeneralizedSrhCarrierState computedAuger;
    Real rate = 0.0;
    if (srhEnabled()) {
        if (srhState == nullptr) {
            computedSrh = generalizedSrhCarrierState(
                electronSrhDensity, holeDensity, ni, nc, nv,
                quasiFermiSplitting_V, vt, statistics,
                shift);
            srhState = &computedSrh;
        }
        const GeneralizedSrhCarrierState& state = *srhState;
        rate += srhRateGeneralizedFromExcessProduct(
            state.excessProduct, electronSrhDensity, holeDensity, ni, ni,
            state.electronDegeneracy, state.holeDegeneracy,
            dopingConcentration);
    }
    if (augerEnabled()) {
        if (usesClassicalAugerExcessProduct()) {
            rate += augerRate(
                electronTransportDensity, holeDensity, ni);
        } else {
            if (augerState == nullptr) {
                // The other inputs are identical within this node evaluation.
                // Keep distinct SRH/transport densities for quantum coupling.
                if (srhState != nullptr && shift == 0.0 &&
                    std::bit_cast<std::uint64_t>(electronTransportDensity) ==
                        std::bit_cast<std::uint64_t>(electronSrhDensity)) {
                    augerState = srhState;
                } else {
                    computedAuger = generalizedSrhCarrierState(
                        electronTransportDensity, holeDensity, ni, nc, nv,
                        quasiFermiSplitting_V, vt, statistics);
                    augerState = &computedAuger;
                }
            }
            const GeneralizedSrhCarrierState& state = *augerState;
            rate += augerRateFromExcessProduct(
                state.excessProduct, electronTransportDensity, holeDensity);
        }
    }
    return rate;
}

namespace {

constexpr Real kMaxAugerCarrier = 1.0e30;

Real limitedAugerCarrier(Real value)
{
    return std::clamp(value, -kMaxAugerCarrier, kMaxAugerCarrier);
}

Real limitedExcessProduct(Real n, Real p, Real ni)
{
    return classicalAugerProduct(n,p,ni).value;
}

Real limitedExcessValue(Real value)
{
    constexpr Real limit = kMaxAugerCarrier * kMaxAugerCarrier;
    return std::clamp(value, -limit, limit);
}

// Value and density derivative of C*n*(1+H*exp(-n/N0)). A constant
// coefficient continuation below zero keeps trial-state evaluation finite.
template<class Scalar>
std::pair<Scalar, Scalar> augerCarrierFactor(
    Scalar density, Scalar coefficient, Scalar enhancement, Scalar referenceDensity)
{
    const Scalar maxCarrier = static_cast<Scalar>(1.0e30L);
    const Scalar n = std::clamp(density, -maxCarrier, maxCarrier);
    const Scalar active = std::abs(density) < maxCarrier ? 1 : 0;
    if (enhancement == 0.0)
        return {coefficient * n, coefficient * active};
    const Scalar ratio = std::max(n, Scalar{0}) / referenceDensity;
    if (ratio > 700.0)
        return {coefficient * n, coefficient * active};
    const Scalar term = enhancement * std::exp(-ratio);
    return {coefficient * n * (1.0 + term),
            coefficient * (1.0 + term * (1.0 - ratio)) * active};
}

template<class Scalar, class Parameters>
Scalar dopingDependentLifetime(Scalar concentration, const Parameters& parameters)
{
    const Scalar doping = std::abs(concentration);
    const Scalar ratio = doping / parameters.referenceDoping;
    const Scalar tauMin = parameters.tauMin, tauMax = parameters.tauMax;
    return tauMin + (tauMax - tauMin) /
            (1.0 + std::pow(ratio, static_cast<Scalar>(parameters.gamma)));
}

void validateLifetimeParameters(const SRHLifetimeParameters& parameters,
                                const char* carrier)
{
    if (!std::isfinite(parameters.tauMin) || parameters.tauMin < 0.0 ||
        !std::isfinite(parameters.tauMax) || parameters.tauMax <= 0.0 ||
        parameters.tauMin > parameters.tauMax ||
        !std::isfinite(parameters.referenceDoping) ||
        parameters.referenceDoping <= 0.0 ||
        !std::isfinite(parameters.gamma) || parameters.gamma <= 0.0) {
        throw std::invalid_argument(
            std::string("RecombinationModel: invalid ") + carrier +
            " SRH doping-dependent lifetime parameters.");
    }
}

} // namespace

ClassicalAugerProduct classicalAugerProduct(Real n,Real p,Real ni)
{
    const Real nn=limitedAugerCarrier(n),pp=limitedAugerCarrier(p);
    return {nn*pp-ni*ni,std::abs(n)<kMaxAugerCarrier?pp:0.,
            std::abs(p)<kMaxAugerCarrier?nn:0.};
}

RecombinationModel::RecombinationModel(RecombinationModelConfig config)
    : config_(std::move(config))
    , bandToBand_(config_.bandToBand)
{
    if (config_.volumePolicy != "legacy_node" &&
        config_.volumePolicy != "material_local_mixed_voronoi" &&
        config_.volumePolicy != "material_local_circumcentric" &&
        config_.volumePolicy != "material_local_box")
        throw std::invalid_argument("Unsupported recombination_volume_policy");
    if (config_.srhDopingDependence.densityCoupling != "quantum" &&
        config_.srhDopingDependence.densityCoupling != "sentaurus_default" &&
        !config_.srhDopingDependence.usesQuantumBandEdge()) {
        throw std::invalid_argument(
            "RecombinationModel: SRH density coupling must be 'quantum', "
            "'sentaurus_default', or 'quantum_band_edge'.");
    }
    if (config_.augerExcessProduct != "generalized_fermi" &&
        config_.augerExcessProduct != "classical_np") {
        throw std::invalid_argument(
            "RecombinationModel: Auger excess product must be "
            "'generalized_fermi' or 'classical_np'.");
    }
    for (const std::string& mechanism : config_.mechanisms) {
        if (mechanism == "srh") {
            srhEnabled_ = true;
        } else if (mechanism == "auger") {
            augerEnabled_ = true;
        } else if (mechanism == "none") {
            // Explicitly accepted for experiments that disable recombination.
        } else {
            throw std::invalid_argument(
                "RecombinationModel: unknown recombination mechanism '" + mechanism + "'.");
        }
    }

    if (srhEnabled_ && (config_.taun <= 0.0 || config_.taup <= 0.0))
        throw std::invalid_argument("RecombinationModel: SRH lifetimes must be positive.");
    if (config_.srhDopingDependence.enabled) {
        if (config_.srhDopingDependence.concentrationBasis != "total_impurity" &&
            config_.srhDopingDependence.concentrationBasis != "net_doping") {
            throw std::invalid_argument(
                "RecombinationModel: SRH doping concentration_basis must be "
                "'total_impurity' or 'net_doping'.");
        }
        validateLifetimeParameters(config_.srhDopingDependence.electron, "electron");
        validateLifetimeParameters(config_.srhDopingDependence.hole, "hole");
    }
    if (config_.srhDopingDependence.temperatureDependence &&
        (!std::isfinite(config_.srhDopingDependence.temperature_K) ||
         config_.srhDopingDependence.temperature_K <= 0.0 ||
         !std::isfinite(config_.srhDopingDependence.referenceTemperature_K) ||
         config_.srhDopingDependence.referenceTemperature_K <= 0.0 ||
         !std::isfinite(config_.srhDopingDependence.electronTemperatureExponent) ||
         !std::isfinite(config_.srhDopingDependence.holeTemperatureExponent))) {
        throw std::invalid_argument(
            "RecombinationModel: invalid SRH temperature-dependence parameters.");
    }
    if (augerEnabled_ && (config_.augerCn < 0.0 || config_.augerCp < 0.0))
        throw std::invalid_argument("RecombinationModel: Auger coefficients cannot be negative.");
    const auto& auger = config_.augerDensityDependence;
    if (!std::isfinite(auger.electronEnhancement) || auger.electronEnhancement < 0.0 ||
        !std::isfinite(auger.holeEnhancement) || auger.holeEnhancement < 0.0 ||
        !std::isfinite(auger.electronReferenceDensity) || auger.electronReferenceDensity <= 0.0 ||
        !std::isfinite(auger.holeReferenceDensity) || auger.holeReferenceDensity <= 0.0)
        throw std::invalid_argument("RecombinationModel: invalid Auger density dependence.");
}

template<class Scalar>
static Scalar lifetimeAtTemperature(Scalar base, const SRHDopingDependenceConfig& cfg,
                                    Real exponent)
{
    if (!cfg.temperatureDependence)
        return base;
    return base * std::pow(Scalar(cfg.temperature_K) / cfg.referenceTemperature_K, Scalar(exponent));
}

// Keep non-regional QF paths on their original arithmetic. Regional
// parameters and node states enter as Real, then each law is evaluated
// in the runner's arithmetic before returning to the QF state boundary.
template<class Evaluate>
static auto sourceArithmetic(const RecombinationModelConfig& config, Evaluate evaluate)
{
    if constexpr (compiledArithmeticPrecision == ArithmeticPrecision::Extended80) {
        if (config.regionalArithmetic) return evaluate.template operator()<ArithmeticReal>();
    }
    return evaluate.template operator()<Real>();
}

template<class Scalar>
static Scalar sourceLifetime(const RecombinationModelConfig& config, Scalar doping, bool electron)
{
    const auto& cfg = config.srhDopingDependence;
    const Scalar base = cfg.enabled
        ? dopingDependentLifetime(doping, electron ? cfg.electron : cfg.hole)
        : Scalar(electron ? config.taun : config.taup);
    return lifetimeAtTemperature(base, cfg, electron ? cfg.electronTemperatureExponent
                                                    : cfg.holeTemperatureExponent);
}

Real RecombinationModel::electronLifetime(Real dopingConcentration) const
{
    return sourceArithmetic(config_, [&]<class Scalar>() -> Real {
        return sourceLifetime(config_, Scalar(dopingConcentration), true);
    });
}

Real RecombinationModel::holeLifetime(Real dopingConcentration) const
{
    return sourceArithmetic(config_, [&]<class Scalar>() -> Real {
        return sourceLifetime(config_, Scalar(dopingConcentration), false);
    });
}

template<class Scalar>
static auto srhTerms(const RecombinationModelConfig& config, Scalar doping,
                     Scalar n, Scalar p, Scalar n1, Scalar p1, Scalar gn, Scalar gp)
{
    const Scalar taun = sourceLifetime(config, doping, true);
    const Scalar taup = sourceLifetime(config, doping, false);
    return std::array{taup * (n + gn * n1) + taun * (p + gp * p1), taun, taup};
}

Real RecombinationModel::srhDopingConcentration(
    Real donors, Real acceptors) const
{
    if (config_.srhDopingDependence.concentrationBasis == "net_doping")
        return std::abs(donors - acceptors);
    return std::abs(donors) + std::abs(acceptors);
}

Real RecombinationModel::srhDenominator(
    Real n, Real p, Real ni, Real dopingConcentration) const
{
    return srhGeneralizedDenominator(
        n, p, ni, ni, 1.0, 1.0, dopingConcentration);
}

Real RecombinationModel::srhGeneralizedDenominator(
    Real n, Real p, Real n1, Real p1,
    Real electronDegeneracy, Real holeDegeneracy,
    Real dopingConcentration) const
{
    return sourceArithmetic(config_, [&]<class Scalar>() -> Real {
        return srhTerms<Scalar>(config_, dopingConcentration, n, p, n1, p1,
                                electronDegeneracy, holeDegeneracy)[0];
    });
}

Real RecombinationModel::srhRate(
    Real n, Real p, Real ni, Real dopingConcentration) const
{
    return srhRateFromExcessProduct(
        n * p - ni * ni, n, p, ni, dopingConcentration);
}

Real RecombinationModel::srhRateFromExcessProduct(Real excessProduct,
                                                  Real n,
                                                  Real p,
                                                  Real ni,
                                                  Real dopingConcentration) const
{
    return srhRateGeneralizedFromExcessProduct(
        excessProduct, n, p, ni, ni, 1.0, 1.0, dopingConcentration);
}

Real RecombinationModel::srhRateGeneralizedFromExcessProduct(
    Real excessProduct,
    Real n,
    Real p,
    Real n1,
    Real p1,
    Real electronDegeneracy,
    Real holeDegeneracy,
    Real dopingConcentration) const
{
    if (!srhEnabled_)
        return 0.0;
    return sourceArithmetic(config_, [&]<class Scalar>() -> Real {
        const auto [den, taun, taup] = srhTerms<Scalar>(
            config_, dopingConcentration, n, p, n1, p1, electronDegeneracy, holeDegeneracy);
        if (std::abs(den) < 1.0e-100)
            return 0.0;
        return limitedExcessValue(excessProduct) / den;
    });
}

Real RecombinationModel::augerRate(Real n, Real p, Real ni) const
{
    return augerRateFromExcessProduct(limitedExcessProduct(n, p, ni), n, p);
}

Real RecombinationModel::augerRateFromExcessProduct(Real excessProduct,
                                                    Real n,
                                                    Real p) const
{
    if (!augerEnabled_ || (!config_.augerWithGeneration && excessProduct <= 0.0))
        return 0.0;
    return sourceArithmetic(config_, [&]<class Scalar>() -> Real {
        const auto& a = config_.augerDensityDependence;
        const auto electron = augerCarrierFactor<Scalar>(n, config_.augerCn,
            a.enabled ? a.electronEnhancement : 0.0, a.electronReferenceDensity);
        const auto hole = augerCarrierFactor<Scalar>(p, config_.augerCp,
            a.enabled ? a.holeEnhancement : 0.0, a.holeReferenceDensity);
        return (electron.first + hole.first) *
               limitedExcessValue(excessProduct);
    });
}

Real RecombinationModel::totalRate(
    Real n, Real p, Real ni, Real dopingConcentration) const
{
    const Real excessProduct = limitedExcessProduct(n, p, ni);
    return totalRateFromExcessProduct(
        excessProduct, n, p, ni, dopingConcentration);
}

Real RecombinationModel::totalRateFromExcessProduct(Real excessProduct,
                                                    Real n,
                                                    Real p,
                                                    Real ni,
                                                    Real dopingConcentration) const
{
    return totalRateGeneralizedFromExcessProduct(
        excessProduct, n, p, ni, ni, 1.0, 1.0,
        dopingConcentration);
}

Real RecombinationModel::totalRateGeneralizedFromExcessProduct(
    Real excessProduct,
    Real n,
    Real p,
    Real n1,
    Real p1,
    Real electronDegeneracy,
    Real holeDegeneracy,
    Real dopingConcentration) const
{
    return srhRateGeneralizedFromExcessProduct(
               excessProduct, n, p, n1, p1,
               electronDegeneracy, holeDegeneracy,
               dopingConcentration)
         + augerRateFromExcessProduct(excessProduct, n, p);
}

RecombinationRateDerivatives RecombinationModel::totalRateDerivativesFromExcessProduct(
    Real excessProduct,
    Real n,
    Real p,
    Real ni,
    Real dopingConcentration) const
{
    RecombinationRateDerivatives derivatives;

    if (srhEnabled_) {
        const auto srh=srhRateGeneralizedDerivativesFromExcessProduct(
            excessProduct,n,p,ni,ni,1.,1.,dopingConcentration);
        derivatives.dRateDExcess+=srh.dRateDExcess;
        derivatives.dRateDn+=srh.dRateDn;
        derivatives.dRateDp+=srh.dRateDp;
    }

    if (augerEnabled_) {
        const auto auger = augerRateDerivativesFromExcessProduct(excessProduct, n, p);
        derivatives.dRateDExcess += auger.dRateDExcess;
        derivatives.dRateDn += auger.dRateDn;
        derivatives.dRateDp += auger.dRateDp;
    }

    return derivatives;
}

GeneralizedRecombinationRateDerivatives
RecombinationModel::srhRateGeneralizedDerivativesFromExcessProduct(
    Real excessProduct,
    Real n,
    Real p,
    Real n1,
    Real p1,
    Real electronDegeneracy,
    Real holeDegeneracy,
    Real dopingConcentration) const
{
    GeneralizedRecombinationRateDerivatives derivatives;
    if (!srhEnabled_)
        return derivatives;

    return sourceArithmetic(config_, [&]<class Scalar>() -> GeneralizedRecombinationRateDerivatives {
        const auto [den, taun, taup] = srhTerms<Scalar>(
            config_, dopingConcentration, n, p, n1, p1, electronDegeneracy, holeDegeneracy);
        if (std::abs(den) < 1.0e-100)
            return derivatives;

        const Scalar limitedExcess = limitedExcessValue(excessProduct);
        const Scalar invDen = 1.0 / den;
        const Scalar common = -limitedExcess * invDen * invDen;
        derivatives.dRateDExcess = std::abs(excessProduct) < kMaxAugerCarrier*kMaxAugerCarrier ? invDen : 0.0;
        derivatives.dRateDn = common * taup;
        derivatives.dRateDp = common * taun;
        derivatives.dRateDElectronDegeneracy =
            common * taup * n1;
        derivatives.dRateDHoleDegeneracy =
            common * taun * p1;
        return derivatives;
    });
}

RecombinationRateDerivatives
RecombinationModel::augerRateDerivativesFromExcessProduct(
    Real excessProduct,
    Real n,
    Real p) const
{
    RecombinationRateDerivatives derivatives;
    // At the kink use the inactive-side derivative, as in the thermal model.
    if (!augerEnabled_ || (!config_.augerWithGeneration && excessProduct <= 0.0))
        return derivatives;

    return sourceArithmetic(config_, [&]<class Scalar>() -> RecombinationRateDerivatives {
        const auto& a = config_.augerDensityDependence;
        const auto electron = augerCarrierFactor<Scalar>(n, config_.augerCn,
            a.enabled ? a.electronEnhancement : 0.0, a.electronReferenceDensity);
        const auto hole = augerCarrierFactor<Scalar>(p, config_.augerCp,
            a.enabled ? a.holeEnhancement : 0.0, a.holeReferenceDensity);
        const Scalar limitedExcess = limitedExcessValue(excessProduct);
        derivatives.dRateDExcess = std::abs(excessProduct) < kMaxAugerCarrier*kMaxAugerCarrier ? electron.first + hole.first : 0.0;
        derivatives.dRateDn = electron.second * limitedExcess;
        derivatives.dRateDp = hole.second * limitedExcess;
        return derivatives;
    });
}

BoltzmannRecombinationLinearization RecombinationModel::boltzmannPopulationLinearization(
    ArithmeticReal n, ArithmeticReal p, ArithmeticReal ni,
    ArithmeticReal donors, ArithmeticReal acceptors) const
{
    const auto& srh = config_.srhDopingDependence;
    const auto& auger = config_.augerDensityDependence;
    const auto lifetime = [](const SRHLifetimeParameters& p) -> ArithmeticBoltzmannSourceCoefficients::Lifetime {
        return {p.tauMin, p.tauMax, p.referenceDoping, p.gamma};
    };
    const ArithmeticBoltzmannSourceCoefficients coefficients{config_.taun, config_.taup,
        {lifetime(srh.electron), lifetime(srh.hole)}, {config_.augerCn, config_.augerCp},
        {auger.electronEnhancement, auger.holeEnhancement},
        {auger.electronReferenceDensity, auger.holeReferenceDensity}};
    return boltzmannPopulationLinearization(n, p, ni, donors, acceptors, coefficients);
}

BoltzmannRecombinationLinearization RecombinationModel::boltzmannPopulationLinearization(
    ArithmeticReal n, ArithmeticReal p, ArithmeticReal ni,
    ArithmeticReal donors, ArithmeticReal acceptors,
    const ArithmeticBoltzmannSourceCoefficients& coefficients) const
{
    return populationLinearization(n, p, ni, donors, acceptors, coefficients, 0, 0,
                                   CarrierStatisticsModel::Boltzmann);
}

BoltzmannRecombinationLinearization RecombinationModel::fermiPopulationLinearization(
    ArithmeticReal n, ArithmeticReal p, ArithmeticReal ni, ArithmeticReal electronDOS,
    ArithmeticReal holeDOS, ArithmeticReal donors, ArithmeticReal acceptors,
    const ArithmeticBoltzmannSourceCoefficients& coefficients, CarrierStatisticsModel model) const
{
    for (const auto value : {n, p, electronDOS, holeDOS})
        if (!(value > 0) || !std::isfinite(value))
            throw std::invalid_argument("Fermi source requires positive finite populations and DOS");
    return populationLinearization(n, p, ni, donors, acceptors, coefficients, electronDOS, holeDOS, model);
}

std::array<ArithmeticReal, 2> RecombinationModel::populationLifetimes(
    ArithmeticReal donors, ArithmeticReal acceptors,
    const ArithmeticBoltzmannSourceCoefficients& coefficients) const
{
    const auto& cfg = config_.srhDopingDependence;
    const auto impurities = cfg.concentrationBasis == "net_doping"
        ? std::abs(donors-acceptors) : donors+acceptors;
    auto taun = cfg.enabled ? dopingDependentLifetime(impurities, coefficients.lifetime[0]) : coefficients.taun;
    auto taup = cfg.enabled ? dopingDependentLifetime(impurities, coefficients.lifetime[1]) : coefficients.taup;
    taun = lifetimeAtTemperature(taun, cfg, cfg.electronTemperatureExponent);
    taup = lifetimeAtTemperature(taup, cfg, cfg.holeTemperatureExponent);
    return {taun, taup};
}

BoltzmannRecombinationLinearization RecombinationModel::populationLinearization(
    ArithmeticReal n, ArithmeticReal p, ArithmeticReal ni,
    ArithmeticReal donors, ArithmeticReal acceptors,
    const ArithmeticBoltzmannSourceCoefficients& coefficients,
    ArithmeticReal electronDOS, ArithmeticReal holeDOS, CarrierStatisticsModel model) const
{
    using Scalar = ArithmeticReal;
    for (const auto value : {n,p,ni,donors,acceptors})
        if (!std::isfinite(value) || value < 0)
            throw std::invalid_argument("Population source requires finite nonnegative concentrations");
    if (bandToBandEnabled())
        throw std::invalid_argument("Population source applies to SRH and Auger");

    BoltzmannRecombinationLinearization out;
    const auto cap = static_cast<Scalar>(1.0e30L);
    const auto excessCap = cap*cap;
    const auto equilibrium = ni*ni;
    const auto equilibriumRounding = std::fma(ni,ni,-equilibrium);
    const auto excess = [&](Scalar electrons, Scalar holes) {
        return std::fma(electrons,holes,-equilibrium)-equilibriumRounding;
    };
    Scalar electronTrap = ni, holeTrap = ni;
    Scalar dElectronTrap = 0, dHoleTrap = 0;
    Scalar fermiExcess = 0, fermiSlopeN = p, fermiSlopeP = n;
    const bool fermi = electronDOS > 0;
    if (fermi) {
        const auto electron = extendedFermiDegeneracy(static_cast<long double>(n) / electronDOS, model);
        const auto hole = extendedFermiDegeneracy(static_cast<long double>(p) / holeDOS, model);
        electronTrap *= static_cast<Scalar>(std::exp(-electron.logCorrection));
        holeTrap *= static_cast<Scalar>(std::exp(-hole.logCorrection));
        const auto slopeN = static_cast<Scalar>(electron.logSlope / n);
        const auto slopeP = static_cast<Scalar>(hole.logSlope / p);
        dElectronTrap = -electronTrap * slopeN;
        dHoleTrap = -holeTrap * slopeP;
        const auto equilibriumShift = static_cast<Scalar>(
            std::expm1(-electron.logCorrection - hole.logCorrection));
        fermiExcess = excess(n, p) - equilibrium * equilibriumShift;
        fermiSlopeN += electronTrap * holeTrap * slopeN;
        fermiSlopeP += electronTrap * holeTrap * slopeP;
    }
    if (srhEnabled_) {
        const auto [taun, taup] = populationLifetimes(donors, acceptors, coefficients);
        const auto denominator = taup*(n+electronTrap)+taun*(p+holeTrap);
        if (std::abs(denominator) >= static_cast<Scalar>(1.0e-100L)) {
            const auto exact = fermi ? fermiExcess : excess(n,p);
            const auto clipped = std::clamp(exact,-excessCap,excessCap);
            const auto inv = Scalar(1)/denominator;
            const auto slope = std::abs(exact)<excessCap ? inv : Scalar(0);
            out.srh = clipped*inv;
            out.dSrhDn = slope*fermiSlopeN-out.srh*inv*taup*(1+dElectronTrap);
            out.dSrhDp = slope*fermiSlopeP-out.srh*inv*taun*(1+dHoleTrap);
        }
    }
    if (augerEnabled_) {
        const bool classical = usesClassicalAugerExcessProduct();
        const auto electrons = classical ? std::min(n,cap) : n;
        const auto holes = classical ? std::min(p,cap) : p;
        const auto exact = fermi && !classical ? fermiExcess : excess(electrons,holes);
        if (config_.augerWithGeneration || exact > 0) {
            const auto clipped = std::clamp(exact,-excessCap,excessCap);
            const auto& a=config_.augerDensityDependence;
            const auto cn = augerCarrierFactor(n, coefficients.augerCoefficient[0],
                a.enabled ? coefficients.enhancement[0] : Scalar{0}, coefficients.referenceDensity[0]);
            const auto cp = augerCarrierFactor(p, coefficients.augerCoefficient[1],
                a.enabled ? coefficients.enhancement[1] : Scalar{0}, coefficients.referenceDensity[1]);
            const auto scale = cn.first+cp.first;
            const auto slope = std::abs(exact)<excessCap ? scale : Scalar(0);
            out.auger = scale*clipped;
            out.dAugerDn = cn.second*clipped + ((!classical || n<cap) ? slope*(classical ? holes : fermiSlopeN) : Scalar(0));
            out.dAugerDp = cp.second*clipped + ((!classical || p<cap) ? slope*(classical ? electrons : fermiSlopeP) : Scalar(0));
        }
    }
    for (const auto value : {out.srh,out.auger,out.dSrhDn,out.dSrhDp,out.dAugerDn,out.dAugerDp})
        if (!std::isfinite(value)) throw std::runtime_error("Nonfinite population source or derivative");
    return out;
}

RecombinationLinearization RecombinationModel::electronLinearization(
    Real n,
    Real p,
    Real ni,
    Real dopingConcentration) const
{
    RecombinationLinearization linearization;

    if (srhEnabled_) {
        const Real den = srhDenominator(n, p, ni, dopingConcentration);
        if (den > 1.0e-100) {
            linearization.diagonal += p / den;
            linearization.rhs += ni * ni / den;
        }
    }

    if (augerEnabled_) {
        const Real limitedN = limitedAugerCarrier(n);
        const Real limitedP = limitedAugerCarrier(p);
        const Real excessProduct = limitedExcessProduct(n, p, ni);
        const auto partials = augerRateDerivativesFromExcessProduct(excessProduct, n, p);
        const Real rate = augerRateFromExcessProduct(excessProduct,n,p);
        const Real derivative = partials.dRateDn + partials.dRateDExcess * (std::abs(n)<kMaxAugerCarrier?limitedP:0.);
        const Real positiveDerivative = std::max(derivative, 0.0);
        linearization.diagonal += positiveDerivative;
        linearization.rhs += positiveDerivative * limitedN - rate;
    }

    return linearization;
}

RecombinationLinearization RecombinationModel::holeLinearization(
    Real n,
    Real p,
    Real ni,
    Real dopingConcentration) const
{
    RecombinationLinearization linearization;

    if (srhEnabled_) {
        const Real den = srhDenominator(n, p, ni, dopingConcentration);
        if (den > 1.0e-100) {
            linearization.diagonal += n / den;
            linearization.rhs += ni * ni / den;
        }
    }

    if (augerEnabled_) {
        const Real limitedN = limitedAugerCarrier(n);
        const Real limitedP = limitedAugerCarrier(p);
        const Real excessProduct = limitedExcessProduct(n, p, ni);
        const auto partials = augerRateDerivativesFromExcessProduct(excessProduct, n, p);
        const Real rate = augerRateFromExcessProduct(excessProduct,n,p);
        const Real derivative = partials.dRateDp + partials.dRateDExcess * (std::abs(p)<kMaxAugerCarrier?limitedN:0.);
        const Real positiveDerivative = std::max(derivative, 0.0);
        linearization.diagonal += positiveDerivative;
        linearization.rhs += positiveDerivative * limitedP - rate;
    }

    return linearization;
}

RecombinationModelConfig recombinationModelConfig(
    std::vector<std::string> mechanisms,
    Real taun,
    Real taup,
    SRHDopingDependenceConfig srhDopingDependence)
{
    RecombinationModelConfig config;
    config.mechanisms = std::move(mechanisms);
    config.taun = taun;
    config.taup = taup;
    config.srhDopingDependence = std::move(srhDopingDependence);
    return config;
}

SRHDopingDependenceConfig srhDopingDependenceConfigFromJson(
    const nlohmann::json& value,
    UnitScalingConfig scaling)
{
    if (!value.is_object())
        throw std::invalid_argument(
            "srh_doping_dependence must be an object.");

    SRHDopingDependenceConfig config;
    // The compiled reference concentrations are SI literals, so express them
    // in the active internal concentration unit before any deck override.
    config.electron.referenceDoping =
        scaling.unitSystem().m3ToInternalConcentration(config.electron.referenceDoping);
    config.hole.referenceDoping =
        scaling.unitSystem().m3ToInternalConcentration(config.hole.referenceDoping);
    config.enabled = value.value("enabled", true);
    config.concentrationBasis = value.value(
        "concentration_basis", config.concentrationBasis);
    config.temperatureDependence = value.value(
        "temperature_dependence", config.temperatureDependence);
    config.temperature_K = value.value("temperature_K", config.temperature_K);
    config.referenceTemperature_K = value.value(
        "reference_temperature_K", config.referenceTemperature_K);
    config.electronTemperatureExponent = value.value(
        "electron_temperature_exponent", config.electronTemperatureExponent);
    config.holeTemperatureExponent = value.value(
        "hole_temperature_exponent", config.holeTemperatureExponent);

    auto parseCarrier = [&](const char* name, SRHLifetimeParameters& parameters) {
        if (!value.contains(name))
            return;
        const auto& carrier = value.at(name);
        if (!carrier.is_object())
            throw std::invalid_argument(
                std::string("srh_doping_dependence.") + name +
                " must be an object.");
        parameters.tauMin = carrier.value("tau_min_s", parameters.tauMin);
        parameters.tauMax = carrier.value("tau_max_s", parameters.tauMax);
        if (carrier.contains("reference_doping_m3")) {
            parameters.referenceDoping = scaling.concentrationToInternal(
                carrier.at("reference_doping_m3").get<Real>());
        }
        parameters.gamma = carrier.value("gamma", parameters.gamma);
    };
    parseCarrier("electron", config.electron);
    parseCarrier("hole", config.hole);

    RecombinationModelConfig validation;
    validation.mechanisms = {"srh"};
    validation.srhDopingDependence = config;
    (void)RecombinationModel(validation);
    return config;
}

AugerDensityDependenceConfig augerDensityDependenceConfigFromJson(
    const nlohmann::json& value, UnitScalingConfig scaling)
{
    if (!value.is_object())
        throw std::invalid_argument("auger_density_dependence must be an object.");
    AugerDensityDependenceConfig config;
    config.enabled = value.value("enabled", true);
    config.electronReferenceDensity = scaling.unitSystem().m3ToInternalConcentration(
        config.electronReferenceDensity);
    config.holeReferenceDensity = scaling.unitSystem().m3ToInternalConcentration(
        config.holeReferenceDensity);
    auto parse = [&](const char* name, Real& enhancement, Real& reference) {
        if (!value.contains(name)) return;
        const auto& carrier = value.at(name);
        if (!carrier.is_object())
            throw std::invalid_argument("Auger carrier settings must be an object.");
        enhancement = carrier.value("enhancement", enhancement);
        if (carrier.contains("reference_density_m3"))
            reference = scaling.concentrationToInternal(
                carrier.at("reference_density_m3").get<Real>());
    };
    parse("electron", config.electronEnhancement, config.electronReferenceDensity);
    parse("hole", config.holeEnhancement, config.holeReferenceDensity);
    RecombinationModelConfig validation;
    validation.augerDensityDependence = config;
    (void)RecombinationModel(validation);
    return config;
}

} // namespace vela
