#include "CoupledDDTransport.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/equation/LegacyPopulationRuntime.h"
#include "vela/equation/BvMethodsCoupledRuntime.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/discretization/Bernoulli.h"
#include <boost/multiprecision/cpp_dec_float.hpp>
#include "vela/equation/ChargeAssembly.h"
#include "vela/equation/EdgeAvalanche.h"
#include "vela/equation/BandToBandSource.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace vela {

using detail::addCompensated;
using detail::limitedExp;
using detail::referencedValueRelativeTo;

namespace {

Real highPrecisionMixedElectronSgFlux(
    Real ni0,
    Real ni1,
    Real psi0,
    Real psi1,
    Real density0,
    Real density1,
    Real Vt,
    Real coefficient,
    bool includeNiGradientDrift)
{
    using HighPrecision = boost::multiprecision::cpp_dec_float_100;
    if (!(coefficient > 0.0) || !(Vt > 0.0))
        return 0.0;
    const HighPrecision thermalVoltage(Vt);
    HighPrecision eta =
        (HighPrecision(psi1) - HighPrecision(psi0)) / thermalVoltage;
    if (includeNiGradientDrift && ni0 > 0.0 && ni1 > 0.0)
        eta += log(HighPrecision(ni1) / HighPrecision(ni0));
    const auto bernoulliHighPrecision = [](const HighPrecision& value)
        -> HighPrecision {
        if (value == 0)
            return HighPrecision(1);
        if (abs(value) < HighPrecision("1e-30")) {
            const HighPrecision square = value * value;
            return HighPrecision(1) - value / 2 + square / 12
                - square * square / 720;
        }
        return HighPrecision(value / (exp(value) - 1));
    };
    const HighPrecision flux = HighPrecision(coefficient) * (
        bernoulliHighPrecision(-eta) * HighPrecision(density0)
        - bernoulliHighPrecision(eta) * HighPrecision(density1));
    return static_cast<Real>(flux);
}

struct ElectronSgSecantFactors {
    Real conductance = 0.0;
    Real logImbalance = 0.0;
};

ElectronSgSecantFactors highPrecisionElectronSgSecantFactors(
    Real ni0,
    Real ni1,
    Real psi0,
    Real psi1,
    Real phin0,
    Real phin1,
    Real Vt,
    Real geometryFactor,
    bool includeNiGradientDrift)
{
    using HighPrecision = boost::multiprecision::cpp_dec_float_100;
    if (!(ni0 > 0.0) || !(ni1 > 0.0) || !(Vt > 0.0))
        return {};

    const HighPrecision thermalVoltage(Vt);
    const HighPrecision endpointExponent0 =
        (HighPrecision(psi0) - HighPrecision(phin0)) / thermalVoltage;
    const HighPrecision endpointExponent1 =
        (HighPrecision(psi1) - HighPrecision(phin1)) / thermalVoltage;
    const HighPrecision exponentLimit(500);
    const HighPrecision clampedExponent0 = endpointExponent0 < -exponentLimit
        ? HighPrecision(-exponentLimit)
        : endpointExponent0 > exponentLimit
          ? exponentLimit : endpointExponent0;
    const HighPrecision clampedExponent1 = endpointExponent1 < -exponentLimit
        ? HighPrecision(-exponentLimit)
        : endpointExponent1 > exponentLimit
          ? exponentLimit : endpointExponent1;

    HighPrecision eta =
        (HighPrecision(psi1) - HighPrecision(psi0)) / thermalVoltage;
    if (includeNiGradientDrift)
        eta += log(HighPrecision(ni1) / HighPrecision(ni0));
    HighPrecision logImbalance =
        (HighPrecision(phin1) - HighPrecision(phin0)) / thermalVoltage;
    if (!includeNiGradientDrift)
        logImbalance += log(HighPrecision(ni0) / HighPrecision(ni1));
    logImbalance +=
        (clampedExponent0 - endpointExponent0)
        - (clampedExponent1 - endpointExponent1);

    const auto bernoulliHighPrecision = [](const HighPrecision& value)
        -> HighPrecision {
        if (value == 0)
            return HighPrecision(1);
        if (abs(value) < HighPrecision("1e-30")) {
            const HighPrecision square = value * value;
            return HighPrecision(1) - value / 2 + square / 12
                - square * square / 720;
        }
        return HighPrecision(value / (exp(value) - 1));
    };
    const HighPrecision relativeDifferenceOverLog = logImbalance == 0
        ? HighPrecision(1)
        : (exp(logImbalance) - 1) / logImbalance;
    const HighPrecision rightState = bernoulliHighPrecision(eta)
        * HighPrecision(ni1) * exp(clampedExponent1);
    const HighPrecision conductance = HighPrecision(geometryFactor)
        * thermalVoltage * rightState * relativeDifferenceOverLog;
    return {
        static_cast<Real>(conductance),
        static_cast<Real>(logImbalance),
    };
}

} // namespace

std::vector<CoupledDDPoissonTermDiagnostic>
CoupledDDAssembler::poissonTermDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs) const
{
    return poissonTermDiagnostics(x, bcs, VectorXd{}, VectorXd{});
}

std::vector<CoupledDDPoissonTermDiagnostic>
CoupledDDAssembler::poissonTermDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    const VectorXd& suppliedElectronDensity,
    const VectorXd& suppliedHoleDensity) const
{
    return poissonTermDiagnosticsImpl(x, bcs, suppliedElectronDensity,
                                      suppliedHoleDensity, nullptr);
}

std::vector<CoupledDDPoissonTermDiagnostic>
CoupledDDAssembler::feedbackSubstitutionPoissonTermDiagnostics(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
    const CoupledDDFeedbackStateSubstitution& substitution) const
{
    if (!substitution.replaceElectronDensity || !substitution.replaceHoleDensity ||
        substitution.replaceElectronQuasiFermi || substitution.replaceHoleQuasiFermi ||
        substitution.replaceTransportMobility)
        throw std::invalid_argument("Frozen Poisson ledger requires both densities only.");
    return poissonTermDiagnosticsImpl(x, bcs, substitution.electronDensity,
                                      substitution.holeDensity, &substitution);
}

std::vector<CoupledDDPoissonTermDiagnostic>
CoupledDDAssembler::poissonTermDiagnosticsImpl(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
    const VectorXd& suppliedElectronDensity, const VectorXd& suppliedHoleDensity,
    const CoupledDDFeedbackStateSubstitution* substitution) const
{
    if (auto runtime = coupledStateRuntime(); usesPopulationState() && runtime) {
        if(substitution)throw std::invalid_argument("population Poisson diagnostic substitution is unsupported");
        return runtime->populationPoissonTerms(x,bcs);
    }
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    if (x.size() != 3 * N) {
        throw std::invalid_argument(
            "CoupledDDAssembler::poissonTermDiagnostics: vector size mismatch.");
    }
    const bool hasSuppliedCarrierState =
        suppliedElectronDensity.size() != 0 || suppliedHoleDensity.size() != 0;
    if (hasSuppliedCarrierState &&
        (suppliedElectronDensity.size() != N ||
         suppliedHoleDensity.size() != N)) {
        throw std::invalid_argument(
            "CoupledDDAssembler::poissonTermDiagnostics: supplied density size mismatch.");
    }

    // Validate substitutions through the actual entry before evaluating the
    // observer. The ordinary four-argument observer still only diagnoses the
    // supplied map and retains its original reconstructed-charge semantics.
    const VectorXd production = substitution
        ? feedbackSubstitutionResidual(x, bcs, *substitution) : residual(x, bcs);

    std::vector<CoupledDDPoissonTermDiagnostic> terms(Nidx);
    for (Index node = 0; node < Nidx; ++node)
        terms[node].nodeId = node;

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
        const Edge& edge = mesh_.getEdge(edgeId);
        if (edge.length < 1.0e-30)
            continue;
        // Match the actual edge loop's coefficient and operation order. In a
        // biased, nearly flat region, scaling a previously subtracted packed
        // difference gives a different rounded flux than scaling endpoints.
        const Real conductance = edge.length > 1.0e-30
            ? edgeAssemblyKernels_[edgeId].poissonCoupling
            : detail::edgeEpsilon(edgeCells_, mesh_, matdb_, edgeId) *
                poissonCouple_[edgeId] / edge.length;
        const Real psi0 = x(psiOffset() + static_cast<int>(edge.n0)) * potentialScale;
        const Real psi1 = x(psiOffset() + static_cast<int>(edge.n1)) * potentialScale;
        const Real flux = conductance * (psi0 - psi1);
        terms[edge.n0].dielectricFlux += flux;
        terms[edge.n1].dielectricFlux -= flux;
        terms[edge.n0].dielectricFluxAbsSum += std::abs(flux);
        terms[edge.n1].dielectricFluxAbsSum += std::abs(flux);
        const Real operand=std::abs(conductance*potentialScale)*(std::abs(x(psiOffset()+edge.n0))+std::abs(x(psiOffset()+edge.n1)));
        terms[edge.n0].dielectricOperandSum+=operand;
        terms[edge.n1].dielectricOperandSum+=operand;
    }

    const VectorXd n = electronDensity(x);
    const VectorXd p = holeDensity(x);
    refreshIalMobility(x);
    const Real chargeAreaFactor =
        scaling_.enabled ? scaling_.chargeAreaFactor : 1.0;
    for (Index node = 0; node < Nidx; ++node) {
        const int i = static_cast<int>(node);
        const Real chargeMeasure =
            constants::q * poissonChargeVol_[node] * chargeAreaFactor;
        terms[node].intrinsicDensity = bands_.ni[node];
        terms[node].electronDensityOfStates = bands_.Nc[node];
        terms[node].holeDensityOfStates = bands_.Nv[node];
        terms[node].reconstructedElectronDensity = n(i);
        terms[node].reconstructedHoleDensity = p(i);
        if (hasSuppliedCarrierState &&
            suppliedElectronDensity(i) > 0.0 &&
            suppliedHoleDensity(i) > 0.0 && bands_.ni[node] > 0.0) {
            const Real psiPhysical =
                x(psiOffset() + i) * potentialScale;
            const Real electronReference =
                electronQuasiFermiReferenceAt(node);
            const Real holeReference = holeQuasiFermiReferenceAt(node);
            const Real electronCurrentQf = electronReference +
                x(phinOffset() + i) * potentialScale;
            const Real holeCurrentQf = holeReference +
                x(phipOffset() + i) * potentialScale;
            const Real electronRequiredIncrement = electronQuasiFermiPotential(
                bands_.niElectron[node], bands_.Nc[node], psiPhysical - electronReference,
                suppliedElectronDensity(i), Vt_, carrierStatistics_);
            const Real holeRequiredIncrement = holeQuasiFermiPotential(
                bands_.niHole[node], bands_.Nv[node], psiPhysical - holeReference,
                suppliedHoleDensity(i), Vt_, carrierStatistics_);
            terms[node].suppliedElectronDensity = suppliedElectronDensity(i);
            terms[node].suppliedHoleDensity = suppliedHoleDensity(i);
            terms[node].electronRequiredQuasiFermiPotential =
                electronReference + electronRequiredIncrement;
            terms[node].holeRequiredQuasiFermiPotential =
                holeReference + holeRequiredIncrement;
            terms[node].electronQuasiFermiMappingError = electronCurrentQf -
                terms[node].electronRequiredQuasiFermiPotential;
            terms[node].holeQuasiFermiMappingError = holeCurrentQf -
                terms[node].holeRequiredQuasiFermiPotential;
            terms[node].hasSuppliedCarrierState = true;
        }
        terms[node].electronCharge = constants::q * poissonElectronVol_[node] * chargeAreaFactor *
            (substitution ? suppliedElectronDensity(i) : n(i));
        terms[node].holeCharge = -constants::q * poissonHoleVol_[node] * chargeAreaFactor *
            (substitution ? suppliedHoleDensity(i) : p(i));
        terms[node].dopingCharge =
            -constants::q * poissonDopantVol_[node] * chargeAreaFactor * doping_.netDoping(node);
        terms[node].fixedInterfaceCharge = -fixedInterfaceChargeRhs_(i);
    }

    if (scaling_.enabled) {
        const Real poissonScale =
            scaling_.permittivityReference_F_per_m * scaling_.V0;
        for (auto& term : terms) {
            term.dielectricFlux /= poissonScale;
            term.dielectricOperandSum /= poissonScale;
            term.dielectricFluxAbsSum /= std::abs(poissonScale);
            term.electronCharge /= poissonScale;
            term.holeCharge /= poissonScale;
            term.dopingCharge /= poissonScale;
            term.fixedInterfaceCharge /= poissonScale;
        }
    }

    for (Index node = 0; node < Nidx; ++node) {
        auto& term = terms[node];
        term.unconstrainedResidual =
            term.dielectricFlux + term.electronCharge + term.holeCharge +
            term.dopingCharge + term.fixedInterfaceCharge;
        term.productionResidual =
            production(psiOffset() + static_cast<int>(node));
        term.constrained = bcs.psi.find(node) != bcs.psi.end();
        term.boundaryReplacement = term.constrained
            ? term.productionResidual - term.unconstrainedResidual
            : 0.0;
        term.closureError = term.productionResidual -
            (term.unconstrainedResidual + term.boundaryReplacement);
    }
    return terms;
}

std::vector<CoupledDDCarrierTermDiagnostic>
CoupledDDAssembler::carrierContinuityTermDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs) const
{
    return carrierContinuityTermDiagnosticsImpl(
        x, bcs, nullptr, impactIonizationEnabled_);
}

std::vector<CoupledDDCarrierTermDiagnostic>
CoupledDDAssembler::carrierContinuityEquationTermDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    std::vector<CoupledDDCarrierTermDiagnostic>* naturalTerms) const
{
    return carrierContinuityTermDiagnosticsImpl(
        x, bcs, nullptr, impactIonizationCoupled_, nullptr, naturalTerms);
}

std::vector<CoupledDDCarrierTermDiagnostic>
CoupledDDAssembler::feedbackSubstitutionCarrierContinuityTermDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    const CoupledDDFeedbackStateSubstitution& substitution) const
{
    return carrierContinuityTermDiagnosticsImpl(
        x, bcs, &substitution, impactIonizationEnabled_);
}

std::vector<CoupledDDCarrierTermDiagnostic>
CoupledDDAssembler::carrierContinuityTermDiagnosticsImpl(
    const VectorXd& state,
    const CoupledDDBoundaryConditions& bcs,
    const CoupledDDFeedbackStateSubstitution* substitution,
    bool includeImpactIonization,
    const CoupledDDAssemblyAuditOptions* audit,
    std::vector<CoupledDDCarrierTermDiagnostic>* naturalTerms) const
{
    if (mobilityConfig_.model == "ialmob" && substitution != nullptr)
        throw std::invalid_argument("IALMob feedback-substitution diagnostics are not qualified");

    if(auto runtime=coupledStateRuntime()) {
        if(substitution)throw std::invalid_argument("BVMethods feedback substitution unqualified");
        if (naturalTerms)
            throw std::invalid_argument("Paired continuity diagnostics require the standard assembler");
        return runtime->terms(state,bcs,includeImpactIonization);
    }
    if(auto split=splitRuntime()) {
        if(substitution)throw std::invalid_argument("Split DD feedback diagnostics are unqualified");
        if (naturalTerms)
            throw std::invalid_argument("Paired continuity diagnostics require the standard assembler");
        return split->terms(state,bcs);
    }
    const VectorXd qf = usesLegacyPopulationState() ? legacyPopulationQfCoordinates(state) : VectorXd{};
    const VectorXd& x = usesLegacyPopulationState() ? qf : state;
    ScopedPerformanceTimer timer("dd.continuity_diagnostics");
    incrementPerformanceCounter("dd.continuity_diagnostics_calls");
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    if (x.size() != 3 * N)
        throw std::invalid_argument(
            "CoupledDDAssembler::carrierContinuityTermDiagnostics: vector size mismatch.");

    std::vector<CoupledDDCarrierTermDiagnostic> terms(Nidx);
    for (Index i = 0; i < Nidx; ++i)
        terms[i].nodeId = i;

    const TransportState fields(*this, state, x, substitution);
    const auto& n = fields.n;
    const auto& p = fields.p;
    const auto& psi = fields.psi;
    const auto& phinPhysical = fields.phin;
    const auto& phipPhysical = fields.phip;
    const Real potentialScale = fields.potentialScale;
    const Real fieldFactor = fields.fieldFactor;
    const AvalancheFields avalanche(*this, includeImpactIonization, psi, phinPhysical, phipPhysical,
                                   n, p, fieldFactor);
    const std::vector<Real> bandToBandSourceIntegrals =
        recombination_.bandToBandEnabled()
        ? detail::bandToBandGenerationNodeSourceIntegrals(
              recombination_.bandToBand(), scaling_.unitSystem, mesh_,
              cellMaterials_, psi, fieldFactor)
        : std::vector<Real>{};
    for (int i = 0; i < N; ++i) {
        terms[static_cast<std::size_t>(i)].electronDensity_m3 = n(i);
        terms[static_cast<std::size_t>(i)].holeDensity_m3 = p(i);
    }
    const Real sourceIntegralFactor = scaling_.enabled
        ? scaling_.unitSystem.continuitySourceIntegralFactor()
        : 1.0;
    const bool sgCurrentAvalanche = avalanche.edgeCurrent;
    const detail::SgAvalancheSourceComponentIntegrals sgAvalancheSourceComponents =
        sgCurrentAvalanche
        ? detail::currentDensityAvalancheSourceComponentIntegrals(
            impactIonizationConfig_,
            *impactIonization_,
            mobilityConfig_,
            *mobility_,
            edgeCells_,
            mesh_,
            doping_,
            cellMaterials_,
            psi,
            phinPhysical,
            phipPhysical,
            n,
            p,
            bands_.ni,
            Vt_,
            fieldFactor,
            carrierStatistics_,
            bands_.Nc,
            bands_.Nv,
            usesLegacyPopulationState())
        : detail::SgAvalancheSourceComponentIntegrals{};

    std::vector<bool> hasElectronContribution(static_cast<std::size_t>(N), false);
    std::vector<bool> hasHoleContribution(static_cast<std::size_t>(N), false);

    const bool compensated = audit && audit->compensated;
    std::vector<Real> eComp(compensated ? N : 0, 0), hComp(compensated ? N : 0, 0);
    auto addFlux = [&](int node, bool electron, Real value) {
        Real& sum = electron ? terms[node].electronFlux : terms[node].holeFlux;
        if (compensated) addCompensated(sum, electron ? eComp[node] : hComp[node], value);
        else sum += value;
    };
    for (Index ordinal = 0; ordinal < mesh_.numEdges(); ++ordinal) {
        const Index e = audit && !audit->edgeOrder.empty() ? audit->edgeOrder[ordinal] : ordinal;
        const Edge& edge = mesh_.getEdge(e);
        const EdgeAssemblyKernel& edgeKernel = edgeAssemblyKernels_[e];
        const Real h = edge.length;
        if (h < 1.0e-30)
            continue;

        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const auto values = fields.edge(e);
        const ContinuityEdge transport{*this, edgeKernel, x, potentialScale, values.psi};
        const Real mun = fields.mobility(e, CarrierType::Electron, values);
        if (mun > 0.0) {
            hasElectronContribution[static_cast<std::size_t>(i)] = true;
            hasElectronContribution[static_cast<std::size_t>(j)] = true;
            const Real coef = mun * Vt_ * fieldFactor * couple_[e] / h;
            const Real nFlux = transport.flux(CarrierType::Electron,
                values.electronRelative, values.phin, {n(i), n(j)}, values.electronDrop, coef);
            addFlux(i, true, nFlux);
            addFlux(j, true, -nFlux);
            terms[static_cast<Index>(i)].electronFluxAbsSum += std::abs(nFlux);
            terms[static_cast<Index>(j)].electronFluxAbsSum += std::abs(nFlux);
        }

        const Real mup = fields.mobility(e, CarrierType::Hole, values);
        if (mup > 0.0) {
            hasHoleContribution[static_cast<std::size_t>(i)] = true;
            hasHoleContribution[static_cast<std::size_t>(j)] = true;
            const Real coef = mup * Vt_ * fieldFactor * couple_[e] / h;
            const Real pFlux = transport.flux(CarrierType::Hole,
                values.holeRelative, values.phip, {p(i), p(j)}, values.holeDrop, coef);
            addFlux(i, false, pFlux);
            addFlux(j, false, -pFlux);
            terms[static_cast<Index>(i)].holeFluxAbsSum += std::abs(pFlux);
            terms[static_cast<Index>(j)].holeFluxAbsSum += std::abs(pFlux);
        }
    }

    if (compensated) {
        for (int i = 0; i < N; ++i) {
            terms[i].electronFlux += eComp[i];
            terms[i].holeFlux += hComp[i];
        }
    }

    for (Index i = 0; i < Nidx; ++i) {
        const int ii = static_cast<int>(i);
        const Real ni = bands_.ni[i];
        if (ni <= 0.0)
            continue;

        if (recombination_.srhEnabled() || recombination_.augerEnabled()) {
            const Real R = fields.recombination(i);
            if (R != 0.0) {
                const Real contribution = R * recombinationVol_[i] * sourceIntegralFactor;
                terms[i].electronRecombination += contribution;
                terms[i].holeRecombination += contribution;
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }

        if (recombination_.bandToBandEnabled()) {
            const Real contribution =
                -bandToBandSourceIntegrals[i] * sourceIntegralFactor;
            if (contribution != 0.0) {
                terms[i].electronRecombination += contribution;
                terms[i].holeRecombination += contribution;
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }

        if (includeImpactIonization && sgCurrentAvalanche) {
            const Real source =
                sgAvalancheSourceComponents.combined[i] * sourceIntegralFactor;
            const Real contribution = -source;
            if (contribution != 0.0) {
                terms[i].electronImpact += contribution;
                terms[i].holeImpact += contribution;
                terms[i].impactElectronSource +=
                    sgAvalancheSourceComponents.electron[i] * sourceIntegralFactor;
                terms[i].impactHoleSource +=
                    sgAvalancheSourceComponents.hole[i] * sourceIntegralFactor;
                terms[i].impactCombinedSource += source;
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        } else if (includeImpactIonization) {
            const Real G = fields.avalanche(i, avalanche);
            if (G != 0.0) {
                const Real contribution = -G * vol_[i] * sourceIntegralFactor;
                terms[i].electronImpact += contribution;
                terms[i].holeImpact += contribution;
                terms[i].impactCombinedSource += G * vol_[i] * sourceIntegralFactor;
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }
    }

    if (scaling_.enabled) {
        const Real continuityScale = scaling_.C0 * scaling_.D0;
        for (auto& term : terms) {
            term.electronFlux /= continuityScale;
            term.holeFlux /= continuityScale;
            term.electronFluxAbsSum /= continuityScale;
            term.holeFluxAbsSum /= continuityScale;
            term.electronRecombination /= continuityScale;
            term.holeRecombination /= continuityScale;
            term.electronImpact /= continuityScale;
            term.holeImpact /= continuityScale;
            term.impactElectronSource /= continuityScale;
            term.impactHoleSource /= continuityScale;
            term.impactCombinedSource /= continuityScale;
        }
    }

    if (!bcs.thermionic.empty()) {
        const Real surfaceScale = scaling_.enabled
            ? scaling_.unitSystem.velocityMPerSPerInternal()
                * scaling_.unitSystem.concentrationM3PerInternal()
                / scaling_.unitSystem.currentDensityAM2PerInternal()
                / (scaling_.C0 * scaling_.D0)
            : 1.0;
        for (const auto& [node, boundary] : bcs.thermionic) {
            const Real measure = boundary.boundaryMeasure * surfaceScale;
            terms[node].electronBoundary = boundary.electronVelocity
                * (n(node) - boundary.electronEquilibriumDensity) * measure;
            terms[node].holeBoundary = boundary.holeVelocity
                * (p(node) - boundary.holeEquilibriumDensity) * measure;
            terms[node].electronFluxAbsSum += std::abs(terms[node].electronBoundary);
            terms[node].holeFluxAbsSum += std::abs(terms[node].holeBoundary);
            hasElectronContribution[node] = true;
            hasHoleContribution[node] = true;
        }
    }

    for (Index i = 0; i < Nidx; ++i) {
        const int ii = static_cast<int>(i);
        terms[i].electronContinuityActive =
            hasElectronContribution[static_cast<std::size_t>(ii)];
        terms[i].holeContinuityActive =
            hasHoleContribution[static_cast<std::size_t>(ii)];
        if (!hasElectronContribution[static_cast<std::size_t>(ii)])
            terms[i].electronGauge = x(phinOffset() + ii)
                + electronQuasiFermiReferenceAt(i) / potentialScale;
        if (!hasHoleContribution[static_cast<std::size_t>(ii)])
            terms[i].holeGauge = x(phipOffset() + ii)
                + holeQuasiFermiReferenceAt(i) / potentialScale;
    }

    for (auto& term : terms) {
        term.electronResidual = term.electronFlux
            + term.electronRecombination
            + term.electronImpact
            + term.electronBoundary
            + term.electronGauge;
        term.holeResidual = term.holeFlux
            + term.holeRecombination
            + term.holeImpact
            + term.holeBoundary
            + term.holeGauge;
    }

    // The natural and prescribed-row views share transport, sources and
    // thermionic boundary fluxes. Only the final Dirichlet replacement differs.
    if (naturalTerms)
        *naturalTerms = terms;

    auto applyElectronBoundary = [&](Index node, Real value) {
        CoupledDDCarrierTermDiagnostic& term = terms[node];
        term.electronContinuityActive = false;
        term.electronFlux = 0.0;
        term.electronFluxAbsSum = 0.0;
        term.electronRecombination = 0.0;
        term.electronImpact = 0.0;
        term.impactElectronSource = 0.0;
        term.impactHoleSource = 0.0;
        term.impactCombinedSource = 0.0;
        term.electronGauge = 0.0;
        term.electronBoundary =
            x(phinOffset() + static_cast<int>(node))
            - (value - electronQuasiFermiReferenceAt(node) / potentialScale);
        term.electronResidual = term.electronBoundary;
    };
    auto applyHoleBoundary = [&](Index node, Real value) {
        CoupledDDCarrierTermDiagnostic& term = terms[node];
        term.holeContinuityActive = false;
        term.holeFlux = 0.0;
        term.holeFluxAbsSum = 0.0;
        term.holeRecombination = 0.0;
        term.holeImpact = 0.0;
        term.impactElectronSource = 0.0;
        term.impactHoleSource = 0.0;
        term.impactCombinedSource = 0.0;
        term.holeGauge = 0.0;
        term.holeBoundary =
            x(phipOffset() + static_cast<int>(node))
            - (value - holeQuasiFermiReferenceAt(node) / potentialScale);
        term.holeResidual = term.holeBoundary;
    };
    for (const auto& [node, value] : bcs.phin)
        applyElectronBoundary(node, value);
    for (const auto& [node, value] : bcs.phip)
        applyHoleBoundary(node, value);

    return terms;
}

std::vector<CoupledDDEdgeFluxDiagnostic>
CoupledDDAssembler::sgEdgeFluxDiagnostics(
    const VectorXd& state,
    const CoupledDDBoundaryConditions& bcs) const
{
    if(coupledStateRuntime())throw std::invalid_argument("BVMethods element transport requires carrier-term diagnostics; legacy SG-edge diagnostics are unqualified");
    if(auto runtime=splitRuntime()) {
        auto edges=runtime->edges(state);
        for(auto& d:edges) {
            const auto& a=mesh_.getNode(d.node0);const auto& b=mesh_.getNode(d.node1);
            d.x0=a.x;d.y0=a.y;d.x1=b.x;d.y1=b.y;
            d.netDopingAvg_m3=.5*(doping_.netDoping(d.node0)+doping_.netDoping(d.node1));
        }return edges;
    }
    (void)bcs;
    const VectorXd qf = usesLegacyPopulationState() ? legacyPopulationQfCoordinates(state) : VectorXd{};
    const VectorXd& x = usesLegacyPopulationState() ? qf : state;
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    if (x.size() != 3 * N)
        throw std::invalid_argument(
            "CoupledDDAssembler::sgEdgeFluxDiagnostics: vector size mismatch.");

    const TransportState fields(*this, state, x);
    const auto& n = fields.n;
    const auto& p = fields.p;
    const Real potentialScale = fields.potentialScale;
    const Real fieldFactor = fields.fieldFactor;
    const Real continuityScale =
        scaling_.enabled ? (scaling_.C0 * scaling_.D0) : 1.0;

    std::vector<CoupledDDEdgeFluxDiagnostic> edges;
    edges.reserve(static_cast<std::size_t>(mesh_.numEdges()));

    for (Index e = 0; e < mesh_.numEdges(); ++e) {
        const Edge& edge = mesh_.getEdge(e);
        const Real h = edge.length;
        if (h < 1.0e-30)
            continue;

        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Index idxI = static_cast<Index>(i);
        const Index idxJ = static_cast<Index>(j);
        const auto values = fields.edge(e);
        const auto [psi_i, psi_j] = values.psi;
        const auto [phin_i, phin_j] = values.phin;
        const auto [phip_i, phip_j] = values.phip;
        const auto [electronPsiRelative_i, electronPsiRelative_j] = values.electronRelative;
        const Real electronReference_i = electronQuasiFermiReferenceAt(edge.n0);
        const Real electronReference_j = electronQuasiFermiReferenceAt(edge.n1);
        const Real holeReference_i = holeQuasiFermiReferenceAt(edge.n0);
        const Real electricField = values.electricField;
        const Real electronMobilityField = values.electronDrive;
        constexpr auto probe = TransportState::MobilityEvaluation::Diagnostic;
        const Real mun = fields.mobility(e, CarrierType::Electron, values, probe);
        const Real mup = fields.mobility(e, CarrierType::Hole, values, probe);

        const ContinuityEdge transport{*this, edgeAssemblyKernels_[e], x, potentialScale, {psi_i, psi_j}};
        const SGPair electronRelative{electronPsiRelative_i, electronPsiRelative_j};
        const SGPair electronQf{phin_i, phin_j};
        const SGPair electrons{n(i), n(j)};
        const Real electronDrop = electronPsiRelative_j - electronPsiRelative_i;
        SGFermiState electronState{{0., 0.}, electrons, electronDrop};
        Real& electronDriftPotential = electronState.drift;
        Real electronGeneralizedEinsteinFactor = 1.0;
        if (usesFermiDirac_) {
            electronState = transport.fermiState(CarrierType::Electron,
                electronRelative, electronQf, electrons, electronDrop);
            electronGeneralizedEinsteinFactor = sgGeneralizedEinsteinFactor(
                electronState.einsteinDensity.left, electronState.einsteinDensity.right,
                electronState.eta.left, electronState.eta.right);
        } else if (bgnEnabled_) {
            electronDriftPotential += Vt_ * std::log(bands_.niElectron[idxI] / bands_.niElectron[idxJ]);
        }
        if (usesFermiDirac_ &&
            carrierStatistics_.effectiveSgFormulation() == FermiSgFormulation::EffectivePotential) {
            electronGeneralizedEinsteinFactor = 1.0;
            if (n(i) > 0.0 && n(j) > 0.0)
                electronDriftPotential =
                    Vt_ * (std::log(n(j)) - std::log(n(i))) + phin_j - phin_i;
        }
        const Real electronBernoulliArgument = electronDriftPotential /
            (Vt_ * electronGeneralizedEinsteinFactor);
        const Real electronQuasiFermiArgument = (phin_j - phin_i) /
            (Vt_ * electronGeneralizedEinsteinFactor);

        Real nFlux = 0.0;
        SgElectronVariableNiFluxDecomposition electronSgDecomposition;
        bool electronSgDecompositionAvailable = false;
        Real nFluxPerInternalCouple = 0.0;
        if (mun > 0.0) {
            const Real coef = mun * Vt_ * fieldFactor * couple_[e] / h;
            const auto electronFlux = [&](Real coefficient, ContinuityEdge::Evaluation mode) {
                return transport.flux(CarrierType::Electron, electronRelative, electronQf,
                    electrons, electronDrop, coefficient, mode, &electronState);
            };
            nFlux = electronFlux(coef, ContinuityEdge::Evaluation::Physical);
            if (!usesFermiDirac_ && !usesLegacyPopulationState()) {
                electronSgDecomposition =
                    sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
                        bands_.ni[idxI], bands_.ni[idxJ],
                        electronPsiRelative_i, electronPsiRelative_j,
                        phin_i, phin_j, Vt_, coef, bgnEnabled_);
                electronSgDecompositionAvailable = true;
            }
            nFluxPerInternalCouple = couple_[e] > 0.0 ? nFlux / couple_[e]
                : electronFlux(mun * Vt_ * fieldFactor / h, ContinuityEdge::Evaluation::UnitCouplingProbe);
        }
        Real pFlux = 0.0;
        Real pFluxPerInternalCouple = 0.0;
        if (mup > 0.0) {
            const Real coef = mup * Vt_ * fieldFactor * couple_[e] / h;
            const auto holeFlux = [&](Real coefficient, ContinuityEdge::Evaluation mode) {
                return transport.flux(CarrierType::Hole,
                    values.holeRelative, values.phip, {p(i), p(j)}, values.holeDrop, coefficient, mode);
            };
            pFlux = holeFlux(coef, ContinuityEdge::Evaluation::Physical);
            pFluxPerInternalCouple = couple_[e] > 0.0 ? pFlux / couple_[e]
                : holeFlux(mup * Vt_ * fieldFactor / h, ContinuityEdge::Evaluation::UnitCouplingProbe);
        }

        const Node& node0 = mesh_.getNode(edge.n0);
        const Node& node1 = mesh_.getNode(edge.n1);
        CoupledDDEdgeFluxDiagnostic record;
        record.edgeId = e;
        record.node0 = idxI;
        record.node1 = idxJ;
        record.x0 = node0.x;
        record.y0 = node0.y;
        record.x1 = node1.x;
        record.y1 = node1.y;
        record.length_m = h;
        record.couple_m = couple_[e];
        record.netDopingAvg_m3 =
            0.5 * (doping_.netDoping(idxI) + doping_.netDoping(idxJ));
        record.ni0_m3 = bands_.ni[idxI];
        record.ni1_m3 = bands_.ni[idxJ];
        record.electronDensity0_m3 = n(i);
        record.electronDensity1_m3 = n(j);
        record.holeDensity0_m3 = p(i);
        record.holeDensity1_m3 = p(j);
        record.psi0_V = psi_i;
        record.psi1_V = psi_j;
        record.phin0_V = phin_i + electronReference_i;
        record.phin1_V = phin_j + electronReference_i;
        record.phip0_V = phip_i + holeReference_i;
        record.phip1_V = phip_j + holeReference_i;
        record.electricField_V_m = electricField;
        record.electronMobilityDriveInternal = electronMobilityField;
        record.electronMobilityField_V_m = electronMobilityField;
        record.electronMobility_m2_V_s = mun;
        record.holeMobility_m2_V_s = mup;
        record.electronEta0 = electronState.eta.left;
        record.electronEta1 = electronState.eta.right;
        record.electronDriftPotential_V = electronDriftPotential;
        record.electronGeneralizedEinsteinFactor =
            electronGeneralizedEinsteinFactor;
        record.electronBernoulliArgument = electronBernoulliArgument;
        record.electronQuasiFermiArgument = electronQuasiFermiArgument;
        record.electronBernoulliPlus = bernoulli(electronBernoulliArgument);
        record.electronBernoulliMinus = bernoulli(-electronBernoulliArgument);
        record.electronFlux = nFlux / continuityScale;
        record.holeFlux = pFlux / continuityScale;
        record.electronFluxPerInternalCouple =
            nFluxPerInternalCouple / continuityScale;
        record.holeFluxPerInternalCouple =
            pFluxPerInternalCouple / continuityScale;
        const Real physicalLineFluxFactor = scaling_.enabled
            ? scaling_.currentDensityLineIntegralFactor
            : 1.0;
        record.electronParticleLineFlux_per_m_s =
            nFlux * physicalLineFluxFactor;
        record.holeParticleLineFlux_per_m_s =
            pFlux * physicalLineFluxFactor;
        record.electronSgBoltzmannDecompositionAvailable =
            electronSgDecompositionAvailable;
        if (electronSgDecompositionAvailable) {
            record.electronSgEta = electronSgDecomposition.eta;
            record.electronSgBernoulliMinusEta =
                electronSgDecomposition.bernoulliMinusEta;
            record.electronSgBernoulliEta =
                electronSgDecomposition.bernoulliEta;
            record.electronSgLeftTermInternal =
                electronSgDecomposition.leftTerm;
            record.electronSgRightTermInternal =
                electronSgDecomposition.rightTerm;
            record.electronSgSignedDifferenceInternal =
                electronSgDecomposition.signedDifference;
            record.electronSgReconstructedFluxScaled =
                electronSgDecomposition.reconstructedFlux / continuityScale;
            record.electronSgStableFluxScaled =
                electronSgDecomposition.stableFactorizedFlux / continuityScale;
            record.electronSgHighPrecisionReferenceFluxScaled =
                electronSgDecomposition.highPrecisionReferenceFlux /
                continuityScale;
            record.electronSgHighPrecisionReferenceTermScaleScaled =
                electronSgDecomposition.highPrecisionReferenceTermScale /
                continuityScale;
            record.electronSgLogLeftOverRight =
                electronSgDecomposition.logLeftOverRight;
            record.electronSgRightFactorFluxScaled =
                electronSgDecomposition.coef *
                electronSgDecomposition.rightTerm / continuityScale;
            record.electronSgPhin0Relative_V = phin_i;
            record.electronSgPhin1Relative_V = phin_j;
            record.electronQfReference0_V = electronReference_i;
            record.electronQfReference1_V = electronReference_j;
            record.electronSgCancellationCondition =
                electronSgDecomposition.cancellationCondition;
        }
        record.electronParticleLineFluxPerInternalCouple_per_m_s =
            nFluxPerInternalCouple * physicalLineFluxFactor;
        record.holeParticleLineFluxPerInternalCouple_per_m_s =
            pFluxPerInternalCouple * physicalLineFluxFactor;
        edges.push_back(record);
    }

    return edges;
}

std::vector<CoupledDDElectronTransportFactorDiagnostic>
CoupledDDAssembler::electronTransportFactorDiagnostics(
    const VectorXd& baseline,
    const VectorXd& replacement,
    const CoupledDDBoundaryConditions& bcs) const
{
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    if (baseline.size() != 3 * N || replacement.size() != 3 * N) {
        throw std::invalid_argument(
            "CoupledDDAssembler::electronTransportFactorDiagnostics: vector size mismatch.");
    }
    if (usesFermiDirac_) {
        throw std::invalid_argument(
            "CoupledDDAssembler::electronTransportFactorDiagnostics: "
            "M16 factorization currently requires Boltzmann statistics.");
    }

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled
        ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const Real continuityScale = scaling_.enabled
        ? scaling_.C0 * scaling_.D0 : 1.0;
    const VectorXd baselinePsi = baseline.segment(psiOffset(), N) * potentialScale;
    const VectorXd replacementPsi =
        replacement.segment(psiOffset(), N) * potentialScale;
    if (surfaceMobilityEnabled_) {
        detail::updateSurfaceMobilityCellGeometry(
            mobilityConfig_, mesh_, edgeCells_, baselinePsi,
            mobilityConfig_.surface.coordinateFieldFactor, &cellMaterials_);
    }
    const VectorXd baselineN = electronDensity(baseline);
    const VectorXd baselineP = holeDensity(baseline);
    const VectorXd replacementN = electronDensity(replacement);
    const VectorXd replacementP = holeDensity(replacement);

    auto physicalElectronQuasiFermi = [&](const VectorXd& packed) {
        VectorXd result = packed.segment(phinOffset(), N) * potentialScale;
        for (int i = 0; i < N; ++i) {
            result(i) = referencedValueRelativeTo(
                electronQuasiFermiReferenceAt(static_cast<Index>(i)),
                result(i), 0.0);
        }
        return result;
    };
    const VectorXd baselinePhin = physicalElectronQuasiFermi(baseline);
    const VectorXd replacementPhin = physicalElectronQuasiFermi(replacement);

    const auto baselineTerms =
        carrierContinuityEquationTermDiagnostics(baseline, bcs);
    const auto replacementTerms =
        carrierContinuityEquationTermDiagnostics(replacement, bcs);
    std::vector<CoupledDDElectronTransportFactorDiagnostic> rows;
    rows.reserve(static_cast<std::size_t>(16 * N));
    for (int mask = 0; mask < 16; ++mask) {
        if (mask == 0 || mask == 15) {
            const auto& endpoint = mask == 0 ? baselineTerms : replacementTerms;
            for (Index node = 0; node < Nidx; ++node)
                rows.push_back({mask, node, endpoint[node].electronFlux});
            continue;
        }

        const bool mobilityStateReplacement = (mask & 1) != 0;
        const bool mobilityDriveReplacement = (mask & 2) != 0;
        const bool bernoulliReplacement = (mask & 4) != 0;
        const bool populationReplacement = (mask & 8) != 0;
        const VectorXd& mobilityPsi = mobilityStateReplacement
            ? replacementPsi : baselinePsi;
        const VectorXd& mobilityN = mobilityStateReplacement
            ? replacementN : baselineN;
        const VectorXd& mobilityP = mobilityStateReplacement
            ? replacementP : baselineP;
        const VectorXd& bernoulliPsi = bernoulliReplacement
            ? replacementPsi : baselinePsi;
        const VectorXd& population = populationReplacement
            ? replacementN : baselineN;
        const VectorXd& mobilityPhin = mobilityDriveReplacement
            ? replacementPhin : baselinePhin;
        VectorXd nodeFlux = VectorXd::Zero(N);
        for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
            const Edge& edge = mesh_.getEdge(edgeId);
            const Real length = edge.length;
            if (length <= 1.0e-30)
                continue;
            const int i = static_cast<int>(edge.n0);
            const int j = static_cast<int>(edge.n1);
            const Real electricField =
                std::abs((mobilityPsi(j) - mobilityPsi(i)) / length) * fieldFactor;
            const Real mobilityField = qfMobilityEnabled_
                  ? std::abs((mobilityPhin(j) - mobilityPhin(i)) / length)
                        * fieldFactor
                  : electricField;
            const detail::EdgeMobilityCarrierState mobilityState{
                mobilityN(i), mobilityN(j), mobilityP(i), mobilityP(j), &mobilityN, &mobilityP, &mobilityPhin, nullptr};
            const Real mobility = detail::edgeMobility(
                edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, edgeId,
                CarrierType::Electron, mobilityField, &mobilityConfig_,
                &mobilityPsi, &mobilityState);
            if (!(mobility > 0.0))
                continue;
            const Real coefficient =
                mobility * Vt_ * fieldFactor * couple_[edgeId] / length;
            const Real transportPsi0 =
                electronTransportPotential(edge.n0, bernoulliPsi(i));
            const Real transportPsi1 =
                electronTransportPotential(edge.n1, bernoulliPsi(j));
            const Real flux = highPrecisionMixedElectronSgFlux(
                bands_.ni[edge.n0], bands_.ni[edge.n1], transportPsi0, transportPsi1,
                population(i), population(j), Vt_, coefficient, bgnEnabled_);
            nodeFlux(i) += flux;
            nodeFlux(j) -= flux;
        }
        nodeFlux /= continuityScale;
        for (const auto& [node, value] : bcs.phin) {
            (void)value;
            nodeFlux(static_cast<int>(node)) = 0.0;
        }
        for (Index node = 0; node < Nidx; ++node)
            rows.push_back({mask, node, nodeFlux(static_cast<int>(node))});
    }
    return rows;
}

CoupledDDElectronTransportSecantFactorEvaluation
CoupledDDAssembler::electronTransportSecantFactorDiagnostics(
    const VectorXd& baseline,
    const VectorXd& replacement,
    const CoupledDDBoundaryConditions& bcs) const
{
    const Index nodeCount = mesh_.numNodes();
    const int N = static_cast<int>(nodeCount);
    if (baseline.size() != 3 * N || replacement.size() != 3 * N) {
        throw std::invalid_argument(
            "CoupledDDAssembler::electronTransportSecantFactorDiagnostics: "
            "vector size mismatch.");
    }
    if (usesFermiDirac_) {
        throw std::invalid_argument(
            "CoupledDDAssembler::electronTransportSecantFactorDiagnostics: "
            "M17 factorization currently requires Boltzmann statistics.");
    }

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled
        ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const Real continuityScale = scaling_.enabled
        ? scaling_.C0 * scaling_.D0 : 1.0;
    const VectorXd baselinePsi = baseline.segment(psiOffset(), N) * potentialScale;
    const VectorXd replacementPsi =
        replacement.segment(psiOffset(), N) * potentialScale;
    if (surfaceMobilityEnabled_) {
        detail::updateSurfaceMobilityCellGeometry(
            mobilityConfig_, mesh_, edgeCells_, baselinePsi,
            mobilityConfig_.surface.coordinateFieldFactor, &cellMaterials_);
    }
    const VectorXd baselineN = electronDensity(baseline);
    const VectorXd baselineP = holeDensity(baseline);
    const VectorXd replacementN = electronDensity(replacement);
    const VectorXd replacementP = holeDensity(replacement);

    auto physicalElectronQuasiFermi = [&](const VectorXd& packed) {
        VectorXd result = packed.segment(phinOffset(), N) * potentialScale;
        for (int node = 0; node < N; ++node) {
            result(node) = referencedValueRelativeTo(
                electronQuasiFermiReferenceAt(static_cast<Index>(node)),
                result(node), 0.0);
        }
        return result;
    };
    const VectorXd baselinePhinIncrement =
        baseline.segment(phinOffset(), N) * potentialScale;
    const VectorXd replacementPhinIncrement =
        replacement.segment(phinOffset(), N) * potentialScale;
    const VectorXd baselinePhin = physicalElectronQuasiFermi(baseline);
    const VectorXd replacementPhin = physicalElectronQuasiFermi(replacement);

    struct EdgeFactors {
        Real mobility = 0.0;
        Real conductance = 0.0;
        Real logImbalance = 0.0;
        Real productionFlux = 0.0;
    };
    auto buildEdgeFactors = [&](Index edgeId,
                                const VectorXd& psi,
                                const VectorXd& phinIncrement,
                                const VectorXd& n,
                                const VectorXd& p) {
        const Edge& edge = mesh_.getEdge(edgeId);
        if (!(edge.length > 1.0e-30))
            return EdgeFactors{};
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real electricField =
            std::abs((psi(j) - psi(i)) / edge.length) * fieldFactor;
        const Real phin0 = phinIncrement(i);
        const Real electronReference0 =
            electronQuasiFermiReferenceAt(edge.n0);
        const Real electronReference1 =
            electronQuasiFermiReferenceAt(edge.n1);
        const Real phin1 = referencedValueRelativeTo(
            electronReference1, phinIncrement(j), electronReference0);
        const Real mobilityField = qfMobilityEnabled_
              ? std::abs((phin1 - phin0) / edge.length) * fieldFactor
              : electricField;
        VectorXd physicalPhin=phinIncrement;for(int k=0;k<N;++k)physicalPhin(k)+=electronQuasiFermiReferenceAt(k);
        const detail::EdgeMobilityCarrierState mobilityState{
            n(i), n(j), p(i), p(j), &n, &p, &physicalPhin, nullptr};
        const Real mobility = detail::edgeMobility(
            edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, edgeId,
            CarrierType::Electron, mobilityField, &mobilityConfig_, &psi,
            &mobilityState);
        const Real electronPsi0 =
            electronTransportPotential(edge.n0, psi(i)) - electronReference0;
        const Real electronPsi1 =
            electronTransportPotential(edge.n1, psi(j)) - electronReference0;
        const Real geometryFactor =
            fieldFactor * couple_[edgeId] / edge.length;
        const ElectronSgSecantFactors secant =
            highPrecisionElectronSgSecantFactors(
                bands_.ni[edge.n0], bands_.ni[edge.n1],
                electronPsi0, electronPsi1, phin0, phin1, Vt_,
                geometryFactor, bgnEnabled_);
        return EdgeFactors{
            mobility, secant.conductance, secant.logImbalance, 0.0};
    };

    std::vector<EdgeFactors> baselineEdges(mesh_.numEdges());
    std::vector<EdgeFactors> replacementEdges(mesh_.numEdges());
    for (Index edge = 0; edge < mesh_.numEdges(); ++edge) {
        baselineEdges[edge] = buildEdgeFactors(
            edge, baselinePsi, baselinePhinIncrement, baselineN, baselineP);
        replacementEdges[edge] = buildEdgeFactors(
            edge, replacementPsi, replacementPhinIncrement,
            replacementN, replacementP);
    }
    // Endpoint edge fluxes come from the production SG diagnostic itself.
    // Reusing that path preserves its local quasi-Fermi reference arithmetic
    // and makes edge-to-node endpoint closure authoritative.
    const auto baselineProductionEdges = sgEdgeFluxDiagnostics(baseline, bcs);
    const auto replacementProductionEdges =
        sgEdgeFluxDiagnostics(replacement, bcs);
    for (const auto& edge : baselineProductionEdges) {
        baselineEdges[edge.edgeId].productionFlux =
            edge.electronFlux * continuityScale;
    }
    for (const auto& edge : replacementProductionEdges) {
        replacementEdges[edge.edgeId].productionFlux =
            edge.electronFlux * continuityScale;
    }

    const auto baselineTerms =
        carrierContinuityEquationTermDiagnostics(baseline, bcs);
    const auto replacementTerms =
        carrierContinuityEquationTermDiagnostics(replacement, bcs);
    CoupledDDElectronTransportSecantFactorEvaluation evaluation;
    evaluation.nodes.reserve(static_cast<std::size_t>(8 * N));
    evaluation.edges.reserve(
        static_cast<std::size_t>(8 * mesh_.numEdges()));
    for (int mask = 0; mask < 8; ++mask) {
        VectorXd nodeFlux = VectorXd::Zero(N);
        for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
            const Edge& edge = mesh_.getEdge(edgeId);
            const EdgeFactors& mobilitySource = (mask & 1) != 0
                ? replacementEdges[edgeId] : baselineEdges[edgeId];
            const EdgeFactors& conductanceSource = (mask & 2) != 0
                ? replacementEdges[edgeId] : baselineEdges[edgeId];
            const EdgeFactors& imbalanceSource = (mask & 4) != 0
                ? replacementEdges[edgeId] : baselineEdges[edgeId];
            const Real flux = mask == 0
                ? baselineEdges[edgeId].productionFlux
                : mask == 7
                  ? replacementEdges[edgeId].productionFlux
                  : mobilitySource.mobility * conductanceSource.conductance
                        * imbalanceSource.logImbalance;
            nodeFlux(static_cast<int>(edge.n0)) += flux;
            nodeFlux(static_cast<int>(edge.n1)) -= flux;
            evaluation.edges.push_back({
                mask, edgeId, edge.n0, edge.n1, flux / continuityScale,
                bcs.phin.find(edge.n0) != bcs.phin.end(),
                bcs.phin.find(edge.n1) != bcs.phin.end(),
            });
        }
        nodeFlux /= continuityScale;
        for (const auto& [node, value] : bcs.phin) {
            (void)value;
            nodeFlux(static_cast<int>(node)) = 0.0;
        }
        if (mask == 0 || mask == 7) {
            const auto& endpoint = mask == 0 ? baselineTerms : replacementTerms;
            for (Index node = 0; node < nodeCount; ++node) {
                evaluation.nodes.push_back(
                    {mask, node, endpoint[node].electronFlux});
            }
        } else {
            for (Index node = 0; node < nodeCount; ++node) {
                evaluation.nodes.push_back(
                    {mask, node, nodeFlux(static_cast<int>(node))});
            }
        }
    }
    return evaluation;
}

std::vector<CoupledDDTransportEdgeJacobianDiagnostic>
CoupledDDAssembler::transportEdgeJacobianDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    Real physicalFiniteDifferenceStep_V) const
{
    if (mobilityConfig_.edgeAveraging == "element_box_phumob" ||
        usesMasettiElementHighField(mobilityConfig_))
        throw std::invalid_argument("Use the full Newton Jv probe for box mobility Jacobians with adjacent vertex columns.");
    const int N = static_cast<int>(mesh_.numNodes());
    if (x.size() != 3 * N)
        throw std::invalid_argument(
            "CoupledDDAssembler::transportEdgeJacobianDiagnostics: vector size mismatch.");
    if (!(physicalFiniteDifferenceStep_V > 0.0))
        throw std::invalid_argument(
            "CoupledDDAssembler::transportEdgeJacobianDiagnostics: finite-difference step must be positive.");

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled
        ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const Real continuityScale = scaling_.enabled
        ? scaling_.C0 * scaling_.D0 : 1.0;
    const Real derivativeScale = scaling_.enabled
        ? scaling_.V0 / continuityScale : 1.0;
    const VectorXd psi = x.segment(psiOffset(), N) * potentialScale;
    const VectorXd n = electronDensity(x);
    const VectorXd p = holeDensity(x);
    const bool qfMobility = qfMobilityEnabled_;

    auto isConstrained = [&](CarrierType carrier, Index node) {
        return carrier == CarrierType::Electron
            ? bcs.phin.find(node) != bcs.phin.end()
            : bcs.phip.find(node) != bcs.phip.end();
    };

    std::vector<CoupledDDTransportEdgeJacobianDiagnostic> records;
    records.reserve(static_cast<std::size_t>(mesh_.numEdges()) * 8);
    for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
        const Edge& edge = mesh_.getEdge(edgeId);
        const Real h = edge.length;
        if (h <= 1.0e-30 || couple_[edgeId] <= 0.0)
            continue;
        const Index nodes[2] = {edge.n0, edge.n1};
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real psi0 = psi(i);
        const Real psi1 = psi(j);
        const Real electricField = std::abs((psi1 - psi0) / h) * fieldFactor;

        for (const CarrierType carrier : {CarrierType::Electron, CarrierType::Hole}) {
            const bool electron = carrier == CarrierType::Electron;
            const int qfpOffset = electron ? phinOffset() : phipOffset();
            const Real qfpReference = electron
                ? electronQuasiFermiReferenceAt(edge.n0)
                : holeQuasiFermiReferenceAt(edge.n0);
            const Real qfpReference1 = electron
                ? electronQuasiFermiReferenceAt(edge.n1)
                : holeQuasiFermiReferenceAt(edge.n1);
            const Real qfp0 = x(qfpOffset + i) * potentialScale;
            const Real qfp1 = referencedValueRelativeTo(
                qfpReference1, x(qfpOffset + j) * potentialScale,
                qfpReference);
            const Real qfpField = std::abs((qfp1 - qfp0) / h) * fieldFactor;
            const Real drive = qfMobility ? qfpField : electricField;
            auto mobilityAt = [&](Real endpoint0, Real endpoint1) {
                const Real localQfpField =
                    std::abs((endpoint1 - endpoint0) / h) * fieldFactor;
                const Real localDrive = qfMobility ? localQfpField : electricField;
                VectorXd localN = n, localP = p;
                if (mobilityDependsOnCarrierDensity(mobilityConfig_)) {
                    for (int endpoint = 0; endpoint < 2; ++endpoint) {
                        const Index node = nodes[endpoint];
                        const Real qfp = qfpReference + (endpoint == 0 ? endpoint0 : endpoint1);
                        if (electron)
                            localN(node) = vela::electronDensity(bands_.niElectron[node], bands_.Nc[node],
                                psi(node), qfp, Vt_, carrierStatisticsModel_);
                        else
                            localP(node) = vela::holeDensity(bands_.niHole[node], bands_.Nv[node],
                                psi(node), qfp, Vt_, carrierStatisticsModel_);
                    }
                }
                const std::function<Real(Index)> cellDrive = [&](Index cellId) {
                    return detail::localHighFieldMagnitude(mesh_, mesh_.getCell(cellId),
                        [&](Index node) {
                            if (node == edge.n0)
                                return endpoint0;
                            if (node == edge.n1)
                                return endpoint1;
                            const Real reference = electron
                                ? electronQuasiFermiReferenceAt(node)
                                : holeQuasiFermiReferenceAt(node);
                            return referencedValueRelativeTo(reference,
                                x(qfpOffset + node) * potentialScale, qfpReference);
                        }, fieldFactor, mobilityConfig_.projectionFor(electron));
                };
                const detail::EdgeMobilityCarrierState populations{
                    localN(i), localN(j), localP(i), localP(j),
                    &localN, &localP, nullptr, nullptr, &cellDrive};
                return detail::edgeMobility(
                    edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, edgeId,
                    carrier, localDrive, &mobilityConfig_, &psi, &populations);
            };
            const Real mobility = mobilityAt(qfp0, qfp1);
            if (mobility <= 0.0)
                continue;
            auto fluxAt = [&](Real endpoint0, Real endpoint1, Real localMobility) {
                const Real coef =
                    localMobility * Vt_ * fieldFactor * couple_[edgeId] / h;
                const auto& ni = electron ? bands_.niElectron : bands_.niHole;
                return sgFlux(electron ? CarrierType::Electron : CarrierType::Hole).boltzmann(
                    {ni[edge.n0], ni[edge.n1]}, {psi0 - qfpReference, psi1 - qfpReference},
                    {endpoint0, endpoint1}, coef);
            };

            const Real coefficient =
                mobility * Vt_ * fieldFactor * couple_[edgeId] / h;
            const Real eta = electron
                ? (psi1 - psi0) / Vt_ + std::log((electron ? bands_.niElectron : bands_.niHole)[edge.n1] / (electron ? bands_.niElectron : bands_.niHole)[edge.n0])
                : (psi1 - psi0) / Vt_ + std::log((electron ? bands_.niElectron : bands_.niHole)[edge.n0] / (electron ? bands_.niElectron : bands_.niHole)[edge.n1]);
            const Real bPlus = bernoulli(eta);
            const Real bMinus = bernoulli(-eta);
            const Real density0 = electron
                ? (electron ? bands_.niElectron : bands_.niHole)[edge.n0] * limitedExp((psi0 - qfpReference - qfp0) / Vt_)
                : (electron ? bands_.niElectron : bands_.niHole)[edge.n0] * limitedExp((qfp0 - (psi0 - qfpReference)) / Vt_);
            const Real density1 = electron
                ? (electron ? bands_.niElectron : bands_.niHole)[edge.n1] * limitedExp((psi1 - qfpReference - qfp1) / Vt_)
                : (electron ? bands_.niElectron : bands_.niHole)[edge.n1] * limitedExp((qfp1 - (psi1 - qfpReference)) / Vt_);
            const Real flux = fluxAt(qfp0, qfp1, mobility);

            for (int columnEndpoint = 0; columnEndpoint < 2; ++columnEndpoint) {
                Real plus0 = qfp0;
                Real plus1 = qfp1;
                Real minus0 = qfp0;
                Real minus1 = qfp1;
                if (columnEndpoint == 0) {
                    plus0 += physicalFiniteDifferenceStep_V;
                    minus0 -= physicalFiniteDifferenceStep_V;
                } else {
                    plus1 += physicalFiniteDifferenceStep_V;
                    minus1 -= physicalFiniteDifferenceStep_V;
                }
                const Real mobilityPlus = mobilityAt(plus0, plus1);
                const Real mobilityMinus = mobilityAt(minus0, minus1);
                const Real liveDerivative =
                    (fluxAt(plus0, plus1, mobilityPlus)
                     - fluxAt(minus0, minus1, mobilityMinus))
                    / (2.0 * physicalFiniteDifferenceStep_V);
                const Real frozenDerivative =
                    (fluxAt(plus0, plus1, mobility)
                     - fluxAt(minus0, minus1, mobility))
                    / (2.0 * physicalFiniteDifferenceStep_V);
                const Real mobilityDerivative =
                    (mobilityPlus - mobilityMinus)
                    / (2.0 * physicalFiniteDifferenceStep_V);
                const Real drivePlus = qfMobility
                    ? std::abs((plus1 - plus0) / h) * fieldFactor : electricField;
                const Real driveMinus = qfMobility
                    ? std::abs((minus1 - minus0) / h) * fieldFactor : electricField;
                const Real driveDerivative =
                    (drivePlus - driveMinus)
                    / (2.0 * physicalFiniteDifferenceStep_V);
                const Real productionDerivative = electron
                    ? (columnEndpoint == 0
                        ? coefficient * bMinus * (-density0 / Vt_)
                        : coefficient * bPlus * (density1 / Vt_))
                    : (columnEndpoint == 0
                        ? coefficient * bPlus * (density0 / Vt_)
                        : coefficient * bMinus * (-density1 / Vt_));

                for (int rowEndpoint = 0; rowEndpoint < 2; ++rowEndpoint) {
                    const Real rowSign = rowEndpoint == 0 ? 1.0 : -1.0;
                    const bool rowConstrained = isConstrained(carrier, nodes[rowEndpoint]);
                    const bool columnConstrained =
                        isConstrained(carrier, nodes[columnEndpoint]);
                    CoupledDDTransportEdgeJacobianDiagnostic record;
                    record.edgeId = edgeId;
                    record.carrier = electron ? "electron" : "hole";
                    record.node0 = edge.n0;
                    record.node1 = edge.n1;
                    record.rowNode = nodes[rowEndpoint];
                    record.columnNode = nodes[columnEndpoint];
                    record.rowEndpoint = rowEndpoint;
                    record.columnEndpoint = columnEndpoint;
                    record.lengthInternal = h;
                    record.coupleInternal = couple_[edgeId];
                    record.qfpDriveInternal = drive;
                    record.dQfpDriveDColumnInternal = driveDerivative;
                    record.mobilityInternal = mobility;
                    record.dMobilityDColumnInternal = mobilityDerivative;
                    record.bernoulliNode0 = electron ? bMinus : bPlus;
                    record.bernoulliNode1 = electron ? bPlus : bMinus;
                    record.carrierDensityNode0Internal = density0;
                    record.carrierDensityNode1Internal = density1;
                    record.fluxPhysical = flux;
                    record.fluxScaled = flux / continuityScale;
                    record.rowSign = rowSign;
                    record.productionFrozenMobilityDerivativePhysical =
                        productionDerivative;
                    record.frozenMobilityFiniteDifferenceDerivativePhysical =
                        frozenDerivative;
                    record.liveMobilityFiniteDifferenceDerivativePhysical =
                        liveDerivative;
                    record.mobilityResponseDerivativePhysical =
                        flux / mobility * mobilityDerivative;
                    record.liveMinusFrozenFiniteDifferenceDerivativePhysical =
                        liveDerivative - frozenDerivative;
                    // The Bernoulli argument contains psi and effective-ni but
                    // no same-carrier QFP.  Its QFP-column derivative is exactly zero.
                    record.bernoulliQfpDerivativePhysical = 0.0;
                    record.carrierPopulationDerivativePhysical =
                        productionDerivative;
                    record.productionRowDerivativeScaled =
                        rowSign * productionDerivative * derivativeScale;
                    record.liveMobilityRowDerivativeScaled =
                        rowSign * liveDerivative * derivativeScale;
                    record.rowConstrained = rowConstrained;
                    record.columnConstrained = columnConstrained;
                    record.contactEliminatedProductionEdgeDerivative =
                        rowConstrained ? 0.0 : record.productionRowDerivativeScaled;
                    record.contactIdentityEntry =
                        rowConstrained && record.rowNode == record.columnNode ? 1.0 : 0.0;
                    records.push_back(std::move(record));
                }
            }
        }
    }
    return records;
}

} // namespace vela
