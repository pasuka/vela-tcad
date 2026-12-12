#pragma once

#include "vela/equation/CoupledDDAssembler.h"
#include "vela/discretization/SGEdgeFlux.h"
#include <algorithm>
#include <cmath>

namespace vela {

namespace detail {

inline Real referencedValueRelativeTo(
    Real reference_V,
    Real increment_V,
    Real anchorReference_V)
{
    return static_cast<Real>(
        (static_cast<vela::ArithmeticReal>(reference_V) -
         static_cast<vela::ArithmeticReal>(anchorReference_V)) +
        static_cast<vela::ArithmeticReal>(increment_V));
}

inline Real referencedDifference(
    Real reference0_V,
    Real increment0_V,
    Real reference1_V,
    Real increment1_V)
{
    return static_cast<Real>(
        (static_cast<vela::ArithmeticReal>(reference1_V) -
         static_cast<vela::ArithmeticReal>(reference0_V)) +
        (static_cast<vela::ArithmeticReal>(increment1_V) -
         static_cast<vela::ArithmeticReal>(increment0_V)));
}

inline void addCompensated(Real& sum, Real& compensation, Real value)
{
    const Real next = sum + value;
    compensation += std::abs(sum) >= std::abs(value)
        ? (sum - next) + value : (value - next) + sum;
    sum = next;
}

inline Real limitedExp(Real value)
{
    return std::exp(std::clamp(value, -500.0, 500.0));
}

inline Real applyFieldMobilityLimit(
    Real lowFieldMobility,
    Real electricField,
    const FieldMobilityParameters& params)
{
    if (lowFieldMobility <= 0.0)
        return 0.0;
    const Real field = std::abs(electricField);
    if (field <= 0.0)
        return lowFieldMobility;
    const Real ratio = lowFieldMobility * field / params.saturationVelocity;
    return lowFieldMobility /
        std::pow(1.0 + std::pow(ratio, params.beta), 1.0 / params.beta);
}

inline Real populationDensityEtaSlope(Real density, Real densityOfStates,
                                      CarrierStatisticsModel statistics)
{
    if (!usesFermiDirac(statistics))
        return density;
    const Real eta = inverseFermiDiracHalf(density / densityOfStates, statistics);
    return densityOfStates * fermiDiracHalfDerivative(eta, statistics);
}

} // namespace detail

// Layout is independent of whether avalanche is requested for a coupled
// equation or only for postprocessing.
struct CoupledDDAssembler::AvalancheFields {
    bool edgeCurrent, triangle, element, quasiFermi;
    std::vector<Real> electric, electronQf, holeQf;

    AvalancheFields(const CoupledDDAssembler& dd, bool enabled, const VectorXd& psi,
                    const VectorXd& phin, const VectorXd& phip, const VectorXd& n,
                    const VectorXd& p, Real fieldFactor, bool needElectric = false);

    const auto& electron() const { return electronQf.empty() ? electric : electronQf; }
    const auto& hole() const { return holeQf.empty() ? electric : holeQf; }
};

// One call owns its fields. Edge workers only read them after construction.
// Never share state between trial points or cache a substitution on the solver.
struct CoupledDDAssembler::TransportState {
    struct EdgeValues {
        SGPair psi, electronRelative, holeRelative, phin, phip;
        Real electronDrop, holeDrop;
        Real electricField, electronDrive, holeDrive;
    };

    const CoupledDDAssembler& dd;
    const Real potentialScale, fieldFactor;
    VectorXd n, p, psi, phinIncrement, phipIncrement, phin, phip;
    bool substitutedQf = false;
    std::vector<Real> electronCellFields, holeCellFields, contactFields;
    const std::function<Real(Index)> electronDrive, holeDrive;

    TransportState(const CoupledDDAssembler& dd, const VectorXd& state, const VectorXd& x,
                   const CoupledDDFeedbackStateSubstitution* substitution = nullptr);
    TransportState(const TransportState&) = delete;
    TransportState& operator=(const TransportState&) = delete;

    EdgeValues edge(Index id) const;
    enum class MobilityEvaluation { Assembly, Diagnostic };
    Real mobility(Index id, CarrierType carrier, const EdgeValues& edge,
                  MobilityEvaluation evaluation = MobilityEvaluation::Assembly) const;
    Real recombination(Index node) const;
    Real avalanche(Index node, const AvalancheFields& fields) const;
};

// Read-only adapter shared by residual assembly, term audits and SG edge
// diagnostics. Only the packed-potential branch reads the original state.
struct CoupledDDAssembler::ContinuityEdge {
    const CoupledDDAssembler& dd;
    const EdgeAssemblyKernel& edge;
    const VectorXd& x;
    Real potentialScale;
    SGPair psi;

    SGFermiState fermiState(CarrierType carrier, SGPair relative, SGPair qf,
                            SGPair density, Real drop) const
    {
        if (carrier == CarrierType::Hole)
            return {{(qf.left - relative.left) / dd.Vt_ + edge.holeLogNiNv0,
                     (qf.right - relative.right) / dd.Vt_ + edge.holeLogNiNv1},
                    density, drop + edge.holeDriftOffset};

        const SGPair eta{(relative.left - qf.left) / dd.Vt_ + edge.electronLogNiNc0,
                         (relative.right - qf.right) / dd.Vt_ + edge.electronLogNiNc1};
        return {eta, {scaledFermiDiracHalf(dd.bands_.Nc[edge.n0], eta.left, dd.carrierStatisticsModel_),
                      scaledFermiDiracHalf(dd.bands_.Nc[edge.n1], eta.right, dd.carrierStatisticsModel_)},
                drop + edge.electronDriftOffset};
    }

    enum class Evaluation { Physical, UnitCouplingProbe };

    Real flux(CarrierType carrier, SGPair relative, SGPair qf, SGPair density,
              Real drop, Real coefficient, Evaluation mode = Evaluation::Physical,
              const SGFermiState* diagnosticState = nullptr) const
    {
        const auto sg = dd.sgFlux(carrier);
        if (dd.usesFermiDirac_) {
            const auto state = diagnosticState ? *diagnosticState
                : fermiState(carrier, relative, qf, density, drop);
            return sg.fermi(density, state, qf, coefficient,
                            dd.carrierStatistics_.effectiveSgFormulation());
        }
        const Index i = edge.n0, j = edge.n1;
        const bool electron = carrier == CarrierType::Electron;
        const auto& intrinsic = electron ? dd.bands_.niElectron : dd.bands_.niHole;
        const SGPair ni{intrinsic[i], intrinsic[j]};
        if (dd.usesIalPopulationEdgeSg())
            return sg.packedPopulation(density, ni,
                {x(dd.psiOffset() + i), x(dd.psiOffset() + j)}, potentialScale, coefficient);

        // Preserve the historical zero-coupling probe: it applies the quantum
        // exclusion to both carriers and always uses VariableNi for QF edges.
        const bool probe = mode == Evaluation::UnitCouplingProbe;
        if (dd.impactIonizationConfig_.sgBandOffsets ||
            (dd.usesLegacyPopulationState() &&
             ((!electron && !probe) || !dd.electronQuantumPotentialConfig_.enabled)))
            return dd.legacyPopulationContinuityFlux(i, j, psi.left, psi.right,
                density.left, density.right, coefficient, electron);
        if (probe) {
            const auto variableNi = electron ? sgElectronContinuityFluxFromQuasiFermiVariableNi
                                             : sgHoleContinuityFluxFromQuasiFermiVariableNi;
            return variableNi(ni.left, ni.right, relative.left, relative.right,
                              qf.left, qf.right, dd.Vt_, coefficient, dd.bgnEnabled_);
        }
        return sg.boltzmann(ni, relative, qf, coefficient);
    }
};

} // namespace vela
