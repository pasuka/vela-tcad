#pragma once

#include "vela/equation/CoupledDDAssembler.h"
#include "vela/discretization/SGEdgeFlux.h"
#include "vela/equation/ElementQfTransport.h"
#include "vela/equation/TransportMobility.h"
#include <algorithm>
#include <cmath>

namespace vela {

namespace detail {

// Node rates still need an area. Box/edge sources already contain it.
// Apply this convention to both rates and directional derivatives.
struct ContinuityIntegration {
    Real factor, surface;

    explicit ContinuityIntegration(const DDScalingSpec& scaling)
        : factor(scaling.enabled ? scaling.unitSystem.continuitySourceIntegralFactor() : 1.0),
          surface(scaling.enabled ? scaling.unitSystem.velocityMPerSPerInternal()
              * scaling.unitSystem.concentrationM3PerInternal()
              / scaling.unitSystem.currentDensityAM2PerInternal() : 1.0) {}

    Real integrated(Real integral) const { return integral * factor; }
    Real nodal(Real rate, Real volume) const { return integrated(rate * volume); }
};

inline Real dopantIntegral(const PoissonNodeVolumes& volumes,
    const DopingModel& doping, Index node, Real area)
{
    return doping.hasDecimalNodeDoping()
        ? static_cast<Real>(-constants::arithmeticConstants<ArithmeticReal>().q *
                            doping.netDopingForAssembly(node) * volumes.dopant * area)
        : volumes.dopantCharge(doping.netDoping(node), area);
}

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
    struct PhuMobCells {
        std::array<std::vector<Real>, 2> values;
        std::array<detail::PhuMobNodeTable, 2> tangents;
        void prepare(const CoupledDDAssembler& dd, const VectorXd& n, const VectorXd& p,
                     const VectorXd& psi, const VectorXd& phin, const VectorXd& phip,
                     bool withDerivatives = false);
        bool ready() const { return !values[0].empty(); }
        Real edge(const CoupledDDAssembler& dd, Index id, CarrierType carrier) const;
    } phuMobCells;
    const std::function<Real(Index)> electronDrive, holeDrive;

    TransportState(const CoupledDDAssembler& dd, const VectorXd& state, const VectorXd& x,
                   const CoupledDDFeedbackStateSubstitution* substitution = nullptr);
    TransportState(const TransportState&) = delete;
    TransportState& operator=(const TransportState&) = delete;

    EdgeValues edge(Index id) const;
    bool usesElementCurrent() const {
        return dd.mobilityConfig_.carrierCurrentDiscretization == "element_qf_gradient";
    }
    template<class Emit>
    void emitEdgeFlux(Index id, const VectorXd& x, const EdgeValues& values,
                      const CoupledDDFeedbackStateSubstitution* frozen, Emit emit) const;
    template<class Emit>
    void emitElementFlux(Emit emit) const {
        for (Index id = 0; id < dd.mesh_.numCells(); ++id) {
            const Cell& cell = dd.mesh_.getCell(id);
            const auto& material = dd.cellMaterials_[id];
            if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3 ||
                !detail::isTransportMaterial(material))
                continue;
            const auto [current, mun, mup] = detail::evaluateElementQf(
                dd.mesh_, cell, material, *dd.mobility_, dd.mobilityConfig_,
                detail::elementMobilityDoping(dd.mesh_, id, dd.doping_, dd.mobilityConfig_),
                fieldFactor, psi, phin, phip, n, p);
            if (!current.valid)
                continue;
            for (std::size_t k = 0; k < 3; ++k) {
                const int node = static_cast<int>(cell.node_ids[k]);
                if (mun > 0.0) emit(node, true, current.electronResidual[k]);
                if (mup > 0.0) emit(node, false, current.holeResidual[k]);
            }
        }
    }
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

template<class Emit>
void CoupledDDAssembler::TransportState::emitEdgeFlux(
    Index id, const VectorXd& x, const EdgeValues& values,
    const CoupledDDFeedbackStateSubstitution* frozen, Emit emit) const
{
    const auto& edge = dd.mesh_.getEdge(id);
    const Index i = edge.n0, j = edge.n1;
    const ContinuityEdge transport{dd, dd.edgeAssemblyKernels_[id], x, potentialScale, values.psi};
    const Real mun = frozen ? frozen->electronEdgeMobility(id)
                            : mobility(id, CarrierType::Electron, values);
    if (mun > 0.0) {
        const Real coef = mun * dd.Vt_ * fieldFactor * dd.couple_[id] / edge.length;
        emit(true, transport.flux(CarrierType::Electron, values.electronRelative,
            values.phin, {n(i), n(j)}, values.electronDrop, coef));
    }
    const Real mup = frozen ? frozen->holeEdgeMobility(id)
                            : mobility(id, CarrierType::Hole, values);
    if (mup > 0.0) {
        const Real coef = mup * dd.Vt_ * fieldFactor * dd.couple_[id] / edge.length;
        emit(false, transport.flux(CarrierType::Hole, values.holeRelative,
            values.phip, {p(i), p(j)}, values.holeDrop, coef));
    }
}

} // namespace vela
