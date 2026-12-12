#pragma once

#include "vela/equation/CoupledDDAssembler.h"
#include "vela/discretization/SGEdgeFlux.h"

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

} // namespace vela
