#include "NewtonInternal.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/numerics/SplitContactVoltage.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/physics/CarrierStatistics.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vela {

namespace newton_detail {

VectorXd packReferencedSolution(
    CoupledDDAssembler& assembler,
    const DDSolution& state,
    const CoupledDDBoundaryConditions& bcs,
    bool checkConsistency)
{
    (void)bcs;
    if(assembler.usesPopulationState()) {
        if(state.packedLow.size())throw std::invalid_argument("population state cannot import split packed coordinates");
        const double scale=assembler.usesScaledState()?assembler.potentialScale():1.;
        CoupledDDState normalized;
        normalized.psi=state.normalizedPopulationPotential(scale);
        normalized.n=state.n;normalized.p=state.p;
        return assembler.pack(normalized);
    }
    if(state.packedLow.size()!=0) {
        if(!state.hasConsistentSplitPackedState())
            throw std::invalid_argument("Split checkpoint field mismatch");
        // Read-only packing must use the checkpoint's coordinate frame. A
        // terminal-nearest frame selected from its final physical fields can
        // differ from the one fixed at the beginning of the Newton solve.
        // Continuation rebasing remains explicit in restoreForContinuation().
        bool matchingFrame=true;
        for(Index i=0;i<assembler.numNodes();++i)
            matchingFrame=matchingFrame &&
                assembler.electronQuasiFermiReferenceAt(i)==state.electronQuasiFermiReferenceAt(i) &&
                assembler.holeQuasiFermiReferenceAt(i)==state.holeQuasiFermiReferenceAt(i);
        if(!matchingFrame)
            assembler.setQuasiFermiReferenceFields(state.electronQfReference,state.holeQfReference);
        auto runtime=assembler.splitRuntime();
        if(!runtime)throw std::invalid_argument("Split checkpoint requires split_dd_state");
        return runtime->restore(state);
    }
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    VectorXd packed = assembler.pack({
        state.psi / potentialScale,
        state.phin / potentialScale,
        state.phip / potentialScale});
    const int N = static_cast<int>(assembler.numNodes());
    // Subtract physical references before nondimensionalizing even for
    // six-column external states; scaled subtraction loses tiny QF drops.
    for (int i = 0; i < N; ++i) {
        packed(N + i) = static_cast<Real>((static_cast<vela::ArithmeticReal>(state.phin(i)) -
            assembler.electronQuasiFermiReferenceAt(static_cast<Index>(i))) / potentialScale);
        packed(2 * N + i) = static_cast<Real>((static_cast<vela::ArithmeticReal>(state.phip(i)) -
            assembler.holeQuasiFermiReferenceAt(static_cast<Index>(i))) / potentialScale);
    }
    const auto consistentCoordinate = [](Real physical, Real reconstructed) {
        const Real tolerance =
            32.0 * std::numeric_limits<Real>::epsilon() *
            std::max({Real{1.0}, std::abs(physical), std::abs(reconstructed)});
        return std::abs(physical - reconstructed) <= tolerance;
    };
    if (state.hasReferencedElectronQuasiFermi()) {
        for (int i = 0; i < N; ++i) {
            // Match ordinary Newton restart semantics: an intentional edit
            // of the absolute field takes precedence over stale coordinates.
            if (checkConsistency && !consistentCoordinate(
                    state.phin(i), state.electronQuasiFermiAt(i)))
                continue;
            // Cancel matching references before adding the tiny coordinate.
            // Even vela::ArithmeticReal can lose it if added to the bias first.
            const vela::ArithmeticReal increment =
                (static_cast<vela::ArithmeticReal>(
                     state.electronQuasiFermiReferenceAt(i)) -
                 static_cast<vela::ArithmeticReal>(
                     assembler.electronQuasiFermiReferenceAt(
                         static_cast<Index>(i)))) +
                static_cast<vela::ArithmeticReal>(state.phinIncrement(i));
            packed(N + i) = static_cast<Real>(
                increment / static_cast<vela::ArithmeticReal>(potentialScale));
        }
    }
    if (state.hasReferencedHoleQuasiFermi()) {
        for (int i = 0; i < N; ++i) {
            if (checkConsistency && !consistentCoordinate(
                    state.phip(i), state.holeQuasiFermiAt(i)))
                continue;
            const vela::ArithmeticReal increment =
                (static_cast<vela::ArithmeticReal>(
                     state.holeQuasiFermiReferenceAt(i)) -
                 static_cast<vela::ArithmeticReal>(
                     assembler.holeQuasiFermiReferenceAt(
                         static_cast<Index>(i)))) +
                static_cast<vela::ArithmeticReal>(state.phipIncrement(i));
            packed(2 * N + i) = static_cast<Real>(
                increment / static_cast<vela::ArithmeticReal>(potentialScale));
        }
    }
    if(state.hasConsistentPackedState() && state.packedPotentialScale_V==potentialScale) {
        packed.head(N)=state.packedState.head(N);
        for(int i=0;i<N;++i) {
            if(state.electronQuasiFermiReferenceAt(i)==assembler.electronQuasiFermiReferenceAt(i))
                packed(N+i)=state.packedState(N+i);
            if(state.holeQuasiFermiReferenceAt(i)==assembler.holeQuasiFermiReferenceAt(i))
                packed(2*N+i)=state.packedState(2*N+i);
        }
    }
    return packed;
}

void restoreElectronQuantumPotential(
    CoupledDDAssembler& assembler,
    const DDSolution& state)
{
    if (state.electronQuantumPotential.size() ==
        static_cast<int>(assembler.numNodes())) {
        assembler.setElectronQuantumPotential(state.electronQuantumPotential);
    }
}

} // namespace newton_detail

} // namespace vela
