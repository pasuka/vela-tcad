#pragma once

#include "vela/core/PerformanceProfiler.h"
#include "vela/equation/CoupledDDAssembler.h"
#include <cstring>
#include <stdexcept>
#include "vela/core/experimental/CacheAudit.h"

namespace vela::detail {

// One Newton solve owns this cache, after configuring its assembler and
// boundary conditions. Changes to assembler references, quantum potential,
// mesh or models require clear() before the next evaluation.
// A new solve/quantum outer iteration creates a new cache. Observable and
// feedback-substituted diagnostics deliberately do not use this cache.
class ContinuityTermCache {
public:
    ContinuityTermCache(const CoupledDDAssembler& assembler,
                        const CoupledDDBoundaryConditions& boundaries,
                        bool shareNaturalTerms = false)
        : assembler_(assembler), boundaries_(boundaries), shareNaturalTerms_(shareNaturalTerms) {}

    // The returned reference is valid until the next evaluation or clear().
    const std::vector<CoupledDDCarrierTermDiagnostic>& evaluate(const VectorXd& state)
    {
        if (matches(state)) {
            experimental::CacheAuditScope::event("continuity.key.hit",1,&state,valid_);
            incrementPerformanceCounter("newton.continuity_terms_cache_hits");
            return terms_;
        }
        experimental::CacheAuditScope::event("continuity.key.miss",1,&state,valid_);
        incrementPerformanceCounter("newton.continuity_terms_cache_misses");
        // Invalidate before evaluating: an exception cannot leave a stale hit.
        valid_ = false;
        terms_ = assembler_.carrierContinuityEquationTermDiagnostics(
            state, boundaries_, shareNaturalTerms_ ? &naturalTerms_ : nullptr);
        if (shareNaturalTerms_)
            incrementPerformanceCounter("newton.continuity_shared_assemblies");
        state_ = state;
        valid_ = state.allFinite();
        return terms_;
    }

    const std::vector<CoupledDDCarrierTermDiagnostic>& evaluateNatural(const VectorXd& state)
    {
        if (!shareNaturalTerms_)
            throw std::logic_error("The continuity cache was created for constrained terms only");
        if (matches(state))
            incrementPerformanceCounter("newton.continuity_shared_natural_hits");
        evaluate(state);
        return naturalTerms_;
    }

    void clear() { experimental::CacheAuditScope::event("continuity.clear",1,nullptr,valid_); valid_ = false; }

private:
    bool matches(const VectorXd& state) const
    {
        return valid_ && state.size() == state_.size() &&
            std::memcmp(state.data(), state_.data(),
                        static_cast<std::size_t>(state.size()) * sizeof(Real)) == 0;
    }

    const CoupledDDAssembler& assembler_;
    const CoupledDDBoundaryConditions boundaries_;
    const bool shareNaturalTerms_;
    VectorXd state_;
    std::vector<CoupledDDCarrierTermDiagnostic> terms_, naturalTerms_;
    bool valid_ = false;
};

} // namespace vela::detail
