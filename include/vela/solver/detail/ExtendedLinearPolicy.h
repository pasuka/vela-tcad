#pragma once

#include "vela/solver/detail/ExtendedPanel.h"
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <string_view>

namespace vela::detail {

struct ExtendedLinearPolicy {
    bool panels = false;
    bool reuseEft = false;

    static ExtendedLinearPolicy forStage(bool publish, bool slotCandidate) {
#ifdef VELA_EXTENDED80_LINEAR
        if (publish) {
            const auto flag = [](const char* key) {
                const char* value = std::getenv(key);
                if (!value || std::string_view(value) == "1") return true;
                if (std::string_view(value) == "0") return false;
                throw std::invalid_argument(std::string(key) + " expects 0 or 1");
            };
            return {flag("VELA_EXTENDED80_PANELS"), flag("VELA_EXTENDED80_EFT_REUSE")};
        }
#else
        (void)publish;
#endif
        return {slotCandidate, slotCandidate};
    }
};

// One independent policy per runner stage. SparseLU runs synchronously on
// this thread. Ordinary Eigen products outside factorization stay untouched.
struct ExtendedLinearScope {
    inline static thread_local ExtendedLinearScope* current = nullptr;
    ExtendedLinearScope* const previous = current;
    const ExtendedLinearPolicy policy;
    panel::Counters panels;
    std::size_t eftEvaluations = 0;
    std::size_t eftReuses = 0;

    explicit ExtendedLinearScope(ExtendedLinearPolicy options) : policy(options) { current = this; }
    ~ExtendedLinearScope() { current = previous; }
    ExtendedLinearScope(const ExtendedLinearScope&) = delete;
    ExtendedLinearScope& operator=(const ExtendedLinearScope&) = delete;

    static panel::Counters* factorPanels() {
        return current && current->policy.panels ? &current->panels : nullptr;
    }
};

} // namespace vela::detail
