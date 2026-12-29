#pragma once

#include <cstddef>
#include <map>
#include <string>

namespace vela {

/// Completed LinearSolver dispatches or native extended-stage RHS solves
/// on the calling thread. Factorization and requested names do not count.
class LinearSolveTrace {
public:
    LinearSolveTrace() : previous_(active_) { active_ = this; }
    ~LinearSolveTrace() { active_ = previous_; }
    LinearSolveTrace(const LinearSolveTrace&) = delete;
    LinearSolveTrace& operator=(const LinearSolveTrace&) = delete;

    static LinearSolveTrace* active() noexcept { return active_; }
    std::map<std::string, std::size_t> completed;
    // Local MKL limit used for successful phase 33 calls, not measured CPU use.
    std::map<std::string, std::size_t> pardisoThreadLimits;

private:
    inline static thread_local LinearSolveTrace* active_ = nullptr;
    LinearSolveTrace* previous_;
};

} // namespace vela
