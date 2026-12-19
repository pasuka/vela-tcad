#pragma once

#include "vela/solver/ExtendedSparseLu.h"
#include <filesystem>
#include <string>

namespace vela {

// A diagnostic replay stops after the first successful solve of sufficient
// size. No Newton update is accepted and no convergence is implied.
class LinearSystemSample {
public:
    struct Complete {};
    // Hide internal precision conversions from the caller's sample.
    class Pause {
    public:
        Pause() noexcept : saved_(current_) { current_ = nullptr; }
        ~Pause() { current_ = saved_; }
        Pause(const Pause&) = delete;
        Pause& operator=(const Pause&) = delete;
    private:
        LinearSystemSample* saved_;
    };
    LinearSystemSample(std::filesystem::path output, Eigen::Index minRows);
    ~LinearSystemSample();
    LinearSystemSample(const LinearSystemSample&) = delete;
    LinearSystemSample& operator=(const LinearSystemSample&) = delete;
    static LinearSystemSample* matching(Eigen::Index rows) noexcept {
        return current_ && rows >= current_->minRows_ ? current_ : nullptr;
    }
    [[noreturn]] void record(const SparseMatrixd&, const VectorXd& rhs,
                            const VectorXd& direction, const std::string& backend) const;
    [[noreturn]] void record(const ExtendedSparseMatrix&, const ExtendedVector& rhs,
                            const ExtendedVector& direction) const;
private:
    inline static thread_local LinearSystemSample* current_ = nullptr;
    std::filesystem::path output_;
    Eigen::Index minRows_;
};
} // namespace vela
