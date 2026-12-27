#pragma once

#include <cstddef>
#include <cstring>
#include <type_traits>

namespace vela::detail::panel {

// The stage and the sequential SparseLU factorization share the calling thread.
// Never change Eigen's dispatch for a different simulation on another thread.
struct Counters {
    std::size_t tiles = 0;
    std::size_t packs = 0;
};

inline thread_local Counters* current = nullptr;

class Scope {
    Counters* previous_ = current;
public:
    Counters counts;
    explicit Scope(bool enable) { current = enable ? &counts : nullptr; }
    explicit Scope(Counters* counters) { current = counters; }
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;
    ~Scope() { current = previous_; }
};

#ifdef VELA_EXTENDED80_X87_PANELS
// Eigen packs each pair of rows in depth order, followed by an optional
// single row. Copy complete long double objects without converting them.
[[gnu::noinline]] inline void packLeft(long double* dst, const long double* src,
                                     std::ptrdiff_t stride, std::ptrdiff_t depth,
                                     std::ptrdiff_t rows) {
    std::ptrdiff_t i = 0;
    for (; i + 1 < rows; i += 2)
        for (std::ptrdiff_t k = 0; k < depth; ++k, dst += 2)
            std::memcpy(dst, src + i + k * stride, 2 * sizeof(long double));
    if (i < rows)
        for (std::ptrdiff_t k = 0; k < depth; ++k, ++dst)
            std::memcpy(dst, src + i + k * stride, sizeof(long double));
}

// Half of a 2x4 tile. Keep only four live accumulators on the x87 stack.
// The depth order and the point where alpha is applied must match Eigen.
[[gnu::noinline]] inline void halfTile(const long double* a, const long double* b,
                                     long double* c0, long double* c1,
                                     std::ptrdiff_t depth, long double alpha) {
    long double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    for (std::ptrdiff_t k = 0; k < depth; ++k) {
        const auto x0 = a[2*k], x1 = a[2*k+1], y0 = b[4*k], y1 = b[4*k+1];
        s0 += x0 * y0;
        s1 += x1 * y0;
        s2 += x0 * y1;
        s3 += x1 * y1;
    }
    c0[0] = s0 * alpha + c0[0];
    c0[1] = s1 * alpha + c0[1];
    c1[0] = s2 * alpha + c1[0];
    c1[1] = s3 * alpha + c1[1];
}
#endif

} // namespace vela::detail::panel
