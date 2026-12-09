#pragma once

#include <array>
#include <cmath>

namespace vela::detail {

struct SgBandOffset {
    double conduction = 0.0;
    double narrowing = 0.0;
};

// Silicon has a constant un-narrowed gap. Keep the valence-band narrowing
// difference separate from the conduction-band difference to preserve rounding.
template<class Scalar>
Scalar sgSeparateBandArgument(const Scalar& potential0, const Scalar& potential1,
    const SgBandOffset& band0, const SgBandOffset& band1, bool electron)
{
    const Scalar conduction = (potential1 - potential0) +
        Scalar(band1.conduction - band0.conduction);
    return electron ? conduction :
        -(conduction - Scalar(band1.narrowing - band0.narrowing));
}


// Return B(a) and B(-a) from the same positive-argument evaluation.
template<class Scalar, class Exp>
std::array<Scalar, 2> sgBernoulliPair(const Scalar& argument, double value, Exp exp)
{
    const auto magnitude = value < 0. ? -argument : argument;
    Scalar positive;
    if (std::abs(value) > 10.) {
        const auto exponential = exp(-magnitude);
        positive = magnitude * exponential / (Scalar(1) - exponential);
    } else if (std::abs(value) > .5) {
        positive = Scalar(1) / ((exp(magnitude) - Scalar(1)) / magnitude);
    } else {
        Scalar term(1), sum(1);
        double derivative = -.5;
        for (int k = 0; k < 1000; ++k) {
            term = term * (magnitude / Scalar(k + 1));
            const auto next = sum + term / Scalar(k + 2);
            // Keep terms needed by the tangent even when the value has converged.
            const auto numeric = [](const Scalar& x) {
                if constexpr (requires { x.value; }) return x.value;
                else return x;
            };
            const double nextDerivative = derivative - numeric(term) / (k + 3);
            const bool converged = numeric(next) == numeric(sum) && nextDerivative == derivative;
            sum = next;
            derivative = nextDerivative;
            if (converged) break;
        }
        positive = Scalar(1) / sum;
    }
    const auto negative = positive + magnitude;
    if (value < 0.) return {negative, positive};
    return {positive, negative};
}

// B(-a)c0 - B(a)c1 for a carrier-oriented Bernoulli argument.
template<class Scalar>
Scalar sgWeightedPopulationDifference(const Scalar& coefficient,
    const Scalar& from, const Scalar& to,
    const Scalar& backwardWeight, const Scalar& forwardWeight)
{
    return coefficient * (from * backwardWeight - to * forwardWeight);
}

// Evaluate the left/right difference through expm1 when the caller has a
// resolved log ratio. Keeping the weighted right term explicit lets the
// assembler choose how to form it in its working units and precision.
template<class Scalar, class ExpMinusOne>
Scalar sgFactorizedPopulationDifference(const Scalar& weightedRight,
    const Scalar& logLeftOverRight, ExpMinusOne expMinusOne)
{
    return weightedRight * expMinusOne(logLeftOverRight);
}

// For a = log(c1/c0) + delta the two forms are algebraically identical.
// With a large drive they cannot nearly cancel and subtracting the products
// avoids expm1 overflow and preserves the smaller endpoint's tangent.
template<class Scalar, class Bernoulli, class ExpMinusOne>
Scalar sgBalancedEdgeFlux(const Scalar& coefficient,
    const Scalar& from, const Scalar& to, const Scalar& delta,
    double deltaValue, const Scalar& argument, Bernoulli bernoulli,
    ExpMinusOne expMinusOne)
{
    if (std::abs(deltaValue) > 50.0)
        return sgWeightedPopulationDifference(
            coefficient, from, to, bernoulli(-argument), bernoulli(argument));
    return sgFactorizedPopulationDifference(
        coefficient * to * bernoulli(argument), delta, expMinusOne);
}

} // namespace vela::detail
