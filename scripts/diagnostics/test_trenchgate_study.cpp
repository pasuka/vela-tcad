// Build in the disposable tree with prepare_trenchgate_study.py.
#include "vela/equation/DerivativeStudy.h"
#include "vela/simulation/CoupledLoadLine.h"
#include <catch2/catch_test_macros.hpp>
#include <vector>

TEST_CASE("A protected density write affects only the following live linearization") {
    using namespace vela;
    using namespace vela::study;
    REQUIRE_FALSE(active);
    REQUIRE(duration == 1);
    std::vector<CoupledLoadLineResult::IterationTrace> trace(1);
    {
        Step step(trace);
        CHECK_FALSE(active);
    }
    SECTION("electrons") { trace.back().protectedElectrons = 2; }
    SECTION("holes") { trace.back().protectedHoles = 1; }
    trace.emplace_back();
    {
        Step rejected(trace);
        CHECK_FALSE(active);
    }
    trace.front().acceptedAlpha = 0.5;
    {
        Step accepted(trace);
        CHECK(active == (mode != 0));
        CHECK(high() == (mode == 1 || mode == 4));
        CHECK(mobility() == (mode == 2 || mode == 5 || mode == 6));
        CHECK(generation() == (mode == 3 || mode == 4 || mode == 5));
        CHECK(alpha() == (mode == 6));
    }
    CHECK_FALSE(active);
    trace.back().acceptedAlpha = 1.;
    trace.emplace_back();
    Step recovered(trace);
    CHECK_FALSE(active);
}
