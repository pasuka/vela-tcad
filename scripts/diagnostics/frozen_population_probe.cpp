// Diagnostic client of the same Newton operator used by the numerical runner.
// The seed supplies only omitted rows (contact carriers and insulator entries).
#define main embeddedExampleRunnerMain
#include "../../src/tools/vela_example_runner.cpp"
#undef main

int main(int argc, char** argv) try {
    using namespace vela;
    namespace fs = std::filesystem;
    if (argc != 7)
        throw std::invalid_argument("deck seed-state contact bias_V input.tsv output-directory");
    nlohmann::json deck;
    std::ifstream(argv[1]) >> deck;
    const double bias = std::stod(argv[4]);
    bool found = false;
    for (auto& c : deck.at("contacts")) {
        if (c.at("name") == argv[3]) {
            c["bias"] = bias;
            found = true;
        }
    }
    if (!found || !std::isfinite(bias))
        throw std::invalid_argument("unknown terminal or invalid bias");
    auto cfg = canonicalizeDeck(deck);
    auto problem = loadNewtonProblem(argv[1], cfg);
    if (problem.newton.stateVariables != "potential_density" ||
        problem.newton.primaryVariableCoordinates != "unit")
        throw std::invalid_argument("requires Unit population state");
    DDStateCliScope scope(problem, cfg, configDirectory(argv[1]));
    const int n = problem.mesh.numNodes();
    auto solver = makeNewtonSolver(problem);
    auto state = readDDSolutionState(argv[2], n, problem.newton.inputScaling);
    const auto units = problem.newton.inputScaling.unitSystem();
    std::ifstream input(argv[5]);
    std::vector<bool> seen(3*n);
    int block, node;
    double value;
    while (input >> block >> node >> value) {
        if (block < 0 || block > 2 || node < 0 || node >= n || seen[block*n+node] ||
            !std::isfinite(value) || (block && value <= 0.))
            throw std::invalid_argument("invalid or duplicate physical entry");
        seen[block*n+node] = true;
        if (block == 0) state.psi[node] = value;
        else (block == 1 ? state.n : state.p)[node] = units.m3ToInternalConcentration(value*1.e6);
    }
    if (!input.eof() || std::count(seen.begin(), seen.end(), true) < n)
        throw std::invalid_argument("invalid or incomplete state");
    auto system = solver.makeArclengthSystem(argv[3]);
    const auto x = solver.packArclengthState(state);
    if (!x.allFinite())
        throw std::invalid_argument("nonfinite packed state");
    const auto physical = solver.unpackArclengthState(x);
    const auto residual = system.residual(x, bias);
    const auto J = system.jacobian(x, bias);
    const fs::path out = argv[6];
    if (!fs::create_directories(out)) throw std::runtime_error("output exists");
    std::ofstream matrix(out/"matrix.csv"), rows(out/"rows.csv");
    matrix << std::setprecision(17) << "row,col,value\n";
    rows << std::setprecision(17) << "row,physical,unit,rhs\n";
    for (int i=0; i<3*n; ++i) {
        const double real = i<n ? physical.psi[i] :
            (i<2*n ? physical.n[i-n] : physical.p[i-2*n])*units.concentrationM3PerInternal()*1.e-6;
        rows << i << ',' << real << ',' << x[i] << ',' << -residual[i] << '\n';
    }
    for (int i=0; i<J.outerSize(); ++i)
        for (SparseMatrixd::InnerIterator e(J,i); e; ++e)
            if (e.value() != 0.)
                matrix << e.row() << ',' << e.col() << ',' << e.value() << '\n';
    if (!matrix.flush() || !rows.flush()) throw std::runtime_error("write failed");
    // A single inner voltage drives all contact rows. Report derivatives
    // before multiplying the terminal current by the series resistance.
    if (deck.at("sweep").contains("external_circuit")) {
        const Real scale = units.internalCurrentPerDeviceDepthToAPerUm(
            units.currentDensityAM2PerInternal()*units.lengthMPerInternal());
        const auto column = system.parameterDerivative(x, bias);
        for (bool well : {false, true}) {
            const auto current = well
                ? solver.makeDopingWellCurrent(argv[3], scale).functional
                : solver.makeArclengthContactCurrentFunctional(argv[3], scale);
            const auto terminal = current.linearize(x, bias);
            std::ofstream border(out/(well ? "well.csv" : "direct.csv"));
            border << std::setprecision(17) << "row,dF_dV,dI_dx_A_per_um\n";
            for (int i = 0; i < 3*n; ++i)
                border << i << ',' << column[i] << ',' << terminal.stateDerivative[i] << '\n';
            border << -1 << ',' << terminal.value << ',' << terminal.parameterDerivative << '\n';
            if (!border.flush()) throw std::runtime_error("terminal write failed");
        }
    }
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
