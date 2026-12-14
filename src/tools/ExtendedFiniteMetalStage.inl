// The stage runner owns the metal mesh and its join to the existing device
// mesh. Voltages in this block are drop relative to the owning pad.
struct ExtendedFiniteMetalStage {
    vela::ExtendedMetalConductivity conduction;
    std::vector<vela::ExtendedMetalPotentialBinding> potentialBindings;
    std::vector<vela::Index> pads, drivenPads, drivenComponentNodes;
    std::vector<Eigen::Index> injectionNodeByDevice;
    std::vector<std::array<vela::Index, 2>> metalInterfaceEdges;
    nlohmann::json components;

    explicit ExtendedFiniteMetalStage(const nlohmann::json& layout, const vela::DeviceMesh& mesh,
                                      const std::string& drive, long double temperature)
        : conduction(readCoordinates(layout), readCells(layout)),
          injectionNodeByDevice(mesh.numNodes(), -1), components(layout.at("components"))
    {
        using namespace vela;
        if (layout.at("schema") != "vela.finite_metal_solver_layout.v1" ||
            parseArithmeticDecimal<long double>(layout.at("temperature_K").get<std::string>()) != temperature)
            throw std::invalid_argument("Invalid finite metal layout schema or temperature");
        for (const auto& pad : layout.at("pads")) {
            const auto node = pad.at("node").get<Index>();
            pads.push_back(node);
            if (pad.at("terminal") == drive)
                drivenPads.push_back(node);
        }
        for (const auto& branch : components) {
            if (branch.at("terminal") != drive)
                continue;
            const auto nodes = branch.at("nodes").get<std::vector<Index>>();
            drivenComponentNodes.insert(drivenComponentNodes.end(), nodes.begin(), nodes.end());
        }
        std::vector<std::optional<Index>> deviceNodeByMetal(conduction.jacobian().rows());
        for (const auto& point : layout.at("interface")) {
            const auto device = point.at("device_node").get<Index>();
            const auto metal = point.at("metal_node").get<Index>();
            potentialBindings.push_back({device, metal});
            deviceNodeByMetal.at(metal) = device;
            if (point.at("ohmic").get<bool>())
                injectionNodeByDevice.at(device) = static_cast<Eigen::Index>(metal);
        }
        // Edges present in both submeshes were internal in the original TDR.
        for (const auto& cell : layout.at("triangles")) {
            const auto nodes = cell.at("nodes").get<std::array<Index, 3>>();
            for (std::size_t k = 0; k < nodes.size(); ++k) {
                const auto a = deviceNodeByMetal.at(nodes[k]);
                const auto b = deviceNodeByMetal.at(nodes[(k + 1) % nodes.size()]);
                if (a && b)
                    metalInterfaceEdges.push_back({*a, *b});
            }
        }
    }

    bool hasDrivenPad() const { return !drivenPads.empty(); }

    bool hasDrivenOhmicInterface() const
    {
        std::vector<bool> driven(conduction.jacobian().rows());
        for (const auto node : drivenComponentNodes)
            driven.at(node) = true;
        return std::ranges::any_of(injectionNodeByDevice, [&](const auto node) {
            return node >= 0 && driven.at(node);
        });
    }

    vela::ExtendedSeriesResistorFrame assemble(
        const vela::ExtendedPopulationState& state, vela::ExtendedPopulationDeviceSystem device,
        const vela::ExtendedIalPopulationContinuity& transport, const vela::ExtendedContinuityTerms& terms,
        long double concentrationCoordinateScale) const
    {
        using namespace vela;
        const auto nodes = std::ssize(injectionNodeByDevice);
        const auto metal = conduction.jacobian().rows();
        const auto currentFactor = constants::arithmeticConstants<long double>().q * 1e-6L;
        std::vector<Eigen::Triplet<long double>> entries;
        const auto& jacobian = state.quantumPotential_V.size() ? terms.contactFluxJacobian : transport.jacobian;
        if (jacobian.rows() != 2 * nodes || jacobian.cols() != device.jacobian.cols())
            throw std::invalid_argument("Invalid finite metal contact flux derivative");
        for (Eigen::Index col = 0; col < jacobian.cols(); ++col) {
            const auto scale = currentFactor * (col >= nodes && col < 3 * nodes ? concentrationCoordinateScale : 1.L);
            for (ExtendedSparseMatrix::InnerIterator term(jacobian, col); term; ++term) {
                const auto i = term.row() % nodes;
                if (const auto row = injectionNodeByDevice[i]; row >= 0)
                    entries.emplace_back(row, col, (term.row() < nodes ? scale : -scale) * term.value());
            }
        }
        ExtendedSparseMatrix derivative(metal, device.jacobian.cols());
        derivative.setFromTriplets(entries.begin(), entries.end());
        return assembleExtendedMetalDevice(state, std::move(device), conduction, potentialBindings,
                                           pads, drivenPads, interfaceInjection(terms), derivative, drivenComponentNodes);
    }

    long double measure(const vela::ExtendedPopulationState& state,
                        const vela::ExtendedContinuityTerms& terms, nlohmann::json& branches) const
    {
        const auto injection = interfaceInjection(terms);
        const auto kcl = conduction.residual(state.metalFermiDrop_V, injection);
        branches = nlohmann::json::array();
        for (const auto& branch : components) {
            long double pad = 0, interface = 0, maxFreeKcl = 0, maxDrop = 0;
            for (const auto node : branch.at("nodes").get<std::vector<vela::Index>>()) {
                if (node >= static_cast<vela::Index>(injection.size()))
                    throw std::invalid_argument("Invalid finite metal branch vertex");
                if (std::ranges::find(pads, node) != pads.end())
                    pad += kcl[node];
                else
                    maxFreeKcl = std::max(maxFreeKcl, std::abs(kcl[node]));
                interface += injection[node];
                maxDrop = std::max(maxDrop, std::abs(state.metalFermiDrop_V[node]));
            }
            branches.push_back({{"id", branch.at("id")}, {"terminal", branch.at("terminal")},
                {"pad_current_A_per_um", pad}, {"interface_injection_A_per_um", interface},
                {"max_kcl_residual_A_per_um", maxFreeKcl}, {"max_drop_V", maxDrop}});
        }
        long double current = 0;
        for (const auto node : drivenPads)
            current += kcl[node];
        return current;
    }

private:
    vela::ExtendedVector interfaceInjection(const vela::ExtendedContinuityTerms& terms) const
    {
        const auto nodes = std::ssize(injectionNodeByDevice);
        const auto currentFactor = vela::constants::arithmeticConstants<long double>().q * 1e-6L;
        vela::ExtendedVector injection = vela::ExtendedVector::Zero(conduction.jacobian().rows());
        for (Eigen::Index i = 0; i < nodes; ++i) {
            if (const auto row = injectionNodeByDevice[i]; row >= 0)
                injection[row] += currentFactor * (terms.flux[i] - terms.flux[nodes + i]);
        }
        return injection;
    }

    static std::vector<std::array<long double, 2>> readCoordinates(const nlohmann::json& layout)
    {
        std::vector<std::array<long double, 2>> values;
        for (const auto& point : layout.at("coordinates_um")) {
            const auto xy = point.get<std::array<std::string, 2>>();
            values.push_back({vela::parseArithmeticDecimal<long double>(xy[0]),
                              vela::parseArithmeticDecimal<long double>(xy[1])});
        }
        return values;
    }

    static std::vector<vela::ExtendedMetalTriangle> readCells(const nlohmann::json& layout)
    {
        std::vector<vela::ExtendedMetalTriangle> values;
        for (const auto& cell : layout.at("triangles"))
            values.push_back({cell.at("nodes").get<std::array<vela::Index, 3>>(),
                              vela::parseArithmeticDecimal<long double>(cell.at("resistivity_ohm_cm").get<std::string>())});
        return values;
    }
};
