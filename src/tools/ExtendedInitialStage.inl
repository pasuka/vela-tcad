// Included after the normal dc_sweep problem loaders.
bool isExtendedSlotStage(const nlohmann::json& deck)
{
    if (!deck.contains("solver") || !deck.contains("sweep"))
        return false;
    const auto& solver = deck.at("solver");
    const auto& sweep = deck.at("sweep");
    const auto profile = solver.value("extended80_stage_profile", "");
    const auto statistics = solver.value("carrier_statistics", nlohmann::json::object()).value("model", "");
    const auto mobility = solver.value("mobility", nlohmann::json::object()).value("model", "");
    const bool sti = profile == extendedStiBvProfile;
    const bool trench = isExtendedTrenchProfile(profile);
    const bool stiIal = sti && mobility == "ialmob";
    const bool phumob = trench || (sti && !stiIal) || profile == extendedSlotPhuMobProfile;
    const bool supportedStatistics = statistics == ((sti || trench) ? "boltzmann" : "fermi_dirac_joyce_dixon");
    const auto recovery = solver.value("population_derivative_recovery", "full");
    const bool supportsRecovery = trench || profile == extendedSlotStageProfile ||
        ((stiIal) && deck.contains("finite_metal_layout_file") && sweep.contains("external_circuit"));
    return deck.value("simulation_type", "") == "dc_sweep"
        && solver.value("arithmetic_precision", "") == "extended80"
        && solver.value("state_variables", "") == "potential_density"
        && solver.value("coupled_operator", "") == "legacy"
        && solver.value("primary_variable_coordinates", "") == ((sti || trench) ? "unit" : "physical")
        && solver.value("population_stopping_rule", "") == "native_approx"
        && (recovery == "full" || (supportsRecovery && recovery == "after_protection"
            && solver.value("population_update", nlohmann::json::object()).value("protection", "") == "local_nonpositive"))
        && solver.value("population_writeback", "independent") == "independent"
        && (phumob ? supportedStatistics && mobility == "phumob_field_lombardi"
                   : statistics == "boltzmann" && mobility == "ialmob")
        && deck.contains("decimal_stage_controls") && sweep.value("mode", "") == "iv"
        && !sweep.contains("voltage_to_current")
        && (!sweep.contains("continuation") || sti || phumob || profile == extendedSlotFixedBiasProfile)
        && !sweep.contains("boundary_control");
}

std::string extendedStageDecimal(long double value)
{
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text << std::setprecision(std::numeric_limits<long double>::max_digits10) << value;
    return text.str();
}

std::string extendedStageFileHash(const std::filesystem::path& path)
{
    std::ifstream stream(path, std::ios::binary);
    if (!stream)
        throw std::runtime_error("Cannot hash extended stage file: " + path.string());
    return vela::stateSha256(std::string(std::istreambuf_iterator<char>(stream), {}));
}

nlohmann::json runExtendedSlotStage(const std::string& configFile, const nlohmann::json& deck, bool publish)
{
    using namespace vela;
    if constexpr (compiledArithmeticPrecision != ArithmeticPrecision::Extended80)
        throw std::invalid_argument("SLOT stage requires the 80-bit runner");
    using WideJson = nlohmann::basic_json<std::map, std::vector, std::string, bool,
                                         std::int64_t, std::uint64_t, long double>;
    std::ifstream raw(configFile);
    if (!raw)
        throw std::invalid_argument("Cannot open the SLOT stage configuration");
    const auto wideDeck = WideJson::parse(raw);
    const auto& rawInput = wideDeck.at("solver");
    const auto& input = deck.at("solver");
    const auto& sweep = deck.at("sweep");
    if (sweep.contains("voltage_goals") || sweep.contains("frozen_supply_voltage_V") ||
        (sweep.contains("breakdown") && sweep.at("breakdown").contains("voltage_contact")))
        throw std::invalid_argument("Extended80 stage does not support simultaneous goals or voltage stop/replay controls.");
    if (!isExtendedSlotStage(deck))
        throw std::invalid_argument("Unsupported extended80 SLOT stage profile");
    const auto mode = input.at("method").get<std::string>();
    const bool coldStage = mode == "newton" && sweep.contains("initialization");
    const bool loadOnly = mode == "frozen_state";
    const bool circuitStage = mode == "newton" && sweep.contains("external_circuit");
    const auto profile = input.value("extended80_stage_profile", "");
    const bool sti = profile == extendedStiBvProfile;
    const bool trench = isExtendedTrenchProfile(profile);
    const bool stiIal = sti && input.value("mobility", nlohmann::json::object()).value("model", "") == "ialmob";
    const bool phumob = trench || (sti && !stiIal) || profile == extendedSlotPhuMobProfile;
    const bool fixedProfile = sti || phumob || profile == extendedSlotFixedBiasProfile;
    const bool fixedSweep = fixedProfile && mode == "newton" && !coldStage && !circuitStage;
    bool slotCandidate = false;
#ifdef VELA_SLOT_BVDS_P0
    if (publish && circuitStage && profile == extendedSlotStageProfile) {
        const char* value = std::getenv("VELA_SLOT_BVDS_P0");
        if (value && std::string_view(value) != "0" && std::string_view(value) != "1")
            throw std::invalid_argument("VELA_SLOT_BVDS_P0 expects 0 or 1");
        slotCandidate = !value || std::string_view(value) == "1";
    }
#endif
    detail::ExtendedLinearScope linearScope(detail::ExtendedLinearPolicy::forStage(publish, slotCandidate));
    std::size_t ialAssemblyThreads = 1;
    const char* assembly = std::getenv("VELA_EXTENDED_IAL_ASSEMBLY");
    const std::string_view policy = assembly ? assembly : (slotCandidate ? "buffered" : "serial");
    if (policy != "serial") {
        if (policy != "buffered" || phumob)
            throw std::invalid_argument("VELA_EXTENDED_IAL_ASSEMBLY=buffered requires the extended80 IALMob profile");
        const char* threads = std::getenv("VELA_JACOBIAN_ASSEMBLY_THREADS");
        const auto budget = detail::availableAssemblyPhysicalCores();
        ialAssemblyThreads = detail::selectAssemblyThreads(threads ? threads : "auto", budget);
        if (slotCandidate && (!threads || std::string_view(threads) == "auto" || !*threads))
            ialAssemblyThreads = std::min<std::size_t>(4, ialAssemblyThreads);
        observePerformanceValue("slot.extended.ial_physical_cores", static_cast<double>(budget));
    }
    observePerformanceValue("slot.extended.ial_requested_threads", static_cast<double>(ialAssemblyThreads));
    if (publish) {
        const char* backend = std::getenv("VELA_LINEAR_SOLVER");
        if (backend && *backend && std::string_view(backend) != "sparse_lu")
            throw std::invalid_argument("Extended SLOT stage requires the long-double SparseLU backend");
        if (input.value("compensated_population_state", false) ||
            input.value("population_sg_current", "quasi_fermi") != "quasi_fermi" ||
            input.value("population_sg_bootstrap_linearization", "unchanged") != "unchanged")
            throw std::invalid_argument("Unsupported extended SLOT population settings");
    }
    const auto start = stageControl(deck, "sweep", "start", sweep.at("start").get<double>());
    const auto stop = stageControl(deck, "sweep", "stop", sweep.at("stop").get<double>());
    if (coldStage ? (start != 0 || stop != 0 || sweep.contains("initial_state_file") ||
                     sweep.contains("external_circuit") ||
                     sweep.at("initialization").at("mode") != "poisson_block")
                  : (!publish || !sweep.contains("initial_state_file") || !(loadOnly || circuitStage || fixedSweep) ||
                     (loadOnly && (start != stop || sweep.contains("external_circuit")))))
        throw std::invalid_argument("Invalid extended80 SLOT stage ordering or starting state");
    if (fixedProfile && circuitStage && !stiIal && !trench)
        throw std::invalid_argument("Extended SLOT fixed-bias profile requires prescribed contacts");

    if (trench && ((!coldStage && !circuitStage) || deck.contains("finite_metal_layout_file") ||
            input.contains("population_rhs_convergence") ||
            (circuitStage && sweep.at("external_circuit").value("coupled_current", "") != "direct") ||
            sweep.value("contact", "") != "drain"))
        throw std::invalid_argument("TrenchGate BV requires equilibrium or a directly coupled drain sweep");
    const auto directory = configDirectory(configFile);
    const auto inputHashes = stateInputProvenance(deck, directory);
    const auto deckHash = extendedStageFileHash(configFile);
    std::vector<long double> externalCouples;
    const bool recoverAfterProtection = input.value("population_derivative_recovery", "full") == "after_protection";
    auto problem = [&] {
        if (!recoverAfterProtection)
            return loadNewtonProblem(configFile, deck, &externalCouples);
        // The generic legacy loader only validates its own derivative policy.
        auto physicsDeck = deck;
        physicsDeck["solver"]["population_derivative_recovery"] = "full";
        return loadNewtonProblem(configFile, physicsDeck, &externalCouples);
    }();
    auto& config = problem.newton;
    const auto& impact = config.impactIonization;
    // The generic loader leaves Okuto assembly to this stage, while still
    // resolving the contact-field selection from Math.
    const bool avalancheUsesContactElectricField = impact.useElectricFieldAtGradQfContacts(!sti);
    const bool phumobAvalanche = phumob && (impact.model == "van_overstraeten");
    const auto& scaling = config.inputScaling;
    const auto& refs = config.unitScalingRefs;
    if (!scaling.isUnitScaling() || !refs.decimalTemperature_K ||
        !deck.contains("decimal_stage_controls") || !problem.fixedCharges.empty() ||
        !problem.sheetCharges.empty() || !parseBoundarySegmentSpecs(deck).empty() ||
        config.mobility.model != (phumob ? "phumob_field_lombardi" : "ialmob") ||
        config.mobility.usesInterfaceHfsInterpolation() != (sti && phumob) ||
        (phumob && (impact.sourceVolumePolicy == "clipped_element_voronoi") != (sti)) ||
        (phumob ? !phumobAvalanche && impact.model != "none"
                : impact.model != (fixedProfile && !stiIal ? "none" : "van_overstraeten")) ||
        config.electronQuantumPotential.enabled || config.splitDDState ||
        config.recombinationVolumePolicy != ((sti || profile == extendedTrenchBvProfile) ? "legacy_node" : "material_local_box") ||
        (!sti && (config.carrierRowConvergence.mode == "enforce" ||
                  config.globalContinuityClosure.mode == "enforce")) ||
        config.contactMajorityQfBranchDropLimit_V > 0)
        throw std::invalid_argument("Unsupported physics or acceptance options in extended80 initial stage");
    const auto temperature = refs.decimalTemperature_K->kelvin;
    const auto vt = arithmeticThermalVoltageForInputs(config.temperature_K, refs);
    const auto& units = scaling.unitSystem();
    constexpr long double length = 1e-6L;
    constexpr long double unitConcentration_m3 = 1e6L;
    auto contacts = parseContactBoundarySpecs(deck);
    const auto materialPath = resolvePath(directory, deck.at("materials_file").get<std::string>());
    std::vector<ExtendedMetalBoundary> blockingMetal;
    if (sti || trench) {
        std::ifstream inputMaterials(materialPath);
        const auto materials = nlohmann::json::parse(inputMaterials);
        const auto& entries = materials.at("materials");
        const auto silicon = std::ranges::find_if(entries, [](const auto& entry) { return entry.at("name") == "Si"; });
        if (silicon == entries.end())
            throw std::invalid_argument("STI extended80 requires decimal Si material");
        const auto reference = evaluateSemiconductorArithmetic(silicon->at("decimal_semiconductor"), temperature)
            .referencePotential_V;
        const auto& work = deck.at("decimal_stage_controls").at(
            trench ? "metal_work_function_offsets_eV" : "metal_work_functions_eV");
        for (const auto& entry : deck.at("contacts")) {
            if (!entry.contains("bias_from"))
                continue;
            const auto name = entry.at("name").get<std::string>();
            const auto terminal = entry.at("bias_from").get<std::string>();
            const auto contact = std::ranges::find(contacts, name, &ContactBoundarySpec::name);
            const auto owner = std::ranges::find(contacts, terminal, &ContactBoundarySpec::name);
            const auto absoluteWork = parseArithmeticDecimal(work.at(name).get<std::string>());
            const auto offset = trench ? absoluteWork : absoluteWork - reference;
            if (contact == contacts.end() || contact->type != ContactType::MetalGate ||
                owner == contacts.end() || owner->type != ContactType::Ohmic ||
                !contact->workFunction_eV || (!trench && !(absoluteWork > 0)) ||
                std::abs(offset - *contact->workFunction_eV) > 1e-13L)
                throw std::invalid_argument("Invalid STI decimal metal contact: " + name);
            blockingMetal.push_back({name, terminal, offset});
        }
        if (blockingMetal.empty() || work.size() != blockingMetal.size())
            throw std::invalid_argument("STI extended80 requires complete decimal linked metal boundary inputs");
        std::erase_if(contacts, [](const auto& contact) { return contact.type == ContactType::MetalGate; });
    }
    const auto currentContact = sweep.at("contact").get<std::string>();
    std::optional<ExtendedFiniteMetalStage> nativeMetal;
    std::filesystem::path nativeMetalPath;
    std::string nativeMetalHash;
    if (deck.contains("finite_metal_layout_file")) {
        if (!sti || (recoverAfterProtection && !circuitStage) || (loadOnly))
            throw std::invalid_argument("Finite metal requires an STI extended80 DC stage");
        nativeMetalPath = resolvePath(directory, deck.at("finite_metal_layout_file").get<std::string>());
        nativeMetalHash = extendedStageFileHash(nativeMetalPath);
        std::ifstream layout(nativeMetalPath);
        nativeMetal.emplace(nlohmann::json::parse(layout), problem.mesh, currentContact, temperature);
        if (circuitStage && !nativeMetal->hasDrivenPad())
            throw std::invalid_argument("Finite metal series resistor has no pad on the driven terminal: " +
                                        currentContact);
    }
    if (sweep.value("current_contact", currentContact) != currentContact)
        throw std::invalid_argument("Extended SLOT requires current and driven contact identity");
    for (auto& contact : contacts) {
        if (fixedProfile || contact.name != currentContact || coldStage)
            continue;
        contact.bias = 0;
        contact.decimalInitialBias_V = 0;
    }
    const auto& solverText = deck.at("decimal_stage_controls").at("solver");
    const auto& sourceText = solverText.at("slot_source_coefficients");
    const auto coefficient = [&](const std::string& key, Real view) {
        return decimalStageControl(sourceText.at(key), key, view);
    };
    // This profile is emitted as a version 2 deck. Bind coefficients in its
    // source units before converting the wide values to the kernel's units.
    const auto sourceNumber = [&](const std::string& key, long double fallback) {
        std::size_t begin = 0;
        const WideJson* section = &rawInput;
        for (auto end = key.find('.'); end != std::string::npos; end = key.find('.', begin)) {
            const auto child = section->find(key.substr(begin, end - begin));
            if (child == section->end())
                return fallback;
            section = &*child;
            begin = end + 1;
        }
        const auto value = section->find(key.substr(begin));
        if (value == section->end())
            return fallback;
        const auto& rawSources = wideDeck.at("decimal_stage_controls").at("solver").at("slot_source_coefficients");
        return static_cast<long double>(decimalStageControl(
            rawSources.at(key).get<std::string>(), key, value->get<double>()));
    };
    const auto narrowingCoefficient = [&](const std::string& key, Real compatibility, long double fallback) {
        auto path = "bandgap_narrowing." + key;
        if (phumob || stiIal) {
            if (key == "reference_doping_m3") path = "bandgap_narrowing.reference_doping_cm3";
            return sourceNumber(path, fallback);
        }
        if (sourceText.contains(path))
            return coefficient(path, compatibility);
        if (static_cast<Real>(fallback) != compatibility)
            throw std::invalid_argument("Missing decimal bandgap narrowing coefficient: " + key);
        return fallback;
    };
    const auto& narrowing = config.bandgapNarrowing;
    const bool bennett = narrowing.model == "bennett_wilson";
    if (!bennett && narrowing.model != "none" && narrowing.model != "old_slotboom")
        throw std::invalid_argument("Unsupported bandgap narrowing in extended SLOT profile");
    ExtendedBandgapCoefficients narrowingCoefficients = narrowing.model == "none"
        ? ExtendedBandgapCoefficients{}
        : ExtendedBandgapCoefficients{
            narrowingCoefficient("reference_doping_m3", narrowing.referenceDoping, bennett ? 3.162e18L : 1e17L),
            narrowingCoefficient("coefficient_eV", narrowing.coefficient, bennett ? 6.84e-3L : 9.0e-3L),
            narrowingCoefficient("smoothing", narrowing.smoothing, bennett ? 0.L : 0.5L),
            narrowingCoefficient("offset_eV", narrowing.offset, 0.L)};
    const auto statisticalModel = carrierStatisticsModel(config.carrierStatistics);
    const auto material = buildExtendedEquilibriumMaterials(
        problem.mesh, problem.matdb, problem.doping, narrowing, temperature, vt, narrowingCoefficients,
        statisticalModel);
    auto zeroContacts = contacts;
    if (fixedProfile && !coldStage)
        for (auto& contact : zeroContacts) {
            contact.bias = 0;
            contact.decimalInitialBias_V = 0;
        }
    auto targets = buildExtendedZeroBiasOhmicTargets(problem.mesh, problem.doping, material,
        zeroContacts, vt, config.contactBoundaryReconstruction == "dominant_signed_contact_mean");
    const auto port = std::ranges::find(problem.mesh.contacts(), currentContact, &Contact::name);
    if (port == problem.mesh.contacts().end() || port->node_ids.empty())
        throw std::invalid_argument("Unknown extended80 initial stage contact");
    const auto contactBias = [](const ContactBoundarySpec& contact) {
        return contact.decimalInitialBias_V.value_or(contact.bias);
    };
    std::unordered_map<std::string, long double> terminalVoltages;
    for (const auto& contact : contacts)
        terminalVoltages.emplace(contact.name, contactBias(contact));
    const auto bindMetal = [&](long double bias) {
        if (sti || trench) {
            terminalVoltages.at(currentContact) = bias;
            applyExtendedMetalBoundaries(targets, problem.mesh, material, blockingMetal, terminalVoltages, vt);
        }
    };
    bindMetal(circuitStage && (stiIal || trench) ? 0.L : start);
    auto circuitNodes = port->node_ids;
    if (circuitStage && (stiIal)) {
        for (const auto& boundary : blockingMetal) {
            if (boundary.voltageSource != currentContact) continue;
            const auto terminal = std::ranges::find(problem.mesh.contacts(), boundary.contact, &Contact::name);
            circuitNodes.insert(circuitNodes.end(), terminal->node_ids.begin(), terminal->node_ids.end());
        }
    }
    std::vector<long double> drivenEquilibrium;
    if (fixedProfile && (!circuitStage)) {
        for (const auto node : port->node_ids)
            drivenEquilibrium.push_back(targets.potential.at(node).value());
        for (const auto& terminal : problem.mesh.contacts()) {
            const auto spec = std::ranges::find(contacts, terminal.name, &ContactBoundarySpec::name);
            if (spec != contacts.end() && (!circuitStage || spec->name != currentContact))
                for (const auto node : terminal.node_ids)
                    *targets.potential.at(node) += contactBias(*spec) / vt;
        }
    }

    PoissonScalingSpec po;
    po.enabled = true;
    po.potentialScale_V = static_cast<Real>(vt);
    Real epsr = 1;
    for (const auto& region : problem.mesh.regions())
        epsr = std::max(epsr, problem.matdb.getMaterial(region.material).eps_r);
    po.permittivityReference_F_per_m = constants::eps0 * epsr;
    po.chargeAreaFactor = units.chargeAreaFactor();
    po.chargeLineFactor = units.chargeLineFactor();
    po.boundaryLengthFactor = units.lengthMPerInternal();
    po.poissonChargeVolumePolicy = config.poissonChargeVolumePolicy;
    const auto box = parseBoxGeometryOptions(deck);
    const bool supportedChargeVolume =
        config.poissonChargeVolumePolicy == PoissonChargeVolumePolicy::MaterialLocalBox ||
        (sti && config.poissonChargeVolumePolicy == PoissonChargeVolumePolicy::Global);
    if (box.cellBoxPolicy != BoxGeometryBuilder::CellBoxPolicy::AverageIntersection ||
        !supportedChargeVolume ||
        ((sti || trench) && box.nodeVolumePolicy != BoxGeometryBuilder::NodeVolumePolicy::Barycentric))
        throw std::invalid_argument("Unsupported extended80 AverageBox charge volume");
    const auto permittivities = readExtendedPermittivities(materialPath, problem.matdb);
    const auto geometry = buildExtendedAveragePoissonGeometry(
        problem.mesh, problem.matdb, temperature, permittivities, config.poissonChargeVolumePolicy);
    const auto normalizationInput = scaling.deckFormatVersion == 2
        ? rawInput.value("normalization", WideJson::object()) : wideDeck.at("scaling");
    std::optional<ExtendedPopulationNormalization> normalization;
    long double concentration_cm3 = 1.L;
    if (trench || normalizationInput.contains("reference_concentration_cm3") ||
        normalizationInput.contains("characteristic_length_um") ||
        normalizationInput.contains("reference_mobility_cm2_V_s")) {
        Real niFloor = 1.;
        for (const auto& region : problem.mesh.regions())
            niFloor = std::max(niFloor, problem.matdb.getMaterial(region.material, config.temperature_K).ni);
        const auto inputs = UnitScalingSystem::autoInputsFrom(problem.mesh, problem.doping, problem.matdb, niFloor);
        const auto scales = UnitScalingSystem::fromInputs(config.temperature_K,
            static_cast<Real>(geometry.permittivityReference_F_per_m), inputs, refs, units);
        const auto& calculated = scales.arithmeticValues();
        const auto exact = [&](const char* name, long double fallback) {
            const auto value = normalizationInput.find(name);
            return value != normalizationInput.end() && value->is_number() ? value->get<long double>() : fallback;
        };
        concentration_cm3 = exact("reference_concentration_cm3", calculated.C0);
        const auto length_m = length * exact("characteristic_length_um", calculated.L0);
        const auto mobility = 1e-4L * exact("reference_mobility_cm2_V_s", calculated.mu0);
        const auto concentration_m3 = unitConcentration_m3 * concentration_cm3;
        normalization = ExtendedPopulationNormalization{concentration_cm3,
            geometry.permittivityReference_F_per_m * vt /
                (constants::arithmeticConstants<long double>().q * concentration_m3 * length_m * length_m),
            1.L / (concentration_m3 * mobility * vt)};
        for (auto scale : {concentration_m3, normalization->poissonRowFactor, normalization->continuityRowFactor})
            if (!(scale > 0) || !std::isfinite(scale))
                throw std::invalid_argument("Invalid extended SLOT normalization scales");
    }
    if (sti && !normalization)
        throw std::invalid_argument("STI extended80 requires explicit Unit normalization");
    const auto concentrationScale_m3 = unitConcentration_m3 * concentration_cm3;
    const auto* equationScales = normalization ? &*normalization : nullptr;
    ArithmeticPoissonAssembler poisson(problem.mesh, problem.matdb, problem.doping, {}, {}, {}, po, vt);
    nlohmann::json out{
        {"arithmetic_precision", "extended80"},
        {"scope", publish ? std::string_view(profile) : "initial_stage_check"},
        {"accepted_points", 0}, {"converged", false}, {"coupled_converged", false},
        {"potential_scale_V", vt}, {"nodes", problem.mesh.numNodes()}, {"poisson_geometry", "arithmetic_averagebox"},
        {"decimal_permittivities", permittivities.size()},
        {"arithmetic_transport_couples", std::ranges::count_if(externalCouples, [](auto v) { return v >= 0; })}};
    if (normalization)
        out["equation_normalization"] = {{"potential_scale_V", extendedStageDecimal(vt)},
            {"reference_concentration_cm3", extendedStageDecimal(concentration_cm3)},
            {"poisson_row_factor", extendedStageDecimal(normalization->poissonRowFactor)},
            {"continuity_row_factor", extendedStageDecimal(normalization->continuityRowFactor)}};
    ExtendedPopulationState state;
    // Stage iteration controls, output paths and applied drain bias may change.
    // The model and mesh identity must survive every accepted-state handoff.
    nlohmann::json identityInput{{"files", inputHashes}, {"port", currentContact},
                                 {"contacts", deck.at("contacts")}};
    if (fixedProfile) {
        identityInput.erase("port");
        identityInput["profile"] = profile;
    }
    for (auto& contact : identityInput.at("contacts"))
        contact.erase("bias");
    for (const auto key : {"scaling", "physical_constants_profile", "discretization", "mesh_geometry", "doping"})
        if (deck.contains(key)) identityInput[key] = deck.at(key);
    for (const auto key : {"mobility", "impact_ionization", "bandgap_narrowing", "temperature_K",
                           "recombination", "srh_doping_dependence", "auger_density_dependence",
                           "recombination_materials", "auger_with_generation", "auger_excess_product",
                           "contact_boundary_reconstruction"})
        if (input.contains(key)) identityInput["solver"][key] = input.at(key);
    identityInput["decimal_sources"] = deck.at("decimal_stage_controls").at("solver").at("slot_source_coefficients");
    if (sti)
        identityInput["metal_work_functions_eV"] = deck.at("decimal_stage_controls").at("metal_work_functions_eV");
    if (trench) {
        identityInput["metal_work_function_offsets_eV"] =
            deck.at("decimal_stage_controls").at("metal_work_function_offsets_eV");
        for (const auto& spec : contacts)
            if (contactBias(spec) != 0.L)
                throw std::invalid_argument("TrenchGate BV requires grounded contacts at equilibrium");
    }
    if (nativeMetal)
        identityInput["finite_metal_layout_sha256"] = nativeMetalHash;
    if (phumob)
        identityInput["solver"]["carrier_statistics"] = input.at("carrier_statistics");
    identityInput["thermal_voltage_V"] = extendedStageDecimal(vt);
    if (normalization)
        identityInput["equation_normalization"] = out.at("equation_normalization");
    const ExtendedPopulationArchiveIdentity identity{extendedStateMeshIdentity(problem.mesh, length),
        stateSha256(identityInput.dump()), ExtendedPopulationArchiveRole::Accepted};
    if (coldStage) {
        auto cold = solveExtendedEquilibriumColdStart(poisson, problem.doping, material, targets,
            vt, unitConcentration_m3, sweep.at("initialization").at("poisson_max_iter").get<int>(), rawInput.value("abstol", 1e-10L), &geometry);
        out.update({{"poisson_converged", cold.converged}, {"poisson_updates", cold.updates},
                    {"poisson_residual", cold.residual}});
        if (!cold.converged)
            return out;
        state = std::move(cold.state);
        if (nativeMetal)
            state.metalFermiDrop_V = ExtendedVector::Zero(nativeMetal->conduction.jacobian().rows());
        if (normalization) {
            state.coordinates.tail(2 * problem.mesh.numNodes()) /= concentration_cm3;
            state.concentrationScale_m3 = concentrationScale_m3;
        }
    } else {
        poisson.assemble(geometry);
        state = readExtendedPopulationArchive(resolvePath(directory, sweep.at("initial_state_file").get<std::string>()),
                                              problem.mesh.numNodes(), identity,
                                              nativeMetal ? nativeMetal->conduction.jacobian().rows() : 0, false);
        if (((!fixedProfile || circuitStage) && state.supplyBias_V != start) ||
            state.potentialScale_V != vt ||
            state.concentrationScale_m3 != concentrationScale_m3)
            throw std::invalid_argument("Extended SLOT parent control or coordinate scale mismatch");
        if ((fixedProfile && !circuitStage)) {
            for (Index node = 0; node < problem.mesh.numNodes(); ++node) {
                const auto& target = targets.potential[node];
                const auto binding = nativeMetal ? std::ranges::find(nativeMetal->potentialBindings,
                    node, &ExtendedMetalPotentialBinding::deviceNode) : std::vector<ExtendedMetalPotentialBinding>::iterator{};
                const auto delta = nativeMetal && binding != nativeMetal->potentialBindings.end()
                    ? state.metalFermiDrop_V[binding->metalNode] / vt : 0.L;
                if (target && std::abs(state.coordinates[node] - (*target + delta)) >
                    8 * std::numeric_limits<long double>::epsilon() * std::max(1.L, std::abs(*target)))
                    throw std::invalid_argument("Extended SLOT fixed-bias parent does not match the contact targets");
            }
            if (loadOnly && (state.supplyBias_V != start || state.deviceBias_V != start))
                throw std::invalid_argument("Extended SLOT fixed-bias Load differs from the saved control");
            state.supplyBias_V = state.deviceBias_V = start;
        }
    }

    if (!phumob)
        prepareIalTransportGeometry(config.mobility, problem.mesh);
    std::map<std::string, std::array<long double, 2>> mobilityByMaterial;
    if (config.mobility.ialmob) for (const auto& [name, values] : config.mobility.ialmob->constantMaterialMobility) {
        const auto prefix = "ialmob.constant_material_mobility_cm2_per_Vs." + name + ".";
        mobilityByMaterial.emplace(name, std::array<long double, 2>{
            coefficient(prefix + "electron", values[0]), coefficient(prefix + "hole", values[1])});
    }
    if (config.mobility.ialmob && !stiIal) for (const auto& axis : {config.mobility.ialmob->crystalX, config.mobility.ialmob->crystalY})
        if (std::ranges::any_of(axis, [](Real value) { return value != 0 && std::abs(value) != 1; }))
            throw std::invalid_argument("Extended SLOT requires axis-aligned crystal coordinates");
    auto measures = phumob ? decltype(readExtendedIalTransportMeasures(config.mobility, problem.mesh, length, mobilityByMaterial)){}
        : readExtendedIalTransportMeasures(config.mobility, problem.mesh, length, mobilityByMaterial);
    if (nativeMetal && stiIal) {
        auto electrodes = detail::nativeElectrodeAdjacency(problem.mesh, nativeMetal->metalInterfaceEdges);
        measures.avalancheExternalElectrodeCells = std::move(electrodes.edgeCells);

        // The reduced device mesh retains electrical contact labels on the
        // internal metal interfaces. Only original exterior electrode vertices
        // qualify a cell for the mobility high-field electric-field fallback.
        auto mobilityGeometry = std::make_shared<IalTransportGeometry>(*config.mobility.ialmobGeometry);
        for (auto& support : mobilityGeometry->cells)
            support.geometry.touchesEffectiveElectrode = electrodes.vertexCells.at(support.cellId);
        out["hfs_external_electrode_silicon_cells"] = std::ranges::count_if(
            mobilityGeometry->cells, [](const auto& support) {
                return support.geometry.touchesEffectiveElectrode;
            });
        config.mobility.ialmobGeometry = std::move(mobilityGeometry);
        out["avalanche_external_electrode_silicon_cells"] = std::ranges::count_if(
            config.mobility.ialmobGeometry->cells, [&](const auto& support) {
                return measures.avalancheExternalElectrodeCells.at(support.cellId);
            });
    }
    out["arithmetic_ial_surface_cells"] = measures.surface.size();
    out["arithmetic_ial_vertex_cells"] = measures.vertex.size();
    out["arithmetic_ial_avalanche_cells"] = measures.avalanche.size();
    auto sourceConfig = recombinationModelConfig(config.recombination, config.taun, config.taup,
                                                 config.srhDopingDependence);
    sourceConfig.activeMaterials = config.recombinationMaterials;
    sourceConfig.volumePolicy = config.recombinationVolumePolicy;
    sourceConfig.augerCn = config.augerCn;
    sourceConfig.augerCp = config.augerCp;
    sourceConfig.augerDensityDependence = config.augerDensityDependence;
    sourceConfig.augerWithGeneration = config.augerWithGeneration;
    sourceConfig.augerExcessProduct = config.augerExcessProduct;
    sourceConfig.bandToBand = config.bandToBand;
    const RecombinationModel sources(sourceConfig);
    if (sourceConfig.srhDopingDependence.temperatureDependence && !(trench && temperature == 300.L))
        throw std::invalid_argument("Extended SLOT SRH temperature law is not bound to decimal input");
    const auto lifetime = [&](const std::string& carrier, const SRHLifetimeParameters& p) {
        const auto prefix = "srh_doping_dependence." + carrier + ".";
        if (phumob || stiIal)
            return ArithmeticBoltzmannSourceCoefficients::Lifetime{
                sourceNumber(prefix + "tau_min_s", 0), sourceNumber(prefix + "tau_max_s", 0),
                sourceNumber(prefix + "reference_doping_cm3", 0), sourceNumber(prefix + "gamma", 1)};
        return ArithmeticBoltzmannSourceCoefficients::Lifetime{
            coefficient(prefix + "tau_min_s", p.tauMin), coefficient(prefix + "tau_max_s", p.tauMax),
            coefficient(prefix + "reference_doping_m3", p.referenceDoping), coefficient(prefix + "gamma", p.gamma)};
    };
    const auto& srh = sourceConfig.srhDopingDependence;
    const auto& auger = sourceConfig.augerDensityDependence;
    const ArithmeticBoltzmannSourceCoefficients sourceCoefficients = (phumob || stiIal) ?
        ArithmeticBoltzmannSourceCoefficients{
            sourceNumber("tau_n_s", 1e-6L), sourceNumber("tau_p_s", 1e-6L),
            {lifetime("electron", srh.electron), lifetime("hole", srh.hole)},
            {sourceNumber("auger_cn_cm6_per_s", 2.90e-31L), sourceNumber("auger_cp_cm6_per_s", 1.028e-31L)},
            {sourceNumber("auger_density_dependence.electron.enhancement", 0),
             sourceNumber("auger_density_dependence.hole.enhancement", 0)},
            {sourceNumber("auger_density_dependence.electron.reference_density_cm3", 1e18L),
             sourceNumber("auger_density_dependence.hole.reference_density_cm3", 1e18L)}} :
        ArithmeticBoltzmannSourceCoefficients{
        coefficient("taun", sourceConfig.taun), coefficient("taup", sourceConfig.taup),
        {lifetime("electron", srh.electron), lifetime("hole", srh.hole)},
        {coefficient("auger_cn_m6_per_s", sourceConfig.augerCn),
         coefficient("auger_cp_m6_per_s", sourceConfig.augerCp)},
        {coefficient("auger_density_dependence.electron.enhancement", auger.electronEnhancement),
         coefficient("auger_density_dependence.hole.enhancement", auger.holeEnhancement)},
        {coefficient("auger_density_dependence.electron.reference_density_m3", auger.electronReferenceDensity),
         coefficient("auger_density_dependence.hole.reference_density_m3", auger.holeReferenceDensity)}};
    out["arithmetic_recombination_coefficients"] = 16;
    if (!fixedProfile || stiIal) {
    if (impact.parameterSet != "default" || impact.aScale != 1 || impact.bScale != 1)
        throw std::invalid_argument("Extended SLOT requires unmodified explicit Van Overstraeten coefficients");
    const auto impactCoefficient = [&](const std::string& key, Real value) {
        if (!stiIal) return coefficient("impact_ionization." + key, value);
        auto path = key;
        if (path.ends_with("_m_inv")) path.replace(path.size()-6, 6, "_cm_inv");
        else if (path.ends_with("_V_m")) path.replace(path.size()-4, 4, "_V_per_cm");
        return sourceNumber("impact_ionization." + path, value);
    };
    const auto inverseLength = static_cast<long double>(units.inverseLengthMInvPerInternal());
    const auto field = static_cast<long double>(units.electricFieldVPerMPerInternal());
    const auto switchField = field * impactCoefficient("switch_field_V_m", impact.switchField);
    const auto curve = [&](std::string carrier, Real lowA, Real lowB, Real highA, Real highB) {
        return ArithmeticElementIonizationCurve{
            inverseLength * impactCoefficient(carrier + "_a_low_m_inv", lowA),
            field * impactCoefficient(carrier + "_b_low_V_m", lowB),
            inverseLength * impactCoefficient(carrier + "_a_high_m_inv", highA),
            field * impactCoefficient(carrier + "_b_high_V_m", highB), switchField};
    };
    measures.ionization = ArithmeticIalIonizationCoefficients{
        curve("electron", impact.electronALow, impact.electronBLow, impact.electronAHigh, impact.electronBHigh),
        curve("hole", impact.holeALow, impact.holeBLow, impact.holeAHigh, impact.holeBHigh),
        field * impactCoefficient("minimum_field_V_m", impact.minimumField)};
    out["arithmetic_ionization_coefficients"] = 10;
    }
    const auto cellMaterials = detail::buildCellMaterials(problem.mesh, problem.matdb, config.temperature_K);
    const auto included = detail::recombinationNodeMask(problem.mesh, cellMaterials, sourceConfig.activeMaterials);
    std::vector<long double> areas(problem.mesh.numNodes());
    for (Index node = 0; node < problem.mesh.numNodes(); ++node)
        if (included[node] && (!sti || material.intrinsic[node] > 0))
            areas[node] = geometry.chargeVolumes[node] * length * length;
    const auto avalanche = detail::ialElementAvalancheOptionsFromConfig(config.impactIonization);
    std::optional<ExtendedPhuMobMeshSupport> phumobMesh;
    ArithmeticPhuMobTransportCoefficients phumobCoefficients{};
    std::array<long double, 2> polyMobility{};
    std::vector<unsigned char> omitAvalanche;
    if (phumob) {
        const auto cutoff = 100.L * sourceNumber("mobility.high_field_cutoff_V_per_cm", 1.L);
        if (!(cutoff > 0) || !std::isfinite(cutoff))
            throw std::invalid_argument("Extended PhuMob high-field cutoff must be finite and positive");
        if ((temperature != 300) ||
            (phumobAvalanche && (impact.drivingForce != "quasi_fermi_gradient" ||
             impact.generation != "current_density" || impact.parameterSet != "default" ||
             impact.aScale != 1 || impact.bScale != 1)) ||
            config.mobility.highFieldDrivingForce !=
                (trench ? "electric_field_parallel_to_interface" : "quasi_fermi_gradient") ||
            (!sti && !(trench && config.recombinationMaterials.empty()) &&
             config.recombinationMaterials != std::vector<std::string>{"Si"}))
            throw std::invalid_argument("Unsupported SLOT extended80 PhuMob physical settings");
        ExtendedPhuMobMeshOptions phumobOptions{sti, sti};
        if (nativeMetal)
            phumobOptions.metalInterfaceEdges = nativeMetal->metalInterfaceEdges;
        phumobMesh = prepareExtendedPhuMobMesh(problem.mesh, length, phumobOptions);
        if (trench) {
            if (statisticalModel != CarrierStatisticsModel::Boltzmann ||
                config.bandgapNarrowing.model != "old_slotboom" ||
                !config.bandgapNarrowing.sentaurusSgAffinity_eV ||
                !impact.sgVertexReferenceLengthUm || !detail::usesPhuMobElementAvalancheSource(impact) ||
                config.mobility.edgeAveraging != "element_box_phumob")
                throw std::invalid_argument("Unsupported TrenchGate SG transport inputs");
            phumobCoefficients.interfaceParallelHighField = true;
            phumobCoefficients.smoothIonizationSwitch = profile == extendedTrenchBvV2;
            phumobCoefficients.projectBoxCurrent = profile == extendedTrenchBvV2;
            phumobCoefficients.inverseAreaMobilityOutput = profile == extendedTrenchBvV2;
            std::size_t next = 0;
            for (const auto& cell : problem.mesh.cells()) {
                const auto& name = problem.mesh.getRegion(cell.region_id).material;
                if (name != "Si") {
                    if (problem.matdb.getMaterial(name).ni > 0)
                        throw std::invalid_argument("TrenchGate requires silicon transport regions");
                    continue;
                }
                auto& support = phumobMesh->cells.at(next++);
                support.geometry.sourceVertex = detail::phumobFirstMaximumAngleVertex(
                    problem.mesh, cell, 1., *impact.sgVertexReferenceLengthUm);
            }
            if (next != phumobMesh->cells.size())
                throw std::invalid_argument("Unexpected TrenchGate transport layout");
        }
        if (nativeMetal) {
            out["avalanche_external_electrode_silicon_cells"] = std::ranges::count_if(phumobMesh->cells,
                [](const auto& cell) { return cell.silicon && cell.geometry.touchesExternalElectrode.value_or(false); });
            out["hfs_external_electrode_silicon_cells"] = std::ranges::count_if(phumobMesh->cells,
                [](const auto& cell) { return cell.silicon && cell.geometry.touchesExternalElectrodeVertex.value_or(false); });
        }
        if (sti)
            phumobMesh->siliconArea_m2 = areas;
        // V2 retains the silicon-local box measures from prepareExtendedPhuMobMesh.
        if (profile == extendedTrenchBvProfile) {
            // V1 keeps global barycentric SRH/Auger volumes at Si/oxide nodes.
            const auto global = buildExtendedAveragePoissonGeometry(
                problem.mesh, problem.matdb, temperature, permittivities, PoissonChargeVolumePolicy::Global);
            for (Index i = 0; i < problem.mesh.numNodes(); ++i)
                phumobMesh->siliconArea_m2[i] = included[i] && material.intrinsic[i] > 0
                    ? global.chargeVolumes[i] * length * length : 0.L;
        }
        omitAvalanche.assign(phumobMesh->cells.size(), 1);
        const auto phuParameter = [&](const std::string& key, long double fallback) {
            return sourceNumber("mobility.phumob." + key, fallback);
        };
        const auto carrier = [&](auto& parameters, const std::string& name) {
            parameters.muMax = phuParameter(name + ".mu_max_cm2_V_s", parameters.muMax * 1e4L) * 1e-4L;
            parameters.muMin = phuParameter(name + ".mu_min_cm2_V_s", parameters.muMin * 1e4L) * 1e-4L;
            parameters.nRef = phuParameter(name + ".n_ref_cm3", parameters.nRef * 1e-6L) * 1e6L;
            parameters.theta = phuParameter(name + ".theta", parameters.theta);
            parameters.alpha = phuParameter(name + ".alpha", parameters.alpha);
        };
        auto& bulk = phumobCoefficients.bulk;
        carrier(bulk.electronArsenic, "electron_arsenic");
        carrier(bulk.electronPhosphorus, "electron_phosphorus");
        carrier(bulk.holeBoron, "hole_boron");
        bulk.donorClusterReference = phuParameter("donor_cluster_reference_cm3", 4e20L) * 1e6L;
        bulk.acceptorClusterReference = phuParameter("acceptor_cluster_reference_cm3", 7.2e20L) * 1e6L;
        for (const auto& [key, value] : std::initializer_list<std::pair<const char*, long double*>>{
                 {"donor_cluster_coefficient", &bulk.donorClusterCoefficient},
                 {"acceptor_cluster_coefficient", &bulk.acceptorClusterCoefficient},
                 {"electron_mass_ratio", &bulk.electronMassRatio}, {"hole_mass_ratio", &bulk.holeMassRatio},
                 {"conwell_weisskopf_factor", &bulk.conwellWeisskopfFactor},
                 {"brooks_herring_factor", &bulk.brooksHerringFactor},
                 {"electron_hole_scattering_factor", &bulk.electronHoleScatteringFactor},
                 {"hole_electron_scattering_factor", &bulk.holeElectronScatteringFactor},
                 {"g_a", &bulk.gA}, {"g_b", &bulk.gB}, {"g_c", &bulk.gC}, {"g_alpha", &bulk.gAlpha},
                 {"g_alpha_prime", &bulk.gAlphaPrime}, {"g_beta", &bulk.gBeta}, {"g_gamma", &bulk.gGamma}})
            *value = phuParameter(key, *value);
        const auto cFactor = std::pow(.01L, 5.L / 3);
        phumobCoefficients.surface = {{{4.7500e5L, 5.8000e2L * cFactor, 1e6L, 1e6L, .125L, 1.L,
            5.8200e10L, 2.L, 0, 5.8200e32L, 1e-8L, 1.L, 1.L},
            {9.9250e4L, 2.9470e3L * cFactor, 1e6L, 1e6L, .0317L, 1.L,
            2.0546e10L, 2.L, 0, 2.0546e32L, 1e-8L, 1.L, 1.L}}};
        const auto switchField = sourceNumber("impact_ionization.switch_field_V_per_cm", 4e5L) * 100;
        std::array<ArithmeticElementIonizationCurve*, 2> curves{
            &phumobCoefficients.ionization.electron, &phumobCoefficients.ionization.hole};
        for (int c = 0; c < 2; ++c) {
            const std::string name = c == 0 ? "electron" : "hole";
            if (sti)
                phumobCoefficients.interfaceHfsRefDensity_m3[c] =
                    1e6L * sourceNumber("mobility." + name + "_interface_hfs_ref_density_cm3", 0.L);
            auto& surface = phumobCoefficients.surface[c];
            for (const auto& [key, value] : std::initializer_list<std::pair<const char*, long double*>>{
                     {"B", &surface.B}, {"C", &surface.C}, {"N0", &surface.N0}, {"N2", &surface.N2},
                     {"lambda", &surface.lambda}, {"k", &surface.k}, {"delta", &surface.delta},
                     {"A", &surface.A}, {"alpha", &surface.alpha}, {"eta", &surface.eta},
                     {"criticalLength", &surface.criticalLength}, {"acousticFactor", &surface.acousticFactor},
                     {"roughnessFactor", &surface.roughnessFactor}})
                *value = sourceNumber("mobility." + name + "_lombardi." + key, *value);
            if (sti || trench) {
                const auto prefix = "mobility." + name + "_lombardi.";
                surface.criticalLength = sourceNumber(prefix + "critical_length_m", surface.criticalLength);
                if (sourceNumber(prefix + "alpha_par", 0) != 0 || sourceNumber(prefix + "a_other", 0) != 0 ||
                    sourceNumber(prefix + "nu", 1) != 1)
                    throw std::invalid_argument("Unsupported STI Enormal PAR coefficients");
            }
            phumobCoefficients.highField[c] = {
                sourceNumber("mobility." + name + "_saturation_velocity_cm_s", c == 0 ? 1.07e7L : 8.37e6L) * .01L,
                sourceNumber("mobility." + name + "_field_beta", c == 0 ? 1.109L : 1.213L), cutoff};
            const auto ionization = [&](const char* key, long double fallback) {
                return 100 * sourceNumber("impact_ionization." + name + "_" + key, fallback);
            };
            *curves[c] = {ionization("a_low_cm_inv", c == 0 ? 7.03e5L : 1.582e6L),
                          ionization("b_low_V_per_cm", c == 0 ? 1.231e6L : 2.036e6L),
                          ionization("a_high_cm_inv", c == 0 ? 7.03e5L : 6.71e5L),
                          ionization("b_high_V_per_cm", c == 0 ? 1.231e6L : 1.693e6L), switchField};
        }
        phumobCoefficients.ionization.minimumField_V_per_m =
            100 * sourceNumber("impact_ionization.minimum_field_V_per_cm", 1.L);
        std::ifstream materialFile(materialPath);
        const auto materialInput = nlohmann::json::parse(materialFile);
        const auto& list = materialInput.at("materials");
        const auto poly = std::ranges::find_if(list, [](const auto& entry) {
            return entry.at("name") == "PolySilicon";
        });
        if (poly == list.end() && !sti && !trench)
            throw std::invalid_argument("SLOT PhuMob requires a PolySilicon material definition");
        if (poly != list.end()) {
        const auto& mobility = poly->at("decimal_mobility_cm2_per_V_s");
        polyMobility = {
            1e-4L * decimalCompatibilityNumber(mobility.at(0), "PolySilicon electron mobility",
                poly->at("electron_mobility_cm2_per_V_s").get<double>()),
            1e-4L * decimalCompatibilityNumber(mobility.at(1), "PolySilicon hole mobility",
                poly->at("hole_mobility_cm2_per_V_s").get<double>())};
        }
        out["arithmetic_phumob_cells"] = phumobMesh->cells.size();
        out["avalanche_roundoff_factor"] = !sti && !trench && phumobAvalanche ? 64 : 0;
        out["phumob_avalanche_enabled"] = phumobAvalanche;
        out["recover_jacobian_after_local_protection"] = true;
        out["carrier_statistics"] = config.carrierStatistics.model;
    }
    const auto withUnitPopulations = [&](const ExtendedPopulationState& point, const auto& evaluate) {
        if (!normalization)
            return evaluate(point);
        auto physical = point;
        physical.coordinates.tail(2 * problem.mesh.numNodes()) *= concentration_cm3;
        physical.concentrationScale_m3 = unitConcentration_m3;
        return evaluate(physical);
    };
    if (phumob)
        out["high_field_tangent"] = {
            {"cutoff_V_per_cm", phumobCoefficients.highField[0].cutoff_V_per_m / 100.L},
            {"active_branch_differentiated", true},
            {"freeze_drive_during_recovery", true}};
    const auto continuity = [&](const ExtendedPopulationState& point, ExtendedContactCurrents* allContacts = nullptr,
                                bool recover = false, ExtendedContinuityTerms* terms = nullptr,
                                ExtendedIalPopulationFields* fields = nullptr) {
        ScopedPerformanceTimer timer("slot.extended.continuity_assembly");
        if (phumob) {
            const auto mask = recover || impact.sourceJacobianMode == "frozen"
                ? std::span<const unsigned char>(omitAvalanche) : std::span<const unsigned char>();
            return assembleExtendedPhuMobPopulationContinuity(*phumobMesh, problem.doping, point, material,
                phumobCoefficients, polyMobility, vt, temperature, config.mobility.useElectricFieldAtGradQfContacts(true),
                avalancheUsesContactElectricField, sources, sourceCoefficients, port->node_ids, allContacts,
                mask, ExtendedPhuMobTangentOptions{
                    !sti && !trench && phumobAvalanche ? 64.L : 0.L, recover,
                    phumobAvalanche ? 1.L : 0.L, false}, terms, fields);
        }
        return assembleExtendedIalPopulationContinuity(config.mobility, problem.mesh, problem.doping, point,
            material.electronIntrinsic, material.holeIntrinsic, length, unitConcentration_m3, vt, temperature,
            config.bandgapNarrowing.model != "none", config.mobility.ialmobTransportFeedbackDerivatives && !recover,
            avalanche, port->node_ids, ExtendedRecombinationSupport{sources, areas, &sourceCoefficients},
            externalCouples, &measures, allContacts, recover || (stiIal && impact.sourceJacobianMode == "frozen"),
            ialAssemblyThreads, terms, fields);
    };
    ExtendedContinuityTerms stiTerms;
    const auto assembleDevice = [&](const ExtendedPopulationState& physical, std::span<const Index> driven,
                                    const ExtendedIalPopulationContinuity& transport) {
        auto device = assembleExtendedPopulationDevice(poisson, physical, material, targets, driven, transport,
                                                       &geometry, equationScales);
        return device;
    };
    const auto assemble = [&](const ExtendedPopulationState& point) {
        // At fixed bias all potential constraints are independent.
        return withUnitPopulations(point, [&](const auto& physical) {
            const auto transport = continuity(physical, nullptr, false, (sti || trench) ? &stiTerms : nullptr);
            auto device = assembleDevice(physical, {}, transport);
            if (nativeMetal)
                return nativeMetal->assemble(point, std::move(device), transport, stiTerms,
                    normalization ? concentration_cm3 : 1.L).device;
            return device;
        });
    };
    const auto& compatibility = config.populationUpdateConvergence;
    const auto rawMetric = rawInput.value("population_update_convergence", WideJson::object());
    ExtendedFixedBiasUpdateReferences metric{compatibility.digits,
        rawMetric.value("potential_reference_V", 0.025852L),
        rawMetric.value("electron_reference_cm3", 1e10L), rawMetric.value("hole_reference_cm3", 1e10L)};
    if (const auto found = solverText.find("population_update_convergence"); found != solverText.end()) {
        const auto read = [&](const char* key, double view, long double raw) {
            return found->contains(key) ? decimalStageControl(found->at(key), key, view) : raw;
        };
        metric.potential_V = read("potential_reference_V", compatibility.potentialReference_V, metric.potential_V);
        metric.electron_cm3 = read("electron_reference_cm3", compatibility.electronReference_cm3, metric.electron_cm3);
        metric.hole_cm3 = read("hole_reference_cm3", compatibility.holeReference_cm3, metric.hole_cm3);
    }
    ExtendedFixedBiasNewtonConfig corrector{
        config.maxIter, CoupledLoadLineConfig{}.maxLineSearchSteps, config.linearRefinementIterations,
        rawInput.value("damping_factor", 1.L), 1e-10L, 1e-8L, metric,
        config.populationUpdate, config.lineSearch, {}};
    const auto defectMethod = rawInput.value("extended80_linear_defect", std::string("eft"));
    if (defectMethod == "eft")
        corrector.linearDefectMethod = ExtendedLinearDefectMethod::eft;
    else if (defectMethod != "mp100")
        throw std::invalid_argument("Unsupported extended80_linear_defect: " + defectMethod);
    if (fixedProfile) {
        corrector.refineToLinearGoal = true;
        corrector.refinementCorrections = std::max(corrector.refinementCorrections, 3);
    }
    if (sti || trench) {
        const auto& rowConfig = config.carrierRowConvergence;
        const auto& closureConfig = config.globalContinuityClosure;
        if (rowConfig.minCarrierDensity_m3 != 0 || rowConfig.minFluxScaleFraction != 0 ||
            rowConfig.minFluxScale != 0 || rowConfig.minSourceGlobalFraction != 0 ||
            closureConfig.linearSystemStabilization != "off" || closureConfig.feasibilityRestoration != "off")
            throw std::invalid_argument("Unsupported STI continuity acceptance options");
        const auto row = rawInput.value("carrier_row_convergence", WideJson::object());
        const auto closure = rawInput.value("global_continuity_closure", WideJson::object());
        const auto eps = row.is_object() ? row.value("eps_row", 1e-3L) : 1e-3L;
        const auto scaleFloor = row.is_object() ? row.value("scale_floor", 1e-300L) : 1e-300L;
        const auto sourceMinimum = row.is_object() ? row.value("min_source_scale", 0.L) : 0.L;
        const auto sourceFraction = row.is_object() ? row.value("min_source_scale_fraction", 1e-3L) : 1e-3L;
        const auto tolerance = closure.is_object() ? closure.value("tolerance", 1e-2L) : 1e-2L;
        const auto sourceFloor = closure.is_object() ? closure.value("source_floor", 1e-12L) : 1e-12L;
        const auto absoluteTolerance = closure.is_object() ? closure.value("absolute_tolerance", 1e-12L) : 1e-12L;
        corrector.physicalAcceptance = [&, eps, scaleFloor, sourceMinimum, sourceFraction, tolerance,
                                        sourceFloor, absoluteTolerance](const auto& frame) {
            const auto count = problem.mesh.numNodes();
            const auto factor = normalization->continuityRowFactor;
            auto report = nlohmann::json::array();
            bool accepted = true;
            for (int carrier = 0; carrier < 2; ++carrier) {
                const auto& free = carrier == 0 ? frame.electronFree : frame.holeFree;
                long double flux = 0, source = 0, maxRatio = 0;
                std::size_t rowViolations = 0, freeRows = 0, qualifiedRows = 0;
                long double maxAbsResidual = 0;
                for (Index node = 0; node < count; ++node) {
                    const auto i = carrier * count + node;
                    const auto r = stiTerms.recombination[i] * factor;
                    const auto a = stiTerms.avalanche[i] * factor;
                    if (targets.potential[node] && material.intrinsic[node] > 0)
                        flux += stiTerms.flux[i] * factor;
                    else
                        source += r + a;
                    if (!free[node] || rowConfig.mode == "off")
                        continue;
                    ++freeRows;
                    maxAbsResidual = std::max(maxAbsResidual, std::abs(frame.residual[count + i]));
                    const auto sourceScale = std::max(std::abs(r), std::abs(a));
                    const auto physicalScale = std::max(stiTerms.absoluteFlux[i] * factor, sourceScale);
                    const auto scale = std::max(physicalScale, scaleFloor);
                    if (!(sourceScale > 0 && sourceScale >= sourceMinimum && sourceScale >= sourceFraction * scale))
                        continue;
                    ++qualifiedRows;
                    const auto ratio = std::abs(frame.residual[count + i]) / scale;
                    maxRatio = std::max(maxRatio, ratio);
                    if (ratio > eps && (physicalScale > scaleFloor || rowConfig.floorLimitedAction != "report"))
                        ++rowViolations;
                }
                const auto check = evaluateContinuityClosureMetric(flux, source, sourceFloor, tolerance, absoluteTolerance);
                accepted &= (rowConfig.mode != "enforce" || rowViolations == 0) &&
                            (closureConfig.mode != "enforce" || check.satisfied);
                report.push_back({{"carrier", carrier == 0 ? "electron" : "hole"},
                    {"row_violations", rowViolations}, {"max_row_ratio", extendedStageDecimal(maxRatio)},
                    {"terminal_flux", extendedStageDecimal(flux)}, {"integrated_source", extendedStageDecimal(source)},
                    {"closure_mismatch", extendedStageDecimal(check.mismatch)},
                    {"closure_ratio", extendedStageDecimal(check.ratio)}, {"closure_passed", check.satisfied}});
                if (trench)
                    report.back().update({{"free_rows", freeRows}, {"qualified_rows", qualifiedRows},
                        {"max_abs_free_residual", extendedStageDecimal(maxAbsResidual)}});
            }
            out["continuity_acceptance"] = {{"accepted", accepted}, {"carriers", std::move(report)}};
            return accepted;
        };
    }
    if (phumob && !circuitStage)
        corrector.afterLocalProtectionJacobian = [&](const ExtendedPopulationState& point) {
            return withUnitPopulations(point, [&](const auto& physical) {
                const auto transport = continuity(physical, nullptr, true, nativeMetal ? &stiTerms : nullptr);
                auto device = assembleDevice(physical, {}, transport);
                if (nativeMetal)
                    return nativeMetal->assemble(point, std::move(device), transport, stiTerms,
                        normalization ? concentration_cm3 : 1.L).device.jacobian;
                return std::move(device.jacobian);
            });
        };
    const auto rawProtection = rawInput.value("population_update", WideJson::object());
    corrector.exactProtection = BasicPopulationTrialLimits<long double>{
        rawProtection.value("local_retained_fraction", 0.01L), rawProtection.value("fraction_tau", 0.99L),
        rawProtection.value("minimum_density_cm3", rawProtection.value("minimum_density_m3", 0.L)) / concentration_cm3};
    ExtendedFixedBiasNewtonResult result;
    ExtendedContactCurrents currents;
    using Row = std::vector<std::string>;
    std::vector<Row> rows;
    const auto outputArchive = sweep.value("write_state_file", "");
    const auto outputCsv = deck.value("output_csv", "");
    if (publish && (outputArchive.empty() || outputCsv.empty() ||
        resolvePath(directory, outputArchive) == resolvePath(directory, outputCsv)))
        throw std::invalid_argument("Extended SLOT requires distinct CSV and accepted archive outputs");
    const auto& print = extendedStageDecimal;
    std::ofstream metalTrace;
    if (publish && nativeMetal) {
        const auto path = outputCsv + ".metal.jsonl";
        metalTrace.exceptions(std::ios::badbit | std::ios::failbit);
        metalTrace.open(resolvePath(directory, path), std::ios::trunc);
        out["finite_metal_trace"] = path;
    }
    const auto& sweepText = deck.at("decimal_stage_controls").at("sweep");
    std::vector<long double> checkpoints;
    if (const auto exact = sweepText.find("vtk_bias_points"); exact != sweepText.end()) {
        const auto& view = sweep.at("vtk_bias_points");
        if (view.size() != exact->size())
            throw std::invalid_argument("Extended SLOT checkpoint number mismatch");
        for (std::size_t k = 0; k < exact->size(); ++k)
            checkpoints.push_back(decimalStageControl(exact->at(k), "vtk_bias_points", view.at(k).get<double>()));
    }
    const auto requests = sweep.value("vtk_fields", std::vector<std::string>{});
    const TdrFieldSelection fields(requests);
    std::optional<RegionalFields> regionalFields;
    if (publish && sweep.value("write_vtk", false) &&
        (fields.wantsScalar("eLifetime") || fields.wantsScalar("hLifetime")) && sources.srhEnabled()) {
        const auto& active = sourceConfig.activeMaterials;
        regionalFields.emplace(problem.mesh, cellMaterials, sourceConfig, [&](const Region& region) {
            if (phumob) return region.material == "Si";
            return active.empty() || std::find(active.begin(), active.end(), region.material) != active.end();
        });
    }
    const bool sampleIalFields = publish && (stiIal || trench) && sweep.value("write_vtk", false) &&
        (trench || fields.wantsScalar("eMobility") || fields.wantsScalar("hMobility") ||
         fields.wantsScalar("AvalancheGeneration") || fields.wantsScalar("eAvalancheGeneration") ||
         fields.wantsScalar("hAvalancheGeneration"));
    ExtendedIalPopulationFields ialFields;
    const auto writePlot = [&] {
        if (!publish || !sweep.value("write_vtk", false))
            return;
        // Preserve mandatory continuation stops even when exporting every accepted state.
        if (!sweep.value("vtk_all_accepted", false) && !checkpoints.empty() && state.supplyBias_V != stop &&
            std::ranges::find(checkpoints, state.supplyBias_V) == checkpoints.end())
            return;
        VtuWriter plot(problem.mesh, sweep.value("vtk_binary", false) ? VtuWriter::Encoding::Binary
                                                                      : VtuWriter::Encoding::Ascii);
        const auto nodes = problem.mesh.numNodes();
        auto delivered = fields;
        const auto add = [&](const char* name, const char* unit, const auto& value) {
            if (!fields.wantsScalar(name))
                return;
            std::vector<Real> display(nodes);
            for (Index i = 0; i < nodes; ++i)
                display[i] = static_cast<Real>(value(i));
            plot.addPointScalar(name, unit, display);
            delivered.markProvided(name, false);
        };
        add("LatticeTemperature", "K", [&](Index) { return temperature; });
        add("ElectrostaticPotential", "V", [&](Index i) { return vt * state.coordinates[i]; });
        add("eDensity", "cm^-3", [&](Index i) { return state.coordinates[nodes + i] * concentration_cm3; });
        add("hDensity", "cm^-3", [&](Index i) { return state.coordinates[2 * nodes + i] * concentration_cm3; });
        add("DonorConcentration", "cm^-3", [&](Index i) { return problem.doping.dopingOperandsForAssembly(i)[0]; });
        add("AcceptorConcentration", "cm^-3", [&](Index i) { return problem.doping.dopingOperandsForAssembly(i)[1]; });
        add("DopingConcentration", "cm^-3", [&](Index i) { return problem.doping.netDopingForAssembly(i); });
        if (regionalFields) {
            regionalFields->lifetimes(plot, delivered, sources, [&](const auto& model, Index i) {
                const auto impurity = problem.doping.dopingOperandsForAssembly(i);
                return model.populationLifetimes(impurity[0], impurity[1], sourceCoefficients);
            });
        }
        add("EffectiveIntrinsicDensity", "cm^-3", [&](Index i) { return material.intrinsic[i]; });
        add("eQuasiFermiPotential", "V", [&](Index i) {
            const auto n = state.coordinates[nodes + i] * concentration_cm3;
            const auto q = 0.L;
            return n > 0 && material.electronIntrinsic[i] > 0
                ? vt * (state.coordinates[i] - std::log(n / material.electronIntrinsic[i]) - q -
                    (phumob ? extendedFermiDegeneracy(n / material.electronDOS[i],
                                                     statisticalModel).logCorrection : 0.L)) : 0.L;
        });
        add("hQuasiFermiPotential", "V", [&](Index i) {
            const auto p = state.coordinates[2 * nodes + i] * concentration_cm3;
            const auto q = 0.L;
            return p > 0 && material.holeIntrinsic[i] > 0
                ? vt * (state.coordinates[i] + std::log(p / material.holeIntrinsic[i]) + q +
                    (phumob ? extendedFermiDegeneracy(p / material.holeDOS[i],
                                                     statisticalModel).logCorrection : 0.L)) : 0.L;
        });
        if (sampleIalFields) {
            const auto generation = [&](int carrier, Index i) {
                const auto area = ialFields.avalancheArea[i];
                return area > 0.L ? ialFields.avalancheIntegral[carrier][i] / (1e6L * area) : 0.L;
            };
            const auto mobility = [&](int carrier, Index i) {
                const auto area = ialFields.mobilityArea[i];
                return area > 0.L ? 1e4L * ialFields.mobilityIntegral[carrier][i] / area : 0.L;
            };
            add("eAvalancheGeneration", "cm^-3*s^-1", [&](Index i) { return generation(0, i); });
            add("hAvalancheGeneration", "cm^-3*s^-1", [&](Index i) { return generation(1, i); });
            add("AvalancheGeneration", "cm^-3*s^-1", [&](Index i) { return generation(0, i) + generation(1, i); });
            add("eMobility", "cm^2/(V*s)", [&](Index i) { return mobility(0, i); });
            add("hMobility", "cm^2/(V*s)", [&](Index i) { return mobility(1, i); });
        }
        if (trench && sampleIalFields) {
            for (const auto* name : {"eCurrentDensity", "hCurrentDensity", "TotalCurrentDensity"}) {
                if (!fields.wantsVector(name))
                    continue;
                std::vector<Point3> display(nodes, Point3{0., 0., 0.});
                for (Index i = 0; i < nodes; ++i) {
                    const auto area = phumob ? ialFields.currentArea[i] : ialFields.mobilityArea[i];
                    if (!(area > 0))
                        continue;
                    for (int axis = 0; axis < 2; ++axis) {
                        const auto electron = ialFields.currentIntegral[0][axis][i];
                        const auto hole = ialFields.currentIntegral[1][axis][i];
                        const auto sum = name[0] == 'e' ? electron : name[0] == 'h' ? hole : electron + hole;
                        display[i][axis] = static_cast<Real>(1e-4L * sum / area);
                    }
                }
                plot.addPointVector(name, "A/cm^2", display);
                delivered.markProvided(name, true);
            }
        }
        if (trench && sampleIalFields) {
            add("srhRecombination", "cm^-3*s^-1", [&](Index i) { return ialFields.srhRate[i]; });
            add("AugerRecombination", "cm^-3*s^-1", [&](Index i) { return ialFields.augerRate[i]; });
        }
        if ((stiIal || trench) && fields.wantsVector("ElectricField")) {
            const VectorXd potential = (vt * state.coordinates.head(nodes)).cast<Real>();
            const bool averageBox = sweep.value("vtk_average_box_electric_field", false);
            const auto electric = averageBox
                ? computeNodeElectricFieldAverageBox(problem.mesh, potential)
                : computeNodeElectricFieldAreaAverage(problem.mesh, potential);
            const auto perCm = 0.01 / static_cast<Real>(length);
            std::vector<Point3> display(nodes);
            for (Index i = 0; i < nodes; ++i) {
                const auto field = (trench || averageBox) ? fieldForMaterialOrPrimary(problem.mesh, electric[i], "Si")
                                          : electric[i].vector;
                display[i] = Point3{perCm * field.x(), perCm * field.y(), 0.0};
            }
            plot.addPointVector("ElectricField", "V/cm", display);
            delivered.markProvided("ElectricField", true);
        }
        out["vtk_fields_skipped"] = delivered.skipped();
        if (const auto metadata = sweep.find("vtk_field_data"); metadata != sweep.end()) {
            for (const auto& [name, value] : metadata->items())
                if (value.is_string()) plot.addFieldString(name, value.get<std::string>());
                else if (value.is_number()) plot.addFieldValue(name, value.get<Real>());
        }
        plot.addFieldValue("PointIndex", static_cast<Real>(rows.size() - 1));
        plot.addFieldValue("t", stop == start ? 0 : static_cast<Real>((state.supplyBias_V - start) / (stop - start)));
        plot.addFieldValue(currentContact + "_InnerVoltage_V", static_cast<Real>(state.deviceBias_V));
        plot.addFieldValue(currentContact + "_OuterVoltage_V", static_cast<Real>(state.supplyBias_V));
        std::ostringstream name;
        name << sweep.value("vtk_prefix", "stage00") << '_' << std::setw(6) << std::setfill('0') << rows.size() << ".vtu";
        plot.write(resolvePath(directory, name.str()));
    };
    long double loadResidual = 0;
    std::ofstream precisionTrace;
    if (publish && trench) {
        precisionTrace.exceptions(std::ios::badbit | std::ios::failbit);
        precisionTrace.open(resolvePath(directory, outputCsv) + ".precision.jsonl");
    }
    const auto recordAccepted = [&](ExtendedContactCurrents accepted = {}) {
        if (accepted.empty()) {
            const auto portValue = withUnitPopulations(state, [&](const auto& physical) {
                return continuity(physical, &currents, false, nativeMetal ? &stiTerms : nullptr,
                                  sampleIalFields ? &ialFields : nullptr).current_A_per_um;
            });
            if (portValue != currents.at(currentContact))
                throw std::runtime_error("Inconsistent extended SLOT terminal current");
        } else {
            currents = std::move(accepted);
            const auto& split = currents.at(currentContact);
            if (split[0] - split[1] != state.drainCurrent_A_per_um)
                throw std::runtime_error("Inconsistent extended SLOT accepted current");
        }
        const auto value = currents.at(currentContact);
        if (fixedProfile)
            std::erase_if(currents, [&](const auto& item) {
                return std::ranges::find(contacts, item.first, &ContactBoundarySpec::name) == contacts.end();
            });
        state.drainCurrent_A_per_um = value[0] - value[1];
        if (nativeMetal) {
            const auto padCurrent = nativeMetal->measure(state, stiTerms, out["finite_metal_branches"]);
            if (nativeMetal->hasDrivenPad())
                state.drainCurrent_A_per_um = padCurrent;
            out["finite_metal_nodes"] = state.metalFermiDrop_V.size();
            out["finite_metal_max_abs_drop_V"] = print(state.metalFermiDrop_V.cwiseAbs().maxCoeff());
            if (metalTrace.is_open())
                metalTrace << nlohmann::json{{"outer_V", print(state.supplyBias_V)},
                    {"pad_V", print(state.deviceBias_V)}, {"terminal", currentContact},
                    {"terminal_current_A_per_um", print(state.drainCurrent_A_per_um)},
                    {"pad_current_A_per_um", nativeMetal->hasDrivenPad()
                        ? nlohmann::json(print(padCurrent)) : nlohmann::json(nullptr)},
                    {"max_drop_V", out["finite_metal_max_abs_drop_V"]},
                    {"branches", out["finite_metal_branches"]}}.dump() << '\n' << std::flush;
        }
        Row row{print(state.supplyBias_V), print(state.supplyBias_V), print(state.deviceBias_V),
            currentContact, print(value[0]), print(-value[1]), print(state.drainCurrent_A_per_um),
            "1", std::to_string(result.updates), print(loadResidual)};
        for (const auto& [name, pair] : currents) {
            row.push_back(print(pair[0]));
            row.push_back(print(-pair[1]));
            row.push_back(print(nativeMetal && name == currentContact ? state.drainCurrent_A_per_um : pair[0] - pair[1]));
        }
        if (precisionTrace.is_open()) {
            const auto count = problem.mesh.numNodes();
            std::array<std::size_t, 3> tails{};
            for (int block = 0; block < 3; ++block)
                for (Index i = 0; i < count; ++i) {
                    const auto x = state.coordinates[block * count + i];
                    tails[block] += x != static_cast<long double>(static_cast<double>(x));
                }
            long double kcl = 0;
            for (const auto& [name, pair] : currents)
                kcl += pair[0] - pair[1];
            precisionTrace << nlohmann::json{
                {"supply_V", print(state.supplyBias_V)}, {"inner_V", print(state.deviceBias_V)},
                {"current_A_per_um", print(state.drainCurrent_A_per_um)},
                {"kcl_A_per_um", print(kcl)}, {"load_V", print(loadResidual)},
                {"nonzero_binary64_tails", tails}, {"updates", result.updates},
                {"continuity", out.value("continuity_acceptance", nlohmann::json(nullptr))}
            }.dump() << '\n' << std::flush;
        }
        rows.push_back(std::move(row));
        writePlot();
    };
    if (coldStage) {
        result = solveExtendedFixedBiasNewton(state, corrector, assemble);
        if (result.converged) {
            state = std::move(result.state);
            recordAccepted();
        }
    } else if (loadOnly) {
        const auto current = withUnitPopulations(state, [&](const auto& physical) {
            const auto value = continuity(physical, nullptr, false, nativeMetal ? &stiTerms : nullptr).current_A_per_um;
            return nativeMetal && nativeMetal->hasDrivenPad()
                ? nativeMetal->measure(state, stiTerms, out["finite_metal_branches"]) : value[0] - value[1];
        });
        if (current != state.drainCurrent_A_per_um)
            throw std::runtime_error("Extended SLOT Save/Load did not reproduce the saved terminal current");
        result.converged = true;
        recordAccepted();
    } else if (fixedSweep) {
        detail::BasicDCSweepStepControlConfig<long double> control;
        control.start = start;
        control.stop = stop;
        const auto exactStep = [&](const char* key) {
            return stageControl(deck, "sweep", key, sweep.at(key).get<double>());
        };
        control.step = exactStep("step");
        control.initialStep = exactStep("initial_step");
        control.minStep = exactStep("min_step");
        control.maxStep = exactStep("max_step");
        control.growthFactor = exactStep("growth_factor");
        control.shrinkFactor = exactStep("shrink_factor");
        control.growthMode = "newton_iterations";
        control.newtonIterationLimit = corrector.maxUpdates;
        control.stopBelowMinimum = true;
        control.preserveStepAfterOutputClip = true;
        control.mandatoryPoints = checkpoints;
        if (phumob) {
            const auto retries = std::ceil((std::log(control.maxStep) - std::log(control.minStep)) /
                                           -std::log(control.shrinkFactor));
            if (!(retries >= 0 && retries <= std::numeric_limits<int>::max()))
                throw std::invalid_argument("Unrepresentable extended PhuMob sweep retry budget");
            control.maxRetries = static_cast<int>(retries);
        }
        const auto predictor = sweep.value("continuation", nlohmann::json::object())
            .value("predictor", nlohmann::json::object()).value("mode", std::string("none"));
        if (predictor != "none" && predictor != "linear")
            throw std::invalid_argument("Unsupported extended SLOT fixed-bias predictor");
        // During zero-drain gate prebias, the oxide separates the gate's
        // conducting component from the isopotential silicon contacts.
        std::vector<unsigned char> conductingMaterial;
        if (phumob && !sti) {
            conductingMaterial.resize(problem.mesh.numNodes());
            bool separate = true;
            bool drivenPoly = false;
            bool groundedSilicon = false;
            for (const auto& cell : phumobMesh->cells) {
                const unsigned char region = cell.silicon ? 1 : 2;
                for (const auto node : cell.nodes) {
                    separate &= conductingMaterial[node] == 0 || conductingMaterial[node] == region;
                    conductingMaterial[node] = region;
                }
            }
            for (const auto& terminal : problem.mesh.contacts()) {
                const auto spec = std::ranges::find(contacts, terminal.name, &ContactBoundarySpec::name);
                if (spec == contacts.end()) {
                    for (const auto node : terminal.node_ids)
                        separate &= conductingMaterial[node] == 0;
                    continue;
                }
                // Infer the driven terminal's role from its conducting component.
                // Passive contacts on the insulator are handled above.
                const bool driven = terminal.name == currentContact;
                separate &= !terminal.node_ids.empty() && (driven || contactBias(*spec) == 0);
                for (const auto node : terminal.node_ids)
                    separate &= conductingMaterial[node] == (driven ? 2 : 1);
                drivenPoly |= driven;
                groundedSilicon |= !driven;
            }
            if (!separate || !drivenPoly || !groundedSilicon)
                conductingMaterial.clear();
        }
        if (phumob) {
            out["gate_prebias_equilibrium_seed"] = !conductingMaterial.empty();
            control.attemptObserved = [&](const auto& event) {
                std::cout << "extended80 fixed-bias " << (event.converged ? "accepted " : "rejected ")
                          << print(event.voltage) << " V updates=" << event.newtonIterations
                          << " retry=" << event.retryCount;
                if (!event.converged)
                    std::cout << " reason=" << result.failure << " backward=" << print(result.linearBackwardError)
                              << " defect=" << print(result.scaledLinearDefect)
                              << " worst_row=" << result.worstLinearBackwardRow;
                std::cout << std::endl;
            };
        }
        std::optional<ExtendedPopulationState> previous;
        detail::runTypedDCSweepStepControl<long double>(control, [&](long double bias, long double, int retry) {
            auto seed = state;
            seed.supplyBias_V = seed.deviceBias_V = bias;
            const auto restoreSeed = [&] {
                seed = state;
                seed.supplyBias_V = seed.deviceBias_V = bias;
            };
            for (std::size_t i = 0; i < port->node_ids.size(); ++i)
                targets.potential[port->node_ids[i]] = drivenEquilibrium[i] + bias / vt;
            bindMetal(bias);
            bool extrapolated = false;
            if (previous && !retry && predictor == "linear" && previous->deviceBias_V != state.deviceBias_V) {
                const auto ratio = (bias - state.deviceBias_V) / (state.deviceBias_V - previous->deviceBias_V);
                if (ratio > 0 && ratio <= 4) {
                    try {
                        seed.coordinates = predictPopulation<long double>(
                            previous->coordinates, state.coordinates, ratio);
                        extrapolated = true;
                    } catch (const std::domain_error&) {
                        // A nonrepresentable population prediction leaves the accepted seed in place.
                    }
                }
            }
            const auto solve = [&](const auto& controls) {
                if (config.contactPreprojection && !controls.scaledResidualTolerance) {
                    const auto count = problem.mesh.numNodes();
                    for (Index node = 0; node < count; ++node) {
                        if (const auto target = targets.potential[node]) {
                            seed.coordinates[node] = *target;
                            seed.coordinates[count + node] = targets.electrons[node] / concentration_cm3;
                            seed.coordinates[2 * count + node] = targets.holes[node] / concentration_cm3;
                        }
                    }
                }
                try {
                    if (!conductingMaterial.empty()) {
                        const auto count = problem.mesh.numNodes();
                        ExtendedVector qf = ExtendedVector::Zero(count);
                        for (Index node = 0; node < count; ++node)
                            if (conductingMaterial[node] == 2)
                                qf[node] = bias / vt;
                        auto equilibrium = solveExtendedEquilibriumPoissonSeed(poisson, problem.doping, material, targets,
                            vt, unitConcentration_m3, corrector.maxUpdates, rawInput.value("abstol", 1e-10L), &geometry,
                            seed.coordinates.head(count), qf);
                        if (equilibrium.converged) {
                            seed.coordinates = std::move(equilibrium.state.coordinates);
                            seed.coordinates.tail(2 * count) /= concentration_cm3;
                        }
                    }
                    return solveExtendedFixedBiasNewton(seed, controls, assemble);
                } catch (const std::runtime_error& error) {
                    ExtendedFixedBiasNewtonResult failed;
                    failed.failure = error.what();
                    return failed;
                }
            };
            int updates = 0;
            result = solve(corrector);
            updates += result.updates;
            if (!result.converged && extrapolated) {
                restoreSeed();
                result = solve(corrector);
                updates += result.updates;
            }
            return detail::DCSweepStepAttemptResult{result.converged, updates};
        }, [&](const auto& event) {
            if (event.converged) {
                previous = std::move(state);
                state = std::move(result.state);
                recordAccepted();
            }
            if (phumob)
                return; // Every attempt was reported by the controller observer.
            std::cout << "extended80 fixed-bias " << (event.converged ? "accepted " : "rejected ")
                      << print(event.voltage) << " V updates=" << event.newtonIterations;
            if (!event.converged)
                std::cout << " reason=" << result.failure;
            std::cout << '\n';
        });
        result.converged = !rows.empty() && state.supplyBias_V == stop;
    } else {
        const auto& circuit = sweep.at("external_circuit");
        const auto circuitPredictor = circuit.value("coupled_state_predictor", "");
        if (circuit.value("mode", "") != "series_resistor" || circuit.value("solver", "") != "coupled_newton" ||
            circuit.value("coupled_linear_solver", "") != "direct_bordered" ||
            circuit.value("coupled_line_search_mode", "") != "full_step" ||
            circuit.value("coupled_step_control", "") != "quasistationary" ||
            (circuitPredictor != "constant" && !((stiIal || trench) && circuitPredictor == "linear")) ||
            circuit.value("physical_acceptance_mode", "") != "report" ||
            circuit.value("coupled_diagnostic_min_updates", 0) != 0)
            throw std::invalid_argument("Unsupported extended SLOT circuit controls");
        corrector.lineSearch = false;
        corrector.maxUpdates = circuit.at("max_iterations").get<int>();
        // Correct against the original system using the same factors. The
        // unchanged linear gate ends refinement early once it is satisfied.
        corrector.refinementCorrections = std::max(corrector.refinementCorrections, 3);
        const auto& rawCircuit = wideDeck.at("sweep").at("external_circuit");
        if (const auto growth = rawCircuit.find("coupled_rhs_growth"); growth != rawCircuit.end()) {
            if (!growth->is_object() || growth->size() != 2 ||
                !growth->contains("mode") || !growth->contains("factor"))
                throw std::invalid_argument("coupled_rhs_growth must contain mode and factor");
            const auto growthMode = growth->at("mode").get<std::string>();
            const auto& factorValue = growth->at("factor");
            if ((growthMode != "report" && growthMode != "enforce") || !factorValue.is_number())
                throw std::invalid_argument("coupled_rhs_growth requires mode report/enforce and a numeric factor");
            const auto factor = factorValue.get<long double>();
            if (!std::isfinite(factor) || factor < 1.L)
                throw std::invalid_argument("coupled_rhs_growth.factor must be finite and at least 1");
            corrector.rhsGrowth = ExtendedRhsGrowthControl{factor, growthMode == "enforce"};
        }
        const auto& update = rawCircuit.at("coupled_update_convergence");
        corrector.updateError = {update.at("digits").get<int>(), update.at("potential_reference_V").get<long double>(),
            update.at("electron_reference_cm3").get<long double>(), update.at("hole_reference_cm3").get<long double>()};
        const auto& loadMode = circuit.at("load_line_convergence_mode");
        if (loadMode != "report" && loadMode != "enforce")
            throw std::invalid_argument("Unsupported extended SLOT load-line convergence mode");
        const auto rawDirection = circuit.value("current_direction", 1.);
        if (rawDirection != 1. && rawDirection != -1.)
            throw std::invalid_argument("Invalid extended SLOT current direction");
        const ExtendedSeriesResistorNewtonConfig series{
            .resistance_ohm_um = stageControl(deck, "sweep", "resistance_ohm_um",
                                             circuit.at("resistance_ohm_um").get<double>()),
            .tolerance_V = rawCircuit.at("residual_tolerance_V").get<long double>(),
            .contactReference_V = update.at("contact_reference_V").get<long double>(),
            .contactAliases = circuitNodes.size(),
            .direction = static_cast<int>(rawDirection),
            .enforceLoadLine = loadMode == "enforce",
            .eliminateContactPotentials = !(sti || trench)};
        out["population_derivative_recovery"] = recoverAfterProtection ? "after_protection" : "full";
        if (nativeMetal)
            out["finite_metal_load_line_linearization"] = "sum_driven_interface_currents";
        // Only the SLOT IAL resistor path needs no extra fields or pad reaction at publication.
        const bool reuseTerminalCurrents = slotCandidate && !nativeMetal && !sampleIalFields;
        const auto circuitFrame = [&](const ExtendedPopulationState& point, bool recover) {
            return withUnitPopulations(point, [&](const auto& physical) {
                ExtendedContactCurrents split;
                const auto portState = continuity(physical, reuseTerminalCurrents ? &split : nullptr,
                                                  recover, (stiIal || trench) ? &stiTerms : nullptr);
                if (reuseTerminalCurrents && portState.current_A_per_um != split.at(currentContact))
                    throw std::runtime_error("Inconsistent extended SLOT terminal current");
                auto device = assembleDevice(physical, circuitNodes, portState);
                if (nativeMetal)
                    return nativeMetal->assemble(point, std::move(device), portState, stiTerms,
                        normalization ? concentration_cm3 : 1.L);
                ExtendedVector portDerivative = portState.currentDerivative[0] - portState.currentDerivative[1];
                if (normalization)
                    portDerivative.tail(2 * problem.mesh.numNodes()) *= concentration_cm3;
                return ExtendedSeriesResistorFrame{
                    std::move(device),
                    std::move(portDerivative), portState.current_A_per_um[0] - portState.current_A_per_um[1],
                    std::nullopt, std::move(split)};
            });
        };
        const ExtendedSeriesResistorAssembly assembleCircuit = [&](const ExtendedPopulationState& point) {
            return circuitFrame(point, false);
        };
        ExtendedSeriesResistorAssembly recoveryAssembly;
        if (recoverAfterProtection) {
            recoveryAssembly = [&](const ExtendedPopulationState& point) {
                return circuitFrame(point, true);
            };
        }
        const auto& breakCriteria = sweep.value("breakdown", nlohmann::json::object());
        const auto breakContact = breakCriteria.value("current_contact", currentContact);
        if (breakContact != currentContact)
            throw std::invalid_argument("Unsupported extended SLOT current-break contact");
        const auto currentLimit = wideDeck.at("sweep").value("breakdown", WideJson::object()).value(
            "current_abs_A_per_um", std::numeric_limits<long double>::infinity());
        bool reachedCurrent = false;
        detail::BasicDCSweepStepControlConfig<long double> control;
        control.start = start;
        control.stop = stop;
        const auto step = [&](const char* key) {
            return stageControl(deck, "sweep", key, sweep.at(key).get<double>());
        };
        control.step = step("step");
        control.initialStep = step("initial_step");
        control.minStep = step("min_step");
        control.maxStep = step("max_step");
        control.growthFactor = step("growth_factor");
        control.shrinkFactor = step("shrink_factor");
        control.growthMode = "newton_iterations";
        control.maxRetries = circuit.value("coupled_max_step_retries", std::numeric_limits<int>::max());
        control.newtonIterationLimit = corrector.maxUpdates;
        control.stopBelowMinimum = true;
        control.preserveStepAfterOutputClip = true;
        control.stopRequested = [&] { return reachedCurrent; };
        control.mandatoryPoints = checkpoints;
        std::ofstream trace, attempts;
        int retryIndex = 0;
        int attemptUpdates = 0;
        bool usedConstantFallback = false;
        const char* seedKind = "constant";
        if (publish && (stiIal || trench)) {
            trace.exceptions(std::ios::badbit | std::ios::failbit);
            trace.open(resolvePath(directory, outputCsv) + ".newton.csv", std::ios::trunc);
            trace << "supply_V,parent_supply_V,retry,seed,update,inner_V,update_error,"
                  << "scaled_device_rhs_inf,rhs_inf,current_A_per_um,load_residual_V\n";
            attempts.exceptions(std::ios::badbit | std::ios::failbit);
            attempts.open(resolvePath(directory, outputCsv) + ".attempts.csv", std::ios::trunc);
            attempts << "supply_V,parent_supply_V,step_V,accepted,retry,final_updates,total_updates,"
                     << "constant_fallback,next_step_V\n" << std::flush;
            control.attemptObserved = [&](const auto& event) {
                attempts << print(event.voltage) << ',' << print(state.supplyBias_V) << ','
                         << print(event.attemptedStep) << ',' << event.converged << ',' << event.retryCount << ','
                         << event.newtonIterations << ',' << attemptUpdates << ',' << usedConstantFallback << ','
                         << print(event.nextStepMagnitude) << '\n' << std::flush;
                if (trench && !event.converged)
                    std::cout << "TrenchGate retry at " << print(event.voltage)
                              << " V reason=" << result.failure
                              << " backward=" << print(result.linearBackwardError)
                              << " scaled_defect=" << print(result.scaledLinearDefect) << std::endl;
            };
            corrector.observeAcceptedUpdate = [&](const auto& point, const auto& update) {
                ++attemptUpdates;
                trace << print(point.supplyBias_V) << ',' << print(state.supplyBias_V) << ','
                      << retryIndex << ',' << seedKind << ',' << update.update << ','
                      << print(point.deviceBias_V) << ',' << print(update.updateError) << ','
                      << print(update.scaledResidualAfter) << ',' << print(update.residual.cwiseAbs().maxCoeff()) << ','
                      << print(update.current_A_per_um) << ',' << print(update.loadResidual_V) << '\n';
            };
        }
        std::optional<ExtendedPopulationState> previous;
        detail::runTypedDCSweepStepControl<long double>(control,
            [&](long double supply, long double stepSize, int retry) {
                retryIndex = retry;
                attemptUpdates = 0;
                seedKind = "constant";
                auto seed = state;
                seed.supplyBias_V = supply;
                if (circuitPredictor == "linear" && previous && !retry) {
                    const auto span = state.supplyBias_V - previous->supplyBias_V;
                    const auto ratio = span != 0.L ? (supply - state.supplyBias_V) / span : 0.L;
                    if (ratio > 0.L && ratio <= 4.L) {
                        try {
                            auto predicted = predictPopulation<long double>(
                                previous->coordinates, state.coordinates, ratio);
                            const auto predictedBias = state.deviceBias_V
                                + ratio * (state.deviceBias_V - previous->deviceBias_V);
                            if (predicted.allFinite() && std::isfinite(predictedBias)) {
                                seed.coordinates = std::move(predicted);
                                seed.deviceBias_V = predictedBias;
                                seedKind = "linear";
                            }
                        } catch (const std::domain_error&) {
                            // Keep the accepted state if the extrapolated population is invalid.
                        }
                    }
                }
                const auto solve = [&](const auto& initial) {
                    try {
                        return solveExtendedSeriesResistorNewton(initial, corrector, series, assembleCircuit, recoveryAssembly);
                    } catch (const std::runtime_error& error) {
                        ExtendedFixedBiasNewtonResult failure;
                        failure.failure = error.what();
                        return failure;
                    }
                };
                result = solve(seed);
                usedConstantFallback = !result.converged && std::string_view(seedKind) == "linear";
                if (usedConstantFallback) {
                    seedKind = "constant";
                    seed = state;
                    seed.supplyBias_V = supply;
                    result = solve(seed);
                }
                if (trace.is_open())
                    trace.flush();
                if (corrector.rhsGrowth) {
                    nlohmann::json report{{"supply_V", print(supply)}, {"updates", result.updates},
                        {"parent_supply_V", print(state.supplyBias_V)}, {"step_V", print(stepSize)},
                        {"retry", retry}, {"converged", result.converged}, {"failure_reason", result.failure},
                        {"mode", corrector.rhsGrowth->enforce ? "enforce" : "report"},
                        {"factor", print(corrector.rhsGrowth->factor)},
                        {"initial_norm", nullptr}, {"peak_norm", nullptr}, {"peak_ratio", nullptr},
                        {"first_exceeded_update", nullptr}};
                    if (const auto& growth = result.rhsGrowth) {
                        report["initial_norm"] = print(growth->initialNorm);
                        report["peak_norm"] = print(growth->peakNorm);
                        if (growth->initialNorm > 0)
                            report["peak_ratio"] = print(growth->peakNorm / growth->initialNorm);
                        if (growth->firstExceededUpdate)
                            report["first_exceeded_update"] = *growth->firstExceededUpdate;
                    }
                    std::cout << "extended80 rhs_growth " << report.dump() << '\n';
                }
                return detail::DCSweepStepAttemptResult{result.converged, result.updates};
            }, [&](const auto& event) {
                if (!event.converged) {
                    std::cout << "extended80 rejected " << print(event.voltage) << " V: " << result.failure
                              << " backward=" << print(result.linearBackwardError)
                              << " worst_row=" << result.worstLinearBackwardRow
                              << " scaled_defect=" << print(result.scaledLinearDefect) << std::endl;
                    return;
                }
                if (circuitPredictor == "linear")
                    previous = std::move(state);
                state = std::move(result.state);
                loadResidual = ArithmeticLoadLineResidual::evaluate(1.L, state.deviceBias_V,
                    series.direction * series.resistance_ohm_um, state.drainCurrent_A_per_um, state.supplyBias_V).voltage_V;
                recordAccepted(std::move(result.contactCurrents));
                reachedCurrent = std::abs(state.drainCurrent_A_per_um) >= currentLimit;
                std::cout << "extended80 accepted " << print(state.supplyBias_V)
                          << " V updates=" << result.updates << " load_V=" << print(loadResidual) << std::endl;
            });
        result.converged = !rows.empty() && (state.supplyBias_V == stop || reachedCurrent);
    }

    out.update({{"converged", result.converged}, {"coupled_converged", result.converged},
        {"coupled_updates", result.updates}, {"scaled_device_residual", result.scaledResidual},
        {"linear_defect_method", defectMethod},
        {"linear_backward_error", result.linearBackwardError}, {"scaled_linear_defect", result.scaledLinearDefect},
        {"raw_scaled_linear_defect", result.rawScaledLinearDefect},
        {"accepted_alpha", result.acceptedAlpha}, {"factored_dimension", result.factoredDimension},
        {"update_error", result.updateError.valid ? nlohmann::json(result.updateError.rms) : nlohmann::json()},
        {"potential_scale_exact_V", print(vt)},
        {"update_references", {{"digits", corrector.updateError.digits}, {"potential_V", print(corrector.updateError.potential_V)},
            {"electron_cm3", print(corrector.updateError.electron_cm3)}, {"hole_cm3", print(corrector.updateError.hole_cm3)}}},
        {"failure_reason", result.failure}});
    if (!rows.empty()) {
        const auto& drained = currents.at(currentContact);
        out["electron_current_A_per_um"] = drained[0];
        out["hole_current_A_per_um"] = -drained[1];
        out["total_current_A_per_um"] = state.drainCurrent_A_per_um;
    }
    if (!publish || rows.empty())
        return out;
    if (out.contains("vtk_fields_skipped") && !out["vtk_fields_skipped"].empty())
        std::cout << "vtk_fields_skipped " << out["vtk_fields_skipped"].dump() << '\n';
    if (nativeMetal)
        out["worst_linear_backward_row"] = result.worstLinearBackwardRow;
    if (inputHashes != stateInputProvenance(deck, directory) || deckHash != extendedStageFileHash(configFile) ||
        (nativeMetal && nativeMetalHash != extendedStageFileHash(nativeMetalPath)))
        throw std::runtime_error("Extended SLOT inputs changed during the stage");
    const auto archivePath = resolvePath(directory, outputArchive);
    const auto csvPath = resolvePath(directory, outputCsv);
    const auto pendingCsv = csvPath + ".extended80.pending";
    {
        std::ofstream csv(pendingCsv, std::ios::binary | std::ios::trunc);
        csv.exceptions(std::ios::badbit | std::ios::failbit);
        csv << "bias_V,outer_voltage_V,inner_voltage_V,current_contact,current_electron_A_per_um,"
               "current_hole_A_per_um,current_total_A_per_um,converged,iterations,load_line_residual_V";
        for (const auto& [name, pair] : currents)
            csv << ",contact_" << name << "_electron_A_per_um,contact_" << name
                << "_hole_A_per_um,contact_" << name << "_total_A_per_um";
        csv << '\n';
        for (const auto& row : rows) {
            for (std::size_t i = 0; i < row.size(); ++i)
                csv << (i ? "," : "") << row[i];
            csv << '\n';
        }
        csv.close();
    }
    try {
        writeExtendedPopulationArchive(archivePath, state, identity);
        std::filesystem::rename(pendingCsv, csvPath);
    } catch (...) {
        std::error_code ignored;
        std::filesystem::remove(pendingCsv, ignored);
        throw;
    }
    nlohmann::json voltages = nlohmann::json::object(), totals = nlohmann::json::object();
    for (const auto& contact : contacts) {
        const auto& pair = currents.at(contact.name);
        voltages[contact.name] = print(contact.name == currentContact ? state.deviceBias_V :
            (fixedProfile ? contactBias(contact) : 0.L));
        totals[contact.name] = print(pair[0] - pair[1]);
    }
    out["accepted_points"] = rows.size();
    out["points"] = rows.size();
#ifdef VELA_EXTENDED80_LINEAR
    out["extended80_linear"] = {{"panels_requested", linearScope.policy.panels},
                                {"eft_reuse_enabled", linearScope.policy.reuseEft},
                                {"x87_tiles", linearScope.panels.tiles},
                                {"memcpy_packs", linearScope.panels.packs},
                                {"eft_evaluations", linearScope.eftEvaluations},
                                {"eft_reuses", linearScope.eftReuses}};
#endif
    if (slotCandidate) {
        out["slot_bvds_p0"] = {{"assembly_threads", ialAssemblyThreads},
                              {"x87_tiles", linearScope.panels.tiles},
                              {"memcpy_packs", linearScope.panels.packs}};
    }
    out["accepted_extended80_state"] = {
        {"schema", "vela.extended80-stage-state.v1"}, {"role", "accepted"}, {"archive", outputArchive},
        {"archive_sha256", extendedStageFileHash(archivePath)}, {"csv_sha256", extendedStageFileHash(csvPath)},
        {"deck_sha256", deckHash}, {"accepted_points", rows.size()},
        {"node_count", problem.mesh.numNodes()}, {"mesh_sha256", identity.meshSha256},
        {"input_sha256", identity.inputSha256}, {"voltages_V", voltages}, {"currents_A_per_um", totals},
        {"outer_voltage_V", print(state.supplyBias_V)}};
    if (nativeMetal) {
        out["accepted_extended80_state"]["metal_node_count"] = state.metalFermiDrop_V.size();
        out["accepted_extended80_state"]["currents_A_per_um"][currentContact] = print(state.drainCurrent_A_per_um);
    }
    return out;
}

nlohmann::json checkExtendedInitialStage(const std::string& configFile)
{
    std::ifstream in(configFile);
    if (!in)
        throw std::invalid_argument("Cannot open the extended80 stage configuration");
    return runExtendedSlotStage(configFile, vela::canonicalizeDeck(nlohmann::json::parse(in)), false);
}
