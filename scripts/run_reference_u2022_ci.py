#!/usr/bin/env python3
"""Run the device reference numerical regressions through sd-sim."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

from check_sdevice_gate_contact_mapping import flatband_from_samples, read_vtu_potential
from close_singledevice_validation import closeout, load_comparison
from compare_genius_bjt_sentaurus_vela import compare_model
from run_schottky_reference_workflow import audit_kcl, audit_stage_b, compare_curves, read_csv
from sdevice_regression_outputs import require_final_tdr
from transportmodels_idvd_fixture import stage_transportmodels_inputs
from vela_sdevice.plt import read_plt_document


REFERENCE_ROOT = Path(__file__).resolve().parents[1] / "reference_tcad"
CASES = {
    "schottky_iv": "schottky_charon_sentaurus2018",
    "schottky_bank_rose": "schottky_charon_sentaurus2018",
    "schottky_bgn_partition": "schottky_charon_sentaurus2018",
    "bjt_m0": "genius_bjt_sentaurus2022",
    "bjt_m1": "genius_bjt_sentaurus2022",
    "bjtcurrentbc": "bjtcurrentbc_sentaurus2022",
    "gate_contacts": "gate_reference",
    "transportmodels_idvd": "transportmodels_sentaurus2022",
    "transportmodels_dg_idvd": "transportmodels_sentaurus2022",
    "transportmodels_idvg": "transportmodels_sentaurus2022",
    "transportmodels_dg_idvg": "transportmodels_sentaurus2022",
    "singledevice_idvg_linear": "singledevice_sentaurus2018",
}


def numerics_arguments(case, *, deep_off=False):
    """Reference controls belong to the requested measurement, independent of CMD filenames."""
    if deep_off and case != "transportmodels_idvg":
        raise ValueError("The deep-off control belongs to the classical gate sweep")
    if case in {"bjt_m0", "bjt_m1", "bjtcurrentbc"}:
        controls = [] if case == "bjt_m1" else ["--bipolar-population"]
        return [*controls, "--population-linear-defect", "eft"]
    if case in {"transportmodels_idvd", "transportmodels_idvg",
                "transportmodels_dg_idvd", "transportmodels_dg_idvg"}:
        return ["--mos-box-transport"] + (["--compensated-population"] if deep_off else [])
    if case == "singledevice_idvg_linear":
        return ["--mos-box-transport", "--dg-interface", "0.0201099255", "2.596802987", "2.596802987"]
    return []


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, payload):
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def verify_inputs(fixture):
    manifest = read_json(fixture / "manifest.json")
    for name, expected in manifest["files_sha256_lf"].items():
        data = (fixture / name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Reference input checksum mismatch: {fixture / name}")


def stage_inputs(fixture, output, stem, grid, *, parameter="models.par"):
    output.mkdir()
    for name in (stem + ".cmd", parameter):
        shutil.copyfile(fixture / name, output / name)
    for path in grid:
        shutil.copyfile(path, output / path.name)


def run_sdevice(launcher, output, stem, env, report, *, final_only=False, deep_off=False):
    command = [str(launcher), "--physical-constants-profile", "sentaurus_u2022_12",
               "--threads", "1", "--exit-on-failure", "-q",
               *numerics_arguments(report["case"], deep_off=deep_off)]
    if report.get("solver_via_cli"):
        command.extend(("--linear-solver", report["linear_solver"]))
    if coupling := report.get("dg_coupling"):
        command.extend(("--dg-coupling", coupling))
    # These qualified TDX datasets report net and species fields independently.
    # Keep the original donor/acceptor import used by the published baselines.
    if report["case"] in {"bjtcurrentbc", "singledevice_idvg_linear"}:
        command.extend(["--doping-mode", "reported"])
    if report["case"] in {"schottky_iv", "schottky_bank_rose", "schottky_bgn_partition", "bjt_m1"}:
        command.extend(["--diagnostic", "terminal-balance"])
    if report["case"] == "schottky_bank_rose":
        command.extend(["--diagnostic", "solver-history"])
    if final_only:
        command.append("--plot-final-only")
    if report.get("vtu_ascii"):
        command.append("--vtu-ascii")
    if tdr_format := report.get("tdr_format"):
        command.extend(("--tdr-format", tdr_format))
    log_path = output / "sd-sim.log"
    started = time.monotonic()
    with log_path.open("wb") as log:
        result = subprocess.run([*command, stem + ".cmd"], cwd=output, env=env,
                                stdout=log, stderr=subprocess.STDOUT)
    run = output / (stem + "_vela")
    status_path = run / "run_manifest.json"
    status = read_json(status_path) if status_path.is_file() else {}
    entry = {"deck": stem, "exit_code": result.returncode,
             "seconds": time.monotonic() - started, "stages": status.get("stages", [])}
    report["runs"].append(entry)
    if result.returncode != 0:
        tail = "\n".join(log_path.read_text(errors="replace").splitlines()[-12:])
        raise RuntimeError(f"{stem}: sd-sim failed. See {log_path}\n{tail}")
    plan = read_json(run / "stage_plan.json")["stages"]
    if (status["exit_code"] != 0 or len(status["stages"]) != len(plan)
            or not all(stage["goal_reached"] and stage["runner_exit_code"] == 0
                       and stage["accepted_points"] > 0 for stage in status["stages"])
            or not all((run / stage["output_state"]).is_file() for stage in plan)):
        raise RuntimeError(f"{stem}: incomplete sd-sim stage sequence")
    if report.get("solver_via_cli"):
        expected = report["linear_solver"]
        selection = status["linear_solver"]
        entry["linear_solver"] = selection
        entry["cmd_sha256"] = status["sha256"]
        if (selection["source"] != "cli" or selection["backend"] != expected
                or selection["environment"] != env["VELA_LINEAR_SOLVER"]):
            raise RuntimeError(f"{stem}: unexpected solver selection {selection}")
        for stage in status["stages"]:
            trace = stage["linear_solve_trace"]
            if (trace["status"] != "matches_override" or set(trace["completed"]) != {expected}
                    or trace["completed"][expected] <= 0):
                raise RuntimeError(f"{stem}: missing or unexpected solver dispatch {trace}")
    if tdr_format:
        entry["tdr_output"] = require_final_tdr(status)
    return run, plan


def gate_cases(launcher, fixture, output, env, report):
    reference = read_json(fixture.parent / "source/wp14_gate_inputs.json")
    grid = [fixture / f"gate_msh.{ext}" for ext in ("grd", "dat")]
    results = {}
    report["flatband"] = results
    for case in ("barrier_zero", "barrier_positive", "barrier_negative",
                 "workfunction", "workfunction_zero"):
        stem = case + "_sdevice"
        work = output / case
        stage_inputs(fixture, work, stem, grid)
        run, plan = run_sdevice(launcher, work, stem, env, report)
        nodes = read_json(run / "mesh.json")["nodes"]
        silicon_top = reference["geometry_um"]["silicon_thickness"]
        interface = [row["id"] for row in nodes if math.isclose(row["y"], silicon_top, abs_tol=1e-12)]
        substrate = [row["id"] for row in nodes if math.isclose(row["y"], 0.0, abs_tol=1e-12)]
        if not interface or not substrate:
            raise ValueError("Gate mesh has no silicon interface or substrate probe")
        [series] = plan[-1]["vtu_write"]["series"]
        spec = reference["variants"][case]
        if len(series["t"]) != spec["samples"]:
            raise ValueError(f"{case}: incorrect number of requested field snapshots")
        lo, hi = spec["scan_biases_V"]
        samples = {}
        for index, t in enumerate(series["t"], start=series["global_index_start"]):
            path = work / series["pattern"].replace("NNNN", f"{index:04d}")
            bias, potential = read_vtu_potential(path)
            if (not math.isclose(bias, lo + (hi - lo) * t, abs_tol=1e-9)
                    or len(potential) != len(nodes) or not all(map(math.isfinite, potential))):
                raise ValueError(f"{path.name}: incorrect bias or invalid potential")
            samples[bias] = (math.fsum(potential[i] for i in interface) / len(interface)
                             - math.fsum(potential[i] for i in substrate) / len(substrate))
        if len(samples) != spec["samples"] or not samples[min(samples)] < 0 < samples[max(samples)]:
            raise ValueError(f"{case}: scan does not bracket flat band")
        measured = flatband_from_samples(samples)
        expected = spec["expected_flatband_V"]
        results[case] = {"measured_V": measured, "expected_V": expected,
                         "error_V": measured - expected, "samples": len(samples),
                         "surface_minus_bulk_V": samples}
    zero_barrier = results["barrier_zero"]["measured_V"]
    expected_shifts = (
        ("barrier_shift_V", "barrier_positive", 0.55),
        ("negative_barrier_shift_V", "barrier_negative", -0.30),
        ("zero_workfunction_shift_V", "workfunction_zero", 0.0),
    )
    for field, case, _ in expected_shifts:
        report[field] = results[case]["measured_V"] - zero_barrier
    return (all(abs(report[field] - target) <= 1e-3 for field, _, target in expected_shifts)
            and all(abs(row["error_V"]) <= 1e-3 for row in results.values()))


def schottky_gates(fixture, run, stage, report, *, reference_name="sentaurus_reference.csv"):
    curve_path = run / stage["csv"]
    rows = [row for row in read_csv(curve_path) if row["converged"] == "1"]
    points = [
        {key: float(row[key]) for key in ("bias_V", "current_total_A_per_um")}
        for row in rows
    ]
    curve = compare_curves(points, fixture / reference_name, threshold_dex=0.02)
    branch = audit_stage_b(rows)
    components = audit_kcl(rows)
    terminals = {}
    for row in read_csv(curve_path.with_name(curve_path.stem + "_terminal_balance.csv")):
        if row["converged"] == "1":
            bias = float(row["bias_V"])
            terminals.setdefault(bias, {})[row["contact"]] = float(row["current_total_A_per_um"])
    port_kcl = []
    for target in (0.0, 0.4, 1.0):
        bias = min(terminals, key=lambda value: abs(value - target))
        currents = terminals[bias]
        if currents.keys() != {"anode", "cathode"} or not all(map(math.isfinite, currents.values())):
            raise ValueError(f"Missing or invalid terminal currents at {bias} V")
        absolute = abs(math.fsum(currents.values()))
        relative = absolute / max(max(map(abs, currents.values())), 1e-300)
        port_kcl.append({
            "target_V": target, "bias_V": bias, "currents_A_per_um": currents,
            "absolute_A_per_um": absolute, "relative": relative,
            "passed": absolute <= 1e-14 or relative <= 0.01,
        })
    report.update(curve=curve, monotonic=branch, components=components, port_kcl=port_kcl)
    return all(gate["status"] == "pass" for gate in (curve, branch, components)) and all(
        point["passed"] for point in port_kcl
    )


def schottky_bank_rose_gate(fixture, run, stage, report):
    solver = read_json(run / stage["deck"])["solver"]
    if solver.get("bank_rose") != {"enabled": True, "not_damped": 0}:
        raise ValueError("The Schottky sweep must map the explicit NotDamped=0 control")
    path = run / (Path(stage["csv"]).stem + "_newton_iterations.csv")
    active = [r for r in read_csv(path) if r["event"] == "population_bank_rose"]
    damped = [float(r["damping"]) for r in active
              if r["line_search_accepted"] == "1" and 0 < float(r["damping"]) < 1]
    bias_keys = {round(float(r["bias_V"]), 12) for r in read_csv(run / stage["csv"])
                 if r["converged"] == "1"}
    reference_biases = [float(r["bias_V"]) for r in read_csv(fixture / "sentaurus_reference.csv")]
    matched = sum(round(bias, 12) in bias_keys for bias in reference_biases)
    report["bank_rose"] = {"active_updates": len(active), "damped_updates": len(damped),
                           "minimum_accepted_alpha": min(damped, default=None),
                           "matched_biases": matched, "required_biases": len(reference_biases)}
    return bool(damped) and matched == len(reference_biases)


def schottky_bgn_partition_gates(launcher, fixture, output, env, report):
    stem = "schottky_n_des"
    grid = [REFERENCE_ROOT / "sdevice_check_only" / f"schottky_n_msh.{ext}" for ext in ("grd", "dat")]
    cases = report["bgn_partition"] = {}
    for fraction, expected_psi in ((0, -0.188785970671752), (1, -0.043726038369063)):
        work = output / f"chi{fraction}"
        stage_inputs(fixture, work, stem, grid)
        cmd = work / f"{stem}.cmd"
        text = cmd.read_text(encoding="ascii")
        text = text.replace("Physics {", "Physics {\n  EffectiveIntrinsicDensity(BandGapNarrowing(BennettWilson))", 1)
        cmd.write_text(text, encoding="ascii")
        (work / "models.par").write_text(
            f"Bandgap {{\n Bgn2Chi={fraction}\n}}\nBennett {{\n Ebgn=0.00684\n Nref=1e14\n}}\n", encoding="ascii")

        run, (equilibrium, sweep) = run_sdevice(launcher, work, stem, env, report, final_only=True)
        material, = read_json(run / "materials.json")["materials"]
        if material.get("schottky_bgn_to_affinity") != fraction:
            raise ValueError(f"{stem}: expected Bennett-Wilson Bgn2Chi={fraction}")
        zero, = run.glob(f'{Path(equilibrium["csv"]).stem}_*_0V.vtu')
        bias, potential = read_vtu_potential(zero)
        anode, = (c for c in read_json(run / "mesh.json")["contacts"] if c["name"] == "anode")
        error = max(abs(potential[i] - expected_psi) for i in anode["node_ids"])
        case = cases[str(fraction)] = {"expected_anode_potential_V": expected_psi,
                                      "max_anode_potential_error_V": error}
        curve_pass = schottky_gates(fixture, run, sweep, case,
                                    reference_name=f"sentaurus_bennett_chi{fraction}.csv")
        case["passed"] = curve_pass and bias == 0. and error <= 1e-4 and case["curve"]["one_volt"]["relative_error"] <= 1e-3
    return all(case["passed"] for case in cases.values())


def bjt_gates(fixture, run, stage, report, *, model):
    curve_path = run / stage["csv"]
    contract = read_json(fixture.parent / "contracts" / "comparison_thresholds.json")
    parity = contract["wp3_wp5_vela_comparison"]["numerical_parity"]
    reference = (fixture.parent / "reference_curves" / "bjt_m0_output.csv"
                 if model == "M0" else fixture / "sentaurus_reference.csv")
    points, summary = compare_model(
        model, reference, curve_path.with_name(curve_path.stem + "_terminal_balance.csv"),
        tuple(parity["active_region_VCE_range_V"]), parity["models"][model],
    )
    if model == "M0":
        terminal_keys = ("vela_Ic_A_per_um", "vela_Ib_A_per_um", "vela_Ie_A_per_um")
        summary["all_terminal_currents_finite"] = all(
            math.isfinite(point[key]) for point in points for key in terminal_keys
        )
        lo, hi = parity["active_region_VCE_range_V"]
        summary["active_region_current_signs_pass"] = all(
            point["vela_Ic_A_per_um"] > 0 and point["vela_Ib_A_per_um"] > 0 and point["vela_Ie_A_per_um"] < 0
            for point in points if lo <= point["VCE_V"] <= hi
        )
    with (run.parent / "comparison.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(points[0]))
        writer.writeheader()
        writer.writerows(points)
    report["comparison"] = summary
    if model == "M0":
        return (summary["operational_pass"] and summary["all_terminal_currents_finite"]
                and summary["active_region_current_signs_pass"])
    return summary["operational_pass"] and summary["numerical_parity_gate"]["pass"]


def bjtcurrentbc_gates(launcher, fixture, output, env, report):
    stem = "bjtcurrentbc_des"
    work = output / "inputs"
    stage_inputs(fixture, work, stem, [fixture / "bjt.grd", fixture / "bjt.dat"])
    run, plan = run_sdevice(launcher, work, stem, env, report, final_only=True)
    expected = {"contact": "base", "value_A_per_um": 1e-8}
    actual = [(stage["sweep"]["contact"], stage["sweep"]["mode"]) for stage in plan[1:]]
    if (plan[0]["kind"] != "equilibrium" or actual != [("base", "voltage"), ("base", "current"),
                                                       ("collector", "voltage")]
            or plan[2]["sweep"]["stop_current_A_per_um"] != expected["value_A_per_um"]
            or plan[3].get("fixed_contact_current") != expected
            or plan[3]["input_state"] != plan[2]["output_state"]):
        raise ValueError(f"Unexpected BJTcurrentBC stage contract: {actual}")
    for stage in plan:
        deck = read_json(run / stage["deck"])
        solver = deck["solver"]
        if (deck.get("format_version") != 2 or solver.get("state_variables") != "potential_density"
                or solver.get("primary_variable_coordinates") != "unit"):
            raise ValueError(f"Unexpected BJTcurrentBC Newton coordinates in {stage['deck']}")
        if stage["index"] in (1, 3):
            sweep = deck["sweep"]
            span = 0.5 if stage["index"] == 1 else 1.0
            expected_steps = {"initial_step": 0.01 * span, "min_step": 1e-6 * span,
                              "max_step": 0.2 * span, "growth_factor": 1.3, "shrink_factor": 0.5,
                              "step_growth_mode": "newton_iterations", "stop_below_minimum_step": True,
                              "preserve_step_after_output_clip": True}
            if any(sweep.get(key) != value for key, value in expected_steps.items()):
                raise ValueError(f"Unexpected BJTcurrentBC voltage stepping in {stage['deck']}")
        mobility = solver["mobility"]
        if (mobility["model"] != "masetti_field"
                or mobility.get("high_field_driving_force") != "quasi_fermi_gradient"
                or mobility.get("high_field_gradient_discretization") != "element_box_vertex"
                or mobility.get("edge_averaging") != "element_box"
                or mobility.get("contact_electric_field_fallback") is not True):
            raise ValueError(f"Unexpected BJTcurrentBC mobility in {stage['deck']}")
    with (fixture / "sentaurus_reference.csv").open(newline="", encoding="ascii") as stream:
        reference = [{name: float(value) for name, value in row.items()} for row in csv.DictReader(stream)]
    bias_points = [index / 20 for index in range(21)]
    _, rows = read_plt_document((work / plan[-1]["current_file"]).read_text(encoding="ascii"))
    if len(reference) != len(bias_points) or len(rows) != len(bias_points):
        raise ValueError("Expected all 21 requested BJTcurrentBC output points")
    errors = []
    for bias, native, vela in zip(bias_points, reference, rows):
        if (abs(native["collector_V"] - bias) > 1e-12
                or abs(vela["collector"]["inner_voltage_V"] - bias) > 1e-12
                or abs(vela["emitter"]["inner_voltage_V"]) > 1e-12):
            raise ValueError(f"Unexpected BJTcurrentBC terminal bias at {bias:g} V")
        ib, ic, ie = (vela[name]["total_current_A_per_um"] for name in ("base", "collector", "emitter"))
        target = expected["value_A_per_um"]
        errors.append({
            "collector_V": bias,
            "native_base_V": native["base_V"],
            "vela_base_V": vela["base"]["inner_voltage_V"],
            "native_base_A_per_um": native["base_A_per_um"],
            "vela_base_A_per_um": ib,
            "native_collector_A_per_um": native["collector_A_per_um"],
            "vela_collector_A_per_um": ic,
            "native_emitter_A_per_um": native["emitter_A_per_um"],
            "vela_emitter_A_per_um": ie,
            "base_tracking_error_A_per_um": abs(ib - target),
            "base_voltage_error_V": abs(vela["base"]["inner_voltage_V"] - native["base_V"]),
            "collector_current_error_A_per_um": abs(ic - native["collector_A_per_um"]),
            "collector_current_error_fraction": abs(ic - native["collector_A_per_um"])
                / max(abs(native["collector_A_per_um"]), target),
            "emitter_current_error_fraction": abs(ie - native["emitter_A_per_um"])
                / max(abs(native["emitter_A_per_um"]), target),
            "kcl_A_per_um": abs(math.fsum((ib, ic, ie))),
        })
    limits = {
        "base_tracking_error_A_per_um": 1e-12,
        "base_voltage_error_V": 5e-3,
        "collector_current_error_fraction": 0.05,
        "emitter_current_error_fraction": 0.05,
        "kcl_A_per_um": 1e-11,
    }
    maximum = {name: max(row[name] for row in errors) for name in limits}
    report["comparison"] = {"points": len(errors), "limits": limits, "maximum": maximum}
    with (output / "comparison.csv").open("w", newline="", encoding="ascii") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(errors[0]))
        writer.writeheader()
        writer.writerows(errors)
    return all(maximum[name] <= limit for name, limit in limits.items())


def transportmodels_idvd_gates(launcher, fixture, output, env, report, *, density_gradient=False):
    work = output / "inputs"
    stem = "pp13_des" if density_gradient else "pp12_des"
    stage_transportmodels_inputs(fixture, work, stem)
    run, plan = run_sdevice(launcher, work, stem, env, report, final_only=True)
    contract = read_json(fixture.parent / "vela/contracts/transportmodels_dd_dg_sentaurus2022_v1.json")
    equilibrium, sweep_stage = plan
    biases = {"gate": 1.0, "drain": 0.0, "source": 0.0, "substrate": 0.0}
    if (equilibrium["kind"] != "equilibrium"
            or equilibrium["electrode_voltages_start_V"] != biases
            or sweep_stage["electrode_voltages_goal_V"] != {**biases, "drain": 2.0}
            or sweep_stage["sweep"]["contact"] != "drain"
            or sweep_stage["input_state"] != equilibrium["output_state"]):
        raise ValueError("Unexpected TransportModels equilibrium or sweep")
    coordinates = ({"state_variables": "potential_quasi_fermi", "quasi_fermi_reference": "contact_basin"}
                   if density_gradient else {"state_variables": "potential_density", "primary_variable_coordinates": "unit"})
    max_iter = 80 if density_gradient else 20
    for stage in plan:
        solver = read_json(run / stage["deck"])["solver"]
        expected = {**coordinates, "max_iter": max_iter, "temperature_K": 300.0}
        if any(solver.get(key) != value for key, value in expected.items()):
            raise ValueError(f"Unexpected TransportModels solver settings in {stage['deck']}")
        if density_gradient:
            quantum = solver.get("electron_quantum_potential", {})
            required = ("enabled", "include_insulators", "global_discretization", "coefficient_mass_ratio",
                        "outer_absolute_tolerance_V", "outer_max_iterations", "max_iterations")
            if any(quantum.get(key) != contract["dg_quantum_contract"][key] for key in required):
                raise ValueError(f"Unexpected density-gradient settings in {stage['deck']}")
    poisson = read_json(run / "stage00_poisson_initialization.json")
    if poisson["max_iter"] != 100 or not poisson["converged"]:
        raise ValueError("TransportModels Poisson initialization did not match the CMD budget")
    sweep = read_json(run / sweep_stage["deck"])["sweep"]
    controls = {
        "initial_step": 0.002, "min_step": 0.00002, "max_step": 2.0,
        "growth_factor": 2.0, "shrink_factor": 0.5,
        "step_growth_mode": "newton_iterations", "stop_below_minimum_step": True,
        "preserve_step_after_output_clip": True,
    }
    if (any(sweep.get(key) != value for key, value in controls.items())
            or sweep["continuation"]["predictor"]["mode"] != "linear"):
        raise ValueError("Unexpected TransportModels Quasistationary controls")
    report["sweep_controls"] = {**controls, "predictor": "linear"}

    contacts, samples = read_plt_document(
        (work / sweep_stage["current_file"]).read_text(encoding="utf-8"))
    reference_name = "sentaurus_dg_idvd_reference.csv" if density_gradient else "sentaurus_reference.csv"
    reference = read_csv(fixture / reference_name)
    targets = contract["bias_contract"]["idvd"]["drain_bias_V"]
    if (set(contacts) != biases.keys() or len(samples) != len(targets)
            or [float(row["bias_V"]) for row in reference] != targets):
        raise ValueError("Expected 21 measured TransportModels CurrentPlot points and all four contacts")

    comparison = []
    for bias, sample, oracle in zip(targets, samples, reference):
        expected_voltages = {**biases, "drain": bias}
        if any(not math.isclose(sample[name]["outer_voltage_V"], voltage, rel_tol=0, abs_tol=1e-12)
               for name, voltage in expected_voltages.items()):
            raise ValueError(f"Incorrect electrode voltage at target Vd={bias:g} V")
        currents = {name: sample[name]["total_current_A_per_um"] for name in contacts}
        native = float(oracle["drain_A_per_um"])
        measured = currents["drain"]
        comparison.append({
            "bias_V": bias, "vela_A_per_um": measured, "sentaurus_A_per_um": native,
            "relative_error": abs(measured - native) / abs(native) if bias > 0 else None,
            "kcl_residual_A_per_um": math.fsum(currents.values()),
        })
    with (output / "comparison.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(comparison[0]))
        writer.writeheader()
        writer.writerows(comparison)
    limits = contract["acceptance"]
    max_error = max(row["relative_error"] for row in comparison[1:])
    end_error = comparison[-1]["relative_error"]
    report["comparison"] = {
        "points": len(comparison),
        "max_relative_error": max_error, "endpoint_relative_error": end_error,
        "zero_bias_drain_A_per_um": comparison[0]["vela_A_per_um"],
        "max_abs_kcl_residual_A_per_um": max(abs(row["kcl_residual_A_per_um"]) for row in comparison),
    }
    if density_gradient:
        qualify_density_gradient(run, plan, report)
    branch = "DG" if density_gradient else "DD"
    print(f"{branch} Id-Vd max error: {max_error:.3%}, at 2 V: {end_error:.3%}", flush=True)
    return (max_error <= limits["idvd_max_absolute_relative_error"]
            and end_error <= limits["idvd_2V_max_absolute_relative_error"])


def qualify_density_gradient(run, plan, report):
    from state_archive import inspect

    node_count = len(read_json(run / "mesh.json")["nodes"])
    potentials = []
    report["electron_quantum_potential"] = []
    monolithic = report.get("dg_coupling") == "monolithic_box"
    for stage in plan:
        solver = read_json(run / stage["deck"])["solver"]
        coupling = solver["electron_quantum_potential"].get("coupling_mode", "outer")
        if coupling != ("monolithic_box" if monolithic else "outer"):
            raise ValueError(f"Incorrect DG coupling mode in {stage['deck']}: {coupling}")
        points = [row for row in read_csv(run / stage["csv"]) if row["converged"] == "1"]
        if not points or any(not row["newton_convergence_reason"].endswith("+electron_density_gradient")
                            for row in points):
            raise ValueError("Expected self-consistent density-gradient convergence at every accepted point")
        if monolithic and any(row["newton_convergence_reason"] !=
                              "four_field_dg_newton+electron_density_gradient" for row in points):
            raise ValueError("Expected four-field Newton convergence at every accepted point")
        fields, metadata = inspect(run / stage["output_state"])
        values = fields.get("electron_quantum_potential_V")
        contact = stage.get("sweep", {}).get("contact", "drain")
        bias = (stage["electrode_voltages_goal_V"][contact] if "sweep" in stage
                else float(points[-1]["bias_V"]))
        if (values is None or len(values) != node_count or not all(math.isfinite(v) for v in values)
                or not any(values) or not math.isclose(metadata["bias_V"], bias, abs_tol=1e-12)):
            raise ValueError(f"Missing or inconsistent quantum state at {contact}={bias:g} V")
        potentials.append(values)
        report["electron_quantum_potential"].append({
            f"{contact}_bias_V": bias, "nodes": node_count, "accepted_dg_points": len(points),
            "minimum_V": float(min(values)), "maximum_V": float(max(values)),
        })
    change = max(abs(a - b) for a, b in zip(potentials[0], potentials[-1], strict=True))
    if change <= 0:
        raise ValueError("The electron quantum potential did not respond to the applied bias")
    report["max_quantum_potential_change_V"] = float(change)


def transportmodels_idvg_samples(launcher, fixture, work, env, report, bias_contract, *,
                                 density_gradient=False, deep_off=False):
    stem = "pp7_des" if density_gradient else "pp6_des"
    stage_transportmodels_inputs(fixture, work, stem)
    targets = bias_contract["gate_bias_V"]
    gate_span = targets[-1] - targets[0]
    if deep_off:
        targets = targets[:3]
        # Preserve the absolute initial/minimum step on the shortened ramp.
        factor = gate_span / (targets[-1] - targets[0])
        deck = (work / f"{stem}.cmd").read_text(encoding="utf-8")
        replacements = {
            "InitialStep=1e-3 MinStep=1e-5 MaxStep=1":
                f"InitialStep={1e-3 * factor:g} MinStep={1e-5 * factor:g} MaxStep=1",
            'Goal{ Name="gate" Voltage= 2.2 }': f'Goal{{ Name="gate" Voltage= {targets[-1]:g} }}',
            "Intervals=20": f"Intervals={len(targets)-1}",
        }
        for old, new in replacements.items():
            if deck.count(old) != 1:
                raise ValueError("The staged Id-Vg CMD no longer matches the deep-off sweep controls")
            deck = deck.replace(old, new)
        stem = "pp6_deep_off"
        (work / f"{stem}.cmd").write_text(deck, encoding="utf-8")

    run, plan = run_sdevice(launcher, work, stem, env, report, final_only=True, deep_off=deep_off)
    equilibrium, drain_stage, gate_stage = plan
    initial = {"gate": targets[0], "drain": 0.0, "source": 0.0, "substrate": 0.0}
    drain_goal = {**initial, "drain": bias_contract["drain_bias_V"]}
    if equilibrium["kind"] != "equilibrium" or equilibrium["electrode_voltages_start_V"] != initial:
        raise ValueError("Expected cold equilibrium at Vg=-1 V and Vd=0 V")

    coordinates = ({"state_variables": "potential_quasi_fermi", "quasi_fermi_reference": "contact_basin"}
                   if density_gradient else
                   {"state_variables": "potential_density", "primary_variable_coordinates": "unit",
                    "quasi_fermi_reference": "none"})
    for index, stage in enumerate(plan):
        deck = read_json(run / stage["deck"])
        solver = deck["solver"]
        expected = {**coordinates, "max_iter": 80 if density_gradient else 20, "temperature_K": 300.0}
        if any(solver.get(key) != value for key, value in expected.items()):
            raise ValueError(f"Unexpected TransportModels solver settings in {stage['deck']}")
        if not density_gradient:
            if deck.get("format_version") != 2 and deck.get("scaling", {}).get("mode") != "unit_scaling":
                raise ValueError(f"Expected Unit scaling in {stage['deck']}")
            if solver.get("compensated_population_state", False) != deep_off:
                raise ValueError(f"Unexpected TransportModels population precision in {stage['deck']}")
        if density_gradient:
            quantum = solver.get("electron_quantum_potential", {})
            if (not quantum.get("enabled") or not quantum.get("include_insulators")
                    or quantum.get("global_discretization") != "sentaurus_box"):
                raise ValueError(f"Unexpected TransportModels DG settings in {stage['deck']}")
        if index and stage["input_state"] != plan[index-1]["output_state"]:
            raise ValueError("TransportModels stages must consume their preceding state")
    poisson = read_json(run / "stage00_poisson_initialization.json")
    if poisson["max_iter"] != 100 or not poisson["converged"]:
        raise ValueError("TransportModels Poisson initialization did not match the CMD budget")

    controls = report.setdefault("sweep_controls", {})[stem] = {}
    for stage, contact, start, goal, initial_step in (
            (drain_stage, "drain", initial, drain_goal, 0.01),
            (gate_stage, "gate", drain_goal, {**drain_goal, "gate": targets[-1]}, 0.001)):
        if (stage["kind"] != "sweep" or stage["sweep"]["contact"] != contact
                or stage["electrode_voltages_start_V"] != start or stage["electrode_voltages_goal_V"] != goal):
            raise ValueError(f"Unexpected TransportModels {contact} sweep")
        span = gate_span if contact == "gate" else goal[contact] - start[contact]
        numeric = {"initial_step": initial_step * span, "min_step": 1e-5 * span,
                   "max_step": goal[contact] - start[contact],
                   "growth_factor": 2.0, "shrink_factor": 0.5}
        sweep = read_json(run / stage["deck"])["sweep"]
        discrete = {"step_growth_mode": "newton_iterations", "stop_below_minimum_step": True,
                    "preserve_step_after_output_clip": True}
        predictor = sweep["continuation"]["predictor"]["mode"]
        if (any(not math.isclose(sweep[key], value, rel_tol=1e-12) for key, value in numeric.items())
                or any(sweep.get(key) != value for key, value in discrete.items()) or predictor != "linear"):
            raise ValueError(f"Unexpected Quasistationary controls in {stage['deck']}")
        controls[contact] = {**numeric, **discrete, "predictor": predictor}

    contacts, samples = read_plt_document((work / gate_stage["current_file"]).read_text(encoding="utf-8"))
    if set(contacts) != initial.keys() or len(samples) != len(targets):
        raise ValueError(f"Expected {len(targets)} measured CurrentPlot points and all four contacts in {stem}")
    for bias, sample in zip(targets, samples):
        if any(not math.isclose(sample[name]["outer_voltage_V"], voltage, rel_tol=0, abs_tol=1e-12)
               for name, voltage in {**drain_goal, "gate": bias}.items()):
            raise ValueError(f"Incorrect electrode voltage at target Vg={bias:g} V in {stem}")
    if density_gradient:
        qualify_density_gradient(run, plan, report)
    return contacts, samples


def transportmodels_idvg_gates(launcher, fixture, output, env, report, *, density_gradient=False):
    contract = read_json(fixture.parent / "vela/contracts/transportmodels_dd_dg_sentaurus2022_v1.json")
    bias_contract = contract["bias_contract"]["idvg"]
    targets = bias_contract["gate_bias_V"]
    name = "sentaurus_dg_idvg_reference.csv" if density_gradient else "sentaurus_idvg_reference.csv"
    reference = read_csv(fixture / name)
    if [float(row["bias_V"]) for row in reference] != targets:
        raise ValueError("Expected the 21 native TransportModels Id-Vg biases")
    contacts, full_sweep = transportmodels_idvg_samples(
        launcher, fixture, output / "inputs", env, report, bias_contract, density_gradient=density_gradient)
    samples = full_sweep
    if not density_gradient:
        _, deep = transportmodels_idvg_samples(
            launcher, fixture, output / "deep_off_inputs", env, report, bias_contract, deep_off=True)
        samples = deep + full_sweep[len(deep):]
    limits = contract["acceptance"]
    comparison = []
    for index, (bias, sample, oracle) in enumerate(zip(targets, samples, reference, strict=True)):
        currents = {name: sample[name]["total_current_A_per_um"] for name in contacts}
        full_current = full_sweep[index]["drain"]["total_current_A_per_um"]
        if not all(math.isfinite(value) for value in (*currents.values(), full_current)):
            raise ValueError(f"Nonfinite current at target Vg={bias:g} V")
        native = float(oracle["drain_A_per_um"])
        measured = currents["drain"]
        kcl = math.fsum(currents.values())
        ratio = measured / abs(kcl) if kcl else None
        log_error = abs(math.log10(measured / native)) if measured > 0 else None
        relative_error = abs(measured / native - 1)
        regime = "deep_off" if index < 3 else "transition" if index < 8 else "on"
        if regime == "on":
            passed = relative_error <= limits["idvg_on_max_absolute_relative_error"]
        else:
            passed = log_error is not None and log_error <= limits["idvg_transition_max_absolute_log_error_dex"]
            if regime == "deep_off":
                passed = passed and (ratio is None or ratio >= limits["deep_off_min_id_to_kcl_ratio"])
        comparison.append({
            "bias_V": bias, "regime": regime,
            "coordinate_mode": ("contact_basin" if density_gradient else
                                "compensated_population" if index < 3 else "population"),
            "vela_A_per_um": measured, "sentaurus_A_per_um": native,
            **({} if density_gradient else {"population_drain_A_per_um": full_current}),
            "relative_error": relative_error, "log_error_dex": log_error, "kcl_residual_A_per_um": kcl,
            "drain_to_abs_kcl_ratio": ratio, "pass": passed,
        })
    with (output / "comparison.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(comparison[0]))
        writer.writeheader()
        writer.writerows(comparison)
    report["comparison"] = {
        "points": len(comparison), "failed_biases_V": [row["bias_V"] for row in comparison if not row["pass"]],
        "max_on_relative_error": max(row["relative_error"] for row in comparison if row["regime"] == "on"),
        "max_abs_kcl_residual_A_per_um": max(abs(row["kcl_residual_A_per_um"]) for row in comparison),
    }
    return not report["comparison"]["failed_biases_V"]


def compare_singledevice_branch(inputs, gate, oracle, point_count, prebiased, path):
    contacts, samples = read_plt_document((inputs / gate["current_file"]).read_text(encoding="utf-8"))
    if set(contacts) != prebiased.keys() or len(samples) != len(oracle) or len(oracle) != point_count:
        raise ValueError("Expected 21 SingleDevice CurrentPlot biases and all four contacts")

    comparison = []
    for sample, expected in zip(samples, oracle, strict=True):
        bias = float(expected["bias_V"])
        if any(not math.isclose(sample[name]["outer_voltage_V"], voltage, rel_tol=0, abs_tol=1e-12)
               for name, voltage in {**prebiased, "gate": bias}.items()):
            raise ValueError(f"Incorrect electrode voltage at target Vgs={bias:g} V")
        currents = [sample[name]["total_current_A_per_um"] for name in contacts]
        current = sample["drain"]["total_current_A_per_um"]
        if not all(map(math.isfinite, currents)) or current <= 0.0:
            raise ValueError(f"Invalid terminal currents at Vgs={bias:g} V")
        residual = abs(math.fsum(currents))
        comparison.append({
            "gate_voltage_V": bias, "sentaurus_current_A_per_um": float(expected["current_total"]),
            "vela_current_A_per_um": current, "abs_kcl_residual_A_per_um": residual,
            "relative_kcl_residual": residual / current,
        })
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(comparison[0]))
        writer.writeheader()
        writer.writerows(comparison)

    return load_comparison(path), (comparison[0], comparison[6], comparison[-1])


def singledevice_idvg_gates(launcher, fixture, output, env, report):
    from state_archive import inspect

    stem = "singledevice_idvg"
    inputs = output / "inputs"
    stage_inputs(fixture, inputs, stem, [fixture / f"device.{ext}" for ext in ("grd", "dat")])
    shutil.copyfile(fixture.parent.parent / "transportmodels_sentaurus2022/ci_u2022_12/polysilicon.par",
                    inputs / "polysilicon.par")
    run, plan = run_sdevice(launcher, inputs, stem, env, report, final_only=True)

    manifest = read_json(fixture / "manifest.json")
    mesh = read_json(run / "mesh.json")
    inventory = {"nodes": len(mesh["nodes"]), "triangles": len(mesh["triangles"])}
    if inventory != manifest["mesh"]["inventory"]:
        raise ValueError(f"Unexpected SingleDevice mesh inventory: {inventory}")
    report["mesh"] = manifest["mesh"]

    equilibrium, linear_drain, linear_gate, load, saturation_drain, saturation_gate = plan
    initial = dict(source=0.0, drain=0.0, gate=-0.5, substrate=0.0)
    if (equilibrium["kind"] != "equilibrium" or equilibrium["input_state"] is not None
            or equilibrium["electrode_voltages_goal_V"] != initial
            or equilibrium["output_state"] != "singledevice_init_des.h5"):
        raise ValueError("Expected a cold SingleDevice equilibrium saved at Vgs=-0.5 V and Vds=0 V")
    if (load["kind"] != "load" or load["input_state"] != equilibrium["output_state"]
            or load["electrode_voltages_start_V"] != initial
            or load["electrode_voltages_goal_V"] != initial
            or read_json(run / load["deck"])["solver"]["method"] != "frozen_state"):
        raise ValueError("Expected the saturation branch to reload the saved equilibrium without solving")
    (replay,) = read_csv(run / load["csv"])
    if (replay["converged"] != "1" or replay["newton_convergence_reason"] != "frozen_state_no_solve"):
        raise ValueError("Expected one frozen SingleDevice Load state")
    saved_fields, _ = inspect(run / equilibrium["output_state"])
    loaded_fields, _ = inspect(run / load["output_state"])
    for field in ("psi", "phin", "phip", "electrons_m3", "holes_m3",
                  "electron_quantum_potential_V", "electron_quantum_potential_like_V"):
        if (field not in saved_fields or field not in loaded_fields
                or saved_fields[field].shape != loaded_fields[field].shape
                or not all(math.isclose(a, b, rel_tol=1e-14) for a, b in
                           zip(saved_fields[field], loaded_fields[field], strict=True))):
            raise ValueError(f"SingleDevice Load changed the saved equilibrium field {field}")
    report["equilibrium_restart"] = {"saved": equilibrium["output_state"],
                                     "loaded": load["output_state"], "fields_match": True}

    linear = {**initial, "drain": 0.1}
    saturation = {**initial, "drain": 1.1}
    for stage, preceding, contact, start, goal, step_parameters in (
        (linear_drain, equilibrium, "drain", initial, linear, (0.01, 1e-5, 0.1, 2.0)),
        (linear_gate, linear_drain, "gate", linear, {**linear, "gate": 2.2}, (1e-3, 1e-5, 0.1, 1.3)),
        (saturation_drain, load, "drain", initial, saturation, (0.01, 1e-5, 0.1, 2.0)),
        (saturation_gate, saturation_drain, "gate", saturation, {**saturation, "gate": 2.2},
         (1e-3, 1e-5, 0.1, 1.3)),
    ):
        if (stage["kind"] != "sweep" or stage["sweep"]["contact"] != contact
                or stage["input_state"] != preceding["output_state"]
                or stage["electrode_voltages_start_V"] != start
                or stage["electrode_voltages_goal_V"] != goal):
            raise ValueError(f"Unexpected SingleDevice {contact} sweep or restart state")
        span = goal[contact] - start[contact]
        initial_step, min_step, max_step, growth = step_parameters
        sweep = read_json(run / stage["deck"])["sweep"]
        numeric = dict(initial_step=initial_step * span, min_step=min_step * span,
                       max_step=max_step * span,
                       growth_factor=growth, shrink_factor=0.5)
        controls = dict(step_growth_mode="newton_iterations", stop_below_minimum_step=True,
                        preserve_step_after_output_clip=True)
        if (any(not math.isclose(sweep[name], value, rel_tol=1e-12) for name, value in numeric.items())
                or any(sweep.get(name) != value for name, value in controls.items())
                or sweep["continuation"]["predictor"]["mode"] != "linear"):
            raise ValueError(f"Unexpected SingleDevice Quasistationary controls in {stage['deck']}")
    poisson = read_json(run / "stage00_poisson_initialization.json")
    if poisson["max_iter"] != 100 or not poisson["converged"]:
        raise ValueError("SingleDevice Poisson initialization did not match the CMD budget")
    solved_stages = [equilibrium, linear_drain, linear_gate, saturation_drain, saturation_gate]
    for stage in solved_stages:
        solver = read_json(run / stage["deck"])["solver"]
        if (solver["state_variables"] != "potential_quasi_fermi"
                or solver["temperature_K"] != 300
                or not solver["electron_quantum_potential"]["enabled"]):
            raise ValueError(f"Unexpected SingleDevice solver settings in {stage['deck']}")
    qualify_density_gradient(run, solved_stages, report)

    reference = read_json(fixture.parent / "singledevice_sentaurus2018_reference.json")
    branches = {branch["name"]: branch for branch in reference["simulations"]}
    samples = {}
    checkpoints = {}
    for name, stage, bias, filename in (
        ("idvg_lin", linear_gate, linear, "comparison.csv"),
        ("idvg_sat", saturation_gate, saturation, "comparison_sat.csv"),
    ):
        branch = branches[name]
        samples[name], checkpoints[name] = compare_singledevice_branch(
            inputs, stage, read_csv(fixture.parent / branch["reference_csv"]),
            branch["point_count"], bias, output / filename)

    result = closeout(samples["idvg_lin"], samples["idvg_sat"], reference,
                      reference["low_current_acceptance"])
    lin, sat = (result["branches"][name] for name in ("linear", "saturation"))
    checks = {**result["checks"],
              "terminal_balance": all(row["abs_kcl_residual_A_per_um"] <= 1e-14
                                      or row["relative_kcl_residual"] <= 0.01
                                      for rows in checkpoints.values() for row in rows)}
    report.update(curve=lin, saturation_curve=sat, dibl=result["dibl"], acceptance=checks,
                  terminal_balance_checkpoints=checkpoints["idvg_lin"],
                  saturation_terminal_balance_checkpoints=checkpoints["idvg_sat"],
                  reference_version=reference["sentaurus_version"])
    for drain, curve in ((0.1, lin), (1.1, sat)):
        print(f"DG Id-Vg at Vds={drain:g} V: {curve['points']} output points, "
              f"Ion error {curve['ion']['relative_error']:.3%}", flush=True)
    return all(checks.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--launcher", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--linear-solver", required=True, choices=("pardiso_mkl", "umfpack", "sparselu"))
    parser.add_argument("--solver-via-cli", action="store_true",
                        help="Require the requested sd-sim CLI override and verify each stage's backend")
    parser.add_argument("--dg-coupling", choices=("outer", "monolithic_box"), default="outer")
    parser.add_argument("--vtu-ascii", action="store_true", help="write ASCII VTU arrays")
    parser.add_argument("--tdr-format", choices=("hdf5",))
    args = parser.parse_args()
    if args.dg_coupling != "outer" and args.case not in (
            "transportmodels_dg_idvd", "transportmodels_dg_idvg", "singledevice_idvg_linear"):
        parser.error("--dg-coupling=monolithic_box requires a density-gradient case")
    if args.case in ("bjtcurrentbc", "transportmodels_idvg") and args.linear_solver == "pardiso_mkl" and not (
        os.environ.get("VELA_MKL_RT_LIBRARY") or os.environ.get("VELA_MKL_RT_DLL")
    ):
        name = "BJTcurrentBC" if args.case == "bjtcurrentbc" else "TransportModels DD Id-Vg"
        print(f"{name} skipped: set VELA_MKL_RT_LIBRARY to the absolute path of the oneMKL runtime.", flush=True)
        return 77
    launcher = args.launcher.resolve(strict=True)
    fixture = REFERENCE_ROOT / CASES[args.case] / "ci_u2022_12"
    args.output.mkdir(parents=True, exist_ok=True)
    output = Path(tempfile.mkdtemp(prefix=f"{args.case}-", dir=args.output.resolve()))
    env = dict(
        os.environ, VELA_PYTHON=sys.executable, VELA_BIN=str(launcher.parent),
        VELA_LINEAR_SOLVER=args.linear_solver, VELA_LINEAR_THREADS="1",
        MKL_THREADING_LAYER="SEQUENTIAL", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
    )
    env.pop("MKL_CBWR", None)
    report = {"case": args.case, "linear_solver": args.linear_solver, "status": "incomplete", "runs": []}
    if args.solver_via_cli:
        # The same deliberately invalid inherited backend for all runs ensures
        # that silently discarding the command line cannot pass this test.
        env["VELA_LINEAR_SOLVER"] = "unavailable_backend"
        report["solver_via_cli"] = True
    if args.vtu_ascii:
        report["vtu_ascii"] = True
    if args.tdr_format:
        report["tdr_format"] = args.tdr_format
    if args.case in ("transportmodels_dg_idvd", "transportmodels_dg_idvg", "singledevice_idvg_linear"):
        report["dg_coupling"] = args.dg_coupling
    print(f"Reports: {output}", flush=True)
    try:
        verify_inputs(fixture)
        if args.case == "gate_contacts":
            passed = gate_cases(launcher, fixture, output, env, report)
        elif args.case == "schottky_bgn_partition":
            passed = schottky_bgn_partition_gates(launcher, fixture, output, env, report)
        elif args.case in ("transportmodels_idvd", "transportmodels_dg_idvd"):
            passed = transportmodels_idvd_gates(
                launcher, fixture, output, env, report, density_gradient=args.case == "transportmodels_dg_idvd")
        elif args.case in ("transportmodels_idvg", "transportmodels_dg_idvg"):
            passed = transportmodels_idvg_gates(
                launcher, fixture, output, env, report, density_gradient=args.case == "transportmodels_dg_idvg")
        elif args.case == "bjtcurrentbc":
            passed = bjtcurrentbc_gates(launcher, fixture, output, env, report)
        elif args.case == "singledevice_idvg_linear":
            passed = singledevice_idvg_gates(launcher, fixture, output, env, report)
        else:
            schottky = args.case in {"schottky_iv", "schottky_bank_rose"}
            stem = "schottky_n_des" if schottky else f"{args.case}_des"
            mesh = "schottky_n_msh" if schottky else "bjt_msh"
            grid_dir = REFERENCE_ROOT / "sdevice_check_only" if schottky else fixture
            work = output / "inputs"
            parameter = "bjt_m0.par" if args.case == "bjt_m0" else "models.par"
            stage_inputs(fixture, work, stem, [grid_dir / f"{mesh}.{ext}" for ext in ("grd", "dat")],
                         parameter=parameter)
            if args.case == "schottky_bank_rose":
                command = work / (stem + ".cmd")
                text = command.read_text(encoding="utf-8")
                sweep_coupled = "Coupled { Poisson Electron Hole }"
                if text.count(sweep_coupled) != 1:
                    raise ValueError("Expected one Schottky sweep Coupled statement")
                # The sweep is 0 to 1 V. Pin the comparison biases so different
                # accepted-step schedules do not introduce interpolation error.
                times = "; ".join(r["bias_V"] for r in read_csv(fixture / "sentaurus_reference.csv"))
                command.write_text(text.replace(sweep_coupled,
                    "Coupled(NotDamped=0) { Poisson Electron Hole }\n"
                    f"    CurrentPlot(Time=(0; {times}))"), encoding="utf-8")
            run, plan = run_sdevice(launcher, work, stem, env, report, final_only=True)
            expected = [("anode", 1.0)] if schottky else [("base", 0.7), ("collector", 3.0)]
            actual = [(stage["sweep"]["contact"], stage["sweep"]["stop_V"]) for stage in plan[1:]]
            if plan[0]["kind"] != "equilibrium" or actual != expected:
                raise ValueError(f"Unexpected {args.case} stage sequence: {actual}")
            for stage in plan:
                solver = read_json(run / stage["deck"])["solver"]
                if (solver.get("state_variables") != "potential_density"
                        or solver.get("primary_variable_coordinates") != "unit"):
                    raise ValueError(f"{stage['deck']}: expected Unit population coordinates")
            if schottky:
                passed = schottky_gates(fixture, run, plan[-1], report)
                if args.case == "schottky_bank_rose":
                    passed = schottky_bank_rose_gate(fixture, run, plan[-1], report) and passed
            else:
                passed = bjt_gates(fixture, run, plan[-1], report, model=args.case[-2:].upper())
        report["status"] = "passed" if passed else "gate_failed"
    finally:
        write_json(output / "result.json", report)
    print(f"{args.case}: {report['status']}")
    return 0 if report["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
