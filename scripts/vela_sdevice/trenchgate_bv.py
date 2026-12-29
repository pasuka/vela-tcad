"""Shared, opt-in TrenchGate NMOS extended80 stage preparation."""
import copy
import json
import math
import os
import subprocess
import time
from hashlib import sha256


def literals(tree, path=""):
    for key, value in tree.items():
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            # In-memory CMD operands are SourceNumber, a float subclass.
            yield path + key, getattr(value, "literal", str(value))
        elif isinstance(value, dict):
            yield from literals(value, path + key + ".")


def bind_materials(materials):
    # pp59_des.par, Silicon Formula 1. Refuse a different material table.
    sections = {
        "Bandgap": {"Eg0": 1.16964, "alpha": 4.73e-4, "beta": 636, "Tpar": 0,
                    "Chi0": 4.05, "dEg0(OldSlotboom)": -0.01595},
        "eDOSMass": {"Formula": 1, "a": .1905, "ml": .9163, "mm": 0},
        "hDOSMass": {"Formula": 1, "a": .443587, "b": .003609528, "c": .0001173515,
                     "d": 1.263218e-6, "e": 3.025581e-9, "f": .004683382,
                     "g": .0002286895, "h": 7.469271e-7, "i": 1.727481e-9},
    }
    for item in materials["materials"]:
        item["decimal_eps_r"] = str(item["eps_r"])
        if item["name"] != "Si":
            continue
        if (item["temperature_K"], item["bandgap_eV"], item["intrinsic_carrier_density_cm3"]) != (
                300, 1.1241592307692307, 14638805412.559162):
            raise ValueError("expected the 300 K pp59_des.par material table")
        item["decimal_semiconductor"] = {
            "temperature_K": "300", "fold_old_slotboom": True,
            "sections": {name: {k: {"literals": [str(v)]} for k, v in params.items()}
                         for name, params in sections.items()},
        }


def pp59_reference_length_um(temperature):
    """Effective DC normalization for the U-2022.12 300 K pp59 deck only."""
    if temperature != 300:
        raise ValueError("pp59 reference length requires 300 K")
    q = 1.602192e-19
    vt = 1.380662e-23 * temperature / q
    # Reference scales, independent of the local material and doping.
    return 1e4 * math.sqrt(11.9 * 8.8542e-14 * vt / (q * 1.4824351e10))


def restore_process_coordinates(mesh, path):
    """Match the projected mesh to full-precision process vertices in cm."""
    # Match only coordinate roundoff, never choose between ambiguous nodes.
    tol = 1e-12  # um
    buckets = {}
    with path.open() as stream:
        for line in stream:
            x, y = (float(value) * 10000. for value in line.split())
            if not math.isfinite(x) or not math.isfinite(y):
                raise ValueError("nonfinite process coordinate")
            key = math.floor(x / tol), math.floor(y / tol)
            buckets.setdefault(key, []).append((x, y))
    seen = set()
    updates = []
    for node in mesh["nodes"]:
        x, y = node["x"], node["y"]
        i, j = math.floor(x / tol), math.floor(y / tol)
        matches = [p for a in range(i - 1, i + 2) for b in range(j - 1, j + 2)
                   for p in buckets.get((a, b), ()) if math.hypot(x - p[0], y - p[1]) <= tol]
        if len(matches) != 1 or matches[0] in seen:
            raise ValueError(f"no unique process vertex for node {node['id']}")
        seen.add(matches[0])
        updates.append(matches[0])
    for node, (x, y) in zip(mesh["nodes"], updates):
        node.update(x=x, y=y)


def prepare(deck, name, previous, start, stop, profile="trenchgate_nmos_bv_v1"):
    cfg = copy.deepcopy(deck)
    cfg.pop("runtime_log", None)
    cfg["output_csv"] = name + ".csv"
    solver, sweep = cfg["solver"], cfg["sweep"]
    solver.pop("population_rhs_convergence", None)
    solver.update(arithmetic_precision="extended80", require_end_to_end_precision=True,
                  extended80_stage_profile=profile,
                  population_update={"protection": "local_nonpositive"},
                  population_derivative_recovery="after_protection")
    if profile == "trenchgate_nmos_bv_v2":
        solver["recombination_volume_policy"] = "material_local_box"
        solver["impact_ionization"]["sg_vertex_reference_length_um"] = pp59_reference_length_um(
            solver["temperature_K"])
    sweep.update(start=start, stop=stop, write_vtk=False, vtk_bias_points=[],
                 write_state_file=name + ".h5")
    if name == "zero":
        sweep.update(step=-abs(sweep["step"]), write_vtk=True, vtk_prefix=name, vtk_binary=False,
                     vtk_fields=["eDensity", "hDensity", "eCurrentDensity/Vector",
                                 "hCurrentDensity/Vector", "TotalCurrentDensity/Vector",
                                 "AvalancheGeneration", "eMobility", "hMobility"])
    circuit = sweep["external_circuit"]
    controls = dict(literals(sweep))
    controls["resistance_ohm_um"] = str(circuit["resistance_ohm_um"])
    cfg["decimal_stage_controls"] = {
        "contacts": {c["name"]: str(c["bias"]) for c in cfg["contacts"]},
        "metal_work_function_offsets_eV": {c["name"]: str(c["work_function_eV"])
                                           for c in cfg["contacts"] if c["type"] == "metal_gate"},
        "solver": {"temperature_K": str(solver["temperature_K"]),
                   "slot_source_coefficients": dict(literals(solver))},
        "sweep": controls,
    }
    if previous is None:
        sweep.pop("initial_state_file", None)
        sweep.pop("external_circuit")
        sweep["initialization"] = {"mode": "poisson_block", "poisson_max_iter": 100}
        solver["max_iter"] = 60
    else:
        sweep["initial_state_file"] = previous + ".h5"
        circuit.update(coupled_state_predictor="linear", residual_tolerance_V=1e-6)
        circuit["coupled_update_convergence"].update(potential_reference_V=.025852,
                                                      contact_reference_V=.025852)
    return cfg


def verify_archive(out, runner, summary):
    request = dict(summary, schema="vela.verify-extended80-stage-state.v1",
                   supply_voltage_V=summary["outer_voltage_V"],
                   device_voltage_V=summary["voltages_V"]["drain"],
                   current_A_per_um=summary["currents_A_per_um"]["drain"])
    command = runner if isinstance(runner, list) else [runner]
    check = subprocess.run([*command, "--verify-extended80-stage-state"], cwd=out,
                           input=json.dumps(request), text=True, stdout=subprocess.PIPE, check=True)
    if not json.loads(check.stdout)["verified"]:
        raise RuntimeError("archive verification failed")


def publish_measurements(run, count, start, stop):
    """Join the qualified output sweep's VTUs to its CSV, independently of PLT generation."""
    from .orchestrator.outputs import OutputPublisher
    from .orchestrator.support import write_json
    from .output_metadata import indexed_accepted_records, vtu_metadata

    publisher = OutputPublisher(run.work, run.work, run.result)
    records = indexed_accepted_records(run.work / "out.csv")
    if not count or len(records) != count:
        raise ValueError("TrenchGate accepted CSV count differs from verified archive")
    frames = []
    for point, row in records:
        source = run.work / f"plot_{point+1:06d}.vtu"
        meta = vtu_metadata(source)
        t = (float(row["outer_voltage_V"]) - start) / (stop - start)
        if (not meta or meta.get("PointIndex") != point or
                not math.isclose(meta["t"], t, abs_tol=1.e-13, rel_tol=1.e-13)):
            raise ValueError(f"Unmatched TrenchGate frame at row {point}")
        frames.append({"source": source.name, "point_index": point, "t": meta["t"], "files": []})
    index = len(run.manifest["stages"]) - 1
    publisher.fields[index] = frames
    publisher.point_indices = [point for point, _ in records]
    publisher.curves[index] = {"file": "out.csv", "first_row": 0, "accepted_indices": list(range(count)),
                               "t": [f["t"] for f in frames]}
    publisher.publish_measurements(index)
    report = publisher.current_plot
    write_json(run.work / "output_index.json", {
        "schema": "vela.output_index.v1", "current_plot": "current_plot.json",
        "final_source": frames[-1]["source"], "final_vtu": None,
        "stages": [{"stage": i, "accepted_points": stage["accepted_points"],
                    "curve": publisher.curves.get(i), "fields": publisher.fields.get(i, [])}
                   for i, stage in enumerate(run.manifest["stages"])]})
    run.manifest.update(current_plot="current_plot.json", output_index="output_index.json")
    if report["unavailable"]:
        run.log("WARNING", f"W202: {report['unavailable']} CurrentPlot measurements unavailable, see current_plot.json")


def run_profile(run, runner, schedule):
    """Execute the four-stage 300 K pp59 validation profile under the device lock."""
    from .current_plot import requests
    measurements = requests(run.ir)
    cfg = json.loads(schedule.read_text())
    work = run.work
    xy = schedule.with_name("process-cm.txt")
    if cfg.get("schema") != 1 or sha256(xy.read_bytes()).hexdigest() != cfg["process_xy_sha256"]:
        raise ValueError("Invalid process-coordinate schedule")
    for name, expected in cfg["inputs"].items():
        path = run.cmd.parent / name
        if path.name != name or sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected TrenchGate BV input {name}")
    deck = run.result.decks[-1]
    sweep = deck["sweep"]
    if (len(run.result.decks) != 4 or sweep["current_contact"] != "drain"
            or sweep["breakdown"]["current_abs_A_per_um"] != 2.e-10
            or deck["solver"]["temperature_K"] != 300):
        raise ValueError("Expected the 300 K TrenchGate drain breakdown sweep")
    mesh_path = work / "mesh.json"
    mesh = json.loads(mesh_path.read_text())
    if not mesh.get("field_geometry", {}).get("extra_triangles"):
        raise ValueError("Expected retained ideal-metal geometry")
    restore_process_coordinates(mesh, xy)
    mesh_path.write_text(json.dumps(mesh))
    materials_path = work / "materials.json"
    materials = json.loads(materials_path.read_text())
    bind_materials(materials)
    materials_path.write_text(json.dumps(materials, indent=2))
    digits, retries = cfg["digits"], cfg["max_retries"]
    if digits != 7 or retries != 0:
        raise ValueError("Expected the qualified BVDS update and retry controls")
    last = float(cfg["bias_points"]["out"][-1])
    if not 1 < last <= sweep["stop"]:
        raise ValueError("Invalid final checkpoint")
    stages = [("equilibrium", None, 0, 0), ("millivolt", "equilibrium", 0, .001),
              ("volt", "millivolt", .001, 1), ("out", "volt", 1, last)]
    run.manifest["trenchgate_bv"] = {
        "profile": "trenchgate_nmos_bv_v2", "schedule_sha256": sha256(schedule.read_bytes()).hexdigest(),
        "input_precision": "double", "solver_precision": "extended80", "backend": "sparse_lu",
    }
    run.manifest["arithmetic"].update(runner="vela_example_runner_extended80", requested="extended80",
                                      planned_stages=[dict(index=i, requested="extended80",
                                                          require_end_to_end=True) for i in range(4)])
    plan = []
    for index, (name, prev, start, stop) in enumerate(stages):
        item = prepare(deck, name, prev, start, stop, "trenchgate_nmos_bv_v2")
        step = item["sweep"]
        exact = item["decimal_stage_controls"]["sweep"]
        step["max_retries"] = retries
        exact["max_retries"] = str(retries)
        if prev:
            step["external_circuit"]["coupled_update_convergence"]["digits"] = digits
            exact["external_circuit.coupled_update_convergence.digits"] = str(digits)
        if name in ("volt", "out"):
            points = cfg["bias_points"][name]
            values = [float(v) for v in points]
            if not all(start < v <= stop for v in values) or values != sorted(set(values)):
                raise ValueError("Invalid mandatory bias points")
            step["vtk_bias_points"] = values
            exact["vtk_bias_points"] = points
        if name == "out":
            step.update(write_vtk=True, vtk_prefix="plot", vtk_binary=False, vtk_all_accepted=True,
                        vtk_average_box_electric_field=True, write_state_file="final.h5",
                        vtk_fields=["eDensity", "hDensity", "eMobility", "hMobility",
                                    "eQuasiFermiPotential", "hQuasiFermiPotential", "ElectrostaticPotential",
                                    "eCurrentDensity/Vector", "hCurrentDensity/Vector", "eAvalancheGeneration",
                                    "hAvalancheGeneration", "AvalancheGeneration", "ElectricField/Vector",
                                    "srhRecombination", "AugerRecombination", "DopingConcentration"])
            if measurements:
                for field in deck["sweep"].get("vtk_fields", []):
                    if field not in step["vtk_fields"]:
                        step["vtk_fields"].append(field)
        path = work / (name + ".json")
        path.write_text(json.dumps(item, indent=2))
        plan.append(path)

    for i, path in enumerate(plan):
        run.stage = i
        log = path.with_suffix(".stdout")
        run.log("STAGE", f"Starting extended80 {path.name}")
        started = time.perf_counter()
        with log.open("w") as handle:
            run.proc = subprocess.Popen([*runner, "--config", path.name], cwd=work, stdout=handle,
                                        stderr=subprocess.STDOUT,
                                        env=dict(os.environ, VELA_LINEAR_SOLVER="sparse_lu",
                                                 VELA_TRACE_LINEAR_SOLVES="1"))
            while run.proc.poll() is None:
                if run.interrupted:
                    run._stop_child()
                    raise ValueError("TrenchGate BV interrupted")
                try:
                    run.proc.wait(timeout=1)
                except subprocess.TimeoutExpired:
                    continue
        elapsed = time.perf_counter() - started
        if run.proc.returncode:
            raise ValueError(f"{path.name} failed: {log.read_text()[-800:]}")
        result = json.loads(log.read_text().splitlines()[-1])
        if not result["converged"] or result["arithmetic_precision"] != "extended80":
            raise ValueError(f"Unqualified extended80 stage {path.name}")
        state = result["accepted_extended80_state"]
        try:
            verify_archive(work, runner, state)
        except (RuntimeError, subprocess.CalledProcessError) as error:
            raise ValueError(f"Unverified archive for {path.name}") from error
        if abs(float(state["outer_voltage_V"]) - stages[i][3]) > 1.e-8:
            raise ValueError(f"Missing endpoint in {path.name}")
        run.manifest["stages"].append(dict(index=i, deck=path.name, runner_exit_code=0,
            accepted_points=result["accepted_points"], reported_arithmetic_precision="extended80",
            accepted_extended80_state=state))
        run._record_linear_trace(run.manifest["stages"][-1], result.get("linear_solve_trace"))
        if run.ir["math"].get("wall_clock"):
            run.manifest["stages"][-1]["wall_time_s"] = elapsed
            run.log("STAGE", f"Stage {i} wall_time_s={elapsed}")
    if abs(float(state["currents_A_per_um"]["drain"])) < sweep["breakdown"]["current_abs_A_per_um"]:
        raise ValueError("Drain current criterion not reached")
    if measurements:
        publish_measurements(run, result["accepted_points"], stages[-1][2], last)
