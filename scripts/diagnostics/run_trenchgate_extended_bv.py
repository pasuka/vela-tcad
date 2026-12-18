"""Reproduce the 300 K pp59 TrenchGate BVDS extended80 restart sequence."""
import argparse
import copy
import json
import os
from pathlib import Path
import shutil
import subprocess

import h5py


def literals(tree, path=""):
    for key, value in tree.items():
        if type(value) in (int, float):
            yield path + key, str(value)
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


def prepare(deck, name, previous, start, stop):
    cfg = copy.deepcopy(deck)
    cfg.pop("runtime_log", None)
    cfg["output_csv"] = name + ".csv"
    solver, sweep = cfg["solver"], cfg["sweep"]
    solver.pop("population_rhs_convergence", None)
    solver.update(arithmetic_precision="extended80", require_end_to_end_precision=True,
                  extended80_stage_profile="trenchgate_nmos_bv_v1",
                  population_update={"protection": "local_nonpositive"},
                  population_derivative_recovery="after_protection")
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
    check = subprocess.run([runner, "--verify-extended80-stage-state"], cwd=out,
                           input=json.dumps(request), text=True, stdout=subprocess.PIPE, check=True)
    if not json.loads(check.stdout)["verified"]:
        raise RuntimeError("archive verification failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("runner", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--low-only", action="store_true", help="finish at 1 V")
    args = parser.parse_args()
    runner = args.runner.resolve(strict=True)
    deck = json.loads(args.input.read_text())
    out = args.out
    out.mkdir(parents=True)
    for key in ("mesh_file", "node_doping_file", "materials_file"):
        src = args.input.parent / deck[key]
        deck[key] = src.name
        if key == "materials_file":
            materials = json.loads(src.read_text())
            bind_materials(materials)
            (out / src.name).write_text(json.dumps(materials, indent=2))
        else:
            shutil.copyfile(src, out / src.name)
    stages = [("equilibrium", None, 0, 0), ("millivolt", "equilibrium", 0, .001),
              ("replay", "equilibrium", 0, .001), ("zero", "millivolt", .001, 0),
              ("volt", "millivolt", .001, 1),
              ("bv", "volt", 1, deck["sweep"]["stop"])]
    if args.low_only:
        stages.pop()
    elif stages[-1][3] <= 1:
        raise ValueError("the input deck must specify the full BVDS stop voltage")
    for name, previous, start, stop in stages:
        cfg = prepare(deck, name, previous, start, stop)
        path = out / (name + ".json")
        path.write_text(json.dumps(cfg, indent=2))
        print("starting", name, flush=True)
        log = out / (name + ".stdout")
        with log.open("w") as stream:
            proc = subprocess.run([runner, "--config", path.name], cwd=out,
                                  env=dict(os.environ, VELA_LINEAR_SOLVER="sparse_lu"),
                                  stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError(log.read_text()[-1500:])
        result = json.loads(log.read_text().splitlines()[-1])
        if not result["converged"]:
            raise RuntimeError(name + " did not converge")
        summary = result["accepted_extended80_state"]
        verify_archive(out, runner, summary)
        print(name, summary, flush=True)
        if name == "bv":
            threshold = cfg["sweep"]["breakdown"]["current_abs_A_per_um"]
            if abs(float(summary["currents_A_per_um"]["drain"])) < threshold:
                raise RuntimeError("sweep ended below the breakdown threshold")
        if name != "bv" and float(summary["outer_voltage_V"]) != stop:
            raise RuntimeError("checkpoint missed at " + name)
        if name == "replay":
            with h5py.File(out / "millivolt.h5") as a, h5py.File(out / "replay.h5") as b:
                x, y = a["state_words"][...], b["state_words"][...]
                if x.shape != y.shape or x.tobytes() != y.tobytes():
                    raise RuntimeError("restart changed archived state bits")
            for suffix in (".csv", ".csv.precision.jsonl"):
                if (out / ("millivolt" + suffix)).read_bytes() != (out / (name + suffix)).read_bytes():
                    raise RuntimeError("non-reproducible restart " + suffix)


if __name__ == "__main__":
    main()
