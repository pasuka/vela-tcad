"""Compare equivalent Solve paths on the same reference PN2D IV mesh."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys
import tempfile
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import run_pn2d_ci as pn
from vela_sdevice.vtu import read_numeric_array


def ramp(stop, intervals):
    return f"""
    Quasistationary(InitialStep={1 / intervals} MinStep=1e-8 MaxStep={1 / intervals}
        Goal {{Name="Anode" Voltage={stop}}}) {{
      Coupled {{Poisson Electron Hole}}
      CurrentPlot(Time=(Range=(0 1) Intervals={intervals}))
    }}
    """


def run(launcher, source, directory, name, program, endpoint):
    directory.mkdir()
    original = "pn2d_iv_sdevice.cmd"
    pn.stage_inputs(source, directory, original, None, None, None)
    header, _ = (directory / original).read_text(encoding="utf-8").rsplit("Quasistationary", 1)
    (directory / name).write_text(header + program + "}\n", encoding="utf-8")
    work, status, plan = pn.run_sdevice(
        launcher, directory, name, directory / "solve.log", False, "sparselu",
        snapshots=("--two-terminal-population", "--keep-intermediate"))
    output = json.loads((work / "output_index.json").read_text())
    if len(output["stages"]) != len(plan) or not all(s["checkpoint"] for s in output["stages"]):
        raise ValueError(f"{name}: missing accepted checkpoint")
    loads = [s for s in output["stages"] if plan[s["stage"]]["kind"] == "load"]
    if "Load(" in program:
        if (len(loads) != 1 or loads[0]["input_stage"] != 1
                or loads[0]["terminal"]["device_voltage_V"] != endpoint / 2):
            raise ValueError(f"{name}: did not restore the saved midpoint")
    if len(plan) > 2:
        producer = output["stages"][1]["checkpoint"]
        consumer = json.loads((work / plan[-1]["deck"]).read_text())["sweep"]
        if not producer.get("secant") or consumer.get("resume_secant_file") != producer["secant"]:
            raise ValueError("Missing predictor history from the saved midpoint")
        if status["stages"][-1].get("newton_convergence_reasons", {}).get("accepted_endpoint") != 1:
            raise ValueError("Expected exactly one reused endpoint")
    curves = []
    for stage in plan:
        if stage["kind"] == "sweep" and stage["sweep"]["stop_V"] > stage["sweep"]["start_V"]:
            with (work / stage["csv"]).open(newline="") as stream:
                for row in csv.DictReader(stream):
                    if row["converged"] == "1":
                        curves.append((float(row["bias_V"]), float(row["current_total_A_per_um"])))
    if status["stages"][-1]["reached_voltages_V"]["Anode"] != endpoint:
        raise ValueError(f"{name}: wrong endpoint")
    root = ET.parse(directory / output["final_vtu"]).getroot()
    fields = {key: list(read_numeric_array(root.find(f'.//PointData/DataArray[@Name="{key}"]'), root))
              for key in ("ElectrostaticPotential", "eDensity", "hDensity")}
    return curves, fields


def compare(reference, candidate, exact, grid):
    # Compare on the physical grid, checking both occurrences of a segment boundary.
    currents = dict(reference[0])
    if (set(currents) != set(grid) or [v for v, _ in candidate[0]] != grid
            or (exact and candidate[0] != reference[0])):
        raise ValueError("Unexpected accepted IV grid or changed renamed trace")
    errors = {}
    for key, pairs, floor in (
        ("current_A_per_um", [(currents[v], i) for v, i in candidate[0]], 1e-20),
        *((key, list(zip(values, candidate[1][key], strict=True)), 1e-8 if key == "ElectrostaticPotential" else 0.)
          for key, values in reference[1].items())
    ):
        if not pairs or not all(math.isfinite(x) and math.isfinite(y) and
                                math.isclose(x, y, rel_tol=0 if exact else 1e-6, abs_tol=0 if exact else floor)
                                for x, y in pairs):
            raise ValueError(f"Inconsistent {key} on equivalent Solve paths")
        errors[key] = max(abs(x - y) for x, y in pairs)
        if key in ("eDensity", "hDensity"):
            errors[key + "_relative"] = max((abs(x - y) / max(abs(x), abs(y)) if x or y else 0)
                                             for x, y in pairs)
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="continuation-", dir=args.output))
    print("Evidence", root, flush=True)
    errors = {}
    for tag, endpoint, intervals in (("ordinary", .5, 8), ("low", .08, 4), ("low_no_predictor", .08, 4)):
        folder = root / tag
        folder.mkdir()
        first, second = ramp(endpoint / 2, intervals // 2), ramp(endpoint, intervals // 2)
        branch = first + 'Save(FilePrefix="mid")' + ramp(endpoint / 4, 2) + 'Load(FilePrefix="mid")' + second
        paths = {"single": ramp(endpoint, intervals), "split": first + second, "restored": branch, "renamed": branch}
        if tag == "low_no_predictor":
            paths = {k: v.replace("Quasistationary(", "Quasistationary(-Extrapolate ") for k, v in paths.items()}
        results = {key: run(args.launcher.resolve(), args.reference / "base/iv", folder / key,
                            "independent.cmd" if key == "renamed" else "device.cmd", program, endpoint)
                   for key, program in paths.items()}
        grid = [i * endpoint / intervals for i in range(intervals + 1)]
        if [v for v, _ in results["single"][0]] != grid:
            raise ValueError("Unexpected single-ramp grid")
        grid.insert(intervals // 2, endpoint / 2)
        for key in ("split", "restored", "renamed"):
            base = {"split": "single", "restored": "split", "renamed": "restored"}[key]
            errors[f"{tag}/{key}"] = compare(results[base], results[key], key != "split", grid)
    (root / "max_abs_errors.json").write_text(json.dumps(errors, indent=2) + "\n")
    print(errors)


if __name__ == "__main__":
    main()
