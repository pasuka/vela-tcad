"""Compare the SLOT IdVd and IdSat fixtures under a permutation of terminal names."""
import argparse
import json
from pathlib import Path
import re
import shutil
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from rename_observables import accepted_points, nodal_fields, report_match, run_fixture


# Deliberately give a silicon electrode the old poly electrode's name.
ALIASES = {"gate": "control", "drain": "out", "source": "gate", "substrate": "body"}


def prepare(root, source, cmd_name, names, *, full=False):
    shutil.copytree(source, root)
    cmd = root / cmd_name
    for path in (cmd, root / "mesh/slot_msh.grd", root / "mesh/slot_msh.dat"):
        text = path.read_text()
        if names:
            text = re.sub(r'"([^"]+)"', lambda m: '"' + names.get(m[1], m[1]) + '"', text)
        if path == cmd and not full:
            # Keep both ramps, the inter-stage save/load and the physical models.
            text = re.sub(r'(?i)((?:initial|max)step\s*=\s*)[.\dEe+-]+', r'\g<1>0.5', text)
            text, n = re.subn(r'(?i)(goal\s*\{\s*name\s*=\s*"[^"]+"\s*voltage\s*=\s*)[.\dEe+-]+',
                              r'\g<1>0.01', text)
            if n != 2:
                raise ValueError("Expected two voltage goals in the SLOT fixture")
        path.write_text(text)
    return cmd.rename(root / "renamed.cmd") if names else cmd


def run(launcher, inputs, case, names, *, full=False, check=False):
    cmd_name = "run.cmd" if case == "idvd" else "idsat.cmd"
    with TemporaryDirectory(prefix="slot-roles-") as tmp:
        root = Path(tmp) / "case"
        cmd = prepare(root, inputs, cmd_name, names, full=full or check)
        run_fixture([launcher, *(["--check"] if check else []), "--threads", "1",
                     "--exit-on-failure", "--keep-intermediate", "--log-level", "debug",
                     "--default-par", "defaults.par", cmd.name], root)
        work = root / (cmd.stem + "_vela")
        manifest = json.loads((work / "run_manifest.json").read_bytes())
        stages = json.loads((work / "stage_plan.json").read_bytes())["stages"]
        if check:
            if len(stages) != 4 or manifest.get("bandgap_narrowing_default") != "bennett_wilson":
                raise ValueError("Unexpected SLOT plan or default BGN")
            reverse = {v: k for k, v in names.items()}
            plan = []
            for stage in stages:
                deck = json.loads((work / stage["deck"]).read_bytes())
                sweep = deck["sweep"]
                port = sweep.get("contact")
                plan.append((deck["solver"], reverse.get(port, port), sweep.get("stop")))
            return {"plan": plan}
        if (manifest.get("bandgap_narrowing_default") != "bennett_wilson" or len(stages) != 4
                or len(manifest["stages"]) != 4 or not all(s["goal_reached"] for s in manifest["stages"])):
            raise ValueError("Missing default BGN or incomplete SLOT sweep")
        if full:
            final = manifest["stages"][-1]["reached_voltages_V"]
            for name, expected in (("gate", 5), ("drain", 60 if case == "idvd" else 20)):
                if final[names.get(name, name)] != expected:
                    raise ValueError(f"Unexpected full sweep endpoint for {name}: {final}")
        seeds = [v for log in root.glob("*.log") for v in re.findall(
            r'"gate_prebias_equilibrium_seed":\s*(true|false)', log.read_text(errors="replace"))]
        if not seeds or ("true" in seeds) != (case == "idvd"):
            raise ValueError(f"Unexpected gate prebias at {case}: {seeds}")
        profiles, curves = [], []
        for stage in stages:
            deck = json.loads((work / stage["deck"]).read_bytes())
            solver = deck["solver"]
            if solver.get("extended80_stage_profile") != "slot_population_phumob_fixed_bias_v1":
                raise ValueError("Unexpected extended stage model")
            profiles.append(solver)
            curves.append(accepted_points(work / stage["csv"], [names.get(k, k) for k in ALIASES]))
        if [s["accepted_points"] for s in manifest["stages"]] != list(map(len, curves)):
            raise ValueError("Inconsistent SLOT stage counts")
        endpoints = [{k: s["reached_voltages_V"][names.get(k, k)] for k in ALIASES}
                     for s in manifest["stages"]]
        snapshot = json.loads((work / "output_index.json").read_bytes())["final_vtu"]
        fields = nodal_fields(root / snapshot, expected_nodes=13881)
        if not {"ElectrostaticPotential", "eDensity", "hDensity"} <= fields.keys():
            raise ValueError("Missing SLOT nodal fields")
        return {"solvers": profiles, "seeds": seeds, "currents": curves, "fields": fields,
                "endpoints": endpoints, "stops": [s.get("stop_criterion_reached") for s in manifest["stages"]]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--baseline-launcher", type=Path)
    parser.add_argument("--case", choices=("idsat", "idvd"), required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="Compare full plans without solving")
    mode.add_argument("--full", action="store_true", help="Keep original bias targets and step controls")
    args = parser.parse_args()
    launcher = args.launcher.resolve()
    baseline = run((args.baseline_launcher or launcher).resolve(), args.inputs, args.case, {}, full=args.full, check=args.check)
    for names in ([{}, ALIASES] if args.baseline_launcher else [ALIASES]):
        current = run(launcher, args.inputs, args.case, names, full=args.full, check=args.check)
        for key in baseline:
            if baseline[key] != current[key]:
                raise ValueError(f"{args.case} mismatch in {key}")
    if not args.check:
        report_match("slot_" + args.case, baseline["currents"], baseline["fields"],
                     final_V=baseline["endpoints"][-1], stops=baseline["stops"])
    print(args.case, "contact-role regression passed")


if __name__ == "__main__":
    main()
