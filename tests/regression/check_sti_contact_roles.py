"""Verify an explicitly rebound STI terminal map on a private copy of the audited TDR."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from rename_observables import accepted_points, nodal_fields, report_match
from sti_ldmos_bv import INPUTS, check_curve, check_input, copy_inputs, read_json, require, run_cli, short_cmd

# Leave room for the string terminator in the fixed-width TDR attributes.
ROLES = {"source": "low", "gate": "ctl", "drain": "out", "substrate": "bulk", "Psub": "pad"}


EXTRA = ("outer_voltage_V", "inner_voltage_V", "load_line_residual_V", "current_total_A_per_um")


def measure(args, run, roles):
    cmd = run / INPUTS[0]
    if args.short:
        # Apply the audited shortening before substituting the drain alias.
        raw = short_cmd((args.inputs / cmd.name).read_bytes())
        for role, name in roles.items():
            raw = raw.replace(f'"{role}"'.encode(), f'"{name}"'.encode())
        cmd.write_bytes(raw)
    run_cli(args, run, [cmd.name, "--vela-config", "pp2574_des.vela.json", "--finite-metal", "metal.json"])
    work = run / "pp2574_des_vela"
    case = "short" if args.short else "full"
    check_input(work, case, drain=roles["drain"])
    summary = check_curve(work, case)
    curves = [accepted_points(work / f"stage{i:02d}.csv", roles.values(), EXTRA) for i in (0, 1)]
    fields = nodal_fields(run / read_json(work / "output_index.json")["final_vtu"])
    print("STI", case, roles["drain"], summary, flush=True)
    return {"summary": summary, "curves": curves, "fields": fields}


def main():
    import h5py

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--full", action="store_true", help="Compare both full breakdown curves")
    mode.add_argument("--short", action="store_true", help="Compare both 2 V smoke sweeps")
    args = parser.parse_args()
    args.sd_sim = args.launcher
    with TemporaryDirectory(prefix="sti-roles-") as tmp:
        run = Path(tmp)
        copy_inputs(args.inputs, run, INPUTS)
        cmd = run / "pp2574_des.cmd"
        config = run / "pp2574_des.vela.json"
        grid = run / "n2273_fps.tdr"
        settings = read_json(config)
        profile = settings["sti_ialmob"]
        require(hashlib.sha256(grid.read_bytes()).hexdigest() == profile["grid_sha256"], "Invalid source grid")
        # Material, topology, doping, metal, and geometric projections stay fixed.
        names = set()
        with h5py.File(grid, "r+") as file:
            for key, region in file["collection/geometry_0"].items():
                if key.startswith("region_"):
                    name = region.attrs["name"].decode()
                    if name in ROLES:
                        region.attrs.modify("name", ROLES[name].encode())
                        require(region.attrs["name"].decode() == ROLES[name], "Truncated TDR contact name")
                        names.add(name)
        require(names == set(ROLES), "Incomplete TDR rename")
        text = cmd.read_text()
        for role, name in ROLES.items():
            text = text.replace(f'"{role}"', f'"{name}"')
        cmd.write_text(text)
        profile["terminal_roles"] = ROLES
        argv = [str(args.launcher.resolve(strict=True)), cmd.name, "--check", "--vela-config", config.name,
                "--finite-metal", "metal.json", "--doping-mode", "reported"]
        config.write_text(json.dumps(settings))
        rejected = subprocess.run(argv, cwd=run, capture_output=True, text=True)
        require(rejected.returncode == 4 and "grid differs" in rejected.stderr,
                "A stale grid fingerprint must fail before projection: " + rejected.stderr)
        profile["grid_sha256"] = hashlib.sha256(grid.read_bytes()).hexdigest()
        config.write_text(json.dumps(settings))
        subprocess.run(argv, cwd=run, check=True)
        work = run / "pp2574_des_vela"
        trace = read_json(work / "physics_resolution.json")
        require(trace["terminal_roles"] == ROLES, "Unresolved STI roles")
        deck = read_json(work / "simulation_stage01.json")
        require(deck["sweep"]["contact"] == ROLES["drain"], "Wrong swept terminal")
        require(deck["solver"]["mobility"]["ialmob"]["effective_electrodes"] ==
                [ROLES[key] for key in ("drain", "source", "Psub", "substrate")], "Wrong IALMob terminals")
        require(deck["sweep"]["external_circuit"]["resistance_ohm_um"] == 1e12, "Lost drain series resistance")
        if args.full or args.short:
            with TemporaryDirectory(prefix="sti-original-") as original:
                copy_inputs(args.inputs, Path(original), INPUTS)
                before = measure(args, Path(original), {k: k for k in ROLES})
            after = measure(args, run, ROLES)
            for key in before:
                require(before[key] == after[key], f"STI mismatch in {key}")
            report_match("sti_short" if args.short else "sti_bv", before["curves"], before["fields"],
                         extra=EXTRA, **before["summary"])
        print("STI renamed TDR, series resistance and stale binding checks passed")


if __name__ == "__main__":
    main()
