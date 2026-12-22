"""Verify an explicitly rebound STI terminal map on a private copy of the audited TDR."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from sti_ldmos_bv import INPUTS, copy_inputs, read_json, require

# Leave room for the string terminator in the fixed-width TDR attributes.
ROLES = {"source": "low", "gate": "ctl", "drain": "out", "substrate": "bulk", "Psub": "pad"}


def main():
    import h5py

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    args = parser.parse_args()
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
        print("STI renamed TDR, series resistance and stale binding checks passed")


if __name__ == "__main__":
    main()
