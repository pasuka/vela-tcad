"""Prepare a fresh TrenchGate NMOS IdVg or IdVd run from emitted DC stages.

Explicit opt-in for the isothermal element-box PhuMob comparison only.
No solver defaults or source files are changed.
"""
import argparse
import json
import shutil
from pathlib import Path


def prepare(source, output):
    mesh = json.loads((source / "mesh.json").read_text(encoding="utf8"))
    regions = {r["name"] for r in mesh["regions"] if r["material"] == "Si"}
    if regions != {"Silicon_1", "PolySilicon_1"}:
        raise ValueError("Expected the silicon and polysilicon NMOS regions")

    paths = sorted(source.glob("simulation_stage*.json"))
    if [p.name for p in paths] != [f"simulation_stage{i:02d}.json" for i in range(5)]:
        raise ValueError("Expected the complete five-stage DC sequence")
    stages = []
    for i, path in enumerate(paths):
        deck = json.loads(path.read_text(encoding="utf8"))
        solver, sweep = deck["solver"], deck["sweep"]
        contacts = {c["name"] for c in deck["contacts"]}
        if not (deck["format_version"] == 2 and deck["simulation_type"] == "dc_sweep"
                and deck["mesh_file"] == "mesh.json" and deck["node_doping_file"] == "doping.csv"
                and deck["materials_file"] == "materials.json"
                and {"drain", "gate", "source"} <= contacts
                and solver["mobility"]["edge_averaging"] == "element_box_phumob"
                and solver["region_resolved_interface_assembly"]["transport_edge_geometry"] == "element_box"
                and deck["discretization"]["poisson_charge_volume_policy"] == "material_local_box"
                and solver.get("recombination_volume_policy", "legacy_node")
                in {"legacy_node", "material_local_box"}
                and (not i or (solver["state_variables"] == "potential_density"
                               and solver["carrier_statistics"]["model"] == "boltzmann"))
                and sweep["mode"] == "iv" and sweep["vtk_format"] == "vtu"):
            raise ValueError(f"Unsupported NMOS settings in {path.name}")
        solver["recombination_volume_policy"] = "material_local_box"
        stages.append(deck)

    sweep = stages[-1]["sweep"]
    if (stages[-2]["sweep"]["contact"], sweep["contact"]) not in (
            ("drain", "gate"), ("gate", "drain")):
        raise ValueError("Expected drain and gate ramps in the last two stages")
    sweep["vtk_box_transport"] = True

    inputs = ["mesh.json", "doping.csv", "materials.json"]
    if (source / "ideal_metal.json").is_file():
        inputs.append("ideal_metal.json")
    for name in inputs:
        if not (source / name).is_file():
            raise FileNotFoundError(source / name)
    output.mkdir(parents=True, exist_ok=False)
    for name in inputs:
        shutil.copyfile(source / name, output / name)
    for path, deck in zip(paths, stages):
        (output / path.name).write_text(json.dumps(deck, ensure_ascii=False, indent=2),
                                        encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Directory containing emitted DC stage JSON files")
    parser.add_argument("output", type=Path, help="New run directory")
    args = parser.parse_args()
    prepare(args.source, args.output)
