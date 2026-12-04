"""Convert a frozen sd-sim replay to explicit arguments before running it."""

from __future__ import annotations

import argparse
from decimal import Decimal
from pathlib import Path
import json

from vela_sdevice.numerical_profiles import PROFILES
from vela_sdevice.orchestrator.configuration import SCHEMA


def replay_options(source: Path) -> list[str]:
    config = json.loads(source.read_text(encoding="utf-8"), parse_float=Decimal)
    if not isinstance(config, dict) or config.get("schema") != SCHEMA:
        raise ValueError(f"Unexpected archived configuration in {source}")
    if slot := config.get("slot_ialmob"):
        if config.keys() - {"schema", "description", "slot_ialmob"}:
            raise ValueError(f"SLOT binding contains unrelated overrides in {source}")
        if slot.keys() - {"reference_deck", "dfise_grid", "parameter_sha256",
                          "poly_material_parameters", "load_states"}:
            raise ValueError(f"Unrecognized SLOT binding keys in {source}")
        args = ["--slot-reference-deck", slot["reference_deck"], "--slot-dfise-grid", slot["dfise_grid"],
                "--slot-parameter-sha256", slot["parameter_sha256"]]
        if poly := slot.get("poly_material_parameters"):
            args.extend(("--slot-poly-parameters", poly["file"], poly["sha256"]))
        for prefix, path in sorted(slot.get("load_states", {}).items()):
            args.extend(("--slot-load-state", prefix, path))
        return args

    snapshots = config.pop("stage_vtk_bias_points", {})
    config.pop("description", None)
    args = []
    if config != {"schema": SCHEMA}:
        coupling = config.get("solver", {}).get("electron_quantum_potential", {}).pop("coupling_mode", None)
        for profile, payload in PROFILES.items():
            expected = json.loads(payload, parse_float=Decimal)
            expected.pop("description", None)
            if expected == config:
                args.extend(("--numerics-profile", profile))
                break
        else:
            raise ValueError(f"No qualified numerical profile matches {source}")
        if coupling:
            args.extend(("--dg-coupling", coupling))
    for index, targets in sorted(snapshots.items(), key=lambda item: int(item[0])):
        args.extend(("--field-snapshot", f"{index}:{','.join(map(str, targets))}"))
    return args


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archived_configuration", type=Path)
    args = parser.parse_args()
    print(json.dumps(replay_options(args.archived_configuration)))


if __name__ == "__main__":
    main()
