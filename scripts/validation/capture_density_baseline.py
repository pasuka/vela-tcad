"""Reassemble a device-only Jacobian and RHS at an accepted sd-sim density state."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def verify_system(system):
    binding = read(system / "binding.json")
    if binding["artifacts"] != {k: digest(system / k) for k in ("physical.mtx", "vectors.csv")}:
        raise ValueError("Changed frozen matrix or vectors")
    return binding


def verify_probe(system, stem, edges=None):
    """Require the producer's file hashes and the same frozen device inputs."""
    metadata, = [json.loads(s) for s in stem.with_suffix(".log").read_text(encoding="utf-8").splitlines()
                 if s.startswith("{")]
    binding = metadata.get("binding", {})
    identity = verify_system(system)["identity"]
    if (not all(identity.get(key) for key in ("configuration_sha256", "mesh_sha256", "state_sha256", "inputs"))
            or binding.get("identity") != identity
            or binding.get("config_file_sha256") != digest(stem.with_suffix(".json"))
            or binding.get("csv_sha256") != digest(stem.with_suffix(".csv"))
            or (edges is not None and binding.get("edges_sha256") != digest(edges))):
        raise ValueError("Probe does not match frozen system or exported files")
    return metadata


def terminal_point(table, sweep):
    with table.open(newline="", encoding="utf-8") as stream:
        reader = csv.reader(stream, strict=True)
        header = next(reader, [])
        rows = list(reader)
    if (not header or len(set(header)) != len(header) or not rows
            or any(len(row) != len(header) for row in rows)):
        raise ValueError("Malformed terminal table")
    point = dict(zip(header, rows[-1]))
    if point["converged"] not in ("1", "true"):
        raise ValueError("Missing accepted final point")
    if not sweep.get("external_circuit") and not math.isclose(
            float(point["bias_V"]), float(sweep["stop"]), rel_tol=1e-13, abs_tol=1e-15):
        raise ValueError("Sweep stopped before requested endpoint")
    encoded = json.dumps([header, rows[-1], len(rows)], separators=(",", ":"), ensure_ascii=False)
    return point, hashlib.sha256(encoded.encode()).hexdigest()


def convergence(point, solver):
    """Distinguish a failed physical check from one that was never evaluated."""
    def flag(key):
        return {"0": False, "1": True, "false": False, "true": True}.get(point.get(key))

    violations = int(point["carrier_row_violations"]) if point.get("carrier_row_violations") else None
    if violations is not None and violations < 0:
        raise ValueError("Negative violation count")
    mode = solver.get("carrier_row_convergence", {}).get("mode")
    global_mode = solver.get("global_continuity_closure", {}).get("mode")
    enabled = ("report", "enforce")
    local = violations == 0 if mode in enabled and violations is not None else None
    closed = flag("global_continuity_closure_satisfied")
    qualified = [flag("global_" + carrier + "_continuity_closure_qualified")
                 for carrier in ("electron", "hole")]
    # Below the source floor the solver tests absolute mismatch. A known
    # failure is still a failure, but a pass cannot establish relative closure.
    global_check = closed if global_mode in enabled and (all(qualified) or closed is False) else None
    checks = (local, global_check)
    passed = False if False in checks else None if None in checks else True
    return dict(accepted=flag("converged"), reason=point.get("newton_convergence_reason"),
                carrier_row_mode=mode, carrier_row_violations=violations, carrier_rows_passed=local,
                carrier_row_max_ratio=float(point["carrier_row_max_ratio"]) if point.get("carrier_row_max_ratio") else None,
                global_continuity_mode=global_mode, global_continuity_closure_satisfied=closed,
                global_relative_qualified=qualified if global_mode in enabled else None,
                global_continuity_passed=global_check, continuity_passed=passed)


def inspect_system(folder, nodes, *, compensated=False):
    size = 3 * nodes
    with (folder / "physical.mtx").open() as stream:
        if stream.readline().strip() != "%%MatrixMarket matrix coordinate real general":
            raise ValueError("Unexpected Jacobian format")
        rows, cols, count = map(int, stream.readline().split())
        if rows != size or cols != size or count <= 0:
            raise ValueError("Expected three nodal blocks")
        entries = 0
        nonzero_rows = set()
        identity_rows = set()
        for line in stream:
            i, j, raw = line.split()
            value = float(raw)
            if not (1 <= int(i) <= size and 1 <= int(j) <= size and math.isfinite(value)):
                raise ValueError("Invalid Jacobian entry")
            if value:
                index = int(i)
                if compensated and index > nodes:
                    if index not in nonzero_rows and index == int(j) and value == 1.:
                        identity_rows.add(index)
                    else:
                        identity_rows.discard(index)
                nonzero_rows.add(index)
            entries += 1
        if count != entries or len(nonzero_rows) != size:
            raise ValueError("Incomplete Jacobian")
    maxima = [0.] * 3
    fields = []
    with (folder / "vectors.csv").open() as stream:
        length = 0
        for i, row in enumerate(csv.DictReader(stream)):
            if i >= size or int(row["index"]) != i:
                raise ValueError("Invalid vector ordering")
            values = [float(row[key]) for key in ("rhs", "packed", "potential_V", "electrons_m3", "holes_m3")]
            if not all(map(math.isfinite, values)) or min(values[3:]) < 0.:
                raise ValueError("Invalid population or nonfinite vector")
            if compensated:
                low, scale = float(row["state_low"]), float(row["column_scale"])
                if not math.isfinite(low) or not math.isfinite(scale):
                    raise ValueError("Invalid compensated state or column scale")
                # Oxide-only vertices have two fixed zero carrier slots. Their
                # multiplicative update is zero and the tangent uses unit rows.
                if i >= nodes and values[3:] == [0., 0.]:
                    if i + 1 not in identity_rows or any((scale, low, values[0], values[1])):
                        raise ValueError("Invalid inactive carrier row")
                elif scale <= 0.:
                    raise ValueError("Invalid active column scale")
            if i < nodes:
                fields.append(values[2:])
            elif values[2:] != fields[i % nodes]:
                raise ValueError("Inconsistent repeated nodal fields")
            maxima[i // nodes] = max(maxima[i // nodes], abs(values[0]))
            length += 1
        if length != size:
            raise ValueError("Incomplete RHS")
    return {"rows": rows, "stored_entries": count, "rhs_inf_by_block": maxima}


def capture(runner, deck, output):
    cfg = read(deck)
    solver = cfg["solver"]
    sweep = cfg.pop("sweep")
    if (solver.get("state_variables") != "potential_density" or solver.get("method") != "newton"
            or solver.get("arithmetic_precision", "double") != "double"
            or solver.get("electron_quantum_potential", {}).get("enabled")):
        raise ValueError("Expected double-precision classical population Newton")
    if any(k in sweep for k in ("voltage_goals", "voltage_to_current", "fixed_contact_current")):
        raise ValueError("Requires a single voltage goal")
    root = deck.resolve().parent
    state = root / sweep["write_state_file"]
    table = root / cfg.pop("output_csv")
    point, row_hash = terminal_point(table, sweep)
    contact = sweep["contact"]
    if (contact != point["bias_contact"]
            or sweep.get("current_contact", contact) != point["current_contact"]):
        raise ValueError("Sweep and terminal table disagree")
    bias = float(point["inner_voltage_V"] if sweep.get("external_circuit") else point["bias_V"])
    current = float(point["current_total_A_per_um"])
    if not math.isfinite(bias) or not math.isfinite(current):
        raise ValueError("Invalid terminal point")
    matches = [c for c in cfg["contacts"] if c["name"] == contact]
    if len(matches) != 1:
        raise ValueError("Expected one swept contact")
    matches[0]["bias"] = bias
    inputs = {"deck": digest(deck), "state": digest(state), "table": digest(table)}
    for key in ("mesh_file", "materials_file", "node_doping_file"):
        if key in cfg:
            path = root / cfg[key]
            inputs[key] = digest(path)
            cfg[key] = str(path)
    nodes = len(read(Path(cfg["mesh_file"]))["nodes"])
    output.mkdir(parents=True, exist_ok=False)
    cfg.update(simulation_type="newton_linear_system_probe", contact=contact, state_file=str(state),
               accepted_stage_file=str(deck.resolve()), expected_terminal_row_sha256=row_hash,
               linear_system_output_profile="frozen_population", linear_system_output_dir="system")
    (output / "probe.json").write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    with (output / "probe.log").open("w") as log:
        subprocess.run([runner.resolve(), "--config", "probe.json"], cwd=output, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    binding = verify_system(output / "system")
    if (binding["config_file_sha256"] != digest(output / "probe.json")
            or binding["identity"]["state_sha256"] != inputs["state"]):
        raise ValueError("Frozen system provenance mismatch")
    compensated = solver.get("compensated_population_state", False)
    summary = inspect_system(output / "system", nodes, compensated=compensated)
    summary["convergence"] = convergence(point, solver)
    summary["terminal_row_sha256"] = row_hash
    summary["coordinates"] = "dpsi/V0,dn/n,dp/p" if compensated else "device packed state"
    summary["compensated"] = compensated
    summary["terminal_A_per_um"] = {
        key[len("contact_"):-len("_total_A_per_um")]: float(value) for key, value in point.items()
        if key.startswith("contact_") and key.endswith("_total_A_per_um") and value
    }
    summary["outer_voltage_V"] = float(point.get("outer_voltage_V") or point["bias_V"])
    summary["artifacts"] = {name: digest(output / "system" / name)
                            for name in ("physical.mtx", "vectors.csv")}
    summary.update(inputs=inputs, contact=contact, inner_voltage_V=bias, current_contact=point["current_contact"],
                   current_A_per_um=current, nodes=nodes, state_variables=solver["state_variables"],
                   blocks=["potential", "electron", "hole"], rhs="-F", system="frozen device without external circuit")
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runner", type=Path, required=True)
    parser.add_argument("--deck", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(capture(args.runner, args.deck, args.output)))
