"""Compare TransportModels DG Plot output with the accepted HDF5 state."""
import argparse
import json
import math
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from run_reference_u2022_ci import (CASES, REFERENCE_ROOT, run_sdevice,
                                    stage_transportmodels_inputs, verify_inputs)
from vela_sdevice.vtu import read_numeric_array


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--launcher", required=True, type=Path)
    args = parser.parse_args()
    try:
        import h5py
    except ModuleNotFoundError as exc:
        if exc.name != "h5py":
            raise
        print("Optional HDF5 comparison requires h5py")
        raise SystemExit(77)

    launcher = args.launcher.resolve(strict=True)
    case = "transportmodels_dg_idvd"
    fixture = REFERENCE_ROOT / CASES[case] / "ci_u2022_12"
    verify_inputs(fixture)
    env = dict(os.environ, VELA_PYTHON=sys.executable, VELA_BIN=str(launcher.parent),
               VELA_LINEAR_SOLVER="pardiso_mkl", MKL_THREADING_LAYER="SEQUENTIAL")
    env.pop("VELA_LINEAR_THREADS", None)
    env.pop("MKL_CBWR", None)
    report = {"case": case, "dg_coupling": "monolithic_box", "runs": []}
    with TemporaryDirectory(prefix="quantum-plot-") as temp:
        work = Path(temp) / "inputs"
        stage_transportmodels_inputs(fixture, work, "pp13_des")
        cmd = work / "pp13_des.cmd"
        source = cmd.read_text(encoding="utf-8")
        if source.count("Plot {") != 1 or source.count("Math {") != 1:
            raise ValueError("Expected the qualified DG Plot and Math sections")
        cmd.write_text(source.replace("Plot {", "Plot { eQuantumPotential", 1).replace(
            "Math {", "Math { PlotExplicit WallClock NumberOfSolverThreads=1", 1), encoding="utf-8")
        run, plan = run_sdevice(launcher, work, cmd.stem, env, report, final_only=True)
        manifest = json.loads((run / "run_manifest.json").read_bytes())
        if (manifest["solver_threads"]["source"] != "cmd" or
                not all(s["wall_time_s"] > 0 for s in manifest["stages"])):
            raise ValueError("Missing solver thread binding or stage timings")
        final = json.loads((run / "output_index.json").read_bytes())["final_vtu"]
        grid = ET.parse(work / final).getroot()
        names = [a.get("Name") for a in grid.findall(".//PointData/DataArray")]
        if sorted(names) != ["ElectrostaticPotential", "eQuantumPotential"]:
            raise ValueError(f"Unexpected PlotExplicit fields: {names}")
        unit = grid.find('.//FieldData/DataArray[@Name="Unit:eQuantumPotential"]')
        if unit is None or bytes(map(int, unit.text.split())).rstrip(b"\0") != b"V":
            raise ValueError("Missing quantum correction unit V")
        values = read_numeric_array(grid.find('.//PointData/DataArray[@Name="eQuantumPotential"]'), grid)
        with h5py.File(run / plan[-1]["output_state"], "r") as state:
            expected = state["fields/electron_quantum_potential_V"][:]
        if (not any(values) or len(values) != len(expected)
                or not all(math.isfinite(v) and v == target for v, target in zip(values, expected))):
            raise ValueError("VTU quantum field differs from the signed accepted state")
        print("Quantum field matched", len(values), "nodes, range in V", min(values), max(values))


if __name__ == "__main__":
    main()
