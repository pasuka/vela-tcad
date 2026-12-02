"""Validate and optionally retain an sd-sim TDR from a regression run."""

from pathlib import Path

HDF5_SIGNATURE = bytes.fromhex("894844460d0a1a0a")


def require_final_tdr(manifest, destination=None):
    output = manifest.get("tdr_output", {})
    stages = manifest.get("stages", [])
    if not stages:
        raise ValueError("sd-sim did not report any solver stages for the TDR")
    final_stage = stages[-1]
    if (output.get("format") != "hdf5" or output.get("version") != 16
            or output.get("path") not in manifest["outputs"]
            or output.get("stage") != final_stage["index"]
            or output.get("accepted_point_index") != final_stage["accepted_points"] - 1
            or output.get("electrode_voltages_V") != final_stage["reached_voltages_V"]):
        raise ValueError("sd-sim did not report an HDF5 TDR v16 for the final accepted state")
    path = Path(output["path"])
    if path.suffix.lower() != ".tdr" or not path.is_file():
        raise ValueError(f"Missing final HDF5 TDR: {path}")
    with path.open("rb") as stream:
        if stream.read(len(HDF5_SIGNATURE)) != HDF5_SIGNATURE:
            raise ValueError(f"Final TDR is not HDF5: {path}")
    if destination is not None:
        # The temporary case directory and report directory share a filesystem.
        path = path.replace(destination)
    return {**output, "path": str(path)}
