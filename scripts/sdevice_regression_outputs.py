"""Validate and optionally retain an sd-sim TDR from a regression run."""

from pathlib import Path

TDR_FORMATS = {
    "hdf5": (16, bytes.fromhex("894844460d0a1a0a")),
    "ogawa": (17, b"Ogawa\xff\x00\x01"),
}


def require_final_tdr(manifest, destination=None, *, expected_format="hdf5"):
    version, signature = TDR_FORMATS[expected_format]
    output = manifest.get("tdr_output", {})
    stages = manifest.get("stages", [])
    if not stages:
        raise ValueError("sd-sim did not report any solver stages for the TDR")
    final_stage = stages[-1]
    if (output.get("format") != expected_format or output.get("version") != version
            or output.get("path") not in manifest["outputs"]
            or output.get("stage") != final_stage["index"]
            or output.get("accepted_point_index") != final_stage["accepted_points"] - 1
            or output.get("electrode_voltages_V") != final_stage["reached_voltages_V"]):
        raise ValueError(f"sd-sim did not report a {expected_format} TDR v{version} for the final accepted state")
    path = Path(output["path"])
    if path.suffix.lower() != ".tdr" or not path.is_file():
        raise ValueError(f"Missing final TDR: {path}")
    with path.open("rb") as stream:
        if stream.read(len(signature)) != signature:
            raise ValueError(f"Expected {expected_format} TDR signature: {path}")
    if destination is not None:
        # The temporary case directory and report directory share a filesystem.
        path = path.replace(destination)
    return {**output, "path": str(path)}
