"""Validate the four TrenchGate NMOS cases, optionally staging a pinned data archive."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import tarfile
import tempfile
import zipfile

COUNTS = {"diode": 51, "idvg": 41, "idvd": 41, "bvds": 47}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_command(case, data):
    command = json.loads((data / "command.json").read_text())
    deck = "diode.cmd" if case == "diode" else "mos.cmd"
    args = command["args"]
    if not args or args[-1] != deck or "--check" in args or deck not in command["files"]:
        raise ValueError(f"{case}: expected numerical CMD run with {deck}")
    for name, expected in command["files"].items():
        if Path(name).name != name or digest(data / "cmd" / name) != expected:
            raise ValueError(f"{case}: invalid input {name}")
    return command


def read_points(case, data):
    points = json.loads((data / "reference.json").read_text())
    if len(points) != COUNTS[case] or not all(
            a["bias"] < b["bias"] for a, b in zip(points, points[1:])):
        raise ValueError(f"{case}: incomplete or unordered bias series")
    return points


def validate(root):
    for case in COUNTS:
        data = root / case
        read_command(case, data)
        points = read_points(case, data)
        if case != "bvds" and len(json.loads((data / "iv.json").read_text())) != len(points):
            raise ValueError(f"{case}: incomplete IV reference")
        for index, point in enumerate(points, 1):
            path = data / f"point-{index:02d}.npz"
            if digest(path) != point["sha256"]:
                raise ValueError(f"Bad reference digest: {path}")
            with zipfile.ZipFile(path) as arrays:
                if "Silicon_1/ids.npy" not in arrays.namelist() or arrays.testzip() is not None:
                    raise ValueError(f"Invalid reference arrays: {path}")


def stage(archive, expected, target):
    """Publish only a verified private copy. Never extract directly from a share."""
    if target.exists() or target.is_symlink():
        raise FileExistsError(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        local = Path(tmp) / "pack.tar"
        shutil.copyfile(archive, local)
        if digest(local) != expected.lower():
            raise ValueError("TrenchGate NMOS archive SHA-256 mismatch")
        with tarfile.open(local) as pack:
            for member in pack:
                name = Path(member.name)
                if (name.anchor or ".." in name.parts or name.parts[:1] != ("data",)
                        or not (member.isfile() or member.isdir())):
                    raise ValueError(f"Unsafe archive entry: {member.name}")
                if member.isdir():
                    continue
                path = Path(tmp) / name
                path.parent.mkdir(parents=True, exist_ok=True)
                with pack.extractfile(member) as src, path.open("xb") as dst:
                    shutil.copyfileobj(src, dst)
        data = Path(tmp) / "data"
        validate(data)
        data.rename(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="Case directory, new when staging an archive")
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--sha256", help="Trusted digest of the complete archive")
    args = parser.parse_args()
    if (args.archive is None) != (args.sha256 is None):
        parser.error("Supply --archive and --sha256 together")
    if args.archive is None:
        validate(args.data)
    else:
        stage(args.archive, args.sha256, args.data)
    print(f"Verified TrenchGate NMOS inputs: {len(COUNTS)} cases, {sum(COUNTS.values())} points")


if __name__ == "__main__":
    main()
