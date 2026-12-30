"""Validate, stage or package the four TrenchGate NMOS reference cases."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import tarfile
import tempfile
import zipfile

COUNTS = {"diode": 51, "idvg": 41, "idvd": 41, "bvds": 47}
ARCHIVES = {key: f"{key}-v1.tar.gz" for key in ("shared", *COUNTS)}
SHARED = {"mos.grd", "mos.dat", "diode.grd", "diode.dat", "material.par"}


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def input_name(name):
    if not name or name in (".", "..") or any(c in name for c in "/\\:"):
        raise ValueError(f"Unsafe command input: {name}")
    return name


def read_command(case, data):
    command = json.loads((data / "command.json").read_text())
    deck = "diode.cmd" if case == "diode" else "mos.cmd"
    args = command["args"]
    if not args or args[-1] != deck or "--check" in args or deck not in command["files"]:
        raise ValueError(f"{case}: expected numerical CMD run with {deck}")
    for name, expected in command["files"].items():
        if digest(data / "cmd" / input_name(name)) != expected:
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


def extract(archive, root, prefix):
    with tarfile.open(archive) as pack:
        for member in pack:
            name = Path(member.name)
            if (name.anchor or ".." in name.parts or name.parts[:len(prefix)] != prefix
                    or "\\" in member.name or ":" in member.name
                    or not (member.isfile() or member.isdir())):
                raise ValueError(f"Unsafe archive entry: {member.name}")
            if member.isdir():
                continue
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            with pack.extractfile(member) as src, path.open("xb") as dst:
                shutil.copyfileobj(src, dst)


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
        extract(local, Path(tmp), ("data",))
        data = Path(tmp) / "data"
        validate(data)
        data.rename(target)


def manifest(root):
    paths = sorted(p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file())
    sha = hashlib.sha256()
    for name in paths:
        sha.update(f"{digest(root / name)}  ./{name}\n".encode())
    return {"version": 1, "points": COUNTS, "files": len(paths), "data_sha256": sha.hexdigest()}


def shared_name(name):
    if name.endswith(".par"):
        return "material.par"
    if name.endswith((".grd", ".dat")):
        return name
    return None


def pack_fixtures(root, output):
    """Write only the qualified inputs and points, with deterministic tar metadata."""
    validate(root)
    groups = {key: {} for key in ARCHIVES}
    sources = set()
    for case, count in COUNTS.items():
        data = root / case
        names = ["command.json", "reference.json"]
        if case != "bvds":
            names.append("iv.json")
        names.extend(f"point-{i:02d}.npz" for i in range(1, count + 1))
        for name, expected in read_command(case, data)["files"].items():
            sources.add(data / "cmd" / name)
            shared = shared_name(name)
            if shared:
                source = groups["shared"].setdefault(f"shared/{shared}", data / "cmd" / name)
                if digest(source) != expected:
                    raise ValueError(f"Conflicting shared input: {name}")
            else:
                names.append(f"cmd/{name}")
        groups[case] = {f"data/{case}/{name}": data / name for name in names}
        sources.update(groups[case].values())
    if set(groups["shared"]) != {f"shared/{name}" for name in SHARED}:
        raise ValueError("Incomplete shared TrenchGate NMOS inputs")
    info = manifest(root)
    if info["files"] != len(sources):
        raise ValueError("Unexpected files in qualified data directory")
    output.mkdir(parents=True)
    for key, filename in ARCHIVES.items():
        with (output / filename).open("xb") as dst, gzip.GzipFile(
                filename="", fileobj=dst, mode="wb", compresslevel=2, mtime=0) as stream:
            with tarfile.open(fileobj=stream, mode="w", format=tarfile.GNU_FORMAT) as pack:
                for name, source in sorted(groups[key].items()):
                    entry = tarfile.TarInfo(name)
                    entry.size = source.stat().st_size
                    with source.open("rb") as src:
                        pack.addfile(entry, src)
    (output / "manifest.json").write_bytes((json.dumps(info, indent=2) + "\n").encode())
    checksums = "".join(f"{digest(output / name)}  {name}\n"
                        for name in ("manifest.json", *ARCHIVES.values()))
    (output / "fixture.sha256").write_bytes(checksums.encode())


def restore_fixtures(fixtures, target):
    """Verify the pinned bundles even on cache hits, then publish a complete tree."""
    checksums = (fixtures / "fixture.sha256").read_text().splitlines()
    if len(checksums) != 1 + len(ARCHIVES):
        raise ValueError("Incomplete fixture SHA-256 list")
    for name in ("manifest.json", *ARCHIVES.values()):
        if f"{digest(fixtures / name)}  {name}" not in checksums:
            raise ValueError(f"Fixture SHA-256 mismatch: {name}")
    expected = json.loads((fixtures / "manifest.json").read_text())

    def verify(data):
        if manifest(data) != expected:
            raise ValueError(f"TrenchGate NMOS data manifest mismatch: {data}")
        validate(data)

    if target.exists():
        verify(target)
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        root = Path(tmp)
        extract(fixtures / ARCHIVES["shared"], root, ("shared",))
        for case in COUNTS:
            extract(fixtures / ARCHIVES[case], root, ("data", case))
            data = root / "data" / case
            command = json.loads((data / "command.json").read_text())
            for name, checksum in command["files"].items():
                shared = shared_name(input_name(name))
                if shared:
                    source = root / "shared" / shared
                    if shared not in SHARED or digest(source) != checksum:
                        raise ValueError(f"{case}: invalid shared input {name}")
                    with source.open("rb") as src, (data / "cmd" / name).open("xb") as dst:
                        shutil.copyfileobj(src, dst)
        verify(root / "data")
        (root / "data").rename(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="Case directory, new when staging an archive")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--archive", type=Path)
    mode.add_argument("--fixtures", type=Path, help="Restore the five bundled archives")
    mode.add_argument("--pack", type=Path, help="Create five archives in a new directory")
    parser.add_argument("--sha256", help="Trusted digest of the complete archive")
    args = parser.parse_args()
    if (args.archive is None) != (args.sha256 is None):
        parser.error("Supply --archive and --sha256 together")
    if args.fixtures:
        restore_fixtures(args.fixtures, args.data)
    elif args.pack:
        pack_fixtures(args.data, args.pack)
    elif args.archive:
        stage(args.archive, args.sha256, args.data)
    else:
        validate(args.data)
    print(f"Verified TrenchGate NMOS inputs: {len(COUNTS)} cases, {sum(COUNTS.values())} points")


if __name__ == "__main__":
    main()
