"""RHEL 8 runtime inputs and ABI checks for the Vela packager."""
from __future__ import annotations

import json
from pathlib import Path
import re
import shutil
import subprocess


def add_rhel_runtime(stage, build, prefix):
    cache = (build / "CMakeCache.txt").read_text(encoding="utf-8")
    compiler = re.search(r"^CMAKE_CXX_COMPILER:[^=]+=(.+)$", cache, re.M)
    if compiler is None or not Path(compiler[1]).resolve().is_relative_to(prefix):
        raise ValueError("Use the CMake build's Conda environment for --conda-prefix")
    executable = prefix / "bin/python3.12"
    stdlib = prefix / "lib/python3.12"
    if not executable.is_file() or not (stdlib / "os.py").is_file():
        raise ValueError("RHEL 8 packaging requires Conda CPython 3.12")
    destination = stage / "bin/python"
    (destination / "bin").mkdir(parents=True)
    shutil.copy2(executable, destination / "bin/python3.12")
    (destination / "bin/python3").symlink_to("python3.12")
    # sd-sim is a CLI. The Tk extension would pull in host X11 libraries.
    shutil.copytree(stdlib, destination / "lib/python3.12", symlinks=True,
                    ignore=shutil.ignore_patterns("site-packages", "__pycache__", "config-3.12-*",
                                                 "_tkinter.*", "tkinter", "idlelib", "turtle.py", "turtledemo"))

    # The solver loads oneMKL with dlopen. Include the interface, threading
    # and CPU-dispatch libraries in addition to the ELF dependency closure.
    mkl = sorted((prefix / "lib").glob("libmkl_*.so.3"))
    if not {"libmkl_rt.so.3", "libmkl_core.so.3", "libmkl_sequential.so.3"} <= {p.name for p in mkl}:
        raise ValueError("RHEL 8 packaging requires the oneMKL runtime with SONAME libmkl_rt.so.3")
    library = stage / "lib"
    library.mkdir(exist_ok=True)
    for path in mkl:
        target = library / path.name
        if not target.exists():
            shutil.copy2(path, target)
    wrapper = stage / "run-sd-sim"
    wrapper.write_text("""#!/bin/bash
set -euo pipefail
root=${BASH_SOURCE[0]%/*}
if [[ "$root" = "${BASH_SOURCE[0]}" ]]; then root=.; fi
root=$(cd -- "$root" && pwd -P)
unset LD_LIBRARY_PATH LD_PRELOAD LD_AUDIT
export VELA_MKL_RT_LIBRARY="$root/lib/libmkl_rt.so.3"
export MKL_THREADING_LAYER="${MKL_THREADING_LAYER:-SEQUENTIAL}"
exec "$root/sd-sim" "$@"
""", encoding="ascii")
    wrapper.chmod(0o755)
    return {"python_source": "conda", "mkl_libraries": [p.name for p in mkl]}


def conda_notices(stage, prefix, license_roots, extra_libraries):
    entries = {}
    owners = {}
    for file in (prefix / "conda-meta").glob("*.json"):
        data = json.loads(file.read_text(encoding="utf-8"))
        entries[data["name"]] = data
        owners.update((name, data["name"]) for name in data.get("files", ()))

    # Vela also compiles code from header-only packages.
    required = {"python", "mkl", "libboost-headers", "eigen", "nlohmann_json", "highfive", "spdlog"}
    if "zstd" in entries:
        required.add("zstd")
    external = {path.name: path for path in extra_libraries if not path.is_relative_to(prefix)}
    notices = []
    for library in sorted((stage / "lib").iterdir()):
        candidates = [library.name, library.resolve().name]
        owner = next((owners[f"lib/{name}"] for name in candidates if f"lib/{name}" in owners), None)
        if owner:
            required.add(owner)
            continue
        path = external.get(library.name, Path("/usr/lib64") / library.name)
        owner = subprocess.check_output(["rpm", "-qf", "--qf", "%{NAME}", str(path.resolve())],
                                        text=True).strip()
        files = subprocess.check_output(["rpm", "-qL", owner], text=True).splitlines()
        directories = sorted({Path(f).parent for f in files if f.startswith("/usr/share/licenses/") and Path(f).is_file()})
        if not directories:
            raise ValueError(f"Missing RPM license texts for {owner}: {library.name}")
        for index, directory in enumerate(directories):
            notices.append((f"{owner}-{index}" if index else owner, directory))

    for name in sorted(required):
        data = entries.get(name, {})
        location = (data.get("link") or {}).get("source")
        candidates = [root / name for root in license_roots]
        if location:
            candidates.append(Path(location) / "info/licenses")
        candidates.extend(sorted({(prefix / path).parent for path in data.get("files", ())
                                  if path.startswith("share/licenses/")}))
        if name in {"libgcc", "libstdcxx", "libgomp", "libgcc-ng", "libstdcxx-ng", "libgfortran", "libgfortran5", "libquadmath"}:
            candidates.append(prefix / "share/licenses/gcc-libs")
        for candidate in candidates:
            if candidate.is_dir() and any(p.is_file() for p in candidate.rglob("*")):
                notices.append((name, candidate))
                break
        else:
            if name != "libsqlite" or data.get("license") != "blessing":
                raise ValueError(f"Missing Conda license texts for {name}; supply --license-root containing {name}/")
            # The SQLite Conda recipe records the public-domain dedication as
            # "blessing" and ships no separate license file.
            notice = stage.parent / "SQLITE-NOTICE.txt"
            notice.write_text("SQLite contributors dedicate deliverable SQLite code to the public domain.\n"
                              "Upstream dedication: https://sqlite.org/copyright.html\n", encoding="ascii")
            notices.append((name, notice))
    return notices


def audit_rhel_glibc(stage, records):
    versions = set()
    for record in records:
        binary = stage / record["path"]
        table = subprocess.check_output(["readelf", "--version-info", "--wide", str(binary)], text=True)
        _, _, needs = table.partition("Version needs section")
        if "Name: GLIBC_PRIVATE" in needs:
            raise ValueError(f"Private glibc dependency in {record['path']}")
        versions.update(tuple(map(int, value.split(".")))
                        for value in re.findall(r"Name: GLIBC_(\d+(?:\.\d+)+)\b", needs))
    if not versions or max(versions) > (2, 28):
        raise ValueError(f"ELF glibc requirements exceed the RHEL 8 ABI or are missing: {sorted(versions)}")
    return ".".join(map(str, max(versions)))
