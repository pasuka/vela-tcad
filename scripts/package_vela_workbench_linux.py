"""Bundle the SDS desktop app and an installed RHEL 8 x86_64 SDevice runtime."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
import tarfile
import tempfile
import zipfile

from package_vela import distribution_platform
from package_vela_workbench import SOURCE_FILES, SCRIPTS
from vela_workbench_cases import prepare_cases, read_cases


LAUNCHER = """#!/usr/bin/env bash
set -eu
directory=$(cd -- "$(dirname -- "$0")" && pwd -P)
unset PYTHONHOME PYTHONPATH VELA_SDEVICE_PYZ VELA_PYTHON VELA_BIN
exec "$directory/app/SDS-GUI" --cases "$directory/cases" \\
  --launcher "$directory/vela/run-sd-sim" "$@"
"""


def compile_frontends(runtime, package, scratch, jobs):
    with zipfile.ZipFile(runtime / "bin/vela_sdevice.pyz") as archive:
        for name in archive.namelist():
            if name.startswith("vela_sdevice/_assets/"):
                archive.extract(name, scratch)
    assets = scratch / "vela_sdevice/_assets"
    entry = scratch / "vela_sdevice_entry.py"
    entry.write_text("from vela_sdevice.__main__ import main\nraise SystemExit(main())\n", encoding="ascii")

    common = [sys.executable, "-m", "nuitka", "--mode=standalone", "--static-libpython=no", f"--jobs={jobs}",
              f"--output-dir={scratch}"]
    env = dict(os.environ)
    paths = (str(SCRIPTS), env.get("PYTHONPATH", ""))
    env["PYTHONPATH"] = os.pathsep.join(path for path in paths if path)
    # Use the compiler and patchelf on the build environment's PATH.
    for source, name, destination, options in (
        (SCRIPTS / "vela_workbench.py", "SDS-GUI", package / "app", [
            "--enable-plugin=tk-inter", "--nofollow-import-to=vela_workbench_catalog",
        ]),
        (entry, "vela-sdevice", package / "vela/bin/frontend", [
            f"--include-data-dir={assets}=vela_sdevice/_assets",
        ]),
    ):
        subprocess.run([*common, f"--output-filename={name}", *options, str(source)],
                       cwd=scratch, env=env, check=True)
        distribution = scratch / (source.stem + ".dist")
        if not (distribution / name).is_file():
            raise FileNotFoundError(distribution / name)
        shutil.move(distribution, destination)


def check_compiled_frontend_support(runtime, work, env):
    frontend = runtime / "bin/frontend"
    frontend.mkdir()
    test = frontend / "vela-sdevice"
    test.write_text("#!/bin/sh\ntest \"$1\" = sd-sim && test \"$2\" = --version\n", encoding="ascii")
    test.chmod(0o755)
    try:
        result = subprocess.run([runtime / "run-sd-sim", "--version"], cwd=work, env=env,
                                capture_output=True, text=True)
        if result.returncode:
            raise ValueError("The runtime launcher cannot discover the Linux compiled frontend. "
                             f"Rebuild and repackage sd-sim. {result.stderr.strip()}")
    finally:
        test.unlink()
        frontend.rmdir()


def package_sds(args):
    if distribution_platform() != "rhel8-x86_64":
        raise ValueError("Build the RHEL 8 SDS package on RHEL 8 x86_64")
    runtime, output = args.runtime.resolve(), args.output.resolve()
    manifest = json.loads((runtime / "PACKAGE_MANIFEST.json").read_text(encoding="utf-8"))
    if manifest["platform"] != "rhel8-x86_64" or not (runtime / "run-sd-sim").is_file():
        raise ValueError("Supply the extracted portable RHEL 8 SDevice runtime")
    for program in (os.environ.get("CC", "gcc"), "patchelf"):
        if not shutil.which(program):
            raise ValueError(f"SDS packaging requires an executable {program}")
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".sds-", dir=output) as directory:
        scratch = Path(directory)
        package = scratch / "SDS"
        package.mkdir()
        shutil.copytree(runtime, package / "vela", symlinks=True,
                        ignore=shutil.ignore_patterns("python", "vela_sdevice.pyz", "PACKAGE_MANIFEST.json"))
        clean = {key: value for key, value in os.environ.items() if key in ("HOME", "LANG", "TMPDIR")}
        clean["PATH"] = "/usr/bin:/bin"
        check_compiled_frontend_support(package / "vela", scratch, clean)
        compile_frontends(runtime, package, scratch, args.jobs)
        prepare_cases(package / "cases")
        launch = package / "SDS"
        launch.write_text(LAUNCHER, encoding="ascii")
        launch.chmod(0o755)
        licenses = package / "licenses"
        licenses.mkdir()
        shutil.copy2(Path(sysconfig.get_path("stdlib")) / "LICENSE.txt", licenses / "CPython.txt")
        for site in map(Path, sys.path):
            for metadata in site.glob("*.dist-info"):
                for path in metadata.glob("licenses/**/*"):
                    if path.is_file():
                        target = licenses / metadata.name / path.relative_to(metadata)
                        target.parent.mkdir(parents=True, exist_ok=True)
                        shutil.copy2(path, target)
        (package / "README.txt").write_text(
            "Semiconductor Device Simulator\n\nExtract the entire archive and run ./SDS in an X11 desktop session.\n"
            "The application writes its defaults and runs under ~/VelaTCAD.\n", encoding="ascii")
        subprocess.run([launch, "--help"], cwd=scratch, env=clean, check=True)
        subprocess.run([package / "vela/run-sd-sim", "--version"], cwd=scratch, env=clean, check=True)
        file_hashes = {}
        for path in sorted(package.rglob("*")):
            if not path.is_symlink() and path.is_file():
                if path.suffix.lower() in SOURCE_FILES:
                    raise ValueError(f"Unexpected Python source or archive in the package: {path}")
                with path.open("rb") as stream:
                    file_hashes[path.relative_to(package).as_posix()] = hashlib.file_digest(stream, "sha256").hexdigest()
        (package / "PACKAGE.json").write_text(
            json.dumps({"platform": manifest["platform"], "source_commit": manifest["commit"],
                        "frontend": "Nuitka standalone", "case_count": len(read_cases(package / "cases")),
                        "files_sha256": file_hashes}, indent=2) + "\n", encoding="utf-8")
        archive = output / "SDS-rhel8-x86_64.tar.gz"
        temporary = scratch / archive.name
        with tarfile.open(temporary, "w:gz", dereference=False) as bundle:
            bundle.add(package, arcname="SDS")
        with temporary.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        os.replace(temporary, archive)
        archive.with_suffix(".gz.sha256").write_text(f"{digest}  {archive.name}\n", encoding="ascii")
        return archive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runtime", required=True, type=Path, help="Extracted RHEL 8 SDevice runtime")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--jobs", default=min(os.cpu_count() or 1, 8), type=int)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    print(package_sds(args))


if __name__ == "__main__":
    main()
