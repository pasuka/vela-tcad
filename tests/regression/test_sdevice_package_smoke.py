"""WP11 offline packager contracts and extracted-package real-runner smoke."""
from __future__ import annotations
import hashlib
import json
import os
import re
from pathlib import Path
from types import SimpleNamespace
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch
import zipfile

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from package_vela import (safe_member, unpack_python, audit, package, tar_permissions,
                          distribution_platform, linux_dynamic_elf_files,
                          normalize_linux_runpaths)
from build_vela_sdevice_pyz import build_archive
from tests.regression.sdevice_package_support import synthetic_cmd, isolated_environment, run
from run_sdevice_package_e2e import verify_package, runtime_environment, controller_command
from generate_third_party_notices import generate, BASE_LICENSES
from sdevice_regression_outputs import require_final_tdr
from vela_sdevice.plt import read_plt_document

class OfflinePackageTests(unittest.TestCase):
    @unittest.skipIf(os.name == "nt", "ELF dependency-chain probe requires Linux")
    def test_runpath_resolves_indirect_libraries_after_relocation(self):
        compiler = shutil.which(os.environ.get("CC") or "cc")
        self.assertIsNotNone(compiler, "Linux packaging verification requires a C compiler")
        self.assertIsNotNone(shutil.which("patchelf"), "Linux packaging verification requires patchelf")
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            stage = root / "original" / "vela"
            library = stage / "lib"
            binary = stage / "bin"
            library.mkdir(parents=True)
            binary.mkdir()
            sources = {"leaf": "int leaf(void) { return 42; }\n",
                       "middle": "extern int leaf(void); int middle(void) { return leaf(); }\n",
                       "main": "#include <stdio.h>\nextern int middle(void);\n"
                               "int main(void) { printf(\"%d\\n\", middle()); return 0; }\n"}
            for name, source in sources.items():
                (root / (name + ".c")).write_text(source)
            commands = [
                [compiler, "-shared", "-fPIC", str(root / "leaf.c"), "-Wl,-soname,libleaf.so",
                 "-o", str(library / "libleaf.so")],
                [compiler, "-shared", "-fPIC", str(root / "middle.c"), "-Wl,-soname,libmiddle.so",
                 "-L" + str(library), "-lleaf", "-o", str(library / "libmiddle.so")],
                [compiler, str(root / "main.c"), "-L" + str(library), "-lmiddle",
                 "-Wl,-rpath-link," + str(library), "-Wl,--enable-new-dtags",
                 "-Wl,-rpath,$ORIGIN/../lib", "-o", str(binary / "probe")],
            ]
            for command in commands:
                subprocess.run(command, check=True, capture_output=True, text=True)
            # An executable RUNPATH alone cannot find middle -> leaf.
            env = {"PATH": "/nonexistent"}
            before = subprocess.run([str(binary / "probe")], env=env, capture_output=True, text=True)
            self.assertNotEqual(before.returncode, 0)
            self.assertIn("libleaf.so", before.stderr)
            # Exercise the package-local ORIGIN-qualified DT_NEEDED form used
            # by standalone Python as well as ordinary SONAME dependencies.
            subprocess.run(["patchelf", "--replace-needed", "libleaf.so", "$ORIGIN/libleaf.so",
                            str(library / "libmiddle.so")], check=True)
            records = normalize_linux_runpaths(stage)
            self.assertEqual({entry["path"] for entry in records},
                             {"bin/probe", "lib/libmiddle.so", "lib/libleaf.so"})
            relocated = root / "space \u4e2d\u6587" / "vela"
            relocated.parent.mkdir()
            stage.rename(relocated)
            after = subprocess.run([str(relocated / "bin/probe")], env=env,
                                   capture_output=True, text=True)
            self.assertEqual(after.returncode, 0, after.stderr)
            self.assertEqual(after.stdout, "42\n")
            for path, dynamic in linux_dynamic_elf_files(relocated):
                self.assertFalse(any("/" in item for item in
                                     re.findall(r"\(NEEDED\).*?\[([^]]+)\]", dynamic)), str(path))
            subprocess.run(["patchelf", "--replace-needed", "libleaf.so", "/host/libleaf.so",
                            str(relocated / "lib/libmiddle.so")], check=True)
            with self.assertRaisesRegex(ValueError, "Path in ELF DT_NEEDED"):
                normalize_linux_runpaths(relocated)

    def test_isolated_controller_preserves_invalid_bytecode_cache(self):
        import py_compile
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            module = root / 'cache_probe.py'
            module.write_text('value = 1\n')
            cache = Path(py_compile.compile(str(module), doraise=True))
            original = cache.read_bytes()
            module.write_text('value = 2\n')
            os.utime(module, (1, 1))
            script = root / 'controller.py'
            script.write_text('import cache_probe,sys,json\n'
                              'print(json.dumps([cache_probe.value,sys.dont_write_bytecode,sys.argv[1:]]))\n')
            done = subprocess.run(controller_command(Path(sys.executable), script, ['probe']),
                                  env=runtime_environment(), capture_output=True, text=True, timeout=30)
            self.assertEqual(done.returncode, 0, done.stderr)
            self.assertEqual(json.loads(done.stdout), [2, True, ['probe']])
            self.assertEqual(cache.read_bytes(), original)

    def test_windows_notices_accept_compiler_cache_types(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            toolchain = root / 'toolchain'
            for name in BASE_LICENSES:
                license = toolchain / 'share/licenses' / name
                license.mkdir(parents=True)
                (license / 'LICENSE').write_text('fixture license text')
            build = root / 'build'
            build.mkdir()
            for cache_type in ('FILEPATH', 'STRING'):
                with self.subTest(cache_type=cache_type):
                    stage = root / cache_type
                    (stage / 'bin/python').mkdir(parents=True)
                    (stage / 'bin/vela.exe').write_bytes(b'fixture')
                    (stage / 'bin/python/LICENSE').write_text('fixture Python license')
                    (build / 'CMakeCache.txt').write_text(
                        f'CMAKE_CXX_COMPILER:{cache_type}={toolchain.as_posix()}/bin/c++.exe\n')
                    self.assertTrue(set(BASE_LICENSES).issubset(generate(stage, build)))
                    self.assertTrue((stage / 'THIRD_PARTY_NOTICES').is_file())
            (build / 'CMakeCache.txt').write_text('unconfigured compiler')
            with self.assertRaisesRegex(ValueError, 'compiler path'):
                generate(root / 'STRING', build)

    def test_native_package_admission_rejects_corruption_and_escape(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            binary = root / 'runner'
            binary.write_bytes(b'qualified runtime')
            item = {'path': 'runner', 'size': binary.stat().st_size,
                    'sha256': hashlib.sha256(binary.read_bytes()).hexdigest()}
            manifest = root / 'PACKAGE_MANIFEST.json'
            manifest.write_text(json.dumps({'files': [item]}))
            verify_package(root)
            binary.write_bytes(b'corrupted runtime')
            with self.assertRaisesRegex(ValueError, 'fingerprint'):
                verify_package(root)
            item['path'] = '../outside'
            manifest.write_text(json.dumps({'files': [item]}))
            with self.assertRaisesRegex(ValueError, 'escapes'):
                verify_package(root)

    def test_native_package_environment_ignores_host_overrides(self):
        with patch.dict(os.environ, {'VELA_PYTHON': 'host-python', 'VELA_EXAMPLE_RUNNER': 'host-runner',
                                     'PYTHONPATH': 'host-modules', 'FAKE_RUNNER_MODE': 'fake'}):
            env = runtime_environment()
        for key in ('VELA_PYTHON', 'VELA_EXAMPLE_RUNNER', 'PYTHONPATH', 'FAKE_RUNNER_MODE'):
            self.assertNotIn(key, env)
        self.assertEqual(env['PYTHONDONTWRITEBYTECODE'], '1')
        self.assertEqual(env['PATH'], str(Path(os.environ.get('SystemRoot', 'C:/Windows')) / 'System32')
                         if os.name == 'nt' else '/nonexistent')

    def test_linux_target_requires_a_supported_x86_64_host(self):
        with patch("package_vela.os.name", "posix"), patch("package_vela.platform.machine", return_value="x86_64"):
            for distro, version, target in (("ubuntu", "26.04", "ubuntu26.04-x86_64"),
                                            ("rhel", "8.10", "rhel8-x86_64"),
                                            ("ubuntu", "24.04", None), ("rhel", "9.0", None),
                                            ("debian", "26.04", None)):
                with self.subTest(distro=distro, version=version), patch(
                    "package_vela.platform.freedesktop_os_release", return_value={"ID": distro, "VERSION_ID": version}
                ):
                    if target:
                        self.assertEqual(distribution_platform(), target)
                        with patch("package_vela.platform.machine", return_value="aarch64"):
                            with self.assertRaisesRegex(ValueError, "x86_64"):
                                distribution_platform()
                    else:
                        with self.assertRaisesRegex(ValueError, "26.04"):
                            distribution_platform()

    def test_cross_host_frontend_records_explicit_source_commit(self):
        with tempfile.TemporaryDirectory() as temp:
            revision = "0123456789abcdef" * 2 + "01234567"
            archive = build_archive(Path(temp) / "frontend.pyz", revision)
            with zipfile.ZipFile(archive) as zipped:
                info = json.loads(zipped.read("vela_sdevice/_assets/version.json"))
            self.assertEqual(info["commit"], revision)
            with self.assertRaises(ValueError):
                build_archive(Path(temp) / "bad.pyz", "unknown")

    def test_wrong_python_hash_rejected_before_install(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            archive = root / "python.zip"
            archive.write_bytes(b"offline input")
            args = SimpleNamespace(build_dir=root / "missing-build", python_archive=archive,
                                   output_dir=root / "output", python_sha256="0" * 64)
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                package(args)
            self.assertFalse(args.output_dir.exists())

    def test_linux_archive_modes_are_safe_and_executable(self):
        for name, expected in (("vela/bin/vela", 0o755), ("vela/sd-sim", 0o755),
                               ("vela/bin/sd-sim", 0o755), ("vela/bin/python/bin/python3.12", 0o755),
                               ("vela/share/vela/materials/models.par", 0o644)):
            entry = tarfile.TarInfo(name)
            entry.mode, entry.uid = 0o777, 1000
            normalized = tar_permissions(entry)
            self.assertEqual((normalized.mode, normalized.uid, normalized.gid), (expected, 0, 0))

    def test_paths_reject_archive_escape(self):
        for name in ("/absolute", "../escape", "python/../../escape", "C:/escape", "python\\escape"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                safe_member(name)
        self.assertEqual(safe_member("python/bin/python3").as_posix(), "python/bin/python3")

    def test_python_archive_escape_rejected_before_extract(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            for format in ("zip", "tar"):
                archive = root / format
                if format == "zip":
                    with zipfile.ZipFile(archive, "w") as zipped:
                        zipped.writestr("../escape", b"wrong")
                else:
                    with tarfile.open(archive, "w") as tar:
                        info = tarfile.TarInfo("python/bin/python3")
                        info.type, info.linkname = tarfile.SYMTYPE, "../../../escape"
                        tar.addfile(info)
                with self.assertRaises(ValueError):
                    unpack_python(archive, root / ("dest_" + format),
                                  "win64" if format == "zip" else "ubuntu26.04-x86_64")
            self.assertFalse((root / "escape").exists())

    def test_reference_artifacts_are_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / "reference_staging").mkdir()
            (root / "reference_staging/private.tdr").write_bytes(b"reference")
            with self.assertRaises(ValueError):
                audit(root)

class ExtractedPackageSmoke(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        archive = os.environ.get("VELA_PACKAGE_ARCHIVE")
        if not archive:
            raise unittest.SkipTest("VELA_PACKAGE_ARCHIVE not set; supply a WP11 offline runtime package")
        cls.archive = Path(archive).resolve()
        if not cls.archive.is_file():
            raise AssertionError(f"Requested package does not exist: {cls.archive}")
        cls.temp = tempfile.TemporaryDirectory(prefix="wp11_", dir=REPO / "build-release" if os.name == "nt" else None)
        cls.addClassCleanup(cls.temp.cleanup)
        cls.root = Path(cls.temp.name) / "space \u4e2d\u6587"
        cls.root.mkdir()
        if cls.archive.suffix == ".zip":
            with zipfile.ZipFile(cls.archive) as archive:
                archive.extractall(cls.root)
        else:
            with tarfile.open(cls.archive) as archive:
                archive.extractall(cls.root, filter="data")
        cls.package = cls.root / "vela"
        cls.launcher = cls.package / "bin" / ("vela.exe" if os.name == "nt" else "vela")
        cls.info = json.loads((cls.package / "PACKAGE_MANIFEST.json").read_text(encoding="utf-8"))
        cls.env = isolated_environment()
        for key in ("LD_LIBRARY_PATH", "LD_PRELOAD", "LD_AUDIT", "LD_DEBUG", "LD_DEBUG_OUTPUT"):
            cls.env.pop(key, None)

    def test_archive_allowlist_hashes_and_notices(self):
        info = json.loads((self.package / "PACKAGE_MANIFEST.json").read_text(encoding="utf-8"))
        allowed = ("win64",) if os.name == "nt" else ("ubuntu26.04-x86_64", "rhel8-x86_64")
        self.assertIn(info["platform"], allowed)
        self.assertIn("python_executable_sha256" if info["platform"] == "rhel8-x86_64" else "python_sha256", info)
        recorded = {entry["path"]: entry for entry in info["files"]}
        present = {p.relative_to(self.package).as_posix() for p in self.package.rglob("*") if p.is_file()}
        self.assertEqual(present, set(recorded) | {"PACKAGE_MANIFEST.json"})
        for name, entry in recorded.items():
            content = (self.package / name).read_bytes()
            self.assertEqual(hashlib.sha256(content).hexdigest(), entry["sha256"], name)
            self.assertEqual(len(content), entry["size"], name)
            self.assertFalse(set(Path(name).parts) & {"reference_staging", "reference_tcad", ".git"})
            self.assertNotIn(Path(name).suffix, (".tdr", ".tdx", ".plt", ".cmd"))
        with zipfile.ZipFile(self.package / "bin/vela_sdevice.pyz") as zipped:
            self.assertFalse(any("reference_staging" in name or "reference_tcad" in name for name in zipped.namelist()))
        notices = (self.package / "THIRD_PARTY_NOTICES").read_text(encoding="utf-8")
        self.assertIn("Python Software Foundation", notices)
        self.assertIn("HDF", notices)
        if info["platform"] == "rhel8-x86_64":
            self.assertIn("openssl", info["licenses"])
            self.assertIn("mkl", info["licenses"])
        else:
            self.assertIn("LICENSE.openssl-3.txt", notices)
        if os.name == "nt":
            self.assertEqual((self.package / "bin/python/python312._pth").read_text().splitlines(),
                             ["python312.zip", ".", ".."])

    @unittest.skipIf(os.name == "nt", "ELF/ldd check is Linux only; Windows DLL closure is checked by isolated PATH smoke")
    def test_linux_elf_dependencies_resolve_inside_package(self):
        # libutil is supplied by libc6 on Ubuntu 26.04; libcrypt is a separate
        # libcrypt1 component and must remain inside the relocated package.
        allowed_system = re.compile(r"^(ld-linux.*|lib(c|m|pthread|dl|rt|resolv|util)\.so.*)$")
        env = dict(self.env)
        env.pop("LD_LIBRARY_PATH", None)
        info = json.loads((self.package / "PACKAGE_MANIFEST.json").read_text())
        recorded = {item["path"]: item["runpath"] for item in info["elf_runpaths"]}
        objects = list(linux_dynamic_elf_files(self.package))
        self.assertEqual(set(recorded), {path.relative_to(self.package).as_posix() for path, _ in objects})
        self.assertIn("bin/vela_example_runner", recorded)
        self.assertIn("bin/sentaurus_import", recorded)
        for path, dynamic in objects:
            name = path.relative_to(self.package).as_posix()
            self.assertNotIn("(RPATH)", dynamic, name)
            values = re.findall(r"\(RUNPATH\).*?\[([^]]*)\]", dynamic)
            self.assertEqual(values, [recorded[name]], name)
            for entry in recorded[name].split(":"):
                self.assertTrue(entry == "$ORIGIN" or entry.startswith("$ORIGIN/"), (name, entry))
                directory = (path.parent / entry.removeprefix("$ORIGIN").lstrip("/")).resolve()
                self.assertTrue(directory.is_relative_to(self.package), (name, entry))
            table = subprocess.check_output(["/usr/bin/ldd", str(path)],
                                             env=env, text=True)
            self.assertNotIn("not found", table, name)
            resolved = re.findall(r"=> (/.+?) \(0x[0-9a-fA-F]+\)", table)
            for library in resolved:
                if not allowed_system.fullmatch(Path(library).name):
                    self.assertTrue(Path(library).resolve().is_relative_to(self.package), (name, library))
        if info["platform"] == "rhel8-x86_64":
            self.assertLessEqual(tuple(map(int, info["max_required_glibc"].split("."))), (2, 28))
        else:
            self.assertIn("libstdc++6", info["licenses"])
            self.assertIn("libcrypt1", info["licenses"])

    def test_rhel_pardiso_sweep_uses_bundled_mkl(self):
        if self.info["platform"] != "rhel8-x86_64":
            self.skipTest("oneMKL smoke is required for RHEL 8 packages")
        work = self.root / "short PARDISO sweep"
        cmd = synthetic_cmd(work)
        text = cmd.read_text(encoding="utf-8")
        cmd.write_text(text.replace("Voltage=10.0", "Voltage=0.02").replace("Intervals=200", "Intervals=4")
                       .replace("InitialStep=1e-3", "InitialStep=0.25").replace("MaxStep=0.025", "MaxStep=0.5"),
                       encoding="utf-8")
        env = dict(self.env, VELA_LINEAR_SOLVER="pardiso_mkl", LD_DEBUG="libs",
                   LD_DEBUG_OUTPUT=str(work / "ld-debug"))
        done = subprocess.run([str(self.package / "run-sd-sim"), str(cmd), "--allow-lossy",
                               "--exit-on-failure", "--tdr-format=hdf5"],
                              cwd=work, env=env, capture_output=True, text=True, encoding="utf-8", timeout=90)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        manifest = work / (cmd.stem + "_vela") / "run_manifest.json"
        require_final_tdr(json.loads(manifest.read_text(encoding="utf-8")))
        _, rows = read_plt_document(next(work.glob("*.plt")).read_text(encoding="utf-8"))
        self.assertAlmostEqual(rows[-1]["anode"]["outer_voltage_V"], 0.02)
        loaded = [Path(line.split("calling init:", 1)[1].strip()).resolve()
                  for log in work.glob("ld-debug.*")
                  for line in log.read_text(encoding="utf-8").splitlines()
                  if "calling init:" in line and "libmkl_" in line]
        self.assertTrue({"libmkl_rt.so.3", "libmkl_core.so.3", "libmkl_sequential.so.3"} <= {p.name for p in loaded})
        self.assertTrue(all(p.is_relative_to(self.package / "lib") for p in loaded), loaded)

    def test_no_system_python_unicode_iv_and_parameter_export(self):
        self.assertIsNone(shutil.which("python", path=self.env["PATH"]))
        self.assertIsNone(shutil.which("python3", path=self.env["PATH"]))
        original_files = {p.relative_to(self.package) for p in self.package.rglob("*") if p.is_file()}
        root = self.root / "simulation \u6d4b\u8bd5"
        cmd = synthetic_cmd(root, "iv \u4e2d\u6587")
        # -P must work from the extracted root launcher, then be consumed by File Parameter.
        (root / "models.par").unlink()
        done = subprocess.run([str(self.package / self.launcher.name), "device", "-P"], cwd=root,
            env=self.env, capture_output=True, text=True, encoding="utf-8", timeout=30)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertEqual({p.relative_to(self.package) for p in self.package.rglob("*") if p.is_file()}, original_files,
                         "Running bundled Python must not write shared package caches")
        self.assertEqual((root / "models.par").read_bytes(),
                         (self.package / "share/vela/materials/models.par").read_bytes())
        done = run(self.launcher, cmd, env=self.env)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertNotIn("using Python from PATH", done.stderr)
        names, rows = read_plt_document(next(root.glob("*.plt")).read_text(encoding="utf-8"))
        self.assertEqual(names, ["anode", "cathode"])
        self.assertEqual(rows[-1]["anode"]["outer_voltage_V"], 10.0)
        self.assertTrue(list(root.glob("*.vtu")))
        self.assertTrue(list(root.glob("*.pvd")))
        # Unicode stems have the documented content-hash fallback workspace.
        reports = list(root.glob("*_vela/run_manifest.json"))
        self.assertEqual(len(reports), 1)
        info = json.loads(reports[0].read_text(encoding="utf-8"))
        self.assertTrue(all(stage["goal_reached"] for stage in info["stages"]))
        self.assertFalse(list(root.glob("*_vela/.lock")))
        importer = self.package / "bin" / ("sentaurus_import.exe" if os.name == "nt" else "sentaurus_import")
        done = subprocess.run([str(importer), "--help"], env=self.env, capture_output=True,
                              text=True, encoding="utf-8", timeout=30)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertEqual({p.relative_to(self.package) for p in self.package.rglob("*") if p.is_file()}, original_files)

if __name__ == "__main__":
    unittest.main()
