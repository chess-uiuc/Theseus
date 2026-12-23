#!/usr/bin/env python3
"""Focused regression tests for scripts/run_theseus.sh."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
HARNESS = ROOT / "scripts" / "run_theseus.sh"
FRONTERA_LAUNCHER = ROOT / "scripts" / "launch_frontera_device.sh"


class HarnessFixture:
    def __init__(self, tempdir: str):
        self.root = Path(tempdir)
        self.bindir = self.root / "bin"
        self.builddir = self.root / "build"
        self.scriptsdir = self.root / "scripts"
        self.bindir.mkdir()
        self.builddir.mkdir()
        self.scriptsdir.mkdir()
        shutil.copy(FRONTERA_LAUNCHER, self.scriptsdir)

        self.config = self.root / "Case" / "config.json"
        self.config.parent.mkdir()
        self.config.write_text(
            json.dumps(
                {
                    "runTime": {
                        "visualize": True,
                        "paraview": True,
                        "visit": False,
                        "output_file_path": "unused",
                        "checkpoint_load": False,
                        "mesh_file": "mesh.file",
                    }
                }
            ),
            encoding="utf-8",
        )

        self._write_launcher("mpiexec", 2)
        self._write_launcher("custom-launcher", 2)
        self._write_launcher("ibrun", 2)
        self._write_launcher("flux", 6)
        self._write_hostname()
        self._write_theseus()

    def _write_launcher(self, name: str, shift_count: int) -> None:
        launcher = self.bindir / name
        launcher.write_text(
            "#!/usr/bin/env bash\n"
            f"printf '{name}' >> \"$LAUNCH_LOG\"\n"
            "printf ' <%s>' \"$@\" >> \"$LAUNCH_LOG\"\n"
            "printf '\\n' >> \"$LAUNCH_LOG\"\n"
            f"shift {shift_count}\n"
            "exec \"$@\"\n",
            encoding="utf-8",
        )
        launcher.chmod(0o755)

    def _write_hostname(self) -> None:
        hostname = self.bindir / "hostname"
        hostname.write_text(
            "#!/usr/bin/env bash\nprintf '%s\\n' \"$TEST_HOSTNAME\"\n",
            encoding="utf-8",
        )
        hostname.chmod(0o755)

    def _write_theseus(self) -> None:
        executable = self.builddir / "theseus"
        executable.write_text(
            f"#!{sys.executable}\n"
            "import json, os, pathlib, sys\n"
            "config_path = pathlib.Path(sys.argv[sys.argv.index('-c') + 1])\n"
            "config = json.loads(config_path.read_text())\n"
            "pathlib.Path(os.environ['PATCHED_CONFIG_COPY']).write_text(json.dumps(config))\n"
            "mode = os.environ.get('FAKE_OUTPUT_MODE', 'none')\n"
            "pv = pathlib.Path(config['runTime'].get('visualization', {}).get('directory', 'ParaView'))\n"
            "if mode != 'none':\n"
            "    pv.mkdir()\n"
            "    datasets = []\n"
            "    if mode != 'restart':\n"
            "        cycle0 = pv / 'Cycle000000'\n"
            "        cycle0.mkdir()\n"
            "        (cycle0 / 'data.pvtu').touch()\n"
            "        datasets.append('Cycle000000/data.pvtu')\n"
            "    if mode in ('complete', 'restart'):\n"
            "        final_step = config['runTime'].get('nsteps_max', 7)\n"
            "        final = pv / f'Cycle{final_step:06d}'\n"
            "        final.mkdir(exist_ok=True)\n"
            "        (final / 'data.pvtu').touch()\n"
            "        datasets.append(f'Cycle{final_step:06d}/data.pvtu')\n"
            "    body = ''.join(f'<DataSet file=\\\"{item}\\\"/>' for item in datasets)\n"
            "    (pv / (pv.name + '.pvd')).write_text(f'<VTKFile><Collection>{body}</Collection></VTKFile>')\n",
            encoding="utf-8",
        )
        executable.chmod(0o755)

    def run(self, *args: str, hostname: str = "workstation", output: str = "none",
            launcher: str | None = None, harness: Path | None = None):
        env = os.environ.copy()
        env.update(
            {
                "PATH": f"{self.bindir}:{env['PATH']}",
                "PYTHON": sys.executable,
                "TEST_HOSTNAME": hostname,
                "FAKE_OUTPUT_MODE": output,
                "LAUNCH_LOG": str(self.root / "launcher.log"),
                "PATCHED_CONFIG_COPY": str(self.root / "patched-config.json"),
                "NGPU": "4",
            }
        )
        env.pop("THESEUS_MPI_LAUNCHER", None)
        if launcher is not None:
            env["THESEUS_MPI_LAUNCHER"] = launcher
        return subprocess.run(
            ["/bin/bash", str(harness or HARNESS), "-b", str(self.builddir), *args, "-c", str(self.config)],
            cwd=self.root,
            env=env,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=False,
        )

    def checkpoint(self, cycle, *, ranks=2, folder="Checkpoints", metadata=True,
                   files=None, empty_rank=None, extra_metadata=None):
        directory = self.root / "RunTheseus/Case" / folder / f"Cycle{cycle}"
        directory.mkdir(parents=True, exist_ok=True)
        if metadata:
            values = {"cycle": cycle, "time": cycle * 0.001, "mpi_ranks": ranks}
            values.update(extra_metadata or {})
            (directory / f"checkpoint_cycle_{cycle}.json").write_text(json.dumps(values))
        for rank in range(ranks if files is None else files):
            data = b"" if rank == empty_rank else b"checkpoint fixture"
            (directory / f"checkpoint_cycle_{cycle}.{rank:08d}.chk").write_bytes(data)
        return directory

    def patched_config(self):
        return json.loads((self.root / "patched-config.json").read_text())

    def launcher_log(self):
        return (self.root / "launcher.log").read_text()


class RunTheseusHarnessTests(unittest.TestCase):
    def test_copied_scripts_use_config_local_inputs(self):
        for hostname in ("workstation", "gh001"):
            with self.subTest(hostname=hostname), tempfile.TemporaryDirectory() as tempdir:
                fixture = HarnessFixture(tempdir)
                for name in ("run_theseus.sh", "launch_delta_device.sh"):
                    shutil.copy(ROOT / "scripts" / name, fixture.scriptsdir)
                fixture._write_launcher("srun", 4)
                (fixture.config.parent / "mesh.file").touch()
                (fixture.config.parent / "profile.dat").touch()
                config = json.loads(fixture.config.read_text())
                config["runTime"]["conditions"] = {"boundary_conditions": {
                    "Inflow": {"type": "characteristic-radial-inlet", "file": "profile.dat"}}}
                config["runTime"]["conditions"]["initial_conditions"] = {"physical_profile": {
                    "type": "radial-profile", "file": "profile.dat", "pressure": 10000}}
                fixture.config.write_text(json.dumps(config))
                result = fixture.run("-P", "-R", "-k", "-o", str(fixture.root / "relocated"),
                                     hostname=hostname, harness=fixture.scriptsdir / "run_theseus.sh")
                self.assertEqual(result.returncode, 0, result.stdout)
                runtime = fixture.patched_config()["runTime"]
                self.assertEqual(runtime["mesh_file"], str((fixture.config.parent / "mesh.file").resolve()))
                self.assertEqual(runtime["conditions"]["boundary_conditions"]["Inflow"]["file"],
                                 str((fixture.config.parent / "profile.dat").resolve()))
                self.assertEqual(runtime["conditions"]["initial_conditions"]["physical_profile"]["file"],
                                 str((fixture.config.parent / "profile.dat").resolve()))

    def test_legacy_inputs_are_based_on_launch_directory(self):
        for copied in (False, True):
            with self.subTest(copied=copied), tempfile.TemporaryDirectory() as tempdir:
                fixture = HarnessFixture(tempdir)
                shutil.copy(HARNESS, fixture.scriptsdir)
                inputs = fixture.root / "legacy-inputs"
                inputs.mkdir()
                (inputs / "mesh.file").touch()
                (inputs / "profile.dat").touch()
                config = json.loads(fixture.config.read_text())
                config["runTime"]["mesh_file"] = "../../legacy-inputs/mesh.file"
                config["runTime"]["conditions"] = {"boundary_conditions": {
                    "Inflow": {"type": "radial-profile", "file": "../../legacy-inputs/profile.dat"}}}
                fixture.config.write_text(json.dumps(config))
                result = fixture.run("-P", "-R", "-k", "-o", str(fixture.root / "relocated"),
                                     harness=fixture.scriptsdir / "run_theseus.sh" if copied else HARNESS)
                self.assertEqual(result.returncode, 0, result.stdout)
                runtime = fixture.patched_config()["runTime"]
                self.assertEqual(runtime["mesh_file"], str((inputs / "mesh.file").resolve()))
                self.assertEqual(runtime["conditions"]["boundary_conditions"]["Inflow"]["file"],
                                 str((inputs / "profile.dat").resolve()))

    def test_config_local_inputs_survive_relocated_run(self):
        for boundary_type in ("radial-profile", "characteristic-radial-inlet", "cpg-radial-profile"):
            with self.subTest(boundary_type=boundary_type), tempfile.TemporaryDirectory() as tempdir:
                fixture = HarnessFixture(tempdir)
                for folder in (fixture.root, fixture.config.parent):
                    (folder / "mesh.file").write_text(str(folder))
                    (folder / "profile.dat").write_text(str(folder))
                database = fixture.config.parent / "database"
                database.mkdir()
                config = json.loads(fixture.config.read_text())
                config["runTime"]["database_path"] = "database"
                config["runTime"]["conditions"] = {"boundary_conditions": {
                    "Inflow": {"type": boundary_type, "file": "profile.dat"}}}
                original = json.dumps(config)
                fixture.config.write_text(original)
                result = fixture.run("-P", "-R", "-k", "-o", str(fixture.root / "separate outputs"))
                self.assertEqual(result.returncode, 0, result.stdout)
                patched = fixture.patched_config()["runTime"]
                self.assertEqual(patched["mesh_file"], str((fixture.config.parent / "mesh.file").resolve()))
                self.assertEqual(patched["conditions"]["boundary_conditions"]["Inflow"]["file"],
                                 str((fixture.config.parent / "profile.dat").resolve()))
                self.assertEqual(patched["database_path"], str(database.resolve()))
                self.assertEqual(fixture.config.read_text(), original)

    def test_absolute_input_paths_remain_unchanged(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            config = json.loads(fixture.config.read_text())
            mesh = str(fixture.root / "external" / "mesh.msh")
            profile = str(fixture.root / "external" / "profile.dat")
            config["runTime"]["mesh_file"] = mesh
            config["runTime"]["conditions"] = {"boundary_conditions": {
                "Inflow": {"type": "characteristic-radial-inlet", "file": profile}}}
            fixture.config.write_text(json.dumps(config))
            result = fixture.run("-k")
            self.assertEqual(result.returncode, 0, result.stdout)
            patched = fixture.patched_config()["runTime"]
            self.assertEqual(patched["mesh_file"], mesh)
            self.assertEqual(patched["conditions"]["boundary_conditions"]["Inflow"]["file"], profile)

    def test_gh_launcher_is_found_outside_source(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            fixture._write_launcher("srun", 4)
            result = fixture.run("-k", hostname="gh001")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertTrue(fixture.launcher_log().startswith("srun"))
    def test_canonical_visualization_overrides_do_not_insert_legacy_flags(self):
        for arguments, enabled in ((("-k",), True), (("-z",), False)):
            with self.subTest(arguments=arguments), tempfile.TemporaryDirectory() as temporary:
                fixture = HarnessFixture(temporary)
                config = json.loads(fixture.config.read_text())
                runtime = config["runTime"]
                for key in ("visualize", "paraview", "visit"):
                    runtime.pop(key)
                runtime["visualization"] = {"enabled": True, "time_interval": 1e-6}
                fixture.config.write_text(json.dumps(config))
                result = fixture.run(*arguments)
                self.assertEqual(result.returncode, 0, result.stdout)
                patched = fixture.patched_config()["runTime"]
                self.assertEqual(patched["visualization"]["enabled"], enabled)
                self.assertEqual(patched["visualization"]["time_interval"], 1e-6)
                self.assertNotIn("visualize", patched)
                self.assertNotIn("visit", patched)
                self.assertNotIn("paraview", patched)

    def test_zero_checkpoint_selection_supports_legacy_and_canonical_directories(self):
        for modern in (False, True):
            for selector in (("-L",), ("-C", "0")):
                with self.subTest(modern=modern, selector=selector), tempfile.TemporaryDirectory() as temporary:
                    fixture = HarnessFixture(temporary)
                    config = json.loads(fixture.config.read_text())
                    runtime = config["runTime"]
                    folder = "Restart" if modern else "Checkpoints"
                    if modern:
                        runtime.pop("checkpoint_load")
                        runtime["checkpoint"] = {"enabled": True, "directory": folder}
                    fixture.config.write_text(json.dumps(config))
                    fixture.checkpoint(0, folder=folder)
                    result = fixture.run(*selector, "-k")
                    self.assertEqual(result.returncode, 0, result.stdout)
                    patched = fixture.patched_config()["runTime"]
                    if modern:
                        self.assertEqual(patched["checkpoint"]["restart_cycle"], 0)
                        self.assertNotIn("checkpoint_load", patched)
                        self.assertNotIn("checkpoint_cycle", patched)
                    else:
                        self.assertEqual(patched["checkpoint_cycle"], 0)
                        self.assertTrue(patched["checkpoint_load"])

    def test_canonical_restart_is_disabled_by_default_and_preserved_with_R(self):
        for arguments, loading in ((("-k",), False), (("-R", "-k"), True)):
            with self.subTest(arguments=arguments), tempfile.TemporaryDirectory() as temporary:
                fixture = HarnessFixture(temporary)
                config = json.loads(fixture.config.read_text())
                config["runTime"].pop("checkpoint_load")
                config["runTime"]["checkpoint"] = {"restart_cycle": 0}
                fixture.config.write_text(json.dumps(config))
                result = fixture.run(*arguments)
                self.assertEqual(result.returncode, 0, result.stdout)
                runtime = fixture.patched_config()["runTime"]
                self.assertEqual("restart_cycle" in runtime["checkpoint"], loading)
                self.assertNotIn("checkpoint_load", runtime)

    def test_restart_output_check_accepts_new_output_without_cycle_zero(self):
        with tempfile.TemporaryDirectory() as temporary:
            fixture = HarnessFixture(temporary)
            fixture.checkpoint(3)
            result = fixture.run("-C", "3", "-n", "7", output="restart")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertFalse((fixture.root / "RunTheseus/Case/ParaView/Cycle000000").exists())

    def test_zero_step_restart_output_check_requires_no_new_files(self):
        with tempfile.TemporaryDirectory() as temporary:
            fixture = HarnessFixture(temporary)
            fixture.checkpoint(0)
            config = json.loads(fixture.config.read_text())
            config["runTime"]["final_time"] = 0.0
            fixture.config.write_text(json.dumps(config))
            result = fixture.run("-C", "0", output="none")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertFalse((fixture.root / "RunTheseus/Case/ParaView").exists())

    def test_output_check_uses_canonical_visualization_directory(self):
        with tempfile.TemporaryDirectory() as temporary:
            fixture = HarnessFixture(temporary)
            config = json.loads(fixture.config.read_text())
            for key in ("visualize", "visit", "paraview"):
                config["runTime"].pop(key)
            config["runTime"]["visualization"] = {"enabled": True, "directory": "Viz"}
            fixture.config.write_text(json.dumps(config))
            result = fixture.run(output="complete")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertTrue((fixture.root / "RunTheseus/Case/Viz/Viz.pvd").is_file())

    def test_k_disables_check_without_disabling_visualization(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            result = fixture.run("-k", output="none")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertTrue(fixture.patched_config()["runTime"]["visualize"])

    def test_z_disables_visualization_and_output_check(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            result = fixture.run("-z", output="none")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertFalse(fixture.patched_config()["runTime"]["visualize"])
            self.assertFalse((fixture.root / "RunTheseus" / "Case" / "ParaView").exists())

    def test_restart_is_disabled_by_default(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            config = json.loads(fixture.config.read_text())
            config["runTime"]["checkpoint_load"] = True
            fixture.config.write_text(json.dumps(config), encoding="utf-8")

            result = fixture.run("-k")

            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertFalse(fixture.patched_config()["runTime"]["checkpoint_load"])

    def test_R_preserves_restart_configuration(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            config = json.loads(fixture.config.read_text())
            config["runTime"]["checkpoint_load"] = True
            fixture.config.write_text(json.dumps(config), encoding="utf-8")

            result = fixture.run("-R", "-k")

            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertTrue(fixture.patched_config()["runTime"]["checkpoint_load"])

    def test_latest_starts_fresh_when_checkpoints_do_not_exist(self):
        for empty_directory in (False, True):
            for preserve in (False, True):
                with self.subTest(empty_directory=empty_directory, preserve=preserve), tempfile.TemporaryDirectory() as temporary:
                    fixture = HarnessFixture(temporary)
                    folder = fixture.root / "RunTheseus/Case/Checkpoints"
                    if empty_directory:
                        folder.mkdir(parents=True)
                    config = json.loads(fixture.config.read_text())
                    config["runTime"].update(checkpoint_load=True, checkpoint_cycle=75,
                                             checkpoint_save=True, checkpoint_dt=0.0005)
                    if preserve:
                        config["runTime"]["output_file_path"] = "."
                    fixture.config.write_text(json.dumps(config))
                    original = fixture.config.read_bytes()
                    options = ("-L", "-P", "-k") if preserve else ("-L", "-k")
                    result = fixture.run(*options)
                    self.assertEqual(result.returncode, 0, result.stdout)
                    runtime = fixture.patched_config()["runTime"]
                    self.assertFalse(runtime["checkpoint_load"])
                    self.assertEqual(runtime["checkpoint_cycle"], 0)
                    self.assertTrue(runtime["checkpoint_save"])
                    self.assertEqual(runtime["checkpoint_dt"], 0.0005)
                    self.assertIn("starting fresh from initial conditions (cycle 0)", result.stdout)
                    self.assertIn("mpiexec", fixture.launcher_log())
                    self.assertEqual(fixture.config.read_bytes(), original)

    def test_canonical_latest_starts_fresh_when_checkpoints_do_not_exist(self):
        for empty_directory in (False, True):
            for preserve in (False, True):
                with self.subTest(empty_directory=empty_directory, preserve=preserve), tempfile.TemporaryDirectory() as temporary:
                    fixture = HarnessFixture(temporary)
                    folder = fixture.root / "RunTheseus/Case/saved-states"
                    if empty_directory:
                        folder.mkdir(parents=True)
                    config = json.loads(fixture.config.read_text())
                    runtime = config["runTime"]
                    runtime.pop("checkpoint_load")
                    runtime["checkpoint"] = {
                        "enabled": True, "directory": "saved-states",
                        "restart_cycle": 75, "step_interval": 1000,
                    }
                    if preserve:
                        runtime["output_file_path"] = "."
                    fixture.config.write_text(json.dumps(config))
                    original = fixture.config.read_bytes()
                    options = ("-L", "-P", "-k") if preserve else ("-L", "-k")
                    result = fixture.run(*options)
                    self.assertEqual(result.returncode, 0, result.stdout)
                    patched = fixture.patched_config()["runTime"]
                    self.assertEqual(patched["checkpoint"], {
                        "enabled": True, "directory": "saved-states", "step_interval": 1000,
                    })
                    self.assertNotIn("checkpoint_load", patched)
                    self.assertNotIn("checkpoint_cycle", patched)
                    self.assertIn("starting fresh from initial conditions (cycle 0)", result.stdout)
                    self.assertEqual(fixture.config.read_bytes(), original)

    def test_latest_missing_custom_checkpoint_folder_starts_fresh_with_P(self):
        with tempfile.TemporaryDirectory() as temporary:
            fixture = HarnessFixture(temporary)
            config = json.loads(fixture.config.read_text())
            config["runTime"].update(output_file_path="results", checkpoints_folder="saved-states",
                                     checkpoint_load=True, checkpoint_cycle=12)
            fixture.config.write_text(json.dumps(config))
            result = fixture.run("-L", "-P", "-k")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertIn("results/saved-states", result.stdout)
            self.assertFalse(fixture.patched_config()["runTime"]["checkpoint_load"])
            self.assertEqual(fixture.patched_config()["runTime"]["checkpoint_cycle"], 0)

    def test_latest_selects_numeric_highest_complete_checkpoint(self):
        with tempfile.TemporaryDirectory() as temporary:
            fixture = HarnessFixture(temporary)
            fixture.checkpoint(9)
            fixture.checkpoint(10)
            fixture.checkpoint(100, files=1)
            fixture.checkpoint(101, metadata=False)
            fixture.checkpoint(102, empty_rank=1)
            malformed = fixture.checkpoint(103)
            (malformed / "checkpoint_cycle_103.json").write_text("{broken")
            result = fixture.run("-L", "-k")
            self.assertEqual(result.returncode, 0, result.stdout)
            runtime = fixture.patched_config()["runTime"]
            self.assertTrue(runtime["checkpoint_load"])
            self.assertEqual(runtime["checkpoint_cycle"], 10)
            self.assertTrue((fixture.root / "RunTheseus/Case/Checkpoints/Cycle100").exists())

    def test_explicit_cycle_overrides_json_and_does_not_select_latest(self):
        with tempfile.TemporaryDirectory() as temporary:
            fixture = HarnessFixture(temporary)
            fixture.checkpoint(3)
            fixture.checkpoint(20)
            config = json.loads(fixture.config.read_text())
            config["runTime"].update(checkpoint_load=False, checkpoint_cycle=40)
            fixture.config.write_text(json.dumps(config))
            result = fixture.run("-C", "3", "-k")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertEqual(fixture.patched_config()["runTime"]["checkpoint_cycle"], 3)
            self.assertTrue(fixture.patched_config()["runTime"]["checkpoint_load"])

    def test_latest_honors_custom_output_and_checkpoint_folder_with_P(self):
        with tempfile.TemporaryDirectory() as temporary:
            fixture = HarnessFixture(temporary)
            fixture.checkpoint(12, folder="unused/custom-checkpoints")
            config = json.loads(fixture.config.read_text())
            config["runTime"]["checkpoints_folder"] = "custom-checkpoints"
            fixture.config.write_text(json.dumps(config))
            result = fixture.run("-P", "-L", "-k")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertEqual(fixture.patched_config()["runTime"]["checkpoint_cycle"], 12)

    def test_latest_skips_incompatible_rank_count_and_order(self):
        with tempfile.TemporaryDirectory() as temporary:
            fixture = HarnessFixture(temporary)
            fixture.checkpoint(10, extra_metadata={"order": 2})
            fixture.checkpoint(20, extra_metadata={"order": 3})
            fixture.checkpoint(30, ranks=3)
            result = fixture.run("-L", "-y", "2", "-k")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertEqual(fixture.patched_config()["runTime"]["checkpoint_cycle"], 10)

    def test_selection_failure_never_launches_solver(self):
        for selection in (("-L",), ("-C", "5")):
            with self.subTest(selection=selection), tempfile.TemporaryDirectory() as temporary:
                fixture = HarnessFixture(temporary)
                fixture.checkpoint(5, files=1)
                result = fixture.run(*selection, "-k")
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertFalse((fixture.root / "launcher.log").exists())

    def test_explicit_missing_cycle_does_not_fall_back(self):
        with tempfile.TemporaryDirectory() as temporary:
            fixture = HarnessFixture(temporary)
            fixture.checkpoint(10)
            result = fixture.run("-C", "20", "-k")
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertFalse((fixture.root / "launcher.log").exists())

    def test_selectors_reject_wipe_before_removing_checkpoint_files(self):
        for selection in (("-L",), ("-C", "10")):
            with self.subTest(selection=selection), tempfile.TemporaryDirectory() as temporary:
                fixture = HarnessFixture(temporary)
                directory = fixture.checkpoint(10)
                result = fixture.run(*selection, "-w", "-k")
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertTrue(directory.exists())
                self.assertFalse((fixture.root / "launcher.log").exists())

    def test_invalid_or_conflicting_selectors_are_rejected(self):
        for selection in (("-C", "-1"), ("-C", "abc"),
                          ("-L", "-C", "10"), ("-C", "10", "-L")):
            with self.subTest(selection=selection), tempfile.TemporaryDirectory() as temporary:
                fixture = HarnessFixture(temporary)
                result = fixture.run(*selection, "-k")
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertFalse((fixture.root / "launcher.log").exists())

    def test_mesh_filename_keeps_configured_directory(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            config = json.loads(fixture.config.read_text())
            config["runTime"]["mesh_file"] = "configured/mesh.file"
            fixture.config.write_text(json.dumps(config), encoding="utf-8")

            result = fixture.run("-m", "replacement.msh", "-k")

            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertEqual(
                fixture.patched_config()["runTime"]["mesh_file"],
                "configured/replacement.msh",
            )

    def test_relative_mesh_path_is_resolved_from_launch_directory(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)

            result = fixture.run("-m", "user-meshes/replacement.msh", "-k")

            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertEqual(
                fixture.patched_config()["runTime"]["mesh_file"],
                str(fixture.root.resolve() / "user-meshes" / "replacement.msh"),
            )

    def test_absolute_mesh_path_is_used_unchanged(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            mesh = fixture.root / "external-meshes" / "replacement.msh"

            result = fixture.run("-m", str(mesh), "-k")

            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertEqual(
                fixture.patched_config()["runTime"]["mesh_file"], str(mesh)
            )

    def test_cfl_override_enables_variable_timestep(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            config = json.loads(fixture.config.read_text())
            config["runTime"]["variable_dt"] = False
            config["runTime"]["dt"] = 0.25
            fixture.config.write_text(json.dumps(config), encoding="utf-8")

            result = fixture.run("-s", "0.125", "-k")

            self.assertEqual(result.returncode, 0, result.stdout)
            runtime = fixture.patched_config()["runTime"]
            self.assertTrue(runtime["variable_dt"])
            self.assertEqual(runtime["cfl"], 0.125)

    def test_fixed_timestep_and_cfl_overrides_are_mutually_exclusive(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)

            result = fixture.run("-t", "0.01", "-s", "0.1", "-k")

            self.assertEqual(result.returncode, 2, result.stdout)
            self.assertIn("choose either -t TIMESTEP or -s CFL", result.stdout)

    def test_explicit_step_check_requires_final_cycle(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            result = fixture.run("-n", "7", output="initial")
            self.assertEqual(result.returncode, 1, result.stdout)
            self.assertIn("Cycle000007", result.stdout)

    def test_final_time_check_requires_distinct_existing_datasets(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            result = fixture.run(output="initial")
            self.assertEqual(result.returncode, 1, result.stdout)
            self.assertIn("distinct first and last datasets", result.stdout)

            result = fixture.run(output="complete")
            self.assertEqual(result.returncode, 0, result.stdout)

    def test_platform_launch_commands_are_preserved(self):
        cases = [
            ("workstation", ("mpiexec", "<-n> <5>")),
            ("tuo123", ("flux", "<run> <--exclusive> <-N> <3> <-n> <5>")),
            ("front123", ("ibrun", "<-n> <5> <../device_launcher.sh>")),
            ("c1-2", ("ibrun", "<-n> <5> <../device_launcher.sh>")),
        ]
        for hostname, expected in cases:
            with self.subTest(hostname=hostname), tempfile.TemporaryDirectory() as tempdir:
                fixture = HarnessFixture(tempdir)
                extra = ("-k", "-p", "5")
                if hostname.startswith("tuo"):
                    extra += ("-H", "3")
                result = fixture.run(*extra, hostname=hostname)
                self.assertEqual(result.returncode, 0, result.stdout)
                log = fixture.launcher_log()
                self.assertTrue(log.startswith(expected[0]), log)
                self.assertIn(expected[1], log)

    def test_one_explicit_launcher_override_precedes_platform_detection(self):
        with tempfile.TemporaryDirectory() as tempdir:
            fixture = HarnessFixture(tempdir)
            launcher = str(fixture.bindir / "custom-launcher")
            result = fixture.run("-k", "-p", "5", hostname="front123",
                                 launcher=launcher)
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertTrue(fixture.launcher_log().startswith("custom-launcher"))


if __name__ == "__main__":
    unittest.main()
