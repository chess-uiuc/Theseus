#!/usr/bin/env python3
"""End-to-end checkpoint, restart, and visualization equivalence test."""

from __future__ import annotations

import argparse
import json
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path

from integration_support import run_simulation, work_directory


def run(executable: Path, config: Path, device: str, restart_selection=None) -> str:
    result = run_simulation(executable, config, 2, device, timeout=60,
                            restart_selection=restart_selection)
    if result.returncode != 0:
        raise RuntimeError(f"Theseus exited with {result.returncode}:\n{result.stdout}")
    return result.stdout


def write_config(base: dict, path: Path, output: Path, *, load: bool) -> None:
    config = json.loads(json.dumps(base))
    runtime = config["runTime"]
    runtime.update(
        {
            "mesh_file": str(Path(runtime["mesh_file"]).resolve()),
            "output_file_path": str(output),
            "visualize": True,
            "paraview": True,
            "visit": False,
            "vis_steps": 1,
            "checkpoint_save": True,
            "checkpoint_load": load,
            "checkpoint_cycle": 1,
            "checkpoint_dt": 0.001,
            "variable_dt": False,
            "dt": 0.001,
            "final_time": 1.0,
            "nsteps_max": 2,
        }
    )
    path.write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")


def compare_output_trees(continuous: Path, restarted: Path) -> None:
    continuous_files = {
        path.relative_to(continuous): path
        for path in continuous.rglob("*") if path.is_file()
    }
    restarted_files = {
        path.relative_to(restarted): path
        for path in restarted.rglob("*") if path.is_file()
    }
    if continuous_files.keys() != restarted_files.keys():
        raise RuntimeError(
            "Restarted visualization file set differs from uninterrupted run: "
            f"{sorted(continuous_files)} != {sorted(restarted_files)}"
        )
    for relative, continuous_file in continuous_files.items():
        if continuous_file.read_bytes() != restarted_files[relative].read_bytes():
            raise RuntimeError(
                f"Restarted visualization file differs at {relative}"
            )


def compare_collections(expected: Path, actual: Path) -> None:
    def entries(output):
        collection = output / "ParaView/ParaView.pvd"
        datasets = ET.parse(collection).findall(".//DataSet")
        values = [(float(entry.attrib["timestep"]), entry.attrib["file"])
                  for entry in datasets]
        if len(values) != len(set(values)):
            raise RuntimeError(f"Duplicate collection entries in {collection}")
        for _, relative in values:
            if not (collection.parent / relative).is_file():
                raise RuntimeError(f"Missing visualization referenced by {collection}: {relative}")
        return values
    if entries(expected) != entries(actual):
        raise RuntimeError(f"Restart discarded or duplicated visualization history: "
                           f"{entries(expected)} != {entries(actual)}")


def check_periodic_mesh_refinement(base: dict, root: Path,
                                   executable: Path, device: str) -> None:
    # The vortex mesh has nine quads and no physical boundary elements.
    # Exercise NC conversion without serial refinement, then refine after
    # distribution. Keep the conforming opt-out covered as well.
    for name, use_nc_mesh, parallel_levels in (
        ("periodic-nc", True, 0),
        ("periodic-nc-parallel-refinement", True, 1),
        ("periodic-conforming", False, 0),
    ):
        output = root / name
        output.mkdir()
        config_path = root / f"{name}.json"
        write_config(base, config_path, output, load=False)
        config = json.loads(config_path.read_text())
        config["runTime"].update(
            periodic=True,
            use_nc_mesh=use_nc_mesh,
            ser_ref_levels=0,
            par_ref_levels=parallel_levels,
            nsteps_max=1,
        )
        config_path.write_text(json.dumps(config, indent=2) + "\n")
        run(executable, config_path, device)

        checkpoint = output / "Checkpoints/Cycle1"
        metadata = json.loads((checkpoint / "checkpoint_cycle_1.json").read_text())
        expected_elements = 9 * 4 ** parallel_levels
        if metadata["global_elements"] != expected_elements:
            raise RuntimeError(
                f"{name} has {metadata['global_elements']} elements, "
                f"expected {expected_elements}"
            )
        for rank in range(2):
            state = checkpoint / f"checkpoint_cycle_1.{rank:08d}.chk"
            if state.stat().st_size == 0:
                raise RuntimeError(f"Empty checkpoint for {name}, rank {rank}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--axisymmetric", action="store_true")
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    case = args.source / (
        "TestCases/Axisymmetric/Euler/UniformFlow"
        if args.axisymmetric else "TestCases/Euler/2D/IsentropicVortex"
    )
    base = json.loads((case / "config.json").read_text(encoding="utf-8"))
    # Make the case mesh independent of this test's temporary working directory.
    original_mesh = base["runTime"]["mesh_file"]
    mesh_name = Path(original_mesh).name
    mesh_matches = list((args.source / "TestCases").rglob(mesh_name))
    if len(mesh_matches) != 1:
        raise RuntimeError(
            f"Expected one test mesh named {mesh_name}, found {mesh_matches}"
        )
    base["runTime"]["mesh_file"] = str(mesh_matches[0].resolve())

    with work_directory(prefix="theseus-restart-") as tempdir:
        root = Path(tempdir)
        continuous = root / "continuous"
        restarted = root / "restarted"
        continuous.mkdir()
        restarted.mkdir()

        continuous_config = root / "continuous.json"
        restart_config = root / "restart.json"
        write_config(base, continuous_config, continuous, load=False)
        run(args.executable.resolve(), continuous_config, args.device)

        source_cycle = continuous / "Checkpoints/Cycle1"
        if not source_cycle.is_dir():
            raise RuntimeError(f"Initial run did not create {source_cycle}")
        shutil.copytree(source_cycle, restarted / "Checkpoints/Cycle1")
        shutil.copytree(continuous / "ParaView", restarted / "ParaView")

        write_config(base, restart_config, restarted, load=True)
        run(args.executable.resolve(), restart_config, args.device)

        for rank in range(2):
            filename = f"checkpoint_cycle_2.{rank:08d}.chk"
            continuous_state = continuous / "Checkpoints/Cycle2" / filename
            restarted_state = restarted / "Checkpoints/Cycle2" / filename
            if continuous_state.read_bytes() != restarted_state.read_bytes():
                raise RuntimeError(
                    f"Restarted rank {rank} state differs from the uninterrupted state at cycle 2"
                )

        metadata = json.loads(
            (restarted / "Checkpoints/Cycle2/checkpoint_cycle_2.json").read_text()
        )
        required = {
            "format_version",
            "state_format",
            "state_representation",
            "geometry",
            "real_bytes",
            "mpi_ranks",
            "order",
            "dimension",
            "num_equations",
            "global_elements",
            "global_dofs",
        }
        missing = required.difference(metadata)
        if missing:
            raise RuntimeError(f"Restart metadata is missing: {sorted(missing)}")
        expected_geometry = "axisymmetric" if args.axisymmetric else "cartesian"
        if metadata["geometry"] != expected_geometry:
            raise RuntimeError(
                f"Restart geometry is {metadata['geometry']}, expected {expected_geometry}"
            )

        compare_output_trees(
            continuous / "ParaView/Cycle000002",
            restarted / "ParaView/Cycle000002",
        )
        compare_collections(continuous, restarted)

        # A new output directory has no previous manifest to preserve.
        fresh = root / "fresh-output"
        fresh.mkdir()
        shutil.copytree(source_cycle, fresh / "Checkpoints/Cycle1")
        fresh_config = root / "fresh-output.json"
        write_config(base, fresh_config, fresh, load=True)
        run(args.executable.resolve(), fresh_config, args.device)
        fresh_entries = ET.parse(fresh / "ParaView/ParaView.pvd").findall(".//DataSet")
        if [float(entry.attrib["timestep"]) for entry in fresh_entries] != [0.001, 0.002]:
            raise RuntimeError("Fresh restart output has unexpected collection history")
        compare_output_trees(continuous / "ParaView/Cycle000002", fresh / "ParaView/Cycle000002")

        extended = root / "uninterrupted-three-steps"
        extended.mkdir()
        extended_config = root / "three-steps.json"
        write_config(base, extended_config, extended, load=False)
        config = json.loads(extended_config.read_text())
        config["runTime"]["nsteps_max"] = 3
        extended_config.write_text(json.dumps(config))
        run(args.executable.resolve(), extended_config, args.device)

        # Retain the explicit-JSON restart checks above; additionally exercise
        # launcher selection without depending on checkpoint_load/cycle in JSON.
        for name, selection in (("latest", "latest"), ("prescribed", 1)):
            selected_output = root / name
            selected_output.mkdir()
            shutil.copytree(source_cycle, selected_output / "Checkpoints/Cycle1")
            shutil.copytree(continuous / "ParaView", selected_output / "ParaView")
            # A newer abandoned checkpoint must not displace the complete one.
            (selected_output / "Checkpoints/Cycle999").mkdir()
            selected_config = root / f"{name}.json"
            write_config(base, selected_config, selected_output, load=False)
            config = json.loads(selected_config.read_text())
            config["runTime"]["checkpoint_cycle"] = 999
            selected_config.write_text(json.dumps(config))
            log = run(args.executable.resolve(), selected_config, args.device, selection)
            if "Restart selected: cycle 1 " not in log:
                raise RuntimeError(f"Launcher did not select cycle 1: {log}")
            for rank in range(2):
                filename = f"checkpoint_cycle_2.{rank:08d}.chk"
                expected = continuous / "Checkpoints/Cycle2" / filename
                actual = selected_output / "Checkpoints/Cycle2" / filename
                if expected.read_bytes() != actual.read_bytes():
                    raise RuntimeError(f"{name} restart differs for rank {rank}")
            compare_output_trees(continuous / "ParaView/Cycle000002",
                                 selected_output / "ParaView/Cycle000002")
            compare_collections(continuous, selected_output)

            # Continue the same output collection across a second restart.
            config["runTime"].update(checkpoint_load=False, checkpoint_cycle=999,
                                     nsteps_max=3)
            selected_config.write_text(json.dumps(config))
            repeated_selection = "latest" if selection == "latest" else 2
            log = run(args.executable.resolve(), selected_config, args.device, repeated_selection)
            if "Restart selected: cycle 2 " not in log:
                raise RuntimeError(f"Second restart did not select cycle 2: {log}")
            compare_collections(extended, selected_output)
            compare_output_trees(extended / "ParaView/Cycle000003",
                                 selected_output / "ParaView/Cycle000003")
            for rank in range(2):
                filename = f"checkpoint_cycle_3.{rank:08d}.chk"
                expected = extended / "Checkpoints/Cycle3" / filename
                actual = selected_output / "Checkpoints/Cycle3" / filename
                if expected.read_bytes() != actual.read_bytes():
                    raise RuntimeError(f"Repeated {name} restart differs for rank {rank}")

        if not args.axisymmetric:
            check_periodic_mesh_refinement(base, root, args.executable.resolve(), args.device)


if __name__ == "__main__":
    main()
