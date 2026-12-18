#!/usr/bin/env python3
"""Check explicit output schedules and restart lifecycle through the launcher."""
import argparse
import copy
import json
import math
from pathlib import Path
import re
import shutil
import xml.etree.ElementTree as ET

from integration_support import run_simulation, work_directory


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def visualization_entries(output):
    manifest = output / "ParaView/ParaView.pvd"
    if not manifest.exists():
        return []
    entries = []
    for entry in ET.parse(manifest).findall(".//DataSet"):
        match = re.search(r"Cycle(\d+)", entry.attrib["file"])
        require(match is not None, f"Missing cycle in {entry.attrib}")
        require((manifest.parent / entry.attrib["file"]).is_file(), "Missing visualization data")
        entries.append((int(match[1]), float(entry.attrib["timestep"])))
    require(len(entries) == len(set(entries)), "Duplicate visualization entries")
    return entries


def checkpoint_cycles(output):
    return sorted(int(path.name[5:]) for path in (output / "Checkpoints").glob("Cycle*"))


def check_progress_reports(log, starting_cycle):
    require("initial at dof" not in log, "Startup still prints an arbitrary DOF sample")
    for total in ("Total Mass:", "Total Energy:", "Total Kinetic Energy:"):
        require(total in log, f"Missing domain total: {total}")
    cycles = [int(value) for value in re.findall(r"time step:\s*(\d+), time:", log)]
    intervals = re.findall(r"Interval: (\d+) steps, ([^ ]+) s, ([^ ]+) steps/s", log)
    require(len(cycles) == len(intervals), "A status report is missing interval performance")
    previous_cycle = starting_cycle
    for cycle, (steps, seconds, rate) in zip(cycles, intervals):
        steps, seconds, rate = int(steps), float(seconds), float(rate)
        require(steps == cycle - previous_cycle, "Status interval counts absolute or stale cycles")
        require(math.isfinite(seconds) and seconds >= 0, "Invalid elapsed interval")
        expected_rate = steps / seconds if seconds > 0 else 0.0
        require(math.isfinite(rate) and math.isclose(rate, expected_rate, rel_tol=1e-10),
                "Steps/second does not match the reported interval")
        previous_cycle = cycle


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()
    case = args.source.resolve() / "TestCases/Euler/2D/IsentropicVortex"
    base = json.loads((case / "config.json").read_text())
    runtime = base["runTime"]
    runtime.update(mesh_file=str(case / "IsentropicVortex.mesh"), ser_ref_levels=0,
                   order=1, variable_dt=False, dt=1e-7, final_time=1.0,
                   nsteps_max=7, print_interval=1, clock_simulation=False)

    with work_directory("theseus-output-schedule-") as temporary:
        root = Path(temporary)

        def run(name, output, visualization, checkpoint, **overrides):
            config = copy.deepcopy(base)
            config["runTime"].update(output_file_path=str(output), visualization=visualization,
                                     checkpoint=checkpoint, **overrides)
            path = root / (name + ".json")
            path.write_text(json.dumps(config, indent=2) + "\n")
            result = run_simulation(args.executable, path, 2, args.device)
            require(result.returncode == 0, result.stdout)
            check_progress_reports(result.stdout, checkpoint.get("restart_cycle", 0))
            return result.stdout

        mixed = root / "mixed"
        run("mixed", mixed,
            {"enabled": True, "time_interval": 5e-7, "step_interval": 2},
            {"enabled": True, "time_interval": 5e-7, "step_interval": 3})
        require([cycle for cycle, _ in visualization_entries(mixed)] == [0, 2, 4, 5, 6, 7],
                "Step visualization shifted time events or omitted completion")
        require(checkpoint_cycles(mixed) == [0, 3, 5, 6, 7], "Mixed checkpoint cadence differs")

        resumed = root / "resumed"
        shutil.copytree(mixed / "Checkpoints/Cycle7", resumed / "Checkpoints/Cycle7")
        run("resumed", resumed,
            {"enabled": True, "time_interval": 5e-7, "step_interval": 2},
            {"enabled": True, "time_interval": 5e-7, "step_interval": 3, "restart_cycle": 7},
            nsteps_max=13, print_interval=3)
        require([cycle for cycle, _ in visualization_entries(resumed)] == [8, 10, 12, 13],
                "Restart visualization did not use global cycles or wrote the loaded state")
        require(checkpoint_cycles(resumed) == [7, 9, 10, 12, 13], "Restart checkpoint grid differs")

        time_only = root / "time-only"
        run("time-only", time_only, {"enabled": True, "time_interval": 1e-6},
            {"enabled": True, "time_interval": 1e-6}, dt=0.7e-6,
            final_time=3.3e-6, nsteps_max=100)
        times = [time for _, time in visualization_entries(time_only)]
        expected = [0.0, 1e-6, 2e-6, 3e-6, 3.3e-6]
        require(len(times) == len(expected) and all(abs(a - b) < 1e-20 for a, b in zip(times, expected)),
                f"Time-only output did not land on global targets: {times}")

        variable = root / "variable"
        run("variable", variable, {"enabled": True, "time_interval": 1e-6},
            {"enabled": True}, variable_dt=True, final_time=2.5e-6, nsteps_max=100)
        times = [time for _, time in visualization_entries(variable)]
        expected = [0.0, 1e-6, 2e-6, 2.5e-6]
        require(len(times) == len(expected) and all(abs(a - b) < 1e-20 for a, b in zip(times, expected)),
                f"CFL-controlled steps did not land on global output targets: {times}")

        coincident = root / "coincident"
        log = run("coincident", coincident, {"enabled": True, "step_interval": 2},
                  {"enabled": True, "step_interval": 2}, nsteps_max=2)
        require([cycle for cycle, _ in visualization_entries(coincident)] == [0, 2],
                "Completion duplicated periodic visualization")
        require(log.count("Checkpoint saved") == 2, "Completion duplicated periodic checkpoint")

        initial_final = root / "initial-final"
        run("initial-final", initial_final, {"enabled": True}, {"enabled": True}, nsteps_max=101)
        require([cycle for cycle, _ in visualization_entries(initial_final)] == [0, 101],
                "An omitted visualization interval still produced periodic output")
        require(checkpoint_cycles(initial_final) == [0, 101], "An omitted checkpoint interval triggered")

        restart_zero = root / "restart-zero"
        shutil.copytree(mixed / "Checkpoints/Cycle0", restart_zero / "Checkpoints/Cycle0")
        before = {path.name: path.read_bytes() for path in (restart_zero / "Checkpoints/Cycle0").iterdir()}
        log = run("restart-zero", restart_zero, {"enabled": True},
                  {"enabled": True, "restart_cycle": 0}, final_time=0.0)
        require(not visualization_entries(restart_zero), "Restart from zero wrote startup visualization")
        require("Checkpoint saved" not in log, "Zero-step restart rewrote a checkpoint")
        require(before == {path.name: path.read_bytes() for path in (restart_zero / "Checkpoints/Cycle0").iterdir()},
                "Zero-step restart changed its source checkpoint")

        wallclock = root / "wallclock"
        run("wallclock", wallclock, {"enabled": False},
            {"enabled": True, "wallclock_interval_seconds": 1e-12}, nsteps_max=3)
        require(checkpoint_cycles(wallclock) == [0, 1, 2, 3], "Collective wallclock checkpoints differ")
        require(not visualization_entries(wallclock), "Disabled visualization wrote output")

    print("Explicit output schedule integration passed", flush=True)


if __name__ == "__main__":
    main()
