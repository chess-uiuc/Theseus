# Checkpoints and restarts

Checkpoints save the conservative solution so a simulation can resume from a saved
cycle. Configure checkpoint output in `runTime`:

```json
"checkpoint": {
  "enabled": true,
  "step_interval": 1000,
  "wallclock_interval_seconds": 600,
  "directory": "Checkpoints"
}
```

| Setting | Meaning | When omitted |
| --- | --- | --- |
| `enabled` | Write checkpoints. Loading is independent of this switch. | Disabled |
| `time_interval` | Positive simulation-time interval, at global times `N × interval`. | No time trigger |
| `step_interval` | Positive integer interval, at absolute cycles `N × interval`. | No step trigger |
| `wallclock_interval_seconds` | Positive elapsed wallclock interval since the last successful checkpoint. Checked after completed steps; the decision is shared across MPI ranks. | No wallclock trigger |
| `directory` | Checkpoint directory, relative to `output_file_path` unless absolute. | `Checkpoints` |
| `restart_cycle` | Nonnegative cycle to load, including zero. Does not enable checkpoint writing. | Fresh start |

Choose only the frequencies you want. Explicitly configured triggers act
independently; when several fire at the same cycle, one checkpoint satisfies them.
Any successful checkpoint resets the wallclock interval. That clock begins anew
for each execution. Wallclock output occurs at completed steps and may be later
than the requested interval.

A fresh run writes cycle zero when checkpoint output is enabled. Loading a
checkpoint does not rewrite it. Clean completion writes the final state only if
steps occurred since the last checkpoint; a restart that advances no steps writes
nothing. These rules apply even when no periodic intervals are configured.

Simulation-time targets stay on the global grid across restart. Restarting at
1.73 microseconds with an interval of 1 microsecond schedules the next periodic
checkpoint at 2 microseconds. A timestep is shortened when necessary to reach
the target. For example, at 1.8 microseconds with the next checkpoint at
2 microseconds, a proposed 0.7-microsecond step becomes 0.2 microseconds. Later
steps are selected from the configured fixed timestep or CFL policy and the next
simulation-time event. Wallclock intervals do not shorten or predict timesteps.
Step and wallclock checkpoints never shift that grid. Completion checkpoints may
be off-grid and remain valid restart states.

Each `CycleN` directory contains one solution file per MPI rank and a JSON metadata
file. The metadata file is written after every rank finishes writing its solution.

## Select a checkpoint

From the source directory, use `-L` to select the highest-numbered complete
checkpoint in the case output directory:

```sh
scripts/run_theseus.sh -L -b build -c path/to/Case/config.json -o ExistingRun -p 2
```

Use `-C 200` to select a specific cycle:

```sh
scripts/run_theseus.sh -C 200 -b build -c path/to/Case/config.json -o ExistingRun -p 2
```

`run_theseus.sh` reads your original JSON configuration and writes a separate
execution configuration at `<run directory>/<case name>/config.patched.json`.
For the commands above, this is `ExistingRun/Case/config.patched.json`. The script
puts the selected restart cycle and command-line overrides into that file and
passes it to Theseus; your original JSON file is unchanged.

If `-L` finds no checkpoint cycle directories, including a missing or empty
checkpoint folder, it starts from the configured initial conditions at cycle zero.
This clears the configured restart selection even with `-P`; checkpoint saving
remains configured as before. If cycle directories exist but none contain a
complete matching checkpoint, the script reports an error.
The checkpoint location is normally `ExistingRun/Case/Checkpoints`, where `Case`
is the directory containing the input configuration. With `-P`, path resolution
uses the preserved `output_file_path`. Relative output paths are resolved from
the case work directory.

Selection requires readable cycle metadata and all expected nonempty rank files.
Recorded rank count, polynomial order, dimension and equation count must match
when available. `-L` checks candidates in descending cycle order and skips those
that do not qualify. It uses cycle numbers, not file modification times. `-C`
fails if the requested cycle does not qualify, including a missing cycle. If
checkpoint cycles exist but none are complete and compatible, `-L` still fails
rather than silently discarding saved-state problems. Theseus is not launched
for those selection failures. `-L` and `-C` cannot be combined with each other or with `-w`.

To select a cycle in a JSON file passed directly to Theseus, set
`checkpoint.restart_cycle=N`. When using `run_theseus.sh` instead, pass `-R` to
preserve that configured restart request. For example,
`"checkpoint": {"restart_cycle": 0}` loads the initial checkpoint without
enabling new checkpoint output. Omit `restart_cycle` for a fresh start.

## Continue the simulation

Use the same mesh, polynomial order, dimension, equation count and MPI rank count
as the saved run. Keep gas physics and other model settings consistent with the
saved state. Solver validation checks the recorded state and discretization
metadata, but does not establish gas-model or mesh-file identity.

`nsteps_max` is the total stopping cycle, not a count of additional steps. For
example, restarting cycle 200 with `nsteps_max=300` advances 100 more steps. Set
`final_time` beyond the saved simulation time as well.

Checkpoint metadata identifies physical conservative state `U` for Cartesian and
axisymmetric geometry. Axisymmetric loading requires explicit conservative-state
and geometry metadata. Cartesian metadata containing only time and cycle is
accepted with a warning that compatibility cannot be verified.

## ParaView output across restarts

Restarting in the same output directory retains collection entries earlier than
the restart time in `ParaView/ParaView.pvd`. Loading the restart cycle does not write visualization; subsequent output events
extend the collection.

Restarting from an earlier checkpoint replaces collection entries at and after
that checkpoint time with the resumed trajectory. Existing later cycle directories
can remain on disk without being referenced by the collection.

To retain visualization history in a separate output directory, copy the complete
`ParaView` directory, including its `.pvd` manifest and referenced cycle files,
along with the required checkpoints. Checkpoint files alone do not contain the
visualization collection history.

## Development checks

The launcher tests cover cycle ordering, incomplete checkpoints, metadata/layout
checks, JSON overrides, path resolution and protection against combining selection
with directory wiping. Cartesian and axisymmetric restart integration tests check
per-rank solution files, final visualization data and collection history against
an uninterrupted simulation. They exercise JSON, latest-complete and prescribed
cycle selection through the launcher.

## Deprecated checkpoint settings

The top-level `runTime` keys `checkpoint_save`, `checkpoint_dt` and
`checkpoints_folder` map to `checkpoint.enabled`, `checkpoint.time_interval` and
`checkpoint.directory`. `checkpoint_load=true` together with an explicit
`checkpoint_cycle` maps to `checkpoint.restart_cycle`. A false loading flag
ignores the old cycle setting, as before. Each deprecated key produces a warning.

Omitted legacy frequencies no longer supply hidden defaults. Move legacy and new
frequency settings together: combining `checkpoint_dt` with new checkpoint
interval settings is an error. Duplicate old/new enable, directory or restart
settings are also errors rather than silently choosing a value.

## Coupled electromagnetic sources

With `runTime.em_coupling`, checkpoints also contain per-rank `em-rank-N.chk`
files holding the current power/force rates and EM refresh clock. Copy these
along with the fluid files and metadata. A checkpoint between EM updates needs
these held rates because they were computed from an earlier fluid state.
Restart restores them until the next scheduled solve. See
[runtime Flux checkpoint usage](runtime-flux.md#checkpoint-and-restart) for the
format, compatibility requirements, cycle-zero behavior and restart histories;
[verification results](flux-restart-results.md) compare resumed and continuous runs.
