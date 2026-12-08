# Running Theseus

Theseus runtime behavior is controlled almost entirely by the `json` input
configuration file given on the command line. The following sections provide
guidance on the available options, how to use the convenience wrapper utility,
and what to expect at runtime (including where to find Theseus output).

## Convenience wrapper: `run_theseus.sh`

The wrapper is located at [`scripts/run_theseus.sh`](../scripts/run_theseus.sh).
It requires Python, an MPI launcher, and a built Theseus executable. For example,
to advance the isentropic vortex for 100 steps with one MPI rank:

```bash
/path/to/Theseus/scripts/run_theseus.sh \
  -b /path/to/build \
  -c /path/to/Theseus/TestCases/Euler/2D/IsentropicVortex/config.json \
  -p 1 -r cpu -t 0.002 -n 100 \
  -o RunTheseus/vortex-001
```

The wrapper copies the executable into the run directory, writes a patched copy
of the configuration, prints the configuration and launch command, and runs the
solver through the platform launcher. Your source configuration is retained.
The default output root is `RunTheseus`; use `-o` to give each run its own directory.

For each input, it creates a subdirectory named after the input's parent
directory. The example above uses
`RunTheseus/vortex-001/IsentropicVortex/`. A normal non-restart invocation replaces
that case's existing run directory, so use a new output root to retain earlier results.

The wrapper enables ParaView output and NaN checks and writes output inside the
case run directory. Use `-P` to preserve the input settings except for explicit
command-line overrides. Use `-P -k` when preserving an output configuration that
needs its own success checks. By default the wrapper checks for the initial and
final ParaView datasets as well as a successful solver exit status.

### Wrapper options

```bash
/path/to/Theseus/scripts/run_theseus.sh -h
```

| Option | Purpose |
| --- | --- |
| `-c FILE` | Run one JSON configuration |
| `-l FILE` | Run the configurations listed one per line; blank lines and comments beginning with `#` are ignored |
| `-b DIR` / `-e FILE` | Select a build directory or a particular executable |
| `-p N` / `-H N` | Select MPI ranks and compute nodes; the default rank count is two |
| `-r DEVICE` | Select an MFEM device, such as `cpu`, `cuda`, or `hip` |
| `-t DT` / `-s CFL` | Override fixed timestep or target CFL; choose one |
| `-n N` | Override the maximum step count |
| `-x N` / `-y P` | Override parallel mesh-refinement level or polynomial order |
| `-m MESH` | Override the mesh; a filename uses the configured mesh directory, a relative path uses the launch directory, and an absolute path is used directly |
| `-o DIR` | Select the output root |
| `-P` | Preserve input output/checking settings except explicit overrides |
| `-z` / `-k` | Disable visualization or disable the wrapper's output check |
| `-d` | Enable simulation debugging |
| `-R` / `-L` / `-C CYCLE` | Preserve configured restart input, restart from the latest complete checkpoint, or select a checkpoint cycle |
| `-w` | Remove the case run directory before running; incompatible with `-L` and `-C` |

Launcher selection uses the host: `srun` on Delta hosts, `ibrun` on Frontera,
`flux run` on Tuolumne, and `mpiexec` otherwise. Run scheduled jobs inside an
allocation with enough ranks and devices. See [platform launch selection](test-runner.md#platform-launch-selection)
for the host patterns and an exceptional launcher override.

## Command line options

The solver executable accepts two options:

| Option | Meaning |
| --- | --- |
| `-c FILE` | Required JSON configuration file |
| `-d DEVICE` | MFEM device selection |

For a direct MPI launch, for example:

```bash
mpiexec -n 1 /path/to/build/theseus -c /path/to/config.json -d cpu
```

A direct launch uses the paths and output settings in the JSON. Prepare those
paths for the working directory you launch from. The wrapper resolves mesh,
profile, and database inputs before placing its patched configuration in the
case directory.

The wrapper's `-d` enables debugging; its `-r` selects the device. The executable's
`-d` selects the device.

## Runtime and results

The solver prints its device configuration, case setup, and timestep progress
to standard output. Redirect the wrapper's output to a file to retain the input,
launch command, and solver messages:

```bash
/path/to/Theseus/scripts/run_theseus.sh -b /path/to/build \
  -c /path/to/Theseus/TestCases/Euler/2D/IsentropicVortex/config.json \
  -p 1 -r cpu -t 0.002 -n 100 -o RunTheseus/vortex-002 \
  > vortex-002.log 2>&1
```

Inspect `config.patched.json` in the case directory to see the values actually
used. ParaView output includes `ParaView/ParaView.pvd`, which opens the time
series. Checkpoint files use the configured checkpoint directory and interval.
The run ends when its configured final time or maximum step count is reached.
The wrapper returns failure if a solver invocation or a required output check fails.

See [visualization](visualization.md) for field selection and output formats and
[checkpoints and restarts](checkpoints.md) for restart files and compatibility.

## Configuration file

Start from a case in [`TestCases`](../TestCases) with the physical model and
geometry you need. The `runTime` object contains the simulation inputs. Common
settings are:

| Settings | Meaning |
| --- | --- |
| `mesh_file`, `ser_ref_levels`, `par_ref_levels` | Mesh and serial/parallel refinement |
| `dim`, `num_equations`, `order` | Spatial dimension, conservative-state size, and polynomial degree |
| `gas_model`, `gamma`, `R_gas` | Gas model and CPG thermodynamic parameters |
| `conditions.initial_conditions`, `conditions.boundary_conditions` | Initial state and physical boundary inputs |
| `numerical_flux`, `ode_solver` | Numerical flux and time integrator |
| `variable_dt`, `cfl`, `dt`, `final_time`, `nsteps_max` | Timestep control and stopping criteria |
| `visualize`, `paraview`, `visit`, `vis_steps`, `output_file_path` | Visualization selection, interval, and output location |
| `print_interval`, `nancheck`, `nancheck_steps` | Progress reporting and finite-state checks |

Use these references for the corresponding inputs and equations:

- [Physical states and profiles](physical-state-conversion.md): initial states and exterior/profile boundaries.
- [Migrating physical inputs](physical-state-migration.md): translating legacy CPG inputs into selected-EOS forms.
- [Helmholtz LTE and LTEEC](helmholtz-eos.md): model selection, table bounds, and transport.
- [Explicit source terms](source-terms.md): forcing and prescribed rates.
- [Timestep and CFL estimation](timestepping.md): stability estimate and timestep controls.
- [Axisymmetry](axisymmetry.md): cylindrical coordinates, axis boundaries, and source terms.
- [Visualization](visualization.md) and [checkpoints](checkpoints.md): output and restart settings.
