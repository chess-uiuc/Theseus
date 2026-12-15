# Running tests

Use `scripts/run_tests.py` to run the test suite and collect its results.
Choose a mode based on whether you need fresh CPU builds or want to test executables
that you have already built.

| Task | Mode | What runs |
| --- | --- | --- |
| Run the same suite as Quick/Nightly CI | Default (`full`) | Fresh CPU builds, unit tests, integrated tests, smoke runs and regression comparisons |
| Test one existing CPU or CUDA build | `--build /path/to/build` | CTest, integrated tests, smoke runs and regression comparisons for its geometry |
| Run simulation checks on selected prepared builds | `--suite integrated` | Integrated tests, smoke runs and regression comparisons; CTest is excluded |
| Check a completed full run against your checkout | `check` | Result, log and source checks; no simulations |

For test coverage and tolerances, see the [test inventory](verification.md).
For registration and checker examples, see [Adding tests](adding-tests.md).

## How the pieces fit together

```mermaid
flowchart TD
    Entry[CI, terminal, or HPC batch job] --> Runner[run_tests.py]
    Runner --> Builds[Full mode: build Cartesian and axisymmetric executables]
    Prepared[Integrated mode: supplied executables] --> Runner
    Builds --> Units[CTest: unit and helper tests]
    Runner --> Checker[Python integrated checker: prepare inputs]
    Runner --> Examples[Smoke and regression cases]
    Checker --> Harness[run_theseus.sh]
    Examples --> Harness
    Harness --> Platform[Platform launcher and device wrapper]
    Platform --> Solver[Theseus]
    Solver --> Output[Simulation output]
    Output --> Assertions[Checker assertions or compare_viz.py]
    Assertions --> Results[Summary, timings, and logs]
    Units --> Results
```

CI workflows provision the environment, invoke this runner and publish results.
Add individual tests through the [test registration paths](adding-tests.md), not
as extra workflow steps.

The runner selects tests and records results. Python checkers prepare inputs and
check the simulation output. `run_theseus.sh` selects the platform launcher and
sets up device execution. Each integrated check has one entry in the suite.

## Discover and read executable recipes

Human-readable Bash recipes are the canonical definition of simulation and
comparison workflows. Suites are ordered lists of those individual recipes. List
the available recipes and suites without configuring or running a build:

```bash
python3 scripts/run_tests.py list
```

Display only the commands needed to reproduce one recipe:

```bash
python3 scripts/run_tests.py show golden-vortex
```

Display the same concise commands for every recipe in a suite:

```bash
python3 scripts/run_tests.py show regression
```

The output is organized into `run`, `prepare`, and `compare` stages. It shows the
literal `run_theseus.sh` command, including the case, mesh, timestep and step
count, followed by any reference-preparation and comparison commands. Recipe
setup and argument-parsing boilerplate is omitted.

Run one recipe against an existing build (or supply a recipe-suite identifier
to run its members with a collected summary):

```bash
python3 scripts/run_tests.py run-test golden-vortex \
  --build-standard /path/to/build \
  --results /path/to/new/test-output \
  --device cpu --ranks 2
```

The individual recipes live under `tests/recipes/`; suites only compose their
identifiers in `tests/recipes/recipes.toml`. Their simulation,
reference-preparation, and comparison commands are intentionally visible and
directly executable. All
Cartesian smoke, cyclic and golden-data workflows use these recipes as their
canonical full-suite and prepared-build entries; they are not duplicated in the
Python command registry.

A staged recipe still runs all stages when invoked directly. In the central suite,
the runner invokes its visible `run`, `prepare`, and `compare` stages separately.
The summary therefore reports the `run_theseus.sh` duration independently of
reference preparation and comparison time.

To bypass the runner entirely, invoke the displayed script with the same explicit
inputs used by `run-test`:

```bash
bash tests/recipes/regression/golden-vortex.sh \
  --source "$(pwd)" \
  --build-standard /path/to/build \
  --output /path/to/new/test-output \
  --device cpu --python python3 --ranks 2
```

## Run the full suite locally

You need Python 3.9 or later, Git, Bash, CMake/CTest, MPI compilers, and installed
MFEM dependencies. Install the Python packages listed in
`ci-resources/requirements-ci.txt` into your test environment.

From the repository root:

```bash
export CC=mpicc CXX=mpicxx
python3 scripts/run_tests.py run \
  --prefix /path/to/tpl/install \
  --python /path/to/test-environment/bin/python \
  --results ../test-runs/run-001 --jobs 4
```

Choose a **new results directory** inside or outside the checkout. The runner copies the
source into that directory and builds Cartesian and axisymmetric Debug executables
with subcell blending and `NO_OPT`. PLATO coverage is enabled automatically when
the prefix contains PLATO headers, a library, and thermodynamic database files.
A prefix containing only part of that installation produces a diagnostic.
A public dependency installation runs the checks supported without PLATO; the
summary lists the excluded LTE checks. `--jobs` controls build parallelism.

`run` waits for completion and returns a nonzero exit status if a required check
fails. For an unattended workstation run, replace `run` with `start`; it returns
the worker PID and the summary path while testing continues in the background.
The machine must remain running.

## Test a single existing build

Use `--build` to run all registered tests for an existing build without
configuring or rebuilding it. The runner reads `AXISYMMETRIC` from its CMake
cache and selects the applicable geometry. It runs CTest first, then all
registered integrated simulations, smoke cases and numerical regressions for
that geometry. Stress tests are included if enabled and built in that build.
No separate CTest command is needed.

Build all test targets before submitting. From a batch allocation:

```bash
"$PYTHON" "$THESEUS_SOURCE/scripts/run_tests.py" run \
  --source "$THESEUS_SOURCE" --build "$THESEUS_BUILD" \
  --python "$PYTHON" \
  --device cuda --results "$TEST_RESULTS"
```

Use `--device cpu` for CPU simulations. CTest executes all registered entries,
including CPU and CUDA variants in CUDA builds; those builds need a GPU
allocation even when the simulation selection is CPU. The suite includes
one- and two-rank simulations, so allocate at least two MPI ranks. Python needs
`ci-resources/requirements-ci.txt`. The runner reads PLATO support and
`PLATO_DB_PATH` from the build's CMake cache. LTE checks run automatically for
PLATO-enabled builds. Checks requiring PLATO are listed as excluded for builds
without it; failures in enabled checks remain failures. `--prefix` is optional
for existing builds and provides a legacy database-location override.

`TEST_RESULTS` must name a new directory. It may be inside or outside the source
checkout; the selected results directory is excluded from the source snapshot. The command
waits for completion and returns failure if any required check fails or is
blocked. Independent checks continue after a failure. Read `summary.txt` and
`logs/` in that directory. The same command accepts a Cartesian or axisymmetric
build; no second build or geometry switch is required.

Do not use `--kernel-stress` with a prepared build: that flag configures new
full-suite builds. Enable `THESEUS_BUILD_KERNEL_STRESS` and build its targets
before testing an existing build.

## Integrated tests with prepared builds (HPC or workstation)

Supply one or both geometry-specific build options for simulation-only checks:

| Build | Required settings and targets |
| --- | --- |
| Cartesian | `AXISYMMETRIC=OFF`; `theseus` |
| Axisymmetric | `AXISYMMETRIC=ON`; `theseus` |

For CUDA, both builds need `ENABLE_CUDA=ON` and compatible device-enabled dependencies.
For a PLATO-enabled Cartesian build, the LTE visualization and CFL checks also
use `table_lookup_tests` for host EOS reference calculations. The CFL checker
requires the AIR11 PLATO database.
Use the compiler/MPI environment associated with your builds and a Python environment
containing the CI requirements.

Run this command inside your HPC allocation, or directly for prepared local builds:

```bash
python3 scripts/run_tests.py run --suite integrated \
  --build-standard /path/to/build-gpu \
  --build-axisymmetric /path/to/build-axis-gpu \
  --device cuda \
  --python /path/to/test-environment/bin/python \
  --results /path/to/scratch/test-run-001
```

Use `--device cpu` for CPU execution. The selected suite includes one- and two-rank cases;
allocate resources for two MPI ranks and the requested devices. It uses the supplied
executables without rebuilding them. Rebuild after source changes before submitting
another development test.

In a batch script, keep your site's working resource directives, module setup and
Python environment, then invoke the command above. Use foreground `run` so the batch
job waits for testing and receives its exit status. Copy the results directory and
batch output to persistent storage when the job finishes.

### Platform launch selection

`run_theseus.sh` chooses the launch command from the hostname:

| Hostname pattern | Launch path |
| --- | --- |
| `gh*` | `srun` with `launch_delta_device.sh` |
| `front*`, `c[0-9]*-[0-9]*` | `ibrun` with `launch_frontera_device.sh` |
| `tuo*` | `flux run` |
| Other hosts | `mpiexec` from PATH |

The device scripts select visibility from the local MPI rank. Tests and recipes pass the device and rank count to `run_theseus.sh`.
Launcher selection is automatic for the listed hostnames.

An unusual execution environment may need to decorate the otherwise automatic
launch. Configure that exception once on the top-level `run_tests.py` invocation
with `--mpiexec` and repeated `--mpi-arg` options. The runner creates one wrapper,
exports it as `THESEUS_MPI_LAUNCHER`, and every `run_theseus.sh` call inherits it.
For example, a constrained local environment might require:

```bash
--mpi-arg=--host --mpi-arg=localhost:4 \
--mpi-arg=--map-by --mpi-arg=slot:OVERSUBSCRIBE \
--mpi-arg=--bind-to --mpi-arg=none
```

These are local placement options, not HPC allocation settings. Without this
exceptional override, the runner leaves launcher selection entirely to
`run_theseus.sh`.

For direct harness or recipe execution in an unusual environment, set
`THESEUS_MPI_LAUNCHER` once to an executable wrapper that accepts normal
`mpiexec`-style `-n N ...` arguments. See [Adding tests](adding-tests.md) for recipe integration.

## Read the results

Start with `summary.txt`. It updates as checks start and finish and lists each result,
elapsed time and log path. Integrated-check timings cover their simulation and assertion
work. Golden simulations and comparisons have separate timings.

| File or directory | Contents |
| --- | --- |
| `summary.txt` | Overall status and per-check results |
| `logs/` | Command lines, working directories and captured output |
| `integrated/` | Generated inputs, per-simulation logs and integrated-test output |
| `recipes/` | Smoke, cyclic and golden recipe output, including prepared references |
| `results.json` | Commands, exit codes, timestamps and log hashes |
| `manifest.json` | Source hashes, tool paths, build information and run options |
| `source/` | Source snapshot |
| `build-standard/`, `build-axisymmetric/` | Full-mode builds and CTest details |
| `launcher.log` | Background-worker startup output (`start` only) |

Quick and Nightly CI print the summary and upload test artifacts.

### Diagnose a failure

Open the first failing check's log. Its header gives the command and working directory
needed to reproduce it. Integrated-check logs point to the individual simulation logs.
Independent checks continue after a failure; checks that require a failed prerequisite
are marked `BLOCKED`. Both failures and blocked checks make the suite fail.

Determine whether the cause is launch/setup, input handling, or a numerical mismatch.
For numerical failures, compare the intended physical result with the measured output
before changing assertions, tolerances or reference data. After a fix, run the affected
check, then run the suite in a new results directory.

`--timeout SECONDS` sets the runner's per-command limit (default 3600 seconds).
Some Python checkers also enforce shorter per-simulation timeouts. An interrupted
or unfinished run does not establish a passing result.

## Check source correspondence

For a completed full run:

```bash
python3 scripts/run_tests.py check --results ../test-runs/run-001
```

This verifies that every required check passed, saved logs and the source snapshot
are intact, and the current implementation and tests match the tested source.
Documentation-only differences are reported separately.

The snapshot includes tracked and non-ignored untracked files. The selected results directory is excluded from source collection when it is
inside the checkout. Keep other generated output in ignored directories. Untracked symbolic links, such as a local `Run/TestCases` convenience link, are
omitted from the snapshot; repository inputs are copied using their source paths.
Versioned source symlinks and submodules are not supported by the snapshot mechanism.

Prepared-build runs record executable and CMake-cache hashes and detect changes during
execution. Both `--build` and `--suite integrated` results apply to those binaries; the runner cannot establish which
source produced an arbitrary supplied executable. `check` requires a full run and does
not accept prepared-build results as a full-source commit gate. Keep binaries, dependencies and tool environments
unchanged during testing; rerun after changing them.

## HLL and Roe field regressions

The `golden-numflux` recipe exercises CPG HLL/Roe cavity cases and a 3D LTE HLL
Taylor–Green vortex. Each runs 20 fixed-timestep steps and compares fields against
CPU reference data for that same flux. See
[Numerical-flux regression tests](numerical-flux-regression.md) for the case
inventory, build options, tolerances and reference-generation procedure.

## Optional numerical kernel stress tests

Add `--kernel-stress` to a full `run` or `start` command to build and execute the
optional stress fixtures in both geometry builds. It is disabled by default and
recorded in the run manifest. The flag is rejected in integrated-only mode, which
does not execute CTest. For existing builds, enable `THESEUS_BUILD_KERNEL_STRESS`
with CMake and select `ctest -L kernel-stress`. See
[kernel stress testing](kernel-stress-testing.md) for complete commands and coverage.


## MMS coverage within the broad suite

The existing `run`/`start` suite continues to include all registered non-MMS code
checks. `--mms-level quick` is the default and selects the bounded new Euler MMS
spatial/temporal regressions. `--mms-level qualification` substitutes the longer
new MMS cases and controls. This changes only recipes carrying an MMS-level tag;
existing unrelated tests are unchanged. The manifest and summary record the
selection, and `check` verifies completion of that recorded suite.

PR CI uses the broad runner with its quick MMS default. Nightly uses the same
runner with `--mms-level qualification`. This is distinct from the MMS-only
`run-test euler-build-verification` shortcut for developers.
