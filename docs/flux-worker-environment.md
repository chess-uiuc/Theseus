# DeltaAI workflow environment

Copy `scripts/flux-worker-deltaai.env` to `~/flux-worker-deltaai.env` on DeltaAI.
Edit its workflow roots or campaign name when needed. After each login, source it:

```bash
source ~/flux-worker-deltaai.env
```

It first sources your existing `~/theseus_ai_env.sh`, which owns the module loads,
Cray wrappers (`cc`, `CC`, `ftn`), CUDA architecture and GPU-aware MPI settings.
The workflow file then exports the paths below and resolves Python from the
loaded environment. You do not need to re-enter the shell-history exports.
If the site file lives elsewhere, set `THESEUS_SITE_ENV` before sourcing.

| Variable | Purpose |
|---|---|
| `CHESS_THESEUS` | Existing CHESS reference/dependency checkout |
| `HPC_WORK` | Flux worker trial directory |
| `CAMPAIGN_ROOT` | Selected build/results campaign; defaults to campaign-01 |
| `THESEUS_SOURCE` | Patched Theseus-flux working tree, not the reference checkout |
| `FLUX_SOURCE` | Restored Flux-library working tree |
| `TPL_PATH` | Dependencies under the reference checkout |
| `THESEUS_BUILD` | Axisymmetric CUDA build under the campaign |
| `BUILD_JOBS` | Build parallelism |
| `PYTHON` | Absolute Python executable from the loaded environment |
| `BASE` | Original px-simulation patch-base revision; not used to switch branches |

Defaults use the `/u/mtcampbe/project/Project` paths supplied for this workflow.
Change the roots if the checkouts you intend to use are elsewhere. Sourcing again
recomputes the derived paths, replacing stale source/build values from another
session. It loads settings only: it does not create directories, change branches,
apply patches, build, submit jobs or remove results.

`CASE`, `WF` and license variables from unrelated workflows are not required.
`PACKAGE` depends on where an archive was extracted and is only needed when
applying it. `TEST_RESULTS` is not assigned here: batch jobs normally create
`$CAMPAIGN_ROOT/results-$SLURM_JOB_ID`. If you previously exported `TEST_RESULTS`
and want the automatic job-specific path, run `unset TEST_RESULTS`.

## Check the selected locations

```bash
printf 'Theseus: %s\nFlux: %s\nBuild: %s\n' "$THESEUS_SOURCE" "$FLUX_SOURCE" "$THESEUS_BUILD"
printf 'C: %s  C++: %s  CUDA arch: %s\n' "$CC" "$CXX" "$CUDA_ARCH"
```

## Build

Run in the site's permitted build environment/allocation:

```bash
mkdir -p "$CAMPAIGN_ROOT"
set -o pipefail
bash "$THESEUS_SOURCE/scripts/build-flux-worker-cuda.sh" 2>&1 \
  | tee "$CAMPAIGN_ROOT/build-$(date +%Y%m%d-%H%M%S).log"
```

Changing a source file does not require a new compiler cache. Changing compilers
or dependencies does: choose a new campaign name in the env file and source it
again. This preserves previous builds and results.

## Submit the focused test job

Inspect the existing batch script's account/resources before submitting:

```bash
sbatch --export=ALL "$THESEUS_SOURCE/scripts/test-flux-worker-cuda.sbatch"
```

You can use your scheduler-edited copy instead. After updating the source batch
script, carry its test-command changes into that copy too. The exported settings
are inherited by the job; the batch script continues to own foreground execution.

For a one-pair CUDA check **inside an existing compute allocation**:

```bash
"$PYTHON" "$THESEUS_SOURCE/scripts/run_tests.py" run-test flux-worker-device \
  --source "$THESEUS_SOURCE" --build-axisymmetric "$THESEUS_BUILD" \
  --prefix "$TPL_PATH" --python "$PYTHON" --device "$DEVICE" --ranks 1 \
  --results "$CAMPAIGN_ROOT/check-cuda-${SLURM_JOB_ID:?Run inside an allocation}"
```

Use a new results path if that one already exists. This one-pair check does not
replace the full focused batch campaign's two-pair and curved cases.

## Read results

Replace JOBID with the submitted job number; this variable need not be exported:

```bash
RESULTS="$CAMPAIGN_ROOT/results-JOBID"
cat "$RESULTS/stages.tsv"
cat "$RESULTS/exit-status.txt"
cat "$RESULTS/runtime-cuda/RESULTS.txt"
```

The environment file restores locations, not test outcomes. The previous failed
HPC campaign remains failed until the corrected source is rebuilt and the needed
CUDA checks pass in a new run.
