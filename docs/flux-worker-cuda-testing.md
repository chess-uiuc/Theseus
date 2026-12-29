# Test GPU Theseus with CPU Flux workers on HPC

This focused campaign checks that Theseus executes on CUDA while Flux executes
on CPU, exchanges the correct conductivity and sources, refreshes at the right
times, and restarts without changing its continuation. It uses small closed test
meshes, not the production PX flow or injection boundary conditions.

## Prepare sources and builds

Use the current Theseus and Flux library checkouts, including the files in this
package. Both must be Git working trees. Keep them and the dependencies unchanged
while building and testing. Record their revisions and modifications with the
results. The batch job hashes tracked and nonignored untracked source files and
the executable before and after testing; a change fails the campaign. These hashes
do not prove that a preexisting executable was built from those sources: prepare a
fresh build immediately before the job and retain the build log.

On DeltaAI, use the [workflow environment file](flux-worker-environment.md)
to restore the site environment and all source/build paths after login. Copy
`scripts/flux-worker-deltaai.env` to `~/flux-worker-deltaai.env`, edit its root paths
and campaign name if needed, then:

```bash
source ~/flux-worker-deltaai.env
mkdir -p "$CAMPAIGN_ROOT"
set -o pipefail
bash "$THESEUS_SOURCE/scripts/build-flux-worker-cuda.sh" 2>&1 | tee "$CAMPAIGN_ROOT/build.log"
```

The file sources your existing `~/theseus_ai_env.sh`, preserving the Cray compiler
wrappers, Fortran wrappers, CUDA settings and GPU-aware MPI environment. Use the
site's matching CUDA/MPI/MFEM/PLATO dependencies and Python environment with NumPy,
meshio, PyVista and Matplotlib. MFEM must support CUDA and the CPU worker's HYPRE
host execution policy. Both libraries use the same dependencies and MPI. Compact
exchange buffers themselves do not require CUDA-aware MPI.

Use a new campaign/build directory if an earlier configure selected other
compilers; do not reuse its CMake caches. The build script passes the exported
compiler wrappers explicitly for both projects and shows all CMake commands. It builds and installs Flux locally
inside the campaign directory, then builds a separate axisymmetric CUDA Theseus
with LTE/PLATO and the required test executables. The Flux installation prefix
is supplied to CMake package discovery; either `lib` or `lib64` is supported. Timers, timer barriers, device
timer synchronization and the kernel-stress build option are enabled, following
the DeltaAI build settings. The focused job builds/runs its listed coupling
targets; it does not run the optional full kernel-stress campaign. It does not overwrite the
existing `build-helm` or `helm-auto-debug.sh`. Build in the site's permitted build
allocation; do not assume the login node permits CUDA compilation.

## Submit the tests-only batch job

Inspect `scripts/test-flux-worker-cuda.sbatch` before submission. Its example
resources follow the existing GH workflow: one node, four MPI tasks, four GPUs,
one CPU per task, `ghx4-interactive`, account `bdyp-dtai-gh`, fifteen minutes.
Change those scheduler settings for your allocation. Fifteen minutes is a starting
allocation, not a measured runtime guarantee. Compilation is separate.

```bash
sbatch --export=ALL "$THESEUS_SOURCE/scripts/test-flux-worker-cuda.sbatch"
```

The job runs CTest and `run_tests.py run-test flux-worker-device` in the foreground.
The normal `run_theseus.sh` chooses the platform launcher and GPU assignment.
It does not start a detached testing service inside the allocation.
One fluid rank requires two job processes; two fluid ranks require four. The first
half of each job's ranks run Theseus and the second half run CPU Flux workers.
The two-client test uses two distinct GPUs; the four-GPU allocation follows the
existing example and can be adjusted after confirming launcher behavior.

## Test inventory and expectations

| Check | What it establishes | Passing result |
|---|---|---|
| ElectricalConductivity_standard_CUDA | LTE electrical-conductivity lookup on the device | Existing kernel assertions pass |
| CompactConductivitySampler_CUDA | Device sampling into the compact conductivity buffer | Existing sampling assertions pass |
| ElectromagneticPowerSource_CUDA | Applying energy and force sources on the device | Existing source assertions pass |
| Straight mesh, one fluid/worker pair | Empty ranks and compact exchange work | Correct refresh times, finite positive fluid state and power budget |
| Straight mesh, two pairs | Distributed exchange works with a different partitioning | Same physical checks and CPU/device comparison |
| Curved mesh, two pairs, p=3 | Curved geometry and fluid-only cells work | Correct independent volume integral; exactly zero sources outside EM cells |
| EMExchangeStress_CPU/DEBUG/CUDA | Fixed-input conductivity, scatter and source application under the new stress workload | Original analytic/host bounds and exact copy/guard checks pass |
| CPU/device checkpoint comparisons | Conserved state and held sources agree at every saved timestep | Each value differs by at most `1e-10 + 1e-10*abs(CPU value)` |
| Same-device restart from step 3 | Held sources and refresh schedule survive a checkpoint between refreshes | Every continuation state/source checkpoint is byte-identical; refresh history matches |
| Rank device reports | Work actually executes on the requested devices | Fluid CUDA UUIDs are nonempty and distinct per host; every worker has CPU MFEM/HYPRE and verified mesh identity |

Each case runs 16 small timesteps with four EM refreshes. The requested deposited
power is 20 W. Reported power and independently integrated deposited power must
agree within `1e-10` relative. The straight-mesh energy gain must agree with
power × elapsed time within `1e-8` relative. For the curved case the existing bound
is `1e-9 J + 1e-8*abs(expected gain)`. These are the established checks; a failure
is not grounds for increasing them. Timings include startup, solves and checkpoint
I/O and are not a performance benchmark.

The CPU reference runs the same worker architecture. A CPU-only pass checks the
workflow but cannot establish CUDA correctness. The batch job also runs a separate
CPU self-check using the CUDA build. It collects independent kernel failures and
blocks the CUDA runtime stage if a kernel prerequisite fails. Missing registered
CUDA tests are BLOCKED, never PASS. Failures and blocked stages return nonzero.
No failing result is currently expected; a CUDA failure requires investigation.

## Read the results

Results are in `$CAMPAIGN_ROOT/results-$SLURM_JOB_ID` unless `TEST_RESULTS` is set
to a new absolute directory. Keep the entire directory and the build log.

* `stages.tsv`, `exit-status.txt`, `batch.log`: overall stage outcomes and commands.
* `gpus.txt`, `CMakeCache.txt`, `before.json`, `after.json`: hardware, build and source evidence.
* `EMExchangeStress-cpu/debug/cuda.csv`: per-batch fixed-input stress measurements; verbose CTest output is retained in the corresponding test logs.
* `runtime-cuda/flux-worker-device-results.json`: each physics/comparison/restart outcome and actual rank placement.
* `runtime-cuda/RESULTS.txt`, `worker-device-results.png`: plain language outcomes and plots. Both plotted errors must be at or below the red acceptance line.
* `runtime-cuda/cases/`: case configurations, raw checkpoints and per-rank device reports. Launcher logs are retained by the normal integration harness.

Partial results remain after a failure. Missing plot curves mean measurements
were unavailable; they do not indicate a pass. Inspect the failing stage's error
and logs before rerunning it in a new results directory. An interrupted batch job
without `exit-status.txt` is incomplete. A successful campaign requires all stages
PASS, exit status zero, and `cuda_verified: true` in the CUDA runtime JSON.

For an interactive allocation, use the same visible `ctest` and `run-test` commands
in the batch script. This focused recipe is registered in the `flux-worker-device-checks`
suite and is deliberately separate from the full development suite.
