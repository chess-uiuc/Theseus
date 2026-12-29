# DeltaAI CPU/GPU coupling results — job 3885392

All ten batch stages pass. The two straight-mesh CPU/GPU source comparisons that
failed in job 3882832 now pass with the original limits. No tests or tolerances
were weakened. The corrected nonnegative heating projection was used on HPC.

## What was tested

Seven kernel tests pass: electrical conductivity, compact conductivity sampling,
EM source application, an ordinary C++ source caller, and the EM exchange stress
test on CPU, MFEM debug device and CUDA. Each stress backend made 147,788,928
checks with zero failures. CUDA's largest host-comparison error used
2.13614e-06 of its allowed error.

Both runtime campaigns pass all 15 stages. Each campaign runs CPU reference,
target and restarted target simulations for straight one-pair, straight two-pair,
and curved p=3 two-pair meshes: 18 simulations total. Runs take 16 steps with
four source refreshes. Saved fluid states and held heating/force values are
compared at every checkpoint against CPU references.

The largest CPU/GPU difference uses 0.00985223 of the allowed state error
and 0.00099451 of the allowed source error. The bound remains
`1e-10 + 1e-10 * abs(CPU value)` for both. A value of one on the plots is the
failure threshold; every corrected result is below it.

![Every saved checkpoint](plots/hpc-3885392-cpu-gpu-differences.png)

The curves show the worst value over all nodes and ranks at each saved step.
They compare solver results, rather than prescribed input values.

![Previous failure and corrected results](plots/hpc-3885392-before-after.png)

The previous straight-case source errors exceeded the limit by about 9.31 times.
All corrected source errors are below the red line. These are actual CPU/CUDA
runtime results, not the earlier local CPU replay.

Independent integration of heating and fluid energy gain passes. The largest
energy error uses 0.298023 of its existing bound. Fluid-only cells receive
exactly zero EM sources. Device reports confirm distinct GPU UUIDs for two fluid
ranks and CPU MFEM/HYPRE execution on their paired Flux workers.

Restarting from step 3 preserves the held sources and refresh history. Across
both campaigns, all 280 compared state/source checkpoint files are byte-identical
to uninterrupted runs. CPU/GPU comparisons pass numerically; they are not claimed
to be byte-identical across devices or different partitionings.

## Source and build correspondence

Before/after source and executable records are identical. All 198 recorded Flux
files match the local checkout, including the corrected projection. All recorded
Theseus production sources, numerical checkers, stress test and batch/build
scripts match. There are five Theseus differences: three result/inventory docs,
`tests/CMakeLists.txt`, and the root `CMakeLists.txt`. The test-registration file
has local additions outside this batch's seven tests; those tests were not run
by this campaign.

The root build-file hash is reproduced exactly by adding `src/main.cpp` to the
local CUDA source list. Thus this HPC executable still used the old main-as-CUDA
workaround. The current local build keeps main as C++. The separate ordinary-C++
caller CUDA test passes, but this archive does not demonstrate building the whole
executable with main as C++. Remove that extra main entry in the HPC checkout
before the next build. This does not change the numerical implementation.

This is a focused HPC campaign, not a new full-suite run. It checks exchange,
device execution and short evolution/restart on controlled meshes; it does not
establish full-device plasma startup behavior or hybrid performance at scale.

## Evidence

Input: `Inputs/FluxTheseus/results-3885392.tgz`. Raw files were extracted under
`ValidationRuns/flux-library/hpc-results-3885392/results-3885392`.
Offline revalidation reran the production Python checkers on saved checkpoints,
including independent budgets, placement, refresh schedules and exact restart.
No simulations were launched during this analysis.

See `verification.json`, `comparison-details.json`, `stress-results.json` and
`source-correspondence.json` in `Outputs/flux-theseus/hpc-results-3885392` for measured values and scope.

## Earlier failure records

# DeltaAI CPU/GPU worker results

Job3879104 passed the three CUDA kernel checks and all15 CPU-worker runtime
stages. The first coupled CUDA case aborted in conductivity-history logging.
Consequently, CUDA source accuracy, two-GPU coupling and CUDA restart comparisons
were not completed. This job is a failed campaign, not a full device pass.

![Recorded runtime stages](plots/hpc-worker-3879104-outcomes.png)

Green means the recorded stage passed; red means failed; gray means blocked.
The first CUDA launch reached timestepping and asserted on invalid mutable host
access. Four later launches waited for busy Slurm resources and timed out before
reaching their solver checks. Their failures are not numerical comparisons.

The archive verifies actual GH200 fluid execution and a CPU MFEM/HYPRE worker with
matching mesh identity. The test inputs/executable stayed unchanged during the job.
The recorded tests are ElectricalConductivity_standard_CUDA,
CompactConductivitySampler_CUDA, ElectromagneticPowerSource_CUDA and the worker
runtime recipe. This archive predates the ordinary-C++ caller test.

## Logging defect and regression

The compact conductivity buffer was host-readable while retaining a valid device
copy. Non-const Vector indexing in the history loop was then interpreted as mutable
host access, which MFEM correctly rejected. Logging now reads the const pointer
returned by HostRead. It neither changes conductivity nor transfers the full state.

The same assertion was reproduced locally using MFEM's debug-device backend. The
extended worker integration test now runs a successful debug-device worker case
with history enabled, requires finite ordered conductivity extrema, and retains
the existing1e-10 power bound. The focused integration passes after the fix,
including exact state/source/history comparisons, restart and rejection cases.
No numerical tolerance changed. The first verification attempt was blocked by an
omitted mesh-tool build target; that target was built and the rerun passed.

A new HPC CUDA run is required to verify this correction in that environment.
Resource cleanup after the aborted Slurm step is still open. There is no expected
numerical failure to accept or hide; do not increase tolerances or iteration limits
to address this memory-access assertion.
