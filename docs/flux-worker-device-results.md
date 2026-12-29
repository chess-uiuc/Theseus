# CPU worker / device workflow results

DeltaAI job 3885392 passes all seven kernel tests and both CPU/CUDA runtime
campaigns. The previously failing straight-case source comparisons now pass.
See [detailed HPC results](flux-worker-hpc-results.md) for measured errors,
restart evidence and the remaining main.cpp build-file difference.

![Actual CPU/CUDA checkpoint comparisons](plots/hpc-3885392-cpu-gpu-differences.png)

Every curve must stay below one. These curves include all saved checkpoints for
straight one-pair, straight two-pair and curved p=3 two-pair runs. They show the
largest numerical difference divided by the unchanged allowed difference.

## Earlier local CPU workflow check


The CPU workflow check passes. The returned DeltaAI campaign passed its three
CUDA kernels and CPU runtime checks, then aborted in coupled CUDA history logging.
See [HPC results and the logging regression](flux-worker-hpc-results.md). The local
CPU results below describe the original workflow check; they are not a CUDA pass.

Nine simulations passed: CPU reference, requested CPU target, and restarted target
for each of straight one-pair, straight two-pair, and curved p=3 two-pair meshes.
All 15 reported stages passed. Conserved states and held sources matched the CPU
reference exactly. Same-device restart checkpoints were byte-identical. The
independent deposited-power and energy-gain checks passed their existing limits.

![Measured CPU comparisons and energy errors](plots/worker-device-cpu-selfcheck.png)

The left plot compares every saved conserved-state and held-source value against
the CPU reference. Zero means exact numerical equality. The right plot compares
integrated energy gain with deposited power times elapsed time. Every curve must
stay at or below the red line. This plot is a CPU workflow check; it is not a CUDA
result. The batch campaign produces the same plots from actual CUDA results.

The eight affected CTests pass after building the initially omitted timer test
executable. The initial timer launch failed because its executable was absent;
it did not reach a numerical check. Three helper tests reject incorrect device
reports, duplicate GPU assignments, nonfinite values and excessive differences.
No failing numerical result is currently expected. Any CUDA failure must be
reported as a failure and investigated using its saved logs and checkpoints.

See [test inventory, expectations and batch commands](flux-worker-cuda-testing.md)
for exact acceptance criteria and the hardware test matrix.
