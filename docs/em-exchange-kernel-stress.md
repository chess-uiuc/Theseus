# EM exchange kernel stress tests

`EMExchangeStress_CPU`, `EMExchangeStress_DEBUG` and `EMExchangeStress_CUDA` check
fixed-input conductivity evaluation and source delivery. They follow the existing
kernel-stress pattern: independent mathematical references, ordinary host
calculations, batched backend execution, repeated allocation and exact output
guards. They require no mesh, PLATO database, EM solve or evolving fluid state.

| Part | Expected result |
|---|---|
| Legacy LTE and Helmholtz conductivity | Match an independent bilinear conductivity formula and an ordinary host evaluation for the same conserved input |
| Compact source scatter | Copy every supplied rate exactly to its declared cell/node and write exact zeros to all other cells |
| Source application | Match an independent host loop for total-energy and both momentum rates; leave mass and passive scalars unchanged |
| Packet ownership and map reuse | Changing the caller's packet/map after update cannot change the held rates; later maps and empty updates clear stale values |
| Guard entries | Remain exactly equal to their sentinel value after every kernel |

Conductivity fixtures include table nodes, interiors and near-knot values,
zero/tiny/ordinary/large conductivity scales, and nonzero velocity so internal
energy must be recovered from total energy. Both table models use synthetic
analytic fixtures. Source packets include values near1e-12, the two near-zero
heating values from the failed HPC comparison, and values through1e8. Those two
heating values are distinct inputs here: each must be copied correctly. The
separate projection test still requires CPU/GPU-run source agreement.

Full conductivity batches contain0,1,127,128,129,4097,65537 and1048579 points,
repeated three times for each of eight table/scale fixtures. Source tests use
0,1,127,128,129,4097 and65537 cells,1/9/16 nodes per cell, six equations and four
successive maps, including an empty map and reversed compact ordering. The largest
source case has1048592 nodes. These sizes exercise empty/tail/block-boundary cases.

Analytic and host/backend comparisons use the existing coupling bound:
`1e-10 + 1e-10*abs(reference)`. Copied rates, zero conductivity, guards, mass and
passive scalars require exact equality. Nonfinite values fail. Each executable
returns nonzero if any check fails and reports counts and largest error fractions.
CUDA mode also fails unless MFEM actually selected CUDA.

## Build and run on DeltaAI

Use the sourceable workflow environment and the corrected EM implementation
boundary (`theseus_em_source`). The build should contain
`src/ElectromagneticPower.cpp`; apply the earlier boundary correction if that file
is absent. This test update changes no production numerical methods and requires
no experimental Flux limiter changes.

```bash
source ~/flux-worker-deltaai.env
cmake -S "$THESEUS_SOURCE" -B "$THESEUS_BUILD" \
  -DBUILD_TESTING=ON -DTHESEUS_BUILD_KERNEL_STRESS=ON
cmake --build "$THESEUS_BUILD" --parallel "$BUILD_JOBS" --target em_exchange_stress_tests
```

Inside a GPU allocation, run these registered checks in the foreground:

```bash
ctest --test-dir "$THESEUS_BUILD" --output-on-failure \
  -R '^EMExchangeStress_(CPU|DEBUG|CUDA)$'
```

To run only the GPU entry, use `-R '^EMExchangeStress_CUDA$'`. Add the same visible
CTest command to your tests-only batch script after building this target. The
existing coupling batch campaign and its limits are unchanged by enabling this
optional target. This command runs only the new stress checks, not the full suite.

## Results and development runs

CTest runs each backend in `tests/em-exchange-stress-BACKEND` under the build.
`em-exchange-stress.csv` contains per-batch host/analytic error fractions and a
cumulative failure count. Fractions must be at or below one; failure count must
remain zero. Full stdout/check counts are in `Testing/Temporary/LastTest.log`.
Keep the CTest log, CSV files, source/build identity and GPU details with HPC results.

The executable also accepts `[cpu|debug|cuda] [quick|full]`; CTest selects full.
Quick mode uses smaller batches for development and is not the full stress run.
CPU/debug passes establish local math/memory behavior; CUDA compilation and
execution must be verified on HPC.

These kernel checks isolate the GPU-capable portions of exchange. Flux currently
runs on CPU workers. The unresolved near-zero heat projection regression remains
separate and failing; passing these checks cannot change its status.

[Current local results and plot](em-exchange-stress-results.md) document the full
CPU/debug checks and explicitly track CUDA execution as pending.
