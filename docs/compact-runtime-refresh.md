# Compact conductivity in the normal EM refresh

With EM coupling enabled, each scheduled refresh now evaluates conductivity from
the conserved fluid state using the cached sampler and RHS device-cache LTE model.
Flux receives the compact conductivity buffer. The fluid state is not read on the
host by this sampler. The EM solve, power normalization, material representation,
source projection, refresh times and checkpoint format are unchanged.

Only four conductivity values per shared quadrilateral cross to the host. The
returned buffer contains heating and both force components at fluid nodes on
shared cells. [Source delivery](compact-source-scatter.md) stages only compact
values and uses an MFEM kernel to fill dense held storage, including zeros outside
the overlap. The [normal CPU worker runtime](cpu-worker-runtime.md) supplies independent CPU
execution for Flux while fluid ranks select their own backend. Local verification
uses CPU fluid; GPU execution and placement/timing are the next validation step.

## Automated checks

- `CompactFluxExchange_{1,2,3}Rank` compares compact and coefficient/dense paths
  on straight and curved partial-overlap meshes. A producer exception on rank0
  must invalidate sources on every rank and retain the event clock. A correct
  retry must recover the reference rates. Existing rate comparison limit is
  `1e-12 + 1e-8*abs(reference)`; it has not changed.
- `PXCompactFluxExchange_{1,2}Rank` retains the actual coarse-PX comparison.
- `CompactConductivitySampler_{1,2,3}Rank` checks original/Helmholtz tables,
  fluid orders1/3, both vector orderings, material corners and interior points,
  empty ranks, invalid states and changing/zero conductivity.
- The central integrated checks `flux-runtime`, `flux-sibling-runtime`,
  `flux-restart`, `px-coupling-startup` launch the normal executable. They require
  the existing power/energy accuracy, correct source support, scheduled refresh
  and same-partition restart equality.

Run a focused CPU check from an independent writable results directory after
building Theseus and the listed CTest targets with installed Flux and PLATO:

```bash
ctest --test-dir "$BUILD" --output-on-failure \
  -R '^(CompactConductivitySampler_[123]Rank|CompactFluxExchange_[123]Rank|PXCompactFluxExchange_[12]Rank|FluxExchangeController_[12]Rank|FluxDGReceiver_[12]Rank|FluxRuntimeConfigTests)$'
# Run each named script from tests/ with the same following arguments:
"$PYTHON" "$SOURCE/tests/flux_runtime_integration_test.py" \
  --source "$SOURCE" --executable "$BUILD/theseus" \
  --database "$PREFIX/database" --device cpu
```

The other script names are `flux_sibling_runtime_integration_test.py`,
`flux_restart_integration_test.py`, and `px_coupling_startup_test.py`.
The PX script also needs built `px_coupling_mesh` and `px_domain_verification`.
Use the platform MPI setup from the normal test runner/launcher.

## Saved CPU baseline comparison

`tools/compare_compact_runtime.py` reads outputs of the runtime integration check
before and after this change. For each matching case and MPI partitioning it
compares conserved-state arrays, held heating/force arrays and refresh histories.
Expected numerical values are exactly equal. This expectation applies to this
CPU refactor comparison, not arbitrary compilers/devices or different partitionings.
The four cases are one rank, two ranks, two ranks with an additional fluid heat
source, and a higher-order EM solve; each performs four refreshes.

```bash
"$PYTHON" "$SOURCE/tools/compare_compact_runtime.py" \
  --reference "$SAVED_REFERENCE_RUNTIME_RESULTS" \
  --candidate "$CURRENT_RUNTIME_RESULTS" --output "$PLOTS"
```

It writes measured differences, a PASS/FAIL JSON record and the plot, and returns
failure for unequal values. Missing records are errors. Retain the input result
directories to reproduce the comparison. Use matching compiler floating-point
flags for the candidate and reference builds.

## Current results

**All affected checks pass:**14 CTest checks and four integration checks covering
normal runtime, sibling-domain runtime, checkpoint restart and PX startup/evolution.
The current implementation and test inputs match the recorded tested sources.

The matched-build comparison passes all60 state/source checkpoint payload
comparisons with **zero numerical difference**. Refresh histories also match
exactly. Each pair uses the same case and MPI partitioning. This is not a claim
of exact agreement between different MPI partitionings.

![Passing exact comparison with matching build flags](assets/em-power-source/compact-runtime-equivalence.png)

Every plotted point is the measured maximum difference across checkpoints for
that case. The dashed line is the expected value: exactly zero. All points lie
on it. [Measured passing results](compact-runtime-results.json).

PX passes on one and two ranks:32 fluid steps, four EM refreshes, prescribed80kW
power, zero sources in fluid-only cells, and byte-identical same-partition restart
from step5. These focused checks do not constitute a new full-suite run.

## Why the first comparison failed

The first comparison used different compiler floating-point settings. Its maximum
conserved-state difference was7.45e-9 and held-source difference1.86e-8; the exact
comparison correctly reported FAIL. Initial held sources matched, with differences
appearing during fluid evolution.

The saved baseline disables FMA contraction and unsafe floating-point transformations;
the first candidate used compiler defaults. Rebuilding with the baseline settings
made all compared values exactly equal, without changing implementation, numerical
inputs or comparison criteria. The discrepancy was caused by unequal build settings.
The original failure remains available for inspection below.

![First exact comparison failed with mismatched build flags](assets/em-power-source/compact-runtime-mismatched-build.png)

[Measured first-comparison results](compact-runtime-mismatched-build.json).
These raw maxima mix components with different SI units and serve as diagnostics,
not normalized physical error estimates.
