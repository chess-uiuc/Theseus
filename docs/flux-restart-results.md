# Coupled checkpoint/restart results

**Saving and restoring held EM sources reproduces the uninterrupted calculation
in the tested fixed-timestep cases.** Fluid states, EM rate files and refresh
schedules match exactly within each MPI layout. The independent energy budget
also passes its existing 1e-8 relative limit.

## What is tested

Theseus runs the actual LTE air11 → Flux coil solve → DG source path. The setup
uses the same small closed receiver as the [runtime exchange check](runtime-flux-results.md):
P2 fluid, P3 EM, RK4, LLF, fixed meshes and 20 W of deposited power. Only one of
16 parent cells belongs to the fluid. With two MPI ranks, one rank has no fluid
cells but still participates in the EM solve and checkpoint/restart.

The EM refresh interval is h = 1/1048576 s. Fluid steps are h/4 and the run ends at
4h after 16 steps. This deliberately leaves multiple fluid steps between EM
updates. The test interrupts and resumes at:

| Checkpoint | Saved state of the EM exchange | Expected restart behavior |
|---|---|---|
| Cycle 0, time 0 | No solve yet; empty source and initial event due | Solve Flux once at time zero |
| Cycle 3, time 0.75h | Rates computed at time 0; next solve at h | Restore those rates; keep them until h |
| Cycle 4, time h | Previous rates held; next event is due now | Solve Flux once at h before the next fluid step |
| Cycle 7, time 1.75h, after an earlier restart | Original periodic schedule still active | Keep rates until 2h; preserve the original clock origin |

The first three cases run with both one and two ranks. The final case is a second
restart on two ranks. All checkpoints from the restart onward are compared with
their uninterrupted counterparts. This is a comparison within the same MPI
partition, executable and fixed timestep, not a claim that different rank counts
produce identical bytes.

## Expected and actual results

![Fluid energy, held force, refresh timing and exact checkpoint comparisons](assets/em-power-source/flux-restart.png)

- **Upper left:** the black dashed line is the prescribed energy input, 20 W ×
  time. The blue line comes from independently integrated uninterrupted fluid
  checkpoints; orange markers come from the run restarted between EM updates.
  They should coincide. Maximum energy-gain relative error across the restart
  cases is 1.49e-9, below the unchanged 1e-8 limit.
- **Upper right:** the actual held axial-force rate at one fluid node is shown
  before and after restart. The restored rate must equal the uninterrupted rate
  until the next scheduled EM update; restarting must not trigger an early solve.
  All power and force nodes are also compared in the checkpoint-file checks.
- **Lower left:** open circles mark expected EM solve times, 0, h, 2h and 3h.
  Crosses are actual successful solves read from the exchange logs. Both restart
  choices must have the same four events, with no early, duplicate or skipped solve.
- **Lower right:** each case must have exactly zero differing bytes. All 304
  compared binary fluid/source files are identical across 98 checked times
  (152 local rank/checkpoint comparisons). Metadata and combined per-rank refresh
  histories match too. Restart does not modify the checkpoint it loads.


![Actual energy errors for every restart case compared with the fixed limit](assets/em-power-source/flux-restart-energy-error.png)

Each blue bar is the largest independently measured energy-gain error for that
restart case. Every bar must lie below the red 1e-8 line; exact restart equality
alone would not catch an energy error shared by both runs.

The history files are segmented on restart, preserving the earlier log. The test
combines those segments and compares every recorded refresh row with the
uninterrupted history, including current, power, conductivity samples and clock.
EM fields are rebuilt at the next refresh; restoring held source rates needs no
material evaluation or early field solve.

## Invalid restart checks

Nine deliberately invalid two-rank inputs must stop before the next fluid step:
a missing EM file, truncated rate data, a nonfinite rate on the fluid owner,
an invalid next event, clocks that disagree between ranks, changed EM power,
changed mesh coordinates with the same element counts, coupling disabled for a
coupled checkpoint, and missing coupling metadata. All are rejected. These are passing rejection tests: the intended result is a clear
failure of the invalid simulation, with no later checkpoint written.

The component checks separately exercise the empty initial source, exact held-rate
copying, collective invalidation when only one rank rejects a packet, and rebuilding
fields at the next event. A normal decimal event time can differ by one floating-
point rounding unit from its indexed expression; clock validation uses the same
event-time comparison as stepping. No source/energy acceptance tolerance is changed.

## Coverage and use

Run `tests/flux_restart_integration_test.py` as documented in
[runtime Flux usage](runtime-flux.md#checkpoint-and-restart). The shared test runner
registers it once as `integration-flux-restart` for a Flux/PLATO-capable axisymmetric
build. The full suite has not been rerun. All 24 focused CTests pass, including the
new clock/rate persistence checks. The actual runtime coil exchange check and
ordinary axisymmetric checkpoint/restart checks also pass, the latter in builds
with Flux enabled and disabled. No numerical tolerance or existing assertion was
removed or weakened.

This verifies persistence and timestep exchange mechanics. The coarse P3 current
in this artificial box is still underresolved, as the separate runtime report
explains. Exact restart does not establish physical current accuracy. Adaptive
fluid-step controller persistence, changed MPI partitions, coupled Helmholtz
operating cases and representative PX validation require separate work. The
verification flux remains LLF; the production direction is Pirozzoli with
LTE-compatible configurable dissipation and evaluation of Helmholtz LTE.
