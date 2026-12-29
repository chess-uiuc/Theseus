# Reusable exchange and refresh-clock results

**The reusable Flux owner/scheduler passes the focused checks on one and two
ranks. The actual DG receiver now uses this component and retains its passing
energy and force checks.** All nine focused CTests pass; no full suite ran.

`FluxExchange` owns the EM solver, fixed parent/fluid maps, current report and
periodic refresh clock. The fluid source stays owned by SourceSystem. This replaces
the private refresh sequence in the DG test with an application-usable component.
The main Simulation/PX mesh startup and runtime configuration are not wired yet.
[API, lifetime and integration sequence](flux-exchange.md).

## What the clock/coil test checks

The test calls Flux's normal coil `Solve`, with an absorbed-power target of 0.05 W,
using an annular numerical fixture. Conductivity changes from 5 to 7.5 to 10 S/m at
successful refreshes. The source projection must still deliver the 0.05 W target.
These are numerical API checks, not a physical torch validation.

The EM period is 0.1 s. A nominal fluid step of 0.07 s must be shortened to land on
EM boundaries. The expected accepted sequence is:

| Step start [s] | Actual step [s] | End [s] | Successful refresh count |
|---|---|---|---|
| 0 | 0.07 | 0.07 | 1 |
| 0.07 | 0.03 | 0.1 | 1 |
| 0.1 | 0.07 | 0.17 | 2 |
| 0.17 | 0.03 | 0.2 | 2 |
| 0.2 | 0.07 | 0.27 | 3 |
| 0.27 | 0.03 | 0.3 | 3 |

Both rank counts use the same expectations. The decimal times exercise nonbinary
floating-point event handling. Events are calculated from the origin and integer
refresh count; failed calls do not advance that count. Power integrated over the
accepted intervals must be 0.05*0.3 = 0.015 J. This clock test sums source*time;
it does not evolve a fluid solution at those large nominal steps. The actual DG
case separately advances stable fluid steps and measures the resulting state.

The same tests also require:

- An initial refresh before stepping; rejection of zero/invalid step sizes,
  missed/backward event times and nonfinite times.
- Collective rejection of inconsistent schedule parameters or refresh arguments.
- No publication after a real EM nonconvergence report. A one-iteration cap
  deliberately makes that separate test solve fail to converge.
- Collective rejection of invalid conductivity supplied on one rank.
- No usable fluid source on any rank if one rank cannot accept delivery. The test
  temporarily changes the initialized source layout on rank 0 to trigger that error.
  Other ranks must invalidate their copies too. It checks actual Source::Add
  rejection as well as the owner's readiness/report/snapshot guards.
- Retry at the same scheduled time after valid inputs/layout are restored.
- Copied snapshots unchanged after later refreshes and after owner destruction.
  Destroying the owner must invalidate the source it published.

Projection failures are also handled collectively by the component; this focused
fixture injects the delivery failure rather than a separate projection-only error.
Coefficients are borrowed per call; sources remain frozen without more material
callbacks during clock stepping.

## Numerical results

| Check | Required | Largest measured relative error |
|---|---|---|
| Normal coil → published power | <=1e-8 | 1.39e-15 |
| Power integrated over clipped intervals | <=1e-8 | 8.68e-16 |
| Actual DG energy gain through the reusable component | <=1e-8 | 9.45e-13 |
| Actual DG source power increment vs donor integral | <=1e-8 | 1.33e-15 |
| Actual DG force increments vs donor integrals | <=1e-8 | Max 3.38e-11 |

All prior DG physical/nodal expectations are retained. Its direct material/solve/
projection/delivery sequence now calls `RefreshPrescribedLoad`, its timestep uses
`LimitStep`, and added assertions check that a failed refresh cannot advance the
clock. The check that conductivity transfer removes old projected output is now
inside the reusable component and is collective. No previous numerical tolerance
or acceptance condition was relaxed.

![Actual accepted steps, refresh counts, coil power and integrated source](assets/em-power-source/exchange-controller.png)

The top panels show accepted step intervals and successful publication counts.
The bottom panels compare actual coil-source power and its time integral with
independent prescribed-power expectations. Negative cases above are asserted
rejections; they are not converted into successful publications or plotted as
extra refreshes.

![Current actual DG results using the reusable owner](assets/em-power-source/dg-receiver.png)

The DG plot is regenerated from the current component-driven run. It shows uniform
heating against the independent formula, nonuniform fluid energy gain against the
EM power integral, actual temperatures/motion and errors below the same limit.
[DG fixture details and earlier Pirozzoli attribution](dg-receiver-results.md).

## Focused inventory

| CTest | What it verifies | Actual |
|---|---|---|
| FluxExchangeController_1Rank / _2Rank | Normal coil refresh, ownership, clock, nonconvergence, collective failure/retry and lifetime | PASS |
| FluxDGReceiver_1Rank / _2Rank | Same component in the real axisymmetric DG/LTE/EM exchange | PASS |
| FluxLTEFeedback_1Rank / _2Rank | Existing source-only LTE feedback and temporal convergence | PASS |
| FluxRefreshTimestep_1Rank / _2Rank | Existing manufactured EM refresh and source-time budgets | PASS |
| ElectromagneticPowerSource_CPU | Existing physical source layout, validity and energy accounting | PASS |

The optional axisymmetric CPU catalog contains 89 checks. Nine ran and 80 were not
run in this iteration. The full suite remains deferred. The main executable has
no new Flux dependency or configuration changes. No device execution or performance
claim is made here.

Build the affected targets with the optional Flux harness enabled, then run:

```bash
cmake --build BUILD --parallel 2 --target flux_exchange_controller_tests \
  flux_dg_receiver_tests flux_lte_feedback_tests flux_refresh_timestep_tests \
  electromagnetic_power_source_tests
ctest --test-dir BUILD --output-on-failure \
  -R '^(FluxExchangeController_[12]Rank|FluxDGReceiver_[12]Rank|FluxLTEFeedback_[12]Rank|FluxRefreshTimestep_[12]Rank|ElectromagneticPowerSource_CPU)$'
```

Raw clock/DG CSV, fields, metrics, XML/logs, source snapshots and build inputs are
retained under `ValidationRuns/flux-library/iteration-042/` in the workspace.
Next is the production shared-parent mesh startup and boundary-label path, then
main runtime scheduling/configuration and restart handling. LLF/LFR remains the
temporary verification baseline; intended production numerics are Pirozzoli with
compatible dissipation and evaluation of Helmholtz LTE.
