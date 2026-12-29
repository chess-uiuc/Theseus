# Full-device PX coupling over multiple timesteps

This verification extends the existing coarse full-device PX startup check to
multiple EM refreshes and a restart between refreshes. It uses actual LTE
conductivity and the 80 kW coil solve. All physical surfaces except the axis use
closed slip boundaries for this software check. Physical injection and production
meshes are developed separately.

## What is tested and what must happen

The original serial/two-rank one-step startup assertions remain. The extended
case advances32 RK4 fluid steps at p=3, with an EM refresh every8 steps. Its
binary-exact timestep is2^-30 s; total simulated time is29.8023224 ns. The existing
coarse startup CFL estimate scales to approximately0.045 at this timestep.
This is long enough to exercise coupling events, not to develop the physical flow.

| Check | Required result |
|---|---|
| Refresh events | Exactly0,7.4505806,14.9011612 and22.3517418 ns on every rank; correct counts and next-event times |
| LTE material sampling | Exactly four samples per overlap cell per refresh; no fluid-only samples |
| Power | Every solve and integrated held source delivers the configured80 kW within relative1e-10 |
| Source support | Every heat/force component is exactly zero in fluid-only cells |
| Holding sources | Source arrays remain exactly unchanged between refresh events |
| Fluid response | Conserved state remains finite and changes from its initial value |
| Closed-fluid energy | Gain agrees with absorbed power times elapsed time within1e-9 J +1e-8 times expected gain |
| Restart from step5 | Steps6–32 have byte-identical conserved-state and held-source checkpoint files versus uninterrupted evolution; subsequent refresh histories match exactly |

Run each case on one and two ranks. Restart comparisons use the same partition;
they do not require byte identity between different rank counts.

The integration requests `--runtime-partition` from the native MFEM auditor,
matching the simulation's default conforming-mesh partitioning instead of the
auditor's separate axial-split geometry test. The auditor exports the exact
parent-mesh identity, per-rank physical quadrature weights and
parent-cell IDs for the curved fluid elements. The integration verifies that
checkpoint parent geometry and cell ownership/order match before integrating.
It also checks the whole-domain conductivity-sample total at every refresh. Energy
gain is summed from local changes relative to the initial nodal energy, avoiding
subtraction of two large integrated background energies. Source power uses the
same physical axisymmetric nodal measure. No unweighted node sum is used.

## Running and interpreting the result

The existing central-runner entry `integration-px-coupling-startup` exercises both
the original and extended checks; it is registered once. Build the domain tools
alongside Theseus with the normal axisymmetric PLATO/Flux configuration. The
runtime test always launches Theseus through `scripts/run_theseus.sh`.

```bash
"$PYTHON" "$SOURCE/tests/px_coupling_startup_test.py" \
  --source "$SOURCE" --executable "$BUILD/theseus" \
  --database "$PREFIX/database" --device cpu
"$PYTHON" "$SOURCE/tools/plot_px_coupling_evolution.py" \
  --results px-coupling-startup-results.json --output PLOTS
```

Use the site's normal MPI configuration. An exceptional local launcher override
can be supplied once at the top level, as with other integration checks.
The domain-audit utility uses that same launcher for its per-rank geometry output.

`px-coupling-startup-results.json` retains measured evolution, refresh and restart
records. Partial results are marked IN_PROGRESS and an exception records FAIL;
a failed or incomplete run is not a pass. Raw checkpoint/history files are retained
in the reported integration working directory. The plot shows measured energy
against80 kW×time, error against its declared bound, power at refreshes and exact
restart differences. Plot generation does not change acceptance.

## Measured results: PASS

Both one- and two-rank cases pass all32 steps and four refreshes. Both restarts
from step5 match every subsequent conserved-state and held-source checkpoint
byte-for-byte; subsequent refresh histories also match. All fluid-only source
components remain exactly zero. The corrected audit matches each simulation's
actual partitioning and checks both per-rank and whole-domain sample counts.

| Measurement | Actual | Required |
|---|---:|---:|
| Final fluid energy gain | 0.0023841857415 J | 0.0023841857910 J within the energy bound |
| Maximum energy-budget error | 4.9532e-11 J | ≤1e-9 J +1e-8 times expected input |
| Maximum relative held-source power error | 1.60e-14 | ≤1e-10 |
| Fluid-only heating/force | exactly0 | exactly0 |
| Restart state/source differences | exactly0 | byte-identical |
| LTE samples per refresh, whole domain | 5,492 | four per overlap cell |

The full integration took12 min41 s. No test tolerance was relaxed. The earlier
partitioning-check failure and launch failures remain recorded in the development
evidence. The passing execution uses the corrected checker and unchanged solver.

![Measured PX energy, power and restart checks](assets/em-power-source/px-coupling-evolution.png)

Top left: measured energy gain follows80kW×time. Top right: its error stays below
the dashed acceptance bound. Bottom left: every refresh delivers80kW. Bottom
right: restart differences are exactly zero. Dotted lines mark the saved restart.
The one/two-rank curves largely overlap.

![Measured LTE conductivity and coil current](assets/em-power-source/px-coupling-material-response.png)

The small conductivity increase and corresponding change in required coil
current show the refreshes responding to the evolving fluid state. The signed
current changes from approximately−374.969614 to−374.969415 A. These are measured
responses over29.8ns, not predictions of the eventual physical torch state.

[Machine-readable measurements](px-coupling-evolution-results.json) retain all
66 evolution records and54 restart comparisons. This is focused verification;
the preceding full-suite pass belongs to the committed baseline.
