# Actual DG receiver with LTE-compatible LLF/LFR

**The actual axisymmetric DG receiver passes all seven focused checks on one and
two ranks using LTE-compatible LLF/LFR.** Maximum relative fluid energy-gain error
is 9.45e-13, below the unchanged 1e-8 limit.

The earlier Pirozzoli fixture used its default Roe dissipation, which assumes a
gamma-law relation and is unsuitable as a general LTE baseline. Selecting that
combination was a fixture mistake. The baseline now uses the existing LLF/LFR
implementation supported for LTE by the production factory. Only the included
flux header, flux type and reported flux name changed. The cases, fields,
geometry, timesteps, conservation assertions and all tolerances are identical.
No production flux default or discretization was changed.

The earlier Pirozzoli results are retained. Switching to LLF also changes the
volume flux, so the new passing result does not prove Roe dissipation caused the
previous energy discrepancy. The prior claim of a confirmed general axisymmetric
DG defect was too broad and is withdrawn. A controlled comparison holding the
volume flux fixed is needed to attribute the Pirozzoli-specific result.

## What is connected

The fixture uses the production P2 LLF/LFR Euler DG operator with standard LTE
tables, axisymmetric geometric terms, interelement face exchange and closed slip
walls. The fluid is a submesh of the actual Flux parent mesh. It attaches the owned
EM source through `SetSources` before `Finalize`, as the normal source path does.
The DG operator owns the table data used to prepare its device-ready gas view.

At each EM refresh, conductivity is evaluated from the current DG grid function
using `LTEGas::EvaluateProperties`. Cached maps transfer it to Flux. An actual
manufactured EM solve supplies conservative power/force projection and owned
source delivery. The production DG operator, not a source-only surrogate, then
advances using MFEM RK4. Sources are frozen between refreshes.

This is a controlled receiver fixture, not the main Simulation/PX runtime hookup.
It uses synthetic tables and manufactured volume loads/boundary fields rather
than an actual coil operating calculation. The manufactured fixture verifies the exchange and discrete budgets; it is not a
validated PX physical prediction.

## Expected behavior

The annular domain has radii 0.01 and 0.02 m and length 0.05 m. Initial fluid is at
rest with rho=1 kg/m³ and T=150 K. The table has e=2T, p=rho*T, sigma=0.1T-10,
cv=2 and cp=3. It supplies positive sound-speed/gamma data for the DG flux.
The fixed fluid step is 1/65536 s and the final time is 1/1024 s.

The uniform case uses real azimuthal E=20 V/m and zero imaginary field. Its mean
force is zero. It must stay uniform and at rest while heating according to the
independent finite-refresh formula

```
T_k = 100 + 50*(1+10*h)^k
T(t_k+s) = T_k + 100*(0.1*T_k-10)*s
```

There are 4, 8 or 16 refreshes. The nonuniform case instead uses

```
Er = 20*(r/R)*(1+z/L)
Ei = 20*(r/R)^3*(2-z/L)
```

with four refreshes. Its manufactured load uses the actual transferred material
to keep this known field. The field is checked independently at element centers.
Nonuniform power and nonzero force must enter the DG equations, pressure gradients
must activate transport, and the fluid must move. Density/temperature are then
spatially varying, so no uniform-temperature formula is asserted for this case.
Its CSV expected-temperature entry is NaN, meaning no such expectation applies.

Closed walls do no energy work and permit no mass flux. Therefore total mass must
stay fixed and total fluid energy gain must equal the time integral of EM power.
Net momentum can change because wall pressure also exerts forces. To isolate EM
force delivery, the test compares source-on minus source-off DG residuals at the
same state against the returned force, rather than treating EM force as the entire
momentum budget.

Physical projection weights are checked against the DG quadrature/Jacobian weights
multiplied by 2*pi*r. Source residual increments are checked node by node and as
integrals against independent donor-volume quadrature. Zero-source controls never
change the accepted simulation state; the original packet is restored afterward.

At the second refresh, an invalid density on rank 0 alone must reject the collective
LTE/EM update. Old fields/output/source must be unusable. After restoring valid
state, a DG step still rejects until a valid refresh succeeds, with no accepted
state or time advance. These failure/retry checks pass in both rank-count runs.

## Actual results

| Check | Requirement | Actual |
|---|---|---|
| Uniform temperature vs independent formula | Relative error <=1e-8 | PASS: 3.40e-15 |
| Actual DG source power vs donor integral | Relative error <=1e-8 | PASS: 1.33e-15 |
| Actual DG axial/radial force increments vs donor | Relative error <=1e-8 | PASS: max 3.38e-11 |
| Nonuniform transport and motion | Nonzero residual and speed >1e-8 m/s | PASS: peak speed 0.0226 m/s |
| Closed-domain mass | Relative error <=1e-8 | PASS: 7.19e-16 |
| Total-energy gain vs integrated EM power | Relative error <=1e-8 | PASS: 9.45e-13 |
| Internal plus kinetic gain vs input power | Relative error <=1e-8 | PASS: 9.45e-13 |
| Frozen source, refresh boundaries and rejection/retry | Behave as described above | PASS |

Both rank counts use the same expectations and limits. There are 512 recorded
history rows. All closed-domain checks pass with LTE-compatible LLF/LFR. Any
budget violation still makes the test fail; there is no expected-failure flag.

![Actual receiver histories and failing energy budget](assets/em-power-source/dg-receiver.png)

Top left shows exact uniform-temperature formulas and actual DG results. Top right
shows the independent EM-power time integral and actual energy gain for the
nonuniform case; their error is quantified in the error panel. Bottom left shows actual cell-center temperatures and velocity directions.
Bottom right plots actual errors divided by the fixed allowance. Every point is below 1; any
value above 1 would fail the test.

![Actual force delivery into DG equations](assets/em-power-source/dg-source-forces.png)

The force plots compare independent donor integrals with actual source increments
in the DG residual. Force delivery and subsequent closed-energy evolution both pass in the LLF/LFR
fixture. They are tested separately.

## Earlier Pirozzoli result and limits of attribution

The earlier setup produced a 7.40e-8 energy-gain error against the same 1e-8 limit.
Its source-disabled final state had net energy rate -1.7005e-8 W. A diagnostic
expression using the matching two-point volume flux canceled that residual on
this annulus, but it was never applied to the state or used as accepted energy.
Those source snapshots, executable, failing XML/logs, complete trajectories and
figures are retained under `ValidationRuns/flux-library/iteration-040/`.

Pirozzoli's face kernel calls Roe dissipation. The latter computes a Roe sound
speed from `(gamma-1)*(H-kinetic_energy)`, a gamma-law assumption. This is not a
general LTE dissipation construction. The synthetic table in this fixture itself
has constant gamma, so that compatibility warning alone is not proof of the
numerical cause of the earlier discrepancy. LLF changes both volume and face
fluxes. We therefore retain the earlier result for investigation rather than
claiming that Roe caused it or that a general DG defect has been repaired.
See [the investigation record](detected-defects.md).

## Tests and reproduction

| CTest | Expected | Actual with LLF/LFR |
|---|---|---|
| FluxDGReceiver_1Rank | PASS | PASS |
| FluxDGReceiver_2Rank | PASS | PASS |
| FluxLTEFeedback_1Rank / _2Rank | PASS | PASS |
| FluxRefreshTimestep_1Rank / _2Rank | PASS | PASS |
| ElectromagneticPowerSource_CPU | PASS | PASS |

Configure the optional Flux harness in an axisymmetric build, then:

```bash
cmake --build BUILD --parallel 2 --target flux_dg_receiver_tests \
  flux_lte_feedback_tests flux_refresh_timestep_tests electromagnetic_power_source_tests
ctest --test-dir BUILD --output-on-failure \
  -R '^(FluxDGReceiver_[12]Rank|FluxLTEFeedback_[12]Rank|FluxRefreshTimestep_[12]Rank|ElectromagneticPowerSource_CPU)$'
```

The catalog has 87 optional axisymmetric CPU tests. Seven ran and passed; 80 were
not run. The full suite stays deferred. No existing check, expectation or tolerance
was removed or weakened. The uncommitted fixture's flux selection was corrected
for its intended LTE use. The original fixture table-ownership crash was corrected
separately and is documented in the earlier evidence.

Current LLF/LFR XML/logs, CSV/fields/metrics, source snapshot, exact flux-only-change
comparison and plots are retained in `ValidationRuns/flux-library/iteration-041/`.
The next integration work is production exchange ownership, scheduling and PX
runtime configuration using an LTE-compatible numerical flux.

## Reusable exchange ownership

The receiver now uses `FluxExchange` to own its solver/maps, publish sources and
limit steps at EM events. The same numerical expectations pass unchanged.
[Current owner/scheduler results and plots](exchange-controller-results.md).
