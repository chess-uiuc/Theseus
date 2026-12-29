# Evolving LTE conductivity feedback

**The controlled LTE → Flux → fluid feedback loop passes on one and two ranks.
All nine focused checks pass.** Computed temperature, conductivity, power and energy
gain match the intended finite-refresh method to relative errors below 9e-14.

Holding conductivity fixed between EM refreshes introduces a measurable time lag:
with four refreshes the final temperature is 0.789 K below the continuous solution;
with sixteen it is 0.206 K below. The measured convergence order is 0.96–0.98,
as expected for this method. RK4 fluid stepping does not remove that EM refresh
lag. A production refresh interval must be chosen for the required time accuracy.

This is a source-only manufactured verification case using the standard Theseus
LTE table model and actual Flux solves. It uses synthetic material data with known
answers. It does not predict a PX operating point, use ring-coil excitation,
advance DG transport, or connect the main Simulation/PX controller. Helmholtz
conductivity transfer has its own existing tests; this evolving-feedback fixture
uses the standard LTE model.

## Independent expectations

An annulus extends from radius 0.01 to 0.02 m, over length 0.05 m. The manufactured
azimuthal peak electric phasor is real and uniform at 20 V/m; the imaginary part
is zero. Its mean Lorentz force is zero. The synthetic LTE table has

```
rho = 1 kg/m³
e = 2*T J/kg
sigma = 0.1*T - 10 S/m
initial T = 150 K
```

Initial velocity is (3,-1) m/s, so initial kinetic energy is 5 J/m³ and total energy
is 305 J/m³. Heat input is `0.5*sigma*20^2 = 200*sigma W/m³`. Since rho=1 and cv=2,

```
dT/dt = 100*sigma = 10*(T-100)
continuous solution: T(t) = 100 + 50*exp(10*t)
```

For EM interval h, conductivity is evaluated from the actual state at the start
of that interval and the resulting source stays fixed until the next refresh.
The independent exact discrete formula is

```
T_k = 100 + 50*(1+10*h)^k
T(t_k+s) = T_k + 100*(0.1*T_k-10)*s, 0 <= s <= h
```

The discrete formula tests whether this finite-refresh algorithm is implemented
correctly. The continuous exponential tests its time convergence. They are
different expectations: the nonzero gap between them is reported explicitly,
rather than treated as roundoff or hidden by the algebraic tolerance.

The manufactured EM load uses the independently expected conductivity to keep a
known constant field. Flux itself receives conductivity evaluated from the
computed fluid state. Both the transferred material values and the resulting
power are checked independently. This is a controlled imposed-field calculation;
a coil solution with physical operating controls is a separate application.

## What actually runs

At each refresh the driver:

1. Invalidates the fluid source so failed upstream work cannot reuse old rates.
2. Reconstructs conservative state at mapped fluid reference points from the
   current tensor-GLL nodes, then calls `LTEGas::EvaluateProperties` for conductivity.
3. Transfers that evaluated conductivity through the existing cached mesh maps.
4. Solves the actual manufactured frequency-domain problem in Flux.
5. Conservatively projects and copies the resulting power/force into the owned source.
6. Advances four MFEM RK4 fluid steps with that frozen source.

The driver uses 4, 8 or 16 refreshes over a final time of 1/32 s. The maps are created
once per refinement case and retained. Conductivity callback counts must remain
fixed during RK stepping. Table data outlive every gas-model/property evaluation.

At the second refresh, rank 0 alone receives an invalid fluid density. The
collective refresh must reject on every rank and leave EM fields, projected output
and fluid source unusable. After restoring valid state, an attempted step still
must reject without advancing state/time. A fresh successful refresh then recovers.
No old conductivity or source is silently substituted.

## Results

| Quantity compared with the finite-refresh formula | Limit | Largest relative error |
|---|---|---|
| Temperature history | 1e-8 | 7.27e-15 |
| Evolving conductivity | 1e-8 | 1.82e-14 |
| Delivered power | 1e-8 | 8.88e-14 |
| Fluid total-energy gain | 1e-8 | 8.80e-14 |

Every local nodal temperature/conductivity and transferred material value is also
checked. Density and momentum stay unchanged, and mean force stays zero, using
absolute 1e-10 + relative 1e-10. These expectations and limits are the same for one
and two ranks. There are 224 history records across both rank counts.

| EM refreshes | EM interval [ms] | Final temperature [K] | Continuous value [K] | Time-lag error [K] |
|---|---|---|---|---|
| 4 | 7.8125 | 167.553284764 | 168.341897059 | 0.788612294 |
| 8 | 3.90625 | 167.936532235 | 168.341897059 | 0.405364824 |
| 16 | 1.953125 | 168.136320450 | 168.341897059 | 0.205576609 |

Each refinement must produce convergence order between 0.9 and 1.1, as predicted
by the frozen-conductivity update above. Actual orders on both rank counts are
approximately 0.9601 and 0.9795. The solver also agrees with the independently known
finite-h error, so convergence is not inferred from comparing two numerical
solutions alone. This convergence requirement is separate from the 1e-8 checks
against the intended discrete method.

![LTE feedback histories, held input, convergence and fixed error limits](assets/em-power-source/lte-feedback.png)

Top left: continuous exponential in black, exact finite-refresh curves in color,
and actual computed temperatures as circles. Top right: conductivity evaluated
from evolving state versus the input held by Flux for the four-refresh case.
Temperature/conductivity histories show the one-rank runs.
Bottom left: actual final error versus the continuous solution, compared with a
first-order reference line. Bottom right: all errors against the finite-refresh
expectations divided by the same fixed allowance; points must stay below 1. The convergence/error panels include both rank counts.

## Test inventory and reproduction

| CTest | Plain-language purpose | Actual |
|---|---|---|
| FluxLTEFeedback_1Rank / _2Rank | Evolving-state LTE conductivity feedback, finite-refresh histories, convergence and invalid-state recovery | PASS |
| FluxRefreshTimestep_1Rank / _2Rank | Existing prescribed-conductivity real-EM refresh and timestep/failure checks | PASS |
| FluxConductivityTransfer_1Rank / _2Rank | Existing standard/Helmholtz material transfer and source tests | PASS |
| FluxConductivityTransferReaderTests | Reject malformed result records | PASS |
| FluxConductivityTransferPartitionAgreement | Material/source agreement across rank counts | PASS |
| ElectromagneticPowerSource_CPU | Existing source ownership, layout, invalid-input and energy-accounting checks | PASS |

Use the existing optional Flux harness configuration
(`THESEUS_TEST_FLUX_COUPLING=ON`) and installed Flux package, then:

```bash
cmake --build BUILD --parallel 2 --target flux_lte_feedback_tests \
  flux_refresh_timestep_tests flux_conductivity_transfer_tests electromagnetic_power_source_tests
ctest --test-dir BUILD --output-on-failure \
  -R '^(FluxLTEFeedback_[12]Rank|FluxRefreshTimestep_[12]Rank|FluxConductivityTransfer.*|ElectromagneticPowerSource_CPU)$'
```

The optional axisymmetric CPU catalog registers 85 checks; nine ran and 76 were not
run in this focused iteration. No previous expectation, assertion or tolerance
was removed or weakened. No new full suite or CUDA run was performed. XML/logs,
raw CSV, convergence/metrics, build/discovery records and frozen source evidence
are retained under `ValidationRuns/flux-library/iteration-039/` in the workspace.

The next integration stage is the production DG/PX controller with explicit EM
refresh scheduling, source ownership and failure handling. Its checks must include
refresh-interval sensitivity; these synthetic intervals are verification settings,
not selected PX operating values.
