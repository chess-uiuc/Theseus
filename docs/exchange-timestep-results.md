# Timestep and exchange results

**The controlled source-only timestep checks pass on one and two MPI ranks.**
MFEM ForwardEuler, RK2, RK3SSP and RK4 advance the actual Theseus source-stage RHS
correctly across packet replacement. Invalid sources are rejected before time or
state advances. Six affected focused CTests pass; this iteration has not run a
new full suite.

This driver uses the same MFEM integrator classes selected by Theseus. It calls
`SourceSystem::AddStage` and `DeliverFluxPower`. It supplies prescribed Flux-format
packets rather than solving EM inside the time loop. It has no DG transport, fluid
boundary conditions, LTE feedback or main Simulation controller hookup. Those are
subsequent integration checks. The existing real-Flux solve-to-source tests are
included in the focused run and pass unchanged.

## What is tested and expected

Initial density is 2 kg/m³, momentum (6,-2) kg/(m² s), total energy 110 J/m³ and
internal energy 100 J/m³. The prescribed packets are:

| Time interval [s] | Electrical power [W/m³] | Axial force [N/m³] | Radial force [N/m³] |
|---|---|---|---|
| 0 to 0.25 | 20 | 2 | -1 |
| 0.25 to 0.75 | 7 | -3 | 4 |
| 0.75 to 1 | 0 | 1 | 2 |

The independent expected total energy is initial energy plus the piecewise time
integral of power. Momentum is initial momentum plus the corresponding force
integral. Density stays fixed. Internal energy is total minus momentum-squared
/(2*density). Final total is 118.5 J/m³, momentum (5.25,0.25) kg/(m² s), internal
111.59375 J/m³. Zero power in the final interval holds total energy constant while
force redistributes internal and kinetic energy.

Each method uses 1, 4 and 16 steps per interval. Steps end exactly at refresh times;
this test driver splits intervals explicitly. This does not implement a production
scheduler for arbitrary timestep requests crossing a refresh boundary.

| Check | Expected | Actual |
|---|---|---|
| Nodal density/momentum/total/internal histories | Absolute error <=1e-10 + 1e-10*abs(expected) | PASS; largest absolute component error 2.28e-13 |
| MPI weighted global conserved budgets | Same independent expectation on 1 and 2 ranks | PASS |
| Frozen packet across RK stages and intervening steps | No source change until next delivery | PASS |
| Caller packet mutated after delivery | Copied source stays unchanged | PASS |
| Source replacement | New packet replaces previous rates at refresh time | PASS |
| Upstream refresh failure after invalidation | Source not ready; attempted step throws, state/time unchanged | PASS |
| Malformed delivery following valid old packet | Delivery throws and invalidates; next step rejects stale rates | PASS |
| Successful retry | Fresh valid delivery permits stepping again | PASS |
| Source-stage times | First evaluation at step start; final evaluation does not pass interval end | PASS |

There are 528 recorded histories across both rank counts, 252 accepted steps and
48 deliberately rejected attempted steps per rank count. Expected exceptions are
asserted test behavior; they are not failing CTests. Maximum error divided by the
fixed allowance is 1.91e-5 (required <=1). No existing test or tolerance changed.

![Expected and actual timestep histories and error limits](assets/em-power-source/exchange-timestep.png)

Black lines are expected energy histories. Symbols show four actual integrators
with four steps per interval; they overlap. The momentum panel shows expected
lines and actual RK4 symbols. The error panel includes every method/step count on
one and two ranks, with the required maximum shown. Dotted lines mark refreshes.

## Focused run and reproduction

| CTest | Plain-language purpose | Actual |
|---|---|---|
| FluxExchangeTimestep_1Rank | Timestep evolution and exchange failure/recovery, one rank | PASS |
| FluxExchangeTimestep_2Rank | Same expectations and globally weighted budgets, two ranks | PASS |
| FluxPowerSourceTransfer_1Rank | Actual Flux solve/projection into source RHS | PASS |
| FluxPowerSourceTransfer_2Rank | Same physical calculation on two ranks | PASS |
| ElectromagneticPowerSource_CPU | Source layout, ownership, invalid inputs and parcel accounting | PASS |
| FluidSourceEnergy_CPU | Existing thermal heat plus force bookkeeping | PASS |

Configure the existing optional Flux harness (`THESEUS_TEST_FLUX_COUPLING=ON`)
against an installed Flux package, then:

```bash
cmake --build BUILD --parallel 2 --target flux_exchange_timestep_tests \
  flux_power_source_transfer_tests electromagnetic_power_source_tests fluid_source_energy_tests
ctest --test-dir BUILD --output-on-failure \
  -R '^(FluxExchangeTimestep_[12]Rank|FluxPowerSourceTransfer_[12]Rank|ElectromagneticPowerSource_CPU|FluidSourceEnergy_CPU)$'
```

The optional axisymmetric CPU catalog now registers 81 tests; six ran in this
iteration. Full-run results in `full-suite-035-results.md` apply to the preceding
commits. CPU execution is the scope of this timestep driver. Evidence, XML, raw
CSV, metrics, build/discovery logs and source snapshots are retained under
`ValidationRuns/flux-library/iteration-036/` in the project workspace.

Next: solve actual Flux on refresh in this controlled driver, transfer conductivity
and test failure handling at the real solve boundary. Then use LTE feedback and
connect the production DG/PX controller with explicit refresh-time step limits.
