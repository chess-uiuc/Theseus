# Actual EM refresh during source timesteps

**Actual Flux solves, conductivity/source transfer and RK4 energy/momentum
advancement pass on one and two ranks. All eleven focused checks pass.**
The largest relative fluid energy-gain error is 1.97e-13 and momentum-gain error
1.40e-12, against the same 1e-8 limit on both rank counts.

This controlled source-only driver calls the real Flux manufactured-load solver
at refresh times. It transfers prescribed conductivity into Flux through the
cached shared-mesh map, solves the EM field, projects power/force conservatively,
delivers owned source data and advances the real Theseus source-stage RHS with
MFEM RK4. It uses one map object per case, without rebuilding it between updates.

Conductivity changes are prescribed for this check. They are not yet calculated
from the evolving fluid state. There is no DG transport, LTE feedback or main
Simulation/PX controller hookup in this driver. Manufactured loads and boundary
fields provide an independent exact solution; this is not a ring-coil operating
simulation. The separate DG partition test and coil tests cover their own paths.

## Expected physical calculation

The cylinder radius is 0.02 m and length 0.05 m. Frequency is 450 kHz and
permeability is 4*pi*1e-7 H/m. With amplitude factor a, the exact peak phasors are

```
Er = a * 1000 * (r/R)   * (1 + z/L)
Ei = a * 1000 * (r/R)^3 * (2 - z/L)
```

The applied volume load is constructed from these fields and the chosen
conductivity. The same field formulas supply essential boundary values. For
s = sigma*(a*1000)^2, independent integrated expectations are

```
P  = 7*pi*s*R^2*L/8
Fz = pi*s*R^2/(2*omega)
Fr = -13*pi*s*R*L/(15*omega)
omega = 2*pi*frequency
```

| Time interval [microseconds] | Conductivity [S/m] | Amplitude factor | Expected power [W] |
|---|---|---|---|
| 0 to 61.03515625 | 100 | 1 | 5497.787143782 |
| 61.03515625 to 183.10546875 | 200 | 0.5 | 2748.893571891 |
| 183.10546875 to 244.140625 | 50 | 1.5 | 6185.010536755 |

The receiver has initial density 2 kg/m³, velocity (100,-2) m/s and internal-energy
density 1e6 J/m³. Its total-energy gain must equal the time integral of P, and its
axial/radial momentum gains must equal the corresponding force integrals. Lorentz
work changes the internal/kinetic split within that total input; it adds no extra
power. Nodal histories also match integration of the actual delivered rates.

## Exchange and timing expectations

The source becomes unusable before every attempted refresh. Conductivity transfer
invalidates old EM fields and projected source output while preserving the cached
geometry maps. A successful solve and projection publish a complete new source.
Between refreshes all RK stages use those owned rates. The conductivity callback
count must stay unchanged during stepping.

Requested steps are 1.5*2^-14 seconds divided by 1, 4 or 16. The driver clips them
at each refresh time. The largest request crosses a refresh boundary, so clipping
is exercised rather than merely assumed. No accepted step may cross a boundary;
each interval must end exactly at its scheduled time.

At the second refresh, conductivity is NaN on rank 0 alone. At the third, a load
sample is NaN on rank 0 alone. Each collective operation must reject on every rank.
The old electric field, projected output and fluid source must be unusable. An
attempted RK step must throw with state and time unchanged. Valid input is then
restored and the complete refresh retried successfully. Expected exceptions are
asserted behavior, not failing CTests. Numerical nonconvergence is not separately
forced in this driver; nonconverged reports are rejected by its refresh routine.

## Actual results

| Check | Requirement | Actual |
|---|---|---|
| Refreshed power vs closed RF formula | Relative error <=1e-8 | 1.91e-13 |
| Refreshed force vs closed RF formulas | Relative error <=1e-8 | Max 2.31e-13 |
| Fluid total-energy gain vs independent power integral | Relative error <=1e-8 | 1.97e-13 |
| Fluid momentum gains vs independent force integrals | Relative error <=1e-8 | Max 1.40e-12 |
| Internal plus kinetic gain vs independent power integral | Relative error <=1e-8 | 2.03e-13 |
| Nodal mass/momentum/energy/internal histories | Absolute 1e-10 + relative 1e-10 | PASS |
| Mapped uniform conductivity | Exact prescribed value | PASS |
| Fixed map geometry, frozen coefficient calls, clipped steps | Remain unchanged/bounded as described above | PASS |
| One-rank invalid material/load, stale-data rejection and retry | Collective rejection; no state/time advance; valid recovery | PASS |

There are 120 history records and 18 successful refresh records across the two
rank counts and three requested-step sizes. The two injected failures are checked
for each step-size case on each rank-count run. Both rank counts use identical
expectations/tolerances. This global EM solve is assessed numerically; bitwise DG
partition independence is tested separately with identical prescribed sources.

![Expected and actual EM refresh, fluid energy/momentum and error limits](assets/em-power-source/flux-refresh-timestep.png)

The power panel shows the independent expected steps and actual refreshed Flux
power. The energy and momentum panels show independent time integrals and actual
fluid changes. The error panel includes all requested-step sizes and both rank
counts; every point must stay below the same dashed limit of 1. The dotted vertical
lines mark source refresh times. Curves/symbols overlap where agreement is close.

## Tests and reproduction

The focused run passed all eleven CTests:

| CTest | Plain-language purpose | Actual |
|---|---|---|
| FluxRefreshTimestep_1Rank / _2Rank | Actual EM refresh, source integration and collective failure/retry | PASS |
| FluxExchangeTimestep_1Rank / _2Rank | Existing prescribed-packet timestep and ownership checks | PASS |
| FluxPowerSourceTransfer_1Rank / _2Rank | Existing actual-Flux-to-source RHS checks | PASS |
| FluxConductivityTransfer_1Rank / _2Rank | Existing LTE conductivity transfer and returned source checks | PASS |
| FluxConductivityTransferReaderTests | Reject malformed result records | PASS |
| FluxConductivityTransferPartitionAgreement | Conductivity/source results agree across rank counts | PASS |
| ElectromagneticPowerSource_CPU | Existing source layout, ownership, invalid inputs and energy accounting | PASS |

Configure the optional harness with `THESEUS_TEST_FLUX_COUPLING=ON` against the
installed Flux library, then build the relevant targets and run:

```bash
cmake --build BUILD --parallel 2 --target flux_refresh_timestep_tests \
  flux_exchange_timestep_tests flux_power_source_transfer_tests \
  flux_conductivity_transfer_tests electromagnetic_power_source_tests
ctest --test-dir BUILD --output-on-failure \
  -R '^(FluxRefreshTimestep_[12]Rank|FluxExchangeTimestep_[12]Rank|FluxPowerSourceTransfer_[12]Rank|FluxConductivityTransfer.*|ElectromagneticPowerSource_CPU)$'
```

The optional axisymmetric CPU catalog contains 83 checks; eleven ran and 72 were
not run in this focused iteration. No full suite ran for the new tests. CUDA was
not executed. Prior checks and tolerances are unchanged.

The first new run failed because the test driver called map `Invalidate()` before
conductivity transfer. That method discards the geometry mapping. The transfer
correctly rejected the missing map. The driver now retains the maps, invalidates
the fluid source explicitly, and lets conductivity transfer invalidate the old
EM fields/output. Assertions were retained, including all failure/retry checks;
the corrected driver passes. Original failure XML/logs remain in
`ValidationRuns/flux-library/iteration-038/` alongside final results, raw CSV,
metrics, build/discovery logs and frozen source evidence.

Next is conductivity feedback from the evolving LTE fluid state, followed by the
production DG/PX controller. The source-only manufactured driver establishes the
exchange mechanics without predicting a PX operating point.
