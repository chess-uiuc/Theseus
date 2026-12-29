# Electromagnetic power source and delivery

**The initial source adapter adds Flux electrical power directly to total energy
and force to momentum. Seven focused checks pass.** The owned source, snapshot
bridge and source-stage RHS delivery are implemented. The Theseus timestep controller
still does not schedule or call Flux. The subsequent full CPU suites passed; see
[full-suite results](full-suite-035-results.md).

## Electrical power is a different input from thermal heat

The current stationary Flux law is `J=sigma*E`. Its reported stationary Joule-heating
value also equals lab-frame electrical deposition P. The new source contract is
`mass rate=0`, `momentum rate=f`, `total-energy rate=P`.
It does not add `velocity dot f` again. The implied internal-energy rate is
`P-velocity dot f`, because momentum changes kinetic energy within that total budget.
This is net internal-energy input in the stationary approximation, not a newly
computed moving-frame resistive heat. The current law remains stationary.

The existing thermal-source contract is unchanged: independently prescribed
thermal Q plus force correctly supplies `Q+velocity dot f` to total energy.
Its committed tests still pass. Do not use that thermal-Q contract with P as its
heat input or register the same EM force a second time. The Flux package
guide `moving-fluid-power.md` records the controlled audit showing why adding work
beyond the same electrical deposit would add unbudgeted energy.

## Source API and cache lifetime

`Sources::ElectromagneticPowerSource` implements the existing `Sources::Source`
interface. Initialize it with the source-stage `MeshView`, then update a complete
owned rate vector. Rates use element/component/node layout:
`(element*3+component)*dofs+node`; components are P [W/m³], axial force and radial
force [N/m³]. They are physical rates without quadrature/Jacobian/radius weights.
Only axial/radial momentum and total energy are changed; mass and passive scalars
are untouched. Standard element-attribute markers are respected.

Update is a local host operation that invalidates readiness first, checks exact
size and finite values, copies all data and binds an MFEM device view. Failed
updates expose no ready source; valid updates recover it. Reinitialization also
requires fresh data. Empty local meshes/packets are supported. Values are signed;
there is no clipping, conductivity floor or internal-heating clamp. The rate owner
outlives kernels; the source is noncopyable to preserve pointer ownership.

`Add` uses only cached fixed metadata and device-ready rate/RHS pointers. It
allocates nothing and reads no fluid state or gas model. Null nonempty RHS buffers
and invalid equation layouts are rejected before launching a kernel. Metadata
arrays supplied by MeshView remain application-owned and must outlive the source.

The optional `Coupling::DeliverFluxPower` bridge takes a value-owned Flux snapshot,
checks its uniform GLL order, full owned-cell coverage, unique valid fluid IDs and
matrix shape, then packs/copies rates. Cell traversal order can differ. Snapshot
geometry weights are deliberately not part of the point-rate copy. This bridge
includes Flux headers; the core source has no Flux dependency.

```cpp
auto owned = std::make_unique<Sources::ElectromagneticPowerSource>();
auto *em_source = owned.get();
source_system.Add(std::move(owned));
source_system.Initialize(source_mesh);
// Before attempting an EM refresh, invalidate so failed upstream work cannot
// accidentally leave old rates active. The future controller owns that policy.
em_source->Invalidate();
// ... successful material update, Flux solve and conservative projection ...
Coupling::DeliverFluxPower(*em_source, source_cache.Snapshot());
// Existing SourceSystem::AddStage applies cached P and f at fluid RK stages.
```

No JSON source/controller hookup or EM-update scheduling has been added yet.
Between successful refreshes the copied rates are intentionally frozen; changes
to the caller's snapshot do not alter them. The controller must stop/retry after a
failed EM refresh, not silently apply an old source. Source invalidation exists;
that controller is the next integration task.

## Measured results

| Check | Expected | Actual |
|---|---|---|
| Real Flux solve → projection → owned source → stage RHS | Exactly copied point rates, no added work/weights | PASS on one/two ranks |
| Integrated total-energy rate vs closed RF deposition | Relative error <=1e-8 | 1.86e-13 |
| Integrated force vs closed RF force | Relative error <=1e-8 | 2.21e-13 |
| Internal plus mechanical partition vs P | Relative error <=1e-8 | 8.27e-16 |
| Parcel total energy | Initial total +P*t, independent of current velocity | PASS |
| Parcel momentum/internal/kinetic histories | Absolute 1e-10 + relative 1e-10 | Max energy-density error 7.11e-14 J/m³ |
| History error/allowance | <=1 | 7.2e-06 across 1056 records |
| Packet ownership/layout/updates | Copies, no alias; zero/signed values; correct components; masks | PASS |
| Invalid/missing data, shape/IDs/order, null RHS/layout | Reject before kernel; successful recovery | PASS |
| Empty local packet | Ready empty source; no kernel or RHS access | PASS |
| Existing prescribed-heat plus force tests | Original expectations/tolerances | PASS |

The real-Flux case is a manufactured cylinder R=0.02 m, L=0.05 m, sigma=100 S/m,
frequency 450 kHz. Exact electrical deposition is 5497.787143782 W. At +100 m/s axial
velocity the force contributes +2.222222 W of kinetic-energy rate; internal input
is therefore 5495.564922 W and total stays 5497.787144 W. Opposed velocity reverses
mechanical work. This is not a prediction of PX conditions or validation of the
stationary approximation at arbitrary velocity.

![Actual RF source delivery and unchanged total power](assets/em-power-source/em-power-delivery.png)

Left: integrated actual source-stage energy versus the independent closed EM power.
Right: equal and opposite changes in mechanical/internal rates, inside the same
power budget. The source never adds extra power as velocity changes.

The source-only parcel driver uses the real new source kernel with constant
P=20 W/m³ and f=(2,-1) N/m³. It tests densities 0.5/1.3/2, initial axial velocities
-4/0/4/10 m/s and 1/3/16/64 RK4 steps. Initial radial velocity is -1 m/s. Independent
expectations are `p=p0+f*t`, `total=total0+P*t`, `internal=total-|p|^2/(2*rho)`.
This is a test-only RK4 parcel, not the production flow integrator.

![Actual parcel histories versus independent expectations](assets/em-power-source/em-power-parcel.png)

Lines are exact and circles are actual kernel/RK4 histories. All total-energy curves
coincide because P is fixed. Internal energy responds to force work. The high-work
prescribed-rate case checks that the net internal remainder is not clamped; it is
not claimed to represent a valid stationary-EM physical regime.

## Focused tests and observations

| CTest | Expected | Actual |
|---|---|---|
| `SourceTerms_CPU` | PASS | PASS |
| `SourceTerms_MPI_CPU` | PASS | PASS |
| `SourceKernelLanguageTests` | PASS | PASS |
| `FluidSourceEnergy_CPU` | PASS | PASS |
| `ElectromagneticPowerSource_CPU` | PASS | PASS |
| `FluxPowerSourceTransfer_1Rank` | PASS | PASS |
| `FluxPowerSourceTransfer_2Rank` | PASS | PASS |

This PLATO-enabled CPU build with the optional Flux harness registers 79 CTests.
Seven ran; 72 are NOT RUN. Without that optional harness the default catalog is 73.
The subsequent complete central CPU suite passed; see the full-suite results below. [Machine-readable results](em-power-source-results.json).
The normal build has no new main-executable Flux dependency.

The first source unit run crashed when testing a null nonempty RHS buffer. The
new source lacked the expected guard. Explicit null-RHS and distinct/in-range
conservative-index validation now reject those inputs before a kernel runs.
The failing rejection tests remain unchanged; the final focused run passes.
Initial failed XML/log is retained. No prior numerical test was weakened.

```bash
cmake --build BUILD --parallel 4 --target electromagnetic_power_source_tests \
  flux_power_source_transfer_tests fluid_source_energy_tests source_terms_tests
ctest --test-dir BUILD --output-on-failure \
  -R '^(ElectromagneticPowerSource_CPU|FluxPowerSourceTransfer_[12]Rank|FluidSourceEnergy_CPU|SourceTerms_CPU|SourceTerms_MPI_CPU|SourceKernelLanguageTests)$'
```

Use the existing optional Flux harness configuration/installed-library recipe.
A compatible CUDA/MFEM build registers `ElectromagneticPowerSource_CUDA`; build
`electromagnetic_power_source_tests` with `ENABLE_CUDA=ON` and run:

```bash
ctest --test-dir GPU_BUILD -R '^ElectromagneticPowerSource_CUDA$' --output-on-failure
```

CPU was executed; CUDA remains pending. Owners/updates stay on host and use MFEM
Read-bound rate storage; the kernel captures no host source object, gas model or
table. Real Flux delivery is currently CPU. No GPU-transfer or performance claim.

## Completed full CPU run

[Full-suite results](full-suite-035-results.md): Theseus 82 standard and 74 axisymmetric CTests, all central runner steps, Flux 66 tests, and six optional coupling checks passed. Source correspondence was checked. No test or tolerance was weakened.

The next source-only integration stage is now covered by
[timestep and exchange results](exchange-timestep-results.md), including actual
MFEM integrator histories. The main Simulation controller hookup is still future work.
