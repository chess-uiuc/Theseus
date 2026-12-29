# LTE electrical conductivity: tests and results

**Electrical conductivity is now stored in both LTE table formats and available
through the gas-property API. All 21 affected focused CPU tests pass.** The full
suite has not run. This adds property access; it does not yet connect Theseus to Flux.

The table builders retain PLATO's electrical conductivity, sigma, in S/m. The
original LTE table has 10 property planes and Helmholtz has 7. Sigma is appended;
existing property indices are unchanged. Allocation, MPI broadcast counts and
fixture dimensions follow the layout. [API and ownership](gas-properties.md).

## What is tested

| Check | Expected | Measured result |
|---|---|---|
| Stored PLATO sigma at table nodes | Direct transport value, absolute 1e-10 S/m + relative 1e-10 | Largest difference 0 S/m; PASS |
| Analytical sigma interpolation and conservative-state lookup | absolute 1e-10 S/m + relative 1e-10 | Largest absolute error 8.88e-16 S/m; PASS |
| Same analytical values through host batch/direct and MFEM kernel | Same independent formula at every state | Largest fraction of allowance 1.45e-06, limit 1; PASS |
| Sutherland viscosity enabled/disabled | Electrical conductivity stays tabulated | Both builds agree with analytical values; PASS |
| Plane replaced by zero | Exactly zero host/direct/kernel output after refresh | PASS; no floor or stale previous values |
| Electrical-only request; unrequested fields | Request evaluated; other fields remain zero | PASS |
| Missing property/grid, outside-table density, CPG request | Throw invalid_argument | PASS |
| LTE combined requests | One temperature recovery including electrical conductivity | PASS |
| Existing EOS, transport, boundary and visualization checks | Original numerical assertions/tolerances | PASS |

For analytical tests, fill the plane with
`sigma(rho,T)=1+2*rho+0.03*T+0.01*rho*T`.
Bilinear interpolation must reproduce this function. Use 25 states per EOS in each
viscosity build: nodes, endpoints, cell faces and interiors. Conservative states
include velocity (7,-3), so retrieving temperature must remove kinetic energy from
total energy. This checks property access from the actual fluid-state layout.

![Expected versus returned analytical conductivity](assets/electrical-conductivity/electrical-analytic.png)

Left: actual host API values lie on the identity line. Right: actual MFEM CPU
kernel errors lie below the allowed error. The vertical scale is linear around
zero and logarithmic above 1e-15 S/m, so exact-zero errors are visible at zero.
This is CPU execution of device-callable code, not CUDA evidence.

The PLATO test uses both AIR5 and AIR11 at density 0.001,0.00316227766,0.01 kg/m³
and temperature 300,7650,15000 K. Independently recompute composition, number density
and transport at each of the nine nodes per mixture; compare both stored planes.
AIR5's neutral mixture gives zero electrical conductivity. AIR11 includes charged
species and gives nonzero high-temperature values. These coarse grids are test
fixtures, not recommended production table resolutions.

![Stored planes versus direct PLATO node evaluations](assets/electrical-conductivity/electrical-plato.png)

Circles show stored original-LTE values; plus signs show stored Helmholtz values.
Dashed lines join direct PLATO node values as visual guides. The markers should
coincide with those values. This verifies storage and lookup plumbing. It does
not measure off-node interpolation error for the nonlinear physical transport law,
validate PLATO against experiments, or establish a coupled EM solution.

## Current focused test inventory

All entries below are expected to PASS. Current results use the same final source.

| CTest name | Actual |
|---|---|
| `LocalCharacteristic_CPU` | PASS |
| `RiemannTestingSuite` | PASS |
| `PhysicalStateConversionTests` | PASS |
| `PhysicalStatePLATOTests` | PASS |
| `GasPropertyTests_standard` | PASS |
| `GasPropertyTests_sutherland` | PASS |
| `VisualizationFieldsTests` | PASS |
| `ViscousVolumeTests` | PASS |
| `ViscousInvariantTests` | PASS |
| `NormalViscousFaces_standard_CPU` | PASS |
| `NormalViscousFaces_sutherland_CPU` | PASS |
| `HelmholtzInterpolation_CPU` | PASS |
| `HelmholtzEOS_CPU` | PASS |
| `HelmholtzGas_standard_CPU` | PASS |
| `HelmholtzGas_sutherland_CPU` | PASS |
| `HelmholtzGas_AIR5` | PASS |
| `LTEECFlux_standard_CPU` | PASS |
| `LTEECFlux_sutherland_CPU` | PASS |
| `ElectricalConductivity_standard_CPU` | PASS |
| `ElectricalConductivity_sutherland_CPU` | PASS |
| `ElectricalConductivity_PLATO` | PASS |

The PLATO-enabled CPU configuration registers 71 CTest entries; 50 others are NOT
RUN here. The central runner discovers these unit checks through CTest, with no
duplicate recipe. The complete central suite, including other configurations and
integrated simulations, is deferred. [Machine-readable measurements and all 71
observed/expected entries](electrical-conductivity-results.json).

An earlier focused regression run passed 20 tests and failed `HelmholtzEOS_CPU`.
A fixture still allocated 24 entries for six planes after the schema grew to seven.
The dimension validator correctly rejected it. Its allocation now uses the layout
count (28 entries for that 2x2 fixture). All EOS assertions and tolerances were kept;
the final21-test run passes. The initial failure is retained in the run evidence.
There are no failing focused tests in the final run. Tests not run remain untested.

## Reproduce the focused checks

Use the matching MPI/MFEM/PLATO installation and Python environment described in
[build instructions](build-install.md). Configure CPU Debug with
`THESEUS_WITH_PLATO=ON`, `AXISYMMETRIC=ON`, `SUTHERLAND=ON`,
`SUBCELL_FV_BLENDING=ON`, `ENABLE_CUDA=OFF`. The test targets separately compile
both viscosity choices regardless of the main solver's choice.

```bash
cmake --build BUILD --parallel 4 --target \
  electrical_conductivity_tests_standard electrical_conductivity_tests_sutherland \
  gas_property_tests_standard gas_property_tests_sutherland \
  helmholtz_gas_tests_standard helmholtz_gas_tests_sutherland \
  helmholtz_eos_tests helmholtz_interpolation_tests physical_state_tests \
  table_lookup_tests local_characteristic_tests normal_viscous_face_tests_standard \
  normal_viscous_face_tests_sutherland viscous_volume_tests viscous_invariant_probe \
  rflux_tests lteec_flux_tests_standard lteec_flux_tests_sutherland visualization_fields_tests theseus
ctest --test-dir BUILD --output-on-failure \
  -R '^(ElectricalConductivity_.*|GasPropertyTests_.*|HelmholtzGas_.*|HelmholtzEOS_CPU|HelmholtzInterpolation_CPU|PhysicalStateConversionTests|PhysicalStatePLATOTests|LocalCharacteristic_CPU|NormalViscousFaces_.*_CPU|ViscousVolumeTests|ViscousInvariantTests|RiemannTestingSuite|LTEECFlux_.*_CPU|VisualizationFieldsTests)$'
```

CUDA compilation/runtime testing is pending. In a compatible CUDA/MFEM build with
`ENABLE_CUDA=ON` and the correct site architecture, build
`electrical_conductivity_tests_standard` and `electrical_conductivity_tests_sutherland`,
then run:

```bash
ctest --test-dir GPU_BUILD -R '^ElectricalConductivity_.*_CUDA$' --output-on-failure
```

Those checks run the same concrete gas lookup with MFEM device views. Owner table
storage must outlive kernels; property/table construction stays on the host. No
host virtual gas object is captured. Adding one plane increases forward-table
storage by 11.1% for original LTE and 16.7% for Helmholtz; inverse tables are unchanged.
No additional transport-model call is needed to build sigma, because PLATO already
returns it. No timestep/source kernel was changed and no performance claim is made.
