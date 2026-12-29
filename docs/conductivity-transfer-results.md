# Theseus conductivity transfer to Flux

**Transfer works in the standalone harness: all 21 affected focused checks pass**
(9 Theseus checks and 12 Flux checks). Theseus evaluates LTE electrical conductivity
from its fluid state. Flux receives scalar values through cached shared-cell maps,
copies its material field, solves the EM problem and returns heating and forces.
The full suites remain deferred. The Theseus timestep and fluid RHS are unchanged.

## Interface and ownership

Create the existing `flux::SharedMeshSourceProjection` with an EM parent mesh and
its actual fluid domain submesh. Its reverse index/corner maps are built once.
Supply a Theseus-owned scalar MFEM coefficient on the fluid mesh:

```cpp
// In the Theseus coefficient's Eval(fluid_transformation, fluid_point):
// 1. Evaluate the conservative fluid field at this local element/reference point.
// 2. Wrap the resulting rho, rho*v_z, rho*v_r, rho*E in PointStateView.
// 3. EvaluateProperties with request.electrical_conductivity=true; return sigma [S/m].
cache.TransferConductivity(solver, fluid_sigma, exterior_sigma);
// Flux now owns copied material samples; neither callback nor fluid state is retained.
```

Transfer is collective. Sampling is local: no physical point search or field
redistribution. Shared ownership and the existing parent/vertex maps identify each
fluid trace. The caller chooses `exterior_sigma` explicitly for unselected parent
cells. The solver's production discontinuous Q1 material keeps distinct traces;
there is no cross-interface average or intermediate fluid sigma projection.
Construction/validity checks and EM solving still use MPI.

The parent/submesh, fluid FE space, field and table owners must remain alive while
their views are used. Meshes remain unchanged during transfer. Changed geometry
requires rebuild; new/repartitioned meshes need new objects. Every transfer marks
current solver material/solution and projected sources unavailable first. A failure
therefore rejects current getters. Recover with a successful transfer, solve and
source update. Previously copied snapshots remain historical values.

## Expectations and measured results

| What is tested | Expected | Largest measured result | Outcome |
|---|---|---|---|
| Flux material nodes vs state-derived analytic sigma | Absolute 1e-10 S/m + relative 1e-10 | 1.15e-14 S/m; fraction of allowance 2.25e-05 | PASS |
| Interface traces | Preserve 4 S/m jump at z=0.5 | Both values retained | PASS |
| Changed fluid state | Temperature rises 30 K; sigma rises 3 S/m; density/velocity also change | Expected samples and budgets | PASS |
| Zero-property fixture | Exactly zero fluid sigma and delivered heat/forces | Exactly zero | PASS |
| Manufactured E | Absolute 1e-10 V/m + relative 1e-8 | Error/allowance 0.00892, limit 1 | PASS |
| Point heat/force | Absolute 1e-10 SI + relative 1e-8 | Error/allowance 0.0433, limit 1 | PASS |
| Global fluid watts/forces vs closed integrals | Relative error <=1e-8 | 4.89e-11 | PASS |
| Each delivered cell vs Flux integral | Absolute 1e-12 SI + relative 1e-8 | Error/allowance 4.08e-08, limit 1 | PASS |
| MPI material nodes, all updates | Absolute 1e-10 S/m + relative 1e-8 | Difference 0 S/m | PASS |
| MPI global delivered sources | Absolute 1e-10 SI + relative 1e-8 | Error/allowance 0.00519, limit 1 | PASS |
| Callback lifetime | No calls after transfer returns, even with invalidated caller state | Solve/source recovery use copied material | PASS |
| Bad fluid state, stale geometry, wrong solver | Collective rejection; no current material/solution/sources; recovery | All cases pass | PASS |
| Installed Flux consumer | Compile and run reverse transfer with public API | PASS | PASS |

Both original LTE and Helmholtz gas models are used with known manufactured
property tables. For updates 0/1, sigma=0.1*T-10, and
`T=120+20*z+30*r+40*(right fluid region)+30*update` K.
Density changes 1→1.2 kg/m³ and axial velocity 7→11 m/s; radial velocity is -3 m/s.
The conservative field includes kinetic energy. The second update therefore tests
actual state-to-temperature/property evaluation, not just replacing a sigma array.
Update 2 deliberately replaces the manufactured conductivity plane by zero while
retaining a valid fluid state; it tests exact zero without a conductivity floor.
These are transfer fixtures, not proposed physical gas models or table settings.

![Actual stored Flux conductivity and independent expectations](assets/conductivity-transfer/conductivity-transfer-values.png)

Lines in the left panel are exact physical conductivity traces; circles are actual
stored Flux material values. Both traces remain at the interface. The right panel
compares every material sample from both table types/geometries/updates with its
analytical value; points should lie on the dashed identity line.

The parent covers a unit(z,r) square. Fluid occupies 0.25<z<0.75 and0<r<0.5,
with two material tags split at z=0.5. Exterior sigma remains0.25 S/m. The field is
`E_real=r*(1+z)`, `E_imag=r^3*(2-z)`, with omega=mu=1. A matching prescribed EM
load uses independent analytic sigma. This makes the exact E unchanged as fluid
conductivity changes, while heating and forces change. Incorrect/stale operator
material would fail the E/source checks, despite the manufactured load changing.

The physical RF-averaged sources are
`Q=sigma/2 * [r^2*(1+z)^2+r^6*(2-z)^2]`,
`f_z=1.5*sigma*r^4`, `f_r=-sigma*r^3*(1+z)*(2-z)`.
Their global expectations come from closed polynomial integrals with 2*pi*r volume
measure in each region, independently of Flux source quadrature. Both meshes have
the same physical fluid domain. One mesh has skew/stretch plus rotated element
corner orders; both balanced ownership and a rank with no fluid cells are tested.

![Actual delivered watts and forces versus exact totals](assets/conductivity-transfer/conductivity-transfer-budgets.png)

Bars are actual DG-weighted delivered values after a real EM solve; black crosses
are closed-form expectations. Shown: Helmholtz, skewed/rotated cells, empty-fluid-rank
partition, one/two ranks. Only fluid-region sources are included; exterior absorption
is not included. The final update has exactly zero delivered sources.

![Global and local error limits versus measured errors](assets/conductivity-transfer/conductivity-transfer-errors.png)

Left: worst source-integral errors across table, geometry, ownership and MPI cases.
The unchanged nonzero-total limit is 1e-8. Zero-source totals are checked exactly
and shown at zero. Right: each local error is divided by its own stated allowance;
all bars must be below 1. No errors are clipped to an artificial plotting floor.

## Focused inventory and current state

### Theseus optional harness/property build

| CTest name | Expected | Actual |
|---|---|---|
| `GasPropertyTests_standard` | PASS | PASS |
| `GasPropertyTests_sutherland` | PASS | PASS |
| `ElectricalConductivity_standard_CPU` | PASS | PASS |
| `ElectricalConductivity_sutherland_CPU` | PASS | PASS |
| `ElectricalConductivity_PLATO` | PASS | PASS |
| `FluxConductivityTransfer_1Rank` | PASS | PASS |
| `FluxConductivityTransfer_2Rank` | PASS | PASS |
| `FluxConductivityTransferReaderTests` | PASS | PASS |
| `FluxConductivityTransferPartitionAgreement` | PASS | PASS |

### Flux package

| CTest name | Expected | Actual |
|---|---|---|
| `FluxSourceProjection_1Rank` | PASS | PASS |
| `FluxSharedDG_1Rank` | PASS | PASS |
| `FluxSourceDelivery_1Rank` | PASS | PASS |
| `FluxVolumeSources_1Rank` | PASS | PASS |
| `FluxSourceProjection_2Rank` | PASS | PASS |
| `FluxSharedDG_2Rank` | PASS | PASS |
| `FluxSourceDelivery_2Rank` | PASS | PASS |
| `FluxVolumeSources_2Rank` | PASS | PASS |
| `FluxInstalledConsumer` | PASS | PASS |
| `FluxVolumeSourcesPartitionAgreement` | PASS | PASS |
| `FluxSourceDeliveryPartitionAgreement` | PASS | PASS |
| `FluxSharedDGPartitionAgreement` | PASS | PASS |

With `THESEUS_TEST_FLUX_COUPLING=ON`, this PLATO-enabled CPU Theseus build registers
75 CTests, of which 9 ran and 66 are NOT RUN. The Flux build registers 66, of which 12
ran and 54 are NOT RUN. These counts are not a complete central-suite result; the
central suite includes other configurations and integrated simulations. The four
optional transfer checks are discovered through CTest for configured builds, with
no duplicate recipe. [All observations and measured data](conductivity-transfer-results.json).

An earlier comparison failed after two diagnostic columns were added to CSV rows
without updating the header. The reader consequently interpreted the wrong columns
as watts/forces. The writer header is fixed; reader regression tests now reject
row/header count mismatches, nonfinite/incomplete data and duplicate/empty cases.
The failed result and malformed CSVs are retained. The final run passes all checks
with unchanged numerical expectations and tolerances. No known failing focused test
is hidden; tests not run remain untested.

## Reproduce the optional harness

Build/install Flux against the same MFEM/MPI installation used by Theseus. Configure
Theseus with its normal dependency prefix and the explicit installed Flux config:

```bash
cmake -S FLUX_SOURCE -B FLUX_BUILD -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_COMPILER=/path/to/mpicxx -DCMAKE_PREFIX_PATH=/path/to/dependencies
cmake --build FLUX_BUILD --target flux_axisymmetric_driver --parallel 4
cmake --install FLUX_BUILD --prefix /absolute/path/to/flux-install
cmake -S THESEUS_SOURCE -B THESEUS_BUILD -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_COMPILER=/path/to/mpicxx -DCMAKE_PREFIX_PATH=/path/to/dependencies \
  -DFlux_DIR=/absolute/path/to/flux-install/lib/cmake/Flux \
  -DTHESEUS_WITH_PLATO=ON -DAXISYMMETRIC=ON -DSUTHERLAND=ON \
  -DSUBCELL_FV_BLENDING=ON -DENABLE_CUDA=OFF -DTHESEUS_TEST_FLUX_COUPLING=ON \
  -DPython3_EXECUTABLE=/path/to/python
cmake --build THESEUS_BUILD --target flux_conductivity_transfer_tests --parallel 4
ctest --test-dir THESEUS_BUILD -R '^FluxConductivityTransfer' --output-on-failure
```

Configure `MPIEXEC_EXECUTABLE`/`MPIEXEC_PREFLAGS` for the platform, as for other MPI
CTest checks. Default `THESEUS_TEST_FLUX_COUPLING=OFF` keeps normal Theseus builds
independent of Flux. The test executable uses Theseus gas/state headers and the
installed Flux library; it does not launch a Theseus flow simulation.

This is a CPU reference path using host MFEM coefficients. It does not transfer
fluid state or tables into Flux, add timestep scheduling, apply sources to the fluid
RHS, or establish moving-fluid energy conservation. The production Q1 material
still approximates nonlinear physical conductivity between samples; resolution
studies are needed for real LTE tables. Shared meshes avoid distributed point
location/field redistribution, not EM solver MPI. Geometry is checked once per
transfer; cached reference transforms are constant work per sample. No performance
or GPU-transfer claim is made; existing device-ready LTE lookup ownership is unchanged.
