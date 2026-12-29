# Theseus Testing

**Focused HPC CPU/GPU coupling: PASS.** DeltaAI job 3885392 passes seven kernel
tests, CPU/CUDA source and state comparisons, energy checks and exact restart.
See [results and plots](flux-worker-hpc-results.md), including the main.cpp build
difference and the scope of these short controlled-mesh tests.

**Current coupling receiver results:** the actual DG receiver passes on one/two
ranks with LTE-compatible LLF/LFR. The earlier Pirozzoli/Roe setup was not a valid
general LTE baseline; its failure and unresolved attribution are preserved in
[the receiver report](dg-receiver-results.md) and [investigation record](detected-defects.md).

Testing in Theseus includes several levels / tiers of tests that are intended to
demonstrate that components are implemented as intended, working, and qualified
for the work that we intend to do with it.

In short, Theseus full system CFD is verified with extensive MMS testing. This
testing ensures that Theseus solves the Euler and CNS equations at the correct
order using the intended implementation.  Both the Cartesian and axisymmetric
solvers are verified working through automated CI tests which run daily, and
upon any change to the code.

## Dependency installation checks

| Test | What it checks | Expected result |
| --- | --- | --- |
| `DependencyInstallTests` | Package selection with existing flags and `--only`; Flux-only prepare/build; selected compilers and dependency prefix; offline prepared builds; missing repository/source and invalid selections | Valid selections succeed without fetching/building disabled packages; invalid or missing inputs fail |
| `FluxPackageDiscoveryTests` (Flux-enabled builds) | Actual Theseus configuration with Flux disabled or required-but-unavailable, and an independent ordinary-C++ program linked to installed `Flux::Axisymmetric` | Optional build configures without Flux; enabled build fails without Flux; installed consumer builds and runs |

The installer helper uses local tool stand-ins to inspect package selection and
arguments. The discovery test uses actual CMake, compilers and the installed
library. [Current install results](flux-install-results.md) distinguish those
checks from the real local-Git install trial and CUDA coverage.

### Limitations

Currently, MMS testing is limited to periodic domains, and CPG gas. We have
testing coverage for boundaries and LTE; but no proper MMS tests for those
configurations currently.

The full testing suite combines unit/helper tests, integrated tests, and full
system simulation tests including smoke runs and numerical regression comparisons.
[Running tests](test-runner.md) explains how to execute the tests locally or on an
HPC system. [Adding tests](adding-tests.md), and explains test registrations,
and checker structure.

Much of the testing suite is automated - and runs in *github* CI.
Quick and Nightly CI use Cartesian and axisymmetric CPU builds. CTest runs the
unit/helper tests. The central runner executes the integrated checks below and
records their results individually. Full system tests typically use running
"Recipes", which are explained below.

Some tests simply exercise examples to demonstrate how to run the code, and that the
example works.   The viscous sphere test, for example, exercises the axisymmetric CNS
body-flow execution path. It is not (yet) a quantitative validation of wake separation
distance (although such is evaluated). Such long-running tests often require steady-state
and mesh-convergence studies, and automated separation-point extraction - which are
not part of the automated testing suite.

Typically, once long-running tests have been conducted and pass, they are developed into
golden standard tests which ensure that the early evolution of those cases do not change
appreciably (to fixed tolerance) through code changes.

## Testing a pre-built / prepared build

Often, a developer would like to just test their current build to ensure that nothing has
been broken by their developments, or that the build works on a given platform.  Theseus
testing runner supports that mode of testing, and will examine the build to understand what
tests should actually be run.

Developers can run the complete integrated suite against prepared Cartesian and axisymmetric builds
using the command in [Test runner](test-runner.md#integrated-tests-with-prepared-builds-hpc-or-workstation).
The integrated runner passes the selected MFEM device to all integrated simulations. For example, to test
a prepared GPU builds, the runner can be invoked with `--suite integrated --device cuda`.

# Test inventories

The remaining sections are a (dirty) laundry list of many of the unformentioned tests of
their various types and levels. The best way to understand what is tested for your given
build is to review the CI logs, and the output of your local testing runs.


## Integrated tests

The `axis-cns-mms` recipe exercises a separate [axis-inclusive CNS manufactured solution](axisymmetric-mms.md): P2/P3 on four meshes, cylindrical component norms, nonzero inviscid/viscous geometric terms, analytic axis limits and a finest half-timestep control. The optional `axis-mms-startup` recipe qualifies off-axis and axis-inclusive Euler/CNS setups; it supplies no Euler convergence claim.

The `mms-euler` recipe runs **Multidirectional 2D/3D Euler MMS convergence** in
MMS qualification selection of the Cartesian/full/integrated suites. P2 physical aggregate L2 orders must be 2.5–3.5
over three levels; final physical component L2 refinement orders use the same bounds.
Timestep halving changes fine L2 by less than 1%, source-off L2 exceeds forced L2
by at least five times.
CUDA selection requires the CUDA backend and same-binary CPU parity. Finite positive
states, independent initial fields and actual final times are checked. The recipe
retains measurements and exports PNG/PDF convergence plots. See
[manufactured Euler verification](mms-verification.md) for exact fields and commands.
`TrigonometricEuler_CPU` check independent finite-difference
forcing, periodicity, input/output guards and invalid configurations; CUDA builds
add matching CUDA entries. `TrigonometricEulerStudyTests` checks analysis contracts,
independent state bounds and saved-data plotting. `MMSErrorNormTests` verifies the
independent physical quadrature against known polynomial integrals and volume scaling.
Component L2 norms use 10-point quadrature and must agree with 8-point quadrature
to rtol=1e-6/atol=1e-12; their aggregate must match the solver norm to rtol=1e-3.
Unweighted nodal RMS, component L1 estimates and sampled maxima remain diagnostics.


| Summary name | Configuration and execution | Required result |
| --- | --- | --- |
| **Timestep and CFL** | Cartesian order-3 CNS cavity and CPG/AIR11 Euler/CNS prescribed boundaries, one and two MPI ranks | The initial variable timestep matches the independently calculated mapped advective-plus-viscous stability rate; serial and MPI timesteps agree. Constant and radial-profile exterior states test initial acoustic timestep control for a resting 300 K volume and boundary temperatures up to 10,000 K. CPG uses analytic sound speeds; AIR11 uses separate host EOS queries at the boundary sampling nodes, with the 101×201 chamber table. CNS cases additionally verify the maximum volume/boundary diffusivity with the adjacent mapped geometry. Legacy supersonic inflow remains covered. Fixed-DT reporting occurs at the configured check interval, and a final-time-shortened step reports a proportionally smaller actual CFL. |
| **Derived Visualization** | Cartesian CPG/LTE, one and two MPI ranks | Emitted thermodynamic, energy and transport fields match individual gas queries; both ParaView mesh modes, VisIt, selected fields, disabled output and restart are checked. |
| **Physical Initial States** | Cartesian CPG/LTE, one and two MPI ranks | Physical constant/profile initialization, thermodynamic pairs, rejection and conservative restart. |
| **Physical Boundary States** | Axisymmetric CPG/LTE CNS, one and two MPI ranks | Uniform-state preservation, heated radial inflow response, selected-EOS energy, primitive interpolation, legacy CPG parity and coordinated rejection. |
| **3D LTE TGV evolution and device parity** | Periodic compressible AIR11 CNS vortex, p=2, 64 hexahedra, one rank, 20 RK3 steps, fixed DT and fixed CFL=0.3 | Positive finite evolving density/pressure/temperature and finite velocity; initial/intermediate/final fields agree at matching physical times with rtol=atol=1e-10. CPU suite checks repeatability; CUDA selection runs CPU and CUDA from the same binary and requires the reported CUDA backend. CPU execution does not count as CUDA parity coverage. |
| **Explicit output schedules** | Cartesian CPG, two MPI ranks | Global time/cycle grids, independent overlapping triggers, exact time-event stepping, initial/completion writes, absent periodic frequencies, restart from off-grid and cycle-zero states, zero-step restart suppression and collective wallclock checkpoint writes. |
| **Cartesian Checkpoint Restart** | Cartesian vortex, two MPI ranks, two cycles; additional one-step periodic mesh cases | Explicit JSON, latest-complete and prescribed-cycle restarts match uninterrupted conservative state and final visualization byte for byte; the ParaView collection retains prior timesteps without duplicates; incomplete newer checkpoints are skipped; checkpoint metadata identifies Cartesian geometry. Unrefined periodic NC and conforming meshes complete, including NC refinement after distribution; checkpoint element counts match the prescribed refinement. |
| **Axisymmetric Checkpoint Restart** | Axisymmetric Euler uniform flow, two MPI ranks, two cycles | Explicit JSON, latest-complete and prescribed-cycle restarts produce byte-identical per-rank checkpoint state and ParaView output to an uninterrupted run; the collection retains prior timesteps without duplicates; incomplete newer checkpoints are skipped. Metadata must contain the required format, state, geometry, MPI, and discretization fields and identify axisymmetric geometry. |
| **Axisymmetric Uniform Flow** | Exact Euler and CNS uniform axial flow, one and two MPI ranks | Density and pressure remain at the exact values, conserved-integral changes remain negligible, and serial/MPI results agree. |
| **Axisymmetric Entropy-Wave Convergence** | Exact Euler entropy wave over three mesh levels | Cylindrical L2 errors decrease and both observed convergence rates are at least `1.7`. |
| **Axisymmetric Inviscid Sphere** | Mach 2 Euler sphere, one and two MPI ranks | Both runs complete with finite positive density and pressure, develop nonuniform density and pressure ranges, and agree in their final reported ranges within `1e-5` absolute tolerance. |
| **Axisymmetric Viscous Sphere** | Mach 0.3, `Re_D=100`, order-3 CNS sphere, one and two MPI ranks | The same positivity, body-flow-response, and serial/MPI agreement requirements as the inviscid sphere case. |

## Unit and helper tests

`MMSFreestream_constant_CPU` and `MMSFreestream_sutherland_CPU` run the
one-rank P2/P5 moving/zero-flow RHS profile on six periodic mesh families;
CUDA builds register corresponding device entries. Existing sustained
Cartesian/axisymmetric and MMS assertions remain in force.


CTest includes configuration, state layout, gas physics, flux, mesh, geometry,
checkpoint, table lookup, field evaluation and test-infrastructure checks.
`ProgressReportTests` checks complete-block delivery through the destination
stream's flush operation, fractional-second rates and zero-duration handling.
The **Explicit output schedules** integration check also verifies interval step
counts and rates with whole-run timing disabled, including a partial first report
interval after restart, and preservation of startup domain totals.
`OutputIntervalsTests` checks explicit optional output intervals, independent
trigger selection, deprecated-key normalization, migration/conflict errors,
cycle-zero restart selection and rejection of invalid interval values. `OutputScheduleTests`
checks global simulation-time and cycle alignment after restart, independent
step/time/wallclock triggers, duplicate suppression, completion-write eligibility,
small-time boundary comparisons and multiplication-based time targets.
`AxisymmetryConfigTests` checks the geometry/state contract;
`AxisymmetricGeometryTests` checks cylindrical measures and source terms, including
axis limits. `CanonicalFaceGeometryTests` checks bitwise agreement of conforming
tensor-face reference points and element Jacobians under coordinate reflection,
including restoration of the transformation integration point. `ViscousVolumeTests` compares cached-flux volume differentiation with
the element reference kernel for CPG and analytic LTE transport at orders 2, 4,
and 6 in 1D/2D/3D and axisymmetric geometry (including axis points). It accepts
`cuda` as a command-line device argument in CUDA builds. `NormalViscousFaces_standard_CPU` and `NormalViscousFaces_sutherland_CPU`
compare interior-face assembly against independent stress and heat-flux formulas
for CPG/LTE, dimensions 1–3, orders 1–3, point/face execution modes,
axisymmetric regularization, changing inputs and output-array bounds. They also
check moving adiabatic/isothermal walls, prescribed states and axis boundaries;
CPG face tests exercise LLF, HLL, Roe, Chandrashekar, Ranocha and Pirozzoli;
the analytic LTE fixture exercises LLF, HLL and Pirozzoli. CUDA builds
register corresponding `_CUDA` tests. `ViscousInvariantTests` exercises standalone
metadata and zero-mass-flux guard helpers; it does not install guards in solver
assembly. `LTETGVComparisonContractTests` checks rejection of CPU fallback,
missing frames and inconsistent or nonfinite comparison times.

Specialized physics
checks are described below.

Run the registered unit/helper tests with:

```sh
ctest --test-dir build --output-on-failure
ctest --test-dir build-axisymmetric --output-on-failure
```

## Direct CI smoke runs

These runs require successful completion and the configured NaN checks. They do
not compare against reference fields.

| Case | Fixed timestep | Maximum steps |
| --- | ---: | ---: |
| Euler Isentropic Vortex | `0.002` | 100 |
| CNS Lid-Driven Cavity | `0.0001` | 100 |
| LTE Euler Vortex | `1e-5` | 100 |

## Regression comparisons

The cyclic Isentropic Vortex regression compares the first and last datasets in
its ParaView collection for density, with `atol=5e-5` and `rtol=2e-6`.

The golden-data regressions compare all available point fields and mesh
topology at the specified output cycle:

| Case | Timestep | Output cycle | Absolute tolerance | Relative tolerance |
| --- | ---: | ---: | ---: | ---: |
| Isentropic Vortex | `0.001` | 500 | `1e-13` | `1e-13` |
| LTE Vortex | `1e-5` | 200 | `1e-10` | `1e-10` |
| Lid-Driven Cavity | `0.0001` | 4000 | `1e-12` | `1e-12` |
| Taylor-Green Vortex 2D | `0.0001` | 100 | `1e-13` | `1e-13` |
| Forward-Facing Step | `0.0001` | 100 | `3e-13` | `1e-13` |

The executable recipes in `tests/recipes/` are the source of truth for these
smoke and regression workflows; `tests/recipes/recipes.toml` registers them with
the central runner. Update this matrix whenever a case, step count, tolerance,
build configuration, or required assertion changes.

## PX chamber startup

The [PX chamber guide](px-chamber.md) describes the stationary CPG/LTE radial
profile, boundary conditions, meshes, and current modeling limitations.

| Test | What is run and checked |
| --- | --- |
| `RadialProfileTests` | Primitive interpolation, axis extension, signed velocity and CPG state conversion; selection of the supplied profile blocks; rejection of a missing flag, duplicate radii, negative temperature, and evaluation above radial coverage. |
| `prescribed_state_boundary_correction_uses_exterior_entropy` in `AxisymmetricGeometryTests` | The boundary correction is zero for matching entropy states and equals the expected difference for a known perturbation. |
| **LTE PX Chamber** | Coarse LTE chamber: quiescent 300 K wall preservation, then heated startup on one/two ranks for 20 steps of `1e-9 s`. Checks nine derived fields, Mach consistency and serial/MPI field statistics. |
| **CPG PX Chamber** | Generates the 864-quadrilateral coarse chamber mesh and runs 20 steps of size `1e-8 s` to `2e-7 s`: quiescent 300 K gas on one rank, then the supplied heated profile on one and two MPI ranks. |

The CPG chamber check reads the final written VTK fields. It checks positive,
finite density, pressure and reconstructed CPG temperature; quiescent-state
preservation; and a heated-case maximum temperature above 301 K. It compares
serial/MPI density, pressure and temperature extrema and the maximum absolute
interior nodal radial velocity on the axis. Uniform-state tolerances are
`rtol=1e-10, atol=1e-9`; serial/MPI statistics use `rtol=1e-9, atol=1e-8`.
It does not compare the complete fields or require exactly zero nodal radial
velocity during heated startup.

The profile and boundary-correction tests run in the regular CTest suite.
**CPG PX Chamber** and **LTE PX Chamber** run through the central runner with the axisymmetric executable in Quick and Nightly CI. These are startup/regression checks, not demonstrations
of steady state, conservation-budget closure, mesh convergence, or quantitative
agreement with the reference plasma calculation.

The chamber's default mesh has 75,375 cells; the integrated checks use the
864-cell coarse mesh. Their acceptance criteria describe short startup behavior.
Steady-state predictions require separate convergence and conservation studies.

## Physical state and boundary conversion

`PhysicalStateConversionTests` includes analytic LTE boundary packing checks at
axis, interpolated and endpoint radii, conservative descriptor offsets, legacy
CPG parity and invalid inputs. It also checks matching and perturbed isothermal-wall
entropy corrections for both CPG and LTE normalization. `PhysicalStatePLATOTests` checks real-air conversion.
The physical integration tests above honor the runner’s `--device` selection (default
`cpu`). See [physical state configuration](physical-state-conversion.md) for input
syntax. All are selected automatically by the full runner.


## Shared gas-property API

`GasPropertyTests_standard` and `GasPropertyTests_sutherland` check the host API
against CPG formulas, analytic LTE tables and existing individual queries. The tests
exercise table endpoints, interior interpolation, requested-only results, unavailable
properties and the number of LTE temperature recoveries. Both variants run in the
standard and axisymmetric CTest suites, without requiring PLATO. These tests cover
the shared API used by selected visualization fields.


## Visualization fields

`VisualizationFieldsTests` checks scalar/vector values and stable field ownership in
1D/2D/3D, identical ParaView/VisIt registrations, selected-only fields, and one combined
property request per point. Algebraic selections make no EOS property requests.
**Derived Visualization** uses a small real-air table and emitted files to
check CPG/LTE output against individual EOS/transport queries. It checks dimension-sized
velocity arrays, both ParaView mesh modes, two-rank MPI, VisIt files, selection and
bitwise-equal final derived fields after conservative restart. Numerical comparisons
use `rtol=1e-9, atol=1e-10`. The test uses the integrated runner’s `--device` selection.

## Helmholtz polynomial helper

`HelmholtzInterpolation_CPU` independently checks all 16 bicubic monomials over
nonuniform cells, endpoints/shared edges, physical derivative orders 0–2 in each
coordinate, unchanged input data, exact-rational arbitrary-corner references and
kernel-produced values. CUDA builds also register `HelmholtzInterpolation_CUDA`,
which requires the CUDA backend. These tests have no PLATO dependency and do not
establish solver CPU/GPU evolution agreement. See
[Helmholtz interpolation](helmholtz-interpolation.md) for the helper's contract.

`HelmholtzEOS_CPU` checks the six-plane layout and owner/view binding,
thermodynamic identities and coordinate derivatives against an independent
polynomial, endpoint temperature recovery and failure statuses, transport
indexing, discrete-gradient branches and reversal symmetry. A real `forall`
fixture covers queries, recovery and thermodynamic means through device-ready
pointers. CUDA builds register `HelmholtzEOS_CUDA`; neither test needs PLATO.
See [Helmholtz EOS](helmholtz-eos.md) for interfaces and domain/recovery policy.

`HelmholtzGas_standard_CPU` and `HelmholtzGas_sutherland_CPU` check the typed gas
adapter, three physical input pairs, nonlinear pressure roots, batched properties,
entropy/gradient conventions and device-pointer rebinding in a `forall` fixture.
CUDA builds register the corresponding CUDA tests. With the actual PLATO entropy
API present, `HelmholtzGas_AIR5` builds a six-plane AIR5 table and compares 25
interior/boundary states against independent PLATO queries: relative tolerances
are `2e-5` for pressure/energy and `2e-3` for heat capacities/acoustics. These
are table approximation checks; gas-interface round trips use `1e-10` and batch
query consistency uses `1e-12`.


`LTEECFlux_standard_CPU` and `LTEECFlux_sutherland_CPU` check independent analytic
fluxes, the Tadmor entropy condition, normal orientation/scaling, guards, and
survival of the inviscid result through production viscous interior-face assembly.
Coverage is dimensions 1–3, orders 2/4/7, point/face execution patterns, equal/near
states and cell boundaries. CUDA variants use the same real kernel fixtures.
`HelmholtzFactorySelection` runs in Cartesian builds and checks two-rank ownership/selection, nine-plane LTE selection, and explicit rejection when the required entropy API is absent.

The central integrated suite registers **Helmholtz LTEEC 3D evolution and device
parity** and **Helmholtz Pirozzoli 3D control and device parity**. They reuse the
3D TGV checker with AIR5, each running 20 RK3 steps with fixed DT and fixed CFL.
These checks require
PLATO's entropy API, finite evolving fields, explicit backend selection and
rtol=atol=1e-10 comparisons at matching times. CPU-only runs establish repeatability,
not CUDA agreement. See [Helmholtz EOS](helmholtz-eos.md) for configuration/API rules.

The interpolation test includes 19,200 analytic divided-difference checks. The EOS fixture includes seven near-state cases with 80-digit power-basis
reference means; Coverage includes close-state, direction, threshold and cell-boundary cases.
The paired evolution checker uses full-precision logged cycle times; its contract
tests reject differing times even when rounded PVD labels coincide.

The LTEEC fixtures also exercise the shared gas/state-view Lax helper directly
on the selected backend, checking every active component against the independent
analytic dissipative-flux difference and preserving leading/trailing guards.
The dimension/order/state/zero-normal and face/point execution coverage
applies to both the helper and production LTEEC caller.

## Optional kernel stress coverage

`THESEUS_BUILD_KERNEL_STRESS=ON` adds five CPU CTest entries (a reference-generator
contract and four numerical stress fixtures). CUDA builds add four device entries.
All carry the `kernel-stress` label. The default configuration adds no stress
targets or tests. The central runner exposes the same opt-in as `--kernel-stress`
for a full run. See [kernel stress testing](kernel-stress-testing.md) for exact
commands, workloads, accuracy/agreement bounds and independent-reference provenance.

The flux stress tests share the ordinary LTEEC analytic fixture with the same assertions and tolerances. The captured channel mean cases are
independent mathematical references, not stored CPU answers.

### Short unforced LTEEC channel

The `golden-channel` central recipe runs the checked-in
[ChannelFlow case](../TestCases/LTE/NavierStokes/ChannelFlow/README.md) for 50
fixed steps at order 2 on 64 hexahedra. It checks completion, finite positive
thermodynamic fields, mass conservation, meaningful evolution, and three frames
against current CPU behavioral goldens. Separate references cover Sutherland
and tabulated viscosity; conductivity remains tabulated. Multi-rank comparisons
use cell-local geometric identifiers. CUDA runs use the same CPU references.
The case has no body force and checks a short transient, rather than a sustained
turbulent channel.

The recipe participates in normal Cartesian/full/integrated regression suites.
The optional kernel stress tests remain controlled separately by
`THESEUS_BUILD_KERNEL_STRESS`, default OFF.



## Explicit physical sources

`SourceTerms_CPU` and `SourceTerms_MPI_CPU` cover independently registered analytic
sources, composition, dimensions/scalars, domain masks, guards/input preservation,
configuration/lifecycle errors, persistent preparation with distinct stage time
and outer step size, and empty systems with null arrays. Missing/empty configuration
returns no source system. CUDA builds add `SourceTerms_CUDA` and
`SourceTerms_MPI_CUDA`. Euler forcing is checked against independent derivatives
of conservative state/physical fluxes; drag against its physical momentum/work laws.

The central **Manufactured source evolution** check verifies Euler/NS RK3 temporal
convergence, physical-coordinate packing, uniform drag/energy work, serial/MPI and
selected CPU/CUDA fields. **Periodic CPG Euler MMS spatial convergence** checks P2
on 6×6, 12×12 and 24×24 grids, total L2 and independent conservative nodal component
orders, timestep isolation, a source-off negative control and serial/MPI/selected
CPU/CUDA field parity at `rtol=atol=1e-10`. See [physical sources](source-terms.md)
and the [manufactured case](../TestCases/Euler/2D/PeriodicMMS/README.md) for equations,
commands, criteria and limits. Core golden expectations are unchanged.

`SourceKernelLanguageTests` configures the actual source test-target definition in
its own CMake directory and verifies CUDA language selection for both the fixture
and source-registration translation unit. It reproduces directory-scoped language
properties without requiring a CUDA SDK; actual CUDA compilation/runtime remains
part of the CUDA build and device suite.

`LTEPressureAbort_CPU` checks the fatal pressure-inversion error path in a child
process, including the original host diagnostic. CUDA builds add
`LTEPressureAbort_CUDA`, which invokes the same production reporting function in
a real device kernel and requires a synchronization error from the intentional
trap. Each child exits separately so the failed device context cannot affect other
checks. These tests cover failure reporting, not changes to inversion tolerances
or the secant method; existing table-lookup tests retain success-path coverage.

## Extended Euler MMS diagnostics

`mms-euler-orientation` belongs to the MMS qualification selection of Cartesian/full/integrated and checks three
matched cyclic orientations on a P2 periodic cube: mapped fields agree at
rtol=atol=1e-10 and component physical L2 norms at rtol=1e-9/atol=1e-12.
`EulerOrientationAnalysisTests` verifies coordinate/vector mapping and rejection
of a perturbed component. Source fixtures cover all 2D/3D cyclic permutations and
nonunit time scaling against independently differentiated physical fluxes.

The explicitly selected `mms-verification` suite registers a P1–P5 spatial survey
with five mesh levels plus five dt/2 controls, coupled RK3SSP/RK4 temporal studies,
and a matched six-production-flux comparison for P2/P4. Expected slopes are shown in the plots.
Spatial and flux surveys report diagnostics without claiming nominal accuracy.
The temporal study requires the last two component orders within .15 of the RK
order and less than1% change from its higher-degree spatial control.
`EulerSurveyPreparationTests` verifies periodic edge pairing, spatial time controls,
valid temporal methods/matching forcing and otherwise-identical flux inputs.


The quick `euler-build-verification` suite selects `mms-euler-temporal-quick`
(six temporal cases without spatial-floor controls) and `mms-euler-flux-quick`
(three P2 meshes per selected flux without half-dt controls). It retains the
same temporal/spatial order criteria on these previously qualified configurations.

The `euler-mms-qualification` suite selects `mms-euler`, orientation,
`mms-euler-temporal-qualified` and `mms-euler-flux-qualified`. The latter two
retain the P17 spatial-floor and half-timestep controls respectively. The broad
Cartesian/integrated code suite defaults to quick MMS; `--mms-level qualification`
selects qualification recipes once, without also running their quick subsets.
All unrelated checks remain selected in either case. PR CI uses the default;
Nightly explicitly selects qualification. Multiple ranks are supported execution settings;
no new MMS MPI-parity cases or unit MPI variants are included in this effort.
Existing MPI tests elsewhere remain unchanged.

The completed [three-regime spatial campaign](mms-verification.md#three-regime-gpu-spatial-matrix)
contains 270 groups / 1,890 CUDA simulations for Euler, constant CNS and Sutherland
CNS. The extended matrix recipes accept `--regime subsonic|transonic|supersonic`.
Headline spatial measurements, order flags and secondary timestep-control outcomes
are reported separately. The complete dataset does not imply every group attains
nominal order or that every timestep control passes. These matrices remain opt-in;
PR CI uses quick MMS coverage and nightly uses qualification.

The extended `mms-euler-matrix` stays opt-in for all/subsets of production fluxes
and the requested CPU/CUDA backend and rank count. No test edits solver source
or rebuilds to switch flux or dissipation. See the manufactured-verification guide
for exact entry points and coverage.

`CanonicalFaceGeometryTests` checks bitwise agreement of conforming tensor-face
reference points and element Jacobians under coordinate reflection. Freestream
history reports include diagnostic early/late errors and slopes, in addition
to their established amplitude gates; a threshold pass alone is not a claim of
zero error growth.

The freestream controls also include `MMSFreestreamEvolution_CPU`: four short
P5 periodic moving/resting Euler/CNS cases with every-step native conservative
DOF checks. See [freestream coverage](axisymmetric-freestream.md#short-periodic-evolution-regression)
for duration, normalization, acceptance and limitations.

### Local characteristic open boundaries

`LocalCharacteristic_CPU`/`_CUDA` verify the HEGEL-style local reference/pressure
algebra and frozen total model, supported CPG/LTE conversions and normal/gradient/
flux behavior. The central `local-characteristic` recipe (axisymmetric build)
adds reference/radial/total/reverse uniform Euler/CNS channels on one/two ranks,
including variable-CFL paths,
and heated/reverse real-LTE chamber runs through1microsecond with retained fields,
CSV/JSON and complete coordinate-grouped MPI agreement. It preserves old configs
and golden data; actual CUDA execution, all-Mach transitions and developed-chamber
validation remain separate evidence.

`plato_LocalCharacteristic_reference`, within the existing ThermoTableTestingSuite,
checks actual air11 profile/cold-state EOS conversion and LLF flux against independent
calculations, records the baseline exterior-state flux, and protects matching states.
No duplicate CTest registration is added.

`frozen-total-inlet` is covered by the same registered local-characteristic CTest
fixtures and central recipe. Independent signed/oblique root checks distinguish
it from pressure continuation; incoming/outgoing CPG uniform channels, a small
pressure perturbation, and real-LTE heated/reverse chamber cases exercise solver
assembly and one/two-rank agreement. Actual-air11 cold/hot target conversion checks
run in ThermoTableTestingSuite. This is equation/assembly verification, not proof
of inward top flow or quantitative HEGEL chamber agreement.

### Exact rank-count and partition invariance

`RankInvariance_cpu` runs the production P5 Roe Euler and constant-transport CNS
operators on the same 16-by-12 stretched doubly periodic quadrilateral mesh.
Moving constant, zero-velocity constant, and evolving periodic density-wave
states each run in separate 1-, 2-, and 4-rank MPI jobs; two- and four-rank runs
exercise both x- and y-stripe partition cuts. All runs use fixed dt=2^-21 and
exactly one Forward Euler step. A separate direct RHS evaluation is also saved.

Initial conservative state, complete RHS, and updated state must each agree
**byte for byte** in original physical-element/reference-node order. The probe
verifies the element identity against physical cell centers before evaluation,
checks finite values and complete unique element coverage, and copies stored
DOFs through MPI gather without floating-point reductions. No visualization
files, interpolation, quadrature totals, or numerical tolerances are involved.
The nonconstant state must actually evolve. Native binary payloads and per-job
logs remain under the build's `tests/rank-invariance-cpu` directory on failure.

Run with `ctest --test-dir /path/to/build -R '^RankInvariance_cpu$' --output-on-failure`.
CMake's configured MPI launcher and flags are used, as in other MPI operator
tests; four MPI ranks must be available. The shared full-suite runner discovers
this CTest automatically. CUDA builds additionally register `RankInvariance_cuda`,
which compares rank layouts within that backend, not CPU against GPU. This
regression covers conforming Cartesian 2D CPG DG; it does not qualify arbitrary
curved/nonconforming/3D meshes, other fluxes, or changes of rank count at restart.
Freestream preservation remains a separate small-error test.

## Optional PLATO coverage

The runner discovers PLATO support from existing builds, or from the dependency
prefix for fresh builds. LTE recipes and integrated checks run automatically when
that support is available. Public installations run the supported checks and list
excluded PLATO checks in the summary. Enabled checks that fail or lack required
runtime data report failure. See [Running tests](test-runner.md).

## LTE electrical conductivity

- `ElectricalConductivity_standard_CPU` and `ElectricalConductivity_sutherland_CPU`:
  original LTE and Helmholtz tables store a known bilinear sigma(rho,T) law.
  Compare host batch, host direct and MFEM kernel queries at 25 states per EOS,
  including nodes, interior points and endpoints. States include kinetic energy.
  Require absolute 1e-10 S/m plus relative 1e-10, finite nonnegative values,
  electrical-only requests, unavailable-property/invalid-density rejection and
  unchanged unrequested results. Replace the table plane by zero and require
  exactly zero host/direct/kernel output after rebinding the device view.
- `ElectricalConductivity_PLATO` (PLATO builds): compare both producer planes
  against independent composition/transport evaluations at nine nodes per mixture
  for AIR5 and AIR11, absolute 1e-10 S/m plus relative 1e-10. This tests storage and
  SI units, not direct-PLATO agreement between table nodes or physical validation.
- CUDA builds additionally register `ElectricalConductivity_standard_CUDA` and
  `ElectricalConductivity_sutherland_CUDA`, running the same concrete gas kernel
  with device views. CPU execution does not establish CUDA correctness.

Existing `GasPropertyTests_{standard,sutherland}` also require electrical
conductivity to share the single temperature recovery with other LTE properties.
These are CTest checks discovered by the central runner; no integrated simulation
or recipe duplicates them. [Current expectations, measured results and plots](electrical-conductivity-results.md).

## Optional shared-mesh Flux conductivity harness

Enable `THESEUS_TEST_FLUX_COUPLING=ON` with an installed matching Flux package.
This adds test targets only; it does not link Flux into the timestep executable.
The PLATO-enabled CPU build then registers 79 CTests instead of 73. The central
runner discovers these through CTest when using that configured build.

- `FluxConductivityTransfer_1Rank` and `FluxConductivityTransfer_2Rank`: evaluate
  the actual Theseus LTE gas property from a DG conservative field on the fluid
  submesh. Use both original and Helmholtz LTE tables, uniform and skewed/rotated
  quads, balanced ownership and an empty-fluid rank. Compare every stored Flux
  material node to a known piecewise-affine sigma field (absolute 1e-10 S/m plus
  relative 1e-10). Preserve both interface traces, a changed fluid state and a
  zero-conductivity fixture. Solve a manufactured EM field (absolute 1e-10 plus
  relative 1e-8); check heat/force at volume points with the same allowance and
  global sources against closed polynomial integrals within relative 1e-8.
  Receiver cell moments retain absolute 1e-12 SI plus relative 1e-8. Require exact
  zero delivered sources when the fluid conductivity plane is zero. Reject invalid
  state, wrong solver and stale geometry collectively, then recover. Mutating the
  caller's state after transfer must not alter Flux's copied material or trigger
  another callback during solving/source evaluation.
- `FluxConductivityTransferPartitionAgreement`: compare all physical material nodes
  and global delivered sources for every case/update, absolute 1e-10 plus relative
  1e-8. Numerical tests are prerequisites; malformed/incomplete evidence fails.
- `FluxConductivityTransferReaderTests`: reject CSV row/header column mismatches,
  nonfinite/missing data, duplicate/empty source cases; allow named diagnostic columns.

[Interface, measured results, plots and reproduction](conductivity-transfer-results.md).

## Fluid heat/force energy contract

`FluidSourceEnergy_CPU` uses the actual affine-heating and constant-force source
kernels with a test-only source-driven RK4 parcel. Five forcing cases cover heat,
force, aligned/opposed/orthogonal initial flow, densities 0.5/1.3/2 kg/m³, and
1/3/4/10/16/64 steps. Rates and every momentum/internal/kinetic/total-energy history
must match independent closed solutions within absolute 1e-10 plus relative 1e-10.
Density stays unchanged; an arbitrary quadrature weight must not multiply physical
source rates. `FluidSourceEnergy_CUDA` runs the same kernels in CUDA builds.
These are fluid-side prescribed-source tests, not a joint EM/fluid power balance.
[Current results and plots](fluid-source-energy-results.md).

## Electrical power and force source

- `ElectromagneticPowerSource_CPU`: actual owned-rate source kernel, source-only
  RK4 parcel and packet lifecycle. Require total-energy rate P (without extra
  force work), momentum f, unchanged mass/scalars and element-marker behavior.
  Check independently closed total/momentum/internal/kinetic histories for three
  densities, four velocities and four step counts with absolute 1e-10 + relative 1e-10.
  Data are copied, zero/signed rates retained, invalid/partial updates make data
  unavailable, invalid output/layout rejects before a kernel, empty packets work.
  CUDA builds register `ElectromagneticPowerSource_CUDA` for the same source kernel.
- `FluxPowerSourceTransfer_1Rank` and `_2Rank` (optional Flux harness): a real
  manufactured RF Flux solve and conservative projection feed the owned source
  through the standard SourceSystem stage path. Require exact copied nodal rates,
  reversed cell-order handling, ignored diagnostic geometry weights, independent
  snapshot lifetime, malformed packet rejection/recovery and no extra mechanical
  energy term. Integrate RHS power/force against closed expressions at relative 1e-8.
  Check total electrical power is partitioned into internal and mechanical rates
  for positive/negative flow directions on both MPI layouts.

The default PLATO CPU catalog now has 73 tests. The optional Flux harness adds six,
for 79 in that configuration. [Latest results and plots](em-power-source-results.md).
These checks establish the selected stationary-power source contract, not a
velocity-aware EM constitutive model or a live Theseus timestep controller.

## Latest complete CPU results

See [full-suite results](full-suite-035-results.md) for the completed 2026-12-23 run and [EM source results](em-power-source-results.md) for power/force expectations, actual results and plots. Inventory counts depend on geometry and enabled options: this full run registered 82 standard and 74 axisymmetric CTests; optional Flux coupling adds six checks in its separate axisymmetric build.

### EM exchange during source-only timesteps

- `FluxExchangeTimestep_1Rank` and `FluxExchangeTimestep_2Rank` (optional Flux
  harness): use MFEM ForwardEuler/RK2/RK3SSP/RK4 and the real source-stage API to
  advance prescribed power/force packets. Check exact piecewise source integrals,
  frozen intervals, owned copies, replacement, failed-refresh rejection before
  state/time changes, retry and global budgets. This is a source-only driver;
  it does not yet call EM or the main DG/PX controller during timesteps.
  [Results, expectations and plots](exchange-timestep-results.md). The optional
  axisymmetric CPU catalog now contains 81 checks; default catalogs are unchanged.

### Bitwise DG evolution with prescribed electrical power and force

`SourceRankInvariance_cpu` compares native initial fields, zero-source RHS control,
power/force RHS and all four fixed RK4 steps for the production Euler and CNS DG
operators. A stretched periodic P5 mesh has a nonconstant moving state and
nonuniform prescribed rates. One, two and four ranks use cuts in two directions.
Original element/reference-node IDs define identical source inputs and output
ordering. **Every stored DOF must be bitwise identical to its one-rank reference;
no numerical tolerance is used.** Controls require a source effect and actual
state evolution. This is prescribed-source DG reproducibility, separate from
Flux's global iterative solve. The existing `RankInvariance_cpu` unforced checks
remain unchanged. CUDA builds also register `SourceRankInvariance_cuda` for
within-backend partition comparison. [Detailed results](source-rank-results.md).

### Actual EM solve during controlled source timesteps

`FluxRefreshTimestep_1Rank` and `FluxRefreshTimestep_2Rank` (optional Flux harness)
transfer prescribed conductivity through cached shared-mesh maps, solve an actual
manufactured frequency-domain EM problem, conservatively project its power/force,
and advance the real owned-source RHS with MFEM RK4. Check power/force and fluid
energy/momentum changes against independent closed RF formulas, clip requested
steps at refresh times, hold sources fixed between refreshes, reject failed
conductivity/load updates on all ranks, and recover after valid retries.
The source-only driver has no LTE feedback or production DG/PX controller hookup.
Both rank counts use the same expectations and tolerances.
[Detailed expectations, results and plots](flux-refresh-timestep-results.md).

### LTE conductivity feedback from evolving state

`FluxLTEFeedback_1Rank` and `FluxLTEFeedback_2Rank` (optional Flux harness) reconstruct
the evolving conservative nodal state, evaluate electrical conductivity through
the standard LTE model/table, transfer it through cached maps, solve actual
manufactured EM fields and advance owned energy sources using MFEM RK4. Compare
each history to the independent finite-refresh formula and require first-order
convergence toward the continuous solution as EM refresh intervals shrink. Check
zero mean force, unchanged density/momentum, power/energy budgets, frozen source
intervals, collective rejection of an invalid LTE state on one rank and recovery.
This is a synthetic-table source-only fixture, not a real-material coil or DG/PX
operating calculation. [Results and plots](lte-feedback-results.md).

### Actual axisymmetric DG receiver for EM exchange

`FluxDGReceiver_1Rank` and `FluxDGReceiver_2Rank` (optional Flux harness,
axisymmetric build) attach the owned EM source to the production P2 LLF/LFR
Euler DG operator, including physical walls, interelement faces and axisymmetric
geometric terms. Evolving DG state supplies LTE conductivity to actual manufactured
Flux solves through cached shared-mesh maps. Check a uniform case against the
independent finite-refresh temperature formula and a nonuniform case that must
develop transport and motion. Compare actual DG source-on/off RHS increments with
nodal delivered power/force and independent donor integrals. Require closed-domain
mass and total-energy budgets, physical weight agreement, frozen intervals and
failed-refresh rejection/recovery. This connects the real operator in a controlled
fixture; the main Simulation/PX controller and configuration are subsequent work.
[Results and plots](dg-receiver-results.md).

### Exchange ownership and refresh scheduling

`FluxExchangeController_1Rank` and `FluxExchangeController_2Rank` (optional Flux
harness) use the reusable owner/scheduler with Flux's normal coil Solve path.
Require the absorbed-power target and projected power, correct clipping of 0.07 s
steps at 0.1 s refresh boundaries, an unchanged clock after failed updates, rejection
of mismatched rank arguments, unusable sources/reports after failure, atomic
failure when only one rank cannot accept delivery, retry, and snapshot lifetime.
The existing actual DG receiver now uses the same component's manufactured-load
refresh and timestep limits, retaining its numerical expectations.
[API and lifetime](flux-exchange.md); [results and plots](exchange-controller-results.md).

### Shared EM parent and fluid startup

`SharedFluidMesh_1Rank` and `SharedFluidMesh_2Rank` (optional Flux harness)
extract half of an annular EM domain, retain local element ownership and parent
lifetime, preserve applicable named groups, and require explicit names for new
fluid cut boundaries. Compare revolved volume and every named surface area with
analytic geometry. Check balanced partitions and a partition with one empty-fluid
rank. Require a normal coil refresh to deliver the 0.02 W target into the fluid
receiver, including the empty rank. Reject missing attributes, unnamed cuts and
inconsistent rank selections/names. Check that fluid cuts leave the EM parent's
boundary list unchanged.

`FluxDGSharedParent_1Rank` and `FluxDGSharedParent_2Rank` (optional Flux harness,
axisymmetric build) run the same uniform/nonuniform DG tests and unchanged
acceptance limits as `FluxDGReceiver`, with the EM parent extended beyond the
fluid and zero exterior conductivity. Both ranks own fluid cells in these DG
cases. The original whole-parent cases remain separately registered.
[API](shared-fluid-mesh.md); [results and plots](shared-fluid-mesh-results.md).
These checks do not exercise main PX startup. The empty-fluid DG case is registered separately below.


### DG advancement with an empty-fluid rank

`FluxDGEmptyFluid_2Rank` (optional Flux harness, axisymmetric build) runs the actual
P2 LLF Euler/LTE receiver with all 16 fluid cells on rank zero and only EM exterior
cells on rank one. The empty-fluid rank must construct/finalize its operator,
retain polynomial metadata, have zero state entries and zero local stability
rate, participate in global mass/energy diagnostics, receive empty source
packets, reject failed collective refreshes, and advance through every RK4 step.
The same uniform-heating formula, nonuniform force comparisons, 1e-8 conservation
limits and failed-refresh recovery checks apply as in the nonempty-rank cases.
No dummy fluid cells are inserted. The cache diagnostic checks exact array sizes
for both empty and nonempty layouts. [Results and plots](dg-empty-fluid-results.md).

`SourceTerms_CPU`/`SourceTerms_MPI_CPU` and `ElectromagneticPowerSource_CPU` also
check a zero-element mesh with an attribute marker and no element-attribute array.
It must initialize and evaluate safely; a nonempty mesh with the same missing
array must be rejected.

### Normal shared-parent fluid startup

`FluidDomainConfigTests` checks optional selection parsing, positive integer
volume IDs, a named cut and supported dimensionality. Actual mesh support and
attribute presence are checked at extraction rather than duplicated in the parser.

`Shared-parent fluid domain startup` (`integration-fluid-domain`, registered in
`scripts/run_tests.py`) launches the actual executable through `run_theseus.sh`.
Compare whole-domain startup, serial selected fluid, two-rank selected fluid and
explicit whole-parent selection. A single selected cell inside a 16-cell parent
guarantees an empty-fluid rank on two ranks without constraining partitioning.
Require analytic initial mass/energy for the selected volume, all checkpoint
states to follow uniform prescribed heating, zero velocity, correct global
state-entry counts, zero entries on the empty rank and final-time completion.
The energy-gain relative limit is 1e-8 in both rank configurations. Check missing
attributes, unnamed/unconfigured cuts and unsupported nonconforming input reject.
This exercises normal startup with the build's subcell-blending path enabled.
It does not run Flux in Simulation. [API](fluid-domain-startup.md);
[results and plots](fluid-domain-results.md).

`StateTestingSuite` also checks valid offsets for empty equation-block views in
2-D/3-D, including scalars. Empty-block point zero must still fail normal index
validation. This covers the component views used by normal empty-rank startup.

### Actual LTE / coil runtime exchange

`FluxRuntimeConfigTests` checks optional/explicit EM input, required coil and
refresh parameters, LTE material requirements, invalid parameters and absolute/
relative solver stopping choices.

`LTE Flux runtime exchange` (`integration-flux-runtime`, central runner) launches
normal Simulation through `run_theseus.sh`. Standard LTE air11 state supplies
conductivity to actual coil solves, then owned sources feed the actual Euler DG
operator. Check one/two ranks (including an empty-fluid rank), source composition
with an independent analytic heater, and higher EM order P8. Require four correctly
timed successful refreshes, positive changing LTE conductivity, target EM power,
closed fluid mass and independently integrated checkpoint energy gain within 1e-8.
Both rank counts use the same limits. A separate single-refresh P14/original-mesh
versus P8/uniformly-refined comparison must agree in normalized current within
1e-3. This catches spatial-resolution errors that power normalization can hide;
coarse P3/P8 currents are shown separately as unresolved diagnostics.
Nonconverged initial solves and neutral
insulating material must stop before fluid advancement. When a second executable
is supplied, a build without Flux must reject EM input clearly. Discovery follows
the actual build capability, and full runs can enable it with `--flux-dir`.
[API](runtime-flux.md); [results and plots](runtime-flux-results.md).

`ElectricalConductivity_standard_CPU` and `_sutherland_CPU` additionally exercise
the host `GasModelInterface` point-property overload against the same independent
analytic conductivity function, for standard/Helmholtz tables and moving states.
The original typed/direct/device checks remain. `TestRunnerTests` checks discovery
from the added Flux build capability alongside its existing PLATO checks.


`LTE Flux checkpoint restart` (`integration-flux-restart`, central runner) runs
actual standard LTE air11 / coil / DG simulations through `run_theseus.sh`.
With the same fixed fluid timestep and MPI layout, restarting at cycle zero,
between refreshes or exactly at an EM event must reproduce every remaining
fluid and EM checkpoint byte for byte. The combined refresh history must match
without early, duplicate or skipped solves. One and two ranks include an empty
fluid rank; a second restart verifies the original schedule is retained. The
independent closed-receiver energy gain must agree with 20 W × time within 1e-8.
Missing/truncated sidecars, nonfinite rates, invalid or rank-inconsistent clocks,
changed EM parameters/mesh, disabled coupling and missing coupling metadata must
stop before advancement. Discovery requires the same actual Flux/PLATO build
capability as the runtime exchange test. [Usage](runtime-flux.md);
[results and plots](flux-restart-results.md).

`FluxExchangeController_1Rank` and `_2Rank` also check saving/restoring the initial
empty source and later held rates/clock, rejecting bad clock/packet data
collectively, exact rate copying, and rebuilding fields at the next event.
A restored held source supports stepping, while field snapshots and solve reports
are unavailable until that new solve. No material callback is needed to restore.
`FluxRuntimeConfigTests` additionally checks accepting restart input and comparing
EM calculation parameters independently of optional history logging.


## Partially overlapping EM and fluid domains

| Test | What it tests and what must happen |
|---|---|
| `SharedSiblingMesh_1Rank` | Extracts independent EM and fluid meshes from a common root. Straight and cubic geometry retain the correct cells and ownership. A real coil solve deposits 0.02 W into shared cells within relative `1e-10`; fluid-only power and both forces, including their source RHS entries, must be exactly zero. Invalid/disjoint/unknown selections are rejected, and the fluid view retains root/EM lifetime. |
| `SharedSiblingMesh_2Rank` | The same checks under three layouts, including a rank owning fluid but no EM cells and a layout with no fluid cells on one rank. Limits are unchanged. |
| `SharedSiblingMesh_3Rank` | Puts EM-only, shared and fluid-only cells on separate ranks and checks the same behavior with both straight and cubic geometry. |
| `FluxRuntimeConfigTests` | Also checks optional EM volume selection: positive integer IDs, canonical ordering and inclusion in checkpoint parameters. Missing selection retains the existing whole-root EM behavior. |
| `integration-flux-sibling-runtime` | Central-runner integration test. The normal executable evaluates LTE conductivity only in four shared cells, delivers 20 W to the twelve-cell DG fluid, preserves total energy, gives eight fluid-only cells exactly zero EM sources, refreshes at the required times and restarts byte-identically on one/two ranks. Changed EM selection or saved EM geometry is rejected. |

The runtime source budget uses relative `1e-10`. Total-energy gain must agree
with `20 W * elapsed time` within `1e-9 J + 1e-8 * abs(expected gain)`; this includes
floating-point cancellation when subtracting the initial stored fluid energy.
Restart compares each rank with its uninterrupted counterpart byte for byte.
The [results report and plots](sibling-runtime-results.md) explain the setup,
expectations and actual outcomes. These are registered checks; the full suite
has not been rerun for this source revision.


## Retained physical fluid surfaces and curved DG exchange

| Registered check | Expected behavior |
|---|---|
| `PhysicalFluidSurfaces_1Rank` | MFEM-native interior surfaces with Inlet/Outlet/InnerWall/OuterWall names become the correct fluid boundaries, with no generated cut name. Straight/cubic meshes before/after refinement preserve their revolved surface areas and outward normals to `1e-10`. The EM cut creates no fluid boundary. |
| `PhysicalFluidSurfaces_2Rank` | Same requirements when physical surfaces cross ranks or lie on a shared interface. Same limits as serial. |
| `integration-flux-curved-surfaces` | The normal executable runs the native labeled root with P3 DG and actual LTE/Flux feedback. Straight serial, cubic serial and cubic two-rank cases deliver 20 W within relative `1e-10`, give fluid-only cells exactly zero EM sources and satisfy whole-fluid energy gain within `1e-9 J + 1e-8*abs(expected gain)`. Curved restarts must be byte-identical, including state, sources and schedule. All four labeled surfaces use slip walls in this closed verification case; physical feed/outlet models are not being tested. |

[Setup, expectations, measurements and plots](physical-fluid-surfaces.md).

## Constructed PX shared root and EM exterior

| Registered test | What it tests and what must happen |
|---|---|
| `PXDomainGeneration` | Generates a conforming cubic shared root from the supplied corrected coarse fluid mesh. Preserves every fluid boundary edge, checks the exterior triangulation's coverage/manifold structure and rejects invalid curved cells. Supplies the CTest fixture for both audits. |
| `PXDomain_1Rank` | Compares all extracted fluid cells with the original geometry to `1e-12` m; checks connectivity, physical labels/areas/normals, independent inlet dimensions, coil containment and dense positive curved Jacobians. Runs a constant-conductivity EM solve and requires the source sum to match the configured target within relative `1e-8`, with exactly zero power/forces in fluid-only cells. |
| `PXDomain_2Rank` | Same physical requirements and limits with shared-root MPI ownership. |
| `integration-px-coupling-startup` | Normal executable: generate the PX root, evaluate LTE conductivity only in shared fluid cells, solve the deck coil problem and advance one finite P3 DG step on one/two ranks. The requested power must be met and fluid-only held sources must be exactly zero. This uses closed slip boundaries for verification, not physical feeds/outflow. |

`SharedFluidMesh_{1,2}Rank` and `SharedSiblingMesh_{1,2,3}Rank` also retain rejection
of triangular fluid cells. Triangles are now permitted only outside the selected
fluid domain, allowing the EM exterior to use them.
[Construction, expected behavior, measurements and plots](px-coupling-domain.md).

## PX research tools retained outside physical regression runs

The physical domain/resolution campaigns are not registered with CTest or the
central runner. Run them explicitly using [the research recipe](../studies/px-em/README.md).
The same settings, numerical criteria, failed legacy-boundary results and measured
plots remain available. The normal suite builds their executables and tests the
reusable helpers below, so ongoing changes still exercise the research tools.

| Registered test | What it checks |
|---|---|
| `PXExteriorGeometryTests` | Synthetic exterior attachments, retained vertices, boundary intersections and invalid-cut rejection. |
| `PXEMStudyReaderTests` | Physical-volume norms and rejection of malformed, moved, duplicate or redistributed samples even at unchanged total heating. |
| `PXSnapshotInterpolationTests` | Bilinear interpolation, native locations, no extrapolation, physical-volume quadrature and rejection of wrong pressure/conductivity. |
| `PXSnapshotPLATOTests` | Pressure/conductivity agreement with the production LTE table builder and invalid-state rejection. |
| `PXSnapshotEMMaterialTests` | Independent conductivity interpolation values and extrapolation rejection. |
| `PXSnapshotEMLocatorTests` | Triangle/quad reference maps, physical positions and invalid/outside-probe rejection. |
| `PXSnapshotEMComparisonTests` | Correct field comparison and rejection of redistributed heat, bad material projection and partition disagreement. |
| `PXEMExteriorTests` | Conforming exterior extension, unchanged interior, grading, orientation and invalid-geometry rejection. |
| `PXSnapshotDomainComparisonTests` | Known source changes, resolution effects and rejection of excessive spatial source differences. |
| `PXLinearResidualTests` | Actual absolute/relative residual requirements; a backend convergence flag alone cannot establish success. |
| `PXSnapshotFarReferenceComparisonTests` | Each source component and reference stability tested separately; false convergence, invalid power and nonfinite data rejected. |

Historical physical CTest results in the reports describe their original runs.
They have not been deleted or converted to passes. Physical setup/solve/compare
commands now run through the standalone recipe, with unchanged checker criteria.

## Sustained full-device PX coupling and restart

`integration-px-coupling-startup` retains its original one-step checks and adds
32-step serial/two-rank evolution with four EM refreshes and restart at step5.
It checks exact event scheduling/held-source identity, LTE overlap-only sampling,
finite evolving state, conservative curved-mesh power/energy, exactly zero
fluid-only source components and byte-identical same-partition restart.
`PXDomain_{1,2}Rank` also export independent curved DG quadrature weights keyed
by parent-cell ID for checkpoint budget integration.
[Inputs, criteria, reproduction and results](px-coupling-evolution.md).
Focused execution passes on one and two ranks:32 steps, four refreshes and
byte-identical restart from step5. Maximum energy error4.9532e-11J is below
the unchanged acceptance bound. Full suites were not rerun for this extension.

## Compact exchange CPU reference

| Registered tests | What they test |
|---|---|
| `CompactFluxExchange_{1,2,3}Rank` | Straight/curved partial-overlap material, EM field, projected rates and source RHS agree with the established dense path; power is conservative; empty local domains, wrong/replayed tags, shape/nonfinite failures and recovery are exercised; controller schedule and failed-publication state agree. |
| `PXCompactFluxExchange_{1,2}Rank` | The same material/field/source/RHS comparison and invalid-input checks on the actual coarse full-device PX mesh, with two nonuniform conductivity inputs. |

Source-rate comparisons use `1e-12 + 1e-8*abs(reference)` and integrated power uses
relative1e-10. Existing tests/limits remain unchanged. Independent captures from
the committed library/header installation additionally compare final receiver
arrays. [API, limits and results](compact-exchange.md). Focused result:19 Flux and17
Theseus checks PASS;30 independently captured committed-reference rate arrays
are byte-identical. No GPU runtime or speedup is implied by CPU equivalence.

## Conserved-state-first compact conductivity sampler

`CompactConductivitySampler_{1,2,3}Rank` checks the MFEM kernel on CPU against
host LTE property evaluation: original/Helmholtz tables, p1/p3, both vector-storage
orderings, curved partial overlap, empty-domain ranks, changing state, zero sigma,
invalid state/layout/table/tag rejection. A non-nodal synthetic example independently
checks both sampling sequences. `CompactConductivitySampler_CUDA` is registered
only for a matching CUDA build; execution is pending on GPU hardware.
[Algorithm, memory behavior, criteria and results](compact-conductivity-sampling.md).

Focused sampler result:14 affected CPU checks PASS;96 measured sampling cases
have maximum sigma difference5.3291e-15S/m. CUDA execution remains pending.

## Compact runtime refresh

The normal EM-enabled simulation now samples conductivity with the concrete RHS
LTE model and uses compact transfer. `CompactFluxExchange_{1,2,3}Rank` additionally
checks the sampled producer identity, rejection of a producer failure on one rank,
invalidation of held sources, unchanged clock and successful retry against the
coefficient/dense source reference. These checks use the existing source bounds.

The registered integrated checks `flux-runtime`, `flux-sibling-runtime`,
`flux-restart` and `px-coupling-startup` exercise this production path through the
normal executable: repeated refresh, fluid energy budget, empty domains,
sibling-domain exchange, restart equality, and full PX startup/evolution.
[Method, exact CPU baseline comparison and results](compact-runtime-refresh.md).

Current compact-runtime result:14 focused CTest checks and all four integrated
checks PASS. With matching compiler floating-point settings,60 saved-baseline
checkpoint payload comparisons and all refresh histories agree exactly. PX
passes32 steps/four refreshes and exact same-partition restart on one/two ranks.
Full suite remains deferred. The failed mismatched-build comparison is retained
and explained in the linked report; no numerical limits were changed.

## Compact source scatter

`ElectromagneticPowerSource_CPU` and the conditional
`ElectromagneticPowerSource_CUDA` now also test compact return scatter against
independent dense arrays and analytic source RHS entries, requiring exact equality.
They cover1/4/16 nodes per cell, repeated and changed/reordered maps, signed rates,
empty overlap/fluid domains, independence from caller storage, reinitialization,
invalid input rejection and recovery. Existing parcel/energy/component tests remain.
The compact Flux, controller, receiver, runtime and restart checks exercise this
scatter through source delivery. [Algorithm and results](compact-source-scatter.md).

Compact source scatter focused result:17 CTests and all four integration checks
PASS.21 measured held-rate/RHS cases and60 saved CPU runtime payload comparisons
have zero difference; histories match exactly. PX compact return is527,232 bytes
versus1,522,944 dense bytes per refresh. Figures/data are in the linked scatter
report. Full suite remains deferred; no GPU timing is claimed.

## Normal CPU worker runtime and launcher

`flux-worker-runtime` is registered in the central integrated checks as exact CPU
backend/transport equivalence. It tests normal launcher rank expansion and role
split, exact parallel mesh/configuration handoff, repeated refresh/source delivery,
state/source/history equality, worker restart, the actual coarse PX one-step
startup, and failure exits. It deliberately runs CPU for this comparison and does
not substitute for GPU execution coverage.

`WorkerTimerCommunicators` checks fluid-only scoped/timestep timer collectives
with4 job ranks and timing barriers enabled. Worker ranks do not participate in
those fluid collectives. `FluxRuntimeConfigTests` additionally checks selection
and rejection of execution modes. [Usage, expectations and results](cpu-worker-runtime.md).

CPU worker runtime result:18 focused numerical/config/timer CTests, three runner/
launcher/parser checks and four integration checks PASS.157 checkpoint/rank
comparisons have byte-identical states and held sources; histories match. Six
mesh/configuration handoffs verify identity, including coarse mixed-cell PX.
Maximum relative power error1.155e-14 meets the existing1e-10 limit. No-Flux build
and fluid-domain regression also PASS. Figures/data are in the runtime report;
full suite is deferred, and CUDA execution is not claimed by the CPU check.

## CUDA fluid with CPU Flux workers

[Focused device test inventory and workflow](flux-worker-cuda-testing.md) describes
kernel checks, actual rank/device evidence, CPU/device comparisons, independent
power integration and exact checkpoint restart. [Current results and plots](flux-worker-device-results.md)
show the CPU workflow self-check; hardware CUDA execution is pending.

## Ordinary C++ callers of electromagnetic device kernels

`ElectromagneticPowerHostCaller_CPU` and `ElectromagneticPowerHostCaller_CUDA`
verify source calls from an ordinary C++ translation unit linked to the compiled
EM implementation. They require exact compact scatter and energy/momentum rates,
including zero forcing in fluid-only cells. The CUDA test is registered only for
CUDA builds. See [source compilation and execution](em-source-compilation.md).

## Returned DeltaAI worker campaign

[Recorded HPC outcomes and logging regression](flux-worker-hpc-results.md) separates
passing kernel/CPU checks from the coupled CUDA abort and blocked comparisons.
The existing worker runtime integration now includes a successful debug-device
case with conductivity history enabled, valid extrema and unchanged power bounds.

## Workflow environment loading

`FluxWorkflowEnvironmentTests` sources an editable workflow file in a fresh Bash
child, checks imported site settings and exported edited paths (including spaces),
and checks that a missing site file fails visibly. It does not require fixed
user paths, campaign names, compiler names or scheduler resources. The existing
`HPCBuildEnvironmentTests` checks that the build consumes the caller's environment.

## Fixed-input EM kernel stress agreement

`EMExchangeStress_CPU`, `EMExchangeStress_DEBUG` and `EMExchangeStress_CUDA` are
optional under the existing kernel-stress build switch. They check analytic and
host/backend conductivity, exact compact rates, independent source application,
packet ownership, map changes, guards and large batches. They do not run the
unresolved Flux projection test. [Inventory and commands](em-exchange-kernel-stress.md).
