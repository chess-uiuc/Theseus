# Theseus Testing

Testing in Theseus includes several levels / tiers of tests that are intended to
demonstrate that components are implemented as intended, working, and qualified
for the work that we intend to do with it.

In short, Theseus full system CFD is verified with extensive MMS testing. This
testing ensures that Theseus solves the Euler and CNS equations at the correct
order using the intended implementation.  Both the Cartesian and axisymmetric
solvers are verified working through automated CI tests which run daily, and
upon any change to the code.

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
