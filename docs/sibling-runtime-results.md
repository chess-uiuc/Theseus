# EM and fluid domains that overlap only partially

**The runtime transfers LTE conductivity and EM sources between separate selected
domains.** Flux solves the selected EM cells; Theseus advances the selected fluid
cells. Their common root supplies geometry and MPI ownership. Fluid-only cells
receive exactly zero EM source.

## Test and expected behavior

The normal executable reads a sixteen-cell root. Attributes 1/2 form the eight-cell
EM mesh; attributes 2/3 form the twelve-cell fluid mesh. Four cells are shared,
four are EM-only and eight are fluid-only. A coil source lies inside the EM-only
region. The fluid uses order-2 DG, LTE air11 at an initial 6000 K and LTE-compatible
LFR fluxes, with closed slip walls. Flux uses order 3 and 450 kHz.

![Actual runtime geometry and coil location](assets/em-power-source/sibling-runtime-geometry.png)

The test requests 20 W deposited in the shared region. Independent rectangular
GLL weights integrate the saved physical source rates and fluid conserved energy.
The following are requirements, not fitted reference values:

- Conductivity is evaluated at the sixteen Q1 traces of the four shared cells;
  no LTE conductivity is sampled in fluid-only or EM-only cells.
- The delivered power is 20 W within relative `1e-10` after each successful refresh.
- Each fluid-only source node has exactly zero power, axial force and radial force.
- The whole fluid's total-energy gain is `20 W * elapsed time`, within
  `1e-9 J + 1e-8*abs(expected gain)`. Slip walls do no energy work.
- Refreshes occur at time 0 and 2^-20 s during eight steps of 2^-22 s.
- Restarting at step 3 reproduces steps 4–8 of an uninterrupted run byte for byte,
  including conserved fluid state, held EM rates and refresh clock.
- Changed EM volume selection or corrupted saved EM geometry is rejected.

## Measurements and plots

On one and two ranks, maximum power error is `1.78e-14 W`; the largest total-energy
gain error is `1.03e-12 J`. All fluid-only EM rates are exactly zero. The energy
error is below its acceptance limit; serial and two-rank curves overlap.
The plots compare actual output with the required power/energy behavior.

![Actual power, fluid energy gain, errors against limits and zero outside sources](assets/em-power-source/sibling-runtime-budgets.png)

The separate `SharedSiblingMesh_{1,2,3}Rank` tests cover straight and cubic geometry,
0.02 W normalization, empty EM/fluid ranks and owner lifetime. Their source RHS
entries outside the overlap are exactly zero. These tests use the same limits on
every rank count. They verify curved startup/exchange; the actual DG timestep
case plotted above uses straight cells.

The initial new runtime setup placed its coil at z=0.063 m, outside the selected
EM extent [0,0.05] m. MFEM found no coil point and the zero-absorption solve correctly
failed power normalization. The test coil was moved to z=0.0125 m in the EM-only
region. No expectation or tolerance was relaxed. This was a test setup error.

All 12 affected startup/configuration/DG CTests pass, along with the runner
self-test and all three sibling runtime, existing nested runtime and existing
restart integration scripts. No failures are expected in these checks and none
occurred in the final run. Results match the recorded source snapshot. The previous full-suite
pass belongs to the previous source; no new full-suite pass is claimed here.

## Run the checks

Build using [runtime Flux instructions](runtime-flux.md), with
`THESEUS_TEST_FLUX_COUPLING=ON` for the mesh-owner tests. Then:

```bash
cmake --build BUILD --target theseus shared_fluid_mesh_tests flux_runtime_config_tests --parallel 2
ctest --test-dir BUILD --output-on-failure -R '^(SharedSiblingMesh.*|SharedFluidMesh.*|FluxRuntimeConfigTests)$'
cd RESULTS_DIRECTORY
"$PYTHON" "$SOURCE/tests/flux_sibling_runtime_integration_test.py" \
  --source "$SOURCE" --executable "$BUILD/theseus" \
  --database "$DEPENDENCY_PREFIX/database" --device cpu
```

Use absolute SOURCE/BUILD paths and the documented shared Python environment.
The integration test calls `scripts/run_theseus.sh`, which selects the platform
launcher. It retains complete configurations/logs/checkpoints in its printed
results directory and writes `flux-sibling-runtime-results.json` in the working
directory. The central runner registers it once as
`integration-flux-sibling-runtime` when the axisymmetric build has Flux enabled.

## Scope and next work

The default without `em_coupling.attributes` still uses the full input root for EM.
Existing configurations and their checkpoint identity retain that behavior.
New selections are included in checkpoint parameters and saved EM mesh identity.
No device source kernel or state layout changed; this work changes host startup
and which cells feed the existing exchange.

Fluid extraction assigns a single explicit name to unlabeled new cuts. Distinct
physical face labels can instead be retained as native interior boundary elements
in the root; see [physical surface tests](physical-fluid-surfaces.md). A production PX conforming exterior
mesh and fixed-current/fixed-power cutoff studies follow that work. Neither is
established by this small closed-chamber test.

See [retaining physical surfaces in the root](physical-fluid-surfaces.md) for separate labels, curved geometry and EM-boundary separation.
