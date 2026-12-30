# Optional Hegel hot start for the full PX mesh

This example imports a supplied Hegel CGNS solution onto the actual curved PX
fluid DG nodes. It can shorten development startup, but the imported field is
not a converged solution for Theseus's geometry, boundaries or EM model.
The initializer is used only when `initial_conditions.sampled_state` is selected.
Existing constant, profile and checkpoint initialization remain available.

Build `theseus`, `px_coupling_mesh` and `initial_state_nodes`. To prepare both
choices from the supplied snapshot:

```bash
python3 "$THESEUS_SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/HegelHotStart/prepare_case.py" \
  --build "$THESEUS_BUILD" --snapshot "$HEGEL_SNAPSHOT" \
  --database "$TPL_PATH/database" --initialization both --output "$PX_CASE_DIR"
```

The supplied source file is `flowfield_NS_LTE_0000019650.cgns`. Omit the snapshot
and use `--initialization resting` to prepare only resting gas; this is the
preparation script's default. `--fluid-mesh` selects another compatible fluid
mesh. Regenerate the samples after changing mesh, geometry, refinement or DG order.

Run one of the prepared configurations explicitly:

```bash
bash "$THESEUS_SOURCE/scripts/run_theseus.sh" -e "$THESEUS_BUILD/theseus" \
  -c "$PX_CASE_DIR/config-hegel.json" -o "$RUN_DIR" -p 2 -r cuda -P -R -k
# Alternatively select config-resting.json.
```

The Hegel option enables80kW EM coupling with CPU Flux workers. The resting option
uses finite10kPa/300K gas at zero velocity and leaves EM off: the stationary LTE
model does not describe electrical breakdown/ignition from cold gas.

## Mapping and treatment

All eight source zones are considered, with axial shift -0.4m. Cell-centered
fields interpolate through physical center coordinates, including graded and
curved grids. Boundary half-cell strips retain the nearest center-boundary trace;
radial velocity has odd parity at the axis. There is no extrapolation outside
source geometry beyond the declared coordinate roundoff tolerance. Uncovered
torch points fail instead of silently receiving cold gas.

`mapping.json` contains editable adaptation settings. Chamber flow below0.25m/s
is made resting, transitioning smoothly to retained flow at1m/s. Velocity tapers
to zero near target solid walls (5mm chamber,0.1mm torch). Source data end at
z=0.65m; a50mm downstream transition joins them to resting10kPa/300K background.
No chamber-only Theseus solution is merged. `adapt_velocity=false` disables weak/
wall velocity modification; the explicit coverage/background policy remains.

The default thermodynamic pair is pressure/temperature; density and conserved
energy come from the selected Theseus LTE model, including meridional kinetic
energy. Interpolated Hegel density is retained in the audit for comparison, not
used as a third independent thermodynamic constraint. Select
`density_temperature` to preserve interpolated density/temperature instead.
Swirl is omitted in this four-equation, swirl-free solver. The mapping is not a
conservative transfer of Hegel cell averages.

## Development boundaries and results

Solid walls use existing300K no-slip traces; the outlet uses the existing10kPa
characteristic pressure boundary. Feed faces remain closed pending injection
boundary development. No imposed chamber-side entrainment boundary is imported.
The32-step example is a short torch-on development case, not a physical steady run.

`mapping-report.json` and `mapping-audit.json` record coverage and modifications.
`tools/check_sampled_initialization.py` checks actual initial output against input
samples. `tools/plot_hegel_initial_state.py` compares source, adapted and actual
fields. The batch script `scripts/test-hegel-px-initialization.sbatch` checks actual
CUDA fluid/CPU worker placement, initialization and four refreshes.

Tests: `HegelInterpolationTests` covers graded/curved interpolation, source holes,
background blending, weak/wall velocity and axis parity; `PhysicalStateConversionTests`
checks CPG/LTE conserved conversion and missing samples; `SampledInitializationReaderTests`
rejects wrong output values. The normal axisymmetric suite also includes the
sampled-initialization executable/restart test, without needing the colleague's
external CGNS file. Checkpoints retain conserved state and do not require the
original initialization file on restart.
