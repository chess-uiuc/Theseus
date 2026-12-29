# PX fluid domain with a conforming EM exterior

**The coarse PX shared root is constructed and passes geometry and coupling checks.**
It retains all 3,966 original cubic fluid quadrilaterals and adds 3,440 exterior
triangles. Flux uses 4,813 cells: 1,373 shared fluid cells plus the exterior.
The other 2,593 fluid cells receive no EM source. The root has 7,406 cells.

![Constructed PX root and torch/coil detail](assets/em-power-source/px-coupling-domain.png)

Green cells are fluid shared with EM, orange cells are fluid-only, and blue cells
are the nonconducting exterior. Black crosses mark the three coil points from the
supplied launch script, using the chamber-relative -0.4 m axial shift. Red/orange
short surface segments mark the primary/secondary feeds. Mesh lines in this
figure connect cell corners; the stored and tested geometry is cubic.

## Geometry and material meaning

The input is the corrected coarse full-device fluid mesh, including the torch,
sheath, chamber, catch and outlet. Its SHA256 is
`69cfb21d1247b10790365b1ed088254e740c20a29bdd706d8cf481ce09c8ea7b`.
A copy is supplied in `TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain`.
The mesh recipe never remeshes or splits its fluid cells. Original fluid geometry
DOFs are copied exactly; new exterior cells share those curved edge traces.
Physical fluid surfaces remain native labeled boundary elements in the root.

| Volume attribute | Meaning | Used by |
|---|---|---|
| 1, FluidEM | Fluid inside the selected EM region | Theseus and Flux |
| 2, FluidOnly | Remaining fluid | Theseus |
| 3, EMExterior | Added nonconducting space | Flux |

Fluid extraction uses `[1,2]`; EM extraction uses `[1,3]`. Flux ignores fluid
surface markers that are internal to its own domain. All original physical names
and IDs remain intact; `EMOuter` labels the added outer boundary only.

The exterior surrounds the upstream torch and ends on an existing entrance-panel
vertex. Requesting radius 0.2 m selects a panel endpoint at
**r=0.191796881716 m**, avoiding a cut through a fluid face. The fluid part of the
EM selection follows existing cell faces near the requested downstream cut of
0.05 m. Dense sampling gives actual EM bounds approximately
**z=[-0.5,0.0475] m, r=[0,0.192924702] m**. Radius roundoff on the geometric axis is
below 2e-18 m. These extents are reported rather than treated as exactly 0.2/0.05 m.

This is an initial truncation choice. Fixed-current and fixed-power domain-size
studies must establish an adequate EM extent. The exterior is currently zero-
conductivity space, not resolved quartz, copper tube cross sections or other
solid materials. Coil sources remain three ring-current points.

## Build and construct

Use the documented shared Python environment (NumPy/VTK) and an installed Flux
with exterior-only boundary handling, built against the same MFEM as Theseus.
The recipe uses VTK already included in the declared Python requirements.
Set absolute paths for SOURCE, BUILD, DEPENDENCY_PREFIX, FLUX_CMAKE_DIRECTORY and
OUTPUT, then:

```bash
export PATH="/usr/bin:$PATH"
cmake -S "$SOURCE" -B "$BUILD" \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_COMPILER=/opt/homebrew/bin/mpicxx \
  -DCMAKE_C_COMPILER=/opt/homebrew/bin/mpicc \
  -DCMAKE_PREFIX_PATH="$DEPENDENCY_PREFIX" \
  -DPython3_EXECUTABLE="$PYTHON" \
  -DAXISYMMETRIC=ON -DTHESEUS_WITH_PLATO=ON \
  -DTHESEUS_WITH_FLUX=ON -DTHESEUS_TEST_FLUX_COUPLING=ON \
  -DFlux_DIR="$FLUX_CMAKE_DIRECTORY"
cmake --build "$BUILD" --target theseus px_coupling_mesh px_domain_verification --parallel 2
"$PYTHON" "$SOURCE/tools/build_px_coupling_domain.py" \
  --fluid-mesh "$SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/full-device-coarse-fluid-q3.mesh" \
  --mesh-tool "$BUILD/px_coupling_mesh" --output "$OUTPUT" \
  --left -0.5 --radius 0.2 --downstream 0.05 --spacing 0.01
```

The compiler wrappers shown are the local macOS recipe; use the documented
compatible wrappers for another platform. Configure its normal MPI launcher when
running tests. The generator writes `px-shared-root-q3.mesh`, `generation.json`,
`exterior.json` and `fluid-geometry.json`. Reports record actual panel snapping,
input/output hashes, selection sizes and VTK version. Geometry parameters are
visible command-line options, not hardcoded acceptance conditions.

The Python tool constructs a constrained exterior triangulation and checks every
boundary edge, manifold incidence, coverage area, used vertices and VTK diagnostics.
The MFEM tool assembles a mixed root and copies cubic fluid geometry, blending
boundary traces into adjacent exterior triangles. It rejects mismatched traces
or inverted sampled curved cells. Theseus startup accepts triangles only outside
the selected fluid domain; selecting a triangular fluid cell is still rejected.

## Verification and actual results

`PXDomainGeneration` generates the mesh from the supplied fluid input.
`PXDomain_1Rank` and `PXDomain_2Rank` then run the following checks:

- Both selected domains are connected, and every script coil point lies in the
  EM exterior.
- All 3,966 fluid cells retain their original physical geometry to `1e-12` m;
  measured maximum difference is **zero**.
- Physical surface names/IDs, revolved areas and outward normals are retained.
  Primary/secondary inlet areas also agree with their independent annular/slot
  dimension formulas to relative `1e-10`.
- Curved Jacobians are positive on a 25-point-per-direction grid, including edges
  and corners. Minimum sampled scaled Jacobian is **0.319762** in the unchanged
  fluid and **0.0270553** in the added exterior. Positivity establishes validity,
  not adequate resolution for an operating calculation.
- With artificial uniform fluid conductivity 5 S/m, exterior conductivity zero,
  and the deck's 2.1 MHz coils, the deposited source sum matches the requested
  80 kW within relative `1e-8`. Recorded serial/two-rank sums differ from 80 kW
  by less than `5e-10 W`. Fluid-only power and both forces are exactly zero.

![Inlet areas, power budget and geometry checks against their expectations](assets/em-power-source/px-coupling-domain-checks.png)

These checks pass on one and two ranks. The trial current belongs to the artificial
conductivity test; it is not a prediction of physical PX operating current.

The normal executable is tested separately by `integration-px-coupling-startup`.
It generates the same root, evaluates actual LTE air11 conductivity in the shared
cells and advances one P3 DG step on one/two ranks. The solve meets its requested
power, the saved state is finite, and fluid-only sources remain exactly zero.
This is a closed software check with Axis symmetry and slip conditions on every
other physical boundary, density 1 kg/m³ and temperature 6000 K. It is not an
injection/outlet operating case or a physical plasma-state validation.

All 18 affected CTests and all four integration checks pass on the current source,
including the older fluid-domain invalid-input check. That check caught a diagnostic
compatibility regression: nonconforming input remained rejected, but its expected
message had changed. Compatible wording was restored; the test and numerical
limits were unchanged. No failures are expected in these checks and none occur
in the fresh run. No current full-suite pass is claimed; previous full runs apply
to their recorded source revisions.

## Run or test the starter

All coil/power inputs and verification material/dimension expectations are in
`CouplingDomain/config-startup.json`. The generator does not change that file.
To run the complete one-step starter against a generated root:

```bash
cp "$SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/config-startup.json" "$OUTPUT/config-startup.json"
bash "$SOURCE/scripts/run_theseus.sh" -e "$BUILD/theseus" \
  -c "$OUTPUT/config-startup.json" -p 2 -r cpu
```

The case uses the database selected by the build; set `runTime.database_path` if
an explicit runtime override is needed. Read the verification purpose before
extending its duration or assigning physical interpretation to its state.

Run the registered geometry/exchange checks with:

```bash
ctest --test-dir "$BUILD" --output-on-failure -R '^PXDomain.*'
```

CTest fixtures run generation before the serial/MPI audits. Their output is under
`BUILD/tests/px-domain`. The normal-executable startup check is registered once in
the central runner when the axisymmetric executable has Flux enabled; it launches
Theseus through `run_theseus.sh` and retains logs/configurations/checkpoints.

## Next checks

Vary exterior spacing and EM extents separately. Compare fields, deposited-power
shape and current first at fixed coil current, then at fixed deposited power.
Keep the original fluid mesh fixed for domain-size comparisons and report every
actual cell-aligned cut. After an adequate extent is established, compare fluid
mesh levels, introduce the intended LTE seed and physical inlet/outlet conditions,
and assess material/radiation models separately.

For larger EM radii, the generator follows the non-axis fluid boundary until it
first meets the requested radial or downstream cut, then snaps that intersection
to an existing vertex. A radial intersection closes at its snapped radius. A
downstream intersection closes above the chamber wall at the requested radius.
This allows radii beyond the entrance panel while retaining the original cubic
fluid cells. `generation.json` records `actual_exterior_radius`,
`fluid_boundary_join_zr` and `join_cut`; the former panel-only
`snapped_panel_radius` field is replaced by those general geometry fields.

The exterior point cloud leaves the diameter disks of fixed physical boundary
edges empty of added interior points. This allows the triangulator to retain long
chamber-wall edges when the surrounding cloud is fine. Physical vertices and
cubic traces are unchanged. Requested spacing applies to the bulk exterior grid;
resolution immediately adjacent to a long fluid edge also depends on that fixed
edge length. Every physical edge must still be recovered exactly, with no
triangulator warnings, and all curved elements must have positive Jacobians.
