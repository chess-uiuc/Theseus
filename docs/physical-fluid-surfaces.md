# Retain physical fluid surfaces inside the geometric root

**MFEM-native interior surface tags preserve distinct fluid boundary labels.**
Keep the physical fluid boundary segments and their named attributes when adding
EM exterior cells. MFEM's domain extraction recovers those faces as fluid
boundaries, including faces on MPI interfaces. No separate coordinate search or
face-label sidecar is needed. The corrected Flux solver ignores the markers when
they are internal to its own domain.

## Mesh construction and input

The root file contains ordinary volume cells plus labeled segment boundary
elements, including segments internal to the root. Each segment uses the same
vertex IDs as the adjacent volume faces. Retain its physical numeric attribute
and boundary attribute-set name. Native `.mesh` files carry curved nodes and
named groups together. Do not delete these segments when creating the exterior.

For example, the supplied verification roots use fluid attributes 2/3 and EM
attributes 1/2. The fluid's four surfaces are Inlet=9, Outlet=10, InnerWall=11 and
OuterWall=12. Their names are metadata; this closed verification case deliberately
assigns slip conditions to all four. They are not physical injection/outflow models.

```json
{
  "fluid_domain": {"attributes": [2, 3]},
  "em_coupling": {"attributes": [1, 2]},
  "conditions": {"boundary_conditions": {
    "Inlet": {"type": "slip"}, "Outlet": {"type": "slip"},
    "InnerWall": {"type": "slip"}, "OuterWall": {"type": "slip"}
  }}
}
```

This excerpt omits the other required runtime/coil/table fields. With every fluid
surface already labeled, `cut_boundary_name` is unnecessary. An unlabeled newly
exposed fluid face still needs that explicit fallback name and its boundary
condition. The EM truncation boundary is generated only in the EM submesh.
It must not be stored as a fluid boundary inside the fluid region.

![Retained physical surfaces and the independent EM cut](assets/em-power-source/physical-fluid-surfaces-geometry.png)

## Physical boundary checks

The fluid is the annulus between reference radii 0.01/0.02 m and axial positions
0.025/0.175 m. The curved root uses `r=s*(1+0.08*(z/0.2)^3)`, stored as cubic
geometry. Tests use straight/cubic roots, no refinement/one uniform refinement,
one/two ranks and two ownership layouts, including the physical inlet on an MPI
interface. Each case must retain exactly the four physical boundary groups.

Inlet/outlet area expectations come from the exact annular formula at their
axial positions. Wall expectations integrate the analytic curve's revolved area
with independent composite Simpson quadrature. Mesh surface quadrature and
outward normals must agree within `1e-10`. Across 64 recorded surface rows,
maximum relative area error is `7.78e-15`; maximum `abs(1-n_actual dot n_exact)`
is `4.45e-16`.

![Expected and actual surface areas, with every error compared with its failure limit](assets/em-power-source/physical-fluid-surfaces-areas.png)

## Actual curved DG source exchange

The normal executable uses the retained labels, P3 fluid DG with LTE-compatible
LFR, LTE air11 initially at 6000 K and an order-3 Flux coil solve at 450 kHz.
There are twelve fluid cells, six shared with the EM mesh and six fluid-only.
The prescribed shared-region power is 20 W. Six shared Q1 material cells require
24 LTE conductivity samples; exterior material is supplied separately.

The test independently integrates saved conservative states and held physical
source rates using the analytic curved map at four-point GLL nodes. Expected
whole-fluid total-energy gain is `20 W * time`, because all four named boundaries
are slip walls. Source power must agree to relative `1e-10`; energy gain must
agree within `1e-9 J + 1e-8*abs(expected gain)`. The absolute term accounts for
subtracting the initial stored energy. Fluid-only power and both force components
must be exactly zero. Straight serial, cubic serial and cubic two-rank checks pass.

Maximum power error is `6.04e-14 W`; maximum energy-gain error is `1.60e-12 J`.
All fluid-only EM source values are exactly zero. Curved restarts at step 3
reproduce subsequent fluid states and held EM sources byte for byte, with the
same refresh history. Refreshes occur at times 0 and 2^-20 s during eight
steps of length 2^-22 s.

![Actual straight/cubic DG energy gain and errors against acceptance limits](assets/em-power-source/physical-fluid-surfaces-runtime.png)

The new checks expect no failures. All 15 selected Theseus CTests and four runtime/restart integration scripts
pass, along with 23 selected Flux regressions. Results match the recorded source
snapshots. No full-suite pass is claimed for this new source. The Flux interior-marker regression originally crashed; its
correction and separate EM invariance plot are in the Flux package report.

## Reproduce

With the installed corrected Flux package, configure as described in
[runtime Flux](runtime-flux.md), enabling `THESEUS_TEST_FLUX_COUPLING=ON` for the
optional mesh tests:

```bash
cmake --build BUILD --target physical_fluid_surfaces_tests theseus --parallel 2
ctest --test-dir BUILD --output-on-failure -R '^PhysicalFluidSurfaces_[12]Rank$'
cd RESULTS_DIRECTORY
"$PYTHON" "$SOURCE/tests/flux_curved_surfaces_integration_test.py" \
  --source "$SOURCE" --executable "$BUILD/theseus" \
  --database "$DEPENDENCY_PREFIX/database" --device cpu
```

Use absolute paths and the documented Python environment. Integration launches
through `run_theseus.sh`; the central runner registers it once as
`integration-flux-curved-surfaces`. The fixture-generating C++ test writes native
straight/curved root files and `physical-surfaces.csv` in each rank-count directory.
The committed fixtures under `tests/fixtures/coupling` were generated by its `Root`
function. Actual runtime configurations, logs and checkpoints are retained in the
printed output directory; the summary is `flux-curved-surfaces-results.json`.

## Next step

Construct the conforming PX root with the existing full-device fluid geometry
and an EM exterior, retaining the real physical faces and names in this form.
The verification annulus is not that PX mesh. Agree mesh-generator ownership with
the PX boundary work, audit actual labels/areas, then measure EM cutoff convergence
at fixed coil current and fixed deposited power.
