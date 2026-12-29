# PX electromagnetic resolution and domain-extent checks

**Running this investigation:** physical campaigns are now separate from the
regression framework. Use the [standalone research commands](../studies/px-em/README.md).
Historical test counts below describe recorded executions, not current CTest entries.


**All 40 focused checks pass. Enlarging the requested radius from 0.6 to 0.8 m
changes fixed-current deposited power by 0.08960%, below the unchanged 1% goal.**
Every other field/source/current change in that pair also passes. The 0.8 m case
is a suitable radial setting for the next combined-extent check with this
controlled conductor. Combined extents and resolution at the larger domain still
need testing before choosing the production mesh.

This study keeps the **coarse 3,966-cell cubic fluid mesh fixed**. It varies the
EM exterior and samples the same 600 conducting fluid cells in every solve.
Conductivity is prescribed at 5 S/m there and zero elsewhere. These are numerical
checks, not physical validation of an operating PX plasma.

## How the larger radii compare

At fixed -1000 A, power should settle as the artificial boundary moves outward.
At fixed 80 kW, the required current and the fields/source distributions should
settle. Every final-pair relative change must be no more than 1%.

| Requested radius pair [m] | Fixed-current power change | Largest change across all measured quantities | Meets 1% |
|---|---:|---:|---|
| 0.2 → 0.3 | 5.40229% | 5.40229% | FAIL |
| 0.3 → 0.4 | 1.08387% | 1.08387% | FAIL |
| 0.4 → 0.6 | 0.60937% | 0.60937% | PASS |
| **0.6 → 0.8** | **0.08960%** | **0.08960%** | **PASS — final acceptance pair** |

The earlier failures remain visible; they do not describe the larger domain.
The first three requested radii snap to existing panel vertices: actual radii
0.191796882, 0.298519724 and 0.387736047 m. The larger exterior radii are exactly
0.6 and 0.8 m. Both join the chamber wall at (z,r)=(0.135740808,0.538671588) m;
the actual EM downstream cell boundary reaches about z=0.1425 m. Thus the
0.6-to-0.8 m pair uses the same wall join and fluid selection. The 0.4-to-0.6 m
step also changes how the exterior closes around the chamber.

![Every measured radial comparison against the unchanged 1% goal](assets/em-power-source/px-em-study-radius.png)

Each curve is the measured change between the two requested radii on the x-axis.
The dashed line is the 1% maximum. On the left, current stays fixed and deposited
power can change. On the right, deposited power stays at 80 kW and current can
change. The earlier 0.3-to-0.4 m power failure remains above the line; all curves
for the final 0.6-to-0.8 m pair are below it.

| Quantity | Radius 0.6 m | Radius 0.8 m |
|---|---:|---:|
| Deposited power at -1000 A | 66,460.930 W | 66,520.529 W |
| Current magnitude for 80 kW | 1,097.139 A | 1,096.648 A |

| Final radial field/source comparison | Fixed current | Fixed power |
|---|---:|---:|
| Complex electric field E | 0.05338% | 0.02902% |
| Complex magnetic field B | 0.05069% | 0.03035% |
| Heating distribution | 0.07738% | 0.02104% |
| Lorentz-force distribution | 0.07902% | 0.01871% |
| Power / current scalar | 0.08960% power | 0.04483% current |

Field/source changes use physical-volume-weighted L2 differences in the same
conducting cells. They measure the distribution, not only its integral. Every
entry must be at most 1%.

## Other checks and expected results

| Sequence | Final comparison | Largest measured change | Required | Result |
|---|---|---:|---:|---|
| Exterior resolution | spacing 0.005 → 0.0025 m, radius 0.3 m | 0.272111% (force) | ≤1% | PASS |
| Radial extent | radius 0.6 → 0.8 m | 0.089595% (power) | ≤1% | PASS |
| Upstream extent | -0.7 → -0.9 m, radius 0.3 m | 0.0003795% (power) | ≤1% | PASS |
| Downstream extent | 0.15 → 0.3 m, radius 0.3 m | 0.0119678% (E) | ≤1% | PASS |

![Actual final-pair changes for all fields and source quantities](assets/em-power-source/px-em-study-convergence.png)

The matrix plots solver differences against the 1% requirement. All final-pair
cells pass. It does not claim that earlier smaller domains pass, or that changing
several extent settings together has already been checked.

All mesh generations and geometry audits pass: positive sampled curved Jacobians,
connected domains, coil containment, unchanged fluid geometry (zero measured
position error), and unchanged physical labels/areas/normals. All solves pass
source/reported/target-power checks at 1e-8, amplitude scaling at 1e-10, fixed
conductor support and exactly zero inactive-cell sources. The serial/two-rank
comparison has maximum relative difference 7.37e-13 against its 1e-8 limit.
No tests failed, were skipped or were blocked in this fresh 40-check run. It took
about 702 seconds on the local CPU. Implementation/test inputs match the recorded
source hashes; subsequent changes are result documentation/figures only. The full
suite remains deferred.

## Actual domains, power and heating profiles

![Actual fluid boundary and EM exterior at every radial setting](assets/em-power-source/px-em-study-domains.png)

Gray shows the same original fluid boundary in every panel. Blue shows the added
exterior boundary. For the two larger radii, the exterior continues above the
chamber wall. The remaining EM boundary includes the cell-aligned cut inside the
fluid; that internal cut is not drawn in this exterior-outline figure.

![Deposited power at fixed current and required current at fixed power](assets/em-power-source/px-em-study-budgets.png)

These bars show actual solved power at -1000 A and current magnitude needed for
80 kW. There is no requirement that fixed-current power equal 80 kW; the radial
change table tests whether it settles as the domain grows.

![Fixed-current axial heating profiles](assets/em-power-source/px-em-study-current-profiles.png)

![Fixed-power axial heating profiles](assets/em-power-source/px-em-study-power-profiles.png)

Profiles sum physical quadrature heat into the same axial bins and divide by bin
width. Their integrals are the solved deposited powers. The two largest-radius
curves nearly coincide. Acceptance uses the measured volume norms above; visually
overlapping curves alone are insufficient.

[Machine-readable measured comparisons](px-em-study-results.json) retain all
adjacent-pair and MPI metrics. No tolerance or assertion was weakened.

## Mesh-generation failure and correction

The first extended run had 33 passes, 2 setup failures and 5 blocked checks.
The triangulator failed to preserve long physical boundary edges; the generator
rejected its mesh before assembly or solving. Added interior points now leave
the diameter disk of each fixed physical edge empty. Boundary vertices and cubic
fluid traces are unchanged. Near-wall exterior resolution also depends on the
fixed fluid-edge length, as well as requested bulk spacing. The fresh run above
rechecks every study root and solve after this point-placement change. The prior
failure logs and geometry diagnostic remain retained separately.

## One configuration file

`TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/em-study.json`
contains the mesh cases, comparison sequences, material profile, current,
sampling orders and acceptance values. The operating coil/frequency/target and
linear-solver tolerances come from the adjacent `config-startup.json`.

The controlled conductor is 5 S/m in original fluid cells whose centers lie in
z=[-0.30832,-0.02381535] m and r<0.05 m, and zero elsewhere. These axial endpoints
follow the reference script's torch region after the -0.4 m shift. Conductivity
is constant within each selected cell. Moving an EM cut must not add or remove a
conducting cell; every solve checks that requirement. This profile supports a
numerical truncation study and does not prescribe the final LTE operating state.

The current configuration has eleven unique roots:

| Sequence | Changed parameter | First / middle / final setting | Other settings |
|---|---|---|---|
| Resolution | Exterior spacing [m] | 0.01 / 0.005 / 0.0025 | left -0.7 m, radius 0.3 m, downstream 0.15 m |
| Radius | Requested radius [m] | 0.2 / 0.3 / 0.4 / 0.6 / 0.8 | spacing 0.005 m, left -0.7 m, downstream 0.15 m |
| Upstream | Left extent [m] | -0.5 / -0.7 / -0.9 | spacing 0.005 m, radius 0.3 m, downstream 0.15 m |
| Downstream | Requested fluid cut [m] | 0.05 / 0.15 / 0.3 | spacing 0.005 m, radius 0.3 m, left -0.7 m |

The common middle case is called `reference`. Each generation report records the
actual exterior radius, fluid boundary join and cell-aligned selection, rather
than assuming the requested cut is exact. The join follows the first radial or
downstream cut encountered along the non-axis fluid boundary. It snaps to an
existing vertex to preserve the cubic fluid geometry. When the downstream cut
is encountered first, the exterior continues above the chamber wall to the
requested radius. Physical fluid cells and geometry remain unchanged.

## Required outcomes

At each root, the solver runs both actual excitation modes using the same
reference current. The configured current is initially -1000 A; its sign follows
the phasor convention. The fixed-power target comes from the operating case,
initially 80 kW. Each solve requires:

- Convergence using the configured linear-solver criteria.
- Source sum / reported power agreement within relative `1e-8`, and fixed-power
  target agreement at the same limit.
- Exactly zero heat and both forces in every inactive fluid cell.
- Identical original conducting cell IDs and physical sampling positions across
  cases (position tolerance `1e-12` m), with matching volume weights.
- Fixed-current/fixed-power fields scaling with current amplitude, sources scaling
  with its square, within `1e-10` after division by `1+abs(expected value)`.

Physical samples use the same reference quadrature points in each original cell,
with `2*pi*r*Jacobian*quadrature_weight`. For each field, the relative change is

`L2(earlier - later) / L2(later)`,

using those physical volume weights. Complex E includes real/imaginary parts;
complex B includes both components and both parts. Force includes both signed
components. Heating is the physical source, not the interpolated plotting field.

The convergence test compares the **last two cases** of each sequence. For the
extended radial study these are 0.6 and 0.8 m. All earlier comparisons, including
the failed 0.3-to-0.4 m pair, remain in the data and radial progress plot.
Every measured E/B/heating/force change, fixed-current power change and fixed-power
current change must be at most **1%**. Earlier changes are retained as coarse
diagnostics. A pass supports the final case at this screening goal; it does not
make the first/coarse case converged or establish the fluid discretization error.
Combined extent effects and a physical conductivity/temperature seed require
subsequent checks.

A separate two-rank solve repeats the configured MPI control case and compares
physical fields, sources, power and current with its serial result at `1e-8`.
It uses the same geometry/sample requirements. This checks finite-precision
partition agreement, not byte identity of iterative solver output.

## Build and run

Configure the [PX domain tools](px-coupling-domain.md) with
`THESEUS_TEST_FLUX_COUPLING=ON`, then:

See the standalone research recipe for current configure/build/run commands.

The standalone script generates each root independently, solves the cases and
runs the unchanged comparisons. Failed steps retain nonzero exit codes; missing
outputs cannot manufacture a passing result. Use the documented MPI launcher and
retain the logs. The full central suite exercises only the small helper regressions.

To generate selected roots directly, without solving:

```bash
"$PYTHON" "$SOURCE/tools/prepare_px_em_study.py" \
  --source "$SOURCE" --mesh-tool "$BUILD/px_coupling_mesh" \
  --study "$SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/em-study.json" \
  --output "$RESULTS" --case reference
```

Omit `--case` to generate the complete matrix. Study settings are visible choices;
changing them does not require changing checker literals. The campaign reads the case IDs from that file at execution time.

## Data and plots

New outputs are under the selected campaign output directory, one folder per case.
The original recorded runs used `BUILD/tests/px-em-study/<case>/`. Generation reports record
actual geometry and hashes. `solution/summary.json` reports solve checks, active
cell count, power/current, iterations and amplitude/position errors.
`current-rank-N.samples` and `power-rank-N.samples` contain a JSON header followed
by a float64 matrix. The header declares endianness, row count and columns:

| Columns | Meaning / units |
|---|---|
| element, point | Original fluid cell ID and reference-rule point index |
| z, r | Physical coordinates [m] |
| weight | Physical volume weight [m³], including `2*pi*r` |
| Er, Ei | Peak complex azimuthal E [V/m] |
| Bzr, Brr, Bzi, Bri | Complex magnetic components [T] |
| Q | Electrical deposition [W/m³] |
| fz, fr | Lorentz force density [N/m³] |

The reader validates file size, finite data, positive volume weights and unique
sample IDs, then orders samples by original cell/point. Independent synthetic
tests check exact norms, malformed input and rejection of a redistributed heating
field even when total heat is preserved.

`comparison.json` records every adjacent pair for every sequence, the final-pair
acceptance decision and the MPI control. Failed goals are ordinary test failures;
their measured values remain in that file. To plot them:

```bash
"$PYTHON" "$SOURCE/tools/plot_px_em_study.py" \
  --directory "$BUILD/tests/px-em-study" \
  --study "$SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/em-study.json" \
  --output "$PLOTS"
```

This writes actual fixed-current power/fixed-power current, final-pair changes
against the acceptance goal, and axial heating profiles for each sequence/mode.
The profile bins sum actual quadrature heat by axial position and divide by bin
width. Missing cases are labeled explicitly. A `solve_checks=PASS` in one case
reports only its budget/support/scaling checks; use the comparison result to
assess convergence.

Injection BC implementation, physical inlet/outlet flow verification and an
operating LTE seed remain required before physical powered-PX predictions.

The extended study also produces `px-em-study-radius.png`, which shows every
radial step and the 1% goal, and `px-em-study-domains.png`, which shows the actual
fluid and exterior boundary outlines. `PXExteriorGeometryTests` checks synthetic
panel/wall attachment and rejects invalid cuts. Each `PXEMStudyGeometry_<case>`
uses the existing domain audit to check connectivity, coil containment, positive
curved Jacobians, unchanged fluid geometry, physical labels/areas/normals and
conservative source delivery. Its uniform audit conductivity is separate from the
fixed-conductor profile used for convergence.
