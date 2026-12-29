# PX source sensitivity on the legacy EM domain

**Running this investigation:** physical campaigns are now separate from the
regression framework. Use the [standalone research commands](../studies/px-em/README.md).
Historical test counts below describe recorded executions, not current CTest entries.


This test first separates EM mesh error from domain-boundary sensitivity. It uses
the original legacy EM domain with the checked conductivity field from the actual
LTE torch snapshot. The original43,390-cell mesh is compared with one uniform
refinement (173,560 cells). Geometry, domain boundaries, material field and coil
operating inputs remain fixed. The first mesh-pair result fails the1% goal, but the next pair passes, as reported
below; no domain adequacy conclusion follows.

The coil/frequency/order/target and solver criteria come from
`CouplingDomain/config-startup.json`'s EM section. The full fluid configuration in
that file is not run. `CouplingDomain/snapshot-study.json` has material settings
and an `em` section for mesh cases, current, source quadrature and acceptance
limits. Use production element-local material and physical source evaluation.
The legacy conductivity smoothing is not used in this baseline; it would be a
separate numerical-method comparison.

The source cylinder is exactly the supplied torch field extent. The original
legacy mesh has9,000 cells covering that cylinder, without cut-crossing elements.
Those elements are tagged1; the remaining EM elements are tagged2 and have the
legacy background conductivity1e-6S/m. Conductivity traces follow element tags.
The material grid from the verified snapshot is held fixed in physical space.
Refinement changes only the EM approximation, not the reference material.

MFEM reads/refines the source mesh and exports its actual vertex/cell ordering.
VTK locates the same36,000 physical quadrature points and caches each cell ID and
reference coordinate. The solve verifies each mapped physical position to1e-12m;
there is no nearest-point substitution. Samples retain source-cell/quadrature IDs
and physical volume weights. MPI uses the same serial mapping and verifies its
physical positions after partitioning.

## Measured result: the two finest meshes meet the1% goal

**All17 focused checks pass.** From173,560 to694,240 cells, fixed80kW heating
changes0.01875% and force changes0.03657%, both below1%. The largest change across
all tested quantities is0.07216% (B). The173k mesh is a useful practical reference
for the next boundary-placement comparisons on this frozen PX state. This does
not establish that the physical EM domain is large enough; no boundary moved.

| Mesh pair | Fixed80kW heating change | Fixed80kW force change |1% requirement |
|---|---:|---:|---|
|43,390→173,560 cells|1.02503%|1.10710%|FAIL|
|173,560→694,240 cells|0.01875%|0.03657%|PASS|

The original failed pair remains explicit. Passing the finer pair does not turn
the original mesh's measured discrepancy into a pass. No criterion changed.

| Final mesh-pair change | Fixed current | Fixed80kW |
|---|---:|---:|
| Electric field |0.002512%|0.002914%|
| Magnetic field |0.072048%|0.072164%|
| Heating distribution |0.018890%|0.018747%|
| Force distribution |0.036384%|0.036574%|
| Power/current scalar |0.001919% power|0.0009594% current|

![Actual final mesh changes against the unchanged1% goal](assets/em-power-source/px-snapshot-em-mesh.png)

The dashed line is the acceptance limit. Every final-pair bar is below it. The
first mesh pair's failing values remain in the table and complete data.
At fixed-1000A, final refinement changes268,921.150→268,915.990W; current magnitude
for80kW changes545.421827→545.427060A.

![Actual source profiles on all three meshes](assets/em-power-source/px-snapshot-em-sources.png)

Profiles average complete original snapshot cells over radius and divide by their
exact axial cell width. The same physical Gauss samples and signed forces are
used. Original/refined/finer curves nearly overlap. Acceptance uses the full
physical-volume source norms, not profile appearance or fixed total power alone.

All actual solves, power budgets, scaling, material and MPI checks pass. Final
material projection L2 error is0.001539%; serial/MPI maximum relative difference
is3.39e-13. Maximum physical probe error on the finest mesh is1.67e-16m. All646
source/test/configuration hashes match the completed run before result updates.
[Complete measured metrics](px-snapshot-em-results.json).

The full focused run took25.25min; the694k case took19.16min, including two actual
single-rank Debug solves and physical-source checks. The173k case took4.07min.
These are correctness/reference timings, not optimized-production measurements.
The694k mesh is not proposed as the production mesh or a routine repeated test.

Next compare boundary placement with the original/plasma-and-coil cells retained
and only a coarse graded exterior added. Repeat at practical interior resolutions
to check stability of the boundary-induced source differences. No larger radius
is justified for PX by this resolution result alone. Full suite remains deferred.

## Expected results and normal failures

- Every linear solve must converge at the configured solver criteria.
- Integrated physical plasma heating must match reported power at relative1e-8;
  fixed-power solves must also achieve80kW at that limit.
- Fixed-current/fixed-power fields and sources must follow amplitude/squared-
  amplitude scaling at1e-10.
- Final mesh-pair physical L2 changes in complex E/B, heating and both force
  components, plus fixed-current power and fixed-power current, must be at most1%.
- Actual final-mesh conductivity projection must match the frozen material at
  physical L2 error at most1%, the existing material-interpolation goal.
- Two-rank versus one-rank control must agree within relative1e-8.

The comparison writes all measured metrics before returning a normal failing
status for any unmet requirement. A failed coarse/fine comparison means mesh
convergence is not yet established; it does not establish that the domain is too
small. Domain expansion follows the resolution study.

## Build, tests and outputs

Configure the supplied files as explicit paths using the same shared dependencies
and Python environment as the solver:

See the standalone research recipe for current configure/build/run commands.

Use the documented platform MPI launcher options. The standalone recipe checks
material preparation before EM setup, then records each solve/comparison exit.
Missing or failed output cannot be treated as a passing comparison. Independent
EM material/locator/comparator tests remain in the normal regression suite.

Outputs under `BUILD/tests/px-snapshot-em/` contain per-case mesh/geometry/probe
maps, `solution/summary.json` and current/power binary physical samples. The sample
format is documented in [the controlled EM study](px-em-convergence.md#data-and-plots),
with original snapshot cell IDs rather than Theseus fluid-cell IDs. The MPI control
uses `solution-mpi2/`. Top-level `comparison.json` records mesh/material/MPI checks.
Plot analysis is separate:

```bash
"$PYTHON" SOURCE/tools/plot_px_snapshot_em.py --directory BUILD/tests/px-snapshot-em \
  --study SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/snapshot-study.json \
  --material BUILD/tests/px-snapshot/material.json --output PLOTS
```

The plots show final mesh-pair changes versus the1% goal and actual axial heating/
force profiles for both excitation modes. Profiles retain signed force and use
physical sample weights. This freezes one representative LTE state; it does not
establish domain adequacy across the full evolving PX flow or validate hardware.
