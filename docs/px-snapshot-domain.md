# PX source sensitivity to EM domain size and resolution

**Running this investigation:** physical campaigns are now separate from the
regression framework. Use the [standalone research commands](../studies/px-em/README.md).
Historical test counts below describe recorded executions, not current CTest entries.


**At the fixed 80 kW operating point, a 0.4 m-radius EM box agrees with the much
larger comparison box within 1% for heating and both force components. The legacy
0.2 m-radius box does not.** Radius 0.4 m with the legacy axial limits is a
candidate that also passes the farther 1.2 m reference check. This supports its
use for the tested frozen state and source window without resolved hardware shielding.

All EM solves converged. Across the two phases, **36 checks pass, one fails and
none are blocked**. The failing `PXSnapshotDomainCompare` correctly reports that
the legacy box misses the unchanged 1% boundary-insensitivity goal. It is a
physical-domain finding, not a linear-solver failure. No tolerances were changed.
The continuation took 37 min 57 s; no simulation from this run remains active.

## Which boundary matters?

These are volume-weighted spatial source differences at the same 80 kW, measured
on the same physical source points and refined source-region cells.

| Change from the legacy box | Heating | Axial force | Radial force |
|---|---:|---:|---:|
| Radius 0.2 → 0.4 m | 0.9128% | **3.0517%** | 0.8789% |
| Upstream end −0.5 → −0.7 m | 0.00465% | 0.02686% | 0.00430% |
| Downstream end 0.05 → 0.15 m | 0.00276% | 0.00431% | 0.00257% |
| All boundaries to the larger box | **1.1219%** | **3.7815%** | **1.0807%** |

The dominant sensitivity is radial. Moving either axial end alone has a much
smaller effect in this frozen state.

## Does the moderate box agree with the larger one?

The direct comparison uses these actual domains:

- **Candidate:** r ≤ 0.4 m, z = [−0.5, 0.05] m.
- **Larger reference:** r ≤ 0.8 m, z = [−0.9, 0.3] m.

| Candidate → larger reference, fixed 80 kW | Source-distribution change | 1% goal |
|---|---:|---|
| Heating | **0.2089%** | Below |
| Axial force | **0.7395%** | Below |
| Radial force | **0.2013%** | Below |

![Boundary sensitivity and direct candidate-versus-reference comparison](assets/em-power-source/px-domain-selection.png)

These are directly calculated field differences, not differences between norm
magnitudes. Agreement with one finite reference box is not an absolute error
bound. The next extent check should move that reference farther out and compare
both it and the candidate against the new result.

At **fixed coil current**, the candidate-to-reference changes are 0.6372% heating,
1.2018% axial force and 0.6261% radial force. The axial force exceeds 1% in that
mode. The candidate above applies to fixed absorbed power, as used
by the current Theseus coupling configuration.

## Is mesh resolution driving these changes?

- Coarse-to-refined interior changes in the larger box are 1.027% heating,
  2.273% axial force and 1.104% radial force. Keep the refined interior rather
  than treating the roughly 43k-cell interior as sufficient.
- The separate prior unchanged-legacy-box refinement from 173,560 to 694,240
  cells changes heating 0.01875%, axial force 0.16054% and radial force 0.03570%.
- The measured boundary effect changes by at most 0.0585% in the fixed-power
  source components between the two interior resolutions.
- Refining only the larger box's graded exterior changes fixed-power heating by
  **0.0000492%**, axial force by **0.0001664%**, and radial force by **0.0000473%**.
  Exterior resolution is already much less influential than boundary placement.

The practical candidate uses the 173,560-cell source/interior mesh with a small
number of graded exterior cells, with EM order p=2. The full 0.8 m comparison has
177,129 cells; its exterior-refined control has 180,852. The 694k-cell reference
was not repeated in this campaign. Fluid p=3 remains the intended separate choice.

The same-case serial/two-rank comparison on the coarse combined mesh passes;
the largest relative field/source/scalar discrepancy is **4.18e-13**, below the
unchanged 1e-8 MPI-agreement requirement. Conductivity-projection and exterior
resolution checks pass.

## Where do the sources change?

![Actual spatial source differences, expanded minus legacy](assets/em-power-source/px-snapshot-domain-source-differences.png)

Rows show heating, axial force and radial force. Each color scale is the signed
change divided by that source's legacy peak, expressed as a percentage. Radial
and combined expansions change the distributions in the active torch region;
axial-only changes are small on these scales. These maps are not the volume-L2
acceptance metric and do not give pointwise relative-error bounds.

![Axial heating and signed-force profiles from converged fields](assets/em-power-source/px-snapshot-domain-sources.png)

[Complete measured comparisons](px-snapshot-domain-results.json) retain fixed
current and fixed power, each force component, resolution stability, exterior
refinement and MPI results. The failed legacy-box assertion remains a failure.

## Farther reference is now running

The new boundary is at r=1.2 m, z=[−1.3,0.7] m. Its 178,592-cell mesh passes
the geometry audit and preserves the original interior. Six preflight checks
pass; the physical solve and dedicated fixed-80 kW source comparison are running.
[Acceptance criteria, test inventory and plot procedure](px-far-reference.md).

## Scope and next decision

This uses the frozen LTE conductivity snapshot and the current conducting/source
window. The physical geometry, coils and source-region cells stay fixed while
the artificial EM boundary moves. A full PX domain choice also needs to cover
relevant conductive fluid outside that window and representative operating
states. The completed farther-out reference check confirms that the 0.4 m choice
stays within the 1% fixed-power goal for this model.
The full software suite remains deferred.

## Compared domains and cost

Coordinates are relative to the chamber entrance; all lengths are meters.

| Case | Upstream z | Downstream z | Outer radius |
|---|---:|---:|---:|
| Legacy | -0.5 | +0.05 | 0.2 |
| Radial only | -0.5 | +0.05 | 0.4 |
| Upstream only | -0.7 | +0.05 | 0.2 |
| Downstream only | -0.5 | +0.15 | 0.2 |
| Combined broad comparison | -0.9 | +0.3 | 0.8 |

Each comparison runs with both the43,390-cell and173,560-cell original interiors.
The original cells are bitwise preserved after writing/reading the extended mesh.
At the coarse level the added exterior counts are500,405,448 and1,823 cells for
radial/upstream/downstream/combined cases. This adds coarse exterior cells rather
than uniformly refining a larger domain. The694k reference is not rerun here.
The173k interior agreed with that reference in80kW heat/force to0.01875%/0.03657%.

Grading starts at nominal0.02m and grows by1.5; widths are scaled together to fit
the requested boundary exactly. A second combined-domain case uses nominal0.01m
and growthsqrt(1.5) at the same173k interior to check exterior resolution. Settings,
cases and comparison pairs live in the `em.domain_study` section of
`CouplingDomain/snapshot-study.json`. Source/order/power/solver settings retain
the established snapshot study and adjacent operating configuration.

## Measurements and expected outcomes

Every case solves actual fixed-current and fixed80kW excitation. It retains the
same36,000 physical points and volume weights inside the conducting region. The
primary measurements are physical-volume L2 changes in heating and each signed
force component at80kW. E/B, required current and fixed-current power/source
changes are supporting measurements, retained without hiding normalization effects.

For each boundary change the report contains:

- Source/field/scalar changes using the original interior and using the refined
  interior separately.
- Resolution stability of the boundary effect:
  `L2[(expanded_coarse-base_coarse)-(expanded_fine-base_fine)] / L2(expanded_fine)`.
  This subtracts common interior error instead of mistaking it for a boundary effect.
- The same comparison for required current or fixed-current power as a scalar.
- Material projection error, plus the separate exterior-grading and expanded-domain
  MPI checks.

The fixed80kW heat/force goal is1%. The overall comparison also requires the
supporting final-resolution field/scalar changes and resolution stability≤1%,
exterior-grading changes≤1%, final material projection≤1% and MPI agreement≤1e-8.
Each solve retains power-budget1e-8, amplitude-scaling1e-10 and physical-position
1e-12m checks. Failures write the measured JSON and fail normally. A failed mesh/
grading stability check makes the boundary conclusion inconclusive; it does not
by itself prove the legacy extent inadequate. A separate `source_goal_status`
identifies whether the actual fixed-power heat/force differences meet1%.

Plots show each boundary's measured source change against1%, resolution stability,
actual domain outlines and axial source profiles. Near-overlapping profiles do not
replace the physical volume norms. Source profiles integrate whole original axial
cells, avoiding arbitrary-bin quadrature aliasing.

## Build and run only this study

Use the shared dependencies/Python and configure the actual inputs as described in
[the snapshot EM setup](px-snapshot-em.md#build-tests-and-outputs). Build
`px_snapshot_conductivity` and `px_snapshot_em`, then run:

Use the standalone campaign recipe for setup, MPI solves and comparisons.


The physical campaign is not registered with CTest. The standalone recipe keeps
preparation, solves, comparison and plotting explicit, and retains all nonzero
step exits. Inspect its case list before launching: the complete frozen campaign
also includes the 694k-cell resolution reference and farther-domain check.
Local Debug timings are not production or GPU performance measurements.

`interior.mesh` (unaltered baseline), `mesh.mesh`, `exterior-report.json`, MFEM
`geometry-audit.json`, cached probes and actual solve data. The audit requires
unchanged original cell/vertex/material IDs, positive Jacobians and connectivity.
The extrusion also checks exact boundary-edge incidence and rectangle coverage.
Top-level `domain-comparison.json` contains all measurements and pass/fail decisions.
Analysis is separate:

```bash
"$PYTHON" SOURCE/tools/plot_px_snapshot_domain.py \
  --directory BUILD/tests/px-snapshot-em \
  --study SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/snapshot-study.json \
  --material BUILD/tests/px-snapshot/material.json --output PLOTS
```

For an incomplete campaign, append `--partial` to the plotting command. It uses
only converged case data, labels missing comparisons and writes a separate
`domain-partial-comparison.json` marked INCOMPLETE. It does not manufacture the
missing official comparison or turn blocked tests into passes. Linear solve
metadata are now written before convergence rejection, including actual residuals,
iteration count, configured tolerances and the iteration budget. That budget is
explicit as `em.maximum_iterations` in the same study JSON.

## What this comparison establishes

This freezes the actual LTE thermodynamic field inside the legacy conductivity/
exchange cylinder, with the legacy1e-6S/m background elsewhere, to isolate field-
boundary effects. It does not test whether that conductivity/exchange window itself
omits relevant hot downstream plasma. A full coupled PX domain choice also needs
representative-state coverage and a check of omitted sources outside that window.
Those questions are distinct from moving the artificial field boundary at fixed
material. The study does not move hardware walls or the fluid mesh, implement
injection BCs, or claim physical operating-state validation.

The [farther-reference results and plots](px-far-reference.md) give the completed
measurements. [Hardware shielding](px-shielding.md) could change the physical
problem; its actual geometry and electrical properties have not been established.
