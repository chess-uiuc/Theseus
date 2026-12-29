# Shared-parent mesh and DG receiver results

**All 13 focused CPU tests pass on one/two ranks.** The mesh helper preserves the
fluid's element ownership and boundary names. A real coil refresh delivers its
power target even when one rank has no fluid cells. A separate DG test verifies
heating and force delivery when the fluid occupies only part of the EM parent.
The full suite has not been rerun.

## Geometry and coil power

The EM mesh covers z=0–0.10 m and r=0.01–0.02 m. Fluid occupies z=0–0.05 m.
The cut at z=0.05 m becomes the fluid's named outlet; it stays inside the EM mesh.
The inlet and inner/outer wall names retain their original attributes. The far
end of the EM mesh is excluded from the fluid's named groups.

The fluid volume must be pi*(0.02²−0.01²)*0.05 m³. Inlet and outlet areas must each
be pi*(0.02²−0.01²) m²; wall areas must be 2*pi*r*0.05 m². Volume and surface
checks pass with a relative limit of 1e-12. Maximum surface-area error is 1.11e-16.
Summed areas also check that MPI partition faces do not become extra fluid walls.

Two partitions are checked. A radial split gives both ranks fluid cells. An axial
split gives one rank all the fluid cells and the other only EM exterior cells.
Both are also run on one rank. Fluid conductivity is 5 S/m and exterior
conductivity is zero. Flux's normal coil solve is normalized to 0.02 W absorbed
in the fluid; the projected receiver power must match within 1e-10 relative.
Maximum power error is 1.89e-15. The empty-fluid rank publishes an empty source
packet successfully and participates in the collective refresh.

![Analytic boundary areas versus computed areas, and coil target versus delivered power](assets/em-power-source/shared-fluid-mesh.png)

Gray bars are analytic surface areas; circles and crosses are computed areas.
The power bars must meet the dashed 20 mW target. The two-rank axial case has one
empty-fluid rank. The helper also checks parent lifetime, local element mapping,
unchanged parent EM boundaries, whole-domain extraction and rejection of invalid
attributes, unnamed cuts and inconsistent selections/names across ranks.

## Actual DG heating and forces

`FluxDGSharedParent` extends the EM parent beyond the fluid, sets exterior
conductivity to zero, and uses the same fluid geometry, synthetic LTE table,
manufactured EM fields, RK4 steps and numerical limits as `FluxDGReceiver`.
Both original whole-parent DG cases remain registered and pass separately.
The [DG report](dg-receiver-results.md) describes the independent heating formula
and source-on/off checks used by both configurations.

| Quantity | Maximum relative error | Required maximum |
|---|---:|---:|
| Fluid total-energy gain versus EM power integral | 1.03e-12 | 1e-8 |
| Closed fluid mass | 8.63e-16 | 1e-8 |
| DG power increment versus donor integral | 1.18e-15 | 1e-8 |
| DG axial-force increment versus donor integral | 2.61e-11 | 1e-8 |
| DG radial-force increment versus donor integral | 3.36e-11 | 1e-8 |

![Expected heating and energy compared with computed DG results](assets/em-power-source/dg-shared-parent.png)

The uniform temperature curves are the independent finite-refresh formula;
circles are computed temperatures. The energy curve is the integrated EM input;
markers are computed DG energy gain. The bottom-right panel divides the measured
budget errors by their allowed error: every point must stay below one. The field
panel shows computed nonuniform heating and fluid motion, not an analytic flow
solution. Maximum computed speed is 0.0226 m/s.

![Independent EM force integrals compared with actual DG source increments](assets/em-power-source/dg-shared-parent-forces.png)

Black lines are independently integrated donor forces. Markers are actual changes
to the DG momentum RHS when the EM source is enabled. Force signs and magnitudes
must match; the same 1e-8 relative limit applies on both rank counts.

## Test status and unfinished work

| Registered tests | Focused result |
|---|---|
| SharedFluidMesh, 1/2 ranks | 2 PASS |
| FluxDGSharedParent, 1/2 ranks | 2 PASS |
| FluxDGReceiver, 1/2 ranks | 2 PASS |
| FluxExchangeController, 1/2 ranks | 2 PASS |
| FluxLTEFeedback, 1/2 ranks | 2 PASS |
| FluxRefreshTimestep, 1/2 ranks | 2 PASS |
| ElectromagneticPowerSource_CPU | 1 PASS |

No final focused test fails. The optional axisymmetric configuration discovers
93 CTests; 80 were not run in this focused pass. Numerical limits and existing
assertions were retained.

The separate [empty-rank DG regression](dg-empty-fluid-results.md) now exercises
actual DG construction and advancement with one rank owning no fluid cells.
[Normal Simulation startup](fluid-domain-startup.md) now constructs the mesh helper.
The [runtime Flux exchange](runtime-flux.md) is verified separately. These
manufactured/synthetic checks do not establish physical accuracy for a PX
operating condition. LLF remains a temporary verification flux; the intended
production direction is Pirozzoli with LTE-compatible dissipation and evaluation
of Helmholtz LTE.
