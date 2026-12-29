# Normal fluid-domain startup results

**Normal Simulation startup now extracts and advances the selected fluid region,
including a rank with no fluid cells.** All 23 focused CTests and the integrated
startup check pass. The full suite has not been rerun.

This test covers mesh startup with a prescribed analytic heater. Actual coil
solves and live LTE conductivity are checked separately by the
[runtime Flux test](runtime-flux-results.md).

## What is tested and expected

The parent mesh has 16 quadrilateral cells over z=0–0.10 m and r=0.01–0.02 m.
Its selected fluid cell covers z=0–0.025 m and r=0.01–0.0125 m. The remaining 15
cells stay outside the fluid solve. The new fluid cut faces must join the named
slip-wall group; the parent boundaries must remain unchanged.

The actual executable runs four cases through `run_theseus.sh`:

| Case | Ranks | Fluid cells | Expected conservative state entries |
|---|---:|---:|---:|
| Whole input, selection omitted | 1 | 16 | 576 |
| Selected fluid | 1 | 1 | 36 |
| Selected fluid | 2 | 1 | 36 total; one rank has zero |
| Explicit selection of both parent volume attributes | 2 | 16 | 576 total |

The test checks total counts without fixing the partitioner's ordering. With only
one fluid cell, a two-rank run necessarily has an empty-fluid rank. In this run,
scalar DOF counts were [9,0], corresponding to [36,0] conservative state entries.

The cases use P2 CPG Euler, LLF, RK4, closed slip walls and subcell blending enabled.
Initial density is 1 kg/m³, temperature 300 K, gamma 1.4 and gas constant 1 J/(kg K).
Initial energy density must therefore be 750 J/m³. A uniform 1000 W/m³ source
requires energy density `750 + 1000*time`, unchanged density and zero velocity at
every node. The fixed step is 1 µs and final time is 20 µs. Every checkpoint is
checked, including zero-length state files on the empty rank.

Initial mass must equal the analytic revolved volume times density:
`pi*(r_outer²-r_inner²)*length`. It is 9.42478e-5 kg for the whole parent and
4.41786e-6 kg for the selected fluid. Initial energy must be 750 times that volume.
The excluded cells must not enter fluid diagnostics.

![Selected geometry, analytic heating versus checkpoint states, initial mass and fixed error limit](assets/em-power-source/fluid-domain-startup.png)

The black heating line is the analytic energy gain; markers are checkpointed
solver values. Gray mass bars are analytic expectations; colored markers are
Simulation's reported mass. The lower-right panel divides the largest nodal
energy-gain error at each checkpoint by its fixed 1e-8 allowance. Every point must
stay below one. The four error histories overlap in this uniform test.

| Quantity | Maximum measured relative error | Limit |
|---|---:|---:|
| Initial fluid mass | 2.22e-16 | 1e-12 |
| Nodal energy gain | 9.00e-11 | 1e-8 |

The four cases produce 84 checked checkpoint histories. All reach the requested
final time. Density, momentum and total-energy state checks also pass.
Missing attributes, unnamed cuts, cuts without configured boundary conditions and
unsupported nonconforming input are each rejected in a two-rank runtime case.
The parser test checks malformed/empty/noninteger selection IDs separately.

## Failures found and fixed

The new two-rank runtime case first segfaulted in Simulation's blending startup,
then in the indicator constructor: both asked an empty rank for element zero.
They now use MFEM's typical finite element to obtain metadata. Subcell blending
stayed enabled throughout the investigation and final verification.

The next failure was a bounds assertion when constructing density/momentum/energy
views. A view's block start was computed by indexing DOF zero. Empty blocks have
no DOF zero, so block offsets now have a separate operation. Point indexing keeps
its original bounds assertion. A new state test reproduced the assertion before
the fix and now verifies both empty/nonempty block offsets while requiring point
zero to remain invalid in an empty block. Existing state tests still pass.

These were existing nonempty-rank assumptions exposed by the new selected-domain
startup. Their locations are present in the Theseus reference. No dummy cells,
weakened point-access checks or relaxed numerical tolerances were used.
The [findings list](detected-defects.md) records them.

## Scope

The focused run is 23 PASS, zero FAIL, from 95 discovered CTests; 72 were not run.
The separately registered integrated startup check is PASS. The original whole
input path is covered by the control case. Prescribed-source heating checks mesh
startup, named walls, diagnostics, checkpoint data and timestep advancement; it is
not an EM solve or a physical PX validation. The blending path is exercised for
these uniform states, not a shock/nonuniform blending accuracy study.

The [runtime exchange](runtime-flux.md) now supplies those EM solve/source/event
connections. Coupled restart and GPU runtime verification still need their own tests. LLF remains the temporary verification
flux; the production direction is Pirozzoli with LTE-compatible dissipation and
evaluation of Helmholtz LTE.
