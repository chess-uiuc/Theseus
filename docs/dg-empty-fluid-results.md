# DG advancement with an empty-fluid rank

**The tested Euler DG receiver now works when one MPI rank has no fluid cells.**
It constructs the operator, receives EM sources, advances every RK4 step and
passes the same heating, force and energy checks as the nonempty-rank cases.
All 20 affected focused CPU tests pass. The full suite has not been rerun.

## What was broken and what changed

The two-rank regression initially aborted before its first timestep. DG startup
asked rank one for element zero, although that rank had no fluid elements. It
now obtains polynomial metadata from MFEM's typical finite element. On a rank
with elements, that API returns the same element-zero finite element as before.

A second failure appeared after that fix: source initialization rejected a
missing element-attribute array on the empty rank. The global attribute marker
exists there, but there are no local element attributes to store. Both standard
SourceSystem and the EM source now require that array only for nonempty meshes.
The unit tests still reject a nonempty mesh missing its attribute array.

Cache setup also rejected zero interior faces. It now validates the restriction's
exact size instead. Cache diagnostics check exact volume/face array sizes for the
local element and face counts, including zero. They still check polynomial and
quadrature dimensions. No dummy cells, dummy state values or early returns around
collective operations were added. No numerical expectation or tolerance changed.

The element-zero lookups, zero-face assertion and standard SourceSystem condition
are present in the Theseus reference. The new EM source had copied the same
source-validation condition. This is a Theseus startup/source fix; Flux's EM
calculation is unchanged. The [findings list](detected-defects.md) records both.

## What the regression requires

The annular fluid is 0.05 m long, with radii 0.01–0.02 m. Its EM parent extends
to 0.10 m. Rank zero owns all 16 fluid cells; rank one owns only the EM exterior.
The P2 fluid discretization has nine nodes and four conservative variables per
cell. Rank zero therefore has 576 state entries, and rank one must have zero.
The empty rank must report zero local stability rate and participate in global
diagnostics, EM refresh/failure recovery and the same RK4 timetable.

![Required and actual fluid cells and state entries per rank](assets/em-power-source/dg-empty-fluid-layout.png)

Colored bars are actual local counts. Black marks are the required counts. The
zero on rank one is intentional: no fluid data are fabricated to make DG start.
Both ranks report the correct global initial fluid mass and energy.

The heating/force cases use the same synthetic LTE table, manufactured EM fields,
closed slip walls and fixed timestep as the [DG receiver tests](dg-receiver-results.md).
Uniform heating must follow the independent finite-refresh temperature formula.
Nonuniform fields must drive motion, and the actual source-on/off DG momentum
increment must match independently integrated EM forces. The fluid's total-energy
gain must match the time integral of delivered power. The original one/two-rank
whole-parent and balanced-submesh tests still run separately.

![Expected heating and energy compared with DG results including an empty rank](assets/em-power-source/dg-empty-fluid.png)

Curves show the independent heating formula and integrated EM input; markers show
computed fluid temperature and energy. The two-rank case includes the empty-fluid
rank. Every error divided by its 1e-8 allowance must remain below one. The computed
flow field illustrates nonuniform heating and motion; it is not an analytic flow
reference or a validated PX prediction.

![Independent EM forces compared with actual DG source increments](assets/em-power-source/dg-empty-fluid-forces.png)

The black force curves are independent donor integrals. Computed DG momentum
increments must agree in sign and magnitude. The two rank counts use identical
limits.

| Check, across one-rank control and two-rank empty-fluid cases | Maximum relative error | Limit |
|---|---:|---:|
| Fluid energy gain versus delivered power integral | 1.03e-12 | 1e-8 |
| Closed fluid mass | 8.63e-16 | 1e-8 |
| DG power increment versus donor integral | 2.05e-15 | 1e-8 |
| DG axial-force increment versus donor integral | 2.61e-11 | 1e-8 |
| DG radial-force increment versus donor integral | 3.37e-11 | 1e-8 |

## Test status and scope

`FluxDGEmptyFluid_2Rank` first failed with an invalid-element-index abort, then
failed source initialization. Both failures were fixed in implementation. Its
final result is PASS, with all existing conservation assertions active. No
physical trajectory exists for the original startup abort, so it has no plotted
numerical error value.

The focused run has 20 PASS, zero FAIL: all fourteen mesh/Flux/DG/source coupling
checks, SourceTerms CPU/MPI, FluidSourceEnergy, TrigonometricEuler,
TrigonometricSutherland and CanonicalFaceGeometry. The configuration discovers
94 CTests; 74 were not run. This is CPU Euler empty-rank coverage; it does not
establish empty-rank viscous/blending behavior or device runtime correctness.
[Normal startup](fluid-domain-startup.md) now constructs the fluid mesh; runtime
[Flux exchange configuration](runtime-flux.md) now connects actual coil solves.
LLF is the temporary verification flux; the production direction remains
Pirozzoli with LTE-compatible dissipation and evaluation of Helmholtz LTE.
