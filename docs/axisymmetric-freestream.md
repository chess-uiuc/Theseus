# Sustained axisymmetric freestream preservation

Run `axis-freestream` against an existing axisymmetric executable. It evolves
Euler and constant-transport calorically perfect gas CNS on straight and distorted
128-cell meridional meshes, both including the axis. The exact physical state is
rho=1, u_z=2, u_r=0, p=1/1.4, gamma=1.4. The unit axial domain is crossed in
0.5 time units. Each P2 case uses RK3SSP, dt=0.001, final time5: 5,000 steps and
ten flow-through times. CNS uses mu=0.006 and Pr=0.72. Inlet, outlet, axis and
outer slip boundaries are consistent with that state. Blending is inactive
(alpha_max=0); filtering is disabled.

```bash
PYTHON=/path/to/python
SOURCE=/path/to/theseus
BUILD=/path/to/existing-axisymmetric-build
PREFIX=/path/to/tpl/install
RESULTS=/path/to/new/freestream-results
"$PYTHON" "$SOURCE/scripts/run_tests.py" run-test axis-freestream \
  --build-axisymmetric "$BUILD" --prefix "$PREFIX" --results "$RESULTS" \
  --python "$PYTHON" --device cuda --ranks 1
```

Select cpu or cuda and the desired number of ranks. Results are compared only to
the exact solution; no serial-versus-parallel test is performed. The harness owns
MPI/scheduler selection. Use `run_tests.py show axis-freestream` to inspect the
actual preparation, simulation and analysis commands. A compatible Python with
NumPy/PyVista is required for checking fields.

The checker retains distinct DG traces at all P2 GLL nodes via GLL-subcell output.
It reads density, velocity and specific total energy and reconstructs physical
conservative components, avoiding dependence on pressure alone. At every saved
state (spacing <=0.5, including initial and final), normalized component maximum
errors must be <=1e-10 and cylindrical weighted RMS errors <=1e-11. Component
scales are [rho_inf, rho_inf U_inf, rho_inf U_inf, rho_inf E_inf]; the zero radial
momentum uses rho_inf U_inf. Axis |u_r|/U_inf and relative pressure error must
also be <=1e-10. These conservative roundoff-preservation tolerances are fixed
before the sustained run, not accuracy targets derived from its outcome.

RMS errors use the measure2*pi*r*dA, integrated with3x3 Gauss quadrature over
bilinear visualization subcells. This is a reproducible sampled-field diagnostic,
not an exact integral of the original DG error polynomial. The pointwise maximum
checks every GLL trace, including axis nodes whose cylindrical weight vanishes.
The integrated cylinder volume is checked against pi/4. Missing intermediate
outputs, incomplete final time, invalid cells, nonfinite fields, or nonpositive
pressure/density fail the check. `cases/assessment.json` and `cases/errors.csv`
retain histories and thresholds; per-case configs, meshes, logs and ParaView
series are preserved.

This tests sustained freestream preservation, boundary compatibility and metric
cancellation on nonaffine quads. The exact radial velocity, geometric sources,
viscous stresses and heat flux are zero. CNS still executes the viscous operator,
but this is not evidence of its accuracy for nonzero gradients. The older
`axis-uniform` recipe is available only through the optional `axis-startup-smoke`
selection. It is excluded from the standard axisymmetric/full/integrated suites;
`axis-freestream` supplies their sustained preservation check.

For Cartesian 2D Euler/CNS, use `cartesian-freestream` with `--build-standard`
instead of `--build-axisymmetric`. It uses the same physical state, meshes,
duration and fixed tolerances, area measure dA (domain area0.5), and slip
conditions on both transverse boundaries. Its assessment labels transverse
velocity rather than axis velocity. Both recipes accept a chosen rank count
without comparing different decompositions.

## Direct periodic RHS controls

The existing mesh-sensitivity operator fixture also provides a `freestream`
profile, registered as `MMSFreestream_constant_CPU` and
`MMSFreestream_sutherland_CPU` (and corresponding CUDA entries in CUDA builds).
It evaluates production RHS operators directly, without time stepping or forcing,
for moving and zero-flow states at P2/P5 on uniform, graded, rotated, sheared
and two reproducible jittered periodic meshes. The constant target covers Euler
and constant CNS; the Sutherland target covers Sutherland CNS. Each fixture is
one rank. It retains the existing dimensionless-state absolute RHS bound 1e-10;
this is a small-residual requirement, not exact zero. Per-component RHS maxima
and input velocities are retained in JSON in the CTest build directory.

These controls supplement the existing `mms-euler-rhs` six-flux P3 constant-state
checks and CNS constant-gradient/RHS checks. They do not replace their assertions
or extend the scope to LTE, three-dimensional preservation or general curved
high-order geometry.

## Magnitude versus observed growth

The amplitude limits above are regression screens, not a requirement for zero
RHS or a proof of arbitrarily long-time stability. Assessment JSON also reports
per-component early/late-window maxima, final errors and late-window slopes.
Those diagnostics distinguish a nearly flat noise floor from accumulated
error while retaining the original acceptance criteria. No new slope threshold
is silently imposed. The reference-epsilon count uses machine epsilon times the
nonzero component reference scale; it is not relative error against zero momentum.

A small initial RHS and a sustained error below its limit answer different
questions. Neither alone establishes a flat error history. Compare the actual
history, its physical duration, polynomial order and geometry before interpreting
a threshold pass as freestream qualification. Instantaneous operator controls
here do not measure the production RHS at every stage of the sustained runs.

## Short periodic evolution regression

`MMSFreestreamEvolution_CPU` (and `_CUDA` in CUDA builds) reuses the production
operator fixture on a 12-by-12 reproducibly jittered periodic quadrilateral mesh.
Four cases cover P5 Euler and constant-transport CNS, each moving and at rest,
on one rank. No sources or physical boundaries are present. Each case takes
32 Forward Euler steps with fixed dt=1e-4 (T=0.0032).

Every conservative DOF is compared against the prescribed constant state at
initialization and after every step; no visualization output is used. Density
and pressure must remain positive and all components finite. Component error
scales are rho_ref=2, momentum_ref=2 (reference velocity scale 1), and the
initial total energy density (3.08 moving, 2.5 resting). The normalized Linf
limit is the existing sustained-test regression screen 1e-10; it is not a
roundoff estimate or a relative error against zero momentum. JSON records the
input state, scales, timestep, every-step component errors and their maxima.

This inexpensive check exercises state updates and repeated RHS evaluation.
It does not qualify long-time stability or enforce a flat error history.
Use the retained sustained tests and archived longer-study evidence for those
observations. Rank-count invariance remains a separate question.
