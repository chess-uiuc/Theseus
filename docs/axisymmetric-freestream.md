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
