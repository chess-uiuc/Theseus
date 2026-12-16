# Axial annular Couette verification

This is axial sliding-cylinder flow, not rotating-cylinder Taylor–Couette flow.
It exercises the current no-swirl axisymmetric CNS formulation on an annulus.
It does not include r=0 and cannot qualify analytic on-axis treatment.

## Continuous exact solution

Use z in[0,1], radius r in[1,2], constant pressure p=1, gas constant R=1,
gamma=1.4, Pr=0.72 and constant viscosity mu=0.01. Both cylinder temperatures
are1; inner axial speed is1 and outer axial speed0. Define

\[
s=\frac{\log r}{\log2},\quad u_z=1-s,\quad u_r=0,\quad
T=1+\frac{\mathrm{Pr}}{2c_p}s(1-s),\quad c_p=3.5,
\quad\rho=1/T.
\]

Physical conservative state is[rho,rho*uz,0,2.5+rho*uz^2/2]. Temperature peaks
at r=sqrt(2), where T=1.0257142857142857 and uz=0.5. Density is smallest there.
The solution is independent of z and steady without forcing.

Independent derivation: the axial equation reduces to(r*uz')'=0, giving the
logarithmic profile. Continuity and radial momentum hold with ur=0 and p constant.
The internal-energy equation is

\[
\kappa(T''+T'/r)+\mu(u_z')^2=0,\qquad\kappa=\mu c_p/\mathrm{Pr}.
\]

Writing A=-1/log2 and C=Pr/(2cp) gives uz'=A/r and
T''+T'/r=-2C/(r^2 log(2)^2), so conduction exactly balances viscous heating.
The total radial viscous energy flux satisfies
r*(mu*uz*uz'+kappa*T')=-mu/(2log2), a constant. This independently checks energy
flux work as well as thermal diffusion. No production residual computes the
reference solution or forcing (forcing is zero).

Nonzero terms include axial shear tau_zr=mu*A/r, its explicit cylindrical
source tau_zr/r, conduction and viscous energy flux, including its cylindrical
source. Inviscid geometric sources, hoop stress and radial velocity vanish in
the exact solution; this case does not verify those nonzero terms.

## Boundaries and initialization

Moving isothermal walls use the existing no-slip-isothermal condition with
velocity[value] and temperature[value]. Both axial ends use existing
cpg-radial-profile exterior data at p=1. A65537-sample primitive table limits
piecewise-linear boundary interpolation error well below the intended spatial
error; it is an independently evaluated analytic table, not solver output.

The new AnnularCouetteIC initializer projects the exact conservative state.
Its signature5 parameters are inner radius, outer radius, inner axial speed,
outer axial speed and common wall temperature. It fixes p=R=1, gamma=1.4,
Pr=0.72; configure the case consistently. Only this initialization facility is
new; flux/source/gradient/boundary kernels are unchanged.

## Spatial and temporal study

The registered axis-annular-couette recipe uses P2 with8/16/32/64 radial cells,
four axial cells throughout, and fixed final time0.1. Only radial resolution is
refined because the exact solution is axially invariant. RK3 steps are
.001/.0005/.00025/.0000625, plus a finest half-step control. Blending alpha_max=0;
filtering disabled. This is exact-steady-solution evolution at fixed time, not
startup from rest or a claim that a discrete steady state has been reached.

Measure initial and final physical conservative errors, axial velocity and
 temperature using6x6 Gauss integration of reconstructed P2 conservative polynomials with
2*pi*r*dA. Velocity and temperature at quadrature points are computed from that
conservative state and the CPG EOS. Wall-gradient diagnostics separately
differentiate P2 nodal primitive fields. Do not use only nodal errors: exact initialization matches GLL nodes
but has nonzero between-node interpolation error. Report radial-velocity and
pressure maxima, temperature maximum, and independently reconstructed wall shear
and radial heat flux. Physical volume is3*pi. Expected P2 L2 order is3; polynomial
wall gradients generally have lower order.

Criteria fixed before the refinement campaign: finest velocity/temperature and
nonzero conservative component rates>=2.5, finest velocity/temperature RMS<1e-4,
half-step RMS changes<1%, and radial velocity decreasing over the final two
refinements. The radial-momentum exact solution is zero, so its absolute error is
reported separately. All observations, failed criteria and histories are retained.

```bash
"$PYTHON" scripts/run_tests.py run-test axis-annular-couette \
  --build-axisymmetric "$BUILD" --prefix "$PREFIX" --results "$RESULTS" \
  --python "$PYTHON" --device cuda --ranks 1
```

Use an axisymmetric constant-transport executable rebuilt with AnnularCouetteIC.
The recipe uses the normal run_theseus.sh platform launcher. Rank count is an
execution choice; there are no serial-versus-parallel checks. The recipe is in
axisymmetric/full/integrated selections. Source/build and actual commands are
recorded with the qualification report. cases/assessment.json retains all errors,
rates, control comparisons and wall diagnostics.
