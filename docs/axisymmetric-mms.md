# Axisymmetric Euler/CNS manufactured solution

This family prescribes a smooth steady no-swirl field in physical coordinates
(z,r), with ordinary U=[rho,rho*uz,rho*ur,rho*E]. Gamma=1.4, R=1. Use

\[
\rho=1+0.1\cos(\pi r)\cos(2\pi z),\qquad
u_z=0.3[1+0.2\cos(\pi r)\cos(2\pi z)],
\]
\[
u_r=0.07r\cos(\pi r)\sin(2\pi z),\qquad
p=1/1.4+0.05\cos(\pi r)\sin(2\pi z).
\]

Temperature is p/rho, energy p/(gamma-1)+rho*(uz^2+ur^2)/2. Density>=.9 and
pressure>=1/1.4-.05. The unit domain includes r=0; rho,p,uz,T are even and ur is
odd under radial reflection. The optional off-axis qualification uses r=.25–1.
The fields are periodic in z, but this recipe uses exact exterior data at both
axial ends instead of introducing a periodic-mesh construction.

## Independent continuous forcing

Let u=uz, v=ur, e=rhoE, beta=v/r, D=u_z+v_r+beta,
T=p/rho, kappa=mu*3.5/Pr. Stresses are

\[
\tau_{zz}=2\mu u_z-\tfrac23\mu D,\quad
\tau_{rr}=2\mu v_r-\tfrac23\mu D,\quad
\tau_{\theta\theta}=2\mu\beta-\tfrac23\mu D,\quad
\tau_{zr}=\mu(u_r+v_z).
\]

Here subscripts after a field denote derivatives, not velocity components.
Continuous stress divergences simplify to

\[
A_z=\mu[u_{zz}+u_{rr}+u_r/r+D_z/3],\qquad
A_r=\mu[v_{zz}+v_{rr}+(v_r-\beta)/r+D_r/3].
\]

Define m=div_cyl(rho*u), H=e+p, and
B=u*A_z+v*A_r+tau_zz*u_z+tau_zr*(u_r+v_z)+tau_rr*v_r+
tau_theta_theta*beta+kappa*(T_zz+T_rr+T_r/r). The manufactured additive rates are

\[
f_\rho=m,\quad
f_z=u m+\rho(u u_z+v u_r)+p_z-A_z,\quad
f_r=v m+\rho(u v_z+v v_r)+p_r-A_r,
\]
\[
f_E=uH_z+vH_r+HD-B.
\]

These expressions are derived from continuous cylindrical CNS independently of
production flux/gradient/geometric kernels. The implementation uses closed-form
first/second derivatives of the prescribed fields. The source adds physical
rates exactly once through the existing source interface; the production explicit
cylindrical sources remain active.

A second implementation uses90-digit Decimal second-order jets to differentiate
primitives, form full conservative inviscid/viscous fluxes, and evaluate

\[
f=\partial_z(F_z^c-F_z^v)+r^{-1}\partial_r[r(F_r^c-F_r^v)]
  -(0,0,(p-\tau_{\theta\theta})/r,0).
\]

It does not reuse the expanded material-derivative/stress-divergence formulas or
any numerical solver kernels. At r=0, parity gives f_r=0 and the other components
are axial flux derivative plus twice the radial flux derivative. This independently
checks the complete residual, including signs, work, conduction and hoop correction.

## Exact-axis limits and term coverage

beta=.07*cos(pi*r)*sin(2pi*z) everywhere by analytic continuation. Also
(v_r-beta)/r=-.07*pi*sin(pi*r)*sin(2pi*z). The quotient sin(pi*r)/r uses its exact
limit pi at zero, without clipping radius or widening the solver's axis region.
All forcing components remain finite; f_r is odd and zero at the axis.

At the axis, v/r=v_r=.07*sin(2pi*z); u_r/r→u_rr;
T_r/r→T_rr; tau_zr/r→partial_r(tau_zr);
(tau_rr-tau_theta_theta)/r→0. The viscous energy contribution
v*tau_rr/r→v_r*tau_rr must be retained even though v itself vanishes. The
manufactured fields have nonzero cylindrical divergence, hoop stress, shear,
viscous work, heat conduction and inviscid/viscous geometric terms generally.
Some terms vanish at particular phase points; none is globally eliminated by the
chosen amplitudes. In particular, both inviscid mass geometry and hoop stress
are nonzero at z=.17,r=0.

## Configuration and execution

Sources axisymmetric-cns-mms / axisymmetric-euler-mms require axisymmetric2D CPG,
four equations, gamma1.4/R1 and the matching flow model. Constant-transport CNS
uses runtime mu and Pr; variable-transport CNS is rejected. Euler uses mu=kappa=0.
Initial state factory AxisymmetricCNSMMS supplies the same prescribed fields.

The bottom is the existing axis boundary. The outer and axial ends use steady
point-exterior-state tables at the actual GLL boundary coordinates. The outer
radial velocity is nonzero and changes sign; it is not an impermeable wall. The
adapter freezes exact conservative point states on the host and reuses existing
flux/gradient boundaries. No boundary or geometric kernel changes are made.

```bash
# Small off-axis and on-axis Euler/CNS qualification,200 RK4 steps per case:
"$PYTHON" scripts/run_tests.py run-test axis-mms-startup \
  --build-axisymmetric "$BUILD" --prefix "$PREFIX" --results "$STARTUP_RESULTS" \
  --python "$PYTHON" --device cuda --ranks 1
# CNS convergence plus a finest half-step control:
"$PYTHON" scripts/run_tests.py run-test axis-cns-mms \
  --build-axisymmetric "$BUILD" --prefix "$PREFIX" --results "$RESULTS" \
  --python "$PYTHON" --device cuda --ranks 1
```

Use a rebuilt axisymmetric constant-transport executable. The normal harness
selects the platform launcher. Rank count is an execution choice; these recipes
make no serial-versus-parallel comparison. Standard axisymmetric/full/integrated
selections include axis-cns-mms. The startup recipe is separately optional under
axisymmetric-mms-startup and supplies no convergence claim.

P2/P3 on4/8/16/32 cells per direction, tf=.1, RK4 dt=.0005*4/n, finest P3 halfdt.
CNS mu=.01, Pr=.72. Blending alpha_max=0 and filter off. Norms reconstruct the
conservative tensor polynomial and integrate with p+4 Gauss points per direction
and2*pi*r*dA; physical volume is pi. Initial interpolation errors and final
physical/component-normalized RMS errors are retained. Reference scales are
[1,.3,.3,1.8307142857142857]. Unaveraged nodal Linf and max axis abs(ur)/.3
supplement norms whose cylindrical weight vanishes at the axis.

Preset criteria: last P2 component orders>=2.5, P3>=3.5, finest component-error
changes under halfdt<1%, and finest P3 axis velocity<1e-6 of the axial reference
speed. The ideal orders are3/4; qualification thresholds do not prove ideal order.
All failures and incomplete outcomes must remain visible in assessment.json.
Steady prescribed fields evolved to fixed time measure operator/boundary accuracy,
not startup relaxation or a small-RHS steady-state criterion. Variable transport,
LTE, time-dependent manufactured fields, wider boundary coverage and other flux
choices are separate extensions.

## Measured local qualification (2026-11-30)

All four startup cases and the nine-case CNS campaign passed. Last refinement
orders for rho, axial momentum, radial momentum and energy were respectively
P2: 2.872, 2.868, 3.141, 2.758; P3: 3.730, 3.947, 4.101, 3.624.
These approach the expected third/fourth orders but do not establish ideal order
for every component. Finest P3 RMS errors were 1.236e-7, 3.773e-8, 2.012e-8,
2.446e-7. Maximum relative component-error change on halving dt was 3.672e-10.
P3 axis abs(ur)/.3 decreased 2.283e-04 → 1.791e-05 → 1.285e-06 → 9.167e-08.

The independent 90-digit flux-divergence reference agreed with the compiled
forcing evaluator at 108 points/transport combinations, including exact axis
and radii down to 1e-20: maximum absolute discrepancy 3.331e-16.
This is new evidence for the assembled smooth operator and existing axis boundary,
not a claim about sphere reattachment, curved walls or discrete steady-state RHS.
