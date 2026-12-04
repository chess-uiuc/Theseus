# Hagen–Poiseuille pipe-profile verification

The registered axis-pipe-poiseuille recipe checks a fully developed axisymmetric
CNS pipe including r=0. A uniform force per physical volume supplies the
constant-pressure-gradient equivalent driving. Constant static pressure allows
an exact compressible CPG solution with radial temperature/density variation.
A literal finite compressible inlet-to-outlet pressure-drop experiment is a
separate boundary/flow-development problem.

## Exact solution and balances

Unit radius and axial length, stationary isothermal wall Tw=1. Set p=R=1,
gamma=1.4, Pr=.72, mu=.01, cp=3.5, kappa=mu*cp/Pr. Use

\[
u_z=1-r^2,\quad u_r=0,\quad
T=1+\frac{\mathrm{Pr}}{4c_p}(1-r^4),\quad \rho=1/T.
\]

Physical conservative state is[rho,rho*uz,0,2.5+rho*uz^2/2]. Uniform axial force
Fz=4mu=.04 adds momentum Fz and total-energy work Fz*uz evaluated from each current
RK-stage state. This is force per volume, not constant acceleration rho*a.

The reference follows independently from
mu*(uz''+uz'/r)+Fz=0 and kappa*(T''+T'/r)+mu*(uz')^2=0.
The radial total viscous energy flux is -2mu*r+mu*r^3; its cylindrical divergence
is -4mu+4mu*r^2, exactly balanced by Fz*uz. The forcing does not call numerical
flux, gradient or geometric kernels to generate a manufactured residual.

Exact diagnostics:

- Centerline speed1, mean speed1/2, volume flow Q=pi/2.
- Wall tau_zr=-2mu=-.02. The wall force2*pi*tau_zr balances Fz*pi.
- Outward wall heat flux mu=.01; total wall heat2*pi*mu equals Fz*Q.
- Centerline temperature1+Pr/(4cp)=1.0514285714285714; wall temperature1.
- Density is smallest at the hot centerline; static pressure remains1.

All fields have proper axis parity. For radius approaching zero, uz'/r→-2,
the axial viscous geometric term→-2mu, and the viscous energy flux/r→-2mu.
These are finite and nonzero axis limits, balanced by the other meridional terms
and forcing. Temperature'/r→0; radial velocity and hoop stress vanish. Thus the
case exercises on-axis viscous/energy treatment, but not nonzero inviscid geometry
or hoop stress.

## Sources, boundaries and measured errors

The new constant-force source uses the existing source system and adds local
mechanical work. Source dispatch is host-side; kernels receive a plain fixed-size
force payload. Flux/source geometry and viscous kernels are unchanged. Its
configuration is sources:[{type:constant-force,force:[.04,0]}]. See source-terms.md
for the general interface. The source and PipePoiseuilleIC are new; an executable
built before these additions must be rebuilt.

The bottom mesh edge is the existing axis condition. The outer wall is existing
no-slip-isothermal with zero velocity and unit temperature. Both axial ends use
existing analytic radial-profile exterior data, tabulated densely at65537 samples.
Initialization uses the exact conservative state, not a relaxed numerical field.

P2, four axial cells,8/16/32/64 radial cells, final time.1. RK3 steps
.001/.0005/.00025/.0000625 plus a finest half-step control. Blending/filtering
inactive. This is fixed-time accuracy about an exact steady state, not startup
from rest or demonstration of reaching a discrete steady state.

A shared P2 reconstruction and6x6 Gauss integration measures physical conservative,
velocity and EOS-temperature errors with2*pi*r*dA. Between-node interpolation error
is retained at initial and final times. Volume must be pi. Unaveraged nodal
radial/axis velocity and pressure errors are reported. Flow rate is integrated
from reconstructed physical velocity. Wall shear/heat flux differentiate nodal
primitive P2 interpolants; these are diagnostics, not calls to production viscous
kernels. The reported axis_unprojected_primitive_gradient is similarly a polynomial
diagnostic, not the parity-projected flux actually imposed at the axis.

Criteria fixed before refinement: finest velocity/temperature and nonzero
conservative-component L2 rates>=2.5; half-step changes<1%; finest axis radial
velocity<1e-6; flow-rate relative error<1e-4; wall force and heat balance relative
errors<1%. Failed checks remain in assessment.json. Radial-momentum exact value
is zero; absolute error and convergence are reported without a relative-zero norm.

```bash
"$PYTHON" scripts/run_tests.py run-test axis-pipe-poiseuille \
  --build-axisymmetric "$BUILD" --prefix "$PREFIX" --results "$RESULTS" \
  --python "$PYTHON" --device cuda --ranks 1
```

Use a rebuilt constant-transport axisymmetric executable. The harness owns the
platform launcher. Rank count is an execution choice, with no decomposition
comparison. The recipe is in axisymmetric/full/integrated selections. Use
run_tests.py show axis-pipe-poiseuille to inspect all commands.
