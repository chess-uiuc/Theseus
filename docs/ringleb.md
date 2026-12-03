# Planar subsonic Ringleb verification

The planar-ringleb recipe checks unforced, steady, isentropic2D CPG Euler flow.
It uses a straight interior rectangle x=[.5,1], y=[1,1.5], gamma=1.4, R=1.
The selected branch is fully subsonic (Mach approximately.567–.855). Curved-wall
geometry and smooth transonic coverage remain extensions.

## Reference and independent checks

The hodograph mapping uses speed q, angle theta and

\[
c=\sqrt{1-q^2/5},\quad\rho=c^5,\quad p=c^7/1.4,\quad
J=1/c+1/(3c^3)+1/(5c^5)-\tfrac12\log[(1+c)/(1-c)],
\]
\[
x=\cos(2\theta)/(2\rho q^2)+J/2,\quad
y=\sin(2\theta)/(2\rho q^2),\quad (u,v)=q(\cos\theta,\sin\theta).
\]

The streamfunction is sin(theta)/q. These coordinates follow the convention in
[Fidkowski (2004), §5.1.1](https://websites.umich.edu/~kfid/MYPUBS/Fidkowski_2004.pdf).
The [High-Order CFD Workshop Ringleb case](https://cfd.ku.edu/hiocfd/case_c1.2.html)
provides the broader benchmark context; our rectangle isolates solution/flux
accuracy without curved geometry error.

For a physical coordinate, solve (x-J/2)^2+y^2=1/(4*rho^2*q^4) on the bracket
q=[.05,.9], then obtain theta from half atan2(y,x-J/2). This bracket and domain
select one subsonic branch; no claim is made outside them. Physical conservative
state is[rho,rho*u,rho*v,p/(gamma-1)+rho*q^2/2]. Total enthalpy is2.5 and
p/rho^gamma=1/gamma. No source forcing is used.

RinglebIC evaluates the root on the host during initialization only. Independent
Python analysis uses vectorized inversion and half-angle algebra for velocity.
Its values are checked at nine points with65-digit Decimal root solves, and a
C++ golden state is compared with that independent result. Complex-step
hodograph derivatives and the inverse mapping Jacobian independently verify all
four continuous Euler flux divergences without production flux calls.

## Exact steady boundary data

The new point-exterior-state adapter reads exact physical data at the actual
boundary GLL points and resolves each to the existing PrescribedState constant
point payload during host cache construction. No callback, table search or root
solve runs inside a timestep or boundary kernel. The numerical flux and device
payload layout are unchanged.

File header is count dimension. Each row contains coordinates[dimension],
pressure, temperature, velocity[dimension]. The current adapter supports layouts
without passive scalars. Values pass through the selected gas model's physical
state conversion. Configuration:

```json
{"type":"point-exterior-state","file":"/absolute/path/to/boundary.dat","tolerance":1e-12}
```

Coordinates must match uniquely within tolerance. Missing/ambiguous points fail
rather than interpolate or silently extrapolate. Regenerate the table if mesh or
order changes. This is steady data frozen at startup; time-dependent keys are
rejected. Parser/packing/matching regression tests accompany the adapter. The
recipe writes distinct real GLL coordinates and exact data; prescribed exterior
states are used on all four sides through the ordinary Riemann flux.

## Accuracy study

P2 on4/8/16/32/64 square-cell grids and P3 on4/8/16/32, with a finest P3 half-step
control. Exact conservative initialization and final time.1. RK4 steps.001*4/n;
finest P3 control halves.000125. Blending alpha_max=0 and filtering disabled.
This measures finite-time accuracy about a known exact steady state, not startup
or steady-iteration convergence. No axisymmetric geometry terms are present.

The analysis reconstructs degree-p conservative polynomials from distinct GLL
traces, integrates with p+4 Gauss points per direction and area measure dA, and
reports each component's RMS error plus entropy/enthalpy invariant errors.
Initial interpolation and final evolution errors are both retained. Reference
quadrature values are evaluated independently; an interpolation test verifies
that the norm detects between-node error despite exact nodal initialization.

Preset criteria: finest P2 component orders>=2.5, finest P3 orders>=3.5, finest
P3 half-step component-error changes<1%. The expected ideal L2 orders are3 and4;
passing the lower qualification threshold must not be described as proof of ideal
order for every component. P2 received an additional64-cell level to examine its
below-ideal trend; that scope extension and the original nine-case list are
preserved in the qualification records.

```bash
"$PYTHON" scripts/run_tests.py run-test planar-ringleb \
  --build-standard "$BUILD" --prefix "$PREFIX" --results "$RESULTS" \
  --python "$PYTHON" --device cuda --ranks 1
```

Use a Cartesian executable rebuilt with RinglebIC and point-exterior-state.
The recipe is in cartesian/full/integrated selections; the normal harness owns
MPI/scheduler selection. Rank count is an execution choice, not a decomposition
comparison. cases/assessment.json preserves all errors, criteria, rates and
control results. No source forcing, solver flux changes or dependency installation
is needed.
