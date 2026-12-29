# Actual LTE / Flux runtime results

**The actual runtime exchange works in the tested fresh simulations.** Live LTE
conductivity feeds coil solves, and deposited sources feed DG timesteps. The
maximum fluid energy-gain error is 9.93e-10 against the fixed 1e-8 limit.
All 27 focused CTests pass, along with the runtime and ordinary-startup checks.
The full suite has not been rerun.

**The coarse verification mesh does not resolve coil current.** Its P3/P8 current
values differ greatly. A separate, finer h/p comparison agrees within 0.00328%,
below its fixed 0.1% spatial-resolution goal. The plots show both facts; passing
the energy budget alone does not establish an accurate current prediction.

## Actual coil-to-fluid exchange

Theseus uses standard LTE air11 tables, including charged species, at initial
rho=1 kg/m³ and T=6000 K. The parent has 16 quads over z=0–0.10 m and
r=0.01–0.02 m. The fluid occupies the corner cell z=0–0.025 m,
r=0.01–0.0125 m; its revolved volume is 4.41786e-6 m³. The other cells remain
in the EM solve with zero conductivity. Parent and fluid use the same ownership.

The actual coil is at z=0.063 m, r=0.017 m with frequency 450 kHz. Flux normalizes
the solution to deposit 20 W in the fluid. Fluid discretization is P2 LLF Euler,
RK4, closed slip walls, with subcell blending enabled. The test cases are:

| Case | Ranks | EM order | Independent energy expectation |
|---|---:|---:|---|
| Coil only | 1 | 3 | 20 W × time |
| Coil only, one empty-fluid rank | 2 | 3 | 20 W × time |
| Coil plus configured analytic heater | 2 | 3 | (20 W + 1e6 W/m³ × fluid volume) × time |
| Higher EM order | 1 | 8 | 20 W × time |

The analytic heater adds 4.41786 W. This checks that attaching EM sources preserves
existing configured sources. Every case checks independently weighted raw
checkpoint data, including empty-rank state files; there are 20 checkpoint records.
Mass remains within its 1e-10 relative limit, states remain finite with positive
density, and all runs reach the requested final time.

The EM interval is 1/1048576 s. Nominal fluid steps are 3/67108864 s, which do not
divide it evenly. The runtime must shorten steps to reach every EM event exactly.
Four successful refreshes occur at 0, h, 2h and 3h; final fluid time is 4h
(3.81470 µs). Both ranks record the same clock, while only the fluid owner samples
conductivity. Sources stay fixed through the intervening RK steps.

![Actual Flux power, checkpoint energy gain, live conductivity and fixed energy limit](assets/em-power-source/runtime-flux.png)

The upper-left markers are actual Flux absorption, compared with the 20 W target.
The upper-right markers are independently integrated fluid checkpoint energy gains;
black lines are the prescribed energy inputs. The additional heater must increase
the slope. The lower-right panel divides measured error by the 1e-8 allowance:
every point must remain below one.

The conductivity panel shows computed sampled extrema, starting at 49.180365 S/m.
For coil-only P3 it reaches a sampled maximum of 49.182363 S/m. The expected
behavior here is finite positive conductivity reevaluated from the heated state;
this panel is not an independent transport-data validation. The property tests
separately compare the host point interface with analytic conductivity functions
and table construction with direct PLATO calculations.

| Check | Maximum relative error | Limit |
|---|---:|---:|
| Flux absorption versus 20 W target | 1.11e-15 | 1e-10 |
| Checkpoint fluid energy gain versus independent input integral | 9.93e-10 | 1e-8 |

Nonuniform sources produce fluid motion, with maximum speed 0.00138 m/s. The
runtime test does not separate pressure-driven motion from Lorentz acceleration;
actual force-channel increments remain covered by the separate DG receiver tests.

## Coil-current resolution

This narrow closed EM box places the coil well away from the selected fluid.
Power normalization can still deliver exactly 20 W on an underresolved mesh.
The required current is therefore checked separately under spatial refinement.

The P3 current is -1.93404e6 A and the P8 current is -7.45924e8 A on the original
mesh. Those coarse results are not acceptable current predictions. Additional
P10/P12 diagnostic runs approach the refined value. The automated current check
compares P14 on the original mesh with P8 after one uniform refinement, using a
fixed 1e-3 relative agreement goal declared before the refined comparison:

| Refined calculation | Normalized current |
|---|---:|
| P14, original mesh | -6.87743945e8 A |
| P8, uniformly refined mesh | -6.87766507e8 A |

Their relative difference is 3.28e-5, or 0.00328%. Both use relative and absolute
linear-solver tolerances of 1e-14. This compares independently refined numerical
solutions; neither is an analytic reference.

![Coarse current errors and passing independent h/p resolution comparison](assets/em-power-source/runtime-flux-current.png)

The red comparisons miss the spatial-resolution goal. They are retained to show
why the passing power budget does not establish current accuracy. The green P14
comparison passes against the independent refined P8 calculation. The normalized
current is enormous in this artificial geometry; choosing a physical PX geometry
and operating point is a separate validation task.

## Failure handling and scope

An EM solve deliberately limited to one iteration stops before any fluid step.
The neutral air5 mixture, with zero conductivity and a positive requested heating
target, also stops before fluid advancement. An executable built without Flux
rejects EM input clearly. The initial test accidentally selected air5; correcting
the conducting fixture to air11 preserves the air5 case as a required rejection.
No conductivity floor, power clipping or relaxed energy tolerance was used.

Ordinary fluid-domain/source startup is also checked in builds with and without
Flux. The central runner registers the actual coil test for capable builds;
`--flux-dir` enables it in a full axisymmetric run. The focused CTest configuration
discovers 96 checks: 27 pass here and 69 were not run.

These are CPU verification results, including the host point-property bridge.
Actual coupled Helmholtz LTE, GPU execution, physical PX operating validation need their own tests.
[Coupled checkpoint/restart results](flux-restart-results.md) separately compare
held sources, refresh schedules and complete fluid states after interruption.
LLF is the temporary verification baseline; the intended production direction is
Pirozzoli with LTE-compatible dissipation and evaluation of Helmholtz LTE.
