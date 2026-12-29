# Full CPU testing results — 2026-12-23

**Both full CPU suites and all six optional coupling checks passed.**

| Group | Actual result | What it checks |
|---|---|---|
| Theseus standard CTests | 82/82 PASS | Cartesian kernels, source machinery, gas models and helper checks |
| Theseus axisymmetric CTests | 74/74 PASS | Axisymmetric kernels and source machinery, gas models and helpers |
| Theseus full runner | All 86 steps PASS | Builds, CTests, integrated simulations, convergence checks and numerical regressions |
| Flux production/reference CTests | 66/66 PASS | EM fields, power/force, boundaries, materials, transfer, partition agreement and legacy comparisons |
| Optional Flux–Theseus coupling checks | 6/6 PASS | Conductivity transfer, reader, partition agreement and actual EM power/force delivery |

The initial optional run could not launch two conductivity checks because the
executable had not been built; its dependent comparison was blocked. After building
the missing target, all six unchanged checks passed. Original failure logs remain.
This was a test-launch setup error, not a passing numerical result. No test or
tolerance was weakened.

Theseus's central runner verified that current implementation and test inputs
match its frozen source. Flux's 150-file snapshot matched before these report-only
updates. Full evidence is under `ValidationRuns/flux-library/iteration-035/` in the
project workspace. The existing in-package inventories explain individual tests;
the table below lists every central runner step.

These results establish CPU regression status. The existing source-delivery plots
show actual power/force results. Live EM refresh during a fluid timestep is the
next development task. CUDA execution and coupled PX validation are still future
work. Optional retired-method failure demonstrations were not part of the normal
production suite.

## Central runner inventory for this run

| Check | What was run | Result |
|---|---|---|
| python-dependencies | Python dependencies | PASS |
| cmake-version | Cmake version | PASS |
| compiler-c | Compiler c | PASS |
| compiler-cxx | Compiler cxx | PASS |
| mpi-version | MPI version | PASS |
| configure-standard | Standard configuration | PASS |
| build-standard | Standard build | PASS |
| ctest-standard | Standard CTest suite | PASS |
| configure-axisymmetric | Axisymmetric configuration | PASS |
| build-axisymmetric | Axisymmetric build | PASS |
| ctest-axisymmetric | Axisymmetric CTest suite | PASS |
| integration-cfl | Timestep and CFL — integration | PASS |
| integration-lte-tgv-device | 3D LTE TGV evolution and device parity — integration | PASS |
| integration-helmholtz-lteec | Helmholtz LTEEC 3D evolution and device parity — integration | PASS |
| integration-helmholtz-pirozzoli | Helmholtz Pirozzoli 3D control and device parity — integration | PASS |
| integration-restart | Cartesian Checkpoint Restart — integration | PASS |
| integration-output-schedule | Explicit output schedules — integration | PASS |
| integration-initial-state | Physical Initial States — integration | PASS |
| integration-visualization | Derived Visualization — integration | PASS |
| integration-axis-inviscid-sphere | Axisymmetric Inviscid Sphere — integration | PASS |
| integration-axis-viscous-sphere | Axisymmetric Viscous Sphere — integration | PASS |
| integration-axis-restart | Axisymmetric Checkpoint Restart — integration | PASS |
| integration-px-chamber | CPG PX Chamber — integration | PASS |
| integration-boundary-state | Physical Boundary States — integration | PASS |
| integration-lte-px-chamber | LTE PX Chamber — integration | PASS |
| integration-source-mms | Manufactured source evolution — integration | PASS |
| integration-euler-mms | Periodic CPG Euler MMS spatial convergence — integration | PASS |
| recipe-smoke-vortex-run | Inviscid Isentropic Vortex smoke test — Theseus run | PASS |
| recipe-smoke-cavity-run | Viscous Lid-Driven Cavity smoke test — Theseus run | PASS |
| recipe-smoke-lte-run | Inviscid LTE Vortex smoke test — Theseus run | PASS |
| recipe-cyclic-vortex-run | Isentropic Vortex cyclic regression — Theseus run | PASS |
| recipe-cyclic-vortex-compare | Isentropic Vortex cyclic regression — comparison | PASS |
| recipe-golden-vortex-run | Isentropic Vortex golden regression — Theseus run | PASS |
| recipe-golden-vortex-prepare | Isentropic Vortex golden regression — reference preparation | PASS |
| recipe-golden-vortex-compare | Isentropic Vortex golden regression — comparison | PASS |
| recipe-golden-lte-vortex-run | LTE Vortex golden regression — Theseus run | PASS |
| recipe-golden-lte-vortex-prepare | LTE Vortex golden regression — reference preparation | PASS |
| recipe-golden-lte-vortex-compare | LTE Vortex golden regression — comparison | PASS |
| recipe-golden-cavity-run | Lid-Driven Cavity golden regression — Theseus run | PASS |
| recipe-golden-cavity-prepare | Lid-Driven Cavity golden regression — reference preparation | PASS |
| recipe-golden-cavity-compare | Lid-Driven Cavity golden regression — comparison | PASS |
| recipe-golden-tgv-run | Taylor–Green Vortex golden regression — Theseus run | PASS |
| recipe-golden-tgv-prepare | Taylor–Green Vortex golden regression — reference preparation | PASS |
| recipe-golden-tgv-compare | Taylor–Green Vortex golden regression — comparison | PASS |
| recipe-golden-step-run | Forward-Facing Step golden regression — Theseus run | PASS |
| recipe-golden-step-prepare | Forward-Facing Step golden regression — reference preparation | PASS |
| recipe-golden-step-compare | Forward-Facing Step golden regression — comparison | PASS |
| recipe-golden-channel-prepare | Unforced LTEEC Channel Flow — reference preparation | PASS |
| recipe-golden-channel-run | Unforced LTEEC Channel Flow — Theseus run | PASS |
| recipe-golden-channel-compare | Unforced LTEEC Channel Flow — comparison | PASS |
| recipe-golden-numflux-prepare | HLL/Roe CPU-main field regression — reference preparation | PASS |
| recipe-golden-numflux-run | HLL/Roe CPU-main field regression — Theseus run | PASS |
| recipe-golden-numflux-compare | HLL/Roe CPU-main field regression — comparison | PASS |
| recipe-axis-freestream-prepare | Axisymmetric Euler/CNS sustained freestream preservation — reference preparation | PASS |
| recipe-axis-freestream-run | Axisymmetric Euler/CNS sustained freestream preservation — Theseus run | PASS |
| recipe-axis-freestream-compare | Axisymmetric Euler/CNS sustained freestream preservation — comparison | PASS |
| recipe-cartesian-freestream-prepare | Cartesian 2D Euler/CNS sustained freestream preservation — reference preparation | PASS |
| recipe-cartesian-freestream-run | Cartesian 2D Euler/CNS sustained freestream preservation — Theseus run | PASS |
| recipe-cartesian-freestream-compare | Cartesian 2D Euler/CNS sustained freestream preservation — comparison | PASS |
| recipe-axis-annular-couette-prepare | Axial annular Couette exact steady CNS refinement — reference preparation | PASS |
| recipe-axis-annular-couette-run | Axial annular Couette exact steady CNS refinement — Theseus run | PASS |
| recipe-axis-annular-couette-compare | Axial annular Couette exact steady CNS refinement — comparison | PASS |
| recipe-axis-pipe-poiseuille-prepare | Hagen-Poiseuille exact CNS pipe refinement with viscous heating — reference preparation | PASS |
| recipe-axis-pipe-poiseuille-run | Hagen-Poiseuille exact CNS pipe refinement with viscous heating — Theseus run | PASS |
| recipe-axis-pipe-poiseuille-compare | Hagen-Poiseuille exact CNS pipe refinement with viscous heating — comparison | PASS |
| recipe-planar-ringleb-prepare | Planar subsonic Ringleb exact Euler P2/P3 refinement — reference preparation | PASS |
| recipe-planar-ringleb-run | Planar subsonic Ringleb exact Euler P2/P3 refinement — Theseus run | PASS |
| recipe-planar-ringleb-compare | Planar subsonic Ringleb exact Euler P2/P3 refinement — comparison | PASS |
| recipe-axis-convergence-prepare | Axisymmetric Entropy-Wave Convergence — reference preparation | PASS |
| recipe-axis-convergence-run | Axisymmetric Entropy-Wave Convergence — Theseus run | PASS |
| recipe-axis-convergence-compare | Axisymmetric Entropy-Wave Convergence — comparison | PASS |
| recipe-axis-cns-mms-prepare | Axisymmetric constant-transport CNS MMS P2/P3 refinement — reference preparation | PASS |
| recipe-axis-cns-mms-run | Axisymmetric constant-transport CNS MMS P2/P3 refinement — Theseus run | PASS |
| recipe-axis-cns-mms-compare | Axisymmetric constant-transport CNS MMS P2/P3 refinement — comparison | PASS |
| recipe-local-characteristic-prepare | Local Characteristic Open Boundaries and LTE Chamber — reference preparation | PASS |
| recipe-local-characteristic-run | Local Characteristic Open Boundaries and LTE Chamber — Theseus run | PASS |
| recipe-local-characteristic-compare | Local Characteristic Open Boundaries and LTE Chamber — comparison | PASS |
| recipe-mms-euler-temporal-quick-prepare | Bounded coupled Euler RK3SSP/RK4 temporal convergence — reference preparation | PASS |
| recipe-mms-euler-temporal-quick-run | Bounded coupled Euler RK3SSP/RK4 temporal convergence — Theseus run | PASS |
| recipe-mms-euler-temporal-quick-compare | Bounded coupled Euler RK3SSP/RK4 temporal convergence — comparison | PASS |
| recipe-mms-euler-flux-quick-prepare | Bounded P2 Euler verification across selected production fluxes — reference preparation | PASS |
| recipe-mms-euler-flux-quick-run | Bounded P2 Euler verification across selected production fluxes — Theseus run | PASS |
| recipe-mms-euler-flux-quick-compare | Bounded P2 Euler verification across selected production fluxes — comparison | PASS |
| recipe-mms-cns-quick-prepare | Bounded P2 CNS spatial convergence — reference preparation | PASS |
| recipe-mms-cns-quick-run | Bounded P2 CNS spatial convergence — Theseus run | PASS |
| recipe-mms-cns-quick-compare | Bounded P2 CNS spatial convergence — comparison | PASS |
