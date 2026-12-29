# Fluid-side heat and force energy checks

**The existing Theseus source path passes the fluid-energy checks.** Four focused
checks pass. No production source equation or EM runtime integration was changed;
the full suite remains deferred. These tests establish fluid bookkeeping for
prescribed heat and force, not complete EM-to-moving-fluid power conservation.

For volumetric thermal heating Q and force f, the required rates are
`d(rho)/dt=0`, `d(rho*u)/dt=f`, `d(rho*E)/dt=Q+u dot f`.
The force changes kinetic energy. Adding its work to total energy preserves the
intended internal-energy increase Q. Omitting work would spuriously change internal
energy as momentum changes; adding it twice would also give the wrong temperature.

The test uses the actual registered affine heat and constant-force evaluators,
`System::AddStage`, and their normal MFEM kernels. A test-only RK4 driver advances
a uniform parcel; it is not a Theseus flow simulation or its production integrator.
Independent expectations are `p(t)=p(0)+f*t`,
`internal(t)=internal(0)+Q*t`, `kinetic(t)=|p(t)|^2/(2*rho)`,
`total(t)=internal(t)+kinetic(t)`.

Five cases cover heat-only, force-only, and combined forcing with aligned, opposed
and initially orthogonal velocity. Densities are 0.5,1.3,2 kg/m³, with 1,3,4,10,16,64 steps
over 1 s. An unrelated quadrature weight 7.5 must not multiply these physical rates.
The test checks each instantaneous source rate and every stored state component,
internal energy and unchanged density. Allowed error is absolute 1e-10 plus
relative 1e-10 in the corresponding SI units.

| Check | Expected | Actual |
|---|---|---|
| Density and momentum | Fixed density; p=p0+f*t | PASS |
| Internal energy | Initial internal energy +Q*t, including force-only Q=0 | PASS |
| Total energy | Internal +kinetic, force work counted once | PASS |
| Source-only histories over all cases/densities/step counts | Error/allowance <=1 | Largest fraction 6.58e-06 |
| Energy-density history error | Absolute 1e-10 +relative 1e-10 | Largest absolute error 4.62e-14 J/m³ |

![Actual source histories versus closed parcel solutions](assets/fluid-source-energy/fluid-energy-histories.png)

Lines are exact expectations and circles are actual kernel/RK4 results. Force-only
flow gains kinetic energy while internal energy stays constant. Heat-only and
combined-heating internal-energy curves coincide because both have the same Q. Opposed force
removes kinetic energy while positive heat still increases internal energy.

![Energy gains and errors against declared limits](assets/fluid-source-energy/fluid-energy-errors.png)

Left: every error stays below its allowance for every step count. Right: actual
energy gains (bars) match exact values (crosses). Negative mechanical work is
physically expected in opposed flow; it is not an error or missing heating.

## Current focused inventory

| CTest | Expected | Actual |
|---|---|---|
| `SourceTerms_CPU` | PASS | PASS |
| `SourceTerms_MPI_CPU` | PASS | PASS |
| `SourceKernelLanguageTests` | PASS | PASS |
| `FluidSourceEnergy_CPU` | PASS | PASS |

The recorded fluid-only PLATO-enabled CPU build, with the optional Flux harness disabled, registered
72 CTests. Four ran; 68 are NOT RUN. That recorded build preceded the new electrical-power source; see the latest
[EM power source results](em-power-source-results.md) for current catalog counts.
Earlier reports retain the counts from their recorded builds. No complete central
suite result is claimed. [Machine-readable results](fluid-source-energy-results.json).

```bash
cmake --build BUILD --target fluid_source_energy_tests source_terms_tests --parallel 4
ctest --test-dir BUILD --output-on-failure \
  -R '^(FluidSourceEnergy_CPU|SourceTerms_CPU|SourceTerms_MPI_CPU|SourceKernelLanguageTests)$'
```

CUDA builds also register `FluidSourceEnergy_CUDA`; run the same test after building
`fluid_source_energy_tests` with compatible CUDA/MFEM and `ENABLE_CUDA=ON`.
CUDA execution remains pending. Host RK4 state updates are only the test driver;
actual source evaluation uses concrete device-ready evaluators, not host callbacks.

## What must be checked before live EM integration

Flux currently computes electrical current from sigma and E without fluid velocity.
The parcel checks above accept prescribed Q and f as external inputs. They do not
show that a moving fluid's heat plus mechanical work equals power supplied by that
stationary EM calculation. That requires a separate decision/check of the EM/flow
approximation before claiming a joint power balance. No velocity-dependent current
model or EM power correction was silently added here.

The next EM adapter should reuse the existing source convention and add thermal
heating alongside force work once. It still needs real source-array delivery,
fluid RHS integration and stage/update scheduling. Those have not been implemented.

The selected initial EM adapter now consumes deposited electrical power P directly
as total-energy input, with force affecting its kinetic/internal partition. It does
not treat P as the prescribed thermal Q used in these tests. The source and
[snapshot delivery checks](em-power-source-results.md) are implemented separately;
the thermal tests and their expectations are unchanged.
