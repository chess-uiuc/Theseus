# Runtime LTE / Flux coupling

**Simulation can now call Flux directly during an axisymmetric LTE run.**
Theseus evaluates electrical conductivity from its current conservative fluid
state and LTE tables. Cached shared-mesh maps transfer that conductivity to Flux.
Flux solves the frequency-domain coil problem and returns deposited power and
Lorentz force to the owned fluid source. No preCICE process or separate fluid/EM
mesh search is used.

## Build and run

Use an installed Flux package built against the same MFEM installation as Theseus,
plus the existing PLATO installation/database for LTE tables:

```bash
cmake -S . -B build \
  -DCMAKE_PREFIX_PATH="$DEPENDENCY_PREFIX" \
  -DAXISYMMETRIC=ON -DTHESEUS_WITH_PLATO=ON \
  -DTHESEUS_WITH_FLUX=ON -DFlux_DIR="$FLUX_CMAKE_DIRECTORY"
cmake --build build --target theseus --parallel 2
bash scripts/run_theseus.sh -e build/theseus -c case.json -p 2 -r cpu
```

`FLUX_CMAKE_DIRECTORY` contains `FluxConfig.cmake`, normally under an installed
prefix's `lib/cmake/Flux`. `THESEUS_WITH_FLUX` defaults to OFF. A build without it
still runs ordinary Theseus cases and rejects input requesting EM coupling.
`THESEUS_TEST_FLUX_COUPLING` independently enables the library verification harness.

Add the following blocks to a complete axisymmetric case, including the relevant
boundary conditions from [fluid-domain startup](fluid-domain-startup.md):

```json
{
  "runTime": {
    "gas_model": "lte",
    "numerical_flux": "LFR",
    "gas_mixture": "air11",
    "plato_solver": "LTE_table_rhoT_(air11)",
    "use_nc_mesh": false,
    "fluid_domain": {
      "attributes": [1],
      "cut_boundary_name": "FluidWall"
    },
    "em_coupling": {
      "order": 3,
      "frequency": 450000,
      "coil_radius": 0.017,
      "coil_positions": [0.063],
      "absorbed_power": 20,
      "refresh_interval": 0.000001,
      "exterior_conductivity": 0,
      "relative_tolerance": 1e-12,
      "absolute_tolerance": 1e-12,
      "maximum_iterations": 1000,
      "write_history": false
    }
  }
}
```

This is an input excerpt showing units and field names, not a PX operating point.
Set the case's LTE table bounds, initial state, geometry and boundaries for the
intended calculation. The runtime tests generate complete examples with all these
fields in [flux_runtime_integration_test.py](../tests/flux_runtime_integration_test.py).

Presence of `em_coupling` enables the exchange. The example's order, frequency,
coil radius/positions, absorbed power and refresh interval are required. Frequency
is Hz, positions/radius are meters, power is W and interval is seconds. Radius and
interval must be positive; power and exterior conductivity must be nonnegative.
Relative/absolute solver tolerances are nonnegative and at least one is positive.
Their defaults are both 1e-12; the default maximum iteration count is 1000.

`absorbed_power` is the target deposited **inside the cells shared by the fluid and EM domains**.
The runtime uses Flux's fixed-absorbed-power excitation and tagged-element power
integration, with element-local material and regular/recovered magnetic fields.
`fluid_domain.attributes` selects fluid cells. Optional `em_coupling.attributes`
selects EM cells from the same geometric root; omitting it retains the full root
as the EM mesh. No separate plasma selection is needed: normalization uses their
intersection. Exterior conductivity is one constant for EM-only cells, default
zero. Fluid-only cells receive exactly zero EM power and force.

For example, fluid attributes `[2,3]` and EM attributes `[1,2]` share only attribute
2. The root is used for geometry and ownership, while Flux solves only attributes
1/2. Both selections must be connected, overlap, and use positive IDs present in
the root. The EM selection must contain all coil source points. Fluid boundary
conditions still come from fluid extraction and its explicit cut name; the EM
cut does not create a fluid boundary. See [the runtime test and plots](sibling-runtime-results.md).

Use a spatial-resolution study before relying on a current prediction. The
[verification results](runtime-flux-results.md) show a coarse case with correct
power delivery but a strongly incorrect current relative to refined solutions.

The fluid source projection uses an integration order of at least 16, increasing
with EM/fluid polynomial orders to integrate the stored field products. The
verified cases use fluid P2 with EM P3 and P8. Straight and curved domain extraction is supported. Both meshes stay fixed after startup.

Choose a conducting LTE mixture for positive absorbed power. The installed air5
mixture contains only neutral species and supplies zero electrical conductivity;
a positive heating target therefore fails. Air11 includes ions and electrons.
The runtime accepts `lte` and `lte_helmholtz`; the real-table coupled coil tests
currently exercise standard `lte`. Helmholtz conductivity also has analytic
property tests; a coupled Helmholtz operating case still needs verification.

## Source and timestep behavior

The exchange is two-way through material and sources: fluid state determines
conductivity; conductivity determines the solved EM fields and deposited sources;
those sources change the next fluid state. The EM approximation uses stationary
Ohm's law `J = sigma*E`, without a fluid-motion-induced current term.

Flux deposited power is the fluid **total-energy** source. Lorentz force is the
momentum source:

```
d(rho*E)/dt = Q_Flux
d(rho*u_z)/dt = f_z
d(rho*u_r)/dt = f_r
```

Internal energy is total energy minus kinetic energy, so momentum forcing changes
their division. This is the chosen stationary-EM energy convention. Configured
fluid sources remain active alongside the appended EM source.

The first EM refresh occurs at time zero. Subsequent events use integer multiples
of `refresh_interval`. Sources stay fixed through the intervening fluid/RK steps;
the nominal fixed/adaptive timestep is shortened to land at the next EM event.
A refresh failure invalidates its sources and stops the simulation before another
fluid step. The component's same-time retry API is available to callers; normal
Simulation currently stops rather than retrying automatically.

## Checkpoint and restart

With EM coupling enabled, normal fluid checkpoints also save the held power and
axial/radial force rates, the original refresh origin and interval, last/next
refresh times, and successful refresh count. A checkpoint between EM updates
contains the *current* fluid state but sources computed from an *earlier* fluid
state. Restoring the held rates preserves the uninterrupted calculation.

Use the normal checkpoint settings, for example:

```json
"checkpoint": {
  "enabled": true,
  "directory": "Checkpoints",
  "step_interval": 10
}
```

To resume, keep the same output/checkpoint directory and add `"restart_cycle": 10`
inside this block, or select the checkpoint through `run_theseus.sh -C 10`.
Keep the mesh, MPI partition, discretization, EM parameters and fluid physics the
same. Extend the requested final time/step limit as needed. Exact restart has
been tested with fixed fluid timesteps; adaptive-step controller history is a
separate requirement before claiming exact adaptive restart.

Each cycle directory contains the usual conservative fluid files plus one
`em-rank-N.chk` per MPI rank, including ranks with no fluid cells. Each EM file
has a versioned JSON header followed by native binary `mfem::real_t` source rates
in `(element*3+component)*dofs+node` order. Components are W/m³, axial N/m³ and
radial N/m³. The header includes the local parent mesh and fluid-element map;
normal checkpoint metadata checks ranks, order and floating-point representation.
Keep the entire checkpoint directory together when copying it.

Restart loads these rates directly. It does not solve Flux early. At a saved
refresh time, the next normal fluid-loop iteration performs exactly one EM
refresh. A cycle-zero checkpoint saved before the first solve instead restores
an empty source and the initial due event. EM fields and solve reports are
rebuilt at the next refresh; they are not needed to apply the held sources.

Missing/truncated files, nonfinite rates, inconsistent clocks, changed meshes
or changed EM settings stop the restart before fluid stepping. Coupled and
uncoupled checkpoints cannot be interchanged. Older fluid-only checkpoints from
EM runs lack the required held sources and therefore cannot resume this coupled
calculation exactly. Ordinary uncoupled checkpoints keep their existing format.

See [restart results and plots](flux-restart-results.md). Run the registered
checker through the usual harness:

```bash
"$PYTHON" tests/flux_restart_integration_test.py --source "$PWD" \
  --executable "$PWD/build/theseus" --database "$DEPENDENCY_PREFIX/database" --device cpu
```

## Inspect the exchange

`write_history=true` creates `em-exchange-rank-N.csv` in the output directory,
with one row per successful refresh. Restart writes a separate
`em-exchange-restart-cycle-C-rank-N.csv` segment so earlier history is preserved. It is off by default and adds per-rank I/O
when enabled. `power_W` is global fluid absorption repeated in each rank's file;
conductivity sample counts and extrema are local. An empty-fluid rank has zero
samples and zero extrema. `coil_current_A` is the signed normalized coil current;
`next_refresh` and `refresh_count` show the scheduled event and successful count.

Conductivity is evaluated through the host point-property overload of
`GasModelInterface::EvaluateProperties`. The source kernels retain concrete
device gas/table views. This CPU sampler performs work only at EM refreshes.
See [results and plots](runtime-flux-results.md) and [the test inventory](verification.md).

For the registered integrated check, use the shared Python environment:

```bash
"$PYTHON" tests/flux_runtime_integration_test.py --source "$PWD" \
  --executable "$PWD/build/theseus" --database "$DEPENDENCY_PREFIX/database" --device cpu
```

The checker calls `run_theseus.sh`; launcher/device policy stays in that harness.
The central runner detects Flux in prepared build caches. For a full suite with
runtime coupling enabled, pass `--flux-dir "$FLUX_CMAKE_DIRECTORY"` to
`scripts/run_tests.py`; it enables Flux and its harness in the axisymmetric build.

The verification baseline uses LLF/LFR. The intended production direction is
Pirozzoli with LTE-compatible dissipation; dissipation configuration/integration
is still outstanding, along with evaluating Helmholtz LTE for production flows.

See [retaining physical surfaces in the root](physical-fluid-surfaces.md) for separate labels, curved geometry and EM-boundary separation.
