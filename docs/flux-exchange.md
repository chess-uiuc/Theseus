# Owning the Flux exchange and scheduling refreshes

`Theseus::Coupling::FluxExchange` owns the current solve report and periodic EM
refresh clock. In-process execution owns the stationary Flux solver and fixed
shared-mesh maps. CPU worker execution borrows the remote client and compact
layout; EM fields remain on workers. It publishes power and
force to the existing `ElectromagneticPowerSource` owned by the fluid source
system. Electrical power enters total energy directly; force enters momentum.

The component is host-side. Parent mesh, fluid submesh and initialized source must
outlive it. Coefficients are borrowed only during a refresh. Calls must not overlap
fluid source kernels. All ranks in the parent communicator must call a refresh in
the same order. Scheduling queries and timestep limits are local; the fluid driver
must maintain its usual consistent time/step across ranks.

## Typical integration sequence

Use the normal gas/operator setup so the operator owns the LTE table data needed
for its device-ready gas view. Add the EM source before `Finalize`, which initializes
its mesh layout. Then construct the exchange:

```cpp
auto sources = std::make_unique<Sources::System>();
auto owned = std::make_unique<Sources::ElectromagneticPowerSource>();
auto *power_source = owned.get();
sources->Add(std::move(owned));
rhs.SetSources(std::move(sources));
rhs.Finalize();

Coupling::FluxExchange exchange(parent_mesh, fluid_submesh, em_configuration,
                               {fluid_order, quadrature_order}, *power_source,
                               start_time, em_interval);
ode_solver.Init(rhs);
while (!TimeEventReached(time, final_time))
{
  if (exchange.NeedsRefresh(time))
  {
    fluid_grid.SetFromTrueDofs(solution);
    exchange.Refresh(time, fluid_conductivity, exterior_conductivity);
  }
  double actual_step = LimitTimeStepToEvents(
    exchange.LimitStep(time, nominal_step), time,
    {final_time, next_output_time, next_checkpoint_time});
  rhs.SetStepSize(actual_step);
  ode_solver.Step(solution, time, actual_step);
}
```

The conductivity coefficient evaluates current fluid state through its gas model;
Flux receives conductivity rather than thermodynamic state. The actual DG tests
use that sequence. Normal Simulation now uses the same component through
[FluxRuntime](runtime-flux.md), with fluid-domain startup and explicit EM input.

`Refresh` calls the normal coil solver, using the supplied Flux configuration for
fixed-current or fixed-absorbed-power operation. `RefreshPrescribedLoad` provides
the same publication/scheduling path with manufactured volume loads and boundary
values for verification. Neither method changes the fluid numerical flux or its
dissipation selection. LLF/LFR is the current verification choice, not a production
choice for the target flow accuracy.

## Refresh, failure and lifetime behavior

A successful refresh performs conductivity transfer, solve, conservative source
projection and owned delivery. Before starting, it invalidates the fluid source
and prior EM fields. Conductivity transfer clears old projected output while
retaining the geometry maps; the maps are not rebuilt every refresh.

Every rank must complete projection and delivery before publication is considered
successful. If one rank fails delivery after others copied rates, all sources are
invalidated. `Ready`, `Snapshot` and `LastReport` expose only completed publication.
Failed refreshes leave the successful-refresh count and next event unchanged, so
valid input can retry at the same due time. An unsuccessful refresh never advances
fluid state; callers must stop or retry rather than proceed with stale rates.

Use one exchange per source. The component borrows the source owned by SourceSystem.
Normal application code
should publish its EM rates through the exchange. The DG verification audit briefly
sets that source to zero to compare source-on/off residuals at an identical state,
then restores the exact packet before any accepted step; that audit is not normal
runtime publication.

Destroying the exchange invalidates its published fluid source. Snapshots are deep
copies and survive later updates and exchange destruction. Solver access is read-only;
field/material access still enforces Flux's validity checks. Mesh edits invalidate
the fixed mapping contract; refresh rejects stale geometry. The normal application saves/restores held source rates and the periodic schedule
with [coupled checkpoints](runtime-flux.md#checkpoint-and-restart). Repartitioned
restart, mesh reconstruction and fluid-step rollback require separate support.

## Periodic schedule

An initial refresh is required at `start_time`. After successful refresh number n,
the next event is `start_time + n*em_interval`; integer indexing avoids accumulating
successive additions. The interval must be finite, positive and large enough to
produce a distinguishable forward time. Schedule parameters must agree across
ranks. Refresh times must be due and agree across ranks; skipped or backward times
are rejected.

`Ready()` means sources were successfully published. It does not mean a scheduled
refresh may be skipped. Before each fluid step, call `NeedsRefresh` and use
`LimitStep`. The latter rejects stepping before a due refresh succeeds and clips
the nominal step to the next EM event. Keep the nominal step separate from the
shortened actual step. Existing output/final-time limits can shorten it further.
A step ending on an EM event uses its previously frozen source throughout RK;
the new source is computed before the next step.

[Focused results, scheduling plots and actual DG results](exchange-controller-results.md).

For owned parent/submesh startup and retained boundary names, use
[SharedFluidMesh](shared-fluid-mesh.md). Construct it before the exchange and
retain it for the exchange lifetime.


## Saving held rates and the clock

`CheckpointState(rates)` copies the owned power/force vector and returns the clock
origin, interval, last/next event and successful count. Before the first refresh,
the saved vector is empty and the first event is still due. A failed refresh
cannot be saved as a usable held source.

`Restore(clock, rates, fluid_time)` is a collective host operation. It validates
that the clock agrees across ranks, brackets the saved fluid time and follows the
original periodic schedule. It validates/copies rates through the normal source
update path. Any invalid packet leaves sources unavailable on every rank.
It does not interpolate material or solve fields.

After restoring a nonempty history, `Ready` and `LimitStep` can use the held rates.
`Snapshot`, `LastReport` and solver fields remain unavailable until the next
scheduled refresh rebuilds the EM solution. This prevents callers from confusing
restored fluid sources with newly solved fields. The normal runtime checkpoint
reader additionally verifies file format, mesh identity and EM parameters.

## Normal CPU worker execution

Set `em_coupling.execution` to `cpu_workers` in the normal case. The launcher adds
one CPU worker per fluid rank and the runtime performs the fixed mesh/configuration
handoff. Only compact conductivity and source fields cross at refreshes. Local
field/snapshot access is unavailable on a remote exchange; refresh reports and
held fluid sources remain available. See [CPU worker runtime](cpu-worker-runtime.md)
for lifecycle, checkpoint rules, tests and device validation.
