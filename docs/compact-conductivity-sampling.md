# Conserved-state-first conductivity sampling

`CompactConductivitySampler` evaluates the fluid conserved polynomial at the
compact material points, then evaluates the concrete LTE gas model there. The
kernel is written with MFEM device execution; local tests execute it on CPU.
The normal EM runtime uses this sampler at scheduled refreshes. It does not
select separate GPU/CPU backends for the two solvers.

## Which interpolation comes first?

For a declared material point x_q, use

    sigma_q = sigma_LTE(sum_j N_j(x_q) U_j).

Here U contains density, both momentum densities and total-energy density.
The LTE model removes kinetic energy and recovers temperature before looking up
conductivity. Do not interpolate velocity or temperature separately as a
substitute: those are nonlinear functions of conserved state.

Computing conductivity at fluid nodes first and transferring that interpolant is
instead

    sigma_q = sum_j N_j(x_q) sigma_LTE(U_j).

The two expressions generally differ at non-nodal points. Neither is universally
more accurate for every finite-order field; we preserve the first expression
because it matches the established CPU method and the resolved fluid state.
Changing this approximation during a GPU port would mix two separate changes.

The current shared-cell Flux material points are Q1 corners. The fluid GLL basis
also has those corners, so the reconstruction is a direct gather there. Computing
sigma at all16 p3 fluid nodes first adds work without improving these four values.
These are material nodes, not the p2 electric-field unknowns. No fluid-state field
is constructed or advanced on the EM mesh. Flux subsequently interpolates its Q1
conductivity within elements for assembly, as before; this is a separate step.

## Interface and memory behavior

Construct the sampler once from the fluid vector FE space and the unchanged
`CompactExchangeLayout`. It caches reference-basis stencils and actual vector
DOF indices, supporting both MFEM storage orderings and element-local traces.
Exactly zero shape coefficients are omitted without tolerance-based pruning.
At non-nodal points the actual FE shape functions supply the reconstruction.
The bound scalar value-mapped quad space and mesh must remain unchanged.

```cpp
Theseus::Coupling::CompactConductivitySampler sampler(fluid_space, layout);
flux::CompactConductivityBuffer sigma;
// device_gas must be the concrete device-ready LTE value, e.g. dc.gas.
sampler.Sample(fluid_state, device_gas, refresh_id, time, sigma);
exchange.RefreshCompact(time, sigma, exterior_sigma);
// FluxRuntime instead samples inside RefreshCompactSampled, so failures
// invalidate old sources before propagating to the time loop.
```

The sampler reads state with `Read()` and never calls `HostRead()` on that
allocation. Only its independent compact conductivity output is read on the host.
Caller-owned output storage is reused. State is reconstructed in kernel-local
four-component storage; no full fluid-state host staging buffer is created.
Only declared overlap points are sampled, including zero-point ranks.

The caller supplies valid device table views whose owning storage outlives the
kernel. No host virtual gas interface or callback is captured. Original and
Helmholtz LTE table types are supported. Density, finite state, material energy
bounds, table availability, FE-space identity/sequence and refresh metadata are
checked. Invalid results do not receive a valid output tag; ranks reject the
sample collectively. Zero conductivity remains zero. There is no added floor,
clipping or extrapolation. Existing EOS recovery behavior is retained.

The current implementation supports the canonical2-D four-equation state. A
new/repartitioned space or rebuilt exchange layout requires a new sampler.
The downstream compact API retains geometry/refresh validation before EM use.
The application must finish the relevant fluid/source update before sampling;
concurrent mutation of state, maps or table storage is unsupported.

## Verification and reproduction

`CompactConductivitySampler_{1,2,3}Rank` compares the kernel against host LTE
property evaluation for p1/p3, both storage orderings, curved partially overlapping
meshes, original/Helmholtz tables and changed state. Empty-EM/empty-fluid ranks,
invalid layouts/state/table/metadata and physical zero conductivity are covered.
Pointwise conductivity bound is `1e-10 + 1e-10*abs(host_reference)`, the existing
conductivity-test criterion. No earlier test or limit is changed.

A separate exact synthetic example has density2, e=500+2T and a table storing
sigma=T² at100/200/300K. At a non-nodal midpoint, state-first gives40000S/m;
conductivity-first gives50000S/m. Both actual computations are checked against
independent exact expectations. This illustrates sequencing, not a PX material law.

Build the new target in the normal matching-MFEM/Flux configuration, then:

```bash
cmake --build "$BUILD" --target compact_conductivity_sampler_tests --parallel 2
ctest --test-dir "$BUILD" --output-on-failure -R '^CompactConductivitySampler_'
"$PYTHON" "$SOURCE/tools/plot_compact_conductivity.py" --build "$BUILD" --output PLOTS
```

A matching CUDA build registers `CompactConductivitySampler_CUDA` and compiles
the test as CUDA. Run that target/test on GPU hardware before claiming device
execution. CUDA compilation/runtime are pending here. CPU results do not prove
that the full hybrid solver works or establish GPU speedup.

## Measured CPU results: PASS

All14 affected CPU checks pass. The sampler's three MPI checks were rerun after
correcting a CSV column label; they pass with unchanged numerical criteria.
The96 table/order/storage/location/rank/update comparisons include both current
material corners and standalone non-nodal diagnostic points. The latter do not
alter the production Flux material map. Maximum absolute conductivity difference
from host LTE is5.3291e-15 S/m, using at most3.9027e-6 of the allowed error.
Physical zero, invalid layout/table/state/metadata and fail-closed tags pass.

![Measured kernel versus host LTE](assets/em-power-source/compact-conductivity-equivalence.png)

Every dot is an actual case maximum normalized by its pointwise tolerance.
Values must remain at or below the dashed1 line; dots at0 are exact matches.
The kernel ran on CPU. These plots do not establish CUDA execution or speedup.

![Actual results for both sequencing operations](assets/em-power-source/conductivity-sequencing.png)

Both computations match their independent exact expectations. This example is
synthetic and non-nodal:40,000 versus50,000 S/m. At the current shared material
corner nodes the two sequences coincide. It does not show an error in the
existing PX calculation.

[Machine-readable results](compact-conductivity-results.json) retain all measured
records. Full suites remain deferred. Next work is device scatter/backend/runtime
integration and execution of the registered CUDA check on GPU hardware.


## Runtime use

`FluxRuntime` owns the fixed sampler and a reusable compact conductivity buffer.
After RHS finalization, its refresh callback calls
`RHSOperatorBase::SampleElectricalConductivity`. The concrete RHS implementation
uses `device_cache.gas`, whose table views refer to the RHS-owned device data.
The host virtual dispatch selects that implementation; the kernel captures only
the concrete LTE model. Original and Helmholtz LTE models are supported.

`FluxExchange::RefreshCompactSampled` invalidates old sources before invoking
this producer, then transfers conductivity, solves, projects and delivers compact
sources. A producer failure on any rank rejects the event on every rank. The
clock advances only after successful publication; a corrected retry uses the
same event. Sampling and refresh calls are collective, outside RHS kernels.

See [runtime refresh verification](compact-runtime-refresh.md) for checks and
saved CPU baseline comparison. [Source delivery](compact-source-scatter.md) uses
an owned compact staging vector and an MFEM scatter kernel into held storage.
