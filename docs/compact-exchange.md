# Compact conductivity and source exchange

The compact API exchanges values only on fluid cells shared with the EM mesh.
It leaves the established coefficient/dense-snapshot API available as a CPU
reference. Both use the same material representation, EM solve and conservative
source projection. Production timestepping uses compact refresh with the conserved-state conductivity
sampler. The coefficient/dense path remains available as a CPU reference.

## Static layout and values that change

`SharedMeshSourceProjection::CompactLayout()` returns a deep copy of the cached
local layout. It contains a unique local map ID, receiver order/point count,
conductivity sampling points and compact-source-to-fluid-cell indices.

- Conductivity has one scalar in S/m per declared element-local Q1 material node:
  four per shared quad. Each point declares fluid and EM reference coordinates
  and local element IDs. Shared vertices are sampled independently per element,
  preserving discontinuous material traces.
- Sources have Q in W/m³ and axial/radial force in N/m³. Their buffer order is
  `(compact_cell*3+component)*points_per_cell+node`. Fluid nodes use the existing
  tensor Gauss-Lobatto order. Physical integration weights are not source rates
  and are not transmitted with each refresh.
- Geometry, element maps, sample coordinates and receiver indices are setup data.
  They do not have to accompany each payload. Input values are owned mfem::Vector
  buffers; applications can retain/reuse their allocations. Do not alias the
  fluid-state allocation: a host read of such a view may synchronize its full
  backing allocation. Keep the cached layout unchanged until rebuilding maps.

An `ExchangeTag` carries local layout ID, refresh ID and simulated time. Map IDs
are process-local lifetime identities, not MPI rank identifiers or persistent
checkpoint IDs. Rebuild/new map construction gives a new ID. A successful compact
material transfer requires an exact independently expected tag, a strictly newer
refresh ID and nondecreasing finite time. All ranks must agree on the event ID/time;
local layout IDs and payload lengths may differ. Empty local buffers are valid.
Independent partitions/nonmatching meshes are not supported by this method.

## CPU reference usage

```cpp
const auto layout = maps.CompactLayout();
const flux::ExchangeTag expected{layout.id, refresh_id, scheduled_time};
auto sigma = maps.SampleConductivity(refresh_id, scheduled_time, fluid_sigma);
// A GPU producer can fill the same values directly from the declared sample plan.
maps.TransferConductivity(solver, sigma, expected, exterior_sigma);
const auto report = solver.Solve();
if (!report.converged) { throw std::runtime_error("EM solve failed"); }
maps.Update(solver);
auto sources = maps.CompactSnapshot();
```

Derive `expected` from the receiving controller's schedule and layout, not from
an incoming buffer's tag. Material input validates exact shape, finite/nonnegative
conductivity, solver/mesh identity and the production element-local method.
Failures invalidate current material/projected-source readiness on all ranks.
Replayed, wrong-map and rank-disagreeing inputs are rejected. Rebuilding maps
invalidates earlier layouts, even if the physical coordinates are restored.

`SampleConductivity` is a collective CPU reference helper that evaluates the same
mapped points as the established coefficient path; it is not a GPU sampler.
`TransferConductivity` consumes the buffer without reading fluid state or invoking
a fluid property callback. EM-only material still comes from the CPU exterior
coefficient. Inputs are borrowed only during the call. Source buffers own their
values and retain the last successful compact transfer's tag after solve/project.
Call transfer, solve and projection in that order on the same donor without
intervening material changes; concurrent access to those meshes is unsupported.

## Theseus receiver and controller

The companion Theseus API provides:

- `DeliverCompactFluxPower(source, layout, buffer, expected)`: validate identity
  and receiver shape, then scatter only overlap values.
- `ElectromagneticPowerSource::UpdateCompact(elements, values)`: upload an owned
  compact packet and scatter through an MFEM kernel into held dense storage,
  explicitly zeroing fluid-only cells.
  Invalid IDs, duplicates, malformed/nonfinite values leave sources unavailable.
  Rates are copied without reweighting, clipping or renormalizing.
- `FluxExchange::CompactLayout`, `SampleCompactConductivity`, `RefreshCompact`:
  cache the plan, derive expected identity from the existing clock and publish
  only after successful solve/projection/delivery on every rank. A rejected
  update does not advance the clock; retry can recover.

This stage defines a compact transfer boundary, **not a completed GPU path**.
The CPU sampler may still read the host fluid state, and CPU scatter still fills
and uploads dense held storage if used with a GPU backend. Device LTE sampling,
compact upload/device scatter, staging-buffer management and GPU performance
measurement are subsequent work. The existing source kernel remains unchanged.

## Verification

`FluxCompactBuffers_{1,2,3}Rank` checks curved projection equivalence, empty local
domains, invalid input, replay/rebuild rejection and recovery.
`CompactFluxExchange_{1,2,3}Rank` adds straight/curved material/field/source/RHS,
power and controller-clock equivalence and failed-publication recovery.
`PXCompactFluxExchange_{1,2}Rank` repeats the numerical comparison on the actual
coarse full-device mesh. These are bounded API correctness checks, not EM-domain
sensitivity campaigns. All previous tests remain unchanged.

A separately compiled reference executable links committed Flux57dd64f and
Theseus faaa8f1-compatible headers to capture independent dense CPU rates.
Compact output is compared to those files with the existing direct rate bound
`1e-12 + 1e-8*abs(reference)`. The changing input is a prescribed nonuniform
conductivity, not a new GPU or LTE-state interpolation implementation.

## Measured CPU results: PASS

All19 affected Flux checks and17 Theseus checks pass, including all new1/2/3-rank
small cases and both coarse PX cases. Thirty independently captured receiver
arrays from the committed reference are byte-identical to compact delivery
(26 nonempty arrays and four empty-rank arrays). The installed downstream consumer
also passes.
Material values, electric fields, source rates and source RHS differences are
all exactly zero in the16 recorded case/refresh comparisons. Maximum relative
power error is1.71e-14, below1e-10. No old assertion or tolerance changed.

| Coarse PX data per refresh | Double-precision bytes |
|---|---:|
| Full conserved fluid state, avoided by the intended GPU producer | 2,030,592 |
| Compact conductivity | 43,936 |
| Dense whole-fluid sources | 1,522,944 |
| Compact overlap sources | 527,232 |

Static map metadata is excluded because it is cached once. These are measured
layout payloads, not device-transfer timings. The source receiver now stages only
compact values and fills dense held storage with an MFEM kernel. Local checks
execute that kernel on CPU. See [source scatter](compact-source-scatter.md) for
the algorithm, measured comparisons and device test recipe.

![Measured exchange payload sizes](assets/em-power-source/compact-exchange-payload.png)

The bars compare the avoided whole-fluid data with the overlap-only buffers on
the same3,966-cell fluid/1,373-cell overlap layout. The expected result is a
smaller payload with unchanged numerical results.

![CPU equivalence and deposited-power checks](assets/em-power-source/compact-exchange-equivalence.png)

The table reports actual maximum differences, all zero; comparisons use
`1e-12 + 1e-8*abs(reference)`. The right plot shows actual power errors against the
unchanged1e-10 limit. Equal total power alone is not the equivalence test: every
receiver rate and source RHS is compared too.

[Machine-readable results](compact-exchange-results.json) retain cases, errors,
payloads and every committed-reference comparison. The first independent capture
was blocked by an empty-argument Bash launcher error; its numerical CTests had
passed. A corrected fresh run captured and compared all references successfully.
Full suites remain deferred; GPU execution is not claimed.

