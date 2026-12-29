# Compact heating and force delivery

`ElectromagneticPowerSource::UpdateCompact(elements, values)` now stages only the
compact heating/force packet and fills held source storage through an MFEM kernel.
It avoids constructing a dense host packet or uploading all held rates at each
refresh. The numerical values and existing source interface are unchanged.

## Mapping and memory

The source owns a cached array indexed by fluid cell: its entry is the compact
cell index, or-1 for a fluid-only cell. A fixed map is reused. A changed/reordered
map is checked for valid, unique cell IDs and replaces the cache. Reinitializing
the source invalidates the map cache even if the shape is unchanged.

The CPU Flux packet is validated for size and finite values, then copied into an
owned, reusable compact vector. That vector's `Read()` stages the values to the
device. The kernel obtains held storage with write-only `Write()` and fills every
entry, copying from the mapped compact cell or writing exactly zero. It performs
no arithmetic on rates, clipping or normalization. Each output has one writer.

Held storage keeps the existing `(element*3+component)*dofs+node` layout, where
components are total-energy power, axial force and radial force. The normal source
kernel adds these to total energy and momentum. It adds no velocity-dot-force
term and does not change mass or passive variables.

The source owns both map and staged packet; callers can modify or release their
buffers after update. Invalid input leaves the source unavailable. Correct input
can recover it. Checkpoint `CopyRates` and dense `Update` retain their established
behavior; checkpoint/restore may transfer dense rates at those infrequent events.
Only the per-refresh compact path avoids dense host staging.

One kernel writes the full held array on the device. This also clears sources in
cells removed from a changed overlap and after a preceding dense update. The cell
lookup is uploaded only when constructed or changed. These operations run at EM
refreshes, outside RHS evaluation. Host update calls must not run concurrently
with source application.

## Verification and expected results

The registered `ElectromagneticPowerSource_CPU` check executes the MFEM kernel on
CPU. Its compact portion writes `compact-source-scatter.csv` with21 measured
array/RHS comparisons: seven updates at each of1,4 and16 nodes per cell. All
held rates must exactly equal independently assembled dense arrays, and every
RHS entry must equal both the dense source result and an analytic component value.
The expected maximum difference is exactly zero.

The updates cover out-of-order maps, repeated values/maps, changed maps, reordered
maps, empty overlap, repopulation and reinitialization. Tests mutate caller values
and cell IDs after delivery to check ownership. Additional invalid-size, bad-ID,
duplicate-ID and nonfinite-value checks require rejection and invalidated
readiness; corrected input must recover. Empty fluid domains accept empty packets.
All existing source/parcel tests and their numerical bounds remain in place.

Affected compact Flux, controller, receiver and power-transfer checks compare the
full coupling result against the coefficient/dense reference. Runtime, sibling,
restart and PX checks exercise the normal executable with this scatter. Exact
saved CPU runtime comparisons use matching compiler floating-point flags.

## Reproducing focused tests

With a normal CPU build and configured MPI launcher:

```bash
cmake --build "$BUILD" --target electromagnetic_power_source_tests
ctest --test-dir "$BUILD" --output-on-failure -R '^ElectromagneticPowerSource_CPU$'
```

For device validation, configure with a CUDA-capable MFEM installation and compatible
GPU/toolchain. The source unit test does not itself require Flux or PLATO:

```bash
cmake -S "$SOURCE" -B "$CUDA_BUILD" -DCMAKE_PREFIX_PATH="$GPU_PREFIX" \
  -DPython3_EXECUTABLE="$PYTHON" -DENABLE_CUDA=ON \
  -DCMAKE_CUDA_ARCHITECTURES="$GPU_ARCH" -DBUILD_TESTING=ON
cmake --build "$CUDA_BUILD" --target electromagnetic_power_source_tests
ctest --test-dir "$CUDA_BUILD" --output-on-failure -R '^ElectromagneticPowerSource_CUDA$'
```

The conditional CUDA test runs the same array, RHS, lifecycle and parcel checks
and verifies that the CUDA backend was selected. Its execution is pending on
compatible hardware. CPU results and buffer sizes are not GPU timings or speedups.
The [CPU worker runtime](cpu-worker-runtime.md) now connects independent host
execution of Flux to the normal application. CUDA execution and timing remain
follow-up validation.

## Current results

**All checks pass:**17 focused CTest checks, plus runtime, sibling-domain,
restart and PX startup/evolution integration. All21 measured scatter cases have
exactly zero held-rate and RHS difference. All60 saved CPU runtime checkpoint
payload comparisons and refresh histories are exactly equal using matching build
flags. PX passes32 steps/four refreshes and same-partition restart on one/two ranks.
Current implementation/test/analysis inputs match the recorded hashes.

![Measured source scatter and PX buffer sizes](assets/em-power-source/compact-source-scatter.png)

The left panel compares every held rate and RHS entry with dense/analytic
expectations across21 cases; every measured maximum is zero. The right panel
uses the actual PX layout:3,966 fluid cells,1,373 overlap cells and16 nodes/cell.
Compact source upload is527,232 bytes versus1,522,944 bytes for dense upload,
about34.6% of the previous payload. This is a byte count, not a measured GPU speedup.
[Measured scatter results](compact-source-scatter-results.json).

![Exact CPU runtime comparison](assets/em-power-source/compact-source-runtime-equivalence.png)

Every maximum difference is zero. Each pair uses the same case and partitioning;
this does not compare different MPI partitionings.
[Measured runtime comparison](compact-source-runtime-results.json).
Full suite remains deferred. Device execution remains pending.

To plot completed records, run:

```bash
"$PYTHON" "$SOURCE/tools/plot_compact_source_scatter.py" --build "$BUILD" \
  --px-run "$PX_STARTUP_RESULTS" --output "$PLOTS"
```

The figure shows measured rate/RHS differences against the required zero, and
source-value byte counts derived from the actual one-rank PX checkpoint layout.
The latter compares dense upload with compact upload; it excludes the cached map
and is not a bandwidth measurement.
