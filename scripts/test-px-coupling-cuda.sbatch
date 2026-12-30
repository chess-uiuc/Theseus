#!/usr/bin/env bash
#SBATCH --job-name=px-coupling-cuda
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --account=bdyp-dtai-gh
#SBATCH --time=02:00:00
# Choose your normal GPU batch partition at submission; edit time/resources for the site.
set -uo pipefail
: "${THESEUS_SOURCE:?}" "${FLUX_SOURCE:?}" "${TPL_PATH:?}" "${PYTHON:?}" "${CAMPAIGN_ROOT:?}"
THESEUS_BUILD="${THESEUS_BUILD:-$CAMPAIGN_ROOT/build-flux-cuda}"
results="${TEST_RESULTS:-$CAMPAIGN_ROOT/results-${SLURM_JOB_ID:?}}"
mkdir "$results" || exit 2
export PYTHON
# Preserve the site compiler and GPU-aware MPI environment inherited from submission.
cd "$THESEUS_SOURCE" || exit 2
exec > >(tee "$results/batch.log") 2>&1
set -x
cp "$THESEUS_BUILD/CMakeCache.txt" "$results/CMakeCache.txt" || exit 2
nvidia-smi -L > "$results/gpus.txt" || exit 2
"$PYTHON" scripts/flux_worker_provenance.py "$results/before.json" "$THESEUS_SOURCE" "$FLUX_SOURCE" "$THESEUS_BUILD/theseus" || exit 2
printf 'stage\tstatus\n' > "$results/stages.tsv"
PX_DATABASE="$TPL_PATH/database"
configured_database=$(sed -n 's/^PLATO_DB_PATH:[^=]*=//p' "$THESEUS_BUILD/CMakeCache.txt")
if [[ -n "$configured_database" ]]; then PX_DATABASE="$configured_database"; fi
failed=0
kernels=0
touch "$results/kernel-stage-started"
for test in PXCouplingExecutionTests FluxWorkerDeviceReaderTests ElectricalConductivity_standard_CUDA CompactConductivitySampler_CUDA ElectromagneticPowerSource_CUDA ElectromagneticPowerHostCaller_CUDA EMExchangeStress_CPU EMExchangeStress_DEBUG EMExchangeStress_CUDA; do
  # CTest succeeds with zero discovered tests unless explicitly checked.
  if ctest --test-dir "$THESEUS_BUILD" -N -R "^${test}$" | tee "$results/$test-discovery.log" | grep -q 'Total Tests: 1'; then
    if ctest --test-dir "$THESEUS_BUILD" --output-on-failure -V -R "^${test}$" > "$results/$test.log" 2>&1; then
      printf '%s\tPASS\n' "$test" >> "$results/stages.tsv"
    else
      printf '%s\tFAIL\n' "$test" >> "$results/stages.tsv"
      failed=1; kernels=1
    fi
  else
    printf '%s\tBLOCKED\n' "$test" >> "$results/stages.tsv"
    failed=1; kernels=1
  fi
done
# Keep the new stress measurements with this job's other returned results.
for stress_backend in cpu debug cuda; do
  stress_csv="$THESEUS_BUILD/tests/em-exchange-stress-$stress_backend/em-exchange-stress.csv"
  if [[ -f "$stress_csv" && "$stress_csv" -nt "$results/kernel-stage-started" ]]; then
    cp -p "$stress_csv" "$results/EMExchangeStress-$stress_backend.csv" || failed=1
  fi
done
for device in cpu cuda; do
  if [[ "$device" == cuda && "$kernels" != 0 ]]; then
    printf 'runtime-cuda\tBLOCKED\n' >> "$results/stages.tsv"
    continue
  fi
  if "$PYTHON" scripts/run_tests.py run-test flux-worker-device \
    --source "$THESEUS_SOURCE" --build-axisymmetric "$THESEUS_BUILD" \
    --prefix "$TPL_PATH" --python "$PYTHON" --device "$device" --ranks 2 \
    --results "$results/runtime-$device" > "$results/runtime-$device.log" 2>&1; then
    printf 'runtime-%s\tPASS\n' "$device" >> "$results/stages.tsv"
  else
    printf 'runtime-%s\tFAIL\n' "$device" >> "$results/stages.tsv"
    failed=1
  fi
done
# Full coarse PX geometry: actual CUDA fluid ranks and CPU Flux workers,
# including one/two pairs, four refreshes, 32 steps and restart between events.
if [[ "$kernels" != 0 ]]; then
  printf 'full-px-cuda\tBLOCKED\n' >> "$results/stages.tsv"
  failed=1
else
  mkdir "$results/full-px-cuda" || exit 2
  if (
    cd "$results/full-px-cuda" || exit 2
    "$PYTHON" "$THESEUS_SOURCE/tests/px_coupling_startup_test.py" \
      --source "$THESEUS_SOURCE" --executable "$THESEUS_BUILD/theseus" \
      --database "$PX_DATABASE" --device cuda --execution cpu_workers
  ) > "$results/full-px-cuda.log" 2>&1; then
    printf 'full-px-cuda\tPASS\n' >> "$results/stages.tsv"
  else
    printf 'full-px-cuda\tFAIL\n' >> "$results/stages.tsv"
    failed=1
  fi
  if [[ -f "$results/full-px-cuda/px-coupling-startup-results.json" ]]; then
    "$PYTHON" "$THESEUS_SOURCE/tools/plot_px_coupling_evolution.py" \
      --results "$results/full-px-cuda/px-coupling-startup-results.json" \
      --output "$results/full-px-cuda/plots" || failed=1
  fi
fi
"$PYTHON" scripts/flux_worker_provenance.py "$results/after.json" "$THESEUS_SOURCE" "$FLUX_SOURCE" "$THESEUS_BUILD/theseus" || failed=1
if cmp -s "$results/before.json" "$results/after.json"; then
  printf 'unchanged-inputs\tPASS\n' >> "$results/stages.tsv"
else
  printf 'unchanged-inputs\tFAIL\n' >> "$results/stages.tsv"
  failed=1
fi
"$PYTHON" tools/plot_flux_worker_device.py "$results/runtime-cpu" || failed=1
if [[ -d "$results/runtime-cuda" ]]; then
  "$PYTHON" tools/plot_flux_worker_device.py "$results/runtime-cuda" || failed=1
fi
cat "$results/stages.tsv"
printf '%s\n' "$failed" > "$results/exit-status.txt"
exit "$failed"
