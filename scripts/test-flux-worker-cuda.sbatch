#!/usr/bin/env bash
#SBATCH --job-name=flux-worker-cuda
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --partition=ghx4-interactive
#SBATCH --account=bdyp-dtai-gh
#SBATCH --time=00:15:00
# Tests-only example matching the existing GH workflow. Edit account/resources for your site.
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
failed=0
kernels=0
touch "$results/kernel-stage-started"
for test in ElectricalConductivity_standard_CUDA CompactConductivitySampler_CUDA ElectromagneticPowerSource_CUDA ElectromagneticPowerHostCaller_CUDA EMExchangeStress_CPU EMExchangeStress_DEBUG EMExchangeStress_CUDA; do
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
