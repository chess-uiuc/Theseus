#!/usr/bin/env bash
# Explicit physical investigation, deliberately outside the regression framework.
set -euo pipefail
if [[ ${1:-} == --help || $# -lt 3 ]]; then
  echo 'Usage: run-campaign.sh coupled|frozen BUILD OUTPUT [SNAPSHOT LEGACY_EM_MESH]'
  echo 'Requires PYTHON and an axisymmetric PLATO/Flux-enabled build; MPIEXEC and MPI_ARGS may be set.'
  echo 'Use a new OUTPUT directory. Frozen mode runs the complete resolution/extent campaign.'
  echo 'This can take hours. It retains nonzero comparison exits and continues independent cases.'
  exit 0
fi
mode=$1
build=$(cd "$2" && pwd)
output=$3
source=$(cd "$(dirname "$0")/../.." && pwd)
: "${PYTHON:?Set PYTHON to the documented shared interpreter}"
MPIEXEC=${MPIEXEC:-mpiexec}
# MPI_ARGS is an intentional whitespace-separated list of launcher options.
read -r -a mpi_args <<< "${MPI_ARGS:-}"
case_dir="$source/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain"
if [[ -e "$output" ]]; then echo "Output already exists: $output" >&2; exit 2; fi
mkdir -p "$output"
output=$(cd "$output" && pwd)
export MPLCONFIGDIR=${MPLCONFIGDIR:-"$output/matplotlib"}
status=0
# Each step has a separate exit record. Failed/missing results remain failures.
run_step() {
  local name=$1
  shift
  local code=0
  "$@" > "$output/$name.log" 2>&1 || code=$?
  printf '%s\n' "$code" > "$output/$name.exit"
  if [[ $code -ne 0 ]]; then status=1; fi
}
printf '%s\n' "mode=$mode" "source=$source" "build=$build" > "$output/provenance.txt"
git -C "$source" rev-parse HEAD >> "$output/provenance.txt"
git -C "$source" diff --binary > "$output/source.patch"
# Copy all study programs/configuration, including untracked additions, for reruns.
mkdir -p "$output/source"
cp -R "$source/tools" "$source/tests" "$source/studies" "$output/source/"
mkdir -p "$output/source/TestCases/Axisymmetric/NavierStokes/PXChamber"
cp -R "$case_dir" "$output/source/TestCases/Axisymmetric/NavierStokes/PXChamber/"
if [[ $mode == coupled ]]; then
  study="$case_dir/em-study.json"
  "$PYTHON" -c 'import json,sys; print("\n".join(c["id"] for c in json.load(open(sys.argv[1]))["cases"]))' "$study" > "$output/cases.txt"
  while IFS= read -r id; do
    run_step "setup-$id" "$PYTHON" "$source/tools/prepare_px_em_study.py" \
      --source "$source" --mesh-tool "$build/px_coupling_mesh" --study "$study" --output "$output" --case "$id"
    if [[ $(cat "$output/setup-$id.exit") != 0 ]]; then continue; fi
    run_step "geometry-$id" "$MPIEXEC" "${mpi_args[@]}" -n 1 "$build/tests/px_domain_verification" \
      "$output/$id/px-shared-root-q3.mesh" "$case_dir/full-device-coarse-fluid-q3.mesh" \
      "$case_dir/config-startup.json" "$output/$id/geometry-audit.json"
    run_step "solve-$id" "$MPIEXEC" "${mpi_args[@]}" -n 1 "$build/tests/px_em_study" \
      "$output/$id/px-shared-root-q3.mesh" "$case_dir/full-device-coarse-fluid-q3.mesh" \
      "$case_dir/config-startup.json" "$study" "$output/$id/solution"
  done < "$output/cases.txt"
  control=$("$PYTHON" -c 'import json,sys; print(json.load(open(sys.argv[1]))["mpi_control_case"])' "$study")
  run_step mpi-control "$MPIEXEC" "${mpi_args[@]}" -n 2 "$build/tests/px_em_study" \
    "$output/$control/px-shared-root-q3.mesh" "$case_dir/full-device-coarse-fluid-q3.mesh" \
    "$case_dir/config-startup.json" "$study" "$output/$control-mpi2/solution"
  run_step compare "$PYTHON" "$source/tests/compare_px_em_study.py" --directory "$output" --study "$study" --output "$output/comparison.json"
  run_step plot "$PYTHON" "$source/tools/plot_px_em_study.py" --directory "$output" --study "$study" --output "$output/plots"
elif [[ $mode == frozen ]]; then
  if [[ $# -ne 5 ]]; then echo 'Frozen mode requires SNAPSHOT and LEGACY_EM_MESH' >&2; exit 2; fi
  snapshot=$4
  mesh=$5
  study="$case_dir/snapshot-study.json"
  material="$output/material.json"
  shasum -a 256 "$snapshot" "$mesh" "$study" "$case_dir/config-startup.json" > "$output/input-sha256.txt"
  run_step prepare "$PYTHON" "$source/tools/prepare_px_snapshot.py" --snapshot "$snapshot" --study "$study" --output "$output/states.json"
  if [[ $(cat "$output/prepare.exit") != 0 ]]; then exit 1; fi
  run_step material "$build/tests/px_snapshot_conductivity" "$output/states.json" "$material"
  if [[ $(cat "$output/material.exit") != 0 ]]; then exit 1; fi
  run_step material-check "$PYTHON" "$source/tools/check_px_snapshot.py" --material "$material" --study "$study" --output "$output/material-comparison.json"
  if [[ $(cat "$output/material-check.exit") != 0 ]]; then exit 1; fi
  "$PYTHON" -c 'import json,sys; e=json.load(open(sys.argv[1]))["em"]; print("\n".join(c["id"] for c in e["cases"]+e["domain_study"]["cases"]))' "$study" > "$output/cases.txt"
  while IFS= read -r id; do
    run_step "setup-$id" "$PYTHON" "$source/tools/prepare_px_snapshot_em.py" --executable "$build/tests/px_snapshot_em" \
      --mesh "$mesh" --study "$study" --material "$material" --case "$id" --output "$output/$id"
    if [[ $(cat "$output/setup-$id.exit") != 0 ]]; then continue; fi
    run_step "solve-$id" "$MPIEXEC" "${mpi_args[@]}" -n 1 "$build/tests/px_snapshot_em" \
      --solve "$output/$id" "$study" "$material" "$case_dir/config-startup.json"
  done < "$output/cases.txt"
  for selector in original domain; do
    if [[ $selector == original ]]; then
      control=$("$PYTHON" -c 'import json,sys; print(json.load(open(sys.argv[1]))["em"]["cases"][0]["id"])' "$study")
    else
      control=$("$PYTHON" -c 'import json,sys; print(json.load(open(sys.argv[1]))["em"]["domain_study"]["mpi_control"])' "$study")
    fi
    run_step "mpi-$selector" "$MPIEXEC" "${mpi_args[@]}" -n 2 "$build/tests/px_snapshot_em" \
      --solve "$output/$control" "$study" "$material" "$case_dir/config-startup.json"
  done
  run_step residual-audit "$PYTHON" "$source/tools/check_px_linear_residuals.py" \
    --directory "$output/$control/solution-mpi2" --output "$output/linear-residual-audit.json"
  run_step resolution-compare "$PYTHON" "$source/tools/compare_px_snapshot_em.py" --directory "$output" --study "$study" --output "$output/comparison.json"
  run_step domain-compare "$PYTHON" "$source/tools/compare_px_snapshot_domain.py" --directory "$output" --study "$study" --output "$output/domain-comparison.json"
  run_step far-compare "$PYTHON" "$source/tools/compare_px_far_reference.py" --directory "$output" --study "$study" \
    --operating "$case_dir/config-startup.json" --output "$output/far-reference-comparison.json"
  run_step domain-plot "$PYTHON" "$source/tools/plot_px_snapshot_domain.py" --directory "$output" --study "$study" --material "$material" --output "$output/plots"
  run_step resolution-plot "$PYTHON" "$source/tools/plot_px_snapshot_em.py" --directory "$output" --study "$study" --material "$material" --output "$output/plots"
  run_step far-plot "$PYTHON" "$source/tools/plot_px_far_reference.py" --directory "$output" --study "$study" --material "$material" \
    --operating "$case_dir/config-startup.json" --result "$output/far-reference-comparison.json" --output "$output/plots"
else
  echo "Unknown mode: $mode" >&2; exit 2
fi
printf '%s\n' "$status" > "$output/campaign.exit"
exit "$status"
