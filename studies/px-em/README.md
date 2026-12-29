# PX EM domain investigations

These physical resolution/domain campaigns are **explicit research runs**, not
production regression tests. Their 1% source-sensitivity goals answer a modeling
question; failing those goals must remain visible, but does not mean a library
operation is broken. The campaign script returns nonzero when a measured goal
fails. No criterion, tolerance or previous failed result has been changed.

The tools, settings, checker unit tests and published results remain in the
package. Normal builds compile the research executables and CTest exercises the
small geometry, interpolation, locator, residual and comparison-helper tests.
It does not launch the physical domain sweeps. There is no CTest opt-in switch
for these campaigns. Historical reports mentioning physical CTest names describe
the original executions; use the commands here for new investigations.

## Build

Use the existing documented compiler/MPI/dependency/Python environment. Set
SOURCE, BUILD, PREFIX and FLUX_DIR to absolute paths. Flux must be built against
the same MFEM installation as Theseus. On the local macOS development host:

```bash
export PATH="/usr/bin:$PATH"
export PYTHON=/Users/mtcampbe/Documents/Codex/environments/theseus-python/bin/python
cmake -S "$SOURCE" -B "$BUILD" -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_COMPILER=/opt/homebrew/bin/mpicxx \
  -DCMAKE_C_COMPILER=/opt/homebrew/bin/mpicc \
  -DCMAKE_PREFIX_PATH="$PREFIX" -DPython3_EXECUTABLE="$PYTHON" \
  -DAXISYMMETRIC=ON -DTHESEUS_WITH_PLATO=ON \
  -DTHESEUS_WITH_FLUX=ON -DTHESEUS_TEST_FLUX_COUPLING=ON -DFlux_DIR="$FLUX_DIR"
cmake --build "$BUILD" --parallel 2 --target \
  px_coupling_mesh px_domain_verification px_em_study px_snapshot_conductivity px_snapshot_em
```

## Run explicitly

Supply a **new** output directory. Do not overwrite the retained campaigns.
Inspect the case matrix before running: the frozen campaign includes the 694k-cell
resolution case and farther-reference solves, so a complete run can take hours.
No such new physical campaign is implied by a full regression-suite launch.

```bash
export MPIEXEC=/opt/homebrew/bin/mpiexec
export MPI_ARGS='--host localhost:4 --map-by slot:OVERSUBSCRIBE --bind-to none'
# Coarse shared-parent study with prescribed conductivity:
bash "$SOURCE/studies/px-em/run-campaign.sh" coupled "$BUILD" "$NEW_COUPLED_OUTPUT"
# Actual frozen LTE snapshot, original/refined and expanded EM domains:
bash "$SOURCE/studies/px-em/run-campaign.sh" frozen "$BUILD" "$NEW_FROZEN_OUTPUT" \
  "$SNAPSHOT" "$LEGACY_EM_MESH"
```

The supplied inputs are
`Inputs/PXChamber-reference/hegel-files/flowfield_NS_LTE_0000019650.cgns` and
`Inputs/PXChamber-reference/icp/icp_mesh_4.12.1/flux_mesh.mesh` relative to the
workspace. Check the snapshot used by the retained campaign before substituting
another state. Settings live in `TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/`:
`em-study.json`, `snapshot-study.json` and `config-startup.json`.
The last file supplies EM operating parameters here, not physical fluid boundaries.

The script shows every preparation, MPI solve, comparison and plotting command.
It keeps per-step logs/exits, source/configuration copies and measured JSON,
continues independent cases after a failure and returns nonzero if any step fails.
A missing result is not a passing comparison. Existing resolution, power, force,
position, partition and true-residual checks remain in the same checkers.
The three physical comparisons in frozen mode separately evaluate resolution,
legacy-boundary sensitivity and the farther-reference candidate check.

For a limited future investigation, run the corresponding visible setup/solve
commands for the selected IDs into a new directory and provide all baseline
outputs required by its checker. Do not claim a complete campaign from a subset.

## Retained evidence and reanalysis

The workspace retains raw runs under `ValidationRuns/flux-library/iteration-054/`,
`iteration-055-recheck/`, and the later frozen-material/residual/domain runs through
`iteration-065/`. Frozen source snapshots, inputs/hashes, logs and XML record the
original test framework and outcomes. Do not rewrite these records.
Package reports and measured plots are `docs/px-em-convergence.md`,
`docs/px-snapshot-material.md`, `docs/px-snapshot-em.md`,
`docs/px-snapshot-domain.md`, and `docs/px-far-reference.md`.

The completed farther-reference result can be rechecked without solving again:

```bash
"$PYTHON" "$SOURCE/tools/compare_px_far_reference.py" \
  --directory "$RECORDED_BUILD/tests/px-snapshot-em" \
  --study "$SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/snapshot-study.json" \
  --operating "$SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/config-startup.json" \
  --output "$NEW_COMPARISON_JSON"
```

Use `iteration-065/build` for that recorded build. To replot, use
`tools/plot_px_far_reference.py --help`; its `--result` input is the measured JSON,
not assumed passing data. Keep the old files intact and write new output paths.
