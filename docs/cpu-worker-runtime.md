# Theseus runtime with CPU Flux workers

The normal executable supports `em_coupling.execution: "cpu_workers"`. The job
splits into fluid ranks and an equally sized group of CPU Flux workers before
MFEM device selection. Fluid ranks use the requested Theseus device; workers
select CPU and build the EM solver there. The default `"in_process"` path remains
the CPU reference implementation.

This connects the library worker service to normal startup, source refreshes,
checkpoint/restart and shutdown. Controlled CPU and actual CUDA runtime tests pass; see the
[hardware results](flux-worker-hpc-results.md) for scope and build differences.
Full-device timing remains to be measured.

See [architecture and timestep diagrams](flux-theseus-coupling.md) for the process
groups, exchanged data and refresh/restart sequencing.

## Configuration and launch

Keep the physical EM settings in the existing `em_coupling` object and add:

```json
"execution": "cpu_workers"
```

`in_process` supports host execution. An EM-enabled device backend such as CUDA
or MFEM debug requires `cpu_workers`; unsupported combinations fail at startup.
The worker mode requires a Theseus build with `THESEUS_WITH_FLUX=ON`, PLATO for
LTE tables, and the installed Flux library with the CPU worker API.

Use the usual launcher. Its `-p` still counts **fluid ranks**:

```bash
export PYTHON=/path/to/compatible/python
bash "$SOURCE/scripts/run_theseus.sh" -e "$BUILD/theseus" \
  -c "$CASE" -o "$RUN" -p 2 -r cuda -P -R -k
```

Here the launcher starts4 MPI processes:2 fluid ranks and2 CPU workers. The
configuration must select `cpu_workers`. Use `-r cpu` for CPU verification.
`-P` preserves input settings, `-R` preserves the input checkpoint selection,
and `-k` disables the launcher's ParaView output check. Normal application output
choices remain in the case file.
The launcher prints fluid/worker/total counts and the actual MPI command.

For a direct site launch, start2N processes of the same executable/configuration:

```bash
mpiexec -n "$TOTAL_RANKS" "$BUILD/theseus" -c "$CASE" -d cuda
```

Set `TOTAL_RANKS=2*N`: the firstN job ranks are fluid and the secondN are workers.
An odd total rank count is rejected. The site allocation must supply2N CPU process
slots and the GPUs required byN fluid ranks. No additional GPU is required for
worker computation. Rank affinity, colocating pairs and GPU binding remain site
placement work; pairing by rank order alone does not establish node locality.
The existing site launch/device wrappers remain responsible for device binding.

## One-time mesh and configuration handoff

After normal fluid mesh processing and RHS initialization, each fluid rank sends:

- Its exact parallel parent mesh from MFEM `ParPrint`, including curved nodes,
  boundary/volume labels and parallel connectivity.
- Fluid/EM volume selections, boundary naming, fluid polynomial order and EM
  physical/solver configuration.
- The canonical parent/subdomain identity and physical parameters to check.

Each worker reads the parallel mesh on the worker communicator and reconstructs
its fluid/EM submeshes. It checks the canonical mesh and local parent-element maps
against the fluid rank's identity before accepting the setup. Physical configuration
must also match. The paired meshes therefore use the same local fluid cell order.
A worker mismatch is rejected; the program does not silently remap or repartition.

The worker builds the Flux solver and cached conservative source projection, then
returns the fixed compact sampling/source layout. The fluid rank builds its cached
conductivity stencil from that layout. Setup costs and geometric data are paid once
per process start, including restart, rather than at each EM refresh.

`em-worker-setup-rank-N.json` records CPU backend selection, identity agreement,
local mesh sizes, source/material counts and input handoff size. Worker files are
separate from the existing fluid histories/checkpoints. Worker ranks do not load
LTE tables or receive the evolving conserved-state field.

## Refresh and restart

The existing fluid refresh clock still controls events and timestep limits. At a
refresh the fluid rank invalidates held-source readiness, evaluates conductivity
from conserved state at the declared material points using its concrete RHS device
LTE model, and sends only that compact conductivity buffer. Flux workers solve
collectively on their own communicator and return compact heating/force plus the
solve report. The fluid rank validates/delivers those values with the existing
source scatter and advances the clock only after successful publication.

Mass and passive variables receive no EM source. Electrical power enters total
energy directly and Lorentz force enters momentum; no extra velocity-dot-force
power is added. Material representation, EM power normalization and projection
quadrature use the same configuration builders as the in-process reference.

Checkpoint files still contain held rates and refresh schedule for fluid ranks.
Worker fields are reconstructed after restart; no extra EM solve occurs before
its next scheduled event. Execution mode is separate from physical checkpoint
parameters. Tests cover same-partition worker restart between refreshes. The
fluid-rank count and mesh must satisfy the existing checkpoint compatibility rules.

Fluid mesh/solver collectives and timers use the fluid communicator. Workers use
the worker communicator. The MFEM device outlives fields/operators during teardown;
the shared worker job outlives every borrowed mesh, runtime and client handle.

Normal completion and collective refresh errors explicitly stop worker services.
Initialization/restart failures abort the MPI job so peers cannot remain blocked
waiting for setup or a request. Such failures return nonzero and do not advance
fluid time. A worker process/MPI crash remains an MPI job error.

## Focused verification

The registered integrated check `flux-worker-runtime` launches the normal executable
through `run_theseus.sh`. It is explicitly an **exact CPU equivalence check**, even
when the larger runner's selected device is CUDA. It does not claim GPU coverage.
It checks:

- Straight cases on1/2 fluid ranks and a curved partial-overlap case on2 ranks,
  each with16 steps and four refreshes. Every conserved-state and held-source
  checkpoint is byte-identical to the in-process CPU reference; histories agree.
- Restart from step3 between refreshes, with exactly matching continued state,
  held sources and refresh schedule. Empty local fluid ranks are included.
- One startup step on the actual coarse mixed triangle/quad PX root at80kW,
  exactly matching the in-process reference and verified mesh/configuration handoff.
- Unsupported device/backend combination, pre-setup boundary error, failed EM solve
  and invalid restart rejection, with no fluid advancement beyond the saved state.

`WorkerTimerCommunicators` uses4 MPI ranks with timing barriers enabled. Workers
stay outside the fluid timer collectives; a world-wide barrier/reduction would hang
and fail the test. Existing configuration, source, compact exchange, receiver and
controller checks remain in place.

Run from an independent writable results directory after building the normal
axisymmetric Flux/PLATO executable, `px_coupling_mesh` and the focused CTest targets:

```bash
"$PYTHON" "$SOURCE/tests/flux_worker_runtime_integration_test.py" \
  --source "$SOURCE" --executable "$BUILD/theseus" \
  --database "$PREFIX/database" --device cpu
ctest --test-dir "$BUILD" --output-on-failure \
  -R '^(FluxRuntimeConfigTests|WorkerTimerCommunicators)$'
```

## Current results

All18 numerical/configuration/timer CTests, three runner/launcher/parser checks,
and four integration checks pass. The no-Flux build also passes its independent
fluid-domain regression. Final source identities and the config-unit recheck are
recorded with the validation evidence. No numerical limit was changed.

There are157 checkpoint/rank comparisons covering in-process versus worker mode
and worker restart. Every conserved-state and held-source checkpoint is
byte-identical; refresh histories match. All six worker setup reports verify mesh
and configuration identity. Maximum prescribed-power error is1.155e-14 relative,
below the unchanged1e-10 limit.

![Measured state/source equality and power](assets/em-power-source/worker-runtime-verification.png)

The left panel shows measured maximum differences against the required zero,
including restart; all are zero. Comparisons use the same fluid partitioning,
not different MPI partitions. The right panel shows actual power errors and
the acceptance line. PX startup is one bounded step, not a production flow run.

![Measured one-time setup and compact refresh payloads](assets/em-power-source/worker-runtime-payload.png)

The coarse PX handoff sends5,960,372 bytes of mesh/configuration input once.
At each refresh it sends43,936 bytes of conductivity and returns527,232 bytes
of sources. No evolving conserved-state field or LTE table crosses to workers.
The plot excludes control and return-layout metadata and does not measure GPU
bandwidth or speedup. [Machine-readable results](worker-runtime-results.json).

The expected failures are deliberate rejection tests: unsupported device/backend
choice, missing fluid cut boundary, unconverged initial EM solve and incompatible
EM restart metadata. They must return nonzero without advancing beyond the initial
or saved state. All four rejections pass; they are not accepted numerical defects.
Full suite remains deferred. CUDA execution/placement/timing are still pending.

## Device and performance follow-up

Build with matching CUDA-enabled MFEM/MPI and an installed Flux library, using
`ENABLE_CUDA=ON`, `THESEUS_WITH_FLUX=ON`, `THESEUS_WITH_PLATO=ON`, the required
`CMAKE_CUDA_ARCHITECTURES` and explicit dependency prefix. The same case/launcher
recipe above selects GPU fluid plus CPU workers. HYPRE on the worker must support
host execution; older GPU-only builds that cannot select that policy are rejected.

Next validation must measure GPU execution, rank/device placement, idle worker CPU
use, transfer time and EM solve time. MPI blocking waits may spin depending on the
implementation; reserve worker CPU capacity and use the MPI vendor's supported
wait/affinity controls. Payload byte counts alone do not establish a speedup.
The production PX pilot still needs the collaborating chat's mesh/injection BCs.

For the focused CUDA fluid / CPU worker batch workflow, device evidence, numerical
expectations and result plots, see [HPC device testing](flux-worker-cuda-testing.md).
Setting `em_coupling.write_device_report` to `true` writes one fluid device JSON
report per rank. Worker setup reports include actual MFEM/HYPRE host execution.
