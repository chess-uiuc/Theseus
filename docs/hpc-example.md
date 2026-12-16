# Run an example on HPC

This example builds Theseus with CUDA and runs the bounded Euler temporal MMS
recipe in a Slurm GPU allocation. The recipe generates its mesh and inputs,
advances an analytic manufactured solution with RK3SSP and RK4, checks the
measured temporal convergence, and produces a plot.

## Environment and paths

The example uses a site's matching MPI/CUDA toolchain, a CUDA-enabled MFEM
installation and its dependencies, and a Python environment with the packages in
[`ci-resources/requirements-ci.txt`](../ci-resources/requirements-ci.txt).
[Build and install](build-install.md) covers existing dependencies and the helper
installer. PLATO is optional for this Euler example.

For example, set paths on storage accessible from compute nodes:

```bash
export THESEUS_SOURCE=/absolute/path/to/Theseus
export THESEUS_BUILD=/absolute/path/to/build-cuda
export TPL_PATH=/absolute/path/to/cuda-dependencies/install
export PYTHON=/absolute/path/to/python-environment/bin/python
export TEST_RESULTS=/absolute/path/to/results/euler-temporal-001
export CUDA_ARCH=80
export ACCOUNT=your_account
export GPU_PARTITION=your_gpu_partition
```

`CUDA_ARCH` identifies the target GPU architecture. Account, partition, GPU
resource syntax, and module names depend on the cluster. The results path names
a new directory; the build path is distinct from the source directory.

## Build

With the site's compiler/MPI/CUDA modules loaded, the build commands are:

```bash
export CC=mpicc CXX=mpicxx
cmake -S "$THESEUS_SOURCE" -B "$THESEUS_BUILD" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$TPL_PATH" \
  -DPython3_EXECUTABLE="$PYTHON" \
  -DENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES="$CUDA_ARCH"
cmake --build "$THESEUS_BUILD" --target theseus --parallel 4
"$PYTHON" -c 'import numpy, meshio, pyvista, vtk, matplotlib'
```

These commands can also be placed in a site build job. The example uses the
Cartesian formulation. The runner uses its CMake cache to find the executable's
capabilities and any configured database path.

## Submit the example

Save the following as `euler-example.sbatch`. Add the same site module setup
used for the build where indicated.

```bash
#!/usr/bin/env bash
#SBATCH --job-name=theseus-euler
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --time=00:30:00
set -euo pipefail
# Load the site's matching compiler/MPI/CUDA modules here.
: "${THESEUS_SOURCE:?}" "${THESEUS_BUILD:?}" "${PYTHON:?}" "${TEST_RESULTS:?}"
export PYVISTA_OFF_SCREEN=true
export MPLBACKEND=Agg
"$PYTHON" "$THESEUS_SOURCE/scripts/run_tests.py" run-test mms-euler-temporal-quick \
  --source "$THESEUS_SOURCE" --build-standard "$THESEUS_BUILD" \
  --python "$PYTHON" --device cuda --ranks 1 --results "$TEST_RESULTS"
```

Submit with the exported paths and your site's resource choices:

```bash
sbatch --export=ALL --account="$ACCOUNT" --partition="$GPU_PARTITION" \
  --output="${TEST_RESULTS}.slurm.log" euler-example.sbatch
```

The parent directory of `TEST_RESULTS` must exist for Slurm to open its log.
The recipe invokes `scripts/run_theseus.sh` for each simulation; that harness
selects the platform launcher and device setup. The batch command runs in the
foreground and returns failure if preparation, a simulation, or comparison fails.
The time request is an example allocation, not a measured runtime guarantee.

## Read the results

The results directory contains the collected recipe summary and stage logs.
The recipe's `cases/` directory contains generated inputs, each case's `run.log`
and visualization output, `measurements.json`, `temporal-survey.json`, and
`temporal-survey.png`. A successful run has passing recipe stages and temporal
convergence checks. Inspect each simulation's startup output to confirm CUDA
execution and the selected device.

To see the actual preparation, solver, and comparison commands before submitting:

```bash
"$PYTHON" "$THESEUS_SOURCE/scripts/run_tests.py" show mms-euler-temporal-quick
```

The executable recipe is
[`tests/recipes/integration/euler-temporal-quick.sh`](../tests/recipes/integration/euler-temporal-quick.sh).
[Running tests](test-runner.md) covers testing an entire existing build;
[MMS on HPC](mms-hpc.md) covers larger convergence campaigns.
