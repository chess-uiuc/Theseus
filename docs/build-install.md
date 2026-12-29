# Building & Installing Theseus

Theseus uses CMake for its configuration and build infrastructure. Prerequisites
include MPI C++ compilers, and TPLs such as Metis, Hypre, and MFEM.
For much of the runtime infrastructure support, a working Python installation
is also required.

Theseus provides a helper tool for installing
[third-party libraries (TPLs)](#third-party-libraries), or pre-installed
TPLs may also be used.  See [Installing TPLs](#installing-tpls) for details.

## Building Theseus

In-source builds are not supported in Theseus. The targeted build path
must be distinct from the Theseus top-level directory.  The location of the
pre-installed TPLs is specified at Theseus configuration time by:
`CMAKE_PREFIX_PATH`.

For example, a CUDA build with MPI compiler wrappers:

```bash
export CC=mpicc CXX=mpicxx
cmake -S /path/to/Theseus -B /path/to/build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH=/path/to/mfem/install \
  -DENABLE_CUDA=ON \
  -DCMAKE_CUDA_ARCHITECTURES=80
cmake --build /path/to/build --parallel 4
```

The expected executable will be named simply `theseus`, regardless of how
it has been configured.

Additional CMake build options include:

| CMake setting | Purpose |
| --- | --- |
| `-DAXISYMMETRIC=ON` | Build the axisymmetric formulation |
| `-DSUTHERLAND=ON` | Build with Sutherland transport |
| `-DSUBCELL_FV_BLENDING=OFF` | Build without subcell finite-volume blending |
| `-DTHESEUS_WITH_PLATO=ON` | Build with PLATO support |
| `-DBUILD_TESTING=OFF` | Omit test targets |
| `-DENABLE_TIMERS=ON` | Build with detailed performance timers |

### Timing options

Detailed timers are enabled with `-DENABLE_TIMERS=ON`. Additional timing
settings are:

| CMake setting | Purpose |
| --- | --- |
| `-DENABLE_TIMER_BARRIER=ON` | Add MPI synchronization and cross-rank timing summaries |
| `-DENABLE_TIMER_SYNC_DEVICE=ON` | Synchronize device work at timing boundaries |
| `-DENABLE_TIMER_OUTPUT_ALLRANKS=ON` | Include each MPI rank's local detailed timings |

These settings default to `OFF`. Barriers and device synchronization affect
execution timing, so they are build choices for collecting timing information.

### Debugging options

`-DCMAKE_BUILD_TYPE=Debug` builds with debugging information and enables
`MFEM_DEBUG` checks in Theseus. `RelWithDebInfo` combines an optimized build
with debugging information.

| CMake setting | Purpose |
| --- | --- |
| `-DNO_OPT=ON` | Apply unoptimized, debug-friendly compiler options to the main target with GCC or Clang, and enable `MFEM_DEBUG` |
| `-DENABLE_ASAN_UBSAN=ON` | Enable AddressSanitizer and UndefinedBehaviorSanitizer for the main executable with GCC or Clang |

For NVIDIA CUDA device debugging, CMake accepts CUDA compiler flags in addition
to the build type. For example:

```bash
cmake -S /path/to/Theseus -B /path/to/build \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_PREFIX_PATH=/path/to/mfem/install \
  -DENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=80 \
  -DCMAKE_CUDA_FLAGS_DEBUG="-g -G"
```

NVCC's `-G` enables device debugging. For optimized CUDA builds,
`-DCMAKE_CUDA_FLAGS="-lineinfo"` adds device line information. These flags are
described in the [NVIDIA compiler reference](https://docs.nvidia.com/cuda/cuda-compiler-driver-nvcc/index.html). Host sanitizers diagnose host code; CUDA device debugging uses
the CUDA toolchain.


## Third-party libraries

| Package | Use |
| --- | --- |
| MFEM | Parallel mesh, finite-element, linear-algebra, and device support |
| hypre and METIS | Dependencies used by the MFEM installation |
| GKlib | Support library built by the helper script for METIS |
| PLATO and thermodynamic database | LTE support |
| Flux (optional) | Axisymmetric EM coupling; required with `THESEUS_WITH_FLUX=ON` |

### Installing TPLs

[`scripts/install-deps.sh`](../scripts/install-deps.sh) assists with installing
TPLs for common platforms and configurations. For example, CUDA dependencies:

```bash
ROOT_DIR=/path/to/Theseus JOBS=4 DEVICE=cuda CUDA_ARCH=80 \
  bash /path/to/Theseus/scripts/install-deps.sh
```

The default selection installs GKlib, METIS, hypre, and MFEM. Each package can
be selected independently with `INSTALL_<PACKAGE>=YES` or `NO`:

| Selection | Default |
| --- | --- |
| `INSTALL_GKLIB`, `INSTALL_METIS`, `INSTALL_HYPRE`, `INSTALL_MFEM` | `YES` |
| `INSTALL_PLATO`, `INSTALL_DATABASE`, `INSTALL_FLUX` | `NO` |

For example, install hypre alongside an existing MFEM and METIS installation:

```bash
INSTALL_GKLIB=NO INSTALL_METIS=NO INSTALL_MFEM=NO \
  PREFIX=/path/to/additional-dependencies \
  bash /path/to/Theseus/scripts/install-deps.sh
```

When building METIS with an external GKlib, `GKLIB_PREFIX` identifies its
installation. When building MFEM with external dependencies, `METIS_DIR` and
`HYPRE_DIR` identify their installations; `CMAKE_PREFIX_PATH` supplies additional
CMake search prefixes. Disabled packages are neither fetched nor built.

PLATO and the thermodynamic database require CHESS repository access. Both are
opt-in; [LTE support](lte-support.md) covers their installation and Theseus configuration.

| Setting | Meaning | Default |
| --- | --- | --- |
| `ROOT_DIR` | Base directory for default paths | Calling directory |
| `TPL_DIR` | Dependency working area | `$ROOT_DIR/tpl` |
| `SRC_DIR` | Dependency source clones | `$TPL_DIR/src` |
| `BUILD_DIR` | Dependency build directories | `$TPL_DIR/build` |
| `PREFIX` | Dependency installation prefix | `$TPL_DIR/install` |
| `LOG_DIR` | Build logs and manifest | `$TPL_DIR/logs` |
| `JOBS` | Parallel jobs in the builds that support it | `4` |
| `DEVICE` | MFEM/hypre backend: `cpu`, `cuda`, or `hip` | `cpu` |
| `CUDA_ARCH` | Target CUDA architecture | `75` |
| `HIP_ARCH` | Target HIP architecture | Unset |
| `CC`, `CXX`, `FC` | C, C++, and Fortran compiler wrappers | `mpicc`, `mpicxx`, `mpif90` |

Use `--only` to select a short list instead of setting every `INSTALL_*` switch:

```bash
bash /path/to/Theseus/scripts/install-deps.sh all --only hypre,mfem
```

Supported package names are `gklib`, `metis`, `hypre`, `mfem`, `plato`, `database`
and `flux`. The selection replaces the default package set; dependencies that
are not selected must already be installed. Selected packages run in dependency
order, regardless of list order. Existing `INSTALL_*` switches remain supported
when `--only` is absent.

The installer accepts `prepare` to fetch sources and `build` to build prepared
sources. With no argument it performs both. Logs and a dependency manifest are
written under `$TPL_DIR/logs` by default.

For example, an installation outside the Theseus source tree:

```bash
TPL_DIR=/path/to/dependencies PREFIX=/path/to/install \
  JOBS=4 DEVICE=cpu bash /path/to/Theseus/scripts/install-deps.sh
```

### Repository sources and revisions

Each package has a repository setting and a revision setting. The revision can
be a branch, tag, or commit accepted by `git fetch`:

| Package | Repository setting | Revision setting | Default revision |
| --- | --- | --- | --- |
| GKlib | `GKLIB_REPO` | `GKLIB_REF` | `master` |
| METIS | `METIS_REPO` | `METIS_REF` | `master` |
| hypre | `HYPRE_REPO` | `HYPRE_REF` | `master` |
| MFEM | `MFEM_REPO` | `MFEM_REF` | `master` |
| PLATO | `PLATO_REPO` | `PLATO_REF` | `main` |
| Thermodynamic database | `THERMO_DATABASE_REPO` | `THERMO_DATABASE_REF` | `main` |
| Flux | `FLUX_REPO` (required for prepare) | `FLUX_REF` | `HEAD` |

A repository setting accepts a Git URL or a local repository path. For example,
to build an MFEM branch from a local repository:

```bash
MFEM_REPO=/path/to/mfem-repository MFEM_REF=my-mfem-branch \
  ROOT_DIR=/path/to/Theseus bash /path/to/Theseus/scripts/install-deps.sh
```

Repository settings select the source for a new clone. Existing source clones
use their configured `origin`. The helper fetches the requested revision and
checks it out with a detached HEAD. The dependency manifest records the selected
commit IDs.


## Installing only Flux against existing TPLs

Use the same MFEM/MPI/HYPRE installation as Theseus. Flux's CPU workers use host
execution with that installation, including when MFEM supports CUDA. You do not
need a second CPU-only MFEM. The Flux install builds the axisymmetric library and
standalone driver; legacy preCICE programs, legacy reference builds and Flux's
own test executables are not part of this installation step.

Load your compiler environment first. On DeltaAI keep the site's Cray wrappers
(`CC=cc`, `CXX=CC`, `FC=ftn`) and existing GPU-aware MPI settings. The installer
honors these variables. Set a local Flux Git repository now; the same `FLUX_REPO`
setting can point to its remote repository when one is available.

```bash
export THESEUS_SOURCE=/path/to/Theseus
export FLUX_REPO=/path/to/Flux-library
export FLUX_REF=73f943fb96fe8fe41ca721d3249c02af6c3949cb
export TPL_DIR=/path/to/dependency-work
export PREFIX=/path/to/flux-install
export CMAKE_PREFIX_PATH=/path/to/existing-tpls
export FLUX_BUILD_TYPE=Debug
export JOBS=4

# Fetch only Flux at the chosen Git revision.
bash "$THESEUS_SOURCE/scripts/install-deps.sh" prepare --only flux
# Build/install the prepared source without fetching or changing its revision.
bash "$THESEUS_SOURCE/scripts/install-deps.sh" build --only flux
```

`all --only flux` combines those actions. Repeating `prepare` fetches the selected
repository/revision; repeating `build` incrementally rebuilds the prepared source.
Use a full commit ID, branch or tag accepted by `git fetch`. Preparation uses
committed Git content, not uncommitted edits in the source repository. `build`
can run without `FLUX_REPO` once the source exists at `$SRC_DIR/Flux`. It performs
no fetch. Missing prepared source fails with an explicit error.

`PREFIX` may also be your existing writable TPL install prefix. Skipped packages
are neither fetched nor rebuilt. A separate prefix, as above, keeps Flux isolated;
pass both prefixes to Theseus. CMake handles `lib` or `lib64` package locations.
`FLUX_BUILD_TYPE` defaults to `Release`; choose `Debug` for correctness checks.
Logs and selected-source/cache metadata are under `$TPL_DIR/logs` and
`$TPL_DIR/deps-cache-input.txt`.

Configure the hybrid executable using the installed package:

```bash
cmake -S "$THESEUS_SOURCE" -B /path/to/theseus-build \
  -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX" \
  -DCMAKE_PREFIX_PATH="$PREFIX;$CMAKE_PREFIX_PATH" \
  -DCMAKE_BUILD_TYPE=Debug -DAXISYMMETRIC=ON \
  -DTHESEUS_WITH_FLUX=ON -DTHESEUS_WITH_PLATO=ON \
  -DPLATO_DB_PATH=/path/to/existing-tpls/database \
  -DENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=90
cmake --build /path/to/theseus-build --parallel "$JOBS" --target theseus
```

Architecture90 above is for DeltaAI GH200; select the architecture for your
hardware. The explicit database path avoids depending on which prefix appears
first. `main.cpp` remains ordinary C++; the existing CUDA translation units and
source-kernel target are compiled with CUDA.

`THESEUS_WITH_FLUX=OFF` keeps the runtime dependency optional. With it enabled,
CMake requires the installed `Flux` package and its `Flux::Axisymmetric` target;
configuration fails if it is missing. The installer does not silently enable
coupling or fall back to a build without it. See the
[coupling diagrams](flux-theseus-coupling.md) and
[runtime launch instructions](cpu-worker-runtime.md) for `cpu_workers` configuration,
rank counts, exchanges and checkpoint behavior.
