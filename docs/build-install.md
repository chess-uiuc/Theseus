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
| `INSTALL_PLATO`, `INSTALL_DATABASE` | `NO` |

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
