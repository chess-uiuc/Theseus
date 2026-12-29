# Flux TPL installation results

The local Flux-only installation passes. The installer fetched the selected
committed source from a local Git repository, built it against the existing
MFEM/MPI installation and installed into a separate prefix. No other dependency
was selected or rebuilt. Theseus then configured successfully with coupling
enabled using that installed package.

The installed revision was `73f943fb96fe8fe41ca721d3249c02af6c3949cb`.
It was built in Debug with the existing local MPI compiler wrappers. Configuration
selected the shared MFEM installation; Flux reference/preCICE programs and its
own tests were disabled for the install step. These settings describe this
trial, not restrictions on user installations.

## Focused checks

| Check | Result | What the result demonstrates |
| --- | --- | --- |
| Local Git prepare and real Flux build/install | PASS | Selected revision installs its library, headers, executable and CMake package |
| Prepared-source build with `FLUX_REPO` unset | PASS | Building prepared Flux needs no fetch or repository location |
| `DependencyInstallTests` | PASS, 13 cases | Existing flags and `--only` select packages correctly; updates use requested repository/ref; skipped packages stay untouched; missing/invalid inputs fail |
| `FluxPackageDiscoveryTests` | PASS, 3 cases | Actual Theseus configures with coupling off when Flux is unavailable, refuses unavailable Flux when coupling is on, and an ordinary-C++ consumer links/runs with the installed library |
| `HPCBuildEnvironmentTests` | PASS | Existing build-workflow compiler/environment tests still pass |
| `FluxWorkflowEnvironmentTests` | PASS | Existing sourceable workflow-environment tests still pass |

The installer unit tests use local tool stand-ins to inspect selections and
commands. The install trial, package-discovery tests and consumer use real Git,
CMake, compilers and libraries. To make Flux unavailable deterministically in the
two negative/optional configuration checks, CMake is told to disable finding
Flux; this avoids accidentally finding a package elsewhere on the machine.
The required-dependency check retains the normal configuration failure.

No tests or numerical tolerances were weakened. This work changes installation
and documentation, not the fluid/EM calculations. No new fluid simulation or
full-suite run was launched. The actual new installer was exercised locally with
CPU dependencies; a CUDA-enabled MFEM installation through this installer still
needs an HPC check. Earlier actual CUDA coupling results remain recorded in
[the HPC report](flux-worker-hpc-results.md).

## Reproduce

Follow [Flux-only install commands](build-install.md#installing-only-flux-against-existing-tpls),
using an isolated prefix if you want to preserve an existing installation. Once
Theseus is configured with `BUILD_TESTING=ON` and `THESEUS_WITH_FLUX=ON`, run:

```bash
ctest --test-dir /path/to/theseus-build --output-on-failure \
  -R '^(DependencyInstallTests|FluxPackageDiscoveryTests|HPCBuildEnvironmentTests|FluxWorkflowEnvironmentTests)$'
```

CTest discovers both new/extended checks through the normal test inventory.
`FluxPackageDiscoveryTests` is available when runtime Flux coupling or the
installed-Flux test harness is enabled. It builds a small independent consumer;
it does not build or advance the full Theseus executable.

Saved local evidence is under `ValidationRuns/flux-library/iteration-083` in the
development workspace. Compact measured results and tested input hashes are in
[flux-install-results.json](flux-install-results.json).
