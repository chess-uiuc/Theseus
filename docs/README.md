# Theseus Documentation

Theseus documentation consists largely of simple text/markdown with embedded
LaTex-style math. This documentation approach allows the full documentation to be
viewed directly from GitHub. For local viewing, [mdviewer](https://www.mdviewer.in/)
is quite nice, and can be installed with:

```bash
pip install mdviewer
```

Another viable option which actually renders the pages more reliably is the free
open source version of VSCode called [vscodium](https://vscodium.com/).

- [Manufactured Euler/CNS verification](mms-verification.md): multidirectional 2D/3D
  cases, complete three-regime spatial evidence, temporal studies and exportable plots.
- [HPC MMS workflow](mms-hpc.md): builds, job arrays, analysis and data collection.
- [MMS mesh sensitivity](mms-mesh-sensitivity.md): graded, rotated, sheared and seeded-jitter cells.
- [MMS capability inventory](mms-inventory.md): implementation, tests and documentation.

## Using Theseus

The top-level [README](../README.md) covers dependency installation, building,
and quick smoke runs. Simulation behavior and runtime options are controlled
almost entirely by the `json` input file handed to Theseus on the command line.

A convenience wrapper `run_theseus.sh` is provided to help manage Theseus options
and configuration. See [Running Theseus](running-theseus.md) for details on using
the wrapper.


## Building & Installing Theseus

Theseus uses `CMake` for its build infrastructure.  Details on building and installing
Theseus and its TPLs may be found in [Build & Install](build-install.md).

For a complete batch-job example, see [Run an example on HPC](hpc-example.md).

- [Timestepping and status reports](timestepping.md): timestep/CFL selection,
  progress intervals and elapsed-time/steps-per-second reporting.
- [Visualization output](visualization.md): enable visualization, select output
  fields, and understand the available field names.
- [Physical states and profiles](physical-state-conversion.md): selected-EOS initial
  conditions and exterior/profile boundary inputs
- [Migrating physical inputs](physical-state-migration.md): CPG/LTE compatibility,
  table coverage and a runnable LTE chamber example
- [Helmholtz LTE and LTEEC](helmholtz-eos.md): build requirements, configuration,
  table bounds and transport choices
- General input-file reference (coming soon)
- [Checkpoints and restarts](checkpoints.md): save solution state, validate
  restart compatibility, and resume a run through the standard helper
- [Axisymmetric formulation](axisymmetry.md): configure swirl-free cylindrical
  Euler/CNS runs and understand their verification status
- [Performance comparison](performance-comparison.md): compare timestep and
  construct-level timings across two or more compatible builds

## Theory

- [Governing equations](theory.md)
- [DGSEM discretization](discretization.md)
- [Numerical fluxes](numflux.md)
- [Boundary conditions](boundaryconditions.md)

## Developer & Code Guides

- [Developer Guide](developing.md)
- [RHS evaluation](rhs-evaluation.md): cache lifetime and assembly flowcharts
- [Developer walkthroughs](developing.md#following-and-extending-the-code)
- [Adding tests](adding-tests.md): choose a test type, register it, and write an integrated checker
- [Helmholtz LTE interfaces](helmholtz-development.md): table ownership, thermodynamic
  queries, temperature recovery, discrete means and flux formulas
- [Bicubic interpolation](helmholtz-interpolation.md): cell views, derivatives and
  stable divided differences
- [Shared gas-property evaluation](gas-properties.md): request several properties
  while reusing LTE temperature recovery

## Testing & Verification

[Running tests](test-runner.md): framework diagram, local and HPC commands,
single-build testing, results and failure diagnosis.

- [Helmholtz LTEEC CPU/CUDA checks](lteec-hpc-validation.md): one build, kernel
  oracles and automatic same-binary evolution comparisons
- [Optional kernel stress tests](kernel-stress-testing.md): independent references,
  large batches, guards and explicit host/backend agreement
- [Verification and CI matrix](verification.md): integration assertions, smoke
  cases, golden-data tolerances, and local reproduction commands
- [Manufactured-solution verification](mms-verification.md): exact fields, fluxes,
  sources and plotted Euler/CNS evidence
- [Repeating MMS evaluations](mms-evaluations.md): quick, qualification and extended
  testing matrices with CPU/GPU reproduction commands
- [Manufactured Euler/CNS verification](mms-verification.md): multidirectional 2D/3D
  cases, complete three-regime spatial evidence, temporal studies and exportable plots.
- [HPC MMS workflow](mms-hpc.md): builds, job arrays, analysis and data collection.
- [MMS mesh sensitivity](mms-mesh-sensitivity.md): graded, rotated, sheared and seeded-jitter cells.
- [MMS capability inventory](mms-inventory.md): implementation, tests and documentation.



See the [verification and CI matrix](verification.md) for the maintained test
inventory and exact regression tolerances.

- [Explicit physical source terms](source-terms.md): prescribed rates, manufactured
  solutions and optional source preparation.

- [Local characteristic open boundaries: equations, inputs, gaps and tests](local-characteristic-boundaries.md)
