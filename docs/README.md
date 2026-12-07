# Theseus Documentation

Theseus documentation consists largely of simple text/markdown with embedded
LaTex-style math. This documentation approach allows the full documentation to be
viewed directly from GitHub. For local viewing, [mdviewer](https://www.mdviewer.in/)
is quite nice, and can be installed with:

```bash
pip install mdviewer
```

## Using Theseus

The top-level [README](../README.md) covers dependency installation, building,
and quick smoke runs. Simulation behavior and runtime options are controlled
almost entirely by the `json` input file handed to Theseus on the command line.

A convenience wrapper `run_theseus.sh` is provided to help manage Theseus options
and configuration. See [Running Theseus](running_theseus.md) for details on using
the wrapper.

## Theory

- [Governing equations](theory.md)
- [DGSEM discretization](discretization.md)
- [Numerical fluxes](numflux.md)
- [Boundary conditions](boundaryconditions.md)

## Developer & Code Guides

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


See the [verification and CI matrix](verification.md) for the maintained test
inventory and exact regression tolerances.

- [Explicit physical source terms](source-terms.md): prescribed rates, manufactured
  solutions and optional source preparation.
