# Theseus Developer Guide

## Guiding principles

- Write clean, understandable code. The existing code provides a guide to style.
- Use names that make the physical quantities and numerical operations clear.
- Include tests for new or changed behavior, integrated with the existing test infrastructure.

## Code organization

The simulation constructs the selected physics, then advances the solution by
evaluating its spatial residual through MFEM's time integrator.

```mermaid
flowchart TD
    config["Case JSON and mesh"]
    main["Command line<br/>main.cpp"]
    simulation["Setup and time loop<br/>Simulation.cpp"]
    factory["Select gas, flux, and flow model<br/>SimFactory_impl.hpp"]
    gas["Thermodynamics and transport<br/>GasModel.hpp"]
    euler["Euler residual<br/>EulerOperator.hpp"]
    cns["Navier–Stokes residual<br/>NSOperator.hpp"]
    dgsem["Spatial assembly<br/>DGSEMIntegrator.hpp"]
    volume["Volume and face operations<br/>theseus_kernels.hpp"]
    boundary["Boundary operations<br/>bc_kernels.hpp"]
    sources["Physical forcing<br/>SourceTerms.hpp"]
    ode["MFEM time integrator"]
    output["Visualization and checkpoints"]
    main --> simulation
    config --> simulation
    simulation --> factory
    factory --> gas
    factory --> euler
    factory --> cns
    simulation --> ode
    ode --> euler
    ode --> cns
    gas -.-> euler
    gas -.-> cns
    euler --> dgsem
    cns --> dgsem
    euler --> sources
    cns --> sources
    dgsem --> volume
    dgsem --> boundary
    simulation --> output
    click main href "https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/src/main.cpp" "Open src/main.cpp" _blank
    click simulation href "https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/src/Simulation.cpp" "Open src/Simulation.cpp" _blank
    click factory href "https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/SimFactory_impl.hpp" "Open include/SimFactory_impl.hpp" _blank
    click gas href "https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/GasModel.hpp" "Open include/GasModel.hpp" _blank
    click euler href "https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/EulerOperator.hpp" "Open include/EulerOperator.hpp" _blank
    click cns href "https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/NSOperator.hpp" "Open include/NSOperator.hpp" _blank
    click dgsem href "https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/DGSEMIntegrator.hpp" "Open include/DGSEMIntegrator.hpp" _blank
    click volume href "https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/theseus_kernels.hpp" "Open include/theseus_kernels.hpp" _blank
    click boundary href "https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/bc_kernels.hpp" "Open include/bc_kernels.hpp" _blank
    click sources href "https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/SourceTerms.hpp" "Open include/SourceTerms.hpp" _blank
```

### Source files

| Area | Files |
| --- | --- |
| Startup and simulation | [main.cpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/src/main.cpp), [Simulation.cpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/src/Simulation.cpp) |
| Physics selection | [SimFactory_impl.hpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/SimFactory_impl.hpp), [GasModel.hpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/GasModel.hpp) |
| Spatial operators | [EulerOperator.hpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/EulerOperator.hpp), [NSOperator.hpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/NSOperator.hpp) |
| Assembly and kernels | [DGSEMIntegrator.hpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/DGSEMIntegrator.hpp), [theseus_kernels.hpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/theseus_kernels.hpp), [bc_kernels.hpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/bc_kernels.hpp) |
| Physical sources | [SourceConfiguration.cpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/src/SourceConfiguration.cpp), [SourceTerms.hpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/SourceTerms.hpp) |
| Output configuration | [VisualizationConfig.hpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/VisualizationConfig.hpp), [CheckpointConfig.hpp](https://github.com/chess-uiuc/Theseus/blob/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/include/CheckpointConfig.hpp) |

Examples and their meshes are in [`TestCases/`](https://github.com/chess-uiuc/Theseus/tree/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/TestCases).
[`tests/`](https://github.com/chess-uiuc/Theseus/tree/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/tests) contains component tests, simulation checkers,
and recipes; [`scripts/`](https://github.com/chess-uiuc/Theseus/tree/7eedfe60dbcf009e78ce8ac4f6d9e8d8fcfbf874/scripts) contains build, execution, and analysis tools.

## Following and extending the code

- [One RHS evaluation](rhs-evaluation.md): inviscid and viscous assembly, including caches.
- [Add a numerical flux](adding-numerical-flux.md).
- [Add a visualization quantity](adding-visualization-field.md).
- [Add an equation of state](adding-eos.md).

## Contributors and comments

New developers should add their name, contact information, and a unique comment
tag to [AUTHORS](../AUTHORS), using its `Name: contact (TAG)` format. Michael
Campbell's tag is `MTC`.

Clear code should need few comments. Where a comment is useful, explain the
reason for the code and identify it with the author's tag, for example
`// MTC: ...`.

## Correctness and tests

New capabilities and changes need tests that exercise the affected behavior.
Those tests belong in the existing infrastructure; [Adding tests](adding-tests.md)
explains how to add and register them.

The [test runner guide](test-runner.md) describes local and existing-build testing.
CI results also provide test evidence: the CI selection must actually exercise
the added or changed feature, including the relevant build and device path.

## Performance

Theseus is performance sensitive. Changes to capabilities and numerical
operations need an understanding of their performance implications, especially
in frequently executed kernels. Before/after measurements help distinguish
expected costs from regressions.

[Development performance comparisons](performance-comparison.md) covers
comparing the same case across builds with timestep and detailed operation timings.

## Pull requests

A useful PR gives reviewers:

- The problem being addressed and the resulting behavior.
- Tests that exercise the change, their results, and the relevant CI checks.
- Performance implications and measurements where applicable.
- Documentation for changed interfaces or usage.

Keep unrelated cleanup separate so the numerical and behavioral changes are easy
to review. A passing CI status is evidence for the checks it ran; the PR should
identify any affected configurations that need additional testing.
