# One RHS evaluation

MFEM's time integrator calls `RHSOperator::Mult(u, dudt)` at each stage.
The diagrams follow the Cartesian Euler and Navier–Stokes paths; the operators
also contain axisymmetric terms when that formulation is enabled.

## Cache lifetime

`Finalize` prepares mesh geometry, restrictions, boundary descriptors and packed
boundary states, subcell metrics when enabled, and the concrete device gas model.
These objects live in the operator and device caches. Work vectors are retained
and resized as needed. Mesh or boundary setup changes require the corresponding
setup path to refresh its cached data.

Each `Mult` clears the solution-restriction readiness flags, prolongates the
incoming state, and fetches its volume, interior-face and boundary-face views.
Assembly reuses those views during this evaluation. Their storage persists;
their values belong to the current state.

## Inviscid path

```mermaid
flowchart TD
    setup["Finalize: geometry, restrictions, BC payloads<br/>operator_cache and device_cache"]
    entry["RHSOperator::Mult(u, dudt)"]
    views["Refresh restricted solution views<br/>uVol, uInt, uBnd"]
    blend["Subcell indicator and blending<br/>when enabled"]
    zero["Zero local RHS buffer"]
    vol["MultEuler_Volume<br/>volume flux differencing, sources, optional FV blending"]
    interior["MultEuler_InteriorFaces<br/>two traces and numerical normal flux"]
    boundary["MultEuler_BoundaryFaces<br/>boundary state and numerical normal flux"]
    finish["Transpose prolongation to true DOFs<br/>zero essential entries; clear readiness flags"]
    setup -.-> views
    setup -.-> vol
    entry --> views --> blend --> zero --> vol --> interior --> boundary --> finish
    click entry href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/RHSOperator_impl.hpp" "RHSOperator_impl.hpp" _blank
    click setup href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/dgsem_cache.hpp" "dgsem_cache.hpp" _blank
    click vol href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/EulerOperator_impl.hpp" "EulerOperator_impl.hpp" _blank
    click interior href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/EulerOperator_impl.hpp" "EulerOperator_impl.hpp" _blank
    click boundary href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/EulerOperator_impl.hpp" "EulerOperator_impl.hpp" _blank
```

Volume and face contributions are scattered through the corresponding restriction
transpose operations. Sources enter the volume contribution. Face kernels read
the cached geometry and the concrete `device_cache.gas`.

## Viscous path

```mermaid
flowchart TD
    setup["Persistent geometry, restrictions, BC data<br/>concrete device gas"]
    entry["RHSOperator::Mult<br/>refresh solution views, blending; zero RHS"]
    entropy["ComputeEntropyState(u)"]
    gv["GradOperator_Volume"]
    gi["GradOperator_InteriorFaces"]
    gb["GradOperator_BoundaryFaces"]
    gt["Assemble entropy gradient on true DOFs"]
    primitive["ComputeGradPrimFromGradEntropy<br/>overwrite gradient work buffers"]
    prolong["MultCNS: prolongate primitive gradients"]
    volume["MultCNS_Volume<br/>inviscid and viscous volume terms, sources"]
    interior["MultCNS_InteriorFaces<br/>inviscid flux and viscous normal flux"]
    boundary["MultCNS_BoundaryFaces<br/>boundary state and gradient treatment"]
    finish["Assemble residual on true DOFs<br/>zero essential entries; clear readiness flags"]
    setup -.-> gv
    setup -.-> volume
    entry --> entropy --> gv --> gi --> gb --> gt --> primitive --> prolong
    prolong --> volume --> interior --> boundary --> finish
    click entry href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/RHSOperator_impl.hpp" "RHSOperator_impl.hpp" _blank
    click setup href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/dgsem_cache.hpp" "dgsem_cache.hpp" _blank
    click entropy href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/NSOperator_impl.hpp" "NSOperator_impl.hpp" _blank
    click gv href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/NSOperator_impl.hpp" "NSOperator_impl.hpp" _blank
    click gi href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/NSOperator_impl.hpp" "NSOperator_impl.hpp" _blank
    click gb href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/NSOperator_impl.hpp" "NSOperator_impl.hpp" _blank
    click volume href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/NSOperator_impl.hpp" "NSOperator_impl.hpp" _blank
    click interior href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/NSOperator_impl.hpp" "NSOperator_impl.hpp" _blank
    click boundary href "https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/NSOperator_impl.hpp" "NSOperator_impl.hpp" _blank
```

The auxiliary gradient assembly is the BR1 part described in
[Discretization](discretization.md). Its boundary treatment and the residual's
boundary treatment are separate phases. The primitive-gradient buffers are then
reused by all three residual assembly phases.

## Follow the implementation

| Operation | Source |
| --- | --- |
| Setup, state restrictions, RHS wrapper | [include/RHSOperator_impl.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/RHSOperator_impl.hpp) |
| Euler assembly sequence | [include/EulerOperator_impl.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/EulerOperator_impl.hpp) |
| Entropy gradient and viscous assembly sequence | [include/NSOperator_impl.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/NSOperator_impl.hpp) |
| Cache storage and construction | [include/dgsem_cache.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/dgsem_cache.hpp), [include/dgsem_cache_utilities.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/dgsem_cache_utilities.hpp) |
| Point kernels and boundary operations | [include/DGSEMIntegrator.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/DGSEMIntegrator.hpp), [include/bc_kernels.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/bc_kernels.hpp) |
| Volume sources | [include/SourceTerms.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/SourceTerms.hpp) |
