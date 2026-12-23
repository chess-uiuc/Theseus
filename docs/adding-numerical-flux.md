# Add a numerical flux

A numerical flux supplies both a two-point volume flux and a face flux.
[include/HLLFlux.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/HLLFlux.hpp) is a compact example of the interface;
[include/SimFactory_impl.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/SimFactory_impl.hpp) selects the concrete flux from the input.

## Implement the interface

1. Add a header under `include/` with an `InviscidFlux` object exposing the
   templated, `const`, `MFEM_HOST_DEVICE` methods `ComputeVolumeFlux` and
   `ComputeFaceFlux`. Match HLL's signatures and pointer layouts.
2. In `ComputeVolumeFlux`, consume the two conservative states and metric rows
   and write every equation of the mapped two-point flux. Preserve the symmetry
   and consistency properties required by the chosen volume discretization.
3. In `ComputeFaceFlux`, consume the minus and plus states and the supplied normal,
   and write every equation of the numerical normal flux. The normal carries
   geometric scaling; it is not necessarily a unit vector.
4. Use the gas model's layout and queries for thermodynamics and component
   indices. Include passive scalars and each supported spatial dimension.

Kernels receive a concrete gas model. Device code can use its device-ready data;
host virtual interfaces and host table pointers cannot be captured there.

## Make it selectable

Include the header in `SimFactory_impl.hpp`, add the input selector, and construct
a `PhysicsTraits<GasT, FluxT>` specialization passed to
`MakeTypedRHSOperator` beside a comparable existing branch. The CPG,
legacy LTE, and Helmholtz LTE branches select their supported combinations
separately. Add the flux to the branches its formulation supports and report
unsupported combinations clearly. Document the selector and assumptions in
[Numerical fluxes](numflux.md).

## Exercise it

Add component cases in [tests/test_riemann_fluxes.cpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/tests/test_riemann_fluxes.cpp): equal-state consistency,
normal reversal with swapped states, normal scaling, stationary/contact states
where applicable, and supported scalar layouts. Analytic physical fluxes provide
an independent reference for equal states. Add relevant viscous-face cases in
[tests/normal_viscous_face_tests.cpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/tests/normal_viscous_face_tests.cpp) so the combined face path is exercised.

For example, after building the test targets:

```bash
ctest --test-dir /path/to/build --output-on-failure \
  -R 'RiemannTestingSuite|NormalViscousFaces'
```

Add the selector to [tests/mms/mms_fluxes.py](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/tests/mms/mms_fluxes.py) where the flux supports the MMS
configuration, and extend the relevant convergence recipe or integrated checker.
A factory-level simulation verifies that the JSON selector reaches the new flux.
Run its CPU and CUDA paths and compare performance on a representative case.
[Adding tests](adding-tests.md) describes registration;
[performance comparisons](performance-comparison.md) describes measurement.
