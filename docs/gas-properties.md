# Shared gas-property evaluation

`GasModelInterface::EvaluateProperties` is a host-only API for requesting several
properties of one conservative state. The caller selects the properties explicitly:

```cpp
GasPropertyRequest request;
request.pressure = true;
request.temperature = true;
request.sound_speed = true;

const auto properties = gas.EvaluateProperties(state, request);
```

The interface accepts a `DofStateView`. Concrete gas models also accept the other
state views through their templated overload. Available requests are pressure,
temperature, sound speed, dynamic viscosity, thermal conductivity, and LTE electrical
conductivity [S/m]. The returned
`GasProperties` contains named values; unrequested values remain zero and must not
be interpreted as evaluated physical properties. An empty request performs no EOS
or transport evaluation.

An electrical-conductivity request on CPG throws `std::invalid_argument`, because
that model has no electrical transport property.

CPG delegates to its existing EOS and transport methods. It retains constant or
Sutherland viscosity and conductivity `mu * cp / Pr`.

LTE recovers temperature once for a nonempty request. When table properties are
needed, `LTEPropertySample` locates the density/temperature cell once and reuses
its interpolation weights for all requested properties. Its interpolation uses the
same four-corner expression as the runtime EOS. Viscosity comes from the LTE table
unless Sutherland is enabled; thermal and electrical conductivity always come
from their distinct LTE table planes. It is not reconstructed from a fixed Prandtl number. Requested property
indices absent from the table layout are rejected.

The sample is a temporary view of the gas model's existing host tables. It neither
owns nor copies them. The caller must keep the model and its tables alive during
evaluation. The API adds no state to the gas model and does not change device-cache
construction, existing timestep kernels. The device-callable concrete LTE gas method
`gas.electrical_conductivity(state)` uses the same tabulated property.

Visualization combines selected field dependencies into one request per point.
See [visualization output](visualization.md) for field selection and ownership.

`GasPropertyTests_standard` and `GasPropertyTests_sutherland` run in both CTest
configurations. They check CPG and analytic LTE values, agreement with individual
queries, table endpoints and interpolation, selective requests, unavailable
properties, and exactly one LTE temperature recovery (zero for an empty request).

For EM coupling, request electrical conductivity explicitly:

```cpp
GasPropertyRequest request;
request.electrical_conductivity = true;
auto properties = gas.EvaluateProperties(state, request);
// properties.electrical_conductivity is physical sigma [S/m].
```

Theseus obtains temperature from density and internal energy, removing kinetic
energy from the conservative total energy. It then interpolates sigma on the
existing density/temperature grid. The table builders retain PLATO's returned
electrical conductivity; they do not compute it from thermal conductivity or
apply a floor. The original LTE layout now has 10 planes, and Helmholtz has 7;
sigma is appended, preserving all existing property indices. Runtime allocation
and MPI broadcast use the layout count. Host/device views borrow the complete
owner vector; retain the owner and rebind views after resizing or changing storage.

Electrical conductivity is an opt-in property API, with no new visualization
field or EM runtime call in this change. See [tests and measured results](electrical-conductivity-results.md).

The optional [shared-mesh Flux harness](conductivity-transfer-results.md) evaluates
this scalar property directly at Flux material sampling points, using the cached
parent-to-fluid transforms. Theseus owns state and property evaluation; Flux
receives conductivity values and copies its own material field.
