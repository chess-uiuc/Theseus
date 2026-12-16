# Add a visualization quantity

Visualization fields are selected by JSON name, allocated and registered with
MFEM, then updated from the conservative state at output time.

## Add the field

For a derived scalar such as specific kinetic energy:

1. Add an enum value to `VisualizationField` and a registry entry in
   [include/VisualizationConfig.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/VisualizationConfig.hpp). Increase the registry's array size.
   The entry supplies the JSON name, output name, component count, and required
   gas property. Scalars have one component; zero denotes the spatial dimension.
2. Add its evaluation to `VisualizationFields::ScalarValue` in
   [include/VisualizationFields.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/VisualizationFields.hpp). Specific kinetic energy can use the
   already computed `kinetic_energy_density / density`, with property `none`.
3. Document the input name, output name, and units in
   [Visualization](visualization.md).

The registry drives allocation and registration for derived scalars. Vector
fields also need the appropriate component assignment in `Update`; velocity is
the existing example.

## Thermodynamic quantities

`RequestProperty` collects all requested EOS and transport properties before the
point loop. `Update` evaluates the combined request once per point. For a new
thermodynamic property, extend `VisualizationProperty`, `RequestProperty`, and
[include/GasProperties.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/GasProperties.hpp), then implement its evaluation in the supported gas
models. Reuse the shared evaluation path so several output fields can share an
LTE temperature recovery. See [Gas properties](gas-properties.md).

## Check the result

Extend [tests/visualization_config_tests.cpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/tests/visualization_config_tests.cpp) for selection and registry behavior,
and [tests/visualization_fields_tests.cpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/tests/visualization_fields_tests.cpp) for values and component counts.
For specific kinetic energy, a state with prescribed density and velocity gives
an independent expected value of half the squared speed. Existing counting-gas
tests illustrate how to check shared property evaluation.

```bash
ctest --test-dir /path/to/build --output-on-failure \
  -R 'VisualizationConfigTests|VisualizationFieldsTests'
```

Extend [tests/derived_visualization_integration_test.py](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/tests/derived_visualization_integration_test.py) to request the quantity
and verify the exported field name, shape, and values. Include supported gas
models and the relevant MPI/device path. Register any new checker through
[Adding tests](adding-tests.md).
