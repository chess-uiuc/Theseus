# Add an equation of state

[include/GasModel.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/GasModel.hpp) combines an EOS, transport model, physical constants, and
state layout as `GasModel<EOSImpl, TransportImpl>`. The host interface wraps this
concrete model; RHS kernels receive its concrete device-ready representation.

## Implement thermodynamic queries

Use `IdealSingleGasEOS` in [include/EOS.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/EOS.hpp) as an interface example and inspect
the calls delegated by `GasModel`. The EOS supplies pressure, temperature, sound
speed, energy conversions, and the additional thermodynamic queries used by the
selected fluxes. Preserve their units and distinction between energy density and
specific energy.

Implement `thermodynamic_state` for supported physical input pairs so initial and
boundary states can be packed consistently. The viscous path also needs entropy
variables, conversion from entropy gradients to primitive gradients, temperature
gradients, and wall thermodynamics. Fluxes requiring special thermodynamic means
need the corresponding implementation or an explicit unsupported selection.

For tabulated models, separate the owning host tables from the views passed to
the device. Keep those allocations alive for the simulation, and construct the
device representation through the gas model's `to_device` path.
[Helmholtz LTE interfaces](helmholtz-development.md) illustrates table ownership
and device queries.

## Connect the model

Add its `gas_model` selector and concrete gas/transport construction in
[include/SimFactory_impl.hpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/include/SimFactory_impl.hpp). Select supported flux combinations there. Keep
input validation and table loading in startup; the RHS uses the resulting model
without string dispatch. Extend combined property requests where appropriate;
[Gas properties](gas-properties.md) describes the shared evaluation interface.

Document the input settings, supported thermodynamic ranges, and failure behavior.
For range errors and invalid states, provide diagnostics that identify the
physical state and the failed query.

## Verify thermodynamics and use in Theseus

Start with [tests/eos_tests.cpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/tests/eos_tests.cpp) and [tests/gas_model_tests.cpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/tests/gas_model_tests.cpp) for analytic
states, round trips between physical and conservative states, and thermodynamic
identities. Test inversions near the supported range limits and independently
check derivative and sound-speed relationships. Table nodes, interpolated states,
and invalid states need coverage for a tabulated EOS.

Extend [tests/physical_state_tests.cpp](https://github.com/chess-uiuc/Theseus/blob/275b57a9460f7760ff2761fec9a6e76a7814b356/tests/physical_state_tests.cpp) and relevant boundary/property/output
checks so initialization, walls, and visualization exercise the new model.
The Helmholtz CPU/CUDA tests provide examples of device query tests.

Build the affected targets and run their registered CTest entries with
`ctest --test-dir /path/to/build --output-on-failure -R '<matching tests>'`.
Add an integrated case using the new JSON selector through
[Adding tests](adding-tests.md), and exercise the inviscid and viscous
capabilities the model supports. Check performance where EOS queries enter the
RHS; an output-only property query has a different cost profile.
