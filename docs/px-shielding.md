# Shielding in the PX electromagnetic model

Conducting hardware can change the field, plasma heating and Lorentz force, and
can change how far the numerical exterior must extend. Its effect cannot be
quantified for PX until the actual hardware is identified.

## What the present calculation includes

The domain study includes the frozen LTE plasma conductivity. Other material
regions use a background conductivity of 1e-6 S/m. No conducting hardware shield
is resolved. Wall temperature labels are not electrical material specifications.
No shield geometry, thickness, conductivity or permeability was found in the PX
mesh script and coordination files examined. That does not establish whether the
real device has a shield.

The 0.4 m candidate passes the 1% fixed-80 kW extent check for this model and
source window. That result does not determine the appropriate domain for an
unknown shielded configuration.

## Continuous enclosure and slotted shield have different effects

A continuous conducting chamber or enclosure supports induced currents that
oppose the changing magnetic field. Those currents alter inductive coupling and
dissipate power in the metal. A sufficiently enclosing shield may reduce the
sensitivity to a numerical boundary outside it; openings, ends and electrical
joints matter, so that reduction must be tested.

A longitudinally slotted Faraday shield can suppress capacitive coupling while
interrupting the azimuthal current loops that would block inductive coupling.
Slots do not eliminate all metal losses. These distinctions are demonstrated in
[research on internal Faraday shields](https://www.mdpi.com/2571-6182/5/3/22).
Its measured efficiency changes concern a different device and are not PX estimates.

A zero tangential electric-field boundary is a
[perfect-electric-conductor approximation](https://doc.comsol.com/6.3/doc/com.comsol.help.rf/rf_ug_radio_frequency.07.088.html).
If the legacy Eθ=0 boundary coincides with a real sufficiently conducting enclosure,
it could represent hardware rather than a free-space truncation. We have not
established that correspondence. Moving such a physical boundary would change the
physical model. The current extent study treats the moved boundaries as numerical
exterior boundaries and leaves the supplied chamber geometry unchanged.

## What the library would need

The extracted axisymmetric solver computes azimuthal induction; it does not model
coil-voltage-driven capacitive coupling or RF sheaths. A continuous axisymmetric,
nonmagnetic conductor can in principle be represented through its conductivity,
but the present study driver assigns all nonplasma regions the background value.
Solid material properties must be kept separate from Theseus fluid conductivity.

A slotted shield cannot be replaced faithfully by a solid axisymmetric cylinder:
that would restore the closed current loops the slots interrupt. Depending on its
construction, use a 3D reference or a separately verified effective material model.
The current solver uses one global permeability; magnetic shielding would require
additional material and loss modeling.

Skin depth is δ = sqrt(1/(π f μ σ)). At 2.1 MHz and μ=μ0, illustrative conductivities
of 5.8e7 and 1e6 S/m give approximately 46 and 347 micrometres, respectively.
These are assumed examples, not identified PX materials. Very thin skin layers
need not force the entire exterior to use tiny volume elements. A verified
[surface-impedance treatment](https://www.comsol.com/support/learning-center/article/understanding-the-options-for-meshing-and-geometric-modeling-of-conductors-in-electromagnetic-fields-81171)
may represent a suitable thick conductor without resolving its bulk. That facility
has not been implemented and verified in this library.

## Hardware information and next comparison

Identify material and temperature-dependent conductivity/permeability, thickness,
location relative to the coils, axial ends, ports, slots, end rings and electrically
continuous joints. Grounding matters especially for electrostatic shielding.
Confirm whether the stated 80 kW means generator power or power absorbed by plasma.

Keep the present unshielded calculation as a baseline. Once hardware information
is available, add the actual conductors, verify their induced currents and losses,
and repeat the source-distribution and exterior-size comparisons. Track plasma,
shield and coil power separately. Metal heating and force must not be delivered
as fluid sources. Holding plasma absorption at 80 kW can require a different coil
current when shielding is added; holding generator input at 80 kW is a different
operating condition.
