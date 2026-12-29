# Coarse PX coupling-domain input

`full-device-coarse-fluid-q3.mesh` is an unchanged copy of the corrected fluid mesh
from `Outputs/px-boundaries/full-device-injection-meshes-20261224` in the development
workspace. SHA256:
`69cfb21d1247b10790365b1ed088254e740c20a29bdd706d8cf481ce09c8ea7b`.
It has 3,966 quadrilaterals, cubic geometry and eight physical boundary groups.
The shared-root generator adds the EM exterior without altering those fluid cells.

`config-startup.json` is a closed, one-step LTE/Flux/DG software check. It is not
a physical injection/outlet case: Axis uses symmetry and all other surfaces use
slip conditions, with initial density 1 kg/m³ and temperature 6000 K. Its 2.1 MHz,
three-coil input follows the supplied reference launch script after the -0.4 m
axial shift. The separate verification block supplies artificial material and
independent inlet dimensions used only by the geometry/exchange auditor.

Use [the construction and test procedure](../../../../../docs/px-coupling-domain.md)
to build the mesh tool, generate `px-shared-root-q3.mesh`, copy the starter beside
it and launch through `run_theseus.sh`. Extent/refinement convergence is still
required before using this mesh for physical predictions.

`em-study.json` defines a controlled fixed-conductivity EM resolution/truncation
matrix. It keeps this coarse fluid mesh fixed and varies only exterior resolution
or EM extents. See [the study procedure](../../../../../docs/px-em-convergence.md).
The final adjacent-pair convergence goal is separate from per-solve power checks.

Physical domain/resolution investigations use the standalone recipe at
`studies/px-em/README.md`; they are not part of the central regression suite.
Their helper tests and research executables remain built/tested normally.
