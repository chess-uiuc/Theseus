# PX conductivity from a supplied LTE snapshot

**Running this investigation:** physical campaigns are now separate from the
regression framework. Use the [standalone research commands](../studies/px-em/README.md).
Historical test counts below describe recorded executions, not current CTest entries.


Use the supplied torch density and temperature to define one frozen electrical
conductivity field for EM mesh/domain sensitivity tests. The source is the actual
LTE flow snapshot, replacing the prescribed uniform5S/m verification conductor.
This material preparation alone does not establish an adequate EM domain.

`tools/prepare_px_snapshot.py` reads the configured structured CGNS zone. It
checks tensor-product coordinates, explicitly reads Vertex or CellCenter data
location, checks finite positive rho,T,p, applies the axial shift, and constructs
material grids at the requested subdivision factors. The actual PX snapshot is
cell-centered:9,000 flow samples on a121-by76 geometry grid. For these data, rho/T
are bilinear interpolants through the cell centers. In the half-cell strips next
to the physical zone boundary, the nearest center value is held constant in the
normal direction. This preserves every source center value and supplies an explicit
boundary trace; it does not assert a conservative conversion of cell averages.
Vertex fields use their original nodal interpolant. Mixed field locations are
rejected. There is no extrapolation outside the physical source zone. Tiny measured deviations from a tensor grid
must meet the configured coordinate tolerance; they are not physical remeshing.

`px_snapshot_conductivity` evaluates equilibrium air11 composition and transport
with the same PLATO APIs used by the production Theseus LTE table builder. It
writes pressure and conductivity at native source locations and every requested state, checks composition
convergence and rejects nonphysical/nonfinite inputs or results. It uses direct
material-model evaluation rather than introducing thermodynamic-table interpolation
error into this frozen reference. A registered self-test compares pressure and
sigma with the production table builder at nine cold/hot, low/high-density nodes.

`tools/check_px_snapshot.py` compares EOS pressure with the original snapshot at
native source cells (or nodes for vertex input). It compares interpolated nodal conductivity against direct LTE
conductivity at independent two-point Gauss samples in every original cell.
Physical L2 norms include2*pi*r*dz*dr. The final subdivision must meet the declared
interpolation goal; all earlier errors are retained. A failed goal produces a
normal failing test and measured JSON. No EM result is inferred from a material pass.

## Actual results: five checks pass

The corrected actual-snapshot run passes all5 CTests, with no failed, skipped or
blocked tests, in4.54s. The eight independent interpolation regression cases pass;
PLATO pressure/sigma agree with the production table builder at nine test states.
Native EOS pressure differs from the stored snapshot by at most0.00008838%,
against a1% goal. Conductivity interpolation physical-L2 error falls from0.15295%
to0.04671% for material subdivision factors1 and2, both below1%. The final material
grid is ready for the frozen-state EM study. This is not an EM-domain result.

![Actual LTE temperature and reconstructed electrical conductivity](assets/em-power-source/px-snapshot-material.png)

The top panel shows temperature reconstructed through the supplied cell centers;
the bottom shows equilibrium air11 conductivity from the same rho/T state. The
conductivity peaks near4000S/m and falls strongly toward the cold edge. The same
material field will be used for every EM-domain comparison.

![Measured EOS and conductivity interpolation errors versus their goals](assets/em-power-source/px-snapshot-checks.png)

Left: EOS pressure should match the snapshot pressure (dashed equality line).
Middle: actual relative pressure differences are below the dashed1% limit.
Right: conductivity interpolants are checked against independent direct LTE
samples using physical-volume weights; the final error is0.04671%, below1%.
All source/test/configuration hashes match the completed run; only results files
were added afterward. [Complete measured metrics](px-snapshot-material-results.json).
No full suite ran and no EM-domain adequacy claim follows from these checks.

## Settings and reproduction

Settings live in
`TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/snapshot-study.json`:
zone, coordinate shift/tolerance, material subdivisions, mixture, background sigma
and acceptance goals. The background conductivity is recorded for subsequent EM
comparisons; this tool prepares only the conducting cylinder material.

Use the same MFEM/PLATO dependencies and Python environment as the solver. NumPy,
PyVista/VTK and Matplotlib are existing declared dependencies. Use the standalone
recipe for actual snapshot preparation, LTE evaluation and comparison. The normal
suite retains the independent interpolation and PLATO self-tests. It does not
launch the actual snapshot campaign, and no such pass is implied by its results.

