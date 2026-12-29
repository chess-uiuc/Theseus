# Shared EM parent and fluid mesh

`Coupling::SharedFluidMesh` owns a geometric root, a selected fluid submesh and,
optionally, a separately selected EM submesh. Neither solver domain has to contain
the other. Each selected cell keeps its root MPI owner. The cached Flux maps join
shared cells by root ID, without a physical point search or redistribution.

Create it collectively after parent refinement/partitioning and before creating
fluid finite-element spaces:

```cpp
#include "coupling/SharedFluidMesh.hpp"
auto meshes = Theseus::Coupling::SharedFluidMesh::Create(
    parent_mesh, {fluid_attribute}, "fluid-interface");
auto fluid_mesh = meshes->FluidMesh();
auto &em_mesh = meshes->EM();
auto &fluid_submesh = meshes->Fluid();
```

For partially overlapping domains, pass EM volume attributes as the fourth argument:

```cpp
auto meshes = Theseus::Coupling::SharedFluidMesh::Create(
    parent_mesh, {2, 3}, "FluidWall", {1, 2});
auto &geometric_root = meshes->Parent();
auto &em_mesh = meshes->EM();
```

This selects fluid attributes 2/3 and EM attributes 1/2. Only attribute 2 is shared.
Omitting the fourth argument retains the complete parent as the EM mesh.
`Parent()` always returns the geometric root; use `EM()` for Flux construction.
Both domains must be connected and share at least one volume attribute. EM IDs
must be positive and present in the root; all ranks supply the same selection.

`parent_mesh` is a shared pointer to an MFEM ParMesh. `FluidMesh()` returns an
aliasing shared pointer: a DG operator retaining it also retains the root and
both solver meshes. Keep these meshes unchanged after creation; refinement, movement or
independent repartitioning would invalidate the fixed correspondence. The helper
is host startup code. It adds no RHS/device-kernel work.

The supported parent is a conforming straight or curved two-dimensional mesh
with boundary elements. Selected fluid cells must be quadrilaterals; triangles
are permitted in EM-only regions. MFEM requires a connected selected domain. The helper
checks supported mesh type and globally present selection attributes; it does not
check connectivity. All ranks must call with the same selection and cut name.

Named volume and boundary attribute groups are copied where their attributes
occur in the fluid. Existing numeric IDs are retained. Groups containing only
exterior attributes are omitted. A cut exposed by extracting the fluid must have
an explicit name. All newly generated cut attributes use that name; callers
needing different conditions on different cuts need a more detailed boundary
assignment before this helper can serve them. Giving an existing name merges the
cut into that group. Copied names must agree across ranks.

An unlabeled fluid cut is created only in the fluid submesh. Retained physical
surface markers may also exist inside the root/EM mesh; the corrected Flux
exterior-only boundary handling leaves them as metadata, imposing no EM condition.

The helper, cached maps and EM source receiver support ranks with no fluid cells.
The actual P2 LLF Euler DG receiver also supports an empty-fluid rank; see the
[empty-rank DG results](dg-empty-fluid-results.md) for its startup, diagnostics,
stability and timestep checks. [Normal Simulation startup](fluid-domain-startup.md)
now configures fluid extraction.
The [runtime Flux adapter](runtime-flux.md) now uses this owner for EM solves and source delivery.

See [test results and plots](shared-fluid-mesh-results.md),
[exchange ownership](flux-exchange.md) and [test inventory](verification.md).


The geometric root is not passed to Flux when an explicit EM selection is supplied.
Fluid-only cells receive zero EM heat and force. EM-only material uses the configured
exterior conductivity. The runtime normalizes absorbed power over the shared cells.
Existing fluid labels and the explicit cut name still define fluid boundaries;
the EM selection does not change them. For distinct physical faces, retain their native interior boundary elements and
named attributes in the input root; MFEM carries them into the fluid submesh.
[Sibling-domain tests and plots](sibling-runtime-results.md).

See [retaining physical surfaces in the root](physical-fluid-surfaces.md) for separate labels, curved geometry and EM-boundary separation.

The [PX shared-domain recipe](px-coupling-domain.md) constructs and tests this mixed root while preserving cubic fluid geometry.
