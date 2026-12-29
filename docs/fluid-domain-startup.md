# Select a fluid region from a shared parent mesh

Normal `Simulation` startup can extract the fluid cells from a larger parent mesh.
The fluid DG spaces and operator use the extracted mesh. The geometric root stays alive
for EM domain extraction, and each fluid cell keeps its parent rank ownership.
Omitting `runTime.fluid_domain` uses the entire input mesh as before.

Select fluid volume attributes in the input:

```json
{
  "runTime": {
    "mesh_file": "parent.msh",
    "dim": 2,
    "use_nc_mesh": false,
    "fluid_domain": {
      "attributes": [1],
      "cut_boundary_name": "FluidWall"
    },
    "conditions": {
      "boundary_conditions": {
        "FluidWall": {"type": "slip"}
      }
    }
  }
}
```

This is a configuration excerpt, not a complete runnable case. The slip condition
illustrates a closed verification chamber; choose the boundary condition required
by the physical case. Existing applicable boundary names are retained. New faces
exposed by selection use `cut_boundary_name`; it can merge them into an existing
named group. That name must have a configured boundary condition when cuts exist.
All new cuts share one group, so this interface does not yet support assigning
separate conditions to different newly exposed cuts.

Startup refines and partitions the parent first, then extracts the fluid before
constructing finite-element spaces, initial conditions, boundaries and sources.
There is no second partition of the fluid. Parent and fluid lifetimes are owned
by [SharedFluidMesh](shared-fluid-mesh.md). Do not refine, move or repartition
either mesh after this fixed correspondence is created.

The supported parent is a conforming straight or curved 2-D mesh with boundary
elements. Selected fluid cells must be quadrilaterals; exterior cells may also be
triangles. Set `use_nc_mesh` to false; its existing default is true and
this feature does not silently change it. Selection IDs must be positive integers
present in the parent. MFEM requires the selected region to be connected. An
empty selection, unknown volume attribute, unnamed cut or cut without a configured
boundary condition is an input error. Ranks with no fluid cells remain in the
simulation communicator and collective startup/timestep operations.

This connects mesh selection to the normal executable. The optional
[runtime Flux exchange](runtime-flux.md) uses the retained parent and live LTE
state when `em_coupling` is configured. Mesh-startup verification uses an analytic
prescribed energy source; the separate runtime Flux test uses actual coil solves.
See [mesh-startup results and plots](fluid-domain-results.md).


With EM coupling enabled, `em_coupling.attributes` optionally selects the actual
EM cells independently of `fluid_domain.attributes`. Omitting it uses the complete
root as before. The root can therefore contain fluid-only downstream cells without
including them in the EM solve. See [runtime Flux configuration](runtime-flux.md)
and [the sibling-domain results](sibling-runtime-results.md).

See [retaining physical surfaces in the root](physical-fluid-surfaces.md) for separate labels, curved geometry and EM-boundary separation.
