# Theseus GPU / Flux CPU coupling

Theseus advances the fluid on GPUs. Flux solves the stationary axisymmetric EM
problem periodically on CPU worker ranks. Electrical conductivity carries the
fluid's effect into Flux; heating and Lorentz force carry the EM effect back.
The fluid waits for each EM refresh to complete before advancing. Between
refreshes it reuses the last returned sources.

## Build and installation

Flux is an optional separately installed TPL. Both libraries use the same
MFEM/MPI/HYPRE installation. The installed Flux library is ordinary C++ even when
MFEM supports CUDA. Runtime backend selection happens separately in each process.

```mermaid
flowchart LR
    F[Flux Git source at selected revision] --> FB[Build and install Flux]
    M[Installed MFEM / MPI / HYPRE] --> FB
    FB --> P[Flux CMake package and library]
    P --> T[Configure Theseus with THESEUS_WITH_FLUX=ON]
    M --> T
    T --> B[Build Theseus CUDA executable]
```

`THESEUS_WITH_FLUX=OFF` leaves Flux optional. With
`THESEUS_WITH_FLUX=ON`, Theseus requires `AXISYMMETRIC=ON` and calls
`find_package(Flux REQUIRED CONFIG)`. Configuration fails if the installed package
cannot be found; it does not silently disable coupling. Set `CMAKE_PREFIX_PATH`
to the Flux and shared dependency prefixes, or use their common installation
prefix. The application links `Flux::Axisymmetric`.

## Processes and mesh ownership

One job runs the same executable in two rank groups. With N fluid ranks, the
launcher starts 2N MPI processes. World ranks0 through N-1 are fluid ranks; ranks
N through2N-1 are CPU workers. Pair fluid rank i with worker world rank N+i.
The groups use separate communicators for fluid and EM collectives. Pairing does
not itself bind CPUs/GPUs or guarantee pairs are on the same node.

```mermaid
flowchart TB
    J[One MPI job: 2N processes] --> F[Fluid communicator: N Theseus ranks]
    J --> W[Worker communicator: N Flux ranks]
    F --> G[GPU fluid state and LTE tables]
    W --> C[CPU EM fields, matrix and solver]
    G -->|At refresh: compact conductivity via host staging and MPI| C
    C -->|At refresh: compact heating and force, plus solve report| G
```

At startup each fluid rank sends its partition of the shared parent mesh,
including curved geometry, labels and parallel connectivity, plus domain
selections and solver settings. The paired worker reconstructs fluid/EM subsets
and verifies their identity. Workers return a fixed compact sampling/source
layout; Theseus caches the corresponding GPU interpolation and scatter maps.
This setup repeats after process restart, not at every refresh.

The meshes can cover different physical regions, but overlap cells share the
same parent ownership. Domain boundaries can cross MPI partition boundaries along
parent cell faces. This path does not support arbitrary unrelated mesh
partitionings or retaining cached maps after changing mesh ownership.

## What moves at each refresh

| Direction | Data | When |
| --- | --- | --- |
| Theseus to Flux | Electrical conductivity at the fixed compact material points, with exchange identity/time | Scheduled refresh only |
| Flux to Theseus | Projected volumetric heating and axial/radial force values at the fixed source layout, plus solve report | After that EM solve |
| GPU to CPU staging | Compact conductivity buffer | Before sending conductivity |
| CPU to GPU staging | Compact returned source values | Before source scatter/publication |

The full evolving fluid state and LTE tables stay with Theseus. On the GPU,
Theseus first interpolates conserved state to each declared material point,
then evaluates electrical conductivity from that state using its LTE model.
It does not interpolate a precomputed nodal conductivity field in this path.
Flux uses the returned conductivity in its configured material representation,
solves collectively, and conservatively projects sources into the receiver.

Heating adds directly to total-energy rate. Force adds to momentum rate. No
additional velocity-dot-force term is added to total energy. Mass and passive
variables receive no EM source.

## Timestep sequence

The fluid simulation clock sets the refresh schedule. This is a stationary EM
solve at selected fluid times, not a separately time-integrated EM simulation.

```mermaid
sequenceDiagram
    participant T as Theseus control / fluid communicator
    participant G as Theseus GPU
    participant W as Flux CPU worker communicator
    Note over T,W: Startup: mesh/configuration handoff, identity checks, cached maps
    loop Before each fluid timestep at time t
        T->>T: Is an EM refresh due?
        alt Refresh is due
            T->>G: Sample current conserved state and evaluate LTE conductivity
            G-->>T: Compact conductivity buffer (host staging)
            T->>W: Conductivity with exchange identity and time
            W->>W: Update material, solve EM, normalize power, project heat/force
            W-->>T: Compact source buffer and solve report
            T->>T: Validate response
            T->>G: Upload/scatter sources and mark them ready
            T->>T: Advance refresh schedule after successful publication
        else Refresh is not due
            Note over T,G: Keep existing source values
        end
        T->>T: Limit timestep to next refresh and other scheduled events
        T->>G: Advance fluid timestep using held EM sources
        G-->>T: Updated conserved state
        Note over T,G: Save scheduled output/checkpoint
    end
```

EM sources remain fixed through the fluid integrator's stages and through
subsequent steps until the next refresh. The fluid step is shortened when needed
to land on the refresh event. Flux is not solved at every Runge–Kutta stage.
A failed refresh must not publish a partial update or advance the refresh clock.

## Checkpoint and restart

A checkpoint stores fluid conserved state, held EM sources and the refresh
schedule. Saving only conserved state would lose the earlier state that produced
the currently held sources when the checkpoint is between refreshes.

On restart the worker mesh/solver and cached maps are rebuilt. Theseus restores
the saved sources and schedule and continues using them until the next scheduled
refresh. It does not force an extra EM solve at restart. The current exact-restart
checks require compatible mesh/partition and fluid-rank count.

See [runtime configuration and launch](cpu-worker-runtime.md),
[hardware test results and plots](flux-worker-hpc-results.md), and
[test inventory](flux-worker-cuda-testing.md).
