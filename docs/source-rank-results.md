# DG partition independence with prescribed power and force

**Both CPU partition checks pass. Every compared DOF is bitwise identical across
rank counts and cut directions, including every accepted RK4 step.**

The required result is **zero different bits** between a one-rank DG solution and
solutions computed on two or four ranks. This is a stronger requirement than
agreement within a numerical tolerance. Comparisons use native double-precision
DOFs placed in original element/reference-node order; no interpolated output or
floating-point reduction is used to assemble those comparisons.

The fixture uses the production Roe Euler and constant-transport CNS operators,
including face exchange and the production source-stage insertion. The periodic,
stretched 16-by-12 quadrilateral mesh uses degree 5 and a nonconstant density wave
with nonzero velocity. Every run starts from identical projected initial data.
Four RK4 steps use the fixed binary-exact timestep 2^-21 seconds. Partition cuts
run along both coordinate directions. Power and force depend only on original
element and node IDs using exactly representable binary fractions. The sources
are frozen through the four steps. They are prescribed inputs; Flux does not
solve an EM problem in this test.

## What the test checks

| Comparison/control | Required result |
|---|---|
| Initial state across partitions | Identical bytes |
| Zero-source RHS across partitions | Identical bytes |
| Nonzero power/force RHS across partitions | Identical bytes |
| State after each of four RK4 steps | Identical bytes |
| Final state across partitions | Identical bytes |
| Nonzero-source versus zero-source RHS | Different; sources must actually act |
| Initial versus final state | Different; the problem must actually evolve |

The existing unforced RankInvariance test continues to compare moving, rest and
wave cases for Euler and CNS. No previous case, assertion or tolerance was changed.
The new optional probe argument selects source-enabled evolution; its absence
preserves the existing one-Forward-Euler-step fixture.

Run in a Cartesian CPU build:

```bash
cmake --build BUILD --parallel 2 --target rank_invariance_probe
ctest --test-dir BUILD --output-on-failure \
  -R '^(RankInvariance_cpu|SourceRankInvariance_cpu)$'
```

The CTests use the configured MPI launcher. CUDA builds additionally register the
same within-backend comparisons for CUDA. Comparing CPU and GPU bytes is a
separate question. CPU execution cannot establish the device result.

These checks address DG partition independence with identical prescribed inputs.
They do not measure accuracy of the physical EM solution, reproduce a global
Flux solve across partitions, or implement the live EM/LTE refresh controller.

## Actual results

| Check | Actual result |
|---|---|
| Existing unforced RankInvariance_cpu | PASS; all previous cases retained |
| New SourceRankInvariance_cpu | PASS; Euler and CNS, 1/2/4 ranks, x/y cuts |
| Maximum different DOFs in a source comparison | **0**, required exactly 0 |
| Size of each compared field | 27,648 double-precision DOFs |
| Source effect control | 20,736 RHS DOFs changed in each run |
| Nonconstant evolution control | Initial and final fields differ in every run |

![Actual partition comparisons and source-driven evolution](assets/em-power-source/source-rank-invariance.png)

The top panel shows actual counts of different stored DOFs versus the one-rank
reference. Every entry is 0; any nonzero entry fails the test. The bottom panel
shows the computed change in energy density at the first reference node in each
original element. Rank/partition curves overlap exactly. It is an evolution
control, not comparison with an analytical EM solution.

Two focused CTests ran and passed in 12.07 s. No new full suite ran for these tests.
The complete evidence is under `ValidationRuns/flux-library/iteration-037/` in the
project workspace: XML/logs, native fields, discovery, source snapshot, hashes and
plot-generation inputs. These CPU results are for this mesh, flux, degree, state,
step count and source pattern; other configurations need their own checks.
