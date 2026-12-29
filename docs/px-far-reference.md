# Farther EM reference for the 0.4 m candidate

**Running this investigation:** physical campaigns are now separate from the
regression framework. Use the [standalone research commands](../studies/px-em/README.md).
Historical test counts below describe recorded executions, not current CTest entries.


**The 0.4 m candidate passes the tested 1% source-change goal at fixed 80 kW.**
All eight focused CTests pass: six preflight checks and two physical checks.
The physical phase took 20 min 12 s. Each excitation mode converged in 2,492
iterations with an actual relative residual of 5.9393e-14, below 1e-13.

| Compared domains | Heating | Axial force | Radial force |
|---|---:|---:|---:|
| 0.4 m candidate → 1.2 m reference | 0.2280% | 0.7973% | 0.2198% |
| 0.8 m reference → 1.2 m reference | 0.01930% | 0.05807% | 0.01863% |

These are volume-weighted spatial L2 differences, each required to be at most
1%. They measure changes in the source distributions, not merely total power.
The farther mesh has 178,592 cells and retains the original interior unchanged.
The fixed-current axial-force difference is 1.3057%; the passing conclusion is
specifically for fixed absorbed plasma power. No tolerance was changed.

The conclusion applies to the frozen LTE state and source window in an exterior
without resolved metal shielding. It is not a pointwise or infinite-domain error
bound. The previous legacy-domain sensitivity failure remains a recorded failure.
The full suite remains deferred.

| Role | Outer radius | Axial interval |
|---|---:|---|
| Candidate | 0.4 m | [−0.5, 0.05] m |
| Previous reference | 0.8 m | [−0.9, 0.3] m |
| Farther reference | **1.2 m** | **[−1.3, 0.7] m** |

The new volume is graded exterior. Coils, LTE conductivity snapshot, source
window, physical sample locations, refined interior, EM p=2 and 80 kW target
are unchanged. The solve uses the established 150-vector FGMRES method, original
backend AMG defaults, 1e-13 residual criteria and 5,000-iteration total budget.
The full software suite and a repeat of the 694k-cell study remain deferred.

## What must pass

`PXSnapshotFarReferenceCompare` directly compares both the candidate and previous
reference with the farther-reference fields. Each must change **heating, axial
force and radial force by at most the existing 1% goal at fixed 80 kW**.
The checker also requires valid actual linear residuals in both excitation modes,
the correct integrated power, unchanged probe positions and valid source scaling.

This prevents accepting the candidate merely because it agrees with an unstable
reference. All fixed-current, E/B and required-current diagnostics are retained;
the acceptance question here is explicitly fixed absorbed power. The previous
legacy-domain failure remains recorded with its unchanged assertions.

Passing this check means the candidate meets the tested finite-domain sensitivity
goal for this frozen state and source window. It is not a pointwise or exact
infinite-domain error bound. Full conductive-fluid support and representative
operating-state coverage remain separate checks.

## Test inventory

- `PXSnapshotFarReferenceComparisonTests`: exact synthetic-field checks for a
  genuine small-change pass, excess heating, each force component separately,
  unstable reference, a false convergence flag and invalid power/nonfinite data.
- `PXSnapshotDomainSetup_farther-refined`: constructs the larger domain and
  audits connectedness, positive Jacobians and unchanged original interior.
- `PXSnapshotDomainSolve_farther-refined`: solves both excitation modes and checks
  integrated source power, physical positions, field/source scaling and exports.
- `PXSnapshotFarReferenceCompare`: applies the fixed-power source criteria above
  to the completed physical fields, including their actual residual records.

Existing material, exterior, domain-comparison and residual helpers also pass.
Completed candidate/reference data and material are copied with recorded hashes;
no failed or pending prerequisite is treated as a pass.

## Run and plot

Use the standalone recipe linked above for physical runs and saved-data reanalysis.

`far-reference-comparison.json` is written under `BUILD/tests/px-snapshot-em`.
It preserves measured values and returns a failing test if the goal is missed.
Generate source-change/domain-layout and axial-profile figures with:

```bash
"$PYTHON" SOURCE/tools/plot_px_far_reference.py \
  --directory BUILD/tests/px-snapshot-em \
  --study SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/snapshot-study.json \
  --operating SOURCE/TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/config-startup.json \
  --material BUILD/tests/px-snapshot/material.json \
  --result BUILD/tests/px-snapshot-em/far-reference-comparison.json --output PLOTS
```

## Measured results

![Source differences against the unchanged 1% goal and tested domain extents](assets/em-power-source/px-far-reference.png)

The bars compare actual spatial sources. Every bar must stay below the dashed
1% line; both comparisons against the farther reference pass.

![Actual heating and force profiles for all three extents](assets/em-power-source/px-far-reference-profiles.png)

The curves show heating and each force component integrated over native axial
source cells. Their near-overlap supports the measured spatial comparison above;
it does not replace that check.

See [shielding and the physical model](px-shielding.md) before interpreting these
unshielded calculations as a prediction of the actual device.
