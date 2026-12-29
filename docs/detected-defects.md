# Findings and investigations during EM coupling development

This register distinguishes a verified fixture problem from an unresolved
numerical attribution. It is not a general audit of Theseus.

| ID | Finding | Current status |
|---|---|---|
| DG-001 | The earlier Pirozzoli/Roe DG fixture exceeded the closed-energy limit. It was also an unsuitable general LTE numerical setup: default Roe dissipation uses gamma-law assumptions. | The fixture baseline is corrected to LTE-compatible LLF/LFR and passes the unchanged 1e-8 requirements. The earlier Pirozzoli-specific discrepancy is retained for investigation. A confirmed general DG-geometric defect was not established; that broad attribution is withdrawn. |
| DG-002 | DG startup reads local element zero to obtain polynomial metadata, and cache setup/diagnostics assume nonempty volume and interior-face arrays. An empty-fluid rank aborts. The element-zero lookups and zero-face assertion are present in the Theseus reference. | Fixed for the tested Euler receiver: use MFEM's typical finite element, validate exact array sizes including zero, and run the actual empty-rank DG regression. |
| SRC-001 | Source initialization rejects an attribute marker without an element-attribute array even when the rank has zero elements. The standard SourceSystem condition is present in the Theseus reference; the new EM source copied that condition. | Fixed in both validators: require the array when there are local elements. Unit tests still reject a nonempty mesh missing the array; actual empty-rank DG delivery is tested. |
| DG-003 | Normal Simulation/blending startup and the indicator constructor also obtain metadata through local element zero. Selecting one fluid cell across two ranks exposed segmentation faults on the empty rank. | Fixed: use MFEM's typical finite element. The actual executable passes with subcell blending still enabled; this is uniform-state startup coverage, not a nonuniform blending study. |
| STATE-001 | Density/momentum/energy view offsets use a point index at DOF zero. That asserts for an empty equation block. | Fixed: block offsets have their own validated operation. Point-access bounds checks are unchanged. The added state test first failed, then passed alongside actual empty-rank startup. |
| EM-RES-001 | The artificial narrow runtime box gives strongly different normalized currents on its coarse P3/P8 meshes, despite correct power delivery. | Resolution problem in the verification inputs. The automated current check uses independent P14/original and P8/refined solutions and passes its fixed 0.1% agreement goal. Coarse current errors remain visible in the results plot; those cases test energy transfer, not current accuracy. |
| MPI-001 | Role-aware main startup and Simulation both initialized MPI, causing startup to abort. This was introduced while adding CPU worker startup. | Fixed by checking whether MPI is initialized before Simulation initializes it. Normal in-process and worker startup regressions pass. |
| DEVICE-001 | `Simulation` declared its MFEM device owner after fields/operators, so C++ destroyed the device before those objects. The declaration order is also present in the Theseus reference. | Fixed by placing device ownership before MFEM objects, with worker job ownership earlier still. CPU startup/teardown is tested; CUDA teardown validation follows the device run. |

Changing from Pirozzoli to LLF changes volume and face fluxes, so it does not prove
Roe caused the earlier energy error. The synthetic table itself has constant
gamma. A comparison retaining Pirozzoli volume flux with LTE-compatible face
dissipation is needed to separate those questions. No production discretization
or flux default was changed. There is currently no failing LLF receiver test.

The original Pirozzoli source, executable, failure logs, trajectories, diagnostic
calculation and plots remain under iteration-040 in the validation evidence.
[Current LLF results and the earlier evidence](dg-receiver-results.md).
