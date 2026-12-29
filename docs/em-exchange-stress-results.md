# EM exchange stress results

DeltaAI job 3885392 passes CPU, MFEM debug-device and CUDA stress tests.
Each backend completed 147,788,928 checks with zero failures. The CUDA comparison
with the host used at most 2.13614e-6 of its allowed error. The independently
computed conductivity comparison used at most 2.14467e-6 of its allowed error.
The limits remain `1e-10 + 1e-10 * abs(reference)`; exact-copy and guard checks
remain exact. These exercise production sampling and source kernels across table
fixtures, input scales, empty/nonempty maps and small/large buffers.

See [test description](em-exchange-kernel-stress.md) and
[full focused HPC results](flux-worker-hpc-results.md).
