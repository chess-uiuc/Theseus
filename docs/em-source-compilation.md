# Electromagnetic source compilation and execution

`main.cpp` is an ordinary C++ entry point. It does not own or compile EM kernels.
The public electromagnetic-source header declares `UpdateCompact` and `Add`;
their implementations are in `src/ElectromagneticPower.cpp`. The
`theseus_em_source` target compiles that one implementation as CUDA when
`ENABLE_CUDA=ON`, and as ordinary C++ for a CPU build. There is one implementation,
not a separate GPU copy of the application.

The executable and source consumers link the same implementation. Host validation,
compact buffer ownership, device scatter and physical source addition keep the
same behavior. The kernel methods are invoked through normal host function calls;
MFEM dispatches their loops according to the process's device configuration.
Theseus fluid ranks can select CUDA while the separate Flux worker ranks select
CPU. Compiler language does not set the MPI rank's runtime device.

The px-simulation baseline already compiles `Simulation.cpp` and
`SourceConfiguration.cpp` with CUDA. Simulation instantiates the DG/RHS and
conductivity kernels. SourceConfiguration constructs registered point-source
models whose templated implementations instantiate source kernels. Their existing
CUDA assignments remain; the coupling does not require compiling main with CUDA.

`ElectromagneticPowerHostCaller_CPU` and, in CUDA builds,
`ElectromagneticPowerHostCaller_CUDA` use an ordinary C++ caller linked to this
implementation. They exercise repeated compact-map updates, exact zero forcing
outside the overlap, packet ownership and energy/momentum application. Expected
values are binary fractions and comparisons require exact equality. The CUDA
check also verifies that the requested CUDA backend is active. It catches both
header compilation failures and incorrect runtime results across the C++/CUDA
boundary. CPU execution alone does not establish CUDA compilation or execution.

The existing electromagnetic source, power transfer, timestep, refresh, feedback,
DG receiver, compact exchange and restart checks retain their expectations and
tolerances. This change relocates kernel implementation; it changes no physical
calculation or exchange schedule.

The focused HPC build includes the ordinary C++ caller executable. The batch
script runs its CUDA case alongside the other source/device checks before the
coupled runtime cases. A failed caller check blocks the dependent CUDA runtime
campaign; it is not treated as an expected failure.
