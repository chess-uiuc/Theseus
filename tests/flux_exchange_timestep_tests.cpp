// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/FluxSourceDelivery.hpp"
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace
{
using namespace Theseus;
constexpr int nodes = 4;
using Rate = std::array<double, 3>;
const std::array<Rate, 3> rates{ Rate{ 20, 2, -1 }, Rate{ 7, -3, 4 }, Rate{ 0, 1, 2 } };
const std::array<double, 4> edges{ 0, .25, .75, 1 };
void
Check (bool ok, const char *message)
{
  if (!ok)
    {
      throw std::runtime_error (message);
    }
}
void
Near (double actual, double expected)
{
  Check (std::isfinite (actual) && std::abs (actual - expected) <= 1e-10 + 1e-10 * std::abs (expected),
         "Timestep result differs from independently integrated source");
}
flux::SourceProjectionSnapshot
Packet (const Rate &rate)
{
  flux::SourceProjectionSnapshot p;
  p.fluid_order = 1;
  p.cells.resize (1);
  auto &cell = p.cells.front ();
  cell.fluid_element = 0;
  cell.values.SetSize (nodes, 3);
  for (int c = 0; c < 3; ++c)
    for (int n = 0; n < nodes; ++n)
      cell.values (n, c) = rate[c];
  return p;
}
class SourceEvolution final : public mfem::TimeDependentOperator
{
public:
  Sources::System sources;
  Sources::ElectromagneticPowerSource *power;
  mutable int evaluations = 0;
  mutable double first_stage = 0, last_stage = 0;
  SourceEvolution () : mfem::TimeDependentOperator (4 * nodes)
  {
    auto owned = std::make_unique<Sources::ElectromagneticPowerSource> ();
    power = owned.get ();
    sources.Add (std::move (owned));
    Sources::MeshView mesh;
    mesh.elements = 1;
    mesh.dofs = nodes;
    mesh.equations = 4;
    mesh.dimension = 2;
    mesh.layout = StateLayout (2, 1);
    mesh.communicator = MPI_COMM_WORLD;
    sources.Initialize (mesh);
  }
  void
  Mult (const mfem::Vector &state, mfem::Vector &rhs) const override
  {
    // Reject before touching RHS or allowing an RK stage to use stale rates.
    Check (power->Ready (), "No valid source after failed refresh");
    rhs.SetSize (Height ());
    rhs = 0.0;
    const_cast<Sources::System &> (sources).AddStage ({ GetTime (), 0, state.Read () },
                                                      rhs.ReadWrite ());
    if (evaluations == 0)
      first_stage = GetTime ();
    last_stage = GetTime ();
    ++evaluations;
  }
};
std::array<double, 4>
Expected (double t)
{
  std::array<double, 4> u{ 2, 6, -2, 110 }; // rho=2, u=(3,-1), kinetic=10, internal=100.
  for (int k = 0; k < 3; ++k)
    {
      const double duration = std::max (0.0, std::min (t, edges[k + 1]) - edges[k]);
      u[1] += duration * rates[k][1];
      u[2] += duration * rates[k][2];
      u[3] += duration * rates[k][0];
    }
  return u;
}
void
Validate (const mfem::Vector &u, double time, const std::string &method, int substeps, int size,
          std::ofstream &csv)
{
  auto exact = Expected (time);
  const double *x = u.HostRead ();
  for (int c = 0; c < 4; ++c)
    for (int n = 0; n < nodes; ++n)
      Near (x[c * nodes + n], exact[c]);
  std::array<double, 4> local{}, global{};
  for (int c = 0; c < 4; ++c)
    for (int n = 0; n < nodes; ++n)
      local[c] += x[c * nodes + n] / (nodes * size);
  MPI_Allreduce (local.data (), global.data (), 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  for (int c = 0; c < 4; ++c)
    Near (global[c], exact[c]);
  const double kinetic = (global[1] * global[1] + global[2] * global[2]) / (2 * global[0]);
  const double exact_kinetic = (exact[1] * exact[1] + exact[2] * exact[2]) / (2 * exact[0]);
  Near (global[3] - kinetic, exact[3] - exact_kinetic);
  if (csv)
    csv << method << ',' << substeps << ',' << time << ',' << global[1] << ',' << exact[1] << ','
        << global[2] << ',' << exact[2] << ',' << global[3] << ',' << exact[3] << ','
        << global[3] - kinetic << ',' << exact[3] - exact_kinetic << '\n';
}
void
Case (mfem::ODESolver &solver, const std::string &name, int substeps, int size, std::ofstream &csv)
{
  SourceEvolution op;
  solver.Init (op);
  mfem::Vector state (4 * nodes);
  auto initial = Expected (0);
  for (int c = 0; c < 4; ++c)
    for (int n = 0; n < nodes; ++n)
      state[c * nodes + n] = initial[c];
  double time = 0;
  Validate (state, time, name, substeps, size, csv);
  for (int interval = 0; interval < 3; ++interval)
    {
      op.power->Invalidate ();
      // An upstream solve failure leaves the source unusable, even though an old
      // successful packet existed. Delivery failure must have the same effect.
      if (interval > 0)
        {
          for (int failure = 0; failure < 2; ++failure)
            {
              if (failure == 1)
                {
                  Coupling::DeliverFluxPower (*op.power, Packet (rates[interval - 1]));
                  auto bad = Packet (rates[interval]);
                  bad.cells.clear ();
                  bool rejected = false;
                  try
                    {
                      Coupling::DeliverFluxPower (*op.power, bad);
                    }
                  catch (const std::invalid_argument &)
                    {
                      rejected = true;
                    }
                  Check (rejected, "Malformed exchange was accepted");
                }
              Check (!op.power->Ready (), "Failed refresh left stale rates ready");
              mfem::Vector before (state);
              double before_time = time;
              double dt = (edges[interval + 1] - time) / substeps;
              bool rejected = false;
              try
                {
                  solver.Step (state, time, dt);
                }
              catch (const std::runtime_error &)
                {
                  rejected = true;
                }
              Check (rejected, "Integrator accepted invalid source");
              Check (time == before_time, "Failed refresh advanced time");
              for (int i = 0; i < state.Size (); ++i)
                Check (state[i] == before[i], "Failed refresh advanced state");
            }
        }
      auto packet = Packet (rates[interval]);
      Coupling::DeliverFluxPower (*op.power, packet);
      packet.cells.front ().values = 999.0; // Owned rates must survive caller mutation.
      const double dt0 = (edges[interval + 1] - edges[interval]) / substeps;
      for (int step = 0; step < substeps; ++step)
        {
          double dt = dt0;
          op.evaluations = 0;
          solver.Step (state, time, dt);
          Check (op.evaluations > 0, "Integrator did not evaluate source stages");
          Near (op.first_stage, time - dt0);
          Check (op.last_stage <= time + 1e-12, "Source stage passed exchange boundary");
          Validate (state, time, name, substeps, size, csv);
        }
      Near (time, edges[interval + 1]);
    }
}
}
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  mfem::Device device ("cpu");
  int rank = 0, size = 1;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &size);
  try
    {
      std::ofstream csv;
      if (!rank)
        {
          csv.open ("exchange-timestep.csv");
          Check (bool (csv), "Cannot write timestep results");
          csv << std::setprecision (17)
              << "method,substeps,time,momentum_z,expected_momentum_z,momentum_r,expected_momentum_r,"
                 "total,expected_total,internal,expected_internal\n";
        }
      for (int substeps : { 1, 4, 16 })
        {
          mfem::ForwardEulerSolver fe;
          Case (fe, "ForwardEuler", substeps, size, csv);
          mfem::RK2Solver rk2;
          Case (rk2, "RK2", substeps, size, csv);
          mfem::RK3SSPSolver rk3;
          Case (rk3, "RK3SSP", substeps, size, csv);
          mfem::RK4Solver rk4;
          Case (rk4, "RK4", substeps, size, csv);
        }
      if (!rank)
        std::cout << "MFEM timestep, packet replacement, frozen intervals and failed-refresh rejection "
                     "verified\n";
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
  return 0;
}
