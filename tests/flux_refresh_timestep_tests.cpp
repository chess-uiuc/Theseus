// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/FluxSourceDelivery.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>

namespace
{
using namespace Theseus;
constexpr double pi = 3.14159265358979323846, radius = .02, length = .05, electric_scale = 1000;
constexpr double frequency = 450000, omega = 2 * pi * frequency, permeability = 4 * pi * 1e-7;
constexpr int nodes = 9;
const double time_unit = std::ldexp (1., -14);
const std::array<double, 4> edges{ 0, time_unit, 3 * time_unit, 4 * time_unit };
const std::array<double, 3> conductivities{ 100, 200, 50 }, amplitudes{ 1, .5, 1.5 };
void
Check (bool pass, const char *message)
{
  if (!pass)
    {
      throw std::runtime_error (message);
    }
}
void
Near (double actual, double expected)
{
  Check (std::isfinite (actual) && std::abs (actual - expected) <= 1e-10 + 1e-10 * std::abs (expected),
         "Source timestep differs from integrated delivered nodal rates");
}
void
Budget (double actual, double expected)
{
  Check (std::isfinite (actual) && std::abs (actual - expected) <= 1e-8 * std::abs (expected),
         "Fluid energy/momentum gain differs from independent RF time integral");
}
template <class Action>
void
Reject (Action action)
{
  bool rejected = false;
  try
    {
      action ();
    }
  catch (const std::exception &)
    {
      rejected = true;
    }
  Check (rejected, "Failed refresh exposed usable stale fields or source");
}
class Conductivity final : public mfem::Coefficient
{
public:
  double value;
  bool invalid = false;
  int evaluations = 0;
  explicit Conductivity (double sigma) : value (sigma) {}
  double
  Eval (mfem::ElementTransformation &, const mfem::IntegrationPoint &) override
  {
    ++evaluations;
    return invalid ? std::numeric_limits<double>::quiet_NaN () : value;
  }
};
class Load final : public mfem::Coefficient
{
  double sigma, amplitude;
  bool imaginary, invalid;

public:
  Load (double material, double scale, bool part, bool bad = false)
      : sigma (material), amplitude (scale), imaginary (part), invalid (bad)
  {
  }
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &p) override
  {
    if (invalid)
      {
        return std::numeric_limits<double>::quiet_NaN ();
      }
    mfem::Vector x (2);
    t.Transform (p, x);
    const double er = amplitude * electric_scale * x[1] / radius * (1 + x[0] / length);
    const double ei = amplitude * electric_scale * std::pow (x[1] / radius, 3) * (2 - x[0] / length);
    return imaginary ? -8 * amplitude * electric_scale * x[1] * x[1] / std::pow (radius, 3)
                               * (2 - x[0] / length)
                           + omega * permeability * sigma * x[1] * er
                     : -omega * permeability * sigma * x[1] * ei;
  }
};
class Evolution final : public mfem::TimeDependentOperator
{
public:
  mutable Sources::System sources;
  Sources::ElectromagneticPowerSource *power;
  explicit Evolution (int elements) : mfem::TimeDependentOperator (elements * 4 * nodes)
  {
    auto owned = std::make_unique<Sources::ElectromagneticPowerSource> ();
    power = owned.get ();
    sources.Add (std::move (owned));
    Sources::MeshView mesh;
    mesh.elements = elements;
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
    Check (power->Ready (), "Step attempted without successful EM refresh");
    rhs.SetSize (Height ());
    rhs = 0.0;
    sources.AddStage ({ GetTime (), 0, state.Read () }, rhs.ReadWrite ());
  }
};
std::array<double, 3>
ExactRates (int interval)
{
  const double scale = conductivities[interval] * std::pow (amplitudes[interval] * electric_scale, 2);
  return { 7 * pi * scale * radius * radius * length / 8, .5 * pi * scale * radius * radius / omega,
           -13 * pi * scale * radius * length / (15 * omega) };
}
std::array<double, 3>
ExactGains (double time)
{
  std::array<double, 3> result{};
  for (int k = 0; k < 3; ++k)
    {
      const double duration = std::max (0., std::min (time, edges[k + 1]) - edges[k]);
      auto rates = ExactRates (k);
      for (int c = 0; c < 3; ++c)
        {
          result[c] += duration * rates[c];
        }
    }
  return result;
}
flux::SourceProjectionSnapshot
Refresh (Evolution &evolution, flux::AxisymmetricSolver &solver, flux::SharedMeshSourceProjection &maps,
         Conductivity &sigma, int interval, bool bad_load)
{
  evolution.power->Invalidate ();
  // TransferConductivity clears old fields/sources while preserving the fixed geometry maps.
  mfem::ConstantCoefficient exterior (0);
  maps.TransferConductivity (solver, sigma, exterior);
  Check (!maps.HasSources (), "Conductivity refresh retained old projection");
  Load real (conductivities[interval], amplitudes[interval], false, bad_load);
  Load imaginary (conductivities[interval], amplitudes[interval], true);
  const double amplitude = amplitudes[interval];
  mfem::FunctionCoefficient er (
      [amplitude] (const mfem::Vector &x)
        { return amplitude * electric_scale * x[1] / radius * (1 + x[0] / length); });
  mfem::FunctionCoefficient ei (
      [amplitude] (const mfem::Vector &x)
        { return amplitude * electric_scale * std::pow (x[1] / radius, 3) * (2 - x[0] / length); });
  const auto report = solver.SolvePrescribedLoad (real, imaginary, er, ei);
  Check (report.converged, "EM refresh did not converge");
  maps.Update (solver);
  auto packet = maps.Snapshot ();
  Coupling::DeliverFluxPower (*evolution.power, packet);
  return packet;
}
void
FailedStep (Evolution &op, mfem::RK4Solver &integrator, mfem::Vector &state, double &time)
{
  Check (!op.power->Ready (), "Failed upstream refresh left source ready");
  mfem::Vector before (state);
  const double old_time = time;
  double dt = time_unit;
  Reject ([&] { integrator.Step (state, time, dt); });
  Check (time == old_time, "Failed refresh advanced time");
  for (int i = 0; i < state.Size (); ++i)
    {
      Check (state[i] == before[i], "Failed refresh advanced fluid state");
    }
}
void
Case (int substeps, int rank, std::ofstream &history, std::ofstream &refreshes)
{
  auto serial = mfem::Mesh::MakeCartesian2D (4, 8, mfem::Element::QUADRILATERAL, true, length, radius);
  mfem::ParMesh parent (MPI_COMM_WORLD, serial);
  mfem::Array<int> attributes (1);
  attributes[0] = 1;
  auto fluid = mfem::ParSubMesh::CreateFromDomain (parent, attributes);
  flux::AxisymmetricConfiguration config;
  config.order = 4;
  config.frequency = frequency;
  config.permeability = permeability;
  config.relative_tolerance = 1e-13;
  config.absolute_tolerance = 1e-13;
  config.power_integration = flux::PowerIntegration::TaggedElements;
  config.plasma_attributes = { 1 };
  flux::AxisymmetricSolver solver (parent, config);
  flux::SharedMeshSourceProjection maps (parent, fluid, { 2, 16 });
  Evolution op (fluid.GetNE ());
  mfem::RK4Solver integrator;
  integrator.Init (op);
  mfem::Vector state (op.Height ()), expected (state.Size ()), initial (state.Size ());
  for (int e = 0; e < fluid.GetNE (); ++e)
    for (int n = 0; n < nodes; ++n)
      {
        state[(e * 4 + 0) * nodes + n] = 2;
        state[(e * 4 + 1) * nodes + n] = 200;
        state[(e * 4 + 2) * nodes + n] = -4;
        state[(e * 4 + 3) * nodes + n] = 1010004;
      }
  initial = state;
  expected = state;
  double time = 0;
  Conductivity sigma (conductivities[0]);
  for (int interval = 0; interval < 3; ++interval)
    {
      sigma.value = conductivities[interval];
      if (interval > 0)
        {
          sigma.invalid = interval == 1 && rank == 0;
          Reject ([&] { Refresh (op, solver, maps, sigma, interval, interval == 2 && rank == 0); });
          Check (!maps.HasSources (), "Failed solve exposed old projection");
          Reject ([&] { solver.ElectricField (); });
          Reject ([&] { maps.Snapshot (); });
          FailedStep (op, integrator, state, time);
          sigma.invalid = false;
        }
      auto packet = Refresh (op, solver, maps, sigma, interval, false);
      Check (maps.GeometryMatches (), "Refresh altered cached map geometry");
      const auto &material = solver.ElementConductivity ();
      for (int i = 0; i < material.Size (); ++i)
        {
          Check (material[i] == sigma.value, "Mapped uniform conductivity changed");
        }
      double local_rates[3] = {}, global_rates[3] = {};
      for (const auto &cell : packet.cells)
        for (int n = 0; n < nodes; ++n)
          for (int c = 0; c < 3; ++c)
            {
              local_rates[c] += cell.physical_weights[n] * cell.values (n, c);
            }
      MPI_Allreduce (local_rates, global_rates, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      auto exact_rates = ExactRates (interval);
      for (int c = 0; c < 3; ++c)
        {
          Budget (global_rates[c], exact_rates[c]);
        }
      if (!rank)
        refreshes << substeps << ',' << interval << ',' << time << ',' << sigma.value << ','
                  << amplitudes[interval] << ',' << global_rates[0] << ',' << exact_rates[0] << ','
                  << global_rates[1] << ',' << exact_rates[1] << ',' << global_rates[2] << ','
                  << exact_rates[2] << '\n';
      const int evaluations = sigma.evaluations;
      const double request = 1.5 * time_unit / substeps;
      while (time < edges[interval + 1])
        {
          double dt = std::min (request, edges[interval + 1] - time);
          const double accepted_dt = dt;
          integrator.Step (state, time, dt);
          Check (time <= edges[interval + 1], "Timestep crossed an EM refresh boundary");
          Check (sigma.evaluations == evaluations,
                 "Frozen source reevaluated conductivity during RK stage");
          for (const auto &cell : packet.cells)
            for (int n = 0; n < nodes; ++n)
              {
                const int e = cell.fluid_element;
                expected[(e * 4 + 1) * nodes + n] += accepted_dt * cell.values (n, 1);
                expected[(e * 4 + 2) * nodes + n] += accepted_dt * cell.values (n, 2);
                expected[(e * 4 + 3) * nodes + n] += accepted_dt * cell.values (n, 0);
              }
          const auto *u = state.HostRead ();
          const auto *want = expected.HostRead ();
          for (int i = 0; i < state.Size (); ++i)
            {
              Near (u[i], want[i]);
            }
          double local[5] = {}, global[5] = {};
          for (const auto &cell : packet.cells)
            for (int n = 0; n < nodes; ++n)
              {
                const int e = cell.fluid_element, base = e * 4 * nodes + n;
                const double weight = cell.physical_weights[n];
                local[0] += weight * (u[base + 3 * nodes] - initial[base + 3 * nodes]);
                local[1] += weight * (u[base + nodes] - initial[base + nodes]);
                local[2] += weight * (u[base + 2 * nodes] - initial[base + 2 * nodes]);
                const double kinetic
                    = (u[base + nodes] * u[base + nodes] + u[base + 2 * nodes] * u[base + 2 * nodes])
                      / (2 * u[base]);
                const double expected_kinetic = (want[base + nodes] * want[base + nodes]
                                                 + want[base + 2 * nodes] * want[base + 2 * nodes])
                                                / (2 * want[base]);
                Near (u[base + 3 * nodes] - kinetic, want[base + 3 * nodes] - expected_kinetic);
                local[3] += weight * (u[base + 3 * nodes] - kinetic - 1e6);
                local[4] += weight * (kinetic - 10004);
              }
          MPI_Allreduce (local, global, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
          auto gains = ExactGains (time);
          for (int c = 0; c < 3; ++c)
            {
              Budget (global[c], gains[c]);
            }
          Budget (global[3] + global[4], gains[0]);
          if (!rank)
            history << substeps << ',' << time << ',' << global[0] << ',' << gains[0] << ',' << global[1]
                    << ',' << gains[1] << ',' << global[2] << ',' << gains[2] << ',' << global[3] << ','
                    << global[4] << '\n';
        }
      Check (time == edges[interval + 1], "Step clipping did not land on refresh time");
    }
}
}
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  mfem::Hypre::Init ();
  mfem::Device device ("cpu");
  int rank = 0;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  try
    {
      std::ofstream history, refreshes;
      if (!rank)
        {
          history.open ("refresh-timestep.csv");
          refreshes.open ("refresh-rates.csv");
          Check (bool (history) && bool (refreshes), "Cannot write refresh results");
          history << std::setprecision (17)
                  << "substeps,time,energy_gain_J,expected_energy_J,axial_gain,expected_axial,radial_"
                     "gain,expected_radial,internal_gain_J,kinetic_gain_J\n";
          refreshes << std::setprecision (17)
                    << "substeps,interval,time,sigma,amplitude,power_W,expected_power_W,axial_N,"
                       "expected_axial_N,radial_N,expected_radial_N\n";
        }
      for (int substeps : { 1, 4, 16 })
        {
          Case (substeps, rank, history, refreshes);
        }
      if (!rank)
        std::cout << "Actual EM refresh, cached material/source exchange, RK4 budgets and collective "
                     "failure recovery verified\n";
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
  return 0;
}
