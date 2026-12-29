// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "LTEGasModel.hpp"
#include "coupling/FluxSourceDelivery.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace
{
using namespace Theseus;
constexpr double pi = 3.14159265358979323846, inner_radius = .01, outer_radius = .02, length = .05;
constexpr double electric_field = 20, omega = 2 * pi * 450000, permeability = 4 * pi * 1e-7;
constexpr double final_time = 1. / 32,
                 volume = pi * (outer_radius * outer_radius - inner_radius * inner_radius) * length;
constexpr int nodes = 9;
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
         "LTE feedback source changed mass, momentum or a zero-force expectation");
}
void
Budget (double actual, double expected)
{
  Check (std::isfinite (actual) && std::abs (actual - expected) <= 1e-8 * std::abs (expected),
         "LTE feedback differs from independent finite-refresh expectation");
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
  Check (rejected, "Invalid LTE feedback refresh exposed usable stale data");
}
auto
BuildTable (LTETable::Data &data)
{
  LTETable::uniform_grid (3, .5, 2, data.rho_grid);
  LTETable::uniform_grid (5, 100, 300, data.T_grid);
  LTETable::uniform_grid (5, 200, 600, data.e_grid);
  LTETable::LTETables table;
  table.L.nx = 3;
  table.L.ny = 5;
  data.lte_table.SetSize (table.L.num_properties * 15);
  data.lte_table = 0.0;
  data.inv_table.SetSize (15);
  for (int j = 0; j < 5; ++j)
    for (int i = 0; i < 3; ++i)
      {
        const double temperature = data.T_grid[j], density = data.rho_grid[i];
        const auto set = [&] (int property, double value)
          { data.lte_table[table.L.property_index (property, i, j)] = value; };
        set (table.L.P_idx, density * temperature);
        set (table.L.e_idx, 2 * temperature);
        set (table.L.cv_idx, 2);
        set (table.L.sigma_idx, .1 * temperature - 10);
        data.inv_table[j * 3 + i] = data.e_grid[j] / 2;
      }
  table.tables = { data.lte_table.HostRead (), data.inv_table.HostRead (), data.rho_grid.HostRead (),
                   data.T_grid.HostRead (), data.e_grid.HostRead () };
  return table;
}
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
    Check (power->Ready (), "LTE step attempted without a successful current refresh");
    rhs.SetSize (Height ());
    rhs = 0.0;
    sources.AddStage ({ GetTime (), 0, state.Read () }, rhs.ReadWrite ());
  }
};
class FluidConductivity final : public mfem::Coefficient
{
  const mfem::Vector &state;
  const LTEGas &gas;
  mfem::IntegrationRules lobatto{ 0, mfem::Quadrature1D::GaussLobatto };
  static double
  Basis (double x, double node)
  {
    return node == 0 ? 2 * (x - .5) * (x - 1) : node == .5 ? 4 * x * (1 - x) : 2 * x * (x - .5);
  }

public:
  int evaluations = 0;
  FluidConductivity (const mfem::Vector &u, const LTEGas &properties) : state (u), gas (properties) {}
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &point) override
  {
    ++evaluations;
    // Reconstruct the actual conservative state from its tensor-GLL nodal values.
    // The cached map supplies fluid reference coordinates and local cell identity.
    std::array<double, 4> u{};
    const auto &rule = lobatto.Get (mfem::Geometry::SQUARE, 3);
    const auto *values = state.HostRead ();
    for (int n = 0; n < nodes; ++n)
      {
        const auto &node = rule.IntPoint (n);
        const double shape = Basis (point.x, node.x) * Basis (point.y, node.y);
        for (int c = 0; c < 4; ++c)
          {
            u[c] += shape * values[(t.ElementNo * 4 + c) * nodes + n];
          }
      }
    GasPropertyRequest request;
    request.electrical_conductivity = true;
    return gas.EvaluateProperties (PointStateView{ u.data () }, request).electrical_conductivity;
  }
};
class Load final : public mfem::Coefficient
{
  double sigma;
  bool imaginary;

public:
  Load (double material, bool part) : sigma (material), imaginary (part) {}
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &p) override
  {
    mfem::Vector x (2);
    t.Transform (p, x);
    return imaginary ? omega * permeability * x[1] * sigma * electric_field : electric_field / x[1];
  }
};
double
DiscreteTemperature (int refresh, double h)
{
  return 100 + 50 * std::pow (1 + 10 * h, refresh);
}
flux::SourceProjectionSnapshot
Refresh (Evolution &op, flux::AxisymmetricSolver &solver, flux::SharedMeshSourceProjection &maps,
         FluidConductivity &sigma, double expected_sigma)
{
  op.power->Invalidate ();
  mfem::ConstantCoefficient outside (0);
  maps.TransferConductivity (solver, sigma, outside);
  Check (!maps.HasSources (), "LTE material refresh kept old projected sources");
  const auto &material = solver.ElementConductivity ();
  for (int i = 0; i < material.Size (); ++i)
    {
      Budget (material[i], expected_sigma);
    }
  Load real (expected_sigma, false), imaginary (expected_sigma, true);
  mfem::ConstantCoefficient er (electric_field), ei (0);
  Check (solver.SolvePrescribedLoad (real, imaginary, er, ei).converged, "LTE EM solve failed");
  maps.Update (solver);
  auto packet = maps.Snapshot ();
  Coupling::DeliverFluxPower (*op.power, packet);
  return packet;
}
double
Case (int refreshes, int rank, std::ofstream &history, std::ofstream &summary)
{
  auto serial = mfem::Mesh::MakeCartesian2D (4, 4, mfem::Element::QUADRILATERAL, true, length,
                                             outer_radius - inner_radius);
  for (int v = 0; v < serial.GetNV (); ++v)
    {
      serial.GetVertex (v)[1] += inner_radius;
    }
  mfem::ParMesh parent (MPI_COMM_WORLD, serial);
  mfem::Array<int> attributes (1);
  attributes[0] = 1;
  auto fluid = mfem::ParSubMesh::CreateFromDomain (parent, attributes);
  flux::AxisymmetricConfiguration config;
  config.order = 3;
  config.frequency = omega / (2 * pi);
  config.permeability = permeability;
  config.relative_tolerance = 1e-13;
  config.absolute_tolerance = 1e-13;
  config.power_integration = flux::PowerIntegration::TaggedElements;
  config.plasma_attributes = { 1 };
  flux::AxisymmetricSolver solver (parent, config);
  flux::SharedMeshSourceProjection maps (parent, fluid, { 2, 16 });
  LTETable::Data data;
  const auto table = BuildTable (data);
  LTEGas gas (PhysicsConstants (1.5, .72, 1, .02), StateLayout (2, 1), table);
  Evolution op (fluid.GetNE ());
  mfem::Vector state (op.Height ());
  for (int e = 0; e < fluid.GetNE (); ++e)
    for (int n = 0; n < nodes; ++n)
      {
        state[(e * 4 + 0) * nodes + n] = 1;
        state[(e * 4 + 1) * nodes + n] = 3;
        state[(e * 4 + 2) * nodes + n] = -1;
        state[(e * 4 + 3) * nodes + n] = 305;
      }
  FluidConductivity conductivity (state, gas);
  mfem::RK4Solver integrator;
  integrator.Init (op);
  const double h = final_time / refreshes;
  double time = 0, final_temperature = 150;
  for (int refresh = 0; refresh < refreshes; ++refresh)
    {
      const double start_temperature = DiscreteTemperature (refresh, h);
      const double expected_sigma = .1 * start_temperature - 10;
      if (refresh == 1)
        {
          mfem::Vector saved (state);
          if (rank == 0 && fluid.GetNE () > 0)
            {
              state[0] = 0;
            }
          Reject ([&] { Refresh (op, solver, maps, conductivity, expected_sigma); });
          Reject ([&] { solver.ElectricField (); });
          Reject ([&] { maps.Snapshot (); });
          Check (!op.power->Ready (), "Invalid LTE state left source ready");
          state = saved;
          const double before_time = time;
          double dt = h / 4;
          Reject ([&] { integrator.Step (state, time, dt); });
          Check (time == before_time, "Invalid LTE refresh advanced time");
          for (int i = 0; i < state.Size (); ++i)
            {
              Check (state[i] == saved[i], "Invalid LTE refresh advanced state");
            }
        }
      auto packet = Refresh (op, solver, maps, conductivity, expected_sigma);
      Check (maps.GeometryMatches (), "LTE refresh lost cached geometry");
      double local_power = 0, actual_power = 0;
      for (const auto &cell : packet.cells)
        for (int n = 0; n < nodes; ++n)
          {
            local_power += cell.physical_weights[n] * cell.values (n, 0);
            Near (cell.values (n, 1), 0);
            Near (cell.values (n, 2), 0);
          }
      MPI_Allreduce (&local_power, &actual_power, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      const double expected_power = .5 * expected_sigma * electric_field * electric_field * volume;
      Budget (actual_power, expected_power);
      const int evaluations = conductivity.evaluations;
      for (int step = 1; step <= 4; ++step)
        {
          double dt = h / 4;
          integrator.Step (state, time, dt);
          Check (conductivity.evaluations == evaluations,
                 "LTE was reevaluated while source should be frozen");
          const double expected_temperature = start_temperature + (step * h / 4) * 100 * expected_sigma;
          const auto *u = state.HostRead ();
          double local[3] = {}, global[3] = {};
          for (const auto &cell : packet.cells)
            for (int n = 0; n < nodes; ++n)
              {
                const int e = cell.fluid_element;
                std::array<double, 4> point{};
                for (int c = 0; c < 4; ++c)
                  {
                    point[c] = u[(e * 4 + c) * nodes + n];
                  }
                Near (point[0], 1);
                Near (point[1], 3);
                Near (point[2], -1);
                GasPropertyRequest request;
                request.temperature = true;
                request.electrical_conductivity = true;
                const auto properties
                    = gas.EvaluateProperties (PointStateView{ point.data () }, request);
                Budget (properties.temperature, expected_temperature);
                Budget (properties.electrical_conductivity, .1 * expected_temperature - 10);
                const double w = cell.physical_weights[n];
                local[0] += w * properties.temperature;
                local[1] += w * properties.electrical_conductivity;
                local[2] += w * (point[3] - 305);
              }
          MPI_Allreduce (local, global, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
          const double temperature = global[0] / volume, instantaneous_sigma = global[1] / volume;
          Budget (temperature, expected_temperature);
          Budget (global[2], 2 * volume * (expected_temperature - 150));
          const double continuous_temperature = 100 + 50 * std::exp (10 * time);
          if (!rank)
            history << refreshes << ',' << time << ',' << temperature << ',' << expected_temperature
                    << ',' << continuous_temperature << ',' << instantaneous_sigma << ','
                    << .1 * expected_temperature - 10 << ',' << expected_sigma << ',' << actual_power
                    << ',' << expected_power << ',' << global[2] << ','
                    << 2 * volume * (expected_temperature - 150) << '\n';
          final_temperature = temperature;
        }
      Check (time == (refresh + 1) * h, "LTE timestep missed refresh boundary");
    }
  const double expected = DiscreteTemperature (refreshes, h),
               continuous = 100 + 50 * std::exp (10 * final_time);
  Budget (final_temperature, expected);
  const double error = std::abs (final_temperature - continuous);
  Budget (error, std::abs (expected - continuous));
  if (!rank)
    summary << refreshes << ',' << h << ',' << final_temperature << ',' << expected << ',' << continuous
            << ',' << error << '\n';
  return error;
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
      std::ofstream history, summary;
      if (!rank)
        {
          history.open ("lte-feedback.csv");
          summary.open ("lte-feedback-convergence.csv");
          Check (bool (history) && bool (summary), "Cannot write LTE feedback results");
          history << std::setprecision (17)
                  << "refreshes,time,temperature,expected_discrete_temperature,continuous_temperature,"
                     "sigma,expected_sigma,frozen_sigma,power_W,expected_power_W,energy_gain_J,expected_"
                     "energy_gain_J\n";
          summary << std::setprecision (17)
                  << "refreshes,interval,temperature,expected_discrete_temperature,continuous_"
                     "temperature,error_K\n";
        }
      double previous_error = 0;
      for (int refreshes : { 4, 8, 16 })
        {
          const double error = Case (refreshes, rank, history, summary);
          if (previous_error > 0)
            {
              const double order = std::log (previous_error / error) / std::log (2.);
              Check (order >= .9 && order <= 1.1,
                     "Frozen-conductivity feedback did not converge at first order");
            }
          previous_error = error;
        }
      if (!rank)
        std::cout << "Evolving LTE state -> conductivity -> real EM -> fluid feedback verified\n";
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
  return 0;
}
