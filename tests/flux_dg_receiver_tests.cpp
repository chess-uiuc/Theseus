// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "EulerOperator.hpp"
#include "LTEGasModel.hpp"
#include "LaxFriedrichsFlux.hpp"
#include "coupling/FluxExchange.hpp"
#include "coupling/SharedFluidMesh.hpp"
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
constexpr double pi = 3.14159265358979323846, inner_radius = .01, outer_radius = .02, length = .05;
constexpr double electric_field = 20, omega = 2 * pi * 450000, permeability = 4 * pi * 1e-7;
constexpr double final_time = 1. / 1024,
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
int closed_budget_failures = 0;
void
RecordClosedBudget (double actual, double expected, const char *quantity)
{
  Check (std::isfinite (actual), "Nonfinite closed DG budget");
  if (std::abs (actual - expected) > 1e-8 * std::abs (expected))
    {
      if (closed_budget_failures < 3)
        {
          std::cerr << std::setprecision (17) << quantity << ": actual=" << actual
                    << " expected=" << expected
                    << " relative error=" << std::abs ((actual - expected) / expected)
                    << " limit=1e-8\n";
        }
      ++closed_budget_failures;
    }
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
        set (table.L.cp_idx, 3);
        set (table.L.R_eq_idx, 1);
        set (table.L.gamma_eq_idx, 1.5);
        set (table.L.c_idx, std::sqrt (1.5 * temperature));
        set (table.L.sigma_idx, .1 * temperature - 10);
        data.inv_table[j * 3 + i] = data.e_grid[j] / 2;
      }
  table.tables = { data.lte_table.HostRead (), data.inv_table.HostRead (), data.rho_grid.HostRead (),
                   data.T_grid.HostRead (), data.e_grid.HostRead () };
  return table;
}
struct Physics
{
  using GasModel = LTEGas;
  using InviscidFlux = LaxFriedrichsFlux::InviscidFlux;
};
class FluidConductivity final : public mfem::Coefficient
{
  mfem::ParGridFunction &state;
  const LTEGas &gas;

public:
  int evaluations = 0;
  FluidConductivity (mfem::ParGridFunction &u, const LTEGas &properties) : state (u), gas (properties) {}
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &p) override
  {
    ++evaluations;
    mfem::Vector u;
    state.GetVectorValue (t, p, u);
    GasPropertyRequest request;
    request.electrical_conductivity = true;
    return gas.EvaluateProperties (PointStateView{ u.HostRead () }, request).electrical_conductivity;
  }
};
std::array<double, 2>
Fields (const mfem::Vector &x, bool spatial)
{
  if (!spatial)
    {
      return { electric_field, 0 };
    }
  return { electric_field * x[1] / outer_radius * (1 + x[0] / length),
           electric_field * std::pow (x[1] / outer_radius, 3) * (2 - x[0] / length) };
}
class Load final : public mfem::Coefficient
{
  const flux::AxisymmetricSolver &solver;
  bool imaginary, spatial;

public:
  Load (const flux::AxisymmetricSolver &em, bool part, bool varying)
      : solver (em), imaginary (part), spatial (varying)
  {
  }
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &p) override
  {
    mfem::Vector x (2);
    t.Transform (p, x);
    const auto field = Fields (x, spatial);
    const double sigma = solver.ElementConductivity ().GetValue (t, p);
    if (!spatial)
      {
        return imaginary ? omega * permeability * x[1] * sigma * field[0] : field[0] / x[1];
      }
    return imaginary
               ? -8 * electric_field * x[1] * x[1] / std::pow (outer_radius, 3) * (2 - x[0] / length)
                     + omega * permeability * x[1] * sigma * field[0]
               : -omega * permeability * x[1] * sigma * field[1];
  }
};
flux::SourceProjectionSnapshot
Refresh (Coupling::FluxExchange &exchange, double time, FluidConductivity &sigma, bool spatial,
         double expected_sigma)
{
  const auto &solver = exchange.Solver ();
  mfem::ConstantCoefficient outside (0);
  Load real (solver, false, spatial), imaginary (solver, true, spatial);
  mfem::FunctionCoefficient er ([spatial] (const mfem::Vector &x) { return Fields (x, spatial)[0]; });
  mfem::FunctionCoefficient ei ([spatial] (const mfem::Vector &x) { return Fields (x, spatial)[1]; });
  const auto report = exchange.RefreshPrescribedLoad (time, sigma, outside, real, imaginary, er, ei);
  Check (report.converged && exchange.Ready (), "DG receiver EM exchange did not publish sources");
  if (!spatial)
    {
      const auto &material = solver.ElementConductivity ();
      for (int e = 0; e < solver.Mesh ().GetNE (); ++e)
        {
          mfem::Array<int> dofs;
          material.ParFESpace ()->GetElementDofs (e, dofs);
          const double expected = solver.Mesh ().GetAttribute (e) == 1 ? expected_sigma : 0.;
          for (int dof : dofs)
            {
              Budget (material[dof], expected);
            }
        }
    }
  const auto &field = solver.ElectricField ();
  for (int e = 0; e < solver.Mesh ().GetNE (); ++e)
    {
      auto *t = field.ParFESpace ()->GetElementTransformation (e);
      const auto &p = mfem::Geometries.GetCenter (solver.Mesh ().GetElementBaseGeometry (e));
      mfem::Vector x (2);
      t->Transform (p, x);
      const auto exact = Fields (x, spatial);
      Budget (field.real ().GetValue (*t, p), exact[0]);
      Check (std::abs (field.imag ().GetValue (*t, p) - exact[1]) <= 1e-10 + 1e-8 * std::abs (exact[1]),
             "DG receiver manufactured imaginary field differs from expectation");
    }
  return exchange.Snapshot ();
}
std::array<double, 3>
DonorRates (const flux::AxisymmetricSolver &solver, int elements)
{
  std::vector<int> ids (elements);
  for (int e = 0; e < elements; ++e)
    {
      ids[e] = e;
    }
  const auto integrals = solver.IntegrateVolumeSources (ids, 18);
  double local[3] = {}, global[3] = {};
  for (const auto &cell : integrals)
    {
      local[0] += cell.heating_power;
      local[1] += cell.axial_force;
      local[2] += cell.radial_force;
    }
  MPI_Allreduce (local, global, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return { global[0], global[1], global[2] };
}
double
SourceDifference (EulerOperator<Physics> &op, Sources::ElectromagneticPowerSource &source,
                  const flux::SourceProjectionSnapshot &packet, const mfem::Vector &u,
                  mfem::ParFiniteElementSpace &space, const std::array<double, 3> &donor, bool spatial,
                  std::array<double, 3> &increments)
{
  mfem::Vector forced (u.Size ()), unforced (u.Size ());
  op.Mult (u, forced);
  mfem::Vector zero (source.Elements () * 3 * source.Dofs ());
  zero = 0.0;
  source.Update (zero);
  op.Mult (u, unforced);
  Coupling::DeliverFluxPower (source, packet);
  const double local_norm = unforced.Normlinf ();
  double global_norm = 0;
  MPI_Allreduce (&local_norm, &global_norm, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  forced -= unforced;
  mfem::ParGridFunction difference (&space);
  difference.SetFromTrueDofs (forced);
  const auto &cache = op.GetOperatorCacheReference ();
  const auto &rule = *cache.ir_vol;
  double local[3] = {}, global[3] = {};
  for (const auto &cell : packet.cells)
    for (int n = 0; n < nodes; ++n)
      {
        auto *t = space.GetElementTransformation (cell.fluid_element);
        mfem::Vector value;
        difference.GetVectorValue (*t, rule.IntPoint (n), value);
        Near (value[0], 0);
        const int components[] = { 3, 1, 2 };
        for (int c = 0; c < 3; ++c)
          {
            const double expected = cell.values (n, c);
            Check (std::abs (value[components[c]] - expected) <= 1e-10 + 1e-8 * std::abs (expected),
                   "Actual DG source increment differs from delivered nodal rate");
            local[c] += cell.physical_weights[n] * value[components[c]];
          }
      }
  MPI_Allreduce (local, global, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  for (int c = 0; c < 3; ++c)
    {
      if (c == 0 || spatial)
        {
          Budget (global[c], donor[c]);
        }
      else
        {
          Near (global[c], 0);
        }
    }
  increments = { global[0], global[1], global[2] };
  return global_norm;
}
void
DiagnoseGeometry (EulerOperator<Physics> &op, Sources::ElectromagneticPowerSource &source,
                  const flux::SourceProjectionSnapshot &packet, const mfem::Vector &u,
                  mfem::ParFiniteElementSpace &space, int rank)
{
  mfem::Vector zero (source.Elements () * 3 * source.Dofs ());
  zero = 0.0;
  source.Update (zero);
  mfem::Vector rhs (u.Size ());
  op.Mult (u, rhs);
  Coupling::DeliverFluxPower (source, packet);
  mfem::ParGridFunction state (&space), rate (&space);
  state.SetFromTrueDofs (u);
  rate.SetFromTrueDofs (rhs);
  const auto &cache = op.GetOperatorCacheReference ();
  const auto &rule = *cache.ir_vol;
  double local[4] = {}, global[4] = {};
  for (const auto &cell : packet.cells)
    {
      const int element = cell.fluid_element;
      auto *t = space.GetElementTransformation (element);
      std::array<std::array<double, 4>, nodes> values{};
      for (int n = 0; n < nodes; ++n)
        {
          mfem::Vector value;
          state.GetVectorValue (*t, rule.IntPoint (n), value);
          for (int c = 0; c < 4; ++c)
            {
              values[n][c] = value[c];
            }
          rate.GetVectorValue (*t, rule.IntPoint (n), value);
          local[0] += cell.physical_weights[n] * value[0];
          local[1] += cell.physical_weights[n] * value[3];
        }
      for (int n = 0; n < nodes; ++n)
        {
          const int i = n % 3, j = n / 3;
          const double radius_n = cache.elRadius[element * nodes + n];
          double geometric[4] = {};
          for (int direction = 0; direction < 2; ++direction)
            for (int m = 0; m < 3; ++m)
              {
                const int index = direction == 0 ? i : j;
                if (m == index)
                  {
                    continue;
                  }
                const int other = direction == 0 ? 3 * j + m : 3 * m + i;
                const int lower = std::min (n, other), upper = std::max (n, other);
                const auto *metric = cache.elMetric.HostRead () + element * nodes * 4;
                double flux[4] = {};
                cache.iflux.ComputeVolumeFlux (cache.gas, values[lower].data (), values[upper].data (),
                                               metric + lower * 4 + direction * 2,
                                               metric + upper * 4 + direction * 2, flux);
                const double radius_other = cache.elRadius[element * nodes + other];
                const double coefficient = cache.Dhat2[m + 3 * index] * (radius_other - radius_n)
                                           / (2 * radius_n * cache.elJac[element * nodes + n]);
                for (int c = 0; c < 4; ++c)
                  {
                    geometric[c] -= coefficient * flux[c];
                  }
              }
          const double radial_velocity = values[n][2] / values[n][0];
          const double pressure = cache.gas.pressure (PointStateView{ values[n].data () });
          const double old_mass = -values[n][2] / radius_n;
          const double old_energy = -(values[n][3] + pressure) * radial_velocity / radius_n;
          local[2] += cell.physical_weights[n] * (geometric[0] - old_mass);
          local[3] += cell.physical_weights[n] * (geometric[3] - old_energy);
        }
    }
  MPI_Allreduce (local, global, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if (!rank)
    {
      std::ofstream out ("dg-geometry-diagnostic.csv");
      out << std::setprecision (17)
          << "unforced_mass_rate,unforced_energy_rate,discrete_mass_source_difference,discrete_energy_"
             "source_difference\n"
          << global[0] << ',' << global[1] << ',' << global[2] << ',' << global[3] << '\n';
    }
}
void
Case (bool spatial, int refreshes, int rank, std::ofstream &history, bool exterior_parent,
      bool empty_partition)
{
  const int axial_cells = exterior_parent ? 8 : 4;
  const double parent_length = exterior_parent ? 2 * length : length;
  auto serial = mfem::Mesh::MakeCartesian2D (axial_cells, 4, mfem::Element::QUADRILATERAL, true,
                                             parent_length, outer_radius - inner_radius);
  for (int v = 0; v < serial.GetNV (); ++v)
    {
      serial.GetVertex (v)[1] += inner_radius;
    }
  int ranks = 1;
  MPI_Comm_size (MPI_COMM_WORLD, &ranks);
  mfem::Array<int> partition (serial.GetNE ());
  for (int e = 0; e < serial.GetNE (); ++e)
    {
      mfem::Vector center (2);
      serial.GetElementTransformation (e)->Transform (
          mfem::Geometries.GetCenter (mfem::Geometry::SQUARE), center);
      serial.GetElement (e)->SetAttribute (center[0] < length ? 1 : 2);
      partition[e] = ranks == 1
                         ? 0
                         : int (empty_partition ? center[0] >= length
                                                : center[1] >= .5 * (inner_radius + outer_radius));
    }
  serial.SetAttributes ();
  auto parent_mesh = std::make_shared<mfem::ParMesh> (MPI_COMM_WORLD, serial, partition.GetData ());
  parent_mesh->bdr_attribute_sets.SetAttributeSet ("closed-wall", parent_mesh->bdr_attributes);
  auto shared = Coupling::SharedFluidMesh::Create (parent_mesh, { 1 }, "closed-wall");
  auto &parent = shared->Parent ();
  auto &fluid = shared->Fluid ();
  auto mesh = shared->FluidMesh ();
  if (empty_partition && ranks > 1)
    {
      Check (fluid.GetNE () == (rank == 0 ? 16 : 0), "Empty-fluid partition has wrong ownership");
    }
  mfem::DG_FECollection collection (2, 2, mfem::BasisType::GaussLobatto);
  auto space = std::make_shared<mfem::ParFiniteElementSpace> (mesh.get (), &collection, 4,
                                                              mfem::Ordering::byNODES);
  space->ExchangeFaceNbrData ();
  auto table_data = std::make_unique<LTETable::Data> ();
  const auto table = BuildTable (*table_data);
  auto gas = std::make_shared<LTEGas> (PhysicsConstants (1.5, .72, 1, .02),
                                       StateLayout (2, space->GetNDofs ()), table);
  EulerOperator<Physics> op (space, nullptr, mesh, nullptr, nullptr, nullptr, gas, "LTE", "LFR", 0.);
  op.GetOperatorCacheReference ().lteTableData = std::move (table_data);
  mfem::Array<int> walls (mesh->bdr_attributes.Max ());
  walls = 1;
  op.AddBdrFaceMarker (walls);
  mfem::Array<BCDescriptor> conditions (1);
  conditions[0].type = int (BCType::SlipWall);
  conditions[0].data_kind = int (BCDataKind::None);
  mfem::Vector empty;
  op.SetBCDescriptorData (conditions, empty, empty, { "closed-wall" });
  auto sources = std::make_unique<Sources::System> ();
  auto owned = std::make_unique<Sources::ElectromagneticPowerSource> ();
  auto *source = owned.get ();
  sources->Add (std::move (owned));
  op.SetSources (std::move (sources));
  op.Finalize ();
  Check (op.GetOperatorCacheReference ().axisymmetric, "DG receiver omitted axisymmetric terms");
  mfem::ParGridFunction state (space.get ());
  mfem::VectorFunctionCoefficient initial (4,
                                           [] (const mfem::Vector &, mfem::Vector &u)
                                             {
                                               u[0] = 1;
                                               u[1] = 0;
                                               u[2] = 0;
                                               u[3] = 300;
                                             });
  state.ProjectCoefficient (initial);
  mfem::Vector u;
  state.GetTrueDofs (u);
  Check (u.Size () == fluid.GetNE () * nodes * 4, "DG state layout differs from local mesh");
  const auto stability = op.EstimateStability (u);
  Check (std::isfinite (stability.TotalRate ())
             && (fluid.GetNE () ? stability.TotalRate () > 0 : stability.TotalRate () == 0),
         "Empty-fluid stability estimate is not neutral");
  IntegralMeasures diagnostics;
  op.ComputeIntegralMeasures (u, diagnostics);
  Budget (diagnostics.mass, volume);
  Budget (diagnostics.en, 300 * volume);
  std::ofstream layout ("dg-rank-layout-" + std::to_string (rank) + ".csv");
  Check (bool (layout), "Cannot write DG rank layout");
  layout << std::setprecision (17)
         << "elements,state_entries,stability_rate,global_mass_kg,expected_mass_kg\n"
         << fluid.GetNE () << ',' << u.Size () << ',' << stability.TotalRate () << ','
         << diagnostics.mass << ',' << volume << '\n';
  FluidConductivity sigma (state, *gas);
  flux::AxisymmetricConfiguration config;
  config.order = 3;
  config.frequency = omega / (2 * pi);
  config.permeability = permeability;
  config.relative_tolerance = 1e-13;
  config.absolute_tolerance = 1e-13;
  config.power_integration = flux::PowerIntegration::TaggedElements;
  config.plasma_attributes = { 1 };
  const double h = final_time / refreshes, timestep = 1. / 65536;
  Coupling::FluxExchange exchange (parent, fluid, config, { 2, 16 }, *source, 0, h);
  const auto &solver = exchange.Solver ();
  mfem::RK4Solver integrator;
  integrator.Init (op);
  double time = 0, expected_gain = 0, max_speed = 0, transport = 0;
  flux::SourceProjectionSnapshot final_packet;
  const auto &cache = op.GetOperatorCacheReference ();
  Check (cache.p == 2 && cache.ndof_scalar_el == nodes && cache.num_elements == fluid.GetNE (),
         "DG cache lost element metadata on an empty-fluid rank");
  OutputCacheContents (cache);
  const auto &rule = *cache.ir_vol;
  for (int refresh = 0; refresh < refreshes; ++refresh)
    {
      state.SetFromTrueDofs (u);
      const double temperature = 100 + 50 * std::pow (1 + 10 * h, refresh);
      const double expected_sigma = .1 * temperature - 10;
      if (refresh == 1)
        {
          mfem::Vector saved (u);
          mfem::Array<int> dofs;
          if (rank == 0 && fluid.GetNE () > 0)
            {
              space->GetElementVDofs (0, dofs);
              u[dofs[0]] = 0;
            }
          state.SetFromTrueDofs (u);
          Reject ([&] { Refresh (exchange, time, sigma, spatial, expected_sigma); });
          Reject ([&] { solver.ElectricField (); });
          Reject ([&] { exchange.Snapshot (); });
          u = saved;
          state.SetFromTrueDofs (u);
          Check (!source->Ready (), "DG failure retained ready source");
          double dt = timestep;
          const double before = time;
          Reject ([&] { integrator.Step (u, time, dt); });
          Check (time == before, "Failed DG refresh advanced time");
          for (int i = 0; i < u.Size (); ++i)
            {
              Check (u[i] == saved[i], "Failed DG refresh advanced state");
            }
        }
      auto packet = Refresh (exchange, time, sigma, spatial, expected_sigma);
      Check (exchange.RefreshCount () == static_cast<std::uint64_t> (refresh + 1),
             "DG exchange clock advanced on a failed refresh");
      Check (exchange.NextRefreshTime () == (refresh + 1) * h,
             "DG exchange scheduled an incorrect refresh time");
      final_packet = packet;
      const auto donor = DonorRates (solver, parent.GetNE ());
      for (const auto &cell : packet.cells)
        for (int n = 0; n < nodes; ++n)
          {
            const int e = cell.fluid_element;
            auto *t = space->GetElementTransformation (e);
            mfem::Vector x (2);
            t->Transform (rule.IntPoint (n), x);
            const double physical = 2 * pi * x[1] * cache.elQuadratureWeights[e * nodes + n];
            Budget (cell.physical_weights[n], physical);
          }
      op.SetStepSize (timestep);
      std::array<double, 3> increments{};
      transport = SourceDifference (op, *source, packet, u, *space, donor, spatial, increments);
      if (spatial && refresh > 0)
        {
          Check (transport > 1e-8, "Nonuniform DG transport did not act");
        }
      const int evaluations = sigma.evaluations;
      while (time < (refresh + 1) * h)
        {
          double dt = exchange.LimitStep (time, timestep);
          const double accepted = dt;
          op.SetStepSize (dt);
          integrator.Step (u, time, dt);
          Check (sigma.evaluations == evaluations, "DG RK stages reevaluated LTE conductivity");
          Check (time <= (refresh + 1) * h, "DG timestep crossed refresh boundary");
          expected_gain += accepted * donor[0];
          state.SetFromTrueDofs (u);
          double local[6] = {}, global[6] = {};
          const double exact_temperature = temperature + 100 * expected_sigma * (time - refresh * h);
          for (const auto &cell : packet.cells)
            for (int n = 0; n < nodes; ++n)
              {
                auto *t = space->GetElementTransformation (cell.fluid_element);
                mfem::Vector value;
                state.GetVectorValue (*t, rule.IntPoint (n), value);
                GasPropertyRequest request;
                request.temperature = true;
                const auto properties
                    = gas->EvaluateProperties (PointStateView{ value.HostRead () }, request);
                const double rho = value[0],
                             kinetic = (value[1] * value[1] + value[2] * value[2]) / (2 * rho);
                const double speed
                    = std::sqrt ((value[1] * value[1] + value[2] * value[2]) / (rho * rho));
                if (!spatial)
                  {
                    Near (rho, 1);
                    Near (value[1], 0);
                    Near (value[2], 0);
                    Budget (properties.temperature, exact_temperature);
                  }
                const double w = cell.physical_weights[n];
                local[0] += w * rho;
                local[1] += w * (value[3] - 300);
                local[2] += w * properties.temperature;
                local[3] += w * kinetic;
                local[4] += w * (value[3] - kinetic - 300);
                local[5] = std::max (local[5], speed);
              }
          MPI_Allreduce (local, global, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
          MPI_Allreduce (local + 5, global + 5, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
          RecordClosedBudget (global[0], volume, "Closed DG mass");
          RecordClosedBudget (global[1], expected_gain, "DG energy gain versus delivered EM power");
          RecordClosedBudget (global[3] + global[4], expected_gain, "DG internal plus kinetic gain");
          if (!spatial)
            {
              Budget (global[1], 2 * volume * (exact_temperature - 150));
            }
          max_speed = std::max (max_speed, global[5]);
          if (!rank)
            history << (spatial ? "nonuniform" : "uniform") << ',' << refreshes << ',' << time << ','
                    << global[1] << ',' << expected_gain << ',' << global[0] << ',' << volume << ','
                    << global[2] / volume << ','
                    << (spatial ? std::numeric_limits<double>::quiet_NaN () : exact_temperature) << ','
                    << global[3] << ',' << global[4] << ',' << global[5] << ',' << transport << ','
                    << donor[0] << ',' << donor[1] << ',' << donor[2] << ',' << increments[0] << ','
                    << increments[1] << ',' << increments[2] << '\n';
        }
      Check (time == (refresh + 1) * h, "DG receiver missed refresh time");
    }
  if (spatial)
    {
      Check (max_speed > 1e-8, "Nonuniform coupled DG solution never moved");
      DiagnoseGeometry (op, *source, final_packet, u, *space, rank);
      std::ofstream field ("dg-receiver-field-" + std::to_string (rank) + ".csv");
      Check (bool (field), "Cannot write DG receiver field");
      field << std::setprecision (17) << "z,r,temperature,uz,ur\n";
      for (int e = 0; e < fluid.GetNE (); ++e)
        {
          auto *transformation = space->GetElementTransformation (e);
          const auto &point = mfem::Geometries.GetCenter (mfem::Geometry::SQUARE);
          mfem::Vector position (2), value;
          transformation->Transform (point, position);
          state.GetVectorValue (*transformation, point, value);
          GasPropertyRequest request;
          request.temperature = true;
          const auto properties = gas->EvaluateProperties (PointStateView{ value.HostRead () }, request);
          field << position[0] << ',' << position[1] << ',' << properties.temperature << ','
                << value[1] / value[0] << ',' << value[2] / value[0] << '\n';
        }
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
      std::ofstream history;
      if (!rank)
        {
          history.open ("dg-receiver.csv");
          Check (bool (history), "Cannot write DG receiver results");
          history << std::setprecision (17)
                  << "case,refreshes,time,energy_gain_J,expected_energy_J,mass_kg,expected_mass_kg,mean_"
                     "temperature,expected_temperature,kinetic_gain_J,internal_gain_J,max_speed,"
                     "unforced_rhs_norm,power_W,donor_fz_N,donor_fr_N,dg_power_W,dg_fz_N,dg_fr_N\n";
        }
      for (int refreshes : { 4, 8, 16 })
        {
          Case (false, refreshes, rank, history, argc > 1,
                argc > 1 && std::string (argv[1]) == "--empty-fluid-rank");
        }
      Case (true, 4, rank, history, argc > 1, argc > 1 && std::string (argv[1]) == "--empty-fluid-rank");
      history.flush ();
      Check (closed_budget_failures == 0,
             "Closed DG budgets fail: fluid energy/mass do not conserve delivered EM input");
      if (!rank)
        std::cout << "Actual axisymmetric DG receiver, LTE/Flux exchange, source forces and closed "
                     "energy budgets verified\n";
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
  return 0;
}
