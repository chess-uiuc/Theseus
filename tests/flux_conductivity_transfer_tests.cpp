// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "LTEGasModel.hpp"
#include "flux/SharedMeshSourceProjection.hpp"
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>

namespace
{
using namespace Theseus;
constexpr double pi = 3.14159265358979323846;
void
Check (bool pass, const char *message)
{
  if (!pass)
    {
      throw std::runtime_error (message);
    }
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
  Check (rejected, "Invalid conductivity transfer was accepted");
}
double
Temperature (double z, double r, int attribute, int update)
{
  return 120 + 20 * z + 30 * r + (attribute == 2 ? 40 : 0) + (update ? 30 : 0);
}
double
Sigma (double z, double r, int attribute, int update)
{
  return attribute == 3 ? .25 : update == 2 ? 0 : .1 * Temperature (z, r, attribute, update) - 10;
}
template <bool Helmholtz>
auto
BuildTable (LTETable::Data &data)
{
  LTETable::uniform_grid (3, .5, 2, data.rho_grid);
  LTETable::uniform_grid (5, 100, 300, data.T_grid);
  LTETable::uniform_grid (5, Helmholtz ? 0 : 200, Helmholtz ? 100000 : 600, data.e_grid);
  using Tables = std::conditional_t<Helmholtz, HelmholtzTable::Tables, LTETable::LTETables>;
  Tables tables;
  tables.L.nx = 3;
  tables.L.ny = 5;
  data.lte_table.SetSize (tables.L.num_properties * 15);
  data.lte_table = 0.0;
  data.inv_table.SetSize (15);
  for (int j = 0; j < 5; ++j)
    {
      const double t = data.T_grid[j];
      for (int i = 0; i < 3; ++i)
        {
          const double rho = data.rho_grid[i];
          const auto set = [&] (int property, double value)
            { data.lte_table[tables.L.property_index (property, i, j)] = value; };
          if constexpr (Helmholtz)
            {
              set (tables.L.H_idx, 2 * rho + rho * rho / 2 + rho * t / 4 - t * t);
              set (tables.L.Hr_idx, 2 + rho + t / 4);
              set (tables.L.HT_idx, rho / 4 - 2 * t);
              set (tables.L.HrT_idx, .25);
              data.inv_table[j * 3 + i]
                  = std::max (100.0, std::min (300.0, std::sqrt (std::max (0.0, data.e_grid[j] - 2 * rho
                                                                                    - rho * rho / 2))));
            }
          else
            {
              set (tables.L.P_idx, 10 * rho * t);
              set (tables.L.e_idx, 2 * t);
              set (tables.L.cv_idx, 2);
              data.inv_table[j * 3 + i] = data.e_grid[j] / 2;
            }
          set (tables.L.sigma_idx, .1 * t - 10);
        }
    }
  tables.tables = { data.lte_table.HostRead (), data.inv_table.HostRead (), data.rho_grid.HostRead (),
                    data.T_grid.HostRead (), data.e_grid.HostRead () };
  return tables;
}
mfem::Mesh
ParentMesh (int geometry)
{
  const int n = 8;
  mfem::Mesh mesh (2, (n + 1) * (n + 1), n * n, 4 * n, 2);
  for (int j = 0; j <= n; ++j)
    {
      for (int i = 0; i <= n; ++i)
        {
          double z = double (i) / n, r = double (j) / n;
          if (geometry)
            {
              const double start = r < .5 ? 0 : .5, t = (r - start) / .5;
              r = start + .5 * (t + .2 * std::sin (2 * pi * t) / (2 * pi));
              z += .015 * std::sin (4 * pi * z) * std::sin (pi * r);
            }
          const double x[] = { z, r };
          mesh.AddVertex (x);
        }
    }
  for (int j = 0; j < n; ++j)
    {
      for (int i = 0; i < n; ++i)
        {
          const int v = j * (n + 1) + i;
          const int corners[] = { v, v + 1, v + n + 2, v + n + 1 };
          int rotated[4];
          const int shift = geometry ? (i + 2 * j) % 4 : 0;
          for (int k = 0; k < 4; ++k)
            {
              rotated[k] = corners[(k + shift) % 4];
            }
          mesh.AddQuad (rotated, 1);
        }
    }
  for (int i = 0; i < n; ++i)
    {
      mesh.AddBdrSegment (i, i + 1, 1);
      mesh.AddBdrSegment (n * (n + 1) + i + 1, n * (n + 1) + i, 3);
      mesh.AddBdrSegment ((i + 1) * (n + 1), i * (n + 1), 4);
      mesh.AddBdrSegment (i * (n + 1) + n, (i + 1) * (n + 1) + n, 2);
    }
  mesh.FinalizeQuadMesh (1, 0, true);
  for (int e = 0; e < mesh.GetNE (); ++e)
    {
      mfem::Vector x (2);
      mesh.GetElementCenter (e, x);
      const bool gas = x[0] > .25 && x[0] < .75 && x[1] < .5;
      mesh.GetElement (e)->SetAttribute (gas ? (x[0] < .5 ? 1 : 2) : 3);
    }
  mesh.SetAttributes ();
  return mesh;
}
template <bool Helmholtz> class FluidState : public mfem::VectorCoefficient
{
  int update;

public:
  explicit FluidState (int step) : mfem::VectorCoefficient (4), update (step) {}
  void
  Eval (mfem::Vector &u, mfem::ElementTransformation &t, const mfem::IntegrationPoint &point) override
  {
    mfem::Vector x (2);
    t.Transform (point, x);
    const double rho = update ? 1.2 : 1, velocity = update ? 11 : 7;
    const double temperature = Temperature (x[0], x[1], t.Attribute, update);
    const double energy
        = Helmholtz ? 2 * rho + rho * rho / 2 + temperature * temperature : 2 * temperature;
    u.SetSize (4);
    u[0] = rho;
    u[1] = rho * velocity;
    u[2] = -3 * rho;
    u[3] = rho * (energy + .5 * (velocity * velocity + 9));
  }
};
template <class Gas> class FluidConductivity : public mfem::Coefficient
{
  mfem::ParGridFunction &state;
  const Gas &gas;

public:
  int evaluations = 0;
  FluidConductivity (mfem::ParGridFunction &u, const Gas &properties) : state (u), gas (properties) {}
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &point) override
  {
    ++evaluations;
    mfem::Vector values;
    state.GetVectorValue (t, point, values);
    GasPropertyRequest request;
    request.electrical_conductivity = true;
    return gas.EvaluateProperties (PointStateView{ values.HostRead () }, request)
        .electrical_conductivity;
  }
};
class ExactMaterial : public mfem::Coefficient
{
  int update;

public:
  explicit ExactMaterial (int step) : update (step) {}
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &point) override
  {
    mfem::Vector x (2);
    t.Transform (point, x);
    return Sigma (x[0], x[1], t.Attribute, update);
  }
};
class Load : public mfem::Coefficient
{
  int update;
  bool imaginary;

public:
  Load (int step, bool part) : update (step), imaginary (part) {}
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &point) override
  {
    mfem::Vector x (2);
    t.Transform (point, x);
    const double z = x[0], r = x[1], sigma = Sigma (z, r, t.Attribute, update);
    return imaginary ? -8 * r * r * (2 - z) + sigma * r * r * (1 + z)
                     : -sigma * std::pow (r, 4) * (2 - z);
  }
};
std::array<double, 3>
ExactTotals (int update)
{
  std::array<double, 3> total{};
  if (update == 2)
    {
      return total;
    }
  const double radius = .5;
  for (int region = 0; region < 2; ++region)
    {
      const double low = .25 + .25 * region, high = low + .25, A = 2 + 4 * region + (update ? 3 : 0),
                   B = 2, C = 3;
      const auto integrate = [&] (const std::array<double, 3> &poly, int extra)
        {
          double integral = 0;
          for (int k = 0; k < 3; ++k)
            {
              integral += poly[k] * (std::pow (high, k + extra + 1) - std::pow (low, k + extra + 1))
                          / (k + extra + 1);
            }
          return integral;
        };
      const std::array<double, 3> p1{ 1, 2, 1 }, p2{ 4, -4, 1 }, p3{ 2, 1, -1 };
      total[0] += pi
                  * ((A * integrate (p1, 0) + B * integrate (p1, 1)) * std::pow (radius, 4) / 4
                     + C * integrate (p1, 0) * std::pow (radius, 5) / 5
                     + (A * integrate (p2, 0) + B * integrate (p2, 1)) * std::pow (radius, 8) / 8
                     + C * integrate (p2, 0) * std::pow (radius, 9) / 9);
      total[1] += 3 * pi
                  * ((A * (high - low) + B * (high * high - low * low) / 2) * std::pow (radius, 6) / 6
                     + C * (high - low) * std::pow (radius, 7) / 7);
      total[2] += -2 * pi
                  * ((A * integrate (p3, 0) + B * integrate (p3, 1)) * std::pow (radius, 5) / 5
                     + C * integrate (p3, 0) * std::pow (radius, 6) / 6);
    }
  return total;
}
template <bool Helmholtz>
void
Case (int geometry, int ownership, std::ofstream &points, std::ofstream &summary)
{
  int rank, ranks;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &ranks);
  auto serial = ParentMesh (geometry);
  std::vector<int> partition (serial.GetNE ());
  for (int e = 0; e < serial.GetNE (); ++e)
    {
      mfem::Vector x (2);
      serial.GetElementCenter (e, x);
      partition[e]
          = ownership ? (serial.GetAttribute (e) == 3 ? ranks - 1 : 0) : (x[0] < .5 ? 0 : ranks - 1);
    }
  mfem::ParMesh parent (MPI_COMM_WORLD, serial, partition.data ());
  mfem::Array<int> regions (2);
  regions[0] = 1;
  regions[1] = 2;
  auto fluid = mfem::ParSubMesh::CreateFromDomain (parent, regions);
  if (ownership && ranks == 2 && rank == 1)
    {
      Check (fluid.GetNE () == 0, "Empty fluid rank not exercised");
    }
  mfem::DG_FECollection collection (2, 2, mfem::BasisType::GaussLobatto);
  mfem::ParFiniteElementSpace space (&fluid, &collection, 4, mfem::Ordering::byVDIM);
  mfem::ParGridFunction state (&space);
  LTETable::Data data;
  const auto tables = BuildTable<Helmholtz> (data);
  using Gas = std::conditional_t<Helmholtz, LTEHelmholtzGas, LTEGas>;
  Gas gas (PhysicsConstants (1.4, .72, 10, .02), StateLayout (2, 1), tables);
  FluidConductivity<Gas> conductivity (state, gas);
  mfem::ConstantCoefficient outside (.25);
  flux::AxisymmetricConfiguration config;
  config.order = 4;
  config.frequency = 1 / (2 * pi);
  config.permeability = 1;
  config.relative_tolerance = 1e-13;
  config.absolute_tolerance = 1e-13;
  config.power_integration = flux::PowerIntegration::TaggedElements;
  config.plasma_attributes = { 1, 2 };
  flux::AxisymmetricSolver solver (parent, config);
  flux::SharedMeshSourceProjection cache (parent, fluid, { 2, 16 });
  for (int update = 0; update < 3; ++update)
    {
      FluidState<Helmholtz> prescribed (update);
      state.ProjectCoefficient (prescribed);
      if (update == 2)
        {
          auto *values = data.lte_table.HostReadWrite ();
          for (int n = 0; n < 15; ++n)
            {
              values[tables.L.sigma_idx * 15 + n] = 0;
            }
          gas.T.tables.lte_table = data.lte_table.HostRead ();
        }
      cache.TransferConductivity (solver, conductivity, outside);
      Check (!cache.HasSources (), "Material refresh retained previous source output");
      const auto &material = solver.ElementConductivity ();
      double local_sigma = 0;
      for (int e = 0; e < parent.GetNE (); ++e)
        {
          auto *t = parent.GetElementTransformation (e);
          const auto &nodes = material.ParFESpace ()->GetFE (e)->GetNodes ();
          mfem::Vector center (2);
          parent.GetElementCenter (e, center);
          for (int n = 0; n < nodes.GetNPoints (); ++n)
            {
              const auto &point = nodes.IntPoint (n);
              mfem::Vector x (2);
              t->Transform (point, x);
              const double actual = material.GetValue (e, point),
                           expected = Sigma (x[0], x[1], parent.GetAttribute (e), update);
              const double fraction
                  = std::abs (actual - expected) / (1e-10 + 1e-10 * std::abs (expected));
              local_sigma = std::max (local_sigma, fraction);
              Check (fraction <= 1, "Mapped conductivity differs from analytic field/trace");
              if (update == 2 && parent.GetAttribute (e) != 3)
                {
                  Check (actual == 0, "Zero fluid conductivity was altered");
                }
              points << (Helmholtz ? 1 : 0) << ',' << geometry << ',' << ownership << ',' << update
                     << ',' << center[0] << ',' << center[1] << ',' << x[0] << ',' << x[1] << ','
                     << parent.GetAttribute (e) << ',' << actual << ',' << expected << '\n';
            }
        }
      const int evaluations_after_transfer = conductivity.evaluations;
      const auto state_after_transfer = state;
      if (fluid.GetNE ())
        {
          mfem::Array<int> dofs;
          space.GetElementVDofs (0, dofs);
          state.HostReadWrite ()[dofs[0]] = 0;
        }
      // Flux must use its copied material, even while the caller changes its state.
      Load real_load (update, false), imaginary_load (update, true);
      mfem::FunctionCoefficient real ([] (const mfem::Vector &x) { return x[1] * (1 + x[0]); });
      mfem::FunctionCoefficient imaginary ([] (const mfem::Vector &x)
                                             { return std::pow (x[1], 3) * (2 - x[0]); });
      Check (solver.SolvePrescribedLoad (real_load, imaginary_load, real, imaginary).converged,
             "Transferred-material EM solve failed");
      cache.Update (solver);
      const auto snapshot = cache.Snapshot ();
      double local[3] = {}, global[3] = {}, local_field = 0, local_source = 0, local_cell = 0;
      const auto &rule = mfem::IntRules.Get (mfem::Geometry::SQUARE, 8);
      for (const auto &cell : snapshot.cells)
        {
          double received[3] = {};
          const auto integral = solver.IntegrateVolumeSources ({ cell.parent_element }, 16)[0];
          const double targets[]
              = { integral.heating_power, integral.axial_force, integral.radial_force };
          for (int n = 0; n < cell.values.Height (); ++n)
            {
              for (int c = 0; c < 3; ++c)
                {
                  received[c] += cell.physical_weights[n] * cell.values (n, c);
                }
            }
          for (int c = 0; c < 3; ++c)
            {
              local[c] += received[c];
              local_cell = std::max (local_cell, std::abs (received[c] - targets[c])
                                                     / (1e-12 + 1e-8 * std::abs (targets[c])));
            }
          Check (local_cell <= 1, "Transferred-material receiver changed a cell source integral");
          for (int q = 0; q < rule.GetNPoints (); ++q)
            {
              const auto &point = rule.IntPoint (q);
              mfem::Vector x (2);
              parent.GetElementTransformation (cell.parent_element)->Transform (point, x);
              const double er = solver.ElectricField ().real ().GetValue (cell.parent_element, point);
              const double ei = solver.ElectricField ().imag ().GetValue (cell.parent_element, point);
              const auto source = solver.EvaluateVolumeSources (cell.parent_element, point);
              const double sigma = Sigma (x[0], x[1], parent.GetAttribute (cell.parent_element), update);
              const double expected_sources[]
                  = { .5 * sigma
                          * (x[1] * x[1] * (1 + x[0]) * (1 + x[0])
                             + std::pow (x[1], 6) * (2 - x[0]) * (2 - x[0])),
                      1.5 * sigma * std::pow (x[1], 4),
                      -sigma * std::pow (x[1], 3) * (1 + x[0]) * (2 - x[0]) };
              const double actual_sources[]
                  = { source.joule_heating, source.axial_force, source.radial_force };
              for (int c = 0; c < 3; ++c)
                {
                  local_source
                      = std::max (local_source, std::abs (actual_sources[c] - expected_sources[c])
                                                    / (1e-10 + 1e-8 * std::abs (expected_sources[c])));
                  Check (std::abs (actual_sources[c] - expected_sources[c])
                             <= 1e-10 + 1e-8 * std::abs (expected_sources[c]),
                         "Pointwise heat/force differs from transferred-material analytic source");
                }
              const double exact_r = x[1] * (1 + x[0]), exact_i = std::pow (x[1], 3) * (2 - x[0]);
              local_field = std::max (local_field,
                                      std::abs (er - exact_r) / (1e-10 + 1e-8 * std::abs (exact_r)));
              local_field = std::max (local_field,
                                      std::abs (ei - exact_i) / (1e-10 + 1e-8 * std::abs (exact_i)));
            }
        }
      Check (conductivity.evaluations == evaluations_after_transfer,
             "Flux retained the borrowed Theseus coefficient");
      state = state_after_transfer;
      MPI_Allreduce (local, global, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      const auto exact = ExactTotals (update);
      double budget = 0, sigma_error = 0, field_error = 0, source_error = 0, cell_error = 0;
      for (int c = 0; c < 3; ++c)
        {
          if (update == 2)
            {
              Check (global[c] == 0, "Zero conductivity left delivered heat/force");
            }
          else
            {
              budget = std::max (budget, std::abs (global[c] - exact[c]) / std::abs (exact[c]));
            }
        }
      Check (budget <= 1e-8, "Delivered heat/force differs from closed polynomial integral");
      MPI_Allreduce (&local_sigma, &sigma_error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      MPI_Allreduce (&local_field, &field_error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      MPI_Allreduce (&local_source, &source_error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      MPI_Allreduce (&local_cell, &cell_error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      Check (field_error <= 1, "Transferred conductivity does not produce analytic EM field");
      if (!rank)
        {
          summary << (Helmholtz ? 1 : 0) << ',' << geometry << ',' << ownership << ',' << update << ','
                  << sigma_error << ',' << field_error << ',' << budget << ',' << source_error << ','
                  << cell_error;
          for (int c = 0; c < 3; ++c)
            {
              summary << ',' << global[c] << ',' << exact[c];
            }
          summary << '\n';
          summary.flush ();
        }
    }
  Check (fluid.GetNE () == 0 || conductivity.evaluations > 0,
         "Theseus property evaluator was not called");
  // A failure on one fluid-owning rank must reject the collective refresh everywhere.
  auto saved = state;
  if (rank == 0 && fluid.GetNE ())
    {
      mfem::Array<int> dofs;
      space.GetElementVDofs (0, dofs);
      state.HostReadWrite ()[dofs[0]] = 0;
    }
  Reject ([&] { cache.TransferConductivity (solver, conductivity, outside); });
  Reject ([&] { solver.ElementConductivity (); });
  Reject ([&] { solver.ElectricField (); });
  Reject ([&] { cache.Snapshot (); });
  state = saved;
  cache.TransferConductivity (solver, conductivity, outside);
  // Geometry changes must reject before evaluating the stale fluid field.
  const double original = parent.GetVertex (0)[0];
  parent.GetVertex (0)[0] += .001;
  Reject ([&] { cache.TransferConductivity (solver, conductivity, outside); });
  Reject ([&] { solver.ElementConductivity (); });
  parent.GetVertex (0)[0] = original;
  cache.TransferConductivity (solver, conductivity, outside);
  {
    mfem::ParMesh other (MPI_COMM_WORLD, serial, partition.data ());
    flux::AxisymmetricSolver wrong (other, config);
    Reject ([&] { cache.TransferConductivity (wrong, conductivity, outside); });
    Reject ([&] { wrong.ElementConductivity (); });
  }
}
}
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  mfem::Hypre::Init ();
  int rank;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  try
    {
      std::ofstream points ("conductivity-points-" + std::to_string (rank) + ".csv"), summary;
      Check (bool (points), "Cannot write conductivity samples");
      points
          << std::setprecision (17)
          << "table,geometry,ownership,update,cell_z,cell_r,z,r,attribute,actual_sigma,expected_sigma\n";
      if (!rank)
        {
          summary.open ("conductivity-summary.csv");
          Check (bool (summary), "Cannot write source budgets");
          summary
              << std::setprecision (17)
              << "table,geometry,ownership,update,sigma_fraction,field_fraction,budget_relative_error,"
                 "source_fraction,cell_fraction,heat_W,expected_heat_W,axial_N,expected_axial_N,radial_"
                 "N,expected_radial_N\n";
        }
      for (int geometry : { 0, 1 })
        {
          for (int ownership : { 0, 1 })
            {
              Case<false> (geometry, ownership, points, summary);
              Case<true> (geometry, ownership, points, summary);
            }
        }
      if (!rank)
        {
          std::cout << "Shared-mesh Theseus conductivity and Flux source checks passed\n";
        }
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
  return 0;
}
