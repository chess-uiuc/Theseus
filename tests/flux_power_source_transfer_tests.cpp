// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/FluxSourceDelivery.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
namespace
{
using namespace Theseus;
constexpr double pi = 3.14159265358979323846, R = .02, L = .05, E0 = 1000, sigma = 100,
                 frequency = 450000, omega = 2 * pi * frequency, mu = 4 * pi * 1e-7;
void
Check (bool value, const char *message)
{
  if (!value)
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
  Check (rejected, "Invalid Flux power snapshot accepted");
}
class Load : public mfem::Coefficient
{
  bool imaginary;

public:
  explicit Load (bool part) : imaginary (part) {}
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &p) override
  {
    mfem::Vector x (2);
    t.Transform (p, x);
    const double er = E0 * x[1] / R * (1 + x[0] / L), ei = E0 * std::pow (x[1] / R, 3) * (2 - x[0] / L);
    return imaginary ? -8 * E0 * x[1] * x[1] / std::pow (R, 3) * (2 - x[0] / L)
                           + omega * mu * sigma * x[1] * er
                     : -omega * mu * sigma * x[1] * ei;
  }
};
}
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  mfem::Hypre::Init ();
  int rank = 0;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  try
    {
      auto serial = mfem::Mesh::MakeCartesian2D (4, 8, mfem::Element::QUADRILATERAL, true, L, R);
      mfem::ParMesh parent (MPI_COMM_WORLD, serial);
      mfem::Array<int> attributes (1);
      attributes[0] = 1;
      auto fluid = mfem::ParSubMesh::CreateFromDomain (parent, attributes);
      flux::AxisymmetricConfiguration config;
      config.order = 4;
      config.frequency = frequency;
      config.permeability = mu;
      config.relative_tolerance = 1e-13;
      config.absolute_tolerance = 1e-13;
      config.power_integration = flux::PowerIntegration::TaggedElements;
      config.plasma_attributes = { 1 };
      flux::AxisymmetricSolver solver (parent, config);
      mfem::ConstantCoefficient conductivity (sigma);
      solver.UpdateConductivity (conductivity);
      Load lr (false), li (true);
      mfem::FunctionCoefficient er ([] (const mfem::Vector &x)
                                      { return E0 * x[1] / R * (1 + x[0] / L); });
      mfem::FunctionCoefficient ei ([] (const mfem::Vector &x)
                                      { return E0 * std::pow (x[1] / R, 3) * (2 - x[0] / L); });
      Check (solver.SolvePrescribedLoad (lr, li, er, ei).converged,
             "RF source-delivery EM solve failed");
      flux::SharedMeshSourceProjection maps (parent, fluid, { 2, 16 });
      maps.Update (solver);
      const auto truth = maps.Snapshot ();
      auto packet = truth;
      Sources::MeshView mesh;
      mesh.elements = fluid.GetNE ();
      mesh.dofs = 9;
      mesh.equations = 5;
      mesh.dimension = 2;
      mesh.layout = StateLayout (2, 1, 1);
      mesh.communicator = MPI_COMM_WORLD;
      Sources::System system;
      auto owned = std::make_unique<Sources::ElectromagneticPowerSource> ();
      auto *source = owned.get ();
      system.Add (std::move (owned));
      system.Initialize (mesh);
      std::reverse (packet.cells.begin (), packet.cells.end ());
      // Geometry weights are for diagnostic integration, not the physical nodal rates.
      for (auto &cell : packet.cells)
        {
          cell.physical_weights *= 123;
        }
      Coupling::DeliverFluxPower (*source, packet);
      for (auto &cell : packet.cells)
        {
          cell.values = -777;
        }
      mfem::Vector state (mesh.elements * mesh.equations * mesh.dofs), rhs (state.Size ());
      const double expected[]
          = { 7 * pi * sigma * E0 * E0 * R * R * L / 8, .5 * pi * sigma * E0 * E0 * R * R / omega,
              -13 * pi * sigma * E0 * E0 * R * L / (15 * omega) };
      std::ofstream csv;
      if (!rank)
        {
          csv.open ("flux-power-source.csv");
          Check (bool (csv), "Cannot write delivered-source budgets");
          csv << std::setprecision (17)
              << "uz,ur,power_W,expected_power_W,axial_N,expected_axial_N,radial_N,expected_radial_N,"
                 "mechanical_W,net_internal_W,balance_relative_error\n";
        }
      const double velocities[][2] = { { 0, 0 }, { 100, 0 }, { -100, 0 }, { 100, 10 } };
      for (const auto &velocity : velocities)
        {
          auto *u = state.HostWrite ();
          for (int e = 0; e < mesh.elements; ++e)
            {
              for (int n = 0; n < mesh.dofs; ++n)
                {
                  u[(e * 5) * 9 + n] = 2;
                  u[(e * 5 + 1) * 9 + n] = 2 * velocity[0];
                  u[(e * 5 + 2) * 9 + n] = 2 * velocity[1];
                  u[(e * 5 + 3) * 9 + n] = 100 + velocity[0] * velocity[0] + velocity[1] * velocity[1];
                  u[(e * 5 + 4) * 9 + n] = .5;
                }
            }
          rhs = 0.0;
          system.AddStage (Sources::Stage{ 0, .001, state.Read () }, rhs.ReadWrite ());
          const auto *rates = rhs.HostRead ();
          double local[5] = {}, global[5] = {};
          for (const auto &cell : truth.cells)
            {
              const int e = cell.fluid_element;
              for (int n = 0; n < 9; ++n)
                {
                  const double p = rates[(e * 5 + 3) * 9 + n], fz = rates[(e * 5 + 1) * 9 + n],
                               fr = rates[(e * 5 + 2) * 9 + n];
                  Check (p == cell.values (n, 0) && fz == cell.values (n, 1) && fr == cell.values (n, 2),
                         "Flux rate delivery changed a sample or added extra force work");
                  Check (rates[(e * 5) * 9 + n] == 0 && rates[(e * 5 + 4) * 9 + n] == 0,
                         "EM delivery changed mass/scalar source");
                  const double w = cell.physical_weights[n],
                               mechanical = velocity[0] * fz + velocity[1] * fr;
                  local[0] += w * p;
                  local[1] += w * fz;
                  local[2] += w * fr;
                  local[3] += w * mechanical;
                  local[4] += w * (p - mechanical);
                }
            }
          MPI_Allreduce (local, global, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
          for (int c = 0; c < 3; ++c)
            {
              Check (std::abs (global[c] - expected[c]) <= 1e-8 * std::abs (expected[c]),
                     "Delivered EM power/force differs from closed expectation");
            }
          const double error = std::abs (global[0] - global[3] - global[4]) / std::abs (global[0]);
          Check (error <= 1e-8,
                 "EM total power was not partitioned consistently into internal and kinetic rates");
          if (!rank)
            {
              csv << velocity[0] << ',' << velocity[1] << ',' << global[0] << ',' << expected[0] << ','
                  << global[1] << ',' << expected[1] << ',' << global[2] << ',' << expected[2] << ','
                  << global[3] << ',' << global[4] << ',' << error << '\n';
            }
        }
      if (packet.cells.size () > 1)
        {
          auto bad = truth;
          bad.cells[1].fluid_element = bad.cells[0].fluid_element;
          Reject ([&] { Coupling::DeliverFluxPower (*source, bad); });
          Check (!source->Ready (), "Bad packet retained ready source");
          Reject ([&] { system.AddStage ({}, rhs.ReadWrite ()); });
        }
      if (!packet.cells.empty ())
        {
          auto bad = truth;
          bad.cells.pop_back ();
          Reject ([&] { Coupling::DeliverFluxPower (*source, bad); });
          bad = truth;
          bad.cells.front ().values.SetSize (9, 2);
          Reject ([&] { Coupling::DeliverFluxPower (*source, bad); });
          bad = truth;
          bad.cells.front ().fluid_element = -1;
          Reject ([&] { Coupling::DeliverFluxPower (*source, bad); });
          bad = truth;
          bad.cells.front ().values (0, 0) = std::numeric_limits<double>::quiet_NaN ();
          Reject ([&] { Coupling::DeliverFluxPower (*source, bad); });
        }
      auto bad = truth;
      bad.fluid_order = 3;
      Reject ([&] { Coupling::DeliverFluxPower (*source, bad); });
      Sources::ElectromagneticPowerSource empty_source;
      auto empty_mesh = mesh;
      empty_mesh.elements = 0;
      empty_source.Initialize (empty_mesh);
      auto empty_packet = truth;
      empty_packet.cells.clear ();
      Coupling::DeliverFluxPower (empty_source, empty_packet);
      empty_source.Add ({}, nullptr);
      Coupling::DeliverFluxPower (*source, truth);
      Check (source->Ready (), "Valid packet did not recover source");
      if (!rank)
        {
          std::cout << "Actual Flux power/force -> owned source -> source-stage RHS verified\n";
        }
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
  return 0;
}
