// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/FluxExchange.hpp"
#include "coupling/SharedFluidMesh.hpp"
#include "json.hpp"
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>

namespace
{
using Json = nlohmann::json;
using Edge = std::pair<int, int>;
constexpr double pi = 3.14159265358979323846;
void
Check (bool pass, const std::string &message)
{
  int local = pass, global = 0;
  MPI_Allreduce (&local, &global, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  if (!global)
    {
      throw std::runtime_error (message);
    }
}
void
Geometry (mfem::ParMesh &mesh, int be, const mfem::IntegrationPoint &ip, mfem::Vector &x,
          mfem::Vector &normal)
{
  auto *face = mesh.GetBdrFaceTransformations (be);
  if (!face)
    {
      throw std::runtime_error ("Expected an exterior fluid face");
    }
  face->SetAllIntPoints (&ip);
  face->Transform (ip, x);
  mfem::CalcOrtho (face->Jacobian (), normal);
}
}
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  mfem::Hypre::Init ();
  mfem::Device device ("cpu");
  int rank, ranks;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &ranks);
  try
    {
      Check (argc == 5 || (argc == 6 && std::string (argv[5]) == "--runtime-partition"),
             "Use px_domain_verification ROOT ORIGINAL_FLUID CASE_JSON OUTPUT_JSON [--runtime-partition]");
      const bool runtime_partition = argc == 6;
      mfem::Mesh serial (argv[1], 1, 1, true), original (argv[2], 1, 1, true);
      std::ifstream case_stream (argv[3]);
      Json case_data;
      case_stream >> case_data;
      if (runtime_partition)
        {
          serial.FinalizeTopology ();
          serial.Finalize (false, true);
        }
      const auto &em_input = case_data.at ("runTime").at ("em_coupling");
      const auto &verification = case_data.at ("verification");
      const auto positions = em_input.at ("coil_positions").get<std::vector<double>> ();
      const double coil_radius = em_input.at ("coil_radius").get<double> ();
      std::vector<std::vector<int>> neighbors (serial.GetNE ());
      for (int f = 0; f < serial.GetNumFaces (); ++f)
        {
          int a, b;
          serial.GetFaceElements (f, &a, &b);
          if (b >= 0)
            {
              neighbors[a].push_back (b);
              neighbors[b].push_back (a);
            }
        }
      for (int excluded : { 2, 3 })
        {
          std::vector<bool> visited (serial.GetNE (), false);
          int components = 0;
          for (int seed = 0; seed < serial.GetNE (); ++seed)
            {
              if (visited[seed] || serial.GetAttribute (seed) == excluded)
                {
                  continue;
                }
              ++components;
              std::vector<int> stack = { seed };
              visited[seed] = true;
              while (!stack.empty ())
                {
                  int e = stack.back ();
                  stack.pop_back ();
                  for (int n : neighbors[e])
                    if (!visited[n] && serial.GetAttribute (n) != excluded)
                      {
                        visited[n] = true;
                        stack.push_back (n);
                      }
                }
            }
          Check (components == 1, "EM or fluid domain is disconnected");
        }
      mfem::DenseMatrix coil_points (2, int (positions.size ()));
      for (int i = 0; i < int (positions.size ()); ++i)
        {
          coil_points (0, i) = positions[i];
          coil_points (1, i) = coil_radius;
        }
      mfem::Array<int> coil_cells;
      mfem::Array<mfem::IntegrationPoint> coil_coordinates;
      serial.FindPoints (coil_points, coil_cells, coil_coordinates, false);
      bool coils_found = true;
      for (int cell : coil_cells)
        {
          coils_found = coils_found && cell >= 0 && serial.GetAttribute (cell) == 3;
        }
      Check (coils_found, "A script coil point is missing from the EM exterior");
      mfem::Array<int> partition (serial.GetNE ());
      std::unique_ptr<int[]> automatic_partition;
      if (runtime_partition && ranks > 1)
        {
          // Match Simulation's conforming ParMesh default, not the axial audit split.
          automatic_partition.reset (serial.GeneratePartitioning (ranks));
        }
      std::vector<int> local_original;
      for (int e = 0; e < serial.GetNE (); ++e)
        {
          mfem::Vector x (2);
          serial.GetElementCenter (e, x);
          partition[e] = ranks == 1 ? 0
                         : runtime_partition ? automatic_partition[e]
                                             : int (x[0] >= -.25);
          if (partition[e] == rank)
            {
              local_original.push_back (e);
            }
        }
      auto root = std::make_shared<mfem::ParMesh> (MPI_COMM_WORLD, serial, partition.GetData ());
      auto owner = Theseus::Coupling::SharedFluidMesh::Create (root, { 1, 2 }, "", { 1, 3 });
      auto &fluid = owner->Fluid ();
      auto &em = owner->EM ();
      Check (root->GetNE () == int (local_original.size ()),
             "Root partition changed local element order");
      std::vector<int> original_vertex (root->GetNV (), -1);
      for (int e = 0; e < root->GetNE (); ++e)
        {
          mfem::Array<int> local, global;
          root->GetElementVertices (e, local);
          serial.GetElementVertices (local_original[e], global);
          for (int j = 0; j < local.Size (); ++j)
            {
              original_vertex[local[j]] = global[j];
            }
        }
      double local_error = 0, geometry_error = 0, min_scaled = 1, global_min = 0,
             min_jacobian = 1e100, global_jacobian = 0;
      double min_fluid_scaled = 1, min_exterior_scaled = 1, global_fluid_scaled = 0,
             global_exterior_scaled = 0;
      int local_count = fluid.GetNE (), fluid_count = 0, local_em = em.GetNE (), em_count = 0;
      std::array<double, 4> bounds = { 1e100, -1e100, 1e100, -1e100 }, global_bounds;
      for (int e = 0; e < root->GetNE (); ++e)
        {
          auto *t = root->GetElementTransformation (e);
          const bool triangle = root->GetElementBaseGeometry (e) == mfem::Geometry::TRIANGLE;
          for (int j = 0; j <= 24; ++j)
            for (int i = 0; i <= 24; ++i)
              {
                if (triangle && i + j > 24)
                  {
                    continue;
                  }
                mfem::IntegrationPoint ip;
                ip.Set2w (i / 24., j / 24., 1);
                t->SetIntPoint (&ip);
                const auto &jac = t->Jacobian ();
                const double det = jac.Det ();
                const double denominator
                    = std::hypot (jac (0, 0), jac (1, 0)) * std::hypot (jac (0, 1), jac (1, 1));
                min_jacobian = std::min (min_jacobian, det);
                min_scaled = std::min (min_scaled, det / denominator);
                if (local_original[e] < original.GetNE ())
                  {
                    min_fluid_scaled = std::min (min_fluid_scaled, det / denominator);
                  }
                else
                  {
                    min_exterior_scaled = std::min (min_exterior_scaled, det / denominator);
                  }
                if (root->GetAttribute (e) != 2)
                  {
                    mfem::Vector x (2);
                    t->Transform (ip, x);
                    bounds[0] = std::min (bounds[0], x[0]);
                    bounds[1] = std::max (bounds[1], x[0]);
                    bounds[2] = std::min (bounds[2], x[1]);
                    bounds[3] = std::max (bounds[3], x[1]);
                  }
              }
        }
      for (int e = 0; e < fluid.GetNE (); ++e)
        {
          const int source = local_original[fluid.GetParentElementIDMap ()[e]];
          if (source >= original.GetNE ())
            {
              throw std::runtime_error ("Exterior cell entered fluid mesh");
            }
          const auto &rule = mfem::IntRules.Get (mfem::Geometry::SQUARE, 12);
          for (int q = 0; q < rule.GetNPoints (); ++q)
            {
              mfem::Vector a (2), b (2);
              const auto &ip = rule.IntPoint (q);
              fluid.GetElementTransformation (e)->Transform (ip, a);
              original.GetElementTransformation (source)->Transform (ip, b);
              a -= b;
              local_error = std::max (local_error, a.Normlinf ());
            }
        }
      MPI_Allreduce (&local_error, &geometry_error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      MPI_Allreduce (&min_scaled, &global_min, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      MPI_Allreduce (&min_fluid_scaled, &global_fluid_scaled, 1, MPI_DOUBLE, MPI_MIN,
                     MPI_COMM_WORLD);
      MPI_Allreduce (&min_exterior_scaled, &global_exterior_scaled, 1, MPI_DOUBLE, MPI_MIN,
                     MPI_COMM_WORLD);
      MPI_Allreduce (&min_jacobian, &global_jacobian, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      MPI_Allreduce (&local_count, &fluid_count, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce (&local_em, &em_count, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      for (int d = 0; d < 4; ++d)
        {
          MPI_Allreduce (&bounds[d], &global_bounds[d], 1, MPI_DOUBLE, d % 2 ? MPI_MAX : MPI_MIN,
                         MPI_COMM_WORLD);
        }
      Check (geometry_error < 1e-12 && fluid_count == original.GetNE (),
             "Original fluid geometry/cell count changed");
      Check (global_jacobian > 0 && global_min > 0, "Constructed curved root has invalid geometry");
      const auto expected_names = original.bdr_attribute_sets.GetAttributeSetNames ();
      Check (fluid.bdr_attribute_sets.GetAttributeSetNames () == expected_names,
             "Physical fluid names changed");
      std::map<Edge, int> original_surface;
      for (int b = 0; b < original.GetNBE (); ++b)
        {
          const auto *v = original.GetBdrElement (b)->GetVertices ();
          original_surface[std::minmax (v[0], v[1])] = b;
        }
      std::map<int, double> local_area, expected_area;
      double local_normal = 0, normal_error = 0;
      bool surfaces_valid = true;
      for (int be = 0; be < fluid.GetNBE (); ++be)
        {
          const int face_index = fluid.GetBdrElementFaceIndex (be);
          mfem::Array<int> v;
          fluid.GetFaceVertices (face_index, v);
          const auto &map = fluid.GetParentVertexIDMap ();
          const int va = original_vertex[map[v[0]]], vb = original_vertex[map[v[1]]];
          auto found = original_surface.find (std::minmax (va, vb));
          if (found == original_surface.end ())
            {
              surfaces_valid = false;
              continue;
            }
          const int ob = found->second;
          surfaces_valid
              = surfaces_valid && fluid.GetBdrAttribute (be) == original.GetBdrAttribute (ob);
          mfem::Array<int> ov;
          original.GetFaceVertices (original.GetBdrElementFaceIndex (ob), ov);
          const bool reverse = ov[0] != va;
          const auto &rule = mfem::IntRules.Get (mfem::Geometry::SEGMENT, 24);
          for (int q = 0; q < rule.GetNPoints (); ++q)
            {
              const auto &ip = rule.IntPoint (q);
              mfem::IntegrationPoint op = ip;
              if (reverse)
                {
                  op.x = 1 - ip.x;
                }
              mfem::Vector x (2), n (2), ox (2), on (2);
              Geometry (fluid, be, ip, x, n);
              auto *face = original.GetBdrFaceTransformations (ob);
              face->SetAllIntPoints (&op);
              face->Transform (op, ox);
              mfem::CalcOrtho (face->Jacobian (), on);
              local_area[fluid.GetBdrAttribute (be)] += ip.weight * 2 * pi * x[1] * n.Norml2 ();
              expected_area[fluid.GetBdrAttribute (be)]
                  += ip.weight * 2 * pi * ox[1] * on.Norml2 ();
              n /= n.Norml2 ();
              on /= on.Norml2 ();
              local_normal = std::max (local_normal, std::abs (1 - n * on));
              if (fluid.GetBdrAttribute (be) == 9)
                {
                  surfaces_valid
                      = surfaces_valid && std::abs (n[0]) < 1e-10 && std::abs (n[1] - 1) < 1e-10;
                }
              if (fluid.GetBdrAttribute (be) == 10)
                {
                  surfaces_valid
                      = surfaces_valid && std::abs (n[0] + 1) < 1e-10 && std::abs (n[1]) < 1e-10;
                }
            }
        }
      Check (surfaces_valid,
             "A physical surface changed label or an EM cut entered the fluid boundary");
      MPI_Allreduce (&local_normal, &normal_error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      Check (normal_error < 1e-10, "Physical surface outward normal changed");
      Json areas = Json::object ();
      for (int attribute : original.bdr_attributes)
        {
          double actual = local_area[attribute], expected = expected_area[attribute], a = 0, b = 0;
          MPI_Allreduce (&actual, &a, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
          MPI_Allreduce (&expected, &b, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
          Check (std::abs (a - b) <= 1e-12 + 1e-10 * std::abs (b),
                 "Physical revolved area changed");
          if (attribute == 9)
            {
              Check (
                  std::abs (a
                                / (2 * pi * verification.at ("primary_slot_radius_m").get<double> ()
                                   * verification.at ("primary_slot_width_m").get<double> ())
                            - 1)
                      < 1e-10,
                  "Primary injector area missed its physical dimensions");
            }
          if (attribute == 10)
            {
              Check (
                  std::abs (
                      a
                          / (pi
                             * (std::pow (
                                    verification.at ("secondary_outer_radius_m").get<double> (), 2)
                                - std::pow (
                                    verification.at ("secondary_inner_radius_m").get<double> (),
                                    2)))
                      - 1)
                      < 1e-10,
                  "Secondary injector area missed its physical dimensions");
            }
          areas[std::to_string (attribute)] = { { "actual_m2", a }, { "original_m2", b } };
        }
      flux::AxisymmetricConfiguration config;
      config.order = em_input.at ("order").get<int> ();
      config.frequency = em_input.at ("frequency").get<double> ();
      config.coil_radius = coil_radius;
      config.coil_positions = positions;
      config.absorbed_power = em_input.at ("absorbed_power").get<double> ();
      config.relative_tolerance = em_input.at ("relative_tolerance").get<double> ();
      config.absolute_tolerance = em_input.at ("absolute_tolerance").get<double> ();
      config.power_integration = flux::PowerIntegration::TaggedElements;
      config.plasma_attributes = { 1 };
      Theseus::Sources::ElectromagneticPowerSource source;
      Theseus::Sources::MeshView view;
      view.elements = fluid.GetNE ();
      view.dofs = 9;
      view.equations = 4;
      view.dimension = 2;
      view.layout = Theseus::StateLayout (2, 1);
      view.communicator = MPI_COMM_WORLD;
      source.Initialize (view);
      Theseus::Coupling::FluxExchange exchange (em, fluid, config, { 2, 32 }, source, 0, .1);
      mfem::ConstantCoefficient sigma (
          verification.at ("audit_conductivity_S_per_m").get<double> ()),
          outside (0);
      const auto solve = exchange.Refresh (0, sigma, outside);
      const auto packet = exchange.Snapshot ();
      double local_power = 0, power = 0, local_outside = 0, zero_outside = 0;
      for (const auto &cell : packet.cells)
        for (int n = 0; n < cell.values.Height (); ++n)
          {
            local_power += cell.physical_weights[n] * cell.values (n, 0);
            if (fluid.GetAttribute (cell.fluid_element) == 2)
              for (int c = 0; c < 3; ++c)
                {
                  local_outside = std::max (local_outside, std::abs (cell.values (n, c)));
                }
          }
      MPI_Allreduce (&local_power, &power, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce (&local_outside, &zero_outside, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      Check (std::abs (power / config.absorbed_power - 1) < 1e-8 && zero_outside == 0,
             "PX source budget or support is incorrect");
      // Export the actual curved DG quadrature in local fluid-cell order.
      // The executable integration uses these measures to audit checkpoint budgets.
      const int fluid_order = case_data.at ("runTime").at ("order").get<int> ();
      mfem::IntegrationRules lobatto (0, mfem::Quadrature1D::GaussLobatto);
      const auto &nodes = lobatto.Get (mfem::Geometry::SQUARE, 2 * fluid_order - 1);
      Json cells = Json::array ();
      for (int element = 0; element < fluid.GetNE (); ++element)
        {
          auto *transformation = fluid.GetElementTransformation (element);
          std::vector<double> weights;
          for (int node = 0; node < nodes.GetNPoints (); ++node)
            {
              const auto &point = nodes.IntPoint (node);
              transformation->SetIntPoint (&point);
              mfem::Vector position (2);
              transformation->Transform (point, position);
              const double weight = 2 * pi * position[1] * point.weight * transformation->Weight ();
              if (!std::isfinite (weight) || weight < 0)
                {
                  throw std::runtime_error ("Invalid curved DG checkpoint measure");
                }
              weights.push_back (weight);
            }
          cells.push_back ({ { "root_element", fluid.GetParentElementIDMap ()[element] },
                             { "attribute", fluid.GetAttribute (element) },
                             { "weights_m3", weights } });
        }
      std::ofstream measures (std::string (argv[4]) + ".rank-" + std::to_string (rank) + ".json");
      std::ostringstream parent_identity;
      parent_identity << std::setprecision (17);
      root->Print (parent_identity);
      measures << std::setw (2) << Json { { "order", fluid_order }, { "cells", cells },
                                        { "parent_mesh", parent_identity.str () },
                                        { "partitioning", runtime_partition ? "runtime" : "axial-audit" } }
               << '\n';
      if (!measures)
        {
          throw std::runtime_error ("Cannot write curved DG checkpoint measures");
        }
      if (!rank)
        {
          Json result = { { "status", "PASS" },
                          { "ranks", ranks },
                          { "fluid_cells", fluid_count },
                          { "EM_cells", em_count },
                          { "fluid_geometry_max_error_m", geometry_error },
                          { "minimum_sampled_Jacobian", global_jacobian },
                          { "minimum_sampled_scaled_Jacobian", global_min },
                          { "minimum_fluid_scaled_Jacobian", global_fluid_scaled },
                          { "minimum_exterior_scaled_Jacobian", global_exterior_scaled },
                          { "normal_error", normal_error },
                          { "EM_bounds_zr", global_bounds },
                          { "surface_areas", areas },
                          { "delivered_W", power },
                          { "expected_W", config.absorbed_power },
                          { "maximum_fluid_only_source", zero_outside },
                          { "coil_current_A", solve.coil_current },
                          { "solve_iterations", solve.iterations },
                          { "material_note", "verification conductivity: 5 S/m fluid, 0 S/m "
                                             "exterior; not a physical operating state" } };
          std::ofstream stream (argv[4]);
          stream << std::setw (2) << result << '\n';
          std::cout << result.dump (2) << '\n';
        }
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
}
