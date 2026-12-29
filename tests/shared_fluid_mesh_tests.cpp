// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/FluxExchange.hpp"
#include "coupling/SharedFluidMesh.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace
{
using Theseus::Coupling::SharedFluidMesh;
constexpr double pi = 3.14159265358979323846;
void
Check (bool valid, const char *message)
{
  int local = valid, global = 0;
  MPI_Allreduce (&local, &global, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  if (!global)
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
  catch (const std::invalid_argument &)
    {
      rejected = true;
    }
  Check (rejected, "Invalid shared mesh startup was accepted");
}
std::shared_ptr<mfem::ParMesh>
Parent (bool empty_rank, int ranks)
{
  auto serial = mfem::Mesh::MakeCartesian2D (8, 4, mfem::Element::QUADRILATERAL, true, .1, .01);
  for (int v = 0; v < serial.GetNV (); ++v)
    {
      serial.GetVertex (v)[1] += .01;
    }
  mfem::Array<int> partition (serial.GetNE ());
  for (int e = 0; e < serial.GetNE (); ++e)
    {
      auto *transformation = serial.GetElementTransformation (e);
      mfem::Vector point (2);
      transformation->Transform (mfem::Geometries.GetCenter (mfem::Geometry::SQUARE), point);
      serial.GetElement (e)->SetAttribute (point[0] < .05 ? 1 : 2);
      partition[e] = ranks == 1 ? 0 : int (empty_rank ? point[0] >= .05 : point[1] >= .015);
    }
  serial.SetAttributes ();
  auto mesh = std::make_shared<mfem::ParMesh> (MPI_COMM_WORLD, serial, partition.GetData ());
  mfem::Array<int> one (1);
  for (const auto &entry : std::vector<std::pair<std::string, int>>{
           { "inner-wall", 1 }, { "far-field", 2 }, { "outer-wall", 3 }, { "inlet", 4 } })
    {
      one[0] = entry.second;
      mesh->bdr_attribute_sets.SetAttributeSet (entry.first, one);
    }
  one[0] = 1;
  mesh->attribute_sets.SetAttributeSet ("fluid", one);
  one[0] = 2;
  mesh->attribute_sets.SetAttributeSet ("exterior", one);
  return mesh;
}
double
BoundaryArea (mfem::ParMesh &mesh, const std::string &name)
{
  const auto &attributes = mesh.bdr_attribute_sets.GetAttributeSet (name);
  double local = 0, global = 0;
  for (int e = 0; e < mesh.GetNBE (); ++e)
    {
      if (attributes.Find (mesh.GetBdrAttribute (e)) >= 0)
        {
          auto *transformation = mesh.GetBdrElementTransformation (e);
          const auto &point = mfem::Geometries.GetCenter (mfem::Geometry::SEGMENT);
          mfem::Vector physical (2);
          transformation->SetIntPoint (&point);
          transformation->Transform (point, physical);
          local += 2 * pi * physical[1] * transformation->Weight ();
        }
    }
  MPI_Allreduce (&local, &global, 1, MPI_DOUBLE, MPI_SUM, mesh.GetComm ());
  return global;
}
void
Case (bool empty_rank, int rank, int ranks, std::ofstream &csv, std::ofstream &power_csv)
{
  auto parent = Parent (empty_rank, ranks);
  const int boundary_count = parent->GetNBE ();
  Reject ([&] { SharedFluidMesh::Create (parent, {}); });
  Reject ([&] { SharedFluidMesh::Create (parent, { 9 }); });
  Reject ([&] { SharedFluidMesh::Create (parent, { 1 }); });
  if (ranks > 1)
    {
      Reject ([&] { SharedFluidMesh::Create (parent, { rank ? 2 : 1 }, "outlet"); });
      Reject ([&] { SharedFluidMesh::Create (parent, { 1 }, rank ? "wall" : "outlet"); });
    }
  if (ranks > 1)
    {
      if (rank == 1)
        {
          mfem::Array<int> inlet (1);
          inlet[0] = 4;
          parent->bdr_attribute_sets.SetAttributeSet ("inconsistent-name", inlet);
        }
      Reject ([&] { SharedFluidMesh::Create (parent, { 1 }, "outlet"); });
      if (rank == 1)
        {
          parent->bdr_attribute_sets.DeleteAttributeSet ("inconsistent-name");
        }
    }
  {
    auto whole = SharedFluidMesh::Create (parent, { 1, 2 });
    Check (whole->Fluid ().GetNE () == parent->GetNE (), "Whole-domain startup lost elements");
    Check (whole->Fluid ().bdr_attribute_sets.GetAttributeSetNames ()
               == parent->bdr_attribute_sets.GetAttributeSetNames (),
           "Whole-domain startup lost boundary names");
  }
  auto owner = SharedFluidMesh::Create (parent, { 1 }, "outlet");
  auto &fluid = owner->Fluid ();
  int local_expected = 0;
  for (int e = 0; e < parent->GetNE (); ++e)
    {
      local_expected += parent->GetAttribute (e) == 1;
    }
  Check (fluid.GetNE () == local_expected, "Fluid extraction changed rank ownership");
  const auto &map = fluid.GetParentElementIDMap ();
  bool mapped = map.Size () == local_expected;
  for (int e = 0; e < map.Size (); ++e)
    {
      mapped = mapped && parent->GetAttribute (map[e]) == 1;
    }
  Check (mapped, "Fluid-to-parent element map is incorrect");
  Check (parent->GetNBE () == boundary_count && parent->bdr_attributes.Size () == 4
             && !parent->bdr_attribute_sets.AttributeSetExists ("outlet"),
         "Fluid cut was inserted into the EM parent's boundaries");
  Check (!fluid.bdr_attribute_sets.AttributeSetExists ("far-field")
             && !fluid.attribute_sets.AttributeSetExists ("exterior")
             && fluid.attribute_sets.AttributeSetExists ("fluid"),
         "Names were not restricted to the fluid domain");
  int empty = fluid.GetNE () == 0, global_empty = 0;
  MPI_Allreduce (&empty, &global_empty, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  Check (global_empty == (empty_rank && ranks == 2 ? 1 : 0), "Empty-fluid rank setup is wrong");
  const double section = pi * (.02 * .02 - .01 * .01);
  double local_volume = 0, volume = 0;
  for (int e = 0; e < fluid.GetNE (); ++e)
    {
      auto *transformation = fluid.GetElementTransformation (e);
      const auto &point = mfem::Geometries.GetCenter (mfem::Geometry::SQUARE);
      mfem::Vector physical (2);
      transformation->SetIntPoint (&point);
      transformation->Transform (point, physical);
      local_volume += 2 * pi * physical[1] * transformation->Weight ();
    }
  MPI_Allreduce (&local_volume, &volume, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  Check (std::abs (volume / (section * .05) - 1) < 1e-12,
         "Fluid submesh has the wrong physical volume");
  for (const auto &entry :
       std::vector<std::pair<std::string, double>>{ { "inlet", section },
                                                    { "outlet", section },
                                                    { "inner-wall", 2 * pi * .01 * .05 },
                                                    { "outer-wall", 2 * pi * .02 * .05 } })
    {
      const double area = BoundaryArea (fluid, entry.first);
      Check (std::abs (area / entry.second - 1) < 1e-12,
             "Named fluid surface has wrong physical area");
      if (!rank)
        {
          csv << (empty_rank ? "empty-fluid-rank" : "balanced") << ',' << entry.first << ',' << area
              << ',' << entry.second << '\n';
        }
    }
  Theseus::Sources::ElectromagneticPowerSource source;
  Theseus::Sources::MeshView view;
  view.elements = fluid.GetNE ();
  view.dofs = 9;
  view.equations = 4;
  view.dimension = 2;
  view.layout = Theseus::StateLayout (2, 1);
  view.communicator = parent->GetComm ();
  source.Initialize (view);
  {
    flux::AxisymmetricConfiguration config;
    config.order = 3;
    config.frequency = 450000;
    config.relative_tolerance = 1e-12;
    config.absolute_tolerance = 1e-12;
    config.power_integration = flux::PowerIntegration::TaggedElements;
    config.plasma_attributes = { 1 };
    config.coil_radius = .0175;
    config.coil_positions = { .025 };
    config.absorbed_power = .02;
    Theseus::Coupling::FluxExchange exchange (*parent, fluid, config, { 2, 16 }, source, 0, .1);
    mfem::ConstantCoefficient conductivity (5), exterior (0);
    exchange.Refresh (0, conductivity, exterior);
    auto packet = exchange.Snapshot ();
    Check (source.Ready () && int (packet.cells.size ()) == fluid.GetNE (),
           "Shared mesh refresh did not publish the correct local fluid cells");
    double local = 0, power = 0;
    for (const auto &cell : packet.cells)
      for (int n = 0; n < cell.values.Height (); ++n)
        {
          local += cell.physical_weights[n] * cell.values (n, 0);
        }
    MPI_Allreduce (&local, &power, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    Check (std::abs (power / .02 - 1) < 1e-10, "Delivered fluid power differs from coil target");
    mfem::Vector rhs (view.elements * view.dofs * view.equations);
    rhs = 0.;
    source.Add ({}, rhs.ReadWrite ());
    if (!rank)
      {
        power_csv << (empty_rank ? "empty-fluid-rank" : "balanced") << ',' << global_empty << ','
                  << power << ",0.02\n";
        std::cout << (empty_rank ? "empty-fluid-rank" : "balanced") << ": fluid power "
                  << std::setprecision (17) << power << " W, target .02 W; empty ranks "
                  << global_empty << '\n';
      }
  }
  std::weak_ptr<mfem::ParMesh> lifetime = parent;
  auto fluid_view = owner->FluidMesh ();
  owner.reset ();
  parent.reset ();
  Check (!lifetime.expired () && fluid_view->GetNE () == local_expected,
         "Fluid view did not retain parent lifetime");
  fluid_view.reset ();
  Check (lifetime.expired (), "Shared mesh owner leaked parent lifetime");
}
void
SiblingCase (bool curved, int ownership, int rank, int ranks, std::ofstream &csv)
{
  auto serial = mfem::Mesh::MakeCartesian2D (6, 2, mfem::Element::QUADRILATERAL, true, .1, .01);
  for (int v = 0; v < serial.GetNV (); ++v)
    {
      serial.GetVertex (v)[1] += .01;
    }
  mfem::Array<int> partition (serial.GetNE ());
  for (int e = 0; e < serial.GetNE (); ++e)
    {
      mfem::Vector center (2);
      serial.GetElementCenter (e, center);
      const int attribute = center[0] < .1 / 3 ? 1 : center[0] < .2 / 3 ? 2 : 3;
      serial.GetElement (e)->SetAttribute (attribute);
      partition[e] = ranks == 1       ? 0
                     : ranks == 3     ? attribute - 1
                     : ownership == 1 ? int (attribute == 3)
                     : ownership == 2 ? int (attribute == 1)
                                      : int (center[0] >= .05);
    }
  serial.SetAttributes ();
  if (curved)
    {
      serial.SetCurvature (3);
      mfem::VectorFunctionCoefficient mapping (2,
                                               [] (const mfem::Vector &x, mfem::Vector &y)
                                                 {
                                                   y[0] = x[0];
                                                   y[1]
                                                       = x[1] * (1 + .08 * std::pow (x[0] / .1, 3));
                                                 });
      serial.Transform (mapping);
    }
  auto root = std::make_shared<mfem::ParMesh> (MPI_COMM_WORLD, serial, partition.GetData ());
  root->bdr_attribute_sets.SetAttributeSet ("Wall", root->bdr_attributes);
  Reject ([&] { SharedFluidMesh::Create (root, { 2, 3 }, "Wall", { 1 }); });
  Reject ([&] { SharedFluidMesh::Create (root, { 2, 3 }, "Wall", { 9 }); });
  if (ranks > 1)
    {
      Reject (
          [&]
            {
              SharedFluidMesh::Create (root, { 2, 3 }, "Wall",
                                       rank ? std::vector<int>{ 2 } : std::vector<int>{ 1, 2 });
            });
    }
  auto owner = SharedFluidMesh::Create (root, { 2, 3 }, "Wall", { 1, 2 });
  auto &em = dynamic_cast<mfem::ParSubMesh &> (owner->EM ());
  auto &fluid = owner->Fluid ();
  Check (&owner->Parent () == root.get () && em.GetParent () == root.get ()
             && fluid.GetParent () == root.get (),
         "Sibling owner lost the common root");
  Check (!curved || (em.GetNodes () && fluid.GetNodes ()),
         "Sibling extraction lost curved geometry");
  int local[3] = { em.GetNE (), fluid.GetNE (), 0 }, global[3] = {};
  for (int e = 0; e < fluid.GetNE (); ++e)
    {
      local[2] += fluid.GetAttribute (e) == 2;
    }
  MPI_Allreduce (local, global, 3, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  Check (global[0] == 8 && global[1] == 8 && global[2] == 4,
         "Sibling region cell counts are wrong");
  {
    Theseus::Sources::ElectromagneticPowerSource source;
    Theseus::Sources::MeshView view;
    view.elements = fluid.GetNE ();
    view.dofs = 9;
    view.equations = 4;
    view.dimension = 2;
    view.layout = Theseus::StateLayout (2, 1);
    view.communicator = root->GetComm ();
    source.Initialize (view);
    flux::AxisymmetricConfiguration config;
    config.order = 3;
    config.frequency = 450000;
    config.coil_radius = .017;
    config.coil_positions = { .05 };
    config.absorbed_power = .02;
    config.relative_tolerance = 1e-12;
    config.absolute_tolerance = 1e-12;
    config.power_integration = flux::PowerIntegration::TaggedElements;
    config.plasma_attributes = { 2 };
    Theseus::Coupling::FluxExchange exchange (em, fluid, config, { 2, 24 }, source, 0, .1);
    mfem::ConstantCoefficient sigma (5), exterior (0);
    exchange.Refresh (0, sigma, exterior);
    const auto packet = exchange.Snapshot ();
    bool valid = packet.cells.size () == std::size_t (fluid.GetNE ());
    double local_power = 0, power = 0, local_outside = 0, outside = 0;
    for (const auto &cell : packet.cells)
      {
        const bool shared = fluid.GetAttribute (cell.fluid_element) == 2;
        valid = valid && (cell.parent_element >= 0) == shared;
        for (int n = 0; n < cell.values.Height (); ++n)
          {
            local_power += cell.physical_weights[n] * cell.values (n, 0);
            if (!shared)
              {
                for (int c = 0; c < 3; ++c)
                  {
                    local_outside = std::max (local_outside, std::abs (cell.values (n, c)));
                  }
              }
          }
      }
    Check (valid, "Sibling packet has an incorrect donor association");
    MPI_Allreduce (&local_power, &power, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce (&local_outside, &outside, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    Check (std::abs (power / .02 - 1) < 1e-10 && outside == 0,
           "Sibling delivered power/zero-source check failed");
    mfem::Vector rhs (view.elements * view.dofs * view.equations);
    rhs = 0.;
    source.Add ({}, rhs.ReadWrite ());
    bool zero_rhs = true;
    for (int e = 0; e < fluid.GetNE (); ++e)
      {
        if (fluid.GetAttribute (e) == 3)
          {
            for (int n = 0; n < view.dofs; ++n)
              for (int c = 0; c < view.equations; ++c)
                {
                  zero_rhs
                      = zero_rhs && rhs[e * view.dofs * view.equations + c * view.dofs + n] == 0;
                }
          }
      }
    Check (zero_rhs, "Fluid-only RHS received an electromagnetic source");
    if (!rank)
      {
        csv << curved << ',' << ownership << ',' << ranks << ',' << power << ",0.02," << outside
            << '\n';
      }
  }
  std::weak_ptr<mfem::ParMesh> lifetime = root;
  auto fluid_view = owner->FluidMesh ();
  owner.reset ();
  root.reset ();
  Check (!lifetime.expired (), "Sibling fluid view lost root/EM ownership");
  fluid_view.reset ();
  Check (lifetime.expired (), "Sibling owner leaked its root");
}

}
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  mfem::Hypre::Init ();
  mfem::Device device ("cpu");
  int rank = 0, ranks = 1;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &ranks);
  try
    {
      {
        auto triangles = mfem::Mesh::MakeCartesian2D (2, 2, mfem::Element::TRIANGLE, true, 1, 1);
        auto parent = std::make_shared<mfem::ParMesh> (MPI_COMM_WORLD, triangles);
        Reject ([&] { SharedFluidMesh::Create (parent, { 1 }, "Wall"); });
      }
      std::ofstream csv, power_csv;
      if (!rank)
        {
          csv.open ("shared-fluid-boundaries.csv");
          power_csv.open ("shared-fluid-power.csv");
          power_csv << std::setprecision (17)
                    << "partition,empty_fluid_ranks,delivered_power_W,expected_power_W\n";
          csv << std::setprecision (17) << "partition,boundary,computed_area_m2,expected_area_m2\n";
        }
      Check (rank != 0 || (bool (csv) && bool (power_csv)), "Cannot write shared mesh results");
      if (argc > 1 && std::string (argv[1]) == "--sibling")
        {
          std::ofstream sibling;
          if (!rank)
            {
              sibling.open ("sibling-startup.csv");
              sibling << std::setprecision (17)
                      << "curved,ownership,ranks,power_W,expected_W,maximum_fluid_only_source\n";
            }
          for (bool curved : { false, true })
            for (int ownership = 0; ownership < (ranks == 2 ? 3 : 1); ++ownership)
              {
                SiblingCase (curved, ownership, rank, ranks, sibling);
              }
        }
      else
        {
          Case (false, rank, ranks, csv, power_csv);
          Case (true, rank, ranks, csv, power_csv);
        }
      if (!rank)
        {
          std::cout << "PASS shared parent ownership, boundary names and empty-fluid exchange\n";
        }
    }
  catch (const std::exception &error)
    {
      std::cerr << "Rank " << rank << ": " << error.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
  return 0;
}
