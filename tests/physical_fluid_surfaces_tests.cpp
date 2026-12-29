// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/SharedFluidMesh.hpp"
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace
{
constexpr double pi = 3.14159265358979323846, z0 = .025, z1 = .175, a = .01, b = .02;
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
double
G (double z, bool curved)
{
  return 1 + (curved ? .08 * std::pow (z / .2, 3) : 0);
}
double
Derivative (double z, bool curved)
{
  return curved ? .24 * z * z / std::pow (.2, 3) : 0;
}
mfem::Mesh
Root (bool curved, int refinement)
{
  auto mesh = mfem::Mesh::MakeCartesian2D (8, 4, mfem::Element::QUADRILATERAL, true, .2, .02);
  for (int v = 0; v < mesh.GetNV (); ++v)
    {
      mesh.GetVertex (v)[1] += .005;
    }
  for (int e = 0; e < mesh.GetNE (); ++e)
    {
      mfem::Vector x (2);
      mesh.GetElementCenter (e, x);
      const bool fluid = x[0] > z0 && x[0] < z1 && x[1] > a && x[1] < b;
      mesh.GetElement (e)->SetAttribute (fluid ? (x[0] < .1 ? 2 : 3) : (x[0] < .1 ? 1 : 4));
    }
  for (int j = 1; j < 3; ++j)
    {
      mesh.AddBdrSegment (j * 9 + 1, (j + 1) * 9 + 1, 9);
      mesh.AddBdrSegment (j * 9 + 7, (j + 1) * 9 + 7, 10);
    }
  for (int i = 1; i < 7; ++i)
    {
      mesh.AddBdrSegment (9 + i, 9 + i + 1, 11);
      mesh.AddBdrSegment (27 + i, 27 + i + 1, 12);
    }
  mesh.FinalizeTopology ();
  mesh.SetAttributes ();
  for (const auto &entry : std::array<std::pair<const char *, int>, 4>{
           { { "Inlet", 9 }, { "Outlet", 10 }, { "InnerWall", 11 }, { "OuterWall", 12 } } })
    {
      mfem::Array<int> ids (1);
      ids[0] = entry.second;
      mesh.bdr_attribute_sets.SetAttributeSet (entry.first, ids);
    }
  if (curved)
    {
      mesh.SetCurvature (3);
      mfem::VectorFunctionCoefficient map (2,
                                           [] (const mfem::Vector &x, mfem::Vector &y)
                                             {
                                               y[0] = x[0];
                                               y[1] = x[1] * (1 + .08 * std::pow (x[0] / .2, 3));
                                             });
      mesh.Transform (map);
    }
  for (int i = 0; i < refinement; ++i)
    {
      mesh.UniformRefinement ();
    }
  return mesh;
}
double
WallArea (double radius, bool curved)
{
  // Independent analytic curve, composite Simpson integration (not mesh quadrature).
  constexpr int count = 4096;
  double sum = 0;
  for (int i = 0; i <= count; ++i)
    {
      const double z = z0 + (z1 - z0) * i / count;
      const double slope = radius * Derivative (z, curved);
      sum += (i == 0 || i == count ? 1
              : i % 2              ? 4
                                   : 2)
             * 2 * pi * radius * G (z, curved) * std::sqrt (1 + slope * slope);
    }
  return sum * (z1 - z0) / (3 * count);
}
void
Case (bool curved, int refinement, bool interface_partition, int rank, int ranks,
      std::ofstream &csv)
{
  auto serial = Root (curved, refinement);
  if (!rank && !refinement && !interface_partition)
    {
      std::ofstream fixture (curved ? "physical-fluid-curved.mesh"
                                    : "physical-fluid-straight.mesh");
      fixture << std::setprecision (17);
      serial.Print (fixture);
    }
  mfem::Array<int> partition (serial.GetNE ());
  for (int e = 0; e < serial.GetNE (); ++e)
    {
      mfem::Vector x (2);
      serial.GetElementCenter (e, x);
      partition[e] = ranks == 1 ? 0 : int (interface_partition ? x[0] >= z0 : x[0] >= .1);
    }
  auto root = std::make_shared<mfem::ParMesh> (MPI_COMM_WORLD, serial, partition.GetData ());
  auto owner = Theseus::Coupling::SharedFluidMesh::Create (root, { 2, 3 }, "", { 1, 2 });
  auto &fluid = owner->Fluid ();
  Check (fluid.bdr_attributes.Size () == 4
             && fluid.bdr_attribute_sets.GetAttributeSetNames ().size () == 4,
         "Physical fluid labels were lost or an EM cut became a fluid boundary");
  bool local_valid = true;
  double local_area[4] = {}, area[4] = {}, local_normal_error = 0, normal_error = 0;
  for (int be = 0; be < fluid.GetNBE (); ++be)
    {
      const int attribute = fluid.GetBdrAttribute (be);
      local_valid = local_valid && attribute >= 9 && attribute <= 12;
      if (attribute < 9 || attribute > 12)
        {
          continue;
        }
      const auto &rule = mfem::IntRules.Get (mfem::Geometry::SEGMENT, 30);
      auto *face = fluid.GetBdrFaceTransformations (be);
      local_valid = local_valid && bool (face);
      if (!face)
        {
          continue;
        }
      for (int q = 0; q < rule.GetNPoints (); ++q)
        {
          const auto &ip = rule.IntPoint (q);
          face->SetAllIntPoints (&ip);
          mfem::Vector x (2), normal (2), expected (2);
          face->Transform (ip, x);
          mfem::CalcOrtho (face->Jacobian (), normal);
          local_area[attribute - 9] += ip.weight * 2 * pi * x[1] * normal.Norml2 ();
          if (attribute <= 10)
            {
              expected[0] = attribute == 9 ? -1 : 1;
              expected[1] = 0;
            }
          else
            {
              const double radius = attribute == 11 ? a : b;
              expected[0] = (attribute == 11 ? 1 : -1) * radius * Derivative (x[0], curved);
              expected[1] = attribute == 11 ? -1 : 1;
            }
          normal /= normal.Norml2 ();
          expected /= expected.Norml2 ();
          local_normal_error = std::max (local_normal_error, std::abs (1 - normal * expected));
        }
    }
  Check (local_valid, "A retained physical label is not a genuine fluid boundary");
  MPI_Allreduce (local_area, area, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (&local_normal_error, &normal_error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  Check (normal_error < 1e-10, "Retained physical surface has an incorrect outward normal");
  const double expected[4] = { pi * (b * b - a * a) * std::pow (G (z0, curved), 2),
                               pi * (b * b - a * a) * std::pow (G (z1, curved), 2),
                               WallArea (a, curved), WallArea (b, curved) };
  for (int i = 0; i < 4; ++i)
    {
      Check (std::abs (area[i] / expected[i] - 1) < 1e-10,
             "Physical surface area missed its independent curve integral");
      if (!rank)
        {
          csv << curved << ',' << refinement << ',' << interface_partition << ',' << ranks << ','
              << i + 9 << ',' << area[i] << ',' << expected[i] << ',' << normal_error << '\n';
        }
    }
}
}
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  mfem::Hypre::Init ();
  int rank, ranks;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &ranks);
  try
    {
      std::ofstream csv;
      if (!rank)
        {
          csv.open ("physical-surfaces.csv");
          csv << std::setprecision (17)
              << "curved,refinement,shared,ranks,attribute,area,expected_area,normal_error\n";
        }
      for (bool curved : { false, true })
        for (int refinement : { 0, 1 })
          for (bool shared : { false, true })
            {
              Case (curved, refinement, shared, rank, ranks, csv);
            }
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
}
