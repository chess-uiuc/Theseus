// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "json.hpp"
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mfem.hpp>
#include <set>

namespace
{
using Json = nlohmann::json;
using Edge = std::pair<int, int>;
Edge
Key (int a, int b)
{
  return std::minmax (a, b);
}
void
Require (bool valid, const std::string &message)
{
  if (!valid)
    {
      throw std::runtime_error (message);
    }
}
Json
Read (const std::string &path)
{
  std::ifstream stream (path);
  Require (bool (stream), "Cannot read " + path);
  Json data;
  stream >> data;
  return data;
}
void
Write (const std::string &path, const Json &data)
{
  std::ofstream stream (path);
  stream << std::setw (2) << data << '\n';
  Require (bool (stream), "Cannot write " + path);
}
Json
Names (const mfem::AttributeSets &sets)
{
  Json names = Json::object ();
  for (const auto &name : sets.GetAttributeSetNames ())
    {
      const auto &ids = sets.GetAttributeSet (name);
      names[name] = std::vector<int> (ids.begin (), ids.end ());
    }
  return names;
}
void
CopyNames (const mfem::AttributeSets &from, mfem::AttributeSets &to)
{
  for (const auto &name : from.GetAttributeSetNames ())
    {
      to.SetAttributeSet (name, from.GetAttributeSet (name));
    }
}
void
Export (const std::string &input, const std::string &output)
{
  mfem::Mesh mesh (input.c_str (), 1, 1, true);
  Require (mesh.Dimension () == 2 && mesh.SpaceDimension () == 2 && !mesh.Nonconforming (),
           "Conforming 2D fluid mesh required");
  Json vertices = Json::array (), elements = Json::array (), boundary = Json::array ();
  for (int v = 0; v < mesh.GetNV (); ++v)
    {
      vertices.push_back ({ mesh.GetVertex (v)[0], mesh.GetVertex (v)[1] });
    }
  for (int e = 0; e < mesh.GetNE (); ++e)
    {
      Require (mesh.GetElementBaseGeometry (e) == mfem::Geometry::SQUARE,
               "Fluid cells must be quadrilaterals");
      mfem::Array<int> ids;
      mesh.GetElementVertices (e, ids);
      mfem::Vector center (2);
      mesh.GetElementCenter (e, center);
      elements.push_back ({ { "vertices", std::vector<int> (ids.begin (), ids.end ()) },
                            { "center", { center[0], center[1] } } });
    }
  for (int b = 0; b < mesh.GetNBE (); ++b)
    {
      const auto *be = mesh.GetBdrElement (b);
      Require (be->GetNVertices () == 2, "Fluid physical surface must be a segment");
      boundary.push_back ({ { "vertices", { be->GetVertices ()[0], be->GetVertices ()[1] } },
                            { "attribute", be->GetAttribute () } });
    }
  Write (output, { { "vertices", vertices },
                   { "elements", elements },
                   { "boundary", boundary },
                   { "boundary_names", Names (mesh.bdr_attribute_sets) } });
}
void
Assemble (const std::string &input, const std::string &outside, const std::string &output)
{
  mfem::Mesh fluid (input.c_str (), 1, 1, true);
  const auto data = Read (outside);
  const auto points = data.at ("vertices").get<std::vector<std::array<double, 2>>> ();
  const auto triangles = data.at ("triangles").get<std::vector<std::array<int, 3>>> ();
  const auto outer = data.at ("outer_edges").get<std::vector<std::array<int, 2>>> ();
  const auto selected = data.at ("overlap_elements").get<std::set<int>> ();
  const auto fluid_edges
      = data.at ("fluid_interface_edges").get<std::vector<std::array<int, 2>>> ();
  Require (points.size () >= std::size_t (fluid.GetNV ()), "Exterior metadata lost fluid vertices");
  mfem::Mesh root (2, int (points.size ()), fluid.GetNE () + int (triangles.size ()),
                   fluid.GetNBE () + int (outer.size ()), 2);
  for (const auto &x : points)
    {
      root.AddVertex (x.data ());
    }
  for (int e = 0; e < fluid.GetNE (); ++e)
    {
      mfem::Array<int> ids;
      fluid.GetElementVertices (e, ids);
      root.AddQuad (ids.GetData (), selected.count (e) ? 1 : 2);
    }
  for (const auto &triangle : triangles)
    {
      root.AddTriangle (triangle.data (), 3);
    }
  for (int b = 0; b < fluid.GetNBE (); ++b)
    {
      root.AddBdrSegment (fluid.GetBdrElement (b)->GetVertices (), fluid.GetBdrAttribute (b));
    }
  const int outer_attribute = fluid.bdr_attributes.Max () + 1;
  for (const auto &edge : outer)
    {
      root.AddBdrSegment (edge.data (), outer_attribute);
    }
  root.FinalizeTopology ();
  root.Finalize (false, true);
  root.SetAttributes ();
  CopyNames (fluid.bdr_attribute_sets, root.bdr_attribute_sets);
  mfem::Array<int> one (1);
  one[0] = outer_attribute;
  root.bdr_attribute_sets.SetAttributeSet ("EMOuter", one);
  one[0] = 1;
  root.attribute_sets.SetAttributeSet ("FluidEM", one);
  one[0] = 2;
  root.attribute_sets.SetAttributeSet ("FluidOnly", one);
  one[0] = 3;
  root.attribute_sets.SetAttributeSet ("EMExterior", one);
  Require (fluid.GetNodes () && fluid.GetNodes ()->FESpace ()->FEColl ()->GetOrder () == 3
               && !fluid.GetNodes ()->FESpace ()->IsDGSpace (),
           "PX assembly requires continuous cubic fluid geometry");
  root.SetCurvature (3, false, 2, mfem::Ordering::byVDIM);
  auto &nodes = *root.GetNodes ();
  auto &space = *nodes.FESpace ();
  std::map<Edge, int> surface;
  for (int b = 0; b < fluid.GetNBE (); ++b)
    {
      const int *v = fluid.GetBdrElement (b)->GetVertices ();
      surface[Key (v[0], v[1])] = b;
    }
  std::set<Edge> interface;
  for (const auto &edge : fluid_edges)
    {
      interface.insert (Key (edge[0], edge[1]));
    }
  std::vector<bool> written (space.GetNDofs (), false);
  for (int e = 0; e < root.GetNE (); ++e)
    {
      const auto *fe = space.GetFE (e);
      const auto &rule = fe->GetNodes ();
      mfem::Array<int> dofs, vertices, original_dofs;
      space.GetElementDofs (e, dofs);
      root.GetElementVertices (e, vertices);
      if (e < fluid.GetNE ())
        {
          fluid.GetNodes ()->FESpace ()->GetElementDofs (e, original_dofs);
        }
      for (int n = 0; n < rule.GetNPoints (); ++n)
        {
          const auto &ip = rule.IntPoint (n);
          mfem::Vector x (2);
          if (e < fluid.GetNE ())
            {
              const auto &original = *fluid.GetNodes ();
              for (int d = 0; d < 2; ++d)
                {
                  x[d] = original[original.FESpace ()->DofToVDof (original_dofs[n], d)];
                }
            }
          else
            {
              const double lambda[] = { 1 - ip.x - ip.y, ip.x, ip.y };
              x = 0.;
              for (int j = 0; j < 3; ++j)
                for (int d = 0; d < 2; ++d)
                  {
                    x[d] += lambda[j] * points[vertices[j]][d];
                  }
              for (int j = 0; j < 3; ++j)
                {
                  const int k = (j + 1) % 3;
                  if (!interface.count (Key (vertices[j], vertices[k])))
                    {
                      continue;
                    }
                  const int be = surface.at (Key (vertices[j], vertices[k]));
                  const int *v = fluid.GetBdrElement (be)->GetVertices ();
                  const double sum = lambda[j] + lambda[k];
                  if (sum <= 0)
                    {
                      continue;
                    }
                  const double t = (vertices[k] == v[1] ? lambda[k] : lambda[j]) / sum;
                  mfem::IntegrationPoint edge_point;
                  edge_point.Set1w (t, 1);
                  mfem::Vector curved (2);
                  fluid.GetBdrElementTransformation (be)->Transform (edge_point, curved);
                  for (int d = 0; d < 2; ++d)
                    {
                      const double linear = (1 - t) * points[v[0]][d] + t * points[v[1]][d];
                      x[d] += sum * sum * sum * (curved[d] - linear);
                    }
                }
            }
          const int scalar = dofs[n];
          Require (scalar >= 0, "Unexpected signed geometry DOF");
          for (int d = 0; d < 2; ++d)
            {
              const int index = space.DofToVDof (scalar, d);
              Require (!written[scalar] || std::abs (nodes[index] - x[d]) < 1e-12,
                       "Fluid/exterior curved traces do not match");
              if (!written[scalar])
                {
                  nodes[index] = x[d];
                }
            }
          written[scalar] = true;
        }
    }
  root.NodesUpdated ();
  for (int e = 0; e < root.GetNE (); ++e)
    {
      auto *t = root.GetElementTransformation (e);
      const auto &rule = mfem::IntRules.Get (root.GetElementBaseGeometry (e), 12);
      for (int q = 0; q < rule.GetNPoints (); ++q)
        {
          t->SetIntPoint (&rule.IntPoint (q));
          Require (t->Jacobian ().Det () > 0,
                   "Constructed root has an inverted curved element " + std::to_string (e));
        }
    }
  std::ofstream stream (output);
  stream << std::setprecision (17);
  root.Print (stream);
  Require (bool (stream), "Cannot write shared root");
  Write (output + ".json", { { "fluid_elements", fluid.GetNE () },
                             { "overlap_elements", selected.size () },
                             { "exterior_triangles", triangles.size () },
                             { "root_elements", root.GetNE () },
                             { "geometry_order", 3 },
                             { "boundary_names", Names (root.bdr_attribute_sets) } });
}
}
int
main (int argc, char **argv)
{
  try
    {
      Require (argc >= 2, "Use export FLUID JSON or assemble FLUID EXTERIOR_JSON ROOT");
      const std::string mode = argv[1];
      if (mode == "export" && argc == 4)
        {
          Export (argv[2], argv[3]);
        }
      else if (mode == "assemble" && argc == 5)
        {
          Assemble (argv[2], argv[3], argv[4]);
        }
      else
        {
          throw std::invalid_argument (
              "Use export FLUID JSON or assemble FLUID EXTERIOR_JSON ROOT");
        }
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      return 1;
    }
}
