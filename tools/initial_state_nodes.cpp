// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "mfem.hpp"
#include "json.hpp"
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <set>
#include <iomanip>

int main(int argc, char **argv)
{
  try
    {
      if (argc != 4) { throw std::invalid_argument("Use initial_state_nodes MESH CASE_JSON OUTPUT_JSON"); }
      std::ifstream stream(argv[2]);
      nlohmann::json config;
      stream >> config;
      const auto &runtime = config.at("runTime");
      const int order = runtime.at("order").get<int>();
      if (order < 1) { throw std::invalid_argument("Positive DG order required"); }
      const auto attributes = runtime.at("fluid_domain").at("attributes").get<std::vector<int>>();
      const std::set<int> selected(attributes.begin(), attributes.end());
      mfem::Mesh mesh(argv[1], 1, 1, true);
      if (mesh.Dimension() != 2 || mesh.SpaceDimension() != 2)
        { throw std::invalid_argument("Initial state export requires a 2D mesh"); }
      mfem::L2_FECollection collection(order, 2, mfem::BasisType::GaussLobatto);
      mfem::L2_FECollection edge_collection(order, 1, mfem::BasisType::GaussLobatto);
      const auto *element = collection.FiniteElementForGeometry(mfem::Geometry::SQUARE);
      const auto &nodes = element->GetNodes();
      mfem::IntegrationRules rules(0, mfem::Quadrature1D::GaussLobatto);
      const auto &quadrature = rules.Get(mfem::Geometry::SQUARE, 2 * order - 1);
      if (quadrature.GetNPoints() != nodes.GetNPoints())
        { throw std::runtime_error("GLL interpolation/quadrature layout differs"); }
      nlohmann::json points = nlohmann::json::array(), weights = points, cells = points;
      for (int e = 0; e < mesh.GetNE(); ++e)
        {
          if (!selected.count(mesh.GetAttribute(e))) { continue; }
          if (mesh.GetElementBaseGeometry(e) != mfem::Geometry::SQUARE)
            { throw std::invalid_argument("Selected fluid cells must be quads"); }
          auto *transform = mesh.GetElementTransformation(e);
          for (int q = 0; q < nodes.GetNPoints(); ++q)
            {
              const auto &ip = nodes.IntPoint(q);
              const auto &qp = quadrature.IntPoint(q);
              if (std::hypot(ip.x - qp.x, ip.y - qp.y) > 1e-13)
                { throw std::runtime_error("GLL node order differs"); }
              mfem::Vector x(2);
              transform->SetIntPoint(&ip);
              transform->Transform(ip, x);
              points.push_back({x[0], x[1]});
              weights.push_back(qp.weight * transform->Weight() * 2.0 * std::acos(-1.0) * std::max(0.0, x[1]));
              cells.push_back(e);
            }
        }
      nlohmann::json boundaries = nlohmann::json::array(), names = nlohmann::json::object();
      for (const auto &name : mesh.bdr_attribute_sets.GetAttributeSetNames())
        {
          const auto &ids = mesh.bdr_attribute_sets.GetAttributeSet(name);
          names[name] = std::vector<int>(ids.begin(), ids.end());
        }
      for (int b = 0; b < mesh.GetNBE(); ++b)
        {
          auto *transform = mesh.GetBdrElementTransformation(b);
          std::set<double> parameters;
          for (int j = 0; j <= 16; ++j) { parameters.insert(j / 16.0); }
          const auto &edge_nodes = edge_collection.FiniteElementForGeometry(mfem::Geometry::SEGMENT)->GetNodes();
          for (int j = 0; j < edge_nodes.GetNPoints(); ++j)
            { parameters.insert(edge_nodes.IntPoint(j).x); }
          std::vector<std::array<double, 2>> curve;
          for (auto parameter : parameters)
            {
              mfem::IntegrationPoint ip;
              ip.Set1(parameter);
              mfem::Vector x(2);
              transform->Transform(ip, x);
              curve.push_back({x[0], x[1]});
            }
          for (size_t i = 1; i < curve.size(); ++i)
            { boundaries.push_back({{"attribute", mesh.GetBdrAttribute(b)},
                                    {"points", {curve[i-1], curve[i]}}}); }
        }
      std::ofstream output(argv[3]);
      output << std::setprecision(17) << nlohmann::json({{"points", points}, {"weights_m3", weights},
          {"root_elements", cells}, {"boundaries", boundaries}, {"boundary_names", names}}) << '\n';
      if (!output) { throw std::runtime_error("Cannot write target sample points"); }
    }
  catch (const std::exception &error)
    { std::cerr << error.what() << '\n'; return 1; }
  return 0;
}
