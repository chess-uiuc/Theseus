// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "flux/AxisymmetricSolver.hpp"
#include "json.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace
{
using Json = nlohmann::json;
void
Require (bool pass, const std::string &message)
{
  if (!pass)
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
  stream << data.dump (2) << '\n';
  Require (bool (stream), "Cannot write " + path);
}
class Material : public mfem::Coefficient
{
  std::vector<double> axial, radial, sigma;
  double background, tolerance;

public:
  Material (const Json &group, double outside, double position_tolerance)
      : axial (group.at ("axis_z").get<std::vector<double>> ()),
        radial (group.at ("axis_r").get<std::vector<double>> ()),
        sigma (group.at ("conductivity").get<std::vector<double>> ()), background (outside),
        tolerance (position_tolerance)
  {
    Require (axial.size () >= 2 && radial.size () >= 2
                 && sigma.size () == axial.size () * radial.size (),
             "Invalid material dimensions");
    for (const auto *axis : { &axial, &radial })
      for (std::size_t i = 0; i < axis->size (); ++i)
        Require (std::isfinite ((*axis)[i]) && (i == 0 || (*axis)[i] > (*axis)[i - 1]),
                 "Material axes must be finite and increasing");
    for (double value : sigma)
      Require (std::isfinite (value) && value >= 0, "Invalid material conductivity");
    Require (std::isfinite (background) && background >= 0, "Invalid background conductivity");
  }
  bool
  Contains (double z, double r) const
  {
    return z >= axial.front () - tolerance && z <= axial.back () + tolerance
           && r >= radial.front () - tolerance && r <= radial.back () + tolerance;
  }
  double
  Value (double z, double r) const
  {
    Require (Contains (z, r), "Material extrapolation outside the physical source cylinder");
    z = std::clamp (z, axial.front (), axial.back ());
    r = std::clamp (r, radial.front (), radial.back ());
    const auto index = [] (const std::vector<double> &axis, double x)
      {
        const int i = int (std::upper_bound (axis.begin (), axis.end (), x) - axis.begin ()) - 1;
        return std::clamp (i, 0, int (axis.size ()) - 2);
      };
    const int i = index (axial, z), j = index (radial, r), nx = int (axial.size ());
    const double u = (z - axial[i]) / (axial[i + 1] - axial[i]),
                 v = (r - radial[j]) / (radial[j + 1] - radial[j]);
    return (1 - u) * (1 - v) * sigma[j * nx + i] + u * (1 - v) * sigma[j * nx + i + 1]
           + (1 - u) * v * sigma[(j + 1) * nx + i] + u * v * sigma[(j + 1) * nx + i + 1];
  }
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &ip) override
  {
    if (t.Attribute != 1)
      {
        return background;
      }
    mfem::Vector x (2);
    t.Transform (ip, x);
    return Value (x[0], x[1]);
  }
};
void
SelfTest ()
{
  Json group = { { "axis_z", { 0., 1., 2. } }, { "axis_r", { 0., .2, 1. } } };
  std::vector<double> values;
  for (double r : { 0., .2, 1. })
    for (double z : { 0., 1., 2. })
      {
        values.push_back (2 + 3 * z + 4 * r + 5 * z * r);
      }
  group["conductivity"] = values;
  Material material (group, 1e-6, 1e-12);
  for (const auto point :
       { std::pair<double, double>{ 0., 0. }, { .3, .1 }, { 1.7, .8 }, { 2., 1. } })
    Require (std::abs (material.Value (point.first, point.second)
                       - (2 + 3 * point.first + 4 * point.second + 5 * point.first * point.second))
                 < 1e-12,
             "Nonuniform material interpolation differs from exact bilinear field");
  bool rejected = false;
  try
    {
      material.Value (2.1, .1);
    }
  catch (const std::runtime_error &)
    {
      rejected = true;
    }
  Require (rejected, "Material extrapolation was accepted");
  std::cout << "Exact material interpolation and coverage PASS\n";
}
void
Prepare (const std::string &input, const Json &study, int refinements, const Json &material_data,
         const std::string &output)
{
  mfem::Mesh mesh (input.c_str (), 1, 1, true);
  Require (mesh.Dimension () == 2 && !mesh.GetNodes (),
           "Expected linear two-dimensional legacy EM mesh");
  Require (refinements >= 0, "Negative mesh refinement");
  for (int v = 0; v < mesh.GetNV (); ++v)
    mesh.GetVertex (v)[0] += study.at ("axial_shift_m").get<double> ();
  for (int level = 0; level < refinements; ++level)
    {
      mesh.UniformRefinement ();
    }
  Material material (
      material_data.at ("groups").at (study.at ("em").at ("material_group").get<std::string> ()),
      study.at ("background_conductivity_S_per_m"), study.at ("coordinate_tolerance_m"));
  Json cells = Json::array (), points = Json::array ();
  int active = 0;
  for (int e = 0; e < mesh.GetNE (); ++e)
    {
      mfem::Vector center (2);
      mesh.GetElementCenter (e, center);
      const bool inside = material.Contains (center[0], center[1]);
      mesh.GetElement (e)->SetAttribute (inside ? 1 : 2);
      active += inside;
      mfem::Array<int> vertices;
      mesh.GetElementVertices (e, vertices);
      if (inside)
        for (int v : vertices)
          Require (material.Contains (mesh.GetVertex (v)[0], mesh.GetVertex (v)[1]),
                   "An EM element crosses the fixed conductivity boundary");
      cells.push_back ({ { "geometry", int (mesh.GetElementBaseGeometry (e)) },
                         { "vertices", std::vector<int> (vertices.begin (), vertices.end ()) } });
    }
  mesh.SetAttributes ();
  for (int v = 0; v < mesh.GetNV (); ++v)
    {
      points.push_back ({ mesh.GetVertex (v)[0], mesh.GetVertex (v)[1] });
    }
  std::filesystem::create_directories (output);
  std::ofstream stream (output + "/mesh.mesh");
  stream << std::setprecision (17);
  mesh.Print (stream);
  Require (bool (stream), "Cannot write prepared EM mesh");
  Write (output + "/geometry.json", { { "vertices", points },
                                      { "elements", cells },
                                      { "active_elements", active },
                                      { "elements_count", mesh.GetNE () } });
}
void
Audit (const std::string &path, const std::string &original_path, const std::string &output)
{
  mfem::Mesh mesh (path.c_str (), 1, 1, true), original (original_path.c_str (), 1, 1, true);
  Require (mesh.GetNV () >= original.GetNV () && mesh.GetNE () >= original.GetNE (),
           "Extended domain lost original vertices or elements");
  for (int v = 0; v < original.GetNV (); ++v)
    for (int d = 0; d < 2; ++d)
      Require (mesh.GetVertex (v)[d] == original.GetVertex (v)[d], "Original EM vertex changed");
  for (int e = 0; e < original.GetNE (); ++e)
    {
      mfem::Array<int> actual, expected;
      mesh.GetElementVertices (e, actual);
      original.GetElementVertices (e, expected);
      Require (actual.Size () == expected.Size ()
                   && mesh.GetAttribute (e) == original.GetAttribute (e),
               "Original EM element/material changed");
      for (int j = 0; j < actual.Size (); ++j)
        Require (actual[j] == expected[j], "Original EM element vertices changed");
    }
  double minimum = 1e300;
  for (int e = 0; e < mesh.GetNE (); ++e)
    {
      auto *transform = mesh.GetElementTransformation (e);
      const auto &vertices = *mfem::Geometries.GetVertices (mesh.GetElementBaseGeometry (e));
      for (int q = 0; q < vertices.GetNPoints (); ++q)
        {
          transform->SetIntPoint (&vertices.IntPoint (q));
          const double determinant = transform->Jacobian ().Det ();
          Require (std::isfinite (determinant) && determinant > 0,
                   "Nonpositive EM element Jacobian");
          minimum = std::min (minimum, determinant);
        }
    }
  std::vector<std::vector<int>> neighbors (mesh.GetNE ());
  for (int f = 0; f < mesh.GetNumFaces (); ++f)
    {
      int a, b;
      mesh.GetFaceElements (f, &a, &b);
      if (b >= 0)
        {
          neighbors[a].push_back (b);
          neighbors[b].push_back (a);
        }
    }
  std::vector<bool> visited (mesh.GetNE (), false);
  std::vector<int> stack = { 0 };
  visited[0] = true;
  int reached = 0;
  while (!stack.empty ())
    {
      const int e = stack.back ();
      stack.pop_back ();
      ++reached;
      for (int next : neighbors[e])
        if (!visited[next])
          {
            visited[next] = true;
            stack.push_back (next);
          }
    }
  Require (reached == mesh.GetNE (), "Extended EM domain is disconnected");
  Write (output, { { "status", "PASS" },
                   { "original_interior_unchanged", true },
                   { "original_elements", original.GetNE () },
                   { "elements", mesh.GetNE () },
                   { "minimum_vertex_Jacobian", minimum },
                   { "connected", true } });
}

void
Solve (const std::string &directory, const Json &study, const Json &material_data,
       const Json &operating)
{
  int rank, ranks;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &ranks);
  const auto &settings = study.at ("em");
  mfem::Mesh serial ((directory + "/mesh.mesh").c_str (), 1, 1, true);
  mfem::Array<int> partition (serial.GetNE ());
  std::vector<int> global_to_local (serial.GetNE (), -1);
  int count = 0;
  for (int e = 0; e < serial.GetNE (); ++e)
    {
      mfem::Vector x (2);
      serial.GetElementCenter (e, x);
      partition[e] = ranks == 1 ? 0 : int (x[0] >= -.25);
      if (partition[e] == rank)
        {
          global_to_local[e] = count++;
        }
    }
  mfem::ParMesh mesh (MPI_COMM_WORLD, serial, partition.GetData ());
  Material material (
      material_data.at ("groups").at (settings.at ("material_group").get<std::string> ()),
      study.at ("background_conductivity_S_per_m"), study.at ("coordinate_tolerance_m"));
  const auto probes = Read (directory + "/probes.json").at ("samples");
  const std::string output = directory + (ranks == 1 ? "/solution" : "/solution-mpi2");
  std::filesystem::create_directories (output);
  Json summary
      = { { "ranks", ranks }, { "elements", serial.GetNE () }, { "modes", Json::object () } };
  std::vector<std::array<double, 14>> current_samples;
  double current_power = 0.;
  for (const std::string mode : { "current", "power" })
    {
      flux::AxisymmetricConfiguration config;
      config.order = operating.at ("order");
      config.frequency = operating.at ("frequency");
      config.coil_radius = operating.at ("coil_radius");
      config.coil_positions = operating.at ("coil_positions").get<std::vector<double>> ();
      config.reference_current = settings.at ("fixed_current_A");
      config.absorbed_power = operating.at ("absorbed_power");
      config.relative_tolerance = operating.at ("relative_tolerance");
      config.absolute_tolerance = operating.at ("absolute_tolerance");
      if (settings.contains ("maximum_iterations"))
        config.maximum_iterations = settings.at ("maximum_iterations");
      if (settings.contains ("maximum_iterations_per_pass"))
        config.maximum_iterations_per_pass = settings.at ("maximum_iterations_per_pass");
      if (settings.contains ("krylov_dimension"))
        config.krylov_dimension = settings.at ("krylov_dimension");
      if (settings.contains ("amg_aggressive_levels"))
        config.amg_aggressive_levels = settings.at ("amg_aggressive_levels");
      config.power_integration = flux::PowerIntegration::TaggedElements;
      config.plasma_attributes = { 1 };
      config.excitation = mode == "current" ? flux::ExcitationMode::FixedCurrent
                                            : flux::ExcitationMode::FixedAbsorbedPower;
      flux::AxisymmetricSolver solver (mesh, config);
      solver.UpdateConductivity (material);
      const auto report = solver.Solve ();
      if (!rank)
        Write (output + "/" + mode + "-linear-solve.json",
               { { "converged", report.converged },
                 { "iterations", report.iterations },
                 { "maximum_iterations", config.maximum_iterations },
                 { "maximum_iterations_per_pass", config.maximum_iterations_per_pass },
                 { "krylov_dimension", config.krylov_dimension },
                 { "amg_aggressive_levels", config.amg_aggressive_levels
                     ? Json (*config.amg_aggressive_levels) : Json (nullptr) },
                 { "relative_residual", report.relative_residual },
                 { "residual_target", report.residual_target },
                 { "linear_correction_solves", report.linear_correction_solves },
                 { "uncompensated_absolute_residual", report.uncompensated_absolute_residual },
                 { "uncompensated_relative_residual", report.uncompensated_relative_residual },
                 { "absolute_residual", report.absolute_residual },
                 { "relative_tolerance", config.relative_tolerance },
                 { "absolute_tolerance", config.absolute_tolerance } });
      Require (report.converged, "Snapshot EM linear solve failed to converge");
      mfem::Array<int> selected;
      for (int e = 0; e < mesh.GetNE (); ++e)
        if (mesh.GetAttribute (e) == 1)
          {
            selected.Append (e);
          }
      const auto integrals
          = solver.IntegrateVolumeSources (std::vector<int> (selected.begin (), selected.end ()),
                                           settings.at ("source_quadrature_order"));
      double local_power = 0., power = 0., local_position = 0., position = 0.;
      for (const auto &cell : integrals)
        {
          local_power += cell.heating_power;
        }
      MPI_Allreduce (&local_power, &power, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      Require (std::abs (power / report.absorbed_power - 1)
                   < settings.at ("relative_power_budget").get<double> (),
               "Physical source integral differs from reported plasma power");
      if (mode == "power")
        Require (std::abs (power / config.absorbed_power - 1)
                     < settings.at ("relative_power_budget").get<double> (),
                 "Snapshot EM missed target deposited power");
      std::vector<std::array<double, 14>> samples;
      double local_material[2] = { 0., 0. }, global_material[2];
      for (const auto &probe : probes)
        {
          const int global = probe.at ("element"), e = global_to_local.at (global);
          if (e < 0)
            {
              continue;
            }
          Require (mesh.GetAttribute (e) == 1, "A material probe left the plasma region");
          mfem::IntegrationPoint ip;
          ip.Set2w (probe.at ("xi"), probe.at ("eta"), 1.);
          mfem::Vector x (2), br (2), bi (2);
          mesh.GetElementTransformation (e)->Transform (ip, x);
          local_position
              = std::max ({ local_position, std::abs (x[0] - probe.at ("z").get<double> ()),
                            std::abs (x[1] - probe.at ("r").get<double> ()) });
          const double weight = probe.at ("weight"), expected_sigma = material.Value (x[0], x[1]),
                       actual_sigma = solver.ElementConductivity ().GetValue (e, ip);
          local_material[0] += weight * std::pow (actual_sigma - expected_sigma, 2);
          local_material[1] += weight * expected_sigma * expected_sigma;
          solver.MagneticFieldReal ().GetVectorValue (e, ip, br);
          solver.MagneticFieldImaginary ().GetVectorValue (e, ip, bi);
          const auto rates = solver.EvaluateVolumeSources (e, ip);
          samples.push_back ({ probe.at ("source_cell"), probe.at ("point"), x[0], x[1], weight,
                               solver.ElectricField ().real ().GetValue (e, ip),
                               solver.ElectricField ().imag ().GetValue (e, ip), br[0], br[1],
                               bi[0], bi[1], rates.joule_heating, rates.axial_force,
                               rates.radial_force });
        }
      MPI_Allreduce (&local_position, &position, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      MPI_Allreduce (local_material, global_material, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      Require (position <= settings.at ("physical_sample_match_m").get<double> (),
               "Mapped physical probes moved");
      const double material_error = std::sqrt (global_material[0] / global_material[1]);
      if (mode == "current")
        {
          current_samples = samples;
          current_power = power;
        }
      double local_scale = 0., scale = 0.;
      if (mode == "power")
        {
          const double amplitude = report.coil_current / config.reference_current;
          Require (samples.size () == current_samples.size (),
                   "Scaling changed local sample count");
          for (std::size_t i = 0; i < samples.size (); ++i)
            for (int c = 5; c < 14; ++c)
              {
                const double expected
                    = current_samples[i][c] * (c < 11 ? amplitude : amplitude * amplitude);
                local_scale = std::max (local_scale, std::abs (samples[i][c] - expected)
                                                         / (1 + std::abs (expected)));
              }
          local_scale = std::max (local_scale,
                                  std::abs (power / (current_power * amplitude * amplitude) - 1));
        }
      MPI_Allreduce (&local_scale, &scale, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      Require (scale < settings.at ("relative_amplitude_scaling").get<double> (),
               "Field/source amplitude scaling failed");
      const std::uint16_t endian = 1;
      const Json header
          = { { "format_version", 1 },
              { "rows", samples.size () },
              { "dtype", *reinterpret_cast<const unsigned char *> (&endian) ? "<f8" : ">f8" },
              { "columns",
                { "element", "point", "z", "r", "weight", "Er", "Ei", "Bzr", "Brr", "Bzi", "Bri",
                  "Q", "fz", "fr" } } };
      std::ofstream stream (output + "/" + mode + "-rank-" + std::to_string (rank) + ".samples",
                            std::ios::binary);
      stream << header.dump () << '\n';
      for (const auto &row : samples)
        {
          stream.write (reinterpret_cast<const char *> (row.data ()), sizeof (row));
        }
      Require (bool (stream), "Cannot write physical sample data");
      summary["modes"][mode] = { { "power_W", power },
                                 { "coil_current_A", report.coil_current },
                                 { "iterations", report.iterations },
                                 { "material_projection_L2_error", material_error },
                                 { "position_error_m", position },
                                 { "amplitude_scaling_error", scale } };
    }
  if (!rank)
    {
      Write (output + "/summary.json", summary);
      std::cout << summary.dump (2) << '\n';
    }
}
}
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  mfem::Hypre::Init ();
  mfem::Device device ("cpu");
  try
    {
      if (argc == 2 && std::string (argv[1]) == "--self-test")
        {
          SelfTest ();
          return 0;
        }
      Require (argc >= 2, "Use --prepare INPUT STUDY REFINEMENTS MATERIAL OUTPUT, or --solve "
                          "DIRECTORY STUDY MATERIAL CASE");
      const std::string mode = argv[1];
      if (mode == "--prepare")
        {
          Require (argc == 7, "Invalid prepare arguments");
          Prepare (argv[2], Read (argv[3]), std::stoi (argv[4]), Read (argv[5]), argv[6]);
        }
      else if (mode == "--audit")
        {
          Require (argc == 5, "Use --audit MESH ORIGINAL_MESH OUTPUT_JSON");
          Audit (argv[2], argv[3], argv[4]);
        }
      else
        {
          Require (mode == "--solve" && argc == 6, "Invalid solve arguments");
          Solve (argv[2], Read (argv[3]), Read (argv[4]),
                 Read (argv[5]).at ("runTime").at ("em_coupling"));
        }
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
}
