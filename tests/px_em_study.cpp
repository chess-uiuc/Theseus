// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/SharedFluidMesh.hpp"
#include "flux/SharedMeshSourceProjection.hpp"
#include "json.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace
{
using Json = nlohmann::json;
constexpr double pi = 3.14159265358979323846;
void
Check (bool pass, const char *message)
{
  int local = pass, global = 0;
  MPI_Allreduce (&local, &global, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  if (!global)
    {
      throw std::runtime_error (message);
    }
}
Json
Read (const std::string &path)
{
  std::ifstream stream (path);
  Json value;
  stream >> value;
  return value;
}
class Material : public mfem::Coefficient
{
  std::vector<double> values;

public:
  Material (mfem::ParSubMesh &fluid, const Json &profile)
  {
    const auto axial = profile.at ("active_axial_interval_m").get<std::array<double, 2>> ();
    const double radius = profile.at ("active_radius_m"),
                 sigma = profile.at ("conductivity_S_per_m");
    for (int e = 0; e < fluid.GetNE (); ++e)
      {
        mfem::Vector x (2);
        fluid.GetElementCenter (e, x);
        values.push_back (x[0] >= axial[0] && x[0] <= axial[1] && x[1] < radius ? sigma : 0.);
      }
  }
  double
  Eval (mfem::ElementTransformation &t, const mfem::IntegrationPoint &) override
  {
    return values.at (t.ElementNo);
  }
  bool
  Active (int e) const
  {
    return values[e] > 0;
  }
};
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
      Check (argc == 6,
             "Use px_em_study ROOT ORIGINAL_FLUID CASE_JSON STUDY_JSON OUTPUT_DIRECTORY");
      mfem::Mesh serial (argv[1], 1, 1, true), original (argv[2], 1, 1, true);
      const auto operating = Read (argv[3]).at ("runTime").at ("em_coupling");
      const auto study = Read (argv[4]);
      const auto &accept = study.at ("acceptance");
      mfem::Array<int> partition (serial.GetNE ());
      std::vector<int> global_ids;
      for (int e = 0; e < serial.GetNE (); ++e)
        {
          mfem::Vector x (2);
          serial.GetElementCenter (e, x);
          partition[e] = ranks == 1 ? 0 : int (x[0] >= -.25);
          if (partition[e] == rank)
            {
              global_ids.push_back (e);
            }
        }
      auto root = std::make_shared<mfem::ParMesh> (MPI_COMM_WORLD, serial, partition.GetData ());
      auto owner = Theseus::Coupling::SharedFluidMesh::Create (root, { 1, 2 }, "", { 1, 3 });
      auto &fluid = owner->Fluid ();
      auto &em = dynamic_cast<mfem::ParSubMesh &> (owner->EM ());
      Material material (fluid, study.at ("profile"));
      mfem::ConstantCoefficient exterior (0);
      std::vector<int> fluid_to_em (fluid.GetNE (), -1), root_to_em (root->GetNE (), -1);
      for (int e = 0; e < em.GetNE (); ++e)
        {
          root_to_em[em.GetParentElementIDMap ()[e]] = e;
        }
      int local_active = 0, global_active = 0, expected_active = 0;
      const auto axial
          = study.at ("profile").at ("active_axial_interval_m").get<std::array<double, 2>> ();
      const double radius = study.at ("profile").at ("active_radius_m");
      for (int e = 0; e < original.GetNE (); ++e)
        {
          mfem::Vector x (2);
          original.GetElementCenter (e, x);
          expected_active += x[0] >= axial[0] && x[0] <= axial[1] && x[1] < radius;
        }
      bool support = true;
      for (int e = 0; e < fluid.GetNE (); ++e)
        {
          fluid_to_em[e] = root_to_em[fluid.GetParentElementIDMap ()[e]];
          if (material.Active (e))
            {
              ++local_active;
              support = support && fluid_to_em[e] >= 0;
            }
        }
      MPI_Allreduce (&local_active, &global_active, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      Check (support && global_active == expected_active,
             "Changing the EM domain changed the conducting material support");
      const auto output = std::filesystem::path (argv[5]);
      std::filesystem::create_directories (output);
      Json summary = { { "solve_checks", "PASS" },
                       { "ranks", ranks },
                       { "active_fluid_cells", global_active },
                       { "configured_power_W", operating.at ("absorbed_power") },
                       { "configured_current_A", study.at ("fixed_current_A") },
                       { "profile", study.at ("profile") },
                       { "modes", Json::object () } };
      const int receiver_order = study.at ("receiver_order"),
                quadrature = study.at ("source_quadrature_order");
      const auto &rule = mfem::IntRules.Get (mfem::Geometry::SQUARE,
                                             study.at ("sample_quadrature_order").get<int> ());
      const std::vector<std::string> columns
          = { "element", "point", "z",   "r",   "weight", "Er", "Ei",
              "Bzr",     "Brr",   "Bzi", "Bri", "Q",      "fz", "fr" };
      std::vector<std::array<double, 14>> current_samples;
      double current_power = 0;
      for (const std::string mode : { "current", "power" })
        {
          flux::AxisymmetricConfiguration config;
          config.order = operating.at ("order");
          config.frequency = operating.at ("frequency");
          config.coil_radius = operating.at ("coil_radius");
          config.coil_positions = operating.at ("coil_positions").get<std::vector<double>> ();
          config.reference_current = study.at ("fixed_current_A");
          config.absorbed_power = operating.at ("absorbed_power");
          config.relative_tolerance = operating.at ("relative_tolerance");
          config.absolute_tolerance = operating.at ("absolute_tolerance");
          config.power_integration = flux::PowerIntegration::TaggedElements;
          config.plasma_attributes = { 1 };
          config.excitation = mode == "current" ? flux::ExcitationMode::FixedCurrent
                                                : flux::ExcitationMode::FixedAbsorbedPower;
          flux::AxisymmetricSolver solver (em, config);
          flux::SharedMeshSourceProjection maps (em, fluid, { receiver_order, quadrature });
          maps.TransferConductivity (solver, material, exterior);
          const auto report = solver.Solve ();
          Check (report.converged, "PX EM study solve did not converge");
          maps.Update (solver);
          const auto packet = maps.Snapshot ();
          double local_power = 0, power = 0, outside = 0, global_outside = 0;
          for (const auto &cell : packet.cells)
            for (int n = 0; n < cell.values.Height (); ++n)
              {
                local_power += cell.physical_weights[n] * cell.values (n, 0);
                if (!material.Active (cell.fluid_element))
                  for (int c = 0; c < 3; ++c)
                    {
                      outside = std::max (outside, std::abs (cell.values (n, c)));
                    }
              }
          MPI_Allreduce (&local_power, &power, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
          MPI_Allreduce (&outside, &global_outside, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
          const double power_limit = accept.at ("relative_power_budget");
          Check (global_outside == 0 && std::abs (power / report.absorbed_power - 1) < power_limit,
                 "Study source delivery failed its power/support requirement");
          if (mode == "power")
            {
              Check (std::abs (power / config.absorbed_power - 1) < power_limit,
                     "Fixed-power study missed its configured target");
            }
          std::vector<std::array<double, 14>> samples;
          double position_error = 0;
          for (int e = 0; e < fluid.GetNE (); ++e)
            {
              if (!material.Active (e))
                {
                  continue;
                }
              const int parent = fluid.GetParentElementIDMap ()[e], source = global_ids[parent],
                        donor = fluid_to_em[e];
              for (int q = 0; q < rule.GetNPoints (); ++q)
                {
                  const auto &ip = rule.IntPoint (q);
                  mfem::Vector x (2), expected (2), br (2), bi (2);
                  auto *t = em.GetElementTransformation (donor);
                  t->SetIntPoint (&ip);
                  t->Transform (ip, x);
                  original.GetElementTransformation (source)->Transform (ip, expected);
                  expected -= x;
                  position_error = std::max (position_error, expected.Normlinf ());
                  const double weight = ip.weight * t->Weight () * 2 * pi * x[1];
                  const double er = solver.ElectricField ().real ().GetValue (donor, ip),
                               ei = solver.ElectricField ().imag ().GetValue (donor, ip);
                  solver.MagneticFieldReal ().GetVectorValue (donor, ip, br);
                  solver.MagneticFieldImaginary ().GetVectorValue (donor, ip, bi);
                  const auto rates = solver.EvaluateVolumeSources (donor, ip);
                  samples.push_back ({ double (source), double (q), x[0], x[1], weight, er, ei,
                                       br[0], br[1], bi[0], bi[1], rates.joule_heating,
                                       rates.axial_force, rates.radial_force });
                }
            }
          double global_position = 0;
          MPI_Allreduce (&position_error, &global_position, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
          Check (global_position < accept.at ("physical_sample_match_m").get<double> (),
                 "EM study samples moved between physical fluid cells");
          double scaling = 0, global_scaling = 0;
          if (mode == "current")
            {
              current_samples = samples;
              current_power = power;
            }
          else
            {
              const double amplitude = report.coil_current / config.reference_current;
              Check (samples.size () == current_samples.size (),
                     "Amplitude comparison changed sample count");
              for (std::size_t i = 0; i < samples.size (); ++i)
                for (int c = 5; c < 14; ++c)
                  {
                    const double factor = c < 11 ? amplitude : amplitude * amplitude;
                    const double expected = current_samples[i][c] * factor;
                    scaling = std::max (scaling, std::abs (samples[i][c] - expected)
                                                     / (1 + std::abs (expected)));
                  }
              MPI_Allreduce (&scaling, &global_scaling, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
              Check (global_scaling < accept.at ("relative_amplitude_scaling").get<double> (),
                     "Fixed-current/fixed-power sample scaling is incorrect");
              Check (std::abs (power / (current_power * amplitude * amplitude) - 1) < power_limit,
                     "I-squared power scaling is incorrect");
            }
          const auto path = output / (mode + "-rank-" + std::to_string (rank) + ".samples");
          std::ofstream stream (path, std::ios::binary);
          const std::uint16_t endian = 1;
          const std::string dtype
              = *reinterpret_cast<const unsigned char *> (&endian) ? "<f8" : ">f8";
          stream << Json ({ { "format_version", 1 },
                            { "columns", columns },
                            { "rows", samples.size () },
                            { "dtype", dtype } })
                        .dump ()
                 << '\n';
          for (const auto &row : samples)
            {
              stream.write (reinterpret_cast<const char *> (row.data ()), sizeof (row));
            }
          stream.close ();
          Check (bool (stream), "Could not write study samples");
          summary["modes"][mode] = { { "power_W", power },
                                     { "coil_current_A", report.coil_current },
                                     { "iterations", report.iterations },
                                     { "maximum_inactive_source", global_outside },
                                     { "sample_position_error_m", global_position },
                                     { "amplitude_scaling_error", global_scaling } };
        }
      bool summary_written = true;
      if (!rank)
        {
          std::ofstream stream (output / "summary.json");
          stream << std::setw (2) << summary << '\n';
          stream.close ();
          summary_written = bool (stream);
          std::cout << summary.dump (2) << '\n';
        }
      Check (summary_written, "Could not write study summary");
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
}
