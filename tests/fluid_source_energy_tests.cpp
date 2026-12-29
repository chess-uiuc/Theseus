// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "sources/Affine.hpp"
#include "sources/ConstantForce.hpp"
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

namespace
{
using namespace Theseus;
using namespace Theseus::Sources;
using State = std::array<double, 4>;
void
Check (bool pass, const char *message)
{
  if (!pass)
    {
      throw std::runtime_error (message);
    }
}
double
Fraction (double actual, double expected)
{
  Check (std::isfinite (actual), "Nonfinite fluid source or energy");
  const double fraction = std::abs (actual - expected) / (1e-10 + 1e-10 * std::abs (expected));
  Check (fraction <= 1, "Fluid source/energy differs from closed expectation");
  return fraction;
}
double
Kinetic (const State &state)
{
  return (state[1] * state[1] + state[2] * state[2]) / (2 * state[0]);
}
void
Case (const std::string &name, double rho, double heat, const std::array<double, 2> &force,
      const std::array<double, 2> &velocity, int steps, std::ofstream &csv)
{
  const nlohmann::json runtime = nlohmann::json::object ();
  const BuildContext context{ 2, 4, true, runtime };
  Registry registry;
  RegisterAffine (registry);
  RegisterConstantForce (registry);
  System sources;
  sources.Add (registry.Create ({ { "type", "affine" }, { "constant", { 0, 0, 0, heat } } }, context));
  sources.Add (
      registry.Create ({ { "type", "constant-force" }, { "force", { force[0], force[1] } } }, context));
  MeshView mesh;
  mesh.elements = 1;
  mesh.dofs = 1;
  mesh.equations = 4;
  mesh.dimension = 2;
  mesh.layout = StateLayout (2, 1);
  mesh.communicator = MPI_COMM_WORLD;
  // Source rates are physical densities; this unrelated quadrature weight must not multiply them.
  mfem::Vector weight (1);
  weight = 7.5;
  mesh.weights = weight.Read ();
  sources.Initialize (mesh);
  State initial{ rho, rho * velocity[0], rho * velocity[1], 0 };
  initial[3] = 100 + Kinetic (initial);
  State state = initial;
  mfem::Vector stage_state (4), rhs (4);
  const auto rate = [&] (const State &input, double time)
    {
      auto *values = stage_state.HostWrite ();
      for (int q = 0; q < 4; ++q)
        {
          values[q] = input[q];
        }
      rhs = 0.0;
      sources.AddStage (Stage{ time, 1.0 / steps, stage_state.Read () }, rhs.ReadWrite ());
      State result{};
      for (int q = 0; q < 4; ++q)
        {
          result[q] = rhs.HostRead ()[q];
        }
      Fraction (result[0], 0);
      Fraction (result[1], force[0]);
      Fraction (result[2], force[1]);
      Fraction (result[3], heat + (force[0] * input[1] + force[1] * input[2]) / rho);
      return result;
    };
  for (int step = 0; step <= steps; ++step)
    {
      const double time = double (step) / steps;
      State exact{ rho, initial[1] + force[0] * time, initial[2] + force[1] * time, 0 };
      const double exact_internal = 100 + heat * time;
      exact[3] = exact_internal + Kinetic (exact);
      double error = 0;
      for (int q = 0; q < 4; ++q)
        {
          error = std::max (error, Fraction (state[q], exact[q]));
        }
      const double internal = state[3] - Kinetic (state);
      error = std::max (error, Fraction (internal, exact_internal));
      if (heat == 0)
        {
          Fraction (internal, 100);
        }
      Check (state[0] == rho, "Heat/force sources changed density");
      csv << name << ',' << rho << ',' << steps << ',' << time << ',' << heat << ',' << state[1] << ','
          << exact[1] << ',' << state[2] << ',' << exact[2] << ',' << internal << ',' << exact_internal
          << ',' << Kinetic (state) << ',' << Kinetic (exact) << ',' << state[3] << ',' << exact[3]
          << ',' << error << '\n';
      if (step == steps)
        {
          break;
        }
      const double dt = 1.0 / steps;
      const auto k1 = rate (state, time);
      State stage{};
      for (int q = 0; q < 4; ++q)
        {
          stage[q] = state[q] + .5 * dt * k1[q];
        }
      const auto k2 = rate (stage, time + .5 * dt);
      for (int q = 0; q < 4; ++q)
        {
          stage[q] = state[q] + .5 * dt * k2[q];
        }
      const auto k3 = rate (stage, time + .5 * dt);
      for (int q = 0; q < 4; ++q)
        {
          stage[q] = state[q] + dt * k3[q];
        }
      const auto k4 = rate (stage, time + dt);
      for (int q = 0; q < 4; ++q)
        {
          state[q] += dt * (k1[q] + 2 * k2[q] + 2 * k3[q] + k4[q]) / 6;
        }
    }
}
}
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  try
    {
      const std::string backend = argc > 1 ? argv[1] : "cpu";
      mfem::Device device (backend.c_str ());
      if (backend == "cuda")
        {
          Check (mfem::Device::Allows (mfem::Backend::CUDA), "CUDA backend was not selected");
        }
      std::ofstream csv ("fluid-source-energy.csv");
      Check (bool (csv), "Cannot write fluid energy evidence");
      csv << std::setprecision (17)
          << "case,rho,steps,time,heat_rate,momentum_z,expected_momentum_z,momentum_r,expected_momentum_"
             "r,internal,expected_internal,kinetic,expected_kinetic,total,expected_total,error_"
             "fraction\n";
      for (double rho : { .5, 1.3, 2.0 })
        {
          for (int steps : { 1, 3, 4, 10, 16, 64 })
            {
              Case ("heat_only", rho, 3, { 0, 0 }, { 2, -1 }, steps, csv);
              Case ("force_only", rho, 0, { 2, -1 }, { 0, 0 }, steps, csv);
              Case ("combined_aligned", rho, 3, { 2, -1 }, { 4, -2 }, steps, csv);
              Case ("combined_opposed", rho, 3, { 2, -1 }, { -4, 2 }, steps, csv);
              Case ("combined_orthogonal", rho, 3, { 2, -1 }, { 1, 2 }, steps, csv);
            }
        }
      std::cout << "Fluid heat/force energy rates and histories pass\n";
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      return 1;
    }
  return 0;
}
