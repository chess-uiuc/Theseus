// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "sources/ElectromagneticPower.hpp"
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
namespace
{
using namespace Theseus;
using namespace Theseus::Sources;
using State = std::array<double, 4>;
void
Check (bool value, const char *message)
{
  if (!value)
    {
      throw std::runtime_error (message);
    }
}
double
Near (double actual, double expected)
{
  const double fraction = std::abs (actual - expected) / (1e-10 + 1e-10 * std::abs (expected));
  Check (std::isfinite (actual) && fraction <= 1,
         "EM power source differs from declared energy/momentum contract");
  return fraction;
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
  Check (rejected, "Invalid EM source lifecycle accepted");
}
MeshView
Mesh (int elements, int dofs, int equations = 4)
{
  MeshView m;
  m.elements = elements;
  m.dofs = dofs;
  m.equations = equations;
  m.dimension = 2;
  m.layout = StateLayout (2, 1, equations - 4);
  return m;
}
void
LayoutAndLifetime ()
{
  ElectromagneticPowerSource source;
  mfem::Vector values (18), rhs (36);
  Reject ([&] { source.Update (values); });
  Reject ([&] { source.Add ({}, rhs.ReadWrite ()); });
  source.Initialize (Mesh (2, 3, 6));
  for (int e = 0; e < 2; ++e)
    {
      for (int c = 0; c < 3; ++c)
        {
          for (int n = 0; n < 3; ++n)
            {
              values[(e * 3 + c) * 3 + n] = 10 * e + 2 * c + .25 * n;
            }
        }
    }
  source.Update (values);
  const auto saved = values;
  values = -999;
  rhs = 1.5;
  source.Add ({}, rhs.ReadWrite ());
  for (int e = 0; e < 2; ++e)
    {
      for (int q = 0; q < 6; ++q)
        {
          for (int n = 0; n < 3; ++n)
            {
              const int component = q == 3 ? 0 : q == 1 ? 1 : q == 2 ? 2 : -1;
              const double expected = 1.5 + (component >= 0 ? saved[(e * 3 + component) * 3 + n] : 0);
              Check (rhs.HostRead ()[(e * 6 + q) * 3 + n] == expected,
                     "EM source changed wrong node/component or retained input alias");
            }
        }
    }
  auto invalid = saved;
  invalid.HostReadWrite ()[0] = std::numeric_limits<double>::quiet_NaN ();
  Reject ([&] { source.Update (invalid); });
  Check (!source.Ready (), "Rejected update retained ready state");
  Reject ([&] { source.Add ({}, rhs.ReadWrite ()); });
  mfem::Vector short_packet (1);
  Reject ([&] { source.Update (short_packet); });
  source.Update (saved);
  source.Invalidate ();
  Reject ([&] { source.Add ({}, rhs.ReadWrite ()); });
  source.Update (saved);
  source.Initialize (Mesh (2, 3, 6));
  Check (!source.Ready (), "Reinitialize retained data readiness");
  source.Update (saved);
  values = 0.0;
  source.Update (values);
  rhs = 1.5;
  source.Add ({}, rhs.ReadWrite ());
  for (int i = 0; i < rhs.Size (); ++i)
    {
      Check (rhs.HostRead ()[i] == 1.5, "Zero EM rates changed the receiver");
    }
  values = -2;
  source.Update (values);
  rhs = 0.0;
  source.Add ({}, rhs.ReadWrite ());
  for (int e = 0; e < 2; ++e)
    {
      for (int q = 0; q < 6; ++q)
        {
          for (int n = 0; n < 3; ++n)
            {
              Check (rhs.HostRead ()[(e * 6 + q) * 3 + n] == ((q == 1 || q == 2 || q == 3) ? -2 : 0),
                     "Signed power/force was clipped");
            }
        }
    }
  Reject ([&] { source.Add ({}, nullptr); });
  auto malformed = Mesh (1, 1);
  malformed.layout.eq_energy = malformed.layout.eq_mom[0];
  Reject ([&] { source.Initialize (malformed); });
  Check (!source.Ready (), "Invalid layout retained readiness");
  mfem::Array<int> attributes (2), marker (2);
  attributes[0] = 1;
  attributes[1] = 2;
  marker[0] = 0;
  marker[1] = 1;
  auto masked = Mesh (2, 3, 6);
  masked.element_attributes = attributes.Read ();
  masked.attribute_marker = marker.Read ();
  source.Initialize (masked);
  source.Update (saved);
  rhs = 0.0;
  source.Add ({}, rhs.ReadWrite ());
  for (int e = 0; e < 2; ++e)
    {
      for (int q = 0; q < 6; ++q)
        {
          for (int n = 0; n < 3; ++n)
            {
              const int c = q == 3 ? 0 : q == 1 ? 1 : q == 2 ? 2 : -1;
              const double expected = e == 1 && c >= 0 ? saved[(e * 3 + c) * 3 + n] : 0;
              Check (rhs.HostRead ()[(e * 6 + q) * 3 + n] == expected,
                     "EM source ignored the standard element-attribute marker");
            }
        }
    }
  masked.element_attributes = nullptr;
  Reject ([&] { source.Initialize (masked); });
  source.Initialize (Mesh (0, 3));
  mfem::Vector empty;
  source.Update (empty);
  source.Add ({}, nullptr);
  auto empty_masked = Mesh (0, 3);
  empty_masked.attribute_marker = marker.Read ();
  source.Initialize (empty_masked);
  source.Update (empty);
  source.Add ({}, nullptr);
  System system;
  auto owned = std::make_unique<ElectromagneticPowerSource> ();
  auto *receiver = owned.get ();
  system.Add (std::move (owned));
  system.Initialize (empty_masked);
  receiver->Update (empty);
  system.AddStage ({}, nullptr);
  empty_masked.elements = 1;
  Reject ([&] { system.Initialize (empty_masked); });
  Reject ([&] { source.Initialize (Mesh (1, 0)); });
  Check (!source.Ready (), "Invalid initialize retained ready state");
}
void
CompactScatter ()
{
  std::ofstream csv ("compact-source-scatter.csv");
  Check (bool (csv), "Cannot write compact scatter measurements");
  csv << std::setprecision (17)
      << "update,dofs,fluid_cells,overlap_cells,compact_values,held_values,rate_error,rhs_error\n";
  const std::vector<std::vector<int>> maps
      = { { 3, 1 }, { 3, 1 }, { 4, 0 }, { 0, 4 }, {}, { 1 }, { 1 } };
  for (int dofs : { 1, 4, 16 })
    {
      ElectromagneticPowerSource source, reference;
      source.Initialize (Mesh (5, dofs, 6));
      reference.Initialize (Mesh (5, dofs, 6));
      mfem::Vector initial (5 * 3 * dofs);
      initial = 17.0;
      source.Update (initial);
      for (int update = 0; update < static_cast<int> (maps.size ()); ++update)
        {
          if (update == 6)
            {
              // Same shape/map after reinitialization must rebuild valid storage.
              source.Initialize (Mesh (5, dofs, 6));
            }
          auto elements = maps[update];
          mfem::Vector packet (elements.size () * 3 * dofs), expected (5 * 3 * dofs);
          expected = 0.0;
          for (int cell = 0; cell < static_cast<int> (elements.size ()); ++cell)
            {
              for (int component = 0; component < 3; ++component)
                {
                  for (int node = 0; node < dofs; ++node)
                    {
                      const double value = (update % 2 ? -1 : 1)
                                           * (1 + 16 * cell + 4 * component + .25 * node);
                      packet[(cell * 3 + component) * dofs + node] = value;
                      expected[(elements[cell] * 3 + component) * dofs + node] = value;
                    }
                }
            }
          source.UpdateCompact (elements, packet);
          Check (source.Ready (), "Valid compact scatter did not publish source readiness");
          // The held generation must own values and map, independent of caller storage.
          packet = -999.0;
          std::fill (elements.begin (), elements.end (), -1);
          mfem::Vector actual;
          source.CopyRates (actual);
          const auto *held = actual.HostRead ();
          double rate_error = 0;
          for (int i = 0; i < expected.Size (); ++i)
            {
              rate_error = std::max (rate_error, std::abs (held[i] - expected[i]));
              Check (held[i] == expected[i], "Compact scatter changed a held rate or left stale cells");
            }
          reference.Update (expected);
          mfem::Vector rhs (5 * 6 * dofs), reference_rhs (rhs.Size ());
          rhs.UseDevice (true);
          reference_rhs.UseDevice (true);
          rhs = 1.5;
          reference_rhs = 1.5;
          source.Add ({}, rhs.ReadWrite ());
          reference.Add ({}, reference_rhs.ReadWrite ());
          const auto *computed = rhs.HostRead ();
          const auto *dense = reference_rhs.HostRead ();
          double rhs_error = 0;
          for (int element = 0; element < 5; ++element)
            {
              for (int equation = 0; equation < 6; ++equation)
                {
                  for (int node = 0; node < dofs; ++node)
                    {
                      const int i = (element * 6 + equation) * dofs + node;
                      const int component = equation == 3 ? 0 : equation == 1 ? 1 : equation == 2 ? 2 : -1;
                      const double exact = 1.5 + (component < 0 ? 0 : expected[(element * 3 + component) * dofs + node]);
                      rhs_error = std::max (rhs_error, std::abs (computed[i] - dense[i]));
                      Check (computed[i] == dense[i] && computed[i] == exact,
                             "Compact source RHS differs from dense/analytic component values");
                    }
                }
            }
          csv << update << ',' << dofs << ",5," << maps[update].size () << ','
              << maps[update].size () * 3 * dofs << ',' << expected.Size () << ','
              << rate_error << ',' << rhs_error << '\n';
        }
      mfem::Vector valid (3 * dofs);
      valid = 2.0;
      auto reject_update = [&](const std::vector<int> &elements, const mfem::Vector &packet)
        {
          source.UpdateCompact ({ 1 }, valid);
          Reject ([&] { source.UpdateCompact (elements, packet); });
          Check (!source.Ready (), "Invalid compact update retained source readiness");
          mfem::Vector rhs (5 * 6 * dofs);
          Reject ([&] { source.Add ({}, rhs.ReadWrite ()); });
        };
      mfem::Vector short_packet (1), duplicate_packet (6 * dofs);
      short_packet = 0.0;
      duplicate_packet = 0.0;
      reject_update ({ 1 }, short_packet);
      reject_update ({ 5 }, valid);
      reject_update ({ -1 }, valid);
      reject_update ({ 1, 1 }, duplicate_packet);
      mfem::Vector nonfinite (valid);
      nonfinite[0] = std::numeric_limits<double>::infinity ();
      reject_update ({ 1 }, nonfinite);
      source.UpdateCompact ({ 1 }, valid);
      Check (source.Ready (), "Correct compact retry did not recover");
      source.Initialize (Mesh (0, dofs, 6));
      mfem::Vector empty;
      source.UpdateCompact ({}, empty);
      source.Add ({}, nullptr);
      Check (source.Ready (), "Empty fluid rank rejected an empty compact packet");
    }
}
double
Kinetic (const State &u)
{
  return (u[1] * u[1] + u[2] * u[2]) / (2 * u[0]);
}
void
Parcel (double rho, double uz, int steps, std::ofstream &csv)
{
  constexpr double power = 20, fz = 2, fr = -1;
  ElectromagneticPowerSource source;
  source.Initialize (Mesh (1, 1));
  mfem::Vector values (3), rhs (4);
  values[0] = power;
  values[1] = fz;
  values[2] = fr;
  source.Update (values);
  const State initial{ rho, rho * uz, -rho, 100 + .5 * rho * (uz * uz + 1) };
  State state = initial;
  const auto rate = [&] (const State &u, double time)
    {
      rhs = 0.0;
      source.Add (Stage{ time, 1.0 / steps, u.data () }, rhs.ReadWrite ());
      State result;
      for (int q = 0; q < 4; ++q)
        {
          result[q] = rhs.HostRead ()[q];
        }
      Near (result[0], 0);
      Near (result[1], fz);
      Near (result[2], fr);
      Near (result[3], power);
      return result;
    };
  for (int step = 0; step <= steps; ++step)
    {
      const double t = double (step) / steps;
      State expected{ rho, initial[1] + fz * t, initial[2] + fr * t, initial[3] + power * t };
      double fraction = 0;
      for (int q = 0; q < 4; ++q)
        {
          fraction = std::max (fraction, Near (state[q], expected[q]));
        }
      const double internal = state[3] - Kinetic (state),
                   exact_internal = expected[3] - Kinetic (expected);
      fraction = std::max (fraction, Near (internal, exact_internal));
      const double mechanical = (fz * state[1] + fr * state[2]) / rho;
      csv << rho << ',' << uz << ',' << steps << ',' << t << ',' << state[3] << ',' << expected[3] << ','
          << internal << ',' << exact_internal << ',' << Kinetic (state) << ',' << Kinetic (expected)
          << ',' << power << ',' << mechanical << ',' << power - mechanical << ',' << fraction << '\n';
      if (step == steps)
        {
          break;
        }
      const double dt = 1.0 / steps;
      const auto a = rate (state, t);
      State u;
      for (int q = 0; q < 4; ++q)
        {
          u[q] = state[q] + .5 * dt * a[q];
        }
      const auto b = rate (u, t + .5 * dt);
      for (int q = 0; q < 4; ++q)
        {
          u[q] = state[q] + .5 * dt * b[q];
        }
      const auto c = rate (u, t + .5 * dt);
      for (int q = 0; q < 4; ++q)
        {
          u[q] = state[q] + dt * c[q];
        }
      const auto d = rate (u, t + dt);
      for (int q = 0; q < 4; ++q)
        {
          state[q] += dt * (a[q] + 2 * b[q] + 2 * c[q] + d[q]) / 6;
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
          Check (mfem::Device::Allows (mfem::Backend::CUDA), "CUDA backend not selected");
        }
      LayoutAndLifetime ();
      CompactScatter ();
      std::ofstream csv ("em-power-parcel.csv");
      Check (bool (csv), "Cannot write EM source histories");
      csv << std::setprecision (17)
          << "rho,initial_uz,steps,time,total,expected_total,internal,expected_internal,kinetic,"
             "expected_kinetic,electrical_power,mechanical_power,net_internal_rate,error_fraction\n";
      for (double rho : { .5, 1.3, 2.0 })
        {
          for (double velocity : { -4.0, 0.0, 4.0, 10.0 })
            {
              for (int steps : { 1, 3, 16, 64 })
                {
                  Parcel (rho, velocity, steps, csv);
                }
            }
        }
      std::cout << "Electrical power, momentum, internal energy and packet lifecycle checks pass\n";
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      return 1;
    }
  return 0;
}
