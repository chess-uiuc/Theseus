// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/FluxExchange.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
namespace
{
using namespace Theseus;
void
Check (bool ok, const char *message)
{
  if (!ok)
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
  Check (rejected, "Exchange accepted invalid schedule, source or material");
}
class Material final : public mfem::Coefficient
{
public:
  double value = 5;
  bool invalid = false;
  int evaluations = 0;
  double
  Eval (mfem::ElementTransformation &, const mfem::IntegrationPoint &) override
  {
    ++evaluations;
    return invalid ? std::numeric_limits<double>::quiet_NaN () : value;
  }
};
double
Power (const flux::SourceProjectionSnapshot &snapshot)
{
  double local = 0, global = 0;
  for (const auto &cell : snapshot.cells)
    for (int n = 0; n < cell.values.Height (); ++n)
      {
        local += cell.physical_weights[n] * cell.values (n, 0);
      }
  MPI_Allreduce (&local, &global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return global;
}
void
InvalidState (Coupling::FluxExchange &exchange, Sources::ElectromagneticPowerSource &source,
              std::uint64_t count, double next)
{
  Check (!exchange.Ready (), "Failed refresh left published exchange ready");
  Check (!source.Ready (), "Failed collective refresh left fluid source active");
  mfem::Vector rhs (source.Elements () * 4 * source.Dofs ());
  Reject ([&] { source.Add ({}, rhs.ReadWrite ()); });
  Check (exchange.RefreshCount () == count && exchange.NextRefreshTime () == next,
         "Failed refresh advanced clock");
  Reject ([&] { exchange.Snapshot (); });
  Reject ([&] { exchange.LastReport (); });
  Reject ([&] { exchange.Solver ().ElectricField (); });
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
      auto serial = mfem::Mesh::MakeCartesian2D (4, 4, mfem::Element::QUADRILATERAL, true, .05, .01);
      for (int v = 0; v < serial.GetNV (); ++v)
        {
          serial.GetVertex (v)[1] += .01;
        }
      mfem::ParMesh parent (MPI_COMM_WORLD, serial);
      mfem::Array<int> attrs (1);
      attrs[0] = 1;
      auto fluid = mfem::ParSubMesh::CreateFromDomain (parent, attrs);
      Sources::ElectromagneticPowerSource source;
      Sources::MeshView mesh;
      mesh.elements = fluid.GetNE ();
      mesh.dofs = 9;
      mesh.equations = 4;
      mesh.dimension = 2;
      mesh.layout = StateLayout (2, 1);
      mesh.communicator = parent.GetComm ();
      source.Initialize (mesh);
      flux::AxisymmetricConfiguration config;
      config.order = 3;
      config.frequency = 450000;
      config.relative_tolerance = 1e-12;
      config.absolute_tolerance = 1e-12;
      config.power_integration = flux::PowerIntegration::TaggedElements;
      config.plasma_attributes = { 1 };
      config.coil_radius = .0175;
      config.coil_positions = { .025 };
      config.absorbed_power = .05;
      Reject ([&] { Coupling::FluxExchange bad (parent, fluid, config, { 2, 16 }, source, 0, 0); });
      if (ranks > 1)
        {
          Reject (
              [&]
                {
                  Coupling::FluxExchange bad (parent, fluid, config, { 2, 16 }, source, 0,
                                              rank ? .2 : .1);
                });
        }
      {
        auto limited = config;
        limited.maximum_iterations = 1;
        limited.relative_tolerance = 1e-14;
        limited.absolute_tolerance = 0;
        Coupling::FluxExchange nonconverged (parent, fluid, limited, { 2, 16 }, source, 0, .1);
        Material sigma;
        mfem::ConstantCoefficient outside (0);
        Reject ([&] { nonconverged.Refresh (0, sigma, outside); });
        InvalidState (nonconverged, source, 0, 0);
      }
      flux::SourceProjectionSnapshot surviving_packet;
      double surviving_sample = 0;
      {
        Coupling::FluxExchange exchange (parent, fluid, config, { 2, 16 }, source, 0, .1);
        Check (exchange.NeedsRefresh (0) && !exchange.Ready (), "Initial EM refresh not required");
        mfem::Vector initial_rates;
        const auto initial_clock = exchange.CheckpointState (initial_rates);
        Check (initial_rates.Size () == 0, "Initial checkpoint unexpectedly contains sources");
        exchange.Restore (initial_clock, initial_rates, 0);
        Check (exchange.NeedsRefresh (0) && !exchange.Ready (),
               "Initial restart skipped the first solve");
        Reject ([&] { exchange.LimitStep (0, .07); });
        Material material;
        mfem::ConstantCoefficient exterior (0);
        Reject ([&] { exchange.Refresh (rank == 0 ? .001 : 0, material, exterior); });
        InvalidState (exchange, source, 0, 0);
        std::ofstream csv;
        if (!rank)
          {
            csv.open ("exchange-clock.csv");
            Check (bool (csv), "Cannot write exchange clock results");
            csv << std::setprecision (17)
                << "time,step,next_refresh,refresh_count,power_W,expected_power_W,energy_J,expected_"
                   "energy_J\n";
          }
        double time = 0, energy = 0;
        int steps = 0;
        bool failure_exercised = false;
        flux::SourceProjectionSnapshot old_packet;
        double old_sample = 0;
        while (!TimeEventReached (time, .3))
          {
            if (exchange.NeedsRefresh (time))
              {
                if (exchange.RefreshCount () == 1 && !failure_exercised)
                  {
                    const auto count = exchange.RefreshCount ();
                    const double next = exchange.NextRefreshTime ();
                    material.invalid = rank == 0;
                    Reject ([&] { exchange.Refresh (time, material, exterior); });
                    InvalidState (exchange, source, count, next);
                    material.invalid = false;
                    Reject ([&] { exchange.LimitStep (time, .07); });
                    // A delivery failure on one rank must unpublish successful
                    // local deliveries on every other rank too.
                    auto wrong = mesh;
                    if (rank == 0)
                      {
                        wrong.dofs = 4;
                      }
                    source.Initialize (wrong);
                    Reject ([&] { exchange.Refresh (time, material, exterior); });
                    InvalidState (exchange, source, count, next);
                    source.Initialize (mesh);
                    failure_exercised = true;
                  }
                material.value = 5 + 2.5 * exchange.RefreshCount ();
                const auto report = exchange.Refresh (time, material, exterior);
                Check (report.converged && exchange.Ready (), "Coil refresh did not publish");
                Check (std::abs (report.absorbed_power - .05) <= 1e-8 * .05,
                       "Coil target power mismatch");
                const double deposited = Power (exchange.Snapshot ());
                Check (std::abs (deposited - .05) <= 1e-8 * .05, "Published coil power mismatch");
                if (exchange.RefreshCount () == 1)
                  {
                    old_packet = exchange.Snapshot ();
                    if (!old_packet.cells.empty ())
                      {
                        old_sample = old_packet.cells[0].values (0, 0);
                      }
                  }
              }
            Check (exchange.Ready (), "No source available for fluid step");
            Reject ([&] { exchange.LimitStep (time, 0); });
            const int evaluations = material.evaluations;
            const double dt = std::min (exchange.LimitStep (time, .07), .3 - time);
            Check (dt > 0 && dt <= .07, "Invalid limited fluid step");
            const double power = Power (exchange.Snapshot ());
            energy += power * dt;
            if (!rank)
              csv << time << ',' << dt << ',' << exchange.NextRefreshTime () << ','
                  << exchange.RefreshCount () << ',' << power << ',' << .05 << ',' << energy << ','
                  << .05 * (time + dt) << '\n';
            time += dt;
            ++steps;
            Check (material.evaluations == evaluations, "Clock stepping reevaluated material");
          }
        Check (exchange.RefreshCount () == 3 && steps == 6 && failure_exercised,
               "Unexpected refresh/step count");
        {
          mfem::Vector saved_rates;
          const auto saved_clock = exchange.CheckpointState (saved_rates);
          Sources::ElectromagneticPowerSource restored_source;
          restored_source.Initialize (mesh);
          Coupling::FluxExchange restored (parent, fluid, config, { 2, 16 }, restored_source, .25, .1);
          auto bad_clock = saved_clock;
          bad_clock.next_time += .01;
          Reject ([&] { restored.Restore (bad_clock, saved_rates, .25); });
          Check (!restored.Ready () && !restored_source.Ready (), "Bad clock left rates active");
          mfem::Vector bad_rates (saved_rates);
          if (rank == 0)
            {
              bad_rates.SetSize (saved_rates.Size () + 1);
            }
          Reject ([&] { restored.Restore (saved_clock, bad_rates, .25); });
          Check (!restored.Ready () && !restored_source.Ready (), "Bad rates left another rank active");
          restored.Restore (saved_clock, saved_rates, .25);
          mfem::Vector actual_rates;
          restored_source.CopyRates (actual_rates);
          Check (restored.Ready () && actual_rates.Size () == saved_rates.Size (),
                 "Held rates not restored");
          for (int i = 0; i < saved_rates.Size (); ++i)
            {
              Check (actual_rates[i] == saved_rates[i], "Restart changed a source rate");
            }
          Check (!restored.NeedsRefresh (.25) && restored.NeedsRefresh (.3)
                     && std::abs (restored.LimitStep (.25, .07) - .05) < 1e-15,
                 "Restart changed the original EM schedule");
          Reject ([&] { restored.LastReport (); });
          Reject ([&] { restored.Snapshot (); });
          restored.Refresh (.3, material, exterior);
          Check (restored.RefreshCount () == 4 && restored.LastReport ().converged,
                 "Restart did not rebuild EM fields at the next event");
          // A due time such as .3 can differ by one ULP from 3*.1.
          // Restore must use the same event-time comparison as normal stepping.
          const auto next_clock = restored.CheckpointState (actual_rates);
          restored.Restore (next_clock, actual_rates, .35);
          Check (restored.Ready () && !restored.NeedsRefresh (.35),
                 "Restart rejected a clock produced by normal decimal-time stepping");
        }
        Check (std::abs (energy - .05 * .3) <= 1e-8 * .05 * .3, "Clipped source time integral mismatch");
        if (!old_packet.cells.empty ())
          {
            Check (old_packet.cells[0].values (0, 0) == old_sample,
                   "Borrowed coefficient/update altered old snapshot");
          }
        Reject ([&] { exchange.NeedsRefresh (.1); });
        Reject ([&] { exchange.NeedsRefresh (exchange.NextRefreshTime () + .001); });
        Reject ([&] { exchange.NeedsRefresh (std::numeric_limits<double>::quiet_NaN ()); });
        surviving_packet = old_packet;
        surviving_sample = old_sample;
      }
      Check (!source.Ready (), "Destroying exchange left scheduled sources active");
      if (!surviving_packet.cells.empty ())
        {
          Check (surviving_packet.cells[0].values (0, 0) == surviving_sample,
                 "Snapshot did not survive exchange destruction");
        }
      if (!rank)
        std::cout
            << "Owned coil exchange, periodic clock, atomic collective failures and retry verified\n";
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      MPI_Abort (MPI_COMM_WORLD, 1);
    }
  return 0;
}
