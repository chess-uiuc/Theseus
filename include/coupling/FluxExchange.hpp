// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "TimeStepControl.hpp"
#include "coupling/FluxSourceDelivery.hpp"
#include "flux/CPUWorker.hpp"
#include <cstdint>
#include <limits>
#include <memory>

namespace Theseus::Coupling
{
struct FluxExchangeState
{
  double origin = 0, interval = 0, next_time = 0, last_time = 0;
  std::uint64_t refresh_count = 0;
};
/** Own the stationary EM solver, fixed mesh maps and refresh schedule.
    Meshes and the initialized SourceSystem-owned source must outlive this object.
    Calls are host-only and not concurrent with source kernels. Refresh operations
    are collective on the parent communicator. Coefficients are borrowed per call.
    This component does not own/advance fluid state or construct a PX mesh. */
class FluxExchange
{
  mfem::ParMesh &parent;
  Sources::ElectromagneticPowerSource &source;
  flux::CPUWorkerClient *worker = nullptr;
  std::unique_ptr<flux::AxisymmetricSolver> solver;
  std::unique_ptr<flux::SharedMeshSourceProjection> maps;
  flux::CompactExchangeLayout compact_layout;
  double origin, interval, next_time, last_time;
  std::uint64_t refresh_count = 0;
  bool valid = false;
  bool solution_available = false;
  flux::SolveReport last_report{};

  void
  CollectiveRequire (bool local, const char *message) const
  {
    int input = local ? 1 : 0, all = 0;
    MPI_Allreduce (&input, &all, 1, MPI_INT, MPI_MIN, parent.GetComm ());
    if (!all)
      {
        throw std::invalid_argument (message);
      }
  }
  void
  Invalidate () noexcept
  {
    valid = false;
    solution_available = false;
    source.Invalidate ();
    if (solver)
      {
        solver->InvalidateConductivity ();
      }
  }
  void
  ValidateTime (double time) const
  {
    if (!std::isfinite (time))
      {
        throw std::invalid_argument ("EM exchange time must be finite");
      }
    const double lower = refresh_count ? last_time : origin;
    const double tolerance = TimeEventTolerance (std::max (std::abs (time), std::abs (next_time)));
    if (time < lower - tolerance || time > next_time + tolerance)
      {
        throw std::invalid_argument ("EM exchange time moved backwards or skipped a refresh");
      }
  }
  void
  Begin (double time)
  {
    Invalidate ();
    bool due = false;
    try
      {
        due = NeedsRefresh (time);
      }
    catch (const std::exception &)
      {
      }
    double minimum = 0, maximum = 0;
    MPI_Allreduce (&time, &minimum, 1, MPI_DOUBLE, MPI_MIN, parent.GetComm ());
    MPI_Allreduce (&time, &maximum, 1, MPI_DOUBLE, MPI_MAX, parent.GetComm ());
    CollectiveRequire (due && std::isfinite (time) && minimum == maximum,
                       "EM refresh must be due at the same finite time on every rank");
  }
  void
  Publish (double time, const flux::SolveReport &report, bool compact = false)
  {
    CollectiveRequire (report.converged, "EM solve did not converge on every rank");
    bool projected = true;
    try
      {
        maps->Update (*solver);
      }
    catch (const std::exception &)
      {
        projected = false;
      }
    CollectiveRequire (projected, "EM source projection failed on at least one rank");
    bool delivered = true;
    try
      {
        if (compact)
          {
            const flux::ExchangeTag expected { compact_layout.id, refresh_count + 1, time };
            DeliverCompactFluxPower (source, compact_layout, maps->CompactSnapshot (), expected);
          }
        else
          {
            DeliverFluxPower (source, maps->Snapshot ());
          }
      }
    catch (const std::exception &)
      {
        delivered = false;
      }
    CollectiveRequire (delivered, "EM source delivery failed on at least one rank");
    FinishPublication(time, report);
  }
  void
  FinishPublication(double time, const flux::SolveReport &report)
  {
    const bool count_valid = refresh_count < std::numeric_limits<std::uint64_t>::max ();
    const auto count = count_valid ? refresh_count + 1 : refresh_count;
    const double next = origin + double (count) * interval;
    CollectiveRequire (count_valid && std::isfinite (next) && next > time + TimeEventTolerance (time),
                       "Next EM refresh time is not finite or cannot advance");
    last_time = time;
    next_time = next;
    refresh_count = count;
    last_report = report;
    valid = true;
    solution_available = true;
  }
  template <class Solve>
  flux::SolveReport
  RefreshWith (double time, mfem::Coefficient &fluid_sigma, mfem::Coefficient &exterior_sigma,
               Solve solve)
  {
    try
      {
        Begin (time);
        CollectiveRequire(!worker, "CPU workers require compact conductivity sampling");
        maps->TransferConductivity (*solver, fluid_sigma, exterior_sigma);
        CollectiveRequire (!maps->HasSources (), "Conductivity update retained stale EM sources");
        const auto report = solve ();
        Publish (time, report);
        return report;
      }
    catch (...)
      {
        Invalidate ();
        throw;
      }
  }

public:
  FluxExchange (mfem::ParMesh &parent_mesh, mfem::ParSubMesh &fluid_mesh,
                const flux::AxisymmetricConfiguration &configuration,
                flux::SourceProjectionOptions projection,
                Sources::ElectromagneticPowerSource &power_source, double start, double period,
                flux::CPUWorkerClient *remote = nullptr)
      : parent (parent_mesh), source (power_source), worker (remote), origin (start), interval (period),
        next_time (start), last_time (start)
  {
    source.Invalidate ();
    const double local[] = { start, period };
    double minimum[2] = {}, maximum[2] = {};
    MPI_Allreduce (local, minimum, 2, MPI_DOUBLE, MPI_MIN, parent.GetComm ());
    MPI_Allreduce (local, maximum, 2, MPI_DOUBLE, MPI_MAX, parent.GetComm ());
    const long long width = static_cast<long long> (projection.fluid_order) + 1;
    CollectiveRequire (
        std::isfinite (start) && std::isfinite (period) && period > 0 && minimum[0] == maximum[0]
            && minimum[1] == maximum[1] && std::isfinite (start + period)
            && start + period > start + TimeEventTolerance (start) && projection.fluid_order >= 1
            && width * width == source.Dofs () && source.Elements () == fluid_mesh.GetNE (),
        "EM schedule/source shape must be valid and schedule must agree across ranks");
    if (worker)
      {
        compact_layout = worker->Layout();
        CollectiveRequire(compact_layout.fluid_elements == source.Elements() &&
                          compact_layout.points_per_cell == source.Dofs() &&
                          compact_layout.fluid_order == projection.fluid_order,
                          "CPU worker layout differs from the fluid receiver");
      }
    else
      {
        solver = std::make_unique<flux::AxisymmetricSolver> (parent, configuration);
        maps = std::make_unique<flux::SharedMeshSourceProjection> (parent, fluid_mesh, projection);
        compact_layout = maps->CompactLayout ();
      }
  }
  ~FluxExchange () { source.Invalidate (); }
  FluxExchange (const FluxExchange &) = delete;
  FluxExchange &operator= (const FluxExchange &) = delete;
  bool
  Ready () const noexcept
  {
    return valid && source.Ready ();
  }
  std::uint64_t
  RefreshCount () const noexcept
  {
    return refresh_count;
  }
  double
  NextRefreshTime () const noexcept
  {
    return next_time;
  }
  FluxExchangeState
  CheckpointState (mfem::Vector &rates) const
  {
    if (refresh_count && !Ready ())
      {
        throw std::logic_error ("Cannot checkpoint an unavailable EM source");
      }
    rates.SetSize (0);
    if (Ready ())
      {
        source.CopyRates (rates);
      }
    return { origin, interval, next_time, last_time, refresh_count };
  }
  /// Restore held rates and clock only. The next scheduled solve rebuilds fields.
  void
  Restore (const FluxExchangeState &saved, const mfem::Vector &rates, double time)
  {
    Invalidate ();
    const double clock[] = { saved.origin, saved.interval, saved.next_time, saved.last_time, time };
    double minimum[5], maximum[5];
    MPI_Allreduce (clock, minimum, 5, MPI_DOUBLE, MPI_MIN, parent.GetComm ());
    MPI_Allreduce (clock, maximum, 5, MPI_DOUBLE, MPI_MAX, parent.GetComm ());
    bool consistent = true;
    for (int i = 0; i < 5; ++i)
      {
        consistent = consistent && std::isfinite (clock[i]) && minimum[i] == maximum[i];
      }
    std::uint64_t low = 0, high = 0;
    MPI_Allreduce (&saved.refresh_count, &low, 1, MPI_UINT64_T, MPI_MIN, parent.GetComm ());
    MPI_Allreduce (&saved.refresh_count, &high, 1, MPI_UINT64_T, MPI_MAX, parent.GetComm ());
    const double expected_next = saved.origin + double (saved.refresh_count) * saved.interval;
    const double expected_last = saved.refresh_count
                                     ? saved.origin + double (saved.refresh_count - 1) * saved.interval
                                     : saved.origin;
    const double tolerance = TimeEventTolerance (std::max (std::abs (time), std::abs (saved.next_time)));
    CollectiveRequire (consistent && low == high && saved.interval == interval
                           && saved.next_time == expected_next
                           && std::abs (saved.last_time - expected_last) <= tolerance
                           && time >= saved.last_time - tolerance && time <= saved.next_time + tolerance
                           && (!saved.refresh_count || saved.next_time > saved.last_time + tolerance)
                           && (saved.refresh_count || rates.Size () == 0),
                       "Invalid or inconsistent EM checkpoint clock");
    bool restored = true;
    try
      {
        if (saved.refresh_count)
          {
            source.Update (rates);
          }
      }
    catch (const std::exception &)
      {
        restored = false;
      }
    try
      {
        CollectiveRequire (restored, "Invalid EM checkpoint power/force rates");
      }
    catch (...)
      {
        Invalidate ();
        throw;
      }
    origin = saved.origin;
    next_time = saved.next_time;
    last_time = saved.last_time;
    refresh_count = saved.refresh_count;
    valid = refresh_count > 0;
  }
  bool
  NeedsRefresh (double time) const
  {
    ValidateTime (time);
    return TimeEventReached (time, next_time);
  }
  double
  LimitStep (double time, double nominal_step) const
  {
    if (!std::isfinite (nominal_step) || nominal_step <= 0)
      {
        throw std::invalid_argument ("Fluid timestep must be finite and positive");
      }
    if (NeedsRefresh (time) || !Ready ())
      {
        throw std::logic_error ("Refresh EM sources successfully before advancing fluid time");
      }
    return LimitTimeStepToEvents (nominal_step, time, { next_time });
  }
  const flux::AxisymmetricSolver &
  Solver () const
  {
    if (!solver)
      {
        throw std::logic_error("CPU worker EM fields are not local to the fluid rank");
      }
    return *solver;
  }
  const flux::SolveReport &
  LastReport () const
  {
    if (!Ready () || !solution_available)
      {
        throw std::logic_error ("No current successful EM exchange report");
      }
    return last_report;
  }
  flux::SourceProjectionSnapshot
  Snapshot () const
  {
    if (!Ready () || !solution_available)
      {
        throw std::logic_error ("No current successful EM source exchange");
      }
    if (!maps)
      {
        throw std::logic_error("CPU worker fields do not provide a local dense snapshot");
      }
    return maps->Snapshot ();
  }
  flux::SolveReport
  Refresh (double time, mfem::Coefficient &fluid_sigma, mfem::Coefficient &exterior_sigma)
  {
    return RefreshWith (time, fluid_sigma, exterior_sigma, [&] { return solver->Solve (); });
  }
  /// Static plan is cached for this owner's fixed mesh lifetime.
  const flux::CompactExchangeLayout &
  CompactLayout () const noexcept
  {
    return compact_layout;
  }
  /// CPU coefficient reference implementation of the compact producer.
  flux::CompactConductivityBuffer
  SampleCompactConductivity (double time, mfem::Coefficient &fluid_sigma) const
  {
    CollectiveRequire(!worker, "CPU workers require the device-ready conductivity sampler");
    return maps->SampleConductivity (refresh_count + 1, time, fluid_sigma);
  }
  flux::SolveReport
  RefreshCompact (double time, const flux::CompactConductivityBuffer &conductivity,
                  mfem::Coefficient &exterior_sigma)
  {
    return RefreshCompactSampled (time, exterior_sigma,
                                  [&](const flux::ExchangeTag &) -> const auto &
                                    { return conductivity; });
  }
  /// Sample inside the refresh transaction: a producer failure invalidates held sources.
  /// The producer returns a borrowed compact buffer valid until this call returns.
  template <class Sample>
  flux::SolveReport
  RefreshCompactSampled (double time, mfem::Coefficient &exterior_sigma, Sample sample)
  {
    try
      {
        Begin (time);
        const flux::ExchangeTag expected { compact_layout.id, refresh_count + 1, time };
        const flux::CompactConductivityBuffer *conductivity = nullptr;
        try
          {
            conductivity = &sample (expected);
          }
        catch (const std::exception &)
          {
          }
        CollectiveRequire (conductivity != nullptr,
                           "EM conductivity producer failed on at least one rank");
        if (worker)
          {
            flux::CompactSourceBuffer output;
            const auto report = worker->Refresh(*conductivity, expected, output);
            bool delivered = true;
            try
              {
                DeliverCompactFluxPower(source, compact_layout, output, expected);
              }
            catch (const std::exception &)
              {
                delivered = false;
              }
            CollectiveRequire(delivered && report.converged, "CPU worker source publication failed");
            FinishPublication(time, report);
            return report;
          }
        maps->TransferConductivity (*solver, *conductivity, expected, exterior_sigma);
        const auto report = solver->Solve ();
        Publish (time, report, true);
        return report;
      }
    catch (...)
      {
        Invalidate ();
        throw;
      }
  }
  flux::SolveReport
  RefreshPrescribedLoad (double time, mfem::Coefficient &fluid_sigma, mfem::Coefficient &exterior_sigma,
                         mfem::Coefficient &load_real, mfem::Coefficient &load_imaginary,
                         mfem::Coefficient &boundary_real, mfem::Coefficient &boundary_imaginary)
  {
    return RefreshWith (time, fluid_sigma, exterior_sigma,
                        [&]
                          {
                            return solver->SolvePrescribedLoad (load_real, load_imaginary, boundary_real,
                                                                boundary_imaginary);
                          });
  }
};
}
