// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "RHSOperator.hpp"
#include "coupling/FluxExchange.hpp"
#include "coupling/FluxConfiguration.hpp"
#include "coupling/CPUWorkerJob.hpp"
#include "coupling/SharedFluidMesh.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace Theseus::Coupling
{
/** Host runtime owner. The fluid state, gas, shared meshes and RHS-owned source
    must outlive this object. No host virtual interface enters a device kernel. */
class FluxRuntime
{
  static flux::CPUWorkerClient *
  StartWorker(const FluxRuntimeConfig &config, CPUWorkerJob *job, SharedFluidMesh &meshes,
              const nlohmann::json &runtime, int order)
  {
    if (config.cpu_workers != (job != nullptr))
      {
        throw std::invalid_argument("EM execution mode does not match the MPI worker job");
      }
    if (job && config.write_device_report)
      {
        job->WriteFluidDeviceReport(runtime.at("output_file_path").get<std::string>());
      }
    return job ? job->Start(meshes, runtime, order) : nullptr;
  }
  const mfem::ParGridFunction &state;
  const RHSOperatorBase &rhs;
  FluxExchange exchange;
  CompactConductivitySampler conductivity_sampler;
  flux::CompactConductivityBuffer conductivity;
  mfem::ConstantCoefficient exterior;
  std::ofstream history;
  bool write_history;
  SharedFluidMesh &meshes;
  nlohmann::json parameters;
  std::filesystem::path
  CheckpointFile (const std::filesystem::path &directory) const
  {
    int rank = 0;
    MPI_Comm_rank (meshes.Parent ().GetComm (), &rank);
    return directory / ("em-rank-" + std::to_string (rank) + ".chk");
  }

public:
  FluxRuntime (SharedFluidMesh &meshes, const FluxRuntimeConfig &config, int fluid_order,
               Sources::ElectromagneticPowerSource &source, const mfem::ParGridFunction &u,
               const RHSOperatorBase &fluid_rhs, double start, const std::string &output,
               int restart_cycle = -1, CPUWorkerJob *worker_job = nullptr,
               const nlohmann::json &runtime = nlohmann::json::object())
      : state (u), rhs (fluid_rhs),
        exchange (meshes.EM (), meshes.Fluid (), MakeFluxConfiguration (meshes, config),
                  MakeFluxProjection (config, fluid_order), source, start, config.refresh_interval,
                  StartWorker(config, worker_job, meshes, runtime, fluid_order)),
        conductivity_sampler (*u.ParFESpace (), exchange.CompactLayout ()),
        exterior (config.exterior_conductivity), write_history (config.write_history),
        meshes (meshes), parameters (config.Parameters ())
  {
    if (write_history)
      {
        std::error_code error;
        std::filesystem::create_directories (output, error);
        MFEM_VERIFY (!error, "Cannot create EM exchange history directory: " << error.message ());
        int rank = 0;
        MPI_Comm_rank (meshes.Parent ().GetComm (), &rank);
        const std::string segment = restart_cycle < 0
                                        ? std::string ()
                                        : "restart-cycle-" + std::to_string (restart_cycle) + "-";
        history.open (output + "/em-exchange-" + segment + "rank-" + std::to_string (rank)
                      + ".csv");
        MFEM_VERIFY (history, "Cannot open EM exchange history");
        history << std::setprecision (17)
                << "time,refresh_count,next_refresh,power_W,coil_current_A,iterations,conductivity_"
                   "samples,minimum_conductivity,maximum_conductivity\n";
      }
  }
  void
  SaveCheckpoint (const std::filesystem::path &directory, double time, int cycle) const
  {
    mfem::Vector rates;
    const auto saved = exchange.CheckpointState (rates);
    const nlohmann::json header = { { "format_version", 1 },
                                    { "time", time },
                                    { "cycle", cycle },
                                    { "parameters", parameters },
                                    { "mesh", FluxMeshIdentity (meshes) },
                                    { "origin", saved.origin },
                                    { "interval", saved.interval },
                                    { "next_time", saved.next_time },
                                    { "last_time", saved.last_time },
                                    { "refresh_count", saved.refresh_count },
                                    { "rates_size", rates.Size () } };
    std::ofstream stream (CheckpointFile (directory), std::ios::binary);
    stream << header.dump () << '\n';
    if (rates.Size ())
      {
        stream.write (reinterpret_cast<const char *> (rates.HostRead ()),
                      static_cast<std::streamsize> (rates.Size ()) * sizeof (mfem::real_t));
      }
    stream.close ();
    MFEM_VERIFY (stream, "Cannot write EM checkpoint " << CheckpointFile (directory));
  }
  void
  LoadCheckpoint (const std::filesystem::path &directory, double time, int cycle)
  {
    FluxExchangeState saved;
    mfem::Vector rates;
    int local_ok = 1, all_ok = 0;
    std::string error;
    try
      {
        std::ifstream stream (CheckpointFile (directory), std::ios::binary);
        std::string line;
        if (!std::getline (stream, line))
          {
            throw std::invalid_argument ("Missing or unreadable EM checkpoint");
          }
        const auto header = nlohmann::json::parse (line);
        if (header.at ("format_version") != 1 || header.at ("time") != time
            || header.at ("cycle") != cycle || header.at ("parameters") != parameters
            || header.at ("mesh") != FluxMeshIdentity (meshes))
          {
            throw std::invalid_argument (
                "EM checkpoint version, time, configuration or mesh differs");
          }
        const auto &count = header.at ("refresh_count");
        if (!count.is_number_integer () || count < 0)
          {
            throw std::invalid_argument ("Invalid EM checkpoint refresh count");
          }
        saved = { header.at ("origin").get<double> (), header.at ("interval").get<double> (),
                  header.at ("next_time").get<double> (), header.at ("last_time").get<double> (),
                  header.at ("refresh_count").get<std::uint64_t> () };
        const int expected
            = saved.refresh_count ? state.Size () / state.ParFESpace ()->GetVDim () * 3 : 0;
        if (!header.at ("rates_size").is_number_integer () || header.at ("rates_size") != expected)
          {
            throw std::invalid_argument ("EM checkpoint rate count differs from the fluid layout");
          }
        rates.SetSize (expected);
        if (expected)
          {
            stream.read (reinterpret_cast<char *> (rates.HostWrite ()),
                         static_cast<std::streamsize> (expected) * sizeof (mfem::real_t));
          }
        if (!stream || stream.peek () != std::char_traits<char>::eof ())
          {
            throw std::invalid_argument ("Truncated or oversized EM checkpoint rates");
          }
      }
    catch (const std::exception &exception)
      {
        error = exception.what ();
        local_ok = 0;
      }
    MPI_Allreduce (&local_ok, &all_ok, 1, MPI_INT, MPI_MIN, meshes.Parent ().GetComm ());
    if (!all_ok)
      {
        throw std::invalid_argument (
            "Cannot restore EM checkpoint: "
            + (error.empty () ? std::string ("another rank rejected its data") : error));
      }
    exchange.Restore (saved, rates, time);
  }
  void
  RefreshIfDue (double time)
  {
    if (!exchange.NeedsRefresh (time))
      {
        return;
      }
    const auto report = exchange.RefreshCompactSampled (
        time, exterior,
        [&](const flux::ExchangeTag &expected) -> const flux::CompactConductivityBuffer &
          {
            rhs.SampleElectricalConductivity (conductivity_sampler, state, expected.refresh_id,
                                               expected.time, conductivity);
            return conductivity;
          });
    if (write_history)
      {
        double minimum = std::numeric_limits<double>::infinity (), maximum = 0;
        const auto *sigma = conductivity.values.HostRead ();
        for (int sample = 0; sample < conductivity.values.Size (); ++sample)
          {
            minimum = std::min (minimum, sigma[sample]);
            maximum = std::max (maximum, sigma[sample]);
          }
        history << time << ',' << exchange.RefreshCount () << ',' << exchange.NextRefreshTime ()
                << ',' << report.absorbed_power << ',' << report.coil_current << ','
                << report.iterations << ',' << conductivity.values.Size () << ','
                << (conductivity.values.Size () ? minimum : 0) << ',' << maximum << '\n';
        history.flush ();
        MFEM_VERIFY (history, "Cannot write EM exchange history");
      }
  }
  double
  LimitStep (double time, double step) const
  {
    return exchange.LimitStep (time, step);
  }
};
}
