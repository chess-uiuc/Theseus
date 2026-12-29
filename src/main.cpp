// Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
//
// This file is part of Theseus.
//
// SPDX-License-Identifier: BSD-3-Clause
#include "Simulation.hpp"

int main(int argc, char* argv[])
{
  std::string config_file_path;
  std::string device_name;

  for (int i = 1; i < argc; ++i)
    {
      std::string arg = argv[i];
        
      if (arg == "-c")
        {
          if (i + 1 >= argc)
            {
              std::cerr << "Error: -c requires a configuration file path.\n";
              return 1;
            }
          config_file_path = argv[++i];  // consume next argument
        }
      else if (arg == "-d")
        {
          if (i + 1 >= argc)
            {
              std::cerr << "Error: -d requires a device name.\n";
              return 1;
            }
          device_name = argv[++i];  // consume next argument
        }
      else
        {
          std::cerr << "Error: Unknown argument: " << arg << "\n";
          return 1;
        }
    }

  if (config_file_path.empty())
    {
      std::cerr << "\nError: Configuration file not specified.\n";
      std::cerr << "Usage: " << argv[0]
                << " -c <path/to/config.json> [-d <device>]\n\n";
      return 1;
    }

  mfem::Mpi::Init(argc, argv);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  bool workers_requested = false;
  bool startup_valid = true;
  std::string startup_error;
  try
    {
      std::ifstream input(config_file_path);
      if (!input)
        {
          throw std::runtime_error("Cannot read configuration: " + config_file_path);
        }
      nlohmann::json config;
      input >> config;
      const auto &runtime = config.at("runTime");
      if (runtime.contains("em_coupling"))
        {
          workers_requested = runtime.at("em_coupling").value("execution", std::string("in_process")) == "cpu_workers";
#ifdef THESEUS_WITH_FLUX
          // Validate execution before role splitting or device setup.
          (void)Theseus::Coupling::FluxRuntimeConfig::FromRuntime(runtime);
#else
          if (workers_requested)
            {
              throw std::invalid_argument("CPU workers require THESEUS_WITH_FLUX=ON");
            }
#endif
        }
    }
  catch (const std::exception &error)
    {
      startup_valid = false;
      startup_error = error.what();
    }
  int local_ok = startup_valid, all_ok = 0;
  MPI_Allreduce(&local_ok, &all_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  if (!all_ok)
    {
      std::cerr << "Invalid startup configuration: " << startup_error << '\n';
      return 1;
    }
  int mode = workers_requested, minimum = 0, maximum = 0;
  MPI_Allreduce(&mode, &minimum, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(&mode, &maximum, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (minimum != maximum)
    {
      std::cerr << "CPU worker execution setting differs between job ranks\n";
      return 1;
    }
#ifdef THESEUS_WITH_FLUX
  std::shared_ptr<Theseus::Coupling::CPUWorkerJob> job;
  if (workers_requested)
    {
      try
        {
          job = std::make_shared<Theseus::Coupling::CPUWorkerJob>(MPI_COMM_WORLD);
        }
      catch (const std::exception &error)
        {
          std::cerr << "CPU worker job startup failed: " << error.what() << '\n';
          MPI_Abort(MPI_COMM_WORLD, 1);
          return 1;
        }
      if (job->IsWorker())
        {
          try
            {
              return job->RunWorker();
            }
          catch (const std::exception &error)
            {
              std::cerr << "CPU worker stopped: " << error.what() << '\n';
              MPI_Abort(MPI_COMM_WORLD, 1);
              return 1;
            }
        }
    }
#endif
  int result = 0;
  try
    {
      Theseus::Simulation &sim = Theseus::Simulation::SimulationCreate(device_name,
#ifdef THESEUS_WITH_FLUX
        job ? job->Local() : MPI_COMM_WORLD, job
#else
        MPI_COMM_WORLD
#endif
        );
      if (sim.LoadConfig(config_file_path))
        {
          std::cerr << "Failed to load configuration file: " << config_file_path << '\n';
#ifdef THESEUS_WITH_FLUX
          if (job)
            {
              // A rank-local startup failure must release peers waiting in setup.
              MPI_Abort(MPI_COMM_WORLD, 1);
            }
#endif
          result = 1;
        }
      else
        {
          sim.Run();
        }
    }
  catch (const std::exception &error)
    {
      std::cerr << "Simulation stopped: " << error.what() << '\n';
      result = 1;
    }
#ifdef THESEUS_WITH_FLUX
  if (job)
    {
      job->Close();
    }
#endif
  return result;
}
