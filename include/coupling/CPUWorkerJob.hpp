// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "coupling/FluxConfiguration.hpp"
#include "coupling/FluidDomainConfig.hpp"
#include "flux/CPUWorker.hpp"
#include <climits>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <memory>
#include <sstream>

namespace Theseus::Coupling
{
/** Own job role communicators and the remote client. Construct on all job ranks
    before selecting a device. Application meshes/runtime must be destroyed first.
    The initial topology pairs first-half fluid ranks with second-half CPU ranks. */
class CPUWorkerJob
{
  std::shared_ptr<flux::WorkerRanks> ranks;
  MPI_Comm handoff = MPI_COMM_NULL;
  int peer = -1;
  bool setup_sent = false;
  bool closed = false;
  std::unique_ptr<flux::CPUWorkerClient> client;
  static constexpr int tag = 41;

  void SendString(const std::string &text) const
  {
    const int length = static_cast<int>(text.size());
    MPI_Send(&length, 1, MPI_INT, peer, tag, handoff);
    MPI_Send(text.data(), length, MPI_CHAR, peer, tag, handoff);
  }
  std::string ReceiveString() const
  {
    int length = 0;
    MPI_Recv(&length, 1, MPI_INT, peer, tag, handoff, MPI_STATUS_IGNORE);
    if (length < 0)
      {
        throw std::invalid_argument("CPU worker setup has an invalid message length");
      }
    std::string text(length, '\0');
    MPI_Recv(text.data(), length, MPI_CHAR, peer, tag, handoff, MPI_STATUS_IGNORE);
    return text;
  }
  void Require(bool valid, const char *message) const
  {
    int local = valid, all = 0;
    MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, Local());
    if (!all)
      {
        throw std::invalid_argument(message);
      }
  }

public:
  explicit CPUWorkerJob(MPI_Comm job)
  {
    int rank = 0, size = 0;
    MPI_Comm_rank(job, &rank);
    MPI_Comm_size(job, &size);
    ranks = std::make_shared<flux::WorkerRanks>(job, rank >= size / 2);
    MPI_Comm_dup(job, &handoff);
    peer = IsWorker() ? rank - size / 2 : rank + size / 2;
  }
  ~CPUWorkerJob()
  {
    MPI_Comm_free(&handoff);
  }
  CPUWorkerJob(const CPUWorkerJob &) = delete;
  CPUWorkerJob &operator=(const CPUWorkerJob &) = delete;
  bool IsWorker() const { return ranks->IsWorker(); }
  MPI_Comm Local() const { return ranks->Local(); }

  flux::CPUWorkerClient *Start(SharedFluidMesh &meshes, const nlohmann::json &runtime, int fluid_order)
  {
    Require(!IsWorker() && !setup_sent && !closed, "CPU worker setup is not available");
    std::ostringstream parallel_mesh;
    parallel_mesh << std::setprecision(17);
    meshes.Parent().ParPrint(parallel_mesh);
    const auto config = FluxRuntimeConfig::FromRuntime(runtime);
    const nlohmann::json selections = {{"em_coupling", runtime.at("em_coupling")},
      {"fluid_domain", runtime.at("fluid_domain")}, {"gas_model", runtime.at("gas_model")}};
    const nlohmann::json payload = {{"version", 1}, {"parallel_mesh", parallel_mesh.str()},
      {"identity", FluxMeshIdentity(meshes)}, {"runtime", selections},
      {"parameters", config.Parameters()}, {"fluid_order", fluid_order},
      {"output", runtime.at("output_file_path")}};
    const std::string text = payload.dump();
    Require(text.size() <= INT_MAX, "CPU worker mesh/configuration handoff is too large");
    const int command = 1;
    MPI_Send(&command, 1, MPI_INT, peer, tag, handoff);
    setup_sent = true;
    SendString(text);
    const auto reply = nlohmann::json::parse(ReceiveString());
    Require(reply.at("success").get<bool>(), "CPU worker rejected mesh/configuration reconstruction");
    client = std::make_unique<flux::CPUWorkerClient>(*ranks);
    return client.get();
  }

  void WriteFluidDeviceReport(const std::string &output) const
  {
    Require(!IsWorker(), "Fluid device reports require fluid ranks");
    bool valid = true;
    try
      {
        int rank = 0, world_rank = 0, size = 0, length = 0;
        char host[MPI_MAX_PROCESSOR_NAME];
        MPI_Comm_rank(Local(), &rank);
        MPI_Comm_size(Local(), &size);
        MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
        MPI_Get_processor_name(host, &length);
        const bool cuda = mfem::Device::Allows(mfem::Backend::CUDA_MASK);
        const bool hip = mfem::Device::Allows(mfem::Backend::HIP_MASK);
        const bool debug = mfem::Device::Allows(mfem::Backend::DEBUG_DEVICE);
        const std::string backend = cuda ? "cuda" : hip ? "hip" : debug ? "debug" : "cpu";
        const std::string uuid = cuda || hip ? mfem::Device::GetUUID(mfem::Device::GetId()) : "";
        const char *visible = std::getenv("CUDA_VISIBLE_DEVICES");
        std::filesystem::create_directories(output);
        std::ofstream stream(std::filesystem::path(output) / ("fluid-device-rank-" + std::to_string(rank) + ".json"));
        stream << nlohmann::json({{"role", "fluid"}, {"backend", backend},
          {"fluid_rank", rank}, {"world_rank", world_rank}, {"fluid_ranks", size},
          {"paired_worker_world_rank", peer}, {"hostname", std::string(host, length)},
          {"device_ordinal", mfem::Device::GetId()}, {"gpu_uuid", uuid},
          {"cuda_visible_devices", visible ? visible : ""}}).dump(2) << '\n';
        stream.close();
        valid = bool(stream);
      }
    catch (const std::exception &)
      {
        valid = false;
      }
    Require(valid, "Cannot write per-rank fluid device reports");
  }

  void Close()
  {
    Require(!IsWorker(), "CPU workers do not own the fluid shutdown operation");
    if (closed)
      {
        return;
      }
    if (client)
      {
        client->Stop();
      }
    else if (!setup_sent)
      {
        const int command = 0;
        MPI_Send(&command, 1, MPI_INT, peer, tag, handoff);
      }
    closed = true;
  }

  int RunWorker()
  {
    mfem::Device cpu("cpu");
    mfem::Hypre::Init();
    int command = 0;
    MPI_Recv(&command, 1, MPI_INT, peer, tag, handoff, MPI_STATUS_IGNORE);
    if (!command)
      {
        return 0;
      }
    nlohmann::json payload;
    FluxRuntimeConfig config;
    FluidDomainConfig fluid;
    int order = 0;
    bool valid = true;
    std::string error;
    try
      {
        payload = nlohmann::json::parse(ReceiveString());
        if (command != 1 || payload.at("version") != 1)
          {
            throw std::invalid_argument("Unsupported CPU worker setup protocol");
          }
        if (mfem::Device::Allows(mfem::Backend::DEVICE_MASK) ||
            mfem::GetHypreMemoryClass() != mfem::MemoryClass::HOST)
          {
            throw std::invalid_argument("CPU worker requires host MFEM/HYPRE execution; check the dependency build");
          }
        config = FluxRuntimeConfig::FromRuntime(payload.at("runtime"));
        fluid = FluidDomainConfig::FromRuntime(payload.at("runtime"));
        order = payload.at("fluid_order").get<int>();
        if (!config.cpu_workers || !config.enabled || order < 1 ||
            config.Parameters() != payload.at("parameters"))
          {
            throw std::invalid_argument("CPU worker configuration handoff differs");
          }
      }
    catch (const std::exception &exception)
      {
        valid = false;
        error = exception.what();
      }
    int local = valid, all = 0;
    MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, Local());
    if (!all)
      {
        SendString(nlohmann::json({{"success", false}, {"error", error}}).dump());
        return 1;
      }
    std::shared_ptr<mfem::ParMesh> parent;
    std::shared_ptr<SharedFluidMesh> meshes;
    std::unique_ptr<flux::AxisymmetricSolver> solver;
    std::unique_ptr<flux::SharedMeshSourceProjection> maps;
    try
      {
        std::istringstream stream(payload.at("parallel_mesh").get<std::string>());
        parent = std::make_shared<mfem::ParMesh>(Local(), stream, false, 1, false);
        meshes = SharedFluidMesh::Create(parent, fluid.attributes, fluid.cut_boundary_name, config.attributes);
        Require(FluxMeshIdentity(*meshes) == payload.at("identity"),
                "CPU worker reconstructed mesh or subdomain ordering differs");
        solver = std::make_unique<flux::AxisymmetricSolver>(meshes->EM(), MakeFluxConfiguration(*meshes, config));
        maps = std::make_unique<flux::SharedMeshSourceProjection>(meshes->EM(), meshes->Fluid(),
                                                               MakeFluxProjection(config, order));
        int rank = 0;
        MPI_Comm_rank(Local(), &rank);
        const auto layout = maps->CompactLayout();
        int host_length = 0, world_rank = 0;
        char host[MPI_MAX_PROCESSOR_NAME];
        MPI_Get_processor_name(host, &host_length);
        MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
        bool hypre_host_execution = mfem::GetHypreMemoryClass() == mfem::MemoryClass::HOST;
#if defined(HYPRE_USING_GPU) && MFEM_HYPRE_VERSION >= 23100
        HYPRE_ExecutionPolicy policy;
        HYPRE_GetExecutionPolicy(&policy);
        hypre_host_execution = hypre_host_execution && policy == HYPRE_EXEC_HOST;
#endif
        Require(hypre_host_execution, "CPU Flux worker HYPRE execution policy is not host");
        const std::string output = payload.at("output");
        std::filesystem::create_directories(output);
        std::ofstream report(std::filesystem::path(output) / ("em-worker-setup-rank-" + std::to_string(rank) + ".json"));
        report << nlohmann::json({{"backend", "cpu"}, {"identity_matches", true},
          {"hostname", std::string(host, host_length)}, {"world_rank", world_rank},
          {"worker_rank", rank},
          {"mfem_device_enabled", mfem::Device::Allows(mfem::Backend::DEVICE_MASK)},
          {"hypre_host_execution", hypre_host_execution},
          {"parent_cells", parent->GetNE()}, {"fluid_cells", meshes->Fluid().GetNE()},
          {"em_cells", meshes->EM().GetNE()}, {"fluid_order", order},
          {"conductivity_samples", layout.conductivity_points.size()},
          {"source_cells", layout.source_fluid_elements.size()},
          {"handoff_bytes", payload.dump().size()}}).dump(2) << '\n';
        report.close();
        if (!report)
          {
            throw std::runtime_error("Cannot write CPU worker setup report");
          }
      }
    catch (const std::exception &exception)
      {
        valid = false;
        error = exception.what();
      }
    local = valid;
    MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, Local());
    SendString(nlohmann::json({{"success", bool(all)}, {"error", error}}).dump());
    if (!all)
      {
        std::cerr << "CPU worker setup failed: " << error << '\n';
        return 1;
      }
    mfem::ConstantCoefficient exterior(config.exterior_conductivity);
    flux::CPUWorkerService service(*ranks, *solver, *maps, exterior);
    service.Run();
    return 0;
  }
};
}
