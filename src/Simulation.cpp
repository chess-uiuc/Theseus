#include "SourceConfiguration.hpp"
// Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
//
// This file is part of Theseus.
//
// SPDX-License-Identifier: BSD-3-Clause
#include "Simulation.hpp"
#include "coupling/FluidDomainConfig.hpp"
#include "coupling/FluxRuntimeConfig.hpp"
#include "TimeStepControl.hpp"
#include "AxisymmetryConfig.hpp"
#include "SimFactory.hpp"
#include "StateInit.hpp"
#include "RadialProfile.hpp"
#include "InitialCondition.hpp"
#include "BoundaryStateConfig.hpp"
#include "json.hpp"
#include <cstdint>
#include <chrono>
#include <filesystem>
#include <limits>
#include <mpi.h>

namespace
{
  class ScopedGeometryRefinerType
  {
  private:
    int previous_type_;

  public:
    explicit ScopedGeometryRefinerType(int type)
      : previous_type_(mfem::GlobGeometryRefiner.GetType())
    {
      mfem::GlobGeometryRefiner.SetType(type);
    }

    ~ScopedGeometryRefinerType()
    {
      mfem::GlobGeometryRefiner.SetType(previous_type_);
    }
  };
}

namespace Theseus
{

  Simulation& Simulation::SimulationCreate(std::string device_cfg, MPI_Comm comm
#ifdef THESEUS_WITH_FLUX
                                            , std::shared_ptr<Coupling::CPUWorkerJob> job
#endif
                                            )
  {
    static Simulation sim(device_cfg, comm
#ifdef THESEUS_WITH_FLUX
                          , std::move(job)
#endif
                          );
    return sim;
  }

  void Simulation::InitDevice(std::string device_cfg)
  {
    if(device_cfg.empty() || device_cfg == "off"){
      device_cfg = "cpu";
    }
    if (myRank == 0) {
      std::cout << "Initializing compute device: " << device_cfg << std::endl;
    }
    if(!device_){
      device_ = std::make_unique<mfem::Device>(device_cfg);
    }
    if(myRank == 0){
      std::cout << "Theseus/MFEM device configuration: " << std::endl;
      device_->Print();
    }
  }

  Simulation::Simulation(std::string device_cfg, MPI_Comm comm
#ifdef THESEUS_WITH_FLUX
                           , std::shared_ptr<Coupling::CPUWorkerJob> job
#endif
                           )
#ifdef THESEUS_WITH_FLUX
      : worker_job(std::move(job)), communicator(comm)
#else
      : communicator(comm)
#endif
  {
    if (!mfem::Mpi::IsInitialized())
      {
        mfem::Mpi::Init();
      }
    MPI_Comm_size(communicator, &numProcs);
    MPI_Comm_rank(communicator, &myRank);
    ScopedTimer::SetCommunicator(communicator);
    mfem::Hypre::Init();
    InitDevice(device_cfg);

    if ((myRank == 0))
      {
        std::cout << "================================================" << std::endl;
        std::cout << "Theseus Simulation with " << numProcs << " MPI ranks" << std::endl;
        std::cout << "================================================" << std::endl;

#ifdef AXISYMMETRIC
        std::cout << "Simulation is Axisymmetric" << std::endl;
#endif

#ifdef SUBCELL_FV_BLENDING
        std::cout << "Subcell Blending: ON" << std::endl;
#else
        std::cout << "Subcell Blending: OFF" << std::endl;
#endif
      }
  }

  Simulation::~Simulation()
  {
    if ((myRank == 0))
      {
        std::cout << "================================================" << std::endl;
        std::cout << "Theseus Simulation completed" << std::endl;
        std::cout << "================================================" << std::endl;
      }
  }

  bool debug_simulation = false;

  int Simulation::LoadConfig(const std::string &config_file_path)
  {
    std::ifstream config_file(config_file_path);
    if (!config_file.is_open())
      {
        std::cerr << "Error Opening Configuration File at " << config_file_path << std::endl;
        return 1;
      }

#ifdef THESEUS_WITH_FLUX
    em_runtime.reset();
#endif
    nlohmann::json config;
    config_file >> config;
    auto runtime = config["runTime"];
    try
      {
        const auto warnings = NormalizeOutputConfiguration(runtime);
        if ((myRank == 0))
          {
            for (const auto &warning : warnings)
              {
                std::cerr << "Warning: " << warning << std::endl;
              }
          }
      }
    catch (const std::exception &error)
      {
        if ((myRank == 0))
          {
            std::cerr << "Invalid output configuration: " << error.what() << std::endl;
          }
        return 1;
      }

    Coupling::FluidDomainConfig fluid_domain;
    Coupling::FluxRuntimeConfig em_config;
    try
      {
        fluid_domain = Coupling::FluidDomainConfig::FromRuntime(runtime);
        em_config = Coupling::FluxRuntimeConfig::FromRuntime(runtime);
        if (em_config.enabled && !em_config.cpu_workers &&
            mfem::Device::Allows(mfem::Backend::DEVICE_MASK))
          {
            throw std::invalid_argument("Device Theseus EM coupling requires em_coupling.execution=cpu_workers");
          }
        checkpoint_uses_em = em_config.enabled;
#ifndef THESEUS_WITH_FLUX
        if (em_config.enabled)
          {
            throw std::invalid_argument("EM runtime requires a build with THESEUS_WITH_FLUX=ON");
          }
#endif
      }
    catch (const std::exception &error)
      {
        if ((myRank == 0))
          {
            std::cerr << "Invalid startup configuration: " << error.what() << std::endl;
          }
        return 1;
      }

#ifdef AXISYMMETRIC
    constexpr bool axisymmetric_build = true;
#else
    constexpr bool axisymmetric_build = false;
#endif
    try
      {
        AxisymmetryConfig::Validate(config, runtime, axisymmetric_build);
      }
    catch (const std::exception &error)
      {
        if ((myRank == 0))
          {
            std::cerr << "Invalid axisymmetry configuration: "
                      << error.what() << std::endl;
          }
        return 1;
      }

        order = runtime.value("order", 3);
    dim = runtime.value("dim", 2);
    num_equations = runtime.value("num_equations", 4);
    debug_simulation = runtime.value("debug", false);
    precision = runtime.value("precision", 15);
    std::cout.precision(precision);

    cfl = runtime.value("cfl", 1.0);
    max_dt_growth = runtime.value("max_dt_growth", 1.2);
    if (max_dt_growth < 1.0)
      {
        std::cerr << "Error: runTime.max_dt_growth must be at least one." << std::endl;
        return 1;
      }
    print_interval = runtime.value("print_interval", debug_simulation ?  1 : 100);
    cfl_check_interval = runtime.value("cfl_check_interval", print_interval);
    if (cfl_check_interval <= 0)
      {
        std::cerr << "Error: runTime.cfl_check_interval must be greater than zero." << std::endl;
        return 1;
      }
    output_file_path = runtime["output_file_path"].get<std::string>();
    try
      {
        checkpoint_config = CheckpointConfig::FromRuntime(runtime, output_file_path);
      }
    catch (const std::exception &error)
      {
        if ((myRank == 0))
          {
            std::cerr << "Invalid checkpoint configuration: " << error.what() << std::endl;
          }
        return 1;
      }
    if (checkpoint_config.SaveEnabled())
      {
        std::error_code ec;
        std::filesystem::create_directories(checkpoint_config.Directory(), ec);
        if (ec)
          {
            if ((myRank == 0))
              {
                std::cerr << "Failed to create checkpoint directory "
                          << checkpoint_config.Directory() << ": " << ec.message() << std::endl;
              }
            return 1;
          }
      }

    visualize = runtime.at("visualization").at("enabled").get<bool>();
    if (visualize)
      {
#ifdef SUBCELL_FV_BLENDING
        constexpr bool blending_available = true;
#else
        constexpr bool blending_available = false;
#endif
        try
          {
            visualization_config = VisualizationConfig::FromRuntime(runtime, blending_available);
          }
        catch (const std::invalid_argument &error)
          {
            if ((myRank == 0))
              {
                std::cerr << "Invalid visualization configuration: " << error.what() << std::endl;
              }
            return 1;
          }

        paraview_folder = visualization_config.Directory();
        paraview = visualization_config.Format() == "paraview";
        visit = !paraview;
      }

    nancheck = runtime["nancheck"].get<bool>();
    if(debug_simulation)
      nancheck = true;
    if (nancheck)
      {
        nancheck_steps = runtime.value("nancheck_steps", debug_simulation ? 1 : 1000);
        if((myRank == 0)){
          std::cout << "Checking for NANs every " << nancheck_steps << " steps" << std::endl;
        }
      }

    clock_simulation = runtime["clock_simulation"].get<bool>();
    variable_dt = runtime["variable_dt"].get<bool>();

    if (variable_dt && cfl <= 0.0)
      {
        std::cerr << "Error: runTime.cfl must be greater than zero when variable_dt is true."
                  << std::endl;
        return 1;
      }
    if (!variable_dt)
      {
        if (!runtime.contains("dt") || runtime["dt"].get<mfem::real_t>() <= 0.0)
          {
            std::cerr << "Error: runTime.dt must be greater than zero when variable_dt is false."
                      << std::endl;
            return 1;
          }
        dt_fixed = runtime["dt"].get<mfem::real_t>();
        dt = dt_fixed;
      }
    t_final = runtime["final_time"].get<mfem::real_t>();

    nsteps_max = -1;
    if (runtime.contains("nsteps_max")){
      nsteps_max = runtime["nsteps_max"].get<int>();
    }

    std::string ode_solver_string = runtime["ode_solver"].get<std::string>();
    if (ode_solver_string == "ForwardEuler")
      {
        ode_solver = std::make_shared<mfem::ForwardEulerSolver>();
      }
    else if (ode_solver_string == "RK2")
      {
        ode_solver = std::make_shared<mfem::RK2Solver>();
      }
    else if (ode_solver_string == "RK3SSP")
      {
        ode_solver = std::make_shared<mfem::RK3SSPSolver>();
      }
    else if (ode_solver_string == "RK4")
      {
        ode_solver = std::make_shared<mfem::RK4Solver>();
      }
    else if (ode_solver_string == "RK6")
      {
        ode_solver = std::make_shared<mfem::RK6Solver>();
      }
    else if (ode_solver_string == "RK8")
      {
        ode_solver = std::make_shared<mfem::RK8Solver>();
      }
    else
      {
        std::cerr << "Error: Invalid ODE solver specified." << std::endl;
        return 1;
      }

    if (runtime.contains("exact_solution"))
      {
        const auto &exact = runtime["exact_solution"];
        const std::string key = exact["function"].get<std::string>();
        const int exact_signature = exact.value("signature", 0);
        if (exact_signature == 0)
          {
            exact_solution = std::make_unique<mfem::VectorFunctionCoefficient>(
                                                                               num_equations,
                                                                               Prandtl::ConditionFactory::Instance().
                                                                               GetVectorTDFunctionBoundaryCondition0(key)());
          }
        else if (exact_signature == 1)
          {
            const mfem::real_t x1 = exact["params"].value("x1", 0.0);
            exact_solution = std::make_unique<mfem::VectorFunctionCoefficient>(
                                                                               num_equations,
                                                                               Prandtl::ConditionFactory::Instance().
                                                                               GetVectorTDFunctionBoundaryCondition1(key)(x1));
          }
        else
          {
            std::cerr << "Error: unsupported exact solution signature."
                      << std::endl;
            return 1;
          }
      }

    mfem::Mesh *mesh;
    std::string mesh_file_name(runtime["mesh_file"].get<std::string>());
    {
      Theseus::ScopedTimer timer("ReadMesh");
      mesh = new mfem::Mesh(mesh_file_name);
    }

    bool periodic;
    if (runtime.contains("periodic"))
      {
        periodic = runtime["periodic"].get<bool>();
      }
    else
      {
        periodic = false;
      }

    if (dim == 1 && !periodic)
      {
        mfem::Array<int> left;
        mfem::Array<int> right;
        left.Append(1);
        right.Append(2);
        mesh->bdr_attribute_sets.SetAttributeSet("left", left);
        mesh->bdr_attribute_sets.SetAttributeSet("right", right);
      }
    if (!periodic && mesh->GetNBE() == 0){
      mesh->GenerateBoundaryElements();
    }
    if (runtime.contains("ser_ref_levels"))
      {
        ref_levels = runtime.value("ser_ref_levels", 0);
        if((myRank == 0)){
          std::cout << "Serial mesh refinement levels: " << ref_levels << std::endl;
        }
        for (int lev = 0; lev < ref_levels; lev++)
          {
            mesh->UniformRefinement();
          }
      }
    mesh->FinalizeTopology();

    if (mesh->GetNE() < numProcs)
      {
        std::cerr << "Error: Number of elements is less than number of processors." << std::endl;
        return 1;
      }

    if (runtime.contains("mesh_ordering"))
      {
        if (runtime["mesh_ordering"].get<std::string>() == "Hilbert")
          {
            mesh->GetHilbertElementOrdering(mesh_ordering);
          }
        else if (runtime["mesh_ordering"].get<std::string>() == "Gecko")
          {
            mesh->GetGeckoElementOrdering(mesh_ordering);
          }
        mesh->ReorderElements(mesh_ordering);
      }

    // NOTE: Critical setting for correctness using TPEs
    if (dim > 1 && runtime.value("use_nc_mesh", true))
      {
        mesh->EnsureNCMesh();
      }

    mesh->Finalize(false, true);
#ifdef AXISYMMETRIC
    try
      {
        AxisymmetryConfig::ValidateMesh(*mesh);
      }
    catch (const std::exception &error)
      {
        if ((myRank == 0))
          {
            std::cerr << "Invalid axisymmetric mesh: "
                      << error.what() << std::endl;
          }
        delete mesh;
        return 1;
      }
#endif
    pmesh = std::make_shared<mfem::ParMesh>(communicator, *mesh);
    mesh->Clear();
    delete mesh;

    if(myRank == 0 && debug_simulation){
      std::cout << "Mesh distributed" << std::endl;
    }
    if (runtime.contains("par_ref_levels"))
      {
        ref_levels = runtime.value("par_ref_levels", 0);
        if((myRank == 0)){
          std::cout << "Parallel mesh refinement levels: " << ref_levels << std::endl;
        }
        for (int lev = 0; lev < ref_levels; lev++)
          {
            pmesh->UniformRefinement();
          }
      }

    if (fluid_domain.enabled)
      {
        try
          {
            shared_meshes = Coupling::SharedFluidMesh::Create(
              pmesh, fluid_domain.attributes, fluid_domain.cut_boundary_name, em_config.attributes);
            bool has_cut = false;
            for (int attribute : shared_meshes->Fluid().bdr_attributes)
              {
                has_cut = has_cut || pmesh->bdr_attributes.Find(attribute) < 0;
              }
            const auto boundaries = runtime.value("conditions", nlohmann::json::object())
              .value("boundary_conditions", nlohmann::json::object());
            if (has_cut && !boundaries.contains(fluid_domain.cut_boundary_name))
              {
                throw std::invalid_argument("Fluid cut has no configured boundary condition: "
                                            + fluid_domain.cut_boundary_name);
              }
            pmesh = shared_meshes->FluidMesh();
          }
        catch (const std::exception &error)
          {
            if ((myRank == 0))
              {
                std::cerr << "Fluid domain extraction failed: " << error.what() << std::endl;
              }
            return 1;
          }
      }

    pmesh->ExchangeFaceNbrData();
    // if (debug_simulation)
    //   {
    //  PrintFacePartitionDiagnostics();
    //   }
#ifdef SUBCELL_FV_BLENDING
    fec0 = std::make_shared<mfem::DG_FECollection>(0, dim);
    fes0 = std::make_shared<mfem::ParFiniteElementSpace>(pmesh.get(), fec0.get());
    fes0->ExchangeFaceNbrData();
#endif

    fec = std::make_shared<mfem::DG_FECollection>(order, dim, btype);
    vfes = std::make_shared<mfem::ParFiniteElementSpace>(pmesh.get(), fec.get(), num_equations, ordering);
    dfes = std::make_unique<mfem::ParFiniteElementSpace>(pmesh.get(), fec.get(), dim, ordering);
    fes = std::make_unique<mfem::ParFiniteElementSpace>(pmesh.get(), fec.get());

    // NOTE: Initial exchange populates some data structures we need to build restrictions
    vfes->ExchangeFaceNbrData();
    dfes->ExchangeFaceNbrData();
    fes->ExchangeFaceNbrData();

    num_dofs_scalar = fes->GetNDofs();
    num_dofs_system = vfes->GetVSize();
    std::int64_t ndofscalar = fes->GetNDofs();
    std::int64_t ndofsys = vfes->GetVSize();
    int points_per_element = std::pow(order+1, dim);
    std::int64_t num_elements_local = ndofscalar / points_per_element;
    std::int64_t num_elements_total = num_elements_local;

    if (debug_simulation && numProcs > 1) {
      for(int irank = 0;irank < numProcs;irank++){
        if(myRank == irank){
          std::cout << "Rank(" << myRank << ") Number of elements: "
                    << num_elements_local << std::endl;
        }
        MPI_Barrier(pmesh->GetComm());
      }
    }
    if(numProcs > 1){
      std::int64_t max_nel = num_elements_local;
      std::int64_t  min_nel = num_elements_local;
      MPI_Allreduce(MPI_IN_PLACE, &max_nel, 1, MPI_LONG_LONG, MPI_MAX, pmesh->GetComm());
      MPI_Allreduce(MPI_IN_PLACE, &min_nel, 1, MPI_LONG_LONG, MPI_MIN, pmesh->GetComm());
      if(myRank == 0){
        std::cout << "Partition NumElements (min, max) = (" << min_nel << ", " << max_nel
                  << ")" << std::endl;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, &num_elements_total, 1, MPI_LONG_LONG, MPI_SUM, pmesh->GetComm());

    if(myRank == 0 && debug_simulation){
      std::cout << "Initial exchanges complete." << std::endl;
    }

    std::vector<std::shared_ptr<mfem::ParGridFunction> > grad_u(dim);
    for(int idim = 0;idim < dim;idim++)
      grad_u[idim] = std::make_shared<mfem::ParGridFunction>(vfes.get());

#ifdef SUBCELL_FV_BLENDING
    mfem::Geometry::Type gtype = vfes->GetTypicalFE()->GetGeomType();
    eta = std::make_shared<mfem::ParGridFunction>(fes0.get());
    alpha = std::make_shared<mfem::ParGridFunction>(fes0.get());
    indicator = std::make_shared<Prandtl::PerssonPeraireIndicator>
      (vfes, fes0, eta, std::make_unique<Prandtl::ModalBasis>(*fec, gtype, order, dim));
    if (runtime.contains("alpha_max"))
      {
        alpha_max = runtime["alpha_max"].get<mfem::real_t>();
      }
    else
      {
        alpha_max = 0.5;
      }
    *alpha = 0.0;
#endif

    rhsOp = Theseus::MakeRHSOperator(runtime, vfes, fes0, pmesh, eta, alpha, grad_u,
                                     indicator, alpha_max);

    if(!rhsOp){
      std::cerr << "Failed to create RHS Operator." << std::endl;
      return 1;
    } else if(myRank == 0 && debug_simulation){
      std::cout << "RHS Operator created." << std::endl;
    }
    if(myRank == 0){
      std::cout << "Theseus RHS Operator:" << std::endl
                << "FlowModel: " << rhsOp->FlowModelName() << std::endl
                << "GasModel:  " << rhsOp->GasModelName() << std::endl
                << "NumFlux:   " << rhsOp->NumFluxName() << std::endl;
    }

    const auto &gasModel = rhsOp->GetGasModelInterface();
    auto stateLayout = gasModel.layout();

    MFEM_VERIFY(num_equations == stateLayout.nequations(),
                "Configured equation count does not match selected gas layout");
    if (InitializeSolution(runtime)) return 1;

    mfem::Vector bc_vector_data;
    mfem::Vector bc_scalar_data;
    mfem::Array<Theseus::BCDescriptor> bc_descriptors;
    std::vector<std::string> boundary_names;
    int boundary_failed = 0;

    if (runtime["conditions"].contains("boundary_conditions"))
      {
        max_bdr_attr = pmesh->bdr_attributes.Max();
        bdr_marker_vector.reserve(max_bdr_attr + 1);
        auto boundaries = runtime["conditions"]["boundary_conditions"];
        for (auto& boundary : boundaries.items())
          {
            std::string boundaryName = boundary.key();
            if (!pmesh->bdr_attribute_sets.AttributeSetExists(boundaryName))
              {
                // This rank has no faces with this boundary name; skip
                continue;
              }
            mfem::Array<int> marker(max_bdr_attr);
            marker = 0;
            // bdr_marker_vector.push_back(Array<int>(max_bdr_attr));
            set_marker = pmesh->bdr_attribute_sets.GetAttributeSetMarker(boundaryName);
            for (int b = 0; b < max_bdr_attr; b++)
              {
                if (set_marker[b])
                  {
                    // bdr_marker_vector.back()[b] = 1;
                    marker[b] = 1;
                  }
              }
            bdr_marker_vector.push_back(marker);

            Theseus::BCDescriptor bc_descr{};
            bc_descr.flags = 0;
            bc_descr.data_index = -1;
            bc_descr.bdr_attr = -1;
            bc_descr.data_kind = int(Theseus::BCDataKind::None);
            bc_descr.type = int(Theseus::BCType::Invalid);

            auto bc_props = boundary.value();  // This is a JSON object.
            std::string type = bc_props["type"].get<std::string>();

            if (type == "symmetry")
              {
                rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                bc_descr.type = int(Theseus::BCType::Symmetry);
                bc_descr.data_kind = int(Theseus::BCDataKind::None);
              }
            else if (type == "axis")
              {
#ifndef AXISYMMETRIC
                MFEM_ABORT("AXIS BC requires axisymmetry build.");
#else
                rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                bc_descr.type = int(Theseus::BCType::Axis);
                bc_descr.data_kind = int(Theseus::BCDataKind::None);
#endif
              }
            else if (type == "slip")
              {
                rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                bc_descr.type = int(Theseus::BCType::SlipWall);
                bc_descr.data_kind = int(Theseus::BCDataKind::None);
              }
            else if (type == "no-slip-adiabatic")
              {
                // if(debug_simulation && (myRank == 0)){
                //  std::cout << "Detected noslip boundary... configuring." << std::endl;
                // }
                bc_descr.type = int(Theseus::BCType::NoSlipAdiab);
                bc_descr.data_kind = int(Theseus::BCDataKind::VectorAndScalarConstant);
                if (bc_props["velocity"].contains("vector"))
                  {
                    std::string velBC_key = bc_props["velocity"]["vector"].get<std::string>();
                    std::string heatBC_key = bc_props["heat"]["scalar"].get<std::string>();
                    // std::string state_key = bc_props["vector"].get<std::string>();
                    auto vel_bc = Prandtl::ConditionFactory::Instance().GetVectorBoundaryCondition(velBC_key);
                    auto heat_bc = Prandtl::ConditionFactory::Instance().GetScalarBoundaryCondition(heatBC_key);

                    mfem::Vector bc_data(vel_bc.Size() + 1);
                    std::ostringstream Ostr;
                    Ostr << "Wall velocity: < ";
                    for(int ivec = 0;ivec < vel_bc.Size();ivec++){
                      bc_data[ivec] = vel_bc[ivec];
                      Ostr << vel_bc[ivec] << " ";
                    }
                    Ostr << ">" << std::endl;
                    Ostr << "Heat: " << heat_bc << std::endl;
                    bc_data[vel_bc.Size()] = heat_bc;
                    bc_descr.data_index = Theseus::AppendBCVectorPayload(bc_vector_data, bc_data);
                    Ostr << "bc_vector_data index: " << bc_descr.data_index << std::endl
                         << "BC Data So Far: [";
                    for(int ivec=0;ivec < bc_vector_data.Size();ivec++){
                      Ostr << bc_vector_data[ivec] << " ";
                    }
                    Ostr << "]" << std::endl;
                    // std::cout << Ostr.str();
                    rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                  }
                else if (bc_props["velocity"].contains("function"))
                  {
                    std::cerr << "Unsupported BC type: noslip-adiabatic w/function or time dep." << std::endl;
                    return 1;
                    std::shared_ptr<mfem::VectorFunctionCoefficient> velBC;
                    std::shared_ptr<mfem::FunctionCoefficient> heatBC;

                    std::string velBC_key = bc_props["velocity"]["function"].get<std::string>();
                    std::string heatBC_key = bc_props["heat"]["function"].get<std::string>();

                    bool td;
                    if (bc_props["velocity"].contains("time_dependent"))
                      {
                        td = bc_props["velocity"]["time_dependent"].get<bool>();
                      }
                    else
                      {
                        td = false;
                      }

                    signature = bc_props["velocity"]["signature"].get<int>();
                    if (signature == 0)
                      {
                        velBC = std::make_shared<mfem::VectorFunctionCoefficient>
                          (dim, Prandtl::ConditionFactory::Instance().GetVectorFunctionBoundaryCondition0(velBC_key)());
                      }
                    else if (signature == 1)
                      {
                        mfem::real_t x1 = bc_props["velocity"]["params"].value("x1", 0.0);
                        velBC = std::make_shared<mfem::VectorFunctionCoefficient>
                          (dim, Prandtl::ConditionFactory::Instance().GetVectorFunctionBoundaryCondition1(velBC_key)(x1));
                      }
                    else if (signature == 2)
                      {
                        mfem::real_t x1 = bc_props["velocity"]["params"].value("x1", 0.0);
                        mfem::real_t x2 = bc_props["velocity"]["params"].value("x2", 0.0);
                        velBC = std::make_shared<mfem::VectorFunctionCoefficient>
                          (dim, Prandtl::ConditionFactory::Instance().GetVectorFunctionBoundaryCondition2(velBC_key)(x1, x2));
                      }
                    else
                      {
                        std::cerr << "Error: Invalid boundary condition signature." << std::endl;
                        return 1;
                      }

                    signature = bc_props["heat"]["signature"].get<int>();
                    if (signature == 0)
                      {
                        if (td)
                          {
                            heatBC = std::make_shared<mfem::FunctionCoefficient>
                              (Prandtl::ConditionFactory::Instance().GetScalarTDFunctionBoundaryCondition0(heatBC_key)());
                          }
                        else
                          {
                            heatBC = std::make_shared<mfem::FunctionCoefficient>
                              (Prandtl::ConditionFactory::Instance().GetScalarFunctionBoundaryCondition0(heatBC_key)());
                          }
                      }
                    else if (signature == 1)
                      {
                        mfem::real_t x1 = bc_props["heat"]["params"].value("x1", 0.0);
                        if (td)
                          heatBC = std::make_shared<mfem::FunctionCoefficient>
                            (Prandtl::ConditionFactory::Instance().GetScalarTDFunctionBoundaryCondition1(heatBC_key)(x1));
                        else
                          {
                            heatBC = std::make_shared<mfem::FunctionCoefficient>
                              (Prandtl::ConditionFactory::Instance().GetScalarFunctionBoundaryCondition1(heatBC_key)(x1));
                          }
                      }
                    else if (signature == 2)
                      {
                        mfem::real_t x1 = bc_props["heat"]["params"].value("x1", 0.0);
                        mfem::real_t x2 = bc_props["heat"]["params"].value("x2", 0.0);
                        if (td)
                          heatBC = std::make_shared<mfem::FunctionCoefficient>
                            (Prandtl::ConditionFactory::Instance().GetScalarTDFunctionBoundaryCondition2(heatBC_key)(x1, x2));
                        else
                          {
                            heatBC = std::make_shared<mfem::FunctionCoefficient>
                              (Prandtl::ConditionFactory::Instance().GetScalarFunctionBoundaryCondition2(heatBC_key)(x1, x2));
                          }
                      }
                    else
                      {
                        std::cerr << "Error: Invalid boundary condition signature." << std::endl;
                        return 1;
                      }
                    rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());

                  }
                else
                  {
                    std::cerr << "Error: Invalid boundary condition type specified." << std::endl;
                    return 1;
                  }
              }
            else if (type == "no-slip-isothermal")
              {
                bc_descr.type = int(Theseus::BCType::NoSlipIso);
                bc_descr.data_kind = int(Theseus::BCDataKind::VectorAndScalarConstant);
                if (!(bc_props.contains("velocity") && (bc_props["velocity"].contains("vector") || bc_props["velocity"].contains("value")) &&
                      bc_props.contains("temperature") && (bc_props["temperature"].contains("scalar") || bc_props["temperature"].contains("value"))))
                  { std::cerr << "Error: no-slip-isothermal requires velocity (vector or value) and temperature (scalar or value)." << std::endl; return 1; }
                {
                  mfem::Vector vel_bc(dim); vel_bc=0.0;
                  if (bc_props["velocity"].contains("value")) {
                    const auto values=bc_props["velocity"]["value"].get<std::vector<double>>();
                    MFEM_VERIFY(values.size()==size_t(dim), "Wall velocity dimension mismatch");
                    for(int d=0;d<dim;++d) {
                      MFEM_VERIFY(std::isfinite(values[d]), "Wall velocity must be finite");
                      vel_bc[d]=values[d];
                    }
                  } else vel_bc=Prandtl::ConditionFactory::Instance().GetVectorBoundaryCondition(
                    bc_props["velocity"]["vector"].get<std::string>());
                  const double temp_bc=bc_props["temperature"].contains("value") ?
                    bc_props["temperature"]["value"].get<double>() :
                    Prandtl::ConditionFactory::Instance().GetScalarBoundaryCondition(
                      bc_props["temperature"]["scalar"].get<std::string>());
                  MFEM_VERIFY(std::isfinite(temp_bc) && temp_bc>0, "Wall temperature must be positive");

                  mfem::Vector bc_data(vel_bc.Size() + 1);
                  std::ostringstream Ostr;
                  Ostr << "Wall velocity: < ";
                  for(int ivec = 0;ivec < vel_bc.Size();ivec++){
                    bc_data[ivec] = vel_bc[ivec];
                    Ostr << vel_bc[ivec] << " ";
                  }
                  Ostr << ">" << std::endl;
                  Ostr << "Wall temperature: " << temp_bc << std::endl;
                  bc_data[vel_bc.Size()] = temp_bc;
                  bc_descr.data_index = Theseus::AppendBCVectorPayload(bc_vector_data, bc_data);
                  Ostr << "bc_vector_data index: " << bc_descr.data_index << std::endl
                       << "BC Data So Far: [";
                  for(int ivec=0;ivec < bc_vector_data.Size();ivec++){
                    Ostr << bc_vector_data[ivec] << " ";
                  }
                  Ostr << "]" << std::endl;
                  if(debug_simulation && (myRank == 0)){
                    std::cout << Ostr.str();
                  }
                  rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                }
              }
            else if (type == "characteristic-inlet" || type == "characteristic-radial-inlet" ||
                     type == "characteristic-pressure-outlet" || type == "characteristic-total-inlet" ||
                     type == "frozen-total-inlet")
              {
                try
                  {
                    const auto payload = ParseLocalCharacteristicBoundary(bc_props, gasModel);
                    bc_descr.type = int(type == "characteristic-pressure-outlet" ? BCType::CharacteristicPressure :
                        (type == "characteristic-total-inlet" ? BCType::CharacteristicTotal :
                         (type == "frozen-total-inlet" ? BCType::FrozenTotal : BCType::CharacteristicReference)));
                    bc_descr.data_kind = int(payload.kind);
                    bc_descr.data_index = AppendBCVectorPayload(bc_vector_data, payload.values);
                    rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                  }
                catch (const std::exception &error)
                  {
                    std::cerr << "Boundary '" << boundaryName << "': " << error.what() << std::endl;
                    boundary_failed = 1;
                  }
              }
            else if (type == "exterior-state" || type == "radial-profile" || type == "point-exterior-state")
              {
                try
                  {
                    const auto payload = ParseBoundaryState(bc_props, gasModel);
                    bc_descr.type = int(BCType::PrescribedState);
                    bc_descr.data_kind = int(payload.kind);
                    bc_descr.data_index = AppendBCVectorPayload(bc_vector_data, payload.values);
                    rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                  }
                catch (const std::exception &error)
                  {
                    std::cerr << "Boundary '" << boundaryName << "': " << error.what() << std::endl;
                    boundary_failed = 1;
                  }
              }
            else if (type == "cpg-exterior-state" || type == "cpg-radial-profile")
              {
                const auto model=to_lower(runtime.value("gas_model",std::string("cpg")));
                MFEM_VERIFY(dim==2 && num_equations==4 &&
                            (model=="cpg" || model=="ideal" || model=="ideal_gas" || model.empty()),
                            "CPG exterior BC requires 2D CPG; LTE is not supported");
                const double pressure=bc_props.at("pressure").get<double>();
                const double gamma=runtime.value("gamma",1.4), R=runtime.value("R_gas",287.05);
                CPGState(pressure,300,0,0,gamma,R); // validate thermodynamic parameters
                mfem::Vector payload;
                if(type=="cpg-radial-profile") {
                  const auto profile=RadialProfile::Read(bc_props.at("file").get<std::string>(),
                                                        bc_props.value("flag",0));
                  payload.SetSize(4+4*profile.rows.size());
                  payload[0]=pressure; payload[1]=gamma; payload[2]=R;
                  payload[3]=profile.rows.size();
                  for(size_t i=0;i<profile.rows.size();++i)
                    for(int q=0;q<4;++q) payload[4+4*i+q]=profile.rows[i][q];
                  bc_descr.data_kind=int(BCDataKind::RadialCPG);
                } else {
                  const auto state=CPGState(pressure,bc_props.at("temperature").get<double>(),
                                            bc_props.value("ux",0.0),bc_props.value("ur",0.0),gamma,R);
                  payload.SetSize(4);
                  for(int q=0;q<4;++q) payload[q]=state[q];
                  bc_descr.data_kind=int(BCDataKind::VectorConstant);
                }
                bc_descr.type=int(BCType::PrescribedState);
                bc_descr.data_index=AppendBCVectorPayload(bc_vector_data,payload);
                rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
              }
            else if (type == "supersonic-outflow")
              {
                rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                bc_descr.type = int(Theseus::BCType::SupersonicOutflow);
                bc_descr.data_kind = int(Theseus::BCDataKind::None);
              }
            else if (type == "supersonic-inflow")
              {
                if (bc_props.contains("vector"))
                  {
                    std::string state_key = bc_props["vector"].get<std::string>();
                    mfem::Vector bc_state = Prandtl::ConditionFactory::Instance().GetVectorBoundaryCondition(state_key);
                    rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                    const int data_offset = Theseus::AppendBCVectorPayload(bc_vector_data, bc_state);
                    bc_descr.type = int(Theseus::BCType::SupersonicInflow);
                    bc_descr.data_kind = int(Theseus::BCDataKind::VectorConstant);
                    bc_descr.data_index = data_offset;
                  }
                else
                  {
                    std::cerr << "Unsupported BC type: time-dependent" << std::endl;
                    return 1;
                    std::string state_key = bc_props["function"].get<std::string>();
                    signature = bc_props["signature"].get<int>();
                    std::shared_ptr<mfem::VectorFunctionCoefficient> stateBC;
                    bool td;
                    if (bc_props.contains("time_dependent"))
                      {
                        td = bc_props["time_dependent"].get<bool>();
                      }
                    else
                      {
                        td = false;
                      }

                    if (signature == 0)
                      {
                        if (td)
                          {
                            stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                              (num_equations,
                               Prandtl::ConditionFactory::Instance().GetVectorTDFunctionBoundaryCondition0(state_key)());
                          }
                        else
                          {
                            stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                              (num_equations,
                               Prandtl::ConditionFactory::Instance().GetVectorFunctionBoundaryCondition0(state_key)());
                          }

                      }
                    else if (signature == 1)
                      {
                        mfem::real_t x1 = bc_props["params"].value("x1", 0.0);
                        if (td)
                          stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                            (num_equations,
                             Prandtl::ConditionFactory::Instance().GetVectorTDFunctionBoundaryCondition1(state_key)(x1));
                        else
                          {
                            stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                              (num_equations,
                               Prandtl::ConditionFactory::Instance().GetVectorFunctionBoundaryCondition1(state_key)(x1));
                          }
                      }
                    else if (signature == 2)
                      {
                        mfem::real_t x1 = bc_props["params"].value("x1", 0.0);
                        mfem::real_t x2 = bc_props["params"].value("x2", 0.0);
                        if (td)
                          {
                            stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                              (num_equations,
                               Prandtl::ConditionFactory::Instance().GetVectorTDFunctionBoundaryCondition2(state_key)(x1, x2));
                          }
                        else
                          {
                            stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                              (num_equations,
                               Prandtl::ConditionFactory::Instance().GetVectorFunctionBoundaryCondition2(state_key)(x1, x2));
                          }

                      }
                    else
                      {
                        std::cerr << "Error: Invalid boundary condition signature." << std::endl;
                        return 1;
                      }
                    rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                  }
              }
            else if (type == "specified-state")
              {
                std::cerr << "Unsupported BC type: specified-state" << std::endl;
                return 1;
                if (bc_props.contains("vector"))
                  {
                    std::string state_key = bc_props["vector"].get<std::string>();
                    rhsOp->AddBdrFaceMarker(bdr_marker_vector.back());
                  }
                else
                  {
                    std::string state_key = bc_props["function"].get<std::string>();
                    signature = bc_props["signature"].get<int>();
                    std::shared_ptr<mfem::VectorFunctionCoefficient> stateBC;
                    bool td;
                    if (bc_props.contains("time_dependent"))
                      {
                        td = bc_props["time_dependent"].get<bool>();
                      }
                    else
                      {
                        td = false;
                      }

                    if (signature == 0)
                      {
                        if (td)
                          {
                            stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                              (num_equations,
                               Prandtl::ConditionFactory::Instance().GetVectorTDFunctionBoundaryCondition0(state_key)());
                          }
                        else
                          {
                            stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                              (num_equations,
                               Prandtl::ConditionFactory::Instance().GetVectorFunctionBoundaryCondition0(state_key)());
                          }

                      }
                    else if (signature == 1)
                      {
                        mfem::real_t x1 = bc_props["params"].value("x1", 0.0);
                        if (td)
                          stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                            (num_equations,
                             Prandtl::ConditionFactory::Instance().GetVectorTDFunctionBoundaryCondition1(state_key)(x1));
                        else
                          {
                            stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                              (num_equations,
                               Prandtl::ConditionFactory::Instance().GetVectorFunctionBoundaryCondition1(state_key)(x1));
                          }
                      }
                    else if (signature == 2)
                      {
                        mfem::real_t x1 = bc_props["params"].value("x1", 0.0);
                        mfem::real_t x2 = bc_props["params"].value("x2", 0.0);
                        if (td)
                          {
                            stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                              (num_equations,
                               Prandtl::ConditionFactory::Instance().GetVectorTDFunctionBoundaryCondition2(state_key)(x1, x2));
                          }
                        else
                          {
                            stateBC = std::make_shared<mfem::VectorFunctionCoefficient>
                              (num_equations,
                               Prandtl::ConditionFactory::Instance().GetVectorFunctionBoundaryCondition2(state_key)(x1, x2));
                          }

                      }
                    else
                      {
                        std::cerr << "Error: Invalid boundary condition signature." << std::endl;
                        return 1;
                      }
                  }
              }
            else
              {
                std::cerr << "Error: Invalid boundary condition type specified." << std::endl;
                return 1;
              }
            bc_descriptors.Append(bc_descr);
            boundary_names.push_back(boundaryName);
          }
      }

    int any_boundary_failed = 0;
    MPI_Allreduce(&boundary_failed, &any_boundary_failed, 1, MPI_INT, MPI_MAX, pmesh->GetComm());
    if (any_boundary_failed) return 1;

    if(myRank == 0 && debug_simulation){
      std::cout << "Boundary conditions configured." << std::endl;
    }

    // Set up the operator cache
    rhsOp->SetBCDescriptorData(bc_descriptors, bc_scalar_data, bc_vector_data, boundary_names);
    try
      {
        auto sources = Theseus::Sources::CreateConfigured(
          runtime, num_equations, dim, AxisymmetricGeometry::enabled);
#ifdef THESEUS_WITH_FLUX
        Sources::ElectromagneticPowerSource *em_source = nullptr;
        if (em_config.enabled)
          {
            if (!sources)
              {
                sources = std::make_unique<Sources::System>();
              }
            auto owned_source = std::make_unique<Sources::ElectromagneticPowerSource>();
            em_source = owned_source.get();
            sources->Add(std::move(owned_source));
          }
#endif
        rhsOp->SetSources(std::move(sources));
        rhsOp->Finalize(t);
#ifdef THESEUS_WITH_FLUX
        if (em_config.enabled)
          {
            em_runtime = std::make_unique<Coupling::FluxRuntime>(
              *shared_meshes, em_config, order, *em_source, *sol,
              *rhsOp, t, output_file_path,
              checkpoint_config.LoadEnabled() ? ti : -1, worker_job.get(), runtime);
            if (checkpoint_config.LoadEnabled())
              {
                em_runtime->LoadCheckpoint(checkpoint_config.CycleDirectory(ti), t, ti);
              }
          }
#endif
      }
    catch (const std::exception &error)
      {
        std::cerr << error.what() << std::endl;
        return 1;
      }

    if(myRank == 0 && debug_simulation){
      std::cout << "Theseus RHS Operator finalized." << std::endl;
    }

    if ((myRank == 0))
      {
        std::cout << "The Number of Equations being Solved: " << num_equations << std::endl
                  << "The Total Number of Order " << order << " Elements in the Simulation: "
                  << num_elements_total << std::endl
                  << "The Number of Nodes per Element: "
                  << points_per_element << std::endl
                  << "The Total Number of DOFs in the Simulation (All Eqns/All Ranks): "
                  << num_elements_total*points_per_element*num_equations << std::endl
                  << "Per Rank Averages:" << std::endl
                  << "  Number of elements:     " << num_elements_total / numProcs << std::endl
                  << "  Number of nodes:        " << num_dofs_scalar << std::endl
                  << "  Total DOFs (all eqns):  " << num_dofs_system << std::endl;
      }

    ode_solver->Init(*rhsOp);

    rho.MakeRef(fes.get(), *sol, offset_mass(stateLayout));
    mom.MakeRef(dfes.get(), *sol, offset_momentum(stateLayout));
    energy.MakeRef(fes.get(), *sol, offset_energy(stateLayout));

    if (visualize)
      {
        visualization_fields = std::make_unique<VisualizationFields>(
          visualization_config, *fes, *dfes, rho, alpha.get());

        if (paraview &&
            visualization_config.MeshMode() == VisualizationMeshMode::gll_subcells)
          {
            const mfem::Geometry::Type tensor_geometry =
              dim == 1 ? mfem::Geometry::SEGMENT :
              dim == 2 ? mfem::Geometry::SQUARE : mfem::Geometry::CUBE;
            for (int element = 0; element < pmesh->GetNE(); element++)
              {
                MFEM_VERIFY(pmesh->GetElementBaseGeometry(element) == tensor_geometry,
                            "Visualization mesh mode 'gll_subcells' supports only "
                            "tensor-product segment, quadrilateral, or hexahedral elements");
              }
          }

        if (paraview)
          {
            pd = std::make_unique<mfem::ParaViewDataCollection>(paraview_folder, pmesh.get());
            pd->SetPrefixPath(output_file_path);
            pd->UseRestartMode(checkpoint_config.LoadEnabled());
            visualization_fields->Register(*pd);
            pd->SetLevelsOfDetail(order);
            pd->SetDataFormat(mfem::VTKFormat::BINARY);
            pd->SetHighOrderOutput(
                                   visualization_config.MeshMode() == VisualizationMeshMode::vtk_high_order);
          }
        else if (visit)
          {
            vd = std::make_unique<mfem::VisItDataCollection>(paraview_folder, pmesh.get());
            vd->SetPrefixPath(output_file_path);
            vd->SetPrecision(precision);
            vd->SetFormat(mfem::DataCollection::PARALLEL_FORMAT);

            visualization_fields->Register(*vd);
          }
      }


    return 0;
  }

  int Simulation::InitializeSolution(const nlohmann::json &runtime)
  {
    int initialization_failed = 0;
    try
      {
        // Checkpoints are already conservative: do not parse unused IC input.
        if (checkpoint_config.LoadEnabled())
          LoadCheckpoint();
        else
          {
            const auto &gas = rhsOp->GetGasModelInterface();
            // Local ownership bounds any captured gas reference to projection.
            auto initial = MakeInitialCondition(runtime.at("conditions").at("initial_conditions"),runtime,gas);
            sol = std::make_shared<mfem::ParGridFunction>(vfes.get());
            sol->ProjectCoefficient(*initial);
            t = 0.0;
            ti = 0;
            if (myRank==0 && debug_simulation)
              std::cout << "Run is not a restart: (step=0, t=0)" << std::endl;
          }
      }
    catch (const std::exception &error)
      {
        std::cerr << "Initial state on rank " << myRank << ": " << error.what() << std::endl;
        initialization_failed = 1;
      }
    // This is a startup collective, never part of the RHS/timestep path. A bad
    // rank-local sample must not leave other ranks entering finalization alone.
    int any_initialization_failed = 0;
    MPI_Allreduce(&initialization_failed,&any_initialization_failed,1,
                  MPI_INT,MPI_MAX,pmesh->GetComm());
    if (any_initialization_failed) return 1;
    return 0;
  }

  void Simulation::Run()
  {
    if ((myRank == 0))
      {
        std::cout << "================================================" << std::endl
                  << "Theseus::Simulation Running " << std::endl
                  << "================================================" << std::endl;
      }
    const auto execution_start = std::chrono::steady_clock::now();
    const auto elapsed_wallclock = [&execution_start]()
    {
      return std::chrono::duration<double>(
        std::chrono::steady_clock::now() - execution_start).count();
    };
    OutputSchedule visualization_schedule(visualization_config.Intervals(), t, ti, 0.0);
    OutputSchedule checkpoint_schedule(checkpoint_config.Intervals(), t, ti, 0.0);
    if ((myRank == 0))
      {
        const auto print_schedule = [](const char *name, bool enabled,
                                       const std::filesystem::path &directory,
                                       const OutputIntervals &intervals, double next_time)
        {
          std::cout << name << ": " << (enabled ? "enabled" : "disabled");
          if (enabled)
            {
              std::cout << ", directory " << directory;
              if (intervals.simulation_time)
                {
                  std::cout << ", simulation-time interval " << *intervals.simulation_time
                            << ", next time " << next_time;
                }
              if (intervals.steps)
                {
                  std::cout << ", step interval " << *intervals.steps << " (global cycle multiples)";
                }
              if (intervals.wallclock_seconds)
                {
                  std::cout << ", wallclock interval " << *intervals.wallclock_seconds << " seconds";
                }
              if (!intervals.simulation_time && !intervals.steps && !intervals.wallclock_seconds)
                {
                  std::cout << ", no periodic writes";
                }
              std::cout << "; fresh initial state and clean completion after new steps";
            }
          std::cout << std::endl;
        };
        print_schedule("Visualization", visualize,
                       std::filesystem::path(output_file_path) / paraview_folder,
                       visualization_config.Intervals(), visualization_schedule.NextTime());
        print_schedule("Checkpoint", checkpoint_config.SaveEnabled(), checkpoint_config.Directory(),
                       checkpoint_config.Intervals(), checkpoint_schedule.NextTime());
      }

    IntegralMeasures diag;
    diag.mass = 0.0;
    diag.ke = 0.0;
    diag.en = 0.0;
    diag.max_press = 0.0;
    diag.min_press = 0.0;
    diag.max_dens = 0.0;
    diag.min_dens = 0.0;
    diag.max_temp = 0.0;
    diag.min_temp = 0.0;

    rhsOp->ComputeIntegralMeasures(*sol, diag);

    Theseus::IntegralMeasures diag0 = rhsOp->GetIntegralMeasuresBaseline();

    auto global_stability = [this](StabilityEstimate estimate)
    {
      mfem::real_t rates[3] = {estimate.advective_rate, estimate.surface_rate,
                               estimate.diffusive_rate};
      MPI_Allreduce(MPI_IN_PLACE, rates, 3,
                    mfem::MPITypeMap<mfem::real_t>::mpi_type,
                    MPI_MAX, pmesh->GetComm());
      estimate.advective_rate = rates[0];
      estimate.surface_rate = rates[1];
      estimate.diffusive_rate = rates[2];
      return estimate;
    };

    StabilityEstimate stability;
    if (variable_dt)
      {
        {
          Theseus::ScopedTimer timer("EstimateStabilityInitial");
          stability = global_stability(rhsOp->EstimateStability(*sol));
        }
        MFEM_VERIFY(stability.TotalRate() > 0.0,
                    "The stability rate must be positive for variable timestepping.");
        dt = cfl / stability.TotalRate();
        if((myRank == 0)){
          std::cout << "Target CFL: " << cfl << std::endl
                    << "Initial Timestep DT: " << dt << std::endl;
        }
      } else {
      if((myRank == 0)){
        std::cout << "Fixed Timestep DT: " << dt << std::endl;
      }
    }

    // Clock the simulation?
    if (clock_simulation)
      {
        mfem::tic_toc.Clear();
        mfem::tic_toc.Start();
      }

    if ((myRank == 0))
      {
        std::cout << "Total Mass:           " << diag0.mass << std::endl
                  << "Total Energy:         " << diag0.en << std::endl
                  << "Total Kinetic Energy: " << diag0.ke << std::endl;
      }
    // Rank zero selects both outputs before any rank starts writing.
    int initial_output[2] = {0, 0};
    if ((myRank == 0) && !checkpoint_config.LoadEnabled())
      {
        initial_output[0] = visualize;
        initial_output[1] = checkpoint_config.SaveEnabled();
      }
    MPI_Bcast(initial_output, 2, MPI_INT, 0, pmesh->GetComm());
    if (initial_output[0])
      {
        if((myRank == 0)){
          std::cout << "Writing initial soln..." << std::endl;
        }
        {
          Theseus::ScopedTimer timer("VisInit");

          UpdateVisualizationFields();

          SaveVisualization();
          visualization_schedule.RecordWrite(t, ti, elapsed_wallclock());
        }
        if((myRank == 0)){
          std::cout << "Done writing initial soln." << std::endl;
        }
      }


    if (initial_output[1])
      {
        SaveCheckpoint();
        checkpoint_schedule.RecordWrite(t, ti, elapsed_wallclock());
      }
    done = TimeEventReached(t, t_final) || StepLimitReached(ti, nsteps_max);

    if((myRank == 0)){
      std::cout << "Timestepping ..." << std::endl;
    }
    {
      TimestepTimer timestep_timer(pmesh->GetComm());
      ScopedTimer timestepping_timer("Timestepping");
      auto last_report_time = std::chrono::steady_clock::now();
      int last_report_cycle = ti;
      while (!done)
        {

          if (debug_simulation)
            {
              MPI_Barrier(pmesh->GetComm());
              if((myRank == 0)){
                std::cout << "############################################"
                          << std::endl
                          << "[TIME STEP = " << ti << ", TIME = " << t << "]"
                          << std::endl
                          << "############################################"
                          << std::endl;
              }
            }

#ifdef THESEUS_WITH_FLUX
          if (em_runtime)
            {
              em_runtime->RefreshIfDue(t);
            }
#endif
          // Preserve the nominal fixed/variable step.  Only dt_real is shortened
          // to land exactly on output, checkpoint and EM refresh events.
          const mfem::real_t next_visualization = visualize
            ? visualization_schedule.NextTime() : mfem::infinity();
          const mfem::real_t next_checkpoint = checkpoint_config.SaveEnabled()
            ? checkpoint_schedule.NextTime() : mfem::infinity();
          dt_real = LimitTimeStepToEvents(dt, t,
                                          {t_final, next_visualization, next_checkpoint});

#ifdef THESEUS_WITH_FLUX
          if (em_runtime)
            {
              dt_real = em_runtime->LimitStep(t, dt_real);
            }
#endif

          // Perform the time step
          if(ti > 1){
            timestep_timer.Start();
          }
          {
            Theseus::ScopedTimer timer("Timestep");
            if (rhsOp->HasSources()) { rhsOp->SetStepSize(dt_real); }
            ode_solver->Step(*sol, t, dt_real);
          }
          if(ti > 1){
            timestep_timer.Stop();
          }
          ti++;

          const bool print_diagnostics = (ti % print_interval == 0) || debug_simulation;
          const bool check_fixed_cfl = !variable_dt
            && ((ti % cfl_check_interval == 0) || debug_simulation);
          if (print_diagnostics){
            rhsOp->ComputeIntegralMeasures(*sol, diag);
          }
          mfem::real_t nominal_cfl = 0.0;
          mfem::real_t actual_cfl = 0.0;
          if (variable_dt || check_fixed_cfl)
            {
              {
                Theseus::ScopedTimer timer("EstimateStability");
                stability = global_stability(rhsOp->EstimateStability(*sol));
              }
              if(variable_dt){
                MFEM_VERIFY(stability.TotalRate() > 0.0,
                            "The stability rate must be positive for variable timestepping.");
                const mfem::real_t estimated_dt = cfl / stability.TotalRate();
                dt = std::min(estimated_dt, max_dt_growth * dt);
              } else {
                nominal_cfl = stability.CFL(dt_fixed);
                actual_cfl = stability.CFL(dt_real);
                if ((myRank == 0))
                  {
                    std::cout << "Estimated CFL: " << nominal_cfl;
                    if (dt_real < dt_fixed)
                      std::cout << " (actual shortened-step CFL: " << actual_cfl << ")";
                    std::cout << std::endl;
                  }
              }

              if(debug_simulation && (myRank == 0)){
                std::cout << "Stability rates (volume, surface, diffusive, total): ("
                          << stability.advective_rate << ", "
                          << stability.surface_rate << ", "
                          << stability.diffusive_rate << ", "
                          << stability.TotalRate() << ")" << std::endl;
              }

            }

          // Check for completion
          done = TimeEventReached(t, t_final) || StepLimitReached(ti, nsteps_max);

          // Check for NaN/Inf values?
          if (nancheck && ti % nancheck_steps == 0)
            {
              // Read through the owning state: the density view has independent
              // memory-validity flags that may be stale after a device step.
              const auto *density = sol->HostRead()
                + offset_mass(rhsOp->GetGasModelInterface().layout());
              for (int i = 0; i < rho.Size(); ++i)
                {
                  const auto val = density[i];
                  if (std::isnan(val) || std::isinf(val))
                    {
                      MFEM_ABORT("NaN/Inf Detected at Time Step " + std::to_string(ti) +
                                 " on Rank " + std::to_string(myRank));
                      break;
                    }
                }
            }
          if (visualize || checkpoint_config.SaveEnabled())
            {
              int output_due[2] = {0, 0};
              if ((myRank == 0))
                {
                  const double wallclock = elapsed_wallclock();
                  output_due[0] = visualize && visualization_schedule.StepsSinceWrite(ti)
                    && (done || visualization_schedule.Due(t, ti, wallclock));
                  output_due[1] = checkpoint_config.SaveEnabled()
                    && checkpoint_schedule.StepsSinceWrite(ti)
                    && (done || checkpoint_schedule.Due(t, ti, wallclock));
                }
              MPI_Bcast(output_due, 2, MPI_INT, 0, pmesh->GetComm());

              if (output_due[0])
                {
                  UpdateVisualizationFields();
                  SaveVisualization();
                  visualization_schedule.RecordWrite(t, ti, elapsed_wallclock());
                }
              if (output_due[1])
                {
                  SaveCheckpoint();
                  checkpoint_schedule.RecordWrite(t, ti, elapsed_wallclock());
                }
            }

          if (ti % print_interval == 0 || debug_simulation)
            {
              mfem::real_t ke0 = diag0.ke;
              if(ke0 == 0.0){ ke0 = 1.0; };
              if ((myRank == 0))
                {
                  const auto report_time = std::chrono::steady_clock::now();
                  const double elapsed_seconds =
                    std::chrono::duration<double>(report_time - last_report_time).count();
                  const int completed_steps = ti - last_report_cycle;
                  std::ostringstream Ostr;
                  const auto diagnostic_precision = Ostr.precision();
                  Ostr.precision(std::numeric_limits<mfem::real_t>::max_digits10);
                  Ostr << "time step: " << ti << ", time: " << t;
                  if(variable_dt){
                    Ostr << ", dt: " << dt;
                  }
                  Ostr.precision(diagnostic_precision);
                  Ostr << std::endl
                       << "rho(" << diag.min_dens << "," << diag.max_dens << "), "
                       << "p(" << diag.min_press << "," << diag.max_press << "), "
                       << "T(" << diag.min_temp << "," << diag.max_temp << ")" << std::endl
                       << "TotalChange: Mass: " << (diag.mass - diag0.mass) / diag0.mass
                       << ", Energy: " <<  (diag.en - diag0.en) / diag0.en
                       << ", K.E.: " << (diag.ke - diag0.ke) / ke0 << std::endl;
                  WriteProgressReport(std::cout, Ostr.str(), completed_steps, elapsed_seconds);
                  last_report_time = report_time;
                  last_report_cycle = ti;
                }
            }
        }
      timestep_timer.Finalize();
    }
    if((myRank == 0)){
      std::cout << "Timestepping done." << std::endl;
    }
    if (exact_solution)
      {
        exact_solution->SetTime(t);
        mfem::FunctionCoefficient cylindrical_weight(
                                                     [](const mfem::Vector &x) {
                                                       return AxisymmetricGeometry::MeasureMultiplier(
                                                                                                      AxisymmetricGeometry::enabled,
                                                                                                      AxisymmetricGeometry::enabled ?
                                                                                                      AxisymmetricGeometry::Radius(x.GetData()) : 0.0);
                                                     });
        const mfem::real_t l1_error =
          sol->ComputeLpError(1.0, *exact_solution, &cylindrical_weight);
        const mfem::real_t l2_error =
          sol->ComputeLpError(2.0, *exact_solution, &cylindrical_weight);
        if ((myRank == 0))
          {
            std::cout << "Exact L1 Error: " << l1_error << std::endl
                      << "Exact L2 Error: " << l2_error << std::endl;
          }
      }

    // VectorFunctionCoefficient u_final(num_equations,
    //    Prandtl::ConditionFactory::Instance().\
    // GetVectorTDFunctionBoundaryCondition1("AcousticWaveExactSolution")(1.4));
    // u_final.SetTime(1.0);
    // mfem::ParGridFunction u_final_gf(vfes.get());
    // u_final_gf.ProjectCoefficient(u_final);
    // if ((myRank == 0))
    // {
    //     std::cout << "L1 Error: " << error_L1 << std::endl;
    //     std::cout << "L2 Error: " << error_L2 << std::endl;
    //     std::cout << "Linf Error: " << error_Linf << std::endl;
    // }

    // Stop the clock if enabled
    if (clock_simulation)
      {
        mfem::tic_toc.Stop();
        if ((myRank == 0))
          {
            std::cout << "================================================" << std::endl
                      << "Theseus Simulation Completed in " << mfem::tic_toc.RealTime()
                      << " [s]" << std::endl
                      << "================================================" << std::endl;
          }
      }
    else
      {
        if ((myRank == 0))
          {
            std::cout << "================================================" << std::endl
                      << "Theseus Simulation Completed" << std::endl
                      << "================================================" << std::endl;
          }
      }
  }

  void Simulation::UpdateVisualizationFields()
  {
    Theseus::ScopedTimer timer("VisualizationFields");
    visualization_fields->Update(*sol, rhsOp->GetGasModelInterface());
  }

  void Simulation::SaveVisualization()
  {
    if (paraview)
      {
        pd->SetCycle(ti);
        pd->SetTime(t);
        if (visualization_config.MeshMode() == VisualizationMeshMode::gll_subcells)
          {
            ScopedGeometryRefinerType refiner_type(mfem::Quadrature1D::GaussLobatto);
            pd->Save();
          }
        else
          {
            pd->Save();
          }
      }
    else if (visit)
      {
        vd->SetCycle(ti);
        vd->SetTime(t);
        vd->Save();
      }
  }

  CheckpointCompatibility Simulation::CurrentCheckpointCompatibility() const
  {
#ifdef AXISYMMETRIC
    constexpr bool axisymmetric = true;
#else
    constexpr bool axisymmetric = false;
#endif
    return {numProcs,
            order,
            dim,
            num_equations,
            static_cast<int>(sizeof(mfem::real_t)),
            static_cast<long long>(pmesh->GetGlobalNE()),
            static_cast<long long>(vfes->GlobalVSize()),
            axisymmetric};
  }

  void Simulation::LoadCheckpoint()
  {
    const int requested_cycle = checkpoint_config.Cycle();
    const auto metadata_file = checkpoint_config.MetadataFile(requested_cycle);
    std::ifstream metadata_stream(metadata_file);
    MFEM_VERIFY(metadata_stream, "Failed to open checkpoint metadata: " << metadata_file);

    nlohmann::json metadata;
    metadata_stream >> metadata;
    MFEM_VERIFY(metadata.contains("em_coupling") == checkpoint_uses_em,
                "Checkpoint and current run must both enable EM coupling or both disable it");
    if (checkpoint_uses_em)
      {
        MFEM_VERIFY(metadata.at("em_coupling") == 1, "Unsupported EM checkpoint version");
      }
    const int stored_cycle = metadata.value("cycle", 0);
    MFEM_VERIFY(stored_cycle == requested_cycle,
                "Checkpoint cycle mismatch: requested " << requested_cycle
                << " but metadata contains " << stored_cycle);
    MFEM_VERIFY(metadata.contains("time"),
                "Checkpoint metadata does not contain a simulation time");

    bool current_format = false;
    try
      {
        current_format = CheckpointConfig::ValidateMetadata(
                                                            metadata, CurrentCheckpointCompatibility());
        if (!current_format && (myRank == 0))
          {
            std::cerr << "Warning: loading a legacy checkpoint without compatibility metadata; "
                      << "the MPI layout and discretization cannot be verified." << std::endl;
          }
      }
    catch (const std::exception &error)
      {
        MFEM_ABORT(error.what());
      }

    t = metadata.at("time").get<mfem::real_t>();
    ti = stored_cycle;

    const auto rank_file = checkpoint_config.RankFile(ti, myRank);
    std::ifstream checkpoint_stream(rank_file, std::ios::binary);
    MFEM_VERIFY(checkpoint_stream,
                "Failed to open checkpoint state for reading: " << rank_file);

    if (current_format)
      {
        std::string magic;
        std::getline(checkpoint_stream, magic);
        MFEM_VERIFY(magic == "THESEUS_CHECKPOINT_RAW_V1",
                    "Invalid checkpoint state header in " << rank_file);
        std::uint64_t stored_size = 0;
        checkpoint_stream.read(reinterpret_cast<char *>(&stored_size), sizeof(stored_size));
        MFEM_VERIFY(stored_size == static_cast<std::uint64_t>(vfes->GetVSize()),
                    "Checkpoint state size " << stored_size
                    << " does not match current finite-element space size " << vfes->GetVSize());
        sol = std::make_shared<mfem::ParGridFunction>(vfes.get());
        checkpoint_stream.read(
                               reinterpret_cast<char *>(sol->HostWrite()),
                               static_cast<std::streamsize>(stored_size * sizeof(mfem::real_t)));
        MFEM_VERIFY(checkpoint_stream,
                    "Failed while reading checkpoint state: " << rank_file);
      }
    else
      {
        mfem::ParGridFunction loaded(pmesh.get(), checkpoint_stream);
        MFEM_VERIFY(loaded.Size() == vfes->GetVSize(),
                    "Legacy checkpoint state size " << loaded.Size()
                    << " does not match current finite-element space size " << vfes->GetVSize());
        sol = std::make_shared<mfem::ParGridFunction>(vfes.get());
        auto *loaded_space = loaded.ParFESpace();
        for (int i = 0; i < loaded.Size(); i++)
          {
            // MFEM serializes parallel grid functions using their space's DOF
            // signs. Convert from the reconstructed legacy space's convention
            // to the current solver space's convention while copying.
            (*sol)[i] = loaded[i] * loaded_space->GetDofSign(i) * vfes->GetDofSign(i);
          }
      }

    MPI_Barrier(pmesh->GetComm());
    if ((myRank == 0))
      {
        std::cout << "Checkpoint loaded from " << checkpoint_config.CycleDirectory(ti)
                  << " at cycle " << ti << ", time " << t << std::endl;
      }
  }

  void Simulation::SaveCheckpoint()
  {
    // GetGlobalNE is collective, so every rank must build this before the
    // root-only metadata write below.
    const auto compatibility = CurrentCheckpointCompatibility();
    const auto cycle_directory = checkpoint_config.CycleDirectory(ti);
    std::error_code ec;
    std::filesystem::create_directories(cycle_directory, ec);
    MFEM_VERIFY(!ec, "Failed to create checkpoint directory " << cycle_directory
                << ": " << ec.message());

    const auto rank_file = checkpoint_config.RankFile(ti, myRank);
    std::ofstream checkpoint_stream(rank_file, std::ios::binary);
    MFEM_VERIFY(checkpoint_stream,
                "Failed to open checkpoint state for writing: " << rank_file);
    const std::uint64_t state_size = static_cast<std::uint64_t>(sol->Size());
    checkpoint_stream << "THESEUS_CHECKPOINT_RAW_V1\n";
    checkpoint_stream.write(reinterpret_cast<const char *>(&state_size), sizeof(state_size));
    checkpoint_stream.write(
                            reinterpret_cast<const char *>(sol->HostRead()),
                            static_cast<std::streamsize>(state_size * sizeof(mfem::real_t)));
    checkpoint_stream.close();
    MFEM_VERIFY(checkpoint_stream,
                "Failed while writing checkpoint state: " << rank_file);

#ifdef THESEUS_WITH_FLUX
    if (em_runtime)
      {
        em_runtime->SaveCheckpoint(cycle_directory, t, ti);
      }
#endif

    // Publish the metadata only after every rank's state file is complete.
    MPI_Barrier(pmesh->GetComm());
    if ((myRank == 0))
      {
        const auto metadata_file = checkpoint_config.MetadataFile(ti);
        std::ofstream metadata_stream(metadata_file);
        MFEM_VERIFY(metadata_stream,
                    "Failed to open checkpoint metadata for writing: " << metadata_file);
        auto metadata = CheckpointConfig::Metadata(t, ti, compatibility);
        if (checkpoint_uses_em)
          {
            metadata["em_coupling"] = 1;
          }
        metadata_stream << std::setw(2) << metadata << std::endl;
        metadata_stream.close();
        MFEM_VERIFY(metadata_stream,
                    "Failed while writing checkpoint metadata: " << metadata_file);
        std::cout << "Checkpoint saved to " << cycle_directory
                  << " at cycle " << ti << ", time " << t << std::endl;
      }
    MPI_Barrier(pmesh->GetComm());
  }

  void Simulation::PrintFacePartitionDiagnostics() const
  {
    const MPI_Comm comm = pmesh->GetComm();

    const int n_interior_all =
      pmesh->GetNFbyType(mfem::FaceType::Interior);

    const int n_partition =
      pmesh->GetNSharedFaces();

    const int n_interior_local =
      n_interior_all - n_partition;

    const int n_boundary =
      pmesh->GetNFbyType(mfem::FaceType::Boundary);

    const int n_neighbors =
      pmesh->GetNFaceNeighbors();

    for (int rank = 0; rank < numProcs; ++rank)
      {
        if (myRank == rank)
          {
            std::cout
              << "Face diagnostics rank " << myRank << ":\n"
              << "  local elements             : " << pmesh->GetNE() << '\n'
              << "  interior faces, local-local: " << n_interior_local << '\n'
              << "  partition-boundary faces   : " << n_partition << '\n'
              << "  interior faces processed   : " << n_interior_all << '\n'
              << "  physical boundary faces    : " << n_boundary << '\n'
              << "  face-neighbor ranks        : " << n_neighbors << '\n';

            int neighbor_sum = 0;

            for (int fn = 0; fn < n_neighbors; ++fn)
              {
                const int neighbor_rank = pmesh->GetFaceNbrRank(fn);
                const int group = pmesh->GetFaceNbrGroup(fn);

                int neighbor_faces = 0;

                if (dim == 1)
                  {
                    neighbor_faces = pmesh->GroupNVertices(group);
                  }
                else if (dim == 2)
                  {
                    neighbor_faces = pmesh->GroupNEdges(group);
                  }
                else
                  {
                    neighbor_faces =
                      pmesh->GroupNTriangles(group) +
                      pmesh->GroupNQuadrilaterals(group);
                  }

                neighbor_sum += neighbor_faces;

                std::cout
                  << "    neighbor rank " << neighbor_rank
                  << ": " << neighbor_faces
                  << " shared faces\n";
              }

            std::cout
              << "  neighbor-face sum          : " << neighbor_sum << '\n';

            if (neighbor_sum != n_partition)
              {
                std::cout
                  << "  WARNING: neighbor sum differs from GetNSharedFaces()\n";
              }

            std::cout.flush();
          }

        MPI_Barrier(comm);
      }
  }
}
