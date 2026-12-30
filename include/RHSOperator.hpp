// Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
//
// This file is part of Theseus.
//
// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include <array>
#include <vector>
#include "DGSEMIntegrator.hpp"
#include "AxisymmetricSource.hpp"
#include "ModalBasis.hpp"
#include "PerssonPeraireIndicator.hpp"
#include "GasModel.hpp"
#include "StabilityEstimate.hpp"
#include "SourceTerms.hpp"
#include "dgsem_cache_utilities.hpp"
#include "bc_cache_utilities.hpp"
#ifdef THESEUS_WITH_FLUX
#include "coupling/CompactConductivitySampler.hpp"
#endif

namespace Theseus
{
  class RHSOperatorBase : public mfem::TimeDependentOperator,
                          public mfem::ParNonlinearForm
  {
  protected:
    std::shared_ptr<mfem::ParFiniteElementSpace> vfes;
    std::shared_ptr<mfem::ParFiniteElementSpace> fes0;
    std::shared_ptr<mfem::ParMesh> pmesh;
    std::shared_ptr<mfem::ParGridFunction> eta;
    std::shared_ptr<Prandtl::PerssonPeraireIndicator> indicator;

    const int num_equations, dim, order, num_elements;
    const int num_dofs_scalar;
    const int Ndofs;

    const mfem::real_t sharpness_fac = 9.21024;
    const mfem::real_t modalThreshold;
    const mfem::real_t alpha_min;
    const mfem::real_t alpha_max;

    std::vector<mfem::Array<int>> bdr_marker;
    mfem::Array<Theseus::BCDescriptor> bc_descriptors;
    mfem::Vector bc_vector_data;
    mfem::Vector bc_scalar_data;
    std::vector<std::string> bc_names;

    mutable mfem::real_t alpha_dof;
    mutable Theseus::IntegralMeasures diag0;
    std::unique_ptr<Sources::System> sources;
    mfem::real_t source_step_size = 0.0;
  public:
    RHSOperatorBase(std::shared_ptr<mfem::ParFiniteElementSpace> vfes_,
                    std::shared_ptr<mfem::ParFiniteElementSpace> fes0_,
                    std::shared_ptr<mfem::ParMesh> pmesh_,
                    std::shared_ptr<mfem::ParGridFunction> eta_,
                    std::shared_ptr<mfem::ParGridFunction> alpha_,
                    std::shared_ptr<Prandtl::PerssonPeraireIndicator> indicator_,
                    const mfem::real_t alpha_max = 0.5, const mfem::real_t alpha_min = 0.001)
    : mfem::TimeDependentOperator(vfes_->GetTrueVSize()),
      mfem::ParNonlinearForm(vfes_.get()),
      vfes(vfes_), fes0(fes0_), pmesh(pmesh_),
      eta(eta_), indicator(indicator_),
      num_equations(vfes->GetVDim()),
      dim(pmesh->SpaceDimension()),
      order(vfes->GetTypicalFE()->GetOrder()),
      num_elements(pmesh->GetNE()),
      num_dofs_scalar(vfes_->GetTrueVSize()/vfes_->GetVDim()),
      Ndofs(vfes->GetTypicalFE()->GetDof()),
      modalThreshold(0.5 * std::pow(10.0, -1.8 * std::pow(order, 0.25))),
      alpha_min(alpha_min), alpha_max(alpha_max)
    {
      diag0.mass = 0.0;
      diag0.ke = 0.0;
      diag0.en = 0.0;
    }
    void SetSources(std::unique_ptr<Sources::System> value)
    {
      sources = std::move(value);
      if (sources && sources->Empty()) { sources.reset(); }
    }
    bool HasSources() const { return bool(sources); }
    void SetStepSize(mfem::real_t step_size) { source_step_size = step_size; }
    virtual ~RHSOperatorBase() = default;
    void SetBCDescriptorData(const mfem::Array<Theseus::BCDescriptor> &bc_descr, const mfem::Vector &bc_scalar_dat,
                             const mfem::Vector &bc_vector_dat,
                             const std::vector<std::string> &names = {})
    {
      bc_descriptors = bc_descr;
      bc_scalar_data = bc_scalar_dat;
      bc_vector_data = bc_vector_dat;
      bc_names = names;
    }

    void AddBdrFaceMarker(mfem::Array<int> &bdr_marker_)
    {
      bdr_marker.push_back(bdr_marker_);
    }

    virtual void Finalize(mfem::real_t time=0)
    {
      SetTime(time);
    }

    IntegralMeasures GetIntegralMeasuresBaseline() const { return diag0; }

    inline mfem::real_t& GetTimeRef()
    {
      return t;
    }
    virtual void ComputeIntegralMeasures(const mfem::Vector &u, Theseus::IntegralMeasures &diag) const
    { std::cout << "RHSOperatorBase::ComputeIntegralMeasures empty." << std::endl; }
    virtual void Mult(const mfem::Vector &u, mfem::Vector &dudt) const override
    { std::cout << "RHSOperatorBase::Mult empty." << std::endl; }
    virtual StabilityEstimate EstimateStability(const mfem::Vector &u) const
    { MFEM_ABORT("RHSOperatorBase::EstimateStability called on base class."); }
    virtual std::string GasModelName() const {
      return std::string("RHSOperatorBase::GasModel: NONE");
    }
    virtual std::string NumFluxName() const {
      return std::string("RHSOperatorBase::NumFlux: NONE");
    }
    virtual std::string FlowModelName() const {
      return std::string("RHSOperatorBase::FlowModel: NONE");
    }
#ifdef THESEUS_WITH_FLUX
    virtual void SampleElectricalConductivity(
      const Coupling::CompactConductivitySampler &sampler,
      const mfem::ParGridFunction &state, std::uint64_t refresh_id, double time,
      flux::CompactConductivityBuffer &output) const
    {
      throw std::logic_error("This RHS operator does not supply LTE conductivity");
    }
#endif
    virtual const GasModelInterface& GetGasModelInterface() const
    {
      MFEM_ABORT("RHSOperatorBase::GetGasModelInterface() called on base class.");
    }
  };

  template<typename PhysicsT>
  class RHSOperator : public RHSOperatorBase
  {
  public:
    using Physics = PhysicsT;
    using OperatorCache = DGSEMOperatorCacheT<Physics>;
    using DeviceCache = DGSEMDeviceCacheT<Physics>;
    using Gas = typename Physics::GasModel;
    using InviscidFlux = typename Physics::InviscidFlux;
  protected:
    mutable OperatorCache operator_cache;
    mutable DeviceCache device_cache;
    mfem::Vector source_coordinates;
    const std::string gasModelName;
    const std::string numFluxName;
    const std::string flowModelName;
    const bool viscousFlowModel;
    std::shared_ptr<const Gas> gas;
    // Host queries (initialization, boundary parsing and visualization) must not
    // borrow table buffers whose host/device access policy changes in kernels.
    std::array<std::vector<mfem::real_t>, 5> host_table_storage;
    std::shared_ptr<const GasModelInterface> gas_interface;
  public:
    RHSOperator(std::shared_ptr<mfem::ParFiniteElementSpace> vfes_,
                std::shared_ptr<mfem::ParFiniteElementSpace> fes0_,
                std::shared_ptr<mfem::ParMesh> pmesh_,
                std::shared_ptr<mfem::ParGridFunction> eta_,
                std::shared_ptr<mfem::ParGridFunction> alpha_,
                std::shared_ptr<Prandtl::PerssonPeraireIndicator> indicator_,
                std::shared_ptr<const Gas> gas_,
                const std::string &gasModelName_,
                const std::string &numFluxName_,
                const std::string &flowModelName_,
                const mfem::real_t alpha_max = 0.5, const mfem::real_t alpha_min = 0.001)
    : RHSOperatorBase(vfes_, fes0_, pmesh_, eta_, alpha_,
                      indicator_, alpha_max, alpha_min),
      gasModelName(gasModelName_), numFluxName(numFluxName_),
      flowModelName(flowModelName_),
      viscousFlowModel(flowModelName_ == "NavierStokes"),
      gas(std::move(gas_)),
      gas_interface(std::make_shared<Theseus::GasModelInterfaceT<Gas>>(gas))
    {
      if constexpr (std::is_same_v<Gas, LTEGas> || std::is_same_v<Gas, LTEHelmholtzGas>)
        {
          auto host_gas = std::make_shared<Gas>(*gas);
          const auto &table = gas->T;
          const int nx = table.L.nx, ny = table.L.ny;
          const mfem::real_t *values[] = {table.tables.lte_table, table.tables.inv_table,
            table.tables.rho_grid, table.tables.T_grid, table.tables.e_grid};
          const int sizes[] = {table.L.num_properties * nx * ny, nx * ny, nx, ny, ny};
          for (int i = 0; i < 5; ++i)
            {
              host_table_storage[i].assign(values[i], values[i] + sizes[i]);
            }
          host_gas->T.tables = {host_table_storage[0].data(), host_table_storage[1].data(),
            host_table_storage[2].data(), host_table_storage[3].data(), host_table_storage[4].data()};
          gas_interface = std::make_shared<Theseus::GasModelInterfaceT<Gas>>(host_gas);
        }
      operator_cache.gas = *gas;
      operator_cache.alpha = alpha_;
    }

    OperatorCache &GetOperatorCacheReference(){ return operator_cache; };

    void InitializeSources();
    virtual ~RHSOperator() = default;
    void Finalize(mfem::real_t time = 0) override;

#ifdef SUBCELL_FV_BLENDING
    void ComputeBlendingCoefficient() const;
    void CheckIndicatorSmoothness() const;
    void ComputeIndicatorField(const mfem::Vector &u) const;
#endif

    void Mult(const mfem::Vector &u, mfem::Vector &dudt) const override;
    StabilityEstimate EstimateStability(const mfem::Vector &u) const override;
    void ComputeIntegralMeasures(const mfem::Vector &u, Theseus::IntegralMeasures &diag) const override;
    virtual void FlowMult(const mfem::Vector &pu, mfem::Vector &pdudt) const = 0;

    std::string GasModelName() const override { return gasModelName; }
    std::string NumFluxName() const override { return numFluxName; }
    std::string FlowModelName() const override { return flowModelName; }

    const Gas &GetGasModel() const { return *gas; };
    const GasModelInterface& GetGasModelInterface() const override
    {
      return *gas_interface;
    }
#ifdef THESEUS_WITH_FLUX
    void SampleElectricalConductivity(
      const Coupling::CompactConductivitySampler &sampler,
      const mfem::ParGridFunction &state, std::uint64_t refresh_id, double time,
      flux::CompactConductivityBuffer &output) const override
    {
      if constexpr (std::is_same_v<Gas, LTEGas> || std::is_same_v<Gas, LTEHelmholtzGas>)
        {
          sampler.Sample(state, device_cache.gas, refresh_id, time, output);
        }
      else
        {
          throw std::logic_error("EM coupling requires an LTE gas model");
        }
    }
#endif
    void FetchRestrictions(const mfem::Vector &pu, mfem::Vector &uVol,
			   mfem::Vector &uInt, mfem::Vector &uBnd) const;
  };

}

#include "RHSOperator_impl.hpp"
