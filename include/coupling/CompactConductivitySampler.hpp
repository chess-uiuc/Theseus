// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "LTEGasModel.hpp"
#include "flux/SharedMeshSourceProjection.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>
#include <vector>

namespace Theseus::Coupling
{
/** Fixed-mesh scalar FE sampling plan. Only stencil data and compact output move
    between memory spaces; Sample never calls HostRead on the conserved state.
    The caller supplies a concrete device-ready LTE gas, not a host interface.
    The bound space/mesh and table ownership must outlive sampling. */
class CompactConductivitySampler
{
  const mfem::ParFiniteElementSpace &space;
  long sequence;
  flux::CompactExchangeLayout layout;
  mfem::Array<int> offsets, indices;
  mfem::Vector weights;

  void Require(bool valid, const char *message) const
  {
    int local = valid, all = 0;
    MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, space.GetComm());
    if (!all)
    {
      throw std::invalid_argument(message);
    }
  }

  template <class Gas>
  MFEM_HOST_DEVICE static bool Admissible(const Gas &gas, const mfem::real_t *u)
  {
    for (int q = 0; q < 4; ++q)
    {
      if (!std::isfinite(u[q]))
      {
        return false;
      }
    }
    const auto &table = gas.T;
    const double rho = u[0];
    if (!(rho > 0 && rho >= table.tables.rho_grid[0] &&
          rho <= table.tables.rho_grid[table.L.nx - 1]))
    {
      return false;
    }
    const double e = (u[3] - .5 * (u[1] * u[1] + u[2] * u[2]) / rho) / rho;
    const double low = table.tables.T_grid[0], high = table.tables.T_grid[table.L.ny - 1];
    double lower_energy, upper_energy;
    if constexpr (std::is_same_v<std::decay_t<decltype(table)>, LTETable::LTETables>)
    {
      lower_energy = gas.boundary_property(table.L.e_idx, rho, low);
      upper_energy = gas.boundary_property(table.L.e_idx, rho, high);
    }
    else
    {
      const auto a = HelmholtzEOS::At(table, rho, low);
      const auto b = HelmholtzEOS::At(table, rho, high);
      if (!a.valid || !b.valid)
      {
        return false;
      }
      lower_energy = a.energy();
      upper_energy = b.energy();
    }
    return std::isfinite(e) && e >= lower_energy && e <= upper_energy;
  }

public:
  CompactConductivitySampler(const mfem::ParFiniteElementSpace &fluid_space,
                             const flux::CompactExchangeLayout &sample_layout)
      : space(fluid_space), sequence(space.GetSequence()), layout(sample_layout)
  {
    Require(layout.id != 0 && layout.fluid_elements == space.GetParMesh()->GetNE() &&
                space.GetVDim() == 4 && space.GetMesh()->Dimension() == 2,
            "Conductivity sampler requires matching 2-D four-equation fluid space");
    std::vector<int> ranges{0}, dofs;
    std::vector<double> coefficients;
    bool valid = true;
    try
    {
      for (const auto &sample : layout.conductivity_points)
      {
        if (sample.fluid_element < 0 || sample.fluid_element >= space.GetNE() ||
            !std::isfinite(sample.fluid_reference.x) || !std::isfinite(sample.fluid_reference.y) ||
            sample.fluid_reference.x < 0 || sample.fluid_reference.x > 1 ||
            sample.fluid_reference.y < 0 || sample.fluid_reference.y > 1)
        {
          throw std::invalid_argument("Invalid conductivity sample point");
        }
        const auto *element = space.GetFE(sample.fluid_element);
        if (element->GetGeomType() != mfem::Geometry::SQUARE ||
            element->GetRangeType() != mfem::FiniteElement::SCALAR ||
            element->GetMapType() != mfem::FiniteElement::VALUE)
        {
          throw std::invalid_argument("Conductivity sampling requires scalar fluid quads");
        }
        mfem::Vector shape(element->GetDof());
        element->CalcShape(sample.fluid_reference, shape);
        mfem::Array<int> scalar_dofs;
        space.GetElementDofs(sample.fluid_element, scalar_dofs);
        for (int n = 0; n < shape.Size(); ++n)
        {
          if (!std::isfinite(shape[n]) || scalar_dofs[n] < 0)
          {
            throw std::invalid_argument("Invalid scalar conductivity stencil");
          }
          if (shape[n] == 0)
          {
            continue;
          }
          coefficients.push_back(shape[n]);
          for (int equation = 0; equation < 4; ++equation)
          {
            dofs.push_back(space.DofToVDof(scalar_dofs[n], equation));
          }
        }
        ranges.push_back(int(coefficients.size()));
      }
    }
    catch (const std::exception &)
    {
      valid = false;
    }
    Require(valid, "Could not build conductivity stencil on every rank");
    offsets.SetSize(int(ranges.size()));
    indices.SetSize(int(dofs.size()));
    weights.SetSize(int(coefficients.size()));
    std::copy(ranges.begin(), ranges.end(), offsets.HostWrite());
    if (!dofs.empty())
    {
      std::copy(dofs.begin(), dofs.end(), indices.HostWrite());
      std::copy(coefficients.begin(), coefficients.end(), weights.HostWrite());
    }
  }

  int Samples() const noexcept
  {
    return int(layout.conductivity_points.size());
  }
  int StencilEntries() const noexcept
  {
    return weights.Size();
  }

  /// Collective. Reuses caller-owned output storage. On failure its tag is invalid.
  template <class Gas>
  void Sample(const mfem::ParGridFunction &state, const Gas &device_gas, std::uint64_t refresh_id,
              double time, flux::CompactConductivityBuffer &output) const
  {
    output.tag = {};
    Require(state.ParFESpace() == &space && space.GetSequence() == sequence &&
                state.Size() == space.GetVSize() && refresh_id > 0 && std::isfinite(time) &&
                device_gas.L.dim == 2 && device_gas.L.nequations() == 4 &&
                device_gas.L.eq_mass == 0 && device_gas.L.eq_mom[0] == 1 &&
                device_gas.L.eq_mom[1] == 2 && device_gas.L.eq_energy == 3 &&
                device_gas.T.L.nx >= 2 && device_gas.T.L.ny >= 2 &&
                device_gas.T.L.num_properties > device_gas.T.L.sigma_idx &&
                device_gas.T.tables.lte_table && device_gas.T.tables.inv_table &&
                device_gas.T.tables.rho_grid && device_gas.T.tables.T_grid &&
                device_gas.T.tables.e_grid,
            "Invalid state space, refresh or device LTE table view");
    output.values.SetSize(Samples());
    output.values.UseDevice(true);
    const int samples = Samples();
    const auto *u = samples ? state.Read() : nullptr;
    const auto *ranges = offsets.Read();
    const auto *dofs = indices.Read();
    const auto *shape = weights.Read();
    auto *sigma = output.values.Write();
    const auto gas = device_gas;
    mfem::forall(samples,
                 [=] MFEM_HOST_DEVICE(int sample)
                 {
                   mfem::real_t point_state[4] = {};
                   for (int entry = ranges[sample]; entry < ranges[sample + 1]; ++entry)
                   {
                     for (int equation = 0; equation < 4; ++equation)
                     {
                       point_state[equation] += shape[entry] * u[dofs[4 * entry + equation]];
                     }
                   }
                   sigma[sample] = Admissible(gas, point_state)
                                       ? gas.electrical_conductivity(PointStateView{point_state})
                                       : std::numeric_limits<double>::quiet_NaN();
                 });
    // This is the only device-to-host field read: the compact sigma allocation.
    const auto *values = output.values.HostRead();
    bool valid = true;
    for (int n = 0; n < samples; ++n)
    {
      valid = valid && std::isfinite(values[n]) && values[n] >= 0;
    }
    Require(valid, "Conductivity sampling found an invalid state or property");
    output.tag = {layout.id, refresh_id, time};
  }
};
} // namespace Theseus::Coupling
