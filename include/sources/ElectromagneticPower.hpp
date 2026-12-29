// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "SourceTerms.hpp"
#include <climits>
#include <cmath>
#include <vector>

namespace Theseus::Sources
{
/** Owned cached electromagnetic rates for axisymmetric (z,r) nodes.
    Components are electrical power [W/m^3], f_z and f_r [N/m^3], packed as
    (element*3+component)*dofs+node. Power is the TOTAL-energy input, not a
    thermal heat rate. No additional velocity-dot-force work is added here.
    Host Initialize/Update/Invalidate must not run concurrently with Add.
    No Flux or gas-model dependency; no timestep scheduling is provided. */
class ElectromagneticPowerSource final : public Source
{
  MeshView mesh{};
  mfem::Vector rates;
  mfem::Vector compact_rates;
  mfem::Array<int> fluid_to_compact;
  std::vector<int> compact_elements;
  bool compact_map_valid = false;
  const mfem::real_t *device_rates = nullptr;
  bool initialized = false;
  bool ready = false;

public:
  ElectromagneticPowerSource () = default;
  ElectromagneticPowerSource (const ElectromagneticPowerSource &) = delete;
  ElectromagneticPowerSource &operator= (const ElectromagneticPowerSource &) = delete;
  Requirements
  Needs () const override
  {
    return {};
  }
  void
  Invalidate () noexcept
  {
    ready = false;
  }
  int
  Elements () const
  {
    return mesh.elements;
  }
  int
  Dofs () const
  {
    return mesh.dofs;
  }
  bool
  Ready () const
  {
    return initialized && ready;
  }
  /// Copy held physical rates for checkpoint I/O; never expose device storage.
  void
  CopyRates (mfem::Vector &values) const
  {
    if (!Ready ())
      {
        throw std::logic_error ("No current EM rates to save");
      }
    values = rates;
  }
  void
  Initialize (const MeshView &view) override
  {
    initialized = false;
    Invalidate ();
    if (view.elements < 0 || view.dofs <= 0 || view.dimension != 2 || view.layout.dim != 2
        || view.equations < 4 || (view.elements > 0 && view.attribute_marker && !view.element_attributes)
        || view.elements > INT_MAX / view.dofs / view.equations)
      {
        throw std::invalid_argument ("EM power source requires a valid owned (z,r) point layout");
      }
    const int indices[]
        = { view.layout.eq_mass, view.layout.eq_mom[0], view.layout.eq_mom[1], view.layout.eq_energy };
    for (int i = 0; i < 4; ++i)
      {
        if (indices[i] < 0 || indices[i] >= view.equations)
          {
            throw std::invalid_argument ("EM source equation index is outside the conservative layout");
          }
        for (int j = 0; j < i; ++j)
          {
            if (indices[i] == indices[j])
              {
                throw std::invalid_argument ("EM source conservative equation indices must be distinct");
              }
          }
      }
    mesh = view;
    rates.SetSize (view.elements * 3 * view.dofs);
    rates.UseDevice (true);
    device_rates = nullptr;
    compact_map_valid = false;
    initialized = true;
  }
  /// Local host operation. Copies all rates; failure leaves the source unavailable.
  /// Signed powers/forces are accepted; no floor, clipping or normalization.
  void
  Update (const mfem::Vector &values)
  {
    Invalidate ();
    if (!initialized || values.Size () != rates.Size ())
      {
        throw std::invalid_argument ("EM power packet does not match the initialized point layout");
      }
    const auto *input = values.HostRead ();
    for (int i = 0; i < values.Size (); ++i)
      {
        if (!std::isfinite (input[i]))
          {
            throw std::invalid_argument ("EM power and force rates must be finite");
          }
      }
    rates = values;
    device_rates = rates.Read ();
    ready = true;
  }
  /// Validate an overlap-only host packet, upload its owned compact copy and
  /// fill held rates on the device. Fluid-only cells are exactly zero. The fixed
  /// cell lookup is cached; a changed map is validated and replaces the cache.
  void
  UpdateCompact (const std::vector<int> &elements, const mfem::Vector &values);
  void
  Prepare (const Stage &) override
  {
  }
  void
  Add (const Stage &, mfem::real_t *rhs) const override;
};
}
