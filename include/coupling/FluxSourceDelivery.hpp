// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "flux/SharedMeshSourceProjection.hpp"
#include "sources/ElectromagneticPower.hpp"
#include <vector>

namespace Theseus::Coupling
{
/** Local snapshot delivery. The present stationary Flux Joule-heating channel
    equals lab-frame electrical deposition, and is used as TOTAL-energy input.
    Copies owned cells by fluid ID; weights are not part of a point source rate.
    Snapshot and caller state may change after return. */
inline void
DeliverFluxPower (Sources::ElectromagneticPowerSource &source,
                  const flux::SourceProjectionSnapshot &snapshot)
{
  source.Invalidate ();
  if (snapshot.fluid_order < 1 || snapshot.fluid_order > (INT_MAX - 1) / 2
      || (static_cast<long long> (snapshot.fluid_order) + 1) * (snapshot.fluid_order + 1)
             != source.Dofs ()
      || snapshot.cells.size () != static_cast<std::size_t> (source.Elements ()))
    {
      throw std::invalid_argument ("Flux snapshot order/cell count does not match the receiver");
    }
  mfem::Vector values (source.Elements () * 3 * source.Dofs ());
  std::vector<bool> seen (source.Elements (), false);
  for (const auto &cell : snapshot.cells)
    {
      const int element = cell.fluid_element;
      if (element < 0 || element >= source.Elements () || seen[element]
          || cell.values.Height () != source.Dofs () || cell.values.Width () != 3)
        {
          throw std::invalid_argument ("Flux snapshot has invalid/duplicate cell IDs or nodal layout");
        }
      seen[element] = true;
      for (int component = 0; component < 3; ++component)
        {
          for (int node = 0; node < source.Dofs (); ++node)
            {
              values[(element * 3 + component) * source.Dofs () + node] = cell.values (node, component);
            }
        }
    }
  source.Update (values);
}
/// Compact delivery validates the expected map/refresh identity before scattering.
inline void
DeliverCompactFluxPower (Sources::ElectromagneticPowerSource &source,
                         const flux::CompactExchangeLayout &layout,
                         const flux::CompactSourceBuffer &buffer,
                         const flux::ExchangeTag &expected)
{
  source.Invalidate ();
  if (!layout.id || expected.layout_id != layout.id || expected.refresh_id == 0
      || !std::isfinite (expected.time) || buffer.tag.layout_id != expected.layout_id
      || buffer.tag.refresh_id != expected.refresh_id || buffer.tag.time != expected.time
      || layout.fluid_elements != source.Elements () || layout.points_per_cell != source.Dofs ()
      || layout.fluid_order < 1
      || (static_cast<long long> (layout.fluid_order) + 1) * (layout.fluid_order + 1) != source.Dofs ())
    {
      throw std::invalid_argument ("Compact EM source identity or receiver layout differs");
    }
  source.UpdateCompact (layout.source_fluid_elements, buffer.values);
}

}
