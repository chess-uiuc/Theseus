// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "sources/ElectromagneticPower.hpp"
#include <algorithm>

namespace Theseus::Sources
{
void
ElectromagneticPowerSource::UpdateCompact (const std::vector<int> &elements, const mfem::Vector &values)
{
  Invalidate ();
  const long long expected = static_cast<long long> (elements.size ()) * 3 * mesh.dofs;
  if (!initialized || expected != values.Size ())
    {
      throw std::invalid_argument ("Compact EM packet size differs from its cell map");
    }
  if (!compact_map_valid || elements != compact_elements)
    {
      mfem::Array<int> lookup (mesh.elements);
      lookup = -1;
      for (int cell = 0; cell < static_cast<int> (elements.size ()); ++cell)
        {
          const int element = elements[cell];
          if (element < 0 || element >= mesh.elements || lookup[element] >= 0)
            {
              throw std::invalid_argument ("Compact EM cell map is invalid or duplicated");
            }
          lookup[element] = cell;
        }
      fluid_to_compact = lookup;
      compact_elements = elements;
      compact_map_valid = true;
    }
  const auto *input = values.HostRead ();
  for (int i = 0; i < values.Size (); ++i)
    {
      if (!std::isfinite (input[i]))
        {
          throw std::invalid_argument ("Compact EM rates must be finite");
        }
    }
  compact_rates.SetSize (values.Size ());
  compact_rates.UseDevice (true);
  if (values.Size ())
    {
      std::copy (input, input + values.Size (), compact_rates.HostWrite ());
    }
  if (rates.Size ())
    {
      const auto *packet = compact_rates.Read ();
      const auto *lookup = fluid_to_compact.Read ();
      auto *output = rates.Write ();
      const int width = 3 * mesh.dofs;
      mfem::forall (
          rates.Size (),
          [=] MFEM_HOST_DEVICE (int index)
            {
              const int cell = lookup[index / width];
              output[index] = cell < 0 ? 0.0 : packet[cell * width + index % width];
            });
    }
  device_rates = rates.Read ();
  ready = true;
}

void
ElectromagneticPowerSource::Add (const Stage &, mfem::real_t *rhs) const
{
  if (!Ready ())
    {
      throw std::logic_error (
          "EM rates must be updated after initialization, invalidation or failure");
    }
  const int elements = mesh.elements, dofs = mesh.dofs, equations = mesh.equations;
  const int axial = mesh.layout.eq_mom[0], radial = mesh.layout.eq_mom[1],
            energy = mesh.layout.eq_energy;
  const auto *values = device_rates;
  const auto *attributes = mesh.element_attributes, *marker = mesh.attribute_marker;
  if (elements == 0)
    {
      return;
    }
  if (!rhs)
    {
      throw std::invalid_argument ("Nonempty EM source requires an RHS buffer");
    }
  mfem::forall (
      elements * dofs,
      [=] MFEM_HOST_DEVICE (int index)
        {
          const int element = index / dofs, node = index % dofs;
          if (marker && !marker[attributes[element] - 1])
            {
              return;
            }
          rhs[(element * equations + axial) * dofs + node] += values[(element * 3 + 1) * dofs + node];
          rhs[(element * equations + radial) * dofs + node] += values[(element * 3 + 2) * dofs + node];
          rhs[(element * equations + energy) * dofs + node] += values[(element * 3) * dofs + node];
        });
}
}
