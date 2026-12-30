// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "PhysicalState.hpp"
#include "json.hpp"
#include <array>
#include <fstream>
#include <limits>
#include <map>
#include <memory>

namespace Theseus
{
// Startup-only physical samples already mapped to the target interpolation nodes.
// Coordinates, rather than partition-local element IDs, allow any MPI partition.
class SampledPhysicalState
{
  using Key = std::pair<long long, long long>;
  using Row = std::array<mfem::real_t, 6>;
  std::map<Key, Row> rows;
  mfem::real_t tolerance;
  bool pressure_temperature;

  Key Bin(mfem::real_t z, mfem::real_t r) const
  {
    for (auto value : {z, r})
      {
        if (!std::isfinite(value) || std::abs(value / tolerance) > 9.0e18)
          {
            throw std::invalid_argument("Invalid sampled-state coordinate");
          }
      }
    return {std::llround(z / tolerance), std::llround(r / tolerance)};
  }

public:
  SampledPhysicalState(const std::string &file, mfem::real_t coordinate_tolerance,
                       const StateLayout &layout) : tolerance(coordinate_tolerance)
  {
    RequirePositiveFinite(tolerance, "Sample coordinate tolerance");
    if (layout.dim != 2 || layout.num_scalars != 0)
      {
        throw std::invalid_argument("sampled_state requires 2D without passive scalars");
      }
    std::ifstream stream(file);
    if (!stream) { throw std::invalid_argument("Cannot open sampled state: " + file); }
    nlohmann::json data;
    stream >> data;
    const auto pair = data.at("thermodynamics").get<std::string>();
    if (pair != "pressure_temperature" && pair != "density_temperature")
      {
        throw std::invalid_argument("Unknown sampled-state thermodynamic pair");
      }
    pressure_temperature = pair == "pressure_temperature";
    for (const auto &value : data.at("samples"))
      {
        if (!value.is_array() || value.size() != 6)
          { throw std::invalid_argument("Sample row requires z,r,thermo,T,uz,ur"); }
        Row row;
        for (int i = 0; i < 6; ++i)
          {
            if (!value[i].is_number())
              { throw std::invalid_argument("Sample values must be numeric"); }
            row[i] = value[i].get<mfem::real_t>();
            if (!std::isfinite(row[i]))
              { throw std::invalid_argument("Nonfinite sampled state"); }
          }
        RequirePositiveFinite(row[2], "Sample pressure/density");
        RequirePositiveFinite(row[3], "Sample temperature");
        if (!rows.emplace(Bin(row[0], row[1]), row).second)
          { throw std::invalid_argument("Duplicate sampled-state coordinate bin"); }
      }
    if (rows.empty()) { throw std::invalid_argument("Empty sampled state"); }
  }

  PhysicalStateInput Evaluate(const mfem::Vector &x) const
  {
    const auto key = Bin(x[0], x[1]);
    const Row *nearest = nullptr;
    mfem::real_t distance = std::numeric_limits<mfem::real_t>::infinity();
    for (int dz = -1; dz <= 1; ++dz)
      {
        for (int dr = -1; dr <= 1; ++dr)
          {
            const auto found = rows.find({key.first + dz, key.second + dr});
            if (found == rows.end()) { continue; }
            const auto &row = found->second;
            const auto d = std::hypot(x[0] - row[0], x[1] - row[1]);
            if (d <= tolerance && d < distance)
              {
                distance = d;
                nearest = &row;
              }
          }
      }
    if (!nearest)
      {
        throw std::invalid_argument("Initial sample missing at (" + std::to_string(x[0])
                                    + "," + std::to_string(x[1])
                                    + "); regenerate samples for this mesh/order");
      }
    const auto &row = *nearest;
    ThermodynamicInput thermo = pressure_temperature
      ? ThermodynamicInput(PressureTemperature{row[2], row[3]})
      : ThermodynamicInput(DensityTemperature{row[2], row[3]});
    return {thermo, {row[4], row[5]}};
  }
};
}
