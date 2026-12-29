// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "json.hpp"
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace Theseus::Coupling
{
struct FluidDomainConfig
{
  bool enabled = false;
  std::vector<int> attributes;
  std::string cut_boundary_name;

  static FluidDomainConfig
  FromRuntime (const nlohmann::json &runtime)
  {
    FluidDomainConfig result;
    if (!runtime.contains ("fluid_domain"))
      {
        return result;
      }
    const auto &domain = runtime.at ("fluid_domain");
    if (!domain.is_object () || !domain.contains ("attributes") || !domain.at ("attributes").is_array ()
        || domain.at ("attributes").empty ())
      {
        throw std::invalid_argument ("runTime.fluid_domain requires a nonempty attributes array");
      }
    for (const auto &attribute : domain.at ("attributes"))
      {
        if (!attribute.is_number_integer () || attribute <= 0
            || attribute > std::numeric_limits<int>::max ())
          {
            throw std::invalid_argument ("runTime.fluid_domain attributes must be positive integer IDs");
          }
        result.attributes.push_back (attribute.get<int> ());
      }
    result.cut_boundary_name = domain.value ("cut_boundary_name", std::string ());
    if (runtime.value ("dim", 2) != 2)
      {
        throw std::invalid_argument ("runTime.fluid_domain requires a two-dimensional parent mesh");
      }
    result.enabled = true;
    return result;
  }
};
}
