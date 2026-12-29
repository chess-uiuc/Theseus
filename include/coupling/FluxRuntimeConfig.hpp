// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "json.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace Theseus::Coupling
{
struct FluxRuntimeConfig
{
  bool enabled = false;
  bool write_history = false;
  bool write_device_report = false;
  bool cpu_workers = false;
  int order = 1;
  int maximum_iterations = 1000;
  double frequency = 0, coil_radius = 0, absorbed_power = 0, refresh_interval = 0;
  double exterior_conductivity = 0;
  double relative_tolerance = 1e-12, absolute_tolerance = 1e-12;
  std::vector<double> coil_positions;
  std::vector<int> attributes;

  static FluxRuntimeConfig
  FromRuntime (const nlohmann::json &runtime)
  {
    FluxRuntimeConfig result;
    if (!runtime.contains ("em_coupling"))
      {
        return result;
      }
    const auto &em = runtime.at ("em_coupling");
    if (!em.is_object () || !runtime.contains ("fluid_domain"))
      {
        throw std::invalid_argument ("em_coupling requires an object and fluid_domain selection");
      }
    const auto execution = em.value ("execution", std::string ("in_process"));
    if (execution != "in_process" && execution != "cpu_workers")
      {
        throw std::invalid_argument ("em_coupling.execution must be in_process or cpu_workers");
      }
    result.cpu_workers = execution == "cpu_workers";
    const auto gas = runtime.value ("gas_model", std::string ("cpg"));
    if (gas != "lte" && gas != "lte_helmholtz")
      {
        throw std::invalid_argument (
            "em_coupling requires an LTE gas model supplying electrical conductivity");
      }
    auto number = [&] (const char *name, double fallback, bool required, bool positive)
      {
        if (required && !em.contains (name))
          {
            throw std::invalid_argument (std::string ("em_coupling requires ") + name);
          }
        const double value = em.value (name, fallback);
        if (!std::isfinite (value) || (positive ? value <= 0 : value < 0))
          {
            throw std::invalid_argument (std::string ("Invalid em_coupling ") + name);
          }
        return value;
      };
    result.frequency = number ("frequency", 0, true, true);
    result.coil_radius = number ("coil_radius", 0, true, true);
    result.absorbed_power = number ("absorbed_power", 0, true, false);
    result.refresh_interval = number ("refresh_interval", 0, true, true);
    result.exterior_conductivity = number ("exterior_conductivity", 0, false, false);
    result.relative_tolerance
        = number ("relative_tolerance", result.relative_tolerance, false, false);
    result.absolute_tolerance
        = number ("absolute_tolerance", result.absolute_tolerance, false, false);
    if (result.relative_tolerance == 0 && result.absolute_tolerance == 0)
      {
        throw std::invalid_argument ("EM solve requires a positive relative or absolute tolerance");
      }
    for (const char *name : { "order", "maximum_iterations" })
      {
        if (!em.contains (name) && std::string (name) == "maximum_iterations")
          {
            continue;
          }
        if (!em.contains (name) || !em.at (name).is_number_integer () || em.at (name) <= 0
            || em.at (name) > std::numeric_limits<int>::max ())
          {
            throw std::invalid_argument (std::string ("em_coupling requires a positive integer ")
                                         + name);
          }
      }
    result.order = em.at ("order").get<int> ();
    result.maximum_iterations = em.value ("maximum_iterations", result.maximum_iterations);
    if (!em.contains ("coil_positions") || !em.at ("coil_positions").is_array ()
        || em.at ("coil_positions").empty ())
      {
        throw std::invalid_argument ("em_coupling requires nonempty coil_positions in meters");
      }
    for (const auto &position : em.at ("coil_positions"))
      {
        if (!position.is_number () || !std::isfinite (position.get<double> ()))
          {
            throw std::invalid_argument (
                "em_coupling coil_positions must be finite axial coordinates");
          }
        result.coil_positions.push_back (position.get<double> ());
      }
    if (em.contains ("attributes"))
      {
        if (!em.at ("attributes").is_array () || em.at ("attributes").empty ())
          {
            throw std::invalid_argument (
                "em_coupling attributes must be a nonempty array of volume IDs");
          }
        for (const auto &attribute : em.at ("attributes"))
          {
            if (!attribute.is_number_integer () || attribute <= 0
                || attribute > std::numeric_limits<int>::max ())
              {
                throw std::invalid_argument (
                    "em_coupling attributes must be positive integer volume IDs");
              }
            result.attributes.push_back (attribute.get<int> ());
          }
        std::sort (result.attributes.begin (), result.attributes.end ());
        result.attributes.erase (std::unique (result.attributes.begin (), result.attributes.end ()),
                                 result.attributes.end ());
      }
    result.write_history = em.value ("write_history", false);
    result.write_device_report = em.value ("write_device_report", false);
    result.enabled = true;
    return result;
  }
  nlohmann::json
  Parameters () const
  {
    nlohmann::json result = { { "order", order },
                              { "frequency", frequency },
                              { "coil_radius", coil_radius },
                              { "coil_positions", coil_positions },
                              { "absorbed_power", absorbed_power },
                              { "refresh_interval", refresh_interval },
                              { "exterior_conductivity", exterior_conductivity },
                              { "relative_tolerance", relative_tolerance },
                              { "absolute_tolerance", absolute_tolerance },
                              { "maximum_iterations", maximum_iterations } };
    if (!attributes.empty ())
      {
        result["attributes"] = attributes;
      }
    return result;
  }
};
}
