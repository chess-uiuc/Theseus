// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/FluxRuntimeConfig.hpp"
#include "unit_test.hpp"
using Theseus::Coupling::FluxRuntimeConfig;
namespace
{
nlohmann::json
Valid ()
{
  return nlohmann::json::parse (R"({"gas_model":"lte","fluid_domain":{"attributes":[1]},
    "em_coupling":{"order":3,"frequency":450000,"coil_radius":0.017,
    "coil_positions":[0.063],"absorbed_power":20,"refresh_interval":0.000001}})");
}
bool
Rejects (const nlohmann::json &runtime)
{
  try
    {
      FluxRuntimeConfig::FromRuntime (runtime);
    }
  catch (const std::exception &)
    {
      return true;
    }
  return false;
}
}
TEST (flux_runtime_optional_and_explicit_configuration)
{
  EXPECT_TRUE (!FluxRuntimeConfig::FromRuntime (nlohmann::json::object ()).enabled);
  const auto config = FluxRuntimeConfig::FromRuntime (Valid ());
  EXPECT_TRUE (config.enabled);
  EXPECT_EQ (config.order, 3);
  EXPECT_TRUE (config.coil_positions.size () == 1 && config.absorbed_power == 20);
  return 0;
}
TEST (flux_runtime_rejects_invalid_operating_parameters)
{
  for (const auto *field :
       { "order", "frequency", "coil_radius", "refresh_interval", "maximum_iterations" })
    {
      auto input = Valid ();
      input["em_coupling"][field] = 0;
      EXPECT_TRUE (Rejects (input));
    }
  auto input = Valid ();
  input["em_coupling"]["absorbed_power"] = -1;
  EXPECT_TRUE (Rejects (input));
  input = Valid ();
  input["em_coupling"]["coil_positions"] = nlohmann::json::array ();
  EXPECT_TRUE (Rejects (input));
  input = Valid ();
  input.erase ("fluid_domain");
  EXPECT_TRUE (Rejects (input));
  input = Valid ();
  input["gas_model"] = "cpg";
  EXPECT_TRUE (Rejects (input));
  return 0;
}

TEST (flux_runtime_supports_absolute_or_relative_solver_stopping)
{
  auto input = Valid ();
  input["em_coupling"]["relative_tolerance"] = 0;
  input["em_coupling"]["absolute_tolerance"] = 1e-12;
  EXPECT_TRUE (!Rejects (input));
  input["em_coupling"]["absolute_tolerance"] = 0;
  EXPECT_TRUE (Rejects (input));
  input["em_coupling"]["relative_tolerance"] = 1e-12;
  EXPECT_TRUE (!Rejects (input));
  return 0;
}

TEST (flux_runtime_accepts_checkpoint_restart_and_separates_logging_from_physics)
{
  auto input = Valid ();
  input["checkpoint"] = { { "restart_cycle", 3 } };
  EXPECT_TRUE (!Rejects (input));
  const auto parameters = FluxRuntimeConfig::FromRuntime (input).Parameters ();
  input["em_coupling"]["write_history"] = true;
  EXPECT_TRUE (FluxRuntimeConfig::FromRuntime (input).Parameters () == parameters);
  input["em_coupling"]["absorbed_power"] = 21;
  EXPECT_TRUE (FluxRuntimeConfig::FromRuntime (input).Parameters () != parameters);
  return 0;
}

TEST (flux_runtime_selects_em_volume_attributes)
{
  auto input = Valid ();
  input["em_coupling"]["attributes"] = { 2, 1, 2 };
  const auto config = FluxRuntimeConfig::FromRuntime (input);
  EXPECT_TRUE (config.attributes == std::vector<int> ({ 1, 2 }));
  EXPECT_TRUE (config.Parameters ().at ("attributes") == nlohmann::json ({ 1, 2 }));
  for (const auto &invalid : { nlohmann::json::array (), nlohmann::json (0), nlohmann::json::array ({ 0 }),
                               nlohmann::json::array ({ 1.5 }), nlohmann::json::array ({ "fluid" }) })
    {
      input["em_coupling"]["attributes"] = invalid;
      EXPECT_TRUE (Rejects (input));
    }
  return 0;
}

TEST (flux_runtime_selects_cpu_worker_execution)
{
  auto input = Valid ();
  input["em_coupling"]["execution"] = "in_process";
  EXPECT_TRUE (!FluxRuntimeConfig::FromRuntime(input).cpu_workers);
  input["em_coupling"]["execution"] = "cpu_workers";
  EXPECT_TRUE (FluxRuntimeConfig::FromRuntime(input).cpu_workers);
  input["em_coupling"]["execution"] = "in_process";
  EXPECT_TRUE (!FluxRuntimeConfig::FromRuntime(input).cpu_workers);
  input["em_coupling"]["execution"] = "unknown";
  EXPECT_TRUE (Rejects(input));
  input["em_coupling"]["execution"] = 1;
  EXPECT_TRUE (Rejects(input));
  return 0;
}

TEST (flux_runtime_device_report_does_not_change_physics)
{
  auto input = Valid ();
  const auto original = FluxRuntimeConfig::FromRuntime (input);
  EXPECT_TRUE (!original.write_device_report);
  input["em_coupling"]["write_device_report"] = true;
  const auto reporting = FluxRuntimeConfig::FromRuntime (input);
  EXPECT_TRUE (reporting.write_device_report);
  EXPECT_TRUE (reporting.Parameters () == original.Parameters ());
  return 0;
}
