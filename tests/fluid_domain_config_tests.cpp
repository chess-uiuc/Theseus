// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/FluidDomainConfig.hpp"
#include "unit_test.hpp"
using Theseus::Coupling::FluidDomainConfig;
namespace
{
bool
Rejected (const nlohmann::json &runtime)
{
  try
    {
      FluidDomainConfig::FromRuntime (runtime);
    }
  catch (const std::exception &)
    {
      return true;
    }
  return false;
}
}
TEST (fluid_domain_is_optional)
{
  EXPECT_TRUE (!FluidDomainConfig::FromRuntime (nlohmann::json::object ()).enabled);
  return 0;
}
TEST (fluid_domain_reads_selection_and_cut_name)
{
  const auto runtime = nlohmann::json::parse (
      R"({"use_nc_mesh":false,"fluid_domain":{"attributes":[1,3],"cut_boundary_name":"wall"}})");
  const auto config = FluidDomainConfig::FromRuntime (runtime);
  EXPECT_TRUE (config.enabled);
  EXPECT_EQ (config.attributes.size (), 2);
  EXPECT_EQ (config.attributes[1], 3);
  EXPECT_TRUE (config.cut_boundary_name == "wall");
  return 0;
}
TEST (fluid_domain_rejects_invalid_attribute_ids)
{
  for (const auto &domain :
       { R"(null)", R"({})", R"({"attributes":[]})", R"({"attributes":[0]})", R"({"attributes":[-1]})",
         R"({"attributes":[1.5]})", R"({"attributes":[true]})", R"({"attributes":[2147483648]})" })
    {
      auto runtime = nlohmann::json::parse (R"({"use_nc_mesh":false})");
      runtime["fluid_domain"] = nlohmann::json::parse (domain);
      EXPECT_TRUE (Rejected (runtime));
    }
  return 0;
}
TEST (fluid_domain_requires_supported_parent_geometry)
{
  auto runtime = nlohmann::json::parse (R"({"fluid_domain":{"attributes":[1]}})");
  EXPECT_TRUE (!Rejected (runtime));
  runtime["dim"] = 3;
  EXPECT_TRUE (Rejected (runtime));
  runtime["dim"] = 2;
  EXPECT_TRUE (!Rejected (runtime));
  return 0;
}
