// Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
//
// SPDX-License-Identifier: BSD-3-Clause
#include "OutputSchedule.hpp"
#include "unit_test.hpp"

#include <limits>

using Theseus::OutputIntervals;
using nlohmann::json;

namespace
{
  bool Rejects(const json &section, bool checkpoint, const std::string &setting)
  {
    try
      {
        OutputIntervals::FromJson(section, "runTime.output", checkpoint);
      }
    catch (const std::invalid_argument &error)
      {
        return std::string(error.what()).find(setting) != std::string::npos;
      }
    return false;
  }
}

TEST(omitted_output_intervals_do_not_create_periodic_triggers)
{
  for (bool checkpoint : {false, true})
    {
      const auto intervals = OutputIntervals::FromJson(json::object(), "output", checkpoint);
      EXPECT_TRUE(!intervals.simulation_time);
      EXPECT_TRUE(!intervals.steps);
      EXPECT_TRUE(!intervals.wallclock_seconds);
    }
  return 0;
}

TEST(simulation_time_output_does_not_implicitly_enable_other_triggers)
{
  const auto intervals = OutputIntervals::FromJson({{"time_interval", 1e-6}}, "output", false);
  EXPECT_EQ(*intervals.simulation_time, 1e-6);
  EXPECT_TRUE(!intervals.steps);
  EXPECT_TRUE(!intervals.wallclock_seconds);
  return 0;
}

TEST(checkpoint_intervals_are_independently_configurable)
{
  const auto intervals = OutputIntervals::FromJson(
    {{"time_interval", 1e-6}, {"step_interval", 1000},
     {"wallclock_interval_seconds", 600}}, "output", true);
  EXPECT_EQ(*intervals.simulation_time, 1e-6);
  EXPECT_EQ(*intervals.steps, 1000);
  EXPECT_EQ(*intervals.wallclock_seconds, 600.0);

  const auto steps_only = OutputIntervals::FromJson({{"step_interval", 7}}, "output", true);
  EXPECT_EQ(*steps_only.steps, 7);
  EXPECT_TRUE(!steps_only.simulation_time);
  EXPECT_TRUE(!steps_only.wallclock_seconds);
  return 0;
}

TEST(output_intervals_reject_invalid_time_values)
{
  for (const char *key : {"time_interval", "wallclock_interval_seconds"})
    {
      for (const json &value : {json(0), json(-0.1), json("1e-6"), json(true),
                                json(nullptr), json::array(),
                                json(std::numeric_limits<double>::infinity()),
                                json(std::numeric_limits<double>::quiet_NaN())})
        {
          EXPECT_TRUE(Rejects({{key, value}}, true, key));
        }
    }
  return 0;
}

TEST(output_intervals_reject_noninteger_or_out_of_range_steps)
{
  for (const json &value : {json(0), json(-1), json(1.5), json(1000.0),
                            json(true), json("1000"), json(nullptr),
                            json(2147483648ULL), json(18446744073709551615ULL)})
    {
      EXPECT_TRUE(Rejects({{"step_interval", value}}, true, "step_interval"));
    }
  const auto intervals = OutputIntervals::FromJson(
    {{"step_interval", std::numeric_limits<int>::max()}}, "output", true);
  EXPECT_EQ(*intervals.steps, std::numeric_limits<int>::max());
  return 0;
}

TEST(visualization_rejects_a_wallclock_interval_instead_of_ignoring_it)
{
  EXPECT_TRUE(Rejects({{"wallclock_interval_seconds", 600}}, false,
                      "wallclock_interval_seconds"));
  return 0;
}

TEST(output_intervals_require_an_object)
{
  EXPECT_TRUE(Rejects(json::array(), true, "must be an object"));
  EXPECT_TRUE(Rejects(nullptr, true, "must be an object"));
  return 0;
}
