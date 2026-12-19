// Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
//
// SPDX-License-Identifier: BSD-3-Clause
#include "OutputSchedule.hpp"
#include "unit_test.hpp"

using Theseus::OutputIntervals;
using Theseus::OutputSchedule;

TEST(restart_time_resumes_on_global_simulation_time_multiples)
{
  OutputIntervals intervals;
  intervals.simulation_time = 1e-6;
  OutputSchedule schedule(intervals, 1.73052880372087e-6, 4915, 0.0);
  EXPECT_EQ(schedule.NextTime(), 2e-6);
  EXPECT_TRUE(!schedule.Due(1.9e-6, 4916, 1.0));
  EXPECT_TRUE(schedule.Due(2e-6, 4917, 2.0));
  schedule.RecordWrite(2e-6, 4917, 2.1);
  EXPECT_CLOSE(schedule.NextTime(), 3e-6, 1e-21);
  EXPECT_TRUE(!schedule.Due(2e-6, 4917, 3.0));
  return 0;
}

TEST(restart_on_a_time_boundary_schedules_the_following_multiple)
{
  OutputIntervals intervals;
  intervals.simulation_time = 0.1;
  for (double time : {0.3, 0.1 + 0.2,
                       std::nextafter(0.3, 0.0), std::nextafter(0.3, 1.0)})
    {
      OutputSchedule schedule(intervals, time, 3, 0.0);
      EXPECT_EQ(schedule.NextTime(), 0.4);
    }
  OutputSchedule earlier(intervals, 0.3 - 1e-8, 3, 0.0);
  EXPECT_CLOSE(earlier.NextTime(), 0.3, 1e-16);
  return 0;
}

TEST(step_and_wallclock_writes_do_not_shift_the_simulation_time_grid)
{
  OutputIntervals intervals;
  intervals.simulation_time = 1e-6;
  intervals.steps = 1000;
  intervals.wallclock_seconds = 600.0;
  OutputSchedule schedule(intervals, 0.0, 0, 0.0);
  EXPECT_TRUE(schedule.Due(0.2e-6, 1000, 10.0));
  schedule.RecordWrite(0.2e-6, 1000, 11.0);
  EXPECT_EQ(schedule.NextTime(), 1e-6);
  EXPECT_TRUE(schedule.Due(0.5e-6, 1001, 612.0));
  schedule.RecordWrite(0.5e-6, 1001, 613.0);
  EXPECT_EQ(schedule.NextTime(), 1e-6);
  EXPECT_TRUE(schedule.Due(1e-6, 1002, 614.0));
  return 0;
}

TEST(restart_steps_use_absolute_cycles_and_suppress_repeated_writes)
{
  OutputIntervals intervals;
  intervals.steps = 1000;
  OutputSchedule schedule(intervals, 0.1, 1490, 0.0);
  EXPECT_TRUE(!schedule.Due(0.2, 1999, 1.0));
  EXPECT_TRUE(schedule.Due(0.3, 2000, 2.0));
  schedule.RecordWrite(0.3, 2000, 3.0);
  EXPECT_TRUE(!schedule.Due(0.3, 2000, 4.0));
  EXPECT_TRUE(!schedule.StepsSinceWrite(2000));
  EXPECT_TRUE(schedule.StepsSinceWrite(2001));
  return 0;
}

TEST(wallclock_interval_restarts_with_each_successful_checkpoint)
{
  OutputIntervals intervals;
  intervals.wallclock_seconds = 600.0;
  OutputSchedule schedule(intervals, 0.1, 1490, 20.0);
  EXPECT_TRUE(!schedule.Due(0.2, 1491, 620.0));
  EXPECT_TRUE(schedule.Due(0.2, 1491, 620.1));
  schedule.RecordWrite(0.2, 1491, 625.0);
  EXPECT_TRUE(!schedule.Due(0.3, 1492, 1225.0));
  EXPECT_TRUE(schedule.Due(0.3, 1492, 1225.1));
  return 0;
}

TEST(no_intervals_means_only_explicit_initial_and_completion_writes)
{
  OutputSchedule schedule(OutputIntervals{}, 0.0, 0, 0.0);
  EXPECT_TRUE(std::isinf(schedule.NextTime()));
  EXPECT_TRUE(!schedule.Due(100.0, 1000, 1e9));
  EXPECT_TRUE(!schedule.StepsSinceWrite(0));
  EXPECT_TRUE(schedule.StepsSinceWrite(1));
  schedule.RecordWrite(100.0, 1000, 1e9);
  EXPECT_TRUE(!schedule.StepsSinceWrite(1000));
  return 0;
}

TEST(coincident_triggers_are_satisfied_by_one_write)
{
  OutputIntervals intervals;
  intervals.simulation_time = 1e-6;
  intervals.steps = 1000;
  intervals.wallclock_seconds = 600;
  OutputSchedule schedule(intervals, 0.0, 0, 0.0);
  EXPECT_TRUE(schedule.Due(1e-6, 1000, 601.0));
  schedule.RecordWrite(1e-6, 1000, 602.0);
  EXPECT_TRUE(!schedule.Due(1e-6, 1000, 603.0));
  EXPECT_EQ(schedule.NextTime(), 2e-6);
  return 0;
}

TEST(small_simulation_times_are_not_compared_with_a_unit_scale_tolerance)
{
  OutputIntervals intervals;
  intervals.simulation_time = 1e-16;
  OutputSchedule schedule(intervals, 0.0, 0, 0.0);
  EXPECT_EQ(schedule.NextTime(), 1e-16);
  EXPECT_TRUE(!schedule.Due(0.5e-16, 1, 0.0));
  EXPECT_TRUE(schedule.Due(1e-16, 2, 0.0));
  schedule.RecordWrite(1e-16, 2, 0.0);
  EXPECT_EQ(schedule.NextTime(), 2e-16);
  return 0;
}

TEST(time_grid_uses_multiplication_rather_than_accumulated_addition)
{
  OutputIntervals intervals;
  intervals.simulation_time = 0.1;
  OutputSchedule schedule(intervals, 0.0, 0, 0.0);
  for (int cycle = 1; cycle <= 10000; cycle++)
    {
      const double time = cycle * 0.1;
      // Allow rounding difference
      EXPECT_CLOSE(schedule.NextTime(), time, 2e-13);
      EXPECT_TRUE(schedule.Due(time, cycle, 0.0));
      schedule.RecordWrite(time, cycle, 0.0);
    }
  return 0;
}

TEST(unresolvable_time_intervals_report_an_error)
{
  OutputIntervals intervals;
  intervals.simulation_time = 1e-6;
  bool rejected = false;
  try
    {
      OutputSchedule schedule(intervals, 1e16, 100, 0.0);
    }
  catch (const std::invalid_argument &error)
    {
      rejected = std::string(error.what()).find("too small to resolve") != std::string::npos;
    }
  EXPECT_TRUE(rejected);
  return 0;
}
