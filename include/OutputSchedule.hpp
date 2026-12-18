// Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
//
// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace Theseus
{
  // Translate deprecated output settings once at startup. Returns migration
  // warnings; leaves runtime unchanged if validation fails.
  std::vector<std::string> NormalizeOutputConfiguration(nlohmann::json &runtime);

  // An absent interval contributes no periodic output trigger. Initial and final
  // writes are handled separately from these periodic intervals.
  struct OutputIntervals
  {
    std::optional<double> simulation_time;
    std::optional<int> steps;
    std::optional<double> wallclock_seconds;

    static OutputIntervals FromJson(const nlohmann::json &section,
                                    const std::string &location,
                                    bool allow_wallclock)
    {
      if (!section.is_object())
        {
          throw std::invalid_argument(location + " must be an object");
        }

      OutputIntervals result;
      result.simulation_time = ReadPositiveInterval(section, "time_interval", location);
      if (section.contains("step_interval"))
        {
          const auto &value = section.at("step_interval");
          if (!value.is_number_integer() || value <= 0
              || value > std::numeric_limits<int>::max())
            {
              throw std::invalid_argument(
                location + ".step_interval must be a positive integer within the cycle range");
            }
          result.steps = value.get<int>();
        }

      if (section.contains("wallclock_interval_seconds"))
        {
          if (!allow_wallclock)
            {
              throw std::invalid_argument(
                location + ".wallclock_interval_seconds is supported only for checkpoint output");
            }
          result.wallclock_seconds =
            ReadPositiveInterval(section, "wallclock_interval_seconds", location);
        }
      return result;
    }

  private:
    static std::optional<double> ReadPositiveInterval(
      const nlohmann::json &section, const char *key, const std::string &location)
    {
      if (!section.contains(key))
        {
          return std::nullopt;
        }
      const auto &value = section.at(key);
      if (!value.is_number())
        {
          throw std::invalid_argument(location + "." + key + " must be a positive finite number");
        }
      const double interval = value.get<double>();
      if (!std::isfinite(interval) || interval <= 0.0)
        {
          throw std::invalid_argument(location + "." + key + " must be a positive finite number");
        }
      return interval;
    }
  };

  class OutputSchedule
  {
  private:
    OutputIntervals intervals_;
    double next_time_;
    int last_written_cycle_;
    double last_written_wallclock_;

    static bool TimeReached(double time, double target)
    {
      if (!std::isfinite(target))
        {
          return false;
        }
      const double tolerance = 8.0 * std::numeric_limits<double>::epsilon()
        * std::max(std::abs(time), std::abs(target));
      return time >= target || target - time <= tolerance;
    }

    double NextTimeAfter(double time) const
    {
      if (!intervals_.simulation_time)
        {
          return std::numeric_limits<double>::infinity();
        }
      const long double interval = *intervals_.simulation_time;
      long double multiple = std::floor(static_cast<long double>(time) / interval) + 1.0L;
      double target = static_cast<double>(multiple * interval);
      if (TimeReached(time, target))
        {
          multiple += 1.0L;
          target = static_cast<double>(multiple * interval);
        }
      // Very large time/interval ratios cannot resolve successive output times.
      // Report that configuration instead of silently dropping output events.
      if (!std::isfinite(target) || TimeReached(time, target))
        {
          throw std::invalid_argument(
            "Output time interval is too small to resolve at the current simulation time");
        }
      return target;
    }

  public:
    // A restart begins from an existing state. Only subsequently completed steps
    // make a completion write necessary; fresh-start writes are explicit calls.
    OutputSchedule(const OutputIntervals &intervals, double time, int cycle,
                   double elapsed_wallclock)
      : intervals_(intervals), next_time_(NextTimeAfter(time)),
        last_written_cycle_(cycle), last_written_wallclock_(elapsed_wallclock)
    {
    }

    double NextTime() const { return next_time_; }

    bool StepsSinceWrite(int cycle) const
    {
      return cycle > last_written_cycle_;
    }

    bool Due(double time, int cycle, double elapsed_wallclock) const
    {
      if (!StepsSinceWrite(cycle))
        {
          return false;
        }
      const bool time_due = TimeReached(time, next_time_);
      const bool steps_due = intervals_.steps && cycle % *intervals_.steps == 0;
      const bool wallclock_due = intervals_.wallclock_seconds
        && elapsed_wallclock - last_written_wallclock_ > *intervals_.wallclock_seconds;
      return time_due || steps_due || wallclock_due;
    }

    void RecordWrite(double time, int cycle, double elapsed_wallclock)
    {
      if (TimeReached(time, next_time_))
        {
          next_time_ = NextTimeAfter(time);
        }
      last_written_cycle_ = cycle;
      last_written_wallclock_ = elapsed_wallclock;
    }
  };
}
