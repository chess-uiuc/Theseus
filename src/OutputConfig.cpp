// Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
//
// SPDX-License-Identifier: BSD-3-Clause
#include "OutputSchedule.hpp"

#include <initializer_list>

namespace
{
  using nlohmann::json;

  json ReadSection(const json &runtime, const char *name)
  {
    if (!runtime.contains(name))
      {
        return json::object();
      }
    const auto &section = runtime.at(name);
    if (!section.is_object())
      {
        throw std::invalid_argument(std::string("runTime.") + name + " must be an object");
      }
    return section;
  }

  void WarnDeprecated(const char *old_name, const std::string &replacement,
                      std::vector<std::string> &warnings)
  {
    warnings.push_back(std::string("runTime.") + old_name
                       + " is deprecated; use " + replacement);
  }

  void MoveDeprecated(const json &runtime, json &section, const char *section_name,
                      const char *old_name, const char *new_name,
                      std::vector<std::string> &warnings)
  {
    if (!runtime.contains(old_name))
      {
        return;
      }
    const std::string replacement = std::string("runTime.") + section_name + "." + new_name;
    if (section.contains(new_name))
      {
        throw std::invalid_argument(std::string("Do not combine runTime.") + old_name
                                    + " with " + replacement);
      }
    section[new_name] = runtime.at(old_name);
    WarnDeprecated(old_name, replacement, warnings);
  }

  void RejectMixedIntervals(const json &runtime, const json &section,
                            const char *section_name,
                            std::initializer_list<const char *> old_names)
  {
    const bool has_new_interval = section.contains("time_interval")
      || section.contains("step_interval") || section.contains("wallclock_interval_seconds");
    if (!has_new_interval)
      {
        return;
      }
    for (const char *old_name : old_names)
      {
        if (runtime.contains(old_name))
          {
            throw std::invalid_argument(std::string("Do not combine runTime.") + old_name
                                        + " with runTime." + section_name
                                        + " interval settings; migrate the deprecated frequencies together");
          }
      }
  }

  void ValidateSection(json &section, const char *name,
                       std::initializer_list<const char *> supported)
  {
    const std::string location = std::string("runTime.") + name;
    for (const auto &entry : section.items())
      {
        if (std::find(supported.begin(), supported.end(), entry.key()) == supported.end())
          {
            throw std::invalid_argument("Unknown output setting " + location + "." + entry.key());
          }
      }
    if (!section.contains("enabled"))
      {
        section["enabled"] = false;
      }
    if (!section.at("enabled").is_boolean())
      {
        throw std::invalid_argument(location + ".enabled must be true or false");
      }
    if (section.contains("directory")
        && (!section.at("directory").is_string()
            || section.at("directory").get<std::string>().empty()))
      {
        throw std::invalid_argument(location + ".directory must be a nonempty string");
      }
    Theseus::OutputIntervals::FromJson(section, location, std::string(name) == "checkpoint");
  }
}

namespace Theseus
{
  std::vector<std::string> NormalizeOutputConfiguration(nlohmann::json &runtime)
  {
    if (!runtime.is_object())
      {
        throw std::invalid_argument("runTime must be an object");
      }
    auto visualization = ReadSection(runtime, "visualization");
    auto checkpoint = ReadSection(runtime, "checkpoint");
    std::vector<std::string> warnings;

    RejectMixedIntervals(runtime, visualization, "visualization",
                         {"initial_save_dt", "vis_steps", "refined_save_dt", "refined_trigger"});
    RejectMixedIntervals(runtime, checkpoint, "checkpoint", {"checkpoint_dt"});

    MoveDeprecated(runtime, visualization, "visualization", "visualize", "enabled", warnings);
    MoveDeprecated(runtime, visualization, "visualization", "initial_save_dt", "time_interval", warnings);
    MoveDeprecated(runtime, visualization, "visualization", "vis_steps", "step_interval", warnings);
    MoveDeprecated(runtime, visualization, "visualization", "paraview_folder", "directory", warnings);
    if (runtime.contains("refined_save_dt"))
      {
        if (!runtime.contains("initial_save_dt"))
          {
            throw std::invalid_argument(
              "runTime.refined_save_dt requires migration: set visualization.time_interval explicitly");
          }
        // Validate both supplied intervals before comparing them; do not invent
        // the former implicit initial interval when it was not supplied.
        const auto refined = OutputIntervals::FromJson(
          {{"time_interval", runtime.at("refined_save_dt")}}, "runTime.refined_save_dt", false);
        const auto initial = OutputIntervals::FromJson(visualization, "runTime.visualization", false);
        if (*refined.simulation_time != *initial.simulation_time)
          {
            throw std::invalid_argument(
              "Changing visualization cadence during a run is no longer supported: replace "
              "initial_save_dt/refined_save_dt/refined_trigger with visualization.time_interval; "
              "change the interval when restarting for a later phase");
          }
        WarnDeprecated("refined_save_dt", "runTime.visualization.time_interval", warnings);
      }
    if (runtime.contains("refined_trigger"))
      {
        WarnDeprecated("refined_trigger", "one constant runTime.visualization.time_interval", warnings);
      }

    if (runtime.contains("paraview") || runtime.contains("visit"))
      {
        if (visualization.contains("format"))
          {
            throw std::invalid_argument(
              "Do not combine runTime.paraview/visit with runTime.visualization.format");
          }
        for (const char *name : {"paraview", "visit"})
          {
            if (runtime.contains(name))
              {
                if (!runtime.at(name).is_boolean())
                  {
                    throw std::invalid_argument(std::string("runTime.") + name + " must be true or false");
                  }
                WarnDeprecated(name, "runTime.visualization.format", warnings);
              }
          }
        // Legacy selection gave VisIt precedence; otherwise it always chose ParaView.
        visualization["format"] = runtime.value("visit", false) ? "visit" : "paraview";
      }
    if (visualization.contains("format")
        && visualization.at("format") != "paraview" && visualization.at("format") != "visit")
      {
        throw std::invalid_argument("runTime.visualization.format must be 'paraview' or 'visit'");
      }

    MoveDeprecated(runtime, checkpoint, "checkpoint", "checkpoint_save", "enabled", warnings);
    MoveDeprecated(runtime, checkpoint, "checkpoint", "checkpoint_dt", "time_interval", warnings);
    MoveDeprecated(runtime, checkpoint, "checkpoint", "checkpoints_folder", "directory", warnings);
    if (runtime.contains("checkpoint_load") || runtime.contains("checkpoint_cycle"))
      {
        if (checkpoint.contains("restart_cycle"))
          {
            throw std::invalid_argument(
              "Do not combine runTime.checkpoint_load/checkpoint_cycle with checkpoint.restart_cycle");
          }
        if (runtime.contains("checkpoint_load") && !runtime.at("checkpoint_load").is_boolean())
          {
            throw std::invalid_argument("runTime.checkpoint_load must be true or false");
          }
        if (runtime.value("checkpoint_load", false))
          {
            if (!runtime.contains("checkpoint_cycle"))
              {
                throw std::invalid_argument("runTime.checkpoint_load requires an explicit checkpoint_cycle");
              }
            checkpoint["restart_cycle"] = runtime.at("checkpoint_cycle");
          }
        for (const char *name : {"checkpoint_load", "checkpoint_cycle"})
          {
            if (runtime.contains(name))
              {
                WarnDeprecated(name, "runTime.checkpoint.restart_cycle (omit for a fresh start)", warnings);
              }
          }
      }
    if (checkpoint.contains("restart_cycle"))
      {
        const auto &cycle = checkpoint.at("restart_cycle");
        if (!cycle.is_number_integer() || cycle < 0 || cycle > std::numeric_limits<int>::max())
          {
            throw std::invalid_argument("runTime.checkpoint.restart_cycle must be a nonnegative integer within the cycle range");
          }
      }

    ValidateSection(visualization, "visualization",
                    {"enabled", "time_interval", "step_interval", "directory", "format", "fields", "mesh_mode"});
    ValidateSection(checkpoint, "checkpoint",
                    {"enabled", "time_interval", "step_interval", "wallclock_interval_seconds", "directory", "restart_cycle"});

    auto normalized = runtime;
    normalized["visualization"] = std::move(visualization);
    normalized["checkpoint"] = std::move(checkpoint);
    for (const char *name : {"visualize", "initial_save_dt", "vis_steps", "refined_save_dt", "refined_trigger",
                             "paraview_folder", "paraview", "visit", "checkpoint_save", "checkpoint_dt",
                             "checkpoints_folder", "checkpoint_load", "checkpoint_cycle"})
      {
        normalized.erase(name);
      }
    runtime = std::move(normalized);
    return warnings;
  }
}
