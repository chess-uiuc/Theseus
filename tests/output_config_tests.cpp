// Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
//
// SPDX-License-Identifier: BSD-3-Clause
#include "OutputSchedule.hpp"
#include "VisualizationConfig.hpp"
#include "unit_test.hpp"

using nlohmann::json;
using Theseus::NormalizeOutputConfiguration;

namespace
{
  bool NormalizationRejects(json runtime, const std::string &message)
  {
    const auto original = runtime;
    try
      {
        NormalizeOutputConfiguration(runtime);
      }
    catch (const std::invalid_argument &error)
      {
        EXPECT_TRUE(runtime == original);
        return std::string(error.what()).find(message) != std::string::npos;
      }
    return false;
  }
}

TEST(output_normalization_does_not_enable_unspecified_output_or_frequencies)
{
  json runtime = {{"final_time", 1.0}};
  const auto warnings = NormalizeOutputConfiguration(runtime);
  EXPECT_TRUE(warnings.empty());
  EXPECT_TRUE(runtime.at("visualization") == json({{"enabled", false}}));
  EXPECT_TRUE(runtime.at("checkpoint") == json({{"enabled", false}}));
  EXPECT_EQ(runtime.at("final_time").get<double>(), 1.0);
  return 0;
}

TEST(canonical_output_configuration_survives_normalization_unchanged)
{
  json runtime = {
    {"visualization", {{"enabled", true}, {"time_interval", 1e-6},
                       {"fields", {"density", "pressure"}}, {"format", "paraview"},
                       {"directory", "Viz"}, {"mesh_mode", "gll_subcells"}}},
    {"checkpoint", {{"enabled", true}, {"step_interval", 1000},
                    {"wallclock_interval_seconds", 600}, {"restart_cycle", 0},
                    {"directory", "Restart"}}}};
  const auto expected = runtime;
  EXPECT_TRUE(NormalizeOutputConfiguration(runtime).empty());
  EXPECT_TRUE(runtime == expected);
  EXPECT_TRUE(NormalizeOutputConfiguration(runtime).empty());
  return 0;
}

TEST(legacy_visualization_settings_translate_without_inventing_intervals)
{
  json runtime = {{"visualize", true}, {"vis_steps", 1000},
                  {"paraview_folder", "OldViz"}, {"visit", false}, {"paraview", true}};
  const auto warnings = NormalizeOutputConfiguration(runtime);
  EXPECT_EQ(warnings.size(), std::size_t{5});
  EXPECT_TRUE(runtime.at("visualization") == json({{"enabled", true},
    {"step_interval", 1000}, {"directory", "OldViz"}, {"format", "paraview"}}));
  EXPECT_TRUE(!runtime.contains("vis_steps"));
  EXPECT_TRUE(!runtime.contains("visualize"));
  EXPECT_TRUE(warnings.front().find("deprecated") != std::string::npos);
  EXPECT_TRUE(warnings.front().find("visualization.enabled") != std::string::npos);
  return 0;
}

TEST(legacy_checkpoint_loading_is_independent_of_output_enablement_and_frequency)
{
  json runtime = {{"checkpoint_load", true}, {"checkpoint_cycle", 0},
                  {"checkpoints_folder", "Restart"}};
  const auto warnings = NormalizeOutputConfiguration(runtime);
  EXPECT_EQ(warnings.size(), std::size_t{3});
  EXPECT_TRUE(runtime.at("checkpoint") == json({{"enabled", false},
    {"restart_cycle", 0}, {"directory", "Restart"}}));
  EXPECT_TRUE(!runtime.contains("checkpoint_load"));
  return 0;
}

TEST(disabled_legacy_restart_does_not_turn_a_stored_cycle_into_a_load_request)
{
  json runtime = {{"checkpoint_load", false}, {"checkpoint_cycle", 200}};
  NormalizeOutputConfiguration(runtime);
  EXPECT_TRUE(!runtime.at("checkpoint").contains("restart_cycle"));
  return 0;
}

TEST(equal_legacy_refined_intervals_warn_and_reduce_to_one_interval)
{
  json runtime = {{"visualize", true}, {"initial_save_dt", 1e-6},
                  {"refined_save_dt", 1e-6}, {"refined_trigger", 2.0}};
  const auto warnings = NormalizeOutputConfiguration(runtime);
  EXPECT_EQ(warnings.size(), std::size_t{4});
  EXPECT_TRUE(runtime.at("visualization") == json({{"enabled", true}, {"time_interval", 1e-6}}));
  EXPECT_TRUE(!runtime.contains("refined_save_dt"));
  EXPECT_TRUE(!runtime.contains("refined_trigger"));
  return 0;
}

TEST(actual_legacy_cadence_changes_require_migration)
{
  EXPECT_TRUE(NormalizationRejects(
    {{"initial_save_dt", 1e-6}, {"refined_save_dt", 2e-6}}, "change the interval when restarting"));
  EXPECT_TRUE(NormalizationRejects({{"refined_save_dt", 1e-6}}, "set visualization.time_interval explicitly"));
  return 0;
}

TEST(old_and_new_intervals_cannot_silently_combine)
{
  EXPECT_TRUE(NormalizationRejects(
    {{"initial_save_dt", 1e-6}, {"visualization", {{"step_interval", 1000}}}}, "migrate the deprecated frequencies together"));
  EXPECT_TRUE(NormalizationRejects(
    {{"checkpoint_dt", 1e-6}, {"checkpoint", {{"wallclock_interval_seconds", 600}}}}, "checkpoint_dt"));
  return 0;
}

TEST(old_and_new_aliases_reject_ambiguous_duplicates)
{
  EXPECT_TRUE(NormalizationRejects(
    {{"visualize", true}, {"visualization", {{"enabled", true}}}}, "visualization.enabled"));
  EXPECT_TRUE(NormalizationRejects(
    {{"paraview_folder", "Old"}, {"visualization", {{"directory", "New"}}}}, "visualization.directory"));
  EXPECT_TRUE(NormalizationRejects(
    {{"checkpoint_save", true}, {"checkpoint", {{"enabled", true}}}}, "checkpoint.enabled"));
  EXPECT_TRUE(NormalizationRejects(
    {{"checkpoints_folder", "Old"}, {"checkpoint", {{"directory", "New"}}}}, "checkpoint.directory"));
  EXPECT_TRUE(NormalizationRejects(
    {{"checkpoint_load", false}, {"checkpoint", {{"restart_cycle", 0}}}}, "checkpoint.restart_cycle"));
  return 0;
}

TEST(output_configuration_validates_explicit_values_even_if_output_is_disabled)
{
  for (const char *section : {"visualization", "checkpoint"})
    {
      EXPECT_TRUE(NormalizationRejects({{section, {{"enabled", 1}}}}, "enabled"));
      EXPECT_TRUE(NormalizationRejects({{section, {{"directory", ""}}}}, "directory"));
      EXPECT_TRUE(NormalizationRejects({{section, {{"directory", 42}}}}, "directory"));
      EXPECT_TRUE(NormalizationRejects({{section, {{"time_interval", 0}}}}, "time_interval"));
      EXPECT_TRUE(NormalizationRejects({{section, {{"step_interval", 0}}}}, "step_interval"));
      EXPECT_TRUE(NormalizationRejects({{section, {{"time_intervl", 1e-6}}}}, "time_intervl"));
      EXPECT_TRUE(NormalizationRejects({{section, json::array()}}, "must be an object"));
    }
  EXPECT_TRUE(NormalizationRejects(nullptr, "runTime must be an object"));
  return 0;
}

TEST(checkpoint_restart_requires_an_explicit_nonnegative_integer_cycle)
{
  EXPECT_TRUE(NormalizationRejects({{"checkpoint_load", true}}, "explicit checkpoint_cycle"));
  for (const json &cycle : {json(-1), json(0.0), json(true), json(nullptr), json(2147483648ULL)})
    {
      EXPECT_TRUE(NormalizationRejects({{"checkpoint", {{"restart_cycle", cycle}}}}, "restart_cycle"));
    }
  return 0;
}

TEST(legacy_format_selection_preserves_visit_precedence_and_rejects_new_conflicts)
{
  json runtime = {{"visit", true}, {"paraview", true}};
  NormalizeOutputConfiguration(runtime);
  EXPECT_TRUE(runtime.at("visualization").at("format") == "visit");
  EXPECT_TRUE(NormalizationRejects({{"visit", "true"}}, "visit must be true or false"));
  EXPECT_TRUE(NormalizationRejects({{"paraview", 1}}, "paraview must be true or false"));
  EXPECT_TRUE(NormalizationRejects(
    {{"paraview", true}, {"visualization", {{"format", "paraview"}}}}, "Do not combine"));
  EXPECT_TRUE(NormalizationRejects({{"visualization", {{"format", "vtk"}}}}, "format"));
  return 0;
}

TEST(normalization_preserves_existing_visualization_field_and_mesh_selection)
{
  json runtime = {{"visualize", true}, {"initial_save_dt", 1e-6},
    {"visualization", {{"fields", {"velocity", "mach_number"}}, {"mesh_mode", "vtk_high_order"}}}};
  NormalizeOutputConfiguration(runtime);
  const auto config = Theseus::VisualizationConfig::FromRuntime(runtime, false);
  EXPECT_EQ(config.Fields().size(), std::size_t{2});
  EXPECT_TRUE(config.Has(Theseus::VisualizationField::mach_number));
  EXPECT_TRUE(config.MeshMode() == Theseus::VisualizationMeshMode::vtk_high_order);
  return 0;
}

TEST(legacy_invalid_frequencies_are_rejected_with_actionable_settings)
{
  EXPECT_TRUE(NormalizationRejects({{"vis_steps", 0}}, "visualization.step_interval"));
  EXPECT_TRUE(NormalizationRejects({{"initial_save_dt", -1}}, "visualization.time_interval"));
  EXPECT_TRUE(NormalizationRejects({{"checkpoint_dt", 0}}, "checkpoint.time_interval"));
  EXPECT_TRUE(NormalizationRejects({{"refined_save_dt", -1}, {"initial_save_dt", 1}}, "refined_save_dt"));
  EXPECT_TRUE(NormalizationRejects({{"checkpoint_load", 1}}, "checkpoint_load"));
  return 0;
}
