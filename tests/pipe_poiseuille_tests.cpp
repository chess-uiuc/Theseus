// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "unit_test.hpp"
#include "PipePoiseuilleInitialCondition.hpp"
#include "sources/ConstantForce.hpp"
#include <limits>

TEST(PipeCenterAndWall)
{
  const auto center = Theseus::PipePoiseuilleState(0.);
  const auto wall = Theseus::PipePoiseuilleState(1.);
  EXPECT_CLOSE(center[1] / center[0], 1., 1.e-14);
  EXPECT_CLOSE(1. / center[0], 1. + .72 / 14., 1.e-14);
  EXPECT_CLOSE(.4 * (center[3] - .5 * center[1] * center[1] / center[0]), 1., 1.e-14);
  EXPECT_CLOSE(wall[0], 1., 1.e-14);
  EXPECT_CLOSE(wall[1], 0., 1.e-14);
  EXPECT_CLOSE(wall[3], 2.5, 1.e-14);
  return 0;
}

TEST(ConstantForceIsPerVolumeAndIncludesLocalWork)
{
  using namespace Theseus::Sources;
  const nlohmann::json runtime = nlohmann::json::object();
  const BuildContext context{2, 4, true, runtime};
  const ConstantForceModel model({{"force", {.04, -.02}}}, context);
  mfem::real_t state[4] = {2., 4., -6., 20.};
  mfem::real_t rhs[4] = {};
  Point point{};
  point.mesh.dimension = 2;
  point.mesh.dofs = 1;
  point.mesh.equations = 4;
  point.mesh.layout = Theseus::StateLayout(2, 1);
  point.stage.state = state;
  const SourceAccumulator output{rhs, 1, 0};
  model.MakeEvaluator(point.stage)(point, output);
  EXPECT_CLOSE(rhs[0], 0., 1.e-14);
  EXPECT_CLOSE(rhs[1], .04, 1.e-14);
  EXPECT_CLOSE(rhs[2], -.02, 1.e-14);
  EXPECT_CLOSE(rhs[3], .14, 1.e-14);
  return 0;
}

TEST(InvalidForceAndRadiusRejected)
{
  using namespace Theseus::Sources;
  const nlohmann::json runtime = nlohmann::json::object();
  const BuildContext context{2, 4, true, runtime};
  bool rejected = false;
  try { ConstantForceModel model({{"force", {.04}}}, context); }
  catch (const std::invalid_argument &) { rejected = true; }
  EXPECT_TRUE(rejected);
  rejected = false;
  try { ConstantForceModel model({{"force", {.04, std::numeric_limits<double>::infinity()}}}, context); }
  catch (const std::invalid_argument &) { rejected = true; }
  EXPECT_TRUE(rejected);
  rejected = false;
  try { Theseus::PipePoiseuilleState(-.01); }
  catch (const std::invalid_argument &) { rejected = true; }
  EXPECT_TRUE(rejected);
  return 0;
}
