#include "unit_test.hpp"
#include "AnnularCouetteInitialCondition.hpp"

TEST(WallStates)
{
  Theseus::AnnularCouetteInitialCondition solution(1., 2., 1., 0., 1.);
  const auto inner = solution.State(1.);
  const auto outer = solution.State(2.);
  EXPECT_CLOSE(inner[0], 1., 1.e-14);
  EXPECT_CLOSE(inner[1], 1., 1.e-14);
  EXPECT_CLOSE(inner[3], 3., 1.e-14);
  EXPECT_CLOSE(outer[0], 1., 1.e-14);
  EXPECT_CLOSE(outer[1], 0., 1.e-14);
  EXPECT_CLOSE(outer[3], 2.5, 1.e-14);
  return 0;
}

TEST(ViscousHeatingMaximumAndPressure)
{
  Theseus::AnnularCouetteInitialCondition solution(1., 2., 1., 0., 1.);
  const auto state = solution.State(std::sqrt(2.));
  const double expected_temperature = 1. + .72 / 28.;
  EXPECT_CLOSE(state[0], 1. / expected_temperature, 1.e-14);
  EXPECT_CLOSE(state[1] / state[0], .5, 1.e-14);
  EXPECT_CLOSE(state[2], 0., 1.e-14);
  EXPECT_CLOSE(.4 * (state[3] - .5 * state[1] * state[1] / state[0]), 1., 1.e-14);
  return 0;
}

TEST(InvalidAnnulusRejected)
{
  bool rejected = false;
  try { Theseus::AnnularCouetteInitialCondition invalid(0., 2., 1., 0., 1.); }
  catch (const std::invalid_argument &) { rejected = true; }
  EXPECT_TRUE(rejected);
  rejected = false;
  try { Theseus::AnnularCouetteInitialCondition solution(1., 2., 1., 0., 1.); solution.State(.9); }
  catch (const std::invalid_argument &) { rejected = true; }
  EXPECT_TRUE(rejected);
  return 0;
}
