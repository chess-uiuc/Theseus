// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

namespace Theseus
{
  /// Exact axial annular Couette fixture: p=R=1, gamma=1.4, Pr=0.72.
  /// Constant transport, equal isothermal wall temperatures, no swirl or forcing.
  class AnnularCouetteInitialCondition
  {
    double inner_radius, outer_radius, inner_speed, outer_speed, wall_temperature;

  public:
    AnnularCouetteInitialCondition(double ri, double ro, double ui, double uo, double tw)
      : inner_radius(ri), outer_radius(ro), inner_speed(ui), outer_speed(uo),
        wall_temperature(tw)
    {
      if (!(std::isfinite(ri + ro + ui + uo + tw) && ri > 0 && ro > ri && tw > 0))
        {
          throw std::invalid_argument("Annular Couette requires 0 < ri < ro and positive wall temperature");
        }
    }

    std::array<double, 4> State(double radius) const
    {
      if (!std::isfinite(radius) || radius < inner_radius - 1.e-12 || radius > outer_radius + 1.e-12)
        {
          throw std::invalid_argument("Annular Couette sample outside annulus");
        }
      const double fraction = std::log(radius / inner_radius) / std::log(outer_radius / inner_radius);
      const double speed_difference = inner_speed - outer_speed;
      const double axial_speed = inner_speed - speed_difference * fraction;
      const double cp = 3.5;
      const double temperature = wall_temperature + 0.72 * speed_difference * speed_difference
        / (2. * cp) * fraction * (1. - fraction);
      const double density = 1. / temperature;
      return {density, density * axial_speed, 0., 2.5 + .5 * density * axial_speed * axial_speed};
    }
  };
}
