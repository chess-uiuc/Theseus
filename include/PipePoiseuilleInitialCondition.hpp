// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include <array>
#include <cmath>
#include <stdexcept>

namespace Theseus
{
  /// Unit-radius, unit-centerline-speed pipe, p=R=Tw=1, gamma=1.4, Pr=.72.
  inline std::array<double, 4> PipePoiseuilleState(double radius)
  {
    if (!std::isfinite(radius) || radius < 0. || radius > 1. + 1.e-12)
      {
        throw std::invalid_argument("PipePoiseuilleIC requires radius in [0,1]");
      }
    const double squared_radius = radius * radius;
    const double speed = 1. - squared_radius;
    const double temperature = 1. + .72 / 14. * (1. - squared_radius * squared_radius);
    const double density = 1. / temperature;
    return {density, density * speed, 0., 2.5 + .5 * density * speed * speed};
  }
}
