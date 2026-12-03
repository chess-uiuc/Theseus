// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include <array>
#include <cmath>
#include <stdexcept>

namespace Theseus
{
  /// Subsonic Ringleb branch on [.5,1] x [1,1.5], gamma=1.4, R=1.
  /// x=cos(2theta)/(2rho q^2)+J/2, y=sin(2theta)/(2rho q^2).
  inline std::array<double, 4> RinglebState(double x, double y)
  {
    if (!std::isfinite(x + y) || x < .5 - 1.e-12 || x > 1. + 1.e-12 ||
        y < 1. - 1.e-12 || y > 1.5 + 1.e-12)
      { throw std::invalid_argument("RinglebIC requires the selected subsonic rectangle"); }
    auto residual = [x, y](long double speed)
    {
      const long double c = std::sqrt(1.L - speed * speed / 5.L);
      const long double rho = std::pow(c, 5);
      const long double J = 1.L/c + 1.L/(3.L*c*c*c) + 1.L/(5.L*std::pow(c,5))
        - .5L*std::log((1.L+c)/(1.L-c));
      const long double shifted_x = x - J/2.L;
      return shifted_x*shifted_x + y*y - 1.L/(4.L*rho*rho*std::pow(speed,4));
    };
    long double lower = .05L, upper = .9L;
    if (!(residual(lower) < 0 && residual(upper) > 0))
      { throw std::invalid_argument("Ringleb subsonic root is not bracketed"); }
    for (int iteration = 0; iteration < 100; ++iteration)
      {
        const long double middle = (lower + upper)/2.L;
        if (middle == lower || middle == upper) { break; }
        if (residual(middle) > 0) { upper = middle; }
        else { lower = middle; }
      }
    const long double speed = (lower + upper)/2.L;
    const long double c = std::sqrt(1.L-speed*speed/5.L);
    const long double rho = std::pow(c,5);
    const long double pressure = std::pow(c,7)/1.4L;
    const long double J = 1.L/c + 1.L/(3.L*c*c*c) + 1.L/(5.L*std::pow(c,5))
      - .5L*std::log((1.L+c)/(1.L-c));
    const long double angle = .5L*std::atan2(y, x-J/2.L);
    return {double(rho), double(rho*speed*std::cos(angle)),
            double(rho*speed*std::sin(angle)), double(pressure/.4L+.5L*rho*speed*speed)};
  }
}
