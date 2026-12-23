// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "mfem.hpp"
#include <cmath>

namespace Theseus::Sources
{
  /// Independent continuous cylindrical CNS residual; no production numerical kernels.
  /// Steady no-swirl field, gamma=1.4, R=1, ordinary physical conservative state.
  MFEM_HOST_DEVICE inline void AxisymmetricCNSMMS(mfem::real_t z, mfem::real_t r,
                                                  mfem::real_t mu, mfem::real_t kappa,
                                                  mfem::real_t *state, mfem::real_t *forcing)
  {
    constexpr mfem::real_t pi = 3.1415926535897932384626433832795;
    constexpr mfem::real_t k = pi, l = 2*pi;
    const auto C = std::cos(k*r), S = std::sin(k*r);
    const auto c = std::cos(l*z), s = std::sin(l*z);
    const auto rho = 1. + .1*C*c;
    const auto p = 1./1.4 + .05*C*s;
    const auto u = .3 + .06*C*c;
    const auto v = .07*r*C*s;
    const auto rho_z = -.1*l*C*s, rho_r = -.1*k*S*c;
    const auto rho_zz = -.1*l*l*C*c, rho_rr = -.1*k*k*C*c;
    const auto p_z = .05*l*C*c, p_r = -.05*k*S*s;
    const auto p_zz = -.05*l*l*C*s, p_rr = -.05*k*k*C*s;
    const auto u_z = -.06*l*C*s, u_r = -.06*k*S*c;
    const auto u_zz = -.06*l*l*C*c, u_rr = -.06*k*k*C*c;
    const auto u_zr = .06*l*k*S*s;
    const auto v_z = .07*l*r*C*c, v_r = .07*(C-k*r*S)*s;
    const auto v_zz = -.07*l*l*r*C*s;
    const auto v_rr = .07*(-2*k*S-k*k*r*C)*s;
    const auto v_zr = .07*l*(C-k*r*S)*c;

    // Analytic quotients, valid on and off axis without a radius-clipping band.
    const auto beta = .07*C*s; // v/r, extended analytically to r=0.
    const auto beta_z = .07*l*C*c;
    const auto beta_r = -.07*k*S*s; // (v_r-v/r)/r.
    const auto sine_over_radius = r == 0. ? k : S/r;
    const auto u_r_over_radius = -.06*k*sine_over_radius*c;
    const auto rho_r_over_radius = -.1*k*sine_over_radius*c;
    const auto p_r_over_radius = -.05*k*sine_over_radius*s;
    const auto divergence = u_z+v_r+beta;
    const auto divergence_z = u_zz+v_zr+beta_z;
    const auto divergence_r = u_zr+v_rr+beta_r;

    const auto tau_zz = mu*(2*u_z-2*divergence/3);
    const auto tau_rr = mu*(2*v_r-2*divergence/3);
    const auto tau_tt = mu*(2*beta-2*divergence/3);
    const auto tau_zr = mu*(u_r+v_z);
    const auto stress_div_z = mu*(u_zz+u_rr+u_r_over_radius+divergence_z/3);
    const auto stress_div_r = mu*(v_zz+v_rr+beta_r+divergence_r/3);

    // Temperature is p/rho (R=1). These are its independent quotient derivatives.
    const auto rho2 = rho*rho, rho3 = rho2*rho;
    const auto T_zz = p_zz/rho-p*rho_zz/rho2-2*p_z*rho_z/rho2+2*p*rho_z*rho_z/rho3;
    const auto T_rr = p_rr/rho-p*rho_rr/rho2-2*p_r*rho_r/rho2+2*p*rho_r*rho_r/rho3;
    const auto T_r_over_radius = p_r_over_radius/rho-p*rho_r_over_radius/rho2;
    const auto dissipation = tau_zz*u_z+tau_zr*(u_r+v_z)+tau_rr*v_r+tau_tt*beta;
    const auto viscous_energy = u*stress_div_z+v*stress_div_r+dissipation
      +kappa*(T_zz+T_rr+T_r_over_radius);

    const auto mass_divergence = rho_z*u+rho*u_z+rho_r*v+rho*v_r+rho*beta;
    const auto speed2 = u*u+v*v;
    const auto enthalpy_density = 3.5*p+.5*rho*speed2;
    const auto H_z = 3.5*p_z+.5*rho_z*speed2+rho*(u*u_z+v*v_z);
    const auto H_r = 3.5*p_r+.5*rho_r*speed2+rho*(u*u_r+v*v_r);
    state[0] = rho;
    state[1] = rho*u;
    state[2] = rho*v;
    state[3] = 2.5*p+.5*rho*speed2;
    forcing[0] = mass_divergence;
    forcing[1] = u*mass_divergence+rho*(u*u_z+v*u_r)+p_z-stress_div_z;
    forcing[2] = v*mass_divergence+rho*(u*v_z+v*v_r)+p_r-stress_div_r;
    forcing[3] = u*H_z+v*H_r+enthalpy_density*divergence-viscous_energy;
  }
}
