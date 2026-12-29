// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "DGSEMIntegrator.hpp"
#include "LaxFriedrichsFlux.hpp"
#include "ChandrashekarFlux.hpp"
#include "HLLFlux.hpp"
#include "RoeFlux.hpp"
#include "PirozzoliFlux.hpp"
#include "RanochaFlux.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <typeinfo>
#include <type_traits>

namespace
{
  // Test-only Chandrashekar central flux + Roe dissipation composition.
  // Implements the face-flux interface so the generic fixture can exercise this
  // combination independently of the production Chandrashekar selection.
  struct ChandrashekarRoeDissipationFlux
  {
    template<typename Gas>
    MFEM_HOST_DEVICE void ComputeFaceFlux(
      const Gas &gas, const mfem::real_t *minus, const mfem::real_t *plus,
      const mfem::real_t *normal, mfem::real_t *flux) const
    {
      Theseus::ChandrashekarFlux::ComputeVolumeFluxKernel(
        gas, minus, plus, normal, normal, flux);
      mfem::real_t dissipation[Theseus::MAXEQ] = {0.0};
      Theseus::Roe_dissipation(gas, Theseus::PointStateView{minus},
                             Theseus::PointStateView{plus}, normal, dissipation);
      for (int q = 0; q < gas.num_equations(); ++q)
        {
          flux[q] -= dissipation[q];
        }
    }
  };

  template<typename Gas, typename Flux = Theseus::LaxFriedrichsFlux::InviscidFlux>
  struct FaceContext
  {
    int dim;
    int num_equations;
    int num_face_points;
    bool axisymmetric;
    Gas gas;
    Flux iflux;

    MFEM_HOST_DEVICE int iface_idx(int side, int fp, int q) const
    {
      return (side * num_equations + q) * num_face_points + fp;
    }
  };

  // Test-only closed-form reference calculation for stress and heat flux.
  // Independent of the production viscous kernels and temperature-gradient helper.
  template<typename Gas>
  void Reference(const Gas &gas, bool lte, bool axisymmetric, mfem::real_t radius,
                 const mfem::real_t *state, const mfem::real_t *gx,
                 const mfem::real_t *gy, const mfem::real_t *gz,
                 int stride, int offset, const mfem::real_t *normal,
                 mfem::real_t *flux)
  {
    Theseus::PointStateView S{state};
    const int dim = gas.dim();
    const int energy = dim + 1;
    const mfem::real_t rho = state[0];
    const mfem::real_t temperature = gas.temperature(S);
    const mfem::real_t mu = gas.viscosity(S);
    const mfem::real_t kappa = gas.thermal_conductivity(S);
    const mfem::real_t *gradient[] = {gx, gy, gz};
    mfem::real_t velocity[3] = {};
    mfem::real_t derivative[3][3] = {};
    mfem::real_t div = 0.0;
    for (int i = 0; i < dim; ++i)
      {
        velocity[i] = state[1 + i] / rho;
        for (int j = 0; j < dim; ++j)
          {
            derivative[i][j] = gradient[j][offset + (1 + i) * stride];
          }
        div += derivative[i][i];
      }
    if (axisymmetric)
      {
        if (radius <= Theseus::AxisymmetricGeometry::radius_tolerance)
          {
            div += derivative[1][1];
            velocity[1] = 0.0;
          }
        else
          {
            div += velocity[1] / radius;
          }
      }
    for (int q = 0; q < dim + 2; ++q)
      {
        flux[q] = 0.0;
      }
    for (int i = 0; i < dim; ++i)
      {
        for (int j = 0; j < dim; ++j)
          {
            const mfem::real_t tau = mu * (derivative[i][j] + derivative[j][i]
              - (i == j ? gas.phys.mu_bulk * div : 0.0));
            flux[1 + i] += tau * normal[j];
            flux[energy] += velocity[i] * tau * normal[j];
          }
      }
    for (int j = 0; j < dim; ++j)
      {
        const mfem::real_t thermal_derivative = gradient[j][offset + energy * stride];
        const mfem::real_t density_derivative = gradient[j][offset];
        const mfem::real_t dT = lte ? thermal_derivative
          : (thermal_derivative - gas.phys.R_gas * temperature * density_derivative)
            / (rho * gas.phys.R_gas);
        flux[energy] += kappa * dT * normal[j];
      }
  }

  template<typename Gas, typename Flux = Theseus::LaxFriedrichsFlux::InviscidFlux>
  bool CheckFaces(int dim, int nfp, bool axisymmetric, bool lte,
                  const Gas &host_gas, const Gas &device_gas, bool face_parallel,
                  int generation = 0)
  {
    const int faces = 7;
    const int points = faces * nfp;
    const int equations = dim + 2;
    const int face_size = 2 * equations * nfp;
    mfem::Vector state(faces * face_size), gx(state.Size()), gy(state.Size()), gz(state.Size());
    mfem::Vector normal(points * dim), radius(points), minus_weight(points), plus_weight(points);
    mfem::Vector actual(state.Size() + 2), expected(state.Size());
    mfem::Vector *buffers[] = {&state, &gx, &gy, &gz, &normal, &radius,
                              &minus_weight, &plus_weight, &actual};
    for (auto *buffer : buffers)
      {
        buffer->UseDevice(true);
      }
    actual = -987654.25;
    FaceContext<Gas, Flux> host{dim, equations, nfp, axisymmetric, host_gas, {}};
    for (int f = 0; f < faces; ++f)
      {
        for (int fp = 0; fp < nfp; ++fp)
          {
            const int point = f * nfp + fp;
            radius.HostReadWrite()[point] = point % 3 == 0 ? 0.0 : 0.17 + 0.001 * point;
            minus_weight.HostReadWrite()[point] = 0.7 + 0.003 * point;
            plus_weight.HostReadWrite()[point] = 1.2 + 0.005 * point;
            for (int d = 0; d < dim; ++d)
              {
                normal.HostReadWrite()[point * dim + d] =
                  (point % (dim + 1) == d ? 0.0 : (d % 2 ? -0.8 : 0.3)) * (1.0 + 0.01 * point);
              }
            if constexpr (std::is_same_v<Flux, ChandrashekarRoeDissipationFlux> ||
                          std::is_same_v<Flux, Theseus::RoeFlux::InviscidFlux> ||
                          std::is_same_v<Flux, Theseus::RanochaFlux::InviscidFlux> ||
                          std::is_same_v<Flux, Theseus::PirozzoliFlux::InviscidFlux>)
              {
                // Roe-based decompositions require a defined normal direction.
                mfem::real_t magnitude_squared = 0.0;
                for (int d = 0; d < dim; ++d)
                  {
                    const auto value = normal.HostRead()[point * dim + d];
                    magnitude_squared += value * value;
                  }
                if (magnitude_squared == 0.0)
                  {
                    normal.HostReadWrite()[point * dim] = 0.3;
                  }
              }
            mfem::real_t minus[5] = {}, plus[5] = {}, numerical[5] = {}, viscous[5] = {};
            for (int side = 0; side < 2; ++side)
              {
                mfem::real_t *q = side == 0 ? minus : plus;
                q[0] = 1.0 + 0.003 * point + 0.04 * side + 0.01 * generation;
                mfem::real_t kinetic = 0.0;
                for (int d = 0; d < dim; ++d)
                  {
                    const mfem::real_t velocity = 0.2 + 0.07 * d + 0.002 * point + 0.03 * side + 0.02 * generation;
                    q[1 + d] = q[0] * velocity;
                    kinetic += 0.5 * q[0] * velocity * velocity;
                  }
                q[dim + 1] = q[0] * 287.05 * (350.0 + 0.1 * point + side + generation) / 0.4 + kinetic;
                for (int eq = 0; eq < equations; ++eq)
                  {
                    const int index = f * face_size + host.iface_idx(side, fp, eq);
                    state.HostReadWrite()[index] = q[eq];
                    gx.HostReadWrite()[index] = (lte && eq == 0) ? 0.0 : 0.13 * (eq + 1) + 0.002 * point + side;
                    gy.HostReadWrite()[index] = (lte && eq == 0) ? 0.0 : -0.09 * (eq + 1) + 0.003 * point - side;
                    gz.HostReadWrite()[index] = (lte && eq == 0) ? 0.0 : 0.05 * (eq + 1) - 0.004 * point + side;
                  }
              }
            host.iflux.ComputeFaceFlux(host.gas, minus, plus, normal.HostRead() + point * dim, numerical);
            for (int side = 0; side < 2; ++side)
              {
                Reference(host.gas, lte, axisymmetric, radius.HostRead()[point],
                          side == 0 ? minus : plus, gx.HostRead() + f * face_size,
                          gy.HostRead() + f * face_size, gz.HostRead() + f * face_size,
                          nfp, host.iface_idx(side, fp, 0), normal.HostRead() + point * dim, viscous);
                for (int eq = 0; eq < equations; ++eq)
                  {
                    numerical[eq] -= 0.5 * viscous[eq];
                  }
              }
            for (int eq = 0; eq < equations; ++eq)
              {
                expected[f * face_size + host.iface_idx(0, fp, eq)] = -minus_weight.HostRead()[point] * numerical[eq];
                expected[f * face_size + host.iface_idx(1, fp, eq)] = plus_weight.HostRead()[point] * numerical[eq];
              }
          }
      }
    auto context = host;
    context.gas = device_gas;
    const auto *u = state.Read();
    const auto *x = gx.Read();
    const auto *y = gy.Read();
    const auto *z = gz.Read();
    const auto *n = normal.Read();
    const auto *r = radius.Read();
    const auto *wm = minus_weight.Read();
    const auto *wp = plus_weight.Read();
    auto *rhs = actual.ReadWrite() + 1;
    mfem::forall(face_parallel ? faces : points, [=] MFEM_HOST_DEVICE (int index)
    {
      if (face_parallel)
        {
          Theseus::DGSEMIntegrator::AssembleViscousElementFaceKernel(
            context, u + index * face_size, n + index * nfp * dim,
            wm + index * nfp, wp + index * nfp,
            x + index * face_size, y + index * face_size, z + index * face_size,
            r + index * nfp, rhs + index * face_size);
        }
      else
        {
          const int f = index / nfp;
          const int fp = index % nfp;
          Theseus::DGSEMIntegrator::AssembleViscousFacePointKernel(
            context, u + f * face_size, n + index * dim, wm[index], wp[index],
            x + f * face_size, y + f * face_size, z + f * face_size,
            r[index], fp, rhs + f * face_size);
        }
    });
    const auto *result = actual.HostRead() + 1;
    const mfem::real_t tolerance = 2e-12 + 128 * std::numeric_limits<mfem::real_t>::epsilon();
    for (int i = 0; i < expected.Size(); ++i)
      {
        if (!std::isfinite(result[i]) || std::abs(result[i] - expected[i]) > tolerance * (1.0 + std::abs(expected[i])))
          {
            std::cerr << "Normal face mismatch dim=" << dim << " nfp=" << nfp
                      << " LTE=" << lte << " axis=" << axisymmetric << " face_parallel=" << face_parallel
                      << " index=" << i << " expected=" << expected[i] << " actual=" << result[i] << '\n';
            return false;
          }
      }
    const auto *storage = actual.HostRead();
    if (storage[0] != -987654.25 || storage[actual.Size() - 1] != -987654.25)
      {
        std::cerr << "Face RHS boundary was overwritten\n";
        return false;
      }
    return true;
  }
  template<typename Gas, typename Flux>
  struct BoundaryContext
  {
    int dim;
    int num_equations;
    bool axisymmetric;
    Gas gas;
    Flux iflux;
    const mfem::real_t *bc_scalar_d;
    const mfem::real_t *bc_vector_d;
  };

  template<typename Gas, typename Flux>
  bool CheckBoundaryFaces(int dim, bool axisymmetric, bool lte,
                          const Gas &host_gas, const Gas &device_gas)
  {
    const int points = 12;
    const int equations = dim + 2;
    mfem::Vector state(points * equations), gx(state.Size()), gy(state.Size()), gz(state.Size());
    mfem::Vector normal(points * dim), radius(points), actual(state.Size()), expected(state.Size());
    mfem::Vector payload(equations);
    mfem::Vector *buffers[] = {&state, &gx, &gy, &gz, &normal, &radius, &actual, &payload};
    for (auto *buffer : buffers)
      {
        buffer->UseDevice(true);
      }
    const mfem::real_t wall_velocity[3] = {0.04, -0.03, 0.02};
    const mfem::real_t wall_heat = 0.17;
    for (int point = 0; point < points; ++point)
      {
        auto *q = state.HostReadWrite() + point * equations;
        q[0] = 1.1 + 0.01 * point;
        mfem::real_t kinetic = 0.0;
        for (int d = 0; d < dim; ++d)
          {
            const mfem::real_t velocity = 0.12 + 0.03 * d;
            q[1 + d] = q[0] * velocity;
            kinetic += 0.5 * q[0] * velocity * velocity;
            normal.HostReadWrite()[point * dim + d] =
              (d % 2 ? -0.8 : 0.3) * (1.0 + 0.03 * point);
          }
        q[dim + 1] = q[0] * 287.05 * 350.0 / 0.4 + kinetic;
        radius.HostReadWrite()[point] = point % 2 ? 0.0 : 0.19;
        for (int equation = 0; equation < equations; ++equation)
          {
            const int index = point * equations + equation;
            gx.HostReadWrite()[index] = lte && equation == 0 ? 0.0 : 0.11 * (equation + 1);
            gy.HostReadWrite()[index] = lte && equation == 0 ? 0.0 : -0.07 * (equation + 1);
            gz.HostReadWrite()[index] = lte && equation == 0 ? 0.0 : 0.09 * (equation + 1);
          }
      }
    for (auto type : {Theseus::BCType::PrescribedState, Theseus::BCType::NoSlipAdiab,
                      Theseus::BCType::NoSlipIso, Theseus::BCType::Axis})
      {
        if (type == Theseus::BCType::Axis && !axisymmetric)
          {
            continue;
          }
        if (type == Theseus::BCType::PrescribedState)
          {
            for (int equation = 0; equation < equations; ++equation)
              {
                payload.HostReadWrite()[equation] = state.HostRead()[equation];
              }
          }
        else
          {
            for (int d = 0; d < dim; ++d)
              {
                payload.HostReadWrite()[d] = wall_velocity[d];
              }
            payload.HostReadWrite()[dim] = type == Theseus::BCType::NoSlipAdiab ? wall_heat : 300.0;
          }
        for (int point = 0; point < points; ++point)
          {
            const auto *q = state.HostRead() + point * equations;
            const auto *n = normal.HostRead() + point * dim;
            mfem::real_t inviscid[5] = {};
            mfem::real_t viscous[5] = {};
            mfem::real_t exterior[5] = {};
            if (type == Theseus::BCType::PrescribedState || type == Theseus::BCType::Axis)
              {
                const mfem::real_t *outside = payload.HostRead();
                if (type == Theseus::BCType::Axis)
                  {
                    Theseus::BC::ReflectAxisState(host_gas, q, exterior);
                    outside = exterior;
                  }
                Flux{}.ComputeFaceFlux(host_gas, q, outside, n, inviscid);
              }
            else
              {
                mfem::real_t unit[3] = {};
                for (int equation = 0; equation < equations; ++equation)
                  {
                    exterior[equation] = q[equation];
                  }
                for (int d = 0; d < dim; ++d)
                  {
                    unit[d] = n[d];
                  }
                Theseus::Kernels::Normalize(dim, unit);
                Theseus::PointStateViewRW rotated(exterior);
                Theseus::Flow::RotateState(host_gas.L, unit, rotated);
                const auto pressure = Theseus::Flow::slipwall_pstar(rotated, host_gas);
                for (int d = 0; d < dim; ++d)
                  {
                    inviscid[1 + d] = pressure * n[d];
                  }
              }
            Reference(host_gas, lte, axisymmetric, radius.HostRead()[point], q,
                      gx.HostRead() + point * equations, gy.HostRead() + point * equations,
                      gz.HostRead() + point * equations, 1, 0, n, viscous);
            if (type == Theseus::BCType::NoSlipAdiab || type == Theseus::BCType::NoSlipIso)
              {
                mfem::real_t energy = viscous[dim + 1];
                if (type == Theseus::BCType::NoSlipAdiab)
                  {
                    mfem::real_t norm_squared = 0.0;
                    for (int d = 0; d < dim; ++d)
                      {
                        norm_squared += n[d] * n[d];
                      }
                    energy = wall_heat * std::sqrt(norm_squared);
                  }
                else
                  {
                    for (int d = 0; d < dim; ++d)
                      {
                        energy -= q[1 + d] / q[0] * viscous[1 + d];
                      }
                  }
                for (int d = 0; d < dim; ++d)
                  {
                    energy += wall_velocity[d] * viscous[1 + d];
                  }
                viscous[dim + 1] = energy;
              }
            for (int equation = 0; equation < equations; ++equation)
              {
                expected[point * equations + equation] = inviscid[equation] - viscous[equation];
              }
          }
        const BoundaryContext<Gas, Flux> context{
          dim, equations, axisymmetric, device_gas, {}, nullptr, payload.Read()};
        Theseus::BCDescriptor bc{};
        bc.type = int(type);
        bc.data_index = 0;
        const auto *u = state.Read();
        const auto *x = gx.Read();
        const auto *y = gy.Read();
        const auto *z = gz.Read();
        const auto *n = normal.Read();
        const auto *r = radius.Read();
        auto *result = actual.Write();
        mfem::forall(points, [=] MFEM_HOST_DEVICE (int point)
        {
          const int offset = point * equations;
          Theseus::BC::ApplyViscousBoundaryCondition(
            context, bc, u + offset, x + offset, y + offset, z + offset,
            n + point * dim, r[point], result + offset);
        });
        const auto *output = actual.HostRead();
        for (int index = 0; index < actual.Size(); ++index)
          {
            if (!std::isfinite(output[index]) ||
                std::abs(output[index] - expected[index]) > 2e-12 * (1.0 + std::abs(expected[index])))
              {
                std::cerr << "Boundary flux mismatch type=" << int(type) << " dim=" << dim
                          << " axis=" << axisymmetric << " LTE=" << lte << " index=" << index
                          << " expected=" << expected[index] << " actual=" << output[index] << '\n';
                return false;
              }
          }
      }
    return true;
  }

  int wall_component_checks = 0;
  mfem::real_t wall_component_max_scaled_difference = 0.0;

  template<typename Gas>
  bool CheckWallKernelComponents(int dim, bool axisymmetric, bool lte,
                                 const Gas &host_gas, const Gas &device_gas)
  {
    const int points = 8;
    const int equations = dim + 2;
    const int stride = equations + 1;
    const mfem::real_t guard = -987654.25;
    mfem::Vector state(points*equations), gx(state.Size()), gy(state.Size()), gz(state.Size());
    mfem::Vector normals(points*dim), actual(2 + points*stride), expected(points*stride);
    for (auto *buffer : {&state, &gx, &gy, &gz, &normals, &actual})
      {
        buffer->UseDevice(true);
      }
    actual = guard;
    for (int point = 0; point < points; ++point)
      {
        auto *q = state.HostReadWrite() + point*equations;
        q[0] = 1.1 + 0.01*point;
        mfem::real_t kinetic = 0.0;
        for (int d = 0; d < dim; ++d)
          {
            const mfem::real_t speed = point % 3 == 0 ? -50.0 : (point % 3 == 1 ? 0.0 : 1500.0);
            const auto velocity = speed + 5.0*d;
            q[1 + d] = q[0]*velocity;
            kinetic += 0.5*q[0]*velocity*velocity;
            normals.HostReadWrite()[point*dim + d] = point == points - 1 ? 0.0
              : (point % 2 ? -1.0 : 1.0)*(d % 2 ? -0.8 : 0.3)*(1.0 + 0.1*point);
          }
        q[dim + 1] = q[0]*287.05*(350.0 + 5*point)/0.4 + kinetic;
        for (int eq = 0; eq < equations; ++eq)
          {
            const int index = point*equations + eq;
            gx.HostReadWrite()[index] = lte && eq == 0 ? 0.0 : 0.11*(eq + 1);
            gy.HostReadWrite()[index] = lte && eq == 0 ? 0.0 : -0.07*(eq + 1);
            gz.HostReadWrite()[index] = lte && eq == 0 ? 0.0 : 0.09*(eq + 1);
          }
        const auto *normal = normals.HostRead() + point*dim;
        const auto radius = point % 2 ? 0.0 : 0.19;
        Reference(host_gas, lte, axisymmetric, radius, q,
                  gx.HostRead() + point*equations, gy.HostRead() + point*equations,
                  gz.HostRead() + point*equations, 1, 0, normal,
                  expected.HostReadWrite() + point*stride);
        mfem::real_t rotated[5] = {};
        mfem::real_t unit[3] = {};
        for (int eq = 0; eq < equations; ++eq) { rotated[eq] = q[eq]; }
        for (int d = 0; d < dim; ++d) { unit[d] = normal[d]; }
        mfem::real_t pressure = 0.0;
        if (point != points - 1)
          {
            Theseus::Kernels::Normalize(dim, unit);
            Theseus::PointStateViewRW view{rotated};
            Theseus::Flow::RotateState(host_gas.L, unit, view);
            pressure = Theseus::Flow::slipwall_pstar(view, host_gas);
          }
        expected.HostReadWrite()[point*stride + equations] = pressure;
      }
    const mfem::Vector saved_state(state);
    const auto *u = state.Read();
    const auto *x = gx.Read();
    const auto *y = gy.Read();
    const auto *z = gz.Read();
    const auto *n = normals.Read();
    auto *out = actual.ReadWrite() + 1;
    mfem::forall(points, [=] MFEM_HOST_DEVICE (int point)
    {
      const int offset = point*equations;
      const auto radius = point % 2 ? 0.0 : 0.19;
      Theseus::NavierStokesFlux::ComputeViscousNormalFluxKernel(device_gas,
        u + offset, x + offset, y + offset, z + offset, n + point*dim,
        out + point*stride, axisymmetric, radius);
      out[point*stride + equations] = Theseus::Flow::slipwall_pstar_normal(
        Theseus::PointStateView{u + offset}, device_gas, n + point*dim);
    });
    const auto *output = actual.HostRead();
    const mfem::real_t tolerance = 2e-12 + 128*std::numeric_limits<mfem::real_t>::epsilon();
    for (int index = 0; index < expected.Size(); ++index)
      {
        ++wall_component_checks;
        wall_component_max_scaled_difference = std::max(wall_component_max_scaled_difference,
          std::abs(output[1 + index] - expected[index])/(1.0 + std::abs(expected[index])));
        if (!std::isfinite(output[1 + index]) || std::abs(output[1 + index] - expected[index])
              > tolerance*(1.0 + std::abs(expected[index])))
          {
            std::cerr << "Wall component mismatch dim=" << dim << " LTE=" << lte
                      << " axis=" << axisymmetric << " index=" << index
                      << " expected=" << expected[index] << " actual=" << output[1 + index] << '\n';
            return false;
          }
      }
    if (output[0] != guard || output[actual.Size() - 1] != guard)
      {
        std::cerr << "Normal wall helper overwrote output guards\n";
        return false;
      }
    const auto *input = state.HostRead();
    for (int index = 0; index < state.Size(); ++index)
      {
        if (input[index] != saved_state[index])
          {
            std::cerr << "Normal wall helper changed its conservative input\n";
            return false;
          }
      }
    return true;
  }

  template<typename Gas, typename Flux>
  bool CheckFluxVariant(const char *name, int dim, int nfp, bool axisymmetric,
                        bool lte, const Gas &host_gas, const Gas &device_gas)
  {
    if (!CheckBoundaryFaces<Gas, Flux>(dim, axisymmetric, lte, host_gas, device_gas) ||
        !CheckFaces<Gas, Flux>(dim, nfp, axisymmetric, lte, host_gas, device_gas, false) ||
        !CheckFaces<Gas, Flux>(dim, nfp, axisymmetric, lte, host_gas, device_gas, true))
      {
        std::cerr << "Flux configuration failed: " << name << " LTE=" << lte << '\n';
        return false;
      }
    return true;
  }

  template<typename Gas, typename... Fluxes>
  bool CheckFluxVariants(int dim, int nfp, bool axisymmetric, bool lte,
                         const Gas &host_gas, const Gas &device_gas)
  {
    return (CheckFluxVariant<Gas, Fluxes>(typeid(Fluxes).name(), dim, nfp,
                                        axisymmetric, lte, host_gas, device_gas) && ...);
  }

}

int main(int argc, char **argv)
{
  mfem::Device device(argc > 1 ? argv[1] : "cpu");
  // Analytic LTE fixture with variable transport and exact linear caloric inversion.
  // Owned MFEM buffers exercise the real LTE device-table pointer path.
  struct TableOwner
  {
    std::unique_ptr<Theseus::LTETable::Data> lteTableData =
      std::make_unique<Theseus::LTETable::Data>();
  } owner;
  auto &data = *owner.lteTableData;
  Theseus::LTETable::LTETables tables(3, 3);
  data.rho_grid.SetSize(3);
  data.T_grid.SetSize(3);
  data.e_grid.SetSize(3);
  data.lte_table.SetSize(Theseus::LTETable::Layout{}.num_properties * 9);
  data.inv_table.SetSize(9);
  for (int i = 0; i < 3; ++i)
    {
      data.rho_grid[i] = 0.5 + i;
      data.T_grid[i] = 200.0 + 400.0 * i;
      data.e_grid[i] = 287.05 * data.T_grid[i] / 0.4;
    }
  for (int j = 0; j < 3; ++j)
    {
      for (int i = 0; i < 3; ++i)
        {
          const auto rho = data.rho_grid[i];
          const auto temperature = data.T_grid[j];
          const mfem::real_t properties[] = {
            rho * 287.05 * temperature, 287.05 * temperature / 0.4,
            287.05 / 0.4, 1.4 * 287.05 / 0.4, 287.05, 1.4,
            std::sqrt(1.4 * 287.05 * temperature),
            1e-5 * (1.0 + temperature / 300.0 + rho / 10.0),
            0.02 * (1.0 + temperature / 300.0 + rho / 10.0)};
          for (int q = 0; q < 9; ++q)
            {
              data.lte_table[tables.L.property_index(q, i, j)] = properties[q];
            }
          data.inv_table[j * 3 + i] = temperature;
        }
    }
  tables.tables = {data.lte_table.HostRead(), data.inv_table.HostRead(),
                   data.rho_grid.HostRead(), data.T_grid.HostRead(), data.e_grid.HostRead()};

  for (int dim : {1, 2, 3})
    {
      for (int order : {1, 2, 3})
        {
          const int nfp = dim == 1 ? 1 : (dim == 2 ? order + 1 : (order + 1) * (order + 1));
          Theseus::PhysicsConstants physics(1.4, 0.72, 287.05, 1.8e-5);
          physics.mu_bulk = 0.41;
          Theseus::StateLayout layout(dim, 1);
          Theseus::IdealGasModel cpg(physics, layout);
          Theseus::LTEGas lte(physics, layout, tables);
          const auto device_lte = lte.to_device(owner);
          for (bool axisymmetric : {false, true})
            {
              if (axisymmetric && dim != 2)
                {
                  continue;
                }
              if (order == 1 &&
                  (!CheckWallKernelComponents(dim, axisymmetric, false, cpg, cpg) ||
                   !CheckWallKernelComponents(dim, axisymmetric, true, lte, device_lte)))
                {
                  return 1;
                }
              const bool cpg_passed = CheckFluxVariants<Theseus::IdealGasModel,
                Theseus::LaxFriedrichsFlux::InviscidFlux,
                Theseus::HLLFlux::InviscidFlux,
                Theseus::RoeFlux::InviscidFlux,
                Theseus::ChandrashekarFlux::InviscidFlux,
                ChandrashekarRoeDissipationFlux,
                Theseus::RanochaFlux::InviscidFlux,
                Theseus::PirozzoliFlux::InviscidFlux>(
                  dim, nfp, axisymmetric, false, cpg, cpg);
              const bool lte_passed = CheckFluxVariants<Theseus::LTEGas,
                Theseus::LaxFriedrichsFlux::InviscidFlux,
                Theseus::HLLFlux::InviscidFlux,
                Theseus::PirozzoliFlux::InviscidFlux>(
                  dim, nfp, axisymmetric, true, lte, device_lte);
              if (!cpg_passed || !lte_passed)
                {
                  return 1;
                }
            }
        }
    }
  // Exercise changing inputs and point counts through the original assembly API.
  Theseus::PhysicsConstants physics(1.4, 0.72, 287.05, 1.8e-5);
  Theseus::StateLayout layout(3, 1);
  Theseus::LTEGas lte(physics, layout, tables);
  const auto device_lte = lte.to_device(owner);
  int generation = 0;
  for (int nfp : {4, 4, 9, 1, 16, 4})
    {
      for (bool face_parallel : {false, true})
        {
          if (!CheckFaces(3, nfp, false, true, lte, device_lte, face_parallel,
                          ++generation))
            {
              return 1;
            }
        }
    }
  std::cout << wall_component_checks << " wall component reference checks; max scaled difference="
            << wall_component_max_scaled_difference << '\n';
  std::cout << "Viscous face assembly matches independent stress/heat-flux formulas.\n";
  return 0;
}
