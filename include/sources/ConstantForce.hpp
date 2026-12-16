// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "SourceRegistry.hpp"
#include <array>
#include <cmath>

namespace Theseus::Sources
{
  /// Uniform force per physical volume, with local mechanical work F dot u.
  struct ConstantForceModel : AnalyticModel
  {
    std::array<mfem::real_t, MAXDIM> force{};

    ConstantForceModel(const nlohmann::json &configuration, const BuildContext &context)
    {
      const auto &values = configuration.at("force");
      if (context.dimension < 1 || context.dimension > MAXDIM ||
          !values.is_array() || int(values.size()) != context.dimension)
        {
          throw std::invalid_argument("constant-force requires one force per spatial dimension");
        }
      for (int direction = 0; direction < context.dimension; ++direction)
        {
          force[direction] = values.at(direction).get<mfem::real_t>();
          if (!std::isfinite(force[direction]))
            {
              throw std::invalid_argument("constant-force values must be finite");
            }
        }
    }

    struct Evaluator
    {
      // Plain fixed-size payload; no host object is captured by source kernels.
      mfem::real_t force[MAXDIM];
      MFEM_HOST_DEVICE void operator()(const Point &point, const SourceAccumulator &source) const
      {
        const auto &layout = point.mesh.layout;
        const auto density = point.State(layout.eq_mass);
        mfem::real_t work = 0.;
        for (int direction = 0; direction < point.mesh.dimension; ++direction)
          {
            source.Add(layout.eq_mom0 + direction, force[direction]);
            work += force[direction] * point.State(layout.eq_mom0 + direction) / density;
          }
        source.Add(layout.eq_energy, work);
      }
    };

    Evaluator MakeEvaluator(const Stage &) const
    {
      Evaluator evaluator{};
      for (int direction = 0; direction < MAXDIM; ++direction)
        {
          evaluator.force[direction] = force[direction];
        }
      return evaluator;
    }
  };

  inline void RegisterConstantForce(Registry &registry)
  {
    registry.Register("constant-force", [](const nlohmann::json &configuration, const BuildContext &context)
    {
      return std::make_unique<PointSource<ConstantForceModel>>(ConstantForceModel(configuration, context));
    });
  }
}
