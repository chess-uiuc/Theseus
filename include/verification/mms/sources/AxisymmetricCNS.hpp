// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "SourceRegistry.hpp"
#include "verification/mms/AxisymmetricCNSMMS.hpp"

namespace Theseus::Sources
{
  struct AxisymmetricMMSModel : AnalyticModel
  {
    mfem::real_t viscosity, conductivity;
    Requirements Needs() const { return {true}; }
    struct Evaluator
    {
      mfem::real_t viscosity, conductivity;
      MFEM_HOST_DEVICE void operator()(const Point &point, const SourceAccumulator &source) const
      {
        mfem::real_t state[4], forcing[4];
        AxisymmetricCNSMMS(point.Coordinate(0),point.Coordinate(1),viscosity,conductivity,state,forcing);
        for (int equation=0; equation<4; ++equation)
          {
            source.Add(equation,forcing[equation]);
          }
      }
    };
    Evaluator MakeEvaluator(const Stage &) const { return {viscosity,conductivity}; }
  };

  inline void RegisterAxisymmetricMMS(Registry &registry)
  {
    for (bool viscous : {false,true})
      {
        registry.Register(viscous ? "axisymmetric-cns-mms" : "axisymmetric-euler-mms",
          [viscous](const nlohmann::json &, const BuildContext &context)
          {
#ifdef SUTHERLAND
            if (viscous) { throw std::invalid_argument("Axisymmetric MMS requires constant transport"); }
#endif
            const auto &runtime=context.runtime;
            const auto flow=runtime.value("flow_model",std::string("euler"));
            const bool cns=flow=="cns" || flow=="navier-stokes";
            const auto mu=viscous ? runtime.value("mu",.01) : 0.;
            const auto Pr=runtime.value("Pr",.72);
            if (!context.axisymmetric || context.dimension!=2 || context.equations!=4 ||
                runtime.value("gas_model",std::string("cpg"))!="cpg" ||
                runtime.value("gamma",1.4)!=1.4 || runtime.value("R_gas",1.)!=1. ||
                (viscous ? !cns : flow!="euler") || !std::isfinite(mu) || mu<0 ||
                !std::isfinite(Pr) || Pr<=0)
              {
                throw std::invalid_argument("Axisymmetric MMS requires 2D no-swirl CPG, gamma1.4/R1, matching Euler/CNS and constant transport");
              }
            return std::make_unique<PointSource<AxisymmetricMMSModel>>(
              AxisymmetricMMSModel{{},mu,mu*3.5/Pr});
          });
      }
  }
}
