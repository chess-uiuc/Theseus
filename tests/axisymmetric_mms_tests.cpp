// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "unit_test.hpp"
#include "verification/mms/sources/AxisymmetricCNS.hpp"
#include <cmath>
using namespace Theseus::Sources;

TEST(IndependentAxisGoldenForcing)
{
  double state[4],forcing[4];
  AxisymmetricCNSMMS(.17,0.,.01,.01*3.5/.72,state,forcing);
  const double expected_state[4]={1.0481753674101715,.3447503502842174,0.,1.9519477156993195};
  const double expected_force[4]={-.3987769353082225,-.07419591999827292,0.,-.4336089081179584};
  for (int q=0;q<4;++q)
    {
      EXPECT_CLOSE(state[q],expected_state[q],2.e-14);
      EXPECT_CLOSE(forcing[q],expected_force[q],2.e-14);
    }
  return 0;
}

TEST(ParityAndFiniteAxisLimits)
{
  double positive[4],fp[4],negative[4],fn[4],axis[4],fa[4],near[4],fnear[4];
  AxisymmetricCNSMMS(.37,.31,.01,.01*3.5/.72,positive,fp);
  AxisymmetricCNSMMS(.37,-.31,.01,.01*3.5/.72,negative,fn);
  AxisymmetricCNSMMS(.37,0.,.01,.01*3.5/.72,axis,fa);
  AxisymmetricCNSMMS(.37,1.e-16,.01,.01*3.5/.72,near,fnear);
  for (int q=0;q<4;++q)
    {
      const double parity=q==2 ? -1. : 1.;
      EXPECT_CLOSE(positive[q],parity*negative[q],1.e-14);
      EXPECT_CLOSE(fp[q],parity*fn[q],1.e-14);
      EXPECT_TRUE(std::isfinite(fnear[q]));
      EXPECT_CLOSE(fnear[q],fa[q],2.e-14);
    }
  EXPECT_CLOSE(axis[2],0.,0.);
  EXPECT_CLOSE(fa[2],0.,0.);
  return 0;
}

TEST(ViscousContributionAndSourceGeometryGuards)
{
  double state[4],euler[4],cns[4];
  AxisymmetricCNSMMS(.17,.23,0.,0.,state,euler);
  AxisymmetricCNSMMS(.17,.23,.01,.01*3.5/.72,state,cns);
  EXPECT_CLOSE(euler[0],cns[0],0.);
  EXPECT_TRUE(std::abs(euler[1]-cns[1])>1.e-8);
  EXPECT_TRUE(std::abs(euler[2]-cns[2])>1.e-8);
  EXPECT_TRUE(std::abs(euler[3]-cns[3])>1.e-8);
  Registry registry;RegisterAxisymmetricMMS(registry);
  nlohmann::json runtime={{"gas_model","cpg"},{"flow_model","euler"},{"gamma",1.4},{"R_gas",1.}};
  BuildContext context{2,4,true,runtime};
  const nlohmann::json configuration={{"type","axisymmetric-euler-mms"}};
  auto source=registry.Create(configuration,context);
  EXPECT_TRUE(source->Needs().coordinates);
  context.axisymmetric=false;
  bool rejected=false;
  try { registry.Create(configuration,context); } catch (const std::invalid_argument &) { rejected=true; }
  EXPECT_TRUE(rejected);
  context.axisymmetric=true;runtime["R_gas"]=287.05;rejected=false;
  try { registry.Create(configuration,context); } catch (const std::invalid_argument &) { rejected=true; }
  EXPECT_TRUE(rejected);
  return 0;
}
