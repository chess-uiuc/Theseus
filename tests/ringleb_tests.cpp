// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "unit_test.hpp"
#include "RinglebInitialCondition.hpp"
#include "BoundaryStateConfig.hpp"
#include "BoundaryStatePacking.hpp"
#include <filesystem>
#include <fstream>
using namespace Theseus;

TEST(RinglebIndependentGoldenState)
{
  // Decimal65-digit bracketed solve, independent half-angle velocity evaluation.
  const auto state = RinglebState(.75, 1.25);
  const double expected[4] = {.81033990796439034751, .45692126997282097917,
                              .23688520924695278926, 1.49373405733525050818};
  for (int q = 0; q < 4; ++q) { EXPECT_CLOSE(state[q], expected[q], 4.e-15); }
  const double kinetic = .5 * (state[1]*state[1]+state[2]*state[2])/state[0];
  const double pressure = .4 * (state[3]-kinetic);
  EXPECT_CLOSE(pressure/std::pow(state[0],1.4), 1./1.4, 3.e-15);
  EXPECT_CLOSE((state[3]+pressure)/state[0], 2.5, 3.e-15);
  bool rejected = false;
  try { RinglebState(0., 0.); } catch (const std::invalid_argument &) { rejected = true; }
  EXPECT_TRUE(rejected);
  return 0;
}

TEST(PointBoundaryStatesAreConvertedAndPackedOnHost)
{
  const auto path = std::filesystem::temp_directory_path()/"theseus-ringleb-point-states.dat";
  { std::ofstream file(path); file << "2 2\n.75 1.1 1 2 3 4\n.9 1.4 2 1 0 -1\n"; }
  auto model = std::make_shared<IdealGasModel>(PhysicsConstants(1.4,.72,1.,.01), StateLayout(2,1));
  GasModelInterfaceT<IdealGasModel> gas(model);
  const auto payload = ParseBoundaryState({{"type","point-exterior-state"},{"file",path.string()}}, gas);
  EXPECT_EQ(int(payload.kind), int(BCDataKind::PointPhysical));
  mfem::Array<BCDescriptor> descriptors(1);
  descriptors[0] = {int(BCType::PrescribedState),int(payload.kind),0,0,1,0};
  mfem::Array<int> markers(2); markers[0]=0;markers[1]=0;
  mfem::Vector coordinates(4);coordinates[0]=.75;coordinates[1]=1.1;coordinates[2]=.9;coordinates[3]=1.4;
  mfem::Array<BCDescriptor> points;mfem::Vector output;
  PackBoundaryPointStates(descriptors,payload.values,{"exact"},markers,1,coordinates,gas,points,output);
  EXPECT_EQ(points.Size(),2);
  for (int i=0;i<2;++i) { EXPECT_EQ(points[i].data_kind,int(BCDataKind::VectorConstant)); }
  const auto *first = output.HostRead()+points[0].data_index;
  EXPECT_CLOSE(first[0],.5,1.e-14);EXPECT_CLOSE(first[1],1.5,1.e-14);
  EXPECT_CLOSE(first[2],2.,1.e-14);EXPECT_CLOSE(first[3],8.75,1.e-14);
  const auto *second = output.HostRead()+points[1].data_index;
  EXPECT_CLOSE(second[0],2.,1.e-14);EXPECT_CLOSE(second[2],-2.,1.e-14);
  std::filesystem::remove(path);
  return 0;
}

TEST(PointBoundaryMissingAmbiguousAndInvalidDataRejected)
{
  const mfem::real_t data[] = {2,4,2,1.e-12, .5,1, 1,0,0,2.5, .5,1, 1,0,0,2.5};
  const mfem::real_t absent[] = {.6,1};
  const mfem::real_t duplicate[] = {.5,1};
  bool rejected=false;
  try { ResolvePointBoundaryState(data,absent,2,4); } catch (const std::invalid_argument &) { rejected=true; }
  EXPECT_TRUE(rejected);rejected=false;
  try { ResolvePointBoundaryState(data,duplicate,2,4); } catch (const std::invalid_argument &) { rejected=true; }
  EXPECT_TRUE(rejected);
  return 0;
}

TEST(PointBoundaryRejectsInvalidThermodynamicsAndTimeDependence)
{
  const auto path = std::filesystem::temp_directory_path()/"theseus-ringleb-invalid-point.dat";
  { std::ofstream file(path); file << "1 2\n.75 1.25 -1 1 0 0\n"; }
  auto model = std::make_shared<IdealGasModel>(PhysicsConstants(1.4,.72,1.,.01),StateLayout(2,1));
  GasModelInterfaceT<IdealGasModel> gas(model);
  bool rejected=false;
  try { ParseBoundaryState({{"type","point-exterior-state"},{"file",path.string()}},gas); }
  catch (const std::exception &) { rejected=true; }
  EXPECT_TRUE(rejected);
  rejected=false;
  try { ParseBoundaryState({{"type","point-exterior-state"},{"file",path.string()},{"time_dependent",true}},gas); }
  catch (const std::exception &) { rejected=true; }
  EXPECT_TRUE(rejected);
  std::filesystem::remove(path);
  return 0;
}
