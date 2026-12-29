// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "EulerOperator.hpp"
#include "NSOperator.hpp"
#include "RoeFlux.hpp"
#include "sources/ElectromagneticPower.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>

namespace
{
struct Physics
{
  using GasModel = Theseus::IdealGasModel;
  using InviscidFlux = Theseus::RoeFlux::InviscidFlux;
};
constexpr int nx = 16;
constexpr int ny = 12;
constexpr int degree = 5;
constexpr int components = 4;
constexpr double timestep = 0x1p-21;

// No floating-point arithmetic or reductions are used to assemble the global
// comparison payload. Each original element contributes its own stored bits.
void Save(const std::string &path, mfem::ParFiniteElementSpace &space,
          const std::vector<int> &element_ids, const mfem::Vector &state)
{
  int rank, ranks;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &ranks);
  std::vector<mfem::real_t> local;
  mfem::Array<int> dofs;
  const auto *values = state.HostRead();
  for (int e = 0; e < space.GetNE(); ++e)
    {
      space.GetElementVDofs(e, dofs);
      for (int index : dofs)
        {
          MFEM_VERIFY(index >= 0 && std::isfinite(values[index]), "Invalid comparison DOF");
          local.push_back(values[index]);
        }
    }
  const int local_elements = element_ids.size();
  std::vector<int> counts(ranks), offsets(ranks), value_counts(ranks), value_offsets(ranks);
  MPI_Allgather(&local_elements, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
  const int values_per_element = components * (degree + 1) * (degree + 1);
  int total = 0;
  for (int r = 0; r < ranks; ++r)
    {
      offsets[r] = total;
      value_offsets[r] = total * values_per_element;
      value_counts[r] = counts[r] * values_per_element;
      total += counts[r];
    }
  MFEM_VERIFY(total == nx * ny, "Missing global elements");
  std::vector<int> ids(total);
  std::vector<mfem::real_t> gathered(total * values_per_element);
  MPI_Gatherv(element_ids.data(), local_elements, MPI_INT, ids.data(), counts.data(),
              offsets.data(), MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Gatherv(local.data(), local.size(), mfem::MPITypeMap<mfem::real_t>::mpi_type,
              gathered.data(), value_counts.data(), value_offsets.data(),
              mfem::MPITypeMap<mfem::real_t>::mpi_type, 0, MPI_COMM_WORLD);
  if (rank == 0)
    {
      std::vector<mfem::real_t> canonical(gathered.size());
      std::vector<bool> seen(total, false);
      for (int e = 0; e < total; ++e)
        {
          MFEM_VERIFY(ids[e] >= 0 && ids[e] < total && !seen[ids[e]], "Duplicate element identity");
          seen[ids[e]] = true;
          std::copy_n(gathered.data() + e * values_per_element, values_per_element,
                      canonical.data() + ids[e] * values_per_element);
        }
      std::ofstream output(path, std::ios::binary);
      output.write(reinterpret_cast<const char *>(canonical.data()),
                   canonical.size() * sizeof(mfem::real_t));
      MFEM_VERIFY(output.good(), "Could not write comparison payload: " << path);
    }
}
}

int main(int argc, char **argv)
{
  mfem::Mpi::Init(argc, argv);
  MFEM_VERIFY(argc == 6 || argc == 7, "Usage: probe backend x|y euler|cns moving|rest|wave output-prefix [power-force]");
  const bool prescribed_power = argc == 7;
  MFEM_VERIFY(!prescribed_power || std::string(argv[6]) == "power-force", "Unknown source mode");
  const std::string backend = argv[1], layout = argv[2], physics = argv[3], state_name = argv[4];
  mfem::Device device(backend.c_str());
  MFEM_VERIFY(backend != "cuda" || mfem::Device::Allows(mfem::Backend::CUDA), "CUDA unavailable");
  int rank, ranks;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &ranks);
  MFEM_VERIFY((ranks == 1 || ranks == 2 || ranks == 4) && (layout == "x" || layout == "y"),
              "Unsupported partition");
  MFEM_VERIFY(physics == "euler" || physics == "cns", "Unsupported physics");
  MFEM_VERIFY(state_name == "moving" || state_name == "rest" || state_name == "wave", "Unsupported state");
  auto serial = mfem::Mesh::MakeCartesian2D(nx, ny, mfem::Element::QUADRILATERAL, true, 1., 1., false);
  const double pi = std::acos(-1.);
  for (int v = 0; v < serial.GetNV(); ++v)
    {
      auto *point = serial.GetVertex(v);
      point[0] += .24 * std::sin(2. * pi * point[0]) / (2. * pi);
      point[1] += .19 * std::sin(2. * pi * point[1]) / (2. * pi);
    }
  std::vector<mfem::Vector> shifts(2, mfem::Vector(2));
  shifts[0] = 0.;
  shifts[1] = 0.;
  shifts[0](0) = 1.;
  shifts[1](1) = 1.;
  auto mesh = mfem::Mesh::MakePeriodic(serial, serial.CreatePeriodicVertexMapping(shifts));
  mesh.RemoveInternalBoundaries();
  MFEM_VERIFY(mesh.GetNBE() == 0, "Physical boundaries in periodic fixture");
  std::vector<int> partition(mesh.GetNE()), local_ids;
  std::vector<std::array<double, 2>> centers(mesh.GetNE());
  mfem::Vector center(2);
  for (int e = 0; e < mesh.GetNE(); ++e)
    {
      mesh.GetElementCenter(e, center);
      centers[e] = { center(0), center(1) };
      const int stripe = layout == "x" ? e % nx : e / nx;
      partition[e] = stripe * ranks / (layout == "x" ? nx : ny);
      if (partition[e] == rank)
        {
          local_ids.push_back(e);
        }
    }
  auto pmesh = std::make_shared<mfem::ParMesh>(MPI_COMM_WORLD, mesh, partition.data());
  MFEM_VERIFY(pmesh->GetNE() == int(local_ids.size()), "Incorrect local element count");
  // Verify MFEM's local ordering against physical cell identities before RHS
  // traversal, avoiding changes to transformation scratch during an evaluation.
  for (int e = 0; e < pmesh->GetNE(); ++e)
    {
      pmesh->GetElementCenter(e, center);
      MFEM_VERIFY(center(0) == centers[local_ids[e]][0] && center(1) == centers[local_ids[e]][1],
                  "Local element identity does not match original physical cell");
    }
  mfem::DG_FECollection collection(degree, 2, mfem::BasisType::GaussLobatto);
  auto space = std::make_shared<mfem::ParFiniteElementSpace>(pmesh.get(), &collection, components,
                                                            mfem::Ordering::byNODES);
  space->ExchangeFaceNbrData();
  auto gas = std::make_shared<Theseus::IdealGasModel>(
      Theseus::PhysicsConstants(1.4, .72, 1., .02, .02), Theseus::StateLayout(2, space->GetNDofs()));
  std::vector<std::shared_ptr<mfem::ParGridFunction>> gradients;
  for (int d = 0; d < 2; ++d)
    {
      gradients.push_back(std::make_shared<mfem::ParGridFunction>(space.get()));
    }
  std::unique_ptr<Theseus::RHSOperator<Physics>> op;
  if (physics == "euler")
    {
      op = std::make_unique<Theseus::EulerOperator<Physics>>(
          space, nullptr, pmesh, nullptr, nullptr, nullptr, gas, "CPG1", "Roe", 0.);
    }
  else
    {
      op = std::make_unique<Theseus::NSOperator<Physics>>(
          space, nullptr, pmesh, nullptr, nullptr, gradients, nullptr, gas, "CPG1", "Roe", 0.);
    }
  Theseus::Sources::ElectromagneticPowerSource *power_source = nullptr;
  if (prescribed_power)
    {
      auto sources = std::make_unique<Theseus::Sources::System>();
      auto owned = std::make_unique<Theseus::Sources::ElectromagneticPowerSource>();
      power_source = owned.get();
      sources->Add(std::move(owned));
      op->SetSources(std::move(sources));
    }
  op->Finalize();
  mfem::ParGridFunction state(space.get());
  mfem::VectorFunctionCoefficient initial(components,
      [state_name, pi](const mfem::Vector &x, mfem::Vector &value)
      {
        const double rho = state_name == "wave" ? 2. + .2 * std::sin(2. * pi * x(0)) * std::cos(2. * pi * x(1)) : 2.;
        const double vx = state_name == "rest" ? 0. : .7;
        const double vy = state_name == "rest" ? 0. : .3;
        value(0) = rho;
        value(1) = rho * vx;
        value(2) = rho * vy;
        value(3) = 2.5 + .5 * rho * (vx * vx + vy * vy);
      });
  state.ProjectCoefficient(initial);
  mfem::Vector u, rhs(space->GetTrueVSize());
  state.GetTrueDofs(u);
  const std::string prefix = argv[5];
  Save(prefix + ".initial", *space, local_ids, u);
  op->SetStepSize(timestep);
  if (prescribed_power)
    {
      const int nodes = (degree + 1) * (degree + 1);
      mfem::Vector rates(pmesh->GetNE() * 3 * nodes);
      rates = 0.0;
      power_source->Update(rates);
      op->Mult(u, rhs);
      Save(prefix + ".unforced-rhs", *space, local_ids, rhs);
      // Binary fractions use only original element/node identity. No MPI
      // reduction, coordinate interpolation or EM solve can perturb input bits.
      for (int e = 0; e < pmesh->GetNE(); ++e)
        {
          for (int node = 0; node < nodes; ++node)
            {
              rates[(e * 3 + 0) * nodes + node] = 8. + std::ldexp(double(local_ids[e]), -8)
                                                   + std::ldexp(double(node), -10);
              rates[(e * 3 + 1) * nodes + node] = .5 + std::ldexp(double(local_ids[e]), -12);
              rates[(e * 3 + 2) * nodes + node] = -.25 + std::ldexp(double(node), -12);
            }
        }
      power_source->Update(rates);
    }
  op->Mult(u, rhs);
  Save(prefix + ".rhs", *space, local_ids, rhs);
  double time = 0., dt = timestep;
  if (prescribed_power)
    {
      mfem::RK4Solver solver;
      solver.Init(*op);
      for (int step = 1; step <= 4; ++step)
        {
          solver.Step(u, time, dt);
          MFEM_VERIFY(time == step * timestep && dt == timestep, "Unexpected step size");
          Save(prefix + ".step" + std::to_string(step), *space, local_ids, u);
        }
    }
  else
    {
      mfem::ForwardEulerSolver solver;
      solver.Init(*op);
      solver.Step(u, time, dt);
      MFEM_VERIFY(time == timestep && dt == timestep, "Unexpected step size");
    }
  Save(prefix + ".final", *space, local_ids, u);
  if (rank == 0)
    {
      std::cout << physics << ' ' << state_name << ' ' << layout << " ranks=" << ranks
                << " P5 dt=" << timestep
                << (prescribed_power ? " four RK4 steps with prescribed power/force\n" : " one Forward Euler step\n");
    }
  return 0;
}
