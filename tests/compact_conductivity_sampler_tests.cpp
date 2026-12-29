// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "GasModel.hpp"
#include "coupling/CompactConductivitySampler.hpp"
#include "helmholtz_fixture.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>

using namespace Theseus;
namespace
{
void Check(bool valid, const char *message)
{
  int local = valid, all = 0;
  MPI_Allreduce(&local, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  if (!all)
  {
    throw std::runtime_error(message);
  }
}
template <class Action> void Reject(Action action)
{
  bool rejected = false;
  try
  {
    action();
  }
  catch (const std::exception &)
  {
    rejected = true;
  }
  Check(rejected, "Invalid compact conductivity sampling was accepted");
}
LTETable::LTETables Legacy(LTETable::Data &data, bool squared_sigma = false)
{
  LTETable::LTETables table{3, 3};
  LTETable::uniform_grid(3, 1, 3, data.rho_grid);
  LTETable::uniform_grid(3, 100, 300, data.T_grid);
  LTETable::uniform_grid(3, 700, 1100, data.e_grid);
  data.lte_table.SetSize(table.L.num_properties * 9);
  data.lte_table = 0.0;
  data.inv_table.SetSize(9);
  for (int j = 0; j < 3; ++j)
    for (int i = 0; i < 3; ++i)
    {
      const double rho = data.rho_grid[i], t = data.T_grid[j];
      data.lte_table[table.L.property_index(table.L.e_idx, i, j)] = 500 + 2 * t;
      data.lte_table[table.L.property_index(table.L.cv_idx, i, j)] = 2;
      data.lte_table[table.L.property_index(table.L.sigma_idx, i, j)] =
          squared_sigma ? t * t : 1 + 2 * rho + .03 * t + .01 * rho * t;
      data.inv_table[j * 3 + i] = t;
    }
  table.tables = {data.lte_table.HostRead(), data.inv_table.HostRead(), data.rho_grid.HostRead(),
                  data.T_grid.HostRead(), data.e_grid.HostRead()};
  return table;
}
template <class Gas> Gas DeviceView(Gas gas, LTETable::Data &data)
{
  gas.T.tables = {data.lte_table.Read(), data.inv_table.Read(), data.rho_grid.Read(),
                  data.T_grid.Read(), data.e_grid.Read()};
  return gas;
}
template <class Gas>
void Compare(Gas gas, LTETable::Data &data, bool helmholtz, int order, int ordering, int rank,
             int ranks, std::ofstream &csv)
{
  auto serial = mfem::Mesh::MakeCartesian2D(6, 2, mfem::Element::QUADRILATERAL, true, 1, .1);
  for (int v = 0; v < serial.GetNV(); ++v)
  {
    serial.GetVertex(v)[1] += .1;
  }
  mfem::Array<int> partition(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); ++e)
  {
    mfem::Vector x(2);
    serial.GetElementCenter(e, x);
    const int tag = x[0] < 1. / 3 ? 3 : x[0] < 2. / 3 ? 1 : 2;
    serial.GetElement(e)->SetAttribute(tag);
    partition[e] = ranks == 1   ? 0
                   : ranks == 3 ? (tag == 3   ? 0
                                   : tag == 1 ? 1
                                              : 2)
                                : int(x[0] >= .5);
  }
  serial.SetAttributes();
  serial.SetCurvature(3);
  mfem::VectorFunctionCoefficient curve(2,
                                        [](const mfem::Vector &x, mfem::Vector &y)
                                        {
                                          y[0] = x[0];
                                          y[1] = x[1] * (1 + .08 * x[0] * x[0] * x[0]);
                                        });
  serial.Transform(curve);
  mfem::ParMesh root(MPI_COMM_WORLD, serial, partition.GetData());
  mfem::Array<int> f({1, 2}), e({1, 3});
  auto fluid = mfem::ParSubMesh::CreateFromDomain(root, f);
  auto em = mfem::ParSubMesh::CreateFromDomain(root, e);
  flux::SharedMeshSourceProjection maps(em, fluid, {order, 16});
  const auto plan = maps.CompactLayout();
  mfem::DG_FECollection collection(order, 2, mfem::BasisType::GaussLobatto);
  mfem::ParFiniteElementSpace space(&fluid, &collection, 4, ordering);
  mfem::ParGridFunction state(&space);
  Coupling::CompactConductivitySampler sampler(space, plan);
  // Standalone diagnostic plan: never submitted to the real Flux material map.
  auto interior_plan = plan;
  interior_plan.id = std::numeric_limits<std::uint64_t>::max();
  for (auto &point : interior_plan.conductivity_points)
  {
    point.fluid_reference.Set2(.37, .61);
  }
  Coupling::CompactConductivitySampler interior_sampler(space, interior_plan);
  auto invalid_plan = plan;
  invalid_plan.id = 0;
  Reject([&] { Coupling::CompactConductivitySampler invalid(space, invalid_plan); });
  invalid_plan = plan;
  if (!invalid_plan.conductivity_points.empty())
  {
    invalid_plan.conductivity_points.front().fluid_element = space.GetNE();
  }
  Reject([&] { Coupling::CompactConductivitySampler invalid(space, invalid_plan); });
  flux::CompactConductivityBuffer output;
  for (int update = 0; update < 2; ++update)
  {
    mfem::VectorFunctionCoefficient field(
        4,
        [=](const mfem::Vector &x, mfem::Vector &u)
        {
          const double rho = helmholtz ? .9 + .2 * x[0] : 1.5 + .3 * x[0];
          const double t = helmholtz ? 3 + .2 * x[0] + .1 * x[1] + .1 * update
                                     : 160 + 30 * x[0] + 10 * x[1] + 5 * update;
          const double vx = 2 + 3 * x[0], vy = -1 + x[1];
          const double energy = helmholtz ? 2 * rho + .5 * rho * rho + t * t : 500 + 2 * t;
          u[0] = rho;
          u[1] = rho * vx;
          u[2] = rho * vy;
          u[3] = rho * (energy + .5 * (vx * vx + vy * vy));
        });
    state.ProjectCoefficient(field);
    for (bool non_nodal : {false, true})
    {
      const auto &active_plan = non_nodal ? interior_plan : plan;
      const auto &active_sampler = non_nodal ? interior_sampler : sampler;
      active_sampler.Sample(state, DeviceView(gas, data), update + 1, .1 * update, output);
      double max_error = 0, max_fraction = 0;
      bool values_match = true;
      GasPropertyRequest request;
      request.electrical_conductivity = true;
      for (int n = 0; n < active_sampler.Samples(); ++n)
      {
        const auto &point = active_plan.conductivity_points[n];
        auto *transformation = fluid.GetElementTransformation(point.fluid_element);
        mfem::Vector value;
        state.GetVectorValue(*transformation, point.fluid_reference, value);
        const double expected = gas.EvaluateProperties(PointStateView{value.HostRead()}, request)
                                    .electrical_conductivity;
        const double error = std::abs(output.values[n] - expected);
        max_error = std::max(max_error, error);
        max_fraction = std::max(max_fraction, error / (1e-10 + 1e-10 * std::abs(expected)));
        values_match = values_match && std::isfinite(output.values[n]) &&
                       error <= 1e-10 + 1e-10 * std::abs(expected);
      }
      Check(values_match, "Kernel differs from host conserved-state conductivity");
      // MPI collectives occur outside local sample loops.
      double global_error = 0;
      MPI_Allreduce(&max_error, &global_error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      double global_fraction = 0;
      MPI_Allreduce(&max_fraction, &global_fraction, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      long long local_bytes = 8LL * output.values.Size(), bytes = 0;
      MPI_Allreduce(&local_bytes, &bytes, 1, MPI_LONG_LONG_INT, MPI_SUM, MPI_COMM_WORLD);
      if (!rank)
      {
        csv << (helmholtz ? "helmholtz" : "legacy") << ',' << (non_nodal ? "interior" : "corner")
            << ',' << order << ',' << ordering << ',' << ranks << ',' << update << ','
            << global_error << ',' << bytes << ',' << active_sampler.StencilEntries() << ','
            << global_fraction << '\n';
      }
      Check(output.tag.layout_id == active_plan.id &&
                output.tag.refresh_id == std::uint64_t(update + 1),
            "Sampler published a wrong refresh tag");
    }
  }
  Reject([&] { sampler.Sample(state, DeviceView(gas, data), 0, .2, output); });
  auto missing = DeviceView(gas, data);
  missing.T.tables.lte_table = nullptr;
  Reject([&] { sampler.Sample(state, missing, 3, .2, output); });
  auto *table_values = data.lte_table.HostReadWrite();
  for (int j = 0; j < 3; ++j)
  {
    for (int i = 0; i < 3; ++i)
    {
      table_values[gas.T.L.property_index(gas.T.L.sigma_idx, i, j)] = 0;
    }
  }
  sampler.Sample(state, DeviceView(gas, data), 3, .2, output);
  bool zero = true;
  for (int n = 0; n < output.values.Size(); ++n)
  {
    zero = zero && output.values[n] == 0;
  }
  Check(zero, "Physical zero conductivity was altered or retained stale values");
  const mfem::Vector valid_state(state);
  if (!plan.conductivity_points.empty())
  {
    mfem::Array<int> dofs;
    space.GetElementDofs(plan.conductivity_points.front().fluid_element, dofs);
    state.HostReadWrite()[space.DofToVDof(dofs[0], 3)] = 1e20;
  }
  Reject([&] { sampler.Sample(state, DeviceView(gas, data), 4, .3, output); });
  state = valid_state;
  // A compact output allocation is reused, but new state must be evaluated.
  auto *u = state.HostReadWrite();
  if (state.Size())
  {
    u[space.DofToVDof(0, 0)] = -1;
  }
  // Corrupt an actual sampled DOF on overlap ranks, rather than a fluid-only DOF.
  if (!plan.conductivity_points.empty())
  {
    mfem::Array<int> dofs;
    space.GetElementDofs(plan.conductivity_points.front().fluid_element, dofs);
    u[space.DofToVDof(dofs[0], 0)] = -1;
  }
  Reject([&] { sampler.Sample(state, DeviceView(gas, data), 3, .2, output); });
  Check(output.tag.layout_id == 0 && output.tag.refresh_id == 0,
        "Failed sampling retained a valid output tag");
}
void Sequencing(int rank, int ranks, std::ofstream &csv)
{
  auto serial = mfem::Mesh::MakeCartesian2D(ranks, 1, mfem::Element::QUADRILATERAL, true, ranks, 1);
  mfem::Array<int> owners(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); ++e)
  {
    owners[e] = e;
  }
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial, owners.GetData());
  mfem::DG_FECollection collection(1, 2, mfem::BasisType::GaussLobatto);
  mfem::ParFiniteElementSpace space(&mesh, &collection, 4, mfem::Ordering::byNODES);
  mfem::ParGridFunction state(&space);
  mfem::Array<int> dofs;
  space.GetElementDofs(0, dofs);
  const auto &nodes = space.GetFE(0)->GetNodes();
  auto *u = state.HostWrite();
  for (int n = 0; n < 4; ++n)
  {
    const double t = 100 + 200 * nodes.IntPoint(n).x;
    u[space.DofToVDof(dofs[n], 0)] = 2;
    u[space.DofToVDof(dofs[n], 1)] = 0;
    u[space.DofToVDof(dofs[n], 2)] = 0;
    u[space.DofToVDof(dofs[n], 3)] = 2 * (500 + 2 * t);
  }
  flux::CompactExchangeLayout plan;
  plan.id = 1;
  plan.fluid_elements = mesh.GetNE();
  flux::ConductivitySamplePoint sample;
  sample.fluid_element = 0;
  sample.fluid_reference.Set2(.5, .5);
  plan.conductivity_points.push_back(sample);
  Coupling::CompactConductivitySampler sampler(space, plan);
  LTETable::Data data;
  const auto table = Legacy(data, true);
  const LTEGas gas(PhysicsConstants(1.4, .72, 10, .02), StateLayout(2, 1), table);
  flux::CompactConductivityBuffer output;
  sampler.Sample(state, DeviceView(gas, data), 1, 0, output);
  Check(std::abs(output.values[0] - 40000) < 1e-8,
        "State-first non-nodal example missed its exact answer");
  mfem::Vector shape(4);
  space.GetFE(0)->CalcShape(sample.fluid_reference, shape);
  double conductivity_first = 0;
  GasPropertyRequest request;
  request.electrical_conductivity = true;
  for (int node = 0; node < 4; ++node)
  {
    mfem::Vector nodal_state;
    state.GetVectorValue(*mesh.GetElementTransformation(0), nodes.IntPoint(node), nodal_state);
    conductivity_first +=
        shape[node] * gas.EvaluateProperties(PointStateView{nodal_state.HostRead()}, request)
                          .electrical_conductivity;
  }
  Check(std::abs(conductivity_first - 50000) < 1e-8,
        "Conductivity-first example missed its exact interpolated result");
  if (!rank)
  {
    csv << "state_first," << output.values[0] << ",40000\nconductivity_first," << conductivity_first
        << ",50000\n";
  }
}
} // namespace
int main(int argc, char **argv)
{
  mfem::Mpi::Init(argc, argv);
  mfem::Hypre::Init();
  int rank, ranks;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &ranks);
  try
  {
    const std::string backend = argc > 1 ? argv[1] : "cpu";
    mfem::Device device(backend);
    std::ofstream csv, sequence;
    if (!rank)
    {
      csv.open("compact-conductivity.csv");
      csv << std::setprecision(17)
          << "table,location,order,ordering,ranks,update,max_error,compact_bytes,local_stencil_entries,max_"
             "fraction_of_limit\n";
      sequence.open("sequencing.csv");
      sequence << std::setprecision(17) << "method,actual,expected\n";
    }
    const PhysicsConstants phys(1.4, .72, 10, .02);
    const StateLayout state_layout(2, 1);
    for (int order : {1, 3})
      for (int ordering : {int(mfem::Ordering::byNODES), int(mfem::Ordering::byVDIM)})
      {
        LTETable::Data data;
        const auto table = Legacy(data);
        Compare(LTEGas(phys, state_layout, table), data, false, order, ordering, rank, ranks, csv);
        LTETable::Data hd;
        auto ht = TheseusTest::AnalyticHelmholtz(hd);
        for (int j = 0; j < 3; ++j)
          for (int i = 0; i < 3; ++i)
          {
            const double rho = hd.rho_grid[i], t = hd.T_grid[j];
            hd.lte_table[ht.L.property_index(ht.L.sigma_idx, i, j)] =
                1 + 2 * rho + .03 * t + .01 * rho * t;
          }
        ht = HelmholtzTable::HostView(hd, ht.L);
        Compare(LTEHelmholtzGas(phys, state_layout, ht), hd, true, order, ordering, rank, ranks,
                csv);
      }
    Sequencing(rank, ranks, sequence);
    if (!rank)
    {
      std::cout << "PASS compact conserved-state sampling and exact interpolation-order example\n";
    }
  }
  catch (const std::exception &error)
  {
    std::cerr << error.what() << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
}
