// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "GasModel.hpp"
#include "LTEGasModel.hpp"
#include "helmholtz_fixture.hpp"
#include "sources/ElectromagneticPower.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace
{
using namespace Theseus;
constexpr double sentinel = -12345.;
struct Measurements
{
  long long checks = 0, failures = 0;
  double maximum_host_fraction = 0., maximum_reference_fraction = 0.;
  double batch_host_fraction = 0., batch_reference_fraction = 0.;

  void BeginBatch()
  {
    batch_host_fraction = 0.;
    batch_reference_fraction = 0.;
  }

  void Exact(bool valid, const char *message)
  {
    ++checks;
    if (!valid)
    {
      ++failures;
      if (failures <= 16)
      {
        std::cerr << message << '\n';
      }
    }
  }
  void Near(double actual, double expected, bool host, const char *message)
  {
    const double fraction = std::isfinite(actual) && std::isfinite(expected)
                                ? std::abs(actual - expected) / (1e-10 + 1e-10 * std::abs(expected))
                                : std::numeric_limits<double>::infinity();
    auto &maximum = host ? maximum_host_fraction : maximum_reference_fraction;
    maximum = std::max(maximum, fraction);
    auto &batch = host ? batch_host_fraction : batch_reference_fraction;
    batch = std::max(batch, fraction);
    Exact(fraction <= 1., message);
  }
};

double Conductivity(double rho, double temperature, double scale)
{
  return scale * (1 + 2 * rho + .03 * temperature + .01 * rho * temperature);
}

LTETable::LTETables Legacy(LTETable::Data &data, double scale)
{
  LTETable::LTETables table{3, 3};
  LTETable::uniform_grid(3, 1, 3, data.rho_grid);
  LTETable::uniform_grid(3, 100, 300, data.T_grid);
  LTETable::uniform_grid(3, 700, 1100, data.e_grid);
  data.lte_table.SetSize(table.L.num_properties * 9);
  data.lte_table = 0.;
  data.inv_table.SetSize(9);
  for (int j = 0; j < 3; ++j)
  {
    for (int i = 0; i < 3; ++i)
    {
      const double rho = data.rho_grid[i], temperature = data.T_grid[j];
      data.lte_table[table.L.property_index(table.L.e_idx, i, j)] = 500 + 2 * temperature;
      data.lte_table[table.L.property_index(table.L.cv_idx, i, j)] = 2.;
      data.lte_table[table.L.property_index(table.L.sigma_idx, i, j)] =
          Conductivity(rho, temperature, scale);
      data.inv_table[j * 3 + i] = temperature;
    }
  }
  table.tables = {data.lte_table.HostRead(), data.inv_table.HostRead(), data.rho_grid.HostRead(),
                  data.T_grid.HostRead(), data.e_grid.HostRead()};
  return table;
}

template <class Gas>
void ConductivityBatches(Gas host_gas, LTETable::Data &data, bool helmholtz, double scale,
                        bool quick, Measurements &measurements, std::ofstream &csv)
{
  // Interior points, table nodes and both sides of an interior table knot.
  constexpr int cases = 81;
  mfem::Vector states(4 * cases);
  std::vector<double> expected(cases), host(cases);
  auto *u = states.HostWrite();
  for (int n = 0; n < cases; ++n)
  {
    double r_fraction = (n % 9) / 8., t_fraction = (n / 9) / 8.;
    if (n % 9 == 3) { r_fraction = std::nextafter(.5, 0.); }
    if (n % 9 == 5) { r_fraction = std::nextafter(.5, 1.); }
    if (n / 9 == 3) { t_fraction = std::nextafter(.5, 0.); }
    if (n / 9 == 5) { t_fraction = std::nextafter(.5, 1.); }
    const double rho = (helmholtz ? .5 : 1.) + (helmholtz ? 1.5 : 2.) * r_fraction;
    const double temperature = (helmholtz ? 2. : 100.) + (helmholtz ? 3. : 200.) * t_fraction;
    const double vx = n % 3 ? 7. : 0., vy = n % 2 ? -3. : 0.;
    const double energy = helmholtz ? 2 * rho + .5 * rho * rho + temperature * temperature
                                   : 500 + 2 * temperature;
    u[4 * n] = rho;
    u[4 * n + 1] = rho * vx;
    u[4 * n + 2] = rho * vy;
    u[4 * n + 3] = rho * (energy + .5 * (vx * vx + vy * vy));
    expected[n] = Conductivity(rho, temperature, scale);
    host[n] = host_gas.electrical_conductivity(PointStateView{u + 4 * n});
    measurements.Near(host[n], expected[n], false, "Host conductivity differs from analytic table");
  }
  auto gas = host_gas;
  gas.T.tables = {data.lte_table.Read(), data.inv_table.Read(), data.rho_grid.Read(),
                  data.T_grid.Read(), data.e_grid.Read()};
  const auto *input = states.Read();
  for (int round = 0; round < (quick ? 1 : 3); ++round)
  {
    for (int count : {0, 1, 127, 128, 129, 4097, 65537, 1048579})
    {
      if (quick && count > 4097) { continue; }
      measurements.BeginBatch();
      mfem::Vector output(count + 2);
      output.UseDevice(true);
      output = sentinel;
      auto *out = output.ReadWrite();
      mfem::forall(count, [=] MFEM_HOST_DEVICE(int i)
                   {
                     const int index = (37 * i + round) % cases;
                     out[1 + i] = gas.electrical_conductivity(PointStateView{input + 4 * index});
                   });
      const auto *actual = output.HostRead();
      measurements.Exact(actual[0] == sentinel && actual[count + 1] == sentinel,
                         "Conductivity kernel overwrote an output guard");
      for (int i = 0; i < count; ++i)
      {
        const int index = (37 * i + round) % cases;
        measurements.Near(actual[1 + i], host[index], true, "Conductivity host/backend mismatch");
        measurements.Near(actual[1 + i], expected[index], false, "Conductivity analytic mismatch");
        if (scale == 0.)
        {
          measurements.Exact(actual[1 + i] == 0., "Zero conductivity changed");
        }
      }
      csv << "conductivity," << (helmholtz ? "helmholtz" : "legacy") << ',' << scale << ','
          << count << ",0," << round << ',' << measurements.batch_host_fraction << ','
          << measurements.batch_reference_fraction << ',' << measurements.failures << '\n';
    }
  }
}

void SourceBatches(bool quick, Measurements &measurements, std::ofstream &csv)
{
  const double samples[] = {0., 1e-12, 1e-10, 1.5832483768463135e-8, 1.6763806343078613e-8,
                            1., 4527073.936836132, 33102293.49393925, 1e8};
  for (int dofs : {1, 9, 16})
  {
    for (int cells : {0, 1, 127, 128, 129, 4097, 65537})
    {
      if (quick && cells > 129) { continue; }
      Sources::MeshView mesh;
      mesh.elements = cells;
      mesh.dofs = dofs;
      mesh.equations = 6;
      mesh.dimension = 2;
      mesh.layout = StateLayout(2, 1, 2);
      Sources::ElectromagneticPowerSource source;
      source.Initialize(mesh);
      for (int refresh = 0; refresh < 4; ++refresh)
      {
        measurements.BeginBatch();
        std::vector<int> elements;
        for (int cell = 0; cell < cells; ++cell)
        {
          if (refresh != 2 && (cell + refresh) % 3 != 0) { elements.push_back(cell); }
        }
        if (refresh % 2) { std::reverse(elements.begin(), elements.end()); }
        mfem::Vector packet(elements.size() * 3 * dofs);
        std::vector<double> expected(cells * 3 * dofs, 0.);
        auto *payload = packet.HostWrite();
        for (int cell = 0; cell < static_cast<int>(elements.size()); ++cell)
        {
          for (int component = 0; component < 3; ++component)
          {
            for (int node = 0; node < dofs; ++node)
            {
              const int index = (cell * 3 + component) * dofs + node;
              const double magnitude = samples[(cell + component + node + refresh) % 9];
              const double value = component && (cell + node) % 2 ? -magnitude : magnitude;
              payload[index] = value;
              expected[(elements[cell] * 3 + component) * dofs + node] = value;
            }
          }
        }
        source.UpdateCompact(elements, packet);
        packet = -999.;
        std::fill(elements.begin(), elements.end(), -1);
        mfem::Vector rates;
        source.CopyRates(rates);
        const auto *actual = rates.HostRead();
        for (int i = 0; i < rates.Size(); ++i)
        {
          measurements.Exact(actual[i] == expected[i], "Scatter lost exact rate/zero or packet ownership");
        }
        mfem::Vector rhs(cells * 6 * dofs + 2);
        rhs.UseDevice(true);
        rhs = sentinel;
        source.Add({}, rhs.ReadWrite() + 1);
        const auto *out = rhs.HostRead();
        measurements.Exact(out[0] == sentinel && out[rhs.Size() - 1] == sentinel,
                           "Source kernel overwrote an RHS guard");
        for (int cell = 0; cell < cells; ++cell)
        {
          for (int equation = 0; equation < 6; ++equation)
          {
            const int component = equation == 3 ? 0 : equation == 1 || equation == 2 ? equation : -1;
            for (int node = 0; node < dofs; ++node)
            {
              const double value = component < 0 ? 0. : expected[(cell * 3 + component) * dofs + node];
              measurements.Near(out[1 + (cell * 6 + equation) * dofs + node], sentinel + value,
                                true, "Source host/backend energy or momentum mismatch");
              if (component < 0)
              {
                measurements.Exact(out[1 + (cell * 6 + equation) * dofs + node] == sentinel,
                                   "Source changed mass or passive scalars");
              }
            }
          }
        }
        csv << "source,compact,0," << cells << ',' << dofs << ',' << refresh << ','
            << measurements.batch_host_fraction << ',' << measurements.batch_reference_fraction
            << ',' << measurements.failures << '\n';
      }
    }
  }
}
}

int main(int argc, char **argv)
{
  mfem::Mpi::Init(argc, argv);
  const std::string backend = argc > 1 ? argv[1] : "cpu";
  const std::string workload = argc > 2 ? argv[2] : "full";
  if (argc > 3 || (backend != "cpu" && backend != "cuda" && backend != "debug") ||
      (workload != "quick" && workload != "full"))
  {
    std::cerr << "Usage: em_exchange_stress_tests [cpu|cuda|debug] [quick|full]\n";
    return 2;
  }
  mfem::Device device(backend.c_str());
  if (backend == "cuda" && !mfem::Device::Allows(mfem::Backend::CUDA))
  {
    std::cerr << "CUDA backend was not selected\n";
    return 1;
  }
  std::ofstream csv("em-exchange-stress.csv");
  if (!csv) { std::cerr << "Cannot write stress measurements\n"; return 1; }
  csv << std::setprecision(17) << "kernel,fixture,conductivity_scale,count,dofs,refresh,"
                                 "maximum_host_fraction,maximum_reference_fraction,cumulative_failures\n";
  Measurements measurements;
  const PhysicsConstants physics(1.4, .72, 10, .02);
  const StateLayout layout(2, 1);
  for (double scale : {0., 1e-12, 1., 1e6})
  {
    LTETable::Data legacy_data;
    const auto legacy = Legacy(legacy_data, scale);
    ConductivityBatches(LTEGas(physics, layout, legacy), legacy_data, false, scale,
                        workload == "quick", measurements, csv);
    LTETable::Data helmholtz_data;
    auto table = TheseusTest::AnalyticHelmholtz(helmholtz_data);
    for (int j = 0; j < 3; ++j)
    {
      for (int i = 0; i < 3; ++i)
      {
        helmholtz_data.lte_table[table.L.property_index(table.L.sigma_idx, i, j)] =
            Conductivity(helmholtz_data.rho_grid[i], helmholtz_data.T_grid[j], scale);
      }
    }
    table = HelmholtzTable::HostView(helmholtz_data, table.L);
    ConductivityBatches(LTEHelmholtzGas(physics, layout, table), helmholtz_data, true, scale,
                        workload == "quick", measurements, csv);
  }
  SourceBatches(workload == "quick", measurements, csv);
  std::cout << measurements.checks << " analytic/host agreement, exact scatter and guard checks; "
            << measurements.failures << " failures; max host fraction=" << measurements.maximum_host_fraction
            << "; max analytic fraction=" << measurements.maximum_reference_fraction
            << "; backend=" << backend << "; workload=" << workload << '\n';
  return measurements.failures ? 1 : 0;
}
