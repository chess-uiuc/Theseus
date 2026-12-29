// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "coupling/FluxExchange.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>

namespace
{
void Check(bool valid, const char *message)
{
  int local = valid, global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  if (!global)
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
  Check(rejected, "Invalid compact input was accepted on a rank");
}
template <class Action> void RejectLocal(bool applies, Action action)
{
  bool rejected = !applies;
  if (applies)
  {
    try
    {
      action();
    }
    catch (const std::exception &)
    {
      rejected = true;
    }
  }
  Check(rejected, "Malformed local compact source input was accepted");
}
double Difference(const mfem::Vector &a, const mfem::Vector &b)
{
  Check(a.Size() == b.Size(), "Equivalent paths have different vector sizes");
  double local = 0, fraction = 0;
  for (int i = 0; i < a.Size(); ++i)
  {
    local = std::max(local, std::abs(a[i] - b[i]));
    fraction = std::max(fraction, std::abs(a[i] - b[i]) / (1e-12 + 1e-8 * std::abs(b[i])));
  }
  Check(fraction <= 1, "Compact path differs from the committed coefficient/dense path");
  double result = 0;
  MPI_Allreduce(&local, &result, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  return result;
}
void WriteRates(const mfem::Vector &rates, bool px, bool curved, int refresh, int rank)
{
  const std::string name = std::string(px       ? "px"
                                       : curved ? "curved"
                                                : "straight") +
                           "-refresh-" + std::to_string(refresh) + "-rank-" + std::to_string(rank) +
                           ".bin";
  std::ofstream output(name, std::ios::binary);
  const std::uint64_t count = rates.Size();
  output.write(reinterpret_cast<const char *>(&count), sizeof(count));
  output.write(reinterpret_cast<const char *>(rates.HostRead()), rates.Size() * sizeof(double));
  if (!output)
  {
    throw std::runtime_error("Cannot save CPU baseline comparison rates");
  }
}
void Initialize(Theseus::Sources::ElectromagneticPowerSource &source, int cells, int points)
{
  Theseus::Sources::MeshView view;
  view.elements = cells;
  view.dofs = points;
  view.equations = 4;
  view.dimension = 2;
  view.layout = Theseus::StateLayout(2, 1);
  view.communicator = MPI_COMM_WORLD;
  source.Initialize(view);
}
mfem::Mesh SmallMesh(bool curved)
{
  auto mesh = mfem::Mesh::MakeCartesian2D(6, 2, mfem::Element::QUADRILATERAL, true, .1, .01);
  for (int v = 0; v < mesh.GetNV(); ++v)
  {
    mesh.GetVertex(v)[1] += .01;
  }
  for (int e = 0; e < mesh.GetNE(); ++e)
  {
    mfem::Vector x(2);
    mesh.GetElementCenter(e, x);
    mesh.GetElement(e)->SetAttribute(x[0] < .1 / 3 ? 3 : x[0] < .2 / 3 ? 1 : 2);
  }
  mesh.SetAttributes();
  if (curved)
  {
    mesh.SetCurvature(3);
    mfem::VectorFunctionCoefficient mapping(2,
                                            [](const mfem::Vector &x, mfem::Vector &y)
                                            {
                                              y[0] = x[0];
                                              y[1] = x[1] * (1 + .08 * std::pow(x[0] / .1, 3));
                                            });
    mesh.Transform(mapping);
  }
  return mesh;
}
void Case(mfem::Mesh &serial, bool px, bool curved, int rank, int ranks, std::ofstream &csv)
{
  mfem::Array<int> partition(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); ++e)
  {
    mfem::Vector x(2);
    serial.GetElementCenter(e, x);
    const int attribute = serial.GetAttribute(e);
    partition[e] = ranks == 1   ? 0
                   : ranks == 3 ? (attribute == 3   ? 0
                                   : attribute == 1 ? 1
                                                    : 2)
                                : int(x[0] >= (px ? -.25 : .05));
  }
  mfem::ParMesh root(MPI_COMM_WORLD, serial, partition.GetData());
  mfem::Array<int> fluid_attributes({1, 2}), em_attributes({1, 3});
  auto fluid = mfem::ParSubMesh::CreateFromDomain(root, fluid_attributes);
  auto em = mfem::ParSubMesh::CreateFromDomain(root, em_attributes);
  flux::AxisymmetricConfiguration config;
  config.order = 2;
  config.frequency = px ? 2100000 : 450000;
  config.coil_radius = px ? .05942 : .015;
  config.coil_positions =
      px ? std::vector<double>{-.267565, -.233565, -.199565} : std::vector<double>{.0125};
  config.absorbed_power = px ? 80000 : 20;
  config.relative_tolerance = 1e-12;
  config.absolute_tolerance = 1e-12;
  config.power_integration = flux::PowerIntegration::TaggedElements;
  config.plasma_attributes = {1};
#ifdef FLUX_COMPACT_CAPTURE_BASELINE
  // Compile this branch against committed headers/library for an independent
  // reference capture. Normal registered tests never select this branch.
  flux::AxisymmetricSolver reference(em, config);
  flux::SharedMeshSourceProjection maps(em, fluid, {3, 16});
  Theseus::Sources::ElectromagneticPowerSource source;
  Initialize(source, fluid.GetNE(), 16);
  mfem::ConstantCoefficient exterior(0);
  for (int refresh = 1; refresh <= 2; ++refresh)
  {
    mfem::FunctionCoefficient sigma(
        [=](const mfem::Vector &x)
        { return refresh * (5 + .2 * x[0] + .3 * x[1] + .4 * x[0] * x[1]); });
    maps.TransferConductivity(reference, sigma, exterior);
    Check(reference.Solve().converged, "Committed CPU reference solve failed");
    maps.Update(reference);
    Theseus::Coupling::DeliverFluxPower(source, maps.Snapshot());
    mfem::Vector rates;
    source.CopyRates(rates);
    WriteRates(rates, px, curved, refresh, rank);
  }
#else
  flux::AxisymmetricSolver reference(em, config), compact(em, config);
  flux::SharedMeshSourceProjection dense_maps(em, fluid, {3, 16}), compact_maps(em, fluid, {3, 16});
  const auto layout = compact_maps.CompactLayout();
  Check(layout.fluid_elements == fluid.GetNE() && layout.points_per_cell == 16,
        "Compact receiver layout is incorrect");
  int overlap = 0;
  for (int e = 0; e < fluid.GetNE(); ++e)
  {
    overlap += fluid.GetAttribute(e) == 1;
  }
  Check(layout.source_fluid_elements.size() == std::size_t(overlap) &&
            layout.conductivity_points.size() == std::size_t(4 * overlap),
        "Compact layout includes fluid-only cells or misses overlap nodes");
  Theseus::Sources::ElectromagneticPowerSource dense_source, compact_source;
  Initialize(dense_source, fluid.GetNE(), 16);
  Initialize(compact_source, fluid.GetNE(), 16);
  mfem::ConstantCoefficient exterior(0);
  flux::CompactConductivityBuffer previous;
  for (int refresh = 1; refresh <= 2; ++refresh)
  {
    mfem::FunctionCoefficient sigma(
        [=](const mfem::Vector &x)
        { return refresh * (5 + .2 * x[0] + .3 * x[1] + .4 * x[0] * x[1]); });
    const auto input = compact_maps.SampleConductivity(refresh, .1 * (refresh - 1), sigma);
    Check(input.values.Size() == 4 * overlap, "Conductivity payload is not overlap-only");
    dense_maps.TransferConductivity(reference, sigma, exterior);
    compact_maps.TransferConductivity(compact, input, input.tag, exterior);
    const double material_error =
        Difference(compact.ElementConductivity(), reference.ElementConductivity());
    const auto a = reference.Solve(), b = compact.Solve();
    Check(a.converged && b.converged, "CPU equivalence solve failed");
    const double field_error =
        std::max(Difference(compact.ElectricField().real(), reference.ElectricField().real()),
                 Difference(compact.ElectricField().imag(), reference.ElectricField().imag()));
    dense_maps.Update(reference);
    compact_maps.Update(compact);
    const auto dense = dense_maps.Snapshot();
    const auto packet = compact_maps.CompactSnapshot();
    Theseus::Coupling::DeliverFluxPower(dense_source, dense);
    Theseus::Coupling::DeliverCompactFluxPower(compact_source, layout, packet, input.tag);
    mfem::Vector expected, actual;
    dense_source.CopyRates(expected);
    compact_source.CopyRates(actual);
    const double source_error = Difference(actual, expected);
    WriteRates(actual, px, curved, refresh, rank);
    mfem::Vector dense_rhs(fluid.GetNE() * 64), compact_rhs(dense_rhs.Size());
    dense_rhs = 0.0;
    compact_rhs = 0.0;
    dense_source.Add({}, dense_rhs.GetData());
    compact_source.Add({}, compact_rhs.GetData());
    const double rhs_error = Difference(compact_rhs, dense_rhs);
    double local_power = 0, power = 0;
    bool outside_zero = true;
    for (const auto &cell : dense.cells)
    {
      for (int n = 0; n < 16; ++n)
      {
        local_power += cell.physical_weights[n] * actual[(cell.fluid_element * 3) * 16 + n];
        if (cell.parent_element < 0)
        {
          for (int c = 0; c < 3; ++c)
          {
            outside_zero = outside_zero && actual[(cell.fluid_element * 3 + c) * 16 + n] == 0;
          }
        }
      }
    }
    Check(outside_zero, "Compact scatter deposited a source outside overlap");
    MPI_Allreduce(&local_power, &power, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    Check(std::abs(power / config.absorbed_power - 1) < 1e-10,
          "Compact source power is not conservative");
    long long local_bytes[] = {8LL * input.values.Size(), 8LL * packet.values.Size(),
                               8LL * expected.Size(), 8LL * fluid.GetNE() * 64},
              bytes[4];
    MPI_Allreduce(local_bytes, bytes, 4, MPI_LONG_LONG_INT, MPI_SUM, MPI_COMM_WORLD);
    if (!rank)
    {
      csv << px << ',' << curved << ',' << ranks << ',' << refresh << ',' << material_error << ','
          << field_error << ',' << source_error << ',' << rhs_error << ',' << power << ','
          << bytes[0] << ',' << bytes[1] << ',' << bytes[2] << ',' << bytes[3] << '\n';
    }
    const bool has_cells = !layout.source_fluid_elements.empty();
    auto bad_cells = layout.source_fluid_elements;
    if (has_cells)
    {
      bad_cells[0] = fluid.GetNE();
    }
    RejectLocal(has_cells, [&] { compact_source.UpdateCompact(bad_cells, packet.values); });
    bad_cells = layout.source_fluid_elements;
    mfem::Vector duplicated_values(packet.values.Size() + 48);
    duplicated_values = 0.0;
    if (has_cells)
    {
      bad_cells.push_back(bad_cells.front());
    }
    RejectLocal(has_cells, [&] { compact_source.UpdateCompact(bad_cells, duplicated_values); });
    auto nonfinite = packet.values;
    if (has_cells)
    {
      nonfinite[0] = std::numeric_limits<double>::quiet_NaN();
    }
    RejectLocal(has_cells,
                [&] { compact_source.UpdateCompact(layout.source_fluid_elements, nonfinite); });
    Check(!has_cells || !compact_source.Ready(), "Rejected source values retained readiness");
    Theseus::Coupling::DeliverCompactFluxPower(compact_source, layout, packet, input.tag);
    auto invalid_source = packet;
    invalid_source.tag.refresh_id += 1;
    Reject(
        [&]
        {
          Theseus::Coupling::DeliverCompactFluxPower(compact_source, layout, invalid_source,
                                                     input.tag);
        });
    Check(!compact_source.Ready(), "Rejected compact sources remained ready");
    Theseus::Coupling::DeliverCompactFluxPower(compact_source, layout, packet, input.tag);
    auto invalid = input;
    invalid.tag.time += .01;
    Reject([&] { compact_maps.TransferConductivity(compact, invalid, input.tag, exterior); });
    Check(!compact_maps.HasSources(), "Invalid compact input retained current projected sources");
    previous = input;
  }
  Reject([&] { compact_maps.TransferConductivity(compact, previous, previous.tag, exterior); });
  compact_maps.Rebuild({3, 16});
  Reject([&] { compact_maps.TransferConductivity(compact, previous, previous.tag, exterior); });
  mfem::ConstantCoefficient valid_sigma(5);
  const auto fresh = compact_maps.SampleConductivity(3, .2, valid_sigma);
  auto invalid = fresh;
  if (invalid.values.Size())
  {
    invalid.values[0] = std::numeric_limits<double>::quiet_NaN();
  }
  Reject([&] { compact_maps.TransferConductivity(compact, invalid, fresh.tag, exterior); });
  invalid = fresh;
  if (!rank)
  {
    invalid.values.SetSize(invalid.values.Size() + 1);
    invalid.values = 5;
  }
  Reject([&] { compact_maps.TransferConductivity(compact, invalid, fresh.tag, exterior); });
  invalid = fresh;
  auto wrong_event = fresh.tag;
  if (!rank)
  {
    ++wrong_event.refresh_id;
    invalid.tag = wrong_event;
  }
  if (ranks > 1)
  {
    Reject([&] { compact_maps.TransferConductivity(compact, invalid, wrong_event, exterior); });
  }
  if (!px)
  {
    Theseus::Sources::ElectromagneticPowerSource old_receiver, new_receiver;
    Initialize(old_receiver, fluid.GetNE(), 16);
    Initialize(new_receiver, fluid.GetNE(), 16);
    Theseus::Coupling::FluxExchange old_exchange(em, fluid, config, {3, 16}, old_receiver, 0, .1);
    Theseus::Coupling::FluxExchange new_exchange(em, fluid, config, {3, 16}, new_receiver, 0, .1);
    mfem::ConstantCoefficient sigma(5);
    for (double time : {0., .1})
    {
      old_exchange.Refresh(time, sigma, exterior);
      const auto input = new_exchange.SampleCompactConductivity(time, sigma);
      new_exchange.RefreshCompactSampled(
        time, exterior,
        [&](const flux::ExchangeTag &expected) -> const flux::CompactConductivityBuffer &
        {
          Check(expected.layout_id == input.tag.layout_id &&
                  expected.refresh_id == input.tag.refresh_id && expected.time == time,
                "Sampled refresh supplied the wrong producer identity");
          return input;
        });
      mfem::Vector a, b;
      old_receiver.CopyRates(a);
      new_receiver.CopyRates(b);
      Difference(a, b);
      Check(old_exchange.RefreshCount() == new_exchange.RefreshCount() &&
                old_exchange.NextRefreshTime() == new_exchange.NextRefreshTime(),
            "Compact controller changed the refresh schedule");
    }
    const auto valid_input = new_exchange.SampleCompactConductivity(.2, sigma);
    auto bad_input = valid_input;
    bad_input.tag.refresh_id += 1;
    Reject([&] { new_exchange.RefreshCompact(.2, bad_input, exterior); });
    Check(!new_exchange.Ready() && !new_receiver.Ready() && new_exchange.RefreshCount() == 2,
          "Rejected compact refresh advanced the clock or retained ready sources");
    old_exchange.Refresh(.2, sigma, exterior);
    new_exchange.RefreshCompact(.2, valid_input, exterior);
    mfem::Vector old_rates, recovered_rates;
    old_receiver.CopyRates(old_rates);
    new_receiver.CopyRates(recovered_rates);
    Difference(old_rates, recovered_rates);
    const auto producer_input = new_exchange.SampleCompactConductivity(.3, sigma);
    Reject([&]
    {
      new_exchange.RefreshCompactSampled(
        .3, exterior,
        [&](const flux::ExchangeTag &) -> const flux::CompactConductivityBuffer &
        {
          if (rank == 0)
          {
            throw std::invalid_argument("Conductivity producer failed on one rank");
          }
          return producer_input;
        });
    });
    Check(!new_exchange.Ready() && !new_receiver.Ready() && new_exchange.RefreshCount() == 3,
          "Producer failure retained old sources or advanced the clock");
    const auto retry = new_exchange.SampleCompactConductivity(.3, sigma);
    new_exchange.RefreshCompactSampled(
      .3, exterior,
      [&](const flux::ExchangeTag &) -> const flux::CompactConductivityBuffer & { return retry; });
    old_exchange.Refresh(.3, sigma, exterior);
    old_receiver.CopyRates(old_rates);
    new_receiver.CopyRates(recovered_rates);
    Difference(old_rates, recovered_rates);
  }
#endif
}
} // namespace
int main(int argc, char **argv)
{
  mfem::Mpi::Init(argc, argv);
  mfem::Hypre::Init();
  mfem::Device device("cpu");
  int rank, ranks;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &ranks);
  try
  {
    std::ofstream csv;
    if (!rank)
    {
      csv.open("compact-exchange.csv");
      csv << std::setprecision(17)
          << "px,curved,ranks,refresh,material_error,field_error,source_error,rhs_error,power_W,"
             "conductivity_bytes,compact_source_bytes,dense_source_bytes,fluid_state_bytes\n";
    }
    if (argc == 2)
    {
      mfem::Mesh serial(argv[1], 1, 1, true);
      Case(serial, true, true, rank, ranks, csv);
    }
    else
    {
      for (bool curved : {false, true})
      {
        auto serial = SmallMesh(curved);
        Case(serial, false, curved, rank, ranks, csv);
      }
    }
    if (!rank)
    {
#ifdef FLUX_COMPACT_CAPTURE_BASELINE
      std::cout << "Captured committed CPU reference rates\n";
#else
      std::cout << "PASS compact/dense CPU material, fields, source/RHS, power, identity and "
                   "schedule equivalence\n";
#endif
    }
  }
  catch (const std::exception &error)
  {
    std::cerr << error.what() << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
}
