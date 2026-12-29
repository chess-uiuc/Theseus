// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "GasModel.hpp"
#include "LTEGasModel.hpp"
#include "LTEHelmholtzTableBuilder.hpp"
#include "helmholtz_fixture.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace
{
using namespace Theseus;
void
Check (bool condition, const char *message)
{
  if (!condition)
    {
      throw std::runtime_error (message);
    }
}
void
Near (double actual, double expected)
{
  Check (std::isfinite (actual) && actual >= 0
             && std::abs (actual - expected) <= 1e-10 + 1e-10 * std::abs (expected),
         "Electrical conductivity differs from independent expectation");
}
template <class Action>
void
Reject (Action action)
{
  bool rejected = false;
  try
    {
      action ();
    }
  catch (const std::invalid_argument &)
    {
      rejected = true;
    }
  Check (rejected, "Invalid conductivity request was accepted");
}
MFEM_HOST_DEVICE double
Sigma (double rho, double temperature)
{
  return 1 + 2 * rho + .03 * temperature + .01 * rho * temperature;
}
LTETable::LTETables
Legacy (LTETable::Data &data)
{
  LTETable::LTETables tables{ 3, 3 };
  LTETable::uniform_grid (3, 1, 3, data.rho_grid);
  LTETable::uniform_grid (3, 100, 300, data.T_grid);
  LTETable::uniform_grid (3, 700, 1100, data.e_grid);
  data.lte_table.SetSize (tables.L.num_properties * 9);
  data.lte_table = 0.0;
  data.inv_table.SetSize (9);
  for (int j = 0; j < 3; ++j)
    {
      const double t = data.T_grid[j];
      for (int i = 0; i < 3; ++i)
        {
          const double rho = data.rho_grid[i];
          data.lte_table[tables.L.property_index (tables.L.e_idx, i, j)] = 500 + 2 * t;
          data.lte_table[tables.L.property_index (tables.L.cv_idx, i, j)] = 2;
          data.lte_table[tables.L.property_index (tables.L.P_idx, i, j)] = 10 * rho * t;
          data.lte_table[tables.L.property_index (tables.L.lambda_idx, i, j)] = 1000 + rho + t;
          data.lte_table[tables.L.property_index (tables.L.sigma_idx, i, j)] = Sigma (rho, t);
          data.inv_table[j * 3 + i] = t;
        }
    }
  tables.tables = { data.lte_table.HostRead (), data.inv_table.HostRead (), data.rho_grid.HostRead (),
                    data.T_grid.HostRead (), data.e_grid.HostRead () };
  return tables;
}
template <class Gas>
void
Analytic (Gas gas, LTETable::Data &data, bool helmholtz, std::ofstream &csv)
{
  const GasModelInterfaceT<Gas> bridge (std::make_shared<const Gas> (gas));
  const GasModelInterface &generic = bridge;
  // Endpoints, nodes, cell faces and interiors; velocity must be removed from total energy.
  constexpr int count = 25;
  const double r0 = helmholtz ? .5 : 1, dr = helmholtz ? 1.5 : 2;
  const double t0 = helmholtz ? 2 : 100, dt = helmholtz ? 3 : 200;
  mfem::Vector states (4 * count), result (count);
  auto *u = states.HostWrite ();
  for (int n = 0; n < count; ++n)
    {
      const double rho = r0 + dr * (n % 5) / 4, temperature = t0 + dt * (n / 5) / 4;
      const double energy
          = helmholtz ? 2 * rho + rho * rho / 2 + temperature * temperature : 500 + 2 * temperature;
      u[4 * n] = rho;
      u[4 * n + 1] = 7 * rho;
      u[4 * n + 2] = -3 * rho;
      u[4 * n + 3] = rho * (energy + 29);
    }
  auto device_gas = gas;
  device_gas.T.tables = { data.lte_table.Read (), data.inv_table.Read (), data.rho_grid.Read (),
                          data.T_grid.Read (), data.e_grid.Read () };
  const auto *input = states.Read ();
  auto *output = result.Write ();
  mfem::forall (count, [=] MFEM_HOST_DEVICE (int n)
                  { output[n] = device_gas.electrical_conductivity (PointStateView{ input + 4 * n }); });
  const auto *kernel = result.HostRead ();
  GasPropertyRequest request;
  request.electrical_conductivity = true;
  Check (!request.Empty (), "Electrical-only request treated as empty");
  for (int n = 0; n < count; ++n)
    {
      const double rho = r0 + dr * (n % 5) / 4, temperature = t0 + dt * (n / 5) / 4;
      const PointStateView state{ states.HostRead () + 4 * n };
      const auto host = gas.EvaluateProperties (state, request);
      const double direct = gas.electrical_conductivity (state), expected = Sigma (rho, temperature);
      Near (host.electrical_conductivity, expected);
      Near (generic.EvaluateProperties (state, request).electrical_conductivity, expected);
      Near (direct, expected);
      Near (kernel[n], expected);
      Check (host.temperature == 0 && host.thermal_conductivity == 0,
             "Unrequested properties were populated");
      request.temperature = true;
      const auto combined = gas.EvaluateProperties (state, request);
      Near (combined.temperature, temperature);
      Near (combined.electrical_conductivity, expected);
      request.temperature = false;
      csv << (helmholtz ? "helmholtz" : "legacy") << ',' << rho << ',' << temperature << ',' << expected
          << ',' << host.electrical_conductivity << ',' << direct << ',' << kernel[n] << '\n';
    }
  // The virtual host interface must also expose the property.
  auto owned = std::make_shared<Gas> (gas);
  GasModelInterfaceT<Gas> interface (owned);
  Near (interface.EvaluateProperties (DofStateView{ states.HostRead (), 0 }, request)
            .electrical_conductivity,
        Sigma (r0, t0));
  Check (gas.EvaluateProperties (PointStateView{ states.HostRead () }, {}).electrical_conductivity == 0,
         "Empty request evaluated conductivity");
  auto invalid = states;
  invalid.HostReadWrite ()[0] = 100;
  Reject ([&] { gas.EvaluateProperties (PointStateView{ invalid.HostRead () }, request); });
  // Zero is a physical value: no conductivity floor is permitted.
  auto *plane = data.lte_table.HostReadWrite () + gas.T.L.sigma_idx * 9;
  for (int i = 0; i < 9; ++i)
    {
      plane[i] = 0;
    }
  gas.T.tables.lte_table = data.lte_table.HostRead ();
  Check (gas.EvaluateProperties (PointStateView{ states.HostRead () }, request).electrical_conductivity
             == 0,
         "Zero conductivity was altered");
  Check (gas.electrical_conductivity (PointStateView{ states.HostRead () }) == 0,
         "Direct zero conductivity was altered");
  device_gas.T.tables.lte_table = data.lte_table.Read ();
  output = result.Write ();
  mfem::forall (count, [=] MFEM_HOST_DEVICE (int n)
                  { output[n] = device_gas.electrical_conductivity (PointStateView{ input + 4 * n }); });
  for (int n = 0; n < count; ++n)
    {
      Check (result.HostRead ()[n] == 0, "Kernel retained stale conductivity after zero table refresh");
    }
}
#ifdef USE_PLATO
double
DirectPlato (double rho, double temperature)
{
  const int species = plato_get_nb_species (), components = plato_get_nb_comp (),
            temperatures = plato_get_nb_temp ();
  mfem::Vector composition (components), mass (species), mole (species), gas_constants (species),
      temp (temperatures), internal (temperatures), diffusion (species);
  composition = 1.0;
  temp = temperature;
  int flag = 0;
  plato_get_eq_composition_mass (&rho, &temperature, composition.GetData (), mass.GetData (), &flag);
  Check (flag == 0, "Independent PLATO composition did not converge");
  plato_mass_to_mole_fractions (mass.GetData (), mole.GetData ());
  plato_get_Ri (gas_constants.GetData ());
  double R = 0;
  for (int i = 0; i < species; ++i)
    {
      R += gas_constants[i] * mass[i];
    }
  const double number_density = rho * R / 1.380649e-23;
  double viscosity, sigma, heavy, electron;
  plato_get_transp_coeff_comp (&number_density, mole.GetData (), temp.GetData (), &viscosity, &sigma,
                               &heavy, &electron, internal.GetData (), diffusion.GetData ());
  return sigma;
}
void
Plato (std::ofstream &csv)
{
  for (const std::string mixture : { "air5", "air11" })
    {
      const std::string solver = "LTE_table_rhoT_(" + mixture + ")";
      plato_initialize (solver.c_str (), mixture.c_str (), "empty", "empty",
                        std::string (BuildConfig::PlatoDBPath).c_str ());
      LTETable::Data data;
      LTETable::log_grid (3, .001, .01, data.rho_grid);
      LTETable::uniform_grid (3, 300, 15000, data.T_grid);
      const LTETable::Layout layout{ 3, 3 };
      data.lte_table.SetSize (layout.num_properties * 9);
      double low, high;
      LTETable::fill_table (layout, data.rho_grid.HostRead (), data.T_grid.HostRead (),
                            data.lte_table.HostWrite (), low, high);
#ifdef THESEUS_PLATO_HAS_ENTROPY
      mfem::Vector helmholtz (HelmholtzTable::Layout::num_properties * 9);
      const HelmholtzTable::Layout hl{ 3, 3 };
      HelmholtzTable::fill_table (hl, data.rho_grid.HostRead (), data.T_grid.HostRead (),
                                  helmholtz.HostWrite (), low, high);
#endif
      for (int j = 0; j < 3; ++j)
        {
          for (int i = 0; i < 3; ++i)
            {
              const double rho = data.rho_grid[i], temperature = data.T_grid[j];
              const double expected = DirectPlato (rho, temperature);
              const double stored = data.lte_table[layout.property_index (layout.sigma_idx, i, j)];
              Near (stored, expected);
              csv << mixture << ",legacy," << rho << ',' << temperature << ',' << expected << ','
                  << stored << '\n';
#ifdef THESEUS_PLATO_HAS_ENTROPY
              const double hs = helmholtz[hl.property_index (hl.sigma_idx, i, j)];
              Near (hs, expected);
              csv << mixture << ",helmholtz," << rho << ',' << temperature << ',' << expected << ','
                  << hs << '\n';
#endif
            }
        }
      plato_finalize ();
    }
}
#endif
}
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  mfem::Hypre::Init ();
  try
    {
      const std::string mode = argc > 1 ? argv[1] : "cpu";
      mfem::Device device (mode == "cuda" ? "cuda" : "cpu");
      std::ofstream csv (mode == "plato" ? "electrical-plato.csv" : "electrical-analytic.csv");
      Check (bool (csv), "Cannot write electrical conductivity evidence");
      csv << std::setprecision (17);
      if (mode == "plato")
        {
#ifdef USE_PLATO
          csv << "mixture,table,rho,T,expected_S_per_m,stored_S_per_m\n";
          Plato (csv);
#else
          throw std::runtime_error ("PLATO support unavailable");
#endif
        }
      else
        {
          csv << "table,rho,T,expected_S_per_m,host_S_per_m,direct_S_per_m,kernel_S_per_m\n";
          LTETable::Data legacy_data;
          const auto legacy = Legacy (legacy_data);
          const PhysicsConstants physics (1.4, .72, 10, .02);
          const StateLayout layout (2, 1);
          Analytic (LTEGas (physics, layout, legacy), legacy_data, false, csv);
          auto missing = legacy;
          missing.L.num_properties = missing.L.sigma_idx;
          const LTEGas unavailable (physics, layout, missing);
          const double state[] = { 1, 0, 0, 700 };
          GasPropertyRequest request;
          request.electrical_conductivity = true;
          Reject ([&] { unavailable.EvaluateProperties (PointStateView{ state }, request); });
          auto missing_grid = legacy;
          missing_grid.tables.rho_grid = nullptr;
          const LTEGas no_grid (physics, layout, missing_grid);
          Reject ([&] { no_grid.EvaluateProperties (PointStateView{ state }, request); });
          IdealGasModel ideal (physics, layout);
          Reject ([&] { ideal.EvaluateProperties (PointStateView{ state }, request); });
          LTETable::Data helmholtz_data;
          const auto ht = TheseusTest::AnalyticHelmholtz (helmholtz_data);
          for (int j = 0; j < 3; ++j)
            {
              for (int i = 0; i < 3; ++i)
                {
                  helmholtz_data.lte_table[ht.L.property_index (ht.L.sigma_idx, i, j)]
                      = Sigma (helmholtz_data.rho_grid[i], helmholtz_data.T_grid[j]);
                }
            }
          Analytic (LTEHelmholtzGas (physics, layout, ht), helmholtz_data, true, csv);
        }
      std::cout << "Electrical conductivity checks passed\n";
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what () << '\n';
      return 1;
    }
  return 0;
}
