// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "LTETable.hpp"
#include "json.hpp"
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace
{
using Json = nlohmann::json;
void
Require (bool pass, const std::string &message)
{
  if (!pass)
    {
      throw std::runtime_error (message);
    }
}
struct Properties
{
  double pressure, conductivity;
};
class EquilibriumMaterial
{
  mfem::Vector composition, mass, mole, gas_constants, temperatures, internal, diffusion;

public:
  EquilibriumMaterial ()
      : composition (plato_get_nb_comp ()), mass (plato_get_nb_species ()),
        mole (plato_get_nb_species ()), gas_constants (plato_get_nb_species ()),
        temperatures (plato_get_nb_temp ()), internal (plato_get_nb_temp ()),
        diffusion (plato_get_nb_species ())
  {
    plato_get_Ri (gas_constants.GetData ());
  }
  Properties
  Evaluate (double density, double temperature)
  {
    Require (std::isfinite (density) && density > 0 && std::isfinite (temperature)
                 && temperature > 0,
             "LTE state requires finite positive density and temperature");
    composition = 1.;
    temperatures = temperature;
    int flag = 0;
    plato_get_eq_composition_mass (&density, &temperature, composition.GetData (), mass.GetData (),
                                   &flag);
    Require (flag == 0, "PLATO equilibrium composition did not converge");
    plato_mass_to_mole_fractions (mass.GetData (), mole.GetData ());
    double mixture_constant = 0.;
    for (int i = 0; i < mass.Size (); ++i)
      {
        mixture_constant += mass[i] * gas_constants[i];
      }
    const double pressure = density * mixture_constant * temperature;
    const double number_density = density * mixture_constant / 1.380649e-23;
    double viscosity, conductivity, heavy, electron;
    plato_get_transp_coeff_comp (&number_density, mole.GetData (), temperatures.GetData (),
                                 &viscosity, &conductivity, &heavy, &electron, internal.GetData (),
                                 diffusion.GetData ());
    Require (std::isfinite (pressure) && pressure > 0 && std::isfinite (conductivity)
                 && conductivity >= 0,
             "PLATO returned invalid pressure or electrical conductivity");
    return { pressure, conductivity };
  }
};
void
SelfTest (EquilibriumMaterial &material)
{
  const Theseus::LTETable::Layout layout{ 3, 3 };
  const double rho[] = { .001, .01, .12 }, temperature[] = { 300., 5000., 11500. };
  mfem::Vector table (layout.num_properties * 9);
  double low, high;
  Theseus::LTETable::fill_table (layout, rho, temperature, table.GetData (), low, high);
  for (int j = 0; j < 3; ++j)
    for (int i = 0; i < 3; ++i)
      {
        const auto actual = material.Evaluate (rho[i], temperature[j]);
        const double pressure = table[layout.property_index (layout.P_idx, i, j)],
                     sigma = table[layout.property_index (layout.sigma_idx, i, j)];
        Require (std::abs (actual.pressure - pressure) <= 1e-10 + 1e-10 * std::abs (pressure),
                 "Snapshot pressure differs from the production LTE table builder");
        Require (std::abs (actual.conductivity - sigma) <= 1e-10 + 1e-10 * std::abs (sigma),
                 "Snapshot conductivity differs from the production LTE table builder");
      }
  for (const auto state : { std::pair<double, double>{ 0., 300. }, { .01, -1. } })
    {
      bool rejected = false;
      try
        {
          material.Evaluate (state.first, state.second);
        }
      catch (const std::runtime_error &)
        {
          rejected = true;
        }
      Require (rejected, "Invalid LTE input state was accepted");
    }
  std::cout << "Snapshot LTE material matches production table builder at all nine nodes\n";
}
}
int
main (int argc, char **argv)
{
  bool initialized = false;
  try
    {
      Require (argc == 2 || argc == 3,
               "Use px_snapshot_conductivity --self-test, or INPUT_JSON OUTPUT_JSON");
      Json data;
      if (argc == 3)
        {
          std::ifstream stream (argv[1]);
          Require (bool (stream), "Cannot read snapshot states");
          stream >> data;
          Require (data.at ("format_version") == 1, "Unsupported snapshot format");
        }
      const std::string mixture = argc == 3 ? data.at ("mixture").get<std::string> () : "air11";
      const std::string solver = "LTE_table_rhoT_(" + mixture + ")";
      plato_initialize (solver.c_str (), mixture.c_str (), "empty", "empty",
                        std::string (Theseus::BuildConfig::PlatoDBPath).c_str ());
      initialized = true;
      EquilibriumMaterial material;
      if (argc == 2)
        {
          Require (std::string (argv[1]) == "--self-test", "Unknown option");
          SelfTest (material);
        }
      else
        {
          for (auto &entry : data.at ("groups").items ())
            {
              auto &group = entry.value ();
              const auto density = group.at ("rho").get<std::vector<double>> ();
              const auto temperature = group.at ("temperature").get<std::vector<double>> ();
              Require (density.size () == temperature.size () && !density.empty (),
                       "Snapshot state arrays must have matching nonzero lengths");
              std::vector<double> pressure, conductivity;
              for (std::size_t i = 0; i < density.size (); ++i)
                {
                  try
                    {
                      const auto result = material.Evaluate (density[i], temperature[i]);
                      pressure.push_back (result.pressure);
                      conductivity.push_back (result.conductivity);
                    }
                  catch (const std::exception &error)
                    {
                      throw std::runtime_error (entry.key () + " state " + std::to_string (i) + ": "
                                                + error.what ());
                    }
                }
              group["pressure"] = pressure;
              group["conductivity"] = conductivity;
              std::cout << entry.key () << ": evaluated " << density.size () << " LTE states\n"
                        << std::flush;
            }
          data["evaluation_status"] = "PASS";
          std::ofstream stream (argv[2]);
          stream << data.dump () << '\n';
          Require (bool (stream), "Cannot write evaluated snapshot conductivity");
        }
      plato_finalize ();
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what () << '\n';
      if (initialized)
        {
          plato_finalize ();
        }
      return 1;
    }
}
