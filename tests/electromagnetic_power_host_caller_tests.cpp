// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "sources/ElectromagneticPower.hpp"
#include <iostream>
#include <stdexcept>
#include <string>

namespace
{
void
Check (bool valid, const char *message)
{
  if (!valid)
    {
      throw std::runtime_error (message);
    }
}
}

// This caller uses ordinary C++; the linked source implementation owns kernels.
int
main (int argc, char **argv)
{
  mfem::Mpi::Init (argc, argv);
  try
    {
      const std::string backend = argc > 1 ? argv[1] : "cpu";
      mfem::Device device (backend.c_str ());
      if (backend == "cuda")
        {
          Check (mfem::Device::Allows (mfem::Backend::CUDA), "CUDA backend was not selected");
        }
      Theseus::Sources::MeshView mesh;
      mesh.elements = 3;
      mesh.dofs = 2;
      mesh.equations = 4;
      mesh.dimension = 2;
      mesh.layout = Theseus::StateLayout (2, 1);
      Theseus::Sources::ElectromagneticPowerSource source;
      source.Initialize (mesh);
      for (const auto &cells : { std::vector<int>{ 2, 0 }, std::vector<int>{ 1 } })
        {
          mfem::Vector packet (cells.size () * 3 * mesh.dofs);
          mfem::Vector expected (mesh.elements * 3 * mesh.dofs);
          expected = 0.0;
          for (int cell = 0; cell < static_cast<int> (cells.size ()); ++cell)
            {
              for (int component = 0; component < 3; ++component)
                {
                  for (int node = 0; node < mesh.dofs; ++node)
                    {
                      const double value = 1 + 16 * cell + 4 * component + .25 * node;
                      packet[(cell * 3 + component) * mesh.dofs + node] = value;
                      expected[(cells[cell] * 3 + component) * mesh.dofs + node] = value;
                    }
                }
            }
          source.UpdateCompact (cells, packet);
          packet = -999.0;
          mfem::Vector rates;
          source.CopyRates (rates);
          const auto *actual = rates.HostRead ();
          for (int i = 0; i < rates.Size (); ++i)
            {
              Check (actual[i] == expected[i], "C++ caller received incorrect or borrowed source rates");
            }
          mfem::Vector rhs (mesh.elements * mesh.equations * mesh.dofs);
          rhs.UseDevice (true);
          rhs = 5.0;
          source.Add ({}, rhs.ReadWrite ());
          const auto *result = rhs.HostRead ();
          for (int cell = 0; cell < mesh.elements; ++cell)
            {
              for (int equation = 0; equation < mesh.equations; ++equation)
                {
                  const int component = equation == 0 ? -1 : equation == 3 ? 0 : equation;
                  for (int node = 0; node < mesh.dofs; ++node)
                    {
                      const double rate = component < 0 ? 0.0
                          : expected[(cell * 3 + component) * mesh.dofs + node];
                      Check (result[(cell * mesh.equations + equation) * mesh.dofs + node] == 5.0 + rate,
                             "C++ caller source application differs from the energy/force layout");
                    }
                }
            }
        }
      std::cout << "Ordinary C++ caller: compact scatter, owned rates and source application PASS\n";
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what () << '\n';
      return 1;
    }
  return 0;
}
