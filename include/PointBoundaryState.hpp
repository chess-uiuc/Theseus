// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "GasModel.hpp"
#include "PhysicalStateConfig.hpp"
#include <fstream>
#include <sstream>

namespace Theseus
{
  /// Steady exact data at specified physical boundary quadrature points.
  /// File header: count dimension; rows: coordinates, pressure, temperature, velocity.
  inline mfem::Vector ReadPointBoundaryStates(const nlohmann::json &config,
                                              const GasModelInterface &gas)
  {
    for (const auto &entry : config.items())
      {
        if (entry.key() != "type" && entry.key() != "file" && entry.key() != "tolerance")
          {
            throw std::invalid_argument("Unsupported point-exterior-state field: " + entry.key());
          }
      }
    const double tolerance = config.value("tolerance", 1.e-12);
    if (!std::isfinite(tolerance) || tolerance <= 0.)
      {
        throw std::invalid_argument("Boundary point tolerance must be positive and finite");
      }
    std::ifstream input(config.at("file").get<std::string>());
    std::string line, extra;
    int count = 0, dimension = 0;
    std::getline(input, line);
    std::istringstream header(line);
    if (!(header >> count >> dimension) || (header >> extra) || count <= 0 ||
        dimension != gas.layout().dim || gas.layout().nequations() != dimension + 2)
      {
        throw std::invalid_argument("Point boundary header requires count and matching dimension without scalars");
      }
    const int equations = gas.layout().nequations();
    const int stride = dimension + equations;
    mfem::Vector payload(4 + count * stride);
    payload[0] = dimension; payload[1] = equations;
    payload[2] = count; payload[3] = tolerance;
    for (int row = 0; row < count; ++row)
      {
        if (!std::getline(input, line)) { throw std::invalid_argument("Missing boundary point row"); }
        std::istringstream values(line);
        const int offset = 4 + row * stride;
        for (int direction = 0; direction < dimension; ++direction)
          {
            if (!(values >> payload[offset + direction]) || !std::isfinite(payload[offset + direction]))
              { throw std::invalid_argument("Invalid boundary point coordinate"); }
          }
        double pressure = 0., temperature = 0.;
        if (!(values >> pressure >> temperature)) { throw std::invalid_argument("Missing point pressure/temperature"); }
        PhysicalStateInput physical;
        physical.thermo = PressureTemperature{pressure, temperature};
        for (int direction = 0; direction < dimension; ++direction)
          {
            double velocity = 0.;
            if (!(values >> velocity)) { throw std::invalid_argument("Missing point velocity"); }
            physical.velocity.push_back(velocity);
          }
        if (values >> extra) { throw std::invalid_argument("Extra boundary point columns"); }
        mfem::Vector state;
        gas.ConservativeFromPhysical(physical, state);
        for (int equation = 0; equation < equations; ++equation)
          {
            payload[offset + dimension + equation] = state[equation];
          }
      }
    while (std::getline(input, line))
      {
        if (line.find_first_not_of(" \t\r") != std::string::npos)
          { throw std::invalid_argument("Extra boundary point rows"); }
      }
    return payload;
  }

  inline mfem::Vector ResolvePointBoundaryState(const mfem::real_t *data,
                                                const mfem::real_t *position,
                                                int dimension, int equations)
  {
    if (int(data[0]) != dimension || int(data[1]) != equations)
      { throw std::invalid_argument("Boundary point state layout mismatch"); }
    const int count = int(data[2]);
    const int stride = dimension + equations;
    int selected = -1;
    for (int row = 0; row < count; ++row)
      {
        const int offset = 4 + row * stride;
        bool matches = true;
        for (int direction = 0; direction < dimension; ++direction)
          { matches = matches && std::abs(position[direction] - data[offset + direction]) <= data[3]; }
        if (matches)
          {
            if (selected >= 0)
              { throw std::invalid_argument("Ambiguous matching boundary points"); }
            selected = offset + dimension;
          }
      }
    if (selected < 0)
      {
        std::ostringstream message;
        message << "No exact boundary point matches (";
        for (int direction = 0; direction < dimension; ++direction)
          { message << (direction ? ", " : "") << position[direction]; }
        message << "); regenerate the table for this mesh/order";
        throw std::invalid_argument(message.str());
      }
    mfem::Vector state(equations);
    for (int equation = 0; equation < equations; ++equation) { state[equation] = data[selected + equation]; }
    return state;
  }
}
