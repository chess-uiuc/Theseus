// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "coupling/FluxRuntimeConfig.hpp"
#include "coupling/SharedFluidMesh.hpp"
#include "flux/SharedMeshSourceProjection.hpp"
#include <iomanip>
#include <sstream>

namespace Theseus::Coupling
{
  inline flux::AxisymmetricConfiguration
  MakeFluxConfiguration (SharedFluidMesh &meshes, const FluxRuntimeConfig &input)
  {
    flux::AxisymmetricConfiguration config;
    config.order = input.order;
    config.frequency = input.frequency;
    config.coil_radius = input.coil_radius;
    config.coil_positions = input.coil_positions;
    config.absorbed_power = input.absorbed_power;
    config.relative_tolerance = input.relative_tolerance;
    config.absolute_tolerance = input.absolute_tolerance;
    config.maximum_iterations = input.maximum_iterations;
    config.power_integration = flux::PowerIntegration::TaggedElements;
    for (int attribute : meshes.Fluid ().attributes)
      {
        if (meshes.EM ().attributes.Find (attribute) >= 0)
          {
            config.plasma_attributes.push_back (attribute);
          }
      }
    return config;
  }
  inline flux::SourceProjectionOptions
  MakeFluxProjection (const FluxRuntimeConfig &input, int fluid_order)
  {
    // Q1 sigma times E_p times physical H1 B_(p+1), receiver basis and r*Jacobian.
    const long long degree = 2LL * input.order + fluid_order + 4;
    if (degree > std::numeric_limits<int>::max ())
      {
        throw std::invalid_argument (
            "Configured EM/fluid orders exceed projection quadrature range");
      }
    return { fluid_order, std::max (16, static_cast<int> (degree)) };
  }
  inline nlohmann::json
  FluxMeshIdentity (SharedFluidMesh &meshes)
  {
    std::ostringstream mesh;
    mesh << std::setprecision (17);
    meshes.Parent ().Print (mesh);
    std::vector<int> fluid_elements;
    for (int element : meshes.Fluid ().GetParentElementIDMap ())
      {
        fluid_elements.push_back (element);
      }
    nlohmann::json identity
        = { { "parent_mesh", mesh.str () }, { "fluid_elements", fluid_elements } };
    if (&meshes.EM () != &meshes.Parent ())
      {
        std::ostringstream em_mesh;
        em_mesh << std::setprecision (17);
        meshes.EM ().Print (em_mesh);
        identity["em_mesh"] = em_mesh.str ();
        const auto &em = dynamic_cast<const mfem::ParSubMesh &> (meshes.EM ());
        identity["em_elements"] = std::vector<int> (em.GetParentElementIDMap ().begin (),
                                                    em.GetParentElementIDMap ().end ());
      }
    return identity;
  }
}
