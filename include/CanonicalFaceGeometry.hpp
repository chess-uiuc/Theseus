// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include "mfem.hpp"
#include <cmath>
#include <limits>

namespace Theseus
{
  // Conforming tensor faces trace the volume Lobatto grid. Face orientation
  // maps can perturb those coordinates by rounding during reflection.
  inline mfem::IntegrationPoint CanonicalTensorFacePoint(
      const mfem::IntegrationPoint &mapped_point,
      const mfem::IntegrationRule &nodes, int dimension)
  {
    mfem::IntegrationPoint canonical_point = mapped_point;
    mfem::real_t *coordinates[] = {
      &canonical_point.x, &canonical_point.y, &canonical_point.z};
    for (int direction = 0; direction < dimension; ++direction)
      {
        const mfem::real_t mapped_coordinate = *coordinates[direction];
        mfem::real_t closest_coordinate = nodes.IntPoint(0).x;
        mfem::real_t distance = std::abs(mapped_coordinate - closest_coordinate);
        for (int node = 1; node < nodes.GetNPoints(); ++node)
          {
            const mfem::real_t candidate = nodes.IntPoint(node).x;
            const mfem::real_t candidate_distance = std::abs(mapped_coordinate - candidate);
            if (candidate_distance < distance)
              {
                closest_coordinate = candidate;
                distance = candidate_distance;
              }
          }
        MFEM_VERIFY(distance <= 64 * std::numeric_limits<mfem::real_t>::epsilon(),
                    "Conforming face point does not trace the tensor Lobatto grid");
        *coordinates[direction] = closest_coordinate;
      }
    return canonical_point;
  }

  inline mfem::real_t CanonicalElementFaceJacobian(
      mfem::ElementTransformation &transformation,
      const mfem::IntegrationPoint &mapped_point,
      const mfem::IntegrationRule &nodes, int dimension)
  {
    const auto canonical_point = CanonicalTensorFacePoint(mapped_point, nodes, dimension);
    transformation.SetIntPoint(&canonical_point);
    const mfem::real_t jacobian = transformation.Weight();
    // Do not leave a transformation pointing into this function's stack.
    transformation.SetIntPoint(&mapped_point);
    return jacobian;
  }
}
