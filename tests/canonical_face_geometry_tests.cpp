// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "CanonicalFaceGeometry.hpp"
#include <cstring>
#include <iostream>

namespace
{
  bool Identical(mfem::real_t left, mfem::real_t right)
  {
    return std::memcmp(&left, &right, sizeof(left)) == 0;
  }
}

int main()
{
  mfem::IntegrationRules rules(0, mfem::Quadrature1D::GaussLobatto);
  int reflected_differences = 0;
  for (int degree = 2; degree <= 8; ++degree)
    {
      const auto &nodes = rules.Get(mfem::Geometry::SEGMENT, 2 * degree - 1);
      for (int node = 0; node < nodes.GetNPoints(); ++node)
        {
          const mfem::real_t x = nodes.IntPoint(node).x;
          mfem::IntegrationPoint direct, reflected;
          direct.Set2(x, 0.0);
          reflected.Set2(1.0 - (1.0 - x), 0.0);
          if (!Identical(direct.x, reflected.x))
            {
              ++reflected_differences;
            }
          const auto canonical_direct = Theseus::CanonicalTensorFacePoint(direct, nodes, 2);
          const auto canonical_reflected = Theseus::CanonicalTensorFacePoint(reflected, nodes, 2);
          if (!Identical(canonical_direct.x, canonical_reflected.x) ||
              !Identical(canonical_direct.x, x))
            {
              return 1;
            }
          for (int dimension : {1, 3})
            {
              mfem::IntegrationPoint mapped;
              mapped.Set3(reflected.x, x, 1.0);
              const auto canonical = Theseus::CanonicalTensorFacePoint(mapped, nodes, dimension);
              if (!Identical(canonical.x, x) || !Identical(canonical.y, x) ||
                  !Identical(canonical.z, 1.0))
                {
                  return 5;
                }
            }

          // A skewed bilinear cell exercises point-dependent Jacobians.
          mfem::BiLinear2DFiniteElement geometry;
          mfem::IsoparametricTransformation transformation;
          transformation.SetFE(&geometry);
          mfem::DenseMatrix points(2, 4);
          points(0,0) = 0.13;
          points(1,0) = 0.21;
          points(0,1) = 0.19;
          points(1,1) = 0.22;
          points(0,2) = 0.20;
          points(1,2) = 0.29;
          points(0,3) = 0.12;
          points(1,3) = 0.28;
          transformation.SetPointMat(points);
          const auto left = Theseus::CanonicalElementFaceJacobian(transformation, direct, nodes, 2);
          const auto right = Theseus::CanonicalElementFaceJacobian(transformation, reflected, nodes, 2);
          if (!Identical(left, right))
            {
              return 2;
            }
          if (&transformation.GetIntPoint() != &reflected)
            {
              return 3;
            }
        }
    }
  if (reflected_differences == 0)
    {
      return 4;
    }
  std::cout << "Canonical face points and Jacobians agree bitwise under reflection\n";
  return 0;
}
