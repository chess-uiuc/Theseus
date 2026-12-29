// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include <algorithm>
#include <memory>
#include <mfem.hpp>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace Theseus::Coupling
{
/** Own a fixed geometric root and fluid/EM domains without repartitioning.
    Create is collective. The selected domain must be connected (MFEM requirement).
    Parent and child must not be refined, moved or repartitioned afterward.
    The root may contain straight or curved triangles/quads; fluid cells must be quads. */
class SharedFluidMesh : public std::enable_shared_from_this<SharedFluidMesh>
{
  std::shared_ptr<mfem::ParMesh> parent;
  std::unique_ptr<mfem::ParSubMesh> em;
  mfem::ParSubMesh fluid;

  static void
  Require (MPI_Comm comm, bool valid, const char *message)
  {
    int local = valid, global = 0;
    MPI_Allreduce (&local, &global, 1, MPI_INT, MPI_MIN, comm);
    if (!global)
      {
        throw std::invalid_argument (message);
      }
  }

  static void
  SameOnRanks (MPI_Comm comm, const std::string &value, const char *message)
  {
    int rank = 0;
    MPI_Comm_rank (comm, &rank);
    int size = static_cast<int> (value.size ());
    MPI_Bcast (&size, 1, MPI_INT, 0, comm);
    std::string reference (size, '\0');
    if (rank == 0)
      {
        reference = value;
      }
    MPI_Bcast (reference.data (), size, MPI_CHAR, 0, comm);
    Require (comm, reference == value, message);
  }

  static void
  CopyNames (const mfem::AttributeSets &from, const mfem::Array<int> &present,
             mfem::AttributeSets &to)
  {
    for (const auto &name : from.GetAttributeSetNames ())
      {
        mfem::Array<int> selected;
        for (int attribute : from.GetAttributeSet (name))
          {
            if (present.Find (attribute) >= 0)
              {
                selected.Append (attribute);
              }
          }
        if (selected.Size ())
          {
            to.SetAttributeSet (name, selected);
          }
      }
  }

  static void
  DescribeNames (const mfem::AttributeSets &sets, std::ostream &out)
  {
    for (const auto &name : sets.GetAttributeSetNames ())
      {
        out << name.size () << ':' << name << ':';
        const auto &attributes = sets.GetAttributeSet (name);
        out << attributes.Size () << ':';
        for (int attribute : attributes)
          {
            out << attribute << ',';
          }
        out << ';';
      }
    out << '|';
  }

  SharedFluidMesh (std::shared_ptr<mfem::ParMesh> mesh, const mfem::Array<int> &attributes,
                   const std::string &cut_boundary_name, const mfem::Array<int> &em_attributes)
      : parent (std::move (mesh)), fluid (mfem::ParSubMesh::CreateFromDomain (*parent, attributes))
  {
    if (em_attributes.Size ())
      {
        em = std::make_unique<mfem::ParSubMesh> (
            mfem::ParSubMesh::CreateFromDomain (*parent, em_attributes));
        CopyNames (parent->attribute_sets, em->attributes, em->attribute_sets);
        CopyNames (parent->bdr_attribute_sets, em->bdr_attributes, em->bdr_attribute_sets);
      }
    CopyNames (parent->attribute_sets, fluid.attributes, fluid.attribute_sets);
    CopyNames (parent->bdr_attribute_sets, fluid.bdr_attributes, fluid.bdr_attribute_sets);
    mfem::Array<int> cuts;
    for (int attribute : fluid.bdr_attributes)
      {
        if (parent->bdr_attributes.Find (attribute) < 0)
          {
            cuts.Append (attribute);
          }
      }
    Require (parent->GetComm (), !cuts.Size () || !cut_boundary_name.empty (),
             "New fluid cut boundaries require an explicit boundary name");
    if (cuts.Size ())
      {
        if (!fluid.bdr_attribute_sets.AttributeSetExists (cut_boundary_name))
          {
            fluid.bdr_attribute_sets.CreateAttributeSet (cut_boundary_name);
          }
        fluid.bdr_attribute_sets.AddToAttributeSet (cut_boundary_name, cuts);
      }
    std::ostringstream names;
    DescribeNames (fluid.attribute_sets, names);
    DescribeNames (fluid.bdr_attribute_sets, names);
    SameOnRanks (parent->GetComm (), names.str (), "Fluid mesh names differ across ranks");
  }

public:
  SharedFluidMesh (const SharedFluidMesh &) = delete;
  SharedFluidMesh &operator= (const SharedFluidMesh &) = delete;

  static std::shared_ptr<SharedFluidMesh>
  Create (std::shared_ptr<mfem::ParMesh> mesh, std::vector<int> fluid_attributes,
          const std::string &cut_boundary_name = {}, std::vector<int> em_attributes = {})
  {
    if (!mesh)
      {
        throw std::invalid_argument ("Shared fluid mesh needs a parent mesh");
      }
    const auto comm = mesh->GetComm ();
    std::sort (fluid_attributes.begin (), fluid_attributes.end ());
    fluid_attributes.erase (std::unique (fluid_attributes.begin (), fluid_attributes.end ()),
                            fluid_attributes.end ());
    bool supported = mesh->Dimension () == 2 && mesh->SpaceDimension () == 2
                     && !mesh->Nonconforming () && mesh->bdr_attributes.Size () > 0;
    for (int e = 0; e < mesh->GetNE (); ++e)
      {
        const auto geometry = mesh->GetElementBaseGeometry (e);
        const bool fluid_cell = std::binary_search (
            fluid_attributes.begin (), fluid_attributes.end (), mesh->GetAttribute (e));
        supported = supported
                    && (geometry == mfem::Geometry::SQUARE
                        || (!fluid_cell && geometry == mfem::Geometry::TRIANGLE));
      }
    Require (comm, supported,
             "Shared fluid mesh requires conforming vertex-defined or curved 2-D triangles/quads, "
             "quadrilateral fluid cells "
             "and boundaries");
    bool valid = !fluid_attributes.empty ();
    std::ostringstream selection;
    for (int attribute : fluid_attributes)
      {
        valid = valid && attribute > 0 && mesh->attributes.Find (attribute) >= 0;
        selection << attribute << ',';
      }
    Require (comm, valid, "Fluid attributes must exist in the geometric root");
    SameOnRanks (comm, selection.str (), "Fluid attributes differ across ranks");
    SameOnRanks (comm, cut_boundary_name, "Fluid cut boundary name differs across ranks");
    std::sort (em_attributes.begin (), em_attributes.end ());
    em_attributes.erase (std::unique (em_attributes.begin (), em_attributes.end ()),
                         em_attributes.end ());
    std::ostringstream em_selection;
    valid = true;
    bool overlap = em_attributes.empty ();
    for (int attribute : em_attributes)
      {
        valid = valid && attribute > 0 && mesh->attributes.Find (attribute) >= 0;
        overlap
            = overlap
              || std::binary_search (fluid_attributes.begin (), fluid_attributes.end (), attribute);
        em_selection << attribute << ',';
      }
    Require (comm, valid && overlap,
             "EM attributes must exist in the root and overlap the fluid domain");
    SameOnRanks (comm, em_selection.str (), "EM attributes differ across ranks");
    mfem::Array<int> selected_em (static_cast<int> (em_attributes.size ()));
    for (int i = 0; i < selected_em.Size (); ++i)
      {
        selected_em[i] = em_attributes[i];
      }
    mfem::Array<int> attributes (static_cast<int> (fluid_attributes.size ()));
    for (int i = 0; i < attributes.Size (); ++i)
      {
        attributes[i] = fluid_attributes[i];
      }
    return std::shared_ptr<SharedFluidMesh> (
        new SharedFluidMesh (std::move (mesh), attributes, cut_boundary_name, selected_em));
  }

  mfem::ParMesh &
  Parent () const
  {
    return *parent;
  }
  // Parent is the geometric root; EM is the actual solver domain.
  mfem::ParMesh &
  EM () const
  {
    return em ? static_cast<mfem::ParMesh &> (*em) : *parent;
  }
  mfem::ParSubMesh &
  Fluid ()
  {
    return fluid;
  }
  // Aliasing ownership keeps both meshes alive even after the startup owner is released.
  std::shared_ptr<mfem::ParMesh>
  FluidMesh ()
  {
    return std::shared_ptr<mfem::ParMesh> (shared_from_this (), &fluid);
  }
};
}
