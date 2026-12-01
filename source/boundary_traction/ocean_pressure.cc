// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------


#include <aspect/boundary_traction/ocean_pressure.h>
#include <aspect/gravity_model/interface.h>
#include <aspect/material_model/interface.h>

#include <deal.II/fe/fe_values.h>


namespace aspect
{
  namespace BoundaryTraction
  {
    template <int dim>
    Tensor<1,dim>
    OceanPressure<dim>::
    boundary_traction (const types::boundary_id,
                       const Point<dim> &position,
                       const Tensor<1,dim> &normal_vector) const
    {
      const Tensor<1,dim> gravity = this->get_gravity_model().gravity_vector(position);
      const double gravity_norm = gravity.norm();
      AssertThrow (gravity_norm > 0.0,
                   ExcMessage("The `ocean pressure' boundary traction model needs a "
                              "nonzero gravity to define the hydrostatic pressure."));

      // Height measured against the direction of gravity.
      const double height = -(gravity / gravity_norm) * position;

      const double pressure = reference_pressure
                              + fluid_density * gravity_norm * (reference_height - height);

      return -pressure * normal_vector;
    }



    template <int dim>
    void
    OceanPressure<dim>::update ()
    {
      if (isostatic_reference_height && !have_isostatic_reference_height)
        {
          reference_height = compute_isostatic_reference_height();
          have_isostatic_reference_height = true;
          this->get_pcout() << "   Ocean pressure: isostatic reference height "
                            << reference_height << " m" << std::endl;
        }
    }



    template <int dim>
    double
    OceanPressure<dim>::compute_isostatic_reference_height () const
    {
      // The boundaries this plugin is used for.
      std::set<types::boundary_id> boundary_ids;
      {
        const auto &manager = this->get_boundary_traction_manager();
        const std::vector<types::boundary_id> &indicators = manager.get_active_plugin_boundary_indicators();
        unsigned int k = 0;
        for (const auto &plugin : manager.get_active_plugins())
          {
            if (plugin.get() == this)
              boundary_ids.insert (indicators[k]);
            ++k;
          }
      }

      // The upward force of the fluid pressure
      // p = p_ref + rho_f |g| (z_ref - z) on the domain is
      // int p (n.g_hat) ds, with n the outward normal and g_hat the
      // direction of gravity. Setting it equal to the weight of the domain,
      // W = int rho |g| dV, gives
      //   z_ref = (W - p_ref N + Z) / A
      // with N = int (n.g_hat) ds, A = int rho_f |g| (n.g_hat) ds and
      // Z = int rho_f |g| z (n.g_hat) ds.
      const Quadrature<dim> &quadrature = this->introspection().quadratures.velocities;
      const Quadrature<dim-1> &face_quadrature = this->introspection().face_quadratures.velocities;
      FEValues<dim> fe_values (this->get_mapping(), this->get_fe(), quadrature,
                               update_values | update_gradients | update_quadrature_points | update_JxW_values);
      FEFaceValues<dim> fe_face_values (this->get_mapping(), this->get_fe(), face_quadrature,
                                        update_quadrature_points | update_normal_vectors | update_JxW_values);

      MaterialModel::MaterialModelInputs<dim> in (quadrature.size(), this->n_compositional_fields());
      MaterialModel::MaterialModelOutputs<dim> out (quadrature.size(), this->n_compositional_fields());
      in.requested_properties = MaterialModel::MaterialProperties::density;

      double local_integrals[4] = {0., 0., 0., 0.}; // W, N, A, Z
      for (const auto &cell : this->get_dof_handler().active_cell_iterators())
        if (cell->is_locally_owned())
          {
            fe_values.reinit (cell);
            in.reinit (fe_values, cell, this->introspection(), this->get_solution());
            this->get_material_model().evaluate (in, out);
            for (unsigned int q=0; q<quadrature.size(); ++q)
              local_integrals[0] += out.densities[q]
                                    * this->get_gravity_model().gravity_vector(fe_values.quadrature_point(q)).norm()
                                    * fe_values.JxW(q);

            for (const unsigned int face_no : cell->face_indices())
              if (cell->face(face_no)->at_boundary()
                  && boundary_ids.find(cell->face(face_no)->boundary_id()) != boundary_ids.end())
                {
                  fe_face_values.reinit (cell, face_no);
                  for (unsigned int q=0; q<face_quadrature.size(); ++q)
                    {
                      const Tensor<1,dim> gravity = this->get_gravity_model().gravity_vector(fe_face_values.quadrature_point(q));
                      const double g_norm = gravity.norm();
                      if (g_norm == 0.0)
                        continue;
                      const Tensor<1,dim> g_hat = gravity / g_norm;
                      const double height = -g_hat * fe_face_values.quadrature_point(q);
                      const double n_dot_g = fe_face_values.normal_vector(q) * g_hat;
                      local_integrals[1] += n_dot_g * fe_face_values.JxW(q);
                      local_integrals[2] += fluid_density * g_norm * n_dot_g * fe_face_values.JxW(q);
                      local_integrals[3] += fluid_density * g_norm * height * n_dot_g * fe_face_values.JxW(q);
                    }
                }
          }

      double integrals[4];
      Utilities::MPI::sum (ArrayView<const double>(local_integrals, 4),
                           this->get_mpi_communicator(),
                           ArrayView<double>(integrals, 4));

      AssertThrow (integrals[2] > 0.0,
                   ExcMessage ("The `ocean pressure' boundary traction model can only "
                               "compute an isostatic reference height if the boundaries it "
                               "is used for face along gravity, i.e. are at the bottom "
                               "of the domain."));

      return (integrals[0] - reference_pressure * integrals[1] + integrals[3]) / integrals[2];
    }



    template <int dim>
    void
    OceanPressure<dim>::declare_parameters (ParameterHandler &prm)
    {
      prm.enter_subsection ("Boundary traction model");
      {
        prm.enter_subsection ("Ocean pressure");
        {
          prm.declare_entry ("Fluid density", "1000.",
                             Patterns::Double (0.),
                             "The density of the fluid on the other side of the "
                             "boundary. Units: \\si{\\kilogram\\per\\meter\\cubed}.");
          prm.declare_entry ("Reference height", "0.",
                             Patterns::Double (),
                             "The height, measured against the direction of gravity, "
                             "at which the fluid pressure is the reference pressure. "
                             "This is the $y$ (2d) or $z$ (3d) coordinate in a box "
                             "with vertical gravity, and the radius for radial "
                             "gravity. Units: \\si{\\meter}.");
          prm.declare_entry ("Reference pressure", "0.",
                             Patterns::Double (),
                             "The fluid pressure at the reference height. "
                             "Units: \\si{\\pascal}.");
          prm.declare_entry ("Use isostatic reference height", "false",
                             Patterns::Bool (),
                             "Whether to compute the reference height instead of using "
                             "the value of `Reference height', such that the upward force "
                             "of the fluid pressure on the boundary equals the weight of "
                             "the domain: the fluid floats the domain in isostatic "
                             "balance. This assumes a vertical gravity and that no other "
                             "boundary carries any of the weight of the domain (for "
                             "example a free surface on top and free slip side walls). "
                             "The reference height is computed at the start of the model "
                             "run, and again when it is resumed from a checkpoint, and "
                             "then stays fixed. Since the Stokes equations are a force "
                             "balance, the mean fluid pressure on the boundary then "
                             "carries the weight of the domain at all times: there is no "
                             "mean overpressure.");
        }
        prm.leave_subsection ();
      }
      prm.leave_subsection ();
    }



    template <int dim>
    void
    OceanPressure<dim>::parse_parameters (ParameterHandler &prm)
    {
      prm.enter_subsection ("Boundary traction model");
      {
        prm.enter_subsection ("Ocean pressure");
        {
          fluid_density = prm.get_double ("Fluid density");
          reference_height = prm.get_double ("Reference height");
          reference_pressure = prm.get_double ("Reference pressure");
          isostatic_reference_height = prm.get_bool ("Use isostatic reference height");
          have_isostatic_reference_height = false;
        }
        prm.leave_subsection ();
      }
      prm.leave_subsection ();
    }
  }
}

// explicit instantiations
namespace aspect
{
  namespace BoundaryTraction
  {
    ASPECT_REGISTER_BOUNDARY_TRACTION_MODEL(OceanPressure,
                                            "ocean pressure",
                                            "The traction exerted by a fluid in hydrostatic "
                                            "equilibrium on the other side of the boundary, for "
                                            "example an ocean below an ice shell: the traction is "
                                            "$-p \\mathbf n$, normal to the deformed boundary, with "
                                            "$p = p_\\text{ref} + \\rho_f |\\mathbf g| (z_\\text{ref} - z)$, "
                                            "where $z = -\\hat{\\mathbf g} \\cdot \\mathbf x$ is the "
                                            "height measured against the direction of gravity. Where "
                                            "the boundary is deflected downward, the fluid pressure is "
                                            "larger. Together with a deforming boundary (for example "
                                            "the `stefan' or `free surface' mesh deformation plugins), "
                                            "this lets the boundary find its isostatic position, and "
                                            "the density difference between the fluid and the "
                                            "material above it resists topography on the boundary.")
  }
}
