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
#include <aspect/geometry_model/interface.h>
#include <aspect/material_model/interface.h>
#include <aspect/mesh_deformation/interface.h>
#include <aspect/mesh_deformation/stefan.h>
#include <aspect/simulator_signals.h>
#include <aspect/simulator/assemblers/interface.h>

#include <deal.II/fe/fe_values.h>


namespace aspect
{
  namespace BoundaryTraction
  {
    namespace
    {
      /**
       * An assembler that adds the change of the overpressure of a closed
       * ocean with the normal velocity on the boundary to the Stokes
       * system; see the documentation of the OceanPressure class.
       */
      template <int dim>
      class OceanOverpressureAssembler : public Assemblers::Interface<dim>,
        public SimulatorAccess<dim>
      {
        public:
          explicit OceanOverpressureAssembler (const OceanPressure<dim> &ocean_plugin)
            :
            ocean_plugin (ocean_plugin)
          {}

          void
          execute (internal::Assembly::Scratch::ScratchBase<dim>   &scratch,
                   internal::Assembly::CopyData::CopyDataBase<dim> &data) const override
          {
            ocean_plugin.assemble_overpressure_linearization (scratch, data);
          }

        private:
          const OceanPressure<dim> &ocean_plugin;
      };
    }



    template <int dim>
    OceanPressure<dim>::OceanPressure ()
      :
      have_isostatic_reference_height (false),
      overpressure (0.),
      old_overpressure (0.),
      overpressure_stiffness (0.),
      ocean_volume (0.),
      boundary_area (0.),
      mean_boundary_height (0.),
      frozen_volume (0.),
      frozen_mass (0.),
      old_frozen_volume_rate (0.),
      old_frozen_mass_rate (0.),
      have_old_frozen_rates (false),
      overpressure_slope (0.),
      last_solve_overpressure (0.),
      have_last_solve_overpressure (false),
      previous_pair_overpressure (0.),
      previous_pair_flux (0.),
      have_previous_pair (false),
      stabilization_mean_normal_velocity (0.),
      current_timestep_number (numbers::invalid_unsigned_int),
      current_timestep_size (0.),
      state_reported (true)
    {}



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
                              + fluid_density * gravity_norm * (reference_height - height)
                              + overpressure;

      return -pressure * normal_vector;
    }



    template <int dim>
    void
    OceanPressure<dim>::initialize ()
    {
      if (!closed_ocean && !recompute_isostatic_reference_height)
        return;

      AssertThrow (!closed_ocean || !this->get_parameters().resume_computation,
                   ExcMessage ("The overpressure of a closed ocean in the `ocean pressure' "
                               "boundary traction model is not stored in checkpoints, so a "
                               "model with a closed ocean cannot be resumed."));

      // The boundary moves at the start of each time step, and again in
      // each coupling iteration of an implicit mesh deformation plugin.
      this->get_signals().post_mesh_deformation.connect(
        [this](const SimulatorAccess<dim> &)
      {
        update_ocean_state (false);
      });

      if (closed_ocean)
        {
          // The freezing rate depends on the temperature at the end of the
          // time step: update the overpressure after each temperature solve,
          // which in the iterated nonlinear solver schemes comes right
          // before the Stokes solve.
          this->get_signals().post_advection_solver.connect(
            [this](const SimulatorAccess<dim> &,
                   const bool solved_temperature_field,
                   const unsigned int,
                   const SolverControl &)
          {
            if (solved_temperature_field)
              update_ocean_state (true);
          });

          // A new nonlinear solve (a new time step or a coupling iteration
          // of the mesh deformation) starts from the extrapolated velocity:
          // forget the pairs of the previous one.
          this->get_signals().pre_nonlinear_solver.connect(
            [this](const SimulatorAccess<dim> &)
          {
            have_last_solve_overpressure = false;
            have_previous_pair = false;
          });

          // Report the state after each nonlinear solve. That signal is not
          // triggered if the nonlinear solver did not converge, so update()
          // reports the state of such a time step when the next one starts.
          this->get_signals().post_nonlinear_solver.connect(
            [this](const SolverControl &)
          {
            report_ocean_state ();
          });

          this->get_signals().set_assemblers.connect(
            [this](const SimulatorAccess<dim> &,
                   aspect::Assemblers::Manager<dim> &assemblers)
          {
            assemblers.stokes_system.push_back(
              std::make_unique<OceanOverpressureAssembler<dim>> (*this));
            assemblers.stokes_system_assembler_on_boundary_face_properties.needed_update_flags |=
              (update_values | update_quadrature_points |
               update_normal_vectors | update_JxW_values);
          });
        }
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

      if (closed_ocean)
        {
          // Accept the state of the previous time step if it was completed
          // (a repeated time step has the same number).
          const unsigned int timestep_number = this->get_timestep_number();
          if (timestep_number != current_timestep_number)
            {
              if (current_timestep_number != numbers::invalid_unsigned_int
                  && current_timestep_number + 1 == timestep_number)
                {
                  if (!state_reported)
                    report_ocean_state ();
                  old_overpressure = overpressure;
                  if (current_timestep_size > 0.0)
                    {
                      old_frozen_volume_rate = frozen_volume / current_timestep_size;
                      old_frozen_mass_rate = frozen_mass / current_timestep_size;
                      have_old_frozen_rates = true;
                    }
                }
              current_timestep_number = timestep_number;
            }
        }

      if (closed_ocean || recompute_isostatic_reference_height)
        update_ocean_state (false);
    }



    template <int dim>
    std::set<types::boundary_id>
    OceanPressure<dim>::get_ocean_boundary_ids () const
    {
      std::set<types::boundary_id> boundary_ids;
      const auto &manager = this->get_boundary_traction_manager();
      const std::vector<types::boundary_id> &indicators = manager.get_active_plugin_boundary_indicators();
      unsigned int k = 0;
      for (const auto &plugin : manager.get_active_plugins())
        {
          if (plugin.get() == this)
            boundary_ids.insert (indicators[k]);
          ++k;
        }
      return boundary_ids;
    }



    template <int dim>
    void
    OceanPressure<dim>::report_ocean_state ()
    {
      this->get_pcout() << "   Ocean pressure at the end of time step " << current_timestep_number
                        << ": overpressure " << overpressure
                        << " Pa, ocean volume " << ocean_volume
                        << " m^" << (spherical_closed_ocean ? 3 : dim)
                        << ", mean boundary height " << mean_boundary_height
                        << " m, frozen volume in this time step " << frozen_volume
                        << " m^" << (spherical_closed_ocean ? 3 : dim)
                        << ", reference height " << reference_height
                        << " m" << std::endl;
      state_reported = true;
    }



    template <int dim>
    void
    OceanPressure<dim>::update_ocean_state (const bool after_temperature_solve)
    {
      if (recompute_isostatic_reference_height)
        reference_height = compute_isostatic_reference_height();

      if (!closed_ocean)
        return;

      // Geometry of the ocean and the normal velocity on the boundary:
      // the area A and the mean height of the boundary, the volume V of the
      // ocean between the boundary and the ocean floor (the sum of the
      // volumes of the columns below each piece of the boundary, radial
      // columns in spherical geometries and vertical ones otherwise), and
      // the integral of u*.n over the boundary.
      //
      // For a spherical ocean in a 2d model, the boundary is a great circle
      // arc of a sphere: a piece ds of it at radius r stands for the area
      // r ds dphi of the sphere, and the column below it for a cone. All
      // integrals then carry the weight r, and the ocean dimension is 3. The
      // integrals are scaled by 4 pi / Theta, with Theta the angle the
      // boundary spans, so they are those of the whole sphere.
      const std::set<types::boundary_id> boundary_ids = get_ocean_boundary_ids();
      const bool spherical = (this->get_geometry_model().natural_coordinate_system()
                              == Utilities::Coordinates::spherical);
      AssertThrow (!spherical_closed_ocean || spherical,
                   ExcMessage ("`Use spherical closed ocean' in the `ocean pressure' boundary "
                               "traction model requires a geometry whose natural coordinate "
                               "system is spherical."));
      const unsigned int ocean_dim = (spherical_closed_ocean ? 3 : dim);

      const Quadrature<dim-1> &face_quadrature = this->introspection().face_quadratures.velocities;
      FEFaceValues<dim> fe_face_values (this->get_mapping(), this->get_fe(), face_quadrature,
                                        update_values | update_quadrature_points |
                                        update_normal_vectors | update_JxW_values);
      std::vector<Tensor<1,dim>> velocities (face_quadrature.size());

      double local_integrals[5] = {0., 0., 0., 0., 0.}; // A, int h ds, V, int u.n ds, Theta
      for (const auto &cell : this->get_dof_handler().active_cell_iterators())
        if (cell->is_locally_owned() && cell->at_boundary())
          for (const unsigned int face_no : cell->face_indices())
            if (cell->face(face_no)->at_boundary()
                && boundary_ids.find(cell->face(face_no)->boundary_id()) != boundary_ids.end())
              {
                fe_face_values.reinit (cell, face_no);
                fe_face_values[this->introspection().extractors.velocities]
                .get_function_values (this->get_current_linearization_point(), velocities);
                for (unsigned int q=0; q<face_quadrature.size(); ++q)
                  {
                    const Tensor<1,dim> gravity = this->get_gravity_model().gravity_vector(fe_face_values.quadrature_point(q));
                    const double g_norm = gravity.norm();
                    AssertThrow (g_norm > 0.0,
                                 ExcMessage("The `ocean pressure' boundary traction model needs a "
                                            "nonzero gravity to define the ocean."));
                    const Tensor<1,dim> g_hat = gravity / g_norm;
                    const double height = -g_hat * fe_face_values.quadrature_point(q);
                    const double n_dot_g = fe_face_values.normal_vector(q) * g_hat;
                    const double column_volume = (spherical
                                                  ?
                                                  (std::pow(height, ocean_dim) - std::pow(ocean_floor_height, ocean_dim))
                                                  / (ocean_dim * std::pow(height, ocean_dim-1))
                                                  :
                                                  height - ocean_floor_height);
                    const double JxW = (spherical_closed_ocean ? height : 1.0) * fe_face_values.JxW(q);

                    local_integrals[0] += JxW;
                    local_integrals[1] += height * JxW;
                    local_integrals[2] += column_volume * n_dot_g * JxW;
                    local_integrals[3] += (velocities[q] * fe_face_values.normal_vector(q)) * JxW;
                    if (spherical_closed_ocean)
                      local_integrals[4] += n_dot_g / height * fe_face_values.JxW(q);
                  }
              }

      double integrals[5];
      Utilities::MPI::sum (ArrayView<const double>(local_integrals, 5),
                           this->get_mpi_communicator(),
                           ArrayView<double>(integrals, 5));

      // The mean height of the boundaries with free surface stabilization,
      // whose normal velocity in a uniform expansion is computed below.
      double stabilized_boundary_height = 0.0;
      if (exclude_uniform_expansion_from_stabilization)
        {
          const std::set<types::boundary_id> stabilized_boundary_ids
            = this->get_mesh_deformation_handler().get_boundary_indicators_requiring_stabilization();
          double local_flux[2] = {0., 0.};
          for (const auto &cell : this->get_dof_handler().active_cell_iterators())
            if (cell->is_locally_owned() && cell->at_boundary())
              for (const unsigned int face_no : cell->face_indices())
                if (cell->face(face_no)->at_boundary()
                    && stabilized_boundary_ids.find(cell->face(face_no)->boundary_id()) != stabilized_boundary_ids.end())
                  {
                    fe_face_values.reinit (cell, face_no);
                    for (unsigned int q=0; q<face_quadrature.size(); ++q)
                      {
                        const Tensor<1,dim> gravity = this->get_gravity_model().gravity_vector(fe_face_values.quadrature_point(q));
                        local_flux[0] += -(gravity / gravity.norm()) * fe_face_values.quadrature_point(q) * fe_face_values.JxW(q);
                        local_flux[1] += fe_face_values.JxW(q);
                      }
                  }
          double flux[2];
          Utilities::MPI::sum (ArrayView<const double>(local_flux, 2),
                               this->get_mpi_communicator(),
                               ArrayView<double>(flux, 2));
          AssertThrow (flux[1] > 0.0,
                       ExcMessage ("`Exclude uniform expansion from free surface stabilization' in "
                                   "the `ocean pressure' boundary traction model needs a boundary "
                                   "with free surface stabilization."));
          stabilized_boundary_height = flux[0] / flux[1];
        }

      // Scale the integrals of a spherical ocean to the whole sphere. The
      // mean height is a ratio and does not need it.
      const double mean_height = integrals[1] / integrals[0];
      double sphere_scaling = 1.0;
      if (spherical_closed_ocean)
        {
          AssertThrow (integrals[4] > 0.0,
                       ExcMessage ("The boundary of the spherical closed ocean of the `ocean "
                                   "pressure' boundary traction model does not span a positive "
                                   "angle."));
          sphere_scaling = 4. * numbers::PI / integrals[4];
        }
      integrals[0] *= sphere_scaling;
      integrals[2] *= sphere_scaling;
      integrals[3] *= sphere_scaling;

      boundary_area = integrals[0];
      AssertThrow (boundary_area > 0.0,
                   ExcMessage ("The closed ocean of the `ocean pressure' boundary traction "
                               "model needs a boundary to act on."));
      mean_boundary_height = mean_height;
      ocean_volume = integrals[2];
      AssertThrow (ocean_volume > 0.0,
                   ExcMessage ("The volume of the closed ocean of the `ocean pressure' boundary "
                               "traction model is not positive. Is the `Ocean floor height' "
                               "below the boundary?"));

      // The volume and mass frozen onto the boundary in this time step. The
      // boundary moves over the time step by dt times its front weight c
      // times the front velocity at the end of the step, plus dt (1-c) times
      // the velocity with which it moved in the previous step (BDF2 and
      // backward Euler); the frozen volume and mass follow the same rule.
      const double dt = this->get_timestep();
      frozen_volume = 0.;
      frozen_mass = 0.;
      if (dt > 0.0
          && this->get_parameters().mesh_deformation_enabled
          && this->get_mesh_deformation_handler().template has_matching_mesh_deformation_object<MeshDeformation::Stefan<dim>>())
        {
          const MeshDeformation::Stefan<dim> &stefan =
            this->get_mesh_deformation_handler().template get_matching_mesh_deformation_object<MeshDeformation::Stefan<dim>>();
          std::function<double (const Point<dim> &)> weight;
          if (spherical_closed_ocean)
            weight = [this, sphere_scaling](const Point<dim> &position)
            {
              const Tensor<1,dim> gravity = this->get_gravity_model().gravity_vector(position);
              return sphere_scaling * (-(gravity / gravity.norm()) * position);
            };
          const std::pair<double,double> rates = stefan.compute_freezing_rates (after_temperature_solve, weight);
          const double front_weight = (have_old_frozen_rates ? stefan.get_front_weight() : 1.0);
          frozen_volume = dt * (front_weight * rates.first + (1.0 - front_weight) * old_frozen_volume_rate);
          frozen_mass = dt * (front_weight * rates.second + (1.0 - front_weight) * old_frozen_mass_rate);
        }

      // The water that froze no longer fills the ocean, while the ocean
      // gains the volume by which the boundary moved: by freezing and by
      // the motion of the material on it.
      // The overpressure that the volume balance implies for the velocity
      // u* of the current linearization point is p = p_0 + a Q*, with
      // Q* = int u*.n ds.
      const double a = dt / (ocean_compressibility * ocean_volume);
      const double p_0 = old_overpressure
                         + (frozen_volume - frozen_mass / fluid_density) / (ocean_compressibility * ocean_volume);
      const double Q = integrals[3];

      if (overpressure_coupling == OverpressureCoupling::local_stiffness)
        {
          overpressure = p_0 + a * Q;
          overpressure_stiffness = dt * boundary_area / (ocean_compressibility * ocean_volume);
        }
      else
        {
          // Quasi-Newton: the Stokes solve sees a fixed overpressure, and
          // Q depends on it linearly with the slope dQ/dp, which is
          // estimated from the pairs (p, Q) of successive Stokes solves
          // (Q < 0, since a larger overpressure pushes the boundary away
          // from the ocean). The overpressure that satisfies the volume
          // balance, p = p_0 + a (Q* + dQ/dp (p - p*)), with p* the
          // overpressure with which u* was computed, is
          //   p = (p_0 + a (Q* - dQ/dp p*)) / (1 - a dQ/dp).
          // After a temperature solve in the iterated nonlinear solver
          // schemes, the last Stokes solve used the overpressure set after
          // the previous temperature solve of the same nonlinear solve.
          overpressure_stiffness = 0.;
          const bool have_pair = after_temperature_solve && have_last_solve_overpressure;
          const double p_star = (have_pair ? last_solve_overpressure : old_overpressure);
          if (have_pair)
            {
              if (have_previous_pair
                  && std::abs(p_star - previous_pair_overpressure)
                  > 1e-8 * std::max(std::abs(p_star), 1.0))
                {
                  const double slope = (Q - previous_pair_flux) / (p_star - previous_pair_overpressure);
                  if (std::isfinite(slope) && slope < 0.0)
                    overpressure_slope = slope;
                }
              previous_pair_overpressure = p_star;
              previous_pair_flux = Q;
              have_previous_pair = true;
            }

          if (overpressure_slope < 0.0)
            overpressure = (p_0 + a * (Q - overpressure_slope * p_star))
                           / (1.0 - a * overpressure_slope);
          else if (have_pair)
            // The slope is not known yet: move toward the fixed point by a
            // small step, which gives a second pair to estimate it from.
            overpressure = p_star + 0.1 * (p_0 + a * Q - p_star);
          else
            overpressure = old_overpressure;

          // The mean normal velocity on the boundaries with free surface
          // stabilization in the uniform expansion that this overpressure
          // implies through the volume balance, Q = (p - p_0)/a. In a
          // uniform expansion of the domain (u_r ~ r^(1-dim) for an
          // incompressible flow in a spherical geometry, and a uniform
          // velocity otherwise), the normal velocity on the stabilized
          // boundary is -(R_b/R_s)^(dim-1) Q/A, with R_b and R_s the mean
          // heights of the ocean boundary and the stabilized boundary. It is
          // a function of the overpressure, so the quasi-Newton iteration
          // sees a consistent response; at convergence it is the actual
          // uniform expansion.
          stabilization_mean_normal_velocity = 0.0;
          if (exclude_uniform_expansion_from_stabilization && a > 0.0)
            stabilization_mean_normal_velocity = -(spherical
                                                   ?
                                                   std::pow(mean_height / stabilized_boundary_height, dim-1)
                                                   :
                                                   1.0)
                                                 * (overpressure - p_0) / a / boundary_area;

          if (after_temperature_solve)
            {
              last_solve_overpressure = overpressure;
              have_last_solve_overpressure = true;
            }
        }
      current_timestep_size = dt;
      state_reported = false;
    }



    template <int dim>
    void
    OceanPressure<dim>::assemble_overpressure_linearization (internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                                                             internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const
    {
      if (overpressure_stiffness == 0.0 && stabilization_mean_normal_velocity == 0.0)
        return;

      internal::Assembly::Scratch::StokesSystem<dim> &scratch
        = dynamic_cast<internal::Assembly::Scratch::StokesSystem<dim>&> (scratch_base);
      internal::Assembly::CopyData::StokesSystem<dim> &data
        = dynamic_cast<internal::Assembly::CopyData::StokesSystem<dim>&> (data_base);

      const typename DoFHandler<dim>::active_cell_iterator cell (&this->get_triangulation(),
                                                                 scratch.finite_element_values.get_cell()->level(),
                                                                 scratch.finite_element_values.get_cell()->index(),
                                                                 &this->get_dof_handler());
      if (!cell->at_boundary() || !cell->is_locally_owned())
        return;

      const std::set<types::boundary_id> boundary_ids = get_ocean_boundary_ids();
      const Introspection<dim> &introspection = this->introspection();
      const unsigned int n_face_q_points = scratch.face_finite_element_values.n_quadrature_points;
      const unsigned int stokes_dofs_per_cell = data.local_dof_indices.size();
      std::vector<Tensor<1,dim>> linearization_velocities (n_face_q_points);

      // Remove the normal velocity u_m of the uniform expansion that the
      // current overpressure implies (see update_ocean_state()) from the
      // free surface stabilization term
      // -theta dt rho |g| (phi_i.g_hat) (u.n) that the mesh deformation
      // handler assembles: add theta dt rho |g| (phi_i.g_hat) u_m to it,
      // i.e. subtract it from the right hand side.
      if (stabilization_mean_normal_velocity != 0.0)
        {
          const std::set<types::boundary_id> stabilized_boundary_ids
            = this->get_mesh_deformation_handler().get_boundary_indicators_requiring_stabilization();
          const double theta_dt = this->get_mesh_deformation_handler().get_free_surface_theta()
                                  * this->get_timestep();
          for (const unsigned int face_no : cell->face_indices())
            if (cell->face(face_no)->at_boundary()
                &&
                stabilized_boundary_ids.find(cell->face(face_no)->boundary_id()) != stabilized_boundary_ids.end())
              {
                scratch.face_finite_element_values.reinit (cell, face_no);
                scratch.face_material_model_inputs.reinit (scratch.face_finite_element_values,
                                                           cell,
                                                           introspection,
                                                           this->get_solution());
                scratch.face_material_model_inputs.requested_properties = MaterialModel::MaterialProperties::density;
                this->get_material_model().evaluate (scratch.face_material_model_inputs,
                                                     scratch.face_material_model_outputs);

                for (unsigned int q=0; q<n_face_q_points; ++q)
                  {
                    const Tensor<1,dim> gravity
                      = this->get_gravity_model().gravity_vector (scratch.face_finite_element_values.quadrature_point(q));
                    const double g_norm = gravity.norm();
                    if (g_norm == 0.0)
                      continue;
                    const Tensor<1,dim> g_hat = gravity / g_norm;
                    const double pressure_perturbation = scratch.face_material_model_outputs.densities[q]
                                                         * theta_dt * g_norm;
                    const double JxW = scratch.face_finite_element_values.JxW(q);

                    for (unsigned int i_stokes=0; i_stokes<stokes_dofs_per_cell; ++i_stokes)
                      {
                        const unsigned int i = introspection.stokes_dof_info[i_stokes].local_dof_index;
                        data.local_rhs(i_stokes) -= pressure_perturbation
                                                    * (scratch.face_finite_element_values[introspection.extractors.velocities].value(i, q) * g_hat)
                                                    * stabilization_mean_normal_velocity * JxW;
                      }
                  }
              }
        }

      if (overpressure_stiffness == 0.0)
        return;

      for (const unsigned int face_no : cell->face_indices())
        if (cell->face(face_no)->at_boundary()
            &&
            boundary_ids.find(cell->face(face_no)->boundary_id()) != boundary_ids.end())
          {
            scratch.face_finite_element_values.reinit (cell, face_no);
            scratch.face_finite_element_values[introspection.extractors.velocities]
            .get_function_values (this->get_current_linearization_point(), linearization_velocities);

            for (unsigned int q=0; q<n_face_q_points; ++q)
              {
                const Tensor<1,dim> normal = scratch.face_finite_element_values.normal_vector(q);
                const double JxW = scratch.face_finite_element_values.JxW(q);

                for (unsigned int i_stokes=0; i_stokes<stokes_dofs_per_cell; ++i_stokes)
                  {
                    const unsigned int i = introspection.stokes_dof_info[i_stokes].local_dof_index;
                    scratch.phi_u[i_stokes] = scratch.face_finite_element_values[introspection.extractors.velocities].value(i, q);
                  }

                // The traction -(p_ex* + S (u - u*).n) n: the term with u
                // goes into the matrix, the one with u* into the right hand
                // side.
                for (unsigned int i=0; i<stokes_dofs_per_cell; ++i)
                  {
                    const double phi_i_times_n = scratch.phi_u[i] * normal;
                    if (phi_i_times_n == 0.0)
                      continue;

                    data.local_rhs(i) += overpressure_stiffness * (linearization_velocities[q] * normal)
                                         * phi_i_times_n * JxW;

                    if (scratch.rebuild_stokes_matrix)
                      for (unsigned int j=0; j<stokes_dofs_per_cell; ++j)
                        data.local_matrix(i,j) += overpressure_stiffness * phi_i_times_n
                                                  * (scratch.phi_u[j] * normal) * JxW;
                  }
              }
          }
    }



    template <int dim>
    double
    OceanPressure<dim>::compute_isostatic_reference_height () const
    {
      const std::set<types::boundary_id> boundary_ids = get_ocean_boundary_ids();
      const bool spherical = (this->get_geometry_model().natural_coordinate_system()
                              == Utilities::Coordinates::spherical);

      // The upward force of the fluid pressure
      // p = p_ref + rho_f |g| (z_ref - z) on the domain is
      // int p (n.g_hat) ds, with n the outward normal and g_hat the
      // direction of gravity. Setting it equal to the weight of the domain,
      // W = int rho |g| dV, gives
      //   z_ref = (W - p_ref N + Z) / A
      // with N = int (n.g_hat) ds, A = int rho_f |g| (n.g_hat) ds and
      // Z = int rho_f |g| z (n.g_hat) ds.
      // In a radial column of a spherical shell, the lithostatic pressure on
      // the boundary is not the weight of the domain divided by the area of
      // the boundary, because the column widens upward (and the side walls
      // carry the difference). The weight of the column above a unit area
      // at the mean radius R_b of the boundary is the integral of
      // rho |g| (R_b/r)^(dim-1) over the domain, divided by the area, so W
      // is replaced by R_b^(dim-1) int rho |g| r^(1-dim) dV.
      const Quadrature<dim> &quadrature = this->introspection().quadratures.velocities;
      const Quadrature<dim-1> &face_quadrature = this->introspection().face_quadratures.velocities;
      FEValues<dim> fe_values (this->get_mapping(), this->get_fe(), quadrature,
                               update_values | update_gradients | update_quadrature_points | update_JxW_values);
      FEFaceValues<dim> fe_face_values (this->get_mapping(), this->get_fe(), face_quadrature,
                                        update_quadrature_points | update_normal_vectors | update_JxW_values);

      MaterialModel::MaterialModelInputs<dim> in (quadrature.size(), this->n_compositional_fields());
      MaterialModel::MaterialModelOutputs<dim> out (quadrature.size(), this->n_compositional_fields());
      in.requested_properties = MaterialModel::MaterialProperties::density;

      double local_integrals[5] = {0., 0., 0., 0., 0.}; // W, N, A, Z, int h (n.g_hat) ds
      for (const auto &cell : this->get_dof_handler().active_cell_iterators())
        if (cell->is_locally_owned())
          {
            fe_values.reinit (cell);
            in.reinit (fe_values, cell, this->introspection(), this->get_solution());
            this->get_material_model().evaluate (in, out);
            for (unsigned int q=0; q<quadrature.size(); ++q)
              {
                const Tensor<1,dim> gravity = this->get_gravity_model().gravity_vector(fe_values.quadrature_point(q));
                double weight = 1.0;
                if (spherical && gravity.norm() > 0.0)
                  weight = std::pow(-(gravity / gravity.norm()) * fe_values.quadrature_point(q), 1.0-dim);
                local_integrals[0] += out.densities[q] * gravity.norm() * weight * fe_values.JxW(q);
              }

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
                      local_integrals[4] += height * n_dot_g * fe_face_values.JxW(q);
                    }
                }
          }

      double integrals[5];
      Utilities::MPI::sum (ArrayView<const double>(local_integrals, 5),
                           this->get_mpi_communicator(),
                           ArrayView<double>(integrals, 5));

      AssertThrow (integrals[2] > 0.0,
                   ExcMessage ("The `ocean pressure' boundary traction model can only "
                               "compute an isostatic reference height if the boundaries it "
                               "is used for face along gravity, i.e. are at the bottom "
                               "of the domain."));

      double weight = integrals[0];
      if (spherical)
        weight *= std::pow(integrals[4] / integrals[1], dim-1);

      return (weight - reference_pressure * integrals[1] + integrals[3]) / integrals[2];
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
                             "the value of `Reference height', such that the mean fluid "
                             "pressure on the boundary equals the mean lithostatic "
                             "pressure there. In a box with vertical gravity, the upward "
                             "force of the fluid pressure on the boundary then equals the "
                             "weight of the domain: the fluid floats the domain in "
                             "isostatic balance. In geometries whose natural coordinate "
                             "system is spherical, the lithostatic pressure is the weight "
                             "of a radial column above a unit area of the boundary (this "
                             "is meant for a narrow radial column of a spherical shell, "
                             "for example a `chunk' with a small angular extent). This "
                             "assumes that no other boundary carries any of the weight of "
                             "the domain (for example a free surface on top and free slip "
                             "side walls). The reference height is computed at the start "
                             "of the model run, and again when it is resumed from a "
                             "checkpoint, and then stays fixed (unless `Recompute "
                             "isostatic reference height' is set). Since the Stokes "
                             "equations are a force balance, in a box the mean fluid "
                             "pressure on the boundary then carries the weight of the "
                             "domain at all times: there is no mean overpressure.");
          prm.declare_entry ("Recompute isostatic reference height", "false",
                             Patterns::Bool (),
                             "Whether to recompute the isostatic reference height (see "
                             "`Use isostatic reference height', which has to be set as "
                             "well) every time the boundary moves, instead of only at the "
                             "start of the model run. The mean fluid pressure on the "
                             "boundary then always equals the lithostatic pressure, and "
                             "the overpressure of a closed ocean (see `Use closed ocean') "
                             "is the pressure in excess of it, as in the thickening ice "
                             "shell models of Nimmo (2004) and Rudolph et al. (2022). With "
                             "a fixed reference height, the base of a thickening ice shell "
                             "moves down into the fluid, which adds the density difference "
                             "between fluid and ice times gravity times the thickening to "
                             "the pressure on the base.");
          prm.declare_entry ("Use closed ocean", "false",
                             Patterns::Bool (),
                             "Whether the fluid is a closed, compressible ocean that "
                             "pressurizes as it freezes (Manga and Wang, 2007; Rudolph et al., "
                             "2022, Cooling crusts create concomitant cryovolcanic cracks, "
                             "GRL 49, e2021GL094421). An overpressure is then added to the "
                             "hydrostatic pressure. It changes in each time step by the "
                             "volume of the ocean that the water frozen onto the boundary "
                             "no longer fills (the volume of the ice minus that of the "
                             "water it froze from), plus the volume by which the motion of "
                             "the material on the boundary shrinks the ocean, divided by "
                             "the ocean compressibility and the volume of the ocean. The "
                             "freezing is taken from the `stefan' mesh deformation plugin "
                             "if it is active (it has to move the same boundary as this "
                             "plugin), and is zero otherwise. The overpressure is treated "
                             "implicitly through a term in the Stokes system, so it "
                             "converges with the nonlinear solver. The overpressure is not "
                             "stored in checkpoints. It is printed after each nonlinear "
                             "solve.");
          prm.declare_entry ("Ocean compressibility", "4e-10",
                             Patterns::Double (0.),
                             "The compressibility of the closed ocean, $\\beta_w$. Only used "
                             "if `Use closed ocean' is set. Units: \\si{\\per\\pascal}.");
          prm.declare_entry ("Closed ocean coupling", "quasi-Newton",
                             Patterns::Selection ("quasi-Newton|local stiffness"),
                             "How the overpressure of a closed ocean is coupled with the "
                             "velocity on the boundary, on which it depends through the "
                             "volume of the ocean. Since a closed ocean is much stiffer than "
                             "a thin shell, it cannot simply be lagged by one nonlinear "
                             "iteration. `quasi-Newton': each Stokes solve uses a fixed "
                             "overpressure, and after each temperature solve of an iterated "
                             "nonlinear solver scheme the overpressure is updated by a "
                             "Newton step on the volume balance, with the change of the "
                             "flux of the velocity through the boundary with the "
                             "overpressure estimated from successive Stokes solves. `local "
                             "stiffness': the Stokes system includes the change of the "
                             "overpressure with the normal velocity, applied at each point "
                             "of the boundary. This is exact for a uniform normal velocity "
                             "(for example a narrow column with a single cell across), but "
                             "it also resists motions of the boundary that do not change "
                             "the volume of the ocean (topography), and with many cells "
                             "along the boundary the nonlinear solver then converges very "
                             "slowly.");
          prm.declare_entry ("Exclude uniform expansion from free surface stabilization", "false",
                             Patterns::Bool (),
                             "Whether to remove the mean normal velocity on the boundaries "
                             "with free surface stabilization (for example the free surface "
                             "on top of an ice shell) from the stabilization term. The "
                             "stabilization adds the change of the load on the surface that "
                             "the motion of the surface over a time step causes. A uniform "
                             "radial expansion of a shell over a closed ocean causes no such "
                             "change, but the stabilization resists it with a stiffness of "
                             "theta dt rho |g|, which then carries part of the overpressure "
                             "and makes it depend on the time step. With this option, the "
                             "normal velocity of the uniform expansion that the overpressure "
                             "implies through the volume balance of the ocean is subtracted "
                             "in the stabilization term, so that at convergence only the "
                             "deviation from a uniform expansion (the topography) is "
                             "stabilized. Only allowed with `Use closed ocean' and the "
                             "`quasi-Newton' coupling.");
          prm.declare_entry ("Use spherical closed ocean", "false",
                             Patterns::Bool (),
                             "Whether a closed ocean (see `Use closed ocean') below a 2d "
                             "model in a spherical geometry (for example a `chunk' of an "
                             "annulus) is a spherical shell instead of the cylindrical "
                             "shell the 2d geometry implies. The volume of the ocean, the "
                             "volume of the water that freezes and the volume by which the "
                             "motion of the boundary shrinks the ocean are then computed as "
                             "if the boundary were a great circle arc of a sphere, with a "
                             "uniform shell over the whole sphere, so the overpressure is "
                             "that of a spherical ocean. Everything else, including the "
                             "isostatic reference height and the stresses with which the "
                             "shell carries the overpressure, remains that of the 2d "
                             "(plane strain) model. This is meant as a step toward 3d "
                             "models. Only allowed in 2d, with a closed ocean, in a "
                             "geometry whose natural coordinate system is spherical.");
          prm.declare_entry ("Ocean floor height", "0.",
                             Patterns::Double (),
                             "The height, measured against the direction of gravity, of the "
                             "floor of the closed ocean: the radius of the rocky core in a "
                             "spherical geometry, or the $y$ (2d) or $z$ (3d) coordinate of "
                             "the ocean floor in a box. The ocean fills the space between "
                             "the floor and the boundary: radial columns in geometries whose "
                             "natural coordinate system is spherical, and vertical columns "
                             "otherwise. Only used if `Use closed ocean' is set. "
                             "Units: \\si{\\meter}.");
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
          recompute_isostatic_reference_height = prm.get_bool ("Recompute isostatic reference height");
          AssertThrow (!recompute_isostatic_reference_height || isostatic_reference_height,
                       ExcMessage ("`Recompute isostatic reference height' in the `ocean "
                                   "pressure' boundary traction model requires `Use isostatic "
                                   "reference height'."));
          closed_ocean = prm.get_bool ("Use closed ocean");
          ocean_compressibility = prm.get_double ("Ocean compressibility");
          ocean_floor_height = prm.get_double ("Ocean floor height");
          spherical_closed_ocean = prm.get_bool ("Use spherical closed ocean");
          overpressure_coupling = (prm.get ("Closed ocean coupling") == "quasi-Newton"
                                   ?
                                   OverpressureCoupling::quasi_newton
                                   :
                                   OverpressureCoupling::local_stiffness);
          exclude_uniform_expansion_from_stabilization
            = prm.get_bool ("Exclude uniform expansion from free surface stabilization");
          AssertThrow (!exclude_uniform_expansion_from_stabilization
                       || (closed_ocean && overpressure_coupling == OverpressureCoupling::quasi_newton),
                       ExcMessage ("`Exclude uniform expansion from free surface stabilization' "
                                   "in the `ocean pressure' boundary traction model requires "
                                   "`Use closed ocean' with the `quasi-Newton' coupling."));
          AssertThrow (!spherical_closed_ocean || (closed_ocean && dim == 2),
                       ExcMessage ("`Use spherical closed ocean' in the `ocean pressure' boundary "
                                   "traction model requires `Use closed ocean', and is only "
                                   "allowed in 2d (a 3d closed ocean below a spherical "
                                   "geometry is spherical already)."));
          AssertThrow (!closed_ocean || ocean_compressibility > 0.0,
                       ExcMessage ("A closed ocean in the `ocean pressure' boundary traction "
                                   "model needs a positive `Ocean compressibility'."));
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
                                            "$p = p_\\text{ref} + \\rho_f |\\mathbf g| (z_\\text{ref} - z) + p_\\text{ex}$, "
                                            "where $z = -\\hat{\\mathbf g} \\cdot \\mathbf x$ is the "
                                            "height measured against the direction of gravity. Where "
                                            "the boundary is deflected downward, the fluid pressure is "
                                            "larger. Together with a deforming boundary (for example "
                                            "the `stefan' or `free surface' mesh deformation plugins), "
                                            "this lets the boundary find its isostatic position, and "
                                            "the density difference between the fluid and the "
                                            "material above it resists topography on the boundary. "
                                            "The overpressure $p_\\text{ex}$ is zero, unless the fluid "
                                            "is a closed, compressible ocean that pressurizes as it "
                                            "freezes (`Use closed ocean'), as in Rudolph et al. (2022), "
                                            "Cooling crusts create concomitant cryovolcanic cracks, "
                                            "GRL 49, e2021GL094421.")
  }
}
