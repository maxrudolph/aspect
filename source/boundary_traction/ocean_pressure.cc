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
                        << " m^" << dim << ", mean boundary height " << mean_boundary_height
                        << " m, frozen volume in this time step " << frozen_volume
                        << " m^" << dim << ", reference height " << reference_height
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
      const std::set<types::boundary_id> boundary_ids = get_ocean_boundary_ids();
      const bool spherical = (this->get_geometry_model().natural_coordinate_system()
                              == Utilities::Coordinates::spherical);

      const Quadrature<dim-1> &face_quadrature = this->introspection().face_quadratures.velocities;
      FEFaceValues<dim> fe_face_values (this->get_mapping(), this->get_fe(), face_quadrature,
                                        update_values | update_quadrature_points |
                                        update_normal_vectors | update_JxW_values);
      std::vector<Tensor<1,dim>> velocities (face_quadrature.size());

      double local_integrals[4] = {0., 0., 0., 0.}; // A, int h ds, V, int u.n ds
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
                                                  (std::pow(height, dim) - std::pow(ocean_floor_height, dim))
                                                  / (dim * std::pow(height, dim-1))
                                                  :
                                                  height - ocean_floor_height);

                    local_integrals[0] += fe_face_values.JxW(q);
                    local_integrals[1] += height * fe_face_values.JxW(q);
                    local_integrals[2] += column_volume * n_dot_g * fe_face_values.JxW(q);
                    local_integrals[3] += (velocities[q] * fe_face_values.normal_vector(q)) * fe_face_values.JxW(q);
                  }
              }

      double integrals[4];
      Utilities::MPI::sum (ArrayView<const double>(local_integrals, 4),
                           this->get_mpi_communicator(),
                           ArrayView<double>(integrals, 4));

      boundary_area = integrals[0];
      AssertThrow (boundary_area > 0.0,
                   ExcMessage ("The closed ocean of the `ocean pressure' boundary traction "
                               "model needs a boundary to act on."));
      mean_boundary_height = integrals[1] / boundary_area;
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
          const std::pair<double,double> rates = stefan.compute_freezing_rates (after_temperature_solve);
          const double front_weight = (have_old_frozen_rates ? stefan.get_front_weight() : 1.0);
          frozen_volume = dt * (front_weight * rates.first + (1.0 - front_weight) * old_frozen_volume_rate);
          frozen_mass = dt * (front_weight * rates.second + (1.0 - front_weight) * old_frozen_mass_rate);
        }

      // The water that froze no longer fills the ocean, while the ocean
      // gains the volume by which the boundary moved: by freezing and by
      // the motion of the material on it.
      overpressure = old_overpressure
                     + (frozen_volume - frozen_mass / fluid_density + dt * integrals[3])
                     / (ocean_compressibility * ocean_volume);
      overpressure_stiffness = dt * boundary_area / (ocean_compressibility * ocean_volume);
      current_timestep_size = dt;
      state_reported = false;
    }



    template <int dim>
    void
    OceanPressure<dim>::assemble_overpressure_linearization (internal::Assembly::Scratch::ScratchBase<dim>   &scratch_base,
                                                             internal::Assembly::CopyData::CopyDataBase<dim> &data_base) const
    {
      if (overpressure_stiffness == 0.0)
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
