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


#ifndef _aspect_boundary_traction_ocean_pressure_h
#define _aspect_boundary_traction_ocean_pressure_h

#include <aspect/boundary_traction/interface.h>
#include <aspect/simulator_access.h>
#include <aspect/simulator/assemblers/interface.h>


namespace aspect
{
  namespace BoundaryTraction
  {
    /**
     * A class that implements the traction exerted by a fluid in
     * hydrostatic equilibrium, such as an ocean below an ice shell: the
     * traction is -p n, normal to the (deformed) boundary, with the
     * hydrostatic pressure
     * @f[
     *   p = p_\text{ref} + \rho_f |\mathbf g| (z_\text{ref} - z) + p_\text{ex},
     * @f]
     * where $z = -\hat{\mathbf g} \cdot \mathbf x$ is the height measured
     * against the direction of gravity (the $y$ or $z$ coordinate in a box
     * with vertical gravity, and the radius for radial gravity), and
     * $p_\text{ex}$ is the overpressure of a closed ocean (zero unless
     * requested, see below).
     *
     * Where the boundary is deflected downward, the fluid pressure is
     * larger, which pushes the boundary back up if the fluid is denser
     * than the material above it.
     *
     * Optionally, the reference height $z_\text{ref}$ is computed instead
     * of prescribed, such that the mean fluid pressure on the boundary
     * equals the mean lithostatic pressure at the boundary: in a box with
     * vertical gravity, the upward force of the fluid pressure on the
     * boundary then equals the weight of the domain, i.e. the fluid floats
     * the domain in isostatic balance. In geometries whose natural
     * coordinate system is spherical (a radial column of a spherical shell,
     * for example a narrow chunk), the lithostatic pressure is the weight
     * of the column above a unit area of the boundary, i.e. the integral of
     * $\rho |\mathbf g| (R_b/r)^{d-1}$ over the domain divided by the area
     * of the boundary, with $R_b$ the mean radius of the boundary. This
     * assumes that no other boundary carries any of the weight (for example
     * a free surface on top and free slip side walls). The reference
     * height is computed at the start of the model run (and again when the
     * run is resumed from a checkpoint) and then stays fixed: the fluid is
     * an infinite reservoir in hydrostatic equilibrium. Since the Stokes
     * equations are a force balance, in a box the mean pressure of the
     * fluid on the boundary then carries the weight of the domain at all
     * times. Alternatively, the reference height is recomputed every time
     * the mesh moves, so that the mean fluid pressure on the boundary always
     * equals the lithostatic pressure, as in the thickening ice shell
     * models of Nimmo (2004) and Rudolph et al. (2022).
     *
     * Optionally, the fluid is a closed, compressible ocean below a
     * spherical (or flat) shell, which pressurizes as it freezes, because
     * ice is less dense than water (Manga and Wang, 2007; Rudolph et al.,
     * 2022, Cooling crusts create concomitant cryovolcanic cracks, GRL 49,
     * e2021GL094421). In each time step, the overpressure changes by
     * @f[
     *   \Delta p_\text{ex} = \frac{1}{\beta_w V}
     *   \left( \Delta V_f - \frac{\Delta M_f}{\rho_f}
     *          + \Delta t \int_\Gamma \mathbf u \cdot \mathbf n \, ds \right),
     * @f]
     * where $\beta_w$ is the compressibility of the ocean, $V$ the volume of
     * the ocean between the boundary $\Gamma$ and the ocean floor,
     * $\Delta V_f$ and $\Delta M_f$ the volume and mass of the ice that
     * froze onto the boundary during the time step (computed by the
     * `stefan' mesh deformation plugin; zero without it), and the last
     * term the volume by which the motion of the material on the boundary
     * shrinks the ocean ($\mathbf n$ is the outward normal of the domain,
     * i.e. it points into the ocean). The ocean is closed: its mass changes
     * only by freezing. In a radial column of a spherical shell with free
     * slip side walls, the overpressure is carried by the tangential (hoop)
     * stresses of the shell; in a box with vertical side walls it lifts the
     * domain instead.
     *
     * Below a 2d model in a spherical geometry (a chunk of an annulus), the
     * closed ocean can optionally be a spherical shell instead of a
     * cylindrical one: the boundary is then taken to be a great circle arc
     * of a sphere covered by a uniform shell, and the volumes above are
     * those of the whole sphere (the integrals over the boundary are
     * weighted with the radius and scaled by $4\pi/\Theta$, with $\Theta$
     * the angle the boundary spans, and $V$ is the volume of a spherical
     * shell). The rest of the model, including the stresses that carry the
     * overpressure, remains 2d (plane strain).
     *
     * The overpressure depends on the velocity on the boundary in the same
     * time step, and a closed ocean is much stiffer than a thin shell, so
     * it cannot simply be lagged by one nonlinear iteration. By default,
     * each Stokes solve uses a fixed overpressure, and between the
     * nonlinear iterations it is updated by a Newton step on the volume
     * balance above, with the change of the flux
     * $Q = \int_\Gamma \mathbf u \cdot \mathbf n \, ds$ with the
     * overpressure estimated from successive Stokes solves. Alternatively,
     * the Stokes system includes the change of the overpressure with the
     * local normal velocity on the boundary,
     * $p_\text{ex} = p_\text{ex}^* + \frac{\Delta t A}{\beta_w V}
     * (\mathbf u - \mathbf u^*) \cdot \mathbf n$, where $A$ is the area of
     * the boundary and $\mathbf u^*$ the velocity of the current
     * linearization point, with which $p_\text{ex}^*$ is computed. That
     * term vanishes when the nonlinear iterations have converged, but it
     * also resists motions of the boundary that do not change the volume
     * of the ocean, so it converges slowly unless the boundary is a single
     * cell wide.
     *
     * @ingroup BoundaryTractions
     */
    template <int dim>
    class OceanPressure : public Interface<dim>, public SimulatorAccess<dim>
    {
      public:
        OceanPressure ();

        Tensor<1,dim>
        boundary_traction (const types::boundary_id boundary_indicator,
                           const Point<dim> &position,
                           const Tensor<1,dim> &normal_vector) const override;

        static
        void
        declare_parameters (ParameterHandler &prm);

        void
        parse_parameters (ParameterHandler &prm) override;

        /**
         * Connect to the signals that update the reference height and the
         * overpressure while a time step is solved, and register the
         * assembler for the implicit overpressure.
         */
        void
        initialize () override;

        /**
         * Compute the isostatic reference height if it is requested and
         * has not been computed yet (or is recomputed every time step), and
         * for a closed ocean, accept the overpressure of the previous time
         * step.
         */
        void
        update () override;

        /**
         * Add the change of the overpressure with the normal velocity on
         * the boundary to the Stokes system of a cell. Called by the
         * assembler that initialize() registers.
         */
        void
        assemble_overpressure_linearization (internal::Assembly::Scratch::ScratchBase<dim>   &scratch,
                                             internal::Assembly::CopyData::CopyDataBase<dim> &data) const;

      private:
        /**
         * Return the boundaries this plugin is used for.
         */
        std::set<types::boundary_id>
        get_ocean_boundary_ids () const;

        /**
         * Return the reference height for which the mean fluid pressure on
         * the boundaries this plugin is used for equals the mean
         * lithostatic pressure there.
         */
        double
        compute_isostatic_reference_height () const;

        /**
         * Recompute the reference height (if it is recomputed every time
         * the mesh moves) and the overpressure of a closed ocean from the
         * current mesh and solution. If @p after_temperature_solve is true,
         * the temperature of the current time step has just been solved
         * for, and the freezing rate is computed with the consistent
         * boundary flux method if the `stefan' plugin uses it.
         */
        void
        update_ocean_state (const bool after_temperature_solve);

        /**
         * Print the overpressure and the state of the ocean to the screen.
         */
        void
        report_ocean_state ();

        double fluid_density;
        double reference_height;
        double reference_pressure;

        /**
         * Whether the reference height is computed from isostatic balance
         * instead of prescribed, whether it has been computed, and whether
         * it is recomputed every time the mesh moves.
         */
        bool isostatic_reference_height;
        bool have_isostatic_reference_height;
        bool recompute_isostatic_reference_height;

        /**
         * Parameters of a closed ocean.
         */
        bool closed_ocean;
        double ocean_compressibility;
        double ocean_floor_height;

        /**
         * Whether the closed ocean below a 2d model is a spherical shell
         * instead of a cylindrical one.
         */
        bool spherical_closed_ocean;

        /**
         * How the overpressure is coupled with the velocity on the
         * boundary.
         */
        enum class OverpressureCoupling
        {
          quasi_newton,
          local_stiffness
        } overpressure_coupling;

        /**
         * State of the quasi-Newton coupling: the estimated change of the
         * flux of the velocity through the boundary with the overpressure
         * (zero while unknown), the overpressure set for the last Stokes
         * solve of the current nonlinear solve, and the previous pair of
         * overpressure and flux.
         */
        double overpressure_slope;
        double last_solve_overpressure;
        bool have_last_solve_overpressure;
        double previous_pair_overpressure;
        double previous_pair_flux;
        bool have_previous_pair;

        /**
         * Whether to remove the uniform expansion from the free surface
         * stabilization term, and the normal velocity of the uniform
         * expansion on the stabilized boundaries that the current
         * overpressure implies (zero if not removed).
         */
        bool exclude_uniform_expansion_from_stabilization;
        double stabilization_mean_normal_velocity;

        /**
         * State of a closed ocean: the overpressure used in the current
         * Stokes solve ($p_\text{ex}^*$) and at the end of the previous time
         * step, the change of the overpressure with the normal velocity on
         * the boundary, the volume of the ocean, the area and mean height
         * of the boundary, the volume and mass frozen in the current time
         * step, and the rates with which volume and mass were frozen in the
         * previous time step.
         */
        double overpressure;
        double old_overpressure;
        double overpressure_stiffness;
        double ocean_volume;
        double boundary_area;
        double mean_boundary_height;
        double frozen_volume;
        double frozen_mass;
        double old_frozen_volume_rate;
        double old_frozen_mass_rate;
        bool have_old_frozen_rates;

        /**
         * The time step number and size that the state belongs to.
         */
        unsigned int current_timestep_number;
        double current_timestep_size;

        /**
         * Whether the current state has been printed to the screen.
         */
        bool state_reported;
    };
  }
}


#endif
