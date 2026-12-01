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
     *   p = p_\text{ref} + \rho_f |\mathbf g| (z_\text{ref} - z),
     * @f]
     * where $z = -\hat{\mathbf g} \cdot \mathbf x$ is the height measured
     * against the direction of gravity (the $y$ or $z$ coordinate in a box
     * with vertical gravity, and the radius for radial gravity).
     *
     * Where the boundary is deflected downward, the fluid pressure is
     * larger, which pushes the boundary back up if the fluid is denser
     * than the material above it.
     *
     * Optionally, the reference height $z_\text{ref}$ is computed instead
     * of prescribed, such that the fluid floats the domain in isostatic
     * balance: the upward force of the fluid pressure on the boundary
     * equals the weight of the domain. This assumes that no other boundary
     * carries any of the weight (for example a free surface on top and
     * free slip side walls) and a vertical gravity. The reference height is
     * computed at the start of the model run (and again when the run is
     * resumed from a checkpoint) and then stays fixed: the fluid is an
     * infinite reservoir in hydrostatic equilibrium. Since the Stokes
     * equations are a force balance, the mean pressure of the fluid on the
     * boundary then carries the weight of the domain at all times, i.e.
     * there is no mean overpressure.
     *
     * @ingroup BoundaryTractions
     */
    template <int dim>
    class OceanPressure : public Interface<dim>, public SimulatorAccess<dim>
    {
      public:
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
         * Compute the isostatic reference height if it is requested and
         * has not been computed yet.
         */
        void
        update () override;

      private:
        /**
         * Return the reference height for which the upward force of the
         * fluid pressure on the boundaries this plugin is used for equals
         * the weight of the domain.
         */
        double
        compute_isostatic_reference_height () const;

        double fluid_density;
        double reference_height;
        double reference_pressure;

        /**
         * Whether the reference height is computed from isostatic balance
         * instead of prescribed, and whether it has been computed.
         */
        bool isostatic_reference_height;
        bool have_isostatic_reference_height;
    };
  }
}


#endif
