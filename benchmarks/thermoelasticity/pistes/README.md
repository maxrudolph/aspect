# A thickening ice shell on a closed, freezing ocean: comparison with PISTES

`pistes_enceladus.prm` models the Enceladus case of PISTES (Planetary Ice
Shell Thermal Evolution and Stress, https://github.com/maxrudolph/PISTES;
Rudolph, Manga, Walker and Rhoden, 2022, *Cooling crusts create concomitant
cryovolcanic cracks*, GRL 49, e2021GL094421) with failure turned off. An
initially stress-free ice shell, 2 km thick, with an outer radius of 252 km,
cools from the surface and freezes at its base onto an ocean that is closed
below by a rocky core of radius 92 km. Water expands when it freezes, so the
ocean pressurizes. The shell bulges outward, and the hoop stresses in it
grow. The model runs for 1 Myr, during which the shell thickens to about
10 km.

The model uses:

- the `thermoelastic compression` formulation with elasticity (`visco
  plastic` rheology with the Nimmo (2004) viscosity, and `simple compressible`
  thermodynamics with the new `p-T-dependent` thermal conductivity option for
  `k = 651/T`);
- a free surface on top;
- the `stefan` mesh deformation plugin for the freezing base;
- the `ocean pressure` boundary traction on the base, with
  `Use closed ocean`. In each time step, the overpressure changes by the
  volume the ocean loses to freezing (the ice volume minus the volume of the
  water it froze from), plus the volume by which the motion of the base
  shrinks the ocean, divided by the ocean compressibility and the ocean
  volume. This is the equation of Manga and Wang (2007) that PISTES uses.
  `Recompute isostatic reference height` makes the hydrostatic part of the
  ocean pressure equal the lithostatic pressure of the shell at all times,
  as in PISTES, which solves for the stresses relative to the lithostatic
  state.

The problem is spherically symmetric. The model is therefore a narrow
radial column (a `chunk` 0.02 x 0.02 degrees wide, 64 cells over the
thickness) with free-slip side walls, which carry the hoop stresses.

## Reference solution

`pistes_no_failure.m` runs PISTES for the same problem: the Enceladus setup
of `thickening_ice_shell.m` with the failure code removed. It writes
`pistes_reference_timeseries.txt` (overpressure, freezing, displacements of
the base and the surface, and surface stress at every time step) and
`pistes_reference_profiles.txt` (T, sigma_r, sigma_t and u_r at 0, 10, 20,
50, 100, 200, 500 and 1000 kyr). It needs the `core/` directory of PISTES
and takes about a minute:

    matlab -batch "pistes_dir='/path/to/PISTES'; pistes_no_failure"

## Running and comparing

The model takes about 1.5 hours on 8 cores, because the six DG stress
fields are expensive to assemble in 3d:

    mpirun -np 8 aspect pistes_enceladus.prm > log.txt

The comparison needs radial profiles along the center line of the column
(the x axis), for the outputs that bracket the comparison times, in a text
file with the columns time (years), radius, T, p, the xx, yy and zz
components of the `stress` output (positive in compression), density,
x velocity, ve_stress_xx and ve_stress_yy. They can be extracted with
ParaView's `Plot Over Line` from (240 km, 0, 0) to (262 km, 0, 0). Then:

    python3 plot_pistes_comparison.py --log log.txt \
        --statistics output-pistes_enceladus/statistics \
        --profiles aspect_profiles.txt

This plots the temperature, the tangential stress and the stress
difference sigma_t - sigma_r against depth, the stresses in the top 1 km,
and the overpressure, thickness, displacements and surface stress against
time.

Notes:

- The `stress` visualization output is used for the stresses, because the
  ve_stress fields hold the deviatoric stress of the previous time step.
- PISTES has no gravity in the stress equations. ASPECT's tangential stress
  is therefore shown with the lithostatic pressure added (sigma_t + p_lith),
  and as sigma_t - sigma_r, which does not depend on the lithostatic part.
- `Mesh deformation mapping order` is 1. With the default (4) or 2, the
  inverse mapping in the elastic reaction terms fails after a few tens of
  time steps.
