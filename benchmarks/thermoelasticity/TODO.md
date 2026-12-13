# To do

## Sawtooth instability of the Stefan base with a higher-order mapping

**Status:** fixed by `Mesh deformation / Use d-linear mesh velocity in
cells` (December 2026), see the end of this section. With the fix, the
full closed-ocean chunk at mapping order 4 ran to 15 Myr on shasta
(28657 steps, 47 hours on 4 ranks). Its time step followed the order-1
run (onset of convection at about 9.0 Myr instead of 8.3 Myr, then dt of
about 150-300 years). At 14.8 Myr the near-surface stresses of the two
runs agree closely (sigma_tt - sigma_rr of about 15 MPa at the surface,
peaking at 27 MPa at 1.5 km depth); the convection pattern differs (one
asymmetric cell instead of three plumes) and the shell is 37.4 km thick
instead of 40.5 km.

### What we saw

- The closed-ocean chunk at the default mapping order (4) on shasta
  stopped at 3.04 Myr (negative Jacobian). The time step had collapsed
  after about 2.75 Myr, once the shell was about 13 km thick. The same
  run at order 1 reached 15 Myr.
- The instability starts as a pattern 3 to 4 cells long along the base
  and grows into a 2-cell sawtooth: neighbouring faces tilt in opposite
  directions, the base kinks at the vertices, and the tangential velocity
  peaks at the mid-edge points, with the sign alternating from face to
  face (correlation of face tilt rate and mid-edge tangential velocity
  -0.98 at 2.8 Myr).
- The base stays C0. Inside each face it is the arc plus a linear
  displacement, so the normal jumps only at the vertices.
- The kink growth rate at the base vertices (order 4) was 5e-6 rad/Myr at
  1.3 Myr, 6e-4 at 2.3 Myr, 1.4e-3 at 2.55 Myr and 8e-2 at 2.8 Myr; at
  order 1 it stays at 2e-7 to 3e-7 rad/Myr.
- Variants of the chunk at 1.8 and 2.3 Myr (amplitude of the mid-edge
  tangential velocity, m/yr):

  | Variant | 1.8 Myr | 2.3 Myr |
  |---|---|---|
  | order 4, no elasticity | 1.7e-7 | 3.5e-7 |
  | order 4, open ocean | 1.8e-7 | 3.2e-7 |
  | order 2 | 1.7e-7 | 2.3e-7 |
  | order 1 | 6e-8 | 2.5e-8 |
  | order 4, no Stefan base | 5.9e-9 | 5.2e-9 |

  So it needs the moving Stefan base and a mapping of order 2 or more.
  Elasticity and the closed ocean are not the cause.
- The heat flux through the base shows the same 3 to 4 cell pattern. Its
  short-wavelength part grows from 1.0e-5 to 2.7e-5 W/m^2 between 1.8 and
  2.8 Myr at order 4 and stays at about 2e-6 W/m^2 at order 1. With
  `Heat flux method = temperature gradient` instead of the consistent
  boundary flux the kink grows faster (2.2e-3 against 5.7e-4 rad/Myr at
  2.3 Myr), so the consistent boundary flux is not the cause either.

### Fast test case

`stefan/stefan_te_chunk_fast_seed_m4.prm` starts the chunk at the
thickness where it went unstable (13 km, Stefan profile at 2.76 Myr),
with a third of the width (24 cells along the base, same cell size), an
open ocean, and a 0.5 K temperature perturbation just above the base
with a 3-cell wavelength. `stefan_te_chunk_fast_seed_m1.prm` is the same
with mapping order 1. On 4 ranks on shasta (December 2026):

- Order 4: the pattern grows from the start. At 100 kyr every third base
  vertex is 3.6 m higher than its neighbours; at 400 kyr it is about
  110 m higher and the base velocities are about 1 m/yr. A cell inverts
  411 kyr after the start (about 11 minutes of run time).
- Order 1: runs the full 1 Myr at dt = 10 kyr (about 3.5 minutes). The
  second difference of the radial mesh velocity at the base vertices
  falls from 4e-4 to about 5e-10 m/yr.

### Which parts are needed (fast case, order 4, 4 ranks on shasta)

| Variant | Result |
|---|---|
| reference | cell inverts after 411 kyr |
| `Include flow velocity = false` | stable for 1 Myr at dt = 10 kyr |
| `Maximum time step = 2500` | fails sooner, after 205 kyr |
| `Linearize boundary load = false` | coupling diverges, dt about 50 yr, fails after 23 kyr |
| 20 coupling iterations | fails after about 260 kyr |

So the instability comes from the flow velocity in the front velocity,
and it is not a time stepping instability: the linearization of the
boundary load (which scales with the time step) only damps it.

### Cause

The Stokes response to a sawtooth on the base (every third base vertex
10 m higher, straight between vertices, laterally uniform temperature,
no elasticity; `runs/saw_*.prm` on shasta), flat base subtracted, in
mm/yr (positive away from the ocean):

| Point on the base | order 1 | order 4 | order 4, d-linear mesh velocity |
|---|---|---|---|
| raised vertex | -17.05 | +3.84 | -17.05 |
| mid-edge of the sloping faces | -8.15 | -22.7 | -8.15 |
| unraised vertices | +8.42 | -2.02 | +8.42 |
| mid-edge of the flat face | +16.07 | +45.3 | +16.06 |

At order 4 the flow at the vertices, which is all that the front velocity
uses (it is linear on each face), has the wrong sign; the restoring flow
is at the mid-edge points only. The mesh velocity in the interior is the
solution of a Laplace problem in the Q2 mesh deformation element, and a
mapping of order 2 or more sees its part that is not bilinear and curves
the cells (by about 10% of the base displacement in the bottom row). On
curved cells the Q1 pressure cannot represent the hydrostatic pressure
exactly; the error, of the order of rho_ice g times the curvature, is
as large as the force that restores the base topography, (rho_water -
rho_ice) g times the displacement, which is 11 times smaller than
rho_ice g times the displacement. At the top surface the restoring force
and the free surface stabilization scale with rho_ice, so it is not
affected. The undeformed chunk is not affected either: there the radius
is linear in the cell coordinates.

Keeping the mid-edge part of the flow velocity in the front velocity (as
the free surface does) does not help: the coupling iterations diverge
even at dt = 500 yr and a cell inverts after 3 kyr, because moving the
mid-edge points curves the cells.

### Fix

`Mesh deformation / Use d-linear mesh velocity in cells` (in
`source/mesh_deformation/interface.cc`) replaces the mesh velocity at the
dofs that are not on vertices by the bilinear interpolation of the
vertex values in each cell, so the displacement adds no curvature to the
cells, while the mapping still follows the curved geometry. With it the
sawtooth response at order 4 equals that at order 1 (table above), and
the fast case at order 4 runs 1 Myr at dt = 10 kyr on the laptop; the
grid-scale part of the base mesh velocity decays from 2.4e-6 m/yr at
100 kyr to 2e-10 m/yr at 300 kyr. `stefan_te_chunk_closed_ocean.prm` sets
it; `stefan_te_chunk_fast_seed_m4.prm` turns it off again to reproduce
the instability.

## Stefan base with a higher-order mesh deformation mapping

**Status:** fixed by `Use linear front velocity on faces` (default true) in
`source/mesh_deformation/stefan.cc`. A slower instability remains, see the
section above. One question is still open, see the end of this section.

### What we saw

The closed-ocean chunk (`stefan/stefan_te_chunk_closed_ocean.prm`, run to
1.12 Myr on 4 ranks, December 2026), before the fix:

| Mapping order | Result |
|---|---|
| auto (4) | 3 good steps at dt = 10 kyr, then the base velocity grows to about 3 m/yr, warm ice flows in through the base and dt collapses to about 23 yr |
| 2 | the same: 10 kyr for 3 steps, then dt = 2314, 654, 208, 40, then about 20 yr |
| 1 | stable at dt = 10 kyr, but the cells next to the base grow much faster than the others as the shell thickens: at 8.55 Myr the interior cells were about 885 m tall and the bottom cell 3.1 km, which under-resolves the thermal boundary layer at the base |

Box models were not affected, because `auto` picks order 1 when the
geometry has no curved cells, and in the box the effect is small.

### Cause

The front velocity is the L2 projection of the normal front velocity
onto the (quadratic) mesh deformation element on the boundary. The
projection gave the mid-edge dofs smaller radial velocities than the
vertex dofs, and the ratio drifted with time (0.996 after one step, 0.94
after six, about 0.92 after ten in a fast-freezing test).

- A mapping of order 1 only sees the vertices, so the base moved with the
  vertex velocities. The Laplace problem for the mesh velocity in the
  interior also sees the mid-edge values, so the interior moved as if the
  base were slower, and the bottom row of cells took up the difference.
- A mapping of order 2 or 4 sees the mid-edge displacements, and the
  vertex/mid-edge difference grew into the instability.

### Fix

`compute_front_velocity()` now sets the dofs that are not on vertices to
the d-linear interpolation of the vertex values on each face. Tests on
the laptop (December 2026):

- Chunk, order 1, latent heat / 10, 10 steps: all cells 411 m (bottom cell
  458 m before).
- Chunk, orders 2 and 4, to 1.12 Myr: stable at 10 kyr. Overpressure 606 Pa
  (orders 2 and 4 agree to 0.1%; order 1 gives 600 Pa, and its maximum
  velocity is 14% higher).
- Box (`stefan_convection_onset_arrhenius_thermoelastic.prm`), 10 steps:
  RMS velocity changes by 3e-4 (relative).
- 3D box, order 2, 5 steps: the base is bilinear on each face to 1.5e-5 m;
  without the fix the base was distorted by about 1.3 km.

### Still open

- Why does the projected front velocity differ between mid-edge and
  vertex dofs in the chunk, and why does the difference grow? Candidates:
  the consistent boundary flux on curved, straight-sided (order 1) faces,
  or the face normals of the order-1 geometry. Compare with
  `Heat flux method = temperature gradient`, and check whether the drift
  also appears in the box.
- `pistes/pistes_enceladus.prm` still sets
  `Mesh deformation mapping order = 1` to keep the Stefan base stable;
  with the fix it can probably use `auto`.
- Repeat the closed-ocean chunk run to 15 Myr with the default mapping
  order and compare it with the order-1 run
  (`output-stefan_te_chunk_closed_ocean_m1` on shasta).
- The Stokes solves use the direct solver (`Stokes solver type = direct
  solver`, set in `stefan/stefan_convection_onset.prm` and inherited by the
  chunk and the other Stefan models). Investigate the iterative solvers
  instead: block AMG (`block AMG`) and geometric multigrid (`block GMG`).
  Things to check: whether they converge with the elastic and free
  surface stabilization terms, the viscosity contrast of the Arrhenius
  rheology, and the moving Stefan base (GMG needs the viscosity on the
  multigrid levels and supports only some material models and boundary
  conditions); how the nonlinear residual behaves, since the direct
  solver's round-off floors it at 1e-5 to 1e-4; and the cost per time step
  against the direct solver, especially in 3D, where the direct solver
  will not scale.
