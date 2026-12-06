# To do

## Stefan base with a higher-order mesh deformation mapping

**Status:** fixed by `Use linear front velocity on faces` (default true) in
`source/mesh_deformation/stefan.cc`. One question is still open, see the
end of this section.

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
