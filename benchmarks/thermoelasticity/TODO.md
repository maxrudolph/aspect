# To do

## Stefan base is unstable with a higher-order mesh deformation mapping

**Status:** open. Worked around by setting
`Mesh deformation mapping order = 1` in
`stefan/stefan_te_chunk_closed_ocean.prm` (and in
`pistes/pistes_enceladus.prm`).

**Goal:** make the Stefan mesh deformation boundary
(`source/mesh_deformation/stefan.cc`) stable with the default mapping
order (`auto`, which is 4 in curved geometries such as the chunk and
the spherical shell), so that curved and eventually 3D spherical models
can use an accurate geometry.

### What we see

The closed-ocean chunk (`stefan/stefan_te_chunk_closed_ocean.prm`, run
to 1.12 Myr on 4 ranks, December 2026):

| Mapping order | Result |
|---|---|
| auto (4) | 3 good steps at dt = 10 kyr, then the base velocity grows to about 3 m/yr, warm ice flows in through the base and dt collapses to about 23 yr |
| 2 | the same: 10 kyr for 3 steps, then dt = 2314, 654, 208, 40, then about 20 yr |
| 1 | stable at dt = 10 kyr to 1.12 Myr; closed-ocean overpressure rises smoothly to about 600 Pa |

The open ocean in the chunk (fixed or recomputed isostatic reference
height) fails the same way with order 4, so the closed-ocean coupling
is not the cause. Box models were never affected because `auto` picks
order 1 when the geometry has no curved cells.

### What it is probably not

- **Not the curvature.** Order 2 equals the degree of the mesh
  displacement element (`FE_Q` of the Stokes velocity degree, 2), so it
  is not a degree-4 mapping magnifying a degree-2 field.
- **Not the closed ocean or the free surface stabilization** (see the
  open-ocean runs above).

### Working hypothesis (unverified)

`Stefan::compute_velocity_constraints_on_boundary()` prescribes the
front velocity at every boundary dof of the Q2 mesh displacement field,
vertices and mid-edge nodes alike. A mapping of order 1 uses only the
vertex displacements, so a vertex/mid-edge zigzag along the base has no
effect on the geometry. A mapping of order 2 or more sees it: the
zigzag bends the cell faces, that changes the boundary heat flux at the
nodes, the freezing rate follows, and the mode grows.

### Things to try

1. Confirm the mode: write out the base displacement at vertices and
   mid-edge nodes for the order-2 run around 1.075–1.08 Myr and look for
   a node-to-node zigzag. Also run a box with
   `Mesh deformation mapping order = 2` to show it is not specific to
   curved geometry.
2. Compute the front velocity per face, or per vertex, and interpolate
   it with a lower-order (linear or smoothed) profile onto the Q2 dofs,
   so the mid-edge nodes cannot move independently.
3. Smooth or project the freezing rate along the boundary (for example
   an L2 projection onto a continuous linear field on the boundary)
   before it becomes a constraint.
4. Check whether the consistent boundary flux is noisier at mid-edge
   nodes than at vertices; compare with `Heat flux method = temperature
   gradient` at order 2.
5. Check whether a smaller time step (stricter `Maximum time step`)
   delays or removes the growth, which would point to a time-stepping
   rather than a spatial instability.

### Cost of staying at order 1

Small at current resolutions: in the chunk each base cell spans about
4e-4 rad (616 m), so a straight cell edge lies at most about 3 cm inside
the true arc, face normals tilt by at most 2e-4 rad and the relative
volume error is about 1e-8. ASPECT prints a warning about a low mapping
order in curved geometries; it can be ignored for these models. The
cost grows with coarser meshes and matters for convergence studies
against analytic solutions in curved geometry.
