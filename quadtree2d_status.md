# BfieldQuadtree2D: current state

Status of the adaptive 2D spline-tree magnetic field on branch
`feature/nanovdb`, as of 2026-12-11. Read this first; the older
`quadtree2d_implementation_plan.md` has the original plan (its logic holds,
its file names and locations do not), and `quadtree2d_adaptive_refinement.md`
has the design reasoning behind automatic refinement.

## Working rules

- Change only what the quadtree needs, in the style of the surrounding code.
  No general improvements, no extra `default:` cases or defensive code that the
  codebase does not already use. Write the code first, then do a style review.
- Three `Linear3D` `brdr` tests in `test_bfield.py` fail on HEAD as well;
  they are unrelated.

## Commits

| Commit | Content |
|---|---|
| `e3dd4990` | Python-to-C data bridge for `BfieldQuadtree2D` |
| `00b2daae` | Cleanup and rename to `BQuadtree2D` |
| `01cbe9e3` | C evaluation |
| `d57e10ff` | Tree builder (`a5py/physlib/quadtree2d.py`) and a gridded factory |
| `bd322964` | C2 continuity test |
| `ac4565ee` | Automatic refinement, gridded-input template, factory back to raw arrays |

## The method

A hierarchical cubic B-spline (HB-spline) on three levels:

- Level 0: `nx0` x `ny0` coarse cells over the box, cell size `h0`.
- Level 1: a refined coarse cell is a *patch* of 8 x 8 cells (`h0/8`).
- Level 2: a refined level-1 cell is a patch of 8 x 8 cells (`h0/64`).

A level-L basis function is used only if its whole 4 x 4-cell support lies
inside the refined region of level L and inside the box. Each level fits the
residual of the coarser ones, and the sum is stored per level as a compact
(natural) bicubic spline. The result is C2 everywhere, including across patch
edges (checked by `test_c2_continuity_across_all_seams`).

Stored fields, in this order: `psi - psi_axis`, `F = R*Bphi`, and optionally
residual `B_R`, `B_z` (`nfield` = 2 or 4). Each grid point stores
`(f, f_RR, f_zz, f_RRzz)` per field, in physical units.

## Data layout

| Array | Shape | Meaning |
|---|---|---|
| `root` | `(nx0, ny0)` int32 | Level-1 patch of each coarse cell, or -1 |
| `tab1` | `(n1, 64)` int32 | Level-2 patch of each level-1 cell (`8*i + j`), or -1. Values are in `[n1, n1+n2)`, so they index `cn` directly |
| `c0` | `(nx0+1, ny0+1, nfield, 4)` | Coarse grid points |
| `cn` | `(n1+n2, 9, 9, nfield, 4)` | Patch grid points, level-1 patches first |

Plus `rlim`, `zlim` (box), `axisrz`, `psilimits`. All arrays are indexed R
before z. Level-1 patches are in Morton order of their coarse cell; level-2
patches are grouped by parent and Morton-ordered within it.

## C side

Done and committed. Field type selection follows the existing pattern: the
enum, the union pointer and the Python `_fields_` order must agree.

- `src/include/interp_data.h`: struct `BQuadtree2D`
  (`nx0, ny0, nfield, n1, n2`, `dx, dy` = coarse cell size computed at init,
  `xlim, ylim`, pointers `root, tab1, c0, cn`).
- `src/ascot/utils/interp.h`: declarations of `BQuadtree2D_init`,
  `BQuadtree2D_eval_f`, `BQuadtree2D_eval_f_ddf`.
- `src/ascot/utils/bquadtree2d.c`:
  - `BQuadtree2D_init` stores the pointers (no copy) and computes `dx`, `dy`.
  - `find_cell` (static) walks the tree: `interp_cell` gives the coarse cell
    `(i0, j0)`, then twice more with step 1/8 the level-1 and level-2 cells
    inside it. It reads `p1 = root[i0*ny0 + j0]` and, if `p1 >= 0`,
    `p2 = tab1[p1*64 + i1*8 + j1]`. It returns a pointer to the cell's lower
    corner in `c0` or `cn`, the stride to the next corner in R
    (`(ny0+1)*ystep` in `c0`, `9*ystep` in patches), the cell size and the
    position inside the cell. Level choices are conditional selects, not
    branches.
  - `BQuadtree2D_eval_f` / `_eval_f_ddf`: same compact bicubic formulas as
    `interp2Dcomp.c`; output `[nfield][f, f_x, f_y, f_xx, f_yy, f_xy]` for the
    derivative version. Return nonzero outside the box.
- `src/include/bfield_data.h`: `BFIELD_QUADTREE2D` in the enum, struct
  `BfieldQuadtree2D { axisrz, psilimits, tree }`, pointer `quadtree2d` in the
  union.
- `src/ascot/data/bfield_quadtree2d.{c,h}`: `init`, no-op `free` (Python owns
  the data), `offload` (maps the four arrays), `eval_psi`, `eval_psi_dpsi`,
  `eval_b`, `eval_b_db`, `eval_axisrz`. psi = stored value + `psilimits[0]`;
  `B_R = -psi_z/R (+ dB_R)`, `B_phi = F/R`, `B_z = psi_R/R (+ dB_z)`.
- `src/ascot/data/bfield.c`: `case BFIELD_QUADTREE2D:` in every switch.
- `src/include/defines.h`: `DATA_BFIELD_QUADTREE2D_C` after `LINEAR3D`;
  `src/ascot/coreapi/translate.c`: `"./data/bfield_quadtree2d.c"` at the
  matching index.

Possible C optimizations were discussed and rejected for now; see the end of
this document.

## Python side

- `a5py/libascot.py`: ctypes `BQuadtree2D` mirroring the C struct.
- `a5py/data/bfield/quadtree2d.py`: input class `BfieldQuadtree2D` and factory
  `ascot.data.create_bfieldquadtree2d(rlim, zlim, axisrz, psilimits, root,
  tab1, c0, cn, ...)`. The factory takes the raw tree arrays, exactly the keys
  of `export()`, so `AscotData.from_export` (used by MPI in
  `a5py/engine/solve.py`) works. `_stage` copies the arrays into C-contiguous
  read-only buffers kept alive by the struct.
- `a5py/physlib/quadtree2d.py` (builder):
  - `build_quadtree2d(target, rlim, zlim, nx0, ny0, l1_points, l2_points,
    end_condition, grading)`: builds a tree with refinement at the given
    points. Topology: level-1 points seed patches with a 2-fine-cell pad;
    level-2 patches stay 3 level-1 cells from the box edge; level 1 grows 3
    level-1 cells around level 2.
  - `wrap_gridded_fields(rgrid, zgrid, fields)`: scipy `RectBivariateSpline`
    target, `target(r, z, dr=0, dz=0)`.
  - `field_quantities(target, r, z)`: psi, B and the 6 in-plane B derivatives
    from a target, with the same formulas as the C code.
  - `estimate_input_accuracy(...)`: per coarse cell, how accurately the input
    grid represents the field. Compares the full-grid interpolant with one
    from every other point, at grid points and midpoints, divided by 15 / 7 / 3
    (psi / B / grad B). Within 0.97 to 1.25x of the true error in tests.
  - `build_quadtree2d_adaptive(target, rlim, zlim, nx0, ny0, evaluate_tree,
    psinorm, accuracy, tolerances, l1_points, l2_points, max_zoom, input_step,
    end_condition, max_passes=10)`: the refinement loop, see below.
  - `TOLERANCES = {"psi": 1e-6, "b": 1e-5, "jac": 1e-4}`: psi relative to
    `abs(psi_sep - psi_axis)`, B relative to `abs(B)`, grad B as
    `1 m * abs(delta grad B) / abs(B)`.
- `a5py/templates/quadtree.py`: `GriddedBfieldToQuadtree(ascot, rgrid, zgrid,
  psi, bphi, nx0, ny0, br, bz, axisrz, psilimits, l1_points, l2_points,
  tolerances, adaptive=True, max_zoom, end_condition)`. The user-facing entry
  point. Validates input like other factories, builds the tree, sets `data`
  (the factory's arguments) and `report`. `create_input()` creates the input.
  Exported from `a5py/templates/__init__.py`. The input grid does not need to
  align with the tree. The box is the extent of the grid.

### Automatic refinement (`adaptive=True`)

Each pass:

1. Build the tree with `build_quadtree2d` from the current point sets.
2. Sample every leaf cell (corners, edge midpoints, 2x2 Gauss points; coarse
   cells also at the input grid resolution).
3. Evaluate the tree with the real C code: the template wraps the arrays in a
   preview `BfieldQuadtree2D` and calls `a5py.engine.interpolate.evaluate`.
   The reference comes from `field_quantities` on the scipy target.
4. Per cell, tolerance = max(`TOLERANCES`, 2 x input accuracy of its coarse
   cell). Flag cells with error above half the tolerance.
5. A flagged coarse cell gets a level-1 point at its centre; a flagged level-1
   cell gets a level-2 point. A flagged cell within 3 cells of an inner edge of
   its refined region widens that region instead, because a finer level
   corrects the field only partly there. Cells that cannot be refined get a
   reason: `"max zoom"` or `"box edge"`.
6. Stop when nothing new is added or after `max_passes`.

`report`: `passes`, `n1`, `n2`, `memory` (bytes), `max_error` per level and
quantity, `limited_by_input` (coarse cells whose tolerance was raised), and
`unmet` (cells over tolerance with level, R, z, quantity, error, tolerance,
reason; `"pass limit"` if refinement was still possible).

With `adaptive=False` only the given points are refined and `report` is
`None`.

## Tests

`tests/test_data/test_bfield/test_bfieldquadtree2d.py`:

- Builder: bicubic exactness, C2 continuity at every patch edge, refinement
  reduces error, point dilation at a cell edge.
- Input: `test_create_bfieldquadtree2d` (template with `adaptive=False`, then
  the factory; properties, export, HDF5, C evaluation, export round trip) and
  `test_validation_errors`.
- Adaptive: smooth field gets no patches; a local bump is refined locally and
  meets the tolerances, also checked at random points through `evaluate`;
  input accuracy estimate matches the true error; coarse input raises the
  tolerances instead of failing.

## Measured behaviour

- Against the analytical ITER baseline field: tree 100x200 without patches
  has B error 6.2e-8 and grad B 1.5e-5; Spline2D 101x201 has 1.8e-7 and
  1.8e-5.
- Adaptive build, 201x201 input, 16x16 coarse cells, one sharp bump: about
  30 s, most of it in scipy derivative evaluation of the reference. Small
  cases take 2 to 3 s. Speed is acceptable for now (under a minute).

## Known limitations

- **Box edge.** Within 3 level-1 cells of the box edge the finer levels can
  only partly correct the field (basis functions must lie inside the box, and
  level 2 is kept away from the edge). Errors there are reported as
  `"box edge"`; the fix is a finer coarse grid or a larger box.
- **Coarse grid too coarse.** The coarse spline interpolates its knots, so a
  feature narrower than a coarse cell makes it overshoot in waves that shrink
  only about 4x per cell. Refinement then spreads over many cells around the
  feature. Choose `nx0`, `ny0` so the coarse grid roughly resolves the field.
- **Grading pad.** `build_quadtree2d` pads level-1 points by 2 fine cells where
  3 would be needed; the adaptive loop compensates by widening regions.
- **Region of interest** is not implemented: the whole box is checked, so
  empty box corners outside the wall can be refined. A wall-based option
  (check only cells inside the wall plus a margin) can be added later.

## Open items

- `quadtree2d_adaptive_refinement.md` and this file are untracked.
- Optional: benchmark `BfieldQuadtree2D_eval_b_db` against
  `BfieldSpline2D_eval_b_db` at about 1e6 points. The tree lookup costs two
  divisions (as in Spline2D) and two dependent integer loads; the corner reads
  and bicubic formula dominate. Considered and not done:
  - a self-pointing `tab1` for unrefined cells (does not remove the level
    decision, since levels have different strides);
  - storing `1/dx` (bypasses the shared `interp_cell`);
  - a flat table at level-1 resolution (64x the size of `root`, worse cache
    use).

  Storing the three cell sizes per level in the struct is the only change
  worth considering, and only for readability.
- Speed of the adaptive build (the reference evaluation) if inputs grow.
