Yes, that's right. Today the builder takes gridded `psi`/`bphi` on `rgrid`/`zgrid`, the coarse size `nx0`/`ny0`, and the refinement locations `l1_points`/`l2_points` from the user. Nothing in it measures error. Both of your goals fit on top of the existing code.

## Choosing refinement locations automatically

I'd keep `l1_points`/`l2_points` as the internal mechanism and add a loop that generates them:

```
flags = user's l1/l2 points (optional, kept as manual overrides)
repeat (max ~10 passes):
    tree = build_quadtree2d(target, ..., l1_points, l2_points)   # existing code
    for every leaf cell in the region of interest:
        sample target and tree at ~16 points plus knots and edge midpoints
        e = worst error in that cell (ψ, B, ∇B, normalised as below)
    for every cell with e > tol:
        coarse leaf  → add its centre to l1_points
        level-1 leaf → add its centre to l2_points
        level-2 leaf, or within 3 cells of a patch edge → widen the patch
            around it instead (the plan's rule; this also covers the
            incomplete-correction problem near patch edges I found earlier)
    stop when nothing new is flagged
report the cells still above tol, and why
```

The loop needs two things:

- **The target's derivatives.** B needs ∂ψ, and ∇B needs second derivatives. The `RectBivariateSpline` wrapper already provides them (`ev(r, z, dx, dy)`), so `wrap_gridded_fields` only has to return them as well.
- **Evaluating the tree in bulk.** The existing `evaluate()` can do it on a preview `BfieldQuadtree2D`. It is already vectorised C with OpenMP and returns exactly ψ, B and ∇B as a simulation sees them. So no Python evaluator and no new C code are needed; checking a million points takes a fraction of a second.

Each pass rebuilds the whole tree. That took 0.9 s even with level-1 patches everywhere, so 5–10 passes is fine.

## The maximum allowed error

I'd combine two limits and use whichever is larger in each cell.

**1. A physics tolerance.** These are the plan's §3.3 defaults, and the user can override them:

| Quantity | Error measure | Default |
|---|---|---|
| ψ | \|δψ\| / \|ψ_sep − ψ_axis\| (this sets the error in ρ) | 1e-6 |
| B | \|δB\| / \|B\| | 1e-5 |
| ∇B | 1 m · \|δ∇B\| / \|B\| | 1e-4 |

For comparison, today's `Spline2D` on a 101×201 ITER grid reaches about 2e-7 for B and 2e-5 for ∇B, so these defaults are achievable.

**2. The accuracy of the input data itself, computed from the data.** This is the part that can be calculated rather than chosen. The tree can never be more accurate than the grid it was built from. Without this limit, the loop would refine down to h₀/64 just to copy `RectBivariateSpline`'s own interpolation error, which wastes memory and adds nothing.

To estimate it, build a second interpolant from every other grid point and compare it with the full-grid one at the points that were dropped. For a cubic spline the error shrinks with h⁴ for values, h³ for first derivatives and h² for second derivatives. So the full grid's own error is about the difference divided by 15 for ψ, by 7 for B, and by 3 for ∇B. This gives a local error estimate everywhere for free, and the tolerance in each cell becomes

  tol = max(physics tolerance, safety factor × input accuracy).

Wherever the input is the limiting factor, the report says so instead of refining in vain.

**A region of interest** (plan §3.5) also applies: only cells inside the wall plus a margin, 5 cm by default, can be flagged. Outside it the field never needs to be accurate, and without this the loop would refine the corners of the box.

## Questions before I build it

1. **Defaults.** Are the plan's 1e-6 / 1e-5 / 1e-4 fine, with input accuracy as the floor?
2. **Region of interest.** Should it come from a `Wall` input when one exists, with the whole box otherwise?
3. **Manual points.** Keep `l1_points`/`l2_points` as optional overrides, or remove them?
4. **Coarse size.** Should `nx0`/`ny0` also be chosen automatically, for example the input grid size divided by 8, or stay user parameters?

If you agree, I'd first fix the factory (raw-array creation again, which also fixes MPI runs) and then add the refinement loop with tests: a field with a sharp local feature should be refined there and nowhere else, and should meet the tolerance everywhere inside the region of interest.
