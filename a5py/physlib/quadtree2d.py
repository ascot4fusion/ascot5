"""Builder for the adaptive spline tree of :class:`.BfieldQuadtree2D`.

The tree is a hierarchical cubic B-spline, consisting of three different resolutions.
The base resolution can be set to be whatever (e.g. 80x100), after which every cell
can be individually refined into a 8x8 cell. If necessary, each of those cells can
further be refined to 8x8 cells.
"""
from typing import Callable

import numpy as np
import numpy.typing as npt
from scipy import linalg, sparse
from scipy.sparse import linalg as spla

DIM = 8                # Cells per patch edge
NCHILD = DIM * DIM     # Cells per patch
MAX_PASSES = 10

"""``field(r, z)`` returning ``(psi, B_R, B_phi, B_z)`` at points ``(n,)``
as an array ``(n, 4)``."""
Field = Callable[[np.ndarray, np.ndarray], np.ndarray]

# Weights of the B-splines centred at knots (k, l) of a level
Weights = Callable[[np.ndarray, np.ndarray], np.ndarray]


def get_z_order2d(i: np.ndarray, j: np.ndarray) -> np.ndarray:
    """Return the Z-order keys of non-negative integers ``(i, j)``. 
    Better cache hits"""

    def split_bits(v: np.ndarray) -> np.ndarray:
        v = np.asarray(v, dtype=np.uint64)
        v = (v | (v << np.uint64(16))) & np.uint64(0x0000FFFF0000FFFF)
        v = (v | (v << np.uint64(8))) & np.uint64(0x00FF00FF00FF00FF)
        v = (v | (v << np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
        v = (v | (v << np.uint64(2))) & np.uint64(0x3333333333333333)
        v = (v | (v << np.uint64(1))) & np.uint64(0x5555555555555555)
        return v

    return split_bits(i) | (split_bits(j) << np.uint64(1))


def get_bspline_basis(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return the four uniform cubic B-splines that overlap a cell, and their
    second derivatives with respect to t.

    t is the position within the cell, scaled to [0, 1]. The returned arrays
    have shape (*t.shape, 4)
    """
    s = 1.0 - t
    values = np.stack([
        s**3, 4.0 - 6.0 * t**2 + 3.0 * t**3,
        1.0 + 3.0 * t + 3.0 * t**2 - 3.0 * t**3, t**3,
    ], axis=-1) / 6.0
    derivatives = np.stack([s, 3.0 * t - 2.0, 1.0 - 3.0 * t, t], axis=-1)
    return values, derivatives


def get_interpolation_weights_1d(values: np.ndarray) -> np.ndarray:
    """Return the weights of the cubic B-spline that interpolates ``values``.

    values are given at the uniform knots 0, ..., n-1 along the first axis;
    further axes are interpolated independently. The returned array has shape
    ``(n + 2, *values.shape[1:])``, with weight ``k + 1`` belonging to the
    B-spline centred at knot ``k``.
    """
    n = values.shape[0] + 2
    # Banded matrix with 4 sub- and superdiagonals, ab[4 + i - j, j] = A[i, j]
    ab = np.zeros((9, n))
    rows = np.arange(1, n - 1)
    ab[5, rows - 1] = 1.0 / 6.0
    ab[4, rows] = 4.0 / 6.0
    ab[3, rows + 1] = 1.0 / 6.0
    # Not-a-knot: the third derivative is continuous at the second knot from
    # each end
    for j, coef in enumerate((1.0, -4.0, 6.0, -4.0, 1.0)):
        ab[4 - j, j] = coef
        ab[8 - j, n - 5 + j] = coef
    rhs = np.zeros((n,) + values.shape[1:])
    rhs[1:-1] = values
    return linalg.solve_banded((4, 4), ab, rhs.reshape(n, -1)).reshape(
        rhs.shape
    )


def get_patch_layout(
        nx0: int,
        ny0: int,
        split1: np.ndarray,
        split2: np.ndarray,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Calculates the patches of refinements 1 and 2 and the tables to find them.
    split1 are the coarse cells and split2 the once-refined cells to refine.

    Returns:
        root: (nx0, ny0). once-refined patch of each coarse cell, or -1.
        tab1: (n1, 64). twice-refined patch of each cell of a level-1 patch, or -1.
        cells1: (n1, 2). Coarse cell indices of each once-refined patch.
        cells2: (n2, 2). once-refined indices cell of each twice-refined patch.
    """
    omega1 = np.zeros((nx0, ny0), dtype=bool)
    omega1[split1[:, 0], split1[:, 1]] = True
    for di in (-3, 3):
        for dj in (-3, 3):
            omega1[
                np.clip((split2[:, 0] + di) // DIM, 0, nx0 - 1),
                np.clip((split2[:, 1] + dj) // DIM, 0, ny0 - 1),
            ] = True

    # Level-1 patches in Z-order of their cell, level-2 patches by
    # parent and then in Z-order within it
    cells1 = np.argwhere(omega1)
    cells1 = cells1[np.argsort(get_z_order2d(cells1[:, 0], cells1[:, 1]))]
    n1 = cells1.shape[0]
    root = np.full((nx0, ny0), -1, dtype=np.int32)
    root[cells1[:, 0], cells1[:, 1]] = np.arange(n1)

    parent = root[split2[:, 0] // DIM, split2[:, 1] // DIM]
    local = split2 % DIM
    order = np.lexsort((get_z_order2d(local[:, 0], local[:, 1]), parent))
    cells2 = split2[order]
    tab1 = np.full((n1, NCHILD), -1, dtype=np.int32)
    tab1[parent[order], local[order, 0] * DIM + local[order, 1]] = (
        n1 + np.arange(cells2.shape[0])
    )
    return root, tab1, cells1, cells2


def get_active_knots(
        patches: np.ndarray, nx: int, ny: int,
        ) -> tuple[np.ndarray, np.ndarray]:
    """Return the knots of the refined level whose B-splines fit entirely inside
    the patches. ``patches`` are the refined cells of a parent level of ``nx`` x ``ny``
    cells. A B-spline covers 4 x 4 cells around its knot.

    Returns:
        keys: ``(n,)`` sorted keys ``k * (8*ny + 1) + l`` of the knots.
        knots: ``(n, 2)`` knots ``(k, l)`` on the refined level.
    """
    stride = DIM * ny + 1
    offset = np.arange(DIM + 1)
    keys = np.unique(
        (patches[:, 0, None, None] * DIM + offset[:, None]) * stride
        + patches[:, 1, None, None] * DIM + offset[None, :]
    )
    k, l = keys // stride, keys % stride
    inside = (k >= 2) & (k <= DIM * nx - 2) & (l >= 2) & (l <= DIM * ny - 2)
    keys, k, l = keys[inside], k[inside], l[inside]

    patch_keys = np.sort(patches[:, 0] * ny + patches[:, 1])
    active = np.ones(keys.size, dtype=bool)
    for pi in ((k - 2) // DIM, (k + 1) // DIM):
        for pj in ((l - 2) // DIM, (l + 1) // DIM):
            active &= np.isin(pi * ny + pj, patch_keys)
    return keys[active], np.column_stack((k[active], l[active]))


def solve_collocation(
        keys: np.ndarray, knots: np.ndarray, ny: int, rhs: np.ndarray,
        ) -> np.ndarray:
    """Return the weights (n, nfield) of the B-splines at knots whose
    sum equals rhs at the knots.

    ``ny`` is the number of cells of the level in z. The matrix is sparse and
    is factorized once for all fields.
    """
    stride = ny + 1
    rows, cols, vals = [], [], []
    for dk, wk in ((-1, 1.0), (0, 4.0), (1, 1.0)):
        for dl, wl in ((-1, 1.0), (0, 4.0), (1, 1.0)):
            neighbour = (knots[:, 0] + dk) * stride + knots[:, 1] + dl
            pos = np.minimum(np.searchsorted(keys, neighbour), keys.size - 1)
            hit = keys[pos] == neighbour
            rows.append(np.nonzero(hit)[0])
            cols.append(pos[hit])
            vals.append(np.full(rows[-1].size, wk * wl / 36.0))
    matrix = sparse.csc_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(keys.size, keys.size),
    )
    return spla.splu(matrix).solve(rhs)


def get_sparse_weights(
    keys: np.ndarray, weights: np.ndarray, ny: int
) -> Weights:
    """Return the weights of a level with active knots ``keys``. The weights
    of other knots are zero."""

    def lookup(k: np.ndarray, l: np.ndarray) -> np.ndarray:
        query = k * (ny + 1) + l
        flat = query.ravel()
        out = np.zeros((flat.size, weights.shape[1]))
        if keys.size:
            pos = np.minimum(np.searchsorted(keys, flat), keys.size - 1)
            hit = keys[pos] == flat
            out[hit] = weights[pos[hit]]
        return out.reshape(query.shape + (weights.shape[1],))

    return lookup


def get_weights_around(
        weights: Weights, i: np.ndarray, j: np.ndarray, first: int, last: int,
        ) -> np.ndarray:
    """Return the weights of the knots
    (i + first ... i + last, j + first ... j + last)"""
    offset = np.arange(first, last + 1)
    return weights(
        i[:, None, None] + offset[None, :, None],
        j[:, None, None] + offset[None, None, :],
    )


def get_spline_values(
        weights: Weights, u: np.ndarray, v: np.ndarray, nx: int, ny: int,
        ) -> np.ndarray:
    """Evaluate a level with nx x ny cells at points (u, v) given
    in units of its cells."""
    i = np.clip(np.floor(u).astype(np.int64), 0, nx - 1)
    j = np.clip(np.floor(v).astype(np.int64), 0, ny - 1)
    bu, _ = get_bspline_basis(u - i)
    bv, _ = get_bspline_basis(v - j)
    return np.einsum(
        "na,nb,nabf->nf", bu, bv, get_weights_around(weights, i, j, -1, 2)
    )


def get_knot_values(w: np.ndarray, hx: float, hy: float) -> np.ndarray:
    """Return the knot values ``(f, f_RR, f_zz, f_RRzz)`` at the corners 
    of a cell, from the weights of the B-splines centred at them.

    The knot values at the four corners of a cell determine the spline in the
    cell, which is the form the C code evaluates. ``w (..., m+2, n+2, nfield)``
    gives the knot values ``(..., m, n, nfield, 4)`` of the m x n knots
    between the outermost weights
    """

    def stencil(f: np.ndarray, coef: np.ndarray, axis: int) -> np.ndarray:
        n = f.shape[axis] - 2
        return np.sum([
            c * np.take(f, np.arange(i, i + n), axis=axis)
            for i, c in enumerate(coef)], axis=0
        )

    value = np.array([1.0, 4.0, 1.0]) / 6.0
    second = np.array([1.0, -2.0, 1.0])
    f_x = stencil(w, value, -3)
    f_xx = stencil(w, second / hx**2, -3)
    return np.stack([
        stencil(f_x, value, -2), stencil(f_xx, value, -2),
        stencil(f_x, second / hy**2, -2), stencil(f_xx, second / hy**2, -2),
    ], axis=-1)


def calculate_knot_values_in_cell(
        w: np.ndarray, tx: np.ndarray, ty: np.ndarray, hx: float, hy: float,
        ) -> np.ndarray:
    """Return the knot values ``(f, f_RR, f_zz, f_RRzz)`` of a coarser level at
    the knots of a patch inside one of its cells.

    ``w (n, 4, 4, nfield)`` are the weights of the B-splines that overlap each
    cell, of size (hx, hy). tx and ty are the positions
    of the patch knots within the cell in [0, 1]
    """
    bx, bxx = get_bspline_basis(tx)
    by, byy = get_bspline_basis(ty)
    f_x = np.einsum("pia,pabf->pibf", bx, w)
    f_xx = np.einsum("pia,pabf->pibf", bxx, w) / hx**2
    return np.stack([
        np.einsum("pjb,pibf->pijf", by, f_x),
        np.einsum("pjb,pibf->pijf", by, f_xx),
        np.einsum("pjb,pibf->pijf", byy, f_x) / hy**2,
        np.einsum("pjb,pibf->pijf", byy, f_xx) / hy**2,
    ], axis=-1)


# pylint: disable=too-many-arguments
def calculate_refinement_level_weights(
        get_fields: Callable[[np.ndarray, np.ndarray], np.ndarray],
        rlim: np.ndarray,
        zlim: np.ndarray,
        h: np.ndarray,
        patches: np.ndarray,
        nx: int,
        ny: int,
        nfield: int,
        coarser_values: Callable[[np.ndarray, np.ndarray], np.ndarray],
        ) -> Weights:
    """Return the B-spline weights of refinement level 1 or 2.

    A refinement level adds what the coarser levels miss. Its weights are
    chosen so that, at each of its knots, the coarser levels plus this level
    equal the fields from ``get_fields``. Only the B-splines that fit entirely
    inside the patches get a weight, so the level adds nothing outside them.

    Parameters
    ----------
    get_fields : callable
        ``get_fields(r, z)`` returning the stored fields
        ``(n, nfield)``.
    rlim, zlim : np.ndarray
        Box limits.
    h : np.ndarray
        Cell size ``(dR, dz)`` of this level.
    patches : np.ndarray
        The patches of this level ``(n, 2)``, given as the refined cells of
        the coarser level.
    nx, ny : int
        Number of cells of the coarser level in R and z.
    nfield : int
        Number of stored fields.
    coarser_values : callable
        ``coarser_values(r, z)`` returning the sum of the coarser levels.

    Returns
    -------
    get_weights : callable
        ``get_weights(k, l)`` returning the weights at the knots ``(k, l)`` of
        this level; zero for knots whose B-spline is not used.
    """
    keys, knots = get_active_knots(patches, nx, ny)
    if keys.size == 0:
        return get_sparse_weights(keys, np.zeros((0, nfield)), DIM * ny)
    r = rlim[0] + knots[:, 0] * h[0]
    z = zlim[0] + knots[:, 1] * h[1]
    missing = get_fields(r, z) - coarser_values(r, z)
    return get_sparse_weights(
        keys, solve_collocation(keys, knots, DIM * ny, missing), DIM * ny
    )


# pylint: disable=too-many-locals
def build_quadtree2d_from_given_cells(
        get_fields: Callable[[np.ndarray, np.ndarray], np.ndarray],
        rlim: np.ndarray,
        zlim: np.ndarray,
        nx0: int,
        ny0: int,
        split1: npt.ArrayLike,
        split2: npt.ArrayLike,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Fit a tree with the given split cells to the fields from
    ``get_fields``.

    Parameters
    ----------
    get_fields : callable
        ``get_fields(r, z)`` returning the stored fields
        ``(n, nfield)`` at points ``(n,)``.
    rlim, zlim : np.ndarray
        Box limits.
    nx0, ny0 : int
        Number of coarse cells in R and z (at least 4).
    split1 : np.ndarray
        Coarse cells ``(i0, j0)`` ``(n, 2)`` split into level 1.
    split2 : np.ndarray
        Level-1 cells ``(i1, j1)`` ``(n, 2)`` split into level 2. They must be
        at least 3 level-1 cells from the box edge.

    Returns
    -------
    root, tab1, c0, cn : np.ndarray
        The arrays of :class:`.BfieldQuadtree2D`.
    """
    if nx0 < 4 or ny0 < 4:
        raise ValueError(f"nx0 and ny0 must be at least 4, got {nx0}, {ny0}.")
    split1 = np.reshape(split1, (-1, 2)).astype(np.int64)
    split2 = np.reshape(split2, (-1, 2)).astype(np.int64)
    if np.any(split1 < 0) or np.any(split1 >= [nx0, ny0]):
        raise ValueError("Cells in split1 must be coarse cells of the box.")
    if np.any(split2 < 3) or np.any(split2 > [DIM * nx0 - 4, DIM * ny0 - 4]):
        raise ValueError(
            "Cells in split2 must be level-1 cells at least 3 cells from the "
            "box edge."
        )
    root, tab1, cells1, cells2 = get_patch_layout(nx0, ny0, split1, split2)
    h0 = np.array([(rlim[1] - rlim[0]) / nx0, (zlim[1] - zlim[0]) / ny0])

    i, j = np.meshgrid(np.arange(nx0 + 1), np.arange(ny0 + 1), indexing="ij")
    f0 = get_fields(
        rlim[0] + i.ravel() * h0[0], zlim[0] + j.ravel() * h0[1]
    )
    nfield = f0.shape[1]
    w0 = get_interpolation_weights_1d(f0.reshape(nx0 + 1, ny0 + 1, nfield))
    w0 = np.swapaxes(get_interpolation_weights_1d(np.swapaxes(w0, 0, 1)), 0, 1)

    def get_coarse_weights(k: np.ndarray, l: np.ndarray) -> np.ndarray:
        return w0[k + 1, l + 1]

    def level_values(get_weights, refinement):
        """Return the values at points (r, z) of a level with ``refinement``
        cells per coarse cell."""
        h = h0 / refinement

        def values(r: np.ndarray, z: np.ndarray) -> np.ndarray:
            return get_spline_values(
                get_weights, (r - rlim[0]) / h[0], (z - zlim[0]) / h[1],
                refinement * nx0, refinement * ny0,
            )

        return values

    coarse_values = level_values(get_coarse_weights, 1)
    get_level1_weights = calculate_refinement_level_weights(
        get_fields, rlim, zlim, h0 / DIM, cells1, nx0, ny0, nfield,
        coarse_values,
    )
    level1_values = level_values(get_level1_weights, DIM)
    get_level2_weights = calculate_refinement_level_weights(
        get_fields, rlim, zlim, h0 / DIM**2, cells2, DIM * nx0,
        DIM * ny0, nfield,
        lambda r, z: coarse_values(r, z) + level1_values(r, z),
    )

    t = np.linspace(0.0, 1.0, DIM + 1)
    c0 = get_knot_values(w0, *h0)
    cn = np.empty(
        (cells1.shape[0] + cells2.shape[0], DIM + 1, DIM + 1, nfield, 4)
    )
    t1 = np.broadcast_to(t, (cells1.shape[0], DIM + 1))
    cn[:cells1.shape[0]] = calculate_knot_values_in_cell(
        get_weights_around(
            get_coarse_weights, cells1[:, 0], cells1[:, 1], -1, 2
        ),
        t1, t1, *h0,
    ) + get_knot_values(
        get_weights_around(
            get_level1_weights, DIM * cells1[:, 0], DIM * cells1[:, 1], -1,
            DIM + 1,
        ), *h0 / DIM,
    )
    parent, local = cells2 // DIM, cells2 % DIM
    t2 = np.broadcast_to(t, (cells2.shape[0], DIM + 1))
    cn[cells1.shape[0]:] = calculate_knot_values_in_cell(
        get_weights_around(
            get_coarse_weights, parent[:, 0], parent[:, 1], -1, 2
        ),
        (local[:, 0, None] + t) / DIM, (local[:, 1, None] + t) / DIM, *h0,
    ) + calculate_knot_values_in_cell(
        get_weights_around(
            get_level1_weights, cells2[:, 0], cells2[:, 1], -1, 2
        ),
        t2, t2, *h0 / DIM,
    ) + get_knot_values(
        get_weights_around(
            get_level2_weights, DIM * cells2[:, 0], DIM * cells2[:, 1], -1,
            DIM + 1,
        ), *h0 / DIM**2,
    )
    return root, tab1, c0, cn


def calculate_derivatives(
        field: Field,
        r: np.ndarray,
        z: np.ndarray,
        rlim: np.ndarray,
        zlim: np.ndarray,
        ) -> tuple[np.ndarray, np.ndarray]:
    """Return the R and z derivatives ``(n, 4)`` of the field from
    second-order finite differences.

    The field may be undefined outside the box, so near the box edges the
    differences are one-sided.
    """
    step = 1e-6 * max(rlim[1] - rlim[0], zlim[1] - zlim[0])
    derivatives = []
    for dr, dz, x, lim in ((step, 0.0, r, rlim), (0.0, step, z, zlim)):
        # Shift the three-point stencil inward at the edges
        s = (x - step < lim[0]).astype(float) - (x + step > lim[1])
        f0, f2 = (
            field(r + (s + k) * dr, z + (s + k) * dz) for k in (-1, 1)
        )
        derivative = (f2 - f0) / (2 * step)
        # The middle point is needed only where the stencil is shifted
        e = s != 0
        if np.any(e):
            f1 = field(r[e] + s[e] * dr, z[e] + s[e] * dz)
            derivative[e] -= s[e, None] * (f2[e] - 2 * f1 + f0[e]) / step
        derivatives.append(derivative)
    return derivatives[0], derivatives[1]


def get_leaf_cells(root: np.ndarray, tab1: np.ndarray) -> np.ndarray:
    """Return the leaf cells as rows ``(level, x, y)``, where ``(x, y)`` is the
    lower knot in units of the coarse cell size."""
    i0, j0 = np.nonzero(root < 0)
    cells = [np.column_stack((np.zeros(i0.size), i0, j0))]

    i0, j0 = np.nonzero(root >= 0)
    sub = tab1[root[i0, j0]]
    p, k = np.nonzero(sub < 0)
    cells.append(np.column_stack((
        np.ones(p.size), i0[p] + (k // DIM) / DIM, j0[p] + (k % DIM) / DIM,
    )))

    p, k = np.nonzero(sub >= tab1.shape[0])
    k2 = np.arange(NCHILD)
    x = (i0[p] + (k // DIM) / DIM)[:, None] + (k2 // DIM) / DIM**2
    y = (j0[p] + (k % DIM) / DIM)[:, None] + (k2 % DIM) / DIM**2
    cells.append(np.column_stack((np.full(x.size, 2.0), x.ravel(), y.ravel())))
    return np.concatenate(cells)


def get_sample_coords(cells: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return points ``(n, 2)`` in coarse-cell units where the cells are
    checked, and the index of the cell of each point.

    Each cell is checked at its knots, edge midpoints and 2 x 2 Gauss points.
    """
    t = np.union1d([0.0, 0.5, 1.0], 0.5 + np.array([-0.5, 0.5]) / np.sqrt(3))
    tx, ty = (x.ravel() for x in np.meshgrid(t, t, indexing="ij"))
    size = float(DIM) ** -cells[:, 0, None]
    points = np.stack([
        (cells[:, 1, None] + size * tx).ravel(),
        (cells[:, 2, None] + size * ty).ravel(),
    ], axis=-1)
    return points, np.repeat(np.arange(cells.shape[0]), tx.size)


def calculate_new_refined_cells(
        cells: np.ndarray, root: np.ndarray, tab1: np.ndarray,
        ) -> tuple[set, set]:
    """Return the coarse cells to split into level 1 and the level-1 cells to
    split into level 2 to reduce the error in the given leaf cells.

    Within 3 cells of an inner edge of a refined region, a finer level corrects
    the field only partly, so there the region is widened instead. Level 2 is
    kept 3 level-1 cells from the box edge, where it would be incomplete.
    """
    nx1, ny1 = DIM * root.shape[0], DIM * root.shape[1]
    near = [(di, dj) for di in range(-3, 4) for dj in range(-3, 4)]

    def in_level2(i1: int, j1: int) -> bool:
        p = root[i1 // DIM, j1 // DIM]
        return p >= 0 and tab1[p, (i1 % DIM) * DIM + j1 % DIM] >= 0

    def level2_allowed(i1: int, j1: int) -> bool:
        return 3 <= i1 <= nx1 - 4 and 3 <= j1 <= ny1 - 4

    split1: set[tuple[int, int]] = set()
    split2: set[tuple[int, int]] = set()
    for level, x, y in cells:
        if level == 0:
            split1.add((int(x), int(y)))
        elif level == 1:
            i1, j1 = round(x * DIM), round(y * DIM)
            widen = {
                ((i1 + di) // DIM, (j1 + dj) // DIM) for di, dj in near
                if 0 <= i1 + di < nx1 and 0 <= j1 + dj < ny1
                and root[(i1 + di) // DIM, (j1 + dj) // DIM] < 0
            }
            split1 |= widen
            if not widen and level2_allowed(i1, j1):
                split2.add((i1, j1))
        else:
            i2, j2 = round(x * DIM**2), round(y * DIM**2)
            split2 |= {
                ((i2 + di) // DIM, (j2 + dj) // DIM) for di, dj in near
                if level2_allowed((i2 + di) // DIM, (j2 + dj) // DIM)
                and not in_level2((i2 + di) // DIM, (j2 + dj) // DIM)
            }
    return split1, split2


# pylint: disable=too-many-arguments, too-many-locals
def build_quadtree2d(
        field: Field,
        rlim: np.ndarray,
        zlim: np.ndarray,
        nx0: int,
        ny0: int,
        psilimits: np.ndarray,
        evaluate_tree: Callable[..., np.ndarray],
        psi_tolerance: float,
        b_tolerance: float,
        jac_tolerance: float,
        split1: np.ndarray | None = None,
        split2: np.ndarray | None = None,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict]:
    """Build a tree of the field, refined until the error doesn't exceed the
    tolerances.

    Each pass fits the tree, compares it with the field in every leaf cell, and
    splits the cells whose error exceeds half the tolerance. The passes start
    from the cells given in ``split1`` and ``split2`` and end when nothing more
    can be split.

    Parameters
    ----------
    field : callable
        ``field(r, z)`` returning ``(psi, B_R, B_phi, B_z)`` at points ``(n,)``
        as an array ``(n, 4)``, in Wb/rad and T. Its derivatives are computed
        with finite differences, so it must be smooth.
    rlim, zlim : np.ndarray
        Box limits.
    nx0, ny0 : int
        Number of coarse cells in R and z (at least 4).
    psilimits : np.ndarray
        Poloidal flux on the axis and on the separatrix.
    evaluate_tree : callable
        ``evaluate_tree(root, tab1, c0, cn, r, z)`` returning the tree's
        ``(psi, B_R, B_phi, B_z, dB_R/dR, dB_R/dz, dB_phi/dR, dB_phi/dz,
        dB_z/dR, dB_z/dz)`` at points ``(n,)`` as an array ``(n, 10)``.
    psi_tolerance : float
        Maximum ``abs(delta psi) / abs(psi_sep - psi_axis)``.
    b_tolerance : float
        Maximum ``abs(delta B) / abs(B)``.
    jac_tolerance : float
        Maximum ``1 m * abs(delta grad B) / abs(B)``.
    split1 : np.ndarray, *optional*
        Coarse cells ``(i0, j0)`` ``(n, 2)`` that are always split into level
        1.
    split2 : np.ndarray, *optional*
        Level-1 cells ``(i1, j1)`` ``(n, 2)`` that are always split into level
        2. They must be at least 3 level-1 cells from the box edge.

    Returns
    -------
    root, tab1, c0, cn : np.ndarray
        The arrays of :class:`.BfieldQuadtree2D`.
    report : dict
        ``"passes"``, the numbers of level-1 and level-2 patches ``"n1"`` and
        ``"n2"``, the largest errors ``"max_error"`` of ``"psi"``, ``"b"`` and
        ``"jac"`` relative to their tolerances, and the number of cells whose
        error still exceeds the tolerance, ``"unmet"``. These are within 3
        level-1 cells of the box edge, where the tree cannot be refined fully;
        increase ``nx0`` and ``ny0`` to reduce them.
    """
    rlim = np.asarray(rlim, dtype=np.float64)
    zlim = np.asarray(zlim, dtype=np.float64)
    psinorm = np.abs(psilimits[1] - psilimits[0])
    tol = np.array([psi_tolerance, b_tolerance, jac_tolerance])
    h0 = np.array([(rlim[1] - rlim[0]) / nx0, (zlim[1] - zlim[0]) / ny0])

    def get_fields(
            r: np.ndarray, z: np.ndarray
            ) -> np.ndarray:
        values = field(r, z)
        d_r, d_z = calculate_derivatives(field, r, z, rlim, zlim)
        return np.stack([
            values[:, 0] - psilimits[0], r * values[:, 2],
            values[:, 1] + d_z[:, 0] / r, values[:, 3] - d_r[:, 0] / r,
        ], axis=-1)

    # The field and its R and z derivatives at the sample points. Most points
    # are sampled again in the next pass, so they are kept between passes.
    cached_keys = np.empty(0, dtype=np.int64)
    cached_values = np.empty((0, 12))

    def get_reference(points: np.ndarray) -> np.ndarray:
        nonlocal cached_keys, cached_values
        # The sample points are distinct on a grid of 2**-20 coarse cells
        grid = np.round(points * 2**20).astype(np.int64)
        keys, first, inverse = np.unique(
            grid[:, 0] * (ny0 * 2**20 + 1) + grid[:, 1],
            return_index=True, return_inverse=True,
        )
        new = ~np.isin(keys, cached_keys)
        if np.any(new):
            r = rlim[0] + points[first[new], 0] * h0[0]
            z = zlim[0] + points[first[new], 1] * h0[1]
            cached_keys = np.concatenate((cached_keys, keys[new]))
            cached_values = np.concatenate((cached_values, np.hstack(
                (field(r, z), *calculate_derivatives(field, r, z, rlim, zlim))
            )))
            order = np.argsort(cached_keys)
            cached_keys = cached_keys[order]
            cached_values = cached_values[order]
        return cached_values[np.searchsorted(cached_keys, keys)][inverse]

    refined_cells1: set[tuple[int, int]]
    refined_cells2: set[tuple[int, int]]

    refined_cells1, refined_cells2 = (
        set() if cells is None
        else set(map(tuple, np.reshape(cells, (-1, 2)).tolist()))
        for cells in (split1, split2)
    )

    npass = 0
    while True:
        npass += 1
        root, tab1, c0, cn = build_quadtree2d_from_given_cells(
            get_fields, rlim, zlim, nx0, ny0,
            list(refined_cells1), list(refined_cells2),
        )
        cells = get_leaf_cells(root, tab1)
        points, cell_of_point = get_sample_coords(cells)
        r = rlim[0] + points[:, 0] * h0[0]
        z = zlim[0] + points[:, 1] * h0[1]

        reference = get_reference(points)
        values, d_r, d_z = (
            reference[:, :4], reference[:, 4:8], reference[:, 8:]
        )
        b = values[:, 1:]
        jac = np.stack([
            d_r[:, 1], d_z[:, 1], d_r[:, 2], d_z[:, 2], d_r[:, 3], d_z[:, 3],
        ], axis=-1)

        tree_values = evaluate_tree(root, tab1, c0, cn, r, z) # call the c code
        bnorm = np.linalg.norm(b, axis=-1)
        error = np.stack([
            np.abs(tree_values[:, 0] - values[:, 0]) / psinorm,
            np.linalg.norm(tree_values[:, 1:4] - b, axis=-1) / bnorm,
            np.linalg.norm(tree_values[:, 4:] - jac, axis=-1) / bnorm,
        ], axis=-1) / tol
        cell_error = np.zeros((cells.shape[0], 3))
        np.maximum.at(cell_error, cell_of_point, error)

        if npass == MAX_PASSES:
            break

        new1, new2 = calculate_new_refined_cells(
            cells[np.any(cell_error > 0.5, axis=1)], root, tab1
        )
        if not new1 and not new2:
            break
        refined_cells1 |= new1
        refined_cells2 |= new2

    report = {
        "passes": npass,
        "n1": tab1.shape[0],
        "n2": cn.shape[0] - tab1.shape[0],
        "max_error": dict(zip(["psi", "b", "jac"], cell_error.max(axis=0))),
        "unmet": int(np.sum(np.any(cell_error > 1.0, axis=1))),
    }
    return root, tab1, c0, cn, report
