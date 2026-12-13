"""Builder for the adaptive spline tree of :class:`.BfieldQuadtree2D`.

The tree is a hierarchical cubic B-spline on three levels. The box is divided
into ``nx0`` x ``ny0`` coarse cells, any of which can be split into a patch of
8 x 8 level-1 cells, any of which can again be split into a patch of 8 x 8
level-2 cells. A level-1 or level-2 B-spline is used only if its whole 4 x 4
cell support lies in split cells, which keeps the sum of the levels C2
everywhere. Each level fits what the coarser levels leave, and the sum is
stored at the corners of every cell as ``(f, f_RR, f_zz, f_RRzz)``, which the C
code interpolates as a compact bicubic spline.

:func:`build_quadtree2d` splits the cells where the tree differs from the given
field by more than the tolerances.
"""
from typing import Callable, NamedTuple

import numpy as np
import numpy.typing as npt
from scipy import linalg, sparse
from scipy.sparse import linalg as spla

DIM = 8                # Cells per patch edge
NPT = DIM + 1          # Points per patch edge
NCHILD = DIM * DIM     # Cells per patch
MAX_PASSES = 10

TOLERANCES = {"psi": 1e-6, "b": 1e-5, "jac": 1e-4}
"""Default maximum errors of :func:`build_quadtree2d`.

``psi``: abs(delta psi) / abs(psi_sep - psi_axis).
``b``: abs(delta B) / abs(B).
``jac``: 1 m * abs(delta grad B) / abs(B).
"""

Field = Callable[[np.ndarray, np.ndarray], np.ndarray]
"""``field(r, z)`` returning ``(psi, B_R, B_phi, B_z)`` at points ``(n,)``
as an array ``(n, 4)``."""

# Weights of the B-splines centred at knots (k, l) of a level
Weights = Callable[[np.ndarray, np.ndarray], np.ndarray]


class QuadtreeArrays(NamedTuple):
    """The arrays of :class:`.BfieldQuadtree2D`."""

    root: np.ndarray
    tab1: np.ndarray
    c0: np.ndarray
    cn: np.ndarray


def _morton2d(i: np.ndarray, j: np.ndarray) -> np.ndarray:
    """Return the Morton (Z-order) keys of non-negative integers ``(i, j)``."""

    def split_bits(v: np.ndarray) -> np.ndarray:
        v = np.asarray(v, dtype=np.uint64)
        v = (v | (v << np.uint64(16))) & np.uint64(0x0000FFFF0000FFFF)
        v = (v | (v << np.uint64(8))) & np.uint64(0x00FF00FF00FF00FF)
        v = (v | (v << np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
        v = (v | (v << np.uint64(2))) & np.uint64(0x3333333333333333)
        v = (v | (v << np.uint64(1))) & np.uint64(0x5555555555555555)
        return v

    return split_bits(i) | (split_bits(j) << np.uint64(1))


def _bspline_basis(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return the values and second derivatives ``(..., 4)`` of the four
    uniform cubic B-splines nonzero in a cell, at ``t`` in [0, 1] of the cell.

    The B-splines are centred at the knots -1, 0, 1 and 2 of the cell.
    """
    s = 1.0 - t
    b = np.stack([
        s**3, 4.0 - 6.0 * t**2 + 3.0 * t**3,
        1.0 + 3.0 * t + 3.0 * t**2 - 3.0 * t**3, t**3,
    ], axis=-1) / 6.0
    b2 = np.stack([s, 3.0 * t - 2.0, 1.0 - 3.0 * t, t], axis=-1)
    return b, b2


def _interpolate_1d(values: np.ndarray) -> np.ndarray:
    """Return the weights ``(n+2, ...)`` of the not-a-knot cubic B-spline
    through ``values (n, ...)`` on uniform knots.

    Weight ``k+1`` belongs to the B-spline centred at knot ``k``.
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


def _patch_layout(
        nx0: int,
        ny0: int,
        split1: np.ndarray,
        split2: np.ndarray,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return ``root``, ``tab1`` and the cells ``(n1, 2)`` and ``(n2, 2)`` of
    the level-1 and level-2 patches, in the order they are stored.

    The level-1 patches cover ``split1`` and every coarse cell within 3
    level-1 cells of ``split2``, so that level 1 is fully used beneath level 2.
    """
    omega1 = np.zeros((nx0, ny0), dtype=bool)
    omega1[split1[:, 0], split1[:, 1]] = True
    for di in (-3, 3):
        for dj in (-3, 3):
            omega1[
                np.clip((split2[:, 0] + di) // DIM, 0, nx0 - 1),
                np.clip((split2[:, 1] + dj) // DIM, 0, ny0 - 1),
            ] = True

    # Level-1 patches in Morton order of their cell, level-2 patches by
    # parent and then in Morton order within it
    cells1 = np.argwhere(omega1)
    cells1 = cells1[np.argsort(_morton2d(cells1[:, 0], cells1[:, 1]))]
    n1 = cells1.shape[0]
    root = np.full((nx0, ny0), -1, dtype=np.int32)
    root[cells1[:, 0], cells1[:, 1]] = np.arange(n1)

    parent = root[split2[:, 0] // DIM, split2[:, 1] // DIM]
    local = split2 % DIM
    order = np.lexsort((_morton2d(local[:, 0], local[:, 1]), parent))
    cells2 = split2[order]
    tab1 = np.full((n1, NCHILD), -1, dtype=np.int32)
    tab1[parent[order], local[order, 0] * DIM + local[order, 1]] = (
        n1 + np.arange(cells2.shape[0])
    )
    return root, tab1, cells1, cells2


def _active_knots(
        patches: np.ndarray, nx: int, ny: int,
        ) -> tuple[np.ndarray, np.ndarray]:
    """Return the keys ``k * (8*ny + 1) + l`` and knots ``(n, 2)`` of the
    B-splines whose 4 x 4 cell support lies in the given patches.

    The patches are cells of the parent level, which has ``nx`` x ``ny``
    cells. A support spans at most two patches per axis, so it lies in the
    patches if the patches of its four corner cells exist.
    """
    stride = DIM * ny + 1
    offset = np.arange(NPT)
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


def _solve_collocation(
        keys: np.ndarray, knots: np.ndarray, ny: int, rhs: np.ndarray,
        ) -> np.ndarray:
    """Return the weights ``(n, nfield)`` of the B-splines at ``knots`` whose
    sum equals ``rhs`` at the knots.

    ``ny`` is the number of cells of the level in z. The matrix is symmetric,
    positive definite and has a condition number below 9, so conjugate
    gradients converge fast.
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
    matrix = sparse.csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(keys.size, keys.size),
    )
    weights = np.empty_like(rhs)
    for i in range(rhs.shape[1]):
        weights[:, i], info = spla.cg(matrix, rhs[:, i], rtol=1e-14, atol=0.0)
        if info != 0:
            raise RuntimeError("Conjugate gradients did not converge.")
    return weights


def _sparse_weights(keys: np.ndarray, weights: np.ndarray, ny: int) -> Weights:
    """Return the weights of a level with active knots ``keys``; the weights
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


def _weights_around(
        weights: Weights, i: np.ndarray, j: np.ndarray, first: int, last: int,
        ) -> np.ndarray:
    """Return the weights ``(n, m, m, nfield)`` of the knots
    ``(i + first ... i + last, j + first ... j + last)``."""
    offset = np.arange(first, last + 1)
    return weights(
        i[:, None, None] + offset[None, :, None],
        j[:, None, None] + offset[None, None, :],
    )


def _spline_values(
        weights: Weights, u: np.ndarray, v: np.ndarray, nx: int, ny: int,
        ) -> np.ndarray:
    """Evaluate a level with ``nx`` x ``ny`` cells at points ``(u, v)`` given
    in units of its cells."""
    i = np.clip(np.floor(u).astype(np.int64), 0, nx - 1)
    j = np.clip(np.floor(v).astype(np.int64), 0, ny - 1)
    bu, _ = _bspline_basis(u - i)
    bv, _ = _bspline_basis(v - j)
    return np.einsum(
        "na,nb,nabf->nf", bu, bv, _weights_around(weights, i, j, -1, 2)
    )


def _corner_data(w: np.ndarray, hx: float, hy: float) -> np.ndarray:
    """Return ``(f, f_RR, f_zz, f_RRzz)`` ``(..., nx, ny, nfield, 4)`` at the
    knots of the weights ``w (..., nx+2, ny+2, nfield)``, spaced ``(hx, hy)``.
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


def _cell_on_patch(
        w: np.ndarray, tx: np.ndarray, ty: np.ndarray, hx: float, hy: float,
        ) -> np.ndarray:
    """Return ``(f, f_RR, f_zz, f_RRzz)`` ``(n, 9, 9, nfield, 4)`` of the
    weights ``w (n, 4, 4, nfield)`` of a cell of size ``(hx, hy)`` at the
    points ``(tx, ty)`` ``(n, 9)`` of the cell."""
    bx, bxx = _bspline_basis(tx)
    by, byy = _bspline_basis(ty)
    f_x = np.einsum("pia,pabf->pibf", bx, w)
    f_xx = np.einsum("pia,pabf->pibf", bxx, w) / hx**2
    return np.stack([
        np.einsum("pjb,pibf->pijf", by, f_x),
        np.einsum("pjb,pibf->pijf", by, f_xx),
        np.einsum("pjb,pibf->pijf", byy, f_x) / hy**2,
        np.einsum("pjb,pibf->pijf", byy, f_xx) / hy**2,
    ], axis=-1)


# pylint: disable=too-many-locals
def fit_quadtree2d(
        target: Callable[[np.ndarray, np.ndarray], np.ndarray],
        rlim: np.ndarray,
        zlim: np.ndarray,
        nx0: int,
        ny0: int,
        split1: npt.ArrayLike,
        split2: npt.ArrayLike,
        ) -> QuadtreeArrays:
    """Fit a tree with the given split cells to the target.

    Parameters
    ----------
    target : callable
        ``target(r, z)`` returning the stored fields ``(n, nfield)`` at
        points ``(n,)``.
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
    tree : QuadtreeArrays
        The tree.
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
    root, tab1, cells1, cells2 = _patch_layout(nx0, ny0, split1, split2)
    h0 = np.array([(rlim[1] - rlim[0]) / nx0, (zlim[1] - zlim[0]) / ny0])

    i, j = np.meshgrid(np.arange(nx0 + 1), np.arange(ny0 + 1), indexing="ij")
    f0 = target(rlim[0] + i.ravel() * h0[0], zlim[0] + j.ravel() * h0[1])
    nfield = f0.shape[1]
    w0 = _interpolate_1d(f0.reshape(nx0 + 1, ny0 + 1, nfield))
    w0 = np.swapaxes(_interpolate_1d(np.swapaxes(w0, 0, 1)), 0, 1)

    def level0(k: np.ndarray, l: np.ndarray) -> np.ndarray:
        return w0[k + 1, l + 1]

    def fit_level(patches: np.ndarray, per_coarse: int, coarser: list[tuple[Weights, int]]):
        """Fit a level with ``per_coarse`` cells per coarse cell to what the
        coarser levels, given as ``(weights, per_coarse)``, leave."""
        nx, ny = per_coarse * nx0, per_coarse * ny0
        keys, knots = _active_knots(patches, nx // DIM, ny // DIM)
        if keys.size == 0:
            return _sparse_weights(keys, np.zeros((0, nfield)), ny)
        h = h0 / per_coarse
        rhs = target(
            rlim[0] + knots[:, 0] * h[0], zlim[0] + knots[:, 1] * h[1]
        )
        for weights, n in coarser:
            u, v = knots.T * n / per_coarse
            rhs -= _spline_values(weights, u, v, n * nx0, n * ny0)
        return _sparse_weights(
            keys, _solve_collocation(keys, knots, ny, rhs), ny
        )

    level1 = fit_level(cells1, DIM, [(level0, 1)])
    level2 = fit_level(cells2, DIM**2, [(level0, 1), (level1, DIM)])

    t = np.linspace(0.0, 1.0, NPT)
    c0 = _corner_data(w0, *h0)
    cn = np.empty((cells1.shape[0] + cells2.shape[0], NPT, NPT, nfield, 4))
    t1 = np.broadcast_to(t, (cells1.shape[0], NPT))
    cn[:cells1.shape[0]] = _cell_on_patch(
        _weights_around(level0, cells1[:, 0], cells1[:, 1], -1, 2),
        t1, t1, *h0,
    ) + _corner_data(
        _weights_around(
            level1, DIM * cells1[:, 0], DIM * cells1[:, 1], -1, NPT
        ), *h0 / DIM,
    )
    parent, local = cells2 // DIM, cells2 % DIM
    t2 = np.broadcast_to(t, (cells2.shape[0], NPT))
    cn[cells1.shape[0]:] = _cell_on_patch(
        _weights_around(level0, parent[:, 0], parent[:, 1], -1, 2),
        (local[:, 0, None] + t) / DIM, (local[:, 1, None] + t) / DIM, *h0,
    ) + _cell_on_patch(
        _weights_around(level1, cells2[:, 0], cells2[:, 1], -1, 2),
        t2, t2, *h0 / DIM,
    ) + _corner_data(
        _weights_around(
            level2, DIM * cells2[:, 0], DIM * cells2[:, 1], -1, NPT
        ), *h0 / DIM**2,
    )
    return QuadtreeArrays(root=root, tab1=tab1, c0=c0, cn=cn)


def _derivatives(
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
        f0, f1, f2 = (
            field(r + (s + k) * dr, z + (s + k) * dz) for k in (-1, 0, 1)
        )
        s = s[:, None]
        derivatives.append(
            (f2 - f0) / (2 * step) - s * (f2 - 2 * f1 + f0) / step
        )
    return derivatives[0], derivatives[1]


def _leaf_cells(root: np.ndarray, tab1: np.ndarray) -> np.ndarray:
    """Return the leaf cells as rows ``(level, x, y)``, where ``(x, y)`` is the
    lower corner in units of the coarse cell size."""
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


def _sample_points(cells: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return points ``(n, 2)`` in coarse-cell units where the cells are
    checked, and the index of the cell of each point.

    Each cell is checked at its corners, edge midpoints and 2 x 2 Gauss points.
    """
    t = np.union1d([0.0, 0.5, 1.0], 0.5 + np.array([-0.5, 0.5]) / np.sqrt(3))
    tx, ty = (x.ravel() for x in np.meshgrid(t, t, indexing="ij"))
    size = float(DIM) ** -cells[:, 0, None]
    points = np.stack([
        (cells[:, 1, None] + size * tx).ravel(),
        (cells[:, 2, None] + size * ty).ravel(),
    ], axis=-1)
    return points, np.repeat(np.arange(cells.shape[0]), tx.size)


def _cells_to_split(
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
        evaluate_tree: Callable[
            [QuadtreeArrays, np.ndarray, np.ndarray], np.ndarray
        ],
        residual: bool = False,
        tolerances: dict[str, float] | None = None,
        split1: np.ndarray | None = None,
        split2: np.ndarray | None = None,
        ) -> tuple[QuadtreeArrays, dict]:
    """Build a tree of the field, refined wherever its error exceeds the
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
        ``evaluate_tree(tree, r, z)`` returning the tree's ``(psi, B_R, B_phi,
        B_z, dB_R/dR, dB_R/dz, dB_phi/dR, dB_phi/dz, dB_z/dR, dB_z/dz)`` at
        points ``(n,)`` as an array ``(n, 10)``.
    residual : bool, *optional*
        Also store the part of ``(B_R, B_z)`` not given by psi.

        Otherwise B_R and B_z are given by psi alone, which keeps the field
        divergence-free, and ValueError is raised if the field's B_R and B_z
        differ from them by more than the tolerance.
    tolerances : dict, *optional*
        Maximum errors, with keys and defaults as in :data:`TOLERANCES`.
    split1 : np.ndarray, *optional*
        Coarse cells ``(i0, j0)`` ``(n, 2)`` that are always split into level
        1.
    split2 : np.ndarray, *optional*
        Level-1 cells ``(i1, j1)`` ``(n, 2)`` that are always split into level
        2. They must be at least 3 level-1 cells from the box edge.

    Returns
    -------
    tree : QuadtreeArrays
        The tree.
    report : dict
        ``"passes"``, the numbers of level-1 and level-2 patches ``"n1"`` and
        ``"n2"``, the largest errors ``"max_error"`` of each quantity relative
        to its tolerance, and the number of cells whose error still exceeds
        the tolerance, ``"unmet"``. These are within 3 level-1 cells of the box
        edge, where the tree cannot be refined fully; increase ``nx0`` and
        ``ny0`` to reduce them.
    """
    rlim = np.asarray(rlim, dtype=np.float64)
    zlim = np.asarray(zlim, dtype=np.float64)
    psinorm = np.abs(psilimits[1] - psilimits[0])
    tol = np.array([
        (tolerances or {}).get(k, v) for k, v in TOLERANCES.items()
    ])
    h0 = np.array([(rlim[1] - rlim[0]) / nx0, (zlim[1] - zlim[0]) / ny0])

    def target(r: np.ndarray, z: np.ndarray) -> np.ndarray:
        values = field(r, z)
        fields = [values[:, 0] - psilimits[0], r * values[:, 2]]
        if residual:
            d_r, d_z = _derivatives(field, r, z, rlim, zlim)
            fields += [
                values[:, 1] + d_z[:, 0] / r, values[:, 3] - d_r[:, 0] / r,
            ]
        return np.stack(fields, axis=-1)

    s1: set[tuple[int, int]]
    s2: set[tuple[int, int]]

    s1, s2 = (
        set() if cells is None
        else set(map(tuple, np.reshape(cells, (-1, 2)).tolist()))
        for cells in (split1, split2)
    )

    npass = 0
    while True:
        npass += 1
        tree = fit_quadtree2d(
            target, rlim, zlim, nx0, ny0, list(s1), list(s2)
        )
        cells = _leaf_cells(tree.root, tree.tab1)
        points, cell_of_point = _sample_points(cells)
        r = rlim[0] + points[:, 0] * h0[0]
        z = zlim[0] + points[:, 1] * h0[1]

        values = field(r, z)
        d_r, d_z = _derivatives(field, r, z, rlim, zlim)
        b = values[:, 1:]
        if not residual:
            # The tree's B_R and B_z are given by psi
            b_psi = np.stack(
                [-d_z[:, 0] / r, values[:, 2], d_r[:, 0] / r], axis=-1
            )
            mismatch = np.linalg.norm(b - b_psi, axis=-1)
            if np.any(mismatch > tol[1] * np.linalg.norm(b, axis=-1)):
                raise ValueError(
                    "B_R and B_z of the field differ from those given by psi "
                    "by more than the tolerance of B. Store the difference "
                    "with residual=True or raise the tolerance."
                )
            b = b_psi
        jac = np.stack([
            d_r[:, 1], d_z[:, 1], d_r[:, 2], d_z[:, 2], d_r[:, 3], d_z[:, 3],
        ], axis=-1)

        tree_values = evaluate_tree(tree, r, z)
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

        new1, new2 = _cells_to_split(
            cells[np.any(cell_error > 0.5, axis=1)], tree.root, tree.tab1
        )
        if not new1 and not new2:
            break
        s1 |= new1
        s2 |= new2

    report = {
        "passes": npass,
        "n1": tree.tab1.shape[0],
        "n2": tree.cn.shape[0] - tree.tab1.shape[0],
        "max_error": dict(zip(TOLERANCES, cell_error.max(axis=0))),
        "unmet": int(np.sum(np.any(cell_error > 1.0, axis=1))),
    }
    return tree, report
