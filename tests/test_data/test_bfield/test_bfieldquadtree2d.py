"""Tests for BfieldQuadtree2D and its builder."""

import numpy as np
import pytest
import unyt
from numpy.polynomial import polynomial

from a5py.engine.interpolate import evaluate
from a5py.physlib.quadtree2d import _leaf_cells, fit_quadtree2d
from a5py.templates import BfieldToQuadtree, GriddedBfieldToQuadtree

RLIM = np.array([4.0, 8.0])
ZLIM = np.array([-2.0, 2.0])
AXISRZ = np.array([6.0, 0.0]) * unyt.m
PSILIMITS = np.array([0.0, 2.0]) * unyt.Wb / unyt.rad
QUANTITIES = (
    "psi", "br", "bphi", "bz", "brdr", "brdz", "bphidr", "bphidz", "bzdr",
    "bzdz",
)
# Loose tolerances keep the trees small and the tests fast
TOLERANCES = {
    "psi_tolerance": 1e-4, "b_tolerance": 1e-3, "jac_tolerance": 1e-2,
}


def _evaluate(leaf, r, z):
    """Evaluate a field input at points (r, z)."""
    values = evaluate(
        r * unyt.m, 0 * unyt.rad, z * unyt.m, 0 * unyt.s, *QUANTITIES,
        bfield=leaf,
    )
    return {q: v.v for q, v in zip(QUANTITIES, values)}


def _preview(ascot, root, tab1, c0, cn):
    """Create a preview input of a tree."""
    return ascot.data.create_bfieldquadtree2d(
        RLIM * unyt.m, ZLIM * unyt.m, AXISRZ, PSILIMITS, root, tab1, c0, cn,
        preview=True,
    )


def _random_points(n=2000):
    rng = np.random.default_rng(0)
    return rng.uniform(RLIM[0], RLIM[1], n), rng.uniform(ZLIM[0], ZLIM[1], n)


def _bump(extra_bz=0.0):
    """Circular field with a local bump in psi, optionally with a uniform B_z
    not given by psi."""

    def field(r, z):
        g = 0.01 * np.exp(-((r - 6.2)**2 + (z - 0.3)**2) / 0.01)
        psi = 0.5 * ((r - 6.0)**2 + z**2) + g
        psi_r = r - 6.0 - 200.0 * (r - 6.2) * g
        psi_z = z - 200.0 * (z - 0.3) * g
        return np.stack(
            [psi, -psi_z / r, 30.0 / r, psi_r / r + extra_bz], axis=-1
        )

    return field


def _bump_target(r, z):
    """Stored fields (psi - psi_axis, R*B_phi) of the bump field."""
    values = _bump()(r, z)
    return np.stack([values[:, 0], r * values[:, 2]], axis=-1)


def _relative_b_error(leaf, field, r, z):
    q = _evaluate(leaf, r, z)
    b = field(r, z)[:, 1:]
    return np.linalg.norm(
        np.stack([q["br"], q["bphi"], q["bz"]], axis=-1) - b, axis=-1
    ) / np.linalg.norm(b, axis=-1)


def test_bicubic_is_exact(ascot):
    """A bicubic psi is reproduced exactly on every level."""
    coef = np.random.default_rng(1).normal(size=(4, 4)) * 0.1

    def psi(r, z, dr=0, dz=0):
        c = polynomial.polyder(coef, dr, axis=0)
        c = polynomial.polyder(c, dz, axis=1)
        return polynomial.polyval2d(r - 6.0, z, c)

    def target(r, z):
        return np.stack([psi(r, z), np.full_like(r, 30.0)], axis=-1)

    root, tab1, c0, cn = fit_quadtree2d(
        target, RLIM, ZLIM, 8, 8, [(3, 3), (3, 4), (4, 4)],
        [(28, 28), (29, 28)],
    )
    assert np.any(tab1 >= 0)

    r, z = _random_points()
    q = _evaluate(_preview(ascot, root, tab1, c0, cn), r, z)
    np.testing.assert_allclose(q["psi"], psi(r, z), atol=1e-10)
    np.testing.assert_allclose(q["br"], -psi(r, z, dz=1) / r, atol=1e-10)
    np.testing.assert_allclose(q["bz"], psi(r, z, dr=1) / r, atol=1e-10)
    np.testing.assert_allclose(q["brdz"], -psi(r, z, dz=2) / r, atol=1e-9)
    np.testing.assert_allclose(q["bzdz"], psi(r, z, 1, 1) / r, atol=1e-9)
    np.testing.assert_allclose(
        q["bzdr"], psi(r, z, dr=2) / r - psi(r, z, dr=1) / r**2, atol=1e-9
    )


def test_c2_across_cell_edges(ascot):
    """psi and its first and second derivatives are continuous across every
    cell edge, including the edges of patches."""
    root, tab1, c0, cn = fit_quadtree2d(
        _bump_target, RLIM, ZLIM, 8, 8, [(4, 4), (4, 5), (5, 4)],
        [(35, 36), (36, 36)],
    )
    leaf = _preview(ascot, root, tab1, c0, cn)
    h0 = (RLIM[1] - RLIM[0]) / 8

    # Midpoints of the inner edges of every leaf cell and their normals
    cells = _leaf_cells(root, tab1)
    size = 8.0 ** -cells[:, 0]
    points, normals = [], []
    for x, y, normal in [
        (cells[:, 1] + size, cells[:, 2] + size / 2, (1.0, 0.0)),
        (cells[:, 1] + size / 2, cells[:, 2] + size, (0.0, 1.0)),
    ]:
        inner = (x < 8) & (y < 8)
        points.append(np.column_stack((x[inner], y[inner])) * h0)
        normals.append(np.tile(normal, (np.sum(inner), 1)))
    points = np.concatenate(points) + [RLIM[0], ZLIM[0]]
    normals = np.concatenate(normals)

    def jumps(eps):
        a = _evaluate(leaf, *(points + eps * normals).T)
        b = _evaluate(leaf, *(points - eps * normals).T)
        return {q: np.max(np.abs(a[q] - b[q])) for q in a}

    # A smooth field changes in proportion to the distance, a jump does not
    large, small = jumps(1e-7), jumps(1e-9)
    scale = _evaluate(leaf, *points.T)
    for q in ("psi", "br", "bz", "brdr", "brdz", "bzdr", "bzdz"):
        assert small[q] <= 0.02 * large[q] + 1e-10 * np.max(np.abs(scale[q]))


@pytest.mark.parametrize(
    "ascot",
    [
        pytest.param(True, id="with-file"),
        pytest.param(False, id="no-file"),
    ],
    indirect=True,
)
@pytest.mark.parametrize("residual", [False, True])
def test_create_bfieldquadtree2d(ascot, helpers, residual):
    """Test creation, properties, export, HDF5 and evaluation of the input."""
    field = _bump(extra_bz=0.01 if residual else 0.0)
    template = BfieldToQuadtree(
        ascot, field, RLIM * unyt.m, ZLIM * unyt.m, 8, 8, AXISRZ, PSILIMITS,
        residual=residual, **TOLERANCES,
    )
    obj = ascot.data.create_bfieldquadtree2d(**template.data)
    out = obj.export()
    assert set(out.keys()) == {
        "rlim", "zlim", "axisrz", "psilimits", "root", "tab1", "c0", "cn",
    }
    nfield = 4 if residual else 2
    assert obj.root.shape == (8, 8)
    assert obj.c0.shape == (9, 9, nfield, 4)
    assert obj.cn.shape[1:] == (9, 9, nfield, 4)
    assert obj.cn.shape[0] > 0
    np.testing.assert_allclose(obj.rlim.v, RLIM)
    np.testing.assert_allclose(obj.zlim.v, ZLIM)
    np.testing.assert_allclose(obj.axisrz.v, AXISRZ.v)
    np.testing.assert_allclose(obj.psilimits.v, PSILIMITS.v)
    assert not obj.c0.flags.writeable
    assert out["c0"].flags.writeable

    # Evaluate (staged from the file if it was saved)
    if obj._cdata is None:
        obj.stage()
    ax_r, ax_z = helpers.bfield_eval_axis_rz(obj, np.array([0.0]))
    assert ax_r[0] == obj.axisrz[0]
    assert ax_z[0] == obj.axisrz[1]
    r, z = _random_points()
    error = _relative_b_error(obj, field, r, z)
    assert np.all(error < TOLERANCES["b_tolerance"])

    # The exported data recreates the input
    copy = ascot.data.create_bfieldquadtree2d(**out, preview=True)
    for name in ["root", "tab1", "c0", "cn"]:
        np.testing.assert_array_equal(getattr(copy, name), out[name])


def test_too_few_cells(ascot):
    """At least 4 coarse cells are needed per axis."""
    with pytest.raises(ValueError):
        BfieldToQuadtree(
            ascot, _bump(), RLIM * unyt.m, ZLIM * unyt.m, 3, 4, AXISRZ,
            PSILIMITS,
        )


def test_given_cells_are_split(ascot):
    """Cells given by the user are split even where the field does not need
    it, and level-2 cells at the box edge are refused."""
    args = (
        ascot, _bump(), RLIM * unyt.m, ZLIM * unyt.m, 8, 8, AXISRZ, PSILIMITS,
    )
    template = BfieldToQuadtree(*args, split1=[(0, 0)], split2=[(60, 60)])
    root, tab1 = template.data["root"], template.data["tab1"]
    assert root[0, 0] >= 0
    assert tab1[root[7, 7], (60 % 8) * 8 + 60 % 8] >= tab1.shape[0]

    with pytest.raises(ValueError):
        BfieldToQuadtree(*args, split2=[(2, 30)])


def test_smooth_field_is_not_refined(ascot):
    """A field the coarse cells represent exactly is not refined."""

    def field(r, z):
        return np.stack([
            0.5 * ((r - 6.0)**2 + z**2), -z / r, 30.0 / r, (r - 6.0) / r,
        ], axis=-1)

    template = BfieldToQuadtree(
        ascot, field, RLIM * unyt.m, ZLIM * unyt.m, 8, 8, AXISRZ, PSILIMITS,
    )
    assert template.report["n1"] == 0
    assert template.report["unmet"] == 0


def test_local_feature_is_refined_locally(ascot):
    """A local feature is refined around it until the tolerances are met."""
    field = _bump()
    template = BfieldToQuadtree(
        ascot, field, RLIM * unyt.m, ZLIM * unyt.m, 12, 12, AXISRZ, PSILIMITS,
        **TOLERANCES,
    )
    assert template.report["unmet"] == 0
    assert template.report["n2"] > 0
    assert max(template.report["max_error"].values()) <= 1
    assert 0 < np.sum(template.data["root"] >= 0) < 12 * 12 / 2

    r, z = _random_points()
    leaf = template.create_input(preview=True)
    error = _relative_b_error(leaf, field, r, z)
    assert np.all(error < TOLERANCES["b_tolerance"])


def test_residual(ascot):
    """B_R and B_z not given by psi raise an error, unless they are stored."""
    field = _bump(extra_bz=0.01)
    args = (
        ascot, field, RLIM * unyt.m, ZLIM * unyt.m, 12, 12, AXISRZ, PSILIMITS,
    )
    with pytest.raises(ValueError):
        BfieldToQuadtree(*args, **TOLERANCES)

    template = BfieldToQuadtree(*args, residual=True, **TOLERANCES)
    assert template.data["c0"].shape[2] == 4
    assert template.report["unmet"] == 0
    r, z = _random_points()
    leaf = template.create_input(preview=True)
    error = _relative_b_error(leaf, field, r, z)
    assert np.all(error < TOLERANCES["b_tolerance"])


def test_gridded_field(ascot):
    """A gridded field is stored as the interpolant of the grid."""
    rgrid = np.linspace(RLIM[0], RLIM[1], 161)
    zgrid = np.linspace(ZLIM[0], ZLIM[1], 161)
    rr, zz = np.meshgrid(rgrid, zgrid, indexing="ij")
    values = _bump()(rr.ravel(), zz.ravel()).reshape(rr.shape + (4,))
    template = GriddedBfieldToQuadtree(
        ascot, rgrid * unyt.m, zgrid * unyt.m,
        values[..., 0] * unyt.Wb / unyt.rad, values[..., 2] * unyt.T, 12, 12,
        AXISRZ, PSILIMITS, **TOLERANCES,
    )
    assert template.report["unmet"] == 0
    np.testing.assert_allclose(template.data["rlim"].v, RLIM)

    # The grid is fine enough that its interpolant is close to the field
    r, z = _random_points()
    leaf = template.create_input(preview=True)
    assert np.all(_relative_b_error(leaf, _bump(), r, z) < 1e-2)
