"""Test wall/triangular3d.py."""

import ctypes
import time

import pytest

import unyt
import numpy as np

from a5py.data import Wall
from a5py.libascot import LIBASCOT
from a5py.utils.arrayop import assert_input_validation


def create_triangles(origin, normal):
    """
    Create equilateral triangle(s) centered at origin, with circumradius 1.

    Parameters
    ----------
    origin : array_like, shape (3,) or (N, 3)
        Center(s) of the triangle(s).
    normal : array_like, shape (3,) or (N, 3)
        Normal vector(s) defining triangle orientation.

    Returns
    -------
    triangles : ndarray, shape (N, 3, 3)
        Coordinates of the three vertices of each triangle.
    """
    origin = np.asarray(origin, dtype=float)
    normal = np.asarray(normal, dtype=float)

    if origin.ndim == 1:
        origin = origin[None, :]
    if normal.ndim == 1:
        normal = normal[None, :]

    if origin.shape != normal.shape:
        raise ValueError("origin and normal must have matching shapes")

    # Normalize normal vectors
    norm = np.linalg.norm(normal, axis=1, keepdims=True)
    if np.any(norm == 0):
        raise ValueError("Normal vectors must be nonzero")
    normal = normal / norm

    # Select reference vectors not parallel to the normals
    reference = np.zeros_like(normal)
    reference[:, 0] = 1.0

    parallel = np.abs(normal[:, 0]) > 0.9
    reference[parallel] = [0.0, 1.0, 0.0]

    # Orthonormal basis of the triangle plane
    u = np.cross(normal, reference)
    u /= np.linalg.norm(u, axis=1, keepdims=True)

    v = np.cross(normal, u)

    # Three vertices at 120-degree intervals, radius = 1
    angles = np.array([0.0, 2.0 * np.pi / 3.0, 4.0 * np.pi / 3.0])

    directions = (
        np.cos(angles)[None, :, None] * u[:, None, :]
        + np.sin(angles)[None, :, None] * v[:, None, :]
    )

    triangles = origin[:, None, :] + directions

    return triangles


def sample_triangle_point(triangle):
    """
    Parameters
    ----------
    triangle : ndarray, shape (3, 3)
        Vertices of an equilateral triangle.

    Returns
    -------
    point : ndarray, shape (3,)
        Uniformly sampled point on the triangle.
    """

    triangle = np.asarray(triangle, dtype=float)

    if triangle.shape != (3, 3):
        raise ValueError("triangle must have shape (3, 3)")

    a, b, c = triangle
    root = np.sqrt(np.random.uniform())
    weight = np.random.uniform()
    return (1.0 - root) * a + root * (1.0 - weight) * b + root * weight * c


def create_sphere_triangles(radius=2.0, subdivisions=2):
    """Create an octahedral sphere mesh with vertices projected onto a sphere."""
    triangles = []
    for sx in (-1.0, 1.0):
        for sy in (-1.0, 1.0):
            for sz in (-1.0, 1.0):
                triangle = np.array(
                    [[sx, 0.0, 0.0], [0.0, sy, 0.0], [0.0, 0.0, sz]]
                )
                if np.dot(
                    np.cross(
                        triangle[1] - triangle[0],
                        triangle[2] - triangle[0],
                    ),
                    np.mean(triangle, axis=0),
                ) < 0.0:
                    triangle[[1, 2]] = triangle[[2, 1]]
                triangles.append(triangle)

    for _ in range(subdivisions):
        subdivided = []
        for a, b, c in triangles:
            ab = (a + b) / np.linalg.norm(a + b)
            bc = (b + c) / np.linalg.norm(b + c)
            ca = (c + a) / np.linalg.norm(c + a)
            subdivided.extend(
                [
                    [a, ab, ca],
                    [ab, b, bc],
                    [ca, bc, c],
                    [ab, bc, ca],
                ]
            )
        triangles = subdivided

    return radius * np.asarray(triangles)


def cartesian_to_rpz(point):
    point = np.asarray(point)
    return np.array(
        [np.hypot(point[0], point[1]), np.arctan2(point[1], point[0]), point[2]]
    )


def evaluate_cartesian_line(helpers, wall, start, end):
    start = cartesian_to_rpz(start)
    end = cartesian_to_rpz(end)
    return helpers.wall_eval_intersection(
        wall,
        np.array([start[0]]),
        np.array([end[0]]),
        np.array([start[1]]),
        np.array([end[1]]),
        np.array([start[2]]),
        np.array([end[2]]),
    )


@pytest.fixture
def data(request):
    vertices = request.param
    return {"vertices": vertices}


@pytest.mark.parametrize(
    "ascot",
    [
        pytest.param(True, id="with-file"),
        pytest.param(False, id="no-file"),
    ],
    indirect=True,
)
@pytest.mark.parametrize(
    "data, flags, labels, depth",
    [
        pytest.param(
            unyt.unyt_array(np.random.rand(4, 3, 3), "m"),
            None,
            None,
            None,
            id="noflags-nolabels",
        ),
        pytest.param(
            unyt.unyt_array(np.random.rand(4, 3, 3), "m"),
            np.array([1, 2, 2, 2], dtype="i4"),
            {"hasta": 1, "la": 2},
            3,
            id="flags-labels",
        ),
    ],
    indirect=["data"],
)
def test_walltriangular3d_init(ascot, data, flags, labels, depth):
    """Test object initialization.

    Check that properties return correct values which are immutable, and that
    the export method returns correct values.
    """
    if flags is not None:
        data.update({"flag": flags})

    if labels is not None:
        data.update({"labels": labels})

    if depth is not None:
        data.update({"octree_depth": depth})

    obj = ascot.data.create_walltriangular3d(**data)
    out = obj.export()

    if flags is None:
        assert np.allclose(obj.flag, 0)
    if labels is None:
        assert obj.labels == {"wall": 0}
    if depth is None:
        assert obj.octree_depth == 5

    for k, v in data.items():
        if k == "labels":
            assert getattr(obj, k) == v
            assert out[k] == v
        else:
            assert np.allclose(getattr(obj, k), v)
            assert np.allclose(out[k], v)
            assert not getattr(obj, k).flags.writeable
            if k != "octree_depth":
                assert out[k].flags.writeable

        with pytest.raises(AttributeError):
            setattr(obj, k, 0)

@pytest.mark.parametrize(
    "data, flags, labels, error",
    [
        pytest.param(
            unyt.unyt_array(np.random.rand(4, 3, 3), "m"),
            np.array([1, 2, 2, 2], dtype="i4"),
            None,
            ValueError,
            id="flags-nolabels",
        ),
        pytest.param(
            unyt.unyt_array(np.random.rand(4, 3, 3), "m"),
            None,
            {"hasta": 0, "la": 2},
            None,
            id="noflags-labels",
        ),
        pytest.param(
            unyt.unyt_array(np.random.rand(4, 3, 3), "m"),
            np.array([1, 2, 2, 2], dtype="i4"),
            {"hasta": 1,},
            ValueError,
            id="flags-missinglabels",
        ),
        pytest.param(
            unyt.unyt_array(np.random.rand(4, 3, 3), "m"),
            np.array([1, 2, 2, 2], dtype="i4"),
            {"hasta": 1, "la": 2, "vista": 3},
            None,
            id="flags-extralabels",
        ),
    ],
    indirect=["data"],
)
def test_walltriangular3d_init_labels(ascot, data, flags, labels, error):
    """Test object initialization.

    Check that properties return correct values which are immutable, and that
    the export method returns correct values.
    """
    if flags is not None:
        data.update({"flag": flags})

    if labels is not None:
        data.update({"labels": labels})

    if error is None:
        obj = ascot.data.create_walltriangular3d(**data)
        assert obj.labels == labels
    else:
        with pytest.raises(error):
            ascot.data.create_walltriangular3d(**data)


@pytest.mark.parametrize(
    "data, flags, labels",
    [
        pytest.param(
            unyt.unyt_array(np.random.rand(4, 3, 3), "m", dtype="f4"),
            np.array([1, 2, 2, 2], dtype="i4"),
            {"cup": 1, "cake": 2},
        ),
    ],
    indirect=["data"],
)
def test_walltriangular3d_validate_parameters(ascot, data, flags, labels):
    """Check that all input parameters are validated."""
    data.update({"flag": flags})
    data.update({"labels": labels})
    data.update({"octree_depth": 5})

    def wrapper(*args, **kwargs):
        ascot.data.create_walltriangular3d(*args, **kwargs, labels=labels)

    n = data["vertices"].shape[0]
    assert_input_validation(
        func=wrapper,
        inputs={
            "vertices": (data["vertices"], (-1,3,3), "m", "f4"),
            "octree_depth": (data["octree_depth"], (), None, "i4"),
            "flag": (data["flag"], (n,), None, "i4"),
        },
    )


@pytest.mark.parametrize(
    "data, flags, labels",
    [
        pytest.param(
            unyt.unyt_array(np.random.rand(4, 3, 3), "m", dtype="f4"),
            np.array([1, 2, 2, 2], dtype="i4"),
            {"cup": 1, "cake": 2},
        ),
    ],
    indirect=["data"],
)
def test_walltriangular3d_assert_flags(ascot, data, flags, labels, helpers):
    data.update({"flag": flags})
    data.update({"labels": labels})
    obj = ascot.data.create_walltriangular3d(**data)
    helpers.assert_flags(obj)


def test_walltriangular3d_intersection(ascot, helpers):
    """Check random hits and misses against a closed spherical wall mesh."""
    radius = 2.0
    triangles = create_sphere_triangles(radius)
    wall = ascot.data.create_walltriangular3d(
        vertices=unyt.unyt_array(triangles, "m"),
    )

    for _ in range(100):
        direction = np.random.normal(size=3)
        direction /= np.linalg.norm(direction)
        start = direction * np.random.uniform(0.0, 0.25 * radius)

        element = np.random.randint(triangles.shape[0])
        surface_point = sample_triangle_point(triangles[element])
        k = np.random.uniform(0.0, 2.0)
        end = start + k * (surface_point - start)

        rpz, ids = evaluate_cartesian_line(helpers, wall, start, end)
        print("start:", start, "end:", end, "surface_point:", surface_point)

        if k < 1.0:
            expected_rpz = np.array([1.0, 0.0, 0.0])
            expected_id = 0
        else:
            expected_rpz = cartesian_to_rpz(surface_point)
            expected_id = element + 1

        assert np.allclose(rpz, expected_rpz, atol=1e-5)
        assert ids[0] == expected_id


@pytest.mark.parametrize(
    "triangles, line, expected_point, expected_id, depth",
    [
        pytest.param(
            np.array([
                np.column_stack(
                    (
                        3.0 * np.cos([-0.2, 0.2, 0.0]),
                        3.0 * np.sin([-0.2, 0.2, 0.0]),
                        [-0.6, -0.6, 0.8],
                    )
                )
            ]),
            None, None, 1, 5,
            id="constant-r",
        ),
        pytest.param(
            create_triangles([3.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            None, None, 1, 5,
            id="constant-z",
        ),
        pytest.param(
            create_triangles([3.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
            None, None, 1, 5,
            id="perpendicular-to-r",
        ),
        pytest.param(
            np.array([
                [[2.0, 0.0, 0.0], [4.0, 0.0, 0.0], [2.0, 2.0, 0.0]],
                [[2.0, 0.0, 1.0], [4.0, 0.0, 1.0], [2.0, 2.0, 1.0]],
            ]),
            [[2.5, 0.5, 2.0], [2.5, 0.5, -1.0]],
            [2.5, 0.5, 1.0], 2, 1,
            id="closest-of-two-triangles",
        ),
        pytest.param(
            np.array([[[2.0, 0.0, 0.0], [4.0, 0.0, 0.0], [2.0, 2.0, 0.0]]]),
            [[3.0, 0.0, -1.0], [3.0, 0.0, 1.0]],
            [3.0, 0.0, 0.0], 1, 5,
            id="edge-hit",
        ),
        pytest.param(
            np.array([[[2.0, 0.0, 0.0], [4.0, 0.0, 0.0], [2.0, 2.0, 0.0]]]),
            [[2.0, 0.0, -1.0], [2.0, 0.0, 1.0]],
            [2.0, 0.0, 0.0], 1, 5,
            id="vertex-hit",
        ),
    ],
)
def test_walltriangular3d_intersection_special(
    ascot, helpers, triangles, line, expected_point, expected_id, depth
):
    """Check perpendicular intersections and boundary cases."""
    wall = ascot.data.create_walltriangular3d(
        vertices=unyt.unyt_array(triangles, "m"),
        octree_depth=depth,
    )

    if line is None:
        triangle = triangles[0]
        normal = np.cross(triangle[1] - triangle[0], triangle[2] - triangle[0])
        normal /= np.linalg.norm(normal)
        expected_point = np.mean(triangle, axis=0)
        start = expected_point - 2.0 * normal
        end = expected_point + 2.0 * normal
    else:
        start, end = line

    rpz, ids = evaluate_cartesian_line(helpers, wall, start, end)

    assert np.allclose(rpz, cartesian_to_rpz(expected_point), atol=1e-5)
    assert ids[0] == expected_id


def test_walltriangular3d_octree_depth_performance(ascot):
    """Compare intersection times for the same mesh and line at each depth."""
    triangles = create_sphere_triangles(subdivisions=5).astype("f4")
    triangle = triangles[0].astype(float)
    point = triangle.mean(axis=0)
    normal = np.cross(triangle[1] - triangle[0], triangle[2] - triangle[0])
    normal /= np.linalg.norm(normal)
    start = cartesian_to_rpz(point - 0.02 * normal)
    end = cartesian_to_rpz(point + 0.02 * normal)

    vertices = unyt.unyt_array(triangles, "m")
    walls = []
    for depth in range(1, 6):
        wall = ascot.data.create_walltriangular3d(
            vertices=vertices, octree_depth=depth,
        )
        obj = Wall()
        obj.use(wall)
        walls.append((wall, obj))

    rpz = np.empty(3)
    args = (*start, *end)
    durations = [[] for _ in walls]
    for _ in range(7):
        for i, (_, obj) in enumerate(walls):
            wall_pointer = ctypes.byref(obj)
            hit = LIBASCOT.Wall_eval_intersection(rpz, *args, wall_pointer)
            assert hit == 1
            assert np.allclose(rpz, cartesian_to_rpz(point), atol=1e-5)

            before = time.perf_counter_ns()
            for _ in range(250):
                LIBASCOT.Wall_eval_intersection(rpz, *args, wall_pointer)
            durations[i].append(time.perf_counter_ns() - before)

    medians = [np.median(samples) for samples in durations]
    assert all(a > b for a, b in zip(medians, medians[1:])), medians
