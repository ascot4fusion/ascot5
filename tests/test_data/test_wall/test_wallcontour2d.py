"""Test wall/contour2d.py."""

import pytest

import unyt
import numpy as np

from a5py.physlib.formulas import cart2pol
from a5py.utils.arrayop import assert_input_validation


@pytest.fixture
def data(request):
    r, z = request.param

    return {"r": r, "z": z}


@pytest.mark.parametrize(
    "ascot",
    [
        pytest.param(True, id="with-file"),
        pytest.param(False, id="no-file"),
    ],
    indirect=True,
)
@pytest.mark.parametrize(
    "data, flags, labels",
    [
        pytest.param(
            (
                unyt.unyt_array([1.0, 2.0, 3.0], "m"),
                unyt.unyt_array([-1.0, 0.0, 1.0], "m"),
            ),
            None,
            None,
            id="noflags-nolabels",
        ),
        pytest.param(
            (
                unyt.unyt_array([1.0, 2.0, 3.0], "m"),
                unyt.unyt_array([-1.0, 0.0, 1.0], "m"),
            ),
            np.array([1, 2], dtype="i4"),
            {"hasta": 1, "la": 2},
            id="flags-labels",
        ),
    ],
    indirect=["data"],
)
def test_wallcontour2d_init(ascot, data, flags, labels):
    """Test object initialization.

    Check that properties return correct values which are immutable, and that
    the export method returns correct values.
    """
    if flags is not None:
        data.update({"flag": flags})

    if labels is not None:
        data.update({"labels": labels})

    obj = ascot.data.create_wallcontour2d(**data)
    out = obj.export()

    if flags is None:
        assert np.allclose(obj.flag, 0)

    for k, v in data.items():
        if k == "labels":
            assert getattr(obj, k) == v
            assert out[k] == v
        else:
            assert np.allclose(getattr(obj, k), v)
            assert np.allclose(out[k], v)
            assert not getattr(obj, k).flags.writeable
            assert out[k].flags.writeable

        with pytest.raises(AttributeError):
            setattr(obj, k, 0)

@pytest.mark.parametrize(
    "data, flags, labels, error",
    [
        pytest.param(
            (
                unyt.unyt_array([1.0, 2.0, 3.0], "m"),
                unyt.unyt_array([-1.0, 0.0, 1.0], "m"),
            ),
            np.array([1, 2], dtype="i4"),
            None,
            ValueError,
            id="flags-nolabels",
        ),
        pytest.param(
            (
                unyt.unyt_array([1.0, 2.0, 3.0], "m"),
                unyt.unyt_array([-1.0, 0.0, 1.0], "m"),
            ),
            None,
            {"hasta": 0, "la": 2},
            None,
            id="noflags-labels",
        ),
        pytest.param(
            (
                unyt.unyt_array([1.0, 2.0, 3.0], "m"),
                unyt.unyt_array([-1.0, 0.0, 1.0], "m"),
            ),
            np.array([1, 2], dtype="i4"),
            {"hasta": 1,},
            ValueError,
            id="flags-missinglabels",
        ),
        pytest.param(
            (
                unyt.unyt_array([1.0, 2.0, 3.0], "m"),
                unyt.unyt_array([-1.0, 0.0, 1.0], "m"),
            ),
            np.array([1, 2], dtype="i4"),
            {"hasta": 1, "la": 2, "vista": 3},
            None,
            id="flags-extralabels",
        ),
    ],
    indirect=["data"],
)
def test_wallcontour2d_init_labels(ascot, data, flags, labels, error):
    """Test object initialization.

    Check that properties return correct values which are immutable, and that
    the export method returns correct values.
    """
    if flags is not None:
        data.update({"flag": flags})

    if labels is not None:
        data.update({"labels": labels})

    if error is None:
        obj = ascot.data.create_wallcontour2d(**data)
        assert obj.labels == labels
    else:
        with pytest.raises(error):
            ascot.data.create_wallcontour2d(**data)


@pytest.mark.parametrize(
    "data, flags, labels",
    [
        pytest.param(
            (
                unyt.unyt_array([1.0, 2.0, 3.0], "m"),
                unyt.unyt_array([-1.0, 0.0, 1.0], "m"),
            ),
            np.array([1, 2], dtype="i4"),
            {"cup": 1, "cake": 2},
        ),
    ],
    indirect=["data"],
)
def test_wallcontour2d_validate_parameters(ascot, data, flags, labels):
    """Check that all input parameters are validated."""
    data.update({"flag": flags})
    data.update({"labels": labels})

    def wrapper(*args, **kwargs):
        ascot.data.create_wallcontour2d(*args, **kwargs, labels=labels)

    n = data["r"].size
    assert_input_validation(
        func=wrapper,
        inputs={
            "r": (data["r"], (n,), "m", None),
            "z": (data["z"], (n,), "m", None),
            "flag": (data["flag"], (n-1,), None, "i4"),
        },
    )


@pytest.mark.parametrize(
    "data, flags, labels",
    [
        pytest.param(
            (
                unyt.unyt_array([1.0, 2.0, 3.0], "m"),
                unyt.unyt_array([-1.0, 0.0, 1.0], "m"),
            ),
            np.array([1, 2], dtype="i4"),
            {"cup": 1, "cake": 2},
        ),
    ],
    indirect=["data"],
)
def test_wallcontour2d_assert_flags(ascot, data, flags, labels, helpers):
    data.update({"flag": flags})
    data.update({"labels": labels})
    obj = ascot.data.create_wallcontour2d(**data)
    helpers.assert_flags(obj)


@pytest.mark.parametrize(
    "data, line, expected_rpz, expected_id",
    [
        pytest.param(
            (
                unyt.unyt_array([2.0, 2.0], "m"),
                unyt.unyt_array([-1.0, 1.0], "m"),
            ),
            np.array([1.0, 0.0, 0.0, 3.0, 0.0, 0.0]),
            np.array([2.0, 0.0, 0.0]),
            1,
            id="axial-wall-radial-trajectory",
        ),
        pytest.param(
            (
                unyt.unyt_array([1.0, 3.0], "m"),
                unyt.unyt_array([0.0, 0.0], "m"),
            ),
            np.array([2.0, 0.0, -1.0, 2.0, 0.0, 1.0]),
            np.array([2.0, 0.0, 0.0]),
            1,
            id="radial-wall-axial-trajectory",
        ),
        pytest.param(
            (
                unyt.unyt_array([2.0, 2.0], "m"),
                unyt.unyt_array([-1.0, 1.0], "m"),
            ),
            np.array([3.0, 0.0, 0.0, -3.0, 0.0, 0.0]),
            np.array([1.0, 0.0, 0.0]),
            0,
            id="miss-two-cylinder-crossings",
        ),
        pytest.param(
            (
                unyt.unyt_array([2.0, 2.0, 4.0], "m"),
                unyt.unyt_array([-1.0, 1.0, -1.0], "m"),
            ),
            np.array([1.0, 0.0, 0.0, 5.0, 0.0, 0.0]),
            np.array([2.0, 0.0, 0.0]),
            1,
            id="closest-of-two-elements",
        ),
        pytest.param(
            (
                unyt.unyt_array([1.0, 3.0, 2.0, 1.0], "m"),
                unyt.unyt_array([-1.0, -1.0, 1.0, -1.0], "m"),
            ),
            np.array([1.0, 0.0, 0.0, 2.0, 0.0, 0.0]),
            np.array([1.5, 0.0, 0.0]),
            3,
            id="closed-triangle-last-element",
        ),
        pytest.param(
            (
                unyt.unyt_array([1.0, 3.0, 2.0], "m"),
                unyt.unyt_array([-1.0, -1.0, 1.0], "m"),
            ),
            np.array([1.0, 0.0, 0.0, 2.0, 0.0, 0.0]),
            np.array([1.0, 0.0, 0.0]),
            0,
            id="open-triangle-misses-last-element",
        ),
    ],
    indirect=["data"],
)
def test_wallcontour2d_intersection(
    ascot, data, line, expected_rpz, expected_id, helpers
):
    data.update({"flag": np.arange(data["r"].size - 1, dtype="i4")})
    labels = {str(i): int(flag) for i, flag in enumerate(data["flag"])}
    data.update({"labels": labels})
    obj = ascot.data.create_wallcontour2d(**data)

    r1, phi1, z1 = cart2pol(*line[:3])
    r2, phi2, z2 = cart2pol(*line[3:])
    r1, r2, phi1, phi2, z1, z2 = (
        np.array([r1]),
        np.array([r2]),
        np.array([phi1]),
        np.array([phi2]),
        np.array([z1]),
        np.array([z2]),
    )
    k, ids = helpers.wall_eval_intersection(obj, r1, r2, phi1, phi2, z1, z2)

    assert np.allclose(k, expected_rpz)
    assert ids == expected_id


def test_wallcontour2d_intersection_randomized(ascot, helpers):
    """Test hits and misses against a fixed convex polygonal wall."""
    polygon = np.array(
        [
            [2.0, -2.0],
            [4.0, -1.0],
            [3.0, 2.0],
            [1.0, 1.0],
            [2.0, -2.0],
        ]
    )
    data = {
        "r": unyt.unyt_array(polygon[:, 0], "m"),
        "z": unyt.unyt_array(polygon[:, 1], "m"),
        "flag": np.arange(polygon.shape[0] - 1, dtype="i4"),
        "labels": {
            str(i): int(flag)
            for i, flag in enumerate(
                np.arange(polygon.shape[0] - 1, dtype="i4")
            )
        },
    }
    obj = ascot.data.create_wallcontour2d(**data)

    vertices = polygon[:-1]
    edges = np.diff(polygon, axis=0)
    lower = np.min(vertices, axis=0)
    upper = np.max(vertices, axis=0)

    for _ in range(100):
        while True:
            p1 = lower + np.random.rand(2) * (upper - lower)
            offsets = p1 - vertices
            cross_products = (
                edges[:, 0] * offsets[:, 1] - edges[:, 1] * offsets[:, 0]
            )
            if np.all(cross_products >= 0.0):
                break

        element = int(np.random.rand() * edges.shape[0])
        p2 = vertices[element] + np.random.rand() * edges[element]
        scale = np.random.rand() * 2.0
        endpoint = p1 + scale * (p2 - p1)
        line_start = np.array([p1[0], 0.0, p1[1]])
        line_end = np.array([endpoint[0], 0.0, endpoint[1]])

        k, ids = helpers.wall_eval_intersection(
            obj,
            np.array([line_start[0]]),
            np.array([line_end[0]]),
            np.array([0.0]),
            np.array([0.0]),
            np.array([line_start[2]]),
            np.array([line_end[2]]),
        )

        if scale >= 1.0:
            assert np.allclose(k[0], [p2[0], 0.0, p2[1]])
            assert ids[0] == element + 1
        else:
            assert np.allclose(k[0], [1.0, 0.0, 0.0])
            assert ids[0] == 0
