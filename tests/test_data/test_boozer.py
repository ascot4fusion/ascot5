"""Test boozer.py."""

import ctypes as ct

import pytest
import numpy as np
import unyt

from a5py.utils.arrayop import assert_input_validation
from a5py.libascot import LIBASCOT, init_fun
from a5py.data import Bfield
from a5py.data.boozer import Struct as Boozer

init_fun(
    "Boozer_map_coordinates",
    ct.POINTER(ct.c_double),
    ct.POINTER(ct.c_int),
    ct.c_double,
    ct.c_double,
    ct.c_double,
    ct.c_double,
    ct.POINTER(Boozer),
    ct.POINTER(Bfield),
    restype=ct.c_int,
)


def boozerangle(psi, alpha):
    """Helper that creates 'Boozer-like' angular data."""
    return psi**2 * (1 + np.sin(alpha)) * np.pi / 8


def boozer_map_coordinates(boozer, bfield, r, phi, z, t):
    bobj = Bfield()
    bobj.use(bfield)
    n = r.size
    psidpsi, thetadtheta, nudnu = np.zeros((n, 4)), np.zeros((n, 4)), np.zeros((n, 4))
    isinside = np.zeros(n, dtype="i4")
    for i in range(n):
        psithetazeta = np.zeros(12)
        err = LIBASCOT.Boozer_map_coordinates(
            psithetazeta.ctypes.data_as(ct.POINTER(ct.c_double)),
            isinside[i : i + 1].ctypes.data_as(ct.POINTER(ct.c_int)),
            r[i],
            phi[i],
            z[i],
            t[i],
            ct.byref(boozer._cdata),
            ct.byref(bobj),
        )
        if err:
            assert np.allclose(psithetazeta, 0)
            assert isinside[i] == 0
            raise ValueError(err)

        psidpsi[i, :] = psithetazeta[:4]
        thetadtheta[i, :] = psithetazeta[4:8]
        nudnu[i, :] = psithetazeta[8:]

    return psidpsi, thetadtheta, nudnu, isinside


def assert_angle_equal(alpha, beta, atol=1e-5, rtol=1e-8):
    """Assert that two angles are equal."""
    diff = np.atan2(np.sin(alpha - beta), np.cos(alpha - beta))
    assert np.allclose(diff, 0.0, atol=atol, rtol=rtol)


@pytest.fixture
def data():
    """Test data."""
    psi = np.linspace(0.0, 1.0, 10) * unyt.dimensionless
    alpha0 = np.linspace(0, 2 * np.pi, 360)
    alpha1 = np.linspace(0, 2 * np.pi, 340)
    alpha2 = np.linspace(0, 2 * np.pi, 160)
    out = {
        "psigrid": psi,
        "boozerpoloidal": boozerangle(psi[:, None], alpha0[None, :])[:,:-1]
        * unyt.rad,
        "boozertoroidal": boozerangle(psi[:, None], alpha1[None, :])[:,:-1] * unyt.rad,
        "separatrix": np.array([1.5 + 0.5 * np.cos(alpha2), 0.5 * np.sin(alpha2)]).T
        * unyt.m,
    }
    return out


@pytest.mark.parametrize(
    "ascot",
    [
        pytest.param(True, id="with-file"),
        pytest.param(False, id="no-file"),
    ],
    indirect=True,
)
def test_boozer_init(ascot, data):
    """Test object initialization.

    Check that properties return correct values which are immutable, and that
    the export method returns correct values.
    """
    obj = ascot.data.create_boozer(**data)
    out = obj.export()
    for k, v in data.items():
        assert np.allclose(getattr(obj, k), v)

        with pytest.raises(AttributeError):
            setattr(obj, k, 0)

        assert np.allclose(out[k], v)
        assert not getattr(obj, k).flags.writeable
        assert out[k].flags.writeable


def test_boozer_validate_parameters(ascot, data):
    """Check that all input parameters are validated."""

    assert_input_validation(
        func=ascot.data.create_boozer,
        inputs={
            "psigrid": (data["psigrid"], (-1,), "1", None),
            "boozerpoloidal": (data["boozerpoloidal"], (10, -1), "rad", None),
            "boozertoroidal": (data["boozertoroidal"], (10, -1), "rad", None),
            "separatrix": (data["separatrix"], (-1, 2), "m", None),
        },
    )


def test_boozer_map_coordinates(ascot, data):
    """Test evaluation of Boozer coordinates."""
    obj = ascot.data.create_boozer(**data)
    bobj = ascot.data.create_bfieldcartesian(
        bxyz=unyt.unyt_array([1, 0, 0], "T"),
        jacobian=np.full((3, 3), 0) * unyt.T / unyt.m,
        axisrz=unyt.unyt_array([1.5, 0.0]) * unyt.m,
        rhoval=0.5,
        psival=0.5 * unyt.Wb / unyt.rad,
    )

    nmrk = 100
    r = (1.5 + 0.6*np.random.rand(nmrk)) * unyt.m
    z = (0.0 + 0.6*np.random.rand(nmrk)) * unyt.m
    phi = 360 * np.random.rand(nmrk) * unyt.deg
    t = np.zeros(nmrk) * unyt.s

    inside = np.sqrt((r - bobj.axisrz[0]) ** 2 + z**2).v <= 0.5
    pol = np.mod(np.arctan2(z, r - bobj.axisrz[0]), 2 * np.pi)
    psidpsi, thetadtheta, nudnu, isinside = boozer_map_coordinates(
        obj, bobj, r, phi.to("rad"), z, t
    )

    assert np.allclose(isinside[inside], 1)
    assert np.allclose(isinside[np.logical_not(inside)], 0)
    assert np.allclose(psidpsi[:, 0], 0.5)
    assert np.allclose(psidpsi[:, 1:4], 0.0)

    theta = boozerangle(0.5, pol) + pol
    assert_angle_equal(thetadtheta[:, 0], theta, atol=1e-3)

    nu = phi.to("rad").v + boozerangle(0.5, thetadtheta[:, 0])
    assert_angle_equal(nudnu[:, 0], nu, atol=1e-3)


def test_boozer_map_coordinates_outside(ascot, data):
    """Test evaluation of Boozer coordinates outside psi grid but inside separatrix."""
    obj = ascot.data.create_boozer(**data)
    bobj = ascot.data.create_bfieldcartesian(
        bxyz=unyt.unyt_array([1, 0, 0], "T"),
        jacobian=np.full((3, 3), 0) * unyt.T / unyt.m,
        axisrz=unyt.unyt_array([1.5, 0.0]) * unyt.m,
        rhoval=0.5,
        psival=1.5 * unyt.Wb / unyt.rad,
    )

    r = unyt.unyt_array([1.1], "m")
    z = unyt.unyt_array([0.0], "m")
    phi = unyt.unyt_array([0.0], "deg")
    t = unyt.unyt_array([0.0], "s")

    psidpsi, _, _, isinside = boozer_map_coordinates(obj, bobj, r, phi.to("rad"), z, t)
    assert psidpsi[0, 0] == 1.5
    assert isinside[0] == 0


def test_boozer_gradients(ascot, data):
    """Test evaluation of the gradients."""
    obj = ascot.data.create_boozer(**data)
    bobj = ascot.data.create_bfieldcartesian(
        bxyz=unyt.unyt_array([1, 0, 0], "T"),
        jacobian=np.full((3, 3), 0) * unyt.T / unyt.m,
        axisrz=unyt.unyt_array([1.5, 0.0]) * unyt.m,
        rhoval=0.5,
        psival=1.5 * unyt.Wb / unyt.rad,
    )

    nmrk = 100
    r = (1.5 + 0.4*np.random.rand(nmrk)) * unyt.m
    z = (0.0 + 0.4*np.random.rand(nmrk)) * unyt.m
    phi = 360 * np.random.rand(nmrk) * unyt.deg
    t = np.zeros(nmrk) * unyt.s

    dr = 0.01 *unyt.m
    dz = 0.01 * unyt.m
    dphi = 0.1*unyt.deg

    _, thetadtheta, nudnu, _ = boozer_map_coordinates(
        obj, bobj, r, phi.to("rad"), z, t
    )
    theta0 = thetadtheta[:, 0]
    nu0 = nudnu[:, 0]

    _, theta, nu, _ = boozer_map_coordinates(
        obj, bobj, r+dr, phi.to("rad"), z, t
    )
    assert_angle_equal(theta[:, 0], theta0 + thetadtheta[:,1] * dr.v, atol=1e-2)
    assert_angle_equal(nu[:, 0], nu0 + nudnu[:,1] * dr.v, atol=1e-2)

    _, theta, nu, _ = boozer_map_coordinates(
        obj, bobj, r, phi.to("rad"), z + dz, t
    )
    assert_angle_equal(theta[:, 0], theta0 + thetadtheta[:,3] * dz.v, atol=1e-2)
    assert_angle_equal(nu[:, 0], nu0 + nudnu[:,3] * dz.v, atol=1e-2)

    _, theta, nu, _ = boozer_map_coordinates(
        obj, bobj, r, (phi + dphi).to("rad"), z, t
    )
    assert_angle_equal(theta[:, 0], theta0 + thetadtheta[:,2] * dphi.to("rad").v, atol=1e-5)
    assert_angle_equal(nu[:, 0], nu0 + nudnu[:,2] * dphi.to("rad").v, atol=1e-5)
