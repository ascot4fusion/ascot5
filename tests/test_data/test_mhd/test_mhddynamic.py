"""Test mhd/dynamic.py."""

import pytest
import numpy as np
import unyt

from a5py.utils.arrayop import assert_input_validation


def profile(n, m, rho, time):
    return n * (rho * (rho - 1.0) * (rho - m)) * (1 + time.v)


@pytest.fixture
def data(request):
    nmodes, optional = getattr(request, "param", (2, False))
    poloidalnumber = np.repeat(np.arange(1, (nmodes + 1) // 2 + 1), 2)[:nmodes]
    poloidalnumber[1::2] *= -1

    out = {
        "rhogrid": np.linspace(0, 1, 100),
        "timegrid": np.linspace(0, 0.5, 20) * unyt.s,
        "toroidalnumber": np.astype(np.arange(nmodes) + 1, "i4"),
        "poloidalnumber": np.astype(poloidalnumber, "i4"),
    }

    profiles = np.zeros((nmodes, out["rhogrid"].size, out["timegrid"].size))
    for i, (n, m) in enumerate(zip(out["toroidalnumber"], out["poloidalnumber"])):
        profiles[i] = profile(n, m, out["rhogrid"][:, None], out["timegrid"][None, :])

    out.update(
        {
            "magneticprofile": profiles * unyt.m,
            "electricprofile": profiles * 2 * unyt.V,
        }
    )

    if optional:
        out.update(
            {
                "amplitude": np.array([0.5, 0.7])[:nmodes],
                "frequency": np.array([0.5, 0.7])[:nmodes] * unyt.rad / unyt.s,
                "phase": np.array([0.5, 0.7])[:nmodes] * unyt.rad,
            }
        )

    return out


@pytest.mark.parametrize(
    "ascot",
    [
        pytest.param(True, id="with-file"),
        pytest.param(False, id="no-file"),
    ],
    indirect=True,
)
@pytest.mark.parametrize(
    "data, optional",
    [
        pytest.param((1, False), False, id="singlemode-required"),
        pytest.param((1, True), True, id="singlemode-optional"),
        pytest.param((2, False), False, id="twomodes-required"),
        pytest.param((2, True), True, id="twomodes-optional"),
    ],
    indirect=["data"],
)
def test_mhddynamic_init(ascot, data, optional):
    """Test object initialization.

    Check that properties return correct values which are immutable, and that
    the export method returns correct values.
    """
    obj = ascot.data.create_mhddynamic(**data)
    out = obj.export()

    if not optional:
        assert np.allclose(obj.phase, 0)
        assert np.allclose(obj.amplitude, 1)
        assert np.allclose(obj.frequency, 0)

    for k, v in data.items():
        assert np.allclose(getattr(obj, k), v)

        with pytest.raises(AttributeError):
            setattr(obj, k, 0)

        assert np.allclose(out[k], v)
        assert not getattr(obj, k).flags.writeable
        assert out[k].flags.writeable


@pytest.mark.parametrize(
    "data",
    [
        pytest.param((2, True), id="twomodes"),
    ],
    indirect=["data"],
)
def test_mhddynamic_validate_parameters(ascot, data):
    """Check that all input parameters are validated."""

    assert_input_validation(
        func=ascot.data.create_mhddynamic,
        inputs={
            "rhogrid": (data["rhogrid"], (-1,), "1", None),
            "timegrid": (data["timegrid"], (-1,), "s", None),
            "toroidalnumber": (data["toroidalnumber"], (-1,), None, "i4"),
            "poloidalnumber": (data["poloidalnumber"], (-1,), None, "i4"),
            "magneticprofile": (data["magneticprofile"], (2, 100, 20), "m", None),
            "electricprofile": (data["electricprofile"], (2, 100, 20), "V", None),
            "amplitude": (data["amplitude"], (2,), None, None),
            "frequency": (data["frequency"], (2,), "rad/s", None),
            "phase": (data["phase"], (2,), "rad", None),
        },
    )


@pytest.mark.parametrize(
    "data",
    [
        pytest.param((1, True), id="singularmode"),
        pytest.param((2, True), id="twomodes"),
    ],
    indirect=["data"],
)
def test_mhddynamic_mode_specifics(ascot, data, helpers):
    obj = ascot.data.create_mhddynamic(**data)
    helpers.assert_mode_specifics(obj)


@pytest.mark.parametrize(
    "data",
    [
        pytest.param((2, True), id="twomodes"),
    ],
    indirect=["data"],
)
def test_mhddynamic_eval_alphaPhi(ascot, data, helpers, bdata, boozerdata):
    bfield = ascot.data.create_bfieldspline2d(**bdata)
    boozer = ascot.data.create_boozer(**boozerdata)
    mhd = ascot.data.create_mhddynamic(**data)

    nmrk = 100
    r = (1.0 + 2 * np.random.rand(nmrk)) * unyt.m
    z = (-1.0 + 2 * np.random.rand(nmrk)) * unyt.m
    phi = 360 * np.random.rand(nmrk) * unyt.deg
    t = 0.5 * np.random.rand(nmrk) * unyt.s

    alpha, Phi = helpers.mhd_eval_alphaPhi(mhd, bfield, boozer, r, phi.to("rad"), z, t)
    psi, theta, zeta, isinside = helpers.boozer_map_coordinates(
        boozer, bfield, r, phi.to("rad"), z, t
    )

    alpha_expected = np.zeros(nmrk)
    Phi_expected = np.zeros(nmrk)
    for n, m, amplitude, phase, frequency in zip(
        data["toroidalnumber"],
        data["poloidalnumber"],
        data["amplitude"],
        data["phase"],
        data["frequency"],
    ):
        val = profile(n, m, np.sqrt(psi[:, 0]), t)
        arg = n * zeta[:, 0] - m * theta[:, 0] - (frequency * t).v + phase.v
        alpha_expected += val * amplitude * np.cos(arg)
        Phi_expected += 2 * val * amplitude * np.cos(arg)

    isoutside = isinside == 0
    alpha_expected[isoutside] = 0
    Phi_expected[isoutside] = 0
    assert np.allclose(alpha[:, 0], alpha_expected, rtol=1e-2)
    assert np.allclose(Phi[:, 0], Phi_expected, rtol=1e-2)


@pytest.mark.parametrize(
    "data",
    [
        pytest.param((2, True), id="twomodes"),
    ],
    indirect=["data"],
)
def test_mhddynamic_eval_alphaPhi_gradients(ascot, data, helpers, bdata, boozerdata):
    bfield = ascot.data.create_bfieldspline2d(**bdata)
    boozer = ascot.data.create_boozer(**boozerdata)
    mhd = ascot.data.create_mhddynamic(**data)

    nmrk = 100
    r0, pol0 = 0.2 + 0.7 * np.random.rand(nmrk), 2 * np.pi * np.random.rand(nmrk)
    r = (2.0 + r0 * np.cos(pol0)) * unyt.m
    z = (0.0 + r0 * np.sin(pol0)) * unyt.m
    phi = 360 * np.random.rand(nmrk) * unyt.deg
    t = 0.5 * np.random.rand(nmrk) * unyt.s

    dr, dz, dphi, dt = 0.01, 0.01, 0.01, 0.01
    helpers.assert_gradient_of_alphaPhi(
        mhd, bfield, boozer, r.v, dr, phi.to("rad").v, dphi, z.v, dz, t.v, dt
    )


@pytest.mark.parametrize(
    "data",
    [
        pytest.param((2, True), id="twomodes"),
    ],
    indirect=["data"],
)
def test_mhddynamic_eval_perturbation(ascot, data, helpers, bdata, boozerdata):
    bfield = ascot.data.create_bfieldspline2d(**bdata)
    boozer = ascot.data.create_boozer(**boozerdata)
    mhd = ascot.data.create_mhddynamic(**data)

    nmrk = 10
    r = (1.0 + 2 * np.random.rand(nmrk)) * unyt.m
    z = (-1.0 + 2 * np.random.rand(nmrk)) * unyt.m
    phi = 360 * np.random.rand(nmrk) * unyt.deg
    t = 0.5 * np.random.rand(nmrk) * unyt.s

    b, e, Phi = helpers.mhd_eval_perturbation(
        mhd, bfield, boozer, r, phi.to("rad"), z, t
    )
    _, _, _, isinside = helpers.boozer_map_coordinates(
        boozer, bfield, r, phi.to("rad"), z, t
    )
    alphadalpha, PhidPhi = helpers.mhd_eval_alphaPhi(
        mhd, bfield, boozer, r, phi.to("rad"), z, t
    )
    bvec, jacb = helpers.bfield_eval_b_db(bfield, r, phi.to("rad"), z, t)

    curlb = np.array(
        [
            jacb[7] / r.v - jacb[5],
            jacb[2] - jacb[6],
            (bvec[1] - jacb[1]) / r.v + jacb[3],
        ]
    ).T
    gradalpha = np.array([alphadalpha[:, 2], alphadalpha[:, 3], alphadalpha[:, 4]])
    gradalphacrossb = np.cross(gradalpha.T, bvec.T)

    b0 = np.array(
        [
            alphadalpha[:, 0] * curlb[:, 0] + gradalphacrossb[:, 0],
            alphadalpha[:, 0] * curlb[:, 1] + gradalphacrossb[:, 1],
            alphadalpha[:, 0] * curlb[:, 2] + gradalphacrossb[:, 2],
        ]
    ).T

    e0 = np.array(
        [
            -PhidPhi[:, 2] - bvec[0] * alphadalpha[:, 1],
            -PhidPhi[:, 3] - bvec[1] * alphadalpha[:, 1],
            -PhidPhi[:, 4] - bvec[2] * alphadalpha[:, 1],
        ]
    ).T
    Phi0 = PhidPhi[:, 0]

    b0[isinside == 0, :] = 0
    e0[isinside == 0, :] = 0
    Phi0[isinside == 0] = 0

    for i in range(3):
        assert np.allclose(b[:, i], b0[:, i])
        assert np.allclose(e[:, i], e0[:, i])

    assert np.allclose(Phi, Phi0)
