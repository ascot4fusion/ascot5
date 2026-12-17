import ctypes as ct

import pytest
import numpy as np
import unyt

from a5py.libascot import LIBASCOT, init_fun
from a5py.data import Mhd, Bfield
from a5py.data.boozer import Struct as Boozer

init_fun(
    "Mhd_eval_alpha_Phi",
    ct.POINTER(ct.c_double),
    ct.POINTER(ct.c_double),
    *(4 * [ct.c_double]),
    ct.c_size_t,
    ct.POINTER(Mhd),
    ct.POINTER(Bfield),
    ct.POINTER(Boozer),
    restype=ct.c_int,
)

init_fun(
    "Mhd_eval_perturbation",
    ct.POINTER(ct.c_double),
    ct.POINTER(ct.c_double),
    ct.POINTER(ct.c_double),
    *(4 * [ct.c_double]),
    ct.c_int,
    ct.c_size_t,
    ct.POINTER(Mhd),
    ct.POINTER(Bfield),
    ct.POINTER(Boozer),
    restype=ct.c_int,
)

init_fun(
    "Mhd_get_n_modes",
    ct.POINTER(Mhd),
    restype=ct.c_size_t,
)

init_fun(
    "Mhd_get_nmode",
    ct.POINTER(Mhd),
    restype=ct.POINTER(ct.c_int),
)

init_fun(
    "Mhd_get_mmode",
    ct.POINTER(Mhd),
    restype=ct.POINTER(ct.c_int),
)

init_fun(
    "Mhd_get_amplitude",
    ct.POINTER(Mhd),
    restype=ct.POINTER(ct.c_double),
)

init_fun(
    "Mhd_get_frequency",
    ct.POINTER(Mhd),
    restype=ct.POINTER(ct.c_double),
)

init_fun(
    "Mhd_get_phase",
    ct.POINTER(Mhd),
    restype=ct.POINTER(ct.c_double),
)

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

init_fun(
    "Bfield_eval_b_db",
    ct.POINTER(ct.c_double),
    ct.c_double,
    ct.c_double,
    ct.c_double,
    ct.c_double,
    ct.POINTER(Bfield),
    restype=ct.c_int,
)

class Helpers:

    def mhd_eval_alphaPhi(mhd, bfield, boozer, r, phi, z, t):
        obj = Mhd()
        obj.use(mhd)
        bobj = Bfield()
        bobj.use(bfield)

        nmodes = LIBASCOT.Mhd_get_n_modes(ct.byref(obj))

        n = r.size
        alpha, Phi = np.zeros((n,5)), np.zeros((n,5))
        for i in range(n):
            err = LIBASCOT.Mhd_eval_alpha_Phi(
                alpha[i].ctypes.data_as(ct.POINTER(ct.c_double)),
                Phi[i].ctypes.data_as(ct.POINTER(ct.c_double)),
                r[i],
                phi[i],
                z[i],
                t[i],
                0,
                ct.byref(obj),
                ct.byref(bobj),
                ct.byref(boozer._cdata),
            )
            if err:
                assert np.allclose(alpha[i], 0.)
                assert np.allclose(Phi[i], 0.)
                raise ValueError(err)

            alphanm, Phinm = np.zeros((nmodes,5)), np.zeros((nmodes,5))
            for j in range(nmodes):
                LIBASCOT.Mhd_eval_alpha_Phi(
                    alphanm[j].ctypes.data_as(ct.POINTER(ct.c_double)),
                    Phinm[j].ctypes.data_as(ct.POINTER(ct.c_double)),
                    r[i],
                    phi[i],
                    z[i],
                    t[i],
                    j+1,
                    ct.byref(obj),
                    ct.byref(bobj),
                    ct.byref(boozer._cdata),
                )
            alphanm = np.sum(alphanm, axis=0)
            Phinm = np.sum(Phinm, axis=0)
            assert np.allclose(alpha[i], alphanm)
            assert np.allclose(Phi[i], Phinm)

        return alpha, Phi

    def mhd_eval_perturbation(mhd, bfield, boozer, r, phi, z, t):
        obj = Mhd()
        obj.use(mhd)
        bobj = Bfield()
        bobj.use(bfield)

        nmodes = LIBASCOT.Mhd_get_n_modes(ct.byref(obj))

        n = r.size
        b, e, Phi = np.ones((n,3)), np.ones((n,3)), np.ones(n)
        for i in range(n):
            bdb = np.zeros(15)
            LIBASCOT.Bfield_eval_b_db(
                bdb.ctypes.data_as(ct.POINTER(ct.c_double)),
                r[i],
                phi[i],
                z[i],
                t[i],
                ct.byref(bobj),
            )
            b0 = bdb[:3]

            err = LIBASCOT.Mhd_eval_perturbation(
                b[i].ctypes.data_as(ct.POINTER(ct.c_double)),
                e[i].ctypes.data_as(ct.POINTER(ct.c_double)),
                Phi[i : i + 1].ctypes.data_as(ct.POINTER(ct.c_double)),
                r[i],
                phi[i],
                z[i],
                t[i],
                0,
                0,
                ct.byref(obj),
                ct.byref(bobj),
                ct.byref(boozer._cdata),
            )

            if err:
                assert np.allclose(b[i], np.array([1, 0, 0]))
                assert np.allclose(e[i], 0.)
                assert np.allclose(Phi[i], 0.)
                raise ValueError(err)

            bpert, epert, Phipert = np.zeros(3), np.zeros(3), np.zeros(1)
            LIBASCOT.Mhd_eval_perturbation(
                bpert.ctypes.data_as(ct.POINTER(ct.c_double)),
                epert.ctypes.data_as(ct.POINTER(ct.c_double)),
                Phipert.ctypes.data_as(ct.POINTER(ct.c_double)),
                r[i],
                phi[i],
                z[i],
                t[i],
                1,
                0,
                ct.byref(obj),
                ct.byref(bobj),
                ct.byref(boozer._cdata),
            )

            assert np.allclose(bpert, b0 + b[i])
            assert np.allclose(epert, e[i])
            assert np.allclose(Phipert, Phi[i])

            bnm, enm, Phinm = np.zeros((nmodes,3)), np.zeros((nmodes,3)), np.zeros(nmodes)
            for j in range(nmodes):
                LIBASCOT.Mhd_eval_perturbation(
                    bnm[j].ctypes.data_as(ct.POINTER(ct.c_double)),
                    enm[j].ctypes.data_as(ct.POINTER(ct.c_double)),
                    Phinm[j:j+1].ctypes.data_as(ct.POINTER(ct.c_double)),
                    r[i],
                    phi[i],
                    z[i],
                    t[i],
                    0,
                    j+1,
                    ct.byref(obj),
                    ct.byref(bobj),
                    ct.byref(boozer._cdata),
                )

            bnm = np.sum(bnm, axis=0)
            enm = np.sum(enm, axis=0)
            Phinm = np.sum(Phinm)
            assert np.allclose(b[i], bnm)
            assert np.allclose(e[i], enm)
            assert np.allclose(Phi[i], Phinm)

        return b, e, Phi

    def assert_mode_specifics(mhd):
        obj = Mhd()
        obj.use(mhd)

        nmodes = int(LIBASCOT.Mhd_get_n_modes(ct.byref(obj)))

        toroidalnumber = np.ctypeslib.as_array(
            LIBASCOT.Mhd_get_nmode(ct.byref(obj)), shape=(nmodes,)
        )
        poloidalnumber = np.ctypeslib.as_array(
            LIBASCOT.Mhd_get_mmode(ct.byref(obj)), shape=(nmodes,)
        )
        amplitude = np.ctypeslib.as_array(
            LIBASCOT.Mhd_get_amplitude(ct.byref(obj)), shape=(nmodes,)
        )
        frequency = np.ctypeslib.as_array(
            LIBASCOT.Mhd_get_frequency(ct.byref(obj)), shape=(nmodes,)
        )
        phase = np.ctypeslib.as_array(
            LIBASCOT.Mhd_get_phase(ct.byref(obj)), shape=(nmodes,)
        )

        assert nmodes == mhd.number_of_modes
        assert np.allclose(toroidalnumber, mhd.toroidalnumber)
        assert np.allclose(poloidalnumber, mhd.poloidalnumber)
        assert np.allclose(amplitude, mhd.amplitude)
        assert np.allclose(frequency, mhd.frequency)
        assert np.allclose(phase, mhd.phase)


    def assert_gradient_of_alphaPhi(mhd, bfield, boozer, r, dr, phi, dphi, z, dz, t, dt):

        alphadalpha, PhidPhi = Helpers.mhd_eval_alphaPhi(mhd, bfield, boozer, r, phi, z, t)
        alpha0, Phi0 = alphadalpha[:, 0], PhidPhi[:, 0]

        alpha, Phi = Helpers.mhd_eval_alphaPhi(mhd, bfield, boozer, r+dr, phi, z, t)
        assert np.allclose(alpha[:, 0], alpha0 + alphadalpha[:,2] * dr, rtol=1e-1)
        assert np.allclose(Phi[:, 0], Phi0 + PhidPhi[:,2] * dr, rtol=1e-1)

        alpha, Phi = Helpers.mhd_eval_alphaPhi(mhd, bfield, boozer, r, phi+dphi, z, t)
        assert np.allclose(alpha[:, 0], alpha0 + r*alphadalpha[:,3] * dphi, rtol=1e-2)
        assert np.allclose(Phi[:, 0], Phi0 + r*PhidPhi[:,3] * dphi, rtol=1e-2)

        alpha, Phi = Helpers.mhd_eval_alphaPhi(mhd, bfield, boozer, r, phi, z+dz, t)
        assert np.allclose(alpha[:, 0], alpha0 + alphadalpha[:,4] * dz, rtol=1e-1)
        assert np.allclose(Phi[:, 0], Phi0 + PhidPhi[:,4] * dz, rtol=1e-1)

        alpha, Phi = Helpers.mhd_eval_alphaPhi(mhd, bfield, boozer, r, phi, z, t+dt)
        assert np.allclose(alpha[:, 0], alpha0 + alphadalpha[:,1] * dt, rtol=1e-2)
        assert np.allclose(Phi[:, 0], Phi0 + PhidPhi[:,1] * dt, rtol=1e-2)


    def boozer_map_coordinates(boozer, bfield, r, phi, z, t):
        bobj = Bfield()
        bobj.use(bfield)
        n = r.size
        psidpsi, thetadtheta, nudnu = np.zeros((n, 4)), np.zeros((n, 4)), np.zeros((n, 4))
        isinside = np.zeros(n, dtype="i4")
        for i in range(n):
            psithetazeta = np.zeros(12)
            LIBASCOT.Boozer_map_coordinates(
                psithetazeta.ctypes.data_as(ct.POINTER(ct.c_double)),
                isinside[i : i + 1].ctypes.data_as(ct.POINTER(ct.c_int)),
                r[i],
                phi[i],
                z[i],
                t[i],
                ct.byref(boozer._cdata),
                ct.byref(bobj),
            )

            psidpsi[i, :] = psithetazeta[:4]
            thetadtheta[i, :] = psithetazeta[4:8]
            nudnu[i, :] = psithetazeta[8:]

        return psidpsi, thetadtheta, nudnu, isinside

    def bfield_eval_b_db(bfield, r, phi, z, t):
        obj = Bfield()
        obj.use(bfield)

        n = r.size
        b, jac = np.zeros((3, n)), np.zeros((12, n))
        for i in range(n):
            bdb = np.zeros(15)
            LIBASCOT.Bfield_eval_b_db(
                bdb.ctypes.data_as(ct.POINTER(ct.c_double)),
                r[i],
                phi[i],
                z[i],
                t[i],
                ct.byref(obj),
            )

            b[:, i] = bdb[:3]
            jac[:, i] = bdb[3:]

        return b, jac


@pytest.fixture
def helpers():
    return Helpers


@pytest.fixture
def bdata():
    rgrid = np.linspace(1.0, 3.0, 100) * unyt.m
    zgrid = np.linspace(-1.0, 1.0, 100) * unyt.m
    axisrz = np.array([2.0, 0.0]) * unyt.m

    R, Z = np.meshgrid(rgrid, zgrid)
    psi = ((R - axisrz[0]) ** 2 + (Z - axisrz[1]) ** 2).v * unyt.Wb/unyt.rad
    return {
        "rgrid": rgrid,
        "zgrid": zgrid,
        "psi": psi,
        "bphi": np.full(psi.shape, 1.0) * unyt.T,
        "axisrz": axisrz,
        "psilimits": (0.0, 1.0) * unyt.Wb/unyt.rad,
    }

@pytest.fixture
def boozerdata():

    def boozerangle(psi, alpha):
        """Helper that creates 'Boozer-like' angular data."""
        return psi**2 * (1 + np.sin(alpha)) * np.pi / 8

    psi = np.linspace(0.0, 1.0, 100) * unyt.dimensionless
    alpha0 = np.linspace(0, 2 * np.pi, 360)
    alpha1 = np.linspace(0, 2 * np.pi, 340)
    alpha2 = np.linspace(0, 2 * np.pi, 160)
    out = {
        "psigrid": psi,
        "boozerpoloidal": boozerangle(psi[:, None], alpha0[None, :])[:,:-1]
        * unyt.rad,
        "boozertoroidal": boozerangle(psi[:, None], alpha1[None, :])[:,:-1] * unyt.rad,
        "separatrix": np.array([2.0 + 1.0 * np.cos(alpha2), 1.0 * np.sin(alpha2)]).T
        * unyt.m,
    }
    return out
