import ctypes
import numpy as np
from numpy.ctypeslib import ndpointer
import pytest

import matplotlib.pyplot as plt

from a5py.data.atomic import *
from a5py.templates.import_atomic import ImportAtomicData, calculate_maxwellian_average
from a5py import Ascot

from a5py.libascot import LIBASCOT, init_fun

init_fun(
    "Atomic_eval_bms",
    ndpointer(ctypes.c_double),
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_size_t,
    ndpointer(ctypes.c_int),
    ndpointer(ctypes.c_int),
    ctypes.c_double,
    ctypes.c_double,
    ndpointer(ctypes.c_double),
    ctypes.c_int,
    ctypes.POINTER(Struct),
    restype=ctypes.c_uint32,
)


init_fun(
    "Atomic_eval_cx",
    ndpointer(ctypes.c_double),
    ctypes.c_int,
    ctypes.c_double,
    ctypes.c_size_t,
    ndpointer(ctypes.c_int),
    ndpointer(ctypes.c_int),
    ctypes.c_double,
    ndpointer(ctypes.c_double),
    ctypes.c_int,
    ctypes.POINTER(Struct),
    restype=ctypes.c_uint32,
)


init_fun(
    "Atomic_eval_ii",
    ndpointer(ctypes.c_double),
    ctypes.c_int,
    ctypes.c_double,
    ctypes.c_size_t,
    ndpointer(ctypes.c_int),
    ndpointer(ctypes.c_int),
    ctypes.c_double,
    ndpointer(ctypes.c_double),
    ctypes.c_int,
    ctypes.POINTER(Struct),
    restype=ctypes.c_uint32,
)

init_fun(
    "Atomic_eval_ei",
    ndpointer(ctypes.c_double),
    ctypes.c_int,
    ctypes.c_int,
    ctypes.c_int,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_int,
    ctypes.POINTER(Struct),
    restype=ctypes.c_uint32,
)


@pytest.mark.skip(reason="Not fully implemented")
def test_init():
    ascot = Ascot()

    d = BMSdata(
        "H",
        0,
        "H",
        1,
        np.logspace(15, 21, 7),
        np.linspace(1e3, 3e4, 10),
        np.logspace(3, 6, 20),
        np.full((20, 10, 7), 1.0),
    )

    #leaf = ascot.data.create_atomic([d])
    leaf = ascot.data.create_atomic([], [])

    ratecoeff = np.zeros((1,))
    LIBASCOT.Atomic_eval_bms(
        ratecoeff.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        1,
        1,
        (1e5*unyt.eV).to("J").v,
        ((1.0*unyt.amu).to("kg")).v,
        1,
        np.array([1], dtype=np.int32).ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        np.array([1], dtype=np.int32).ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        (1e3*unyt.eV).to("J").v,
        1e19,
        np.full((1,), 1e19, dtype=np.float64).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        0,
        ctypes.byref(leaf._cdata),
    )
    print(ratecoeff)


@pytest.mark.skip(reason="Not fully implemented")
def test_import_bms():
    ascot = Ascot()
    template = ImportAtomicData(ascot)
    leaf = template.create_input()

    n = 100
    ekin = np.linspace(5e4, 1e6, n) * unyt.eV
    ratecoeff0 = np.zeros(n)*unyt.m**3/unyt.s
    for i in range(n):
        LIBASCOT.Atomic_eval_bms(
            ratecoeff0[i:i+1],
            (ekin[i]).to("J").v,
            ((1.0*unyt.amu).to("kg")).v,
            1,
            np.array([1], dtype=np.int32),
            np.array([1], dtype=np.int32),
            (1e3*unyt.eV).to("J").v,
            1e19,
            np.full((1,), 1e19, dtype=np.float64),
            0,
            ctypes.byref(leaf._cdata),
        )
        #print(err, (ratecoeff0[i]/1e19).to("cm**3/s").v)

    template.import_openadas_bms(
        "bmsdata.txt", "H", ("H", 1)
    )
    leaf = template.create_input()
    ratecoeff1 = np.zeros(n)*unyt.m**3/unyt.s
    for i in range(n):
        LIBASCOT.Atomic_eval_bms(
            ratecoeff1[i:i+1],
            (ekin[i]).to("J").v,
            ((1.0*unyt.amu).to("kg")).v,
            1,
            np.array([1], dtype=np.int32),
            np.array([1], dtype=np.int32),
            (1e3*unyt.eV).to("J").v,
            1e19,
            np.full((1,), 1e19, dtype=np.float64),
            0,
            ctypes.byref(leaf._cdata),
        )
        #print(err, (ratecoeff1[i]/1e19).to("cm**3/s").v)

    _, ax = plt.subplots()
    ax.plot(ekin.to("eV"), ratecoeff0.to("cm**3/s"))
    ax.plot(ekin.to("eV"), ratecoeff1.to("cm**3/s"))
    ax.set_xlabel("Ekin [eV]")
    ax.set_ylabel(r"Rate Coefficient [cm$^3$/s]")
    plt.legend(["Suzuki", "Open-ADAS"])
    plt.show()


@pytest.mark.skip(reason="Not fully implemented")
def test_import_cx():
    ascot = Ascot()
    template = ImportAtomicData(ascot)
    leaf = template.create_input()

    n = 100
    ekin = np.linspace(2e4, 1e5, n) * unyt.eV
    ratecoeff0 = np.zeros(n)*unyt.m**3/unyt.s
    for i in range(n):
        err = LIBASCOT.Atomic_eval_cx(
            ratecoeff0[i:i+1],
            1,
            (ekin[i]).to("J").v,
            1,
            np.array([1], dtype=np.int32),
            np.array([1], dtype=np.int32),
            (9.999e2*unyt.eV).to("J").v,
            np.full((1,), 1e19),
            0,
            ctypes.byref(leaf._cdata),
        )
        #print(err, (ratecoeff0[i]/1e19).to("cm**3/s").v)


    template.import_aladdin_cx(
        "cxdata.txt", ("H", 1), "H"
    )
    leaf = template.create_input()
    ratecoeff1 = np.zeros(n)*unyt.m**3/unyt.s
    for i in range(n):
        err = LIBASCOT.Atomic_eval_cx(
            ratecoeff1[i:i+1],
            1,
            (ekin[i]).to("J").v,
            1,
            np.array([1], dtype=np.int32),
            np.array([1], dtype=np.int32),
            (9.999e2*unyt.eV).to("J").v,
            np.full((1,), 1e19),
            0,
            ctypes.byref(leaf._cdata),
        )
        #print(err, (ratecoeff1[i]/1e19).to("cm**3/s").v)

    _, ax = plt.subplots()
    ax.plot(ekin.to("eV"), ratecoeff0.to("cm**3/s")/1e19)
    ax.plot(ekin.to("eV"), ratecoeff1.to("cm**3/s")/1e19)
    ax.set_xlabel("Ekin [eV]")
    ax.set_ylabel(r"Rate Coefficient [cm$^3$/s]")
    plt.legend(["Lindsay-Stebbings", "IAEA-ALADDIN"])
    plt.show()


@pytest.mark.skip(reason="Not fully implemented")
def test_import_ii():
    ascot = Ascot()
    template = ImportAtomicData(ascot)
    leaf = template.create_input()

    n = 100
    ekin = 4*np.linspace(20e3, 500e3, n) * unyt.eV
    ratecoeff0 = np.zeros(n)*unyt.m**3/unyt.s
    for i in range(n):
        err = LIBASCOT.Atomic_eval_ii(
            ratecoeff0[i:i+1],
            1,
            ekin[i].to("J").v,
            1,
            np.array([1], dtype=np.int32),
            np.array([1], dtype=np.int32),
            (1e3*unyt.eV).to("J").v,
            np.full((1,), 1e19),
            0,
            ctypes.byref(leaf._cdata),
        )
        #print(err, ((ratecoeff0[i]/1e19)).to("cm**3/s").v)

    template.import_aladdin_ii(
       "iidata.txt", ("He4", 1), ("H", 1), "target"
    )
    leaf = template.create_input()
    ratecoeff1 = np.zeros(n)*unyt.m**3/unyt.s
    for i in range(n):
        err = LIBASCOT.Atomic_eval_ii(
            ratecoeff1[i:i+1],
            1,
            ekin[i].to("J").v,
            1,
            np.array([1], dtype=np.int32),
            np.array([1], dtype=np.int32),
            (1e3*unyt.eV).to("J").v,
            np.full((1,), 1e19),
            0,
            ctypes.byref(leaf._cdata),
        )
        #print(err, ((ratecoeff1[i]/1e19)).to("cm**3/s").v)
    # 6e-10 cm**3/s

    data = np.array([
        [4.25e-11, 6.14e-10, 1.60e-09, 2.70e-09, 3.89e-09, 6.27e-09, 2.55e-09],
        [4.30e-11, 6.14e-10, 1.60e-09, 2.74e-09, 3.93e-09, 6.27e-09, 2.55e-09],
        [4.37e-11, 6.14e-10, 1.59e-09, 2.74e-09, 3.93e-09, 6.27e-09, 2.55e-09],
        [4.46e-11, 6.14e-10, 1.59e-09, 2.74e-09, 3.93e-09, 6.27e-09, 2.55e-09],
        [4.52e-11, 6.15e-10, 1.59e-09, 2.74e-09, 3.93e-09, 6.26e-09, 2.55e-09],
        [4.70e-11, 6.16e-10, 1.60e-09, 2.74e-09, 3.92e-09, 6.26e-09, 2.55e-09],
        [4.98e-11, 6.18e-10, 1.60e-09, 2.74e-09, 3.92e-09, 6.25e-09, 2.55e-09],
        [5.30e-11, 6.21e-10, 1.60e-09, 2.75e-09, 3.91e-09, 6.25e-09, 2.54e-09],
        [5.57e-11, 6.24e-10, 1.60e-09, 2.75e-09, 3.91e-09, 6.24e-09, 2.54e-09],
        [6.36e-11, 6.35e-10, 1.61e-09, 2.76e-09, 3.90e-09, 6.23e-09, 2.54e-09],
        [7.68e-11, 6.56e-10, 1.63e-09, 2.78e-09, 3.89e-09, 6.21e-09, 2.54e-09],
        [9.48e-11, 6.87e-10, 1.67e-09, 2.81e-09, 3.89e-09, 6.19e-09, 2.54e-09],
        [1.12e-10, 7.17e-10, 1.70e-09, 2.83e-09, 3.89e-09, 6.18e-09, 2.54e-09],
        [1.69e-10, 8.17e-10, 1.80e-09, 2.89e-09, 3.91e-09, 6.13e-09, 2.53e-09],
        [2.88e-10, 1.01e-09, 1.98e-09, 3.01e-09, 3.96e-09, 6.05e-09, 2.52e-09],
        [4.80e-10, 1.27e-09, 2.22e-09, 3.17e-09, 4.02e-09, 5.95e-09, 2.51e-09],
        [6.80e-10, 1.51e-09, 2.42e-09, 3.30e-09, 4.07e-09, 5.86e-09, 2.49e-09],
        [1.34e-09, 2.16e-09, 2.93e-09, 3.62e-09, 4.21e-09, 5.60e-09, 2.44e-09]
    ])
    ekin0 = np.array([2, 4, 6, 8, 10, 20, 50])*1e4

    _, ax = plt.subplots()
    ax.plot(ekin, ratecoeff0.to("cm**3/s")/1e19)
    ax.plot(ekin, ratecoeff1.to("cm**3/s")/1e19)
    ax.plot(4*ekin0, data[12,:])
    ax.set_ylim(1e-11, 1e-8)
    plt.show()

@pytest.mark.skip(reason="Not fully implemented")
def test_import_ei():
    ascot = Ascot()
    template = ImportAtomicData(ascot)
    leaf = template.create_input()

    n = 100
    Te = np.linspace(1e2, 1e3, n) * unyt.eV
    ratecoeff0 = np.zeros(n)*unyt.m**3/unyt.s
    for i in range(n):
        err = LIBASCOT.Atomic_eval_ei(
            ratecoeff0[i:i+1],
            2,
            4,
            1,
            Te[i].to("J").v,
            1e19,
            0,
            ctypes.byref(leaf._cdata),
        )
        #print(err, ((ratecoeff0[i]/1e19)).to("cm**3/s").v)

    template.import_aladdin_ei(
        "eidata.txt", ("He4", 1),
    )
    leaf = template.create_input()

    ratecoeff1 = np.zeros(n)*unyt.m**3/unyt.s
    for i in range(n):
        err = LIBASCOT.Atomic_eval_ei(
            ratecoeff1[i:i+1],
            2,
            4,
            1,
            Te[i].to("J").v,
            1e19,
            0,
            ctypes.byref(leaf._cdata),
        )
        #print(err, ((ratecoeff1[i]/1e19)).to("cm**3/s").v)

    _, ax = plt.subplots()
    ax.plot(Te.to("eV"), ratecoeff0.to("cm**3/s")/1e19)
    ax.plot(Te.to("eV"), ratecoeff1.to("cm**3/s")/1e19)
    ax.set_xlabel(r"$T_e$ [eV]")
    ax.set_ylabel(r"Rate Coefficient [cm$^3$/s]")
    plt.legend(["Lotz model", "IAEA-ALADDIN"])
    plt.show()

@pytest.mark.skip(reason="Not fully implemented")
def test_maxwellian_average():
    mass = (1.0 * unyt.amu).to("kg").v
    energy = (np.logspace(-10, 10, 100) * unyt.eV).to("J").v
    T = (1e2 * unyt.eV).to("J").v
    sigma = np.ones_like(energy)

    sigma_v = calculate_maxwellian_average(0.0, T, mass, mass, energy, sigma)
    v_th = np.sqrt(2 * T / mass)
    expected = sigma[0] * v_th * 2 / np.sqrt(np.pi)

    assert sigma_v == pytest.approx(expected, rel=1e-3)
