import ctypes as ct

import pytest
import numpy as np
import unyt
from numpy.ctypeslib import ndpointer

from a5py.libascot import LIBASCOT, init_fun
from a5py.data import Wall


init_fun(
    "Wall_eval_intersection",
    ndpointer(ct.c_double),
    ct.c_double,
    ct.c_double,
    ct.c_double,
    ct.c_double,
    ct.c_double,
    ct.c_double,
    ct.POINTER(Wall),
    restype=ct.c_int,
)

init_fun(
    "Wall_get_n_elements",
    ct.POINTER(Wall),
    restype=ct.c_size_t,
)

init_fun(
    "Wall_get_flag",
    ct.c_size_t,
    ct.POINTER(Wall),
    restype=ct.c_int,
)


class Helpers():

    def wall_eval_intersection(wall, r1, r2, phi1, phi2, z1, z2):
        obj = Wall()
        obj.use(wall)

        n = r1.size
        k = np.zeros((n, 3))
        ids = np.zeros(n)
        for i in range(n):
            ids[i] = LIBASCOT.Wall_eval_intersection(
                k[i],
                r1[i], phi1[i], z1[i], r2[i], phi2[i], z2[i],
                ct.byref(obj),
            )

        return k, ids

    def assert_flags(wall):
        obj = Wall()
        obj.use(wall)

        for i, flag in enumerate(wall.flag):
            flag0 = LIBASCOT.Wall_get_flag(i, ct.byref(obj))
            assert flag == flag0


@pytest.fixture
def helpers():
    return Helpers
