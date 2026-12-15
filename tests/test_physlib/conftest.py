import ctypes
import numpy as np
from numpy.ctypeslib import ndpointer


# Set to True when testing a single-precision libascot build.
USE_SINGLE_PRECISION = False

if USE_SINGLE_PRECISION:
    REAL_CTYPE = ctypes.c_float
    REAL_DTYPE = np.float32
else:
    REAL_CTYPE = ctypes.c_double
    REAL_DTYPE = np.float64

PTR_REAL = ndpointer(REAL_DTYPE, flags="C_CONTIGUOUS")