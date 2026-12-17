"""This module contains all wall model input variants.

.. autosummary::
    :nosignatures:

    ~WallContour2D
    ~WallTriangular3D
    ~CreateWallMixin.create_wallcontour2d
    ~CreateWallMixin.create_walltriangular3d

.. rubric:: Classes

.. autoclass:: WallContour2D
    :members:

.. autoclass:: WallTriangular3D
    :members:

.. autoclass:: CreateWallMixin
    :members:
    :inherited-members:
"""
import ctypes

from a5py.libascot import input_category

from . import contour2d
from . import triangular3d
from .contour2d import WallContour2D
from .triangular3d import WallTriangular3D


# pylint: disable=too-few-public-methods
@input_category
class Wall(ctypes.Structure):
    """Wrapper for the wall data in libascot.so."""

    _fields_ = [
        ("contour2d", ctypes.POINTER(contour2d.Struct)),
        ("triangular3d", ctypes.POINTER(triangular3d.Struct)),
        ("type", ctypes.c_int32),
        ]


# pylint: disable=too-many-ancestors
class CreateWallMixin(
    contour2d.CreateMixin,
    triangular3d.CreateMixin,
    ):
    """Mixin class used by :class:`.AscotData` to create wall input.

    This class just combines all the wall mixin classes.
    """

__all__  = [
    "CreateWallMixin",
    "WallContour2D",
    "WallTriangular3D",
    ]
