"""Defines triangular 3D wall mesh input and the corresponding factory method.
"""
import copy
import ctypes
from typing import Sized, Optional

import unyt
import numpy as np
from numpy.ctypeslib import ndpointer

from a5py import utils
from a5py.libascot import LIBASCOT, DataStruct, init_fun
from a5py.exceptions import AscotMeltdownError
from a5py.data.access import Leaf, TreeMixin
from .common import WallVariant


# pylint: disable=too-few-public-methods
class Struct(DataStruct):
    """Python wrapper for the struct in wall_3d.h."""

    _fields_ = [
        ("n", ctypes.c_size_t),
        ("depth", ctypes.c_size_t),
        ("n_tree_array", ctypes.c_size_t),
        ("flag", ctypes.POINTER(ctypes.c_int32)),
        ("xmin", ctypes.c_float),
        ("xmax", ctypes.c_float),
        ("ymin", ctypes.c_float),
        ("ymax", ctypes.c_float),
        ("zmin", ctypes.c_float),
        ("zmax", ctypes.c_float),
        ("vertices", ctypes.POINTER(ctypes.c_float)),
        ("tree_array", ctypes.POINTER(ctypes.c_size_t)),
        ]


init_fun(
    "WallTriangular3D_init",
    ctypes.POINTER(Struct),
    ctypes.c_size_t,
    ctypes.c_int,
    ndpointer(ctypes.c_float),
    ndpointer(ctypes.c_int),
    restype=ctypes.c_int,
    )

init_fun("WallTriangular3D_free", ctypes.POINTER(Struct))


@Leaf.register
class WallTriangular3D(WallVariant):
    """Wall mesh made of triangular elements."""

    @property
    def n(self) -> int:
        if self._cdata is not None:
            return self._cdata.readonly_carray("n", ())
        assert self._file is not None
        return self._file.read("vertices").size // 9

    @property
    def vertices(self) -> unyt.unyt_array:
        r""":math:`(x, y, z)` coordinates of the wall vertices."""
        if self._cdata is not None:
            return self._cdata.readonly_carray("vertices", (self.n, 3, 3), "m")
        assert self._file is not None
        return self._file.read("vertices")

    @property
    def octree_depth(self) -> int:
        if self._cdata is not None:
            return self._cdata.readonly_carray("depth", ())
        assert self._file is not None
        return self._file.read("octree_depth")

    # pylint: disable=too-many-arguments
    def _stage(
            self, vertices: unyt.unyt_array,
            octree_depth: int,
            flag: np.ndarray,
            labels: dict[str, int],
            ) -> None:
        self._cdata = Struct()
        self._labels = labels
        print(vertices.shape)
        if LIBASCOT.WallTriangular3D_init(
            ctypes.byref(self._cdata), vertices.shape[0], octree_depth, np.ascontiguousarray(vertices), flag,
            ):
            self._cdata = None
            raise AscotMeltdownError("Could not initialize struct.")

    def _save_data(self) -> None:
        assert self._file is not None
        self._file.write("vertices", self.vertices)
        self._file.write("octree_depth", self.octree_depth)
        self._save_flags_and_labels()

    def export(self) -> dict[str, unyt.unyt_array | np.ndarray]:
        fields = ["vertices", "octree_depth", "flag", "labels",]
        return {field: getattr(self, field).copy() for field in fields}

    def stage(self) -> None:
        super().stage()
        self._stage(**self.export())

    def unstage(self) -> None:
        super().unstage()
        assert self._cdata is not None
        LIBASCOT.WallTriangular3D_free(ctypes.byref(self._cdata))
        self._cdata = None


# pylint: disable=too-few-public-methods
class CreateMixin(TreeMixin):
    """Provides the factory method."""

    #pylint: disable=protected-access, too-many-arguments, too-many-locals
    def create_walltriangular3d(
            self,
            vertices: utils.ArrayLike,
            flag: Optional[np.ndarray]=None,
            labels: Optional[dict[str,int]]=None,
            octree_depth: Optional[int] = None,
            note: Optional[str]=None,
            activate: bool=False,
            preview: bool=False,
            save: Optional[bool]=None,
            ) -> WallTriangular3D:
        r"""Create triangular wall mesh represting the 3D wall.

        This input is a 3D wall model where the wall consists of small triangles
        that form a surface mesh. A wall collision happens when a marker
        intersects a wall triangle's plane.

        Parameters
        ----------
        vertices : array_like (n, 3, 3)
            Vertices of each triangle in :math:`(x,y,z)` coordinates.

            The first index is for the triangle, the second is the vertex, and
            the third the coordinate in :math:`(x,y,z)` order.
        flag : array_like (n,), *optional*
            Integer label for grouping wall elements.

            By grouping elements together (e.g. all elements that belong to
            the divertor form one group), investigating losses and wall loads
            component-wise becomes easier in post-processing. If ``flag`` is
            given, corresponding ``labels`` must be provided as well. By default
            all elements are simply labeled as "{wall: 0}".
        labels : dict[str,int], *optional*
            Human readable labels for the flag values.

            For example ``labels = {"divertor": 1, "firstwall": 2}``.
        octree_depth : int, *optional*
            The number of levels in the octree.

            By default this value is five.
        note : str, *optional*
            A short note to document this data.

            The first word of the note is converted to a tag which you can use
            to reference the data.
        activate : bool, *optional*
            Set this input as active on creation.
        preview : bool, *optional*
            If ``True``, the input is created but it is not included in the data
            structure nor saved to disk.

            The input cannot be used in a simulation but it can be previewed.
        save : bool, *optional*
            Store this input to disk.

        Returns
        -------
        obj : :class:`.WallTriangular3D`
            Input variant created from the given parameters.

        Notes
        -----
        During initialization, the volume that the wall occupies is divided into
        smaller volumes using *octree*. Collision checks are only made with
        respect to triangles that are in the cells where the marker has been
        present in the ongoing time-step.
        """
        if not isinstance(vertices, Sized):
            raise ValueError(
                "'vertices' must be an array with at least nine elements."
                )
        with utils.validate_variables() as v:
            vertices = v.validate("vertices", vertices, (-1, 3, 3), "m", dtype="f4")

        ntriangles = vertices.shape[0]
        with utils.validate_variables() as v:
            flag = v.validate(
                "flag", flag, (ntriangles,), dtype="i4", default=np.full(ntriangles, 0),
                )
            octree_depth = v.validate("octree_depth", octree_depth, (), dtype="i4", default=5)

        labels = WallVariant.validate_labels(labels, flag)
        leaf = WallTriangular3D(note=note)
        leaf._stage(vertices=vertices, octree_depth=octree_depth, flag=flag, labels=copy.deepcopy(labels))
        if preview:
            return leaf
        self._treemanager.enter_leaf(
            leaf, activate=activate, save=save, category="wall",
            )
        return leaf
