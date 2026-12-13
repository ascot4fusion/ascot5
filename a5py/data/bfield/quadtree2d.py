"""Defines :class:`BfieldQuadtree2D` axisymmetric adaptive spline-tree field
input class and the corresponding factory method.
"""
import ctypes

import numpy as np
import unyt
from numpy.ctypeslib import ndpointer

from a5py import utils
from a5py.data.access import InputVariant, Leaf, TreeMixin
from a5py.exceptions import AscotMeltdownError
from a5py.libascot import LIBASCOT, BQuadtree2D, DataStruct, init_fun


# pylint: disable=too-few-public-methods
class Struct(DataStruct):
    """Python wrapper for the BfieldQuadtree2D struct in bfield_data.h."""

    _fields_ = [
        ("axisrz", ctypes.c_double * 2),
        ("psilimits", ctypes.c_double * 2),
        ("tree", BQuadtree2D),
        ]


init_fun(
    "BfieldQuadtree2D_init",
    ctypes.POINTER(Struct),
    *(5*[ctypes.c_size_t]),
    *(4*[ndpointer(ctypes.c_double)]),
    *(2*[ndpointer(ctypes.c_int)]),
    *(2*[ndpointer(ctypes.c_double)]),
    restype=ctypes.c_int32,
    )

init_fun("BfieldQuadtree2D_free", ctypes.POINTER(Struct))


@Leaf.register
class BfieldQuadtree2D(InputVariant):
    """Axisymmetric tokamak field stored in an adaptive spline tree."""

    _cdata: Struct | None

    @property
    def rlim(self) -> unyt.unyt_array:
        """Box limits in :math:`R`."""
        if self._cdata is not None:
            return self._cdata.tree.readonly_carray("xlim", (2,), "m")
        assert self._file is not None
        return self._file.read("rlim")

    @property
    def zlim(self) -> unyt.unyt_array:
        """Box limits in :math:`z`."""
        if self._cdata is not None:
            return self._cdata.tree.readonly_carray("ylim", (2,), "m")
        assert self._file is not None
        return self._file.read("zlim")

    @property
    def axisrz(self) -> unyt.unyt_array:
        r"""Magnetic axis :math:`(R, z)` coordinates."""
        if self._cdata is not None:
            return self._cdata.readonly_carray("axisrz", (2,), "m")
        assert self._file is not None
        return self._file.read("axisrz")

    @property
    def psilimits(self) -> unyt.unyt_array:
        """Poloidal flux values on the magnetic axis and on the separatrix."""
        if self._cdata is not None:
            return self._cdata.readonly_carray("psilimits", (2,), "Wb/rad")
        assert self._file is not None
        return self._file.read("psilimits")

    @property
    def root(self) -> np.ndarray:
        """Level-1 patch index of each coarse cell, or -1 (nx0, ny0)."""
        if self._cdata is not None:
            tree = self._cdata.tree
            return tree.readonly_carray("root", (tree.nx0, tree.ny0))
        assert self._file is not None
        return self._file.read("root")

    @property
    def tab1(self) -> np.ndarray:
        """Level-2 patch index of each level-1 cell, or -1 (n1, 64)."""
        if self._cdata is not None:
            tree = self._cdata.tree
            return tree.readonly_carray("tab1", (tree.n1, 64))
        assert self._file is not None
        return self._file.read("tab1")

    @property
    def c0(self) -> np.ndarray:
        """Coarse grid point data (nx0+1, ny0+1, nfield, 4)."""
        if self._cdata is not None:
            tree = self._cdata.tree
            return tree.readonly_carray(
                "c0", (tree.nx0 + 1, tree.ny0 + 1, tree.nfield, 4)
                )
        assert self._file is not None
        return self._file.read("c0")

    @property
    def cn(self) -> np.ndarray:
        """Patch point data (n1+n2, 9, 9, nfield, 4)."""
        if self._cdata is not None:
            tree = self._cdata.tree
            return tree.readonly_carray(
                "cn", (tree.n1 + tree.n2, 9, 9, tree.nfield, 4)
                )
        assert self._file is not None
        return self._file.read("cn")

    #pylint: disable=too-many-arguments
    def _stage(
            self, rlim: unyt.unyt_array,
            zlim: unyt.unyt_array,
            axisrz: unyt.unyt_array,
            psilimits: unyt.unyt_array,
            root: np.ndarray,
            tab1: np.ndarray,
            c0: np.ndarray,
            cn: np.ndarray,
            ) -> None:
        # The tree uses the data in place, so it is copied here to make sure it
        # is C-contiguous and not shared with the caller. The struct keeps the
        # copies alive; they are released with the struct.
        buffers = {
            name: np.array(data, dtype=dtype, order="C", copy=True)
            for name, data, dtype in [
                ("root", root, np.intc), ("tab1", tab1, np.intc),
                ("c0", c0, np.float64), ("cn", cn, np.float64),
                ]
            }
        for buffer in buffers.values():
            buffer.flags.writeable = False
        n1 = buffers["tab1"].shape[0]
        self._cdata = Struct()
        self._cdata._buffers = buffers
        if LIBASCOT.BfieldQuadtree2D_init(
            ctypes.byref(self._cdata), root.shape[0], root.shape[1],
            c0.shape[2], n1, cn.shape[0] - n1, rlim.v, zlim.v, axisrz.v,
            psilimits.v, buffers["root"], buffers["tab1"], buffers["c0"],
            buffers["cn"],
            ):
            self._cdata = None
            raise AscotMeltdownError("Could not initialize struct.")

    def _save_data(self) -> None:
        assert self._file is not None
        for field in [
            "rlim", "zlim", "axisrz", "psilimits", "root", "tab1", "c0", "cn",
        ]:
            self._file.write(field, getattr(self, field))

    def export(self) -> dict[str, unyt.unyt_array | np.ndarray]:
        fields = [
            "rlim", "zlim", "axisrz", "psilimits", "root", "tab1", "c0", "cn",
        ]
        return {field: getattr(self, field).copy() for field in fields}

    def stage(self) -> None:
        super().stage()
        self._stage(
            rlim=self.rlim, zlim=self.zlim, axisrz=self.axisrz,
            psilimits=self.psilimits, root=self.root, tab1=self.tab1,
            c0=self.c0, cn=self.cn,
            )

    def unstage(self) -> None:
        super().unstage()
        assert self._cdata is not None
        LIBASCOT.BfieldQuadtree2D_free(ctypes.byref(self._cdata))
        self._cdata = None


# pylint: disable=too-few-public-methods
class CreateMixin(TreeMixin):
    """Provides the factory method."""

    #pylint: disable=protected-access, too-many-arguments, too-many-locals
    def create_bfieldquadtree2d(
            self,
            rlim: utils.ArrayLike,
            zlim: utils.ArrayLike,
            axisrz: utils.ArrayLike,
            psilimits: utils.ArrayLike,
            root: utils.ArrayLike,
            tab1: utils.ArrayLike,
            c0: utils.ArrayLike,
            cn: utils.ArrayLike,
            note: str | None =None,
            activate: bool=False,
            preview: bool=False,
            save: bool | None =None,
            ) -> BfieldQuadtree2D:
        r"""Create an axisymmetric field stored in an adaptive spline tree.

        The arrays are produced by the tree builder. All arrays are indexed with
        :math:`R` before :math:`z`. Each point stores
        ``(f, f_RR, f_zz, f_RRzz)`` of the final field, in physical units, for
        each field ``psi - psilimits[0]``, ``F = R*Bphi`` and optionally the
        residual ``B_R``, ``B_z``.

        Parameters
        ----------
        rlim : array_like (2,)
            Box limits in :math:`R`.
        zlim : array_like (2,)
            Box limits in :math:`z`.
        axisrz : array_like (2,)
            Magnetic axis :math:`(R,z)` coordinates.
        psilimits : array_like (2,)
            Poloidal flux values on the magnetic axis and on the separatrix.
        root : array_like (nx0, ny0)
            Level-1 patch index of each coarse cell, or -1.
        tab1 : array_like (n1, 64)
            Level-2 patch index (in ``[n1, n1+n2)``) of each cell of each
            level-1 patch, or -1. Cell ``(i, j)`` of a patch is ``8*i + j``.
        c0 : array_like (nx0+1, ny0+1, nfield, 4)
            Coarse grid point data.
        cn : array_like (n1+n2, 9, 9, nfield, 4)
            Patch point data, level-1 patches first.
        note : str, *optional*
            A short note to document this data.
        activate : bool, *optional*
            Set this input as active on creation.
        preview : bool, *optional*
            If ``True``, the input is created but it is not included in the data
            structure nor saved to disk.
        save : bool, *optional*
            Store this input to disk.

        Returns
        -------
        data : :class:`.BfieldQuadtree2D`
            Input variant created from the given parameters.
        """
        with utils.validate_variables() as v:
            rlim = v.validate("rlim", rlim, (2,), "m")
            zlim = v.validate("zlim", zlim, (2,), "m")
            axisrz = v.validate("axisrz", axisrz, (2,), "m")
            psilimits = v.validate("psilimits", psilimits, (2,), "Wb/rad")
            root = v.validate(
                "root", root, (np.shape(root)[0], -1), dtype="i4"
                )
            tab1 = v.validate("tab1", tab1, (-1, 64), dtype="i4")
        nx0, ny0 = root.shape
        with utils.validate_variables() as v:
            c0 = v.validate("c0", c0, (nx0 + 1, ny0 + 1, -1, 4))
        with utils.validate_variables() as v:
            cn = v.validate("cn", cn, (-1, 9, 9, c0.shape[2], 4))

        leaf = BfieldQuadtree2D(note=note)
        leaf._stage(
            rlim=rlim, zlim=zlim, axisrz=axisrz, psilimits=psilimits,
            root=root, tab1=tab1, c0=c0, cn=cn,
            )
        if preview:
            return leaf
        self._treemanager.enter_leaf(
            leaf, activate=activate, save=save, category="bfield",
            )
        return leaf
