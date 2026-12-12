"""Defines axisymmetric plasma input class and the corresponding factory method."""

import ctypes
from typing import Optional

import unyt
import numpy as np
from numpy.ctypeslib import ndpointer

from a5py import utils
from a5py.physlib import Species
from a5py.libascot import LIBASCOT, DataStruct, Linear2D, init_fun
from a5py.exceptions import AscotMeltdownError
from a5py.data.access import InputVariant, Leaf, TreeMixin


# pylint: disable=too-few-public-methods
class Struct(DataStruct):
    """Python wrapper for the struct in plasma_2D.h."""

    _fields_ = [
        ("nspecies", ctypes.c_size_t),
        ("anum", ctypes.POINTER(ctypes.c_int32)),
        ("znum", ctypes.POINTER(ctypes.c_int32)),
        ("charge", ctypes.POINTER(ctypes.c_int32)),
        ("mass", ctypes.POINTER(ctypes.c_double)),
        ("vtor", Linear2D),
        ("temperature", Linear2D * 2),
        ("density", ctypes.POINTER(Linear2D)),
    ]


init_fun(
    "PlasmaLinear2D_init",
    ctypes.POINTER(Struct),
    *(3 * [ctypes.c_size_t]),
    *(3 * [ndpointer(ctypes.c_int32, flags="C_CONTIGUOUS")]),
    *(8 * [ndpointer(ctypes.c_double, flags="C_CONTIGUOUS")]),
    restype=ctypes.c_int32,
)

init_fun("PlasmaLinear2D_free", ctypes.POINTER(Struct))


@Leaf.register
class PlasmaLinear2D(InputVariant):
    """Radial plasma profile."""

    @property
    def nr(self) -> int:
        """Number of radial grid points."""
        if self._cdata is not None:
            return self.rgrid.size
        assert self._file is not None
        return self._file.read("rgrid").size

    @property
    def nz(self) -> int:
        """Number of axial grid points."""
        if self._cdata is not None:
            return self.zgrid.size
        assert self._file is not None
        return self._file.read("zgrid").size

    @property
    def nion(self) -> int:
        """Number of ion species."""
        if self._cdata is not None:
            return int(self._cdata.readonly_carray("nspecies", ()) - 1)
        assert self._file is not None
        return self._file.read("znum").size

    @property
    def anum(self) -> np.ndarray:
        """Atomic mass number of each ion species."""
        return np.array([s.anum for s in self.species], dtype="i4")

    @property
    def znum(self) -> np.ndarray:
        """Atomic number of each ion species."""
        return np.array([s.znum for s in self.species], dtype="i4")

    @property
    def mass(self) -> unyt.unyt_array:
        """Mass of each ion species."""
        return unyt.unyt_array([s.mass for s in self.species], dtype="f8")

    @property
    def species(self) -> tuple[Species]:
        """The ion species that make up the plasma."""
        if self._cdata is not None:
            anum = self._cdata.readonly_carray("anum", (self.nion,))
            znum = self._cdata.readonly_carray("znum", (self.nion,))
        else:
            assert self._file is not None
            anum, znum = self._file.read("anum"), self._file.read("znum")
        return tuple(Species.from_znumanum(z, a) for a, z in zip(anum, znum))

    @property
    def rgrid(self) -> unyt.unyt_array:
        r"""Radial grid in which the data is tabulated."""
        if self._cdata is not None:
            return self._cdata.readonly_grid("x", "m", "density", 0)
        assert self._file is not None
        return self._file.read("rgrid")

    @property
    def zgrid(self) -> unyt.unyt_array:
        r"""Axial grid in which the data is tabulated."""
        if self._cdata is not None:
            return self._cdata.readonly_grid("y", "m", "density", 0)
        assert self._file is not None
        return self._file.read("zgrid")

    @property
    def ni(self) -> unyt.unyt_array:
        """Density for each ion species."""
        if self._cdata is not None:
            nr, nz = self.rgrid.size, self.zgrid.size
            nion = self.nion
            data = np.zeros((nr, nz, nion), dtype="f8") * unyt.m**-3
            for i in range(nion):
                data[:,:,i] = self._cdata.readonly_interp("density", "m**(-3)", i+1)
            data.flags.writeable = False
            return data
        assert self._file is not None
        return self._file.read("ni")

    @property
    def Ti(self) -> unyt.unyt_array:
        """Ion temperature."""
        if self._cdata is not None:
            return self._cdata.readonly_interp("temperature", "J", 1, convert="eV")
        assert self._file is not None
        return self._file.read("Ti")

    @property
    def ne(self) -> unyt.unyt_array:
        """Electron density."""
        if self._cdata is not None:
           return self._cdata.readonly_interp("density", "m**(-3)", 0)
        assert self._file is not None
        return self._file.read("ne")

    @property
    def Te(self) -> unyt.unyt_array:
        """Electron temperature."""
        if self._cdata is not None:
            return self._cdata.readonly_interp("temperature", "J", 0, convert="eV")
        assert self._file is not None
        return self._file.read("Te")

    @property
    def charge(self) -> unyt.unyt_array:
        """Ion charge states."""
        if self._cdata is not None:
            return self._cdata.readonly_carray("charge", (self.nion+1,), "e")[1:]
        assert self._file is not None
        return self._file.read("charge")

    @property
    def rotation(self) -> unyt.unyt_array:
        """Toroidal rotation of the plasma."""
        if self._cdata is not None:
            return self._cdata.readonly_interp("vtor", "rad/s")
        assert self._file is not None
        return self._file.read("rotation")

    # pylint: disable=too-many-arguments
    def _stage(
        self,
        species: list[Species],
        rgrid: unyt.unyt_array,
        zgrid: unyt.unyt_array,
        ni: unyt.unyt_array,
        Ti: unyt.unyt_array,
        ne: unyt.unyt_array,
        Te: unyt.unyt_array,
        charge: unyt.unyt_array,
        rotation: unyt.unyt_array,
    ) -> None:
        anum = np.array([s.anum for s in species], dtype="i4")
        znum = np.array([s.znum for s in species], dtype="i4")
        mass = unyt.unyt_array([s.mass for s in species], dtype="f8")
        self._cdata = Struct()
        if LIBASCOT.PlasmaLinear2D_init(
            ctypes.byref(self._cdata),
            rgrid.size,
            zgrid.size,
            len(species),
            anum,
            znum,
            charge.to("e").v.astype("int32"),
            mass.to("kg").v,
            rgrid[[0, -1]].v,
            zgrid[[0, -1]].v,
            Te.to("J").v,
            Ti.to("J").v,
            ne.v,
            np.ascontiguousarray(ni.transpose(2,0,1).v),
            rotation.v,
        ):
            self._cdata = None
            raise AscotMeltdownError("Could not initialize struct.")

    def _save_data(self) -> None:
        assert self._file is not None
        for field in [
            "rgrid",
            "zgrid",
            "ni",
            "Ti",
            "ne",
            "Te",
            "anum",
            "znum",
            "charge",
            "rotation",
        ]:
            self._file.write(field, getattr(self, field))

    def export(self) -> dict[str, unyt.unyt_array | list[Species]]:
        fields = [
            "rgrid",
            "zgrid",
            "ni",
            "Ti",
            "ne",
            "Te",
            "charge",
            "rotation",
        ]
        out = {field: getattr(self, field).copy() for field in fields}
        out["species"] = list(self.species)
        return out

    def stage(self) -> None:
        super().stage()
        self._stage(
            species=self.species,
            rgrid=self.rgrid,
            zgrid=self.zgrid,
            ni=self.ni,
            Ti=self.Ti,
            ne=self.ne,
            Te=self.Te,
            charge=self.charge,
            rotation=self.rotation,
        )

    def unstage(self) -> None:
        super().unstage()
        assert self._cdata is not None
        LIBASCOT.PlasmaLinear2D_free(ctypes.byref(self._cdata))
        self._cdata = None


# pylint: disable=too-few-public-methods
class CreateMixin(TreeMixin):
    """Provides the factory method."""

    # pylint: disable=protected-access, too-many-arguments, too-many-locals
    def create_plasmalinear2d(
        self,
        species: list[str] | list[Species],
        rgrid: unyt.unyt_array,
        zgrid: unyt.unyt_array,
        ni: unyt.unyt_array,
        Ti: unyt.unyt_array,
        ne: Optional[unyt.unyt_array] = None,
        Te: Optional[unyt.unyt_array] = None,
        charge: Optional[unyt.unyt_array] = None,
        rotation: Optional[unyt.unyt_array] = None,
        note: Optional[str] = None,
        activate: bool = False,
        preview: bool = False,
        save: Optional[bool] = None,
    ) -> PlasmaLinear2D:
        r"""Create plasma profiles that have only radial dependency.

        This is the most usual plasma input. The profiles should extend beyond
        separatrix since they are not automatically extrapolated and marker will
        be terminated if it enters a region where plasma data is not defined.

        The data is interpolated linearly.

        Parameters
        ----------
        species : list[str] *or* list[:class:`.Species`] (nion,)
            The ion species that make up the plasma.
        rgrid : array_like (nr,)
            Radial grid in :math:`R` in which the data is tabulated.
        zgrid : array_like (nz,)
            Axial grid in :math:`z` in which the data is tabulated.
        ni : array_like (nr,nz,nion)
            Density for each ion species.
        Ti : array_like (nr,nz,)
            Ion temperature.
        ne : array_like (nr,nz,), *optional*
            Electron density.

            By default, the electron density is determined from the ion charge
            density so that the plasma is quasi-neutral.
        Te : array_like (nr,nz,), *optional*
            Electron temperature.

            Same as ion temperature by default.
        charge : array_like (nion,), *optional*
            Ion charge states.

            Ions are fully ionized by default.
        rotation : array_like (nr,nz,), *optional*
            Toroidal rotation of the plasma.

            Zero by default.
        note : str, *optional*
            A short note to document this data.

            The first word of the note is converted to a tag which you can use
            to reference the data.
        activate : bool, *optional*
            Set this input as active on creation.
        preview : bool, *optional*
            If True, the input is created but it is not included in the data
            structure nor saved to disk.

            The input cannot be used in a simulation but it can be previewed.
        save : bool, *optional*
            Store this input to disk.

        Returns
        -------
        data : :class:`.PlasmaLinear2D`
            Input variant created from the given parameters.
        """
        species = [
            s if isinstance(s, Species) else Species.from_string(s) for s in species
        ]
        if len(species) == 0:
            raise ValueError("At least one species must be specified.")

        nion = len(species)
        znum = np.array([s.znum for s in species])

        with utils.validate_variables() as v:
            rgrid = v.validate("rgrid", rgrid, (-1,), "m")
            zgrid = v.validate("zgrid", zgrid, (-1,), "m")

        nr, nz = rgrid.size, zgrid.size
        ni = utils.scalar2array(ni, (nr, nz, nion))
        Ti = utils.scalar2array(Ti, (nr, nz))
        with utils.validate_variables() as v:
            ni = v.validate("ni", ni, (nr, nz, nion), "m**(-3)")
            Ti = v.validate("Ti", Ti, (nr, nz), "eV")
            charge = v.validate("charge", charge, (nion,), "e", "i4", default=znum)
            rotation = v.validate(
                "rotation", rotation, (nr, nz), "rad/s", default=np.full((nr, nz), 0)
            )

        if charge is None:
            charge_density = np.matmul(ni, znum)
        else:
            charge_density = np.matmul(ni, charge) / unyt.e

        ne = utils.scalar2array(ne, (nr, nz))
        Te = utils.scalar2array(Te, (nr, nz))
        with utils.validate_variables() as v:
            ne = v.validate("ne", ne, (nr, nz), "m**(-3)", default=charge_density)
            Te = v.validate("Te", Te, (nr, nz), "eV", default=Ti.v)

        utils.validate_abscissa(rgrid, "rgrid")
        utils.validate_abscissa(zgrid, "zgrid")
        leaf = PlasmaLinear2D(note=note)
        leaf._stage(
            species=species,
            rgrid=rgrid,
            zgrid=zgrid,
            ni=ni,
            Ti=Ti,
            ne=ne,
            Te=Te,
            charge=charge,
            rotation=rotation,
        )
        if preview:
            return leaf
        self._treemanager.enter_leaf(
            leaf,
            activate=activate,
            save=save,
            category="plasma",
        )
        return leaf
