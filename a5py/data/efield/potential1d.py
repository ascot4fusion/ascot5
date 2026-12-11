"""Defines 1D potential electric field input class and the corresponding factory
method.
"""

import ctypes
from typing import Optional

import unyt
from numpy.ctypeslib import ndpointer

from a5py import utils
from a5py.libascot import LIBASCOT, DataStruct, Spline1D, init_fun
from a5py.exceptions import AscotMeltdownError
from a5py.data.access import InputVariant, Leaf, TreeMixin


# pylint: disable=too-few-public-methods
class Struct(DataStruct):
    """Python wrapper for the struct in E_1DS.h."""

    _fields_ = [
        ("potential", Spline1D),
    ]


init_fun(
    "EfieldPotential1D_init",
    ctypes.POINTER(Struct),
    ctypes.c_size_t,
    ndpointer(ctypes.c_double, flags="C_CONTIGUOUS"),
    ndpointer(ctypes.c_double, flags="C_CONTIGUOUS"),
)

init_fun("EfieldPotential1D_free", ctypes.POINTER(Struct))


@Leaf.register
class EfieldPotential1D(InputVariant):
    """Radial electric field evaluated from the gradient of a 1D potential."""

    @property
    def rhogrid(self) -> unyt.unyt_array:
        """Radial grid in rho in which the data is tabulated."""
        if self._cdata is not None:
            return self._cdata.readonly_grid("x", "1", "potential")
        assert self._file is not None
        return self._file.read("rhogrid")

    @property
    def potential(self) -> unyt.unyt_array:
        """Electric potential with respect to minor radius."""
        if self._cdata is not None:
            return self._cdata.readonly_interp("potential", "V")
        assert self._file is not None
        return self._file.read("potential")


    def _stage(
        self, potential: unyt.unyt_array, rhogrid: unyt.unyt_array
    ) -> None:
        self._cdata = Struct()
        if LIBASCOT.EfieldPotential1D_init(
            ctypes.byref(self._cdata),
            rhogrid.size,
            rhogrid[[0, -1]],
            potential.v,
        ):
            self._cdata = None
            raise AscotMeltdownError("Could not initialize struct.")

    def _save_data(self) -> None:
        assert self._file is not None
        for field in ["rhogrid", "potential"]:
            self._file.write(field, getattr(self, field))

    def export(self) -> dict[str, unyt.unyt_array]:
        data = {
            "rhogrid": self.rhogrid.copy(),
            "potential": self.potential.copy(),
        }
        return data

    def stage(self) -> None:
        super().stage()
        self._stage(**self.export())

    def unstage(self) -> None:
        super().unstage()
        assert self._cdata is not None
        LIBASCOT.EfieldPotential1D_free(ctypes.byref(self._cdata))
        self._cdata = None


# pylint: disable=too-few-public-methods
class CreateMixin(TreeMixin):
    """Provides the factory method."""

    # pylint: disable=protected-access, too-many-arguments, too-many-locals
    def create_efieldpotential1d(
        self,
        rhogrid: utils.ArrayLike,
        potential: utils.ArrayLike,
        note: Optional[str]=None,
        activate: bool=False,
        preview: bool=False,
        save: Optional[bool]=None,
    ) -> EfieldPotential1D:
        r"""Create electric field input that is evaluated from a radial
        potential.

        This input was designed to use NEOTRANSP output.

        Parameters
        ----------
        rhogrid : array_like (nrho,)
            Radial grid in :math:`\rho` in which the data is tabulated.
        potential : array_like (nrho,)
            Derivative of electric potential with respect :math:`\rho`.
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
        inputdata : :class:`.EfieldPotential1D`
            Input variant created from the given parameters.

        Notes
        -----
        The electric field is evaluated from the gradient of the 1D potential
        and the gradient of the square root of the normalized poloidal flux:

        .. math::

            \mathbf{E} = -\frac{\partial V}{\partial \rho}
                         \nabla \rho.
        """
        with utils.validate_variables() as v:
            rhogrid = v.validate("rhogrid", rhogrid, (-1,), "1")

        nrho = rhogrid.size
        with utils.validate_variables() as v:
            potential = v.validate("potential", potential, (nrho,), "V")

        utils.validate_abscissa(rhogrid, "rhogrid")
        leaf = EfieldPotential1D(note=note)
        leaf._stage(
            rhogrid=rhogrid, potential=potential,
            )
        if preview:
            return leaf
        self._treemanager.enter_leaf(
            leaf, activate=activate, save=save, category="efield",
            )
        return leaf
