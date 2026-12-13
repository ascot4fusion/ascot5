import numpy as np
import unyt
from scipy.interpolate import RectBivariateSpline

from a5py import Ascot, utils
from a5py.engine.interpolate import evaluate
from a5py.physlib import quadtree2d

from .template import InputTemplate


class BfieldToQuadtree(InputTemplate):

    # pylint: disable=too-many-arguments
    def __init__(
        self,
        ascot: Ascot,
        field: quadtree2d.Field,
        rlim,
        zlim,
        nx0: int,
        ny0: int,
        axisrz,
        psilimits,
        residual: bool = False,
        psi_tolerance: float = 1e-6,
        b_tolerance: float = 1e-5,
        jac_tolerance: float = 1e-4,
        split1=None,
        split2=None,
    ):
        r"""Store an axisymmetric magnetic field in an adaptive spline tree.

        The box is divided into ``nx0`` x ``ny0`` coarse cells, which are
        refined to 1/8 and 1/64 of their size where needed to meet the
        tolerances. The coarse cells should be small enough to roughly resolve
        the field. The outcome is summarized in :attr:`report` (see
        :func:`a5py.physlib.quadtree2d.build_quadtree2d`).

        Parameters
        ----------
        ascot : :class:`Ascot`
            The Ascot object where the input will be created.
        field : callable
            ``field(r, z)`` returning :math:`(\psi, B_R, B_\phi, B_z)` at
            points ``(n,)`` in m as an array ``(n, 4)`` in Wb/rad and T. Its
            derivatives are computed with finite differences, so it must be
            smooth.
        rlim : array_like (2,)
            Box limits in :math:`R`.
        zlim : array_like (2,)
            Box limits in :math:`z`.
        nx0 : int
            Number of coarse cells in :math:`R` (at least 4).
        ny0 : int
            Number of coarse cells in :math:`z` (at least 4).
        axisrz : array_like (2,)
            Magnetic axis :math:`(R, z)` coordinates.
        psilimits : array_like (2,)
            Poloidal flux values on the magnetic axis and on the separatrix.
        residual : bool, *optional*
            Also store the part of :math:`B_R` and :math:`B_z` that is not
            given by psi.

            By default they are given by psi alone, which keeps the field
            divergence-free, and ``ValueError`` is raised if the field does
            not agree with psi within the tolerance of B. Storing the residual
            reproduces the field but doubles the size of the tree, and the
            field is no longer divergence-free.
        psi_tolerance : float, *optional*
            Maximum error of psi relative to
            :math:`|\psi_\mathrm{sep} - \psi_\mathrm{axis}|`.
        b_tolerance : float, *optional*
            Maximum error of :math:`\mathbf{B}` relative to :math:`|B|`.
        jac_tolerance : float, *optional*
            Maximum error of :math:`\nabla\mathbf{B}` relative to
            :math:`|B|` / 1 m.
        split1 : array_like (n, 2), *optional*
            Coarse cells :math:`(i, j)` that are always split into 8 x 8
            level-1 cells; cell :math:`(i, j)` spans
            ``rlim[0] + i*dR ... rlim[0] + (i+1)*dR`` with
            ``dR = (rlim[1] - rlim[0]) / nx0``, and likewise in :math:`z`.
        split2 : array_like (n, 2), *optional*
            Level-1 cells (indexed as coarse cells but with ``8*nx0`` x
            ``8*ny0`` cells) that are always split into 8 x 8 level-2 cells.
            They must be at least 3 level-1 cells from the box edge.
        """
        with utils.validate_variables() as v:
            rlim = v.validate("rlim", rlim, (2,), "m")
            zlim = v.validate("zlim", zlim, (2,), "m")
            axisrz = v.validate("axisrz", axisrz, (2,), "m")
            psilimits = v.validate("psilimits", psilimits, (2,), "Wb/rad")

        def evaluate_tree(root, tab1, c0, cn, r, z):
            leaf = ascot.data.create_bfieldquadtree2d(
                rlim, zlim, axisrz, psilimits, root, tab1, c0, cn,
                preview=True,
                )
            return np.column_stack([q.v for q in evaluate(
                r * unyt.m, 0 * unyt.rad, z * unyt.m, 0 * unyt.s, "psi", "br",
                "bphi", "bz", "brdr", "brdz", "bphidr", "bphidz", "bzdr",
                "bzdz", bfield=leaf,
                )])

        root, tab1, c0, cn, self.report = quadtree2d.build_quadtree2d(
            field, rlim.v, zlim.v, nx0, ny0, psilimits.v, evaluate_tree,
            psi_tolerance, b_tolerance, jac_tolerance, residual=residual,
            split1=split1, split2=split2,
            )
        data = {
            "rlim": rlim,
            "zlim": zlim,
            "axisrz": axisrz,
            "psilimits": psilimits,
            "root": root,
            "tab1": tab1,
            "c0": c0,
            "cn": cn,
        }
        super().__init__(ascot, "bfieldquadtree2d", data)


class GriddedBfieldToQuadtree(BfieldToQuadtree):

    # pylint: disable=too-many-arguments
    def __init__(
        self,
        ascot: Ascot,
        rgrid,
        zgrid,
        psi,
        bphi,
        nx0: int,
        ny0: int,
        axisrz,
        psilimits,
        br=None,
        bz=None,
        psi_tolerance: float = 1e-6,
        b_tolerance: float = 1e-5,
        jac_tolerance: float = 1e-4,
        split1=None,
        split2=None,
    ):
        """Store a gridded axisymmetric field in an adaptive spline tree.

        The field is the bicubic interpolant of the grid, and the box is the
        extent of the grid. The grid does not need to align with the cells of
        the tree.

        Parameters
        ----------
        ascot : :class:`Ascot`
            The Ascot object where the input will be created.
        rgrid : array_like (nr,)
            Uniform grid in :math:`R` on which the fields are tabulated.
        zgrid : array_like (nz,)
            Uniform grid in :math:`z` on which the fields are tabulated.
        psi : array_like (nr, nz)
            Poloidal flux.
        bphi : array_like (nr, nz)
            Toroidal magnetic field.
        nx0 : int
            Number of coarse cells in :math:`R` (at least 4).
        ny0 : int
            Number of coarse cells in :math:`z` (at least 4).
        axisrz : array_like (2,)
            Magnetic axis :math:`(R, z)` coordinates.
        psilimits : array_like (2,)
            Poloidal flux values on the magnetic axis and on the separatrix.
        br : array_like (nr, nz), *optional*
            Non-equilibrium :math:`B_R` added to the part given by psi, as in
            :class:`.BfieldSpline2D`.
        bz : array_like (nr, nz), *optional*
            Non-equilibrium :math:`B_z` added to the part given by psi.
        psi_tolerance, b_tolerance, jac_tolerance : float, *optional*
            See :class:`BfieldToQuadtree`.
        split1 : array_like (n, 2), *optional*
            See :class:`BfieldToQuadtree`.
        split2 : array_like (n, 2), *optional*
            See :class:`BfieldToQuadtree`.
        """
        with utils.validate_variables() as v:
            rgrid = v.validate("rgrid", rgrid, (-1,), "m")
            zgrid = v.validate("zgrid", zgrid, (-1,), "m")
        nr, nz = rgrid.size, zgrid.size
        residual = br is not None or bz is not None
        with utils.validate_variables() as v:
            psi = v.validate("psi", psi, (nr, nz), "Wb/rad")
            bphi = v.validate("bphi", bphi, (nr, nz), "T")
            br = v.validate(
                "br", br, (nr, nz), "T", default=np.zeros((nr, nz))
                )
            bz = v.validate(
                "bz", bz, (nr, nz), "T", default=np.zeros((nr, nz))
                )
        utils.validate_abscissa(rgrid, "rgrid")
        utils.validate_abscissa(zgrid, "zgrid")

        psi, bphi, br, bz = (
            RectBivariateSpline(rgrid.v, zgrid.v, f.v, kx=3, ky=3)
            for f in (psi, bphi, br, bz)
        )

        def field(r, z):
            return np.column_stack([
                psi.ev(r, z),
                br.ev(r, z) - psi.ev(r, z, dy=1) / r,
                bphi.ev(r, z),
                bz.ev(r, z) + psi.ev(r, z, dx=1) / r,
            ])

        super().__init__(
            ascot, field, rgrid[[0, -1]], zgrid[[0, -1]], nx0, ny0, axisrz,
            psilimits, residual=residual, psi_tolerance=psi_tolerance,
            b_tolerance=b_tolerance, jac_tolerance=jac_tolerance,
            split1=split1, split2=split2,
            )
