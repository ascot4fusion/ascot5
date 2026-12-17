"""Defines :class:`BfieldMesh2D` axisymmetric magnetic field input class and
the corresponding factory method.
"""
import ctypes
from typing import Optional
import unyt
import numpy as np
from numpy.ctypeslib import ndpointer

from a5py import utils
from a5py.libascot import LIBASCOT, DataStruct, init_fun
from a5py.data.access import InputVariant, Leaf, TreeMixin
from a5py.exceptions import AscotMeltdownError

MeshIndex = ctypes.c_uint
"""Matches ``mesh_index_t`` in bah_data.h"""

BAHNodeIndex = ctypes.c_uint
"""Matches ``bah_node_index_t`` in bah_data.h"""

MESH_INDEX_NONE = np.iinfo(np.uint32).max
"""Neighbor index on the mesh boundary
Matches ``MESH_INDEX_NONE`` ``((mesh_index_t)(-1))`` in bah_data.h
"""

#pylint: disable=too-few-public-methods
class AABS(ctypes.Structure):
    """Python wrapper for AABS struct in bah_data.h"""

    _fields_ = [
        ("min_r", ctypes.c_double),
        ("min_z", ctypes.c_double),
        ("max_r", ctypes.c_double),
        ("max_z", ctypes.c_double),
    ]

#pylint: disable=too-few-public-methods
class BAH_Node(ctypes.Structure): #pylint: disable=invalid-name
    """Python wrapper for BAH_Node struct in bah_data.h"""
    _fields_ = [
        ("aabs", AABS),
        ("index", BAHNodeIndex), # EITHER childA index or triangle_index depending on if triangle_count == 0
        ("triangle_count", MeshIndex)
    ]

#pylint: disable=too-few-public-methods
class BAH(ctypes.Structure):
    """Python wrapper for the BAH struct in bah_data.h."""

    _fields_ = [
        ("nodes", ctypes.POINTER(BAH_Node)),
        ("triangles_ids", ctypes.POINTER(MeshIndex)),
        ("node_count", BAHNodeIndex),
        ("triangle_count", MeshIndex),
    ]

# pylint: disable=too-few-public-methods
class Vertex2D(ctypes.Structure):
    """Python wrapper for the Vertex2D struct in bfield_data.h."""

    _fields_ = [
        ("r", ctypes.c_double),
        ("z", ctypes.c_double),
        ("psi", ctypes.c_double),
        ("br", ctypes.c_double),
        ("bz", ctypes.c_double),
        ("bphi", ctypes.c_double),
    ]

# pylint: disable=too-few-public-methods, too-many-instance-attributes
class Struct(DataStruct):
    """Python wrapper for the BfieldMesh2D struct in bfield_data.h."""

    _fields_ = [
        ("axisrz", ctypes.c_double * 2),
        ("psilimits", ctypes.c_double * 2),
        ("vertices", ctypes.POINTER(Vertex2D)),
        ("vertex_gradients", ctypes.c_void_p), # TODO: replace with actual struct type
        ("indices", ctypes.POINTER(MeshIndex)),
        ("neighbors", ctypes.POINTER(MeshIndex)),
        ("bah", BAH),
        ("vertex_count", ctypes.c_size_t),
        ("triangle_count", ctypes.c_size_t),
    ]

    def readonly_buffer(self, name: str, units: Optional[str]) -> unyt.unyt_array | np.ndarray:
        """Read-only view on an array"""
        arr = self._buffers[name].view()
        arr.flags.writeable = False
        return arr if units is None else unyt.unyt_array(arr, units)

  #int BfieldMesh2D_init(
    #BfieldMesh2D* bfield,
    #size_t vertex_count,
    #size_t triangle_count,
    #real axisrz[2],
    #real psilimits[2],
    #real r[vertex_count],
    #real z[vertex_count],
    #real psi[vertex_count],
    #real br[vertex_count],
    #real bz[vertex_count],
    #real bphi[vertex_count],
    #mesh_index_t indices[3 * triangle_count],     #0-based, CCW
    #mesh_index_t neighbors[3 * triangle_count]);

init_fun(
    "BfieldMesh2D_init",
    ctypes.POINTER(Struct),
    *(2 * [ctypes.c_size_t]),
    *(8 * [ndpointer(ctypes.c_double, flags="C_CONTIGUOUS")]),
    *(2 * [ndpointer(MeshIndex, flags="C_CONTIGUOUS")]),
    restype=ctypes.c_int32,
)

init_fun("BfieldMesh2D_free", ctypes.POINTER(Struct))

def calculate_neighbors(indices: np.ndarray) -> np.ndarray:
    """
    Returns the neighboring triangle of each triangle edge.

    neighbors[3 * t + k] is the triangle across the edge opposite vertex k of triangle t,
    or MESH_INDEX_NONE on the boundary
    """

    ntri = indices.shape[0]

    edges = np.concatenate([indices[:, [1, 2]], indices[:, [2, 0]], indices[:, [0, 1]]])

    owner = np.tile(np.arange(ntri), 3)
    local = np.repeat(np.arange(3), ntri)
    key = np.sort(edges, axis=1)

    order = np.lexsort((key[:, 1], key[:, 0]))
    key, owner, local = key[order], owner[order], local[order]
    same = np.all(key[1:] == key[:-1], axis=1)
    if np.any(same[1:] & same[:-1]):
        raise ValueError("Edge shared by more than two triangles")

    neighbors = np.full((ntri, 3), MESH_INDEX_NONE, dtype=np.uint32)
    first = np.nonzero(same)[0]
    neighbors[owner[first], local[first]] = owner[first + 1]
    neighbors[owner[first + 1], local[first + 1]] = owner[first]

    return neighbors

def validate_mesh(vertices: np.ndarray, indices: np.ndarray) -> None:
    """
    Mesh check before passing it to C
    Checks: R>0, empty mesh, index out of range, negative index
    todo: Triangle rotation, zero-area triangles
    """
    if indices.shape[0] == 0:
        raise ValueError("Mesh has no triangles")

    if max(vertices.shape[0], indices.shape[0]) >= MESH_INDEX_NONE:
        raise ValueError("Too many vertices or triangles for mesh_index_t")
    r = vertices[:, 0]

    if np.any(r <= 0):
        raise ValueError("All R coordinates must be positive")
    
    n = vertices.shape[0]
    if indices.min() < 0 or indices.max() >= n:
        raise ValueError(f"Triangle indices must be in [0, {n-1}]")

    

@Leaf.register
class BfieldMesh2D(InputVariant):
    """Axisymmetric tokamak field interpolated linearly on a triangle mesh"""

    _cdata: Optional[Struct]

    @property
    def vertices(self) -> unyt.unyt_array:
        r"""Mesh vertex coordinates :math:`(R, z)`, shape (N, 2)"""
        if self._cdata is not None:
            return self._cdata.readonly_buffer("vertices", "m")
        assert self._file is not None
        return self._file.read("vertices")

    @property
    def indices(self) -> np.ndarray:
        r"""Indices of each triangle, shape (M, 3), 0-based, counterclockwise"""
        if self._cdata is not None:
            return self._cdata.readonly_buffer("indices", None)
        assert self._file is not None
        return self._file.read("indices")
    
    @property
    def axisrz(self) -> unyt.unyt_array:
        r"""Magnetic axis :math:`(R, z)` coordinates."""
        if self._cdata is not None:
            return self._cdata.readonly_carray("axisrz", (2,), "m")
        assert self._file is not None
        return self._file.read("axisrz")

    
    @property
    def psilimits(self) -> unyt.unyt_array:
        r"""Poloidal flux values on the magnetic axis and on the separatrix."""
        if self._cdata is not None:
            return self._cdata.readonly_carray("psilimits", (2,), "Wb/rad")
        assert self._file is not None
        return self._file.read("psilimits")

    @property
    def psi(self) -> unyt.unyt_array:
        r"""Tabulated values of poloidal flux."""
        if self._cdata is not None:
            return self._cdata.readonly_buffer("psi", "Wb/rad")
        assert self._file is not None
        return self._file.read("psi")

    @property
    def bphi(self) -> unyt.unyt_array:
        r"""Tabulated values of toroidal component of the magnetic field."""
        if self._cdata is not None:
            return self._cdata.readonly_buffer("bphi", "T")
        assert self._file is not None
        return self._file.read("bphi")

    @property
    def br(self) -> unyt.unyt_array:
        r"""Tabulated values of :math:`R` component of the non-equilibrium
        magnetic field.
        """
        if self._cdata is not None:
            return self._cdata.readonly_buffer("br", "T")
        assert self._file is not None
        return self._file.read("br")

    @property
    def bz(self) -> unyt.unyt_array:
        r"""Tabulated values of :math:`z` component of the non-equilibrium
        magnetic field.
        """
        if self._cdata is not None:
            return self._cdata.readonly_buffer("bz", "T")
        assert self._file is not None
        return self._file.read("bz")

    _FIELDS = ["vertices", "indices",
                "axisrz", "psilimits",
                "psi", "bphi", "br", "bz"]
    

    # pylint: disable=too-many-arguments
    def _stage(
            self, vertices: unyt.unyt_array,
            indices: np.ndarray,
            axisrz: unyt.unyt_array,
            psilimits: unyt.unyt_array,
            psi: unyt.unyt_array,
            bphi: unyt.unyt_array,
            br: unyt.unyt_array,
            bz: unyt.unyt_array,
            ) -> None:

        
        def prep(data):
            return np.array(getattr(data, "v", data), dtype=np.float64, order="C", copy=True)

        vertices_v = prep(vertices)
        indice = np.array(indices, dtype=np.uint32, order="C", copy=True)

        
        buffers = {
            "vertices": vertices_v,
            "indices": indice,
            "r": np.ascontiguousarray(vertices_v[:, 0]),
            "z": np.ascontiguousarray(vertices_v[:, 1]),
            "axisrz": prep(axisrz),
            "psilimits": prep(psilimits),
            "psi": prep(psi),
            "bphi": prep(bphi),
            "br": prep(br),
            "bz": prep(bz),
            "neighbors": calculate_neighbors(indice)
            }
        
        for buffer in buffers.values():
            buffer.flags.writeable = False

        self._cdata = Struct()
        self._cdata._buffers = buffers

        
        if LIBASCOT.BfieldMesh2D_init(
            ctypes.byref(self._cdata), vertices_v.shape[0], indice.shape[0],
            buffers["axisrz"], buffers["psilimits"],
            buffers["r"], buffers["z"],
            buffers["psi"], buffers["br"],
            buffers["bz"], buffers["bphi"],
            buffers["indices"].ravel(), buffers["neighbors"].ravel()

            ):
            self._cdata = None
            raise AscotMeltdownError("Could not initialize struct.")



    def _save_data(self) -> None:
        assert self._file is not None
        for field in self._FIELDS:
            self._file.write(field, getattr(self, field))

    def export(self) -> dict[str, unyt.unyt_array | np.ndarray | int]:
        return {field: getattr(self, field).copy() for field in self._FIELDS}

    def stage(self) -> None:
        super().stage()
        self._stage(**{field: getattr(self, field) for field in self._FIELDS})

    def unstage(self) -> None:
        super().unstage()
        assert self._cdata is not None
        LIBASCOT.BfieldMesh2D_free(ctypes.byref(self._cdata))
        self._cdata = None


# pylint: disable=too-few-public-methods
class CreateMixin(TreeMixin):
    """Provides the factory method"""

    # pylint: disable=protected-access, too-many-arguments, too-many-locals
    def create_bfieldmesh2d( 
            self,
            vertices: utils.ArrayLike,
            indices: utils.ArrayLike,
            psi: utils.ArrayLike,
            bphi: utils.ArrayLike,
            axisrz: utils.ArrayLike,
            psilimits: utils.ArrayLike,
            br: Optional[utils.ArrayLike] = None,
            bz: Optional[utils.ArrayLike] = None,
            note: Optional[str]=None,
            activate: bool=False,
            preview: bool=False,
            save: Optional[bool]=None,
        ) -> BfieldMesh2D:

        r"""
        Create axisymmetric tokamak field on an unstructured triangle mesh.

        The mesh may be adaptive. See "gmsh" for mesh generation
        
        Parameters
        ----------

        vertices : array_like (N, 2)
            Mesh vertex coordinates :math:`(R, z)`.

        indices : array_like (M, 3)
            Indices of each triangle, 0-based, counter-clockwise

        psi : array_like (N,)
            Tabulated values of poloidal flux.

        bphi : array_like (N,)
            Tabulated values of toroidal component of the magnetic field
            including any perturbations.

        axisrz : array_like (2,)
            Magnetic axis :math:`(R, z)` coordinates

        psilimits : array_like (2,)
            Poloidal flux values on the magnetic axis and on the separatrix

        br : array_like (N,), *optional*
            Tabulated values of :math:`R` component of the non-equilibrium
            magnetic field.

            This should not include the axisymmetric contribution from the
            equilibrium.

        bz : array_like (N,), *optional*
            Tabulated values of :math:`z` component of the non-equilibrium
            magnetic field.

            This should not include the axisymmetric contribution from the
            equilibrium.
        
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
        data : :class:`.BfieldMesh2D`

        """


        nvertice, nindice = np.shape(vertices)[0], np.shape(indices)[0]

        with utils.validate_variables() as v:
            vertices = v.validate("vertices", vertices, (nvertice, 2), "m")
            indices = v.validate("indices", indices, (nindice, 3), dtype="i4")
            psi = v.validate("psi", psi, (nvertice,), "Wb/rad")
            bphi = v.validate("bphi", bphi, (nvertice,), "T")
            br = v.validate(
                "br", br, (nvertice,), "T", default=np.full((nvertice,), 0.0)
                )
            bz = v.validate(
                "bz", bz, (nvertice,), "T", default=np.full((nvertice,), 0.0)
                )

        with utils.validate_variables() as v:
            axisrz = v.validate("axisrz", axisrz, (2,), "m")
            psilimits = v.validate("psilimits", psilimits, (2,), "Wb/rad")

        validate_mesh(vertices.to("m").v, np.asarray(indices))
        
        leaf = BfieldMesh2D(note=note)

        leaf._stage(
            vertices=vertices, indices=indices, axisrz=axisrz,
            psilimits=psilimits, psi=psi, bphi=bphi, br=br, bz=bz,
            )
        if preview:
            return leaf
        self._treemanager.enter_leaf(
            leaf, activate=activate, save=save, category="bfield"
            )
        return leaf
