from collections.abc import Mapping, Sequence
from ctypes import (c_int, c_int32, c_char_p, c_double, POINTER, c_void_p,
                    create_string_buffer, c_size_t)
from math import sqrt
from pathlib import Path
import sys
from weakref import WeakValueDictionary

import numpy as np
from numpy.ctypeslib import as_array

from ..exceptions import AllocationError, InvalidIDError
from . import _dll
from .core import _FortranObjectWithID, quiet_dll
from .error import _error_handler
from .plot import _Position
from ..bounding_box import BoundingBox
from ..mesh import (
    CylindricalMesh as PythonCylindricalMesh,
    MeshMaterialVolumes,
    RectilinearMesh as PythonRectilinearMesh,
    RegularMesh as PythonRegularMesh,
    SphericalMesh as PythonSphericalMesh,
    UnitSpherePointset as PythonUnitSpherePointset,
    UnitSphereTriangularMesh as PythonUnitSphereTriangularMesh,
    UnstructuredMesh as PythonUnstructuredMesh,
)

__all__ = [
    'Mesh', 'RegularMesh', 'RectilinearMesh', 'CylindricalMesh',
    'SphericalMesh', 'UnstructuredMesh', 'UnitSpherePointset', 
    'UnitSphereTriangularMesh', 'meshes', 'MeshMaterialVolumes'
]


arr_2d_int32 = np.ctypeslib.ndpointer(dtype=np.int32, ndim=2, flags='CONTIGUOUS')
arr_2d_double = np.ctypeslib.ndpointer(dtype=np.double, ndim=2, flags='CONTIGUOUS')

# Mesh functions
_dll.openmc_extend_meshes.argtypes = [c_int32, c_char_p, POINTER(c_int32),
                                      POINTER(c_int32)]
_dll.openmc_extend_meshes.restype = c_int
_dll.openmc_extend_meshes.errcheck = _error_handler
_dll.openmc_mesh_get_id.argtypes = [c_int32, POINTER(c_int32)]
_dll.openmc_mesh_get_id.restype = c_int
_dll.openmc_mesh_get_id.errcheck = _error_handler
_dll.openmc_mesh_set_id.argtypes = [c_int32, c_int32]
_dll.openmc_mesh_set_id.restype = c_int
_dll.openmc_mesh_set_id.errcheck = _error_handler
_dll.openmc_mesh_get_name.argtypes = [c_int32, POINTER(c_char_p)]
_dll.openmc_mesh_get_name.restype = c_int
_dll.openmc_mesh_get_name.errcheck = _error_handler
_dll.openmc_mesh_set_name.argtypes = [c_int32, c_char_p]
_dll.openmc_mesh_set_name.restype = c_int
_dll.openmc_mesh_set_name.errcheck = _error_handler
_dll.openmc_mesh_get_n_elements.argtypes = [c_int32, POINTER(c_size_t)]
_dll.openmc_mesh_get_n_elements.restype = c_int
_dll.openmc_mesh_get_n_elements.errcheck = _error_handler
_dll.openmc_mesh_get_volumes.argtypes = [c_int32, POINTER(c_double)]
_dll.openmc_mesh_get_volumes.restype = c_int
_dll.openmc_mesh_get_volumes.errcheck = _error_handler
_dll.openmc_mesh_bounding_box.argtypes = [
    c_int32, POINTER(c_double), POINTER(c_double)]
_dll.openmc_mesh_bounding_box.restype = c_int
_dll.openmc_mesh_bounding_box.errcheck = _error_handler
_dll.openmc_mesh_material_volumes.argtypes = [
    c_int32, c_int, c_int, c_int, c_int, arr_2d_int32, arr_2d_double,
    c_void_p]
_dll.openmc_mesh_material_volumes.restype = c_int
_dll.openmc_mesh_material_volumes.errcheck = _error_handler
_dll.openmc_mesh_get_plot_bins.argtypes = [
    c_int32, _Position, _Position, c_int, POINTER(c_int), POINTER(c_int32)
]
_dll.openmc_mesh_get_plot_bins.restype = c_int
_dll.openmc_mesh_get_plot_bins.errcheck = _error_handler
_dll.openmc_get_mesh_index.argtypes = [c_int32, POINTER(c_int32)]
_dll.openmc_get_mesh_index.restype = c_int
_dll.openmc_get_mesh_index.errcheck = _error_handler
_dll.n_meshes.argtypes = []
_dll.n_meshes.restype = c_int
_dll.openmc_rectilinear_mesh_get_grid.argtypes = [c_int32,
    POINTER(POINTER(c_double)), POINTER(c_int), POINTER(POINTER(c_double)),
    POINTER(c_int), POINTER(POINTER(c_double)), POINTER(c_int)]
_dll.openmc_rectilinear_mesh_get_grid.restype = c_int
_dll.openmc_rectilinear_mesh_get_grid.errcheck = _error_handler
_dll.openmc_rectilinear_mesh_set_grid.argtypes = [c_int32, POINTER(c_double),
    c_int, POINTER(c_double), c_int, POINTER(c_double), c_int]
_dll.openmc_rectilinear_mesh_set_grid.restype = c_int
_dll.openmc_rectilinear_mesh_set_grid.errcheck = _error_handler
_dll.openmc_regular_mesh_get_dimension.argtypes = [c_int32,
    POINTER(POINTER(c_int)), POINTER(c_int)]
_dll.openmc_regular_mesh_get_dimension.restype = c_int
_dll.openmc_regular_mesh_get_dimension.errcheck = _error_handler
_dll.openmc_regular_mesh_get_params.argtypes = [
    c_int32, POINTER(POINTER(c_double)), POINTER(POINTER(c_double)),
    POINTER(POINTER(c_double)), POINTER(c_int)]
_dll.openmc_regular_mesh_get_params.restype = c_int
_dll.openmc_regular_mesh_get_params.errcheck = _error_handler
_dll.openmc_regular_mesh_set_dimension.argtypes = [c_int32, c_int,
                                                   POINTER(c_int)]
_dll.openmc_regular_mesh_set_dimension.restype = c_int
_dll.openmc_regular_mesh_set_dimension.errcheck = _error_handler
_dll.openmc_regular_mesh_set_params.argtypes = [
    c_int32, c_int, POINTER(c_double), POINTER(c_double), POINTER(c_double)]
_dll.openmc_regular_mesh_set_params.restype = c_int
_dll.openmc_regular_mesh_set_params.errcheck = _error_handler

_dll.openmc_cylindrical_mesh_get_grid.argtypes = [c_int32,
    POINTER(POINTER(c_double)), POINTER(c_int), POINTER(POINTER(c_double)),
    POINTER(c_int), POINTER(POINTER(c_double)), POINTER(c_int)]
_dll.openmc_cylindrical_mesh_get_grid.restype = c_int
_dll.openmc_cylindrical_mesh_get_grid.errcheck = _error_handler
_dll.openmc_cylindrical_mesh_set_grid.argtypes = [c_int32, POINTER(c_double),
    c_int, POINTER(c_double), c_int, POINTER(c_double), c_int]
_dll.openmc_cylindrical_mesh_set_grid.restype = c_int
_dll.openmc_cylindrical_mesh_set_grid.errcheck = _error_handler
_dll.openmc_cylindrical_mesh_get_origin.argtypes = [c_int32, POINTER(c_double)]
_dll.openmc_cylindrical_mesh_get_origin.restype = c_int
_dll.openmc_cylindrical_mesh_get_origin.errcheck = _error_handler
_dll.openmc_cylindrical_mesh_set_origin.argtypes = [c_int32, POINTER(c_double)]
_dll.openmc_cylindrical_mesh_set_origin.restype = c_int
_dll.openmc_cylindrical_mesh_set_origin.errcheck = _error_handler

_dll.openmc_spherical_mesh_get_grid.argtypes = [c_int32,
    POINTER(POINTER(c_double)), POINTER(c_int), POINTER(POINTER(c_double)),
    POINTER(c_int), POINTER(POINTER(c_double)), POINTER(c_int)]
_dll.openmc_spherical_mesh_get_grid.restype = c_int
_dll.openmc_spherical_mesh_get_grid.errcheck = _error_handler
_dll.openmc_spherical_mesh_set_grid.argtypes = [c_int32, POINTER(c_double),
    c_int, POINTER(c_double), c_int, POINTER(c_double), c_int]
_dll.openmc_spherical_mesh_set_grid.restype = c_int
_dll.openmc_spherical_mesh_set_grid.errcheck = _error_handler
_dll.openmc_spherical_mesh_get_origin.argtypes = [c_int32, POINTER(c_double)]
_dll.openmc_spherical_mesh_get_origin.restype = c_int
_dll.openmc_spherical_mesh_get_origin.errcheck = _error_handler
_dll.openmc_spherical_mesh_set_origin.argtypes = [c_int32, POINTER(c_double)]
_dll.openmc_spherical_mesh_set_origin.restype = c_int
_dll.openmc_spherical_mesh_set_origin.errcheck = _error_handler

_dll.openmc_add_unstructured_mesh.argtypes = [
    c_char_p, c_char_p, c_double, c_char_p, c_int32, POINTER(c_int32)]
_dll.openmc_add_unstructured_mesh.restype = c_int
_dll.openmc_add_unstructured_mesh.errcheck = _error_handler


class Mesh(_FortranObjectWithID):
    """Base class to represent mesh objects

    """
    __instances = WeakValueDictionary()
    _python_type = None

    def __new__(cls, uid=None, new=True, index=None):
        mapping = meshes
        if index is None:
            if new:
                # Determine ID to assign
                if uid is None:
                    uid = max(mapping, default=0) + 1
                else:
                    if uid in mapping:
                        raise AllocationError('A mesh with ID={} has already '
                                              'been allocated.'.format(uid))

                # Set the mesh type -- note that mesh type attribute only
                # exists on subclasses!
                index = c_int32()
                _dll.openmc_extend_meshes(1, cls.mesh_type.encode(), index,
                                          None)
                index = index.value
            else:
                index = mapping[uid]._index

        if index not in cls.__instances:
            instance = super().__new__(cls)
            instance._index = index
            if uid is not None:
                instance.id = uid
            cls.__instances[index] = instance

        return cls.__instances[index]

    @classmethod
    def from_python(cls, mesh, base_dir=None):
        """Create a shared-library mesh from a Python API mesh.

        The OpenMC shared library must be initialized before calling this
        method. The returned object is tied to the active library session and
        becomes invalid when that session is finalized.

        Parameters
        ----------
        mesh : openmc.MeshBase
            Python API mesh to convert.
        base_dir : path-like, optional
            Directory used to resolve relative filenames for unstructured
            meshes. If omitted, the current working directory is used.

        Returns
        -------
        openmc.lib.Mesh
            Corresponding mesh in the active library session.

        """
        import openmc.lib

        if not openmc.lib.is_initialized:
            raise RuntimeError(
                'The OpenMC shared library must be initialized before '
                'creating a library mesh.')

        if cls is Mesh:
            for mesh_cls in _MESH_TYPE_MAP.values():
                if isinstance(mesh, mesh_cls._python_type):
                    cls = mesh_cls
                    break
            else:
                raise TypeError(f'Unsupported mesh type: {type(mesh)}')
        elif not isinstance(mesh, cls._python_type):
            raise TypeError(
                f'{cls.__name__}.from_python cannot convert {type(mesh)}')

        base_dir = Path.cwd() if base_dir is None else Path(base_dir)
        lib_mesh = cls._from_python(mesh, base_dir)
        lib_mesh.name = mesh.name
        return lib_mesh

    @classmethod
    def _from_python(cls, mesh, base_dir):
        raise NotImplementedError

    @property
    def id(self):
        mesh_id = c_int32()
        _dll.openmc_mesh_get_id(self._index, mesh_id)
        return mesh_id.value

    @id.setter
    def id(self, mesh_id):
        _dll.openmc_mesh_set_id(self._index, mesh_id)

    @property
    def name(self):
        name = c_char_p()
        _dll.openmc_mesh_get_name(self._index, name)
        return name.value.decode()

    @name.setter
    def name(self, name):
        _dll.openmc_mesh_set_name(self._index, name.encode())

    @property
    def n_elements(self) -> int:
        n = c_size_t()
        _dll.openmc_mesh_get_n_elements(self._index, n)
        return n.value

    @property
    def volumes(self) -> np.ndarray:
        volumes = np.empty((self.n_elements,))
        _dll.openmc_mesh_get_volumes(
            self._index, volumes.ctypes.data_as(POINTER(c_double)))
        return volumes

    @property
    def bounding_box(self) -> BoundingBox:
        inf = sys.float_info.max
        ll = np.zeros(3)
        ur = np.zeros(3)
        _dll.openmc_mesh_bounding_box(
            self._index,
            ll.ctypes.data_as(POINTER(c_double)),
            ur.ctypes.data_as(POINTER(c_double))
        )
        ll[ll == inf] = np.inf
        ur[ur == inf] = np.inf
        ll[ll == -inf] = -np.inf
        ur[ur == -inf] = -np.inf
        return BoundingBox(ll, ur)

    def material_volumes(
            self,
            n_samples: int | tuple[int, int, int] = 10_000,
            max_materials: int = 4,
            output: bool = True,
            bounding_boxes: bool = False,
    ) -> MeshMaterialVolumes:
        """Determine volume of materials in each mesh element.

        This method works by raytracing repeatedly through the mesh to count the
        estimated volume of each material in all mesh elements. Three sets of
        rays are used: one set parallel to the x-axis, one parallel to the
        y-axis, and one parallel to the z-axis. Regions of the mesh that are
        outside the model geometry are treated as void, equivalent to a cell
        with no material. Universe fills within the model must still define all
        enclosed space.

        .. versionadded:: 0.15.0

        .. versionchanged:: 0.15.1
            Material volumes are now determined by raytracing rather than by
            point sampling.

        Parameters
        ----------
        n_samples : int or 3-tuple of int
            Total number of rays to sample. The number of rays in each direction
            is determined by the aspect ratio of the mesh bounding box. When
            specified as a 3-tuple, it is interpreted as the number of rays in
            the x, y, and z dimensions.
        max_materials : int, optional
            Estimated maximum number of materials in any given mesh element.
        output : bool, optional
            Whether or not to show output.
        bounding_boxes : bool, optional
            Whether or not to compute an axis-aligned bounding box for each
            (mesh element, material) combination. When enabled, the bounding
            box encloses the ray-estimator prisms used for the volume
            estimation.

        Returns
        -------
        MeshMaterialVolumes
            Dictionary-like object that maps material IDs to an array of volumes
            equal in size to the number of mesh elements.

        """
        if isinstance(n_samples, int):
            # Determine number of rays in each direction based on aspect ratios
            # and using the relation (nx*ny + ny*nz + nx*nz) = n_samples
            width_x, width_y, width_z = self.bounding_box.width
            ax = width_x / width_z
            ay = width_y / width_z
            f = sqrt(n_samples/(ax*ay + ax + ay))
            nx = round(f * ax)
            ny = round(f * ay)
            nz = round(f)
        else:
            nx, ny, nz = n_samples

        # Value indicating an empty slot in the hash table (matches C++)
        EMPTY_SLOT = -2

        # Preallocate arrays for material indices and volumes
        n = self.n_elements
        slot_factor = 2
        table_size = slot_factor*max_materials
        materials = np.full((n, table_size), EMPTY_SLOT, dtype=np.int32)
        volumes = np.zeros((n, table_size), dtype=np.float64)
        bboxes = None
        if bounding_boxes:
            bboxes = np.empty((n, table_size, 6), dtype=np.float64)
            bboxes[..., 0:3] = np.inf
            bboxes[..., 3:6] = -np.inf

        # Run material volume calculation
        while True:
            try:
                bboxes_ptr = None
                if bboxes is not None:
                    bboxes_ptr = bboxes.ctypes.data_as(POINTER(c_double))
                with quiet_dll(output):
                    _dll.openmc_mesh_material_volumes(
                        self._index, nx, ny, nz, table_size, materials,
                        volumes, bboxes_ptr)
            except AllocationError:
                # Increase size of result array and try again
                table_size *= 2
                materials = np.full((n, table_size), EMPTY_SLOT, dtype=np.int32)
                volumes = np.zeros((n, table_size), dtype=np.float64)
                if bounding_boxes:
                    bboxes = np.empty((n, table_size, 6), dtype=np.float64)
                    bboxes[..., 0:3] = np.inf
                    bboxes[..., 3:6] = -np.inf
            else:
                # If no error, break out of loop
                break

        return MeshMaterialVolumes(materials, volumes, bboxes)

    def get_plot_bins(
            self,
            origin: Sequence[float],
            width: Sequence[float],
            basis: str,
            pixels: Sequence[int]
    ) -> np.ndarray:
        """Get mesh bin indices for a rasterized plot.

        .. versionadded:: 0.15.0

        Parameters
        ----------
        origin : iterable of float
            Origin of the plotting view. Should have length 3.
        width : iterable of float
            Width of the plotting view. Should have length 2.
        basis : {'xy', 'xz', 'yz'}
            Plotting basis.
        pixels : iterable of int
            Number of pixels in each direction. Should have length 2.

        Returns
        -------
        2D numpy array with mesh bin indices corresponding to each pixel within
        the plotting view.

        """
        origin = _Position(*origin)
        width = _Position(*width)
        basis = {'xy': 1, 'xz': 2, 'yz': 3}[basis]
        pixel_array = (c_int*2)(*pixels)
        img_data = np.zeros((pixels[1], pixels[0]), dtype=np.dtype('int32'))

        _dll.openmc_mesh_get_plot_bins(
            self._index, origin, width, basis, pixel_array,
            img_data.ctypes.data_as(POINTER(c_int32))
        )
        return img_data


class RegularMesh(Mesh):
    """RegularMesh stored internally.

    This class exposes a mesh that is stored internally in the OpenMC
    library. To obtain a view of a mesh with a given ID, use the
    :data:`openmc.lib.meshes` mapping.

    Parameters
    ----------
    index : int
         Index in the `meshes` array.

    Attributes
    ----------
    id : int
        ID of the mesh
    dimension : iterable of int
        The number of mesh cells in each direction.
    lower_left : numpy.ndarray
        The lower-left corner of the structured mesh. If only two coordinate are
        given, it is assumed that the mesh is an x-y mesh.
    upper_right : numpy.ndarray
        The upper-right corner of the structured mesh. If only two coordinate
        are given, it is assumed that the mesh is an x-y mesh.
    width : numpy.ndarray
        The width of mesh cells in each direction.
    n_elements : int
        Total number of mesh elements.
    volumes : numpy.ndarray
        Volume of each mesh element in [cm^3]
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh

    """
    mesh_type = 'regular'
    _python_type = PythonRegularMesh

    def __init__(self, uid=None, new=True, index=None):
        super().__init__(uid, new, index)

    @classmethod
    def _from_python(cls, mesh, base_dir):
        lib_mesh = cls(uid=mesh.id)
        lib_mesh.dimension = mesh.dimension
        lib_mesh.set_parameters(
            lower_left=mesh.lower_left, upper_right=mesh.upper_right)
        return lib_mesh

    @property
    def dimension(self):
        dims = POINTER(c_int)()
        n = c_int()
        _dll.openmc_regular_mesh_get_dimension(self._index, dims, n)
        return tuple(as_array(dims, (n.value,)))

    @dimension.setter
    def dimension(self, dimension):
        n = len(dimension)
        dimension = (c_int*n)(*dimension)
        _dll.openmc_regular_mesh_set_dimension(self._index, n, dimension)


    @property
    def lower_left(self):
        return self._get_parameters()[0]

    @property
    def upper_right(self):
        return self._get_parameters()[1]

    @property
    def width(self):
        return self._get_parameters()[2]

    def _get_parameters(self):
        ll = POINTER(c_double)()
        ur = POINTER(c_double)()
        w = POINTER(c_double)()
        n = c_int()
        _dll.openmc_regular_mesh_get_params(self._index, ll, ur, w, n)
        return (
            as_array(ll, (n.value,)),
            as_array(ur, (n.value,)),
            as_array(w, (n.value,))
        )

    def set_parameters(self, lower_left=None, upper_right=None, width=None):
        if lower_left is not None:
            n = len(lower_left)
            lower_left = (c_double*n)(*lower_left)
        if upper_right is not None:
            n = len(upper_right)
            upper_right = (c_double*n)(*upper_right)
        if width is not None:
            n = len(width)
            width = (c_double*n)(*width)
        _dll.openmc_regular_mesh_set_params(self._index, n, lower_left, upper_right, width)


class RectilinearMesh(Mesh):
    """RectilinearMesh stored internally.

    This class exposes a mesh that is stored internally in the OpenMC
    library. To obtain a view of a mesh with a given ID, use the
    :data:`openmc.lib.meshes` mapping.

    Parameters
    ----------
    index : int
         Index in the `meshes` array.

    Attributes
    ----------
    id : int
        ID of the mesh
    dimension : iterable of int
        The number of mesh cells in each direction.
    lower_left : numpy.ndarray
        The lower-left corner of the structured mesh.
    upper_right : numpy.ndarray
        The upper-right corner of the structured mesh.
    width : numpy.ndarray
        The width of mesh cells in each direction.
    n_elements : int
        Total number of mesh elements.
    volumes : numpy.ndarray
        Volume of each mesh element in [cm^3]
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh

    """
    mesh_type = 'rectilinear'
    _python_type = PythonRectilinearMesh

    def __init__(self, uid=None, new=True, index=None):
        super().__init__(uid, new, index)

    @classmethod
    def _from_python(cls, mesh, base_dir):
        lib_mesh = cls(uid=mesh.id)
        lib_mesh.set_grid(mesh.x_grid, mesh.y_grid, mesh.z_grid)
        return lib_mesh

    @property
    def lower_left(self):
        return self._get_parameters()[0]

    @property
    def upper_right(self):
        return self._get_parameters()[1]

    @property
    def dimension(self):
        return self._get_parameters()[2]

    @property
    def width(self):
        return self._get_parameters()[3]

    def _get_parameters(self):
        gx = POINTER(c_double)()
        nx = c_int()
        gy = POINTER(c_double)()
        ny = c_int()
        gz = POINTER(c_double)()
        nz = c_int()
        # Call C API to get grid parameters
        _dll.openmc_rectilinear_mesh_get_grid(self._index, gx, nx, gy, ny, gz,
                                              nz)

        # Convert grid parameters to Numpy arrays
        grid_x = as_array(gx, (nx.value,))
        grid_y = as_array(gy, (ny.value,))
        grid_z = as_array(gz, (nz.value,))

        # Calculate lower_left, upper_right, width, and dimension from grid
        lower_left = np.array((grid_x[0], grid_y[0], grid_z[0]))
        upper_right = np.array((grid_x[-1], grid_y[-1], grid_z[-1]))
        dimension = np.array((nx.value - 1, ny.value - 1, nz.value - 1))
        width = np.zeros(list(dimension) + [3])

        for i, diff_x in enumerate(np.diff(grid_x)):
            for j, diff_y in enumerate(np.diff(grid_y)):
                for k, diff_z in enumerate(np.diff(grid_z)):
                    width[i, j, k, :] = diff_x, diff_y, diff_z

        return (lower_left, upper_right, dimension, width)

    def set_grid(self, x_grid, y_grid, z_grid):
        """Set grid values

        Parameters
        ----------
        x_grid : iterable of float
            Mesh boundary points along the x-axis
        y_grid : iterable of float
            Mesh boundary points along the y-axis
        z_grid : iterable of float
            Mesh boundary points along the z-axis

        """
        nx = len(x_grid)
        x_grid = (c_double*nx)(*x_grid)
        ny = len(y_grid)
        y_grid = (c_double*ny)(*y_grid)
        nz = len(z_grid)
        z_grid = (c_double*nz)(*z_grid)
        _dll.openmc_rectilinear_mesh_set_grid(self._index, x_grid, nx, y_grid,
                                              ny, z_grid, nz)


class CylindricalMesh(Mesh):
    """CylindricalMesh stored internally.

    This class exposes a mesh that is stored internally in the OpenMC
    library. To obtain a view of a mesh with a given ID, use the
    :data:`openmc.lib.meshes` mapping.

    Parameters
    ----------
    index : int
         Index in the `meshes` array.

    Attributes
    ----------
    id : int
        ID of the mesh
    dimension : iterable of int
        The number of mesh cells in each direction.
    lower_left : numpy.ndarray
        The lower-left corner of the structured mesh.
    upper_right : numpy.ndarray
        The upper-right corner of the structured mesh.
    width : numpy.ndarray
        The width of mesh cells in each direction.
    n_elements : int
        Total number of mesh elements.
    volumes : numpy.ndarray
        Volume of each mesh element in [cm^3]
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh

    """
    mesh_type = 'cylindrical'
    _python_type = PythonCylindricalMesh

    def __init__(self, uid=None, new=True, index=None):
        super().__init__(uid, new, index)

    @classmethod
    def _from_python(cls, mesh, base_dir):
        lib_mesh = cls(uid=mesh.id)
        lib_mesh.set_grid(mesh.r_grid, mesh.phi_grid, mesh.z_grid)
        lib_mesh.origin = mesh.origin
        return lib_mesh

    @property
    def lower_left(self):
        return self._get_parameters()[0]

    @property
    def upper_right(self):
        return self._get_parameters()[1]

    @property
    def dimension(self):
        return self._get_parameters()[2]

    @property
    def width(self):
        return self._get_parameters()[3]

    def _get_parameters(self):
        gx = POINTER(c_double)()
        nx = c_int()
        gy = POINTER(c_double)()
        ny = c_int()
        gz = POINTER(c_double)()
        nz = c_int()
        # Call C API to get grid parameters
        _dll.openmc_cylindrical_mesh_get_grid(self._index, gx, nx, gy, ny, gz,
                                              nz)

        # Convert grid parameters to Numpy arrays
        grid_x = as_array(gx, (nx.value,))
        grid_y = as_array(gy, (ny.value,))
        grid_z = as_array(gz, (nz.value,))

        # Calculate lower_left, upper_right, width, and dimension from grid
        lower_left = np.array((grid_x[0], grid_y[0], grid_z[0]))
        upper_right = np.array((grid_x[-1], grid_y[-1], grid_z[-1]))
        dimension = np.array((nx.value - 1, ny.value - 1, nz.value - 1))
        width = np.zeros(list(dimension) + [3])

        for i, diff_x in enumerate(np.diff(grid_x)):
            for j, diff_y in enumerate(np.diff(grid_y)):
                for k, diff_z in enumerate(np.diff(grid_z)):
                    width[i, j, k, :] = diff_x, diff_y, diff_z

        return (lower_left, upper_right, dimension, width)

    def set_grid(self, r_grid, phi_grid, z_grid):
        """Set grid values

        Parameters
        ----------
        r_grid : iterable of float
            Mesh boundary points along the r-axis
        phi_grid : Iterable of float
            Mesh boundary points along the phi-axis
        z_grid : Iterable of float
            Mesh boundary points along the z-axis

        """
        nr = len(r_grid)
        r_grid = (c_double*nr)(*r_grid)
        nphi = len(phi_grid)
        phi_grid = (c_double*nphi)(*phi_grid)
        nz = len(z_grid)
        z_grid = (c_double*nz)(*z_grid)
        _dll.openmc_cylindrical_mesh_set_grid(self._index, r_grid, nr, phi_grid,
                                              nphi, z_grid, nz)

    @property
    def origin(self):
        origin = np.empty(3)
        _dll.openmc_cylindrical_mesh_get_origin(
            self._index, origin.ctypes.data_as(POINTER(c_double)))
        return origin

    @origin.setter
    def origin(self, origin):
        origin = np.ascontiguousarray(origin, dtype=np.float64)
        if origin.shape != (3,):
            raise ValueError('Mesh origin must have three coordinates')
        _dll.openmc_cylindrical_mesh_set_origin(
            self._index, origin.ctypes.data_as(POINTER(c_double)))


class SphericalMesh(Mesh):
    """SphericalMesh stored internally.

    This class exposes a mesh that is stored internally in the OpenMC
    library. To obtain a view of a mesh with a given ID, use the
    :data:`openmc.lib.meshes` mapping.

    Parameters
    ----------
    index : int
         Index in the `meshes` array.

    Attributes
    ----------
    id : int
        ID of the mesh
    dimension : iterable of int
        The number of mesh cells in each direction.
    lower_left : numpy.ndarray
        The lower-left corner of the structured mesh.
    upper_right : numpy.ndarray
        The upper-right corner of the structured mesh.
    width : numpy.ndarray
        The width of mesh cells in each direction.
    n_elements : int
        Total number of mesh elements.
    volumes : numpy.ndarray
        Volume of each mesh element in [cm^3]
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh

    """
    mesh_type = 'spherical'
    _python_type = PythonSphericalMesh

    def __init__(self, uid=None, new=True, index=None):
        super().__init__(uid, new, index)

    @classmethod
    def _from_python(cls, mesh, base_dir):
        lib_mesh = cls(uid=mesh.id)
        lib_mesh.set_grid(mesh.r_grid, mesh.theta_grid, mesh.phi_grid)
        lib_mesh.origin = mesh.origin
        return lib_mesh

    @property
    def lower_left(self):
        return self._get_parameters()[0]

    @property
    def upper_right(self):
        return self._get_parameters()[1]

    @property
    def dimension(self):
        return self._get_parameters()[2]

    @property
    def width(self):
        return self._get_parameters()[3]

    def _get_parameters(self):
        gx = POINTER(c_double)()
        nx = c_int()
        gy = POINTER(c_double)()
        ny = c_int()
        gz = POINTER(c_double)()
        nz = c_int()
        # Call C API to get grid parameters
        _dll.openmc_spherical_mesh_get_grid(self._index, gx, nx, gy, ny, gz,
                                              nz)

        # Convert grid parameters to Numpy arrays
        grid_x = as_array(gx, (nx.value,))
        grid_y = as_array(gy, (ny.value,))
        grid_z = as_array(gz, (nz.value,))

        # Calculate lower_left, upper_right, width, and dimension from grid
        lower_left = np.array((grid_x[0], grid_y[0], grid_z[0]))
        upper_right = np.array((grid_x[-1], grid_y[-1], grid_z[-1]))
        dimension = np.array((nx.value - 1, ny.value - 1, nz.value - 1))
        width = np.zeros(list(dimension) + [3])

        for i, diff_x in enumerate(np.diff(grid_x)):
            for j, diff_y in enumerate(np.diff(grid_y)):
                for k, diff_z in enumerate(np.diff(grid_z)):
                    width[i, j, k, :] = diff_x, diff_y, diff_z

        return (lower_left, upper_right, dimension, width)

    def set_grid(self, r_grid, theta_grid, phi_grid):
        """Set grid values

        Parameters
        ----------
        r_grid : iterable of float
            Mesh boundary points along the r-axis
        theta_grid : Iterable of float
            Mesh boundary points along the theta-axis
        phi_grid : Iterable of float
            Mesh boundary points along the phi-axis

        """
        nr = len(r_grid)
        r_grid = (c_double*nr)(*r_grid)
        ntheta = len(theta_grid)
        theta_grid = (c_double*ntheta)(*theta_grid)
        nphi = len(phi_grid)
        phi_grid = (c_double*nphi)(*phi_grid)
        _dll.openmc_spherical_mesh_set_grid(self._index, r_grid, nr, theta_grid,
                                              ntheta, phi_grid, nphi)

    @property
    def origin(self):
        origin = np.empty(3)
        _dll.openmc_spherical_mesh_get_origin(
            self._index, origin.ctypes.data_as(POINTER(c_double)))
        return origin

    @origin.setter
    def origin(self, origin):
        origin = np.ascontiguousarray(origin, dtype=np.float64)
        if origin.shape != (3,):
            raise ValueError('Mesh origin must have three coordinates')
        _dll.openmc_spherical_mesh_set_origin(
            self._index, origin.ctypes.data_as(POINTER(c_double)))


class UnstructuredMesh(Mesh):
    _python_type = PythonUnstructuredMesh

    @classmethod
    def _from_python(cls, mesh, base_dir):
        filename = Path(mesh.filename)
        if not filename.is_absolute():
            filename = base_dir / filename
        return cls.from_file(
            filename.resolve(), mesh.library, uid=mesh.id,
            length_multiplier=mesh.length_multiplier, options=mesh.options)

    @classmethod
    def from_file(cls, filename, library, uid=None, length_multiplier=1.0,
                  options=None):
        """Create an unstructured mesh from a file.

        Parameters
        ----------
        filename : path-like
            Path to the unstructured mesh file.
        library : {'libmesh', 'moab'}
            Library used to load the mesh.
        uid : int, optional
            Unique ID for the mesh. If omitted, an ID is assigned.
        length_multiplier : float, optional
            Multiplicative factor applied to mesh coordinates.
        options : str, optional
            Options used to construct spatial search data structures.

        Returns
        -------
        openmc.lib.UnstructuredMesh
            The newly allocated mesh.

        """
        index = c_int32()
        mesh_id = -1 if uid is None else uid
        options = None if options is None else options.encode()
        _dll.openmc_add_unstructured_mesh(
            str(filename).encode(), library.encode(), length_multiplier,
            options, mesh_id, index)
        return cls(index=index.value)

class UnitSpherePointset(Mesh):
    """Angular mesh of points on the unit sphere, stored internally.

    An angular pointset can only be accessed from the shared library if it was
    defined in the model's input, e.g. through :data:`openmc.lib.meshes`. The
    shared library cannot yet create an angular pointset or set its points, so
    a new one cannot be allocated from this class or converted from an
    :class:`openmc.UnitSpherePointset` with :meth:`Mesh.from_python`.

    Parameters
    ----------
    uid : int or None
        Unique ID of an existing angular pointset
    new : bool
        Must be False unless `index` is given, as new angular pointsets
        cannot be allocated
    index : int or None
        Index in the `meshes` array of an existing angular pointset

    Attributes
    ----------
    id : int
        ID of the mesh

    """
    mesh_type = 'angular_pointset'
    _python_type = PythonUnitSpherePointset

    def __new__(cls, uid=None, new=True, index=None):
        if index is None and new:
            raise NotImplementedError(
                'Angular pointset meshes cannot yet be created through the '
                'shared library. Please define the openmc.UnitSpherePointset '
                'in the model before initializing it instead.')
        return super().__new__(cls, uid, new, index)

    @classmethod
    def _from_python(cls, mesh, base_dir):
        raise NotImplementedError(
            'Angular pointset meshes cannot yet be created from the Python '
            'API through the shared library. Please define the '
            'openmc.UnitSpherePointset in the model before initializing it '
            'instead.')

class UnitSphereTriangularMesh(Mesh):
    """Triangular mesh on the unit sphere, stored internally.

    A triangular unit sphere mesh can only be accessed from the shared library 
    if it was defined in the model's input, e.g. through 
    :data:`openmc.lib.meshes`. The shared library cannot yet create an angular 
    mesh, so a new one cannot be allocated from this class or converted from 
    an :class:`openmc.UnitSphereTriangularMesh` with :meth:`Mesh.from_python`.

    Parameters
    ----------
    uid : int or None
        Unique ID of an existing triangular unit sphere mesh
    new : bool
        Must be False unless `index` is given, as new angular meshes cannot
        be allocated
    index : int or None
        Index in the `meshes` array of an existing triangular unit sphere mesh

    Attributes
    ----------
    id : int
        ID of the mesh

    """
    mesh_type = 'angular_triangular'
    _python_type = PythonUnitSphereTriangularMesh

    def __new__(cls, uid=None, new=True, index=None):
        if index is None and new:
            raise NotImplementedError(
                'Triangular unit sphere meshes cannot yet be created through '
                'the shared library. Please define the '
                'openmc.UnitSphereTriangularMesh in the model before '
                'initializing it instead.')
        return super().__new__(cls, uid, new, index)

    @classmethod
    def _from_python(cls, mesh, base_dir):
        raise NotImplementedError(
            'Triangular unit sphere meshes cannot yet be created from the '
            'Python API through the shared library. Please define the '
            'openmc.UnitSphereTriangularMesh in the model before '
            'initializing it instead.')

_MESH_TYPE_MAP = {
    'regular': RegularMesh,
    'rectilinear': RectilinearMesh,
    'cylindrical': CylindricalMesh,
    'spherical': SphericalMesh,
    'unstructured': UnstructuredMesh,
    'angular_pointset': UnitSpherePointset,
    'angular_triangular': UnitSphereTriangularMesh
}


def _get_mesh(index):
    mesh_type = create_string_buffer(20)
    _dll.openmc_mesh_get_type(index, mesh_type)
    mesh_type = mesh_type.value.decode()
    return _MESH_TYPE_MAP[mesh_type](index=index)


class _MeshMapping(Mapping):
    def __getitem__(self, key):
        index = c_int32()
        try:
            _dll.openmc_get_mesh_index(key, index)
        except (AllocationError, InvalidIDError) as e:
            # __contains__ expects a KeyError to work correctly
            raise KeyError(str(e))
        return _get_mesh(index.value)

    def __iter__(self):
        for i in range(len(self)):
            yield _get_mesh(i).id

    def __len__(self):
        return _dll.n_meshes()

    def __repr__(self):
        return repr(dict(self))

meshes = _MeshMapping()
