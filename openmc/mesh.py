from __future__ import annotations
import warnings
from abc import ABC, abstractmethod
from collections.abc import Iterable, Sequence, Mapping
from functools import wraps
import math
from numbers import Integral, Real
from pathlib import Path
from typing import Protocol

import h5py
import lxml.etree as ET
import numpy as np
from scipy.spatial import SphericalVoronoi

import openmc
import openmc.checkvalue as cv
from openmc.checkvalue import PathLike
from .bounding_box import BoundingBox
from ._xml import get_elem_list, get_text
from .mixin import IDManagerMixin
from .surface import _BOUNDARY_TYPES
from .utility_funcs import input_path


# VTKHDF format version used for structured and unstructured mesh output
_VTKHDF_VERSION = (2, 1)


def _write_vtkhdf_type(group, name: str):
    """Write the VTKHDF dataset type as a fixed length ASCII string

    A variable length string is read back as ``str`` rather than ``bytes``,
    which does not match what VTK readers expect.

    """
    ascii_name = name.encode("ascii")
    group.attrs.create(
        "Type", ascii_name, dtype=h5py.string_dtype("ascii", len(ascii_name))
    )


class MeshMaterialVolumes(Mapping):
    """Results from a material volume in mesh calculation.

    This class provides multiple ways of accessing information about material
    volumes in individual mesh elements. First, the class behaves like a
    dictionary that maps material IDs to an array of volumes equal in size to
    the number of mesh elements. Second, the class provides a :meth:`by_element`
    method that gives all the material volumes for a specific mesh element.

    .. versionadded:: 0.15.1

    Parameters
    ----------
    materials : numpy.ndarray
        Array of shape (elements, max_materials) storing material IDs
    volumes : numpy.ndarray
        Array of shape (elements, max_materials) storing material volumes
    bboxes : numpy.ndarray, optional
        Array of shape (elements, max_materials, 6) storing axis-aligned
        bounding boxes for each (element, material) combination with ordering
        (xmin, ymin, zmin, xmax, ymax, zmax). Bounding boxes enclose the
        ray-estimator prisms used to compute volumes.

    See Also
    --------
    openmc.MeshBase.material_volumes

    Examples
    --------
    If you want to get the volume of a specific material in every mesh element,
    index the object with the material ID:

    >>> volumes = mesh.material_volumes(...)
    >>> volumes
    {1: <32121 nonzero volumes>
     2: <338186 nonzero volumes>
     3: <49120 nonzero volumes>}

    If you want the volume of all materials in a specific mesh element, use the
    :meth:`by_element` method:

    >>> volumes = mesh.material_volumes(...)
    >>> volumes.by_element(42)
    [(2, 31.87963824195591), (1, 6.129949130817542)]

    """
    def __init__(
        self,
        materials: np.ndarray,
        volumes: np.ndarray,
        bboxes: np.ndarray | None = None
    ):
        self._materials = materials
        self._volumes = volumes
        self._bboxes = bboxes

        if self._bboxes is not None:
            if self._bboxes.shape[:2] != self._materials.shape:
                raise ValueError(
                    'bboxes must have shape (elements, max_materials, 6) '
                    'matching materials/volumes.'
                )
            if self._bboxes.shape[2] != 6:
                raise ValueError(
                    'bboxes must have shape (elements, max_materials, 6).'
                )

    @property
    def has_bounding_boxes(self) -> bool:
        return self._bboxes is not None

    @property
    def num_elements(self) -> int:
        return self._volumes.shape[0]

    def __iter__(self):
        for mat in np.unique(self._materials):
            if mat > 0:
                yield mat

    def __len__(self) -> int:
        return (np.unique(self._materials) > 0).sum()

    def __repr__(self) -> str:
        ids, counts = np.unique(self._materials, return_counts=True)
        return '{' + '\n '.join(
            f'{id}: <{count} nonzero volumes>' for id, count in zip(ids, counts) if id > 0) + '}'

    def __getitem__(self, material_id: int) -> np.ndarray:
        volumes = np.zeros(self.num_elements)
        for i in range(self._volumes.shape[1]):
            indices = (self._materials[:, i] == material_id)
            volumes[indices] = self._volumes[indices, i]
        return volumes

    def by_element(
        self,
        index_elem: int,
        include_bboxes: bool = False
    ) -> list[tuple[int | None, float] | tuple[int | None, float, BoundingBox | None]]:
        """Get a list of volumes for each material within a specific element.

        Parameters
        ----------
        index_elem : int
            Mesh element index

        Returns
        -------
        list of tuple
            If ``include_bboxes`` is False (default), returns tuples of
            (material ID, volume). If ``include_bboxes`` is True, returns
            tuples of (material ID, volume, bounding box).

        """
        table_size = self._volumes.shape[1]
        if include_bboxes and self._bboxes is None:
            raise ValueError('Bounding boxes were not computed for this object.')

        results = []
        for i in range(table_size):
            m = self._materials[index_elem, i]
            if m == -2:
                continue
            mat_id = m if m > -1 else None
            vol = self._volumes[index_elem, i]

            if include_bboxes:
                vals = self._bboxes[index_elem, i]
                bbox = BoundingBox(vals[0:3], vals[3:6])
                results.append((mat_id, vol, bbox))
            else:
                results.append((mat_id, vol))

        return results

    def save(self, filename: PathLike):
        """Save material volumes to a .npz file.

        Parameters
        ----------
        filename : path-like
            Filename where data will be saved
        """
        kwargs = {'materials': self._materials, 'volumes': self._volumes}
        if self._bboxes is not None:
            kwargs['bboxes'] = self._bboxes
        np.savez_compressed(filename, **kwargs)

    @classmethod
    def from_npz(cls, filename: PathLike) -> MeshMaterialVolumes:
        """Generate material volumes from a .npz file

        Parameters
        ----------
        filename : path-like
            File where data will be read from

        """
        filedata = np.load(filename)
        bboxes = filedata['bboxes'] if 'bboxes' in filedata.files else None
        return cls(filedata['materials'], filedata['volumes'], bboxes)


class MeshBase(IDManagerMixin, ABC):
    """A mesh that partitions geometry for tallying purposes.

    Parameters
    ----------
    mesh_id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh

    Attributes
    ----------
    id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh
    lower_left : Iterable of float
        The lower-left coordinates
    upper_right : Iterable of float
        The upper-right coordinates
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh as defined by the upper-right and
        lower-left coordinates.
    indices : Iterable of tuple
        An iterable of mesh indices for each mesh element, e.g. [(1, 1, 1), (2, 1, 1), ...]
    n_elements : int
        Number of elements in the mesh
    """

    next_id = 1
    used_ids = set()

    def __init__(self, mesh_id: int | None = None, name: str = ''):
        # Initialize Mesh class attributes
        self.id = mesh_id
        self.name = name

    @property
    def name(self):
        return self._name

    @name.setter
    def name(self, name: str):
        if name is not None:
            cv.check_type(f'name for mesh ID="{self._id}"', name, str)
            self._name = name
        else:
            self._name = ''

    @property
    @abstractmethod
    def lower_left(self):
        pass

    @property
    @abstractmethod
    def upper_right(self):
        pass

    @property
    def bounding_box(self) -> openmc.BoundingBox:
        return openmc.BoundingBox(self.lower_left, self.upper_right)

    @property
    @abstractmethod
    def indices(self):
        pass

    @property
    @abstractmethod
    def n_elements(self):
        pass

    @property
    @abstractmethod
    def axis_labels(self):
        """tuple of str : Names of the mesh axes, one per dimension."""
        pass

    def __repr__(self):
        string = type(self).__name__ + '\n'
        string += '{0: <16}{1}{2}\n'.format('\tID', '=\t', self._id)
        string += '{0: <16}{1}{2}\n'.format('\tName', '=\t', self._name)
        return string

    def _volume_dim_check(self):
        if any(d == 0 for d in self.dimension):
            raise RuntimeError(
                f'Mesh {self.id} has a zero-size dimension. '
                'Volumes cannot be provided.'
            )

    @classmethod
    def from_hdf5(cls, group: h5py.Group):
        """Create mesh from HDF5 group

        Parameters
        ----------
        group : h5py.Group
            Group in HDF5 file

        Returns
        -------
        openmc.MeshBase
            Instance of a MeshBase subclass

        """
        mesh_type = 'regular' if 'type' not in group.keys() else group['type'][()].decode()
        mesh_id = int(group.name.split('/')[-1].lstrip('mesh '))
        mesh_name = '' if 'name' not in group else group['name'][()].decode()

        if mesh_type == 'regular':
            return RegularMesh.from_hdf5(group, mesh_id, mesh_name)
        elif mesh_type == 'rectilinear':
            return RectilinearMesh.from_hdf5(group, mesh_id, mesh_name)
        elif mesh_type == 'cylindrical':
            return CylindricalMesh.from_hdf5(group, mesh_id, mesh_name)
        elif mesh_type == 'spherical':
            return SphericalMesh.from_hdf5(group, mesh_id, mesh_name)
        elif mesh_type in ('unstructured', 'xdg'):
            return UnstructuredMesh.from_hdf5(group, mesh_id, mesh_name)
        elif mesh_type == 'angular_pointset':
            return UnitSpherePointset.from_hdf5(group, mesh_id, mesh_name)
        elif mesh_type == 'angular_triangular':
            return UnitSphereTriangularMesh.from_hdf5(group, mesh_id, mesh_name)
        else:
            raise ValueError('Unrecognized mesh type: "' + mesh_type + '"')

    def to_xml_element(self):
        """Return XML representation of the mesh

        Returns
        -------
        element : lxml.etree._Element
            XML element containing mesh data

        """
        elem = ET.Element("mesh")

        elem.set("id", str(self._id))
        if self.name:
            elem.set("name", self.name)

        return elem

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generates a mesh from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.MeshBase
            an openmc mesh object

        """
        mesh_type = get_text(elem, 'type')

        if mesh_type == 'regular' or mesh_type is None:
            mesh = RegularMesh.from_xml_element(elem)
        elif mesh_type == 'rectilinear':
            mesh = RectilinearMesh.from_xml_element(elem)
        elif mesh_type == 'cylindrical':
            mesh = CylindricalMesh.from_xml_element(elem)
        elif mesh_type == 'spherical':
            mesh = SphericalMesh.from_xml_element(elem)
        elif mesh_type == 'unstructured':
            mesh = UnstructuredMesh.from_xml_element(elem)
        elif mesh_type == 'angular_pointset':
            mesh = UnitSpherePointset.from_xml_element(elem)
        elif mesh_type == 'angular_triangular':
            mesh = UnitSphereTriangularMesh.from_xml_element(elem)
        else:
            raise ValueError(f'Unrecognized mesh type "{mesh_type}" found.')

        mesh.name = get_text(elem, 'name', default='')
        return mesh

    def get_homogenized_materials(
            self,
            model: openmc.Model,
            n_samples: int | tuple[int, int, int] = 10_000,
            include_void: bool = True,
            material_volumes: MeshMaterialVolumes | None = None,
            **kwargs
    ) -> list[openmc.Material]:
        """Generate homogenized materials over each element in a mesh.

        .. versionadded:: 0.15.0

        Parameters
        ----------
        model : openmc.Model
            Model containing materials to be homogenized and the associated
            geometry.
        n_samples : int or 2-tuple of int
            Total number of rays to sample. The number of rays in each direction
            is determined by the aspect ratio of the mesh bounding box. When
            specified as a 3-tuple, it is interpreted as the number of rays in
            the x, y, and z dimensions.
        include_void : bool, optional
            Whether homogenization should include voids.
        material_volumes : MeshMaterialVolumes, optional
            Previously computed mesh material volumes to use for homogenization.
            If not provided, they will be computed by calling
            :meth:`material_volumes`.
        **kwargs
            Keyword-arguments passed to :meth:`material_volumes`.

        Returns
        -------
        list of openmc.Material
            Homogenized material in each mesh element

        """
        if material_volumes is None:
            vols = self.material_volumes(model, n_samples, **kwargs)
        else:
            vols = material_volumes
        mat_volume_by_element = [vols.by_element(i) for i in range(vols.num_elements)]

        # Get dictionary of all materials
        materials = model._get_all_materials()

        # Create homogenized material for each element
        homogenized_materials = []
        for mat_volume_list in mat_volume_by_element:
            material_ids, volumes = [list(x) for x in zip(*mat_volume_list)]
            total_volume = sum(volumes)

            # Check for void material and remove
            try:
                index_void = material_ids.index(None)
            except ValueError:
                pass
            else:
                material_ids.pop(index_void)
                volumes.pop(index_void)

            # If void should be excluded, adjust total volume
            if not include_void:
                total_volume = sum(volumes)

            # Compute volume fractions
            volume_fracs = np.array(volumes) / total_volume

            # Get list of materials and mix 'em up!
            mats = [materials[uid] for uid in material_ids]
            homogenized_mat = openmc.Material.mix_materials(
                mats, volume_fracs, 'vo'
            )
            homogenized_mat.volume = total_volume
            homogenized_materials.append(homogenized_mat)

        return homogenized_materials

    def material_volumes(
            self,
            model: openmc.Model,
            n_samples: int | tuple[int, int, int] = 10_000,
            max_materials: int = 4,
            bounding_boxes: bool = False,
            **kwargs
    ) -> MeshMaterialVolumes:
        """Determine volume of materials in each mesh element.

        This method works by raytracing repeatedly through the mesh to count the
        estimated volume of each material in all mesh elements. Three sets of
        rays are used: one set parallel to the x-axis, one parallel to the
        y-axis, and one parallel to the z-axis. Regions of the mesh that are
        outside the model geometry are treated as void, equivalent to a cell
        with no material. Universe fills within the model must still define all
        enclosed space.

        .. versionadded:: 0.15.1

        Parameters
        ----------
        model : openmc.Model
            Model containing materials.
        n_samples : int or 3-tuple of int
            Total number of rays to sample. The number of rays in each direction
            is determined by the aspect ratio of the mesh bounding box. When
            specified as a 3-tuple, it is interpreted as the number of rays in
            the x, y, and z dimensions.
        max_materials : int, optional
            Estimated maximum number of materials in any given mesh element.
        bounding_boxes : bool, optional
            Whether to compute an axis-aligned bounding box for each
            (mesh element, material) combination. When enabled, the bounding
            box encloses the ray-estimator prisms used for the volume
            estimation.
        **kwargs : dict
            Keyword arguments passed to :func:`openmc.lib.init`

        Returns
        -------
        Dictionary-like object that maps material IDs to an array of volumes
        equal in size to the number of mesh elements.

        """
        import openmc.lib

        # In order to get mesh into model, we temporarily replace the
        # tallies with a single mesh tally using the current mesh
        original_tallies = list(model.tallies)
        new_tally = openmc.Tally()
        new_tally.filters = [openmc.MeshFilter(self)]
        new_tally.scores = ['flux']
        model.tallies = [new_tally]

        # Set default arguments
        kwargs.setdefault('output', True)
        if 'args' in kwargs:
            kwargs['args'] = ['-c'] + kwargs['args']
        kwargs.setdefault('args', ['-c'])

        with openmc.lib.TemporarySession(model, **kwargs):
            # Get mesh from single tally
            mesh = openmc.lib.tallies[new_tally.id].filters[0].mesh

            # Compute material volumes
            volumes = mesh.material_volumes(
                n_samples, max_materials, output=kwargs['output'],
                bounding_boxes=bounding_boxes)

        # Restore original tallies
        model.tallies = original_tallies
        return volumes


class StructuredMesh(MeshBase):
    """A base class for structured mesh functionality

    Parameters
    ----------
    mesh_id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh

    Attributes
    ----------
    id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh

    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

    @property
    @abstractmethod
    def dimension(self):
        pass

    @property
    @abstractmethod
    def n_dimension(self):
        pass

    @property
    @abstractmethod
    def axis_labels(self):
        """tuple of str : Names of the mesh axes, one per dimension."""
        pass

    @property
    @abstractmethod
    def _grids(self):
        pass

    @abstractmethod
    def get_indices_at_coords(self, coords: Sequence[float]) -> tuple:
        pass

    @property
    def vertices(self):
        """Return coordinates of mesh vertices in Cartesian coordinates. Also
           see :meth:`CylindricalMesh.vertices_cylindrical` and
           :meth:`SphericalMesh.vertices_spherical` for coordinates in other coordinate
           systems.

        Returns
        -------
        vertices : numpy.ndarray
            Returns a numpy.ndarray representing the coordinates of the mesh
            vertices with a shape equal to (dim1 + 1, ..., dimn + 1, ndim). X, Y, Z values
            can be unpacked with xx, yy, zz = np.rollaxis(mesh.vertices, -1).

        """
        return self._generate_vertices(*self._grids)

    @staticmethod
    def _generate_vertices(i_grid, j_grid, k_grid):
        """Returns an array with shape (i_grid.size, j_grid.size, k_grid.size, 3)
           containing the corner vertices of mesh elements.
        """
        return np.stack(np.meshgrid(i_grid, j_grid, k_grid, indexing='ij'), axis=-1)

    @staticmethod
    def _generate_edge_midpoints(grids):
        """Generates the midpoints of mesh element edges for each dimension of the mesh.

        Parameters
        ----------
        grids : numpy.ndarray
            The vertex grids along each dimension of the mesh.

        Returns
        -------
        midpoint_grids : list of numpy.ndarray
            The edge midpoints for the i, j, and k midpoints of each element in
            i, j, k ordering. The shapes of the resulting grids are
            [(ni-1, nj, nk, 3), (ni, nj-1, nk, 3), (ni, nj, nk-1, 3)]
        """
        # generate a set of edge midpoints for each dimension
        midpoint_grids = []
        # generate the element edge midpoints in order s.t.
        # the epxected element ordering is preserved with respect to the corner vertices

        # each grid is comprised of the mid points for one dimension and the
        # corner vertices of the other two
        for dims in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
            # compute the midpoints along the last dimension
            midpoints = grids[dims[0]][:-1] + 0.5 * np.diff(grids[dims[0]])

            coords = (midpoints, grids[dims[1]], grids[dims[2]])

            i_grid, j_grid, k_grid = [coords[dims.index(i)] for i in range(3)]

            # re-use the generate vertices method to create the full mesh grid
            # transpose to get (i, j, k) ordering of the gridpoints
            midpoint_grid = StructuredMesh._generate_vertices(i_grid, j_grid, k_grid)
            midpoint_grids.append(midpoint_grid)

        return midpoint_grids

    @property
    def midpoint_vertices(self):
        """Create vertices that lie on the midpoint of element edges
        """
        # generate edge midpoints needed for curvilinear element definition
        midpoint_vertices = self._generate_edge_midpoints(self._grids)

        # convert each of the midpoint grids to cartesian coordinates
        for vertices in midpoint_vertices:
            self._convert_to_cartesian(vertices, self.origin)

        return midpoint_vertices

    @property
    def centroids(self):
        """Return coordinates of mesh element centroids.

        Returns
        -------
        centroids : numpy.ndarray
            Returns a numpy.ndarray representing the mesh element centroid
            coordinates with a shape equal to (dim1, ..., dimn, ndim). X,
            Y, Z values can be unpacked with xx, yy, zz =
            np.rollaxis(mesh.centroids, -1).
        """
        ndim = self.n_dimension
        # this line ensures that the vertices aren't adjusted by the origin or
        # converted to the Cartesian system for cylindrical and spherical meshes
        vertices = StructuredMesh.vertices.fget(self)
        s0 = (slice(0, -1),)*ndim + (slice(None),)
        s1 = (slice(1, None),)*ndim + (slice(None),)
        return (vertices[s0] + vertices[s1]) / 2

    @property
    def n_elements(self):
        return np.prod(self.dimension)

    @property
    def num_mesh_cells(self):
        warnings.warn(
            "The 'num_mesh_cells' attribute is deprecated and will be removed in a future version. "
            "Use 'n_elements' instead.",
            FutureWarning, stacklevel=2
        )
        return self.n_elements

    def write_data_to_vtk(self,
                          filename: PathLike,
                          datasets: dict | None = None,
                          volume_normalization: bool = True,
                          curvilinear: bool = False,
                          coordinate_scale: float = 1.0):
        """Creates a VTK object of the mesh and writes it to a file.

        Supported formats are legacy ASCII ``.vtk`` (requires the ``vtk``
        package) and ``.vtkhdf`` (requires only ``h5py``).

        Parameters
        ----------
        filename : str or PathLike
            Name of the VTK file to write. Use a ``.vtkhdf`` extension for
            the VTKHDF format or ``.vtk`` for the legacy ASCII format.
        datasets : dict
            Dictionary whose keys are the data labels and values are the data
            sets. 1D datasets are expected to be extracted directly from
            statepoint data without reordering/reshaping. Multidimensional
            datasets are expected to have the same dimensions as the mesh itself
            with structured indexing in "C" ordering. See the "expand_dims" flag
            of :meth:`~openmc.Tally.get_reshaped_data` on reshaping tally data when using
            :class:`~openmc.MeshFilter`'s.
        volume_normalization : bool, optional
            Whether or not to normalize the data by the volume of the mesh
            elements.
        curvilinear : bool
            Whether or not to write curvilinear elements. Only applies to
            ``SphericalMesh`` and ``CylindricalMesh`` written to the legacy
            ``.vtk`` format; the VTKHDF format always uses linear elements and
            a warning is issued if this option is set.
        coordinate_scale : float, optional
            Factor that the mesh coordinates are multiplied by when written
            (e.g., 0.01 would write the mesh coordinates in meters).

            .. versionadded:: 0.16.1

        Raises
        ------
        ValueError
            When the size of a dataset doesn't match the number of mesh cells

        Returns
        -------
        vtk.StructuredGrid or vtk.UnstructuredGrid or None
            A VTK grid object representing the mesh for the legacy ASCII
            format, or None for the VTKHDF format.

        Examples
        --------
        1D data from a tally with only a mesh filter and heating score:

            # pass the tally mean property of shape (N, 1, 1) directly to this
            # method; dimensions of size 1 will automatically removed
            >>> heating = tally.mean
            >>> mesh.write_data_to_vtk({'heating': heating})

        Multidimensional data from a tally with only a mesh

           # retrieve a data array with the mesh filter expanded into three
           # dimensions, ijk; additional dimensions of size one will
           # automatically be removed
           >>> heating = tally.get_reshaped_data(expand_dims=True)
           >>> mesh.write_data_to_vtk({'heating': heating})
        """
        cv.check_type('coordinate_scale', coordinate_scale, Real)
        if coordinate_scale <= 0.0:
            raise ValueError("coordinate_scale must be positive.")

        if Path(filename).suffix == ".vtkhdf":
            if curvilinear and not isinstance(self, (RegularMesh, RectilinearMesh)):
                warnings.warn(
                    "Curvilinear elements are not supported for the VTKHDF "
                    f"format; mesh {self.id} will be written with linear "
                    "elements.", stacklevel=2
                )
            self._write_vtk_hdf5(filename, datasets, volume_normalization,
                                 coordinate_scale)
            return None

        # vtk is an optional dependency only needed for the legacy ASCII path
        import vtk
        from vtk.util import numpy_support as nps

        # write linear elements using a structured grid
        if not curvilinear or isinstance(self, (RegularMesh, RectilinearMesh)):
            vtk_grid = self._create_vtk_structured_grid(coordinate_scale)
            writer = vtk.vtkStructuredGridWriter()
        # write curvilinear elements using an unstructured grid
        else:
            vtk_grid = self._create_vtk_unstructured_grid(coordinate_scale)
            writer = vtk.vtkUnstructuredGridWriter()

        if datasets is not None:
            # maintain a list of the datasets as added to the VTK arrays to
            # ensure they persist in memory until the file is written
            datasets_out = []
            for label, dataset in datasets.items():
                dataset = self._reshape_vtk_dataset(dataset)
                self._check_vtk_dataset(label, dataset)
                # restore any trailing axes of size one that the check allows
                # to be omitted so that the dataset matches the mesh dimension
                if dataset.ndim > 1:
                    dataset = dataset.reshape(self.dimension)
                # If the array data is 3D, assume is in C ordering and transpose
                # before flattening to match the ordering expected by the VTK
                # array based on the way mesh indices are ordered in the Python
                # API
                # TODO: update to "C" ordering throughout
                if dataset.ndim == 3:
                    dataset = dataset.T.ravel()
                datasets_out.append(dataset)

                if volume_normalization:
                    dataset /= self.volumes.T.ravel()

                dataset_array = vtk.vtkDoubleArray()
                dataset_array.SetName(label)
                dataset_array.SetArray(nps.numpy_to_vtk(dataset), dataset.size, True)
                vtk_grid.GetCellData().AddArray(dataset_array)

        writer.SetFileName(str(filename))
        writer.SetInputData(vtk_grid)
        writer.Write()

        return vtk_grid

    def _create_vtk_structured_grid(self, coordinate_scale: float = 1.0):
        """Create a structured grid

        Parameters
        ----------
        coordinate_scale : float
            Factor that the mesh coordinates are multiplied by.

        Returns
        -------
        vtk.vtkStructuredGrid
            a VTK structured grid object representing the mesh
        """
        import vtk
        from vtk.util import numpy_support as nps

        vtkPts = vtk.vtkPoints()
        points = np.swapaxes(self.vertices, 0, 2).reshape(-1, 3)
        if coordinate_scale != 1.0:
            points = points * coordinate_scale
        vtkPts.SetData(nps.numpy_to_vtk(points, deep=True))
        vtk_grid = vtk.vtkStructuredGrid()
        vtk_grid.SetPoints(vtkPts)
        vtk_grid.SetDimensions(*[dim + 1 for dim in self.dimension])

        return vtk_grid

    def _create_vtk_unstructured_grid(self, coordinate_scale: float = 1.0):
        """Create an unstructured grid of curvilinear elements
           representing the mesh

        Parameters
        ----------
        coordinate_scale : float
            Factor that the mesh coordinates are multiplied by.

        Returns
        -------
        vtk.vtkUnstructuredGrid
            a VTK unstructured grid object representing the mesh
        """
        import vtk
        from vtk.util import numpy_support as nps

        corner_vertices = np.swapaxes(self.vertices, 0, 2).reshape(-1, 3)

        vtkPts = vtk.vtkPoints()
        vtk_grid = vtk.vtkUnstructuredGrid()
        vtk_grid.SetPoints(vtkPts)
        # add corner vertices to the point set for the unstructured grid
        # only insert unique points, we'll get their IDs in the point set to
        # define element connectivity later
        vtkPts.SetData(nps.numpy_to_vtk(np.unique(corner_vertices, axis=0), deep=True))

        # create a locator to assist with duplicate points
        locator = vtk.vtkPointLocator()
        locator.SetDataSet(vtk_grid)
        locator.AutomaticOn() # autmoatically adds points to locator
        locator.InitPointInsertion(vtkPts, vtkPts.GetBounds())
        locator.BuildLocator()

        # this function is used to add new points to the unstructured
        # grid. It will return an existing point ID if the point is alread present
        def _insert_point(pnt):
            result = locator.IsInsertedPoint(pnt)
            if result == -1:
                point_id = vtkPts.InsertNextPoint(pnt)
                locator.InsertPoint(point_id, pnt)
                return point_id
            else:
                return result

        # Add all points to the unstructured grid, maintaining a flat list of IDs as we go ###

        # flat array storing point IDs for a given vertex
        # in the grid
        point_ids = []

        # add element corner vertices to array
        for pnt in corner_vertices:
            point_ids.append(_insert_point(pnt))

        # get edge midpoints and add them to the
        # list of point IDs
        midpoint_vertices = self.midpoint_vertices
        for edge_grid in midpoint_vertices:
            for pnt in np.swapaxes(edge_grid, 0, 2).reshape(-1, 3):
                point_ids.append(_insert_point(pnt))

        # determine how many elements in each dimension
        # and how many points in each grid
        n_elem = np.asarray(self.dimension)
        n_pnts = n_elem + 1

        # create hexes and set points for corner
        # vertices
        for i, j, k in self.indices:
            # handle indices indexed from one
            i -= 1
            j -= 1
            k -= 1

            # create a new vtk hex
            hex = vtk.vtkQuadraticHexahedron()

            # set connectivity the hex corners
            for n, (di, dj, dk) in enumerate(_HEX_VERTEX_CONN):
                # compute flat index into the point ID list based on i, j, k
                # of the vertex
                flat_idx = np.ravel_multi_index((i+di, j+dj, k+dk), n_pnts, order='F')
                # set corner vertices
                hex.GetPointIds().SetId(n, point_ids[flat_idx])

            # set connectivity of the hex midpoints
            n_midpoint_vertices = [v.size // 3 for v in midpoint_vertices]
            for n, (dim, (di, dj, dk)) in enumerate(_HEX_MIDPOINT_CONN):
                # initial offset for corner vertices and midpoint dimension
                flat_idx = corner_vertices.shape[0] + sum(n_midpoint_vertices[:dim])
                # generate a flat index into the table of point IDs
                midpoint_shape = midpoint_vertices[dim].shape[:-1]
                flat_idx += np.ravel_multi_index((i+di, j+dj, k+dk),
                                                 midpoint_shape,
                                                 order='F')
                # set hex midpoint connectivity
                hex.GetPointIds().SetId(_N_HEX_VERTICES + n, point_ids[flat_idx])

            # add the hex to the grid
            vtk_grid.InsertNextCell(hex.GetCellType(), hex.GetPointIds())

        # The locator uses an absolute tolerance in the original coordinates.
        # Scale the points after the cell connectivity has been set.
        if coordinate_scale != 1.0:
            points = nps.vtk_to_numpy(vtkPts.GetData())
            points *= coordinate_scale
            vtkPts.Modified()

        return vtk_grid

    @staticmethod
    def _reshape_vtk_dataset(dataset):
        """Reshape a dataset to be compatible with VTK output

        This method performs the following operations on a dataset:
        1. Convert to numpy array if not already
        2. Remove any trailing dimensions of size 1
        3. Squeeze out any extra dimensions of size 1 beyond the first 3

        Parameters
        ----------
        dataset : array-like
            The dataset to reshape

        Returns
        -------
        numpy.ndarray
            The reshaped dataset
        """
        reshaped_data = np.asarray(dataset)

        # detect flat array with extra dims
        if all(d == 1 for d in reshaped_data.shape[1:]):
            reshaped_data = reshaped_data.squeeze()

        # remove any higher dimensions with size 1
        if reshaped_data.ndim > 3 and all(d == 1 for d in reshaped_data.shape[3:]):
            reshaped_data = reshaped_data.reshape(reshaped_data.shape[:3])

        if np.shares_memory(reshaped_data, dataset):
            return np.copy(reshaped_data)
        else:
            return reshaped_data

    def _check_vtk_dataset(self, label: str, dataset: np.ndarray):
        """Perform some basic checks that a dataset is valid for this Mesh

        Parameters
        ----------
        label : str
            The label for the dataset being checked
        dataset : numpy.ndarray
            The dataset array to check against this mesh's dimensions

        """
        cv.check_type('data label', label, str)

        # If this is a multidimensional dataset, validate its shape first so
        # that the user receives the more specific error message.
        if dataset.ndim > 1:
            if dataset.shape == self.dimension:
                return

            if dataset.ndim < len(self.dimension):
                padded_shape = tuple(dataset.shape) + (1,) * (len(self.dimension) - dataset.ndim)
                if padded_shape == tuple(self.dimension):
                    return

            raise ValueError(
                f'Cannot apply multidimensional dataset "{label}" with '
                f"shape {dataset.shape} to mesh {self.id} "
                f"with dimensions {self.dimension}"
            )

        if dataset.size != self.n_elements:
            raise ValueError(
                f"The size of the dataset '{label}' ({dataset.size}) should be"
                f" equal to the number of mesh cells ({self.n_elements})"
            )

    def _write_vtk_hdf5(self, filename: PathLike, datasets: dict | None,
                        volume_normalization: bool,
                        coordinate_scale: float = 1.0) -> None:
        """Write the mesh and data in the VTKHDF UnstructuredGrid format

        VTKHDF defines no StructuredGrid or RectilinearGrid dataset type, so
        meshes with non-uniform or curvilinear elements are written as an
        unstructured grid of linear hexahedra. :class:`RegularMesh` overrides
        this with the more compact ImageData format.

        Parameters
        ----------
        filename : str or PathLike
            Name of the VTKHDF file to write.
        datasets : dict or None
            Dictionary whose keys are the data labels and values are the data
            sets.
        volume_normalization : bool
            Whether or not to normalize the data by the volume of the mesh
            elements.
        coordinate_scale : float
            Factor that the mesh coordinates are multiplied by.

        """
        n_i, n_j, n_k = self.dimension
        vertex_shape = (n_i + 1, n_j + 1, n_k + 1)
        points = np.asarray(self.vertices).reshape(-1, 3)
        if coordinate_scale != 1.0:
            points = points * coordinate_scale

        # Index of the (i, j, k) corner of each element, ordered with i varying
        # fastest to match the cell ordering used elsewhere for VTK output
        i, j, k = np.meshgrid(np.arange(n_i), np.arange(n_j), np.arange(n_k),
                              indexing='ij')
        corner = np.ravel_multi_index((i, j, k), vertex_shape)
        corner = corner.transpose(2, 1, 0).ravel()

        # Offset from the (i, j, k) corner to each vertex of a VTK hexahedron
        stride_i = (n_j + 1) * (n_k + 1)
        stride_j = n_k + 1
        offsets = np.array([
            0,
            stride_i,
            stride_i + stride_j,
            stride_j,
            1,
            stride_i + 1,
            stride_i + stride_j + 1,
            stride_j + 1,
        ])
        connectivity = (corner[:, None] + offsets[None, :]).ravel()

        n_cells = corner.size
        cell_data = list(self._vtk_hdf5_datasets(datasets, volume_normalization))
        with h5py.File(filename, "w") as f:
            root = f.create_group("VTKHDF")
            root.attrs["Version"] = _VTKHDF_VERSION
            _write_vtkhdf_type(root, "UnstructuredGrid")
            root.create_dataset("NumberOfPoints", data=[len(points)], dtype="i8")
            root.create_dataset("Points", data=points, dtype="f8")
            root.create_dataset("NumberOfCells", data=[n_cells], dtype="i8")
            root.create_dataset("NumberOfConnectivityIds",
                                data=[connectivity.size], dtype="i8")
            root.create_dataset("Connectivity", data=connectivity, dtype="i8")
            root.create_dataset(
                "Offsets",
                data=np.arange(0, connectivity.size + 1, _N_HEX_VERTICES),
                dtype="i8",
            )
            # 12 is the VTK cell type for a linear hexahedron
            root.create_dataset("Types", data=np.full(n_cells, 12), dtype="uint8")

            cell_data_group = root.create_group("CellData")
            for label, dataset in cell_data:
                cell_data_group.create_dataset(label, data=dataset,
                                               dtype="float64", chunks=True)

    def _vtk_hdf5_datasets(self, datasets: dict | None,
                           volume_normalization: bool):
        """Validate and flatten datasets for VTKHDF output

        Yields
        ------
        tuple of (str, numpy.ndarray)
            Data label and the corresponding flat array of element values,
            ordered with the first mesh index varying fastest.

        """
        if not datasets:
            return

        for label, dataset in datasets.items():
            dataset = self._reshape_vtk_dataset(dataset)
            self._check_vtk_dataset(label, dataset)
            # restore any trailing axes of size one so that the dataset
            # aligns with the volumes instead of broadcasting against them
            if dataset.ndim > 1:
                dataset = dataset.reshape(self.dimension)

            if volume_normalization:
                # a flat dataset is already ordered with the first index
                # varying fastest, so the volumes have to match that ordering
                if dataset.ndim > 1:
                    dataset = dataset / self.volumes
                else:
                    dataset = dataset / self.volumes.T.ravel()

            if dataset.ndim > 1:
                dataset = dataset.T.ravel()
            else:
                dataset = dataset.ravel()

            yield label, dataset

    @classmethod
    def from_domain(
        cls,
        domain: HasBoundingBox | BoundingBox,
        dimension: Sequence[int] | int | None = None,
        mesh_id: int | None = None,
        name: str = '',
        **kwargs
    ) -> StructuredMesh:
        """Create a structured mesh from a domain using its bounding box.

        Parameters
        ----------
        domain : HasBoundingBox | openmc.BoundingBox
            Object used as a template for the mesh extents. If ``domain`` has a
            ``bounding_box`` attribute, that bounding box is used directly.
        dimension : Iterable of int or int, optional
            Number of mesh cells. When omitted, the subclass-specific default is
            used. If provided as a single integer, subclasses that support it
            interpret it as a target total number of mesh cells.
        mesh_id : int, optional
            Unique identifier for the mesh.
        name : str, optional
            Name of the mesh.
        **kwargs
            Additional keyword arguments forwarded to
            :meth:`from_bounding_box`.

        Returns
        -------
        openmc.StructuredMesh
            Structured mesh instance.
        """
        if isinstance(domain, BoundingBox):
            bbox = domain
        elif hasattr(domain, 'bounding_box'):
            bbox = domain.bounding_box
        else:
            raise TypeError("Domain must be a BoundingBox or have a "
                            "bounding_box property")

        if dimension is None:
            return cls.from_bounding_box(
                bbox, mesh_id=mesh_id, name=name, **kwargs)

        return cls.from_bounding_box(
            bbox, dimension=dimension, mesh_id=mesh_id, name=name, **kwargs)

    @classmethod
    @abstractmethod
    def from_bounding_box(
        cls,
        bbox: openmc.BoundingBox,
        dimension: Sequence[int] | int,
        mesh_id: int | None = None,
        name: str = '',
        **kwargs
    ) -> StructuredMesh:
        """Create a structured mesh from a bounding box.

        Parameters
        ----------
        bbox : openmc.BoundingBox
            Bounding box used to define the mesh extents.
        dimension : Iterable of int or int
            Number of mesh cells. The interpretation and any default value are
            defined by the concrete mesh type.
        mesh_id : int, optional
            Unique identifier for the mesh.
        name : str, optional
            Name of the mesh.
        **kwargs
            Additional keyword arguments accepted by specific subclasses.

        Returns
        -------
        openmc.StructuredMesh
            Structured mesh instance.
        """
        pass


class HasBoundingBox(Protocol):
    """Object that has a ``bounding_box`` attribute."""
    bounding_box: openmc.BoundingBox


class RegularMesh(StructuredMesh):
    """A regular Cartesian mesh in one, two, or three dimensions

    Parameters
    ----------
    mesh_id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh

    Attributes
    ----------
    id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh
    dimension : Iterable of int
        The number of mesh cells in each direction (x, y, z).
    n_dimension : int
        Number of mesh dimensions.
    axis_labels : tuple of str
        Names of the mesh axes ('x', 'y', 'z'), truncated to the mesh
        dimensionality.
    lower_left : Iterable of float
        The lower-left corner of the structured mesh. If only two coordinate
        are given, it is assumed that the mesh is an x-y mesh.
    upper_right : Iterable of float
        The upper-right corner of the structured mesh. If only two coordinate
        are given, it is assumed that the mesh is an x-y mesh.
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh as defined by the upper-right and
        lower-left coordinates.
    width : Iterable of float
        The width of mesh cells in each direction.
    indices : Iterable of tuple
        An iterable of mesh indices for each mesh element, e.g. [(1, 1, 1),
        (2, 1, 1), ...]

    """

    def __init__(self, mesh_id: int | None = None, name: str = ''):
        super().__init__(mesh_id, name)

        self._dimension = None
        self._lower_left = None
        self._upper_right = None
        self._width = None

    @property
    def dimension(self):
        return tuple(self._dimension)

    @dimension.setter
    def dimension(self, dimension: Iterable[int]):
        cv.check_type('mesh dimension', dimension, Iterable, Integral)
        cv.check_length('mesh dimension', dimension, 1, 3)
        self._dimension = dimension

    @property
    def n_dimension(self):
        if self._dimension is not None:
            return len(self._dimension)
        else:
            return None

    @property
    def axis_labels(self):
        return ('x', 'y', 'z')[:self.n_dimension]

    @property
    def lower_left(self):
        return self._lower_left

    @lower_left.setter
    def lower_left(self, lower_left: Iterable[Real]):
        cv.check_type('mesh lower_left', lower_left, Iterable, Real)
        cv.check_length('mesh lower_left', lower_left, 1, 3)
        self._lower_left = lower_left

        if self.upper_right is not None and any(np.isclose(self.upper_right, lower_left)):
            raise ValueError("Mesh cannot have zero thickness in any dimension")

    @property
    def upper_right(self):
        if self._upper_right is not None:
            return self._upper_right
        elif self._width is not None:
            if self._lower_left is not None and self._dimension is not None:
                ls = self._lower_left
                ws = self._width
                dims = self._dimension
                return [l + w * d for l, w, d in zip(ls, ws, dims)]

    @upper_right.setter
    def upper_right(self, upper_right: Iterable[Real]):
        cv.check_type('mesh upper_right', upper_right, Iterable, Real)
        cv.check_length('mesh upper_right', upper_right, 1, 3)
        self._upper_right = upper_right

        if self._width is not None:
            self._width = None
            warnings.warn("Unsetting width attribute.")

        if self.lower_left is not None and any(np.isclose(self.lower_left, upper_right)):
            raise ValueError("Mesh cannot have zero thickness in any dimension")

    @property
    def width(self):
        if self._width is not None:
            return self._width
        elif self._upper_right is not None:
            if self._lower_left is not None and self._dimension is not None:
                us = self._upper_right
                ls = self._lower_left
                dims = self._dimension
                return [(u - l) / d for u, l, d in zip(us, ls, dims)]

    @width.setter
    def width(self, width: Iterable[Real]):
        cv.check_type('mesh width', width, Iterable, Real)
        cv.check_length('mesh width', width, 1, 3)
        self._width = width

        if self._upper_right is not None:
            self._upper_right = None
            warnings.warn("Unsetting upper_right attribute.")

    @property
    def volumes(self):
        """Return Volumes for every mesh cell

        Returns
        -------
        volumes : numpy.ndarray
            Volumes

        """
        self._volume_dim_check()
        return np.full(self.dimension, np.prod(self.width))

    @property
    def total_volume(self):
        return np.prod(self.dimension) * np.prod(self.width)

    @property
    def indices(self):
        ndim = len(self._dimension)
        if ndim == 3:
            nx, ny, nz = self.dimension
            return ((x, y, z)
                    for z in range(1, nz + 1)
                    for y in range(1, ny + 1)
                    for x in range(1, nx + 1))
        elif ndim == 2:
            nx, ny = self.dimension
            return ((x, y)
                    for y in range(1, ny + 1)
                    for x in range(1, nx + 1))
        else:
            nx, = self.dimension
            return ((x,) for x in range(1, nx + 1))

    @property
    def _grids(self):
        ndim = len(self._dimension)
        if ndim == 3:
            x0, y0, z0 = self.lower_left
            x1, y1, z1 = self.upper_right
            nx, ny, nz = self.dimension
            xarr = np.linspace(x0, x1, nx + 1)
            yarr = np.linspace(y0, y1, ny + 1)
            zarr = np.linspace(z0, z1, nz + 1)
            return (xarr, yarr, zarr)
        elif ndim == 2:
            x0, y0 = self.lower_left
            x1, y1 = self.upper_right
            nx, ny = self.dimension
            xarr = np.linspace(x0, x1, nx + 1)
            yarr = np.linspace(y0, y1, ny + 1)
            return (xarr, yarr)
        else:
            nx, = self.dimension
            x0, = self.lower_left
            x1, = self.upper_right
            return (np.linspace(x0, x1, nx + 1),)

    def __repr__(self):
        string = super().__repr__()
        string += '{0: <16}{1}{2}\n'.format('\tDimensions', '=\t', self.n_dimension)
        string += '{0: <16}{1}{2}\n'.format('\tVoxels', '=\t', self._dimension)
        string += '{0: <16}{1}{2}\n'.format('\tLower left', '=\t', self._lower_left)
        string += '{0: <16}{1}{2}\n'.format('\tUpper Right', '=\t', self.upper_right)
        string += '{0: <16}{1}{2}\n'.format('\tWidth', '=\t', self.width)
        return string

    @classmethod
    def from_hdf5(cls, group: h5py.Group, mesh_id: int, name: str):
        # Read and assign mesh properties
        mesh = cls(mesh_id=mesh_id, name=name)
        mesh.dimension = group['dimension'][()]
        mesh.lower_left = group['lower_left'][()]
        if 'width' in group:
            mesh.width = group['width'][()]
        elif 'upper_right' in group:
            mesh.upper_right = group['upper_right'][()]
        else:
            raise IOError('Invalid mesh: must have one of "upper_right" or "width"')

        return mesh

    @classmethod
    def from_rect_lattice(
        cls,
        lattice: 'openmc.RectLattice',
        division: int = 1,
        mesh_id: int | None = None,
        name: str = ''
    ):
        """Create mesh from an existing rectangular lattice

        Parameters
        ----------
        lattice : openmc.RectLattice
            Rectangular lattice used as a template for this mesh
        division : int
            Number of mesh cells per lattice cell.
            If not specified, there will be 1 mesh cell per lattice cell.
        mesh_id : int
            Unique identifier for the mesh
        name : str
            Name of the mesh

        Returns
        -------
        openmc.RegularMesh
            RegularMesh instance

        """
        cv.check_type('rectangular lattice', lattice, openmc.RectLattice)

        shape = np.array(lattice.shape)
        width = lattice.pitch*shape

        mesh = cls(mesh_id=mesh_id, name=name)
        mesh.lower_left = lattice.lower_left
        mesh.upper_right = lattice.lower_left + width
        mesh.dimension = shape*division

        return mesh

    @classmethod
    def from_bounding_box(
        cls,
        bbox: openmc.BoundingBox,
        dimension: Sequence[int] | int = 1000,
        mesh_id: int | None = None,
        name: str = '',
    ) -> RegularMesh:
        """Create a RegularMesh from a bounding box.

        Parameters
        ----------
        bbox : openmc.BoundingBox
            Bounding box used to set the mesh extents.
        dimension : Iterable of int or int, optional
            The number of mesh cells in each direction (x, y, z). If a single
            integer is provided, the total number of cells is distributed
            across directions to produce cells with roughly equal widths.
        mesh_id : int, optional
            Unique identifier for the mesh.
        name : str, optional
            Name of the mesh.

        Returns
        -------
        openmc.RegularMesh
            RegularMesh instance.
        """
        mesh = cls(mesh_id=mesh_id, name=name)
        mesh.lower_left = bbox[0]
        mesh.upper_right = bbox[1]
        if isinstance(dimension, int):
            cv.check_greater_than("dimension", dimension, 1, equality=True)
            # If a single integer is provided, divide the domain into that many
            # mesh cells with roughly equal lengths in each direction
            ideal_cube_volume = bbox.volume / dimension
            ideal_cube_size = ideal_cube_volume ** (1 / 3)
            dimension = [
                max(1, int(round(side / ideal_cube_size)))
                for side in bbox.width
            ]
        mesh.dimension = dimension
        return mesh

    def to_xml_element(self):
        """Return XML representation of the mesh

        Returns
        -------
        element : lxml.etree._Element
            XML element containing mesh data

        """
        element = super().to_xml_element()

        if self._dimension is not None:
            subelement = ET.SubElement(element, "dimension")
            subelement.text = ' '.join(map(str, self._dimension))

        subelement = ET.SubElement(element, "lower_left")
        subelement.text = ' '.join(map(str, self._lower_left))

        if self._upper_right is not None:
            subelement = ET.SubElement(element, "upper_right")
            subelement.text = ' '.join(map(str, self._upper_right))
        if self._width is not None:
            subelement = ET.SubElement(element, "width")
            subelement.text = ' '.join(map(str, self._width))

        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate mesh from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.Mesh
            Mesh generated from XML element

        """
        mesh_id = int(get_text(elem, 'id'))
        mesh = cls(mesh_id=mesh_id)

        dimension = get_elem_list(elem, "dimension", int)
        if dimension is not None:
            mesh.dimension = dimension

        lower_left = get_elem_list(elem, "lower_left", float)
        if lower_left is not None:
            mesh.lower_left = lower_left

        upper_right = get_elem_list(elem, "upper_right", float)
        if upper_right is not None:
            mesh.upper_right = upper_right

        width = get_elem_list(elem, "width", float)
        if width is not None:
            mesh.width = width

        return mesh

    def build_cells(self, bc: str | None = None):
        """Generates a lattice of universes with the same dimensionality
        as the mesh object.  The individual cells/universes produced
        will not have material definitions applied and so downstream code
        will have to apply that information.

        Parameters
        ----------
        bc : iterable of {'reflective', 'periodic', 'transmission', 'vacuum', or 'white'}
            Boundary conditions for each of the four faces of a rectangle
            (if applying to a 2D mesh) or six faces of a parallelepiped
            (if applying to a 3D mesh) provided in the following order:
            [x min, x max, y min, y max, z min, z max].  2-D cells do not
            contain the z min and z max entries. Defaults to 'reflective' for
            all faces.

        Returns
        -------
        root_cell : openmc.Cell
            The cell containing the lattice representing the mesh geometry;
            this cell is a single parallelepiped with boundaries matching
            the outermost mesh boundary with the boundary conditions from bc
            applied.
        cells : iterable of openmc.Cell
            The list of cells within each lattice position mimicking the mesh
            geometry.

        """
        if bc is None:
            bc = ['reflective'] * 6
        if len(bc) not in (4, 6):
            raise ValueError('Boundary condition must be of length 4 or 6')
        for entry in bc:
            cv.check_value('bc', entry, _BOUNDARY_TYPES)

        n_dim = self.n_dimension

        # Build the cell which will contain the lattice
        xplanes = [openmc.XPlane(self.lower_left[0], boundary_type=bc[0]),
                   openmc.XPlane(self.upper_right[0], boundary_type=bc[1])]
        if n_dim == 1:
            yplanes = [openmc.YPlane(-1e10, boundary_type='reflective'),
                       openmc.YPlane(1e10, boundary_type='reflective')]
        else:
            yplanes = [openmc.YPlane(self.lower_left[1], boundary_type=bc[2]),
                       openmc.YPlane(self.upper_right[1], boundary_type=bc[3])]

        if n_dim <= 2:
            # Would prefer to have the z ranges be the max supported float, but
            # these values are apparently different between python and Fortran.
            # Choosing a safe and sane default.
            # Values of +/-1e10 are used here as there seems to be an
            # inconsistency between what numpy uses as the max float and what
            # Fortran expects for a real(8), so this avoids code complication
            # and achieves the same goal.
            zplanes = [openmc.ZPlane(-1e10, boundary_type='reflective'),
                       openmc.ZPlane(1e10, boundary_type='reflective')]
        else:
            zplanes = [openmc.ZPlane(self.lower_left[2], boundary_type=bc[4]),
                       openmc.ZPlane(self.upper_right[2], boundary_type=bc[5])]
        root_cell = openmc.Cell()
        root_cell.region = ((+xplanes[0] & -xplanes[1]) &
                            (+yplanes[0] & -yplanes[1]) &
                            (+zplanes[0] & -zplanes[1]))

        # Build the universes which will be used for each of the (i,j,k)
        # locations within the mesh.
        # We will concurrently build cells to assign to these universes
        cells = []
        universes = []
        for _ in self.indices:
            cells.append(openmc.Cell())
            universes.append(openmc.Universe())
            universes[-1].add_cell(cells[-1])

        lattice = openmc.RectLattice()
        lattice.lower_left = self.lower_left

        # Assign the universe and rotate to match the indexing expected for
        # the lattice
        if n_dim == 1:
            universe_array = np.array([universes])
        elif n_dim == 2:
            universe_array = np.empty(self.dimension[::-1],
                                      dtype=openmc.Universe)
            i = 0
            for y in range(self.dimension[1] - 1, -1, -1):
                for x in range(self.dimension[0]):
                    universe_array[y][x] = universes[i]
                    i += 1
        else:
            universe_array = np.empty(self.dimension[::-1],
                                      dtype=openmc.Universe)
            i = 0
            for z in range(self.dimension[2]):
                for y in range(self.dimension[1] - 1, -1, -1):
                    for x in range(self.dimension[0]):
                        universe_array[z][y][x] = universes[i]
                        i += 1
        lattice.universes = universe_array

        if self.width is not None:
            lattice.pitch = self.width
        else:
            dx = ((self.upper_right[0] - self.lower_left[0]) /
                  self.dimension[0])

            if n_dim == 1:
                lattice.pitch = [dx]
            elif n_dim == 2:
                dy = ((self.upper_right[1] - self.lower_left[1]) /
                      self.dimension[1])
                lattice.pitch = [dx, dy]
            else:
                dy = ((self.upper_right[1] - self.lower_left[1]) /
                      self.dimension[1])
                dz = ((self.upper_right[2] - self.lower_left[2]) /
                      self.dimension[2])
                lattice.pitch = [dx, dy, dz]

        # Fill Cell with the Lattice
        root_cell.fill = lattice

        return root_cell, cells

    def get_indices_at_coords(self, coords: Sequence[float]) -> tuple:
        """Finds the index of the mesh element at the specified coordinates.

        .. versionadded:: 0.16.0

        Parameters
        ----------
        coords : Sequence[float]
            Cartesian coordinates of the point.

        Returns
        -------
        tuple
            Mesh indices matching the dimensionality of the mesh

        """
        ndim = self.n_dimension
        if len(coords) < ndim:
            raise ValueError(
                f"coords must have at least {ndim} values for a "
                f"{ndim}D mesh, got {len(coords)}"
            )

        coords_array = np.array(coords[:ndim])
        lower_left = np.array(self.lower_left)
        upper_right = np.array(self.upper_right)
        dimension = np.array(self.dimension)

        if np.any(coords_array < lower_left) or np.any(coords_array > upper_right):
            raise ValueError(
                f"coords {tuple(coords_array)} are outside mesh bounds "
                f"[{tuple(lower_left)}, {tuple(upper_right)}]"
            )

        # Calculate spacing for each dimension
        spacing = (upper_right - lower_left) / dimension

        # Calculate indices for each coordinate
        indices = np.floor((coords_array - lower_left) / spacing).astype(int)
        return tuple(int(i) for i in indices[:ndim])

    def _write_vtk_hdf5(self, filename: PathLike, datasets: dict | None,
                        volume_normalization: bool,
                        coordinate_scale: float = 1.0) -> None:
        """Write the mesh and data in the VTKHDF ImageData format

        A regular mesh is a uniform grid, so it is fully described by an origin
        and a spacing and no point coordinates need to be stored. Meshes with
        fewer than three dimensions are padded to three, as required by the
        VTKHDF ImageData specification.

        Parameters
        ----------
        filename : str or PathLike
            Name of the VTKHDF file to write.
        datasets : dict or None
            Dictionary whose keys are the data labels and values are the data
            sets.
        volume_normalization : bool
            Whether or not to normalize the data by the volume of the mesh
            elements.
        coordinate_scale : float
            Factor that the mesh coordinates are multiplied by.

        """
        ndim = len(self.dimension)
        shape = list(self.dimension) + [1] * (3 - ndim)
        origin = np.array(list(self.lower_left) + [0.0] * (3 - ndim),
                          dtype=float)
        spacing = np.array(list(self.width) + [1.0] * (3 - ndim),
                           dtype=float)
        origin *= coordinate_scale
        spacing *= coordinate_scale

        cell_data = list(self._vtk_hdf5_datasets(datasets, volume_normalization))
        with h5py.File(filename, "w") as f:
            root = f.create_group("VTKHDF")
            root.attrs["Version"] = _VTKHDF_VERSION
            _write_vtkhdf_type(root, "ImageData")
            root.attrs.create(
                "WholeExtent",
                np.array([0, shape[0], 0, shape[1], 0, shape[2]], dtype="i8"),
            )
            root.attrs.create("Origin", origin, dtype="f8")
            root.attrs.create("Spacing", spacing, dtype="f8")
            root.attrs.create("Direction", np.eye(3).ravel())

            cell_data_group = root.create_group("CellData")
            for label, dataset in cell_data:
                # ImageData element data is stored with the last index varying
                # fastest, i.e. with shape (nz, ny, nx)
                cell_data_group.create_dataset(
                    label,
                    data=dataset.reshape(shape[2], shape[1], shape[0]),
                    dtype="float64",
                    chunks=True,
                )


def Mesh(*args, **kwargs):
    warnings.warn("Mesh has been renamed RegularMesh. Future versions of "
                  "OpenMC will not accept the name Mesh.")
    return RegularMesh(*args, **kwargs)


class RectilinearMesh(StructuredMesh):
    """A 3D rectilinear Cartesian mesh

    Parameters
    ----------
    mesh_id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh

    Attributes
    ----------
    id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh
    dimension : Iterable of int
        The number of mesh cells in each direction (x, y, z).
    n_dimension : int
        Number of mesh dimensions (always 3 for a RectilinearMesh).
    axis_labels : tuple of str
        Names of the mesh axes ('x', 'y', 'z').
    x_grid : numpy.ndarray
        1-D array of mesh boundary points along the x-axis.
    y_grid : numpy.ndarray
        1-D array of mesh boundary points along the y-axis.
    z_grid : numpy.ndarray
        1-D array of mesh boundary points along the z-axis.
    indices : Iterable of tuple
        An iterable of mesh indices for each mesh element, e.g. [(1, 1, 1),
        (2, 1, 1), ...]
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh as defined by the upper-right and
        lower-left coordinates.

    """

    def __init__(self, mesh_id: int = None, name: str = ''):
        super().__init__(mesh_id, name)

        self._x_grid = None
        self._y_grid = None
        self._z_grid = None

    @property
    def dimension(self):
        return (len(self.x_grid) - 1,
                len(self.y_grid) - 1,
                len(self.z_grid) - 1)

    @property
    def n_dimension(self):
        return 3

    @property
    def axis_labels(self):
        return ('x', 'y', 'z')

    @property
    def x_grid(self):
        return self._x_grid

    @x_grid.setter
    def x_grid(self, grid):
        cv.check_type('mesh x_grid', grid, Iterable, Real)
        self._x_grid = np.asarray(grid, dtype=float)

    @property
    def y_grid(self):
        return self._y_grid

    @y_grid.setter
    def y_grid(self, grid):
        cv.check_type('mesh y_grid', grid, Iterable, Real)
        self._y_grid = np.asarray(grid, dtype=float)

    @property
    def z_grid(self):
        return self._z_grid

    @z_grid.setter
    def z_grid(self, grid):
        cv.check_type('mesh z_grid', grid, Iterable, Real)
        self._z_grid = np.asarray(grid, dtype=float)

    @property
    def _grids(self):
        return (self.x_grid, self.y_grid, self.z_grid)

    @property
    def lower_left(self):
        return np.array([self.x_grid[0], self.y_grid[0], self.z_grid[0]])

    @property
    def upper_right(self):
        return np.array([self.x_grid[-1], self.y_grid[-1], self.z_grid[-1]])

    @property
    def volumes(self):
        """Return Volumes for every mesh cell

        Returns
        -------
        volumes : numpy.ndarray
            Volumes

        """
        self._volume_dim_check()
        V_x = np.diff(self.x_grid)
        V_y = np.diff(self.y_grid)
        V_z = np.diff(self.z_grid)

        return np.multiply.outer(np.outer(V_x, V_y), V_z)

    @property
    def total_volume(self):
        return np.sum(self.volumes)

    @property
    def indices(self):
        nx = len(self.x_grid) - 1
        ny = len(self.y_grid) - 1
        nz = len(self.z_grid) - 1
        return ((x, y, z)
                for z in range(1, nz + 1)
                for y in range(1, ny + 1)
                for x in range(1, nx + 1))

    def __repr__(self):
        fmt = '{0: <16}{1}{2}\n'
        string = super().__repr__()
        string += fmt.format('\tDimensions', '=\t', self.n_dimension)
        x_grid_str = str(self._x_grid) if self._x_grid is None else len(self._x_grid)
        string += fmt.format('\tN X pnts:', '=\t', x_grid_str)
        if self._x_grid is not None:
            string += fmt.format('\tX Min:', '=\t', self._x_grid[0])
            string += fmt.format('\tX Max:', '=\t', self._x_grid[-1])
        y_grid_str = str(self._y_grid) if self._y_grid is None else len(self._y_grid)
        string += fmt.format('\tN Y pnts:', '=\t', y_grid_str)
        if self._y_grid is not None:
            string += fmt.format('\tY Min:', '=\t', self._y_grid[0])
            string += fmt.format('\tY Max:', '=\t', self._y_grid[-1])
        z_grid_str = str(self._z_grid) if self._z_grid is None else len(self._z_grid)
        string += fmt.format('\tN Z pnts:', '=\t', z_grid_str)
        if self._z_grid is not None:
            string += fmt.format('\tZ Min:', '=\t', self._z_grid[0])
            string += fmt.format('\tZ Max:', '=\t', self._z_grid[-1])
        return string

    @classmethod
    def from_hdf5(cls, group: h5py.Group, mesh_id: int, name: str):
        # Read and assign mesh properties
        mesh = cls(mesh_id=mesh_id, name=name)
        mesh.x_grid = group['x_grid'][()]
        mesh.y_grid = group['y_grid'][()]
        mesh.z_grid = group['z_grid'][()]

        return mesh

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate a rectilinear mesh from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.RectilinearMesh
            Rectilinear mesh object

        """
        mesh_id = int(get_text(elem, 'id'))
        mesh = cls(mesh_id=mesh_id)
        mesh.x_grid = get_elem_list(elem, "x_grid", float)
        mesh.y_grid = get_elem_list(elem, "y_grid", float)
        mesh.z_grid = get_elem_list(elem, "z_grid", float)

        return mesh

    def to_xml_element(self):
        """Return XML representation of the mesh

        Returns
        -------
        element : lxml.etree._Element
            XML element containing mesh data

        """

        element = super().to_xml_element()
        element.set("type", "rectilinear")

        subelement = ET.SubElement(element, "x_grid")
        subelement.text = ' '.join(map(str, self.x_grid))

        subelement = ET.SubElement(element, "y_grid")
        subelement.text = ' '.join(map(str, self.y_grid))

        subelement = ET.SubElement(element, "z_grid")
        subelement.text = ' '.join(map(str, self.z_grid))

        return element

    def get_indices_at_coords(self, coords: Sequence[float]) -> tuple[int, int, int]:
        """Find the mesh cell indices containing the specified coordinates.

        .. versionadded:: 0.16.0

        Parameters
        ----------
        coords : Sequence[float]
            Cartesian coordinates of the point as (x, y, z).

        Returns
        -------
        tuple[int, int, int]
            Mesh indices (ix, iy, iz).

        Raises
        ------
        ValueError
            If coords does not contain exactly 3 values, or if a coordinate is
            outside the mesh grid boundaries.
        """
        if len(coords) != 3:
            raise ValueError(
                f"coords must contain exactly 3 values for a rectilinear mesh, "
                f"got {len(coords)}"
            )

        grids = (self.x_grid, self.y_grid, self.z_grid)
        indices = []

        for grid, value in zip(grids, coords):
            if value < grid[0] or value > grid[-1]:
                raise ValueError(
                    f"Coordinate value {value} is outside the mesh grid boundaries: "
                    f"[{grid[0]}, {grid[-1]}]"
                )

            idx = np.searchsorted(grid, value, side="right") - 1
            indices.append(int(min(idx, len(grid) - 2)))

        return tuple(indices)

    @classmethod
    def from_bounding_box(
        cls,
        bbox: openmc.BoundingBox,
        dimension: Sequence[int] | int = 1000,
        mesh_id: int | None = None,
        name: str = '',
    ) -> RectilinearMesh:
        """Create a RectilinearMesh from a bounding box with uniform grids.

        Parameters
        ----------
        bbox : openmc.BoundingBox
            Bounding box used to set the mesh extents.
        dimension : Iterable of int or int, optional
            The number of mesh cells in each direction (x, y, z). If a single
            integer is provided, the total number of cells is distributed across
            the three directions proportionally to the side lengths.
        mesh_id : int, optional
            Unique identifier for the mesh.
        name : str, optional
            Name of the mesh.

        Returns
        -------
        openmc.RectilinearMesh
            RectilinearMesh instance with uniform grids along each axis.
        """
        if isinstance(dimension, int):
            cv.check_greater_than("dimension", dimension, 1, equality=True)
            ideal_cube_volume = bbox.volume / dimension
            ideal_cube_size = ideal_cube_volume ** (1 / 3)
            dimension = [
                max(1, int(round(side / ideal_cube_size)))
                for side in bbox.width
            ]
        mesh = cls(mesh_id=mesh_id, name=name)
        mesh.x_grid = np.linspace(bbox[0][0], bbox[1][0], num=dimension[0] + 1)
        mesh.y_grid = np.linspace(bbox[0][1], bbox[1][1], num=dimension[1] + 1)
        mesh.z_grid = np.linspace(bbox[0][2], bbox[1][2], num=dimension[2] + 1)
        return mesh


class CylindricalMesh(StructuredMesh):
    """A 3D cylindrical mesh

    Parameters
    ----------
    r_grid : numpy.ndarray
        1-D array of mesh boundary points along the r-axis
        Requirement is r >= 0.
    z_grid : numpy.ndarray
        1-D array of mesh boundary points along the z-axis relative to the
        origin.
    phi_grid : numpy.ndarray
        1-D array of mesh boundary points along the phi-axis in radians.
        The default value is [0, 2π], i.e. the full phi range.
    origin : numpy.ndarray
        1-D array of length 3 the (x,y,z) origin of the mesh in
        cartesian coordinates
    mesh_id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh

    Attributes
    ----------
    id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh
    dimension : Iterable of int
        The number of mesh cells in each direction (r_grid, phi_grid, z_grid).
    n_dimension : int
        Number of mesh dimensions (always 3 for a CylindricalMesh).
    axis_labels : tuple of str
        Names of the mesh axes ('r', 'phi', 'z').
    r_grid : numpy.ndarray
        1-D array of mesh boundary points along the r-axis.
        Requirement is r >= 0.
    phi_grid : numpy.ndarray
        1-D array of mesh boundary points along the phi-axis in radians.
        The default value is [0, 2π], i.e. the full phi range.
    z_grid : numpy.ndarray
        1-D array of mesh boundary points along the z-axis relative to the
        origin.
    origin : numpy.ndarray
        1-D array of length 3 the (x,y,z) origin of the mesh in
        cartesian coordinates
    indices : Iterable of tuple
        An iterable of mesh indices for each mesh element, e.g. [(1, 1, 1),
        (2, 1, 1), ...]
    lower_left : Iterable of float
        The lower-left corner of the structured mesh. If only two coordinate
        are given, it is assumed that the mesh is an x-y mesh.
    upper_right : Iterable of float
        The upper-right corner of the structured mesh. If only two coordinate
        are given, it is assumed that the mesh is an x-y mesh.
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh as defined by the upper-right and
        lower-left coordinates.

    """

    def __init__(
        self,
        r_grid: Sequence[float],
        z_grid: Sequence[float],
        phi_grid: Sequence[float] = (0, 2*math.pi),
        origin: Sequence[float] = (0., 0., 0.),
        mesh_id: int | None = None,
        name: str = '',
    ):
        super().__init__(mesh_id, name)

        self.r_grid = r_grid
        self.phi_grid = phi_grid
        self.z_grid = z_grid
        self.origin = origin

    @property
    def dimension(self):
        return (len(self.r_grid) - 1,
                len(self.phi_grid) - 1,
                len(self.z_grid) - 1)

    @property
    def n_dimension(self):
        return 3

    @property
    def axis_labels(self):
        return ('r', 'phi', 'z')

    @property
    def origin(self):
        return self._origin

    @origin.setter
    def origin(self, coords):
        cv.check_type('mesh origin', coords, Iterable, Real)
        cv.check_length("mesh origin", coords, 3)
        self._origin = np.asarray(coords)

    @property
    def r_grid(self):
        return self._r_grid

    @r_grid.setter
    def r_grid(self, grid):
        cv.check_type('mesh r_grid', grid, Iterable, Real)
        cv.check_length('mesh r_grid', grid, 2)
        cv.check_increasing('mesh r_grid', grid)
        self._r_grid = np.asarray(grid, dtype=float)

    @property
    def phi_grid(self):
        return self._phi_grid

    @phi_grid.setter
    def phi_grid(self, grid):
        cv.check_type('mesh phi_grid', grid, Iterable, Real)
        cv.check_length('mesh phi_grid', grid, 2)
        cv.check_increasing('mesh phi_grid', grid)
        grid = np.asarray(grid, dtype=float)
        if np.any((grid < 0.0) | (grid > 2*math.pi)):
            raise ValueError("phi_grid values must be in [0, 2π].")
        self._phi_grid = grid

    @property
    def z_grid(self):
        return self._z_grid

    @z_grid.setter
    def z_grid(self, grid):
        cv.check_type('mesh z_grid', grid, Iterable, Real)
        cv.check_length('mesh z_grid', grid, 2)
        cv.check_increasing('mesh z_grid', grid)
        self._z_grid = np.asarray(grid, dtype=float)

    @property
    def _grids(self):
        return (self.r_grid, self.phi_grid, self.z_grid)

    @property
    def indices(self):
        nr, np, nz = self.dimension
        np = len(self.phi_grid) - 1
        nz = len(self.z_grid) - 1
        return ((r, p, z)
                for z in range(1, nz + 1)
                for p in range(1, np + 1)
                for r in range(1, nr + 1))

    @property
    def lower_left(self):
        return np.array((
            self.origin[0] - self.r_grid[-1],
            self.origin[1] - self.r_grid[-1],
            self.origin[2] + self.z_grid[0]
        ))

    @property
    def upper_right(self):
        return np.array((
            self.origin[0] + self.r_grid[-1],
            self.origin[1] + self.r_grid[-1],
            self.origin[2] + self.z_grid[-1]
        ))

    def __repr__(self):
        fmt = '{0: <16}{1}{2}\n'
        string = super().__repr__()
        string += fmt.format('\tDimensions', '=\t', self.n_dimension)
        string += fmt.format('\tOrigin', '=\t', self.origin)
        r_grid_str = str(self._r_grid) if self._r_grid is None else len(self._r_grid)
        string += fmt.format('\tN R pnts:', '=\t', r_grid_str)
        if self._r_grid is not None:
            string += fmt.format('\tR Min:', '=\t', self._r_grid[0])
            string += fmt.format('\tR Max:', '=\t', self._r_grid[-1])
        phi_grid_str = str(self._phi_grid) if self._phi_grid is None else len(self._phi_grid)
        string += fmt.format('\tN Phi pnts:', '=\t', phi_grid_str)
        if self._phi_grid is not None:
            string += fmt.format('\tPhi Min:', '=\t', self._phi_grid[0])
            string += fmt.format('\tPhi Max:', '=\t', self._phi_grid[-1])
        z_grid_str = str(self._z_grid) if self._z_grid is None else len(self._z_grid)
        string += fmt.format('\tN Z pnts:', '=\t', z_grid_str)
        if self._z_grid is not None:
            string += fmt.format('\tZ Min:', '=\t', self._z_grid[0])
            string += fmt.format('\tZ Max:', '=\t', self._z_grid[-1])
        return string

    def get_indices_at_coords(
        self,
        coords: Sequence[float]
    ) -> tuple[int, int, int]:
        """Finds the index of the mesh element at the specified coordinates.

        .. versionadded:: 0.15.0

        Parameters
        ----------
        coords : Sequence[float]
            Cartesian coordinates of the point.

        Returns
        -------
        tuple[int, int, int]
            The r, phi, z indices

        """
        r_value_from_origin = math.hypot(coords[0]-self.origin[0], coords[1]-self.origin[1])

        if r_value_from_origin < self.r_grid[0] or r_value_from_origin > self.r_grid[-1]:
            raise ValueError(
                f'The specified x, y ({coords[0]}, {coords[1]}) combine to give an r value of '
                f'{r_value_from_origin} from the origin of {self.origin}.which '
                f'is outside the origin absolute r grid values {self.r_grid}.'
            )

        r_index = np.searchsorted(self.r_grid, r_value_from_origin) - 1

        z_grid_values = np.array(self.z_grid) + self.origin[2]

        if coords[2] < z_grid_values[0] or coords[2] > z_grid_values[-1]:
            raise ValueError(
                f'The specified z value ({coords[2]}) from the z origin of '
                f'{self.origin[-1]} is outside of the absolute z grid range {z_grid_values}.'
            )

        z_index = np.argmax(z_grid_values > coords[2]) - 1

        delta_x = coords[0] - self.origin[0]
        delta_y = coords[1] - self.origin[1]
        # atan2 returns values in -pi to +pi range
        phi_value = math.atan2(delta_y, delta_x)
        if delta_x < 0 and delta_y < 0:
            # returned phi_value anticlockwise and negative
            phi_value += 2 * math.pi
        if delta_x > 0 and delta_y < 0:
            # returned phi_value anticlockwise and negative
            phi_value += 2 * math.pi

        phi_grid_values = np.array(self.phi_grid)

        if phi_value < phi_grid_values[0] or phi_value > phi_grid_values[-1]:
            raise ValueError(
                f'The phi value ({phi_value}) resulting from the specified x, y '
                f'values is outside of the absolute  phi grid range {phi_grid_values}.'
            )
        phi_index = np.argmax(phi_grid_values > phi_value) - 1

        return (r_index, phi_index, z_index)

    @classmethod
    def from_hdf5(cls, group: h5py.Group, mesh_id: int, name: str):
        # Read and assign mesh properties
        mesh = cls(
            mesh_id=mesh_id,
            name=name,
            r_grid = group['r_grid'][()],
            phi_grid = group['phi_grid'][()],
            z_grid = group['z_grid'][()],
        )
        if 'origin' in group:
            mesh.origin = group['origin'][()]

        return mesh

    @classmethod
    def from_bounding_box(
        cls,
        bbox: openmc.BoundingBox,
        dimension: Sequence[int] = (10, 10, 10),
        mesh_id: int | None = None,
        name: str = '',
        phi_grid_bounds: Sequence[float] = (0.0, 2*math.pi),
        enclose_domain: bool = False,
    ) -> CylindricalMesh:
        """Create CylindricalMesh from a bounding box.

        Parameters
        ----------
        bbox : openmc.BoundingBox
            Bounding box used to set the r_grid and z_grid ranges.
        dimension : Iterable of int
            The number of equally spaced mesh cells in each direction (r_grid,
            phi_grid, z_grid)
        mesh_id : int, optional
            Unique identifier for the mesh
        name : str, optional
            Name of the mesh
        phi_grid_bounds : numpy.ndarray
            Mesh bounds points along the phi-axis in radians. The default value
            is (0, 2π), i.e., the full phi range.
        enclose_domain : bool
            If True, the mesh will encompass the bounding box of the domain. If
            False, the mesh will be inscribed within the domain's bounding box.

        Returns
        -------
        openmc.CylindricalMesh
            CylindricalMesh instance

        """
        if enclose_domain:
            outer_radius = 0.5 * np.linalg.norm(bbox.width[:2])
        else:
            outer_radius = 0.5 * min(bbox.width[:2])

        r_grid = np.linspace(0, outer_radius, num=dimension[0]+1)
        phi_grid = np.linspace(
            phi_grid_bounds[0],
            phi_grid_bounds[1],
            num=dimension[1]+1
        )
        z_grid = np.linspace(
            bbox[0][2],
            bbox[1][2],
            num=dimension[2]+1
        )
        origin = (bbox.center[0], bbox.center[1], z_grid[0])

        # make z-grid relative to the origin
        z_grid -= origin[2]

        return cls(
            r_grid=r_grid,
            z_grid=z_grid,
            phi_grid=phi_grid,
            mesh_id=mesh_id,
            name=name,
            origin=origin
        )

    def to_xml_element(self):
        """Return XML representation of the mesh

        Returns
        -------
        element : lxml.etree._Element
            XML element containing mesh data

        """

        element = super().to_xml_element()
        element.set("type", "cylindrical")

        subelement = ET.SubElement(element, "r_grid")
        subelement.text = ' '.join(map(str, self.r_grid))

        subelement = ET.SubElement(element, "phi_grid")
        subelement.text = ' '.join(map(str, self.phi_grid))

        subelement = ET.SubElement(element, "z_grid")
        subelement.text = ' '.join(map(str, self.z_grid))

        subelement = ET.SubElement(element, "origin")
        subelement.text = ' '.join(map(str, self.origin))

        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate a cylindrical mesh from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.CylindricalMesh
            Cylindrical mesh object

        """

        mesh_id = int(get_text(elem, 'id'))
        mesh = cls(
            r_grid = get_elem_list(elem, "r_grid", float),
            phi_grid = get_elem_list(elem, "phi_grid", float),
            z_grid = get_elem_list(elem, "z_grid", float),
            origin = get_elem_list(elem, "origin", float) or [0., 0., 0.],
            mesh_id=mesh_id,
        )

        return mesh

    @property
    def volumes(self):
        """Return Volumes for every mesh cell

        Returns
        -------
        volumes : Iterable of float
            Volumes

        """
        self._volume_dim_check()
        V_r = np.diff(np.asarray(self.r_grid)**2 / 2)
        V_p = np.diff(self.phi_grid)
        V_z = np.diff(self.z_grid)

        return np.multiply.outer(np.outer(V_r, V_p), V_z)

    @property
    def vertices(self):
        warnings.warn('Cartesian coordinates are returned from this property as of version 0.14.0')
        return self._convert_to_cartesian(self.vertices_cylindrical, self.origin)

    @property
    def vertices_cylindrical(self):
        """Returns vertices of the mesh in cylindrical coordinates.
        """
        return super().vertices

    @property
    def centroids(self):
        warnings.warn('Cartesian coordinates are returned from this property as of version 0.14.0')
        return self._convert_to_cartesian(self.centroids_cylindrical, self.origin)

    @property
    def centroids_cylindrical(self):
        """Returns centroids of the mesh in cylindrical coordinates.
        """
        return super().centroids

    @staticmethod
    def _convert_to_cartesian(arr, origin: Sequence[float]):
        """Converts an array with r, phi, z values in the last dimension (shape (..., 3))
        to Cartesian coordinates.
        """
        x = arr[..., 0] * np.cos(arr[..., 1]) + origin[0]
        y = arr[..., 0] * np.sin(arr[..., 1]) + origin[1]
        arr[..., 0] = x
        arr[..., 1] = y
        arr[..., 2] += origin[2]
        return arr


class SphericalMesh(StructuredMesh):
    """A 3D spherical mesh

    Parameters
    ----------
    r_grid : numpy.ndarray
        1-D array of mesh boundary points along the r-axis.
        Requirement is r >= 0.
    phi_grid : numpy.ndarray
        1-D array of mesh boundary points along the phi-axis in radians.
        The default value is [0, 2π], i.e. the full phi range.
    theta_grid : numpy.ndarray
        1-D array of mesh boundary points along the theta-axis in radians.
        The default value is [0, π], i.e. the full theta range.
    origin : numpy.ndarray
        1-D array of length 3 the (x,y,z) origin of the mesh in
        cartesian coordinates
    mesh_id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh

    Attributes
    ----------
    id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh
    dimension : Iterable of int
        The number of mesh cells in each direction (r_grid,
        theta_grid, phi_grid).
    n_dimension : int
        Number of mesh dimensions (always 3 for a SphericalMesh).
    axis_labels : tuple of str
        Names of the mesh axes ('r', 'theta', 'phi').
    r_grid : numpy.ndarray
        1-D array of mesh boundary points along the r-axis.
        Requirement is r >= 0.
    theta_grid : numpy.ndarray
        1-D array of mesh boundary points along the theta-axis in radians.
        The default value is [0, π], i.e. the full theta range.
    phi_grid : numpy.ndarray
        1-D array of mesh boundary points along the phi-axis in radians.
        The default value is [0, 2π], i.e. the full phi range.
    origin : numpy.ndarray
        1-D array of length 3 the (x,y,z) origin of the mesh in
        cartesian coordinates
    indices : Iterable of tuple
        An iterable of mesh indices for each mesh element, e.g. [(1, 1, 1),
        (2, 1, 1), ...]
    lower_left : numpy.ndarray
        The lower-left corner of the structured mesh. If only two coordinate
        are given, it is assumed that the mesh is an x-y mesh.
    upper_right : numpy.ndarray
        The upper-right corner of the structured mesh. If only two coordinate
        are given, it is assumed that the mesh is an x-y mesh.
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh as defined by the upper-right and
        lower-left coordinates.

    """

    def __init__(
        self,
        r_grid: Sequence[float],
        phi_grid: Sequence[float] = (0, 2*math.pi),
        theta_grid: Sequence[float] = (0, math.pi),
        origin: Sequence[float] = (0., 0., 0.),
        mesh_id: int | None = None,
        name: str = '',
    ):
        super().__init__(mesh_id, name)

        self.r_grid = r_grid
        self.theta_grid = theta_grid
        self.phi_grid = phi_grid
        self.origin = origin

    @property
    def dimension(self):
        return (len(self.r_grid) - 1,
                len(self.theta_grid) - 1,
                len(self.phi_grid) - 1)

    @property
    def n_dimension(self):
        return 3

    @property
    def axis_labels(self):
        return ('r', 'theta', 'phi')

    @property
    def origin(self):
        return self._origin

    @origin.setter
    def origin(self, coords):
        cv.check_type('mesh origin', coords, Iterable, Real)
        cv.check_length("mesh origin", coords, 3)
        self._origin = np.asarray(coords, dtype=float)

    @property
    def r_grid(self):
        return self._r_grid

    @r_grid.setter
    def r_grid(self, grid):
        cv.check_type('mesh r_grid', grid, Iterable, Real)
        cv.check_length('mesh r_grid', grid, 2)
        cv.check_increasing('mesh r_grid', grid)
        self._r_grid = np.asarray(grid, dtype=float)

    @property
    def theta_grid(self):
        return self._theta_grid

    @theta_grid.setter
    def theta_grid(self, grid):
        cv.check_type('mesh theta_grid', grid, Iterable, Real)
        cv.check_length('mesh theta_grid', grid, 2)
        cv.check_increasing('mesh theta_grid', grid)
        grid = np.asarray(grid, dtype=float)
        if np.any((grid < 0.0) | (grid > math.pi)):
            raise ValueError("theta_grid values must be in [0, π].")
        self._theta_grid = grid

    @property
    def phi_grid(self):
        return self._phi_grid

    @phi_grid.setter
    def phi_grid(self, grid):
        cv.check_type('mesh phi_grid', grid, Iterable, Real)
        cv.check_length('mesh phi_grid', grid, 2)
        cv.check_increasing('mesh phi_grid', grid)
        grid = np.asarray(grid, dtype=float)
        if np.any((grid < 0.0) | (grid > 2*math.pi)):
            raise ValueError("phi_grid values must be in [0, 2π].")
        self._phi_grid = grid

    @property
    def _grids(self):
        return (self.r_grid, self.theta_grid, self.phi_grid)

    @property
    def indices(self):
        nr, nt, np = self.dimension
        nt = len(self.theta_grid) - 1
        np = len(self.phi_grid) - 1
        return ((r, t, p)
                for p in range(1, np + 1)
                for t in range(1, nt + 1)
                for r in range(1, nr + 1))

    @property
    def lower_left(self):
        r = self.r_grid[-1]
        return np.array((self.origin[0] - r, self.origin[1] - r, self.origin[2] - r))

    @property
    def upper_right(self):
        r = self.r_grid[-1]
        return np.array((self.origin[0] + r, self.origin[1] + r, self.origin[2] + r))

    def __repr__(self):
        fmt = '{0: <16}{1}{2}\n'
        string = super().__repr__()
        string += fmt.format('\tDimensions', '=\t', self.n_dimension)
        string += fmt.format('\tOrigin', '=\t', self.origin)
        r_grid_str = str(self._r_grid) if self._r_grid is None else len(self._r_grid)
        string += fmt.format('\tN R pnts:', '=\t', r_grid_str)
        if self._r_grid is not None:
            string += fmt.format('\tR Min:', '=\t', self._r_grid[0])
            string += fmt.format('\tR Max:', '=\t', self._r_grid[-1])
        theta_grid_str = str(self._theta_grid) if self._theta_grid is None else len(self._theta_grid)
        string += fmt.format('\tN Theta pnts:', '=\t', theta_grid_str)
        if self._theta_grid is not None:
            string += fmt.format('\tTheta Min:', '=\t', self._theta_grid[0])
            string += fmt.format('\tTheta Max:', '=\t', self._theta_grid[-1])
        phi_grid_str = str(self._phi_grid) if self._phi_grid is None else len(self._phi_grid)
        string += fmt.format('\tN Phi pnts:', '=\t', phi_grid_str)
        if self._phi_grid is not None:
            string += fmt.format('\tPhi Min:', '=\t', self._phi_grid[0])
            string += fmt.format('\tPhi Max:', '=\t', self._phi_grid[-1])
        return string

    @classmethod
    def from_hdf5(cls, group: h5py.Group, mesh_id: int, name: str):
        # Read and assign mesh properties
        mesh = cls(
            r_grid = group['r_grid'][()],
            theta_grid = group['theta_grid'][()],
            phi_grid = group['phi_grid'][()],
            mesh_id=mesh_id,
            name=name
        )
        if 'origin' in group:
            mesh.origin = group['origin'][()]

        return mesh

    @classmethod
    def from_bounding_box(
        cls,
        bbox: openmc.BoundingBox,
        dimension: Sequence[int] = (10, 10, 10),
        mesh_id: int | None = None,
        name: str = '',
        phi_grid_bounds: Sequence[float] = (0.0, 2*math.pi),
        theta_grid_bounds: Sequence[float] = (0.0, math.pi),
        enclose_domain: bool = False,
    ) -> SphericalMesh:
        """Create SphericalMesh from a bounding box.

        Parameters
        ----------
        bbox : openmc.BoundingBox
            Bounding box used to set the r_grid, phi_grid, and theta_grid ranges.
        dimension : Iterable of int
            The number of equally spaced mesh cells in each direction (r_grid,
            phi_grid, theta_grid). Spacing is in angular space (radians) for
            phi and theta, and in absolute space for r.
        mesh_id : int, optional
            Unique identifier for the mesh
        name : str, optional
            Name of the mesh
        phi_grid_bounds : numpy.ndarray
            Mesh bounds points along the phi-axis in radians. The default value
            is (0, 2π), i.e., the full phi range.
        theta_grid_bounds : numpy.ndarray
            Mesh bounds points along the theta-axis in radians. The default value
            is (0, π), i.e., the full theta range.
        enclose_domain : bool
            If True, the mesh will encompass the bounding box of the domain. If
            False, the mesh will be inscribed within the domain's bounding box.

        Returns
        -------
        openmc.SphericalMesh
            SphericalMesh instance

        """
        if enclose_domain:
            outer_radius = 0.5 * np.linalg.norm(bbox.width)
        else:
            outer_radius = 0.5 * min(bbox.width)

        r_grid = np.linspace(0, outer_radius, num=dimension[0] + 1)
        theta_grid = np.linspace(
            theta_grid_bounds[0],
            theta_grid_bounds[1],
            num=dimension[1]+1
        )
        phi_grid = np.linspace(
            phi_grid_bounds[0],
            phi_grid_bounds[1],
            num=dimension[2]+1
        )
        origin = np.array([bbox.center[0], bbox.center[1], bbox.center[2]])

        return cls(r_grid=r_grid, phi_grid=phi_grid, theta_grid=theta_grid,
                   origin=origin, mesh_id=mesh_id, name=name)

    def to_xml_element(self):
        """Return XML representation of the mesh

        Returns
        -------
        element : lxml.etree._Element
            XML element containing mesh data

        """

        element = super().to_xml_element()
        element.set("type", "spherical")

        subelement = ET.SubElement(element, "r_grid")
        subelement.text = ' '.join(map(str, self.r_grid))

        subelement = ET.SubElement(element, "theta_grid")
        subelement.text = ' '.join(map(str, self.theta_grid))

        subelement = ET.SubElement(element, "phi_grid")
        subelement.text = ' '.join(map(str, self.phi_grid))

        subelement = ET.SubElement(element, "origin")
        subelement.text = ' '.join(map(str, self.origin))

        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate a spherical mesh from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.SphericalMesh
            Spherical mesh object

        """
        mesh_id = int(get_text(elem, 'id'))
        mesh = cls(
            mesh_id=mesh_id,
            r_grid = get_elem_list(elem, "r_grid", float),
            theta_grid = get_elem_list(elem, "theta_grid", float),
            phi_grid = get_elem_list(elem, "phi_grid", float),
            origin = get_elem_list(elem, "origin", float) or [0., 0., 0.],
        )

        return mesh

    @property
    def volumes(self):
        """Return Volumes for every mesh cell

        Returns
        -------
        volumes : Iterable of float
            Volumes

        """
        self._volume_dim_check()
        V_r = np.diff(np.asarray(self.r_grid)**3 / 3)
        V_t = np.diff(-np.cos(self.theta_grid))
        V_p = np.diff(self.phi_grid)

        return np.multiply.outer(np.outer(V_r, V_t), V_p)

    @property
    def vertices(self):
        warnings.warn('Cartesian coordinates are returned from this property as of version 0.14.0')
        return self._convert_to_cartesian(self.vertices_spherical, self.origin)

    @property
    def vertices_spherical(self):
        """Returns vertices of the mesh in cylindrical coordinates.
        """
        return super().vertices

    @property
    def centroids(self):
        warnings.warn('Cartesian coordinates are returned from this property as of version 0.14.0')
        return self._convert_to_cartesian(self.centroids_spherical, self.origin)

    @property
    def centroids_spherical(self):
        """Returns centroids of the mesh in cylindrical coordinates.
        """
        return super().centroids

    @staticmethod
    def _convert_to_cartesian(arr, origin: Sequence[float]):
        """Converts an array with r, theta, phi values in the last dimension (shape (..., 3))
        to Cartesian coordinates.
        """
        r_xy = arr[..., 0] * np.sin(arr[..., 1])
        x = r_xy * np.cos(arr[..., 2])
        y = r_xy * np.sin(arr[..., 2])
        z = arr[..., 0] * np.cos(arr[..., 1])
        arr[..., 0] = x + origin[0]
        arr[..., 1] = y + origin[1]
        arr[..., 2] = z + origin[2]
        return arr

    def get_indices_at_coords(
        self,
        coords: Sequence[float]
    ) -> tuple[int, int, int]:
        """Find the mesh cell indices containing the specified coordinates.

        .. versionadded:: 0.16.0

        Parameters
        ----------
        coords : Sequence[float]
            Cartesian coordinates of the point as (x, y, z).

        Returns
        -------
        tuple[int, int, int]
            The r, theta, phi indices.

        Raises
        ------
        ValueError
            If the coordinates fall outside the mesh grid boundaries.

        """
        dx = coords[0] - self.origin[0]
        dy = coords[1] - self.origin[1]
        dz = coords[2] - self.origin[2]

        r_value = math.hypot(dx, dy, dz)

        if r_value < self.r_grid[0] or r_value > self.r_grid[-1]:
            raise ValueError(
                f'The r value {r_value} computed from the specified '
                f'coordinates is outside the r grid range '
                f'[{self.r_grid[0]}, {self.r_grid[-1]}].'
            )

        r_index = int(min(
            np.searchsorted(self.r_grid, r_value, side='right') - 1,
            len(self.r_grid) - 2
        ))

        if r_value == 0.0:
            theta_value = 0.0
            phi_value = 0.0
        else:
            theta_value = math.acos(dz / r_value)
            phi_value = math.atan2(dy, dx)
            if phi_value < 0:
                phi_value += 2 * math.pi

        if theta_value < self.theta_grid[0] or theta_value > self.theta_grid[-1]:
            raise ValueError(
                f'The theta value {theta_value} computed from the specified '
                f'coordinates is outside the theta grid range '
                f'[{self.theta_grid[0]}, {self.theta_grid[-1]}].'
            )

        theta_index = int(min(
            np.searchsorted(self.theta_grid, theta_value, side='right') - 1,
            len(self.theta_grid) - 2
        ))

        if phi_value < self.phi_grid[0] or phi_value > self.phi_grid[-1]:
            raise ValueError(
                f'The phi value {phi_value} computed from the specified '
                f'coordinates is outside the phi grid range '
                f'[{self.phi_grid[0]}, {self.phi_grid[-1]}].'
            )

        phi_index = int(min(
            np.searchsorted(self.phi_grid, phi_value, side='right') - 1,
            len(self.phi_grid) - 2
        ))

        return (r_index, theta_index, phi_index)


def require_statepoint_data(func):
    @wraps(func)
    def wrapper(self: UnstructuredMesh, *args, **kwargs):
        if not self._has_statepoint_data:
            raise AttributeError(f'The "{func.__name__}" property requires '
                                 'information about this mesh to be loaded '
                                 'from a statepoint file.')
        return func(self, *args, **kwargs)
    return wrapper


class UnstructuredMesh(MeshBase):
    """A 3D unstructured mesh

    .. versionadded:: 0.12

    .. versionchanged:: 0.12.2
        Support for libMesh unstructured meshes was added.

    Parameters
    ----------
    filename : path-like
        Location of the unstructured mesh file. Supported files for 'moab'
        library include .h5m, .h5, .vtk, and Exodus files. Supported files for
        'libmesh' include Exodus files (.e, .exo, and .ex2).
    library : {'moab', 'libmesh'}, optional
        Mesh library used for the unstructured mesh tally. If omitted, inferred
        from the filename extension (case-insensitive): .h5m, .h5, and .vtk
        select 'moab'; .e, .exo, and .ex2 select 'libmesh'. Other extensions
        require an explicit library. An explicit value overrides inference,
        including for Exodus files that can be read by either backend. Inference
        occurs only at construction, independently of the mesh interface.
    mesh_id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh
    length_multiplier: float
        Constant multiplier to apply to mesh coordinates
    options : str, optional
        Special options that control spatial search data structures used. This
        is currently only used to set `parameters
        <https://tinyurl.com/kdtree-params>`_ for MOAB's AdaptiveKDTree. If
        None, OpenMC internally uses a default of "MAX_DEPTH=20;PLANE_SET=2;".

    Attributes
    ----------
    id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh
    filename : str
        Name of the file containing the unstructured mesh
    length_multiplier: float
        Multiplicative factor to apply to mesh coordinates
    library : {'moab', 'libmesh'}
        Mesh library used for the unstructured mesh tally
    interface : {'native', 'xdg'}
        Interface type for the unstructured mesh. The value 'native' indicates
        that the C++ implementation interfaces directly with the indicated mesh
        library. The value 'xdg' indicates that the C++ implementation
        interfaces with the mesh library through the XDG interface, enabling
        consistent behavior across different mesh libraries. The default value
        is 'native'.
    options : str
        Special options that control spatial search data structures used. This
        is currently only used to set `parameters
        <https://tinyurl.com/kdtree-params>`_ for MOAB's AdaptiveKDTree. If
        None, OpenMC internally uses a default of "MAX_DEPTH=20;PLANE_SET=2;".
    output : bool
        Indicates whether or not automatic tally output should be generated for
        this mesh
    volumes : Iterable of float
        Volumes of the unstructured mesh elements
    centroids : numpy.ndarray
        Centroids of the mesh elements with array shape (n_elements, 3)

    vertices : numpy.ndarray
        Coordinates of the mesh vertices with array shape (n_elements, 3)

        .. versionadded:: 0.13.1
    connectivity : numpy.ndarray
        Connectivity of the elements with array shape (n_elements, 8)

        .. versionadded:: 0.13.1
    element_types : Iterable of integers
        Mesh element types

        .. versionadded:: 0.13.1
    total_volume : float
        Volume of the unstructured mesh in total
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh as defined by the upper-right and
        lower-left coordinates.

    """

    _UNSUPPORTED_ELEM = -1
    _LINEAR_TET = 0
    _LINEAR_HEX = 1
    _VTK_TET = 10
    _VTK_HEX = 12

    def __init__(self, filename: PathLike, library: str | None = None,
                 mesh_id: int | None = None,
                 name: str = '', length_multiplier: float = 1.0,
                 options: str | None = None):
        super().__init__(mesh_id, name)
        self.filename = filename
        if library is None:
            extension = Path(self.filename).suffix.lower()
            if extension in {'.h5m', '.h5', '.vtk'}:
                library = 'moab'
            elif extension in {'.e', '.exo', '.ex2'}:
                library = 'libmesh'
            else:
                raise ValueError(
                    f"Cannot infer mesh library from filename {str(filename)!r}; "
                    "specify library='moab' or library='libmesh'.")
        self._volumes = None
        self._n_elements = None
        self._conectivity = None
        self._vertices = None
        self.library = library
        self.interface = 'native'
        self._output = False
        self.length_multiplier = length_multiplier
        self.options = options
        self._has_statepoint_data = False

    @property
    def filename(self):
        return self._filename

    @filename.setter
    def filename(self, filename):
        cv.check_type('Unstructured Mesh filename', filename, PathLike)
        self._filename = input_path(filename)

    @property
    def library(self):
        return self._library

    @library.setter
    def library(self, lib: str):
        cv.check_value('Unstructured mesh library', lib, ('moab', 'libmesh'))
        self._library = lib

    @property
    def interface(self):
        return self._interface

    @interface.setter
    def interface(self, interface: str):
        cv.check_value('Unstructured mesh interface', interface, ('native', 'xdg'))
        self._interface = interface

    @property
    def options(self) -> str | None:
        return self._options

    @options.setter
    def options(self, options: str | None):
        cv.check_type('options', options, (str, type(None)))
        self._options = options

    @property
    @require_statepoint_data
    def size(self):
        return self._size

    @size.setter
    def size(self, size: int):
        cv.check_type("Unstructured mesh size", size, Integral)
        self._size = size

    @property
    def output(self):
        return self._output

    @output.setter
    def output(self, val: bool):
        cv.check_type("Unstructured mesh output value", val, bool)
        self._output = val

    @property
    @require_statepoint_data
    def volumes(self):
        """Return Volumes for every mesh cell if
        populated by a StatePoint file

        Returns
        -------
        volumes : numpy.ndarray
            Volumes

        """
        return self._volumes

    @volumes.setter
    def volumes(self, volumes: Iterable[Real]):
        cv.check_type("Unstructured mesh volumes", volumes, Iterable, Real)
        self._volumes = volumes

    @property
    @require_statepoint_data
    def total_volume(self):
        return np.sum(self.volumes)

    @property
    @require_statepoint_data
    def vertices(self):
        return self._vertices

    @property
    @require_statepoint_data
    def connectivity(self):
        return self._connectivity

    @property
    @require_statepoint_data
    def element_types(self):
        return self._element_types

    @property
    @require_statepoint_data
    def centroids(self):
        return np.array([self.centroid(i) for i in range(self.n_elements)])

    @property
    @require_statepoint_data
    def n_elements(self):
        if self._n_elements is None:
            raise RuntimeError("No information about this mesh has "
                               "been loaded from a statepoint file.")
        return self._n_elements

    @n_elements.setter
    def n_elements(self, val: int):
        cv.check_type('Number of elements', val, Integral)
        self._n_elements = val

    @property
    def length_multiplier(self):
        return self._length_multiplier

    @length_multiplier.setter
    def length_multiplier(self, length_multiplier):
        cv.check_type("Unstructured mesh length multiplier",
                      length_multiplier,
                      Real)
        self._length_multiplier = length_multiplier

    @property
    def dimension(self):
        return (self.n_elements,)

    @property
    def n_dimension(self):
        return 3

    @property
    def axis_labels(self):
        return ('element_index',)

    @property
    @require_statepoint_data
    def indices(self):
        return [(i,) for i in range(self.n_elements)]

    @property
    def has_statepoint_data(self) -> bool:
        return self._has_statepoint_data

    def __repr__(self):
        string = super().__repr__()
        string += '{: <16}=\t{}\n'.format('\tFilename', self.filename)
        string += '{: <16}=\t{}\n'.format('\tMesh Library', self.library)
        string += '{: <16}=\t{}\n'.format('\tInterface', self.interface)
        if self.length_multiplier != 1.0:
            string += '{: <16}=\t{}\n'.format('\tLength multiplier',
                                              self.length_multiplier)
        if self.options is not None:
            string += '{: <16}=\t{}\n'.format('\tOptions', self.options)
        return string

    @property
    @require_statepoint_data
    def lower_left(self):
        return self.vertices.min(axis=0)

    @property
    @require_statepoint_data
    def upper_right(self):
        return self.vertices.max(axis=0)

    @require_statepoint_data
    def centroid(self, bin: int):
        """Return the vertex averaged centroid of an element

        Parameters
        ----------
        bin : int
            Bin ID for the returned centroid

        Returns
        -------
        numpy.ndarray
            x, y, z values of the element centroid

        """
        conn = self.connectivity[bin]
        # remove invalid connectivity values
        conn = conn[conn >= 0]
        coords = self.vertices[conn]
        return coords.mean(axis=0)

    def write_vtk_mesh(self, **kwargs):
        """Map data to unstructured VTK mesh elements.

        .. deprecated:: 0.13
          Use :func:`UnstructuredMesh.write_data_to_vtk` instead.

        Parameters
        ----------
        filename : str or pathlib.Path
            Name of the VTK file to write.
        datasets : dict
            Dictionary whose keys are the data labels
            and values are the data sets.
        volume_normalization : bool
            Whether or not to normalize the data by the
            volume of the mesh elements
        """
        warnings.warn(
            "The 'UnstructuredMesh.write_vtk_mesh' method has been renamed "
            "to 'write_data_to_vtk' and will be removed in a future version "
            " of OpenMC.",
            FutureWarning,
        )
        self.write_data_to_vtk(**kwargs)

    def write_data_to_vtk(
        self,
        filename: PathLike | None = None,
        datasets: dict | None = None,
        volume_normalization: bool = True,
        coordinate_scale: float = 1.0,
    ):
        """Map data to unstructured VTK mesh elements.

        If filename is None, then a filename will be generated based on the mesh
        ID, and exported to VTK format.

        Parameters
        ----------
        filename : str or pathlib.Path
            Name of the VTK file to write. If the filename ends in '.vtkhdf'
            then a VTKHDF format file will be written. If the filename ends in
            '.vtu' then a binary VTU format file will be written. If the
            filename ends in '.vtk' then a legacy VTK file will be written.
        datasets : dict
            Dictionary whose keys are the data labels and values are numpy
            appropriately sized arrays of the data
        volume_normalization : bool
            Whether or not to normalize the data by the volume of the mesh
            elements
        coordinate_scale : float, optional
            Factor that the mesh coordinates are multiplied by when written
            (e.g., 0.01 would write the mesh coordinates in meters).

            .. versionadded:: 0.16.1
        """
        cv.check_type('coordinate_scale', coordinate_scale, Real)
        if coordinate_scale <= 0.0:
            raise ValueError("coordinate_scale must be positive.")

        if Path(filename).suffix == ".vtkhdf":

            self._write_data_to_vtk_hdf5_format(
                filename=filename,
                datasets=datasets,
                volume_normalization=volume_normalization,
                coordinate_scale=coordinate_scale,
            )

        elif Path(filename).suffix == ".vtk" or Path(filename).suffix == ".vtu":

            self._write_data_to_vtk_ascii_format(
                filename=filename,
                datasets=datasets,
                volume_normalization=volume_normalization,
                coordinate_scale=coordinate_scale,
            )

        else:
            raise ValueError(
                "Unsupported file extension, The filename must end with "
                "'.vtkhdf', '.vtu' or '.vtk'"
            )

    def _write_data_to_vtk_ascii_format(
        self,
        filename: PathLike | None = None,
        datasets: dict | None = None,
        volume_normalization: bool = True,
        coordinate_scale: float = 1.0,
    ):
        from vtkmodules.util import numpy_support
        from vtkmodules import vtkCommonCore
        from vtkmodules import vtkCommonDataModel
        from vtkmodules import vtkIOLegacy
        from vtkmodules import vtkIOXML

        if self.connectivity is None or self.vertices is None:
            raise RuntimeError("This mesh has not been loaded from a statepoint file.")

        if filename is None:
            filename = f"mesh_{self.id}.vtk"

        if Path(filename).suffix == ".vtk":
            writer = vtkIOLegacy.vtkUnstructuredGridWriter()

        elif Path(filename).suffix == ".vtu":
            writer = vtkIOXML.vtkXMLUnstructuredGridWriter()
            writer.SetCompressorTypeToZLib()
            writer.SetDataModeToBinary()

        writer.SetFileName(str(filename))

        grid = vtkCommonDataModel.vtkUnstructuredGrid()

        points = vtkCommonCore.vtkPoints()
        vertices = self.vertices
        if coordinate_scale != 1.0:
            vertices = vertices * coordinate_scale
        points.SetData(numpy_support.numpy_to_vtk(vertices))
        grid.SetPoints(points)

        n_skipped = 0
        for elem_type, conn in zip(self.element_types, self.connectivity):
            if elem_type == self._LINEAR_TET:
                elem = vtkCommonDataModel.vtkTetra()
            elif elem_type == self._LINEAR_HEX:
                elem = vtkCommonDataModel.vtkHexahedron()
            elif elem_type == self._UNSUPPORTED_ELEM:
                n_skipped += 1
                continue
            else:
                raise RuntimeError(
                    f"Invalid element type {elem_type} found in mesh {self.id}"
                )

            for i, c in enumerate(conn):
                if c == -1:
                    break
                elem.GetPointIds().SetId(i, c)

            grid.InsertNextCell(elem.GetCellType(), elem.GetPointIds())

        if n_skipped > 0:
            warnings.warn(
                f"{n_skipped} elements were not written because "
                "they are not of type linear tet/hex"
            )

        # check that datasets are the correct size
        datasets_out = []
        if datasets is not None:
            for name, data in datasets.items():
                if data.shape != self.dimension:
                    raise ValueError(
                        f'Cannot apply dataset "{name}" with '
                        f"shape {data.shape} to mesh {self.id} "
                        f"with dimensions {self.dimension}"
                    )

            if volume_normalization:
                # normalize copies so that the caller's arrays are unchanged
                normalized = {}
                for name, data in datasets.items():
                    if np.issubdtype(data.dtype, np.integer):
                        warnings.warn(
                            f'Integer data set "{name}" will '
                            "not be volume-normalized."
                        )
                        normalized[name] = data
                    else:
                        normalized[name] = data / self.volumes
                datasets = normalized

            # add data to the mesh
            for name, data in datasets.items():
                datasets_out.append(data)
                arr = vtkCommonCore.vtkDoubleArray()
                arr.SetName(name)
                arr.SetNumberOfTuples(data.size)

                for i in range(data.size):
                    arr.SetTuple1(i, data.flat[i])
                grid.GetCellData().AddArray(arr)

        writer.SetInputData(grid)

        writer.Write()

    def _write_data_to_vtk_hdf5_format(
        self,
        filename: PathLike | None = None,
        datasets: dict | None = None,
        volume_normalization: bool = True,
        coordinate_scale: float = 1.0,
    ):
        """Write UnstructuredMesh as VTK-HDF5 UnstructuredGrid format.

        Supports linear tetrahedra and linear hexahedra elements.
        """
        datasets = {} if datasets is None else datasets

        # This writer supports linear tetrahedra and linear hexahedra elements
        conn_list = []           # flattened connectivity ids
        cell_sizes = []          # number of points per cell
        vtk_types = []           # VTK cell types per cell (uint8)
        n_skipped = 0

        for conn, etype in zip(self.connectivity, self.element_types):
            if etype == self._LINEAR_TET:
                ids = conn[:4]
                vtk_types.append(self._VTK_TET)
            elif etype == self._LINEAR_HEX:
                ids = conn[:8]
                vtk_types.append(self._VTK_HEX)
            elif etype == self._UNSUPPORTED_ELEM:
                n_skipped += 1
                continue
            else:
                raise RuntimeError(
                    f"Invalid element type {etype} found in mesh {self.id}"
                )
            conn_list.extend(ids.tolist())
            cell_sizes.append(len(ids))

        if n_skipped > 0:
            warnings.warn(
                f"{n_skipped} elements were not written because "
                "they are not of type linear tet/hex"
            )

        connectivity = np.asarray(conn_list, dtype=np.int64)

        # Offsets must be length (numCells + 1) with a leading 0 and
        # cumulative end-indices thereafter, per VTK's layout
        cell_sizes_arr = np.asarray(cell_sizes, dtype=np.int64)
        offsets = np.zeros(cell_sizes_arr.size + 1, dtype=np.int64)
        np.cumsum(cell_sizes_arr, out=offsets[1:])

        for name, data in datasets.items():
            if data.shape != self.dimension:
                raise ValueError(
                    f'Cannot apply dataset "{name}" with '
                    f"shape {data.shape} to mesh {self.id} "
                    f"with dimensions {self.dimension}"
                )

        with h5py.File(filename, "w") as f:

            root = f.create_group("VTKHDF")
            root.attrs["Version"] = _VTKHDF_VERSION
            _write_vtkhdf_type(root, "UnstructuredGrid")

            # Create HDF5 file structure compliant with VTKHDF UnstructuredGrid
            n_points = int(len(self.vertices))
            n_cells = int(len(cell_sizes))
            n_conn_ids = int(len(connectivity))

            root.create_dataset("NumberOfPoints", data=(n_points,), dtype="i8")
            root.create_dataset("NumberOfCells", data=(n_cells,), dtype="i8")
            root.create_dataset("NumberOfConnectivityIds", data=(n_conn_ids,), dtype="i8")
            points = self.vertices.astype(np.float64, copy=False)
            if coordinate_scale != 1.0:
                points = points * coordinate_scale
            root.create_dataset("Points", data=points, dtype="f8")
            root.create_dataset("Types", data=np.asarray(vtk_types, dtype=np.uint8), dtype="uint8")
            root.create_dataset("Offsets", data=offsets.astype("i8"), dtype="i8")
            root.create_dataset("Connectivity", data=connectivity.astype("i8"), dtype="i8")

            cell_data_group = root.create_group("CellData")

            for name, data in datasets.items():
                data = np.asarray(data, dtype="float64")
                if volume_normalization:
                    # divide out of place so that the caller's array is
                    # unchanged
                    data = data / self.volumes
                cell_data_group.create_dataset(
                    name, data=data, dtype="float64", chunks=True
                )

    @classmethod
    def from_hdf5(cls, group: h5py.Group, mesh_id: int, name: str):
        filename = group["filename"][()].decode() if "filename" in group else ""
        library = group["library"][()].decode()

        kwargs = {'filename': filename,
                  'library': library,
                  'mesh_id': mesh_id,
                  'name': name}

        if "options" in group.attrs:
            kwargs['options'] = group.attrs['options'].decode()

        mesh = cls(**kwargs)

        if "interface" in group:
            mesh.interface = group["interface"][()].decode()

        mesh._has_statepoint_data = True
        vol_data = group["volumes"][()]
        mesh.volumes = np.reshape(vol_data, (vol_data.shape[0],))
        mesh.n_elements = mesh.volumes.size

        vertices = group["vertices"][()]
        mesh._vertices = vertices.reshape((-1, 3))
        connectivity = group["connectivity"][()]
        mesh._connectivity = connectivity.reshape((-1, 8))
        mesh._element_types = group["element_types"][()]

        if "length_multiplier" in group:
            mesh.length_multiplier = group["length_multiplier"][()]

        return mesh

    def to_xml_element(self):
        """Return XML representation of the mesh

        Returns
        -------
        element : lxml.etree._Element
            XML element containing mesh data

        """

        element = super().to_xml_element()
        element.set("type", "unstructured")

        element.set("library", self._library)
        if self.options is not None:
            element.set("options", self.options)
        subelement = ET.SubElement(element, "filename")
        subelement.text = str(self.filename)

        if self.interface != 'native':
            element.set("interface", self.interface)

        if self._length_multiplier != 1.0:
            element.set("length_multiplier", str(self.length_multiplier))

        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate unstructured mesh object from XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.UnstructuredMesh
            UnstructuredMesh generated from an XML element
        """
        mesh_id = int(get_text(elem, 'id'))
        filename = get_text(elem, 'filename')
        library = get_text(elem, 'library')
        length_multiplier = float(get_text(elem, 'length_multiplier', 1.0))
        options = get_text(elem, "options")
        out = cls(filename, library, mesh_id, '', length_multiplier, options)
        interface = get_text(elem, "interface")
        if interface is not None:
            out.interface = interface
        return out

class AngularMesh(MeshBase):
    """Base class for angular meshes of the unit sphere.

    Parameters
    ----------
    mesh_id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh

    Attributes
    ----------
    id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh
    lower_left : Iterable of float
        The lower-left coordinates ([-1.0, -1.0, -1.0] for the unit sphere)
    upper_right : Iterable of float
        The upper-right coordinates ([1.0, 1.0, 1.0] for the unit sphere)
    bounding_box : openmc.BoundingBox
        Axis-aligned bounding box of the mesh as defined by the upper-right and
        lower-left coordinates.
    indices : Iterable of tuple
        An iterable of mesh indices for each mesh element, e.g. [(1, 1, 1), (2, 1, 1), ...]
    n_elements : int
        Number of elements in the mesh

    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

    @property
    @abstractmethod
    def dimension(self):
        pass

    @property
    @abstractmethod
    def n_dimension(self):
        pass

    @property
    @abstractmethod
    def axis_labels(self):
        """tuple of str : Names of the mesh axes, one per dimension."""
        pass

    @property
    def n_elements(self):
        pass
    
    # override non-applicable methods of MeshBase
    def get_homogenized_materials(self, *args, **kwargs):
        raise NotImplementedError(
            "Material attributes are not available for angular meshes.")

    def material_volumes(self, *args, **kwargs):
        raise NotImplementedError(
            "Material attributes are not available for angular meshes.")

class UnitSpherePointset(AngularMesh):
    """Set of points on the unit sphere. Used for mesh-based angular flux 
    tallying based on a Voronoi diagram generated from the pointset.

    Parameters
    ----------
    points : iterable of float
        Unit-vector endpoints constituting the mesh. Must be either a numpy 
        array or a nested list and have shape (N,3), where each row provides
        the [x, y, z] components of one such vector. Duplicate points within 
        a distance of 1e-4 of another point are removed.
    mesh_id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh

    Attributes
    ----------
    id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh
    points : numpy array of float
        Array storing the direction vectors constituting the mesh.
    """
    # Points closer together than this distance are treated as duplicates
    _DUPLICATE_TOLERANCE = 1e-4

    def __init__(
            self, 
            points, 
            mesh_id: int | None = None,
            name: str = '',
        ):
        super().__init__(mesh_id, name)
        self.points = points

    @property
    def points(self):
        return self._points
    
    @points.setter
    def points(self, pts):
        pts = np.asarray(pts, dtype=float)
        if pts.ndim != 2 or pts.shape[1] != 3:
            raise ValueError(
                "Unit vector array for UnitSpherePointset must have shape (N,3).")
        if not np.allclose(np.linalg.norm(pts, axis=1), 1.0):
            raise ValueError(
                "Every vector in UnitSpherePointset must have unit length.")

        # Remove duplicates
        from scipy.spatial import cKDTree
        tol = self._DUPLICATE_TOLERANCE
        pairs = cKDTree(pts).query_pairs(tol, output_type='ndarray')
        keep = np.ones(len(pts), dtype=bool)
        # Pairs are (i, j) with i < j. A point is removed only if it repeats a 
        # "kept" point.
        for i, j in pairs[np.lexsort((pairs[:, 0], pairs[:, 1]))]:
            if keep[i]:
                keep[j] = False
        n_removed = len(pts) - np.count_nonzero(keep)
        if n_removed > 0:
            warnings.warn(
                f"Removed {n_removed} point(s) from UnitSpherePointset that "
                f"lie within a distance of {tol} of an earlier point.")
            pts = pts[keep]

        self._points = pts

    @property
    def n_elements(self):
        return len(self.points)
    
    @property
    def dimension(self):
        return (self.n_elements,)

    @property
    def n_dimension(self):
        return 2
    
    @property
    def lower_left(self):
        return np.array((-1., -1., -1.))
    
    @property
    def upper_right(self):
        return np.array((1., 1., 1.))
    
    @property
    def axis_labels(self):
        return ('element_index',)
    
    @property
    def indices(self):
        return [(i,) for i in range(self.n_elements)]
    
    @classmethod
    def from_hdf5(cls, group: h5py.Group, mesh_id: int, name: str):
        points = np.asarray(group['points'][()])
        n = points.size // 3
        points = points.reshape(n, 3)

        return cls(points, mesh_id=mesh_id, name=name)

    def to_xml_element(self):
        """Return XML representation of the mesh

        Returns
        -------
        element : lxml.etree._Element
            XML element containing mesh data

        """
        element = super().to_xml_element()
        element.set("type", "angular_pointset")

        # flatten to a (3*N,) array
        pts = self.points.flatten()

        subelement = ET.SubElement(element, "points")
        subelement.text = ' '.join(map(str, pts))

        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate a unit sphere pointset from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.UnitSpherePointset
            Unit-sphere pointset object

        """
        mesh_id = int(get_text(elem, 'id'))

        points = np.array(get_elem_list(elem, "points", float))
        n = points.size // 3
        points = points.reshape(n, 3)

        return cls(points, mesh_id=mesh_id)
    
class SphericalTriangle:
    '''
    Primitive class storing information about a triangle defined by three 
    points on the surface of the unit sphere. Used to construct MeshAngular 
    distributions.

    On the unit sphere, the (surface) area of a spherical triangle is equal to 
    its "spherical excess." For a triangle with dihedral angles alpha, beta, 
    and gamma, the spherical excess is: 

        E = alpha + beta + gamma - pi
    
    Citation: Van Oosterom, A; Strackee, J (1983), "The Solid Angle of a Plane 
    Triangle". IEEE Transactions on Biomedical Engineering, BME-30 (2): 
    125–126. doi:10.1109/TBME.1983.325207

    Parameters
    ----------
    vertices : iterable of float
        Unit-vector vertices of the triangle. Must be either a numpy 
        array or a nested list and have shape (3,3), where each row provides 
        the [x, y, z] components of one such vector. The vertices must be
        ordered counterclockwise as viewed from outside the unit sphere,
        such that a . (b x c) > 0 for rows a, b, and c, so that mesh cell 
        areas appear nonnegative.
    area : float, optional
        Surface area of the triangle, equal to the solid angle it subtends 
        with respect to the origin. Will be automatically calculated if not 
        provided.

    Attributes
    ---------- 
    vertices : numpy array of shape (3, 3)
        Array wherein each row stores the coordinates of one of the 3 corners 
        of the triangle
    area : float
        Area of the triangle
    '''
    def __init__(
            self, 
            vertices, 
            area=None
        ):
        self.vertices = vertices

        if area is None:
            area = _spherical_triangle_area(*self.vertices)
            if area <= 0.0:
                raise ValueError(
                    "SphericalTriangle vertices must be ordered "
                    "counterclockwise as viewed from outside the unit sphere, "
                    "i.e., such that a . (b x c) > 0.")

        self.area = area

    @property
    def vertices(self):
        return self._vertices

    @vertices.setter
    def vertices(self, pointset):
        cv.check_type("angular mesh vertices", pointset, Iterable)
        pointset = np.asarray(pointset, dtype=float)
        if pointset.shape != (3, 3):
            raise ValueError(
                "Vertex array for SphericalTriangle must have shape (3,3).")
        self._vertices = pointset

    @property
    def area(self):
        return self._area

    @area.setter
    def area(self, a):
        cv.check_type("SphericalTriangle area", a, Real)
        cv.check_greater_than("SphericalTriangle area", a, 0.0)
        self._area = a

    def centroid(self):
        """Return centroid of SphericalTriangle."""
        centroid = self.vertices.mean(axis=0)
        return centroid / np.linalg.norm(centroid)

class UnitSphereTriangularMesh(AngularMesh):
    """Basic triangular mesh of the surface of the unit sphere. Used to 
    construct MeshAngular distributions.

    Parameters
    ----------
    triangles : iterable of SphericalTriangle
        Triangular mesh cells on the unit sphere
    mesh_id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh

    Attributes
    ----------
    id : int
        Unique identifier for the mesh
    name : str
        Name of the mesh
    triangles : numpy array of SphericalTriangle
        Triangular mesh cells on the unit sphere
    """
    def __init__(
            self, 
            triangles, 
            mesh_id: int | None = None,
            name: str = '',
        ):
        super().__init__(mesh_id, name)
        self.triangles = triangles

    @property
    def triangles(self):
        return self._triangles
    
    @triangles.setter
    def triangles(self, tris):
        cv.check_type("angular mesh cells", tris, Iterable, SphericalTriangle)
        tris = np.asarray(tris).flatten()
        # Check that the set is at least large enough to tile the unit sphere
        cv.check_greater_than("angular mesh size", len(tris), 4, True)
        self._triangles = tris

    @property
    def n_elements(self):
        return len(self.triangles)
    
    @property
    def dimension(self):
        return (self.n_elements,)

    @property
    def n_dimension(self):
        return 2
    
    @property
    def lower_left(self):
        return np.array((-1., -1., -1.))
    
    @property
    def upper_right(self):
        return np.array((1., 1., 1.))
    
    @property
    def axis_labels(self):
        return ('element_index',)
    
    @property
    def indices(self):
        return [(i,) for i in range(self.n_elements)]
    
    @property
    def centroids(self):
        return np.array([tri.centroid() for tri in self.triangles])
    
    @property
    def vertices(self):
        """Return all unique vertices of the mesh in one (N,3) array."""
        verts = np.concatenate([tri.vertices for tri in self.triangles], axis=0)
        verts = np.unique(verts, axis=0)
        return verts

    @property
    def volumes(self):
        """Area of each SphericalTriangle in the mesh."""
        return np.array([tri.area for tri in self.triangles])
    
    def sample_element(self, element_idx, seed=None):
        """Sample a direction uniformly from within a given SphericalTriangle 
        in the mesh.

        Uses the sampling algorithm of J. Arvo, "Stratified Sampling of
        Spherical Triangles," Proceedings of the 22nd Annual Conference on
        Computer Graphics and Interactive Techniques (SIGGRAPH '95),
        pp. 437-438 (1995).

        Parameters
        ----------
        element_idx : int
            Index of the triangular mesh element to sample from.
        seed : int or None
            Initial random number seed.

        Returns
        -------
        numpy.ndarray
            Sampled direction in Cartesian coordinates.

        """
        rng = np.random.RandomState(seed)
        tri = self.triangles[element_idx]
        # Step 0: compute deterministic quantities:
        # the cosine of the arclength c (from A to B),
        # the (normalized) component of C orthogonal to A,
        # and dihedral angle alpha (& sines/cosines)
        A = np.array(tri.vertices[0])
        B = np.array(tri.vertices[1])
        C = np.array(tri.vertices[2])

        cos_c_arc = np.dot(A, B) # used later
        c_orth_a = C - np.dot(C, A)*A
        c_orth_a /= np.linalg.norm(c_orth_a) # used later
        
        # alpha is the interior angle at vertex A. Arvo's thesis
        # ("Analytic Methods for Simulated Light Transport," Yale, 1995,
        # algorithm DefineTriangle, p. 125) computes it from B x A, which 
        # yields pi - alpha and makes the samples nonuniform (or fall outside 
        # the triangle when alpha > 90 degrees). The SIGGRAPH '95 paper does 
        # not reference this step.
        n_AB = np.cross(A, B)
        n_AB /= np.linalg.norm(n_AB)
        n_AC = np.cross(A, C)
        n_AC /= np.linalg.norm(n_AC)

        cos_a = np.clip(np.dot(n_AB, n_AC), -1.0, 1.0) # used later
        alpha = np.acos(cos_a) # used later
        sin_a = np.sin(alpha) # used later

        # Find area of subtriangle
        sub_area = rng.uniform(0., 1.0, 1)*tri.area

        # Save the sine and cosine of the angle (A-hat) - alpha
        s = np.sin(sub_area - alpha)
        t = np.cos(sub_area - alpha)

        # Compute the pair (u,v) that determines beta-hat
        u = t - cos_a
        v = s + sin_a*cos_c_arc

        # Let q be the cosine of the new edge length b-hat
        numer = (v*t - u*s)*cos_a - v
        denom = (v*s + u*t)*sin_a
        q = np.clip(numer/denom, -1.0, 1.0)

        # Compute the third vertex of the subtriangle
        C_hat = q*A + np.sqrt(1 - q**2)*c_orth_a

        # Use the other random variable to select cos(theta)
        z = 1 - rng.uniform(0., 1.0, 1)*(1 - np.dot(C_hat, B))
        z = np.clip(z, -1.0, 1.0)

        # Construct corresponding point on the sphere
        c_hat_orth_b = C_hat - np.dot(C_hat, B)*B
        c_hat_orth_b /= np.linalg.norm(c_hat_orth_b)

        P = z*B + np.sqrt(1 - z**2)*c_hat_orth_b
        
        # error-check: make sure P is a unit vector
        mag_p = np.linalg.norm(P)
        if np.abs(mag_p - 1.0) > 1e-14:
            warnings.warn(
                f"Sampled direction was not a unit vector (magnitude {mag_p}) "
                "and has been renormalized.")
            P /= mag_p
        
        return P
    
    @classmethod
    def from_hdf5(cls, group: h5py.Group, mesh_id: int, name: str):
        tri_verts = np.asarray(group['vertices'][()])
        areas = np.asarray(group['areas'][()])
        n = len(areas)
        tri_verts = tri_verts.reshape(n, 3, 3)

        triangles = [
            SphericalTriangle(tri_verts[i], area=float(areas[i]))
            for i in range(n)
        ]

        return cls(triangles, mesh_id=mesh_id, name=name)

    def to_xml_element(self):
        """Return XML representation of the mesh

        Returns
        -------
        element : lxml.etree._Element
            XML element containing mesh data

        """
        element = super().to_xml_element()
        element.set("type", "angular_triangular")

        # Flatten to a (3*N, 3) array
        all_vertices = np.concatenate(
            [tri.vertices for tri in self.triangles], axis=0)

        subelement = ET.SubElement(element, "vertices")
        subelement.text = ' '.join(map(str, all_vertices.flatten()))

        subelement = ET.SubElement(element, "areas")
        subelement.text = ' '.join(str(tri.area) for tri in self.triangles)

        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate an angular mesh from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.AngularMesh
            Angular mesh object

        """
        mesh_id = int(get_text(elem, 'id'))

        flat_vertices = np.array(get_elem_list(elem, "vertices", float))
        areas = get_elem_list(elem, "areas", float)

        n = flat_vertices.size // 9
        tri_vertices = flat_vertices.reshape(n, 3, 3)

        triangles = [
            SphericalTriangle(tri_vertices[i], area=areas[i])
            for i in range(n)
        ]

        return cls(triangles, mesh_id=mesh_id)
    
def _spherical_triangle_area(a, b, c):
    num = np.dot(a, np.cross(b, c))
    denom = 1 + np.dot(a, b) + np.dot(b, c) + np.dot(c, a)
    return 2 * np.arctan2(num, denom)

def _signed_area_2d(pts):
    # shoelace formula for polygon area, positive for CCW vertex orientation
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)

def _delaunay_triangulate_convex_2d(points_2d):
    """Perform a Delaunay triangulation of the vertices of a polygon (in 
    CCW order) via edge flipping.

    Begin by calculating the fan triangulation from vertex 0, then 
    flip any edge that violates the condition that no other vertex 
    may be inside the circumcircle of a given triangle. Returns a list of 
    index triples into points_2d.
    """
    n = len(points_2d)
    if n == 3:
        return [(0, 1, 2)]

    triangles = [[0, i, i + 1] for i in range(1, n - 1)]

    def shared_edge(t1, t2):
        shared = [v for v in t1 if v in t2]
        return tuple(shared) if len(shared) == 2 else None

    max_sweeps = n * n
    for _ in range(max_sweeps):
        changed = False
        for ai in range(len(triangles)):
            for bi in range(ai + 1, len(triangles)):
                t_a, t_b = triangles[ai], triangles[bi]
                edge = shared_edge(t_a, t_b)
                if edge is None:
                    continue
                u, v = edge
                opp_a = [p for p in t_a if p not in edge][0]
                opp_b = [p for p in t_b if p not in edge][0]

                pu, pv = points_2d[u], points_2d[v]
                po_a, po_b = points_2d[opp_a], points_2d[opp_b]

                # Orient (pu, pv, po_a) CCW before the in-circle test
                if _signed_area_2d(np.array([pu, pv, po_a])) < 0:
                    pu, pv = pv, pu
                    u, v = v, u

                # Test whether point po_b lies inside the circumcircle of
                # triangle pu-pv-po_a
                ax, ay = pu[0] - po_b[0], pu[1] - po_b[1]
                bx, by = pv[0] - po_b[0], pv[1] - po_b[1]
                cx, cy = po_a[0] - po_b[0], po_a[1] - po_b[1]
                det = (
                    (ax * ax + ay * ay) * (bx * cy - cx * by)
                    - (bx * bx + by * by) * (ax * cy - cx * ay)
                    + (cx * cx + cy * cy) * (ax * by - bx * ay)
                )
                if det <= 1e-12:
                    continue

                # flip the shared edge u-v for opp_a-opp_b
                new_t1 = [opp_a, opp_b, u]
                new_t2 = [opp_a, opp_b, v]
                if _signed_area_2d(
                        np.array([points_2d[i] for i in new_t1])) < 0:
                    new_t1 = new_t1[::-1]
                if _signed_area_2d(
                        np.array([points_2d[i] for i in new_t2])) < 0:
                    new_t2 = new_t2[::-1]
                triangles[ai] = new_t1
                triangles[bi] = new_t2
                changed = True

        if not changed:
            break

    return [tuple(t) for t in triangles]


def _ear_clip_2d(points_2d):
    """Perform an ear-clipping triangulation of a simple polygon given its
    vertices in CCW order. Returns a list of index triples into points_2d.

    Falls back to fan triangulation from vertex 0 for any vertices left over if 
    no ear can be found, in case of a degeneracy (e.g. points nearly collinear 
    on a great-circle arc).
    """
    n = len(points_2d)
    indices = list(range(n))
    triangles = []

    while len(indices) > 3:
        m = len(indices)
        ear_found = False
        for ii in range(m):
            i_prev = indices[(ii - 1) % m]
            i_curr = indices[ii]
            i_next = indices[(ii + 1) % m]
            a, b, c = points_2d[i_prev], points_2d[i_curr], points_2d[i_next]

            cross = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
            if not cross > 0:
                continue

            # Make sure there are no other polygon vertices inside the
            # candidate triangle
            occupied = False
            for k in indices:
                if k in (i_prev, i_curr, i_next):
                    continue

                def _sign(p1, p2, p3):
                    return (p1[0] - p3[0]) * (p2[1] - p3[1]) - (p2[0] - p3[0]) * (p1[1] - p3[1])
            
                d1 = _sign(points_2d[k], a, b)
                d2 = _sign(points_2d[k], b, c)
                d3 = _sign(points_2d[k], c, a)
                has_neg = (d1 < 0) or (d2 < 0) or (d3 < 0)
                has_pos = (d1 > 0) or (d2 > 0) or (d3 > 0)
                
                # determine if point p lies inside (or on the boundary of)
                # triangle abc, assuming a, b, c are given in CCW order
                if not (has_neg and has_pos):
                    occupied = True
                    break
            if occupied:
                continue

            triangles.append((i_prev, i_curr, i_next))
            indices.pop(ii)
            ear_found = True
            break

        if not ear_found:
            # fall back to fan triangulation of remaining polygon
            for ii in range(1, len(indices) - 1):
                triangles.append((indices[0], indices[ii], indices[ii + 1]))
            indices = []
            break

    if len(indices) == 3:
        triangles.append(tuple(indices))

    return triangles

def triangulate_unit_sphere_mesh(mesh, data=None, broadcast_data=None, method='delaunay'):
    """Convert a UnitSpherePointset to a UnitSphereTriangularMesh.

    This function takes a UnitSpherePointset, as well as optional dataset(s)
    defined on said mesh, and converts it to a triangular mesh of the unit 
    sphere by performing a Delaunay, ear-clipping, or star triangulation of 
    the Voronoi cells generated by the UnitSpherePointset. 

    By default, a Delaunay triangulation of the vertices of each region in 
    the spherical Voronoi diagram is performed. The ear-clipping and star 
    triangulation algorithms may be selected instead for faster execution, but 
    do not offer the same optimization of triangle shape for sampling. Star 
    triangulation additionally produces m triangles from a Voronoi cell with m 
    vertices, while Delaunay and ear-clipping algorithms yield (m-2) triangles.
    
    Two different methods are also provided for redistributing scalar data onto 
    the triangulated mesh:

    - Data provided in the `data` field is treated as extensive 
      (e.g. a probability mass or reaction rate): new values are computed 
      based on each new mesh cell's area fraction of the original Voronoi 
      cell, so that summing the new values over all triangles belonging to a 
      given original point reproduces that point's original value.
    - `broadcast_data` is treated as intensive: each triangle within a 
      subdivided Voronoi cell inherits the parent point's value, unchanged.

    Both `data` and `broadcast_data` must have as their leading axis the 
    dimension which indexes along the pointset (i.e., being of size N); any 
    trailing axes are carried through unchanged.

    Parameters
    ----------
    mesh : UnitSpherePointset
        Pointset mesh of N points
    data : numpy.ndarray, optional
        Extensive per-point data of shape (N, ...) to redistribute
        proportionally to area.
    broadcast_data : numpy.ndarray, optional
        Intensive per-point data of shape (N, ...) to copy unchanged onto
        every new triangle belonging to its parent point.
    method : {'delaunay', 'ear clipping', 'star'}
        Method by which to perform the triangulation of the Voronoi region
        about each point.

    Returns
    -------
    new_mesh : UnitSphereTriangularMesh
        Angular mesh of M SphericalTriangle cells
    new_data : (M, ...) ndarray of float
        Only returned if `data` was provided.
    new_broadcast_data : (M, ...) ndarray of float
        Only returned if `broadcast_data` was provided.
    """
    cv.check_type("mesh for triangulation", mesh, UnitSpherePointset)
    n_points = len(mesh.points)

    if data is not None:
        data = np.asarray(data)
        if data.shape[0] != n_points:
            raise ValueError(
                f"First dimension of data array ({data.shape[0]}) does not "
                f"match number of points in UnitSpherePointset for "
                f"triangulation (expected {n_points})"
            )
        new_data = []

    if broadcast_data is not None:
        broadcast_data = np.asarray(broadcast_data)
        if broadcast_data.shape[0] != n_points:
            raise ValueError(
                f"First dimension of broadcast_data array "
                f"({broadcast_data.shape[0]}) does not match number of "
                f"points in UnitSpherePointset for triangulation "
                f"(expected {n_points})"
            )
        new_broadcast_data = []

    sv = SphericalVoronoi(mesh.points)
    sv.sort_vertices_of_regions()

    faces = []

    for pole_index, region in enumerate(sv.regions):

        pole = mesh.points[pole_index]
        verts = sv.vertices[region]
        _, unique_idx = np.unique(np.round(verts, decimals=10), axis=0,
                                   return_index=True)
        verts = verts[np.sort(unique_idx)]

        n = len(verts)

        ref = verts[0] - np.dot(pole, verts[0]) * pole
        ref_norm = np.linalg.norm(ref)
        if ref_norm < 1e-10:
            # verts[0] happens to be (nearly) parallel to pole; fall back
            # to a different, guaranteed non-parallel reference vector
            fallback = (np.array([1.0, 0.0, 0.0]) if abs(pole[0]) < 0.9
                        else np.array([0.0, 1.0, 0.0]))
            ref = fallback - np.dot(pole, fallback) * pole
            ref_norm = np.linalg.norm(ref)
        ref /= ref_norm
        # Second basis vector in the plane normal to the pole, used for 
        # Delaunay and ear-clipping triangulation
        perp = np.cross(pole, ref)

        angles = np.empty(n)
        coords_2d = np.empty((n, 2)) # vertex coordinates for ear-clipping
        for i in range(n):
            v = verts[i] - np.dot(pole, verts[i]) * pole
            v_norm = np.linalg.norm(v)
            if v_norm > 1e-10:
                v = v / v_norm
            cos_a = np.clip(np.dot(ref, v), -1.0, 1.0)
            sin_a = np.dot(pole, np.cross(ref, v))
            angles[i] = np.arctan2(sin_a, cos_a)
            coords_2d[i] = (np.dot(ref, v), np.dot(perp, v))

        order = np.argsort(angles)			  
        verts = verts[order]
        coords_2d = coords_2d[order]

        # Get areas corresponding to a star (centroid-fan) triangulation of 
        # the region and use them to determine correct vertex winding
        def _fan_areas(verts):
            areas = np.empty(n)
            for i in range(n):
                v1 = verts[i]
                v2 = verts[(i + 1) % n]
                areas[i] = _spherical_triangle_area(pole, v1, v2)
                                                                                
            return areas

        areas = _fan_areas(verts)

        # The sort above gives a consistent winding linking all triangles 
        # but not the overall rotational sense of the winding. Check sign and 
        # flip if needed.
        if areas.sum() < 0:
            verts = verts[::-1]
            coords_2d = coords_2d[::-1]
            areas = _fan_areas(verts)

        total_area = areas.sum()

        if method == 'star':
            for i in range(n):
                v1 = verts[i]
                v2 = verts[(i + 1) % n]
                faces.append(SphericalTriangle(
                    vertices=np.stack((pole, v1, v2)), area=areas[i]))
                if data is not None:
                    new_data.append(data[pole_index] * areas[i] / total_area)
                if broadcast_data is not None:
                    new_broadcast_data.append(broadcast_data[pole_index])
        else:
            if method == 'delaunay':
                # Use stereographic projection about the pole to get 
                # coordinates for edge flipping
                stereo_2d = (np.column_stack((verts @ ref, verts @ perp))
                             / (1.0 + verts @ pole)[:, None])
                triangles = _delaunay_triangulate_convex_2d(stereo_2d)
            elif method == 'ear clipping':
                triangles = _ear_clip_2d(coords_2d)
            else:
                raise ValueError(
                    f"{method} is not a recognized triangulation method (must be "
                    f"one of ''delaunay'',''star'' or ''ear clipping'').")
            tri_areas = np.array([
                _spherical_triangle_area(verts[i], verts[j], verts[k])
                for i, j, k in triangles
            ])
            # Near-degenerate triangles (nearly all points on same great-circle
            # arc) may give small, negative areas and may break the sampling
            # algorithm, so we neglect them
            tri_areas = np.clip(tri_areas, 0.0, None)
            tri_total = tri_areas.sum()
            # Rescale to match total area we calculated earlier
            if tri_total > 0:
                tri_areas *= total_area / tri_total

            for (i, j, k), area in zip(triangles, tri_areas):
                faces.append(SphericalTriangle(
                    vertices=np.stack((verts[i], verts[j], verts[k])),
                    area=area))
                if data is not None:
                    new_data.append(data[pole_index] * area / total_area)
                if broadcast_data is not None:
                    new_broadcast_data.append(broadcast_data[pole_index])
    
    new_mesh = UnitSphereTriangularMesh(faces)

    results = [new_mesh]
    if data is not None:
        results.append(np.asarray(new_data))
    if broadcast_data is not None:
        results.append(np.asarray(new_broadcast_data))

    return tuple(results) if len(results) > 1 else new_mesh


def _read_meshes(elem):
    """Generate dictionary of meshes from a given XML node

    Parameters
    ----------
    elem : lxml.etree._Element
        XML element

    Returns
    -------
    dict
        A dictionary with mesh IDs as keys and openmc.MeshBase
        instanaces as values
    """
    out = {}
    for mesh_elem in elem.findall('mesh'):
        mesh = MeshBase.from_xml_element(mesh_elem)
        out[mesh.id] = mesh

    return out


# hexahedron element connectivity
# lower-k connectivity offsets
_HEX_VERTEX_CONN = ((0, 0, 0),
                    (1, 0, 0),
                    (1, 1, 0),
                    (0, 1, 0))
# upper-k connectivity offsets
_HEX_VERTEX_CONN += ((0, 0, 1),
                     (1, 0, 1),
                     (1, 1, 1),
                     (0, 1, 1))

_N_HEX_VERTICES = 8

# lower-k connectivity offsets
_HEX_MIDPOINT_CONN = ((0, (0, 0, 0)),
                      (1, (1, 0, 0)),
                      (0, (0, 1, 0)),
                      (1, (0, 0, 0)))
# upper-k connectivity offsets
_HEX_MIDPOINT_CONN += ((0, (0, 0, 1)),
                       (1, (1, 0, 1)),
                       (0, (0, 1, 1)),
                       (1, (0, 0, 1)))
# mid-plane k connectivity
_HEX_MIDPOINT_CONN += ((2, (0, 0, 0)),
                       (2, (1, 0, 0)),
                       (2, (1, 1, 0)),
                       (2, (0, 1, 0)))
