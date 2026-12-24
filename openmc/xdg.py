from collections.abc import Iterable, Mapping
from numbers import Integral


import h5py
import lxml.etree as ET
import numpy as np
import warnings

import openmc
import openmc.checkvalue as cv
from ._xml import get_text
from .checkvalue import check_type, check_value, PathLike
from .mesh import MeshBase, UnstructuredMesh
from .surface import _BOUNDARY_TYPES
from .bounding_box import BoundingBox
from .utility_funcs import input_path


class XDGUniverse(openmc.UniverseBase):
    """A universe whose geometry is defined by a mesh using the XDG interface.

    Parameters
    ----------
    mesh : openmc.UnstructuredMesh
        Mesh defining the geometry. Its :attr:`~openmc.UnstructuredMesh.interface`
        must be 'xdg'. The mesh library must be enabled in the XDG build.
    universe_id : int, optional
        Unique identifier of the universe. If not specified, an identifier will
        automatically be assigned.
    name : str, optional
        Name of the universe. If not specified, the name is the empty string.
    auto_geom_ids : bool, optional
        Whether to assign new cell and surface IDs after existing geometry IDs
        for a surface-mesh universe. If False (the default), mesh IDs are retained
        and conflicting IDs cause an error during initialization.
    auto_mat_ids : bool, optional
        Reserved for future use. This argument currently has no effect.

    Attributes
    ----------
    id : int
        Unique identifier of the universe
    name : str
        Name of the universe
    mesh : openmc.UnstructuredMesh
        Mesh defining the geometry, with its interface set to 'xdg'
    type : {'surface_mesh', 'volume_mesh'}
        Geometry representation. The default, 'surface_mesh', creates one cell
        per geometry volume bounded by meshed surfaces. The 'volume_mesh'
        representation creates one cell per volume mesh element.
    auto_geom_ids : bool
        Whether to assign new cell and surface IDs for a surface-mesh universe.
        Volume-mesh universes always receive new cell IDs.
    background_material : openmc.Material, int, or None
        Material outside a volume mesh. Initially None, which gives a void
        exterior. This property applies only when :attr:`type` is 'volume_mesh'.
    bounding_box : openmc.BoundingBox
        An infinite bounding box; a finite mesh bounding box is not yet exposed
        by this class.

    Notes
    -----
    Transport with this universe requires OpenMC to be built with XDG support.
    Material assignments are read from mesh metadata. Material overrides, cell
    synchronization, geometry counts, and automatic bounding regions are not
    implemented by this class.

    Examples
    --------
    Create a surface-mesh universe from a MOAB file:

    >>> mesh = openmc.UnstructuredMesh('geometry.h5m', library='moab')
    >>> mesh.interface = 'xdg'
    >>> universe = openmc.XDGUniverse(mesh, auto_geom_ids=True)
    >>> geometry = openmc.Geometry(universe)

    For a volume mesh, set ``universe.type = 'volume_mesh'`` after construction.
    The XML representation is described in :ref:`xdg_element`.
    """

    def __init__(self,
                 mesh: UnstructuredMesh,
                 universe_id=None,
                 name='',
                 auto_geom_ids=False,
                 auto_mat_ids=False):
        super().__init__(universe_id, name)
        # Initialize class attributes
        self.mesh = mesh
        self.auto_geom_ids = auto_geom_ids
        self._type = 'surface_mesh'
        self._background_material = None

    def __repr__(self):
        string = super().__repr__()
        string += '{: <16}=\t{}\n'.format('\tGeom', 'XDG')
        string += '{: <16}=\t{}\n'.format('\tAuto Geom IDs', self.auto_geom_ids)
        string += '{: <16}=\t{}\n'.format('\tType', self._type)
        string += '{: <16}=\t{}\n'.format('\tMesh', self._mesh)
        return string

    @property
    def bounding_box(self):
        return BoundingBox.infinite()

    @property
    def filename(self):
        return self._filename

    @filename.setter
    def filename(self, val: cv.PathLike):
        cv.check_type('XDG filename', val, cv.PathLike)
        self._filename = input_path(val)

    @property
    def material_overrides(self):
        raise NotImplementedError("Material overrides are not implemented for XDG")

    @property
    def mesh(self):
        return self._mesh

    @mesh.setter
    def mesh(self, val):
        cv.check_type('XDG mesh', val, UnstructuredMesh)
        self._mesh = val

    @property
    def type(self):
        return self._type

    @type.setter
    def type(self, val):
        cv.check_value('XDG type', val, ('surface_mesh', 'volume_mesh'))
        self._type = val

    @property
    def auto_geom_ids(self):
        return self._auto_geom_ids

    @auto_geom_ids.setter
    def auto_geom_ids(self, val):
        cv.check_type('DAGMC automatic geometry ids', val, bool)
        self._auto_geom_ids = val

    @property
    def background_material(self):
        return self._background_material

    @background_material.setter
    def background_material(self, val):
        cv.check_type('XDG background material',
                      val,
                      (openmc.Material, Integral),
                      none_ok=True)
        self._background_material = val

    def create_xml_subelement(self, xml_element, memo=None):
        """Append the universe and its mesh to a geometry XML element.

        Parameters
        ----------
        xml_element : lxml.etree._Element
            Parent geometry element
        memo : set, optional
            Objects already written to XML. The set is updated to avoid writing
            the same universe or mesh more than once.
        """
        if memo is None:
            memo = set()

        if self in memo:
            return

        memo.add(self)

        # Set xml element values
        xdg_element = ET.Element('xdg_universe')
        xdg_element.set('id', str(self.id))

        if self.auto_geom_ids:
            xdg_element.set('auto_geom_ids', 'true')

        xdg_element.set('mesh', str(self.mesh.id))

        xdg_element.set('type', self._type)

        if self.background_material is not None:
            xdg_element.set('background_material', str(self.background_material.id))

        # add mesh element
        xml_element.append(xdg_element)

        # if this mesh has already been added to the XML element
        if self.mesh in memo:
            return
        memo.add(self.mesh)

        xml_element.append(self.mesh.to_xml_element())

    def bounding_region(
        self,
        bounded_type: str = 'box',
        boundary_type: str = 'vacuum',
        starting_id: int = 10000,
        padding_distance: float = 0.
    ):
        """Create a bounding region (not implemented for XDG).

        Parameters
        ----------
        bounded_type : str
            The type of bounding surface(s) to use when constructing the region.
            Options include a single spherical surface (sphere) or a rectangle
            made from six planes (box).
        boundary_type : str
            Boundary condition that defines the behavior for particles hitting
            the surface. Defaults to vacuum boundary condition. Passed into the
            surface construction.
        starting_id : int
            Starting ID of the surface(s) used in the region. For bounded_type
            'box', the next 5 IDs will also be used. Defaults to 10000 to reduce
            the chance of an overlap of surface IDs with the XDG geometry.
        padding_distance : float
            Distance between the bounding region surfaces and the minimal
            bounding box. Allows for the region to be larger than the XDG
            geometry.

        Raises
        ------
        NotImplementedError
            Always raised; XDG bounding regions are not supported.
        """
        raise NotImplementedError("Bounded region is not implemented for XDG")

    def bounded_universe(self, bounding_cell_id=10000, **kwargs):
        """Create a bounded universe (not implemented for XDG).

        Parameters
        ----------
        bounding_cell_id : int
            The cell ID number to use for the bounding cell, defaults to 10000 to reduce
            the chance of overlapping ID numbers with the XDG geometry.
        **kwargs
            Additional arguments for :meth:`bounding_region`.
        """
        raise NotImplementedError("Bounded universe is not implemented for XDG")

    @classmethod
    def from_hdf5(cls, group):
        """Create an XDG universe from an HDF5 group.

        Parameters
        ----------
        group : h5py.Group
            Group in HDF5 file

        Returns
        -------
        openmc.XDGUniverse
            XDGUniverse instance

        """
        id = int(group.name.split('/')[-1].lstrip('universe '))
        fname = group['filename'][()].decode()
        library = group['library'][()].decode() if 'library' in group else None
        mesh_id = int(group['mesh_id'][()]) if 'mesh_id' in group else None
        name = group['name'][()].decode() if 'name' in group else None

        # TODO: Bandaid. Address reading without generating a new mesh instance.
        mesh = openmc.UnstructuredMesh(fname, mesh_id=mesh_id, library=library)
        mesh.interface = 'xdg'

        out = cls(mesh, universe_id=id, name=name)

        out.auto_geom_ids = bool(group.attrs['auto_geom_ids'])
        out.auto_mat_ids = bool(group.attrs['auto_mat_ids'])

        return out

    @classmethod
    def from_xml_element(cls, elem, meshes=None):
        """Generate XDG universe from XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            ``<xdg_universe>`` element
        meshes : dict of int to openmc.UnstructuredMesh
            Dictionary mapping mesh IDs to existing mesh instances. The mesh
            referenced by the element must be present. Although the argument
            defaults to None, a dictionary is required to read an XDG universe.

        Returns
        -------
        openmc.XDGUniverse
            XDGUniverse instance

        """
        id = int(get_text(elem, 'id'))
        mesh_id = int(get_text(elem, 'mesh'))

        out = cls(meshes[mesh_id], universe_id=id)

        name = get_text(elem, 'name')
        if name is not None:
            out.name = name

        out.auto_geom_ids = bool(elem.get('auto_geom_ids'))

        if type := elem.get('type'):
            out.type = type
        else:
            raise ValueError("XDG type is not specified in the XML element")

        if library := elem.get('library'):
            out.library = library

        if background_material := elem.get('background_material'):
            out.background_material = int(background_material)

        return out

    def _partial_deepcopy(self):
        """Clone all of the openmc.XDGUniverse object's attributes except for
        its cells, as they are copied within the clone function. This should
        only to be used within the openmc.UniverseBase.clone() context.
        """
        clone = openmc.XDGUniverse(name=self.name, mesh=self.mesh)
        clone.auto_geom_ids = self.auto_geom_ids
        clone.type = self.type
        if self.background_material is not None:
            clone.background_material = self.background_material
        return clone

    def add_cell(self, cell):
        """Add a cell to the universe.

        Parameters
        ----------
        cell : openmc.XDGCell
            Cell to add

        """
        raise NotImplementedError("Add cell is not implemented for XDG")

    def remove_cell(self, cell):
        """Remove a cell from the universe.

        Parameters
        ----------
        cell : openmc.Cell
            Cell to remove

        """
        raise NotImplementedError("Remove cell is not implemented for XDG")
