from __future__ import annotations
from abc import ABC, abstractmethod
from collections.abc import Iterable, Sequence
from math import cos, pi
from numbers import Real
from warnings import warn

import lxml.etree as ET
import numpy as np

import openmc
import openmc.checkvalue as cv
from .._xml import get_elem_list, get_text
from ..mesh import MeshBase, UnitSphereTriangularMesh
from .univariate import PowerLaw, Uniform, Univariate, delta_function


class UnitSphere(ABC):
    """Distribution of points on the unit sphere.

    This abstract class is used for angular distributions, since a direction is
    represented as a unit vector (i.e., vector on the unit sphere).

    Parameters
    ----------
    reference_uvw : Iterable of float
        Direction from which polar angle is measured

    Attributes
    ----------
    reference_uvw : Iterable of float
        Direction from which polar angle is measured

    """
    def __init__(self, reference_uvw=None):
        self._reference_uvw = None
        if reference_uvw is not None:
            self.reference_uvw = reference_uvw

    @property
    def reference_uvw(self):
        return self._reference_uvw

    @reference_uvw.setter
    def reference_uvw(self, uvw):
        cv.check_type('reference direction', uvw, Iterable, Real)
        uvw = np.asarray(uvw)
        self._reference_uvw = uvw/np.linalg.norm(uvw)

    @abstractmethod
    def to_xml_element(self):
        return ''

    @classmethod
    @abstractmethod
    def from_xml_element(cls, elem, meshes=None):
        """Generate angular distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element
        meshes : dict, optional
            A dictionary with mesh IDs as keys and openmc.MeshBase instances
            as values. Required for :class:`MeshAngular` distributions.

        Returns
        -------
        openmc.stats.UnitSphere
            Angular distribution generated from XML element

        """
        distribution = get_text(elem, 'type')
        if distribution == 'mu-phi':
            return PolarAzimuthal.from_xml_element(elem)
        elif distribution == 'isotropic':
            return Isotropic.from_xml_element(elem)
        elif distribution == 'monodirectional':
            return Monodirectional.from_xml_element(elem)
        elif distribution == 'mesh-angular':
            return MeshAngular.from_xml_element(elem, meshes)


class PolarAzimuthal(UnitSphere):
    """Angular distribution represented by polar and azimuthal angles

    This distribution allows one to specify the distribution of the cosine of
    the polar angle and the azimuthal angle independently of one another. The
    polar angle is measured relative to the reference angle.

    Parameters
    ----------
    mu : openmc.stats.Univariate
        Distribution of the cosine of the polar angle
    phi : openmc.stats.Univariate
        Distribution of the azimuthal angle in radians
    reference_uvw : Iterable of float
        Direction from which polar angle is measured. Defaults to the positive
        z-direction.
    reference_vwu : Iterable of float
        Direction from which azimuthal angle is measured. Defaults to the positive
        x-direction.

    Attributes
    ----------
    mu : openmc.stats.Univariate
        Distribution of the cosine of the polar angle
    phi : openmc.stats.Univariate
        Distribution of the azimuthal angle in radians

    """

    def __init__(self, mu=None, phi=None, reference_uvw=(0., 0., 1.), reference_vwu=(1., 0., 0.)):
        super().__init__(reference_uvw)
        self.reference_vwu = reference_vwu
        if mu is not None:
            self.mu = mu
        else:
            self.mu = Uniform(-1., 1.)

        if phi is not None:
            self.phi = phi
        else:
            self.phi = Uniform(0., 2*pi)

    @property
    def reference_vwu(self):
        return self._reference_vwu

    @reference_vwu.setter
    def reference_vwu(self, vwu):
        cv.check_type('reference v direction', vwu, Iterable, Real)
        vwu = np.asarray(vwu, dtype=float)
        uvw = self.reference_uvw
        cv.check_greater_than('reference v direction must not be parallel to reference u direction', np.linalg.norm(np.cross(vwu,uvw)), 1e-6*np.linalg.norm(vwu))
        vwu -= vwu.dot(uvw)*uvw
        cv.check_less_than('reference v direction must be orthogonal to reference u direction', np.abs(vwu.dot(uvw)), 1e-6)
        self._reference_vwu = vwu/np.linalg.norm(vwu)

    @property
    def mu(self):
        return self._mu

    @mu.setter
    def mu(self, mu):
        cv.check_type('cosine of polar angle', mu, Univariate)
        self._mu = mu

    @property
    def phi(self):
        return self._phi

    @phi.setter
    def phi(self, phi):
        cv.check_type('azimuthal angle', phi, Univariate)
        self._phi = phi

    def to_xml_element(self, element_name: str = None):
        """Return XML representation of the angular distribution

        Parameters
        ----------
        element_name : str, optional
            XML element name

        Returns
        -------
        element : lxml.etree._Element
            XML element containing angular distribution data

        """
        if element_name is not None:
            element = ET.Element(element_name)
        else:
            element = ET.Element('angle')

        element.set("type", "mu-phi")
        if self.reference_uvw is not None:
            element.set("reference_uvw", ' '.join(map(str, self.reference_uvw)))
        if self.reference_vwu is not None:
            element.set("reference_vwu", ' '.join(map(str, self.reference_vwu)))
        element.append(self.mu.to_xml_element('mu'))
        element.append(self.phi.to_xml_element('phi'))
        return element

    @classmethod
    def from_xml_element(cls, elem):
        """Generate angular distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.stats.PolarAzimuthal
            Angular distribution generated from XML element

        """
        mu_phi = cls()
        uvw = get_elem_list(elem, "reference_uvw", float)
        if uvw is not None:
            mu_phi.reference_uvw = uvw
        vwu = get_elem_list(elem, "reference_vwu", float)
        if vwu is not None:
            mu_phi.reference_vwu = vwu
        mu_phi.mu = Univariate.from_xml_element(elem.find('mu'))
        mu_phi.phi = Univariate.from_xml_element(elem.find('phi'))
        return mu_phi


class Isotropic(UnitSphere):
    """Isotropic angular distribution.

    Parameters
    ----------
    bias : openmc.stats.PolarAzimuthal, optional
        Distribution for biased sampling.

    Attributes
    ----------
    bias : openmc.stats.PolarAzimuthal or None
        Distribution for biased sampling

    """

    def __init__(self, bias: PolarAzimuthal | None = None):
        super().__init__()
        self.bias = bias

    @property
    def bias(self):
        return self._bias

    @bias.setter
    def bias(self, bias):
        cv.check_type('Biasing distribution', bias, PolarAzimuthal, none_ok=True)
        if bias is not None:
            if (bias.mu.bias is not None) or (bias.phi.bias is not None):
                raise RuntimeError('Biasing distributions should not have their own bias.')
            elif (bias.mu.support != (-1., 1.)
                or not np.all(np.isclose(bias.phi.support, (0., 2*np.pi)))):
                raise ValueError("Biasing distribution for an isotropic "
                                 "distribution should be supported on "
                                 "mu=(-1.0,1.0) and phi=(0.0,2*pi).")

        self._bias = bias

    def to_xml_element(self):
        """Return XML representation of the isotropic distribution

        Returns
        -------
        element : lxml.etree._Element
            XML element containing isotropic distribution data

        """
        element = ET.Element('angle')
        element.set("type", "isotropic")

        if self.bias is not None:
            bias_dist = self.bias
            if (bias_dist.mu.bias is not None) or (bias_dist.phi.bias is not None):
                raise RuntimeError('Biasing distributions should not have their own bias!')
            else:
                bias_elem = self.bias.to_xml_element("bias")
                element.append(bias_elem)

        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate isotropic distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.stats.Isotropic
            Isotropic distribution generated from XML element

        """
        bias_elem = elem.find('bias')
        if bias_elem is not None:
            bias_dist = PolarAzimuthal.from_xml_element(bias_elem)
            return cls(bias=bias_dist)
        else:
            return cls()



class Monodirectional(UnitSphere):
    """Monodirectional angular distribution.

    A monodirectional angular distribution is one for which the polar and
    azimuthal angles are always the same. It is completely specified by the
    reference direction vector.

    Parameters
    ----------
    reference_uvw : Iterable of float
        Direction from which polar angle is measured. Defaults to the positive
        x-direction.

    """

    def __init__(self, reference_uvw: Sequence[float] = [1., 0., 0.]):
        super().__init__(reference_uvw)

    def to_xml_element(self):
        """Return XML representation of the monodirectional distribution

        Returns
        -------
        element : lxml.etree._Element
            XML element containing monodirectional distribution data

        """
        element = ET.Element('angle')
        element.set("type", "monodirectional")
        if self.reference_uvw is not None:
            element.set("reference_uvw", ' '.join(map(str, self.reference_uvw)))
        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate monodirectional distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.stats.Monodirectional
            Monodirectional distribution generated from XML element

        """
        monodirectional = cls()
        uvw = get_elem_list(elem, "reference_uvw", float)
        if uvw is not None:
            monodirectional.reference_uvw = uvw
        return monodirectional


class MeshAngular(UnitSphere):
    """Angular distribution defined on a triangular mesh of the unit sphere.

    A mesh element (spherical triangle) is first selected according to the
    probabilities given by :attr:`strengths`. A direction is then sampled 
    uniformly from within that triangle.

    Parameters
    ----------
    mesh : openmc.UnitSphereTriangularMesh
        Triangular mesh of the unit sphere used for sampling
    strengths : iterable of float, optional
        An iterable of values giving the relative probability of sampling a 
        direction from each mesh element. Must have one entry per element of 
        `mesh`. If not given, each element is weighted by its area, 
        corresponding to an isotropic distribution.
    bias : iterable of float, optional
        Relative probabilities of each mesh element under biased sampling.
        Must have the same size as `strengths`.

    Attributes
    ----------
    mesh : openmc.UnitSphereTriangularMesh
        Triangular mesh of the unit sphere used for sampling
    strengths : numpy.ndarray
        Relative probability of sampling a direction from each mesh element
    bias : numpy.ndarray or None
        Relative probabilities of each mesh element under biased sampling
    num_strength_bins : int
        Number of entries in the strengths array

    """
    def __init__(self, mesh, strengths=None, bias: Sequence[float] | None = None):
        super().__init__()
        self.mesh = mesh
        self.strengths = strengths
        self.bias = bias

    @property
    def mesh(self):
        return self._mesh

    @mesh.setter
    def mesh(self, mesh):
        if mesh is not None:
            cv.check_type('mesh instance', mesh, UnitSphereTriangularMesh)
        self._mesh = mesh

    @property
    def strengths(self):
        return self._strengths

    @strengths.setter
    def strengths(self, given_strengths):
        if given_strengths is not None:
            cv.check_type('strengths array passed in', given_strengths, Iterable, Real)
            given_strengths = np.asarray(given_strengths, dtype=float).flatten()
            if given_strengths.size != self.mesh.n_elements:
                raise ValueError(
                    "Strengths array must have same dimension as angular mesh.")
            else:
                self._strengths = given_strengths
        else:
            # Default to isotropic
            self._strengths = (1/(4*pi)) * self.mesh.volumes 

    @property
    def bias(self):
        return self._bias

    @bias.setter
    def bias(self, given_bias):
        if given_bias is not None:
            cv.check_type('Biasing strengths array', given_bias, Iterable, Real)
            bias_array = np.asarray(given_bias, dtype=float).flatten()
            if bias_array.size != self.strengths.size:
                raise ValueError(
                    'Bias strengths array must have same size as strengths array.')
            else:
                self._bias = bias_array
        else:
            self._bias = None

    @property
    def num_strength_bins(self):
        if self.strengths is None:
            raise ValueError('Strengths are not set')
        return self.strengths.size

    def to_xml_element(self):
        """Return XML representation of the angular distribution

        Returns
        -------
        element : lxml.etree._Element
            XML element containing angular distribution data

        """
        element = ET.Element('angle')

        element.set('type', 'mesh-angular')
        element.set("mesh_id", str(self.mesh.id))

        if self.strengths is not None:
            subelement = ET.SubElement(element, 'strengths')
            subelement.text = ' '.join(str(e) for e in self.strengths)

        if self.bias is not None:
            Univariate._append_array_bias_to_xml(self, element)

        return element

    @classmethod
    def from_xml_element(cls, elem, meshes):
        """Generate angular distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element
        meshes : dict
            A dictionary with mesh IDs as keys and openmc.MeshBase instances as
            values

        Returns
        -------
        openmc.stats.MeshAngular
            Angular distribution generated from XML element

        """

        mesh_id = int(get_text(elem, "mesh_id"))

        # check if this mesh has been read in from another location already
        if meshes is None or mesh_id not in meshes:
            raise ValueError(f'Could not locate mesh with ID "{mesh_id}"')

        strengths = get_elem_list(elem, 'strengths', float)
        bias_strengths = Univariate._read_array_bias_from_xml(elem)
        return cls(meshes[mesh_id], strengths, bias=bias_strengths)


class Spatial(ABC):
    """Distribution of locations in three-dimensional Euclidean space.

    Classes derived from this abstract class can be used for spatial
    distributions of source sites.

    """
    @abstractmethod
    def to_xml_element(self):
        return ''

    @classmethod
    @abstractmethod
    def from_xml_element(cls, elem, meshes=None):
        distribution = get_text(elem, 'type')
        if distribution == 'cartesian':
            return CartesianIndependent.from_xml_element(elem)
        elif distribution == 'cylindrical':
            return CylindricalIndependent.from_xml_element(elem)
        elif distribution == 'spherical':
            return SphericalIndependent.from_xml_element(elem)
        elif distribution == 'box' or distribution == 'fission':
            return Box.from_xml_element(elem)
        elif distribution == 'point':
            return Point.from_xml_element(elem)
        elif distribution == 'mesh':
            return MeshSpatial.from_xml_element(elem, meshes)
        elif distribution == 'cloud':
            return PointCloud.from_xml_element(elem)


class CartesianIndependent(Spatial):
    """Spatial distribution with independent x, y, and z distributions.

    This distribution allows one to specify coordinates whose x-, y-, and z-
    components are sampled independently from one another.

    Parameters
    ----------
    x : openmc.stats.Univariate
        Distribution of x-coordinates
    y : openmc.stats.Univariate
        Distribution of y-coordinates
    z : openmc.stats.Univariate
        Distribution of z-coordinates

    Attributes
    ----------
    x : openmc.stats.Univariate
        Distribution of x-coordinates
    y : openmc.stats.Univariate
        Distribution of y-coordinates
    z : openmc.stats.Univariate
        Distribution of z-coordinates

    """

    def __init__(
        self,
        x: openmc.stats.Univariate,
        y: openmc.stats.Univariate,
        z: openmc.stats.Univariate
    ):
        self.x = x
        self.y = y
        self.z = z

    @property
    def x(self):
        return self._x

    @x.setter
    def x(self, x):
        cv.check_type('x coordinate', x, Univariate)
        self._x = x

    @property
    def y(self):
        return self._y

    @y.setter
    def y(self, y):
        cv.check_type('y coordinate', y, Univariate)
        self._y = y

    @property
    def z(self):
        return self._z

    @z.setter
    def z(self, z):
        cv.check_type('z coordinate', z, Univariate)
        self._z = z

    def to_xml_element(self):
        """Return XML representation of the spatial distribution

        Returns
        -------
        element : lxml.etree._Element
            XML element containing spatial distribution data

        """
        element = ET.Element('space')
        element.set('type', 'cartesian')
        element.append(self.x.to_xml_element('x'))
        element.append(self.y.to_xml_element('y'))
        element.append(self.z.to_xml_element('z'))
        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate spatial distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.stats.CartesianIndependent
            Spatial distribution generated from XML element

        """
        x = Univariate.from_xml_element(elem.find('x'))
        y = Univariate.from_xml_element(elem.find('y'))
        z = Univariate.from_xml_element(elem.find('z'))
        return cls(x, y, z)


class SphericalIndependent(Spatial):
    r"""Spatial distribution represented in spherical coordinates.

    This distribution allows one to specify coordinates whose :math:`r`,
    :math:`\theta`, and :math:`\phi` components are sampled independently
    from one another and centered on the coordinates (x0, y0, z0).

    .. versionadded:: 0.12

    .. versionchanged:: 0.13.1
        Accepts ``cos_theta`` instead of ``theta``

    Parameters
    ----------
    r : openmc.stats.Univariate
        Distribution of r-coordinates in a reference frame specified by
        the origin parameter
    cos_theta : openmc.stats.Univariate
        Distribution of the cosine of the theta-coordinates (angle relative to
        the z-axis) in a reference frame specified by the origin parameter
    phi : openmc.stats.Univariate
        Distribution of phi-coordinates (azimuthal angle) in a reference frame
        specified by the origin parameter
    origin: Iterable of float, optional
        coordinates (x0, y0, z0) of the center of the spherical reference frame
        for the source. Defaults to (0.0, 0.0, 0.0)

    Attributes
    ----------
    r : openmc.stats.Univariate
        Distribution of r-coordinates in the local reference frame
    cos_theta : openmc.stats.Univariate
        Distribution of the cosine of the theta-coordinates (angle relative to
        the z-axis) in the local reference frame
    phi : openmc.stats.Univariate
        Distribution of phi-coordinates (azimuthal angle) in the local
        reference frame
    origin: Iterable of float, optional
        coordinates (x0, y0, z0) of the center of the spherical reference
        frame. Defaults to (0.0, 0.0, 0.0)

    """

    def __init__(self, r, cos_theta, phi, origin=(0.0, 0.0, 0.0)):
        self.r = r
        self.cos_theta = cos_theta
        self.phi = phi
        self.origin = origin

    @property
    def r(self):
        return self._r

    @r.setter
    def r(self, r):
        cv.check_type('r coordinate', r, Univariate)
        self._r = r

    @property
    def cos_theta(self):
        return self._cos_theta

    @cos_theta.setter
    def cos_theta(self, cos_theta):
        cv.check_type('cos_theta coordinate', cos_theta, Univariate)
        self._cos_theta = cos_theta

    @property
    def phi(self):
        return self._phi

    @phi.setter
    def phi(self, phi):
        cv.check_type('phi coordinate', phi, Univariate)
        self._phi = phi

    @property
    def origin(self):
        return self._origin

    @origin.setter
    def origin(self, origin):
        cv.check_type('origin coordinates', origin, Iterable, Real)
        origin = np.asarray(origin)
        self._origin = origin

    def to_xml_element(self):
        """Return XML representation of the spatial distribution

        Returns
        -------
        element : lxml.etree._Element
            XML element containing spatial distribution data

        """
        element = ET.Element('space')
        element.set('type', 'spherical')
        element.append(self.r.to_xml_element('r'))
        element.append(self.cos_theta.to_xml_element('cos_theta'))
        element.append(self.phi.to_xml_element('phi'))
        element.set("origin", ' '.join(map(str, self.origin)))
        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate spatial distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.stats.SphericalIndependent
            Spatial distribution generated from XML element

        """
        r = Univariate.from_xml_element(elem.find('r'))
        cos_theta = Univariate.from_xml_element(elem.find('cos_theta'))
        phi = Univariate.from_xml_element(elem.find('phi'))
        if 'origin' in elem.attrib or elem.find('origin') is not None:
            origin = get_elem_list(elem, 'origin', float) or []
            cv.check_length('origin coordinates', origin, 3, 3)
        else:
            origin = (0.0, 0.0, 0.0)
        return cls(r, cos_theta, phi, origin=origin)


class CylindricalIndependent(Spatial):
    r"""Spatial distribution represented in cylindrical coordinates.

    This distribution allows one to specify coordinates whose :math:`r`,
    :math:`\phi`, and :math:`z` components are sampled independently from
    one another and in a reference frame whose origin is specified by the
    coordinates (x0, y0, z0).

    .. versionadded:: 0.12

    Parameters
    ----------
    r : openmc.stats.Univariate
        Distribution of r-coordinates in a reference frame specified by the
        origin parameter
    phi : openmc.stats.Univariate
        Distribution of phi-coordinates (azimuthal angle) in a reference frame
        specified by the origin parameter
    z : openmc.stats.Univariate
        Distribution of z-coordinates in a reference frame specified by the
        origin parameter
    origin: Iterable of float, optional
        coordinates (x0, y0, z0) of the center of the cylindrical reference
        frame. Defaults to (0.0, 0.0, 0.0)
    r_dir : Iterable of float, optional
        Unit vector of the cylinder r axis at phi=0.
    z_dir : Iterable of float, optional
        Unit vector of the cylinder z axis direction.

    Attributes
    ----------
    r : openmc.stats.Univariate
        Distribution of r-coordinates in the local reference frame
    phi : openmc.stats.Univariate
        Distribution of phi-coordinates (azimuthal angle) in the local
        reference frame
    z : openmc.stats.Univariate
        Distribution of z-coordinates in the local reference frame
    origin: Iterable of float, optional
        coordinates (x0, y0, z0) of the center of the cylindrical reference
        frame. Defaults to (0.0, 0.0, 0.0)
    r_dir : Iterable of float, optional
        Unit vector of the cylinder r axis at phi=0.
    z_dir : Iterable of float, optional
        Unit vector of the cylinder z axis direction.

    """

    def __init__(self, r, phi, z, origin=(0.0, 0.0, 0.0), r_dir=(1.0, 0.0, 0.0),
                 z_dir=(0.0, 0.0, 1.0)):
        self.r = r
        self.phi = phi
        self.z = z
        self.origin = origin
        self.z_dir = z_dir
        self.r_dir = r_dir

    @property
    def r(self):
        return self._r

    @r.setter
    def r(self, r):
        cv.check_type('r coordinate', r, Univariate)
        self._r = r

    @property
    def phi(self):
        return self._phi

    @phi.setter
    def phi(self, phi):
        cv.check_type('phi coordinate', phi, Univariate)
        self._phi = phi

    @property
    def z(self):
        return self._z

    @z.setter
    def z(self, z):
        cv.check_type('z coordinate', z, Univariate)
        self._z = z

    @property
    def origin(self):
        return self._origin

    @origin.setter
    def origin(self, origin):
        cv.check_type('origin coordinates', origin, Iterable, Real)
        origin = np.asarray(origin)
        self._origin = origin

    @property
    def z_dir(self):
        return self._z_dir

    @z_dir.setter
    def z_dir(self, z_dir):
        cv.check_type('z-axis direction', z_dir, Iterable, Real)
        z_dir = np.array(z_dir)
        norm = np.linalg.norm(z_dir)
        cv.check_greater_than('z-axis direction magnitude', norm, 0.0)
        z_dir /= norm
        self._z_dir = z_dir

    @property
    def r_dir(self):
        return self._r_dir

    @r_dir.setter
    def r_dir(self, r_dir):
        cv.check_type('r-axis direction', r_dir, Iterable, Real)
        r_dir = np.array(r_dir)
        r_dir -= np.dot(r_dir, self.z_dir) * self.z_dir
        norm = np.linalg.norm(r_dir)
        cv.check_greater_than('r-axis direction magnitude', norm, 0.0)
        r_dir /= norm
        self._r_dir = r_dir

    def to_xml_element(self):
        """Return XML representation of the spatial distribution

        Returns
        -------
        element : lxml.etree._Element
            XML element containing spatial distribution data

        """
        element = ET.Element('space')
        element.set('type', 'cylindrical')
        element.append(self.r.to_xml_element('r'))
        element.append(self.phi.to_xml_element('phi'))
        element.append(self.z.to_xml_element('z'))
        if not np.allclose(self.origin, [0., 0., 0.]):
            element.set("origin", ' '.join(map(str, self.origin)))
        if not np.allclose(self.r_dir, [1., 0., 0.]):
            element.set("r_dir", ' '.join(map(str, self.r_dir)))
        if not np.allclose(self.z_dir, [0., 0., 1.]):
            element.set("z_dir", ' '.join(map(str, self.z_dir)))
        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate spatial distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.stats.CylindricalIndependent
            Spatial distribution generated from XML element

        """
        r = Univariate.from_xml_element(elem.find('r'))
        phi = Univariate.from_xml_element(elem.find('phi'))
        z = Univariate.from_xml_element(elem.find('z'))
        origin = get_elem_list(elem, "origin", float) or [0.0, 0.0, 0.0]
        r_dir = get_elem_list(elem, "r_dir", float) or [1.0, 0.0, 0.0]
        z_dir = get_elem_list(elem, "z_dir", float) or [0.0, 0.0, 1.0]
        return cls(r, phi, z, origin=origin, r_dir=r_dir, z_dir=z_dir)


class MeshSpatial(Spatial):
    """Spatial distribution for a mesh.

    This distribution specifies a mesh to sample over with source strengths
    specified for each mesh element.

    .. versionadded:: 0.13.3

    Parameters
    ----------
    mesh : openmc.MeshBase
        The mesh instance used for sampling
    strengths : iterable of float, optional
        An iterable of values that represents the weights of each element. If no
        source strengths are specified, they will be equal for all mesh
        elements.
    volume_normalized : bool, optional
        Whether or not the strengths will be multiplied by element volumes at
        runtime. Default is True.
    bias : iterable of float, optional
        An iterable of values giving the selection weights assigned to each
        element during biased sampling.

    Attributes
    ----------
    mesh : openmc.MeshBase
        The mesh instance used for sampling
    strengths : numpy.ndarray or None
        An array of source strengths for each mesh element
    volume_normalized : bool
        Whether or not the strengths will be multiplied by element volumes at
        runtime.
    bias : numpy.ndarray or None
        Distribution for biased sampling
    """

    def __init__(self, mesh, strengths=None, volume_normalized=True,
                 bias: Sequence[float] | None = None):
        self.mesh = mesh
        self.strengths = strengths
        self.volume_normalized = volume_normalized
        self.bias = bias

    @property
    def mesh(self):
        return self._mesh

    @mesh.setter
    def mesh(self, mesh):
        if mesh is not None:
            cv.check_type('mesh instance', mesh, MeshBase)
            if isinstance(mesh, openmc.AngularMesh):
                raise TypeError(
                    'Angular meshes cannot be used for a mesh spatial '
                    'distribution.')
        self._mesh = mesh

    @property
    def volume_normalized(self):
        return self._volume_normalized

    @volume_normalized.setter
    def volume_normalized(self, volume_normalized):
        cv.check_type('Multiply strengths by element volumes', volume_normalized, bool)
        self._volume_normalized = volume_normalized

    @property
    def strengths(self):
        return self._strengths

    @strengths.setter
    def strengths(self, given_strengths):
        if given_strengths is not None:
            cv.check_type('strengths array passed in', given_strengths, Iterable, Real)
            self._strengths = np.asarray(given_strengths, dtype=float).flatten()
        else:
            self._strengths = None

    @property
    def bias(self):
        return self._bias

    @bias.setter
    def bias(self, given_bias):
        if given_bias is not None:
            cv.check_type('Biasing strengths array', given_bias, Iterable, Real)
            bias_array = np.asarray(given_bias, dtype=float).flatten()
            if bias_array.size != self.strengths.size:
                raise ValueError(
                    'Bias strengths array must have same size as strengths array.')
            else:
                self._bias = bias_array
        else:
            self._bias = None

    @property
    def num_strength_bins(self):
        if self.strengths is None:
            raise ValueError('Strengths are not set')
        return self.strengths.size

    def to_xml_element(self):
        """Return XML representation of the spatial distribution

        Returns
        -------
        element : lxml.etree._Element
            XML element containing spatial distribution data

        """
        element = ET.Element('space')

        element.set('type', 'mesh')
        element.set("mesh_id", str(self.mesh.id))
        element.set("volume_normalized", str(self.volume_normalized))

        if self.strengths is not None:
            subelement = ET.SubElement(element, 'strengths')
            subelement.text = ' '.join(str(e) for e in self.strengths)

        if self.bias is not None:
            Univariate._append_array_bias_to_xml(self, element)

        return element

    @classmethod
    def from_xml_element(cls, elem, meshes):
        """Generate spatial distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element
        meshes : dict
            A dictionary with mesh IDs as keys and openmc.MeshBase instances as
            values

        Returns
        -------
        openmc.stats.MeshSpatial
            Spatial distribution generated from XML element

        """

        mesh_id = int(get_text(elem, "mesh_id"))

        # check if this mesh has been read in from another location already
        if mesh_id not in meshes:
            raise ValueError(f'Could not locate mesh with ID "{mesh_id}"')

        volume_normalized = get_text(elem, 'volume_normalized').lower() == 'true'
        strengths = get_elem_list(elem, 'strengths', float)
        bias_strengths = Univariate._read_array_bias_from_xml(elem)
        return cls(meshes[mesh_id], strengths, volume_normalized, bias=bias_strengths)


class PointCloud(Spatial):
    """Spatial distribution from a point cloud.

    This distribution specifies a discrete list of points, with corresponding
    relative probabilities.

    .. versionadded:: 0.15.1

    Parameters
    ----------
    positions : iterable of 3-tuples
        The points in space to be sampled
    strengths : iterable of float, optional
        An iterable of values that represents the relative probabilty of each
        point.
    bias : iterable of float, optional
        An iterable of values representing the relative probability of each
        point under biased sampling.

    Attributes
    ----------
    positions : numpy.ndarray
        The points in space to be sampled with shape (N, 3)
    strengths : numpy.ndarray or None
        An array of relative probabilities for each mesh point
    bias : numpy.ndarray or None
        An array of relative probabilities for biased sampling of mesh points
    """

    def __init__(
        self,
        positions: Sequence[Sequence[float]],
        strengths: Sequence[float] | None = None,
        bias: Sequence[float] | None = None
    ):
        self.positions = positions
        self.strengths = strengths
        self.bias = bias

    @property
    def positions(self) -> np.ndarray:
        return self._positions

    @positions.setter
    def positions(self, positions):
        positions = np.array(positions, dtype=float)
        if positions.ndim != 2:
            raise ValueError('positions must be a 2D array')
        elif positions.shape[1] != 3:
            raise ValueError('Each position must have 3 values')
        self._positions = positions

    @property
    def strengths(self) -> np.ndarray:
        return self._strengths

    @strengths.setter
    def strengths(self, strengths):
        if strengths is not None:
            strengths = np.array(strengths, dtype=float)
            if strengths.ndim != 1:
                raise ValueError('strengths must be a 1D array')
            elif strengths.size != self.positions.shape[0]:
                raise ValueError('strengths must have the same length as positions')
        self._strengths = strengths

    @property
    def bias(self):
        return self._bias

    @bias.setter
    def bias(self, given_bias):
        if given_bias is not None:
            cv.check_type('Biasing strengths array', given_bias, Iterable, Real)
            bias_array = np.asarray(given_bias, dtype=float).flatten()
            if bias_array.size != self.strengths.size:
                raise ValueError(
                    'Bias strengths array must have same size as strengths array.')
            else:
                self._bias = bias_array
        else:
            self._bias = None

    @property
    def num_strength_bins(self) -> int:
        if self.strengths is None:
            raise ValueError('Strengths are not set')
        return self.strengths.size

    def to_xml_element(self) -> ET.Element:
        """Return XML representation of the spatial distribution

        Returns
        -------
        element : lxml.etree._Element
            XML element containing spatial distribution data

        """
        element = ET.Element('space')
        element.set('type', 'cloud')

        subelement = ET.SubElement(element, 'coords')
        subelement.text = ' '.join(str(e) for e in self.positions.flatten())

        if self.strengths is not None:
            subelement = ET.SubElement(element, 'strengths')
            subelement.text = ' '.join(str(e) for e in self.strengths)

        if self.bias is not None:
            Univariate._append_array_bias_to_xml(self, element)

        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element) -> PointCloud:
        """Generate spatial distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.stats.PointCloud
            Spatial distribution generated from XML element


        """
        coord_data = get_elem_list(elem, 'coords', float)
        positions = np.array(coord_data).reshape((-1, 3))

        strengths = get_elem_list(elem, 'strengths', float)
        bias_strengths = Univariate._read_array_bias_from_xml(elem)
        return cls(positions, strengths, bias=bias_strengths)


class Box(Spatial):
    """Uniform distribution of coordinates in a rectangular cuboid.

    Parameters
    ----------
    lower_left : Iterable of float
        Lower-left coordinates of cuboid
    upper_right : Iterable of float
        Upper-right coordinates of cuboid
    only_fissionable : bool, optional
        Whether spatial sites should only be accepted if they occur in
        fissionable materials

        .. deprecated:: 0.15.0
            Use the `constraints` argument when defining a source object instead.

    Attributes
    ----------
    lower_left : Iterable of float
        Lower-left coordinates of cuboid
    upper_right : Iterable of float
        Upper-right coordinates of cuboid
    only_fissionable : bool, optional
        Whether spatial sites should only be accepted if they occur in
        fissionable materials

        .. deprecated:: 0.15.0
            Use the `constraints` argument when defining a source object instead.

    """

    def __init__(
        self,
        lower_left: Sequence[float],
        upper_right: Sequence[float],
        only_fissionable: bool = False
    ):
        self.lower_left = lower_left
        self.upper_right = upper_right
        self.only_fissionable = only_fissionable

    @property
    def lower_left(self):
        return self._lower_left

    @lower_left.setter
    def lower_left(self, lower_left):
        cv.check_type('lower left coordinate', lower_left, Iterable, Real)
        cv.check_length('lower left coordinate', lower_left, 3)
        self._lower_left = lower_left

    @property
    def upper_right(self):
        return self._upper_right

    @upper_right.setter
    def upper_right(self, upper_right):
        cv.check_type('upper right coordinate', upper_right, Iterable, Real)
        cv.check_length('upper right coordinate', upper_right, 3)
        self._upper_right = upper_right

    @property
    def only_fissionable(self):
        return self._only_fissionable

    @only_fissionable.setter
    def only_fissionable(self, only_fissionable):
        cv.check_type('only fissionable', only_fissionable, bool)
        self._only_fissionable = only_fissionable
        if only_fissionable:
            warn("The 'only_fissionable' has been deprecated. Use the "
                 "'constraints' argument when defining a source instead.",
                 FutureWarning)

    def to_xml_element(self):
        """Return XML representation of the box distribution

        Returns
        -------
        element : lxml.etree._Element
            XML element containing box distribution data

        """
        element = ET.Element('space')
        if self.only_fissionable:
            element.set("type", "fission")
        else:
            element.set("type", "box")
        params = ET.SubElement(element, "parameters")
        params.text = ' '.join(map(str, self.lower_left)) + ' ' + \
                      ' '.join(map(str, self.upper_right))
        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate box distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.stats.Box
            Box distribution generated from XML element

        """
        only_fissionable = get_text(elem, 'type') == 'fission'
        params = get_elem_list(elem, "parameters", float)
        lower_left = params[:len(params)//2]
        upper_right = params[len(params)//2:]
        return cls(lower_left, upper_right, only_fissionable)


class Point(Spatial):
    """Delta function in three dimensions.

    This spatial distribution can be used for a point source where sites are
    emitted at a specific location given by its Cartesian coordinates.

    Parameters
    ----------
    xyz : Iterable of float, optional
        Cartesian coordinates of location. Defaults to (0., 0., 0.).

    Attributes
    ----------
    xyz : Iterable of float
        Cartesian coordinates of location

    """

    def __init__(self, xyz: Sequence[float] = (0., 0., 0.)):
        self.xyz = xyz

    @property
    def xyz(self):
        return self._xyz

    @xyz.setter
    def xyz(self, xyz):
        cv.check_type('coordinate', xyz, Iterable, Real)
        cv.check_length('coordinate', xyz, 3)
        self._xyz = xyz

    def to_xml_element(self):
        """Return XML representation of the point distribution

        Returns
        -------
        element : lxml.etree._Element
            XML element containing point distribution location

        """
        element = ET.Element('space')
        element.set("type", "point")
        params = ET.SubElement(element, "parameters")
        params.text = ' '.join(map(str, self.xyz))
        return element

    @classmethod
    def from_xml_element(cls, elem: ET.Element):
        """Generate point distribution from an XML element

        Parameters
        ----------
        elem : lxml.etree._Element
            XML element

        Returns
        -------
        openmc.stats.Point
            Point distribution generated from XML element

        """
        xyz = get_elem_list(elem, "parameters", float)
        return cls(xyz)


def spherical_uniform(
        r_outer: float,
        r_inner: float = 0.0,
        thetas: Sequence[float] = (0., pi),
        phis: Sequence[float] = (0., 2*pi),
        origin: Sequence[float] = (0., 0., 0.)
    ):
    """Return a uniform spatial distribution over a spherical shell.

    This function provides a uniform spatial distribution over a spherical
    shell between `r_inner` and `r_outer`. Optionally, the range of angles
    can be restricted by the `thetas` and `phis` arguments.

    .. versionadded:: 0.13.1

    Parameters
    ----------
    r_outer : float
        Outer radius of the spherical shell in [cm]
    r_inner : float
        Inner radius of the spherical shell in [cm]
    thetas : iterable of float
        Starting and ending theta coordinates (angle relative to
        the z-axis) in radius in a reference frame centered at `origin`
    phis : iterable of float
        Starting and ending phi coordinates (azimuthal angle) in
        radians in a reference frame centered at `origin`
    origin: iterable of float
        Coordinates (x0, y0, z0) of the center of the spherical
        reference frame for the distribution.

    Returns
    -------
    openmc.stats.SphericalIndependent
        Uniform distribution over the spherical shell
    """

    r_dist = PowerLaw(r_inner, r_outer, 2)
    cos_thetas_dist = Uniform(cos(thetas[1]), cos(thetas[0]))
    phis_dist = Uniform(phis[0], phis[1])

    return SphericalIndependent(r_dist, cos_thetas_dist, phis_dist, origin)


def cylindrical_uniform(
    r_outer: float,
    height: float,
    r_inner: float = 0.0,
    phis: Sequence[float] = (0., 2*pi),
    **kwargs,
):
    """Return a uniform spatial distribution over a cylindrical shell.

    This function provides a uniform spatial distribution over a cylindrical
    shell between `r_inner` and `r_outer`. When `height` is zero, a delta
    function is used for the z-distribution, giving a uniform distribution over
    a flat ring (annulus) at z=0 in the local coordinate frame. Optionally, the
    range of angles can be restricted by the `phis` argument.

    .. versionadded:: 0.16.0

    Parameters
    ----------
    r_outer : float
        Outer radius of the cylindrical shell in [cm]
    height : float
        Height of the cylindrical shell in [cm]. When 0, the distribution is a
        flat ring at z=0 in the local frame.
    r_inner : float
        Inner radius of the cylindrical shell in [cm]
    phis : iterable of float
        Starting and ending phi coordinates (azimuthal angle) in radians in a
        reference frame centered at `origin`.
    **kwargs
        Keyword arguments passed directly to
        :class:`~openmc.stats.CylindricalIndependent` (e.g., ``origin``,
        ``r_dir``, ``z_dir``).

    Returns
    -------
    openmc.stats.CylindricalIndependent
        Uniform distribution over the cylindrical shell
    """

    r_dist = PowerLaw(r_inner, r_outer, 1)
    phis_dist = Uniform(phis[0], phis[1])
    z_dist = delta_function(0.0) if height == 0.0 else Uniform(-height/2, height/2)
    return CylindricalIndependent(r_dist, phis_dist, z_dist, **kwargs)
