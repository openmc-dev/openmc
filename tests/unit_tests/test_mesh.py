from math import pi, sqrt
from tempfile import TemporaryDirectory
from pathlib import Path
import itertools
import warnings
import random
import shutil

import h5py
import numpy as np
from scipy.io import netcdf_file
from scipy.stats import chi2
import pytest
import openmc
import openmc.lib
from openmc.utility_funcs import change_directory
from uncertainties.unumpy import uarray, nominal_values, std_devs


UMESH_DIR = Path(__file__).resolve().parents[1] / 'regression_tests' / 'unstructured_mesh'

@pytest.mark.parametrize("val_left,val_right", [(0, 0), (-1., -1.), (2.0, 2)])
def test_raises_error_when_flat(val_left, val_right):
    """Checks that an error is raised when a mesh is flat"""
    mesh = openmc.RegularMesh()

    # Same X
    with pytest.raises(ValueError):
        mesh.lower_left = [val_left, -25, -25]
        mesh.upper_right = [val_right, 25, 25]

    with pytest.raises(ValueError):
        mesh.upper_right = [val_right, 25, 25]
        mesh.lower_left = [val_left, -25, -25]

    # Same Y
    with pytest.raises(ValueError):
        mesh.lower_left = [-25, val_left, -25]
        mesh.upper_right = [25, val_right, 25]

    with pytest.raises(ValueError):
        mesh.upper_right = [25, val_right, 25]
        mesh.lower_left = [-25, val_left, -25]

    # Same Z
    with pytest.raises(ValueError):
        mesh.lower_left = [-25, -25, val_left]
        mesh.upper_right = [25, 25, val_right]

    with pytest.raises(ValueError):
        mesh.upper_right = [25, 25, val_right]
        mesh.lower_left = [-25, -25, val_left]


def test_regular_mesh_bounding_box():
    mesh = openmc.RegularMesh()
    mesh.lower_left = [-2, -3, -5]
    mesh.upper_right = [2, 3, 5]
    bb = mesh.bounding_box
    assert isinstance(bb, openmc.BoundingBox)
    np.testing.assert_array_equal(bb.lower_left, (-2, -3 ,-5))
    np.testing.assert_array_equal(bb.upper_right, (2, 3, 5))


def test_rectilinear_mesh_bounding_box():
    mesh = openmc.RectilinearMesh()
    mesh.x_grid = [0., 1., 5., 10.]
    mesh.y_grid = [-10., -5., 0.]
    mesh.z_grid = [-100., 0., 100.]
    bb = mesh.bounding_box
    assert isinstance(bb, openmc.BoundingBox)
    np.testing.assert_array_equal(bb.lower_left, (0., -10. ,-100.))
    np.testing.assert_array_equal(bb.upper_right, (10., 0., 100.))


def test_cylindrical_mesh_bounding_box():
    # test with mesh at origin (0, 0, 0)
    mesh = openmc.CylindricalMesh(
        r_grid=[0.1, 0.2, 0.5, 1.],
        z_grid=[0.1, 0.2, 0.4, 0.6, 1.],
        origin=(0, 0, 0)
    )
    np.testing.assert_array_equal(mesh.upper_right, (1, 1, 1))
    np.testing.assert_array_equal(mesh.lower_left, (-1, -1, 0.1))
    bb = mesh.bounding_box
    assert isinstance(bb, openmc.BoundingBox)
    np.testing.assert_array_equal(bb.lower_left, (-1, -1, 0.1))
    np.testing.assert_array_equal(bb.upper_right, (1, 1, 1))

    # test with mesh at origin (3, 5, 7)
    mesh.origin = (3, 5, 7)
    np.testing.assert_array_equal(mesh.upper_right, (4, 6, 8))
    np.testing.assert_array_equal(mesh.lower_left, (2, 4, 7.1))
    bb = mesh.bounding_box
    assert isinstance(bb, openmc.BoundingBox)
    np.testing.assert_array_equal(bb.lower_left, (2, 4, 7.1))
    np.testing.assert_array_equal(bb.upper_right, (4, 6, 8))

    # changing z grid to contain negative numbers
    mesh.z_grid = [-10, 0, 10]
    np.testing.assert_array_equal(mesh.lower_left, (2, 4, -3))
    np.testing.assert_array_equal(mesh.upper_right, (4, 6, 17))


def test_spherical_mesh_bounding_box():
    # test with mesh at origin (0, 0, 0)
    mesh = openmc.SphericalMesh([0.1, 0.2, 0.5, 1.], origin=(0., 0., 0.))
    np.testing.assert_array_equal(mesh.upper_right, (1, 1, 1))
    np.testing.assert_array_equal(mesh.lower_left, (-1, -1, -1))
    bb = mesh.bounding_box
    assert isinstance(bb, openmc.BoundingBox)
    np.testing.assert_array_equal(bb.lower_left, (-1, -1, -1))
    np.testing.assert_array_equal(bb.upper_right, (1, 1, 1))

    # test with mesh at origin (3, 5, 7)
    mesh.origin = (3, 5, 7)
    np.testing.assert_array_equal(mesh.upper_right, (4, 6, 8))
    np.testing.assert_array_equal(mesh.lower_left, (2, 4, 6))
    bb = mesh.bounding_box
    assert isinstance(bb, openmc.BoundingBox)
    np.testing.assert_array_equal(bb.lower_left, (2, 4, 6))
    np.testing.assert_array_equal(bb.upper_right, (4, 6, 8))


def test_SphericalMesh_initiation():
    # test defaults
    mesh = openmc.SphericalMesh(r_grid=(0, 10))
    assert (mesh.origin == np.array([0, 0, 0])).all()
    assert (mesh.r_grid == np.array([0, 10])).all()
    assert (mesh.theta_grid == np.array([0, pi])).all()
    assert (mesh.phi_grid == np.array([0, 2*pi])).all()

    # test setting on creation
    mesh = openmc.SphericalMesh(
        origin=(1, 2, 3),
        r_grid=(0, 2),
        theta_grid=(1, 3),
        phi_grid=(2, 4)
    )
    assert (mesh.origin == np.array([1, 2, 3])).all()
    assert (mesh.r_grid == np.array([0., 2.])).all()
    assert (mesh.theta_grid == np.array([1, 3])).all()
    assert (mesh.phi_grid == np.array([2, 4])).all()

    # test attribute changing
    mesh.r_grid = (0, 11)
    assert (mesh.r_grid == np.array([0., 11.])).all()

    # test invalid r_grid values
    with pytest.raises(ValueError):
        openmc.SphericalMesh(r_grid=[1, 1])

    with pytest.raises(ValueError):
        openmc.SphericalMesh(r_grid=[0])

    # test invalid theta_grid values
    with pytest.raises(ValueError):
        openmc.SphericalMesh(r_grid=[1, 2], theta_grid=[1, 1])

    with pytest.raises(ValueError):
        openmc.SphericalMesh(r_grid=[1, 2], theta_grid=[0])

    # test invalid phi_grid values
    with pytest.raises(ValueError):
        openmc.SphericalMesh(r_grid=[1, 2], phi_grid=[1, 1])

    with pytest.raises(ValueError):
        openmc.SphericalMesh(r_grid=[1, 2], phi_grid=[0])

    # waffles and pancakes are unfortunately not valid radii
    with pytest.raises(TypeError):
        openmc.SphericalMesh(('🧇', '🥞'))


def test_CylindricalMesh_initiation():
    # test defaults
    mesh = openmc.CylindricalMesh(r_grid=(0, 10), z_grid=(0, 10))
    assert (mesh.origin == np.array([0, 0, 0])).all()
    assert (mesh.r_grid == np.array([0, 10])).all()
    assert (mesh.phi_grid == np.array([0, 2*pi])).all()
    assert (mesh.z_grid == np.array([0, 10])).all()

    # test setting on creation
    mesh = openmc.CylindricalMesh(
        origin=(1, 2, 3),
        r_grid=(0, 2),
        z_grid=(1, 3),
        phi_grid=(2, 4)
    )
    assert (mesh.origin == np.array([1, 2, 3])).all()
    assert (mesh.r_grid == np.array([0., 2.])).all()
    assert (mesh.z_grid == np.array([1, 3])).all()
    assert (mesh.phi_grid == np.array([2, 4])).all()

    # test attribute changing
    mesh.r_grid = (0., 10.)
    assert (mesh.r_grid == np.array([0, 10.])).all()
    mesh.z_grid = (0., 4.)
    assert (mesh.z_grid == np.array([0, 4.])).all()

    # waffles and pancakes are unfortunately not valid radii
    with pytest.raises(TypeError):
        openmc.SphericalMesh(('🧇', '🥞'))


def test_invalid_cylindrical_mesh_errors():
    # Test invalid r_grid values
    with pytest.raises(ValueError):
        openmc.CylindricalMesh(r_grid=[5, 1], phi_grid=[0, pi], z_grid=[0, 10])

    with pytest.raises(ValueError):
        openmc.CylindricalMesh(r_grid=[1, 2, 4, 3], phi_grid=[0, pi], z_grid=[0, 10])

    with pytest.raises(ValueError):
        openmc.CylindricalMesh(r_grid=[1], phi_grid=[0, pi], z_grid=[0, 10])

    # Test invalid phi_grid values
    with pytest.raises(ValueError):
        openmc.CylindricalMesh(r_grid=[0, 1, 2], phi_grid=[-1, 3], z_grid=[0, 10])

    with pytest.raises(ValueError):
        openmc.CylindricalMesh(
            r_grid=[0, 1, 2],
            phi_grid=[0, 2*pi + 0.1],
            z_grid=[0, 10]
        )

    with pytest.raises(ValueError):
        openmc.CylindricalMesh(r_grid=[0, 1, 2], phi_grid=[pi], z_grid=[0, 10])

    # Test invalid z_grid values
    with pytest.raises(ValueError):
        openmc.CylindricalMesh(r_grid=[0, 1, 2], phi_grid=[0, pi], z_grid=[5])

    with pytest.raises(ValueError):
        openmc.CylindricalMesh(r_grid=[0, 1, 2], phi_grid=[0, pi], z_grid=[5, 1])

    with pytest.raises(ValueError):
        openmc.CylindricalMesh(r_grid=[1, 2, 4, 3], phi_grid=[0, pi], z_grid=[0, 10, 5])


def test_centroids():
    # regular mesh
    mesh = openmc.RegularMesh()
    mesh.lower_left = (1., 2., 3.)
    mesh.upper_right = (11., 12., 13.)
    mesh.dimension = (1, 1, 1)
    np.testing.assert_array_almost_equal(mesh.centroids[0, 0, 0], [6., 7., 8.])

    # rectilinear mesh
    mesh = openmc.RectilinearMesh()
    mesh.x_grid = [1., 11.]
    mesh.y_grid = [2., 12.]
    mesh.z_grid = [3., 13.]
    np.testing.assert_array_almost_equal(mesh.centroids[0, 0, 0], [6., 7., 8.])

    # cylindrical mesh
    mesh = openmc.CylindricalMesh(r_grid=(0, 10), z_grid=(0, 10), phi_grid=(0, np.pi))
    np.testing.assert_array_almost_equal(mesh.centroids[0, 0, 0], [0.0, 5.0, 5.0])
    # ensure that setting an origin is handled correctly
    mesh.origin = (5.0, 0, -10)
    np.testing.assert_array_almost_equal(mesh.centroids[0, 0, 0], [5.0, 5.0, -5.0])

    # spherical mesh, single element xyz-positive octant
    mesh = openmc.SphericalMesh(r_grid=[0, 10], theta_grid=[0, 0.5*np.pi], phi_grid=[0, np.pi])
    x = 5.*np.cos(0.5*np.pi)*np.sin(0.25*np.pi)
    y = 5.*np.sin(0.5*np.pi)*np.sin(0.25*np.pi)
    z = 5.*np.sin(0.25*np.pi)
    np.testing.assert_array_almost_equal(mesh.centroids[0, 0, 0], [x, y, z])

    mesh.origin = (-5.0, -5.0, 5.0)
    np.testing.assert_array_almost_equal(mesh.centroids[0, 0, 0], [x-5.0, y-5.0, z+5.0])


@pytest.mark.parametrize('mesh_type', ('regular', 'rectilinear', 'cylindrical', 'spherical'))
def test_mesh_vertices(mesh_type):

    ijk = (2, 3, 2)

    # create a new mesh object
    if mesh_type == 'regular':
        mesh = openmc.RegularMesh()
        ll = np.asarray([0.]*3)
        width = np.asarray([0.5]*3)
        mesh.lower_left = ll
        mesh.width = width
        mesh.dimension = (5, 7, 9)

        # spot check that an element has the correct vertex coordinates asociated with it
        # (using zero-indexing here)
        exp_i_j_k = ll + np.asarray(ijk, dtype=float) * width
        np.testing.assert_equal(mesh.vertices[ijk], exp_i_j_k)

        # shift the mesh using the llc
        shift  = np.asarray((3.0, 6.0, 10.0))
        mesh.lower_left += shift
        np.testing.assert_equal(mesh.vertices[ijk], exp_i_j_k+shift)
    elif mesh_type == 'rectilinear':
        mesh = openmc.RectilinearMesh()
        w = np.asarray([0.5] * 3)
        ll = np.asarray([0.]*3)
        dims = (5, 7, 9)
        mesh.x_grid = np.linspace(ll[0], w[0]*dims[0], dims[0])
        mesh.y_grid = np.linspace(ll[1], w[1]*dims[1], dims[1])
        mesh.z_grid = np.linspace(ll[2], w[2]*dims[2], dims[2])
        exp_vert = np.asarray((mesh.x_grid[2], mesh.y_grid[3], mesh.z_grid[2]))
        np.testing.assert_equal(mesh.vertices[ijk], exp_vert)
    elif mesh_type == 'cylindrical':
        r_grid = np.linspace(0, 5, 10)
        z_grid = np.linspace(-10, 10, 20)
        phi_grid = np.linspace(0, 2*np.pi, 8)
        mesh = openmc.CylindricalMesh(r_grid=r_grid, z_grid=z_grid, phi_grid=phi_grid)
        exp_vert = np.asarray((mesh.r_grid[2], mesh.phi_grid[3], mesh.z_grid[2]))
        np.testing.assert_equal(mesh.vertices_cylindrical[ijk], exp_vert)
    elif mesh_type == 'spherical':
        r_grid = np.linspace(0, 13, 14)
        theta_grid = np.linspace(0, np.pi, 11)
        phi_grid = np.linspace(0, 2*np.pi, 7)
        mesh = openmc.SphericalMesh(r_grid=r_grid, theta_grid=theta_grid, phi_grid=phi_grid)
        exp_vert = np.asarray((mesh.r_grid[2], mesh.theta_grid[3], mesh.phi_grid[2]))
        np.testing.assert_equal(mesh.vertices_spherical[ijk], exp_vert)


def test_CylindricalMesh_get_indices_at_coords():
    # default origin (0, 0, 0) and default phi grid (0, 2*pi)
    mesh = openmc.CylindricalMesh(r_grid=(0, 5, 10), z_grid=(0, 5, 10))
    assert mesh.get_indices_at_coords([1, 0, 1]) == (0, 0, 0)
    assert mesh.get_indices_at_coords([6, 0, 1]) == (1, 0, 0)
    assert mesh.get_indices_at_coords([9, 0, 1]) == (1, 0, 0)
    assert mesh.get_indices_at_coords([0, 6, 0]) == (1, 0, 0)
    assert mesh.get_indices_at_coords([0, 9, 6]) == (1, 0, 1)
    assert mesh.get_indices_at_coords([-2, -2, 9]) == (0, 0, 1)

    with pytest.raises(ValueError):
        assert mesh.get_indices_at_coords([8, 8, 1])  # resulting r value to large
    with pytest.raises(ValueError):
        assert mesh.get_indices_at_coords([-8, -8, 1])  # resulting r value to large
    with pytest.raises(ValueError):
        assert mesh.get_indices_at_coords([1, 0, -1])  # z value below range
    with pytest.raises(ValueError):
        assert mesh.get_indices_at_coords([1, 0, 11])  # z value above range

    assert mesh.get_indices_at_coords([1, 1, 1]) == (0, 0, 0)

    # negative range on z grid
    mesh = openmc.CylindricalMesh(
        r_grid=(0, 5, 10),
        phi_grid=(0, 0.5 * pi, pi, 1.5 * pi, 1.9 * pi),
        z_grid=(-5, 0, 5, 10),
    )
    assert mesh.get_indices_at_coords([1, 1, 1]) == (0, 0, 1)  # first angle quadrant
    assert mesh.get_indices_at_coords([2, 2, 6]) == (0, 0, 2)  # first angle quadrant
    assert mesh.get_indices_at_coords([-2, 0.1, -1]) == (0, 1, 0)  # second angle quadrant
    assert mesh.get_indices_at_coords([-2, -0.1, -1]) == (0, 2, 0)  # third angle quadrant
    assert mesh.get_indices_at_coords([2, -0.9, -1]) == (0, 3, 0)  # forth angle quadrant

    with pytest.raises(ValueError):
        assert mesh.get_indices_at_coords([2, -0.1, 1])  # outside of phi range

    # origin of mesh not default
    mesh = openmc.CylindricalMesh(
        r_grid=(0, 5, 10),
        phi_grid=(0, 0.5 * pi, pi, 1.5 * pi, 1.9 * pi),
        z_grid=(-5, 0, 5, 10),
        origin=(100, 200, 300),
    )
    assert mesh.get_indices_at_coords([101, 201, 301]) == (0, 0, 1)  # first angle quadrant
    assert mesh.get_indices_at_coords([102, 202, 306]) == (0, 0, 2)  # first angle quadrant
    assert mesh.get_indices_at_coords([98, 200.1, 299]) == (0, 1, 0)  # second angle quadrant
    assert mesh.get_indices_at_coords([98, 199.9, 299]) == (0, 2, 0)  # third angle quadrant
    assert mesh.get_indices_at_coords([102, 199.1, 299]) == (0, 3, 0)  # forth angle quadrant


def test_mesh_name_roundtrip(run_in_tmpdir):

    mesh = openmc.RegularMesh()
    mesh.name = 'regular-mesh'
    mesh.lower_left = (-1, -1, -1)
    mesh.width = (1, 1, 1)
    mesh.dimension = (1, 1, 1)

    mesh_filter = openmc.MeshFilter(mesh)
    tally = openmc.Tally()
    tally.filters = [mesh_filter]
    tally.scores = ['flux']

    openmc.Tallies([tally]).export_to_xml()

    xml_tallies = openmc.Tallies.from_xml()

    mesh = xml_tallies[0].find_filter(openmc.MeshFilter).mesh
    assert mesh.name == 'regular-mesh'


def test_umesh_roundtrip(run_in_tmpdir, request):
    umesh = openmc.UnstructuredMesh(UMESH_DIR / 'test_mesh_tets.exo', 'moab')
    umesh.interface = 'xdg'
    umesh.output = True

    # create a tally using this mesh
    mf = openmc.MeshFilter(umesh)
    tally = openmc.Tally()
    tally.filters = [mf]
    tally.scores = ['flux']

    tallies = openmc.Tallies([tally])
    tallies.export_to_xml()

    xml_tallies = openmc.Tallies.from_xml()
    xml_tally = xml_tallies[0]
    xml_mesh = xml_tally.filters[0].mesh

    assert umesh.id == xml_mesh.id
    assert xml_mesh.interface == 'xdg'


@pytest.mark.parametrize('filename, library', [
    ('mesh.h5m', 'moab'), ('mesh.h5', 'moab'), ('mesh.vtk', 'moab'),
    ('mesh.e', 'libmesh'), ('mesh.exo', 'libmesh'), ('mesh.ex2', 'libmesh'),
    (Path('mesh.H5M'), 'moab'), (Path('mesh.EXO'), 'libmesh'),
])
def test_umesh_library_inference(filename, library):
    mesh = openmc.UnstructuredMesh(filename)
    assert mesh.library == library


def test_umesh_library_override():
    mesh = openmc.UnstructuredMesh('mesh.exo', 'moab')
    mesh.filename = 'mesh.unknown'
    assert mesh.library == 'moab'
    assert openmc.UnstructuredMesh('mesh.unknown', 'libmesh').library == 'libmesh'
    with pytest.raises(ValueError, match='Cannot infer mesh library'):
        openmc.UnstructuredMesh('mesh.unknown')


def test_umesh_interface_validation():
    umesh = openmc.UnstructuredMesh('mesh.h5m', 'moab')

    with pytest.raises(ValueError, match='interface'):
        umesh.interface = 'invalid'

    with pytest.raises(ValueError, match='library'):
        openmc.UnstructuredMesh('mesh.h5m', 'xdg')


@pytest.mark.parametrize('interface', ('native', 'xdg'))
def test_umesh_interface_hdf5(tmp_path, interface):
    with h5py.File(tmp_path / 'mesh.h5', 'w') as fh:
        group = fh.create_group('meshes/mesh 1')
        group['type'] = np.bytes_('unstructured')
        group['filename'] = np.bytes_('mesh.h5m')
        group['library'] = np.bytes_('moab')
        if interface != 'native':
            group['interface'] = np.bytes_(interface)
        group['volumes'] = [1.0]
        group['vertices'] = np.zeros((4, 3))
        group['connectivity'] = np.array([[0, 1, 2, 3, -1, -1, -1, -1]])
        group['element_types'] = [10]

        mesh = openmc.MeshBase.from_hdf5(group)

    assert mesh.interface == interface


def test_umesh_from_hdf5_without_filename(run_in_tmpdir):
    """An in-memory unstructured mesh has no source filename."""
    with h5py.File('mesh.h5', 'w') as f:
        group = f.create_group('mesh 1')
        group['type'] = np.bytes_('unstructured')
        group['library'] = np.bytes_('libmesh')
        group['volumes'] = [1.0]
        group['vertices'] = np.zeros((4, 3))
        group['connectivity'] = np.zeros((1, 8), dtype=int)
        group['element_types'] = [0]

        with openmc.config.patch('resolve_paths', True):
            mesh = openmc.MeshBase.from_hdf5(group)

    assert mesh.filename == Path()
    assert mesh.has_statepoint_data
    assert mesh.n_elements == 1


@pytest.fixture(scope='module')
def simple_umesh(request):
    """Fixture returning UnstructuredMesh with all attributes"""
    surf1 = openmc.Sphere(r=20.0, boundary_type="vacuum")
    material1 = openmc.Material()
    material1.add_element("H", 1.0)
    material1.set_density('g/cm3', 1.0)

    materials = openmc.Materials([material1])
    cell1 = openmc.Cell(region=-surf1, fill=material1)
    geometry = openmc.Geometry([cell1])

    umesh = openmc.UnstructuredMesh(
       filename=request.path.parent.parent
        / "regression_tests/external_moab/test_mesh_tets.h5m",
       library="moab",
       mesh_id=1
    )
    # setting ID to make it easier to get the mesh from the statepoint later
    mesh_filter = openmc.MeshFilter(umesh)

    # Create flux mesh tally to score alpha production
    mesh_tally = openmc.Tally(name="test_tally")
    mesh_tally.filters = [mesh_filter]
    mesh_tally.scores = ["total"]

    tallies = openmc.Tallies([mesh_tally])

    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.batches = 2
    settings.particles = 100
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((0.1, 0.1, 0.1))
    )

    model = openmc.Model(
        materials=materials, geometry=geometry, settings=settings, tallies=tallies
    )

    with change_directory(tmpdir=True):
        statepoint_file = model.run()
        with openmc.StatePoint(statepoint_file) as sp:
            return sp.meshes[1]


@pytest.mark.skipif(
    not openmc.lib.feature_enabled('dagmc'), reason="DAGMC not enabled."
)
@pytest.mark.parametrize('export_type', ('.vtk', '.vtu'))
def test_umesh(run_in_tmpdir, simple_umesh, export_type):
    """Performs a minimal UnstructuredMesh simulation, reads in the resulting
    statepoint file and writes the mesh data to vtk and vtkhdf files. It is
    necessary to read in the unstructured mesh from a statepoint file to ensure
    it has all the required attributes
    """
    # Get VTK modules
    vtkIOLegacy = pytest.importorskip("vtkmodules.vtkIOLegacy")
    vtkIOXML = pytest.importorskip("vtkmodules.vtkIOXML")

    # Sample some random data and write to VTK
    rng = np.random.default_rng()
    ref_data = rng.random(simple_umesh.dimension)
    filename = f"test_mesh{export_type}"
    simple_umesh.write_data_to_vtk(datasets={"mean": ref_data}, filename=filename)

    assert Path(filename).exists()

    if export_type == ".vtk":
        reader = vtkIOLegacy.vtkGenericDataObjectReader()
    elif export_type == ".vtu":
        reader = vtkIOXML.vtkXMLGenericDataObjectReader()
    reader.SetFileName(str(filename))
    reader.Update()

    # Get mean from file and make sure it matches the original data divided
    # by the element volumes (volume normalization is on by default)
    arr = reader.GetOutput().GetCellData().GetArray("mean")
    mean = np.array([arr.GetTuple1(i) for i in range(ref_data.size)])
    np.testing.assert_almost_equal(mean, ref_data / simple_umesh.volumes)

    # attempt to apply a dataset with an improper size to a VTK write
    with pytest.raises(ValueError, match='Cannot apply dataset "mean"'):
        simple_umesh.write_data_to_vtk(datasets={'mean': ref_data[:-2]}, filename=filename)


vtkhdf_tests = [
    (
        UMESH_DIR / "test_mesh_dagmc_tets.vtk",
        "moab"
    ),
    (
        UMESH_DIR / "test_mesh_hexes.exo",
        "libmesh"
    )
]
@pytest.mark.parametrize('mesh_file, mesh_library', vtkhdf_tests)
def test_write_vtkhdf(mesh_file, mesh_library, request, run_in_tmpdir):
    """Performs a minimal UnstructuredMesh simulation, reads in the resulting
    statepoint file and writes the mesh data to vtk and vtkhdf files. It is
    necessary to read in the unstructured mesh from a statepoint file to ensure
    it has all the required attributes
    """
    if mesh_library == 'moab' and not openmc.lib.feature_enabled('dagmc'):
        pytest.skip("DAGMC not enabled.")
    if mesh_library == 'libmesh' and not openmc.lib.feature_enabled('libmesh'):
        pytest.skip("LibMesh not enabled.")

    model = openmc.Model()

    surf1 = openmc.Sphere(r=1000.0, boundary_type="vacuum")
    cell1 = openmc.Cell(region=-surf1)
    model.geometry = openmc.Geometry([cell1])

    umesh = openmc.UnstructuredMesh(
        request.path.parent / mesh_file,
        mesh_library,
        mesh_id = 1
    )
    mesh_filter = openmc.MeshFilter(umesh)

    # Create flux mesh tally to score alpha production
    mesh_tally = openmc.Tally(name="test_tally")
    mesh_tally.filters = [mesh_filter]
    mesh_tally.scores = ["flux"]
    if mesh_library == "libmesh":
        mesh_tally.estimator = "collision"

    model.tallies = [mesh_tally]

    model.settings.run_mode = "fixed source"
    model.settings.batches = 2
    model.settings.particles = 10

    statepoint_file = model.run()

    with openmc.StatePoint(statepoint_file) as statepoint:
        my_tally = statepoint.get_tally(name="test_tally")

    umesh_from_sp = statepoint.meshes[umesh.id]

    datasets={
        "mean": my_tally.mean.flatten(),
        "std_dev": my_tally.std_dev.flatten()
    }

    umesh_from_sp.write_data_to_vtk(datasets=datasets, filename="test_mesh.vtkhdf")
    umesh_from_sp.write_data_to_vtk(datasets=datasets, filename="test_mesh.vtk")

    with pytest.raises(ValueError, match="Unsupported file extension"):
        # Supported file extensions are vtk or vtkhdf, not hdf5, so this should raise an error
        umesh_from_sp.write_data_to_vtk(
            datasets=datasets,
            filename="test_mesh.hdf5",
        )
    with pytest.raises(ValueError, match="Cannot apply dataset"):
        # The shape of the data should match the shape of the mesh, so this should raise an error
        umesh_from_sp.write_data_to_vtk(
            datasets={'incorrectly_shaped_data': np.array(([1,2,3]))},
            filename="test_mesh_incorrect_shape.vtkhdf",
        )

    assert Path("test_mesh.vtk").exists()
    assert Path("test_mesh.vtkhdf").exists()

    # just ensure we can open the file without error
    with h5py.File("test_mesh.vtkhdf", "r"):
        ...

    import vtk
    reader = vtk.vtkHDFReader()
    reader.SetFileName("test_mesh.vtkhdf")
    reader.Update()

    # Get mean from file and make sure it matches original data
    num_elements = reader.GetOutput().GetNumberOfCells()
    assert num_elements == umesh_from_sp.n_elements

    num_vertices = reader.GetOutput().GetNumberOfPoints()
    assert num_vertices == umesh_from_sp.vertices.shape[0]

    arr = reader.GetOutput().GetCellData().GetArray("mean")
    mean = np.array([arr.GetTuple1(i) for i in range(my_tally.mean.size)])
    np.testing.assert_almost_equal(mean, my_tally.mean.flatten()/umesh_from_sp.volumes)

    arr = reader.GetOutput().GetCellData().GetArray("std_dev")
    std_dev = np.array([arr.GetTuple1(i) for i in range(my_tally.std_dev.size)])
    np.testing.assert_almost_equal(std_dev, my_tally.std_dev.flatten()/umesh_from_sp.volumes)


@pytest.mark.parametrize(
    'mesh_library, interface, mesh_file, flip, multiplier',
    [
        # 6600 of the 12000 tets in this file list their nodes in reverse order
        ('moab', 'native',
         UMESH_DIR.parent / 'external_moab' / 'test_mesh_tets.h5m',
         False, 1.0),
        ('libmesh', 'native', UMESH_DIR / 'test_mesh_tets.exo', False, 1.0),
        ('libmesh', 'native', UMESH_DIR / 'test_mesh_tets.exo', True, 2.0),
        ('libmesh', 'xdg', UMESH_DIR / 'test_mesh_tets.exo', True, 2.0),
    ],
    ids=['moab-reversed', 'libmesh', 'libmesh-reversed-scaled',
         'xdg-reversed-scaled']
)
def test_umesh_volumes(
        mesh_library, interface, mesh_file, flip, multiplier, run_in_tmpdir):
    """Element volumes are positive whatever the node order of the elements,
    and are scaled by the length multiplier only if one is set. Each mesh
    fills a cube with sides of 20 cm.
    """
    if mesh_library == 'moab' and not openmc.lib.feature_enabled('dagmc'):
        pytest.skip("DAGMC not enabled.")
    if mesh_library == 'libmesh' and not openmc.lib.feature_enabled('libmesh'):
        pytest.skip("LibMesh not enabled.")
    if interface == 'xdg' and not openmc.lib.feature_enabled('xdg'):
        pytest.skip("XDG not enabled.")

    if flip:
        # Reverse the node order of every element in a copy of the mesh
        shutil.copy(mesh_file, 'flipped.exo')
        with netcdf_file('flipped.exo', 'a', mmap=False) as exodus:
            connect = exodus.variables['connect1']
            connect[:] = connect[:][:, [1, 0, 2, 3]]
        mesh_file = 'flipped.exo'

    umesh = openmc.UnstructuredMesh(
        mesh_file, mesh_library, length_multiplier=multiplier)
    umesh.interface = interface
    tally = openmc.Tally()
    tally.filters = [openmc.MeshFilter(umesh)]
    tally.scores = ['flux']
    tally.estimator = 'collision'

    model = openmc.Model()
    sphere = openmc.Sphere(r=1000.0, boundary_type='vacuum')
    model.geometry = openmc.Geometry([openmc.Cell(region=-sphere)])
    model.tallies = [tally]
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 1
    model.settings.particles = 10

    with openmc.StatePoint(model.run()) as statepoint:
        volumes = statepoint.meshes[umesh.id].volumes

    assert np.all(volumes > 0.0)
    assert volumes.sum() == pytest.approx(8000.0 * multiplier**3)


def _umesh_from_statepoint_group(vertices, connectivity, element_types,
                                 volumes):
    """Load an unstructured mesh from a synthetic statepoint mesh group.

    The group provides the vertices and connectivity needed for VTK output,
    so tests using it do not require DAGMC or libMesh.
    """
    with h5py.File("statepoint_mesh.h5", "w") as f:
        group = f.create_group("mesh")
        group["library"] = b"moab"
        group["filename"] = b"mesh.h5m"
        group["volumes"] = volumes
        group["vertices"] = vertices
        group["connectivity"] = connectivity
        group["element_types"] = element_types
        return openmc.UnstructuredMesh.from_hdf5(group, mesh_id=None, name="")


def test_umesh_write_vtkhdf_points_precision(run_in_tmpdir):
    """Unstructured mesh VTKHDF output stores points in double precision."""
    # Two hexahedra and one tetrahedron far from the origin, where single
    # precision would round the coordinates
    cube = np.array([
        [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
        [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
        [2, 0, 0], [2, 1, 0], [2, 0, 1], [2, 1, 1],
    ], dtype=float)
    vertices = 1.0e3 + 1.234567e-4 + 1.0e-3 * cube
    connectivity = np.array([
        [0, 1, 2, 3, 4, 5, 6, 7],
        [1, 8, 9, 2, 5, 10, 11, 6],
        [0, 1, 3, 4, -1, -1, -1, -1],
    ])
    umesh = _umesh_from_statepoint_group(
        vertices, connectivity, element_types=[1, 1, 0],
        volumes=[1.0e-9, 1.0e-9, 1.0e-9 / 6],
    )

    data = np.array([1.0, 2.0, 3.0])
    umesh.write_data_to_vtk("umesh.vtkhdf", {"data": data},
                            volume_normalization=False)
    umesh.write_data_to_vtk("umesh_no_data.vtkhdf")

    with h5py.File("umesh.vtkhdf", "r") as f:
        root = f["VTKHDF"]
        assert root.attrs["Type"] == b"UnstructuredGrid"
        assert tuple(root.attrs["Version"]) == (2, 1)
        assert root["Points"].dtype == np.float64
        np.testing.assert_array_equal(root["Points"][()], vertices)
        np.testing.assert_array_equal(root["Offsets"][()], [0, 8, 16, 20])
        np.testing.assert_array_equal(root["Types"][()], [12, 12, 10])
        np.testing.assert_array_equal(root["CellData"]["data"][()], data)

    vtk = pytest.importorskip("vtk")
    reader = vtk.vtkHDFReader()
    reader.SetFileName("umesh.vtkhdf")
    reader.Update()
    assert reader.GetOutput().GetNumberOfCells() == 3


@pytest.mark.parametrize("suffix", [".vtk", ".vtkhdf"])
def test_umesh_write_vtk_keeps_caller_data(run_in_tmpdir, suffix):
    """Volume normalization leaves the caller's datasets unchanged.

    Writing the same datasets twice must normalize each file once.
    """
    vtk = pytest.importorskip("vtk") if suffix == ".vtk" else None
    cube = np.array([
        [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
        [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
        [2, 0, 0], [2, 1, 0], [2, 0, 1], [2, 1, 1],
    ], dtype=float)
    connectivity = [[0, 1, 2, 3, 4, 5, 6, 7], [1, 8, 9, 2, 5, 10, 11, 6]]
    # volumes differ so that each element has its own normalized value
    umesh = _umesh_from_statepoint_group(
        cube, connectivity, element_types=[1, 1], volumes=[2.0, 4.0])

    data = np.array([8.0, 8.0])
    for i in range(2):
        filename = f"umesh_{i}{suffix}"
        umesh.write_data_to_vtk(filename, {"data": data})
        np.testing.assert_array_equal(data, [8.0, 8.0])

        if suffix == ".vtkhdf":
            with h5py.File(filename, "r") as f:
                written = f["VTKHDF"]["CellData"]["data"][()]
        else:
            reader = vtk.vtkGenericDataObjectReader()
            reader.SetFileName(filename)
            reader.Update()
            array = reader.GetOutput().GetCellData().GetArray("data")
            written = [array.GetTuple1(n) for n in range(2)]
        np.testing.assert_allclose(written, [4.0, 2.0])


@pytest.mark.parametrize("suffix", [".vtk", ".vtu", ".vtkhdf"])
def test_umesh_write_vtk_coordinate_scale(run_in_tmpdir, suffix):
    """The coordinate_scale argument only multiplies the coordinates."""
    vtk = pytest.importorskip("vtk") if suffix != ".vtkhdf" else None
    cube = np.array([
        [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
        [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
        [2, 0, 0], [2, 1, 0], [2, 0, 1], [2, 1, 1],
    ], dtype=float)
    vertices = 100.0 + 50.0 * cube
    connectivity = [[0, 1, 2, 3, 4, 5, 6, 7], [1, 8, 9, 2, 5, 10, 11, 6]]
    umesh = _umesh_from_statepoint_group(
        vertices, connectivity, element_types=[1, 1], volumes=[2.0, 4.0])

    data = np.array([8.0, 8.0])
    filename = f"umesh{suffix}"
    scale = 0.01
    umesh.write_data_to_vtk(filename, {"data": data}, coordinate_scale=scale)

    if suffix == ".vtkhdf":
        with h5py.File(filename, "r") as f:
            points = f["VTKHDF"]["Points"][()]
            written = f["VTKHDF"]["CellData"]["data"][()]
    else:
        if suffix == ".vtk":
            reader = vtk.vtkGenericDataObjectReader()
        else:
            reader = vtk.vtkXMLGenericDataObjectReader()
        reader.SetFileName(filename)
        reader.Update()
        grid = reader.GetOutput()
        points = [grid.GetPoint(i) for i in range(grid.GetNumberOfPoints())]
        array = grid.GetCellData().GetArray("data")
        written = [array.GetTuple1(n) for n in range(2)]

    np.testing.assert_allclose(points, vertices * scale)
    # the data are still normalized by the element volumes in cm³ and the
    # mesh is left as it was
    np.testing.assert_allclose(written, [4.0, 2.0])
    np.testing.assert_array_equal(umesh.vertices, vertices)


def test_mesh_get_homogenized_materials():
    """Test the get_homogenized_materials method"""
    # Simple model with 1 cm of Fe56 next to 1 cm of H1
    fe = openmc.Material()
    fe.add_nuclide('Fe56', 1.0)
    fe.set_density('g/cm3', 5.0)
    h = openmc.Material()
    h.add_nuclide('H1', 1.0)
    h.set_density('g/cm3', 1.0)

    x0 = openmc.XPlane(-1.0, boundary_type='vacuum')
    x1 = openmc.XPlane(0.0)
    x2 = openmc.XPlane(1.0)
    x3 = openmc.XPlane(2.0, boundary_type='vacuum')
    cell1 = openmc.Cell(fill=fe, region=+x0 & -x1)
    cell2 = openmc.Cell(fill=h, region=+x1 & -x2)
    cell_empty = openmc.Cell(region=+x2 & -x3)
    model = openmc.Model(geometry=openmc.Geometry([cell1, cell2, cell_empty]))
    model.settings.particles = 1000
    model.settings.batches = 10

    mesh = openmc.RegularMesh()
    mesh.lower_left = (-1., -1., -1.)
    mesh.upper_right = (1., 1., 1.)
    mesh.dimension = (3, 1, 1)
    m1, m2, m3 = mesh.get_homogenized_materials(model, n_samples=10_000)

    # Left mesh element should be only Fe56
    assert m1.get_mass_density('Fe56') == pytest.approx(5.0)

    # Middle mesh element should be 50% Fe56 and 50% H1
    assert m2.get_mass_density('Fe56') == pytest.approx(2.5, rel=1e-2)
    assert m2.get_mass_density('H1') == pytest.approx(0.5, rel=1e-2)

    # Right mesh element should be only H1
    assert m3.get_mass_density('H1') == pytest.approx(1.0)

    mesh_void = openmc.RegularMesh()
    mesh_void.lower_left = (0.5, 0.5, -1.)
    mesh_void.upper_right = (1.5, 1.5, 1.)
    mesh_void.dimension = (1, 1, 1)
    m4, = mesh_void.get_homogenized_materials(model, n_samples=(100, 100, 0))

    # Mesh element that overlaps void should have half density
    assert m4.get_mass_density('H1') == pytest.approx(0.5, rel=1e-2)

    # If not including void, density of homogenized material should be same as
    # original material
    m5, = mesh_void.get_homogenized_materials(
        model, n_samples=1000, include_void=False)
    assert m5.get_mass_density('H1') == pytest.approx(1.0)


@pytest.fixture
def sphere_model():
    openmc.reset_auto_ids()
    # Model with three materials separated by planes x=0 and z=0
    mats = []
    for i in range(3):
        mat = openmc.Material()
        mat.add_nuclide('H1', 1.0)
        mat.set_density('g/cm3', float(i + 1))
        mats.append(mat)

    sph = openmc.Sphere(r=25.0, boundary_type='vacuum')
    x0 = openmc.XPlane(0.0)
    z0 = openmc.ZPlane(0.0)
    cell1 = openmc.Cell(fill=mats[0], region=-sph & +x0 & +z0)
    cell2 = openmc.Cell(fill=mats[1], region=-sph & -x0 & +z0)
    cell3 = openmc.Cell(fill=mats[2], region=-sph & -z0)
    model = openmc.Model()
    model.geometry = openmc.Geometry([cell1, cell2, cell3])
    model.materials = openmc.Materials(mats)
    return model


@pytest.mark.parametrize("n_rays", [1000, (10, 10, 0), (10, 0, 10), (0, 10, 10)])
def test_material_volumes_regular_mesh(sphere_model, n_rays):
    """Test the material_volumes method on a regular mesh"""
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-1., -1., -1.)
    mesh.upper_right = (1., 1., 1.)
    mesh.dimension = (2, 2, 2)
    volumes = mesh.material_volumes(sphere_model, n_rays)
    mats = sphere_model.materials
    np.testing.assert_almost_equal(volumes[mats[0].id], [0., 0., 0., 0., 0., 1., 0., 1.])
    np.testing.assert_almost_equal(volumes[mats[1].id], [0., 0., 0., 0., 1., 0., 1., 0.])
    np.testing.assert_almost_equal(volumes[mats[2].id], [1., 1., 1., 1., 0., 0., 0., 0.])
    assert volumes.by_element(4) == [(mats[1].id, 1.)]
    assert volumes.by_element(0) == [(mats[2].id, 1.)]


def test_material_volumes_outside_geometry():
    """Test a regular mesh that extends outside a spherical geometry."""
    openmc.reset_auto_ids()

    mat = openmc.Material()
    mat.add_nuclide('H1', 1.0)
    mat.set_density('g/cm3', 1.0)

    # In the first model, space outside the material sphere is undefined. In
    # the reference model, a larger void cell fully contains the mesh.
    inner = openmc.Sphere(r=1.0, boundary_type='vacuum')
    model = openmc.Model(
        geometry=openmc.Geometry([openmc.Cell(fill=mat, region=-inner)]),
        materials=[mat],
    )

    inner_ref = openmc.Sphere(r=1.0)
    outer_ref = openmc.Sphere(r=4.0, boundary_type='vacuum')
    model_ref = openmc.Model(
        geometry=openmc.Geometry([
            openmc.Cell(fill=mat, region=-inner_ref),
            openmc.Cell(region=+inner_ref & -outer_ref),
        ]),
        materials=[mat],
    )

    mesh = openmc.RegularMesh()
    mesh.lower_left = (-2.0, -2.0, -2.0)
    mesh.upper_right = (2.0, 2.0, 2.0)
    mesh.dimension = (4, 4, 4)

    kwargs = {
        'n_samples': (20, 20, 20),
        'max_materials': 2,
        'bounding_boxes': True,
        'output': False,
    }
    volumes = mesh.material_volumes(model, **kwargs)
    volumes_ref = mesh.material_volumes(model_ref, **kwargs)

    assert volumes.has_bounding_boxes
    assert volumes_ref.has_bounding_boxes

    found_material = False
    for i, element_volume in enumerate(mesh.volumes.ravel()):
        by_material = dict(volumes.by_element(i))
        by_material_ref = dict(volumes_ref.by_element(i))

        assert by_material.keys() == by_material_ref.keys()
        for material_id in by_material:
            assert by_material[material_id] == pytest.approx(
                by_material_ref[material_id], rel=1e-12, abs=1e-12)

        assert None in by_material
        assert sum(by_material.values()) == pytest.approx(element_volume)
        found_material |= mat.id in by_material

    assert found_material


@pytest.mark.skipif(not openmc.lib.feature_enabled('dagmc'), reason="DAGMC not enabled.")
def test_material_volumes_outside_dagmc_geometry():
    """Test a mesh extending outside a root DAGMC universe."""
    openmc.reset_auto_ids()

    dagmc_path = (Path(__file__).parents[1] /
                  'regression_tests/dagmc/legacy/dagmc.h5m')
    dagmc_universe = openmc.DAGMCUniverse(dagmc_path)

    fuel = openmc.Material(name='no-void fuel')
    fuel.add_nuclide('U235', 0.03)
    fuel.add_nuclide('U238', 0.97)
    fuel.add_nuclide('O16', 2.0)
    water = openmc.Material(name='41')
    water.add_nuclide('H1', 2.0)
    water.add_element('O', 1.0)

    model = openmc.Model(
        geometry=openmc.Geometry(dagmc_universe),
        materials=[fuel, water],
    )

    mesh = openmc.RegularMesh()
    mesh.lower_left = dagmc_universe.bounding_box.lower_left - 5.0
    mesh.upper_right = dagmc_universe.bounding_box.upper_right + 5.0
    mesh.dimension = (3, 3, 3)

    volumes = mesh.material_volumes(
        model, n_samples=(4, 4, 4), output=False)

    assert any(None in dict(volumes.by_element(i))
               for i in range(volumes.num_elements))
    for i, element_volume in enumerate(mesh.volumes.ravel()):
        assert sum(dict(volumes.by_element(i)).values()) == pytest.approx(
            element_volume)


def test_material_volumes_cylindrical_mesh(sphere_model):
    """Test the material_volumes method on a cylindrical mesh"""
    cyl_mesh = openmc.CylindricalMesh(
        [0., 1.], [-1., 0., 1.,], [0.0, pi/4, 3*pi/4, 5*pi/4, 7*pi/4, 2*pi])
    volumes = cyl_mesh.material_volumes(sphere_model, (0, 100, 100))
    mats = sphere_model.materials
    np.testing.assert_almost_equal(volumes[mats[0].id], [
        0., 0., 0., 0., 0.,
        pi/8, pi/8, 0., pi/8, pi/8
    ])
    np.testing.assert_almost_equal(volumes[mats[1].id], [
        0., 0., 0., 0., 0.,
        0., pi/8, pi/4, pi/8, 0.
    ])
    np.testing.assert_almost_equal(volumes[mats[2].id], [
        pi/8, pi/4, pi/4, pi/4, pi/8,
        0., 0., 0., 0., 0.
    ])


def test_mesh_material_volumes_serialize():
    materials = np.array([
        [1, -1, -2],
        [-1, -2, -2],
        [2, 1, -2],
        [2, -2, -2]
    ])
    volumes = np.array([
        [0.5, 0.5, 0.0],
        [1.0, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [1.0, 0.0, 0.0]
    ])
    volumes = openmc.MeshMaterialVolumes(materials, volumes)
    with TemporaryDirectory() as tmpdir:
        path = f'{tmpdir}/volumes.npz'
        volumes.save(path)
        new_volumes = openmc.MeshMaterialVolumes.from_npz(path)

    assert new_volumes.by_element(0) == [(1, 0.5), (None, 0.5)]
    assert new_volumes.by_element(1) == [(None, 1.0)]
    assert new_volumes.by_element(2) == [(2, 0.5), (1, 0.5)]
    assert new_volumes.by_element(3) == [(2, 1.0)]


def test_mesh_material_volumes_serialize_with_bboxes():
    materials = np.array([
        [1, -1, -2],
        [-1, -2, -2],
        [2, 1, -2],
        [2, -2, -2]
    ])
    volumes = np.array([
        [0.5, 0.5, 0.0],
        [1.0, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [1.0, 0.0, 0.0]
    ])

    # (xmin, ymin, zmin, xmax, ymax, zmax)
    bboxes = np.empty((4, 3, 6))
    bboxes[..., 0:3] = np.inf
    bboxes[..., 3:6] = -np.inf
    bboxes[0, 0] = [-1.0, -2.0, -3.0, 1.0, 2.0, 3.0]    # material 1
    bboxes[0, 1] = [-5.0, -6.0, -7.0, 5.0, 6.0, 7.0]    # void
    bboxes[1, 0] = [0.0, 0.0, 0.0, 10.0, 1.0, 2.0]      # void
    bboxes[2, 0] = [-1.0, -1.0, -1.0, 0.0, 0.0, 0.0]    # material 2
    bboxes[2, 1] = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]       # material 1
    bboxes[3, 0] = [-2.0, -2.0, -2.0, 2.0, 2.0, 2.0]    # material 2

    mmv = openmc.MeshMaterialVolumes(materials, volumes, bboxes)
    with TemporaryDirectory() as tmpdir:
        path = f'{tmpdir}/volumes_bboxes.npz'
        mmv.save(path)
        loaded = openmc.MeshMaterialVolumes.from_npz(path)

    assert loaded.has_bounding_boxes
    first = loaded.by_element(0, include_bboxes=True)[0][2]
    assert isinstance(first, openmc.BoundingBox)
    np.testing.assert_array_equal(first.lower_left, (-1.0, -2.0, -3.0))
    np.testing.assert_array_equal(first.upper_right, (1.0, 2.0, 3.0))

    second = loaded.by_element(0, include_bboxes=True)[1][2]
    assert isinstance(second, openmc.BoundingBox)
    np.testing.assert_array_equal(second.lower_left, (-5.0, -6.0, -7.0))
    np.testing.assert_array_equal(second.upper_right, (5.0, 6.0, 7.0))


def test_mesh_material_volumes_boundary_conditions(sphere_model):
    """Test the material volumes method using a regular mesh
    that overlaps with a vacuum boundary condition."""

    mesh = openmc.SphericalMesh.from_domain(sphere_model.geometry, dimension=(1, 1, 1))
    # extend mesh beyond the outer sphere surface to test rays crossing the boundary condition
    mesh.r_grid[-1] += 5.0

    # add a new cell to the modelthat occupies the outside of the sphere
    sphere_surfaces = list(filter(lambda s: isinstance(s, openmc.Sphere),
                            sphere_model.geometry.get_all_surfaces().values()))
    outer_cell = openmc.Cell(region=+sphere_surfaces[0])
    sphere_model.geometry.root_universe.add_cell(outer_cell)

    volumes = mesh.material_volumes(sphere_model, (0, 100, 100))
    sphere_volume = 4/3*np.pi*25**3
    mats = sphere_model.materials
    expected_volumes = [(mats[0].id, 0.25*sphere_volume),
                        (mats[1].id, 0.25*sphere_volume),
                        (mats[2].id, 0.5*sphere_volume),
                        (None, 4/3*np.pi*mesh.r_grid[-1]**3 - sphere_volume)]

    for evaluated, expected in zip(volumes.by_element(0), expected_volumes):
        assert evaluated[0] == expected[0]
        assert evaluated[1] == pytest.approx(expected[1], rel=1e-2)


def test_mesh_material_volumes_bounding_boxes():
    # Create a model with 8 spherical cells at known locations with random radii
    box = openmc.model.RectangularParallelepiped(
        -10, 10, -10, 10, -10, 10, boundary_type='vacuum')

    mat = openmc.Material()
    mat.add_nuclide('H1', 1.0)

    sph_cells = []
    for x, y, z in itertools.product((-5., 5.), repeat=3):
        mat_i = mat.clone()
        sph = openmc.Sphere(x, y, z, r=random.uniform(0.5, 1.5))
        sph_cells.append(openmc.Cell(region=-sph, fill=mat_i))
    background = openmc.Cell(region=-box & openmc.Intersection([~c.region for c in sph_cells]))

    model = openmc.Model()
    model.geometry = openmc.Geometry(sph_cells + [background])
    model.settings.particles = 1000
    model.settings.batches = 10

    # Create a one-element mesh that encompasses the entire geometry
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-10., -10., -10.)
    mesh.upper_right = (10., 10., 10.)
    mesh.dimension = (1, 1, 1)

    # Run material volume calculation with bounding boxes
    n_samples = (400, 400, 400)
    mmv = mesh.material_volumes(model, n_samples, max_materials=10, bounding_boxes=True)
    assert mmv.has_bounding_boxes

    # Create a mapping of material ID to bounding box
    bbox_by_mat = {
        mat_id: bbox
        for mat_id, vol, bbox in mmv.by_element(0, include_bboxes=True)
        if mat_id is not None and vol > 0.0
    }

    # Match the mesh ray spacing used for the bounding box estimator.
    tol = 0.5 * mesh.bounding_box.width[0] / n_samples[0]
    for cell in sph_cells:
        bbox = bbox_by_mat[cell.fill.id]
        cell_bbox = cell.bounding_box
        np.testing.assert_allclose(bbox.lower_left, cell_bbox.lower_left, atol=tol)
        np.testing.assert_allclose(bbox.upper_right, cell_bbox.upper_right, atol=tol)


def test_raytrace_mesh_infinite_loop(run_in_tmpdir):
    # Create a model with one large spherical cell
    sphere = openmc.Sphere(r=100, boundary_type='vacuum')
    cell = openmc.Cell(region=-sphere)
    model = openmc.Model()
    model.geometry = openmc.Geometry([cell])

    # Create a regular mesh and associated tally
    mesh_surface = openmc.RegularMesh()
    mesh_surface.lower_left = (-30, -30, 30)
    mesh_surface.upper_right = (30, 30, 60)
    mesh_surface.dimension = (1, 1, 1)
    reg_filter = openmc.MeshSurfaceFilter(mesh_surface)
    mesh_surface_tally = openmc.Tally()
    mesh_surface_tally.filters = [reg_filter]
    mesh_surface_tally.scores = ['current']
    model.tallies = [mesh_surface_tally]

    # Define a source such that the z position is on a mesh boundary with a very
    # small directional cosine in the z direction
    polar = openmc.stats.delta_function(1.75e-7)
    azimuthal = openmc.stats.Uniform(0.0, 2.0*pi)
    model.settings.source = openmc.IndependentSource(
        angle=openmc.stats.PolarAzimuthal(polar, azimuthal)
    )
    model.settings.run_mode = 'fixed source'
    model.settings.particles = 10
    model.settings.batches =  1

    # Run the model; this should not cause an infinite loop
    model.run()


def test_filter_time_mesh(run_in_tmpdir):
    """Test combination of TimeFilter and MeshFilter"""

    # Define material
    mat = openmc.Material()
    mat.add_nuclide('Fe56', 1.0)
    mat.set_density('g/cm3', 7.8)

    # Define geometry
    surf_Z1 = openmc.XPlane(x0=-1e10, boundary_type="reflective")
    surf_Z2 = openmc.XPlane(x0=1e10, boundary_type="reflective")
    cell_F = openmc.Cell(fill=mat, region=+surf_Z1 & -surf_Z2)
    model = openmc.Model()
    model.geometry = openmc.Geometry([cell_F])

    # Define settings
    model.settings.run_mode = "fixed source"
    model.settings.particles = 1000
    model.settings.batches = 20
    model.settings.output = {"tallies": False}
    model.settings.cutoff = {"time_neutron": 1e-7}

    # Define tallies

    # Create a mesh filter that can be used in a tally
    mesh = openmc.RegularMesh()
    mesh.dimension = (21, 1, 1)
    mesh.lower_left = (-20.5, -1e10, -1e10)
    mesh.upper_right = (20.5, 1e10, 1e10)
    time_grid = np.linspace(0.0, 1e-7, 21)

    mesh_filter = openmc.MeshFilter(mesh)
    time_filter = openmc.TimeFilter(time_grid)

    # Now use the mesh filter in a tally and indicate what scores are desired
    tally1 = openmc.Tally(name="collision")
    tally1.estimator = "collision"
    tally1.filters = [time_filter, mesh_filter]
    tally1.scores = ["flux"]
    tally2 = openmc.Tally(name="tracklength")
    tally2.estimator = "tracklength"
    tally2.filters = [time_filter, mesh_filter]
    tally2.scores = ["flux"]
    model.tallies = openmc.Tallies([tally1, tally2])

    # Run and post-process
    model.run(apply_tally_results=True)

    # Get radial flux distribution
    flux_collision = tally1.mean.ravel()
    flux_collision_unc = tally1.std_dev.ravel()
    flux_tracklength = tally2.mean.ravel()
    flux_tracklength_unc = tally2.std_dev.ravel()

    # Construct arrays with uncertainties
    collision = uarray(flux_collision, flux_collision_unc)
    tracklength = uarray(flux_tracklength, flux_tracklength_unc)
    delta = collision - tracklength

    # Compute differences and standard deviations
    diff = nominal_values(delta)
    std_dev = std_devs(delta)

    # Exclude zero-uncertainty bins
    mask = std_dev > 0.0
    dof = int(np.sum(mask))

    # Global chi-square consistency test between collision and tracklength
    # estimators. Target false positive rate ~1e-4 (1 in 10,000)
    z = diff[mask] / std_dev[mask]
    chi2_stat = np.sum(z * z)
    alpha = 1.0e-4
    crit = chi2.ppf(1 - alpha, dof)
    assert chi2_stat < crit, (
        f"Collision vs tracklength tallies disagree: chi2={chi2_stat:.2f} "
        f">= {crit=:.2f} ({dof=}, {alpha=})"
    )


def test_regular_mesh_get_indices_at_coords():
    """Test get_indices_at_coords method for RegularMesh"""
    # Create a 10x10x10 mesh from (0,0,0) to (1,1,1)
    # Each voxel is 0.1 x 0.1 x 0.1
    mesh = openmc.RegularMesh()
    mesh.lower_left = (0, 0, 0)
    mesh.upper_right = (1, 1, 1)
    mesh.dimension = [10, 10, 10]

    # Test lower-left corner maps to first voxel (0, 0, 0)
    assert mesh.get_indices_at_coords([0.0, 0.0, 0.0]) == (0, 0, 0)

    # Test centroid of first voxel
    # Voxel 0 spans [0.0, 0.1], so centroid is at 0.05
    assert mesh.get_indices_at_coords([0.05, 0.05, 0.05]) == (0, 0, 0)

    # Test centroid of last voxel maps correctly
    # Voxel 9 spans [0.9, 1.0], so centroid is at 0.95
    assert mesh.get_indices_at_coords([0.95, 0.95, 0.95]) == (9, 9, 9)

    # Test a middle voxel
    # Voxel 4 spans [0.4, 0.5], so 0.45 should map to it
    assert mesh.get_indices_at_coords([0.45, 0.45, 0.45]) == (4, 4, 4)

    # Test mixed indices
    assert mesh.get_indices_at_coords([0.05, 0.45, 0.95]) == (0, 4, 9)
    assert mesh.get_indices_at_coords([0.95, 0.05, 0.45]) == (9, 0, 4)

    # Test coordinates outside mesh bounds raise ValueError
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([-0.5, 0.5, 0.5])
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([1.5, 0.5, 0.5])
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([0.5, -0.5, 0.5])
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([0.5, 1.5, 0.5])
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([0.5, 0.5, -0.5])
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([0.5, 0.5, 1.5])

    # Test that results match expected dimensionality (3D mesh returns 3-tuple)
    result = mesh.get_indices_at_coords([0.5, 0.5, 0.5])
    assert isinstance(result, tuple)
    assert len(result) == 3

    # Test that indices can be used directly with centroids array
    idx = mesh.get_indices_at_coords([0.95, 0.95, 0.95])
    centroid = mesh.centroids[idx]
    np.testing.assert_array_almost_equal(centroid, [0.95, 0.95, 0.95])

    # Test with a 2D mesh
    mesh_2d = openmc.RegularMesh()
    mesh_2d.lower_left = (0, 0)
    mesh_2d.upper_right = (1, 1)
    mesh_2d.dimension = [10, 10]
    result_2d = mesh_2d.get_indices_at_coords([0.5, 0.5, 999.0])
    assert isinstance(result_2d, tuple)
    assert len(result_2d) == 2
    assert result_2d == (5, 5)

    # Test with a 1D mesh
    mesh_1d = openmc.RegularMesh()
    mesh_1d.lower_left = [0]
    mesh_1d.upper_right = [1]
    mesh_1d.dimension = [10]
    result_1d = mesh_1d.get_indices_at_coords([0.5, 999.0, 999.0])
    assert isinstance(result_1d, tuple)
    assert len(result_1d) == 1
    assert result_1d == (5,)


def test_rectilinear_mesh_get_indices_at_coords():
    """Test get_indices_at_coords method for RectilinearMesh"""
    # Create a 3x2x2 rectilinear mesh with non-uniform spacing
    mesh = openmc.RectilinearMesh()
    mesh.x_grid = [0., 1., 5., 10.]
    mesh.y_grid = [-10., -5., 0.]
    mesh.z_grid = [-100., 0., 100.]

    # Test lower-left corner maps to first voxel (0, 0, 0)
    assert mesh.get_indices_at_coords([0.0, -10., -100.]) == (0, 0, 0)

    # Test centroid of first voxel
    assert mesh.get_indices_at_coords([0.5, -7.5, -50.]) == (0, 0, 0)

    # Test centroid of last voxel maps correctly
    assert mesh.get_indices_at_coords([7.5, -2.5, 50.]) == (2, 1, 1)

    # Test upper_right corner maps to last voxel
    assert mesh.get_indices_at_coords([10., 0., 100.]) == (2, 1, 1)

    # Test a middle voxel
    assert mesh.get_indices_at_coords([2., -5., 0.]) == (1, 1, 1)

    # Test coordinates outside mesh bounds raise ValueError
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([-0.5, 0.5, 0.5])
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([1.5, 0.5, 0.5])
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([0.5, -0.5, 110.])
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([0.5, -20., 110.])


def test_SphericalMesh_get_indices_at_coords():
    """Test get_indices_at_coords method for SphericalMesh"""

    # Basic mesh with default phi and theta grids (single angular bin)
    mesh = openmc.SphericalMesh(r_grid=(0, 5, 10))

    assert mesh.get_indices_at_coords([3, 0, 0]) == (0, 0, 0)
    assert mesh.get_indices_at_coords([0, 0, 3]) == (0, 0, 0)
    assert mesh.get_indices_at_coords([0, 0, -3]) == (0, 0, 0)
    assert mesh.get_indices_at_coords([7, 0, 0]) == (1, 0, 0)
    assert mesh.get_indices_at_coords([10, 0, 0]) == (1, 0, 0)

    # Out-of-bounds r
    with pytest.raises(ValueError):
        mesh.get_indices_at_coords([11, 0, 0])

    mesh2 = openmc.SphericalMesh(r_grid=(2, 5, 10))
    with pytest.raises(ValueError):
        mesh2.get_indices_at_coords([1, 0, 0])

    # Multi-bin angular grids: use points clearly inside bins
    mesh3 = openmc.SphericalMesh(
        r_grid=(0, 5, 10),
        theta_grid=(0, pi/4, pi/2, pi),
        phi_grid=(0, pi/2, pi, 3*pi/2, 2*pi)
    )

    # Near z-axis: theta~0 -> bin 0
    assert mesh3.get_indices_at_coords([0.01, 0, 3]) == (0, 0, 0)

    # theta in (0, pi/4) -> bin 0: [1, 0, 2] theta=arccos(2/sqrt(5))~0.46
    assert mesh3.get_indices_at_coords([1, 0, 2]) == (0, 0, 0)

    # theta in (pi/4, pi/2) -> bin 1: [2, 0, 1] theta=arccos(1/sqrt(5))~1.107
    assert mesh3.get_indices_at_coords([2, 0, 1]) == (0, 1, 0)

    # theta in (pi/2, pi) -> bin 2: [1, 0, -2] theta=arccos(-2/sqrt(5))~2.034
    assert mesh3.get_indices_at_coords([1, 0, -2]) == (0, 2, 0)

    # phi in (pi/2, pi) -> bin 1: [-1, 1, 0.5]
    assert mesh3.get_indices_at_coords([-1, 1, 0.5]) == (0, 1, 1)

    # phi in (pi, 3*pi/2) -> bin 2: [-1, -1, 0.5]
    assert mesh3.get_indices_at_coords([-1, -1, 0.5]) == (0, 1, 2)

    # phi in (3*pi/2, 2*pi) -> bin 3: [1, -1, 0.5]
    assert mesh3.get_indices_at_coords([1, -1, 0.5]) == (0, 1, 3)

    # Non-default origin
    mesh4 = openmc.SphericalMesh(
        r_grid=(0, 5, 10),
        origin=(100, 200, 300)
    )

    assert mesh4.get_indices_at_coords([103, 200, 300]) == (0, 0, 0)
    assert mesh4.get_indices_at_coords([100, 200, 307]) == (1, 0, 0)

    with pytest.raises(ValueError):
        mesh4.get_indices_at_coords([111, 200, 300])

    # Degenerate case: point at origin with r_grid starting at 0
    mesh5 = openmc.SphericalMesh(r_grid=(0, 5))
    assert mesh5.get_indices_at_coords([0, 0, 0]) == (0, 0, 0)

    # Out-of-bounds theta: restricted theta grid
    mesh6 = openmc.SphericalMesh(
        r_grid=(0, 10),
        theta_grid=(0, pi/4)
    )
    with pytest.raises(ValueError):
        mesh6.get_indices_at_coords([5, 0, 0])  # theta=pi/2 > pi/4

    # Out-of-bounds phi: restricted phi grid
    mesh7 = openmc.SphericalMesh(
        r_grid=(0, 10),
        phi_grid=(0, pi/2)
    )
    with pytest.raises(ValueError):
        mesh7.get_indices_at_coords([-5, 0, 0])  # phi=pi > pi/2

    # Diagonal point: verify r, theta, phi all computed correctly
    r = 6.0
    val = r / sqrt(3)
    result = mesh3.get_indices_at_coords([val, val, val])
    assert result[0] == 1  # r=6 in second bin [5, 10]
    assert result[1] == 1  # theta=arccos(1/sqrt(3))~0.955, in (pi/4, pi/2)
    assert result[2] == 0  # phi=pi/4, in [0, pi/2)


# Six axis directions, used as a small angular mesh
OCTAHEDRON = np.array([
    [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0], [0.0, -1.0, 0.0],
    [0.0, 0.0, 1.0], [0.0, 0.0, -1.0],
])


def test_unit_sphere_pointset_properties():
    mesh = openmc.UnitSpherePointset(OCTAHEDRON)
    assert isinstance(mesh, openmc.AngularMesh)
    assert mesh.n_elements == 6
    assert mesh.dimension == (6,)
    assert mesh.indices == [(i,) for i in range(6)]
    assert mesh.axis_labels == ('element_index',)
    np.testing.assert_array_equal(mesh.lower_left, [-1.0, -1.0, -1.0])
    np.testing.assert_array_equal(mesh.upper_right, [1.0, 1.0, 1.0])
    list_mesh = openmc.UnitSpherePointset(OCTAHEDRON.tolist())
    np.testing.assert_array_equal(list_mesh.points, OCTAHEDRON)

    # points must be an (N, 3) array
    with pytest.raises(ValueError):
        openmc.UnitSpherePointset(np.ones((4, 2)))
    with pytest.raises(ValueError):
        openmc.UnitSpherePointset([[1.0, 0.0, 0.0], [0.0, 1.0]])
    with pytest.raises(ValueError):
        mesh.points = np.ones(6)


def test_unit_sphere_pointset_duplicates():
    # Points within a distance of 1e-4 of an earlier point are removed with a
    # warning
    near = np.array([1.0, 5.0e-5, 0.0])
    near /= np.linalg.norm(near)
    points = np.vstack([OCTAHEDRON, OCTAHEDRON[0], near])
    with pytest.warns(UserWarning, match='Removed 2 point'):
        mesh = openmc.UnitSpherePointset(points)
    np.testing.assert_array_equal(mesh.points, OCTAHEDRON)

    # A point is only compared against points that are kept. Here the third
    # point is within the tolerance of the removed second point, but not of
    # the first, so it should be kept.
    def unit(y):
        v = np.array([1.0, y, 0.0])
        return v / np.linalg.norm(v)
    with pytest.warns(UserWarning, match='Removed 1 point'):
        mesh = openmc.UnitSpherePointset([unit(0.0), unit(5.0e-5),
                                          unit(1.5e-4)])
    assert mesh.n_elements == 2

    # These differ by less than 1e-4 in every coordinate, but are more than 
    # 1e-4 apart, so both should be kept
    a = np.array([1.0, 1.0, -2.0]) / np.sqrt(6.0)
    b = a + 0.9e-4 * np.array([1.0, -1.0, 0.0])
    b /= np.linalg.norm(b)
    assert np.abs(b - a).max() < 1e-4 < np.linalg.norm(b - a)
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        mesh = openmc.UnitSpherePointset([a, b])
    assert mesh.n_elements == 2


def test_unit_sphere_pointset_xml_roundtrip(run_in_tmpdir):
    mesh = openmc.UnitSpherePointset(OCTAHEDRON, name='pointset')
    elem = mesh.to_xml_element()
    assert elem.get('type') == 'angular_pointset'

    new_mesh = openmc.MeshBase.from_xml_element(elem)
    assert isinstance(new_mesh, openmc.UnitSpherePointset)
    assert new_mesh.id == mesh.id
    assert new_mesh.name == 'pointset'
    np.testing.assert_allclose(new_mesh.points, OCTAHEDRON)

    tally = openmc.Tally()
    tally.filters = [openmc.MeshAngularFilter(mesh)]
    tally.scores = ['flux']
    openmc.Tallies([tally]).export_to_xml()
    xml_tallies = openmc.Tallies.from_xml()
    xml_mesh = xml_tallies[0].find_filter(openmc.MeshAngularFilter).mesh
    assert isinstance(xml_mesh, openmc.UnitSpherePointset)
    assert xml_mesh.name == 'pointset'
    np.testing.assert_allclose(xml_mesh.points, OCTAHEDRON)


def test_angular_mesh_material_methods_raise():
    """Material homogenization and volumes are undefined over directions"""
    mesh = openmc.UnitSpherePointset(OCTAHEDRON)
    model = openmc.Model()
    with pytest.raises(NotImplementedError):
        mesh.get_homogenized_materials(model)
    with pytest.raises(NotImplementedError):
        mesh.material_volumes(model)


def _octant_triangles():
    """Return the eight octant triangles of an octahedron, ordered
    counterclockwise as seen from outside the unit sphere, and their signs"""
    triangles = []
    signs = []
    for sx, sy, sz in itertools.product((-1, 1), repeat=3):
        verts = [[sx, 0.0, 0.0], [0.0, sy, 0.0], [0.0, 0.0, sz]]
        if sx*sy*sz < 0:
            verts[0], verts[1] = verts[1], verts[0]
        triangles.append(openmc.SphericalTriangle(np.array(verts)))
        signs.append((sx, sy, sz))
    return triangles, np.array(signs)


def test_unit_sphere_triangular_mesh_properties():
    triangles, signs = _octant_triangles()

    # Verify each octant covers one eighth of the unit sphere
    for tri in triangles:
        assert tri.area == pytest.approx(pi/2)

    mesh = openmc.UnitSphereTriangularMesh(triangles)
    assert isinstance(mesh, openmc.AngularMesh)
    assert mesh.n_elements == 8
    assert mesh.dimension == (8,)
    assert mesh.indices == [(i,) for i in range(8)]
    assert mesh.axis_labels == ('element_index',)
    np.testing.assert_array_equal(mesh.lower_left, [-1.0, -1.0, -1.0])
    np.testing.assert_array_equal(mesh.upper_right, [1.0, 1.0, 1.0])
    assert mesh.volumes.sum() == pytest.approx(4*pi)
    np.testing.assert_allclose(mesh.centroids, signs / sqrt(3))
    np.testing.assert_array_equal(
        np.unique(mesh.vertices, axis=0), np.unique(OCTAHEDRON, axis=0))

    # Fewer than four triangles cannot tile the unit sphere
    with pytest.raises(ValueError):
        openmc.UnitSphereTriangularMesh(triangles[:3])
    with pytest.raises(TypeError):
        openmc.UnitSphereTriangularMesh(OCTAHEDRON)


def test_unit_sphere_triangular_mesh_xml_roundtrip(run_in_tmpdir):
    triangles, _ = _octant_triangles()
    mesh = openmc.UnitSphereTriangularMesh(triangles, name='triangles')
    elem = mesh.to_xml_element()
    assert elem.get('type') == 'angular_triangular'

    new_mesh = openmc.MeshBase.from_xml_element(elem)
    assert isinstance(new_mesh, openmc.UnitSphereTriangularMesh)
    assert new_mesh.id == mesh.id
    assert new_mesh.name == 'triangles'
    for new_tri, tri in zip(new_mesh.triangles, mesh.triangles):
        np.testing.assert_allclose(new_tri.vertices, tri.vertices)
        assert new_tri.area == pytest.approx(tri.area)

    angle = openmc.stats.MeshAngular(mesh)
    settings = openmc.Settings()
    settings.source = openmc.IndependentSource(angle=angle)
    settings.export_to_xml()
    xml_settings = openmc.Settings.from_xml()
    xml_mesh = xml_settings.source[0].angle.mesh
    assert isinstance(xml_mesh, openmc.UnitSphereTriangularMesh)
    assert xml_mesh.id == mesh.id
    np.testing.assert_allclose(xml_mesh.volumes, mesh.volumes)


@pytest.mark.parametrize('method, n_per_cell', [
    ('delaunay', 3), ('ear clipping', 3), ('star', 5)
])
def test_triangulate_unit_sphere_mesh(method, n_per_cell):
    # The Voronoi cells of the 12 vertices of an icosahedron are pentagons,
    # which are split into 3 triangles, or 5 with the star method
    points = openmc.model.icosphere_sn(1, 'vertices')
    n_points = len(points)
    pointset = openmc.UnitSpherePointset(points)
    mesh = openmc.triangulate_unit_sphere_mesh(pointset, method=method)
    assert isinstance(mesh, openmc.UnitSphereTriangularMesh)
    assert mesh.n_elements == n_per_cell * n_points
    assert np.all(mesh.volumes > 0.0)
    assert mesh.volumes.sum() == pytest.approx(4*pi)

    # vertex ordering: counterclockwise as seen from outside
    for tri in mesh.triangles:
        a, b, c = tri.vertices
        assert np.dot(a, np.cross(b, c)) > 0.0

    # Verify extensive data is split among the triangles in proportion to area 
    # and intensive data is copied to each triangle
    data = np.column_stack([np.arange(1.0, n_points + 1), np.ones(n_points)])
    mesh, new_data, parent = openmc.triangulate_unit_sphere_mesh(
        pointset, data=data, broadcast_data=np.arange(n_points), method=method)
    assert new_data.shape == (mesh.n_elements, 2)
    assert parent.shape == (mesh.n_elements,)
    np.testing.assert_array_equal(
        np.bincount(parent), np.full(n_points, n_per_cell))
    for i in range(n_points):
        in_cell = parent == i
        np.testing.assert_allclose(new_data[in_cell].sum(axis=0), data[i])
        np.testing.assert_allclose(
            new_data[in_cell, 0] / data[i, 0],
            mesh.volumes[in_cell] / mesh.volumes[in_cell].sum())


def test_triangulate_unit_sphere_mesh_invalid():
    pointset = openmc.UnitSpherePointset(openmc.model.icosphere_sn(1))
    n_points = len(pointset.points)
    with pytest.raises(TypeError):
        openmc.triangulate_unit_sphere_mesh(openmc.RegularMesh())
    with pytest.raises(ValueError, match='not a recognized'):
        openmc.triangulate_unit_sphere_mesh(pointset, method='voronoi')
    with pytest.raises(ValueError, match='First dimension of data'):
        openmc.triangulate_unit_sphere_mesh(
            pointset, data=np.ones(n_points + 1))
    with pytest.raises(ValueError, match='First dimension of broadcast_data'):
        openmc.triangulate_unit_sphere_mesh(
            pointset, broadcast_data=np.ones(n_points - 1))
