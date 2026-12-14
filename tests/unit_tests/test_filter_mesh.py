import math

import numpy as np
import pytest
from uncertainties import unumpy

import openmc


def test_spherical_mesh_estimators(run_in_tmpdir):
    """Test that collision/tracklength estimators agree for SphericalMesh"""

    mat = openmc.Material()
    mat.add_nuclide('U235', 1.0)
    mat.set_density('g/cm3', 10.0)

    sphere = openmc.Sphere(r=10.0, boundary_type='vacuum')
    cell = openmc.Cell(fill=mat, region=-sphere)
    model = openmc.Model()
    model.geometry = openmc.Geometry([cell])
    model.settings.particles = 1_000
    model.settings.inactive = 10
    model.settings.batches = 20

    sph_mesh = openmc.SphericalMesh(
        r_grid=np.linspace(0.0, 5.0**3, 20)**(1/3)
    )
    tally1 = openmc.Tally()
    tally1.filters = [openmc.MeshFilter(sph_mesh)]
    tally1.scores = ['flux']
    tally1.estimator = 'collision'

    sph_mesh = openmc.SphericalMesh(
        r_grid=np.linspace(0.0, 5.0**3, 20)**(1/3)
    )
    tally2 = openmc.Tally()
    tally2.filters = [openmc.MeshFilter(sph_mesh)]
    tally2.scores = ['flux']
    tally2.estimator = 'tracklength'

    model.tallies = openmc.Tallies([tally1, tally2])

    # Run OpenMC
    sp_filename = model.run()

    # Get radial flux distribution
    with openmc.StatePoint(sp_filename) as sp:
        flux_collision = sp.tallies[tally1.id].mean.ravel()
        flux_collision_unc = sp.tallies[tally1.id].std_dev.ravel()
        flux_tracklength = sp.tallies[tally2.id].mean.ravel()
        flux_tracklength_unc = sp.tallies[tally2.id].std_dev.ravel()

    # Construct arrays with uncertainties
    collision = unumpy.uarray(flux_collision, flux_collision_unc)
    tracklength = unumpy.uarray(flux_tracklength, flux_tracklength_unc)
    delta = collision - tracklength

    # Check that difference is within uncertainty
    diff = unumpy.nominal_values(delta)
    std_dev = unumpy.std_devs(delta)
    assert np.all(diff < 3*std_dev)


def test_cylindrical_mesh_estimators(run_in_tmpdir):
    """Test that collision/tracklength estimators agree for CylindricalMesh"""

    mat = openmc.Material()
    mat.add_nuclide('U235', 1.0)
    mat.set_density('g/cm3', 10.0)

    cyl = openmc.model.RightCircularCylinder((0., 0., -5.), 10., 10.0,
                                             boundary_type='vacuum')
    cell = openmc.Cell(fill=mat, region=-cyl)
    model = openmc.Model()
    model.geometry = openmc.Geometry([cell])
    model.settings.particles = 1_000
    model.settings.inactive = 10
    model.settings.batches = 20

    cyl_mesh = openmc.CylindricalMesh(
        r_grid=np.linspace(0.0, 5.0**3, 20)**(1/3),
        z_grid=[-5., 5.]
    )
    tally1 = openmc.Tally()
    tally1.filters = [openmc.MeshFilter(cyl_mesh)]
    tally1.scores = ['flux']
    tally1.estimator = 'collision'

    cyl_mesh = openmc.CylindricalMesh(
        r_grid=np.linspace(0.0, 5.0**3, 20)**(1/3),
        z_grid=[-5., 5.]
    )
    tally2 = openmc.Tally()
    tally2.filters = [openmc.MeshFilter(cyl_mesh)]
    tally2.scores = ['flux']
    tally2.estimator = 'tracklength'

    model.tallies = openmc.Tallies([tally1, tally2])

    # Run OpenMC
    sp_filename = model.run()

    # Get radial flux distribution
    with openmc.StatePoint(sp_filename) as sp:
        flux_collision = sp.tallies[tally1.id].mean.ravel()
        flux_collision_unc = sp.tallies[tally1.id].std_dev.ravel()
        flux_tracklength = sp.tallies[tally2.id].mean.ravel()
        flux_tracklength_unc = sp.tallies[tally2.id].std_dev.ravel()

    # Construct arrays with uncertainties
    collision = unumpy.uarray(flux_collision, flux_collision_unc)
    tracklength = unumpy.uarray(flux_tracklength, flux_tracklength_unc)
    delta = collision - tracklength

    # Check that difference is within uncertainty
    diff = unumpy.nominal_values(delta)
    std_dev = unumpy.std_devs(delta)
    assert np.all(diff < 3*std_dev)


@pytest.mark.parametrize("scale", [0.1, 1.0, 1e2, 1e4, 1e5])
def test_cylindrical_mesh_coincident(scale, run_in_tmpdir):
    """Test for cylindrical mesh boundary being coincident with a cell boundary"""

    fuel = openmc.Material()
    fuel.add_nuclide('U235', 1.)
    fuel.set_density('g/cm3', 4.5)

    zcyl = openmc.ZCylinder(r=1.25*scale)
    box = openmc.model.RectangularPrism(4*scale, 4*scale, boundary_type='reflective')
    cell1 = openmc.Cell(fill=fuel, region=-zcyl)
    cell2 = openmc.Cell(fill=None, region=+zcyl & -box)
    model = openmc.Model()
    model.geometry = openmc.Geometry([cell1, cell2])

    model.settings.particles = 100
    model.settings.batches = 10
    model.settings.inactive = 0

    cyl_mesh = openmc.CylindricalMesh(
        r_grid=[0., 1.25*scale],
        phi_grid=[0., 2*math.pi],
        z_grid=[-1e10, 1e10]
    )
    cyl_mesh_filter = openmc.MeshFilter(cyl_mesh)
    cell_filter = openmc.CellFilter([cell1])

    tally1 = openmc.Tally()
    tally1.filters = [cyl_mesh_filter]
    tally1.scores = ['flux']
    tally2 = openmc.Tally()
    tally2.filters = [cell_filter]
    tally2.scores = ['flux']
    model.tallies = openmc.Tallies([tally1, tally2])

    # Run OpenMC
    sp_filename = model.run()

    # Get flux for each of the two tallies
    with openmc.StatePoint(sp_filename) as sp:
        t1 = sp.tallies[tally1.id]
        t2 = sp.tallies[tally2.id]
        mean1 = t1.mean.ravel()[0]
        mean2 = t2.mean.ravel()[0]

    # The two tallies should be exactly the same
    assert mean1 == pytest.approx(mean2)


@pytest.mark.parametrize("scale", [0.1, 1.0, 1e2, 1e4, 1e5])
def test_spherical_mesh_coincident(scale, run_in_tmpdir):
    """Test for spherical mesh boundary being coincident with a cell boundary"""

    fuel = openmc.Material()
    fuel.add_nuclide('U235', 1.)
    fuel.set_density('g/cm3', 4.5)

    sph = openmc.Sphere(r=1.25*scale)
    rcc = openmc.model.RectangularParallelepiped(
        -2*scale, 2*scale, -2*scale, 2*scale, -2*scale, 2*scale,
        boundary_type='reflective')
    cell1 = openmc.Cell(fill=fuel, region=-sph)
    cell2 = openmc.Cell(fill=None, region=+sph & -rcc)
    model = openmc.Model()
    model.geometry = openmc.Geometry([cell1, cell2])

    model.settings.particles = 100
    model.settings.batches = 10
    model.settings.inactive = 0

    sph_mesh = openmc.SphericalMesh(
        r_grid=[0., 1.25*scale],
        phi_grid=[0., 2*math.pi],
        theta_grid=[0., math.pi],
    )

    sph_mesh_filter = openmc.MeshFilter(sph_mesh)
    cell_filter = openmc.CellFilter([cell1])

    tally1 = openmc.Tally()
    tally1.filters = [sph_mesh_filter]
    tally1.scores = ['flux']
    tally2 = openmc.Tally()
    tally2.filters = [cell_filter]
    tally2.scores = ['flux']
    model.tallies = openmc.Tallies([tally1, tally2])

    # Run OpenMC
    sp_filename = model.run()

    # Get flux for each of the two tallies
    with openmc.StatePoint(sp_filename) as sp:
        t1 = sp.tallies[tally1.id]
        t2 = sp.tallies[tally2.id]
        mean1 = t1.mean.ravel()[0]
        mean2 = t2.mean.ravel()[0]

    # The two tallies should be exactly the same
    assert mean1 == pytest.approx(mean2)


def test_get_reshaped_data():
    """Test that expanding MeshFilter dimensions works as expected"""

    sph_mesh = openmc.SphericalMesh(
        r_grid=np.linspace(0.0, 5.0**3, 20)**(1/3),
        theta_grid=np.linspace(0, math.pi, 4),
        phi_grid=np.linspace(0, 2*math.pi, 3)
    )
    tally1 = openmc.Tally()
    efilter = openmc.EnergyFilter([0, 1e5, 1e8])
    meshfilter = openmc.MeshFilter(sph_mesh)
    assert meshfilter.shape == (19, 3, 2)
    tally1.filters = [efilter, meshfilter]
    tally1.scores = ['flux']

    reg_mesh = openmc.RegularMesh()
    reg_mesh.dimension = (2, 2, 1)
    reg_mesh.lower_left = (-1.0, -1.0, -0.5)
    reg_mesh.upper_right = (1.0, 1.0, 0.5)
    meshbornfilter = openmc.MeshBornFilter(reg_mesh)

    mesh_tallies = []
    for filters in ((meshfilter, meshbornfilter), (meshbornfilter, meshfilter)):
        tally = openmc.Tally()
        tally.filters = [efilter, *filters]
        tally.scores = ['flux', 'total']
        mesh_tallies.append(tally)

    # Give every bin and score a distinct value to expose ordering errors.
    for tally in (tally1, *mesh_tallies):
        tally.nuclides = ['total']
        tally._derived = True
        tally._mean = np.arange(float(np.prod(tally.shape))).reshape(tally.shape)

    # Get single mesh filter tally result as reshaped data
    data1 = tally1.get_reshaped_data()
    data2 = tally1.get_reshaped_data(expand_dims=True)

    assert data1.shape == (2, 114, 1, 1)
    assert data2.shape == (2, 19, 3, 2, 1, 1)

    for energy_index, energy_bin in enumerate(efilter.bins):
        for spatial_bin in sph_mesh.indices:
            mesh_indices = tuple(i - 1 for i in spatial_bin)
            index = (energy_index, *mesh_indices)
            expected = tally1.get_values(
                filters=[openmc.EnergyFilter, openmc.MeshFilter],
                filter_bins=[(tuple(energy_bin),), (spatial_bin,)])
            np.testing.assert_array_equal(data2[index], expected[0])

    # Get multi-mesh filter tally result as reshaped data
    expected_shapes = (
        ((2, 114, 4, 1, 2), (2, 19, 3, 2, 2, 2, 1, 1, 2)),
        ((2, 4, 114, 1, 2), (2, 2, 2, 1, 19, 3, 2, 1, 2)),
    )
    for tally, (shape, expanded_shape) in zip(mesh_tallies, expected_shapes):
        first_filter, second_filter = tally.filters[1:]
        data3 = tally.get_reshaped_data()
        data4 = tally.get_reshaped_data(expand_dims=True)

        assert data3.shape == shape
        assert data4.shape == expanded_shape

        for energy_index, energy_bin in enumerate(efilter.bins):
            for first in first_filter.mesh.indices:
                for second in second_filter.mesh.indices:
                    first_indices = tuple(i - 1 for i in first)
                    second_indices = tuple(i - 1 for i in second)
                    index = (energy_index, *first_indices, *second_indices)
                    expected = tally.get_values(
                        filters=[type(f) for f in tally.filters],
                        filter_bins=[(tuple(energy_bin),), (first,), (second,)])
                    np.testing.assert_array_equal(data4[index], expected[0])


def test_mesh_filter_identity():
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-1., -1., -1.)
    mesh.upper_right = (1., 1., 1.)
    mesh.dimension = (2, 3, 4)
    original = openmc.MeshFilter(mesh)
    same = openmc.MeshFilter(mesh)
    shifted = openmc.MeshFilter(mesh)
    shifted.translation = (3., 0., 0.)
    rotated = openmc.MeshFilter(mesh)
    rotated.rotation = (0., 0., 90.)
    other_mesh = openmc.RegularMesh()
    other_mesh.dimension = mesh.dimension
    other_mesh.lower_left = (10., 10., 10.)
    other_mesh.upper_right = (12., 12., 12.)
    other = openmc.MeshFilter(other_mesh)

    # ensure that the original filter is the same as itself
    assert original == same
    assert hash(original) == hash(same)
    assert original.is_subset(same)
    for different in (shifted, rotated, other):
        assert original != different
        assert not original.is_subset(different)
        assert not different.is_subset(original)

        # ensure that the different filters are considered equal to themselves
        assert different == different
        assert hash(different) == hash(different)
        assert different.is_subset(different)


def test_transformed_mesh_filters_export():
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-1., -1., -1.)
    mesh.upper_right = (1., 1., 1.)
    mesh.dimension = (2, 3, 4)
    # generate three filters, one original, one translated, and one rotated
    filters = [openmc.MeshFilter(mesh) for _ in range(3)]
    filters[1].translation = (3., 0., 0.)
    filters[2].rotation = (0., 0., 90.)
    tallies = openmc.Tallies([
        openmc.Tally(filters=[f], scores=['flux']) for f in filters])

    elem = tallies.to_xml_element()

    # ensure that each mesh filter is represented in the XML
    assert len(elem.findall('filter')) == 3
    assert len({t.find('filters').text for t in elem.findall('tally')}) == 3
    # ensure that merging tallies does not remove any tallies due to the
    # filter transformations
    tallies.merge_tallies()
    assert len(tallies) == 3


def test_mesh_filter_rotation_roundtrip(run_in_tmpdir):
    """Test that MeshFilter rotation works as expected"""


    mesh = openmc.RegularMesh()
    mesh.lower_left = [-10, -10, -10]
    mesh.upper_right = [10, 10, 10]
    mesh.dimension = [2, 3, 4]

    # check that rotatoin is round-tripped correctly for a set of angles
    mesh_filter = openmc.MeshFilter(mesh)
    mesh_filter.rotation = [0, 0, 90]  # Rotate around z-axis by 90 degrees

    elem = mesh_filter.to_xml_element()
    mesh_filter_xml = openmc.MeshFilter.from_xml_element(elem, meshes={mesh.id: mesh})
    assert all(mesh_filter_xml.rotation == mesh_filter.rotation)

    # check that rotation matrix is round-tripped correctly for a rotation matrix
    mesh_filter.rotation = np.array([[0.7071, 0, 0.7071],
                                     [0, 1, 0],
                                     [-0.7071, 0, 0.7071]])

    elem = mesh_filter.to_xml_element()
    mesh_filter_xml = openmc.MeshFilter.from_xml_element(elem, meshes={mesh.id: mesh})
    assert np.allclose(mesh_filter_xml.rotation, mesh_filter.rotation)


def test_mesh_filter_dataframe_regular_3d():
    """Test MeshFilter.get_pandas_dataframe with a 3D RegularMesh."""
    mesh = openmc.RegularMesh()
    mesh.lower_left = [0, 0, 0]
    mesh.upper_right = [3, 4, 5]
    mesh.dimension = [3, 4, 5]

    f = openmc.MeshFilter(mesh)
    data_size = 3 * 4 * 5
    df = f.get_pandas_dataframe(data_size, stride=1)

    mesh_key = f'mesh {mesh.id}'
    assert (mesh_key, 'x') in df.columns
    assert (mesh_key, 'y') in df.columns
    assert (mesh_key, 'z') in df.columns
    assert len(df) == data_size
    # x varies fastest (stride=1), then y (stride=3), then z (stride=12)
    assert list(df[(mesh_key, 'x')][:3]) == [1, 2, 3]
    assert df[(mesh_key, 'y')].iloc[0] == 1
    assert df[(mesh_key, 'y')].iloc[3] == 2


def test_mesh_filter_dataframe_regular_2d():
    """Test MeshFilter.get_pandas_dataframe with a 2D RegularMesh."""
    mesh = openmc.RegularMesh()
    mesh.lower_left = [0, 0]
    mesh.upper_right = [2, 3]
    mesh.dimension = [2, 3]

    f = openmc.MeshFilter(mesh)
    data_size = 2 * 3
    df = f.get_pandas_dataframe(data_size, stride=1)

    mesh_key = f'mesh {mesh.id}'
    assert (mesh_key, 'x') in df.columns
    assert (mesh_key, 'y') in df.columns
    # Should NOT have a z column for a 2D mesh
    assert (mesh_key, 'z') not in df.columns
    assert len(df) == data_size


def test_mesh_filter_dataframe_regular_1d():
    """Test MeshFilter.get_pandas_dataframe with a 1D RegularMesh."""
    mesh = openmc.RegularMesh()
    mesh.lower_left = [0]
    mesh.upper_right = [5]
    mesh.dimension = [5]

    f = openmc.MeshFilter(mesh)
    data_size = 5
    df = f.get_pandas_dataframe(data_size, stride=1)

    mesh_key = f'mesh {mesh.id}'
    assert (mesh_key, 'x') in df.columns
    assert (mesh_key, 'y') not in df.columns
    assert (mesh_key, 'z') not in df.columns
    assert len(df) == data_size
    assert list(df[(mesh_key, 'x')]) == [1, 2, 3, 4, 5]


def test_mesh_filter_dataframe_cylindrical():
    """Test MeshFilter.get_pandas_dataframe with a CylindricalMesh."""
    mesh = openmc.CylindricalMesh(
        r_grid=[0.0, 1.0, 2.0],
        phi_grid=[0.0, math.pi],
        z_grid=[0.0, 5.0, 10.0]
    )

    f = openmc.MeshFilter(mesh)
    nr, nphi, nz = mesh.dimension  # 2, 1, 2
    data_size = nr * nphi * nz
    df = f.get_pandas_dataframe(data_size, stride=1)

    mesh_key = f'mesh {mesh.id}'
    assert (mesh_key, 'r') in df.columns
    assert (mesh_key, 'phi') in df.columns
    assert (mesh_key, 'z') in df.columns
    # Should NOT have x, y columns
    assert (mesh_key, 'x') not in df.columns
    assert (mesh_key, 'y') not in df.columns
    assert len(df) == data_size
    # r varies fastest
    assert list(df[(mesh_key, 'r')][:nr]) == [1, 2]


def test_mesh_filter_dataframe_spherical():
    """Test MeshFilter.get_pandas_dataframe with a SphericalMesh."""
    mesh = openmc.SphericalMesh(
        r_grid=[0.0, 1.0, 2.0, 3.0],
        theta_grid=[0, math.pi],
        phi_grid=[0, 2 * math.pi]
    )

    f = openmc.MeshFilter(mesh)
    nr, ntheta, nphi = mesh.dimension  # 3, 1, 1
    data_size = nr * ntheta * nphi
    df = f.get_pandas_dataframe(data_size, stride=1)

    mesh_key = f'mesh {mesh.id}'
    assert (mesh_key, 'r') in df.columns
    assert (mesh_key, 'theta') in df.columns
    assert (mesh_key, 'phi') in df.columns
    assert (mesh_key, 'x') not in df.columns
    assert len(df) == data_size


def test_mesh_filter_dataframe_rectilinear():
    """Test MeshFilter.get_pandas_dataframe with a RectilinearMesh."""
    mesh = openmc.RectilinearMesh()
    mesh.x_grid = [0.0, 1.0, 2.0]
    mesh.y_grid = [0.0, 1.0, 2.0, 3.0]
    mesh.z_grid = [0.0, 5.0]

    f = openmc.MeshFilter(mesh)
    nx, ny, nz = mesh.dimension  # 2, 3, 1
    data_size = nx * ny * nz
    df = f.get_pandas_dataframe(data_size, stride=1)

    mesh_key = f'mesh {mesh.id}'
    assert (mesh_key, 'x') in df.columns
    assert (mesh_key, 'y') in df.columns
    assert (mesh_key, 'z') in df.columns
    assert len(df) == data_size


def test_mesh_filter_rejects_angular_mesh():
    """MeshFilter should reject non-spatial meshes"""
    angular_mesh = openmc.UnitSpherePointset(np.eye(3))
    with pytest.raises(TypeError):
        openmc.MeshFilter(angular_mesh)

    mesh = openmc.RegularMesh()
    mesh.dimension = (1, 1, 1)
    mesh.lower_left = (0.0, 0.0, 0.0)
    mesh.upper_right = (1.0, 1.0, 1.0)
    mesh_filter = openmc.MeshFilter(mesh)
    with pytest.raises(TypeError):
        mesh_filter.mesh = angular_mesh
