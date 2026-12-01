"""Monte-Carlo mode tests for MeshAngularFilter, which bins tally events by 
direction using a UnitSpherePointset angular mesh.

"""

import numpy as np
import pytest

import openmc


# six axis directions
OCTAHEDRON = np.array([
    [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0], [0.0, -1.0, 0.0],
    [0.0, 0.0, 1.0], [0.0, 0.0, -1.0],
])


def _rotation_matrix(alpha, beta):
    """Rotation by alpha about z followed by rotation by beta about x 
    (in radians)."""
    rz = np.array([[np.cos(alpha), -np.sin(alpha), 0.0],
                   [np.sin(alpha), np.cos(alpha), 0.0],
                   [0.0, 0.0, 1.0]])
    rx = np.array([[1.0, 0.0, 0.0],
                   [0.0, np.cos(beta), -np.sin(beta)],
                   [0.0, np.sin(beta), np.cos(beta)]])
    return rx @ rz


def _one_group_box_model(sigma_t, sigma_s, half_widths):
    """Single-material, one-group, multigroup-mode model of a box with
    vacuum boundaries centered on the origin.

    """
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    xs = openmc.XSdata('mat', groups)
    xs.order = 0
    xs.set_total([sigma_t])
    xs.set_absorption([sigma_t - sigma_s])
    xs.set_scatter_matrix(np.array([[[sigma_s]]]))
    library = openmc.MGXSLibrary(groups)
    library.add_xsdata(xs)
    library.export_to_hdf5('mgxs.h5')

    mat = openmc.Material()
    mat.add_macroscopic('mat')
    mat.set_density('macro', 1.0)
    materials = openmc.Materials([mat])
    materials.cross_sections = 'mgxs.h5'

    hx, hy, hz = half_widths
    box = openmc.model.RectangularParallelepiped(
        -hx, hx, -hy, hy, -hz, hz, boundary_type='vacuum')
    cell = openmc.Cell(fill=mat, region=-box)

    model = openmc.Model()
    model.materials = materials
    model.geometry = openmc.Geometry([cell])
    model.settings.energy_mode = 'multi-group'
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 10
    model.settings.particles = 2000
    return model


@pytest.fixture
def beam_model():
    """A monodirectional beam along +x entering a strongly scattering box.

    The uncollided flux is entirely along +x, while scattered particles are
    redistributed isotropically, so the angular flux is strongly anisotropic
    and the pre- and post-collision directions of a collision usually fall in
    different octahedral bins.

    """
    openmc.reset_auto_ids()
    model = _one_group_box_model(1.0, 0.9, (2.0, 2.0, 2.0))
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((-1.999, 0.0, 0.0)),
        angle=openmc.stats.Monodirectional((1.0, 0.0, 0.0)))
    return model


def _angular_tally(points, estimator, rotation=None, name=''):
    mesh = openmc.UnitSpherePointset(points)
    filt = openmc.MeshAngularFilter(mesh)
    if rotation is not None:
        filt.rotation = rotation
    tally = openmc.Tally(name=name)
    tally.filters = [filt]
    tally.scores = ['flux']
    tally.estimator = estimator
    return tally


def test_rejects_spatial_mesh():
    mesh = openmc.RegularMesh()
    mesh.dimension = (2, 2, 2)
    mesh.lower_left = (0.0, 0.0, 0.0)
    mesh.upper_right = (1.0, 1.0, 1.0)
    with pytest.raises(TypeError):
        openmc.MeshAngularFilter(mesh)

    filt = openmc.MeshAngularFilter(openmc.UnitSpherePointset(OCTAHEDRON))
    with pytest.raises(TypeError):
        filt.mesh = mesh


def test_xml_roundtrip():
    mesh = openmc.UnitSpherePointset(OCTAHEDRON)
    filt = openmc.MeshAngularFilter(mesh)
    rotation = _rotation_matrix(0.3, 0.2)
    filt.rotation = rotation

    elem = filt.to_xml_element()
    assert elem.get('type') == 'meshangular'
    new_filt = openmc.Filter.from_xml_element(elem, meshes={mesh.id: mesh})
    assert isinstance(new_filt, openmc.MeshAngularFilter)
    assert new_filt.id == filt.id
    assert new_filt.mesh is mesh
    np.testing.assert_allclose(new_filt.rotation, rotation)


def test_statepoint_roundtrip(run_in_tmpdir, beam_model):
    rotation = _rotation_matrix(0.3, 0.2)
    tally = _angular_tally(OCTAHEDRON, 'tracklength', rotation)
    beam_model.tallies = [tally]
    beam_model.settings.batches = 2
    beam_model.settings.particles = 100
    sp_path = beam_model.run()

    with openmc.StatePoint(sp_path) as sp:
        sp_tally = sp.tallies[tally.id]
        filt = sp_tally.find_filter(openmc.MeshAngularFilter)
        np.testing.assert_allclose(filt.mesh.points, OCTAHEDRON)
        np.testing.assert_allclose(np.ravel(filt.rotation), rotation.ravel())
        assert filt.num_bins == len(OCTAHEDRON)

        # One row per angular bin, indexed by the 0-based element index
        df = sp_tally.get_pandas_dataframe()
        column = (f'mesh {filt.mesh.id}', 'element_index')
        assert column in df.columns
        assert list(df[column]) == list(range(len(OCTAHEDRON)))


@pytest.mark.parametrize('estimator', ['tracklength', 'collision'])
def test_uncollided_flux_bins(run_in_tmpdir, estimator):
    """In a pure absorber, all flux at some distance along an axis from an 
    isotropic point source at the origin streams along that axis, and so must 
    fall entirely in that axis's bin.

    """
    openmc.reset_auto_ids()
    model = _one_group_box_model(0.2, 0.0, (6.0, 1.0, 1.0))
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((0.0, 0.0, 0.0)))
    model.settings.particles = 5000

    # Spatial bins at x in [-6, -4] and [4, 6] (and others between). Every
    # direction from the origin into the outer bins has |u_x| > |u_y|, |u_z|.
    spatial_mesh = openmc.RectilinearMesh()
    spatial_mesh.x_grid = [-6.0, -4.0, 4.0, 6.0]
    spatial_mesh.y_grid = [-1.0, 1.0]
    spatial_mesh.z_grid = [-1.0, 1.0]

    tally = openmc.Tally()
    tally.filters = [openmc.MeshFilter(spatial_mesh),
                     openmc.MeshAngularFilter(
                         openmc.UnitSpherePointset(OCTAHEDRON))]
    tally.scores = ['flux']
    tally.estimator = estimator
    model.tallies = [tally]
    sp_path = model.run()

    with openmc.StatePoint(sp_path) as sp:
        # shape: (spatial bin, angular bin)
        mean = sp.tallies[tally.id].mean.reshape(3, len(OCTAHEDRON))

    # -x end: only the -x bin (index 1) scores
    assert mean[0, 1] > 0.0
    assert np.all(np.delete(mean[0], 1) == 0.0)
    # +x end: only the +x bin (index 0) scores
    assert mean[2, 0] > 0.0
    assert np.all(np.delete(mean[2], 0) == 0.0)


def test_estimators_agree(run_in_tmpdir, beam_model):
    """The collision and tracklength estimates of the angular flux must agree.

    The collision estimator should bin each collision by the particle's
    pre-collision direction, i.e. the direction it was traveling when its
    flux contribution was accrued. 
    
    Binning by the post-collision direction instead would introduce 
    contributions from the scattered direction distribution.

    """
    tl = _angular_tally(OCTAHEDRON, 'tracklength')
    coll = _angular_tally(OCTAHEDRON, 'collision')
    beam_model.tallies = [tl, coll]
    sp_path = beam_model.run()

    with openmc.StatePoint(sp_path) as sp:
        tl_mean = sp.tallies[tl.id].mean.ravel()
        tl_std = sp.tallies[tl.id].std_dev.ravel()
        coll_mean = sp.tallies[coll.id].mean.ravel()
        coll_std = sp.tallies[coll.id].std_dev.ravel()

    # The beam bin should dominate for both estimators
    assert np.argmax(tl_mean) == 0
    assert np.argmax(coll_mean) == 0

    sigma = np.sqrt(tl_std**2 + coll_std**2)
    assert np.all(np.abs(tl_mean - coll_mean) < 5.0 * sigma)


@pytest.mark.parametrize('estimator', ['tracklength', 'collision'])
def test_rotation_matches_rotated_points(run_in_tmpdir, beam_model, estimator):
    """A filter rotated by matrix M bins a direction u by the point nearest
    M u, which is the point of the pointset P @ M (rows rotated by M^T)
    nearest u.

    """
    rotation = _rotation_matrix(0.4, 0.7)
    rotated = _angular_tally(OCTAHEDRON, estimator, rotation)
    equivalent = _angular_tally(OCTAHEDRON @ rotation, estimator)
    unrotated = _angular_tally(OCTAHEDRON, estimator)
    beam_model.tallies = [rotated, equivalent, unrotated]
    beam_model.settings.batches = 3
    sp_path = beam_model.run()

    with openmc.StatePoint(sp_path) as sp:
        rotated_mean = sp.tallies[rotated.id].mean.ravel()
        equivalent_mean = sp.tallies[equivalent.id].mean.ravel()
        unrotated_mean = sp.tallies[unrotated.id].mean.ravel()

    np.testing.assert_allclose(rotated_mean, equivalent_mean, rtol=1e-12)
    # sanity check that the rotation does change the binning
    assert not np.allclose(rotated_mean, unrotated_mean)
