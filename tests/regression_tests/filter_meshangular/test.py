"""Regression tests for MeshAngularFilter in Monte Carlo mode.

The reference results come from the multigroup three-region cube example run
as a Monte Carlo problem. The remaining tests check properties that must hold
for any correct implementation on small one-group problems: statepoint round
trips, the binning of uncollided flux, agreement between estimators, and the
effect of rotation.

"""

import os

import numpy as np
import openmc
from openmc.examples import random_ray_three_region_cube
import pytest

from tests.testing_harness import PyAPITestHarness


class MeshAngularTestHarness(PyAPITestHarness):
    def _get_results(self):
        outstr = super()._get_results()
        with openmc.StatePoint(self._sp_name) as sp:
            self._check_angular_meshes(sp)
            for tally in sp.tallies.values():
                if tally.contains_filter(openmc.MeshAngularFilter):
                    df = tally.get_pandas_dataframe()
                    columns = [c for c in df.columns
                               if isinstance(c, tuple) and c[0].startswith('mesh')]
                    outstr += f'tally {tally.id} bins:\n'
                    outstr += df[columns].to_string(index=False) + '\n'
        return outstr

    def _check_angular_meshes(self, sp):
        """Check that each angular mesh is read back from the statepoint as a
        UnitSpherePointset with the same name and points."""
        meshes = {f.mesh for t in self._model.tallies for f in t.filters
                  if isinstance(f, openmc.MeshAngularFilter)}
        assert meshes
        for mesh in meshes:
            sp_mesh = sp.meshes[mesh.id]
            assert isinstance(sp_mesh, openmc.UnitSpherePointset)
            assert sp_mesh.name == mesh.name
            np.testing.assert_allclose(sp_mesh.points, mesh.points)

    def _cleanup(self):
        super()._cleanup()
        if os.path.exists('mgxs.h5'):
            os.remove('mgxs.h5')


@pytest.fixture
def model():
    openmc.reset_auto_ids()
    model = random_ray_three_region_cube()

    # Run the example as a Monte Carlo problem
    model.settings.random_ray = {}
    model.settings.inactive = 0
    model.settings.batches = 5
    model.settings.particles = 1000
    model.settings.source[0].space = openmc.stats.Box(
        (0.0, 0.0, 0.0), (5.0, 5.0, 5.0))

    angular_mesh = openmc.UnitSpherePointset(
        openmc.model.icosphere_sn(1), name='icosphere')

    spatial_mesh = openmc.RegularMesh()
    spatial_mesh.dimension = (3, 3, 3)
    spatial_mesh.lower_left = (0.0, 0.0, 0.0)
    spatial_mesh.upper_right = (30.0, 30.0, 30.0)

    absorber = model.geometry.get_materials_by_name('absorber')[0]
    void = model.geometry.get_materials_by_name('void')[0]

    tallies = []

    # Filter sequence: MeshAngular alone; combined with spatial & energy
    # filters; MeshAngular filter rotated & combined with material filter

    for estimator in ('tracklength', 'collision'):
        tally = openmc.Tally(name=f'angular {estimator}')
        tally.filters = [openmc.MeshAngularFilter(angular_mesh)]
        tally.scores = ['flux']
        tally.estimator = estimator
        tallies.append(tally)

    tally = openmc.Tally(name='mesh energy angular')
    tally.filters = [
        openmc.MeshFilter(spatial_mesh),
        openmc.EnergyFilter([1.0e-5, 20.0e6]),
        openmc.MeshAngularFilter(angular_mesh),
    ]
    tally.scores = ['flux']
    tallies.append(tally)

    rotated = openmc.MeshAngularFilter(angular_mesh)
    rotated.rotation = (30.0, 45.0, 60.0)
    tally = openmc.Tally(name='material rotated angular')
    tally.filters = [openmc.MaterialFilter([absorber, void]), rotated]
    tally.scores = ['flux']
    tallies.append(tally)

    model.tallies = tallies
    return model


def test_filter_meshangular(model):
    harness = MeshAngularTestHarness('statepoint.5.h5', model)
    harness.main()


###############################################################################
# Invariant checks on small one-group problems. These do not compare against
# reference results, as their assertions hold for any correct implementation.
###############################################################################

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
