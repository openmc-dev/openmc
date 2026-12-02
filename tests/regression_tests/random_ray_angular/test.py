"""Regression tests for angular flux tallies (via MeshAngularFilter) in random 
ray mode.

Checks results for consistency with reference results as well as between the 
sum over tallies' angular bins and the matching scalar flux tallies.

"""

import os

import numpy as np
import openmc
from openmc.examples import random_ray_lattice, random_ray_three_region_cube
from openmc.utility_funcs import change_directory
import pytest

from tests.testing_harness import TolerantPyAPITestHarness


# common angular mesh
ANGULAR_POINTS = openmc.model.icosphere_sn(1)

OCTAHEDRON = np.array([
    [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0], [0.0, -1.0, 0.0],
    [0.0, 0.0, 1.0], [0.0, 0.0, -1.0],
])


def add_tally_pair(model, label, spatial_filters, angular_filter):
    """Add a scalar flux tally and an angular flux tally with the same 
    (other) filters."""
    scalar = openmc.Tally(name=f'{label} scalar')
    scalar.filters = list(spatial_filters)
    scalar.scores = ['flux']
    angular = openmc.Tally(name=f'{label} angular')
    angular.filters = list(spatial_filters) + [angular_filter]
    angular.scores = ['flux']
    model.tallies.extend([scalar, angular])


def check_angular_sums(sp, rtol=1e-8):
    """Check that each angular tally sums over angle to its scalar 
    counterpart"""
    tallies = {t.name: t for t in sp.tallies.values()}
    n_pairs = 0
    for name, angular in tallies.items():
        if not name.endswith(' angular'):
            continue
        scalar = tallies[name.removesuffix(' angular') + ' scalar']
        n_angles = angular.find_filter(openmc.MeshAngularFilter).num_bins

        # The angular filter is last, so its bins vary fastest
        scalar_mean = scalar.mean
        angular_sum = angular.mean.reshape(
            scalar_mean.shape[0], n_angles, *scalar_mean.shape[1:]).sum(axis=1)

        assert np.all(scalar_mean > 0.0), f'{name}: scalar tally has zero bins'
        np.testing.assert_allclose(angular_sum, scalar_mean, rtol=rtol,
                                   err_msg=name)
        n_pairs += 1
    assert n_pairs > 0


class AngularHarness(TolerantPyAPITestHarness):
    def _get_results(self):
        outstr = super()._get_results()
        with openmc.StatePoint(self._sp_name) as sp:
            check_angular_sums(sp)
        return outstr

    def _cleanup(self):
        super()._cleanup()
        if os.path.exists('mgxs.h5'):
            os.remove('mgxs.h5')


###############################################################################
# Test angular tallies sum to the scalar flux with flat and linear SDs
###############################################################################

@pytest.mark.parametrize('shape', ['flat', 'linear'])
def test_sum_matches_scalar(shape):
    with change_directory(f'sum_matches_scalar_{shape}'):
        openmc.reset_auto_ids()
        model = random_ray_lattice()
        model.settings.random_ray['source_shape'] = shape

        mesh_filter, energy_filter = model.tallies[0].filters
        materials = list(model.materials)
        angular_filter = openmc.MeshAngularFilter(
            openmc.UnitSpherePointset(ANGULAR_POINTS))

        model.tallies = []
        # With no spatial filter, the angular flux is needed everywhere
        add_tally_pair(model, 'domain', [energy_filter], angular_filter)
        add_tally_pair(model, 'mesh', [mesh_filter, energy_filter],
                       angular_filter)
        add_tally_pair(model, 'material',
                       [openmc.MaterialFilter(materials), energy_filter],
                       angular_filter)

        harness = AngularHarness('statepoint.10.h5', model)
        harness.main()


###############################################################################
# Test spatial filters defining target source regions for angular flux tallies
###############################################################################

def _three_region_cube_with_near_void():
    model = random_ray_three_region_cube()
    library = openmc.MGXSLibrary.from_hdf5('mgxs.h5')
    void_xs = library.get_by_name('void')
    void_xs.set_total([5.0e-7])
    void_xs.set_absorption([1.0e-8])
    void_xs.set_scatter_matrix(np.array([[[4.9e-7]]]))
    library.export_to_hdf5('mgxs.h5')
    return model


def _target_filter(target, model, tally_mesh):
    """Spatial filter for one kind of angular flux target domain"""
    geometry = model.geometry
    source_cell = geometry.get_cells_by_name('infinite source region')[0]
    absorber_cell = geometry.get_cells_by_name('infinite absorber region')[0]
    if target == 'fill_cell':
        # A cell filled with a lattice, rather than a material
        lattice_cell = next(c for c in geometry.get_all_cells().values()
                            if isinstance(c.fill, openmc.RectLattice))
        return openmc.CellFilter(lattice_cell)
    elif target == 'universe':
        return openmc.UniverseFilter(
            geometry.get_universes_by_name('source universe')[0])
    elif target == 'distribcell':
        return openmc.DistribcellFilter(source_cell)
    elif target == 'cell_instance':
        return openmc.CellInstanceFilter(
            [(source_cell, 0), (source_cell, 5), (absorber_cell, 0)])
    elif target == 'near_void_material':
        # A material that random ray treats as void
        return openmc.MaterialFilter(geometry.get_materials_by_name('void')[0])
    elif target == 'tally_mesh':
        return openmc.MeshFilter(tally_mesh)


# test each source region selection scheme in isolation
@pytest.mark.parametrize('target', [
    'fill_cell', 'universe', 'distribcell', 'cell_instance',
    'near_void_material', 'tally_mesh'])
def test_filter_targets(target):
    with change_directory(f'filter_targets_{target}'):
        openmc.reset_auto_ids()
        model = _three_region_cube_with_near_void()

        # tally on a coarser (but aligned) mesh
        subdivision_mesh = openmc.RegularMesh()
        subdivision_mesh.dimension = (6, 6, 6)
        subdivision_mesh.lower_left = (0.0, 0.0, 0.0)
        subdivision_mesh.upper_right = (30.0, 30.0, 30.0)
        model.settings.random_ray['source_region_meshes'] = [
            (subdivision_mesh, [model.geometry.root_universe])]
        tally_mesh = openmc.RegularMesh()
        tally_mesh.dimension = (3, 3, 3)
        tally_mesh.lower_left = (0.0, 0.0, 0.0)
        tally_mesh.upper_right = (30.0, 30.0, 30.0)

        angular_filter = openmc.MeshAngularFilter(
            openmc.UnitSpherePointset(ANGULAR_POINTS))
        model.tallies = []
        add_tally_pair(model, target,
                       [_target_filter(target, model, tally_mesh)],
                       angular_filter)

        harness = AngularHarness('statepoint.10.h5', model)
        harness.main()


###############################################################################
# Test that angular flux allocation requires matching all spatial filters
###############################################################################

def test_combined_filters(capfd):
    """A source region stores angular flux only if, for some angular tally,
    it is in the domain of every one of the tally's spatial filters. We check  
    the number of regions storing angular flux from the random ray results 
    summary.

    The angular tallies here cover:

    - absorber cell instance 0, restricted to the absorber material: 1 region
      (rather than every region of the absorber material)
    - the source material: its 8 regions
    - the same source material filter restricted to source cell instance 0,
      which selects a subset of the previous tally's regions, so it should not 
      influence the angular flux storage allocation

    """
    with change_directory('combined_filters'):
        openmc.reset_auto_ids()
        model = random_ray_three_region_cube()
        geometry = model.geometry
        source_cell = geometry.get_cells_by_name('infinite source region')[0]
        absorber_cell = geometry.get_cells_by_name(
            'infinite absorber region')[0]
        source_mat = geometry.get_materials_by_name('source')[0]
        absorber_mat = geometry.get_materials_by_name('absorber')[0]

        source_filter = openmc.MaterialFilter(source_mat)
        angular_filter = openmc.MeshAngularFilter(
            openmc.UnitSpherePointset(ANGULAR_POINTS))
        model.tallies = []
        add_tally_pair(model, 'absorber instance',
                       [openmc.CellInstanceFilter([(absorber_cell, 0)]),
                        openmc.MaterialFilter(absorber_mat)],
                       angular_filter)
        add_tally_pair(model, 'source material', [source_filter],
                       angular_filter)
        add_tally_pair(model, 'source instance',
                       [source_filter,
                        openmc.CellInstanceFilter([(source_cell, 0)])],
                       angular_filter)

        harness = AngularHarness('statepoint.10.h5', model)
        harness.main()

    output = capfd.readouterr().out
    line = next(l for l in output.splitlines()
                if 'SRs Storing Angular Flux' in l)
    assert int(line.split('=')[1].split()[0]) == 9, line


###############################################################################
# Test diagonal stabilization and the strict estimator preserving the sum
###############################################################################

def _homogeneous_negative_scattering_model():
    """A homogeneous two-group eigenvalue problem with a negative within-group
    scattering cross section in the fast group, as a transport correction
    would produce. Adapted from the random_ray_diagonal_stabilization test."""
    groups = openmc.mgxs.EnergyGroups(group_edges=[1e-5, 1.0e3, 20.0e6])
    xs = openmc.XSdata('mat', groups)
    xs.order = 0
    xs.set_total([1.0, 1.0])
    xs.set_absorption([0.5, 0.5])
    xs.set_scatter_matrix(np.array([[[-0.5], [1.0]],
                                    [[0.0], [0.5]]]))
    xs.set_fission([0.0, 0.15])
    xs.set_nu_fission([0.0, 0.375])
    xs.set_chi([1.0, 0.0])
    library = openmc.MGXSLibrary(groups)
    library.add_xsdatas([xs])
    library.export_to_hdf5('mgxs.h5')

    mat = openmc.Material(name='mat')
    mat.set_density('macro', 1.0)
    mat.add_macroscopic(openmc.Macroscopic('mat'))
    model = openmc.Model()
    model.materials = openmc.Materials([mat])
    model.materials.cross_sections = 'mgxs.h5'
    box = openmc.model.RectangularParallelepiped(
        0.0, 10.0, 0.0, 10.0, 0.0, 10.0, boundary_type='reflective')
    model.geometry = openmc.Geometry([openmc.Cell(fill=mat, region=-box)])

    mesh = openmc.RegularMesh()
    mesh.lower_left = (0.0, 0.0, 0.0)
    mesh.upper_right = (10.0, 10.0, 10.0)
    mesh.dimension = (4, 4, 4)

    model.settings.energy_mode = 'multi-group'
    model.settings.run_mode = 'eigenvalue'
    model.settings.inactive = 5
    model.settings.batches = 20
    model.settings.random_ray = {
        'distance_inactive': 30.0,
        'distance_active': 200.0,
        'ray_source': openmc.IndependentSource(
            space=openmc.stats.Box((0.0, 0.0, 0.0), (10.0, 10.0, 10.0))),
        'source_region_meshes': [(mesh, [model.geometry.root_universe])],
        'volume_estimator': 'strict_adaptive',
    }

    angular_filter = openmc.MeshAngularFilter(
        openmc.UnitSpherePointset(OCTAHEDRON))
    model.tallies = openmc.Tallies()
    add_tally_pair(model, 'mesh', [openmc.MeshFilter(mesh)], angular_filter)
    return model


# Test with rho = 1 & 0.2 so the stabilization correction is applied to 
# every region and the "flooring" operation is also tested
@pytest.mark.parametrize('rho, particles', [(1.0, 100), (0.2, 2)],
                         ids=['stabilized', 'floored'])
def test_stabilization_fixups(rho, particles):
    with change_directory(f'stabilization_fixups_{rho}'):
        openmc.reset_auto_ids()
        model = _homogeneous_negative_scattering_model()
        model.settings.particles = particles
        model.settings.random_ray['diagonal_stabilization_rho'] = rho
        harness = AngularHarness('statepoint.20.h5', model)
        harness.main()


###############################################################################
# Test in adjoint mode
###############################################################################

def test_adjoint():
    with change_directory('adjoint'):
        openmc.reset_auto_ids()
        model = random_ray_three_region_cube()
        model.settings.random_ray['adjoint'] = True

        absorber_mat = model.geometry.get_materials_by_name('absorber')[0]
        angular_filter = openmc.MeshAngularFilter(
            openmc.UnitSpherePointset(ANGULAR_POINTS))
        model.tallies = []
        add_tally_pair(model, 'absorber',
                       [openmc.MaterialFilter(absorber_mat)], angular_filter)

        harness = AngularHarness('statepoint.10.h5', model)
        harness.main()


###############################################################################
# Test reflective boundaries and rotation against equivalent geometries
###############################################################################

def _slab_model(x_min, boundary_left, rotation=None, points=OCTAHEDRON):
    """A one-group slab of half-width 10 cm along x, infinite in y and z,
    with a uniform source in |x| < 2 and a vacuum boundary at x = 10.

    When x_min = 0 and the left boundary is reflective, this gives the right 
    half of a slab with x_min = -10 and vacuum on both sides.

    """
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    xs = openmc.XSdata('mat', groups)
    xs.order = 0
    xs.set_total([1.0])
    xs.set_absorption([0.5])
    xs.set_scatter_matrix(np.array([[[0.5]]]))
    library = openmc.MGXSLibrary(groups)
    library.add_xsdata(xs)
    library.export_to_hdf5('mgxs.h5')

    mat = openmc.Material()
    mat.add_macroscopic('mat')
    mat.set_density('macro', 1.0)
    materials = openmc.Materials([mat])
    materials.cross_sections = 'mgxs.h5'

    left = openmc.XPlane(x_min, boundary_type=boundary_left)
    right = openmc.XPlane(10.0, boundary_type='vacuum')
    source_right = openmc.XPlane(2.0)
    yz = openmc.model.RectangularPrism(
        2.0, 2.0, axis='x', boundary_type='reflective')
    if x_min < -2.0:
        source_left = openmc.XPlane(-2.0)
        source_cell = openmc.Cell(
            fill=mat, region=+source_left & -source_right & -yz)
        cells = [openmc.Cell(fill=mat, region=+left & -source_left & -yz),
                 source_cell]
    else:
        source_cell = openmc.Cell(fill=mat, region=+left & -source_right & -yz)
        cells = [source_cell]
    cells.append(openmc.Cell(fill=mat, region=+source_right & -right & -yz))
    geometry = openmc.Geometry(cells)

    width = 10.0 - x_min
    lower = (x_min, -1.0, -1.0)
    upper = (10.0, 1.0, 1.0)
    subdivision_mesh = openmc.RegularMesh()
    subdivision_mesh.dimension = (int(width), 1, 1)
    subdivision_mesh.lower_left = lower
    subdivision_mesh.upper_right = upper

    model = openmc.Model(geometry=geometry, materials=materials)
    model.settings.energy_mode = 'multi-group'
    model.settings.run_mode = 'fixed source'
    model.settings.inactive = 20
    model.settings.batches = 60
    model.settings.particles = 1000
    # Scale source strength with the source region's width to preserve emission
    # density
    source_width = 2.0 - max(x_min, -2.0)
    model.settings.source = openmc.IndependentSource(
        energy=openmc.stats.Discrete([1.0e3], [1.0]),
        strength=source_width / 2.0,
        constraints={'domains': [source_cell]})
    model.settings.random_ray = {
        'distance_inactive': 20.0,
        'distance_active': 100.0,
        'ray_source': openmc.IndependentSource(
            space=openmc.stats.Box(lower, upper)),
        'source_region_meshes': [(subdivision_mesh, [geometry.root_universe])],
        'volume_normalized_flux_tallies': True,
    }

    # tally over the right half in both models
    tally_mesh = openmc.RegularMesh()
    tally_mesh.dimension = (5, 1, 1)
    tally_mesh.lower_left = (0.0, -1.0, -1.0)
    tally_mesh.upper_right = upper
    angular_filter = openmc.MeshAngularFilter(
        openmc.UnitSpherePointset(points))
    if rotation is not None:
        angular_filter.rotation = rotation
    tally = openmc.Tally(name='angular')
    tally.filters = [openmc.MeshFilter(tally_mesh), angular_filter]
    tally.scores = ['flux']
    model.tallies = [tally]
    return model


def _angular_mean(directory, *args, **kwargs):
    """Build the slab model in its own directory, run it, and return the
    angular tally mean with shape (spatial bin, angular bin)."""
    with change_directory(directory):
        openmc.reset_auto_ids()
        model = _slab_model(*args, **kwargs)
        sp_path = model.run(output=False)
        with openmc.StatePoint(sp_path) as sp:
            tally = sp.tallies[model.tallies[0].id]
            n_angles = tally.find_filter(openmc.MeshAngularFilter).num_bins
            return tally.mean.reshape(-1, n_angles)


def test_reflective_boundary(run_in_tmpdir):
    """A ray reflecting at x = 0 changes direction, so its cached
    angular bin should be reset there. Test to make sure the results match 
    between the full-width slab case and the half-slab with reflection."""
    half = _angular_mean('half', 0.0, 'reflective')
    full = _angular_mean('full', -10.0, 'vacuum')
    np.testing.assert_allclose(half, full, rtol=0.05)


def test_rotation_matches_rotated_points(run_in_tmpdir):
    """Test a rotated filter vs tallying on pre-rotated pointset."""
    m = np.array([[0.36, 0.48, -0.8],
                  [-0.8, 0.6, 0.0],
                  [0.48, 0.64, 0.6]])
    rotated = _angular_mean('rotated', 0.0, 'reflective', rotation=m)
    equivalent = _angular_mean('equivalent', 0.0, 'reflective',
                               points=OCTAHEDRON @ m)
    unrotated = _angular_mean('unrotated', 0.0, 'reflective')
    np.testing.assert_allclose(rotated, equivalent, rtol=1e-6)
    assert not np.allclose(rotated, unrotated, rtol=1e-2)
