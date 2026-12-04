from collections.abc import Mapping
from math import pi
import os

import numpy as np
import pytest
import openmc
from openmc.examples import random_ray_pin_cell
import openmc.exceptions as exc
import openmc.lib

from tests import cdtemp
from tests.regression_tests import config


@pytest.fixture(scope='module')
def pincell_model():
    """Set up a model to test with and delete files when done"""
    openmc.reset_auto_ids()
    pincell = openmc.examples.pwr_pin_cell()
    pincell.settings.verbosity = 1

    # Add a tally
    filter1 = openmc.MaterialFilter(pincell.materials)
    filter2 = openmc.EnergyFilter([0.0, 1.0, 1.0e3, 20.0e6])
    mat_tally = openmc.Tally()
    mat_tally.filters = [filter1, filter2]
    mat_tally.nuclides = ['U235', 'U238']
    mat_tally.scores = ['total', 'elastic', '(n,gamma)']
    pincell.tallies.append(mat_tally)

    # Add an expansion tally
    zernike_tally = openmc.Tally()
    filter3 = openmc.ZernikeFilter(5, r=.63)
    cells = pincell.geometry.root_universe.cells
    filter4 = openmc.CellFilter(list(cells.values()))
    zernike_tally.filters = [filter3, filter4]
    zernike_tally.scores = ['fission']
    pincell.tallies.append(zernike_tally)

    # Add an energy function tally
    energyfunc_tally = openmc.Tally()
    energyfunc_filter = openmc.EnergyFunctionFilter(
        [0.0, 20e6], [0.0, 20e6])
    energyfunc_tally.scores = ['fission']
    energyfunc_tally.filters = [energyfunc_filter]
    pincell.tallies.append(energyfunc_tally)

    # Write XML files in tmpdir
    with cdtemp():
        pincell.export_to_xml()
        yield


@pytest.fixture(scope='module')
def uo2_trigger_model():
    """Set up a simple UO2 model with k-eff trigger"""
    model = openmc.model.Model()
    m = openmc.Material(name='UO2')
    m.add_nuclide('U235', 1.0)
    m.add_nuclide('O16', 2.0)
    m.set_density('g/cm3', 10.0)
    model.materials.append(m)

    cyl = openmc.ZCylinder(r=1.0, boundary_type='vacuum')
    c = openmc.Cell(fill=m, region=-cyl)
    model.geometry.root_universe = openmc.Universe(cells=[c])

    model.settings.batches = 10
    model.settings.inactive = 5
    model.settings.particles = 100
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Box([-0.5, -0.5, -1], [0.5, 0.5, 1]),
        constraints={'fissionable': True},
    )
    model.settings.verbosity = 1
    model.settings.keff_trigger = {'type': 'std_dev', 'threshold': 0.001}
    model.settings.trigger_active = True
    model.settings.trigger_max_batches = 10
    model.settings.trigger_batch_interval = 1

    # Write XML files in tmpdir
    with cdtemp():
        model.export_to_xml()
        yield


@pytest.fixture(scope='module')
def random_ray_pincell_model():
    """Set up a random ray model to test with and delete files when done"""
    openmc.reset_auto_ids()
    # Write XML and MGXS files in tmpdir
    with cdtemp():
        model = random_ray_pin_cell()
        model.settings.batches = 200
        model.settings.inactive = 50
        model.settings.particles = 50
        model.export_to_xml()
        yield

@pytest.fixture(scope='module')
def lib_init(pincell_model, mpi_intracomm):
    openmc.lib.init(intracomm=mpi_intracomm)
    yield
    openmc.lib.finalize()


@pytest.fixture(scope='module')
def lib_simulation_init(lib_init):
    openmc.lib.simulation_init()
    yield


@pytest.fixture(scope='module')
def lib_run(lib_simulation_init):
    openmc.lib.run()


@pytest.fixture(scope='module')
def pincell_model_w_univ():
    """Set up a model to test with and delete files when done"""
    openmc.reset_auto_ids()
    pincell = openmc.examples.pwr_pin_cell()
    clad_univ = openmc.Universe(cells=[openmc.Cell(fill=pincell.materials[1])])
    pincell.geometry.root_universe.cells[2].fill = clad_univ
    pincell.settings.verbosity = 1

    # Write XML files in tmpdir
    with cdtemp():
        pincell.export_to_xml()
        yield


def test_mesh_from_python_requires_init():
    mesh = openmc.RegularMesh(mesh_id=100)
    mesh.dimension = (1, 1)
    mesh.lower_left = (0.0, 0.0)
    mesh.upper_right = (1.0, 1.0)

    with pytest.raises(RuntimeError, match='must be initialized'):
        openmc.lib.Mesh.from_python(mesh)


def test_properties_volume_mode(sphere_model, run_in_tmpdir, mpi_intracomm, monkeypatch):
    monkeypatch.setattr(
        sphere_model.settings, 'temperature',
        {'method': 'interpolation', 'default': 600.0},
    )
    (cell_id,) = sphere_model.geometry.get_all_cells()
    sphere_model.export_to_model_xml()

    with openmc.lib.run_in_memory(args=['-c'], intracomm=mpi_intracomm):
        assert openmc.lib.settings.run_mode == 'volume'
        openmc.lib.export_properties('properties.h5')
        openmc.lib.import_properties('properties.h5')
        cell = openmc.lib.cells[cell_id]
        assert cell.get_temperature() == pytest.approx(600.0)
        with pytest.raises(exc.OpenMCError, match='finite, non-negative'):
            cell.set_temperature(-1.0)


def test_cell_mapping(lib_init):
    cells = openmc.lib.cells
    assert isinstance(cells, Mapping)
    assert len(cells) == 3
    for cell_id, cell in cells.items():
        assert isinstance(cell, openmc.lib.Cell)
        assert cell_id == cell.id


def test_cell(lib_init):
    cell = openmc.lib.cells[1]
    assert isinstance(cell.fill, openmc.lib.Material)
    cell.fill = openmc.lib.materials[1]
    assert str(cell) == '<Cell(id=1)>'
    assert cell.name == "Fuel"
    cell.name = "Not fuel"
    assert cell.name == "Not fuel"
    assert cell.num_instances == 1


def test_cell_temperature(lib_init):
    cell = openmc.lib.cells[1]
    cell.set_temperature(100.0, 0)
    assert cell.get_temperature(0) == pytest.approx(100.0)
    cell.set_temperature(200)
    assert cell.get_temperature() == pytest.approx(200.0)


def test_properties_temperature(lib_init):
    # Cell temperature should be 200 from above test
    cell = openmc.lib.cells[1]
    assert cell.get_temperature() == pytest.approx(200.0)

    # Export properties and change temperature
    openmc.lib.export_properties('properties.h5')
    cell.set_temperature(300.0)
    assert cell.get_temperature() == pytest.approx(300.0)

    # Import properties and check that temperature is restored
    openmc.lib.import_properties('properties.h5')
    assert cell.get_temperature() == pytest.approx(200.0)


def test_cell_density(lib_init):
    cell = openmc.lib.cells[1]
    print('density', cell.get_density())
    orig_density = cell.get_density()
    try:
        cell.set_density(1.5, 0)
        assert cell.get_density(0) == pytest.approx(1.5)
        cell.set_density(2.0)
        assert cell.get_density() == pytest.approx(2.0)
    finally:
        cell.set_density(orig_density)


def test_properties_cell_density(lib_init):
    # Cell density should be 2.0 from above test
    cell = openmc.lib.cells[1]
    orig_density = cell.get_density()

    # Export properties and change density
    openmc.lib.export_properties('properties.h5')
    cell.set_density(3.0)
    assert cell.get_density() == pytest.approx(3.0)

    # Import properties and check that density is restored
    openmc.lib.import_properties('properties.h5')
    assert cell.get_density() == pytest.approx(orig_density)


def test_new_cell(lib_init):
    with pytest.raises(exc.AllocationError):
        openmc.lib.Cell(1)
    new_cell = openmc.lib.Cell()
    new_cell_with_id = openmc.lib.Cell(10)
    assert len(openmc.lib.cells) == 5


def test_properties_fail_cell(lib_init):
    # The number of cells was changed in the previous test, so the properties
    # file is no longer valid
    with pytest.raises(exc.GeometryError, match="Number of cells"):
        openmc.lib.import_properties("properties.h5")


def test_material_mapping(lib_init):
    mats = openmc.lib.materials
    assert isinstance(mats, Mapping)
    assert len(mats) == 3
    for mat_id, mat in mats.items():
        assert isinstance(mat, openmc.lib.Material)
        assert mat_id == mat.id


def test_material(lib_init):
    m = openmc.lib.materials[3]
    assert m.nuclides == ['H1', 'O16', 'B10', 'B11']

    old_dens = m.densities
    test_dens = [1.0e-1, 2.0e-1, 2.5e-1, 1.0e-3]
    m.set_densities(m.nuclides, test_dens)
    assert m.densities == pytest.approx(test_dens)

    assert m.volume is None
    m.volume = 10.0
    assert m.volume == 10.0

    with pytest.raises(exc.OpenMCError):
        m.set_density(1.0, 'goblins')

    rho = 2.25e-2
    m.set_density(rho)
    assert sum(m.densities) == pytest.approx(rho)

    m.set_density(0.1, 'g/cm3')
    assert m.get_density('g/cm3') == pytest.approx(0.1)
    assert m.name == "Hot borated water"
    m.name = "Not hot borated water"
    assert m.name == "Not hot borated water"

    assert not m.depletable
    m.depletable = True
    assert m.depletable


def test_properties_density(lib_init):
    m = openmc.lib.materials[1]
    orig_density = m.get_density('atom/b-cm')
    orig_density_gpcc = m.get_density('g/cm3')

    # Export properties and change density
    openmc.lib.export_properties('properties.h5')
    m.set_density(orig_density_gpcc*2, 'g/cm3')
    assert m.get_density() == pytest.approx(orig_density*2)

    # Import properties and check that density was restored
    openmc.lib.import_properties('properties.h5')
    assert m.get_density() == pytest.approx(orig_density)

    with pytest.raises(ValueError):
        m.get_density('🥏')


def test_material_add_nuclide(lib_init):
    m = openmc.lib.materials[3]
    m.add_nuclide('Xe135', 1e-12)
    assert m.nuclides[-1] == 'Xe135'
    assert m.densities[-1] == 1e-12


def test_new_material(lib_init):
    with pytest.raises(exc.AllocationError):
        openmc.lib.Material(1)
    new_mat = openmc.lib.Material()
    new_mat_with_id = openmc.lib.Material(10)
    assert len(openmc.lib.materials) == 5


def test_properties_fail_material(lib_init):
    # The number of materials was changed in the previous test, so the properties
    # file is no longer valid
    with pytest.raises(exc.GeometryError, match="Number of materials"):
        openmc.lib.import_properties("properties.h5")


def test_nuclide_mapping(lib_init):
    nucs = openmc.lib.nuclides
    assert isinstance(nucs, Mapping)
    assert len(nucs) == 13
    for name, nuc in nucs.items():
        assert isinstance(nuc, openmc.lib.Nuclide)
        assert name == nuc.name


def test_settings(lib_init):
    settings = openmc.lib.settings
    assert settings.inactive == 5
    assert settings.generations_per_batch == 1
    assert settings.particles == 100
    assert settings.seed == 1
    assert settings.event_based is False
    settings.seed = 11

    new_values = {
        'cmfd_run': not settings.cmfd_run,
        'entropy_on': not settings.entropy_on,
        'generations_per_batch': settings.generations_per_batch + 1,
        'inactive': settings.inactive + 1,
        'max_lost_particles': settings.max_lost_particles + 1,
        'max_write_lost_particles': settings.max_write_lost_particles + 1,
        'need_depletion_rx': not settings.need_depletion_rx,
        'output_summary': not settings.output_summary,
        'particles': settings.particles + 1,
        'photon_transport': not settings.photon_transport,
        'rel_max_lost_particles': settings.rel_max_lost_particles + 0.01,
        'reduce_tallies': not settings.reduce_tallies,
        'restart_run': not settings.restart_run,
        'run_CE': not settings.run_CE,
        'trigger_on': not settings.trigger_on,
        'verbosity': settings.verbosity + 1,
        'event_based': not settings.event_based,
        'weight_windows_on': not settings.weight_windows_on,
    }
    original_values = {
        name: getattr(settings, name) for name in new_values
    }
    original_run_mode = settings.run_mode

    try:
        for name, value in new_values.items():
            setattr(settings, name, value)
            assert getattr(settings, name) == value

        settings.run_mode = 'plot'
        assert settings.run_mode == 'plot'
        assert isinstance(settings.path_statepoint, str)
    finally:
        for name, value in original_values.items():
            setattr(settings, name, value)
        settings.run_mode = original_run_mode

    assert isinstance(openmc.lib._coord_levels(), int)


def test_feature_enabled():
    assert isinstance(openmc.lib.feature_enabled('dagmc'), bool)
    assert isinstance(openmc.lib.feature_enabled('libmesh'), bool)
    assert isinstance(openmc.lib.feature_enabled('strict_fp'), bool)
    assert isinstance(openmc.lib.feature_enabled('uwuw'), bool)
    with pytest.raises(exc.InvalidArgumentError, match="Unknown build feature"):
        openmc.lib.feature_enabled('not-a-feature')


def test_tally_mapping(lib_init):
    tallies = openmc.lib.tallies
    assert isinstance(tallies, Mapping)
    assert len(tallies) == 3
    for tally_id, tally in tallies.items():
        assert isinstance(tally, openmc.lib.Tally)
        assert tally_id == tally.id


def test_energy_function_filter(lib_init):
    """Test special __new__ and __init__ for EnergyFunctionFilter"""
    efunc = openmc.lib.EnergyFunctionFilter([0.0, 1.0], [0.0, 2.0])
    assert len(efunc.energy) == 2
    assert (efunc.energy == [0.0, 1.0]).all()
    assert len(efunc.y) == 2
    assert (efunc.y == [0.0, 2.0]).all()

    # Default should be lin-lin
    assert efunc.interpolation == 'linear-linear'
    efunc.interpolation = 'histogram'
    assert efunc.interpolation == 'histogram'


def test_tally(lib_init):
    t = openmc.lib.tallies[1]
    assert t.type == 'volume'
    assert len(t.filters) == 2
    assert isinstance(t.filters[0], openmc.lib.MaterialFilter)
    assert isinstance(t.filters[1], openmc.lib.EnergyFilter)

    # Create new filter and replace existing
    with pytest.raises(exc.AllocationError):
        openmc.lib.MaterialFilter(uid=1)
    mats = openmc.lib.materials
    f = openmc.lib.MaterialFilter([mats[2], mats[1]])
    assert f.bins[0] == mats[2]
    assert f.bins[1] == mats[1]
    t.filters = [f]
    assert t.filters == [f]

    assert t.nuclides == ['U235', 'U238']
    with pytest.raises(exc.DataError):
        t.nuclides = ['Zr2']
    t.nuclides = ['U234', 'Zr90']
    assert t.nuclides == ['U234', 'Zr90']

    assert t.scores == ['total', '(n,elastic)', '(n,gamma)']
    new_scores = ['scatter', 'fission', 'nu-fission', '(n,2n)']
    t.scores = new_scores
    assert t.scores == new_scores

    t2 = openmc.lib.tallies[2]
    assert len(t2.filters) == 2
    assert isinstance(t2.filters[0], openmc.lib.ZernikeFilter)
    assert isinstance(t2.filters[1], openmc.lib.CellFilter)
    assert len(t2.filters[1].bins) == 3
    assert t2.filters[0].order == 5

    t3 = openmc.lib.tallies[3]
    assert len(t3.filters) == 1
    t3_f = t3.filters[0]
    assert isinstance(t3_f, openmc.lib.EnergyFunctionFilter)
    assert len(t3_f.energy) == 2
    assert len(t3_f.y) == 2
    t3_f.set_data([0.0, 1.0, 2.0], [0.0, 1.0, 4.0])
    assert len(t3_f.energy) == 3
    assert len(t3_f.y) == 3


def test_new_tally(lib_init):
    with pytest.raises(exc.AllocationError):
        openmc.lib.Material(1)
    new_tally = openmc.lib.Tally()
    new_tally.scores = ['flux']
    new_tally_with_id = openmc.lib.Tally(10)
    new_tally_with_id.scores = ['flux']
    assert len(openmc.lib.tallies) == 5


def test_delete_tally(lib_init):
    # delete tally 10 which was added in the above test
    # check length is one less than before
    del openmc.lib.tallies[10]
    assert len(openmc.lib.tallies) == 4


def test_invalid_tally_id(lib_init):
    # attempt to access a tally that is guaranteed not to have a valid index
    max_id = max(openmc.lib.tallies.keys())
    with pytest.raises(KeyError):
        openmc.lib.tallies[max_id+1]


def test_tally_activate(lib_simulation_init):
    t = openmc.lib.tallies[1]
    assert not t.active
    t.active = True
    assert t.active


def test_tally_multiply_density(lib_simulation_init):
    # multiply_density is True by default
    t = openmc.lib.tallies[1]
    assert t.multiply_density

    # Make sure setting multiply_density works
    t.multiply_density = False
    assert not t.multiply_density

    # Reset to True
    t.multiply_density = True


def test_tally_writable(lib_simulation_init):
    t = openmc.lib.tallies[1]
    assert t.writable
    t.writable = False
    assert not t.writable
    # Revert tally to writable state for lib_run fixtures
    t.writable = True


def test_tally_results(lib_run):
    t = openmc.lib.tallies[1]
    assert t.num_realizations == 10  # t was made active in test_tally_active
    assert np.all(t.mean >= 0)
    nonzero = (t.mean > 0.0)
    assert np.all(t.std_dev[nonzero] >= 0)
    assert np.all(t.ci_width()[nonzero] >= 1.95*t.std_dev[nonzero])

    t2 = openmc.lib.tallies[2]
    n = 5
    assert t2.mean.size == (n + 1) * (n + 2) // 2 * 3 # Number of Zernike coeffs * 3 cells


def test_global_tallies(lib_run):
    assert openmc.lib.num_realizations() == 5
    gt = openmc.lib.global_tallies()
    for mean, std_dev in gt:
        assert mean >= 0


def test_statepoint(lib_run):
    openmc.lib.statepoint_write('test_sp.h5')
    assert os.path.exists('test_sp.h5')


def test_source_bank(lib_run):
    source = openmc.lib.source_bank()
    assert np.all(source['E'] > 0.0)
    assert np.all(source['wgt'] == 1.0)
    assert np.allclose(np.linalg.norm(source['u'], axis=1), 1.0)


def test_by_batch(lib_run):
    openmc.lib.hard_reset()

    # Running next batch before simulation is initialized should raise an
    # exception
    with pytest.raises(exc.AllocationError):
        openmc.lib.next_batch()

    openmc.lib.simulation_init()
    try:
        for _ in openmc.lib.iter_batches():
            # Make sure we can get k-effective during inactive/active batches
            mean, std_dev = openmc.lib.keff()
            assert 0.0 < mean < 2.5
            assert std_dev > 0.0
        assert openmc.lib.num_realizations() == 5

        for i in range(3):
            openmc.lib.next_batch()
        assert openmc.lib.num_realizations() == 8

    finally:
        openmc.lib.simulation_finalize()


def test_set_n_batches(lib_run):
    # Run simulation_init so that current_batch reset to 0
    openmc.lib.hard_reset()
    openmc.lib.simulation_init()

    settings = openmc.lib.settings
    assert settings.get_batches() == 10

    # Setting n_batches less than n_inactive should raise error
    with pytest.raises(exc.InvalidArgumentError):
        settings.set_batches(3)
    # n_batches should stay the same
    assert settings.get_batches() == 10

    for i in range(7):
        openmc.lib.next_batch()
    # n_batches should stay the same
    assert settings.get_batches() == 10

    # Change n_batches from 10 to 20
    settings.set_batches(20)
    for _ in openmc.lib.iter_batches():
        pass
    openmc.lib.simulation_finalize()

    # n_active should have been overwritten from 5 to 15
    assert openmc.lib.num_realizations() == 15

    # Ensure statepoint created at new value of n_batches
    assert os.path.exists('statepoint.20.h5')


def test_reset(lib_run):
    # Init and run 10 batches.
    openmc.lib.hard_reset()
    openmc.lib.simulation_init()
    try:
        for i in range(20):
            openmc.lib.next_batch()

        # Make sure there are 15 realizations for the 15 active batches.
        assert openmc.lib.num_realizations() == 15
        assert openmc.lib.tallies[2].num_realizations == 15
        _, keff_sd1 = openmc.lib.keff()
        tally_sd1 = openmc.lib.tallies[2].std_dev[0]

        # Reset and run 3 more batches.  Check the number of realizations.
        openmc.lib.reset()
        for i in range(3):
            openmc.lib.next_batch()
        assert openmc.lib.num_realizations() == 3
        assert openmc.lib.tallies[2].num_realizations == 3

        # Check the tally std devs to make sure results were cleared.
        _, keff_sd2 = openmc.lib.keff()
        tally_sd2 = openmc.lib.tallies[2].std_dev[0]
        assert keff_sd2 > keff_sd1
        assert tally_sd2 > tally_sd1

    finally:
        openmc.lib.simulation_finalize()


def test_reproduce_keff(lib_init):
    # Get k-effective after run
    openmc.lib.hard_reset()
    openmc.lib.run()
    keff0 = openmc.lib.keff()

    # Reset, run again, and get k-effective again. they should match
    openmc.lib.hard_reset()
    openmc.lib.run()
    keff1 = openmc.lib.keff()
    assert keff0 == pytest.approx(keff1)


def test_find_cell(lib_init):
    cell, instance = openmc.lib.find_cell((0., 0., 0.))
    assert cell is openmc.lib.cells[1]
    cell, instance = openmc.lib.find_cell((0.4, 0., 0.))
    assert cell is openmc.lib.cells[2]
    with pytest.raises(exc.GeometryError):
        openmc.lib.find_cell((100., 100., 100.))


def test_find_material(lib_init):
    mat = openmc.lib.find_material((0., 0., 0.))
    assert mat is openmc.lib.materials[1]
    mat = openmc.lib.find_material((0.4, 0., 0.))
    assert mat is openmc.lib.materials[2]


def test_regular_mesh(lib_init):
    mesh = openmc.lib.RegularMesh()
    mesh.name = 'runtime mesh'
    assert mesh.name == 'runtime mesh'
    mesh.dimension = (2, 3, 4)
    assert mesh.dimension == (2, 3, 4)
    with pytest.raises(exc.AllocationError):
        mesh2 = openmc.lib.RegularMesh(mesh.id)

    # Make sure each combination of parameters works
    ll = (0., 0., 0.)
    ur = (10., 10., 10.)
    width = (1., 1., 1.)
    mesh.set_parameters(lower_left=ll, upper_right=ur)
    assert mesh.lower_left == pytest.approx(ll)
    assert mesh.upper_right == pytest.approx(ur)
    mesh.set_parameters(lower_left=ll, width=width)
    assert mesh.lower_left == pytest.approx(ll)
    assert mesh.width == pytest.approx(width)
    mesh.set_parameters(upper_right=ur, width=width)
    assert mesh.upper_right == pytest.approx(ur)
    assert mesh.width == pytest.approx(width)

    np.testing.assert_allclose(mesh.volumes, 1.0)

    # bounding box
    mesh.set_parameters(lower_left=ll, upper_right=ur)
    bbox = mesh.bounding_box
    np.testing.assert_allclose(bbox.lower_left, ll)
    np.testing.assert_allclose(bbox.upper_right, ur)

    meshes = openmc.lib.meshes
    assert isinstance(meshes, Mapping)
    assert len(meshes) == 1
    for mesh_id, mesh in meshes.items():
        assert isinstance(mesh, openmc.lib.RegularMesh)
        assert mesh_id == mesh.id

    mf = openmc.lib.MeshFilter(mesh)
    assert mf.mesh == mesh
    np.testing.assert_array_equal(mf.rotation, np.zeros(3))

    # confirm rotations can be set and retrieved correctly
    test_rotations = (
        (180.0, 0.0, 0.0),
        np.eye(3),
        np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]]),
    )
    for rotation in test_rotations:
        mf.rotation = rotation
        np.testing.assert_array_equal(mf.rotation, rotation)

    translation = (1.0, 2.0, 3.0)

    mf = openmc.lib.MeshFilter(mesh)
    assert mf.mesh == mesh
    mf.translation = translation
    assert mf.translation == translation

    msf = openmc.lib.MeshSurfaceFilter(mesh)
    assert msf.mesh == mesh
    msf.translation = translation
    assert msf.translation == translation

    # Test material volumes
    mesh = openmc.lib.RegularMesh()
    mesh.dimension = (2, 2, 1)
    mesh.set_parameters(lower_left=(-0.63, -0.63, -0.5),
                        upper_right=(0.63, 0.63, 0.5))
    vols = mesh.material_volumes()
    assert vols.num_elements == 4
    for i in range(vols.num_elements):
        elem_vols = vols.by_element(i)
        assert sum(f[1] for f in elem_vols) == pytest.approx(1.26 * 1.26 / 4)

    # If the mesh extends beyond the boundaries of the model, outside regions
    # should be treated as void.
    mesh.dimension = (1, 1, 1)
    mesh.set_parameters(lower_left=(-1.0, -1.0, -0.5),
                        upper_right=(1.0, 1.0, 0.5))
    vols = mesh.material_volumes()
    assert vols.num_elements == 1
    elem_vols = vols.by_element(0)
    assert any(mat_id is None for mat_id, _ in elem_vols)
    assert sum(f[1] for f in elem_vols) == pytest.approx(4.0)


def test_regular_mesh_get_plot_bins(lib_init):
    mesh: openmc.lib.RegularMesh = openmc.lib.meshes[2]
    mesh.dimension = (2, 2, 1)
    mesh.set_parameters(lower_left=(-1.0, -1.0, -0.5),
                        upper_right=(1.0, 1.0, 0.5))

    # Get bins for a plot view covering only a single mesh bin
    mesh_bins = mesh.get_plot_bins((-0.5, -0.5, 0.), (0.1, 0.1), 'xy', (20, 20))
    assert (mesh_bins == 0).all()
    mesh_bins = mesh.get_plot_bins((0.5, 0.5, 0.), (0.1, 0.1), 'xy', (20, 20))
    assert (mesh_bins == 3).all()

    # Get bins for a plot view covering all mesh bins. Note that the y direction
    # (first dimension) is flipped for plotting purposes
    mesh_bins = mesh.get_plot_bins((0., 0., 0.), (2., 2.), 'xy', (20, 20))
    assert (mesh_bins[:10, :10] == 2).all()
    assert (mesh_bins[:10, 10:] == 3).all()
    assert (mesh_bins[10:, :10] == 0).all()
    assert (mesh_bins[10:, 10:] == 1).all()

    # Get bins for a plot view outside of the mesh
    mesh_bins = mesh.get_plot_bins((100., 100., 0.), (2., 2.), 'xy', (20, 20))
    assert (mesh_bins == -1).all()


def test_rectilinear_mesh(lib_init):
    mesh = openmc.lib.RectilinearMesh()
    x_grid = [-10., 0., 10.]
    y_grid = [0., 10., 20.]
    z_grid = [10., 20., 30.]
    mesh.set_grid(x_grid, y_grid, z_grid)
    assert np.all(mesh.lower_left == (-10., 0., 10.))
    assert np.all(mesh.upper_right == (10., 20., 30.))
    assert np.all(mesh.dimension == (2, 2, 2))
    for i, diff_x in enumerate(np.diff(x_grid)):
        for j, diff_y in enumerate(np.diff(y_grid)):
            for k, diff_z in enumerate(np.diff(z_grid)):
                assert np.all(mesh.width[i, j, k, :] == (10, 10, 10))

    np.testing.assert_allclose(mesh.volumes, 1000.0)

    # bounding box
    bbox = mesh.bounding_box
    np.testing.assert_allclose(bbox.lower_left, (-10., 0., 10.))
    np.testing.assert_allclose(bbox.upper_right, (10., 20., 30.))

    with pytest.raises(exc.AllocationError):
        mesh2 = openmc.lib.RectilinearMesh(mesh.id)

    meshes = openmc.lib.meshes
    assert isinstance(meshes, Mapping)
    assert len(meshes) == 3

    mesh = meshes[mesh.id]
    assert isinstance(mesh, openmc.lib.RectilinearMesh)

    mf = openmc.lib.MeshFilter(mesh)
    assert mf.mesh == mesh

    msf = openmc.lib.MeshSurfaceFilter(mesh)
    assert msf.mesh == mesh

    # Test material volumes
    mesh = openmc.lib.RectilinearMesh()
    w = 1.26
    mesh.set_grid([-w/2, -w/4, w/2], [-w/2, -w/4, w/2], [-0.5, 0.5])

    vols = mesh.material_volumes()
    assert vols.num_elements == 4
    assert sum(f[1] for f in vols.by_element(0)) == pytest.approx(w/4 * w/4)
    assert sum(f[1] for f in vols.by_element(1)) == pytest.approx(w/4 * 3*w/4)
    assert sum(f[1] for f in vols.by_element(2)) == pytest.approx(3*w/4 * w/4)
    assert sum(f[1] for f in vols.by_element(3)) == pytest.approx(3*w/4 * 3*w/4)


def test_cylindrical_mesh(lib_init):
    deg2rad = lambda deg: deg*pi/180
    mesh = openmc.lib.CylindricalMesh()
    r_grid = [0., 5., 10.]
    phi_grid = np.radians([0., 10., 20.])
    z_grid = [10., 20., 30.]
    mesh.set_grid(r_grid, phi_grid, z_grid)
    assert np.all(mesh.lower_left == (0., 0., 10.))
    assert np.all(mesh.upper_right == (10., deg2rad(20.), 30.))
    assert np.all(mesh.dimension == (2, 2, 2))
    for i, _ in enumerate(np.diff(r_grid)):
        for j, _ in enumerate(np.diff(phi_grid)):
            for k, _ in enumerate(np.diff(z_grid)):
                assert np.allclose(mesh.width[i, j, k, :], (5, deg2rad(10), 10))

    mesh.origin = (1.0, 2.0, 3.0)
    np.testing.assert_allclose(mesh.origin, (1.0, 2.0, 3.0))
    assert np.all(mesh.dimension == (2, 2, 2))
    mesh.origin = (0.0, 0.0, 0.0)

    np.testing.assert_allclose(mesh.volumes[::2], 10/360 * pi * 5**2 * 10)
    np.testing.assert_allclose(mesh.volumes[1::2], 10/360 * pi * (10**2 - 5**2) * 10)

    # bounding box
    bbox = mesh.bounding_box
    np.testing.assert_allclose(bbox.lower_left, (-10., -10., 10.))
    np.testing.assert_allclose(bbox.upper_right, (10., 10., 30.))

    with pytest.raises(exc.AllocationError):
        mesh2 = openmc.lib.CylindricalMesh(mesh.id)

    meshes = openmc.lib.meshes
    assert isinstance(meshes, Mapping)
    assert len(meshes) == 5

    mesh = meshes[mesh.id]
    assert isinstance(mesh, openmc.lib.CylindricalMesh)

    mf = openmc.lib.MeshFilter(mesh)
    assert mf.mesh == mesh

    msf = openmc.lib.MeshSurfaceFilter(mesh)
    assert msf.mesh == mesh

    # Test material volumes
    mesh = openmc.lib.CylindricalMesh()
    r_grid = (0., 0.25, 0.5)
    phi_grid = np.linspace(0., 2.0*pi, 4)
    z_grid = (-0.5, 0.5)
    mesh.set_grid(r_grid, phi_grid, z_grid)

    vols = mesh.material_volumes()
    assert vols.num_elements == 6
    for i in range(0, 6, 2):
        assert sum(f[1] for f in vols.by_element(i)) == pytest.approx(pi * 0.25**2 / 3)
    for i in range(1, 6, 2):
        assert sum(f[1] for f in vols.by_element(i)) == pytest.approx(pi * (0.5**2 - 0.25**2) / 3)


def test_spherical_mesh(lib_init):
    deg2rad = lambda deg: deg*np.pi/180
    mesh = openmc.lib.SphericalMesh()
    r_grid = [0., 5., 10.]
    theta_grid = np.radians([0., 10., 20.])
    phi_grid = np.radians([10., 20., 30.])
    mesh.set_grid(r_grid, theta_grid, phi_grid)
    assert np.all(mesh.lower_left == (0., 0., deg2rad(10.)))
    assert np.all(mesh.upper_right == (10., deg2rad(20.), deg2rad(30.)))
    assert np.all(mesh.dimension == (2, 2, 2))
    for i, _ in enumerate(np.diff(r_grid)):
        for j, _ in enumerate(np.diff(theta_grid)):
            for k, _ in enumerate(np.diff(phi_grid)):
                assert np.allclose(mesh.width[i, j, k, :], (5, deg2rad(10), deg2rad(10)))

    mesh.origin = (-1.0, -2.0, -3.0)
    np.testing.assert_allclose(mesh.origin, (-1.0, -2.0, -3.0))
    assert np.all(mesh.dimension == (2, 2, 2))
    mesh.origin = (0.0, 0.0, 0.0)

    dtheta = lambda d1, d2: np.cos(deg2rad(d1)) - np.cos(deg2rad(d2))
    f = 1/3 * deg2rad(10.)
    np.testing.assert_allclose(mesh.volumes[::4],  f * 5**3 * dtheta(0., 10.))
    np.testing.assert_allclose(mesh.volumes[1::4], f * (10**3 - 5**3) * dtheta(0., 10.))
    np.testing.assert_allclose(mesh.volumes[2::4], f * 5**3 * dtheta(10., 20.))
    np.testing.assert_allclose(mesh.volumes[3::4], f * (10**3 - 5**3) * dtheta(10., 20.))

    # bounding box
    bbox = mesh.bounding_box
    np.testing.assert_allclose(bbox.lower_left, (-10., -10., -10.))
    np.testing.assert_allclose(bbox.upper_right, (10., 10., 10.))

    with pytest.raises(exc.AllocationError):
        mesh2 = openmc.lib.SphericalMesh(mesh.id)

    meshes = openmc.lib.meshes
    assert isinstance(meshes, Mapping)
    assert len(meshes) == 7

    mesh = meshes[mesh.id]
    assert isinstance(mesh, openmc.lib.SphericalMesh)

    mf = openmc.lib.MeshFilter(mesh)
    assert mf.mesh == mesh

    msf = openmc.lib.MeshSurfaceFilter(mesh)
    assert msf.mesh == mesh

    # Test material volumes
    mesh = openmc.lib.SphericalMesh()
    r_grid = (0., 0.25, 0.5)
    theta_grid = np.linspace(0., pi, 3)
    phi_grid = np.linspace(0., 2.0*pi, 4)
    mesh.set_grid(r_grid, theta_grid, phi_grid)

    vols = mesh.material_volumes()
    assert vols.num_elements == 12
    d_theta = theta_grid[1] - theta_grid[0]
    d_phi = phi_grid[1] - phi_grid[0]
    for i in range(0, 12, 2):
        assert sum(f[1] for f in vols.by_element(i)) == pytest.approx(
            0.25**3 / 3 * d_theta * d_phi * 2/pi)
    for i in range(1, 12, 2):
        assert sum(f[1] for f in vols.by_element(i)) == pytest.approx(
            (0.5**3 - 0.25**3) / 3 * d_theta * d_phi * 2/pi)


def test_mesh_from_python(lib_init):
    regular = openmc.RegularMesh(mesh_id=101, name='regular')
    regular.dimension = (2, 3)
    regular.lower_left = (0.0, 1.0)
    regular.upper_right = (2.0, 4.0)
    lib_regular = openmc.lib.Mesh.from_python(regular)
    assert isinstance(lib_regular, openmc.lib.RegularMesh)
    assert lib_regular.id == regular.id
    assert lib_regular.name == regular.name
    assert lib_regular.dimension == regular.dimension
    np.testing.assert_allclose(lib_regular.lower_left, regular.lower_left)
    np.testing.assert_allclose(lib_regular.upper_right, regular.upper_right)

    rectilinear = openmc.RectilinearMesh(mesh_id=102, name='rectilinear')
    rectilinear.x_grid = (-2.0, 0.0, 3.0)
    rectilinear.y_grid = (1.0, 4.0)
    rectilinear.z_grid = (-5.0, 0.0, 5.0)
    lib_rectilinear = openmc.lib.Mesh.from_python(rectilinear)
    assert isinstance(lib_rectilinear, openmc.lib.RectilinearMesh)
    assert lib_rectilinear.id == rectilinear.id
    assert lib_rectilinear.name == rectilinear.name
    assert tuple(lib_rectilinear.dimension) == rectilinear.dimension
    np.testing.assert_allclose(
        lib_rectilinear.lower_left, rectilinear.lower_left)
    np.testing.assert_allclose(
        lib_rectilinear.upper_right, rectilinear.upper_right)

    cylindrical = openmc.CylindricalMesh(
        r_grid=(0.0, 1.0, 2.0), phi_grid=(0.0, np.pi),
        z_grid=(-1.0, 1.0), origin=(1.0, 2.0, 3.0), mesh_id=103,
        name='cylindrical')
    lib_cylindrical = openmc.lib.Mesh.from_python(cylindrical)
    assert isinstance(lib_cylindrical, openmc.lib.CylindricalMesh)
    assert lib_cylindrical.id == cylindrical.id
    assert lib_cylindrical.name == cylindrical.name
    assert tuple(lib_cylindrical.dimension) == cylindrical.dimension
    np.testing.assert_allclose(lib_cylindrical.origin, cylindrical.origin)

    spherical = openmc.SphericalMesh(
        r_grid=(0.0, 1.0), theta_grid=(0.0, np.pi),
        phi_grid=(0.0, 2.0 * np.pi), origin=(-1.0, -2.0, -3.0),
        mesh_id=104, name='spherical')
    lib_spherical = openmc.lib.Mesh.from_python(spherical)
    assert isinstance(lib_spherical, openmc.lib.SphericalMesh)
    assert lib_spherical.id == spherical.id
    assert lib_spherical.name == spherical.name
    assert tuple(lib_spherical.dimension) == spherical.dimension
    np.testing.assert_allclose(lib_spherical.origin, spherical.origin)

    with pytest.raises(TypeError, match='cannot convert'):
        openmc.lib.RegularMesh.from_python(rectilinear)


def test_weight_windows_from_python(lib_init):
    mesh = openmc.RegularMesh(mesh_id=105, name='weight windows mesh')
    mesh.dimension = (2, 2)
    mesh.lower_left = (-1.0, -1.0)
    mesh.upper_right = (1.0, 1.0)
    lower = np.arange(1.0, 9.0)
    ww = openmc.WeightWindows(
        mesh, lower, upper_bound_ratio=5.0,
        energy_bounds=(0.0, 1.0, 10.0), particle_type='photon',
        survival_ratio=4.0, max_lower_bound_ratio=2.0, max_split=12,
        weight_cutoff=1.0e-20, id=201)

    lib_ww = openmc.lib.WeightWindows.from_python(ww)

    assert lib_ww.id == ww.id
    assert lib_ww.mesh.id == mesh.id
    assert lib_ww.particle == openmc.ParticleType.PHOTON
    np.testing.assert_allclose(lib_ww.energy_bounds, ww.energy_bounds)
    np.testing.assert_allclose(
        lib_ww.bounds[0], ww.lower_ww_bounds.ravel(order='F'))
    np.testing.assert_allclose(
        lib_ww.bounds[1], ww.upper_ww_bounds.ravel(order='F'))
    assert lib_ww.survival_ratio == ww.survival_ratio
    assert lib_ww.max_lower_bound_ratio == ww.max_lower_bound_ratio
    assert lib_ww.max_split == ww.max_split
    assert lib_ww.weight_cutoff == ww.weight_cutoff


def test_restart(lib_init, mpi_intracomm):
    # Finalize and re-init to make internal state consistent with XML.
    openmc.lib.hard_reset()
    openmc.lib.finalize()
    openmc.lib.init(intracomm=mpi_intracomm)
    openmc.lib.simulation_init()

    # Run for 7 batches then write a statepoint.
    for i in range(7):
        openmc.lib.next_batch()
    openmc.lib.statepoint_write('restart_test.h5', True)

    # Run 3 more batches and copy the keff.
    for i in range(3):
        openmc.lib.next_batch()
    keff0 = openmc.lib.keff()

    # Restart the simulation from the statepoint and the 3 remaining active batches.
    openmc.lib.simulation_finalize()
    openmc.lib.hard_reset()
    openmc.lib.finalize()
    openmc.lib.init(args=('-r', 'restart_test.h5'))
    openmc.lib.simulation_init()
    for i in range(3):
        openmc.lib.next_batch()
    keff1 = openmc.lib.keff()
    openmc.lib.simulation_finalize()

    # Compare the keff values.
    assert keff0 == pytest.approx(keff1)


def test_load_nuclide(lib_init):
    # load multiple nuclides
    openmc.lib.load_nuclide('H3')
    assert 'H3' in openmc.lib.nuclides
    openmc.lib.load_nuclide('Pu239')
    assert 'Pu239' in openmc.lib.nuclides
    # load non-existent nuclide
    with pytest.raises(exc.DataError):
        openmc.lib.load_nuclide('Pu3')


class LegacySlicePlot:
    origin = (0.0, 0.0, 0.0)
    width = 1.26
    height = 1.26
    basis = 'xy'
    h_res = 3
    v_res = 3
    level = -1


def test_id_map(lib_init):
    expected_ids = np.array([[(3, 0, 3), (2, 0, 2), (3, 0, 3)],
                             [(2, 0, 2), (1, 0, 1), (2, 0, 2)],
                             [(3, 0, 3), (2, 0, 2), (3, 0, 3)]], dtype='int32')

    with pytest.warns(FutureWarning, match="deprecated"):
        ids = openmc.lib.id_map(LegacySlicePlot())
    assert np.array_equal(expected_ids, ids)


def test_property_map(lib_init):
    expected_properties = np.array(
        [[(293.6, 0.740582), (293.6, 6.55), (293.6, 0.740582)],
         [ (293.6, 6.55), (293.6, 10.29769),  (293.6, 6.55)],
         [(293.6, 0.740582), (293.6, 6.55), (293.6, 0.740582)]], dtype='float')

    with pytest.warns(FutureWarning, match="deprecated"):
        properties = openmc.lib.property_map(LegacySlicePlot())
    assert np.allclose(expected_properties, properties, atol=1e-04)


def test_slice_data(lib_init):
    expected_properties = np.array(
        [[(293.6, 0.740582), (293.6, 6.55), (293.6, 0.740582)],
         [ (293.6, 6.55), (293.6, 10.29769),  (293.6, 6.55)],
         [(293.6, 0.740582), (293.6, 6.55), (293.6, 0.740582)]], dtype='float')
    origin = (0.0, 0.0, 0.0)
    _, properties = openmc.lib.slice_data(
        origin,
        width=(1.26, 1.26),
        basis='xy',
        pixels=(3, 3),
        include_properties=True
    )
    assert np.allclose(expected_properties, properties, atol=1e-04)


def test_voxel_data(lib_init):
    from openmc.lib.plot import _voxel_data

    origin = (0.0, 0.0, 0.0)
    width = (1.26, 1.26, 0.2)
    voxels = _voxel_data(origin, width, (3, 3, 1))
    slices, _ = openmc.lib.slice_data(
        origin, width=width[:2], pixels=(3, 3), include_properties=False)

    assert voxels.shape == (1, 3, 3, 3)
    assert voxels.dtype == np.int32
    np.testing.assert_array_equal(voxels[0], slices[::-1])

    level_voxels = _voxel_data(origin, width, (3, 3, 1), level=0)
    level_slices, _ = openmc.lib.slice_data(
        origin,
        width=width[:2],
        pixels=(3, 3),
        level=0,
        include_properties=False,
    )
    np.testing.assert_array_equal(level_voxels[0], level_slices[::-1])

    with pytest.raises(ValueError, match='pixels'):
        _voxel_data(origin, width, (3, 0, 1))


def test_solid_raytrace_plot(lib_init, pincell_model):
    # Ensure plot mapping can be accessed and grows after allocation
    n0 = len(openmc.lib.plots)
    plot = openmc.lib.SolidRayTracePlot()
    assert len(openmc.lib.plots) == n0 + 1
    assert plot.id in openmc.lib.plots
    assert openmc.lib.plots[plot.id] is plot

    # Exercise plot property getters/setters
    plot.pixels = (8, 6)
    assert plot.pixels == (8, 6)

    plot.color_by = openmc.lib.SolidRayTracePlot.COLOR_BY_MATERIAL
    assert plot.color_by == openmc.lib.SolidRayTracePlot.COLOR_BY_MATERIAL

    plot.camera_position = (2.0, 0.0, 1.0)
    plot.look_at = (0.0, 0.0, 0.0)
    plot.up = (0.0, 0.0, 1.0)
    plot.light_position = (3.0, 2.0, 4.0)
    plot.fov = 60.0
    plot.diffuse_fraction = 0.4
    assert plot.camera_position == pytest.approx((2.0, 0.0, 1.0))
    assert plot.look_at == pytest.approx((0.0, 0.0, 0.0))
    assert plot.up == pytest.approx((0.0, 0.0, 1.0))
    assert plot.light_position == pytest.approx((3.0, 2.0, 4.0))
    assert plot.fov == pytest.approx(60.0)
    assert plot.diffuse_fraction == pytest.approx(0.4)

    # Exercise color/visibility CAPI wrappers
    plot.set_default_colors()
    plot.set_color(1, (12, 34, 56))
    assert plot.get_color(1) == (12, 34, 56)
    plot.set_visibility(1, False)
    plot.set_visibility(1, True)

    # Confirm image creation path works and dimensions match pixels
    plot.update_view()
    image = plot.create_image()
    assert image.shape == (6, 8, 3)
    assert image.dtype == np.uint8

    # Change some properties and confirm image changes
    plot.set_color(1, (255, 0, 0))
    plot.update_view()
    image2 = plot.create_image()
    assert not np.array_equal(image, image2)

    # Solid raytrace uses Phong/diffuse shading, so rendered RGB values are
    # generally modulated and need not exactly match the assigned palette.
    changed = np.any(image != image2, axis=2)
    assert np.any(changed)
    assert np.mean(image2[..., 0][changed]) > np.mean(image[..., 0][changed])


def test_position(lib_init):

    pos = openmc.lib.plot._Position(1.0, 2.0, 3.0)

    assert tuple(pos) == (1.0, 2.0, 3.0)

    pos[0] = 1.3
    pos[1] = 2.3
    pos[2] = 3.3

    assert tuple(pos) == (1.3, 2.3, 3.3)


def test_global_bounding_box(lib_init):
    expected_llc = (-0.63, -0.63, -np.inf)
    expected_urc = (0.63, 0.63, np.inf)

    llc, urc = openmc.lib.global_bounding_box()

    assert tuple(llc) == expected_llc
    assert tuple(urc) == expected_urc


def test_trigger_set_n_batches(uo2_trigger_model, mpi_intracomm):
    openmc.lib.finalize()
    openmc.lib.init(intracomm=mpi_intracomm)
    openmc.lib.simulation_init()

    settings = openmc.lib.settings
    # Change n_batches to 12 and n_max_batches to 20
    settings.set_batches(12, set_max_batches=False, add_sp_batch=False)
    settings.set_batches(20, set_max_batches=True, add_sp_batch=True)

    assert settings.get_batches(get_max_batches=False) == 12
    assert settings.get_batches(get_max_batches=True) == 20

    for _ in openmc.lib.iter_batches():
        pass
    openmc.lib.simulation_finalize()

    # n_active should have been overwritten from 5 to 15
    assert openmc.lib.num_realizations() == 15

    # Ensure statepoint was created only at batch 20 when calling set_batches
    assert not os.path.exists('statepoint.12.h5')
    assert os.path.exists('statepoint.20.h5')


def test_cell_translation(pincell_model_w_univ, mpi_intracomm):
    openmc.lib.finalize()
    openmc.lib.init(intracomm=mpi_intracomm)
    # Cell 1 is filled with a material so it has a translation, but we can't
    # set it.
    cell = openmc.lib.cells[1]
    assert cell.translation == pytest.approx([0., 0., 0.])
    with pytest.raises(exc.GeometryError, match='not filled with'):
        cell.translation = (1., 0., -1.)

    # Cell 2 was given a universe, so we can assign it a translation vector
    cell = openmc.lib.cells[2]
    assert cell.translation == pytest.approx([0., 0., 0.])
    # This time we *can* set it
    cell.translation = (1., 0., -1.)
    assert cell.translation == pytest.approx([1., 0., -1.])
    openmc.lib.finalize()


def test_cell_rotation(pincell_model_w_univ, mpi_intracomm):
    openmc.lib.finalize()
    openmc.lib.init(intracomm=mpi_intracomm)
    # Cell 1 is filled with a material so we cannot rotate it, but we can get
    # its rotation matrix (which will be the identity matrix)
    cell = openmc.lib.cells[1]
    assert cell.rotation == pytest.approx([0., 0., 0.])
    with pytest.raises(exc.GeometryError, match='not filled with'):
        cell.rotation = (180., 0., 0.)

    # Now repeat with Cell 2 and we will be allowed to do it
    cell = openmc.lib.cells[2]
    assert cell.rotation == pytest.approx([0., 0., 0.])
    cell.rotation = (180., 0., 0.)
    assert cell.rotation == pytest.approx([180., 0., 0.])
    openmc.lib.finalize()


def test_sample_external_source(run_in_tmpdir, mpi_intracomm):
    # Define a simple model and export
    mat = openmc.Material()
    mat.add_nuclide('U235', 1.0e-2)
    sph = openmc.Sphere(r=100.0, boundary_type='vacuum')
    cell = openmc.Cell(fill=mat, region=-sph)
    model = openmc.Model()
    model.geometry = openmc.Geometry([cell])
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Box([-5., -5., -5.], [5., 5., 5.]),
        angle=openmc.stats.Monodirectional((0., 0., 1.)),
        energy=openmc.stats.Discrete([1.0e5], [1.0]),
        constraints={'fissionable': True}
    )
    model.settings.particles = 1000
    model.settings.batches = 10
    model.export_to_xml()

    # Sample some particles and make sure they match specified source
    openmc.lib.init()
    particles = openmc.lib.sample_external_source(10, prn_seed=3)
    assert len(particles) == 10
    for p in particles:
        assert -5. < p.r[0] < 5.
        assert -5. < p.r[1] < 5.
        assert -5. < p.r[2] < 5.
        assert p.u[0] == 0.0
        assert p.u[1] == 0.0
        assert p.u[2] == 1.0
        assert p.E == 1.0e5

    # Using the same seed should produce the same particles
    other_particles = openmc.lib.sample_external_source(10, prn_seed=3)
    assert len(other_particles) == 10
    for p1, p2 in zip(particles, other_particles):
        assert p1.r == p2.r
        assert p1.u == p2.u
        assert p1.E == p2.E
        assert p1.time == p2.time
        assert p1.wgt == p2.wgt

    # as_array should return a numpy structured array with matching values
    arr = openmc.lib.sample_external_source(10, prn_seed=3, as_array=True)
    assert isinstance(arr, np.ndarray)
    assert len(arr) == 10
    for p, row in zip(particles, arr):
        assert p.r == pytest.approx(row['r'])
        assert p.E == pytest.approx(row['E'])

    openmc.lib.finalize()

    # Make sure sampling works in volume calculation mode
    openmc.lib.init(["-c"])
    openmc.lib.sample_external_source(100)
    openmc.lib.finalize()


def test_random_ray(random_ray_pincell_model, mpi_intracomm):
    openmc.lib.finalize()
    openmc.lib.init(intracomm=mpi_intracomm)
    openmc.lib.simulation_init()
    openmc.lib.run_random_ray()
    keff = openmc.lib.keff()

    assert keff[0]==pytest.approx(1.3236826574065745)

    openmc.lib.finalize()


def test_restart_internal_tally(run_in_tmpdir, mpi_intracomm):
    """Restart from a statepoint that holds an internal tally.

    A tally that is not writable is stored in the statepoint with the
    attribute internal=1. Loading such a statepoint used to leave the HDF5
    group of that tally open. With parallel HDF5 the statepoint file then
    could not be closed and the restarted run exited with a non-zero
    status, which makes openmc.run() raise. With serial HDF5 the open
    handle is a silent leak, so this test passes on such builds either way.
    """
    openmc.lib.finalize()

    mat = openmc.Material()
    mat.add_nuclide('U235', 1.0)
    mat.set_density('g/cm3', 4.5)
    sphere = openmc.Sphere(r=10.0, boundary_type='vacuum')
    cell = openmc.Cell(fill=mat, region=-sphere)
    model = openmc.Model()
    model.geometry = openmc.Geometry([cell])
    model.settings.batches = 4
    model.settings.inactive = 2
    model.settings.particles = 100
    tally = openmc.Tally()
    tally.scores = ['flux']
    model.tallies = [tally]
    model.export_to_xml()

    # Run with the tally marked not writable so that the statepoint
    # stores it as internal
    openmc.lib.init(intracomm=mpi_intracomm)
    openmc.lib.tallies[tally.id].writable = False
    openmc.lib.run()
    openmc.lib.finalize()
    assert os.path.exists('statepoint.4.h5')

    # Restart from that statepoint and run two more batches
    model.settings.batches = 6
    model.settings.export_to_xml()
    kwargs = {'restart_file': 'statepoint.4.h5', 'openmc_exec': config['exe']}
    if config['mpi']:
        kwargs['mpi_args'] = [config['mpiexec'], '-n', config['mpi_np']]
    openmc.run(**kwargs)
    assert os.path.exists('statepoint.6.h5')
