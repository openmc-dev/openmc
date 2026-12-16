"""Bank writes must not hang when banks fill in different batches on each
MPI process (openmc-dev/openmc#4269)."""

import subprocess

import openmc
import pytest

from tests.regression_tests import config


pytestmark = pytest.mark.skipif(
    not config['mpi'], reason='Needs MPI with more than one process')


def make_model(write_setting):
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    xs = openmc.XSdata('medium', groups)
    xs.order = 0
    xs.set_total([1.0])
    xs.set_absorption([0.3])
    xs.set_scatter_matrix([[[0.7]]])
    library = openmc.MGXSLibrary(groups)
    library.add_xsdata(xs)
    library.export_to_hdf5('mgxs.h5')

    mat = openmc.Material()
    mat.set_density('macro', 1.0)
    mat.add_macroscopic('medium')
    materials = openmc.Materials([mat])
    materials.cross_sections = 'mgxs.h5'

    box = openmc.model.RectangularParallelepiped(
        -10, 10, -10, 10, -10, 10, boundary_type='vacuum')
    # A small sphere off the source, rarely reached, so that each process
    # fills its tiny bank in a different batch
    sphere = openmc.Sphere(x0=3.0, r=1.0)
    small = openmc.Cell(fill=mat, region=-sphere)
    rest = openmc.Cell(fill=mat, region=-box & +sphere)
    geometry = openmc.Geometry([small, rest])

    settings = openmc.Settings()
    settings.energy_mode = 'multi-group'
    settings.run_mode = 'fixed source'
    settings.batches = 40
    settings.particles = 40
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((0.0, 0.0, 0.0)))
    if write_setting == 'collision_track':
        settings.collision_track = {
            'cell_ids': [small.id], 'max_collisions': 2,
            'max_collision_track_files': 100}
    else:
        settings.surf_source_write = {
            'surface_ids': [sphere.id], 'max_particles': 2,
            'max_source_files': 100}
    return openmc.Model(geometry, materials, settings)


@pytest.mark.parametrize('write_setting', ['collision_track', 'surf_source'])
@pytest.mark.parametrize('seed', [1, 2, 3])
def test_bank_fills_unevenly(run_in_tmpdir, write_setting, seed):
    model = make_model(write_setting)
    model.settings.seed = seed
    model.export_to_model_xml()
    args = [config['mpiexec'], '-n', config['mpi_np'], config['exe']]
    # Before the fix, a process whose bank filled waited alone in a
    # collective and the run never finished
    result = subprocess.run(args, capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
