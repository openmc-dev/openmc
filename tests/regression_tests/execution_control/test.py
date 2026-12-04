"""Batch-boundary execution control for fixed-source simulations."""

import numpy as np
import pytest

import openmc
from tests.regression_tests import config


def model(batches, control=None):
    openmc.reset_auto_ids()
    material = openmc.Material()
    material.add_nuclide('H1', 1.0)
    material.set_density('g/cm3', 0.01)
    boundary = openmc.Sphere(r=10.0, boundary_type='vacuum')
    cell = openmc.Cell(fill=material, region=-boundary)
    settings = openmc.Settings(run_mode='fixed source', batches=batches,
                               particles=1000, seed=12345)
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((0., 0., 0.)),
        energy=openmc.stats.Discrete([1e6], [1.]))
    settings.statepoint = {'batches': [batches]}
    if control is not None:
        settings.execution_control = control
    tally = openmc.Tally(name='flux')
    tally.filters = [openmc.CellFilter(cell)]
    tally.scores = ['flux']
    return openmc.Model(geometry=openmc.Geometry([cell]),
                        materials=openmc.Materials([material]),
                        settings=settings, tallies=openmc.Tallies([tally]))


def run(problem, folder):
    problem.export_to_xml(directory=folder)
    mpi_args = ([config['mpiexec'], '-n', config['mpi_np']]
                if config['mpi'] else None)
    openmc.run(cwd=folder, openmc_exec=config['exe'], mpi_args=mpi_args,
               event_based=config['event'])


def stats(folder, batch):
    with openmc.StatePoint(folder / f'statepoint.{batch}.h5',
                           autolink=False) as sp:
        assert sp.current_batch == batch
        tally = sp.get_tally(name='flux')
        assert tally.num_realizations == batch
        values = tally.sum.copy(), tally.sum_sq.copy()
        assert all(np.isfinite(x).all() and np.any(x > 0) for x in values)
        return values


@pytest.mark.parametrize('control, stop, expected', [
    ({}, False, [6]),
    ({'checkpoint_interval': 1e-9, 'keep_statepoints': 2}, False, [5, 6]),
    ({'stop_file': 'openmc.stop'}, True, [1]),
    ({'max_walltime': 1e-9}, False, [1]),
], ids=['disabled', 'rolling', 'stop_file', 'walltime'])
def test_execution_control(tmp_path, control, stop, expected):
    reference = tmp_path / 'reference'
    reference.mkdir()
    run(model(expected[-1]), reference)
    reference_stats = stats(reference, expected[-1])

    folder = tmp_path / 'controlled'
    folder.mkdir()
    if stop:
        (folder / 'openmc.stop').touch()
    run(model(6, control), folder)
    if stop:
        assert (folder / 'openmc.stop').exists()
    assert sorted(p.name for p in folder.glob('statepoint.*.h5')) == [
        f'statepoint.{b}.h5' for b in expected]
    assert not list(folder.glob('.*.partial.h5'))
    for batch in expected:
        values = stats(folder, batch)
    for x, y in zip(reference_stats, values):
        np.testing.assert_allclose(x, y, rtol=1e-12, atol=0)


def test_statepoint_collision(tmp_path):
    existing = tmp_path / 'statepoint.3.h5'
    existing.write_bytes(b'preexisting file')
    control = {'checkpoint_interval': 1e-9, 'keep_statepoints': 2}
    with pytest.raises(RuntimeError, match='requires a new statepoint path'):
        run(model(6, control), tmp_path)
    assert existing.read_bytes() == b'preexisting file'
    for batch in (1, 2):
        stats(tmp_path, batch)
    assert not list(tmp_path.glob('.*.partial.h5'))


@pytest.mark.parametrize('threshold, batch', [(1.0, 4), (1e-12, 8)])
def test_tally_trigger(tmp_path, threshold, batch):
    results = []
    for name, control in [('reference', None), ('controlled', {
            'checkpoint_interval': 1e-9, 'keep_statepoints': 2})]:
        folder = tmp_path / name
        folder.mkdir()
        problem = model(4, control)
        problem.settings.trigger_active = True
        problem.settings.trigger_max_batches = 8
        problem.settings.trigger_batch_interval = 1
        problem.settings.statepoint = {'batches': [2]}
        trigger = openmc.Trigger('rel_err', threshold)
        trigger.scores = ['flux']
        problem.tallies[0].triggers = [trigger]
        run(problem, folder)
        expected = [2, batch] if control is None else [batch - 1, batch]
        assert sorted(p.name for p in folder.glob('statepoint.*.h5')) == [
            f'statepoint.{b}.h5' for b in expected]
        assert not list(folder.glob('.*.partial.h5'))
        results.append(stats(folder, batch))
    for x, y in zip(*results):
        np.testing.assert_allclose(x, y, rtol=1e-12, atol=0)
