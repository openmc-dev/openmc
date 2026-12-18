"""Batch-boundary walltime limit for fixed-source simulations."""

import numpy as np
import pytest

import openmc
from tests.regression_tests import config


def model(batches, walltime=None, threshold=None):
    openmc.reset_auto_ids()
    material = openmc.Material()
    material.add_nuclide('H1', 1.0)
    material.set_density('g/cm3', 0.01)
    boundary = openmc.Sphere(r=10.0, boundary_type='vacuum')
    cell = openmc.Cell(fill=material, region=-boundary)
    settings = openmc.Settings(run_mode='fixed source', batches=batches,
                               particles=1000, seed=12345,
                               max_walltime=walltime)
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((0., 0., 0.)),
        energy=openmc.stats.Discrete([1e6], [1.]))
    settings.statepoint = {'batches': [batches]}
    tally = openmc.Tally(name='flux')
    tally.filters = [openmc.CellFilter(cell)]
    tally.scores = ['flux']
    if threshold is not None:
        settings.trigger_active = True
        settings.trigger_max_batches = 8
        settings.trigger_batch_interval = 1
        settings.statepoint = {'batches': [2]}
        trigger = openmc.Trigger('rel_err', threshold)
        trigger.scores = ['flux']
        tally.triggers = [trigger]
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


@pytest.mark.parametrize('walltime, threshold, expected', [
    (None, None, [6]),
    (0., None, [6]),
    (1e-9, None, [1]),
    (1e9, None, [6]),
    (1e-9, 1., [1]),
    (1e9, 1., [2, 4]),
    (1e9, 1e-12, [2, 8]),
], ids=['omitted', 'disabled', 'walltime', 'max-batches',
        'walltime-before-trigger', 'trigger-first', 'trigger-max-batches'])
def test_max_walltime(tmp_path, walltime, threshold, expected):
    reference = tmp_path / 'reference'
    reference.mkdir()
    run(model(expected[-1]), reference)
    reference_stats = stats(reference, expected[-1])
    folder = tmp_path / 'limited'
    folder.mkdir()
    run(model(4 if threshold is not None else 6, walltime, threshold), folder)
    assert sorted(p.name for p in folder.glob('statepoint.*.h5')) == [
        f'statepoint.{b}.h5' for b in expected]
    for x, y in zip(reference_stats, stats(folder, expected[-1])):
        np.testing.assert_allclose(x, y, rtol=1e-12, atol=0)


def test_no_reduce_rejected(tmp_path):
    problem = model(6, 1e-9)
    problem.settings.no_reduce = True
    with pytest.raises(RuntimeError, match='max_walltime currently supports'):
        run(problem, tmp_path)


@pytest.mark.skipif(config['mpi'], reason='Single-rank C API test')
def test_repeated_simulations(tmp_path, monkeypatch):
    import openmc.lib

    for i, (limit, expected_batch, expected_status) in enumerate([
        (1e-9, 1, 3),
        (None, 6, 1),
        (1e-9, 1, 3),
        (0., 6, 1),
    ]):
        folder = tmp_path / str(i)
        folder.mkdir()
        model(6, limit).export_to_xml(directory=folder)
        monkeypatch.chdir(folder)

        with openmc.lib.run_in_memory(args=['-e'] if config['event'] else None):
            openmc.lib.simulation_init()
            for _ in range(6):
                status = openmc.lib.next_batch()
                if status != 0:
                    break
                assert not openmc.lib.is_statepoint_batch()
            assert openmc.lib.is_statepoint_batch()

            assert status == expected_status
            assert openmc.lib.current_batch() == expected_batch
            openmc.lib.simulation_finalize()

        assert sorted(p.name for p in folder.glob('statepoint.*.h5')) == [
            f'statepoint.{expected_batch}.h5']
        stats(folder, expected_batch)


@pytest.mark.skipif(config['mpi'], reason='Single-rank C API test')
def test_simultaneous_max_batches_walltime(tmp_path, monkeypatch):
    import openmc.lib

    reference = tmp_path / 'reference'
    reference.mkdir()
    run(model(1), reference)
    reference_stats = stats(reference, 1)

    folder = tmp_path / 'limited'
    folder.mkdir()
    model(1, 1e-9).export_to_xml(directory=folder)
    monkeypatch.chdir(folder)

    with openmc.lib.run_in_memory(args=['-e'] if config['event'] else None):
        openmc.lib.simulation_init()
        assert openmc.lib.next_batch() == 1
        assert openmc.lib.current_batch() == 1
        openmc.lib.simulation_finalize()

    assert sorted(p.name for p in folder.glob('statepoint.*.h5')) == [
        'statepoint.1.h5']

    for x, y in zip(reference_stats, stats(folder, 1)):
        np.testing.assert_allclose(x, y, rtol=1e-12, atol=0)
