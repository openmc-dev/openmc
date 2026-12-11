"""Random number streams in shared secondary bank mode must not repeat across a
statepoint restart or a call to openmc.lib.reset()."""

from contextlib import contextmanager
import shutil

import h5py
import numpy as np
import openmc
import openmc.lib
import pytest


@pytest.fixture
def model():
    # Void spheres need no nuclear data: the flux tally (track length) only
    # depends on the sampled source directions and on the splitting. The
    # weight windows split particles that cross a surface at x < 0, so
    # the number of tracks differs from batch to batch.
    surfaces = [openmc.Sphere(r=7.0), openmc.Sphere(r=8.5),
                openmc.Sphere(r=10.0, boundary_type='vacuum')]
    cells = [openmc.Cell(region=-surfaces[0]),
             openmc.Cell(region=+surfaces[0] & -surfaces[1]),
             openmc.Cell(region=+surfaces[1] & -surfaces[2])]
    model = openmc.Model()
    model.geometry = openmc.Geometry(cells)
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 3
    model.settings.particles = 100
    model.settings.seed = 1
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((5.0, 0.0, 0.0)))
    model.settings.statepoint = {'batches': [1, 2, 3]}

    mesh = openmc.RegularMesh()
    mesh.lower_left = (-10.0, -10.0, -10.0)
    mesh.upper_right = (10.0, 10.0, 10.0)
    mesh.dimension = (4, 4, 4)
    lower_bounds = np.full(mesh.dimension, 0.3)
    lower_bounds[:2] = 0.05
    model.settings.weight_windows = [openmc.WeightWindows(
        mesh, lower_bounds, upper_bound_ratio=2.0, max_split=3)]
    model.settings.weight_windows_on = True
    model.settings.weight_window_checkpoints = {
        'surface': True, 'collision': True}
    model.settings.shared_secondary_bank = True

    tally = openmc.Tally(name='flux')
    tally.scores = ['flux']
    model.tallies = [tally]
    return model


def flux_sum(path):
    with openmc.StatePoint(path) as sp:
        return sp.get_tally(name='flux').sum.item()


def tracks_completed(path):
    with h5py.File(path, 'r') as f:
        return f['tracks_completed'][()].item()


@contextmanager
def lib_session(model, **init_kwargs):
    """Run the model in memory and give access to the sum of its tally."""
    model.init_lib(output=False, **init_kwargs)
    try:
        tally = openmc.lib.tallies[model.tallies[0].id]
        yield lambda: tally.results[0, 0, 1].item()
    finally:
        model.finalize_lib()


def differs(a, b):
    return a != pytest.approx(b, rel=1e-6)


def test_restart_continues_random_numbers(model, run_in_tmpdir):
    full = flux_sum(model.run(output=False))
    batch_1 = flux_sum('statepoint.1.h5')
    batch_2 = flux_sum('statepoint.2.h5') - batch_1
    tracks = [tracks_completed(f'statepoint.{i}.h5') for i in (1, 2, 3)]

    # The model has secondary tracks, and not the same number in each batch
    particles = model.settings.particles
    assert tracks[0] > particles
    assert tracks[1] - tracks[0] != tracks[0]

    # Restart from batch 1, then from batch 2 of the restarted run
    shutil.copy('statepoint.1.h5', 'restart_1.h5')
    restarted = flux_sum(model.run(restart_file='restart_1.h5', output=False))
    batch_2_restarted = flux_sum('statepoint.2.h5') - batch_1
    tracks_restarted = [tracks_completed(f'statepoint.{i}.h5') for i in (2, 3)]
    shutil.copy('statepoint.2.h5', 'restart_2.h5')
    chained = flux_sum(model.run(restart_file='restart_2.h5', output=False))

    # The restarted batches match the ones of the uninterrupted run, and
    # batch 2 does not replay batch 1
    assert batch_2_restarted == pytest.approx(batch_2, rel=1e-10)
    assert differs(batch_2_restarted, batch_1)
    assert restarted == pytest.approx(full, rel=1e-10)
    assert chained == pytest.approx(full, rel=1e-10)
    assert tracks_restarted == tracks[1:]
    assert tracks_completed('statepoint.3.h5') == tracks[2]


def test_restart_without_track_count_warns(model, run_in_tmpdir, capsys):
    model.run(output=False)
    shutil.copy('statepoint.1.h5', 'restart.h5')

    def restart_output():
        capsys.readouterr()
        model.run(restart_file='restart.h5')
        return ' '.join(capsys.readouterr().out.split())

    message = 'does not store the number of tracks completed'
    assert message not in restart_output()

    # A statepoint written before the track count was stored can still be
    # restarted from, but not without saying that random numbers repeat
    with h5py.File('restart.h5', 'a') as f:
        del f['tracks_completed']
    assert message in restart_output()


def test_no_track_count_without_shared_bank(model, run_in_tmpdir):
    model.settings.shared_secondary_bank = False
    model.settings.weight_windows_on = False
    full = flux_sum(model.run(output=False))
    with h5py.File('statepoint.1.h5', 'r') as f:
        assert 'tracks_completed' not in f

    shutil.copy('statepoint.1.h5', 'restart.h5')
    restarted = flux_sum(model.run(restart_file='restart.h5', output=False))
    assert restarted == pytest.approx(full, rel=1e-10)


def test_reset_gives_new_random_numbers(model, run_in_tmpdir):
    with lib_session(model) as tally_sum:
        openmc.lib.run(output=False)
        first = tally_sum()

        # A statepoint written after the run holds the same track count as
        # the one written by its last batch
        openmc.lib.statepoint_write('after_run.h5', write_source=False)
        assert (tracks_completed('after_run.h5') ==
                tracks_completed('statepoint.3.h5'))

        # As without the shared secondary bank, a run after openmc.lib.reset()
        # (as depletion does before every step) uses new random numbers
        openmc.lib.reset()
        openmc.lib.run(output=False)
        second = tally_sum()
        assert differs(second, first)

        # whereas a hard reset starts over
        openmc.lib.hard_reset()
        openmc.lib.run(output=False)
        assert tally_sum() == pytest.approx(first, rel=1e-10)

        # Resetting the tallies between two batches doesn't make the second
        # batch replay the first
        openmc.lib.hard_reset()
        openmc.lib.simulation_init()
        openmc.lib.next_batch()
        batch_1 = tally_sum()
        openmc.lib.reset()
        openmc.lib.next_batch()
        batch_2 = tally_sum()
        openmc.lib.next_batch()
        batch_3 = tally_sum() - batch_2
        openmc.lib.simulation_finalize()
        assert differs(batch_2, batch_1)
        assert batch_1 + batch_2 + batch_3 == pytest.approx(first, rel=1e-10)


def test_repeated_restart_gives_new_random_numbers(model, run_in_tmpdir):
    model.run(output=False)
    shutil.copy('statepoint.1.h5', 'restart.h5')

    # Restarting twice in one session doesn't run the same batches twice
    with lib_session(model, restart_file='restart.h5') as tally_sum:
        openmc.lib.run(output=False)
        first = tally_sum()
        openmc.lib.reset()
        openmc.lib.run(output=False)
        assert differs(tally_sum(), first)
