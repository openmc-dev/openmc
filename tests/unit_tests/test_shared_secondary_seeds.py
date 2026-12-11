"""Random number streams in shared secondary bank mode must not repeat across a
statepoint restart or a call to openmc.lib.reset()."""

import openmc
import openmc.lib
import pytest


@pytest.fixture
def void_model():
    # A void sphere needs no nuclear data: the flux tally (track length) only
    # depends on the sampled source directions.
    sphere = openmc.Sphere(r=10.0, boundary_type='vacuum')
    model = openmc.Model()
    model.geometry = openmc.Geometry([openmc.Cell(region=-sphere)])
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 2
    model.settings.particles = 100
    model.settings.seed = 1
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((5.0, 0.0, 0.0)))
    model.settings.shared_secondary_bank = True
    model.settings.statepoint = {'batches': [1, 2]}
    tally = openmc.Tally(name='flux')
    tally.scores = ['flux']
    model.tallies = [tally]
    return model


def flux_sum(path):
    with openmc.StatePoint(path) as sp:
        return sp.get_tally(name='flux').sum.item()


def test_restart_continues_random_numbers(void_model, run_in_tmpdir):
    full = void_model.run(output=False)
    batch_1 = flux_sum('statepoint.1.h5')
    batch_2 = flux_sum(full) - batch_1

    restarted = void_model.run(restart_file='statepoint.1.h5', output=False)
    batch_2_restarted = flux_sum(restarted) - batch_1

    # Batch 2 after a restart matches batch 2 of the uninterrupted run, and
    # does not replay batch 1
    assert batch_2_restarted == pytest.approx(batch_2, rel=1e-12)
    assert batch_2_restarted != pytest.approx(batch_1, rel=1e-12)


def test_reset_gives_new_random_numbers(void_model, run_in_tmpdir):
    void_model.settings.statepoint = {}
    void_model.export_to_model_xml()
    openmc.lib.init(output=False)
    try:
        tally = openmc.lib.tallies[void_model.tallies[0].id]
        openmc.lib.run(output=False)
        first = tally.mean.copy()
        openmc.lib.reset()
        openmc.lib.run(output=False)
        second = tally.mean.copy()
    finally:
        openmc.lib.finalize()

    # As without the shared secondary bank, a run after openmc.lib.reset()
    # (as depletion does before every step) uses new random numbers
    assert second.item() != pytest.approx(first.item(), rel=1e-12)
