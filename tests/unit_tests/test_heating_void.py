import numpy as np
import openmc


def test_neutron_heating_in_void(run_in_tmpdir):
    """Ensure neutron heating tallies in void return 0.0 instead of uninitialized memory."""
    openmc.reset_auto_ids()

    sphere = openmc.Sphere(r=20.0, boundary_type='vacuum')
    void_cell = openmc.Cell(region=-sphere)

    settings = openmc.Settings(run_mode='fixed source', batches=2, particles=100)
    settings.source = openmc.IndependentSource(
        energy=openmc.stats.Discrete([14.0e6], [1.0])
    )

    cell_filter = openmc.CellFilter([void_cell])
    tallies = openmc.Tallies()
    for estimator in ('tracklength', 'collision'):
        tally = openmc.Tally(name=estimator)
        tally.filters = [cell_filter]
        tally.scores = ['heating']
        tally.estimator = estimator
        tallies.append(tally)

    model = openmc.Model(
        openmc.Geometry([void_cell]), openmc.Materials(), settings, tallies
    )
    with openmc.StatePoint(model.run(output=False)) as sp:
        for name in ('tracklength', 'collision'):
            mean = sp.get_tally(name=name).mean.ravel()
            assert np.all(np.isfinite(mean))
            assert np.all(mean == 0.0)
