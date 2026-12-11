"""Analytic test of the lifetime moment filter in an infinite medium.

A neutron born at time zero in an infinite, homogeneous, one-group medium with
speed v, total cross section Sigma_t, and absorption cross section Sigma_a
collides at the rate v Sigma_t and is still alive at time tau with probability
exp(-v Sigma_a tau). A collision estimator scores Sigma_x / Sigma_t at every
collision, so the expected score Sigma_x weighted by tau^n per source neutron
is

    M_n(x) = (Sigma_x / Sigma_t) int_0^inf tau^n v Sigma_t exp(-v Sigma_a tau)
             dtau = Sigma_x n! / (Sigma_a^(n+1) v^n),

which gives M_n(nu-fission) = nu Sigma_f n! / (Sigma_a^(n+1) v^n) and
M_n(absorption) = n! / (Sigma_a v)^n. Analog absorption and fission estimators
score at the absorption time, which is exponentially distributed with rate
v Sigma_a, and have the same expectations; because every history ends with one
absorption at unit weight, their zeroth moments are exact. In the fixed-source
calculation the source neutrons are emitted uniformly over 1 ms, much longer
than their mean lifetime 1 / (v Sigma_a) = 40 us; the moments of the time since
birth are unaffected, but moments of the absolute time would not match the
closed forms. In an eigenvalue calculation the same expressions hold per source
neutron because fission neutrons are banked rather than tracked, with
k = nu Sigma_f / Sigma_a and the prompt and delayed parts in the proportions
1 - beta and beta.

The tallies are checked against these closed forms to within four standard
deviations instead of being hashed and compared with a results_true.dat file.
Reference results of hash-based tests are only portable when they are generated
with a strict floating-point build (-DOPENMC_ENABLE_STRICT_FP=on), whereas the
closed forms check the filter weights quantitatively with any build. The
eigenvalue test also checks that analog fission tallies with an outgoing energy
filter, which are scored by a separate routine for each banked fission neutron
(with and without a delayed group filter), agree with the same tallies without
that filter to round-off.

The runtime tally test checks that a tally created through openmc.lib after
initialization, with the default track-length estimator, scores the same
events as the same tally read from tallies.xml. The tests after it run a
simulation through openmc.lib after changes of the order of a filter, of the
estimator, or of the type of a tally. A change refused while a simulation is
initialized leaves the results of that simulation unchanged, and a change made
after the simulation is finalized applies to the next one.

"""
from math import factorial
import re

import numpy as np
import openmc
import openmc.lib
import pytest

from tests.regression_tests import config

# Some estimates are exact in this problem, and the sample standard deviation
# of a constant can evaluate to the square root of a slightly negative number
pytestmark = pytest.mark.filterwarnings(
    'ignore:invalid value encountered in sqrt:RuntimeWarning')

# One-group data. The large delayed neutron fraction keeps the statistical
# uncertainty of the delayed tallies small.
INVERSE_VELOCITY = 1.0e-5  # s/cm
SIGMA_T = 1.0  # 1/cm
SIGMA_A = 0.25  # 1/cm
SIGMA_F = 0.12  # 1/cm
NU = 2.5
BETA = 0.25
DECAY_RATE = 0.1  # 1/s
ORDER = 2

NU_SIGMA_F = NU * SIGMA_F
K_INF = NU_SIGMA_F / SIGMA_A


def lifetime_moments(sigma):
    """Closed-form moments M_n, n = 0, ..., ORDER, of a reaction rate with
    macroscopic cross section sigma per source neutron."""
    v = 1.0 / INVERSE_VELOCITY
    return np.array([sigma * factorial(n) / (SIGMA_A**(n + 1) * v**n)
                     for n in range(ORDER + 1)])


def make_model(library):
    """Reflective box of a homogeneous one-group medium with one delayed
    group."""
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    xsdata = openmc.XSdata('medium', groups, num_delayed_groups=1)
    xsdata.order = 0
    xsdata.set_total([SIGMA_T])
    xsdata.set_absorption([SIGMA_A])
    xsdata.set_fission([SIGMA_F])
    xsdata.set_nu_fission([NU_SIGMA_F])
    xsdata.set_scatter_matrix([[[SIGMA_T - SIGMA_A]]])
    xsdata.set_chi([1.0])
    xsdata.set_beta([BETA])
    xsdata.set_decay_rate([DECAY_RATE])
    xsdata.set_inverse_velocity([INVERSE_VELOCITY])
    mgxs_library = openmc.MGXSLibrary(groups, num_delayed_groups=1)
    mgxs_library.add_xsdata(xsdata)
    mgxs_library.export_to_hdf5(library)

    medium = openmc.Material()
    medium.set_density('macro', 1.0)
    medium.add_macroscopic('medium')

    model = openmc.Model()
    model.materials = openmc.Materials([medium])
    model.materials.cross_sections = str(library)
    box = openmc.model.RectangularParallelepiped(
        -5.0, 5.0, -5.0, 5.0, -5.0, 5.0, boundary_type='reflective')
    model.geometry = openmc.Geometry([openmc.Cell(fill=medium, region=-box)])

    model.settings.energy_mode = 'multi-group'
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(),
        energy=openmc.stats.Discrete([1.0e6], [1.0]))
    return model


def run_model(model, path):
    kwargs = {'cwd': path, 'openmc_exec': config['exe'],
              'event_based': config['event']}
    if config['mpi']:
        kwargs['mpi_args'] = [config['mpiexec'], '-n', config['mpi_np']]
    return model.run(**kwargs)


def check_moments(tally, score, sigma, exact_zeroth=False, rel_err=0.02):
    """Check the moments of a score against the closed form.

    The moments must agree to within four standard deviations, and each
    standard deviation must be small enough for the check to be meaningful.
    With exact_zeroth, the zeroth moment has no statistical uncertainty and
    must agree to round-off.

    """
    mean = tally.get_values(scores=[score]).ravel()
    std_dev = tally.get_values(scores=[score], value='std_dev').ravel()
    expected = lifetime_moments(sigma)
    assert mean.size == ORDER + 1
    first = 0
    if exact_zeroth:
        assert mean[0] == pytest.approx(expected[0], rel=1.0e-12)
        first = 1
    mean, std_dev, expected = mean[first:], std_dev[first:], expected[first:]
    assert np.all(np.abs(mean - expected) <= 4.0 * std_dev), \
        f'{score}: {mean} differs from {expected} (std. dev. {std_dev})'
    assert np.all(std_dev <= rel_err * expected)


def test_lifetime_moment_fixed_source(tmp_path):
    model = make_model(tmp_path / 'one_group.h5')
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 50
    model.settings.particles = 10000
    model.settings.create_fission_neutrons = False
    model.settings.source[0].time = openmc.stats.Uniform(0.0, 1.0e-3)

    # Default estimator, which the filter turns into a collision estimator
    collision = openmc.Tally()
    collision.filters = [openmc.LifetimeMomentFilter(ORDER)]
    collision.scores = ['nu-fission', 'absorption', 'fission', 'flux']

    analog = openmc.Tally()
    analog.filters = [openmc.LifetimeMomentFilter(ORDER)]
    analog.scores = ['absorption', 'fission']
    analog.estimator = 'analog'
    model.tallies = [collision, analog]

    with openmc.StatePoint(run_model(model, tmp_path)) as sp:
        t_collision = sp.tallies[collision.id]
        t_analog = sp.tallies[analog.id]

    # The filter and the selected estimators are read back from the statepoint
    assert t_collision.estimator == 'collision'
    assert t_analog.estimator == 'analog'
    lifetime_filter = t_collision.find_filter(openmc.LifetimeMomentFilter)
    assert lifetime_filter.order == ORDER
    assert lifetime_filter.bins == [f'tau^{n}' for n in range(ORDER + 1)]
    df = t_collision.get_pandas_dataframe()
    assert list(df['lifetimemoment'].unique()) == lifetime_filter.bins

    check_moments(t_collision, 'nu-fission', NU_SIGMA_F)
    check_moments(t_collision, 'absorption', SIGMA_A)
    check_moments(t_collision, 'fission', SIGMA_F)
    check_moments(t_collision, 'flux', 1.0)
    check_moments(t_analog, 'absorption', SIGMA_A, exact_zeroth=True)
    check_moments(t_analog, 'fission', SIGMA_F, exact_zeroth=True)


def test_lifetime_moment_eigenvalue(tmp_path):
    model = make_model(tmp_path / 'one_group.h5')
    model.settings.run_mode = 'eigenvalue'
    model.settings.batches = 60
    model.settings.inactive = 10
    model.settings.particles = 10000

    group_filter = openmc.DelayedGroupFilter([1])
    energyout_filter = openmc.EnergyoutFilter([0.0, 20.0e6])

    def lifetime_tally(filters, scores, estimator=None):
        tally = openmc.Tally()
        tally.filters = filters + [openmc.LifetimeMomentFilter(ORDER)]
        tally.scores = scores
        tally.estimator = estimator
        return tally

    fission_scores = ['nu-fission', 'prompt-nu-fission']
    collision = lifetime_tally([], fission_scores + ['absorption'])
    collision_dg = lifetime_tally([group_filter], ['delayed-nu-fission'])
    analog = lifetime_tally([], fission_scores, 'analog')
    analog_dg = lifetime_tally([group_filter], ['delayed-nu-fission'],
                               'analog')
    # The outgoing energy filter requires an analog estimator
    eout = lifetime_tally([energyout_filter], fission_scores)
    eout_dg = lifetime_tally([energyout_filter, group_filter],
                             ['delayed-nu-fission'])
    tallies = [collision, collision_dg, analog, analog_dg, eout, eout_dg]
    model.tallies = tallies

    with openmc.StatePoint(run_model(model, tmp_path)) as sp:
        k_collision = sp.global_tallies[0]
        results = {t.id: sp.tallies[t.id] for t in tallies}

    # The absorption estimate of k is exact here, so check the collision one
    assert k_collision['name'] == b'k-collision'
    assert abs(k_collision['mean'] - K_INF) <= 4.0 * k_collision['std_dev']

    assert results[collision.id].estimator == 'collision'
    assert results[collision_dg.id].estimator == 'collision'
    for t in (analog, analog_dg, eout, eout_dg):
        assert results[t.id].estimator == 'analog'

    for t in (collision, analog, eout):
        check_moments(results[t.id], 'nu-fission', NU_SIGMA_F)
        check_moments(results[t.id], 'prompt-nu-fission',
                      (1.0 - BETA) * NU_SIGMA_F)
    for t in (collision_dg, analog_dg, eout_dg):
        check_moments(results[t.id], 'delayed-nu-fission', BETA * NU_SIGMA_F)
    check_moments(results[collision.id], 'absorption', SIGMA_A)

    # Scoring each banked fission neutron separately gives the same analog
    # estimate as scoring the banked weight at once
    np.testing.assert_allclose(results[eout.id].mean, results[analog.id].mean,
                               rtol=1.0e-10)
    np.testing.assert_allclose(results[eout_dg.id].mean,
                               results[analog_dg.id].mean, rtol=1.0e-10)


def runtime_tally_model():
    """Reflective box of a one-group medium without fission, with a lifetime
    moment tally of absorption in tallies.xml"""
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    xsdata = openmc.XSdata('medium', groups)
    xsdata.order = 0
    xsdata.set_total([1.0])
    xsdata.set_absorption([0.25])
    xsdata.set_scatter_matrix([[[0.75]]])
    xsdata.set_inverse_velocity([1.0e-5])
    library = openmc.MGXSLibrary(groups)
    library.add_xsdata(xsdata)
    library.export_to_hdf5('one_group.h5')

    medium = openmc.Material()
    medium.set_density('macro', 1.0)
    medium.add_macroscopic('medium')

    model = openmc.Model()
    model.materials = openmc.Materials([medium])
    model.materials.cross_sections = 'one_group.h5'
    box = openmc.model.RectangularParallelepiped(
        -1.0, 1.0, -1.0, 1.0, -1.0, 1.0, boundary_type='reflective')
    model.geometry = openmc.Geometry([openmc.Cell(fill=medium, region=-box)])
    model.settings.energy_mode = 'multi-group'
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 2
    model.settings.particles = 100
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(),
        energy=openmc.stats.Discrete([1.0e6], [1.0]))

    tally = openmc.Tally(tally_id=7)
    tally.filters = [openmc.LifetimeMomentFilter(2, filter_id=11)]
    tally.scores = ['absorption']
    model.tallies = [tally]
    return model


def test_lifetime_moment_runtime_tally(run_in_tmpdir):
    model = runtime_tally_model()
    model.init_lib(output=False)
    try:
        runtime = openmc.lib.Tally()
        runtime.filters = [openmc.lib.LifetimeMomentFilter(2)]
        runtime.scores = ['absorption']
        openmc.lib.run(output=False)

        # The run-time tally scores the same events as the tally read from
        # tallies.xml, which also uses a collision estimator. Scores from
        # several OpenMP threads are summed in a run-dependent order, so the
        # two means agree to rounding (observed ~1e-16 relative), not bitwise
        xml_tally = openmc.lib.tallies[7]
        assert xml_tally.estimator == 'collision'
        assert runtime.num_realizations == xml_tally.num_realizations > 0
        np.testing.assert_allclose(runtime.mean, xml_tally.mean,
                                   rtol=1e-12, atol=0.0)
        assert np.all(runtime.mean > 0.0)
    finally:
        model.finalize_lib()


ORDER_REFUSED = ('The order of a lifetime moment filter cannot be changed '
                 'while a simulation is initialized.')
TYPE_REFUSED = ('A tally with a lifetime moment filter and a track-length '
                'estimator cannot be changed to a volume tally while a '
                'simulation is initialized.')


def exactly(message):
    return '^' + re.escape(message) + '$'


def lifetime_tallies_model():
    """The model of runtime_tally_model with lifetime moment tallies of the
    flux with an energy filter, one of them analog, and a tally without a
    lifetime moment filter"""
    model = runtime_tally_model()
    energy = openmc.EnergyFilter([0.0, 1.0, 1.0e3, 20.0e6], filter_id=12)
    pointwise = openmc.Tally(tally_id=8)
    pointwise.filters = [energy, openmc.LifetimeMomentFilter(0, filter_id=13)]
    pointwise.scores = ['flux']
    analog = openmc.Tally(tally_id=9)
    analog.filters = [openmc.LifetimeMomentFilter(1, filter_id=14), energy]
    analog.scores = ['flux']
    analog.estimator = 'analog'
    other = openmc.Tally(tally_id=10)
    other.filters = [energy]
    other.scores = ['flux']
    model.tallies.extend([pointwise, analog, other])
    return model


def init_lib(model):
    # One thread, so that two runs from the same random number state score
    # the same events in the same order
    model.init_lib(output=False, threads=1, event_based=config['event'])


def run_simulation(change=None):
    """Run a simulation from the initial random number state, calling change
    after it is initialized, and return copies of the tally results"""
    openmc.lib.hard_reset()
    openmc.lib.simulation_init()
    try:
        if change is not None:
            change()
        for _ in openmc.lib.iter_batches():
            pass
    finally:
        openmc.lib.simulation_finalize()
    return {t.id: t.results.copy() for t in openmc.lib.tallies.values()}


def test_lifetime_moment_refused_order_run(run_in_tmpdir):
    # The simulation runs to its end after a refused change of order, with the
    # results of the same simulation without it
    model = lifetime_tallies_model()
    init_lib(model)
    try:
        def change_order():
            with pytest.raises(openmc.exceptions.AllocationError,
                               match=exactly(ORDER_REFUSED)):
                openmc.lib.filters[13].order = 2

        reference = run_simulation()
        results = run_simulation(change_order)
        assert openmc.lib.filters[13].order == 0
        assert reference[8].shape == (3, 1, 3)
        assert reference[8][:, 0, 1].sum() > 0.0
        assert set(results) == set(reference) == {7, 8, 9, 10}
        for i in reference:
            assert np.array_equal(results[i], reference[i])
    finally:
        model.finalize_lib()


def test_lifetime_moment_order_after_finalize(run_in_tmpdir):
    # An order changed after the simulation is finalized applies to the next
    # simulation, whose moments of the orders of the previous one are the same
    model = lifetime_tallies_model()
    init_lib(model)
    try:
        reference = run_simulation()
        assert reference[7].shape == (3, 1, 3)
        openmc.lib.filters[11].order = 3
        assert openmc.lib.filters[11].n_bins == 4
        results = run_simulation()
        tally = openmc.lib.tallies[7]
        assert tally.num_realizations == 2
        assert results[7].shape == (4, 1, 3)
        assert np.all(np.isfinite(results[7]))
        assert np.all(results[7][:, 0, 1] > 0.0)
        assert np.array_equal(results[7][:3], reference[7])
    finally:
        model.finalize_lib()


def test_lifetime_moment_estimator_after_finalize(run_in_tmpdir):
    # Estimators changed after the simulation is finalized are checked at the
    # next initialization: a track-length estimator is replaced by a collision
    # estimator, and a collision estimator is kept
    model = lifetime_tallies_model()
    init_lib(model)
    try:
        pointwise, analog = openmc.lib.tallies[8], openmc.lib.tallies[9]
        run_simulation()
        pointwise.estimator = 'tracklength'
        analog.estimator = 'collision'

        def check_estimators():
            assert pointwise.estimator == 'collision'
            assert analog.estimator == 'collision'

        results = run_simulation(check_estimators)
        for tally in (pointwise, analog):
            assert tally.num_realizations == 2
            assert np.all(np.isfinite(results[tally.id]))
            assert results[tally.id][:, 0, 1].sum() > 0.0

        # Both collision tallies score the flux in the same energy bins, the
        # zeroth moment of the analog tally first
        assert results[9].shape == (6, 1, 3)
        assert np.array_equal(results[9][:3], results[8])
    finally:
        model.finalize_lib()


def test_lifetime_moment_refused_type_run(run_in_tmpdir):
    # A volume tally with a lifetime moment filter changed to a mesh surface
    # tally with a track-length estimator cannot become a volume tally again
    # while the simulation is initialized; once its estimator is a collision
    # estimator again it can, and the simulation gives the results of the same
    # simulation without these changes
    model = lifetime_tallies_model()
    init_lib(model)
    try:
        pointwise = openmc.lib.tallies[8]

        def change_type():
            assert pointwise.estimator == 'collision'
            pointwise.type = 'mesh-surface'
            pointwise.estimator = 'tracklength'
            with pytest.raises(openmc.exceptions.AllocationError,
                               match=exactly(TYPE_REFUSED)):
                pointwise.type = 'volume'
            assert pointwise.type == 'mesh-surface'
            assert pointwise.estimator == 'tracklength'
            pointwise.estimator = 'collision'
            pointwise.type = 'volume'

        reference = run_simulation()
        results = run_simulation(change_type)
        assert (pointwise.type, pointwise.estimator) == ('volume', 'collision')
        assert reference[8][:, 0, 1].sum() > 0.0
        assert set(results) == set(reference)
        for i in reference:
            assert np.array_equal(results[i], reference[i])
    finally:
        model.finalize_lib()


def test_lifetime_moment_surface_estimator_run(run_in_tmpdir):
    # Surface and mesh surface current tallies with a lifetime moment filter
    # may change their estimator while the simulation is initialized, and the
    # simulation runs to its end
    model = runtime_tally_model()
    surfaces = list(model.geometry.get_all_surfaces().values())
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-1.0, -1.0, -1.0)
    mesh.upper_right = (1.0, 1.0, 1.0)
    mesh.dimension = (2, 1, 1)
    surface = openmc.Tally(tally_id=15)
    surface.filters = [openmc.SurfaceFilter(surfaces),
                       openmc.LifetimeMomentFilter(1, filter_id=16)]
    surface.scores = ['current']
    mesh_surface = openmc.Tally(tally_id=17)
    mesh_surface.filters = [openmc.MeshSurfaceFilter(mesh),
                            openmc.LifetimeMomentFilter(1, filter_id=18)]
    mesh_surface.scores = ['current']
    model.tallies.extend([surface, mesh_surface])

    init_lib(model)
    try:
        def change_estimators():
            for tally_id in (15, 17):
                tally = openmc.lib.tallies[tally_id]
                for estimator in ('collision', 'tracklength', 'analog'):
                    tally.estimator = estimator
                    assert tally.estimator == estimator

        results = run_simulation(change_estimators)
        assert openmc.lib.tallies[17].num_realizations == 2
        assert np.all(np.isfinite(results[17]))
        assert results[17][:, 0, 1].sum() > 0.0
    finally:
        model.finalize_lib()
