"""Test of the delayed group born filter in an infinite multigroup medium.

The medium has four energy groups and three delayed groups, with the same
delayed neutron fractions beta_d in every energy group. Prompt fission
neutrons are emitted in the first energy group and the delayed neutrons of
delayed group d in energy group d + 1, and scattering never changes the energy
group. A neutron therefore stays in the energy group in which it was born, so
every event in energy group g is caused by a neutron born from delayed group g
(with group 0 meaning born prompt). The tally by birth delayed group and
energy group must be diagonal, and its diagonal must equal the tally by energy
group alone, for any estimator. This holds for any random number sequence. It
fails if the delayed group of a neutron changed along its history, for example
if multigroup fission site creation set it to the delayed group of the last
fission site that the neutron creates: a neutron born prompt that has created
a delayed site would then score off the diagonal. The same holds with weight
windows that split neutrons, because a split neutron keeps the delayed group of
the neutron that it was split from.

The fraction of the neutrons born from each delayed group is also compared
with its expected value to within four standard deviations, using an analog
absorption tally: every neutron is absorbed exactly once with unit weight.

* In an eigenvalue calculation, the source neutrons are fission neutrons, and
  each fission neutron is born from delayed group d with probability beta_d,
  whatever the energy group of the neutron that caused the fission. The
  fractions of source neutrons born prompt and from delayed group d are thus
  1 - beta and beta_d, with beta = sum_d beta_d, and the total absorption is
  one per source neutron.
* In a fixed-source calculation with fission neutrons, an external source
  neutron in the first energy group (born prompt, group 0) produces on
  average F = k_0 / (1 - k) fission neutrons in all generations, where
  k_g = nu Sigma_f,g / Sigma_a,g is the number of fission neutrons produced
  by a neutron of energy group g and k = (1 - beta) k_0 + sum_d beta_d k_d is
  the mean over the birth spectrum (also the eigenvalue). Per source neutron,
  1 + (1 - beta) F neutrons are born prompt and beta_d F from delayed
  group d.

Finally, the bins of the filter add up to the tally without it, and a delayed
group filter combined with the delayed group born filter gives the delayed
production of each precursor group, beta_d times the production, for every
birth group.

The delayed group written to collision track and surface source files is the
birth delayed group of the neutron too, so in this model it equals the energy
group of every written site, for any random number sequence.

"""
import json

import h5py
import numpy as np
import openmc
import pytest

from tests.regression_tests import config

# Some estimates are exact in this problem, and the sample standard deviation
# of a constant can evaluate to the square root of a slightly negative number
pytestmark = pytest.mark.filterwarnings(
    'ignore:invalid value encountered in sqrt:RuntimeWarning')

# Four-group data with three delayed groups; group 0 is the highest energy
ENERGY_EDGES = [0.0, 1.0, 1.0e2, 1.0e4, 20.0e6]
SIGMA_T = np.array([1.0, 1.2, 1.5, 2.0])  # 1/cm
SIGMA_A = np.array([0.2, 0.3, 0.4, 0.5])  # 1/cm
NU_SIGMA_F = np.array([0.12, 0.15, 0.2, 0.25])  # 1/cm
BETA = np.array([0.04, 0.08, 0.12])
DECAY_RATE = np.array([0.1, 1.0, 10.0])  # 1/s
N_GROUPS = SIGMA_T.size
N_DELAYED = BETA.size

# Birth delayed groups 0 (prompt), 1, ..., N_DELAYED. A neutron born from
# delayed group j is in energy group j, which is bin N_GROUPS - 1 - j of an
# energy filter with increasing energies.
BORN_GROUPS = list(range(N_DELAYED + 1))
ENERGY_BIN = [N_GROUPS - 1 - j for j in BORN_GROUPS]

# Estimators and scores of the tallies by birth delayed group and energy group
ESTIMATORS = ['tracklength', 'collision', 'analog']
ENERGY_SCORES = ['flux', 'absorption', 'nu-fission', 'prompt-nu-fission',
                 'scatter']

# Expected fractions of the neutrons born prompt and from each delayed group
BIRTH_SPECTRUM = np.concatenate(([1.0 - BETA.sum()], BETA))
K_GROUP = NU_SIGMA_F / SIGMA_A
K_INF = BIRTH_SPECTRUM @ K_GROUP
FISSION_NEUTRONS = K_GROUP[0] / (1.0 - K_INF)


def make_model(library):
    groups = openmc.mgxs.EnergyGroups(ENERGY_EDGES)
    xsdata = openmc.XSdata('medium', groups, num_delayed_groups=N_DELAYED)
    xsdata.order = 0
    xsdata.set_total(SIGMA_T)
    xsdata.set_absorption(SIGMA_A)
    xsdata.set_scatter_matrix(np.diag(SIGMA_T - SIGMA_A)[:, :, np.newaxis])
    xsdata.set_prompt_nu_fission((1.0 - BETA.sum()) * NU_SIGMA_F)
    xsdata.set_delayed_nu_fission(np.outer(BETA, NU_SIGMA_F))
    xsdata.set_chi_prompt(np.eye(N_GROUPS)[0])
    xsdata.set_chi_delayed(np.eye(N_GROUPS)[1:N_DELAYED + 1])
    xsdata.set_decay_rate(DECAY_RATE)
    mgxs_library = openmc.MGXSLibrary(groups, num_delayed_groups=N_DELAYED)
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

    # Tallies by birth delayed group, each with a reference tally without the
    # delayed group born filter
    born = openmc.DelayedGroupBornFilter(BORN_GROUPS)
    energy = openmc.EnergyFilter(ENERGY_EDGES)
    delayed = openmc.DelayedGroupFilter(list(range(1, N_DELAYED + 1)))

    def tally_pair(name, filters, scores, estimator=None):
        pair = []
        for prefix, born_filters in (('born ', [born]), ('', [])):
            tally = openmc.Tally(name=prefix + name)
            tally.filters = born_filters + filters
            tally.scores = scores
            tally.estimator = estimator
            pair.append(tally)
        return pair

    tallies = tally_pair('analog', [], ['absorption', 'nu-fission'], 'analog')
    for estimator in ESTIMATORS:
        tallies += tally_pair(f'energy {estimator}', [energy], ENERGY_SCORES,
                              estimator)
    tallies += tally_pair('delayed', [delayed], ['delayed-nu-fission'])
    model.tallies = tallies
    return model


def run_model(model, path):
    kwargs = {'cwd': path, 'openmc_exec': config['exe'],
              'event_based': config['event']}
    if config['mpi']:
        kwargs['mpi_args'] = [config['mpiexec'], '-n', config['mpi_np']]
    return model.run(**kwargs)


def tally_values(statepoint, name, score, value='mean'):
    tally = statepoint.get_tally(name=name)
    return tally.get_values(scores=[score], value=value).ravel()


def check_diagonal(statepoint):
    """Check that every event in energy group j is caused by a neutron born
    from delayed group j, for every estimator and score."""
    for estimator in ESTIMATORS:
        name = f'energy {estimator}'
        assert statepoint.get_tally(name='born ' + name).estimator == estimator
        for score in ENERGY_SCORES:
            by_born = tally_values(statepoint, 'born ' + name, score).reshape(
                len(BORN_GROUPS), N_GROUPS)
            by_energy = tally_values(statepoint, name, score)
            assert np.all(by_energy > 0.0)
            expected = np.zeros_like(by_born)
            expected[BORN_GROUPS, ENERGY_BIN] = by_energy[ENERGY_BIN]
            off_diagonal = expected == 0.0
            assert np.all(by_born[off_diagonal] == 0.0), \
                f'{name} {score}: events off the diagonal\n{by_born}'
            np.testing.assert_allclose(by_born, expected, rtol=1.0e-12)
            np.testing.assert_allclose(by_born.sum(axis=0), by_energy,
                                       rtol=1.0e-12)


def check_born_tallies(statepoint, expected_absorption):
    """Check the tallies of a run against the semantics of the filter.

    expected_absorption is the expected analog absorption per source neutron
    in each bin of the delayed group born filter.

    """
    def values(name, score, value='mean'):
        return tally_values(statepoint, name, score, value)

    # The filter is read back with its bins
    tally = statepoint.get_tally(name='born analog')
    born = tally.find_filter(openmc.DelayedGroupBornFilter)
    assert list(born.bins) == BORN_GROUPS
    df = tally.get_pandas_dataframe()
    assert list(df['delayedgroupborn'].unique()) == BORN_GROUPS

    # Analog absorption counts the neutrons born from each delayed group. The
    # bins add up to the tally without the filter.
    mean = values('born analog', 'absorption')
    std_dev = values('born analog', 'absorption', 'std_dev')
    total = values('analog', 'absorption')
    assert mean.sum() == pytest.approx(total[0], rel=1.0e-12)
    assert np.all(np.abs(mean - expected_absorption) <= 4.0 * std_dev), \
        f'{mean} differs from {expected_absorption} (std. dev. {std_dev})'
    assert np.all(std_dev <= 0.03 * expected_absorption)
    nu_fission = values('born analog', 'nu-fission')
    assert nu_fission.sum() == pytest.approx(
        values('analog', 'nu-fission')[0], rel=1.0e-12)

    # Every event in energy group j is caused by a neutron born from delayed
    # group j, for every estimator
    check_diagonal(statepoint)

    # The delayed production of each precursor group is beta_d times the
    # production of the neutrons of every birth group (track-length estimates
    # of both scores from the same tracks)
    by_born = values('born delayed', 'delayed-nu-fission').reshape(
        len(BORN_GROUPS), N_DELAYED)
    np.testing.assert_allclose(by_born.sum(axis=0),
                               values('delayed', 'delayed-nu-fission'),
                               rtol=1.0e-12)
    production = values('born energy tracklength', 'nu-fission').reshape(
        len(BORN_GROUPS), N_GROUPS).sum(axis=1)
    np.testing.assert_allclose(by_born, np.outer(production, BETA),
                               rtol=1.0e-12)


def test_delayed_group_born_eigenvalue(tmp_path):
    model = make_model(tmp_path / 'mgxs.h5')
    model.settings.run_mode = 'eigenvalue'
    model.settings.batches = 50
    model.settings.inactive = 5
    model.settings.particles = 10000

    with openmc.StatePoint(run_model(model, tmp_path)) as sp:
        k_collision = sp.global_tallies[0]
        assert k_collision['name'] == b'k-collision'
        assert abs(k_collision['mean'] - K_INF) <= 4.0 * k_collision['std_dev']

        # One absorption per source neutron, born prompt or from delayed group
        # d with probability 1 - beta and beta_d
        total = sp.get_tally(name='analog').get_values(scores=['absorption'])
        assert total.ravel()[0] == pytest.approx(1.0, rel=1.0e-12)
        check_born_tallies(sp, BIRTH_SPECTRUM)


def test_delayed_group_born_fixed_source(tmp_path):
    model = make_model(tmp_path / 'mgxs.h5')
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 20
    model.settings.particles = 10000

    # External source neutrons are born prompt; the fission neutrons are
    # transported from their sites with their delayed groups
    expected = FISSION_NEUTRONS * BIRTH_SPECTRUM
    expected[0] += 1.0
    with openmc.StatePoint(run_model(model, tmp_path)) as sp:
        check_born_tallies(sp, expected)


@pytest.mark.parametrize('run_mode', ['eigenvalue', 'fixed source'],
                         ids=['eigenvalue', 'fixed-source'])
def test_delayed_group_born_weight_window_split(tmp_path, run_mode):
    """Neutrons split by weight windows keep the delayed group of the neutron
    that they are split from.

    Weight windows with an upper bound of 0.1 are defined on every fourth cell
    of a mesh over the box and are absent (-1) on the other cells. A source
    neutron that starts in a cell without a window keeps its own weight as
    reference and is split into 10 neutrons at its first collision in a cell
    with a window, after the fission sites of that collision have been
    created. Neutrons born prompt that have created a delayed site, and
    delayed neutrons that have created a site of another group, are split
    too, so the tallies stay diagonal only if the split neutrons keep the
    delayed group of the neutron that they come from.

    """
    model = make_model(tmp_path / 'mgxs.h5')
    model.settings.run_mode = run_mode
    model.settings.batches = 10
    if run_mode == 'eigenvalue':
        model.settings.inactive = 5
    model.settings.particles = 2000
    if run_mode == 'fixed source':
        # The default source point is a vertex of the mesh below, which is
        # binned into a cell with a window; start in a cell without one
        model.settings.source[0].space = openmc.stats.Point((0.5, 0.5, 0.5))

    mesh = openmc.RegularMesh()
    mesh.lower_left = (-5.0, -5.0, -5.0)
    mesh.upper_right = (5.0, 5.0, 5.0)
    mesh.dimension = (10, 10, 10)
    i, j, k = np.indices(mesh.dimension)
    has_window = (i + j + k) % 4 == 0
    model.settings.weight_windows = openmc.WeightWindows(
        mesh,
        lower_ww_bounds=np.where(has_window, 0.05, -1.0),
        upper_ww_bounds=np.where(has_window, 0.1, -1.0),
        energy_bounds=[0.0, 20.0e6],
        particle_type='neutron',
    )
    model.settings.weight_windows_on = True

    collisions = openmc.Tally(name='collisions')
    collisions.scores = ['events', 'total']
    collisions.estimator = 'collision'
    model.tallies.append(collisions)

    with openmc.StatePoint(run_model(model, tmp_path)) as sp:
        # Without splitting, every neutron would collide with unit weight, so
        # the number of collisions would equal their total weight
        n_events = tally_values(sp, 'collisions', 'events')[0]
        weight = tally_values(sp, 'collisions', 'total')[0]
        assert n_events > 2.0 * weight

        check_diagonal(sp)


@pytest.mark.parametrize('run_mode', ['eigenvalue', 'fixed source'],
                         ids=['eigenvalue', 'fixed-source'])
def test_delayed_group_born_written_sites(tmp_path, run_mode):
    """The delayed group of collision track and surface source sites is the
    birth delayed group of the neutron.

    A neutron stays in its birth energy group, so the delayed group of every
    site written to the collision track file and to the surface source file
    of the reflective faces of the box must equal the energy group of the
    site. It would differ, for example, if multigroup fission site creation
    set the delayed group of the neutron to that of the last site created.

    """
    model = make_model(tmp_path / 'mgxs.h5')
    model.settings.run_mode = run_mode
    # Sites are only banked in active batches, and each process writes its
    # banks when they are full or at the last batch. With one active batch,
    # the last, every process writes at the same batch, as the parallel write
    # requires, whatever the number of processes and sites per process.
    if run_mode == 'eigenvalue':
        model.settings.inactive = 2
        model.settings.batches = 3
        model.settings.particles = 10000
    else:
        # In event-based mode all source neutrons of the batch are tracked
        # together, and a fission neutron starts only after the neutron that
        # created it is absorbed. The source neutrons collide about five
        # times each, so with 10000 of them the collision track bank is full
        # of their collisions before any fission neutron collides; with 3000
        # it keeps room for sites of every birth group.
        model.settings.batches = 1
        model.settings.particles = 3000
    model.settings.source[0].space = openmc.stats.Box(
        (-5.0, -5.0, -5.0), (5.0, 5.0, 5.0))
    model.settings.collision_track = {'max_collisions': 20000}
    model.settings.surf_source_write = {
        'surface_ids': sorted(model.geometry.get_all_surfaces()),
        'max_particles': 20000,
    }
    model.tallies = []
    run_model(model, tmp_path)

    # Multigroup sites have the mean energy of their group
    edges = np.array(ENERGY_EDGES)
    group_energy = 0.5 * (edges[:-1] + edges[1:])[::-1]

    collisions = openmc.read_collision_track_file(
        tmp_path / 'collision_track.h5')
    crossings = openmc.read_source_file(
        tmp_path / 'surface_source.h5').to_dataframe()
    wrong = {}
    for name, energy, delayed_group in (
            ('collision track', collisions['E'], collisions['delayed_group']),
            ('surface source', crossings['E'].to_numpy(),
             crossings['delayed_group'].to_numpy())):
        assert energy.size > 2000, name
        assert np.all(np.isin(energy, group_energy)), name
        group = np.argmax(energy[:, np.newaxis] == group_energy, axis=1)
        assert set(group) == set(BORN_GROUPS), name
        n_wrong = np.count_nonzero(delayed_group != group)
        if n_wrong:
            wrong[name] = f'{n_wrong} of {energy.size}'
    assert not wrong, f'sites with a delayed group other than the birth ' \
        f'group: {wrong}'


# Scores of the weight window tests by estimator
WEIGHT_WINDOW_SCORES = {
    'tracklength': ['flux', 'absorption', 'nu-fission', 'prompt-nu-fission',
                    'scatter'],
    'collision': ['flux', 'absorption', 'nu-fission', 'prompt-nu-fission',
                  'scatter'],
    'analog': ['absorption', 'nu-fission', 'prompt-nu-fission', 'scatter'],
}


def weight_window_model(library, inherit, source_point=None):
    """The medium with weight windows that split neutrons.

    The windows, with bounds [0.05, 0.1], are on every fourth cell of a
    10 x 10 x 10 mesh over the box and absent (-1) on the others. The window
    of a neutron is scaled by its weight at birth over the window of the cell
    it was born in, or not scaled when that cell has no window. The point
    source of make_model, at the origin, lies on mesh cell boundaries and is
    found in a cell with a window, so the neutrons of a fixed-source run, and
    the fission neutrons they produce, stay within their scaled windows and
    are not split. With source_point in a cell without a window, they are. In
    an eigenvalue calculation the source neutrons of the later batches are
    born at fission sites throughout the box, and those born in cells without
    a window are split. In multigroup mode the weight window of a collision
    is applied after its fission sites are created, so a neutron is often
    split right after it created a site of another delayed group, and the
    split neutrons must keep the delayed group that it was born from. The
    tallies are by birth delayed group and energy group for every estimator
    and for the scores that it supports.

    """
    model = make_model(library)
    if source_point is not None:
        model.settings.source = openmc.IndependentSource(
            space=openmc.stats.Point(source_point),
            energy=openmc.stats.Discrete([1.0e6], [1.0]))
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-5.0, -5.0, -5.0)
    mesh.upper_right = (5.0, 5.0, 5.0)
    mesh.dimension = (10, 10, 10)
    i, j, k = np.indices(mesh.dimension)
    has_window = (i + j + k) % 4 == 0
    model.settings.weight_windows = openmc.WeightWindows(
        mesh,
        lower_ww_bounds=np.where(has_window, 0.05, -1.0),
        upper_ww_bounds=np.where(has_window, 0.1, -1.0),
        energy_bounds=[0.0, 20.0e6],
        particle_type='neutron',
    )
    model.settings.weight_windows_on = True
    model.settings.secondary_birth_inheritance = inherit

    born = openmc.DelayedGroupBornFilter(BORN_GROUPS)
    energy = openmc.EnergyFilter(ENERGY_EDGES)
    tallies = []
    for estimator, scores in WEIGHT_WINDOW_SCORES.items():
        for prefix, filters in (('born ', [born, energy]), ('', [energy])):
            tally = openmc.Tally(name=f'{prefix}energy {estimator}')
            tally.filters = filters
            tally.scores = scores
            tally.estimator = estimator
            tallies.append(tally)
    delayed = openmc.Tally(name='delayed analog')
    delayed_groups = list(range(1, N_DELAYED + 1))
    delayed.filters = [openmc.DelayedGroupFilter(delayed_groups)]
    delayed.scores = ['delayed-nu-fission']
    delayed.estimator = 'analog'
    # Collisions and their weight show whether neutrons are split, and the
    # analog absorption whether the weight of the split neutrons is kept
    collisions = openmc.Tally(name='collisions')
    collisions.scores = ['events', 'total']
    collisions.estimator = 'collision'
    absorption = openmc.Tally(name='absorption')
    absorption.scores = ['absorption']
    absorption.estimator = 'analog'
    model.tallies = tallies + [delayed, collisions, absorption]
    return model


def check_weight_window_tallies(sp_path, inherit, path,
                                expected_absorption=None):
    """Check that every event of a split neutron is binned by the delayed
    group of the neutron it was split from.

    Every tally by birth delayed group and energy group must be exactly zero
    off the diagonal, and equal to the energy tally on it. With
    expected_absorption, the expected analog absorption per source neutron,
    the run must split neutrons: there must be more than two collisions per
    unit of colliding weight, which would be one without splitting, and the
    absorption must agree with its expectation to within four standard
    deviations plus a relative 1e-10, which fails if split neutrons are lost.
    In an eigenvalue calculation every source neutron is absorbed with its
    whole weight, which splitting divides without loss, so the absorption is
    one to round-off with a standard deviation of zero. The quantities
    checked are written to metrics.json in path first.

    """
    metrics = {}
    with h5py.File(sp_path, 'r') as f:
        value = f.attrs.get('secondary_birth_inheritance')
    metrics['attribute'] = None if value is None else int(value)
    exact = True
    with openmc.StatePoint(sp_path) as sp:
        for estimator, scores in WEIGHT_WINDOW_SCORES.items():
            for score in scores:
                by_born = sp.get_tally(name=f'born energy {estimator}')
                by_born = by_born.get_values(
                    scores=[score], value='sum').reshape(
                        len(BORN_GROUPS), N_GROUPS)
                by_energy = sp.get_tally(name=f'energy {estimator}')
                by_energy = by_energy.get_values(
                    scores=[score], value='sum').ravel()
                diagonal = np.zeros_like(by_born, dtype=bool)
                diagonal[BORN_GROUPS, ENERGY_BIN] = True
                off = by_born[~diagonal]
                dev = np.abs(by_born[BORN_GROUPS, ENERGY_BIN] -
                             by_energy[ENERGY_BIN]).max()
                rel_dev = dev / np.abs(by_energy).max()
                key = f'{estimator}_{score}'
                metrics[f'{key}_offdiagonal_nonzero_bins'] = int(
                    np.count_nonzero(off))
                metrics[f'{key}_offdiagonal_share'] = float(
                    np.abs(off).sum() / np.abs(by_born).sum())
                metrics[f'{key}_diagonal_rel_dev'] = float(rel_dev)
                metrics[f'{key}_energy_min'] = float(by_energy.min())
                exact = (exact and not np.any(off != 0.0)
                         and rel_dev <= 1.0e-12 and np.all(by_energy > 0.0))
        delayed = sp.get_tally(name='delayed analog').get_values(
            value='sum').ravel()
        n_events = tally_values(sp, 'collisions', 'events')[0]
        weight = tally_values(sp, 'collisions', 'total')[0]
        absorption = tally_values(sp, 'absorption', 'absorption')[0]
        absorption_std_dev = tally_values(sp, 'absorption', 'absorption',
                                          'std_dev')[0]
    metrics['delayed_analog_sum'] = delayed.tolist()
    metrics['events_per_weight'] = float(n_events / weight)
    metrics['absorption_mean'] = float(absorption)
    metrics['absorption_std_dev'] = float(absorption_std_dev)
    metrics['absorption_expected'] = expected_absorption
    if expected_absorption is not None:
        tolerance = 4.0 * absorption_std_dev + 1.0e-10 * expected_absorption
        metrics['absorption_deviation'] = float(
            abs(absorption - expected_absorption))
        metrics['absorption_tolerance'] = float(tolerance)
    metrics['diagonal_exact'] = bool(exact)
    with open(path / 'metrics.json', 'w') as f:
        json.dump(metrics, f, indent=1)

    assert metrics['attribute'] == int(inherit), metrics
    assert exact, metrics
    # Every delayed group is counted in the analog delayed production
    assert np.all(delayed > 0.0), metrics
    if expected_absorption is not None:
        assert n_events > 2.0 * weight, metrics
        assert (metrics['absorption_deviation']
                <= metrics['absorption_tolerance']), metrics


@pytest.mark.parametrize('inherit', [False, True],
                         ids=['inherit_off', 'inherit_on'])
def test_delayed_group_born_weight_windows_eigenvalue(tmp_path, inherit):
    model = weight_window_model(tmp_path / 'mgxs.h5', inherit)
    model.settings.run_mode = 'eigenvalue'
    model.settings.batches = 10
    model.settings.inactive = 2
    model.settings.particles = 5000
    # Source neutrons born in cells without a window are split; one
    # absorption per source neutron
    check_weight_window_tallies(run_model(model, tmp_path), inherit, tmp_path,
                                expected_absorption=1.0)


@pytest.mark.parametrize('inherit', [False, True],
                         ids=['inherit_off', 'inherit_on'])
def test_delayed_group_born_weight_windows_fixed_source(tmp_path, inherit):
    # Fission neutrons are transported, from their sites with their delayed
    # groups, through the shared secondary bank
    model = weight_window_model(tmp_path / 'mgxs.h5', inherit)
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 10
    model.settings.particles = 5000
    check_weight_window_tallies(run_model(model, tmp_path), inherit, tmp_path)


@pytest.mark.parametrize('inherit', [False, True],
                         ids=['inherit_off', 'inherit_on'])
def test_delayed_group_born_weight_windows_fixed_source_split(tmp_path,
                                                              inherit):
    # The same with the source in a cell without a window, so that source,
    # split and fission neutrons are split
    model = weight_window_model(tmp_path / 'mgxs.h5', inherit,
                                source_point=(0.5, 0.5, 0.5))
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 10
    model.settings.particles = 5000
    # One absorption of the source neutron and of each fission neutron
    check_weight_window_tallies(run_model(model, tmp_path), inherit, tmp_path,
                                expected_absorption=1.0 + FISSION_NEUTRONS)
