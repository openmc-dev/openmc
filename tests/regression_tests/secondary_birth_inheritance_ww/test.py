"""Exact checks of the birth of split, (n,xn) and fission neutrons.

Every check holds for any random number sequence, so the tests run with
--event and --mpi as well. With weight windows in a fixed-source run, the
split neutrons go through the shared secondary bank, which is redistributed
across MPI ranks, so the fields of the banked sites also cross ranks.

The model is three nested cubes (cells c0, c1, c2) with a point source at
t = 0 in c0. Weight windows with bounds [0.05, 0.1] are set in every fourth
cell of a 10 x 10 x 10 mesh. Weight windows are scaled by the window that
a particle meets first, so a neutron born in a cell with a window is not
split while its weight is unchanged. The source point is therefore in a
cell *without* a window: a source neutron, and every fission neutron of its
chain in a fixed-source run (which inherits the scaling), is split into ten
at its first collision in a cell with a window that it survives. The source
point lies inside one bin b0 of a 4 x 4 x 4 birth mesh that does not hold
the origin, where a birth position that is lost reads as (0, 0, 0).

"""
from pathlib import Path

import h5py
import numpy as np
import openmc
import pytest

from tests.regression_tests import config


# Half-widths of the cubes of cells c0, c1 and c2 [cm]
HALF_WIDTHS = (4.0, 8.0, 12.0)
SOURCE = (-3.1, 1.9, 1.3)
WW_DIMENSION = (10, 10, 10)
BORN_DIMENSION = (4, 4, 4)

# Time bins [s] of the clock checks
MG_TIME_EDGES = (0.0, 2.0e-7, 4.0e-7, 8.0e-7, 1.6e-6, 3.2e-6, 6.4e-6, 1.0e-4)
CE_TIME_EDGES = (0.0, 3.0e-9, 1.0e-8, 3.0e-8, 1.0e-7, 3.0e-7, 1.0e-6, 1.0e-3)

# Multigroup data: group index 0 is the highest energy group. Prompt fission
# neutrons are born in group 0 and the delayed neutrons of delayed group d in
# group d, and no neutron changes group, so the group of a neutron identifies
# the delayed group it was born from.
GROUP_EDGES = (0.0, 1.0, 1.0e3, 1.0e5, 2.0e7)
N_GROUPS = len(GROUP_EDGES) - 1
N_DELAYED = 3
BETA = (0.1, 0.1, 0.1)

# Relative tolerance of "equals" against the absolute maximum of the reference
RTOL = 1.0e-12

# Smallest share outside the bins of the source that shows that neutrons are
# born elsewhere
MIN_SHARE = 1.0e-3


# =============================================================================
# Model
# =============================================================================

def _mesh(dimension):
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-HALF_WIDTHS[-1],) * 3
    mesh.upper_right = (HALF_WIDTHS[-1],) * 3
    mesh.dimension = dimension
    return mesh


def mesh_index(dimension, point):
    """Return the (i, j, k) index of the mesh cell that contains a point"""
    width = 2.0 * HALF_WIDTHS[-1] / np.array(dimension)
    return tuple(int(i) for i in
                 np.floor((np.array(point) + HALF_WIDTHS[-1]) / width))


def mesh_bin(dimension, point):
    """Return the filter bin of the mesh cell that contains a point (x varying
    fastest)"""
    i, j, k = mesh_index(dimension, point)
    return i + dimension[0] * (j + dimension[1] * k)


def has_window(index):
    return sum(index) % 4 == 0


def _weight_windows():
    mesh = _mesh(WW_DIMENSION)
    on = has_window(np.indices(WW_DIMENSION))
    lower = np.where(on, 0.05, -1.0)[..., np.newaxis]
    upper = np.where(on, 0.1, -1.0)[..., np.newaxis]
    return openmc.WeightWindows(mesh, lower, upper,
                                energy_bounds=[0.0, 2.0e7],
                                particle_type='neutron')


def _geometry(fills):
    boxes = [openmc.model.RectangularParallelepiped(-h, h, -h, h, -h, h)
             for h in HALF_WIDTHS[:-1]]
    h = HALF_WIDTHS[-1]
    boxes.append(openmc.model.RectangularParallelepiped(
        -h, h, -h, h, -h, h, boundary_type='vacuum'))
    cells = [openmc.Cell(fill=fills[0], region=-boxes[0])]
    for i in (1, 2):
        cells.append(openmc.Cell(fill=fills[i],
                                 region=+boxes[i - 1] & -boxes[i]))
    return openmc.Geometry(cells), cells


def write_mg_library(path):
    groups = openmc.mgxs.EnergyGroups(GROUP_EDGES)
    library = openmc.MGXSLibrary(groups, num_delayed_groups=N_DELAYED)
    ones = np.ones(N_GROUPS)
    inverse_velocity = 1.0e-7 * 2.0**np.arange(N_GROUPS)

    scatterer = openmc.XSdata('scatterer', groups,
                              num_delayed_groups=N_DELAYED)
    scatterer.order = 0
    scatterer.set_total(ones)
    scatterer.set_absorption(0.1 * ones)
    scatterer.set_scatter_matrix(np.diag(0.9 * ones)[..., np.newaxis])
    scatterer.set_inverse_velocity(inverse_velocity)
    library.add_xsdata(scatterer)

    # k_inf = 0.32 / 0.4 = 0.8 in every group, so fixed-source runs with
    # fission neutrons are subcritical
    beta = np.array(BETA)
    nu_fission = 0.32 * ones
    fuel = openmc.XSdata('fuel', groups, num_delayed_groups=N_DELAYED)
    fuel.order = 0
    fuel.set_total(ones)
    fuel.set_absorption(0.4 * ones)
    fuel.set_scatter_matrix(np.diag(0.6 * ones)[..., np.newaxis])
    fuel.set_fission(0.128 * ones)
    fuel.set_prompt_nu_fission((1.0 - beta.sum()) * nu_fission)
    fuel.set_delayed_nu_fission(np.outer(beta, nu_fission))
    fuel.set_chi_prompt(np.eye(N_GROUPS)[0])
    fuel.set_chi_delayed(np.eye(N_GROUPS)[1:])
    fuel.set_decay_rate([0.5, 2.0, 8.0])
    fuel.set_inverse_velocity(inverse_velocity)
    library.add_xsdata(fuel)

    library.export_to_hdf5(path)


def _settings(run_mode, energy, particles, batches, opt_in):
    settings = openmc.Settings()
    settings.run_mode = run_mode
    settings.particles = particles
    settings.batches = batches
    if run_mode == 'eigenvalue':
        settings.inactive = 1
    else:
        settings.shared_secondary_bank = True
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(SOURCE),
        energy=openmc.stats.Discrete([energy], [1.0]))
    settings.weight_windows = [_weight_windows()]
    if opt_in is not None:
        settings.secondary_birth_inheritance = opt_in
    return settings


def mg_model(directory, fills, run_mode='fixed source',
             fission_neutrons=False, opt_in=None, particles=2000, batches=2):
    """Multigroup model; fills names the data set of cells c0, c1, c2"""
    library = Path(directory) / 'mgxs.h5'
    write_mg_library(library)
    materials = {}
    for name in sorted(set(fills)):
        material = openmc.Material(name=name)
        material.set_density('macro', 1.0)
        material.add_macroscopic(name)
        materials[name] = material
    model = openmc.Model()
    model.materials = openmc.Materials(materials.values())
    model.materials.cross_sections = str(library)
    model.geometry, cells = _geometry([materials[f] for f in fills])
    model.settings = _settings(run_mode, 1.0e6, particles, batches, opt_in)
    model.settings.energy_mode = 'multi-group'
    if run_mode == 'fixed source':
        model.settings.create_fission_neutrons = fission_neutrons
    return model, cells


def ce_model(opt_in=None, photons=False, particles=500, batches=2):
    """Continuous-energy Be-9 model with a 14 MeV source. With photons, cell
    c2 is iron, whose inelastic scattering emits photons."""
    beryllium = openmc.Material(name='Be9')
    beryllium.add_nuclide('Be9', 1.0)
    beryllium.set_density('g/cm3', 1.85)
    fills = [beryllium, beryllium, beryllium]
    if photons:
        iron = openmc.Material(name='Fe56')
        iron.add_nuclide('Fe56', 1.0)
        iron.set_density('g/cm3', 7.87)
        fills[2] = iron
    model = openmc.Model()
    model.materials = openmc.Materials(dict.fromkeys(fills))
    model.geometry, cells = _geometry(fills)
    model.settings = _settings('fixed source', 14.0e6, particles, batches,
                               opt_in)
    model.settings.cutoff = {'energy_neutron': 1.0e3}
    model.settings.photon_transport = photons
    return model, cells


# =============================================================================
# Tallies
# =============================================================================

ESTIMATORS = ('tracklength', 'collision', 'analog')


def _tally(name, filters, scores, estimator):
    tally = openmc.Tally(name=name)
    tally.filters = filters
    tally.scores = scores
    tally.estimator = estimator
    return tally


def clock_tallies(edges, analog_scores):
    """Moments of the time since birth by time bin"""
    tallies = []
    for estimator, scores in (('collision', ['flux', 'total', 'absorption']),
                              ('analog', analog_scores)):
        filters = [openmc.TimeFilter(edges), openmc.LifetimeMomentFilter(2)]
        tallies.append(_tally(f'clock {estimator}', filters, scores,
                              estimator))
    return tallies


def birth_tallies(cells, scores=('flux', 'total')):
    """Tallies by birth mesh bin and birth cell, and without filter"""
    tallies = []
    for estimator in ESTIMATORS:
        tallies.append(_tally(f'all {estimator}', [], list(scores),
                              estimator))
        tallies.append(_tally(
            f'mesh born {estimator}',
            [openmc.MeshBornFilter(_mesh(BORN_DIMENSION))], list(scores),
            estimator))
        tallies.append(_tally(
            f'cell born {estimator}', [openmc.CellBornFilter(cells)],
            list(scores), estimator))
    return tallies


DGB_SCORES = ['flux', 'absorption', 'nu-fission', 'prompt-nu-fission',
              'scatter']


def delayed_group_born_tallies():
    """Tallies by birth delayed group and energy group, and by energy group;
    analog fission production by delayed group and by outgoing group"""
    tallies = []
    for estimator in ESTIMATORS:
        groups = openmc.EnergyFilter(GROUP_EDGES)
        born = openmc.DelayedGroupBornFilter(list(range(N_DELAYED + 1)))
        tallies.append(_tally(f'dgb energy {estimator}', [born, groups],
                              DGB_SCORES, estimator))
        tallies.append(_tally(f'energy {estimator}',
                              [openmc.EnergyFilter(GROUP_EDGES)], DGB_SCORES,
                              estimator))
    tallies.append(_tally(
        'production', [], ['nu-fission', 'prompt-nu-fission'], 'analog'))
    tallies.append(_tally(
        'delayed production',
        [openmc.DelayedGroupFilter(list(range(1, N_DELAYED + 1)))],
        ['delayed-nu-fission'], 'analog'))
    tallies.append(_tally(
        'production by group', [openmc.EnergyoutFilter(GROUP_EDGES)],
        ['nu-fission'], 'analog'))
    return tallies


# =============================================================================
# Runs and results
# =============================================================================

def run(model, directory):
    kwargs = {'cwd': directory, 'openmc_exec': config['exe'],
              'event_based': config['event']}
    if config['mpi']:
        kwargs['mpi_args'] = [config['mpiexec'], '-n', config['mpi_np']]
    return model.run(**kwargs)


def tally_sum(statepoint, name):
    """Sum over realizations, as (filter bins, scores)"""
    tally = statepoint.get_tally(name=name)
    return tally.sum.reshape(tally.num_filter_bins, len(tally.scores))


def statepoint_attribute(path):
    with h5py.File(path, 'r') as f:
        if 'secondary_birth_inheritance' not in f.attrs:
            return None
        return int(f.attrs['secondary_birth_inheritance'])


def relative_difference(x, reference):
    return np.abs(x - reference).max() / np.abs(reference).max()


def clock_metrics(statepoint, edges):
    """Worst violations of t_lo^n M0 <= Mn <= t_hi^n M0, n = 1, 2, relative
    to the bound, over the time bins and scores of the clock tallies"""
    lower = np.array(edges[:-1])[:, np.newaxis]
    upper = np.array(edges[1:])[:, np.newaxis]
    worst_lower = worst_upper = -np.inf
    occupied = None
    for estimator in ('collision', 'analog'):
        sums = tally_sum(statepoint, f'clock {estimator}')
        moments = sums.reshape(len(edges) - 1, 3, -1)
        m0 = moments[:, 0]
        for n in (1, 2):
            low = lower**n * m0
            high = upper**n * m0
            mask = low > 0.0
            if mask.any():
                worst_lower = max(worst_lower, np.max(
                    (low - moments[:, n])[mask] / low[mask]))
            worst_upper = max(worst_upper, np.max(
                (moments[:, n] - high)[m0 > 0.0] / high[m0 > 0.0]))
        if estimator == 'collision':
            occupied = int(np.count_nonzero(m0[:, 0] > 0.0))
    return {'worst_lower': float(worst_lower),
            'worst_upper': float(worst_upper),
            'occupied_bins': occupied}


def birth_metrics(statepoint, index_b0=None, index_c0=0):
    """For each estimator and birth filter: the largest absolute sum outside
    the source bin, the relative difference of the source bin from the
    unfiltered tally, and the flux share outside the source bin"""
    if index_b0 is None:
        index_b0 = mesh_bin(BORN_DIMENSION, SOURCE)
    metrics = {}
    for estimator in ESTIMATORS:
        reference = tally_sum(statepoint, f'all {estimator}')[0]
        for kind, index in (('mesh born', index_b0),
                            ('cell born', index_c0)):
            sums = tally_sum(statepoint, f'{kind} {estimator}')
            outside = np.delete(sums, index, axis=0)
            metrics[f'{kind} {estimator}'] = {
                'outside_max': float(np.abs(outside).max()),
                'inside_difference': float(
                    relative_difference(sums[index], reference)),
                'flux_share_outside': float(
                    outside[:, 0].sum() / sums[:, 0].sum())}
    return metrics


def delayed_group_born_metrics(statepoint):
    """Off-diagonal sums of the delayed group born x energy tallies, their
    share of analog absorption, the difference of the diagonal from the
    energy tally, and the identities of the analog fission production"""
    born = np.arange(N_DELAYED + 1)
    # Born type b is in group b, whose energy filter bin is N_GROUPS - 1 - b
    diagonal = np.zeros((N_DELAYED + 1, N_GROUPS), dtype=bool)
    diagonal[born, N_GROUPS - 1 - born] = True
    metrics = {}
    for estimator in ESTIMATORS:
        sums = tally_sum(statepoint, f'dgb energy {estimator}').reshape(
            N_DELAYED + 1, N_GROUPS, -1)
        energy = tally_sum(statepoint, f'energy {estimator}')
        off = sums[~diagonal]
        metrics[estimator] = {
            'off_max': float(np.abs(off).max()),
            'off_absorption_share': float(
                off[:, 1].sum() / sums[..., 1].sum()),
            'diagonal_difference': float(relative_difference(
                sums[born, N_GROUPS - 1 - born], energy[N_GROUPS - 1 - born]))}

    production = tally_sum(statepoint, 'production')[0]
    delayed = tally_sum(statepoint, 'delayed production')[:, 0]
    by_group = tally_sum(statepoint, 'production by group')[:, 0]
    # Outgoing group of delayed group d is d, energy filter bin N_GROUPS-1-d
    metrics['production'] = {
        'prompt_difference': float(relative_difference(
            production[1:], by_group[N_GROUPS - 1:])),
        'delayed_difference': float(relative_difference(
            delayed, by_group[N_GROUPS - 2::-1])),
        'delayed_min': float(delayed.min()),
        'total_difference': float(relative_difference(
            production[:1], by_group.sum(keepdims=True)))}
    return metrics


# =============================================================================
# Assertions
# =============================================================================

def assert_clock(metrics):
    assert metrics['occupied_bins'] >= 3
    assert metrics['worst_lower'] <= RTOL, metrics
    assert metrics['worst_upper'] <= RTOL, metrics


def assert_born_in_source_bins(metrics):
    for key, values in metrics.items():
        assert values['outside_max'] == 0.0, (key, values)
        assert values['inside_difference'] <= RTOL, (key, values)


def assert_born_elsewhere(metrics, kinds=('mesh born', 'cell born')):
    for kind in kinds:
        share = metrics[f'{kind} tracklength']['flux_share_outside']
        assert share >= MIN_SHARE, (kind, share)


def assert_delayed_group_born(metrics):
    for estimator in ESTIMATORS:
        values = metrics[estimator]
        assert values['off_max'] == 0.0, (estimator, values)
        assert values['diagonal_difference'] <= RTOL, (estimator, values)
    values = metrics['production']
    assert values['delayed_min'] > 0.0, values
    for key in ('prompt_difference', 'delayed_difference',
                'total_difference'):
        assert values[key] <= RTOL, values


def assert_attribute(path, opt_in):
    assert statepoint_attribute(path) == (1 if opt_in else 0)


# =============================================================================
# Tests
# =============================================================================

def test_design():
    """The source point lies inside its cell, its weight-window mesh cell and
    its birth mesh bin, the weight-window cell has no window, and the birth
    bin does not hold the origin"""
    assert all(abs(x) < HALF_WIDTHS[0] - 0.5 for x in SOURCE)
    for dimension in (WW_DIMENSION, BORN_DIMENSION):
        width = 2.0 * HALF_WIDTHS[-1] / np.array(dimension)
        offset = (np.array(SOURCE) + HALF_WIDTHS[-1]) / width
        assert np.all(np.abs(offset - np.round(offset)) * width >= 0.2)
    assert not has_window(mesh_index(WW_DIMENSION, SOURCE))
    assert mesh_bin(BORN_DIMENSION, SOURCE) != \
        mesh_bin(BORN_DIMENSION, (0.0, 0.0, 0.0))


@pytest.fixture(scope='module')
def statepoints(tmp_path_factory):
    """Run each model once per value of the setting"""
    cache = {}

    def get(case, opt_in):
        key = (case, opt_in)
        if key not in cache:
            directory = tmp_path_factory.mktemp(
                f'{case.replace(" ", "_")}_{opt_in}')
            cache[key] = CASES[case](directory, opt_in)
        return cache[key]
    return get


def run_mg_scatter(directory, opt_in):
    """Neutrons split, no fission"""
    model, cells = mg_model(directory, ('scatterer',) * 3, opt_in=opt_in)
    model.tallies = clock_tallies(MG_TIME_EDGES, ['total', 'absorption'])
    model.tallies += birth_tallies(cells)
    return run(model, directory)


def run_mg_fission(directory, opt_in):
    """Fixed source with fission neutrons in c1"""
    model, cells = mg_model(directory, ('scatterer', 'fuel', 'scatterer'),
                            fission_neutrons=True, opt_in=opt_in)
    model.tallies = clock_tallies(MG_TIME_EDGES, ['total', 'absorption'])
    model.tallies += birth_tallies(cells)
    model.tallies += delayed_group_born_tallies()
    return run(model, directory)


def run_mg_eigenvalue(directory, opt_in):
    model, cells = mg_model(directory, ('scatterer', 'fuel', 'scatterer'),
                            run_mode='eigenvalue', opt_in=opt_in,
                            particles=3000, batches=3)
    model.tallies = delayed_group_born_tallies()
    return run(model, directory)


def run_ce(directory, opt_in):
    model, cells = ce_model(opt_in=opt_in)
    model.tallies = clock_tallies(CE_TIME_EDGES,
                                  ['total', 'absorption', '(n,2n)'])
    model.tallies += birth_tallies(cells)
    model.tallies.append(_tally('n2n', [], ['(n,2n)'], 'analog'))
    return run(model, directory)


def run_ce_photons(directory, opt_in):
    model, cells = ce_model(opt_in=opt_in, photons=True, particles=200)
    particles = openmc.ParticleFilter(['neutron', 'photon'])
    model.tallies = [
        _tally('particle', [particles], ['flux'], 'tracklength'),
        _tally('particle mesh born',
               [particles, openmc.MeshBornFilter(_mesh(BORN_DIMENSION))],
               ['flux'], 'tracklength')]
    return run(model, directory)


CASES = {
    'mg scatter': run_mg_scatter,
    'mg fission': run_mg_fission,
    'mg eigenvalue': run_mg_eigenvalue,
    'ce': run_ce,
    'ce photons': run_ce_photons,
}


@pytest.mark.parametrize('opt_in', [True, False])
def test_mg_split_clock(statepoints, opt_in):
    """Split neutrons continue the clock, with the setting on and off"""
    path = statepoints('mg scatter', opt_in)
    assert_attribute(path, opt_in)
    with openmc.StatePoint(path) as sp:
        assert_clock(clock_metrics(sp, MG_TIME_EDGES))


def test_mg_split_birth_inherited(statepoints):
    """With the setting, every event is in the birth mesh bin and birth cell
    of the source"""
    path = statepoints('mg scatter', True)
    with openmc.StatePoint(path) as sp:
        assert_born_in_source_bins(birth_metrics(sp))


def test_mg_split_birth_restarts(statepoints):
    """Without the setting, split neutrons are born where they are split"""
    path = statepoints('mg scatter', False)
    assert_attribute(path, False)
    with openmc.StatePoint(path) as sp:
        assert_born_elsewhere(birth_metrics(sp))


def test_mg_fission_neutrons_reset_clock(statepoints):
    """Fission neutrons of a fixed-source run start their own clock, so they
    break the bounds of the clock check"""
    with openmc.StatePoint(statepoints('mg fission', True)) as sp:
        metrics = clock_metrics(sp, MG_TIME_EDGES)
    assert metrics['worst_lower'] >= 1.0e-2, metrics


@pytest.mark.parametrize('opt_in', [True, False])
def test_mg_fission_neutrons_birth(statepoints, opt_in):
    """Fission neutrons never inherit the birth of the neutron that made
    them, so births are found outside the source bin and cell with the
    setting on. Cell c2 holds no fuel and no source: only split neutrons can
    be born there, so its bin is exactly zero with the setting and not zero
    without it (the fixed-source run splits neutrons)."""
    path = statepoints('mg fission', opt_in)
    assert_attribute(path, opt_in)
    with openmc.StatePoint(path) as sp:
        metrics = birth_metrics(sp)
        assert_born_elsewhere(metrics)
        for estimator in ESTIMATORS:
            c2 = tally_sum(sp, f'cell born {estimator}')[2]
            total = tally_sum(sp, f'all {estimator}')[0]
            if opt_in:
                assert np.all(c2 == 0.0), (estimator, c2)
            else:
                assert c2[0] / total[0] >= MIN_SHARE, (estimator, c2)


@pytest.mark.parametrize('case', ['mg fission', 'mg eigenvalue'])
@pytest.mark.parametrize('opt_in', [True, False])
def test_mg_delayed_group_born(statepoints, case, opt_in):
    """The birth delayed group x energy group tallies are diagonal, also for
    neutrons split after a collision that made fission sites; analog fission
    production counts every delayed group"""
    path = statepoints(case, opt_in)
    assert_attribute(path, opt_in)
    with openmc.StatePoint(path) as sp:
        assert_delayed_group_born(delayed_group_born_metrics(sp))


@pytest.mark.parametrize('opt_in', [True, False])
def test_ce_n2n_clock(statepoints, opt_in):
    """Be-9 (n,2n) neutrons and split neutrons continue the clock"""
    path = statepoints('ce', opt_in)
    assert_attribute(path, opt_in)
    with openmc.StatePoint(path) as sp:
        assert tally_sum(sp, 'n2n')[0, 0] > 0.0
        assert_clock(clock_metrics(sp, CE_TIME_EDGES))


def test_ce_n2n_birth_inherited(statepoints):
    """With the setting, (n,2n) and split neutrons are born in the birth mesh
    bin and birth cell of the source"""
    with openmc.StatePoint(statepoints('ce', True)) as sp:
        assert_born_in_source_bins(birth_metrics(sp))


def test_ce_n2n_birth_restarts(statepoints):
    """Without the setting, (n,2n) and split neutrons are born where they are
    made"""
    with openmc.StatePoint(statepoints('ce', False)) as sp:
        assert_born_elsewhere(birth_metrics(sp))


def test_ce_photons_never_inherit(statepoints):
    """Photons are born where they are made, while every neutron inherits the
    birth of the source neutron"""
    path = statepoints('ce photons', True)
    assert_attribute(path, True)
    index_b0 = mesh_bin(BORN_DIMENSION, SOURCE)
    n_bins = int(np.prod(BORN_DIMENSION))
    with openmc.StatePoint(path) as sp:
        reference = tally_sum(sp, 'particle')[:, 0]
        sums = tally_sum(sp, 'particle mesh born')[:, 0].reshape(2, n_bins)
    neutron, photon = sums
    assert reference[1] > 0.0
    assert np.all(np.delete(neutron, index_b0) == 0.0)
    assert relative_difference(neutron[index_b0], reference[0]) <= RTOL
    share = np.delete(photon, index_b0).sum() / photon.sum()
    assert share >= MIN_SHARE, share
