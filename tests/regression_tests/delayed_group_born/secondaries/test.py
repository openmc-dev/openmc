"""Tests of the delayed group born filter for neutrons produced by splitting
and by (n,xn) reactions.

A neutron produced by weight-window splitting or by an (n,xn) reaction keeps
the birth delayed group of the neutron that it comes from, and photons count
as born prompt. Both tests check this exactly, bin by bin, in models where a
tally by another filter tells the birth delayed group of every event.

* Multigroup: two materials in alternating slabs, eight energy groups and
  three delayed groups. Birth group c (0 = prompt) owns the energy groups c
  and c + 4: prompt fission neutrons are emitted in groups 0 and 4, delayed
  neutrons of delayed group d in groups d and d + 4, and scattering moves a
  neutron only between the two groups of its pair. A tally by birth delayed
  group and energy group is thus zero outside the pairs, and inside them it
  equals the tally by energy group alone. Weight windows are defined only in
  the non-fissile slabs, so that every neutron is born outside a window and
  is split when it enters one. On the way it has often created fission sites
  of other delayed groups.
* Continuous energy: beryllium with some hydrogen on both sides of a plane
  with a vacuum boundary condition, which no particle crosses, and a source
  file whose 14.1 MeV neutrons have delayed group 3 on the left and 8 on the
  right. Every neutron event on the left must be in bin 3, every one on the
  right in bin 8, and every photon event in bin 0, including those of the
  (n,2n) and split neutrons and of the capture photons that they produce.

"""
import numpy as np
import openmc
import pytest

from tests.regression_tests import config

# The sample standard deviation of a constant can evaluate to the square root
# of a slightly negative number
pytestmark = pytest.mark.filterwarnings(
    'ignore:invalid value encountered in sqrt:RuntimeWarning')

SCORES = ['flux', 'absorption', 'nu-fission', 'prompt-nu-fission', 'scatter']
ESTIMATORS = ['tracklength', 'collision', 'analog']

# Eight energy groups (group 0 has the highest energy) and three delayed
# groups. Group g belongs to birth delayed group g % 4.
ENERGY_EDGES = [0.0, 0.1, 1.0, 10.0, 100.0, 1.0e3, 1.0e4, 1.0e5, 20.0e6]
N_GROUPS = len(ENERGY_EDGES) - 1
BETA = np.array([0.05, 0.10, 0.15])
DECAY_RATE = np.array([0.05, 0.5, 5.0])  # 1/s
N_DELAYED = BETA.size
N_BORN = N_DELAYED + 1
OWNER = np.arange(N_GROUPS) % N_BORN

# Bins of the delayed group born filter, in an order of their own
BORN_BINS = [2, 0, 3, 1]

# Bin of an energy filter with increasing energies -> birth delayed group
OWNER_OF_ENERGY_BIN = OWNER[::-1]
IN_PAIR = np.array(BORN_BINS)[:, np.newaxis] == OWNER_OF_ENERGY_BIN

FUEL_TOTAL = np.array([0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85])
FUEL_ABSORPTION = np.array([0.15, 0.16, 0.18, 0.20, 0.22, 0.24, 0.26, 0.28])
FUEL_NU_FISSION = 0.9 * FUEL_ABSORPTION
REFLECTOR_TOTAL = np.array([0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15])
REFLECTOR_ABSORPTION = np.array(
    [0.020, 0.025, 0.030, 0.035, 0.040, 0.045, 0.050, 0.055])
CHI_PROMPT = np.array([0.6, 0.0, 0.0, 0.0, 0.4, 0.0, 0.0, 0.0])
CHI_DELAYED = np.zeros((N_DELAYED, N_GROUPS))
for _d, _share in enumerate([0.7, 0.5, 0.3]):
    CHI_DELAYED[_d, _d + 1] = _share
    CHI_DELAYED[_d, _d + 1 + N_BORN] = 1.0 - _share

# Slabs along x: fuel, reflector, fuel, reflector, fuel, reflector
SLAB_EDGES = [-12.0, -8.0, -4.0, 0.0, 4.0, 8.0, 12.0]
HALF_WIDTH = 4.0

# A neutron that has not been split has unit weight
SPLIT_WEIGHT = 0.5
MIN_SPLIT_SHARE = 0.05


def pair_scatter(sigma_s, transfer):
    """Scattering matrix that keeps a neutron in its pair of groups"""
    matrix = np.zeros((N_GROUPS, N_GROUPS))
    for g in range(N_GROUPS):
        matrix[g, g] = (1.0 - transfer) * sigma_s[g]
        matrix[g, (g + N_BORN) % N_GROUPS] = transfer * sigma_s[g]
    return matrix[:, :, np.newaxis]


def make_mg_model(library):
    groups = openmc.mgxs.EnergyGroups(ENERGY_EDGES)
    fuel_xs = openmc.XSdata('fuel', groups, num_delayed_groups=N_DELAYED)
    fuel_xs.order = 0
    fuel_xs.set_total(FUEL_TOTAL)
    fuel_xs.set_absorption(FUEL_ABSORPTION)
    fuel_xs.set_scatter_matrix(
        pair_scatter(FUEL_TOTAL - FUEL_ABSORPTION, 0.25))
    fuel_xs.set_prompt_nu_fission((1.0 - BETA.sum()) * FUEL_NU_FISSION)
    fuel_xs.set_delayed_nu_fission(np.outer(BETA, FUEL_NU_FISSION))
    fuel_xs.set_chi_prompt(CHI_PROMPT)
    fuel_xs.set_chi_delayed(CHI_DELAYED)
    fuel_xs.set_decay_rate(DECAY_RATE)
    reflector_xs = openmc.XSdata('reflector', groups,
                                 num_delayed_groups=N_DELAYED)
    reflector_xs.order = 0
    reflector_xs.set_total(REFLECTOR_TOTAL)
    reflector_xs.set_absorption(REFLECTOR_ABSORPTION)
    reflector_xs.set_scatter_matrix(
        pair_scatter(REFLECTOR_TOTAL - REFLECTOR_ABSORPTION, 0.4))
    mgxs_library = openmc.MGXSLibrary(groups, num_delayed_groups=N_DELAYED)
    mgxs_library.add_xsdatas([fuel_xs, reflector_xs])
    mgxs_library.export_to_hdf5(library)

    fuel = openmc.Material(name='fuel')
    fuel.set_density('macro', 1.0)
    fuel.add_macroscopic('fuel')
    reflector = openmc.Material(name='reflector')
    reflector.set_density('macro', 1.0)
    reflector.add_macroscopic('reflector')

    model = openmc.Model()
    model.materials = openmc.Materials([fuel, reflector])
    model.materials.cross_sections = str(library)
    x_planes = [openmc.XPlane(x) for x in SLAB_EDGES]
    x_planes[0].boundary_type = 'vacuum'
    x_planes[-1].boundary_type = 'vacuum'
    sides = (
        +openmc.YPlane(-HALF_WIDTH, boundary_type='reflective') &
        -openmc.YPlane(HALF_WIDTH, boundary_type='reflective') &
        +openmc.ZPlane(-HALF_WIDTH, boundary_type='reflective') &
        -openmc.ZPlane(HALF_WIDTH, boundary_type='reflective'))
    cells = [openmc.Cell(fill=fuel if i % 2 == 0 else reflector,
                         region=+x_planes[i] & -x_planes[i + 1] & sides)
             for i in range(len(SLAB_EDGES) - 1)]
    model.geometry = openmc.Geometry(cells)

    settings = model.settings
    settings.energy_mode = 'multi-group'
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Box((-3.5, -3.5, -3.5), (-0.5, 3.5, 3.5)),
        energy=openmc.stats.Discrete([1.0e6], [1.0]))

    # Weight windows in the reflector slabs only, with bounds that depend on
    # the energy group. Every neutron is born in a fuel slab, without a
    # window, so the windows apply to it unscaled.
    mesh = openmc.RectilinearMesh()
    mesh.x_grid = SLAB_EDGES
    mesh.y_grid = [-HALF_WIDTH, HALF_WIDTH]
    mesh.z_grid = [-HALF_WIDTH, HALF_WIDTH]
    lower = np.full((len(SLAB_EDGES) - 1, 1, 1, N_GROUPS), -1.0)
    upper = np.full_like(lower, -1.0)
    lower[1::2] = 0.04 + 0.01 * np.arange(N_GROUPS)
    upper[1::2] = 2.0 * lower[1::2]
    settings.weight_windows = openmc.WeightWindows(
        mesh, lower, upper, energy_bounds=ENERGY_EDGES)
    settings.weight_windows_on = True
    settings.weight_window_checkpoints = {'collision': True, 'surface': True}

    born = openmc.DelayedGroupBornFilter(BORN_BINS)
    energy = openmc.EnergyFilter(ENERGY_EDGES)
    tallies = []
    for estimator in ESTIMATORS:
        for name, filters in ((f'born {estimator}', [born, energy]),
                              (estimator, [energy])):
            tally = openmc.Tally(name=name)
            tally.filters = filters
            tally.scores = SCORES
            tally.estimator = estimator
            tallies.append(tally)

    # Flux of the neutrons that come from a split, by birth delayed group
    tally = openmc.Tally(name='born weight')
    tally.filters = [born, openmc.WeightFilter([0.0, SPLIT_WEIGHT, 2.0])]
    tally.scores = ['flux']
    tally.estimator = 'tracklength'
    tallies.append(tally)

    # Analog production of delayed neutrons, which counts the delayed
    # fission sites of each precursor group
    tally = openmc.Tally(name='born delayed')
    tally.filters = [born, openmc.DelayedGroupFilter([1, 2, 3])]
    tally.scores = ['delayed-nu-fission']
    tally.estimator = 'analog'
    tallies.append(tally)
    tally = openmc.Tally(name='born production')
    tally.filters = [born]
    tally.scores = ['nu-fission']
    tally.estimator = 'analog'
    tallies.append(tally)
    model.tallies = tallies
    return model


def run_model(model, path):
    kwargs = {'cwd': path, 'openmc_exec': config['exe'],
              'event_based': config['event']}
    if config['mpi']:
        kwargs['mpi_args'] = [config['mpiexec'], '-n', config['mpi_np']]
    return model.run(**kwargs)


def get_values(statepoint, name, score, value='mean'):
    tally = statepoint.get_tally(name=name)
    return tally.get_values(scores=[score], value=value).ravel()


def check_split(statepoint, n_rows, name):
    """Check that split neutrons score in every row of a weight tally"""
    flux = get_values(statepoint, name, 'flux').reshape(n_rows, -1, 2)
    flux = flux.reshape(n_rows * flux.shape[1], 2)
    split_share = flux[:, 0] / flux.sum(axis=1)
    assert np.all(split_share >= MIN_SPLIT_SHARE), \
        f'Too few split neutrons: flux shares {split_share}'


@pytest.mark.parametrize('run_mode, shared_secondary_bank', [
    ('eigenvalue', None),
    ('fixed source', None),
    ('fixed source', False),
], ids=['eigenvalue', 'fixed-source-shared', 'fixed-source-local'])
def test_delayed_group_born_split_mg(run_mode, shared_secondary_bank,
                                     tmp_path):
    model = make_mg_model(tmp_path / 'mgxs.h5')
    model.settings.run_mode = run_mode
    model.settings.particles = 1000
    if run_mode == 'eigenvalue':
        model.settings.batches = 12
        model.settings.inactive = 2
    else:
        model.settings.batches = 10
        if shared_secondary_bank is not None:
            model.settings.shared_secondary_bank = shared_secondary_bank

    with openmc.StatePoint(run_model(model, tmp_path)) as sp:
        for estimator in ESTIMATORS:
            for score in SCORES:
                by_born = get_values(sp, f'born {estimator}', score).reshape(
                    len(BORN_BINS), N_GROUPS)
                by_energy = get_values(sp, estimator, score)
                assert np.all(by_energy > 0.0), f'{estimator} {score}'
                off_pair = by_born[~IN_PAIR]
                assert np.all(off_pair == 0.0), (
                    f'{estimator} {score}: {np.count_nonzero(off_pair)} '
                    f'bins outside the pairs hold a share '
                    f'{off_pair.sum() / by_born.sum():.3e}\n{by_born}')
                np.testing.assert_allclose(
                    by_born, np.where(IN_PAIR, by_energy, 0.0),
                    rtol=1.0e-12, atol=0.0)

        # Split neutrons score in every birth delayed group
        check_split(sp, len(BORN_BINS), 'born weight')

        # Each delayed fission site belongs to delayed group d with
        # probability beta_d, whatever the birth group of the neutron that
        # creates it
        delayed = get_values(sp, 'born delayed', 'delayed-nu-fission')
        delayed_sd = get_values(sp, 'born delayed', 'delayed-nu-fission',
                                'std_dev')
        production = get_values(sp, 'born production', 'nu-fission')
        production_sd = get_values(sp, 'born production', 'nu-fission',
                                   'std_dev')
        delayed = delayed.reshape(len(BORN_BINS), N_DELAYED)
        delayed_sd = delayed_sd.reshape(len(BORN_BINS), N_DELAYED)
        assert np.all(delayed > 0.0), delayed
        deviation = np.abs(delayed - np.outer(production, BETA))
        tolerance = 5.0 * np.hypot(delayed_sd, np.outer(production_sd, BETA))
        assert np.all(deviation <= tolerance), \
            f'{delayed} differs from {np.outer(production, BETA)}'


def write_ce_source(path, n_particles=200):
    """Neutrons of delayed group 3 on the left and 8 on the right"""
    rng = np.random.default_rng(7)
    particles = []
    for i in range(n_particles):
        x, group = (-2.5, 3) if i % 2 == 0 else (2.5, 8)
        mu = 2.0 * rng.random() - 1.0
        phi = 2.0 * np.pi * rng.random()
        u = (mu, np.sqrt(1.0 - mu**2) * np.cos(phi),
             np.sqrt(1.0 - mu**2) * np.sin(phi))
        particles.append(openmc.SourceParticle(
            r=(x, 0.0, 0.0), u=u, E=14.1e6, delayed_group=group))
    openmc.write_source_file(particles, path)


def test_delayed_group_born_secondaries_ce(tmp_path):
    source_file = tmp_path / 'source.h5'
    write_ce_source(source_file)

    # Beryllium for (n,2n) reactions, and hydrogen for capture photons
    beryllium = openmc.Material()
    beryllium.add_nuclide('Be9', 1.0)
    beryllium.add_nuclide('H1', 0.2)
    beryllium.set_density('g/cm3', 1.85)

    model = openmc.Model()
    model.materials = openmc.Materials([beryllium])
    box = openmc.model.RectangularParallelepiped(
        -10.0, 10.0, -10.0, 10.0, -10.0, 10.0, boundary_type='vacuum')
    middle = openmc.XPlane(0.0, boundary_type='vacuum')
    left = openmc.Cell(fill=beryllium, region=-box & -middle)
    right = openmc.Cell(fill=beryllium, region=-box & +middle)
    model.geometry = openmc.Geometry([left, right])

    settings = model.settings
    settings.run_mode = 'fixed source'
    settings.particles = 500
    settings.batches = 4
    settings.photon_transport = True
    settings.source = openmc.FileSource(source_file)

    # The source neutrons start in the inner quarters, without a window, and
    # are split in the outer quarters
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-10.0, -10.0, -10.0)
    mesh.upper_right = (10.0, 10.0, 10.0)
    mesh.dimension = (4, 1, 1)
    lower = np.array([0.05, -1.0, -1.0, 0.05])
    upper = np.where(lower > 0.0, 2.0 * lower, -1.0)
    settings.weight_windows = openmc.WeightWindows(
        mesh, lower, upper, energy_bounds=[0.0, 20.0e6])
    settings.weight_windows_on = True

    # Birth delayed group of the events of each cell and particle type
    born_bins = [5, 0, 8, 3]
    expected_group = [[3, 0], [8, 0]]
    cells = openmc.CellFilter([left, right])
    particles = openmc.ParticleFilter(['neutron', 'photon'])
    born = openmc.DelayedGroupBornFilter(born_bins)
    tallies = []
    estimators = [('tracklength', ['flux', 'total']),
                  ('collision', ['flux', 'total']),
                  ('analog', ['total'])]
    for estimator, scores in estimators:
        for name, filters in ((f'born {estimator}', [born, cells, particles]),
                              (estimator, [cells, particles])):
            tally = openmc.Tally(name=name)
            tally.filters = filters
            tally.scores = scores
            tally.estimator = estimator
            tallies.append(tally)
    tally = openmc.Tally(name='n2n')
    tally.filters = [cells]
    tally.scores = ['(n,2n)']
    tally.estimator = 'analog'
    tallies.append(tally)
    tally = openmc.Tally(name='weight')
    tally.filters = [cells, openmc.ParticleFilter(['neutron']),
                     openmc.WeightFilter([0.0, SPLIT_WEIGHT, 2.0])]
    tally.scores = ['flux']
    tally.estimator = 'tracklength'
    tallies.append(tally)
    model.tallies = tallies

    expected_bin = np.array(born_bins)[:, np.newaxis, np.newaxis] == \
        np.array(expected_group)[np.newaxis]
    with openmc.StatePoint(run_model(model, tmp_path)) as sp:
        for estimator, scores in estimators:
            for score in scores:
                by_born = get_values(sp, f'born {estimator}', score).reshape(
                    len(born_bins), 2, 2)
                reference = get_values(sp, estimator, score).reshape(2, 2)
                assert np.all(reference > 0.0), f'{estimator} {score}'
                assert np.all(by_born[~expected_bin] == 0.0), \
                    f'{estimator} {score}: events in other bins\n{by_born}'
                np.testing.assert_allclose(
                    by_born,
                    np.where(expected_bin, reference[np.newaxis], 0.0),
                    rtol=1.0e-12, atol=0.0)

        # (n,2n) reactions and splitting occur on both sides
        assert np.all(get_values(sp, 'n2n', '(n,2n)') > 0.0)
        check_split(sp, 2, 'weight')
