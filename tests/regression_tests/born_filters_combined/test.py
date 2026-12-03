"""Exact checks of the birth filters combined in one tally.

MeshBornFilter, DelayedGroupBornFilter and LifetimeMomentFilter bin an event by
the birth of the scoring neutron: its birth position, the delayed group it was
born from, and the time since its birth. The checks below hold for any random
number sequence, so they also run with --event and --mpi:

* Summation. In an eigenvalue run, a nu-fission tally with the filters
  [MeshBornFilter, MeshFilter, DelayedGroupBornFilter, LifetimeMomentFilter],
  summed over its delayed group born bins, equals the same tally without
  DelayedGroupBornFilter for every pair of mesh bins and every moment, because
  every neutron is born prompt or from one of the delayed groups.
* Neutrality. A model with secondary_birth_inheritance set to False gives the
  same tallies and eigenvalue, bit for bit, as the model without the setting.
* Birth of split neutrons. In a fixed-source run with weight windows that split
  neutrons, whose source point and fuel are all in one birth mesh bin, a
  nu-fission tally by [MeshBornFilter, DelayedGroupBornFilter,
  LifetimeMomentFilter] is exactly zero in every other birth mesh bin with
  secondary_birth_inheritance, and nonzero in at least one of them without it.

The multigroup library is written by the test, so no nuclear data are needed.

"""
import h5py
import numpy as np
import openmc
import pytest

from tests.regression_tests import config

# Some estimates are exact in this problem, and the sample standard deviation
# of a constant can evaluate to the square root of a slightly negative number
pytestmark = pytest.mark.filterwarnings(
    'ignore:invalid value encountered in sqrt:RuntimeWarning')

HALF_WIDTH = 6.0  # cm
# Inside the birth mesh bin x < 0, y < 0, and inside a weight-window mesh cell
# without a window, away from the planes of both meshes
SOURCE = (-3.3, -2.7, 0.4)

# Four groups and three delayed groups; group 0 is the highest energy. Prompt
# neutrons are born in group 0 and delayed neutrons of delayed group d in group
# d, and no neutron changes group.
GROUP_EDGES = [0.0, 1.0, 1.0e3, 1.0e5, 2.0e7]
N_GROUPS = len(GROUP_EDGES) - 1
N_DELAYED = 3
BETA = np.array([0.1, 0.1, 0.1])
BORN_GROUPS = list(range(N_DELAYED + 1))
ORDER = 2

# Birth mesh of 2 x 2 x 1 bins; bin 0 holds the source point and the fuel of
# the fixed-source model. Event mesh of 3 x 3 x 1 bins.
BORN_DIMENSION = (2, 2, 1)
EVENT_DIMENSION = (3, 3, 1)
SOURCE_BORN_BIN = 0

# Checkerboard weight windows on 1 cm cells: bounds [0.05, 0.1] in the cells
# with (i + j + k) % 4 == 0, none in the others
WW_DIMENSION = (12, 12, 12)

# "Equal" for sums of the same scores in another order, relative to each
# entry of the reference
RTOL = 1.0e-12


def write_library(path):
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

    # k_inf = 0.32 / 0.4 = 0.8 in every group
    nu_fission = 0.32 * ones
    fuel = openmc.XSdata('fuel', groups, num_delayed_groups=N_DELAYED)
    fuel.order = 0
    fuel.set_total(ones)
    fuel.set_absorption(0.4 * ones)
    fuel.set_scatter_matrix(np.diag(0.6 * ones)[..., np.newaxis])
    fuel.set_fission(0.128 * ones)
    fuel.set_prompt_nu_fission((1.0 - BETA.sum()) * nu_fission)
    fuel.set_delayed_nu_fission(np.outer(BETA, nu_fission))
    fuel.set_chi_prompt(np.eye(N_GROUPS)[0])
    fuel.set_chi_delayed(np.eye(N_GROUPS)[1:N_DELAYED + 1])
    fuel.set_decay_rate([0.5, 2.0, 8.0])
    fuel.set_inverse_velocity(inverse_velocity)
    library.add_xsdata(fuel)

    library.export_to_hdf5(path)


def mesh(dimension):
    m = openmc.RegularMesh()
    m.lower_left = (-HALF_WIDTH,) * 3
    m.upper_right = (HALF_WIDTH,) * 3
    m.dimension = dimension
    return m


def make_model(path, run_mode, outer, inherit):
    """Box of two cells: the quadrant x < 0, y < 0, which is birth mesh bin 0,
    filled with fuel, and the rest of the box filled with outer"""
    library = path / 'mgxs.h5'
    write_library(library)
    materials = {}
    for name in ('fuel', outer):
        material = openmc.Material(name=name)
        material.set_density('macro', 1.0)
        material.add_macroscopic(name)
        materials[name] = material

    w = HALF_WIDTH
    box = openmc.model.RectangularParallelepiped(
        -w, w, -w, w, -w, w, boundary_type='vacuum')
    quadrant = -openmc.XPlane(0.0) & -openmc.YPlane(0.0)
    cells = [openmc.Cell(fill=materials['fuel'], region=-box & quadrant),
             openmc.Cell(fill=materials[outer], region=-box & ~quadrant)]

    model = openmc.Model()
    model.materials = openmc.Materials(materials.values())
    model.materials.cross_sections = str(library)
    model.geometry = openmc.Geometry(cells)

    settings = model.settings
    settings.energy_mode = 'multi-group'
    settings.run_mode = run_mode
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(SOURCE),
        energy=openmc.stats.Discrete([1.0e6], [1.0]),
        time=openmc.stats.Discrete([0.0], [1.0]))
    ww_mesh = mesh(WW_DIMENSION)
    on = np.indices(WW_DIMENSION).sum(axis=0) % 4 == 0
    settings.weight_windows = [openmc.WeightWindows(
        ww_mesh, np.where(on, 0.05, -1.0)[..., np.newaxis],
        np.where(on, 0.1, -1.0)[..., np.newaxis],
        energy_bounds=[0.0, 2.0e7], particle_type='neutron')]
    if inherit is not None:
        settings.secondary_birth_inheritance = inherit
    return model


def birth_filters():
    return (openmc.DelayedGroupBornFilter(BORN_GROUPS),
            openmc.LifetimeMomentFilter(ORDER))


def eigenvalue_model(path, inherit):
    model = make_model(path, 'eigenvalue', 'fuel', inherit)
    model.settings.particles = 2000
    model.settings.batches = 6
    model.settings.inactive = 2

    born_mesh = openmc.MeshBornFilter(mesh(BORN_DIMENSION))
    event_mesh = openmc.MeshFilter(mesh(EVENT_DIMENSION))
    delayed_group_born, moments = birth_filters()
    combined = openmc.Tally(name='combined')
    combined.filters = [born_mesh, event_mesh, delayed_group_born, moments]
    combined.scores = ['nu-fission']
    reference = openmc.Tally(name='reference')
    reference.filters = [born_mesh, event_mesh, moments]
    reference.scores = ['nu-fission']
    model.tallies = [combined, reference]
    return model


def fixed_source_model(path, inherit):
    model = make_model(path, 'fixed source', 'scatterer', inherit)
    model.settings.particles = 2000
    model.settings.batches = 4
    model.settings.shared_secondary_bank = True

    delayed_group_born, moments = birth_filters()
    tally = openmc.Tally(name='production')
    tally.filters = [openmc.MeshBornFilter(mesh(BORN_DIMENSION)),
                     delayed_group_born, moments]
    tally.scores = ['nu-fission']
    model.tallies = [tally]
    return model


def run(model, path, threads=None):
    kwargs = {'cwd': path, 'openmc_exec': config['exe'],
              'event_based': config['event'], 'threads': threads}
    if config['mpi']:
        kwargs['mpi_args'] = [config['mpiexec'], '-n', config['mpi_np']]
    return model.run(**kwargs)


def attribute(sp_path):
    with h5py.File(sp_path, 'r') as f:
        return int(f.attrs['secondary_birth_inheritance'])


def test_summation_over_delayed_group_born(tmp_path):
    """CT-1: the delayed group born bins of the combined tally add up to the
    tally without DelayedGroupBornFilter"""
    sp_path = run(eigenvalue_model(tmp_path, True), tmp_path)
    assert attribute(sp_path) == 1
    n_born = int(np.prod(BORN_DIMENSION))
    n_event = int(np.prod(EVENT_DIMENSION))
    with openmc.StatePoint(sp_path) as sp:
        combined = sp.get_tally(name='combined').sum.reshape(
            n_born, n_event, len(BORN_GROUPS), ORDER + 1)
        reference = sp.get_tally(name='reference').sum.reshape(
            n_born, n_event, ORDER + 1)

    # The check is not empty: every delayed group born bin and every moment
    # has scores, from neutrons born in more than one birth mesh bin and
    # scoring in more than one event mesh bin
    assert np.all(combined.sum(axis=(0, 1)) > 0.0), combined.sum(axis=(0, 1))
    assert np.count_nonzero(reference[..., 0].sum(axis=1)) == n_born
    assert np.count_nonzero(reference[..., 0].sum(axis=0)) == n_event
    assert np.count_nonzero(reference[..., 0]) > n_born

    # Entry by entry, since the moments differ by many orders of magnitude
    np.testing.assert_allclose(combined.sum(axis=2), reference, rtol=RTOL,
                               atol=0.0)


def test_setting_false_equals_absent(tmp_path):
    """CT-2: secondary_birth_inheritance set to False changes nothing, bit for
    bit. Each process runs one thread, since the tally sums of several threads
    are added in an order that varies from run to run."""
    results = {}
    for inherit in (None, False):
        directory = tmp_path / str(inherit)
        directory.mkdir()
        sp_path = run(eigenvalue_model(directory, inherit), directory,
                      threads=1)
        assert attribute(sp_path) == 0
        with openmc.StatePoint(sp_path) as sp:
            tallies = {t.name: (t.mean.copy(), t.std_dev.copy())
                       for t in sp.tallies.values()}
            keff = (sp.keff.nominal_value, sp.keff.std_dev)
            k_generation = sp.k_generation.copy()
        results[inherit] = (tallies, keff, k_generation)

    absent, false = results[None], results[False]
    assert absent[0].keys() == false[0].keys() == {'combined', 'reference'}
    for name, (mean, std_dev) in absent[0].items():
        assert np.any(mean > 0.0), name
        assert np.array_equal(mean, false[0][name][0]), name
        assert np.array_equal(std_dev, false[0][name][1]), name
    assert absent[1] == false[1]
    assert np.array_equal(absent[2], false[2])


@pytest.mark.parametrize('inherit', [True, False],
                         ids=['inherit_on', 'inherit_off'])
def test_born_bins_without_source(tmp_path, inherit):
    """CT-3: with the setting, the birth mesh bins that hold no source or
    fission site have no production in any delayed group born bin or moment;
    without it, split neutrons are born there"""
    sp_path = run(fixed_source_model(tmp_path, inherit), tmp_path)
    assert attribute(sp_path) == int(inherit)
    with openmc.StatePoint(sp_path) as sp:
        values = sp.get_tally(name='production').sum.reshape(
            int(np.prod(BORN_DIMENSION)), len(BORN_GROUPS), ORDER + 1)

    # Production in the source bin has every delayed group born and moment
    assert np.all(values[SOURCE_BORN_BIN] > 0.0), values[SOURCE_BORN_BIN]
    others = np.delete(values, SOURCE_BORN_BIN, axis=0)
    if inherit:
        assert np.all(others == 0.0), others
    else:
        assert np.any(others != 0.0), others
