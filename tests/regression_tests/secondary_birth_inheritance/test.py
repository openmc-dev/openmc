"""Exact tests of the birth of neutrons produced by splitting and (n,xn).

A neutron created by weight-window splitting or by an (n,xn) reaction
continues the lifetime clock and keeps the delayed group of the neutron that
produced it. With the secondary_birth_inheritance setting it also keeps that
neutron's birth position and birth cell; without it, they restart at the split
or collision. The tests below hold for any random number sequence, so they are
exact rather than statistical:

* Clock. Every source neutron starts at time zero and no fission neutrons are
  created, so the time since birth of every neutron equals its time. The
  moments of a time bin [t_lo, t_hi) then obey t_lo^n M_0 <= M_n <= t_hi^n M_0.
* Birth position and cell. Every source neutron starts at one point, in one
  bin of a mesh born filter and in one cell. With the setting on, every event
  belongs to that bin and cell. With it off, split neutrons are born
  elsewhere, and a sizable share of the flux falls in the other bins.
* Delayed group. A file source whose sites all have delayed group 3 gives
  delayed group born tallies only in bin 3, with the setting on and off.

Weight windows on every fourth cell of a mesh, and absent on the others, split
most neutrons. The source point lies in a cell without a window. The
multigroup tests need no nuclear data; the continuous-energy tests use Be-9,
whose (n,2n) reaction makes secondary neutrons from 14 MeV source neutrons.

Each test writes the quantities it checks to metrics.json in its directory
before checking them.

"""
import json

import h5py
import numpy as np
import openmc
import pytest

from tests.regression_tests import config

pytestmark = pytest.mark.filterwarnings(
    'ignore:invalid value encountered in sqrt:RuntimeWarning')

# Exact comparisons are made to round-off relative to the largest value
RTOL = 1.0e-12

# Smallest share of the flux outside the source bin and cell without
# inheritance
MIN_SHARE = 1.0e-3

# Checkerboard weight windows on a 10 x 10 x 10 mesh over the box: bounds
# [WW_LOWER, WW_UPPER] in the cells with (i + j + k) % WW_EVERY == 0
WW_LOWER = 0.05
WW_UPPER = 0.1
WW_EVERY = 4

HALF_WIDTH = 5.0  # cm
SOURCE_POINT = (-2.5, -2.5, 0.5)

# One-group data
INVERSE_VELOCITY = 1.0e-5  # s/cm
SIGMA_T = 1.0  # 1/cm
SIGMA_A = 0.1  # 1/cm
SIGMA_F = 0.04  # 1/cm
NU = 2.5
MG_TIME_EDGES = np.linspace(0.0, 5.0e-4, 11)  # s
CE_TIME_EDGES = np.array(
    [0.0, 1.0e-9, 3.0e-9, 1.0e-8, 3.0e-8, 1.0e-7, 1.0e-6, 1.0e-5, 1.0e-4,
     1.0e-3, 1.0])  # s

INHERIT = pytest.mark.parametrize(
    'inherit', [False, True], ids=['inherit_off', 'inherit_on'])


def run_model(model, path):
    kwargs = {'cwd': path, 'openmc_exec': config['exe'],
              'event_based': config['event']}
    if config['mpi']:
        kwargs['mpi_args'] = [config['mpiexec'], '-n', config['mpi_np']]
    return model.run(**kwargs)


def write_metrics(path, metrics):
    with open(path / 'metrics.json', 'w') as f:
        json.dump(metrics, f, indent=1, default=float)


def box_model(materials, medium, boundary):
    """Box made of two cells, split at x = 0, filled with one material."""
    model = openmc.Model()
    model.materials = materials
    w = HALF_WIDTH
    box = openmc.model.RectangularParallelepiped(
        -w, w, -w, w, -w, w, boundary_type=boundary)
    plane = openmc.XPlane(0.0)
    left = openmc.Cell(fill=medium, region=-box & -plane)
    right = openmc.Cell(fill=medium, region=-box & +plane)
    model.geometry = openmc.Geometry([left, right])
    return model, left, right


def mg_model(library):
    """One-group reflective box with weight windows."""
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    xsdata = openmc.XSdata('medium', groups)
    xsdata.order = 0
    xsdata.set_total([SIGMA_T])
    xsdata.set_absorption([SIGMA_A])
    xsdata.set_fission([SIGMA_F])
    xsdata.set_nu_fission([NU * SIGMA_F])
    xsdata.set_scatter_matrix([[[SIGMA_T - SIGMA_A]]])
    xsdata.set_chi([1.0])
    xsdata.set_inverse_velocity([INVERSE_VELOCITY])
    mgxs_library = openmc.MGXSLibrary(groups)
    mgxs_library.add_xsdata(xsdata)
    mgxs_library.export_to_hdf5(library)

    medium = openmc.Material()
    medium.set_density('macro', 1.0)
    medium.add_macroscopic('medium')
    materials = openmc.Materials([medium])
    materials.cross_sections = str(library)
    model, left, right = box_model(materials, medium, 'reflective')
    model.settings.energy_mode = 'multi-group'
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(SOURCE_POINT),
        energy=openmc.stats.Discrete([1.0e6], [1.0]),
        time=openmc.stats.Discrete([0.0], [1.0]))
    set_weight_windows(model)
    return model, left, right


def ce_model():
    """Be-9 box with vacuum boundaries and weight windows."""
    beryllium = openmc.Material()
    beryllium.add_nuclide('Be9', 1.0)
    beryllium.set_density('g/cm3', 1.85)
    model, left, right = box_model(
        openmc.Materials([beryllium]), beryllium, 'vacuum')
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(SOURCE_POINT),
        energy=openmc.stats.Discrete([14.1e6], [1.0]),
        time=openmc.stats.Discrete([0.0], [1.0]))
    set_weight_windows(model)
    return model, left, right


def set_weight_windows(model):
    w = HALF_WIDTH
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-w, -w, -w)
    mesh.upper_right = (w, w, w)
    mesh.dimension = (10, 10, 10)
    i, j, k = np.indices(mesh.dimension)
    has_window = (i + j + k) % WW_EVERY == 0
    model.settings.weight_windows = openmc.WeightWindows(
        mesh,
        lower_ww_bounds=np.where(has_window, WW_LOWER, -1.0),
        upper_ww_bounds=np.where(has_window, WW_UPPER, -1.0),
        energy_bounds=[0.0, 20.0e6],
        particle_type='neutron',
    )
    model.settings.weight_windows_on = True


def born_mesh():
    """Mesh of 2 x 2 x 1 bins over the box; bin 0 holds the source point."""
    w = HALF_WIDTH
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-w, -w, -w)
    mesh.upper_right = (w, w, w)
    mesh.dimension = (2, 2, 1)
    return mesh


def clock_tallies():
    tallies = []
    for estimator in ('collision', 'analog'):
        tally = openmc.Tally(name=f'clock {estimator}')
        tally.filters = [openmc.TimeFilter(MG_TIME_EDGES),
                         openmc.LifetimeMomentFilter(2)]
        tally.scores = ['flux', 'total', 'absorption']
        tally.estimator = estimator
        tallies.append(tally)
    return tallies


def birth_tallies(left, right):
    """Mesh born and cell born tallies with a reference without the filter,
    for each estimator."""
    tallies = []
    born = openmc.MeshBornFilter(born_mesh())
    cells = openmc.CellBornFilter([left, right])
    for estimator in ('tracklength', 'collision', 'analog'):
        for name, filters in (('mesh born', [born]), ('cell born', [cells]),
                              ('all', [])):
            tally = openmc.Tally(name=f'{name} {estimator}')
            tally.filters = filters
            tally.scores = ['flux', 'total']
            tally.estimator = estimator
            tallies.append(tally)
    return tallies


def check_attribute(sp_path, inherit, metrics):
    with h5py.File(sp_path, 'r') as f:
        value = f.attrs.get('secondary_birth_inheritance')
    metrics['attribute'] = None if value is None else int(value)
    return value is not None and int(value) == int(inherit)


def clock_metrics(sp, edges, metrics):
    """Worst relative violation of the bounds of each time bin, over the
    scores and orders 1 and 2 of the clock tallies; negative when the bounds
    hold with margin."""
    worst_lower, worst_upper, n_scored = -np.inf, -np.inf, []
    t_lo, t_hi = edges[:-1], edges[1:]
    for estimator in ('collision', 'analog'):
        tally = sp.get_tally(name=f'clock {estimator}')
        for score in tally.scores:
            m = tally.get_values(scores=[score], value='sum').reshape(
                len(t_lo), 3)
            scored = m[:, 0] > 0.0
            n_scored.append(int(np.count_nonzero(scored)))
            for n in (1, 2):
                lo = t_lo[scored]**n * m[scored, 0]
                hi = t_hi[scored]**n * m[scored, 0]
                pos = lo > 0.0
                if np.any(pos):
                    worst_lower = max(worst_lower, float(np.max(
                        (lo[pos] - m[scored, n][pos]) / lo[pos])))
                worst_upper = max(worst_upper, float(np.max(
                    (m[scored, n] - hi) / hi)))
    metrics['clock_worst_lower_violation'] = worst_lower
    metrics['clock_worst_upper_violation'] = worst_upper
    metrics['clock_min_scored_time_bins'] = min(n_scored)
    return (worst_lower <= RTOL and worst_upper <= RTOL
            and min(n_scored) >= 3)


def birth_metrics(sp, metrics):
    """Sums outside the source bin and cell, the deviation of the source bin
    and cell from the tally without the filter, and the flux share outside
    them."""
    exact = True
    for estimator in ('tracklength', 'collision', 'analog'):
        total = sp.get_tally(name=f'all {estimator}')
        for name in ('mesh born', 'cell born'):
            tally = sp.get_tally(name=f'{name} {estimator}')
            key = f'{name} {estimator}'.replace(' ', '_')
            for score in ('flux', 'total'):
                by_bin = tally.get_values(scores=[score], value='sum').ravel()
                ref = total.get_values(scores=[score], value='sum').ravel()
                outside = by_bin[1:]
                dev = abs(by_bin[0] - ref[0]) / abs(ref[0])
                share = float(outside.sum() / by_bin.sum())
                metrics[f'{key}_{score}_outside_nonzero_bins'] = int(
                    np.count_nonzero(outside))
                metrics[f'{key}_{score}_source_bin_rel_dev'] = float(dev)
                metrics[f'{key}_{score}_share_outside'] = share
                exact = exact and not np.any(outside != 0.0) and dev <= RTOL
    metrics['birth_exact'] = bool(exact)
    return exact


def birth_power(metrics):
    return min(metrics['mesh_born_tracklength_flux_share_outside'],
               metrics['cell_born_tracklength_flux_share_outside'])


@INHERIT
def test_split_neutron_clock(tmp_path, inherit):
    model, _, _ = mg_model(tmp_path / 'mgxs.h5')
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 10
    model.settings.particles = 10000
    model.settings.create_fission_neutrons = False
    model.settings.secondary_birth_inheritance = inherit
    model.tallies = clock_tallies()
    sp_path = run_model(model, tmp_path)

    metrics = {}
    attribute_ok = check_attribute(sp_path, inherit, metrics)
    with openmc.StatePoint(sp_path) as sp:
        clock_ok = clock_metrics(sp, MG_TIME_EDGES, metrics)
    write_metrics(tmp_path, metrics)
    assert attribute_ok, metrics
    assert clock_ok, metrics


@INHERIT
def test_split_neutron_birth(tmp_path, inherit):
    model, left, right = mg_model(tmp_path / 'mgxs.h5')
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 10
    model.settings.particles = 10000
    model.settings.create_fission_neutrons = False
    model.settings.secondary_birth_inheritance = inherit
    model.tallies = birth_tallies(left, right)
    sp_path = run_model(model, tmp_path)

    metrics = {}
    attribute_ok = check_attribute(sp_path, inherit, metrics)
    with openmc.StatePoint(sp_path) as sp:
        exact = birth_metrics(sp, metrics)
    write_metrics(tmp_path, metrics)
    assert attribute_ok, metrics
    if inherit:
        assert exact, metrics
    else:
        assert birth_power(metrics) >= MIN_SHARE, metrics


@INHERIT
def test_n2n_neutron_clock_and_birth(tmp_path, inherit):
    model, left, right = ce_model()
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 5
    model.settings.particles = 4000
    model.settings.secondary_birth_inheritance = inherit
    clock = clock_tallies()
    for tally in clock:
        tally.filters[0] = openmc.TimeFilter(CE_TIME_EDGES)
    n2n = openmc.Tally(name='n2n analog')
    n2n.scores = ['(n,2n)']
    n2n.estimator = 'analog'
    model.tallies = clock + birth_tallies(left, right) + [n2n]
    sp_path = run_model(model, tmp_path)

    metrics = {}
    attribute_ok = check_attribute(sp_path, inherit, metrics)
    with openmc.StatePoint(sp_path) as sp:
        clock_ok = clock_metrics(sp, CE_TIME_EDGES, metrics)
        exact = birth_metrics(sp, metrics)
        metrics['n2n_analog_sum'] = float(
            sp.get_tally(name='n2n analog').get_values(value='sum').sum())
    write_metrics(tmp_path, metrics)
    assert attribute_ok, metrics
    assert metrics['n2n_analog_sum'] > 0.0, metrics
    assert clock_ok, metrics
    if inherit:
        assert exact, metrics
    else:
        assert birth_power(metrics) >= MIN_SHARE, metrics


@INHERIT
def test_n2n_neutron_delayed_group_from_file_source(tmp_path, inherit):
    model, _, _ = ce_model()
    # Every source site is a 14 MeV neutron of delayed group 3
    rng = np.random.default_rng(1)
    mu = rng.uniform(-1.0, 1.0, 1000)
    phi = rng.uniform(0.0, 2.0 * np.pi, 1000)
    sin_theta = np.sqrt(1.0 - mu**2)
    particles = [
        openmc.SourceParticle(
            r=SOURCE_POINT, u=(m, st * np.cos(p), st * np.sin(p)), E=14.0e6,
            time=0.0, delayed_group=3)
        for m, st, p in zip(mu, sin_theta, phi)]
    openmc.write_source_file(particles, tmp_path / 'delayed_source.h5')
    model.settings.source = openmc.FileSource(tmp_path / 'delayed_source.h5')
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 5
    model.settings.particles = 4000
    model.settings.secondary_birth_inheritance = inherit

    groups = list(range(7))
    born = openmc.DelayedGroupBornFilter(groups)
    tallies = []
    for estimator in ('tracklength', 'collision', 'analog'):
        for name, filters in (('born', [born]), ('all', [])):
            tally = openmc.Tally(name=f'{name} {estimator}')
            tally.filters = filters
            tally.scores = ['flux', 'total', '(n,2n)']
            tally.estimator = estimator
            tallies.append(tally)
    model.tallies = tallies
    sp_path = run_model(model, tmp_path)

    metrics = {}
    attribute_ok = check_attribute(sp_path, inherit, metrics)
    exact = True
    with openmc.StatePoint(sp_path) as sp:
        for estimator in ('tracklength', 'collision', 'analog'):
            tally = sp.get_tally(name=f'born {estimator}')
            total = sp.get_tally(name=f'all {estimator}')
            for score in ('flux', 'total', '(n,2n)'):
                by_group = tally.get_values(scores=[score],
                                            value='sum').ravel()
                ref = total.get_values(scores=[score], value='sum').ravel()
                other = np.delete(by_group, 3)
                dev = abs(by_group[3] - ref[0]) / abs(ref[0])
                key = f'{estimator}_{score}'
                metrics[f'{key}_other_nonzero_bins'] = int(
                    np.count_nonzero(other))
                metrics[f'{key}_bin3_rel_dev'] = float(dev)
                metrics[f'{key}_bin0_share'] = float(
                    by_group[0] / by_group.sum())
                exact = exact and not np.any(other != 0.0) and dev <= RTOL
        metrics['n2n_analog_sum'] = float(
            sp.get_tally(name='all analog').get_values(
                scores=['(n,2n)'], value='sum').sum())
    metrics['delayed_group_exact'] = bool(exact)
    write_metrics(tmp_path, metrics)
    assert attribute_ok, metrics
    assert metrics['n2n_analog_sum'] > 0.0, metrics
    assert exact, metrics
