"""Tests of the <secondary_birth_inheritance> setting that run transport: the
state point attribute and the reset of the setting between openmc.lib
sessions."""
import os
from pathlib import Path

import h5py
import numpy as np
import openmc
import openmc.lib
import pytest

from tests.regression_tests import config


HALF_WIDTH = 12.0
# Inside a weight-window mesh cell without a window, away from mesh planes
SOURCE = (-3.1, 1.9, 1.3)
SOURCE_BOX = ((2.0, 2.0, 2.0), (5.0, 5.0, 5.0))


def _model(run_mode, opt_in=None, point_source=True, particles=200,
           batches=2):
    """One-group cube with checkerboard weight windows and a birth mesh
    tally"""
    groups = openmc.mgxs.EnergyGroups([0.0, 2.0e7])
    xsdata = openmc.XSdata('fuel', groups)
    xsdata.order = 0
    xsdata.set_total([1.0])
    xsdata.set_absorption([0.4])
    xsdata.set_scatter_matrix([[[0.6]]])
    xsdata.set_fission([0.128])
    xsdata.set_nu_fission([0.32])
    xsdata.set_chi([1.0])
    library = openmc.MGXSLibrary(groups)
    library.add_xsdata(xsdata)
    library.export_to_hdf5('mgxs.h5')

    fuel = openmc.Material()
    fuel.set_density('macro', 1.0)
    fuel.add_macroscopic('fuel')
    h = HALF_WIDTH
    box = openmc.model.RectangularParallelepiped(-h, h, -h, h, -h, h,
                                                 boundary_type='vacuum')
    model = openmc.Model()
    model.materials = openmc.Materials([fuel])
    model.materials.cross_sections = 'mgxs.h5'
    model.geometry = openmc.Geometry([openmc.Cell(fill=fuel, region=-box)])

    settings = model.settings
    settings.energy_mode = 'multi-group'
    settings.run_mode = run_mode
    settings.particles = particles
    settings.batches = batches
    if run_mode == 'eigenvalue':
        settings.inactive = 1
    else:
        settings.create_fission_neutrons = False
    if point_source:
        space = openmc.stats.Point(SOURCE)
    else:
        space = openmc.stats.Box(*SOURCE_BOX)
    settings.source = openmc.IndependentSource(space=space)

    def mesh(dimension):
        m = openmc.RegularMesh()
        m.lower_left = (-h, -h, -h)
        m.upper_right = (h, h, h)
        m.dimension = dimension
        return m

    ww_mesh = mesh((10, 10, 10))
    on = np.indices(ww_mesh.dimension).sum(axis=0) % 4 == 0
    settings.weight_windows = [openmc.WeightWindows(
        ww_mesh, np.where(on, 0.05, -1.0)[..., np.newaxis],
        np.where(on, 0.1, -1.0)[..., np.newaxis],
        energy_bounds=[0.0, 2.0e7])]
    if opt_in is not None:
        settings.secondary_birth_inheritance = opt_in

    born = openmc.Tally(name='mesh born')
    born.filters = [openmc.MeshBornFilter(mesh((4, 4, 4)))]
    born.scores = ['flux']
    model.tallies = [born]
    return model


def _attribute(path):
    with h5py.File(path, 'r') as f:
        return int(f.attrs['secondary_birth_inheritance'])


def _share_outside_source_bin(path):
    index = (np.floor((np.array(SOURCE) + HALF_WIDTH) / 6.0)).astype(int)
    b0 = index[0] + 4 * (index[1] + 4 * index[2])
    with openmc.StatePoint(path) as sp:
        flux = sp.get_tally(name='mesh born').sum.ravel()
    return np.delete(flux, b0).sum() / flux.sum()


@pytest.mark.parametrize('run_mode', ['eigenvalue', 'fixed source'])
@pytest.mark.parametrize('opt_in', [None, False, True])
def test_statepoint_attribute(run_in_tmpdir, run_mode, opt_in):
    """The attribute is written in every state point, 0 unless the setting is
    on"""
    model = _model(run_mode, opt_in)
    kwargs = {'openmc_exec': config['exe'], 'event_based': config['event']}
    if config['mpi']:
        kwargs['mpi_args'] = [config['mpiexec'], '-n', config['mpi_np']]
    path = model.run(**kwargs)
    assert _attribute(path) == (1 if opt_in else 0)


def test_lib_session_resets_setting(run_in_tmpdir):
    """A session started after one with the setting on, from inputs without
    it, runs with the setting off"""
    for directory, opt_in in (('on', True), ('absent', None)):
        os.mkdir(directory)
        os.chdir(directory)
        try:
            _model('fixed source', opt_in).export_to_model_xml()
            openmc.lib.init(output=False)
            try:
                openmc.lib.run(output=False)
            finally:
                openmc.lib.finalize()
        finally:
            os.chdir('..')

    on = Path('on') / 'statepoint.2.h5'
    absent = Path('absent') / 'statepoint.2.h5'
    assert _attribute(on) == 1
    assert _share_outside_source_bin(on) == 0.0
    assert _attribute(absent) == 0
    assert _share_outside_source_bin(absent) >= 1.0e-3
