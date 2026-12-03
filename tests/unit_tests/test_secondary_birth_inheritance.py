"""Tests of the <secondary_birth_inheritance> setting: the XML round trip, the
state point attribute, the reset between openmc.lib sessions, and the layout
of the source bank seen through openmc.lib."""
import os
from pathlib import Path
import xml.etree.ElementTree as ET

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


@pytest.mark.parametrize('value', [True, False])
def test_xml_round_trip(run_in_tmpdir, value):
    settings = openmc.Settings()
    settings.secondary_birth_inheritance = value
    settings.export_to_xml()

    root = openmc.Settings.from_xml('settings.xml')
    assert root.secondary_birth_inheritance is value

    elements = ET.parse('settings.xml').getroot().findall(
        'secondary_birth_inheritance')
    assert len(elements) == 1
    assert elements[0].text == str(value).lower()

    # Through a model file as well
    model = openmc.Model(settings=settings)
    model.materials = openmc.Materials()
    model.geometry = openmc.Geometry([openmc.Cell(
        region=-openmc.Sphere(r=1.0, boundary_type='vacuum'))])
    model.export_to_model_xml('model.xml')
    model = openmc.Model.from_model_xml('model.xml')
    assert model.settings.secondary_birth_inheritance is value


def test_absent_by_default(run_in_tmpdir):
    settings = openmc.Settings()
    assert settings.secondary_birth_inheritance is None
    settings.export_to_xml()
    text = Path('settings.xml').read_text()
    assert 'secondary_birth_inheritance' not in text
    assert openmc.Settings.from_xml(
        'settings.xml').secondary_birth_inheritance is None


@pytest.mark.parametrize('value', [1, 'true', 1.0])
def test_type_checked(value):
    settings = openmc.Settings()
    with pytest.raises(TypeError):
        settings.secondary_birth_inheritance = value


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
    path = model.run(openmc_exec=config['exe'])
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


def test_lib_source_bank_fields(run_in_tmpdir):
    """Every field of the initial source sites, read through the ctypes
    structure, has its expected value, so the structure matches the C++
    layout"""
    names = [name for name, _ in openmc.lib.core._SourceSite._fields_]
    assert names[-4:] == ['lifetime', 'r_born', 'cell_born',
                          'born_inherited']

    _model('eigenvalue', True, point_source=False,
           particles=50).export_to_model_xml()
    openmc.lib.init(output=False)
    try:
        openmc.lib.simulation_init()
        try:
            bank = openmc.lib.source_bank()
        finally:
            openmc.lib.simulation_finalize()
    finally:
        openmc.lib.finalize()

    assert len(bank) > 0
    lower, upper = (np.array(x) for x in SOURCE_BOX)
    assert np.all((bank['r'] > lower) & (bank['r'] < upper))
    assert np.allclose(np.linalg.norm(bank['u'], axis=1), 1.0)
    expected = {'E': 0.0, 'time': 0.0, 'wgt': 1.0, 'delayed_group': 0,
                'surf_id': 0, 'particle': 2112, 'parent_nuclide': -1,
                'wgt_born': 1.0, 'wgt_ww_born': -1.0, 'n_split': 0,
                'n_collision': 0, 'lifetime': 0.0, 'cell_born': -1,
                'born_inherited': 0}
    for name, value in expected.items():
        assert np.all(bank[name] == value), name
    assert np.all(bank['r_born'] == 0.0)
