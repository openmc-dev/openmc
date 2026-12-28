import numpy as np
import openmc
import openmc.lib
import pytest


@pytest.fixture
def model(run_in_tmpdir):
    """Two cells of the root universe filled with the same 1 x 4 lattice"""
    openmc.reset_auto_ids()
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    xsdata = openmc.XSdata('mat', groups)
    xsdata.order = 0
    xsdata.set_total([1.0])
    xsdata.set_absorption([0.3])
    xsdata.set_scatter_matrix(np.array([[[0.7]]]))
    library = openmc.MGXSLibrary(groups)
    library.add_xsdata(xsdata)
    library.export_to_hdf5('mgxs.h5')

    mat = openmc.Material()
    mat.set_density('macro', 1.0)
    mat.add_macroscopic('mat')

    pin = openmc.Cell(fill=mat)
    middle = openmc.Cell(fill=openmc.Universe(cells=[pin]))
    lattice = openmc.RectLattice()
    lattice.lower_left = (-2.0, -0.5)
    lattice.pitch = (1.0, 1.0)
    lattice.universes = [[openmc.Universe(cells=[middle])]*4]

    box = openmc.model.RectangularParallelepiped(
        -2, 2, -0.5, 0.5, -0.5, 0.5, boundary_type='vacuum')
    x_mid = openmc.XPlane(0.0)
    left = openmc.Cell(fill=lattice, region=-box & -x_mid)
    right = openmc.Cell(fill=lattice, region=-box & +x_mid)

    model = openmc.Model(openmc.Geometry([left, right]))
    model.materials = openmc.Materials([mat])
    model.materials.cross_sections = 'mgxs.h5'
    model.settings.energy_mode = 'multi-group'
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 1
    model.settings.particles = 10

    # The filter gives the universe-filled cell its own instances
    tally = openmc.Tally()
    tally.filters = [openmc.DistribcellFilter(middle)]
    tally.scores = ['flux']
    model.tallies = [tally]

    model.export_to_model_xml()
    openmc.lib.init()
    yield left.id, right.id, middle.id
    openmc.lib.finalize()


def hot_positions():
    """Return the x positions of the lattice elements that are at 900 K"""
    hot = []
    for x in (-1.5, -0.5, 0.5, 1.5):
        cell, instance = openmc.lib.find_cell((x, 0.0, 0.0))
        if cell.get_temperature(instance) == pytest.approx(900.0):
            hot.append(x)
    return hot


def test_contained_cells_second_lattice(model):
    _, right, _ = model
    openmc.lib.cells[right].set_temperature(900.0, 0, set_contained=True)
    assert hot_positions() == [0.5, 1.5]


def test_contained_cells_first_lattice(model):
    left, _, _ = model
    openmc.lib.cells[left].set_temperature(900.0, 0, set_contained=True)
    assert hot_positions() == [-1.5, -0.5]


def test_parent_cells_below_second_lattice(model):
    # Instances 0-3 are below the left cell and 4-7 below the right cell
    _, _, middle = model
    openmc.lib.cells[middle].set_temperature(900.0, 6, set_contained=True)
    assert hot_positions() == [0.5]
