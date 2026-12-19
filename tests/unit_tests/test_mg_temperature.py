"""Temperature interpolation in multigroup mode"""

import numpy as np
import openmc
import pytest


def sigma(T):
    """Cross sections that vary linearly with temperature."""
    total = 0.5 + 0.01 * (T - 293.0)
    absorption = 0.3 * total
    nu_fission = 0.15 + 0.003 * (T - 293.0)
    return total, absorption, nu_fission


def write_library(temperatures, filename):
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    xsdata = openmc.XSdata('mat', groups, temperatures=temperatures)
    xsdata.order = 0
    for T in temperatures:
        total, absorption, nu_fission = sigma(T)
        xsdata.set_total([total], temperature=T)
        xsdata.set_absorption([absorption], temperature=T)
        xsdata.set_scatter_matrix([[[total - absorption]]], temperature=T)
        xsdata.set_fission([nu_fission / 2.5], temperature=T)
        xsdata.set_nu_fission([nu_fission], temperature=T)
    library = openmc.MGXSLibrary(groups)
    library.add_xsdata(xsdata)
    library.export_to_hdf5(filename)


def sphere_model(library, T, temperature_settings, unreachable_T=None):
    mat = openmc.Material()
    mat.set_density('macro', 1.0)
    mat.add_macroscopic('mat')
    mat.temperature = T
    materials = openmc.Materials([mat])
    materials.cross_sections = library

    sphere = openmc.Sphere(r=5.0, boundary_type='vacuum')
    outer = openmc.Sphere(r=6.0, boundary_type='vacuum')
    # A cell that no particle reaches; with unreachable_T it holds a second
    # material whose temperature makes OpenMC load more library temperatures
    shell = openmc.Cell(region=+sphere & -outer)
    if unreachable_T is not None:
        other = mat.clone()
        other.temperature = unreachable_T
        materials.append(other)
        shell.fill = other
    geometry = openmc.Geometry([openmc.Cell(fill=mat, region=-sphere), shell])

    settings = openmc.Settings()
    settings.energy_mode = 'multi-group'
    settings.batches = 5
    settings.inactive = 2
    settings.particles = 500
    settings.temperature = temperature_settings
    return openmc.Model(geometry, materials, settings)


def keff(model):
    with openmc.StatePoint(model.run()) as sp:
        return sp.keff.n


def test_interpolation_between_upper_points(run_in_tmpdir):
    # Interpolating at 308 K between 303 K and 313 K used to take the 313 K
    # data unchanged: only the lowest loaded temperature interval was
    # interpolated. A second material at 296 K makes 293 K load too.
    write_library([293.0, 303.0, 313.0], 'three.h5')
    write_library([308.0], 'exact.h5')
    interpolated = keff(sphere_model(
        'three.h5', 308.0, {'method': 'interpolation'}, unreachable_T=296.0))
    exact = keff(sphere_model('exact.h5', 308.0, {'method': 'nearest'}))
    assert interpolated == pytest.approx(exact, rel=1e-8)
