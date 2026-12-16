"""Temperature interpolation and temperature range handling in MG mode."""

import numpy as np
import openmc
import openmc.lib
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


def test_interpolation_at_highest_temperature(run_in_tmpdir):
    # A temperature equal to the highest loaded one uses that data exactly
    write_library([293.0, 303.0, 313.0], 'three.h5')
    write_library([313.0], 'exact.h5')
    interpolated = keff(sphere_model(
        'three.h5', 313.0, {'method': 'interpolation'}, unreachable_T=296.0))
    exact = keff(sphere_model('exact.h5', 313.0, {'method': 'nearest'}))
    assert interpolated == pytest.approx(exact, rel=1e-8)


def test_set_temperature_within_range(run_in_tmpdir):
    # With a temperature range, a cell temperature changed through the C API
    # must use data at the new temperature (openmc-dev/openmc#2296)
    temperatures = [float(T) for T in range(293, 314)]
    write_library(temperatures, 'lib.h5')
    temp_settings = {'method': 'interpolation', 'range': (293.0, 313.0)}

    reference = keff(sphere_model('lib.h5', 296.0, temp_settings))

    model = sphere_model('lib.h5', 303.0, temp_settings)
    model.export_to_model_xml()
    openmc.lib.init(output=False)
    try:
        fuel = model.geometry.get_all_material_cells()
        cell = openmc.lib.cells[min(fuel)]
        cell.set_temperature(296.0)
        openmc.lib.run(output=False)
        k = openmc.lib.keff()[0]
    finally:
        openmc.lib.finalize()
    assert k == pytest.approx(reference, rel=1e-8)


def test_set_temperature_outside_loaded_data(run_in_tmpdir):
    # Without a range only the temperatures that bound the model's are
    # loaded, so a temperature outside them must be refused rather than
    # silently using data at another temperature
    temperatures = [float(T) for T in range(293, 314)]
    write_library(temperatures, 'lib.h5')
    model = sphere_model('lib.h5', 296.0, {'method': 'interpolation'})
    model.export_to_model_xml()
    openmc.lib.init(output=False)
    try:
        fuel = model.geometry.get_all_material_cells()
        cell = openmc.lib.cells[min(fuel)]
        # 296 K and 297 K are loaded; allow for the default 10 K tolerance
        with pytest.raises(openmc.exceptions.OpenMCError,
                           match='above maximum temperature'):
            cell.set_temperature(310.0)
    finally:
        openmc.lib.finalize()
