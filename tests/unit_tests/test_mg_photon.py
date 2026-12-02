import numpy as np
import openmc
import openmc.lib
import pytest

from openmc.exceptions import OpenMCError
from tests.mg_photon import (
    ABSORPTION, GROUP_EDGES, NU_SCATTER, TOTAL, check_exact_solution, make_model,
)
from tests.regression_tests import config


def test_mg_photon_survival_biasing(run_in_tmpdir):
    """Survival biasing must leave the exact answers unchanged"""
    model = make_model()
    model.settings.survival_biasing = True
    statepoint = model.run(
        openmc_exec=config['exe'], event_based=config['event'])
    check_exact_solution(statepoint)


def test_mg_photon_nuclide_scatter(run_in_tmpdir):
    """Check that nuclide tallies use the derived multiplicity."""
    model = make_model('derived')
    tally = openmc.Tally(name='nuclide scatter')
    tally.filters = [openmc.EnergyFilter(GROUP_EDGES)]
    tally.nuclides = ['photon', 'total']
    tally.scores = ['scatter']
    model.tallies.append(tally)
    model.run(openmc_exec=config['exe'], event_based=config['event'],
              apply_tally_results=True)
    np.testing.assert_allclose(
        tally.get_values(nuclides=['photon']),
        tally.get_values(nuclides=['total']),
        rtol=1e-5, atol=1e-8, equal_nan=False)


@pytest.mark.parametrize(
    ('particle', 'energy', 'error'),
    [
        ('photon', 3.0e6, 'Source energy above range'),
        ('photon', 500.0, 'outside the MGXS group structure'),
        ('neutron', 1.0e6, 'does not match'),
    ],
)
def test_mg_photon_invalid_source(run_in_tmpdir, particle, energy, error):
    model = make_model()
    source = model.settings.source[0]
    source.particle = particle
    source.energy = openmc.stats.delta_function(energy)
    with pytest.raises(RuntimeError, match=error):
        model.run(openmc_exec=config['exe'])


def test_mg_photon_source_at_upper_edge(run_in_tmpdir):
    model = make_model()
    model.settings.source[0].energy = openmc.stats.delta_function(GROUP_EDGES[-1])
    statepoint = model.run(
        openmc_exec=config['exe'], event_based=config['event'])
    check_exact_solution(statepoint)


def test_mg_photon_pulse_height(run_in_tmpdir):
    model = make_model()
    cells = list(model.geometry.get_all_cells().values())
    tally = openmc.Tally()
    tally.filters = [openmc.CellFilter(cells),
                     openmc.EnergyFilter(GROUP_EDGES)]
    tally.scores = ['pulse-height']
    model.tallies.append(tally)
    with pytest.raises(
        RuntimeError, match='Pulse-height tallies are not supported'
    ):
        model.run(openmc_exec=config['exe'])


def test_mg_photon_production_without_scattering(run_in_tmpdir):
    absorption = ABSORPTION.copy()
    absorption[-1] = TOTAL[-1]
    model = make_model('derived', absorption=absorption)
    with pytest.raises(
        RuntimeError, match='produces photons but has no scattering'
    ):
        model.run(openmc_exec=config['exe'])


def test_mg_photon_scattering_without_production(run_in_tmpdir):
    model = make_model('derived')
    library = openmc.MGXSLibrary.from_hdf5('mgxs.h5')
    xsdata = library.xsdatas[0]
    scatter_matrix = xsdata.scatter_matrix[0].copy()
    scatter_matrix[0] = 0.0
    xsdata.set_scatter_matrix(scatter_matrix)
    library.export_to_hdf5('mgxs.h5')
    with pytest.raises(RuntimeError, match='but no photon production'):
        model.run(openmc_exec=config['exe'])


def _random_ray_model(absorption=ABSORPTION):
    model = make_model('derived', absorption=absorption)
    model.settings.source[0].space = openmc.stats.Point()
    model.settings.random_ray = {
        'distance_inactive': 20.0,
        'distance_active': 100.0,
        'ray_source': openmc.IndependentSource(
            space=openmc.stats.Box((-5.0,) * 3, (5.0,) * 3)),
    }
    model.settings.inactive = 20
    model.settings.batches = 25
    model.settings.particles = 100
    tally = model.tallies[0]
    tally.scores = ['flux']
    model.tallies = [tally]
    return model


def test_mg_photon_random_ray_production_without_scattering(run_in_tmpdir):
    absorption = ABSORPTION.copy()
    absorption[0] = TOTAL[0]
    model = _random_ray_model(absorption)

    model.run(openmc_exec=config['exe'], apply_tally_results=True)

    # The reflective cube has no leakage. Compare with the exact group balance.
    exact = np.linalg.solve(np.diag(TOTAL) - NU_SCATTER.T, [1.0, 0.0, 0.0])
    np.testing.assert_allclose(model.tallies[0].mean.ravel()[::-1], exact, rtol=1e-5)


def test_mg_photon_random_ray_adjoint(run_in_tmpdir):
    model = _random_ray_model()
    model.settings.source = []
    model.settings.random_ray.update(
        adjoint=True,
        adjoint_source=openmc.IndependentSource(
            particle='photon', space=openmc.stats.Point(),
            energy=openmc.stats.delta_function(1.0e4),
        ),
        volume_normalized_flux_tallies=True,
    )
    model.run(openmc_exec=config['exe'], apply_tally_results=True)

    # A source in the lowest group feeds higher groups through the adjoint
    # of the production matrix. Each energy bin is a volume-averaged flux.
    exact = np.linalg.solve(np.diag(TOTAL) - NU_SCATTER, [0.0, 0.0, 1.0])
    np.testing.assert_allclose(model.tallies[0].mean.ravel()[::-1], exact, rtol=1e-5)


def test_mg_photon_fw_cadis(run_in_tmpdir):
    model = _random_ray_model()
    mesh = openmc.RegularMesh.from_domain(model.geometry, (1, 1, 1))
    model.settings.weight_window_generators = openmc.WeightWindowGenerator(
        mesh, energy_bounds=GROUP_EDGES, particle_type='photon',
        method='fw_cadis',
    )
    model.run(openmc_exec=config['exe'])

    windows, = openmc.WeightWindowsList.from_hdf5()
    assert windows.particle_type == openmc.ParticleType.PHOTON

    # The lower bounds are proportional to the inverse adjoint flux.
    forward = np.linalg.solve(np.diag(TOTAL) - NU_SCATTER.T, [1.0, 0.0, 0.0])
    adjoint = np.linalg.solve(np.diag(TOTAL) - NU_SCATTER, 1.0 / forward)
    expected = 0.5 * adjoint.min() / adjoint
    np.testing.assert_allclose(windows.lower_ww_bounds.ravel()[::-1], expected,
                               rtol=1e-5)


def test_mg_photon_fw_cadis_particle_mismatch(run_in_tmpdir):
    model = _random_ray_model()
    mesh = openmc.RegularMesh.from_domain(model.geometry, (1, 1, 1))
    model.settings.weight_window_generators = openmc.WeightWindowGenerator(
        mesh, method='fw_cadis',
    )
    with pytest.raises(RuntimeError, match='Weight window generator particle type'):
        model.run(openmc_exec=config['exe'])


def test_mg_photon_material_updates(run_in_tmpdir, mpi_intracomm):
    model = make_model()
    model.export_to_model_xml()
    with openmc.lib.run_in_memory(intracomm=mpi_intracomm):
        material = openmc.lib.materials[model.materials[0].id]
        with pytest.raises(OpenMCError, match='not supported in multigroup'):
            material.add_nuclide('photon', 1.0)
        with pytest.raises(OpenMCError, match='not supported in multigroup'):
            material.set_density(2.0)
        openmc.lib.export_properties('properties.h5')
        with pytest.raises(OpenMCError, match='not supported in multigroup'):
            openmc.lib.import_properties('properties.h5')
