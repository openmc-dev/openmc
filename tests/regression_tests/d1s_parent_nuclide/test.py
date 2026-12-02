from pathlib import Path

import numpy as np
import pytest

import openmc
from openmc.deplete import d1s

from tests.regression_tests import config


CHAIN_PATH = Path(__file__).resolve().parents[2] / 'chain_ni.xml'


@pytest.mark.parametrize('use_weight_windows', [False, True],
                         ids=['no_weight_windows', 'weight_windows'])
def test_parent_nuclide_kept_by_photon_descendants(tmp_path, use_weight_windows):
    """All decay-photon descendants contribute to the parent-filtered tally."""
    mat = openmc.Material()
    mat.add_element('Ni', 1.0)
    mat.set_density('g/cm3', 8.9)
    sphere = openmc.Sphere(r=10.0, boundary_type='vacuum')
    cell = openmc.Cell(fill=mat, region=-sphere)
    model = openmc.Model()
    model.geometry = openmc.Geometry([cell])
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 3
    model.settings.particles = 200
    model.settings.photon_transport = True
    model.settings.use_decay_photons = True
    model.settings.source = openmc.IndependentSource(
        energy=openmc.stats.Discrete([14.1e6], [1.0]))

    nuclides = d1s.get_radionuclides(model, CHAIN_PATH)
    photon = openmc.ParticleFilter('photon')
    all_photons = openmc.Tally()
    all_photons.filters = [photon]
    all_photons.scores = ['flux', 'heating']
    by_parent = openmc.Tally()
    by_parent.filters = [photon, openmc.ParentNuclideFilter(nuclides)]
    by_parent.scores = ['flux', 'heating']
    model.tallies = [all_photons, by_parent]

    if use_weight_windows:
        # Use low photon weight-window bounds to exercise splitting.
        mesh = openmc.RegularMesh()
        mesh.lower_left = (-10.0, -10.0, -10.0)
        mesh.upper_right = (10.0, 10.0, 10.0)
        mesh.dimension = (1, 1, 1)
        model.settings.weight_windows = [openmc.WeightWindows(
            mesh, lower_ww_bounds=[1.0e-4], upper_bound_ratio=5.0,
            particle_type='photon', max_split=10)]

    mpi_args = ([config['mpiexec'], '-n', config['mpi_np']]
                if config['mpi'] else None)
    with openmc.config.patch('chain_file', CHAIN_PATH):
        statepoint = model.run(cwd=tmp_path, openmc_exec=config['exe'],
                               mpi_args=mpi_args, event_based=config['event'])

    with openmc.StatePoint(statepoint) as sp:
        total = sp.tallies[all_photons.id].mean.ravel()
        by_nuclide = sp.tallies[by_parent.id].mean

    assert np.all(total > 0.0)
    assert by_nuclide.sum(axis=0).ravel() == pytest.approx(total, rel=1e-10)
