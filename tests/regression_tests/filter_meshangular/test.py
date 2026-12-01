"""Regression test for MeshAngularFilter in Monte Carlo mode, on the multigroup
three-region cube example run as a Monte Carlo problem.

"""

import os

import openmc
from openmc.examples import random_ray_three_region_cube
import pytest

from tests.testing_harness import PyAPITestHarness


class MeshAngularTestHarness(PyAPITestHarness):
    def _get_results(self):
        """Digest the tally results, followed by the filter bin layout that
        Tally.get_pandas_dataframe reports for each angular tally."""
        outstr = super()._get_results()
        with openmc.StatePoint(self._sp_name) as sp:
            for tally in sp.tallies.values():
                if tally.contains_filter(openmc.MeshAngularFilter):
                    df = tally.get_pandas_dataframe()
                    columns = [c for c in df.columns
                               if isinstance(c, tuple) and c[0].startswith('mesh')]
                    outstr += f'tally {tally.id} bins:\n'
                    outstr += df[columns].to_string(index=False) + '\n'
        return outstr

    def _cleanup(self):
        super()._cleanup()
        if os.path.exists('mgxs.h5'):
            os.remove('mgxs.h5')


@pytest.fixture
def model():
    openmc.reset_auto_ids()
    model = random_ray_three_region_cube()

    # Run the example as a Monte Carlo problem
    model.settings.random_ray = {}
    model.settings.inactive = 0
    model.settings.batches = 5
    model.settings.particles = 1000
    model.settings.source[0].space = openmc.stats.Box(
        (0.0, 0.0, 0.0), (5.0, 5.0, 5.0))

    angular_mesh = openmc.UnitSpherePointset(
        openmc.model.icosphere_sn(1), name='icosphere')

    spatial_mesh = openmc.RegularMesh()
    spatial_mesh.dimension = (3, 3, 3)
    spatial_mesh.lower_left = (0.0, 0.0, 0.0)
    spatial_mesh.upper_right = (30.0, 30.0, 30.0)

    absorber = model.geometry.get_materials_by_name('absorber')[0]
    void = model.geometry.get_materials_by_name('void')[0]

    tallies = []

    # Filter sequence: MeshAngular alone; combined with spatial & energy
    # filters; MeshAngular filter rotated & combined with material filter

    for estimator in ('tracklength', 'collision'):
        tally = openmc.Tally(name=f'angular {estimator}')
        tally.filters = [openmc.MeshAngularFilter(angular_mesh)]
        tally.scores = ['flux']
        tally.estimator = estimator
        tallies.append(tally)

    tally = openmc.Tally(name='mesh energy angular')
    tally.filters = [
        openmc.MeshFilter(spatial_mesh),
        openmc.EnergyFilter([1.0e-5, 20.0e6]),
        openmc.MeshAngularFilter(angular_mesh),
    ]
    tally.scores = ['flux']
    tallies.append(tally)

    rotated = openmc.MeshAngularFilter(angular_mesh)
    rotated.rotation = (30.0, 45.0, 60.0)
    tally = openmc.Tally(name='material rotated angular')
    tally.filters = [openmc.MaterialFilter([absorber, void]), rotated]
    tally.scores = ['flux']
    tallies.append(tally)

    model.tallies = tallies
    return model


def test_filter_meshangular(model):
    harness = MeshAngularTestHarness('statepoint.5.h5', model)
    harness.main()
