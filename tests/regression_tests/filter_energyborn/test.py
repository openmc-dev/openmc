"""Transport regression test for the EnergyBornFilter."""

from numpy.testing import assert_allclose
import numpy as np
import openmc
import pytest

from tests.testing_harness import PyAPITestHarness


# Put the 14 MeV source energy in its own bin. The lower bin captures particles
# whose current energy has fallen below 13.9 MeV after scattering or reactions.
ENERGY_BINS = [0.0, 13.9e6, 14.1e6, 20.0e6]
SOURCE_ENERGY = 14.0e6

RTOL = 1.0e-6
ATOL = 0.0


@pytest.fixture
def model():
    """Fixed-source Pb-208 sphere with energy and birth-energy tallies."""
    openmc.reset_auto_ids()
    model = openmc.Model()

    # Pb-208 has a useful (n,2n) production cross section at 14 MeV.
    lead = openmc.Material(name="Pb-208")
    lead.add_nuclide("Pb208", 1.0)
    lead.set_density("g/cm3", 11.34)
    model.materials = openmc.Materials([lead])

    # A sufficiently large sphere gives source and secondary neutrons material
    # to scatter before leaking from the problem.
    sphere = openmc.Sphere(r=20.0, boundary_type="vacuum")
    cell = openmc.Cell(fill=lead, region=-sphere)
    model.geometry = openmc.Geometry([cell])

    model.settings.run_mode = "fixed source"
    model.settings.batches = 10
    model.settings.particles = 5000
    model.settings.seed = 12345
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((0.0, 0.0, 0.0)),
        energy=openmc.stats.Discrete(x=[SOURCE_ENERGY], p=[1.0]),
    )

    current_filter = openmc.EnergyFilter(ENERGY_BINS)
    birth_filter = openmc.EnergyBornFilter(ENERGY_BINS)

    # Current-energy marginal.
    current_tally = openmc.Tally(name="current-energy-flux")
    current_tally.filters = [current_filter]
    current_tally.scores = ["flux"]
    current_tally.estimator = "tracklength"

    # Birth-energy marginal.
    birth_tally = openmc.Tally(name="birth-energy-flux")
    birth_tally.filters = [birth_filter]
    birth_tally.scores = ["flux"]
    birth_tally.estimator = "tracklength"

    # Joint distribution: axis 0 is current energy, axis 1 is birth energy.
    joint_tally = openmc.Tally(name="current-vs-birth-energy-flux")
    joint_tally.filters = [current_filter, birth_filter]
    joint_tally.scores = ["flux"]
    joint_tally.estimator = "tracklength"

    # Unfiltered flux provides a reference for the sum over both energy axes.
    total_tally = openmc.Tally(name="total-flux")
    total_tally.scores = ["flux"]
    total_tally.estimator = "tracklength"

    # Verify that the calculation actually samples Pb-208 (n,2n) reactions.
    n2n_tally = openmc.Tally(name="pb208-n2n-rate")
    n2n_tally.scores = ["(n,2n)"]
    n2n_tally.estimator = "analog"

    model.tallies = [
        current_tally, birth_tally, joint_tally, total_tally, n2n_tally
    ]
    return model


class EnergyBornTest(PyAPITestHarness):

    def _compare_results(self):
        """Check preservation of birth energy and tally consistency."""

        with openmc.StatePoint(self.statepoint_name) as sp:
            current = sp.get_tally(name="current-energy-flux").mean.ravel()
            birth = sp.get_tally(name="birth-energy-flux").mean.ravel()
            joint = sp.get_tally(
                name="current-vs-birth-energy-flux"
            ).mean.ravel().reshape((len(ENERGY_BINS) - 1, -1))
            total = sp.get_tally(name="total-flux").mean.sum()
            n2n = sp.get_tally(name="pb208-n2n-rate").mean.sum()

            # Confirm the Pb-208 (n,2n) channel was sampled.
            assert n2n > 0.0

            # Confirm particles contribute below the original source energy.
            assert current[0] > 0.0

            # Confirm lower current energy is paired with the original
            # 14 MeV birth-energy group.
            assert joint[0, 1] > 0.0

            # All particles should retain their original 14 MeV birth energy
            assert birth[1] > 0.0
            np.testing.assert_array_equal(birth[[0, 2]], 0.0)

            # Joint tally must reduce to the corresponding marginals.
            assert_allclose(joint.sum(axis=1), current, rtol=RTOL, atol=ATOL)
            assert_allclose(joint.sum(axis=0), birth, rtol=RTOL, atol=ATOL)
            assert_allclose(joint.sum(), total, rtol=RTOL, atol=ATOL)

        super()._compare_results()


def test_filter_energyborn(model):
    harness = EnergyBornTest("statepoint.10.h5", model)
    harness.main()
