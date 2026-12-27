import numpy as np
import openmc
import pytest

from tests.testing_harness import PyAPITestHarness


REACTIONS = ['(n,elastic)', 51, 91, '(n,2n)', '(n,gamma)', '(n,p)', '(n,a)',
             'fission']
PRODUCTS = ['Fe56', 'Fe55', 'Fe57', 'Mn56', 'Cr53', 'U236', 'H1', 'He4']


@pytest.fixture
def model():
    openmc.reset_auto_ids()
    model = openmc.Model()

    material = openmc.Material()
    material.add_nuclide('Fe56', 0.9)
    material.add_nuclide('U235', 0.1)
    material.set_density('g/cm3', 10.0)
    model.materials.append(material)

    sphere = openmc.Sphere(r=2.0, boundary_type='vacuum')
    model.geometry = openmc.Geometry([openmc.Cell(fill=material, region=-sphere)])

    # Source energies span thermal capture, the windowed multipole resolved
    # range, the unresolved resonance range, and threshold reactions
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 5
    model.settings.particles = 20000
    model.settings.recoil_production = True
    model.settings.temperature = {'multipole': True}
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(),
        energy=openmc.stats.Discrete([0.0253, 1.0e3, 1.0e4, 14.0e6], [0.25]*4),
    )

    rates = openmc.Tally(name='rates')
    rates.nuclides = ['Fe56', 'U235']
    rates.scores = ['(n,2n)', '(n,gamma)']

    production = openmc.Tally(name='production')
    production.filters = [
        openmc.ReactionFilter(REACTIONS),
        openmc.ParticleProductionFilter(PRODUCTS, [0.0, 1.0e3, 1.0e5, 2.0e7]),
    ]
    production.scores = ['events']

    model.tallies = [rates, production]
    return model


def _within(produced, produced_sd, rate, rate_sd):
    """Production matches a reaction rate within statistics or 2%."""
    sd = np.hypot(produced_sd, rate_sd)
    return abs(produced - rate) <= max(5.0*sd, 0.02*rate)


class RecoilProductionHarness(PyAPITestHarness):
    def _get_results(self):
        results = super()._get_results()
        with openmc.StatePoint(self._sp_name) as sp:
            rates = sp.get_tally(name='rates')
            production = sp.get_tally(name='production')

        def rate(nuclide, score):
            kw = dict(nuclides=[nuclide], scores=[score])
            return (rates.get_values(**kw).item(),
                    rates.get_values(value='std_dev', **kw).item())

        def produced(reaction, products):
            mean = production.get_reshaped_data().reshape(
                len(REACTIONS), len(PRODUCTS), -1)
            sd = production.get_reshaped_data(value='std_dev').reshape(
                mean.shape)
            i = REACTIONS.index(reaction)
            j = [PRODUCTS.index(p) for p in products]
            return mean[i, j].sum(), np.sqrt((sd[i, j]**2).sum())

        # Fission fragments are out of scope, so fission produces nothing,
        # and a fission absorption is never relabeled as capture
        assert produced('fission', PRODUCTS)[0] == 0.0

        # Every capture produces its compound nucleus
        fe_gamma, fe_gamma_sd = rate('Fe56', '(n,gamma)')
        u_gamma, u_gamma_sd = rate('U235', '(n,gamma)')
        assert fe_gamma > 0.0 and u_gamma > 0.0
        assert _within(*produced('(n,gamma)', ['Fe57', 'U236']),
                       fe_gamma + u_gamma, np.hypot(fe_gamma_sd, u_gamma_sd))

        # A small fraction of (n,2n) events cannot be completed within the
        # energy budget and produce no residual
        n2n, n2n_sd = rate('Fe56', '(n,2n)')
        fe55, fe55_sd = produced('(n,2n)', ['Fe55'])
        assert n2n > 0.0
        assert fe55 <= n2n + 5.0*np.hypot(fe55_sd, n2n_sd)
        assert _within(fe55, fe55_sd, n2n, n2n_sd)
        return results


def test_recoil_production(model):
    harness = RecoilProductionHarness('statepoint.5.h5', model)
    harness.main()
