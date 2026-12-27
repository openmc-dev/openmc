from random import uniform

import pytest
import openmc


def inf_medium_model(cutoff_energy, source_energy, *,
                     nuclide='Zr90', density=1.0):
    """Infinite medium problem with a monoenergetic photon source"""
    model = openmc.Model()

    m = openmc.Material()
    m.add_nuclide(nuclide, 1.0)
    m.set_density('g/cm3', density)

    sph = openmc.Sphere(r=100.0, boundary_type='reflective')
    cell = openmc.Cell(fill=m, region=-sph)
    model.geometry = openmc.Geometry([cell])

    model.settings.run_mode = 'fixed source'
    model.settings.source = openmc.IndependentSource(
        particle='photon',
        energy=openmc.stats.delta_function(source_energy),
    )
    model.settings.particles = 100
    model.settings.batches = 10
    model.settings.cutoff = {'energy_photon': cutoff_energy}

    tally_flux = openmc.Tally(name='flux')
    tally_flux.filters = [
        openmc.EnergyFilter([0.0, cutoff_energy, source_energy]),
        openmc.ParticleFilter(['photon'])
    ]
    tally_flux.scores = ['flux']
    tally_heating = openmc.Tally(name='heating')
    tally_heating.scores = ['heating']
    model.tallies = openmc.Tallies([tally_flux, tally_heating])

    return model


def test_energy_cutoff(run_in_tmpdir):
    # Pick a random cutoff energy between 1 and 5 keV
    cutoff_energy = uniform(1e3, 5e3)

    # Pick a random source energy some factor higher than cutoff energy
    source_energy = uniform(10, 20) * cutoff_energy

    # Create model and run simulation
    model = inf_medium_model(cutoff_energy, source_energy)
    statepoint_path = model.run()

    # Get resulting flux and heating values
    with openmc.StatePoint(statepoint_path) as sp:
        flux = sp.get_tally(name='flux').mean.ravel()
        heating = sp.get_tally(name='heating').mean.ravel()

    # There should be no flux below the cutoff energy (first bin in the tally)
    assert flux[0] == 0.0
    assert flux[1] > 0.0

    # Despite killing particles below the cutoff, the total heating should be
    # equal to the source energy
    assert heating[0] == pytest.approx(source_energy)


def test_source_below_energy_cutoff(run_in_tmpdir):
    # Source photons born below the energy cutoff should not be transported
    # but should deposit their energy locally, as photons that fall below the
    # cutoff during transport do
    source_energy = 1e3
    cutoff_energy = 2e3
    model = inf_medium_model(cutoff_energy, 2*cutoff_energy)
    model.settings.source = openmc.IndependentSource(
        particle='photon',
        energy=openmc.stats.Discrete([source_energy], [1.0]),
    )
    model.tallies[0].filters = [openmc.ParticleFilter(['photon'])]
    statepoint_path = model.run()

    with openmc.StatePoint(statepoint_path) as sp:
        flux = sp.get_tally(name='flux').mean.ravel()
        heating = sp.get_tally(name='heating').mean.ravel()

    assert flux[0] == 0.0
    assert heating[0] == pytest.approx(source_energy)


def test_positron_cutoff_annihilation(run_in_tmpdir):
    """Positrons below the energy cutoff must still annihilate"""

    def run(positron_cutoff):
        model = inf_medium_model(
            1.0e3, 10.0e6, nuclide='Pb208', density=11.35)
        model.settings.batches = 2
        # With local energy deposition, charged particles produce no
        # bremsstrahlung, so the positron cutoff should have no effect
        model.settings.electron_treatment = 'led'
        if positron_cutoff is not None:
            model.settings.cutoff['energy_positron'] = positron_cutoff

        tally, heating = model.tallies
        tally.filters[0] = openmc.EnergyFilter(
            [0.0, 0.5e6, 0.52e6, 10.0e6])
        model.run(apply_tally_results=True)
        # The reflective medium absorbs all source energy, including the
        # annihilation rest energy, for either positron cutoff.
        assert heating.mean.item() == pytest.approx(10.0e6)
        return tally.mean.ravel()

    # Every positron is below a cutoff above the source energy
    flux_ref = run(None)
    flux_cutoff = run(20.0e6)

    # Annihilation photons contribute to the bin containing 511 keV
    assert flux_ref[1] > 0.0
    assert flux_cutoff == pytest.approx(flux_ref)


@pytest.mark.parametrize('electron_treatment', ['led', 'ttb'])
@pytest.mark.parametrize('shared_secondary', [False, True])
def test_photon_cutoff_heating(run_in_tmpdir, electron_treatment, shared_secondary):
    """Scattered photons below the cutoff deposit their energy locally."""
    source_energy = 1.0e6
    # Stay below the pair-production threshold to isolate the photon cutoff.
    model = inf_medium_model(0.25e6, source_energy)
    model.settings.electron_treatment = electron_treatment
    model.settings.shared_secondary_bank = shared_secondary

    heating = model.tallies[1]
    heating.nuclides = ['total', 'Zr90']
    model.run(apply_tally_results=True)

    # A reflective medium absorbs all source energy. Both total and
    # nuclide-specific heating must include cutoff deposition.
    assert heating.mean.ravel() == pytest.approx([source_energy, source_energy])
