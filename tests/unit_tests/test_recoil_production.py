"""Physics checks on recoil (primary knock-on atom) production."""

from pathlib import Path
import shutil

import h5py
import numpy as np
import pytest

import openmc


def _one_collision_model(nuclide, energy, products, e_bins, mts=None,
                         recoil=None, particles=20000, density=5.0,
                         cross_sections=None):
    """Thin monoenergetic target so that scored collisions are first ones."""
    mat = openmc.Material()
    mat.add_nuclide(nuclide, 1.0)
    mat.set_density('g/cm3', density)
    sph = openmc.Sphere(r=0.4, boundary_type='vacuum')
    cell = openmc.Cell(fill=mat, region=-sph)

    settings = openmc.Settings()
    settings.run_mode = 'fixed source'
    settings.particles = particles
    settings.batches = 2
    settings.survival_biasing = False
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(),
        energy=openmc.stats.Discrete([energy], [1.0]),
    )
    # Kill anything that lost energy so only first collisions contribute
    settings.cutoff = {'energy_neutron': 0.999 * energy}
    settings.recoil_production = True
    if recoil is not None:
        settings.recoil = recoil

    tally = openmc.Tally(name='recoil')
    tally.filters = [openmc.ParticleProductionFilter(products, e_bins)]
    if mts is not None:
        tally.filters.insert(0, openmc.ReactionFilter(mts))
    tally.scores = ['events']

    model = openmc.Model(openmc.Geometry([cell]), [mat], settings,
                         openmc.Tallies([tally]))
    if cross_sections is not None:
        model.materials.cross_sections = cross_sections
    return model


def _run(model):
    with openmc.StatePoint(model.run(output=False)) as sp:
        return sp.get_tally(name='recoil').mean.copy()


def _patched_library(nuclide, edit):
    """Copy a nuclide's HDF5 data, apply edit() to its group, and register it."""
    source = openmc.data.DataLibrary.from_xml().get_by_material(nuclide)['path']
    path = Path(f'{nuclide}.h5').resolve()
    shutil.copy2(source, path)
    with h5py.File(path, 'r+') as handle:
        edit(handle[nuclide])
    library = openmc.data.DataLibrary()
    library.register_file(path)
    library.export_to_xml('cross_sections.xml')
    return Path('cross_sections.xml').resolve()


def _mean_energies(spectra, e_bins):
    midpoint = 0.5 * (e_bins[1:] + e_bins[:-1])
    return spectra @ midpoint / spectra.sum(axis=1)


def _incident_neutron(nuclide):
    path = openmc.data.DataLibrary.from_xml().get_by_material(nuclide)['path']
    return openmc.data.IncidentNeutron.from_hdf5(path)


# ---------------------------------------------------------------------------
# Kinematics
# ---------------------------------------------------------------------------

def test_elastic_recoil_endpoint(run_in_tmpdir):
    """Elastic recoil must not exceed 4A/(A+1)^2 E and must reach most of it."""
    energy = 2.0e6
    e_bins = np.logspace(0, np.log10(0.5e6), 201)
    model = _one_collision_model('Fe56', energy, ['Fe56'], e_bins,
                                 mts=['(n,elastic)'])
    mean = _run(model).ravel()

    awr = _incident_neutron('Fe56').atomic_weight_ratio
    e_max = 4.0 * awr / (awr + 1.0)**2 * energy
    nz = np.nonzero(mean)[0]
    assert nz.size > 0
    assert e_bins[nz[-1]] <= e_max * 1.02
    assert e_bins[nz[-1] + 1] > 0.5 * e_max


def test_isotropic_lab_scatter_updates_recoil(run_in_tmpdir):
    """Isotropic-in-lab scattering must override direction before recoil balance."""
    energy = 14.0e6
    e_bins = np.linspace(0.0, 1.5e6, 301)

    aniso = _one_collision_model('Fe56', energy, ['Fe56'], e_bins,
                                 mts=['(n,elastic)'], density=7.874)
    mean_aniso = _mean_energies(_run(aniso).reshape(1, -1), e_bins).item()

    iso = _one_collision_model('Fe56', energy, ['Fe56'], e_bins,
                               mts=['(n,elastic)'], density=7.874)
    iso.materials[0].isotropic = ['Fe56']
    mean_iso = _mean_energies(_run(iso).reshape(1, -1), e_bins).item()

    # Forward-peaked 14 MeV Fe56 elastic recoil averages ~90 keV; isotropic in
    # lab averages ~(E_in + E_out)/A ~ 500 keV.
    assert mean_aniso < 150.0e3
    assert mean_iso > 400.0e3


def test_capture_recoil_scale(run_in_tmpdir):
    """Thermal capture recoil is set by the photon kick, not by E_in."""
    e_bins = np.logspace(0, 4, 121)
    model = _one_collision_model('Fe56', 0.0253, ['Fe57'], e_bins,
                                 mts=['(n,gamma)'], density=7.874)
    mean = _run(model).ravel()
    assert mean.sum() > 0
    # A single 7.6 MeV photon gives E_R = E_g^2 / (2 M c^2) ~ 550 eV; the
    # cascade divides the energy among several photons.
    assert 20.0 < _mean_energies(mean[None], e_bins).item() < 1000.0


@pytest.mark.parametrize('nuclide,mt,products,density,tolerance', [
    ('B10', 800, ['He4', 'Li7'], 2.34, 500.),
    ('Li6', 105, ['H3', 'He4'], 0.534, 5000.),
])
def test_two_body_energy_closure(run_in_tmpdir, nuclide, mt, products,
                                 density, tolerance):
    """Both products of a two-body channel share exactly E + Q."""
    energy = 2.0e6
    budget = energy + _incident_neutron(nuclide)[mt].q_reaction
    e_bins = np.linspace(0.0, budget * 1.001, 20001)
    model = _one_collision_model(nuclide, energy, products, e_bins, mts=[mt],
                                 particles=50000, density=density)
    spectra = _run(model).reshape(2, -1)
    assert np.all(spectra.sum(axis=1) > 0.0)
    # Tolerance allows for histogram resolution and evaluated/AME masses
    assert abs(_mean_energies(spectra, e_bins).sum() - budget) < tolerance


def test_elastic_h1_recoil_uses_proton_pdg(run_in_tmpdir):
    """Free-atom H1 elastic recoils must match ParticleProductionFilter(['H1'])."""
    energy = 1.0e6
    e_bins = np.logspace(0, np.log10(energy * 1.05), 101)
    model = _one_collision_model('H1', energy, ['H1'], e_bins,
                                 mts=['(n,elastic)'], density=0.1)
    mean = _run(model).ravel()
    assert mean.sum() > 0.0
    # Equal-mass elastic scattering gives a uniform recoil spectrum on [0, E_in]
    assert _mean_energies(mean[None], e_bins).item() == pytest.approx(
        0.5 * energy, rel=0.05)


def test_metastable_elastic_and_inelastic_share_ground_state_species(
        run_in_tmpdir):
    """Elastic and inelastic recoils on an isomer both omit isomeric state."""
    def edit(group):
        group.attrs['metastable'] = 1

    model = _one_collision_model(
        'Fe56', 5.0e6, ['Fe56', 'Fe56_m1'], [0.0, 10.0e6],
        mts=['(n,elastic)', 51], density=7.874,
        cross_sections=_patched_library('Fe56', edit))
    # shape: (2 reactions, 2 products, 1 energy bin)
    counts = _run(model).reshape(2, 2)
    assert counts[0, 0] > 0.0 and counts[0, 1] == 0.0
    assert counts[1, 0] > 0.0 and counts[1, 1] == 0.0


def test_bound_thermal_scattering_is_outside_scope(run_in_tmpdir):
    """An S(alpha,beta) event must not be reported as a free-atom PKA."""
    free_model = _one_collision_model('H1', 0.0253, ['H1'], [0.0, 1.0],
                                      density=1.0)
    assert _run(free_model).sum() > 0.0

    bound_model = _one_collision_model('H1', 0.0253, ['H1'], [0.0, 1.0],
                                       density=1.0)
    bound_model.materials[0].add_s_alpha_beta('c_H_in_H2O')
    assert _run(bound_model).sum() == 0.0


# ---------------------------------------------------------------------------
# Settings and absorption treatment
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('recoil,ion_banked', [
    ({}, True),
    ({'emitted_ions': False}, False),
    ({'light_ion_model': 'none'}, False),
])
def test_light_ion_options(run_in_tmpdir, recoil, ion_banked):
    """The light ion is banked only when modeled and requested."""
    e_bins = np.logspace(0, np.log10(2.0e7), 101)
    model = _one_collision_model('Fe56', 14.0e6, ['H1', 'Mn56'], e_bins,
                                 mts=['(n,p)'], recoil=recoil,
                                 particles=50000, density=7.874)
    proton, residual = _run(model).reshape(2, -1).sum(axis=1)
    assert residual > 0.0
    assert (proton > 0.0) == ion_banked


def test_analog_and_survival_biased_production_agree(run_in_tmpdir):
    """Survival biasing gives a capture recoil the capture share of weight.

    No ReactionFilter is used because, under survival biasing, event_mt reports
    the scattering reaction that follows the implicit absorption.
    """
    def rate(survival):
        model = _one_collision_model('U235', 0.0253, ['U236'], [0.0, 1.0e6],
                                     particles=60000, density=18.0)
        model.settings.survival_biasing = survival
        model.settings.create_fission_neutrons = False
        return _run(model).sum()

    analog = rate(False)
    biased = rate(True)
    assert analog > 0.0 and biased > 0.0
    assert biased == pytest.approx(analog, rel=0.1)


def test_survival_biasing_reaction_filter_warns(run_in_tmpdir, capfd):
    """Combining survival biasing, recoil production, ReactionFilter, and
    ParticleProductionFilter must emit an initialization warning."""
    model = _one_collision_model('Fe56', 0.0253, ['Fe57'], [0.0, 1.0e6],
                                 mts=['(n,gamma)'], particles=10)
    model.settings.survival_biasing = True
    model.run(output=True)
    out = capfd.readouterr().out
    assert 'ReactionFilter and ParticleProductionFilter' in out


# ---------------------------------------------------------------------------
# Nuclear data metadata
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('lr,recoil,expected', [
    (None, {}, (False, False, True)),
    (33, {}, (True, True, False)),
    (33, {'emitted_ions': False}, (False, True, False)),
    (33, {'light_ion_model': 'none'}, (False, False, False)),
    (99, {}, (False, False, False)),
])
def test_residual_breakup(run_in_tmpdir, lr, recoil, expected):
    """Li-7 levels that break up produce a triton and an alpha particle.

    Expected values give whether H3, He4, and Li7 are produced. An absent LR
    flag leaves the residual intact; an unsupported one produces nothing.
    """
    def edit(group):
        attrs = group['reactions/reaction_052'].attrs
        if lr is not None:
            attrs['breakup_flag'] = lr
        elif 'breakup_flag' in attrs:
            del attrs['breakup_flag']

    model = _one_collision_model(
        'Li7', 5.e6, ['H3', 'He4', 'Li7'], [0., 10.e6], mts=[52],
        recoil=recoil, cross_sections=_patched_library('Li7', edit))
    produced = _run(model).ravel()
    assert tuple(produced > 0) == expected


def test_breakup_energy_closure(run_in_tmpdir):
    """The neutron and both breakup daughters share the incident energy."""
    def edit(group):
        reaction = group['reactions/reaction_091']
        reaction.attrs['breakup_flag'] = 22
        # A zero Q isolates the breakup kinematics from mass-table values
        reaction.attrs['q_mass_difference'] = 0.
        for key in list(reaction):
            if key.startswith('product_') and key != 'product_0':
                del reaction[key]

    bins = np.linspace(0., 14.e6, 2801)
    model = _one_collision_model(
        'Fe56', 14.e6, ['He4', 'Cr52'], bins, mts=[91],
        cross_sections=_patched_library('Fe56', edit))
    neutron = openmc.Tally(name='neutron')
    neutron.filters = [openmc.ReactionFilter([91]),
                       openmc.EnergyoutFilter(bins)]
    neutron.scores = ['scatter']
    model.tallies.append(neutron)
    with openmc.StatePoint(model.run(output=False)) as sp:
        daughters = sp.get_tally(name='recoil').mean.reshape(2, -1)
        outgoing = sp.get_tally(name='neutron').mean.reshape(1, -1)

    counts = daughters.sum(axis=1)
    assert counts[0] > 0
    assert counts[0] == pytest.approx(counts[1])
    assert counts[0] == pytest.approx(outgoing.sum())
    total = (_mean_energies(daughters, bins).sum() +
             _mean_energies(outgoing, bins).item())
    # Half a bin of histogram error for each of the three means
    assert total == pytest.approx(14.e6, abs=1.5 * (bins[1] - bins[0]))


@pytest.mark.parametrize('group,key,value', [
    ('Li7', 'excitation_energy', -1.),
    ('Li7', 'excitation_energy', float('nan')),
    ('Li7/reactions/reaction_052', 'breakup_flag', -2),
    ('Li7/reactions/reaction_052', 'q_mass_difference', float('inf'))])
def test_invalid_recoil_metadata(run_in_tmpdir, group, key, value):
    def edit(handle):
        handle.file[group].attrs[key] = value

    model = _one_collision_model('Li7', 5.e6, ['Li7'], [0., 10.e6],
                                 particles=1,
                                 cross_sections=_patched_library('Li7', edit))
    with pytest.raises(RuntimeError, match='Invalid'):
        model.run(output=False)


def test_reaction_q_selection(run_in_tmpdir):
    """Evaluated QM sets the energy budget; target excitation is added only
    to a mass-derived Q."""
    def spectrum(qm, excitation):
        def edit(group):
            group.attrs['excitation_energy'] = excitation
            attrs = group['reactions/reaction_016'].attrs
            if qm is None:
                if 'q_mass_difference' in attrs:
                    del attrs['q_mass_difference']
            else:
                attrs['q_mass_difference'] = qm
        model = _one_collision_model(
            'Fe56', 14.e6, ['Fe55'], np.geomspace(1., 30.e6, 301),
            mts=[16], cross_sections=_patched_library('Fe56', edit))
        return _run(model)

    mass_ground = spectrum(None, 0.)
    mass_excited = spectrum(None, 2.e6)
    evaluated_ground = spectrum(-11.e6, 0.)
    evaluated_excited = spectrum(-11.e6, 2.e6)
    closed = spectrum(-100.e6, 0.)

    assert mass_ground.sum() > 0 and evaluated_ground.sum() > 0
    assert not np.array_equal(mass_ground, mass_excited)
    np.testing.assert_array_equal(evaluated_ground, evaluated_excited)
    # A QM that closes the channel must not fall back to the mass table
    assert closed.sum() == 0


@pytest.mark.parametrize('minimum', [None, 8.e6])
def test_continuum_minimum_excitation(run_in_tmpdir, minimum):
    """A continuum charged-particle channel leaves the residual above
    its last discrete level, E*_min = QM - QI."""
    def edit(group):
        reactions = group['reactions']
        reactions.move('reaction_103', 'reaction_649')
        attrs = reactions['reaction_649'].attrs
        attrs['mt'] = 649
        if minimum is not None:
            qi = attrs.get('q_reaction', attrs.get('Q_value'))
            attrs['q_mass_difference'] = qi
            attrs['q_reaction'] = qi - minimum
        elif 'q_mass_difference' in attrs:
            del attrs['q_mass_difference']

    # With an 8 MeV minimum excitation at 14 MeV, the proton stays below
    # 4 MeV even after the laboratory boost.
    model = _one_collision_model(
        'Fe56', 14.e6, ['H1'], [0., 4.e6, 20.e6], mts=[649],
        particles=50000, cross_sections=_patched_library('Fe56', edit))
    low, high = _run(model).ravel()
    assert low > 0
    assert (high > 0) == (minimum is None)
