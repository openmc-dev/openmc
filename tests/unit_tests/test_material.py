from collections import defaultdict
from pathlib import Path
import pickle
import warnings

import pytest

import numpy as np

import openmc
from openmc.data import decay_photon_energy
from openmc.deplete import Chain, Nuclide
import openmc.examples
import openmc.model
import openmc.stats


def test_attributes(uo2):
    assert uo2.name == 'UO2'
    assert uo2.id == 100
    assert uo2.depletable


def test_add_nuclide():
    """Test adding nuclides."""
    m = openmc.Material()
    m.add_nuclide('U235', 1.0)
    with pytest.raises(TypeError):
        m.add_nuclide('H1', '1.0')
    with pytest.raises(TypeError):
        m.add_nuclide(1.0, 'H1')
    with pytest.raises(ValueError):
        m.add_nuclide('H1', 1.0, 'oa')

def test_add_components():
    """Test adding multipe elements or nuclides at once"""
    m = openmc.Material()
    components = {'H1': 2.0,
                  'O16': 1.0,
                  'Zr': 1.0,
                  'O': 1.0,
                  'Ag110_m1': 1.0,
                  'U': {'percent': 1.0,
                        'enrichment': 4.5},
                  'Li': {'percent': 1.0,
                         'enrichment': 60.0,
                         'enrichment_target': 'Li7'},
                  'H': {'percent': 1.0,
                        'enrichment': 50.0,
                        'enrichment_target': 'H2',
                        'enrichment_type': 'wo'}}
    m.add_components(components)
    with pytest.raises(ValueError):
        m.add_components({'U': {'percent': 1.0,
                                'enrichment': 100.0}})
    with pytest.raises(ValueError):
        m.add_components({'Pu': {'percent': 1.0,
                                 'enrichment': 3.0}})
    with pytest.raises(ValueError):
        m.add_components({'U': {'percent': 1.0,
                                'enrichment': 70.0,
                                'enrichment_target':'U235'}})
    with pytest.raises(ValueError):
        m.add_components({'He': {'percent': 1.0,
                                 'enrichment': 17.0,
                                 'enrichment_target': 'He6'}})
    with pytest.raises(ValueError):
        m.add_components({'li': 1.0})  # should fail as 1st char is lowercase
    with pytest.raises(ValueError):
        m.add_components({'LI': 1.0})  # should fail as 2nd char is uppercase
    with pytest.raises(ValueError):
        m.add_components({'Xx': 1.0})  # should fail as Xx is not an element
    with pytest.raises(ValueError):
        m.add_components({'n': 1.0})  # check to avoid n for neutron being accepted
    with pytest.raises(TypeError):
        m.add_components({'H1': '1.0'})
    with pytest.raises(TypeError):
        m.add_components({1.0: 'H1'}, percent_type = 'wo')
    with pytest.raises(ValueError):
        m.add_components({'H1': 1.0}, percent_type = 'oa')


def test_id():
    openmc.Material(material_id=0)
    with pytest.raises(ValueError):
        openmc.Material(material_id=-1)


def test_nuclides_to_ignore(run_in_tmpdir):
    """Test nuclides_to_ignore when exporting a material to XML"""
    m = openmc.Material()
    m.add_nuclide('U235', 1.0)
    m.add_nuclide('H1', 1.0)
    m.add_nuclide('O16', 1.0)

    mats = openmc.Materials([m])
    mats.export_to_xml(nuclides_to_ignore=['H1'])

    test_mats = openmc.Materials.from_xml()
    assert 'H1' not in test_mats[0].get_nuclides()

def test_remove_nuclide():
    """Test removing nuclides."""
    m = openmc.Material()
    for nuc, percent in [('H1', 1.0), ('H2', 1.0), ('H1', 2.0), ('H2', 2.0)]:
        m.add_nuclide(nuc, percent)
    m.remove_nuclide('H1')
    assert len(m.nuclides) == 2
    assert all(nuc.name == 'H2' for nuc in m.nuclides)
    assert m.nuclides[0].percent == 1.0
    assert m.nuclides[1].percent == 2.0


def test_remove_elements():
    """Test removing elements."""
    m = openmc.Material()
    for elem, percent in [('Li', 1.0), ('Be', 1.0)]:
        m.add_element(elem, percent)
    m.remove_element('Li')
    assert len(m.nuclides) == 1
    assert m.nuclides[0].name == 'Be9'
    assert m.nuclides[0].percent == 1.0


def test_add_element():
    """Test adding elements."""
    m = openmc.Material()
    m.add_element('Zr', 1.0)
    m.add_element('U', 1.0, enrichment=4.5)
    m.add_element('Li', 1.0, enrichment=60.0, enrichment_target='Li7')
    m.add_element('H', 1.0, enrichment=50.0, enrichment_target='H2',
                  enrichment_type='wo')
    with pytest.raises(ValueError):
        m.add_element('U', 1.0, enrichment=100.0)
    with pytest.raises(ValueError):
        m.add_element('Pu', 1.0, enrichment=3.0)
    with pytest.raises(ValueError):
        m.add_element('U', 1.0, enrichment=70.0, enrichment_target='U235')
    with pytest.raises(ValueError):
        m.add_element('He', 1.0, enrichment=17.0, enrichment_target='He6')
    with pytest.raises(ValueError):
        m.add_element('li', 1.0)  # should fail as 1st char is lowercase
    with pytest.raises(ValueError):
        m.add_element('LI', 1.0)  # should fail as 2nd char is uppercase
    with pytest.raises(ValueError):
        m.add_element('Xx', 1.0)  # should fail as Xx is not an element
    with pytest.raises(ValueError):
        m.add_element('n', 1.0)  # check to avoid n for neutron being accepted

def test_elements_by_name():
    """Test adding elements by name"""
    m = openmc.Material()
    m.add_element('woLfrAm', 1.0)
    with pytest.raises(ValueError):
        m.add_element('uranum', 1.0)
    m.add_element('uRaNiUm', 1.0)
    m.add_element('Aluminium', 1.0)
    a = openmc.Material()
    b = openmc.Material()
    c = openmc.Material()
    a.add_element('sulfur', 1.0)
    b.add_element('SulPhUR', 1.0)
    c.add_element('S', 1.0)
    assert a._nuclides == b._nuclides
    assert b._nuclides == c._nuclides


def test_add_elements_by_formula():
    """Test adding elements from a formula"""
    # testing the correct nuclides and elements are added to a material
    m = openmc.Material()
    m.add_elements_from_formula('Li4SiO4')
    # checking the ratio of elements is 4:1:4 for Li:Si:O
    elem = defaultdict(float)
    for nuclide, adens in m.get_nuclide_atom_densities().items():
        if nuclide.startswith("Li"):
            elem["Li"] += adens
        if nuclide.startswith("Si"):
            elem["Si"] += adens
        if nuclide.startswith("O"):
            elem["O"] += adens
    total_number_of_atoms = 9
    assert elem["Li"] == pytest.approx(4./total_number_of_atoms)
    assert elem["Si"] == pytest.approx(1./total_number_of_atoms)
    assert elem["O"] == pytest.approx(4/total_number_of_atoms)
    # testing the correct nuclides are added to the Material
    ref_dens = {'Li6': 0.033728, 'Li7': 0.410715,
                'Si28': 0.102477, 'Si29': 0.0052035, 'Si30': 0.0034301,
                'O16': 0.443386, 'O17': 0.000168}
    nuc_dens = m.get_nuclide_atom_densities()
    for nuclide in ref_dens:
        assert nuc_dens[nuclide] == pytest.approx(ref_dens[nuclide], 1e-2)

    # testing the correct nuclides are added to the Material when enriched
    m = openmc.Material()
    m.add_elements_from_formula('Li4SiO4',
                                enrichment=60.,
                                enrichment_target='Li6')
    ref_dens = {'Li6': 0.2666, 'Li7': 0.1777,
                'Si28': 0.102477, 'Si29': 0.0052035, 'Si30': 0.0034301,
                'O16': 0.443386, 'O17': 0.000168}
    nuc_dens = m.get_nuclide_atom_densities()
    for nuclide in ref_dens:
        assert nuc_dens[nuclide] == pytest.approx(ref_dens[nuclide], 1e-2)

    # testing the use of brackets
    m = openmc.Material()
    m.add_elements_from_formula('Mg2(NO3)2')

    # checking the ratio of elements is 2:2:6 for Mg:N:O
    elem = defaultdict(float)
    for nuclide, adens in m.get_nuclide_atom_densities().items():
        if nuclide.startswith("Mg"):
            elem["Mg"] += adens
        if nuclide.startswith("N"):
            elem["N"] += adens
        if nuclide.startswith("O"):
            elem["O"] += adens
    total_number_of_atoms = 10
    assert elem["Mg"] == pytest.approx(2./total_number_of_atoms)
    assert elem["N"] == pytest.approx(2./total_number_of_atoms)
    assert elem["O"] == pytest.approx(6/total_number_of_atoms)

    # testing the correct nuclides are added when brackets are used
    ref_dens = {'Mg24': 0.157902, 'Mg25': 0.02004, 'Mg26': 0.022058,
                'N14': 0.199267, 'N15': 0.000732,
                'O16': 0.599772, 'O17': 0.000227}
    nuc_dens = m.get_nuclide_atom_densities()
    for nuclide in ref_dens:
        assert nuc_dens[nuclide] == pytest.approx(ref_dens[nuclide], 1e-2)

    # testing non integer multiplier results in a value error
    m = openmc.Material()
    with pytest.raises(ValueError):
        m.add_elements_from_formula('Li4.2SiO4')

    # testing lowercase elements results in a value error
    m = openmc.Material()
    with pytest.raises(ValueError):
        m.add_elements_from_formula('li4SiO4')

    # testing lowercase elements results in a value error
    m = openmc.Material()
    with pytest.raises(ValueError):
        m.add_elements_from_formula('Li4Sio4')

    # testing incorrect character in formula results in a value error
    m = openmc.Material()
    with pytest.raises(ValueError):
        m.add_elements_from_formula('Li4$SiO4')

    # testing unequal opening and closing brackets
    m = openmc.Material()
    with pytest.raises(ValueError):
        m.add_elements_from_formula('Fe(H2O)4(OH)2)')


def test_density():
    m = openmc.Material()
    for unit in ['g/cm3', 'g/cc', 'kg/m3', 'atom/b-cm', 'atom/cm3']:
        m.set_density(unit, 1.0)
    with pytest.raises(ValueError):
        m.set_density('g/litre', 1.0)


def test_salphabeta():
    m = openmc.Material()
    m.add_s_alpha_beta('c_H_in_H2O', 0.5)


def test_repr():
    m = openmc.Material()
    m.add_nuclide('Zr90', 1.0)
    m.add_nuclide('H2', 0.5)
    m.add_s_alpha_beta('c_D_in_D2O')
    m.set_density('sum')
    m.temperature = 600.0
    repr(m)


def test_macroscopic(run_in_tmpdir):
    m = openmc.Material(name='UO2')
    m.add_macroscopic('UO2')
    with pytest.raises(ValueError):
        m.add_nuclide('H1', 1.0)
    with pytest.raises(ValueError):
        m.add_element('O', 1.0)
    with pytest.raises(ValueError):
        m.add_macroscopic('Other')

    m2 = openmc.Material()
    m2.add_nuclide('He4', 1.0)
    with pytest.raises(ValueError):
        m2.add_macroscopic('UO2')

    # Make sure we can remove/add macroscopic
    m.remove_macroscopic('UO2')
    m.add_macroscopic('UO2')
    repr(m)

    # Make sure we can export a material with macroscopic data
    mats = openmc.Materials([m])
    mats.export_to_xml()


@pytest.mark.filterwarnings('error::DeprecationWarning')
def test_macroscopic_deprecation():
    name = 'Water (300 K)'
    with pytest.warns(DeprecationWarning, match='Macroscopic.*deprecated'):
        legacy = openmc.Macroscopic(name)

    material = openmc.Material()
    material.add_macroscopic(legacy)
    cloned = material.clone()
    assert cloned.to_xml_element().find('macroscopic').get('name') == name

    restored = pickle.loads(pickle.dumps(legacy))
    assert isinstance(restored, openmc.Macroscopic)
    assert restored.name == name

    with pytest.raises(TypeError):
        openmc.Macroscopic(None)


def test_paths():
    model = openmc.examples.pwr_assembly()
    model.geometry.determine_paths()
    fuel = model.materials[0]
    assert fuel.num_instances == 264
    assert len(fuel.paths) == 264


def test_isotropic():
    m1 = openmc.Material()
    m1.add_nuclide('U235', 1.0)
    m1.add_nuclide('O16', 2.0)
    m1.isotropic = ['O16']
    assert m1.isotropic == ['O16']

    m2 = openmc.Material()
    m2.add_nuclide('H1', 1.0)
    mats = openmc.Materials([m1, m2])
    mats.make_isotropic_in_lab()
    assert m1.isotropic == ['U235', 'O16']
    assert m2.isotropic == ['H1']


def test_get_nuclides():
    mat = openmc.Material()

    mat.add_nuclide('Li6', 1.0)
    assert mat.get_nuclides() == ['Li6']
    assert mat.get_nuclides(element='Li') == ['Li6']
    assert mat.get_nuclides(element='Be') == []

    mat.add_element('Li', 1.0)
    assert mat.get_nuclides() == ['Li6', 'Li7']
    assert mat.get_nuclides(element='Be') == []

    mat.add_element('Be', 1.0)
    assert mat.get_nuclides() == ['Li6', 'Li7', 'Be9']
    assert mat.get_nuclides(element='Be') == ['Be9']


def test_get_elements():
    # test that zero elements exist on creation
    m = openmc.Material()
    assert len(m.get_elements()) == 0

    # test addition of a single element
    m.add_element('Li', 0.2)
    assert m.get_elements() == ["Li"]

    # test that adding the same element
    m.add_element('Li', 0.3)
    assert m.get_elements() == ["Li"]

    # test adding another element
    m.add_element('Si', 0.3)
    assert m.get_elements() == ["Li", "Si"]

    # test adding a third element
    m.add_element('O', 0.4)
    assert m.get_elements() == ["Li", "O", "Si"]
    # test removal of nuclides
    m.remove_nuclide('O16')
    m.remove_nuclide('O17')
    assert m.get_elements() == ["Li", "Si"]


def test_get_nuclide_densities(uo2):
    nucs = uo2.get_nuclide_densities()
    for nuc, density, density_type in nucs.values():
        assert nuc in ('U235', 'O16')
        assert density > 0
        assert density_type in ('ao', 'wo')


def test_get_nuclide_atom_densities(uo2):
    for nuc, density in uo2.get_nuclide_atom_densities().items():
        assert nuc in ('U235', 'O16')
        assert density > 0


def test_get_nuclide_atom_densities_specific(uo2):
    one_nuc = uo2.get_nuclide_atom_densities(nuclide='O16')
    assert list(one_nuc.keys()) == ['O16']
    assert list(one_nuc.values())[0] > 0

    all_nuc = uo2.get_nuclide_atom_densities()
    assert all_nuc['O16'] == one_nuc['O16']


def test_get_element_atom_densities(uo2):
    for element, density in uo2.get_element_atom_densities().items():
        assert element in ('U', 'O')
        assert density > 0


def test_get_element_atom_densities_specific(uo2):
    one_nuc = uo2.get_element_atom_densities('O')
    assert list(one_nuc.keys()) == ['O']
    assert list(one_nuc.values())[0] > 0

    one_nuc = uo2.get_element_atom_densities('uranium')
    assert list(one_nuc.keys()) == ['U']
    assert list(one_nuc.values())[0] > 0

    with pytest.raises(ValueError, match='not found'):
        uo2.get_element_atom_densities('Li')

    with pytest.raises(ValueError, match='not recognized'):
        uo2.get_element_atom_densities('proximium')


def test_get_nuclide_atoms():
    mat = openmc.Material()
    mat.add_nuclide('Li6', 1.0)
    mat.set_density('atom/cm3', 3.26e20)
    mat.volume = 100.0

    atoms = mat.get_nuclide_atoms()
    assert atoms['Li6'] == pytest.approx(mat.density * mat.volume)

    atoms = mat.get_nuclide_atoms(volume=10.0)
    assert atoms['Li6'] == pytest.approx(mat.density * 10.0)


def test_mass():
    m = openmc.Material()
    m.add_nuclide('Zr90', 1.0, 'wo')
    m.add_nuclide('U235', 1.0, 'wo')
    m.set_density('g/cm3', 2.0)
    m.volume = 10.0

    assert m.get_mass_density('Zr90') == pytest.approx(1.0)
    assert m.get_mass_density('U235') == pytest.approx(1.0)
    assert m.get_mass_density() == pytest.approx(2.0)

    assert m.get_mass('Zr90') == pytest.approx(10.0)
    assert m.get_mass('U235') == pytest.approx(10.0)
    assert m.get_mass() == pytest.approx(20.0)
    assert m.fissionable_mass == pytest.approx(10.0)

    # Test with volume specified as argument
    assert m.get_mass('Zr90', volume=1.0) == pytest.approx(1.0)


def test_materials(run_in_tmpdir):
    m1 = openmc.Material()
    m1.add_nuclide('U235', 1.0, 'wo')
    m1.add_nuclide('O16', 2.0, 'wo')
    m1.set_density('g/cm3', 10.0)
    m1.depletable = True
    m1.temperature = 900.0

    m2 = openmc.Material()
    m2.add_nuclide('H1', 2.0)
    m2.add_nuclide('O16', 1.0)
    m2.add_s_alpha_beta('c_H_in_H2O')
    m2.set_density('kg/m3', 1000.0)

    mats = openmc.Materials([m1, m2])
    mats.cross_sections = '/some/fake/cross_sections.xml'
    mats.export_to_xml()


def test_borated_water():
    # Test against reference values from the BEAVRS benchmark.
    m = openmc.model.borated_water(975, 566.5, 15.51, material_id=50)
    assert m.density == pytest.approx(0.7405, 1e-3)
    assert m.temperature == pytest.approx(566.5)
    assert m._sab[0][0] == 'c_H_in_H2O'
    ref_dens = {'B10':8.0023e-06, 'B11':3.2210e-05, 'H1':4.9458e-02,
                'O16':2.4672e-02}
    nuc_dens = m.get_nuclide_atom_densities()
    for nuclide in ref_dens:
        assert nuc_dens[nuclide] == pytest.approx(ref_dens[nuclide], 1e-2)
    assert m.id == 50

    # Test the Celsius conversion.
    m = openmc.model.borated_water(975, 293.35, 15.51, 'C')
    assert m.density == pytest.approx(0.7405, 1e-3)

    # Test Fahrenheit and psi conversions.
    m = openmc.model.borated_water(975, 560.0, 2250.0, 'F', 'psi')
    assert m.density == pytest.approx(0.7405, 1e-3)

    # Test the density override
    m = openmc.model.borated_water(975, 566.5, 15.51, density=0.9)
    assert m.density == pytest.approx(0.9, 1e-3)
    assert m.temperature == pytest.approx(566.5)


def test_from_xml(run_in_tmpdir):
    # Create a materials.xml file
    m1 = openmc.Material(1, 'water')
    m1.add_nuclide('H1', 1.0)
    m1.add_nuclide('O16', 2.0)
    m1.add_s_alpha_beta('c_H_in_H2O')
    m1.temperature = 300
    m1.volume = 100
    m1.set_density('g/cm3', 0.9)
    m1.isotropic = ['H1']
    m2 = openmc.Material(2, 'zirc')
    m2.add_nuclide('Zr90', 1.0, 'wo')
    m2.set_density('kg/m3', 10.0)
    m3 = openmc.Material(3)
    m3.add_nuclide('N14', 0.02)

    mats = openmc.Materials([m1, m2, m3])
    mats.cross_sections = 'fake_path.xml'
    mats.export_to_xml()

    # Regenerate materials from XML
    mats = openmc.Materials.from_xml()
    assert len(mats) == 3
    m1 = mats[0]
    assert m1.id == 1
    assert m1.name == 'water'
    assert m1.nuclides == [('H1', 1.0, 'ao'), ('O16', 2.0, 'ao')]
    assert m1.isotropic == ['H1']
    assert m1.temperature == 300
    assert m1.volume == 100
    m2 = mats[1]
    assert m2.nuclides == [('Zr90', 1.0, 'wo')]
    assert m2.density == 10.0
    assert m2.density_units == 'kg/m3'
    assert mats[2].density_units == 'sum'


def test_mix_materials():
    m1 = openmc.Material()
    m1.add_nuclide('U235', 1.)
    m1dens = 10.0
    m1amm = m1.average_molar_mass
    m1.set_density('g/cm3', m1dens)
    m2 = openmc.Material()
    m2.add_nuclide('Zr90', 1.)
    m2dens = 2.0
    m2amm = m2.average_molar_mass
    m2.set_density('g/cm3', m2dens)
    f0, f1 = 0.6, 0.4
    dens3 = (f0*m1amm + f1*m2amm) / (f0*m1amm/m1dens + f1*m2amm/m2dens)
    dens4 = 1. / (f0 / m1dens + f1 / m2dens)
    dens5 = f0*m1dens + f1*m2dens
    m3 = openmc.Material.mix_materials([m1, m2], [f0, f1], percent_type='ao')
    m4 = openmc.Material.mix_materials([m1, m2], [f0, f1], percent_type='wo', material_id=999)
    m5 = openmc.Material.mix_materials([m1, m2], [f0, f1], percent_type='vo', name='m5')
    assert m3.density == pytest.approx(dens3)
    assert m4.density == pytest.approx(dens4)
    assert m5.density == pytest.approx(dens5)
    assert m4.id == 999
    assert m5.name == 'm5'


def test_get_activity():
    """Tests the activity of stable, metastable and active materials"""

    # Creates a material with stable isotopes to check the activity is 0
    m1 = openmc.Material()
    m1.add_element("Fe", 0.7)
    m1.add_element("Li", 0.3)
    m1.set_density('g/cm3', 1.5)
    with pytest.raises(ValueError, match="Volume must be set"):
        m1.get_activity(units='Bq')
    with pytest.raises(ValueError, match="Volume must be set"):
        m1.get_activity(units='Ci')
    # activity in Bq/cc and Bq/g should not require volume setting
    assert m1.get_activity(units='Bq/cm3') == 0
    assert m1.get_activity(units='Bq/g') == 0
    m1.volume = 1
    assert m1.get_activity(units='Bq') == 0

    # Checks that 1g of tritium has the correct activity scaling
    m2 = openmc.Material()
    m2.add_nuclide("H3", 1)
    m2.set_density('g/cm3', 1)
    m2.volume = 1
    assert pytest.approx(m2.get_activity(units='Bq')) == 3.559778e14
    m2.set_density('g/cm3', 2)
    assert pytest.approx(m2.get_activity(units='Bq')) == 3.559778e14*2
    m2.volume = 3
    assert pytest.approx(m2.get_activity(units='Bq')) == 3.559778e14*2*3

    # Checks that 1 mol of a metastable nuclides has the correct activity
    m3 = openmc.Material()
    m3.add_nuclide("Tc99_m1", 1)
    m3.set_density('g/cm3', 1)
    m3.volume = 98.9
    assert pytest.approx(m3.get_activity(units='Bq'), rel=0.001) == 1.93e19

    # Checks that specific and volumetric activity of tritium are correct
    m4 = openmc.Material()
    m4.add_nuclide("H3", 1)
    m4.set_density('g/cm3', 1.5)
    assert pytest.approx(m4.get_activity(units='Bq/g')) == 355978108155965.94  # [Bq/g]
    assert pytest.approx(m4.get_activity(units='Bq/kg')) == 355978108155965940  # [Bq/kg]
    assert pytest.approx(m4.get_activity(units='Bq/g', by_nuclide=True)["H3"]) == 355978108155965.94  # [Bq/g]
    assert pytest.approx(m4.get_activity(units='Bq/cm3')) == 355978108155965.94*3/2 # [Bq/cc]
    assert pytest.approx(m4.get_activity(units='Bq/cm3', by_nuclide=True)["H3"]) == 355978108155965.94*3/2 # [Bq/cc]
    assert pytest.approx(m4.get_activity(units='Bq/m3')) == 355978108155965.94*3/2*1e6 # [Bq/m3]
    assert pytest.approx(m4.get_activity(units='Bq/m3', by_nuclide=True)["H3"]) == 355978108155965.94*3/2*1e6 # [Bq/m3]
    # volume is required to calculate total activity
    m4.volume = 10.
    assert pytest.approx(m4.get_activity(units='Bq')) == 355978108155965.94*3/2*10 # [Bq]

    # Test with volume specified as argument
    assert pytest.approx(m4.get_activity(units='Bq', volume=1.0)) == 355978108155965.94*3/2

    # Test units based on Ci
    bq = m4.get_activity(units='Bq')
    m3 = m4.volume * 1e-6
    assert (ci := m4.get_activity(units='Ci')) == pytest.approx(bq/3.7e10)
    assert m4.get_activity(units='Ci/m3') == pytest.approx(ci/m3)


def test_get_activity_chain_file(tmp_path):
    m = openmc.Material()
    m.add_nuclide("H3", 1.0)
    m.set_density('g/cm3', 1.0)

    chain = Chain()
    h3 = Nuclide("H3")
    h3.half_life = 1.0
    chain.add_nuclide(h3)

    atoms_per_bcm = m.get_nuclide_atom_densities()["H3"]
    expected = np.log(2.0) * 1e24 * atoms_per_bcm

    assert m.get_activity(chain_file=chain) == pytest.approx(expected)

    chain_path = tmp_path / "chain.xml"
    chain.export_to_xml(chain_path)
    assert m.get_activity(chain_file=chain_path) == pytest.approx(expected)

    endf_activity = m.get_activity(chain_file=False)
    with openmc.config.patch('chain_file', chain_path):
        assert m.get_activity() == pytest.approx(expected)
        assert m.get_activity(chain_file=False) == pytest.approx(endf_activity)

    stable_chain = Chain()
    stable_chain.add_nuclide(Nuclide("H3"))
    assert m.get_activity(chain_file=stable_chain) == 0.0


def test_get_decay_heat():
    # Set chain file for testing
    openmc.config['chain_file'] = Path(__file__).parents[1] / 'chain_simple.xml'

    """Tests the decay heat of stable, metastable and active materials"""
    m1 = openmc.Material()
    m1.add_nuclide("U235", 0.2)
    m1.add_nuclide("U238", 0.8)
    m1.set_density('g/cm3', 10.5)
    with pytest.raises(ValueError, match="Volume must be set"):
        m1.get_decay_heat(units='W')
    # decay heat in W/cc and W/g should not require volume setting
    assert m1.get_decay_heat(units='W/cm3') == 0
    assert m1.get_decay_heat(units='W/g') == 0
    m1.volume = 1
    assert m1.get_decay_heat(units='W') == 0

    # Checks that 1g of tritium has the correct decay heat scaling
    m2 = openmc.Material()
    m2.add_nuclide("I135", 1)
    m2.set_density('g/cm3', 1)
    m2.volume = 1
    assert pytest.approx(m2.get_decay_heat(units='W')) == 40175.15720273193
    m2.set_density('g/cm3', 2)
    assert pytest.approx(m2.get_decay_heat(units='W')) == 40175.15720273193*2
    m2.volume = 3
    assert pytest.approx(m2.get_decay_heat(units='W')) == 40175.15720273193*2*3

    # Checks that 1 mol of a metastable nuclides has the correct decay heat
    m3 = openmc.Material()
    m3.add_nuclide("Xe135", 1)
    m3.set_density('g/cm3', 1)
    m3.volume = 98.9
    assert pytest.approx(m3.get_decay_heat(units='W'), rel=0.001) == 846181.2921143445

    # Checks that specific and volumetric decay heat of tritium are correct
    m4 = openmc.Material()
    m4.add_nuclide("I135", 1)
    m4.set_density('g/cm3', 1.5)
    assert pytest.approx(m4.get_decay_heat(units='W/g')) == 40175.15720273193 # [W/g]
    assert pytest.approx(m4.get_decay_heat(units='W/kg')) == 40175157.20273193 # [W/kg]
    assert pytest.approx(m4.get_decay_heat(units='W/g', by_nuclide=True)["I135"]) == 40175.15720273193 # [W/g]
    assert pytest.approx(m4.get_decay_heat(units='W/cm3')) == 40175.15720273193*3/2 # [W/cc]
    assert pytest.approx(m4.get_decay_heat(units='W/cm3', by_nuclide=True)["I135"]) == 40175.15720273193*3/2 #[W/cc]
    assert pytest.approx(m4.get_decay_heat(units='W/m3')) == 40175.15720273193*3/2*1e6 # [W/m3]
    assert pytest.approx(m4.get_decay_heat(units='W/m3', by_nuclide=True)["I135"]) == 40175.15720273193*3/2*1e6 # [W/m3]
    # volume is required to calculate total decay heat
    m4.volume = 10.
    assert pytest.approx(m4.get_decay_heat(units='W')) == 40175.15720273193*3/2*10 # [W]

    # Test with volume specified as argument
    assert pytest.approx(m4.get_decay_heat(units='W', volume=1.0)) == 40175.15720273193*3/2


def test_decay_photon_energy():
    # Set chain file for testing
    openmc.config['chain_file'] = Path(__file__).parents[1] / 'chain_simple.xml'

    # Material representing single atom of I135 and Cs135
    m = openmc.Material()
    m.add_nuclide('I135', 1.0e-24)
    m.add_nuclide('Cs135', 1.0e-24)
    m.volume = 1.0

    # Get decay photon source and make sure it's the right type
    src = m.get_decay_photon_energy()
    assert isinstance(src, openmc.stats.Discrete)

    # Make sure units/volume work as expected
    src_v2 = m.get_decay_photon_energy(volume=2.0)
    assert src.p * 2.0 == pytest.approx(src_v2.p)
    src_per_cm3 = m.get_decay_photon_energy(units='Bq/cm3', volume=100.0)
    assert (src.p == src_per_cm3.p).all()
    src_per_bqg = m.get_decay_photon_energy(units='Bq/g')
    src_per_bqkg = m.get_decay_photon_energy(units='Bq/kg')
    assert pytest.approx(src_per_bqg.integral()) == src_per_bqkg.integral() / 1000.
    src_per_bqm3 = m.get_decay_photon_energy(units='Bq/m3')
    assert pytest.approx(src_per_bqm3.integral()) == src_per_cm3.integral() * 1e6

    # If we add Xe135 (which has a tabular distribution), the photon source
    # should be a mixture distribution
    m.add_nuclide('Xe135', 1.0e-24)
    src = m.get_decay_photon_energy()
    assert isinstance(src, openmc.stats.Mixture)

    # With a single atom of each, the intensity of the photon source should be
    # equal to the sum of the intensities for each nuclide
    def intensity(src):
        return src.integral() if src is not None else 0.0

    assert src.integral() == pytest.approx(sum(
        intensity(decay_photon_energy(nuc)) for nuc in m.get_nuclides()
    ), rel=1e-3)

    # When the clipping threshold is zero, the intensities should match exactly
    src = m.get_decay_photon_energy(0.0)
    assert src.integral() == pytest.approx(sum(
        intensity(decay_photon_energy(nuc)) for nuc in m.get_nuclides()
    ))

    # A material with no unstable nuclides should have no decay photon source
    stable = openmc.Material()
    stable.add_nuclide('Gd156', 1.0)
    stable.volume = 1.0
    assert stable.get_decay_photon_energy() is None


def test_avoid_subnormal(run_in_tmpdir):
    # Write a materials.xml with a material that has a nuclide density that is
    # represented as a subnormal floating point value
    mat = openmc.Material()
    mat.add_nuclide('H1', 1.0)
    mat.add_nuclide('H2', 1.0e-315)
    mats = openmc.Materials([mat])
    mats.export_to_xml()

    # When read back in, the density should be zero
    mats = openmc.Materials.from_xml()
    assert mats[0].get_nuclide_atom_densities()['H2'] == 0.0


def test_material_deplete():
    pristine_material = openmc.Material()
    pristine_material.add_nuclide("Ni58", 1.0)
    pristine_material.set_density("g/cm3", 7.87)
    pristine_material.depletable = True
    pristine_material.temperature = 293.6
    pristine_material.volume = 1.

    mg_flux = [0.5e11] * 42

    chain = Chain.from_xml(
        Path(__file__).parents[1] / "chain_ni.xml"
    )

    depleted_material = pristine_material.deplete(
        multigroup_flux=mg_flux,
        energy_group_structure="VITAMIN-J-42",
        timesteps=[10, 70.86],
        source_rates=[1e19, 0.0],
        timestep_units="d",
        chain_file=chain,
    )

    for i_step, material in enumerate(depleted_material):
        assert isinstance(material, openmc.Material)
        if i_step > 0:
            assert len(material.get_nuclides()) > len(pristine_material.get_nuclides())

    Co58_mat_1_step_0 = depleted_material[0].get_nuclide_atom_densities("Co58").get("Co58", 0.0)
    Co58_mat_1_step_1 = depleted_material[1].get_nuclide_atom_densities("Co58")["Co58"]
    Co58_mat_1_step_2 = depleted_material[2].get_nuclide_atom_densities("Co58")["Co58"]

    assert Co58_mat_1_step_0 == 0.0

    # Check that Co58 is produced in the first step
    assert Co58_mat_1_step_1 > 0.0

    # Check that Co58 is halved in the second step which is one halflife later
    assert np.allclose(Co58_mat_1_step_1 * 0.5, Co58_mat_1_step_2)


def test_mean_free_path():

    mat1 = openmc.Material()
    mat1.add_nuclide('Si28', 1.0)
    mat1.set_density('g/cm3', 2.32)
    assert mat1.mean_free_path(energy=14e6) == pytest.approx(11.41, abs=1e-2)

    mat2 = openmc.Material()
    mat2.add_nuclide('Pb208', 1.0)
    mat2.set_density('g/cm3', 11.34)
    assert mat2.mean_free_path(energy=14e6) == pytest.approx(5.65, abs=1e-2)


def test_material_from_constructor():
    # Test that components and percent_type work in the constructor
    components = {
        'Li': {'percent': 0.5, 'enrichment': 60.0, 'enrichment_target': 'Li7'},
        'O16': 1.0,
        'Be': 0.5
    }
    mat = openmc.Material(
        material_id=123,
        name="test-mat",
        components=components,
        percent_type="ao"
    )
    # Check that nuclides were added
    nuclide_names = [nuc.name for nuc in mat.nuclides]
    assert 'O16' in nuclide_names
    assert 'Be9' in nuclide_names
    assert 'Li7' in nuclide_names
    assert 'Li6' in nuclide_names
    assert mat.id == 123
    assert mat.name == "test-mat"

    mat1 = openmc.Material(
        **{
            "material_id": 1,
            "name": "neutron_star",
            "density": 1e17,
            "density_units": "kg/m3",
        }
    )
    assert mat1.id == 1
    assert mat1.name == "neutron_star"
    assert mat1._density == 1e17
    assert mat1._density_units == "kg/m3"
    assert mat1.nuclides == []

    mat2 = openmc.Material(
        material_id=42,
        name="plasma",
        temperature=None,
        density=1e-7,
        density_units="g/cm3",
    )
    assert mat2.id == 42
    assert mat2.name == "plasma"
    assert mat2.temperature is None
    assert mat2.density == 1e-7
    assert mat2.density_units == "g/cm3"
    assert mat2.nuclides == []


def test_get_photon_contact_dose_rate():
    # Set chain file for testing
    openmc.config['chain_file'] = Path(__file__).parents[1] / 'chain_simple.xml'

    # A purely stable material (Fe) should give zero dose
    m_stable = openmc.Material()
    m_stable.add_element('Fe', 1.0)
    m_stable.set_density('g/cm3', 7.87)
    assert m_stable.get_photon_contact_dose_rate('absorbed-air') == 0.0
    assert m_stable.get_photon_contact_dose_rate('effective') == 0.0

    # I135 has a Discrete photon source (lines)
    m_i135 = openmc.Material()
    m_i135.add_nuclide('I135', 1.0)
    m_i135.set_density('atom/b-cm', 1.0)

    cdr_abs = m_i135.get_photon_contact_dose_rate('absorbed-air')
    cdr_eff = m_i135.get_photon_contact_dose_rate('effective')
    assert cdr_abs == pytest.approx(6.091547e10, rel=1e-4)   # [Gy/h]
    assert cdr_eff == pytest.approx(6.102167e10, rel=1e-4)   # [Sv/h]

    # Xe135 has a Tabular photon source (continuous distribution)
    m_xe135 = openmc.Material()
    m_xe135.add_nuclide('Xe135', 1.0)
    m_xe135.set_density('atom/b-cm', 1.0)

    cdr_xe_abs = m_xe135.get_photon_contact_dose_rate('absorbed-air')
    cdr_xe_eff = m_xe135.get_photon_contact_dose_rate('effective')
    assert cdr_xe_abs == pytest.approx(7.886967e8, rel=1e-4)  # [Gy/h]
    assert cdr_xe_eff == pytest.approx(9.488298e8, rel=1e-4)  # [Sv/h]

    # by_nuclide=True should return a dict whose values sum to the total
    cdr_by_nuc = m_i135.get_photon_contact_dose_rate('absorbed-air', by_nuclide=True)
    assert isinstance(cdr_by_nuc, dict)
    assert 'I135' in cdr_by_nuc
    assert sum(cdr_by_nuc.values()) == pytest.approx(cdr_abs)

    # For a mixed material the sum over nuclides must equal the total
    m_mix = openmc.Material()
    m_mix.add_nuclide('I135', 0.5)
    m_mix.add_nuclide('Xe135', 0.5)
    m_mix.set_density('atom/b-cm', 1.0)
    cdr_mix_total = m_mix.get_photon_contact_dose_rate('absorbed-air')
    cdr_mix_nuc = m_mix.get_photon_contact_dose_rate('absorbed-air', by_nuclide=True)
    assert sum(cdr_mix_nuc.values()) == pytest.approx(cdr_mix_total)

    # Input validation
    with pytest.raises(ValueError):
        m_i135.get_photon_contact_dose_rate('invalid-quantity')
    with pytest.raises(TypeError):
        m_i135.get_photon_contact_dose_rate('absorbed-air', build_up='two')
    with pytest.raises(ValueError):
        m_i135.get_photon_contact_dose_rate('absorbed-air', build_up=-1.0)


def test_get_photon_contact_dose_rate_missing_attenuation():
    # Set chain file for testing
    openmc.config['chain_file'] = Path(__file__).parents[1] / 'chain_simple.xml'

    m_i135 = openmc.Material()
    m_i135.add_nuclide('I135', 1.0)
    m_i135.set_density('atom/b-cm', 1.0)
    reference = m_i135.get_photon_contact_dose_rate('absorbed-air')

    # Depletion produces trace amounts of nuclides above Z=100, for which no
    # photon attenuation data exists. They should be skipped rather than
    # aborting the calculation, and are far too dilute to change the result.
    m_trace = openmc.Material()
    m_trace.add_nuclide('I135', 1.0)
    for nuclide, percent in [('Rf265', 2.6e-36), ('Sg269', 1.0e-36),
                             ('Hs273', 1.0e-36)]:
        m_trace.add_nuclide(nuclide, percent)
    m_trace.set_density('atom/b-cm', 1.0)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        cdr = m_trace.get_photon_contact_dose_rate('absorbed-air')
    assert not caught
    assert cdr == pytest.approx(reference, rel=1e-10)

    # A non-trace amount of such nuclides is worth telling the user about
    m_bulk = openmc.Material()
    m_bulk.add_nuclide('I135', 0.5)
    m_bulk.add_nuclide('Rf265', 0.5)
    m_bulk.set_density('atom/b-cm', 1.0)
    with pytest.warns(UserWarning, match='Rf265'):
        m_bulk.get_photon_contact_dose_rate('absorbed-air')

    # If nothing in the material has attenuation data, give a clear error
    m_none = openmc.Material()
    m_none.add_nuclide('Rf265', 1.0)
    m_none.set_density('atom/b-cm', 1.0e-10)
    with pytest.raises(ValueError, match='No photon attenuation data'):
        m_none.get_photon_contact_dose_rate('absorbed-air')
