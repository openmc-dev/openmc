import numpy as np
import openmc
from pytest import raises


def test_energy_born_filter():
    values = [0.0, 1.0e6, 20.0e6]

    f = openmc.EnergyBornFilter(values)

    # Basic properties
    assert np.array_equal(f.values, values)
    assert f.num_bins == 2
    assert np.array_equal(
        f.bins,
        [[0.0, 1.0e6], [1.0e6, 20.0e6]]
    )

    # Representation
    repr(f)

    # XML serialization
    elem = f.to_xml_element()
    assert elem.tag == 'filter'
    assert elem.attrib['type'] == 'energyborn'

    # XML deserialization
    new_f = openmc.Filter.from_xml_element(elem)
    assert isinstance(new_f, openmc.EnergyBornFilter)
    assert new_f.id == f.id
    assert np.array_equal(new_f.values, f.values)

    # Equality
    assert f == openmc.EnergyBornFilter(values)
    assert f != openmc.EnergyBornFilter([0.0, 2.0e6, 20.0e6])

    # Invalid input
    with raises(ValueError):
        openmc.EnergyBornFilter([1.0e6])

    with raises(ValueError):
        openmc.EnergyBornFilter([0.0, 2.0e6, 1.0e6])

def test_energyborn_filter_ordering():
    energy_filter = openmc.EnergyFilter([1.0, 2.0])
    energy_born_filter = openmc.EnergyBornFilter([1.0, 2.0])

    assert energy_filter < energy_born_filter
    assert energy_born_filter > energy_filter

    assert sorted([energy_born_filter, energy_filter]) == [
        energy_filter, energy_born_filter
    ]
