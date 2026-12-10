from ctypes import c_int
import re

import h5py
import numpy as np
import openmc
import openmc.lib
from openmc.exceptions import (
    AllocationError, InvalidArgumentError, InvalidTypeError, OutOfBoundsError)
import pytest


def test_lifetime_moment_filter():
    n = 3
    f = openmc.LifetimeMomentFilter(n)
    assert f.order == n
    assert f.bins == ['tau^0', 'tau^1', 'tau^2', 'tau^3']
    assert f.num_bins == n + 1
    assert f.shape == (n + 1,)

    # Changing the order updates the bins
    f.order = 1
    assert f.bins == ['tau^0', 'tau^1']
    f.order = n

    # Make sure __repr__ works
    repr(f)

    # Equality and hashing depend on the order only
    assert f == openmc.LifetimeMomentFilter(n)
    assert f != openmc.LifetimeMomentFilter(n + 1)
    assert f != openmc.LegendreFilter(n)
    assert hash(f) == hash(openmc.LifetimeMomentFilter(n))

    # to_xml_element()
    elem = f.to_xml_element()
    assert elem.tag == 'filter'
    assert elem.attrib['type'] == 'lifetimemoment'
    assert elem.attrib['id'] == str(f.id)
    assert elem.find('order').text == str(n)
    assert elem.find('bins') is None

    # from_xml_element()
    new_f = openmc.Filter.from_xml_element(elem)
    assert isinstance(new_f, openmc.LifetimeMomentFilter)
    assert new_f.id == f.id
    assert new_f.order == n
    assert new_f.bins == f.bins

    # Merging keeps the higher order
    merged = f.merge(openmc.LifetimeMomentFilter(n + 2))
    assert isinstance(merged, openmc.LifetimeMomentFilter)
    assert merged.order == n + 2


def test_lifetime_moment_filter_invalid_order():
    with pytest.raises(ValueError):
        openmc.LifetimeMomentFilter(-1)
    with pytest.raises(TypeError):
        openmc.LifetimeMomentFilter(1.5)
    with pytest.raises(TypeError):
        openmc.LifetimeMomentFilter('2')

    f = openmc.LifetimeMomentFilter(0)
    assert f.bins == ['tau^0']
    with pytest.raises(ValueError):
        f.order = -2
    assert f.order == 0


def test_lifetime_moment_filter_from_hdf5(run_in_tmpdir):
    # Mimic the group that is written to a statepoint for this filter
    with h5py.File('filter.h5', 'w') as fh:
        group = fh.create_group('tallies/filters/filter 17')
        group.create_dataset('type', data=np.bytes_('lifetimemoment'))
        group.create_dataset('n_bins', data=3)
        group.create_dataset('order', data=2)

    with h5py.File('filter.h5', 'r') as fh:
        f = openmc.Filter.from_hdf5(fh['tallies/filters/filter 17'])
    assert isinstance(f, openmc.LifetimeMomentFilter)
    assert f.id == 17
    assert f.order == 2
    assert isinstance(f.order, int)
    assert f.bins == ['tau^0', 'tau^1', 'tau^2']


def test_lifetime_moment_filter_dataframe():
    f = openmc.LifetimeMomentFilter(2)

    # Filter with a stride of two (one more filter with two bins after it) in a
    # tally with another filter of two bins before it
    df = f.get_pandas_dataframe(12, 2)
    assert list(df.columns) == ['lifetimemoment']
    expected = ['tau^0', 'tau^0', 'tau^1', 'tau^1', 'tau^2', 'tau^2'] * 2
    assert list(df['lifetimemoment']) == expected


@pytest.fixture
def one_group_model(run_in_tmpdir):
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    xsdata = openmc.XSdata('medium', groups)
    xsdata.order = 0
    xsdata.set_total([1.0])
    xsdata.set_absorption([0.25])
    xsdata.set_scatter_matrix([[[0.75]]])
    xsdata.set_inverse_velocity([1.0e-5])
    library = openmc.MGXSLibrary(groups)
    library.add_xsdata(xsdata)
    library.export_to_hdf5('one_group.h5')

    medium = openmc.Material()
    medium.set_density('macro', 1.0)
    medium.add_macroscopic('medium')

    model = openmc.Model()
    model.materials = openmc.Materials([medium])
    model.materials.cross_sections = 'one_group.h5'
    box = openmc.model.RectangularParallelepiped(
        -1.0, 1.0, -1.0, 1.0, -1.0, 1.0, boundary_type='reflective')
    model.geometry = openmc.Geometry([openmc.Cell(fill=medium, region=-box)])
    model.settings.energy_mode = 'multi-group'
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 2
    model.settings.particles = 100
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(),
        energy=openmc.stats.Discrete([1.0e6], [1.0]))

    tally = openmc.Tally(tally_id=7)
    tally.filters = [openmc.LifetimeMomentFilter(2, filter_id=11)]
    tally.scores = ['absorption']
    model.tallies = [tally]
    return model


def test_lifetime_moment_filter_lib(one_group_model):
    one_group_model.init_lib(output=False)
    try:
        # The filter is read from XML and the collision estimator is chosen
        tally = openmc.lib.tallies[7]
        assert tally.estimator == 'collision'
        lib_filter = tally.filters[0]
        assert isinstance(lib_filter, openmc.lib.LifetimeMomentFilter)
        assert lib_filter.id == 11
        assert lib_filter.order == 2
        assert lib_filter.n_bins == 3
        assert isinstance(openmc.lib.filters[11],
                          openmc.lib.LifetimeMomentFilter)

        # A filter created through the C API can change its order
        new_filter = openmc.lib.LifetimeMomentFilter(1)
        assert new_filter.order == 1
        assert new_filter.n_bins == 2
        new_filter.order = 4
        assert new_filter.order == 4
        assert new_filter.n_bins == 5

        # The order can be passed by position or by keyword
        assert openmc.lib.LifetimeMomentFilter(3).order == 3
        assert openmc.lib.LifetimeMomentFilter(order=3).order == 3

        # Invalid orders and filter types are reported as errors
        with pytest.raises(InvalidArgumentError):
            new_filter.order = -1
        assert new_filter.order == 4
        energy_filter = openmc.lib.EnergyFilter([0.0, 20.0e6])
        with pytest.raises(InvalidTypeError):
            openmc.lib.filter._dll.openmc_lifetime_moment_filter_get_order(
                energy_filter._index, c_int())
    finally:
        one_group_model.finalize_lib()


def test_lifetime_moment_filter_lib_runtime_tally(one_group_model):
    one_group_model.init_lib(output=False)
    try:
        # Tallies created at run time keep the estimator they are given until
        # the simulation is initialized
        runtime = openmc.lib.Tally()
        runtime.filters = [openmc.lib.LifetimeMomentFilter(2)]
        runtime.scores = ['absorption']
        assert runtime.estimator == 'tracklength'
        analog = openmc.lib.Tally()
        analog.filters = [openmc.lib.LifetimeMomentFilter(2)]
        analog.scores = ['absorption']
        analog.estimator = 'analog'

        # The track-length estimator is replaced by a collision estimator when
        # the simulation is initialized, and an analog estimator is kept. The
        # scores of such a tally are checked by the regression test
        # lifetime_moment.
        openmc.lib.simulation_init()
        try:
            assert runtime.estimator == 'collision'
            assert analog.estimator == 'analog'
        finally:
            openmc.lib.simulation_finalize()
    finally:
        one_group_model.finalize_lib()


ORDER_REFUSED = ('The order of a lifetime moment filter cannot be changed '
                 'while a simulation is initialized.')
ESTIMATOR_REFUSED = ('The estimator of a volume tally with a lifetime moment '
                     'filter cannot be changed while a simulation is '
                     'initialized.')


def exactly(message):
    return '^' + re.escape(message) + '$'


@pytest.fixture
def lifetime_tallies_model(one_group_model):
    # Tallies of lifetime moments with an energy filter, one of them analog,
    # and a tally without a lifetime moment filter
    energy = openmc.EnergyFilter([0.0, 1.0, 1.0e3, 20.0e6], filter_id=12)
    pointwise = openmc.Tally(tally_id=8)
    pointwise.filters = [energy, openmc.LifetimeMomentFilter(0, filter_id=13)]
    pointwise.scores = ['flux']
    analog = openmc.Tally(tally_id=9)
    analog.filters = [openmc.LifetimeMomentFilter(1, filter_id=14), energy]
    analog.scores = ['flux']
    analog.estimator = 'analog'
    other = openmc.Tally(tally_id=10)
    other.filters = [energy]
    other.scores = ['flux']
    one_group_model.tallies.extend([pointwise, analog, other])
    return one_group_model


def run_batches():
    for _ in openmc.lib.iter_batches():
        pass


def test_lifetime_moment_filter_lib_order_initialized(lifetime_tallies_model):
    lifetime_tallies_model.init_lib(output=False, threads=1)
    try:
        xml_filter = openmc.lib.filters[11]
        api_filter = openmc.lib.LifetimeMomentFilter(1)
        energy_filter = openmc.lib.filters[12]
        tally = openmc.lib.tallies[7]

        # Input errors keep their exceptions in every state
        def check_input_errors():
            with pytest.raises(InvalidArgumentError,
                               match=exactly('Lifetime moment order must be '
                                             'non-negative.')):
                xml_filter.order = -1
            with pytest.raises(InvalidTypeError,
                               match=exactly('Not a lifetime moment filter.')):
                openmc.lib.filter._dll.openmc_lifetime_moment_filter_set_order(
                    energy_filter._index, 3)

        check_input_errors()
        openmc.lib.simulation_init()
        try:
            assert tally.results.shape == (3, 1, 3)

            # A change of order is refused and leaves the filter unchanged,
            # whether a tally uses the filter or not, and setting the current
            # order is accepted
            for lib_filter, order, new_order in ((xml_filter, 2, 3),
                                                 (api_filter, 1, 0)):
                with pytest.raises(AllocationError,
                                   match=exactly(ORDER_REFUSED)):
                    lib_filter.order = new_order
                assert lib_filter.order == order
                assert lib_filter.n_bins == order + 1
                lib_filter.order = order
                assert lib_filter.order == order
            assert tally.results.shape == (3, 1, 3)

            # So a filter created now keeps the order of a new filter
            with pytest.raises(AllocationError, match=exactly(ORDER_REFUSED)):
                openmc.lib.LifetimeMomentFilter(2)
            assert openmc.lib.LifetimeMomentFilter(0).order == 0

            check_input_errors()
            assert xml_filter.order == 2
        finally:
            openmc.lib.simulation_finalize()

        # After the simulation is finalized the order may change, and the
        # next initialization sizes the tally results from it
        check_input_errors()
        xml_filter.order = 3
        assert xml_filter.n_bins == 4
        api_filter.order = 0
        assert api_filter.n_bins == 1
        openmc.lib.simulation_init()
        try:
            assert tally.results.shape == (4, 1, 3)
            run_batches()
            assert tally.num_realizations == 2
            assert np.all(np.isfinite(tally.results))
            assert np.all(tally.results[:, 0, 1] > 0.0)
        finally:
            openmc.lib.simulation_finalize()
    finally:
        lifetime_tallies_model.finalize_lib()


def test_lifetime_moment_filter_lib_estimator_initialized(
        lifetime_tallies_model):
    lifetime_tallies_model.init_lib(output=False, threads=1)
    try:
        pointwise, analog, other = (openmc.lib.tallies[i] for i in (8, 9, 10))
        set_estimator = openmc.lib.tally._dll.openmc_tally_set_estimator

        # Input errors keep their exceptions in every state
        def check_input_errors():
            for tally in (pointwise, analog, other):
                with pytest.raises(InvalidArgumentError,
                                   match=exactly('Unknown tally estimator: '
                                                 'pointwise')):
                    tally.estimator = 'pointwise'
            for index in (len(openmc.lib.tallies), -1):
                with pytest.raises(OutOfBoundsError):
                    set_estimator(index, b'collision')

        check_input_errors()
        openmc.lib.simulation_init()
        try:
            assert pointwise.estimator == 'collision'
            assert analog.estimator == 'analog'
            assert other.estimator == 'tracklength'

            # Every change of the estimator of a tally with a lifetime moment
            # filter is refused and leaves it unchanged, and setting the
            # current estimator is accepted
            for tally, estimator, refused in (
                    (pointwise, 'collision', ('tracklength', 'analog')),
                    (analog, 'analog', ('collision', 'tracklength'))):
                for new_estimator in refused:
                    with pytest.raises(AllocationError,
                                       match=exactly(ESTIMATOR_REFUSED)):
                        tally.estimator = new_estimator
                    assert tally.estimator == estimator
                tally.estimator = estimator
                assert tally.estimator == estimator

            # A tally without a lifetime moment filter may change its estimator
            for estimator in ('collision', 'analog', 'tracklength'):
                other.estimator = estimator
                assert other.estimator == estimator

            check_input_errors()
            assert pointwise.estimator == 'collision'
            assert analog.estimator == 'analog'
        finally:
            openmc.lib.simulation_finalize()

        # After the simulation is finalized the estimator may change, and the
        # next initialization replaces a track-length estimator again
        check_input_errors()
        pointwise.estimator = 'tracklength'
        assert pointwise.estimator == 'tracklength'
        analog.estimator = 'collision'
        assert analog.estimator == 'collision'
        openmc.lib.simulation_init()
        try:
            assert pointwise.estimator == 'collision'
            assert analog.estimator == 'collision'
            run_batches()
            for tally in (pointwise, analog):
                assert tally.num_realizations == 2
                assert np.all(np.isfinite(tally.results))
                assert tally.results[:, 0, 1].sum() > 0.0
        finally:
            openmc.lib.simulation_finalize()
    finally:
        lifetime_tallies_model.finalize_lib()


def test_lifetime_moment_filter_lib_refused_order_run(lifetime_tallies_model):
    # The simulation runs to its end after a refused change of order, with the
    # results of the same simulation without it
    lifetime_tallies_model.init_lib(output=False, threads=1)
    try:
        def run(change_order):
            # Both runs start from the same random number state
            openmc.lib.hard_reset()
            openmc.lib.simulation_init()
            try:
                if change_order:
                    with pytest.raises(AllocationError,
                                       match=exactly(ORDER_REFUSED)):
                        openmc.lib.filters[13].order = 2
                run_batches()
            finally:
                openmc.lib.simulation_finalize()
            return {i: openmc.lib.tallies[i].results.copy()
                    for i in (7, 8, 9, 10)}

        reference = run(False)
        results = run(True)
        assert openmc.lib.filters[13].order == 0
        assert reference[8].shape == (3, 1, 3)
        assert reference[8][:, 0, 1].sum() > 0.0
        for i in reference:
            assert np.array_equal(results[i], reference[i])
    finally:
        lifetime_tallies_model.finalize_lib()


def test_lifetime_moment_filter_lib_surface_estimator_initialized(
        one_group_model):
    # The estimator refusal applies only to volume tallies, the only ones
    # Tally::check_estimator constrains, so a surface or mesh surface current
    # tally with a lifetime moment filter may change estimator while the
    # simulation is initialized
    surfaces = list(one_group_model.geometry.get_all_surfaces().values())
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-1.0, -1.0, -1.0)
    mesh.upper_right = (1.0, 1.0, 1.0)
    mesh.dimension = (2, 1, 1)
    surface = openmc.Tally(tally_id=15)
    surface.filters = [openmc.SurfaceFilter(surfaces),
                       openmc.LifetimeMomentFilter(1, filter_id=16)]
    surface.scores = ['current']
    mesh_surface = openmc.Tally(tally_id=17)
    mesh_surface.filters = [openmc.MeshSurfaceFilter(mesh),
                            openmc.LifetimeMomentFilter(1, filter_id=18)]
    mesh_surface.scores = ['current']
    one_group_model.tallies.extend([surface, mesh_surface])

    one_group_model.init_lib(output=False, threads=1)
    try:
        openmc.lib.simulation_init()
        try:
            for tally_id in (15, 17):
                tally = openmc.lib.tallies[tally_id]
                for estimator in ('collision', 'tracklength', 'analog'):
                    tally.estimator = estimator
                    assert tally.estimator == estimator
            run_batches()
            assert np.all(np.isfinite(openmc.lib.tallies[17].results))
            assert openmc.lib.tallies[17].results[:, 0, 1].sum() > 0.0
        finally:
            openmc.lib.simulation_finalize()
    finally:
        one_group_model.finalize_lib()
