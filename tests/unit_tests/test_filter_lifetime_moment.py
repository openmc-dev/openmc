from ctypes import c_int, c_int32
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
        # next initialization sizes the tally results from it. The scores of
        # such a tally are checked by the regression test lifetime_moment.
        check_input_errors()
        xml_filter.order = 3
        assert xml_filter.n_bins == 4
        api_filter.order = 0
        assert api_filter.n_bins == 1
        openmc.lib.simulation_init()
        try:
            assert tally.results.shape == (4, 1, 3)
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
        # next initialization replaces a track-length estimator again. The
        # scores of such tallies are checked by the regression test
        # lifetime_moment.
        check_input_errors()
        pointwise.estimator = 'tracklength'
        assert pointwise.estimator == 'tracklength'
        analog.estimator = 'collision'
        assert analog.estimator == 'collision'
        openmc.lib.simulation_init()
        try:
            assert pointwise.estimator == 'collision'
            assert analog.estimator == 'collision'
        finally:
            openmc.lib.simulation_finalize()
    finally:
        lifetime_tallies_model.finalize_lib()


def test_lifetime_moment_filter_lib_surface_estimator_initialized(
        one_group_model):
    # The estimator refusal applies only to volume tallies, the only ones
    # Tally::check_estimator constrains, so a surface or mesh surface current
    # tally with a lifetime moment filter may change estimator while the
    # simulation is initialized. The scores of such a tally are checked by the
    # regression test lifetime_moment.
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
        finally:
            openmc.lib.simulation_finalize()
    finally:
        one_group_model.finalize_lib()


TYPE_REFUSED = ('A tally with a lifetime moment filter and a track-length '
                'estimator cannot be changed to a volume tally while a '
                'simulation is initialized.')


def test_lifetime_moment_filter_lib_type_initialized(lifetime_tallies_model):
    # Mesh surface current tallies with a lifetime moment filter, with a
    # track-length, a collision and an analog estimator
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-1.0, -1.0, -1.0)
    mesh.upper_right = (1.0, 1.0, 1.0)
    mesh.dimension = (2, 1, 1)
    track = openmc.Tally(tally_id=19)
    track.filters = [openmc.MeshSurfaceFilter(mesh),
                     openmc.LifetimeMomentFilter(1, filter_id=20)]
    track.scores = ['current']
    collision = openmc.Tally(tally_id=21)
    collision.filters = [openmc.MeshSurfaceFilter(mesh),
                         openmc.LifetimeMomentFilter(1, filter_id=22)]
    collision.scores = ['current']
    collision.estimator = 'collision'
    analog = openmc.Tally(tally_id=23)
    analog.filters = [openmc.MeshSurfaceFilter(mesh),
                      openmc.LifetimeMomentFilter(1, filter_id=24)]
    analog.scores = ['current']
    analog.estimator = 'analog'
    lifetime_tallies_model.tallies.extend([track, collision, analog])

    lifetime_tallies_model.init_lib(output=False, threads=1)
    try:
        pointwise, other, track, collision, analog = (
            openmc.lib.tallies[i] for i in (8, 10, 19, 21, 23))
        set_type = openmc.lib.tally._dll.openmc_tally_set_type

        def check(tally, type, estimator):
            assert (tally.type, tally.estimator) == (type, estimator)

        # Input errors keep their exceptions in every state and leave the
        # tallies unchanged
        def check_input_errors():
            for tally in (pointwise, other, track):
                state = (tally.type, tally.estimator)
                for name in ('cell', 'Volume'):
                    with pytest.raises(InvalidArgumentError,
                                       match=exactly(f'Unknown tally type: '
                                                     f'{name}')):
                        tally.type = name
                    assert (tally.type, tally.estimator) == state
            for index in (len(openmc.lib.tallies), -1):
                with pytest.raises(OutOfBoundsError,
                                   match=exactly('Index in tallies array is '
                                                 'out of bounds.')):
                    set_type(index, b'volume')

        # Reading tallies.xml replaces the track-length estimator of every
        # tally with a lifetime moment filter, so it is set here, and the
        # initialization keeps it for a mesh surface tally
        check(track, 'mesh-surface', 'collision')
        track.estimator = 'tracklength'
        check(track, 'mesh-surface', 'tracklength')
        check(collision, 'mesh-surface', 'collision')
        check(analog, 'mesh-surface', 'analog')
        check(other, 'volume', 'tracklength')
        check_input_errors()
        openmc.lib.simulation_init()
        try:
            check(pointwise, 'volume', 'collision')
            check(track, 'mesh-surface', 'tracklength')
            check(collision, 'mesh-surface', 'collision')
            check_input_errors()

            # A volume tally with a lifetime moment filter may become a mesh
            # surface or surface tally, which may then take a track-length
            # estimator, but cannot become a volume tally again with it. The
            # refusal leaves the type and the estimator unchanged.
            pointwise.type = 'mesh-surface'
            pointwise.estimator = 'tracklength'
            check(pointwise, 'mesh-surface', 'tracklength')
            for type in ('mesh-surface', 'surface'):
                pointwise.type = type
                with pytest.raises(AllocationError,
                                   match=exactly(TYPE_REFUSED)):
                    pointwise.type = 'volume'
                check(pointwise, type, 'tracklength')
            with pytest.raises(AllocationError, match=exactly(TYPE_REFUSED)):
                track.type = 'volume'
            check(track, 'mesh-surface', 'tracklength')
            check_input_errors()

            # Once the estimator is no longer track length, the tally may
            # become a volume tally again
            pointwise.estimator = 'collision'
            pointwise.type = 'volume'
            check(pointwise, 'volume', 'collision')
            pointwise.type = 'volume'
            check(pointwise, 'volume', 'collision')

            # A tally with a lifetime moment filter and a collision or analog
            # estimator, and a track-length tally without the filter, may
            # become volume tallies
            collision.type = 'volume'
            check(collision, 'volume', 'collision')
            analog.type = 'volume'
            check(analog, 'volume', 'analog')
            other.type = 'surface'
            other.type = 'volume'
            check(other, 'volume', 'tracklength')
        finally:
            openmc.lib.simulation_finalize()

        # After the simulation is finalized every change of type is accepted,
        # and the next initialization replaces a track-length estimator of a
        # volume tally with a lifetime moment filter again
        check_input_errors()
        pointwise.type = 'mesh-surface'
        pointwise.estimator = 'tracklength'
        pointwise.type = 'volume'
        check(pointwise, 'volume', 'tracklength')
        track.type = 'volume'
        check(track, 'volume', 'tracklength')
        track.type = 'mesh-surface'
        collision.type = 'mesh-surface'
        analog.type = 'mesh-surface'
        openmc.lib.simulation_init()
        try:
            check(pointwise, 'volume', 'collision')
        finally:
            openmc.lib.simulation_finalize()
    finally:
        lifetime_tallies_model.finalize_lib()


def test_lifetime_moment_filter_lib_type_before_init(lifetime_tallies_model):
    # Before the simulation is initialized every change of type is accepted
    lifetime_tallies_model.init_lib(output=False, threads=1)
    try:
        tally = openmc.lib.tallies[8]
        assert (tally.type, tally.estimator) == ('volume', 'collision')
        tally.type = 'mesh-surface'
        tally.estimator = 'tracklength'
        tally.type = 'volume'
        assert (tally.type, tally.estimator) == ('volume', 'tracklength')
        openmc.lib.simulation_init()
        try:
            assert (tally.type, tally.estimator) == ('volume', 'collision')
        finally:
            openmc.lib.simulation_finalize()
    finally:
        lifetime_tallies_model.finalize_lib()


FILTERS_REFUSED = ('The filters of a tally cannot be changed while a '
                   'simulation is initialized when the tally has or would '
                   'have a lifetime moment filter.')


def test_lifetime_moment_filter_lib_filters_initialized(
        lifetime_tallies_model):
    # A mesh surface current tally with a lifetime moment filter, given a
    # track-length estimator below
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-1.0, -1.0, -1.0)
    mesh.upper_right = (1.0, 1.0, 1.0)
    mesh.dimension = (2, 1, 1)
    track = openmc.Tally(tally_id=25)
    track.filters = [openmc.MeshSurfaceFilter(mesh, filter_id=26),
                     openmc.LifetimeMomentFilter(3, filter_id=27)]
    track.scores = ['current']
    lifetime_tallies_model.tallies.append(track)

    lifetime_tallies_model.init_lib(output=False, threads=1)
    try:
        lib_tallies = [openmc.lib.tallies[i] for i in (7, 8, 9, 10, 25)]
        pointwise, analog, other, track = lib_tallies[1:]
        energy, lifetime = (openmc.lib.filters[i] for i in (12, 13))
        mesh_surface, track_lifetime = track.filters
        assert (mesh_surface.id, track_lifetime.id) == (26, 27)
        unused = openmc.lib.LifetimeMomentFilter(1)
        coarse = openmc.lib.EnergyFilter([0.0, 20.0e6])
        set_filters = openmc.lib.tally._dll.openmc_tally_set_filters
        set_writable = openmc.lib.tally._dll.openmc_tally_set_writable
        track.estimator = 'tracklength'

        def indices(*values):
            return len(values), (c_int32*len(values))(*values)

        # The tallies with a lifetime moment filter as they were initialized
        def check_unchanged():
            assert pointwise.filters == [energy, lifetime]
            assert (pointwise.type, pointwise.estimator) == ('volume',
                                                             'collision')
            assert analog.filters[1] == energy
            assert (analog.type, analog.estimator) == ('volume', 'analog')
            assert track.filters == [mesh_surface, track_lifetime]
            assert (track.type, track.estimator) == ('mesh-surface',
                                                     'tracklength')

        # Input errors keep their exceptions in every state and leave the
        # tallies unchanged
        def check_input_errors():
            other_filters = other.filters
            for tally in (pointwise, track, other):
                for values in ((len(openmc.lib.filters) + 100,),
                               (energy._index, -1)):
                    with pytest.raises(OutOfBoundsError,
                                       match=exactly('Index in tally filter '
                                                     'array out of bounds.')):
                        set_filters(tally._index, *indices(*values))
            for index in (len(openmc.lib.tallies), -1):
                with pytest.raises(OutOfBoundsError,
                                   match=exactly('Index in tallies array is '
                                                 'out of bounds.')):
                    set_filters(index, *indices(energy._index))
            check_unchanged()
            assert other.filters == other_filters

        def run():
            for _ in openmc.lib.iter_batches():
                pass
            return [tally.mean.copy() for tally in lib_tallies]

        # Results of a simulation in which no filter is set
        check_input_errors()
        openmc.lib.hard_reset()
        openmc.lib.simulation_init()
        try:
            reference = run()
            assert all(np.any(mean != 0.0) for mean in reference)
        finally:
            openmc.lib.simulation_finalize()

        openmc.lib.hard_reset()
        openmc.lib.simulation_init()
        try:
            # No tally is written at the end, so that a change accepted in
            # error, which leaves strides that are not set again, fails an
            # assertion here instead of the output
            for tally in lib_tallies:
                set_writable(tally._index, False)
            check_unchanged()
            check_input_errors()

            # Removing the lifetime moment filter, replacing it, or changing
            # the other filters or their order is refused and leaves the tally
            # unchanged, for a volume tally and for a mesh surface tally
            for tally, refused in (
                    (pointwise, ([energy], [], [lifetime, energy],
                                 [energy, unused], [coarse, lifetime])),
                    (track, ([mesh_surface], [track_lifetime, mesh_surface],
                             [mesh_surface, unused]))):
                for filters in refused:
                    with pytest.raises(AllocationError,
                                       match=exactly(FILTERS_REFUSED)):
                        tally.filters = filters
                    check_unchanged()

            # Adding a lifetime moment filter to a tally without one is
            # refused and leaves the tally unchanged
            for filters in ([energy, lifetime], [energy, unused]):
                with pytest.raises(AllocationError,
                                   match=exactly(FILTERS_REFUSED)):
                    other.filters = filters
                assert other.filters == [energy]
                assert other.estimator == 'tracklength'

            # The current filters are accepted, also when a filter is
            # repeated, and the results are those of the simulation in which
            # no filter is set
            for filters in ([energy, lifetime], [energy, lifetime, lifetime],
                            [energy, energy, lifetime]):
                pointwise.filters = filters
                check_unchanged()
            track.filters = [mesh_surface, track_lifetime]
            check_unchanged()
            results = run()
            for mean, expected in zip(results, reference):
                assert mean.shape == expected.shape
                assert np.array_equal(mean, expected)

            # Removing the lifetime moment filter, changing the estimator or
            # the type and attaching the filter again does not give a volume
            # tally with a track-length estimator
            with pytest.raises(AllocationError,
                               match=exactly(FILTERS_REFUSED)):
                pointwise.filters = [energy]
            with pytest.raises(AllocationError,
                               match=exactly(ESTIMATOR_REFUSED)):
                pointwise.estimator = 'tracklength'
            pointwise.filters = [energy, lifetime]
            with pytest.raises(AllocationError,
                               match=exactly(FILTERS_REFUSED)):
                track.filters = [mesh_surface]
            with pytest.raises(AllocationError, match=exactly(TYPE_REFUSED)):
                track.type = 'volume'
            track.filters = [mesh_surface, track_lifetime]
            check_unchanged()
            check_input_errors()

            # A tally without a lifetime moment filter may change its filters
            other.filters = [coarse]
            assert other.filters == [coarse]
            other.filters = [energy, coarse, energy]
            assert other.filters == [energy, coarse]
            other.filters = []
            assert other.filters == []
            check_input_errors()
        finally:
            openmc.lib.simulation_finalize()

        # After the simulation is finalized every change of the filters is
        # accepted
        check_input_errors()
        pointwise.filters = [energy]
        assert pointwise.filters == [energy]
        pointwise.filters = [lifetime, energy]
        assert pointwise.filters == [lifetime, energy]
        track.filters = [mesh_surface]
        assert track.filters == [mesh_surface]
        other.filters = [energy, unused]
        assert other.filters == [energy, unused]
    finally:
        lifetime_tallies_model.finalize_lib()


INT_MAX = 2**31 - 1
ORDER_INVALID = f'Lifetime moment order must be less than {INT_MAX}.'


def test_lifetime_moment_filter_lib_order_int_max(lifetime_tallies_model):
    # The number of bins of an order of INT_MAX would overflow an int
    lifetime_tallies_model.init_lib(output=False, threads=1)
    try:
        xml_filter = openmc.lib.filters[11]
        api_filter = openmc.lib.LifetimeMomentFilter(1)

        def check_refused(lib_filter, order):
            with pytest.raises(InvalidArgumentError,
                               match=exactly(ORDER_INVALID)):
                lib_filter.order = INT_MAX
            assert lib_filter.order == order
            assert lib_filter.n_bins == order + 1

        check_refused(xml_filter, 2)
        check_refused(api_filter, 1)
        with pytest.raises(InvalidArgumentError, match=exactly(ORDER_INVALID)):
            openmc.lib.LifetimeMomentFilter(INT_MAX)

        # The largest order whose number of bins fits is accepted
        api_filter.order = INT_MAX - 1
        assert api_filter.order == INT_MAX - 1
        assert api_filter.n_bins == INT_MAX
        api_filter.order = 1

        openmc.lib.simulation_init()
        try:
            # While the simulation is initialized an order of INT_MAX is
            # still an invalid argument, not a change of order
            check_refused(xml_filter, 2)
            check_refused(api_filter, 1)
            with pytest.raises(AllocationError, match=exactly(ORDER_REFUSED)):
                api_filter.order = INT_MAX - 1
            assert api_filter.order == 1
            assert openmc.lib.tallies[7].results.shape == (3, 1, 3)
        finally:
            openmc.lib.simulation_finalize()

        check_refused(xml_filter, 2)
        check_refused(api_filter, 1)
    finally:
        lifetime_tallies_model.finalize_lib()
