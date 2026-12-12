from pathlib import Path

import h5py
import numpy as np
import openmc

from tests.regression_tests import config


def test_random_ray_lost_particles(run_in_tmpdir):
    # Two-group library whose lowest energy bound is above 0 eV
    groups = openmc.mgxs.EnergyGroups([1e-5, 1e3, 2e7])
    xsdata = openmc.XSdata('mat', groups)
    xsdata.order = 0
    xsdata.set_total([1.0, 1.0])
    xsdata.set_absorption([0.5, 0.5])
    xsdata.set_scatter_matrix(np.array([[[0.4], [0.1]], [[0.0], [0.5]]]))
    mgxs_library = openmc.MGXSLibrary(groups)
    mgxs_library.add_xsdata(xsdata)
    mgxs_library.export_to_hdf5('mgxs.h5')

    mat = openmc.Material()
    mat.set_density('macro', 1.0)
    mat.add_macroscopic('mat')

    model = openmc.Model()
    model.materials = openmc.Materials([mat])
    model.materials.cross_sections = 'mgxs.h5'

    # Reflective box with a notch in one wall that no cell fills, so that rays
    # entering the notch are lost
    box = openmc.model.RectangularParallelepiped(
        -5.0, 5.0, -5.0, 5.0, -5.0, 5.0, boundary_type='reflective')
    notch = openmc.model.RectangularParallelepiped(
        4.0, 5.0, -1.0, 1.0, -1.0, 1.0)
    cell = openmc.Cell(fill=mat, region=-box & +notch)
    model.geometry = openmc.Geometry([cell])

    model.settings.run_mode = 'fixed source'
    model.settings.energy_mode = 'multi-group'
    model.settings.batches = 4
    model.settings.inactive = 2
    model.settings.particles = 50
    model.settings.max_lost_particles = 100_000
    model.settings.rel_max_lost_particles = 0.99
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(),
        energy=openmc.stats.Discrete([1e6], [1.0])
    )
    model.settings.random_ray['distance_inactive'] = 10.0
    model.settings.random_ray['distance_active'] = 50.0
    model.settings.random_ray['ray_source'] = openmc.IndependentSource(
        space=openmc.stats.Box((-5.0, -5.0, -5.0), (5.0, 5.0, 5.0)))

    # Losing a ray should write a particle restart file rather than aborting
    # the simulation while resampling the external source
    kwargs = {'openmc_exec': config['exe']}
    if config['mpi']:
        kwargs['mpi_args'] = [config['mpiexec'], '-n', config['mpi_np']]
    model.run(**kwargs)

    lost_particle_files = list(Path.cwd().glob('particle_*.h5'))
    assert lost_particle_files

    # The restart file holds a default source site for a lost ray
    with h5py.File(lost_particle_files[0]) as fh:
        assert fh['energy'][()] == 0.0
