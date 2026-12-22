from contextlib import contextmanager
from pathlib import Path
import os
import shutil
import subprocess
import textwrap

import openmc
import openmc.lib
import pytest

from tests.regression_tests import config
from tests.testing_harness import PyAPITestHarness

pytestmark = pytest.mark.skipif(
    not openmc.lib.feature_enabled('dagmc') and not openmc.lib.feature_enabled('xdg'),
    reason="CAD geometry features are not enabled"
)

@pytest.fixture
def cpp_driver(request):
    """Compile the external source"""

    @contextmanager
    def _driver(interface):
        if interface == "dagmc":
            source_file = 'dagmc_geom.cpp'
            precompiler_var = ""
        elif interface == "xdg-moab":
            source_file = 'xdg_geom.cpp'
            precompiler_var = "OPENMC_XDG_TEST_LIBRARY_MOAB"
        elif interface == "xdg-libmesh":
            source_file = 'xdg_geom.cpp'
            precompiler_var = "OPENMC_XDG_TEST_LIBRARY_LIBMESH"
        else:
            raise ValueError(f"Unknown interface: {interface}")

        # Get build directory and write CMakeLists.txt file
        openmc_dir = Path(str(request.config.rootdir)) / 'build'
        with open('CMakeLists.txt', 'w') as f:
            f.write(textwrap.dedent("""
                cmake_minimum_required(VERSION 3.10 FATAL_ERROR)
                project(openmc_cpp_driver CXX)
                find_package(OpenMC REQUIRED HINTS {})
                add_library(cad_geom SHARED {})
                target_compile_definitions(cad_geom PUBLIC {})
                target_link_libraries(cad_geom OpenMC::libopenmc)
                add_executable(main main.cpp)
                target_link_libraries(main OpenMC::libopenmc cad_geom)
                target_compile_features(main PUBLIC cxx_std_14)
                set(CMAKE_CXX_FLAGS "-pedantic-errors")
                """.format(openmc_dir, source_file, precompiler_var)))

        # Create temporary build directory and change to there
        local_builddir = Path('build')
        local_builddir.mkdir(exist_ok=True)
        os.chdir(local_builddir)

        mpi_arg = "On" if config['mpi'] else "Off"

        try:
            # Run cmake/make to build the shared libary
            subprocess.run(['cmake', os.path.pardir, f'-DOPENMC_USE_MPI={mpi_arg}'], check=True)
            subprocess.run(['make'], check=True)
            os.chdir(os.path.pardir)

            yield "./build/main"

        finally:
            # Remove local build directory when test is complete
            shutil.rmtree('build')
            os.remove('CMakeLists.txt')

    return _driver


@pytest.fixture
def model(h5m_pincell_path, exodus_pincell_path):

    def _model(interface):
        openmc.reset_auto_ids()
        model = openmc.model.Model()
        # Settings
        model.settings.batches = 5
        model.settings.inactive = 0
        model.settings.particles = 100
        source_box = openmc.stats.Box([-4, -4, -4],
                                    [ 4,  4,  4])
        source = openmc.IndependentSource(space=source_box)
        model.settings.source = source
        model.settings.temperature['default'] = 293

        # Materials
        u235 = openmc.Material(name="fuel")
        u235.add_nuclide('U235', 1.0, 'ao')
        u235.set_density('g/cc', 11)
        u235.id = 40

        water = openmc.Material(name="water")
        water.add_nuclide('H1', 2.0, 'ao')
        water.add_nuclide('O16', 1.0, 'ao')
        water.set_density('g/cc', 1.0)
        water.add_s_alpha_beta('c_H_in_H2O')
        water.id = 41
        mats = openmc.Materials([u235, water])
        model.materials = mats

        # Geometry (dummy geometry to be replaced by external CAD geometry)
        # this geometry is never used, but is required to make sure nuclear data
        # is loaded correctly for the CAD geometry that is eventually used.
        surface = openmc.Sphere(r=10, boundary_type='vacuum')
        inside = openmc.Cell(region=-surface, fill=u235)
        inside.temperature = 300
        outside = openmc.Cell(region=+surface, fill=water)
        outside.temperature = 300

        if interface == 'dagmc':
            cad_univ = openmc.DAGMCUniverse(h5m_pincell_path.name)
        if 'xdg' in interface:
            if 'moab' in interface:
                xdg_mesh = openmc.UnstructuredMesh(h5m_pincell_path.name)
            else:
                xdg_mesh = openmc.UnstructuredMesh(exodus_pincell_path.name)
            xdg_mesh.interface = 'xdg'
            cad_univ = openmc.XDGUniverse(xdg_mesh)

        model.geometry = openmc.Geometry(cad_univ)

        # Tallies
        tally = openmc.Tally()
        tally.scores = ['total']
        tally.filters = [openmc.CellFilter(1)]
        model.tallies = [tally]

        return model

    return _model


class ExternalDAGMCTest(PyAPITestHarness):
    def __init__(self, executable, statepoint_name, model, inputs_true):
        super().__init__(statepoint_name, model, inputs_true=inputs_true)
        self.executable = executable

    def _run_openmc(self):
        """
        Just test if results generated with the external C++ API are
        self-consistent with the internal python API.
        We generate the "truth" results with the python API but
        the main test produces the results file by running the
        executable compiled from main.cpp. This future-proofs
        the test - we only care that the two routes are equivalent.
        """
        if config['update']:
            # Generate the results file with internal python API
            openmc.run(openmc_exec=config['exe'], event_based=config['event'])
        elif config['mpi']:
            mpi_args = [config['mpiexec'], '-n', config['mpi_np']]
            # Run main cpp executable with MPI
            openmc.run(openmc_exec=self.executable,
                       mpi_args=mpi_args,
                       event_based=config['event'])
        else:
            # Run main cpp executable
            openmc.run(openmc_exec=self.executable,
                       event_based=config['event'])


@pytest.mark.parametrize("interface", ['dagmc', 'xdg-moab', 'xdg-libmesh'])
def test_external_dagmc(cpp_driver, model, interface):
    if not openmc.lib.feature_enabled(interface):
        pytest.skip(f"{interface} not enabled in OpenMC")
    test_model = model(interface)
    inputs = f'inputs_true_{interface.replace("-", "_")}.dat'
    with cpp_driver(interface) as driver:
        harness = ExternalDAGMCTest(driver,
                                    'statepoint.5.h5',
                                    test_model,
                                    inputs_true=inputs)
        harness.main()
