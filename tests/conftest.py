import os
import hashlib
from pathlib import Path

import pytest
import openmc
import openmc.lib

from tests.regression_tests import config as regression_config

# MD5 hash of the official NNDC HDF5 cross_sections.xml file.
# Generated via: md5sum /path/to/nndc_hdf5/cross_sections.xml
_NNDC_XS_MD5 = "2d00773012eda670bc9f95d96a31c989"

# Collected during pytest_configure, displayed at start and end of session
_environment_warnings = []


def _check_build_environment():
    """Check STRICT_FP and cross section data, collecting any warnings."""
    if not openmc.lib.feature_enabled('strict_fp'):
        _environment_warnings.append(
            "OpenMC was NOT built with -DOPENMC_ENABLE_STRICT_FP=on. "
            "Regression test results may not match reference values due to "
            "compiler floating-point optimizations. Rebuild with "
            "-DOPENMC_ENABLE_STRICT_FP=on for reproducible results."
        )

    xs_path = os.environ.get("OPENMC_CROSS_SECTIONS")
    if not xs_path:
        _environment_warnings.append(
            "OPENMC_CROSS_SECTIONS environment variable is not set. "
            "Regression tests require the NNDC HDF5 cross section data."
        )
    elif not os.path.isfile(xs_path):
        _environment_warnings.append(
            f"OPENMC_CROSS_SECTIONS ({xs_path}) is not a valid file path. "
            "Regression tests require the NNDC HDF5 cross section data."
        )
    else:
        with open(xs_path, "rb") as f:
            md5 = hashlib.md5(f.read()).hexdigest()
        if md5 != _NNDC_XS_MD5:
            _environment_warnings.append(
                f"OPENMC_CROSS_SECTIONS ({xs_path}) does not match the "
                "official NNDC HDF5 dataset. Regression tests expect the "
                "NNDC data; results may differ with other cross section "
                "libraries."
            )


def pytest_addoption(parser):
    parser.addoption('--exe')
    parser.addoption('--mpi', action='store_true')
    parser.addoption('--mpiexec')
    parser.addoption('--mpi-np')
    parser.addoption('--update', action='store_true')
    parser.addoption('--build-inputs', action='store_true')
    parser.addoption('--event', action='store_true')


def pytest_configure(config):
    opts = ['exe', 'mpi', 'mpiexec', 'mpi_np', 'update', 'build_inputs', 'event']
    for opt in opts:
        if config.getoption(opt) is not None:
            regression_config[opt] = config.getoption(opt)

    _check_build_environment()


def _print_environment_warnings(terminalreporter):
    """Print environment warnings as a visible section."""
    if _environment_warnings:
        terminalreporter.section("OpenMC Environment Warnings")
        for msg in _environment_warnings:
            terminalreporter.line(f"WARNING: {msg}", yellow=True)
        terminalreporter.line("")


def pytest_sessionstart(session):
    """Print environment warnings at the start of the test session."""
    _print_environment_warnings(session.config.pluginmanager.get_plugin(
        "terminalreporter"))


def pytest_terminal_summary(terminalreporter, exitstatus, config):
    """Reprint environment warnings at the end so they aren't missed."""
    _print_environment_warnings(terminalreporter)


@pytest.fixture
def run_in_tmpdir(tmpdir):
    orig = tmpdir.chdir()
    try:
        yield
    finally:
        orig.chdir()

@pytest.fixture(scope="module")
def endf_data():
    return os.environ['OPENMC_ENDF_DATA']

@pytest.fixture(scope='session')
def ww_files():
    """Canonical neutron and photon weight-window test data paths."""
    root = Path(__file__).parent / 'regression_tests' / 'weightwindows'
    return (root / 'ww_n.txt', root / 'ww_p.txt')


@pytest.fixture(scope='session', autouse=True)
def resolve_paths():
    with openmc.config.patch('resolve_paths', False):
        yield


@pytest.fixture(scope='session', autouse=True)
def disable_depletion_multiprocessing_under_mpi():
    """Fork-based depletion multiprocessing may deadlock if MPI is active."""
    if not regression_config['mpi']:
        yield
        return

    from openmc.deplete import pool

    original_setting = pool.USE_MULTIPROCESSING
    pool.USE_MULTIPROCESSING = False
    try:
        yield
    finally:
        pool.USE_MULTIPROCESSING = original_setting

@pytest.fixture()
def dagmc_pincell_path(request):
    test_dir = Path(__file__).parent
    dagmc_file = (test_dir / "regression_tests/cad_geom/common/pincell/dagmc.h5m").resolve()
    return dagmc_file


@pytest.fixture()
def exodus_pincell_path(request):
    test_dir = Path(__file__).parent
    xdg_file = (test_dir / "regression_tests/cad_geom/common/external/pincell-implicit.exo").resolve()
    # if this path does not exist, retrieve it from the XDG test file repository
    if not xdg_file.exists():
        import urllib.request
        url = "https://github.com/xdg-org/xdg_test_files/raw/main/pincell-implicit.exo"
        urllib.request.urlretrieve(url, xdg_file)
        # if the retrieval failed, raise an error
        if not xdg_file.exists():
            raise RuntimeError(f"Failed to retrieve {xdg_file} from {url}")
    return xdg_file

@pytest.fixture()
def h5m_pincell_path(request):
    test_dir = Path(__file__).parent
    h5m_file = (test_dir / "regression_tests/cad_geom/common/external/pincell.h5m").resolve()
    # if this path does not exist, retrieve it from the DAGMC test file repository
    if not h5m_file.exists():
        import urllib.request
        url = "https://github.com/xdg-org/xdg_test_files/raw/main/pincell.h5m"
        urllib.request.urlretrieve(url, h5m_file)
        # if the retrieval failed, raise an error
        if not h5m_file.exists():
            raise RuntimeError(f"Failed to retrieve {h5m_file} from {url}")
    return h5m_file


@pytest.fixture()
def jezebel_tets_exodus(request):
    test_dir = Path(__file__).parent
    mesh_file = (test_dir / "regression_tests/cad_geom/volumetric_mesh/jezebel.exo").resolve()
    # if this path does not exist, retrieve it from the DAGMC test file repository
    if not mesh_file.exists():
        import urllib.request
        url = "https://github.com/xdg-org/xdg_test_files/raw/main/jezebel.exo"
        urllib.request.urlretrieve(url, mesh_file)
        # if the retrieval failed, raise an error
        if not mesh_file.exists():
            raise RuntimeError(f"Failed to retrieve {mesh_file} from {url}")
    return mesh_file


@pytest.fixture()
def jezebel_tets_h5m(request):
    test_dir = Path(__file__).parent
    mesh_file = (test_dir / "regression_tests/cad_geom/volumetric_mesh/jezebel.h5m").resolve()
    # if this path does not exist, retrieve it from the DAGMC test file repository
    if not mesh_file.exists():
        import urllib.request
        url = "https://github.com/xdg-org/xdg_test_files/raw/main/jezebel.h5m"
        urllib.request.urlretrieve(url, mesh_file)
        # if the retrieval failed, raise an error
        if not mesh_file.exists():
            raise RuntimeError(f"Failed to retrieve {mesh_file} from {url}")
    return mesh_file
