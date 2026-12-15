import hashlib
from http.client import HTTPException
import os
from pathlib import Path
import shutil
import tempfile
import urllib.request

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


# Keep the revision and hashes together when updating these regression assets.
_XDG_ASSET_REVISION = "fbe7e69b135235129f4417bfa45087a98e5fa18e"
_XDG_ASSET_URL = (
    "https://raw.githubusercontent.com/xdg-org/xdg_test_files/"
    f"{_XDG_ASSET_REVISION}"
)


def _retrieve_remote_asset(url, relative_path, expected_sha256):
    """Return a verified asset, downloading atomically on a cache miss.

    Existing files must match the expected SHA-256. Downloads use unique
    temporary files in the destination directory so concurrent workers never
    read a partial download. Retrieval uses one attempt with a 10-second
    timeout per blocking operation.
    """
    def verify_file(path):
        """Return whether the asset matches the expected hash."""
        if not path.exists():
            return False
        with path.open('rb') as asset:
            actual_sha256 = hashlib.file_digest(asset, 'sha256').hexdigest()
        return actual_sha256 == expected_sha256

    local_path = Path(__file__).parent / relative_path
    # provide local path if it exists and has the correct hash
    if verify_file(local_path):
        return local_path

    # attempt to retrieve the asset from the remote URL
    temporary_path = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=local_path.parent, prefix=f'.{local_path.name}.',
            suffix='.tmp', delete=False
        ) as asset:
            temporary_path = Path(asset.name)
            with urllib.request.urlopen(url, timeout=10) as response:
                shutil.copyfileobj(response, asset)

        if not verify_file(temporary_path):
            raise ValueError(f"SHA-256 mismatch: expected {expected_sha256}")
        os.replace(temporary_path, local_path)
        return local_path
    except (OSError, HTTPException, ValueError) as exc:
        raise RuntimeError(
            f"Failed to retrieve {local_path} from {url}: {exc}"
        ) from exc
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)


@pytest.fixture()
def exodus_pincell_path():
    relative_path = "regression_tests/cad_geom/common/external/pincell-implicit.exo"
    asset_url = f"{_XDG_ASSET_URL}/pincell-implicit.exo"
    checksum = "b50b643f86db62887c867ce8c7d9ba09d6264fbde3b4096f16ebd10ecc8d23b5"
    return _retrieve_remote_asset(asset_url, relative_path, checksum)


@pytest.fixture()
def h5m_pincell_path():
    relative_path = "regression_tests/cad_geom/common/external/pincell.h5m"
    asset_url = f"{_XDG_ASSET_URL}/pincell.h5m"
    checksum = "d4deb54d6351e360f73ca1cd53ab85fc5c081edc6136470ef2691b7e581680a5"
    return _retrieve_remote_asset(asset_url, relative_path, checksum)


@pytest.fixture()
def jezebel_tets_exodus():
    relative_path = "regression_tests/cad_geom/volumetric_mesh/jezebel.exo"
    asset_url = f"{_XDG_ASSET_URL}/jezebel.exo"
    checksum = "103bd7af8a789c3bfb09d37281ddd75a934c0ab3708f6385b9554d74e39ccff9"
    return _retrieve_remote_asset(asset_url, relative_path, checksum)


@pytest.fixture()
def jezebel_tets_h5m():
    relative_path = "regression_tests/cad_geom/volumetric_mesh/jezebel.h5m"
    asset_url = f"{_XDG_ASSET_URL}/jezebel.h5m"
    checksum = "d370d1b9bc95db3769da576ff1fdc332b605c6df187db0d795848364dccc76ed"
    return _retrieve_remote_asset(asset_url, relative_path, checksum)
