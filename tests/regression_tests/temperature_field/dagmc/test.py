import pytest
import openmc
from openmc.utility_funcs import change_directory

from tests.temperature_field import dagmc_nested_cubes_reflective
from tests.testing_harness import PyAPITestHarness


pytestmark = pytest.mark.skipif(
    not openmc.lib.feature_enabled('dagmc'),
    reason="DAGMC CAD geometry is not enabled.")


@pytest.mark.parametrize("mesh_type", ["structured", "unstructured_xdg"])
def test_temperature_field(mesh_type):
    if mesh_type == "unstructured_xdg" and not openmc.lib.feature_enabled('xdg'):
        pytest.skip("XDG interface is not enabled in this build.")

    msh_path = None if mesh_type != "unstructured_xdg" else "./field_test_mesh.e"
    with change_directory(mesh_type):
        harness = PyAPITestHarness('statepoint.20.h5', dagmc_nested_cubes_reflective(
            "nested_cubes_cell_reflecting.h5m", xdg_mesh_path=msh_path
        ))
        harness.main()
