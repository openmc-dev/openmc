"""Python API tests for MeshAngularFilter, which bins tally events by
direction using a UnitSpherePointset angular mesh. Tests that run a
simulation are in tests/regression_tests/filter_meshangular.

"""

import numpy as np
import pytest

import openmc


# six axis directions
OCTAHEDRON = np.array([
    [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0], [0.0, -1.0, 0.0],
    [0.0, 0.0, 1.0], [0.0, 0.0, -1.0],
])


def _rotation_matrix(alpha, beta):
    """Rotation by alpha about z followed by rotation by beta about x 
    (in radians)."""
    rz = np.array([[np.cos(alpha), -np.sin(alpha), 0.0],
                   [np.sin(alpha), np.cos(alpha), 0.0],
                   [0.0, 0.0, 1.0]])
    rx = np.array([[1.0, 0.0, 0.0],
                   [0.0, np.cos(beta), -np.sin(beta)],
                   [0.0, np.sin(beta), np.cos(beta)]])
    return rx @ rz


def test_rejects_spatial_mesh():
    mesh = openmc.RegularMesh()
    mesh.dimension = (2, 2, 2)
    mesh.lower_left = (0.0, 0.0, 0.0)
    mesh.upper_right = (1.0, 1.0, 1.0)
    with pytest.raises(TypeError):
        openmc.MeshAngularFilter(mesh)

    filt = openmc.MeshAngularFilter(openmc.UnitSpherePointset(OCTAHEDRON))
    with pytest.raises(TypeError):
        filt.mesh = mesh


def test_xml_roundtrip():
    mesh = openmc.UnitSpherePointset(OCTAHEDRON)
    filt = openmc.MeshAngularFilter(mesh)
    rotation = _rotation_matrix(0.3, 0.2)
    filt.rotation = rotation

    elem = filt.to_xml_element()
    assert elem.get('type') == 'meshangular'
    new_filt = openmc.Filter.from_xml_element(elem, meshes={mesh.id: mesh})
    assert isinstance(new_filt, openmc.MeshAngularFilter)
    assert new_filt.id == filt.id
    assert new_filt.mesh is mesh
    np.testing.assert_allclose(new_filt.rotation, rotation)
