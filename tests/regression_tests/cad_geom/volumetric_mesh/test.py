import pytest
import openmc.lib

from tests.testing_harness import PyAPITestHarness


pytestmark = pytest.mark.skipif(
    not openmc.lib.feature_enabled('xdg-libmesh'),
    reason="XDG Libmesh backend not enabled"
)

@pytest.fixture()
def jezebel_model():

    def _model(mesh_library, mesh_file):
        openmc.reset_auto_ids()
        model = openmc.Model()

        # Create plutonium metal material
        pu = openmc.Material(material_id=1)
        pu.set_density('sum')
        pu.add_nuclide('Pu239', 3.7047e-02)
        pu.add_nuclide('Pu240', 1.7512e-03)
        pu.add_nuclide('Pu241', 1.1674e-04)
        pu.add_element('Ga', 1.3752e-03)
        pu.name = 'fuel'
        model.materials = [pu]

        xdg_mesh = openmc.UnstructuredMesh(mesh_file, library=mesh_library)
        xdg_mesh.interface = 'xdg'
        xdg_univ = openmc.XDGUniverse(xdg_mesh)
        xdg_univ.type = 'surface_mesh'
        xdg_univ.auto_geom_ids = True

        csg_box = openmc.model.RectangularParallelepiped(*(-10, 10)*3, boundary_type='vacuum')
        csg_cell = openmc.Cell(fill=xdg_univ, region=-csg_box)
        model.geometry = openmc.Geometry([csg_cell])

        settings = openmc.Settings()
        settings.particles = 1_000
        settings.batches = 20
        settings.inactive = 10
        model.settings = settings

        return model

    return _model


@pytest.mark.parametrize("mesh_library,mesh_fixture", [
    ('moab', 'jezebel_tets_h5m'),
    ('libmesh', 'jezebel_tets_exodus')
])
def test_tet_mesh(request, mesh_library, mesh_fixture, jezebel_model):
    if not openmc.lib.feature_enabled(f'xdg-{mesh_library}'):
        pytest.skip(reason=f"XDG {mesh_library} backend not enabled")
    # evaluate mesh file fixture to ensure existance
    mesh_file = request.getfixturevalue(mesh_fixture)
    input_file = f'inputs-xdg-{mesh_library}.dat'
    harness = PyAPITestHarness('statepoint.20.h5',
                               inputs_true=input_file,
                               model=jezebel_model(mesh_library, mesh_file))
    harness.main()