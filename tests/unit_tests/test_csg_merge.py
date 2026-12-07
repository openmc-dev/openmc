import openmc
from tools.csg_merge.parser import parse_file
from tools.csg_merge.resolver import compute_shifts


def test_no_id_collision_after_shift(tmp_path):
    a = tmp_path / "a.py"
    a.write_text("""
import openmc
fuel_a = openmc.Material(material_id=1)
cell_a = openmc.Cell(cell_id=1, fill=fuel_a)
""")
    b = tmp_path / "b.py"
    b.write_text("""
import openmc
fuel_b = openmc.Material(material_id=1)
cell_b = openmc.Cell(cell_id=1, fill=fuel_b)
""")
    obj_a, _, _ = parse_file(str(a))
    obj_b, _, _ = parse_file(str(b))
    shift_a, shift_b = compute_shifts((obj_a, [], []), (obj_b, [], []))

    ids_a = {(i["type"], i["explicit_id"]) for i in obj_a.values() if i["explicit_id"]}
    ids_b = {(i["type"], i["explicit_id"] + shift_b.object_shifts.get(i["type"], 0))
             for i in obj_b.values() if i["explicit_id"]}
    assert ids_a.isdisjoint(ids_b)
