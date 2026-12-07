"""
Парсер Python-скриптов OpenMC на LibCST.
Собирает объекты (Material, Cell, Surface, Universe) и рёбра ссылок.

Версия: Уровень 1 (warnings о необработанных связках) +
         Уровень 2 (рёбра для add_cell/add_cells).
"""
import libcst as cst
from typing import Dict, List, Optional, Set, Tuple


# ---------- Известные подклассы Surface ----------
# В OpenMC почти никто не пишет openmc.Surface(...) — пишут openmc.Sphere(...).
SURFACE_TYPES: Set[str] = {
    "Surface", "Sphere", "ZCylinder", "XCylinder", "YCylinder",
    "XPlane", "YPlane", "ZPlane", "Plane",
    "RCC", "Box", "Cone", "Quadric", "Torus",
    "XGeneralPlane", "YGeneralPlane", "ZGeneralPlane",
    "XAlignedCylinder", "YAlignedCylinder", "ZAlignedCylinder",
    "XConeOneSided", "YConeOneSided", "ZConeOneSided",
}

# ---------- Методы-связки (создают структурные связи между объектами) ----------
LINKING_METHODS: Set[str] = {
    "add_cell", "add_cells", "add_universe", "add_universes",
    "add_surface", "add_surfaces",
}

# Методы, которые НЕ являются связками (данные), чтобы не путать
NON_LINKING_METHODS: Set[str] = {
    "add_nuclide", "add_element", "add_material", "add_component",
    "set_density", "add_s_alpha_beta",
}


class OpenMCParser(cst.CSTVisitor):
    """Собирает объекты OpenMC и рёбра ссылок из Python-модуля."""

    def __init__(self):
        self.objects: Dict[str, dict] = {}  # var_name -> {type, explicit_id}
        self.edges: List[dict] = []         # {source, target, ref_type}
        self.warnings: List[str] = []       # предупреждения

    # ---------- 1. Обработка присваиваний ----------
    def visit_Assign(self, node: cst.Assign) -> Optional[bool]:
        if len(node.targets) != 1:
            return True

        target = node.targets[0].target

        # Случай 1: var = openmc.Xxx(...)
        if isinstance(target, cst.Name):
            var_name = target.value
            if isinstance(node.value, cst.Call):
                self._handle_call_assign(var_name, node.value)
            return True

        # Случай 2: obj.attr = value (например, cell.fill = fuel)
        if isinstance(target, cst.Attribute) and isinstance(target.value, cst.Name):
            source_var = target.value.value
            attr_name = target.attr.value

            if attr_name == "fill" and isinstance(node.value, cst.Name):
                self.edges.append({
                    "source": source_var,
                    "target": node.value.value,
                    "ref_type": "fill",
                })
            elif attr_name == "region":
                for name in self._extract_names(node.value):
                    self.edges.append({
                        "source": source_var,
                        "target": name,
                        "ref_type": "region",
                    })
        return True

    def _handle_call_assign(self, var_name: str, call: cst.Call):
        """Если справа вызов openmc.Xxx(...), регистрируем объект."""
        if not isinstance(call.func, cst.Attribute):
            return
        if not (isinstance(call.func.value, cst.Name) and
                call.func.value.value == "openmc"):
            return

        obj_type_raw = call.func.attr.value

        # Распознавание подклассов Surface
        if obj_type_raw in SURFACE_TYPES:
            obj_type = "Surface"
        elif obj_type_raw in ("Material", "Cell", "Universe"):
            obj_type = obj_type_raw
        else:
            return  # неизвестный тип — пропускаем

        # Ищем явный ID в аргументах
        id_arg_names = {
            "Material": "material_id",
            "Cell": "cell_id",
            "Surface": "surface_id",
            "Universe": "universe_id",
        }
        id_arg = id_arg_names[obj_type]
        explicit_id = None

        for arg in call.args:
            if arg.keyword and arg.keyword.value == id_arg:
                if isinstance(arg.value, cst.Integer):
                    explicit_id = int(arg.value.value)
                break

        self.objects[var_name] = {
            "type": obj_type,
            "explicit_id": explicit_id,
        }

        # Ищем ссылки в аргументах конструктора
        for arg in call.args:
            if not arg.keyword:
                continue
            kw = arg.keyword.value
            if kw == "fill" and isinstance(arg.value, cst.Name):
                self.edges.append({
                    "source": var_name,
                    "target": arg.value.value,
                    "ref_type": "fill",
                })
            elif kw == "region":
                for name in self._extract_names(arg.value):
                    self.edges.append({
                        "source": var_name,
                        "target": name,
                        "ref_type": "region",
                    })

    def _extract_names(self, expr: cst.BaseExpression) -> List[str]:
        """Рекурсивно извлекает все Name из выражения (region, add_cells, universes)."""
        names: List[str] = []
        if isinstance(expr, cst.Name):
            names.append(expr.value)
        elif isinstance(expr, cst.UnaryOperation):
            names.extend(self._extract_names(expr.expression))
        elif isinstance(expr, cst.BinaryOperation):
            names.extend(self._extract_names(expr.left))
            names.extend(self._extract_names(expr.right))
        elif isinstance(expr, cst.List):
            for el in expr.elements:
                if el.value is not None:
                    names.extend(self._extract_names(el.value))
        elif isinstance(expr, cst.Tuple):
            for el in expr.elements:
                if el.value is not None:
                    names.extend(self._extract_names(el.value))
        elif isinstance(expr, cst.Set):
            for el in expr.elements:
                if el.value is not None:
                    names.extend(self._extract_names(el.value))
        return names

    # ---------- 2. Обработка вызовов методов (add_cell и т.д.) ----------
    def visit_Call(self, node: cst.Call) -> Optional[bool]:
        """
        Обрабатывает universe.add_cell(cell), universe.add_cells([c1, c2]).
        Для остальных LINKING_METHODS — выдаёт warning (Уровень 1).
        """
        if not isinstance(node.func, cst.Attribute):
            return True

        method = node.func.attr.value
        owner = node.func.value

        # --- УРОВЕНЬ 2: строим рёбра для add_cell/add_cells ---
        if method in ("add_cell", "add_cells"):
            if not isinstance(owner, cst.Name):
                self.warnings.append(
                    f"method '{method}' called on complex expression — edge missing"
                )
                return True
            owner_name = owner.value

            for arg in node.args:
                # Поддержка positional и keyword-аргументов: add_cell(cell), add_cell(cell=cell)
                for name in self._extract_names(arg.value):
                    self.edges.append({
                        "source": owner_name,
                        "target": name,
                        "ref_type": "add_cell",
                    })
            return True

        # --- УРОВЕНЬ 1: предупреждаем о необработанных связках ---
        if method in LINKING_METHODS and method not in NON_LINKING_METHODS:
            owner_name = owner.value if isinstance(owner, cst.Name) else "<expr>"
            self.warnings.append(
                f"linking method '{method}' on '{owner_name}' not processed — "
                f"edge missing (graph may be incomplete)"
            )

        return True


def parse_file(filepath: str) -> Tuple[Dict, List, List[str]]:
    """Парсит .py файл и возвращает (objects, edges, warnings)."""
    with open(filepath, "r", encoding="utf-8") as f:
        source = f.read()
    tree = cst.parse_module(source)
    parser = OpenMCParser()
    tree.visit(parser)

    # Проверка висячих рёбер
    for edge in parser.edges:
        if edge["source"] not in parser.objects:
            parser.warnings.append(
                f"edge source '{edge['source']}' not found in objects"
            )
        if edge["target"] not in parser.objects:
            parser.warnings.append(
                f"edge target '{edge['target']}' not found in objects"
            )

    return parser.objects, parser.edges, parser.warnings


# ---------- Демо-запуск ----------
if __name__ == "__main__":
    import sys

    if len(sys.argv) < 2:
        print("Usage: python parser.py <openmc_script.py>")
        sys.exit(1)

    filepath = sys.argv[1]
    objects, edges, warnings = parse_file(filepath)

    print("=" * 60)
    print("OBJECTS FOUND:")
    print("=" * 60)
    for name, info in objects.items():
        print(f"  {name}: type={info['type']}, explicit_id={info['explicit_id']}")

    print("\n" + "=" * 60)
    print("REFERENCE EDGES:")
    print("=" * 60)
    for edge in edges:
        print(f"  {edge['source']} --[{edge['ref_type']}]--> {edge['target']}")

    if warnings:
        print("\n" + "=" * 60)
        print("WARNINGS:")
        print("=" * 60)
        for w in warnings:
            print(f"  ! {w}")
