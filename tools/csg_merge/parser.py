"""
Парсер Python-скриптов OpenMC на LibCST.
Собирает объекты (Material, Cell, Surface, Universe) и рёбра ссылок.

Версия: Уровень 1 (warnings о необработанных связках) +
         Уровень 2 (рёбра для add_cell/add_cells).
Исправлено по замечаниям CodeRabbit (edge cases).
"""
import libcst as cst
from typing import Dict, List, Optional, Set, Tuple

# ---------- Известные подклассы Surface ----------
SURFACE_TYPES: Set[str] = {
    "Surface", "Sphere", "ZCylinder", "XCylinder", "YCylinder",
    "XPlane", "YPlane", "ZPlane", "Plane",
    "RCC", "Box", "Cone", "Quadric", "Torus",
    "XGeneralPlane", "YGeneralPlane", "ZGeneralPlane",
    "XAlignedCylinder", "YAlignedCylinder", "ZAlignedCylinder",
    "XConeOneSided", "YConeOneSided", "ZConeOneSided",
    # Добавлено по замечанию CodeRabbit
    "XCone", "YCone", "ZCone", "XTorus", "YTorus", "ZTorus",
}

# ---------- Методы-связки ----------
LINKING_METHODS: Set[str] = {
    "add_cell", "add_cells", "add_universe", "add_universes",
    "add_surface", "add_surfaces",
}

NON_LINKING_METHODS: Set[str] = {
    "add_nuclide", "add_element", "add_material", "add_component",
    "set_density", "add_s_alpha_beta",
}


class OpenMCParser(cst.CSTVisitor):
    """Собирает объекты OpenMC и рёбра ссылок из Python-модуля."""

    def __init__(self):
        self.objects: Dict[str, dict] = {}
        self.edges: List[dict] = []
        self.warnings: List[str] = []

    def _extract_names(self, expr: cst.BaseExpression) -> List[str]:
        """Рекурсивно извлекает все Name из выражения (region, add_cells, universes)."""
        names: List[str] = []
        if isinstance(expr, cst.Name):
            if expr.value != "None":  # Исправление CodeRabbit: игнорируем None
                names.append(expr.value)
        elif isinstance(expr, cst.UnaryOperation):
            names.extend(self._extract_names(expr.expression))
        elif isinstance(expr, cst.BinaryOperation):
            names.extend(self._extract_names(expr.left))
            names.extend(self._extract_names(expr.right))
        elif isinstance(expr, (cst.List, cst.Tuple, cst.Set)):
            for el in expr.elements:
                if el.value is not None:
                    names.extend(self._extract_names(el.value))
        return names

    def _handle_call_assign(self, var_name: str, call: cst.Call):
        if not isinstance(call.func, cst.Attribute):
            return
        if not (isinstance(call.func.value, cst.Name) and call.func.value.value == "openmc"):
            return

        obj_type_raw = call.func.attr.value

        if obj_type_raw in SURFACE_TYPES:
            obj_type = "Surface"
        elif obj_type_raw in ("Material", "Cell", "Universe"):
            obj_type = obj_type_raw
        else:
            return

        # Исправление CodeRabbit: защита от перезаписи переменной
        if var_name in self.objects:
            self.warnings.append(f"Variable '{var_name}' redefined. Keeping the first object.")

        id_arg_names = {
            "Material": "material_id",
            "Cell": "cell_id",
            "Surface": "surface_id",
            "Universe": "universe_id",
        }
        id_arg = id_arg_names[obj_type]
        explicit_id = None

        # Исправление CodeRabbit: поддержка позиционных ID для Material, Cell, Universe
        pos_args = [arg for arg in call.args if not arg.keyword]
        if obj_type in ("Material", "Cell", "Universe") and len(pos_args) > 0:
            first_arg = pos_args[0].value
            if isinstance(first_arg, cst.Integer):
                try:
                    # Исправление CodeRabbit: int(..., 0) для шестнадцатеричных ID
                    explicit_id = int(first_arg.value, 0)
                except ValueError:
                    pass

        # Поиск ID по ключевому слову (если не нашли позиционно)
        if explicit_id is None:
            for arg in call.args:
                if arg.keyword and arg.keyword.value == id_arg:
                    if isinstance(arg.value, cst.Integer):
                        try:
                            explicit_id = int(arg.value.value, 0)
                        except ValueError:
                            pass
                    break

        if var_name not in self.objects:
            self.objects[var_name] = {
                "type": obj_type,
                "explicit_id": explicit_id,
            }

        # Обработка аргументов конструктора
        for arg in call.args:
            if not arg.keyword:
                continue
            kw = arg.keyword.value
            
            # Исправление CodeRabbit: поддержка fill=[m1, m2]
            if kw == "fill":
                for name in self._extract_names(arg.value):
                    self.edges.append({"source": var_name, "target": name, "ref_type": "fill"})
            
            elif kw == "region":
                for name in self._extract_names(arg.value):
                    self.edges.append({"source": var_name, "target": name, "ref_type": "region"})
            
            # Исправление CodeRabbit: поддержка Universe(cells=[c1, c2])
            elif kw == "cells" and obj_type == "Universe":
                for name in self._extract_names(arg.value):
                    self.edges.append({"source": var_name, "target": name, "ref_type": "add_cell"})

    def visit_Assign(self, node: cst.Assign) -> Optional[bool]:
        if len(node.targets) != 1:
            return True
        target = node.targets[0].target
        
        if isinstance(target, cst.Name):
            var_name = target.value
            if isinstance(node.value, cst.Call):
                self._handle_call_assign(var_name, node.value)
            return True

        if isinstance(target, cst.Attribute) and isinstance(target.value, cst.Name):
            source_var = target.value.value
            attr_name = target.attr.value

            if attr_name == "fill":
                for name in self._extract_names(node.value):
                    self.edges.append({"source": source_var, "target": name, "ref_type": "fill"})
            elif attr_name == "region":
                for name in self._extract_names(node.value):
                    self.edges.append({"source": source_var, "target": name, "ref_type": "region"})
        return True

    def visit_Call(self, node: cst.Call) -> Optional[bool]:
        if not isinstance(node.func, cst.Attribute):
            return True

        method = node.func.attr.value
        owner = node.func.value

        if method in ("add_cell", "add_cells"):
            if not isinstance(owner, cst.Name):
                self.warnings.append(f"method '{method}' called on complex expression — edge missing")
                return True
            owner_name = owner.value
            for arg in node.args:
                for name in self._extract_names(arg.value):
                    self.edges.append({"source": owner_name, "target": name, "ref_type": "add_cell"})
            return True

        if method in LINKING_METHODS and method not in NON_LINKING_METHODS:
            owner_name = owner.value if isinstance(owner, cst.Name) else "<expr>"
            self.warnings.append(f"linking method '{method}' on '{owner_name}' not processed — edge missing")
        return True


def parse_file(filepath: str) -> Tuple[Dict, List, List[str]]:
    with open(filepath, "r", encoding="utf-8") as f:
        source = f.read()
    tree = cst.parse_module(source)
    parser = OpenMCParser()
    tree.visit(parser)

    for edge in parser.edges:
        if edge["source"] not in parser.objects:
            parser.warnings.append(f"edge source '{edge['source']}' not found in objects")
        if edge["target"] not in parser.objects:
            parser.warnings.append(f"edge target '{edge['target']}' not found in objects")

    return parser.objects, parser.edges, parser.warnings
