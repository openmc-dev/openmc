"""
resolver.py — вычисляет сдвиги ID для двух моделей так, чтобы ID не пересекались.

Вход: результат parse_file() для model_a.py и model_b.py.
Выход: IDShift для каждой модели (object_shifts: var_name -> delta,
       max_ids: type -> max_id), плюс проверка дубликатов после сдвига.
"""
from dataclasses import dataclass, field
from typing import Dict, List, Tuple


@dataclass
class IDShift:
    object_shifts: Dict[str, int] = field(default_factory=dict)  # var -> delta
    max_ids: Dict[str, int] = field(default_factory=dict)        # type -> max


def _compute_max_ids(objects: Dict[str, dict]) -> Dict[str, int]:
    """Максимальный явный ID по каждому типу. Объекты без ID не учитываются."""
    max_ids: Dict[str, int] = {}
    for info in objects.values():
        t = info["type"]
        eid = info["explicit_id"]
        if eid is None:
            continue
        if eid > max_ids.get(t, 0):
            max_ids[t] = eid
    return max_ids


def _min_explicit_id(objects: Dict[str, dict], obj_type: str):
    """Минимальный явный ID данного типа (или None, если таких нет)."""
    ids = [info["explicit_id"] for info in objects.values()
           if info["type"] == obj_type and info["explicit_id"] is not None]
    return min(ids) if ids else None


def compute_shifts(graph_a: Tuple, graph_b: Tuple) -> Tuple[IDShift, IDShift]:
    """
    graph_a, graph_b = (objects, edges, warnings) из parse_file().
    Модель A остаётся как есть (delta=0), модель B сдвигается.

    delta для типа T = max(0, (max_a[T] + 1) - min_b[T])
    Если у B нет явных ID данного типа — delta=0 (нечего сдвигать).
    """
    objects_a, _, _ = graph_a
    objects_b, _, _ = graph_b

    max_a = _compute_max_ids(objects_a)
    max_b = _compute_max_ids(objects_b)

    shift_b = IDShift(max_ids=dict(max_b))
    shift_a = IDShift(max_ids=dict(max_a))

    for obj_type in set(list(max_a.keys()) + list(max_b.keys())):
        min_b = _min_explicit_id(objects_b, obj_type)
        if min_b is None:
            delta = 0
        else:
            delta = max(0, (max_a.get(obj_type, 0) + 1) - min_b)
        shift_b.object_shifts[obj_type] = delta  # ключ — тип, не var

    # Модель A не сдвигается
    for obj_type in set(list(max_a.keys()) + list(max_b.keys())):
        shift_a.object_shifts[obj_type] = 0

    # Проверка дубликатов после сдвига
    _check_duplicates(objects_a, objects_b, shift_b)

    return shift_a, shift_b


def _check_duplicates(objects_a: Dict[str, dict], objects_b: Dict[str, dict],
                      shift_b: IDShift) -> None:
    """Бросает ValueError, если после сдвига B ID пересекаются с A."""
    seen: Dict[Tuple[str, int], str] = {}
    for var, info in objects_a.items():
        eid = info["explicit_id"]
        if eid is None:
            continue
        key = (info["type"], eid)
        if key in seen:
            raise ValueError(
                f"Duplicate in model A: type={info['type']} id={eid} "
                f"({seen[key]} and {var})"
            )
        seen[key] = var

    for var, info in objects_b.items():
        eid = info["explicit_id"]
        if eid is None:
            continue
        new_id = eid + shift_b.object_shifts.get(info["type"], 0)
        key = (info["type"], new_id)
        if key in seen:
            raise ValueError(
                f"Duplicate after shift: type={info['type']} id={new_id} "
                f"(A:{seen[key]}, B:{var})"
            )
        seen[key] = var


def shift_for_var(var_name: str, objects: Dict[str, dict],
                  shift: IDShift) -> int:
    """Возвращает delta для конкретной переменной (по её типу)."""
    info = objects.get(var_name)
    if info is None:
        return 0
    return shift.object_shifts.get(info["type"], 0)
