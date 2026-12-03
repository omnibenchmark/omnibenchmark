"""Keys in a plan that no model field reads."""

from collections import Counter
from types import UnionType
from typing import (
    Annotated,
    Any,
    Dict,
    Iterator,
    List,
    Optional,
    Tuple,
    Union,
    get_args,
    get_origin,
)

from pydantic import BaseModel

from .diagnostics import (
    Finding,
    SourceMap,
    closest,
    join_path,
    parent_path,
)


#: Keys with this prefix are the author's own, e.g. to hold YAML anchors.
EXTENSION_PREFIX = "x-"


def _field_keys(model: type[BaseModel]) -> Dict[str, str]:
    """Field name -> the key a plan writes it as."""
    return {name: field.alias or name for name, field in model.model_fields.items()}


def _intended_key(key: str, fields: List[str]) -> Optional[str]:
    """The field ``key`` misspells or abbreviates.

    Stricter than for ids: an editor applies it as a fix, and a real key that
    merely resembles a field (``format``, ``foreach``) must not be renamed.
    """
    close = closest(key, fields, cutoff=0.75)
    if close or len(key) < 3:
        return close
    longer = [field for field in fields if field.startswith(key)]
    return min(longer, key=len) if longer else None


def _unwrap(annotation: Any) -> Tuple[str, Any]:
    """``("model", cls)``, ``("list", item)``, ``("dict", value)`` or ``("", None)``."""
    if isinstance(annotation, type) and issubclass(annotation, BaseModel):
        return "model", annotation
    origin, args = get_origin(annotation), get_args(annotation)
    if origin is Annotated:
        return _unwrap(args[0])
    if origin in (Union, UnionType):
        kinds = [_unwrap(arg) for arg in args if arg is not type(None)]
        shaped = [kind for kind in kinds if kind[0]]
        return shaped[0] if len(shaped) == 1 else ("", None)
    if origin in (list, tuple) and args:
        return "list", args[0]
    if origin is dict and len(args) == 2:
        return "dict", args[1]
    return "", None


def unknown_keys(root: type[BaseModel], source_map: SourceMap) -> List[Finding]:
    """Keys in the plan that no field of ``root`` (or its nested models) reads.

    Walks the source as written, so it works when validation fails. A list of
    models may be written as one mapping (``gather``) or, for a model with
    ``keyed_by_id``, as a mapping keyed by id (``software_environments``).
    Models with ``free_form_keys`` take any key, and ``x-`` keys are the
    author's own.
    """
    children: Dict[str, List[str]] = {}
    for path in source_map.keys:
        parent = parent_path(path)
        if parent is not None:
            children.setdefault(parent, []).append(path)

    findings: List[Finding] = []

    def items(path: str) -> Iterator[str]:
        index = 0
        while f"{path}[{index}]" in source_map:
            yield f"{path}[{index}]"
            index += 1

    def visit(annotation: Any, path: str) -> None:
        kind, inner = _unwrap(annotation)
        if kind == "model":
            visit_model(inner, path)
        elif kind == "list":
            indexed = list(items(path))
            if indexed:
                for item in indexed:
                    visit(inner, item)
                return
            item_kind, item_model = _unwrap(inner)
            keys = [source_map.keys[c] for c in children.get(path, [])]
            if item_kind != "model" or not keys:
                return
            if getattr(item_model, "keyed_by_id", False):
                for child in children.get(path, []):
                    visit_model(item_model, child)
            else:
                visit_model(item_model, path)
        elif kind == "dict":
            for child in children.get(path, []):
                visit(inner, child)

    def visit_model(model: type[BaseModel], path: str) -> None:
        if getattr(model, "free_form_keys", False):
            return
        fields = _field_keys(model)
        known = set(fields) | set(fields.values())
        written = {child: source_map.keys[child] for child in children.get(path, [])}
        unknown = {
            child: _intended_key(key, sorted(fields.values()))
            for child, key in written.items()
            if key not in known and not key.startswith(EXTENSION_PREFIX)
        }
        intentions = Counter(unknown.values())
        for child, intended in unknown.items():
            key = written[child]
            hint = f" (perhaps you meant '{intended}'?)" if intended else ""
            finding = Finding(
                f"Unknown key '{key}'{hint}; it is ignored.",
                child,
                code="unknown-key",
                suggestion=intended,
            )
            # Renaming must not produce a key the mapping already has.
            if intended not in written.values() and intentions[intended] == 1:
                finding.edit = source_map.key_spans[child].around(key)
            findings.append(finding)
        for name, key in fields.items():
            annotation = model.model_fields[name].annotation
            for written in {key, name}:
                if join_path(path, written) in source_map:
                    visit(annotation, join_path(path, written))

    visit_model(root, "")
    return findings
