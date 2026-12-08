"""The ids a plan declares and where it uses them, for editors.

An editor completes an id, jumps from a use to its declaration and shows what
an id stands for. ``plan_symbols`` gives it both lists with their places in
the text.

It reads the YAML as written and not the model, so it also answers for a plan
that ``ob validate plan`` rejects: an editor asks while the plan is half
written. The text must be valid YAML.
"""

from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .diagnostics import SourceMap, Span, load_yaml_with_source_map

#: The version of what ``plan_symbols`` returns.
SYMBOLS_VERSION = 1

#: What a symbol is. A reference has the kind of what it names.
KINDS = ("environment", "stage", "module", "output", "label", "capture")


@dataclass(frozen=True)
class Rule:
    """Where the plan declares or names an id of one kind.

    ``where`` is a path into the plan, its parts joined by ``/``: a name is a
    key of a mapping, ``*`` every item of a list, and a last part ``{key}``
    every key of a mapping, for ids that are keys. A path that ends at a list
    means each of its items, for a rule that does not declare. A field that takes two shapes has a rule for
    each: one that does not fit what the plan holds finds nothing.

    ``detail`` names the fields beside a declared id that say what it is, the
    first one set; a dot goes into a mapping.
    """

    kind: str
    where: str
    declares: bool = False
    detail: Tuple[str, ...] = ()


#: Every place of an id in a plan. A field that takes an id gets a line here.
RULES: Tuple[Rule, ...] = (
    Rule(
        "environment",
        "software_environments/{key}",
        declares=True,
        detail=("description", "conda", "apptainer", "easyconfig", "envmodule"),
    ),
    Rule(
        "environment",
        "software_environments/*/id",
        declares=True,
        detail=("description", "conda", "apptainer", "easyconfig", "envmodule"),
    ),
    Rule("environment", "validators/env"),
    Rule("stage", "stages/*/id", declares=True, detail=("name",)),
    Rule("label", "stages/*/provides/*", declares=True),
    # `inputs: [a, b]`, or the older `inputs: [{entries: [a, b]}]`.
    Rule("output", "stages/*/inputs"),
    Rule("output", "stages/*/inputs/*/entries"),
    # `gather` is one mapping or a list of them.
    Rule("output", "stages/*/gather/from"),
    Rule("output", "stages/*/gather/*/from"),
    Rule("stage", "stages/*/gather/group_by"),
    Rule("stage", "stages/*/gather/*/group_by"),
    Rule("capture", "stages/*/over"),
    Rule(
        "module",
        "stages/*/modules/*/id",
        declares=True,
        detail=("name", "repository.url"),
    ),
    Rule("environment", "stages/*/modules/*/software_environment"),
    Rule("module", "stages/*/modules/*/exclude"),
    Rule("label", "stages/*/modules/*/provides/{key}"),
    Rule("label", "stages/*/modules/*/requires/{key}"),
    Rule("output", "stages/*/outputs/*/id", declares=True, detail=("path",)),
    Rule("capture", "stages/*/outputs/*/foreach", declares=True),
    # Plans before api_version 0.8.0.
    Rule("environment", "metric_collectors/*/software_environment"),
    Rule("output", "metric_collectors/*/inputs"),
    Rule("output", "metric_collectors/*/outputs/*/id", declares=True, detail=("path",)),
)

_EACH = "*"
_KEYS = "{key}"


def _text(value: Any) -> Optional[str]:
    """A scalar as the plan writes it; None for a mapping, a list or null."""
    if value is None or isinstance(value, (dict, list)):
        return None
    return str(value)


def _detail(fields: Any, names: Tuple[str, ...]) -> Optional[str]:
    """The first of the fields ``names`` that ``fields`` sets."""
    for name in names:
        value = fields
        for part in name.split("."):
            value = value.get(part) if isinstance(value, dict) else None
        if _text(value):
            return _text(value)
    return None


class _Collector:
    def __init__(self, text: str, source_map: SourceMap) -> None:
        self.lines = text.splitlines()
        self.source_map = source_map
        self.symbols: List[Dict[str, Any]] = []
        self.references: List[Dict[str, Any]] = []
        # The first path, in the order of the text, of each scalar. An alias
        # is the scalar of its anchor at a second path: it has no place of
        # its own here, and is left out.
        self.first: Dict[Span, str] = {}
        for path, (_, span) in source_map.scalars.items():
            self.first.setdefault(span, path)
        # Likewise the first path of each key: a mapping that is an alias
        # has the keys of its anchor.
        self.first_key: Dict[Span, str] = {}
        for path, span in source_map.key_spans.items():
            self.first_key.setdefault(span, path)
        # The keys of each mapping, as written, with their paths.
        self.children: Dict[str, List[Tuple[str, str]]] = {}
        for path, key in source_map.keys.items():
            parent = path[: -len(key) - 1] if len(path) > len(key) else ""
            self.children.setdefault(parent, []).append((path, key))

    def _alone(self, text: str, span: Span) -> Span:
        """The part of ``span`` that is ``text``: no quotes, anchor or tag."""
        exact = span.around(text)
        if exact is not None:
            return exact
        # `&anchor id` and `!!str id`: the id is what the scalar ends with.
        if span.end_column is not None and span.end_line in (None, span.line):
            start = span.end_column - len(text)
            line = self.lines[span.line - 1] if span.line <= len(self.lines) else ""
            if start > span.column and line[start - 1 : span.end_column - 1] == text:
                return Span(span.line, start, span.line, span.end_column)
        return span

    def _written(self, path: str, names: Tuple[str, ...]) -> Optional[str]:
        """The first of the fields ``names`` set under ``path``, as written."""
        for name in names:
            text, _ = self.source_map.scalars.get(f"{path}.{name}", (None, None))
            if text:
                return text
        return None

    def _add(
        self,
        rule: Rule,
        name: Any,
        path: str,
        beside: Any,
        stage: Optional[str],
        key: bool = False,
    ) -> None:
        """``name``, at ``path`` or the key there, is an id of ``rule``."""
        if name is None or isinstance(name, (dict, list)):
            return
        if key:
            text = self.source_map.keys.get(path)
            span = self.source_map.key_spans.get(path)
            # A key that is an alias (`*name: value`) is a scalar of
            # another place too.
            if span is not None and (
                self.first_key.get(span) != path or span in self.first
            ):
                return
        else:
            text, span = self.source_map.scalars.get(path, (None, None))
            if span is not None and self.first.get(span) != path:
                return
        # The id is the text of the plan: `0x10`, not the 16 that YAML reads.
        if not text or span is None:
            return
        entry = {
            "kind": rule.kind,
            "id": text,
            "path": path,
            "range": self._alone(text, span).to_dict(),
        }
        if rule.declares:
            entry["container"] = stage
            entry["detail"] = (
                self._written(path, rule.detail)
                if key
                else _detail(beside, rule.detail)
            )
            self.symbols.append(entry)
        else:
            self.references.append(entry)

    def follow(
        self,
        rule: Rule,
        parts: Sequence[str],
        value: Any,
        path: str = "",
        beside: Any = None,
        stage: Optional[str] = None,
    ) -> None:
        """Go down ``parts`` from ``value``, which is at ``path``.

        ``beside`` is the mapping the value is a field of, and ``stage`` the
        id of the stage it is in.
        """
        if not parts:
            # One id or a list of them where the plan names ids. An id is
            # declared by a scalar: a list there is a mistake, not ids.
            if isinstance(value, list) and not rule.declares:
                for index, item in enumerate(value):
                    self._add(rule, item, f"{path}[{index}]", beside, stage)
            else:
                self._add(rule, value, path, beside, stage)
            return
        part, rest = parts[0], parts[1:]
        if part == _KEYS:
            if isinstance(value, dict):
                # By the keys as the plan writes them: YAML reads `yes` as
                # True and `1` and `1.0` as one key.
                for at, name in self.children.get(path, ()):
                    self._add(rule, name, at, None, stage, key=True)
        elif part == _EACH:
            if isinstance(value, list):
                for index, item in enumerate(value):
                    inside = stage
                    if path == "stages" and isinstance(item, dict):
                        at = f"{path}[{index}].id"
                        written, _ = self.source_map.scalars.get(at, (None, None))
                        inside = written if _text(item.get("id")) else None
                    # A stage is not inside itself.
                    of = None if rest == ["id"] and path == "stages" else inside
                    self.follow(rule, rest, item, f"{path}[{index}]", item, of)
        elif isinstance(value, dict) and part in value:
            at = f"{path}.{part}" if path else part
            self.follow(rule, rest, value[part], at, value, stage)


def plan_symbols(text: str) -> Dict[str, Any]:
    """What the plan in ``text`` declares, and where it names those ids.

    ``symbols`` are the declarations and ``references`` the uses, each in the
    order of the text, with ``kind`` (one of ``KINDS``), ``id``, ``path`` and
    ``range``. A range has ``line``, ``column``, ``end_line`` and
    ``end_column``, counted as in the diagnostics of ``ob validate plan``:
    from 1, columns in characters, the end exclusive. It covers the id
    alone, except for an id with escapes or in a block scalar: there it is
    the whole scalar, and its text differs from ``id``. A symbol also has ``container``, the stage of a
    module, output, label or capture, and ``detail``, a line that says what
    it is.

    A use is listed whether or not the plan declares its id. A use written
    as a YAML alias (``*name``) is not listed, nor is a capture inside the
    template of a ``path``.

    Raises ``yaml.YAMLError`` if the text is not valid YAML.
    """
    data, source_map = load_yaml_with_source_map(text)
    found = _Collector(text, source_map)
    for rule in RULES:
        found.follow(rule, rule.where.split("/"), data)

    def in_text_order(entry: Dict[str, Any]) -> Tuple[int, int]:
        return entry["range"]["line"], entry["range"]["column"]

    return {
        "version": SYMBOLS_VERSION,
        "symbols": sorted(found.symbols, key=in_text_order),
        "references": sorted(found.references, key=in_text_order),
    }


def symbol_lines(found: Dict[str, Any], file: str) -> List[str]:
    """What ``plan_symbols`` found, a line each: ``file:line:column: ...``."""
    lines = []
    for verb, entries in (("declares", "symbols"), ("names", "references")):
        for entry in found[entries]:
            where = entry["range"]
            lines.append(
                f"{file}:{where['line']}:{where['column']}: "
                f"{verb} {entry['kind']} {entry['id']}"
            )
    return lines
