"""The ids a plan declares and where it uses them, for editors.

An editor completes an id, jumps from a use to its declaration and shows what
an id stands for. ``plan_symbols`` gives it both lists with their places in
the text.

It reads the YAML as written and not the model, so it also answers for a plan
that ``ob validate plan`` rejects: an editor asks while the plan is half
written. The text must be valid YAML.
"""

from typing import Any, Dict, Iterator, List, Optional, Tuple

from .diagnostics import SourceMap, Span, load_yaml_with_source_map

#: The version of what ``plan_symbols`` returns.
SYMBOLS_VERSION = 1

#: What a symbol is. A reference has the kind of what it names.
KINDS = ("environment", "stage", "module", "output", "label", "capture")


def _mapping(value: Any) -> Dict[Any, Any]:
    return value if isinstance(value, dict) else {}


def _items(value: Any) -> Iterator[Tuple[int, Any]]:
    """The items of a list with their index; nothing for another value."""
    return enumerate(value) if isinstance(value, list) else iter(())


def _text(value: Any) -> Optional[str]:
    """A scalar as the plan writes it; None for a mapping, a list or null."""
    if value is None or isinstance(value, (dict, list)):
        return None
    return str(value)


class _Collector:
    def __init__(self, source_map: SourceMap) -> None:
        self.source_map = source_map
        self.symbols: List[Dict[str, Any]] = []
        self.references: List[Dict[str, Any]] = []

    def _span(self, path: str, key: bool) -> Optional[Span]:
        """Where the scalar at ``path`` is, or its key, without quotes."""
        if key:
            text = self.source_map.keys.get(path)
            span = self.source_map.key_spans.get(path)
        else:
            text, span = self.source_map.scalars.get(path, (None, None))
        if text is None or span is None:
            return None
        return span.around(text) or span

    def _entry(
        self, kind: str, name: Optional[str], path: str, span: Optional[Span]
    ) -> Optional[Dict[str, Any]]:
        if not name or span is None:
            return None
        return {"kind": kind, "id": name, "path": path, "range": span.to_dict()}

    def declare(
        self,
        kind: str,
        name: Any,
        path: str,
        container: Optional[str] = None,
        detail: Optional[str] = None,
        key: bool = False,
    ) -> None:
        """``name`` is declared at ``path``: by its key if ``key``."""
        span = self._span(path, key)
        entry = self._entry(kind, _text(name), path, span)
        if entry is not None:
            self.symbols.append({**entry, "container": container, "detail": detail})

    def use(self, kind: str, name: Any, path: str, key: bool = False) -> None:
        """``path`` names the ``kind`` called ``name``."""
        span = self._span(path, key)
        entry = self._entry(kind, _text(name), path, span)
        if entry is not None:
            self.references.append(entry)

    def use_each(self, kind: str, value: Any, path: str) -> None:
        """``value`` is one id or a list of them."""
        if isinstance(value, list):
            for index, item in _items(value):
                self.use(kind, item, f"{path}[{index}]")
        else:
            self.use(kind, value, path)


def _environments(found: _Collector, value: Any) -> None:
    def detail(environment: Any) -> Optional[str]:
        fields = _mapping(environment)
        for field in ("description", "conda", "apptainer", "easyconfig", "envmodule"):
            if _text(fields.get(field)):
                return _text(fields[field])
        return None

    base = "software_environments"
    if isinstance(value, dict):
        for name, environment in value.items():
            found.declare(
                "environment",
                name,
                f"{base}.{name}",
                detail=detail(environment),
                key=True,
            )
    for index, environment in _items(value):
        found.declare(
            "environment",
            _mapping(environment).get("id"),
            f"{base}[{index}].id",
            detail=detail(environment),
        )


def _gather(found: _Collector, value: Any, path: str) -> None:
    specs = [(path, value)] if isinstance(value, dict) else []
    specs += [(f"{path}[{index}]", spec) for index, spec in _items(value)]
    for at, spec in specs:
        fields = _mapping(spec)
        found.use_each("output", fields.get("from"), f"{at}.from")
        found.use("stage", fields.get("group_by"), f"{at}.group_by")


def _module(found: _Collector, module: Any, path: str, stage: Optional[str]) -> None:
    fields = _mapping(module)
    repository = _mapping(fields.get("repository"))
    found.declare(
        "module",
        fields.get("id"),
        f"{path}.id",
        container=stage,
        detail=_text(fields.get("name")) or _text(repository.get("url")),
    )
    found.use(
        "environment",
        fields.get("software_environment"),
        f"{path}.software_environment",
    )
    for index, other in _items(fields.get("exclude")):
        found.use("module", other, f"{path}.exclude[{index}]")
    for field in ("provides", "requires"):
        for label in _mapping(fields.get(field)):
            found.use("label", label, f"{path}.{field}.{label}", key=True)


def _stage(found: _Collector, stage: Any, path: str) -> None:
    fields = _mapping(stage)
    name = _text(fields.get("id"))
    found.declare("stage", name, f"{path}.id", detail=_text(fields.get("name")))
    for index, label in _items(fields.get("provides")):
        found.declare("label", label, f"{path}.provides[{index}]", container=name)
    # `inputs: [a, b]`, or the older `inputs: [{entries: [a, b]}]`.
    for index, item in _items(fields.get("inputs")):
        at = f"{path}.inputs[{index}]"
        if isinstance(item, dict):
            found.use_each("output", item.get("entries"), f"{at}.entries")
        else:
            found.use("output", item, at)
    _gather(found, fields.get("gather"), f"{path}.gather")
    found.use("capture", fields.get("over"), f"{path}.over")
    for index, module in _items(fields.get("modules")):
        _module(found, module, f"{path}.modules[{index}]", name)
    for index, output in _items(fields.get("outputs")):
        at = f"{path}.outputs[{index}]"
        out = _mapping(output)
        found.declare(
            "output",
            out.get("id"),
            f"{at}.id",
            container=name,
            detail=_text(out.get("path")),
        )
        found.declare("capture", out.get("foreach"), f"{at}.foreach", container=name)


def plan_symbols(text: str) -> Dict[str, Any]:
    """What the plan in ``text`` declares, and where it names those ids.

    ``symbols`` are the declarations and ``references`` the uses, each in the
    order of the text, with ``kind`` (one of ``KINDS``), ``id``, ``path`` and
    ``range``. A range has ``line``, ``column``, ``end_line`` and
    ``end_column``, counted as in the diagnostics of ``ob validate plan``,
    and covers the id alone. A symbol also has ``container``, the stage of a
    module, output, label or capture, and ``detail``, a line that says what
    it is.

    A use is listed whether or not the plan declares its id.

    Raises ``yaml.YAMLError`` if the text is not valid YAML.
    """
    data, source_map = load_yaml_with_source_map(text)
    found = _Collector(source_map)
    plan = _mapping(data)
    _environments(found, plan.get("software_environments"))
    for index, stage in _items(plan.get("stages")):
        _stage(found, stage, f"stages[{index}]")
    found.use(
        "environment", _mapping(plan.get("validators")).get("env"), "validators.env"
    )

    def in_text_order(entry: Dict[str, Any]) -> Tuple[int, int]:
        return entry["range"]["line"], entry["range"]["column"]

    return {
        "version": SYMBOLS_VERSION,
        "symbols": sorted(found.symbols, key=in_text_order),
        "references": sorted(found.references, key=in_text_order),
    }
