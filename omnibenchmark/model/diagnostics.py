"""Diagnostics for plan files, located by YAML path (``stages[2].modules[0]``)."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Any, Dict, Iterable, Optional, Tuple, Union

import yaml


class Severity(str, Enum):
    ERROR = "error"
    WARNING = "warning"


@dataclass(frozen=True)
class Span:
    """A source range. Lines and columns are 1-based; the end is exclusive."""

    line: int
    column: int = 1
    end_line: Optional[int] = None
    end_column: Optional[int] = None

    @classmethod
    def from_marks(cls, start: yaml.Mark, end: Optional[yaml.Mark] = None) -> Span:
        span = cls(line=start.line + 1, column=start.column + 1)
        if end is None:
            return span
        end_line, end_column = end.line + 1, end.column + 1
        # Block scalars end at column 0 of the next line.
        if end.column == 0 and end_line > span.line:
            end_line, end_column = end_line - 1, None
        return cls(span.line, span.column, end_line, end_column)

    def to_dict(self) -> Dict[str, Optional[int]]:
        return {
            "line": self.line,
            "column": self.column,
            "end_line": self.end_line,
            "end_column": self.end_column,
        }


@dataclass(frozen=True)
class Diagnostic:
    severity: Severity
    message: str
    code: str = "invalid"
    path: Optional[str] = None
    file: Optional[Path] = None
    span: Optional[Span] = None
    suggestion: Optional[str] = None

    @property
    def is_error(self) -> bool:
        return self.severity is Severity.ERROR

    def to_dict(self) -> Dict[str, Any]:
        return {
            "severity": self.severity.value,
            "code": self.code,
            "message": self.message,
            "path": self.path,
            "file": str(self.file) if self.file else None,
            "range": self.span.to_dict() if self.span else None,
            "suggestion": self.suggestion,
        }

    def format_gcc(self) -> str:
        """``file:line:col: severity: message``; unlocated ones point at 1:1."""
        line, column = (self.span.line, self.span.column) if self.span else (1, 1)
        message = " ".join(self.message.split())
        return (
            f"{self.file or '<plan>'}:{line}:{column}: {self.severity.value}: {message}"
        )


Loc = Iterable[Union[str, int]]


def loc_to_path(loc: Loc) -> str:
    """``('stages', 2, 'modules', 0, 'id')`` -> ``stages[2].modules[0].id``."""
    path = ""
    for part in loc:
        if isinstance(part, int):
            path += f"[{part}]"
        else:
            path = f"{path}.{part}" if path else str(part)
    return path


def parent_path(path: str) -> Optional[str]:
    """The enclosing path, or None at the root."""
    if not path:
        return None
    if path.endswith("]"):
        return path[: path.rindex("[")]
    if "." in path:
        return path[: path.rindex(".")]
    return ""


class SourceMap:
    """YAML path -> source span. A mapping entry spans its key and value."""

    def __init__(
        self,
        spans: Optional[Dict[str, Span]] = None,
        scalars: Optional[Dict[str, Tuple[str, Span]]] = None,
        keys: Optional[Dict[str, str]] = None,
    ) -> None:
        self.spans: Dict[str, Span] = dict(spans or {})
        self.scalars: Dict[str, Tuple[str, Span]] = dict(scalars or {})
        self.keys: Dict[str, str] = dict(keys or {})

    def __contains__(self, path: str) -> bool:
        return path in self.spans

    def get(self, path: str) -> Optional[Span]:
        return self.spans.get(path)

    def lookup(self, path: str) -> Tuple[Optional[str], Optional[Span]]:
        """The span of ``path`` or of its nearest recorded ancestor."""
        current: Optional[str] = path
        while current is not None:
            if current in self.spans:
                return current, self.spans[current]
            current = parent_path(current)
        return None, None

    def find(self, path: str, token: str) -> Tuple[Optional[str], Optional[Span]]:
        """The first scalar, then key, equal to ``token`` at or below ``path``."""
        for candidate, (text, span) in self.scalars.items():
            if text == token and _within(candidate, path):
                return candidate, span
        for candidate, key in self.keys.items():
            if key == token and _within(candidate, path):
                return candidate, self.spans[candidate]
        return self.lookup(path)

    def alias(self, path: str, source: str) -> None:
        """Resolve ``path`` and below like ``source``, for data reshaped before validation."""
        for table in (self.spans, self.scalars, self.keys):
            for candidate in list(table):
                if _within(candidate, source):
                    aliased = path + candidate[len(source) :]
                    table.setdefault(aliased, table[candidate])  # type: ignore[arg-type]

    def line_map(self) -> Dict[str, int]:
        """Path -> start line."""
        return {path: span.line for path, span in self.spans.items()}

    @classmethod
    def from_node(cls, root: Optional[yaml.Node]) -> SourceMap:
        spans: Dict[str, Span] = {}
        scalars: Dict[str, Tuple[str, Span]] = {}
        keys: Dict[str, str] = {}
        if root is None:
            return cls(spans)

        def end_mark(node: yaml.Node) -> yaml.Mark:
            # A block collection's end mark is the start of the next token.
            if (
                isinstance(node, (yaml.MappingNode, yaml.SequenceNode))
                and not node.flow_style
                and node.value
            ):
                last = node.value[-1]
                return end_mark(last[1] if isinstance(last, tuple) else last)
            return node.end_mark

        def visit(node: yaml.Node, path: str) -> None:
            if isinstance(node, yaml.ScalarNode):
                scalars[path] = (
                    str(node.value),
                    Span.from_marks(node.start_mark, node.end_mark),
                )
            elif isinstance(node, yaml.MappingNode):
                for key_node, value_node in node.value:
                    key = str(key_node.value)
                    child = f"{path}.{key}" if path else key
                    spans[child] = Span.from_marks(
                        key_node.start_mark, end_mark(value_node)
                    )
                    keys[child] = key
                    visit(value_node, child)
            elif isinstance(node, yaml.SequenceNode):
                for index, item in enumerate(node.value):
                    child = f"{path}[{index}]"
                    spans[child] = Span.from_marks(item.start_mark, end_mark(item))
                    visit(item, child)

        spans[""] = Span.from_marks(root.start_mark, end_mark(root))
        visit(root, "")
        return cls(spans, scalars, keys)


def _within(candidate: str, path: str) -> bool:
    """Whether ``candidate`` is ``path`` or below it."""
    if not path or candidate == path:
        return True
    return candidate.startswith(path) and candidate[len(path)] in ".["


class Located:
    """A YAML path (relative to the raising validator) and the value it is about."""

    path: Optional[str] = None
    token: Optional[str] = None
    code: str = "invalid"
    suggestion: Optional[str] = None

    def _locate(
        self,
        path: Optional[str],
        token: Optional[str],
        code: str,
        suggestion: Optional[str],
    ) -> None:
        self.path, self.token, self.code, self.suggestion = (
            path,
            token,
            code,
            suggestion,
        )


class PlanError(Located, ValueError):
    """A located ``ValueError``; pydantic keeps it in the error's context."""

    def __init__(
        self,
        message: str,
        path: Optional[str] = None,
        *,
        token: Optional[str] = None,
        code: str = "invalid",
        suggestion: Optional[str] = None,
    ) -> None:
        super().__init__(message)
        self._locate(path, token, code, suggestion)


class Finding(Located, str):
    """A located error message, still a ``str``."""

    def __new__(
        cls,
        message: str,
        path: Optional[str] = None,
        *,
        token: Optional[str] = None,
        code: str = "invalid",
        suggestion: Optional[str] = None,
    ) -> Finding:
        finding = str.__new__(cls, message)
        finding._locate(path, token, code, suggestion)
        return finding


def join_path(base: str, path: Optional[str]) -> str:
    if not path:
        return base
    if not base:
        return path
    return f"{base}{path}" if path.startswith("[") else f"{base}.{path}"


def locate(
    message: Any,
    source_map: Optional[SourceMap],
    file: Optional[Path],
    base: str = "",
    severity: Severity = Severity.ERROR,
) -> Diagnostic:
    """A diagnostic for a str, ``Finding`` or ``PlanError``."""
    where = message if isinstance(message, Located) else None
    path = join_path(base, where.path if where else None) or None
    span = None
    if source_map is not None and path is not None:
        if where is not None and where.token is not None:
            path, span = source_map.find(path, where.token)
            if not path:
                span = None
        else:
            matched, span = source_map.lookup(path)
            if not matched:
                span = None
    return Diagnostic(
        severity=severity,
        message=str(message),
        code=where.code if where else "invalid",
        path=path,
        file=file,
        span=span,
        suggestion=where.suggestion if where else None,
    )


def load_yaml_with_source_map(
    content: str, name: Optional[str] = None
) -> Tuple[Any, SourceMap]:
    """Parse one YAML document and its source map; ``name`` labels syntax errors."""
    loader = yaml.SafeLoader(content)
    if name:
        loader.name = name
    try:
        node = loader.get_single_node()
        data = loader.construct_document(node) if node is not None else None
    finally:
        loader.dispose()
    return data, SourceMap.from_node(node)


def from_yaml_error(error: yaml.YAMLError, file: Optional[Path]) -> Diagnostic:
    """A YAML syntax error as a diagnostic at the offending position."""
    span = None
    message = str(error)
    if isinstance(error, yaml.MarkedYAMLError):
        mark = error.problem_mark or error.context_mark
        if mark is not None:
            span = Span(line=mark.line + 1, column=mark.column + 1)
        message = (
            " ".join(part for part in (error.context, error.problem) if part) or message
        )
    return Diagnostic(
        severity=Severity.ERROR,
        message=f"YAML syntax error: {message}",
        code="yaml-syntax",
        file=file,
        span=span,
    )
