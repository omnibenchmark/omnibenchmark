"""Structured diagnostics for plan files.

A ``Diagnostic`` is one finding about a plan (an error or a warning), with an
optional location in the YAML source. Locations are YAML paths such as
``stages[2].modules[0].software_environment``; a ``SourceMap`` resolves them to
line and column ranges recorded while loading the file.

Pure data: no file system access, no output formatting beyond plain strings.
"""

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
        # Block collections end at column 0 of the line after their last
        # entry; clamp to the line itself so the range stays on its content.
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
        """``file:line:col: severity: message``, on a single line.

        Diagnostics without a location point at 1:1 so that line-oriented
        tools (problem matchers, errorformat) still pick them up.
        """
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
    """YAML path -> source span, as recorded while composing the document.

    A mapping entry's span runs from its key to the end of its value, so a
    diagnostic about ``modules`` underlines ``modules: ...``, not just the
    list below it. The root document is the empty path.
    """

    def __init__(self, spans: Optional[Dict[str, Span]] = None) -> None:
        self.spans: Dict[str, Span] = dict(spans or {})

    def __contains__(self, path: str) -> bool:
        return path in self.spans

    def get(self, path: str) -> Optional[Span]:
        return self.spans.get(path)

    def lookup(self, path: str) -> Tuple[Optional[str], Optional[Span]]:
        """The span of ``path``, or of its nearest recorded ancestor.

        Returns the path that matched, so callers can tell an exact hit from
        a fallback (a missing key is reported on the mapping that lacks it).
        """
        current: Optional[str] = path
        while current is not None:
            if current in self.spans:
                return current, self.spans[current]
            current = parent_path(current)
        return None, None

    def line_map(self) -> Dict[str, int]:
        """Path -> start line, the older shape still used by error messages."""
        return {path: span.line for path, span in self.spans.items()}

    @classmethod
    def from_node(cls, root: Optional[yaml.Node]) -> SourceMap:
        spans: Dict[str, Span] = {}
        if root is None:
            return cls(spans)

        def end_mark(node: yaml.Node) -> yaml.Mark:
            # A block collection ends where the next token starts, possibly
            # lines further down; its last value is where its text ends.
            if (
                isinstance(node, (yaml.MappingNode, yaml.SequenceNode))
                and not node.flow_style
                and node.value
            ):
                last = node.value[-1]
                return end_mark(last[1] if isinstance(last, tuple) else last)
            return node.end_mark

        def visit(node: yaml.Node, path: str) -> None:
            if isinstance(node, yaml.MappingNode):
                for key_node, value_node in node.value:
                    key = str(key_node.value)
                    child = f"{path}.{key}" if path else key
                    spans[child] = Span.from_marks(
                        key_node.start_mark, end_mark(value_node)
                    )
                    visit(value_node, child)
            elif isinstance(node, yaml.SequenceNode):
                for index, item in enumerate(node.value):
                    child = f"{path}[{index}]"
                    spans[child] = Span.from_marks(item.start_mark, end_mark(item))
                    visit(item, child)

        spans[""] = Span.from_marks(root.start_mark, end_mark(root))
        visit(root, "")
        return cls(spans)


def load_yaml_with_source_map(
    content: str, name: Optional[str] = None
) -> Tuple[Any, SourceMap]:
    """Parse one YAML document and record where each path comes from.

    ``name`` is shown in YAML syntax errors (instead of ``<unicode string>``).
    Raises ``yaml.YAMLError`` on invalid YAML.
    """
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
