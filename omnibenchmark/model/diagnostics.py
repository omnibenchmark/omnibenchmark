"""Diagnostics for plan files, located by YAML path (``stages[2].modules[0]``)."""

from __future__ import annotations

import difflib
import re
import warnings
from collections import Counter
from contextlib import contextmanager
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import (
    Any,
    Dict,
    Iterable,
    Generator,
    List,
    Mapping,
    Optional,
    Sequence,
    Tuple,
    TypeVar,
    Union,
)

import yaml


_T = TypeVar("_T")

CODES: Dict[str, str] = {
    "yaml-syntax": "the file is not valid YAML",
    "io": "the plan file cannot be read",
    "missing-field": "a required field is missing",
    "invalid-type": "a value is not of the type its field takes",
    "invalid-value": "a value breaks a rule of the plan",
    "invalid-id": "an id has characters outside letters, digits and _",
    "invalid-path": "an output path is empty or absolute",
    "invalid-environment": "an environment lacks a definition for the backend",
    "duplicate-id": "a stage id is used twice, or a module id within a stage",
    "duplicate-label": "two stages provide the same label",
    "reserved-label": "a provided label is reserved or a stage id",
    "unknown-input": "an input names no output of an earlier stage",
    "unknown-output": "a gather names no known output",
    "unknown-environment": "a software_environment is not declared",
    "unknown-stage": "group_by names no stage",
    "unknown-label": "a module binds or requires a label no stage provides",
    "unknown-module": "an exclude names no module (warning)",
    "unknown-capture": "over names no foreach capture",
    "unknown-key": "a key no field reads",
    "unsatisfiable-exclude": "an exclude removes every combination",
    "requires-api-version": "a feature needs a newer api_version",
    "removed": "a field removed at this api_version",
    "missing-file": "an environment file or validator script is missing",
    "deprecated": "a deprecated form (warning)",
    "inconsistent-parameters": "parameter items set different keys (warning)",
    "large-range": "a parameter range expands to many nodes (warning)",
    "warning": "any other warning",
    "internal": "an unexpected error in ob itself",
}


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

    def around(self, text: str) -> Optional[Span]:
        """The part that is exactly ``text``, without quotes; None if it is not."""
        if self.end_column is None or self.end_line not in (None, self.line):
            return None
        quotes = self.end_column - self.column - len(text)
        if quotes not in (0, 2):
            return None
        pad = quotes // 2
        return Span(self.line, self.column + pad, self.line, self.end_column - pad)


@dataclass(frozen=True)
class Fix:
    """An edit that resolves a diagnostic: put ``text`` in place of ``span``."""

    span: Span
    text: str

    def to_dict(self) -> Dict[str, Any]:
        return {"range": self.span.to_dict(), "text": self.text}


@dataclass(frozen=True)
class Diagnostic:
    severity: Severity
    message: str
    code: str = "invalid-value"
    path: Optional[str] = None
    file: Optional[Path] = None
    span: Optional[Span] = None
    suggestion: Optional[str] = None
    fix: Optional[Fix] = None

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
            "fix": self.fix.to_dict() if self.fix else None,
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
        key_spans: Optional[Dict[str, Span]] = None,
    ) -> None:
        self.spans: Dict[str, Span] = dict(spans or {})
        self.scalars: Dict[str, Tuple[str, Span]] = dict(scalars or {})
        self.keys: Dict[str, str] = dict(keys or {})
        self.key_spans: Dict[str, Span] = dict(key_spans or {})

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

    def exact(
        self,
        path: str,
        token: str,
        nth: int = 0,
        field: Optional[str] = None,
        key: bool = False,
    ) -> Optional[Tuple[str, Span]]:
        """The ``nth`` scalar, else key, equal to ``token`` at or below ``path``.

        With ``field``, only values of that field count; with ``key``, only
        keys. The span is that of the scalar or key alone.
        """
        scalars = [
            (candidate, span)
            for candidate, (text, span) in self.scalars.items()
            if not key
            and text == token
            and _within(candidate, path)
            and field in (None, _field(candidate))
        ]
        keys = [
            (candidate, self.key_spans[candidate])
            for candidate, name in self.keys.items()
            if field is None and name == token and _within(candidate, path)
        ]
        matches = scalars or keys
        return matches[nth] if nth < len(matches) else None

    def find(
        self,
        path: str,
        token: str,
        nth: int = 0,
        field: Optional[str] = None,
        key: bool = False,
    ) -> Tuple[Optional[str], Optional[Span]]:
        """``exact``, falling back to the span of ``path``."""
        return self.exact(path, token, nth, field, key) or self.lookup(path)

    def ending(
        self, suffix: str, token: Optional[str] = None
    ) -> List[Tuple[str, Span]]:
        """Paths that end with ``suffix``, in document order.

        With a ``token``, only those whose scalar equals it, with its span.
        """
        found: List[Tuple[str, Span]] = []
        for path, span in self.spans.items():
            if path != suffix and not path.endswith(f".{suffix}"):
                continue
            if token is None:
                found.append((path, self.key_spans.get(path, span)))
            elif path in self.scalars and self.scalars[path][0] == token:
                found.append((path, self.scalars[path][1]))
        return found

    def with_aliases(self, aliases: Mapping[str, str]) -> SourceMap:
        """A copy in which each alias, and what is below it, resolves like its source.

        For data that is reshaped before validation.
        """

        def aliased(table: Dict[str, _T]) -> Dict[str, _T]:
            extra = {
                alias + candidate[len(source) :]: value
                for alias, source in aliases.items()
                for candidate, value in table.items()
                if _within(candidate, source)
            }
            return {**extra, **table}

        return SourceMap(
            aliased(self.spans),
            aliased(self.scalars),
            aliased(self.keys),
            aliased(self.key_spans),
        )

    @classmethod
    def from_node(cls, root: Optional[yaml.Node]) -> SourceMap:
        spans: Dict[str, Span] = {}
        scalars: Dict[str, Tuple[str, Span]] = {}
        keys: Dict[str, str] = {}
        key_spans: Dict[str, Span] = {}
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
                    Span.from_marks(
                        node.start_mark,  # ty: ignore[invalid-argument-type]
                        node.end_mark,
                    ),
                )
            elif isinstance(node, yaml.MappingNode):
                for key_node, value_node in node.value:
                    key = str(key_node.value)
                    child = f"{path}.{key}" if path else key
                    spans[child] = Span.from_marks(
                        key_node.start_mark, end_mark(value_node)
                    )
                    keys[child] = key
                    key_spans[child] = Span.from_marks(
                        key_node.start_mark, key_node.end_mark
                    )
                    visit(value_node, child)
            elif isinstance(node, yaml.SequenceNode):
                for index, item in enumerate(node.value):
                    child = f"{path}[{index}]"
                    spans[child] = Span.from_marks(item.start_mark, end_mark(item))
                    visit(item, child)

        spans[""] = Span.from_marks(root.start_mark, end_mark(root))
        visit(root, "")
        return cls(spans, scalars, keys, key_spans)


def _is_plain(text: str) -> bool:
    """Whether ``text`` written unquoted, in any context, reads back as itself."""
    if any(character in text for character in ",[]{}"):
        return False
    try:
        return bool(yaml.safe_load(text) == text)
    except yaml.YAMLError:
        return False


def _field(path: str) -> str:
    """The field a path is the value of: ``from`` for ``a.gather.from[1]``."""
    return re.sub(r"(\[\d+\])+$", "", path).rpartition(".")[2]


def _within(candidate: str, path: str) -> bool:
    """Whether ``candidate`` is ``path`` or below it."""
    if not path or candidate == path:
        return True
    return candidate.startswith(path) and candidate[len(path)] in ".["


def closest(
    word: object, candidates: Iterable[str], cutoff: float = 0.6
) -> Optional[str]:
    """The candidate closest to ``word``, if any is at least ``cutoff`` similar."""
    close = difflib.get_close_matches(str(word), list(candidates), n=1, cutoff=cutoff)
    return close[0] if close else None


def did_you_mean(word: object, candidates: Iterable[str]) -> str:
    """`` (perhaps you meant 'x'?)`` for the closest candidate, or ''."""
    close = closest(word, candidates)
    return f" (perhaps you meant '{close}'?)" if close else ""


class Located:
    """A YAML path (relative to the raising validator) and the value it is about."""

    path: Optional[str] = None
    token: Optional[str] = None
    code: str = "invalid-value"
    suggestion: Optional[str] = None
    span: Optional[Span] = None
    #: What the suggestion replaces, when it is not the token.
    edit: Optional[Span] = None
    #: The path is relative to a model whose own place in the plan is unknown.
    relative: bool = False
    #: The token is a value of this field, or a key, not any equal text.
    field: Optional[str] = None
    key: bool = False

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


class PlanWarning(UserWarning):
    """A warning about the plan; its message is usually a ``Finding``."""


class PlanError(ValueError):
    """The rules a plan breaks; pydantic keeps it in the error's context."""

    def __init__(self, findings: Sequence[str]) -> None:
        """``findings`` are messages, each usually a ``Finding``."""
        super().__init__("\n".join(findings))
        self.findings: List[str] = list(findings)


class Finding(Located, str):
    """A located error message, still a ``str``."""

    def __new__(
        cls,
        message: str,
        path: Optional[str] = None,
        *,
        token: Optional[str] = None,
        code: str = "invalid-value",
        suggestion: Optional[str] = None,
        relative: bool = False,
        field: Optional[str] = None,
        key: bool = False,
    ) -> Finding:
        finding = str.__new__(cls, message)
        finding._locate(path, token, code, suggestion)
        finding.relative, finding.field, finding.key = relative, field, key
        return finding


def join_path(base: str, path: Optional[str]) -> str:
    if not path:
        return base
    if not base:
        return path
    return f"{base}{path}" if path.startswith("[") else f"{base}.{path}"


def resolve(
    where: Located, source_map: SourceMap, base: str = "", nth: int = 0
) -> Tuple[Optional[str], Optional[Span]]:
    """The path and span ``where`` points at.

    A token is searched for below the path. A relative path matches any path
    that ends with it and holds the token; ``nth`` picks among those, which
    are equal findings.
    """
    path = join_path(base, where.path) or None
    if where.relative:
        matches = source_map.ending(where.path or "", where.token)
        return matches[nth] if nth < len(matches) else (None, None)
    if where.token is not None:
        exact = source_map.exact(path or "", where.token, nth, where.field, where.key)
        if exact is not None:
            return exact
    if path is None:
        return None, None
    return path, source_map.lookup(path)[1]


def locate(
    message: Union[str, Located],
    source_map: Optional[SourceMap],
    file: Optional[Path],
    base: str = "",
    severity: Severity = Severity.ERROR,
    nth: int = 0,
) -> Diagnostic:
    """A diagnostic for a str or a ``Finding``; ``nth`` picks among equal tokens."""
    where = message if isinstance(message, Located) else Located()
    full_path = join_path(base, where.path) or None
    if where.span is not None:
        path, span = where.path, where.span
    elif source_map is not None:
        path, span = resolve(where, source_map, base, nth)
    else:
        path, span = full_path, None
    edit = where.edit
    if edit is None and source_map is not None and where.token is not None:
        match = source_map.exact(
            full_path or "", where.token, nth, where.field, where.key
        )
        edit = match[1].around(where.token) if match else None
    return Diagnostic(
        severity=severity,
        message=str(message),
        code=where.code,
        path=path,
        file=file,
        span=span,
        suggestion=where.suggestion,
        fix=(
            Fix(edit, where.suggestion)
            if edit and where.suggestion and _is_plain(where.suggestion)
            else None
        ),
    )


def locate_all(
    messages: Iterable[Union[str, Located]],
    source_map: Optional[SourceMap],
    file: Optional[Path],
    base: str = "",
) -> List[Diagnostic]:
    """``locate`` each message; equal findings take successive occurrences."""
    seen: Counter[Tuple[Optional[str], Optional[str], str]] = Counter()
    diagnostics: List[Diagnostic] = []
    for message in messages:
        where = message if isinstance(message, Located) else Located()
        occurrence = (where.path, where.token, str(message))
        diagnostics.append(
            locate(message, source_map, file, base, nth=seen[occurrence])
        )
        seen[occurrence] += 1
    return diagnostics


def warning_finding(warning: warnings.WarningMessage) -> Optional[Located]:
    """The located message of a recorded warning, if it has one."""
    args = getattr(warning.message, "args", ())
    return args[0] if args and isinstance(args[0], Located) else None


@contextmanager
def located_warnings(source_map: SourceMap) -> Generator[None, None, None]:
    """Re-emit the warnings raised inside, each ``Finding`` resolved to its span."""
    caught: List[warnings.WarningMessage] = []
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            yield
    finally:
        occurrences: Counter[Tuple[Optional[str], Optional[str]]] = Counter()
        for w in caught:
            where = warning_finding(w)
            if where is not None:
                key = (where.path, where.token)
                where.path, where.span = resolve(
                    where, source_map, nth=occurrences[key]
                )
                where.token, where.relative = None, False
                occurrences[key] += 1
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)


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
