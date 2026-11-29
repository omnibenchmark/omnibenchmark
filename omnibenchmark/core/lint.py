"""Collect every finding about a plan file as structured diagnostics.

Runs what ``ob validate plan`` checks (YAML syntax, the model, execution
context, validator scripts) and returns the findings instead of printing
them, so the CLI can render them as text, ``file:line:col`` lines or JSON.
"""

import logging
import re
import warnings
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator, List, Optional

import yaml
from pydantic import ValidationError as PydanticValidationError

from omnibenchmark.core.validators import declared_validators, missing_scripts
from omnibenchmark.logging import logger
from omnibenchmark.model import Benchmark
from omnibenchmark.model.diagnostics import (
    Diagnostic,
    Severity,
    Span,
    from_yaml_error,
)
from omnibenchmark.model.validation import BenchmarkParseError, ValidationError

_PACKAGE_DIR = Path(__file__).resolve().parents[1]
_ANSI = re.compile(r"\x1b\[[0-9;]*m")
_LINE_HINT = re.compile(r"\s*\(line (\d+)\)")


class _Collect(logging.Handler):
    def __init__(self) -> None:
        super().__init__(level=logging.WARNING)
        self.records: List[logging.LogRecord] = []

    def emit(self, record: logging.LogRecord) -> None:
        self.records.append(record)


@contextmanager
def _captured_logger_warnings() -> Iterator[_Collect]:
    """Route the package logger's warnings to a list while the plan loads.

    Parsing still reports some deprecations through the logger; captured here
    they become diagnostics instead of text on stdout.
    """
    collect = _Collect()
    handlers, propagate = logger.handlers[:], logger.propagate
    logger.handlers = [collect]
    logger.propagate = False
    try:
        yield collect
    finally:
        logger.handlers, logger.propagate = handlers, propagate


def _about_the_plan(w: warnings.WarningMessage) -> bool:
    """FutureWarnings are how the model flags deprecated plan syntax; other
    categories count only when raised from ob itself (stacklevel can point
    into pydantic, so the file alone is not enough)."""
    if issubclass(w.category, FutureWarning):
        return True
    return Path(w.filename).resolve().is_relative_to(_PACKAGE_DIR)


def _warning(message: str, file: Path, code: str = "warning") -> Diagnostic:
    """A warning, located when its text carries a line hint."""
    span: Optional[Span] = None
    text = _ANSI.sub("", message).strip().removeprefix("[WARN]").strip()
    # format_yaml_warning: "<file>:<line> (context)\n<message>"
    header, _, body = text.partition("\n")
    location = re.match(rf"{re.escape(str(file))}(?::(\d+))?\s*(.*)", header)
    if body and location:
        if location.group(1):
            span = Span(line=int(location.group(1)))
        context = location.group(2)
        text = f"{body.strip()} {context}".strip()
    hint = _LINE_HINT.search(text)
    if hint:
        span = span or Span(line=int(hint.group(1)))
        text = _LINE_HINT.sub("", text, count=1)
    return Diagnostic(
        severity=Severity.WARNING,
        message=" ".join(text.split()),
        code=code,
        file=file,
        span=span,
    )


def _errors(messages, file: Path, code: str = "invalid") -> List[Diagnostic]:
    if isinstance(messages, str):
        messages = [messages]
    return [
        Diagnostic(severity=Severity.ERROR, message=str(m), code=code, file=file)
        for m in messages
    ]


def lint_plan(plan: Path) -> List[Diagnostic]:
    """All diagnostics for the plan at ``plan``, in the order they were found."""
    diagnostics: List[Diagnostic] = []
    model: Optional[Benchmark] = None

    with (
        warnings.catch_warnings(record=True) as caught,
        _captured_logger_warnings() as logged,
    ):
        warnings.simplefilter("always")
        try:
            model = Benchmark.from_yaml(plan)
        except FileNotFoundError:
            diagnostics += _errors("Benchmark YAML file not found.", plan, "io")
        except yaml.YAMLError as e:
            diagnostics.append(from_yaml_error(e, plan))
        except BenchmarkParseError as e:
            diagnostics += e.to_diagnostics()
        except ValidationError as e:
            # Raised by the model's structure checks, which pydantic does not
            # wrap (not a ValueError).
            diagnostics += _errors(e.errors, plan)
        except PydanticValidationError as e:
            diagnostics += _errors([err["msg"] for err in e.errors()], plan)
        except ValueError as e:
            diagnostics += _errors(str(e), plan)
        except Exception as e:  # report, don't crash the editor's linter run
            diagnostics += _errors(f"Unexpected error: {e}", plan, "internal")

        if model is not None:
            benchmark_dir = plan.parent.absolute()
            try:
                model.validate_execution_context(benchmark_dir)
            except ValidationError as e:
                diagnostics += _errors(e.errors, plan)
            for script in missing_scripts(declared_validators(model, benchmark_dir)):
                diagnostics += _errors(
                    f"Validator script not found: {script}", plan, "missing-file"
                )

    found = [
        _warning(
            str(w.message),
            plan,
            "deprecated"
            if issubclass(w.category, (FutureWarning, DeprecationWarning))
            else "warning",
        )
        for w in caught
        if _about_the_plan(w)
    ] + [_warning(r.getMessage(), plan, "deprecated") for r in logged.records]
    seen = set()
    for warning in found:
        key = (warning.message, warning.span)
        if key not in seen:
            seen.add(key)
            diagnostics.append(warning)

    return diagnostics
