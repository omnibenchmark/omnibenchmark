"""Everything ``ob validate plan`` checks, as a list of diagnostics."""

import dataclasses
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
from omnibenchmark.model._unknown_keys import unknown_keys
from omnibenchmark.model.diagnostics import (
    Diagnostic,
    Located,
    Severity,
    SourceMap,
    from_yaml_error,
    join_path,
    load_yaml_with_source_map,
    locate,
    parent_path,
    warning_finding,
)
from omnibenchmark.model.validation import BenchmarkParseError, ValidationError

_PACKAGE_DIR = Path(__file__).resolve().parents[1]
_ANSI = re.compile(r"\x1b\[[0-9;]*m")


class _Collect(logging.Handler):
    def __init__(self) -> None:
        super().__init__(level=logging.WARNING)
        self.records: List[logging.LogRecord] = []

    def emit(self, record: logging.LogRecord) -> None:
        self.records.append(record)


@contextmanager
def _captured_logger_warnings() -> Iterator[_Collect]:
    """Collect the package logger's warnings instead of printing them."""
    collect = _Collect()
    handlers, propagate = logger.handlers[:], logger.propagate
    logger.handlers = [collect]
    logger.propagate = False
    try:
        yield collect
    finally:
        logger.handlers, logger.propagate = handlers, propagate


def _about_the_plan(w: warnings.WarningMessage) -> bool:
    """Located or FutureWarnings, or anything raised from ob's own files."""
    if issubclass(w.category, FutureWarning) or warning_finding(w) is not None:
        return True
    return Path(w.filename).resolve().is_relative_to(_PACKAGE_DIR)


def _warning(message: str, file: Path, code: str = "warning") -> Diagnostic:
    """A warning that carries no location."""
    text = _ANSI.sub("", message).strip().removeprefix("[WARN]").strip()
    return Diagnostic(
        severity=Severity.WARNING,
        message=" ".join(text.split()),
        code=code,
        file=file,
    )


def _errors(messages, file: Path, code: str = "invalid-value") -> List[Diagnostic]:
    if isinstance(messages, str):
        messages = [messages]
    return [
        Diagnostic(severity=Severity.ERROR, message=str(m), code=code, file=file)
        for m in messages
    ]


def _with_unknown_keys(
    diagnostics: List[Diagnostic], source_map: SourceMap, plan: Path
) -> List[Diagnostic]:
    """Add unknown keys; one that looks like a missing field joins its error."""
    diagnostics = list(diagnostics)
    for finding in unknown_keys(Benchmark, source_map):
        unknown = locate(finding, source_map, plan, severity=Severity.WARNING)
        index = None
        if finding.suggestion:
            intended = join_path(
                parent_path(finding.path or "") or "", finding.suggestion
            )
            index = next(
                (
                    i
                    for i, d in enumerate(diagnostics)
                    if d.code == "missing-field" and d.path == intended
                ),
                None,
            )
        if index is None:
            diagnostics.append(unknown)
            continue
        missing = diagnostics[index]
        diagnostics[index] = dataclasses.replace(
            missing,
            message=f"{missing.message}; found "
            f"'{source_map.keys.get(finding.path or '')}' (perhaps a typo?)",
            path=unknown.path,
            span=unknown.span,
            suggestion=finding.suggestion,
            fix=unknown.fix,
        )
    return diagnostics


def _source_map(plan: Path, content: Optional[str]) -> Optional[SourceMap]:
    """The source map of a plan that failed to load, if it parses as YAML."""
    try:
        text = plan.read_text() if content is None else content
        return load_yaml_with_source_map(text)[1]
    except (OSError, yaml.YAMLError):
        return None


def lint_plan(plan: Path, content: Optional[str] = None) -> List[Diagnostic]:
    """All diagnostics for the plan at ``plan``, in the order they were found.

    With ``content``, that text is checked as if saved at ``plan``.
    """
    diagnostics: List[Diagnostic] = []
    model: Optional[Benchmark] = None
    source_map: Optional[SourceMap] = None

    with (
        warnings.catch_warnings(record=True) as caught,
        _captured_logger_warnings() as logged,
    ):
        warnings.simplefilter("always")
        try:
            model, source_map = Benchmark.from_yaml_with_source_map(
                plan, content=content
            )
        except FileNotFoundError:
            diagnostics += _errors("Benchmark YAML file not found.", plan, "io")
        except yaml.YAMLError as e:
            diagnostics.append(from_yaml_error(e, plan))
        except BenchmarkParseError as e:
            diagnostics += e.to_diagnostics()
        except ValidationError as e:
            diagnostics += e.diagnostics or _errors(e.errors, plan)
        except PydanticValidationError as e:
            diagnostics += _errors([err["msg"] for err in e.errors()], plan)
        except ValueError as e:
            diagnostics += _errors(str(e), plan)
        except Exception as e:
            diagnostics += _errors(f"Unexpected error: {e}", plan, "internal")

        if model is not None:
            benchmark_dir = plan.parent.absolute()
            diagnostics += [
                locate(error, source_map, plan)
                for error in model.lineage_errors()
                + model.execution_context_errors(benchmark_dir)
            ]
            for script in missing_scripts(declared_validators(model, benchmark_dir)):
                diagnostics += _errors(
                    f"Validator script not found: {script}", plan, "missing-file"
                )

    if source_map is None:
        source_map = _source_map(plan, content)
    if source_map is not None:
        diagnostics = _with_unknown_keys(diagnostics, source_map, plan)

    found: List[Diagnostic] = []
    for w in caught:
        if not _about_the_plan(w):
            continue
        finding = warning_finding(w)
        if finding is not None:
            found.append(locate(finding, source_map, plan, severity=Severity.WARNING))
        else:
            deprecated = issubclass(w.category, (FutureWarning, DeprecationWarning))
            found.append(
                _warning(
                    str(w.message), plan, "deprecated" if deprecated else "warning"
                )
            )
    for record in logged.records:
        finding = getattr(record, "finding", None)
        if isinstance(finding, Located):
            found.append(locate(finding, source_map, plan, severity=Severity.WARNING))
        else:
            found.append(_warning(record.getMessage(), plan, "deprecated"))
    seen = set()
    for warning in found:
        key = (warning.message, warning.span)
        if key not in seen:
            seen.add(key)
            diagnostics.append(warning)

    return diagnostics
