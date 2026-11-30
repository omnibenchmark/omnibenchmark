"""Helper functions for parsing and error handling in benchmark models."""

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from pydantic import ValidationError as PydanticValidationError

from .diagnostics import (
    Diagnostic,
    PlanError,
    Severity,
    SourceMap,
    Span,
    loc_to_path,
    locate,
)
from .validation import BenchmarkParseError


@dataclass
class ErrorLocationIndices:
    """Indices extracted from a Pydantic error location tuple."""

    stage_idx: Optional[int] = None
    module_idx: Optional[int] = None
    param_idx: Optional[int] = None
    value_idx: Optional[int] = None


@dataclass
class ErrorContext:
    """Contextual information extracted from benchmark data."""

    stage_id: Optional[str] = None
    module_id: Optional[str] = None
    values: Optional[list] = None


def _extract_indices_from_location(loc: tuple) -> ErrorLocationIndices:
    """Extract stage, module, parameter, and value indices from Pydantic error location.

    Args:
        loc: Location tuple like ('stages', 1, 'modules', 3, 'parameters', 0, 'values', 3)

    Returns:
        ErrorLocationIndices with extracted indices
    """
    indices = ErrorLocationIndices()

    try:
        for i, part in enumerate(loc):
            if i + 1 >= len(loc):
                break
            if part == "stages":
                indices.stage_idx = loc[i + 1]
            elif part == "modules":
                indices.module_idx = loc[i + 1]
            elif part == "parameters":
                indices.param_idx = loc[i + 1]
            elif part == "values":
                indices.value_idx = loc[i + 1]
    except (IndexError, TypeError):
        pass

    return indices


def _get_context_from_data(
    data: Dict[str, Any],
    indices: ErrorLocationIndices,
) -> ErrorContext:
    """Extract stage_id, module_id, and parameter values from data.

    Args:
        data: The parsed YAML data dict
        indices: Location indices from the error

    Returns:
        ErrorContext with extracted contextual information
    """
    context = ErrorContext()

    def item(parent: Any, key: str, index: Optional[int]) -> Optional[dict]:
        """``parent[key][index]`` when the plan has that shape and it is a mapping."""
        items = parent.get(key) if isinstance(parent, dict) else None
        if index is None or not isinstance(items, list) or index >= len(items):
            return None
        return items[index] if isinstance(items[index], dict) else None

    stage = item(data, "stages", indices.stage_idx)
    if stage is None:
        return context
    context.stage_id = stage.get("id", f"<stage index {indices.stage_idx}>")

    module = item(stage, "modules", indices.module_idx)
    if module is None:
        return context
    context.module_id = module.get("id", f"<module index {indices.module_idx}>")

    param = item(module, "parameters", indices.param_idx)
    if param is not None:
        context.values = param.get("values")
    return context


def _locate(source_map: SourceMap, loc: tuple) -> Tuple[Optional[str], Optional[Span]]:
    """The YAML path and span for a Pydantic location; none for the whole plan."""
    path = loc_to_path(loc)
    matched, span = source_map.lookup(path)
    if not matched:
        return path or None, None
    return path, span


def _pydantic_message(error: Any) -> str:
    msg = str(error.get("msg", ""))
    # Pydantic prefixes errors raised as ValueError in validators.
    return msg.removeprefix("Value error, ")


def _diagnostics_from_pydantic(
    errors: list,
    source_map: SourceMap,
    yaml_file_path: Optional[Path],
) -> List[Diagnostic]:
    diagnostics = []
    for error in errors:
        loc = tuple(error.get("loc", ()))
        cause = (error.get("ctx") or {}).get("error")
        if isinstance(cause, PlanError):
            diagnostics += [
                locate(finding, source_map, yaml_file_path, base=loc_to_path(loc))
                for finding in cause.findings
            ]
            continue
        path, span = _locate(source_map, loc)
        if error.get("type") == "missing":
            message = f"Missing required field: '{loc[-1] if loc else ''}'"
            code = "missing-field"
        else:
            message = _pydantic_message(error)
            raised = error.get("type") in ("value_error", "assertion_error")
            code = "invalid-value" if raised else "invalid-type"
        diagnostics.append(
            Diagnostic(
                severity=Severity.ERROR,
                message=message,
                code=code,
                path=path,
                file=yaml_file_path,
                span=span,
            )
        )
    return diagnostics


def convert_pydantic_error_to_parse_error(
    pydantic_error: PydanticValidationError,
    data: Dict[str, Any],
    source_map: SourceMap,
    yaml_file_path: Optional[Path],
) -> BenchmarkParseError:
    """Convert a Pydantic validation error to a BenchmarkParseError with context.

    Args:
        pydantic_error: The Pydantic validation error
        data: The parsed YAML data dict
        source_map: Spans of the YAML paths in the source
        yaml_file_path: Path to the YAML file (if loaded from file)

    Returns:
        BenchmarkParseError with contextual information, and one diagnostic
        per Pydantic error.
    """
    if not pydantic_error.errors():
        return BenchmarkParseError(
            message=str(pydantic_error),
            yaml_file=yaml_file_path,
            original_error=pydantic_error,
        )

    errors = pydantic_error.errors()
    diagnostics = _diagnostics_from_pydantic(errors, source_map, yaml_file_path)

    # If there are multiple errors, format them all
    if len(errors) > 1:
        error_lines = ["Validation failed with multiple errors:"]
        for err in errors:
            loc = err.get("loc", ())
            field = " -> ".join(str(part) for part in loc)
            msg = err.get("msg", "")
            error_type = err.get("type", "")

            if error_type == "missing":
                error_lines.append(f"  - Missing required field: '{field}'")
            else:
                error_lines.append(f"  - Field '{field}': {msg}")

        return BenchmarkParseError(
            message="\n".join(error_lines),
            yaml_file=yaml_file_path,
            line_number=None,  # Multiple errors, no single line number
            original_error=pydantic_error,
            diagnostics=diagnostics,
        )

    # Single error - provide detailed context
    error = errors[0]
    loc = error.get("loc", ())

    # Extract indices from the error location
    indices = _extract_indices_from_location(loc)

    # Get contextual information from the data
    context = _get_context_from_data(data, indices)

    path, span = diagnostics[0].path, diagnostics[0].span

    # Format the message to be more helpful
    msg = error.get("msg", str(pydantic_error))
    error_type = error.get("type", "")
    field = " -> ".join(str(part) for part in loc)

    if error_type == "missing":
        formatted_msg = f"Missing required field: '{field}'"
    else:
        formatted_msg = f"Field '{field}': {msg}"

    return BenchmarkParseError(
        message=formatted_msg,
        yaml_file=yaml_file_path,
        line_number=span.line if span else None,
        stage_id=context.stage_id,
        module_id=context.module_id,
        parameter_index=indices.param_idx,
        values=context.values,
        original_error=pydantic_error,
        yaml_path=path,
        span=span,
        diagnostics=diagnostics,
    )
