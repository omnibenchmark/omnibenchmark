"""A module's own configuration file, ``omnibenchmark.yaml``.

The file sits at the top of a module repository and names the scripts the
module runs:

    entrypoints:
      default: run.py

``ModuleConfig`` is its model and ``check_module_config`` its rules. The
resolver reads entrypoints through them at ``ob run``, ``ob validate module``
checks a file against them, and ``ob schema --module`` prints the JSON schema,
so the three agree on what the file holds. Reading the file from disk is in
``core/module_config.py``.
"""

import shlex
from pathlib import Path
from typing import Any, Dict, List, Optional

from pydantic import BaseModel, ConfigDict, Field

from .diagnostics import (
    Diagnostic,
    Finding,
    Severity,
    SourceMap,
    closest,
    locate,
)

#: The name of the file, at the top of a module repository.
MODULE_CONFIG_FILE = "omnibenchmark.yaml"

#: The entrypoint a plan runs when its module names none.
DEFAULT_ENTRYPOINT = "default"

#: What a file without entrypoints is told to write.
_EXPECTED = (
    "Expected an `entrypoints` mapping, for example `entrypoints: {default: run.py}`."
)


class ModuleConfig(BaseModel):
    """What ``ob`` reads from a module's ``omnibenchmark.yaml``.

    Other top-level keys are the module's own (other tools keep theirs in
    this file) and are left alone.
    """

    model_config = ConfigDict(extra="allow", title="OmniBenchmark module")

    entrypoints: Dict[str, str] = Field(
        ...,
        min_length=1,
        description=(
            "The scripts this module runs, by name. A plan picks one with "
            "`repository.entrypoint`, and runs `default` when it names none. "
            "The value is the script, relative to the top of the repository. "
            "Words before it are a launcher that runs as written: "
            "`denet pca.py` runs `denet ./pca.py`."
        ),
    )

    @classmethod
    def from_data(cls, data: Dict[Any, Any]) -> "ModuleConfig":
        """The model of a file that `check_module_config` found no error in.

        Reads `entrypoints` alone. The other keys are not ours to judge: YAML
        reads a bare `on:` or `123:` as a key that is no string, which a
        model that kept them would refuse. An entrypoint that cannot be run
        is left out: whether that matters depends on which one is asked for.
        """
        return cls(
            entrypoints={
                name: value
                for name, value in data["entrypoints"].items()
                if isinstance(name, str)
                and isinstance(value, str)
                and entrypoint_script(value) is not None
            }
        )

    def script(self, entrypoint: str) -> Optional[str]:
        """The script of an entrypoint: its last word, after any launcher."""
        return entrypoint_script(self.entrypoints[entrypoint])


class ModuleConfigError(ValueError):
    """An ``omnibenchmark.yaml`` that cannot be used, with what is wrong."""

    def __init__(self, diagnostics: List[Diagnostic]) -> None:
        self.diagnostics = [d for d in diagnostics if d.is_error]
        super().__init__(
            " ".join(
                (f"Line {d.span.line}: " if d.span else "") + d.message
                for d in self.diagnostics
            )
        )


def entrypoint_script(value: str) -> Optional[str]:
    """The script an entrypoint value runs, or None if it cannot be read."""
    try:
        words = shlex.split(value)
    except ValueError:
        return None
    return words[-1] if words else None


def _error(
    message: str,
    path: str,
    source_map: SourceMap,
    file: Optional[Path],
    **where: Any,
) -> Diagnostic:
    return locate(Finding(message, path, **where), source_map, file)


def _misspelled(data: Dict[Any, Any]) -> Optional[str]:
    """The top-level key that stands for ``entrypoints``, if one does.

    As strict as for a plan's keys: an editor applies it as a fix.
    """
    keys = [str(key) for key in data if str(key) != "entrypoints"]
    close = closest("entrypoints", keys, cutoff=0.75)
    if close:
        return close
    shorter = [key for key in keys if len(key) >= 3 and "entrypoints".startswith(key)]
    return max(shorter, key=len) if shorter else None


def check_module_config(
    data: Any, source_map: SourceMap, file: Optional[Path] = None
) -> List[Diagnostic]:
    """What is wrong with the parsed content of an ``omnibenchmark.yaml``."""
    if data is None:
        return [
            Diagnostic(
                Severity.ERROR,
                f"The file is empty. {_EXPECTED}",
                code="missing-field",
                path="entrypoints",
                file=file,
            )
        ]
    if not isinstance(data, dict):
        return [
            _error(
                f"The file is not a mapping. {_EXPECTED}",
                "",
                source_map,
                file,
                code="invalid-type",
            )
        ]

    diagnostics: List[Diagnostic] = []
    typo = _misspelled(data)
    if "entrypoints" not in data:
        if typo:
            finding = Finding(
                f"The file has no `entrypoints` key. Found `{typo}`: perhaps "
                f"you meant `entrypoints`? {_EXPECTED}",
                typo,
                code="missing-field",
                suggestion="entrypoints",
            )
            finding.edit = source_map.key_spans[typo].around(typo)
            finding.span = source_map.key_spans[typo]
            diagnostics.append(locate(finding, source_map, file))
        else:
            found = ", ".join(f"`{key}`" for key in data) or "none"
            diagnostics.append(
                Diagnostic(
                    Severity.ERROR,
                    f"The file has no `entrypoints` key (found: {found}). {_EXPECTED}",
                    code="missing-field",
                    path="entrypoints",
                    file=file,
                )
            )
        return diagnostics

    if typo:
        # Both are there: the misspelled one is read by nothing.
        finding = Finding(
            f"Unknown key '{typo}' (perhaps you meant 'entrypoints'?); it is ignored.",
            typo,
            code="unknown-key",
        )
        finding.span = source_map.key_spans[typo]
        diagnostics.append(locate(finding, source_map, file, severity=Severity.WARNING))

    entrypoints = data["entrypoints"]
    if not isinstance(entrypoints, dict):
        diagnostics.append(
            _error(
                "`entrypoints` must be a mapping of a name to a script, for "
                "example `entrypoints: {default: run.py}`.",
                "entrypoints",
                source_map,
                file,
                code="invalid-type",
            )
        )
        return diagnostics
    if not entrypoints:
        diagnostics.append(
            _error(
                "`entrypoints` is empty. Name at least one script, for "
                "example `default: run.py`.",
                "entrypoints",
                source_map,
                file,
                code="invalid-value",
            )
        )
    for name, value in entrypoints.items():
        path = f"entrypoints.{name}"
        if not isinstance(name, str):
            diagnostics.append(
                _error(
                    f"Entrypoint name {name!r} must be a string; quote it.",
                    path,
                    source_map,
                    file,
                    code="invalid-type",
                )
            )
        if not isinstance(value, str):
            diagnostics.append(
                _error(
                    f"Entrypoint '{name}' must be a script path (a string), "
                    f"not {_kind(value)}.",
                    path,
                    source_map,
                    file,
                    code="invalid-type",
                )
            )
        elif entrypoint_script(value) is None:
            reason = "is empty" if not value.strip() else "has an unclosed quote"
            diagnostics.append(
                _error(
                    f"Entrypoint '{name}' {reason}. Give the script to run, "
                    f"for example `run.py`.",
                    path,
                    source_map,
                    file,
                    code="invalid-value",
                )
            )
    return diagnostics


def _kind(value: Any) -> str:
    if value is None:
        return "empty"
    return {dict: "a mapping", list: "a list", bool: "true or false"}.get(
        type(value), f"the number {value}"
    )


def module_json_schema() -> Dict[str, Any]:
    """The JSON schema of ``omnibenchmark.yaml``, for editors.

    It allows other top-level keys, as the loader does. A misspelled
    ``entrypoints`` still shows: the key is required.
    """
    from .schema import DRAFT

    schema = ModuleConfig.model_json_schema()
    schema.pop("additionalProperties", None)
    entrypoints = schema["properties"]["entrypoints"]
    entrypoints.pop("title", None)
    entrypoints["additionalProperties"] = {
        "type": "string",
        "minLength": 1,
        "description": "The script to run, after an optional launcher.",
    }
    entrypoints["properties"] = {
        DEFAULT_ENTRYPOINT: {
            "type": "string",
            "minLength": 1,
            "description": (
                "The script a plan runs when its module names no entrypoint."
            ),
        }
    }
    schema.pop("description", None)
    return {
        "$schema": DRAFT,
        "title": schema.pop("title"),
        "description": ("A module's omnibenchmark.yaml: the scripts the module runs."),
        **schema,
    }
