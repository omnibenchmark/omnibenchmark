"""CLI commands for validation of benchmarks and modules."""

import json
import re
import sys
from pathlib import Path
from typing import List, Optional, Set, Tuple

import click
import yaml
from pydantic import ValidationError as PydanticValidationError

from omnibenchmark.core.metadata import (
    ValidationException,
    validate_module_files,
)
from omnibenchmark.core.repository_utils import (
    RepositoryManager,
    cleanup_temp_repositories,
)
from omnibenchmark.core.validate import ValidationResult
from omnibenchmark.logging import logger
from omnibenchmark.model.diagnostics import CODES, Diagnostic, Severity
from omnibenchmark.model.validation import BenchmarkParseError

from .plan_input import plan_input


def format_pydantic_errors(e: PydanticValidationError) -> str:
    """Format Pydantic validation errors to show which fields are missing or invalid."""
    error_lines = ["Validation failed:"]
    for error in e.errors():
        field = " -> ".join(str(loc) for loc in error["loc"])
        msg = error["msg"]
        error_type = error["type"]

        # Make missing field errors more explicit
        if error_type == "missing":
            error_lines.append(f"  - Missing required field: '{field}'")
        else:
            error_lines.append(f"  - Field '{field}': {msg}")

    return "\n".join(error_lines)


@click.group(name="validate")
@click.pass_context
def validate(ctx):
    """Validate benchmarks and modules."""
    ctx.ensure_object(dict)


_CODE_LIST = ", ".join(CODES)
_CODE_EPILOG = "\b\nDiagnostic codes:\n" + "\n".join(
    f"  {code:<22} {description}" for code, description in CODES.items()
)


def _codes(ctx, param, values: Tuple[str, ...]) -> Set[str]:
    codes = {code.strip() for value in values for code in value.split(",")}
    codes.discard("")
    unknown = sorted(codes - CODES.keys())
    if unknown:
        raise click.BadParameter(
            f"unknown code(s) {', '.join(unknown)}. Known: {_CODE_LIST}."
        )
    return codes


@validate.command("plan", epilog=_CODE_EPILOG)
@click.argument("benchmark", required=False, type=click.Path())
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["text", "gcc", "json"]),
    default="text",
    show_default=True,
    help=(
        "text: readable report. gcc: one 'file:line:col: severity: message' "
        "line per finding, for editors and CI. json: findings with ranges "
        "and codes."
    ),
)
@click.option(
    "--strict", is_flag=True, default=False, help="Exit with 1 on warnings too."
)
@click.option(
    "--ignore",
    "ignore",
    multiple=True,
    metavar="CODE[,CODE...]",
    callback=_codes,
    help=(
        "Drop diagnostics with these codes; comma-separated or repeated. "
        "--ignore missing-file skips the file system checks. "
        f"Codes: {_CODE_LIST}."
    ),
)
@click.option(
    "--select",
    "select",
    multiple=True,
    metavar="CODE[,CODE...]",
    callback=_codes,
    help=(
        "Keep only diagnostics with these codes; comma-separated or repeated. "
        "Codes as for --ignore."
    ),
)
@click.option(
    "--stdin-filename",
    metavar="PATH",
    help=(
        "Read the plan from stdin, e.g. an unsaved editor buffer, and check it "
        "as if saved at PATH: diagnostics name PATH and relative files resolve "
        "against its directory. PATH need not exist."
    ),
)
@click.pass_context
def validate_plan(
    ctx,
    benchmark: Optional[str],
    output_format: str,
    strict: bool,
    ignore: Set[str],
    select: Set[str],
    stdin_filename: Optional[str],
):
    """Validate benchmark YAML plan structure.

    \b
    Checks:
    - YAML syntax is valid
    - Required fields are present
    - Data types are correct
    - References between stages/modules are valid
    - Software environment backends are properly configured

    Exits with 1 when any error is found, or any warning with --strict.
    Diagnostics dropped by --ignore or --select count for neither.
    """
    from omnibenchmark.core.lint import lint_plan

    benchmark, content = plan_input(benchmark, stdin_filename)

    if not (benchmark.endswith(".yaml") or benchmark.endswith(".yml")):
        raise click.UsageError(
            "Invalid benchmark input. Please provide a valid YAML file path."
        )

    if output_format == "text":
        logger.info(f"Validating benchmark plan: {benchmark}")

    diagnostics = [
        d
        for d in lint_plan(Path(benchmark), content)
        if d.code not in ignore and (not select or d.code in select)
    ]
    has_errors = any(d.is_error for d in diagnostics)
    failed = has_errors or (strict and bool(diagnostics))

    if output_format == "json":
        click.echo(
            json.dumps(
                {
                    "version": 1,
                    "diagnostics": [d.to_dict() for d in diagnostics],
                },
                indent=2,
            )
        )
    elif output_format == "gcc":
        for d in diagnostics:
            click.echo(d.format_gcc())
    else:
        for d in diagnostics:
            line = d.span.line if d.span else None
            if d.is_error:
                where = f"{d.file}:{line}: " if line else ""
                logger.error(f"Error: {where}{d.message}")
            else:
                logger.warning(_format_warning_message(d.message, line))
        if not failed:
            logger.info("✅ Benchmark YAML plan validation passed.")
        elif not has_errors:
            logger.error(
                "Benchmark YAML plan validation failed: --strict treats warnings as errors."
            )

    if failed:
        ctx.exit(1)


@validate.command("module")
@click.argument("path", type=click.Path(), required=False)
@click.option(
    "--strict",
    is_flag=True,
    default=False,
    help="Treat warnings as errors and fail on any validation issue.",
)
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["text", "gcc", "json"]),
    default="text",
    show_default=True,
    help=(
        "text: readable report. gcc: one 'file:line:col: severity: message' "
        "line per finding, for editors and CI. json: findings with ranges "
        "and codes."
    ),
)
@click.option(
    "--stdin-filename",
    metavar="PATH",
    help=(
        "Read an omnibenchmark.yaml from stdin, e.g. an unsaved editor "
        "buffer, and check that file alone as if saved at PATH: its scripts "
        "are looked for beside PATH. PATH need not exist."
    ),
)
@click.pass_context
def validate_module(
    ctx,
    path: Optional[str],
    strict: bool,
    output_format: str,
    stdin_filename: Optional[str],
):
    """Validate module metadata and its omnibenchmark.yaml.

    Validates a module repository at PATH. Defaults to current directory if not specified.

    \b
    Checks:
    - omnibenchmark.yaml exists, names at least one entrypoint, and every
      entrypoint's script is in the repository
    - Required files exist (CITATION.cff, LICENSE)
    - CITATION.cff is valid and has required fields
    - License consistency between CITATION.cff and LICENSE file

    A problem in omnibenchmark.yaml is an error: `ob run` would stop on it.
    The other findings are warnings by default. Use --strict to fail on
    warnings too.
    """
    from omnibenchmark.core.module_config import lint_module_config
    from omnibenchmark.model.module_config import MODULE_CONFIG_FILE

    if stdin_filename:
        if path not in (None, "-"):
            raise click.UsageError("Give PATH or --stdin-filename, not both.")
        config_file = Path(stdin_filename)
        diagnostics = lint_module_config(
            config_file,
            sys.stdin.buffer.read(),
            check_files=config_file.parent.is_dir(),
        )
    else:
        module_dir = Path(path or ".").resolve()
        if not module_dir.is_dir():
            raise click.BadParameter(
                f"Directory '{path}' does not exist.", param_hint="'PATH'"
            )
        if output_format == "text":
            logger.info(f"Validating module at: {module_dir}")
        config_file = module_dir / MODULE_CONFIG_FILE
        diagnostics = (
            lint_module_config(config_file) if config_file.is_file() else []
        ) + _module_metadata_diagnostics(module_dir)

    has_errors = any(d.is_error for d in diagnostics)
    failed = has_errors or (strict and bool(diagnostics))

    if output_format == "json":
        click.echo(
            json.dumps(
                {"version": 1, "diagnostics": [d.to_dict() for d in diagnostics]},
                indent=2,
            )
        )
    elif output_format == "gcc":
        for d in diagnostics:
            click.echo(d.format_gcc())
    else:
        for d in diagnostics:
            name = d.file.name if d.file else ""
            where = f"{name}:{d.span.line}: " if d.span and name else ""
            if d.is_error or strict:
                logger.error(f"{where}{d.message}")
            else:
                logger.warning(f"{where}{d.message}")
        if not diagnostics:
            logger.info("✅ Module validation passed")

    if failed:
        ctx.exit(1)


def _module_metadata_diagnostics(module_dir: Path) -> List[Diagnostic]:
    """What the files beside omnibenchmark.yaml lack: citation and license.

    These checks know no line, so each finding names its file alone.
    """
    with RepositoryManager(prefix="omnibenchmark_validate") as repo_manager:
        file_contents = repo_manager.get_repository_files(module_dir)
        files_present = repo_manager.get_files_present(module_dir)
        try:
            result = validate_module_files(
                module_id=module_dir.name,
                citation_content=file_contents.get("citation"),
                license_content=file_contents.get("license"),
                # Checked with its lines by lint_module_config.
                omnibenchmark_content=None,
                files_present=files_present,
                warn_mode=True,
                base_path=str(module_dir),
            )
            issues = [*result.errors, *result.warnings]
        except ValidationException as e:
            issues = list(e.issues)
    cleanup_temp_repositories()
    return [
        Diagnostic(
            severity=Severity.ERROR if issue.is_error else Severity.WARNING,
            message=issue.message,
            code=issue.issue_type.replace("_", "-"),
            file=module_dir / issue.path if issue.path else module_dir,
        )
        for issue in issues
    ]


@validate.command("outputs")
@click.argument("benchmark", type=click.Path(exists=True))
@click.option("--out-dir", default="out", help="Output folder to validate.")
@click.option("-c", "--cores", default=1, type=int, help="Snakemake cores.")
@click.option(
    "--force", is_flag=True, default=False, help="Re-validate everything (--forceall)."
)
@click.pass_context
def validate_outputs(ctx, benchmark, out_dir, cores, force):
    """Run output validators against a benchmark's produced files.

    Generates a wildcard Snakefile under ``out/.validation/`` and runs the
    validators declared on each produced output, in the
    environment named by the plan's ``validators.env``. Pass/fail is recorded per
    output (exit code) for the status report to display.
    """
    from omnibenchmark.backend.validators import run_validators

    try:
        rc = run_validators(
            benchmark=benchmark,
            out_dir=out_dir,
            cores=cores,
            force=force,
        )
    except BenchmarkParseError as e:
        logger.error(
            f"Error: Failed to parse YAML as a valid OmniBenchmark: {e.message}"
        )
        rc = 1
    except PydanticValidationError as e:
        logger.error(f"Error: {format_pydantic_errors(e)}")
        rc = 1
    except ValueError as e:
        logger.error(f"Error: Failed to parse YAML as a valid OmniBenchmark: {e}")
        rc = 1
    ctx.exit(rc)


def _format_warning_message(message: str, line: Optional[int] = None) -> str:
    """A warning as a short yellow ``[WARN] line N: message``."""
    if "should be a string" in message:
        field_match = re.search(
            r"Field '(\w+)' should be a string\. Found \w+ value: ([\d.]+)\.",
            message,
        )
        if field_match:
            field_name, value = field_match.groups()
            message = f"Field '{field_name}' should be quoted in YAML (found: {value})"
    elif "entries' field in inputs is deprecated" in message:
        message = "Use simple list format for inputs instead of 'entries' field"

    yellow = "\033[93m"
    reset = "\033[0m"
    line_info = f" line {line}:" if line else ""

    return f"{yellow}[WARN]{reset}{line_info} {message}"


def _convert_validation_result(
    module_id: str,
    core_result,
    repo_url: Optional[str] = None,
    commit_hash: Optional[str] = None,
    local_repo_exists: bool = False,
    file_contents: Optional[dict] = None,
) -> ValidationResult:
    """Convert validation_core result to ValidationResult format."""
    result = ValidationResult(module_id)

    # Basic info
    result.repository_url = repo_url
    result.commit_hash = commit_hash
    result.local_repo_exists = local_repo_exists

    # File existence
    if file_contents:
        result.citation_file_exists = file_contents.get("citation") is not None
        result.license_file_exists = file_contents.get("license") is not None
        result.omnibenchmark_yaml_exists = (
            file_contents.get("omnibenchmark") is not None
        )

    # Extract citation information
    if file_contents and file_contents.get("citation"):
        try:
            citation_data = yaml.safe_load(file_contents["citation"])
            if isinstance(citation_data, dict):
                result.citation_data = citation_data
                result.citation_file_valid = True
                result.citation_license = citation_data.get("license")
                result.citation_has_license = bool(citation_data.get("license"))
                result.citation_has_authors = bool(citation_data.get("authors"))
        except Exception:
            result.citation_file_valid = False

    # Convert errors and warnings
    if core_result:
        for error in core_result.errors:
            result.add_error(error.message)
        for warning in core_result.warnings:
            result.add_warning(warning.message)

    return result
