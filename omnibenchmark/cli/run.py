"""cli commands related to benchmark/module execution and start"""

import json
import logging
import os
import re
import subprocess
import sys
import time
from collections import deque
from pathlib import Path
from typing import Optional

import click
from pydantic import ValidationError as PydanticValidationError

from omnibenchmark.backend._metric_collector import resolve_metric_collectors
from omnibenchmark.backend.resolver import ModuleResolver
from omnibenchmark.backend._manifest import write_run_manifest
from omnibenchmark.backend._metadata import save_metadata
from omnibenchmark.core.run_record import (
    benchmark_record,
    identity_mismatch,
    selection_of,
    write_run_record,
)
from omnibenchmark.backend.snakemake import (
    BACKEND_FLAGS,
    SnakemakeGenerator,
    snakemake_bin,
    with_container_binds,
)
from omnibenchmark.core import BenchmarkExecution
from omnibenchmark.core._paths import (
    truncate_filename,
    collect_path_exclusions,
)
from omnibenchmark.core._expand import expand_gather_stage, expand_scatter_stage
from omnibenchmark.core._human_view import build_human_view
from omnibenchmark.core._prune import (
    apply_until_filter,
    capability_prune_summary,
    filter_collectors_by_stages,
    collector_skip_message,
    select_capable_modules,
)
from omnibenchmark.config import conda_env
from omnibenchmark.cli.formatting import format_diagnostics, pretty_print_parse_error
from omnibenchmark.logging import logger
from omnibenchmark.core import populate_git_cache
from omnibenchmark.core import hooks
from omnibenchmark.model import SoftwareBackendEnum
from omnibenchmark.model.benchmark import APIVersion
from omnibenchmark.core import failures
from omnibenchmark.model.failure import FailureKind
from omnibenchmark.model.validation import BenchmarkParseError, ValidationError


def format_pydantic_errors(e: PydanticValidationError) -> str:
    """Format Pydantic validation errors to show which fields are missing or invalid."""
    error_lines = ["Validation failed:"]
    for error in e.errors():
        field = " -> ".join(str(loc) for loc in error["loc"])
        msg = error["msg"]
        error_type = error["type"]

        if error_type == "missing":
            error_lines.append(f"  - Missing required field: '{field}'")
        else:
            error_lines.append(f"  - Field '{field}': {msg}")

    return "\n".join(error_lines)


@click.command(
    name="run",
    context_settings=dict(allow_extra_args=True, ignore_unknown_options=True),
)
@click.argument("benchmark", type=click.Path(exists=True))
@click.option(
    "-c",
    "--cores",
    help="Use at most N CPU cores in parallel. Default is 1.",
    type=int,
    default=1,
)
@click.option(
    "-d",
    "--dry",
    help="Dry run (only generate Snakefile, don't execute).",
    is_flag=True,
    default=False,
)
@click.option(
    "-k",
    "--continue-on-error",
    help="Go on with independent jobs if a job fails (--keep-going in snakemake).",
    is_flag=True,
    default=False,
)
@click.option(
    "--timeout",
    help="Kill a module that runs longer, e.g. 90s, 30m, 2h, 1d; it is recorded as timed out.",
    default=None,
    callback=lambda ctx, param, value: _duration(value),
)
@click.option(
    "--retry-failed",
    help="Rerun nodes that failed in an earlier run; optionally only these kinds, e.g. timed_out,crashed.",
    is_flag=False,
    flag_value="all",
    default=None,
)
@click.option(
    "--out-dir",
    help="Output folder name. Default: `out`",
    default=None,
    type=str,
)
@click.option(
    "--dirty",
    help="Allow local path module references with uncommitted changes. Use for development only.",
    is_flag=True,
    default=False,
)
@click.option(
    "--unpinned",
    help="Allow unpinned branch references on remote repos (resolved to HEAD at run time). Use for development only.",
    is_flag=True,
    default=False,
)
@click.option(
    "--yes",
    "-y",
    "yes_flag",
    help="Deprecated: accepted for backward compatibility, has no effect.",
    is_flag=True,
    default=False,
    hidden=True,
)
@click.option(
    "--use-remote-storage",
    help="Execute and store results remotely using S3 storage configured in the benchmark YAML.",
    is_flag=True,
    default=False,
)
@click.option(
    "-m",
    "--module",
    "module_filter",
    default=None,
    type=str,
    help=(
        "Run only the sub-graph needed for a single module (development mode). "
        "Prunes all stages after the target module's stage and keeps only the "
        "first upstream input × parameter expansion for each module."
    ),
)
@click.option(
    "--telemetry",
    is_flag=True,
    default=False,
    help="Emit OTLP telemetry as JSON Lines to stdout (disables Rich progress).",
)
@click.option(
    "--telemetry-output",
    type=click.Path(),
    default=None,
    help="Write telemetry to file instead of stdout. Allows Rich progress to remain active. Implies --telemetry.",
)
@click.option(
    "--with-capability",
    "with_capability",
    multiple=True,
    metavar="NAME",
    help=(
        "Declare a host capability available on this machine (repeatable). "
        "Modules whose requires_capabilities are not all provided are pruned. "
        "Example: --with-capability gpu --with-capability large_mem"
    ),
)
@click.option(
    "--until",
    "until_stage",
    default=None,
    type=str,
    help=(
        "Stop the pipeline at and including the named stage. "
        "Only the named stage and its transitive ancestors are kept in the "
        "resolved DAG, and metric collectors whose inputs reference pruned "
        "stages are skipped."
    ),
)
@click.option(
    "--filter",
    "filter_arg",
    default=None,
    metavar="FILE|BLOB",
    help=(
        "Run a slice of the benchmark defined by an obfilter selection: a path to a "
        "YAML/JSON file of picks, a file containing a packed blob, or an inline packed "
        "blob. Prunes the DAG to the picked stages/modules/param-combos. Incompatible with -m/--module."
    ),
)
@click.option(
    "--allow-drift",
    is_flag=True,
    default=False,
    help=(
        "With --filter: if the benchmark has changed since the filter was made and "
        "some selected stages/modules/parameters no longer exist, run the part that "
        "still matches instead of erroring. Skipped selections are listed as warnings."
    ),
)
@click.option(
    "--no-hooks",
    is_flag=True,
    default=False,
    help="Don't run the pre-run and post-run hooks configured in omnibenchmark.cfg.",
)
@click.argument("snakemake_args", nargs=-1, type=click.UNPROCESSED)
@click.pass_context
def run(
    ctx,
    benchmark,
    cores,
    dry,
    continue_on_error,
    timeout,
    retry_failed,
    out_dir,
    dirty,
    unpinned,
    yes_flag,
    use_remote_storage,
    module_filter,
    telemetry,
    telemetry_output,
    with_capability,
    until_stage,
    filter_arg,
    allow_drift,
    no_hooks,
    snakemake_args,
):
    """Run a benchmark.

    BENCHMARK: Path to benchmark YAML file.

    This command:
    1. Fetches and caches all module repositories
    2. Resolves modules and generates an explicit Snakefile
    3. Runs snakemake on the generated Snakefile

    Any arguments after -- are passed directly to snakemake.

    Examples:

      ob run benchmark.yaml                    # Run full benchmark
      ob run benchmark.yaml --cores 8          # Run with 8 cores
      ob run benchmark.yaml --dry              # Generate Snakefile only
      ob run benchmark.yaml --dirty            # Allow local paths with uncommitted changes
      ob run benchmark.yaml --unpinned         # Allow branch refs on remote repos
      ob run benchmark.yaml -m M1              # Dev mode: run only module M1
      ob run benchmark.yaml --telemetry         # Emit OTLP/JSONL telemetry to stdout
      ob run benchmark.yaml -- --rerun-triggers mtime  # Pass flags to snakemake
      ob run benchmark.yaml -- --forceall      # Force re-run all rules
    """
    ctx.ensure_object(dict)

    debug = ctx.obj.get("DEBUG", False)

    if dirty:
        logger.warning(
            "Running in --dirty mode: local paths with uncommitted changes allowed. "
            "Results may not be reproducible."
        )
    if unpinned:
        logger.warning(
            "--unpinned mode: branch refs allowed, results may not be reproducible."
        )

    if module_filter:
        logger.warning(
            f"-m {module_filter}: single execution path, first param expansion only."
        )

    if module_filter and until_stage:
        log_error_and_quit(
            logger,
            "--until and -m/--module cannot be combined: -m already truncates "
            "the DAG at the target module's stage.",
        )
        return

    if module_filter and filter_arg:
        log_error_and_quit(
            logger,
            "--filter and -m/--module cannot be combined: both define the execution "
            "selection (-m is dev mode, --filter is a curated slice).",
        )
        return

    filter_blob = None
    if filter_arg:
        from omnibenchmark.filter import load_filter, FilterError

        packed = filter_arg
        try:
            # An inline blob longer than NAME_MAX makes exists() raise ENAMETOOLONG
            # on Python < 3.13 instead of answering False.
            is_path = Path(filter_arg).exists()
        except OSError:
            is_path = False
        if is_path:
            packed = Path(filter_arg).read_text().strip()
        try:
            filter_blob = load_filter(packed)
        except FilterError as e:
            log_error_and_quit(logger, f"--filter: {e}")
            return

    _run_benchmark(
        benchmark_path=benchmark,
        cores=cores,
        dry=dry,
        continue_on_error=continue_on_error,
        timeout=timeout,
        retry_failed=retry_failed,
        out_dir=out_dir,
        debug=debug,
        dirty=dirty,
        unpinned=unpinned,
        use_remote_storage=use_remote_storage,
        module_filter=module_filter,
        telemetry=telemetry,
        telemetry_output=telemetry_output,
        available_capabilities=set(with_capability),
        until_stage=until_stage,
        filter_blob=filter_blob,
        allow_drift=allow_drift,
        snakemake_args=list(snakemake_args),
        run_hooks=not no_hooks,
    )


def _run_benchmark(
    benchmark_path,
    cores,
    dry,
    continue_on_error,
    out_dir,
    debug,
    dirty,
    unpinned=False,
    use_remote_storage=False,
    module_filter=None,
    telemetry=None,
    telemetry_output=None,
    available_capabilities=None,
    until_stage=None,
    filter_blob=None,
    allow_drift=False,
    snakemake_args=None,
    timeout=None,
    retry_failed=None,
    run_hooks=True,
):
    """Run a full benchmark, or a single-module sub-graph when module_filter is set."""
    start_time = time.time()

    out_dir = out_dir if out_dir else "out"
    out_dir_path = Path(out_dir)

    # --telemetry-output implies --telemetry.
    telemetry = telemetry or bool(telemetry_output)

    # Telemetry to stdout disables Rich progress (they would compete for stdout).
    use_telemetry_stdout = telemetry and not telemetry_output

    try:
        benchmark_path_abs = Path(benchmark_path).resolve()
        b = BenchmarkExecution(benchmark_path_abs, out_dir_path)
        logger.info("Benchmark YAML file integrity check passed.")
    except PydanticValidationError as e:
        log_error_and_quit(
            logger, f"Failed to load benchmark:\n{format_pydantic_errors(e)}"
        )
        return
    except BenchmarkParseError as e:
        formatted_error = pretty_print_parse_error(e)
        log_error_and_quit(logger, f"Failed to load benchmark: {formatted_error}")
        return
    except ValidationError as e:
        detail = format_diagnostics(e.diagnostics) if e.diagnostics else str(e)
        log_error_and_quit(logger, f"Failed to load benchmark: {detail}")
        return
    except Exception as e:
        log_error_and_quit(logger, f"Failed to load benchmark: {e}")
        return

    # Before anything is written: one benchmark id and version per out dir.
    mismatch = identity_mismatch(b.model, out_dir_path, versioned=use_remote_storage)
    if mismatch:
        log_error_and_quit(logger, mismatch)
        return

    use_clean_ui = not debug

    # Suppress logging when streaming telemetry to stdout (would interleave with JSONL).
    if use_telemetry_stdout:
        logging.getLogger("omnibenchmark").setLevel(logging.WARNING)

    # Hooks (design 016): none on --dry, which writes nothing. Before the
    # telemetry emitter, which creates its output file.
    if not run_hooks:
        logger.info("Skipping hooks (--no-hooks).")
    run_hooks = run_hooks and not dry
    provenance = b.model.provenance
    # the same value the run record holds (007 §4.6)
    selection = selection_of(module_filter, until_stage, filter_blob)
    hook_env = {
        "OB_PLAN_ID": b.model.id,
        "OB_PLAN_VERSION": str(b.model.get_version()),
        "OB_PLAN_URL": (provenance and provenance.canonical_url) or "",
        "OB_SELECTION": json.dumps(selection) if selection else "",
    }
    if run_hooks:
        hooks.log_active()
        if hooks.run("pre-run", benchmark_path_abs, out_dir_path, env=hook_env):
            logger.error("pre-run hook stopped the run.")
            sys.exit(hooks.VETO)

    # post-run runs exactly once whenever pre-run ran, with ob's exit status,
    # whatever ends the run: resolution errors, snakemake, Ctrl-C (016 §3)
    rc = 0
    try:
        # Setup telemetry emitter early so pre-snakemake phases are traced.
        telemetry_emitter = None
        trace = None  # where the spans go, for runs.jsonl
        if telemetry:
            from omnibenchmark.telemetry import TelemetryEmitter

            if telemetry_output:
                telemetry_emitter = TelemetryEmitter(output=Path(telemetry_output))
                trace = str(Path(telemetry_output).resolve())
            else:
                telemetry_emitter = TelemetryEmitter()
                trace = "stdout"

        # Step 1: Populate git cache (fetch all repos)
        resolution_start_ns = int(time.time() * 1_000_000_000)
        populate_git_cache(b, quiet=use_clean_ui, cores=cores)

        # Step 2: Generate explicit Snakefile
        try:
            resolved_nodes = _generate_explicit_snakefile(
                benchmark=b,
                benchmark_yaml_path=benchmark_path_abs,
                out_dir=out_dir_path,
                cores=cores,
                quiet=use_clean_ui,
                start_time=start_time,
                dirty=dirty,
                unpinned=unpinned,
                module_filter=module_filter,
                available_capabilities=available_capabilities,
                until_stage=until_stage,
                filter_blob=filter_blob,
                allow_drift=allow_drift,
            )
        except ValueError as e:
            log_error_and_quit(logger, str(e))
            return

        # Initialize telemetry with resolved nodes and emit module-resolution span
        if telemetry_emitter and resolved_nodes:
            stages = [{"id": s.id, "name": s.name or s.id} for s in b.model.stages]
            telemetry_emitter.emit_manifest(
                benchmark_name=b.model.get_name(),
                benchmark_version=b.model.get_version(),
                benchmark_author=b.model.get_author(),
                software_backend=str(b.get_benchmark_software_backend().value),
                cores=cores,
                stages=stages,
                resolved_nodes=resolved_nodes,
            )
            resolution_end_ns = int(time.time() * 1_000_000_000)
            telemetry_emitter.emit_phase_span(
                name="setup: module resolution",
                phase="module_resolution",
                setup_type="resolution",
                output=f"Resolved {len(resolved_nodes)} nodes",
                start_time_ns=resolution_start_ns,
                end_time_ns=resolution_end_ns,
            )

        # A dry run records nothing: out/ stays bound to the runs that executed.
        if not dry:
            # The trace's traceId is the run_id, so spans join runs.jsonl lines by value.
            manifest = write_run_manifest(
                output_dir=out_dir_path,
                run_id=telemetry_emitter.trace_id if telemetry_emitter else None,
                benchmark=benchmark_record(b.model),
            )
            hook_env["OB_RUN_ID"] = manifest["run_id"]
            save_metadata(
                benchmark_yaml_path=benchmark_path_abs,
                output_dir=out_dir_path,
                nodes=resolved_nodes,
            )
            write_run_record(
                out_dir_path,
                manifest,
                benchmark_path_abs,
                node_ids=(n.id for n in resolved_nodes),
                selection=selection,
                filter_blob=filter_blob,
                capabilities=available_capabilities or (),
                trace=trace,
            )

        if dry:
            software_backend = b.get_benchmark_software_backend()
            hint = ""
            if software_backend == SoftwareBackendEnum.conda:
                hint = " --use-conda"
            logger.info("\nSnakefile generated. To execute:")
            logger.info(f"  cd {out_dir} && snakemake{hint} --cores {cores}")
            # A foreach producer is a checkpoint: the jobs below it exist only
            # once it has run, so a dry run of Snakemake stops there (013 §5).
            from omnibenchmark.core._paths import path_wildcards

            for producer in (n for n in resolved_nodes if n.foreach):
                name = producer.foreach[0]
                below = sum(
                    1
                    for n in resolved_nodes
                    if n is not producer
                    and any(name in path_wildcards(p) for p in n.inputs.values())
                )
                logger.warning(
                    f"Stage '{producer.stage_id}' chooses its '{name}' values at run "
                    f"time (checkpoint): the {below} nodes below it are patterns, so "
                    f"`snakemake -n` cannot list their jobs until it has run. Run "
                    f"`ob run --until {producer.stage_id}` first to see the full DAG."
                )
            sys.exit(0)

        # Build extra Snakemake args, adding S3 remote storage flags if requested
        extra_args = list(snakemake_args or [])
        if use_remote_storage:
            from omnibenchmark.remote.storage import (
                get_storage_from_benchmark,
                remote_storage_snakemake_args,
            )

            # Ensure the S3 bucket exists before running
            get_storage_from_benchmark(b)
            storage_opts = remote_storage_snakemake_args(b)
            for key, value in storage_opts.items():
                if isinstance(value, bool):
                    if value:
                        extra_args.append(f"--{key}")
                elif value is not None:
                    extra_args.extend([f"--{key}", str(value)])

        if retry_failed:
            kinds = None if retry_failed == "all" else set(retry_failed.split(","))
            unknown = (kinds or set()) - {k.value for k in FailureKind}
            if unknown:
                log_error_and_quit(
                    logger, f"--retry-failed: unknown kind {sorted(unknown)}"
                )
            n = failures.clear(out_dir_path, resolved_nodes, kinds)
            logger.info(f"Retrying {n} failed node(s).")

        # Step 3: Run snakemake
        _run_snakemake(
            out_dir=out_dir_path,
            cores=cores,
            continue_on_error=continue_on_error,
            software_backend=b.get_benchmark_software_backend(),
            debug=debug,
            extra_snakemake_args=extra_args,
            telemetry_emitter=telemetry_emitter,
            benchmark=b,
            resolved_nodes=resolved_nodes,
            plan_dir=benchmark_path_abs.parent,
            timeout=timeout,
        )

    except SystemExit as e:
        rc = e.code if isinstance(e.code, int) else (0 if e.code is None else 1)
        raise
    except BaseException as e:
        rc = 130 if isinstance(e, KeyboardInterrupt) else 1
        raise
    finally:
        if run_hooks:
            hooks.run("post-run", benchmark_path_abs, out_dir_path, rc, env=hook_env)


def _duration(value: Optional[str]) -> Optional[int]:
    if value is None:
        return None
    try:
        return failures.parse_duration(value)
    except ValueError as e:
        raise click.BadParameter(str(e))


def _read_rule_log(out_dir: Path, rule_name: str) -> Optional[str]:
    """Read the per-rule log file if it exists."""
    log_path = out_dir / ".logs" / truncate_filename(f"{rule_name}.log")
    if log_path.exists():
        try:
            return log_path.read_text()
        except Exception:
            return None
    return None


def _physical_mem_mb() -> Optional[int]:
    """Physical RAM in MB, or None where the platform cannot say."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") // 10**6
    except (ValueError, OSError, AttributeError):
        return None


# Flags that hand scheduling to something other than the local machine, or that
# may already carry a budget of their own.
_NO_MEM_BUDGET_FLAGS = ("--executor", "-e", "--profile", "--workflow-profile")


def _with_mem_budget(snakemake_args: list) -> list:
    """Add a global ``mem_mb`` budget of 90% of physical RAM to a local run.

    Snakemake schedules on a rule's ``mem_mb`` only when a global limit for it
    exists. Without one, a stage's ``resources.mem_mb`` is ignored and
    ``--cores N`` starts N jobs however much memory each declares. The budget
    limits how many jobs start; it does not cap what a running job uses.
    Rules that declare no ``mem_mb`` are unaffected.

    A ``mem_mb`` the user passes in ``--resources`` wins, and nothing is added
    when an executor or a profile is in play.
    """
    args = list(snakemake_args)
    if any(a.split("=")[0] in _NO_MEM_BUDGET_FLAGS for a in args):
        return args
    if any(a.startswith("mem_mb=") for a in args):
        return args
    total = _physical_mem_mb()
    if total is None:
        return args
    budget = f"mem_mb={total * 9 // 10}"
    if "--resources" in args:
        # argparse keeps only the last --resources, so join the user's list.
        args.insert(args.index("--resources") + 1, budget)
        return args
    return args + ["--resources", budget]


def _without_code_trigger(snakemake_args: list) -> list:
    """Snakemake's default rerun triggers minus ``code`` (api >= 0.8.0).

    The rule text is ob's: the node wrapper and how a module is called. A new
    ob changing it is not a reason to recompute a tree. A module change still
    reruns its nodes through ``params`` (``module_dir`` holds the commit). The
    user's own ``--rerun-triggers`` wins.
    """
    args = list(snakemake_args)
    if any(a.split("=")[0] == "--rerun-triggers" for a in args):
        return args
    return args + ["--rerun-triggers", "mtime", "params", "input", "software-env"]


_SETUP_STEPS = [
    (re.compile(r"Building DAG of jobs"), "building DAG"),
    (re.compile(r"Creating conda environment (\S+?)\.*$"), "building conda env {}"),
    (re.compile(r"Pulling singularity image (\S+?)\.?$"), "pulling image {}"),
]


def _setup_step(line: str) -> Optional[str]:
    """What Snakemake is doing before the first job, from one log line (#420)."""
    for pattern, label in _SETUP_STEPS:
        m = pattern.search(line)
        if m:
            return label.format(*m.groups())
    return None


def _run_snakemake(
    out_dir: Path,
    cores: int,
    continue_on_error: bool,
    software_backend: SoftwareBackendEnum,
    debug: bool,
    extra_snakemake_args: Optional[list] = None,
    telemetry_emitter=None,
    benchmark: Optional[BenchmarkExecution] = None,
    resolved_nodes: Optional[list] = None,
    plan_dir: Optional[Path] = None,
    timeout: Optional[int] = None,
):
    """Run snakemake on the generated Snakefile.

    Args:
        out_dir: Output directory containing the Snakefile.
        cores: Number of cores to use.
        continue_on_error: Whether to continue on job failures.
        software_backend: Software backend (determines --use-conda etc.).
        debug: Whether to enable verbose output (shows full output instead of progress).
        extra_snakemake_args: Extra args appended to the snakemake command line.
        telemetry_emitter: Pre-initialized TelemetryEmitter (or None).
        benchmark: BenchmarkExecution instance (for telemetry metadata).
        resolved_nodes: List of ResolvedNode objects (for telemetry manifest).
        plan_dir: Directory of the benchmark YAML, bound into container jobs.
    """
    from omnibenchmark.progress import ProgressDisplay, InteractiveProgress
    from datetime import datetime

    def normalize_rule_name(name: str) -> str:
        return name.replace(".", "_")

    snakefile_path = out_dir / "Snakefile"

    if not snakefile_path.exists():
        log_error_and_quit(logger, f"Snakefile not found at {snakefile_path}")
        return

    logs_dir = out_dir.resolve() / ".logs"
    logs_dir.mkdir(parents=True, exist_ok=True)

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_file = logs_dir / f"snakemake_{timestamp}.log"

    # Detect whether the emitter is streaming to stdout. If so, suppress Rich UI.
    use_telemetry_stdout = (
        telemetry_emitter is not None
        and getattr(telemetry_emitter, "_file_handle", None) is sys.stdout
    )

    cmd = [snakemake_bin(), "--snakefile", "Snakefile", "--cores", str(cores)]
    if software_backend in BACKEND_FLAGS:
        cmd.append(BACKEND_FLAGS[software_backend])

    if continue_on_error:
        cmd.append("--keep-going")

    if debug:
        cmd.extend(["--verbose", "--debug"])

    extra = _with_mem_budget(extra_snakemake_args or [])
    if plan_dir is not None and software_backend in (
        SoftwareBackendEnum.apptainer,
        SoftwareBackendEnum.docker,
    ):
        extra = with_container_binds(extra, plan_dir, out_dir)
    if benchmark and benchmark.model.api_version >= APIVersion.V0_8_0:
        extra = _without_code_trigger(extra)
    cmd.extend(extra)
    # On a cluster the scheduler's walltime must outlast ours, or the job is
    # killed before the wrapper records the timeout (design 014 §3.4).
    if timeout and any(a.split("=")[0] in _NO_MEM_BUDGET_FLAGS for a in cmd):
        if "--default-resources" not in cmd:
            cmd += ["--default-resources", f"runtime={timeout // 60 + 5}"]

    env = None
    if software_backend == SoftwareBackendEnum.conda:
        try:
            env = conda_env()
        except ValueError as e:
            log_error_and_quit(logger, str(e))
            return
    # Read by the node wrapper, backend/ob_node.sh. The environment, not the
    # rule text, so changing either reruns nothing.
    env = dict(env or os.environ)
    env["OB_TIMEOUT"] = str(timeout or 0)
    env["OB_CONTINUE_ON_ERROR"] = "1" if continue_on_error else "0"

    # Patch the manifest with the exact snakemake invocation
    manifest_path = out_dir / ".metadata" / "manifest.json"
    if manifest_path.exists():
        try:
            import json as _json

            _manifest = _json.loads(manifest_path.read_text())
            _manifest["snakemake_cmd"] = cmd
            _manifest["timeout_s"] = timeout
            manifest_path.write_text(_json.dumps(_manifest, indent=2) + "\n")
        except Exception:
            pass

    original_dir = os.getcwd()
    out_dir = out_dir.resolve()  # still valid after the chdir
    os.chdir(out_dir)

    # No Rich console when telemetry is competing for stdout.
    summary_console = None if use_telemetry_stdout else ProgressDisplay().console

    try:
        if debug:
            logger.info(f"Running: {' '.join(cmd)}")
            logger.info(f"Log file: {log_file}")

            with open(log_file, "w") as f:
                result = subprocess.run(
                    cmd, stdout=f, stderr=subprocess.STDOUT, env=env
                )

            with open(log_file, "r", encoding="utf-8", errors="replace") as f:
                print(f.read())
        elif use_telemetry_stdout:
            # Telemetry-to-stdout mode: no Rich progress, just emit telemetry events.
            # use_telemetry_stdout is derived from telemetry_emitter, so it's set here.
            assert telemetry_emitter is not None
            process = subprocess.Popen(
                cmd,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
            )

            rule_start_pattern = re.compile(r"rule ([\w.]+):")
            job_error_pattern = re.compile(r"Error in rule ([\w.]+):")
            localrule_pattern = re.compile(r"localrule ([\w.]+):")

            current_rule: Optional[str] = None
            completed_jobs = 0
            failed_rules: list[str] = []

            # Buffers for telemetry payloads.
            rule_output_buffer: deque = deque(maxlen=100)
            capturing_error = False
            error_lines: list[str] = []

            setup_buffer: list[str] = []
            first_rule_seen = False
            setup_start_ns = int(time.time() * 1_000_000_000)
            telemetry_emitter.emit_phase_started(
                "environment preparation", "environment_setup"
            )

            assert process.stdout is not None
            with open(log_file, "w") as f:
                for line in process.stdout:
                    f.write(line)
                    f.flush()

                    line_stripped = line.strip()

                    if not first_rule_seen:
                        setup_buffer.append(line_stripped)
                    else:
                        rule_output_buffer.append(line_stripped)

                    if capturing_error:
                        error_lines.append(line_stripped)

                    match = rule_start_pattern.search(line) or localrule_pattern.search(
                        line
                    )
                    if match:
                        if not first_rule_seen:
                            setup_end_ns = int(time.time() * 1_000_000_000)
                            telemetry_emitter.emit_setup_span(
                                "\n".join(setup_buffer),
                                setup_start_ns,
                                setup_end_ns,
                            )
                            first_rule_seen = True

                        current_rule = normalize_rule_name(match.group(1))
                        rule_output_buffer.clear()
                        telemetry_emitter.rule_started(current_rule)

                    if (
                        "Finished job" in line
                        or "Finished jobid" in line
                        or "Nothing to be done" in line
                    ):
                        completed_jobs += 1
                        if current_rule:
                            snakemake_output = "\n".join(rule_output_buffer)
                            rule_log = _read_rule_log(Path("."), current_rule)
                            full_output = (
                                f"{snakemake_output}\n--- Command Output ---\n{rule_log}"
                                if rule_log
                                else snakemake_output
                            )
                            telemetry_emitter.rule_completed(
                                current_rule, stdout=full_output
                            )
                        rule_output_buffer.clear()

                    err_match = job_error_pattern.search(line)
                    if err_match:
                        failed_rule = normalize_rule_name(err_match.group(1))
                        if failed_rule not in failed_rules:
                            failed_rules.append(failed_rule)
                        capturing_error = True
                        error_lines = [line_stripped]

                    if capturing_error and (
                        line_stripped == ""
                        or "Shutting down" in line
                        or "Error executing rule" in line
                    ):
                        if failed_rules:
                            snakemake_output = "\n".join(rule_output_buffer)
                            rule_log = _read_rule_log(Path("."), failed_rules[-1])
                            stderr = (
                                f"{snakemake_output}\n--- Command Output ---\n{rule_log}"
                                if rule_log
                                else (snakemake_output or "\n".join(error_lines))
                            )
                            telemetry_emitter.rule_failed(
                                failed_rules[-1],
                                f"Error in rule {failed_rules[-1]}",
                                stderr=stderr,
                            )
                        capturing_error = False
                        error_lines = []

            process.wait()
            result = process

            # Edge case: no rules ever ran — still emit a setup span.
            if not first_rule_seen and setup_buffer:
                setup_end_ns = int(time.time() * 1_000_000_000)
                telemetry_emitter.emit_setup_span(
                    "\n".join(setup_buffer), setup_start_ns, setup_end_ns
                )

            telemetry_emitter.benchmark_completed(
                success=(result.returncode == 0),
                message=(
                    f"Completed {completed_jobs} jobs"
                    if result.returncode == 0
                    else f"Failed with {len(failed_rules)} error(s)"
                ),
            )
        else:
            # summary_console is only None when use_telemetry_stdout is True,
            # which is handled by the elif branches above; pyright can't see that.
            assert summary_console is not None
            summary_console.print(f"[dim]Running: {' '.join(cmd)}[/dim]")
            summary_console.print(f"[dim]Log file: {log_file}[/dim]")
            summary_console.print()

            process = subprocess.Popen(
                cmd,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
                encoding="utf-8",  # don't depend on locale
                errors="replace",  # torn multibyte chars on the merged pipe
                # (concurrent --cores>1 jobs) must not kill the runner
            )

            rule_start_pattern = re.compile(r"rule ([\w.]+):")
            job_error_pattern = re.compile(r"Error in rule ([\w.]+):")
            localrule_pattern = re.compile(r"localrule ([\w.]+):")

            progress: InteractiveProgress | None = None
            total_jobs = None
            current_rule = None

            # Telemetry buffers (only used when telemetry_emitter is set).
            rule_output_buffer: deque = deque(maxlen=100)
            capturing_error = False
            error_lines: list[str] = []
            setup_buffer: list[str] = []
            first_rule_seen = False
            setup_start_ns = int(time.time() * 1_000_000_000)
            if telemetry_emitter:
                telemetry_emitter.emit_phase_started(
                    "environment preparation", "environment_setup"
                )

            setup_status = summary_console.status("Setting up...")
            envs_built = 0
            setup_status.start()

            assert process.stdout is not None
            with open(log_file, "w") as f:
                for line in process.stdout:
                    f.write(line)
                    f.flush()

                    if progress:
                        progress.check_keyboard()

                    line_stripped = line.strip()

                    if setup_status is not None:
                        if "Environment for " in line and " created " in line:
                            envs_built += 1
                        step = _setup_step(line_stripped)
                        if step:
                            done = f" [{envs_built} built]" if envs_built else ""
                            setup_status.update(f"Setting up... {step}{done}")

                    if telemetry_emitter:
                        if not first_rule_seen:
                            setup_buffer.append(line_stripped)
                        else:
                            rule_output_buffer.append(line_stripped)
                        if capturing_error:
                            error_lines.append(line_stripped)

                    if line_stripped.startswith("total") and total_jobs is None:
                        parts = line_stripped.split()
                        if len(parts) >= 2:
                            try:
                                total_jobs = int(parts[1])
                                if setup_status is not None:
                                    setup_status.stop()
                                setup_status = None
                                progress = InteractiveProgress(
                                    log_file=log_file, tail_lines=25
                                )
                                progress.start("Running benchmark", total=total_jobs)
                            except ValueError:
                                pass

                    match = rule_start_pattern.search(line)
                    if match:
                        if telemetry_emitter and not first_rule_seen:
                            setup_end_ns = int(time.time() * 1_000_000_000)
                            telemetry_emitter.emit_setup_span(
                                "\n".join(setup_buffer),
                                setup_start_ns,
                                setup_end_ns,
                            )
                            first_rule_seen = True

                        current_rule = normalize_rule_name(match.group(1))
                        if telemetry_emitter:
                            rule_output_buffer.clear()
                        if progress:
                            progress.update(current_rule=current_rule)
                        if telemetry_emitter:
                            telemetry_emitter.rule_started(current_rule)

                    match = localrule_pattern.search(line)
                    if match:
                        if telemetry_emitter and not first_rule_seen:
                            setup_end_ns = int(time.time() * 1_000_000_000)
                            telemetry_emitter.emit_setup_span(
                                "\n".join(setup_buffer),
                                setup_start_ns,
                                setup_end_ns,
                            )
                            first_rule_seen = True

                        current_rule = normalize_rule_name(match.group(1))
                        if telemetry_emitter:
                            rule_output_buffer.clear()
                        if progress:
                            progress.update(current_rule=current_rule)
                        if telemetry_emitter:
                            telemetry_emitter.rule_started(current_rule)

                    if (
                        "Finished job" in line
                        or "Finished jobid" in line
                        or "Nothing to be done" in line
                    ):
                        if progress:
                            progress.update(advance=1)
                        if telemetry_emitter and current_rule:
                            snakemake_output = "\n".join(rule_output_buffer)
                            rule_log = _read_rule_log(Path("."), current_rule)
                            full_output = (
                                f"{snakemake_output}\n--- Command Output ---\n{rule_log}"
                                if rule_log
                                else snakemake_output
                            )
                            telemetry_emitter.rule_completed(
                                current_rule, stdout=full_output
                            )
                            rule_output_buffer.clear()

                    match = job_error_pattern.search(line)
                    if match:
                        failed_rule = normalize_rule_name(match.group(1))
                        if progress:
                            progress.add_failed_rule(failed_rule)
                        if telemetry_emitter:
                            capturing_error = True
                            error_lines = [line_stripped]

                    if (
                        telemetry_emitter
                        and capturing_error
                        and (
                            line_stripped == ""
                            or "Shutting down" in line
                            or "Error executing rule" in line
                        )
                    ):
                        if error_lines:
                            err_match = job_error_pattern.search(error_lines[0])
                            if err_match:
                                failed_rule_name = normalize_rule_name(
                                    err_match.group(1)
                                )
                                snakemake_output = "\n".join(rule_output_buffer)
                                rule_log = _read_rule_log(Path("."), failed_rule_name)
                                stderr = (
                                    f"{snakemake_output}\n--- Command Output ---\n{rule_log}"
                                    if rule_log
                                    else (snakemake_output or "\n".join(error_lines))
                                )
                                telemetry_emitter.rule_failed(
                                    failed_rule_name,
                                    f"Error in rule {failed_rule_name}",
                                    stderr=stderr,
                                )
                        capturing_error = False
                        error_lines = []

            process.wait()
            result = process

            if setup_status:
                setup_status.stop()

            # Edge case: no rules ran — still emit a setup span.
            if telemetry_emitter and not first_rule_seen and setup_buffer:
                setup_end_ns = int(time.time() * 1_000_000_000)
                telemetry_emitter.emit_setup_span(
                    "\n".join(setup_buffer), setup_start_ns, setup_end_ns
                )

            completed_jobs = progress.completed if progress else 0
            failed_rules = progress.failed_rules if progress else []

            if progress:
                progress.finish()

            if telemetry_emitter:
                telemetry_emitter.benchmark_completed(
                    success=(result.returncode == 0),
                    message=(
                        f"Completed {completed_jobs} jobs"
                        if result.returncode == 0
                        else f"Failed with {len(failed_rules)} error(s)"
                    ),
                )

            if result.returncode == 0:
                summary_console.print(
                    f"[green]Completed {completed_jobs} jobs successfully[/green]"
                )
            else:
                if failed_rules:
                    summary_console.print(
                        f"[red]Failed with {len(failed_rules)} error(s)[/red]"
                    )
                    summary_console.print()
                    summary_console.print("[red]Failed rules:[/red]")
                    for rule in failed_rules[:5]:
                        summary_console.print(f"  [red]✗[/red] {rule}")
                    if len(failed_rules) > 5:
                        summary_console.print(f"  ... and {len(failed_rules) - 5} more")
                else:
                    summary_console.print(
                        "[red]Snakemake failed before any rules ran[/red]"
                    )
                summary_console.print()
                summary_console.print(f"[dim]See full log: {log_file}[/dim]")

        failed = failures.collect(out_dir, resolved_nodes or [])
        if failed:
            click.echo(failures.summary(failed, len(resolved_nodes or [])), err=True)
            click.echo("Retry them with: ob run ... --retry-failed", err=True)
        if result.returncode == 0 and failed:
            sys.exit(failures.EXIT_NODE_FAILURES)
        if result.returncode == 0:
            if not debug and not use_telemetry_stdout:
                assert summary_console is not None
                summary_console.print()
            logger.info("Benchmark run completed successfully.")
            sys.exit(0)
        else:
            logger.error(f"Benchmark run failed with exit code {result.returncode}")
            sys.exit(result.returncode)

    finally:
        os.chdir(original_dir)
        if benchmark and benchmark.model.api_version >= APIVersion.V0_8_0:
            try:
                build_human_view(out_dir)
            except OSError as e:  # the view is disposable; never fail the run
                logger.warning(f"Could not build {out_dir}/by-params: {e}")


def log_error_and_quit(logger, error):
    logger.error(error)
    sys.exit(1)


def _generate_explicit_snakefile(
    benchmark: BenchmarkExecution,
    benchmark_yaml_path: Path,
    out_dir: Path,
    cores: int = 4,
    quiet: bool = False,
    start_time: Optional[float] = None,
    dirty: bool = False,
    unpinned: bool = False,
    module_filter: Optional[str] = None,
    available_capabilities: Optional[set] = None,
    until_stage: Optional[str] = None,
    filter_blob: Optional[dict] = None,
    allow_drift: bool = False,
):
    """Generate explicit Snakefile from resolved modules."""
    from omnibenchmark.progress import ProgressDisplay
    import time

    progress = ProgressDisplay()
    if start_time is None:
        start_time = time.time()

    if not quiet:
        logger.info("\nGenerating explicit Snakefile...")

    # obfilter: resolve picks + drift-check against the benchmark's summary_hash.
    from omnibenchmark import filter as obfilter

    picks = None
    if filter_blob is not None:
        picks = filter_blob.get("picks") or {}
        parent_hash = (filter_blob.get("parent") or {}).get("sha256")
        current_hash = benchmark.model.summary_hash()
        orphans = obfilter.find_orphans(picks, benchmark.model)
        if orphans:
            summary = "; ".join(orphans)
            if allow_drift:
                logger.warning(
                    f"--filter: {len(orphans)} pick(s) no longer resolve (parent drifted), "
                    f"running the surviving subset: {summary}"
                )
            else:
                logger.error(
                    f"--filter: {len(orphans)} pick(s) do not resolve against this benchmark "
                    f"(benchmark is now {current_hash[:8]}): {summary}. "
                    "Fix or re-export the filter, or pass --allow-drift to run the surviving subset."
                )
                sys.exit(1)
        elif parent_hash and parent_hash != current_hash:
            logger.info(
                f"--filter: benchmark drifted from blob parent {parent_hash[:8]} to "
                f"{current_hash[:8]}; all picks still resolve."
            )

    work_dir = out_dir / ".modules"
    benchmark_dir = benchmark_yaml_path.parent

    resolver = ModuleResolver(
        work_base_dir=work_dir,
        output_dir=out_dir,
        software_backend=benchmark.model.get_software_backend(),
        software_environments=benchmark.model.get_software_environments(),
        benchmark_dir=benchmark_dir,
    )

    # Select the stages to expand *before* module resolution, so that modules
    # in pruned stages are never checked out or environment-resolved. Expansion
    # runs in topological (dependency) order rather than declaration order:
    # select_input_nodes can only pick a parent among already-expanded stages,
    # so a stage must be expanded after every stage producing its inputs. See
    # https://github.com/omnibenchmark/omnibenchmark/issues/289.
    from omnibenchmark.core._graph import (
        build_stage_dag,
        compute_stage_order,
        stage_adjacency,
    )

    topo_order = compute_stage_order(build_stage_dag(benchmark.model))
    topo_index = {stage_id: i for i, stage_id in enumerate(topo_order)}
    topo_sorted_stages = sorted(
        benchmark.model.stages,
        key=lambda s: topo_index.get(s.id, len(topo_index)),
    )

    target_stage_id = None
    if module_filter:
        # ob run -m <module_id>: keep the target stage and its topological ancestors.
        target_stage = next(
            (
                stage
                for stage in benchmark.model.stages
                if any(m.id == module_filter for m in stage.modules)
            ),
            None,
        )
        if target_stage is None:
            logger.error(
                f"Module '{module_filter}' not found in benchmark. "
                f"Available modules: "
                + ", ".join(m.id for s in benchmark.model.stages for m in s.modules)
            )
            sys.exit(1)

        target_stage_id = target_stage.id
        target_pos = topo_index.get(target_stage_id, len(topo_index))
        stages_to_expand = [
            stage
            for stage in topo_sorted_stages
            if topo_index.get(stage.id, len(topo_index)) <= target_pos
        ]
        logger.info(
            f"Module mode: expanding {len(stages_to_expand)} stage(s) "
            f"(up to and including '{target_stage_id}'), "
            "first expansion only."
        )
    elif until_stage is not None:
        # --until <stage>: keep the named stage and its transitive ancestors.
        parents = {}
        for up_id, down_id, _ in stage_adjacency(benchmark.model):
            parents.setdefault(down_id, set()).add(up_id)
        kept_ids = {
            s.id
            for s in apply_until_filter(benchmark.model.stages, until_stage, parents)
        }
        stages_to_expand = [s for s in topo_sorted_stages if s.id in kept_ids]
        logger.info(
            f"--until {until_stage}: expanding {len(stages_to_expand)} stage(s) "
            f"('{until_stage}' and its upstream lineage)."
        )
    else:
        stages_to_expand = topo_sorted_stages

    # Capability gate: drop modules whose required host capabilities are not all
    # provided, before any checkout/env resolution. -m/--module bypasses it.
    unique_modules = {}
    pruned_modules = []
    for stage in stages_to_expand:
        if picks is not None:
            # --filter is its own selection; the capability gate does not apply.
            kept = [
                m for m in stage.modules if obfilter.keeps_module(picks, stage.id, m.id)
            ]
            pruned = []
        else:
            kept, pruned = select_capable_modules(
                stage.modules, module_filter, available_capabilities
            )
        pruned_modules.extend(pruned)
        for module in pruned:
            logger.warning(
                f"Pruning module '{module.id}': requires capabilities "
                f"{module.requires_capabilities}, host provides "
                f"{sorted(available_capabilities or [])}."
            )
        for module in kept:
            cache_key = (stage.id, module.id)
            if cache_key not in unique_modules:
                unique_modules[cache_key] = (module, module.software_environment or "")

    if pruned_modules:
        logger.warning(capability_prune_summary(pruned_modules, available_capabilities))

    if not quiet:
        logger.info(f"\nResolving {len(unique_modules)} modules...")

    from concurrent.futures import ThreadPoolExecutor, as_completed
    import threading

    resolved_modules_cache = {}
    resolution_lock = threading.Lock()
    captured_warnings = []

    def resolve_module_task(cache_key, module, software_env_id):
        import warnings

        stage_id, module_id = cache_key
        display_id = f"{stage_id}/{module_id}"

        if quiet:
            root_logger = logging.getLogger()
            old_handlers = root_logger.handlers[:]
            old_level = root_logger.level
            root_logger.handlers = []
            root_logger.setLevel(logging.CRITICAL + 1)

            omnibenchmark_logger = logging.getLogger("omnibenchmark")
            old_omni_level = omnibenchmark_logger.level
            old_omni_propagate = omnibenchmark_logger.propagate
            old_omni_handlers = omnibenchmark_logger.handlers[:]
            omnibenchmark_logger.handlers = []
            omnibenchmark_logger.setLevel(logging.CRITICAL + 1)
            omnibenchmark_logger.propagate = False

        module_warnings = []
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            if quiet:
                warnings.filterwarnings("ignore")

            try:
                resolved = resolver.resolve(
                    module=module,
                    module_id=display_id,
                    software_environment_id=software_env_id,
                    dirty=dirty,
                    unpinned=unpinned,
                )
                for warning in w:
                    module_warnings.append((display_id, str(warning.message)))

                return (cache_key, resolved, None, module_warnings)
            except Exception as e:
                return (cache_key, None, str(e), module_warnings)
            finally:
                if quiet:
                    root_logger.handlers = old_handlers
                    root_logger.setLevel(old_level)
                    omnibenchmark_logger.handlers = old_omni_handlers
                    omnibenchmark_logger.setLevel(old_omni_level)
                    omnibenchmark_logger.propagate = old_omni_propagate

    if quiet:
        progress.start_task("Resolving modules", total=len(unique_modules))

    resolution_errors = []

    with ThreadPoolExecutor(max_workers=cores) as executor:
        futures = {
            executor.submit(resolve_module_task, cache_key, mod, env_id): cache_key
            for cache_key, (mod, env_id) in unique_modules.items()
        }

        for future in as_completed(futures):
            cache_key, resolved, error, module_warnings = future.result()
            stage_id, module_id = cache_key

            with resolution_lock:
                captured_warnings.extend(module_warnings)

            if error:
                resolution_errors.append((f"{stage_id}/{module_id}", error))
                if not quiet:
                    logger.error(f"Failed to resolve {stage_id}/{module_id}: {error}")
            else:
                with resolution_lock:
                    resolved_modules_cache[cache_key] = resolved

            if quiet:
                progress.update(advance=1)

    if quiet:
        progress.finish()

        if len(resolved_modules_cache) < len(unique_modules):
            progress.error(
                f"Failed to resolve {len(unique_modules) - len(resolved_modules_cache)} modules"
            )
        else:
            progress.success(f"Resolved {len(resolved_modules_cache)} modules")

        if captured_warnings:
            progress.console.print()
            progress.console.print(
                f"[yellow]⚠ {len(captured_warnings)} warning(s) during resolution:[/yellow]"
            )
            for module_id, warning_msg in captured_warnings:
                progress.console.print(
                    f"  [yellow]•[/yellow] [dim]{module_id}:[/dim] {warning_msg}"
                )
    else:
        logger.info(
            f"Successfully resolved {len(resolved_modules_cache)}/{len(unique_modules)} modules"
        )

    if resolution_errors:
        if quiet:
            progress.console.print()
            progress.console.print("[bold red]Resolution failed:[/bold red]")
            for mod_id, error in resolution_errors:
                progress.console.print(f"  [red]✗[/red] [bold]{mod_id}:[/bold] {error}")
            progress.console.print()
        else:
            logger.error("Resolution failed:")
            for mod_id, error in resolution_errors:
                logger.error(f"  {mod_id}: {error}")
        sys.exit(1)

    if not quiet:
        logger.info("\nBuilding execution graph...")

    # stages_to_expand / target_stage_id / topo ordering are computed above, before
    # module resolution, so pruned stages are never checked out.
    resolved_nodes = []
    nodes_by_id = {}
    output_to_nodes = {}
    dag_errors: list[tuple[str, str, str]] = []
    # Count pruned combinations by reason, so a silently absent result cell is
    # observable (see docs/design/008-filtering.md, "No silent absence").
    prune_counts = {"requires": 0, "exclude": 0}

    # Lineage-wide exclusion rules, shared with execution-path pruning so the
    # two code paths agree (see core._paths.is_lineage_excluded).
    path_exclusions = collect_path_exclusions(benchmark.model)

    for stage in stages_to_expand:
        if stage.gather:
            # Gather stages fan in instead of chaining (design 010). Plan-time
            # errors (zero-producer `from`, unbound template label) feed the
            # same dag_errors report as scatter failures, not a raw traceback.
            try:
                current_stage_nodes = expand_gather_stage(
                    stage=stage,
                    benchmark=benchmark,
                    resolved_modules_cache=resolved_modules_cache,
                    output_to_nodes=output_to_nodes,
                    nodes_by_id=nodes_by_id,
                    path_exclusions=path_exclusions,
                    module_filter=module_filter,
                    target_stage=target_stage if module_filter else None,
                    available_capabilities=available_capabilities,
                    picks=picks,
                )
            except ValueError as e:
                logger.error(f"      Failed to expand gather stage {stage.id}: {e}")
                dag_errors.append((stage.id, "<gather>", str(e)))
                current_stage_nodes = []
            for node in current_stage_nodes:
                resolved_nodes.append(node)
                nodes_by_id[node.id] = node
        else:
            # Registers its nodes in resolved_nodes/nodes_by_id/output_to_nodes.
            expand_scatter_stage(
                stage=stage,
                benchmark=benchmark,
                resolved_modules_cache=resolved_modules_cache,
                resolved_nodes=resolved_nodes,
                nodes_by_id=nodes_by_id,
                output_to_nodes=output_to_nodes,
                stages_to_expand=stages_to_expand,
                path_exclusions=path_exclusions,
                module_filter=module_filter,
                target_stage=target_stage if module_filter else None,
                dag_errors=dag_errors,
                prune_counts=prune_counts,
                quiet=quiet,
                available_capabilities=available_capabilities,
                picks=picks,
            )

    total_pruned = sum(prune_counts.values())
    if total_pruned:
        logger.info(
            f"Pruned {total_pruned} combination(s): "
            f"{prune_counts['requires']} by requires, "
            f"{prune_counts['exclude']} by exclude."
        )

    if not quiet:
        logger.info(f"Created {len(resolved_nodes)} nodes")

    if dag_errors:
        if quiet:
            progress.console.print()
            progress.console.print("[bold red]DAG construction failed:[/bold red]")
            for stage_id, module_id, msg in dag_errors:
                progress.console.print(
                    f"  [red]✗[/red] [bold]{stage_id}/{module_id}:[/bold] {msg}"
                )
            progress.console.print()
        else:
            logger.error("DAG construction failed:")
            for stage_id, module_id, msg in dag_errors:
                logger.error(f"  {stage_id}/{module_id}: {msg}")
        sys.exit(1)

    # Resolve metric collectors (skip in -m module mode)
    if not module_filter:
        collectors_to_resolve = benchmark.model.get_metric_collectors()
        # Drop collectors that reference a stage which produced no nodes —
        # whether truncated by --until or emptied by requires/exclude filters.
        # Filtering on stages that actually yielded nodes covers both, where
        # `stages_to_expand` alone would keep a collector on an organically
        # emptied stage and hand the resolver zero matches (a confusing error).
        stages_with_nodes = {n.stage_id for n in resolved_nodes}
        collectors_to_resolve, dropped = filter_collectors_by_stages(
            collectors_to_resolve, stages_with_nodes, benchmark.model
        )
        # A stage emptied on purpose (--until, --filter) is not worth a warning;
        # one emptied by requires/exclude usually is.
        deliberate = until_stage is not None or picks is not None
        for cid in dropped:
            msg = collector_skip_message(cid, until_stage, picks is not None)
            logger.info(msg) if deliberate else logger.warning(msg)
        try:
            collector_nodes = resolve_metric_collectors(
                metric_collectors=collectors_to_resolve,
                resolved_nodes=resolved_nodes,
                benchmark=benchmark.model,
                resolver=resolver,
                quiet=quiet,
                dirty=dirty,
                unpinned=unpinned,
            )
        except RuntimeError as e:
            if quiet:
                progress.console.print()
                progress.console.print(
                    f"[bold red]Collector resolution failed:[/bold red] {e}"
                )
                progress.console.print()
            else:
                logger.error(f"Collector resolution failed: {e}")
            sys.exit(1)

        resolved_nodes.extend(collector_nodes)

    if benchmark.model.api_version < APIVersion.V0_8_0:
        logger.warning(
            f"api_version {benchmark.model.api_version.value} writes the nested "
            "output layout, which is deprecated and removed at api 0.10.0. "
            "Raise api_version to 0.8.0 for the flat layout (007 §3.1); "
            "every output path changes, so the next run recomputes everything."
        )

    # Generate Snakefile
    snakefile_path = out_dir / "Snakefile"

    generator = SnakemakeGenerator(
        benchmark_name=benchmark.model.get_name(),
        benchmark_version=benchmark.model.get_version(),
        benchmark_author=benchmark.model.get_author(),
        api_version=benchmark.model.api_version,
    )

    generator.generate_snakefile(
        nodes=resolved_nodes,
        output_path=snakefile_path,
    )

    if quiet:
        elapsed = time.time() - start_time
        progress.success(
            f"Generated {snakefile_path} for {len(resolved_nodes)} nodes in {elapsed:.1f}s"
        )
    else:
        logger.info(f"\nSnakefile generation complete: {snakefile_path}")
        logger.info(f"  Benchmark: {benchmark.model.get_name()}")
        logger.info(f"  Modules: {len(resolved_modules_cache)}")
        logger.info(f"  Nodes: {len(resolved_nodes)}")

    return resolved_nodes
