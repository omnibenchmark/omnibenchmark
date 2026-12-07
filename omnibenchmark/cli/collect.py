"""CLI commands for collecting metrics from a benchmark output folder.

The ``collect`` group gathers post-hoc artefacts that are scattered across the
output tree into a single combined table. Right now it knows how to gather the
Snakemake ``performance.txt`` benchmark files emitted for every executed node;
the resulting ``performances.tsv`` is what ``ob dashboard`` consumes.

Collection is a pure filesystem walk -- it does not invoke Snakemake and can be
run against any existing output directory.
"""

import csv
import json
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

import click

from omnibenchmark.core import failures
from omnibenchmark.core._lineage import parse_node_segment
from omnibenchmark.model.params import Params
from omnibenchmark.constants import INTERNAL_OUT_DIRS
from omnibenchmark.logging import logger
from .debug import add_debug_option

# Internal state dirs, plus `.metadata` and the archived `old` runs: never a
# source of performance files, expensive (and noisy) to walk.
_SKIP_DIRS = INTERNAL_OUT_DIRS | {".metadata", "old"}

# A node's benchmark file is `performance.txt` (>= v0.5.0) or, in older layouts,
# `{dataset}_performance.txt`. Match both so the collector works across versions.
_PERF_SUFFIX = "_performance.txt"
_PERF_NAME = "performance.txt"

# Column emitted by Snakemake that is redundant with `s` and not numeric.
_DROP_COLS = {"h:m:s"}


def _is_performance_file(name: str) -> bool:
    return name == _PERF_NAME or name.endswith(_PERF_SUFFIX)


def _find_performance_files(out_dir: Path) -> List[Path]:
    """Walk ``out_dir`` and return every performance file, skipping noise dirs."""
    found: List[Path] = []
    for root, dirs, files in os.walk(out_dir):
        # Prune skip dirs in place so os.walk does not descend into them.
        dirs[:] = [d for d in dirs if d not in _SKIP_DIRS]
        for name in files:
            if _is_performance_file(name):
                found.append(Path(root) / name)
    return sorted(found)


def _read_performance_row(file_path: Path) -> Optional[Dict[str, Any]]:
    """Read the single data row of a Snakemake benchmark TSV, coercing numbers."""
    with open(file_path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for raw in reader:
            row: Dict[str, Any] = {}
            for key, value in raw.items():
                if key in _DROP_COLS:
                    continue
                if value is None or value in ("", "NA", "none", "null", "nan"):
                    row[key] = 0
                else:
                    try:
                        row[key] = float(value)
                    except (ValueError, TypeError):
                        row[key] = value
            return row  # benchmark files hold exactly one data row
    return None


def _split_gather_group(rel_parts: List[str]) -> tuple:
    """Pull the group key out of a grouped gather's path, if there is one.

    A grouped gather roots at ``stage/<group>/module/<param-dir>`` (design 010
    §3.3), four segments where every other node contributes three. So a single
    leftover component makes the path self-describing: it is the group key, in
    second position, and removing it restores the 3-aligned chain.
    """
    parts = list(rel_parts)
    if len(parts) > 1 and len(parts) % 3 == 1:
        return parts.pop(1), parts
    return None, parts


def _triples(rel_parts: List[str]) -> List[tuple]:
    """Group path components into (stage, module, param_dir) triples.

    The output layout is a chain of ``stage/module/<param-dir>`` directories,
    where ``<param-dir>`` is ``.default`` (or ``default`` in old layouts) for
    parameter-free nodes and ``.<hash>`` otherwise. Any gather group key must
    already be removed (see ``_split_gather_group``).
    """
    return list(zip(*(iter(rel_parts),) * 3))


def _is_default_param_dir(param_dir: str) -> bool:
    return param_dir.lstrip(".") == "default"


def _segments(rel_parts: List[str]) -> tuple:
    """``(group, [(stage, module, param_dir, node_dir), ...])`` for a node path.

    Flat layout (api ≥ 0.8.0, 007 §3.1): one ``stage.module[.group].param``
    part per node, parsed by the 007 §3.1.1 grammar; other parts are template
    subdirectories. Nested layout: ``stage/module/param_dir`` triples.
    """
    if rel_parts and parse_node_segment(rel_parts[0]):
        group, segments = None, []
        for i, part in enumerate(rel_parts):
            parsed = parse_node_segment(part)
            if parsed is None:
                continue
            stage, module, seg_group, param, join = parsed
            if seg_group is not None:  # a grouped gather roots the chain
                group = seg_group
            param_dir = f"{param}-{join}" if join else param
            segments.append((stage, module, param_dir, "/".join(rel_parts[: i + 1])))
        return group, segments

    group, chain = _split_gather_group(list(rel_parts))
    segments, cursor = [], []
    for index, (stage, module, param_dir) in enumerate(_triples(chain)):
        cursor.append(stage)
        if index == 0 and group is not None:
            cursor.append(group)
        cursor += [module, param_dir]
        segments.append((stage, module, param_dir, "/".join(cursor)))
    return group, segments


def _gather_record(directory: Path) -> Optional[Dict[str, Any]]:
    """The gather manifest in *directory*, or None if it is not a gather's."""
    try:
        record = json.loads((directory / "lineage.json").read_text())
    except (OSError, ValueError):
        return None
    return record if record.get("kind") == "gather" else None


def _fold_gather_keys(out_dir: Path, segments: List[tuple]) -> List[tuple]:
    """Read the key directories of a `path` gather as the gather they are.

    A gather grouped by several stages, with a `path`, nests one
    `stage.module[.param]` directory per stage below its anchor (010 §3.2.2).
    They parse as nodes of those stages; its lineage.json `key` says how many
    of the segments ending at it are its own.
    """
    folded: List[tuple] = []
    for segment in segments:
        node_dir = segment[3]
        record = _gather_record(out_dir / node_dir) or {}
        key = record.get("key") or []
        # Without a `path` the gather's own `stage.module-hash` directory
        # parses as itself; only a key directory reads as another stage.
        if not key or segment[0] == record["stage"]:
            folded.append(segment)
            continue
        del folded[len(folded) - (len(key) - 1) :]
        try:
            params = json.loads((out_dir / node_dir / "parameters.json").read_text())
        except (OSError, ValueError):
            params = None
        param_dir = f".{Params(params).hash_short()}" if params else ".default"
        folded.append((record["stage"], record["module"], param_dir, node_dir))
    return folded


def _collect_params(out_dir: Path, segments: List[tuple]) -> Dict[str, Any]:
    """Read every ``parameters.json`` along the lineage into ``{stage: params}``."""
    params: Dict[str, Any] = {}
    for stage, _module, param_dir, node_dir in segments:
        if _is_default_param_dir(param_dir):
            continue
        param_file = out_dir / node_dir / "parameters.json"
        if param_file.exists():
            try:
                params[stage] = json.loads(param_file.read_text())
            except (json.JSONDecodeError, OSError):
                logger.warning(f"Could not parse parameters at {param_file}")
    return params


def _build_record(out_dir: Path, perf_file: Path) -> Optional[Dict[str, Any]]:
    """Turn one performance file into an enriched row, or None if unreadable."""
    row = _read_performance_row(perf_file)
    if row is None:
        logger.warning(f"No performance data in {perf_file}; skipping.")
        return None

    rel_parts = perf_file.relative_to(out_dir).parts[:-1]  # drop filename
    group, segments = _segments(list(rel_parts))
    segments = _fold_gather_keys(out_dir, segments)
    node_dir = "/".join(rel_parts)
    lineage = perf_file.parent / "lineage.json"
    if lineage.exists() and (not segments or segments[-1][3] != node_dir):
        # A gather placed by `path:` (007 §3.2): its directory names no node,
        # its manifest does. A grouped one sits inside its group node.
        try:
            node = json.loads(lineage.read_text())
            stage, module = node["stage"], node["module"]
        except (json.JSONDecodeError, OSError, KeyError, TypeError):
            logger.warning(f"No stage/module in {lineage}; skipping.")
            return None
        if not segments:
            group = ""  # a global gather has no dataset
        segments.append((stage, module, ".default", node_dir))
    if not segments:
        logger.warning(f"Unexpected path layout for {perf_file}; skipping.")
        return None

    leaf_stage, leaf_module, leaf_param_dir, _ = segments[-1]
    params = _collect_params(out_dir, segments)

    # Metadata columns; names match what `ob dashboard` excludes from metrics.
    row["stage"] = leaf_stage
    row["module"] = leaf_module
    # Below a gather the chain is cut, so the group key is the only thing left
    # identifying the data the row came from.
    row["dataset"] = group if group is not None else segments[0][1]
    row["param_hash"] = (
        "" if _is_default_param_dir(leaf_param_dir) else leaf_param_dir.lstrip(".")
    )
    # A gather grouped by a list of stages: its key tells apart the jobs of one
    # group node, and the rows below them (010 §3.2.2).
    steps = []
    for stage, module, _, node_dir in segments:
        key = (_gather_record(out_dir / node_dir) or {}).get("key") or []
        for entry in key:
            if entry.get("parameters"):
                params.setdefault(entry["stage"], entry["parameters"])
        shown = ",".join(
            f"{e['stage']}={e['module']}"
            + (f".{e['params']}" if e.get("params") else "")
            for e in key
        )
        steps.append(f"{stage}/{module}" + (f"[{shown}]" if key else ""))
    row["params"] = json.dumps(params) if params else ""
    row["lineage"] = "/".join(steps)
    row["path"] = str(perf_file.relative_to(out_dir))
    # The kind when the node failed (design 014), so the two hours of a
    # timed-out job are not read as a method's run time.
    failure = failures.load(node_dir, out_dir)
    row["failure"] = failure.kind.value if failure else ""
    return row


def _write_tsv(output_file: Path, rows: List[Dict[str, Any]]) -> None:
    # Stable column order: metrics first (from the first row), metadata appended
    # in a fixed order so the file is diff-friendly across runs.
    meta_cols = [
        "stage",
        "module",
        "dataset",
        "param_hash",
        "params",
        "lineage",
        "path",
        "failure",
    ]
    metric_cols = [c for c in rows[0].keys() if c not in meta_cols]
    fieldnames = metric_cols + meta_cols
    with open(output_file, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


@click.group(name="collect")
def collect():
    """Gather scattered benchmark artefacts into combined tables."""


@add_debug_option
@collect.command(name="performance")
@click.option(
    "--out-dir",
    "-o",
    type=click.Path(),
    default="out",
    help="Output directory containing benchmark results (default: out).",
)
@click.pass_context
def performance(ctx, out_dir):
    """Gather all performance.txt files into a combined performances.tsv.

    Walks the output directory, parses every Snakemake benchmark file, and
    enriches each row with its stage, module, parameters and lineage. The
    resulting out/performances.tsv is consumed by `ob dashboard`.
    """
    out_path = Path(out_dir)
    if not out_path.exists():
        logger.error(f"Output directory does not exist: {out_dir}")
        sys.exit(1)

    perf_files = _find_performance_files(out_path)
    if not perf_files:
        logger.error(f"No performance files found under {out_dir}.")
        sys.exit(1)

    rows: List[Dict[str, Any]] = []
    for perf_file in perf_files:
        record = _build_record(out_path, perf_file)
        if record is not None:
            rows.append(record)

    if not rows:
        logger.error("No readable performance data collected.")
        sys.exit(1)

    output_file = out_path / "performances.tsv"
    _write_tsv(output_file, rows)
    logger.info(f"Collected {len(rows)} performance records to {output_file}.")
    sys.exit(0)
