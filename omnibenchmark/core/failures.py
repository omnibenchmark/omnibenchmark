"""Reading and clearing the failure records of an output tree (design 014)."""

import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable, List, Optional, Union

from omnibenchmark.model.failure import FAILURE_FILE, Failure, FailureKind
from omnibenchmark.model.resolved import node_directory

# `ob run`'s exit status when Snakemake finished and nodes have a failure
# record. Not 1, which is Snakemake failing; 3 is the hooks veto (#413).
EXIT_NODE_FAILURES = 4


def load(node_dir: Union[str, Path], out_dir: Path = Path(".")) -> Optional[Failure]:
    """The node's failure, or None if it has no record."""
    path = Path(out_dir) / node_dir / FAILURE_FILE
    if not path.exists():
        return None
    return Failure.from_dict(json.loads(path.read_text()), node_dir=str(node_dir))


def parse_duration(text: str) -> int:
    """`90s`, `30m`, `2h`, `1d` to seconds. The unit is required: `runtime`
    in resources is in minutes, so a bare number would be read both ways."""
    m = re.fullmatch(r"\s*(\d+)\s*([smhd])\s*", text)
    if not m or int(m[1]) == 0:
        raise ValueError(f"invalid duration {text!r}: expected e.g. 90s, 30m, 2h, 1d")
    return int(m[1]) * {"s": 1, "m": 60, "h": 3600, "d": 86400}[m[2]]


def collect(out_dir: Path, nodes: Iterable) -> List[Failure]:
    """Every recorded failure among *nodes* (ResolvedNode), in plan order."""
    found = (load(node_directory(n), out_dir) for n in nodes)
    return [f for f in found if f is not None]


def clear(out_dir: Path, nodes: Iterable, kinds: Optional[set] = None) -> int:
    """Delete the record and outputs of failed nodes (`ob run --retry-failed`),
    so Snakemake runs them again. Returns how many were cleared."""
    cleared = 0
    for node in nodes:
        failure = load(node_directory(node), out_dir)
        if failure is None or (kinds and failure.kind.value not in kinds):
            continue
        for path in node.outputs.values():
            (Path(out_dir) / path).unlink(missing_ok=True)
        (Path(out_dir) / node_directory(node) / FAILURE_FILE).unlink()
        cleared += 1
    return cleared


def summary(failures: List[Failure], total: int) -> str:
    """One line per failure, grouped by kind."""
    by_kind = defaultdict(list)
    for f in failures:
        by_kind[f.kind].append(f)
    lines = [f"{len(failures)} of {total} nodes failed"]
    for kind in FailureKind:
        if by_kind[kind]:
            lines.append(f"  {kind.value} ({len(by_kind[kind])})")
            lines += [f"    {f.node_dir}   {f.reason}" for f in by_kind[kind]]
    return "\n".join(lines)
