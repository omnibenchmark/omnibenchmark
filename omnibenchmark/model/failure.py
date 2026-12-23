"""A node that did not produce its outputs (design 014).

The node wrapper (`backend/ob_node.sh`) writes `failure.json` into the node
directory; `core/failures.py` reads it into a `Failure`.
"""

from dataclasses import asdict, dataclass, field, fields
from enum import Enum
from typing import Optional, Tuple

FAILURE_FILE = "failure.json"


class FailureKind(str, Enum):
    FAILED_TO_START = "failed_to_start"  # entrypoint, interpreter or package missing
    CRASHED = "crashed"  # ran and exited non-zero, or was killed
    OOM_KILLED = "oom_killed"  # over its memory limit; known only under podman
    TIMED_OUT = "timed_out"  # killed by ob at the timeout
    MISSING_OUTPUT = "missing_output"  # exit 0, a declared output not written
    UPSTREAM = "upstream"  # not run: an input comes from a failed node


@dataclass(frozen=True)
class Failure:
    kind: FailureKind
    reason: str
    exit_code: Optional[int] = None  # None when the module was not run
    elapsed_s: Optional[int] = None
    timeout_s: Optional[int] = None
    upstream: Tuple[str, ...] = ()
    log: Optional[str] = None
    node_dir: str = field(default="", compare=False)  # from the loader

    @property
    def signal(self) -> Optional[int]:
        """The signal that killed the module (exit codes above 128)."""
        return self.exit_code - 128 if self.exit_code and self.exit_code > 128 else None

    @classmethod
    def from_dict(cls, record: dict, node_dir: str = "") -> "Failure":
        """Fields this version does not know are dropped, so a record written
        by a newer ob still loads."""
        known = {f.name for f in fields(cls)} - {"node_dir"}
        record = {k: v for k, v in record.items() if k in known}
        record["kind"] = FailureKind(record["kind"])
        record["upstream"] = tuple(record.get("upstream") or ())
        return cls(**record, node_dir=node_dir)

    def to_dict(self) -> dict:
        record = asdict(self)
        record.pop("node_dir")
        record["kind"] = self.kind.value
        record["upstream"] = list(self.upstream)
        return record
