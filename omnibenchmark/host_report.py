"""On which host a node was computed (design 018).

A *witness* is raw text a few shell commands print on the machine that runs a
rule: no Python is needed there. ob parses it afterwards into a *fingerprint*,
a JSON struct stored once per distinct host in `out/.metadata/hosts/<id>.json`;
each node directory holds the id in `.host`. The launch host is read through
the same shell and the same parser.

A *host class* is the part of a fingerprint that is compared between hosts.
Its field list is provisional: fingerprints keep every field as read, so the
class of an old run can be recomputed when the list changes.

Stdlib only.
"""

import hashlib
import json
import re
import subprocess
from pathlib import Path
from typing import Iterable, List, Optional

SCHEMA_VERSION = 1
HOSTS_DIR = "hosts"
HOST_FILE = ".host"
WITNESS_FILE = ".host.raw"

_CACHE = "/sys/devices/system/cpu/cpu0/cache/index*"

# One line of POSIX shell without braces (Snakemake formats rule shell blocks).
# Every command may fail: a section is then empty.
WITNESS_COMMANDS = (
    "echo '## uname'; uname -s; uname -n; uname -r; uname -m; "
    "echo '## cpuinfo'; sed '/^$/q' /proc/cpuinfo; "
    f"echo '## cache'; grep . {_CACHE}/level {_CACHE}/type {_CACHE}/size; "
    "echo '## os-release'; cat /etc/os-release; "
    "echo '## libc'; getconf GNU_LIBC_VERSION; "
    "echo '## gpu'; cat /proc/driver/nvidia/gpus/*/information; "
    "echo '## sysctl'; test \"$(uname -s)\" = Darwin && sysctl machdep.cpu.brand_string "
    "hw.optional hw.l1dcachesize hw.l1icachesize hw.l2cachesize hw.l3cachesize"
)

# x86-64 psABI levels, as /proc/cpuinfo spells them (sse3 is "pni", lzcnt is "abm").
X86_LEVELS = {
    "v1": "lm cmov cx8 fpu fxsr mmx syscall sse sse2",
    "v2": "cx16 lahf_lm pni popcnt sse4_1 sse4_2 ssse3",
    "v3": "avx avx2 bmi1 bmi2 f16c fma abm movbe xsave",
    "v4": "avx512f avx512bw avx512cd avx512dq avx512vl",
}

# Flags that select vectorized code paths: x86, arm (/proc/cpuinfo), macOS (sysctl).
_VECTOR_FLAG = re.compile(r"^(sse|ssse|pni|avx|fma|f16c|neon|asimd|sve|sme|feat_)")

# /proc/cpuinfo keys that differ between cores or between two reads of one core.
_VOLATILE = {
    "processor",
    "cpu MHz",
    "bogomips",
    "BogoMIPS",
    "core id",
    "apicid",
    "initial apicid",
}

# What a host class compares. Left out on purpose: CPU model, hostname, kernel,
# cache sizes, and libc and OS (inside a container they describe the image).
CLASS_FIELDS = ("arch", "x86_64_level", "vector_flags", "gpu")


def witness_shell_line() -> str:
    """The rule shell line that leaves a witness in $OUTPUT_DIR. It cannot fail the rule."""
    return f'( {WITNESS_COMMANDS} ) > "$OUTPUT_DIR/{WITNESS_FILE}" 2>/dev/null || true'


def _key_values(lines: Iterable[str], sep: str = ":") -> dict:
    pairs = (line.partition(sep) for line in lines if sep in line)
    out: dict = {}
    for key, _, val in pairs:
        out.setdefault(key.strip(), val.strip())
    return out


def parse_witness(text: str) -> Optional[dict]:
    """The fingerprint a witness describes, or None if it does not name a system."""
    sections: dict = {}
    name = None
    for line in text.splitlines():
        if line.startswith("## "):
            name = line[3:].strip()
            sections[name] = []
        elif name:
            sections[name].append(line)

    uname = (sections.get("uname", []) + [""] * 4)[:4]
    system, hostname, kernel, arch = (x.strip() or None for x in uname)
    if not system:
        return None

    info = _key_values(sections.get("cpuinfo", []))
    flags = set((info.pop("flags", None) or info.pop("Features", None) or "").split())
    model = info.pop("model name", None) or info.get("CPU part")
    cache = {}
    by_index: dict = {}
    for path, value in _key_values(sections.get("cache", [])).items():
        index, _, field = path.rpartition("/")
        by_index.setdefault(index, {})[field] = value
    for entry in by_index.values():
        kind = {"Data": "d", "Instruction": "i"}.get(entry.get("type", ""), "")
        cache[f"L{entry.get('level')}{kind}"] = entry.get("size")

    sysctl = _key_values(sections.get("sysctl", []))  # macOS only
    if sysctl:
        model = model or sysctl.get("machdep.cpu.brand_string")
        flags |= {
            k.rsplit(".", 1)[-1].lower()
            for k, v in sysctl.items()
            if k.startswith("hw.optional.") and v == "1"
        }
        for key, label in (("l1d", "L1d"), ("l1i", "L1i"), ("l2", "L2"), ("l3", "L3")):
            size = sysctl.get(f"hw.{key}cachesize")
            if size and size != "0":
                cache[label] = f"{int(size) // 1024}K"

    level = None
    if arch == "x86_64":
        for lvl, need in X86_LEVELS.items():
            if not set(need.split()) <= flags:
                break
            level = f"x86-64-{lvl}"

    os_release = _key_values(sections.get("os-release", []), sep="=")
    gpus = [
        line.partition(":")[2].strip()
        for line in sections.get("gpu", [])
        if line.startswith("Model")
    ]
    return {
        "schema": SCHEMA_VERSION,
        "hostname": hostname,
        "system": system,
        "kernel": kernel,
        "arch": arch,
        "os": os_release.get("PRETTY_NAME", "").strip('"') or None,
        "libc": " ".join(sections.get("libc", [])).strip() or None,
        "cpu": {
            "model": model,
            "x86_64_level": level,
            "flags": sorted(flags),
            "cache": dict(sorted(cache.items())),
            # Everything else /proc/cpuinfo says about the first core, as read.
            "info": {k: v for k, v in info.items() if k not in _VOLATILE},
        },
        "gpu": gpus,
    }


def host_fingerprint() -> Optional[dict]:
    """The fingerprint of this machine, or None where the shell cannot tell."""
    try:
        out = subprocess.run(
            ["sh", "-c", WITNESS_COMMANDS],
            capture_output=True,
            text=True,
            timeout=10,
        ).stdout
    except (OSError, subprocess.TimeoutExpired):
        return None
    return parse_witness(out)


def _digest(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()[:16]


def fingerprint_id(fingerprint: dict) -> str:
    return _digest(fingerprint)


def host_class(fingerprint: dict) -> dict:
    """{"id", "fields"}: the compared part of a fingerprint and its hash."""
    cpu = fingerprint.get("cpu") or {}
    fields = {
        "arch": fingerprint.get("arch"),
        "x86_64_level": cpu.get("x86_64_level"),
        "vector_flags": [f for f in cpu.get("flags", []) if _VECTOR_FLAG.match(f)],
        "gpu": sorted(set(fingerprint.get("gpu") or [])),
    }
    assert tuple(fields) == CLASS_FIELDS
    return {"id": _digest(fields), "fields": fields}


def class_difference(mine: dict, other: dict) -> List[str]:
    """One phrase per field of two fingerprints' classes that differs."""
    a, b = host_class(mine)["fields"], host_class(other)["fields"]
    out = []
    for name in CLASS_FIELDS:
        if a[name] == b[name]:
            continue
        if isinstance(a[name], list):
            gone = sorted(set(b[name]) - set(a[name]))
            new = sorted(set(a[name]) - set(b[name]))
            parts = [f"-{x}" for x in gone] + [f"+{x}" for x in new]
            out.append(f"{name} {' '.join(parts)}")
        else:
            out.append(f"{name} {b[name]} -> {a[name]}")
    return out


def store_fingerprint(out_dir: Path, fingerprint: dict) -> str:
    """Write the fingerprint under its id, once. Returns the id."""
    hosts = Path(out_dir) / ".metadata" / HOSTS_DIR
    hosts.mkdir(parents=True, exist_ok=True)
    fid = fingerprint_id(fingerprint)
    path = hosts / f"{fid}.json"
    if not path.exists():
        path.write_text(json.dumps(fingerprint, indent=1, sort_keys=True) + "\n")
    return fid


def read_fingerprint(out_dir: Path, fid: str) -> Optional[dict]:
    path = Path(out_dir) / ".metadata" / HOSTS_DIR / f"{fid}.json"
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def node_dirs(out_dir: Path, relative_dirs: Iterable[str]) -> List[Path]:
    """Existing node directories. A wildcard (`{x}`, below a foreach) matches any value."""
    found = []
    for rel in sorted(set(relative_dirs) - {""}):
        if "{" in rel:
            found += sorted(Path(out_dir).glob(re.sub(r"\{\w+\}", "*", rel)))
        elif (Path(out_dir) / rel).is_dir():
            found.append(Path(out_dir) / rel)
    return found


def collect_witnesses(out_dir: Path, dirs: Iterable[Path]) -> None:
    """Turn each node's witness into a stored fingerprint and a `.host` id."""
    for d in dirs:
        raw = d / WITNESS_FILE
        if not raw.is_file():
            continue
        fingerprint = parse_witness(raw.read_text(errors="replace"))
        if fingerprint is not None:
            (d / HOST_FILE).write_text(store_fingerprint(out_dir, fingerprint) + "\n")
        raw.unlink()


def host_change(out_dir: Path, dirs: Iterable[Path], mine: dict) -> Optional[str]:
    """Why results in *dirs* were computed on a host of another class than *mine*, or None."""
    ids = set()
    for d in dirs:
        try:
            ids.add((d / HOST_FILE).read_text().strip())
        except OSError:
            pass
    my_class = host_class(mine)["id"]
    others = []
    for fid in sorted(ids):
        fingerprint = read_fingerprint(out_dir, fid)
        if fingerprint and host_class(fingerprint)["id"] != my_class:
            diff = "; ".join(class_difference(mine, fingerprint))
            others.append(f"{fingerprint.get('hostname')} ({diff})")
    if not others:
        return None
    return (
        f"'{out_dir}' holds results computed on a host of another class than this one: "
        f"{', '.join(others)}. New results will be mixed with them."
    )
