"""On which host a node was computed (design 018).

A *witness* is raw text a few shell commands print on the machine that runs a
rule: no Python is needed there. ob parses it afterwards into a *fingerprint*,
a JSON struct stored once per distinct host in `out/.metadata/hosts/<id>.json`;
each node directory holds the id in `.host`. The launch host is read through
the same shell and the same parser.

A *host CPU class* is the part of a fingerprint that is compared between hosts.
Its field list is provisional: fingerprints keep every field as read, so the
class of an old run can be recomputed when the list changes.

Stdlib only.
"""

import hashlib
import json
import os
import re
import subprocess
from pathlib import Path
from typing import Iterable, List, Optional

SCHEMA_VERSION = 1
HOSTS_DIR = "hosts"
HOST_FILE = ".host"
WITNESS_FILE = ".host.raw"

_CACHE = "/sys/devices/system/cpu/cpu0/cache/index*"
_FREQ = "/sys/devices/system/cpu"

# Filesystems served over a network (matched as a prefix, so nfs4 and fuse.sshfs variants too).
_NETWORK_FS = (
    "nfs lustre gpfs beegfs cifs smb ceph glusterfs fuse.glusterfs fuse.sshfs "
    "fuse.ceph 9p afs panfs pvfs2 orangefs wekafs"
).split()

# One line of POSIX shell without braces (Snakemake formats rule shell blocks).
# Every command may fail: a section is then empty.
WITNESS_COMMANDS = (
    "echo '## uname'; uname -s; uname -n; uname -r; uname -m; "
    "echo '## cpuinfo'; sed '/^$/q' /proc/cpuinfo; "
    f"echo '## cache'; grep . {_CACHE}/level {_CACHE}/type {_CACHE}/size; "
    "echo '## os-release'; cat /etc/os-release; "
    "echo '## libc'; getconf GNU_LIBC_VERSION; "
    "echo '## gpu'; cat /proc/driver/nvidia/gpus/*/information; "
    "echo '## meminfo'; grep MemTotal /proc/meminfo; "
    # The memory limit of the job: cgroup v2 keeps it on any ancestor, so walk up.
    "echo '## cgroup'; p=/sys/fs/cgroup$(sed -n 's/^0:://p' /proc/self/cgroup); "
    'while test "$p" != /; do cat "$p/memory.max"; '
    'test "$p" = /sys/fs/cgroup && break; p=$(dirname "$p"); done; '
    "grep hierarchical_memory_limit /sys/fs/cgroup/memory"
    "$(sed -n 's/^[0-9]*:memory://p' /proc/self/cgroup)/memory.stat; "  # cgroup v1
    "echo '## slurm'; env | grep -E "
    "'^SLURM_(JOB_ID|JOB_PARTITION|MEM_PER_NODE|MEM_PER_CPU|CPUS_ON_NODE)='; "
    f"echo '## cpufreq'; grep . {_FREQ}/cpu0/cpufreq/cpuinfo_max_freq "
    f"{_FREQ}/cpu0/cpufreq/scaling_governor {_FREQ}/cpu0/cpufreq/scaling_driver "
    f"{_FREQ}/cpufreq/boost {_FREQ}/intel_pstate/no_turbo; "
    # DIMM type and speed, from the firmware tables systemd copies into the
    # udev database (readable without root), and from EDAC on ECC machines.
    "echo '## dmi'; grep -E "
    "'^E:MEMORY_DEVICE_[0-9]+_(TYPE|SIZE|SPEED_MTS|CONFIGURED_SPEED_MTS)=' "
    "'/run/udev/data/+dmi:id'; "
    "echo '## edac'; cat /sys/devices/system/edac/mc/mc*/dimm*/dimm_mem_type; "
    # The device under the out dir: its mount, then the chain of block devices.
    "echo '## outdir'; (cd \"$OUTPUT_DIR\" && pwd -P); "
    "echo '## mountinfo'; cat /proc/self/mountinfo; "
    "echo '## blockdev'; ls -l /sys/dev/block/; "
    "echo '## rotational'; grep . /sys/block/*/queue/rotational; "
    "echo '## slaves'; ls -d /sys/block/*/slaves/*; "
    "echo '## sysctl'; test \"$(uname -s)\" = Darwin && sysctl machdep.cpu.brand_string "
    "hw.optional hw.memsize hw.l1dcachesize hw.l1icachesize hw.l2cachesize hw.l3cachesize"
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

# What a host CPU class compares. The GPU is recorded and not compared: other
# hardware classes can be derived from the fingerprints later. Left out on purpose: CPU model, hostname, kernel,
# memory, cache sizes, and libc and OS (inside a container they describe the image).
CLASS_FIELDS = ("arch", "x86_64_level", "vector_flags")


def witness_shell_line() -> str:
    """The rule shell line that leaves a witness in $OUTPUT_DIR. It cannot fail the rule."""
    return f'( {WITNESS_COMMANDS} ) > "$OUTPUT_DIR/{WITNESS_FILE}" 2>/dev/null || true'


def _key_values(lines: Iterable[str], sep: str = ":") -> dict:
    pairs = (line.partition(sep) for line in lines if sep in line)
    out: dict = {}
    for key, _, val in pairs:
        out.setdefault(key.strip(), val.strip())
    return out


def _sections(text: str) -> dict:
    sections: dict = {}
    name = None
    for line in text.splitlines():
        if line.startswith("## "):
            name = line[3:].strip()
            sections[name] = []
        elif name:
            sections[name].append(line)
    return sections


def parse_allocation(text: str) -> dict:
    """What the job was given on its host, which is not a property of the host:
    the cgroup memory limit in bytes (None without one) and Slurm's variables."""
    sections = _sections(text)
    words = (line.split()[-1] for line in sections.get("cgroup", []) if line.strip())
    # cgroup v1 spells "no limit" as a number near 2**63.
    limits = [int(w) for w in words if w.isdigit() and int(w) < 2**60]
    return {
        "memory_limit_bytes": min(limits, default=None),
        "slurm": _key_values(sections.get("slurm", []), sep="="),
    }


def _memory_kind(sections: dict, virtual: bool) -> dict:
    """{"type", "speed_mts", "source", "confidence", "why"} of the installed DIMMs."""
    dmi = _key_values((x[2:] for x in sections.get("dmi", [])), sep="=")
    slots = {k.split("_")[2] for k in dmi}
    # An empty slot has no size, or a type of "Unknown".
    used = [s for s in slots if dmi.get(f"MEMORY_DEVICE_{s}_SIZE", "0") != "0"]
    types = {dmi.get(f"MEMORY_DEVICE_{s}_TYPE") for s in used} - {None, "Unknown"}
    speeds = [
        int(v)
        for s in used
        for v in [
            dmi.get(f"MEMORY_DEVICE_{s}_CONFIGURED_SPEED_MTS")
            or dmi.get(f"MEMORY_DEVICE_{s}_SPEED_MTS", "")
        ]
        if v.isdigit()
    ]
    if types:
        out = {
            "type": "+".join(sorted(str(x) for x in types)),
            "speed_mts": min(speeds, default=None),  # the slowest DIMM sets the pace
            "source": "dmi",
            "confidence": "high",
            "why": f"firmware tables, {len(used)} DIMM(s)",
        }
    else:
        # EDAC says e.g. "Registered-DDR4": the type, never the speed.
        edac = {x.strip().split("-")[-1] for x in sections.get("edac", []) if x.strip()}
        if not edac:
            return {
                "type": None,
                "speed_mts": None,
                "source": None,
                "confidence": None,
                "why": "no DMI data in the udev database and no EDAC",
            }
        out = {
            "type": "+".join(sorted(edac)),
            "speed_mts": None,
            "source": "edac",
            "confidence": "high",
            "why": "EDAC memory controller",
        }
    if virtual:
        out["confidence"] = "low"
        out["why"] += "; virtual machine, the hypervisor chose what to report"
    return out


def parse_storage(text: str) -> dict:
    """What the out dir is stored on: {"path", "mount", "fstype", "source",
    "devices", "kind", "confidence", "why"}.

    kind: network | memory | nvme | ssd | hdd | mixed | unknown. The mount says
    whether it is a network or memory filesystem; for a block device the chain
    of device-mapper and RAID layers is followed down to the disks, whose
    `rotational` flag tells ssd from hdd.
    """
    sections = _sections(text)
    path = " ".join(sections.get("outdir", [])).strip()
    out = {
        "path": path or None,
        "mount": None,
        "fstype": None,
        "source": None,
        "devices": [],
        "kind": "unknown",
        "confidence": None,
        "why": "no mount found for the out dir",
    }
    mount = None
    for line in sections.get("mountinfo", []):
        left, _, right = line.partition(" - ")
        fields, tail = left.split(), right.split()
        if len(fields) < 5 or len(tail) < 2 or not path:
            continue
        point = fields[4].replace("\\040", " ")
        inside = path == point or path.startswith(point.rstrip("/") + "/")
        # The longest mount point wins; of two on one point, the later one.
        if inside and (mount is None or len(point) >= len(mount[0])):
            mount = (point, fields[2], tail[0], tail[1])
    if mount is None:
        return out
    point, devno, fstype, source = mount
    out.update(mount=point, fstype=fstype, source=source)

    def verdict(kind, confidence, why):
        return {**out, "kind": kind, "confidence": confidence, "why": why}

    if any(fstype.startswith(n) for n in _NETWORK_FS):
        return verdict("network", "high", f"filesystem type {fstype}")
    if fstype in ("tmpfs", "ramfs"):
        return verdict("memory", "high", f"filesystem type {fstype}")

    # name -> the sysfs path of every block device, e.g. .../nvme0n1/nvme0n1p2
    sysfs = {}
    by_number = {}
    for line in sections.get("blockdev", []):
        left, arrow, target = line.partition(" -> ")
        if arrow:
            sysfs[target.rsplit("/", 1)[-1]] = target.strip()
            by_number[left.split()[-1]] = target.rsplit("/", 1)[-1].strip()
    rotational = {
        p.split("/")[3]: v
        for p, v in _key_values(sections.get("rotational", [])).items()
    }
    slaves: dict = {}
    for line in sections.get("slaves", []):
        parts = line.strip().split("/")  # /sys/block/<dev>/slaves/<slave>
        if len(parts) == 6:
            slaves.setdefault(parts[3], []).append(parts[5])

    # btrfs and friends mount under an anonymous device number: use the source.
    start = by_number.get(devno) or (
        source.rsplit("/", 1)[-1] if source.startswith("/dev/") else None
    )
    if start not in sysfs:
        return verdict(
            "unknown",
            None,
            f"{fstype} on {source}: not a block device this host lists",
        )

    def disks(name, seen=()):
        if name in seen:
            return []
        parent = sysfs.get(name, "").split("/")[-2:-1]
        if name not in rotational and parent and parent[0] in rotational:
            name = parent[0]  # a partition: its disk
        below = slaves.get(name, [])
        if not below:
            return [name]
        return [d for s in below for d in disks(s, (*seen, name))]

    leaves = sorted(set(disks(start)))
    out["devices"] = leaves
    kinds = {
        "nvme"
        if d.startswith("nvme")
        else {"0": "ssd", "1": "hdd"}.get(rotational.get(d, ""), "")
        for d in leaves
    }
    chain = f"{fstype} on {source}, disks {' '.join(leaves)}"
    if "" in kinds:
        return verdict("unknown", None, f"{chain}: no rotational flag")
    if len(kinds) > 1:
        return verdict("mixed", "medium", f"{chain}: {' and '.join(sorted(kinds))}")
    (kind,) = kinds
    virtual = any(d.startswith(("vd", "xvd")) for d in leaves) or (
        "hypervisor" in " ".join(sections.get("cpuinfo", []))
    )
    if virtual:
        return verdict(
            kind, "low", f"{chain}: virtual machine, the flag is the hypervisor's"
        )
    if kind == "hdd":
        # RAID controllers and USB bridges report rotational=1 for SSDs too.
        return verdict(kind, "medium", f"{chain}: rotational=1")
    return verdict(kind, "high", f"{chain}: rotational=0")


def parse_witness(text: str) -> Optional[dict]:
    """The fingerprint a witness describes, or None if it does not name a system."""
    sections = _sections(text)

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

    mem_kb = (sections.get("meminfo") or ["0 0"])[0].split()[1:2]  # MemTotal: N kB
    total = int(mem_kb[0]) * 1024 if mem_kb and mem_kb[0].isdigit() else None
    if sysctl.get("hw.memsize", "").isdigit():
        total = int(sysctl["hw.memsize"])
    memory = {"total_bytes": total, **_memory_kind(sections, "hypervisor" in flags)}
    freq = {
        path.rsplit("/", 1)[-1]: value
        for path, value in _key_values(sections.get("cpufreq", [])).items()
    }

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
            # cpuinfo_max_freq (kHz), scaling_governor, scaling_driver, boost.
            "freq": freq,
            # Everything else /proc/cpuinfo says about the first core, as read.
            "info": {k: v for k, v in info.items() if k not in _VOLATILE},
        },
        "memory": memory,
        "gpu": gpus,
    }


def read_witness(out_dir: Path = Path(".")) -> str:
    """The witness of this machine, as a rule writing into *out_dir* would leave it."""
    try:
        return subprocess.run(
            ["sh", "-c", WITNESS_COMMANDS],
            capture_output=True,
            text=True,
            timeout=10,
            env={**os.environ, "OUTPUT_DIR": str(out_dir)},
        ).stdout
    except (OSError, subprocess.TimeoutExpired):
        return ""


def host_fingerprint() -> Optional[dict]:
    """The fingerprint of this machine, or None where the shell cannot tell."""
    return parse_witness(read_witness())


def _digest(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()[:16]


def fingerprint_id(fingerprint: dict) -> str:
    return _digest(fingerprint)


def host_cpu_class(fingerprint: dict) -> dict:
    """{"id", "fields"}: the compared part of a fingerprint and its hash."""
    cpu = fingerprint.get("cpu") or {}
    fields = {
        "arch": fingerprint.get("arch"),
        "x86_64_level": cpu.get("x86_64_level"),
        "vector_flags": [f for f in cpu.get("flags", []) if _VECTOR_FLAG.match(f)],
    }
    assert tuple(fields) == CLASS_FIELDS
    return {"id": _digest(fields), "fields": fields}


def class_difference(mine: dict, other: dict) -> List[str]:
    """One phrase per field of two fingerprints' CPU classes that differs."""
    a, b = host_cpu_class(mine)["fields"], host_cpu_class(other)["fields"]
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
    """Turn each node's witness into a stored fingerprint and a `.host` record:
    {"host": the fingerprint's id, "allocation": what the job was given there,
    "storage": what the node directory is stored on}."""
    for d in dirs:
        raw = d / WITNESS_FILE
        if not raw.is_file():
            continue
        text = raw.read_text(errors="replace")
        fingerprint = parse_witness(text)
        if fingerprint is not None:
            record = {
                "host": store_fingerprint(out_dir, fingerprint),
                "allocation": parse_allocation(text),
                "storage": parse_storage(text),
            }
            (d / HOST_FILE).write_text(json.dumps(record) + "\n")
        raw.unlink()


def read_host_record(node_dir: Path) -> Optional[dict]:
    try:
        return json.loads((Path(node_dir) / HOST_FILE).read_text())
    except (OSError, ValueError):
        return None


def host_change(out_dir: Path, dirs: Iterable[Path], mine: dict) -> Optional[str]:
    """Why results in *dirs* were computed on a host of another CPU class than *mine*, or None."""
    ids = {r["host"] for r in map(read_host_record, dirs) if r}
    others = []
    for fid in sorted(ids):
        fingerprint = read_fingerprint(out_dir, fid)
        diff = fingerprint and class_difference(mine, fingerprint)
        if diff:
            others.append(f"{fingerprint.get('hostname')} ({'; '.join(diff)})")
    if not others:
        return None
    return (
        f"'{out_dir}' holds results computed on a host of another CPU class than this one: "
        f"{', '.join(others)}. New results will be mixed with them."
    )
