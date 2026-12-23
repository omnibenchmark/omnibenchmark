"""Host fingerprints (design 018): parsing a witness, the class, the gate."""

import subprocess

import pytest

from omnibenchmark.host_report import (
    WITNESS_FILE,
    class_difference,
    collect_witnesses,
    host_change,
    host_cpu_class,
    host_fingerprint,
    node_dirs,
    parse_allocation,
    parse_storage,
    parse_witness,
    read_fingerprint,
    read_host_record,
    witness_shell_line,
)

V3 = (
    "fpu cx8 cmov mmx fxsr sse sse2 syscall lm pni ssse3 fma cx16 sse4_1 sse4_2 "
    "movbe popcnt xsave avx f16c lahf_lm abm bmi1 avx2 bmi2"
)


def witness(flags=V3, host="n01", mhz="1200.000", gpu="", limit="8589934592"):
    return f"""## uname
Linux
{host}
6.8.0-45-generic
x86_64
## cpuinfo
processor\t: 0
model name\t: Some CPU @ 2.10GHz
stepping\t: 7
cpu MHz\t\t: {mhz}
flags\t\t: {flags}

## cache
/sys/devices/system/cpu/cpu0/cache/index0/level:1
/sys/devices/system/cpu/cpu0/cache/index1/level:1
/sys/devices/system/cpu/cpu0/cache/index3/level:3
/sys/devices/system/cpu/cpu0/cache/index0/type:Data
/sys/devices/system/cpu/cpu0/cache/index1/type:Instruction
/sys/devices/system/cpu/cpu0/cache/index3/type:Unified
/sys/devices/system/cpu/cpu0/cache/index0/size:48K
/sys/devices/system/cpu/cpu0/cache/index1/size:32K
/sys/devices/system/cpu/cpu0/cache/index3/size:36608K
## os-release
PRETTY_NAME="Debian GNU/Linux 12 (bookworm)"
ID=debian
## libc
glibc 2.36
## gpu
{gpu}
## meminfo
MemTotal:       65843088 kB
## cgroup
max
{limit}
max
## slurm
SLURM_JOB_ID=4242
SLURM_MEM_PER_NODE=8192
## sysctl
"""


pytestmark = pytest.mark.short


def test_parse_keeps_fields_as_read():
    fp = parse_witness(witness())
    assert fp["hostname"] == "n01" and fp["arch"] == "x86_64"
    assert fp["os"] == "Debian GNU/Linux 12 (bookworm)" and fp["libc"] == "glibc 2.36"
    cpu = fp["cpu"]
    assert cpu["model"] == "Some CPU @ 2.10GHz"
    assert cpu["x86_64_level"] == "x86-64-v3"
    assert cpu["flags"] == sorted(V3.split())
    assert cpu["cache"] == {"L1d": "48K", "L1i": "32K", "L3": "36608K"}
    assert cpu["info"] == {"stepping": "7"}  # no MHz: it changes between reads
    assert fp["memory"]["total_bytes"] == 65843088 * 1024
    assert fp["memory"]["type"] is None and fp["memory"]["confidence"] is None


def test_allocation_is_not_part_of_the_host():
    assert parse_allocation(witness()) == {
        "memory_limit_bytes": 8589934592,
        "slurm": {"SLURM_JOB_ID": "4242", "SLURM_MEM_PER_NODE": "8192"},
    }
    assert parse_allocation(witness(limit="max"))["memory_limit_bytes"] is None
    v1 = "hierarchical_memory_limit 9223372036854771712"
    assert parse_allocation(witness(limit=v1))["memory_limit_bytes"] is None
    assert parse_witness(witness()) == parse_witness(witness(limit="max"))


def test_empty_or_partial_witness():
    assert parse_witness("") is None
    fp = parse_witness("## uname\nLinux\nn01\n6.8\naarch64\n## cpuinfo\n")
    assert fp["cpu"]["flags"] == [] and fp["cpu"]["x86_64_level"] is None


def test_class_ignores_hostname_and_model_but_not_vector_flags():
    a = parse_witness(witness())
    assert host_cpu_class(a) == host_cpu_class(
        parse_witness(witness(host="n02", mhz="3000"))
    )
    v4 = V3 + " avx512f avx512bw avx512cd avx512dq avx512vl"
    b = parse_witness(witness(flags=v4))
    assert host_cpu_class(a)["id"] != host_cpu_class(b)["id"]
    diff = class_difference(b, a)
    assert "x86_64_level x86-64-v3 -> x86-64-v4" in diff
    assert any(d.startswith("vector_flags +avx512bw") for d in diff)
    # A GPU is recorded, and is not part of the CPU class.
    gpu = parse_witness(witness(gpu="Model: \t NVIDIA A100"))
    assert gpu["gpu"] == ["NVIDIA A100"]
    assert host_cpu_class(gpu) == host_cpu_class(a)
    assert class_difference(a, gpu) == []


def test_collect_and_gate(tmp_path):
    out = tmp_path / "out"
    node = out / "data" / "d1"
    node.mkdir(parents=True)
    (node / WITNESS_FILE).write_text(witness())
    dirs = node_dirs(out, ["data/d1", "data/missing", "", "data/{x}"])
    assert dirs == [node, node]
    collect_witnesses(out, dirs)
    assert not (node / WITNESS_FILE).exists()
    record = read_host_record(node)
    assert record["allocation"]["memory_limit_bytes"] == 8589934592
    stored = read_fingerprint(out, record["host"])
    assert stored == parse_witness(witness())

    assert host_change(out, dirs, parse_witness(witness(host="other"))) is None
    v2 = " ".join(f for f in V3.split() if f not in ("avx", "avx2", "fma"))
    msg = host_change(out, dirs, parse_witness(witness(flags=v2)))
    assert msg and "n01" in msg and "x86_64_level x86-64-v3 -> x86-64-v2" in msg


def test_witness_line_cannot_fail_a_rule(tmp_path):
    line = witness_shell_line()
    assert "{" not in line  # Snakemake formats shell blocks
    script = f"set -euo pipefail\nOUTPUT_DIR={tmp_path}\n{line}\necho done"
    result = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    assert result.returncode == 0 and result.stdout.strip() == "done"
    assert parse_witness((tmp_path / WITNESS_FILE).read_text()) == host_fingerprint()


def test_memory_type_and_speed():
    dmi = """## dmi
E:MEMORY_DEVICE_0_SIZE=34359738368
E:MEMORY_DEVICE_0_TYPE=DDR4
E:MEMORY_DEVICE_0_SPEED_MTS=3200
E:MEMORY_DEVICE_0_CONFIGURED_SPEED_MTS=2933
E:MEMORY_DEVICE_1_SIZE=34359738368
E:MEMORY_DEVICE_1_TYPE=DDR4
E:MEMORY_DEVICE_1_CONFIGURED_SPEED_MTS=2666
E:MEMORY_DEVICE_2_TYPE=Unknown
"""
    memory = parse_witness(witness() + dmi)["memory"]
    assert (memory["type"], memory["speed_mts"]) == ("DDR4", 2666)  # as configured
    assert (memory["source"], memory["confidence"]) == ("dmi", "high")
    assert "2 DIMM" in memory["why"]

    edac = "## edac\nRegistered-DDR4\nRegistered-DDR4\n"
    memory = parse_witness(witness() + edac)["memory"]
    assert (memory["type"], memory["speed_mts"], memory["source"]) == (
        "DDR4",
        None,
        "edac",
    )

    vm = parse_witness(witness(flags=V3 + " hypervisor") + dmi)["memory"]
    assert vm["confidence"] == "low"


def storage(mount, blockdev="", rotational="", slaves="", flags=V3):
    lines = [
        "20 1 8:2 / / rw - ext4 /dev/sda2 rw",
        mount,
    ]
    return parse_storage(
        witness(flags=flags)
        + "## outdir\n/work/out\n## mountinfo\n"
        + "\n".join(lines)
        + f"\n## blockdev\n{blockdev}\n## rotational\n{rotational}\n## slaves\n{slaves}\n"
    )


SDA = "lrwxrwxrwx 1 root root 0 Dec 1 10:00 8:0 -> ../../devices/pci0/ata1/block/sda"
SDB1 = "l 8:17 -> ../../devices/pci0/ata2/block/sdb/sdb1"
MD0 = "l 9:0 -> ../../devices/virtual/block/md0"


def test_storage_kinds_and_confidence():
    nfs = storage("30 20 0:55 / /work rw - nfs4 filer:/export/work rw,vers=4.2")
    assert (nfs["kind"], nfs["confidence"], nfs["mount"]) == (
        "network",
        "high",
        "/work",
    )
    assert (
        storage("30 20 0:60 / /work rw - lustre 10.0.0.1@o2ib:/fs rw")["kind"]
        == "network"
    )
    assert storage("30 20 0:61 / /work/out rw - tmpfs tmpfs rw")["kind"] == "memory"

    # A RAID of a whole disk and a partition, both spinning: hdd, but not for sure.
    raid = storage(
        "30 20 9:0 / /work rw - xfs /dev/md0 rw",
        blockdev=f"{SDA}\n{SDB1}\n{MD0}",
        rotational="/sys/block/sda/queue/rotational:1\n/sys/block/sdb/queue/rotational:1\n"
        "/sys/block/md0/queue/rotational:1",
        slaves="/sys/block/md0/slaves/sda\n/sys/block/md0/slaves/sdb1",
    )
    assert (raid["kind"], raid["confidence"], raid["devices"]) == (
        "hdd",
        "medium",
        ["sda", "sdb"],
    )

    ssd = storage(
        "30 20 8:0 / /work rw - ext4 /dev/sda rw",
        blockdev=SDA,
        rotational="/sys/block/sda/queue/rotational:0",
    )
    assert (ssd["kind"], ssd["confidence"]) == ("ssd", "high")

    vm = storage(
        "30 20 8:0 / /work rw - ext4 /dev/sda rw",
        blockdev=SDA,
        rotational="/sys/block/sda/queue/rotational:1",
        flags=V3 + " hypervisor",
    )
    assert (vm["kind"], vm["confidence"]) == ("hdd", "low")

    # btrfs mounts under an anonymous device number: the source names the device.
    btrfs = storage(
        "30 20 0:33 /@work /work rw - btrfs /dev/sda rw",
        blockdev=SDA,
        rotational="/sys/block/sda/queue/rotational:0",
    )
    assert btrfs["kind"] == "ssd"

    zfs = storage("30 20 0:40 / /work rw - zfs tank/work rw")
    assert (zfs["kind"], zfs["confidence"]) == ("unknown", None)
    assert "tank/work" in zfs["why"]
