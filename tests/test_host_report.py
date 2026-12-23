"""Host fingerprints (design 018): parsing a witness, the class, the gate."""

import subprocess

import pytest

from omnibenchmark.host_report import (
    HOST_FILE,
    WITNESS_FILE,
    class_difference,
    collect_witnesses,
    host_change,
    host_class,
    host_fingerprint,
    node_dirs,
    parse_witness,
    read_fingerprint,
    witness_shell_line,
)

V3 = (
    "fpu cx8 cmov mmx fxsr sse sse2 syscall lm pni ssse3 fma cx16 sse4_1 sse4_2 "
    "movbe popcnt xsave avx f16c lahf_lm abm bmi1 avx2 bmi2"
)


def witness(flags=V3, host="n01", mhz="1200.000", gpu=""):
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


def test_empty_or_partial_witness():
    assert parse_witness("") is None
    fp = parse_witness("## uname\nLinux\nn01\n6.8\naarch64\n## cpuinfo\n")
    assert fp["cpu"]["flags"] == [] and fp["cpu"]["x86_64_level"] is None


def test_class_ignores_hostname_and_model_but_not_vector_flags():
    a = parse_witness(witness())
    assert host_class(a) == host_class(parse_witness(witness(host="n02", mhz="3000")))
    v4 = V3 + " avx512f avx512bw avx512cd avx512dq avx512vl"
    b = parse_witness(witness(flags=v4))
    assert host_class(a)["id"] != host_class(b)["id"]
    diff = class_difference(b, a)
    assert "x86_64_level x86-64-v3 -> x86-64-v4" in diff
    assert any(d.startswith("vector_flags +avx512bw") for d in diff)
    gpu = parse_witness(witness(gpu="Model: \t NVIDIA A100"))
    assert host_class(gpu)["fields"]["gpu"] == ["NVIDIA A100"]


def test_collect_and_gate(tmp_path):
    out = tmp_path / "out"
    node = out / "data" / "d1"
    node.mkdir(parents=True)
    (node / WITNESS_FILE).write_text(witness())
    dirs = node_dirs(out, ["data/d1", "data/missing", "", "data/{x}"])
    assert dirs == [node, node]
    collect_witnesses(out, dirs)
    assert not (node / WITNESS_FILE).exists()
    fid = (node / HOST_FILE).read_text().strip()
    stored = read_fingerprint(out, fid)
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
