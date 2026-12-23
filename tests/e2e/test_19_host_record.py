"""Host records, end to end (design 018).

Every node a run computes gets a `.host` naming a fingerprint in
`.metadata/hosts/`, and a second run warns when a node was computed on a host
of another class.
"""

import json
from pathlib import Path

import pytest

from omnibenchmark.host_report import (
    HOST_FILE,
    WITNESS_FILE,
    host_cpu_class,
    read_fingerprint,
    store_fingerprint,
)
from tests.e2e.common import E2ETestRunner


@pytest.mark.e2e
def test_host_record(tmp_path, bundled_repos, keep_files):
    runner = E2ETestRunner(tmp_path, keep_files)
    config = Path(__file__).parent / "configs" / "15_flat_layout.yaml"
    config_file = runner.setup_test_environment(config, "15_flat_layout.yaml")
    first = runner.execute_cli_command(config_file)
    out = runner.out_dir
    assert "another CPU class" not in first.stdout + first.stderr

    run = json.loads((out / ".metadata" / "runs.jsonl").read_text().splitlines()[-1])
    launch = read_fingerprint(out, run["host"])
    assert run["host_cpu_class"] == host_cpu_class(launch)

    # Scatter and gather nodes alike: one witness each, parsed and removed.
    records = [p for p in out.rglob(HOST_FILE) if "by-params" not in p.parts]
    assert len(records) == 13  # the plan's nodes
    assert not list(out.rglob(WITNESS_FILE))
    hosts = {json.loads(p.read_text())["host"] for p in records}
    assert len(hosts) == 1  # one machine ran everything
    (fid,) = hosts
    assert host_cpu_class(read_fingerprint(out, fid)) == host_cpu_class(launch)

    # Pretend one node came from a host of another architecture.
    other = json.loads(json.dumps(launch))
    other["hostname"] = "elsewhere"
    other["arch"] = "riscv64"
    fake = {"host": store_fingerprint(out, other), "allocation": {}}
    sorted(records)[0].write_text(json.dumps(fake))
    second = runner.execute_cli_command(config_file)
    said = " ".join((second.stdout + second.stderr).split())
    assert "another CPU class" in said and "elsewhere" in said
