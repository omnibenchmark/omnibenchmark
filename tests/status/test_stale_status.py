"""Regression tests for stale-repo encoding and cumulative invalid counts in status."""

import os

import pytest

from omnibenchmark.core.status.status import prepare_status, print_exec_path_dict
from omnibenchmark.model.repo import get_repo_hash

_DATA_URL = "https://example.org/data.git"
_METHOD_URL = "https://example.org/method.git"

_TWO_STAGE_PLAN = """
id: stale-status-test
description: two-stage plan for stale status checks
version: "1.0"
benchmarker: test
api_version: "0.8.0"
software_backend: host
software_environments:
  host:
    description: host
stages:
  - id: data
    modules:
      - id: D1
        software_environment: host
        repository:
          url: https://example.org/data.git
          commit: aaa1111
    outputs:
      - id: data.counts
        path: "counts.txt"
  - id: methods
    modules:
      - id: M1
        software_environment: host
        repository:
          url: https://example.org/method.git
          commit: bbb2222
    inputs:
      - data.counts
    outputs:
      - id: methods.result
        path: "result.txt"
"""


def _write_with_mtime(path, content, mtime):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)
    os.utime(path, (mtime, mtime))


def _setup(tmp_path, *, data_repo, data_out, method_repo, method_out):
    """Write the two-stage plan, its outputs and repo caches with the given mtimes."""
    plan = tmp_path / "plan.yaml"
    plan.write_text(_TWO_STAGE_PLAN)
    out_dir = tmp_path / "out"
    cache_dir = tmp_path / "repos"
    for path, mtime in [
        (cache_dir / get_repo_hash(_DATA_URL, "aaa1111") / "run.py", data_repo),
        (cache_dir / get_repo_hash(_METHOD_URL, "bbb2222") / "run.py", method_repo),
        (out_dir / "data.D1" / "counts.txt", data_out),
        (out_dir / "data.D1" / "methods.M1" / "result.txt", method_out),
    ]:
        _write_with_mtime(path, "x", mtime)
    return prepare_status(str(plan), str(out_dir), return_all=True, cache_dir=cache_dir)


def _setup_stale_upstream_repo(tmp_path):
    """The data repo was modified after both outputs were written."""
    return _setup(
        tmp_path,
        method_repo=1000.0,
        data_out=2000.0,
        method_out=3000.0,
        data_repo=4000.0,
    )


@pytest.mark.short
def test_stale_repo_encodes_as_r_not_question_mark(tmp_path):
    """`dict_encode(full=True)` returns 'R' when a repo is newer than outputs."""
    _, _, exec_path_dict = _setup_stale_upstream_repo(tmp_path)

    code, nmiss, first_failed = exec_path_dict[0].dict_encode(
        full=True, cumulative=True
    )
    assert code == "RR"
    assert nmiss == 2
    assert first_failed == "data"

    rendered = print_exec_path_dict(
        exec_path_dict, ["data", "methods"], threshold_n_missing=1, full=True
    )
    assert rendered.splitlines()[-1].split()[0] == "RR"


@pytest.mark.short
def test_cumulative_filedict_counts_downstream_invalid_outputs(tmp_path):
    """`create_filedict(cumulative=True)` propagates invalid counts downstream."""
    status_dict, filedict, _ = _setup_stale_upstream_repo(tmp_path)

    assert status_dict["stages"]["data"]["n_invalid"] == 1
    assert status_dict["stages"]["data"]["n_invalid_repo_is_newer"] == 1
    assert status_dict["stages"]["methods"]["n_observed"] == 0
    assert status_dict["stages"]["methods"]["n_invalid_repo_is_newer"] == 1
    assert status_dict["stages"]["methods"]["n_invalid"] == 1
    (method_node,) = filedict["methods"].keys()
    assert filedict["methods"][method_node]["n_invalid"] == 1


@pytest.mark.short
def test_stale_input_file_reports_f_code(tmp_path):
    """An input file newer than downstream outputs encodes as 'F'."""
    status_dict, _, exec_path_dict = _setup(
        tmp_path,
        data_repo=1000.0,
        method_repo=1000.0,
        method_out=2000.0,
        data_out=3000.0,
    )

    code, nmiss, first_failed = exec_path_dict[0].dict_encode(
        full=True, cumulative=True
    )
    assert code == ".F"
    assert nmiss == 1
    assert first_failed == "methods"
    assert status_dict["stages"]["methods"]["n_invalid"] == 1
    assert status_dict["stages"]["methods"]["n_invalid_input_file_is_newer"] == 1


@pytest.mark.short
def test_input_files_exist_check(tmp_path):
    """The 'input_files_exist' check is valid iff all inputs are present."""
    _, _, exec_path_dict = _setup_stale_upstream_repo(tmp_path)
    methods = exec_path_dict[0].exec_path["methods"]
    assert methods.output_is_valid(type="input_files_exist", aggregate="all") == [True]

    (tmp_path / "out" / "data.D1" / "counts.txt").unlink()
    methods.update()
    assert methods.output_is_valid(type="input_files_exist", aggregate="all") == [False]
