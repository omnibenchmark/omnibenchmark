"""Short unit tests for cli/run.py pure and near-pure helper functions."""

import subprocess
import sys

import pytest
from pathlib import Path
from unittest.mock import MagicMock, patch
from pydantic import ValidationError as PydanticValidationError

from click.testing import CliRunner
from omnibenchmark.cli.run import (
    format_pydantic_errors,
    _read_rule_log,
    _run_benchmark,
    _run_snakemake,
    _with_mem_budget,
    _without_code_trigger,
    run,
)
from omnibenchmark.backend.snakemake import with_container_binds
from omnibenchmark.core.prefetch import populate_git_cache
from omnibenchmark.model import SoftwareBackendEnum


# ---------------------------------------------------------------------------
# format_pydantic_errors
# ---------------------------------------------------------------------------


def _make_pydantic_error(errors: list[dict]):
    """Create a PydanticValidationError from a list of raw error dicts."""
    from pydantic import BaseModel

    class _M(BaseModel):
        x: int

    try:
        _M(x="bad")
    except PydanticValidationError:
        # Patch internal errors for custom test data
        pass

    mock_err = MagicMock(spec=PydanticValidationError)
    mock_err.errors.return_value = errors
    return mock_err


@pytest.mark.short
class TestFormatPydanticErrors:
    def test_missing_field(self):
        err = _make_pydantic_error(
            [{"loc": ("stages",), "msg": "Field required", "type": "missing"}]
        )
        result = format_pydantic_errors(err)
        assert "Missing required field: 'stages'" in result

    def test_non_missing_field(self):
        err = _make_pydantic_error(
            [
                {
                    "loc": ("version",),
                    "msg": "Input should be a string",
                    "type": "string_type",
                }
            ]
        )
        result = format_pydantic_errors(err)
        assert "Field 'version'" in result
        assert "Input should be a string" in result

    def test_multiple_errors(self):
        err = _make_pydantic_error(
            [
                {"loc": ("id",), "msg": "Field required", "type": "missing"},
                {"loc": ("version",), "msg": "bad value", "type": "value_error"},
            ]
        )
        result = format_pydantic_errors(err)
        assert "Validation failed:" in result
        assert "Missing required field: 'id'" in result
        assert "Field 'version'" in result

    def test_nested_loc(self):
        err = _make_pydantic_error(
            [{"loc": ("stages", 0, "id"), "msg": "bad", "type": "value_error"}]
        )
        result = format_pydantic_errors(err)
        assert "stages -> 0 -> id" in result


# ---------------------------------------------------------------------------
# _read_rule_log
# ---------------------------------------------------------------------------


@pytest.mark.short
class TestReadRuleLog:
    def test_returns_none_when_missing(self, tmp_path):
        assert _read_rule_log(tmp_path, "some_rule") is None

    def test_reads_existing_log(self, tmp_path):
        log_dir = tmp_path / ".logs"
        log_dir.mkdir()
        (log_dir / "my_rule.log").write_text("some log content")
        result = _read_rule_log(tmp_path, "my_rule")
        assert result == "some log content"

    def test_reads_truncated_log_for_long_rule_name(self, tmp_path):
        from omnibenchmark.core._paths import truncate_filename

        long_rule = "a_" * 200  # 400 chars, well over the 255 byte cap
        log_dir = tmp_path / ".logs"
        log_dir.mkdir()
        truncated_name = truncate_filename(f"{long_rule}.log")
        assert truncated_name != f"{long_rule}.log"
        (log_dir / truncated_name).write_text("truncated log content")

        result = _read_rule_log(tmp_path, long_rule)
        assert result == "truncated log content"

    def test_returns_none_on_read_error(self, tmp_path):
        log_dir = tmp_path / ".logs"
        log_dir.mkdir()
        log_path = log_dir / "bad_rule.log"
        log_path.write_text("x")
        with patch.object(Path, "read_text", side_effect=OSError("perm")):
            result = _read_rule_log(tmp_path, "bad_rule")
        assert result is None


# ---------------------------------------------------------------------------
# _run_snakemake — missing Snakefile early exit
# ---------------------------------------------------------------------------


@pytest.mark.short
def test_run_snakemake_missing_snakefile_exits(tmp_path):
    """_run_snakemake should call sys.exit when Snakefile is absent."""

    with pytest.raises(SystemExit):
        _run_snakemake(
            out_dir=tmp_path,  # no Snakefile here
            cores=1,
            continue_on_error=False,
            software_backend=SoftwareBackendEnum.host,
            debug=False,
        )


@pytest.mark.short
def test_run_snakemake_tolerates_torn_multibyte_output(tmp_path):
    """Regression: a torn multibyte UTF-8 sequence on snakemake's merged
    stdout/stderr pipe must not crash the runner with UnicodeDecodeError.

    With ``--cores > 1`` and ``stderr=subprocess.STDOUT`` several module jobs
    write to one shared pipe; their bytes interleave and can split a 3-byte
    char (e.g. ``—`` == ``E2 80 94``). A strict decoder then raises "invalid
    continuation byte" and tears down the whole run. The read loop must decode
    tolerantly instead.
    """
    (tmp_path / "Snakefile").write_text("rule all:\n    input: []\n")

    # Emulate interleaved concurrent writers: a 3-byte char's lead byte (0xe2)
    # is followed by a foreign byte before the sequence completes — exactly the
    # CI failure shape from the bug report.
    child = (
        "import os\n"
        'os.write(1, b"rule foo:\\n")\n'
        'os.write(1, b"\\xe2")\n'  # lead byte of a 3-byte UTF-8 char
        'os.write(1, b"X\\xe2\\x80\\x94")\n'  # foreign byte breaks the sequence
        'os.write(1, b"\\ndone\\n")\n'
    )
    fake_cmd = [sys.executable, "-c", child]

    real_popen = subprocess.Popen

    def fake_popen(cmd, **kwargs):
        # Ignore the real snakemake invocation but keep run.py's own decode
        # kwargs, so this test exercises exactly the flags the orchestrator uses
        # and regresses if the tolerant-decode handler is removed.
        return real_popen(fake_cmd, **kwargs)

    with patch("subprocess.Popen", side_effect=fake_popen):
        with pytest.raises(SystemExit) as exc:
            _run_snakemake(
                out_dir=tmp_path,
                cores=4,
                continue_on_error=False,
                software_backend=SoftwareBackendEnum.host,
                debug=False,
            )

    # Child exits 0; the run should complete cleanly rather than raise.
    assert exc.value.code == 0
    logs = list((tmp_path / ".logs").glob("snakemake_*.log"))
    assert logs, "expected a snakemake log file to be written"
    content = logs[0].read_text(encoding="utf-8", errors="replace")
    assert "done" in content


# ---------------------------------------------------------------------------
# run command — dirty / unpinned warnings
# ---------------------------------------------------------------------------


@pytest.mark.short
def test_run_dirty_flag_logs_warning():
    with patch("omnibenchmark.cli.run._run_benchmark") as mock_rb:
        runner = CliRunner()
        runner.invoke(run, ["tests/data/mock_benchmark.yaml", "--dirty"])
        mock_rb.assert_called_once()
        assert mock_rb.call_args.kwargs.get("dirty") is True


@pytest.mark.short
def test_run_unpinned_flag_logs_warning():
    with patch("omnibenchmark.cli.run._run_benchmark") as mock_rb:
        runner = CliRunner()
        runner.invoke(run, ["tests/data/mock_benchmark.yaml", "--unpinned"])
        mock_rb.assert_called_once()
        assert mock_rb.call_args.kwargs.get("unpinned") is True


# ---------------------------------------------------------------------------
# _run_benchmark — PydanticValidationError + dry mode + remote storage
# ---------------------------------------------------------------------------


@pytest.mark.short
def test_run_benchmark_pydantic_error_exits(tmp_path):
    with patch("omnibenchmark.cli.run.BenchmarkExecution") as mock_be:
        mock_be.side_effect = PydanticValidationError.from_exception_data(
            title="Benchmark",
            line_errors=[],
        )
        with pytest.raises(SystemExit):
            _run_benchmark(
                benchmark_path="tests/data/mock_benchmark.yaml",
                cores=1,
                dry=False,
                continue_on_error=False,
                out_dir=str(tmp_path),
                debug=False,
                dirty=False,
            )


@pytest.mark.short
@pytest.mark.parametrize("out_dir", ["my out", None], ids=["given", "from-cwd"])
def test_run_benchmark_refuses_an_out_dir_with_spaces(tmp_path, monkeypatch, out_dir):
    cwd = tmp_path if out_dir else tmp_path / "a b"
    cwd.mkdir(exist_ok=True)
    monkeypatch.chdir(cwd)
    with patch("omnibenchmark.cli.run.logger") as mock_logger:
        with pytest.raises(SystemExit) as exc:
            _run_benchmark(
                benchmark_path="plan.yaml",
                cores=1,
                dry=True,
                continue_on_error=False,
                out_dir=out_dir,
                debug=False,
                dirty=False,
            )
    assert exc.value.code == 1
    assert "may not contain spaces" in mock_logger.error.call_args[0][0]
    assert not list(cwd.iterdir())  # refused before anything is written


@pytest.mark.short
def test_run_benchmark_dry_host_exits_zero(tmp_path):
    with (
        patch("omnibenchmark.cli.run.BenchmarkExecution") as mock_be,
        patch("omnibenchmark.cli.run.populate_git_cache"),
        patch("omnibenchmark.cli.run._generate_explicit_snakefile"),
        patch("omnibenchmark.cli.run.write_run_manifest"),
        patch("omnibenchmark.cli.run.save_metadata"),
        patch("omnibenchmark.cli.run.write_run_record"),
    ):
        mock_b = MagicMock()
        mock_b.get_benchmark_software_backend.return_value = SoftwareBackendEnum.host
        mock_be.return_value = mock_b
        with pytest.raises(SystemExit) as exc:
            _run_benchmark(
                benchmark_path="tests/data/mock_benchmark.yaml",
                cores=1,
                dry=True,
                continue_on_error=False,
                out_dir=str(tmp_path),
                debug=False,
                dirty=False,
            )
        assert exc.value.code == 0


@pytest.mark.short
def test_run_benchmark_dry_conda_hint(tmp_path):
    with (
        patch("omnibenchmark.cli.run.BenchmarkExecution") as mock_be,
        patch("omnibenchmark.cli.run.populate_git_cache"),
        patch("omnibenchmark.cli.run._generate_explicit_snakefile"),
        patch("omnibenchmark.cli.run.write_run_manifest"),
        patch("omnibenchmark.cli.run.save_metadata"),
        patch("omnibenchmark.cli.run.write_run_record"),
        patch("omnibenchmark.cli.run.logger") as mock_logger,
    ):
        mock_b = MagicMock()
        mock_b.get_benchmark_software_backend.return_value = SoftwareBackendEnum.conda
        mock_be.return_value = mock_b
        with pytest.raises(SystemExit):
            _run_benchmark(
                benchmark_path="tests/data/mock_benchmark.yaml",
                cores=1,
                dry=True,
                continue_on_error=False,
                out_dir=str(tmp_path),
                debug=False,
                dirty=False,
            )
        # --use-conda hint should appear in the log
        logged = " ".join(str(c) for c in mock_logger.info.call_args_list)
        assert "--use-conda" in logged


@pytest.mark.short
def test_run_benchmark_remote_storage_builds_args(tmp_path):
    (tmp_path / "Snakefile").write_text("rule all: input: []")
    with (
        patch("omnibenchmark.cli.run.BenchmarkExecution") as mock_be,
        patch("omnibenchmark.cli.run.populate_git_cache"),
        patch("omnibenchmark.cli.run._generate_explicit_snakefile"),
        patch("omnibenchmark.cli.run.write_run_manifest"),
        patch("omnibenchmark.cli.run.save_metadata"),
        patch("omnibenchmark.cli.run.write_run_record"),
        patch("omnibenchmark.cli.run._run_snakemake") as mock_snakemake,
        patch("omnibenchmark.remote.storage.get_storage_from_benchmark"),
        patch(
            "omnibenchmark.remote.storage.remote_storage_snakemake_args"
        ) as mock_storage_args,
    ):
        mock_b = MagicMock()
        mock_b.get_benchmark_software_backend.return_value = SoftwareBackendEnum.host
        mock_be.return_value = mock_b
        mock_storage_args.return_value = {
            "default-storage-provider": "s3",
            "storage-s3-endpoint-url": "http://localhost:9000",
            "shared-fs-usage": None,  # None values should be skipped
            "use-singularity": False,  # False bool should be skipped
        }
        _run_benchmark(
            benchmark_path="tests/data/mock_benchmark.yaml",
            cores=1,
            dry=False,
            continue_on_error=False,
            out_dir=str(tmp_path),
            debug=False,
            dirty=False,
            use_remote_storage=True,
        )
        _, kwargs = mock_snakemake.call_args
        extra = kwargs["extra_snakemake_args"]
        assert "--default-storage-provider" in extra
        assert "s3" in extra
        assert "--storage-s3-endpoint-url" in extra
        # None and False values should NOT appear
        assert "--shared-fs-usage" not in extra
        assert "--use-singularity" not in extra


# ---------------------------------------------------------------------------
# populate_git_cache — various paths
# ---------------------------------------------------------------------------


def _mock_benchmark(repo_url=None, commit="abc1234", local=False):
    """Build a minimal mock BenchmarkExecution for populate_git_cache."""
    mock_module = MagicMock()
    if repo_url:
        mock_module.repository = MagicMock()
        mock_module.repository.url = repo_url
        mock_module.repository.commit = commit
    else:
        mock_module.repository = None

    mock_stage = MagicMock()
    mock_stage.modules = [mock_module]

    mock_b = MagicMock()
    mock_b.model.stages = [mock_stage]
    mock_b.model.metric_collectors = []
    return mock_b


@pytest.mark.short
def test_populate_git_cache_no_repos_quiet(tmp_path):
    """No repos → early return, no exception."""
    with patch("omnibenchmark.core.prefetch.get_git_cache_dir", return_value=tmp_path):
        populate_git_cache(_mock_benchmark(), quiet=True, cores=1)


@pytest.mark.short
def test_populate_git_cache_no_repos_verbose(tmp_path):
    with patch("omnibenchmark.core.prefetch.get_git_cache_dir", return_value=tmp_path):
        populate_git_cache(_mock_benchmark(), quiet=False, cores=1)


@pytest.mark.short
def test_populate_git_cache_local_path_skipped(tmp_path):
    """Local path repos are skipped → treated as no remote repos."""
    with (
        patch("omnibenchmark.core.prefetch.get_git_cache_dir", return_value=tmp_path),
        patch("omnibenchmark.core.prefetch.is_local_path", return_value=True),
    ):
        populate_git_cache(
            _mock_benchmark(repo_url="/local/path/module"), quiet=True, cores=1
        )


@pytest.mark.short
def test_populate_git_cache_remote_repo_success(tmp_path):
    with (
        patch("omnibenchmark.core.prefetch.get_git_cache_dir", return_value=tmp_path),
        patch("omnibenchmark.core.prefetch.is_local_path", return_value=False),
        patch("omnibenchmark.core.prefetch.get_or_update_cached_repo") as mock_fetch,
        patch(
            "omnibenchmark.git.cache.parse_repo_url", return_value="github.com/org/repo"
        ),
    ):
        populate_git_cache(
            _mock_benchmark(repo_url="https://github.com/org/repo.git"),
            quiet=False,
            cores=1,
        )
        mock_fetch.assert_called_once()


@pytest.mark.short
def test_populate_git_cache_remote_repo_failure(tmp_path):
    with (
        patch("omnibenchmark.core.prefetch.get_git_cache_dir", return_value=tmp_path),
        patch("omnibenchmark.core.prefetch.is_local_path", return_value=False),
        patch(
            "omnibenchmark.core.prefetch.get_or_update_cached_repo",
            side_effect=RuntimeError("network error"),
        ),
        patch(
            "omnibenchmark.git.cache.parse_repo_url", return_value="github.com/org/repo"
        ),
    ):
        # Should not raise — failure is logged, not re-raised
        populate_git_cache(
            _mock_benchmark(repo_url="https://github.com/org/repo.git"),
            quiet=False,
            cores=1,
        )


@pytest.mark.short
def test_populate_git_cache_quiet_uses_progress_display(tmp_path):
    with (
        patch("omnibenchmark.core.prefetch.get_git_cache_dir", return_value=tmp_path),
        patch("omnibenchmark.core.prefetch.is_local_path", return_value=False),
        patch("omnibenchmark.core.prefetch.get_or_update_cached_repo"),
        patch(
            "omnibenchmark.git.cache.parse_repo_url", return_value="github.com/org/repo"
        ),
        patch("omnibenchmark.progress.ProgressDisplay") as mock_pd,
    ):
        mock_pd.return_value = MagicMock()
        populate_git_cache(
            _mock_benchmark(repo_url="https://github.com/org/repo.git"),
            quiet=True,
            cores=1,
        )
        mock_pd.return_value.start_task.assert_called_once()
        mock_pd.return_value.finish.assert_called_once()


@pytest.mark.short
def test_populate_git_cache_passes_pinned_commit(tmp_path):
    """The pinned commit reaches the cache so it can skip the fetch."""
    full_commit = "a" * 40
    with (
        patch("omnibenchmark.core.prefetch.get_git_cache_dir", return_value=tmp_path),
        patch("omnibenchmark.core.prefetch.is_local_path", return_value=False),
        patch("omnibenchmark.core.prefetch.get_or_update_cached_repo") as mock_fetch,
    ):
        populate_git_cache(
            _mock_benchmark(
                repo_url="https://github.com/org/repo.git", commit=full_commit
            ),
            quiet=False,
            cores=1,
        )
        mock_fetch.assert_called_once_with(
            "https://github.com/org/repo.git", tmp_path, full_commit
        )


@pytest.mark.short
def test_populate_git_cache_future_exception(tmp_path):
    """When future.result() raises, the error is captured in failed list."""
    from concurrent.futures import Future

    failing_future = Future()
    failing_future.set_exception(RuntimeError("unexpected failure"))

    with (
        patch("omnibenchmark.core.prefetch.get_git_cache_dir", return_value=tmp_path),
        patch("omnibenchmark.core.prefetch.is_local_path", return_value=False),
        patch("omnibenchmark.core.prefetch.get_or_update_cached_repo"),
        patch(
            "omnibenchmark.git.cache.parse_repo_url", return_value="github.com/org/repo"
        ),
        patch(
            "concurrent.futures.ThreadPoolExecutor.submit", return_value=failing_future
        ),
    ):
        # Should not raise — failure is logged
        populate_git_cache(
            _mock_benchmark(repo_url="https://github.com/org/repo.git"),
            quiet=False,
            cores=1,
        )


@pytest.mark.short
def test_run_module_filter_flag_logs_warning():
    with patch("omnibenchmark.cli.run._run_benchmark") as mock_rb:
        runner = CliRunner()
        runner.invoke(run, ["tests/data/mock_benchmark.yaml", "-m", "M1"])
        mock_rb.assert_called_once()
        assert mock_rb.call_args.kwargs.get("module_filter") == "M1"


@pytest.mark.short
def test_populate_git_cache_metric_collector_repo(tmp_path):
    """metric_collectors with a repo URL are added to the repos dict."""
    mock_collector = MagicMock()
    mock_collector.repository = MagicMock()
    mock_collector.repository.url = "https://github.com/org/metrics.git"
    mock_collector.repository.commit = "abc1234"

    mock_b = _mock_benchmark()
    mock_b.model.metric_collectors = [mock_collector]

    with (
        patch("omnibenchmark.core.prefetch.get_git_cache_dir", return_value=tmp_path),
        patch("omnibenchmark.core.prefetch.is_local_path", return_value=False),
        patch("omnibenchmark.core.prefetch.get_or_update_cached_repo") as mock_fetch,
        patch(
            "omnibenchmark.git.cache.parse_repo_url",
            return_value="github.com/org/metrics",
        ),
    ):
        populate_git_cache(mock_b, quiet=False, cores=1)
        mock_fetch.assert_called_once()


# ---------------------------------------------------------------------------
# _run_snakemake — telemetry-stdout streaming branch
# ---------------------------------------------------------------------------


def _fake_popen_factory(lines, returncode=0):
    """Build a Popen-shaped MagicMock whose stdout yields the given lines."""

    fake = MagicMock()
    fake.stdout = iter(lines)
    fake.returncode = returncode
    fake.wait = MagicMock(return_value=returncode)
    return fake


@pytest.mark.short
def test_run_snakemake_telemetry_stdout_stream(tmp_path):
    """Drive the elif use_telemetry_stdout branch end-to-end with a fake subprocess."""
    import sys as _sys
    from omnibenchmark.telemetry import TelemetryEmitter

    (tmp_path / "Snakefile").write_text("rule all: input: []")

    # Emit telemetry to stdout so the elif branch is selected.
    emitter = TelemetryEmitter()  # output=None → stdout
    assert emitter._file_handle is _sys.stdout

    snakemake_lines = [
        "Building DAG of jobs...\n",
        "rule my_rule:\n",
        "    input: a.txt\n",
        "Finished job 0\n",
        "Error in rule bad_rule:\n",
        "    line\n",
        "Shutting down\n",
    ]
    fake_proc = _fake_popen_factory(snakemake_lines, returncode=0)

    with (
        patch("omnibenchmark.cli.run.subprocess.Popen", return_value=fake_proc),
        patch.object(emitter, "rule_started") as rs,
        patch.object(emitter, "rule_completed") as rc,
        patch.object(emitter, "rule_failed") as rf,
        patch.object(emitter, "emit_setup_span") as es,
        patch.object(emitter, "benchmark_completed") as bc,
        patch.object(emitter, "emit_phase_started"),
        pytest.raises(SystemExit) as exc_info,
    ):
        _run_snakemake(
            out_dir=tmp_path,
            cores=1,
            continue_on_error=False,
            software_backend=SoftwareBackendEnum.host,
            debug=False,
            telemetry_emitter=emitter,
        )

    # Successful return code → exit 0
    assert exc_info.value.code == 0
    started = {c.args[0] for c in rs.call_args_list}
    assert "my_rule" in started
    rc.assert_called()
    rf.assert_called()
    es.assert_called_once()  # setup span emitted at first rule
    bc.assert_called_once()
    assert bc.call_args.kwargs["success"] is True


@pytest.mark.short
def test_run_snakemake_telemetry_stdout_no_rules_still_emits_setup(tmp_path):
    """When no rules ever run, the setup span is still flushed at the end."""
    import sys as _sys
    from omnibenchmark.telemetry import TelemetryEmitter

    (tmp_path / "Snakefile").write_text("rule all: input: []")
    emitter = TelemetryEmitter()
    assert emitter._file_handle is _sys.stdout

    fake_proc = _fake_popen_factory(
        ["Building DAG of jobs...\n", "Nothing to be done\n"], returncode=1
    )

    with (
        patch("omnibenchmark.cli.run.subprocess.Popen", return_value=fake_proc),
        patch.object(emitter, "emit_setup_span") as es,
        patch.object(emitter, "benchmark_completed") as bc,
        patch.object(emitter, "emit_phase_started"),
        pytest.raises(SystemExit) as exc_info,
    ):
        _run_snakemake(
            out_dir=tmp_path,
            cores=1,
            continue_on_error=False,
            software_backend=SoftwareBackendEnum.host,
            debug=False,
            telemetry_emitter=emitter,
        )

    assert exc_info.value.code == 1
    es.assert_called_once()
    assert bc.call_args.kwargs["success"] is False


@pytest.mark.short
def test_run_snakemake_telemetry_to_file_uses_progress_branch(tmp_path):
    """Telemetry to a file (not stdout) takes the Rich-progress else branch."""
    from omnibenchmark.telemetry import TelemetryEmitter

    (tmp_path / "Snakefile").write_text("rule all: input: []")
    telemetry_path = tmp_path / "telemetry.jsonl"
    emitter = TelemetryEmitter(output=telemetry_path)

    snakemake_lines = [
        "Building DAG of jobs...\n",
        "total 2\n",
        "rule first:\n",
        "    input: a.txt\n",
        "Finished job 0\n",
        "localrule second:\n",
        "Finished job 1\n",
        "Error in rule failing:\n",
        "    boom\n",
        "Shutting down\n",
    ]
    fake_proc = _fake_popen_factory(snakemake_lines, returncode=0)

    fake_progress = MagicMock()
    fake_progress.completed = 2
    fake_progress.failed_rules = ["failing"]

    with (
        patch("omnibenchmark.cli.run.subprocess.Popen", return_value=fake_proc),
        patch(
            "omnibenchmark.progress.InteractiveProgress",
            return_value=fake_progress,
        ),
        patch("omnibenchmark.progress.ProgressDisplay") as mock_pd,
        patch.object(emitter, "rule_started") as rs,
        patch.object(emitter, "rule_completed") as rc,
        patch.object(emitter, "rule_failed") as rf,
        patch.object(emitter, "emit_setup_span") as es,
        patch.object(emitter, "benchmark_completed") as bc,
        patch.object(emitter, "emit_phase_started"),
        pytest.raises(SystemExit),
    ):
        # Console.status returns a context-manager-like helper
        mock_pd.return_value.console.status.return_value = MagicMock()
        _run_snakemake(
            out_dir=tmp_path,
            cores=1,
            continue_on_error=False,
            software_backend=SoftwareBackendEnum.host,
            debug=False,
            telemetry_emitter=emitter,
        )

    started = {c.args[0] for c in rs.call_args_list}
    assert {"first", "second"} <= started
    rc.assert_called()
    rf.assert_called()
    es.assert_called_once()
    bc.assert_called_once()


@pytest.mark.short
def test_run_benchmark_telemetry_output_path_writes_file(tmp_path):
    """--telemetry-output should produce a .jsonl file and not block Rich."""
    out = tmp_path / "out"
    out.mkdir()
    (out / "Snakefile").write_text("rule all: input: []")
    telemetry_path = tmp_path / "telemetry.jsonl"

    with (
        patch("omnibenchmark.cli.run.BenchmarkExecution") as mock_be,
        patch("omnibenchmark.cli.run.populate_git_cache"),
        patch(
            "omnibenchmark.cli.run._generate_explicit_snakefile",
            return_value=[],  # no resolved nodes → emit_manifest skipped
        ),
        patch("omnibenchmark.cli.run.write_run_manifest"),
        patch("omnibenchmark.cli.run.save_metadata"),
        patch("omnibenchmark.cli.run.write_run_record"),
        patch("omnibenchmark.cli.run._run_snakemake") as mock_snakemake,
    ):
        mock_b = MagicMock()
        mock_b.get_benchmark_software_backend.return_value = SoftwareBackendEnum.host
        mock_be.return_value = mock_b
        _run_benchmark(
            benchmark_path="tests/data/mock_benchmark.yaml",
            cores=1,
            dry=False,
            continue_on_error=False,
            out_dir=str(out),
            debug=False,
            dirty=False,
            telemetry_output=str(telemetry_path),
        )

    # Emitter should have been forwarded to _run_snakemake
    _, kwargs = mock_snakemake.call_args
    assert kwargs["telemetry_emitter"] is not None
    assert kwargs["telemetry_emitter"]._file_handle is not None


@pytest.mark.short
def test_run_command_telemetry_flag_forwarded():
    with patch("omnibenchmark.cli.run._run_benchmark") as mock_rb:
        runner = CliRunner()
        runner.invoke(run, ["tests/data/mock_benchmark.yaml", "--telemetry"])
        mock_rb.assert_called_once()
        assert mock_rb.call_args.kwargs.get("telemetry") is True


@pytest.mark.short
def test_run_benchmark_remote_storage_true_bool_appended(tmp_path):
    """A True boolean value in storage args should add a bare --flag."""
    (tmp_path / "Snakefile").write_text("rule all: input: []")
    with (
        patch("omnibenchmark.cli.run.BenchmarkExecution") as mock_be,
        patch("omnibenchmark.cli.run.populate_git_cache"),
        patch("omnibenchmark.cli.run._generate_explicit_snakefile"),
        patch("omnibenchmark.cli.run.write_run_manifest"),
        patch("omnibenchmark.cli.run.save_metadata"),
        patch("omnibenchmark.cli.run.write_run_record"),
        patch("omnibenchmark.cli.run._run_snakemake") as mock_snakemake,
        patch("omnibenchmark.remote.storage.get_storage_from_benchmark"),
        patch(
            "omnibenchmark.remote.storage.remote_storage_snakemake_args"
        ) as mock_storage_args,
    ):
        mock_b = MagicMock()
        mock_b.get_benchmark_software_backend.return_value = SoftwareBackendEnum.host
        mock_be.return_value = mock_b
        mock_storage_args.return_value = {"use-conda": True}
        _run_benchmark(
            benchmark_path="tests/data/mock_benchmark.yaml",
            cores=1,
            dry=False,
            continue_on_error=False,
            out_dir=str(tmp_path),
            debug=False,
            dirty=False,
            use_remote_storage=True,
        )
        _, kwargs = mock_snakemake.call_args
        extra = kwargs["extra_snakemake_args"]
        assert "--use-conda" in extra


@pytest.mark.short
def test_run_with_capability_threads_set():
    with patch("omnibenchmark.cli.run._run_benchmark") as mock_rb:
        runner = CliRunner()
        runner.invoke(
            run,
            [
                "tests/data/mock_benchmark.yaml",
                "--with-capability",
                "gpu",
                "--with-capability",
                "large_mem",
            ],
        )
        mock_rb.assert_called_once()
        assert mock_rb.call_args.kwargs.get("available_capabilities") == {
            "gpu",
            "large_mem",
        }


@pytest.mark.short
def test_run_without_capability_threads_empty_set():
    with patch("omnibenchmark.cli.run._run_benchmark") as mock_rb:
        runner = CliRunner()
        runner.invoke(run, ["tests/data/mock_benchmark.yaml"])
        mock_rb.assert_called_once()
        assert mock_rb.call_args.kwargs.get("available_capabilities") == set()


# ---------------------------------------------------------------------------
# CLI conflict guard: --until + -m
# ---------------------------------------------------------------------------


@pytest.mark.short
class TestUntilCliConflict:
    def test_until_and_module_are_exclusive(self, caplog):
        import logging

        runner = CliRunner()
        with runner.isolated_filesystem():
            Path("dummy.yaml").write_text("name: dummy")
            with caplog.at_level(logging.ERROR, logger="omnibenchmark"):
                result = runner.invoke(
                    run,
                    ["dummy.yaml", "-m", "M1", "--until", "methods"],
                    catch_exceptions=False,
                )
        assert result.exit_code != 0
        assert any("cannot be combined" in record.message for record in caplog.records)


# ---------------------------------------------------------------------------
# --until does not narrow validation
# ---------------------------------------------------------------------------


@pytest.mark.short
class TestUntilValidatesWholeModel:
    def test_diamond_outside_until_subgraph_still_rejected(self, caplog):
        """--until cuts the DAG, it does not scope validation to the kept stages.

        The fixture's diamond is at stage 'E', which is not an ancestor of 'B', so
        the subgraph `--until B` actually needs is fine. It must still be rejected:
        validation of the declared benchmark runs first (BenchmarkExecution's
        constructor), the cut is applied afterwards, and `-m/--module` behaves the
        same way. Pins that ordering so a rebase cannot silently move validation
        behind the pruning.

        Downgraded to api 0.5.0: from 0.7.0 the diamond is a supported fan-in join
        (design 010 §5.2), so only the pre-0.7 gate still rejects it.
        """
        import logging

        src = (
            Path(__file__).parent.parent
            / "data"
            / "benchmark_out_of_order_stages_failure.yaml"
        ).read_text()

        runner = CliRunner()
        with runner.isolated_filesystem():
            fixture = Path("diamond_0_5.yaml")
            fixture.write_text(
                src.replace('api_version: "0.7.0"', 'api_version: "0.5.0"')
            )
            with caplog.at_level(logging.ERROR, logger="omnibenchmark"):
                result = runner.invoke(
                    run, [str(fixture), "--until", "B"], catch_exceptions=False
                )

        assert result.exit_code != 0
        messages = " ".join(record.message for record in caplog.records)
        assert "divergent branches" in messages
        assert "'C1'" in messages and "'C2'" in messages


# ---------------------------------------------------------------------------
# --filter argument handling
# ---------------------------------------------------------------------------


def _long_inline_blob():
    """A packed blob longer than NAME_MAX (255), so it cannot be a filename."""
    from omnibenchmark.filter import pack_blob

    picks = {f"stage{i}": {f"mod{i}": ["%08x" % i]} for i in range(20)}
    blob = pack_blob(picks, {"sha256": "ab" * 32})
    assert len(blob) > 255
    return blob


@pytest.mark.short
def test_run_filter_accepts_long_inline_blob():
    """A blob past NAME_MAX must decode, not crash the path probe with ENAMETOOLONG."""
    blob = _long_inline_blob()
    with patch("omnibenchmark.cli.run._run_benchmark") as mock_rb:
        runner = CliRunner()
        result = runner.invoke(
            run, ["tests/data/mock_benchmark.yaml", "--filter", blob]
        )
        assert result.exception is None, result.exception
        mock_rb.assert_called_once()
        assert mock_rb.call_args.kwargs["filter_blob"]["picks"]["stage0"] == {
            "mod0": ["00000000"]
        }


@pytest.mark.short
def test_run_filter_reads_blob_from_file(tmp_path):
    blob = _long_inline_blob()
    path = tmp_path / "picks.obfilter"
    path.write_text(blob + "\n")
    with patch("omnibenchmark.cli.run._run_benchmark") as mock_rb:
        runner = CliRunner()
        result = runner.invoke(
            run, ["tests/data/mock_benchmark.yaml", "--filter", str(path)]
        )
        assert result.exception is None, result.exception
        assert mock_rb.call_args.kwargs["filter_blob"]["picks"]["stage0"] == {
            "mod0": ["00000000"]
        }


@pytest.mark.short
def test_run_filter_reads_yaml_file(tmp_path):
    path = tmp_path / "picks.obfilter.yaml"
    path.write_text("picks:\n  stage0: {'*': first}\n")
    with patch("omnibenchmark.cli.run._run_benchmark") as mock_rb:
        runner = CliRunner()
        result = runner.invoke(
            run, ["tests/data/mock_benchmark.yaml", "--filter", str(path)]
        )
        assert result.exception is None, result.exception
        assert mock_rb.call_args.kwargs["filter_blob"] == {
            "v": 3,
            "picks": {"stage0": {"*": "first"}},
        }


@pytest.mark.short
def test_run_filter_rejects_bad_yaml_file(tmp_path):
    path = tmp_path / "picks.obfilter.yaml"
    path.write_text("picks:\n  stage0: {'*': some}\n")
    with patch("omnibenchmark.cli.run._run_benchmark") as mock_rb:
        result = CliRunner().invoke(
            run, ["tests/data/mock_benchmark.yaml", "--filter", str(path)]
        )
        assert result.exit_code != 0
        mock_rb.assert_not_called()


# ---------------------------------------------------------------------------
# _with_mem_budget — default global mem_mb for local runs
# ---------------------------------------------------------------------------


def test_mem_budget_added_by_default():
    with patch("omnibenchmark.cli.run._physical_mem_mb", return_value=100_000):
        assert _with_mem_budget([]) == ["--resources", "mem_mb=90000"]
        assert _with_mem_budget(["--forceall"]) == [
            "--forceall",
            "--resources",
            "mem_mb=90000",
        ]


def test_mem_budget_user_value_wins():
    args = ["--resources", "mem_mb=4000"]
    with patch("omnibenchmark.cli.run._physical_mem_mb", return_value=100_000):
        assert _with_mem_budget(args) == args


def test_mem_budget_joins_existing_resources():
    """A second --resources would replace the user's, so the budget joins it."""
    with patch("omnibenchmark.cli.run._physical_mem_mb", return_value=100_000):
        assert _with_mem_budget(["--resources", "gpu=1", "--forceall"]) == [
            "--resources",
            "mem_mb=90000",
            "gpu=1",
            "--forceall",
        ]


@pytest.mark.parametrize(
    "args",
    [
        ["--executor", "slurm"],
        ["--executor=slurm"],
        ["--profile", "hosts/omni"],
        ["--workflow-profile", "p"],
    ],
)
def test_mem_budget_skipped_for_executor_or_profile(args):
    with patch("omnibenchmark.cli.run._physical_mem_mb", return_value=100_000):
        assert _with_mem_budget(args) == args


def test_mem_budget_skipped_when_ram_unknown():
    with patch("omnibenchmark.cli.run._physical_mem_mb", return_value=None):
        assert _with_mem_budget(["--forceall"]) == ["--forceall"]


def test_run_snakemake_passes_mem_budget(tmp_path):
    (tmp_path / "Snakefile").write_text("rule all:\n    input: []\n")
    seen = {}
    real_popen = subprocess.Popen

    def fake_popen(cmd, **kwargs):
        seen["cmd"] = cmd
        return real_popen([sys.executable, "-c", "pass"], **kwargs)

    with (
        patch("subprocess.Popen", side_effect=fake_popen),
        patch("omnibenchmark.cli.run._physical_mem_mb", return_value=100_000),
        pytest.raises(SystemExit),
    ):
        _run_snakemake(
            out_dir=tmp_path,
            cores=4,
            continue_on_error=False,
            software_backend=SoftwareBackendEnum.host,
            debug=False,
        )
    i = seen["cmd"].index("--resources")
    assert seen["cmd"][i + 1] == "mem_mb=90000"


# ---------------------------------------------------------------------------
# with_container_binds — plan dir and out dir visible inside container jobs
# ---------------------------------------------------------------------------


@pytest.mark.short
def test_container_binds_added(tmp_path):
    out = tmp_path / "out"
    with patch("tempfile.gettempdir", return_value="/scratch/t"):
        assert with_container_binds(["--forceall"], tmp_path, out) == [
            "--forceall",
            "--singularity-args",
            f"--bind /scratch/t:/scratch/t,{tmp_path}:{tmp_path}:ro,{out}:{out}",
        ]


@pytest.mark.short
def test_container_binds_host_tmpdir(tmp_path, monkeypatch):
    """Snakemake exports the host TMPDIR into the job; it must exist there (#319)."""
    host_tmp = tmp_path / "scratch"
    host_tmp.mkdir()
    monkeypatch.setenv("TMPDIR", str(host_tmp))
    monkeypatch.setattr("tempfile.tempdir", None)  # drop the cached value
    assert f"{host_tmp}:{host_tmp}" in _binds(
        with_container_binds([], tmp_path, tmp_path / "out")
    )


def _binds(args: list) -> list:
    value = args[args.index("--singularity-args") + 1]
    return value.removeprefix("--bind ").split(",")


@pytest.mark.short
@pytest.mark.parametrize(
    "resource", ["tmpdir={d}", "tmpdir='{d}'", 'some_rule:tmpdir="{d}"']
)
def test_container_binds_tmpdir_resource(tmp_path, resource):
    """A tmpdir resource from the command line replaces the host TMPDIR in
    the job, so it is bound as well."""
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    args = ["--default-resources", "mem_mb=1", resource.format(d=scratch)]
    assert f"{scratch}:{scratch}" in _binds(
        with_container_binds(args, tmp_path / "plan", tmp_path / "plan" / "out")
    )


@pytest.mark.short
def test_container_binds_skip_missing_tmpdir_resource(tmp_path):
    """Apptainer refuses to bind a source that does not exist."""
    args = ["--default-resources", f"tmpdir={tmp_path}/nope"]
    binds = _binds(with_container_binds(args, tmp_path, tmp_path))
    assert not any("nope" in b for b in binds)


@pytest.mark.short
def test_container_binds_plan_stays_read_only_inside_tmpdir(tmp_path):
    """Parents first: a temp dir that contains the plan dir is bound before
    it, so the read-only plan bind is the one that holds."""
    plan, out = tmp_path / "plan", tmp_path / "plan" / "out"
    with patch("tempfile.gettempdir", return_value=str(tmp_path)):
        assert _binds(with_container_binds([], plan, out)) == [
            f"{tmp_path}:{tmp_path}",
            f"{plan}:{plan}:ro",
            f"{out}:{out}",
        ]


@pytest.mark.short
def test_container_binds_same_path_is_writable(tmp_path):
    """The out dir (or temp dir) on the plan dir itself: read-write wins."""
    with patch("tempfile.gettempdir", return_value="/t"):
        assert _binds(with_container_binds([], tmp_path, tmp_path)) == [
            "/t:/t",
            f"{tmp_path}:{tmp_path}",
        ]


@pytest.mark.short
@pytest.mark.parametrize("flag", ["--singularity-args", "--apptainer-args"])
def test_container_binds_join_user_args(tmp_path, flag):
    """Snakemake keeps only the last --singularity-args: join the user's."""
    out = tmp_path / "out"
    bind = f"--bind /t:/t,{tmp_path}:{tmp_path}:ro,{out}:{out}"
    with patch("tempfile.gettempdir", return_value="/t"):
        assert with_container_binds([flag, "--nv"], tmp_path, out) == [
            flag,
            f"{bind} --nv",
        ]
        assert with_container_binds([f"{flag}=--nv"], tmp_path, out) == [
            f"{flag}={bind} --nv"
        ]


@pytest.mark.short
@pytest.mark.parametrize(
    "backend, bound",
    [
        (SoftwareBackendEnum.apptainer, True),
        (SoftwareBackendEnum.docker, True),
        (SoftwareBackendEnum.conda, False),
        (SoftwareBackendEnum.host, False),
    ],
)
def test_run_snakemake_binds_only_for_containers(tmp_path, backend, bound):
    (tmp_path / "Snakefile").write_text("rule all:\n    input: []\n")
    seen = {}
    real_popen = subprocess.Popen

    def fake_popen(cmd, **kwargs):
        seen["cmd"] = cmd
        return real_popen([sys.executable, "-c", "pass"], **kwargs)

    with (
        patch("subprocess.Popen", side_effect=fake_popen),
        patch("omnibenchmark.cli.run.conda_env", return_value=None),
        pytest.raises(SystemExit),
    ):
        _run_snakemake(
            out_dir=tmp_path,
            cores=1,
            continue_on_error=False,
            software_backend=backend,
            debug=False,
            plan_dir=tmp_path,
        )
    assert ("--singularity-args" in seen["cmd"]) is bound


@pytest.mark.short
@pytest.mark.parametrize(
    "line, step",
    [
        ("Building DAG of jobs...", "building DAG"),
        (
            "Creating conda environment envs/scanpy.yaml...",
            "building conda env envs/scanpy.yaml",
        ),
        (
            "Pulling singularity image docker://ubuntu:24.04.",
            "pulling image docker://ubuntu:24.04",
        ),
        ("Downloading and installing remote packages.", None),
    ],
)
def test_setup_step(line, step):
    """The setup spinner names what Snakemake is doing (#420)."""
    from omnibenchmark.cli.run import _setup_step

    assert _setup_step(line) == step


@pytest.mark.short
def test_without_code_trigger():
    triggers = ["--rerun-triggers", "mtime", "params", "input", "software-env"]
    assert _without_code_trigger(["--forceall"]) == ["--forceall"] + triggers
    for own in (["--rerun-triggers", "mtime"], ["--rerun-triggers=mtime"]):
        assert _without_code_trigger(own) == own
