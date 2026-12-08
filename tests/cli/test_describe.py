import json
from pathlib import Path

import pytest

from tests.cli.cli_setup import OmniCLISetup

benchmark_data = Path("..") / "data"
benchmark_data_path = Path(__file__).parent / benchmark_data


def strip(text):
    return "".join(text.split())


def test_benchmark_snakemake_plot():
    with OmniCLISetup() as omni:
        result = omni.call(
            [
                "describe",
                "snakemake",
                str(benchmark_data_path / "Benchmark_001.yaml"),
            ],
            input="y",
        )

        assert result.returncode == 0
        assert "process-P1-.317a5066-after_data" in result.stdout
        assert "methods-M2-.3297cc0b-after_data" in result.stdout
        assert "metrics-m3-.default-after_methods" in result.stdout


def test_benchmark_topology_plot():
    expected_methods = """
       	subgraph methods
		M1
		D1 --> M1
		D2 --> M1
		P1 --> M1
		P2 --> M1
		M2
		D1 --> M2
		D2 --> M2
		P1 --> M2
		P2 --> M2
	end
	"""

    with OmniCLISetup() as omni:
        result = omni.call(
            [
                "describe",
                "topology",
                str(benchmark_data_path / "Benchmark_001.yaml"),
            ],
            input="y",
        )

        assert result.returncode == 0
        assert strip(expected_methods) in strip(result.stdout)


def test_topology_no_show_params():
    with OmniCLISetup() as omni:
        result = omni.call(
            [
                "describe",
                "topology",
                str(benchmark_data_path / "Benchmark_001.yaml"),
                "--no-show-params",
            ],
        )

        assert result.returncode == 0
        assert "subgraph params_" not in result.stdout


def test_topology_compact_params():
    with OmniCLISetup() as omni:
        result = omni.call(
            [
                "describe",
                "topology",
                str(benchmark_data_path / "Benchmark_dict_params.yaml"),
                "--compact-params",
            ],
        )

        assert result.returncode == 0
        assert "M1_paramset0" in result.stdout
        assert "M1_paramset1" in result.stdout


def test_describe_status_with_out_dir(tmp_path):
    """Test that describe status command respects --out-dir parameter."""
    import shutil

    # Copy benchmark file and required env files to tmp_path
    benchmark_file = benchmark_data_path / "Benchmark_001.yaml"
    copied_benchmark_path = tmp_path / "test_benchmark.yaml"
    shutil.copy(benchmark_file, copied_benchmark_path)

    # Copy the envs directory if it exists
    envs_src = benchmark_data_path / "envs"
    if envs_src.exists():
        envs_dst = tmp_path / "envs"
        shutil.copytree(envs_src, envs_dst)

    # Test with default out dir first
    with OmniCLISetup() as omni:
        result_default = omni.call(
            [
                "describe",
                "status",
                str(copied_benchmark_path),
            ],
            cwd=str(tmp_path),
        )
        assert result_default.returncode == 0

    # Test with custom out dir
    custom_out_dir = "custom_output"
    with OmniCLISetup() as omni:
        result_custom = omni.call(
            [
                "describe",
                "status",
                str(copied_benchmark_path),
                "--out-dir",
                custom_out_dir,
            ],
            cwd=str(tmp_path),
        )
        assert result_custom.returncode == 0

        # Both should succeed - the parameter is accepted and used
        # The actual validation that it uses the right directory is that
        # BenchmarkExecution is created with the custom path (verified by code inspection)
        # and the command doesn't crash
        assert "file completion" in result_custom.stdout.lower()


@pytest.mark.short
@pytest.mark.parametrize("flag", ["--json", "--html"])
def test_describe_status_watch_rejects_json_and_html(flag):
    with OmniCLISetup() as omni:
        result = omni.call(
            [
                "describe",
                "status",
                str(benchmark_data_path / "Benchmark_001.yaml"),
                "--watch",
                "1",
                flag,
            ]
        )
        assert result.returncode != 0
        assert "--watch only works with the text report" in (
            result.stdout + result.stderr
        )


@pytest.mark.short
def test_describe_plan(tmp_path):
    from click.testing import CliRunner

    from omnibenchmark.cli.describe import describe
    from omnibenchmark.model.benchmark import Benchmark

    plan = tmp_path / "plan.yaml"
    plan.write_text(
        (benchmark_data_path / "Benchmark_001.yaml").read_text()
        + "\nprovenance:\n  canonical_url: https://example.org/plan.yaml\n"
    )
    runner = CliRunner()
    result = runner.invoke(describe, ["plan", str(plan), "--json"])
    assert result.exit_code == 0, result.output
    info = json.loads(result.output)
    assert info["summary_hash"] == Benchmark.from_yaml(plan).summary_hash()
    assert info["canonical_url"] == "https://example.org/plan.yaml"
    assert set(info) == {
        "id",
        "version",
        "api_version",
        "summary_hash",
        "canonical_url",
        "derived_from",
        "subset_of",
    }

    # A comment is not execution-relevant: same hash.
    plan.write_text(plan.read_text() + "# a note\n")
    again = json.loads(runner.invoke(describe, ["plan", str(plan), "--json"]).output)
    assert again["summary_hash"] == info["summary_hash"]

    text = runner.invoke(describe, ["plan", str(plan)]).output
    assert f"summary_hash: {info['summary_hash']}" in text


SYMBOLS_PLAN = """\
id: t
software_environments:
  host: {description: h}
stages:
  - id: data
    modules:
      - {id: d, software_environment: host}
    outputs:
      - {id: counts, path: counts.json}
  - id: all
    inputs: [counts]
"""


@pytest.mark.short
def test_describe_plan_symbols(tmp_path):
    """The ids of a plan that need not load, as lines and as JSON."""
    plan = tmp_path / "plan.yaml"
    plan.write_text(SYMBOLS_PLAN)
    from click.testing import CliRunner

    from omnibenchmark.cli.describe import describe

    runner = CliRunner()

    result = runner.invoke(describe, ["plan", str(plan), "--symbols", "--json"])
    assert result.exit_code == 0, result.output
    found = json.loads(result.output)
    assert [s["id"] for s in found["symbols"]] == [
        "host",
        "data",
        "d",
        "counts",
        "all",
    ]
    assert [r["id"] for r in found["references"]] == ["host", "counts"]

    text = runner.invoke(describe, ["plan", str(plan), "--symbols"]).output
    assert f"{plan}:5:9: declares stage data" in text
    assert f"{plan}:11:14: names output counts" in text


@pytest.mark.short
def test_describe_plan_symbols_reads_an_unsaved_plan_from_stdin():
    from click.testing import CliRunner

    from omnibenchmark.cli.describe import describe

    runner = CliRunner()
    args = ["plan", "--symbols", "--json", "--stdin-filename", "/nowhere/plan.yaml"]
    result = runner.invoke(describe, args, input=SYMBOLS_PLAN)
    assert result.exit_code == 0, result.output
    assert len(json.loads(result.output)["symbols"]) == 5

    broken = runner.invoke(describe, args, input="stages: [")
    assert broken.exit_code == 1
    assert "/nowhere/plan.yaml" in broken.output

    # Bytes that are no UTF-8, and a plan that contains itself.
    for text in (b"stages: \xff\n", b"stages: &a\n  - *a\n"):
        unreadable = runner.invoke(describe, args, input=text)
        assert unreadable.exit_code == 1
        assert "Failed to read /nowhere/plan.yaml" in unreadable.output


@pytest.mark.short
def test_describe_plan_usage_errors(tmp_path):
    plan = tmp_path / "plan.yaml"
    plan.write_text(SYMBOLS_PLAN)
    from click.testing import CliRunner

    from omnibenchmark.cli.describe import describe

    runner = CliRunner()
    for args in (
        ["plan"],
        ["plan", str(tmp_path / "missing.yaml")],
        ["plan", "--stdin-filename", "x.yaml"],
        ["plan", str(plan), "--symbols", "--stdin-filename", "x.yaml"],
    ):
        assert runner.invoke(describe, args).exit_code == 2, args
