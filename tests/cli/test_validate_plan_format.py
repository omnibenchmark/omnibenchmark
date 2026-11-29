"""`ob validate plan --format text|gcc|json`."""

import json

import pytest
from click.testing import CliRunner

from omnibenchmark.cli.validate import validate_plan

HEADER = """\
id: t
version: "1.0"
benchmarker: me
api_version: "0.3.0"
software_backend: host
software_environments:
  host: {description: h}
stages:
"""

GOOD = (
    HEADER
    + """\
  - id: data
    modules:
      - {id: d, software_environment: host, repository: {url: https://example.org/r, commit: abc}}
    outputs:
      - {id: counts, path: "{module.id}.json"}
"""
)


def _run(tmp_path, text, *args):
    plan = tmp_path / "plan.yaml"
    plan.write_text(text)
    result = CliRunner().invoke(validate_plan, [str(plan), *args])
    return plan, result


@pytest.mark.short
class TestJson:
    def test_valid_plan_has_no_diagnostics(self, tmp_path):
        _, result = _run(tmp_path, GOOD, "--format", "json")
        assert result.exit_code == 0
        assert json.loads(result.output) == {"version": 1, "diagnostics": []}

    def test_error_with_range(self, tmp_path):
        bad = GOOD.replace("commit: abc}}", "commit: abc}, name: [1]}")
        plan, result = _run(tmp_path, bad, "--format", "json")
        assert result.exit_code == 1
        [d] = json.loads(result.output)["diagnostics"]
        assert d["severity"] == "error"
        assert d["path"] == "stages[0].modules[0].name"
        assert d["file"] == str(plan)
        assert d["range"]["line"] == 11

    def test_each_structural_error_is_separate(self, tmp_path):
        bad = (
            GOOD.replace("software_environment: host", "software_environment: hots")
            + """\
  - id: m
    inputs: [countz]
    modules:
      - {id: x, software_environment: host, repository: {url: https://example.org/r, commit: abc}}
    outputs:
      - {id: res, path: r.json}
"""
        )
        _, result = _run(tmp_path, bad, "--format", "json")
        assert result.exit_code == 1
        messages = [d["message"] for d in json.loads(result.output)["diagnostics"]]
        assert len(messages) == 2
        assert any("perhaps you meant 'counts'" in m for m in messages)
        assert any("'hots' is not declared" in m for m in messages)

    def test_warnings_are_diagnostics_not_output(self, tmp_path):
        # {dataset} is deprecated from api 0.5.0.
        deprecated = GOOD.replace("{module.id}.json", "{dataset}.json").replace(
            '"0.3.0"', '"0.5.0"'
        )
        _, result = _run(tmp_path, deprecated, "--format", "json")
        assert result.exit_code == 0
        [d] = json.loads(result.output)["diagnostics"]
        assert (d["severity"], d["code"]) == ("warning", "deprecated")
        assert "{dataset}" in d["message"]

    def test_logged_warning_keeps_its_line(self, tmp_path):
        legacy = GOOD.replace(
            "commit: abc}}",
            "commit: abc}, parameters: [{values: [--a, 1]}]}",
        )
        _, result = _run(tmp_path, legacy, "--format", "json")
        [d] = json.loads(result.output)["diagnostics"]
        assert d["severity"] == "warning"
        assert d["message"].startswith("Use dict format instead")
        assert d["range"]["line"] == 11


@pytest.mark.short
class TestGcc:
    def test_yaml_syntax_error(self, tmp_path):
        plan, result = _run(tmp_path, "a:\n  - x\n  b: 1\n", "--format", "gcc")
        assert result.exit_code == 1
        assert result.output.startswith(f"{plan}:3:3: error: YAML syntax error")

    def test_one_line_per_diagnostic(self, tmp_path):
        bad = GOOD.replace('version: "1.0"\n', "").replace("benchmarker: me\n", "")
        plan, result = _run(tmp_path, bad, "--format", "gcc")
        lines = result.output.splitlines()
        assert len(lines) == 2
        assert all(line.startswith(f"{plan}:1:1: error: Missing") for line in lines)


@pytest.mark.short
def test_text_format_reports_location(tmp_path, caplog):
    bad = GOOD.replace("commit: abc}}", "commit: abc}, name: [1]}")
    plan, result = _run(tmp_path, bad)
    assert result.exit_code == 1
    assert f"Error: {plan}:11: " in caplog.text
