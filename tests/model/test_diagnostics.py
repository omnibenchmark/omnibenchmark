"""Diagnostics and source locations for plan files."""

import re
from pathlib import Path

import pytest
import yaml

import omnibenchmark

from omnibenchmark.model._unknown_keys import unknown_keys
from omnibenchmark.model.benchmark import Benchmark
from omnibenchmark.model.diagnostics import (
    CODES,
    Diagnostic,
    Severity,
    Span,
    from_yaml_error,
    load_yaml_with_source_map,
    loc_to_path,
    parent_path,
)
from omnibenchmark.model.validation import BenchmarkParseError

PLAN = """\
id: t
version: "1.0"
benchmarker: me
api_version: "0.3.0"
software_backend: host
software_environments:
  host: {description: h}
stages:
  - id: data
    modules:
      - {id: d, software_environment: host, repository: {url: https://example.org/r, commit: abc}}
      - id: e
        software_environment: host
        repository:
          url: https://example.org/r
          commit: abc
    outputs:
      - {id: counts, path: "{module.id}.json"}
"""


@pytest.mark.short
class TestPaths:
    def test_loc_to_path(self):
        assert (
            loc_to_path(("stages", 2, "modules", 0, "id")) == "stages[2].modules[0].id"
        )
        assert loc_to_path(()) == ""

    def test_parent_path(self):
        assert parent_path("stages[2].modules[0].id") == "stages[2].modules[0]"
        assert parent_path("stages[2].modules[0]") == "stages[2].modules"
        assert parent_path("stages") == ""
        assert parent_path("") is None


@pytest.mark.short
class TestSourceMap:
    def test_flow_entry_is_on_its_own_line(self):
        # The old loader reported a one-line flow entry on the next line.
        _, source_map = load_yaml_with_source_map(PLAN)
        assert source_map.get("stages[0].modules[0]") == Span(11, 9, 11, 99)
        assert source_map.get("stages[0].modules[1]").line == 12

    def test_mapping_entry_spans_key_to_value(self):
        _, source_map = load_yaml_with_source_map(PLAN)
        span = source_map.get("stages[0].modules[1].software_environment")
        assert span == Span(13, 9, 13, 35)

    def test_block_collection_ends_at_its_last_value(self):
        _, source_map = load_yaml_with_source_map(PLAN)
        span = source_map.get("stages[0].modules[1].repository")
        assert (span.line, span.end_line, span.end_column) == (14, 16, 22)

    def test_lookup_falls_back_to_the_enclosing_path(self):
        _, source_map = load_yaml_with_source_map(PLAN)
        matched, span = source_map.lookup("stages[0].modules[1].name")
        assert matched == "stages[0].modules[1]"
        assert span.line == 12

    def test_line_map_keeps_start_lines(self):
        _, source_map = load_yaml_with_source_map(PLAN)
        assert source_map.line_map()["stages[0]"] == 9

    def test_data_matches_safe_load(self):
        data, _ = load_yaml_with_source_map(PLAN)
        assert data == yaml.safe_load(PLAN)


@pytest.mark.short
class TestYamlSyntax:
    def test_syntax_error_has_position_and_file_name(self, tmp_path):
        plan = tmp_path / "plan.yaml"
        with pytest.raises(yaml.YAMLError) as info:
            load_yaml_with_source_map("a:\n  - x\n  b: 1\n", name=str(plan))
        assert str(plan) in str(info.value)
        diagnostic = from_yaml_error(info.value, plan)
        assert diagnostic.code == "yaml-syntax"
        assert diagnostic.span == Span(3, 3)


@pytest.mark.short
class TestFromYamlDiagnostics:
    def test_string_content_is_located(self):
        # Content strings (unsaved editor buffers) are tracked like files.
        bad = PLAN.replace("commit: abc}}", "commit: abc}, name: [1]}")
        with pytest.raises(BenchmarkParseError) as info:
            Benchmark.from_yaml(bad)
        [diagnostic] = info.value.to_diagnostics()
        assert diagnostic.path == "stages[0].modules[0].name"
        assert diagnostic.span is not None and diagnostic.span.line == 11
        assert info.value.line_number == 11

    def test_missing_field_points_at_the_mapping_that_lacks_it(self):
        bad = PLAN.replace("      - id: e\n", "      - name: e\n")
        with pytest.raises(BenchmarkParseError) as info:
            Benchmark.from_yaml(bad)
        [diagnostic] = info.value.to_diagnostics()
        assert diagnostic.code == "missing-field"
        assert diagnostic.message == "Missing required field: 'id'"
        assert diagnostic.path == "stages[0].modules[1].id"
        assert diagnostic.span.line == 12

    def test_one_diagnostic_per_pydantic_error(self):
        bad = PLAN.replace('version: "1.0"\n', "").replace("benchmarker: me\n", "")
        with pytest.raises(BenchmarkParseError) as info:
            Benchmark.from_yaml(bad)
        paths = {d.path for d in info.value.to_diagnostics()}
        assert paths == {"version", "benchmarker"}

    def test_null_stage_error_carries_its_span(self):
        bad = PLAN.split("stages:")[0] + "stages:\n  -\n"
        with pytest.raises(BenchmarkParseError) as info:
            Benchmark.from_yaml(bad)
        [diagnostic] = info.value.to_diagnostics()
        assert diagnostic.path == "stages[0]"


@pytest.mark.short
class TestDiagnostic:
    def test_gcc_line(self, tmp_path):
        d = Diagnostic(
            Severity.ERROR, "bad\n  thing", file=tmp_path / "p.yaml", span=Span(3, 5)
        )
        assert d.format_gcc() == f"{tmp_path / 'p.yaml'}:3:5: error: bad thing"

    def test_gcc_without_location_points_at_the_start(self):
        d = Diagnostic(Severity.WARNING, "w")
        assert d.format_gcc() == "<plan>:1:1: warning: w"

    def test_to_dict(self):
        d = Diagnostic(Severity.ERROR, "m", code="c", path="p", span=Span(1, 2, 1, 4))
        assert d.to_dict() == {
            "severity": "error",
            "code": "c",
            "message": "m",
            "path": "p",
            "file": None,
            "range": {"line": 1, "column": 2, "end_line": 1, "end_column": 4},
            "suggestion": None,
            "fix": None,
        }


@pytest.mark.short
class TestFind:
    def test_scalar_below_path(self):
        _, source_map = load_yaml_with_source_map("a:\n  b: [x, y]\nc: y\n")
        assert source_map.find("a", "y") == ("a.b[1]", Span(2, 10, 2, 11))

    def test_key_when_no_scalar_matches(self):
        _, source_map = load_yaml_with_source_map("envs:\n  py: {conda: e.yml}\n")
        path, span = source_map.find("envs", "py")
        assert path == "envs.py" and span.line == 2

    def test_falls_back_to_path(self):
        _, source_map = load_yaml_with_source_map("a:\n  b: 1\n")
        assert source_map.find("a.b", "zzz")[0] == "a.b"

    def test_alias(self):
        _, source_map = load_yaml_with_source_map("envs:\n  py: {conda: e.yml}\n")
        aliased = source_map.with_aliases({"envs[0]": "envs.py"})
        assert aliased.get("envs[0].conda") == source_map.get("envs.py.conda")
        assert "envs[0]" not in source_map

    def test_ending_keeps_only_paths_that_hold_the_token(self):
        _, source_map = load_yaml_with_source_map(
            "note: a/b\nstages:\n  - outputs: [{path: x}]\n  - outputs: [{path: a/b}]\n"
        )
        assert source_map.ending("outputs[0].path", "a/b") == [
            ("stages[1].outputs[0].path", Span(4, 22, 4, 25))
        ]
        assert len(source_map.ending("outputs[0].path")) == 2

    def test_exact_is_the_key_alone(self):
        _, source_map = load_yaml_with_source_map("envs:\n  py: {conda: e.yml}\n")
        assert source_map.exact("envs", "py") == ("envs.py", Span(2, 3, 2, 5))
        assert source_map.exact("envs", "zzz") is None

    def test_around_drops_quotes(self):
        assert Span(1, 4, 1, 9).around("abc") == Span(1, 5, 1, 8)
        assert Span(1, 4, 1, 7).around("abc") == Span(1, 4, 1, 7)
        assert Span(1, 4, 1, 12).around("abc") is None
        assert Span(1, 4, 2, 7).around("abc") is None

    def test_nth_occurrence(self):
        _, source_map = load_yaml_with_source_map("a: [x, y, x]\n")
        assert source_map.find("", "x", nth=1)[0] == "a[2]"
        assert source_map.find("", "x", nth=2)[0] == ""


@pytest.mark.short
class TestUnknownKeys:
    def _findings(self, text):
        _, source_map = Benchmark.from_yaml_with_source_map(text)
        return unknown_keys(Benchmark, source_map)

    def test_misspelled_key_with_suggestion(self):
        [finding] = self._findings(
            PLAN.replace("    outputs:", "    inptus: [x]\n    outputs:")
        )
        assert finding.path == "stages[0].inptus"
        assert (finding.code, finding.suggestion) == ("unknown-key", "inputs")
        assert finding.edit == Span(17, 5, 17, 11)

    def test_parameters_take_any_key(self):
        free = PLAN.replace("commit: abc}}", "commit: abc}, parameters: [{k: 1}]}")
        assert self._findings(free) == []

    def test_plan_that_does_not_validate(self):
        bad = PLAN.replace('version: "1.0"\n', 'verison: "1.0"\n')
        _, source_map = load_yaml_with_source_map(bad)
        [finding] = unknown_keys(Benchmark, source_map)
        assert (finding.path, finding.suggestion) == ("verison", "version")

    def test_single_mapping_for_a_list_of_models(self):
        _, source_map = load_yaml_with_source_map(
            PLAN + "  - id: g\n    gather: {from: counts, grup_by: data}\n"
        )
        [finding] = unknown_keys(Benchmark, source_map)
        assert finding.path == "stages[1].gather.grup_by"

    def test_environment_mapping_is_checked_after_normalization(self):
        [finding] = self._findings(PLAN.replace("{description: h}", "{descr: h}"))
        assert finding.path == "software_environments[0].descr"


def test_every_code_is_documented():
    source = Path(omnibenchmark.__file__).parent
    used = {
        code
        for path in source.rglob("*.py")
        for code in re.findall(r'code="([a-z-]+)"', path.read_text())
    }
    assert used <= CODES.keys()


@pytest.mark.short
def test_warnings_from_the_model_carry_their_span():
    from omnibenchmark.model.diagnostics import warning_finding

    slashes = PLAN.replace('"{module.id}.json"', "a/b.json") + (
        "  - id: other\n    modules:\n"
        "      - {id: o, software_environment: host, "
        "repository: {url: https://example.org/r, commit: abc}}\n"
        "    outputs:\n      - {id: more, path: a/b.json}\n"
    )
    with pytest.warns(FutureWarning, match="contains '/'") as caught:
        Benchmark.from_yaml(slashes)
    findings = [warning_finding(w) for w in caught]
    assert [f.path for f in findings] == [
        "stages[0].outputs[0].path",
        "stages[1].outputs[0].path",
    ]
    assert [f.span.line for f in findings] == [18, 23]
    assert "(line" not in str(findings[0])


@pytest.mark.short
def test_a_warning_is_not_located_at_an_equal_value_elsewhere():
    from omnibenchmark.model.diagnostics import warning_finding

    plan = PLAN.replace("benchmarker: me", "benchmarker: a/b.json").replace(
        '"{module.id}.json"', "a/b.json"
    )
    with pytest.warns(FutureWarning, match="contains '/'") as caught:
        Benchmark.from_yaml(plan)
    [finding] = [warning_finding(w) for w in caught]
    assert (finding.path, finding.span.line) == ("stages[0].outputs[0].path", 18)
