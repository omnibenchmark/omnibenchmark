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

    def test_a_failing_rule_does_not_hide_the_others(self, tmp_path):
        bad = GOOD.replace("0.3.0", "0.8.0").replace(
            "software_environment: host", "software_environment: hots"
        ) + (
            "  - id: bad id\n    gather: {from: counts, group_by: dta}\n"
            "    modules:\n"
            "      - {id: g, software_environment: host, "
            "repository: {url: https://example.org/r, commit: abc}}\n"
            "    outputs:\n      - {id: all, path: all.json}\n"
        )
        _, result = _run(tmp_path, bad, "--format", "json")
        codes = [d["code"] for d in json.loads(result.output)["diagnostics"]]
        assert codes == ["invalid-id", "unknown-stage", "unknown-environment"]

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
        assert d["path"] == "stages[0].outputs[0].path"
        assert d["range"]["line"] == 13

    def test_logged_warning_keeps_its_line(self, tmp_path):
        legacy = GOOD.replace(
            "commit: abc}}",
            "commit: abc}, parameters: [{values: [--a, 1]}]}",
        )
        _, result = _run(tmp_path, legacy, "--format", "json")
        [d] = json.loads(result.output)["diagnostics"]
        assert d["severity"] == "warning"
        assert (
            d["message"] == "`values: [--a, 1]` is deprecated; write `{a: 1}` instead."
        )
        assert d["path"] == "stages[0].modules[0].parameters[0].values"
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


def _diagnostics(tmp_path, text, *args):
    _, result = _run(tmp_path, text, "--format", "json", *args)
    return result, json.loads(result.output)["diagnostics"]


TWO_STAGES = (
    GOOD
    + """\
  - id: m
    inputs: [counts, countz]
    modules:
      - {id: x, software_environment: hots, repository: {url: https://example.org/r, commit: abc}}
    outputs:
      - {id: res, path: r.json}
"""
)


@pytest.mark.short
class TestLocatedReferences:
    def test_unknown_input_underlines_the_id(self, tmp_path):
        _, diagnostics = _diagnostics(tmp_path, TWO_STAGES)
        d = next(d for d in diagnostics if d["code"] == "unknown-input")
        assert d["path"] == "stages[1].inputs[1]"
        assert d["range"] == {
            "line": 15,
            "column": 22,
            "end_line": 15,
            "end_column": 28,
        }
        assert d["suggestion"] == "counts"

    def test_fix_replaces_the_id_alone(self, tmp_path):
        bad = GOOD.replace("software_environment: host", 'software_environment: "hots"')
        _, result = _run(tmp_path, bad, "--format", "json")
        [d] = json.loads(result.output)["diagnostics"]
        assert d["fix"] == {
            "range": {"line": 11, "column": 40, "end_line": 11, "end_column": 44},
            "text": "host",
        }

    def test_fix_for_an_unknown_key_keeps_its_value(self, tmp_path):
        _, result = _run(
            tmp_path, GOOD.replace("{description: h}", "{descr: h}"), "--format", "json"
        )
        [d] = json.loads(result.output)["diagnostics"]
        assert d["range"]["end_column"] == 18
        assert d["fix"] == {
            "range": {"line": 7, "column": 10, "end_line": 7, "end_column": 15},
            "text": "description",
        }

    def test_fix_targets_the_field_not_an_equal_value_beside_it(self, tmp_path):
        bad = GOOD.replace("0.3.0", "0.8.0").replace("id: counts", "id: datas") + (
            "  - id: agg\n    gather: {from: datas, group_by: datas}\n"
            "    modules:\n"
            "      - {id: g, software_environment: host, "
            "repository: {url: https://example.org/r, commit: abc}}\n"
            "    outputs:\n      - {id: all, path: all.json}\n"
        )
        _, result = _run(tmp_path, bad, "--format", "json")
        [d] = json.loads(result.output)["diagnostics"]
        assert (d["code"], d["path"]) == (
            "unknown-stage",
            "stages[1].gather[0].group_by",
        )
        assert d["fix"]["range"]["column"] == 37

    @staticmethod
    def _group_by_list(listed, api="0.9.0"):
        """GOOD plus `method` and `norm` (siblings below `data`) and a gather."""
        module = (
            "software_environment: host, "
            "repository: {url: https://example.org/r, commit: abc}}\n"
        )
        good = GOOD.replace("0.3.0", api)
        if api == "0.9.0":
            # The form of 0.9.0; the older one is a deprecation warning there.
            good = good.replace("host: {description: h}", "host: []")
        return good + (
            "  - id: method\n    inputs: [counts]\n    modules:\n"
            f"      - {{id: m, {module}"
            "    outputs:\n      - {id: res, path: r.json}\n"
            "  - id: norm\n    inputs: [counts]\n    modules:\n"
            f"      - {{id: n, {module}"
            "    outputs:\n      - {id: normed, path: n.json}\n"
            f"  - id: agg\n    gather: {{from: res, group_by: {listed}}}\n"
            "    modules:\n"
            f"      - {{id: g, {module}"
            "    outputs:\n      - {id: all, path: all.json}\n"
        )

    def test_group_by_list_needs_api_0_9_0(self, tmp_path):
        bad = self._group_by_list("[data, method]", api="0.8.0")
        plan, result = _run(tmp_path, bad, "--format", "json")
        [d] = json.loads(result.output)["diagnostics"]
        assert (d["code"], d["path"]) == (
            "requires-api-version",
            "stages[3].gather[0].group_by",
        )
        line = bad.splitlines()[26]
        column = line.index("group_by") + 1
        assert d["range"] == {
            "line": 27,
            "column": column,
            "end_line": 27,
            "end_column": line.index("}") + 1,
        }
        _, result = _run(tmp_path, bad, "--format", "gcc")
        assert result.output.startswith(f"{plan}:27:{column}: error: ")

    def test_unknown_stage_in_a_group_by_list_underlines_that_entry(self, tmp_path):
        bad = self._group_by_list("[data, methd, nope]")
        plan, result = _run(tmp_path, bad, "--format", "json")
        typo, nope = json.loads(result.output)["diagnostics"]
        line = bad.splitlines()[26]
        column = line.index("methd") + 1
        entry = {"line": 27, "column": column, "end_line": 27, "end_column": column + 5}
        assert (typo["code"], typo["path"], typo["range"]) == (
            "unknown-stage",
            "stages[3].gather[0].group_by[1]",
            entry,
        )
        assert typo["fix"] == {"range": entry, "text": "method"}
        assert (nope["code"], nope["range"]["column"], nope["fix"]) == (
            "unknown-stage",
            line.index("nope") + 1,
            None,
        )
        _, result = _run(tmp_path, bad, "--format", "gcc")
        assert result.output.startswith(f"{plan}:27:{column}: error: ")

    def test_group_by_list_without_an_anchor_is_located(self, tmp_path):
        bad = self._group_by_list("[method, norm]")
        plan, result = _run(tmp_path, bad, "--format", "json")
        [d] = json.loads(result.output)["diagnostics"]
        assert "upstream of all the others" in d["message"]
        assert (d["code"], d["path"]) == (
            "invalid-value",
            "stages[3].gather[0].group_by",
        )
        column = bad.splitlines()[26].index("group_by") + 1
        assert (d["range"]["line"], d["range"]["column"]) == (27, column)
        _, result = _run(tmp_path, bad, "--format", "gcc")
        assert result.output.startswith(f"{plan}:27:{column}: error: ")

    def test_fix_targets_the_key_not_an_equal_value(self, tmp_path):
        bad = (
            GOOD.replace("0.3.0", "0.8.0")
            .replace("  - id: data\n", "  - id: data\n    provides: [kind]\n")
            .replace("commit: abc}}", "commit: abc}, provides: {knd: knd}}")
        )
        _, result = _run(tmp_path, bad, "--format", "json")
        [d] = json.loads(result.output)["diagnostics"]
        assert (d["code"], d["fix"]["text"]) == ("unknown-label", "kind")
        key_column = bad.splitlines()[11].index("knd: knd") + 1
        assert d["fix"]["range"]["column"] == key_column

    def test_equal_unknown_ids_each_get_their_own_position(self, tmp_path):
        bad = GOOD + (
            "  - id: m\n    inputs: [countz, countz]\n    modules:\n"
            "      - {id: x, software_environment: host, "
            "repository: {url: https://example.org/r, commit: abc}}\n"
            "    outputs:\n      - {id: res, path: r.json}\n"
        )
        _, result = _run(tmp_path, bad, "--format", "json")
        columns = [
            d["range"]["column"] for d in json.loads(result.output)["diagnostics"]
        ]
        assert columns == [14, 22]

    @pytest.mark.parametrize(
        "written",
        ["name: real\n        nam: old", "desc: a\n        descr: b"],
    )
    def test_no_fix_that_would_duplicate_a_key(self, tmp_path, written):
        bad = GOOD.replace(
            "      - {id: d, software_environment: host, "
            "repository: {url: https://example.org/r, commit: abc}}",
            f"      - id: d\n        {written}\n        software_environment: host\n"
            "        repository: {url: https://example.org/r, commit: abc}",
        )
        assert bad != GOOD
        _, result = _run(tmp_path, bad, "--format", "json")
        diagnostics = json.loads(result.output)["diagnostics"]
        assert diagnostics and all(d["suggestion"] for d in diagnostics)
        assert all(d["fix"] is None for d in diagnostics)

    def test_applying_every_fix_gives_a_valid_plan(self, tmp_path):
        bad = (
            GOOD.replace("0.3.0", "0.8.0")
            .replace("{description: h}", "{descr: h}")
            .replace("environment: host", 'environment: "hots"')
            + "  - id: m\n    inptus: [x]\n    inputs: [cuonts]\n    modules:\n"
            "      - {id: x, software_environment: host, "
            "repository: {url: https://example.org/r, commit: abc}}\n"
            "    outputs:\n      - {id: res, path: r.json}\n"
            "  - id: agg\n    gather: {from: res, group_by: dta}\n    modules:\n"
            "      - {id: g, software_environment: host, "
            "repository: {url: https://example.org/r, commit: abc}}\n"
            "    outputs:\n      - {id: all, path: all.json}\n"
        )
        plan, result = _run(tmp_path, bad, "--format", "json")
        fixes = [d["fix"] for d in json.loads(result.output)["diagnostics"] if d["fix"]]
        assert len(fixes) == 4
        lines = bad.split("\n")
        for fix in sorted(fixes, key=lambda f: -f["range"]["column"]):
            where = fix["range"]
            assert where["line"] == where["end_line"]
            line = lines[where["line"] - 1]
            lines[where["line"] - 1] = (
                line[: where["column"] - 1]
                + fix["text"]
                + line[where["end_column"] - 1 :]
            )
        _, fixed = _run(tmp_path, "\n".join(lines), "--format", "json")
        left = json.loads(fixed.output)["diagnostics"]
        assert [d["code"] for d in left] == ["unknown-key"]
        assert left[0]["path"] == "stages[1].inptus"

    def test_no_fix_when_the_suggestion_needs_quoting(self, tmp_path):
        bad = (
            TWO_STAGES.replace("0.3.0", "0.8.0")
            .replace("id: counts", 'id: "raw,data"')
            .replace("inputs: [counts, countz]", "inputs: [raw.data]")
        )
        _, result = _run(tmp_path, bad, "--format", "json")
        [d] = [
            d
            for d in json.loads(result.output)["diagnostics"]
            if d["code"] == "unknown-input"
        ]
        assert d["suggestion"] == "raw,data" and d["fix"] is None

    def test_missing_top_level_field_points_at_the_plan(self, tmp_path):
        _, result = _run(
            tmp_path, GOOD.replace("benchmarker: me\n", ""), "--format", "json"
        )
        [d] = json.loads(result.output)["diagnostics"]
        assert (d["code"], d["path"]) == ("missing-field", "benchmarker")
        assert d["range"]["line"] == 1

    def test_no_fix_without_a_suggestion(self, tmp_path):
        bad = GOOD.replace("software_environment: host", "software_environment: zzz")
        _, result = _run(tmp_path, bad, "--format", "json")
        [d] = json.loads(result.output)["diagnostics"]
        assert d["suggestion"] is None and d["fix"] is None

    def test_unknown_environment_underlines_the_value(self, tmp_path):
        _, diagnostics = _diagnostics(tmp_path, TWO_STAGES)
        d = next(d for d in diagnostics if d["code"] == "unknown-environment")
        assert d["path"] == "stages[1].modules[0].software_environment"
        assert d["range"]["line"] == 17
        assert d["range"]["end_column"] - d["range"]["column"] == len("hots")
        assert d["suggestion"] == "host"

    def test_benchmark_level_check_is_located(self, tmp_path):
        bad = GOOD.replace("  - id: data\n", "  - id: data 1\n")
        _, [d] = _diagnostics(tmp_path, bad)
        assert (d["code"], d["path"]) == ("invalid-id", "stages[0].id")
        assert d["range"]["line"] == 9

    def test_duplicate_stage_points_at_the_second(self, tmp_path):
        _, diagnostics = _diagnostics(tmp_path, GOOD + GOOD.split("stages:\n")[1])
        d = next(d for d in diagnostics if d["code"] == "duplicate-id")
        assert d["path"] == "stages[1].id"
        assert d["range"]["line"] == 14

    def test_environment_mapping_is_located_after_normalization(self, tmp_path):
        conda = GOOD.replace("software_backend: host", "software_backend: conda")
        _, [d] = _diagnostics(tmp_path, conda)
        assert d["code"] == "invalid-environment"
        assert d["path"] == "software_environments[0]"
        assert d["range"]["line"] == 7

    def test_strict_fails_on_warnings(self, tmp_path):
        legacy = GOOD.replace(
            "commit: abc}}", "commit: abc}, parameters: [{values: [--a, 1]}]}"
        )
        result, _ = _diagnostics(tmp_path, legacy)
        assert result.exit_code == 0
        result, _ = _diagnostics(tmp_path, legacy, "--strict")
        assert result.exit_code == 1

    def test_unknown_key_is_an_error(self, tmp_path):
        typo = GOOD.replace("    outputs:", "    inptus: [x]\n    outputs:")
        result, [d] = _diagnostics(tmp_path, typo)
        assert result.exit_code == 1
        assert (d["severity"], d["code"]) == ("error", "unknown-key")
        assert d["range"]["line"] == 12
        assert d["suggestion"] == "inputs"


MISSING_ENV = GOOD.replace("software_backend: host", "software_backend: conda").replace(
    "{description: h}", "{description: h, conda: envs/missing.yml}"
)


@pytest.mark.short
class TestCodeFilters:
    def test_missing_environment_file(self, tmp_path):
        result, [d] = _diagnostics(tmp_path, MISSING_ENV)
        assert result.exit_code == 1
        assert (d["code"], d["path"]) == (
            "missing-file",
            "software_environments[0].conda",
        )
        assert d["range"]["line"] == 7

    def test_ignore_skips_file_checks(self, tmp_path):
        result, diagnostics = _diagnostics(
            tmp_path, MISSING_ENV, "--ignore", "missing-file"
        )
        assert (result.exit_code, diagnostics) == (0, [])

    def test_codes_are_comma_separated_or_repeated(self, tmp_path):
        typo = MISSING_ENV.replace("    outputs:", "    inptus: [x]\n    outputs:")
        _, both = _diagnostics(tmp_path, typo, "--ignore", "missing-file,unknown-key")
        _, repeated = _diagnostics(
            tmp_path, typo, "--ignore", "missing-file", "--ignore", "unknown-key"
        )
        assert both == repeated == []

    def test_select_keeps_only_those_codes(self, tmp_path):
        typo = MISSING_ENV.replace("    outputs:", "    inptus: [x]\n    outputs:")
        result, [d] = _diagnostics(tmp_path, typo, "--select", "unknown-key")
        assert d["code"] == "unknown-key"
        assert result.exit_code == 1

    def test_type_errors_and_rule_errors_have_their_own_code(self, tmp_path):
        bad = GOOD.replace("commit: abc}}", "commit: abc}, name: [1]}").replace(
            "id: counts", "id: 1counts"
        )
        _, result = _run(tmp_path, bad, "--format", "json")
        codes = {d["path"]: d["code"] for d in json.loads(result.output)["diagnostics"]}
        assert codes == {
            "stages[0].modules[0].name": "invalid-type",
            "stages[0].outputs[0].id": "invalid-value",
        }

    def test_null_where_a_list_is_expected_is_a_type_error(self, tmp_path):
        _, result = _run(tmp_path, HEADER, "--format", "json")
        [d] = json.loads(result.output)["diagnostics"]
        assert (d["path"], d["code"]) == ("stages", "invalid-type")

    def test_a_key_that_only_resembles_a_field_gets_no_fix(self, tmp_path):
        bad = GOOD.replace('path: "{module.id}.json"}', "path: a.json, format: x}")
        _, result = _run(tmp_path, bad, "--format", "json")
        [d] = json.loads(result.output)["diagnostics"]
        assert d["message"] == "Unknown key 'format'; it is ignored."
        assert d["suggestion"] is None and d["fix"] is None

    @pytest.mark.parametrize(
        "good, malformed",
        [
            ("stages:\n", "stages: 5\nunused:\n"),
            ("  - id: data\n", "  - x\n  - id: data\n"),
            ("    modules:\n", "    modules: x\n    unused:\n"),
            (
                "      - {id: d,",
                "      - x\n      - {id: d, parameters: [x, {values: 3}],",
            ),
            ("    outputs:\n", "    inputs: 5\n    gather: {from: 5}\n    outputs:\n"),
            ("  host: {description: h}", "  host: [1]"),
            ("  host: {description: h}", "  x: 1"),
        ],
    )
    def test_a_value_of_the_wrong_shape_is_a_located_error(
        self, tmp_path, good, malformed
    ):
        assert good in GOOD
        _, result = _run(tmp_path, GOOD.replace(good, malformed), "--format", "json")
        diagnostics = json.loads(result.output)["diagnostics"]
        errors = [d for d in diagnostics if d["severity"] == "error"]
        assert errors and all(d["code"] != "internal" for d in errors)
        assert all(d["range"] for d in errors)

    def test_environment_named_like_a_field_is_not_an_unknown_key(self, tmp_path):
        bad = GOOD.replace(
            "  host: {description: h}",
            "  conda: {description: h}\n  r: {description: h}",
        )
        _, result = _run(tmp_path, bad, "--format", "json")
        codes = [d["code"] for d in json.loads(result.output)["diagnostics"]]
        assert codes == ["unknown-environment"]

    def test_x_keys_are_the_authors_own(self, tmp_path):
        own = GOOD.replace("stages:\n", "x-defaults: {a: 1}\nstages:\n")
        _, result = _run(tmp_path, own, "--format", "json")
        assert json.loads(result.output)["diagnostics"] == []

    def test_strict_does_not_say_passed(self, tmp_path, caplog):
        legacy = GOOD.replace(
            "commit: abc}}", "commit: abc}, parameters: [{values: [a]}]}"
        )
        with caplog.at_level("INFO"):
            _, result = _run(tmp_path, legacy, "--strict")
        assert result.exit_code == 1
        assert "validation passed" not in caplog.text
        assert "validation failed" in caplog.text

    def test_unknown_code_is_rejected(self, tmp_path):
        _, result = _run(tmp_path, GOOD, "--ignore", "missng-file")
        assert result.exit_code == 2
        assert "unknown code(s) missng-file" in result.output

    def test_typo_in_a_required_field_joins_its_error(self, tmp_path):
        typo = GOOD.replace("{id: d,", "{idd: d,")
        result, [d] = _diagnostics(tmp_path, typo)
        assert result.exit_code == 1
        assert d["code"] == "missing-field"
        assert d["message"].endswith("found 'idd' (perhaps a typo?)")
        assert (d["path"], d["suggestion"]) == ("stages[0].modules[0].idd", "id")

    def test_unknown_keys_on_a_plan_that_fails(self, tmp_path):
        bad = GOOD.replace('version: "1.0"\n', "").replace(
            "    outputs:", "    inptus: [x]\n    outputs:"
        )
        _, diagnostics = _diagnostics(tmp_path, bad)
        assert {d["code"] for d in diagnostics} == {"missing-field", "unknown-key"}

    def test_inconsistent_parameters_are_located(self, tmp_path):
        mixed = GOOD.replace(
            "commit: abc}}", "commit: abc}, parameters: [{a: 1}, {b: 2}]}"
        )
        _, [d] = _diagnostics(tmp_path, mixed)
        assert d["code"] == "inconsistent-parameters"
        assert d["path"] == "stages[0].modules[0].parameters"
        assert d["range"]["line"] == 11


@pytest.mark.short
class TestStdin:
    def _invoke(self, text, *args):
        return CliRunner().invoke(validate_plan, list(args), input=text)

    def test_names_the_given_path(self, tmp_path):
        plan = tmp_path / "unsaved.yaml"
        bad = GOOD.replace("commit: abc}}", "commit: abc}, name: [1]}")
        result = self._invoke(bad, "--format", "gcc", "--stdin-filename", str(plan))
        assert result.exit_code == 1
        assert result.output.startswith(f"{plan}:11:")
        assert not plan.exists()

    def test_files_resolve_next_to_the_path(self, tmp_path):
        (tmp_path / "envs").mkdir()
        (tmp_path / "envs" / "missing.yml").write_text("name: e\n")
        args = ("--format", "json", "--stdin-filename")
        found = self._invoke(MISSING_ENV, *args, str(tmp_path / "plan.yaml"))
        elsewhere = self._invoke(MISSING_ENV, *args, str(tmp_path / "sub" / "p.yaml"))
        assert json.loads(found.output)["diagnostics"] == []
        [d] = json.loads(elsewhere.output)["diagnostics"]
        assert d["code"] == "missing-file"

    def test_not_with_a_file_argument(self, tmp_path):
        result = self._invoke(GOOD, "x.yaml", "--stdin-filename", "y.yaml")
        assert result.exit_code == 2
        assert "not both" in result.output

    def test_file_argument_must_exist(self, tmp_path):
        result = self._invoke("", str(tmp_path / "nope.yaml"))
        assert result.exit_code == 2
        assert "does not exist" in result.output


@pytest.mark.short
@pytest.mark.short
def test_several_errors_print_one_per_line(tmp_path):
    from omnibenchmark.cli.formatting import pretty_print_parse_error
    from omnibenchmark.model import Benchmark
    from omnibenchmark.model.validation import BenchmarkParseError

    plan = tmp_path / "plan.yaml"
    plan.write_text(
        GOOD.replace("0.3.0", "0.8.0").replace("id: data", "id: bad id")
        + "  - id: other\n    over: nope\n    modules:\n"
        "      - {id: o, software_environment: host, "
        "repository: {url: https://example.org/r, commit: abc}}\n"
        "    outputs:\n      - {id: more, path: more.json}\n"
    )
    with pytest.raises(BenchmarkParseError) as info:
        Benchmark.from_yaml(plan)
    assert pretty_print_parse_error(info.value).splitlines() == [
        "2 errors",
        f"  {plan}:9:5: error: Stage id 'bad id' may only contain letters, "
        "digits and underscores.",
        f"  {plan}:15:11: error: Stage 'other': over 'nope' names no `foreach` "
        "capture; declared: none.",
    ]


@pytest.mark.short
def test_run_locates_reference_errors(tmp_path):
    from omnibenchmark.cli.formatting import format_diagnostics
    from omnibenchmark.model import Benchmark
    from omnibenchmark.model.validation import ValidationError

    plan = tmp_path / "plan.yaml"
    plan.write_text(GOOD.replace("environment: host", "environment: hots"))
    with pytest.raises(ValidationError) as info:
        Benchmark.from_yaml(plan)
    text = format_diagnostics(info.value.diagnostics)
    assert text.startswith("Software environment with id 'hots' is not declared.")
    assert text.endswith(f"\n  --> {plan}:11:39")


@pytest.mark.short
class TestUnreadable:
    def test_not_utf8(self, tmp_path):
        plan = tmp_path / "plan.yaml"
        plan.write_bytes(b"\xff\xfe\x00bad")
        result = CliRunner().invoke(validate_plan, [str(plan), "--format", "json"])
        [d] = json.loads(result.output)["diagnostics"]
        assert (d["code"], result.exit_code) == ("io", 1)

    def test_not_utf8_on_stdin(self, tmp_path):
        result = CliRunner().invoke(
            validate_plan,
            ["--format", "json", "--stdin-filename", str(tmp_path / "plan.yaml")],
            input=b"\xff\xfe\x00bad",
        )
        [d] = json.loads(result.output)["diagnostics"]
        assert d["code"] == "io"

    def test_directory(self, tmp_path):
        plan = tmp_path / "plan.yaml"
        plan.mkdir()
        result = CliRunner().invoke(validate_plan, [str(plan), "--format", "json"])
        [d] = json.loads(result.output)["diagnostics"]
        assert d["code"] == "io"


def test_plan_warnings_print_as_warn_lines(capsys, monkeypatch):
    import warnings

    from omnibenchmark.cli.formatting import show_plan_warnings
    from omnibenchmark.model.diagnostics import Finding, PlanWarning, Span

    shown = []
    monkeypatch.setattr(warnings, "showwarning", lambda *args, **kw: shown.append(args))
    show_plan_warnings()
    show_plan_warnings()
    located = Finding("old form", "version")
    located.span = Span(3)
    warnings.showwarning("about the plan", PlanWarning, "f.py", 1)
    warnings.showwarning(FutureWarning(located), FutureWarning, "f.py", 1)
    warnings.showwarning("other", UserWarning, "f.py", 1)
    err = capsys.readouterr().err
    assert "WARN: about the plan" in err
    assert "WARN: line 3: old form" in err
    assert [args[0] for args in shown] == ["other"]


GATED = (
    HEADER.replace("0.3.0", "0.7.0")
    + """\
  - id: data
    provides: [size]
    modules:
      - {id: d, software_environment: host, repository: {url: https://example.org/r, commit: abc}, provides: {size: small}}
      - {id: e, software_environment: host, repository: {url: https://example.org/r, commit: abc}, provides: {size: big}}
    outputs:
      - {id: counts, path: "{module.id}.json"}
  - id: m
    inputs: [counts]
    modules:
      - {id: x, software_environment: host, repository: {url: https://example.org/r, commit: abc}, requires: {size: small}, exclude: [e]}
    outputs:
      - {id: res, path: "{module.id}.json"}
"""
)


@pytest.mark.short
class TestIdsThatUsedToPassSilently:
    def test_the_plan_they_are_cut_from_is_clean(self, tmp_path):
        result, diagnostics = _diagnostics(tmp_path, GATED)
        assert result.exit_code == 0 and diagnostics == []

    def test_requires_on_a_label_no_stage_provides(self, tmp_path):
        bad = GATED.replace("requires: {size: small}", "requires: {sise: small}")
        result, [d] = _diagnostics(tmp_path, bad)
        assert result.exit_code == 1
        assert d["code"] == "unknown-label" and d["suggestion"] == "size"
        assert (
            bad.splitlines()[d["range"]["line"] - 1][
                d["range"]["column"] - 1 : d["range"]["end_column"] - 1
            ]
            == "sise"
        )

    @pytest.mark.parametrize("label", ["name", "dataset"])
    def test_requires_may_name_a_builtin(self, tmp_path, label):
        ok = GATED.replace("requires: {size: small}", f"requires: {{{label}: d}}")
        result, diagnostics = _diagnostics(tmp_path, ok)
        assert result.exit_code == 0 and diagnostics == []

    def test_requires_on_a_stage_no_gather_groups_by(self, tmp_path):
        bad = GATED.replace("requires: {size: small}", "requires: {data: d}")
        result, [d] = _diagnostics(tmp_path, bad)
        assert result.exit_code == 1
        assert d["code"] == "unknown-label" and d["suggestion"] is None
        assert "only below a gather with `group_by: data`" in d["message"]

    def test_requires_may_name_the_stage_a_gather_groups_by(self, tmp_path):
        ok = (
            GATED.replace("0.7.0", "0.8.0")
            + """\
  - id: summary
    gather: [{from: res, group_by: data}]
    modules:
      - {id: s, software_environment: host, repository: {url: https://example.org/r, commit: abc}}
    outputs:
      - {id: table, path: "{module.id}.json"}
  - id: plot
    inputs: [table]
    modules:
      - {id: p, software_environment: host, repository: {url: https://example.org/r, commit: abc}, requires: {data: d}}
    outputs:
      - {id: fig, path: "{module.id}.json"}
"""
        )
        result, diagnostics = _diagnostics(tmp_path, ok)
        assert result.exit_code == 0, diagnostics
        assert diagnostics == []

    def test_exclude_naming_no_module_is_a_warning(self, tmp_path):
        bad = GATED.replace("exclude: [e]", "exclude: [ee, data]")
        result, diagnostics = _diagnostics(tmp_path, bad)
        assert result.exit_code == 0
        typo, stage = diagnostics
        assert {d["severity"] for d in diagnostics} == {"warning"}
        assert {d["code"] for d in diagnostics} == {"unknown-module"}
        assert typo["suggestion"] == "e" and "'data' is a stage" in stage["message"]
        result, _ = _diagnostics(tmp_path, bad, "--strict")
        assert result.exit_code == 1

    def test_two_modules_with_one_id_in_a_stage(self, tmp_path):
        bad = GATED.replace("{id: e,", "{id: d,")
        result, diagnostics = _diagnostics(tmp_path, bad)
        assert result.exit_code == 1
        [d] = [d for d in diagnostics if d["code"] == "duplicate-id"]
        assert "used twice in stage 'data'" in d["message"]
        assert "under one module's `parameters`" in d["message"]
        assert d["path"] == "stages[0].modules[1].id"

    def test_one_module_id_in_two_stages_is_allowed(self, tmp_path):
        """In use: a method and the data stage that ships with it."""
        ok = GATED.replace("{id: x,", "{id: d,")
        result, diagnostics = _diagnostics(tmp_path, ok)
        assert [d for d in diagnostics if d["code"] == "duplicate-id"] == []

    def test_a_gather_is_not_told_to_use_the_id_it_already_names(self, tmp_path):
        """With a stage id used twice, the output a gather names is its own."""
        stage = """\
  - id: report
    gather: [{from: counts, group_by: data}]
    modules:
      - {id: %s, software_environment: host, repository: {url: https://example.org/r, commit: abc}}
    outputs:
      - {id: summary, path: "{module.id}.json"}
"""
        plan = GOOD.replace("0.3.0", "0.8.0") + stage % "r"
        result, diagnostics = _diagnostics(tmp_path, plan)
        assert result.exit_code == 0, diagnostics
        twice = plan.replace("id: summary", "id: counts").replace(
            "  - id: report", "  - id: data"
        )
        _, diagnostics = _diagnostics(tmp_path, twice)
        assert any(d["code"] == "duplicate-id" for d in diagnostics)
        for d in diagnostics:
            assert "perhaps you meant 'counts'" not in d["message"]
