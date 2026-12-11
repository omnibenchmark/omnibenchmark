"""`ob validate module`: located findings for omnibenchmark.yaml."""

import json

import pytest
from click.testing import CliRunner

from omnibenchmark.cli.validate import validate_module

CITATION = """\
cff-version: 1.2.0
message: Cite this.
title: Mod
authors:
  - family-names: Doe
    given-names: Jo
license: MIT
"""


def _module(tmp_path, config, scripts=("run.py",), complete=True):
    module = tmp_path / "mod"
    module.mkdir()
    if config is not None:
        (module / "omnibenchmark.yaml").write_text(config)
    for script in scripts:
        (module / script).write_text("")
    if complete:
        (module / "CITATION.cff").write_text(CITATION)
        (module / "LICENSE").write_text("MIT License\n\nPermission is hereby granted")
    return module


def _json(module, *args):
    result = CliRunner().invoke(
        validate_module, [str(module), "--format", "json", *args]
    )
    return result, json.loads(result.output)["diagnostics"]


@pytest.mark.short
def test_a_good_module_is_clean_in_every_format(tmp_path):
    module = _module(tmp_path, "entrypoints:\n  default: run.py\n")
    result, diagnostics = _json(module)
    assert result.exit_code == 0 and diagnostics == []
    result = CliRunner().invoke(validate_module, [str(module), "--format", "gcc"])
    assert result.exit_code == 0 and result.output == ""


@pytest.mark.short
def test_keys_that_yaml_does_not_read_as_strings_are_left_alone(tmp_path):
    module = _module(tmp_path, "entrypoints:\n  default: run.py\non: push\n123: a\n")
    result, diagnostics = _json(module)
    assert result.exit_code == 0 and diagnostics == []


@pytest.mark.short
def test_a_misspelled_key_is_an_error_with_a_fix(tmp_path):
    module = _module(tmp_path, "entrypoint:\n  default: run.py\n")
    result, [d] = _json(module)
    assert result.exit_code == 1
    assert d["severity"] == "error" and d["code"] == "missing-field"
    assert d["file"] == str(module / "omnibenchmark.yaml")
    assert d["range"] == {"line": 1, "column": 1, "end_line": 1, "end_column": 11}
    assert d["fix"]["text"] == "entrypoints"


@pytest.mark.short
def test_a_script_that_is_not_in_the_module_is_located(tmp_path):
    module = _module(tmp_path, "entrypoints:\n  default: run.py\n  pca: denet pca.py\n")
    result, [d] = _json(module)
    assert result.exit_code == 1
    assert d["code"] == "missing-file"
    assert "'pca.py'" in d["message"]
    assert d["range"]["line"] == 3


@pytest.mark.short
def test_gcc_lines_name_file_line_and_column(tmp_path):
    module = _module(tmp_path, "entrypoints:\n  default: 3\n")
    result = CliRunner().invoke(validate_module, [str(module), "--format", "gcc"])
    assert result.exit_code == 1
    assert result.output.startswith(f"{module / 'omnibenchmark.yaml'}:2:3: error: ")


@pytest.mark.short
def test_metadata_findings_are_warnings_unless_strict(tmp_path):
    module = _module(tmp_path, "entrypoints:\n  default: run.py\n", complete=False)
    result, diagnostics = _json(module)
    assert result.exit_code == 0
    assert {d["severity"] for d in diagnostics} == {"warning"}
    assert {d["code"] for d in diagnostics} >= {"citation-missing"}
    result, _ = _json(module, "--strict")
    assert result.exit_code == 1


@pytest.mark.short
def test_a_module_with_only_a_config_cfg_fails(tmp_path):
    module = _module(tmp_path, None)
    (module / "config.cfg").write_text("[DEFAULT]\nSCRIPT=run.py\n")
    result, diagnostics = _json(module)
    assert result.exit_code == 1
    [d] = [d for d in diagnostics if d["severity"] == "error"]
    assert d["code"] == "omnibenchmark-yaml-missing"
    assert "config.cfg, which ob no longer reads" in d["message"]


@pytest.mark.short
def test_stdin_checks_the_buffer_as_if_saved_at_the_path(tmp_path):
    module = _module(tmp_path, "entrypoints:\n  default: run.py\n", complete=False)
    config = str(module / "omnibenchmark.yaml")
    result = CliRunner().invoke(
        validate_module,
        ["--format", "json", "--stdin-filename", config],
        input="entrypoints:\n  default: other.py\n",
    )
    assert result.exit_code == 1
    # The buffer alone: no citation or license findings.
    [d] = json.loads(result.output)["diagnostics"]
    assert d["code"] == "missing-file" and d["file"] == config


@pytest.mark.short
def test_stdin_at_a_path_that_does_not_exist_skips_the_script_check(tmp_path):
    result = CliRunner().invoke(
        validate_module,
        [
            "--format",
            "json",
            "--stdin-filename",
            str(tmp_path / "no" / "omnibenchmark.yaml"),
        ],
        input="entrypoints:\n  default: run.py\n",
    )
    assert result.exit_code == 0
    assert json.loads(result.output)["diagnostics"] == []


@pytest.mark.short
def test_path_and_stdin_filename_together_is_a_usage_error(tmp_path):
    result = CliRunner().invoke(
        validate_module, [str(tmp_path), "--stdin-filename", "x.yaml"], input=""
    )
    assert result.exit_code == 2
