"""`ob schema`."""

import json
import shlex
from pathlib import Path

import pytest
import yaml
from click.testing import CliRunner

from omnibenchmark import __version__
from omnibenchmark.cli.main import cli
from omnibenchmark.cli.schema import schema_document
from omnibenchmark.model.benchmark import APIVersion
from omnibenchmark.model.schema import plan_json_schema


@pytest.mark.short
def test_prints_the_plan_schema_as_json():
    result = CliRunner().invoke(cli, ["schema"])
    assert result.exit_code == 0
    assert result.stdout == schema_document() + "\n"
    document = json.loads(result.stdout)
    assert __version__ in document.pop("$comment")
    assert document == plan_json_schema()


@pytest.mark.short
def test_api_version_gives_the_schema_of_that_version():
    result = CliRunner().invoke(cli, ["schema", "--api-version", "0.7.0"])
    assert result.exit_code == 0
    document = json.loads(result.stdout)
    assert "api_version 0.7.0" in document.pop("$comment")
    assert document == plan_json_schema(APIVersion.V0_7_0)
    assert document != plan_json_schema()


@pytest.mark.short
def test_unknown_api_version_is_a_usage_error():
    result = CliRunner().invoke(cli, ["schema", "--api-version", "9.9.9"])
    assert result.exit_code == 2


@pytest.mark.short
def test_pre_commit_hook_writes_the_schema(tmp_path, monkeypatch):
    """The hook this repository offers runs `ob schema --output <file>`."""
    hooks = Path(__file__).parents[2] / ".pre-commit-hooks.yaml"
    (hook,) = yaml.safe_load(hooks.read_text())
    command = [*shlex.split(hook["entry"]), *hook["args"]]
    assert command[0] == "ob" and hook["pass_filenames"] is False
    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(cli, command[1:])
    assert result.exit_code == 0 and result.stdout == ""
    written = tmp_path / hook["args"][0]
    assert written.read_text() == schema_document() + "\n"


@pytest.mark.short
def test_output_makes_the_folder_and_says_when_it_cannot_write(tmp_path):
    target = tmp_path / "schemas" / "deep" / "plan.schema.json"
    result = CliRunner().invoke(cli, ["schema", "--output", str(target)])
    assert result.exit_code == 0, result.output
    assert json.loads(target.read_text())["title"]

    blocked = tmp_path / "file"
    blocked.write_text("")
    result = CliRunner().invoke(cli, ["schema", "-o", str(blocked / "a.json")])
    assert result.exit_code == 1
    assert "Cannot write" in result.output


@pytest.mark.short
def test_module_prints_the_schema_of_omnibenchmark_yaml():
    from omnibenchmark.cli.schema import module_schema_document
    from omnibenchmark.model.module_config import module_json_schema

    result = CliRunner().invoke(cli, ["schema", "--module"])
    assert result.exit_code == 0
    assert result.stdout == module_schema_document() + "\n"
    document = json.loads(result.stdout)
    assert "--module" in document.pop("$comment")
    assert document == module_json_schema()


@pytest.mark.short
def test_module_takes_no_api_version():
    result = CliRunner().invoke(cli, ["schema", "--module", "--api-version", "0.8.0"])
    assert result.exit_code == 2
    assert "no api_version" in result.output
