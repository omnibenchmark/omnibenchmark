"""`ob schema`."""

import json

import pytest
from click.testing import CliRunner

from omnibenchmark import __version__
from omnibenchmark.cli.main import cli
from omnibenchmark.cli.schema import schema_document
from omnibenchmark.model.schema import plan_json_schema


@pytest.mark.short
def test_prints_the_plan_schema_as_json():
    result = CliRunner().invoke(cli, ["schema"])
    assert result.exit_code == 0
    assert result.stdout == schema_document() + "\n"
    document = json.loads(result.stdout)
    assert __version__ in document.pop("$comment")
    assert document == plan_json_schema()
