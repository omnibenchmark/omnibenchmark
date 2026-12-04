"""The JSON schema of a plan (`ob schema`) against what the loader accepts."""

from pathlib import Path

import pytest
import yaml
from jsonschema import Draft7Validator
from pydantic import BaseModel

from omnibenchmark.core.lint import lint_plan
from omnibenchmark.model import benchmark as models
from omnibenchmark.model.schema import AUTHORED, plan_json_schema

TESTS = Path(__file__).parents[1]

#: What both the schema and `ob validate plan` report.
STRUCTURAL = {"yaml-syntax", "missing-field", "invalid-type", "unknown-key"}

PLANS = sorted(
    path
    for path in [*TESTS.glob("data/*.yaml"), *TESTS.glob("e2e/configs/*.yaml")]
    if "\nstages:" in path.read_text()
)

GOOD = """\
id: t
version: "1.0"
benchmarker: me
api_version: 0.8.0
software_backend: host
software_environments:
  host: {description: h}
stages:
  - id: data
    modules:
      - id: d
        software_environment: host
        repository: {url: https://example.org/r, commit: abc}
        parameters:
          - {k: [1, 2], anything: x}
    outputs:
      - {id: counts, path: "{module.id}.json"}
  - id: all
    inputs: [counts]
    gather: {from: counts, group_by: data}
    modules:
      - {id: g, repository: {url: https://example.org/g, commit: abc}}
    outputs:
      - {id: summary, path: summary.json}
"""


@pytest.fixture(scope="module")
def schema():
    return plan_json_schema()


@pytest.fixture(scope="module")
def errors(schema):
    validator = Draft7Validator(schema)

    def errors(text):
        return [
            f"{'/'.join(map(str, e.absolute_path))}: {e.message}"
            for e in validator.iter_errors(yaml.safe_load(text))
        ]

    return errors


def _models():
    names = ["Benchmark", *models.Benchmark.model_json_schema()["$defs"]]
    classes = [getattr(models, name) for name in names]
    return [c for c in classes if issubclass(c, BaseModel)]


@pytest.mark.short
def test_is_a_valid_draft_07_schema(schema):
    Draft7Validator.check_schema(schema)
    assert schema["$schema"] == "http://json-schema.org/draft-07/schema#"


@pytest.mark.short
def test_good_plan_passes(errors, tmp_path):
    assert errors(GOOD) == []
    plan = tmp_path / "plan.yaml"
    plan.write_text(GOOD)
    assert [d.message for d in lint_plan(plan)] == []


@pytest.mark.short
@pytest.mark.parametrize("plan", PLANS, ids=lambda p: p.name)
def test_agrees_with_validate_plan_on_the_plans_in_the_repo(plan, errors):
    """A plan fails the schema exactly when ob reports a structural error."""
    structural = [d.message for d in lint_plan(plan) if d.code in STRUCTURAL]
    assert bool(errors(plan.read_text())) == bool(structural), structural


@pytest.mark.short
def test_the_plans_in_the_repo_include_valid_and_invalid_ones(errors):
    failing = [plan.name for plan in PLANS if errors(plan.read_text())]
    assert failing == ["benchmark_format_incorrect.yaml"]
    assert len(PLANS) > 30


@pytest.mark.short
@pytest.mark.parametrize(
    "old, new, where, what",
    [
        ("benchmarker: me\n", "", "", "benchmarker"),
        ("inputs:", "inptus:", "stages/1", "inptus"),
        ("software_backend: host", "software_backend: hots", "software_backend", ""),
        ("api_version: 0.8.0", "api_version: 9.9.9", "api_version", "9.9.9"),
        ('version: "1.0"', "version: [1]", "version", "type"),
        ("stages:", "stages: {}\nx-stages:", "stages", "type"),
        ("commit: abc}}", "commit: abc}, name: [1]}", "stages/1/modules/0/name", ""),
        ("path: summary.json", "path: s, format: json", "stages/1/outputs/0", "format"),
        ("group_by: data}", "group_by: data, where: x}", "stages/1/gather", "where"),
        ("group_by: data}", "group_by: data, x-note: x}", "stages/1/gather", "x-note"),
        ("from: counts,", "from: [],", "stages/1/gather/from", ""),
        ("inputs: [counts]", "inputs: counts", "stages/1/inputs", "type"),
        ("{description: h}", "{cnoda: e.yml}", "software_environments/host", ""),
        ("{k: [1, 2], anything: x}", "k", "stages/0/modules/0/parameters/0", ""),
    ],
)
def test_bad_plan_fails(old, new, where, what, errors, tmp_path):
    assert old in GOOD
    bad = GOOD.replace(old, new)
    found = errors(bad)
    assert any(e.startswith(f"{where}: ") and what in e for e in found), found
    # ob rejects it too: the schema reports no false error.
    plan = tmp_path / "plan.yaml"
    plan.write_text(bad)
    assert any(d.is_error for d in lint_plan(plan))


@pytest.mark.short
@pytest.mark.parametrize(
    "old, new",
    [
        # Shapes the loader converts.
        ("  host: {description: h}", "  - {id: host, description: h}"),
        ("  host: {description: h}", "  host:"),
        ("gather: {from: counts,", "gather: {from: [counts],"),
        (
            "gather: {from: counts, group_by: data}",
            "gather: [{from: counts, group_by: data}]",
        ),
        ("inputs: [counts]", "inputs: [{entries: [counts]}]"),
        ("{k: [1, 2], anything: x}", "{values: [--k, 1]}"),
        ('version: "1.0"', "version: 1.0"),
        ("commit: abc}}", "commit: 1234567}}"),
        ("id: t\n", "id: t\nstorage: https://s3.example.org\nstorage_api: S3\n"),
        ("id: t\n", "id: t\nstorage: {endpoint: https://s3.example.org}\n"),
        # Optional fields may be empty.
        ("id: t\n", "id: t\nname:\nauthors:\nstorage:\n"),
        ("    inputs: [counts]\n", "    inputs: [counts]\n    resources:\n"),
        # The author's own keys.
        ("id: t\n", "id: t\nx-defaults: {a: 1}\n"),
        ("  - id: all\n", "  - id: all\n    x-note: n\n"),
        ("commit: abc}}", "commit: abc, x-note: n}, x-note: n}"),
        ("path: summary.json", "path: summary.json, x-note: n"),
    ],
)
def test_what_the_loader_accepts_passes(old, new, errors, tmp_path):
    assert old in GOOD
    plan = tmp_path / "plan.yaml"
    plan.write_text(GOOD.replace(old, new))
    assert not [d.message for d in lint_plan(plan) if d.is_error]
    assert errors(plan.read_text()) == []


@pytest.mark.short
def test_every_model_is_closed_to_unknown_keys(schema):
    open_to_any_key = {"Parameter"}
    for name, definition in schema["definitions"].items():
        if "properties" in definition and name not in open_to_any_key:
            assert definition["additionalProperties"] is False, name
    assert schema["additionalProperties"] is False
    assert schema["definitions"]["Parameter"]["additionalProperties"] is True


@pytest.mark.short
def test_fields_no_longer_to_write_are_deprecated(schema):
    """Editors warn about them and leave them out of completion."""
    defs = schema["definitions"]
    parameter = defs["Parameter"]["properties"]
    entries, values, minio = (
        defs["Stage"]["properties"]["inputs"]["items"]["anyOf"][1],
        parameter["values"],
        defs["StorageAPIEnum"]["anyOf"][1],
    )
    top = schema["properties"]
    for field in (
        top["metric_collectors"],
        top["storage_api"],
        top["storage_bucket_name"],
        top["benchmark_yaml_spec"],
        entries,
        values,
        minio,
    ):
        assert field["deprecated"] is True
        assert field["deprecationMessage"]
    assert entries["$ref"] == "#/definitions/InputCollection"
    assert minio["const"] == "MINIO"
    assert defs["StorageAPIEnum"]["anyOf"][0] == {"enum": ["S3"]}
    # What the model holds, not what a plan writes.
    assert "params" not in parameter and "id" not in parameter


@pytest.mark.short
def test_optional_field_keeps_its_description_beside_its_type(schema):
    """`anyOf: [T, null]` hides the description on hover; a null default
    completes as `name: null`."""
    assert schema["properties"]["name"] == {
        "title": "Name",
        "description": "Human-readable name",
        "type": ["string", "null"],
    }
    for name in ("software_environments", "storage"):
        field = schema["properties"][name]
        assert field["description"] and "anyOf" not in field
    for name in ("inputs", "gather"):
        field = schema["definitions"]["Stage"]["properties"][name]
        assert field["description"] and "anyOf" not in field


@pytest.mark.short
def test_every_before_validator_is_listed_as_authored():
    """A validator that converts what a plan writes changes the schema too."""
    converted = set()
    for model in _models():
        decorators = model.__pydantic_decorators__
        for validator in decorators.field_validators.values():
            if validator.info.mode == "before":
                converted |= {f"{model.__name__}.{f}" for f in validator.info.fields}
        for validator in decorators.model_validators.values():
            if validator.info.mode == "before":
                converted.add(model.__name__)
    assert converted <= AUTHORED, sorted(converted - AUTHORED)


@pytest.mark.short
def test_each_call_returns_its_own_copy(schema):
    plan_json_schema()["properties"]["id"]["type"] = "changed"
    plan_json_schema()["definitions"]["Stage"]["patternProperties"]["^x-"] = False
    assert plan_json_schema() == schema
