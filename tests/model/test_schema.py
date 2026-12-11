"""The JSON schema of a plan (`ob schema`) against what the loader accepts."""

import json
import re
from pathlib import Path

import pytest
import yaml
from jsonschema import Draft7Validator
from pydantic import BaseModel

from omnibenchmark.core.lint import lint_plan
from omnibenchmark.model import benchmark as models
from omnibenchmark.model.schema import (
    AUTHORED,
    GATES,
    STRING_ONLY,
    Gate,
    plan_json_schema,
)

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
        # Ids and `{entries: [...]}` do not mix.
        (
            "inputs: [counts]",
            "inputs: [counts, {entries: [counts]}]",
            "stages/1/inputs/1",
            "",
        ),
        (
            "  - id: all\n",
            "  - id: all\n    resources: {cores: many}\n",
            "stages/1/resources",
            "",
        ),
        (
            "  - id: all\n",
            "  - id: all\n    resources: {cores: 0}\n",
            "stages/1/resources",
            "",
        ),
        (
            "  - id: all\n",
            "  - id: all\n    resources: {cores: '0'}\n",
            "stages/1/resources",
            "",
        ),
        (
            "  - id: all\n",
            "  - id: all\n    resources: {cores: '4_'}\n",
            "stages/1/resources",
            "",
        ),
        ("{k: [1, 2],", "{id: 1, k: [1, 2],", "stages/0/modules/0/parameters/0/id", ""),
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
        ("{k: [1, 2], anything: x}", "{values: [--k, ~]}"),
        # pydantic reads these strings as integers.
        ("  - id: all\n", "  - id: all\n    resources: {cores: '4', gpu: '1_0'}\n"),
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
@pytest.mark.parametrize(
    "old, new, where",
    [
        ('version: "1.0"', "version: 1.0", "version"),
        ("id: t\n", "id: t\nbenchmark_yaml_spec: 0.3\n", "benchmark_yaml_spec"),
        ("commit: abc}}", "commit: 1234567}}", "stages/1/modules/0/repository/commit"),
    ],
)
def test_wants_a_string_where_the_loader_still_converts_a_number(
    old, new, where, errors, tmp_path
):
    """YAML changes an unquoted `1.10` or `0123456`, so the schema asks for
    quotes before the loader does."""
    assert old in GOOD
    plan = tmp_path / "plan.yaml"
    plan.write_text(GOOD.replace(old, new))
    assert not [d.message for d in lint_plan(plan) if d.is_error]
    found = errors(plan.read_text())
    assert len(found) == 1 and found[0].startswith(f"{where}: "), found
    assert STRING_ONLY <= AUTHORED


#: A use of each gated field in GOOD, and an api version without the field.
GATED = {
    "stages/*/provides": (
        "  - id: data\n",
        "  - id: data\n    provides: [k]\n",
        "0.6.0",
    ),
    "stages/*/gather": ("id: t\n", "id: t\n", "0.6.0"),
    "stages/*/modules/*/provides": ("{id: g,", "{id: g, provides: {k: v},", "0.6.0"),
    "validators": ("id: t\n", "id: t\nvalidators: {}\n", "0.7.0"),
    "stages/*/outputs/*/validators": (
        "path: summary.json",
        "path: summary.json, validators: [{script: check.py}]",
        "0.7.0",
    ),
    "stages/*/outputs/*/foreach": (
        "path: summary.json",
        'path: "{part}/summary.json", foreach: part',
        "0.7.0",
    ),
    "stages/*/over": ("  - id: data\n", "  - id: data\n    over: part\n", "0.7.0"),
    # GOOD has `inputs` on its gather.
    "stages/*/inputs": ("id: t\n", "id: t\n", "0.7.0"),
    "metric_collectors": (
        "id: t\n",
        "id: t\nmetric_collectors:\n  - id: m\n    inputs: [counts]\n    outputs: []\n"
        "    repository: {url: https://example.org/m, commit: abc}\n",
        "0.8.0",
    ),
    "software_environments_metadata": (
        "id: t\n",
        "id: t\nsoftware_environments_metadata: {env: {name: n}}\n",
        "0.8.0",
    ),
}


def _gate_errors(validator, text, gate):
    """The messages of ``gate`` among the schema errors of the plan."""
    found = validator.iter_errors(yaml.safe_load(text))
    return [e.message for e in found if e.schema.get("errorMessage") == gate.message]


@pytest.mark.short
def test_every_gate_has_a_case():
    assert {gate.path for gate in GATES} == set(GATED)


@pytest.mark.short
@pytest.mark.parametrize("gate", GATES, ids=lambda gate: gate.path)
def test_marks_a_field_the_api_version_of_the_plan_does_not_have(
    gate, schema, tmp_path
):
    old, new, closed = GATED[gate.path]
    assert old in GOOD and not gate.open_at(models.APIVersion(closed))
    used = GOOD.replace(old, new)
    validator = Draft7Validator(schema)
    plan = tmp_path / "plan.yaml"
    for version in models.APIVersion:
        text = used.replace("api_version: 0.8.0", f"api_version: {version.value}")
        plan.write_text(text)
        codes = {d.code for d in lint_plan(plan) if d.is_error}
        marked = bool(_gate_errors(validator, text, gate))
        assert marked == (not gate.open_at(version)), version
        # ob rejects it too: the schema reports no false error.
        if marked:
            assert codes, version
        if version.value == closed:
            assert codes & {"requires-api-version", "removed"}


@pytest.mark.short
def test_a_plan_without_api_version_has_the_default_of_the_model(schema):
    default = models.Benchmark.model_fields["api_version"].default
    validator = Draft7Validator(schema)
    text = GOOD.replace("api_version: 0.8.0\n", "")
    for gate in GATES:
        old, new, _ = GATED[gate.path]
        marked = bool(_gate_errors(validator, text.replace(old, new), gate))
        assert marked == (not gate.open_at(default)), gate.path


@pytest.mark.short
@pytest.mark.parametrize("version", models.APIVersion, ids=lambda v: v.value)
def test_schema_of_one_api_version_checks_every_plan_as_that_version(version):
    """Whatever `api_version` the plan declares, or none."""
    schema = plan_json_schema(version)
    Draft7Validator.check_schema(schema)
    validator = Draft7Validator(schema)
    for gate in GATES:
        old, new, _ = GATED[gate.path]
        for declared in ("api_version: 0.8.0\n", "api_version: 0.4.0\n", ""):
            text = GOOD.replace(old, new).replace("api_version: 0.8.0\n", declared)
            marked = bool(_gate_errors(validator, text, gate))
            assert marked == (not gate.open_at(version)), (gate.path, declared)


@pytest.mark.short
def test_an_empty_gated_field_is_no_error(errors, tmp_path):
    """ob checks whether the field is used, not whether it is written."""
    text = GOOD.replace("api_version: 0.8.0", "api_version: 0.8.0\nmetric_collectors:")
    text = text.replace("  - id: data\n", "  - id: data\n    over:\n    provides: []\n")
    plan = tmp_path / "plan.yaml"
    plan.write_text(text)
    assert not [d.message for d in lint_plan(plan) if d.is_error]
    assert errors(text) == []


@pytest.mark.short
def test_every_field_that_says_it_requires_an_api_version_has_a_gate(schema):
    said = set()
    for name, definition in schema["definitions"].items():
        for field, prop in definition.get("properties", {}).items():
            found = re.search(
                r"Requires api_version \u2265 ([0-9]+(?:\.[0-9]+)*)",
                prop.get("description", ""),
            )
            if found:
                said.add((field, found.group(1)))
    gated = {
        (gate.path.rsplit("/", 1)[-1], gate.since.value) for gate in GATES if gate.since
    }
    assert said and said <= gated, sorted(said - gated)
    assert Gate("a/b", removed=models.APIVersion.V0_8_0).message.startswith("`b` was")


FULL = """\
id: t
name: n
description: d
version: "1.0"
benchmarker: me
authors: [me]
api_version: 0.7.0
software_backend: conda
software_environments:
  - {id: env, conda: env.yml, description: e}
storage: {endpoint: https://s3.example.org, api: S3, bucket_name: b}
provenance: {canonical_url: https://example.org}
stages:
  - id: data
    provides: [kind]
    resources: {cores: 2, mem_mb: 100}
    modules:
      - id: d
        name: n
        software_environment: env
        repository: {url: https://example.org/r, commit: abc, entrypoint: main}
        parameters:
          - {values: [--k, 1]}
        provides: {kind: small}
        requires_capabilities: [gpu]
        resources: {runtime: 5}
    outputs:
      - {id: counts, path: counts.json}
  - id: methods
    inputs: [{entries: [counts]}]
    modules:
      - id: m
        repository: {url: https://example.org/m, commit: abc}
        requires: {kind: small}
        exclude: [other]
    outputs:
      - {id: result, path: result.json}
  - id: all
    gather: [{from: result, group_by: data}]
    modules:
      - {id: g, repository: {url: https://example.org/g, commit: abc}}
    outputs:
      - {id: summary, path: summary.json}
"""

#: Put in place of every value of a plan.
SUBSTITUTES = [None, 7, 1.5, "word", True, [], ["a"], {}, {"a": "b"}, [{"a": "b"}]]

#: Where ob converts any value to a string, or reads a boolean as 1.
LENIENT_IN_OB = ("version", "commit", "values", "resources")


def _paths(node, at=()):
    if at:
        yield at
    if isinstance(node, dict):
        for key, value in node.items():
            yield from _paths(value, (*at, key))
    elif isinstance(node, list):
        for index, value in enumerate(node[:1]):
            yield from _paths(value, (*at, index))


def _mutations(text):
    """Each plan that differs from ``text`` in one place, with the place."""
    base = yaml.safe_load(text)
    for at in _paths(base):
        changes = [("set", value) for value in SUBSTITUTES]
        if not isinstance(at[-1], int):
            changes += [("delete", None), ("rename", None), ("own", None)]
        for change, value in changes:
            data = yaml.safe_load(text)
            parent = data
            for key in at[:-1]:
                parent = parent[key]
            if change == "set":
                parent[at[-1]] = value
            elif change == "delete":
                del parent[at[-1]]
            elif change == "rename":
                parent[f"{at[-1]}zq"] = parent.pop(at[-1])
            else:
                parent["x-note"] = "mine"
            yield at, f"{change} {value!r}", yaml.safe_dump(data, sort_keys=False)


@pytest.mark.short
@pytest.mark.parametrize("text", [GOOD, FULL], ids=["good", "full"])
def test_agrees_with_validate_plan_on_every_single_change(text, errors, tmp_path):
    """No false error: what the schema rejects, ob rejects. And the schema
    catches what ob reports as structural."""
    plan = tmp_path / "plan.yaml"

    def rejected(content):
        # The environment files of the plan do not exist.
        found = lint_plan(plan, content.encode())
        return [d for d in found if d.is_error and d.code != "missing-file"]

    assert [d.message for d in rejected(text)] == []
    assert errors(text) == []

    false_errors, missed, checked = [], [], 0
    for at, change, mutated in _mutations(text):
        checked += 1
        found = errors(mutated)
        diagnostics = rejected(mutated)
        structural = [d.message for d in diagnostics if d.code in STRUCTURAL]
        if found and not diagnostics and not set(at) & set(LENIENT_IN_OB):
            false_errors.append((at, change, found))
        if structural and not found:
            missed.append((at, change, structural))
    assert checked > 300
    assert false_errors == []
    assert missed == []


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
    entries, values = (
        defs["InputCollection"]["properties"]["entries"],
        parameter["values"],
    )
    top = schema["properties"]
    for field in (
        top["metric_collectors"],
        top["storage_api"],
        top["storage_bucket_name"],
        top["benchmark_yaml_spec"],
        entries,
        values,
    ):
        assert field["deprecated"] is True
        assert field["deprecationMessage"]
    # A deprecated value stays a value, with a warning.
    api = defs["StorageAPIEnum"]
    assert api["enum"] == ["S3", "MINIO"]
    assert api["if"] == {"const": "MINIO"}
    assert api["then"]["deprecationMessage"]
    # What the model holds or generates, not what a plan writes.
    assert "params" not in parameter
    assert parameter["id"]["doNotSuggest"] is True


@pytest.mark.short
def test_optional_field_keeps_its_description_beside_its_type(schema):
    """`anyOf: [T, null]` hides the description on hover; a default completes
    with the key, as `name: null`."""
    assert schema["properties"]["name"] == {
        "title": "Name",
        "description": "Human-readable name",
        "type": ["string", "null"],
    }
    for name in ("software_environments", "storage"):
        field = schema["properties"][name]
        assert field["description"] and "anyOf" not in field
    stage = schema["definitions"]["Stage"]["properties"]
    for name in ("inputs", "gather"):
        assert stage[name]["description"] and "anyOf" not in stage[name]
    # A `$ref` cannot join `type`, so the option carries the description.
    resources = stage["resources"]
    assert resources["anyOf"][0]["description"] == resources["description"]
    assert '"default"' not in json.dumps(schema)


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


@pytest.mark.short
def test_a_gate_adds_no_key_to_completion():
    """An editor completes the keys of every schema that applies.

    A gate names keys only to close them: each is marked so that it is not
    offered a second time, or offered where the version does not have it.
    """

    def keys(node):
        if isinstance(node, dict):
            for name, child in node.get("properties", {}).items():
                yield name, child
                yield from keys(child)
            for key in ("items", "then"):
                yield from keys(node.get(key))

    gated = [
        (name, child)
        for rule in plan_json_schema()["allOf"]
        for name, child in keys(rule.get("then"))
    ]
    assert gated
    assert [name for name, child in gated if not child.get("doNotSuggest")] == []
