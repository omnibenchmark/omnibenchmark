"""The rules of a module's omnibenchmark.yaml, and its schema."""

import pytest
from jsonschema import Draft7Validator

from omnibenchmark.model.diagnostics import load_yaml_with_source_map
from omnibenchmark.model.module_config import (
    ModuleConfig,
    check_module_config,
    entrypoint_script,
    module_json_schema,
)


def _check(text):
    data, source_map = load_yaml_with_source_map(text)
    return check_module_config(data, source_map)


@pytest.mark.short
@pytest.mark.parametrize(
    "text",
    [
        "entrypoints: {default: run.py}\n",
        # A module may offer named entrypoints only.
        "entrypoints: {pca: pca.py, umap: umap.py}\n",
        # A launcher before the script.
        "entrypoints: {default: denet pca.py}\n",
        # Keys that YAML does not read as strings: `on` is True.
        "entrypoints: {default: run.py}\non: push\n123: a\n~: 1\n",
        # Other tools keep their own keys in the file.
        "entrypoints: {default: run.py}\ntemplates: {repo: x}\nname: mod\n",
    ],
)
def test_valid_files_have_no_findings(text):
    assert _check(text) == []
    assert not list(Draft7Validator(module_json_schema()).iter_errors(_load(text)))


def _load(text):
    return load_yaml_with_source_map(text)[0]


@pytest.mark.short
@pytest.mark.parametrize(
    "text, code, expected, line",
    [
        ("", "missing-field", "The file is empty", None),
        ("- run.py\n", "invalid-type", "is not a mapping", None),
        (
            "name: mod\nscript: run.py\n",
            "missing-field",
            "(found: `name`, `script`)",
            None,
        ),
        ("entrypoints: run.py\n", "invalid-type", "must be a mapping", 1),
        ("entrypoints: {}\n", "invalid-value", "`entrypoints` is empty", 1),
        ("entrypoints:\n  default: 3\n", "invalid-type", "must be a script path", 2),
        ("entrypoints:\n  default: ''\n", "invalid-value", "is empty", 2),
        ("entrypoints:\n  default: 'a \"b'\n", "invalid-value", "unclosed quote", 2),
    ],
)
def test_what_is_wrong_is_named_and_located(text, code, expected, line):
    [d] = _check(text)
    assert d.is_error
    assert d.code == code
    assert expected in d.message
    if line is not None:
        assert d.span.line == line
    # The schema rejects what stops a run, except what only shlex can tell.
    if "unclosed" not in expected:
        assert list(Draft7Validator(module_json_schema()).iter_errors(_load(text)))


@pytest.mark.short
def test_a_misspelled_entrypoints_key_carries_the_fix():
    [d] = _check("name: mod\nentrypoint:\n  default: run.py\n")
    assert d.code == "missing-field"
    assert "perhaps you meant `entrypoints`?" in d.message
    assert d.suggestion == "entrypoints"
    assert (d.span.line, d.span.column, d.span.end_column) == (2, 1, 11)
    assert d.fix.text == "entrypoints"


@pytest.mark.short
def test_a_misspelling_beside_the_real_key_is_a_warning():
    [d] = _check("entrypoints: {default: run.py}\nentrypoint: x\n")
    assert not d.is_error
    assert d.code == "unknown-key"
    assert d.span.line == 2


@pytest.mark.short
def test_every_bad_entrypoint_is_reported():
    diagnostics = _check("entrypoints:\n  a: 1\n  b: ''\n  c: ok.py\n")
    assert [d.span.line for d in diagnostics] == [2, 3]


@pytest.mark.short
@pytest.mark.parametrize(
    "value, script",
    [("run.py", "run.py"), ("denet pca.py", "pca.py"), ("  ", None), ("a 'b", None)],
)
def test_entrypoint_script_is_the_last_word(value, script):
    assert entrypoint_script(value) == script


@pytest.mark.short
def test_model_reads_entrypoints_and_keeps_other_keys():
    config = ModuleConfig.model_validate(
        {"entrypoints": {"default": "run.py"}, "templates": {"repo": "x"}}
    )
    assert config.entrypoints == {"default": "run.py"}


@pytest.mark.short
def test_schema_is_draft_07_and_describes_entrypoints():
    schema = module_json_schema()
    Draft7Validator.check_schema(schema)
    assert schema["$schema"] == "http://json-schema.org/draft-07/schema#"
    assert schema["required"] == ["entrypoints"]
    assert "additionalProperties" not in schema
    assert "default" in schema["properties"]["entrypoints"]["properties"]
