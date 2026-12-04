"""The JSON schema of a plan as authors write it, for editors.

``Benchmark.model_json_schema()`` describes the model after loading. A plan
may write some fields in another shape, which ``Benchmark.from_yaml`` and the
``mode="before"`` validators convert. ``AUTHORED`` names those fields and
``plan_json_schema`` gives them the shape a plan may have.

The schema checks structure only: types, required fields, enum values and
unknown keys. Rules that relate fields stay in the model.
"""

from copy import deepcopy
from typing import Any, Dict, Iterator

from ._unknown_keys import EXTENSION_PREFIX
from .benchmark import Benchmark

#: The draft ``yaml-language-server`` supports best.
DRAFT = "http://json-schema.org/draft-07/schema#"

#: ``Model.field`` of every field the loader converts, with what a plan may
#: write. ``plan_json_schema`` overrides each one whose shape differs from the
#: model's. A new ``mode="before"`` validator must be listed here.
AUTHORED = frozenset(
    {
        "Benchmark.software_environments",  # also a mapping keyed by id
        "Benchmark.storage",  # also the endpoint URL alone
        "Benchmark.version",  # also a number
        "Benchmark.benchmark_yaml_spec",  # also a number
        "Benchmark.api_version",  # the enum's values: no override
        "Repository.commit",  # also a number
        "Stage.inputs",  # a list of output ids
        "Stage.gather",  # also one mapping, whose `from` may be a list
        "Parameter",  # any keys
        "Resources",  # integers also as strings: pydantic coerces them
        "Parameter.values",  # scalars, read as strings
    }
)

_NULL: Dict[str, Any] = {"type": "null"}
_STRING: Dict[str, Any] = {"type": "string"}
_OWN_KEYS: Dict[str, Any] = {f"^{EXTENSION_PREFIX}": {}}
#: The strings pydantic reads as an integer, such as `cores: "4"`, and those
#: among them above zero.
_INTEGER_STRING = r"^\s*[+-]?[0-9]+(_[0-9]+)*(\.0+)?\s*$"
_POSITIVE_INTEGER_STRING = r"^\s*\+?(?=[0-9_]*[1-9])[0-9]+(_[0-9]+)*(\.0+)?\s*$"


def _ref(name: str) -> Dict[str, Any]:
    return {"$ref": f"#/definitions/{name}"}


def _deprecated(schema: Dict[str, Any], message: str) -> Dict[str, Any]:
    """Mark ``schema`` so editors warn about it and leave it out of completion.

    ``deprecated`` is the standard keyword; ``deprecationMessage`` is what
    ``yaml-language-server`` and VS Code read.
    """
    return {**schema, "deprecated": True, "deprecationMessage": message}


def _reshape(prop: Dict[str, Any], shape: Dict[str, Any]) -> Dict[str, Any]:
    """``shape`` with the title, description and deprecation of ``prop``."""
    kept = ("title", "description", "deprecated", "deprecationMessage")
    return {**shape, **{key: prop[key] for key in kept if key in prop}}


def _subschemas(node: Dict[str, Any]) -> Iterator[Dict[str, Any]]:
    yield from node.get("properties", {}).values()
    yield from node.get("definitions", {}).values()
    yield from node.get("anyOf", [])
    for key in ("items", "additionalProperties"):
        if isinstance(node.get(key), dict):
            yield node[key]


def _tidy(node: Dict[str, Any]) -> None:
    """Close every model to unknown keys; write what editors read best."""
    # An editor completes a key with its default: `name: null`, or
    # `type: git` in every repository.
    node.pop("default", None)
    # `anyOf: [T, null]` hides the description of the field on hover: an
    # editor shows that of the option. A `$ref` option cannot join `type`, so
    # it takes the description.
    options = node.get("anyOf", [])
    if len(options) == 2 and options[1] == _NULL:
        option = options[0]
        if isinstance(option.get("type"), str):
            del node["anyOf"]
            node.update({**option, "type": [option["type"], "null"]})
        elif "$ref" in option and "description" in node:
            option["description"] = node["description"]
    # The loader reads `cores: "4"` as 4. `pattern` applies to strings only,
    # as `exclusiveMinimum` to numbers. An editor completes a key with the
    # zero of its first type, so `string` comes first.
    types = node.get("type")
    types = [types] if isinstance(types, str) else types or []
    if "integer" in types:
        positive = node.get("exclusiveMinimum") == 0
        node["type"] = ["string", "integer", *(t for t in types if t == "null")]
        node["pattern"] = _POSITIVE_INTEGER_STRING if positive else _INTEGER_STRING
        node["patternErrorMessage"] = (
            "Expected a whole number above 0."
            if positive
            else "Expected a whole number."
        )
    if "properties" in node:
        node["additionalProperties"] = False
        node["patternProperties"] = _OWN_KEYS
    if node.get("deprecated"):
        node.setdefault("deprecationMessage", node.get("description", "Deprecated."))
    # A deprecated value stays in `enum`, so the field keeps its description
    # on hover; the condition adds the warning.
    for value in node.pop("deprecatedEnum", []):
        node["if"] = {"const": value}
        node["then"] = {"deprecationMessage": f"'{value}' is deprecated."}
    for sub in _subschemas(node):
        _tidy(sub)


def plan_json_schema() -> Dict[str, Any]:
    """The JSON schema (draft 07) of a plan file.

    Unknown keys are errors, as in ``ob validate plan``, except keys that
    start with ``x-`` and the keys of a parameter.

    A field with several shapes lists them in ``type`` and not in ``anyOf``
    where it can: the keywords of one type do not apply to the others, and
    editors show the description of such a field on hover.
    """
    schema = Benchmark.model_json_schema(ref_template="#/definitions/{model}")
    schema["definitions"] = schema.pop("$defs")
    _tidy(schema)
    defs = schema["definitions"]
    top = schema["properties"]
    stage = defs["Stage"]["properties"]

    # `software_environments: {env_id: {...}}`: the key is the id.
    by_id = deepcopy(defs["SoftwareEnvironment"])
    by_id["required"] = [key for key in by_id.get("required", []) if key != "id"]
    by_id["properties"]["id"]["doNotSuggest"] = True
    defs["SoftwareEnvironmentById"] = by_id
    top["software_environments"] = _reshape(
        top["software_environments"],
        {
            "type": ["object", "array"],
            "additionalProperties": {"anyOf": [_ref("SoftwareEnvironmentById"), _NULL]},
            "items": _ref("SoftwareEnvironment"),
        },
    )

    # `storage: https://...` is the endpoint, with the API and the bucket in
    # the legacy top-level keys.
    storage = defs.pop("Storage")
    top["storage"] = _reshape(
        top["storage"], {**storage, "type": ["object", "string", "null"]}
    )

    # Numbers load with a deprecation warning (`version: 1.0`), or are read as
    # strings (`commit: 1234567`).
    top["version"] = _reshape(top["version"], {"type": ["string", "number"]})
    top["benchmark_yaml_spec"] = _reshape(
        top["benchmark_yaml_spec"], {"type": ["string", "number", "null"]}
    )
    repository = defs["Repository"]["properties"]
    repository["commit"] = _reshape(
        repository["commit"], {"type": ["string", "number"]}
    )

    # `inputs: [a, b]`. The model holds a list of `{entries: [a, b]}`, which a
    # plan may still write, but not mixed with ids.
    collection = defs["InputCollection"]["properties"]
    collection["entries"] = _deprecated(
        collection["entries"], "`entries` is deprecated; write `inputs: [a, b]`."
    )
    stage["inputs"] = _reshape(
        stage["inputs"],
        {
            "type": ["array", "null"],
            "items": {"anyOf": [_STRING, _ref("InputCollection")]},
            "if": {"contains": _STRING},
            "then": {"items": _STRING},
        },
    )

    # `gather: {from: [a, b], group_by: S}` stands for a list with one entry
    # per `from`. It takes no `x-` keys.
    spec = defs["GatherSpec"]
    mapping = deepcopy(spec)
    del mapping["patternProperties"]
    mapping["properties"]["from"] = {
        "title": "From",
        "description": (
            "Output id to collect, or a list of them. Every node producing "
            "one is a member."
        ),
        "type": ["string", "array"],
        "items": _STRING,
        "minItems": 1,
    }
    stage["gather"] = _reshape(
        stage["gather"],
        {**mapping, "type": ["object", "array", "null"], "items": _ref("GatherSpec")},
    )

    # A parameter is the mapping of its keys. `params` is how the model holds
    # them and `id` is generated, so neither is offered.
    parameter = defs["Parameter"]["properties"]
    values = parameter["values"]
    defs["Parameter"] = {
        "title": "Parameter",
        "description": (
            "One parameter set: a mapping of parameter name to value. A list "
            "value expands to one run per item, and several lists to their "
            "product."
        ),
        "type": "object",
        "properties": {
            "id": {**parameter["id"], "doNotSuggest": True},
            "values": _deprecated(
                {
                    "description": values["description"],
                    "type": ["array", "null"],
                    "items": {"type": ["string", "number", "boolean", "null"]},
                },
                "`values` is deprecated; write the parameters as a mapping.",
            ),
        },
        "additionalProperties": True,
    }

    for key in ("title", "description", "definitions"):
        del schema[key]
    # A copy, so that no two nodes share the constants above.
    return deepcopy(
        {
            "$schema": DRAFT,
            "title": "OmniBenchmark plan",
            "description": "A benchmark plan for omnibenchmark (benchmark.yaml).",
            **schema,
            "definitions": defs,
        }
    )
