"""The JSON schema of a plan as authors write it, for editors.

``Benchmark.model_json_schema()`` describes the model after loading. A plan
may write some fields in another shape, which ``Benchmark.from_yaml`` and the
``mode="before"`` validators convert. ``AUTHORED`` names those fields and
``plan_json_schema`` gives them the shape a plan may have.

The schema checks structure only: types, required fields, enum values and
unknown keys. Rules that relate fields stay in the model.

It is stricter than the loader in one place: ``STRING_ONLY`` fields must be
strings, although the loader still converts a number.

One rule that relates fields is in the schema: ``GATES``, the fields an
``api_version`` does not have. The schema applies those of the ``api_version``
the plan declares, or of the one given to ``plan_json_schema``.
"""

from copy import deepcopy
from typing import Any, Dict, Iterator, List, NamedTuple, Optional

from ._unknown_keys import EXTENSION_PREFIX
from .benchmark import APIVersion, Benchmark

#: The version of the specification the schema follows: "JSON Schema: A Media
#: Type for Describing JSON Documents" (draft-handrews-json-schema-01),
#: https://json-schema.org/draft-07. It is the one ``yaml-language-server``
#: supports best; later versions rename keywords such as ``definitions``.
DRAFT = "http://json-schema.org/draft-07/schema#"

#: ``Model.field`` of every field the loader converts, with what a plan may
#: write. ``plan_json_schema`` overrides each one whose shape differs from the
#: model's. A new ``mode="before"`` validator must be listed here.
AUTHORED = frozenset(
    {
        # also a mapping keyed by id, of fields or of `{type, uri}` lists,
        # or the path of a file that holds it
        "Benchmark.software_environments",
        "Benchmark.storage",  # also the endpoint URL alone
        "Benchmark.version",  # a string: see STRING_ONLY
        "Benchmark.benchmark_yaml_spec",  # deprecated; a string: see STRING_ONLY
        "Benchmark.api_version",  # the enum's values: no override
        "Repository.commit",  # a string: see STRING_ONLY
        "Stage.inputs",  # a list of output ids
        "Stage.gather",  # also one mapping, whose `from` may be a list
        "GatherSpec",  # `group_by` also a list of stage ids; no `split_by`
        "Parameter",  # any keys
        "Resources",  # integers also as strings: pydantic coerces them
        "Parameter.values",  # scalars, read as strings
    }
)

#: Fields the schema wants quoted, although the loader converts a number:
#: with a deprecation warning (`version: 1.0`), or silently (`commit: 1234567`).
#: YAML reads an unquoted `1.10` as 1.1 and a hash such as `0123456` or `12e4567`
#: as another number, so the number is not what the author wrote.
STRING_ONLY = frozenset(
    {"Benchmark.version", "Benchmark.benchmark_yaml_spec", "Repository.commit"}
)


class Gate(NamedTuple):
    """A field that only some api versions have.

    ``path`` leads to the field from the top of the plan, with ``*`` for the
    items of a list. The field is there from ``since`` on, and up to but not
    including ``removed``. Outside that range the plan may only leave it
    empty, or leave it null if ``null_only``, as the checks of
    ``Benchmark`` have it. With ``beside``, that holds only where the field
    of that name next to it is set.
    """

    path: str
    since: Optional[APIVersion] = None
    removed: Optional[APIVersion] = None
    null_only: bool = False
    beside: Optional[str] = None

    def open_at(self, version: APIVersion) -> bool:
        return (self.since is None or version >= self.since) and (
            self.removed is None or version < self.removed
        )

    @property
    def message(self) -> str:
        name = self.path.rsplit("/", 1)[-1]
        if self.removed is not None:
            return f"`{name}` was removed in api_version {self.removed.value}."
        assert self.since is not None
        if self.beside is not None:
            name = f"{name}` with `{self.beside}"
        return f"`{name}` requires api_version \u2265 {self.since.value}."


#: The fields ``Benchmark`` checks against the api version of the plan
#: (`requires-api-version` and `removed` in `ob validate plan`). A new check
#: there must be listed here.
GATES = (
    Gate("stages/*/provides", since=APIVersion.V0_7_0),
    Gate("stages/*/gather", since=APIVersion.V0_7_0),
    Gate("stages/*/modules/*/provides", since=APIVersion.V0_7_0),
    Gate("validators", since=APIVersion.V0_8_0, null_only=True),
    Gate("stages/*/outputs/*/validators", since=APIVersion.V0_8_0),
    Gate("stages/*/outputs/*/foreach", since=APIVersion.V0_8_0),
    Gate("stages/*/over", since=APIVersion.V0_8_0, null_only=True),
    Gate("stages/*/inputs", since=APIVersion.V0_8_0, beside="gather"),
    Gate("metric_collectors", removed=APIVersion.V0_8_0),
    Gate("software_environments_metadata", since=APIVersion.V0_9_0),
)

_NULL: Dict[str, Any] = {"type": "null"}
#: What a field holds that is written and not used.
_EMPTY: List[Any] = [None, [], {}, ""]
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


def _closed(gate: Gate) -> Dict[str, Any]:
    """The plan, with the field of ``gate`` left empty.

    ``enum`` and not ``maxItems``, so that editors show ``errorMessage``.
    ``doNotSuggest`` on each key of the path: an editor completes the keys of
    every schema that applies, and would offer these a second time, or offer
    the very field that is closed.
    """
    schema: Dict[str, Any] = {
        "enum": [None] if gate.null_only else _EMPTY,
        "errorMessage": gate.message,
    }
    for depth, key in enumerate(reversed(gate.path.split("/"))):
        if key == "*":
            schema = {"items": schema}
            continue
        schema = {"properties": {key: {**schema, "doNotSuggest": True}}}
        if depth == 0 and gate.beside is not None:
            used = {"not": {"enum": _EMPTY}}
            beside = {"required": [gate.beside], "properties": {gate.beside: used}}
            schema = {"if": beside, "then": schema}
    return schema


def _gates(api_version: Optional[APIVersion]) -> List[Dict[str, Any]]:
    """What ``GATES`` asks of a plan, as the entries of an ``allOf``.

    With ``api_version``, the gates closed at that version. Without, each gate
    under the condition that the plan declares a version where it is closed.
    A plan that declares none has the default of the model.
    """
    if api_version is not None:
        return [_closed(gate) for gate in GATES if not gate.open_at(api_version)]
    default = Benchmark.model_fields["api_version"].default
    rules = []
    for gate in GATES:
        versions = [v for v in APIVersion if not gate.open_at(v)]
        declared: Dict[str, Any] = {
            "properties": {"api_version": {"enum": [v.value for v in versions]}}
        }
        if default not in versions:
            declared["required"] = ["api_version"]
        rules.append({"if": declared, "then": _closed(gate)})
    return rules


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


def plan_json_schema(api_version: Optional[APIVersion] = None) -> Dict[str, Any]:
    """The JSON schema of a plan file, in the version of the specification
    that ``DRAFT`` names.

    A field that an api version does not have is an error (``GATES``). The
    version is the ``api_version`` the plan declares, or ``api_version`` if
    given: the schema then checks any plan as one of that version.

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
    # From api 0.9.0 an environment is a list of `{type, uri}`, and the block
    # may be the path of a file that holds it.
    defs["SoftwareEnvironmentBackend"] = {
        "type": "object",
        "properties": {
            "type": {"enum": ["apptainer", "conda", "docker", "envmodules"]},
            "uri": {"type": "string", "minLength": 1},
        },
        "required": ["type", "uri"],
        "additionalProperties": False,
    }
    top["software_environments"] = _reshape(
        top["software_environments"],
        {
            "type": ["object", "array", "string"],
            "additionalProperties": {
                "anyOf": [
                    _ref("SoftwareEnvironmentById"),
                    {"type": "array", "items": _ref("SoftwareEnvironmentBackend")},
                    _NULL,
                ]
            },
            "items": _ref("SoftwareEnvironment"),
        },
    )

    # `storage: https://...` is the endpoint, with the API and the bucket in
    # the legacy top-level keys.
    storage = defs.pop("Storage")
    top["storage"] = _reshape(
        top["storage"], {**storage, "type": ["object", "string", "null"]}
    )

    # STRING_ONLY: the model's `str | float | int` of the deprecated
    # `benchmark_yaml_spec` is narrowed; `version` and `commit` are strings
    # in the model already.
    top["benchmark_yaml_spec"] = _reshape(
        top["benchmark_yaml_spec"], {"type": ["string", "null"]}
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
    # `group_by` is also a list of stage ids; `split_by` is derived from it.
    spec = defs["GatherSpec"]
    del spec["properties"]["split_by"]
    spec["properties"]["group_by"] = _reshape(
        spec["properties"]["group_by"],
        {
            "type": ["string", "array", "null"],
            "items": _STRING,
            "minItems": 1,
            "uniqueItems": True,
        },
    )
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
            "allOf": _gates(api_version),
            "definitions": defs,
        }
    )
