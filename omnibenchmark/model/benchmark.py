"""Pydantic models for Omnibenchmark."""

import os
import re
import warnings
from enum import Enum
from pathlib import Path
from typing import Any, ClassVar, Dict, List, Optional, Union

import yaml
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    field_validator,
    model_validator,
)
from pydantic import (
    ValidationError as PydanticValidationError,
)

from omnibenchmark.model._merge import merge_dict_list

from ._parsing import convert_pydantic_error_to_parse_error
from .diagnostics import (
    Finding,
    PlanError,
    PlanWarning,
    SourceMap,
    closest,
    did_you_mean,
    load_yaml_with_source_map,
    locate_all,
    located_warnings,
)
from .params import Params, expand_ranges
from .validation import (
    BenchmarkParseError,
    BenchmarkValidator,
    ValidationError,
)


def _is_environment_url(string: str) -> bool:
    """Check if an environment path string is a valid URL using urlparse."""
    from urllib.parse import urlparse

    try:
        result = urlparse(string)
        return all([result.scheme, result.netloc])
    except ValueError:
        return False


# api 0.9.0 environment entries: `{type, uri}` → the SoftwareEnvironment field
# that backend reads. Only conda files and local apptainer images are paths.
_ENV_TYPE_FIELDS = {
    "apptainer": "apptainer",
    "conda": "conda",
    "docker": "docker",
    "envmodules": "envmodule",
}
_ENV_PATH_TYPES = {"apptainer", "conda"}
_ENVS = "software_environments"
_ENVS_META = "software_environments_metadata"
_ENV_META_KEYS = {"name", "description"}


def _within(directory: Path, path: Path) -> bool:
    """Whether ``path`` lies at or below ``directory``."""
    return os.path.commonpath([directory.resolve(), path.resolve()]) == str(
        directory.resolve()
    )


def _read_software_environments(
    data: Dict[str, Any], plan_file: Optional[Path], source_map: SourceMap
) -> Optional[Dict[str, Any]]:
    """The api 0.9.0 environment blocks of a plan, as if written inline.

    From 0.9.0 `software_environments` is either the mapping itself or a path
    to a YAML file holding `software_environments:` (and optionally
    `software_environments_metadata:`). Each environment is a list of
    `{type, uri}`. This reads the included file, checks every entry, and
    rewrites local uris relative to the plan. Returns the two blocks under
    their keys, or None when the plan does not use the 0.9.0 forms.
    """
    try:
        api = APIVersion(str(data.get("api_version", "0.4.0")))
    except ValueError:
        return None  # unknown version: the api_version validator reports it
    is_v09 = api >= APIVersion.V0_9_0

    source, spans = plan_file, source_map
    envs = data.get(_ENVS)
    meta = data.get(_ENVS_META)
    rebase_from: Optional[Path] = None

    def fail(
        message: str, path: str = _ENVS, code: str = "invalid-value"
    ) -> BenchmarkParseError:
        return BenchmarkParseError(
            message=message,
            yaml_file=source,
            yaml_path=path,
            span=spans.lookup(path)[1],
            code=code,
        )

    needs_v09 = "requires-api-version"
    if meta is not None and not is_v09:
        raise fail(
            f"`{_ENVS_META}` requires api_version ≥ 0.9.0.", _ENVS_META, needs_v09
        )

    if isinstance(envs, str):
        if not is_v09:
            raise fail(
                f"`{_ENVS}` as a file path requires api_version ≥ 0.9.0.",
                code=needs_v09,
            )
        if plan_file is None:
            raise fail(
                f"`{_ENVS}: {envs}` includes a file, which needs the plan to be "
                "loaded from a file."
            )
        if meta is not None:
            raise fail(
                f"`{_ENVS_META}` goes in {envs}, beside the definitions.", _ENVS_META
            )
        inc = plan_file.parent / envs
        if not inc.is_file():
            raise fail(
                f"Software environments file not found: {inc}", code="missing-file"
            )
        if not _within(plan_file.parent, inc):
            raise fail(
                f"Software environments file {envs} is outside the plan's "
                "directory. Keep it at or below the plan, so the benchmark "
                "can be archived and moved as one directory."
            )
        inc_data, spans = load_yaml_with_source_map(inc.read_text(), name=str(inc))
        source = inc
        if not isinstance(inc_data, dict) or _ENVS not in inc_data:
            raise fail(f"{inc} must hold a `{_ENVS}:` mapping.", "")
        if isinstance(inc_data[_ENVS], str):
            raise fail(
                f"{inc} names another file ({inc_data[_ENVS]}); an included "
                "environments file must hold the definitions itself."
            )
        if extra := inc_data.keys() - {_ENVS, _ENVS_META}:
            raise fail(
                f"{inc} has unexpected key(s) {sorted(extra)}.", sorted(extra)[0]
            )
        envs, meta = inc_data[_ENVS], inc_data.get(_ENVS_META)
        if inc.parent.resolve() != plan_file.parent.resolve():
            rebase_from = inc.parent

    if not isinstance(envs, dict):
        return None  # absent, or a shape the model validation reports

    shapes = [isinstance(v, list) for v in envs.values()]
    if not is_v09:
        if any(shapes):
            raise fail(
                "Software environments as a list of {type, uri} require "
                "api_version ≥ 0.9.0.",
                code=needs_v09,
            )
        return None
    new_form = (
        "a list of {type, uri}, e.g. `py: [{type: conda, uri: envs/py.yaml}]`, "
        f"with names and descriptions in `{_ENVS_META}`"
    )
    if any(shapes) and not all(shapes):
        raise fail(
            "Software environments mix the two forms. From api_version 0.9.0 "
            f"write each one as {new_form}."
        )
    if not any(shapes):
        if source is not plan_file:
            raise fail(f"In {source}, each software environment is {new_form}.")
        if envs:
            warnings.warn(
                Finding(
                    "This form of `software_environments` is deprecated from "
                    f"api_version 0.9.0. Write each environment as {new_form}.",
                    _ENVS,
                    code="deprecated",
                ),
                PlanWarning,
                stacklevel=2,
            )
        if meta is not None:
            raise fail(
                f"`{_ENVS_META}` goes with the list form of `{_ENVS}`; here "
                "names and descriptions are still inside each environment.",
                _ENVS_META,
            )
        return None

    checked: Dict[str, Any] = {}
    for env_id, entries in envs.items():
        seen: set = set()
        rewritten = []
        for i, entry in enumerate(entries):
            path = f"{_ENVS}.{env_id}[{i}]"
            if not isinstance(entry, dict) or not {"type", "uri"} <= entry.keys():
                raise fail(
                    f"Environment '{env_id}' entry {i} needs `type` and `uri`.", path
                )
            if extra := entry.keys() - {"type", "uri"}:
                raise fail(
                    f"Environment '{env_id}' entry {i} has unexpected key(s) "
                    f"{sorted(extra)}.",
                    path,
                )
            if not isinstance(entry["uri"], str) or not entry["uri"].strip():
                raise fail(
                    f"Environment '{env_id}' entry {i} has no `uri`; give the "
                    "recipe, image or module name as a string.",
                    f"{path}.uri",
                )
            kind, uri = str(entry["type"]), entry["uri"]
            if kind not in _ENV_TYPE_FIELDS:
                raise fail(
                    f"Environment '{env_id}' has unknown backend type '{kind}'; "
                    f"expected one of {sorted(_ENV_TYPE_FIELDS)}"
                    + did_you_mean(kind, sorted(_ENV_TYPE_FIELDS))
                    + ".",
                    f"{path}.type",
                )
            if kind in seen:
                raise fail(
                    f"Environment '{env_id}' lists backend '{kind}' twice.", path
                )
            seen.add(kind)
            if (
                plan_file is not None
                and kind in _ENV_PATH_TYPES
                and not _is_environment_url(uri)
                and not os.path.isabs(uri)
            ):
                # Local paths are written relative to the file they are in;
                # the rest of ob resolves them against the plan directory.
                local = (rebase_from or plan_file.parent) / uri
                if not _within(plan_file.parent, local):
                    raise fail(
                        f"Environment '{env_id}' points outside the plan's "
                        f"directory ({uri}). Keep environment files at or "
                        "below the plan, so the benchmark can be archived and "
                        "moved as one directory.",
                        f"{path}.uri",
                    )
                if rebase_from is not None:
                    uri = os.path.relpath(local, plan_file.parent)
            rewritten.append({"type": kind, "uri": uri})
        checked[env_id] = rewritten

    blocks: Dict[str, Any] = {_ENVS: checked}
    if meta is None:
        return blocks
    if not isinstance(meta, dict):
        raise fail(f"`{_ENVS_META}` must map environment ids to metadata.", _ENVS_META)
    for env_id, fields in meta.items():
        path = f"{_ENVS_META}.{env_id}"
        if env_id not in checked:
            raise fail(
                f"`{_ENVS_META}` describes undeclared environment '{env_id}'"
                + did_you_mean(env_id, sorted(checked))
                + ".",
                path,
            )
        if not isinstance(fields, dict) or not fields.keys() <= _ENV_META_KEYS:
            raise fail(
                f"Metadata for environment '{env_id}' takes only "
                f"{sorted(_ENV_META_KEYS)}.",
                path,
            )
    blocks[_ENVS_META] = meta
    return blocks


def _normalize_software_environments(
    data: Dict[str, Any], plan_file: Optional[Path], source_map: SourceMap
) -> None:
    """Rewrite api 0.9.0 `software_environments` into the form the model reads.

    Done before validation, so everything downstream (and `summary_hash`) sees
    the definitions, never the path of an included file. Descriptions live in
    `software_environments_metadata`, keyed by environment id, outside the hash.
    """
    blocks = _read_software_environments(data, plan_file, source_map)
    if blocks is None:
        return
    data[_ENVS] = {
        env_id: {_ENV_TYPE_FIELDS[e["type"]]: e["uri"] for e in entries}
        for env_id, entries in blocks[_ENVS].items()
    }
    if _ENVS_META in blocks:
        data[_ENVS_META] = blocks[_ENVS_META]


def inline_software_environments(plan_file: Path) -> Optional[str]:
    """The text of a plan with its included environments file written inline,
    or None for a plan that includes none.

    A plan that names a file (`software_environments: shared/environments.yaml`)
    does not load without it. The copies kept in `out/.metadata` and in an
    archive use this text instead: only the including line is replaced, by the
    definitions it stands for, with local uris relative to the plan.
    """
    try:
        text = plan_file.read_text()
        data, source_map = load_yaml_with_source_map(text, name=str(plan_file))
    except (OSError, UnicodeDecodeError, yaml.YAMLError):
        return None
    if not isinstance(data, dict) or not isinstance(data.get(_ENVS), str):
        return None
    blocks = _read_software_environments(data, plan_file, source_map)
    span = source_map.get(_ENVS)
    if blocks is None or span is None:
        return None
    lines = text.splitlines(keepends=True)
    inlined = yaml.safe_dump(blocks, sort_keys=False, default_flow_style=None)
    return "".join(
        lines[: span.line - 1] + [inlined] + lines[span.end_line or span.line :]
    )


# Validators
def validate_non_empty_string(v: str) -> str:
    """Validate that a string is not empty."""
    if not v or not v.strip():
        raise ValueError("must be a non-empty string")
    return v


def validate_non_empty_commit(v: str) -> str:
    """Validate commit hash is not empty."""
    if not v or not v.strip():
        raise ValueError("Commit must be a non-empty string")
    return v


def validate_hex_string(v: str) -> str:
    """Validate that a string is a valid hex string."""
    if not v:
        raise ValueError("must be a valid hexadecimal string")
    try:
        int(v, 16)
    except ValueError:
        raise ValueError("must be a valid hexadecimal string")
    return v


# Enums
class APIVersion(str, Enum):
    """API version enum."""

    V0_1_0 = "0.1.0"
    V0_2_0 = "0.2.0"
    V0_3_0 = "0.3.0"
    V0_4_0 = "0.4.0"
    V0_5_0 = "0.5.0"
    V0_6_0 = "0.6.0"
    V0_7_0 = "0.7.0"
    V0_8_0 = "0.8.0"
    V0_9_0 = "0.9.0"

    @classmethod
    def latest(cls) -> "APIVersion":
        return max(cls)

    @classmethod
    def supported_versions(cls) -> set[str]:
        return {version.value for version in cls}

    # Version gates compare with <, <=, >=. Inherited from str those are
    # lexicographic, which would order "0.10.0" before "0.6.0"; order by parsed
    # components instead. (versioning.Version would do this too, but `model`
    # cannot import `versioning` — that package imports `model` back.)
    # Returning NotImplemented for a plain str would hand the comparison back
    # to str and reinstate the bug silently, so a non-member operand raises.
    @staticmethod
    def _parts(value: object) -> tuple[int, ...]:
        if not isinstance(value, APIVersion):
            raise TypeError(
                f"cannot order APIVersion against {type(value).__name__!r}: "
                f"{value!r} would compare lexicographically. Convert it with "
                "APIVersion(...) first."
            )
        return tuple(int(part) for part in value.value.split("."))

    def __lt__(self, other: object) -> bool:
        return self._parts(self) < self._parts(other)

    def __le__(self, other: object) -> bool:
        return self._parts(self) <= self._parts(other)

    def __gt__(self, other: object) -> bool:
        return self._parts(self) > self._parts(other)

    def __ge__(self, other: object) -> bool:
        return self._parts(self) >= self._parts(other)


# Labels the runtime populates on every node; a stage may not advertise these
# via `Stage.provides` (it would silently clobber the builtin value), and a
# gather may not `group_by` a stage named after one. See 008 §3.5.
#
# TODO(deprecate `dataset`): superseded by an explicit `Stage.provides` label on
# the data stage, which landed with 008 and says the same thing without being
# magic — `dataset` is implicit, inherited, and unavailable as a grouping axis
# (010 §6 Phase 2). Path: emit a deprecation warning when a spec relies on it,
# then drop it from this set at the next major api bump, which also frees
# `dataset` as an ordinary label and stage name. Until then it stays reserved.
_RESERVED_PROVIDES_LABELS = frozenset({"name", "dataset"})
# Stage and module ids (004 §3.13). The leading-digit rule is enforced for every
# id by IdentifiableEntity.
_ID_PATTERN = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
# Output ids are free-form, except what would break `--output id=PATH`.
_BAD_OUTPUT_ID = re.compile(r"[=\s]")


class SoftwareBackendEnum(str, Enum):
    """Software backend types."""

    apptainer = "apptainer"
    conda = "conda"
    docker = "docker"
    envmodules = "envmodules"
    host = "host"
    podman = "podman"


class RepositoryType(str, Enum):
    """Repository types."""

    git = "git"


# Storage API values still accepted for back-compat but no longer advertised
# (e.g. in the generated YAML reference template). Surfaced in the JSON schema as
# `deprecatedEnum` so tooling can distinguish them from supported values.
_DEPRECATED_STORAGE_APIS = frozenset({"MINIO"})
# Marks a field in the JSON schema, so editors warn and do not offer it.
# (`Field(deprecated=True)` would also warn on every read of the attribute.)
_DEPRECATED: Dict[str, Any] = {"deprecated": True}


class StorageAPIEnum(str, Enum):
    """Storage API types. Currently only S3 is supported."""

    s3 = "S3"
    minio = "MINIO"  # Deprecated: MinIO is S3-compatible; use api: S3 with a custom endpoint.

    @classmethod
    def __get_pydantic_json_schema__(cls, core_schema, handler):
        json_schema = handler(core_schema)
        json_schema["deprecatedEnum"] = sorted(_DEPRECATED_STORAGE_APIS)
        return json_schema


# Base models
class IdentifiableEntity(BaseModel):
    """Base class for entities with an ID."""

    id: str = Field(..., description="Unique identifier")

    @field_validator("id")
    @classmethod
    def validate_id_not_starting_with_digit(cls, v: str) -> str:
        if v and v[0].isdigit():
            raise ValueError(
                f"id '{v}' must not start with a digit — "
                "Snakemake rule names are Python identifiers and cannot begin with a number"
            )
        return v


class DescribableEntity(IdentifiableEntity):
    """Base class for entities with ID, name, and description."""

    name: Optional[str] = Field(None, description="Human-readable name")
    description: Optional[str] = Field(None, description="Description of the entity")


class Repository(BaseModel):
    """Repository information."""

    url: str = Field(..., description="Repository URL")
    commit: str = Field(..., description="Commit hash")

    @field_validator("url")
    @classmethod
    def validate_url(cls, v: str) -> str:
        return validate_non_empty_string(v)

    @field_validator("commit", mode="before")
    @classmethod
    def validate_commit(cls, v: Union[str, int, float]) -> str:
        # Convert numeric commit hashes to strings. Yes, they should not be numeric,
        # but we should handle it gracefully.
        v_str = str(v) if not isinstance(v, str) else v
        return validate_non_empty_commit(v_str)

    type: RepositoryType = Field(RepositoryType.git, description="Repository type")
    entrypoint: Optional[str] = Field(
        None,
        description="Named entrypoint key from the module's omnibenchmark.yaml. "
        "Defaults to 'default' when not specified.",
    )

    @field_validator("entrypoint")
    @classmethod
    def validate_entrypoint(cls, v: Optional[str]) -> Optional[str]:
        if v is None:
            return v
        if not v.strip():
            raise ValueError("entrypoint must be a non-empty string if specified")
        return v


class Provenance(BaseModel):
    """Optional lineage metadata. No runtime effect; preserved for tooling."""

    canonical_url: Optional[str] = Field(
        None,
        description="Canonical URL where the authoritative version of this benchmark is published",
    )
    derived_from: Optional[str] = Field(
        None,
        description="Identifier or URL of the benchmark this one was forked/derived from",
    )
    subset_of: Optional[str] = Field(
        None,
        description="summary_hash() of the parent benchmark of which this is a subset",
    )


class Storage(BaseModel):
    """
    Storage configuration for remote storage of benchmark artifacts.
    This is intended for the benchmarker role, since they will have to
    provide the needed credentials to write in the store.
    """

    api: StorageAPIEnum = Field(
        StorageAPIEnum.s3,
        description="Storage API type (currently only S3 is supported)",
    )
    endpoint: str = Field(..., description="Storage endpoint URL")
    bucket_name: Optional[str] = Field(
        None, description="Storage bucket name (only needed if using S3)"
    )

    @field_validator("api", mode="after")
    @classmethod
    def warn_minio_deprecated(cls, v: "StorageAPIEnum") -> "StorageAPIEnum":
        if v == StorageAPIEnum.minio:
            import warnings

            warnings.warn(
                Finding(
                    "Storage api 'MinIO' is deprecated. Use api: S3 with a custom endpoint instead.",
                    "storage.api",
                    code="deprecated",
                ),
                FutureWarning,
                stacklevel=2,
            )
        return v


class Parameter(BaseModel):
    """Parameter definition - supports both CLI args format and key-value dict format.

    Two formats are supported:

    1. Legacy CLI args format (values):
       parameters:
         - values: ["--method", "cosine"]

    2. Key-value dict format (params):
       parameters:
         - method: genie
           threshold: 0.1
         - method: other
           k: [1, 2, 3]  # Expands to 3 runs with k=1, k=2, k=3

    IMPORTANT: In the dict format, any parameter value that is a list will trigger
    implicit Cartesian product expansion. Lists cannot be passed as literal values -
    they are always interpreted as grid expansion parameters.

    Example of Cartesian product:
       parameters:
         - alpha: [0.1, 0.5]  # 2 values
           beta: [1, 2, 3]    # 3 values
       # Expands to 6 parameter combinations: (0.1,1), (0.1,2), (0.1,3), (0.5,1), (0.5,2), (0.5,3)
    """

    id: str = Field(..., description="Parameter ID")
    free_form_keys: ClassVar[bool] = True

    values: Optional[List[str]] = Field(
        None, description="Parameter values as CLI args (legacy format)"
    )
    # NOTE: The 'params' field is an internal representation only. User should never
    # write 'params:' in YAML. When YAML like "method: genie" is parsed, the
    # @model_validator below automatically converts it to
    # params={"method": "genie"} internally.
    params: Optional[Dict[str, Any]] = Field(
        None,
        description="Parameter key-value pairs (supports lists for product expansion)",
    )

    @model_validator(mode="before")
    @classmethod
    def validate_parameter_format(cls, data: Any) -> Any:
        """Validate and normalize parameter format."""
        if isinstance(data, dict):
            has_values = "values" in data and data["values"] is not None
            has_params = "params" in data and data["params"] is not None

            # If neither is provided, check if data itself looks like a param dict
            if not has_values and not has_params:
                # Check if data has keys other than 'id'
                keys = set(data.keys()) - {"id"}
                if keys:
                    # Treat remaining keys as params
                    params_data = {k: data[k] for k in keys}
                    data["params"] = params_data
                    has_params = True

            if not has_values and not has_params:
                raise ValueError(
                    "Parameter must have either 'values' or parameter keys"
                )

            if has_values and has_params:
                raise ValueError(
                    "Parameter cannot have both 'values' and parameter keys"
                )

        return data

    @field_validator("values", mode="before")
    @classmethod
    def validate_values(cls, v: Optional[List[str]]) -> Optional[List[str]]:
        if v is None or not isinstance(v, list):
            return v
        if not v:
            raise ValueError("Parameter values cannot be empty")
        # Convert all values to strings to handle mixed types (float, int, str)
        return [str(val) for val in v]

    @field_validator("params")
    @classmethod
    def validate_params(cls, v: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
        if v is not None and not v:
            raise ValueError("Parameter params cannot be empty")
        return v


class Validator(BaseModel):
    """A validator declared on a stage output (004 §3.14)."""

    script: str = Field(..., description="Validator script, relative to the plan")


class IOFile(IdentifiableEntity):
    """Input/Output file definition."""

    path: str = Field(..., description="File path")
    validators: List[Validator] = Field(
        default_factory=list,
        description="Validators run against this stage output (004 §3.14)",
    )
    foreach: Optional[str] = Field(
        None,
        description=(
            "Name captured from the path's first segment: the module writes one "
            "file per value it chooses, and each feeds its own downstream node "
            "(design 013). Requires api_version ≥ 0.8.0."
        ),
    )

    @field_validator("path")
    @classmethod
    def validate_path(cls, v: str) -> str:
        return validate_non_empty_string(v)

    @model_validator(mode="after")
    def validate_foreach(self) -> "IOFile":
        name = self.foreach
        if name is None:
            return self
        if not _ID_PATTERN.fullmatch(name) or name in ("module", "params"):
            raise ValueError(
                f"Output '{self.id}': foreach '{name}' must be an identifier other "
                f"than 'module' or 'params'."
            )
        # The first segment is the node directory's child, so every descendant
        # directory carries the value (013 §3, rule 2).
        if (
            not self.path.startswith(f"{{{name}}}/")
            or self.path.count(f"{{{name}}}") != 1
        ):
            raise ValueError(
                f"Output '{self.id}': path '{self.path}' must start with "
                f"'{{{name}}}/' and use it only there."
            )
        return self


class InputCollection(BaseModel):
    """Collection of input file IDs."""

    entries: List[str] = Field(..., description="List of input file IDs")


class GatherSpec(BaseModel):
    """A single fan-in: collect nodes producing a shared output id, grouped by
    a stage they descend from (design 010).

    `group_by` is a **stage id** or, from api 0.9.0, a list of them (not a
    label): members are partitioned by which node of the shallowest listed
    stage they descend from, and further by their module and parameters at the
    other listed stages (010 §3.2.2). Omitting it collects every producer into
    one node, which is the shape a `metric_collector` has. `where` is deferred.

    After `Benchmark` validation `group_by` holds the shallowest stage (the
    anchor: group node, parent and label) and `split_by` the rest, sorted.
    `split_by` is not a plan key.
    """

    model_config = ConfigDict(populate_by_name=True)

    from_: str = Field(
        ...,
        alias="from",
        description="Output id to collect. Every node producing it is a member.",
    )
    group_by: Optional[str] = Field(
        None,
        description=(
            "Stage id, or list of stage ids (api >= 0.9.0), to group members "
            "by: one gather node per node of the shallowest listed stage, split "
            "further by module and parameters at the other listed stages. "
            "Omit it for a global gather: every producer collected into one "
            "node, with no group segment in the output path."
        ),
    )
    path: Optional[str] = Field(
        None,
        description=(
            "Directory for the gather node, instead of the generated "
            "`STAGE.module...` one (api >= 0.8.0). A template like an output "
            "path. Relative to the group node's directory with `group_by`, to "
            "the output root without. Two gather nodes may not share one."
        ),
    )
    split_by: List[str] = Field(
        default_factory=list,
        description=(
            "Derived from a `group_by` list, not a plan key: the listed stages "
            "below the anchor, whose module and parameters split a group."
        ),
    )

    @model_validator(mode="before")
    @classmethod
    def group_by_list(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        if "split_by" in data:
            raise ValueError(
                "gather: `split_by` is not a plan key. List the stages in "
                "`group_by` instead: `group_by: [CELLCALL, AMBIENT]`."
            )
        group_by = data.get("group_by")
        if isinstance(group_by, list):
            if not group_by:
                raise ValueError("gather: `group_by` needs at least one stage id")
            if len(set(group_by)) != len(group_by):
                raise ValueError(f"gather: `group_by` repeats a stage: {group_by}")
            # Provisional: Benchmark validation moves the shallowest stage here.
            data = {**data, "group_by": group_by[0], "split_by": group_by[1:]}
        return data


class Resources(BaseModel):
    """Resource requirements for Snakemake rules."""

    cores: Optional[int] = Field(None, description="Number of CPU cores", gt=0)
    mem_mb: Optional[int] = Field(None, description="Memory in megabytes", gt=0)
    disk_mb: Optional[int] = Field(None, description="Disk space in megabytes", gt=0)
    runtime: Optional[int] = Field(
        None, description="Expected runtime in minutes", gt=0
    )
    gpu: Optional[int] = Field(None, description="Number of GPUs", gt=0)

    @model_validator(mode="after")
    def validate_at_least_one_resource(self) -> "Resources":
        if not any([self.cores, self.mem_mb, self.disk_mb, self.runtime, self.gpu]):
            raise ValueError("At least one resource must be specified")
        return self


class SoftwareEnvironment(DescribableEntity):
    """Software environment configuration."""

    #: A plan may write the list as a mapping from id to environment.
    keyed_by_id: ClassVar[bool] = True

    repository: Optional[Repository] = None
    conda: Optional[str] = Field(None, description="Conda environment file path")
    apptainer: Optional[str] = Field(
        None, description="Apptainer/Singularity image path"
    )
    docker: Optional[str] = Field(None, description="Docker image")
    envmodule: Optional[str] = Field(None, description="Environment module name")
    easyconfig: Optional[str] = Field(None, description="EasyBuild config path")

    def backends(self) -> List["SoftwareBackendEnum"]:
        """Backends this environment has a recipe for, in enum order."""
        fields = {
            SoftwareBackendEnum.apptainer: self.apptainer,
            SoftwareBackendEnum.conda: self.conda,
            SoftwareBackendEnum.docker: self.docker,
            SoftwareBackendEnum.podman: self.docker,
            SoftwareBackendEnum.envmodules: self.envmodule,
        }
        return [backend for backend, recipe in fields.items() if recipe]

    @model_validator(mode="after")
    def validate_backend_config(self) -> "SoftwareEnvironment":
        """Ensure at least one backend configuration is provided."""
        # Temporarily disabled to allow benchmark-level validation
        # backends = [
        #     self.conda,
        #     self.apptainer,
        #     self.docker,
        #     self.envmodule,
        #     self.easyconfig,
        # ]
        # if not any(backends):
        #     raise ValueError(
        #         "At least one software backend must be configured (conda, apptainer, docker, envmodule, or easyconfig)"
        #     )
        return self


class ValidatorsConfig(BaseModel):
    """Configuration for output validators.

    Validators are declared on stage outputs (``outputs[].validators``). Each
    receives a single output file path and passes with exit code 0. All
    validators run in ``env``, or in the current environment when ``env`` is
    omitted.
    """

    env: Optional[str] = Field(
        None,
        description=(
            "software_environments id used to run all validators "
            "(default: the current environment)"
        ),
    )


class SoftwareEnvironmentMetadata(BaseModel):
    """Descriptive metadata for one software environment (api ≥ 0.9.0)."""

    name: Optional[str] = Field(None, description="Human-readable name")
    description: Optional[str] = Field(None, description="Human-readable description")


class SoftwareEnvironmentReference(BaseModel):
    """Reference to a software environment."""

    software_environment: Optional[str] = Field(
        None,
        description=(
            "Software environment ID. May be omitted when exactly one "
            "software_environment is declared in the benchmark header; "
            "the sole environment is then used automatically."
        ),
    )


def plan_aliases(data: Any) -> Dict[str, str]:
    """Paths the model sees, mapped to where the plan as written has them.

    ``software_environments`` keyed by id becomes a list, and a ``gather``
    mapping becomes a list of one.
    """
    if not isinstance(data, dict):
        return {}
    aliases: Dict[str, str] = {}
    environments = data.get("software_environments")
    if isinstance(environments, dict):
        for index, env_id in enumerate(environments):
            aliases[f"software_environments[{index}]"] = (
                f"software_environments.{env_id}"
            )
    stages = data.get("stages")
    for index, stage in enumerate(stages if isinstance(stages, list) else []):
        if isinstance(stage, dict) and isinstance(stage.get("gather"), dict):
            aliases[f"stages[{index}].gather[0]"] = f"stages[{index}].gather"
    return aliases


def _legacy_values_message(values: List[str]) -> str:
    """The deprecation for ``values: [--a, 1]``, with the dict form to write."""
    instead = "write the parameters as a mapping instead"
    pairs = [(key[2:], value) for key, value in zip(values[::2], values[1::2])]
    if len(values) % 2 == 0 and all(
        key.startswith("--") and not value.startswith("--")
        for key, value in zip(values[::2], values[1::2])
    ):
        written = "{" + ", ".join(f"{key}: {value}" for key, value in pairs) + "}"
        try:
            reads_back = list(yaml.safe_load(written)) == [key for key, _ in pairs]
        except (yaml.YAMLError, TypeError):
            reads_back = False
        if reads_back:
            instead = f"write `{written}` instead"
    return f"`values: [{', '.join(values)}]` is deprecated; {instead}."


# A range expanding past this many values warns: each value is one node.
_RANGE_WARN_ABOVE = 1000


def _warn_if_disjoint_parameter_keys(
    parameters: Optional[List["Parameter"]], where: Optional[str] = None
) -> None:
    """Warn when parameter list items don't all share the same key set.

    The only safe pattern is items with identical key sets (a grid of values):
        - method: genie     <- same keys in every item
          threshold: 0.1
        - method: other
          threshold: 0.5

    Both fully-disjoint and partially-overlapping key sets are suspicious:
        Wrong (disjoint):           Wrong (partial overlap):
          - selection_type: [...]     - filter_type: [...]
          - number_selected: 2000     - filter_type: [...]
                                        this: ["a", "b"]
    """
    if parameters is None or len(parameters) < 2:
        return

    key_sets = [frozenset(p.params) for p in parameters if p.params is not None]
    if len(key_sets) < 2 or len(set(key_sets)) == 1:
        return

    per_item = [sorted(ks) for ks in key_sets]
    combined = ", ".join(f"{k}: ..." for k in sorted(set().union(*key_sets)))
    warnings.warn(
        Finding(
            f"Parameter list has {len(key_sets)} items with inconsistent keys "
            f"{per_item}. Each item should set the same keys (a grid of "
            f"values). Did you mean one item, `- {{{combined}}}`?",
            where,
            code="inconsistent-parameters",
        ),
        PlanWarning,
        stacklevel=2,
    )


def _warn_if_deprecated_dataset_var(path: str, where: Optional[str] = None) -> None:
    """Warn when an output path still templates on the legacy ``{dataset}``.

    ``{dataset}`` resolves to the *first stage's* module id, which couples every
    downstream filename to it and degenerates to a constant as soon as the first
    stage is a single dispatcher module varying datasets by parameter. ``{module.id}``
    resolves to the current module's own id and has no such coupling.
    """
    if "{dataset}" not in path:
        return
    warnings.warn(
        Finding(
            f"Output path '{path}' uses the deprecated '{{dataset}}' template "
            f"variable. It resolves to the first stage's module id, so it is a "
            f"constant whenever that stage dispatches datasets by parameter. Prefer "
            f"'{{module.id}}' (this module's own id), or '{{params.KEY}}' to name "
            f"outputs after a parameter.",
            where,
            code="deprecated",
        ),
        FutureWarning,
        stacklevel=3,
    )


class Module(DescribableEntity, SoftwareEnvironmentReference):
    """Module definition."""

    repository: Repository = Field(..., description="Module repository")
    software_environment: Optional[str] = Field(
        None, description="Software environment ID"
    )
    parameters: Optional[List[Parameter]] = Field(None, description="Module parameters")
    exclude: Optional[List[str]] = Field(
        None,
        description=(
            "Module IDs this module must not share an execution path with. "
            "Symmetric (declaring it on either module is equivalent), transitive "
            "(applies across non-adjacent stages), and OR over the list (a path "
            "is pruned if it contains this module together with any listed one). "
            "An entry that is no module id prunes nothing and is reported as a warning."
        ),
    )
    requires: Optional[Dict[str, str]] = Field(
        None,
        description=(
            "Lineage gate. Maps label name → required value: this module runs "
            "only on execution paths whose upstream lineage carries every "
            "label at exactly that value (string equality). Labels are "
            "advertised by a stage via `Stage.provides` and valued per node by "
            "`Module.provides`, defaulting to the producing module's id — so "
            "naming a module id here is the common case, not the contract. "
            "Downstream of a fan-in join the lineage is the union over every "
            "branch, so a gate may name a label carried by any of them; a "
            "gather cuts the chain and exposes only its group key. Non-matching "
            "paths prune at DAG-construction time. See docs/design/"
            "008-filtering.md §3.5."
        ),
    )
    provides: Optional[Dict[str, str]] = Field(
        None,
        description=(
            "Explicit benchmark-local label bindings for this module. Maps "
            "label name → value, for labels its stage advertises via "
            "`Stage.provides`. This is the recommended way to source a label "
            "value: it keeps routing out of the module's CLI parameter "
            "contract, so the same module stays reusable across benchmarks "
            "with different label vocabularies. When a label has no binding "
            "here, it defaults to the module id. Requires api_version ≥ 0.7.0."
        ),
    )
    resources: Optional[Resources] = Field(
        None,
        description="Resource requirements (overrides stage-level resources)",
    )
    requires_capabilities: Optional[List[str]] = Field(
        None,
        description=(
            "Host capabilities this module needs (e.g. gpu, large_mem). The "
            "module is pruned unless every listed capability is passed at run "
            "time via --with-capability. Host facts only — not lineage labels."
        ),
    )

    def has_environment_reference(self, env_id: Optional[str] = None) -> bool:
        """Check if module has a software environment reference."""
        if env_id is None:
            return bool(self.software_environment)
        return self.software_environment == env_id


class MetricCollector(DescribableEntity, SoftwareEnvironmentReference):
    """Metric collector definition."""

    repository: Repository = Field(..., description="Repository information")
    software_environment: Optional[str] = Field(
        None, description="Software environment ID"
    )
    inputs: List[Union[str, IOFile]] = Field(..., description="Input files")
    outputs: List[IOFile] = Field(..., description="Output files")
    parameters: Optional[List[Parameter]] = Field(
        None, description="Collector parameters"
    )
    resources: Optional[Resources] = Field(
        None, description="Resource requirements for this collector"
    )

    def has_environment_reference(self, env_id: Optional[str] = None) -> bool:
        """Check if metric collector has a software environment reference."""
        if env_id is None:
            return bool(self.software_environment)
        return self.software_environment == env_id


class Stage(DescribableEntity):
    """Stage definition."""

    modules: List[Module] = Field(..., description="Modules in this stage")
    inputs: Optional[List[InputCollection]] = Field(None, description="Stage inputs")
    outputs: List[IOFile] = Field(..., description="Stage outputs")
    provides: Optional[List[str]] = Field(
        None,
        description=(
            "Lineage labels this stage advertises to downstream modules. For "
            "each label, every node of this stage carries a value, taken from "
            "the module's `provides` binding if present, otherwise the module "
            "id. Downstream modules gate on these labels via `requires:`; "
            "non-matching execution paths prune at DAG-construction time. The "
            "builtin labels `name` and `dataset` are reserved and may not be "
            "declared here. Requires api_version ≥ 0.7.0."
        ),
    )
    resources: Optional[Resources] = Field(
        None, description="Resource requirements for rules in this stage"
    )
    gather: Optional[List[GatherSpec]] = Field(
        None,
        description=(
            "Fan-in specs (design 010): run one module over every node "
            "producing an output id (`from`). `group_by` names an upstream "
            "stage and gives one job per node of it (per module of it below "
            "api_version 0.8.0); without it, one job collects the whole run. "
            "From api_version 0.8.0 a grouped gather sits in its group node's "
            "directory and a global one at the top of the output tree, or in "
            "`path` when given. Written as a mapping `{from, group_by, path}` "
            "or a list of them. Requires api_version ≥ 0.7.0."
        ),
    )
    over: Optional[str] = Field(
        None,
        description=(
            "A `foreach` capture to close (design 013 §3.3): one node per "
            "upstream lineage, its inputs expanded over every captured value. "
            "Keeps every other axis; a gather with `group_by` keeps one. "
            "Requires api_version ≥ 0.8.0."
        ),
    )

    @field_validator("gather", mode="before")
    @classmethod
    def expand_gather_mapping(cls, v):
        """`gather: {group_by: S, from: [a, b]}` is the list form with S on each entry."""
        if not isinstance(v, dict):
            return v
        unknown = set(v) - {"from", "group_by", "path"}
        if unknown:
            raise ValueError(f"gather: unknown keys {sorted(unknown)}")
        froms = v.get("from")
        if not isinstance(froms, list):
            froms = [] if froms is None else [froms]
        if not froms or froms == [""]:
            raise ValueError("gather: `from` needs at least one output id")
        return [
            {
                "from": f,
                "group_by": v.get("group_by"),
                "path": v.get("path"),
            }
            for f in froms
        ]

    @model_validator(mode="after")
    def validate_gather(self) -> "Stage":
        if self.over is not None:
            if self.gather:
                raise ValueError(
                    f"Stage '{self.id}' declares both `over` and `gather`; "
                    f"a stage closes a foreach or groups members, not both."
                )
            if not _ID_PATTERN.fullmatch(self.over):
                raise ValueError(
                    f"Stage '{self.id}': over '{self.over}' must be an identifier."
                )
        if self.gather:
            # One axis per stage — including "no axis": mixing a grouped entry
            # with a global one has no meaning, so {None, "data"} is rejected
            # here just like {"data", "method"}.
            axes = {
                frozenset([spec.group_by, *spec.split_by]) if spec.group_by else None
                for spec in self.gather
            }
            if len(axes) > 1:
                shown = sorted(",".join(sorted(a)) if a else "<global>" for a in axes)
                raise ValueError(
                    f"Stage '{self.id}' has gather entries with differing "
                    f"group_by {shown}. A gather stage has one grouping "
                    f"axis; multiple axes are deferred (design 010 §3.3)."
                )
            if len({spec.path for spec in self.gather}) > 1:
                raise ValueError(
                    f"Stage '{self.id}' has gather entries with differing "
                    f"`path`. A gather node has one directory."
                )
        return self

    @field_validator("outputs")
    @classmethod
    def validate_outputs(cls, v, info):
        """Reject duplicate output ids; warn about old-style full paths."""
        if not v:
            return v

        # Outputs are keyed by id downstream; a duplicate would drop silently.
        ids = [o.id for o in v]
        dupes = sorted({i for i in ids if ids.count(i) > 1})
        if dupes:
            raise ValueError(f"Duplicate output ids in stage: {dupes}")

        for idx, output in enumerate(v):
            # A foreach path needs its leading `{name}/` (design 013).
            path = output.path
            if output.foreach:
                path = path.removeprefix(f"{{{output.foreach}}}/")
            if "/" in path:
                warnings.warn(
                    Finding(
                        f"Output path '{output.path}' contains '/'. "
                        "Full paths are deprecated. Use simple filenames without '/' like 'file.txt' instead.",
                        f"outputs[{idx}].path",
                        token=output.path,
                        code="deprecated",
                        relative=True,
                    ),
                    FutureWarning,
                    stacklevel=2,
                )

        return v

    @field_validator("inputs", mode="before")
    @classmethod
    def validate_inputs(cls, v, info):
        """Convert legacy string format to InputCollection."""
        if v is None or not isinstance(v, list):
            return v

        # Check if all items are strings (non-legacy format: a simple list of input IDs)
        # This should be treated as a single InputCollection with all items
        if all(isinstance(item, str) for item in v):
            return [InputCollection(entries=v)]

        result = []
        for idx, item in enumerate(v):
            # If it's a dict with 'entries' (legacy format with explicit entries field)
            if isinstance(item, dict) and "entries" in item:
                import warnings

                warnings.warn(
                    Finding(
                        "Using 'entries' field in inputs is deprecated. "
                        "Please use a simple list of strings instead: "
                        "inputs: ['data.matrix', 'data.true_labels'] instead of "
                        "inputs: [{entries: ['data.matrix', 'data.true_labels']}]. "
                        "Support for 'entries' will be removed in a future release.",
                        f"inputs[{idx}].entries",
                        code="deprecated",
                        relative=True,
                    ),
                    FutureWarning,
                    stacklevel=2,
                )
                result.append(item)
            # If it's already an InputCollection or other dict, keep as-is
            else:
                result.append(item)

        return result


class Benchmark(DescribableEntity, BenchmarkValidator):
    """Main benchmark definition."""

    @model_validator(mode="after")
    def set_authors_if_missing(self):
        # If authors is missing or empty, set it to [benchmarker]
        if not self.authors or len(self.authors) == 0:
            self.authors = [self.benchmarker]
        return self

    benchmarker: str = Field(..., description="Benchmark author")
    authors: Optional[List[str]] = Field(None, description="List of benchmark authors")
    version: str = Field(..., description="Benchmark version")
    software_backend: SoftwareBackendEnum = Field(..., description="Software backend")
    software_environments: List[SoftwareEnvironment] = Field(
        default_factory=list,
        description="Available software environments (optional for host backend)",
    )
    stages: List[Stage] = Field(..., description="Benchmark stages")
    metric_collectors: Optional[List[MetricCollector]] = Field(
        None,
        description="Metric collectors (deprecated: removed in api_version 0.8.0, use a gather stage)",
        json_schema_extra=_DEPRECATED,
    )
    storage: Optional[Storage] = Field(None, description="Remote storage configuration")
    # Legacy Compatibility Fields - Migration Strategy
    # These fields maintain backward compatibility during the LinkML → Pydantic transition.
    # They're handled via property methods that delegate to the new structured fields.
    # Future consideration: Remove after confirming no external YAML files use these fields.
    storage_api: Optional[StorageAPIEnum] = Field(
        None,
        description="Storage API type (deprecated, use storage.api)",
        json_schema_extra=_DEPRECATED,
    )
    storage_bucket_name: Optional[str] = Field(
        None,
        description="Storage bucket name (deprecated, use storage.bucket_name)",
        json_schema_extra=_DEPRECATED,
    )
    benchmark_yaml_spec: Optional[Union[str, float, int]] = Field(
        None,
        description="Benchmark YAML specification version (deprecated, use api_version)",
        json_schema_extra=_DEPRECATED,
    )
    api_version: APIVersion = Field(APIVersion.V0_4_0, description="API version")
    provenance: Optional[Provenance] = Field(None, description="Lineage metadata")
    validators: Optional[ValidatorsConfig] = Field(
        None, description="Output validators configuration"
    )
    software_environments_metadata: Optional[Dict[str, SoftwareEnvironmentMetadata]] = (
        Field(
            None,
            description=(
                "Name and description per software environment id. Not part "
                "of summary_hash. Requires api_version ≥ 0.9.0."
            ),
        )
    )

    @field_validator("api_version", mode="before")
    @classmethod
    def validate_api_version(cls, v: Union[str, APIVersion]) -> APIVersion:
        """Convert string API version to enum."""
        if isinstance(v, str):
            for version in APIVersion:
                if version.value == v:
                    return version
            # If no match found, raise ValueError
            raise ValueError(f"Invalid API version: {v}")
        return v

    @field_validator("version", mode="before")
    @classmethod
    def validate_version(cls, v: Union[str, int, float], info) -> str:
        """Validate that version follows strict semantic versioning format."""
        # Handle numeric types with deprecation warning
        if isinstance(v, (int, float)):
            warnings.warn(
                Finding(
                    f"Field 'version' should be a string. "
                    f"Found {type(v).__name__} value: {v}. "
                    f"This will not be valid in a future release. "
                    f"Please update your YAML file to use a quoted string.",
                    "version",
                    code="deprecated",
                ),
                FutureWarning,
                stacklevel=4,
            )
            v = str(v)

        if not isinstance(v, str):
            raise ValueError("Version must be a string")

        if not v or not v.strip():
            raise ValueError("Version must be a non-empty string")

        v = v.strip()

        # Match semantic version pattern: x.y.z or x.y
        # No leading zeros allowed (except for "0" itself)
        pattern = r"^(0|[1-9]\d*)\.(0|[1-9]\d*)(?:\.(0|[1-9]\d*))?$"
        if not re.match(pattern, v):
            raise ValueError(
                f"Version '{v}' does not follow strict semantic versioning format. "
                "Expected x.y.z or x.y where x, y, z are non-negative integers without leading zeros."
            )

        return v

    @field_validator("benchmark_yaml_spec", mode="before")
    @classmethod
    def validate_benchmark_yaml_spec(
        cls, v: Optional[Union[str, float, int]], info
    ) -> Optional[str]:
        """Validate benchmark_yaml_spec format if provided."""
        if v is None:
            return v

        if not isinstance(v, str):
            # Allow float/int for backwards compatibility but warn
            if isinstance(v, (float, int)):
                warnings.warn(
                    Finding(
                        f"Field 'benchmark_yaml_spec' should be a string. "
                        f"Found {type(v).__name__} value: {v}. "
                        f"This will not be valid in a future release. "
                        f"Please update your YAML file to use a quoted string.",
                        "benchmark_yaml_spec",
                        code="deprecated",
                    ),
                    FutureWarning,
                    stacklevel=4,
                )
                return str(v)
            else:
                raise ValueError("benchmark_yaml_spec must be a string")

        return v

    # _benchmark_dir: Optional[Path] = None

    @classmethod
    def from_yaml(cls, path_or_content: Union[str, Path]) -> "Benchmark":
        """Load benchmark from YAML file or string content."""
        return cls.from_yaml_with_source_map(path_or_content)[0]

    @classmethod
    def from_yaml_with_source_map(
        cls, path_or_content: Union[str, Path], *, content: Optional[str] = None
    ) -> "tuple[Benchmark, SourceMap]":
        """``from_yaml``, also returning the source map.

        With ``content``, ``path_or_content`` only names the file it came from.
        """
        yaml_file_path = None

        if content is not None:
            yaml_file_path = Path(path_or_content)
        elif isinstance(path_or_content, (str, Path)) and "\n" not in str(
            path_or_content
        ):
            # Treat as file path
            yaml_file_path = Path(path_or_content)
            content = yaml_file_path.read_text()
        else:
            # Treat as YAML content string
            content = str(path_or_content)
        data, source_map = load_yaml_with_source_map(
            content, name=str(yaml_file_path) if yaml_file_path else None
        )

        # An empty YAML document loads as None; every access below would then
        # die with a bare TypeError instead of pointing at the file (#391).
        if data is None:
            raise BenchmarkParseError(
                message=(
                    "The benchmark YAML contains no document. A benchmark "
                    "needs at least an id and a stages list."
                ),
                yaml_file=yaml_file_path,
                original_error=None,
                code="invalid-type",
            )

        source_map = source_map.with_aliases(plan_aliases(data))
        _normalize_software_environments(data, yaml_file_path, source_map)

        # Convert dict-style software_environments to list format
        if "software_environments" in data and isinstance(
            data["software_environments"], dict
        ):
            envs: List[Any] = []
            for env_id, env_config in data["software_environments"].items():
                if env_config is None or isinstance(env_config, dict):
                    env_config = {**(env_config or {}), "id": env_id}
                envs.append(env_config)
            data["software_environments"] = envs

        # Generate parameter IDs for modules. These pre-walks reach the raw
        # YAML values before pydantic can reject them, so a null where a list
        # is expected must be caught here — otherwise it surfaces as a bare
        # "'NoneType' object is not iterable" with no hint of what to fix
        # (#391).
        if "stages" in data:
            if data["stages"] is None:
                raise BenchmarkParseError(
                    message=(
                        "'stages:' has no value (null). Set it to a list of "
                        "stages, e.g.\nstages:\n  - id: my_stage"
                    ),
                    yaml_file=yaml_file_path,
                    yaml_path="stages",
                    span=source_map.get("stages"),
                    original_error=None,
                    code="invalid-type",
                )
            # Anything of the wrong shape is left for pydantic to report.
            stages = data["stages"] if isinstance(data["stages"], list) else []
            for stage_idx, stage in enumerate(stages):
                if stage is None:
                    raise BenchmarkParseError(
                        message=(
                            f"stages[{stage_idx}] has no value (null). Every "
                            "entry under 'stages:' must be a stage mapping."
                        ),
                        yaml_file=yaml_file_path,
                        yaml_path=f"stages[{stage_idx}]",
                        span=source_map.get(f"stages[{stage_idx}]"),
                        original_error=None,
                        code="invalid-type",
                    )
                if isinstance(stage, dict) and "modules" in stage:
                    if stage["modules"] is None:
                        stage_id = stage.get("id", f"<stage index {stage_idx}>")
                        raise BenchmarkParseError(
                            message=(
                                f"Stage '{stage_id}' has 'modules:' with no "
                                "value (null). Set it to a list of modules, "
                                "e.g.\nmodules:\n  - id: my_module"
                            ),
                            yaml_file=yaml_file_path,
                            yaml_path=f"stages[{stage_idx}].modules",
                            span=source_map.get(f"stages[{stage_idx}].modules"),
                            stage_id=stage_id,
                            original_error=None,
                            code="invalid-type",
                        )
                    modules = stage["modules"]
                    for module_idx, module in enumerate(
                        modules if isinstance(modules, list) else []
                    ):
                        if isinstance(module, dict) and isinstance(
                            module.get("parameters"), list
                        ):
                            for param_idx, param in enumerate(module["parameters"]):
                                if not isinstance(param, dict):
                                    continue
                                legacy = isinstance(param.get("values"), list)
                                # Emit deprecation warning for old 'values' format
                                if legacy:
                                    # Convert all parameter values to strings to handle mixed types (float, int, str)
                                    param["values"] = [str(v) for v in param["values"]]

                                    from omnibenchmark.formatting import (
                                        format_yaml_warning,
                                    )
                                    from omnibenchmark.logging import logger

                                    stage_id = stage.get(
                                        "id", f"<stage index {stage_idx}>"
                                    )
                                    module_id = module.get(
                                        "id", f"<module index {module_idx}>"
                                    )
                                    where = f"stages[{stage_idx}].modules[{module_idx}].parameters[{param_idx}]"
                                    message = _legacy_values_message(param["values"])
                                    span = source_map.get(
                                        f"{where}.values"
                                    ) or source_map.get(where)
                                    logger.warning(
                                        format_yaml_warning(
                                            message=message,
                                            yaml_file=yaml_file_path,
                                            line_number=span.line if span else None,
                                            stage_id=stage_id,
                                            module_id=module_id,
                                        ),
                                        extra={
                                            "finding": Finding(
                                                message,
                                                f"{where}.values",
                                                code="deprecated",
                                            )
                                        },
                                    )

                                if "id" not in param:
                                    # Generate a hash-based ID from the parameter
                                    import hashlib

                                    try:
                                        if legacy:
                                            # Legacy format: hash the values
                                            param_str = str(sorted(param["values"]))
                                        else:
                                            # New format: hash the entire param dict (excluding 'id')
                                            param_items = sorted(
                                                (k, v)
                                                for k, v in param.items()
                                                if k != "id"
                                            )
                                            param_str = str(param_items)

                                        param["id"] = hashlib.sha256(
                                            param_str.encode()
                                        ).hexdigest()[:8]
                                    except Exception as e:
                                        # Provide detailed error information
                                        stage_id = stage.get(
                                            "id", f"<stage index {stage_idx}>"
                                        )
                                        module_id = module.get(
                                            "id", f"<module index {module_idx}>"
                                        )

                                        where = f"stages[{stage_idx}].modules[{module_idx}].parameters[{param_idx}]"
                                        # Raise a BenchmarkParseError with all context information
                                        # The CLI layer will handle formatting
                                        raise BenchmarkParseError(
                                            message="Failed to process parameter values",
                                            yaml_file=yaml_file_path,
                                            yaml_path=where,
                                            span=source_map.get(where),
                                            stage_id=stage_id,
                                            module_id=module_id,
                                            parameter_index=param_idx,
                                            values=param.get("values"),
                                            original_error=e,
                                        ) from e

        # Convert string storage to Storage object and handle backward compatibility
        if "storage" in data:
            # Detect if using old format (top-level storage_api or storage_bucket_name)
            has_old_format_fields = (
                "storage_api" in data or "storage_bucket_name" in data
            )
            is_storage_dict = isinstance(data["storage"], dict)

            if isinstance(data["storage"], str):
                # Old format: storage: "https://endpoint.url"
                if not has_old_format_fields:
                    # Allow old format without storage_api/storage_bucket_name (use defaults)
                    pass
                storage_dict = {
                    "api": data.get("storage_api", "S3"),
                    "endpoint": data["storage"],
                }
                if "storage_bucket_name" in data:
                    storage_dict["bucket_name"] = data["storage_bucket_name"]
                data["storage"] = storage_dict
            elif is_storage_dict:
                # New format: storage: {endpoint, api, bucket_name}
                # Check for mixed format (both new dict and old top-level fields)
                if has_old_format_fields:
                    # Reject mixed format
                    raise BenchmarkParseError(
                        message="Mixed storage format detected. Use either old format (storage: 'url', storage_api: 'S3', storage_bucket_name: 'name') OR new format (storage: {endpoint: 'url', api: 'S3', bucket_name: 'name'}), but not both.",
                        yaml_file=yaml_file_path,
                        yaml_path="storage",
                        span=source_map.get("storage"),
                        original_error=None,
                    )

        try:
            with located_warnings(source_map):
                model = cls.model_validate(data)
            return model, source_map
        except ValidationError as e:
            e.diagnostics = locate_all(e.messages, source_map, yaml_file_path)
            raise
        except PydanticValidationError as e:
            # Convert Pydantic validation error to BenchmarkParseError with context
            parse_error = convert_pydantic_error_to_parse_error(
                e, data, source_map, yaml_file_path
            )
            raise parse_error from e

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "Benchmark":
        """Create benchmark from dictionary."""
        return cls(**data)

    def merge_with(self, other: "Benchmark") -> "Benchmark":
        """Merge this benchmark with another benchmark."""
        # Create a new benchmark with combined data
        merged_data = self.model_dump()
        other_data = other.model_dump()

        # Update with other's data (other takes precedence for scalar fields)
        for key, value in other_data.items():
            if key in ["stages", "metric_collectors", "software_environments"]:
                # For list fields, combine them
                if key == "stages":
                    existing_stages = {
                        stage["id"]: stage for stage in merged_data.get(key, [])
                    }
                    other_stages = {
                        stage["id"]: stage for stage in other_data.get(key, [])
                    }
                    existing_stages.update(other_stages)
                    merged_data[key] = list(existing_stages.values())
                elif key == "metric_collectors":
                    existing_collectors = {
                        mc["id"]: mc for mc in merged_data.get(key, [])
                    }
                    other_collectors = {mc["id"]: mc for mc in other_data.get(key, [])}
                    existing_collectors.update(other_collectors)
                    merged_data[key] = list(existing_collectors.values())
                elif key == "software_environments":
                    existing_envs = {env["id"]: env for env in merged_data.get(key, [])}
                    other_envs = {env["id"]: env for env in other_data.get(key, [])}
                    existing_envs.update(other_envs)
                    merged_data[key] = list(existing_envs.values())
            else:
                # For scalar fields, other takes precedence if not None
                if value is not None:
                    merged_data[key] = value

        return Benchmark(**merged_data)

    # Optional storage, with API compatibility
    # (Methods moved to StorageAccessors mixin)

    # API migration

    # TODO: are we using this?
    def upgrade_to_latest(self) -> "Benchmark":
        """Upgrade benchmark to latest API version."""
        # Check current version from either field
        current_version = getattr(self, "benchmark_yaml_spec", None) or str(
            self.api_version
        )
        latest_version = APIVersion.latest()

        if current_version == latest_version:
            return self

        # Create upgraded version
        data = self.model_dump()
        data["api_version"] = latest_version
        data["benchmark_yaml_spec"] = latest_version

        return Benchmark(**data)

    # Compatibility methods for LinkMLConverter interface
    # They can be removed when API migration is complete

    # TODO: deprecate if not in use.
    def get_storage_api(self) -> Optional[str]:
        """Get storage API with backward compatibility."""
        if self.storage and self.storage.api:
            return str(self.storage.api.value)
        return str(self.storage_api.value) if self.storage_api else None

    def get_storage_bucket_name(self) -> Optional[str]:
        """Get storage bucket name with backward compatibility."""
        if self.storage and self.storage.bucket_name:
            return self.storage.bucket_name
        return self.storage_bucket_name

    def get_storage_endpoint(self) -> Optional[str]:
        """Get storage endpoint."""
        if self.storage and self.storage.endpoint:
            return self.storage.endpoint
        return None

    def get_name(self) -> str:
        """Get name of the benchmark."""
        return self.name if self.name else self.id

    def get_version(self) -> str:
        """Get version of the benchmark."""
        return self.version

    def get_author(self) -> str:
        """Get author of the benchmark."""
        return self.benchmarker

    def summary_hash(self) -> str:
        """Stable SHA-256 hash of execution-relevant fields.

        Follows the same canonicalize-then-hash convention as Params: the
        fields that determine execution (id, software_backend,
        software_environments, stages, metric_collectors) are serialised to
        canonical JSON (sorted keys, sorted list elements where order is
        insignificant) and hashed with SHA-256.

        Excluded: benchmarker, authors, description, version (already part
        of the storage version string per design/003-storage.md), storage
        config, api_version, and provenance. Output ``validators`` are excluded
        too: they read outputs and never change them, so adding one must not
        change the hash (004 §3.14).

        Returns the full 64-character hex digest.  Use [:8] for the short
        form that matches the convention in Params.hash_short().
        """
        import json as _json
        import hashlib as _hashlib

        _EXEC_FIELDS = (
            "id",
            "software_backend",
            "software_environments",
            "stages",
            "metric_collectors",
        )
        _OMIT_ALWAYS = {
            "name",
            "description",
            "benchmarker",
            "authors",
            "version",
            "storage",
            "storage_api",
            "storage_bucket_name",
            "api_version",
            "benchmark_yaml_spec",
            "provenance",
        }

        raw = self.model_dump(mode="json")
        execution = {k: v for k, v in raw.items() if k in _EXEC_FIELDS}
        entities = (execution.get("stages") or []) + (
            execution.get("metric_collectors") or []
        )
        for entity in entities:
            if entity.get("over") is None:
                entity.pop("over", None)
            for io in (entity.get("inputs") or []) + (entity.get("outputs") or []):
                if isinstance(io, dict):
                    io.pop("validators", None)
                    # An unset foreach must not move the hash of existing plans.
                    if io.get("foreach") is None:
                        io.pop("foreach", None)
            # Unset, it must not change the hash of plans written before it.
            for spec in entity.get("gather") or []:
                if not spec.get("split_by"):
                    spec.pop("split_by", None)
        canonical = _json.dumps(execution, sort_keys=True)
        return _hashlib.sha256(canonical.encode()).hexdigest()

    def get_software_backend(self) -> SoftwareBackendEnum:
        """Get software backend of the benchmark."""
        return self.software_backend

    def get_software_environments(self) -> Dict[str, SoftwareEnvironment]:
        """Get software environments as a dict."""
        return {env.id: env for env in self.software_environments}

    def get_validators_config(self) -> Optional["ValidatorsConfig"]:
        """Get the output validators configuration, if declared."""
        return self.validators

    def get_stages(self) -> Dict[str, Stage]:
        """Get benchmark stages as a dict."""
        return {stage.id: stage for stage in self.stages}

    def get_stage(self, stage_id: str) -> Optional[Stage]:
        """Get stage by stage_id."""
        stages = self.get_stages()
        return stages.get(stage_id)

    def get_stages_by_output(self, output_id: str) -> List[Stage]:
        """All stages declaring an output with output_id, in declaration order.

        Multiple stages may share an output id (the shared-output-id contract,
        design 010): a `gather.from` collects every producer. Returns every
        producing stage, deduped by stage id, declaration order preserved.
        Empty list if none produce it — the caller's "unknown output" signal.
        """
        seen: set = set()
        result: List[Stage] = []
        for stage in self.stages:
            if stage.id not in seen and any(o.id == output_id for o in stage.outputs):
                seen.add(stage.id)
                result.append(stage)
        return result

    def get_modules_by_stage(self, stage: Union[str, Stage]) -> Dict[str, Module]:
        """Get modules by stage/stage_id."""
        if isinstance(stage, str):
            stage_obj = self.get_stage(stage)
            if not stage_obj:
                return {}
            return {module.id: module for module in stage_obj.modules}
        return {module.id: module for module in stage.modules}

    def get_stage_implicit_inputs(self, stage: Union[str, Stage]) -> List[List[str]]:
        """Get implicit inputs of a stage by stage/stage_id.

        A gather stage consumes its `gather.from` output ids without declaring
        them under `inputs:` (design 010); they are included here as one extra
        entries group so every topology consumer (stage_adjacency → mermaid/
        dot/obeditor, the legacy DAGBuilder) sees the dependency.
        """
        if isinstance(stage, str):
            stage_obj = self.get_stage(stage)
            if stage_obj is None:
                return []
            stage = stage_obj
        groups = [input_col.entries for input_col in (stage.inputs or [])]
        gather_ids = [spec.from_ for spec in (stage.gather or [])]
        if gather_ids:
            groups.append(gather_ids)
        return groups

    def get_explicit_inputs(self, input_ids: List[str]) -> Dict[str, str]:
        """Get explicit inputs of a stage by input_id(s)."""
        all_stages_outputs: List[Dict[str, str]] = []
        for stage in self.stages:
            stage_outputs = self.get_stage_outputs(stage)
            # Resolve {stage} eagerly here; leave every other placeholder
            # ({input}, {module}, {params.*}, {dataset}, {name}, {module.*})
            # for the per-node template engine. We use str.replace rather than
            # str.format so dotted placeholders like {params.n_components}
            # pass through untouched instead of triggering attribute lookup.
            stage_outputs = {
                key: value.replace("{stage}", stage.id)
                for key, value in stage_outputs.items()
            }
            all_stages_outputs.append(stage_outputs)

        # Merge all stage outputs
        all_outputs = merge_dict_list(all_stages_outputs)

        result: Dict[str, str] = {}
        for input_id in input_ids:
            if input_id in all_outputs:
                result[input_id] = all_outputs[input_id]
            else:
                # Default to a placeholder
                result[input_id] = "{input_id}"

        return result

    def get_stage_outputs(self, stage: Union[str, Stage]) -> Dict[str, str]:
        """Get outputs of a stage by stage/stage_id."""
        if isinstance(stage, str):
            stage_obj = self.get_stage(stage)
            if not stage_obj:
                return {}
            stage = stage_obj

        flat = self.api_version >= APIVersion.V0_8_0  # 007 §3.1
        return {
            output.id: expand_output_path(output, flat=flat) for output in stage.outputs
        }

    def _resolve_module_attr(self, module: Union[str, Module], attr: str):
        """Resolve a module attribute by module/module_id."""
        module_obj = (
            module if isinstance(module, Module) else self.get_modules().get(module)
        )
        return getattr(module_obj, attr, None) if module_obj else None

    def get_module_excludes(self, module: Union[str, Module]) -> Optional[List[str]]:
        """Get module excludes by module/module_id."""
        match module:
            case str():
                module_obj = self.get_modules().get(module)
                if not module_obj or not module_obj.exclude:
                    return None
                return module_obj.exclude
            case Module():
                if not module.exclude:
                    return None
                return module.exclude

    def get_module_parameters(self, module: Union[str, Module]) -> Optional[List[Any]]:
        """Get module parameters by module/module_id."""
        module_obj = (
            module if isinstance(module, Module) else self.get_modules().get(module)
        )
        if not module_obj or not module_obj.parameters:
            return None

        result: List[Any] = []
        for p in module_obj.parameters:
            result.extend(Params.expand_from_parameter(p, module_obj.id))

        return result

    def get_module_repository(self, module: Union[str, Module]) -> Optional[Repository]:
        """Get module repository by module/module_id."""
        return self._resolve_module_attr(module, "repository")

    def get_module_environment(self, module: Union[str, Module]) -> Optional[str]:
        """Get module software environment by module/module_id."""
        return self._resolve_module_attr(module, "software_environment")

    def get_metric_collectors(self) -> List[MetricCollector]:
        """Get metric collectors."""
        return self.metric_collectors or []

    def is_initial(self, stage: Stage) -> bool:
        """Whether a stage declares no `inputs:`. Legacy planner only.

        This conflates two questions that only coincide for a stage with no
        `gather:`. "Has no upstream producers" is `get_stage_implicit_inputs`,
        which folds in `gather.from` — a gather is not a root. "Roots its own
        output tree" is `node.parent_id is None` on the resolved node — a gather
        is. Callers wanting either should ask directly; this survives only for
        `core/_graph.py`, and goes away with it.
        """
        return stage.inputs is None or len(stage.inputs) == 0

    def get_outputs(self) -> Dict[str, IOFile]:
        """Get all outputs from all stages."""
        outputs: Dict[str, IOFile] = {}
        for stage in self.stages:
            for output in stage.outputs:
                outputs[output.id] = output
        return outputs

    def get_modules(self) -> Dict[str, Module]:
        """Get all modules from all stages."""
        modules: Dict[str, Module] = {}
        for stage in self.stages:
            for module in stage.modules:
                modules[module.id] = module
        return modules

    def get_easyconfigs(self) -> List[Optional[str]]:
        """Get easyconfigs from software environments."""
        return [env.easyconfig for env in self.software_environments]

    def get_conda_envs(self) -> List[Optional[str]]:
        """Get conda environment files from software environments."""
        return [env.conda for env in self.software_environments]

    # Validations

    @model_validator(mode="after")
    def validate_model_structure_post_init(self) -> "Benchmark":
        """Validate pure model structure after initialization (no execution context).

        Every failing rule is reported, not only the first.
        """
        errors: List[Finding] = []

        def fail(
            message: str,
            path: Optional[str] = None,
            *,
            token: Optional[str] = None,
            code: str = "invalid-value",
            suggestion: Optional[str] = None,
            field: Optional[str] = None,
            key: bool = False,
        ) -> None:
            errors.append(
                Finding(
                    message,
                    path,
                    token=token,
                    code=code,
                    suggestion=suggestion,
                    field=field,
                    key=key,
                )
            )

        # When exactly one software_environment is declared, auto-fill it for any
        # module / collector that did not specify one explicitly.
        if len(self.software_environments) == 1:
            sole_env_id = self.software_environments[0].id
            for stage in self.stages:
                for module in stage.modules:
                    if module.software_environment is None:
                        module.software_environment = sole_env_id
            if self.metric_collectors:
                for collector in self.metric_collectors:
                    if collector.software_environment is None:
                        collector.software_environment = sole_env_id

        # Gate api_version-introduced fields. `Stage.provides`, `Module.provides`
        # and `Stage.gather` were introduced in 0.7.0 and must not be used by
        # older specs.
        if self.api_version < APIVersion.V0_7_0:
            for i, stage in enumerate(self.stages):
                if stage.provides:
                    fail(
                        f"Stage '{stage.id}' uses `provides`, which requires "
                        f"api_version ≥ 0.7.0 (this benchmark declares "
                        f"{self.api_version.value}).",
                        f"stages[{i}].provides",
                        code="requires-api-version",
                    )
                if stage.gather:
                    fail(
                        f"Stage '{stage.id}' uses `gather`, which requires "
                        f"api_version ≥ 0.7.0 (this benchmark declares "
                        f"{self.api_version.value}).",
                        f"stages[{i}].gather",
                        code="requires-api-version",
                    )
                for j, module in enumerate(stage.modules):
                    if module.provides:
                        fail(
                            f"Module '{module.id}' uses `provides`, which "
                            f"requires api_version ≥ 0.7.0 (this benchmark "
                            f"declares {self.api_version.value}).",
                            f"stages[{i}].modules[{j}].provides",
                            code="requires-api-version",
                        )

        # 0.8.0 replaces metric collectors with gather stages (010 §3.6).
        if self.metric_collectors and self.api_version >= APIVersion.V0_8_0:
            ids = ", ".join(c.id for c in self.metric_collectors)
            fail(
                f"`metric_collectors` ({ids}) were removed in api_version 0.8.0; "
                f"use a stage with `gather:` instead (design 010 §3.6).",
                "metric_collectors",
                code="removed",
            )

        for collector in self.metric_collectors or []:
            files = collector.outputs + [
                i for i in collector.inputs if isinstance(i, IOFile)
            ]
            if any(f.validators for f in files):
                fail(
                    f"Metric collector '{collector.id}' declares `validators`; "
                    f"validators apply to stage outputs only."
                )

        # Validators key by output id, which only named outputs (0.8.0) pin down.
        declares_validator = any(
            o.validators for stage in self.stages for o in stage.outputs
        )
        if (
            self.validators or declares_validator
        ) and self.api_version < APIVersion.V0_8_0:
            fail(
                f"`validators` requires api_version ≥ 0.8.0 (this benchmark "
                f"declares {self.api_version.value}).",
                "validators" if self.validators else "stages",
                code="requires-api-version",
            )

        # `{a..b}` ranges in parameter values expand to lists from 0.9.0;
        # older plans keep such strings literal. Legacy `values:` is not expanded.
        if self.api_version >= APIVersion.V0_9_0:
            for i, stage in enumerate(self.stages):
                for j, module in enumerate(stage.modules):
                    for k, param in enumerate(module.parameters or []):
                        for key, value in (param.params or {}).items():
                            where = f"stages[{i}].modules[{j}].parameters[{k}].{key}"
                            try:
                                expanded = expand_ranges(value)
                            except ValueError as e:
                                fail(
                                    f"Module '{module.id}', parameter '{key}': {e}",
                                    where,
                                )
                                continue
                            if expanded != value and len(expanded) > _RANGE_WARN_ABOVE:
                                warnings.warn(
                                    Finding(
                                        f"Module '{module.id}', parameter '{key}' "
                                        f"expands to {len(expanded)} values, one "
                                        f"node each.",
                                        where,
                                        code="large-range",
                                    ),
                                    PlanWarning,
                                    stacklevel=2,
                                )
                            assert param.params is not None
                            param.params[key] = expanded

        # Node ids join stage and module ids with `-` and `.`; keeping those out
        # of the ids makes a node id parse back into its segments. Enforced from
        # 0.8.0, a warning before so existing plans keep loading. See 004 §3.13.
        for entity, kind, path in [
            (s, "Stage", f"stages[{i}].id") for i, s in enumerate(self.stages)
        ] + [
            (m, "Module", f"stages[{i}].modules[{j}].id")
            for i, s in enumerate(self.stages)
            for j, m in enumerate(s.modules)
        ]:
            if _ID_PATTERN.fullmatch(entity.id):
                continue
            msg = (
                f"{kind} id '{entity.id}' may only contain letters, digits "
                f"and underscores."
            )
            # Whitespace breaks the generated rules at every api version (#402).
            if self.api_version >= APIVersion.V0_8_0 or re.search(r"\s", entity.id):
                fail(msg, path, code="invalid-id")
                continue
            warnings.warn(
                Finding(
                    f"{msg} This becomes an error at api_version 0.8.0.",
                    path,
                    code="invalid-id",
                ),
                FutureWarning,
                stacklevel=2,
            )

        # Output ids reach modules as `--output id=PATH` (009 §3.2) and as
        # `--<id>` input flags downstream, nowhere else, so only `=` and
        # whitespace are out.
        if self.api_version >= APIVersion.V0_8_0:
            for i, s in enumerate(self.stages):
                for k, o in enumerate(s.outputs or []):
                    if _BAD_OUTPUT_ID.search(o.id):
                        fail(
                            f"Output id '{o.id}' may not contain '=' or whitespace.",
                            f"stages[{i}].outputs[{k}].id",
                            code="invalid-id",
                        )

        # `foreach` outputs (design 013): 0.8.0+, one per stage, stages only.
        for c in self.metric_collectors or []:
            for o in c.outputs or []:
                if o.foreach:
                    fail(f"Output '{o.id}': metric collectors cannot declare foreach.")
        for i, stage in enumerate(self.stages):
            foreach = [o for o in stage.outputs or [] if o.foreach]
            if foreach and self.api_version < APIVersion.V0_8_0:
                fail(
                    f"Stage '{stage.id}' uses `foreach`, which requires "
                    f"api_version ≥ 0.8.0 (this benchmark declares "
                    f"{self.api_version.value}).",
                    f"stages[{i}].outputs",
                    code="requires-api-version",
                )
            if len(foreach) > 1:
                fail(
                    f"Stage '{stage.id}' declares foreach on "
                    f"{', '.join(o.id for o in foreach)}; at most one is allowed.",
                    f"stages[{i}].outputs",
                )
        captures = {
            o.foreach for s in self.stages for o in s.outputs or [] if o.foreach
        }
        for i, stage in enumerate(self.stages):
            if stage.over is None:
                continue
            over = f"stages[{i}].over"
            if self.api_version < APIVersion.V0_8_0:
                fail(
                    f"Stage '{stage.id}' uses `over`, which requires "
                    f"api_version ≥ 0.8.0 (this benchmark declares "
                    f"{self.api_version.value}).",
                    over,
                    code="requires-api-version",
                )
            elif stage.over not in captures:
                fail(
                    f"Stage '{stage.id}': over '{stage.over}' names no `foreach` "
                    f"capture; declared: {sorted(captures) or 'none'}.",
                    over,
                    token=stage.over,
                    code="unknown-capture",
                    suggestion=closest(stage.over, sorted(captures)),
                )
            elif not stage.inputs:
                fail(
                    f"Stage '{stage.id}' declares `over` but no inputs; there is "
                    f"nothing to expand.",
                    over,
                )

        for i, stage in enumerate(self.stages):
            for j, module in enumerate(stage.modules):
                _warn_if_disjoint_parameter_keys(
                    module.parameters, f"stages[{i}].modules[{j}].parameters"
                )
        for k, collector in enumerate(self.metric_collectors or []):
            _warn_if_disjoint_parameter_keys(
                collector.parameters, f"metric_collectors[{k}].parameters"
            )

        # Below 0.5 `--name` is the dataset id, so downstream modules write
        # `{dataset}`-named files and the template is still the right one.
        if self.api_version >= APIVersion.V0_5_0:
            for i, stage in enumerate(self.stages):
                for k, output in enumerate(stage.outputs or []):
                    _warn_if_deprecated_dataset_var(
                        output.path, f"stages[{i}].outputs[{k}].path"
                    )

        # The runtime auto-populates `name` (current module id) and `dataset`
        # (root dataset identity) on every node; letting a stage advertise
        # either would silently clobber the user's value and make a downstream
        # `requires:` gate on an accident of propagation. See 008 §3.5.
        for i, stage in enumerate(self.stages):
            for label in stage.provides or []:
                if label in _RESERVED_PROVIDES_LABELS:
                    fail(
                        f"Stage '{stage.id}' declares reserved label "
                        f"'{label}' in `provides`. '{label}' is a builtin "
                        f"populated by the runtime; choose another name.",
                        f"stages[{i}].provides",
                        token=label,
                        code="reserved-label",
                    )

        # A gather groups by a stage id and binds a label of that name to the
        # ancestor module id (010 §3.3), so stage ids and label names share one
        # namespace. A `provides` label named after a stage would carry that
        # stage's module id after the cut and the module's own binding before
        # it, and a downstream `requires:` would match on one side and prune
        # silently on the other. Keeping the two namespaces disjoint removes the
        # whole class instead of special-casing the gather. See 008 §3.5.
        stage_ids = {stage.id for stage in self.stages}
        for i, stage in enumerate(self.stages):
            for label in stage.provides or []:
                if label in stage_ids:
                    fail(
                        f"Stage '{stage.id}' declares label '{label}' in "
                        f"`provides`, but '{label}' is also a stage id. "
                        f"Hint: rename the label.",
                        f"stages[{i}].provides",
                        token=label,
                        code="reserved-label",
                    )

        # A label names an axis, and one stage defines it. Two stages declaring
        # the same label leaves its value dependent on where you are standing:
        # on a chain the later stage silently overwrites the earlier, and on a
        # fan-in join the branches disagree with no non-arbitrary winner (the
        # "primary" branch is a topological accident, not something the author
        # can predict). Rejecting the declaration keeps the join's label union
        # well-defined and reports the problem where it was written. See 008
        # §3.5 "Label ownership".
        label_owner: Dict[str, str] = {}
        for i, stage in enumerate(self.stages):
            for label in stage.provides or []:
                owner = label_owner.setdefault(label, stage.id)
                if owner != stage.id:
                    fail(
                        f"Stage '{stage.id}' declares label '{label}' in "
                        f"`provides`, but stage '{owner}' already declares it. "
                        f"A label is owned by exactly one stage; rename one of "
                        f"them.",
                        f"stages[{i}].provides",
                        token=label,
                        code="duplicate-label",
                    )

        # A module can only bind a label its stage advertises. A `provides` key
        # absent from `stage.provides` is never consulted at resolution time
        # (`_resolve_label_value` iterates the stage's labels), so it would
        # silently fall through to the module_id default and break a downstream
        # `requires:` gate with no diagnostic. See 008 §2 (no silent absence).
        for i, stage in enumerate(self.stages):
            declared = set(stage.provides or [])
            for j, module in enumerate(stage.modules):
                for label in module.provides or {}:
                    if label not in declared:
                        fail(
                            f"Module '{module.id}' binds label '{label}' in "
                            f"`provides`, but stage '{stage.id}' does not "
                            f"declare it. Add '{label}' to the stage's "
                            f"`provides` list or fix the key.",
                            f"stages[{i}].modules[{j}].provides",
                            token=label,
                            key=True,
                            code="unknown-label",
                            suggestion=closest(label, sorted(declared)),
                        )

        # A `requires` key must be a label some node can carry: one a stage
        # declares in `provides`, a builtin (`name`, `dataset`), or the stage
        # a gather groups by, which the gather binds as its group key (010
        # §3.3). Any other key matches no lineage, so the module would be
        # pruned everywhere with no diagnostic. See 008 §2 (no silent
        # absence).
        group_keys = {
            spec.group_by
            for stage in self.stages
            for spec in stage.gather or []
            if spec.group_by
        }
        known_labels = (
            {label for stage in self.stages for label in stage.provides or []}
            | _RESERVED_PROVIDES_LABELS
            | group_keys
        )
        for i, stage in enumerate(self.stages):
            for j, module in enumerate(stage.modules):
                for label in module.requires or {}:
                    if label in known_labels:
                        continue
                    why = (
                        f"'{label}' is a stage, and a stage id is a label "
                        f"only below a gather with `group_by: {label}`"
                        if label in stage_ids
                        else "which no stage declares in `provides`"
                        + did_you_mean(label, sorted(known_labels))
                    )
                    fail(
                        f"Module '{module.id}' requires label '{label}': "
                        f"{why}. The module would run on no lineage.",
                        f"stages[{i}].modules[{j}].requires",
                        token=label,
                        key=True,
                        code="unknown-label",
                        suggestion=(
                            None
                            if label in stage_ids
                            else closest(label, sorted(known_labels))
                        ),
                    )

        # An `exclude` entry is a module id. Any other entry prunes nothing,
        # which is allowed (004 §3.6) but usually a typo or a stage id.
        module_ids = {m.id for stage in self.stages for m in stage.modules}
        for i, stage in enumerate(self.stages):
            for j, module in enumerate(stage.modules):
                for entry in module.exclude or []:
                    if entry in module_ids:
                        continue
                    if entry in stage_ids:
                        hint = f". '{entry}' is a stage: list its modules instead."
                        close = None
                    else:
                        close = closest(entry, sorted(module_ids))
                        hint = f" (perhaps you meant '{close}'?)." if close else "."
                    warnings.warn(
                        Finding(
                            f"Module '{module.id}' excludes '{entry}', which "
                            f"is not a module id, so the entry prunes nothing" + hint,
                            f"stages[{i}].modules[{j}].exclude",
                            token=entry,
                            code="unknown-module",
                            suggestion=close,
                        ),
                        PlanWarning,
                        stacklevel=2,
                    )

        # A `requires:` gate matches against the upstream lineage, so it needs
        # one to match. Two stage shapes have none, for different reasons, and
        # each gets its own diagnostic. Read "has upstream producers" off
        # `get_stage_implicit_inputs`, which folds in `gather.from` — a gather
        # consumes real producers and is not a root. See 008 §2, 010 §3.3.
        for i, stage in enumerate(self.stages):
            gated_idx = next(
                (j for j, m in enumerate(stage.modules) if m.requires), None
            )
            if gated_idx is None:
                continue
            gated = stage.modules[gated_idx]
            requires = f"stages[{i}].modules[{gated_idx}].requires"
            # A gather has upstream producers but cuts the chain, exposing only
            # its group key, and `expand_gather_stage` never evaluates
            # `requires` — accepting it would make the gate silently inert.
            # Gating on the group key itself is 010 Phase 2.
            if stage.gather:
                collected = ", ".join(f"'{spec.from_}'" for spec in stage.gather)
                fail(
                    f"Module '{gated.id}' in gather stage '{stage.id}' "
                    f"declares `requires`, but a gather collects members from "
                    f"many lineages at once, so there is no single lineage to "
                    f"match. Hint: move the `requires` to the modules "
                    f"producing {collected} — it will then decide which "
                    f"members get gathered.",
                    requires,
                )
            elif not self.get_stage_implicit_inputs(stage):
                fail(
                    f"Module '{gated.id}' in initial stage '{stage.id}' "
                    f"declares `requires`, but an initial stage has no "
                    f"upstream lineage to match against. Hint: remove the "
                    f"`requires` filter, or move the module to a later stage.",
                    requires,
                )

        # A gather's `group_by` must name a real stage to partition members by,
        # and binding its id as a label must not clobber a runtime builtin.
        # Only the `group_by` target is constrained — a stage merely *called*
        # `dataset` is legal and stays legal in released 0.6 specs.
        for i, stage in enumerate(self.stages):
            for j, spec in enumerate(stage.gather or []):
                if spec.split_by and not self._anchor_group_by(
                    stage, spec, stage_ids, fail, f"stages[{i}].gather[{j}]"
                ):
                    continue
                if spec.group_by is None:
                    continue
                if spec.group_by not in stage_ids:
                    fail(
                        f"Stage '{stage.id}' gathers with `group_by: "
                        f"{spec.group_by}`, which is not a known stage id"
                        + did_you_mean(spec.group_by, sorted(stage_ids))
                        + ".",
                        f"stages[{i}].gather",
                        token=spec.group_by,
                        field="group_by",
                        code="unknown-stage",
                        suggestion=closest(spec.group_by, sorted(stage_ids)),
                    )
                elif spec.group_by in _RESERVED_PROVIDES_LABELS:
                    fail(
                        f"Stage '{stage.id}' gathers with `group_by: "
                        f"{spec.group_by}`, but '{spec.group_by}' is a "
                        f"reserved builtin label. Hint: rename the stage.",
                        f"stages[{i}].gather",
                        token=spec.group_by,
                        field="group_by",
                        code="reserved-label",
                    )

        # A gather may declare `inputs:` only when it is the child of one group
        # node (api >= 0.8.0, `group_by` set): the inputs resolve from that
        # node's lineage (010 §3.5.2). A global gather, or a module-grouped one
        # before 0.8.0, merges lineages and has nothing to resolve them from.
        for i, stage in enumerate(self.stages):
            if not (stage.gather and stage.inputs):
                continue
            if self.api_version < APIVersion.V0_8_0:
                fail(
                    f"Stage '{stage.id}' declares `inputs:` on a gather, which "
                    f"requires api_version >= 0.8.0 (this benchmark declares "
                    f"{self.api_version.value}).",
                    f"stages[{i}].inputs",
                    code="requires-api-version",
                )
            elif stage.gather[0].group_by is None:
                fail(
                    f"Stage '{stage.id}' declares `inputs:` on a global gather. "
                    f"Only a gather with `group_by` has one lineage to resolve "
                    f"them from.",
                    f"stages[{i}].inputs",
                )

        structural = self.model_structure_errors()
        if errors:
            raise PlanError([*errors, *structural])
        if structural:
            raise ValidationError(structural)
        return self

    def _upstream_stages(self, stage_id: str) -> set:
        """Stage ids `stage_id` transitively consumes from (inputs and gather)."""
        seen: set = set()
        todo = [stage_id]
        while todo:
            for group in self.get_stage_implicit_inputs(todo.pop()):
                for input_id in group:
                    for producer in self.get_stages_by_output(input_id):
                        if producer.id not in seen:
                            seen.add(producer.id)
                            todo.append(producer.id)
        return seen

    def _anchor_group_by(
        self, stage: Stage, spec: GatherSpec, stage_ids, fail, path: str
    ) -> bool:
        """Move the shallowest stage of a `group_by` list into `group_by`.

        The anchor is the listed stage every other listed stage descends from;
        it gives the group node, the parent and the label (010 §3.2.2).
        Reports through `fail` and returns False when the list has no anchor.
        """
        listed = [s for s in (spec.group_by, *spec.split_by) if s is not None]
        if self.api_version < APIVersion.V0_9_0:
            fail(
                f"Stage '{stage.id}' gathers with `group_by: {listed}`; a list "
                f"requires api_version >= 0.9.0 (this benchmark declares "
                f"{self.api_version.value}).",
                f"{path}.group_by",
                code="requires-api-version",
            )
            return False
        unknown = [s for s in listed if s not in stage_ids]
        for name in unknown:
            fail(
                f"Stage '{stage.id}' gathers with `group_by: {listed}`, but "
                f"'{name}' is not a known stage id"
                + did_you_mean(name, sorted(stage_ids))
                + ".",
                path,
                token=name,
                field="group_by",
                code="unknown-stage",
                suggestion=closest(name, sorted(stage_ids)),
            )
        if unknown:
            return False
        upstream = {s: self._upstream_stages(s) for s in listed}
        anchors = [a for a in listed if all(a in upstream[s] for s in listed if s != a)]
        if not anchors:
            fail(
                f"Stage '{stage.id}' gathers with `group_by: {listed}`, but no "
                f"listed stage is upstream of all the others. The shallowest "
                f"one is the group node; the rest must descend from it.",
                f"{path}.group_by",
            )
            return False
        spec.group_by = anchors[0]
        # Root first: the order a `path` gather nests the key directories in.
        order = [st.id for st in self.stages]
        spec.split_by = sorted(
            (s for s in listed if s != anchors[0]),
            key=lambda s: (len(upstream[s]), order.index(s)),
        )
        return True

    def lineage_errors(self) -> List[str]:
        """Stages or modules that no lineage through the plan can reach.

        Checked by `ob validate plan` and `ob run`, not on load, so such a plan
        can still be read and described.
        """
        errors: List[str] = []

        # Fan-in (diamond) input joins are gated on api >= 0.7.0 (design 010
        # §5.2). Below 0.7.0 the resolver linearises each stage onto one lineage
        # and one branch silently falls out, so reject up front with an
        # actionable message. From 0.7.0 the join is resolved by
        # _select_input_bundles and the diamond is legal.
        if self.api_version < APIVersion.V0_7_0:
            errors.extend(self.detect_diamond_input_joins())

        errors.extend(self.detect_unsatisfiable_excludes())
        return errors

    def execution_context_errors(self, benchmark_dir: Path) -> List[Finding]:
        """Environment definitions the backend needs that are absent on disk.

        ARCHITECTURAL WARNING: This method performs system-specific validation
        that violates the principle of keeping models abstract and declarative.

        TODO: Move this to BenchmarkExecution class or a separate validation
        layer. The model should only validate data structure and logical
        consistency, not system state or file existence.
        """
        errors: List[Finding] = []
        if self.software_backend != SoftwareBackendEnum.host:
            for env_idx, env in enumerate(self.software_environments):
                errors.extend(
                    self._validate_environment_path(env, env_idx, benchmark_dir)
                )
        return errors

    def plan_errors(self, benchmark_dir: Path) -> List[str]:
        """What `ob run` and `ob validate plan` check after loading:
        ``lineage_errors`` and ``execution_context_errors``."""
        return self.lineage_errors() + self.execution_context_errors(benchmark_dir)

    def _validate_environment_path(
        self, env: SoftwareEnvironment, env_idx: int, benchmark_dir: Path
    ) -> List[Finding]:
        """Validate software environment path based on backend.

        ARCHITECTURAL WARNING: This method performs system-specific validation
        that violates the principle of keeping models abstract and declarative.

        TODO: Move system-specific checks (file existence, envmodule availability)
        to BenchmarkExecution or a separate validation layer. The model should
        only validate data structure and logical consistency, not system state.
        """
        errors: List[Finding] = []
        env_path_key = f"software_environments[{env_idx}]"

        def invalid(message: str) -> Finding:
            return Finding(message, env_path_key, code="invalid-environment")

        def missing(message: str, field: str) -> Finding:
            return Finding(message, f"{env_path_key}.{field}", code="missing-file")

        # Get the appropriate environment configuration
        if self.software_backend == SoftwareBackendEnum.envmodules:
            # For envmodules, just check that the envmodule field is present
            # We don't try to load it during validation - that happens at runtime
            if not env.envmodule:
                errors.append(
                    invalid(
                        f"Software environment with id '{env.id}' does not have a valid backend definition for: '{self.software_backend.value}'. The 'envmodule' field must be specified."
                    )
                )

        elif self.software_backend in [
            SoftwareBackendEnum.conda,
            SoftwareBackendEnum.docker,
            SoftwareBackendEnum.podman,
            SoftwareBackendEnum.apptainer,
        ]:
            # Get the environment path based on backend
            env_path = None
            field = "apptainer"
            if self.software_backend == SoftwareBackendEnum.conda:
                env_path = env.conda
                field = "conda"
            elif self.software_backend in (
                SoftwareBackendEnum.docker,
                SoftwareBackendEnum.podman,
            ):
                # An image reference, not a file: nothing to look for on disk.
                if not env.docker:
                    errors.append(
                        invalid(
                            f"Software environment with id '{env.id}' does not have a valid backend definition for: '{self.software_backend.value}'. It needs a docker image."
                        )
                    )
                return errors
            else:
                env_path = env.apptainer

            if not env_path:
                errors.append(
                    invalid(
                        f"Software environment with id '{env.id}' does not have a valid backend definition for: '{self.software_backend.value}'."
                    )
                )
            elif not _is_environment_url(env_path) and not Path(env_path).is_absolute():
                # TODO: ARCHITECTURAL ISSUE - File system checks do not belong in abstract model
                # This should be moved to BenchmarkExecution or a separate validation layer
                # The model should only validate structure, not check file existence
                # Relative path - check relative to benchmark_dir
                full_path = benchmark_dir / env_path
                if not full_path.exists():
                    errors.append(
                        missing(
                            f"Software environment path for '{self.software_backend.value}' does not exist: '{full_path}'.",
                            field,
                        )
                    )
            elif not _is_environment_url(env_path) and Path(env_path).is_absolute():
                # TODO: ARCHITECTURAL ISSUE - File system checks do not belong in abstract model
                # This should be moved to BenchmarkExecution or a separate validation layer
                # The model should only validate structure, not check file existence
                # Absolute path - check directly
                if not Path(env_path).exists():
                    errors.append(
                        missing(
                            f"Software environment path for '{self.software_backend.value}' does not exist: '{env_path}'.",
                            field,
                        )
                    )

        return errors


def expand_output_path(file: IOFile, flat: bool = False) -> str:
    """
    Expands a relative output path into a standardized templated format.

    Prepends the standard OUTPUT_PATH_PREFIX if not already present. The
    filename is kept as written, as the run path does. ``flat`` selects the
    api 0.8.0 layout (007 §3.1); ``{params}`` carries its leading dot, so
    ``{stage}.{module}{params}`` is ``stage.module.<hash>``.
    """
    if flat:
        OUTPUT_PATH_PREFIX = os.path.join("{input}", "{stage}.{module}{params}")
    else:
        OUTPUT_PATH_PREFIX = os.path.join("{input}", "{stage}", "{module}", "{params}")

    output_path = file.path
    if output_path.strip() == "":
        raise ValueError(f"Output path for file {file.id} is empty")

    if os.path.isabs(output_path):
        raise ValueError(
            f"Output path for file {file.id} must be relative, not absolute: {output_path}"
        )

    if not output_path.startswith(OUTPUT_PATH_PREFIX):
        output_path = os.path.join(OUTPUT_PATH_PREFIX, output_path)

    return output_path


# For backwards compatibility
SoftwareEnvironmentId = str
