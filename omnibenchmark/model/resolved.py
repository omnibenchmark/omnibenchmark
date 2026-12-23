"""
Resolved entity classes for benchmark execution.

This module defines ResolvedNode and related classes that represent fully resolved
execution units after module resolution. These contain all concrete paths and
information needed for execution, bridging the gap between DAG building
and backend-specific workflow generation.

Design Principles:
- Abstract: No backend-specific logic (e.g., no Snakemake-specific methods)
- Concrete: All paths and references are resolved (no lazy evaluation)
- Immutable: Once created, a resolved entity should not change
- Self-contained: Contains all information needed for execution
"""

import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Any, Tuple

from omnibenchmark.model.params import Params
from omnibenchmark.model.benchmark import SoftwareBackendEnum


@dataclass(frozen=True)
class TemplateContext:
    """Accumulated template variables for a resolved node.

    Built during node expansion from the node's lineage.  Used to substitute
    template variables in output paths, parameter values, and other fields.

    Four namespaces:
      1. ``{label}``             — from ``provides`` dict (ancestor lineage)
      2. ``{module.attr}``       — from ``module_attrs`` dict (current node)
      3. ``{params.key}``        — from ``params`` argument (not stored here)
      4. ``{label.params.key}``  — from ``provides_params``, via
         :meth:`lookup_param`; resolved in parameter *values*, not by
         :meth:`substitute` (see that method's note on failure policy)
    """

    # {label} -> module_id from provides declarations in lineage
    provides: Dict[str, str] = field(default_factory=dict)

    # {module.*} -> structural attributes of the current node
    module_attrs: Dict[str, str] = field(default_factory=dict)

    # {label.params.*} -> the Params of the node that bound `label`.
    # Accumulated alongside `provides`, so nearest-ancestor wins and a lookup
    # needs neither the node table nor an ancestry walk.
    provides_params: Dict[str, Any] = field(default_factory=dict)

    _MODULE_RE = re.compile(r"\{module\.([^}]+)\}")
    _PARAMS_RE = re.compile(r"\{params\.([^}]+)\}")

    _UNRESOLVED_RE = re.compile(r"\{([^}]+)\}")

    def lookup_param(self, label: str, key: str) -> Any:
        """Value of ``key`` in the params of the node that provided ``label``.

        Returns the value with its original type — an int stays an int, a bool
        stays a bool — so a resolved reference is indistinguishable from the
        literal written inline, both as a CLI arg and in the param hash.
        """
        if label not in self.provides_params:
            raise ValueError(
                f"Unknown lineage label '{label}' in "
                f"'{{{label}.params.{key}}}'. Available: "
                f"{', '.join(sorted(self.provides_params)) or '(none)'}"
            )
        params = self.provides_params[label]
        if params is None or key not in params:
            available = sorted(k for k, _ in params.items()) if params else []
            raise ValueError(
                f"'{{{label}.params.{key}}}': the module providing '{label}' "
                f"declares no parameter '{key}'. Available: "
                f"{', '.join(available) or '(none)'}"
            )
        return params[key]

    def substitute(self, template: str, params=None, keep: tuple = ()) -> str:
        """Apply all template variables to *template*.

        Resolution order: provides → module attrs → params. Names in *keep*
        are left as `{name}`: a `foreach` capture is a Snakemake wildcard, not
        a plan-time value (design 013).

        Handles namespaces 1-3 only. ``{label.params.key}`` is deliberately
        excluded: this raises on any leftover ``{...}``, which is right for an
        output path but wrong for a parameter value, where an unmatched brace
        is a legal literal. Parameter values go through
        ``core/_lineage.py:resolve_param_refs``, which touches matched references
        and nothing else.

        Raises:
            ValueError: If any ``{variable}`` placeholders remain unresolved
                after all substitution passes.
        """
        if not template or "{" not in template:
            return template

        result = template

        # 1. Provides-derived variables: {label}
        for label, value in self.provides.items():
            if label in keep:
                continue
            result = result.replace(f"{{{label}}}", str(value))

        # 2. Module attributes: {module.attr}
        def _replace_module(match: re.Match[str]) -> str:
            attr = match.group(1)
            return self.module_attrs.get(attr, match.group(0))

        result = self._MODULE_RE.sub(_replace_module, result)

        # 3. Params: {params.key}
        if params is not None and "{params." in result:

            def _replace_params(match):
                key = match.group(1)
                try:
                    return str(params[key])
                except KeyError:
                    return match.group(0)

            result = self._PARAMS_RE.sub(_replace_params, result)

        # Raise on any unresolved placeholders
        unresolved = [u for u in self._UNRESOLVED_RE.findall(result) if u not in keep]
        if unresolved:
            try:
                param_keys = [f"params.{k}" for k in params] if params else []
            except (TypeError, KeyError):
                param_keys = ["params.*"]
            available = sorted(
                list(self.provides.keys())
                + [f"module.{k}" for k in self.module_attrs]
                + param_keys
            )
            raise ValueError(
                f"Unresolved template variable(s) {{{', '.join(unresolved)}}} "
                f"in '{template}'. Available: {', '.join(available)}"
            )

        return result

    def to_dict(self) -> Dict[str, str]:
        """Flat dict for serialization / debugging."""
        d: Dict[str, str] = {}
        d.update(self.provides)
        for attr, value in self.module_attrs.items():
            d[f"module.{attr}"] = value
        return d


@dataclass(frozen=True)
class ResolvedEnvironment:
    """
    Resolved software environment reference.

    This is a generic container for environment references that can handle
    different backend types uniformly.

    Attributes:
        backend_type: The software backend type (conda, apptainer, envmodules, etc.)
        reference: Generic reference string that can be:
                   - For conda: relative path to yaml file (e.g., ".out/envs/myenv.yaml")
                   - For apptainer: URL (oras://..., docker://...) or path to SIF
                   - For envmodules: module name string
                   - For host: None/empty
    """

    backend_type: SoftwareBackendEnum
    reference: str

    def is_url(self) -> bool:
        """Check if reference is a URL (for apptainer images)."""
        from urllib.parse import urlparse

        try:
            result = urlparse(self.reference)
            return all([result.scheme, result.netloc])
        except ValueError:
            return False

    def is_file_path(self) -> bool:
        """Check if reference is a file path."""
        return bool(not self.is_url() and self.reference and self.reference.strip())


@dataclass(frozen=True)
class ResolvedModule:
    """
    A fully resolved module with concrete paths.

    This represents a module after cloning and entrypoint detection.

    Attributes:
        repository_url: Git repository URL
        commit: Commit hash (may be empty/None if dirty=True for working copy)
        module_dir: Path to cloned module (can be absolute or relative)
        entrypoint: Path to entrypoint script (can be absolute or relative to module_dir)
        software_environment_id: Reference to software environment (ID string)
        resolved_environment: Resolved environment with backend type and reference
                              - For conda: reference = path to yaml file in .out/envs/
                              - For apptainer: reference = URL or path to SIF
                              - For envmodules: reference = module name string
                              - For host: None
        dirty: If True, module is from working copy without specific commit
               If False (production), commit must be specified
    """

    # Repository information
    repository_url: str
    commit: str

    # Resolved paths
    module_dir: Path
    entrypoint: Path

    # Software environment reference
    software_environment_id: str
    resolved_environment: Optional[ResolvedEnvironment] = None

    # Entrypoint execution info
    has_shebang: bool = False  # True if entrypoint has valid shebang
    interpreter: Optional[str] = (
        None  # Interpreter to use if no shebang (python3, Rscript, bash)
    )
    # Command words before the script in the entrypoint (e.g. "denet" in
    # "denet pca.py"); prepended verbatim to the invocation.
    launcher: Optional[str] = None

    # Development flag
    dirty: bool = False

    def __post_init__(self):
        """Validate module configuration."""
        # In production mode (dirty=False), commit must be specified
        if not self.dirty and (not self.commit or self.commit.strip() == ""):
            raise ValueError(
                "commit must be specified when dirty=False (production mode). "
                "Set dirty=True for development with working copies."
            )


@dataclass(frozen=True)
class ResolvedNode:
    """
    A fully resolved benchmark node ready for execution.

    This class represents a node after all resolution has completed. It contains
    everything needed to generate a workflow rule, with all paths and
    references fully resolved.

    Design:
    - All paths are concrete (absolute or template strings ready for wildcards)
    - Parameters are resolved and hashed
    - Module is cloned and entrypoint is known
    - No backend-specific logic (pure data)
    """

    # ========== Identity (required fields) ==========
    id: str
    stage_id: str
    module_id: str
    param_id: str
    module: ResolvedModule

    # ========== Optional fields with defaults ==========
    # Parameters
    parameters: Optional[Params] = None
    # The node's output directory, relative to out/ (007 §3), e.g.
    # "data.D1.default/methods.M1.a1b2c3d4" or "data/D1/.default/methods/M1/.a1b2c3d4".
    node_dir: str = ""

    # DAG Structure
    parent_id: Optional[str] = None
    inputs: Dict[str, str] = field(default_factory=dict)
    outputs: Dict[str, str] = field(
        default_factory=dict
    )  # id -> resolved path template

    # Input name mapping (sanitized -> original)
    # Maps Snakemake-safe input names (data_matrix) to original names (data.matrix)
    input_name_mapping: Dict[str, str] = field(default_factory=dict)

    # Execution Config
    timeout: Optional[int] = None

    # Benchmark metadata
    benchmark_name: str = ""
    benchmark_version: str = ""
    benchmark_author: str = ""

    # Resource requirements (from module or stage)
    resources: Optional[Any] = None  # Resources object from benchmark.Resources

    # Template variable context (built during node expansion)
    template_context: Optional[TemplateContext] = None

    # Node type flags (set at construction time; replaces string-prefix heuristics)
    is_gather: bool = False  # True for gather-stage nodes (collect multiple inputs)
    is_collector: bool = False  # True for metric-collector nodes (0.4 compat)

    # Provenance for gather nodes: the member node ids this node gathered, in
    # plan order. The chain is cut (parent_id is None), so this is how the full
    # upstream closure is recovered (design 010 §3.3).
    gathered_from: List[str] = field(default_factory=list)

    # A gather grouped by several stages (010 §3.2.2): for each stage below
    # the anchor, the node of the first member there. Members agree on its
    # module and parameters; a `path` gather nests one directory per entry.
    gather_key: List[str] = field(default_factory=list)

    # Explicit lineage EDGES — the direct parent node ids. The general
    # multi-parent representation (design 010 §5.2): empty for a linear node
    # (its single parent is `parent_id`, recoverable via the id prefix), and the
    # full producer set for a fan-in node (diamond join #289, or gather) whose id
    # does NOT encode its lineage. Ancestry recovery walks `parents` in addition
    # to the id-prefix chain, so a stage downstream of a fan-in sees every branch.
    parents: List[str] = field(default_factory=list)

    # (captured name, output id) when one of this node's outputs is a `foreach`
    # pattern (design 013): the node lowers to a Snakemake checkpoint. Nodes
    # below it need no flag; their paths carry the `{name}` wildcard.
    foreach: Optional[Tuple[str, str]] = None

    def __post_init__(self):
        # Normalize outputs from List[str] (legacy test/compat format) to Dict[str, str].
        # TODO: only test fixtures still pass a list; migrate them and drop this,
        # since it would hide a missed migration behind `output_N` ids.
        if isinstance(self.outputs, list):
            d = {f"output_{i}": p for i, p in enumerate(self.outputs)}
            object.__setattr__(self, "outputs", d)

    def is_entrypoint(self) -> bool:
        """Check if this is an entrypoint node (no inputs)."""
        return not self.inputs or len(self.inputs) == 0

    def get_input_list(self) -> List[str]:
        """Get list of input paths (template strings)."""
        return list(self.inputs.values())

    def get_input_dict(self) -> Dict[str, str]:
        """Get input mappings as dict."""
        return self.inputs

    def get_output_list(self) -> List[str]:
        """Get list of output paths (template strings), in declaration order."""
        return list(self.outputs.values())

    def get_parameter_cli_args(self, style: str = "gnu") -> List[str]:
        """
        Generate CLI arguments from parameters.

        Args:
            style: Either 'gnu' (--key value) or 'equals' (--key=value)

        Returns:
            List of command line argument strings
        """
        if self.parameters is None:
            return []
        return self.parameters.to_cli_args(style=style)

    def get_parameter_json(self) -> str:
        """Get parameters as JSON string."""
        if self.parameters is None:
            return "{}"
        return self.parameters.serialize()

    def get_parameter_hash(self) -> str:
        """Get short hash of parameters."""
        if self.parameters is None:
            return "default"
        return self.parameters.hash_short()

    def to_dict(self) -> Dict[str, Any]:
        """
        Convert to dictionary representation for serialization.

        Useful for debugging, logging, or passing to backend systems.
        """
        return {
            "id": self.id,
            "stage_id": self.stage_id,
            "module_id": self.module_id,
            "param_id": self.param_id,
            "module": {
                "repository_url": self.module.repository_url,
                "commit": self.module.commit,
                "module_dir": str(self.module.module_dir),
                "entrypoint": str(self.module.entrypoint),
                "launcher": self.module.launcher,
                "software_environment_id": self.module.software_environment_id,
                "resolved_environment": {
                    "backend_type": self.module.resolved_environment.backend_type.value,
                    "reference": self.module.resolved_environment.reference,
                }
                if self.module.resolved_environment
                else None,
            },
            "parameters": self.get_parameter_json(),
            "node_dir": self.node_dir,
            "parent_id": self.parent_id,
            "parents": self.parents,
            "gathered_from": self.gathered_from,
            "gather_key": self.gather_key,
            "inputs": self.inputs,
            "outputs": self.outputs,
            "input_name_mapping": self.input_name_mapping,
            "timeout": self.timeout,
            "benchmark_name": self.benchmark_name,
            "benchmark_version": self.benchmark_version,
            "benchmark_author": self.benchmark_author,
            "template_context": self.template_context.to_dict()
            if self.template_context
            else None,
        }

    @staticmethod
    def create_id(
        stage_id: str,
        module_id: str,
        param_id: str,
        after_stage_id: Optional[str] = None,
    ) -> str:
        """
        Create a node ID from components.

        Format: stage-module-param_id[-after_stage]
        """
        node_id = f"{stage_id}-{module_id}-{param_id}"
        if after_stage_id:
            node_id += f"-after_{after_stage_id}"
        return node_id

    def __str__(self) -> str:
        """String representation."""
        return self.id

    def __repr__(self) -> str:
        """Detailed representation."""
        return f"ResolvedNode({self.id})"


@dataclass(frozen=True)
class ResolvedMetricCollector:
    """
    A fully resolved metric collector node.

    Similar to ResolvedNode but for metric collection tasks.
    """

    # ========== Required fields ==========
    id: str
    module: ResolvedModule

    # ========== Optional fields with defaults ==========
    name: Optional[str] = None
    parameters: Optional[Params] = None
    param_id: str = "default"
    input_patterns: List[str] = field(default_factory=list)
    outputs: List[str] = field(default_factory=list)
    timeout: Optional[int] = None
    benchmark_name: str = ""
    benchmark_version: str = ""
    benchmark_author: str = ""

    def get_input_list(self) -> List[str]:
        """Get list of input patterns."""
        return self.input_patterns

    def get_output_list(self) -> List[str]:
        """Get list of output paths."""
        return self.outputs

    def get_parameter_cli_args(self, style: str = "gnu") -> List[str]:
        """
        Generate CLI arguments from parameters.

        Args:
            style: Either 'gnu' (--key value) or 'equals' (--key=value)

        Returns:
            List of command line argument strings
        """
        if self.parameters is None:
            return []
        return self.parameters.to_cli_args(style=style)

    def get_parameter_json(self) -> str:
        """Get parameters as JSON string."""
        if self.parameters is None:
            return "{}"
        return self.parameters.serialize()

    def get_parameter_hash(self) -> str:
        """Get short hash of parameters."""
        if self.parameters is None:
            return "default"
        return self.parameters.hash_short()

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "id": self.id,
            "name": self.name,
            "module": {
                "repository_url": self.module.repository_url,
                "commit": self.module.commit,
                "module_dir": str(self.module.module_dir),
                "entrypoint": str(self.module.entrypoint),
                "launcher": self.module.launcher,
                "software_environment_id": self.module.software_environment_id,
                "resolved_environment": {
                    "backend_type": self.module.resolved_environment.backend_type.value,
                    "reference": self.module.resolved_environment.reference,
                }
                if self.module.resolved_environment
                else None,
            },
            "input_patterns": self.input_patterns,
            "outputs": self.outputs,
            "timeout": self.timeout,
            "benchmark_name": self.benchmark_name,
            "benchmark_version": self.benchmark_version,
            "benchmark_author": self.benchmark_author,
        }

    def __str__(self) -> str:
        """String representation."""
        return self.id

    def __repr__(self) -> str:
        """Detailed representation."""
        return f"ResolvedMetricCollector({self.id})"


def node_directory(node) -> str:
    """A node's directory relative to out/: `node_dir`, else its first
    output's directory ("" when it has neither)."""
    return node.node_dir or os.path.dirname(next(iter(node.outputs.values()), ""))
