"""
Explicit Snakefile generation from resolved nodes.

This module generates explicit, human-readable Snakefiles from ResolvedNode
entities. The generated Snakefiles use shell: directives with direct command
invocation, avoiding runtime complexity.

Design:
- Each ResolvedNode becomes one Snakemake rule
- Rules use shell: directive (not script:). The one exception is ob's own
  bookkeeping: from api 0.8.0 each fan-in node gets a local `run:` rule that
  writes its member manifest (lineage.json v2), so a gather's command line
  stays the same size however many members it has (010 §3.5).
- Module paths are relative (.modules/{commit}/)
- Parameters are passed via CLI args
- No Python imports or omnibenchmark package dependency

The production generator is SnakemakeGenerator.  For dry-run/debug mode
see omnibenchmark.backend._snakemake_debug.DebugSnakemakeGenerator.
"""

import json
import re
import os
from collections import defaultdict
from datetime import datetime
from pathlib import Path
import shutil
import sys
import tempfile
from typing import List, Optional, TextIO

from omnibenchmark.backend import _wildcard
from omnibenchmark.constants import KEY_FILE
from omnibenchmark.core._paths import (
    _UNSAFE_CHARS,
    make_human_name as _make_human_name,
    path_wildcards,
    sanitize_rule_name,
    truncate_filename,
)
from omnibenchmark.model.benchmark import APIVersion
from omnibenchmark.core._lineage import iter_ancestors, join_hash
from omnibenchmark.model.benchmark import SoftwareBackendEnum
from omnibenchmark.model.resolved import (
    ResolvedEnvironment,
    ResolvedModule,
    ResolvedNode,
    node_directory,
)

# Snakemake flag that activates each backend's environment directive.
BACKEND_FLAGS = {
    SoftwareBackendEnum.conda: "--use-conda",
    SoftwareBackendEnum.apptainer: "--use-singularity",
    SoftwareBackendEnum.docker: "--use-singularity",
    SoftwareBackendEnum.envmodules: "--use-envmodules",
}


def snakemake_bin() -> str:
    """The snakemake next to the current Python (pixi/conda env), else PATH."""
    candidate = Path(sys.executable).parent / "snakemake"
    if candidate.exists():
        return str(candidate)
    return shutil.which("snakemake") or "snakemake"


def environment_directive(env: Optional[ResolvedEnvironment]) -> str:
    """The rule directive for a resolved environment; ``""`` for the host."""
    if env is None:
        return ""
    if env.backend_type.value == "conda":
        return f'conda: "{env.reference}"'
    if env.backend_type.value in ("apptainer", "docker"):
        return f'container: "{env.reference}"'
    if env.backend_type.value == "envmodules":
        return f'envmodules: "{env.reference}"'
    return ""


_CONTAINER_ARGS_FLAGS = ("--singularity-args", "--apptainer-args")
# A tmpdir resource on the command line: `tmpdir=/scratch` after
# --default-resources, `rule:tmpdir='/scratch'` after --set-resources.
_TMPDIR_RESOURCE = re.compile(r"""(?:^|:)tmpdir=(['"]?)(/.*)\1$""")


def with_container_binds(snakemake_args: list, plan_dir: Path, out_dir: Path) -> list:
    """Bind the plan directory read-only, the out dir and the job's temp
    directories read-write, into container jobs.

    Snakemake runs a container job with ``--home <out dir>``, so apptainer
    mounts only that, the cwd and ``/tmp``: files the plan refers to next to
    itself are missing inside the job.

    Snakemake also exports its ``tmpdir`` resource as ``TMPDIR`` into every
    job: the host's ``tempfile.gettempdir()``, or what the user passed as a
    ``tmpdir=`` resource. Outside ``/tmp`` that path does not exist in the
    container and ``mktemp`` fails (#319), so both are bound read-write.

    The binds nest: the out dir is usually inside the plan dir, and a temp dir
    may contain the plan dir. The inner bind has to hold, so the out dir stays
    writable and the plan dir read-only. Apptainer 1.5 does that for any
    order; parents go first so that no runtime has to. On the same path
    read-write wins, or the job could not write its outputs or temp files.

    Snakemake keeps only the last ``--singularity-args``, so the binds join a
    user's value instead of adding a second flag, ahead of it so the user's
    own binds win.

    Regression tests: tests/e2e/test_18_container_binds.py and the
    ``test_container_binds_*`` tests in tests/cli/test_run_unit.py.
    """
    writable = [str(out_dir.resolve()), tempfile.gettempdir()]
    for a in snakemake_args:
        m = _TMPDIR_RESOURCE.search(a)
        if m and os.path.isdir(m.group(2)):  # apptainer refuses a missing source
            writable.append(m.group(2))
    modes = {str(plan_dir.resolve()): ":ro", **{p: "" for p in writable}}
    paths = sorted(modes, key=lambda p: len(Path(p).parts))
    bind = "--bind " + ",".join(f"{p}:{p}{modes[p]}" for p in paths)
    args = list(snakemake_args)
    for i, a in enumerate(args):
        if a in _CONTAINER_ARGS_FLAGS and i + 1 < len(args):
            args[i + 1] = f"{bind} {args[i + 1]}"
            return args
        flag, eq, value = a.partition("=")
        if eq and flag in _CONTAINER_ARGS_FLAGS:
            args[i] = f"{flag}={bind} {value}"
            return args
    return args + ["--singularity-args", bind]


__all__ = [
    "BACKEND_FLAGS",
    "SnakemakeGenerator",
    "_UNSAFE_CHARS",
    "_make_human_name",
    "environment_directive",
    "snakemake_bin",
    "with_container_binds",
]

# Indentation constants for generated Snakemake syntax.
# Shell block content lives at 8 spaces (2 levels × 4 spaces).
_RULE_INDENT = "    "
_SHELL_INDENT = "        "


# Emitted once when a plan has a `foreach` output (design 013). A rule outside
# the wildcard that needs paths below it waits for the checkpoint, then expands
# the paths over the values found on disk. Sorted: glob order is not stable,
# and it becomes a gather's CLI order. `checkpoint` is a Snakefile keyword.
_FOREACH_HELPER = """\
def _ob_foreach(ckpt, pattern, name, template, wc=None):
    ckpt.get()
    found = glob_wildcards(
        pattern.replace("{%s}" % name, "{%s,%s}" % (name, _OB_FOREACH_RE))
    )
    fixed = dict(wc.items()) if wc is not None else {}
    return expand(template, **fixed, **{name: sorted(getattr(found, name))})


def _ob_members(record, foreach):
    # A member below a foreach is one per value found on disk; the value is
    # its `value`, and is filled into its `dir` and `files`.
    members = []
    for member in record["members"]:
        if member["node_id"] not in foreach:
            members.append(member)
            continue
        ckpt, pattern, name = foreach[member["node_id"]]
        for value in _ob_foreach(ckpt, pattern, name, "{%s}" % name):
            fill = lambda s: s.replace("{%s}" % name, value)
            files = {k: fill(v) for k, v in member["files"].items()}
            members.append(
                {**member, "dir": fill(member["dir"]), "files": files, "value": value}
            )
    record["members"] = members

"""


def _foreach_dir(node: ResolvedNode) -> str:
    """Node directory of a foreach producer: its pattern up to `/{name}/`."""
    assert node.foreach is not None
    name, output_id = node.foreach
    pattern = node.outputs[output_id]
    return pattern[: pattern.index(f"/{{{name}}}/")]


def _invocation(module: ResolvedModule, script: str) -> str:
    """Command line that runs the entrypoint script.

    A launcher (``entrypoint: denet pca.py``) runs verbatim. Otherwise the
    script runs directly, and the interpreter is prepended only as the
    fallback for a script without a shebang.
    """
    if module.launcher:
        return f"{module.launcher} {script}"
    if module.has_shebang or not module.interpreter:
        return script
    return f"{module.interpreter} {script}"


def _bash_var(name: str) -> str:
    """Turn an input flag name into a valid bash array variable name.

    >>> _bash_var("data.raw")
    '_data_raw'
    """
    return "_" + name.replace(".", "_").replace("-", "_")


# TODO: named input lists would delete this function and its callers.
#
# A gather node currently emits one rule key per member file:
#
#     input:
#         input_0="a/x.json",
#         input_1="b/x.json",
#     shell:
#         _data=(); for _f in {input.input_0} {input.input_1}; do ...
#
# and `input_name_mapping` exists only to remember that both keys belong to the
# `data` flag.  Emitting the group as a list instead:
#
#     input:
#         data=["a/x.json", "b/x.json"],
#     shell:
#         _data=(); for _f in {input.data}; do ...
#
# gives the same DAG (same file set) and one loop per flag regardless of member
# count.  Snakemake expands a named list in the order it was given, and that
# order is plan order -- the same order the lineage sidecar lists members in --
# so the enumerated keys, this sort, and `input_name_mapping` all go away for
# gather and collector nodes together.
#
# Nothing about the node surface moves: `ResolvedNode.inputs` keeps its
# `Dict[str, str]` shape and its `input_N` keys, so `to_dict()`, the telemetry
# spans that do `list(inputs.values())`, and node equality are unaffected.  The
# change is confined to the `input:` block in `_write_rule` and to both
# `_write_gather_shell` implementations.
#
# Blocked on one thing: the flag name becomes a Python keyword argument in the
# generated rule, so an id like `data.raw` is a syntax error and would need
# sanitizing plus a collision check.  That check is not worth writing -- we
# intend to forbid dots and other non-identifier characters in ids outright, at
# which point `from_id` is already a legal keyword and this is a mechanical
# swap.  Do it after #329, which is rewriting the same emission block.
def _parameter_values(node) -> dict:
    """A node's parameter values by name (what its parameters.json holds), so a
    fan-in module can label members without resolving the `params` hash."""
    return dict(node.parameters.items()) if node.parameters is not None else {}


def _input_key_index(key: str) -> tuple:
    """Sort key for the enumerated `input_N` keys of a gather/collector node.

    >>> sorted(["input_10", "input_2"], key=_input_key_index)
    ['input_2', 'input_10']
    """
    tail = key.rsplit("_", 1)[-1]
    # A gather's group inputs (`group_<id>`) are not members: they sort last.
    return (0, int(tail)) if _is_member_key(key) else (1, 0)


def _is_member_key(key: str) -> bool:
    """A gather's member input (`input_N`), not one of its `group_<id>` inputs."""
    return not key.startswith("group_")


def _human_link_name(node: ResolvedNode) -> str:
    """Name of the readable sibling symlink for a node's output directory.

    Parameters alone are not unique for a fan-in node: joins sharing a module
    and parameters differ only in their parents, so every one of them would
    claim the same link and `ln -sfn` would leave only whichever ran last.
    Suffix the parent-set digest — the same one the directory segment uses.
    """
    name = _make_human_name(node.parameters)
    parents = getattr(node, "parents", None) or []
    if len(parents) > 1:
        return f"{name}-{join_hash(parents)}"
    return name


class SnakemakeGenerator:
    """Generate explicit Snakefiles from resolved nodes (production mode).

    Each node becomes one Snakemake rule whose shell: block executes the
    module entrypoint directly.  Override _write_shell / _write_gather_shell
    to change the generated shell commands (see DebugSnakemakeGenerator).
    """

    def __init__(
        self,
        benchmark_name: str,
        benchmark_version: str,
        benchmark_author: str,
        api_version: APIVersion = APIVersion.V0_4_0,
    ):
        self.benchmark_name = benchmark_name
        self.benchmark_version = benchmark_version
        self.benchmark_author = benchmark_author
        self.api_version = api_version
        self._nodes_by_id: dict = {}
        self._producer_by_path: dict = {}
        self._groups: list = []
        self._foreach_producers: list = []
        self._node_keys: dict = {}
        #: Ids of the nodes whose rule leaves no key; no snapshot holds them.
        self.unkeyed: set = set()

    def generate_snakefile(self, nodes: List[ResolvedNode], output_path: Path):
        """Write a complete Snakefile to *output_path*."""
        self._nodes_by_id = {n.id: n for n in nodes}
        # path -> (producer node id, output id): lets a fan-in manifest name
        # the member behind each gathered file, collectors included.
        self._producer_by_path = {
            path: (n.id, out_id) for n in nodes for out_id, path in n.outputs.items()
        }
        self._foreach_producers = [n for n in nodes if n.foreach]
        # Spike (011): below a producer, one rule per (chain of stages,
        # stage, module, params) with the chain as wildcards.
        self._groups, covered = _wildcard.group_nodes(
            nodes, self._foreach_producers, _foreach_dir
        )
        if self.api_version >= APIVersion.V0_8_0:
            # The node wrapper every rule sources (design 014).
            shutil.copy(
                Path(__file__).with_name("ob_node.sh"),
                output_path.parent / ".ob_node.sh",
            )
        from omnibenchmark.slices import node_keys

        # A rule that stands for several nodes writes no key, so the nodes
        # below a foreach output are in no snapshot (design 017 §6). Nor do
        # rules before 0.8.0: they keep their text so existing trees do not
        # rerun.
        self._node_keys = {}
        if self.api_version >= APIVersion.V0_8_0:
            keys = node_keys(nodes, Path(output_path).parent)
            self._node_keys = {k: v for k, v in keys.items() if k not in covered}
        self.unkeyed = {n.id for n in nodes} - set(self._node_keys)
        with open(output_path, "w") as f:
            self._write_header(f)
            self._write_foreach_header(f)
            for node in nodes:
                if node.id not in covered:
                    self._write_node_rule(f, node)
            for group in self._groups:
                self._write_group_rule(f, group)
            self._write_all_rule(f, nodes)

    def _write_group_rule(self, f: TextIO, group: _wildcard.Group):
        """One rule standing for every node in *group* (design 013 §4.1)."""
        refs = {k: self._group_input(group, inp) for k, inp in group.inputs.items()}
        chain = " / ".join(group.stages) or "-"
        f.write(f"# {len(group.nodes)} nodes; chain: {chain}\n")
        self._write_node_rule(
            f,
            group.nodes[0],
            rule_name=group.rule,
            outputs=group.outputs,
            input_refs=refs,
        )

    def _group_input(self, group: _wildcard.Group, inp: _wildcard.Input) -> str:
        """The input expression: a pattern when the file name is fixed, else a
        lookup by the segment that wrote it; wrapped in `_ob_foreach` when the
        input carries the foreach name and the rule's outputs do not."""
        if inp.file is not None:
            template = f'"{inp.dir}/{inp.file}"'
        else:
            template = f'"{inp.dir}/" + _ob_file(wc, "{inp.seg}", "{inp.output_id}")'
        assert group.producer.foreach is not None
        name, output_id = group.producer.foreach
        crosses = f"{{{name}}}" in inp.dir and not any(
            f"{{{name}}}" in o for o in group.outputs
        )
        if crosses:
            rule = self._sanitize_rule_name(group.producer.id)
            pattern = group.producer.outputs[output_id]
            return (
                f"lambda wc: _ob_foreach(checkpoints.{rule}, "
                f'"{pattern}", "{name}", {template}, wc)'
            )
        if inp.file is not None:
            return template
        return f"lambda wc: _ob_path(wc, {template})"

    # ------------------------------------------------------------------
    # Rule structure (shared between production and debug)
    # ------------------------------------------------------------------

    def _write_header(self, f: TextIO):
        """Write Snakefile header."""
        lines = [
            "#!/usr/bin/env snakemake",
            f"# OmniBenchmark: {self.benchmark_name} v{self.benchmark_version} ({self.benchmark_author})",
            f"# Generated: {datetime.now()}",
            "# Auto-generated — do not edit by hand.",
            "",
        ]
        f.write("\n".join(lines))

    def _write_foreach_header(self, f: TextIO):
        """Wildcard constraints and the `_ob_foreach` helper (design 013)."""
        if not self._foreach_producers:
            return
        names = sorted({n.foreach[0] for n in self._foreach_producers if n.foreach})
        chain = _wildcard.constraints(self._groups)
        # A value is a directory beside which an `over` node's directory may
        # sit (013 §3.3), so a value may not look like a node segment.
        stages = "|".join(
            re.escape(s)
            for s in sorted({n.stage_id for n in self._nodes_by_id.values()})
        )
        f.write(f'\n_OB_FOREACH_RE = r"(?!(?:{stages})\\.)[^/]+"\n')
        f.write("\nwildcard_constraints:\n")
        for name in names:
            f.write(f"    {name}=_OB_FOREACH_RE,\n")
        for wc, regex in chain.items():
            f.write(f'    {wc}=r"{regex}",\n')
        f.write("\n" + _FOREACH_HELPER)
        f.write(_wildcard.header(self._groups))

    def _rule_outputs(self, node: ResolvedNode) -> List[str]:
        """The node's outputs as the rule declares them. A foreach producer's
        pattern is replaced by a sentinel in its node directory: the
        checkpoint itself has no wildcard (design 013 §4)."""
        if not node.foreach:
            return list(node.outputs.values())
        name, foreach_id = node.foreach
        return [
            f"{_foreach_dir(node)}/.{oid}.foreach" if oid == foreach_id else path
            for oid, path in node.outputs.items()
        ]

    def _path_ref(self, path: str, rule_wildcards: set) -> str:
        """A path as a rule input: a literal, or an `_ob_foreach` call when it
        carries a wildcard the referencing rule does not. Anything else is
        written as given, as before foreach existed."""
        literal = f'"{path}"'
        if not isinstance(path, str) or path_wildcards(path) <= rule_wildcards:
            return literal
        found = self._foreach_of(path)
        if found is None:
            return literal
        rule, pattern, name = found
        return (
            f"lambda wc: _ob_foreach(checkpoints.{rule}, "
            f'"{pattern}", "{name}", "{path}")'
        )

    def _foreach_of(self, path: str) -> Optional[tuple]:
        """(checkpoint rule, pattern, name) of the foreach a path sits below."""
        for producer in self._foreach_producers:
            assert producer.foreach is not None
            name, output_id = producer.foreach
            if path.startswith(f"{_foreach_dir(producer)}/{{{name}}}/"):
                rule = self._sanitize_rule_name(producer.id)
                return rule, producer.outputs[output_id], name
        return None

    def _write_node_rule(
        self,
        f: TextIO,
        node: ResolvedNode,
        rule_name: Optional[str] = None,
        outputs: Optional[List[str]] = None,
        input_refs: Optional[dict] = None,
    ):
        """Write a complete rule block for one resolved node, or for a group
        of nodes the representative *node* stands for (patterns in *outputs*,
        input expressions in *input_refs*, name in *rule_name*)."""
        is_collector = node.is_collector
        is_gather = node.is_gather

        f.write(f"# Stage: {node.stage_id}, Module: {node.module_id}\n")
        if is_collector:
            f.write("# Type: Metric Collector\n")
        elif is_gather:
            f.write("# Type: Gather Stage\n")
        f.write(f"# Repository: {node.module.repository_url}\n")
        f.write(f"# Commit: {node.module.commit}\n")
        manifest = self._manifest_path(node)
        if manifest:
            self._write_manifest_rule(f, node, manifest)
        keyword = "checkpoint" if node.foreach else "rule"
        rule_name = rule_name or self._sanitize_rule_name(node.id)
        f.write(f"{keyword} {rule_name}:\n")

        if outputs is None:
            outputs = self._rule_outputs(node)
        wildcards = {w for p in outputs for w in path_wildcards(p)}

        if node.inputs or manifest:
            f.write("    input:\n")
            if manifest:
                f.write(f'        manifest="{manifest}",\n')
            for key, path in (node.inputs or {}).items():
                ref = (
                    input_refs[key]
                    if input_refs is not None
                    else self._path_ref(path, wildcards)
                )
                f.write(f"        {key}={ref},\n")

        if outputs:
            # Positional at every api version: output ids never become Snakemake
            # names, so they need not be Python identifiers (009 §3.3).
            f.write("    output:\n")
            for path in outputs:
                f.write(f'        "{path}",\n')

        f.write("    params:\n")
        f.write(f'        module_dir="{node.module.module_dir}",\n')
        f.write(f'        entrypoint="{node.module.entrypoint}",\n')
        if node.outputs:
            f.write(
                '        output_dir=lambda wildcards, output: os.path.dirname(output[0]) or ".",\n'
            )
        if node.parameters:
            cli_args = " ".join(node.get_parameter_cli_args())
            f.write(f'        cli_args="{cli_args}",\n')
        else:
            f.write('        cli_args="",\n')

        # benchmark: directive (performance tracking, skipped for aggregate nodes)
        if not is_collector and not is_gather and node.outputs:
            first_output = outputs[0]
            benchmark_dir = (
                os.path.dirname(first_output) if "/" in first_output else "."
            )
            if self.api_version >= APIVersion.V0_5_0:
                benchmark_file = f"{benchmark_dir}/performance.txt"
            else:
                # COMPAT(0.4): collector R scripts scan for
                # "{dataset}_performance.txt".  parts[1] is the root module name.
                # Remove when 0.4 compat is dropped.
                parts = first_output.split("/")
                dataset_name = parts[1] if len(parts) > 2 else parts[0].split(".")[0]
                benchmark_file = f"{benchmark_dir}/{dataset_name}_performance.txt"
            f.write("    benchmark:\n")
            f.write(f'        "{benchmark_file}"\n')
        elif manifest:
            # api >= 0.8.0: a gather owns its directory, next to its manifest.
            f.write("    benchmark:\n")
            f.write(f'        "{os.path.dirname(manifest)}/performance.txt"\n')

        # Output, log and benchmark must share wildcards.
        suffix = "".join(f".{{{w}}}" for w in sorted(wildcards))
        log_filename = truncate_filename(f"{rule_name}{suffix}.log")
        f.write("    log:\n")
        f.write(f'        ".logs/{log_filename}"\n')

        self._write_environment_directive(f, node.module)
        self._write_threads_directive(f, node)
        self._write_resources_directive(f, node)

        if is_collector or is_gather:
            self._write_gather_shell(f, node)
        else:
            self._write_shell(f, node)

        f.write("\n")

    def _write_all_rule(self, f: TextIO, nodes: List[ResolvedNode]):
        """Write the 'all' rule that depends on all node outputs."""
        f.write("# Target rule: executes entire benchmark\n")
        f.write("rule all:\n")
        f.write("    input:\n")
        for node in nodes:
            for output in self._rule_outputs(node):
                f.write(f"        {self._path_ref(output, set())},\n")
        f.write("    default_target: True\n")
        f.write("\n")

    def _write_environment_directive(self, f: TextIO, resolved_module: ResolvedModule):
        """Write the appropriate Snakemake environment directive for a resolved module.

        Adds conda:, container:, or envmodules: based on the resolved environment.
        No-op for host backend or when no environment is specified.
        """
        directive = environment_directive(resolved_module.resolved_environment)
        if directive:
            f.write(f"    {directive}\n")

    def _write_threads_directive(self, f: TextIO, node: ResolvedNode):
        """Write Snakemake's threads: directive when a stage asks for cores.

        Distinct from the `cores` custom resource written below. Two things
        follow from threads: that the resource alone cannot give:

        * Snakemake exports OMP_NUM_THREADS=<threads> into every shell job, so
          BLAS/OpenMP libraries in the module actually get more than one
          thread. Left unset, threads is 1 and every module runs
          single-threaded no matter what the machine has.
        * The scheduler reserves that many of --cores for the job, instead of
          assuming 1 and oversubscribing the box.

        Only emitted when the stage declares resources.cores explicitly.
        Defaulting it would silently change scheduling for every existing
        benchmark, so opting in stays deliberate.
        """
        r = node.resources
        cores = r.cores if r is not None else None
        if cores:
            f.write(f"    threads: {cores}\n")

    def _write_resources_directive(self, f: TextIO, node: ResolvedNode):
        """Write Snakemake resources: directive for a node.

        Falls back to 2 cores when no resources are specified.
        """
        default_cores = 2
        f.write("    resources:\n")

        r = node.resources
        cores = (r.cores if r is not None else None) or default_cores
        f.write(f"        cores={cores}")

        if r is not None:
            if r.mem_mb:
                f.write(f",\n        mem_mb={r.mem_mb}")
            if r.disk_mb:
                f.write(f",\n        disk_mb={r.disk_mb}")
            if r.runtime:
                f.write(f",\n        runtime={r.runtime}")
            if r.gpu:
                f.write(f",\n        nvidia_gpu={r.gpu}")

        f.write("\n")

    def _sanitize_rule_name(self, node_id: str) -> str:
        """Sanitize node ID to a valid Snakemake rule name (Python identifier)."""
        return sanitize_rule_name(node_id)

    # ------------------------------------------------------------------
    # Shell writers — override in subclasses to change generated commands
    # ------------------------------------------------------------------

    # ------------------------------------------------------------------
    # Fan-in provenance sidecar (design 010 §3.3/§5.2)
    # ------------------------------------------------------------------

    def _member_record(self, member_id: str) -> dict:
        """Enough to locate one contributing node without the run metadata."""
        member = self._nodes_by_id.get(member_id)
        if member is None:
            return {"node_id": member_id}
        return {
            "node_id": member.id,
            "stage": member.stage_id,
            "module": member.module_id,
            "commit": member.module.commit,
            "params": member.get_parameter_hash(),
            "parameters": _parameter_values(member),
            "dir": os.path.dirname(next(iter(member.outputs.values())))
            if member.outputs
            else None,
        }

    def _lineage_record(self, node: ResolvedNode):
        """Provenance record for a node whose path cannot encode its ancestry.

        A linear node needs none: its directory prefix *is* its lineage. A
        fan-in node (join or gather) has several parents and only one path
        prefix, so the other branches are recoverable from the filesystem only
        if written down. Returns None when the path already says it.
        """
        parents = list(getattr(node, "parents", None) or [])
        is_gather = bool(getattr(node, "is_gather", False))
        if not is_gather and len(parents) < 2:
            return None

        member_ids = list(getattr(node, "gathered_from", None) or []) or parents
        members = [self._member_record(member_id) for member_id in member_ids]
        return {
            "node_id": node.id,
            "stage": node.stage_id,
            "module": node.module_id,
            "kind": "gather" if is_gather else "join",
            "members": members,
        }

    # ------------------------------------------------------------------
    # Fan-in manifest (api >= 0.8.0): lineage.json v2, written by a run: rule
    # ------------------------------------------------------------------

    def _manifest_path(self, node: ResolvedNode) -> Optional[str]:
        """Where a gather's manifest goes, or None when it takes argv.

        Gathers from api 0.8.0 (0.8.0 has no metric collectors). The module
        receives this one path (`--from-files`) instead of `--<id> p1 p2 …`: a
        Snakemake shell block is a single `bash -c` argument, capped at
        128 KiB by the kernel, which a few hundred member paths exceed.
        """
        if self.api_version < APIVersion.V0_8_0:
            return None
        if not node.is_gather or not node.outputs:
            return None
        # Every gather owns a directory; a bare `lineage.json` would be shared.
        node_dir = node_directory(node)
        if not node_dir:
            raise ValueError(f"gather {node.id} has no node directory for its manifest")
        return f"{node_dir}/lineage.json"

    def _member_lineage(self, member) -> list:
        """The member's ancestry, root first, then the member itself."""
        chain = list(reversed(list(iter_ancestors(member, self._nodes_by_id))))
        return [
            {
                "node_id": n.id,
                "stage": n.stage_id,
                "module": n.module_id,
                # null for a node without parameters, as its id and directory
                "params": n.get_parameter_hash() if n.parameters else None,
                "parameters": _parameter_values(n),
            }
            for n in (*chain, member)
        ]

    def _manifest_record(self, node: ResolvedNode) -> dict:
        """lineage.json v2: every member with its gathered files and lineage.

        A member carries `node_id`, `commit`, `dir`, `files` and `lineage`;
        its own stage, module and parameters are the last lineage entry.
        `params` is null without parameters.

        Members are the producers of the gathered files, in plan order; one
        member may contribute several output ids. Paths are relative here and
        made absolute by the run: rule (it runs in the output directory).
        """
        members: dict = {}
        for key in sorted(node.inputs or {}, key=_input_key_index):
            if not _is_member_key(key):
                continue
            path = node.inputs[key]
            out_id = (node.input_name_mapping or {}).get(key, key)
            producer_id, _ = self._producer_by_path.get(path, (path, out_id))
            entry = members.get(producer_id)
            if entry is None:
                member = self._nodes_by_id.get(producer_id)
                entry = self._member_record(producer_id)
                if member:
                    # Its stage, module and parameters are the last lineage
                    # entry; say them once.
                    for key in ("stage", "module", "params", "parameters"):
                        entry.pop(key, None)
                entry["files"] = {}
                entry["lineage"] = self._member_lineage(member) if member else []
                members[producer_id] = entry
            entry["files"][out_id] = path
        record = {
            "version": 2,
            "node_id": node.id,
            "stage": node.stage_id,
            "module": node.module_id,
            "kind": "gather",
            "members": list(members.values()),
        }
        if node.gather_key:
            # What every member shares at the stages of a `group_by` list below
            # the anchor (010 §3.2.2), in directory order: a `path` gather
            # nests one `stage.module[.param]` directory per entry.
            key_nodes = [self._nodes_by_id[nid] for nid in node.gather_key]
            record["key"] = [
                {
                    "stage": n.stage_id,
                    "module": n.module_id,
                    "params": n.get_parameter_hash() if n.parameters else None,
                    "parameters": _parameter_values(n),
                }
                for n in key_nodes
            ]
        return record

    def _write_manifest_rule(self, f: TextIO, node: ResolvedNode, manifest: str):
        """A local run: rule writing the fan-in node's manifest.

        The record is a plain JSON string in params (no live objects), built
        here at generation time; the rule only makes paths absolute and writes
        it. It waits for the members, because a member that failed is only
        known once it has run (design 014); a change to the member set
        changes params, which reruns it and the gather.

        Members below a foreach (design 013) are known only once its
        checkpoint has run: for them the rule waits on the checkpoint and
        writes one member per value found on disk.
        """
        manifest_record = self._manifest_record(node)
        foreach = {}
        for member in manifest_record["members"]:
            found = next(
                filter(None, map(self._foreach_of, member["files"].values())), None
            )
            if found:
                foreach[member["node_id"]] = found
        # Where each member's failure.json would be; popped by the rule. A
        # member below a foreach has a pattern here, so its failure is not
        # seen: it counts as succeeded.
        manifest_record["_failure"] = {
            m["node_id"]: os.path.join(
                node_directory(self._nodes_by_id[m["node_id"]]), "failure.json"
            )
            for m in manifest_record["members"]
            if m["node_id"] in self._nodes_by_id
        }
        record = json.dumps(manifest_record, sort_keys=True)
        f.write(f"rule {self._sanitize_rule_name(node.id)}_manifest:\n")
        # Waits for the members: a failed one is only known once it has run.
        members = [
            p
            for k, p in node.inputs.items()
            if _is_member_key(k) and not self._foreach_of(p)
        ]
        rules = sorted({rule for rule, _, _ in foreach.values()})
        if members or rules:
            f.write("    input:\n")
            f.writelines(f'        "{p}",\n' for p in members)
            for rule in rules:
                f.write(f"        lambda wc: checkpoints.{rule}.get().output[0],\n")
        f.write("    output:\n")
        f.write(f'        "{manifest}",\n')
        f.write("    params:\n")
        # A lambda, not a bare string: Snakemake formats string params as
        # wildcard patterns, and the JSON is full of braces.
        f.write(f"        record=lambda wildcards: {record!r},\n")
        f.write("    localrule: True\n")
        f.write("    run:\n")
        f.write("        import json, os\n")
        f.write("        record = json.loads(params.record)\n")
        f.write('        where = record.pop("_failure")\n')
        if foreach:
            entries = ", ".join(
                f'"{member_id}": (checkpoints.{rule}, "{pattern}", "{name}")'
                for member_id, (rule, pattern, name) in foreach.items()
            )
            f.write(f"        _ob_members(record, {{{entries}}})\n")
        f.write('        for member in record["members"]:\n')
        f.write('            member["files"] = {\n')
        f.write(
            '                k: os.path.abspath(v) for k, v in member["files"].items()\n'
        )
        f.write("            }\n")
        # A member with a failure.json moves to `failed` (design 014 §3.5).
        f.write('        failed = [m for m in record["members"]\n')
        f.write('                  if os.path.exists(where.get(m["node_id"], ""))]\n')
        f.write("        for m in failed:\n")
        f.write('            with open(where[m["node_id"]]) as fh:\n')
        f.write('                m["failure"] = json.load(fh)\n')
        f.write("        if failed:\n")
        f.write(
            '            record["members"] = [m for m in record["members"] if m not in failed]\n'
        )
        f.write('            record["failed"] = failed\n')
        f.write('        with open(output[0], "w") as fh:\n')
        f.write("            json.dump(record, fh, indent=1)\n")
        f.write("\n")

    def _lineage_sidecar_lines(self, node: ResolvedNode) -> list:
        """Shell lines writing lineage.json, or [] when the node needs none.

        Single-line echo, exactly as parameters.json is written: every line of
        a shell block is indented, and an indented heredoc terminator would not
        close the heredoc. Braces are doubled because Snakemake formats the
        block before bash sees it, and single quotes are escaped for the
        surrounding shell quoting.
        """
        record = self._lineage_record(node)
        if record is None:
            return []
        body = json.dumps(record)
        body = body.replace("{", "{{").replace("}", "}}")
        body = body.replace("'", "'\\''")
        return [f"echo '{body}' > $OUTPUT_DIR/lineage.json"]

    def _node_key_lines(self, node: ResolvedNode) -> list:
        """The rule leaves the node's key (design 017 §3.1) next to its
        outputs, so a snapshot can tell which plan produced a directory."""
        key = self._node_keys.get(node.id)
        if not key:
            return []
        return [f"echo {key} > $OUTPUT_DIR/{KEY_FILE}"]

    def _parameters_json_line(self, parameters) -> str:
        params_json = json.dumps(parameters._params)
        params_json_escaped = params_json.replace("{", "{{").replace("}", "}}")
        params_json_escaped = params_json_escaped.replace("'", "'\\''")
        return f"echo '{params_json_escaped}' > $OUTPUT_DIR/parameters.json"

    def _ob_run(self, node: ResolvedNode, input_keys, manifest: bool = False) -> str:
        """The `ob_run` prefix of a module command (design 014), or "" before
        api 0.8.0. Upstream: the directories of the nodes producing
        *input_keys*; a gather's members are handled by its manifest."""
        if self.api_version < APIVersion.V0_8_0:
            return ""
        producers = (self._producer_by_path.get(node.inputs[k]) for k in input_keys)
        upstream = sorted(
            {node_directory(self._nodes_by_id[p[0]]) for p in producers if p}
        )
        # A foreach output is a pattern, its values known only once the module
        # has run (design 013); the checkpoint, not the wrapper, checks it.
        foreach_id = node.foreach[1] if node.foreach else None
        outputs = " ".join(
            f"$OUTPUT_FILE_{i}"
            for i, output_id in enumerate(node.outputs)
            if output_id != foreach_id
        )
        # Below a foreach, node directories hold the rule's wildcards (011),
        # which a shell block names as `{wildcards.x}`. A producer dir with a
        # wildcard the node lacks is every value of a foreach the node closes
        # (`over:`); it is not checked, so the node runs whatever failed there.
        own = set(re.findall(r"\{(\w+)\}", node_directory(node)))
        upstream = [d for d in upstream if set(re.findall(r"\{(\w+)\}", d)) <= own]

        def shell(path: str) -> str:
            return re.sub(r"\{(\w+)\}", r"{wildcards.\1}", path)

        node_dir = shell(node_directory(node))
        up = shell(" ".join(upstream))
        prefix = f'OB_NODE={node_dir} OB_UPSTREAM="{up}" OB_OUTPUTS="{outputs}"'
        if manifest:
            prefix += ' OB_MANIFEST="$MANIFEST"'
        return prefix + " ob_run "

    def _source_lines(self) -> list:
        return ["source .ob_node.sh"] if self.api_version >= APIVersion.V0_8_0 else []

    def _write_shell_lines(self, f: TextIO, lines: list) -> None:
        """Write a shell: block from a list of content lines.

        Handles the directive header, triple-quote delimiters, and uniform
        8-space indentation so callers only need to think about content.
        """
        f.write(f"{_RULE_INDENT}shell:\n")
        f.write(f'{_SHELL_INDENT}"""\n')
        for line in lines:
            f.write(f"{_SHELL_INDENT}{line}\n")
        f.write(f'{_SHELL_INDENT}"""\n')

    @staticmethod
    def _log_lines() -> list:
        """Redirect stdout/stderr through tee so both the terminal and the
        declared log file receive all output."""
        return [
            "LOG_FILE=$(pwd)/{log}",
            'exec > >(tee "$LOG_FILE") 2>&1',
            "echo '=== Rule: {rule} ==='",
            "echo 'Started:' $(date -Iseconds)",
            "echo '---'",
        ]

    def _write_shell(self, f: TextIO, node: ResolvedNode):
        """Write the shell: block for a regular node (production execution).

        - Streams stdout/stderr through tee to both terminal and {log}
        - Writes parameters.json next to outputs
        - Uses pre-resolved shebang / interpreter info
        """
        lines: list = self._source_lines()

        # Resolve output and log directories to absolute paths before cd-ing
        # into the module directory.
        lines += [
            "mkdir -p {params.output_dir} $(dirname {log})",
            "OUTPUT_DIR=$(cd {params.output_dir} && pwd)",
        ]
        # An input carrying a wildcard the outputs lack is a list (`over`,
        # 013 §3.3): one absolute path per captured value, into a bash array.
        out_wild = {w for p in node.outputs.values() for w in path_wildcards(p)}
        expanded = {
            k
            for k, p in node.inputs.items()
            if isinstance(p, str) and path_wildcards(p) - out_wild
        }
        for key in node.inputs:
            if key in expanded:
                lines += [
                    f"INPUT_{key}=()",
                    f"for _f in {{input.{key}}}; do",
                    f'    INPUT_{key}+=("$(cd $(dirname $_f) && pwd)/$(basename $_f)")',
                    "done",
                ]
                continue
            lines.append(
                f"INPUT_{key}=$(cd $(dirname {{input.{key}}}) && pwd)"
                f"/$(basename {{input.{key}}})"
            )

        # Same for each declared output: the shell cds into the module directory
        # below, so a workflow-relative --output would land inside the module
        # checkout. Spec §3.2 promises absolute paths. Indexed by position, so
        # an output id never has to be a bash or Snakemake name.
        lines += self._output_file_lines(node)

        lines += self._log_lines()

        # Fan-in nodes: record the parents the path prefix cannot carry.
        lines += self._lineage_sidecar_lines(node)

        lines += self._node_key_lines(node)

        # Write parameters.json (and, before 0.8.0, a readable sibling link).
        if node.parameters:
            lines.append(self._parameters_json_line(node.parameters))
            # From 0.8.0 readable names live in the `by-params/` view (007 §3.1.2).
            if self.api_version < APIVersion.V0_8_0:
                # Link to the real directory name rather than re-deriving it:
                # a fan-in node's segment carries the parent-set digest as well
                # as the parameter hash, so recomputing it here would dangle.
                lines.append(
                    f'ln -sfn "$(basename $OUTPUT_DIR)"'
                    f" $OUTPUT_DIR/../{_human_link_name(node)}"
                )

        lines.append("cd {params.module_dir}")

        # Build command with backslash-continuations between parts.
        # --name is always the current module's own ID (spec §3.5 Reserved Parameters)
        run = self._ob_run(node, node.inputs)
        cmd = [run + _invocation(node.module, "./{params.entrypoint}")]

        # Determine the value for --name parameter
        # BUG WORKAROUND (API <= 0.4): Legacy modules have a design flaw where they
        # use the --name parameter to construct output filenames ({name}_data.json),
        # but the benchmark spec expects outputs to be named after datasets
        # ({dataset}_data.json). This creates a mismatch when module_id != dataset_id.
        #
        # For API <= 0.4 ONLY, we work around this by passing the dataset name
        # (extracted from the output path structure) as --name instead of module_id.
        # This maintains backward compatibility with existing modules.
        #
        # For API >= 0.5, modules MUST use output_dir correctly and not depend on
        # --name for filename construction. Remove this workaround when 0.4 support ends.
        name_param = node.module_id
        if self.api_version <= APIVersion.V0_4_0 and node.outputs:
            first_output = next(iter(node.outputs.values()))
            parts = first_output.split("/")
            # Output path structure: data/{dataset}/.../[methods/{module}/...]/filename
            # We extract parts[1] which is the dataset identifier
            # Examples:
            #   data/D1/.94686c86/D1_data.json -> D1
            #   data/D1/.94686c86/methods/M1/.68f00a0d/D1_data.json -> D1
            if len(parts) > 1:
                dataset_name = parts[1]
                name_param = dataset_name

        cmd += ["--output_dir $OUTPUT_DIR", f"--name {name_param}"]

        cmd += self._output_flags(node)

        for key in node.inputs:
            original_name = node.input_name_mapping.get(key, key)
            if key in expanded:
                # `${{…}}` in the Snakefile: Snakemake unescapes to `${…}`.
                cmd.append('--%s "${{INPUT_%s[@]}}"' % (original_name, key))
            else:
                cmd.append(f"--{original_name} $INPUT_{key}")
        if node.parameters:
            cmd.append("{params.cli_args}")

        for part in cmd[:-1]:
            lines.append(f"{part} \\\\")
        lines.append(cmd[-1])
        if node.foreach:
            i = list(node.outputs).index(node.foreach[1])
            lines.append(f"touch $FOREACH_DIR/$(basename {{output[{i}]}})")

        self._write_shell_lines(f, lines)

    def _output_file_lines(self, node: ResolvedNode) -> list:
        """From 0.8, absolutise each declared output into $OUTPUT_FILE_<i>.

        The shell cds into the module directory, so a workflow-relative
        --output would land inside the module checkout; spec 009 §3.2 promises
        absolute paths. Indexed by position, so an output id never has to be a
        bash or Snakemake name.
        """
        if self.api_version < APIVersion.V0_8_0:
            return []
        lines = []
        foreach_id = node.foreach[1] if node.foreach else None
        for i, output_id in enumerate(node.outputs):
            lines.append(f"mkdir -p $(dirname {{output[{i}]}})")
            if output_id != foreach_id:
                lines.append(
                    f"OUTPUT_FILE_{i}=$(cd $(dirname {{output[{i}]}}) && pwd)"
                    f"/$(basename {{output[{i}]}})"
                )
                continue
            # output[i] is the sentinel in the node directory; the module
            # gets the pattern, `{name}` kept for it to fill. Files from a
            # previous run go first so a dropped value is not globbed.
            name = node.foreach[0] if node.foreach else ""
            rest = node.outputs[output_id].split(f"/{{{name}}}/", 1)[1]
            lines += [
                f"FOREACH_DIR=$(cd $(dirname {{output[{i}]}}) && pwd)",
                f"rm -f $FOREACH_DIR/*/{rest}",
                f"OUTPUT_FILE_{i}=$FOREACH_DIR/{{{{{name}}}}}/{rest}",
            ]
        return lines

    def _output_flags(self, node: ResolvedNode) -> list:
        """From 0.8, one `--output id=PATH` per declared output, for every kind
        of node (009 §3.2), however many outputs the stage declares."""
        if self.api_version < APIVersion.V0_8_0:
            return []
        return [
            f"--output {output_id}=$OUTPUT_FILE_{i}"
            for i, output_id in enumerate(node.outputs)
        ]

    def _write_gather_shell(self, f: TextIO, node: ResolvedNode):
        """Write the shell: block for a gather/collector node (production execution).

        Uses absolute paths for inputs and outputs so that collector scripts
        can safely call os.path.abspath() from any working directory.
        """
        inputs_by_name: defaultdict = defaultdict(list)
        if node.inputs and node.input_name_mapping:
            # Numeric, not lexicographic: keys are input_0..input_N and the
            # sidecar lineage lists members in plan order, so input_10 must not
            # sort between input_1 and input_2.
            for key in sorted(node.inputs.keys(), key=_input_key_index):
                if not _is_member_key(key):
                    continue
                original_name = node.input_name_mapping.get(key, key)
                inputs_by_name[original_name].append(key)

        manifest = self._manifest_path(node)
        if manifest:
            # Members reach the module through the manifest, not argv.
            inputs_by_name = defaultdict(list)
        # A node-grouped gather's own inputs (010 §3.5.2): one file each, from
        # its group node's lineage, passed like a scatter node's.
        group_keys = [k for k in (node.inputs or {}) if not _is_member_key(k)]

        # The log block comes first so path-resolution errors are captured too.
        lines: list = self._source_lines()
        lines.append("mkdir -p {params.output_dir} $(dirname {log})")
        lines += self._log_lines()
        lines += [
            "MODULE_DIR=$(cd {params.module_dir} && pwd)",
            "OUTPUT_DIR=$(cd {params.output_dir} && pwd)",
        ]

        # A gather cuts the chain, so its members exist nowhere in the path
        # (pre-0.8.0: echoed here; 0.8.0: the manifest rule writes it).
        if not manifest:
            lines += self._lineage_sidecar_lines(node)
        # `by-params/` and `ob collect` read parameter names from here. Nested
        # (pre-0.8.0) rules keep their text so existing trees do not rerun.
        if node.parameters and self.api_version >= APIVersion.V0_8_0:
            lines.append(self._parameters_json_line(node.parameters))
        lines += self._node_key_lines(node)
        lines += self._output_file_lines(node)
        for key in group_keys:
            lines.append(
                f"INPUT_{key}=$(cd $(dirname {{input.{key}}}) && pwd)"
                f"/$(basename {{input.{key}}})"
            )
        if manifest:
            # Absolute before the cd to the module root below.
            lines.append(
                "MANIFEST=$(cd $(dirname {input.manifest}) && pwd)/lineage.json"
            )

        # Resolve each input group to absolute paths into a bash array.
        # One loop per distinct flag name — no matter how many files per flag.
        for input_name, keys in inputs_by_name.items():
            var = _bash_var(input_name)
            refs = " ".join(f"{{input.{key}}}" for key in keys)
            lines += [
                f"{var}=()",
                f"for _f in {refs}; do",
                f'    {var}+=("$(cd $(dirname $_f) && pwd)/$(basename $_f)")',
                "done",
            ]

        # A gather stage runs an ordinary module, so it gets the regular
        # contract: cwd = module root. Legacy metric collectors keep running
        # from the workflow dir. Inputs are absolute by now, so the cd is safe.
        if not node.is_collector:
            lines.append('cd "$MODULE_DIR"')

        # Build the multi-line command.  Continuation args are indented 4 extra
        # spaces relative to the entrypoint line so they visually align.
        run = self._ob_run(node, group_keys, manifest=bool(manifest))
        run += _invocation(node.module, "$MODULE_DIR/{params.entrypoint}")
        lines.append(f"{run} \\\\")

        # Gather args: each on its own continuation line, 4 extra spaces.
        # Array expansion: ${{var[@]}} in the Snakefile so Snakemake unescapes {{ → {
        # and }} → } leaving bash with ${var[@]}.
        gather_args = ["--output_dir $OUTPUT_DIR", f"--name {node.module_id}"]
        gather_args += self._output_flags(node)
        if manifest:
            gather_args.append('--from-files "$MANIFEST"')
        for key in group_keys:
            gather_args.append(
                f"--{node.input_name_mapping.get(key, key)} $INPUT_{key}"
            )
        for input_name in inputs_by_name:
            var = _bash_var(input_name)
            array_ref = '"${{' + var + '[@]}}"'
            gather_args.append(f"--{input_name} {array_ref}")
        if node.parameters:
            gather_args.append("{params.cli_args}")

        for arg in gather_args[:-1]:
            lines.append(f"    {arg} \\\\")
        lines.append(f"    {gather_args[-1]}")

        self._write_shell_lines(f, lines)
