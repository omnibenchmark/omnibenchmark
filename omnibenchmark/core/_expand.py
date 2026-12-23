"""Stage expansion: turn declared stages into ResolvedNodes.

Two shapes, one per stage. ``expand_scatter_stage`` chains: it pairs each
module/parameter combination with the producer node(s) feeding it, so a stage
fans out over its upstream lineage (and fans *in* on a diamond join, #289).
``expand_gather_stage`` cuts the chain instead: it collects every node
producing a shared output id and partitions them by an ancestor stage, one node
per group (design 010).

Both are pure planning over the model and the nodes resolved so far — no
filesystem, no Snakemake, no CLI. ``cli/run.py`` picks between them per stage
and owns the progress reporting around it.
"""

from itertools import product
from typing import Optional

from omnibenchmark import filter as obfilter
from omnibenchmark.constants import INTERNAL_OUT_DIRS
from omnibenchmark.core._lineage import (
    ancestor_module_at_stage,
    ancestor_node_at_stage,
    build_template_context,
    inherited_provides,
    node_depth,
    parse_node_segment,
    node_dir,
    iter_ancestors,
    join_hash,
    lineage_module_ids,
    resolve_param_refs,
    satisfies_requires,
    select_input_bundles,
)
from omnibenchmark.core._paths import (
    is_lineage_excluded,
    path_wildcards as _wildcards,
    truncate_path_filename,
)
from omnibenchmark.core._prune import empty_stage_warning, select_capable_modules
from omnibenchmark.logging import logger
from omnibenchmark.model.benchmark import APIVersion
from omnibenchmark.model.params import Params
from omnibenchmark.model.resolved import ResolvedNode


def expand_gather_stage(
    stage,
    benchmark,
    resolved_modules_cache: dict,
    output_to_nodes: dict,
    nodes_by_id: dict,
    path_exclusions=None,
    module_filter=None,
    target_stage=None,
    available_capabilities=None,
    picks=None,
) -> list:
    """Expand a gather stage into ResolvedNodes (design 010 MVP).

    For each `gather` entry, collect every node producing its `from` output id
    and partition them by their `group_by` ancestor — structural grouping over
    the lineage chain, no `provides` labels. One node is emitted per (group
    value × module × parameter); outputs are registered in `output_to_nodes`
    so downstream stages consume them normally.

    api ≥ 0.8.0 groups by the ancestor NODE and makes the gather its child
    (010 §3.2.1). Before 0.8.0, and for a global gather, the group is the
    ancestor module, the chain is cut (`parent_id=None`) and outputs root at
    the stage id.

    Cross-cutting contracts honoured like the scatter sibling: `module_filter`
    prunes to a single execution path (`ob run -m`), and an exclusion rule
    pairing this stage's module with a member's lineage drops that member from
    that module's gather (transitive exclude at member level).
    """
    # A filter that does not select this stage drops it (filter.py: "a stage
    # absent from picks is dropped entirely"). Decide that before looking for
    # producers: the filter may well have pruned them too.
    if picks is not None and not any(
        obfilter.keeps_module(picks, stage.id, m.id) for m in stage.modules
    ):
        return []

    flat = benchmark.model.api_version >= APIVersion.V0_8_0  # 007 §3.1
    nodes: list = []

    # group value -> [(member id, from id, path)]. Insertion order is producer
    # expansion order — deterministic; entries are grouped by from id because
    # the outer loop runs per spec.
    grouped: dict = {}
    # The group-key label: the single group_by stage, or None for a global
    # gather (every producer into one node — the `metric_collector` shape).
    # Stage.validate_gather guarantees one axis, so [0] is authoritative.
    group_label = stage.gather[0].group_by
    # 0.8.0: group by the `group_by` NODE (the full lineage up to that stage),
    # and the gather becomes a child of that node. Before 0.8.0: by its module,
    # merging every other axis, with the chain cut (010 §3.2/§3.3).
    by_node = flat and group_label is not None
    group_nodes: dict = {}  # group value -> group node, when by_node
    # Stages whose module and parameters split a group further (010 §3.2.2).
    split_by = getattr(stage.gather[0], "split_by", None) or []

    for spec in stage.gather:
        producers = output_to_nodes.get(spec.from_, [])
        if not producers:
            declared = any(
                o.id == spec.from_
                for st in getattr(benchmark.model, "stages", None) or []
                if st.id != stage.id
                for o in st.outputs or []
            )
            if not declared:
                raise ValueError(
                    f"Stage '{stage.id}' gathers from output id '{spec.from_}', "
                    f"which no stage produces."
                )
            # Declared, but every producer was pruned (--filter, --until,
            # requires/exclude, capabilities): the gather has nothing to collect.
            # Skip it like an empty group, loudly (008 §2, no silent absence);
            # a gather downstream of this one is skipped the same way.
            logger.warning(
                f"      Gather '{stage.id}': every producer of '{spec.from_}' was "
                f"pruned; skipping the stage."
            )
            return []
        for member_id, path in producers:
            if group_label is None:
                grouped.setdefault(None, []).append((member_id, spec.from_, path))
                continue
            if by_node:
                group_node = ancestor_node_at_stage(
                    member_id, spec.group_by, nodes_by_id
                )
                gval = group_node.id if group_node is not None else None
                if group_node is not None and split_by:
                    # The module and parameters at each split stage, not the
                    # node: its id carries the stages in between, which merge.
                    at = [
                        ancestor_node_at_stage(member_id, s, nodes_by_id)
                        for s in split_by
                    ]
                    keys = [(n.module_id, n.param_id) for n in at if n is not None]
                    gval = (gval, *keys) if len(keys) == len(at) else None
                if gval is not None:
                    group_nodes[gval] = group_node
            else:
                gval = ancestor_module_at_stage(member_id, spec.group_by, nodes_by_id)
            if gval is None:
                logger.warning(
                    f"      Gather '{stage.id}': member {member_id} has no "
                    f"unambiguous ancestor in stage "
                    f"'{', '.join([spec.group_by, *split_by])}'; dropped "
                    f"from grouping."
                )
                continue
            grouped.setdefault(gval, []).append((member_id, spec.from_, path))

    # 0.8.0: a member is one node with a file per `from` id (lineage.json
    # `files`), so several ids are an AND per member: a node producing only
    # some of them is not a member (010 §3.2). Before 0.8.0 each id is its own
    # path list, and the union stands.
    from_ids = {s.from_ for s in stage.gather}
    if flat and len(from_ids) > 1:
        dropped = set()
        for gval, members in grouped.items():
            have: dict = {}
            for member_id, from_id, _path in members:
                have.setdefault(member_id, set()).add(from_id)
            dropped |= {m for m, ids in have.items() if ids != from_ids}
            grouped[gval] = [m for m in members if have[m[0]] == from_ids]
        grouped = {gval: members for gval, members in grouped.items() if members}
        if dropped:
            logger.warning(
                f"      Gather '{stage.id}': {len(dropped)} node(s) produce only "
                f"some of {sorted(from_ids)} and are not members."
            )

    if not grouped:
        logger.warning(f"Stage '{stage.id}' gathered no members.")

    # A node-grouped gather's own `inputs:` (010 §3.5.2) resolve from its group
    # node's lineage, as they would for a scatter child of that node.
    declared_inputs = [
        entry
        for col in (getattr(stage, "inputs", None) or [])
        for entry in getattr(col, "entries", [])
    ]
    if declared_inputs and not by_node:
        raise ValueError(
            f"Stage '{stage.id}' declares `inputs:` on a gather that is not "
            f"grouped by node. Only a gather with `group_by` (api >= 0.8.0) "
            f"has one lineage to resolve them from."
        )

    def group_inputs(group_node) -> tuple:
        available: dict = {}
        for ancestor in reversed(list(iter_ancestors(group_node, nodes_by_id))):
            available.update(_get_output_ids_for_node(ancestor, benchmark))
        available.update(_get_output_ids_for_node(group_node, benchmark))
        paths, names = {}, {}
        for input_id in declared_inputs:
            if input_id not in available:
                raise ValueError(
                    f"Stage '{stage.id}': input '{input_id}' is not produced by "
                    f"its group node {group_node.id} or that node's ancestors. "
                    f"A gather's inputs resolve from the `group_by: "
                    f"{group_label}` node's lineage, never from its members."
                )
            key = "group_" + input_id.replace(".", "_")
            paths[key] = available[input_id]
            names[key] = input_id
        return paths, names

    # Module-filter: same single-execution-path contract as the scatter path.
    if module_filter:
        if target_stage is not None and stage.id == target_stage.id:
            modules_to_expand = [m for m in stage.modules if m.id == module_filter]
        else:
            modules_to_expand = stage.modules[:1]
    elif picks is not None:
        modules_to_expand = [
            m for m in stage.modules if obfilter.keeps_module(picks, stage.id, m.id)
        ]
    else:
        modules_to_expand, _ = select_capable_modules(
            stage.modules, module_filter, available_capabilities
        )

    for module in modules_to_expand:
        module_id = module.id
        cache_key = (stage.id, module_id)
        if cache_key not in resolved_modules_cache:
            logger.warning(f"      Module {module_id} not in cache, skipping")
            continue
        resolved_module = resolved_modules_cache[cache_key]

        if module.parameters:
            params_list = []
            for param in module.parameters:
                params_list.extend(Params.expand_from_parameter(param, module_id))
        else:
            params_list = [None]

        # obfilter: prune param combos per the module's pick spec, before the
        # input × param product.
        if picks is not None:
            params_list = obfilter.filter_params(
                params_list, obfilter.module_spec(picks, stage.id, module_id)
            )

        combos = [(gval, params) for gval in grouped for params in params_list]
        if module_filter:
            combos = combos[:1]

        for gval, params in combos:
            members = grouped[gval]
            if path_exclusions:
                kept = []
                for member_id, from_id, path in members:
                    member = nodes_by_id.get(member_id)
                    lineage = {module_id}
                    if member is not None:
                        lineage |= lineage_module_ids(member, nodes_by_id)
                    if is_lineage_excluded(lineage, path_exclusions):
                        logger.debug(
                            f"      Gather '{stage.id}': dropping member "
                            f"{member_id} for module {module_id} "
                            f"(exclusion rule)"
                        )
                        continue
                    kept.append((member_id, from_id, path))
            else:
                kept = members
            if not kept:
                where = f"group '{gval}'" if gval is not None else "the gather"
                logger.warning(
                    f"      Gather '{stage.id}': {where} has no members left "
                    f"for module {module_id}; skipping node."
                )
                continue

            # A group holding members for some entries but not all yields a
            # node whose CLI is missing a flag the module declares — the
            # failure only surfaces at run time, inside argparse. Reject it
            # here (design 010 §3.2). Fully empty groups are the warning
            # above: nothing about that group applies, so skipping is meant.
            missing = {s.from_ for s in stage.gather} - {f for _m, f, _p in kept}
            if missing:
                where = f"group '{gval}'" if gval is not None else "the gather"
                raise ValueError(
                    f"Stage '{stage.id}': {where} has no members for gather "
                    f"entries {sorted(missing)} (module {module_id}), but has "
                    f"members for the others. A partially populated gather "
                    f"group cannot run."
                )

            group_node = group_nodes.get(gval) if by_node else None
            # Before the hash, as in the scatter path. A gather without a group
            # node (global, or api < 0.8.0) has no lineage, so any reference
            # raises.
            try:
                params = resolve_param_refs(
                    (group_node,) if group_node is not None else (), params
                )
            except ValueError as e:
                hint = (
                    ""
                    if group_node is not None
                    else " Only a gather with `group_by` on api_version >= 0.8.0 "
                    "has a lineage to resolve parameters from."
                )
                raise ValueError(f"Module '{module_id}': {e}.{hint}") from e

            param_id = f".{params.hash_short()}" if params else ".default"
            member_ids = list(dict.fromkeys(mid for mid, _f, _p in kept))
            # A member without a node at a split stage was dropped above.
            key_nodes = [
                n
                for s in split_by
                if (n := ancestor_node_at_stage(member_ids[0], s, nodes_by_id))
            ]
            # From 0.8.0 a gather carries its member-set digest, as a join
            # does: a run that prunes members (`--filter`, capabilities) gets
            # its own id and directory instead of overwriting the full
            # gather (#405).
            segment = param_id
            # A split group always carries it: two one-member groups under
            # one group node would otherwise share an id and a directory.
            if flat and (len(member_ids) > 1 or split_by):
                segment = f"{param_id}-{join_hash(member_ids)}"
            # From 0.8.0 a node without parameters has no `.default` in its
            # id either, as in its directory (007 §3.1.1).
            id_seg = segment.removeprefix(".default") if flat else segment
            if group_node is not None:
                # A child of the group node: same id spine as a scatter child.
                node_id = f"{group_node.id}-{stage.id}-{module_id}{id_seg}"
            else:
                # A global gather has no group value, so neither its id nor
                # its path carries a group segment.
                group_seg = f"-{gval}" if gval is not None else ""
                node_id = f"{stage.id}-{module_id}{group_seg}{id_seg}"

            # Enumerated keys + name mapping: same shape metric collectors
            # use, so _write_gather_shell emits `--<from_id> p1 p2 …`.
            inputs: dict = {}
            input_name_mapping: dict = {}
            for idx, (_mid, from_id, path) in enumerate(kept):
                inputs[f"input_{idx}"] = path
                input_name_mapping[f"input_{idx}"] = from_id
            if declared_inputs and group_node is not None:
                paths, names = group_inputs(group_node)
                inputs.update(paths)
                input_name_mapping.update(names)

            if group_node is not None:
                # Inherits the group node's labels, like a scatter child, and
                # binds the group key to its module id as before.
                ctx = build_template_context(
                    stage=stage,
                    module_id=module_id,
                    module_name=getattr(module, "name", None),
                    input_nodes=(group_node,),
                    params=params,
                    module_provides=module.provides,
                    extra_provides={group_label: group_node.module_id},
                )
                d = f"{group_node.node_dir}/" + node_dir(
                    stage.id, module_id, segment, flat=flat
                )
            else:
                ctx = build_template_context(
                    stage=stage,
                    module_id=module_id,
                    module_name=getattr(module, "name", None),
                    params=params,
                    module_provides=module.provides,
                    # Always a dict for a gather, empty when global: that is
                    # what keeps the builtin `dataset` from leaking in (a
                    # gather binds its group key and nothing else, 010 §3.3).
                    extra_provides={group_label: gval} if group_label else {},
                )
                # The cut chain roots at the stage id: unique by construction,
                # so two gathers cannot share a tree.
                d = node_dir(stage.id, module_id, segment, group=gval, flat=flat)
            custom = getattr(stage.gather[0], "path", None)
            if custom:
                if not flat:
                    raise ValueError(
                        f"Stage '{stage.id}': gather `path` requires "
                        f"api_version >= 0.8.0."
                    )
                d = _gather_custom_dir(
                    stage.id,
                    ctx.substitute(custom, params=params),
                    group_node.node_dir if group_node is not None else None,
                    [
                        node_dir(n.stage_id, n.module_id, n.param_id, flat=True)
                        for n in key_nodes
                    ],
                    {
                        d_
                        for n in [*nodes_by_id.values(), *nodes]
                        for d_ in (
                            n.node_dir,
                            *(p.rpartition("/")[0] for p in n.outputs.values()),
                        )
                    },
                )
            outputs = {}
            for output_spec in stage.outputs:
                # Only the group label is bound: a template referencing any
                # other lineage label raises in substitute() — the plan-time
                # error design 010 §3.3 wants, never a silent empty sub.
                tmpl = ctx.substitute(output_spec.path, params=params)
                output_path = truncate_path_filename(f"{d}/{tmpl}")
                outputs[output_spec.id] = output_path
                output_to_nodes.setdefault(output_spec.id, []).append(
                    (node_id, output_path)
                )

            node_resources = None
            if getattr(module, "resources", None):
                node_resources = module.resources
            elif getattr(stage, "resources", None):
                node_resources = stage.resources

            nodes.append(
                ResolvedNode(
                    id=node_id,
                    stage_id=stage.id,
                    module_id=module_id,
                    param_id=param_id,
                    module=resolved_module,
                    parameters=params,
                    parent_id=group_node.id if group_node is not None else None,
                    node_dir=d,
                    inputs=inputs,
                    outputs=outputs,
                    input_name_mapping=input_name_mapping,
                    benchmark_name=benchmark.model.get_name(),
                    benchmark_version=benchmark.model.get_version(),
                    benchmark_author=benchmark.model.get_author(),
                    resources=node_resources,
                    template_context=ctx,
                    is_gather=True,
                    gathered_from=member_ids,
                    gather_key=[n.id for n in key_nodes],
                    # A node-grouped gather's lineage is its group node's chain;
                    # members stay in `gathered_from` (and lineage.json).
                    parents=[] if group_node is not None else list(member_ids),
                )
            )

    return nodes


def _gather_custom_dir(stage_id, path, parent_dir, key_segments, taken) -> str:
    """A gather's author-named directory (007 §3.1.6), checked at plan time.

    It replaces the generated segment, so nothing in it tells two nodes apart:
    a node sharing the directory (another gather, or a template subdirectory
    of the group node) would have its parameters.json, lineage.json or outputs
    overwritten. *key_segments*: one `stage.module[.param]` directory per stage
    of a `group_by` list below the anchor, nested under the path (010 §3.2.2).
    *taken*: every directory an earlier node writes into.
    """
    parts = path.strip("/").split("/")
    if path.startswith("/") or not all(parts) or ".." in parts or "." in parts:
        raise ValueError(
            f"Stage '{stage_id}': gather path '{path}' must be a relative "
            f"path without '.' or '..' components."
        )
    if parts[0].startswith(".") or parts[0] in INTERNAL_OUT_DIRS:
        raise ValueError(
            f"Stage '{stage_id}': gather path '{path}' starts with a name "
            f"reserved by omnibenchmark."
        )
    if any(parse_node_segment(part) for part in parts):
        raise ValueError(
            f"Stage '{stage_id}': gather path '{path}' has a component that "
            f"reads as a node directory (STAGE.module...). Pick another name."
        )
    d = "/".join(([parent_dir] if parent_dir else []) + parts + list(key_segments))
    if d in taken:
        raise ValueError(
            f"Stage '{stage_id}': gather path resolves to '{d}', which "
            f"another node already writes into. Two gather nodes of one "
            f"stage are told apart with {{module.id}} or a {{params.<name>}}."
        )
    return d


def _get_output_ids_for_node(node, benchmark) -> dict:
    """Map each output id declared by `node`'s stage to that node's resolved
    path. Used to resolve a downstream stage's declared inputs."""
    stage = benchmark.model.get_stage(node.stage_id)
    if stage is None:
        return {}
    return {
        spec.id: node.outputs[spec.id]
        for spec in stage.outputs
        if spec.id in node.outputs
    }


def expand_scatter_stage(
    stage,
    benchmark,
    resolved_modules_cache: dict,
    resolved_nodes: list,
    nodes_by_id: dict,
    output_to_nodes: dict,
    stages_to_expand: list,
    path_exclusions,
    module_filter,
    target_stage,
    dag_errors: list,
    prune_counts: dict,
    quiet: bool,
    available_capabilities: Optional[set] = None,
    picks: Optional[dict] = None,
) -> list:
    """Expand one ordinary (scatter/chain) stage into ResolvedNodes.

    Appends created nodes to `resolved_nodes`/`nodes_by_id` as it builds (the
    ancestry walk reads them mid-expansion) and registers outputs in
    `output_to_nodes`; returns this stage's nodes. Extracted from the former
    inline expansion loop, plus one addition: inputs come as *bundles*
    (`select_input_bundles`), so a diamond join (#289, api ≥ 0.7.0) expands to
    one node per bundle instead of dropping a branch. The gather sibling is
    `expand_gather_stage`.
    """
    flat = benchmark.model.api_version >= APIVersion.V0_8_0  # 007 §3.1
    current_stage_nodes: list = []
    # How many (input, params) combinations this stage actually attempted. Zero
    # means nothing was generated to prune (an input id resolved to no upstream
    # node); >0 with an empty stage means a filter rejected them all. The
    # empty-stage warning distinguishes the two.
    combinations_seen = 0

    # Module-filter: which modules to expand per stage
    if module_filter:
        is_target_stage = stage.id == target_stage.id
        if is_target_stage:
            modules_to_expand = [m for m in stage.modules if m.id == module_filter]
        else:
            modules_to_expand = stage.modules[:1]
    elif picks is not None:
        modules_to_expand = [
            m for m in stage.modules if obfilter.keeps_module(picks, stage.id, m.id)
        ]
    else:
        modules_to_expand, _ = select_capable_modules(
            stage.modules, module_filter, available_capabilities
        )

    # Input bundles depend only on stage-level state — compute once, not per
    # module. None (vs []) distinguishes "no inputs declared" from "inputs
    # declared but nothing resolvable". Inputs come only from their producers
    # in `output_to_nodes`, never from whichever stage expanded last: a stage
    # with no modules can sort between producer and consumer.
    input_bundles = None
    if stage.inputs:
        declared_input_ids = [
            entry
            for input_col in stage.inputs
            if hasattr(input_col, "entries")
            for entry in input_col.entries
        ]
        input_bundles = select_input_bundles(
            declared_input_ids=declared_input_ids,
            output_to_nodes=output_to_nodes,
            resolved_nodes=resolved_nodes,
            stage_ids_in_order=[s.id for s in stages_to_expand],
            nodes_by_id=nodes_by_id,
        )

    # Input resolution depends only on the bundle (never on module/params):
    # cache (inputs, name mapping, base_path) per member-id tuple.
    resolution_cache: dict = {}

    for module in modules_to_expand:
        module_id = module.id
        cache_key = (stage.id, module_id)

        try:
            if cache_key not in resolved_modules_cache:
                logger.warning(f"      Module {module_id} not in cache, skipping")
                continue

            resolved_module = resolved_modules_cache[cache_key]

            if module.parameters:
                params_list = []
                for param in module.parameters:
                    params_list.extend(Params.expand_from_parameter(param, module_id))
            else:
                params_list = [None]

            # obfilter: prune param combos per the module's pick spec, before the
            # input × param product.
            if picks is not None:
                params_list = obfilter.filter_params(
                    params_list, obfilter.module_spec(picks, stage.id, module_id)
                )

            if input_bundles is not None:
                node_combinations = list(product(input_bundles, params_list))
            else:
                node_combinations = [(None, params) for params in params_list]

            if module_filter:
                node_combinations = node_combinations[:1]

            combinations_seen += len(node_combinations)

            for input_bundle, params in node_combinations:
                # A bundle is the producer node(s) feeding this node: a
                # 1-tuple for a linear node, several for a diamond join
                # (#289). `input_node` is the anchor — the primary (deepest)
                # branch — which gives the id spine and `{module.parent.*}`.
                # Labels come from the whole bundle, not just the anchor.
                members = input_bundle if input_bundle else ()
                input_node = members[0] if members else None
                is_join = len(members) > 1

                # Exclusions are transitive over the full lineage, not just
                # the immediate predecessor: prune if any exclusion rule has
                # both endpoints present along this node's lineage. For a join
                # the lineage is the union over every branch.
                if members:
                    lineage = {module_id}
                    for member in members:
                        lineage |= lineage_module_ids(member, nodes_by_id)
                    if is_lineage_excluded(lineage, path_exclusions):
                        prune_counts["exclude"] += 1
                        logger.debug(
                            f"      Excluding combination: lineage {lineage} "
                            f"violates an exclusion rule"
                        )
                        continue

                if input_node and module.requires:
                    # Gate against every branch's labels, the same lineage the
                    # exclusion check above unions over (010 §5.2).
                    upstream = inherited_provides(members)
                    if not satisfies_requires(module.requires, upstream):
                        prune_counts["requires"] += 1
                        logger.debug(
                            f"      Skipping combination: requires not satisfied for {module_id} "
                            f"(upstream context: {upstream})"
                        )
                        continue

                # Before the hash: param_id feeds the node id, the output
                # directory segment and the human-readable symlink, so two
                # nodes whose `k` really differs must not share one. A bad
                # reference raises out of the per-module `try`, skipping this
                # module's remaining combinations.
                params = resolve_param_refs(members, params)

                param_id = f".{params.hash_short()}" if params else ".default"
                # From 0.8.0 a node without parameters has no `.default` in
                # its id either, as in its directory (007 §3.1.1).
                id_param = "" if flat and not params else param_id

                if is_join:
                    # No single prefix chain: id is a readable stem plus a
                    # short hash of the (sorted) parents (design 010 §5.2).
                    node_id = f"{stage.id}-{module_id}-{join_hash(m.id for m in members)}{id_param}"
                elif input_node:
                    node_id = f"{input_node.id}-{stage.id}-{module_id}{id_param}"
                else:
                    node_id = f"{stage.id}-{module_id}{id_param}"

                inputs = {}
                input_name_mapping = {}
                base_path = None

                if input_node:
                    bundle_key = tuple(m.id for m in members)
                    cached = resolution_cache.get(bundle_key)
                    if cached is None:
                        output_id_to_path = {}

                        # Collect resolvable outputs from every branch's
                        # producer node and its ancestors (union across the
                        # join). Farthest ancestors first so the NEAREST
                        # producer of a shared output id wins (design 010
                        # §3.1).
                        for member in members:
                            for ancestor in reversed(
                                list(iter_ancestors(member, nodes_by_id))
                            ):
                                output_id_to_path.update(
                                    _get_output_ids_for_node(ancestor, benchmark)
                                )
                            output_id_to_path.update(
                                _get_output_ids_for_node(member, benchmark)
                            )

                        if stage.inputs:
                            for input_collection in stage.inputs:
                                if not hasattr(input_collection, "entries"):
                                    continue
                                for input_id in input_collection.entries:
                                    if input_id in output_id_to_path:
                                        sanitized_id = input_id.replace(".", "_")
                                        inputs[sanitized_id] = output_id_to_path[
                                            input_id
                                        ]
                                        input_name_mapping[sanitized_id] = input_id
                                    else:
                                        logger.warning(
                                            f"      Could not resolve input {input_id} for node {node_id}"
                                        )

                        if inputs:
                            from pathlib import Path as PathLib

                            # Node segments first: a flat node adds one part,
                            # so a template subdir must not outweigh a node.
                            deepest_input = max(
                                inputs.values(),
                                key=lambda p: (
                                    node_depth(p) if flat else 0,
                                    len(PathLib(p).parts),
                                ),
                            )
                            base_path = str(PathLib(deepest_input).parent)
                        resolution_cache[bundle_key] = (
                            inputs,
                            input_name_mapping,
                            base_path,
                        )
                    else:
                        inputs, input_name_mapping, base_path = cached
                    # Fresh dicts per node — cached ones must stay pristine.
                    inputs = dict(inputs)
                    input_name_mapping = dict(input_name_mapping)

                ctx = build_template_context(
                    stage=stage,
                    module_id=module_id,
                    module_name=getattr(module, "name", None),
                    input_nodes=members,
                    params=params,
                    module_provides=module.provides,
                )

                prefix = f"{base_path}/" if base_path else ""
                node_path = prefix + node_dir(
                    stage.id, module_id, param_id, members, flat=flat
                )
                # A resolved path holds `{` only below a foreach (design 013).
                in_wild = {w for p in inputs.values() for w in _wildcards(p)}
                over = getattr(stage, "over", None)
                if over:
                    # Close the foreach (013 §3.3): the value's segment leaves
                    # the path, so this node is one per upstream lineage and
                    # its inputs expand over every value at run time.
                    seg = f"/{{{over}}}/"
                    if over not in in_wild or seg not in node_path:
                        raise ValueError(
                            f"Stage '{stage.id}' closes foreach '{over}', but "
                            f"its inputs do not carry it (declared: "
                            f"{sorted(in_wild) or 'none'})."
                        )
                    node_path = node_path.replace(seg, "/", 1)
                foreach = None
                outputs = {}
                for output_spec in stage.outputs:
                    keep = ()
                    if getattr(output_spec, "foreach", None):
                        foreach = (output_spec.foreach, output_spec.id)
                        keep = (output_spec.foreach,)
                    output_path_template = ctx.substitute(
                        output_spec.path, params=params, keep=keep
                    )

                    output_path = f"{node_path}/{output_path_template}"

                    output_path = truncate_path_filename(output_path)

                    outputs[output_spec.id] = output_path
                    if output_spec.id not in output_to_nodes:
                        output_to_nodes[output_spec.id] = []
                    output_to_nodes[output_spec.id].append((node_id, output_path))

                # Every wildcard an input carries must reach the outputs, or
                # the rule cannot be instantiated: rejects nested foreach, flat
                # nesting, and joins anchored outside the foreach branch.
                if in_wild and foreach:
                    raise ValueError(
                        f"Stage '{stage.id}' declares foreach below another "
                        f"foreach ({', '.join(sorted(in_wild))}); nesting is "
                        f"not supported."
                    )
                lost = in_wild - {w for p in outputs.values() for w in _wildcards(p)}
                lost.discard(over)
                if lost:
                    raise ValueError(
                        f"Node {node_id} consumes foreach '{sorted(lost)[0]}' "
                        f"but its outputs do not carry it (flat nesting, or a "
                        f"join whose deepest input is outside the foreach)."
                    )

                node_resources = None
                if hasattr(module, "resources") and module.resources:
                    node_resources = module.resources
                elif hasattr(stage, "resources") and stage.resources:
                    node_resources = stage.resources

                node = ResolvedNode(
                    id=node_id,
                    stage_id=stage.id,
                    module_id=module_id,
                    param_id=param_id,
                    module=resolved_module,
                    parameters=params,
                    parent_id=input_node.id if input_node else None,
                    parents=[m.id for m in members] if is_join else [],
                    node_dir=node_path,
                    inputs=inputs,
                    outputs=outputs,
                    input_name_mapping=input_name_mapping,
                    benchmark_name=benchmark.model.get_name(),
                    benchmark_version=benchmark.model.get_version(),
                    benchmark_author=benchmark.model.get_author(),
                    resources=node_resources,
                    template_context=ctx,
                    foreach=foreach,
                )

                resolved_nodes.append(node)
                nodes_by_id[node.id] = node
                current_stage_nodes.append(node)

            if not quiet:
                logger.info(
                    f"      Created {len([n for n in current_stage_nodes if n.module_id == module_id])} nodes for {module_id}"
                )

        except ValueError as e:
            msg = str(e)
            logger.error(f"      Failed to resolve {module_id}: {msg}")
            dag_errors.append((stage.id, module_id, msg))

        except Exception as e:
            logger.error(f"      Failed to resolve {module_id}: {e}")
            import traceback

            if logger.level <= 10:
                traceback.print_exc()

    # A stage that had modules to expand but produced no nodes should not
    # cascade an empty set downstream silently.
    if modules_to_expand and not current_stage_nodes:
        logger.warning(empty_stage_warning(stage.id, combinations_seen))

    return current_stage_nodes
