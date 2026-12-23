# 004: Omnibenchmark YAML Specification (v15)

[![Status: Accepted](https://img.shields.io/badge/Status-Accepted-blue.svg)](https://github.com/omnibenchmark/docs/design)
[![Version: 15](https://img.shields.io/badge/Version-15-blue.svg)](https://github.com/omnibenchmark/docs/design)

**Authors**: ben
**Date**: 2025-01-20
**Status**: Accepted
**Version**: 15
**Supersedes**: N/A
**Reviewed-by**: daninci
**Related Issues**: #283

## Changes

| Version | Date | Description | Author |
|---------|------|-------------|--------|
| 1       | 2026-01-20 | Initial specification for v0.4 | ben |
| 2       | 2026-03-31 | Add resource allocation (Section 8) | ben |
| 3       | 2026-05-06 | Add provenance metadata (Section 9): canonical_url, derived_from, subset_of | ben |
| 4       | 2026-08-25 | Add api 0.7.0 keywords as sections 3.9-3.12: `provides`/`requires`, `requires_capabilities`, shared output ids, joins and `gather` | ben |
| 5       | 2026-08-25 | Correct stage ordering in §3.3 (topological, not positional); drop §3.8's stale "not yet implemented" note on `provides`/`requires` | ben |
| 6       | 2026-08-25 | `gather[].group_by` is optional; omitting it is the global form (§3.12) | ben |
| 7       | 2026-08-28 | Drop `prefix`; a gather's outputs root at the stage id (§3.12) | ben |
| 8       | 2026-09-15 | §3.9: a `provides` label may not equal a stage id; §3.12: `requires` is rejected on a gather module | ben |
| 9       | 2026-09-25 | §3.13: stage, module and output ids restricted to `[A-Za-z0-9_]` (api 0.8.0) | ben |
| 10      | 2026-10-23 | §3.13: output ids stay free-form; only `=` and whitespace are rejected (api 0.8.0) | ben |
| 11      | 2026-11-03 | §3.14: output validators, declared per output (`outputs[].validators`), run in `validators.env` (api 0.8.0) | ben |
| 12      | 2026-11-05 | §3.15: `foreach` outputs; `over` closes one (api 0.8.0) | ben |
| 13      | 2026-11-25 | §3.12: `gather[].group_by` takes a list of stage ids (api 0.9.0) | ben |
| 14      | 2026-12-08 | §3.5: `{a..b}` ranges in parameter values (api 0.9.0) | ben |
| 15      | 2026-12-11 | §3.2: optional `software_environment` reference (#127); api 0.9.0 `{type, uri}` environments, `software_environments_metadata`, and an included environments file | ben |

## 1. Problem Statement

Omnibenchmark requires a formal specification for its YAML-based benchmark definition format. This specification serves as the canonical reference for:

- Benchmark authors defining computational pipelines
- Tool implementers building parsers and compilers
- Backend generators targeting workflow engines (Snakemake, etc.)

Without a formal specification, the format's semantics are implicit in the implementation, leading to ambiguity and maintenance challenges.

## 2. Design Goals

- **Declarative**: Separate benchmark logic from execution engine details
- **Modular**: Enable reusable components with clear interfaces
- **Reproducible**: Explicit versioning and environment specifications
- **Scalable**: Automatic cartesian product expansion across modules
- **Backend-agnostic**: Compile to multiple workflow engines

### Non-Goals

- Runtime execution details (handled by backends)
- Advanced features like conditional execution, parameterized modules, specialized data modules, or dynamic workflows (future versions)
- Non-YAML formats (JSON Schema, etc.)

## 3. Specification

### 3.1 Document Structure

A valid omnibenchmark YAML document has the following top-level structure:

```yaml
id: <string>                           # Required: unique identifier
benchmarker: <string>                  # Required: author/organization
version: <string>                      # Required: semantic version
description: <string>                  # Optional: human-readable description
api_version: <string>                  # Optional: spec version (default: "0.4")
software_backend: <string>             # Optional: default backend (e.g., "conda")
software_environments: <object>        # Optional: named environments (§3.2)
stages: <array>                        # Required: pipeline stages (≥1)
provenance:                            # Optional: lineage metadata
  canonical_url: <string>             #   URL of the authoritative publication
  derived_from: <string>              #   identifier/URL of the upstream benchmark
  subset_of: <string>                 #   summary hash of the parent benchmark
validators:                            # Optional: output validators (see Section 3.14)
  env: <string>                       #   software_environments id (default: current env)
```

#### Required Fields

- `id`: Alphanumeric identifier (underscores allowed)
- `benchmarker`: Author or organization name
- `version`: Semantic version string
- `stages`: Array of stage definitions (minimum 1)

#### Optional Fields

- `description`: Human-readable benchmark description
- `api_version`: Specification version (default: `"0.3"`)
- `software_backend`: Default execution backend
- `software_environments`: Named environment definitions
- `provenance`: Lineage metadata (see Section 9)
- `validators`: Output validator configuration (see Section 3.14)

### 3.2 Software Environments

Software environments define execution contexts for modules.

#### Host Environment

Direct execution on host system without isolation:

```yaml
software_environments:
  host:
    description: "Direct host execution"
```

This environment is useful for direct execution on the host system without any isolation, and as such it should be used with caution and discouraged for production benchmarks.

#### Container Environment

Execution within containers (Docker, Apptainer, etc.):

```yaml
software_environments:
  my_container:
    description: "Containerized environment"
    apptainer: "docker://ubuntu:22.04"
```

#### Conda Environment

Execution within conda environments:

```yaml
software_environments:
  my_conda:
    description: "Conda environment"
    conda: "environment.yml"  # Path to conda environment file
```

#### Structured Form (api ≥ 0.9.0)

From api 0.9.0 an environment is a list of backends, one `{type, uri}` per
backend it can run under; `software_backend` picks one at run time.
Descriptive fields move to `software_environments_metadata`, keyed by
environment id:

```yaml
software_backend: conda
software_environments:
  py:
    - {type: conda, uri: envs/py.yaml}
    - {type: apptainer, uri: oras://registry.example/py.sif}
software_environments_metadata:          # Optional
  py: {name: Python, description: "3.12 + numpy"}
```

- `type` is one of `conda`, `apptainer`, `docker`, `envmodules`. Each may
  appear once per environment.
- `uri` is a conda file, an apptainer image (local path or URL), a docker image
  or an environment module name. A local conda file or apptainer image lies
  in the plan's directory or below it; a path that leaves it is an error.
- There is no `easyconfig` type: the easybuild backend no longer exists.
- No other keys are accepted. The list form is rejected below 0.9.0. The
  pre-0.9 mapping form (`conda:`, `apptainer:`, `description:` …) still loads
  at 0.9.0 with a deprecation warning; the two forms do not mix in one plan.
- `software_environments_metadata` takes `name` and `description` per declared
  environment. It has no runtime effect and is not part of `summary_hash`, so
  editing a description does not invalidate artifacts.

#### Environments File (api ≥ 0.9.0)

`software_environments` may instead be a path to a YAML file, so environments
can be shared across plans or swapped per site:

```yaml
# plan.yaml
software_backend: apptainer
software_environments: shared/environments.yaml

# shared/environments.yaml
software_environments:
  py:
    - {type: conda, uri: envs/py.yaml}       # shared/envs/py.yaml
software_environments_metadata:              # Optional
  py: {name: Python, description: "3.12 + numpy"}
```

- The file holds `software_environments:` and, optionally,
  `software_environments_metadata:`, nothing else. Metadata sits beside the
  definitions: a plan that includes a file may not declare its own.
- The file uses the list form only, and does not name another file.
- The path is relative to the plan file and stays in the plan's directory or
  below it; a plan loaded from a YAML string cannot include one.
- Local `uri`s inside the file (conda files, apptainer images that are not
  URLs, not absolute) are relative to the included file.
- The include is resolved before validation. `summary_hash` covers the
  environment ids and their uris, with local uris written relative to the
  plan. It covers neither the path of the included file nor the contents of
  the files the uris name: editing a conda file in place does not change the
  hash, as for an inline plan.
- The plan copy that `ob run` keeps in the output directory, and the plan in
  an `ob archive`, have the definitions inline, so each loads without the file.
- Errors in the file report its name and line.

#### Environment Resolution

Environments are declared once, in the header. A module or metric collector
references one by id with `software_environment:`, or omits the reference:

| Reference | Declared environments | `software_backend` | Result |
|-----------|-----------------------|--------------------|--------|
| `env_name` | any | any | `env_name` if declared, else validation error |
| omitted | exactly one | any | the sole environment |
| omitted | none, or more than one | `host` | no environment |
| omitted | none, or more than one | other | validation error |

The `software_environments` block may be left out entirely under the `host`
backend. An explicit reference is always checked, also under `host`, so a typo
fails even where environments are ignored.

The backend receives the resolved environment for directive generation.

### 3.3 Stages

Stages represent logical phases in the pipeline.

```yaml
stages:
  - id: <string>                       # Required: unique stage identifier (§3.13)
    modules: <array>                   # Required: module list (≥1)
    inputs: <array>                    # Optional: input dependencies
    outputs: <array>                   # Optional: output declarations
    provides: <array>                  # Optional: lineage labels (api 0.7+, §3.9)
    gather: <array>                    # Optional: fan-in specs (api 0.7+, §3.12)
    resources: <object>                # Optional: resource requirements (§7)
```

`inputs:` and `gather:` are alternatives: a gather stage collects by output id
instead of declaring chain inputs.

#### Stage Ordering

- Dependencies come from the input/output declarations, not from position: a
  stage may be declared before a stage that produces one of its inputs.
- Stages are expanded in topological order of those dependencies. Declaration
  order only breaks ties between independent stages, and the sort is stable, so
  identical documents expand identically.
- A stage may consume the outputs of any upstream stage, not only its immediate
  predecessor: inputs resolve along the whole ancestor chain, and — from api
  0.7.0 — across branches as well (§3.12).

### 3.4 Modules

Modules are concrete implementations within stages.

```yaml
modules:
  - id: <string>                       # Required: unique module ID
    software_environment: <string>     # Optional: environment reference (§3.2)
    repository: <object>               # Required: source location
    name: <string>                     # Optional: human-readable name
    parameters: <array>                # Optional: module parameters
    exclude: <array>                   # Optional: module ids this module must not share a path with
    requires: <object>                 # Optional: lineage gate, label → value (api 0.7+, §3.9)
    provides: <object>                 # Optional: label → value bindings (api 0.7+, §3.9)
    requires_capabilities: <array>     # Optional: host capabilities (api 0.7+, §3.10)
    resources: <object>                # Optional: resource requirements (§7)
```

#### Required Fields

- `id`: Unique identifier within stage (used as wildcard value; charset §3.13)
- `repository`: Source code specification

`software_environment` may be omitted when exactly one environment is declared
or the backend is `host` (§3.2).

#### Repository Specification

```yaml
repository:
  url: <string>      # Repository URL (git, local path, etc.)
  commit: <string>   # Commit hash, tag, or branch
```

### 3.5 Parameters

Parameters are passed to module execution as GNU-style command-line arguments.

```yaml
parameters:
  - key1: value1
    key2: value2
  - key3: value3
```

Resolves to: `--key1 value1 --key2 value2 --key3 value3`

#### Reserved Parameters

The system automatically provides:

- `--name`: Module ID for current execution (e.g., `--name D1`)
- `--output_dir`: Output directory path (e.g., `--output_dir data/D1/29b6dbbe`)

Modules MUST NOT declare these in their YAML configuration.

#### Parameter Values

- **String**: Passed directly (`evaluate: "1+1"` → `--evaluate 1+1`)
- **List**: One Cartesian axis; each element runs as its own node.
- **Range** (api ≥ 0.9.0): a string holding `{a..b}` expands to a list,
  bounds inclusive: `s{1..3}` → `[s1, s2, s3]`. Padding follows bash: a
  leading zero on either bound pads to the wider one (`s{08..10}` →
  `s08, s09, s10`; `{1..010}` → `001 … 010`). Ranges inside a list are
  flattened in place, and several ranges in one string multiply. A
  descending range is an error. Only non-negative integer bounds form a
  range: `{a..c}`, `{1..9..2}` and `{-1..1}` stay literal, as does any
  range below 0.9.0 or in the legacy `values:` form. The value MUST be
  quoted; unquoted, `{1..2}` is a YAML mapping.
- **Lineage reference**: `{LABEL.params.KEY}` resolves, per lineage, to the
  value of `KEY` in the parameters of the node providing lineage label `LABEL`
  (`k: "{source.params.ideal_components}"`, with `provides: [source]` on an
  upstream stage). `LABEL` is the same label namespace `requires:` matches
  against. Labels are inherited downstream, so the reference resolves at any
  depth; below a fan-in join, a label from any branch resolves. A
  whole-value reference keeps the upstream value's type, so the resolved node is
  indistinguishable from one written with the literal inline — including its
  parameter hash, hence its output directory. An embedded reference
  (`tag: "run-{source.params.n}"`) interpolates as text; text that matches no
  reference is left alone, so literal braces in a value are safe.

  Resolution happens at plan time, before the parameter hash is taken. An
  unresolvable reference — unknown label, or an upstream module declaring no
  such parameter — is a `DAG construction failed` error. It is *not* a
  conditional-execution mechanism; use `requires:` or `exclude:` to drop a
  combination.

  In a gather with `group_by` (api ≥ 0.8.0), references resolve from the group
  node's lineage, never from the members (design 010 §3.2.1). A global gather,
  or any gather before 0.8.0, has no lineage, so a reference there is an error.

#### Wildcard-Based Resolution

Parameters are mapped to wildcard values:

```yaml
modules:
  - id: D1
    parameters:
      - evaluate: "1+1"
  - id: D2
    parameters:
      - evaluate: "2+2"
```

Backend mapping (Snakemake example):

```python
params:
    evaluate=lambda wildcards: {"D1": "1+1", "D2": "2+2"}[wildcards.dataset]
```

### 3.6 Inputs and Outputs

#### Output Declarations

Stages declare what they produce:

```yaml
outputs:
  - id: data.raw                       # Output identifier
    path: "{dataset}_data.json"        # Path template with wildcards
```

- `id`: Used for referencing in downstream stages
- `path`: Template with `{wildcard}` placeholders. Here, {dataset} is a special case, which is replaced with the module ID of the initial stage.

#### Input Declarations

Stages declare dependencies on upstream outputs:

```yaml
inputs:
  - data.raw                           # Simple reference
```

#### Input Resolution

The compiler maintains an output registry:

1. Register outputs: `data.raw → "data/{dataset}/{dataset}_data.json"`
2. Resolve inputs by lookup
3. Pass to modules: `--data.raw data/{dataset}/{dataset}_data.json`

### 3.7 Path Strategy

#### Default Nesting

Hierarchical structure:

```
<stage_id>/<wildcard_pattern>/<params_hash>/<output_file>
```

Example:
- Stage: `data`, Module: `D1`, Output: `{dataset}_data.json`
- Resolved: `data/{dataset}/29b6dbbe/{dataset}_data.json`

#### Parameter Hash

A deterministic hash distinguishes parameter combinations:

**Algorithm:**
1. Extract all parameters from module
2. Sort key-value pairs lexicographically by key
3. Serialize to canonical form: `"key1=value1,key2=value2,..."`
4. Apply SHA256 hash
5. Truncate to first 8 characters

**Example:**

```python
# Parameters: {evaluate: "1+1", size: "100"}
# Sorted: [("evaluate", "1+1"), ("size", "100")]
# Canonical: "evaluate=1+1,size=100"
# SHA256: "f4a3b2c1d5e6f7a8b9c0d1e2f3a4b5c6..."
# Result: "f4a3b2c1"
```

**Special cases:**
- Empty parameters → hash of empty string
- List values → comma-joined before hashing

### 3.8 Wildcard System

#### Wildcard Naming

Wildcard names are extracted from output path templates:

- `{dataset}_data.json` → wildcard name: `dataset`
- `result_{method}.txt` → wildcard name: `method`

**Fallback:** If no wildcard in template, use lowercased stage ID.

**Conflict resolution:** If extracted wildcard already inherited, use stage ID.

#### Wildcard Values

Module IDs become wildcard values:

```yaml
stages:
  - id: data
    modules:
      - id: D1
      - id: D2
    outputs:
      - path: "{dataset}_data.json"
```

Results in: `{dataset: [D1, D2]}`

#### Wildcard Propagation

Wildcards accumulate through pipeline, creating cartesian products:

```
Stage 1 (data):    {dataset: [D1, D2]}
Stage 2 (methods): {dataset: [D1, D2], method: [M1, M2]}
Stage 3 (metrics): {dataset: [D1, D2], method: [M1, M2], metric: [R1, R2]}
```

Downstream stages inherit wildcards from upstream dependencies.

#### Cartesian Exclusions

Modules can exclude specific combinations. Each entry is a **module id**; any
execution path containing both this module and a listed one is pruned:

```yaml
modules:
  - id: D2
    exclude: [M2]  # drop every path containing both D2 and M2
```

Semantics:

- **Matched by module id.** Entries are module ids, not stage ids or paths.
  A non-matching entry (wrong level, or a typo) prunes nothing. It is not an error;
  `ob validate plan` reports it as a warning (`unknown-module`).
- **Transitive.** The two modules need not be in adjacent stages — any path
  carrying both is pruned, however many stages separate them.
- **Symmetric.** `D2: exclude [M2]` and `M2: exclude [D2]` prune the same paths;
  declare it wherever it reads most naturally.
- **OR over the list.** `exclude: [M2, M3]` is two independent rules (drop D2+M2,
  drop D2+M3). There is no "exclude only when both present" (AND) form; richer
  conditions belong to the lineage gate in §3.9.

### 3.9 Lineage labels: `provides` and `requires` (api ≥ 0.7.0)

A stage declares label *names*; its modules bind label *values*; downstream
modules gate on those values. Rationale and diagnostics:
[008-filtering.md §3.5](./008-filtering.md).

```yaml
stages:
  - id: data
    provides: [dataset_size]           # the stage owns this label (the axis)
    modules:
      - id: small_set
        provides: {dataset_size: sm}   # this module's value on that axis
      - id: huge_set
        provides: {dataset_size: lg}

  - id: methods
    inputs: [data.raw]
    modules:
      - id: cheap_method
        requires: {dataset_size: sm}   # runs only on lineages carrying sm
```

| Keyword | Level | Type | Meaning |
|---|---|---|---|
| `provides` | stage | array of strings | Label names this stage advertises |
| `provides` | module | object | label → value for this module's nodes |
| `requires` | module | object | label → required value; the module runs only where all match |

Rules:

- **A label is owned by exactly one stage.** Two stages declaring the same
  label is a parse-time error — the value would otherwise depend on where in
  the lineage you stand.
- **A label may not be named after a stage.** A gather groups by a stage id and
  binds a label of that name to the ancestor module id (§3.12), so a `provides`
  label sharing it would carry a different value on either side of the cut.
  Parse-time error.
- A module may only bind labels its stage declares; an unknown key is a
  parse-time error, not a silent fall-through.
- Unbound labels default to the **module id**, which is the zero-config
  "label = module identity" pattern.
- `name` and `dataset` are reserved builtins and may not be declared.
- `requires` on a module in an initial stage (no `inputs:`) is a parse-time
  error: there is no upstream lineage to match.
- Matching is exact string equality. Values are AND-ed.

### 3.10 Capability gating: `requires_capabilities` (api ≥ 0.7.0)

Where `requires` asks about the *data*, `requires_capabilities` asks about the
*host*. Both must pass for a module to run.

```yaml
modules:
  - id: gpu_method
    requires_capabilities: [gpu, large_mem]
```

The module is pruned unless every listed capability is supplied at run time:

```
ob run benchmark.yaml --with-capability gpu --with-capability large_mem
```

Capabilities are host facts, never lineage labels; they do not propagate
downstream and cannot be gated on with `requires`. `-m/--module` bypasses the
gate. See [008-filtering.md §3.3](./008-filtering.md).

### 3.11 Shared output ids

An output id declared by more than one stage is a **contract**: the files are
interchangeable for any consumer referencing that id.

```yaml
stages:
  - id: method_a
    outputs:
      - id: clustering                 # same id, deliberately
        path: "{name}_assignments.tsv"
  - id: method_b
    outputs:
      - id: clustering
        path: "{name}_labels.tsv"
```

When a consumer references an id with several producers, what happens depends
on whether one producer runs downstream of another:

- **Downstream of each other** — the downstream one wins; the upstream is
  *shadowed*. Its file is still written; consumers bind to the nearer producer.
- **On parallel branches** — they are *alternatives* and all of them run: the
  consumer expands once per producer.

A `gather` (§3.12) ignores shadowing and collects every producer. Full rules:
[010-gather.md §3.1](./010-gather.md).

### 3.12 Fan-in: joins and `gather` (api ≥ 0.7.0)

Two ways for a stage to consume more than one upstream node at once.

#### Joins

A stage whose declared inputs come from **divergent branches** (neither
producer is upstream of the other) resolves to a single node with several
parents, one per compatible combination of branches.

```yaml
  - id: compare
    inputs:
      - method_a.result                # branch A
      - method_b.result                # branch B
```

Branches are paired only when their lineages agree at every stage they share,
so a join never crosses datasets. Below api 0.7.0 this is rejected at
validation time. A join's output directory extends its deepest input's and
carries a digest of its parent set, so two joins sharing a branch do not
collide.

#### Gather

A gather collects **every node producing a shared output id** and partitions
them by a stage they descend from, emitting one node per group.

```yaml
  - id: metrics
    gather:
      - from: clustering               # Required: output id to collect
        group_by: data                 # Required: stage id to group by
    modules:
      - id: summarizer
        software_environment: env
        repository: {url: ..., commit: ...}
    outputs:
      - id: metrics.summary
        path: "{data}_summary.tsv"     # {data} = the group value
```

| Keyword | Level | Type | Meaning |
|---|---|---|---|
| `gather` | stage | array of objects | Fan-in specs; replaces `inputs:` for this stage |
| `gather[].from` | — | string | Output id to collect; every producer is a member |
| `gather[].group_by` | — | string or array of strings | **Stage id**, or list of them (api ≥ 0.9.0), to partition members by. Optional: omitted, every producer lands in one node (the global form) |

Rules:

- `from` must name an id some stage produces; zero producers is a parse-time
  error. Members are collected after pruning (`exclude`, `requires`,
  capabilities).
- `group_by`, when given, must name a real stage. Members are grouped by the
  **ancestor module id** of that stage, so parameter expansions of one module
  land in the same group. Omitting it collects every producer into a single
  node and drops the group segment from the output path — the shape a
  `metric_collector` has.
- All `gather` entries on a stage must share one `group_by`, and "no
  `group_by`" counts as one: a global entry cannot be mixed with a grouped one.
- A `group_by` list (api ≥ 0.9.0) names real stages, one of which every other
  descends from: the anchor. Members are keyed by their anchor node plus their
  module and parameters at each other listed stage; unlisted stages below the
  anchor merge ([010 §3.2.2](./010-gather.md)). Order does not matter, and all
  entries on a stage share one set.
- `requires` on a gather module is a parse-time error: a gather collects members
  from many lineages at once, so there is no single lineage to match. Put the
  `requires` on the modules producing the gathered id, where it decides which
  members are collected. `group_by` may not name a stage called `name` or
  `dataset` — the group key is bound under the stage id and would clobber that
  builtin.
- A gather **cuts the lineage chain**: its node has no parent, its outputs land
  under `<stage>/<group>/<module>/<params>/` — the cut tree roots at the stage
  id, so it needs no author-supplied path and two gathers cannot collide — and
  it carries exactly one label — the `group_by` stage id, bound to the group value and usable in
  output templates. Referencing any other label is a plan-time error.
- Downstream stages chain off a gather normally (scatter after gather).

The contributing nodes a path can no longer encode are recorded in a
`lineage.json` sidecar next to the outputs. See
[010-gather.md](./010-gather.md) for the full model.

### 3.13 Identifier charset (api ≥ 0.8.0)

Stage and module ids match `[A-Za-z_][A-Za-z0-9_]*`: letters, digits and
underscores, not starting with a digit. Node ids join stage and module ids
with `-` and `.` (`{parent}-{stage}-{module}.{params}`). Keeping both out of
the ids makes a node id parse back into its segments, which the un-nested
output layout relies on. Below 0.8.0, an id that breaks the rule loads with a
deprecation warning.

Output ids (including metric collector outputs) are free-form and keep the
pre-0.8 charset (`data.raw` is fine). From 0.8.0 they may not contain `=` or
whitespace, which would break `--output id=PATH` (009 §3.2). Output ids are
never used as Snakemake or bash names (009 §3.3).

Output ids are unique within a stage, at every api version.

### 3.14 Output validators (api ≥ 0.8.0)

A validator is a script that checks one file a stage produces. Validation is an
optional post-run gate: `ob validate outputs` records a verdict per file, and the
status report displays it.

```yaml
validators:                 # Optional
  env: <string>             # Optional: a software_environments id; all validators run here.
                            #   Omitted: the current environment (not reproducible).

stages:
  - id: PCA
    outputs:
      - id: pcas_tsv
        path: "{module.id}_pcas.tsv"
        validators:                     # Optional, default []
          - script: checks/pcas.R       # relative to the plan
          - script: checks/no_nan.py
```

Validators are declared on a stage output and apply to that output for every
module of the stage; metric collector outputs reject them. Only declared validators run; there is no directory lookup.
The interpreter follows the extension: `.py` → `python3`, `.R` → `Rscript`,
anything else → `bash`. Each script:

- receives the produced file's path as its only argument;
- exits 0 to pass and any other code to fail. 126 and 127, which a missing script
  or interpreter also produces, mean it could not run, recorded as `error`;
- runs in `validators.env`.

`ob validate plan` and `ob validate outputs` reject an undeclared
`validators.env` and a declared `script` that does not exist. `ob run` does not
check scripts: a missing optional check never blocks a run. An env that fails to
resolve is an error, never a silent fallback to the host.

`ob validate outputs` runs every validator against every produced file of its
output, through a generated Snakefile under `out/.validation/`. It writes one
verdict per (file, validator), with the script path and its sha256, so editing a
script reruns its validations. Each script runs from a copy under
`out/.validation/scripts/<sha256>`, so a container backend, which mounts only
`out/`, can see it, and the script that ran stays next to its verdict. Verdicts of validators no longer in the plan are
deleted before the run. The Snakemake log goes to
`out/.validation/snakemake.log`. The command exits 1 if any verdict is not a
pass, or if the plan declares no validators.

The status report only reads verdicts. A file with several validators shows the
worst (fail, then error, stale, pass). A verdict is `stale` when its file is
newer, or when its script's sha256 no longer matches; a missing file has none. `out/.validation/` is internal state: `ob archive` and
`ob collect` skip it.

`validators` are not part of `Benchmark.summary_hash()` (§9): adding or
editing one leaves the hash, and so obfilter parents and storage tags, unchanged.

TODO: per-validator `env` override; validator `args`; severity.

### 3.15 `foreach` outputs (api ≥ 0.8.0)

An output whose file count the module decides at run time declares the name it
captures. The path starts with that name as its first segment and uses it
nowhere else:

```yaml
outputs:
  - id: counts
    path: "{sample}/counts.h5"
    foreach: sample
```

The module receives `--output counts=<abs node dir>/{sample}/counts.h5` and
writes one file per value it chooses, substituting `{sample}` itself; values
match `[^/]+`. Each file feeds its own node in every downstream stage, and a
`gather` (§3.12) collects them like any other members. Downstream modules see
a single input path.

A captured value is not a lineage label: `requires`, `exclude` and `group_by`
cannot refer to it. At most one `foreach` output per stage, none on metric
collectors, and no `foreach` below another. Design: 013.

A stage closes a `foreach` with `over`, naming the captured value:

```yaml
- id: concat
  inputs: [counts, processed]
  over: sample
```

One node per upstream lineage; every other axis (modules, parameters, stages
between) stays distinct. Each input the capture reaches is passed as one flag
followed by every value's path, in sorted value order, the same order for
every input. The value's segment leaves the node's path. `over` names a
declared capture, needs inputs, and excludes `gather`. A `gather` with
`group_by` is the complement: it keeps one axis and merges the rest.

## 4. Complete Example

### Simple Multi-Stage Pipeline

```yaml
id: MethodBenchmark
version: "1.0"
benchmarker: "Benchmark Team"
api_version: "0.3"

software_environments:
  host:
    description: "Host execution"

stages:
  # Stage 1: Data generation
  - id: data
    modules:
      - id: D1
        software_environment: "host"
        repository:
          url: "bundles/data.bundle"
          commit: "abc123"
        parameters:
          - n: "100"
      - id: D2
        software_environment: "host"
        repository:
          url: "bundles/data.bundle"
          commit: "abc123"
        parameters:
          - n: "1000"
    outputs:
      - id: data.raw
        path: "{dataset}_data.json"

  # Stage 2: Method execution
  - id: methods
    modules:
      - id: M1
        software_environment: "host"
        repository:
          url: "bundles/method.bundle"
          commit: "def456"
        parameters:
          - algo: "fast"
      - id: M2
        software_environment: "host"
        repository:
          url: "bundles/method.bundle"
          commit: "def456"
        parameters:
          - algo: "accurate"
    inputs:
      - data.raw
    outputs:
      - id: methods.result
        path: "{dataset}_{method}_result.json"
```

### Compiled Snakemake (conceptual)

```python
# Cartesian product: D1×M1, D1×M2, D2×M1, D2×M2
rule all:
    input:
        expand("methods/{dataset}/{method}/29b6dbbe/{dataset}_{method}_result.json",
               dataset=["D1", "D2"],
               method=["M1", "M2"])

rule data:
    output:
        "data/{dataset}/a1b2c3d4/{dataset}_data.json"
    params:
        n=lambda wildcards: {"D1": "100", "D2": "1000"}[wildcards.dataset]
    shell:
        "data_gen --name {wildcards.dataset} --output_dir data/{wildcards.dataset}/a1b2c3d4 --n {params.n}"

rule methods:
    input:
        "data/{dataset}/a1b2c3d4/{dataset}_data.json"
    output:
        "methods/{dataset}/{method}/29b6dbbe/{dataset}_{method}_result.json"
    params:
        algo=lambda wildcards: {"M1": "fast", "M2": "accurate"}[wildcards.method]
    shell:
        "method --name {wildcards.method} --output_dir methods/{wildcards.dataset}/{wildcards.method}/29b6dbbe --data.raw {input} --algo {params.algo}"
```

## 5. Implementation Notes

### Current Limitations

- **Nested parameters**: Object-valued parameters not fully supported
- **Cartesian exclusions**: Simplified implementation needs enhancement
- **Wildcard extraction**: Limited conflict resolution logic

### Backend Requirements

Backends must support:

1. **Cartesian product expansion**: Generate all wildcard combinations
2. **Parameter mapping**: Map module parameters to wildcard values
3. **Path templating**: Substitute wildcards in path templates
4. **Environment directives**: Translate environment specs to backend syntax
5. **Dependency resolution**: Wire inputs to upstream outputs

## 7. Resource Allocation

> **Status:** Implemented.

### 7.1 Overview

Stages, modules, and metric collectors can declare resource requirements via an optional `resources:` block. These are translated directly into Snakemake `resources:` directives, enabling efficient parallel scheduling.

### 7.2 Schema

```yaml
resources:
  cores: <integer>      # Optional: CPU cores per task
  mem_mb: <integer>     # Optional: memory in MiB
  disk_mb: <integer>    # Optional: disk space in MiB
  runtime: <integer>    # Optional: expected runtime in minutes
```

All fields are optional, but at least one must be present if a `resources:` block is declared.

| Field | Type | Unit | Description |
|-------|------|------|-------------|
| `cores` | integer | — | Logical CPU cores to allocate per task |
| `mem_mb` | integer | MiB | Physical memory to allocate per task |
| `disk_mb` | integer | MiB | Disk space required per task |
| `runtime` | integer | minutes | Expected wall-clock runtime (used by Snakemake to prioritise long tasks) |

### 7.3 Placement

`resources:` can appear at three levels:

**Stage level** — applies to all modules in the stage:

```yaml
stages:
  - id: clustering
    resources:
      cores: 20
      mem_mb: 16000
    modules:
      - id: fastcluster
      - id: sklearn
```

**Module level** — overrides the stage default for that module:

```yaml
stages:
  - id: clustering
    resources:
      cores: 20
      mem_mb: 16000
    modules:
      - id: fastcluster
        # inherits stage resources
      - id: lightweight
        resources:
          cores: 4
          mem_mb: 4000
```

**Metric collector level**:

```yaml
metric_collectors:
  - id: plotting
    resources:
      cores: 4
      mem_mb: 8000
```

### 7.4 Resolution Hierarchy

Resources are resolved with **most-specific-wins** precedence:

1. Module-level `resources:` (highest priority)
2. Stage-level `resources:`
3. Global default: `cores=2` (applied when no `resources:` block is present anywhere in the chain)

### 7.5 Snakemake Mapping

Each non-`null` resource field is emitted as a Snakemake `resources:` entry. The `cores` field additionally sets the `threads:` directive so Snakemake accounts for CPU consumption in its scheduler.

```python
rule clustering_fastcluster_abc12345:
    threads: 20
    resources:
        cores=20,
        mem_mb=16000,
    shell: ...
```

Fields absent from the `resources:` block are not emitted (Snakemake uses its own defaults for unspecified resources).


### 7.6 Controlling parallelism at runtime

Pass `--resources` to the generated Snakemake invocation to cap total consumption:

```bash
# Cap to 100 cores and 128 GiB RAM across all concurrent rules
snakemake --cores 100 --resources mem_mb=131072
```

Snakemake's greedy scheduler will run as many rules in parallel as fit within the declared resource pool.

#### Default memory budget

Snakemake schedules on a rule's `mem_mb` only when a global limit for `mem_mb` exists. `ob run` therefore passes `--resources mem_mb=<90% of physical RAM>` on a local run, so that a stage declaring `mem_mb` is not started more times than the machine has memory for.

- The budget limits how many jobs start. It does not cap what a running job uses.
- Rules that declare no `mem_mb` are unaffected.
- A rule declaring more than the budget still runs, alone.
- To set another budget: `ob run plan.yaml -- --resources mem_mb=64000`.
- No budget is added when `--executor`, `--profile` or `--workflow-profile` is passed to Snakemake, or when physical RAM cannot be read.

### 7.7 Complete example

```yaml
id: ResourceExample
version: "1.0"
benchmarker: "Benchmark Team"

software_environments:
  host:
    description: "Host execution"

stages:
  - id: data
    # No resources: global default applies (cores=2)
    modules:
      - id: generator
        software_environment: host
        repository: { url: "...", commit: "abc" }

  - id: clustering
    resources:
      cores: 20
      mem_mb: 16000
    modules:
      - id: fastcluster
        software_environment: host
        repository: { url: "...", commit: "def" }

      - id: lightweight
        resources:
          cores: 4
          mem_mb: 4000
        software_environment: host
        repository: { url: "...", commit: "def" }

metric_collectors:
  - id: plotting
    resources:
      cores: 4
      mem_mb: 8000
    software_environment: host
    repository: { url: "...", commit: "ghi" }
    inputs: [clustering.result]
    outputs:
      - id: plot
        path: "plot.html"
```

## 9. Provenance Metadata

The optional `provenance` block records lineage relationships between benchmarks. All fields are informational — the runtime does not act on them today, but they are preserved in the parsed model for tooling and future use.

```yaml
provenance:
  canonical_url: "https://omnibenchmark.org/b/clustering-benchmark"
  derived_from: "clustering-benchmark"
  subset_of: "a1b2c3d4"
```

### Fields

| Field | Type | Description |
|-------|------|-------------|
| `canonical_url` | string (URL) | Where the authoritative, published version of this benchmark lives. Useful when a benchmark is mirrored or forked across organisations. |
| `derived_from` | string | Identifier or URL of the upstream benchmark this one was forked or adapted from. Intended to be populated automatically by a future `ob fork` command. |
| `subset_of` | string | Summary hash of the parent benchmark of which this is a strict subset (e.g. fewer stages, modules, or parameter grid). The hash should match the value returned by `Benchmark.summary_hash()` once that method is public. |

### Rationale

These fields answer three common questions:

- **Where is the canonical version?** (`canonical_url`) — multiple groups may publish mirrors or slight variants of the same benchmark. This field points back to the source of truth.
- **Where did this come from?** (`derived_from`) — tracks intellectual lineage. When/if a `fork` command is added, it will write this field automatically.
- **Is this a strict subset?** (`subset_of`) — a reduced benchmark (e.g. a quick-run variant with fewer methods) can declare which full benchmark it was derived from, enabling tools to aggregate or compare results across the two. It also allows for automated filtering and grouping of benchmarks by their subset relationship. For instance, a web editor can offer a wizard to select subsets of a benchmark for "slicing and dicing" the plan themselves, and export the subset in a standard compact notation.

### Notes on `subset_of` hashing

`subset_of` should be the value returned by `Benchmark.summary_hash()` on the parent benchmark. This is the same hash used to tag storage artifacts (see design/003-storage.md, Section 3 — "HASH of benchmark yaml"). It covers the execution-relevant fields only: `id`, `software_backend`, `software_environments`, `stages`, and `metric_collectors`. Descriptive fields (`benchmarker`, `authors`, `description`), the `version` string (already encoded separately in the artifact version tag as `VERSION-HASH`), storage configuration, `api_version`, and `provenance` itself are all excluded so that purely administrative edits do not invalidate artifact lineage.

The hash follows the same canonicalize-then-SHA256 convention as parameter set hashing: the execution fields are serialised to canonical JSON (`json.dumps(..., sort_keys=True)`) and the full 64-character hex digest is the output. The short 8-character form (first 8 hex chars) matches the `HASH` component of the `VERSION-HASH` artifact tag described in 003-storage.md.

## 8. References

1. [Omnibenchmark Documentation](https://docs.omnibenchmark.org)
2. [Snakemake Documentation](https://snakemake.readthedocs.io)
3. [Semantic Versioning](https://semver.org)
