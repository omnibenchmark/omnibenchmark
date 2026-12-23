# 007: Output Folder Layout and Runtime Manifest

[![Status: Draft](https://img.shields.io/badge/Status-Draft-yellow.svg)](https://github.com/omnibenchmark/docs/design)
[![Version: 2](https://img.shields.io/badge/Version-5-blue.svg)](https://github.com/omnibenchmark/docs/design)

**Authors**: ben
**Date**: 2026-02-19
**Status**: Draft
**Version**: 5
**Supersedes**: N/A
**Reviewed-by**: TBD
**Related Issues**: TBD

## Changes

| Version | Date | Description | Author |
|---------|------|-------------|--------|
| 0.1 | 2026-02-19 | Initial draft — output layout + runtime manifest | ben |
| 0.2 | 2026-08-25 | Fix the parameter-hash cross-reference: 004 §3.7, not §3.8 | ben |
| 0.3 | 2026-09-29 | §3.1: layout v2 (api 0.8.0): one directory per node, readable view under `by-params/`; nested layout deprecated | ben |
| 0.4 | 2026-11-04 | §4.6: run log and out-dir identity; `--dry` writes no `.metadata/` | ben |
| 5 | 2026-11-25 | §3.1.6: a `path` gather grouped by a list nests one key directory per stage below the anchor; readers take them from `lineage.json` `key` | ben |

## 1. Problem Statement

Every `ob run` invocation materialises a tree of files under the configured output directory (default: `out/`). The layout of that tree — which subdirectories exist, what each one contains, and how the files relate to each other — is implicit in the implementation and has never been formally documented.

Additionally, there is no lightweight, structured record of the *execution environment* in which a benchmark was run. The telemetry system (006) captures a rich distributed trace, but requires `--telemetry` to be enabled. A minimal "who ran this, on what machine, when" record should always be written, regardless of whether telemetry is active.

This document:

1. Formally specifies the output folder layout produced by `ob run`.
2. Defines the `manifest.json` file that records runtime environment metadata for every run.

## 2. Design Goals

- **Documented**: Every directory and file under `out/` has a defined purpose.
- **Stable run identity**: Each invocation of `ob run` is assigned a UUID that appears in the manifest (and in the telemetry trace when telemetry is enabled), so outputs from multiple runs can be correlated.
- **Zero-config provenance**: Host metadata is captured automatically, without any additional flags.
- **Non-intrusive**: No changes to module execution; manifest is written by the orchestrator, not by individual modules.
- **Extensible**: The manifest schema uses a flat JSON object; new fields can be added without breaking readers.

### Non-Goals

- Replacing the telemetry system (006) — the manifest is a complement, not a substitute.
- Capturing per-rule resource usage (CPU time, peak memory) — that belongs in telemetry rule spans.
- Defining remote storage layouts (see 003).

## 3. Output Folder Layout

After a successful (or partial) `ob run`, the output directory has the following structure:

```
out/                               # configurable via --out-dir
│
├── Snakefile                      # generated explicit Snakefile (all wildcards resolved)
│
├── .metadata/                     # provenance and configuration records
│   ├── manifest.json              # run UUID + host metadata (this document, §4)
│   ├── runs.jsonl                 # one line per run: benchmark identity + selection (§4.6)
│   ├── benchmark.yaml             # verbatim copy of the benchmark YAML used for this run
│   ├── benchmark-<hash8>.yaml     # the same copy, kept per summary_hash (§4.6)
│   ├── filter-<sha8>.json         # --filter blob of a filtered run (§4.6)
│   ├── nodes-<sha8>.json          # node ids a run resolved (§4.6)
│   └── modules.txt                # list of resolved modules with repo URLs and commits
│
├── .logs/                         # execution logs
│   ├── snakemake_<timestamp>.log  # captured stdout/stderr from the snakemake process
│   └── <rule_name>.log            # per-rule log (stdout/stderr of the module command)
│
├── .modules/                      # checked-out module source trees (git cache worktrees)
│   └── <repo>/<commit>/           # one directory per (repository, commit) pair
│
├── telemetry.jsonl                # OTLP JSON Lines trace (only when --telemetry)
│
└── <stage_id>/                    # benchmark outputs, one top-level dir per stage
    └── <module_id>/
        └── .<param_hash>/         # deterministic 8-char SHA256 hash of parameters
            └── <output_files>     # as declared in the benchmark YAML outputs[].path
```

### Directory descriptions

| Path | Purpose | Always present |
|------|---------|----------------|
| `Snakefile` | Fully materialised Snakefile; all wildcards resolved to concrete paths. Can be run standalone with `snakemake --cores N`. | Yes |
| `.metadata/` | Human- and machine-readable provenance. Safe to archive with results. | Yes |
| `.metadata/manifest.json` | Run UUID, timestamp, and host metadata (see §4). | Yes |
| `.metadata/benchmark.yaml` | Verbatim copy of the benchmark YAML. | Yes |
| `.metadata/runs.jsonl`, `benchmark-<hash8>.yaml`, `filter-<sha8>.json`, `nodes-<sha8>.json` | Run log and the files its lines reference (§4.6). Append-only; never overwritten. | After the first run |
| `.metadata/modules.txt` | Human-readable list of modules, their repository URLs, commit hashes, and entrypoints. | Yes |
| `.logs/` | All execution logs. | Yes (created before Snakemake runs) |
| `.logs/snakemake_<ts>.log` | Full stdout/stderr from the Snakemake process. Timestamped to allow multiple runs in the same output dir. | Yes |
| `.logs/<rule>.log` | Per-rule output captured by `tee` inside the shell command. | Only for executed rules |
| `.modules/` | Source trees for resolved modules. Populated during the resolution phase. | Yes |
| `telemetry.jsonl` | OTLP-compatible distributed trace (see 006). | Only with `--telemetry` |
| `<stage>/` | Stage output directories, nested by `module_id/param_hash/`. | After execution |

### Notes on output nesting

The default nesting strategy (`nested`) mirrors the upstream DAG:

```
<stage_1>/<module_1>/.<hash_1>/<file>
<stage_1>/<module_1>/.<hash_1>/<stage_2>/<module_2>/.<hash_2>/<file>
```

The `<param_hash>` component is prefixed with `.` (dot) so it is hidden by default on Unix systems and clearly distinguished from module IDs.  The hash is the first 8 characters of the SHA256 of the sorted key=value parameter string (see [004 §3.7, "Parameter Hash"](004-yaml-specification.md)).

This nested layout is **v1**. It applies to plans below api 0.8.0 and is deprecated (§3.1.5).

### 3.1 Layout v2 (api ≥ 0.8.0)

v1 spends three directories per stage, so a four-stage lineage is twelve deep. v2 spends one.

#### 3.1.1 Node directory

Each node contributes exactly one path segment. A child's segment nests under its deepest input's segment, as in v1.

```
segment = <stage> "." <module> [ "." <hash8> ] [ "-" <join> ]
```

- `<hash8>`: the parameter hash. A node without parameters has no such field (no `default` placeholder).
- `<join>`: the parent-set digest of a join (010 §5.2), or the member-set digest of a gather with more than one member. A run that prunes members (`--filter`, capability gating) therefore gets its own directory instead of overwriting the full gather.
- This parse is unambiguous because stage and module ids match `[A-Za-z_][A-Za-z0-9_]*` from api 0.8.0 (004 §3.13). `.` and `-` cannot occur inside a field.
- Readers still accept a `default` param field, so trees written before it was dropped parse.
- The name alone identifies a node directory. A module output directory named like `counts.zarr` reads as one too.

```
out/data.D1/data.raw.tsv
out/data.D1/methods.M1.a1b2c3d4/result.tsv
out/data.D1/methods.M1.a1b2c3d4/metrics.acc/score.json
out/summary.collect-1a2b3c4d/table.tsv                # global gather (§3.1.6)
out/data.D1/summary.collect-5e6f7a8b/table.tsv        # gather with group_by: data
out/data.D1/merge.J-9f8e7d6c/out.tsv                  # fan-in
```

Nothing in the result tree is hidden and nothing in it is a symlink. `parameters.json` and `performance.txt` stay in the node directory.

#### 3.1.2 Readable view: `by-params/`

`out/by-params/` mirrors the result tree, replacing each segment's `<param>` with the readable parameter name (`alpha-0.1_k-5`, the same name v1 used for its sibling links). Each directory holds relative symlinks to the real node's files and the readable directories of its children.

- `ob run` rebuilds it from the node directories on disk after Snakemake exits, including after partial, filtered and failed runs. Readable names come from each node's `parameters.json`. It is not written by rules, so it never appears in rule text.
- It is a derived view. Archives and remote storage skip it, and deleting it loses nothing.
- Readable names are not parsed. They are sanitized, and truncated with the hash appended when too long.

#### 3.1.3 What changes for readers

Any code that splits output paths into `stage/module/param` triples must dispatch on the plan's api version: `ob collect`, `ob status`, the metric collector, and storage globs.

The path predictor behind `ob status`, archive and remote storage (`construct_output_paths`) is exact for linear chains only. Joins, gathers and everything downstream of a gather are mispredicted, on v1 as on v2. Out of scope here; the fix is to read the resolved nodes' outputs instead of re-deriving paths.

#### 3.1.4 Snakefile

Only paths change. Rules no longer create readable links (`ln -sfn`), so a rule's body no longer depends on its parameter names.

#### 3.1.5 Deprecation of v1

- api < 0.8.0: v1 layout, plus a deprecation warning from `ob run`.
- api 0.10.0: the v1 writer is removed, and plans below 0.8.0 are rejected with a pointer to the migration.
- Migration means raising `api_version`. Every output path changes, so the next run recomputes everything. Relocating an existing v1 tree is out of scope.

#### 3.1.6 Gathers

A gather's directory follows from its grouping:

```
out/<S node dir>/<segment>/      # group_by: S, the gather is that node's child (010 §3.2.1)
out/<segment>/                   # global gather
out/<S node dir>/<path>/         # group_by: S, with `path`
out/<A node dir>/<path>/<T.module[.param]>/…   # group_by: [A, T, …], with `path`
out/<path>/                      # global gather, with `path`
```

`gather: {from: x, path: reports}` names the directory instead of the generated segment. `path` is a template like an output path.

- It is the node directory: `lineage.json` and `parameters.json` are written there, and stages below nest inside it.
- Plan-time errors: a directory another node already writes into, an absolute path, `.` or `..`, a first component reserved by omnibenchmark (`by-params`, dot-directories), a component that reads as a node segment.
- A custom path has no member digest. A run that prunes members (`--filter`, capabilities) overwrites it.
- With a `group_by` list ([010 §3.2.2](010-gather.md)), the gathers under one anchor node differ only in their key, so `path` is followed by one directory per listed stage below the anchor, root first, spelled like that stage's node segment (`methods.kmeans.e16c5319`). The last one is the node directory. They parse as node segments, so readers must not take them for nodes of that stage: `lineage.json` lists them under `key` (`stage`, `module`, `params`, `parameters`), and `ob collect` reads them as the gather, `by-params/` names them from the key's `parameters`.
- Name-only readers do not see a custom path at the top of `out/`: `by-params/` does not mirror it, remote storage does not track it, and `ob collect` drops nodes below it.

## 4. Runtime Manifest (`manifest.json`)

### 4.1 Purpose

`out/.metadata/manifest.json` is a JSON file written at the start of every `ob run` invocation that executes (before Snakemake starts; `--dry` writes nothing under `.metadata/`). It captures:

- A stable **run UUID** that uniquely identifies this invocation.
- Basic **host metadata** (hostname, CPU, RAM, kernel, Python version).
- The **timestamp** at which the run started.

The run UUID correlates with the OTLP `trace_id` in `telemetry.jsonl` when telemetry is enabled, so both files describe the same run.

### 4.2 Schema

```json
{
  "run_id": "550e8400-e29b-41d4-a716-446655440000",
  "ob_version": "0.4.0.post19+g4d4bdce5c.d20260219",
  "snakemake_cmd": ["snakemake", "--snakefile", "Snakefile", "--cores", "8", "--use-conda"],
  "timestamp": "2026-02-19T14:30:00.123456+00:00",
  "hostname": "compute-node-07",
  "platform": "linux",
  "os": "Linux 6.1.0-21-amd64 #1 SMP Debian 6.1.90-1 (2024-05-03)",
  "kernel": "6.1.0-21-amd64",
  "cpu_count": 32,
  "cpu_model": "Intel(R) Xeon(R) Gold 6148 CPU @ 2.40GHz",
  "memory_total_mb": 257024,
  "python_version": "3.11.8",
  "python_executable": "/home/user/.pixi/envs/default/bin/python",
  "gpu_devices": [
    {"index": 0, "name": "NVIDIA RTX 4090", "memory_total_mb": 24576}
  ]
}
```

### 4.3 Field reference

| Field | Type | Description |
|-------|------|-------------|
| `run_id` | string (UUID4, 32 hex) | Unique identifier for this invocation. Equals the OTLP `traceId` of its spans when telemetry is active (§4.4). |
| `ob_version` | string or null | `omnibenchmark` package version from `importlib.metadata`. Includes git commit and date for development installs (e.g. `0.4.0.post19+g4d4bdce5c.d20260219`). `null` if not installed as a package. |
| `snakemake_cmd` | array of string or null | Exact snakemake argv list as passed to the subprocess (e.g. `["snakemake", "--snakefile", "Snakefile", "--cores", "8"]`). Patched into the manifest by `_run_snakemake` after the command is fully assembled. |
| `timestamp` | string (ISO-8601 UTC) | Wall-clock time when the manifest was written (early in `ob run`, before Snakemake starts). |
| `hostname` | string | Hostname of the machine running `ob run`. |
| `platform` | string | Python `sys.platform` value (e.g. `"linux"`, `"darwin"`, `"win32"`). |
| `os` | string | Full OS description from `platform.uname()`: system + release + version. |
| `kernel` | string | Kernel release string (equivalent to `uname -r`). |
| `cpu_count` | integer or null | Logical CPU count visible to the process (`os.cpu_count()`). |
| `cpu_model` | string or null | CPU model name from `/proc/cpuinfo` (Linux) or `sysctl` (macOS). `null` if unavailable. |
| `memory_total_mb` | integer or null | Total physical RAM in MiB from `/proc/meminfo` (Linux) or `sysctl` (macOS). `null` if unavailable. |
| `python_version` | string | Python version string (e.g. `"3.11.8"`). |
| `python_executable` | string | Absolute path to the Python interpreter used to run `ob`. |
| `gpu_devices` | array or null | List of NVIDIA GPUs detected via `nvidia-smi`. Each entry: `{"index": int, "name": str, "memory_total_mb": int}`. `null` if `nvidia-smi` is absent, times out, or returns a non-zero exit code. |
| `benchmark` | object | `{id, version, summary_hash, api_version}` of the plan this run used (§4.6). |

### 4.4 Relationship to telemetry

`run_id` is a UUID4 written as 32 hex characters, the form of an OTLP trace id.
With `--telemetry` it is the trace's `traceId`, so every span joins its
`manifest.json` and `runs.jsonl` line by plain equality. Without telemetry it is
a fresh UUID4 in the same form.

### 4.5 Stability guarantees

- `run_id` and `timestamp` are written once per `ob run` invocation and never overwritten.
- If `ob run` is re-executed in the same output directory (e.g. to resume after a failure), a new `manifest.json` is written, replacing the previous one. The `run_id` changes for each invocation.
- The schema is additive: new fields may be added in future versions without a version bump. Readers should ignore unknown fields.

### 4.6 Run log and out-dir identity

`manifest.json` describes the latest run. An out dir is often built by several:
`--until DATA` then the rest, SLURM phases, a resume, `-m` while developing. Each
executing `ob run` appends one line to `.metadata/runs.jsonl`:

| Field | Description |
|-------|-------------|
| `run_id`, `timestamp`, `ob_version` | Read back from `manifest.json`, so the two cannot disagree. With telemetry on, `run_id` is the trace's `traceId`. |
| `benchmark` | `{id, version, summary_hash, api_version}`. `summary_hash` is `Benchmark.summary_hash()` of the full plan (004 §9), also for a filtered run. |
| `plan` | `benchmark-<hash8>.yaml`: the plan copy, written once per `summary_hash`. |
| `selection` | `null` for a full run, else one of `{"module": id}`, `{"until": stage}`, `{"filter": {"sha256", "parent"}}`. The filter blob itself is `filter-<sha8>.json`. |
| `capabilities` | `--with-capability` values, sorted. |
| `nodes`, `node_count` | `nodes-<sha8>.json`, the sorted node ids this run resolved. |
| `trace` | Where the run's telemetry went: an absolute path, `"stdout"`, or `null` without telemetry. Its spans carry `traceId == run_id`. |

Readers compare the recorded `benchmark`, never a hash recomputed from the plan
copy: a newer `ob` may hash the same YAML differently. An out dir from an `ob`
without `runs.jsonl` falls back to `.metadata/benchmark.yaml`: `id` and `version`
read as plain fields, the hash recomputed.

An out dir holds one benchmark `id` at one `version`:

- `ob run`, `--dry` included, refuses before writing anything when the plan's
  `id` or `version` differs from the last recorded run. No override: a new
  version gets a new `--out-dir`.
- With `--use-remote-storage` only the `id` is compared: the bucket keeps the
  earlier version's objects (`ob remote version create`), so a new version
  reruns into the same out dir.
- Within one version, `ob run` accepts an edited plan. Snakemake reruns the nodes
  whose params, module commit or environment changed.
- `ob validate outputs` and `ob describe status` exit 1 on another `id` or
  `version`, or when the plan's `summary_hash` differs from the last run's (the
  plan was edited and not rerun). They warn when earlier runs used other plan
  hashes, and when no full run of the current plan is recorded (partial out dir).
- Nothing recorded means nothing ran: no check.

TODO:
- Fail, not warn, on outputs orphaned by earlier plan revisions
  (`snakemake --list-untracked`) or stale under a weakened `--rerun-triggers`
  (`--list-changes params|code`).
- Coverage: the plan's full node set against the union of `nodes-*.json`, with a
  member digest per gather (a `--filter` can shrink a gather under the same path).
- The same checks in `ob archive` (refuse a partial out dir unless `--partial`)
  and `ob collect`.

## 5. Implementation

### 5.1 `write_run_manifest()` — `omnibenchmark/backend/manifest.py`

```python
write_run_manifest(output_dir: Path, run_id: Optional[str] = None) -> None
```

- Creates `<output_dir>/.metadata/` if absent.
- Collects system information using `platform`, `sys`, `os`, `/proc/cpuinfo`, `/proc/meminfo`, `sysctl`, and (optionally) `nvidia-smi`.
- Writes `manifest.json` as pretty-printed JSON (2-space indent, trailing newline).
- All system-info collection is wrapped in `try/except`; fields that cannot be read are written as `null`.

### 5.2 Call site — `omnibenchmark/cli/run.py`

`write_run_manifest` is called in `_run_benchmark()`, after `_generate_explicit_snakefile()` completes and the telemetry emitter (if any) has been initialised:

```python
run_id = telemetry_emitter.run_id if telemetry_emitter else None
write_run_manifest(output_dir=out_dir_path, run_id=run_id)
```

### 5.3 `run_id` property — `TelemetryEmitter`

```python
@property
def run_id(self) -> str:
    """Return the run UUID (same as OTLP trace_id, formatted as standard UUID string)."""
    t = self._trace_id  # 32-char hex
    return f"{t[0:8]}-{t[8:12]}-{t[12:16]}-{t[16:20]}-{t[20:32]}"
```

## 6. Limitations

### 6.1 Single-node scope

`write_run_manifest` runs on the **main executor node** — the machine where `ob run` is invoked and the Snakemake process is launched.  In a distributed execution (HPC cluster, cloud batch), Snakemake dispatches individual rules to worker nodes that may have different hardware, OS versions, or software environments.  The manifest captures none of that.

**Consequence**: the `cpu_count`, `cpu_model`, `memory_total_mb`, and `gpu_devices` fields describe the orchestrator only.  A rule that actually runs on a GPU node will not have its GPU captured; a rule dispatched to a node with fewer cores than the manifest reports is equally opaque.

**Current mitigation**: users are expected to ensure that all executor nodes belong to comparable environments (e.g. a homogeneous cluster partition).  The manifest documents the launch environment as a proxy for the execution environment.

**Superseded by design 018**: every rule now leaves a record of the host that ran it in its node directory (`.host`, pointing into `.metadata/hosts/`). The earlier sketch: each worker node could write a supplementary `worker-<hostname>.json` into `.metadata/workers/` and the main manifest could aggregate them as delta updates after the run completes.  This would require a Snakemake rule wrapper or a post-run hook — out of scope for this iteration.

### 6.2 Timestamp reflects orchestrator wall clock

`timestamp` is the wall-clock time on the orchestrator at the moment `write_run_manifest` is called (before Snakemake starts).  It does not capture:

- When individual rules started or finished (use telemetry spans for that).
- Clock skew between the orchestrator and worker nodes.

### 6.3 `snakemake_cmd` is patched in after assembly

The `snakemake_cmd` field is `null` in the initial manifest write and is patched into the file by `_run_snakemake` once the full argv list is assembled (see §5.2).  On `--dry` runs the patch never happens, so `snakemake_cmd` remains absent from the file.

## 7. Alternatives Considered

### Alternative 1: Write manifest only when telemetry is active

Keep `manifest.json` as a telemetry-only artifact.

- **Pros**: Simpler — one less always-on side effect.
- **Cons**: Loses provenance for the majority of runs (telemetry is opt-in). A run without telemetry produces no machine-readable record of when or where it ran.
- **Reason not chosen**: The manifest is lightweight and provides value independent of telemetry.

### Alternative 2: Embed host metadata in `modules.txt`

Append machine info to the existing `modules.txt` file.

- **Pros**: No new file.
- **Cons**: `modules.txt` is a human-readable text file, not machine-readable. Mixing host metadata with module provenance makes both harder to parse. The run UUID has no natural home in `modules.txt`.
- **Reason not chosen**: A dedicated JSON file is cleaner and more extensible.

### Alternative 3: Use `psutil` for hardware info

Use the `psutil` library for portable CPU/RAM collection instead of reading `/proc` and `sysctl` directly.

- **Pros**: Cross-platform, richer metrics.
- **Cons**: Adds a dependency. The current approach covers Linux and macOS (the two primary platforms) with zero new dependencies, gracefully falling back to `null` on others.
- **Reason not chosen**: Avoiding new dependencies is preferred for core functionality. Can be revisited if Windows support becomes a requirement.

## 8. References

1. [Design 004: YAML Specification](004-yaml-specification.md) — parameter hash algorithm
2. [Design 006: Telemetry](006-telemetry.md) — OTLP trace_id format and span hierarchy
3. [OpenTelemetry Trace ID spec](https://opentelemetry.io/docs/specs/otel/overview/#trace-id)
