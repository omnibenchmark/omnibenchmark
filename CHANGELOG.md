# Changelog

This document records all notable changes to `omnibenchmark`.
This project adheres to [Semantic Versioning](https://semver.org/) and [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/).

## Unreleased

- fix: preserve local Apptainer container directives during parallel module resolution and report link failures (#448)

- feat: `gather: {from: x, group_by: [S, T]}` groups by the node of S and the module and parameters at T, merging the stages between them; with `path`, each job nests in a `T.module[.param]` directory (api 0.9.0, design 010 §3.2.2, 007 §3.1.6, #428)
- feat: api_version 0.9.0; `ob create benchmark` writes the latest api_version (#428)
- feat: a failed module leaves `failure.json` in its node directory; with `-k` the run continues and a gather runs on the members that succeeded; `ob run --timeout`, `--retry-failed`, and exit 4 when the run finished with failed nodes (api 0.8.0, design 014, #427)
- feat: api 0.9.0 — a software environment is a list of `{type, uri}` backends, with names and descriptions in a separate `software_environments_metadata` block keyed by environment id (not hashed); `software_environments` may be a path to a YAML file holding both blocks (resolved relative to the plan; local uris relative to that file; the hash covers ids and uris, not the file's path). The file and local uris stay within the plan's directory. The old mapping form still loads at 0.9.0, with a deprecation warning. The plan copy kept by `ob run` and the plan in `ob archive` have an included file written inline
- feat: `ob describe environments BENCHMARK` lists each software environment's name, description, available backends (active one marked) and the modules using it
- feat: `software_environment` on a module or metric collector is optional under `software_backend: host`, which also no longer needs a `software_environments` block; omitting it with more than one environment on another backend is a validation error naming the module (#127)

## [0.9.0](https://github.com/omnibenchmark/omnibenchmark/compare/v0.8.3...v0.9.0) (2026-12-18)


### Features

* api 0.9.0 structured software environments and environments file ([#398](https://github.com/omnibenchmark/omnibenchmark/issues/398)) ([ad5a1a4](https://github.com/omnibenchmark/omnibenchmark/commit/ad5a1a47e74cb9c76362b5250707d841425d17f2))


### Bug fixes

* preserve local Apptainer environments in parallel runs ([#461](https://github.com/omnibenchmark/omnibenchmark/issues/461)) ([73a48a2](https://github.com/omnibenchmark/omnibenchmark/commit/73a48a217c8b1b9828d7c4a088f90ff4ad044381))

## [0.8.3](https://github.com/omnibenchmark/omnibenchmark/compare/v0.8.2...v0.8.3) (2026-12-11)


### Features

* {a..b} ranges in parameter values  ([#400](https://github.com/omnibenchmark/omnibenchmark/issues/400)) ([3437f57](https://github.com/omnibenchmark/omnibenchmark/commit/3437f57b33cb6d60a90afb45244cfd382409d9c3))
* **gather:** group_by takes a list of stages (api 0.9.0) ([#428](https://github.com/omnibenchmark/omnibenchmark/issues/428)) ([b7a65fa](https://github.com/omnibenchmark/omnibenchmark/commit/b7a65fa95b07c54f5e21e9f161588fe9e06389cf))
* **run:** record node failures and timeouts; with -k a gather runs on the members that succeeded ([#427](https://github.com/omnibenchmark/omnibenchmark/issues/427)) ([9069b0e](https://github.com/omnibenchmark/omnibenchmark/commit/9069b0e7477e2d422708eb4f9cca11218709096b))
* **validate:** check a module's omnibenchmark.yaml with located findings ([#455](https://github.com/omnibenchmark/omnibenchmark/issues/455)) ([0264ccf](https://github.com/omnibenchmark/omnibenchmark/commit/0264ccfcdfae4a38bb9e8818dc65c837176c8f78))


### Bug fixes

* **run:** clearer error when a module's omnibenchmark.yaml has no entrypoints ([#451](https://github.com/omnibenchmark/omnibenchmark/issues/451)) ([a7e2e90](https://github.com/omnibenchmark/omnibenchmark/commit/a7e2e90358bf46cb29fc805730e884785761fc69))
* **validate:** locate list-form group_by errors ([#458](https://github.com/omnibenchmark/omnibenchmark/issues/458)) ([470b5ef](https://github.com/omnibenchmark/omnibenchmark/commit/470b5ef6d1629b6850835e2f467dcde57a97c851))

## [0.8.2](https://github.com/omnibenchmark/omnibenchmark/compare/v0.8.1...v0.8.2) (2026-12-07)


### Bug fixes

* **gather:** allow gather perf files in 0.8.0 gathers to be collected ([#429](https://github.com/omnibenchmark/omnibenchmark/issues/429)) ([7fc4587](https://github.com/omnibenchmark/omnibenchmark/commit/7fc4587c270fd732f1e49037ad9c70e631b01091))

## [0.8.1](https://github.com/omnibenchmark/omnibenchmark/compare/v0.8.0...v0.8.1) (2026-12-03)

### Features

- feat: `ob validate plan --format gcc|json` for editors and CI: every finding has a location, a code and, where one is close, a suggested fix; `--strict`, `--ignore` / `--select` by code, and `--stdin-filename` for an unsaved buffer (#439)
- feat(breaking)!: `ob validate plan` fails on keys no field reads, such as `inptus:`; keys that start with `x-` are exempt; `ob run` warns about them and still runs the plan (#439)

### Bug fixes

* **describe:** readable node labels in dot export ([ff75f44](https://github.com/omnibenchmark/omnibenchmark/commit/ff75f44533f8e2d78547c70b1f6c9f34cc4d4c22)), closes [#207](https://github.com/omnibenchmark/omnibenchmark/issues/207)
* **run:** support launcher commands in entrypoints, stop assuming python3 ([1dbdd23](https://github.com/omnibenchmark/omnibenchmark/commit/1dbdd23be9e1a312b2d6e9943745746ee99686ed))
* **status:** 'input_files_exist' check reported valid when inputs were missing ([fc354b1](https://github.com/omnibenchmark/omnibenchmark/commit/fc354b15e696f6a1ff213110963ac7d5de490a0f))
* **status:** report 'R' for repo-stale outputs and propagate cumulative invalid counts ([03a5c35](https://github.com/omnibenchmark/omnibenchmark/commit/03a5c35956a981ef7c5276a4a7136f1c380d33d1))
- fix: `ob validate plan` and `ob run` report every rule a plan breaks, each at the line that causes it; malformed values no longer end as an "Unexpected error" (#439)
- fix: the inconsistent parameter keys warning is a regular warning, and the legacy `values:` warning shows the mapping to write (#439)

## [0.8.0](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.8.0) (Nov 26th 2026)

- feat: `ob describe plan [--json]` prints a plan's identity (#414)
- feat: `ob run` records each run in `out/.metadata/runs.jsonl` and refuses an out dir of another benchmark (#407, #265)
- feat(breaking)!: flat output layout, one directory per node; readable names in `out/by-params/` (api 0.8.0, design 007, #387)
- feat(breaking)!: no `.default` in the directory or id of a node without parameters (api 0.8.0, #416)
- feat(breaking)!: named outputs, modules receive `--output id=path` per stage output (api 0.8.0, #329, #409)
- feat(breaking)!: stage and module ids are letters, digits and underscores only (api 0.8.0, #329)
- feat(breaking)!: gather modules receive `--from-files <lineage.json>` instead of `--<id> p1 p2 …` (api 0.8.0, design 010, #416)
- feat(breaking)!: `group_by: S` groups a gather by the ancestor node of S, and the gather nests under it (api 0.8.0, #416)
- feat(breaking)!: `metric_collectors` are removed; use a `gather:` stage without `group_by` (api 0.8.0, #416)
- feat: a gather with `group_by` may declare `inputs:` (api 0.8.0, #416)
- feat: `gather: {group_by: S, from: [a, b]}` names the grouping axis once; `path:` names the gather's directory (#416)
- feat: the fan-in manifest carries parameter values next to the `params` hash (api 0.8.0, #416)
- feat: `foreach` outputs, a file count decided at run time; `over:` closes the fan-out (api 0.8.0, design 013, #399)
- feat: output validators, scripts that check each produced file; `ob validate outputs` (api 0.8.0, #358)
- feat: gathers are timed; `ob collect performance` has a row for each (api 0.8.0, #429)
- feat: `ob run` passes Snakemake a default memory budget, so `resources.mem_mb` limits concurrency (#418)
- feat: `[conda]` config section for a shared env cache, channel mirror and proxy (#412)
- feat: `ob config KEY [VALUE]`; `ob create` prefills the author from git (#394)
- feat: `ob describe status --watch SECONDS` (#386)
- feat: the `ob run` setup spinner names the conda env or image being prepared (#420)
- feat: `ob create benchmark` scaffolds an api 0.8.0 plan (#329)
- feat: `{module.id}` in a string parameter value expands to the module's id, before hashing (#426)
- deprecate: `{dataset}` in output path templates; prefer `{module.id}` or `{params.KEY}` (#329)
- deprecate: plans below api 0.8.0 keep the nested layout and warn at `ob run` (#387)
- fix: `ob validate plan` rejects a `gather.from` id no stage produces, and suggests the closest output id (#432)
- fix: a gather over several ids keeps only the nodes that produce all of them (api 0.8.0, #416)
- fix: a gather's directory carries a digest of its member set (api 0.8.0, #405)
- fix: a gather whose producers were all pruned, or that the `--filter` left out, is skipped instead of failing (#416)
- fix: gathers run from the module root and write to their declared log (#416)
- fix: a join lists a partner once when it supplies several inputs (#416)
- fix: a stage resolves its inputs from their producers, not from expansion order; the DAG order is deterministic (#393)
- fix: on api 0.8.0 `ob describe status` and `ob validate outputs` find the outputs of modules without parameters (#424)
- fix: `ob describe status` reported 0% for parameterless modules and counted nodes per module, not per lineage (#386)
- fix: reject duplicate output ids within a stage (#329)
- fix: wrong predicted paths for `{name}` and `{module.*}` templates in archive, status and remote storage (#329)
- fix: an empty `modules:` or `stages:` entry raises a parse error naming the stage (#391)
- fix: reject whitespace in stage and module ids at every api version (#402)
- chore: the HTML status report defaults to `<out-dir>/status_report.html` (#358)
- chore: lock snakemake 9.27.2 (was 9.6.2); `tox` moves to its own pixi env (`pixi run -e tox test-tox`)
- docs: tutorial and how-to guides for api 0.8.0; API versions reference page; glossary (#425)

## [0.7.0](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.7.0) (Sep 30th 2026)

- feat: capability filters by --with-capability (#360)
- feat: emit threads per rule according if the module requests a number of cores
- feat: `ob run benchmark --until STAGE` truncates the DAG to that stage and its transitive ancestors (#361)
- feat: `ob run benchmark --filter FILE|BLOB` runs the stages, modules and parameter combinations picked in `obeditor`, or listed in a hand-written YAML/JSON file; the run stops if the benchmark has changed since the picks were made, unless `--allow-drift` is given (#363)
- feat: lineage gating — `provides:` labels a lineage, `requires:` runs a module only on matching lineages (api 0.7.0, #354)
- feat: reject gates that can never fire at parse time (#354)
- fix: compare `api_version` by components, not lexicographically (#354)
- fix: `ob describe status` no longer crashes with a `KeyError` on benchmarks whose DAG has more than one terminal stage (#371)
- fix(archive): skip internal state dirs (`.snakemake`, `.modules`, `.envs`, `.logs`, `.cache`) when sweeping the results dir, instead of archiving gigabytes of execution state as results (#324)
- feat: explicit `gather:` stages — fan-in by shared output id, grouped by an ancestor stage (design 010, #289)
- feat: a stage consumes an output id from every stage producing it; parallel producers of the same id are alternatives, so the consumer expands once per producer (design 010 §3.1)
- feat: fan-in nodes write a `lineage.json` sidecar naming every contributing node (design 010 §3.3)
- fix: fan-in output paths carry a digest of the parent set, so two joins sharing their deepest input no longer collide (`AmbiguousRuleException`)
- fix: `modules.txt` listed one module per repository+commit, dropping every module that shares a repo with another
- feat: a join inherits lineage labels from every branch, not only the one that named it (design 010 §5.2)
- feat: a `provides` label is owned by one stage; a second stage declaring it is a parse-time error (design 008 §3.5)

## [0.6.0](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.6.0) (Jul 21st 2026)

- feat: add opentelemetry support
- feat: output path templates now support `{name}`, `{module.name}`, `{module.stage}`, and `{params.KEY}`; `{name}` always resolves to the current module's own ID (never inherited)
- feat: `ob validate plan` rejects "diamond" input joins — a stage collecting inputs from two divergent branches (neither upstream of the other) — with an actionable error that names both branch stages, instead of surfacing only as a runtime warning (#289)
- feat: `ob validate plan` rejects modules whose `exclude` rules leave no valid upstream lineage — they would expand to zero nodes and make downstream consumers fail with `Could not resolve input` at run time; the error names the module that can never run and the input it can no longer receive (#289)
- fix: properly render edges among stages based on I/O
- fix: expand stages in topological order so a stage declared before an upstream-only producer resolves instead of failing with an opaque `Could not resolve input <id>` at run time (#289)
- fix(pkg): give all authors emails so PyPI lists them correctly instead of partitioning name-only entries into the Author field
- fix: make status --logs display logs for failed rules (#318)
- fix: replace O(2^depth) ancestor recursion in Snakefile generation

## [0.5.3](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.5.3) (Jun 15th 2026)

- fix: avoid crash on logs decode error (#351)

## [0.5.2](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.5.2) (Jun 5th 2026)

- refactor: untangle subpackage import cycles into an acyclic dependency graph (Closes #340)
- refactor(breaking)!: rename the `omnibenchmark.benchmark` subpackage to `omnibenchmark.core` (#341)
- docs: expose YAML spec reference in the public docs (#342)
- bug: prune `exclude` transitively across non-adjacent stages (previously only the immediate predecessor was checked); run-loop and path-level exclusion unified behind a shared predicate (Closes: 337)
- docs: clarify `exclude` semantics (module-id matched, transitive, symmetric, OR over list) (Closes: #337)
- feat: add `ob collect performance` to gather scattered `performance.txt` files into a combined `performances.tsv`, enriched with stage, module, parameters and lineage; restores the input expected by `ob dashboard`
- fix: prevent intermittent failures when running modules that share a local repository in parallel
- fix: correctly mark all entrypoints as executable (Closes: #346)

## [0.5.1](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.5.1) (May 8th 2026)

- fix: raise warning for disjoint keys (Closes: #313)
- fix: clearer error on missing entrypoint (Closes: #321)
- fix: truncate filename to avoid hitting filesystem limits (#334)
- chore(pkg): unpin snakemake dependency (#269)

## [0.5.0](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.5.0) (Apr 23th 2026)

- feat: add `--compact-params` and `--no-show-params` options to `ob describe topology` (#299)
- refactor: migrate S3 storage from `minio` client to `boto3`, rename `MinIOStorage` → `S3CompatibleStorage`, and introduce `StorageFactory` for backend-agnostic storage setup (#302)


- feat: explicit Snakefile generation (#201)
- cli(breaking)!: `ob run` flags overhauled for explicit-Snakefile backend
  - **Removed** (now Snakemake passthroughs via `ob run benchmark.yaml -- <snakemake-flags>`):
    - `--update` / `-u` → use `-- --forceall`
    - `--task-timeout` → use `-- --set-resources rule:runtime=N`
    - `--executor` → use `-- --executor slurm` (or other executor plugin)
    - `--keep-module-logs` / `--no-keep-module-logs` → handled natively by Snakemake
  - **Removed** (superseded by DAG-based input resolution):
    - `--input-dir` / `-i` — input paths are now derived automatically from the resolved DAG
  - **Changed semantics**:
    - `-m` / `--module` — previously ran a single module standalone; now prunes the full DAG to the sub-graph required by that module (dev/debug mode)
    - `--yes` / `-y` — deprecated and hidden; accepted for backward compatibility but has no effect
  - **Added**:
    - `--dirty` — allow local-path module references with uncommitted changes (dev only)
    - `--unpinned` — allow unresolved branch refs on remote repos (dev only)
    - `snakemake_args` — pass-through positional args to Snakemake after `--`
- bug: fix invalid rule name generation (#312)

## [0.4.0](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.4.0) (Jan 27th 2026)

- feat: add create benchmark & create module command (#171)
- feat: add ob status (#184)
- feat: give contextual information about parsing errors (#188)
- feat: parameter expansion (#191)
- feat: export performance metrics to [https://bioconductor.org/packages/release/bioc/html/bettr.html](bettr) dashboard (#230)
- feat: `ob create module` accepts `--benchmark` and `--for-stage` options 
- docs: add self-documenting spec template
- refactor: remove dependency on omni-schema and networkx
- refactor: cleanup internal module dependencies, using a central benchmark model
- refactor: use strict type checking (#70)
- refactor: rename `info` cli group to `describe`
- refactor: change suborganization of `storage` and rename into `remote files`, `remote version` and `remote policy`
- refactor: change behaviour of `--local-storage` flag and rename into `--use-remote-storage`
- refactor(cli)!: simplify and unify `ob run` command - benchmark file is now a positional argument and module functionality is integrated via optional flags (`ob run benchmark.yaml` for benchmarks, `ob run benchmark.yaml --module MODULE_ID --input-dir DIR` for modules)
- bug: do not fail if numeric values given in commit, params or version (#187)
- bug: Use -- separator for passing delimiting extra arguments passing to snakemake
- bug: do not hardcode /tmp in run_module (#173)
- bug: timeout should indicate SIGKILL to child process (Closes #222)
- bug: `ob run module` should properly activate software backends (#174)
- bug: several bugfixes related to the ability to use remote storage (s3) with snakemake
- bug: deleting intermediate results should trigger re-running of the benchmark
- cli: added `ob cite` command to extract citation metadata from CITATION.cff files in benchmark modules with support for multiple output formats (json, yaml, bibtex)
- cli: added `ob validate` command for benchmark and module validation including CITATION.cff, LICENSE, and omnibenchmark.yaml file validation, with license consistency checking
- tests: use pixi on the CI

## 0.3.2 (Nov 13th 2025)

- hotfix: do not hardcode /tmp in run_module (#173)

## 0.3.1 (Oct 27th 2025)

- hotfix: remove the need to define dummy software environments for unused backends
- hotfix: validate yaml against ambiguous output patterns

## [0.3.0](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.3.0) (Aug 15th 2025)

- feat: SLURM support (#147)
- feat(cli)!: --local argument has been renamed to --local-storage
- feat: Support passing of extra arguments from CLI -> Snakemake for run commands
- feat: add extra profiler to the snakemake execution (#151)
- fix: Restrict yaml output paths and hide implementation details (#138)
- refactor: remove the software command
- tests: disable snakemake-only tests that only exercise environemtes, under rework
- chore(pkg): use setuptools for builds instead of poetry


## [0.2.2](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.2.2) (Jul 16th 2025)

- feat(cli): re-add temporarily disabled --task-timeout (#132)
- feat(cli): added `--out-dir` to `ob run benchmark` to configure a different output directory for the workflow
- feat: add general config file (#148)
- docs: clarify documentation on install methods (#144)
- docs: add design docs template

## [0.2.1](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.2.1) (May 20th 2025)

- bugfix for `--continue-on-error` flag.

## [0.2.0](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.2.0) (May 20th 2025)
- workflow parameters: Fix parameter instability, use human-friendly symlinks to reference stable, hashed parameter folders.
- workflow: added a metric collector capability linked to new YAML specs as defined in omni-schema version `94c312957f96d218369e5e1bcf7abaf976ed0fbc`
- cli: added `-k` or `--continue-on-error` to `ob run benchmark` to keep going on (rule) error
- storage: added archival capabilities
- fix: fixed race conditions at the module repository cloning step
- refactor: rename --threads parameter to --cores
- chore: make s3 dependencies optional
- tests: refactor CLI capture and execution tests
- tests: add bundled repositories for self-contained tests

### Known Bugs

- [#126](https://github.com/omnibenchmark/omnibenchmark/issues/126) `--continue-on-error` not working as intended. Patch release will follow.
- `--task-timeout` is disabled because it had effect on Snakemake's parellelization abilities; further investigation is needed before re-enabling it.

## [0.1.0](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.1.0)
- cli: added dynamic versioning managed by poetry-dynamic-versioning , using a semvar style.
- cli: added `ob --version` which outputs the current version of the cli
- logging: added uniform logging + configuration and management across the whole codebase, no longer using click.echo, rather logger.log
- ci/cd: added a black pre-commit hook
- logging and workflow: for each rule execution, subprocess.stdout and subprocess.stderr, if not empty, are kept as logs next to the rule output(s)
- software: fixes path checks on `ob software conda prepare -b [yaml]`
- workflow: modifies rule generation to populate software (conda, envmodules, container) directives defensively to align with snakemake>8.25.2


## [0.1.0-rc.2](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.1.0-rc.2)
- example: added a realistic `tests/data/Clustering.yaml` defining a clustering benchmark
- tests: replaced `tests/data/Benchmark_001.yaml` by `tests/data/Clustering.yaml` during benchmark execution testing (e.g. envmodules)
- tests: added dummy envmodule (lua) files to `./tests/data/envs` so envmodules are not only searched at and loaded from the easybuild modulepath
- tests: fixed several aspects of envmodule validations so envmodules are tested by searching their availability and load-ability from the modulepath
- remote storage: added filtering objects by version
- workflow: updated the materialized `Snakefile` storage policy: switched to temporary file
- workflow: added benchmark layout exporting to a graph or plot via `mermaid`
- workflow: decoupled workflow rule setup software backends (e.g. adding `conda`, `envmodules` etc to rules) from execution (e.g. `--use conda` during the snmk syscall)

## [0.1.0rc.1](https://github.com/omnibenchmark/omnibenchmark/releases/tag/v0.1.0-rc.1)
- Snakemake-based workflow dynamic generation
- Snakemake execution: benchmarks or modules
- Local and remote (s3) storage handling
- Easybuild, conda, apptainer software capabilities
- click CLI
- Not back-compatible with older omnibenchmark versions
- Renku-free

## [0.0.48](https://pypi.org/project/omnibenchmark/0.0.48/)
- Renku-based omnibenchmark (last release)

## [0.0.1](https://pypi.org/project/omnibenchmark/0.0.1/)
- Renku-based omnibenchmark (first release)
