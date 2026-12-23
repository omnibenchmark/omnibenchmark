# 018: Host record

[![Status: Draft](https://img.shields.io/badge/Status-Draft-yellow.svg)](https://github.com/omnibenchmark/docs/design)
[![Version: 0.1](https://img.shields.io/badge/Version-0.1-blue.svg)](https://github.com/omnibenchmark/docs/design)

**Authors**: ben
**Date**: 2026-12-23
**Status**: Draft
**Version**: 0.1
**Supersedes**: 007 §6.1 (the `workers/` sketch)
**Reviewed-by**: TBD
**Related Issues**: #404, #460

## Changes

| Version | Date | Description | Author |
|---------|------|-------------|--------|
| 0.1 | 2026-12-23 | Initial draft; §3.1 to §3.4 implemented | ben |

## 1. Problem Statement

An out dir is filled over several runs: a first run, then increments after a plan edit or with a filter. Nothing records on which machine each node was computed. `manifest.json` describes the machine where `ob run` was launched, is overwritten by every run, and says nothing about the compute nodes of a cluster (007 §6.1). Results from machines with different instruction sets can end up side by side in one tree, where their timings are not comparable and their numbers may differ.

## 2. Design Goals

- Record, for every node, the host that computed it, whatever executed the rule (local, Slurm, container).
- Cost a few milliseconds per rule and need nothing in the module's environment.
- Notice when a run adds results to a tree computed on a different kind of host.
- Let the record travel with snapshots (017) and published results.

### Non-Goals

- Deciding which host differences change results. The record is what makes that measurable (§6).
- Describing the software inside an environment (packages, linked libraries). That is the env report, §5.
- Declaring two hosts equivalent. That belongs to comparing results, later.

## 3. Proposed Solution

"Environment" already names the software specification that enters a node key (017 §3.1). A **host** is the machine that ran a rule: a laptop, or one compute node.

### 3.1 Witness and fingerprint

Each rule's shell block starts with one line that writes a **witness** to `<node dir>/.host.raw`: the output of `uname`, the first core of `/proc/cpuinfo`, the cache sizes under `/sys/devices/system/cpu/cpu0/cache`, `/etc/os-release`, `getconf GNU_LIBC_VERSION`, the NVIDIA GPU models under `/proc/driver/nvidia`, and on macOS `sysctl`. It is plain shell, any of its commands may fail, and it cannot fail the rule.

After the run, and at the start of the next one for a run that was killed, ob parses each witness into a **fingerprint** and deletes it. A fingerprint is a JSON struct:

```json
{
 "schema": 1,
 "hostname": "n01", "system": "Linux", "kernel": "6.8.0-45-generic", "arch": "x86_64",
 "os": "Debian GNU/Linux 12 (bookworm)", "libc": "glibc 2.36",
 "cpu": {
  "model": "…", "x86_64_level": "x86-64-v3",
  "flags": ["abm", "avx", "avx2", "…"],
  "cache": {"L1d": "48K", "L1i": "32K", "L2": "2048K", "L3": "36608K"},
  "info": {"stepping": "7", "microcode": "…", "…": "…"}
 },
 "gpu": []
}
```

Every field is kept as read. `cpu.info` holds the rest of the `/proc/cpuinfo` block, minus the keys that change between two reads of one core (`cpu MHz`, `bogomips`, the core and APIC ids).

Fingerprints are stored once each in `out/.metadata/hosts/<id>.json`, where the id is a hash of the struct. The node directory keeps the id in `.host`, next to its outputs. A hash is only ever a file name or a reference: the struct is always there to read.

The launch host is read by running the same shell commands and the same parser. `write_run_manifest` stores its fingerprint and puts `host` (the id) and `host_class` (§3.2) in `manifest.json` and in the run's line of `runs.jsonl`. `ob host` prints it.

The host is not part of the node key. The key says what a node was computed from; `.host` says where.

### 3.2 Host class

A **host class** is the part of a fingerprint that is compared: `{id, fields}`, the id a hash of the fields. The field list is provisional:

- `arch`
- `x86_64_level`, the highest psABI level whose flags are all present
- `vector_flags`, the flags that select vectorized code (`sse*`, `avx*`, `fma`, `f16c`; `neon`, `asimd`, `sve*` on arm)
- `gpu`, the GPU models

Left out: hostname, kernel, CPU model (two models with the same instruction sets would never match), cache sizes (recorded, not yet shown to matter), and libc and OS. Inside a container the last two describe the image, which the node key already covers through the environment.

Because fingerprints are stored whole, the class of an old run is recomputed when the list changes.

### 3.3 The gate

Before running, `ob run` compares the class of the launch host with the classes of the hosts that computed the nodes already in the out dir. If one differs it warns, naming the host and the fields:

```
'out' holds results computed on a host of another class than this one: n01 (x86_64_level x86-64-v3 -> x86-64-v4; vector_flags +avx512f …). New results will be mixed with them.
```

The run goes on. The warning becomes a refusal, with `--allow-host-change` to override, once §6 has settled the field list.

The gate is meant for nodes whose module has `role: method` (012). `role` is not in the model yet, so every node counts as a method.

### 3.4 Implementation

`omnibenchmark/host_report.py`, stdlib only: the witness commands, `parse_witness`, `host_fingerprint`, `host_class`, `collect_witnesses`, `host_change`. The witness line is added to the scatter and gather shell blocks in `backend/snakemake.py`. A changed shell block does not re-run existing nodes: ob's rerun triggers leave out `code`.

## 4. Alternatives Considered

- **A Python probe in every rule.** Needs Python in the module's environment and costs an interpreter start per rule. An R-only or binary-only image has none.
- **Per-worker files aggregated into the manifest** (007 §6.1). Says which hosts took part in a run, not which host computed which node.
- **Storing a class hash only.** A hash cannot be re-read when the field list changes.
- **The host in the node key.** Every host would then compute its own copy of every node, and a snapshot from another host would never match.

## 5. Later

- **Env reports.** `ob run --describe-envs` runs the probe of `env_report.py` (interpreters, packages, linked libraries, BLAS) inside each environment, once per environment and host class, into `out/.metadata/envs/`. Off by default until its cost is measured.
- **Snapshots (017).** `.host` and the `hosts/` files it names are packed as run records (017 §3.9). `--use-snapshots` reports the class of each snapshot; one from another class is accepted for content, its timings marked not comparable.
- **Slurm.** The record is already per job. After the run, ob warns about nodes whose class differs from the first run's and suggests a `--constraint`. When the gate refuses, the job preamble compares and exits before computing.
- **Publishing.** `ob archive` and the remote store carry `hosts/` and `envs/`. Declared equivalences between hosts come with result comparison.

## 6. Open Questions

- **Which fields belong in the class.** To be decided from data: one plan run unchanged on several hosts, then output hashes, metric values and timings compared per node key against each fingerprint field that differs.
- **A module without a `role`**: gated as a method, or exempt?
