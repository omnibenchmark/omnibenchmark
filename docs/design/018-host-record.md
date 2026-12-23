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

Each rule's shell block starts with one line that writes a **witness** to `<node dir>/.host.raw`: the output of `uname`, the first core of `/proc/cpuinfo`, the cache sizes under `/sys/devices/system/cpu/cpu0/cache`, `/etc/os-release`, `getconf GNU_LIBC_VERSION`, the NVIDIA GPU models under `/proc/driver/nvidia`, `MemTotal` from `/proc/meminfo`, the DIMM entries of the udev database and of EDAC, the CPU frequency settings, the job's cgroup memory limit, Slurm's variables, the mount table with the block devices of the host, and on macOS `sysctl`. Nothing in it needs root. It is plain shell, any of its commands may fail, and it cannot fail the rule.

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
  "freq": {"cpuinfo_max_freq": "3900000", "scaling_governor": "performance", "scaling_driver": "intel_pstate", "no_turbo": "0"},
  "info": {"stepping": "7", "microcode": "…", "…": "…"}
 },
 "memory": {"total_bytes": 67455623168, "type": "DDR4", "speed_mts": 2933,
            "source": "dmi", "confidence": "high", "why": "firmware tables, 8 DIMM(s)"},
 "gpu": []
}
```

Every field is kept as read. `cpu.info` holds the rest of the `/proc/cpuinfo` block, minus the keys that change between two reads of one core (`cpu MHz`, `bogomips`, the core and APIC ids).

Fingerprints are stored once each in `out/.metadata/hosts/<id>.json`, where the id is a hash of the struct. A hash is only ever a file name or a reference: the struct is always there to read.

The node directory keeps a small record in `.host`, next to its outputs:

```json
{"host": "a2e94ad0ea3c6f98",
 "allocation": {"memory_limit_bytes": 8589934592,
                "slurm": {"SLURM_JOB_ID": "4242", "SLURM_MEM_PER_NODE": "8192", "SLURM_CPUS_ON_NODE": "4"}}}
```

The record has a third block, `storage`, described in §3.1.2. `host` is the fingerprint's id. `allocation` is what the job was given on that host. It is kept out of the fingerprint because it belongs to the job, not the machine: two jobs on one compute node with different `--mem` ran on the same host. `memory_limit_bytes` is the smallest `memory.max` on the path from the job's cgroup to the root (cgroup v2), or `hierarchical_memory_limit` (cgroup v1); `null` when nothing limits the job, in which case `memory_total_bytes` of the host is what it had. The Slurm variables are what was asked for; the cgroup limit is what was enforced, and only where the cluster confines memory with cgroups.

#### 3.1.1 Annotations with a confidence

Some facts cannot be read directly without root and are inferred. Each such annotation carries `confidence` (`high`, `medium`, `low`, or `null` when nothing could be said) and `why`, one line naming the evidence.

**Memory type and speed** (`memory`, in the fingerprint). `dmidecode` needs root; systemd copies the same firmware tables into the udev database, which any user can read (`/run/udev/data/+dmi:id`). The type is that of the populated slots, the speed the lowest configured speed among them, in MT/s. Without that file, EDAC gives the type but no speed. In a virtual machine both describe what the hypervisor invented: `low`. Neither source present (a minimal container image that hides `/run`, macOS): all `null`.

#### 3.1.2 Storage of the out dir

`storage`, in the node's `.host`, describes what the node directory is stored on. It is per node and not in the fingerprint: the same compute node may write to a parallel filesystem in one run and to local scratch in the next.

```json
"storage": {"path": "/work/out/data.D1.94686c86", "mount": "/work", "fstype": "xfs",
            "source": "/dev/md0", "devices": ["sda", "sdb"],
            "kind": "hdd", "confidence": "medium",
            "why": "xfs on /dev/md0, disks sda sdb: rotational=1"}
```

The mount is the longest mount point of `/proc/self/mountinfo` that contains the resolved path. Then:

| Evidence | `kind` | `confidence` |
|---|---|---|
| filesystem type nfs, lustre, gpfs, beegfs, cifs, ceph, glusterfs, sshfs, 9p, … | `network` | high |
| filesystem type tmpfs or ramfs | `memory` | high |
| block device, every disk under it named `nvme*` | `nvme` | high |
| block device, every disk `rotational=0` | `ssd` | high |
| block device, every disk `rotational=1` | `hdd` | medium |
| disks of different kinds | `mixed` | medium |
| any of the three above in a virtual machine (`hypervisor` CPU flag, or `vd*`/`xvd*` disks) | as read | low |
| no block device found (zfs, overlay, an unlisted FUSE filesystem) | `unknown` | null |

"The disks under it" follows device-mapper (LVM, LUKS) and md RAID through `/sys/block/*/slaves`, and a partition to its disk. `hdd` is only `medium` because hardware RAID controllers and USB bridges report `rotational=1` for SSDs as well. Only the out dir is described: a module that works in `$TMPDIR` on other storage is not seen.

`ob host --out-dir DIR` prints the fingerprint, the class, and the allocation and storage a job writing into `DIR` would record, to check these on a given machine.

The launch host is read by running the same shell commands and the same parser. `write_run_manifest` stores its fingerprint and puts `host` (the id) and `host_cpu_class` (§3.2) in `manifest.json` and in the run's line of `runs.jsonl`. 

The host is not part of the node key. The key says what a node was computed from; `.host` says where.

### 3.2 Host CPU class

A **host CPU class** is the part of a fingerprint that is compared: `{id, fields}`, the id a hash of the fields. The field list is provisional:

- `arch`
- `x86_64_level`, the highest psABI level whose flags are all present
- `vector_flags`, the flags that select vectorized code (`sse*`, `avx*`, `fma`, `f16c`; `neon`, `asimd`, `sve*` on arm)

The GPU is recorded in the fingerprint and is not compared. A CPU-only node is not affected by the card next to it, and a login node without a GPU would otherwise never match its compute nodes. Other hardware classes (GPU, memory, storage) can be derived from the stored fingerprints later. Only NVIDIA GPUs are detected.

Also left out: hostname, kernel, CPU model (two models with the same instruction sets would never match), memory, CPU frequency and cache sizes (recorded, not yet shown to matter), the allocation and the storage, and libc and OS. Inside a container the last two describe the image, which the node key already covers through the environment.

Because fingerprints are stored whole, the class of an old run is recomputed when the list changes.

### 3.3 The gate

Before running, `ob run` compares the CPU class of the launch host with the CPU classes of the hosts that computed the nodes already in the out dir. If one differs it warns, naming the host and the fields:

```
'out' holds results computed on a host of another CPU class than this one: n01 (x86_64_level x86-64-v3 -> x86-64-v4; vector_flags +avx512f …). New results will be mixed with them.
```

The run goes on. The warning becomes a refusal, with `--allow-host-change` to override, once §6 has settled the field list.

On a cluster the gate compares the wrong machine: `ob run` is launched on a login node, and the jobs run elsewhere. A login node with other vector flags than the compute nodes warns on every increment, and compute nodes that differ among themselves are not noticed. The records are right in both cases (each job writes its own witness); only the comparison is not. §5 says how it changes.

The gate is meant for nodes whose module has `role: method` (012). `role` is not in the model yet, so every node counts as a method.

### 3.4 Implementation

`omnibenchmark/host_report.py`, stdlib only: the witness commands, `parse_witness`, `host_fingerprint`, `host_cpu_class`, `collect_witnesses`, `host_change`. The witness line is added to the scatter and gather shell blocks in `backend/snakemake.py`. A changed shell block does not re-run existing nodes: ob's rerun triggers leave out `code`.

## 4. Alternatives Considered

- **A Python probe in every rule.** Needs Python in the module's environment and costs an interpreter start per rule. An R-only or binary-only image has none.
- **Per-worker files aggregated into the manifest** (007 §6.1). Says which hosts took part in a run, not which host computed which node.
- **Storing a class hash only.** A hash cannot be re-read when the field list changes.
- **The host in the node key.** Every host would then compute its own copy of every node, and a snapshot from another host would never match.

## 5. Later

- **Env reports.** `ob run --describe-envs` runs the probe of `env_report.py` (interpreters, packages, linked libraries, BLAS) inside each environment, once per environment and host class, into `out/.metadata/envs/`. Off by default until its cost is measured.
- **Snapshots (017).** `.host` and the `hosts/` files it names are packed as run records (017 §3.9). `--use-snapshots` reports the class of each snapshot; one from another class is accepted for content, its timings marked not comparable.
- **Slurm.** Already recorded per job: the compute node's fingerprint, the cgroup memory limit that was enforced, and `SLURM_JOB_ID`, `SLURM_JOB_PARTITION`, `SLURM_MEM_PER_NODE`, `SLURM_MEM_PER_CPU`, `SLURM_CPUS_ON_NODE` (§3.1). Still to do: (1) the gate's reference becomes the CPU class of the nodes already in the out dir, pinned in `out/.metadata` by the first run, instead of the launch host; (2) after a run, ob warns about every node whose CPU class differs from the pinned one and suggests a `--constraint`; (3) when the gate refuses, the job preamble does the comparison on the compute node and exits before computing. Not verified on a cluster yet: the cgroup walk has only run on a laptop without limits, and a cluster that does not confine memory with cgroups records a `null` limit next to the Slurm variables.
- **Publishing.** `ob archive` and the remote store carry `hosts/` and `envs/`. Declared equivalences between hosts come with result comparison.

## 6. Open Questions

- **Which fields belong in the class.** To be decided from data: one plan run unchanged on several hosts, then output hashes, metric values and timings compared per node key against each fingerprint field that differs.
- **A module without a `role`**: gated as a method, or exempt?
