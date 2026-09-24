## Installation

Omnibenchmark is a pip-installable python package ([PyPI](https://pypi.org/project/omnibenchmark/), [source code](https://github.com/omnibenchmark/omnibenchmark)).

### Supported platforms

The package installs on Linux, Windows and macOS. Running a benchmark needs a software backend, and support depends on the operating system.

| Strategy                | Linux | Windows       | macOS        |
|-------------------------|-------|---------------|--------------|
| Conda                   | yes   | yes           | yes          |
| EasyBuild               | yes   | partial (WSL) | no (partial) |
| Apptainer (Singularity) | yes   | no            | no           |

EasyBuild runs on Linux. On Windows it works only through WSL, and on macOS most prebuilt easyconfigs fail to resolve their dependencies because EasyBuild targets GNU/Linux, so it is limited to custom module builds (see the macOS section).

For Conda, a benchmark also needs its packages to exist for that operating system and CPU architecture in the configured conda channel. Packages built for amd64 do not run on arm64.

### Software backends

A benchmark [plan](glossary.md#plan) picks one [backend](glossary.md#software-backend) using the `software_backend` field:

- `conda`: builds environments from conda specifications.
- `apptainer`: runs Apptainer (formerly Singularity) images.
- `docker`: runs `docker://` images through Apptainer rather than a Docker daemon, so no Docker install is needed and platform support matches `apptainer`.
- `envmodules`: loads environment modules, for example EasyBuild-built ones.
- `host`: runs modules directly in the current environment. There is no isolation and no reproducibility guarantee, so it suits quick local tests and needs nothing beyond the package itself.

The table covers Conda, EasyBuild and Apptainer, the strategies that build reproducible environments. `docker` uses Apptainer, so it has the same support, and `host` runs wherever the package installs.

### Quick start using conda

```shell
# Install Miniforge and git if not already installed
# See: https://conda-forge.org/miniforge/ and https://git-scm.com/

curl -sSL https://raw.githubusercontent.com/omnibenchmark/omnibenchmark/main/omni-environment.yml -o omni-environment.yml

conda create -n omnibenchmark python=3.12 -y
conda activate omnibenchmark
conda env update -f omni-environment.yml

ob --version
```

Start a new benchmark:

```bash
ob create benchmark ~/my_benchmark
```

Create a new module:

```bash
ob create module ~/my_new_module
```


For detailed instructions, see below.

### Installation via conda

This is the **recommended** way to install Omnibenchmark because it also enables using conda-managed workflows. Similarly, we provide a conda environment YAML to help installing other dependencies, such as `lmod` or `easybuild`.

First, you need to install a Conda-based Python3 distribution. The recommended choice is [Miniforge](https://conda-forge.org/download/).

*Note: Omnibenchmark expects a `conda` command to be available in the PATH, root environment or in the same environment as omnibenchmark itself.*

First, install [miniforge](https://github.com/conda-forge/miniforge).

=== "Shell"

    ```shell
    conda --version
    ```

=== "Output"

    ```
    conda 24.9.2
    ```

Then, download the omnibenchmark environment file and install it in a new conda environment.

=== "Shell"

    ```shell
    curl -sSL https://raw.githubusercontent.com/omnibenchmark/omnibenchmark/main/omni-environment.yml -o omni-environment.yml

    conda init "$(basename "${SHELL}")"
    conda create -n omnibenchmark python=3.12 -y
    conda activate omnibenchmark
    conda env update -f omni-environment.yml
    ```

=== "Output"

    ```
    Empty environment created at prefix: /home/user/miniforge3/envs/omnibenchmark
    ...
    Successfully built omnibenchmark easybuild easybuild-easyblocks easybuild-easyconfigs easybuild-framework snakedeploy
    Installing collected packages: throttler, sortedcontainers, pytz, fastjsonschema, easybuild-framework, easybuild-easyconfigs, easybuild-easyblocks, connection_pool, async, appdirs, wrapt, urllib3, tzdata, typing-extensions, traitlets, tqdm, tabulate, spdx-license-list, smmap, six, rpds-py, reretry, PyYAML, pytrie, pyparsing, pyjwt, pygments, pycparser, pulp, psutil, propcache, pluggy, platformdirs, pillow, packaging, numpy, networkx, multidict, MarkupSafe, kiwisolver, iniconfig, immutables, idna, humanfriendly, hbreader, frozenlist, fonttools, filelock, easybuild, dpath, docutils, cycler, configargparse, click, charset_normalizer, certifi, attrs, argparse-dataclass, annotated-types, aiohappyeyeballs, yte, yarl, typing-inspection, snakemake-interface-common, smart-open, requests, referencing, rdflib, python-dateutil, pytest, pydot, pydantic-core, jupyter-core, jsonasobj2, json-flattener, jinja2, gitdb, deprecated, contourpy, conda-inject, cffi, aiosignal, snakemake-interface-storage-plugins, snakemake-interface-report-plugins, snakemake-interface-logger-plugins, snakemake-interface-executor-plugins, pytest-logging, pynacl, pydantic, pandas, matplotlib, jsonschema-specifications, GitPython, cryptography, aiohttp, prefixcommons, jsonschema, curies, pygithub, prefixmaps, nbformat, snakemake, snakedeploy, linkml-runtime, omni-schema, omnibenchmark
    ...
    Successfully installed GitPython-3.1.44 MarkupSafe-3.0.2 PyYAML-6.0.2 aiohappyeyeballs-2.6.1 aiohttp-3.12.14 aiosignal-1.4.0 annotated-types-0.7.0 appdirs-1.4.4 argparse-dataclass-2.0.0 async-0.6.2 attrs-25.3.0 certifi-2025.7.14 cffi-1.17.1 charset_normalizer-3.4.2 click-8.2.1 conda-inject-1.3.2 configargparse-1.7.1 connection_pool-0.0.3 contourpy-1.3.2 cryptography-45.0.5 curies-0.10.19 cycler-0.12.1 deprecated-1.2.18 docutils-0.21.2 dpath-2.2.0 easybuild-5.1.1 easybuild-easyblocks-5.1.1 easybuild-easyconfigs-5.1.1 easybuild-framework-5.1.1 fastjsonschema-2.21.1 filelock-3.18.0 fonttools-4.59.0 frozenlist-1.7.0 gitdb-4.0.12 hbreader-0.9.1 humanfriendly-10.0 idna-3.10 immutables-0.21 iniconfig-2.1.0 jinja2-3.1.6 json-flattener-0.1.9 jsonasobj2-1.0.4 jsonschema-4.25.0 jsonschema-specifications-2025.4.1 jupyter-core-5.8.1 kiwisolver-1.4.8 linkml-runtime-1.9.4 matplotlib-3.8.0 multidict-6.6.3 nbformat-5.10.4 networkx-3.5 numpy-1.26.4 omni-schema-0.0.6 omnibenchmark-0.8.3 packaging-25.0 pandas-2.3.1 pillow-11.3.0 platformdirs-4.3.8 pluggy-1.6.0 prefixcommons-0.1.12 prefixmaps-0.2.6 propcache-0.3.2 psutil-7.0.0 pulp-3.2.1 pycparser-2.22 pydantic-2.11.7 pydantic-core-2.33.2 pydot-4.0.1 pygithub-2.6.1 pygments-2.19.2 pyjwt-2.10.1 pynacl-1.5.0 pyparsing-3.2.3 pytest-8.4.1 pytest-logging-2015.11.4 python-dateutil-2.9.0.post0 pytrie-0.4.0 pytz-2025.2 rdflib-7.1.4 referencing-0.36.2 requests-2.32.4 reretry-0.11.8 rpds-py-0.26.0 six-1.17.0 smart-open-7.3.0.post1 smmap-5.0.2 snakedeploy-0.11.0 snakemake-9.8.1 snakemake-interface-common-1.20.2 snakemake-interface-executor-plugins-9.3.8 snakemake-interface-logger-plugins-1.2.3 snakemake-interface-report-plugins-1.1.1 snakemake-interface-storage-plugins-4.2.1 sortedcontainers-2.4.0 spdx-license-list-3.27.0 tabulate-0.9.0 throttler-1.2.2 tqdm-4.67.1 traitlets-5.14.3 typing-extensions-4.14.1 typing-inspection-0.4.1 tzdata-2025.2 urllib3-2.5.0 wrapt-1.17.2 yarl-1.20.1 yte-1.9.0
    ```

Check Omnibenchmark has successfully installed.

=== "Shell"

    ```shell
    ob --version
    ```

=== "Output"

    ```
    OmniBenchmark CLI, version 0.8.3
    ```

### Installation via pip

Omnibenchmark requires `python==3.12`. You might want to configure a [virtual env](https://docs.python.org/3/library/venv.html#module-venv).

You can install omnibenchmark as a python package with `pip`.

=== "Shell"

    ```shell
    pip install omnibenchmark==0.8.3
    ```

### Installation from source

If you want to become a contributor, then you need to install omnibenchmark from source. For more details check out [CONTRIBUTING.md](https://github.com/omnibenchmark/omnibenchmark/blob/main/CONTRIBUTING.md).

## Install Additional Dependencies

The `apptainer` and `envmodules` backends need extra system packages. `conda` and `host` do not.

### Installation on Linux

Package names and commands depend on your distribution. On HPC clusters these are often already installed; check with `apptainer --version` and `module --version` first.

#### 1. Install Apptainer

Follow the [Apptainer installation guide](https://apptainer.org/docs/admin/main/installation.html). Apptainer ships prebuilt deb and rpm packages.

#### 2. Install the system dependencies

- `debootstrap`: builds Debian-based Apptainer containers. Needed even on non-Debian distributions.
- `fakeroot`: lets a non-root user act as root inside a container build. After installing it, run [`apptainer config fakeroot`](https://docs.sylabs.io/guides/3.5/admin-guide/user_namespace.html#config-fakeroot).
- Lua, Tcl (with development headers) and `wget`: needed by EasyBuild and Lmod.
- OpenMPI: only if you build MPI software.

Install these with your package manager, such as `apt`, `dnf`, `pacman` or `zypper`. You need root to do so, so ask an administrator if you cannot.

Example for Debian and Ubuntu:

```shell
sudo apt install lua5.2 liblua5.2-dev lua-filesystem lua-posix tcl tcl-dev wget debootstrap software-properties-common
sudo add-apt-repository -y ppa:apptainer/ppa
sudo apt update
sudo apt install openmpi-bin libopenmpi-dev apptainer
```

Check everything works with:

=== "Shell"

    ```shell
    conda --version
    apptainer --version
    eb --version
    module --version
    ```

=== "Output"


    ```
    conda 24.9.2
    apptainer version 3.11.4
    This is EasyBuild 5.1.1 (framework: 5.1.1, easyblocks: 5.1.1)

    Modules based on Lua: Version 8.7.53 2024-10-12 19:57 -05:00
        by Robert McLay mclay@tacc.utexas.edu

    ```


### Installation on Mac

On macOS, `conda` is the main backend, and on Apple Silicon (arm64) it only runs packages built for that architecture. EasyBuild also runs on macOS, but because it targets GNU/Linux most prebuilt easyconfigs fail to resolve their dependencies. It stays useful for developing or testing easyconfigs and for automating module creation for your own software.

#### 1. Install required prerequisites

=== "Shell"

    ```shell
    brew upgrade
    brew install coreutils
    brew install gcc
    brew install lmod
    if [ -f /usr/local/opt/lmod/init/profile ]; then
        source /usr/local/opt/lmod/init/profile
    fi
    if [ -f /opt/homebrew/opt/lmod/init/profile ]; then
        source /opt/homebrew/opt/lmod/init/profile
    fi

    brew install wget
    brew reinstall cmake
    ```

Check everything works with:

=== "Shell"

    ```shell
    conda --version
    eb --version
    module --version
    ```

=== "Output"

    ```
    conda 24.9.2
    This is EasyBuild 5.1.1 (framework: 5.1.1, easyblocks: 5.1.1)

    Modules based on Lua: Version 8.7.53 2024-10-12 19:57 -05:00
        by Robert McLay mclay@tacc.utexas.edu

    ```

When installing software manually with `eb`, pass `--modules-tool=Lmod` if it does not detect Lmod automatically:

```shell
eb --modules-tool=Lmod <path-to-easyconfig>
```

#### 2. Persist Lmod setup

To ensure `lmod` is available in every terminal session, add the following to your shell profile:

- For `bash`, edit `~/.bash_profile` or `~/.bashrc`
- For `zsh` (default on modern macOS), edit `~/.zprofile` or `~/.zshrc`

```bash
# Intel-based Macs
if [ -f /usr/local/opt/lmod/init/profile ]; then
    source /usr/local/opt/lmod/init/profile
fi

# Apple Silicon Macs
if [ -f /opt/homebrew/opt/lmod/init/profile ]; then
    source /opt/homebrew/opt/lmod/init/profile
fi
```

## Create a new benchmark

Create a benchmark scaffold with all necessary files:

```bash
ob create benchmark ~/my_benchmark
```

This creates a benchmark directory with:
- `benchmark.yaml` - main configuration file
- `CITATION.cff` - citation metadata
- `envs/` - software environment definitions
- `.git/` - initialized git repository

## Check a plan from an editor or CI

`ob validate plan` prints a readable report by default. Two other formats
suit tools:

```bash
ob validate plan benchmark.yaml --format gcc    # file:line:col: severity: message
ob validate plan benchmark.yaml --format json   # findings with ranges and codes
```

Each finding is one line in `gcc` format, which most editors read without
a plugin: VS Code problem matchers, Vim's `errorformat`, Sublime's
`file_regex`, Emacs `compilation-mode`. Findings with no known location point
at `1:1`. The exit code is 1 when there is an error; warnings alone exit 0,
or 1 with `--strict`.

The `json` output is `{"version": 1, "diagnostics": [...]}`. Each diagnostic
has `severity`, `code`, `message`, `path` (the YAML path, e.g.
`stages[1].modules[0].software_environment`), `file`, `range` (1-based
`line`, `column`, `end_line`, `end_column`, end exclusive, or `null`) and
`suggestion`, the closest valid id when one is close, and `fix`, the edit that
applies it: `{"range": ..., "text": ...}`, or `null`. The fix range covers the
id or key alone, without quotes. `code` names the kind
of finding, e.g. `unknown-input`, `unknown-environment`, `unknown-stage`,
`missing-field`, `requires-api-version`, `yaml-syntax`;
`ob validate plan --help` lists them all. A value of the wrong type is
`invalid-type`; a value that breaks a rule with no code of its own is
`invalid-value`. The [JSON schema of the plan](editor-support.md)
reports `yaml-syntax`, `missing-field`, `invalid-type` and `unknown-key` too,
so an editor that uses both can pass these to `--ignore`.

One run reports every rule the plan breaks. Rules that relate fields, such as
an input naming an output, are checked once each field has a valid type.

Keys that no field reads, such as `inptus:`, are `unknown-key` errors; see
[Unknown keys and your own keys](#unknown-keys-and-your-own-keys).

An editor can check an unsaved buffer by piping it in:

```bash
ob validate plan --format json --stdin-filename path/to/benchmark.yaml < buffer
```

Diagnostics then name that path, and environment files and validator scripts
resolve against its directory. The file itself need not exist.

`--ignore` drops findings by code and `--select` keeps only the given codes.
Both take comma-separated codes or repeat:

```bash
# Check the plan before its environment files and validator scripts exist
ob validate plan benchmark.yaml --ignore missing-file
# Fail on warnings, except deprecations
ob validate plan benchmark.yaml --strict --ignore deprecated
# Only unknown keys (a misspelled required key is a missing-field)
ob validate plan benchmark.yaml --select unknown-key
```

## Complete and check a plan as you type

`ob schema` prints a JSON schema of the plan. An editor with YAML support
reads it to complete keys and values, show field descriptions and mark
mistakes while you type. See [Editor support](editor-support.md).

## Unknown keys and your own keys

A key that no field of the plan reads is an unknown key. `ob validate plan`
reports it as an `unknown-key` error, with the closest field as a suggestion,
and exits 1:

```
plan.yaml:31:5: error: Unknown key 'inptus' (perhaps you meant 'inputs'?); it is ignored.
```

`ob run` warns and ignores the key, then runs the plan. A typo still changes
what runs: with `inptus:`, the stage runs with no inputs.

```
WARN: line 31: Unknown key 'inptus' (perhaps you meant 'inputs'?); it is ignored.
```

A misspelled required field, such as `idd:`, is reported once, as part of its
`missing-field` error. Unknown keys are reported even when the plan fails to
load.

These are never unknown keys:

- keys that start with `x-`, at any level: they are yours, for notes or to
  hold YAML anchors;
- parameter keys, which are passed to the module as they are;
- the ids under `software_environments:` when it is written as a mapping;
- YAML merge keys (`<<:`).

An `x-` key can hold what several modules share:

```yaml
x-repo: &repo
  url: https://github.com/omnibenchmark/clustering_example_method.git
  commit: 1a2b3c4

stages:
  - id: methods
    modules:
      - id: kmeans
        software_environment: python
        repository: *repo
        x-note: k chosen by hand, see issue 12
```

## Set the default author for new benchmarks and modules

`ob create benchmark` and `ob create module` prefill the author name and email
from git's `user.name` and `user.email` (repository config first, then global).
To use a different identity for omnibenchmark, set it with `ob config`:

```bash
ob config user.name "Ada Lovelace"
ob config user.email ada@example.org
ob config user.name        # print the current value
ob config --list           # print all settings
ob config --unset user.email  # fall back to git again
```

These are stored under `[user]` in the [configuration file](config.md) and take
precedence over git. `--author-name` / `--author-email` override both; with `--non-interactive` they are
optional, and if no identity is found the template placeholders are used.

## Create a new module

Before writing one, check [obcommons](glossary.md#obcommons), the registry of
existing modules.

Create a standalone module:

```bash
ob create module ~/my_module
```

### Create a module for a specific stage

Generate a module template with pre-configured inputs for a benchmark stage using `--for-stage`:

```bash
ob create module ~/my_method \
  --benchmark ~/my_benchmark/benchmark.yaml \
  --for-stage methods
```

This generates:
- `omnibenchmark.yaml` - module configuration
- Entrypoint script with CLI parsing for stage-specific inputs
- `CITATION.cff` - citation metadata

The `--for-stage` option automatically:
- Reads input/output requirements from the specified stage
- Generates CLI argument parsing code
- Creates appropriate file I/O boilerplate
- **Generates a YAML snippet** to add to your benchmark (when the benchmark is a local file)

#### YAML snippet generation

When you create a module with `--benchmark` pointing to a **local YAML file** (not a URL), a ready-to-use YAML snippet is generated:

```bash
ob create module ./modules/my_clustering \
  --benchmark ./benchmark.yaml \
  --for-stage methods \
  --name "My Clustering Method" \
  --author-name "Your Name" \
  --author-email "you@example.com" \
  --non-interactive
```

This displays a snippet like:

```
======================================================================
Add this module to your benchmark YAML:
======================================================================
File: ./benchmark.yaml
Stage: methods

Add the following under the 'modules:' section of the 'methods' stage:

  - id: my-clustering-module
    name: My Clustering Module
    software_environment: python_env
    repository:
      url: ./modules/my_clustering
      commit: ""
======================================================================
```

**Smart field selection:**
- The `id` and `name` fields are read from the values you entered in the copier wizard (extracted from the created `CITATION.cff`)
- The `software_environment` field is intelligently selected:
- If all existing modules in the stage use the same environment, that's used
- If the stage is empty, the first available environment is used
- If multiple environments are in use, you'll be prompted to choose (or warned in non-interactive mode)

**Next steps:**
1. Copy the snippet and add it to your `benchmark.yaml`
2. Implement your module logic
3. Commit your module code to git
4. Update the `commit` field with the actual commit hash

**Note:** Snippet generation only works for local benchmark files. If `--benchmark` is a URL, the module is created without a snippet.

Example for a methods stage with inputs from data stage:

```bash
# Creates a module that expects data.counts and data.meta as inputs
ob create module ~/clustering_method \
  --benchmark ~/clustering/benchmark.yaml \
  --for-stage methods
```

## Add parameters to a benchmark YAML

Module `P1` is parametrized and will run twice, once with `--a 0 --b 0.1` and once with `--a 1 --b 0.1`.
Each list entry is one parameter set; each key becomes a `--key value` flag.


```yaml
[snip]
stages:
    [snip]
  - id: process
    modules:
      - id: P1
        software_environment: "R"
        parameters:
          - a: 0
            b: 0.1
          - a: 1
            b: 0.1
        repository:
          url: https://github.com/omnibenchmark-example/process.git
          commit: 2c89ec7
[snip]

```

A list value is expanded: `- e: [1, 2]` is two parameter sets, `--e 1` and
`--e 2`, and several lists in one entry give every combination. The older
`- values: ["-a 0", "-b 0.1"]` form is deprecated.

### Number a parameter with a range

From api 0.9.0, a parameter value can hold a bash-style range. It expands
to a list, so each value runs as its own node:

```yaml
        parameters:
          - sample: ["ctrl", "s{08..10}"]   # ctrl, s08, s09, s10
            lane: "L{1..2}"                 # L1, L2
```

This module runs 8 times, once per `sample` × `lane` combination.

- Quote the value. Unquoted, `lane: {1..2}` is a YAML mapping, not a range.
- Bounds are inclusive. As in bash, a leading zero on either bound pads every
  value to the wider bound: `{08..10}` is `08, 09, 10`, `{1..010}` is
  `001` to `010`.
- A descending range (`{3..1}`) is an error.
- Only non-negative integers form a range. `{a..c}`, `{1..9..2}` and `{-1..1}`
  are passed literally.
- Ranges are not expanded in the deprecated `values:` form, nor below api 0.9.0.
- A value that expands to more than 1000 entries gives a warning.

## Exclude certain module-module chains

Module `M1` won't use inputs from module `D2`. (To rule out a kind of data
instead of naming modules, see
[Run a module only on matching data](#run-a-module-only-on-matching-data).)

```yaml
[snip]
stages:
  - id: methods
    modules:
      - id: M1
        software_environment: "python"
        exclude:
          - D2
        repository:
          url: https://github.com/omnibenchmark-example/method.git
          commit: 1004cdd
   [snip]
```

Semantics worth knowing:

- **Matched by module id.** Each entry is a *module id*. Anything else (a stage
  id, or a typo) simply never matches — it is silently ignored, not an error.
- **Transitive.** The two modules do not need to be in adjacent stages. Any
  execution path that contains *both* modules is pruned, however many stages
  separate them.
- **Symmetric.** Declaring `M1: exclude [D2]` is exactly equivalent to declaring
  `D2: exclude [M1]` — both prune the same paths. Put it wherever it reads most
  naturally.
- **OR over the list.** `exclude: [D2, D3]` means "not with D2, *and* not with
  D3" as two independent rules: a path is pruned if it contains M1 together with
  D2 **or** with D3. There is no "exclude only when both are present" (AND) form.

## Run a module only on matching data

`exclude` names the modules a module must not be combined with. When the rule
is about a *kind* of data rather than specific modules ("only on small
datasets", "only on simulated data"), label the data and let modules ask for
a label value. Needs api 0.7.0 or later.

```yaml
stages:
  - id: data
    provides: [size]              # this stage labels its results with `size`
    modules:
      - id: D1
        provides: {size: small}   # the value for results of D1
        ...
      - id: D2
        provides: {size: large}
        ...

  - id: methods
    modules:
      - id: M1
        requires: {size: small}   # runs only below D1
        ...
      - id: M2                    # no `requires`: runs on every dataset
        ...
```

- **`provides` on a stage** lists the labels its nodes carry. Each module
  gives its value with its own `provides`; without one, the value is the
  module id.
- **Labels travel down the lineage.** A metric two stages below `D1` still
  sees `size: small`, so `requires` works at any depth.
- **`requires` on a module** keeps only the lineages where every label it
  names has exactly that value (string equality).
- **A value nobody provides prunes the module everywhere**, without an error.
  `ob run --dry` reports what was dropped: `Pruned 2 combination(s): 2 by
  requires, 0 by exclude.`
- A label cannot be named `name`, `dataset` or like a stage id.

`requires` is about the data. To restrict a module by the machine instead
(GPU, memory), use `requires_capabilities`, below. A module can use both.

## Compare the variants of a stage with a gather

A plain [gather](tutorial.md#gather-results) merges everything below its
`group_by` stage. To merge one stage in the middle and keep the ones below it,
give `group_by` a list. Needs api 0.9.0.

Take a benchmark that runs every method on the data as it is and on a denoised
copy, and asks how much denoising changes each method's clusters:

```
data.D1
├─ prep.as_is ─── methods ├─ kmeans k=2   → clusters
│                         ├─ kmeans k=3   → clusters
│                         └─ leiden       → clusters
└─ prep.denoise ─ methods ├─ kmeans k=2   → clusters
                          ├─ kmeans k=3   → clusters
                          └─ leiden       → clusters
```

(and the same under `data.D2`). The comparison needs the two `kmeans k=2`
results of `D1` side by side, then the two `kmeans k=3`, and so on:

```yaml
  - id: prep
    inputs: [counts]
    modules:
      - id: as_is
        ...
      - id: denoise
        ...
    outputs:
      - {id: prepped, path: prepped.tsv}

  - id: methods
    inputs: [prepped]
    modules:
      - id: kmeans
        parameters: [{k: [2, 3]}]
        ...
      - id: leiden
        ...
    outputs:
      - {id: clusters, path: clusters.tsv}

  - id: compare
    gather:
      from: clusters
      group_by: [data, methods]   # one job per dataset node × method + parameters
    modules:
      - id: ari
        ...
    outputs:
      - {id: agreement, path: agreement.tsv}
```

`prep` is not listed, so it merges: each `compare` job gets one `as_is` and one
`denoise` result. Six jobs, three per dataset:

```
out/data.D1/compare.ari-d49e66f8/agreement.tsv    # kmeans k=2
out/data.D1/compare.ari-152141fd/agreement.tsv    # kmeans k=3
out/data.D1/compare.ari-2ea18a8e/agreement.tsv    # leiden
out/data.D2/...
```

The hash names the set of results each job collected. To name the jobs by
what they compare instead, give the gather a `path`. Below it, each listed
stage other than the shallowest adds one directory, named like that stage's
own result directories:

```yaml
    gather:
      from: clusters
      group_by: [data, methods]
      path: compare
```

```
out/data.D1/compare/methods.kmeans.e16c5319/agreement.tsv    # k=2
out/data.D1/compare/methods.kmeans.da27e988/agreement.tsv    # k=3
out/data.D1/compare/methods.leiden/agreement.tsv
```

`out/by-params/` shows them as `compare/methods.kmeans.k-2/` and so on. As
with any `path`, there is no hash: a run that collects fewer results, for
example with `--filter`, overwrites the directory.

### What a list groups by

Think of the collected results as a table, one row per result and one column
per stage:

| result | data | prep | methods |
|---|---|---|---|
| 1 | D1 | as_is | kmeans k=2 |
| 2 | D1 | denoise | kmeans k=2 |
| 3 | D1 | as_is | kmeans k=3 |
| … | | | |

- **The shallowest stage in the list is the group's node.** Here it is `data`:
  results under different `data` nodes never share a job. Everything above
  that stage is kept too, since a node fixes its whole ancestry.
- **The other stages split the group by module and parameters.** `methods`
  puts `kmeans k=2` and `kmeans k=3` in separate jobs.
- **Stages below the shallowest one and not listed merge.** Here only `prep`.
- **The order of the list does not matter.** Every other stage must lie below
  the shallowest one: `group_by: [prep, other]` with `other` on a separate
  branch is rejected.

Other `group_by` values on the same plan:

| `group_by` | one job per | members per job |
|---|---|---|
| `data` | dataset | 6 |
| `prep` | dataset × prep | 3 |
| `methods` | dataset × prep × method + parameters | 1 |
| `[data, methods]` | dataset × method + parameters | 2 (`as_is`, `denoise`) |

In dplyr terms, `group_by: [data, methods]` is
`group_by(data, methods) |> nest()`, where `data` stands for its node, that is,
for every stage down to it. With pandas it is `groupby(["data", "methods"])`.

### Inside the module

The members of one job differ only at `prep`. Read which is which from each
member's `lineage` in `lineage.json`. What they share at the other listed
stages is under `key`:

```json
"key": [{"stage": "methods", "module": "kmeans", "params": "e16c5319", "parameters": {"k": 2}}]
```

```python
import json

members = json.load(open(args.from_files))["members"]
by_prep = {
    next(e["module"] for e in m["lineage"] if e["stage"] == "prep"): m["files"]["clusters"]
    for m in members
}
# {"as_is": "/abs/out/data.D1/prep.as_is/...", "denoise": "/abs/out/data.D1/prep.denoise/..."}
```

A job may have only one member, for example when `denoise` is excluded for
some method. Handle that case rather than assume both keys exist.

### Limits

- **No merging above the shallowest stage.** "One job per method, across all
  datasets" cannot be written with a list; only a gather without `group_by`
  collects across datasets.

## Filter modules by what the machine has

Some modules only work on machines with a particular resource — a GPU, lots of
memory, a licensed tool. List what a module needs with `requires_capabilities`,
then tell `ob run` what the current machine has; modules whose needs aren't met
are filtered out.

```yaml
stages:
  - id: dimred
    modules:
      - id: pca_cpu
        software_environment: "python"
        repository: { url: ..., commit: ... }
      - id: pca_gpu
        software_environment: "python"
        requires_capabilities: [gpu]   # runs only where a GPU is present
        repository: { url: ..., commit: ... }
```

```bash
ob run benchmark.yaml                       # no gpu → pca_gpu is filtered out
ob run benchmark.yaml --with-capability gpu # gpu present → pca_gpu runs too
ob run benchmark.yaml --with-capability gpu --with-capability large_mem  # repeatable
```

Semantics worth knowing:

- **About the machine, not the data.** These names describe the *host*, not the
  dataset. A module runs only if *every* name it lists was passed with
  `--with-capability`. The names are free-form — pick your own vocabulary.
- **Filtered early and for free.** A module the machine can't satisfy is dropped
  before any checkout or environment setup, its outputs are never produced, and
  the paths that depended on it fall away too. A line is logged for each one so
  you can see it happen.
- **`-m/--module` overrides this.** When you ask for one module by name in
  development mode, nothing is filtered out from under you — it runs (and fails
  plainly at run time if the machine really lacks the resource).

## Stop a run partway through the benchmark

`--until` runs a benchmark up to one stage and no further — useful to check that
preprocessing looks right before paying for the methods, or to materialize
intermediate outputs other people can consume.

```bash
ob run benchmark benchmark.yaml --until preprocessing
```

Semantics worth knowing:

- **Ancestors follow automatically.** Everything the named stage transitively
  depends on is kept; everything downstream or unrelated is pruned. This uses
  the input/output topology, not the order stages happen to appear in the YAML,
  so an upstream stage declared *after* the named one is still kept.
- **Gathers that reach past the cut are skipped.** A gather stage with nothing
  left to collect is dropped with a warning rather than failing (as
  is, below api 0.8.0, a metric collector).
- **Not combinable with `-m/--module`**, which already truncates the DAG its own
  way; passing both is an error.

## Run a saved slice of a benchmark

`--filter` runs only the stages, modules and parameter combinations you pick.
Picks are a YAML file you [write by hand](#write-a-filter-by-hand), or a short
text blob exported from `obeditor`, pasted inline or saved to a file.

```bash
ob run benchmark.yaml --filter picks.obfilter.yaml   # hand-written YAML
ob run benchmark.yaml --filter picks.obfilter        # a saved obeditor blob
ob run benchmark.yaml --filter H4sIAAAA...           # the same blob, pasted inline
```

Semantics worth knowing:

- **Stages left out are pruned.** A stage missing from the picks is dropped
  entirely, along with the paths that ran through it. Within a picked stage you
  can keep every module or name them one by one, and keep every parameter
  combination, the first one, or a chosen few.
- **Picks that no longer resolve stop the run.** If the benchmark has changed
  since the picks were made and something they name no longer exists, the run stops and
  lists what went missing. Fix or re-export the picks, or pass `--allow-drift` to run
  whatever still matches.
- **Gathers that reach into a pruned stage are skipped**, with a warning for
  each. A gather that keeps some of the nodes it collects runs on those, and
  writes to a directory of its own (the suffix after `-` names that set), so the
  full result is not overwritten.
- **Combines with `--until`**, which cuts the benchmark short first; the picks
  then apply to what is left. Not combinable with `-m/--module`, which selects
  modules its own way; passing both is an error.
- **Overrides `--with-capability`.** Picks are an explicit choice, so a picked
  module runs whether or not the machine advertises what it asks for.

### Write a filter by hand

A filter file maps stage ids to module ids, or to `'*'` for every module in the
stage, and each module to the parameter combinations to keep. JSON works too.

```yaml
# picks.obfilter.yaml
picks:
  data: {'*': all}             # every dataset
  preprocessing: {'*': all}
  methods: {M1: all}           # M1 only; M2 is pruned
```

```bash
ob run benchmark.yaml --filter picks.obfilter.yaml --dry
```

| Spec | Keeps |
|------|-------|
| `all` | every parameter combination |
| `first` | the first combination only |
| `[dc8f7f3b, ...]` | the combinations with these short hashes, as in the output directory names (`methods.M2.9da5174a`) |

`'*'` needs quotes in YAML and cannot be mixed with explicit module ids in the
same stage. `tests/e2e/test_10_obfilter.py` runs this file against
`tests/e2e/configs/09_transitive_exclude.yaml` (data → preprocessing → methods).

An `obeditor` blob is this same mapping, gzipped and base64-encoded, plus
`parent: {sha256: ...}`, the `Benchmark.summary_hash()` of the benchmark the
picks were made against. Removing a stage, module or parameter combination that
a filter names fails the run whether or not the filter has `parent`; `parent`
only lets the run log that the benchmark changed. To pack or inspect a blob, use
`pack_blob(picks, parent)` and `unpack_blob(text)` from `omnibenchmark.filter`.

For the full picks schema, see the docstring of
[`omnibenchmark/filter.py`](https://github.com/omnibenchmark/omnibenchmark/blob/main/omnibenchmark/filter.py).
`--filter` is one of four ways to run less than the whole benchmark:

| To | Use |
|---|---|
| run a hand-picked set of stages, modules and parameters | `--filter` (this section) |
| stop after a stage | [`--until`](#stop-a-run-partway-through-the-benchmark) |
| skip modules this machine cannot run | [`--with-capability`](#filter-modules-by-what-the-machine-has) |
| keep a module off some data, for every run | [`requires`](#run-a-module-only-on-matching-data) or [`exclude`](#exclude-certain-module-module-chains) in the plan |

The first three are choices made on the command line for one run; the last is
part of the benchmark itself. The
[design document on filtering](https://github.com/omnibenchmark/omnibenchmark/blob/main/docs/design/008-filtering.md)
explains how they combine.

## Run modules in a container

With `software_backend: apptainer`, each software environment names a
container image and its modules run inside it. Apptainer is the only thing
you need installed; it also runs Docker images, without a Docker daemon.

We recommend pointing at a **Docker image in a registry** with `docker://`:

```yaml
software_backend: apptainer

software_environments:
  python:
    description: "Python 3.12"
    apptainer: docker://python:3.12-slim
  r:
    description: "R 4.4 with tidyverse"
    apptainer: docker://rocker/tidyverse:4.4.1
```

Docker images are what most tools already publish, registries keep them
available, and anyone can run the benchmark without building anything.
Apptainer pulls and converts each image on first use and caches it.

Pin the image so the benchmark keeps meaning the same thing: use a specific
tag (`python:3.12-slim`, not `python:latest`), or a digest for an exact image
(`docker://python@sha256:...`).

The `apptainer` field also accepts:

| Image | Example | Use when |
|---|---|---|
| Docker registry (recommended) | `docker://ghcr.io/org/image:1.2.0` | the image is on Docker Hub, GHCR, Quay or another Docker registry |
| ORAS registry | `oras://registry.example.org/org/image:1.2.0` | you already have an Apptainer image (SIF) pushed to a registry |
| Local SIF file | `envs/image.sif` | the image only exists as a file; the path is relative to the plan |

A local SIF file ties the benchmark to machines that have that file, so prefer
a registry for anything you share. We no longer recommend building SIF files
by hand as the way to provide environments: publish a Docker image and
reference it instead.

## Keep software environments in a separate file

From `api_version: "0.9.0"`, `software_environments` can be a path to a YAML file instead of an inline mapping. The benchmark keeps only the choice of backend:

```yaml
id: bench1
benchmarker: "Mary the Benchmarker, mary@uzh.ch"
version: "1.0"
api_version: "0.9.0"
software_backend: conda
software_environments: shared/environments.yaml

stages:
  - id: data
    modules:
      - id: D1
        repository:
          url: https://github.com/omnibenchmark-example/data.git
          commit: a21cdbd
    outputs:
      - id: data_image
        path: "{module.id}.png"
```

`shared/environments.yaml` maps each environment id to the backends it can run under, with optional descriptions beside them:

```yaml
software_environments:
  python:
    - {type: conda, uri: envs/python.yaml}          # shared/envs/python.yaml
    - {type: apptainer, uri: oras://registry.example/python.sif}
software_environments_metadata:
  python: {name: Python, description: "Python 3.12 with numpy"}
```

- The include path is relative to the benchmark YAML, and the file lies in the benchmark's directory or below it. So do the local conda files and apptainer images: a path that leaves the directory is an error.
- Local paths inside the file (conda files, apptainer images that are not URLs) are relative to the file itself, so the file and its `envs/` directory can move together.
- The file does not name another environments file.
- Each `type` (`conda`, `apptainer`, `docker`, `envmodules`) may appear once per environment, and the only keys are `type` and `uri`.
- The file holds only those two blocks. Descriptions stay in the file, beside the definitions; the benchmark YAML cannot add its own.
- The benchmark hash covers the environment ids and their uris, not the path of the file: pointing an environment at another conda file changes the hash, as it would inline. It does not cover what the conda file contains, nor the metadata.
- `ob run` keeps a copy of the benchmark YAML in the output directory, and `ob archive` stores one. Both have the environments written inline, so the copy loads without the file.
- Errors in the file are reported with its name and line, e.g. `Error in shared/environments.yaml:2`.

To see what a benchmark declares, which backends each environment has a recipe for, and which modules use it:

```
$ ob describe environments benchmark.yaml
Software backend: conda

ID      NAME    BACKENDS           USED BY  DESCRIPTION
python  Python  apptainer, conda*  D1       Python 3.12 with numpy

* active backend
```

An environment without a `*` has no recipe for the active backend.

With a single environment, as here, modules can leave out `software_environment`; it defaults to that one. With `software_backend: host` you can leave out the reference and the whole `software_environments` block, since host runs ignore environments.

### Move a benchmark to the 0.9.0 form

A benchmark at `api_version: "0.9.0"` that still writes environments the old way loads, with a deprecation warning. To move it, turn each backend field into a `{type, uri}` entry and move `name` and `description` to `software_environments_metadata`:

```yaml
# before
software_environments:
  python:
    description: "Python 3.12 with numpy"
    conda: envs/python.yaml
    envmodule: Python/3.12

# after
software_environments:
  python:
    - {type: conda, uri: envs/python.yaml}
    - {type: envmodules, uri: Python/3.12}
software_environments_metadata:
  python: {description: "Python 3.12 with numpy"}
```

The type is `envmodules`, where the old field was `envmodule`. An environment used only under `software_backend: host` is an empty list, `host: []`. There is no type for `easyconfig`: drop that field. The old form hashes `name` and `description`, and the new one does not: the hash of the benchmark changes if an environment had either, and stays the same otherwise.

## Simplify benchmark YAMLs using branch names instead of commit names

The `commit` field within a module stanza can accept branch names or git tags. Using commits or tags is recommended: a branch does not name a fixed version, so `ob run` refuses it unless you pass `--unpinned`.

```yaml
stages:
  - id: data
    modules:
      - id: D1
        name: "Dataset 1"
        software_environment: "python"
        repository:
          url: https://github.com/omnibenchmark-example/data.git
          commit: main # pointing to the latest commit in branch main
    outputs:
      - id: data.image
        path: "{module.id}.png"
```


## Collect performance metrics

Every executed node writes a Snakemake benchmark file (`performance.txt`) next to its outputs, recording wall-clock time, memory, I/O and CPU usage. These files are scattered across the output tree, one per node: under a `stage.module.param` directory on api 0.8.0, under `stage/module/.param` on older plans.

To gather them into a single table, run:

```bash
ob collect performance -o out
```

This walks the output directory, parses every `performance.txt`, and writes a combined `out/performances.tsv`. Each row carries the performance metrics plus metadata reconstructed from the output path:

- `stage`, `module`, `dataset` — where the measurement comes from
- `param_hash` — the parameter-set identifier (empty for default/unparametrized nodes)
- `params` — the parameters used, merged across the lineage (read from the `parameters.json` files along the path)
- `lineage` — the full `stage/module` chain that produced the result; a gather grouped by a list of stages shows its key, `compare/C[methods=M1.e16c5319]`
- `path` — the original performance file, relative to the output directory

Collection is a plain filesystem walk: it does not run Snakemake and can be invoked against any existing output directory, including ones produced by earlier runs. It reads both layouts and skips `out/by-params/`.

### Build a dashboard from the metrics

Once `performances.tsv` exists, you can render an interactive [bettr](https://github.com/federicomarini/bettr) dashboard:

```bash
ob dashboard benchmark.yaml -o out
```

This reads `out/performances.tsv` and writes `out/bettr_dashboard.json`. If the table is missing, run `ob collect performance` first.

## Check outputs with validators

A [validator](glossary.md#validator) is a script that checks one output file after a run: a table has
the expected columns, a matrix has no NaNs. Declare it on the stage output
(api 0.8.0); it applies to that output for every module of the stage.

```yaml
stages:
  - id: methods
    outputs:
      - id: scores
        path: "{module.id}_scores.tsv"
        validators:
          - script: validators/methods/scores/columns.py   # relative to the plan
          - script: validators/methods/scores/no_nan.R
validators:            # optional
  env: validators_env  # a software_environments id; omitted = current env
```

Keep the scripts under `validators/<stage>/<output id>/`, next to the plan:

```
benchmark.yaml
validators/
└── methods/              # stage
    └── scores/           # output id
        ├── columns.py
        └── no_nan.R
```

The nesting is a convention that makes a script's path say what it checks;
only the scripts declared in the plan are run, wherever they are.

The script gets the file path as its only argument and exits 0 to pass. `.py`
runs with `python3`, `.R` with `Rscript`, anything else with `bash`:

```python
import csv, sys
with open(sys.argv[1]) as f:
    header = next(csv.reader(f, delimiter="\t"))
sys.exit(0 if {"method", "score"} <= set(header) else 1)
```

Run the validators after the benchmark, and see the verdicts in the report:

```bash
ob run benchmark.yaml
ob validate outputs benchmark.yaml      # exit 1 if any file fails
ob describe status benchmark.yaml --html  # writes out/status_report.html
```

- `ob validate plan` reports a declared script that does not exist; `ob run`
  does not, so a missing check never blocks a run.
- Exit 126 or 127 (script or interpreter not found) is shown as `error`, not
  as a failed file.
- Editing a script, or rerunning a module, marks its verdicts `stale` until
  `ob validate outputs` runs again. Logs are under `out/.validation/`.

## Fan out over files a module discovers at run time

A stage output is normally one file per node. When the module decides how
many files it produces — one per sample it downloads, one per barcode it
splits off — declare the output with `foreach` (api 0.8.0):

```yaml
stages:
  - id: data_download
    outputs:
      - id: rawdata_h5ad
        path: "{pool_id}/raw.h5ad"
        foreach: pool_id
    modules:
      - id: d_hgmm
        ...
  - id: cell_calling
    inputs: [rawdata_h5ad]
    outputs:
      - id: called_cells_tsv
        path: "{module.id}_called_cells.tsv"
```

The path starts with `{pool_id}/`, the name the module fills in. The module
receives the pattern as given:

```
--output rawdata_h5ad=/abs/out/data_download.d_hgmm.65632719/{pool_id}/raw.h5ad
```

and writes one file per value, substituting `{pool_id}` itself (`hgmm10k_3v4/raw.h5ad`, …). Values are directory names: anything but `/`,
and not shaped like a node directory (`<stage>.…`). Zero files is allowed.

Every stage below runs once per value: `cell_calling` gets one node per
pool, and so does everything after it, with no change to those stages.
Downstream modules see an ordinary single `--rawdata_h5ad PATH`.

### Close the fan-out

To bring the per-pool files back together, give a stage `over`, naming the
captured value:

```yaml
  - id: concatenate_dataset
    inputs: [filtered_h5ad, demultiplexed_tsv]
    over: pool_id
    outputs:
      - id: dataset_h5ad
        path: "{module.id}.h5ad"
```

The module gets each input as one flag followed by every pool's path, in
sorted pool order, the same order for every input:

```
--filtered_h5ad a/x.h5ad b/x.h5ad c/x.h5ad --demultiplexed_tsv a/y.tsv b/y.tsv c/y.tsv
```

`over` collapses only the pools. Everything else in the lineage stays
separate: with three cleaning variants between `data_download` and
`concatenate_dataset`, you get three `concatenate_dataset` nodes, four pools
each. That is the difference from a `gather` with `group_by: data_download`,
which keeps the `data_download` module and merges every other axis — all
three cleaning variants of all four pools into one node.

Rules: `over` names a declared `foreach`, the stage has inputs that carry
it, and a stage uses either `over` or `gather`, not both.

### What a dry run can show

The producer is a Snakemake checkpoint: the values exist only after it has
run, so `ob run --dry` warns that `snakemake -n` cannot list the jobs below
it yet. To see the full DAG, run the producer first:

```bash
ob run benchmark.yaml --until data_download
ob run benchmark.yaml --dry
cd out && snakemake -n
```

Nodes below a `foreach` appear once in `ob describe` and the status report,
with `{pool_id}` in their paths; the per-pool instances are visible on disk.

## Use template variables in output paths

Output `path` fields in the benchmark YAML accept template variables that are resolved at runtime for each node in the execution graph. All variables use `{curly_brace}` syntax.

### Available variables

| Variable | Resolves to | Notes |
|----------|-------------|-------|
| `{dataset}` | Id of the first-stage module (e.g. `D1`) | **Deprecated**; warns on load, see below |
| `{module.id}` | Current module's own ID (e.g. `M1`) | Always the *current* module — never inherited |
| `{name}` | Current module's own ID | Alias of `{module.id}`; prefer `{module.id}`, since `{name}` reads like `{module.name}` |
| `{module.name}` | Module's human-readable `name` attribute | Falls back to the module ID if `name` is not set |
| `{module.stage}` | Current stage ID (e.g. `methods`) | |
| `{params.KEY}` | Value of parameter `KEY` for this node | Fully resolved before Snakemake sees the path; one output path per parameter combination |

### Name files after the module that wrote them

Use **`{module.id}`** so each file says which module produced it. To name a
file after a parameter value, use `{params.KEY}`.

> **Deprecated:** `{dataset}` resolves to the id of the first-stage module a
> result descends from, which couples file names in every stage to the first
> one. Loading a plan that uses it prints a warning naming the path, and it
> will be removed in a future release. Replace it with `{module.id}`. If a
> single first-stage module loads several datasets through a parameter, use
> `{params.KEY}`.

```yaml
stages:
  - id: data
    modules:
      - id: D1
        name: "Dataset 1"
        ...
    outputs:
      - id: data.counts
        path: "{module.id}.txt.gz"   # → D1.txt.gz

  - id: methods
    inputs: [data.counts]
    modules:
      - id: M1
        name: "Method 1"
        ...
      - id: M2
        name: "Method 2"
        ...
    outputs:
      - id: methods.result
        path: "{module.id}_result.txt"  # → M1_result.txt / M2_result.txt
```

The `--name` argument passed to each module is the module's own id, matching `{module.id}` (below api 0.5.0 it was the dataset id).

### Using the human-readable module name

`{module.name}` gives the `name:` field from the YAML entry rather than the `id:`. This is useful for labelling outputs with a descriptive string:

```yaml
stages:
  - id: methods
    modules:
      - id: kmeans
        name: "k-Means Clustering"
        ...
    outputs:
      - id: methods.result
        path: "{module.name}_output.txt"  # → k-Means Clustering_output.txt
```

When `name:` is omitted from the module entry, `{module.name}` falls back to the module ID.

### Encoding parameter values in output paths

`{params.KEY}` is resolved to the concrete parameter value for each node before the Snakefile is written, so Snakemake always sees fully-qualified, concrete output paths — one per parameter combination.

```yaml
stages:
  - id: data
    modules:
      - id: D1
        parameters:
          - k: "3"
          - k: "5"
    outputs:
      - id: data.result
        path: "{module.id}_k{params.k}_result.txt"
        # → D1_k3_result.txt  (k=3 node)
        # → D1_k5_result.txt  (k=5 node)
```

This is useful when a single module is run with multiple parameter sweeps and each run's output must be stored at a distinct path.

### Deriving a parameter from an upstream module

Sometimes a downstream parameter is not a free sweep but a property of the data: the number of components to keep depends on which dataset is being processed. Label the upstream stage with `provides:`, then write `{LABEL.params.KEY}` as the downstream parameter *value*. It resolves, per lineage, to the value the module that bound `LABEL` declared.

```yaml
api_version: 0.7.0

stages:
  - id: data
    provides: [source]
    modules:
      - id: D1
        parameters:
          - ideal_components: 10
      - id: D2
        parameters:
          - ideal_components: 25
    outputs:
      - id: data.raw
        path: "{name}_data.json"

  - id: pca
    modules:
      - id: PCA
        parameters:
          - k: "{source.params.ideal_components}"
    inputs:
      - data.raw
    outputs:
      - id: pca.embedding
        path: "{name}_embedding.json"
        # PCA under D1 runs `--k 10`, under D2 `--k 25`
```

`LABEL` is a lineage label, the same namespace `requires:` matches against. Labels are inherited by everything downstream, so the reference works at any depth, not just one stage down; below a fan-in join, a label from any branch resolves. The value keeps its type — `ideal_components: 10` arrives as the integer `10`, not `"10"`.

Each resolved value gets its own parameter hash, so the two PCA runs land in separate output directories, exactly as if you had written the numbers by hand.

A `gather` stage with `group_by` (`api_version` 0.8.0 or later) resolves references from its group node and that node's ancestors, not from the members it gathers. A gather without `group_by`, or any gather before 0.8.0, has no lineage to read, so a reference there is an error.

A reference that cannot be resolved — an unknown label, or an upstream module that declares no such parameter — fails at plan time with a `DAG construction failed` error naming the stage and module. The reference is not a way to make a module conditional; to skip a combination, use `requires:` or `exclude:`.

## Collect telemetry from a run

`ob run` can emit OpenTelemetry traces and events covering benchmark setup, DAG construction, and per-job execution. Pass `--telemetry` to enable OTLP/JSON Lines output:

```bash
# Emit telemetry to stdout (disables the Rich progress display)
ob run benchmark.yaml --telemetry

# Write telemetry to a file instead, keeping the progress display active
ob run benchmark.yaml --telemetry --telemetry-output run.jsonl
```

Each line is a self-contained JSON record (span or event) following the OTLP schema, suitable for ingestion by any OpenTelemetry-compatible backend.

For interactive inspection of a telemetry stream — live progress, span timelines, and run summaries — see [obmon](https://github.com/omnibenchmark/obmon), a companion TUI that consumes the JSON Lines produced by `--telemetry`.

## Use local module repositories

Local Git repositories can be referenced directly in the `url` field of benchmarking YAML manifestos, without the need to push to GitHub, GitLab, Bitbucket, or any other remote. To ensure changes are tracked, remember to stage them with `git add` and commit them with `git commit` in the local repository. It is recommended to specify full paths (beginning with `/`) to the local Git repository (i.e. `/home/user/repos/data` in the example below). `ob run` refuses local paths unless you pass `--dirty`, since they are not reproducible on another machine.



```yaml
stages:
  - id: data
    modules:
      - id: D1
        name: "Dataset 1"
        software_environment: "python"
        repository:
          url: /home/user/repos/data # full path to the local git repository
          commit: 41aaa0a            # note the commit is still needed
    outputs:
      - id: data.image
        path: "{module.id}.png"
```

## Limit how many memory-hungry jobs run at once

On a local run, `ob run` gives Snakemake a memory budget of 90% of the
machine's RAM. A stage that declares `resources.mem_mb` then only starts as
many jobs as fit the budget, whatever `--cores` allows. Stages without
`mem_mb` are not limited. To set the budget yourself:

```bash
ob run benchmark.yaml --cores 16 -- --resources mem_mb=64000
```

## Keep an output directory tied to its benchmark

`ob run` records every [run](glossary.md#run) as one line of
`out/.metadata/runs.jsonl`: a `run_id`, the benchmark's `id`, `version` and
content hash, and what was selected (`-m`, `--until`, `--filter`).

```json
{"run_id": "eda275b6436145a48f6d6435090bdad9",
 "timestamp": "2026-11-18T10:13:53+00:00",
 "benchmark": {"id": "Benchmark_005", "version": "1.0",
               "summary_hash": "e4e73c22...", "api_version": "0.8.0"},
 "selection": null, "node_count": 23, "trace": null}
```

`run_id` is 32 hex characters, new for every `ob run` that executes (not for
`--dry`). With `--telemetry` it is also the `traceId` of the run's spans, so a
trace and a line of `runs.jsonl` match by plain equality.

- `ob run` refuses an output directory recorded with another benchmark `id` or
  `version`. Use a new `--out-dir`, or bump `version` deliberately.
- `ob validate outputs` and `ob describe status` refuse a plan edited since
  the last run, and warn when the last run was partial.
- `ob describe plan benchmark.yaml [--json]` prints the identity a plan would
  be recorded with.

## Share results in S3-compatible object storage

Remote storage is optional. When enabled, omnibenchmark can store results in S3-compatible object storage, which covers Amazon S3 as well as free software servers such as RustFS. This is the only backend omnibenchmark supports natively: setting `storage.api` to `S3` in the benchmark YAML (the flat `storage_api: S3` key still works but is deprecated) makes `ob run` inject the right Snakemake storage flags for you, and the `ob remote` subcommands (bucket creation, versioning, policy) also assume S3.

Other backends from the [Snakemake plugin catalog](https://snakemake.github.io/snakemake-plugin-catalog/), such as fs, http, or azure, are not wired into omnibenchmark, but you can still use them indirectly. Because `ob run` forwards anything after `--` straight to Snakemake, you can install the relevant Snakemake storage plugin and pass its flags yourself. Snakemake then handles the transfers during the run. For example, to route storage through an alternative provider:

```
ob run benchmark.yaml -- \
    --default-storage-provider <provider> \
    --default-storage-prefix <prefix> \
    --storage-<provider>-<option> <value>
```

Omit all storage configuration from the YAML in this case: the nested `storage:` block, the legacy flat keys (`storage_api`, `storage_bucket_name`), and any top-level `storage:` endpoint string. Otherwise omnibenchmark injects its own S3 flags (`--default-storage-provider s3` and `--default-storage-prefix s3://<bucket>`, plus the S3 endpoint and key flags), which would clash with the provider you set by hand. The bundled `tests/data/Benchmark_003.yaml` sets `storage.api: S3`, so it is not a suitable starting point for a non-S3 backend.

To restrict access to a bucket, generate an access key with a specific policy.

### Create an access policy

Create an access policy restricted to the benchmark's bucket using your storage provider's IAM tooling (for example the AWS console or CLI). Omnibenchmark ships a helper that prints a matching policy JSON:
```
ob remote policy create --benchmark tests/data/Benchmark_001.yaml
```
This command is deprecated, so prefer the provider's IAM tooling. Add the resulting policy to your storage provider as described below.

### Create new access key

The steps depend on the provider. For Amazon S3, create a user, create a policy from the output above, attach the policy to the user, and create an access key for the user. For a self-hosted S3-compatible server, use its console or client to create an access key restricted to the same policy, then copy the access key and secret key.

### Save access key information locally (Optional)

Save the access key and secret key in a `<CONFIG>.json` file somewhere with the following format:

```
{"access_key": "<ACCESS_KEY>", "secret_key": "<SECRET_KEY>"}
```

### Usage

To use the credentials to write to the remote storage the access key and secret key are passed to omnibenchmark with environment variables. If the credentials have been stored as described above the environment variable `OB_STORAGE_S3_CONFIG` can be set which is the name of the config file. For example:

```
OB_STORAGE_S3_CONFIG=<CONFIG>.json ob run tests/data/Benchmark_003.yaml
```

alternatively `OB_STORAGE_S3_ACCESS_KEY` and `OB_STORAGE_S3_SECRET_KEY` can be set. For example:

```
OB_STORAGE_S3_ACCESS_KEY=<ACCESS_KEY> OB_STORAGE_S3_SECRET_KEY=<SECRET_KEY> ob run tests/data/Benchmark_003.yaml
```

### Versioning

To version currently stored data in the remote (i.e. make it read-only) run the following:
```
ob remote version create tests/data/Benchmark_003.yaml
```

A second execution will result in an error since this version now already exists. To create a new version, first update the version in the Benchmark.yaml file and then rerun the above command.

## Upgrade a benchmark to api 0.8.0

api 0.8.0 passes each module the exact path of every output it must write
(`--output id=PATH`), lays results out one directory per node, and replaces
metric collectors with gather stages. Upgrading is opt-in per benchmark: bump
`api_version` in the plan once its modules are ready. For a summary of every
version, see [API versions](api-versions.md).

### In the plan

- **Stage and module ids** may only contain letters, digits and underscores,
  and must not start with a digit. `M1-foo` becomes `M1_foo`. On 0.7 these
  ids already load with a deprecation warning, so `ob validate plan` lists
  what to rename.
- **Output ids** do not change. `data.raw` is still valid, so the `--data.raw`
  flags downstream modules read stay the same. Only `=` and whitespace are
  rejected.
- **Output paths**: prefer `{module.id}` to the deprecated `{dataset}`.
- **Metric collectors** are rejected. Move each one to a stage with `gather:`
  and no `group_by`, at the end of `stages:`:

    ```yaml
    # api < 0.8.0
    metric_collectors:
      - id: biometrics
        software_environment: "python"
        repository: { url: ..., commit: ... }
        inputs: [metrics.scores]
        outputs:
          - id: report_html
            path: "biometrics_report.html"

    # api 0.8.0
    stages:
      - id: report
        modules:
          - id: biometrics
            software_environment: "python"
            repository: { url: ..., commit: ... }
        gather:
          from: metrics.scores
        outputs:
          - id: report_html
            path: "biometrics_report.html"
    ```

- **`group_by: S`** on a gather now makes one job per *node* of stage `S`
  (module and parameters and everything above it), not one per module of `S`.

### Output layout

Every output path changes shape on 0.8.0: each node adds one directory
`stage.module.param` instead of three (`stage/module/.param`), so bumping
`api_version` recomputes the whole benchmark on the next run. Results under
the old layout are not reused.

```
# api 0.7.0
out/data/D1/.default/D1_data.json
out/data/D1/.default/methods/M1/.a1b2c3d4/M1.txt
out/data/D1/.default/methods/M1/k-5 -> .a1b2c3d4

# api 0.8.0
out/data.D1/D1_data.json
out/data.D1/methods.M1.a1b2c3d4/M1.txt
out/by-params/data.D1/methods.M1.k-5/M1.txt -> ../../../data.D1/methods.M1.a1b2c3d4/M1.txt
```

The readable `k-5` symlinks next to each parameter directory are gone. `ob run`
rebuilds `out/by-params/` after every run instead: the same tree with readable
parameter names, made of links into the real one. It is derived: deleting it
loses nothing, and `ob archive`, `ob collect` and remote storage skip it. Do
not read results through it in scripts; use the real paths, or the
`--output` paths a module is given.

Plans below 0.8.0 keep the nested layout and warn at `ob run`. The nested
layout is removed at api 0.10.0.

Renaming a stage or module id renames its output directory too, so those
nodes and everything downstream of them are recomputed.

### In each module

Every module receives one `--output id=PATH` flag per output its stage
declares, a single-output stage included. Paths are absolute. `--output_dir`
and `--name` are still passed, so a module that ignores `--output` keeps
working, unless it rejects unknown flags. Such a module must accept
`--output` before the benchmark moves to 0.8.

```python
parser.add_argument("--output", action="append", default=[])
args, _ = parser.parse_known_args()
outputs = dict(o.split("=", 1) for o in args.output)
# outputs == {"data.raw": "/abs/out/data.D1/D1_data.json"}
```

Write each output to `outputs[id]` instead of building the filename from
`--output_dir` and `--name`. Then the module no longer depends on the
filenames a particular benchmark chooses. `--output_dir` and `--name` are
dropped in api 0.10.

### In each gather module

A gather module, a former metric collector included, no longer receives the
files it collects as `--<id> p1 p2 …`. It receives `--from-files <lineage.json>`
and reads their paths from that file:

```python
parser.add_argument("--from-files", dest="from_files")
args, _ = parser.parse_known_args()
members = json.load(open(args.from_files))["members"]
scores = [m["files"]["metrics.scores"] for m in members]
```

Each entry of `members` also carries its `lineage` (stage, module and parameter values of
every ancestor), so the module does not need to parse paths. See
[A gather module](tutorial.md#a-gather-module) in the tutorial.
