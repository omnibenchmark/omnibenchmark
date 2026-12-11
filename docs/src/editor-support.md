# Editor support

## Complete and check a plan as you type

An editor with YAML support reads a JSON schema of the plan to complete keys
and values, show the description of a field on hover, and mark a misspelled
key, a missing field or a value of the wrong type while you type.

### Start with the published schema

The reference schema is published with these docs at docs.omnibenchmark.org.
Name it in the first line of the plan; there is nothing to install or save:

```yaml
# yaml-language-server: $schema=https://docs.omnibenchmark.org/latest/schema/plan.schema.json
id: my_benchmark
```

`latest` follows the `main` branch and may know fields that your `ob` does
not. Each release has its own schema, with its tag in place of `latest`
(`.../v1.2.3/schema/plan.schema.json`), starting with the first release that
has `ob schema`.

### Work offline with a local copy

The editor fetches the published schema over the network. To work offline, or
to check against exactly the `ob` you have installed, `ob schema` writes the
same schema to a file:

```bash
ob schema -o plan.schema.json
```

Name the file in place of the URL. The path is relative to the plan:

```yaml
# yaml-language-server: $schema=plan.schema.json
id: my_benchmark
```

The file describes the plan as the installed `ob` reads it, so write it again
after an upgrade, or let a [hook](#keep-the-schema-file-up-to-date) do it.

### Editors

The `# yaml-language-server` line is read by [yaml-language-server](https://github.com/redhat-developer/yaml-language-server),
which is behind the YAML extension of VS Code and the YAML support of Neovim,
Helix, Emacs and Sublime Text. JetBrains IDEs take the file under
*Languages & Frameworks > Schemas and DTDs > JSON Schema Mappings*. In VS Code
you can also map the schema to your plans in `.vscode/settings.json`, and
leave the plans as they are:

```json
{
  "yaml.schemas": {
    "./plan.schema.json": ["benchmark*.yaml"]
  }
}
```

### What the schema checks

The schema checks the structure of the plan only. It does not know that an
input names an output of an earlier stage, or that an environment file exists:
`ob validate plan` checks those. Fields that a plan should no longer use, such
as `metric_collectors`, are marked as deprecated and left out of completion. A
deprecated value, such as `api: MINIO`, is marked too, but still offered.

The schema marks a field that the `api_version` of the plan does not have:
`gather` in a plan of 0.6.0, or `metric_collectors` in one of 0.8.0. A plan
that declares no `api_version` is read as 0.4.0. To check every plan as one
version, whatever it declares, write the schema of that version. This shows
what a plan has to change before an upgrade:

```bash
ob schema --api-version 0.8.0 -o plan-0.8.0.schema.json
```

The schema asks for quotes around `version` and `commit`. `ob` still reads a
number there, but YAML does not keep it as written: an unquoted `1.10` is the
number 1.1.

`ob` reads a plan as YAML 1.1 and yaml-language-server as YAML 1.2 by default,
so the two differ on a few unquoted values, such as `yes` (a boolean for `ob`,
a string for the editor). Set `"yaml.yamlVersion": "1.1"` in the editor to
bring them closer, or quote such values.

## Keep the schema file up to date

A repository that keeps `plan.schema.json` beside its plan can refresh it on
every commit with [pre-commit](https://pre-commit.com). Add the hook to
`.pre-commit-config.yaml`, with a release tag as `rev`:

```yaml
repos:
  - repo: https://github.com/omnibenchmark/omnibenchmark
    rev: v1.2.3
    hooks:
      - id: ob-schema
```

The hook runs the `ob` that is installed, so the file follows your upgrades;
`rev` only selects the hook. It needs `ob` on `PATH`, so it does not run on a
hosted service such as pre-commit.ci. Add the file to git once
(`git add plan.schema.json`): pre-commit only sees a change to a file that git
tracks. From then on, when the schema changes, the commit stops with the new
file to add. To write it elsewhere, set `args: [schemas/plan.schema.json]`. A plan that names the published schema by
its URL needs no hook.

## Show `ob validate plan` findings in the editor

To see what [`ob validate plan`](howto.md#check-a-plan-from-an-editor-or-ci) finds in VS Code's *Problems* panel, add a task
to `.vscode/tasks.json` and run it on the open plan with *Tasks: Run Task*:

```json
{
  "version": "2.0.0",
  "tasks": [
    {
      "label": "ob validate plan",
      "type": "shell",
      "command": "ob",
      "args": ["validate", "plan", "--format", "gcc", "${file}"],
      "presentation": { "reveal": "never" },
      "problemMatcher": {
        "owner": "omnibenchmark",
        "fileLocation": ["autoDetect", "${workspaceFolder}"],
        "pattern": {
          "regexp": "^(.+?):(\\d+):(\\d+): (error|warning): (.*)$",
          "file": 1,
          "line": 2,
          "column": 3,
          "severity": 4,
          "message": 5
        }
      }
    }
  ]
}
```

## The ids of a plan, for editor tooling

`ob describe plan --symbols` lists the ids a plan declares (environments,
stages, modules, outputs, labels and `foreach` captures) and every place where
the plan names one in a field (`inputs`, `gather`, `software_environment`,
`validators.env`, `exclude`, `over`, and the keys of a module's `requires`
and `provides`), each with its line and column:

```bash
ob describe plan --symbols benchmark.yaml
ob describe plan --symbols --json --stdin-filename benchmark.yaml < benchmark.yaml
```

An editor extension uses the JSON to complete an id in `inputs:` or
`software_environment:`, and to jump from a use to its declaration. The plan
has to be valid YAML, but it need not pass `ob validate plan`: the command
also answers for a plan that is half written.

## A module's `omnibenchmark.yaml`

A module names its scripts in an `omnibenchmark.yaml` at the top of its
repository:

```yaml
entrypoints:
  default: run.py
```

The same two tools cover it. The schema is published at
`https://docs.omnibenchmark.org/latest/schema/module.schema.json`, and
`ob schema --module` prints the one of the `ob` you have installed:

```yaml
# yaml-language-server: $schema=https://docs.omnibenchmark.org/latest/schema/module.schema.json
entrypoints:
  default: run.py
```

`ob validate module` checks what the schema cannot: that every entrypoint's
script is in the repository. It takes the same `--format` values as
`ob validate plan`, and reads an unsaved buffer with `--stdin-filename`:

```sh
ob validate module --format gcc path/to/module
cat omnibenchmark.yaml | ob validate module --format json --stdin-filename omnibenchmark.yaml
```

A problem in `omnibenchmark.yaml` is an error, since `ob run` would stop on it.
A missing `CITATION.cff` or `LICENSE` is a warning unless `--strict` is given.
Keys other than `entrypoints` are left alone: other tools keep theirs in the
same file. `config.cfg`, the predecessor of this file, is no longer read.
