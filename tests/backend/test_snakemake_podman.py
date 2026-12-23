"""Podman backend: the generated rules, and one run of them."""

import io
import os
import subprocess
from pathlib import Path

import pytest

from omnibenchmark.archive.components import prepare_archive_software
from omnibenchmark.backend._snakemake_podman import PodmanSnakemakeGenerator
from omnibenchmark.backend.snakemake import SnakemakeGenerator, snakemake_bin
from omnibenchmark.backend.validators import _resolve_env_directive
from omnibenchmark.core import failures
from omnibenchmark.model import Benchmark
from omnibenchmark.model.benchmark import APIVersion, Resources, SoftwareBackendEnum
from omnibenchmark.model.resolved import (
    ResolvedEnvironment,
    ResolvedModule,
    ResolvedNode,
)
from omnibenchmark.model.validation import BenchmarkValidator

pytestmark = pytest.mark.short


def _node(image="docker://myorg/img:1.0", resources=None, **kwargs):
    env = ResolvedEnvironment(backend_type=SoftwareBackendEnum.docker, reference=image)
    module = ResolvedModule(
        repository_url="https://github.com/example/repo",
        commit="abc1234",
        module_dir=Path(".modules/repo/abc1234"),
        entrypoint=Path("run.sh"),
        software_environment_id="env1",
        has_shebang=True,
        interpreter="bash",
        resolved_environment=env if image else None,
    )
    fields = dict(
        id="stage1-mod1",
        stage_id="stage1",
        module_id="mod1",
        param_id="default",
        module=module,
        inputs={},
        outputs={"result": "stage1.mod1/result.csv"},
        parameters=None,
        resources=resources,
        input_name_mapping={},
    )
    return ResolvedNode(**{**fields, **kwargs})


def _gen(cls=PodmanSnakemakeGenerator, api=APIVersion.V0_8_0):
    return cls("bench", "1.0", "t", api_version=api)


def _rule(node, **kwargs) -> str:
    buf = io.StringIO()
    _gen(**kwargs)._write_node_rule(buf, node)
    return buf.getvalue()


@pytest.mark.parametrize("api", [APIVersion.V0_4_0, APIVersion.V0_8_0])
@pytest.mark.parametrize("kind", ["scatter", "gather", "collector"])
def test_every_kind_of_node_runs_in_podman_with_limits(kind, api):
    flags = {} if kind == "scatter" else {f"is_{kind}": True}
    out = _rule(_node(**flags), api=api)
    (command,) = [line for line in out.splitlines() if "podman run" in line]
    assert '--cpus "$OB_CORES" --memory {resources.mem_mb}m' in command
    assert " -e OB_CORES " in command
    assert " myorg/img:1.0 " in command  # without docker://
    assert command.index("img:1.0") < command.index("{params.entrypoint}")
    assert "container:" not in out
    assert "mem_mb=2048" in out


def test_declared_resources_win():
    out = _rule(_node(resources=Resources(cores=4, mem_mb=8192)))
    assert "cores=4" in out and "mem_mb=8192" in out
    assert "--device" not in out


def test_gpu_is_passed_through():
    assert "--device nvidia.com/gpu=all" in _rule(_node(resources=Resources(gpu=1)))


def test_no_image_is_an_error_not_a_host_run():
    with pytest.raises(ValueError, match="no image"):
        _rule(_node(image=None))


def test_a_gather_does_not_list_its_members_in_the_shell_block():
    node = _node(
        is_gather=True,
        inputs={"input_0": "a/x.csv", "input_1": "b/x.csv", "group_g": "g/y.csv"},
        input_name_mapping={"input_0": "x", "input_1": "x", "group_g": "y"},
    )
    out = _rule(node)
    assert "for _f in {params.module_dir} {input.manifest} {input.group_g}; do" in out


def test_host_rules_have_no_podman_and_export_ob_cores_from_0_8():
    new = _rule(_node(), cls=SnakemakeGenerator)
    old = _rule(_node(), cls=SnakemakeGenerator, api=APIVersion.V0_4_0)
    assert "podman" not in new + old
    assert "mem_mb" not in new + old
    assert "export OB_CORES={resources.cores}" in new
    assert "OB_CORES" not in old


# Stands in for podman. `run` checks nothing, runs the command after the image
# from --workdir, and records its own arguments.
FAKE_PODMAN = """\
#!/usr/bin/env bash
case $1 in
    inspect) echo "${PODMAN_OOM:-false}"; exit;;
    rm) echo "${@: -1}" > "$PODMAN_ARGS.removed"; exit;;
esac
printf '%s\\n' "$@" > "$PODMAN_ARGS"
[ -z "${PODMAN_RC:-}" ] || { echo "Error: no such image" >&2; exit "$PODMAN_RC"; }
while [ "$1" != myorg/img:1.0 ]; do
    [ "$1" = --workdir ] && cd "$2"
    shift
done
shift
exec "$@"
"""

RUN_SH = """\
#!/usr/bin/env bash
while [ $# -gt 0 ]; do
    case $1 in --output) out=${2#*=};; esac
    shift
done
echo "$OB_CORES" > "$out"
"""


def _run(tmp_path, monkeypatch, node, **env):
    """Execute the rule for *node*; (process, the arguments podman got)."""
    root = tmp_path / "out"
    module = root / node.module.module_dir
    if not module.exists():
        module.mkdir(parents=True)
    (module / "run.sh").write_text(RUN_SH)
    (module / "run.sh").chmod(0o755)
    fake = tmp_path / "bin" / "podman"
    fake.parent.mkdir()
    fake.write_text(FAKE_PODMAN)
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{fake.parent}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("PODMAN_ARGS", str(tmp_path / "args"))
    for key, value in env.items():
        monkeypatch.setenv(key, value)
    _gen().generate_snakefile([node], root / "Snakefile")
    proc = subprocess.run(
        [snakemake_bin(), "--cores", "1"], cwd=root, capture_output=True, text=True
    )
    args = tmp_path / "args"
    return proc, args.read_text().splitlines() if args.exists() else []


def test_rule_runs_with_cores_capped_at_the_host(tmp_path, monkeypatch):
    node = _node(resources=Resources(cores=100_000))
    proc, args = _run(tmp_path, monkeypatch, node)
    assert proc.returncode == 0, proc.stderr
    cores = str(os.sysconf("SC_NPROCESSORS_ONLN"))
    assert args[args.index("--cpus") + 1] == cores
    assert args[args.index("--timeout") + 1] == "0"
    root = (tmp_path / "out").resolve()
    assert args[args.index("--volume") + 1] == f"{root}:{root}"
    assert (root / "stage1.mod1/result.csv").read_text().strip() == cores


def test_podman_exit_125_under_a_timeout_is_a_failure(tmp_path, monkeypatch):
    proc, args = _run(tmp_path, monkeypatch, _node(), PODMAN_RC="125", OB_TIMEOUT="60")
    assert proc.returncode != 0
    assert args[args.index("--timeout") + 1] == "90"
    failure = (tmp_path / "out/stage1.mod1/failure.json").read_text()
    assert "no such image" in failure


@pytest.mark.parametrize("oom, kind", [("true", "oom_killed"), ("false", "crashed")])
def test_oom_is_what_podman_says_not_the_exit_code(tmp_path, monkeypatch, oom, kind):
    # 137 without the flag is some other KILL.
    proc, args = _run(tmp_path, monkeypatch, _node(), PODMAN_RC="137", PODMAN_OOM=oom)
    assert proc.returncode != 0
    assert failures.load(Path("stage1.mod1"), tmp_path / "out").kind == kind
    name = args[args.index("--name") + 1]
    assert (tmp_path / "args.removed").read_text().strip() == name


def test_module_dir_outside_the_mount_fails_the_rule(tmp_path, monkeypatch):
    (tmp_path / "cache/repo/abc1234").mkdir(parents=True)
    (tmp_path / "out").mkdir()
    (tmp_path / "out/.modules").symlink_to(tmp_path / "cache")
    proc, args = _run(tmp_path, monkeypatch, _node())
    assert proc.returncode != 0
    assert "is outside the bind mount" in proc.stderr
    assert not args


PLAN = """\
id: b
version: "1.0"
benchmarker: t
api_version: "0.9.0"
software_backend: podman
software_environments:
  py:
    - {{type: {type}, uri: {uri}}}
stages:
  - id: data
    modules:
      - id: m
        software_environment: py
        repository: {{url: https://example.com/r, commit: abc1234}}
    outputs:
      - {{id: x, path: x.txt}}
"""


def test_validation_needs_a_docker_image(tmp_path):
    good = Benchmark.from_yaml(PLAN.format(type="docker", uri="docker://a/b:1"))
    assert good.execution_context_errors(tmp_path) == []
    bad = Benchmark.from_yaml(PLAN.format(type="apptainer", uri="oras://a/b.sif"))
    (error,) = bad.execution_context_errors(tmp_path)
    assert "'podman'" in str(error) and "docker image" in str(error)


def test_environment_path_is_the_image_reference(tmp_path):
    plan = Benchmark.from_yaml(PLAN.format(type="docker", uri="a/b:1"))
    env = plan.software_environments[0]
    path = BenchmarkValidator.get_environment_path(
        SoftwareBackendEnum.podman, env, tmp_path
    )
    assert path == "a/b:1"


def test_archive_has_no_software_files_for_podman():
    class Execution:
        def get_benchmark_software_backend(self):
            return SoftwareBackendEnum.podman

    assert prepare_archive_software(Execution()) == []


def test_validators_do_not_fall_back_to_the_host(tmp_path):
    plan = Benchmark.from_yaml(PLAN.format(type="docker", uri="a/b:1"))
    with pytest.raises(ValueError, match="podman"):
        _resolve_env_directive(plan, tmp_path, tmp_path, "py")
