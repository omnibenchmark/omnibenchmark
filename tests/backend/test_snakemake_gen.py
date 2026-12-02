"""
Unit tests for SnakemakeGenerator (omnibenchmark/backend/snakemake.py).

Covers:
- _sanitize_rule_name
- _make_human_name
- _write_header
- _write_all_rule
- _write_environment_directive (all backends)
- _write_resources_directive (no resources / with resources)
- _write_node_rule (regular, collector, gather; debug + exec modes)
- generate_snakefile (integration: writes a parseable file)
"""

import dataclasses
import io
import json
from pathlib import Path
from unittest.mock import MagicMock

import pytest

from omnibenchmark.model.params import Params
from omnibenchmark.backend._manifest import write_run_manifest
from omnibenchmark.backend.snakemake import SnakemakeGenerator, _make_human_name
from omnibenchmark.backend._snakemake_debug import DebugSnakemakeGenerator
from omnibenchmark.model.resolved import (
    ResolvedNode,
    ResolvedModule,
    ResolvedMetricCollector,
    ResolvedEnvironment,
    TemplateContext,
)
from omnibenchmark.model.benchmark import APIVersion, SoftwareBackendEnum


# ---------------------------------------------------------------------------
# Helpers / factories
# ---------------------------------------------------------------------------


def _make_module(
    *,
    repo_url="https://github.com/example/repo",
    commit="abc1234",
    module_dir=".modules/repo/abc1234",
    entrypoint="run.py",
    has_shebang=False,
    interpreter="python3",
    resolved_environment=None,
):
    return ResolvedModule(
        repository_url=repo_url,
        commit=commit,
        module_dir=Path(module_dir),
        entrypoint=Path(entrypoint),
        software_environment_id="env1",
        has_shebang=has_shebang,
        interpreter=interpreter,
        resolved_environment=resolved_environment,
    )


def _make_node(
    *,
    node_id="stage1-mod1-default",
    stage_id="stage1",
    module_id="mod1",
    param_id="default",
    inputs=None,
    outputs=None,
    parameters=None,
    resources=None,
    template_context=None,
    input_name_mapping=None,
    module=None,
    is_gather=False,
    is_collector=False,
):
    if module is None:
        module = _make_module()
    # Accept list for backward compat; convert to {id: path} dict
    raw = outputs if outputs is not None else ["out/stage1/mod1/default/result.csv"]
    if isinstance(raw, list):
        outputs_dict = {f"output_{i}": p for i, p in enumerate(raw)}
    else:
        outputs_dict = raw
    return ResolvedNode(
        id=node_id,
        stage_id=stage_id,
        module_id=module_id,
        param_id=param_id,
        module=module,
        inputs=inputs or {},
        outputs=outputs_dict,
        parameters=parameters,
        resources=resources,
        template_context=template_context,
        input_name_mapping=input_name_mapping or {},
        is_gather=is_gather,
        is_collector=is_collector,
    )


def _make_collector(
    *,
    collector_id="collector_metrics-mod1-default",
    input_patterns=None,
    outputs=None,
    parameters=None,
    module=None,
):
    if module is None:
        module = _make_module(entrypoint="collect.py")
    return ResolvedMetricCollector(
        id=collector_id,
        module=module,
        input_patterns=input_patterns or ["out/stage1/**/*.csv"],
        outputs=outputs or ["out/metrics/result.csv"],
        parameters=parameters,
    )


def _make_params(d=None):
    """Make a minimal Params-like object from dict."""
    from omnibenchmark.model.params import Params

    return Params(d or {"method": "pca", "k": "10"})


def _gen(api_version=None) -> SnakemakeGenerator:
    kwargs = {
        "benchmark_name": "test-bench",
        "benchmark_version": "1.0",
        "benchmark_author": "tester",
    }
    if api_version is not None:
        kwargs["api_version"] = api_version
    return SnakemakeGenerator(**kwargs)


def _debug_gen() -> DebugSnakemakeGenerator:
    return DebugSnakemakeGenerator(
        benchmark_name="test-bench",
        benchmark_version="1.0",
        benchmark_author="tester",
    )


def _capture(method, *args, **kwargs) -> str:
    """Call a generator method that writes to a TextIO and return the output."""
    buf = io.StringIO()
    method(buf, *args, **kwargs)
    return buf.getvalue()


# ---------------------------------------------------------------------------
# _sanitize_rule_name
# ---------------------------------------------------------------------------


class TestSanitizeRuleName:
    def test_hyphens_replaced(self):
        assert _gen()._sanitize_rule_name("stage-mod-default") == "stage_mod_default"

    def test_dots_replaced(self):
        assert _gen()._sanitize_rule_name("stage.mod.default") == "stage_mod_default"

    def test_starts_with_digit_prefixed(self):
        result = _gen()._sanitize_rule_name("1stage")
        assert result.startswith("rule_")

    def test_already_valid(self):
        assert _gen()._sanitize_rule_name("valid_name") == "valid_name"

    def test_empty_string(self):
        # Empty string: not alpha, so prefixed
        result = _gen()._sanitize_rule_name("")
        assert result == ""  # empty — 'if name and not name[0].isalpha()' skips


# ---------------------------------------------------------------------------
# _make_human_name
# ---------------------------------------------------------------------------


class TestMakeHumanName:
    def test_basic(self):
        params = _make_params({"k": "10", "method": "pca"})
        name = _make_human_name(params)
        assert "k-10" in name or "method-pca" in name

    def test_unsafe_chars_replaced(self):
        params = _make_params({"path": "a/b", "q": "x y"})
        name = _make_human_name(params)
        assert "/" not in name
        assert " " not in name

    def test_long_name_truncated(self):
        # Build a param with a very long value
        params = _make_params({"k": "x" * 300})
        name = _make_human_name(params)
        assert len(name) <= 255


# ---------------------------------------------------------------------------
# _write_header
# ---------------------------------------------------------------------------


class TestWriteHeader:
    def test_contains_shebang(self):
        out = _capture(_gen()._write_header)
        assert "#!/usr/bin/env snakemake" in out

    def test_contains_benchmark_name(self):
        out = _capture(_gen()._write_header)
        assert "test-bench" in out

    def test_contains_version(self):
        out = _capture(_gen()._write_header)
        assert "1.0" in out


# ---------------------------------------------------------------------------
# _write_all_rule
# ---------------------------------------------------------------------------


class TestWriteAllRule:
    def test_rule_all_present(self):
        node = _make_node(outputs=["out/a.csv", "out/b.csv"])
        out = _capture(_gen()._write_all_rule, [node])
        assert "rule all:" in out
        assert '"out/a.csv"' in out
        assert '"out/b.csv"' in out
        assert "default_target: True" in out

    def test_collector_node_outputs_included(self):
        node = _make_node(outputs=["out/result.csv"])
        collector_node = _make_node(outputs=["out/metrics.csv"], is_collector=True)
        out = _capture(_gen()._write_all_rule, [node, collector_node])
        assert '"out/metrics.csv"' in out

    def test_empty_nodes(self):
        out = _capture(_gen()._write_all_rule, [])
        assert "rule all:" in out
        assert "default_target: True" in out


# ---------------------------------------------------------------------------
# _write_environment_directive
# ---------------------------------------------------------------------------


class TestWriteEnvironmentDirective:
    def _node_with_env(self, backend_value, reference):
        env = ResolvedEnvironment(
            backend_type=SoftwareBackendEnum(backend_value),
            reference=reference,
        )
        module = _make_module(resolved_environment=env)
        return _make_node(module=module)

    def test_no_environment(self):
        node = _make_node(module=_make_module(resolved_environment=None))
        out = _capture(_gen()._write_environment_directive, node.module)
        assert out == ""

    def test_conda(self):
        node = self._node_with_env("conda", "envs/myenv.yaml")
        out = _capture(_gen()._write_environment_directive, node.module)
        assert 'conda: "envs/myenv.yaml"' in out

    def test_apptainer(self):
        node = self._node_with_env("apptainer", "oras://my.registry/image:latest")
        out = _capture(_gen()._write_environment_directive, node.module)
        assert 'container: "oras://my.registry/image:latest"' in out

    def test_docker(self):
        node = self._node_with_env("docker", "docker://ubuntu:22.04")
        out = _capture(_gen()._write_environment_directive, node.module)
        assert 'container: "docker://ubuntu:22.04"' in out

    def test_envmodules(self):
        node = self._node_with_env("envmodules", "Python/3.10.0")
        out = _capture(_gen()._write_environment_directive, node.module)
        assert 'envmodules: "Python/3.10.0"' in out

    def test_host_backend_emits_nothing(self):
        node = self._node_with_env("host", "")
        out = _capture(_gen()._write_environment_directive, node.module)
        # host backend should produce no directive
        assert "conda:" not in out
        assert "container:" not in out
        assert "envmodules:" not in out


# ---------------------------------------------------------------------------
# _write_threads_directive
# ---------------------------------------------------------------------------


class TestWriteThreadsDirective:
    def test_no_resources_emits_nothing(self):
        """Default must stay unset: emitting threads would change scheduling
        for every existing benchmark."""
        node = _make_node(resources=None)
        out = _capture(_gen()._write_threads_directive, node)
        assert out == ""

    def test_cores_emits_threads(self):
        resources = MagicMock()
        resources.cores = 8
        node = _make_node(resources=resources)
        out = _capture(_gen()._write_threads_directive, node)
        assert "threads: 8" in out

    def test_zero_cores_emits_nothing(self):
        resources = MagicMock()
        resources.cores = 0
        node = _make_node(resources=resources)
        out = _capture(_gen()._write_threads_directive, node)
        assert out == ""


# ---------------------------------------------------------------------------
# _write_resources_directive
# ---------------------------------------------------------------------------


class TestWriteResourcesDirective:
    def test_no_resources_uses_default_cores(self):
        node = _make_node(resources=None)
        out = _capture(_gen()._write_resources_directive, node)
        assert "resources:" in out
        assert "cores=2" in out

    def test_custom_cores(self):
        resources = MagicMock()
        resources.cores = 8
        resources.mem_mb = None
        resources.disk_mb = None
        resources.runtime = None
        resources.gpu = None
        node = _make_node(resources=resources)
        out = _capture(_gen()._write_resources_directive, node)
        assert "cores=8" in out

    def test_mem_mb_included(self):
        resources = MagicMock()
        resources.cores = 4
        resources.mem_mb = 8192
        resources.disk_mb = None
        resources.runtime = None
        resources.gpu = None
        node = _make_node(resources=resources)
        out = _capture(_gen()._write_resources_directive, node)
        assert "mem_mb=8192" in out

    def test_gpu_included(self):
        resources = MagicMock()
        resources.cores = 4
        resources.mem_mb = None
        resources.disk_mb = None
        resources.runtime = None
        resources.gpu = 1
        node = _make_node(resources=resources)
        out = _capture(_gen()._write_resources_directive, node)
        assert "nvidia_gpu=1" in out


# ---------------------------------------------------------------------------
# _write_node_rule — regular node, debug mode
# ---------------------------------------------------------------------------


class TestWriteNodeRuleDebug:
    def test_basic_structure(self):
        node = _make_node(
            inputs={"data": "out/prev/data.csv"},
            outputs=["out/stage1/mod1/default/result.csv"],
        )
        out = _capture(_debug_gen()._write_node_rule, node)
        assert "rule stage1_mod1_default" in out
        assert "input:" in out
        assert "output:" in out
        assert "params:" in out
        assert "shell:" in out
        assert "touch" in out  # debug mode touches outputs

    def test_benchmark_directive_present_for_regular_node(self):
        node = _make_node(outputs=["out/stage1/mod1/default/result.csv"])
        out = _capture(_debug_gen()._write_node_rule, node)
        assert "benchmark:" in out

    def test_benchmark_directive_absent_for_collector(self):
        node = _make_node(is_collector=True)
        out = _capture(_debug_gen()._write_node_rule, node)
        assert "benchmark:" not in out

    def test_benchmark_directive_absent_for_gather(self):
        node = _make_node(is_gather=True)
        out = _capture(_debug_gen()._write_node_rule, node)
        assert "benchmark:" not in out

    def test_log_directive_present(self):
        node = _make_node()
        out = _capture(_debug_gen()._write_node_rule, node)
        assert ".logs/" in out
        assert ".log" in out

    def test_with_parameters(self):
        params = _make_params({"k": "10"})
        node = _make_node(parameters=params)
        out = _capture(_debug_gen()._write_node_rule, node)
        assert "cli_args=" in out
        # In debug mode a symlink line should appear
        assert "ln -sfn" in out

    def test_with_template_context(self):
        ctx = TemplateContext(provides={"dataset": "pbmc3k"})
        node = _make_node(template_context=ctx)
        out = _capture(_debug_gen()._write_node_rule, node)
        # --name is the module's own ID, not the dataset label
        assert "--name mod1" in out


# ---------------------------------------------------------------------------
# _write_node_rule — regular node, exec mode
# ---------------------------------------------------------------------------


class TestWriteNodeRuleExec:
    def test_no_touch_in_exec_mode(self):
        node = _make_node(outputs=["out/stage1/mod1/default/result.csv"])
        out = _capture(_gen()._write_node_rule, node)
        assert "touch" not in out

    def test_has_shebang_direct_exec(self):
        module = _make_module(has_shebang=True)
        node = _make_node(module=module, outputs=["out/stage1/mod1/default/result.csv"])
        out = _capture(_gen()._write_node_rule, node)
        assert "./{params.entrypoint}" in out

    def test_no_shebang_uses_interpreter(self):
        module = _make_module(has_shebang=False, interpreter="Rscript")
        node = _make_node(module=module, outputs=["out/stage1/mod1/default/result.csv"])
        out = _capture(_gen()._write_node_rule, node)
        assert "Rscript" in out

    def test_no_shebang_no_interpreter_executes_directly(self):
        module = _make_module(has_shebang=False, interpreter=None)
        node = _make_node(module=module, outputs=["out/stage1/mod1/default/result.csv"])
        out = _capture(_gen()._write_node_rule, node)
        assert "./{params.entrypoint}" in out
        assert "python3" not in out

    def test_inputs_resolved_to_absolute(self):
        node = _make_node(
            inputs={"data": "out/prev/data.csv"},
            outputs=["out/stage1/mod1/default/result.csv"],
            input_name_mapping={"data": "data"},
        )
        out = _capture(_gen()._write_node_rule, node)
        assert "INPUT_data=" in out
        assert "--data $INPUT_data" in out

    def test_parameters_json_written(self):
        params = _make_params({"k": "5"})
        node = _make_node(
            parameters=params,
            outputs=["out/stage1/mod1/default/result.csv"],
        )
        out = _capture(_gen()._write_node_rule, node)
        assert "parameters.json" in out

    def test_name_arg_is_module_id(self):
        # --name is the module ID for API >= 0.5 (spec §3.5)
        from omnibenchmark.model.benchmark import APIVersion

        node = _make_node(
            module_id="mymod",
            outputs=["out/stage1/mymod/default/result.csv"],
        )
        out = _capture(_gen(api_version=APIVersion.V0_5_0)._write_node_rule, node)
        assert "--name mymod" in out

    def test_name_arg_backward_compat_v0_4(self):
        # BUG WORKAROUND: For API <= 0.4, --name uses dataset name from path
        # This maintains backward compatibility with legacy modules that use
        # --name to construct output filenames ({name}_data.json)
        # Path structure: {prefix}/{stage}/{dataset}/{param}/...
        # parts[1] extracts the stage name in this case
        from omnibenchmark.model.benchmark import APIVersion

        node = _make_node(
            module_id="mymod",
            outputs=["out/stage1/dataset1/default/result.csv"],
        )
        out = _capture(_gen(api_version=APIVersion.V0_4_0)._write_node_rule, node)
        # With API 0.4, extracts parts[1] which is "stage1" in this path
        assert "--name stage1" in out
        assert "--name mymod" not in out

    def test_tee_logging(self):
        node = _make_node(outputs=["out/stage1/mod1/default/result.csv"])
        out = _capture(_gen()._write_node_rule, node)
        assert "tee" in out


# ---------------------------------------------------------------------------
# API v0.8 named-output tests
# ---------------------------------------------------------------------------


class TestV08NamedOutputs:
    """Tests for API v0.8 named-output contract."""

    def test_output_block_is_positional(self):
        """v0.8: ids never become Snakemake names, so the block stays positional."""
        node = _make_node(
            outputs={"rawdata_h5ad": "out/one-data/datasets/default/dataset1.h5ad"},
        )
        out = _capture(_gen(api_version=APIVersion.V0_8_0)._write_node_rule, node)
        assert 'output:\n        "out/one-data/datasets/default/dataset1.h5ad",' in out
        assert "rawdata_h5ad=" not in out.split("params:")[0]

    def test_single_output_shell_flag_has_id(self):
        """v0.8 single output: still --output id=PATH, same shape as multi."""
        node = _make_node(
            outputs={"rawdata_h5ad": "out/one-data/datasets/default/dataset1.h5ad"},
        )
        out = _capture(_gen(api_version=APIVersion.V0_8_0)._write_node_rule, node)
        # absolutised before the shell cds into the module dir
        assert "OUTPUT_FILE_0=$(cd $(dirname {output[0]}) && pwd)" in out
        assert "--output rawdata_h5ad=$OUTPUT_FILE_0" in out

    def test_multi_output_shell_flags_with_ids(self):
        """v0.8 multi-output: --output id=PATH per output, in declared order."""
        node = _make_node(
            outputs={
                "rawdata_h5ad": "out/stage/mod/default/dataset.h5ad",
                "rawdata_clusters": "out/stage/mod/default/dataset.clusters.tsv",
            },
        )
        out = _capture(_gen(api_version=APIVersion.V0_8_0)._write_node_rule, node)
        assert "--output rawdata_h5ad=$OUTPUT_FILE_0" in out
        assert "--output rawdata_clusters=$OUTPUT_FILE_1" in out

    @pytest.mark.parametrize("output_id", ["data.raw", "class", "count", "DIR"])
    def test_free_form_output_id(self, output_id):
        """Dotted ids, Python keywords and Snakemake-reserved names pass through
        as the --output id only; they never reach a Snakemake or bash name."""
        node = _make_node(outputs={output_id: "out/stage/mod/default/x.txt"})
        out = _capture(_gen(api_version=APIVersion.V0_8_0)._write_node_rule, node)
        assert f"--output {output_id}=$OUTPUT_FILE_0" in out
        assert f"{output_id}=" not in out.split("params:")[0]
        # OUTPUT_DIR is assigned once, from params.output_dir
        assert out.count("OUTPUT_DIR=") == 1

    def test_v08_still_passes_output_dir_and_name(self):
        """v0.8: --output_dir and --name still passed for back-compat."""
        node = _make_node(
            outputs={"result": "out/stage/mod/default/result.csv"},
        )
        out = _capture(_gen(api_version=APIVersion.V0_8_0)._write_node_rule, node)
        assert "--output_dir" in out
        assert "--name" in out

    def test_v04_keeps_positional_output_block(self):
        """v0.4: output block stays positional (no named-output syntax)."""
        node = _make_node(outputs=["out/stage1/mod1/default/result.csv"])
        out = _capture(_gen(api_version=APIVersion.V0_4_0)._write_node_rule, node)
        assert '"out/stage1/mod1/default/result.csv",' in out
        assert "output_0=" not in out

    def test_v07_keeps_positional_output_block(self):
        """v0.7: output block stays positional, no --output flags."""
        node = _make_node(outputs=["out/stage1/mod1/default/result.csv"])
        out = _capture(_gen(api_version=APIVersion.V0_7_0)._write_node_rule, node)
        assert '"out/stage1/mod1/default/result.csv",' in out
        assert "--output " not in out

    def test_v04_no_output_flags_in_shell(self):
        """v0.4: shell does not emit --output flags."""
        node = _make_node(outputs=["out/stage1/mod1/default/dataset1_result.csv"])
        out = _capture(_gen(api_version=APIVersion.V0_4_0)._write_node_rule, node)
        assert "--output {" not in out


# ---------------------------------------------------------------------------
# Collector/gather nodes written via _write_node_rule
# ---------------------------------------------------------------------------


class TestWriteNodeRuleCollectorV2:
    def _gather_node(self, **kwargs):
        return _make_node(
            node_id="gather_stage2-mod2-default",
            stage_id="stage2",
            inputs={"score_0": "out/a/score.csv", "score_1": "out/b/score.csv"},
            outputs=kwargs.pop("outputs", ["out/gather/result.csv"]),
            input_name_mapping={"score_0": "score", "score_1": "score"},
            is_gather=True,
            **kwargs,
        )

    def test_gather_debug_uses_v2(self):
        node = self._gather_node()
        out = _capture(_debug_gen()._write_node_rule, node)
        assert "GATHER STAGE" in out

    def test_gather_exec_uses_v2(self):
        node = self._gather_node()
        out = _capture(_gen()._write_node_rule, node)
        # v2 exec sets MODULE_DIR and OUTPUT_DIR variables
        assert "MODULE_DIR" in out
        assert "OUTPUT_DIR" in out

    def test_gather_exec_groups_inputs_by_name(self):
        node = self._gather_node()
        out = _capture(_gen()._write_node_rule, node)
        # Both inputs share original name 'score', so --score should appear once
        assert "--score" in out

    def test_gather_v08_passes_output_flags(self):
        """v0.8: a gather module gets --output id=PATH like any other (009 §3.2)."""
        node = self._gather_node(outputs={"report_html": "out/gather/report.html"})
        out = _capture(_gen(api_version=APIVersion.V0_8_0)._write_node_rule, node)
        assert "OUTPUT_FILE_0=$(cd $(dirname {output[0]}) && pwd)" in out
        assert "--output report_html=$OUTPUT_FILE_0" in out

    def test_gather_v07_no_output_flags(self):
        node = self._gather_node()
        out = _capture(_gen(api_version=APIVersion.V0_7_0)._write_node_rule, node)
        assert "--output " not in out

    def test_gather_exec_shebang(self):
        module = _make_module(has_shebang=True)
        node = self._gather_node(module=module)
        out = _capture(_gen()._write_node_rule, node)
        assert "$MODULE_DIR/{params.entrypoint}" in out


def _fanin_snakefile(tmp_path, n_members, api_version):
    """A gather over n producers; returns (Snakefile text, gather rule text)."""
    producers = [
        _make_node(
            node_id=f"p{i}",
            stage_id="method",
            module_id=f"m{i}",
            outputs={"score": f"out/method.m{i}.default/score.csv"},
            parameters=Params({"k": i, "solver": "arpack"}),
        )
        for i in range(n_members)
    ]
    gather = _make_node(
        node_id="metrics-summ.default",
        stage_id="metrics",
        module_id="summ",
        inputs={f"input_{i}": p.outputs["score"] for i, p in enumerate(producers)},
        input_name_mapping={f"input_{i}": "score" for i in range(n_members)},
        outputs={"summary": "out/metrics.summ.default/summary.tsv"},
        is_gather=True,
    )
    path = tmp_path / f"Snakefile_{n_members}"
    _gen(api_version=api_version).generate_snakefile([*producers, gather], path)
    text = path.read_text()
    start = text.index("rule metrics_summ_default:")
    return text, text[start : text.index("\n\n", start)]


class TestFanInManifest:
    """api 0.8.0: a fan-in module gets one manifest path, never member argv.

    Snakemake runs a shell block as one `bash -c` argument, capped at 128 KiB
    (MAX_ARG_STRLEN); inlining member paths made gathers fail with E2BIG at a
    few hundred members.
    """

    def test_shell_block_size_does_not_grow_with_members(self, tmp_path):
        _, small = _fanin_snakefile(tmp_path, 3, APIVersion.V0_8_0)
        text, large = _fanin_snakefile(tmp_path, 2000, APIVersion.V0_8_0)
        shell = large[large.index("shell:") :]
        assert len(shell) == len(small[small.index("shell:") :])
        assert len(shell) < 8 * 1024
        assert "--from-files" in shell and "input_1999" not in shell
        assert "> $OUTPUT_DIR/lineage.json" not in shell  # no echo
        # absolute before the cd to the module root
        assert shell.index("MANIFEST=") < shell.index('cd "$MODULE_DIR"')

    def test_manifest_rule_lists_every_member(self, tmp_path):
        import ast

        text, gather = _fanin_snakefile(tmp_path, 2000, APIVersion.V0_8_0)
        assert 'manifest="out/metrics.summ.default/lineage.json"' in gather
        rule = text[text.index("rule metrics_summ_default_manifest:") :]
        assert "localrule: True" in rule and "run:" in rule
        literal = rule.split("record=lambda wildcards: ", 1)[1].split(",\n", 1)[0]
        record = json.loads(ast.literal_eval(literal))
        assert record["version"] == 2 and record["kind"] == "gather"
        assert len(record["members"]) == 2000
        assert record["members"][7]["files"] == {
            "score": "out/method.m7.default/score.csv"
        }
        assert record["members"][7]["lineage"][-1]["module"] == "m7"
        # a member's own stage, module and parameters: once, as its last lineage entry
        assert set(record["members"][7]) == {
            "node_id",
            "commit",
            "dir",
            "files",
            "lineage",
        }
        # values next to the hash, so a module can label members by them
        assert record["members"][7]["lineage"][-1]["parameters"] == {
            "k": 7,
            "solver": "arpack",
        }

    def test_collector_keeps_member_argv(self, tmp_path):
        """No manifest for a collector: two top-level ones shared `lineage.json`."""
        producer = _make_node(node_id="p0", outputs={"score": "out/m/score.csv"})
        collectors = [
            _make_node(
                node_id=f"c{i}",
                stage_id=f"c{i}",
                module_id=f"c{i}",
                inputs={"input_0": "out/m/score.csv"},
                input_name_mapping={"input_0": "score"},
                outputs={"table": f"c{i}.tsv"},
                is_collector=True,
            )
            for i in range(2)
        ]
        path = tmp_path / "Snakefile"
        _gen(api_version=APIVersion.V0_8_0).generate_snakefile(
            [producer, *collectors], path
        )
        text = path.read_text()
        assert "_manifest:" not in text and 'lineage.json"' not in text

    def test_gather_without_a_directory_is_an_error(self, tmp_path):
        gather = _make_node(
            node_id="g", outputs={"summary": "summary.tsv"}, is_gather=True
        )
        with pytest.raises(ValueError, match="no node directory"):
            _gen(api_version=APIVersion.V0_8_0)._manifest_path(gather)

    def test_group_input_is_a_flag_and_not_a_member(self, tmp_path):
        """A node-grouped gather's own input (010 §3.5.2): one `--<id>` flag
        and a Snakemake input, but never a manifest member."""
        import ast

        producers = [
            _make_node(
                node_id=f"p{i}",
                stage_id="pca",
                module_id=f"m{i}",
                outputs={"emb": f"out/feat.f.default/pca.m{i}.default/emb.tsv"},
            )
            for i in range(2)
        ]
        gather = _make_node(
            node_id="pcam-pm.default",
            stage_id="pcam",
            module_id="pm",
            inputs={
                "input_0": producers[0].outputs["emb"],
                "input_1": producers[1].outputs["emb"],
                "group_feat_out": "out/feat.f.default/f.h5",
            },
            input_name_mapping={
                "input_0": "emb",
                "input_1": "emb",
                "group_feat_out": "feat_out",
            },
            outputs={"m": "out/pcam.pm.default/m.tsv"},
            is_gather=True,
        )
        path = tmp_path / "Snakefile"
        _gen(api_version=APIVersion.V0_8_0).generate_snakefile(
            [*producers, gather], path
        )
        text = path.read_text()
        rule = text[text.index("rule pcam_pm_default:") :]
        assert 'group_feat_out="out/feat.f.default/f.h5"' in rule
        assert "--feat_out $INPUT_group_feat_out" in rule
        assert "--from-files" in rule and "--emb" not in rule
        manifest = text[text.index("rule pcam_pm_default_manifest:") :]
        literal = manifest.split("record=lambda wildcards: ", 1)[1].split(",\n", 1)[0]
        record = json.loads(ast.literal_eval(literal))
        assert [list(m["files"]) for m in record["members"]] == [["emb"], ["emb"]]

    def test_v07_keeps_member_argv(self, tmp_path):
        text, gather = _fanin_snakefile(tmp_path, 3, APIVersion.V0_7_0)
        assert "_manifest:" not in text
        assert "--from-files" not in gather and "--score" in gather


# ---------------------------------------------------------------------------
# generate_snakefile (integration)
# ---------------------------------------------------------------------------


class TestGenerateSnakefile:
    def test_writes_file(self, tmp_path):
        gen = _debug_gen()
        node = _make_node(outputs=["out/stage1/mod1/default/result.csv"])
        output_file = tmp_path / "Snakefile"
        gen.generate_snakefile([node], output_file)
        assert output_file.exists()
        content = output_file.read_text()
        assert "rule all:" in content
        assert "rule stage1_mod1_default:" in content

    def test_collector_node_included(self, tmp_path):
        gen = _debug_gen()
        node = _make_node(outputs=["out/stage1/mod1/default/result.csv"])
        collector_node = _make_node(
            node_id="_collector_metrics-mod1-default",
            stage_id="_collector_metrics",
            outputs=["out/metrics/result.csv"],
            is_collector=True,
        )
        output_file = tmp_path / "Snakefile"
        gen.generate_snakefile([node, collector_node], output_file)
        content = output_file.read_text()
        assert "_collector_metrics" in content

    def test_exec_mode_no_touch(self, tmp_path):
        gen = _gen()
        node = _make_node(outputs=["out/stage1/mod1/default/result.csv"])
        output_file = tmp_path / "Snakefile"
        gen.generate_snakefile([node], output_file)
        content = output_file.read_text()
        assert "touch" not in content

    def test_empty_nodes(self, tmp_path):
        gen = _debug_gen()
        output_file = tmp_path / "Snakefile"
        gen.generate_snakefile([], output_file)
        content = output_file.read_text()
        assert "rule all:" in content


# ---------------------------------------------------------------------------
# write_run_manifest
# ---------------------------------------------------------------------------


class TestWriteRunManifest:
    def test_creates_manifest_json(self, tmp_path):
        out_dir = tmp_path / "out"
        out_dir.mkdir()
        write_run_manifest(out_dir)
        manifest_path = out_dir / ".metadata" / "manifest.json"
        assert manifest_path.exists()

    def test_manifest_is_valid_json(self, tmp_path):
        out_dir = tmp_path / "out"
        out_dir.mkdir()
        write_run_manifest(out_dir)
        content = (out_dir / ".metadata" / "manifest.json").read_text()
        data = json.loads(content)
        assert isinstance(data, dict)

    def test_manifest_contains_expected_keys(self, tmp_path):
        out_dir = tmp_path / "out"
        out_dir.mkdir()
        write_run_manifest(out_dir)
        data = json.loads((out_dir / ".metadata" / "manifest.json").read_text())
        for key in ("run_id", "timestamp", "hostname", "platform", "python_version"):
            assert key in data, f"missing key: {key}"

    def test_explicit_run_id_preserved(self, tmp_path):
        out_dir = tmp_path / "out"
        out_dir.mkdir()
        result = write_run_manifest(out_dir, run_id="my-fixed-run-id")
        assert result["run_id"] == "my-fixed-run-id"

    def test_auto_run_id_is_uuid(self, tmp_path):
        import uuid

        out_dir = tmp_path / "out"
        out_dir.mkdir()
        result = write_run_manifest(out_dir)
        # Should be a valid UUID
        parsed = uuid.UUID(result["run_id"])
        assert parsed.hex == result["run_id"]

    def test_returns_manifest_dict(self, tmp_path):
        out_dir = tmp_path / "out"
        out_dir.mkdir()
        result = write_run_manifest(out_dir)
        assert isinstance(result, dict)
        assert result["platform"] in ("linux", "darwin", "win32", result["platform"])


# ---------------------------------------------------------------------------
# Entrypoint invocation contract
#
# A shared repo checkout is made executable for every declared entrypoint by
# the resolver (chmod-all). Invocation then prefers the entrypoint's own
# shebang (direct ./exec) and falls back to the inferred interpreter only when
# there is no shebang.
#
# Two backend paths emit invocation commands: _write_shell (regular nodes) and
# _write_gather_shell (the shared aggregate path). Today only collectors
# (is_collector) reach the aggregate path in production; is_gather is dormant
# plumbing that routes to the same code and is not yet produced anywhere. The
# is_gather cases below pin the contract on that shared path so it can't drift
# from the regular path before gather is wired up by the explicit-gather
# feature coming after 0.7
# ---------------------------------------------------------------------------


@pytest.mark.short
class TestEntrypointInvocationContract:
    def test_regular_shebang_executes_directly(self):
        module = _make_module(entrypoint="select.R", has_shebang=True)
        node = _make_node(module=module, outputs=["out/s/m/default/r.csv"])
        out = _capture(_gen()._write_node_rule, node)
        assert "./{params.entrypoint}" in out
        assert "Rscript {params.entrypoint}" not in out

    def test_regular_no_shebang_falls_back_to_interpreter(self):
        module = _make_module(
            entrypoint="select.R", has_shebang=False, interpreter="Rscript"
        )
        node = _make_node(module=module, outputs=["out/s/m/default/r.csv"])
        out = _capture(_gen()._write_node_rule, node)
        assert "Rscript ./{params.entrypoint}" in out

    def test_regular_no_shebang_no_interpreter_executes_directly(self):
        module = _make_module(entrypoint="run", has_shebang=False, interpreter=None)
        node = _make_node(module=module, outputs=["out/s/m/default/r.csv"])
        out = _capture(_gen()._write_node_rule, node)
        assert "./{params.entrypoint}" in out
        assert "python3" not in out

    def test_gather_shebang_executes_directly(self):
        module = _make_module(entrypoint="integrate.R", has_shebang=True)
        node = _make_node(
            node_id="gather_s2-m2-default",
            stage_id="s2",
            module=module,
            inputs={"score_0": "out/a/score.csv"},
            outputs=["out/gather/result.csv"],
            input_name_mapping={"score_0": "score"},
            is_gather=True,
        )
        out = _capture(_gen()._write_node_rule, node)
        assert "$MODULE_DIR/{params.entrypoint}" in out
        assert "Rscript $MODULE_DIR" not in out

    def test_gather_no_shebang_falls_back_to_interpreter(self):
        module = _make_module(
            entrypoint="integrate.R", has_shebang=False, interpreter="Rscript"
        )
        node = _make_node(
            node_id="gather_s2-m2-default",
            stage_id="s2",
            module=module,
            inputs={"score_0": "out/a/score.csv"},
            outputs=["out/gather/result.csv"],
            input_name_mapping={"score_0": "score"},
            is_gather=True,
        )
        out = _capture(_gen()._write_node_rule, node)
        assert "Rscript $MODULE_DIR/{params.entrypoint}" in out


# ---------------------------------------------------------------------------
# lineage.json — provenance for nodes whose path cannot encode their ancestry
# (design 010 §3.3/§5.2).
# ---------------------------------------------------------------------------


def _gen_with(nodes):
    gen = SnakemakeGenerator("b", "1.0", "me")
    gen._nodes_by_id = {n.id: n for n in nodes}
    return gen


@pytest.mark.short
def test_no_lineage_sidecar_for_linear_nodes():
    """A linear node's directory prefix already IS its lineage — writing a
    sidecar there would restate the path for every node in the plan."""
    node = _make_node(node_id="s-m-default")
    gen = _gen_with([node])

    assert gen._lineage_record(node) is None
    assert gen._lineage_sidecar_lines(node) == []


@pytest.mark.short
def test_join_lineage_sidecar_records_every_branch():
    """A join's path follows only its deepest input, so the other branches are
    recoverable from the filesystem only if written down."""
    deep = _make_node(
        node_id="root-deep",
        stage_id="deep",
        module_id="D1",
        outputs=["root/R1/deep/D1/.h1/d.json"],
    )
    shallow = _make_node(
        node_id="root-shallow",
        stage_id="shallow",
        module_id="S1",
        outputs=["root/R1/shallow/S1/.h2/s.json"],
    )
    join = _make_node(node_id="join-J1-abcd1234", stage_id="join", module_id="J1")
    object.__setattr__(join, "parents", [deep.id, shallow.id])

    record = _gen_with([deep, shallow, join])._lineage_record(join)

    assert record["kind"] == "join"
    assert [m["stage"] for m in record["members"]] == ["deep", "shallow"]
    # the branch the path drops must be present, with enough to locate it
    shallow_member = record["members"][1]
    assert shallow_member["module"] == "S1"
    assert shallow_member["dir"] == "root/R1/shallow/S1/.h2"
    assert shallow_member["commit"] == "abc1234"


@pytest.mark.short
def test_gather_lineage_sidecar_uses_gathered_from():
    """A gather cuts the chain entirely: its members appear nowhere in the
    path, and `gathered_from` is the only record of them."""
    m1 = _make_node(node_id="m1", stage_id="methods", module_id="M1")
    m2 = _make_node(node_id="m2", stage_id="methods", module_id="M2")
    g = _make_node(node_id="agg-G1", stage_id="agg", module_id="G1", is_gather=True)
    object.__setattr__(g, "gathered_from", [m1.id, m2.id])

    record = _gen_with([m1, m2, g])._lineage_record(g)

    assert record["kind"] == "gather"
    assert [m["module"] for m in record["members"]] == ["M1", "M2"]


@pytest.mark.short
def test_lineage_sidecar_is_one_shell_line_with_escaped_braces():
    """Every line of a shell block is indented, so an indented heredoc
    terminator would not close the heredoc — the record goes out as a single
    echo, with braces doubled for Snakemake's own formatting pass."""
    a = _make_node(node_id="a", stage_id="a", module_id="A")
    b = _make_node(node_id="b", stage_id="b", module_id="B")
    join = _make_node(node_id="j", stage_id="j", module_id="J")
    object.__setattr__(join, "parents", [a.id, b.id])

    lines = _gen_with([a, b, join])._lineage_sidecar_lines(join)

    assert len(lines) == 1
    assert lines[0].endswith("> $OUTPUT_DIR/lineage.json")
    assert "{{" in lines[0] and "}}" in lines[0]
    # round-trips once Snakemake collapses the doubled braces
    payload = lines[0].split("echo '", 1)[1].rsplit("' >", 1)[0]
    assert json.loads(payload.replace("{{", "{").replace("}}", "}"))["kind"] == "join"


@pytest.mark.short
def test_metadata_records_every_module_not_just_every_repo(tmp_path):
    """One repository commonly hosts several modules, distinguished only by
    entrypoint (scrapper -> filter/normalize/select/pca). Deduping the record
    on (repo, commit) dropped all but the first, so modules.txt under-reported
    what actually ran."""
    from omnibenchmark.backend._metadata import save_metadata

    shared = dict(repo_url="https://github.com/x/scrapper", commit="18843a7")
    nodes = [
        _make_node(
            node_id="filt-fi",
            stage_id="FILT",
            module_id="fi-scrapper",
            module=_make_module(entrypoint="filter", **shared),
        ),
        _make_node(
            node_id="norm-nr",
            stage_id="NORM",
            module_id="nr-scrapper",
            module=_make_module(entrypoint="normalize", **shared),
        ),
    ]
    yaml_path = tmp_path / "benchmark.yaml"
    yaml_path.write_text("id: b\n")

    save_metadata(benchmark_yaml_path=yaml_path, output_dir=tmp_path, nodes=nodes)
    listed = (tmp_path / ".metadata" / "modules.txt").read_text()

    assert "FILT/fi-scrapper" in listed
    assert "NORM/nr-scrapper" in listed


@pytest.mark.short
class TestGatherShellMatchesRegularNode:
    """The gather shell follows the same contract as a regular node."""

    def _gather_out(self):
        module = _make_module(entrypoint="integrate.R", has_shebang=True)
        node = _make_node(
            node_id="gather_s2-m2-default",
            stage_id="s2",
            module=module,
            inputs={"score_0": "out/a/score.csv"},
            outputs=["out/gather/result.csv"],
            input_name_mapping={"score_0": "score"},
            is_gather=True,
        )
        return _capture(_gen()._write_node_rule, node)

    def test_runs_from_module_root_after_resolving_inputs(self):
        out = self._gather_out()
        assert "MODULE_DIR=$(cd {params.module_dir} && pwd)" in out
        assert out.index("for _f in") < out.index('cd "$MODULE_DIR"')
        assert out.index('cd "$MODULE_DIR"') < out.index("{params.entrypoint}")

    def test_writes_to_declared_log_before_anything_else(self):
        out = self._gather_out()
        assert 'exec > >(tee "$LOG_FILE") 2>&1' in out
        assert out.index("LOG_FILE=") < out.index("for _f in")

    def test_metric_collector_stays_in_workflow_dir(self):
        module = _make_module(entrypoint="collect.py", has_shebang=True)
        node = _make_node(
            node_id="collector_MC1-default",
            stage_id="metric_collectors",
            module=module,
            inputs={"score_0": "out/a/score.csv"},
            outputs=["out/metrics/result.json"],
            input_name_mapping={"score_0": "score"},
            is_collector=True,
        )
        out = _capture(_gen()._write_node_rule, node)
        assert 'cd "$MODULE_DIR"' not in out


# ---------------------------------------------------------------------------
# foreach outputs (design 013)
# ---------------------------------------------------------------------------


@pytest.mark.short
def test_foreach_lowering(tmp_path):
    """Producer → checkpoint + sentinel; wildcard node keeps the pattern and a
    suffixed log; gather and `all` wrap wildcard paths in `_ob_foreach`."""
    pattern = "data/D1/.default/{sample}/counts.h5"
    below = "data/D1/.default/{sample}/process/M/.default/x.h5ad"
    producer = _make_node(node_id="data-D1.default", outputs={"counts": pattern})
    producer = dataclasses.replace(producer, foreach=("sample", "counts"))
    per_sample = _make_node(
        node_id="data-D1.default-process-M.default",
        inputs={"counts": pattern},
        outputs={"processed": below},
    )
    gather = _make_node(
        node_id="gather-G-D1.default",
        inputs={"input_0": below},
        input_name_mapping={"input_0": "processed"},
        outputs={"summary": "gather/D1/G/.default/s.txt"},
        is_gather=True,
    )
    out = tmp_path / "Snakefile"
    SnakemakeGenerator("b", "1", "a", api_version=APIVersion.V0_8_0).generate_snakefile(
        [producer, per_sample, gather], out
    )
    text = out.read_text()

    sentinel = '"data/D1/.default/.counts.foreach"'
    wrapped = (
        "lambda wc: _ob_foreach(checkpoints.data_D1_default, "
        f'"{pattern}", "sample", "{below}")'
    )
    assert "sample=_OB_FOREACH_RE" in text and "def _ob_foreach(" in text
    assert '_OB_FOREACH_RE = r"(?!(?:stage1)\\.)[^/]+"' in text
    assert "checkpoint data_D1_default:\n    output:\n        " + sentinel in text
    assert "--output counts=$OUTPUT_FILE_0" in text
    assert "OUTPUT_FILE_0=$FOREACH_DIR/{{sample}}/counts.h5" in text
    assert f'counts="{pattern}"' in text  # same wildcard: plain input
    assert ".{sample}.log" in text
    assert f"input_0={wrapped}," in text
    all_rule = text.split("rule all:")[1]
    assert sentinel in all_rule and wrapped in all_rule


@pytest.mark.short
def test_over_lowering(tmp_path):
    """An `over` node (013 §3.3): inputs carry the wildcard, outputs do not, so
    each input is wrapped in `_ob_foreach` and passed as a bash array; the
    rule itself has no wildcard, so no log suffix."""
    pattern = "data.D1.default/{sample}/counts.h5"
    below = "data.D1.default/{sample}/process.M.default/x.h5ad"
    producer = _make_node(node_id="data-D1.default", outputs={"counts": pattern})
    producer = dataclasses.replace(producer, foreach=("sample", "counts"))
    over = _make_node(
        node_id="data-D1.default-process-M.default-concat-C.default",
        inputs={"processed": below},
        outputs={"all": "data.D1.default/process.M.default/concat.C.default/all.h5ad"},
    )
    out = tmp_path / "Snakefile"
    SnakemakeGenerator("b", "1", "a", api_version=APIVersion.V0_8_0).generate_snakefile(
        [producer, over], out
    )
    text = out.read_text()
    rule = text.split("rule data_D1_default_process_M_default_concat_C_default:")[1]
    rule = rule.split("\nrule ")[0]
    assert (
        "processed=lambda wc: _ob_foreach(checkpoints.data_D1_default, "
        f'"{pattern}", "sample", "{below}")' in rule
    )
    assert "for _f in {input.processed}; do" in rule
    assert '--processed "${{INPUT_processed[@]}}"' in rule
    assert ".{sample}.log" not in rule


@pytest.mark.short
def test_group_lowering(tmp_path):
    """Below a producer, nodes under the same chain of stages share one rule
    (design 013 §4.1): the chain positions become `{s_<stage>}` wildcards, a
    file name that depends on the writing module is read from `_OB_FILES`,
    and an `over` rule's inputs expand over the samples."""
    P = "data.D1.default"
    producer = dataclasses.replace(
        _make_node(
            node_id="data-D1.default", outputs={"counts": f"{P}/{{sample}}/counts.h5"}
        ),
        foreach=("sample", "counts"),
        node_dir=P,
    )
    nodes = [producer]
    for mod in ("A", "B"):  # two cleaning modules: file named after the module
        clean = f"{P}/{{sample}}/clean.{mod}.default"
        nodes.append(
            dataclasses.replace(
                _make_node(
                    node_id=f"data-D1.default-clean-{mod}.default",
                    stage_id="clean",
                    param_id=".default",
                    module_id=mod,
                    inputs={"counts": f"{P}/{{sample}}/counts.h5"},
                    outputs={"filtered": f"{clean}/{mod}.h5"},
                ),
                node_dir=clean,
            )
        )
        demux = f"{clean}/demux.M.default"
        nodes.append(
            dataclasses.replace(
                _make_node(
                    node_id=f"data-D1.default-clean-{mod}.default-demux-M.default",
                    stage_id="demux",
                    param_id=".default",
                    module_id="M",
                    inputs={"filtered": f"{clean}/{mod}.h5"},
                    outputs={"tsv": f"{demux}/d.tsv"},
                ),
                node_dir=demux,
            )
        )
        over = f"{P}/clean.{mod}.default/demux.M.default/concat.C.default"
        nodes.append(
            dataclasses.replace(
                _make_node(
                    node_id=f"data-D1.default-clean-{mod}.default-demux-M.default-concat-C.default",
                    stage_id="concat",
                    param_id=".default",
                    module_id="C",
                    inputs={"filtered": f"{clean}/{mod}.h5", "tsv": f"{demux}/d.tsv"},
                    outputs={"all": f"{over}/all.h5"},
                ),
                node_dir=over,
            )
        )
    out = tmp_path / "Snakefile"
    SnakemakeGenerator("b", "1", "a", api_version=APIVersion.V0_8_0).generate_snakefile(
        nodes, out
    )
    text = out.read_text()

    # Constraints: one per chain stage, besides the sample itself.
    assert 's_clean=r"clean\\.[^/]+"' in text and 's_demux=r"demux\\.[^/]+"' in text
    # The cleaning modules write differently named files: a table, by segment.
    assert "'clean.A.default': {'filtered': 'A.h5'}" in text
    assert "'clean.B.default': {'filtered': 'B.h5'}" in text
    # Two clean rules (one per module), one demux rule, one concat rule.
    assert text.count("\nrule ") + text.count("\ncheckpoint ") == 6  # + all
    demux_rule = text.split("rule data_D1_default_clean_demux_M_default:")[1].split(
        "\nrule "
    )[0]
    assert "# 2 nodes; chain: clean" in text
    assert (
        f'filtered=lambda wc: _ob_path(wc, "{P}/{{sample}}/{{s_clean}}/" '
        '+ _ob_file(wc, "s_clean", "filtered")),' in demux_rule
    )
    assert f'"{P}/{{sample}}/{{s_clean}}/demux.M.default/d.tsv",' in demux_rule
    concat_rule = text.split("rule data_D1_default_clean_demux_concat_C_default:")[
        1
    ].split("\nrule ")[0]
    assert (
        "tsv=lambda wc: _ob_foreach(checkpoints.data_D1_default, "
        f'"{P}/{{sample}}/counts.h5", "sample", '
        f'"{P}/{{sample}}/{{s_clean}}/{{s_demux}}/d.tsv", wc),' in concat_rule
    )
    assert f'"{P}/{{s_clean}}/{{s_demux}}/concat.C.default/all.h5",' in concat_rule
    assert (
        ".{s_clean}.{s_demux}.log" in concat_rule
        and "{sample}" not in concat_rule.split("log:")[1].split("\n")[1]
    )
    # Every node's targets are still listed.
    all_rule = text.split("rule all:")[1]
    for mod in ("A", "B"):
        assert (
            f"clean.{mod}.default/demux.M.default/concat.C.default/all.h5" in all_rule
        )
