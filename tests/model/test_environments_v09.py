"""api 0.9.0 software environments: structured backends and an included file.

software_environments:            # inline ...
  py:
    - {type: conda, uri: envs/py.yaml}
    - {type: apptainer, uri: oras://registry/py.sif}

software_environments: environments.yaml   # ... or a path to that mapping
"""

import textwrap
from pathlib import Path

import pytest
import yaml

from omnibenchmark.model import Benchmark
from omnibenchmark.model.benchmark import inline_software_environments
from omnibenchmark.model.diagnostics import PlanWarning
from omnibenchmark.model.validation import BenchmarkParseError

PY = [
    {"type": "conda", "uri": "envs/py.yaml"},
    {"type": "apptainer", "uri": "oras://registry/py.sif"},
]


def _doc(envs, api="0.9.0", backend="conda"):
    return {
        "id": "b",
        "benchmarker": "me",
        "version": "1.0",
        "api_version": api,
        "software_backend": backend,
        "software_environments": envs,
        "stages": [
            {
                "id": "data",
                "modules": [
                    {
                        "id": "D1",
                        "repository": {
                            "url": "https://example.org/d.git",
                            "commit": "abc1234",
                        },
                    }
                ],
                "outputs": [{"id": "data_counts", "path": "{dataset}.txt"}],
            }
        ],
    }


def _write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(data, sort_keys=False))
    return path


def _env(b, env_id="py"):
    return b.get_software_environments()[env_id]


@pytest.mark.short
class TestStructuredBackends:
    def test_list_maps_onto_backend_fields(self, tmp_path):
        b = Benchmark.from_yaml(_write(tmp_path / "plan.yaml", _doc({"py": PY})))
        env = _env(b)
        assert env.conda == "envs/py.yaml"
        assert env.apptainer == "oras://registry/py.sif"
        assert env.docker is None

    def test_envmodules_and_docker(self, tmp_path):
        envs = {
            "py": [
                {"type": "envmodules", "uri": "Python/3.12"},
                {"type": "docker", "uri": "python:3.12"},
            ]
        }
        env = _env(Benchmark.from_yaml(_write(tmp_path / "p.yaml", _doc(envs))))
        assert env.envmodule == "Python/3.12"
        assert env.docker == "python:3.12"

    def test_works_from_a_yaml_string(self):
        b = Benchmark.from_yaml(yaml.safe_dump(_doc({"py": PY})))
        assert _env(b).conda == "envs/py.yaml"

    @pytest.mark.parametrize(
        "entry, match",
        [
            ({"type": "pip", "uri": "x"}, "unknown backend type 'pip'"),
            ({"type": "host", "uri": "x"}, "unknown backend type 'host'"),
            ({"type": "conda"}, "needs `type` and `uri`"),
            ({"uri": "x"}, "needs `type` and `uri`"),
            ({"type": "conda", "uri": "x", "extra": 1}, "unexpected key"),
            ("conda", "needs `type` and `uri`"),
        ],
    )
    def test_bad_entry(self, entry, match):
        with pytest.raises(BenchmarkParseError, match=match):
            Benchmark.from_yaml(yaml.safe_dump(_doc({"py": [entry]})))

    def test_duplicate_type(self):
        envs = {"py": [PY[0], {"type": "conda", "uri": "envs/other.yaml"}]}
        with pytest.raises(
            BenchmarkParseError, match="'py' lists backend 'conda' twice"
        ):
            Benchmark.from_yaml(yaml.safe_dump(_doc(envs)))

    def test_legacy_mapping_is_deprecated_at_0_9(self):
        envs = {"py": {"description": "x", "conda": "envs/py.yaml"}}
        with pytest.warns(PlanWarning, match=r"deprecated from api_version 0.9.0"):
            b = Benchmark.from_yaml(yaml.safe_dump(_doc(envs)))
        assert _env(b).conda == "envs/py.yaml"

    def test_the_two_forms_do_not_mix(self):
        envs = {"py": PY, "r": {"conda": "envs/r.yaml"}}
        with pytest.raises(BenchmarkParseError, match="mix the two forms"):
            Benchmark.from_yaml(yaml.safe_dump(_doc(envs)))

    def test_list_form_rejected_before_0_9(self):
        with pytest.raises(BenchmarkParseError, match="api_version ≥ 0.9.0"):
            Benchmark.from_yaml(yaml.safe_dump(_doc({"py": PY}, api="0.7.0")))

    def test_legacy_mapping_still_fine_before_0_9(self):
        envs = {"py": {"description": "x", "conda": "envs/py.yaml"}}
        b = Benchmark.from_yaml(yaml.safe_dump(_doc(envs, api="0.7.0")))
        assert _env(b).conda == "envs/py.yaml"

    def test_sole_env_auto_fill_still_applies(self):
        b = Benchmark.from_yaml(yaml.safe_dump(_doc({"py": PY})))
        assert b.stages[0].modules[0].software_environment == "py"


@pytest.mark.short
class TestIncludedFile:
    def test_include_next_to_plan(self, tmp_path):
        _write(tmp_path / "environments.yaml", {"software_environments": {"py": PY}})
        plan = _write(tmp_path / "plan.yaml", _doc("environments.yaml"))
        assert _env(Benchmark.from_yaml(plan)).conda == "envs/py.yaml"

    def test_local_uris_are_relative_to_the_included_file(self, tmp_path):
        _write(
            tmp_path / "shared" / "environments.yaml",
            {"software_environments": {"py": PY}},
        )
        plan = _write(tmp_path / "plan.yaml", _doc("shared/environments.yaml"))
        env = _env(Benchmark.from_yaml(plan))
        assert env.conda == "shared/envs/py.yaml"
        assert env.apptainer == "oras://registry/py.sif"  # URLs untouched

    def test_absolute_uri_untouched(self, tmp_path):
        envs = {"py": [{"type": "conda", "uri": "/opt/envs/py.yaml"}]}
        _write(
            tmp_path / "shared" / "environments.yaml", {"software_environments": envs}
        )
        plan = _write(tmp_path / "plan.yaml", _doc("shared/environments.yaml"))
        assert _env(Benchmark.from_yaml(plan)).conda == "/opt/envs/py.yaml"

    def test_non_path_backends_untouched(self, tmp_path):
        envs = {
            "py": [
                {"type": "envmodules", "uri": "Python/3.12"},
                {"type": "docker", "uri": "python:3.12"},
            ]
        }
        _write(
            tmp_path / "shared" / "environments.yaml", {"software_environments": envs}
        )
        plan = _write(tmp_path / "plan.yaml", _doc("shared/environments.yaml"))
        env = _env(Benchmark.from_yaml(plan))
        assert env.envmodule == "Python/3.12"
        assert env.docker == "python:3.12"

    def test_hash_follows_included_contents(self, tmp_path):
        inc = _write(
            tmp_path / "environments.yaml", {"software_environments": {"py": PY}}
        )
        plan = _write(tmp_path / "plan.yaml", _doc("environments.yaml"))
        before = Benchmark.from_yaml(plan).summary_hash()
        _write(
            inc,
            {
                "software_environments": {
                    "py": [{"type": "conda", "uri": "envs/x.yaml"}]
                }
            },
        )
        assert Benchmark.from_yaml(plan).summary_hash() != before

    def test_hash_same_as_inline(self, tmp_path):
        _write(tmp_path / "environments.yaml", {"software_environments": {"py": PY}})
        included = Benchmark.from_yaml(
            _write(tmp_path / "a.yaml", _doc("environments.yaml"))
        )
        inline = Benchmark.from_yaml(_write(tmp_path / "b.yaml", _doc({"py": PY})))
        assert included.summary_hash() == inline.summary_hash()

    def test_missing_file(self, tmp_path):
        plan = _write(tmp_path / "plan.yaml", _doc("nope.yaml"))
        with pytest.raises(BenchmarkParseError, match="not found"):
            Benchmark.from_yaml(plan)

    @pytest.mark.parametrize("content", ["- py\n", "py:\n  - {type: conda, uri: x}\n"])
    def test_included_file_needs_the_envs_key(self, tmp_path, content):
        (tmp_path / "environments.yaml").write_text(content)
        plan = _write(tmp_path / "plan.yaml", _doc("environments.yaml"))
        with pytest.raises(
            BenchmarkParseError, match="must hold a `software_environments:`"
        ):
            Benchmark.from_yaml(plan)

    def test_included_file_unexpected_key(self, tmp_path):
        _write(
            tmp_path / "environments.yaml",
            {"software_environments": {"py": PY}, "stages": []},
        )
        plan = _write(tmp_path / "plan.yaml", _doc("environments.yaml"))
        with pytest.raises(
            BenchmarkParseError, match=r"unexpected key\(s\) \['stages'\]"
        ):
            Benchmark.from_yaml(plan)

    def test_error_points_into_included_file(self, tmp_path):
        inc = tmp_path / "environments.yaml"
        inc.write_text(
            textwrap.dedent(
                """\
                software_environments:
                  py:
                    - type: conda
                      uri: envs/py.yaml
                    - type: pip
                      uri: x
                """
            )
        )
        plan = _write(tmp_path / "plan.yaml", _doc("environments.yaml"))
        with pytest.raises(BenchmarkParseError) as exc:
            Benchmark.from_yaml(plan)
        assert exc.value.yaml_file == inc
        assert exc.value.line_number == 5

    def test_include_needs_a_plan_file(self):
        with pytest.raises(BenchmarkParseError, match="loaded from a file"):
            Benchmark.from_yaml(yaml.safe_dump(_doc("environments.yaml")))

    def test_include_rejected_before_0_9(self, tmp_path):
        _write(tmp_path / "environments.yaml", {"software_environments": {"py": PY}})
        plan = _write(tmp_path / "plan.yaml", _doc("environments.yaml", api="0.7.0"))
        with pytest.raises(BenchmarkParseError, match="api_version ≥ 0.9.0"):
            Benchmark.from_yaml(plan)


META = {"py": {"name": "Python", "description": "3.12 + numpy"}}


@pytest.mark.short
class TestEnvironmentMetadata:
    def test_inline_metadata(self):
        doc = _doc({"py": PY})
        doc["software_environments_metadata"] = META
        b = Benchmark.from_yaml(yaml.safe_dump(doc))
        meta = b.software_environments_metadata
        assert meta is not None
        assert meta["py"].name == "Python"
        assert meta["py"].description == "3.12 + numpy"

    def test_metadata_in_included_file(self, tmp_path):
        _write(
            tmp_path / "environments.yaml",
            {
                "software_environments": {"py": PY},
                "software_environments_metadata": META,
            },
        )
        b = Benchmark.from_yaml(
            _write(tmp_path / "plan.yaml", _doc("environments.yaml"))
        )
        assert b.software_environments_metadata is not None
        assert b.software_environments_metadata["py"].description == "3.12 + numpy"

    def test_metadata_is_optional(self):
        b = Benchmark.from_yaml(yaml.safe_dump(_doc({"py": PY})))
        assert b.software_environments_metadata is None

    def test_metadata_not_hashed(self):
        plain = Benchmark.from_yaml(yaml.safe_dump(_doc({"py": PY})))
        doc = _doc({"py": PY})
        doc["software_environments_metadata"] = META
        described = Benchmark.from_yaml(yaml.safe_dump(doc))
        assert plain.summary_hash() == described.summary_hash()

    def test_plan_metadata_with_include_rejected(self, tmp_path):
        _write(tmp_path / "environments.yaml", {"software_environments": {"py": PY}})
        doc = _doc("environments.yaml")
        doc["software_environments_metadata"] = META
        with pytest.raises(BenchmarkParseError, match="goes in environments.yaml"):
            Benchmark.from_yaml(_write(tmp_path / "plan.yaml", doc))

    def test_undeclared_env(self):
        doc = _doc({"py": PY})
        doc["software_environments_metadata"] = {"r": {"name": "R"}}
        with pytest.raises(BenchmarkParseError, match="undeclared environment 'r'"):
            Benchmark.from_yaml(yaml.safe_dump(doc))

    @pytest.mark.parametrize("fields", [{"version": "1"}, "Python"])
    def test_bad_fields(self, fields):
        doc = _doc({"py": PY})
        doc["software_environments_metadata"] = {"py": fields}
        with pytest.raises(BenchmarkParseError, match="takes only"):
            Benchmark.from_yaml(yaml.safe_dump(doc))

    def test_rejected_before_0_9(self):
        doc = _doc({"py": {"conda": "envs/py.yaml"}}, api="0.7.0")
        doc["software_environments_metadata"] = META
        with pytest.raises(BenchmarkParseError, match="api_version ≥ 0.9.0"):
            Benchmark.from_yaml(yaml.safe_dump(doc))

    def test_error_line_in_included_file(self, tmp_path):
        inc = tmp_path / "environments.yaml"
        inc.write_text(
            textwrap.dedent(
                """\
                software_environments:
                  py:
                    - {type: conda, uri: envs/py.yaml}
                software_environments_metadata:
                  r:
                    name: R
                """
            )
        )
        plan = _write(tmp_path / "plan.yaml", _doc("environments.yaml"))
        with pytest.raises(BenchmarkParseError) as exc:
            Benchmark.from_yaml(plan)
        assert exc.value.yaml_file == inc
        assert exc.value.line_number == 5  # the `r:` key


@pytest.mark.short
class TestReviewCases:
    """What the first review of #398 found."""

    @pytest.mark.parametrize("uri", [None, "", "  ", 3])
    def test_an_entry_needs_a_uri(self, uri):
        envs = {"py": [{"type": "conda", "uri": uri}]}
        with pytest.raises(BenchmarkParseError, match="has no `uri`"):
            Benchmark.from_yaml(yaml.safe_dump(_doc(envs)))

    def test_unknown_type_suggests_the_close_one(self):
        envs = {"py": [{"type": "condaa", "uri": "envs/py.yaml"}]}
        with pytest.raises(BenchmarkParseError, match="perhaps you meant 'conda'"):
            Benchmark.from_yaml(yaml.safe_dump(_doc(envs)))

    def test_error_is_on_the_line_of_a_flow_entry(self, tmp_path):
        plan = tmp_path / "plan.yaml"
        text = yaml.safe_dump(_doc({}), sort_keys=False).replace(
            "software_environments: {}\n",
            "software_environments:\n  py:\n    - {type: condaa, uri: envs/py.yaml}\n",
        )
        plan.write_text(text)
        with pytest.raises(BenchmarkParseError) as e:
            Benchmark.from_yaml(plan)
        line = text.splitlines().index("    - {type: condaa, uri: envs/py.yaml}") + 1
        assert e.value.line_number == line

    def test_docker_alone_validates(self, tmp_path):
        envs = {"py": [{"type": "docker", "uri": "python:3.12"}]}
        plan = _write(tmp_path / "plan.yaml", _doc(envs, backend="docker"))
        b = Benchmark.from_yaml(plan)
        assert b.execution_context_errors(tmp_path) == []

    def test_docker_backend_needs_a_docker_entry(self, tmp_path):
        plan = _write(tmp_path / "plan.yaml", _doc({"py": PY}, backend="docker"))
        errors = Benchmark.from_yaml(plan).execution_context_errors(tmp_path)
        assert [e.code for e in errors] == ["invalid-environment"]

    def test_an_included_file_does_not_include(self, tmp_path):
        _write(tmp_path / "envs.yaml", {"software_environments": "other.yaml"})
        plan = _write(tmp_path / "plan.yaml", _doc("envs.yaml"))
        with pytest.raises(BenchmarkParseError, match="names another file"):
            Benchmark.from_yaml(plan)

    def test_an_included_file_has_the_list_form(self, tmp_path):
        old = {"software_environments": {"py": {"conda": "envs/py.yaml"}}}
        _write(tmp_path / "envs.yaml", old)
        plan = _write(tmp_path / "plan.yaml", _doc("envs.yaml"))
        with pytest.raises(BenchmarkParseError, match=r"list of \{type, uri\}"):
            Benchmark.from_yaml(plan)

    def test_included_file_outside_the_plan_directory(self, tmp_path):
        _write(tmp_path / "shared" / "envs.yaml", {"software_environments": {"py": PY}})
        plan = _write(tmp_path / "bench" / "plan.yaml", _doc("../shared/envs.yaml"))
        with pytest.raises(BenchmarkParseError, match="outside the plan's directory"):
            Benchmark.from_yaml(plan)

    @pytest.mark.parametrize("where", ["inline", "included"])
    def test_local_uri_outside_the_plan_directory(self, tmp_path, where):
        envs = {"py": [{"type": "conda", "uri": "../../elsewhere/py.yaml"}]}
        if where == "included":
            _write(tmp_path / "shared" / "envs.yaml", {"software_environments": envs})
            envs = "shared/envs.yaml"
        plan = _write(tmp_path / "plan.yaml", _doc(envs))
        with pytest.raises(BenchmarkParseError, match="points outside the plan"):
            Benchmark.from_yaml(plan)


@pytest.mark.short
class TestInlinedPlan:
    def _included(self, tmp_path):
        _write(
            tmp_path / "shared" / "envs.yaml",
            {
                "software_environments": {"py": PY},
                "software_environments_metadata": {"py": {"name": "Python"}},
            },
        )
        return _write(tmp_path / "plan.yaml", _doc("shared/envs.yaml"))

    def test_loads_alone_and_hashes_the_same(self, tmp_path):
        plan = self._included(tmp_path)
        text = inline_software_environments(plan)
        assert text is not None and "shared/envs.yaml" not in text
        alone = tmp_path / "elsewhere" / "plan.yaml"
        alone.parent.mkdir()
        alone.write_text(text)
        original, copy = Benchmark.from_yaml(plan), Benchmark.from_yaml(alone)
        assert copy.summary_hash() == original.summary_hash()
        assert _env(copy).conda == "shared/envs/py.yaml"
        assert copy.software_environments_metadata["py"].name == "Python"

    def test_only_the_including_line_changes(self, tmp_path):
        plan = self._included(tmp_path)
        plan.write_text("# mine\n" + plan.read_text())
        before = plan.read_text().splitlines()
        after = (inline_software_environments(plan) or "").splitlines()
        at = before.index("software_environments: shared/envs.yaml")
        assert after[:at] == before[:at]
        assert after[-(len(before) - at - 1) :] == before[at + 1 :]

    def test_a_plan_without_an_include_is_left_alone(self, tmp_path):
        plan = _write(tmp_path / "plan.yaml", _doc({"py": PY}))
        assert inline_software_environments(plan) is None

    def test_run_record_keeps_a_plan_that_loads(self, tmp_path):
        from omnibenchmark.core.run_record import METADATA_DIR, write_run_record

        plan = self._included(tmp_path)
        b = Benchmark.from_yaml(plan)
        manifest = {
            "run_id": "r",
            "timestamp": "2026-12-11T00:00:00Z",
            "ob_version": "0",
            "benchmark": {
                "id": b.id,
                "version": b.version,
                "summary_hash": b.summary_hash(),
            },
        }
        out = tmp_path / "out"
        write_run_record(out, manifest, plan, [], None)
        (copy,) = (out / METADATA_DIR).glob("benchmark-*.yaml")
        kept = tmp_path / "kept" / "plan.yaml"
        kept.parent.mkdir()
        kept.write_text(copy.read_text())
        assert Benchmark.from_yaml(kept).summary_hash() == b.summary_hash()


@pytest.mark.short
@pytest.mark.filterwarnings("ignore::omnibenchmark.model.diagnostics.PlanWarning")
def test_moving_to_the_list_form_keeps_the_hash():
    """Unless the environment had a name or description: those were hashed."""
    old = {"py": {"conda": "envs/py.yaml", "envmodule": "Py/3"}}
    new = {
        "py": [
            {"type": "conda", "uri": "envs/py.yaml"},
            {"type": "envmodules", "uri": "Py/3"},
        ]
    }
    a, b = (Benchmark.from_yaml(yaml.safe_dump(_doc(e))) for e in (old, new))
    assert a.summary_hash() == b.summary_hash()
    old["py"]["description"] = "x"
    described = Benchmark.from_yaml(yaml.safe_dump(_doc(old)))
    assert described.summary_hash() != a.summary_hash()


@pytest.mark.short
@pytest.mark.parametrize("compression", ["gzip", 0])
def test_archived_plan_has_the_environments_inline(tmp_path, monkeypatch, compression):
    import tarfile
    import zipfile
    from unittest.mock import Mock

    from omnibenchmark.archive.archive import archive_benchmark

    plan = TestInlinedPlan()._included(tmp_path)
    monkeypatch.chdir(tmp_path)
    benchmark = Mock()
    benchmark.get_benchmark_name.return_value = "b"
    benchmark.get_benchmark_version.return_value = "1.0"
    benchmark.get_definition_file.return_value = Path("plan.yaml")
    (archive,) = archive_benchmark(
        benchmark,
        outdir=tmp_path,
        config=True,
        code=False,
        software=False,
        results=False,
        compression=compression,
    )
    if compression == "gzip":
        with tarfile.open(archive) as tar:
            member = tar.extractfile("b_1.0/plan.yaml")
            assert member is not None
            text = member.read().decode()
    else:
        with zipfile.ZipFile(archive) as z:
            text = z.read("b_1.0/plan.yaml").decode()
    assert text == inline_software_environments(plan)
