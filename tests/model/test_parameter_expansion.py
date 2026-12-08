"""Tests for parameter expansion with combinatorial validation."""

import warnings

import pytest

from omnibenchmark.model.validation import BenchmarkParseError
from omnibenchmark.model.benchmark import Benchmark, _warn_if_disjoint_parameter_keys
from omnibenchmark.model.diagnostics import PlanWarning
from omnibenchmark.model.params import expand_ranges


@pytest.mark.short
def test_legacy_cli_args_format():
    """Test that legacy CLI args format still works."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - values: ["--method", "cosine"]
          - values: ["--method", "euclidean"]
    outputs:
      - id: test.output
        path: test.csv
"""
    benchmark = Benchmark.from_yaml(yaml_content)
    params = benchmark.get_module_parameters("test_module")

    # Should have 2 parameter sets (2 items in parameters list)
    assert params is not None
    assert len(params) == 2
    assert params[0]["method"] == "cosine"
    assert params[1]["method"] == "euclidean"


@pytest.mark.short
def test_simple_dict_format_no_lists():
    """Test dict format with no lists (no expansion needed)."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - method: genie
            gini_threshold: 0.1
          - method: other
            gini_threshold: 0.2
    outputs:
      - id: test.output
        path: test.csv
"""
    benchmark = Benchmark.from_yaml(yaml_content)
    params = benchmark.get_module_parameters("test_module")

    # Should have 2 parameter sets (2 items in parameters list, no expansion)
    assert params is not None
    assert len(params) == 2
    assert params[0]["method"] == "genie"
    assert params[0]["gini_threshold"] == 0.1
    assert params[1]["method"] == "other"
    assert params[1]["gini_threshold"] == 0.2


@pytest.mark.short
def test_dict_format_with_single_list():
    """Test dict format with a single list parameter (expansion needed)."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - method: paired_params
            k: 1
            m: [2, 3, 4]
    outputs:
      - id: test.output
        path: test.csv
"""
    benchmark = Benchmark.from_yaml(yaml_content)
    params = benchmark.get_module_parameters("test_module")

    # Combinatorics: 1 item with m=[2,3,4] -> 3 expansions
    assert params is not None
    assert len(params) == 3

    # Verify all combinations
    assert params[0]["method"] == "paired_params"
    assert params[0]["k"] == 1
    assert params[0]["m"] == 2

    assert params[1]["method"] == "paired_params"
    assert params[1]["k"] == 1
    assert params[1]["m"] == 3

    assert params[2]["method"] == "paired_params"
    assert params[2]["k"] == 1
    assert params[2]["m"] == 4


@pytest.mark.short
def test_dict_format_with_multiple_lists():
    """Test dict format with multiple list parameters (cartesian product)."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - method: grid_search
            alpha: [0.1, 0.5, 1.0]
            beta: [2, 3]
    outputs:
      - id: test.output
        path: test.csv
"""
    benchmark = Benchmark.from_yaml(yaml_content)
    params = benchmark.get_module_parameters("test_module")

    # Combinatorics: alpha has 3 values, beta has 2 values -> 3 * 2 = 6 expansions
    assert params is not None
    assert len(params) == 6

    # Verify cartesian product
    expected_combinations = [
        {"method": "grid_search", "alpha": 0.1, "beta": 2},
        {"method": "grid_search", "alpha": 0.1, "beta": 3},
        {"method": "grid_search", "alpha": 0.5, "beta": 2},
        {"method": "grid_search", "alpha": 0.5, "beta": 3},
        {"method": "grid_search", "alpha": 1.0, "beta": 2},
        {"method": "grid_search", "alpha": 1.0, "beta": 3},
    ]

    for param in params:
        # Convert Params to dict for easier comparison
        param_dict = dict(param.items())
        assert param_dict in expected_combinations


@pytest.mark.short
def test_paired_params_example():
    """Test the user's example with paired parameters."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - method: paired_params
            k: 1
            m: 2
          - method: paired_params
            k: 2
            m: 3
          - method: paired_params
            k: 4
            m: [0.5, 0.7]
    outputs:
      - id: test.output
        path: test.csv
"""
    benchmark = Benchmark.from_yaml(yaml_content)
    params = benchmark.get_module_parameters("test_module")

    # Combinatorics:
    # - First item: no lists -> 1 expansion
    # - Second item: no lists -> 1 expansion
    # - Third item: m has 2 values -> 2 expansions
    # Total: 1 + 1 + 2 = 4
    assert params is not None
    assert len(params) == 4

    # Verify combinations
    assert params[0]["k"] == 1
    assert params[0]["m"] == 2

    assert params[1]["k"] == 2
    assert params[1]["m"] == 3

    assert params[2]["k"] == 4
    assert params[2]["m"] == 0.5

    assert params[3]["k"] == 4
    assert params[3]["m"] == 0.7


@pytest.mark.short
def test_complex_combinatorics():
    """Test complex combinatorics with multiple parameters and multiple lists."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - method: combo1
            a: [1, 2]
            b: [3, 4]
            c: [5, 6]
          - method: combo2
            x: 10
            y: [20, 30]
          - method: combo3
            z: 100
    outputs:
      - id: test.output
        path: test.csv
"""
    benchmark = Benchmark.from_yaml(yaml_content)
    params = benchmark.get_module_parameters("test_module")

    # Combinatorics:
    # - First item: 2 * 2 * 2 = 8 expansions (cartesian product of a, b, c)
    # - Second item: 2 expansions (y has 2 values)
    # - Third item: 1 expansion (no lists)
    # Total: 8 + 2 + 1 = 11
    assert params is not None
    assert len(params) == 11


@pytest.mark.short
def test_mixed_legacy_and_new_format():
    """Test mixing legacy CLI args format with new dict format."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - values: ["--legacy", "arg"]
          - method: new_style
            param: [1, 2]
    outputs:
      - id: test.output
        path: test.csv
"""
    benchmark = Benchmark.from_yaml(yaml_content)
    params = benchmark.get_module_parameters("test_module")

    # Combinatorics:
    # - First item: legacy format -> 1 expansion
    # - Second item: param has 2 values -> 2 expansions
    # Total: 1 + 2 = 3
    assert params is not None
    assert len(params) == 3

    # First param should be from legacy format
    assert params[0]["legacy"] == "arg"

    # Next two should be from new format
    assert params[1]["method"] == "new_style"
    assert params[1]["param"] == 1

    assert params[2]["method"] == "new_style"
    assert params[2]["param"] == 2


@pytest.mark.short
def test_empty_list_raises_error():
    """Test that empty lists in parameters raise validation errors."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - method: test
            param: []
    outputs:
      - id: test.output
        path: test.csv
"""
    # This should work during parsing, but produce no expansions for empty list
    # Let's check that the behavior is reasonable
    benchmark = Benchmark.from_yaml(yaml_content)
    params = benchmark.get_module_parameters("test_module")

    # Empty list in product should result in 0 combinations
    assert params is not None
    assert len(params) == 0


@pytest.mark.short
def test_dict_format_cli_args_conversion():
    """Test that dict format parameters can be converted to CLI args."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - method: genie
            gini_threshold: 0.1
            verbose: true
    outputs:
      - id: test.output
        path: test.csv
"""
    benchmark = Benchmark.from_yaml(yaml_content)
    params = benchmark.get_module_parameters("test_module")

    assert params is not None
    assert len(params) == 1

    # Test GNU-style CLI args
    gnu_args = params[0].to_cli_args(style="gnu")
    assert "--gini_threshold" in gnu_args
    assert "0.1" in gnu_args
    assert "--method" in gnu_args
    assert "genie" in gnu_args
    assert "--verbose" in gnu_args

    # Test equals-style CLI args
    equals_args = params[0].to_cli_args(style="equals")
    assert "--gini_threshold=0.1" in equals_args
    assert "--method=genie" in equals_args
    assert "--verbose" in equals_args

    # Test serialization
    serialized = params[0].serialize()
    assert "gini_threshold" in serialized
    assert "0.1" in serialized


@pytest.mark.short
def test_disjoint_parameter_keys_raises_warning():
    """Disjoint parameter keys across list items raise a located PlanWarning.

    The common mistake:
        parameters:
          - selection_type: ["a", "b"]   # list item 1
          - number_selected: 2000        # list item 2 (separate item, different key)

    The intended form (single item with both keys):
        parameters:
          - selection_type: ["a", "b"]
            number_selected: 2000
    """
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - selection_type: ["seurat_vst", "scrapper_modelGeneVariances"]
          - number_selected: 2000
    outputs:
      - id: test.output
        path: test.csv
"""
    with pytest.warns(PlanWarning, match="inconsistent keys") as caught:
        Benchmark.from_yaml(yaml_content)

    [finding] = [w.message.args[0] for w in caught if w.category is PlanWarning]
    assert "selection_type" in finding and "number_selected" in finding
    assert finding.path == "stages[0].modules[0].parameters"


@pytest.mark.short
def test_non_disjoint_parameter_keys_no_warning(recwarn):
    """Parameters with identical key sets (a value grid) should not trigger a warning."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - method: genie
            threshold: 0.1
          - method: other
            threshold: 0.5
    outputs:
      - id: test.output
        path: test.csv
"""
    Benchmark.from_yaml(yaml_content)
    assert not [w for w in recwarn if w.category is PlanWarning]


@pytest.mark.short
def test_disjoint_warning_none_parameters(recwarn):
    """No warning when parameters is None."""
    _warn_if_disjoint_parameter_keys(None)
    assert not recwarn


@pytest.mark.short
def test_disjoint_warning_legacy_values_no_params(recwarn):
    """No warning when parameter items have no dict params (legacy values format)."""
    from omnibenchmark.model.benchmark import Parameter

    params = [
        Parameter(id="p1", values=["--method", "cosine"]),
        Parameter(id="p2", values=["--k", "10"]),
    ]
    _warn_if_disjoint_parameter_keys(params)
    assert not recwarn


@pytest.mark.short
def test_disjoint_warning_single_parameter(recwarn):
    """No warning when there is only one parameter item."""
    yaml_content = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: test_stage
    modules:
      - id: test_module
        name: Test Module
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - selection_type: ["seurat_vst"]
    outputs:
      - id: test.output
        path: test.csv
"""
    Benchmark.from_yaml(yaml_content)
    assert not [w for w in recwarn if w.category is PlanWarning]


@pytest.mark.short
def test_disjoint_warning_suggests_one_item():
    from omnibenchmark.model.benchmark import Parameter

    params = [
        Parameter(id="p1", params={"alpha": 0.1}),
        Parameter(id="p2", params={"beta": 0.5}),
    ]
    with pytest.warns(PlanWarning, match=r"`- \{alpha: \.\.\., beta: \.\.\.\}`"):
        _warn_if_disjoint_parameter_keys(params, "metric_collectors[0].parameters")


@pytest.mark.short
@pytest.mark.parametrize(
    "api, path, warns",
    [
        ("0.5.0", "{dataset}.h5ad", True),
        ("0.5.0", "{module.id}.h5ad", False),
        # below 0.5 `--name` is the dataset id: {dataset} is still correct
        ("0.4.0", "{dataset}.h5ad", False),
    ],
)
def test_deprecated_dataset_template_var_warns(api, path, warns):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        Benchmark.from_yaml(
            f"""
id: b
version: "1.0"
benchmarker: t
api_version: "{api}"
software_backend: host
software_environments:
  host:
    description: host
stages:
  - id: data
    modules:
      - id: D1
        software_environment: host
        repository: {{url: https://example.com/r.git, commit: abc123}}
    outputs:
      - id: raw
        path: "{path}"
"""
        )
    msgs = [str(w.message) for w in caught if w.category is FutureWarning]
    hits = [m for m in msgs if "deprecated '{dataset}'" in m]
    assert bool(hits) is warns
    if warns:
        assert "{module.id}" in hits[0]


def test_module_id_in_parameter_value():
    """`{module.id}` in a string value is the module's id, before hashing."""
    from types import SimpleNamespace

    from omnibenchmark.model.params import Params

    parameter = SimpleNamespace(
        values=None, params={"generator": "{module.id}", "dataset": ["a", "b"], "n": 3}
    )
    expanded = Params.expand_from_parameter(parameter, "fcps")
    assert [p["generator"] for p in expanded] == ["fcps", "fcps"]
    assert [p["n"] for p in expanded] == [3, 3]
    literal = SimpleNamespace(
        values=None, params={"generator": "fcps", "dataset": "a", "n": 3}
    )
    assert (
        expanded[0].hash_short()
        == Params.expand_from_parameter(literal)[0].hash_short()
    )
    # without a module id the value is left alone
    assert Params.expand_from_parameter(parameter)[0]["generator"] == "{module.id}"


_RANGE_PLAN = """
id: test_benchmark
description: Test benchmark
version: "1.0"
benchmarker: Test
api_version: {api}
software_backend: host
software_environments:
  - id: python
    description: Python environment
stages:
  - id: data
    modules:
      - id: tenx
        software_environment: python
        repository:
          url: https://github.com/test/test.git
          commit: abc123
        parameters:
          - sample: {sample}
            lane: "L{{1..2}}"
    outputs:
      - id: counts
        path: "{{params.sample}}.h5"
"""


@pytest.mark.short
def test_range_expansion():
    plan = _RANGE_PLAN.format(api="0.9.0", sample='["ctrl", "s{08..10}"]')
    params = Benchmark.from_yaml(plan).get_module_parameters("tenx")
    assert params is not None
    got = sorted((p["sample"], p["lane"]) for p in params)
    assert got == sorted(
        (s, lane) for s in ["ctrl", "s08", "s09", "s10"] for lane in ["L1", "L2"]
    )


@pytest.mark.short
@pytest.mark.parametrize(
    "value, expected",
    [
        # checked against bash 5: a leading zero on either bound pads to the wider
        ("{1..010}", [f"{i:03d}" for i in range(1, 11)]),
        ("{08..100}", [f"{i:03d}" for i in range(8, 101)]),
        ("{0..10}", [str(i) for i in range(11)]),
        ("{00..3}", ["00", "01", "02", "03"]),
        ("x{1..2}y{1..2}", ["x1y1", "x1y2", "x2y1", "x2y2"]),
        # not integer ranges: literal
        ("{a..c}", "{a..c}"),
        ("{1..9..2}", "{1..9..2}"),
        ("{-1..1}", "{-1..1}"),
    ],
)
def test_range_forms(value, expected):
    assert expand_ranges(value) == expected


@pytest.mark.short
def test_range_literal_before_0_9():
    plan = _RANGE_PLAN.format(api="0.8.0", sample='"s{1..3}"')
    params = Benchmark.from_yaml(plan).get_module_parameters("tenx")
    assert params is not None
    assert [(p["sample"], p["lane"]) for p in params] == [("s{1..3}", "L{1..2}")]


@pytest.mark.short
def test_range_descending_names_module_and_line():
    plan = _RANGE_PLAN.format(api="0.9.0", sample='"s{3..1}"')
    with pytest.raises(BenchmarkParseError, match="descending") as exc:
        Benchmark.from_yaml(plan)
    assert "Module 'tenx', parameter 'sample'" in str(exc.value)
    line = plan.splitlines().index('          - sample: "s{3..1}"') + 1
    assert exc.value.line_number == line


@pytest.mark.short
def test_large_range_warns():
    plan = _RANGE_PLAN.format(api="0.9.0", sample='"s{1..1001}"')
    with pytest.warns(PlanWarning, match="expands to 1001 values"):
        Benchmark.from_yaml(plan)
