"""The ids of a plan and their places (`ob describe plan --symbols`)."""

import pytest
import yaml

from omnibenchmark.model.symbols import KINDS, SYMBOLS_VERSION, plan_symbols

PLAN = """\
id: t
software_environments:
  host: {description: the host}
  "r-env": {conda: envs/r.yml}
validators: {env: host}
stages:
  - id: data
    name: Data
    provides: [kind]
    modules:
      - id: d
        software_environment: host
        provides: {kind: small}
        repository: {url: https://example.org/r, commit: abc}
    outputs:
      - {id: counts, path: "{part}/{module.id}.json", foreach: part}
      - {id: "meta", path: meta.json}
  - id: methods
    inputs: [counts, meta]
    over: part
    modules:
      - {id: m, name: "😀", exclude: [d], requires: {kind: small}}
    outputs:
      - {id: result, path: result.json}
  - id: all
    gather: {from: [result, nope], group_by: data}
    modules:
      - {id: g}
"""


def _cut(text, entry):
    """The text that the range of ``entry`` covers."""
    where = entry["range"]
    assert where["end_line"] == where["line"]
    line = text.splitlines()[where["line"] - 1]
    return line[where["column"] - 1 : where["end_column"] - 1]


def _named(entries):
    return [(entry["kind"], entry["id"]) for entry in entries]


@pytest.fixture(scope="module")
def found():
    return plan_symbols(PLAN)


@pytest.mark.short
def test_lists_what_the_plan_declares_in_the_order_of_the_text(found):
    assert found["version"] == SYMBOLS_VERSION
    assert _named(found["symbols"]) == [
        ("environment", "host"),
        ("environment", "r-env"),
        ("stage", "data"),
        ("label", "kind"),
        ("module", "d"),
        ("output", "counts"),
        ("capture", "part"),
        ("output", "meta"),
        ("stage", "methods"),
        ("module", "m"),
        ("output", "result"),
        ("stage", "all"),
        ("module", "g"),
    ]


@pytest.mark.short
def test_lists_where_the_plan_names_an_id_declared_or_not(found):
    assert _named(found["references"]) == [
        ("environment", "host"),
        ("environment", "host"),
        ("label", "kind"),
        ("output", "counts"),
        ("output", "meta"),
        ("capture", "part"),
        ("module", "d"),
        ("label", "kind"),
        ("output", "result"),
        ("output", "nope"),
        ("stage", "data"),
    ]


@pytest.mark.short
def test_a_range_covers_the_id_alone(found):
    """Without quotes, and counted in characters: `d` follows an emoji."""
    for entry in found["symbols"] + found["references"]:
        assert _cut(PLAN, entry) == entry["id"], entry
        assert entry["kind"] in KINDS


@pytest.mark.short
def test_a_symbol_says_where_it_belongs_and_what_it_is(found):
    by_name = {(s["kind"], s["id"]): s for s in found["symbols"]}

    def about(kind, name):
        symbol = by_name[kind, name]
        return symbol["container"], symbol["detail"], symbol["path"]

    assert about("environment", "host") == (
        None,
        "the host",
        "software_environments.host",
    )
    assert about("environment", "r-env")[1] == "envs/r.yml"
    assert about("stage", "data") == (None, "Data", "stages[0].id")
    assert about("module", "d") == (
        "data",
        "https://example.org/r",
        "stages[0].modules[0].id",
    )
    assert about("module", "m")[1] == "😀"
    assert about("output", "counts")[:2] == ("data", "{part}/{module.id}.json")
    assert about("capture", "part")[0] == "data"
    assert about("label", "kind") == ("data", None, "stages[0].provides[0]")


@pytest.mark.short
@pytest.mark.parametrize(
    "text, symbols, references",
    [
        # Environments as a list, inputs as `entries`, a gather as a list.
        (
            "software_environments:\n  - {id: env, conda: e.yml}\n"
            "stages:\n  - id: s\n    inputs: [{entries: [a, b]}]\n"
            "    gather: [{from: a, group_by: s}]\n",
            [("environment", "env"), ("stage", "s")],
            [("output", "a"), ("output", "b"), ("output", "a"), ("stage", "s")],
        ),
        # A number where an id goes is read as the plan writes it.
        ("stages:\n  - id: 1\n    inputs: [2]\n", [("stage", "1")], [("output", "2")]),
    ],
)
def test_reads_the_other_shapes_a_plan_may_have(text, symbols, references):
    found = plan_symbols(text)
    assert _named(found["symbols"]) == symbols
    assert _named(found["references"]) == references


@pytest.mark.short
@pytest.mark.parametrize(
    "text",
    [
        "",
        "a: 1\n",
        "- not a mapping\n",
        "stages: nope\nsoftware_environments: 3\n",
        "stages:\n  - nope\n  - {id: [a], modules: {x: 1}, outputs: [1, [2]], inputs: x}\n",
        "stages:\n  - {id: , inputs: [~, {entries: x}], gather: {from: {a: 1}}}\n",
        "stages:\n  - modules: [{id: m, exclude: x, requires: [a], provides: 1}]\n",
    ],
)
def test_a_plan_that_is_half_written_is_no_error(text):
    """An editor asks while the plan is being typed."""
    found = plan_symbols(text)
    for entry in found["symbols"] + found["references"]:
        assert entry["id"] and entry["range"]


@pytest.mark.short
def test_text_that_is_not_yaml_is_an_error():
    with pytest.raises(yaml.YAMLError):
        plan_symbols("stages: [")


def _ids(entries):
    return [(entry["kind"], entry["id"], entry["range"]["line"]) for entry in entries]


@pytest.mark.short
def test_an_id_is_the_text_of_the_plan_not_what_yaml_makes_of_it():
    found = plan_symbols(
        "stages:\n"
        "  - id: 0x10\n"
        "    inputs: [yes, 010]\n"
        "    outputs:\n"
        "      - {id: no, path: p}\n"
    )
    assert _ids(found["symbols"]) == [("stage", "0x10", 2), ("output", "no", 5)]
    assert _ids(found["references"]) == [("output", "yes", 3), ("output", "010", 3)]


@pytest.mark.short
def test_an_anchor_or_a_tag_is_not_part_of_the_range_and_an_alias_is_left_out():
    text = (
        "stages:\n"
        "  - id: !!str s\n"
        "    modules:\n"
        "      - {id: m, software_environment: &e host}\n"
        "      - {id: n, software_environment: *e}\n"
    )
    found = plan_symbols(text)
    lines = text.splitlines()
    for entry in found["symbols"] + found["references"]:
        at = entry["range"]
        assert (
            lines[at["line"] - 1][at["column"] - 1 : at["end_column"] - 1]
            == (entry["id"])
        )
    # The alias on line 5 is the scalar of line 4: it has no place of its own.
    assert _ids(found["references"]) == [("environment", "host", 4)]


@pytest.mark.short
def test_lists_the_ids_of_metric_collectors():
    found = plan_symbols(
        "metric_collectors:\n"
        "  - id: mc\n"
        "    software_environment: host\n"
        "    inputs: [counts]\n"
        "    outputs:\n"
        "      - {id: report, path: report.html}\n"
    )
    assert _ids(found["symbols"]) == [("output", "report", 6)]
    assert _ids(found["references"]) == [
        ("environment", "host", 3),
        ("output", "counts", 4),
    ]


@pytest.mark.short
def test_a_key_that_yaml_reads_as_a_value_is_still_the_id_the_plan_writes():
    found = plan_symbols(
        "software_environments:\n"
        "  1: {conda: one.yml}\n"
        "  yes: {conda: yes.yml}\n"
        "  0x10: {conda: hex.yml}\n"
        "stages:\n"
        "  - id: 0x10\n"
        "    modules:\n"
        "      - {id: m, requires: {on: a, 0x1: b}}\n"
    )
    environments = [s for s in found["symbols"] if s["kind"] == "environment"]
    assert [(s["id"], s["detail"]) for s in environments] == [
        ("1", "one.yml"),
        ("yes", "yes.yml"),
        ("0x10", "hex.yml"),
    ]
    module = next(s for s in found["symbols"] if s["kind"] == "module")
    assert module["container"] == "0x10"
    assert [r["id"] for r in found["references"]] == ["on", "0x1"]


@pytest.mark.short
def test_an_alias_of_a_mapping_or_of_a_key_is_left_out_too():
    found = plan_symbols(
        "stages:\n"
        "  - id: &k lab\n"
        "    modules:\n"
        "      - {id: m, requires: &r {kind: v}}\n"
        "      - {id: n, requires: *r, provides: *r}\n"
        "      - {id: o, requires: {*k : v}}\n"
    )
    assert _ids(found["references"]) == [("label", "kind", 4)]
    assert ("stage", "lab", 2) in _ids(found["symbols"])


@pytest.mark.short
def test_a_list_where_an_id_is_declared_declares_nothing():
    found = plan_symbols(
        "stages:\n  - id: s\n    provides: [kind]\n    modules:\n      - {id: [x, y]}\n"
    )
    assert _ids(found["symbols"]) == [("stage", "s", 2), ("label", "kind", 3)]
