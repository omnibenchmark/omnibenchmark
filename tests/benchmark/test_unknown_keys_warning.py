from pathlib import Path

import pytest

from omnibenchmark.core import BenchmarkExecution
from omnibenchmark.model.diagnostics import PlanWarning

PLAN = (Path(__file__).parent / "../data/Benchmark_001.yaml").resolve()


@pytest.mark.short
def test_unknown_key_warns_with_its_line(tmp_path):
    text = PLAN.read_text()
    assert "\nstages:\n" in text
    plan = tmp_path / PLAN.name
    plan.write_text(
        text.replace("\nstages:\n", "\nx-note: mine\ninptus: []\nstages:\n")
    )
    for env in (PLAN.parent / "envs").glob("*"):
        (tmp_path / "envs").mkdir(exist_ok=True)
        (tmp_path / "envs" / env.name).write_bytes(env.read_bytes())

    with pytest.warns(PlanWarning) as caught:
        BenchmarkExecution(plan)

    [finding] = [w.message.args[0] for w in caught if w.category is PlanWarning]
    assert "Unknown key 'inptus'" in finding
    assert finding.span.line == text[: text.index("\nstages:\n")].count("\n") + 3
