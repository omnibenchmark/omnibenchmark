import pytest
from click.testing import CliRunner

from omnibenchmark.cli.config import config


@pytest.mark.short
def test_local_and_user_config_are_separate(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    runner = CliRunner()
    assert runner.invoke(config, ["--local", "snapshots.path", "store"]).exit_code == 0
    assert "path = store" in (tmp_path / ".ob" / "config").read_text()
    assert (tmp_path / ".ob" / ".gitignore").read_text() == "*\n"
    local = runner.invoke(config, ["--local", "snapshots.path"])
    assert local.output.strip() == "store"
    # Without --local the user's config is read, and it is still there.
    result = runner.invoke(config, ["--list"])
    assert result.exit_code == 0, result.output
