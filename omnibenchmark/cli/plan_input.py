"""The plan a command reads: a file, or stdin under the name of one."""

import sys
from pathlib import Path
from typing import Optional, Tuple

import click


def plan_input(
    benchmark: Optional[str], stdin_filename: Optional[str]
) -> Tuple[str, Optional[bytes]]:
    """The name of the plan, and its content if it comes from stdin.

    With ``stdin_filename`` the plan is read from stdin, e.g. an unsaved
    editor buffer, and goes by that name, which need not exist. Else
    ``benchmark`` must be a file, and the caller reads it.
    """
    if stdin_filename:
        if benchmark not in (None, "-"):
            raise click.UsageError("Give BENCHMARK or --stdin-filename, not both.")
        return stdin_filename, sys.stdin.buffer.read()
    if benchmark is None:
        raise click.UsageError("Missing argument 'BENCHMARK'.")
    if not Path(benchmark).exists():
        raise click.BadParameter(
            f"Path '{benchmark}' does not exist.", param_hint="'BENCHMARK'"
        )
    return benchmark, None
