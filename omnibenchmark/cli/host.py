"""`ob host`: the fingerprint of this machine, as a run records it (design 018)."""

import json

import click

from omnibenchmark.host_report import (
    host_cpu_class,
    parse_allocation,
    parse_storage,
    parse_witness,
    read_witness,
)


@click.command(name="host")
@click.option(
    "--out-dir",
    type=click.Path(exists=True, file_okay=False),
    default=".",
    help="The directory whose storage is described (default: here).",
)
def host(out_dir):
    """Print this machine's host fingerprint, its class, and what a job
    writing into --out-dir would record about its allocation and storage."""
    text = read_witness(out_dir)
    fingerprint = parse_witness(text)
    if fingerprint is None:
        raise click.ClickException("Could not read this host.")
    report = {
        "fingerprint": fingerprint,
        "cpu_class": host_cpu_class(fingerprint),
        "allocation": parse_allocation(text),
        "storage": parse_storage(text),
    }
    click.echo(json.dumps(report, indent=1))
