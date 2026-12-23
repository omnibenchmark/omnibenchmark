"""`ob host`: the fingerprint of this machine, as a run records it (design 018)."""

import json

import click

from omnibenchmark.host_report import host_class, host_fingerprint


@click.command(name="host")
def host():
    """Print this machine's host fingerprint and its class."""
    fingerprint = host_fingerprint()
    if fingerprint is None:
        raise click.ClickException("Could not read this host.")
    click.echo(json.dumps({**fingerprint, "class": host_class(fingerprint)}, indent=1))
