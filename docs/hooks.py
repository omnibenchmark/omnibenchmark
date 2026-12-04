"""MkDocs hooks: publish the JSON schema of the plan with the site."""

from pathlib import Path

from omnibenchmark.cli.schema import schema_document

#: Served at <site>/schema/plan.schema.json.
SCHEMA_PATH = Path("schema") / "plan.schema.json"


def on_post_build(config, **kwargs):
    """Write the schema of the omnibenchmark version the docs are built from."""
    target = Path(config["site_dir"]) / SCHEMA_PATH
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(schema_document() + "\n")
