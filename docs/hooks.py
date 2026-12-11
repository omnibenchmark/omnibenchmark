"""MkDocs hooks: publish the JSON schema of benchmark plans with the site.

The schema is what `ob schema` prints: it describes any plan file
(`benchmark.yaml`) that the omnibenchmark version the docs are built from can
read, for editors to complete and check a plan as you type. It is not the
schema of one particular plan.
"""

from pathlib import Path

from omnibenchmark.cli.schema import schema_document

#: Served at <site>/schema/plan.schema.json.
SCHEMA_PATH = Path("schema") / "plan.schema.json"


def on_post_build(config, **kwargs):
    """Write the schema to the built site."""
    target = Path(config["site_dir"]) / SCHEMA_PATH
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(schema_document() + "\n")
