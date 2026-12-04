"""MkDocs hooks: publish the JSON schema of the plan with the site."""

import json
from pathlib import Path

from omnibenchmark.model.schema import plan_json_schema

#: Served at <site>/schema/plan.schema.json.
SCHEMA_PATH = Path("schema") / "plan.schema.json"


def on_post_build(config, **kwargs):
    """Write the schema of the omnibenchmark version the docs are built from."""
    target = Path(config["site_dir"]) / SCHEMA_PATH
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(plan_json_schema(), indent=2) + "\n")
