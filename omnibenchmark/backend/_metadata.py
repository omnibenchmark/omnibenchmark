"""
Benchmark metadata persistence.

Writes human-readable metadata files alongside the generated Snakefile so
that the output directory is self-documenting without requiring omnibenchmark
to be installed.
"""

import shutil
from datetime import datetime
from pathlib import Path
from typing import List

from omnibenchmark.model.resolved import ResolvedNode


def save_metadata(
    benchmark_yaml_path: Path,
    output_dir: Path,
    nodes: List[ResolvedNode],
):
    """
    Save benchmark metadata to the output directory.

    Creates:
    - out/.metadata/benchmark.yaml  (copy of the original benchmark YAML)
    - out/.metadata/modules.txt     (unique modules with URLs and commits)
    """
    metadata_dir = output_dir / ".metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)

    shutil.copy(benchmark_yaml_path, metadata_dir / "benchmark.yaml")

    with open(metadata_dir / "modules.txt", "w") as f:
        f.write("# Modules used in this benchmark\n")
        f.write(f"# Generated: {datetime.now()}\n")
        f.write("#\n")
        f.write("# Format: stage/module - repository@commit\n")
        f.write("#\n\n")

        # Key on the benchmark-level identity, not (repo, commit): one
        # repository commonly hosts several modules, told apart by entrypoint
        # (scrapper -> filter/normalize/select/pca). Deduping on the repo
        # dropped every module after the first from the record.
        seen_modules: set = set()
        for node in nodes:
            module_key = (node.stage_id, node.module_id)
            if module_key not in seen_modules:
                seen_modules.add(module_key)
                f.write(f"{node.stage_id}/{node.module_id}:\n")
                f.write(f"  Repository: {node.module.repository_url}\n")
                f.write(f"  Commit: {node.module.commit}\n")
                f.write(f"  Module dir: {node.module.module_dir}\n")
                launcher = node.module.launcher
                command = f"{launcher} " if launcher else ""
                f.write(f"  Entrypoint: {command}{node.module.entrypoint}\n")
                f.write("\n")
