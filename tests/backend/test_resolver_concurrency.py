"""Regression tests for ModuleResolver concurrency.

The resolver runs under ThreadPoolExecutor(max_workers=cores) in cli/run.py.
When multiple modules share the same local repository (e.g. two modules
with `url: .` in the same benchmark), the local-path branch of
``_resolve_repository`` previously raced on the rmtree+copytree+move of
the shared ``pending/`` working directory, producing intermittent
``[Errno 17] File exists`` or ``[Errno 2] No such file`` failures during
``ob run --dirty --cores N``.

These tests pin the fix: a per-resolver lock around the local-path
read-decide-copy-write block so the existing ``_dirty_copy_cache`` can
deduplicate copies as intended.
"""

from __future__ import annotations

import logging
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from threading import Barrier, BrokenBarrierError

import pytest
from click.testing import CliRunner

from omnibenchmark.backend.resolver import ModuleResolver
from omnibenchmark.cli.main import cli
from omnibenchmark.model import Module, Repository


def _init_local_module_repo(repo_dir: Path) -> None:
    """Create a minimal git repo with an omnibenchmark.yaml + entrypoint."""
    repo_dir.mkdir(parents=True, exist_ok=True)
    (repo_dir / "omnibenchmark.yaml").write_text("entrypoints:\n  default: run.sh\n")
    (repo_dir / "run.sh").write_text("#!/usr/bin/env bash\necho hi\n")
    (repo_dir / "run.sh").chmod(0o755)

    def git(*args: str) -> None:
        subprocess.run(
            ["git", *args],
            cwd=repo_dir,
            check=True,
            capture_output=True,
        )

    git("init", "-q", "-b", "main")
    git("config", "user.email", "test@example.com")
    git("config", "user.name", "test")
    git("add", ".")
    git("commit", "-q", "-m", "init")


@pytest.fixture
def local_module_repo(tmp_path: Path) -> Path:
    repo_dir = tmp_path / "myrepo"
    _init_local_module_repo(repo_dir)
    return repo_dir


def _make_module(local_path: Path, module_id: str) -> Module:
    return Module(
        id=module_id,
        repository=Repository(
            url=str(local_path),
            commit="main",
            entrypoint="default",
        ),
        software_environment="env",
    )


@pytest.mark.short
class TestConcurrentLocalPathResolve:
    """Two modules sharing a local repo must resolve concurrently without racing."""

    def test_resolver_has_dirty_copy_lock(self, tmp_path: Path) -> None:
        """The fix exposes a lock on the resolver — sanity check it exists."""
        resolver = ModuleResolver(work_base_dir=tmp_path / "work")
        assert hasattr(resolver, "_dirty_copy_lock"), (
            "ModuleResolver must hold a lock to serialize local-path "
            "rmtree/copytree under ThreadPoolExecutor"
        )

    def test_concurrent_resolve_same_local_repo(
        self, tmp_path: Path, local_module_repo: Path
    ) -> None:
        """Two threads resolving modules sharing one local repo must both succeed."""
        resolver = ModuleResolver(
            work_base_dir=tmp_path / "work",
            output_dir=tmp_path / "out",
        )
        modules = [
            _make_module(local_module_repo, "module_a"),
            _make_module(local_module_repo, "module_b"),
        ]

        with ThreadPoolExecutor(max_workers=2) as pool:
            futures = [
                pool.submit(
                    resolver.resolve,
                    module=m,
                    module_id=m.id,
                    software_environment_id=m.software_environment,
                    dirty=True,
                )
                for m in modules
            ]
            resolved = [f.result() for f in as_completed(futures)]

        # Both resolutions should land on the same shared work dir — the
        # cache deduplicates copies of the same local repo within one
        # resolver lifetime.
        work_dirs = {r.module_dir for r in resolved}
        assert (
            len(work_dirs) == 1
        ), f"Expected both modules to share one work dir, got {work_dirs}"

        # Cache must be populated with exactly one entry keyed on the
        # local repo path.
        assert list(resolver._dirty_copy_cache.keys()) == [str(local_module_repo)]

    def test_high_concurrency_resolve_same_local_repo(
        self, tmp_path: Path, local_module_repo: Path
    ) -> None:
        """Stress: many parallel resolves of one local repo, no exceptions."""
        resolver = ModuleResolver(
            work_base_dir=tmp_path / "work",
            output_dir=tmp_path / "out",
        )
        n = 8
        modules = [_make_module(local_module_repo, f"module_{i}") for i in range(n)]

        with ThreadPoolExecutor(max_workers=n) as pool:
            futures = [
                pool.submit(
                    resolver.resolve,
                    module=m,
                    module_id=m.id,
                    software_environment_id=m.software_environment,
                    dirty=True,
                )
                for m in modules
            ]
            resolved = [f.result() for f in as_completed(futures)]

        assert len(resolved) == n
        work_dirs = {r.module_dir for r in resolved}
        assert len(work_dirs) == 1


@pytest.mark.short
@pytest.mark.parametrize("link_fails", [False, True], ids=["shared", "link-error"])
def test_parallel_dry_run_with_local_apptainer(
    tmp_path, local_module_repo, monkeypatch, caplog, link_fails
):
    caplog.set_level(logging.INFO, logger="omnibenchmark")
    monkeypatch.chdir(tmp_path)
    image = tmp_path / "test.sif"
    image.touch()
    probe = tmp_path / "symlink-probe"
    try:
        probe.symlink_to(image)
    except (NotImplementedError, OSError):
        pytest.skip("Symlinks are unavailable")
    plan = tmp_path / "plan.yaml"
    plan.write_text(
        """id: parallel_apptainer
description: Synthetic benchmark for parallel environment resolution
version: "1.0"
benchmarker: Unit tests
api_version: "0.8.0"
software_backend: apptainer
software_environments:
  env:
    apptainer: test.sif
stages:
  - id: data
    modules:
      - id: a
        software_environment: env
        repository: {url: ./myrepo, commit: main, entrypoint: default}
      - id: b
        software_environment: env
        repository: {url: ./myrepo, commit: main, entrypoint: default}
    outputs:
      - id: data.result
        path: "{module.id}.txt"
"""
    )
    barrier = Barrier(2, timeout=0.5)
    symlink_to = Path.symlink_to

    def overlap_sif_link_creation(path, *args, **kwargs):
        if path.name == "env.sif":
            if link_fails:
                raise PermissionError("test denied symlink creation")
            # Expose the race by letting both workers reach creation before either writes.
            # A resolver that serializes link creation releases the first after the timeout.
            try:
                barrier.wait()
            except BrokenBarrierError:
                pass
        return symlink_to(path, *args, **kwargs)

    monkeypatch.setattr(Path, "symlink_to", overlap_sif_link_creation)
    # Debug mode keeps the parallel CLI workers from muting pytest's log capture.
    result = CliRunner().invoke(
        cli, ["--debug", "run", str(plan), "--dirty", "--dry", "--cores", "2"]
    )
    snakefile_path = tmp_path / "out" / "Snakefile"
    if link_fails:
        assert result.exit_code != 0, result.output
        assert "test denied symlink creation" in caplog.text
        assert not snakefile_path.exists()
        return

    assert result.exit_code == 0, result.output
    snakefile = snakefile_path.read_text()
    assert snakefile.count('container: ".envs/env.sif"') == 2, snakefile
    assert (tmp_path / "out" / ".envs" / "env.sif").resolve() == image


def _init_multi_entrypoint_repo(repo_dir: Path) -> None:
    """A repo exposing two entrypoints, neither carrying the git execute bit."""
    repo_dir.mkdir(parents=True, exist_ok=True)
    (repo_dir / "omnibenchmark.yaml").write_text(
        "entrypoints:\n  select: select.R\n  integrate: integrate.R\n"
        "  pca-prof: denet pca.py\n"
    )
    (repo_dir / "pca.py").write_text("print('pca')\n")
    (repo_dir / "select.R").write_text("#!/usr/bin/env Rscript\ncat('select')\n")
    (repo_dir / "integrate.R").write_text("#!/usr/bin/env Rscript\ncat('integrate')\n")
    (repo_dir / "select.R").chmod(0o644)
    (repo_dir / "integrate.R").chmod(0o644)

    def git(*args: str) -> None:
        subprocess.run(["git", *args], cwd=repo_dir, check=True, capture_output=True)

    git("init", "-q", "-b", "main")
    git("config", "user.email", "test@example.com")
    git("config", "user.name", "test")
    git("add", ".")
    git("commit", "-q", "-m", "init")


def _is_executable(path: Path) -> bool:
    import stat

    return bool(path.stat().st_mode & stat.S_IXUSR)


@pytest.mark.short
class TestEntrypointExecutableBit:
    """Every entrypoint in a shared checkout must end up executable.

    A single repo/commit is checked out once and shared by all modules that
    reference it. The resolver previously chmod'd only the entrypoint of the
    module currently being resolved, so siblings sharing the checkout were
    left without the execute bit whenever their own module's chmod didn't run
    against the final tree (partial/targeted resolution, or a recopy/rmtree
    wiping an earlier chmod). Regression for that bug.
    """

    @pytest.fixture
    def multi_entrypoint_repo(self, tmp_path: Path) -> Path:
        repo_dir = tmp_path / "seurat"
        _init_multi_entrypoint_repo(repo_dir)
        return repo_dir

    def _checkout_dir(self, work_base: Path) -> Path:
        repo_root = work_base / "seurat"
        return next(p for p in repo_root.iterdir() if p.name != "pending")

    def test_resolving_one_module_makes_all_entrypoints_executable(
        self, tmp_path: Path, multi_entrypoint_repo: Path
    ) -> None:
        """Resolving only the `integrate` module must still chmod `select.R`."""
        resolver = ModuleResolver(
            work_base_dir=tmp_path / "work",
            output_dir=tmp_path / "out",
        )
        module = Module(
            id="seven-integrate",
            repository=Repository(
                url=str(multi_entrypoint_repo),
                commit="main",
                entrypoint="integrate",
            ),
            software_environment="env",
        )

        resolver.resolve(
            module=module,
            module_id=module.id,
            software_environment_id="env",
            dirty=True,
        )

        checkout = self._checkout_dir(tmp_path / "work")
        assert _is_executable(checkout / "integrate.R")
        assert _is_executable(
            checkout / "select.R"
        ), "sibling entrypoint sharing the checkout must also be executable"

    def test_launcher_entrypoint_splits_off_the_script(
        self, tmp_path: Path, multi_entrypoint_repo: Path
    ) -> None:
        """`denet pca.py`: `denet` is the launcher, `pca.py` the script."""
        resolver = ModuleResolver(
            work_base_dir=tmp_path / "work",
            output_dir=tmp_path / "out",
        )
        module = Module(
            id="pca",
            repository=Repository(
                url=str(multi_entrypoint_repo),
                commit="main",
                entrypoint="pca-prof",
            ),
            software_environment="env",
        )

        resolved = resolver.resolve(
            module=module,
            module_id=module.id,
            software_environment_id="env",
            dirty=True,
        )

        assert resolved.launcher == "denet"
        assert resolved.entrypoint == Path("pca.py")
        assert _is_executable(self._checkout_dir(tmp_path / "work") / "pca.py")
