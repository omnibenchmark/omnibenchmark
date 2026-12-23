"""
Podman Snakefile generator.

Runs each module, gathers and collectors included, through ``podman run`` so
that cgroup-enforced CPU and memory limits (from the rule's ``resources:``)
apply, without depending on Snakemake's container plugins.

Only the module command runs in the container. The rest of the rule (paths,
log, node wrapper) stays on the host, whose shell expands the arguments, so
every path the module receives is an absolute host path.

Mount model
-----------
The output root's *physical* path is bind-mounted at the same path. A guard
resolves the module directory and the inputs with ``readlink -f`` and fails
the rule if one is outside that mount (a symlinked module cache, say) instead
of leaving the module with a confusing ENOENT.

Anything else outside the mount is unsupported. Use the docker backend, which
goes through Snakemake's container support, if you need it.
"""

from typing import TextIO

from omnibenchmark.backend.snakemake import SnakemakeGenerator, _is_member_key
from omnibenchmark.model.resolved import ResolvedModule, ResolvedNode


class PodmanSnakemakeGenerator(SnakemakeGenerator):
    """Wrap module invocations in ``podman run`` with resource limits."""

    # A limit needs a value; applies only when the plan leaves mem_mb unset.
    _default_mem_mb = 2048

    def _write_environment_directive(self, f: TextIO, resolved_module: ResolvedModule):
        # The container is launched in the shell block, not by Snakemake.
        return

    def _setup_lines(self, node: ResolvedNode) -> list:
        paths = "{input}"
        if self._manifest_path(node):
            # Not the members: they can be too many for a shell block (see
            # _manifest_path). They are outputs of other rules in the mount.
            keys = ["manifest", *(k for k in node.inputs if not _is_member_key(k))]
            paths = " ".join(f"{{input.{k}}}" for k in keys)
        elif not node.inputs:
            paths = ""
        return [
            'cd "$(pwd -P)"',
            "MOUNT_ROOT=$PWD",
            f"for _f in {{params.module_dir}} {paths}; do",
            '    case "$(readlink -f "$_f")/" in "$MOUNT_ROOT"/*) ;; *)'
            ' echo "podman: $_f is outside the bind mount $MOUNT_ROOT" >&2;'
            " exit 1;; esac",
            "done",
            # Podman can reject a --cpus above the host's CPU count. Counted
            # when the rule runs: that may be on another machine.
            "HOST_CORES=$(getconf _NPROCESSORS_ONLN)",
            "export OB_CORES=$(( {resources.cores} < HOST_CORES"
            " ? {resources.cores} : HOST_CORES ))",
            # Not `run --rm`: the node wrapper asks a failed container whether
            # it ran out of memory. The trap also removes one that outlives a
            # timeout or Ctrl-C.
            "OB_CONTAINER=ob-$$-$RANDOM",
            "trap 'podman rm -f -t 0 \"$OB_CONTAINER\" > /dev/null 2>&1 || true' EXIT",
        ]

    def _command_prefix(self, node: ResolvedNode) -> str:
        env = node.module.resolved_environment
        if env is None:
            # Validation requires the image; never run on the host instead.
            raise ValueError(f"podman backend: no image for module '{node.module_id}'")
        gpu = ""
        if node.resources is not None and node.resources.gpu:
            # All of them: the scheduler does not say which one a job gets.
            gpu = " --device nvidia.com/gpu=all -e CUDA_VISIBLE_DEVICES"
        return (
            # --init: a module that is PID 1 ignores the TERM of a timeout.
            'podman run --name "$OB_CONTAINER" --init --pull=missing'
            ' --cpus "$OB_CORES" --memory {resources.mem_mb}m'
            # Backstop, should the rule be killed before its trap runs.
            " --timeout $(( ${{OB_TIMEOUT:-0}} > 0 ? OB_TIMEOUT + 30 : 0 ))"
            ' --volume "$MOUNT_ROOT:$MOUNT_ROOT" --workdir "$PWD"'
            f" -e OB_CORES -e OMP_NUM_THREADS{gpu}"
            f" {env.reference.removeprefix('docker://')} "
        )
