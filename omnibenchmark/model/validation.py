"""Validation logic for benchmark models."""

import os
from pathlib import Path
from typing import Dict, List, TYPE_CHECKING, Any, Optional
from urllib.parse import urlparse

from .diagnostics import (
    Diagnostic,
    Finding,
    Severity,
    Span,
    closest,
    did_you_mean,
)

if TYPE_CHECKING:
    from .benchmark import SoftwareEnvironment, SoftwareBackendEnum


def _child(path: Optional[str], key: str) -> Optional[str]:
    return f"{path}.{key}" if path else None


class ValidationError(Exception):
    """Exception raised for validation errors."""

    def __init__(self, *errors: Any) -> None:
        self.errors = errors[0] if len(errors) == 1 else errors
        self.diagnostics: List[Diagnostic] = []
        super().__init__(*errors)

    @property
    def messages(self) -> List[Any]:
        """The errors as a list (each a str, possibly a ``Finding``)."""
        if isinstance(self.errors, (list, tuple)):
            return list(self.errors)
        return [self.errors]

    def __str__(self) -> str:
        if isinstance(self.errors, str):
            return self.errors
        else:
            return "\n".join(map(str, self.errors))


class BenchmarkParseError(Exception):
    """Exception raised during benchmark parsing with location information.

    This exception carries additional context about where in the YAML file
    the error occurred, allowing the CLI layer to format it appropriately.
    """

    def __init__(
        self,
        message: str,
        yaml_file: Optional[Path] = None,
        line_number: Optional[int] = None,
        stage_id: Optional[str] = None,
        module_id: Optional[str] = None,
        parameter_index: Optional[int] = None,
        values: Optional[List[Any]] = None,
        original_error: Optional[Exception] = None,
        yaml_path: Optional[str] = None,
        span: Optional[Span] = None,
        diagnostics: Optional[List[Diagnostic]] = None,
        code: str = "invalid-value",
    ):
        self.message = message
        self.code = code
        self.yaml_path = yaml_path
        self.span = span
        self.diagnostics = diagnostics
        self.yaml_file = yaml_file
        self.line_number = line_number or (span.line if span else None)
        self.stage_id = stage_id
        self.module_id = module_id
        self.parameter_index = parameter_index
        self.values = values
        self.original_error = original_error
        super().__init__(message)

    def to_diagnostics(self) -> List[Diagnostic]:
        """This error as diagnostics: one per underlying problem."""
        if self.diagnostics:
            return list(self.diagnostics)
        span = self.span
        if span is None and self.line_number:
            span = Span(line=self.line_number)
        return [
            Diagnostic(
                severity=Severity.ERROR,
                message=self.message,
                code=self.code,
                path=self.yaml_path,
                file=self.yaml_file,
                span=span,
            )
        ]

    def __str__(self) -> str:
        """Format a compact, helpful error message with context."""
        parts = []

        # Add file and line number if available
        if self.yaml_file:
            location = str(self.yaml_file)
            if self.line_number:
                location += f":{self.line_number}"
            parts.append(f"Error in {location}")

        # Add stage/module context if available
        if self.stage_id or self.module_id:
            context_parts = []
            if self.stage_id:
                context_parts.append(f"stage '{self.stage_id}'")
            if self.module_id:
                context_parts.append(f"module '{self.module_id}'")
            if self.parameter_index is not None:
                context_parts.append(f"parameter #{self.parameter_index}")
            parts.append(f"  in {', '.join(context_parts)}")

        # Add the actual error message
        parts.append(f"  {self.message}")

        # Add parameter values if available (helps with debugging)
        if self.values:
            parts.append(f"  values: {self.values}")

        return "\n".join(parts)


def _find_duplicate_ids(items: List[str]) -> List[str]:
    """Find duplicate IDs in a list for validation purposes."""
    from collections import Counter

    counts = Counter(items)
    return [item for item, count in counts.items() if count > 1]


class BenchmarkValidator:
    """Base validator class containing pure model validation for benchmarks.

    This is a mixin class that expects the implementing class to provide:
    - stages: List of stage objects
    - software_environments: List of software environment objects
    - metric_collectors: Optional list of metric collector objects
    - software_backend: Software backend configuration
    - get_modules(): Method returning dict of modules
    - get_outputs(): Method returning dict of outputs
    """

    def validate_model_structure(self) -> None:
        """Validate pure model structure without execution context."""
        errors = self.model_structure_errors()
        if errors:
            raise ValidationError(errors)

    def model_structure_errors(self) -> List[str]:
        """Every structural error, each a str and usually a ``Finding``."""
        errors: List[str] = []

        # 1. Validate unique IDs
        stage_ids = [stage.id for stage in self.stages]  # type: ignore
        duplicate_stage_ids = _find_duplicate_ids(stage_ids)
        if duplicate_stage_ids:
            second = [
                i for i, sid in enumerate(stage_ids) if sid == duplicate_stage_ids[0]
            ][1]
            errors.append(
                Finding(
                    f"Found duplicate stage ids: {', '.join(duplicate_stage_ids)}",
                    f"stages[{second}].id",
                    code="duplicate-id",
                )
            )

        # Two modules of one stage with one id are told apart by nothing: with
        # the same parameters they write to the same directory. Read from the
        # stages, not `get_modules()`, whose dict keeps one module per id.
        # One id in two stages is in use (a method and the data it ships
        # with) and stays allowed.
        for stage_idx, stage in enumerate(self.stages):  # type: ignore
            seen: set = set()
            for module_idx, module in enumerate(stage.modules):
                if module.id not in seen:
                    seen.add(module.id)
                    continue
                errors.append(
                    Finding(
                        f"Module id '{module.id}' is used twice in stage "
                        f"'{stage.id}'. A module id names one module of its "
                        f"stage: to run it with several parameter sets, list "
                        f"them under one module's `parameters`.",
                        f"stages[{stage_idx}].modules[{module_idx}].id",
                        code="duplicate-id",
                    )
                )

        # NB: output ids may intentionally repeat across stages — that is the
        # gather shared-output-id contract (design 010 §3.1): a `gather.from`
        # collects every producer of the id. `get_outputs()` returns a dict
        # keyed by id, so cross-stage duplicates are collapsed here and this
        # check only ever sees unique keys. Do not "fix" it into a real
        # uniqueness check — it would break gather.
        all_outputs = self.get_outputs()  # type: ignore
        output_ids = list(all_outputs.keys())
        duplicate_output_ids = _find_duplicate_ids(output_ids)
        if duplicate_output_ids:
            errors.append(
                f"Found duplicate output ids: {', '.join(duplicate_output_ids)}"
            )

        # 2. Validate output file paths are relative
        output_paths = {
            id(output): f"stages[{i}].outputs[{k}].path"
            for i, stage in enumerate(self.stages)  # type: ignore
            for k, output in enumerate(stage.outputs or [])
        }
        for output in all_outputs.values():
            where = output_paths.get(id(output))
            if output.path.strip() == "":
                errors.append(
                    Finding(
                        f"Output path for file {output.id} is empty",
                        where,
                        code="invalid-path",
                    )
                )
            if os.path.isabs(output.path):
                errors.append(
                    Finding(
                        f"Output path for file {output.id} must be relative, not absolute: {output.path}",
                        where,
                        code="invalid-path",
                    )
                )

        # 3. Validate stage inputs reference valid outputs
        for stage_idx, stage in enumerate(self.stages):  # type: ignore
            if stage.inputs:
                for input_collection in stage.inputs:
                    for input_id in input_collection.entries:
                        if input_id not in output_ids:
                            errors.append(
                                Finding(
                                    f"Input with id '{input_id}' in stage '{stage.id}' is not valid"
                                    + did_you_mean(input_id, output_ids),
                                    f"stages[{stage_idx}].inputs",
                                    token=input_id,
                                    code="unknown-input",
                                    suggestion=closest(input_id, output_ids),
                                )
                            )
            for spec in stage.gather or []:
                producers = self.get_stages_by_output(spec.from_)  # type: ignore
                # By identity: two stages with one id (reported above) are
                # still two stages, and the id the gather names is no
                # candidate for what it should have named.
                if not any(p is not stage for p in producers):
                    others = [o for o in output_ids if o != spec.from_]
                    errors.append(
                        Finding(
                            f"Stage '{stage.id}' gathers from output id '{spec.from_}', "
                            f"which no other stage produces"
                            + did_you_mean(spec.from_, others),
                            f"stages[{stage_idx}].gather",
                            token=spec.from_,
                            field="from",
                            code="unknown-output",
                            suggestion=closest(spec.from_, others),
                        )
                    )

        # 4. Validate that software environment references exist
        self._validate_software_environments(errors)

        # NOTE: the "diamond" input-join check is api-gated in detect_diamond_input_joins()
        # and called (only for api < 0.7.0) from Benchmark.lineage_errors(). From
        # api 0.7.0 a diamond is resolved as a fan-in join (`_select_input_bundles`
        # in cli/run.py, design 010 §5.2); older benchmarks are rejected up front.

        return errors

    def detect_diamond_input_joins(self) -> List[str]:
        """Return an error per stage that joins two divergent branches (a "diamond").

        Fan-in — a stage collecting inputs from two stages on divergent branches
        (neither upstream of the other) — is gated on api ≥ 0.7.0 (design 010
        §5.2, issue #289), resolved by `_select_input_bundles`. Benchmarks below
        0.7.0 keep the old semantics, where the resolver linearises each stage
        onto a single upstream lineage and one branch falls out, surfacing only as
        an opaque "Could not resolve input <id>" at run time. This detects that
        case so the gate (Benchmark.lineage_errors, api < 0.7.0) can reject it
        up front with an actionable message instead.
        """
        errors: List[str] = []

        output_producer: Dict[str, str] = {}
        for stage in self.stages:  # type: ignore
            for output in stage.outputs:
                output_producer.setdefault(output.id, stage.id)

        # Direct input-producing stages for each stage (deduplicated, order kept).
        direct_producers: Dict[str, List[str]] = {}
        for stage in self.stages:  # type: ignore
            producers: List[str] = []
            for input_collection in stage.inputs or []:
                for input_id in input_collection.entries:
                    producer = output_producer.get(input_id)
                    if (
                        producer is not None
                        and producer != stage.id
                        and producer not in producers
                    ):
                        producers.append(producer)
            direct_producers[stage.id] = producers

        def _is_upstream(ancestor: str, descendant: str) -> bool:
            """True if *ancestor* produces (transitively) an input of *descendant*."""
            seen: set = set()
            stack = list(direct_producers.get(descendant, []))
            while stack:
                current = stack.pop()
                if current == ancestor:
                    return True
                if current in seen:
                    continue
                seen.add(current)
                stack.extend(direct_producers.get(current, []))
            return False

        for stage_idx, stage in enumerate(self.stages):  # type: ignore
            producers = direct_producers[stage.id]
            reported = False
            for i in range(len(producers)):
                for j in range(i + 1, len(producers)):
                    left, right = producers[i], producers[j]
                    if not (_is_upstream(left, right) or _is_upstream(right, left)):
                        errors.append(
                            Finding(
                                f"Stage '{stage.id}' collects inputs from stages "
                                f"'{left}' and '{right}', which are on divergent branches "
                                f"(neither is upstream of the other). Joining branches in "
                                f"one stage requires api_version ≥ 0.7.0; bump the "
                                f"benchmark, or route the inputs through a shared upstream "
                                f"stage. See "
                                f"https://github.com/omnibenchmark/omnibenchmark/issues/289.",
                                f"stages[{stage_idx}].inputs",
                                code="requires-api-version",
                            )
                        )
                        reported = True
                        break
                if reported:
                    break

        return errors

    def detect_unsatisfiable_excludes(self) -> List[str]:
        """Return an error per module that can never produce a node because its
        ``exclude`` rules leave no valid upstream lineage.

        ``exclude`` makes two module ids mutually incompatible within a lineage
        (see ``core._paths.is_lineage_excluded``). Combined with the data-flow
        dependencies, a module's excludes -- or those of the stages producing its
        inputs -- can eliminate every root ("initial"-stage) lineage that would
        supply its inputs. The module then expands to **zero nodes**, and every
        downstream consumer of its outputs fails at run time with the opaque
        "Could not resolve input <id>". Detect that here instead.

        Method: propagate, per module, the set of root-stage module ids from which
        a valid lineage to that module exists -- compatible under ``exclude``, with
        every declared input satisfiable by some compatible producer sharing that
        root. A module whose reachable-root set is empty can never run.

        The reachable set is an over-approximation (it does not track pairwise
        incompatibilities between two *different* producer modules on the same
        lineage), so an empty set is a **sound** signal: it always means zero
        nodes, never a false positive.
        """
        errors: List[str] = []
        stages = list(self.stages)  # type: ignore
        if not stages:
            return errors

        # exclude relation (symmetric in effect, matching is_lineage_excluded)
        excludes: Dict[str, set] = {}
        for stage in stages:
            for module in stage.modules:
                declared = self.get_module_excludes(module.id)  # type: ignore
                if declared:
                    excludes[module.id] = set(declared)

        def incompatible(a: str, b: str) -> bool:
            return b in excludes.get(a, ()) or a in excludes.get(b, ())

        # output id -> producing stage id (first declarer)
        output_stage: Dict[str, str] = {}
        for stage in stages:
            for output in stage.outputs:
                output_stage.setdefault(output.id, stage.id)

        stage_by_id = {stage.id: stage for stage in stages}

        def input_groups(stage) -> List[List[str]]:
            return [ic.entries for ic in (stage.inputs or [])]

        def gather_ids(stage) -> List[str]:
            return [spec.from_ for spec in (stage.gather or [])]

        from omnibenchmark.model.benchmark import APIVersion

        def node_grouped(stage) -> bool:
            return self.api_version >= APIVersion.V0_8_0 and all(  # type: ignore
                spec.group_by for spec in stage.gather
            )

        def producer_stage_ids(stage) -> set:
            result: set = set()
            for group in input_groups(stage) + [gather_ids(stage)]:
                for input_id in group:
                    producer = output_stage.get(input_id)
                    if producer is not None and producer != stage.id:
                        result.add(producer)
            return result

        # Topologically order stages (producers before consumers). Kahn-style;
        # bail out on a cycle (reported elsewhere) to avoid spurious errors.
        deps = {stage.id: producer_stage_ids(stage) for stage in stages}
        order: List[str] = []
        placed: set = set()
        while len(order) < len(stages):
            progressed = False
            for stage in stages:  # declaration order → deterministic
                if stage.id not in placed and deps[stage.id] <= placed:
                    order.append(stage.id)
                    placed.add(stage.id)
                    progressed = True
            if not progressed:
                return errors

        # reachable roots per module id (over-approximation)
        reachable: Dict[str, set] = {}
        for stage_id in order:
            stage = stage_by_id[stage_id]
            groups = input_groups(stage)
            for module in stage.modules:
                if stage.gather and node_grouped(stage):
                    # A node-grouped gather (0.8.0) is a child of its group node,
                    # so it sits on its members' lineages: it inherits their
                    # roots. Any other gather cuts the chain and stays a root.
                    reachable[module.id] = {
                        root
                        for input_id in gather_ids(stage)
                        if output_stage.get(input_id) is not None
                        for pm in stage_by_id[output_stage[input_id]].modules
                        for root in reachable.get(pm.id, ())
                    }
                    continue
                if not groups:
                    # initial stage: the module is itself a root
                    reachable[module.id] = {module.id}
                    continue

                all_roots: set = (
                    set().union(*reachable.values()) if reachable else set()
                )
                module_roots: set = set()
                for root in all_roots:
                    if incompatible(module.id, root):
                        continue
                    for group in groups:
                        if all(
                            output_stage.get(input_id) is not None
                            and any(
                                not incompatible(module.id, pm.id)
                                and root in reachable.get(pm.id, ())
                                for pm in stage_by_id[output_stage[input_id]].modules
                            )
                            for input_id in group
                        ):
                            module_roots.add(root)
                            break
                reachable[module.id] = module_roots

                if module_roots:
                    continue

                culprit = self._first_unsatisfiable_input(
                    module.id,
                    groups,
                    all_roots,
                    output_stage,
                    stage_by_id,
                    reachable,
                    incompatible,
                )

                # Suppress downstream cascades: if the blocking input's producer
                # stage cannot run *at all* (every module there is itself zero-node),
                # this failure is a consequence of that upstream module, which is
                # reported as its own primary cause. Only report primary causes —
                # where the input is genuinely produced somewhere but this module's
                # excludes keep it off every compatible lineage.
                if culprit is not None:
                    producers = stage_by_id[culprit[1]].modules
                    if all(not reachable.get(pm.id) for pm in producers):
                        continue

                detail = (
                    f" Input '{culprit[0]}' (produced by stage '{culprit[1]}') "
                    f"is only available on lineages excluded here."
                    if culprit
                    else ""
                )
                errors.append(
                    Finding(
                        f"Module '{stage_id}/{module.id}' can never run: its "
                        f"`exclude` rules (with those of its input-producing modules) "
                        f"leave no valid upstream lineage, so it expands to zero nodes "
                        f"and downstream consumers fail with 'Could not resolve input'."
                        f"{detail} Reconcile the `exclude` lists on this module and the "
                        f"stages producing its inputs.",
                        _child(self._module_path(stage_id, module.id), "exclude"),
                        code="unsatisfiable-exclude",
                    )
                )
        return errors

    def _module_path(self, stage_id: str, module_id: str) -> Optional[str]:
        """``stages[i].modules[j]`` for a module, or None if it is not found."""
        for i, stage in enumerate(self.stages):  # type: ignore
            if stage.id != stage_id:
                continue
            for j, module in enumerate(stage.modules):
                if module.id == module_id:
                    return f"stages[{i}].modules[{j}]"
        return None

    @staticmethod
    def _first_unsatisfiable_input(
        module_id, groups, all_roots, output_stage, stage_by_id, reachable, incompatible
    ):
        """Name the first declared input with no exclude-compatible producer lineage."""
        own_roots = {r for r in all_roots if not incompatible(module_id, r)}
        for group in groups:
            for input_id in group:
                producer_stage_id = output_stage.get(input_id)
                if producer_stage_id is None:
                    continue
                producers = stage_by_id[producer_stage_id].modules
                satisfiable_roots: set = set()
                for pm in producers:
                    if not incompatible(module_id, pm.id):
                        satisfiable_roots |= reachable.get(pm.id, set())
                if not (own_roots & satisfiable_roots):
                    return (input_id, producer_stage_id)
        return None

    def _validate_software_environments(self, errors: List[str]) -> None:
        """Validate software environment references without checking file paths.

        An explicit reference must name a declared environment. An omitted one
        is filled in when exactly one is declared (see
        `validate_model_structure_post_init`), and is fine under the host
        backend, which ignores environments.
        """
        from .benchmark import SoftwareBackendEnum

        env_ids = {env.id for env in self.software_environments}  # type: ignore
        backend = self.software_backend  # type: ignore
        is_host = backend == SoftwareBackendEnum.host
        # With no environment declared, every omitted reference has the same
        # cause: say it once, not once per module.
        none_declared = not env_ids and not is_host
        omitted = False

        def check(env_id: Optional[str], what: str, path: str, of: str = "") -> None:
            nonlocal omitted
            if env_id is None:
                omitted = True
                if not is_host and not none_declared:
                    errors.append(
                        Finding(
                            f"Missing software_environment for {what}. It may be "
                            "omitted only when exactly one software environment "
                            "is declared or software_backend is host.",
                            path,
                            code="unknown-environment",
                        )
                    )
            elif env_id not in env_ids:
                errors.append(
                    Finding(
                        f"Software environment with id '{env_id}'{of} is not "
                        "declared. It should be listed as part of the stanza "
                        "software_environments within the benchmarking YAML header.",
                        path,
                        token=env_id,
                        code="unknown-environment",
                        suggestion=closest(env_id, sorted(env_ids)),
                    )
                )

        for stage_idx, stage in enumerate(self.stages):  # type: ignore
            for module_idx, module in enumerate(stage.modules):
                check(
                    module.software_environment,
                    f"module '{module.id}'",
                    f"stages[{stage_idx}].modules[{module_idx}].software_environment",
                )

        validators = self.validators  # type: ignore
        if validators and validators.env and validators.env not in env_ids:
            errors.append(
                Finding(
                    f"Software environment with id '{validators.env}' for validators is not declared.",
                    "validators.env",
                    token=validators.env,
                    code="unknown-environment",
                    suggestion=closest(validators.env, sorted(env_ids)),
                )
            )

        # Check metric collectors
        if self.metric_collectors:  # type: ignore
            for collector_idx, collector in enumerate(self.metric_collectors):  # type: ignore
                check(
                    collector.software_environment,
                    f"metric collector '{collector.id}'",
                    f"metric_collectors[{collector_idx}].software_environment",
                    of=f" for metric collector '{collector.id}'",
                )

                # Validate metric collector inputs
                all_outputs = self.get_outputs()  # type: ignore
                output_ids = list(all_outputs.keys())
                for collector_input in collector.inputs:
                    # Handle both string and IOFile inputs
                    if isinstance(collector_input, str):
                        input_id = collector_input
                    else:
                        input_id = collector_input.id

                    if input_id not in output_ids:
                        errors.append(
                            Finding(
                                f"Input with id '{input_id}' for metric collector '{collector.id}' is not valid.",
                                f"metric_collectors[{collector_idx}].inputs",
                                token=input_id,
                                code="unknown-input",
                                suggestion=closest(input_id, output_ids),
                            )
                        )

        if none_declared and omitted:
            errors.append(
                Finding(
                    f"`software_environments` is required for software_backend "
                    f"'{getattr(backend, 'value', backend)}': no environment is "
                    "declared, so modules have none to run in.",
                    "software_environments",
                    code="unknown-environment",
                )
            )

    # Note: The old validate_structure method has been split into:
    # - validate_model_structure() for pure model validation (above)
    # - plan_errors() in the Benchmark class for path validation

    # Utility methods

    @staticmethod
    def is_initial(stage: Any) -> bool:
        """Check if a stage is an initial stage (has no inputs)."""
        return not stage.inputs or len(stage.inputs) == 0

    @staticmethod
    def is_url(string: str) -> bool:
        """Check if the string is a valid URL using urlparse."""
        try:
            result = urlparse(string)
            return all(
                [result.scheme, result.netloc]
            )  # Valid if both scheme and netloc are present
        except ValueError:
            return False

    @staticmethod
    def is_absolute_path(string: str) -> bool:
        """Check if the string is an absolute path."""
        return Path(string).is_absolute()

    @staticmethod
    def get_environment_path(
        software_backend: "SoftwareBackendEnum",
        software: "SoftwareEnvironment",
        benchmark_dir: Path,
    ) -> Optional[str]:
        """Get the environment path based on software backend and environment configuration."""
        # Import here to avoid circular imports
        from .benchmark import SoftwareBackendEnum

        if software_backend == SoftwareBackendEnum.podman:
            # An image reference, not a path to resolve.
            return software.docker

        environment = None
        if (
            software_backend == SoftwareBackendEnum.apptainer
            or software_backend == SoftwareBackendEnum.docker
        ):
            environment = software.apptainer

        elif software_backend == SoftwareBackendEnum.conda:
            environment = software.conda

        elif software_backend == SoftwareBackendEnum.envmodules:
            environment = software.envmodule

        if not environment:
            return None

        if BenchmarkValidator.is_url(
            environment
        ) or BenchmarkValidator.is_absolute_path(environment):
            environment_path = environment
        elif software_backend == SoftwareBackendEnum.envmodules:
            environment_path = environment
        else:
            environment_path = os.path.join(benchmark_dir, environment)

        return environment_path
