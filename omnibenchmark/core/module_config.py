"""Reading and checking a module's ``omnibenchmark.yaml`` on disk.

The model and its rules are in ``model/module_config.py``.
"""

from pathlib import Path
from typing import List, Optional, Union

import yaml

from omnibenchmark.model.diagnostics import (
    Diagnostic,
    Finding,
    Severity,
    SourceMap,
    from_yaml_error,
    load_yaml_with_source_map,
    locate,
)
from omnibenchmark.model.module_config import (
    MODULE_CONFIG_FILE,
    ModuleConfig,
    ModuleConfigError,
    check_module_config,
)


def _missing_scripts(
    config: ModuleConfig,
    module_dir: Path,
    source_map: SourceMap,
    file: Optional[Path],
) -> List[Diagnostic]:
    """An error per entrypoint whose script is not in ``module_dir``."""
    diagnostics: List[Diagnostic] = []
    for name in config.entrypoints:
        script = config.script(name)
        if script is None or (module_dir / script).is_file():
            continue
        finding = Finding(
            f"Entrypoint '{name}' names the script '{script}', which is not "
            f"in {module_dir}.",
            f"entrypoints.{name}",
            code="missing-file",
        )
        value = source_map.scalars.get(finding.path or "")
        if value is not None:
            finding.span = value[1]
        diagnostics.append(locate(finding, source_map, file))
    return diagnostics


def lint_module_config(
    file: Path,
    content: Optional[Union[str, bytes]] = None,
    check_files: bool = True,
) -> List[Diagnostic]:
    """All diagnostics for the ``omnibenchmark.yaml`` at ``file``.

    With ``content``, that text (or UTF-8 bytes) is checked as if saved at
    ``file``. With ``check_files``, every entrypoint's script must exist
    beside the file.
    """

    def unreadable(reason: str) -> List[Diagnostic]:
        return [
            Diagnostic(
                Severity.ERROR,
                f"Cannot read the file: {reason}.",
                code="io",
                file=file,
            )
        ]

    try:
        if content is None:
            text = file.read_text(encoding="utf-8")
        else:
            text = content.decode("utf-8") if isinstance(content, bytes) else content
    except FileNotFoundError:
        return unreadable("it does not exist")
    except UnicodeDecodeError:
        return unreadable("it is not UTF-8 text")
    except OSError as e:
        return unreadable(e.strerror or str(e))

    try:
        data, source_map = load_yaml_with_source_map(text, str(file))
    except yaml.YAMLError as e:
        return [from_yaml_error(e, file)]

    diagnostics = check_module_config(data, source_map, file)
    if check_files and not any(d.is_error for d in diagnostics):
        config = ModuleConfig.from_data(data)
        diagnostics += _missing_scripts(config, file.parent, source_map, file)
    return diagnostics


def load_module_config(
    module_dir: Path, entrypoint: Optional[str] = None
) -> ModuleConfig:
    """The configuration of the module in ``module_dir``, to run ``entrypoint``.

    Raises ``FileNotFoundError`` when the module has no ``omnibenchmark.yaml``
    and ``ModuleConfigError`` when the file cannot be used. A module is
    someone else's repository at a pinned commit, so only what stands in the
    way of the run counts: the file as a whole, and ``entrypoint``. Another
    entrypoint that cannot be run is left out of the result, as is every one
    of them when ``entrypoint`` is None. ``ob validate module`` reports those.
    Scripts are not looked for.
    """
    file = module_dir / MODULE_CONFIG_FILE
    if not file.is_file():
        raise FileNotFoundError(file)
    wanted = f"entrypoints.{entrypoint}"
    errors = [
        d
        for d in lint_module_config(file, check_files=False)
        if d.is_error
        and (not (d.path or "").startswith("entrypoints.") or d.path == wanted)
    ]
    if errors:
        raise ModuleConfigError(errors)
    data = yaml.safe_load(file.read_text(encoding="utf-8"))
    return ModuleConfig.from_data(data)
