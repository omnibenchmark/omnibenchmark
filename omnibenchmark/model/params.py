from collections import OrderedDict
from collections.abc import Mapping
import json
import hashlib
import itertools
import re

from typing import Any, List, Optional, TYPE_CHECKING

if TYPE_CHECKING:
    from omnibenchmark.model.benchmark import Parameter


_RANGE = re.compile(r"\{(\d+)\.\.(\d+)\}")


def _expand_string(value: str) -> List[str]:
    m = _RANGE.search(value)
    if m is None:
        return [value]
    lo, hi = m.group(1), m.group(2)
    if int(lo) > int(hi):
        raise ValueError(f"Range '{m.group(0)}' in '{value}' is descending.")
    # As in bash: a leading zero on either bound pads to the wider bound.
    padded = any(len(b) > 1 and b[0] == "0" for b in (lo, hi))
    width = max(len(lo), len(hi)) if padded else 0
    head, rests = value[: m.start()], _expand_string(value[m.end() :])
    return [
        f"{head}{i:0{width}d}{rest}"
        for i in range(int(lo), int(hi) + 1)
        for rest in rests
    ]


def expand_ranges(value: Any) -> Any:
    """Expand bash-style `{a..b}` ranges in a parameter value (api >= 0.9.0).

    A string holding a range becomes a list, so it fans out as one Cartesian
    axis; list elements that expand are flattened in place. Zero padding
    follows bash: `s{001..099}` is `s001` .. `s099`, `{1..010}` is `001` .. `010`.
    Only non-negative integer bounds are ranges; `{a..c}`, `{1..9..2}` and
    `{-1..1}` stay literal. Raises ValueError on a descending range.
    """
    if isinstance(value, str):
        return _expand_string(value) if _RANGE.search(value) else value
    if isinstance(value, list):
        items: List[Any] = list(value)
        return [
            x for v in items for x in (_expand_string(v) if isinstance(v, str) else [v])
        ]
    return value


class Params:
    """
    Params is a data structure for workflow steps that provides ordered storage,
    serialization, and stable hashing capabilities.
    """

    def __init__(self, params=None):
        """Initialize with optional parameters dict."""
        self._params = OrderedDict()
        if params:
            # Convert input to ordered dict, sorting by keys
            if isinstance(params, (dict, OrderedDict)):
                for k in sorted(params.keys()):
                    self._params[k] = params[k]
            elif isinstance(params, Params):
                self._params = params._params.copy()

    def __eq__(self, other):
        """
        Compare for equality with another object.
        Handles comparison with other Params objects and dict-like objects.
        """
        if isinstance(other, Params):
            return self.serialize() == other.serialize()
        elif isinstance(other, Mapping):
            # Convert dict-like object to Params and compare
            return self == Params(other)
        return NotImplemented

    def __getitem__(self, key):
        """Allow dict-like access."""
        return self._params[key]

    def __contains__(self, key):
        """Allow 'key in params' checks."""
        return key in self._params

    def __setitem__(self, key, value):
        """Allow dict-like assignment."""
        self._params[key] = value

    def __str__(self):
        """Return canonical string representation."""
        return self.serialize()

    def __repr__(self):
        """Return canonical string representation."""
        return self.__str__()

    def hash(self):
        """Generate stable hash of canonical form."""
        canonical = self.serialize()
        return hashlib.sha256(canonical.encode()).hexdigest()

    def hash_short(self):
        """Generate short 8-character hash for folder names."""
        return self.hash()[:8]

    def items(self):
        """Return items iterator."""
        return self._params.items()

    def update(self, other):
        """Update params from dict or another Params object."""
        if isinstance(other, Params):
            self._params.update(other._params)
        else:
            self._params.update(other)

    def serialize(self):
        """Convert to canonical JSON string."""
        # Sort keys to ensure canonical form
        return json.dumps(self._params, sort_keys=True)

    @classmethod
    def deserialize(cls, serialized):
        """Create new Params instance from serialized string."""
        params = json.loads(serialized)
        return cls(params)

    @staticmethod
    def expand_from_parameter(
        parameter: "Parameter", module_id: Optional[str] = None
    ) -> List["Params"]:
        """
        Expand a Parameter into a list of Params instances.

        Handles two parameter formats:
        1. Legacy CLI args format (values): Creates one Params from CLI args
        2. Dict format (params): Expands list values into Cartesian product

        Args:
            parameter: A Parameter instance from the model

        Returns:
            List of Params instances after expansion
        """

        result: List[Params] = []

        if parameter.values is not None:
            # Old format: list of CLI args
            # Note: Deprecation warning is emitted during YAML parsing with line context
            result.append(Params.from_cli_args(parameter.values))
        elif parameter.params is not None:
            # New format: dict with potential lists for product expansion
            # Separate list values from non-list values
            list_params = {}
            non_list_params = {}

            for key, value in parameter.params.items():
                if isinstance(value, list):
                    list_params[key] = value
                else:
                    non_list_params[key] = value

            if list_params:
                # Create product of all list parameters
                keys = list(list_params.keys())
                values = [list_params[k] for k in keys]

                for combination in itertools.product(*values):
                    # Create a param dict with this combination
                    param_dict = dict(non_list_params)
                    param_dict.update(dict(zip(keys, combination)))
                    result.append(Params(param_dict))
            else:
                # No lists, just use the params as-is
                result.append(Params(non_list_params))

        if module_id is not None:
            # `{module.id}` in a string value is the id of the module the
            # parameter belongs to, substituted before hashing: a plan can
            # name the module once, as its id.
            for params in result:
                for key, value in params._params.items():
                    if isinstance(value, str):
                        params._params[key] = value.replace("{module.id}", module_id)

        return result

    def to_cli_args(self, style="gnu"):
        """
        Convert parameters to command line arguments.

        Args:
            style (str): Either 'gnu' (--key value) or
                        'equals' (--key=value)

        Returns:
            list: List of command line argument strings
        """
        if style not in ["gnu", "equals"]:
            raise ValueError("style must be either 'gnu' or 'equals'")

        args = []
        for key, value in self._params.items():
            if isinstance(value, bool) and value:
                args.append(f"--{key}")
            else:
                if style == "gnu":
                    args.extend([f"--{key}", str(value)])
                else:  # equals style
                    args.append(f"--{key}={value}")
        return args

    def to_compact_args(self):
        """
        Convert parameters to compact representation for mermaid.

        Returns:
            list: List of command line argument strings
        """
        args = []
        for key, value in self._params.items():
            args.extend([f"{key}:", str(value)])
        return args

    @classmethod
    def from_cli_args(cls, args: List[str]) -> "Params":
        """
        Create Params from command line arguments.
        Supports:
        - Long options: --key value and --key=value
        - Short options: -k value and -k=value
        - Implicit flags: --key and -k (True)

        Args:
            args (list): List of command line argument strings

        Returns:
            Params: New Params instance
        """
        params = {}
        i = 0
        while i < len(args):
            arg = args[i]

            # If arg contains a space inside itself ("-a 0")
            if " " in arg:
                first_part, second_part = arg.split(maxsplit=1)
                if first_part.startswith("--") or first_part.startswith("-"):
                    prefix_len = 2 if first_part.startswith("--") else 1
                    key = first_part[prefix_len:]
                    value = second_part
                    params[key] = value
                i += 1
                continue

            if arg.startswith("--") or arg.startswith("-"):
                # Remove -- or - prefix
                prefix_len = 2 if arg.startswith("--") else 1
                key = arg[prefix_len:]

                # Handle --key=value or -k=value format
                if "=" in key:
                    key, value = key.split("=", 1)
                    params[key] = value
                    i += 1
                    continue

                # Handle --key value or -k value format
                if i + 1 < len(args) and not args[i + 1].startswith("-"):
                    params[key] = args[i + 1]
                    i += 2
                else:
                    # Implicit flags (no value means True)
                    params[key] = True
                    i += 1
            else:
                # Skip non-option arguments
                i += 1

        return cls(params)
