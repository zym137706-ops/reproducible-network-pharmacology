"""Configuration loading and JSON-Schema validation."""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import jsonschema
import yaml
from jsonschema.exceptions import ValidationError

from .errors import ConfigError, describe, safe_text
from .strict_json import number_problems, oversized_numbers

#: Schemas live at the repository root during development and are force-included
#: into the wheel under ``rnp/schemas`` at build time (see pyproject.toml).
_SCHEMA_CACHE: dict[str, dict[str, Any]] = {}


def schema_dir() -> Path:
    """Return the directory that holds the JSON Schemas."""
    packaged = Path(__file__).resolve().parent / "schemas"
    if packaged.is_dir():
        return packaged
    return Path(__file__).resolve().parents[2] / "schemas"


def load_schema(name: str) -> dict[str, Any]:
    """Load ``schemas/<name>.schema.json`` (cached)."""
    if name not in _SCHEMA_CACHE:
        path = schema_dir() / f"{name}.schema.json"
        if not path.is_file():
            raise ConfigError(f"schema not found: {path}")
        _SCHEMA_CACHE[name] = json.loads(path.read_text(encoding="utf-8"))
    return _SCHEMA_CACHE[name]


def _strict_end_anchors(pattern: str) -> str:
    """Return ``pattern`` with every unescaped ``$`` anchor replaced by Python ``\\Z``.

    Python's ``$`` also matches just before a trailing newline, so ``"abc\\n"`` would satisfy
    ``^abc$``. JSON Schema patterns follow ECMA-262, where ``$`` without the multiline flag
    matches only at the end of the input. ``\\Z`` is Python's strict end-of-input anchor and
    stays correct inside groups and alternations; escaped ``\\$`` and ``$`` inside a character
    class remain literals.
    """
    out: list[str] = []
    in_class = False
    index = 0
    while index < len(pattern):
        char = pattern[index]
        if char == "\\":
            out.append(char)
            if index + 1 < len(pattern):
                out.append(pattern[index + 1])
                index += 2
            else:
                index += 1
            continue
        if char == "[" and not in_class:
            in_class = True
            out.append(char)
        elif char == "]" and in_class:
            in_class = False
            out.append(char)
        elif char == "$" and not in_class:
            out.append(r"\Z")
        else:
            out.append(char)
        index += 1
    return "".join(out)


def _complete_pattern(validator, pattern: str, instance: Any, schema: Any):
    """``pattern`` keyword with Python's trailing-newline leniency removed.

    JSON Schema patterns follow ECMA-262, where ``$`` without the multiline flag matches only
    at the end of the input; Python's ``$`` also matches before a final newline. Every
    unescaped ``$`` anchor is therefore evaluated as a strict end-of-input anchor while
    search semantics for the rest of the pattern are preserved.
    """
    if not validator.is_type(instance, "string"):
        return
    if re.search(_strict_end_anchors(pattern), instance) is None:
        yield ValidationError(f"{instance!r} does not match {pattern!r}")


CompletePatternDraft202012Validator = jsonschema.validators.extend(
    jsonschema.Draft202012Validator, {"pattern": _complete_pattern}
)


def schema_validator(
    schema: dict[str, Any], *, format_checker: jsonschema.FormatChecker | None = None
) -> jsonschema.protocols.Validator:
    """Build the validator rnp uses for ``schema``.

    ``pattern`` requires a complete match (see :func:`_complete_pattern`); ``format_checker``
    is passed through unchanged. Every schema rnp validates goes through this factory so that
    no validation site is more lenient than another.
    """
    validator_class = jsonschema.validators.validator_for(schema)
    if validator_class is jsonschema.Draft202012Validator:
        validator_class = CompletePatternDraft202012Validator
    return validator_class(schema, format_checker=format_checker)


def _unrenderable_details(document: Any, what: str, error: BaseException) -> list[str]:
    """Name the values that stopped schema errors from being rendered."""
    try:
        found = sorted(
            set(
                number_problems(document, ())
                + oversized_numbers(document, "<root>")
            )
        )
    except RecursionError:
        found = []
    if found:
        return [f"{what}: {item}" for item in found]
    return [
        f"{what}: <root>: schema errors could not be rendered ({type(error).__name__})"
    ]


def validate_document(document: Any, schema_name: str, what: str) -> None:
    """Validate ``document`` against a schema, raising an actionable error.

    The schema library phrases its own messages with ``repr``.  An integer too large
    to print, a mixed-type object key or a nesting depth past the recursion limit
    would therefore escape as a bare ``ValueError``/``TypeError``/``RecursionError``
    before this function could report the schema problem.  Such failures are
    converted to a ``ConfigError`` that names the offending path.
    """
    schema = load_schema(schema_name)
    validator = schema_validator(schema, format_checker=jsonschema.FormatChecker())
    try:
        errors = sorted(validator.iter_errors(document), key=lambda e: list(e.absolute_path))
        details = []
        for err in errors:
            location = ".".join(
                safe_text(part) if isinstance(part, str) else describe(part)
                for part in err.absolute_path
            ) or "<root>"
            details.append(f"{what}: {location}: {err.message}")
    except (TypeError, ValueError, RecursionError, OverflowError) as error:
        raise ConfigError(
            f"{what} does not match {schema_name}.schema.json",
            details=_unrenderable_details(document, what, error),
        ) from error
    if details:
        raise ConfigError(f"{what} does not match {schema_name}.schema.json", details=details)


@dataclass(frozen=True)
class RunConfig:
    """A validated run configuration plus the information needed to re-run it."""

    path: Path
    raw: bytes
    data: dict[str, Any]

    @property
    def sha256(self) -> str:
        return hashlib.sha256(self.raw).hexdigest()

    @property
    def base_dir(self) -> Path:
        return self.path.parent

    def resolve(self, value: str) -> Path:
        """Resolve a config path relative to the config file, not the CWD."""
        candidate = Path(value)
        return candidate if candidate.is_absolute() else (self.base_dir / candidate).resolve()

    @property
    def project(self) -> str:
        return self.data["project"]

    @property
    def species(self) -> str:
        return self.data["species"]

    @property
    def output_dir(self) -> Path:
        return self.resolve(self.data["outputs"]["dir"])

    def input_path(self, key: str) -> Path:
        return self.resolve(self.data["inputs"][key])


def load_config(path: str | Path) -> RunConfig:
    """Read, parse and validate a run config (YAML or JSON)."""
    config_path = Path(path).resolve()
    if not config_path.is_file():
        raise ConfigError(f"config not found: {config_path}")
    raw = config_path.read_bytes()
    try:
        data = yaml.safe_load(raw.decode("utf-8-sig"))
    except (UnicodeDecodeError, yaml.YAMLError, ValueError) as exc:
        # ValueError also covers integers past sys.get_int_max_str_digits(), which the
        # YAML constructor refuses before any schema sees them.
        raise ConfigError(f"cannot parse config {config_path.name}: {exc}") from exc
    if not isinstance(data, dict):
        raise ConfigError(f"config {config_path.name} must be a mapping")
    validate_document(data, "run", f"config {config_path.name}")
    return RunConfig(path=config_path, raw=raw, data=data)
