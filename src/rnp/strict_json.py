"""Strict decoding for JSON documents that rnp reads back and trusts (stage records, protocols).

Decoding is shared by the stage-state readers and the docking contracts so that a top-level
manifest, a parent-stage audit and a protocol are parsed by one rule set: duplicate keys,
``NaN``/``Infinity`` constants, invalid UTF-8, unpaired surrogates and non-object roots are refused.

Numbers are parsed exactly before they become Python values. A decimal is accepted only when it
is exactly the 64-bit float it parses to, so nothing is rounded, underflowed or overflowed on the
way in; integers stay exact. Accepted decimals are returned as floats, and their shortest
representation is the value that was written, so ``0.125``, ``0.1250`` and ``1.25e-1`` are one
value while an integer ``2`` and a decimal ``2.0`` remain different documents.
"""

from __future__ import annotations

import json
import math
from collections.abc import Mapping
from decimal import MAX_EMAX, MIN_EMIN, Decimal, InvalidOperation, localcontext
from numbers import Number
from typing import Any

from .errors import InputError, describe, safe_text

DECIMAL_DIGITS = 17


class _ExactDecimal(Decimal):
    """A JSON decimal that remembers its source literal for error messages."""

    __slots__ = ("literal",)

    def __new__(cls, token: str) -> _ExactDecimal:
        try:
            value = super().__new__(cls, token)
        except InvalidOperation:
            # An exponent outside the default context range is still a JSON number; keep
            # it so the numeric check can report overflow or underflow at its path.
            with localcontext() as context:
                context.Emax = MAX_EMAX
                context.Emin = MIN_EMIN
                context.traps[InvalidOperation] = False
                value = super().__new__(cls, token)
        value.literal = token
        return value


def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        key.encode("utf-8")  # JSON escapes can introduce unpaired surrogates.
        if key in result:
            raise ValueError(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def _invalid_constant(token: str) -> Any:
    raise ValueError(f"invalid JSON constant {token}")


def _location(path: tuple[Any, ...]) -> str:
    parts = [safe_text(part) if isinstance(part, str) else describe(part) for part in path]
    return ".".join(parts) or "<root>"


def _as_float(value: _ExactDecimal, location: str, problems: list[str]) -> float:
    number = float(value)
    literal = value.literal
    if not math.isfinite(number):
        problems.append(f"{location}: non-finite JSON number {literal}")
    elif value != 0 and number == 0.0:
        problems.append(f"{location}: number {literal} underflows to zero as a 64-bit float")
    elif Decimal(repr(number)) != value:
        problems.append(
            f"{location}: number {literal} is not exactly representable as a 64-bit float; "
            f"write it with at most {DECIMAL_DIGITS} significant digits"
        )
    return number


def _settle(value: Any, path: tuple[Any, ...], problems: list[str]) -> Any:
    """Replace every exact decimal below ``value`` by the float it must equal."""
    if isinstance(value, _ExactDecimal):
        return _as_float(value, _location(path), problems)
    if isinstance(value, str):
        value.encode("utf-8")
    if isinstance(value, dict):
        return {key: _settle(item, (*path, key), problems) for key, item in value.items()}
    if isinstance(value, list):
        return [_settle(item, (*path, index), problems) for index, item in enumerate(value)]
    return value


def decode_object(raw: bytes, where: str) -> dict[str, Any]:
    """Decode one strict UTF-8 JSON object or raise :class:`InputError` naming ``where``."""
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise InputError(f"{where} is not UTF-8: {exc}") from exc
    try:
        document = json.loads(
            text,
            object_pairs_hook=_unique_object,
            parse_constant=_invalid_constant,
            parse_float=_ExactDecimal,
        )
    except (ValueError, RecursionError, InvalidOperation) as exc:
        raise InputError(
            f"{where} is not strict JSON",
            details=[str(exc)],
        ) from exc
    if not isinstance(document, dict):
        raise InputError(
            f"{where} must contain one JSON object",
            details=["<root>: expected object"],
        )
    problems: list[str] = []
    try:
        settled = _settle(document, (), problems)
    except (RecursionError, UnicodeEncodeError) as exc:
        raise InputError(f"{where} is not strict JSON", details=[str(exc)]) from exc
    if problems:
        raise InputError(f"{where} is not strict JSON", details=problems)
    return settled


def number_problems(value: Any, path: tuple[Any, ...] = ()) -> list[str]:
    """Refuse what cannot be part of a JSON document.

    Applies the decoder's number rule to a mapping that was built in Python instead of being
    read from a file: non-finite floats and numbers that are neither JSON integers nor doubles
    (``Decimal``, ``Fraction``, complex and other scalar types) are refused with their path, as
    are non-string object keys. Booleans are JSON booleans and are left to the schema.
    """
    if isinstance(value, bool) or value is None or isinstance(value, str):
        return []
    if isinstance(value, float):
        if math.isfinite(value):
            return []
        return [f"{_location(path)}: non-finite number is not valid JSON"]
    if isinstance(value, int):
        return []
    if isinstance(value, Number):
        return [
            f"{_location(path)}: numbers must be JSON integers or finite doubles; "
            f"got {type(value).__name__}"
        ]
    if isinstance(value, dict):
        problems: list[str] = []
        for key, item in value.items():
            if not isinstance(key, str):
                problems.append(f"{_location(path)}: JSON object keys must be strings")
                continue
            problems.extend(number_problems(item, (*path, key)))
        return problems
    if isinstance(value, list):
        return [
            problem
            for index, item in enumerate(value)
            for problem in number_problems(item, (*path, index))
        ]
    return []


def oversized_numbers(value: Any, path: str) -> list[str]:
    """Locate integers outside the finite double range before schema error rendering.

    Every rnp record is written back as JSON and compared as 64-bit floats, and
    ``repr`` of such an integer raises before a schema library can phrase its own
    error.  Readers call this guard first so the path is reported as an expected
    error.  Non-string object keys are reported at their parent path.
    """
    if isinstance(value, Mapping):
        if any(not isinstance(key, str) for key in value):
            return [f"{path}: expected string object keys"]
        return [
            issue
            for key, item in value.items()
            for issue in oversized_numbers(item, f"{path}.{safe_text(key)}")
        ]
    if isinstance(value, (list, tuple)):
        return [
            issue
            for index, item in enumerate(value)
            for issue in oversized_numbers(item, f"{path}[{index}]")
        ]
    if isinstance(value, int) and not isinstance(value, bool):
        try:
            float(value)
        except OverflowError:
            return [f"{path}: integer exceeds the finite floating-point range"]
    return []


__all__ = ["DECIMAL_DIGITS", "decode_object", "number_problems", "oversized_numbers"]
