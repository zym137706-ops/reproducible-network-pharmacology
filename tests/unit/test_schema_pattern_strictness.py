"""Tests that the shared schema validator requires a complete match for ``pattern``."""

from __future__ import annotations

import jsonschema
import pytest
from test_docking_protocol import at, synthetic_protocol

from rnp.config import load_schema, schema_validator
from rnp.docking.protocol import validate_protocol
from rnp.errors import InputError


@pytest.mark.parametrize(
    "pattern,matching,rejected",
    [
        ("^abc$", "abc", ["abc\n", "abc\nx", "xabc", "ab"]),
        ("^[0-9a-f]{64}$", "0" * 64, ["0" * 64 + "\n", "0" * 63, "A" * 64]),
        (
            "^[^\\s](?:[^\\t\\r\\n]*[^\\s])?$",
            "abc value",
            ["abc value\n", " abc", "\n"],
        ),
        ("^(foo|bar)$", "bar", ["bar\n", "barx"]),
        ("abc$", "xxabc", ["xxabc\n"]),
        (r"^a\$b$", "a$b", ["a$b\n"]),
        ("(?:^|;)foo(?:;|$)", "a;foo;b", ["foo\n", "a;foo\n"]),
        (r"^[$a]b$", "$b", ["$b\n", "cb"]),
        ("foo|bar$", "foox", ["bar\n"]),
    ],
)
def test_complete_pattern_accepts_every_valid_match_and_rejects_trailing_newlines(
    pattern, matching, rejected
):
    validator = schema_validator({"type": "string", "pattern": pattern})
    assert validator.is_valid(matching)
    for instance in rejected:
        assert not validator.is_valid(instance), (pattern, instance)


def test_alternation_keeping_a_legitimate_substring_match_is_not_refused():
    validator = schema_validator({"type": "string", "pattern": "a|ab$"})
    assert validator.is_valid("ab")
    assert validator.is_valid("ab\n")


def test_pattern_without_an_end_anchor_keeps_search_semantics():
    validator = schema_validator({"type": "string", "pattern": "^[a-z]+"})
    assert validator.is_valid("abc")
    assert validator.is_valid("abc\n")
    assert validator.is_valid("abc-def")


def test_schema_validator_forwards_the_format_checker():
    validator = schema_validator(
        {"type": "string", "format": "date"},
        format_checker=jsonschema.FormatChecker(),
    )
    assert validator.is_valid("2000-01-01")
    assert not validator.is_valid("2000-02-30")


def test_shared_patterns_still_accept_their_valid_spellings():
    version = schema_validator(load_schema("docking_protocol")["$defs"]["version_label"])
    for good in ("synthetic-only-v1", "2000.1-synthetic", "a", "A1.2+3-4_5"):
        assert version.is_valid(good)
    for bad in ("synthetic-only-v1\n", "latest", "", "-synthetic", "a b"):
        assert not version.is_valid(bad)

    text = schema_validator(load_schema("docking_protocol")["$defs"]["non_empty_text"])
    for good in ("x", "x y", "synthetic-only-v1", "a.b+c-d_e"):
        assert text.is_valid(good)
    for bad in ("x\n", " x", "x ", "", "\n"):
        assert not text.is_valid(bad)


def test_protocol_validation_rejects_identifiers_with_a_trailing_newline():
    protocol = at(synthetic_protocol(), ("protocol_version",), "synthetic-only-v1\n")
    with pytest.raises(InputError) as caught:
        validate_protocol(protocol)
    message = "\n".join([caught.value.message, *caught.value.details])
    assert "protocol_version" in message
