"""Unit tests for strict JSON decoding and the shared non-JSON number check (F02)."""

from __future__ import annotations

import math
from decimal import Decimal
from fractions import Fraction

import pytest

from rnp.errors import InputError, describe
from rnp.strict_json import decode_object, number_problems, oversized_numbers


def test_decode_object_returns_plain_python_values():
    big = 123456789012345678901234567890
    raw = (
        b'{"big": 123456789012345678901234567890, "negzero": -0.0, '
        b'"shortest": 0.30000000000000004, "int": 2, "decimal": 2.0, '
        b'"flag": true, "nothing": null, "text": "x", "list": [1, 2.5]}'
    )
    document = decode_object(raw, "sample")
    assert document["big"] == big
    assert type(document["big"]) is int
    assert document["negzero"] == 0.0
    assert math.copysign(1.0, document["negzero"]) == -1.0
    assert document["shortest"] == 0.30000000000000004
    assert type(document["shortest"]) is float
    assert document["int"] == 2
    assert type(document["int"]) is int
    assert document["decimal"] == 2.0
    assert type(document["decimal"]) is float
    assert document["flag"] is True
    assert document["nothing"] is None
    assert document["text"] == "x"
    assert document["list"] == [1, 2.5]


def test_decode_object_accepts_equivalent_decimal_spellings_as_one_float():
    raw = b'{"a": 0.125, "b": 0.1250, "c": 1.25e-1}'
    document = decode_object(raw, "sample")
    assert set(document.values()) == {0.125}
    assert all(type(value) is float for value in document.values())


@pytest.mark.parametrize(
    "raw,expected",
    [
        (b'{"a": 1, "a": 2}', "duplicate JSON key 'a'"),
        (b'{"a": {"b": 1, "b": 2}}', "duplicate JSON key 'b'"),
        (b'{"x": NaN}', "invalid JSON constant NaN"),
        (b'{"x": Infinity}', "invalid JSON constant Infinity"),
        (b'{"x": -Infinity}', "invalid JSON constant -Infinity"),
        (b'{"a": {"b": [1, NaN]}}', "invalid JSON constant NaN"),
    ],
)
def test_decode_object_refuses_duplicate_keys_and_nonfinite_constants(raw, expected):
    with pytest.raises(InputError) as caught:
        decode_object(raw, "sample")
    assert caught.value.message == "sample is not strict JSON"
    assert any(expected in detail for detail in caught.value.details)


@pytest.mark.parametrize(
    "raw,expected",
    [
        (b'{"x": 1e400}', "x: non-finite JSON number 1e400"),
        (
            b'{"x": 1e999999999999999999999}',
            "x: non-finite JSON number 1e999999999999999999999",
        ),
        (b'{"a": {"b": -1e400}}', "a.b: non-finite JSON number -1e400"),
        (
            b'{"x": -1e-999999999999999999}',
            "x: number -1e-999999999999999999 underflows to zero as a 64-bit float",
        ),
        (b'{"a": {"b": 1e-400}}', "a.b: number 1e-400 underflows to zero as a 64-bit float"),
        (
            b'{"items": [1, -1e-400]}',
            "items.1: number -1e-400 underflows to zero as a 64-bit float",
        ),
        (
            b'{"x": 14.0000000000000001}',
            "x: number 14.0000000000000001 is not exactly representable as a 64-bit "
            "float; write it with at most 17 significant digits",
        ),
        (
            b'{"a": {"b": 0.12500000000000000001}}',
            "a.b: number 0.12500000000000000001 is not exactly representable as a 64-bit "
            "float; write it with at most 17 significant digits",
        ),
    ],
)
def test_decode_object_refuses_inexact_numbers_with_their_path(raw, expected):
    with pytest.raises(InputError) as caught:
        decode_object(raw, "sample")
    assert caught.value.message == "sample is not strict JSON"
    assert caught.value.details == [expected]


def test_decode_object_reports_every_inexact_number():
    raw = b'{"a": 1e400, "b": 14.0000000000000001}'
    with pytest.raises(InputError) as caught:
        decode_object(raw, "sample")
    assert caught.value.details == [
        "a: non-finite JSON number 1e400",
        "b: number 14.0000000000000001 is not exactly representable as a 64-bit "
        "float; write it with at most 17 significant digits",
    ]


def test_decode_object_refuses_invalid_utf8_and_non_object_roots():
    with pytest.raises(InputError, match="is not UTF-8"):
        decode_object(b'{"a": "\xff"}', "sample")
    for raw in (b"[]", b'"text"', b"12"):
        with pytest.raises(InputError) as caught:
            decode_object(raw, "sample")
        assert caught.value.message == "sample must contain one JSON object"
        assert caught.value.details == ["<root>: expected object"]


def test_decode_object_refuses_malformed_json():
    with pytest.raises(InputError) as caught:
        decode_object(b'{"a": }', "sample")
    assert caught.value.message == "sample is not strict JSON"
    assert caught.value.details


def test_number_problems_accepts_json_values():
    document = {
        "int": 7,
        "big": 123456789012345678901234567890,
        "float": 0.5,
        "negative_zero": -0.0,
        "flag": True,
        "text": "x",
        "nothing": None,
        "items": [1, 2.5, {"nested": False}],
    }
    assert number_problems(document) == []
    assert number_problems([1, "a", None, True, {"x": 2.0}]) == []
    assert number_problems(3) == []


@pytest.mark.parametrize(
    "value,expected",
    [
        (
            Decimal("0.1"),
            "<root>: numbers must be JSON integers or finite doubles; got Decimal",
        ),
        (
            Fraction(1, 3),
            "<root>: numbers must be JSON integers or finite doubles; got Fraction",
        ),
        (
            complex(1, 0),
            "<root>: numbers must be JSON integers or finite doubles; got complex",
        ),
        (math.nan, "<root>: non-finite number is not valid JSON"),
        (math.inf, "<root>: non-finite number is not valid JSON"),
        (-math.inf, "<root>: non-finite number is not valid JSON"),
    ],
)
def test_number_problems_refuses_non_json_numbers(value, expected):
    assert number_problems(value) == [expected]


def test_number_problems_refuses_nested_values_with_their_path():
    document = {"a": {"b": Decimal("1")}, "items": [1, complex(2, 0)], "flag": True}
    assert number_problems(document) == [
        "a.b: numbers must be JSON integers or finite doubles; got Decimal",
        "items.1: numbers must be JSON integers or finite doubles; got complex",
    ]


def test_number_problems_refuses_non_string_keys_and_honours_a_base_path():
    assert number_problems({1: "x"}) == ["<root>: JSON object keys must be strings"]
    assert number_problems({"a": {1: 2}}) == ["a: JSON object keys must be strings"]
    assert number_problems({"x": Decimal("1")}, ("outer",)) == [
        "outer.x: numbers must be JSON integers or finite doubles; got Decimal"
    ]

def test_describe_renders_printable_values_and_names_the_rest():
    assert describe("x") == "'x'"
    assert describe(7) == "7"
    assert describe(10**5000) == "<int outside printable range>"
    class Unprintable:
        def __repr__(self):
            return repr(self)  # Python-level recursion exhausts the limit inside repr

    assert describe(Unprintable()) == "<Unprintable outside printable range>"


def test_oversized_numbers_is_shared_with_the_docking_readers_and_names_paths():
    from rnp.docking import _numbers

    assert _numbers.oversized_numbers is oversized_numbers
    largest_double = 2**1024 - 2**971  # exactly sys.float_info.max as an integer
    assert oversized_numbers(largest_double, "doc") == []
    assert oversized_numbers(largest_double + 2**971, "doc") == [
        "doc: integer exceeds the finite floating-point range"
    ]
    assert oversized_numbers({"a": [1, True, -(10**400)]}, "doc") == [
        "doc.a[2]: integer exceeds the finite floating-point range"
    ]
    assert oversized_numbers({10**5000: 1}, "doc") == ["doc: expected string object keys"]


def test_number_problems_renders_the_parent_path_of_an_unprintable_key():
    assert number_problems({"a": {10**5000: 1}}) == ["a: JSON object keys must be strings"]


def test_numeric_guards_escape_lone_surrogate_keys_in_paths():
    document = {"ok": {"\ud800": float("nan")}, "\udfff": 10**400}
    numeric = number_problems(document)
    oversized = oversized_numbers(document, "candidate")
    assert len(numeric) == 1 and len(oversized) == 1
    assert "candidate" not in numeric[0]
    for text in (*numeric, *oversized):
        text.encode("utf-8")
        assert "\\u" in text
