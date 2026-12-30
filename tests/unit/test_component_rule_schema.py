"""Schema contract tests for ``dock_component_rule``.

These examples are synthetic. They test the closed rule document shape only; runtime rule
loading, identity binding and per-instance matching live in ``rnp.docking.components``.
"""

from __future__ import annotations

import copy

import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema, validate_document
from rnp.errors import ConfigError

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
SCHEMA = "dock_component_rule"
CATEGORIES = ("water", "metal", "cofactor", "other_ligand")


def problems(instance: dict) -> list[str]:
    validator = Draft202012Validator(load_schema(SCHEMA))
    return [error.message for error in validator.iter_errors(instance)]


def at(document: dict, path: tuple, value):
    out = copy.deepcopy(document)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


def without(document: dict, path: tuple):
    out = copy.deepcopy(document)
    node = out
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return out


def sample_rule(category: str = "water") -> dict:
    comp_ids = {"water": "HOH", "metal": "ZN", "cofactor": "COF", "other_ligand": "LIG"}
    comp_id = comp_ids.get(category, "GEN")
    if category == "cofactor":
        comp_id_rules = [
            {
                "comp_id": "COF",
                "decision": "kept",
                "reason": "synthetic critical cofactor",
                "critical": True,
                "template": "COF-TPL",
            },
            {
                "comp_id": "FAD",
                "decision": "kept",
                "reason": "synthetic optional cofactor",
                "critical": False,
                "template": None,
            },
        ]
        instance_rules = [
            {
                "comp_id": "COF",
                "label_asym_id": "C1",
                "auth_asym_id": "E",
                "auth_seq_num": 301,
                "ins_code": "",
                "decision": "kept",
                "reason": "synthetic explicit cofactor",
                "critical": True,
                "template": "COF-TPL",
            },
            {
                "comp_id": "FAD",
                "label_asym_id": "C3",
                "auth_asym_id": "G",
                "auth_seq_num": 303,
                "ins_code": "A",
                "decision": "blocked",
                "reason": "synthetic blocked cofactor",
                "critical": False,
                "template": None,
            },
        ]
    else:
        comp_id_rules = [
            {
                "comp_id": comp_id,
                "decision": "removed",
                "reason": "synthetic removal",
            }
        ]
        instance_rules = [
            {
                "comp_id": comp_id,
                "label_asym_id": "W" if category == "water" else "L2",
                "auth_asym_id": "W" if category == "water" else "D",
                "auth_seq_num": 1 if category == "water" else 502,
                "ins_code": "",
                "decision": "kept",
                "reason": "synthetic instance retention",
            }
        ]
    return {
        "schema_version": "1.0",
        "rule_id": f"synthetic-component-{category.replace('_', '-')}",
        "rule_version": "2000.1-synthetic",
        "category": category,
        "comp_id_rules": comp_id_rules,
        "instance_rules": instance_rules,
    }


def assert_refused(document: dict) -> None:
    assert problems(document), "mutation did not invalidate the rule document"
    with pytest.raises(ConfigError):
        validate_document(document, SCHEMA, "test")


# --- schema metadata and vocabulary -------------------------------------------------------------
def test_schema_is_closed_draft_2020_12_with_repository_metadata():
    schema = load_schema(SCHEMA)
    Draft202012Validator.check_schema(schema)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"] == f"{BASE_ID}{SCHEMA}.schema.json"
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert schema["title"] and schema["description"]
    assert schema["required"] == list(schema["properties"])


def test_rule_vocabularies_and_cofactor_conditional_are_explicit():
    schema = load_schema(SCHEMA)
    assert schema["properties"]["schema_version"] == {"const": "1.0"}
    assert schema["properties"]["category"]["enum"] == list(CATEGORIES)
    for field in ("rule_id", "rule_version"):
        field_schema = schema["properties"][field]
        assert field_schema["not"] == {
            "enum": ["latest", "any", "unknown", "unspecified"]
        }
    defs = schema["$defs"]
    assert defs["general_comp_id_rule"]["required"] == ["comp_id", "decision", "reason"]
    assert defs["general_comp_id_rule"]["additionalProperties"] is False
    assert defs["cofactor_comp_id_rule"]["required"] == [
        "comp_id",
        "decision",
        "reason",
        "critical",
        "template",
    ]
    assert defs["cofactor_comp_id_rule"]["additionalProperties"] is False
    assert defs["general_instance_rule"]["required"] == [
        "comp_id",
        "decision",
        "reason",
        "label_asym_id",
        "auth_asym_id",
        "auth_seq_num",
        "ins_code",
    ]
    assert defs["general_instance_rule"]["additionalProperties"] is False
    assert defs["cofactor_instance_rule"]["required"] == [
        "comp_id",
        "decision",
        "reason",
        "label_asym_id",
        "auth_asym_id",
        "auth_seq_num",
        "ins_code",
        "critical",
        "template",
    ]
    assert defs["cofactor_instance_rule"]["additionalProperties"] is False
    assert defs["nullable_text"]["oneOf"] == [
        {"$ref": "#/$defs/text"},
        {"type": "null"},
    ]
    conditional = schema["allOf"][0]
    assert conditional["if"]["properties"]["category"]["const"] == "cofactor"
    assert conditional["then"]["properties"]["comp_id_rules"]["items"] == {
        "$ref": "#/$defs/cofactor_comp_id_rule"
    }
    assert conditional["then"]["properties"]["instance_rules"]["items"] == {
        "$ref": "#/$defs/cofactor_instance_rule"
    }
    assert conditional["else"]["properties"]["comp_id_rules"]["items"] == {
        "$ref": "#/$defs/general_comp_id_rule"
    }
    assert conditional["else"]["properties"]["instance_rules"]["items"] == {
        "$ref": "#/$defs/general_instance_rule"
    }


# --- valid documents ----------------------------------------------------------------------------
@pytest.mark.parametrize("category", CATEGORIES)
def test_valid_rule_documents_for_every_category_pass_both_validators(category):
    document = sample_rule(category)
    assert problems(document) == []
    validate_document(document, SCHEMA, "test")
    assert document["comp_id_rules"] and document["instance_rules"]


def test_cofactor_entries_accept_null_and_text_templates():
    document = sample_rule("cofactor")
    assert document["comp_id_rules"][0]["template"] == "COF-TPL"
    assert document["comp_id_rules"][1]["template"] is None
    assert document["instance_rules"][0]["template"] == "COF-TPL"
    assert document["instance_rules"][1]["template"] is None
    assert problems(document) == []
    validate_document(document, SCHEMA, "test")

    both_null = copy.deepcopy(document)
    both_null["instance_rules"][0]["template"] = None
    validate_document(both_null, SCHEMA, "test")


def test_empty_rule_arrays_are_valid():
    for category in CATEGORIES:
        document = at(sample_rule(category), ("comp_id_rules",), [])
        document["instance_rules"] = []
        assert problems(document) == []
        validate_document(document, SCHEMA, "test")


# --- invalid documents --------------------------------------------------------------------------
BAD_RULE_DOCUMENTS = []


def _add(label: str, document: dict) -> None:
    BAD_RULE_DOCUMENTS.append(pytest.param(document, id=label))


_water = sample_rule("water")
_cofactor = sample_rule("cofactor")

_add("extra-top-level-key", at(_water, ("extra",), "not allowed"))
_add("extra-comp-entry-key", at(_water, ("comp_id_rules", 0, "extra"), "x"))
_add("extra-instance-entry-key", at(_water, ("instance_rules", 0, "extra"), "x"))

for _key in (
    "schema_version",
    "rule_id",
    "rule_version",
    "category",
    "comp_id_rules",
    "instance_rules",
):
    _add(f"missing-top-level-{_key}", without(_water, (_key,)))

for _key in ("comp_id", "decision", "reason"):
    _add(f"water-comp-rule-missing-{_key}", without(_water, ("comp_id_rules", 0, _key)))

for _key in (
    "comp_id",
    "decision",
    "reason",
    "label_asym_id",
    "auth_asym_id",
    "auth_seq_num",
    "ins_code",
):
    _add(
        f"water-instance-rule-missing-{_key}",
        without(_water, ("instance_rules", 0, _key)),
    )

for _key in ("critical", "template"):
    _add(
        f"cofactor-comp-rule-missing-{_key}",
        without(_cofactor, ("comp_id_rules", 0, _key)),
    )
    _add(
        f"cofactor-instance-rule-missing-{_key}",
        without(_cofactor, ("instance_rules", 0, _key)),
    )

for _value in ("latest", "unknown", "any", "unspecified", ""):
    _add(f"bad-rule-id-{_value or 'empty'}", at(_water, ("rule_id",), _value))
    _add(
        f"bad-rule-version-{_value or 'empty'}",
        at(_water, ("rule_version",), _value),
    )

for _value in ("native_control", "protein", "Water", ""):
    _add(f"bad-category-{_value or 'empty'}", at(_water, ("category",), _value))

for _value in ("HO-H", "", "HOH ", "H OH"):
    _add(
        f"bad-comp-id-{_value or 'empty'!s}",
        at(_water, ("comp_id_rules", 0, "comp_id"), _value),
    )

for _value in ("", " ", " leading", "trailing ", "line\nbreak", "\ttab"):
    _add(
        f"bad-comp-reason-{_value!r}",
        at(_water, ("comp_id_rules", 0, "reason"), _value),
    )
    _add(
        f"bad-instance-reason-{_value!r}",
        at(_water, ("instance_rules", 0, "reason"), _value),
    )

for _value in ("1", True, 1.5, None):
    _add(
        f"bad-auth-seq-num-{_value!r}",
        at(_water, ("instance_rules", 0, "auth_seq_num"), _value),
    )

for _value in ("AB", "1", "a "):
    _add(
        f"bad-ins-code-{_value!r}",
        at(_water, ("instance_rules", 0, "ins_code"), _value),
    )

for _value in ("yes", 0, 1, None):
    _add(
        f"bad-cofactor-critical-{_value!r}",
        at(_cofactor, ("comp_id_rules", 0, "critical"), _value),
    )

_add(
    "general-comp-rule-with-critical",
    at(_water, ("comp_id_rules", 0, "critical"), True),
)
_add(
    "general-comp-rule-with-template",
    at(_water, ("comp_id_rules", 0, "template"), "HOH-TPL"),
)
_add(
    "general-instance-rule-with-critical",
    at(_water, ("instance_rules", 0, "critical"), False),
)
_add(
    "general-instance-rule-with-template",
    at(_water, ("instance_rules", 0, "template"), None),
)

for _value in ("", " ", 5):
    _add(
        f"bad-cofactor-comp-template-{_value!r}",
        at(_cofactor, ("comp_id_rules", 0, "template"), _value),
    )
    _add(
        f"bad-cofactor-instance-template-{_value!r}",
        at(_cofactor, ("instance_rules", 0, "template"), _value),
    )

_add("bad-schema-version", at(_water, ("schema_version",), "2.0"))
_add("bad-comp-decision", at(_water, ("comp_id_rules", 0, "decision"), "separated"))
_add("bad-instance-decision", at(_water, ("instance_rules", 0, "decision"), "separated"))
_add(
    "bad-comp-label-asym",
    at(_water, ("instance_rules", 0, "label_asym_id"), "W-1"),
)
_add(
    "bad-comp-auth-asym",
    at(_water, ("instance_rules", 0, "auth_asym_id"), "W 1"),
)
_add("bad-rule-id-with-space", at(_water, ("rule_id",), "bad id"))
_add("too-long-rule-id", at(_water, ("rule_id",), "a" * 65))


@pytest.mark.parametrize("document", BAD_RULE_DOCUMENTS)
def test_bad_rule_documents_are_refused(document):
    assert_refused(document)


@pytest.mark.parametrize(
    ("path", "value"),
    [
        (("rule_id",), "synthetic-rule\n"),
        (("rule_version",), "2000.1-synthetic\n"),
        (("comp_id_rules", 0, "comp_id"), "HOH\n"),
        (("instance_rules", 0, "ins_code"), "a\n"),
    ],
    ids=["rule-id", "rule-version", "comp-id", "ins-code"],
)
def test_strict_pattern_rejects_trailing_newline(path, value):
    document = at(_water, path, value)
    with pytest.raises(ConfigError):
        validate_document(document, SCHEMA, "test")
