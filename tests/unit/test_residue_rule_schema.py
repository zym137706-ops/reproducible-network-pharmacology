"""Schema contract tests for ``dock_residue_rule``.

These examples are synthetic. They test the closed offline rule document shape only; runtime
identity binding, hashing, duplicate detection and template application live elsewhere.
"""

from __future__ import annotations

import copy

import pytest
from dock_residue_support import component_rule_documents, residue_rule_documents
from jsonschema import Draft202012Validator

from rnp.config import load_schema, schema_validator, validate_document
from rnp.errors import ConfigError

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
SCHEMA = "dock_residue_rule"
DOMAINS = ("alternate_location", "modified_residue", "protonation")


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


def altloc_rule() -> dict:
    return residue_rule_documents()["alternate_location"]


def protonation_rule() -> dict:
    return residue_rule_documents()["protonation"]


def modified_rule() -> dict:
    return residue_rule_documents()["modified_residue"]


def assert_valid(document: dict) -> None:
    assert problems(document) == []
    validate_document(document, SCHEMA, "test")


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


def test_domain_conditionals_and_local_definitions_are_exact():
    schema = load_schema(SCHEMA)
    assert schema["properties"]["domain"]["enum"] == list(DOMAINS)
    assert schema["properties"]["schema_version"] == {"const": "1.0"}
    assert schema["properties"]["rule_id"]["not"] == {
        "enum": ["latest", "any", "unknown", "unspecified"]
    }
    assert schema["properties"]["rule_version"] == {
        "$ref": "#/$defs/version_label"
    }
    assert schema["$defs"]["version_label"]["not"] == {
        "enum": ["latest", "any", "unknown", "unspecified"]
    }
    conditional = schema["allOf"][0]
    assert conditional["if"]["properties"]["domain"]["const"] == "alternate_location"
    assert conditional["then"]["properties"]["templates"] == {"maxItems": 0}
    assert conditional["then"]["properties"]["comp_id_rules"] == {"maxItems": 0}
    assert conditional["then"]["properties"]["instance_rules"]["items"] == {
        "$ref": "#/$defs/altloc_instance_rule"
    }
    assert conditional["else"]["properties"]["comp_id_rules"]["items"] == {
        "$ref": "#/$defs/comp_id_template_rule"
    }
    assert conditional["else"]["properties"]["instance_rules"]["items"] == {
        "$ref": "#/$defs/residue_instance_rule"
    }
    defs = schema["$defs"]
    assert defs["template_definition"]["additionalProperties"] is False
    assert defs["template_definition"]["required"] == [
        "template_id",
        "comp_id",
        "heavy_atoms",
    ]
    assert defs["template_definition"]["properties"]["heavy_atoms"]["minItems"] == 1
    assert defs["template_definition"]["properties"]["heavy_atoms"]["uniqueItems"] is True
    assert defs["comp_id_template_rule"]["additionalProperties"] is False
    assert defs["residue_instance_rule"]["additionalProperties"] is False
    assert defs["altloc_instance_rule"]["additionalProperties"] is False
    assert defs["altloc_instance_rule"]["properties"]["selected_altloc"]["pattern"] == (
        "^[A-Za-z0-9]$"
    )


# --- valid documents ----------------------------------------------------------------------------
def test_fixture_component_rule_document_passes_component_schema():
    documents = component_rule_documents()
    assert list(documents) == ["cofactor"]
    document = documents["cofactor"]
    assert document["comp_id_rules"] == [
        {
            "comp_id": "COF",
            "decision": "kept",
            "reason": "cofactor retained by synthetic rule",
            "critical": True,
            "template": "COF-T",
        }
    ]
    assert document["instance_rules"] == []
    validator = Draft202012Validator(load_schema("dock_component_rule"))
    assert list(validator.iter_errors(document)) == []
    validate_document(document, "dock_component_rule", "test")


@pytest.mark.parametrize("domain", DOMAINS)
def test_fixture_residue_rule_documents_pass_both_validators(domain):
    document = residue_rule_documents()[domain]
    assert document["domain"] == domain
    assert document["rule_version"] == "2000.1-synthetic"
    assert_valid(document)


@pytest.mark.parametrize("domain", DOMAINS)
def test_empty_rule_arrays_are_valid(domain):
    document = residue_rule_documents()[domain]
    if domain == "alternate_location":
        document["instance_rules"] = []
    else:
        document["comp_id_rules"] = []
        document["instance_rules"] = []
    assert_valid(document)


def test_non_alternate_domain_accepts_an_empty_template_catalog():
    document = protonation_rule()
    document["templates"] = []
    document["comp_id_rules"] = []
    document["instance_rules"] = []
    assert_valid(document)


@pytest.mark.parametrize(
    ("path", "value"),
    [
        (("rule_id",), "a"),
        (("rule_id",), "R" + "x" * 63),
        (("rule_version",), "2000.1-synthetic+rc1"),
        (("instance_rules", 0, "selected_altloc"), "9"),
        (("instance_rules", 0, "selected_altloc"), "z"),
        (("instance_rules", 0, "label_asym_id"), "Chain9"),
    ],
    ids=[
        "short-rule-id",
        "max-rule-id",
        "version-plus",
        "numeric-altloc",
        "letter-altloc",
        "alphanumeric-chain",
    ],
)
def test_valid_identifier_and_altloc_boundaries(path, value):
    document = altloc_rule()
    if value == "9" and path[-1] == "selected_altloc":
        document["instance_rules"][0]["selected_altloc"] = value
    else:
        document = at(document, path, value)
    assert_valid(document)


@pytest.mark.parametrize(
    ("path", "value"),
    [
        (("templates", 0, "template_id"), "T"),
        (("templates", 0, "template_id"), "x" * 64),
        (("templates", 0, "comp_id"), "A1"),
        (("templates", 0, "comp_id"), "ABCDEFGH"),
        (("templates", 0, "heavy_atoms"), ["SE"]),
        (("templates", 0, "heavy_atoms"), ["C1", "O1"]),
    ],
    ids=[
        "short-template-id",
        "max-template-id",
        "short-comp-id",
        "max-comp-id",
        "selenium-atom-name",
        "multiple-heavy-atoms",
    ],
)
def test_valid_template_boundaries(path, value):
    document = modified_rule()
    document = at(document, path, value)
    assert_valid(document)


# --- invalid documents --------------------------------------------------------------------------
BAD_RULE_DOCUMENTS = []


def _add(label: str, document: dict) -> None:
    BAD_RULE_DOCUMENTS.append(pytest.param(document, id=label))


_alt = altloc_rule()
_alt_empty = altloc_rule()
_alt_empty["instance_rules"] = []
_proton = protonation_rule()
_modified = modified_rule()

_add("extra-top-level-key", at(_alt, ("extra",), "not allowed"))
for _key in (
    "schema_version",
    "rule_id",
    "rule_version",
    "domain",
    "templates",
    "comp_id_rules",
    "instance_rules",
):
    _add(f"missing-top-level-{_key}", without(_alt, (_key,)))

_add(
    "alternate-location-with-template",
    at(
        _alt,
        ("templates",),
        [
            {
                "template_id": "ALT-T",
                "comp_id": "SER",
                "heavy_atoms": ["OG"],
            }
        ],
    ),
)
_add(
    "alternate-location-with-comp-id-rule",
    at(
        _alt,
        ("comp_id_rules",),
        [{"comp_id": "SER", "template": "ALT-T"}],
    ),
)
_add(
    "alternate-location-instance-with-template",
    at(
        _alt,
        ("instance_rules", 0),
        {
            "label_asym_id": "A",
            "entity_seq_id": 5,
            "comp_id": "SER",
            "template": "ALT-T",
        },
    ),
)
_add("alternate-rule-extra-instance-key", at(_alt, ("instance_rules", 0, "extra"), 1))
for _key in ("label_asym_id", "entity_seq_id", "comp_id", "selected_altloc"):
    _add(
        f"alternate-rule-missing-{_key}",
        without(_alt, ("instance_rules", 0, _key)),
    )

_add(
    "protonation-comp-rule-extra-key",
    at(_proton, ("comp_id_rules", 0, "extra"), "x"),
)
_add(
    "protonation-template-extra-key",
    at(_proton, ("templates", 0, "extra"), "x"),
)
_add(
    "protonation-instance-extra-key",
    at(_proton, ("instance_rules", 0, "extra"), "x"),
)
_add(
    "modified-instance-with-selected-altloc",
    at(
        _modified,
        ("instance_rules",),
        [
            {
                "label_asym_id": "A",
                "entity_seq_id": 5,
                "comp_id": "MSE",
                "selected_altloc": "A",
            }
        ],
    ),
)

for _domain_name, _document, _key in (
    ("protonation", _proton, "template_id"),
    ("protonation", _proton, "comp_id"),
    ("protonation", _proton, "heavy_atoms"),
):
    _add(
        f"{_domain_name}-template-missing-{_key}",
        without(_document, ("templates", 0, _key)),
    )
for _key in ("comp_id", "template"):
    _add(
        f"protonation-comp-rule-missing-{_key}",
        without(_proton, ("comp_id_rules", 0, _key)),
    )
for _key in ("label_asym_id", "entity_seq_id", "comp_id", "template"):
    _add(
        f"protonation-instance-rule-missing-{_key}",
        without(_proton, ("instance_rules", 0, _key)),
    )

for _value in ("", "protein", "protonation_extra", "Alternate_location"):
    _add(f"bad-domain-{_value or 'empty'}", at(_alt, ("domain",), _value))

_add("bad-schema-version", at(_alt, ("schema_version",), "2.0"))
for _value in ("latest", "any", "unknown", "unspecified", "", "bad id", "a" * 65):
    _label = _value or "empty"
    _add(f"bad-rule-id-{_label}", at(_alt, ("rule_id",), _value))
    _add(f"bad-rule-version-{_label}", at(_alt, ("rule_version",), _value))

for _value in ("", "A-B", "A B", "A_1", "A.B"):
    _add(
        f"bad-alternate-label-asym-{_value!r}",
        at(_alt, ("instance_rules", 0, "label_asym_id"), _value),
    )
    _add(
        f"bad-template-label-asym-{_value!r}",
        at(_proton, ("instance_rules", 0, "label_asym_id"), _value),
    )

for _value in (0, -1, "1", True, False, None):
    _add(
        f"bad-altloc-entity-seq-{_value!r}",
        at(_alt, ("instance_rules", 0, "entity_seq_id"), _value),
    )
    _add(
        f"bad-template-entity-seq-{_value!r}",
        at(_proton, ("instance_rules", 0, "entity_seq_id"), _value),
    )

for _value in ("", "A", "a1", "A-B", "A" * 9):
    _add(
        f"bad-altloc-comp-id-{_value or 'empty'}",
        at(_alt, ("instance_rules", 0, "comp_id"), _value),
    )
    _add(
        f"bad-template-comp-id-{_value or 'empty'}",
        at(_proton, ("instance_rules", 0, "comp_id"), _value),
    )
    _add(
        f"bad-template-catalog-comp-id-{_value or 'empty'}",
        at(_proton, ("templates", 0, "comp_id"), _value),
    )

for _value in ("", "AB", "A-B", "A_B", None, 1):
    _add(
        f"bad-selected-altloc-{_value!r}",
        at(_alt, ("instance_rules", 0, "selected_altloc"), _value),
    )

for _value in ("", " bad", "bad ", "bad id", "a" * 65, None, 1):
    _add(
        f"bad-template-reference-{_value!r}",
        at(_proton, ("instance_rules", 0, "template"), _value),
    )
    _add(
        f"bad-comp-rule-template-reference-{_value!r}",
        at(_proton, ("comp_id_rules", 0, "template"), _value),
    )

for _value in ("", " bad", "bad ", "bad id", "a" * 65, None, 1):
    _add(
        f"bad-template-id-{_value!r}",
        at(_proton, ("templates", 0, "template_id"), _value),
    )

for _value in (
    [],
    ["CA", "CA"],
    ["H"],
    ["HG"],
    ["1H"],
    ["2HG"],
    ["C A"],
    [""],
    [1],
):
    _add(
        f"bad-heavy-atoms-{_value!r}",
        at(_proton, ("templates", 0, "heavy_atoms"), _value),
    )

_add(
    "templates-not-array",
    at(_alt, ("templates",), None),
)
_add(
    "comp-id-rules-not-array",
    at(_alt, ("comp_id_rules",), {}),
)
_add(
    "instance-rules-not-array",
    at(_alt, ("instance_rules",), "rule"),
)
_add(
    "alternate-rule-extra-or-missing-key",
    at(_alt, ("instance_rules", 0), {"comp_id": "SER", "selected_altloc": "A"}),
)
_add(
    "non-alternate-instance-selected-altloc",
    at(
        _proton,
        ("instance_rules", 0),
        {
            "label_asym_id": "A",
            "entity_seq_id": 1,
            "comp_id": "ALA",
            "selected_altloc": "A",
        },
    ),
)
_add("empty-domain", at(_alt, ("domain",), ""))


@pytest.mark.parametrize("document", BAD_RULE_DOCUMENTS)
def test_bad_rule_documents_are_refused(document):
    assert_refused(document)


@pytest.mark.parametrize(
    ("domain", "path", "value"),
    [
        ("alternate_location", ("rule_id",), "residue-altloc\n"),
        ("alternate_location", ("rule_version",), "2000.1-synthetic\n"),
        ("alternate_location", ("instance_rules", 0, "label_asym_id"), "A\n"),
        ("alternate_location", ("instance_rules", 0, "comp_id"), "SER\n"),
        ("alternate_location", ("instance_rules", 0, "selected_altloc"), "A\n"),
        ("protonation", ("templates", 0, "template_id"), "ALA-T\n"),
        ("protonation", ("templates", 0, "comp_id"), "ALA\n"),
        ("protonation", ("templates", 0, "heavy_atoms", 0), "N\n"),
        ("protonation", ("instance_rules", 0, "template"), "ALA-T\n"),
    ],
    ids=[
        "rule-id",
        "rule-version",
        "label-asym",
        "altloc-comp-id",
        "selected-altloc",
        "template-id",
        "template-comp-id",
        "heavy-atom",
        "instance-template",
    ],
)
def test_strict_pattern_rejects_trailing_newline(domain, path, value):
    document = residue_rule_documents()[domain]
    document = at(document, path, value)
    assert list(schema_validator(load_schema(SCHEMA)).iter_errors(document))
    with pytest.raises(ConfigError):
        validate_document(document, SCHEMA, "test")
