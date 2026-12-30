"""Schema contract tests for ``dock_component_decisions``.

The records here are synthetic hand-built examples that exercise the closed schema only. The
runtime semantic guards and full replay are tested elsewhere against the library.
"""

from __future__ import annotations

import copy
import hashlib

import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema, validate_document
from rnp.errors import ConfigError

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
SCHEMA = "dock_component_decisions"
CATEGORIES = ("water", "metal", "cofactor", "native_control", "other_ligand")
REASON_CODES = [
    "assembly_blocked",
    "component_decision_blocked",
    "component_rule_coverage_missing",
    "component_rule_duplicate",
    "component_rule_hash_mismatch",
    "component_rule_invalid",
    "component_rule_missing",
    "critical_cofactor_unexpressed",
    "multiple_models",
    "native_control_absent",
    "no_retained_protein_chain",
    "symmetry_expansion_required",
]
RECEPTOR_ID = "REC-0123456789ab"
PROTOCOL_ID = "PROT-" + "d" * 64


def problems(instance: dict) -> list[str]:
    validator = Draft202012Validator(load_schema(SCHEMA))
    return [error.message for error in validator.iter_errors(instance)]


def at(record: dict, path: tuple, value):
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


def without(record: dict, path: tuple):
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return out


def changed(record: dict, *edits: tuple[tuple, object]) -> dict:
    out = copy.deepcopy(record)
    for path, value in edits:
        node = out
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = value
    return out


def rule_ref(category: str = "water") -> dict:
    digest = hashlib.sha256(f"synthetic-decision-rule-{category}".encode()).hexdigest()
    return {
        "rule_id": f"synthetic-component-{category.replace('_', '-')}",
        "rule_version": "2000.1-synthetic",
        "content_sha256": digest,
    }


def row(
    comp_id: str,
    label_asym_id: str,
    auth_asym_id: str,
    auth_seq_num: int,
    decision: str,
    policy: str,
    *,
    rule: dict | None = None,
    ins_code: str = "",
    reason: str = "synthetic component decision",
) -> dict:
    return {
        "comp_id": comp_id,
        "label_asym_id": label_asym_id,
        "auth_asym_id": auth_asym_id,
        "auth_seq_num": auth_seq_num,
        "ins_code": ins_code,
        "decision": decision,
        "reason": reason,
        "policy": policy,
        "rule": rule,
    }


def native_row(decision: str = "separated") -> dict:
    return {
        "comp_id": "LIG",
        "label_asym_id": "L",
        "auth_asym_id": "C",
        "auth_seq_num": 501,
        "ins_code": "",
        "decision": decision,
        "reason": "native control separated from docking receptor and retained separately",
        "policy": "extract_separately",
        "rule": None,
    }


def retained_chains() -> list[dict]:
    return [
        {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"},
        {"entity_id": "1", "label_asym_id": "B", "auth_asym_id": "B"},
    ]


def decided_record() -> dict:
    return {
        "schema_version": "1.0",
        "receptor_id": RECEPTOR_ID,
        "pdb_id": "9ZZZ",
        "assembly_id": "1",
        "protocol_id": PROTOCOL_ID,
        "status": "decided",
        "source": {
            "acquisition_id": "20261224T000000Z_componenttest",
            "acquisition_record_sha256": "b" * 64,
            "structure_file": {"file": "9ZZZ/9ZZZ.cif", "sha256": "c" * 64},
            "model_count": 1,
            "requires_symmetry_expansion": False,
        },
        "native_control_target": {"comp_id": "LIG", "label_asym_id": "L"},
        "retained_protein_chains": retained_chains(),
        "component_classes": [
            {"comp_id": "COF", "category": "cofactor"},
            {"comp_id": "FAD", "category": "cofactor"},
            {"comp_id": "HOH", "category": "water"},
            {"comp_id": "LIG", "category": "other_ligand"},
            {"comp_id": "ZN", "category": "metal"},
        ],
        "component_decisions": {
            "water": [
                row(
                    "HOH",
                    "W",
                    "W",
                    1,
                    "removed",
                    "explicit_per_component",
                    rule=rule_ref("water"),
                )
            ],
            "metal": [row("ZN", "M", "M", 201, "kept", "retain_all")],
            "cofactor": [
                row(
                    "COF",
                    "C1",
                    "E",
                    301,
                    "kept",
                    "explicit_per_component",
                    rule=rule_ref("cofactor"),
                )
            ],
            "native_control": [native_row()],
            "other_ligand": [row("LIG", "L2", "D", 502, "removed", "remove_all")],
        },
        "reason_codes": [],
    }


def blocked_component_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["reason_codes"] = ["component_decision_blocked"]
    record["component_decisions"]["water"][0]["decision"] = "blocked"
    return record


def assembly_blocked_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["retained_protein_chains"] = []
    record["component_decisions"] = {category: [] for category in CATEGORIES}
    record["reason_codes"] = ["assembly_blocked", "no_retained_protein_chain"]
    return record


def native_absent_blocked_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["component_decisions"] = {category: [] for category in CATEGORIES}
    record["reason_codes"] = ["native_control_absent"]
    return record


def assert_refused(document: dict) -> None:
    assert problems(document), "mutation did not invalidate the decision record"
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


def test_reason_codes_and_closed_shapes_are_exact():
    schema = load_schema(SCHEMA)
    assert schema["$defs"]["reason_code"]["enum"] == REASON_CODES
    assert REASON_CODES == sorted(REASON_CODES)
    assert len(REASON_CODES) == 12
    decisions = schema["properties"]["component_decisions"]["properties"]
    assert list(decisions) == list(CATEGORIES)
    for category in CATEGORIES:
        assert decisions[category]["items"]["$ref"] == (
            "#/$defs/native_control_decision"
            if category == "native_control"
            else "#/$defs/component_decision"
        )
    decision_def = schema["$defs"]["component_decision"]
    assert decision_def["required"] == [
        "comp_id",
        "label_asym_id",
        "auth_asym_id",
        "auth_seq_num",
        "ins_code",
        "decision",
        "reason",
        "policy",
        "rule",
    ]
    native_def = schema["$defs"]["native_control_decision"]
    assert native_def["properties"]["decision"]["enum"] == ["separated", "blocked"]
    assert native_def["properties"]["policy"] == {"const": "extract_separately"}
    assert native_def["properties"]["rule"] == {"type": "null"}
    assert schema["$defs"]["rule_reference"]["required"] == [
        "rule_id",
        "rule_version",
        "content_sha256",
    ]


# --- valid records ------------------------------------------------------------------------------
def test_decided_record_with_all_categories_and_policies_passes():
    record = decided_record()
    assert problems(record) == []
    validate_document(record, SCHEMA, "test")
    assert record["component_decisions"]["water"][0]["policy"] == "explicit_per_component"
    assert record["component_decisions"]["metal"][0]["policy"] == "retain_all"
    assert record["component_decisions"]["other_ligand"][0]["policy"] == "remove_all"
    assert record["component_decisions"]["native_control"][0]["decision"] == "separated"


def test_blocked_component_record_passes():
    record = blocked_component_record()
    assert problems(record) == []
    validate_document(record, SCHEMA, "test")


@pytest.mark.parametrize(
    "record",
    [assembly_blocked_record(), native_absent_blocked_record()],
    ids=["assembly-blocked", "native-control-absent"],
)
def test_blocked_empty_record_passes(record):
    assert problems(record) == []
    validate_document(record, SCHEMA, "test")


def test_every_top_level_key_is_required():
    record = decided_record()
    for key in record:
        assert problems(without(record, (key,))), key


NESTED_OBJECTS = [
    ("source", ("source",)),
    ("structure-file", ("source", "structure_file")),
    ("native-control-target", ("native_control_target",)),
    ("retained-chain", ("retained_protein_chains", 0)),
    ("component-class", ("component_classes", 0)),
    ("component-decision", ("component_decisions", "water", 0)),
    ("native-decision", ("component_decisions", "native_control", 0)),
    ("rule-reference", ("component_decisions", "water", 0, "rule")),
]


@pytest.mark.parametrize("label,path", NESTED_OBJECTS, ids=[item[0] for item in NESTED_OBJECTS])
def test_nested_objects_are_closed_and_require_every_key(label, path):
    record = decided_record()
    node = record
    for key in path:
        node = node[key]
    for key in node:
        missing = copy.deepcopy(record)
        parent = missing
        for part in path:
            parent = parent[part]
        del parent[key]
        assert problems(missing), (*path, key)
    extra = copy.deepcopy(record)
    parent = extra
    for part in path:
        parent = parent[part]
    parent["extra"] = "not allowed"
    assert problems(extra), (*path, "extra")


# --- invalid records ----------------------------------------------------------------------------
BAD_DECISIONS = []


def _add(label: str, document: dict) -> None:
    BAD_DECISIONS.append(pytest.param(document, id=label))


_base = decided_record()
_blocked = blocked_component_record()
_assembly_blocked = assembly_blocked_record()
_native_absent = native_absent_blocked_record()

_add("status-prepared", at(_base, ("status",), "prepared"))
_add(
    "decided-with-blocked-row",
    at(_base, ("component_decisions", "water", 0, "decision"), "blocked"),
)
_add("decided-with-reason-codes", at(_base, ("reason_codes",), ["assembly_blocked"]))
_add("decided-with-empty-native-control",
     at(_base, ("component_decisions", "native_control"), []))
_add("decided-with-empty-retained", at(_base, ("retained_protein_chains",), []))
_add("blocked-with-empty-reason-codes", at(_blocked, ("reason_codes",), []))
_add(
    "blocked-row-without-component-code",
    at(_blocked, ("reason_codes",), ["assembly_blocked"]),
)
_add(
    "component-code-without-blocked-row",
    changed(
        _base,
        (("status",), "blocked"),
        (("reason_codes",), ["component_decision_blocked"]),
    ),
)
_add(
    "native-decision-kept",
    at(_base, ("component_decisions", "native_control", 0, "decision"), "kept"),
)
_add(
    "native-decision-removed",
    at(_base, ("component_decisions", "native_control", 0, "decision"), "removed"),
)
for _policy in ("retain_all", "remove_all", "explicit_per_component"):
    _add(
        f"native-policy-{_policy}",
        at(_base, ("component_decisions", "native_control", 0, "policy"), _policy),
    )
_add(
    "native-rule-non-null",
    at(_base, ("component_decisions", "native_control", 0, "rule"), rule_ref("water")),
)
_add(
    "explicit-row-rule-null",
    at(_base, ("component_decisions", "water", 0, "rule"), None),
)
_add(
    "remove-all-row-rule-non-null",
    at(
        _base,
        ("component_decisions", "other_ligand", 0, "rule"),
        rule_ref("other_ligand"),
    ),
)
_add(
    "retain-all-row-rule-non-null",
    at(_base, ("component_decisions", "metal", 0, "rule"), rule_ref("metal")),
)

for _key in ("rule_id", "rule_version", "content_sha256"):
    _add(
        f"rule-missing-{_key}",
        without(_base, ("component_decisions", "water", 0, "rule", _key)),
    )
for _value in ("", "0" * 63, "A" * 64, "g" * 64):
    _add(
        f"rule-bad-sha-{_value or 'empty'}",
        at(
            _base,
            ("component_decisions", "water", 0, "rule", "content_sha256"),
            _value,
        ),
    )
_add(
    "rule-id-latest",
    at(_base, ("component_decisions", "water", 0, "rule", "rule_id"), "latest"),
)
_add(
    "rule-extra-key",
    at(_base, ("component_decisions", "water", 0, "rule", "note"), "x"),
)

for _value in ("", "PROT-" + "a" * 63, "PROT-" + "A" * 64, "PROTO-" + "a" * 64):
    _add(
        f"bad-protocol-id-{len(_value)}-{_value[:6]}",
        at(_base, ("protocol_id",), _value),
    )
for _value in ("", "REC-0123456789AB", "REC-123", "PAIR-0123456789ab"):
    _add(
        f"bad-receptor-id-{_value or 'empty'}",
        at(_base, ("receptor_id",), _value),
    )
for _value in ("", " 1", "1 ", "a\tb", "a\nb"):
    _add(
        f"bad-assembly-id-{_value!r}",
        at(_base, ("assembly_id",), _value),
    )
for _value in ("9ZZ", "9ZZZZ", "9ZZ-"):
    _add(f"bad-pdb-id-{_value}", at(_base, ("pdb_id",), _value))

_add("bad-schema-version", at(_base, ("schema_version",), "2.0"))
_add("extra-top-level-key", at(_base, ("extra",), 1))
_add("unknown-reason-code", at(_native_absent, ("reason_codes",), ["mystery"]))
_add(
    "duplicate-reason-code",
    at(
        _native_absent,
        ("reason_codes",),
        ["native_control_absent", "native_control_absent"],
    ),
)
_add(
    "two-models-without-code",
    at(_base, ("source", "model_count"), 2),
)
_add(
    "one-model-with-multiple-models-code",
    at(
        _native_absent,
        ("reason_codes",),
        ["multiple_models", "native_control_absent"],
    ),
)
_add(
    "symmetry-without-code",
    at(_base, ("source", "requires_symmetry_expansion"), True),
)
_add(
    "symmetry-code-with-false",
    at(
        _native_absent,
        ("reason_codes",),
        ["native_control_absent", "symmetry_expansion_required"],
    ),
)
_add(
    "empty-retained-without-code",
    at(_assembly_blocked, ("reason_codes",), ["assembly_blocked"]),
)
_add(
    "retained-with-no-retained-code",
    at(
        _native_absent,
        ("reason_codes",),
        ["native_control_absent", "no_retained_protein_chain"],
    ),
)

for _value in (0, -1, "1", 1.5, True):
    _add(f"bad-model-count-{_value!r}", at(_base, ("source", "model_count"), _value))
for _value in ("true", 0, 1, None):
    _add(
        f"bad-requires-symmetry-{_value!r}",
        at(_base, ("source", "requires_symmetry_expansion"), _value),
    )

_add(
    "duplicate-component-class",
    at(
        _base,
        ("component_classes",),
        [*_base["component_classes"], copy.deepcopy(_base["component_classes"][0])],
    ),
)
_add(
    "native-category-in-component-classes",
    at(_base, ("component_classes", 0, "category"), "native_control"),
)
_add(
    "duplicate-water-row",
    at(
        _base,
        ("component_decisions", "water"),
        [*_base["component_decisions"]["water"],
         copy.deepcopy(_base["component_decisions"]["water"][0])],
    ),
)

for _label, _path in (
    ("source-extra", ("source", "extra")),
    ("structure-file-extra", ("source", "structure_file", "extra")),
    ("native-target-extra", ("native_control_target", "extra")),
    ("retained-chain-extra", ("retained_protein_chains", 0, "extra")),
    ("component-class-extra", ("component_classes", 0, "extra")),
    ("component-row-extra", ("component_decisions", "water", 0, "extra")),
    ("native-row-extra", ("component_decisions", "native_control", 0, "extra")),
):
    _add(_label, at(_base, _path, "x"))

_add(
    "bad-native-comp-id",
    at(_base, ("component_decisions", "native_control", 0, "comp_id"), "LI-G"),
)
_add(
    "bad-native-label-asym",
    at(_base, ("component_decisions", "native_control", 0, "label_asym_id"), ""),
)
_add(
    "bad-row-ins-code",
    at(_base, ("component_decisions", "water", 0, "ins_code"), "AB"),
)
_add(
    "row-auth-seq-num-string",
    at(_base, ("component_decisions", "water", 0, "auth_seq_num"), "1"),
)
_add(
    "row-auth-seq-num-bool",
    at(_base, ("component_decisions", "water", 0, "auth_seq_num"), True),
)
_add(
    "row-decision-separated",
    at(_base, ("component_decisions", "water", 0, "decision"), "separated"),
)
_add(
    "row-policy-extract-separately",
    at(_base, ("component_decisions", "water", 0, "policy"), "extract_separately"),
)
_add(
    "row-empty-reason",
    at(_base, ("component_decisions", "water", 0, "reason"), " "),
)
_add(
    "component-decisions-missing-category",
    without(_base, ("component_decisions", "water")),
)
_add("bad-blocked-native-decision", at(_native_absent, ("status",), "prepared"))


@pytest.mark.parametrize("document", BAD_DECISIONS)
def test_bad_decision_records_are_refused(document):
    assert_refused(document)


@pytest.mark.parametrize(
    ("path", "value"),
    [
        (("assembly_id",), "1\n"),
        (("source", "acquisition_id"), "run\n"),
        (("component_decisions", "water", 0, "reason"), "text\n"),
    ],
    ids=["assembly-id", "acquisition-id", "reason"],
)
def test_strict_pattern_rejects_trailing_newline(path, value):
    document = at(_base, path, value)
    with pytest.raises(ConfigError):
        validate_document(document, SCHEMA, "test")
