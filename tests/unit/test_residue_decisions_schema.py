"""Schema contract tests for ``dock_residue_decisions``.

The records here are synthetic hand-built examples that exercise the closed schema only.
Runtime semantic guards and full replay are tested elsewhere against the library.
"""

from __future__ import annotations

import copy
import hashlib

import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema, schema_validator, validate_document
from rnp.errors import ConfigError

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
SCHEMA = "dock_residue_decisions"
RECEPTOR_ID = "REC-0123456789ab"
PROTOCOL_ID = "PROT-" + "d" * 64
REASON_CODES = [
    "assembly_blocked",
    "cofactor_template_unavailable",
    "component_decision_blocked",
    "missing_atom_residue_blocked",
    "multiple_models",
    "no_retained_protein_chain",
    "nonstandard_residue_blocked",
    "protonation_template_unavailable",
    "residue_rule_duplicate",
    "residue_rule_hash_mismatch",
    "residue_rule_invalid",
    "residue_rule_missing",
    "symmetry_expansion_required",
    "unresolved_alternate_conformer",
]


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


def rule_ref(label: str = "water") -> dict:
    digest = hashlib.sha256(f"synthetic-residue-decision-{label}".encode()).hexdigest()
    return {
        "rule_id": f"residue-{label.replace('_', '-')}",
        "rule_version": "2000.1-synthetic",
        "content_sha256": digest,
    }


def component_row(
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
        "auth_seq_num": 100,
        "ins_code": "",
        "decision": decision,
        "reason": "native control separated from docking receptor and retained separately",
        "policy": "extract_separately",
        "rule": None,
    }


def alternate_row() -> dict:
    return {
        "label_asym_id": "A",
        "entity_seq_id": 5,
        "auth_seq_num": 5,
        "ins_code": "",
        "residue": "SER",
        "altloc_ids": ["A", "B"],
        "selection": "selected",
        "selected_altloc": "A",
        "basis": "explicit_per_residue offline rule residue-altloc (2000.1-synthetic)",
    }


def missing_row(decision: str = "blocked") -> dict:
    return {
        "label_asym_id": "A",
        "entity_seq_id": 2,
        "auth_seq_num": 2,
        "ins_code": "",
        "residue": "TYR",
        "missing_atoms": ["CB", "OH"],
        "decision": decision,
        "reason": "missing heavy atoms under block policy: CB, OH",
    }


def nonstandard_row(template: str | None = "MSE-T") -> dict:
    return {
        "label_asym_id": "A",
        "entity_seq_id": 10,
        "auth_seq_num": 10,
        "ins_code": "",
        "residue": "MSE",
        "decision": "templated" if template is not None else "blocked",
        "template": template,
        "basis": "explicit_template_only offline template MSE-T",
    }


def protonation_row() -> dict:
    return {
        "label_asym_id": "A",
        "entity_seq_id": 1,
        "auth_seq_num": 1,
        "ins_code": "",
        "residue": "ALA",
        "template": "ALA-T",
        "basis": "explicit_per_residue offline template ALA-T",
    }


def cofactor_row(decision: str = "templated", template: str | None = "COF-T") -> dict:
    return {
        "comp_id": "COF",
        "label_asym_id": "K",
        "auth_asym_id": "K",
        "auth_seq_num": 301,
        "ins_code": "",
        "decision": decision,
        "template": template,
        "rule": rule_ref("cofactor"),
    }


def retained_chains() -> list[dict]:
    return [
        {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"},
        {"entity_id": "1", "label_asym_id": "B", "auth_asym_id": "B"},
    ]


def source() -> dict:
    return {
        "acquisition_id": "20261224T000000Z_residuetest",
        "acquisition_record_sha256": "b" * 64,
        "structure_file": {"file": "9ZZZ/9ZZZ.cif", "sha256": "c" * 64},
        "model_count": 1,
        "requires_symmetry_expansion": False,
    }


def decided_record() -> dict:
    return {
        "schema_version": "1.0",
        "receptor_id": RECEPTOR_ID,
        "pdb_id": "9ZZZ",
        "assembly_id": "1",
        "protocol_id": PROTOCOL_ID,
        "status": "decided",
        "source": source(),
        "retained_protein_chains": retained_chains(),
        "component_decisions": {
            "water": [
                component_row(
                    "HOH",
                    "W",
                    "W",
                    201,
                    "removed",
                    "explicit_per_component",
                    rule=rule_ref("water"),
                )
            ],
            "metal": [component_row("ZN", "M", "M", 202, "kept", "retain_all")],
            "cofactor": [
                component_row(
                    "COF",
                    "K",
                    "K",
                    301,
                    "kept",
                    "explicit_per_component",
                    rule=rule_ref("cofactor"),
                )
            ],
            "native_control": [native_row()],
            "other_ligand": [
                component_row("LIG", "L2", "C2", 101, "removed", "remove_all")
            ],
        },
        "rule_references": {
            "alternate_location": rule_ref("alternate_location"),
            "modified_residue": rule_ref("modified_residue"),
            "protonation": rule_ref("protonation"),
        },
        "alternate_conformer_decisions": [alternate_row()],
        "missing_atom_residues": [],
        "nonstandard_residue_decisions": [],
        "protonation_assignments": [protonation_row()],
        "cofactor_templates": [cofactor_row()],
        "reason_codes": [],
    }


def populated_decided_record() -> dict:
    record = decided_record()
    record["missing_atom_residues"] = [missing_row("retained")]
    record["nonstandard_residue_decisions"] = [nonstandard_row()]
    return record


def blocked_missing_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["reason_codes"] = ["missing_atom_residue_blocked"]
    record["missing_atom_residues"] = [missing_row("blocked")]
    return record


def blocked_unresolved_altloc_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["reason_codes"] = ["unresolved_alternate_conformer"]
    record["alternate_conformer_decisions"][0]["selection"] = "unresolved"
    record["alternate_conformer_decisions"][0]["selected_altloc"] = None
    return record


def blocked_nonstandard_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["reason_codes"] = ["nonstandard_residue_blocked"]
    record["nonstandard_residue_decisions"] = [nonstandard_row(None)]
    return record


def blocked_cofactor_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["reason_codes"] = ["cofactor_template_unavailable"]
    record["cofactor_templates"] = [cofactor_row("blocked", None)]
    return record


def blocked_multiple_models_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["source"]["model_count"] = 2
    record["reason_codes"] = ["multiple_models"]
    return record


def blocked_symmetry_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["source"]["requires_symmetry_expansion"] = True
    record["reason_codes"] = ["symmetry_expansion_required"]
    return record


def blocked_empty_retained_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["retained_protein_chains"] = []
    record["alternate_conformer_decisions"] = []
    record["protonation_assignments"] = []
    record["cofactor_templates"] = []
    record["reason_codes"] = ["no_retained_protein_chain"]
    return record


def blocked_all_rows_record() -> dict:
    record = decided_record()
    record["status"] = "blocked"
    record["reason_codes"] = sorted(
        [
            "cofactor_template_unavailable",
            "missing_atom_residue_blocked",
            "nonstandard_residue_blocked",
            "unresolved_alternate_conformer",
        ]
    )
    record["alternate_conformer_decisions"][0]["selection"] = "unresolved"
    record["alternate_conformer_decisions"][0]["selected_altloc"] = None
    record["missing_atom_residues"] = [missing_row("blocked")]
    record["nonstandard_residue_decisions"] = [nonstandard_row(None)]
    record["cofactor_templates"] = [cofactor_row("blocked", None)]
    return record


def assert_valid(record: dict) -> None:
    assert problems(record) == []
    validate_document(record, SCHEMA, "test")


def assert_refused(record: dict) -> None:
    assert problems(record), "mutation did not invalidate the decision record"
    with pytest.raises(ConfigError):
        validate_document(record, SCHEMA, "test")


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
    assert len(schema["required"]) == 16


def test_reason_codes_and_conditional_shapes_are_exact():
    schema = load_schema(SCHEMA)
    assert schema["$defs"]["reason_code"]["enum"] == REASON_CODES
    assert REASON_CODES == sorted(REASON_CODES)
    assert len(REASON_CODES) == 14
    assert schema["allOf"][0]["if"]["properties"]["status"]["const"] == "decided"
    decided_then = schema["allOf"][0]["then"]["properties"]
    assert decided_then["retained_protein_chains"] == {"minItems": 1}
    assert decided_then["reason_codes"] == {"maxItems": 0}
    assert schema["allOf"][1]["if"]["properties"]["status"]["const"] == "blocked"
    assert schema["allOf"][1]["then"]["properties"]["reason_codes"] == {"minItems": 1}
    assert schema["allOf"][2]["if"]["properties"]["source"]["properties"][
        "model_count"
    ] == {"minimum": 2}
    assert schema["allOf"][3]["if"]["properties"]["source"]["properties"][
        "requires_symmetry_expansion"
    ] == {"const": True}
    assert schema["allOf"][4]["if"]["properties"]["retained_protein_chains"] == {
        "maxItems": 0
    }
    assert schema["$defs"]["text"]["pattern"] == "^[^\\s](?:[^\\t\\r\\n]*[^\\s])?$"


def test_nested_lists_and_objects_are_exact_and_closed():
    schema = load_schema(SCHEMA)
    definitions = schema["$defs"]
    for name in (
        "cofactor_template_row",
        "component_decision",
        "native_control_decision",
        "rule_reference",
        "acquisition_file_ref",
    ):
        assert definitions[name]["additionalProperties"] is False
        assert definitions[name]["required"] == list(definitions[name]["properties"])
    source_def = schema["properties"]["source"]
    assert source_def["additionalProperties"] is False
    assert source_def["required"] == list(source_def["properties"])
    assert schema["properties"]["rule_references"]["required"] == [
        "alternate_location",
        "modified_residue",
        "protonation",
    ]
    assert schema["$defs"]["rule_reference"]["required"] == [
        "rule_id",
        "rule_version",
        "content_sha256",
    ]


# --- valid records ------------------------------------------------------------------------------
def test_populated_decided_record_passes():
    record = populated_decided_record()
    assert record["alternate_conformer_decisions"]
    assert record["missing_atom_residues"]
    assert record["nonstandard_residue_decisions"]
    assert record["protonation_assignments"]
    assert record["cofactor_templates"]
    assert_valid(record)


@pytest.mark.parametrize(
    "record",
    [
        decided_record(),
        blocked_missing_record(),
        blocked_unresolved_altloc_record(),
        blocked_nonstandard_record(),
        blocked_cofactor_record(),
        blocked_multiple_models_record(),
        blocked_symmetry_record(),
        blocked_empty_retained_record(),
        blocked_all_rows_record(),
    ],
    ids=[
        "decided",
        "blocked-missing-atom",
        "blocked-unresolved-altloc",
        "blocked-nonstandard",
        "blocked-cofactor",
        "blocked-multiple-models",
        "blocked-symmetry",
        "blocked-empty-retained",
        "blocked-all-rows",
    ],
)
def test_valid_decided_and_blocked_records_pass(record):
    assert_valid(record)


def test_rule_references_accept_all_nullable_slots():
    record = decided_record()
    record["rule_references"] = {
        "alternate_location": None,
        "modified_residue": None,
        "protonation": None,
    }
    assert_valid(record)


def test_component_decisions_with_empty_optional_categories_are_valid():
    record = decided_record()
    record["component_decisions"]["water"] = []
    record["component_decisions"]["metal"] = []
    record["component_decisions"]["cofactor"] = []
    record["component_decisions"]["other_ligand"] = []
    assert_valid(record)


@pytest.mark.parametrize(
    ("path", "value"),
    [
        (("pdb_id",), "A1b2"),
        (("assembly_id",), "1"),
        (("assembly_id",), "assembly-1"),
        (("source", "acquisition_id"), "a"),
        (("source", "acquisition_id"), "A" + "x" * 63),
        (("source", "structure_file", "file"), "9ZZZ/9ZZZ.cif"),
        (("retained_protein_chains", 0, "label_asym_id"), "Chain9"),
        (("alternate_conformer_decisions", 0, "selected_altloc"), "9"),
        (("missing_atom_residues", 0, "missing_atoms"), ["CA"]),
        (("nonstandard_residue_decisions", 0, "template"), "T"),
    ],
    ids=[
        "pdb-alphanumeric",
        "assembly-short",
        "assembly-hyphen",
        "acquisition-short",
        "acquisition-max",
        "structure-file-path",
        "chain-alphanumeric",
        "altloc-digit",
        "single-missing-atom",
        "short-template",
    ],
)
def test_valid_identifier_boundaries(path, value):
    record = populated_decided_record()
    record = at(record, path, value)
    assert_valid(record)


# --- missing and closed objects -----------------------------------------------------------------
@pytest.mark.parametrize("key", list(decided_record()), ids=lambda key: f"missing-{key}")
def test_every_top_level_key_is_required(key):
    record = decided_record()
    del record[key]
    assert_refused(record)


NESTED_OBJECTS = [
    ("source", ("source",)),
    ("structure-file", ("source", "structure_file")),
    ("retained-chain", ("retained_protein_chains", 0)),
    ("component-decisions", ("component_decisions",)),
    ("component-decision", ("component_decisions", "water", 0)),
    ("native-decision", ("component_decisions", "native_control", 0)),
    ("rule-references", ("rule_references",)),
    ("rule-reference", ("rule_references", "protonation")),
    ("alternate-conformer", ("alternate_conformer_decisions", 0)),
    ("missing-atom", ("missing_atom_residues", 0)),
    ("nonstandard-residue", ("nonstandard_residue_decisions", 0)),
    ("protonation-assignment", ("protonation_assignments", 0)),
    ("cofactor-template", ("cofactor_templates", 0)),
    ("cofactor-rule", ("cofactor_templates", 0, "rule")),
]


@pytest.mark.parametrize(
    ("label", "path"),
    NESTED_OBJECTS,
    ids=[item[0] for item in NESTED_OBJECTS],
)
def test_nested_objects_are_closed_and_require_every_key(label, path):
    record = populated_decided_record()
    node = record
    for key in path:
        node = node[key]
    for key in list(node):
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


def _add(label: str, record: dict) -> None:
    BAD_DECISIONS.append(pytest.param(record, id=label))


_base = decided_record()
_populated = populated_decided_record()
_blocked_missing = blocked_missing_record()
_blocked_altloc = blocked_unresolved_altloc_record()
_blocked_cofactor = blocked_cofactor_record()
_blocked_multiple = blocked_multiple_models_record()
_blocked_symmetry = blocked_symmetry_record()
_blocked_empty = blocked_empty_retained_record()

_add("status-prepared", at(_base, ("status",), "prepared"))
_add("bad-schema-version", at(_base, ("schema_version",), "2.0"))
_add("extra-top-level-key", at(_base, ("extra",), 1))
_add("decided-with-reason-codes", at(_base, ("reason_codes",), ["assembly_blocked"]))
_add("blocked-with-empty-reason-codes", at(_base, ("status",), "blocked"))
_add("blocked-missing-with-empty-reason-codes", at(_blocked_missing, ("reason_codes",), []))
_add("decided-with-empty-retained", at(_base, ("retained_protein_chains",), []))
_add(
    "decided-with-unresolved-altloc",
    changed(
        _base,
        (("alternate_conformer_decisions", 0, "selection"), "unresolved"),
        (("alternate_conformer_decisions", 0, "selected_altloc"), None),
    ),
)
_add(
    "decided-with-blocked-missing-row",
    changed(
        _blocked_missing,
        (("status",), "decided"),
        (("reason_codes",), []),
    ),
)
_add(
    "decided-with-blocked-nonstandard-row",
    changed(
        _base,
        (("nonstandard_residue_decisions",), [nonstandard_row(None)]),
    ),
)
_add(
    "decided-with-blocked-cofactor-row",
    changed(
        _base,
        (("cofactor_templates",), [cofactor_row("blocked", None)]),
    ),
)

for _value in (
    ["mystery"],
    ["missing_atom_residue_blocked", "missing_atom_residue_blocked"],
    "missing_atom_residue_blocked",
):
    _add(f"bad-reason-codes-{_value!r}", at(_blocked_missing, ("reason_codes",), _value))

_add("model-count-two-without-code", at(_base, ("source", "model_count"), 2))
_add(
    "model-count-two-blocked-without-code",
    changed(
        _base,
        (("status",), "blocked"),
        (("source", "model_count"), 2),
        (("reason_codes",), ["missing_atom_residue_blocked"]),
    ),
)
_add(
    "multiple-models-code-with-count-one",
    changed(
        _base,
        (("status",), "blocked"),
        (("reason_codes",), ["multiple_models"]),
    ),
)
_add(
    "symmetry-true-without-code",
    at(_base, ("source", "requires_symmetry_expansion"), True),
)
_add(
    "symmetry-code-with-false",
    changed(
        _base,
        (("status",), "blocked"),
        (("reason_codes",), ["symmetry_expansion_required"]),
    ),
)
_add(
    "empty-retained-without-code",
    changed(
        _base,
        (("status",), "blocked"),
        (("retained_protein_chains",), []),
        (("reason_codes",), ["assembly_blocked"]),
    ),
)
_add(
    "retained-with-no-retained-code",
    changed(
        _base,
        (("status",), "blocked"),
        (("reason_codes",), ["no_retained_protein_chain"]),
    ),
)

for _value in (0, -1, "1", 1.5, True, None):
    _add(f"bad-model-count-{_value!r}", at(_base, ("source", "model_count"), _value))
for _value in ("true", 0, 1, None):
    _add(
        f"bad-requires-symmetry-{_value!r}",
        at(_base, ("source", "requires_symmetry_expansion"), _value),
    )

for _value in ("", "PROT-" + "a" * 63, "PROT-" + "A" * 64, "PROTO-" + "a" * 64):
    _add(f"bad-protocol-id-{_value!r}", at(_base, ("protocol_id",), _value))
for _value in ("", "REC-0123456789AB", "REC-123", "PAIR-0123456789ab"):
    _add(f"bad-receptor-id-{_value!r}", at(_base, ("receptor_id",), _value))
for _value in ("", "9ZZ", "9ZZZZ", "9ZZ-"):
    _add(f"bad-pdb-id-{_value!r}", at(_base, ("pdb_id",), _value))
for _value in ("", " 1", "1 ", "a\tb"):
    _add(f"bad-assembly-id-{_value!r}", at(_base, ("assembly_id",), _value))

for _value in ("", " bad", "bad/id", "bad id", "a" * 65):
    _add(
        f"bad-acquisition-id-{_value!r}",
        at(_base, ("source", "acquisition_id"), _value),
    )
for _value in ("", "0" * 63, "A" * 64, "g" * 64):
    _add(
        f"bad-acquisition-sha-{_value!r}",
        at(_base, ("source", "acquisition_record_sha256"), _value),
    )
    _add(
        f"bad-structure-sha-{_value!r}",
        at(_base, ("source", "structure_file", "sha256"), _value),
    )
for _value in ("", "/9ZZZ/9ZZZ.cif", "9ZZZ//9ZZZ.cif", "9ZZZ/", ".hidden", "a b"):
    _add(
        f"bad-structure-file-{_value!r}",
        at(_base, ("source", "structure_file", "file"), _value),
    )

_add(
    "duplicate-retained-chain",
    at(
        _base,
        ("retained_protein_chains",),
        [*retained_chains(), copy.deepcopy(retained_chains()[0])],
    ),
)
for _field, _value in (
    ("entity_id", ""),
    ("entity_id", "A"),
    ("label_asym_id", ""),
    ("label_asym_id", "A-1"),
    ("auth_asym_id", "A 1"),
):
    _add(
        f"bad-retained-chain-{_field}-{_value!r}",
        at(_base, ("retained_protein_chains", 0, _field), _value),
    )

_add(
    "missing-component-category",
    without(_base, ("component_decisions", "water")),
)
_add(
    "extra-component-category",
    at(_base, ("component_decisions", "protein"), []),
)
_add(
    "explicit-component-rule-null",
    at(_base, ("component_decisions", "water", 0, "rule"), None),
)
_add(
    "remove-all-rule-not-null",
    at(
        _base,
        ("component_decisions", "other_ligand", 0, "rule"),
        rule_ref("other_ligand"),
    ),
)
_add(
    "retain-all-rule-not-null",
    at(_base, ("component_decisions", "metal", 0, "rule"), rule_ref("metal")),
)
_add(
    "native-decision-kept",
    at(_base, ("component_decisions", "native_control", 0, "decision"), "kept"),
)
_add(
    "native-policy-wrong",
    at(_base, ("component_decisions", "native_control", 0, "policy"), "remove_all"),
)
_add(
    "native-rule-not-null",
    at(_base, ("component_decisions", "native_control", 0, "rule"), rule_ref("x")),
)
_add(
    "component-policy-unknown",
    at(_base, ("component_decisions", "water", 0, "policy"), "strip"),
)
_add(
    "component-ins-code-bad",
    at(_base, ("component_decisions", "water", 0, "ins_code"), "AB"),
)
_add(
    "component-auth-seq-string",
    at(_base, ("component_decisions", "water", 0, "auth_seq_num"), "201"),
)
_add(
    "component-auth-seq-bool",
    at(_base, ("component_decisions", "water", 0, "auth_seq_num"), True),
)
_add(
    "component-empty-reason",
    at(_base, ("component_decisions", "water", 0, "reason"), " "),
)

for _key in ("rule_id", "rule_version", "content_sha256"):
    _add(
        f"rule-reference-missing-{_key}",
        without(_base, ("rule_references", "protonation", _key)),
    )
    _add(
        f"component-rule-reference-missing-{_key}",
        without(_base, ("component_decisions", "water", 0, "rule", _key)),
    )
_add(
    "rule-reference-extra-key",
    at(_base, ("rule_references", "protonation", "note"), "x"),
)
_add(
    "rule-reference-placeholder-id",
    at(_base, ("rule_references", "protonation", "rule_id"), "latest"),
)
_add(
    "rule-reference-placeholder-version",
    at(_base, ("rule_references", "protonation", "rule_version"), "unknown"),
)
_add(
    "rule-reference-bad-sha",
    at(_base, ("rule_references", "protonation", "content_sha256"), "A" * 64),
)
_add(
    "rule-reference-wrong-type",
    at(_base, ("rule_references", "protonation"), "not a reference"),
)
_add(
    "rule-references-extra-slot",
    at(_base, ("rule_references", "missing_atom"), None),
)

_add(
    "altloc-selected-null",
    at(_base, ("alternate_conformer_decisions", 0, "selected_altloc"), None),
)
_add(
    "altloc-selected-number",
    at(_base, ("alternate_conformer_decisions", 0, "selected_altloc"), 1),
)
_add(
    "altloc-unresolved-with-selected",
    at(_base, ("alternate_conformer_decisions", 0, "selection"), "unresolved"),
)
_add(
    "altloc-selection-unknown",
    at(_base, ("alternate_conformer_decisions", 0, "selection"), "other"),
)
_add(
    "altloc-selected-bad-pattern",
    at(_base, ("alternate_conformer_decisions", 0, "selected_altloc"), "-"),
)
for _value in ([], ["A"], ["A", "A"], ["", "B"], ["AB", "C"], [1, "B"]):
    _add(
        f"bad-altloc-ids-{_value!r}",
        at(_base, ("alternate_conformer_decisions", 0, "altloc_ids"), _value),
    )
_add(
    "duplicate-alternate-row",
    at(
        _base,
        ("alternate_conformer_decisions",),
        [alternate_row(), alternate_row()],
    ),
)
for _field, _value in (
    ("entity_seq_id", 0),
    ("entity_seq_id", "5"),
    ("auth_seq_num", "5"),
    ("auth_seq_num", True),
    ("ins_code", "AB"),
    ("residue", "ser"),
    ("basis", " "),
):
    _add(
        f"bad-alternate-{_field}-{_value!r}",
        at(_base, ("alternate_conformer_decisions", 0, _field), _value),
    )

_add(
    "missing-decision-deleted",
    at(_base, ("missing_atom_residues",), [changed(
        missing_row(), (("decision",), "deleted")
    )]),
)
for _value in ([], ["CB", "CB"], ["H"], ["HG"], ["1H"], ["C B"], [""], [1]):
    _add(
        f"bad-missing-atoms-{_value!r}",
        at(
            _base,
            ("missing_atom_residues",),
            [at(missing_row(), ("missing_atoms",), _value)],
        ),
    )
_add(
    "duplicate-missing-row",
    at(
        _base,
        ("missing_atom_residues",),
        [missing_row(), missing_row()],
    ),
)

_add(
    "nonstandard-templated-null",
    at(
        _base,
        ("nonstandard_residue_decisions",),
        [nonstandard_row(None) | {"decision": "templated", "template": None}],
    ),
)
for _value in ("", " "):
    _add(
        f"nonstandard-templated-template-{_value!r}",
        at(
            _base,
            ("nonstandard_residue_decisions",),
            [nonstandard_row() | {"template": _value}],
        ),
    )
_add(
    "nonstandard-blocked-with-template",
    at(
        _base,
        ("nonstandard_residue_decisions",),
        [nonstandard_row() | {"decision": "blocked", "template": "MSE-T"}],
    ),
)
_add(
    "nonstandard-decision-unknown",
    at(
        _base,
        ("nonstandard_residue_decisions",),
        [nonstandard_row() | {"decision": "kept"}],
    ),
)
_add(
    "duplicate-nonstandard-row",
    at(
        _base,
        ("nonstandard_residue_decisions",),
        [nonstandard_row(), nonstandard_row()],
    ),
)
_add(
    "nonstandard-empty-basis",
    at(_base, ("nonstandard_residue_decisions",), [nonstandard_row() | {"basis": " "}]),
)

_add(
    "cofactor-templated-null",
    at(_base, ("cofactor_templates",), [cofactor_row("templated", None)]),
)
for _value in ("", " "):
    _add(
        f"cofactor-templated-template-{_value!r}",
        at(_base, ("cofactor_templates",), [cofactor_row("templated", _value)]),
    )
_add(
    "cofactor-blocked-with-template",
    at(_base, ("cofactor_templates",), [cofactor_row("blocked", "COF-T")]),
)
_add(
    "cofactor-decision-kept",
    at(_base, ("cofactor_templates",), [cofactor_row("kept", "COF-T")]),
)
for _field, _value in (("comp_id", ""), ("label_asym_id", "K-1"), ("auth_seq_num", "301")):
    _add(
        f"bad-cofactor-{_field}-{_value!r}",
        at(_base, ("cofactor_templates", 0, _field), _value),
    )

for _value in ("", " "):
    _add(
        f"protonation-template-{_value!r}",
        at(_base, ("protonation_assignments",), [protonation_row() | {"template": _value}]),
    )
_add(
    "duplicate-protonation-row",
    at(
        _base,
        ("protonation_assignments",),
        [protonation_row(), protonation_row()],
    ),
)

_add(
    "altloc-list-not-array",
    at(_base, ("alternate_conformer_decisions",), None),
)
_add(
    "missing-list-not-array",
    at(_base, ("missing_atom_residues",), {}),
)
_add(
    "nonstandard-list-not-array",
    at(_base, ("nonstandard_residue_decisions",), "row"),
)
_add(
    "cofactor-list-not-array",
    at(_base, ("cofactor_templates",), None),
)


@pytest.mark.parametrize("record", BAD_DECISIONS)
def test_bad_decision_records_are_refused(record):
    assert_refused(record)


@pytest.mark.parametrize(
    ("path", "value"),
    [
        (("receptor_id",), RECEPTOR_ID + "\n"),
        (("pdb_id",), "9ZZZ\n"),
        (("assembly_id",), "1\n"),
        (("protocol_id",), PROTOCOL_ID + "\n"),
        (("source", "acquisition_id"), "run\n"),
        (("source", "structure_file", "file"), "9ZZZ/9ZZZ.cif\n"),
        (("retained_protein_chains", 0, "label_asym_id"), "A\n"),
        (("component_decisions", "water", 0, "reason"), "text\n"),
        (("component_decisions", "water", 0, "ins_code"), "A\n"),
        (("rule_references", "protonation", "rule_id"), "rule\n"),
        (("alternate_conformer_decisions", 0, "basis"), "text\n"),
        (("alternate_conformer_decisions", 0, "residue"), "SER\n"),
        (("missing_atom_residues", 0, "missing_atoms", 0), "CB\n"),
        (("missing_atom_residues", 0, "reason"), "text\n"),
        (("nonstandard_residue_decisions", 0, "template"), "MSE-T\n"),
        (("nonstandard_residue_decisions", 0, "basis"), "text\n"),
        (("protonation_assignments", 0, "template"), "ALA-T\n"),
        (("cofactor_templates", 0, "template"), "COF-T\n"),
    ],
    ids=[
        "receptor-id",
        "pdb-id",
        "assembly-id",
        "protocol-id",
        "acquisition-id",
        "structure-file",
        "chain-label",
        "component-reason",
        "ins-code",
        "rule-id",
        "altloc-basis",
        "residue",
        "missing-atom",
        "missing-reason",
        "nonstandard-template",
        "nonstandard-basis",
        "protonation-template",
        "cofactor-template",
    ],
)
def test_strict_pattern_rejects_trailing_newline(path, value):
    record = populated_decided_record()
    record = at(record, path, value)
    assert list(schema_validator(load_schema(SCHEMA)).iter_errors(record))
    with pytest.raises(ConfigError):
        validate_document(record, SCHEMA, "test")
