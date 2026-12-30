"""M3.4.3 component decision tests over verified frozen synthetic acquisitions.

All fixtures are synthetic. These tests cover default per-instance decisions, policy
evaluation, offline rule verification, assembly/input failure handling and determinism.
They do not claim binding, activity or validation.
"""

from __future__ import annotations

import copy
import hashlib
from dataclasses import FrozenInstanceError, replace

import pytest
from dock_components_support import (
    ACCESSION,
    ASSEMBLY_ID,
    COMPONENT_BASE,
    CONTROL_COMP_ID,
    CONTROL_LABEL_ASYM_ID,
    DEFAULT_ASYM_LIST,
    DEFAULT_RULE_IDS,
    DEFAULT_RULE_VERSION,
    PDB_ID,
    RECEPTOR_ID,
    bind_component_rules,
    canonical_json_bytes,
    component_classes,
    component_inputs,
    component_protocol,
    frozen_directory,
    mmcif_text,
    replace_residue,
    rule_bytes,
    rule_payload,
    set_policy,
    structure_path,
    sync_structure_bytes,
    with_bound_rule,
)
from dock_components_support import (
    NON_NATIVE_CATEGORIES as SUPPORT_NON_NATIVE_CATEGORIES,
)

from rnp.config import load_schema, validate_document
from rnp.docking.assembly import ASSEMBLY_WANTED, enumerate_assembly
from rnp.docking.components import (
    COMPONENT_CATEGORIES,
    COMPONENT_REASON_CODES,
    COMPONENT_WANTED,
    RULE_SCHEMA_NAME,
    SCHEMA_NAME,
    ComponentDecisions,
    component_decision_problems,
    decide_components,
)
from rnp.docking.protocol import validate_protocol
from rnp.errors import InputError
from rnp.receptors.mmcif import read_mmcf

NATIVE_REASON = "native control separated from docking receptor and retained separately"


def canonical(record: dict) -> bytes:
    return canonical_json_bytes(record)


def call_decide(directory, **overrides):
    kwargs = component_inputs()
    kwargs.update(overrides)
    return decide_components(directory, **kwargs)


def locator(row: dict) -> tuple:
    return (
        row["label_asym_id"],
        row["auth_asym_id"],
        row["auth_seq_num"],
        row["ins_code"],
    )


def assert_decided(result: ComponentDecisions) -> None:
    assert isinstance(result, ComponentDecisions)
    assert result.status == "decided"
    assert result.record["status"] == "decided"
    assert result.problems == ()
    assert result.record["reason_codes"] == []
    assert result.record["source"]["model_count"] == 1
    assert result.record["source"]["requires_symmetry_expansion"] is False
    validate_document(result.record, SCHEMA_NAME, "test")
    assert component_decision_problems(result.record) == []


def assert_blocked(result: ComponentDecisions, *, codes: list[str] | None = None) -> None:
    assert isinstance(result, ComponentDecisions)
    assert result.status == "blocked"
    assert result.record["status"] == "blocked"
    assert result.problems
    assert result.problems == tuple(sorted(set(result.problems)))
    prefix = f"components[{RECEPTOR_ID}/{result.record['assembly_id']}]: "
    assert all(problem.startswith(prefix) for problem in result.problems)
    reason_codes = result.record["reason_codes"]
    assert reason_codes
    assert reason_codes == sorted(set(reason_codes))
    if codes is not None:
        assert reason_codes == codes
    validate_document(result.record, SCHEMA_NAME, "test")
    assert component_decision_problems(result.record) == []


def assert_rule_unusable(
    result: ComponentDecisions,
    category: str,
    code: str,
    bound_ref: dict,
) -> None:
    assert_blocked(
        result,
        codes=sorted({code, "component_decision_blocked"}),
    )
    rows = result.record["component_decisions"][category]
    assert rows
    for row in rows:
        assert row["decision"] == "blocked"
        assert row["policy"] == "explicit_per_component"
        assert row["reason"] == f"{category} offline rule unusable ({code})"
        assert row["rule"] == bound_ref
    for other_category in COMPONENT_CATEGORIES:
        if other_category == category:
            continue
        for row in result.record["component_decisions"][other_category]:
            assert row["decision"] != "blocked"


def custom_cofactor_case(tmp_path, *, comp_id_rules, instance_rules=()):
    raw, ref = rule_payload(
        "cofactor",
        DEFAULT_RULE_IDS["cofactor"],
        comp_id_rules=comp_id_rules,
        instance_rules=instance_rules,
    )
    protocol = bind_component_rules(component_protocol(), {"cofactor": ref})
    rules = rule_bytes()
    rules[(ref["rule_id"], ref["rule_version"])] = raw
    directory = frozen_directory(tmp_path)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    return result, ref, protocol


# --- public contract ----------------------------------------------------------------------------
def test_public_constants_match_the_schema_contract():
    schema = load_schema(SCHEMA_NAME)
    assert SCHEMA_NAME == "dock_component_decisions"
    assert RULE_SCHEMA_NAME == "dock_component_rule"
    assert COMPONENT_CATEGORIES == (
        "water",
        "metal",
        "cofactor",
        "native_control",
        "other_ligand",
    )
    assert SUPPORT_NON_NATIVE_CATEGORIES == (
        "water",
        "metal",
        "cofactor",
        "other_ligand",
    )
    enum = schema["$defs"]["reason_code"]["enum"]
    assert COMPONENT_REASON_CODES == tuple(sorted(enum))
    assert len(COMPONENT_REASON_CODES) == 12
    assert COMPONENT_WANTED is not ASSEMBLY_WANTED
    assert set(COMPONENT_WANTED) == set(ASSEMBLY_WANTED)
    for category, tags in ASSEMBLY_WANTED.items():
        assert set(tags) <= set(COMPONENT_WANTED[category]), category
    assert isinstance(COMPONENT_WANTED["atom_site"], tuple)
    assert set(COMPONENT_WANTED["atom_site"]) == set(ASSEMBLY_WANTED["atom_site"]) | {
        "auth_seq_id",
        "pdbx_PDB_ins_code",
    }
    assert len(COMPONENT_WANTED["atom_site"]) == len(ASSEMBLY_WANTED["atom_site"]) + 2
    assert tuple(COMPONENT_WANTED["atom_site"]) != tuple(ASSEMBLY_WANTED["atom_site"])


def test_default_happy_path_decides_with_complete_bound_record(tmp_path):
    directory = frozen_directory(tmp_path)
    inputs = component_inputs()
    result = decide_components(directory, **inputs)
    assert_decided(result)
    record = result.record
    assert record["schema_version"] == "1.0"
    assert record["receptor_id"] == RECEPTOR_ID
    assert record["pdb_id"] == PDB_ID
    assert record["assembly_id"] == ASSEMBLY_ID
    assert record["protocol_id"] == validate_protocol(inputs["protocol"])
    assert record["native_control_target"] == {
        "comp_id": CONTROL_COMP_ID,
        "label_asym_id": CONTROL_LABEL_ASYM_ID,
    }
    assert record["retained_protein_chains"] == [
        {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"},
        {"entity_id": "1", "label_asym_id": "B", "auth_asym_id": "B"},
    ]
    assert record["component_classes"] == [
        {"comp_id": "COF", "category": "cofactor"},
        {"comp_id": "FAD", "category": "cofactor"},
        {"comp_id": "HOH", "category": "water"},
        {"comp_id": "LIG", "category": "other_ligand"},
        {"comp_id": "ZN", "category": "metal"},
    ]
    acquisition_record = (directory / "acquisition_record.json").read_bytes()
    assert record["source"]["acquisition_id"] == "20261224T000000Z_componenttest"
    assert record["source"]["acquisition_record_sha256"] == (
        hashlib.sha256(acquisition_record).hexdigest()
    )
    structure_raw = structure_path(directory).read_bytes()
    assert record["source"]["structure_file"] == {
        "file": "9ZZZ/9ZZZ.cif",
        "sha256": hashlib.sha256(structure_raw).hexdigest(),
    }
    assert record["source"]["model_count"] == 1
    assert record["source"]["requires_symmetry_expansion"] is False


def test_component_decisions_result_is_frozen_and_exposes_status(tmp_path):
    result = call_decide(frozen_directory(tmp_path))
    assert isinstance(result, ComponentDecisions)
    assert isinstance(result.problems, tuple)
    assert result.status == result.record["status"] == "decided"
    with pytest.raises(FrozenInstanceError):
        result.record = {}
    with pytest.raises(FrozenInstanceError):
        result.problems = ()


def test_inputs_are_not_mutated_and_result_record_mutation_is_isolated(tmp_path):
    directory = frozen_directory(tmp_path)
    inputs = component_inputs()
    protocol_before = copy.deepcopy(inputs["protocol"])
    classes_before = copy.deepcopy(inputs["component_classes"])
    rules_before = dict(inputs["rule_bytes"])
    result = decide_components(directory, **inputs)
    assert_decided(result)
    assert inputs["protocol"] == protocol_before
    assert inputs["component_classes"] == classes_before
    assert inputs["rule_bytes"] == rules_before

    baseline = canonical(result.record)
    result.record["assembly_id"] = "2"
    result.record["component_decisions"]["water"][0]["reason"] = "mutated reason"
    fresh = decide_components(directory, **inputs)
    assert_decided(fresh)
    assert canonical(fresh.record) == baseline
    assert inputs["protocol"] == protocol_before
    assert inputs["component_classes"] == classes_before
    assert inputs["rule_bytes"] == rules_before


def test_exact_instance_coverage_and_retained_chains_are_excluded(tmp_path):
    directory = frozen_directory(tmp_path)
    result = call_decide(directory)
    assert_decided(result)
    decisions = result.record["component_decisions"]
    expected = {
        ("W", "W", 1, ""),
        ("W", "W", 2, ""),
        ("W", "W", 3, ""),
        ("M", "M", 201, ""),
        ("M", "M", 202, ""),
        ("C1", "E", 301, ""),
        ("C2", "F", 302, ""),
        ("C3", "G", 303, ""),
        ("L", "C", 501, ""),
        ("L2", "D", 502, ""),
    }
    all_rows = [
        (category, row)
        for category in COMPONENT_CATEGORIES
        for row in decisions[category]
    ]
    assert len(all_rows) == 10
    observed = [locator(row) for _, row in all_rows]
    assert set(observed) == expected
    assert len(set(observed)) == len(expected)
    assert len(decisions["water"]) == 3
    assert [row["comp_id"] for row in decisions["water"]] == ["HOH", "HOH", "HOH"]
    assert [row["auth_seq_num"] for row in decisions["water"]] == [1, 2, 3]
    assert all(row["label_asym_id"] == "W" for row in decisions["water"])
    retained_labels = {
        chain["label_asym_id"] for chain in result.record["retained_protein_chains"]
    }
    assert retained_labels == {"A", "B"}
    assert all(row["label_asym_id"] not in retained_labels for _, row in all_rows)
    for category in COMPONENT_CATEGORIES:
        locations = [locator(row) for row in decisions[category]]
        assert locations == sorted(locations), category
    assembly = enumerate_assembly(
        directory,
        pdb_id=PDB_ID,
        accession=ACCESSION,
        assembly_id=ASSEMBLY_ID,
        protocol=component_protocol(),
    )
    assert {
        "entity_id": "2",
        "label_asym_id": "W",
        "comp_ids": ["HOH"],
    } in assembly.record["other_instances"]


def test_multi_atom_native_control_yields_one_separated_row(tmp_path):
    directory = frozen_directory(tmp_path)
    block = read_mmcf(structure_path(directory).read_text(encoding="utf-8"))
    native_rows = [
        row
        for row in block.rows("atom_site")
        if row.get("label_asym_id") == "L" and row.get("group_pdb") == "HETATM"
    ]
    assert len(native_rows) == 3
    assert {row["auth_seq_id"] for row in native_rows} == {"501"}
    assert {row["label_comp_id"] for row in native_rows} == {"LIG"}
    assert {row["auth_asym_id"] for row in native_rows} == {"C"}

    result = call_decide(directory)
    assert_decided(result)
    native = result.record["component_decisions"]["native_control"]
    assert len(native) == 1
    row = native[0]
    assert locator(row) == ("L", "C", 501, "")
    assert row["comp_id"] == "LIG"
    assert row["decision"] == "separated"
    assert row["policy"] == "extract_separately"
    assert row["rule"] is None
    assert row["reason"] == NATIVE_REASON
    assert row["auth_asym_id"] == "C"
    assert row["label_asym_id"] == "L"
    other_rows = [
        item
        for category in COMPONENT_CATEGORIES
        if category != "native_control"
        for item in result.record["component_decisions"][category]
    ]
    assert all(locator(item) != ("L", "C", 501, "") for item in other_rows)


def test_second_ligand_label_is_other_ligand_with_different_decision(tmp_path):
    result = call_decide(frozen_directory(tmp_path))
    assert_decided(result)
    other = result.record["component_decisions"]["other_ligand"]
    assert len(other) == 1
    row = other[0]
    assert locator(row) == ("L2", "D", 502, "")
    assert row["comp_id"] == "LIG"
    assert row["decision"] == "removed"
    assert row["policy"] == "explicit_per_component"
    assert row["reason"] == "synthetic other ligand removal"
    protocol_ref = (
        component_protocol()["preparation"]["receptor"]["component_rules"]["other_ligand"]
    )
    assert row["rule"] == protocol_ref

    native_row = result.record["component_decisions"]["native_control"][0]
    assert native_row["comp_id"] == row["comp_id"] == "LIG"
    assert native_row["decision"] == "separated"
    assert row["decision"] == "removed"
    for category in COMPONENT_CATEGORIES:
        for item in result.record["component_decisions"][category]:
            if item["label_asym_id"] == "L2":
                assert category == "other_ligand"
            if item["comp_id"] == "LIG" and category != "native_control":
                assert item["label_asym_id"] != "L"


def test_default_rules_drive_decisions_reasons_and_explicit_refs(tmp_path):
    directory = frozen_directory(tmp_path)
    inputs = component_inputs()
    result = decide_components(directory, **inputs)
    assert_decided(result)
    decisions = result.record["component_decisions"]
    protocol_refs = inputs["protocol"]["preparation"]["receptor"]["component_rules"]
    rules = inputs["rule_bytes"]

    def check_category(category: str, expected: dict[tuple, tuple[str, str]]) -> None:
        rows = decisions[category]
        assert [locator(row) for row in rows] == sorted(expected)
        for row in rows:
            decision, reason = expected[locator(row)]
            assert row["decision"] == decision
            assert row["reason"] == reason
            assert row["policy"] == "explicit_per_component"
            reference = row["rule"]
            assert reference == protocol_refs[category]
            assert set(reference) == {"rule_id", "rule_version", "content_sha256"}
            raw = rules[(reference["rule_id"], reference["rule_version"])]
            assert reference["content_sha256"] == hashlib.sha256(raw).hexdigest()

    check_category(
        "water",
        {
            ("W", "W", 1, ""): ("removed", "synthetic water removal"),
            ("W", "W", 2, ""): ("removed", "synthetic water removal"),
            ("W", "W", 3, ""): ("removed", "synthetic water removal"),
        },
    )
    check_category(
        "metal",
        {
            ("M", "M", 201, ""): ("removed", "synthetic metal removal"),
            ("M", "M", 202, ""): ("kept", "synthetic metal instance retention"),
        },
    )
    check_category(
        "cofactor",
        {
            ("C1", "E", 301, ""): ("kept", "synthetic critical cofactor kept"),
            ("C2", "F", 302, ""): ("kept", "synthetic critical cofactor kept"),
            ("C3", "G", 303, ""): ("kept", "synthetic optional cofactor kept"),
        },
    )
    check_category(
        "other_ligand",
        {("L2", "D", 502, ""): ("removed", "synthetic other ligand removal")},
    )


def test_instance_rule_override_uses_insertion_code_at_same_auth_seq_num(tmp_path):
    spec = replace_residue(
        COMPONENT_BASE,
        "W",
        2,
        auth_seq_num=1,
        ins_code="A",
    )
    directory = frozen_directory(tmp_path, spec)
    raw, ref = rule_payload(
        "water",
        DEFAULT_RULE_IDS["water"],
        comp_id_rules=[
            {"comp_id": "HOH", "decision": "removed", "reason": "synthetic water removal"}
        ],
        instance_rules=[
            {
                "comp_id": "HOH",
                "label_asym_id": "W",
                "auth_asym_id": "W",
                "auth_seq_num": 1,
                "ins_code": "A",
                "decision": "kept",
                "reason": "synthetic insertion-coded water kept",
            }
        ],
    )
    protocol = bind_component_rules(component_protocol(), {"water": ref})
    rules = rule_bytes()
    rules[(ref["rule_id"], ref["rule_version"])] = raw
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_decided(result)
    water = result.record["component_decisions"]["water"]
    assert [locator(row) for row in water] == [
        ("W", "W", 1, ""),
        ("W", "W", 1, "A"),
        ("W", "W", 3, ""),
    ]
    by_key = {(row["auth_seq_num"], row["ins_code"]): row for row in water}
    assert by_key[(1, "")]["decision"] == "removed"
    assert by_key[(1, "")]["reason"] == "synthetic water removal"
    assert by_key[(1, "A")]["decision"] == "kept"
    assert by_key[(1, "A")]["reason"] == "synthetic insertion-coded water kept"
    assert by_key[(3, "")]["decision"] == "removed"
    for row in water:
        assert row["policy"] == "explicit_per_component"
        assert row["rule"] == ref


@pytest.mark.parametrize(
    ("policy", "decision", "reason"),
    [
        ("remove_all", "removed", "water_policy=remove_all (self-describing protocol policy)"),
        ("retain_all", "kept", "water_policy=retain_all (self-describing protocol policy)"),
    ],
)
def test_self_describing_water_policy_ignores_water_rule_bytes(
    tmp_path, policy, decision, reason
):
    directory = frozen_directory(tmp_path)
    protocol = set_policy(component_protocol(), "water", policy)
    assert protocol["preparation"]["receptor"]["component_rules"]["water"] is None
    rules = rule_bytes()
    del rules[(DEFAULT_RULE_IDS["water"], DEFAULT_RULE_VERSION)]
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_decided(result)
    water = result.record["component_decisions"]["water"]
    assert len(water) == 3
    for row in water:
        assert row["decision"] == decision
        assert row["policy"] == policy
        assert row["reason"] == reason
        assert row["rule"] is None
    assert result.record["protocol_id"] == validate_protocol(protocol)
    assert result.record["protocol_id"] != validate_protocol(component_protocol())
    assert result.record["component_decisions"]["metal"][1]["decision"] == "kept"


def test_mixed_remove_all_water_and_explicit_other_categories(tmp_path):
    directory = frozen_directory(tmp_path)
    protocol = set_policy(component_protocol(), "water", "remove_all")
    protocol = set_policy(protocol, "other_ligand", "retain_all")
    rules = rule_bytes()
    del rules[(DEFAULT_RULE_IDS["water"], DEFAULT_RULE_VERSION)]
    del rules[(DEFAULT_RULE_IDS["other_ligand"], DEFAULT_RULE_VERSION)]
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_decided(result)
    decisions = result.record["component_decisions"]
    assert all(
        row["decision"] == "removed" and row["rule"] is None and row["policy"] == "remove_all"
        for row in decisions["water"]
    )
    assert all(
        row["decision"] == "kept" and row["rule"] is None and row["policy"] == "retain_all"
        for row in decisions["other_ligand"]
    )
    assert decisions["other_ligand"][0]["reason"] == (
        "other_ligand_policy=retain_all (self-describing protocol policy)"
    )
    refs = protocol["preparation"]["receptor"]["component_rules"]
    for category in ("metal", "cofactor"):
        for row in decisions[category]:
            assert row["policy"] == "explicit_per_component"
            assert row["rule"] == refs[category]


def test_extra_rule_bytes_keys_are_ignored(tmp_path):
    directory = frozen_directory(tmp_path)
    rules = rule_bytes()
    rules[("synthetic-unused-rule", DEFAULT_RULE_VERSION)] = b'{"unused":true}'
    rules[("synthetic-unused-other", "2000.1-synthetic")] = b"not even strict json"
    baseline = call_decide(directory)
    result = call_decide(directory, rule_bytes=rules)
    assert_decided(baseline)
    assert_decided(result)
    assert canonical(result.record) == canonical(baseline.record)


# --- cofactor checks ----------------------------------------------------------------------------
def test_critical_cofactor_with_template_is_kept(tmp_path):
    result, ref, _ = custom_cofactor_case(
        tmp_path,
        comp_id_rules=[
            {
                "comp_id": "COF",
                "decision": "kept",
                "reason": "synthetic critical cofactor kept",
                "critical": True,
                "template": "COF-TPL",
            },
            {
                "comp_id": "FAD",
                "decision": "kept",
                "reason": "synthetic optional cofactor kept",
                "critical": False,
                "template": None,
            },
        ],
    )
    assert_decided(result)
    rows = result.record["component_decisions"]["cofactor"]
    assert [locator(row) for row in rows] == [
        ("C1", "E", 301, ""),
        ("C2", "F", 302, ""),
        ("C3", "G", 303, ""),
    ]
    assert [row["decision"] for row in rows] == ["kept", "kept", "kept"]
    for row in rows:
        assert row["rule"] == ref
        assert row["policy"] == "explicit_per_component"


def test_critical_cofactor_with_null_template_blocks_rows_and_record(tmp_path):
    result, ref, _ = custom_cofactor_case(
        tmp_path,
        comp_id_rules=[
            {
                "comp_id": "COF",
                "decision": "kept",
                "reason": "synthetic critical cofactor kept",
                "critical": True,
                "template": None,
            },
            {
                "comp_id": "FAD",
                "decision": "kept",
                "reason": "synthetic optional cofactor kept",
                "critical": False,
                "template": None,
            },
        ],
    )
    assert_blocked(
        result,
        codes=["component_decision_blocked", "critical_cofactor_unexpressed"],
    )
    rows = result.record["component_decisions"]["cofactor"]
    by_locator = {locator(row): row for row in rows}
    for key in (("C1", "E", 301, ""), ("C2", "F", 302, "")):
        row = by_locator[key]
        assert row["decision"] == "blocked"
        assert row["reason"] == "critical cofactor is not expressible by an offline template"
        assert row["policy"] == "explicit_per_component"
        assert row["rule"] == ref
    fad = by_locator[("C3", "G", 303, "")]
    assert fad["decision"] == "kept"
    assert fad["reason"] == "synthetic optional cofactor kept"
    assert fad["rule"] == ref
    water_rows = result.record["component_decisions"]["water"]
    assert all(row["decision"] != "blocked" for row in water_rows)


def test_non_critical_cofactor_with_null_template_is_kept(tmp_path):
    result, ref, _ = custom_cofactor_case(
        tmp_path,
        comp_id_rules=[
            {
                "comp_id": "COF",
                "decision": "kept",
                "reason": "synthetic critical cofactor kept",
                "critical": True,
                "template": "COF-TPL",
            },
            {
                "comp_id": "FAD",
                "decision": "kept",
                "reason": "synthetic optional cofactor kept",
                "critical": False,
                "template": None,
            },
        ],
    )
    assert_decided(result)
    fad = result.record["component_decisions"]["cofactor"][2]
    assert locator(fad) == ("C3", "G", 303, "")
    assert fad["decision"] == "kept"
    assert fad["rule"] == ref


def test_cofactor_instance_without_any_rule_entry_blocks_coverage_missing(tmp_path):
    result, ref, _ = custom_cofactor_case(
        tmp_path,
        comp_id_rules=[
            {
                "comp_id": "COF",
                "decision": "kept",
                "reason": "synthetic critical cofactor kept",
                "critical": True,
                "template": "COF-TPL",
            }
        ],
    )
    assert_blocked(
        result,
        codes=["component_decision_blocked", "component_rule_coverage_missing"],
    )
    rows = result.record["component_decisions"]["cofactor"]
    by_locator = {locator(row): row for row in rows}
    fad = by_locator[("C3", "G", 303, "")]
    assert fad["decision"] == "blocked"
    assert fad["reason"] == "no offline rule entry covers this instance"
    assert fad["policy"] == "explicit_per_component"
    assert fad["rule"] == ref
    for key in (("C1", "E", 301, ""), ("C2", "F", 302, "")):
        assert by_locator[key]["decision"] == "kept"


def test_rule_entry_explicit_block_decision_blocks_every_matching_row(tmp_path):
    raw, ref = rule_payload(
        "water",
        DEFAULT_RULE_IDS["water"],
        comp_id_rules=[
            {"comp_id": "HOH", "decision": "blocked", "reason": "synthetic water held"}
        ],
    )
    protocol = bind_component_rules(component_protocol(), {"water": ref})
    rules = rule_bytes()
    rules[(ref["rule_id"], ref["rule_version"])] = raw
    result = call_decide(
        frozen_directory(tmp_path), protocol=protocol, rule_bytes=rules
    )
    assert_blocked(result, codes=["component_decision_blocked"])
    water = result.record["component_decisions"]["water"]
    assert len(water) == 3
    for row in water:
        assert row["decision"] == "blocked"
        assert row["reason"] == "synthetic water held"
        assert row["policy"] == "explicit_per_component"
        assert row["rule"] == ref


# --- offline rule verification failures ---------------------------------------------------------
def test_hash_mismatch_from_modified_rule_bytes_keeps_bound_ref(tmp_path):
    directory = frozen_directory(tmp_path)
    category = "metal"
    protocol = component_protocol()
    bound_ref = copy.deepcopy(
        protocol["preparation"]["receptor"]["component_rules"][category]
    )
    raw, _ = rule_payload(
        category,
        DEFAULT_RULE_IDS[category],
        comp_id_rules=[
            {"comp_id": "ZN", "decision": "kept", "reason": "tampered metal rule"}
        ],
    )
    assert hashlib.sha256(raw).hexdigest() != bound_ref["content_sha256"]
    rules = rule_bytes()
    rules[(DEFAULT_RULE_IDS[category], DEFAULT_RULE_VERSION)] = raw
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_rule_unusable(result, category, "component_rule_hash_mismatch", bound_ref)
    for row in result.record["component_decisions"][category]:
        assert row["rule"]["content_sha256"] == bound_ref["content_sha256"]


def test_hash_mismatch_from_wrong_protocol_reference(tmp_path):
    directory = frozen_directory(tmp_path)
    protocol = component_protocol()
    current = protocol["preparation"]["receptor"]["component_rules"]["water"]
    wrong_sha = "0" * 64 if current["content_sha256"] != "0" * 64 else "1" * 64
    protocol["preparation"]["receptor"]["component_rules"]["water"] = {
        **current,
        "content_sha256": wrong_sha,
    }
    bound_ref = copy.deepcopy(
        protocol["preparation"]["receptor"]["component_rules"]["water"]
    )
    result = call_decide(directory, protocol=protocol)
    assert_rule_unusable(result, "water", "component_rule_hash_mismatch", bound_ref)
    for row in result.record["component_decisions"]["water"]:
        assert row["rule"]["content_sha256"] == wrong_sha


def test_missing_rule_bytes_key_blocks_category(tmp_path):
    directory = frozen_directory(tmp_path)
    protocol = component_protocol()
    bound_ref = copy.deepcopy(
        protocol["preparation"]["receptor"]["component_rules"]["metal"]
    )
    rules = rule_bytes()
    del rules[(DEFAULT_RULE_IDS["metal"], DEFAULT_RULE_VERSION)]
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_rule_unusable(result, "metal", "component_rule_missing", bound_ref)


@pytest.mark.parametrize(
    "payload",
    [None, b"", b" \n\t ", b"\r\n"],
    ids=["none", "empty", "spaces-newline", "crlf"],
)
def test_none_empty_or_whitespace_rule_bytes_are_reported_missing(tmp_path, payload):
    directory = frozen_directory(tmp_path)
    protocol = component_protocol()
    bound_ref = copy.deepcopy(
        protocol["preparation"]["receptor"]["component_rules"]["metal"]
    )
    rules = rule_bytes()
    rules[(DEFAULT_RULE_IDS["metal"], DEFAULT_RULE_VERSION)] = payload
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_rule_unusable(result, "metal", "component_rule_missing", bound_ref)


@pytest.mark.parametrize(
    "payload",
    ["not bytes", bytearray(b"{}"), 5],
    ids=["str", "bytearray", "int"],
)
def test_non_bytes_rule_payload_is_invalid(tmp_path, payload):
    directory = frozen_directory(tmp_path)
    protocol = component_protocol()
    bound_ref = copy.deepcopy(
        protocol["preparation"]["receptor"]["component_rules"]["metal"]
    )
    rules = rule_bytes()
    rules[(DEFAULT_RULE_IDS["metal"], DEFAULT_RULE_VERSION)] = payload
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_rule_unusable(result, "metal", "component_rule_invalid", bound_ref)


def _duplicate_key_raw() -> bytes:
    return (
        '{"schema_version":"1.0",'
        f'"rule_id":"{DEFAULT_RULE_IDS["metal"]}",'
        f'"rule_version":"{DEFAULT_RULE_VERSION}",'
        '"category":"metal","category":"metal",'
        '"comp_id_rules":[],"instance_rules":[]}'
    ).encode()


def _nan_raw() -> bytes:
    return (
        '{"schema_version":"1.0",'
        f'"rule_id":"{DEFAULT_RULE_IDS["metal"]}",'
        f'"rule_version":"{DEFAULT_RULE_VERSION}",'
        '"category":"metal","comp_id_rules":['
        '{"comp_id":"ZN","decision":"removed","reason":NaN}'
        '],"instance_rules":[]}'
    ).encode()


@pytest.mark.parametrize(
    "raw",
    [
        _duplicate_key_raw(),
        _nan_raw(),
        b"\xff\xfe\xfd",
        b"{",
    ],
    ids=["duplicate-key", "nan", "non-utf8", "syntax"],
)
def test_non_strict_json_rule_payload_is_invalid(tmp_path, raw):
    directory = frozen_directory(tmp_path)
    protocol, rules = with_bound_rule(component_protocol(), rule_bytes(), "metal", raw)
    bound_ref = copy.deepcopy(
        protocol["preparation"]["receptor"]["component_rules"]["metal"]
    )
    assert bound_ref["content_sha256"] == hashlib.sha256(raw).hexdigest()
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_rule_unusable(result, "metal", "component_rule_invalid", bound_ref)


@pytest.mark.parametrize(
    "raw",
    [
        rule_payload(
            "metal",
            "synthetic-other-metal",
            comp_id_rules=[
                {"comp_id": "ZN", "decision": "removed", "reason": "synthetic other metal"}
            ],
        )[0],
        rule_payload(
            "metal",
            DEFAULT_RULE_IDS["metal"],
            rule_version="2000.2-synthetic",
            comp_id_rules=[
                {"comp_id": "ZN", "decision": "removed", "reason": "synthetic other version"}
            ],
        )[0],
        rule_payload(
            "water",
            DEFAULT_RULE_IDS["metal"],
            comp_id_rules=[
                {"comp_id": "ZN", "decision": "removed", "reason": "synthetic wrong category"}
            ],
        )[0],
    ],
    ids=["rule-id", "rule-version", "category"],
)
def test_rule_identity_mismatch_is_invalid(tmp_path, raw):
    directory = frozen_directory(tmp_path)
    protocol, rules = with_bound_rule(
        component_protocol(),
        rule_bytes(),
        "metal",
        raw,
        rule_id=DEFAULT_RULE_IDS["metal"],
        rule_version=DEFAULT_RULE_VERSION,
    )
    bound_ref = copy.deepcopy(
        protocol["preparation"]["receptor"]["component_rules"]["metal"]
    )
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_rule_unusable(result, "metal", "component_rule_invalid", bound_ref)


def test_rule_document_failing_rule_schema_is_invalid(tmp_path):
    directory = frozen_directory(tmp_path)
    raw, _ = rule_payload(
        "metal",
        DEFAULT_RULE_IDS["metal"],
        comp_id_rules=[
            {"comp_id": "ZN", "decision": "removed", "reason": " "}
        ],
    )
    protocol, rules = with_bound_rule(component_protocol(), rule_bytes(), "metal", raw)
    bound_ref = copy.deepcopy(
        protocol["preparation"]["receptor"]["component_rules"]["metal"]
    )
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_rule_unusable(result, "metal", "component_rule_invalid", bound_ref)


def test_duplicate_comp_id_rules_are_refused(tmp_path):
    directory = frozen_directory(tmp_path)
    raw, _ = rule_payload(
        "metal",
        DEFAULT_RULE_IDS["metal"],
        comp_id_rules=[
            {"comp_id": "ZN", "decision": "removed", "reason": "synthetic removal one"},
            {"comp_id": "ZN", "decision": "kept", "reason": "synthetic retention two"},
        ],
    )
    assert raw != rule_bytes()[(DEFAULT_RULE_IDS["metal"], DEFAULT_RULE_VERSION)]
    protocol, rules = with_bound_rule(component_protocol(), rule_bytes(), "metal", raw)
    bound_ref = copy.deepcopy(
        protocol["preparation"]["receptor"]["component_rules"]["metal"]
    )
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_rule_unusable(result, "metal", "component_rule_duplicate", bound_ref)


def test_duplicate_instance_rule_locators_are_refused(tmp_path):
    directory = frozen_directory(tmp_path)
    raw, _ = rule_payload(
        "metal",
        DEFAULT_RULE_IDS["metal"],
        instance_rules=[
            {
                "comp_id": "ZN",
                "label_asym_id": "M",
                "auth_asym_id": "M",
                "auth_seq_num": 202,
                "ins_code": "",
                "decision": "kept",
                "reason": "synthetic first rule",
            },
            {
                "comp_id": "ZN",
                "label_asym_id": "M",
                "auth_asym_id": "M",
                "auth_seq_num": 202,
                "ins_code": "",
                "decision": "removed",
                "reason": "synthetic second rule",
            },
        ],
    )
    assert raw != rule_bytes()[(DEFAULT_RULE_IDS["metal"], DEFAULT_RULE_VERSION)]
    protocol, rules = with_bound_rule(component_protocol(), rule_bytes(), "metal", raw)
    bound_ref = copy.deepcopy(
        protocol["preparation"]["receptor"]["component_rules"]["metal"]
    )
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_rule_unusable(result, "metal", "component_rule_duplicate", bound_ref)


# --- native control target variants -------------------------------------------------------------
def test_absent_native_control_label_blocks_with_native_control_absent(tmp_path):
    directory = frozen_directory(tmp_path)
    result = call_decide(directory, control_label_asym_id="NOPE")
    assert_blocked(result, codes=["native_control_absent"])
    assert result.record["native_control_target"] == {
        "comp_id": "LIG",
        "label_asym_id": "NOPE",
    }
    assert result.record["component_decisions"]["native_control"] == []
    other = result.record["component_decisions"]["other_ligand"]
    assert [locator(row) for row in other] == [
        ("L", "C", 501, ""),
        ("L2", "D", 502, ""),
    ]
    assert all(row["decision"] == "removed" for row in other)
    rendered = "\n".join(result.problems)
    assert "LIG" in rendered
    assert "NOPE" in rendered


def test_absent_native_control_comp_on_label_blocks(tmp_path):
    directory = frozen_directory(tmp_path)
    result = call_decide(directory, control_comp_id="HOH", control_label_asym_id="L")
    assert_blocked(result, codes=["native_control_absent"])
    assert result.record["component_decisions"]["native_control"] == []
    other = result.record["component_decisions"]["other_ligand"]
    assert [locator(row) for row in other] == [
        ("L", "C", 501, ""),
        ("L2", "D", 502, ""),
    ]
    assert len(result.record["component_decisions"]["water"]) == 3
    rendered = "\n".join(result.problems)
    assert "HOH" in rendered
    assert "L" in rendered


def test_native_control_target_requires_both_comp_and_label(tmp_path):
    directory = frozen_directory(tmp_path)
    result = call_decide(directory, control_label_asym_id="L2")
    assert_decided(result)
    native = result.record["component_decisions"]["native_control"]
    assert [locator(row) for row in native] == [("L2", "D", 502, "")]
    assert native[0]["comp_id"] == "LIG"
    assert native[0]["decision"] == "separated"
    other = result.record["component_decisions"]["other_ligand"]
    assert [locator(row) for row in other] == [("L", "C", 501, "")]
    assert other[0]["comp_id"] == "LIG"
    assert other[0]["decision"] == "removed"


# --- assembly-blocked early return --------------------------------------------------------------
def test_symmetry_expansion_assembly_block_returns_schema_valid_blocked_record(tmp_path):
    spec = replace(
        COMPONENT_BASE,
        gen_rows=(("1", "(1)(2-2)", DEFAULT_ASYM_LIST),),
    )
    directory = frozen_directory(tmp_path, spec)
    result = call_decide(directory)
    assert_blocked(
        result,
        codes=[
            "assembly_blocked",
            "no_retained_protein_chain",
            "symmetry_expansion_required",
        ],
    )
    record = result.record
    assert all(rows == [] for rows in record["component_decisions"].values())
    assert record["retained_protein_chains"] == []
    assert record["source"]["requires_symmetry_expansion"] is True
    assert record["source"]["model_count"] == 1
    assert record["native_control_target"] == {
        "comp_id": CONTROL_COMP_ID,
        "label_asym_id": CONTROL_LABEL_ASYM_ID,
    }
    assert len(record["component_classes"]) == 5
    rendered = "\n".join(result.problems)
    assert "symmetry" in rendered.lower()


def test_multiple_models_assembly_block_returns_schema_valid_blocked_record(tmp_path):
    spec = replace(
        COMPONENT_BASE,
        protein_chains=(
            COMPONENT_BASE.protein_chains[0],
            replace(COMPONENT_BASE.protein_chains[1], model=2),
        ),
    )
    directory = frozen_directory(tmp_path, spec)
    result = call_decide(directory)
    assert_blocked(
        result,
        codes=[
            "assembly_blocked",
            "multiple_models",
            "no_retained_protein_chain",
        ],
    )
    record = result.record
    assert all(rows == [] for rows in record["component_decisions"].values())
    assert record["retained_protein_chains"] == []
    assert record["source"]["model_count"] == 2
    assert record["source"]["requires_symmetry_expansion"] is False
    assert "multiple models" in "\n".join(result.problems)


def test_missing_assembly_id_blocks_with_assembly_blocked(tmp_path):
    directory = frozen_directory(tmp_path)
    result = call_decide(directory, assembly_id="2")
    assert_blocked(
        result,
        codes=["assembly_blocked", "no_retained_protein_chain"],
    )
    record = result.record
    assert record["assembly_id"] == "2"
    assert all(rows == [] for rows in record["component_decisions"].values())
    assert record["retained_protein_chains"] == []
    assert "assembly_id '2' is absent" in "\n".join(result.problems)


def test_assembly_block_returns_before_rule_evaluation(tmp_path):
    spec = replace(
        COMPONENT_BASE,
        gen_rows=(("1", "(1)(2-2)", DEFAULT_ASYM_LIST),),
    )
    directory = frozen_directory(tmp_path, spec)
    result = call_decide(directory, rule_bytes={})
    assert_blocked(
        result,
        codes=[
            "assembly_blocked",
            "no_retained_protein_chain",
            "symmetry_expansion_required",
        ],
    )


# --- determinism --------------------------------------------------------------------------------
def test_decide_is_deterministic_across_calls_and_directories(tmp_path):
    first_dir = frozen_directory(tmp_path, name="first")
    second_dir = frozen_directory(tmp_path, name="second")
    inputs = component_inputs()
    first = decide_components(first_dir, **inputs)
    second = decide_components(first_dir, **inputs)
    third = decide_components(second_dir, **inputs)
    assert_decided(first)
    assert canonical(first.record) == canonical(second.record) == canonical(third.record)
    assert first.problems == second.problems == third.problems == ()


def test_shuffled_component_classes_mapping_is_normalized(tmp_path):
    directory = frozen_directory(tmp_path)
    baseline = call_decide(directory)
    shuffled = dict(reversed(list(component_classes().items())))
    assert list(shuffled) != list(component_classes())
    result = call_decide(directory, component_classes=shuffled)
    assert_decided(baseline)
    assert_decided(result)
    assert canonical(result.record) == canonical(baseline.record)
    comp_ids = [item["comp_id"] for item in result.record["component_classes"]]
    assert comp_ids == sorted(comp_ids)


def test_shuffled_instance_rules_order_changes_protocol_id_but_not_decisions(tmp_path):
    directory = frozen_directory(tmp_path)
    comp_rules = [
        {"comp_id": "ZN", "decision": "removed", "reason": "synthetic metal removal"}
    ]
    rule_201 = {
        "comp_id": "ZN",
        "label_asym_id": "M",
        "auth_asym_id": "M",
        "auth_seq_num": 201,
        "ins_code": "",
        "decision": "removed",
        "reason": "synthetic metal M201 explicit",
    }
    rule_202 = {
        "comp_id": "ZN",
        "label_asym_id": "M",
        "auth_asym_id": "M",
        "auth_seq_num": 202,
        "ins_code": "",
        "decision": "kept",
        "reason": "synthetic metal M202 explicit",
    }
    raw_a, ref_a = rule_payload(
        "metal",
        DEFAULT_RULE_IDS["metal"],
        comp_id_rules=comp_rules,
        instance_rules=[rule_201, rule_202],
    )
    raw_b, ref_b = rule_payload(
        "metal",
        DEFAULT_RULE_IDS["metal"],
        comp_id_rules=comp_rules,
        instance_rules=[rule_202, rule_201],
    )
    assert raw_a != raw_b
    assert ref_a["content_sha256"] != ref_b["content_sha256"]
    protocol_a = bind_component_rules(component_protocol(), {"metal": ref_a})
    protocol_b = bind_component_rules(component_protocol(), {"metal": ref_b})
    assert validate_protocol(protocol_a) != validate_protocol(protocol_b)
    rules_a = rule_bytes()
    rules_a[(ref_a["rule_id"], ref_a["rule_version"])] = raw_a
    rules_b = rule_bytes()
    rules_b[(ref_b["rule_id"], ref_b["rule_version"])] = raw_b
    first = call_decide(directory, protocol=protocol_a, rule_bytes=rules_a)
    second = call_decide(directory, protocol=protocol_b, rule_bytes=rules_b)
    assert_decided(first)
    assert_decided(second)
    assert first.record["protocol_id"] != second.record["protocol_id"]
    assert first.record["reason_codes"] == second.record["reason_codes"] == []
    assert first.problems == second.problems == ()
    metal_first = {
        locator(row): row for row in first.record["component_decisions"]["metal"]
    }
    metal_second = {
        locator(row): row for row in second.record["component_decisions"]["metal"]
    }
    for key in (("M", "M", 201, ""), ("M", "M", 202, "")):
        left, right = metal_first[key], metal_second[key]
        for field in (
            "comp_id",
            "label_asym_id",
            "auth_asym_id",
            "auth_seq_num",
            "ins_code",
            "decision",
            "reason",
            "policy",
        ):
            assert left[field] == right[field], field
        assert left["rule"]["rule_id"] == right["rule"]["rule_id"]
        assert left["rule"]["rule_version"] == right["rule"]["rule_version"]
        assert left["rule"]["content_sha256"] != right["rule"]["content_sha256"]
    for category in ("water", "cofactor", "native_control"):
        assert (
            first.record["component_decisions"][category]
            == second.record["component_decisions"][category]
        )
    assert metal_first[("M", "M", 201, "")]["decision"] == "removed"
    assert metal_first[("M", "M", 201, "")]["reason"] == "synthetic metal M201 explicit"
    assert metal_first[("M", "M", 202, "")]["decision"] == "kept"
    assert metal_first[("M", "M", 202, "")]["reason"] == "synthetic metal M202 explicit"
    # The two metal rows keep identical outcomes and bound identities; only the bound
    # content hash follows the reordered rule bytes.
    assert metal_first[("M", "M", 201, "")]["rule"] == ref_a
    assert metal_second[("M", "M", 201, "")]["rule"] == ref_b


def test_reordered_non_protein_atom_rows_produce_identical_decisions(tmp_path):
    ordered = frozen_directory(tmp_path, name="ordered")
    spec = replace(COMPONENT_BASE, reverse_non_protein=True)
    reversed_dir = frozen_directory(tmp_path, spec, name="reversed")
    assert structure_path(ordered).read_bytes() != structure_path(reversed_dir).read_bytes()
    inputs = component_inputs()
    first = decide_components(ordered, **inputs)
    second = decide_components(reversed_dir, **inputs)
    assert_decided(first)
    assert_decided(second)
    assert first.record["component_decisions"] == second.record["component_decisions"]
    assert first.record["reason_codes"] == second.record["reason_codes"] == []
    assert first.record["protocol_id"] == second.record["protocol_id"]
    assert (
        first.record["source"]["structure_file"]["sha256"]
        != second.record["source"]["structure_file"]["sha256"]
    )
    assert (
        first.record["source"]["acquisition_record_sha256"]
        != second.record["source"]["acquisition_record_sha256"]
    )


# --- input validation failures ------------------------------------------------------------------
def test_unclassified_non_native_component_raises_input_error(tmp_path):
    directory = frozen_directory(tmp_path)
    classes = component_classes()
    del classes["ZN"]
    with pytest.raises(InputError) as caught:
        call_decide(directory, component_classes=classes)
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "unclassified" in caught.value.message
    assert "ZN" in rendered
    assert "M" in rendered


@pytest.mark.parametrize(
    "bad_mapping",
    [
        {"HOH": "water", "ZN": "native_control"},
        {"HOH": "water", "ZN": "ligand"},
        {"HO-H": "water"},
        {"": "water"},
        None,
        ["HOH"],
    ],
    ids=[
        "native-control-category",
        "unknown-category",
        "bad-key-hyphen",
        "empty-key",
        "none",
        "list",
    ],
)
def test_invalid_component_classes_raise_input_error(tmp_path, bad_mapping):
    directory = frozen_directory(tmp_path)
    with pytest.raises(InputError) as caught:
        call_decide(directory, component_classes=bad_mapping)
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "component_classes" in rendered


@pytest.mark.parametrize(
    ("overrides", "fragment"),
    [
        ({"receptor_id": "BAD"}, "receptor_id"),
        ({"receptor_id": "REC-0123456789AB"}, "receptor_id"),
        ({"control_comp_id": "?"}, "control_comp_id"),
        ({"control_comp_id": "LI-G"}, "control_comp_id"),
        ({"control_label_asym_id": ""}, "control_label_asym_id"),
        ({"rule_bytes": []}, "rule_bytes"),
        ({"rule_bytes": None}, "rule_bytes"),
    ],
    ids=[
        "short-receptor",
        "upper-receptor",
        "bad-control-comp",
        "hyphen-control-comp",
        "empty-control-label",
        "rule-bytes-list",
        "rule-bytes-none",
    ],
)
def test_invalid_scalar_and_rule_mapping_inputs_raise_input_error(
    tmp_path, overrides, fragment
):
    directory = frozen_directory(tmp_path)
    with pytest.raises(InputError) as caught:
        call_decide(directory, **overrides)
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert fragment in rendered


@pytest.mark.parametrize("bad_seq", [".", "abc", "1.0", "1234567890", " 1"])
def test_non_integer_auth_seq_id_raises_input_error(tmp_path, bad_seq):
    spec = replace_residue(COMPONENT_BASE, "W", 2, auth_seq_num=bad_seq)
    directory = frozen_directory(tmp_path, spec, name="bad-seq")
    with pytest.raises(InputError) as caught:
        call_decide(directory)
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "auth_seq_id" in rendered
    assert "atom_site[" in rendered


def test_resynced_bad_auth_seq_id_structure_raises_input_error(tmp_path):
    directory = frozen_directory(tmp_path)
    bad_spec = replace_residue(COMPONENT_BASE, "W", 2, auth_seq_num="abc")
    raw = mmcif_text(bad_spec).encode("utf-8")
    assert raw != structure_path(directory).read_bytes()
    sync_structure_bytes(directory, raw)
    with pytest.raises(InputError) as caught:
        call_decide(directory)
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "auth_seq_id" in rendered
    assert "atom_site[" in rendered


def test_bad_insertion_code_raises_input_error(tmp_path):
    spec = replace_residue(COMPONENT_BASE, "W", 2, ins_code="AB")
    directory = frozen_directory(tmp_path, spec, name="bad-ins")
    with pytest.raises(InputError) as caught:
        call_decide(directory)
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "pdbx_PDB_ins_code" in rendered
    assert "atom_site[" in rendered


def test_conflicting_comp_id_within_one_occurrence_raises_input_error(tmp_path):
    spec = replace_residue(
        COMPONENT_BASE,
        "W",
        2,
        auth_seq_num=1,
        comp_id="ZN",
    )
    directory = frozen_directory(tmp_path, spec, name="conflict")
    with pytest.raises(InputError) as caught:
        call_decide(directory)
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "HOH" in rendered
    assert "ZN" in rendered
    assert "W" in rendered


def test_invalid_protocol_raises_input_error(tmp_path):
    directory = frozen_directory(tmp_path)
    protocol = component_protocol()
    del protocol["preparation"]["receptor"]["water_policy"]
    with pytest.raises(InputError) as caught:
        call_decide(directory, protocol=protocol)
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "water_policy" in rendered


def test_declared_receptor_chain_only_keeps_only_declared_chain(tmp_path):
    directory = frozen_directory(tmp_path)
    protocol = component_protocol()
    protocol["preparation"]["receptor"]["protein_chain_policy"] = (
        "declared_receptor_chain_only"
    )
    declared = [{"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"}]
    result = call_decide(directory, protocol=protocol, declared_chains=declared)
    assert_decided(result)
    assert result.record["retained_protein_chains"] == [
        {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"}
    ]
    assert len(result.record["component_decisions"]["water"]) == 3
    assert len(result.record["component_decisions"]["native_control"]) == 1
    assert result.record["protocol_id"] == validate_protocol(protocol)
