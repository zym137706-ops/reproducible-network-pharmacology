"""Synthetic contract tests for M3.4.1 receptor preparation validation."""

from __future__ import annotations

import copy

import pytest
from test_dock_preparation_schemas import receptor_record
from test_docking_protocol import rule, synthetic_protocol

from rnp.docking import validate_protocol, validate_receptor_contract
from rnp.errors import InputError

COMPONENT_POLICIES = (
    ("water_policy", "water"),
    ("metal_policy", "metal"),
    ("cofactor_policy", "cofactor"),
    ("other_ligand_policy", "other_ligand"),
)


def _rule_references(node):
    if isinstance(node, dict):
        if {"rule_id", "rule_version", "content_sha256"} <= node.keys():
            yield node
        else:
            for value in node.values():
                yield from _rule_references(value)
    elif isinstance(node, list):
        for value in node:
            yield from _rule_references(value)


def _rule_bytes(protocol: dict) -> dict[tuple[str, str], bytes]:
    return {
        (reference["rule_id"], reference["rule_version"]): reference["rule_id"].encode()
        for reference in _rule_references(protocol["preparation"]["receptor"])
    }


def _contract() -> tuple[dict, dict, dict[tuple[str, str], bytes]]:
    protocol = synthetic_protocol()
    protocol["preparation"]["receptor"]["protein_chain_policy"] = (
        "all_assembly_protein_chains"
    )
    protocol_id = validate_protocol(protocol)

    record = receptor_record()
    record["outputs"]["receptor_pdb"]["sha256"] = "9" * 64
    record["protocol_id"] = protocol_id
    record["missing_atom_residues"] = []
    record["nonstandard_residue_decisions"] = []
    return protocol, record, _rule_bytes(protocol)


def test_valid_contract_returns_protocol_id():
    protocol, record, rules = _contract()
    assert validate_receptor_contract(protocol, record, rule_bytes=rules) == record["protocol_id"]


@pytest.mark.parametrize(
    "change",
    ["swapped-version", "empty", "non-bytes", "template", "same-digest", "spurious-reason"],
)
def test_contract_rejects_false_evidence(change):
    protocol, record, rules = _contract()
    key = next(iter(rules))
    if change == "swapped-version":
        rules[key[0], "another-version"] = rules.pop(key)
    elif change == "empty":
        rules[key] = b""
    elif change == "non-bytes":
        rules[key] = bytearray(rules[key])
    elif change == "template":
        record["nonstandard_residue_decisions"] = receptor_record()["nonstandard_residue_decisions"]
    elif change == "same-digest":
        record["outputs"]["receptor_pdb"]["sha256"] = record["outputs"]["receptor_pdbqt"]["sha256"]
    else:
        record.update(status="blocked", reason_codes=["multiple_models"])
    with pytest.raises(InputError):
        validate_receptor_contract(protocol, record, rule_bytes=rules)


def test_explicit_offline_template_needs_its_own_bound_bytes():
    protocol, record, rules = _contract()
    receptor = protocol["preparation"]["receptor"]
    receptor["modified_residue_policy"] = "explicit_template_only"
    receptor["modified_residue_rule"] = rule("template-map")
    record["protocol_id"] = validate_protocol(protocol)
    record["nonstandard_residue_decisions"] = receptor_record()["nonstandard_residue_decisions"]
    with pytest.raises(InputError) as error:
        validate_receptor_contract(protocol, record, rule_bytes=rules)
    assert any("modified_residue_rule" in detail for detail in error.value.details)
    assert validate_receptor_contract(
        protocol, record, rule_bytes=_rule_bytes(protocol)
    ) == record["protocol_id"]


@pytest.mark.parametrize("variant", ["missing", "extra", "wrong-bytes"])
def test_rule_bytes_must_match_the_bound_receptor_rules(variant):
    protocol, record, rules = _contract()
    if variant == "missing":
        rules.pop(next(iter(rules)))
    elif variant == "extra":
        rules[("synthetic-extra", "2000.1-synthetic")] = b"synthetic-extra"
    else:
        key = next(iter(rules))
        rules[key] = b"tampered-content"

    with pytest.raises(InputError):
        validate_receptor_contract(protocol, record, rule_bytes=rules)


def test_record_protocol_binding_must_be_recomputed_when_protocol_changes():
    protocol, record, rules = _contract()
    changed = copy.deepcopy(protocol)
    changed["sampling"]["seeds"] = [13, 41]
    changed_id = validate_protocol(changed)
    assert changed_id != record["protocol_id"]

    with pytest.raises(InputError):
        validate_receptor_contract(changed, record, rule_bytes=rules)

    record["protocol_id"] = changed_id
    assert validate_receptor_contract(changed, record, rule_bytes=rules) == changed_id


def test_missing_atom_prepared_is_rejected_and_blocked_record_is_accepted():
    protocol, record, rules = _contract()
    record["missing_atom_residues"] = receptor_record()["missing_atom_residues"]
    with pytest.raises(InputError):
        validate_receptor_contract(protocol, record, rule_bytes=rules)

    residue = record["missing_atom_residues"][0]
    residue["decision"] = "blocked"
    residue["reason"] = "synthetic missing atom blocks preparation"
    record["status"] = "blocked"
    record["reason_codes"] = ["missing_atom_residue_blocked"]
    assert validate_receptor_contract(protocol, record, rule_bytes=rules) == record["protocol_id"]


@pytest.mark.parametrize("source_type", ["researcher_record", "institutional_record"])
def test_non_synthetic_confirmation_source_is_rejected(source_type):
    protocol, record, rules = _contract()
    protocol["confirmation_source"]["source_type"] = source_type
    record["protocol_id"] = validate_protocol(protocol)

    with pytest.raises(InputError):
        validate_receptor_contract(protocol, record, rule_bytes=rules)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("protein_chain_policy", "declared_receptor_chain_only"),
        ("missing_atom_policy", "explicit_deletion_only"),
        ("water_policy", "remove_all"),
        ("water_policy", "retain_all"),
        ("metal_policy", "remove_all"),
        ("metal_policy", "retain_all"),
        ("cofactor_policy", "remove_all"),
        ("cofactor_policy", "retain_all"),
        ("other_ligand_policy", "remove_all"),
        ("other_ligand_policy", "retain_all"),
        ("alternate_location_policy", "highest_occupancy"),
        ("alternate_location_policy", "first_altloc"),
    ],
)
def test_receptor_policies_outside_the_synthetic_contract_are_rejected(field, value):
    protocol, record, _ = _contract()
    receptor = protocol["preparation"]["receptor"]
    receptor[field] = value

    for policy_field, component in COMPONENT_POLICIES:
        if field == policy_field:
            receptor["component_rules"][component] = None
            record["component_decisions"][component] = []
    if field == "alternate_location_policy":
        receptor["alternate_location_rule"] = None
        record["alternate_conformer_decisions"] = []
    elif field == "missing_atom_policy":
        receptor["missing_atom_rule"] = rule("missing")

    record["protocol_id"] = validate_protocol(protocol)
    with pytest.raises(InputError):
        validate_receptor_contract(
            protocol,
            record,
            rule_bytes=_rule_bytes(protocol),
        )
