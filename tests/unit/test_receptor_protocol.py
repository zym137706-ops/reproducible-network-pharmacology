"""Synthetic M3.4.1 receptor-protocol contract tests; no real systems or G11 values."""

from __future__ import annotations

import copy

import pytest
from jsonschema import Draft202012Validator
from test_docking_protocol import at, rule, synthetic_protocol

from rnp.config import load_schema
from rnp.docking.protocol import validate_protocol
from rnp.errors import InputError


def rejected(document: dict) -> str:
    with pytest.raises(InputError) as caught:
        validate_protocol(document)
    return "\n".join([caught.value.message, *caught.value.details])


def receptor(document: dict | None = None) -> dict:
    protocol = synthetic_protocol() if document is None else document
    return protocol["preparation"]["receptor"]


def test_strict_m3_4_1_required_values_remain_representable():
    protocol = at(
        synthetic_protocol(),
        ("preparation", "receptor", "protein_chain_policy"),
        "all_assembly_protein_chains",
    )
    assert receptor(protocol)["missing_atom_policy"] == "block"
    assert Draft202012Validator(load_schema("docking_protocol")).is_valid(protocol)
    assert validate_protocol(protocol)


def test_generic_receptor_options_remain_compatible():
    protocol = synthetic_protocol()
    rec = receptor(protocol)
    rec["protein_chain_policy"] = "declared_receptor_chain_only"

    for slot in ("water", "metal", "cofactor", "other_ligand"):
        for policy in ("remove_all", "retain_all"):
            candidate = copy.deepcopy(protocol)
            item = receptor(candidate)
            item[f"{slot}_policy"] = policy
            item["component_rules"][slot] = None
            assert validate_protocol(candidate)

    candidate = copy.deepcopy(protocol)
    item = receptor(candidate)
    item["missing_atom_policy"] = "explicit_deletion_only"
    item["missing_atom_rule"] = rule("missing-atoms")
    assert validate_protocol(candidate)

    for policy in ("highest_occupancy", "first_altloc"):
        candidate = copy.deepcopy(protocol)
        item = receptor(candidate)
        item["alternate_location_policy"] = policy
        item["alternate_location_rule"] = None
        assert validate_protocol(candidate)

    candidate = copy.deepcopy(protocol)
    item = receptor(candidate)
    item["protonation_policy"] = "locked_template_map"
    assert validate_protocol(candidate)

    candidate = copy.deepcopy(protocol)
    item = receptor(candidate)
    item["modified_residue_policy"] = "explicit_template_only"
    item["modified_residue_rule"] = rule("modified-residues")
    assert validate_protocol(candidate)


@pytest.mark.parametrize(
    ("policy_field", "rule_path", "explicit_policy", "self_describing_policies"),
    [
        (
            "water_policy",
            ("component_rules", "water"),
            "explicit_per_component",
            ("remove_all", "retain_all"),
        ),
        (
            "metal_policy",
            ("component_rules", "metal"),
            "explicit_per_component",
            ("remove_all", "retain_all"),
        ),
        (
            "cofactor_policy",
            ("component_rules", "cofactor"),
            "explicit_per_component",
            ("remove_all", "retain_all"),
        ),
        (
            "other_ligand_policy",
            ("component_rules", "other_ligand"),
            "explicit_per_component",
            ("remove_all", "retain_all"),
        ),
        (
            "alternate_location_policy",
            ("alternate_location_rule",),
            "explicit_per_residue",
            ("highest_occupancy", "first_altloc"),
        ),
        (
            "missing_atom_policy",
            ("missing_atom_rule",),
            "explicit_deletion_only",
            ("block",),
        ),
        (
            "modified_residue_policy",
            ("modified_residue_rule",),
            "explicit_template_only",
            ("block",),
        ),
    ],
)
def test_delegating_and_self_describing_receptor_policies_require_matching_references(
    policy_field, rule_path, explicit_policy, self_describing_policies
):
    explicit = at(
        synthetic_protocol(),
        ("preparation", "receptor", policy_field),
        explicit_policy,
    )
    missing_rule = at(
        explicit,
        ("preparation", "receptor", *rule_path),
        None,
    )
    assert ".".join(("preparation", "receptor", *rule_path)) in rejected(missing_rule)

    for policy in self_describing_policies:
        candidate = synthetic_protocol()
        item = receptor(candidate)
        item[policy_field] = policy
        bound = item
        for part in rule_path[:-1]:
            bound = bound[part]
        bound[rule_path[-1]] = rule(f"self-describing-{policy_field}")
        message = rejected(candidate)
        assert ".".join(("preparation", "receptor", *rule_path)) in message


def test_receptor_protonation_reference_is_never_null():
    for policy in ("explicit_per_residue", "locked_template_map"):
        protocol = synthetic_protocol()
        rec = receptor(protocol)
        rec["protonation_policy"] = policy
        rec["protonation_rule"] = None
        assert "preparation.receptor.protonation_rule" in rejected(protocol)


@pytest.mark.parametrize("field", ["rule_id", "rule_version", "content_sha256"])
@pytest.mark.parametrize(
    "value",
    [
        "",
        " ",
        "   ",
        "\t",
        "\n",
        "\u00a0",
        " padded",
        "padded ",
        "line\nbreak",
    ],
)
def test_blank_or_whitespace_rule_reference_fields_are_refused(field, value):
    protocol = synthetic_protocol()
    receptor(protocol)["component_rules"]["water"][field] = value
    message = rejected(protocol)
    assert "preparation.receptor.component_rules.water" in message
    assert field in message


def test_same_rule_id_and_version_may_bind_only_one_content_hash():
    protocol = synthetic_protocol()
    rules = receptor(protocol)["component_rules"]
    rules["metal"] = {**rules["water"], "content_sha256": "f" * 64}
    message = rejected(protocol)
    assert "preparation.receptor.component_rules.metal" in message
    assert "conflicts with" in message
    assert "preparation.receptor.component_rules.water" in message


def test_reference_reuse_and_distinct_identity_combinations_are_allowed():
    protocol = synthetic_protocol()
    rules = receptor(protocol)["component_rules"]
    rules["metal"] = copy.deepcopy(rules["water"])
    assert validate_protocol(protocol)

    protocol = synthetic_protocol()
    rules = receptor(protocol)["component_rules"]
    rules["metal"] = {
        **rules["water"],
        "rule_version": "2000.2-synthetic",
        "content_sha256": "f" * 64,
    }
    assert validate_protocol(protocol)

    protocol = synthetic_protocol()
    rules = receptor(protocol)["component_rules"]
    rules["metal"] = {**rules["water"], "rule_id": "synthetic-shared-bytes"}
    assert validate_protocol(protocol)

    protocol = synthetic_protocol()
    rules = receptor(protocol)["component_rules"]
    rules["metal"] = {
        **rules["water"],
        "rule_id": "synthetic-shared-bytes",
        "rule_version": "2000.2-synthetic",
    }
    assert validate_protocol(protocol)


def test_rule_reference_conflicts_are_checked_across_receptor_and_ligand():
    protocol = synthetic_protocol()
    water = receptor(protocol)["component_rules"]["water"]
    protocol["preparation"]["ligand"]["protonation_rule"] = {
        **water,
        "content_sha256": "f" * 64,
    }
    message = rejected(protocol)
    assert "preparation.ligand.protonation_rule" in message
    assert "preparation.receptor.component_rules.water" in message
    assert "conflicts with" in message
