"""Behavior, policy, fixture and adversarial tests for M3.4.4 residue decisions.

Every structure and rule bundle used here is synthetic. The tests exercise
missing-heavy-atom blocking, alternate locations, offline protonation and modified-residue
templates, kept-cofactor templates, upstream component blocking, snapshot guards and
malformed inputs. They make no binding, activity or preparation claim.
"""

from __future__ import annotations

import copy
import hashlib
import json
from collections.abc import Callable
from dataclasses import FrozenInstanceError

import dock_residue_support as fx
import pytest

from rnp.config import validate_document
from rnp.docking.components import decide_components
from rnp.docking.protocol import validate_protocol
from rnp.docking.residues import (
    RESIDUE_REASON_CODES,
    RESIDUE_WANTED,
    ResidueDecisions,
    decide_residues,
    residue_decision_problems,
)
from rnp.errors import InputError

SCHEMA = "dock_residue_decisions"

EXPECTED_REASON_CODES = (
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
)


def canonical(record: dict) -> bytes:
    return fx.canonical_json_bytes(record)


def call_decide(directory, **overrides) -> ResidueDecisions:
    kwargs = fx.default_inputs(directory)
    kwargs.update(overrides)
    sync_component_candidate(directory, kwargs)
    return decide_residues(directory, **kwargs)


def _expected_refs(protocol: dict) -> dict:
    receptor = protocol["preparation"]["receptor"]
    return {
        "alternate_location": copy.deepcopy(receptor["alternate_location_rule"]),
        "modified_residue": copy.deepcopy(receptor["modified_residue_rule"]),
        "protonation": copy.deepcopy(receptor["protonation_rule"]),
    }


def assert_valid_record(record: dict, protocol: dict) -> None:
    validate_document(record, SCHEMA, "test")
    assert residue_decision_problems(record) == []
    assert record["protocol_id"] == validate_protocol(protocol)
    assert record["rule_references"] == _expected_refs(protocol)


def assert_decided(result: ResidueDecisions, protocol: dict) -> None:
    assert isinstance(result, ResidueDecisions)
    assert result.status == result.record["status"] == "decided"
    assert result.problems == ()
    assert result.record["reason_codes"] == []
    assert_valid_record(result.record, protocol)


def assert_blocked(
    result: ResidueDecisions,
    protocol: dict,
    *,
    codes: list[str] | None = None,
    contains: set[str] | None = None,
) -> None:
    assert isinstance(result, ResidueDecisions)
    assert result.status == result.record["status"] == "blocked"
    assert result.problems
    assert result.problems == tuple(sorted(set(result.problems)))
    prefix = f"residues[{fx.RECEPTOR_ID}/{result.record['assembly_id']}]: "
    assert all(problem.startswith(prefix) for problem in result.problems)
    reason_codes = result.record["reason_codes"]
    assert reason_codes
    assert reason_codes == sorted(set(reason_codes))
    if codes is not None:
        assert reason_codes == codes
    if contains is not None:
        assert contains <= set(reason_codes)
    assert_valid_record(result.record, protocol)


def bind_document(
    protocol: dict,
    rules: dict,
    slot: str,
    document: dict,
) -> tuple[dict, dict]:
    raw = fx.canonical_json_bytes(document)
    return fx.with_bound_rule(protocol, rules, slot, raw)


def bind_raw_same_identity(
    protocol: dict,
    rules: dict,
    slot: str,
    raw: bytes,
) -> tuple[dict, dict]:
    out_protocol = copy.deepcopy(protocol)
    out_rules = dict(rules)
    receptor = out_protocol["preparation"]["receptor"]
    if slot == "cofactor":
        ref = receptor["component_rules"]["cofactor"]
    else:
        ref = receptor[f"{slot}_rule"]
    ref["content_sha256"] = hashlib.sha256(raw).hexdigest()
    out_rules[(ref["rule_id"], ref["rule_version"])] = raw
    return out_protocol, out_rules


def slot_ref(protocol: dict, slot: str) -> dict:
    receptor = protocol["preparation"]["receptor"]
    if slot == "cofactor":
        return receptor["component_rules"]["cofactor"]
    return receptor[f"{slot}_rule"]


def protocol_for_slot(slot: str) -> dict:
    if slot == "modified_residue":
        return fx.with_modified_policy(fx.residue_protocol(), "explicit_template_only")
    return fx.residue_protocol()


def sync_component_candidate(directory, inputs: dict) -> dict:
    component_keys = (
        "pdb_id",
        "accession",
        "assembly_id",
        "receptor_id",
        "protocol",
        "rule_bytes",
        "component_classes",
        "control_comp_id",
        "control_label_asym_id",
    )
    component_kwargs = {key: inputs[key] for key in component_keys}
    component = decide_components(directory, **component_kwargs)
    inputs["component_candidate"] = copy.deepcopy(component.record)
    return inputs


def rewrite_atom_site(directory, mutate: Callable[[list[dict[str, str]]], None]) -> None:
    """Rewrite only the atom_site loop while preserving genuine acquisition hashes."""
    path = fx.structure_path(directory)
    lines = path.read_text(encoding="utf-8").splitlines()
    for loop_index, line in enumerate(lines):
        if line.strip() != "loop_":
            continue
        cursor = loop_index + 1
        tags: list[str] = []
        while cursor < len(lines) and lines[cursor].strip().startswith("_"):
            tags.append(lines[cursor].strip())
            cursor += 1
        if not tags or tags[0].lower() != "_atom_site.group_pdb":
            continue
        keys = [tag.lower() for tag in tags]
        first_row = cursor
        rows: list[dict[str, str]] = []
        while cursor < len(lines) and lines[cursor].strip() not in ("#", "loop_"):
            text = lines[cursor].strip()
            if text:
                cells = text.split()
                if len(cells) != len(keys):
                    raise AssertionError("unexpected atom_site column count")
                rows.append(dict(zip(keys, cells, strict=True)))
            cursor += 1
        mutate(rows)
        rebuilt = [" ".join(row[key] for key in keys) for row in rows]
        updated = lines[:first_row] + rebuilt + lines[cursor:]
        raw = ("\n".join(updated) + "\n").encode("utf-8")
        fx.sync_structure_bytes(directory, raw)
        return
    raise AssertionError("atom_site loop is absent from the synthetic mmCIF")


def find_atom(
    rows: list[dict[str, str]],
    *,
    atom_name: str,
    label_asym_id: str = "A",
    comp_id: str = "TYR",
) -> dict[str, str]:
    matches = [
        row
        for row in rows
        if row.get("_atom_site.label_asym_id") == label_asym_id
        and row.get("_atom_site.label_comp_id") == comp_id
        and row.get("_atom_site.label_atom_id") == atom_name
    ]
    assert len(matches) == 1
    return matches[0]


def other_sha256(value: str) -> str:
    return "0" * 64 if value != "0" * 64 else "1" * 64


# --- public contract and happy path -------------------------------------------------------------
def test_public_constants_match_the_schema_contract():
    assert RESIDUE_REASON_CODES == EXPECTED_REASON_CODES
    assert RESIDUE_REASON_CODES == tuple(sorted(RESIDUE_REASON_CODES))
    assert len(RESIDUE_REASON_CODES) == 14
    atom_tags = set(RESIDUE_WANTED["atom_site"])
    assert {
        "label_atom_id",
        "type_symbol",
        "label_alt_id",
        "label_seq_id",
        "auth_seq_id",
        "pdbx_PDB_ins_code",
    } <= atom_tags


def test_happy_path_decides_with_the_complete_bound_record(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    result = decide_residues(directory, **inputs)
    protocol = inputs["protocol"]

    assert_decided(result, protocol)
    record = result.record
    assert record["schema_version"] == "1.0"
    assert record["receptor_id"] == fx.RECEPTOR_ID
    assert record["pdb_id"] == fx.PDB_ID
    assert record["assembly_id"] == fx.ASSEMBLY_ID
    assert record["protocol_id"] == validate_protocol(protocol)
    assert record["retained_protein_chains"] == [
        {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"},
        {"entity_id": "1", "label_asym_id": "B", "auth_asym_id": "B"},
    ]
    assert record["component_decisions"] == inputs["component_candidate"]["component_decisions"]
    assert record["source"] == inputs["component_candidate"]["source"]
    assert record["missing_atom_residues"] == []
    assert record["nonstandard_residue_decisions"] == []
    assert record["rule_references"] == _expected_refs(protocol)


def test_happy_path_altloc_selection_is_exact(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    result = call_decide(directory)
    assert_decided(result, fx.residue_protocol())
    rows = result.record["alternate_conformer_decisions"]
    assert rows == [
        {
            "label_asym_id": "A",
            "entity_seq_id": 5,
            "auth_seq_num": 5,
            "ins_code": "",
            "residue": "SER",
            "altloc_ids": ["A", "B"],
            "selection": "selected",
            "selected_altloc": "A",
            "basis": (
                "explicit_per_residue offline rule residue-altloc "
                "(2000.1-synthetic)"
            ),
        }
    ]


def test_happy_path_protonation_assignments_cover_all_required_targets(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    result = call_decide(directory)
    assert_decided(result, fx.residue_protocol())
    rows = result.record["protonation_assignments"]
    assert [
        (
            row["label_asym_id"],
            row["entity_seq_id"],
            row["auth_seq_num"],
            row["residue"],
            row["template"],
        )
        for row in rows
    ] == [
        ("A", 1, 1, "ALA", "ALA-T"),
        ("A", 3, 3, "HIS", "HIE-T"),
        ("A", 4, 4, "CYS", "CYS-T"),
        ("A", 6, 6, "GLY", "GLY-T"),
        ("B", 1, 11, "ALA", "ALA-T"),
        ("B", 3, 13, "MET", "MET-T"),
    ]
    for row in rows:
        assert row["basis"] == (
            f"explicit_per_residue offline template {row['template']}"
        )


def test_happy_path_cofactor_template_is_templated_with_bound_rule(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    result = decide_residues(directory, **inputs)
    assert_decided(result, inputs["protocol"])
    ref = inputs["protocol"]["preparation"]["receptor"]["component_rules"]["cofactor"]
    assert result.record["cofactor_templates"] == [
        {
            "comp_id": "COF",
            "label_asym_id": "K",
            "auth_asym_id": "K",
            "auth_seq_num": 301,
            "ins_code": "",
            "decision": "templated",
            "template": "COF-T",
            "rule": ref,
        }
    ]


def test_result_is_frozen_and_inputs_are_not_mutated(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    protocol_before = copy.deepcopy(inputs["protocol"])
    rules_before = dict(inputs["rule_bytes"])
    result = decide_residues(directory, **inputs)
    assert_decided(result, inputs["protocol"])
    with pytest.raises(FrozenInstanceError):
        result.record = {}
    with pytest.raises(FrozenInstanceError):
        result.problems = ()
    assert inputs["protocol"] == protocol_before
    assert inputs["rule_bytes"] == rules_before


# --- missing heavy atoms -----------------------------------------------------------------------
@pytest.mark.parametrize(
    ("comp_id", "entity_seq_id", "atom_name"),
    [
        ("TYR", 2, "OH"),
        ("HIS", 3, "NE2"),
        ("CYS", 4, "SG"),
        ("MET", 3, "CE"),
        ("VAL", 2, "CG2"),
    ],
    ids=["tyr-oh", "his-ne2", "cys-sg", "met-ce", "val-cg2"],
)
def test_missing_standard_side_chain_heavy_atom_blocks(
    tmp_path, comp_id, entity_seq_id, atom_name
):
    chain = "B" if comp_id in ("MET", "VAL") else "A"
    spec = fx.with_residue_changes(
        fx.BASE_SPEC,
        chain,
        entity_seq_id,
        omit_atoms=(atom_name,),
    )
    directory = fx.frozen_directory(tmp_path, spec)
    protocol = fx.residue_protocol()
    result = call_decide(directory, protocol=protocol)
    assert_blocked(result, protocol, contains={"missing_atom_residue_blocked"})
    rows = result.record["missing_atom_residues"]
    assert len(rows) == 1
    assert rows[0]["label_asym_id"] == chain
    assert rows[0]["entity_seq_id"] == entity_seq_id
    assert rows[0]["residue"] == comp_id
    assert rows[0]["missing_atoms"] == [atom_name]
    assert rows[0]["decision"] == "blocked"
    assert atom_name in rows[0]["reason"]


@pytest.mark.parametrize("atom_name", ["N", "CA", "C", "O"])
def test_missing_backbone_heavy_atom_blocks(tmp_path, atom_name):
    spec = fx.with_residue_changes(
        fx.BASE_SPEC, "A", 2, omit_atoms=(atom_name,)
    )
    directory = fx.frozen_directory(tmp_path, spec)
    result = call_decide(directory)
    assert_blocked(result, fx.residue_protocol(), contains={"missing_atom_residue_blocked"})
    rows = result.record["missing_atom_residues"]
    assert len(rows) == 1
    assert rows[0]["label_asym_id"] == "A"
    assert rows[0]["entity_seq_id"] == 2
    assert rows[0]["missing_atoms"] == [atom_name]
    assert rows[0]["decision"] == "blocked"


def test_multiple_missing_atoms_are_one_sorted_blocked_row(tmp_path):
    spec = fx.with_residue_changes(
        fx.BASE_SPEC, "A", 2, omit_atoms=("OH", "N", "CB")
    )
    directory = fx.frozen_directory(tmp_path, spec)
    result = call_decide(directory)
    assert_blocked(result, fx.residue_protocol(), contains={"missing_atom_residue_blocked"})
    rows = result.record["missing_atom_residues"]
    assert len(rows) == 1
    assert rows[0]["missing_atoms"] == ["CB", "N", "OH"]
    assert rows[0]["decision"] == "blocked"
    assert "CB, N, OH" in rows[0]["reason"]


def test_base_and_template_missing_atoms_merge_in_one_row(tmp_path):
    spec = fx.with_residue_changes(fx.BASE_SPEC, "A", 4, omit_atoms=("CB",))
    directory = fx.frozen_directory(tmp_path, spec)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    template = next(row for row in protonation["templates"] if row["template_id"] == "CYS-T")
    template["heavy_atoms"] = ["CB", "SG", "ZZ"]
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(
        result,
        protocol,
        contains={
            "missing_atom_residue_blocked",
            "protonation_template_unavailable",
        },
    )
    rows = result.record["missing_atom_residues"]
    assert len(rows) == 1
    assert rows[0]["label_asym_id"] == "A"
    assert rows[0]["entity_seq_id"] == 4
    assert rows[0]["missing_atoms"] == ["CB", "ZZ"]
    assert all(
        row["entity_seq_id"] != 4
        for row in result.record["protonation_assignments"]
        if row["label_asym_id"] == "A"
    )


def test_template_required_heavy_atom_missing_blocks_protonation(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    template = next(row for row in protonation["templates"] if row["template_id"] == "CYS-T")
    template["heavy_atoms"] = ["CB", "SG", "ZZ"]
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(
        result,
        protocol,
        contains={
            "missing_atom_residue_blocked",
            "protonation_template_unavailable",
        },
    )
    rows = result.record["missing_atom_residues"]
    assert [(r["label_asym_id"], r["entity_seq_id"], r["missing_atoms"]) for r in rows] == [
        ("A", 4, ["ZZ"])
    ]
    assert all(
        not (row["label_asym_id"] == "A" and row["entity_seq_id"] == 4)
        for row in result.record["protonation_assignments"]
    )


def test_oxt_is_not_a_base_missing_atom_but_is_blocked_when_template_requires_it(
    tmp_path,
):
    baseline_root = tmp_path / "baseline"
    baseline_root.mkdir()
    baseline = call_decide(fx.frozen_directory(baseline_root))
    assert_decided(baseline, fx.residue_protocol())
    assert baseline.record["missing_atom_residues"] == []

    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    template = next(row for row in protonation["templates"] if row["template_id"] == "GLY-T")
    template["heavy_atoms"] = ["N", "CA", "C", "O", "OXT"]
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    template_root = tmp_path / "oxt-template"
    template_root.mkdir()
    directory = fx.frozen_directory(template_root)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(
        result,
        protocol,
        contains={
            "missing_atom_residue_blocked",
            "protonation_template_unavailable",
        },
    )
    rows = result.record["missing_atom_residues"]
    assert [(r["label_asym_id"], r["entity_seq_id"], r["missing_atoms"]) for r in rows] == [
        ("A", 6, ["OXT"])
    ]


def test_cys_hydrogen_hg_is_not_treated_as_a_missing_heavy_atom(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    raw = fx.structure_path(directory).read_text(encoding="utf-8")
    assert " HG " in raw
    baseline = call_decide(directory)
    assert_decided(baseline, fx.residue_protocol())

    spec = fx.with_residue_changes(fx.BASE_SPEC, "A", 4, omit_atoms=("SG",))
    missing_root = tmp_path / "missing-sg"
    missing_root.mkdir()
    missing_dir = fx.frozen_directory(missing_root, spec)
    result = call_decide(missing_dir)
    assert_blocked(result, fx.residue_protocol(), contains={"missing_atom_residue_blocked"})
    rows = result.record["missing_atom_residues"]
    assert len(rows) == 1
    assert rows[0]["missing_atoms"] == ["SG"]
    assert "HG" not in rows[0]["missing_atoms"]


# --- alternate locations -----------------------------------------------------------------------
def test_altloc_rule_can_select_the_b_variant(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    altloc = fx.residue_rule_documents()["alternate_location"]
    altloc["instance_rules"][0]["selected_altloc"] = "B"
    protocol, rules = bind_document(protocol, rules, "alternate_location", altloc)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_decided(result, protocol)
    row = result.record["alternate_conformer_decisions"][0]
    assert row["altloc_ids"] == ["A", "B"]
    assert row["selection"] == "selected"
    assert row["selected_altloc"] == "B"


def test_altloc_without_instance_rule_is_unresolved(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    altloc = fx.residue_rule_documents()["alternate_location"]
    altloc["instance_rules"] = []
    protocol, rules = bind_document(protocol, rules, "alternate_location", altloc)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["unresolved_alternate_conformer"])
    rows = result.record["alternate_conformer_decisions"]
    assert len(rows) == 1
    assert rows[0]["selection"] == "unresolved"
    assert rows[0]["selected_altloc"] is None
    assert rows[0]["basis"] == "no explicit_per_residue altloc rule covers this residue"
    assert result.record["missing_atom_residues"] == []


def test_altloc_selected_value_outside_observed_ids_is_unresolved(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    altloc = fx.residue_rule_documents()["alternate_location"]
    altloc["instance_rules"][0]["selected_altloc"] = "C"
    protocol, rules = bind_document(protocol, rules, "alternate_location", altloc)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["unresolved_alternate_conformer"])
    row = result.record["alternate_conformer_decisions"][0]
    assert row["selection"] == "unresolved"
    assert row["selected_altloc"] is None
    assert row["basis"] == "selected_altloc is not in observed altloc_ids"


def test_altloc_instance_rule_with_other_comp_id_does_not_apply(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    altloc = fx.residue_rule_documents()["alternate_location"]
    altloc["instance_rules"][0]["comp_id"] = "ALA"
    protocol, rules = bind_document(protocol, rules, "alternate_location", altloc)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["unresolved_alternate_conformer"])
    row = result.record["alternate_conformer_decisions"][0]
    assert row["basis"] == "no explicit_per_residue altloc rule covers this residue"


def test_altloc_rule_load_failure_yields_unavailable_unresolved_row(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    ref = slot_ref(protocol, "alternate_location")
    del rules[(ref["rule_id"], ref["rule_version"])]
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(
        result,
        protocol,
        codes=["residue_rule_missing", "unresolved_alternate_conformer"],
    )
    row = result.record["alternate_conformer_decisions"][0]
    assert row["selection"] == "unresolved"
    assert row["basis"] == (
        "alternate_location offline rule unavailable (residue_rule_missing)"
    )


def test_degenerate_single_nonblank_altloc_blocks_without_an_invalid_row(tmp_path):
    atoms = (
        ("N", "", "N"),
        ("CA", "", "C"),
        ("C", "", "C"),
        ("O", "", "O"),
        ("CB", "", "C"),
        ("OG", "A", "O"),
    )
    spec = fx.with_residue_changes(
        fx.BASE_SPEC, "A", 5, altloc_atoms=atoms
    )
    directory = fx.frozen_directory(tmp_path, spec)
    result = call_decide(directory)
    assert_blocked(result, fx.residue_protocol(), codes=["unresolved_alternate_conformer"])
    assert result.record["alternate_conformer_decisions"] == []
    assert result.record["missing_atom_residues"] == []


# --- protonation policies and templates --------------------------------------------------------
@pytest.mark.parametrize(
    ("label_asym_id", "entity_seq_id"),
    [
        ("A", 1),
        ("A", 3),
        ("A", 4),
        ("A", 6),
        ("B", 1),
        ("B", 3),
    ],
    ids=["A1-N", "A3-HIS", "A4-CYS", "A6-C", "B1-N", "B3-C"],
)
def test_explicit_per_residue_requires_each_required_instance_rule(
    tmp_path, label_asym_id, entity_seq_id
):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    protonation["instance_rules"] = [
        row
        for row in protonation["instance_rules"]
        if not (
            row["label_asym_id"] == label_asym_id
            and row["entity_seq_id"] == entity_seq_id
        )
    ]
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["protonation_template_unavailable"])
    assert result.record["missing_atom_residues"] == []
    assert all(
        not (
            row["label_asym_id"] == label_asym_id
            and row["entity_seq_id"] == entity_seq_id
        )
        for row in result.record["protonation_assignments"]
    )


def test_explicit_per_residue_ignores_comp_id_rules_for_his(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    assert {"comp_id": "HIS", "template": "HIE-T"} in protonation["comp_id_rules"]
    protonation["instance_rules"] = [
        row
        for row in protonation["instance_rules"]
        if not (row["label_asym_id"] == "A" and row["entity_seq_id"] == 3)
    ]
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["protonation_template_unavailable"])


def test_locked_template_map_falls_back_to_comp_id_rule_for_his(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol(protonation_policy="locked_template_map")
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    protonation["instance_rules"] = [
        row
        for row in protonation["instance_rules"]
        if not (row["label_asym_id"] == "A" and row["entity_seq_id"] == 3)
    ]
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_decided(result, protocol)
    assignment = next(
        row
        for row in result.record["protonation_assignments"]
        if row["label_asym_id"] == "A" and row["entity_seq_id"] == 3
    )
    assert assignment["template"] == "HIE-T"
    assert assignment["basis"] == "locked_template_map offline template HIE-T"


def test_protonation_template_absent_from_catalog_blocks_required_target(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    protonation["templates"] = [
        row for row in protonation["templates"] if row["template_id"] != "HIE-T"
    ]
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["protonation_template_unavailable"])
    assert all(
        not (row["label_asym_id"] == "A" and row["entity_seq_id"] == 3)
        for row in result.record["protonation_assignments"]
    )


def test_protonation_template_comp_id_mismatch_blocks_that_target(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    template = next(row for row in protonation["templates"] if row["template_id"] == "HIE-T")
    template["comp_id"] = "ALA"
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["protonation_template_unavailable"])


def test_nonrequired_standard_residues_need_no_protonation_rule(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    result = call_decide(directory)
    assert_decided(result, fx.residue_protocol())
    assigned = {
        (row["label_asym_id"], row["entity_seq_id"])
        for row in result.record["protonation_assignments"]
    }
    assert ("A", 2) not in assigned
    assert ("A", 5) not in assigned
    assert ("B", 2) not in assigned
    assert "protonation_template_unavailable" not in result.record["reason_codes"]


def test_same_comp_id_different_instances_can_have_independent_templates(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    protonation["templates"].append(
        {
            "template_id": "ALA-B-T",
            "comp_id": "ALA",
            "heavy_atoms": ["N", "CA", "C", "O", "CB"],
        }
    )
    for row in protonation["instance_rules"]:
        if row["label_asym_id"] == "B" and row["entity_seq_id"] == 1:
            row["template"] = "ALA-B-T"
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_decided(result, protocol)
    by_locator = {
        (row["label_asym_id"], row["entity_seq_id"]): row["template"]
        for row in result.record["protonation_assignments"]
    }
    assert by_locator[("A", 1)] == "ALA-T"
    assert by_locator[("B", 1)] == "ALA-B-T"


# --- nonstandard / modified residues -----------------------------------------------------------
def mse_spec(*, extra_atoms: tuple) -> fx.ResidueSpec:
    return fx.with_residue_changes(
        fx.BASE_SPEC,
        "A",
        2,
        comp_id="MSE",
        extra_atoms=extra_atoms,
    )


def test_modified_residue_block_policy_blocks_mse(tmp_path):
    directory = fx.frozen_directory(
        tmp_path,
        mse_spec(extra_atoms=(("CB", "C"), ("SE", "SE"))),
    )
    result = call_decide(directory)
    assert_blocked(result, fx.residue_protocol(), codes=["nonstandard_residue_blocked"])
    assert result.record["nonstandard_residue_decisions"] == [
        {
            "label_asym_id": "A",
            "entity_seq_id": 2,
            "auth_seq_num": 2,
            "ins_code": "",
            "residue": "MSE",
            "decision": "blocked",
            "template": None,
            "basis": "modified_residue_policy=block",
        }
    ]
    assert result.record["missing_atom_residues"] == []


def test_modified_residue_explicit_template_only_templates_mse(tmp_path):
    directory = fx.frozen_directory(
        tmp_path,
        mse_spec(extra_atoms=(("CB", "C"), ("SE", "SE"))),
    )
    protocol = fx.with_modified_policy(fx.residue_protocol(), "explicit_template_only")
    rules = fx.rule_bytes()
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_decided(result, protocol)
    row = result.record["nonstandard_residue_decisions"][0]
    assert row["residue"] == "MSE"
    assert row["decision"] == "templated"
    assert row["template"] == "MSE-T"
    assert row["basis"] == "explicit_template_only offline template MSE-T"
    assert result.record["rule_references"]["modified_residue"] == slot_ref(
        protocol, "modified_residue"
    )


def test_modified_residue_missing_template_heavy_atom_blocks(tmp_path):
    directory = fx.frozen_directory(tmp_path, mse_spec(extra_atoms=(("CB", "C"),)))
    protocol = fx.with_modified_policy(fx.residue_protocol(), "explicit_template_only")
    rules = fx.rule_bytes()
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(
        result,
        protocol,
        contains={"missing_atom_residue_blocked", "nonstandard_residue_blocked"},
    )
    assert result.record["nonstandard_residue_decisions"][0]["decision"] == "blocked"
    assert result.record["nonstandard_residue_decisions"][0]["template"] is None
    assert [
        row["missing_atoms"] for row in result.record["missing_atom_residues"]
    ] == [["SE"]]


def test_modified_template_comp_id_mismatch_blocks(tmp_path):
    directory = fx.frozen_directory(
        tmp_path,
        mse_spec(extra_atoms=(("CB", "C"), ("SE", "SE"))),
    )
    protocol = fx.with_modified_policy(fx.residue_protocol(), "explicit_template_only")
    rules = fx.rule_bytes()
    modified = fx.residue_rule_documents()["modified_residue"]
    modified["templates"][0]["comp_id"] = "ALA"
    protocol, rules = bind_document(protocol, rules, "modified_residue", modified)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["nonstandard_residue_blocked"])
    assert result.record["missing_atom_residues"] == []
    row = result.record["nonstandard_residue_decisions"][0]
    assert row["decision"] == "blocked"
    assert row["template"] is None


def test_modified_instance_rule_overrides_comp_id_rule(tmp_path):
    directory = fx.frozen_directory(
        tmp_path,
        mse_spec(extra_atoms=(("CB", "C"), ("SE", "SE"))),
    )
    protocol = fx.with_modified_policy(fx.residue_protocol(), "explicit_template_only")
    rules = fx.rule_bytes()
    modified = fx.residue_rule_documents()["modified_residue"]
    modified["templates"].append(
        {
            "template_id": "MSE-OVR",
            "comp_id": "MSE",
            "heavy_atoms": ["CB", "SE"],
        }
    )
    modified["instance_rules"] = [
        {
            "label_asym_id": "A",
            "entity_seq_id": 2,
            "comp_id": "MSE",
            "template": "MSE-OVR",
        }
    ]
    protocol, rules = bind_document(protocol, rules, "modified_residue", modified)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_decided(result, protocol)
    row = result.record["nonstandard_residue_decisions"][0]
    assert row["template"] == "MSE-OVR"
    assert row["basis"] == "explicit_template_only offline template MSE-OVR"


def test_modified_instance_rule_with_wrong_comp_id_falls_back_to_comp_rule(tmp_path):
    directory = fx.frozen_directory(
        tmp_path,
        mse_spec(extra_atoms=(("CB", "C"), ("SE", "SE"))),
    )
    protocol = fx.with_modified_policy(fx.residue_protocol(), "explicit_template_only")
    rules = fx.rule_bytes()
    modified = fx.residue_rule_documents()["modified_residue"]
    modified["templates"].append(
        {
            "template_id": "MSE-BAD",
            "comp_id": "MSE",
            "heavy_atoms": ["CB", "SE"],
        }
    )
    modified["instance_rules"] = [
        {
            "label_asym_id": "A",
            "entity_seq_id": 2,
            "comp_id": "ALA",
            "template": "MSE-BAD",
        }
    ]
    protocol, rules = bind_document(protocol, rules, "modified_residue", modified)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_decided(result, protocol)
    assert result.record["nonstandard_residue_decisions"][0]["template"] == "MSE-T"


# --- kept cofactor templates -------------------------------------------------------------------
def keep_cofactor_with(protocol: dict, rules: dict, **updates) -> tuple[dict, dict]:
    component = fx.component_rule_documents()["cofactor"]
    entry = next(row for row in component["comp_id_rules"] if row["comp_id"] == "COF")
    entry.update(updates)
    return bind_document(protocol, rules, "cofactor", component)


def test_kept_cofactor_with_null_template_blocks_at_residue_stage(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol, rules = keep_cofactor_with(
        fx.residue_protocol(), fx.rule_bytes(), critical=False, template=None
    )
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["cofactor_template_unavailable"])
    row = result.record["cofactor_templates"][0]
    assert row["decision"] == "blocked"
    assert row["template"] is None
    assert row["rule"] == slot_ref(protocol, "cofactor")


def test_kept_cofactor_template_absent_from_protonation_catalog_blocks(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol, rules = keep_cofactor_with(
        fx.residue_protocol(), fx.rule_bytes(), template="MISSING-T"
    )
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["cofactor_template_unavailable"])
    row = result.record["cofactor_templates"][0]
    assert row["decision"] == "blocked"
    assert row["template"] is None
    assert row["rule"] == slot_ref(protocol, "cofactor")


def test_kept_cofactor_catalog_comp_id_mismatch_blocks(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    template = next(row for row in protonation["templates"] if row["template_id"] == "COF-T")
    template["comp_id"] = "ALA"
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["cofactor_template_unavailable"])
    assert result.record["cofactor_templates"][0]["decision"] == "blocked"


def test_kept_cofactor_template_required_heavy_atom_absent_blocks(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    template = next(row for row in protonation["templates"] if row["template_id"] == "COF-T")
    template["heavy_atoms"] = ["C1", "O1", "C2"]
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, codes=["cofactor_template_unavailable"])
    row = result.record["cofactor_templates"][0]
    assert row["decision"] == "blocked"
    assert row["template"] is None


def test_retain_all_cofactor_policy_blocks_kept_cofactor_as_unavailable(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol(cofactor_policy="retain_all")
    assert slot_ref(protocol, "cofactor") is None
    result = call_decide(directory, protocol=protocol)
    assert_blocked(result, protocol, codes=["cofactor_template_unavailable"])
    row = result.record["cofactor_templates"][0]
    assert row["decision"] == "blocked"
    assert row["template"] is None
    assert row["rule"] is None


# --- upstream M3.4.3 propagation and component candidate integrity -----------------------------
def upstream_blocked_inputs(directory, case: str) -> dict:
    inputs = fx.default_inputs(directory)
    if case == "missing-native-control":
        inputs["control_label_asym_id"] = "NOPE"
    elif case == "missing-cofactor-rule-bytes":
        ref = slot_ref(inputs["protocol"], "cofactor")
        del inputs["rule_bytes"][(ref["rule_id"], ref["rule_version"])]
    else:
        raise AssertionError(case)
    return sync_component_candidate(directory, inputs)


@pytest.mark.parametrize(
    "case",
    ["missing-native-control", "missing-cofactor-rule-bytes"],
)
def test_upstream_component_block_propagates_schema_valid_blocked_record(tmp_path, case):
    directory = fx.frozen_directory(tmp_path)
    inputs = upstream_blocked_inputs(directory, case)
    result = decide_residues(directory, **inputs)
    protocol = inputs["protocol"]
    assert_blocked(result, protocol, codes=["component_decision_blocked"])
    record = result.record
    assert record["source"] == inputs["component_candidate"]["source"]
    assert record["retained_protein_chains"] == inputs["component_candidate"][
        "retained_protein_chains"
    ]
    assert record["component_decisions"] == inputs["component_candidate"][
        "component_decisions"
    ]
    for field in (
        "alternate_conformer_decisions",
        "missing_atom_residues",
        "nonstandard_residue_decisions",
        "protonation_assignments",
        "cofactor_templates",
    ):
        assert record[field] == []
    assert record["rule_references"] == _expected_refs(protocol)


@pytest.mark.parametrize("tamper", ["inner-row", "status"])
def test_tampered_upstream_component_candidate_is_rejected_by_replay(tmp_path, tamper):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    candidate = inputs["component_candidate"]
    if tamper == "inner-row":
        candidate["component_decisions"]["water"][0]["reason"] = "forged water reason"
    else:
        candidate["status"] = "blocked"
    with pytest.raises(InputError) as caught:
        decide_residues(directory, **inputs)
    caught.value.render().encode("utf-8")


# --- unsupported protocol policies --------------------------------------------------------------
def test_explicit_deletion_only_missing_atom_policy_is_rejected_before_io(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    protocol = fx.residue_protocol()
    receptor = protocol["preparation"]["receptor"]
    receptor["missing_atom_policy"] = "explicit_deletion_only"
    receptor["missing_atom_rule"] = copy.deepcopy(
        receptor["alternate_location_rule"]
    )
    assert validate_protocol(protocol)
    inputs["protocol"] = protocol
    with pytest.raises(InputError, match="is not implemented in this version"):
        decide_residues(directory, **inputs)


@pytest.mark.parametrize("policy", ["highest_occupancy", "first_altloc"])
def test_self_describing_alternate_location_policy_is_rejected(tmp_path, policy):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    protocol = fx.residue_protocol()
    receptor = protocol["preparation"]["receptor"]
    receptor["alternate_location_policy"] = policy
    receptor["alternate_location_rule"] = None
    assert validate_protocol(protocol)
    inputs["protocol"] = protocol
    with pytest.raises(InputError, match="is not implemented in this version"):
        decide_residues(directory, **inputs)


# --- malformed atom_site rows ------------------------------------------------------------------
@pytest.mark.parametrize("bad", ["AB", "*"])
def test_bad_label_alt_id_raises_input_error_with_source_location(tmp_path, bad):
    directory = fx.frozen_directory(tmp_path)

    def mutate(rows):
        find_atom(rows, atom_name="N")["_atom_site.label_alt_id"] = bad

    rewrite_atom_site(directory, mutate)
    with pytest.raises(InputError) as caught:
        call_decide(directory)
    rendered = caught.value.render()
    assert "label_alt_id" in rendered
    assert "atom_site[" in rendered
    assert "9ZZZ.cif" in rendered


@pytest.mark.parametrize("bad", ["abc", "0", "1234567890", "."])
def test_bad_label_seq_id_on_retained_chain_raises_input_error(tmp_path, bad):
    directory = fx.frozen_directory(tmp_path)

    def mutate(rows):
        find_atom(rows, atom_name="N")["_atom_site.label_seq_id"] = bad

    rewrite_atom_site(directory, mutate)
    with pytest.raises(InputError) as caught:
        call_decide(directory)
    rendered = caught.value.render()
    assert "label_seq_id" in rendered
    assert "atom_site[" in rendered
    assert "9ZZZ.cif" in rendered


@pytest.mark.parametrize("bad", ["N!", "TOOLONG", "-CA"])
def test_bad_label_atom_id_raises_input_error_with_source_location(tmp_path, bad):
    directory = fx.frozen_directory(tmp_path)

    def mutate(rows):
        find_atom(rows, atom_name="N")["_atom_site.label_atom_id"] = bad

    rewrite_atom_site(directory, mutate)
    with pytest.raises(InputError) as caught:
        call_decide(directory)
    rendered = caught.value.render()
    assert "label_atom_id" in rendered
    assert "atom_site[" in rendered
    assert "9ZZZ.cif" in rendered


def test_duplicate_atom_name_alt_id_row_raises_input_error(tmp_path):
    directory = fx.frozen_directory(tmp_path)

    def mutate(rows):
        index = next(
            i
            for i, row in enumerate(rows)
            if row["_atom_site.label_asym_id"] == "A"
            and row["_atom_site.label_comp_id"] == "TYR"
            and row["_atom_site.label_atom_id"] == "N"
        )
        rows.insert(index + 1, dict(rows[index]))

    rewrite_atom_site(directory, mutate)
    with pytest.raises(InputError) as caught:
        call_decide(directory)
    rendered = caught.value.render()
    assert "atom_site[" in rendered
    assert "9ZZZ.cif" in rendered
    assert "N" in rendered


def test_conflicting_comp_id_within_one_residue_raises_input_error(tmp_path):
    directory = fx.frozen_directory(tmp_path)

    def mutate(rows):
        find_atom(rows, atom_name="N")["_atom_site.label_comp_id"] = "ALA"

    rewrite_atom_site(directory, mutate)
    with pytest.raises(InputError) as caught:
        call_decide(directory)
    rendered = caught.value.render()
    assert "atom_site[" in rendered
    assert "9ZZZ.cif" in rendered
    assert "ALA" in rendered
    assert "TYR" in rendered


# --- structure snapshot guards -----------------------------------------------------------------
def test_snapshot_drift_between_upstream_replay_and_residue_read_is_rejected(
    tmp_path, monkeypatch
):
    from rnp.docking import residues

    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    original_replay = residues.replay_component_decisions
    calls = 0

    def replay_then_drift(*args, **kwargs):
        nonlocal calls
        calls += 1
        result = original_replay(*args, **kwargs)
        manifest = directory / "acquisition_record.json"
        manifest.write_bytes(manifest.read_bytes() + b"\n")
        return result

    with monkeypatch.context() as patch:
        patch.setattr(residues, "replay_component_decisions", replay_then_drift)
        with pytest.raises(InputError, match="changed since"):
            decide_residues(directory, **inputs)
    assert calls == 1


def test_structure_bytes_changed_after_residue_snapshot_open_are_rejected(
    tmp_path, monkeypatch
):
    from rnp.docking import residues

    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    original_open = residues.open_acquisition
    calls = 0

    def open_then_change(directory_arg):
        nonlocal calls
        calls += 1
        acquisition = original_open(directory_arg)
        path = fx.structure_path(directory)
        path.write_bytes(path.read_bytes() + b"\n")
        return acquisition

    with monkeypatch.context() as patch:
        patch.setattr(residues, "open_acquisition", open_then_change)
        with pytest.raises(InputError):
            decide_residues(directory, **inputs)
    assert calls == 1


# --- offline rule bundle failures --------------------------------------------------------------
@pytest.mark.parametrize(
    "slot",
    ["alternate_location", "protonation", "modified_residue"],
)
def test_missing_rule_bytes_blocks_and_echoes_protocol_reference(tmp_path, slot):
    directory = fx.frozen_directory(tmp_path)
    protocol = protocol_for_slot(slot)
    rules = fx.rule_bytes()
    ref = slot_ref(protocol, slot)
    del rules[(ref["rule_id"], ref["rule_version"])]
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    expected_codes = {
        "alternate_location": {
            "residue_rule_missing",
            "unresolved_alternate_conformer",
        },
        "protonation": {
            "residue_rule_missing",
            "protonation_template_unavailable",
            "cofactor_template_unavailable",
        },
        "modified_residue": {"residue_rule_missing"},
    }[slot]
    assert_blocked(
        result,
        protocol,
        codes=sorted(expected_codes),
    )
    assert result.record["rule_references"][slot] == ref


@pytest.mark.parametrize(
    "slot",
    ["alternate_location", "protonation", "modified_residue"],
)
def test_rule_hash_mismatch_blocks_and_echoes_protocol_bound_hash(tmp_path, slot):
    directory = fx.frozen_directory(tmp_path)
    protocol = protocol_for_slot(slot)
    rules = fx.rule_bytes()
    ref = slot_ref(protocol, slot)
    key = (ref["rule_id"], ref["rule_version"])
    rules[key] = rules[key] + b"\n"
    assert hashlib.sha256(rules[key]).hexdigest() != ref["content_sha256"]
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    expected_codes = {
        "alternate_location": {
            "residue_rule_hash_mismatch",
            "unresolved_alternate_conformer",
        },
        "protonation": {
            "residue_rule_hash_mismatch",
            "protonation_template_unavailable",
            "cofactor_template_unavailable",
        },
        "modified_residue": {"residue_rule_hash_mismatch"},
    }[slot]
    assert_blocked(result, protocol, codes=sorted(expected_codes))
    assert result.record["rule_references"][slot] == ref
    assert result.record["rule_references"][slot]["content_sha256"] == ref[
        "content_sha256"
    ]


@pytest.mark.parametrize(
    "payload",
    ["not-bytes", bytearray(b"{}"), 7],
    ids=["str", "bytearray", "int"],
)
def test_non_bytes_rule_payload_blocks_as_invalid(tmp_path, payload):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    ref = slot_ref(protocol, "alternate_location")
    rules[(ref["rule_id"], ref["rule_version"])] = payload
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(
        result,
        protocol,
        contains={"residue_rule_invalid", "unresolved_alternate_conformer"},
    )
    assert result.record["rule_references"]["alternate_location"] == ref


def _invalid_rule_case(case: str) -> tuple[str, bytes]:
    if case == "nan":
        altloc = fx.residue_rule_documents()["alternate_location"]
        raw = fx.canonical_json_bytes(altloc).replace(
            b'"selected_altloc":"A"', b'"selected_altloc":NaN'
        )
        assert b"NaN" in raw
        return "alternate_location", raw
    if case == "lone-surrogate-template":
        protonation = fx.residue_rule_documents()["protonation"]
        protonation["instance_rules"][1]["template"] = "\ud800"
        raw = json.dumps(protonation, ensure_ascii=True).encode("utf-8")
        return "protonation", raw
    if case == "deep-nesting":
        return "alternate_location", b"[" * 1100
    if case == "wrong-domain":
        altloc_ref = fx.residue_protocol()["preparation"]["receptor"][
            "alternate_location_rule"
        ]
        doc = fx.residue_rule_documents()["protonation"]
        doc["rule_id"] = altloc_ref["rule_id"]
        doc["rule_version"] = altloc_ref["rule_version"]
        return "alternate_location", fx.canonical_json_bytes(doc)
    if case == "schema-invalid":
        altloc = fx.residue_rule_documents()["alternate_location"]
        altloc["templates"] = [
            {
                "template_id": "ILLEGAL-T",
                "comp_id": "ALA",
                "heavy_atoms": ["CB"],
            }
        ]
        return "alternate_location", fx.canonical_json_bytes(altloc)
    if case == "root-array":
        return "alternate_location", b"[]"
    raise AssertionError(case)


@pytest.mark.parametrize(
    "case",
    [
        "nan",
        "lone-surrogate-template",
        "deep-nesting",
        "wrong-domain",
        "schema-invalid",
        "root-array",
    ],
)
def test_invalid_rule_bundle_blocks_without_echoing_actual_bytes_hash(tmp_path, case):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    slot, raw = _invalid_rule_case(case)
    protocol, rules = bind_raw_same_identity(protocol, rules, slot, raw)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(result, protocol, contains={"residue_rule_invalid"})
    assert result.record["rule_references"][slot] == slot_ref(protocol, slot)


@pytest.mark.parametrize(
    "duplicate_kind",
    ["comp_id_rules", "templates", "instance_rules"],
)
def test_duplicate_rule_entries_block_as_duplicate(tmp_path, duplicate_kind):
    directory = fx.frozen_directory(tmp_path)
    protocol = fx.residue_protocol()
    rules = fx.rule_bytes()
    protonation = fx.residue_rule_documents()["protonation"]
    if duplicate_kind == "comp_id_rules":
        protonation["comp_id_rules"].append(
            copy.deepcopy(protonation["comp_id_rules"][0])
        )
    elif duplicate_kind == "templates":
        protonation["templates"].append(copy.deepcopy(protonation["templates"][0]))
    else:
        protonation["instance_rules"].append(
            copy.deepcopy(protonation["instance_rules"][0])
        )
    protocol, rules = bind_document(protocol, rules, "protonation", protonation)
    result = call_decide(directory, protocol=protocol, rule_bytes=rules)
    assert_blocked(
        result,
        protocol,
        contains={
            "residue_rule_duplicate",
            "protonation_template_unavailable",
        },
    )
    assert result.record["rule_references"]["protonation"] == slot_ref(
        protocol, "protonation"
    )


# --- entry input validation --------------------------------------------------------------------
@pytest.mark.parametrize(
    "field",
    [
        "receptor_id",
        "control_comp_id",
        "pdb_id",
        "accession",
        "assembly_id",
    ],
)
def test_oversized_entry_arguments_raise_utf8_renderable_input_error(tmp_path, field):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    inputs[field] = 10**5000
    with pytest.raises(InputError) as caught:
        decide_residues(directory, **inputs)
    caught.value.render().encode("utf-8")
    assert field in caught.value.render() or "outside printable range" in (
        caught.value.render()
    )


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("receptor_id", "BAD"),
        ("receptor_id", "REC-0123456789AB"),
        ("control_comp_id", "LI-G"),
        ("control_label_asym_id", ""),
        ("rule_bytes", []),
        ("component_classes", []),
    ],
    ids=[
        "short-receptor",
        "upper-receptor",
        "hyphen-control",
        "empty-control-label",
        "rules-list",
        "classes-list",
    ],
)
def test_invalid_scalar_or_mapping_inputs_raise_input_error(tmp_path, field, value):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    inputs[field] = value
    with pytest.raises(InputError) as caught:
        decide_residues(directory, **inputs)
    rendered = caught.value.render()
    assert field in rendered or "expected" in rendered
    rendered.encode("utf-8")


@pytest.mark.parametrize(
    "mapping",
    [
        {"HOH": "water", "ZN": "native_control"},
        {"HOH": "water", "ZN": "unknown"},
        {"HO-H": "water"},
        {"": "water"},
    ],
    ids=["native-category", "unknown-category", "bad-key", "empty-key"],
)
def test_invalid_component_class_mapping_raises_input_error(tmp_path, mapping):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    inputs["component_classes"] = mapping
    with pytest.raises(InputError) as caught:
        decide_residues(directory, **inputs)
    rendered = caught.value.render()
    assert "component_classes" in rendered
    rendered.encode("utf-8")
