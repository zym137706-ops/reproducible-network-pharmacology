"""Synthetic semantic guards for schema-valid receptor preparation records."""

from __future__ import annotations

import copy
from collections.abc import Callable

import pytest
from test_dock_preparation_schemas import component, receptor_record

from rnp.config import validate_document
from rnp.docking._receptor_decisions import receptor_decision_problems

SCHEMA = "dock_receptor_preparation"


def valid_record() -> dict:
    record = receptor_record()
    validate_document(record, SCHEMA, "positive receptor record")
    assert receptor_decision_problems(record) == []
    return record


def changed_record(edit: Callable[[dict], None]) -> dict:
    record = valid_record()
    edit(record)
    validate_document(record, SCHEMA, "negative receptor record")
    return record


def test_prepared_positive_record_has_no_semantic_problems() -> None:
    assert receptor_decision_problems(valid_record()) == []


def test_blocked_by_preparation_failure_may_have_no_outputs() -> None:
    record = valid_record()
    record["status"] = "blocked"
    record["reason_codes"] = ["preparation_failed"]
    record["outputs"] = {
        "receptor_pdbqt": None,
        "receptor_pdb": None,
    }
    validate_document(record, SCHEMA, "blocked receptor record")
    assert receptor_decision_problems(record) == []


def test_duplicate_retained_chain_label_is_reported_with_links_keyword() -> None:
    def edit(record: dict) -> None:
        record["retained_protein_chains"].append(
            {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "AA"}
        )

    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any(
        "retained_protein_chains.label_asym_id: duplicate label_asym_id 'A'" in problem
        for problem in problems
    )


def test_component_on_retained_protein_chain_is_refused() -> None:
    def edit(record: dict) -> None:
        record["component_decisions"]["water"][0]["label_asym_id"] = "A"

    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any(
        "chain 'A' conflicts with a retained protein chain" in problem for problem in problems
    )


def test_component_occurrence_reuse_across_categories_is_refused() -> None:
    def edit(record: dict) -> None:
        water = copy.deepcopy(record["component_decisions"]["water"][0])
        water["decision"] = "kept"
        record["component_decisions"]["metal"].append(water)

    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any(
        "component occurrence ('W1', 'C', 501, '') is repeated in categories" in problem
        for problem in problems
    )
    assert any(
        "has conflicting decisions [('metal', 'kept'), ('water', 'removed')]" in problem
        for problem in problems
    )


def test_residue_on_unretained_chain_keeps_links_keyword() -> None:
    def edit(record: dict) -> None:
        record["missing_atom_residues"][0]["label_asym_id"] = "C"

    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any(
        "missing_atom_residues[0].label_asym_id: chain 'C' is not a retained "
        "protein chain" in problem
        for problem in problems
    )


def test_duplicate_locator_within_one_residue_table_is_reported() -> None:
    def edit(record: dict) -> None:
        row = copy.deepcopy(record["alternate_conformer_decisions"][0])
        row["altloc_ids"] = ["B", "A"]
        row["selected_altloc"] = "B"
        row["basis"] = "synthetic second observation"
        record["alternate_conformer_decisions"].append(row)

    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any(
        "duplicate residue locator (label_asym_id, entity_seq_id)" in problem
        for problem in problems
    )


def test_same_locator_rejects_differing_author_and_residue_fields() -> None:
    def edit(record: dict) -> None:
        record["missing_atom_residues"].append(
            {
                "label_asym_id": "A",
                "entity_seq_id": 5,
                "auth_seq_num": 27,
                "ins_code": "",
                "residue": "LYS",
                "missing_atoms": ["NZ"],
                "decision": "retained",
                "reason": "synthetic protocol permits the observed residue",
            }
        )

    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any(
        "conflicting residue auth_seq_num for label_asym_id='A', entity_seq_id=5" in problem
        for problem in problems
    )
    assert any(
        "conflicting residue residue for label_asym_id='A', entity_seq_id=5" in problem
        for problem in problems
    )


def test_same_author_residue_rejects_differing_entity_locator() -> None:
    def edit(record: dict) -> None:
        record["missing_atom_residues"].append(
            {
                "label_asym_id": "A",
                "entity_seq_id": 6,
                "auth_seq_num": 25,
                "ins_code": "",
                "residue": "SER",
                "missing_atoms": ["NZ"],
                "decision": "retained",
                "reason": "synthetic protocol permits the observed residue",
            }
        )

    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any(
        "conflicting residue entity_seq_id for label_asym_id='A', auth_seq_num=25,"
        " ins_code=''" in problem
        for problem in problems
    )


def test_selected_altloc_must_be_listed() -> None:
    def edit(record: dict) -> None:
        record["alternate_conformer_decisions"][0]["selected_altloc"] = "C"

    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any(
        "selected_altloc: 'C' is not in altloc_ids ['A', 'B']" in problem for problem in problems
    )


def test_dual_outputs_cannot_reference_the_same_path() -> None:
    def edit(record: dict) -> None:
        record["outputs"]["receptor_pdb"]["path"] = record["outputs"]["receptor_pdbqt"]["path"]

    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any(
        "receptor_pdbqt and receptor_pdb conflict on path" in problem for problem in problems
    )


def test_reason_codes_are_ordered_and_output_is_deterministic() -> None:
    record = valid_record()
    record["status"] = "blocked"
    record["reason_codes"] = ["preparation_failed", "component_decision_blocked"]
    record["component_decisions"]["water"][0]["decision"] = "blocked"
    validate_document(record, SCHEMA, "unsorted blocked record")

    problems = receptor_decision_problems(record)
    assert any("reason_codes: expected lexical schema order" in problem for problem in problems)
    assert problems == receptor_decision_problems(record)
    assert problems == sorted(problems)
    assert "set(" not in "".join(problems)


def test_component_occurrence_reuse_conflicts_are_exhaustive() -> None:
    """A shared occurrence with different identifiers has every conflict named."""

    def edit(record: dict) -> None:
        record["component_decisions"]["metal"].append(component("W1", "LIG", "kept"))

    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any("repeated in categories ['metal', 'water']" in problem for problem in problems)
    assert any("conflicts on comp_id ['HOH', 'LIG']" in problem for problem in problems)
    assert any("has conflicting decisions" in problem for problem in problems)


@pytest.mark.parametrize(
    ("edit", "expected"),
    [
        (
            lambda row: row["retained_protein_chains"].append(
                {"entity_id": "2", "label_asym_id": "A", "auth_asym_id": "A"}
            ),
            "maps to conflicting identities",
        ),
        (
            lambda row: row["component_decisions"]["water"].append(component("W1", "HOH", "kept")),
            "conflicting decisions",
        ),
    ],
)
def test_schema_valid_conflicts_have_actionable_locations(
    edit: Callable[[dict], None], expected: str
) -> None:
    record = changed_record(edit)
    problems = receptor_decision_problems(record)
    assert any(expected in problem for problem in problems)
    assert all(
        problem.startswith(("receptor[", "component_decisions:", "outputs:"))
        for problem in problems
    )
