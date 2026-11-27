"""Unit tests for the metabolite-to-compound bridge table."""

from __future__ import annotations

import pytest

from rnp.errors import InputError
from rnp.metabolites.bridge import MAP_COLUMNS, build_compound_map

GALLIC_SMILES = "C1=C(C=C(C(=C1O)O)O)C(=O)O"


def draft(**overrides):
    row = {
        "name": "gallic acid",
        "pubchem_cid": "370",
        "smiles": GALLIC_SMILES,
        "stp_file": "gallic_stp.xlsx",
        "submission_id": "SUB-1",
        "source": "PubChem",
    }
    row.update(overrides)
    return row


def proposal(**overrides):
    row = {"metabolite_id": "MET0001", "name": "gallic acid", "smiles": GALLIC_SMILES}
    row.update(overrides)
    return row


def compound(**overrides):
    row = {"compound_id": "CMP0001", "name": "gallic acid", "stp_file": "gallic_stp.xlsx"}
    row.update(overrides)
    return row


def test_maps_one_proposal_to_one_compound():
    rows = build_compound_map([draft()], [proposal()], [compound()])
    assert rows == [
        {
            "metabolite_id": "MET0001",
            "compound_id": "CMP0001",
            "name": "gallic acid",
            "stp_file": "gallic_stp.xlsx",
        }
    ]
    assert list(rows[0]) == list(MAP_COLUMNS)


def test_rows_are_sorted_by_metabolite_number():
    proposals = [
        proposal(metabolite_id="MET0002", name="caffeic acid", smiles="C1=CC(=C(C=C1)O)O"),
        proposal(metabolite_id="MET0001"),
    ]
    drafts = [
        draft(name="caffeic acid", smiles="C1=CC(=C(C=C1)O)O", pubchem_cid="1", stp_file="b.xlsx"),
        draft(pubchem_cid="370", stp_file="a.xlsx"),
    ]
    compounds = [
        compound(stp_file="a.xlsx"),
        compound(compound_id="CMP0002", name="caffeic acid", stp_file="b.xlsx"),
    ]
    rows = build_compound_map(drafts, proposals, compounds)
    assert [row["metabolite_id"] for row in rows] == ["MET0001", "MET0002"]
    assert [row["compound_id"] for row in rows] == ["CMP0001", "CMP0002"]


def test_compound_rows_without_stp_file_are_skipped():
    compounds = [compound(stp_file="")]
    assert build_compound_map([], [proposal()], compounds) == []
    with pytest.raises(InputError) as excinfo:
        build_compound_map([draft()], [proposal()], compounds)
    assert any("no registered compound" in line for line in excinfo.value.details)


def test_draft_without_stp_file_is_rejected():
    with pytest.raises(InputError) as excinfo:
        build_compound_map([draft(stp_file="")], [proposal()], [compound()])
    assert "the metabolite to compound bridge is ambiguous" in str(excinfo.value)
    assert any("stp_file is empty" in line for line in excinfo.value.details)


def test_draft_with_unknown_stp_file_is_rejected():
    with pytest.raises(InputError) as excinfo:
        build_compound_map([draft(stp_file="other.xlsx")], [proposal()], [compound()])
    assert any(
        "no registered compound has stp_file" in line for line in excinfo.value.details
    )


def test_name_and_smiles_mismatch_is_rejected():
    with pytest.raises(InputError) as excinfo:
        build_compound_map(
            [draft()], [proposal(name="caffeic acid", smiles="C1=CC(=C(C=C1)O)O")], [compound()]
        )
    assert any(
        "no accepted proposal has this name and SMILES" in line
        for line in excinfo.value.details
    )


def test_duplicate_proposals_are_rejected():
    with pytest.raises(InputError) as excinfo:
        build_compound_map([draft()], [proposal(), proposal()], [compound()])
    assert any(
        "proposed twice with the same SMILES" in line for line in excinfo.value.details
    )


def test_two_compounds_on_one_stp_file_are_rejected():
    compounds = [compound(), compound(compound_id="CMP0002")]
    with pytest.raises(InputError) as excinfo:
        build_compound_map([draft()], [proposal()], compounds)
    assert any("names two compounds" in line for line in excinfo.value.details)
