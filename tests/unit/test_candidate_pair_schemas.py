"""The schema of candidate_pairs.tsv (docs/docking.md, section 2.1) and its ties to the library.

Every constraint has a good and a bad example. A bad example differs from a good one in the one
thing that is under test, so a constraint that is missing from the schema makes its test fail.
The last two tests keep the vocabulary of the schema and the vocabulary of the library the same.
"""

from __future__ import annotations

import re

import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema
from rnp.pairs import ISSUE_CODES, PAIR_COLUMNS, is_protein_accession

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
SCHEMA = "candidate_pairs_row"


def problems(instance) -> list[str]:
    validator = Draft202012Validator(load_schema(SCHEMA))
    return [error.message for error in validator.iter_errors(instance)]


def with_(base: dict, **changes):
    return {**base, **changes}


def without(base: dict, key: str):
    return {name: value for name, value in base.items() if name != key}


# --- the schema --------------------------------------------------------------------------------
def test_the_schema_is_a_closed_draft_2020_12_object_with_the_repository_id():
    schema = load_schema(SCHEMA)
    Draft202012Validator.check_schema(schema)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"] == f"{BASE_ID}{SCHEMA}.schema.json"
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert schema["title"] and schema["description"]


def test_the_row_has_the_twenty_eight_columns_in_order_and_so_does_the_library():
    schema = load_schema(SCHEMA)
    assert list(schema["properties"]) == COLUMNS
    assert schema["required"] == COLUMNS
    assert PAIR_COLUMNS == COLUMNS


# --- one nominated pair ------------------------------------------------------------------------
ROW = {
    "pair_id": "PAIR-0123456789ab",
    "group": "all",
    "compound_id": "CMP0001",
    "structure_id": "STR0001",
    "submission_id": "STP-c1",
    "species": "Homo_sapiens",
    "target_uniprot": "P00918",
    "metabolite_id": "",
    "source_file": "c1.csv",
    "prediction_rows": "2",
    "n_prediction_rows": "1",
    "max_probability": "0.4",
    "gene": "CA2",
    "hgnc_id": "HGNC:1383",
    "mapping_status": "approved_symbol",
    "mapping_conflict": "false",
    "ambiguous_symbols": "",
    "n_protein_records": "1",
    "network_result": "edge_record",
    "disease_intersection": "non_member",
    "eligibility_status": "needs_review",
    "issue_codes": "no_decision_recorded",
    "decision_source": "not_recorded",
    "decision_ref": "",
    "rules_version": "",
    "reviewer": "",
    "reason_codes": "",
    "disease_evidence_refs": "",
}
COLUMNS = list(ROW)
NO_GENE = {
    "gene": "",
    "hgnc_id": "",
    "mapping_status": "unmapped",
    "network_result": "none",
    "disease_intersection": "not_evaluated",
    "issue_codes": "gene_unmapped;no_decision_recorded",
}
CONFLICT = {
    **NO_GENE,
    "mapping_status": "approved_symbol;symbol_UniProt_conflict",
    "mapping_conflict": "true",
    "issue_codes": "gene_mapping_conflict;no_decision_recorded",
}
NO_STRUCTURE = {
    "structure_id": "",
    "eligibility_status": "not_applicable",
    "issue_codes": "no_decision_recorded;structure_undetermined",
}
SEVERAL = {
    "network_result": "other_record",
    "n_protein_records": "2",
    "issue_codes": "multiple_protein_records;no_decision_recorded",
}
RECORDED = {
    "decision_source": "recorded",
    "decision_ref": "PDEC-0123456789ab",
    "rules_version": "RA-v1",
    "reviewer": "Researcher",
    "issue_codes": "",
}


@pytest.mark.parametrize(
    "changes",
    [
        {},
        SEVERAL,
        {**SEVERAL, "n_protein_records": "3"},
        {**SEVERAL, "disease_intersection": "member"},
        {"disease_intersection": "member"},
        {
            "mapping_status": "alias_symbol_resolved_by_UniProt",
            "ambiguous_symbols": "MAPK1;MAPK3",
        },
        {"mapping_status": "unique_UniProt"},
        {"metabolite_id": "MET0001"},
        {"target_uniprot": "P35354-2"},
        {"target_uniprot": "A0A024R1R8"},
        {"target_uniprot": "Q15078"},
        {"target_uniprot": "O00570"},
        {"species": "Mus_musculus"},
        {
            "submission_id": "",
            "issue_codes": "no_decision_recorded;submission_not_verified",
        },
        {
            "issue_codes": "no_decision_recorded;structure_undetermined;submission_not_verified",
            **NO_STRUCTURE,
        },
        {"prediction_rows": "2;5;9", "n_prediction_rows": "3", "max_probability": "0.0612"},
        {"prediction_rows": "2;10;100", "n_prediction_rows": "3"},
        {"max_probability": "1"},
        {"max_probability": "1e-05"},
        {"max_probability": "0.0001234"},
        {"group": "ginseng leaf"},
        {"source_file": "compound a.csv"},
        NO_GENE,
        CONFLICT,
        NO_STRUCTURE,
        {**NO_STRUCTURE, "metabolite_id": "MET0003"},
        {**RECORDED, "eligibility_status": "included"},
        {**RECORDED, "eligibility_status": "excluded", "reason_codes": "no_pocket"},
        {
            **RECORDED,
            "eligibility_status": "needs_review",
            "reason_codes": "check_isoform",
            "disease_evidence_refs": "PMID 1",
        },
        {
            **RECORDED,
            "eligibility_status": "included",
            **SEVERAL,
            "issue_codes": "multiple_protein_records",
            "reason_codes": "strongest_record",
        },
        {
            **RECORDED,
            "eligibility_status": "excluded",
            "reason_codes": "no_structure",
            **NO_STRUCTURE,
            "issue_codes": "structure_undetermined",
        },
        {
            **RECORDED,
            "eligibility_status": "excluded",
            "reason_codes": "conflict",
            **CONFLICT,
            "issue_codes": "gene_mapping_conflict",
        },
        {
            **RECORDED,
            "eligibility_status": "needs_review",
            "reason_codes": "unmapped",
            **NO_GENE,
            "issue_codes": "gene_unmapped",
        },
    ],
    ids=lambda changes: ",".join(changes) or "base",
)
def test_good_rows(changes):
    assert problems(with_(ROW, **changes)) == []


@pytest.mark.parametrize("key", COLUMNS)
def test_every_column_is_required(key):
    assert problems(without(ROW, key))


def test_a_row_has_no_other_columns():
    assert problems(with_(ROW, note="x"))


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("pair_id", ""),
        ("pair_id", "PAIR-"),
        ("pair_id", "PAIR-123"),
        ("pair_id", "PAIR-0123456789abc"),
        ("pair_id", "pair-0123456789ab"),
        ("pair_id", "PAIR-0123456789AB"),
        ("pair_id", "DEC-0123456789ab"),
        ("group", ""),
        ("group", " all"),
        ("group", "all "),
        ("group", "a\tb"),
        ("group", 1),
        ("compound_id", ""),
        ("compound_id", "CMP 1"),
        ("structure_id", "STR1"),
        ("structure_id", "str0001"),
        ("submission_id", " STP-c1"),
        ("submission_id", "STP c1"),
        ("species", "Homo sapiens"),
        ("species", "homo_sapiens"),
        ("species", "Rattus_norvegicus"),
        ("species", ""),
        ("target_uniprot", ""),
        ("target_uniprot", "p00918"),
        ("target_uniprot", "P06756&O00570"),
        ("target_uniprot", "P0091"),
        ("target_uniprot", "P00918 "),
        ("target_uniprot", "P35354-"),
        ("target_uniprot", "P35354-2-3"),
        ("target_uniprot", "CDK5R1 CDK5"),
        ("metabolite_id", "MET1"),
        ("metabolite_id", "met0001"),
        ("source_file", ""),
        ("source_file", " c1.csv"),
        ("prediction_rows", ""),
        ("prediction_rows", "0"),
        ("prediction_rows", "2;"),
        ("prediction_rows", "2;;3"),
        ("prediction_rows", "2;03"),
        ("prediction_rows", "2;3.0"),
        ("prediction_rows", "2 3"),
        ("n_prediction_rows", ""),
        ("n_prediction_rows", "0"),
        ("n_prediction_rows", "1.0"),
        ("n_prediction_rows", "1 "),
        ("max_probability", ""),
        ("max_probability", ".4"),
        ("max_probability", "0,4"),
        ("max_probability", "-0.1"),
        ("max_probability", "0.4%"),
        ("max_probability", "high"),
        ("gene", " CA2"),
        ("gene", "CA 2"),
        ("hgnc_id", "1383"),
        ("hgnc_id", "HGNC:"),
        ("hgnc_id", "hgnc:1383"),
        ("mapping_status", ""),
        ("mapping_status", " approved_symbol"),
        ("mapping_conflict", "True"),
        ("mapping_conflict", ""),
        ("mapping_conflict", "yes"),
        ("ambiguous_symbols", " a"),
        ("ambiguous_symbols", "a\tb"),
        ("n_protein_records", ""),
        ("n_protein_records", "0"),
        ("n_protein_records", "2.0"),
        ("network_result", "edge"),
        ("network_result", ""),
        ("disease_intersection", "yes"),
        ("disease_intersection", ""),
        ("eligibility_status", "selected"),
        ("eligibility_status", "quarantined"),
        ("eligibility_status", "unsupported"),
        ("eligibility_status", ""),
        ("issue_codes", "unknown_code"),
        ("issue_codes", "no_decision_recorded;"),
        ("issue_codes", ";no_decision_recorded"),
        ("issue_codes", "no_decision_recorded;;structure_undetermined"),
        ("issue_codes", "include_blocked_by_quarantine"),
        ("issue_codes", "no_decision_recorded;No_Decision_Recorded"),
        ("decision_source", ""),
        ("decision_source", "Recorded"),
        ("decision_ref", "DEC-0123456789ab"),
        ("decision_ref", "PDEC-123"),
        ("decision_ref", "pdec-0123456789ab"),
        ("rules_version", " v1"),
        ("reviewer", "a\tb"),
        ("reason_codes", "Upper"),
        ("reason_codes", "a;;b"),
        ("reason_codes", "a; b"),
        ("reason_codes", "9lives"),
        ("disease_evidence_refs", " x"),
    ],
)
def test_bad_cells(key, value):
    assert problems(with_(ROW, **{key: value}))


BAD_COMBINATIONS = {
    "structure code with a structure": {
        "issue_codes": "no_decision_recorded;structure_undetermined"
    },
    "no structure but needs_review": {**NO_STRUCTURE, "eligibility_status": "needs_review"},
    "no structure without the code": {**NO_STRUCTURE, "issue_codes": "no_decision_recorded"},
    "not_applicable with a structure": {"eligibility_status": "not_applicable"},
    "gene without an hgnc id": {"hgnc_id": ""},
    "gene without a network result": {"network_result": "none"},
    "gene without an intersection result": {"disease_intersection": "not_evaluated"},
    "gene with a conflict": {"mapping_conflict": "true"},
    "no gene with an hgnc id": {**NO_GENE, "hgnc_id": "HGNC:1383"},
    "no gene with an edge record": {**NO_GENE, "network_result": "edge_record"},
    "no gene with another record": {**NO_GENE, "network_result": "other_record"},
    "no gene with an intersection result": {**NO_GENE, "disease_intersection": "member"},
    "no gene counted as several protein records": {**NO_GENE, "n_protein_records": "2"},
    "no gene without a gene code": {
        "gene": "",
        "hgnc_id": "",
        "network_result": "none",
        "disease_intersection": "not_evaluated",
    },
    "unmapped code with a gene": {"issue_codes": "gene_unmapped;no_decision_recorded"},
    "conflict code without the flag": {**CONFLICT, "mapping_conflict": "false"},
    "conflict flag without the code": {
        **CONFLICT,
        "issue_codes": "gene_unmapped;no_decision_recorded",
    },
    "conflict with a gene": {
        **CONFLICT,
        "gene": "CA2",
        "hgnc_id": "HGNC:1383",
        "network_result": "edge_record",
        "disease_intersection": "non_member",
    },
    "several protein records without the code": {"n_protein_records": "2"},
    "protein record code with one record": {
        "issue_codes": "multiple_protein_records;no_decision_recorded"
    },
    "recorded without a decision ref": {**RECORDED, "decision_ref": ""},
    "recorded without a rules version": {**RECORDED, "rules_version": ""},
    "recorded without a reviewer": {**RECORDED, "reviewer": ""},
    "recorded with the no-decision code": {**RECORDED, "issue_codes": "no_decision_recorded"},
    "not recorded with a decision ref": {"decision_ref": "PDEC-0123456789ab"},
    "not recorded with a rules version": {"rules_version": "RA-v1"},
    "not recorded with a reviewer": {"reviewer": "R"},
    "not recorded with a reason": {"reason_codes": "x"},
    "not recorded with evidence": {"disease_evidence_refs": "PMID 1"},
    "not recorded without its code": {"issue_codes": ""},
    "not recorded but included": {"eligibility_status": "included"},
    "not recorded but excluded": {"eligibility_status": "excluded"},
    "recorded exclude without a reason": {**RECORDED, "eligibility_status": "excluded"},
    "recorded needs_review without a reason": {**RECORDED, "eligibility_status": "needs_review"},
    "recorded include without a structure": {
        **RECORDED,
        **NO_STRUCTURE,
        "eligibility_status": "included",
        "issue_codes": "structure_undetermined",
    },
}


@pytest.mark.parametrize("changes", list(BAD_COMBINATIONS.values()), ids=list(BAD_COMBINATIONS))
def test_bad_combinations(changes):
    assert problems(with_(ROW, **changes))


# --- the schema and the library name the same things --------------------------------------------
def test_the_issue_codes_of_the_library_are_the_codes_of_the_schema_and_no_others():
    pattern = load_schema(SCHEMA)["properties"]["issue_codes"]["pattern"]
    assert set(re.findall(r"[a-z_]+", pattern)) == set(ISSUE_CODES)


@pytest.mark.parametrize(
    "value",
    [
        "P00918",
        "P35354-2",
        "A0A024R1R8",
        "Q15078",
        "O00570",
        "P35354-",
        "P06756&O00570",
        "P0091",
        "p00918",
        "",
        "CDK5R1 CDK5",
        "A0A024R1R",
        "P353541",
    ],
)
def test_the_accession_rule_of_the_library_is_the_one_of_the_schema(value):
    pattern = load_schema(SCHEMA)["properties"]["target_uniprot"]["pattern"]
    assert (re.fullmatch(pattern, value) is not None) == is_protein_accession(value)
