"""The candidate-pair nomination: the multi-protein ambiguity, traceability and the refusals.

Every case is a real stage chain on synthetic exports (pairs_support): the compounds stage,
`rnp ingest stp --compounds` and `rnp intersect`. The probabilities are made up; the accessions
follow the UniProt syntax and say nothing about real proteins.
"""

from __future__ import annotations

import hashlib
import random
import re
from decimal import Decimal

import pytest
from jsonschema import Draft202012Validator
from pairs_support import (
    EXPORTS_FOR_TRACEABILITY,
    PTGS2_TWO_RECORDS,
    PTGS2_TWO_RECORDS_REVERSED,
    TWO_PROTEIN_HGNC,
    Case,
    build,
    export,
    metabolite_map,
    occurrence,
    snapshot,
    target,
)

from rnp.config import load_schema
from rnp.errors import InputError
from rnp.pairs import check_nomination, nominate, pair_id, trace_pair

TWO_ROWS_ONE_PROTEIN = (
    target("Prostaglandin G/H synthase 2", "PTGS2", "P35354", "0.6"),
    target("Prostaglandin G/H synthase 2", "COX-2", "P35354", "0.3"),
)
COMPLEX = target("Integrin alpha-V/beta-3 complex", "N/A", "P06756&O00570", "0.512")
MULTI_SYMBOL = target("Cyclin-dependent kinase 5", "CDK5R1 CDK5", "Q15078", "0.4421")


def nominate_case(case: Case, **tables):
    """Nominate the case and insist that the table agrees with the tables it comes from."""
    inputs = case.inputs(**tables)
    nomination = nominate(inputs, case.mapper())
    assert check_nomination(nomination.rows, inputs, case.mapper()) == []
    return nomination


# --- one gene carried by several proteins -------------------------------------------------------
def test_a_gene_carried_by_two_proteins_keeps_one_edge_and_gives_two_pairs(tmp_path):
    case = build(tmp_path, {"c1.csv": export(*PTGS2_TWO_RECORDS)}, hgnc=TWO_PROTEIN_HGNC)
    inputs = case.inputs()

    # The intersection is what it has always been: one edge per compound and gene.
    (edge,) = inputs.edges
    assert (edge["gene"], edge["uniprot_id"], edge["probability"]) == ("PTGS2", "P35354", "0.1987")

    nomination = nominate_case(case)
    assert [
        (
            row["target_uniprot"],
            row["prediction_rows"],
            row["max_probability"],
            row["network_result"],
        )
        for row in nomination.rows
    ] == [
        ("P35354", "2", "0.1987", "edge_record"),
        ("P35355", "3", "0.15", "other_record"),
    ]
    for row in nomination.rows:
        assert (row["gene"], row["hgnc_id"]) == ("PTGS2", "HGNC:9604")
        assert row["compound_id"] == "CMP0001"
        assert row["n_protein_records"] == "2"
        assert row["issue_codes"] == "multiple_protein_records;no_decision_recorded"
        assert row["eligibility_status"] == "needs_review"
        assert (row["disease_intersection"], row["mapping_conflict"]) == ("member", "false")
    assert [row["mapping_status"] for row in nomination.rows] == ["approved_symbol", "alias_symbol"]
    summary = nomination.summary
    assert (
        summary["pairs"],
        summary["genes_with_multiple_protein_records"],
        summary["pairs_with_multiple_protein_records"],
    ) == (2, 1, 2)
    assert summary["issue_counts"]["multiple_protein_records"] == 2


@pytest.mark.parametrize(
    ("rows", "edge_record"),
    [
        (PTGS2_TWO_RECORDS, ("P35354", "2")),
        (PTGS2_TWO_RECORDS_REVERSED, ("P35354", "3")),
    ],
    ids=["canonical record first", "second record first"],
)
def test_the_record_of_the_edge_is_the_record_the_intersection_kept(tmp_path, rows, edge_record):
    case = build(tmp_path, {"c1.csv": export(*rows)}, hgnc=TWO_PROTEIN_HGNC)
    nomination = nominate_case(case)
    (edge,) = case.inputs().edges
    assert edge["uniprot_id"] == "P35354"
    pairs = {row["target_uniprot"]: row for row in nomination.rows}
    protein, number = edge_record
    assert (pairs[protein]["network_result"], pairs[protein]["prediction_rows"]) == (
        "edge_record",
        number,
    )
    other = "P35355" if protein == "P35354" else "P35354"
    assert pairs[other]["network_result"] == "other_record"


def test_a_tie_is_settled_by_the_edge_not_by_the_nomination(tmp_path):
    rows = (
        target("Prostaglandin G/H synthase 2", "COX-2", "P35355", "0.2"),
        target("Prostaglandin G/H synthase 2", "PTGS2", "P35354", "0.2"),
    )
    case = build(tmp_path, {"c1.csv": export(*rows)}, hgnc=TWO_PROTEIN_HGNC)
    # On a tie the intersection keeps the first row of the file.
    (edge,) = case.inputs().edges
    assert edge["uniprot_id"] == "P35355"
    nomination = nominate_case(case)
    assert {row["target_uniprot"]: row["network_result"] for row in nomination.rows} == {
        "P35355": "edge_record",
        "P35354": "other_record",
    }


def test_one_and_one_point_zero_are_the_same_edge_probability(tmp_path):
    case = build(
        tmp_path,
        {"c1.csv": export(target("Carbonic anhydrase II", "CA2", "P00918", "1"))},
    )
    inputs = case.inputs()
    (prediction,) = inputs.targets
    (edge,) = inputs.edges
    assert (prediction["probability"], edge["probability"]) == ("1", "1.0")

    (row,) = nominate_case(case).rows
    assert row["network_result"] == "edge_record"


def test_high_precision_probabilities_are_not_equal_when_their_floats_are(tmp_path):
    case = build(
        tmp_path,
        {"c1.csv": export(target("Carbonic anhydrase II", "CA2", "P00918", "0.5"))},
    )
    inputs = case.inputs()
    prediction_probability = "0.50000000000000001"
    edge_probability = "0.50000000000000002"
    assert float(prediction_probability) == float(edge_probability)
    assert Decimal(prediction_probability) != Decimal(edge_probability)
    inputs.targets[0]["probability"] = prediction_probability
    inputs.edges[0]["probability"] = edge_probability

    (row,) = nominate(inputs, case.mapper()).rows
    assert row["network_result"] == "other_record"
    assert any(
        "0 pairs claim to be its record" in problem
        for problem in check_nomination([row], inputs, case.mapper())
    )


def test_the_nomination_changes_nothing_of_the_stages_before_it(tmp_path):
    case = build(tmp_path, {"c1.csv": export(*PTGS2_TWO_RECORDS)}, hgnc=TWO_PROTEIN_HGNC)
    before = snapshot(case.run_dir)
    nominate_case(case)
    assert snapshot(case.run_dir) == before


def test_the_same_gene_in_another_compound_is_counted_on_its_own(tmp_path):
    case = build(
        tmp_path,
        {
            "c1.csv": export(*PTGS2_TWO_RECORDS),
            "c2.csv": export(target("Prostaglandin G/H synthase 2", "PTGS2", "P35354", "0.3")),
        },
        hgnc=TWO_PROTEIN_HGNC,
    )
    nomination = nominate_case(case)
    assert [
        (row["compound_id"], row["target_uniprot"], row["n_protein_records"])
        for row in nomination.rows
    ] == [("CMP0001", "P35354", "2"), ("CMP0001", "P35355", "2"), ("CMP0002", "P35354", "1")]
    assert nomination.rows[2]["issue_codes"] == "no_decision_recorded"


def test_an_isoform_is_its_own_protein_record(tmp_path):
    rows = (
        target("Prostaglandin G/H synthase 2", "PTGS2", "P35354", "0.1987"),
        target("Prostaglandin G/H synthase 2", "PTGS2", "P35354-2", "0.12"),
    )
    case = build(tmp_path, {"c1.csv": export(*rows)})
    nomination = nominate_case(case)
    assert [
        (row["target_uniprot"], row["n_protein_records"], row["network_result"])
        for row in nomination.rows
    ] == [("P35354", "2", "edge_record"), ("P35354-2", "2", "other_record")]
    assert {row["gene"] for row in nomination.rows} == {"PTGS2"}


# --- every pair is traced back through its own columns ----------------------------------------
def test_every_pair_is_traced_back_through_its_own_columns(tmp_path):
    case = build(tmp_path, EXPORTS_FOR_TRACEABILITY, logged=["c1.csv", "c3.csv"])
    inputs = case.inputs()
    nomination = nominate_case(case)
    assert len(nomination.rows) == 5
    targets = {
        (row["compound_id"], row["source_file"], row["row_number"]): row for row in inputs.targets
    }
    structures = {row["compound_id"]: row for row in inputs.compound_structures}
    for row in nomination.rows:
        chain = trace_pair(row, inputs)
        assert chain["pair_id"] == row["pair_id"]
        assert row["pair_id"] == pair_id(
            compound_id=row["compound_id"],
            structure_id=row["structure_id"],
            target_uniprot=row["target_uniprot"],
            species="Homo_sapiens",
        )
        assert chain["compound"] in inputs.compounds
        assert chain["compound"]["compound_id"] == row["compound_id"]
        assert chain["structure"] == structures[row["compound_id"]]
        # CMP0002 is the compound without a submission-log row
        recorded = row["compound_id"] != "CMP0002"
        assert (chain["structure"]["structure_id"], chain["structure"]["submission_status"]) == (
            row["structure_id"],
            "verified" if recorded else "not_recorded",
        )
        assert (chain["submission_log"] is not None) == recorded
        if recorded:
            assert chain["submission_log"]["stp_file"] == row["source_file"]
        assert row["source_file"] == chain["compound"]["stp_file"]
        assert [item["row_number"] for item in chain["prediction_rows"]] == row[
            "prediction_rows"
        ].split(";")
        for item in chain["prediction_rows"]:
            assert targets[(row["compound_id"], row["source_file"], item["row_number"])] == item
            assert item["uniprot_id"] == row["target_uniprot"]
            assert item["submission_id"] == row["submission_id"]
            assert item["submission_id"] == chain["compound"]["submission_id"]
        assert row["species"] == "Homo_sapiens"
        assert row["structure_id"] and row["eligibility_status"] == "needs_review"
        assert "no_decision_recorded" in row["issue_codes"]
        assert ("submission_not_verified" in row["issue_codes"]) is not recorded


def test_the_chain_reaches_the_bytes_of_the_export_and_the_submission_log(tmp_path):
    case = build(tmp_path, {"c1.csv": EXPORTS_FOR_TRACEABILITY["c1.csv"]})
    nomination = nominate_case(case)
    assert len(nomination.rows) == 2
    for row in nomination.rows:
        chain = trace_pair(row, case.inputs())
        export_bytes = (case.root / "inputs" / "stp" / "c1.csv").read_bytes()
        digest = hashlib.sha256(export_bytes).hexdigest()
        assert chain["structure"]["export_sha256"] == chain["submission_log"]["result_sha256"]
        assert chain["submission_log"]["result_sha256"] == digest
        assert chain["structure"]["smiles"] == chain["submission_log"]["submitted_structure"]
        assert chain["structure"]["smiles"] == "CCO"
        assert chain["submission_log"]["species"] == "Homo sapiens"
        assert chain["structure"]["stp_file"] == row["source_file"] == "c1.csv"


BROKEN_LINKS = {
    "a row that is not a prediction row": (
        {"prediction_rows": "9", "n_prediction_rows": "1"},
        "c1.csv row 9 is not a prediction row",
    ),
    "a row of the protein left out": (
        {"prediction_rows": "3", "n_prediction_rows": "1"},
        "row 2 is a prediction of protein 'P35354', but the pair does not list it",
    ),
    "another export file": (
        {"source_file": "other.csv"},
        "other.csv row 2 is not a prediction row",
    ),
    "another protein": (
        {"target_uniprot": "P35355"},
        "is the prediction of protein 'P35354', not of 'P35355'",
    ),
    "another structure": (
        {"structure_id": "STR9999"},
        "the pair names 'STR9999'",
    ),
    "another submission": (
        {"submission_id": "STP-other"},
        "submission_id is 'STP-other'",
    ),
    "another group": (
        {"group": "other"},
        "group is 'other' in the pair",
    ),
    "another species": (
        {"species": "Mus_musculus"},
        "species is 'Mus_musculus'",
    ),
    "a count that does not match the rows": (
        {"n_prediction_rows": "1"},
        "n_prediction_rows is '1', but the pair lists 2 prediction rows",
    ),
    "a probability that is not the highest": (
        {"max_probability": "0.5"},
        "max_probability is '0.5'",
    ),
    "an id that is not the one of its cells": (
        {"pair_id": "PAIR-0123456789ab"},
        "pair_id is 'PAIR-0123456789ab'",
    ),
    "an unregistered compound": (
        {"compound_id": "CMP0009"},
        "compound_id 'CMP0009' is not a registered compound",
    ),
    "a verified submission called unverified": (
        {"issue_codes": "no_decision_recorded;submission_not_verified"},
        "is verified, but issue_codes holds submission_not_verified",
    ),
}


@pytest.mark.parametrize(
    ("changes", "expected"), list(BROKEN_LINKS.values()), ids=list(BROKEN_LINKS)
)
def test_a_broken_link_is_named(tmp_path, changes, expected):
    case = build(tmp_path, {"c1.csv": export(*TWO_ROWS_ONE_PROTEIN)})
    (row,) = nominate_case(case).rows
    assert (row["prediction_rows"], row["n_prediction_rows"]) == ("2;3", "2")
    broken = {**row, **changes}
    with pytest.raises(InputError) as caught:
        trace_pair(broken, case.inputs())
    assert expected in caught.value.render()
    problems = check_nomination([broken], case.inputs(), case.mapper())
    assert any(expected in problem for problem in problems)


# --- entry B continues to the metabolite and its features -----------------------------------------
def test_an_entry_b_pair_continues_to_the_metabolite_and_its_features(tmp_path):
    case = build(tmp_path, {"c1.csv": EXPORTS_FOR_TRACEABILITY["c1.csv"]})
    mapping = [metabolite_map("CMP0001", "MET0007", "Compound 1", "c1.csv")]
    features = [
        occurrence("f001", "MET0007", "Compound 1", sample_group="ctrl"),
        occurrence("f002", "MET0007", "Compound 1", sample_group="case"),
    ]
    for document, schema in [
        (mapping[0], "metabolite_compound_map_row"),
        *[(feature, "metabolites_registered_row") for feature in features],
    ]:
        Draft202012Validator(load_schema(schema)).validate(document)

    nomination = nominate_case(case, metabolite_map=mapping, metabolites_registered=features)
    assert {row["metabolite_id"] for row in nomination.rows} == {"MET0007"}
    inputs = case.inputs(metabolite_map=mapping, metabolites_registered=features)
    for row in nomination.rows:
        chain = trace_pair(row, inputs)
        assert chain["metabolite_map"] == mapping[0]
        assert chain["metabolite_occurrences"] == features


def test_a_broken_metabolite_link_is_named(tmp_path):
    case = build(tmp_path, {"c1.csv": EXPORTS_FOR_TRACEABILITY["c1.csv"]})
    mapping = [metabolite_map("CMP0001", "MET0007", "Compound 1", "c1.csv")]
    features = [occurrence("f001", "MET0007", "Compound 1")]
    (row, _) = nominate_case(case, metabolite_map=mapping, metabolites_registered=features).rows

    without_features = case.inputs(metabolite_map=mapping, metabolites_registered=[])
    with pytest.raises(InputError) as caught:
        trace_pair(row, without_features)
    assert "metabolite 'MET0007' has no occurrence" in caught.value.render()

    without_map = case.inputs(metabolite_map=[], metabolites_registered=features)
    with pytest.raises(InputError) as caught:
        trace_pair(row, without_map)
    assert "is not bridged from any metabolite" in caught.value.render()


# --- identity is content ----------------------------------------------------------------------
def test_pair_id_comes_from_the_four_identity_cells_and_nothing_else():
    base = {
        "compound_id": "CMP0001",
        "structure_id": "STR0001",
        "target_uniprot": "P00918",
        "species": "Homo_sapiens",
    }
    identity = pair_id(**base)
    assert re.fullmatch(r"PAIR-[0-9a-f]{12}", identity)
    assert pair_id(**base) == identity
    for changed in (
        {**base, "compound_id": "CMP0002"},
        {**base, "structure_id": ""},
        {**base, "target_uniprot": "P00918-2"},
        {**base, "species": "Mus_musculus"},
    ):
        assert pair_id(**changed) != identity


RICH = {
    "c1.csv": export(*TWO_ROWS_ONE_PROTEIN),
    "c2.csv": EXPORTS_FOR_TRACEABILITY["c3.csv"],
    "c3.csv": export(
        COMPLEX,
        MULTI_SYMBOL,
        target("Carbonic anhydrase II", "CA2", "P00918", "0.4231"),
        target("Tumor necrosis factor", "TNF", "", "0.2744"),
    ),
}


def test_the_inputs_can_be_reordered_without_changing_a_pair(tmp_path):
    case = build(tmp_path, RICH)
    inputs = case.inputs()
    assert len(inputs.exclusions) == 2 and len(nominate_case(case).not_pairable) == 3
    first = nominate_case(case)
    generator = random.Random(20261218)
    shuffled = {}
    for name in (
        "targets",
        "compounds",
        "edges",
        "exclusions",
        "intersection_genes",
        "compound_structures",
    ):
        rows = list(getattr(inputs, name))
        generator.shuffle(rows)
        shuffled[name] = rows
    second = nominate_case(case, **shuffled)
    assert second.rows == first.rows
    assert second.not_pairable == first.not_pairable
    assert second.summary == first.summary


# --- rows that do not become pairs, and rows without a gene ----------------------------------
def test_rows_that_cannot_form_a_pair_are_accounted_for(tmp_path):
    rows = (
        COMPLEX,
        MULTI_SYMBOL,
        target("Tumor necrosis factor", "TNF", "", "0.2744"),
        target("Carbonic anhydrase II", "CA2", "P00918", "0.4231"),
    )
    case = build(tmp_path, {"c1.csv": export(*rows)})
    nomination = nominate_case(case)
    assert [(row["target_uniprot"], row["network_result"]) for row in nomination.rows] == [
        ("P00918", "edge_record")
    ]
    entry = {"compound_id": "CMP0001", "group": "all", "source_file": "c1.csv"}
    assert nomination.not_pairable == [
        {**entry, "row_number": "2", "reason": "composite_target"},
        {**entry, "row_number": "3", "reason": "multi_symbol_common_name"},
        {**entry, "row_number": "4", "reason": "missing_uniprot_accession"},
    ]
    # the row without a protein still made its gene-level edge, as it always did
    tnf = next(edge for edge in case.inputs().edges if edge["gene"] == "TNF")
    assert (tnf["uniprot_id"], tnf["probability"]) == ("", "0.2744")
    assert nomination.summary["not_pairable"] == {
        "composite_target": 1,
        "multi_symbol_common_name": 1,
        "missing_uniprot_accession": 1,
    }


def test_rows_without_a_usable_gene_stay_as_pairs_to_review(tmp_path):
    rows = (
        target("Epidermal growth factor receptor", "EGFR", "P00533", "0.5"),
        target("Estrogen receptor alpha", "ESR1", "P05231", "0.11"),
        target("Carbonic anhydrase II", "CA2", "P00918", "0.4231"),
    )
    case = build(tmp_path, {"c1.csv": export(*rows)})
    unmapped, conflict, mapped = nominate_case(case).rows
    for row in (unmapped, conflict):
        assert (
            row["gene"],
            row["hgnc_id"],
            row["network_result"],
            row["disease_intersection"],
            row["n_protein_records"],
        ) == ("", "", "none", "not_evaluated", "1")
        assert row["eligibility_status"] == "needs_review"
    assert (unmapped["mapping_status"], unmapped["issue_codes"]) == (
        "unmapped",
        "gene_unmapped;no_decision_recorded",
    )
    assert (conflict["mapping_conflict"], conflict["mapping_status"]) == (
        "true",
        "approved_symbol;symbol_UniProt_conflict",
    )
    assert conflict["issue_codes"] == "gene_mapping_conflict;no_decision_recorded"
    assert (mapped["gene"], mapped["network_result"]) == ("CA2", "edge_record")
    exclusions = case.inputs().exclusions
    assert [row["reason"] for row in exclusions] == ["unmapped_or_conflicting_gene"] * 2
    assert {row["uniprot_id"] for row in exclusions} == {"P00533", "P05231"}


def test_without_a_structure_no_pair_is_applicable(tmp_path):
    case = build(tmp_path, {"c1.csv": EXPORTS_FOR_TRACEABILITY["c1.csv"]}, structures=False)
    nomination = nominate_case(case)
    assert len(nomination.rows) == 2
    for row in nomination.rows:
        assert (row["structure_id"], row["eligibility_status"]) == ("", "not_applicable")
        assert row["issue_codes"] == (
            "no_decision_recorded;structure_undetermined;submission_not_verified"
        )
    assert nomination.summary["statuses"] == {
        "included": 0,
        "excluded": 0,
        "needs_review": 0,
        "not_applicable": 2,
    }


def test_no_candidate_is_an_empty_table(tmp_path):
    case = build(tmp_path, {"c1.csv": export(COMPLEX)})
    nomination = nominate_case(case)
    assert nomination.rows == []
    assert nomination.summary["pairs"] == 0
    assert nomination.summary["statuses"]["needs_review"] == 0


# --- refusals and drift -------------------------------------------------------------------------
def test_a_uniprot_id_that_is_not_one_accession_is_refused_with_its_rows(tmp_path):
    rows = (
        target("Carbonic anhydrase II", "CA2", "P00918 P01375", "0.4"),
        target("Tumor necrosis factor", "TNF", "P0137", "0.3"),
    )
    case = build(tmp_path, {"c1.csv": export(*rows)})
    with pytest.raises(InputError) as caught:
        nominate(case.inputs(), case.mapper())
    rendered = caught.value.render()
    assert "UniProt ID is not one accession" in rendered
    assert "c1.csv row 2: 'P00918 P01375'" in rendered
    assert "c1.csv row 3: 'P0137'" in rendered
    assert caught.value.exit_code == 2


def test_one_protein_whose_rows_map_to_two_genes_is_refused(tmp_path):
    rows = (
        target("Tumor necrosis factor", "TNF", "P01375", "0.3"),
        target("Estrogen receptor alpha", "ESR1", "P01375", "0.2"),
    )
    case = build(tmp_path, {"c1.csv": export(*rows)})
    with pytest.raises(InputError) as caught:
        nominate(case.inputs(), case.mapper())
    rendered = caught.value.render()
    assert "do not agree on one gene" in rendered
    assert "c1.csv row 2: gene 'TNF'" in rendered
    assert "c1.csv row 3: a conflict between 'ESR1' and the accession" in rendered
    assert "review gate G3" in rendered


def test_an_unsupported_species_is_refused(tmp_path):
    case = build(tmp_path, {"c1.csv": EXPORTS_FOR_TRACEABILITY["c1.csv"]})
    inputs = case.inputs(species="Rattus_norvegicus")
    with pytest.raises(InputError, match="unsupported species"):
        nominate(inputs, case.mapper())
    assert check_nomination([], inputs, case.mapper()) == [
        "unsupported species 'Rattus_norvegicus'"
    ]


DRIFT = {
    "a pair is missing": (lambda rows: rows[1:], "belongs to no pair"),
    "the edge record is withdrawn": (
        lambda rows: [{**rows[0], "network_result": "other_record"}, rows[1]],
        "0 pairs claim to be its record",
    ),
    "a protein record is invented": (
        lambda rows: [{**rows[0], "n_protein_records": "2"}, rows[1]],
        "give 1 protein record for gene 'CA2'",
    ),
    "a gene without an edge": (
        lambda rows: [
            {
                **rows[0],
                "gene": "IL6",
                "hgnc_id": "HGNC:6018",
                "disease_intersection": "member",
            },
            rows[1],
        ],
        "the intersection has no edge",
    ),
    "a pair is listed twice": (lambda rows: [rows[0], rows[0]], "appears 2 times"),
    "a decision nobody recorded": (
        lambda rows: [{**rows[0], "eligibility_status": "included"}, rows[1]],
        "is not one of",
    ),
}


@pytest.mark.parametrize(("change", "expected"), list(DRIFT.values()), ids=list(DRIFT))
def test_a_table_that_drifted_from_the_intersection_is_reported(tmp_path, change, expected):
    case = build(tmp_path, {"c1.csv": EXPORTS_FOR_TRACEABILITY["c1.csv"]})
    rows = nominate_case(case).rows
    assert len(rows) == 2
    problems = check_nomination(change(rows), case.inputs(), case.mapper())
    assert any(expected in problem for problem in problems)


def test_edges_of_another_run_do_not_pass(tmp_path):
    case = build(tmp_path, {"c1.csv": EXPORTS_FOR_TRACEABILITY["c1.csv"]})
    rows = nominate_case(case).rows
    problems = check_nomination(rows, case.inputs(edges=[]), case.mapper())
    assert len(problems) == 2
    assert all("the intersection has no edge" in problem for problem in problems)


def test_a_nomination_on_intersection_outputs_of_another_run_is_refused(tmp_path):
    case = build(tmp_path, {"c1.csv": EXPORTS_FOR_TRACEABILITY["c1.csv"]})
    with pytest.raises(InputError) as caught:
        nominate(case.inputs(edges=[]), case.mapper())
    rendered = caught.value.render()
    assert "do not belong to the same run" in rendered
    assert "protein P00918 maps to gene 'CA2', but the intersection has no edge" in rendered


def test_two_pairs_that_claim_one_edge_are_reported(tmp_path):
    case = build(tmp_path, {"c1.csv": export(*PTGS2_TWO_RECORDS)}, hgnc=TWO_PROTEIN_HGNC)
    first, second = nominate_case(case).rows
    problems = check_nomination(
        [first, {**second, "network_result": "edge_record"}], case.inputs(), case.mapper()
    )
    assert any("2 pairs claim to be its record" in problem for problem in problems)


def test_disease_membership_comes_from_the_intersection_genes(tmp_path):
    case = build(tmp_path, {"c1.csv": EXPORTS_FOR_TRACEABILITY["c1.csv"]}, disease=("IL6",))
    nomination = nominate_case(case)
    assert {row["gene"]: row["disease_intersection"] for row in nomination.rows} == {
        "CA2": "non_member",
        "TNF": "non_member",
    }
    assert nomination.summary["disease_members"] == 0


def test_excluded_row_with_same_accession_is_not_pair_evidence(tmp_path):
    multi = target("Peroxidase", "PTGS2 ABC", "P35354", "0.16")
    case = build(tmp_path, {"c1.csv": export(*TWO_ROWS_ONE_PROTEIN, multi)})
    result = nominate_case(case)
    assert result.rows[0]["prediction_rows"] == "2;3"
    assert result.not_pairable[0]["reason"] == "multi_symbol_common_name"
    forged = dict(result.rows[0], prediction_rows="2;3;4", n_prediction_rows="3")
    with pytest.raises(InputError) as caught:
        trace_pair(forged, case.inputs())
    assert "multi_symbol_common_name" in caught.value.render()


@pytest.mark.parametrize(
    "field,value",
    [
        ("disease_intersection", "non_member"),
        ("hgnc_id", "HGNC:9999"),
        ("mapping_status", "alias_symbol"),
        ("ambiguous_symbols", "ABC"),
        ("mapping_conflict", "true"),
    ],
)
def test_derived_fields_rechecked_against_upstream(tmp_path, field, value):
    case = build(tmp_path, {"c1.csv": export(*PTGS2_TWO_RECORDS)}, hgnc=TWO_PROTEIN_HGNC)
    rows = nominate_case(case).rows
    assert rows[0][field] != value
    rows[0][field] = value
    problems = check_nomination(rows, case.inputs(), case.mapper())
    assert any(field in problem and "c1.csv row 2" in problem for problem in problems)


@pytest.mark.parametrize(
    "table,field,value",
    [
        ("submission_log", "result_sha256", "0" * 64),
        ("submission_log", "result_sha256", ""),
        ("submission_log", "submitted_structure", "N"),
        ("compound_structures", "stp_file", "other.csv"),
        ("targets", "source_file", "other.csv"),
        ("targets", "submission_id", "STP-wrong"),
    ],
)
def test_inconsistent_submission_is_refused(tmp_path, table, field, value):
    case = build(tmp_path, {"c1.csv": export(*TWO_ROWS_ONE_PROTEIN)})
    rows = nominate_case(case).rows
    inputs = case.inputs()
    getattr(inputs, table)[-1][field] = value
    with pytest.raises(InputError) as caught:
        nominate(inputs, case.mapper())
    assert field in caught.value.render()
    assert check_nomination(rows, inputs, case.mapper())
    with pytest.raises(InputError):
        trace_pair(rows[0], inputs)


@pytest.mark.parametrize("field", ["source_file", "submission_id"])
def test_edge_must_belong_to_same_export_and_submission(tmp_path, field):
    case = build(tmp_path, {"c1.csv": export(*TWO_ROWS_ONE_PROTEIN)})
    rows = nominate_case(case).rows
    inputs = case.inputs()
    inputs.edges[0][field] = "other"
    assert any("does not list" in p for p in check_nomination(rows, inputs, case.mapper()))


def test_verified_submission_requires_log_even_when_table_absent(tmp_path):
    case = build(tmp_path, {"c1.csv": export(*TWO_ROWS_ONE_PROTEIN)})
    rows = nominate_case(case).rows
    inputs = case.inputs(submission_log=None)
    with pytest.raises(InputError) as caught:
        nominate(inputs, case.mapper())
    assert "submission log" in caught.value.render()
    assert check_nomination(rows, inputs, case.mapper())
    with pytest.raises(InputError):
        trace_pair(rows[0], inputs)


def test_undeclared_hash_keeps_upstream_warning_semantics(tmp_path):
    case = build(tmp_path, {"c1.csv": export(*TWO_ROWS_ONE_PROTEIN)})
    inputs = case.inputs()
    inputs.submission_log[0]["result_sha256"] = ""
    inputs.compound_structures[0]["issue_codes"] = "submission_hash_not_declared"
    rows = nominate(inputs, case.mapper()).rows
    assert check_nomination(rows, inputs, case.mapper()) == []


@pytest.mark.parametrize("excluded", [False, True])
def test_duplicate_prediction_key_is_rejected_before_classification(tmp_path, excluded):
    case = build(tmp_path, {"c1.csv": export(*TWO_ROWS_ONE_PROTEIN, MULTI_SYMBOL)})
    rows = nominate_case(case).rows
    inputs = case.inputs()
    duplicate = next(r for r in inputs.targets if r["row_number"] == ("4" if excluded else "2"))
    inputs.targets.append(dict(duplicate))
    with pytest.raises(InputError) as caught:
        nominate(inputs, case.mapper())
    assert f"c1.csv row {duplicate['row_number']}" in caught.value.render()
    assert any("duplicate" in p for p in check_nomination(rows, inputs, case.mapper()))
    with pytest.raises(InputError):
        trace_pair(rows[0], inputs)
