"""Offline receptor assessment on synthetic frozen records (docs/docking.md, section 3).

Every case runs ``rnp acquire`` on made-up records (receptor_support) and then
``rnp.receptors.assess``: a fitting chain, refusals that never substitute or add a residue, wrong
species, target and isoform disagreements, site residues, declarations that disagree with the
sequences, tags, linkers and substitutions. Each record built here must satisfy its schema.
"""

from __future__ import annotations

from dataclasses import replace

import pytest
import receptor_support
from receptor_support import (
    ACCESSION,
    BASE,
    DEFAULT_LETTERS,
    DEFAULT_NAMES,
    PAIR_ONE,
    PAIR_TWO,
    PDB_ID,
    REFERENCE,
    Spec,
    freeze,
    spec,
)

from rnp.errors import InputError
from rnp.receptors import (
    RESIDUE_MAP_COLUMNS,
    RULE_VERSION,
    ReceptorRequest,
    SiteResidue,
    assess,
    receptor_id,
    sequence_sha256,
)
from rnp.structures.model import schema_problems

ISO_LETTERS = DEFAULT_LETTERS[:9] + "R" + DEFAULT_LETTERS[10:]
ISO_NAMES = (*DEFAULT_NAMES[:9], "ARG", *DEFAULT_NAMES[10:])
ISO = spec(
    isoform_edits=((10, 10, "R"),),
    names=ISO_NAMES,
    letters=ISO_LETTERS,
    mmcif_isoform="P00918-2",
    rcsb_isoform="P00918-2",
)
ISO_MUTATED = spec(
    isoform_edits=((10, 10, "R"),),
    names=ISO_NAMES,
    letters=ISO_LETTERS,
    mmcif_isoform="P00918-2",
    rcsb_isoform="P00918-2",
    typed_diffs=(("ARG", "LEU", 10, 10, "ENGINEERED MUTATION"),),
    rcsb_mutation_count=1,
)
SUB_LETTERS = DEFAULT_LETTERS[:5] + "A" + DEFAULT_LETTERS[6:]
SUB_NAMES = (*DEFAULT_NAMES[:5], "ALA", *DEFAULT_NAMES[6:])
SUB = spec(
    names=SUB_NAMES,
    letters=SUB_LETTERS,
    typed_diffs=(("ALA", "GLY", 6, 6, "ENGINEERED MUTATION"),),
    rcsb_mutation_count=1,
)
INSERT_NAMES = (*DEFAULT_NAMES[3:7], "TRP", *DEFAULT_NAMES[7:])
INSERT_LETTERS = DEFAULT_LETTERS[3:7] + "W" + DEFAULT_LETTERS[7:]
INSERT = spec(
    names=INSERT_NAMES,
    letters=INSERT_LETTERS,
    numbering=tuple((101 + offset, "") for offset in range(len(INSERT_NAMES))),
    missing_atoms=(),
    alternates=(),
    unobs_listed=None,
    mmcif_regions=(),
    rcsb_regions=(),
)
TAIL_NAMES = (*DEFAULT_NAMES, "TRP")
TAIL_LETTERS = DEFAULT_LETTERS + "W"
TAIL = spec(
    names=TAIL_NAMES,
    letters=TAIL_LETTERS,
    numbering=tuple((101 + offset, "") for offset in range(len(TAIL_NAMES))),
    missing_atoms=(),
    alternates=(),
    unobs_listed=None,
    mmcif_regions=(),
    rcsb_regions=(),
)


def req(
    chain: str = "A", target: str = ACCESSION, pair: str = PAIR_ONE, site=()
) -> ReceptorRequest:
    return ReceptorRequest(pair, PDB_ID, target, chain, tuple(site))


def record_for(tmp_path, sp: Spec | None = None, *, species: str = "Homo_sapiens", **kwargs):
    out = freeze(tmp_path, sp or BASE)
    return assess([kwargs.get("request", req())], out, species=species).records[0]


# --- the fitting chain --------------------------------------------------------------------------
def test_a_fitting_chain_is_described_and_left_for_review(tmp_path):
    out = freeze(tmp_path, BASE)
    result = assess([req()], out, species="Homo_sapiens")
    record = result.records[0]
    assert schema_problems("receptor_record", record) == []
    assert record["receptor_id"] == receptor_id(
        pdb_id=PDB_ID, entity_id="1", label_asym_id="A", target_uniprot=ACCESSION
    )
    assert record["eligibility_status"] == "needs_review"
    assert record["issue_codes"] == ["no_decision_recorded", "terminal_extension"]
    assert record["checks"] == {
        "species": "consistent",
        "target": "declared",
        "isoform": "consistent",
        "source_organism": "consistent",
        "sequence": "consistent",
        "alignment": "consistent",
        "mutation_count": "consistent",
        "numbering": "consistent",
        "observation": "consistent",
        "site": "not_declared",
    }
    assert record["decision_source"] == "not_recorded"
    assert record["decision_ref"] == ""
    assert record["rules_version"] == ""
    assert record["reviewer"] == ""
    assert record["reason_codes"] == []
    assert record["notes"] == [
        "construct: entity residues 1-3 (GSG) are paired with no P00918 residue (n_terminal)"
    ]
    assert record["entry"] == {
        "pdb_id": PDB_ID,
        "title": "Synthetic entry",
        "methods": ["X-RAY DIFFRACTION"],
        "resolution_angstrom": 1.8,
        "initial_release_date": "2026-01-02",
        "revision_date": "2026-03-04",
    }
    assert record["chain"] == {
        "entity_id": "1",
        "label_asym_id": "A",
        "auth_asym_id": "A",
        "description": "Synthetic protein",
        "sequence_length": 20,
        "sequence_sha256": sequence_sha256(DEFAULT_LETTERS),
        "copies": ["A"],
    }
    assert record["assemblies"] == [
        {
            "id": "1",
            "oligomeric_details": "monomeric",
            "oligomeric_count": 1,
            "includes_chain": True,
        }
    ]
    assert record["ligands"] == [
        {"comp_id": "LIG", "name": "synthetic ligand", "auth_asym_ids": ["A"]}
    ]
    assert record["reference"] == {
        "uniprot_accession": ACCESSION,
        "sequence_id": ACCESSION,
        "reviewed": True,
        "organism": "Homo sapiens",
        "ncbi_taxonomy_id": 9606,
        "sequence_length": 20,
        "sequence_sha256": sequence_sha256(REFERENCE),
    }
    assert record["declarations"] == [
        {
            "source": "mmcif",
            "accessions": [ACCESSION],
            "isoform": None,
            "source_organism": "Homo sapiens",
            "regions": [{"entity_beg_seq_id": 4, "uniprot_beg": 4, "length": 17}],
            "mutation_count": 0,
        },
        {
            "source": "rcsb",
            "accessions": [ACCESSION],
            "isoform": None,
            "source_organism": "Homo sapiens",
            "regions": [{"entity_beg_seq_id": 4, "uniprot_beg": 4, "length": 17}],
            "mutation_count": 0,
        },
    ]
    assert record["alignment"] == {
        "segments": [{"entity_beg_seq_id": 4, "uniprot_beg": 4, "length": 17}],
        "substitutions": [],
        "substitution_count": 0,
        "entity_insertions": [
            {"beg_seq_id": 1, "end_seq_id": 3, "location": "n_terminal", "sequence": "GSG"}
        ],
        "uniprot_absent": [{"beg": 1, "end": 3, "location": "n_terminal"}],
        "aligned_entity_residues": 17,
        "covered_reference_positions": 17,
    }
    assert record["observation"] == {
        "observed_residues": 19,
        "unobserved": [{"beg_seq_id": 12, "end_seq_id": 12}],
        "alternate_location_residues": 1,
    }
    assert record["site"] is None

    rows = result.residue_map
    assert len(rows) == 20
    assert all(schema_problems("residue_map_row", row) == [] for row in rows)
    assert all(list(row) == list(RESIDUE_MAP_COLUMNS) for row in rows)
    assert [row["seq_id"] for row in rows] == [str(number) for number in range(1, 21)]
    assert all(
        row["receptor_id"] == record["receptor_id"] and row["pair_id"] == PAIR_ONE for row in rows
    )
    by_seq = {int(row["seq_id"]): row for row in rows}
    assert by_seq[1]["relation"] == "entity_only"
    assert by_seq[1]["uniprot_position"] == "" and by_seq[1]["uniprot_residue"] == ""
    assert by_seq[1]["residue"] == "GLY" and by_seq[1]["auth_seq_num"] == "101"
    assert by_seq[4]["relation"] == "match" and by_seq[4]["uniprot_position"] == "4"
    assert by_seq[10]["auth_seq_num"] == "109" and by_seq[10]["ins_code"] == "A"
    assert by_seq[12]["observed"] == "false" and by_seq[12]["relation"] == "match"
    assert by_seq[16]["residue"] == "SEP" and by_seq[16]["uniprot_residue"] == "S"
    assert by_seq[20]["auth_seq_num"] == "119" and by_seq[20]["uniprot_position"] == "20"

    summary = result.summary
    assert summary["receptors"] == 1 and summary["pairs"] == 1 and summary["entries"] == 1
    assert summary["statuses"] == {
        "included": 0,
        "excluded": 0,
        "needs_review": 1,
        "not_applicable": 0,
    }
    assert summary["checks"]["alignment"] == {"consistent": 1, "differs": 0, "undeclared": 0}
    assert summary["issue_counts"]["no_decision_recorded"] == 1
    assert summary["issue_counts"]["terminal_extension"] == 1
    assert summary["sites"] == {"declared": 0, "observed": 0, "attention": 0}
    assert summary["residue_map_rows"] == 20
    assert summary["rules_version"] == RULE_VERSION


def test_the_order_of_requests_does_not_change_the_output(tmp_path):
    out = freeze(tmp_path, BASE)
    first = req(pair=PAIR_ONE)
    second = req(pair=PAIR_TWO)
    one = assess([first, second], out, species="Homo_sapiens")
    two = assess([second, first], out, species="Homo_sapiens")
    assert one.records == two.records
    assert one.residue_map == two.residue_map
    assert one.summary == two.summary
    assert [record["pair_id"] for record in one.records] == [PAIR_ONE, PAIR_TWO]
    assert [row["pair_id"] for row in one.residue_map[:20]] == [PAIR_ONE] * 20


def test_no_requests_give_an_empty_assessment(tmp_path):
    result = assess([], tmp_path / "not-opened", species="Homo_sapiens")
    assert result.records == [] and result.residue_map == []
    assert result.summary["receptors"] == 0 and result.summary["residue_map_rows"] == 0


def test_the_same_receptor_request_twice_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    with pytest.raises(InputError, match="requested twice"):
        assess([req(), req()], out, species="Homo_sapiens")


def test_an_unsupported_species_is_refused(tmp_path):
    with pytest.raises(InputError, match="unsupported species") as caught:
        assess([req()], tmp_path, species="Rattus_norvegicus")
    assert caught.value.details == ["supported: Homo_sapiens, Mus_musculus"]


# --- chains are never substituted ---------------------------------------------------------------
def test_a_chain_missing_from_the_entry_is_refused_without_substitution(tmp_path):
    out = freeze(tmp_path, BASE)
    with pytest.raises(InputError) as caught:
        assess([req(chain="Z")], out, species="Homo_sapiens")
    assert "chain 'Z' is not a protein chain of the entry" in caught.value.message
    assert "rnp does not substitute another chain" in caught.value.message
    assert caught.value.details == ["protein chains of the entry: A (entity 1)"]


def test_a_chain_that_names_two_label_chains_is_refused(tmp_path):
    out = freeze(tmp_path, spec(extra_chains=(("B", "A"),)))
    with pytest.raises(InputError, match="author chain 'A' names 2 chains"):
        assess([req(chain="A")], out, species="Homo_sapiens")


def test_a_second_copy_of_the_entity_is_its_own_receptor(tmp_path):
    out = freeze(tmp_path, spec(extra_chains=(("B", "B"),)))
    result = assess([req(), req(chain="B", pair=PAIR_TWO)], out, species="Homo_sapiens")
    first, second = result.records
    assert first["chain"]["label_asym_id"] == "A" and first["chain"]["auth_asym_id"] == "A"
    assert second["chain"]["label_asym_id"] == "B" and second["chain"]["auth_asym_id"] == "B"
    assert first["chain"]["copies"] == ["A", "B"] and second["chain"]["copies"] == ["A", "B"]
    assert first["receptor_id"] != second["receptor_id"]
    assert second["alignment"] == first["alignment"]
    assert second["checks"]["alignment"] == "consistent"
    assert [row["label_asym_id"] for row in result.residue_map] == ["A"] * 20 + ["B"] * 20


def test_a_wrong_species_makes_the_receptor_not_applicable(tmp_path):
    record = record_for(tmp_path, species="Mus_musculus")
    assert record["species"] == "Mus_musculus"
    assert record["checks"]["species"] == "mismatch"
    assert record["eligibility_status"] == "not_applicable"
    assert record["decision_source"] == "not_recorded"
    assert "species_mismatch" in record["issue_codes"]
    assert "no_decision_recorded" in record["issue_codes"]
    assert (
        "species: the pair is for Mus musculus, UniProt P00918 is Homo sapiens" in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


# --- target and isoform -------------------------------------------------------------------------
def test_a_target_no_frozen_file_declares_is_reported(tmp_path):
    record = record_for(tmp_path, spec(mmcif_ref=False, rcsb_ref=False))
    assert record["checks"]["target"] == "undeclared"
    assert record["checks"]["alignment"] == "undeclared"
    assert record["eligibility_status"] == "needs_review"
    assert record["issue_codes"] == [
        "no_decision_recorded",
        "target_undeclared",
        "terminal_extension",
    ]
    assert "target: no frozen record names a UniProt accession for entity 1" in record["notes"]
    assert record["declarations"] == [
        {
            "source": "rcsb",
            "accessions": [],
            "isoform": None,
            "source_organism": "Homo sapiens",
            "regions": [],
            "mutation_count": 0,
        }
    ]
    assert schema_problems("receptor_record", record) == []


def test_a_declared_target_that_is_another_protein_makes_the_receptor_not_applicable(tmp_path):
    record = record_for(tmp_path, spec(mmcif_accession="P07751", rcsb_accession="P07751"))
    assert record["checks"]["target"] == "mismatch"
    assert record["eligibility_status"] == "not_applicable"
    assert "target_mismatch" in record["issue_codes"]
    assert (
        "target: mmcif names P07751 and rcsb names P07751; the pair targets P00918"
        in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_declarations_naming_two_targets_are_reported_as_a_conflict(tmp_path):
    record = record_for(tmp_path, spec(mmcif_accession="P07751", rcsb_accession="P00918"))
    assert record["checks"]["target"] == "conflict"
    assert record["eligibility_status"] == "needs_review"
    assert "declared_accessions_conflict" in record["issue_codes"]
    assert "target_mismatch" not in record["issue_codes"]
    assert (
        "target: mmcif names P07751 and rcsb names P00918; the pair targets P00918"
        in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_a_construct_matching_the_target_isoform_aligns_without_substitutions(tmp_path):
    record = record_for(tmp_path, ISO, request=req(target="P00918-2"))
    assert record["target_uniprot"] == "P00918-2"
    assert record["reference"]["uniprot_accession"] == "P00918"
    assert record["reference"]["sequence_id"] == "P00918-2"
    assert record["reference"]["sequence_length"] == 20
    assert record["reference"]["sequence_sha256"] == sequence_sha256("ACDEFGHIKRMNPQRSTVWY")
    assert record["checks"]["isoform"] == "consistent"
    assert record["checks"]["alignment"] == "consistent"
    assert record["checks"]["mutation_count"] == "consistent"
    assert record["alignment"]["substitution_count"] == 0
    assert record["issue_codes"] == ["no_decision_recorded", "terminal_extension"]
    assert record["eligibility_status"] == "needs_review"
    assert schema_problems("receptor_record", record) == []


def test_a_pair_targeting_the_canonical_sequence_is_told_the_construct_is_another_isoform(
    tmp_path,
):
    record = record_for(tmp_path, ISO_MUTATED)
    assert record["checks"]["isoform"] == "differs"
    assert "isoform_mismatch" in record["issue_codes"]
    assert record["alignment"]["substitution_count"] == 1
    assert record["alignment"]["substitutions"] == [
        {
            "entity_seq_id": 10,
            "auth_seq_num": 109,
            "ins_code": "A",
            "pdb_residue": "ARG",
            "uniprot_position": 10,
            "uniprot_residue": "L",
        }
    ]
    assert "substitutions_present" in record["issue_codes"]
    assert record["checks"]["mutation_count"] == "consistent"
    assert (
        "isoform: mmcif declares isoform P00918-2, which differs from the canonical sequence at "
        "10, inside the construct" in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_a_target_isoform_nobody_declares_is_reported_as_undeclared(tmp_path):
    sp = spec(
        isoform_edits=((10, 10, "R"),),
        names=ISO_NAMES,
        letters=ISO_LETTERS,
        mmcif_isoform="?",
        rcsb_isoform=None,
    )
    record = record_for(tmp_path, sp, request=req(target="P00918-2"))
    assert record["checks"]["isoform"] == "undeclared"
    assert "isoform_undeclared" in record["issue_codes"]
    assert (
        "isoform: the pair targets P00918-2; no frozen record states which isoform the chain is"
        in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_a_target_isoform_that_the_declarations_contradict_is_reported(tmp_path):
    sp = spec(
        isoform_edits=((10, 10, "R"),),
        names=ISO_NAMES,
        letters=ISO_LETTERS,
        mmcif_isoform="P00918-3",
        rcsb_isoform="P00918-3",
    )
    record = record_for(tmp_path, sp, request=req(target="P00918-2"))
    assert record["checks"]["isoform"] == "differs"
    assert "isoform_mismatch" in record["issue_codes"]
    assert (
        "isoform: the pair targets P00918-2; mmcif declares P00918-3 and rcsb declares P00918-3"
        in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_a_declared_isoform_that_differs_only_outside_the_construct_is_consistent(tmp_path):
    sp = spec(isoform_edits=((2, 2, "W"),), mmcif_isoform="P00918-2", rcsb_isoform="P00918-2")
    record = record_for(tmp_path, sp)
    assert record["checks"]["isoform"] == "consistent"
    assert "isoform_mismatch" not in record["issue_codes"]
    assert (
        "isoform: mmcif declares isoform P00918-2 and rcsb declares isoform P00918-2; those "
        "isoforms differ from the canonical sequence only outside the construct" in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_an_isoform_the_uniprot_record_does_not_describe_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    with pytest.raises(InputError, match="does not describe the sequence of isoform P00918-2"):
        assess([req(target="P00918-2")], out, species="Homo_sapiens")


# --- the declared site --------------------------------------------------------------------------
def test_a_site_residue_is_found_by_author_number_and_insertion_code(tmp_path):
    record = record_for(
        tmp_path,
        request=req(site=(SiteResidue(109, "A", "LEU"), SiteResidue(109, "", "LYS"))),
    )
    assert record["checks"]["site"] == "observed"
    assert record["site"]["status"] == "observed"
    assert record["site"]["residues"] == [
        {
            "auth_seq_num": 109,
            "ins_code": "",
            "declared_residue": "LYS",
            "status": "observed",
            "seq_id": 9,
            "uniprot_position": 9,
            "residue": "LYS",
            "name_matches": True,
        },
        {
            "auth_seq_num": 109,
            "ins_code": "A",
            "declared_residue": "LEU",
            "status": "observed",
            "seq_id": 10,
            "uniprot_position": 10,
            "residue": "LEU",
            "name_matches": True,
        },
    ]
    assert record["issue_codes"] == ["no_decision_recorded", "terminal_extension"]
    assert schema_problems("receptor_record", record) == []


def test_a_site_residue_without_a_declared_name_does_not_judge_the_name(tmp_path):
    record = record_for(tmp_path, request=req(site=(SiteResidue(104),)))
    assert record["site"]["residues"] == [
        {
            "auth_seq_num": 104,
            "ins_code": "",
            "declared_residue": "",
            "status": "observed",
            "seq_id": 4,
            "uniprot_position": 4,
            "residue": "GLU",
            "name_matches": True,
        }
    ]
    assert record["checks"]["site"] == "observed"


def test_a_site_residue_without_coordinates_needs_attention(tmp_path):
    record = record_for(tmp_path, request=req(site=(SiteResidue(111, "", "ASN"),)))
    assert record["site"]["status"] == "attention"
    assert record["checks"]["site"] == "attention"
    assert record["site"]["residues"][0]["status"] == "unobserved"
    assert record["site"]["residues"][0]["residue"] == "ASN"
    assert record["site"]["residues"][0]["name_matches"] is True
    assert "site_residue_unobserved" in record["issue_codes"]
    assert (
        "site: residue 111 (ASN, entity residue 12) has no coordinates in chain A"
        in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_a_site_residue_declared_under_another_name_needs_attention(tmp_path):
    record = record_for(tmp_path, request=req(site=(SiteResidue(104, "", "ALA"),)))
    assert record["site"]["residues"][0] == {
        "auth_seq_num": 104,
        "ins_code": "",
        "declared_residue": "ALA",
        "status": "observed",
        "seq_id": 4,
        "uniprot_position": 4,
        "residue": "GLU",
        "name_matches": False,
    }
    assert record["site"]["status"] == "attention" and record["checks"]["site"] == "attention"
    assert "site_residue_name_mismatch" in record["issue_codes"]
    assert "site: residue 104 was declared as ALA, the chain has GLU" in record["notes"]


def test_a_site_residue_missing_from_the_chain_is_not_added(tmp_path):
    out = freeze(tmp_path, BASE)
    result = assess([req(site=(SiteResidue(999, "", "HIS"),))], out, species="Homo_sapiens")
    record = result.records[0]
    assert record["site"] == {
        "status": "attention",
        "residues": [
            {
                "auth_seq_num": 999,
                "ins_code": "",
                "declared_residue": "HIS",
                "status": "not_in_chain",
                "seq_id": None,
                "uniprot_position": None,
                "residue": "",
                "name_matches": None,
            }
        ],
    }
    assert record["checks"]["site"] == "attention"
    assert "site_residue_not_in_chain" in record["issue_codes"]
    assert "site: residue 999 is not in chain A of 9ZZZ; rnp does not add it" in record["notes"]
    assert len(result.residue_map) == 20
    assert "999" not in {row["auth_seq_num"] for row in result.residue_map}
    assert schema_problems("receptor_record", record) == []


def test_several_site_residues_are_checked_one_by_one(tmp_path):
    record = record_for(
        tmp_path,
        request=req(
            site=(
                SiteResidue(104, "", "GLU"),
                SiteResidue(999, "", "HIS"),
                SiteResidue(111, "", "ASN"),
            )
        ),
    )
    residues = record["site"]["residues"]
    assert [(item["auth_seq_num"], item["status"]) for item in residues] == [
        (104, "observed"),
        (111, "unobserved"),
        (999, "not_in_chain"),
    ]
    codes = set(record["issue_codes"])
    assert {"site_residue_unobserved", "site_residue_not_in_chain"} <= codes
    assert "site_residue_name_mismatch" not in codes
    assert record["site"]["status"] == "attention"
    assert schema_problems("receptor_record", record) == []


# --- declarations that disagree with the sequences ----------------------------------------------
def test_a_declared_sequence_that_differs_from_the_mmcif_is_reported(tmp_path):
    record = record_for(tmp_path, spec(rcsb_sequence="A" + DEFAULT_LETTERS[1:]))
    assert record["checks"]["sequence"] == "differs"
    assert "declared_sequence_disagrees" in record["issue_codes"]
    assert (
        "sequence: the RCSB entity sequence differs from the mmCIF sequence at residue 1 "
        "(mmCIF 20, RCSB 20 residues)" in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_a_declared_alignment_that_differs_from_the_sequences_is_reported(tmp_path):
    record = record_for(tmp_path, spec(mmcif_regions=((4, 5, 17),), rcsb_regions=((4, 5, 17),)))
    assert record["checks"]["alignment"] == "differs"
    assert "declared_alignment_disagrees" in record["issue_codes"]
    assert (
        "alignment: mmcif pairs entity residue 4 with UniProt 5; the sequences give 4"
        in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_a_declared_mutation_count_that_differs_from_the_sequences_is_reported(tmp_path):
    record = record_for(tmp_path, spec(rcsb_mutation_count=2))
    assert record["checks"]["mutation_count"] == "differs"
    assert "declared_mutation_count_disagrees" in record["issue_codes"]
    assert "mutation count: mmcif labels 0 engineered, rcsb reports 2" in record["notes"]
    assert schema_problems("receptor_record", record) == []


def test_a_substitution_in_the_construct_is_derived_and_counted(tmp_path):
    out = freeze(tmp_path, SUB)
    result = assess([req()], out, species="Homo_sapiens")
    record = result.records[0]
    assert record["alignment"]["substitution_count"] == 1
    assert record["alignment"]["substitutions"] == [
        {
            "entity_seq_id": 6,
            "auth_seq_num": 106,
            "ins_code": "",
            "pdb_residue": "ALA",
            "uniprot_position": 6,
            "uniprot_residue": "G",
        }
    ]
    assert record["checks"]["mutation_count"] == "consistent"
    assert "substitutions_present" in record["issue_codes"]
    assert "declared_mutation_count_disagrees" not in record["issue_codes"]
    assert "substitutions: ALA 106 (entity residue 6) for UniProt 6 G" in record["notes"]
    row = {item["seq_id"]: item for item in result.residue_map}["6"]
    assert row["relation"] == "substitution"
    assert row["residue"] == "ALA" and row["uniprot_residue"] == "G"
    assert row["uniprot_position"] == "6"
    assert schema_problems("receptor_record", record) == []


def test_a_difference_row_without_a_reference_residue_is_not_a_mutation(tmp_path):
    record = record_for(tmp_path, spec(mmcif_diffs=(("ALA", "?"),)))
    assert record["checks"]["mutation_count"] == "consistent"
    assert "declared_mutation_count_disagrees" not in record["issue_codes"]
    assert record["declarations"][0]["mutation_count"] == 0


def test_declared_numbering_that_differs_from_the_scheme_is_reported(tmp_path):
    numbering = list(BASE.author_labels)
    numbering[3] = "204"
    record = record_for(tmp_path, spec(rcsb_numbering=tuple(numbering)))
    assert record["checks"]["numbering"] == "differs"
    assert "numbering_disagrees" in record["issue_codes"]
    assert "numbering: RCSB numbers entity residue 4 '204', the mmCIF says '104'" in record["notes"]
    assert schema_problems("receptor_record", record) == []


def test_an_unobserved_list_that_differs_from_the_coordinates_is_reported(tmp_path):
    record = record_for(tmp_path, spec(unobs_listed=(13,)))
    assert record["checks"]["observation"] == "differs"
    assert "unobserved_declaration_disagrees" in record["issue_codes"]
    assert (
        "observation: the entry lists residues 13 as unobserved or at zero occupancy; the "
        "coordinates lack 12" in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_an_entry_without_an_unobserved_list_leaves_observation_undeclared(tmp_path):
    record = record_for(tmp_path, spec(unobs_listed=None))
    assert record["checks"]["observation"] == "undeclared"
    assert "unobserved_declaration_disagrees" not in record["issue_codes"]
    assert schema_problems("receptor_record", record) == []


def test_zero_occupancy_atoms_are_not_observed(tmp_path):
    record = record_for(tmp_path, spec(missing_atoms=(), zero_occupancy=(12,)))
    assert record["observation"] == {
        "observed_residues": 19,
        "unobserved": [{"beg_seq_id": 12, "end_seq_id": 12}],
        "alternate_location_residues": 1,
    }
    assert record["checks"]["observation"] == "consistent"


def test_a_declared_source_organism_that_differs_from_uniprot_is_reported(tmp_path):
    record = record_for(tmp_path, spec(mmcif_organism="Mus musculus", rcsb_organism="Mus musculus"))
    assert record["checks"]["source_organism"] == "differs"
    assert "source_organism_disagrees" in record["issue_codes"]
    assert (
        "source organism: the entry declares Mus musculus, UniProt P00918 is Homo sapiens"
        in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_an_undeclared_source_organism_leaves_the_check_undeclared(tmp_path):
    record = record_for(tmp_path, spec(mmcif_organism=None, rcsb_organism=None))
    assert record["checks"]["source_organism"] == "undeclared"
    assert "source_organism_disagrees" not in record["issue_codes"]


# --- tags, linkers and the ends of the construct -------------------------------------------------
def test_an_internal_insertion_is_reported(tmp_path):
    record = record_for(tmp_path, INSERT)
    alignment = record["alignment"]
    assert alignment["segments"] == [
        {"entity_beg_seq_id": 1, "uniprot_beg": 4, "length": 4},
        {"entity_beg_seq_id": 6, "uniprot_beg": 8, "length": 13},
    ]
    assert alignment["entity_insertions"] == [
        {"beg_seq_id": 5, "end_seq_id": 5, "location": "internal", "sequence": "W"}
    ]
    assert alignment["substitutions"] == []
    assert record["checks"]["alignment"] == "undeclared"
    assert "internal_insertion" in record["issue_codes"]
    assert "terminal_extension" not in record["issue_codes"]
    assert (
        "construct: entity residues 5-5 (W) are paired with no P00918 residue (internal)"
        in record["notes"]
    )
    assert schema_problems("receptor_record", record) == []


def test_a_c_terminal_extension_is_located_at_the_c_terminus(tmp_path):
    record = record_for(tmp_path, TAIL)
    assert record["alignment"]["entity_insertions"] == [
        {"beg_seq_id": 1, "end_seq_id": 3, "location": "n_terminal", "sequence": "GSG"},
        {"beg_seq_id": 21, "end_seq_id": 21, "location": "c_terminal", "sequence": "W"},
    ]
    assert "terminal_extension" in record["issue_codes"]
    assert "internal_insertion" not in record["issue_codes"]
    assert schema_problems("receptor_record", record) == []


@pytest.mark.parametrize("token", ["?", "."])
def test_missing_occupancy_cannot_establish_site_observation(tmp_path, monkeypatch, token):
    text = receptor_support.cif_text(BASE).replace("4 ? 1.00 104", f"4 ? {token} 104")
    monkeypatch.setattr(receptor_support, "cif_text", lambda _: text)
    record = record_for(tmp_path, request=req(site=[SiteResidue(104, "", "GLU")]))
    assert record["site"]["residues"][0]["status"] == "unobserved"
    assert record["checks"]["site"] == "attention"
    assert "site_residue_unobserved" in record["issue_codes"]


@pytest.mark.parametrize(
    ("original", "changed", "reason"),
    [
        ("4 ? 1.00 104", "4 ? garbage 104", "occupancy"),
        ("4 ? 1.00 104", "4 ? inf 104", "occupancy"),
        ("4 ? 1.00 104", "4 ? NaN 104", "occupancy"),
        ("4 ? 1.00 104", "4 ? -0.1 104", "occupancy"),
        ("GLU A 4", "TRP A 4", "label_comp_id"),
        ("GLU A 4", "? A 4", "label_comp_id"),
        ("A 1 12 111 111", "A 1 12 ? ?", "no author number"),
        ("A 1 10 109 109", "A 1 10 ? ?", "no author number"),
    ],
)
def test_unreliable_chain_evidence_is_refused(tmp_path, monkeypatch, original, changed, reason):
    sp = spec(omit_polymer_entity=True)
    text = receptor_support.cif_text(sp)
    assert original in text
    monkeypatch.setattr(receptor_support, "cif_text", lambda _: text.replace(original, changed))
    with pytest.raises(InputError, match=reason):
        record_for(tmp_path, sp, request=req(site=[SiteResidue(104, "", "GLU"), SiteResidue(111)]))


@pytest.mark.parametrize(("left", "right"), [("2", "3"), ("3", "2")])
def test_one_matching_isoform_cannot_cancel_a_conflict(tmp_path, left, right):
    sp = replace(ISO, mmcif_isoform=f"P00918-{left}", rcsb_isoform=f"P00918-{right}")
    record = record_for(tmp_path, sp, request=req(target="P00918-2"))
    assert record["checks"]["isoform"] == "differs"
    assert "isoform_mismatch" in record["issue_codes"]
    assert record["eligibility_status"] == "needs_review"
    assert any(
        f"mmcif declares P00918-{left} and rcsb declares P00918-{right}" in note
        for note in record["notes"]
    )


@pytest.mark.parametrize(("species", "taxon"), [("Homo_sapiens", 10090), ("Mus_musculus", 9606)])
def test_matching_species_name_cannot_cancel_taxon_mismatch(tmp_path, species, taxon):
    sp = spec(uniprot_organism=species.replace("_", " "), taxon_id=taxon)
    record = record_for(tmp_path, sp, species=species)
    assert record["checks"]["species"] == "mismatch"
    assert record["eligibility_status"] == "not_applicable"
    assert "species_mismatch" in record["issue_codes"]
    assert any(str(taxon) in note for note in record["notes"])


def test_mouse_name_and_taxon_agree(tmp_path):
    sp = spec(uniprot_organism="Mus musculus", taxon_id=10090)
    record = record_for(tmp_path, sp, species="Mus_musculus")
    assert record["checks"]["species"] == "consistent"


def test_conflicting_isoforms_also_flagged_for_canonical_target(tmp_path):
    sp = spec(isoform_edits=((2, 2, "W"),), mmcif_isoform="P00918-2", rcsb_isoform="P00918")
    record = record_for(tmp_path, sp)
    assert record["checks"]["isoform"] == "differs"
    assert "isoform_mismatch" in record["issue_codes"]
