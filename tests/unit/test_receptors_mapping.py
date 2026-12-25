"""The parts of the receptor check that read one file: mmCIF, UniProt, numbering and alignment.

Synthetic records come from ``receptor_support``; no file of a real entry is used.
"""

from __future__ import annotations

import json

import pytest
from receptor_support import BASE, REFERENCE, cif_text, spec, uniprot_text

from rnp.errors import InputError
from rnp.receptors import (
    RELATIONS,
    RESIDUE_MAP_COLUMNS,
    ReceptorRequest,
    SiteResidue,
    align,
    normalize_request,
    receptor_id,
)
from rnp.receptors.frozen import WANTED
from rnp.receptors.mapping import (
    chain_of,
    polymer_entities,
    residue_map_rows,
    scheme_chains,
    unobserved_declaration,
)
from rnp.receptors.mmcif import MmcifError, missing, read_mmcf
from rnp.receptors.model import ranges, sequence_sha256
from rnp.receptors.uniprot import isoform_sequence, uniprot_facts


def block_of(record=None):
    return read_mmcf(cif_text(record or BASE), WANTED)


# --- the mmCIF reader ---------------------------------------------------------------------------
def test_a_quoted_value_that_looks_like_a_tag_stays_a_value():
    text = "data_X\nloop_\n_a.b\n_a.c\n'_other.tag' 2\n#\n"
    block = read_mmcf(text)
    assert block.rows("a") == [{"b": "_other.tag", "c": "2"}]


def test_a_semicolon_field_is_one_value():
    text = "data_X\n_struct.title\n;line one\nline two\n;\n#\n"
    block = read_mmcf(text)
    assert block.value("struct", "title") == "line one\nline two"


def test_only_the_requested_categories_and_tags_are_kept():
    full = read_mmcf(cif_text(BASE), WANTED)
    assert full.value("struct", "title") == "Synthetic entry"
    assert full.has("entity") and full.has("atom_site") and full.has("struct_ref")
    partial = read_mmcf(cif_text(BASE), {"struct": ("title",)})
    assert partial.value("struct", "title") == "Synthetic entry"
    assert not partial.has("entity") and not partial.has("atom_site")


def test_only_question_mark_and_dot_are_missing_values():
    assert missing("?") and missing(".")
    assert not missing("") and not missing("ATOM") and not missing("Sept")


@pytest.mark.parametrize(
    "text,message",
    [
        ("value only\n", "before any data block"),
        ("data_X\nloop_\n1\n", "loop_ without column names"),
        ("data_X\nloop_\n_a.b\n_b.c\n1 2\n", "must name exactly one category"),
        ("data_X\nloop_\n_a.b\n_a.c\n1\n", "loop _a has 1 values for 2 columns"),
        ("data_X\n_a.b\n1\n_a.b\n2\n", "_a.b is given twice"),
        ("data_X\n_a.b\n", "_a.b has no value"),
        ("data_X\n_struct.title\n'unterminated\n", "quoted string does not end"),
    ],
)
def test_malformed_mmcif_names_the_problem(text, message):
    with pytest.raises(MmcifError, match=message):
        read_mmcf(text)


def test_a_loop_ends_at_a_reserved_word():
    block = read_mmcf("data_X\nloop_\n_a.b\n1\nstop_\n")
    assert block.rows("a") == [{"b": "1"}]


# --- requests and identifiers -------------------------------------------------------------------
def test_a_request_is_normalized_to_its_canonical_form():
    request = ReceptorRequest(
        " PAIR-0000000000a1 ",
        "9zzz",
        "p00918-2",
        " A ",
        (SiteResidue(109, "a", "leu"),),
    )
    assert normalize_request(request) == ReceptorRequest(
        "PAIR-0000000000a1",
        "9ZZZ",
        "P00918-2",
        "A",
        (SiteResidue(109, "A", "LEU"),),
    )


@pytest.mark.parametrize(
    "given,needle",
    [
        (ReceptorRequest("PAIR-1", "9ZZZ", "P00918", "A"), "pair_id"),
        (ReceptorRequest("PAIR-0000000000a1", "9ZZ", "P00918", "A"), "PDB ID"),
        (ReceptorRequest("PAIR-0000000000a1", "9ZZZ", "P0091", "A"), "target_uniprot"),
        (ReceptorRequest("PAIR-0000000000a1", "9ZZZ", "P00918", "A B"), "chain"),
        (
            ReceptorRequest("PAIR-0000000000a1", "9ZZZ", "P00918", "A", (SiteResidue(True),)),
            "auth_seq_num",
        ),
        (
            ReceptorRequest("PAIR-0000000000a1", "9ZZZ", "P00918", "A", (SiteResidue(104, "AB"),)),
            "ins_code",
        ),
        (
            ReceptorRequest(
                "PAIR-0000000000a1", "9ZZZ", "P00918", "A", (SiteResidue(104, "", "H"),)
            ),
            "not a residue name",
        ),
        (
            ReceptorRequest(
                "PAIR-0000000000a1",
                "9ZZZ",
                "P00918",
                "A",
                (SiteResidue(104), SiteResidue(104)),
            ),
            "declared twice",
        ),
    ],
)
def test_a_bad_request_is_refused_with_every_reason(given, needle):
    with pytest.raises(InputError) as caught:
        normalize_request(given)
    assert caught.value.exit_code == 2
    assert any(needle in item for item in [caught.value.message, *caught.value.details])


def test_every_reason_of_a_bad_request_is_listed():
    given = ReceptorRequest("PAIR-1", "bad", "nope", "A B")
    with pytest.raises(InputError) as caught:
        normalize_request(given)
    assert caught.value.message.startswith("invalid receptor request")
    assert len(caught.value.details) == 4


def test_receptor_id_is_content_derived_and_depends_on_every_part():
    base = receptor_id(pdb_id="9ZZZ", entity_id="1", label_asym_id="A", target_uniprot="P00918")
    assert base.startswith("REC-") and len(base) == 16
    variants = [
        receptor_id(pdb_id="9ZZY", entity_id="1", label_asym_id="A", target_uniprot="P00918"),
        receptor_id(pdb_id="9ZZZ", entity_id="2", label_asym_id="A", target_uniprot="P00918"),
        receptor_id(pdb_id="9ZZZ", entity_id="1", label_asym_id="B", target_uniprot="P00918"),
        receptor_id(pdb_id="9ZZZ", entity_id="1", label_asym_id="A", target_uniprot="P00918-2"),
    ]
    assert base not in variants and len(set(variants)) == 4


def test_sequence_hash_ignores_whitespace():
    assert sequence_sha256("ACD EF") == sequence_sha256("ACDEF")


def test_ranges_are_maximal_and_increasing():
    assert ranges([7, 8, 1, 2, 3, 5]) == [(1, 3), (5, 5), (7, 8)]
    assert ranges([]) == []
    assert list(RELATIONS) == ["match", "substitution", "entity_only"]


# --- one chain of one entry ---------------------------------------------------------------------
def test_the_default_entry_is_read_as_one_polymer_entity_and_chain():
    block = block_of()
    entities = polymer_entities(block, "9ZZZ")
    assert len(entities) == 1
    entity = entities[0]
    assert entity.entity_id == "1"
    assert entity.description == "Synthetic protein"
    assert entity.names == BASE.names
    assert entity.letters == BASE.letters
    assert entity.sequence_sha256 == sequence_sha256(BASE.letters)
    chain = chain_of(block, entity, "A", "9ZZZ chain A")
    assert chain.auth_asym_id == "A"
    assert chain.sequence == BASE.letters
    assert chain.alternate_locations == 1
    assert [(residue.auth_seq_num, residue.ins_code) for residue in chain.residues] == list(
        BASE.numbering
    )
    assert [residue.seq_id for residue in chain.residues if not residue.observed] == [12]
    found = chain.at(109, "A")
    assert found is not None and found.seq_id == 10 and found.name == "LEU"
    assert chain.at(109, "a").seq_id == 10
    assert chain.at(109).seq_id == 9
    assert chain.at(999) is None


def test_a_second_chain_is_described_from_its_own_rows():
    block = block_of(spec(extra_chains=(("B", "B"),)))
    entity = polymer_entities(block, "9ZZZ")[0]
    assert sorted(scheme_chains(block)) == ["A", "B"]
    first = chain_of(block, entity, "A", "9ZZZ chain A")
    second = chain_of(block, entity, "B", "9ZZZ chain B")
    assert first.auth_asym_id == "A" and second.auth_asym_id == "B"
    assert [residue.observed for residue in second.residues] == [
        residue.observed for residue in first.residues
    ]


def test_the_unobserved_list_is_read_for_the_chain():
    block = block_of()
    assert unobserved_declaration(block, "A") == {12}
    assert unobserved_declaration(block, "B") == set()
    assert unobserved_declaration(block_of(spec(unobs_listed=None)), "A") is None


def test_zero_occupancy_atoms_are_not_observed():
    block = block_of(spec(missing_atoms=(), zero_occupancy=(12,)))
    entity = polymer_entities(block, "9ZZZ")[0]
    chain = chain_of(block, entity, "A", "9ZZZ chain A")
    assert [residue.seq_id for residue in chain.residues if not residue.observed] == [12]


def test_an_entity_sequence_that_disagrees_with_the_polymer_sequence_is_refused():
    block = block_of(spec(letters="GSGA" + BASE.letters[4:]))
    with pytest.raises(InputError, match="_entity_poly and _entity_poly_seq disagree"):
        polymer_entities(block, "9ZZZ")


def test_two_residues_with_the_same_author_number_are_refused():
    numbering = ((101, ""), (101, ""), *BASE.numbering[2:])
    block = block_of(spec(numbering=numbering))
    entity = polymer_entities(block, "9ZZZ")[0]
    with pytest.raises(InputError, match="chain A numbers two residues 101"):
        chain_of(block, entity, "A", "9ZZZ chain A")


def test_pdb_and_auth_numbering_must_agree():
    text = cif_text(BASE).replace("A 1 1 101 101 A ?", "A 1 1 101 999 A ?")
    block = read_mmcf(text, WANTED)
    entity = polymer_entities(block, "9ZZZ")[0]
    with pytest.raises(InputError, match="numbered 101 in pdb_seq_num and 999 in auth_seq_num"):
        chain_of(block, entity, "A", "9ZZZ chain A")


def test_atom_site_numbering_must_agree_with_the_scheme():
    text = cif_text(BASE).replace("ATOM 1 . GLY A 1 ? 1.00 101 A", "ATOM 1 . GLY A 1 ? 1.00 999 A")
    block = read_mmcf(text, WANTED)
    entity = polymer_entities(block, "9ZZZ")[0]
    with pytest.raises(
        InputError,
        match="residue 1 of chain A is 999 in _atom_site but 101 in _pdbx_poly_seq_scheme",
    ):
        chain_of(block, entity, "A", "9ZZZ chain A")


def test_a_chain_without_scheme_rows_is_refused():
    block = block_of()
    entity = polymer_entities(block, "9ZZZ")[0]
    with pytest.raises(InputError, match="numbers chain Z"):
        chain_of(block, entity, "Z", "9ZZZ chain Z")


# --- alignment ----------------------------------------------------------------------------------
@pytest.mark.parametrize(
    "entity,reference,expected",
    [
        ("EFGH", "ACDEFGHIKL", [4, 5, 6, 7]),
        ("GSGEFGH", "ACDEFGHIKL", [None, None, None, 4, 5, 6, 7]),
        ("EFGHAA", "ACDEFGHIKL", [4, 5, 6, 7, None, None]),
        ("EFGQH", "ACDEFGHIKL", [4, 5, 6, None, 7]),
        ("AK", "KA", [2, None]),
    ],
)
def test_alignment_pairs_the_best_colinear_residues(entity, reference, expected):
    assert align(entity, reference) == expected


def test_an_empty_sequence_cannot_be_aligned():
    for left, right in [("", "A"), ("A", "")]:
        with pytest.raises(InputError, match="empty sequence"):
            align(left, right)


# --- the residue map rows -----------------------------------------------------------------------
def test_the_residue_map_has_one_row_per_entity_residue():
    block = block_of()
    entity = polymer_entities(block, "9ZZZ")[0]
    chain = chain_of(block, entity, "A", "9ZZZ chain A")
    pairing = align(chain.sequence, REFERENCE)
    relations = [
        (None if position is None else position, "entity_only" if position is None else "match")
        for position in pairing
    ]
    rows = residue_map_rows(
        receptor="REC-0123456789ab",
        pair="PAIR-0000000000a1",
        pdb_id="9ZZZ",
        chain=chain,
        reference=REFERENCE,
        relations=relations,
    )
    assert len(rows) == len(chain.residues) == 20
    assert all(list(row) == list(RESIDUE_MAP_COLUMNS) for row in rows)
    assert [row["seq_id"] for row in rows] == [str(number) for number in range(1, 21)]
    assert rows[0]["relation"] == "entity_only"
    assert rows[0]["uniprot_position"] == "" and rows[0]["uniprot_residue"] == ""
    assert rows[9]["auth_seq_num"] == "109" and rows[9]["ins_code"] == "A"
    assert rows[11]["observed"] == "false"
    assert rows[15]["residue"] == "SEP" and rows[15]["uniprot_residue"] == "S"
    assert rows[19]["auth_seq_num"] == "119"


# --- UniProt ------------------------------------------------------------------------------------
def test_uniprot_facts_read_sequence_organism_and_review_status():
    entry = json.loads(uniprot_text(BASE))
    assert uniprot_facts(entry, "P00918") == {
        "sequence": REFERENCE,
        "organism": "Homo sapiens",
        "ncbi_taxonomy_id": 9606,
        "reviewed": True,
    }
    unreviewed = json.loads(uniprot_text(spec(reviewed=False)))
    assert uniprot_facts(unreviewed, "P00918")["reviewed"] is False


def test_a_uniprot_record_without_a_usable_sequence_is_refused():
    entry = json.loads(uniprot_text(BASE))
    entry["sequence"]["value"] = "ACD E"
    with pytest.raises(InputError, match="not one-letter text"):
        uniprot_facts(entry, "P00918")
    entry = json.loads(uniprot_text(BASE))
    entry["sequence"]["length"] = 21
    with pytest.raises(InputError, match="sequence.length says 21, the sequence has 20 residues"):
        uniprot_facts(entry, "P00918")
    entry = json.loads(uniprot_text(BASE))
    entry["organism"] = {}
    with pytest.raises(InputError, match="no scientific name"):
        uniprot_facts(entry, "P00918")


def test_an_isoform_sequence_is_the_canonical_one_with_its_edits():
    entry = json.loads(uniprot_text(spec(isoform_edits=((10, 10, "R"), (12, 12, "")))))
    built = isoform_sequence(entry, "P00918", "2", REFERENCE)
    assert built is not None
    sequence, edits = built
    assert edits == ((10, 10), (12, 12))
    assert sequence == REFERENCE[:9] + "R" + REFERENCE[10:11] + REFERENCE[12:]
    assert len(sequence) == 19


def test_an_isoform_the_record_does_not_describe_is_not_guessed():
    assert isoform_sequence(json.loads(uniprot_text(BASE)), "P00918", "2", REFERENCE) is None
    entry = json.loads(uniprot_text(spec(isoform_edits=((10, 10, "R"),))))
    assert isoform_sequence(entry, "P00918", "3", REFERENCE) is None
    entry["features"][0]["alternativeSequence"]["alternativeSequences"] = ["R", "K"]
    assert isoform_sequence(entry, "P00918", "2", REFERENCE) is None
    entry = json.loads(uniprot_text(spec(isoform_edits=((10, 10, "R"),))))
    entry["comments"][0]["isoforms"][0]["sequenceIds"] = ["VSP_999999"]
    assert isoform_sequence(entry, "P00918", "2", REFERENCE) is None
    out_of_range = json.loads(uniprot_text(spec(isoform_edits=((21, 21, "R"),))))
    assert isoform_sequence(out_of_range, "P00918", "2", REFERENCE) is None
    overlapping = json.loads(uniprot_text(spec(isoform_edits=((10, 11, "RR"), (11, 12, "KK")))))
    assert isoform_sequence(overlapping, "P00918", "2", REFERENCE) is None


@pytest.mark.parametrize("status", [None, "Not described", "Described", "Displayed"])
def test_only_explicit_displayed_isoform_can_reuse_canonical(status):
    entry = json.loads(uniprot_text(spec(isoform_edits=((10, 10, "R"),))))
    isoform = entry["comments"][0]["isoforms"][0]
    isoform["sequenceIds"] = []
    if status:
        isoform["isoformSequenceStatus"] = status
    result = isoform_sequence(entry, "P00918", "2", REFERENCE)
    assert result == ((REFERENCE, ()) if status == "Displayed" else None)


@pytest.mark.parametrize(
    "case", ["original", "duplicate", "ambiguous", "bad_id", "unknown", "missing_edit", "uncertain"]
)
def test_unreliable_isoform_edit_is_refused(case):
    entry = json.loads(uniprot_text(spec(isoform_edits=((10, 10, "R"),))))
    isoforms = entry["comments"][0]["isoforms"]
    feature = entry["features"][0]
    if case == "original":
        feature["alternativeSequence"]["originalSequence"] = "A"
    elif case == "duplicate":
        entry["features"].append(feature)
    elif case == "ambiguous":
        isoforms.append(isoforms[0])
    elif case == "bad_id":
        isoforms[0]["sequenceIds"].append(None)
    elif case == "unknown":
        isoforms[0]["isoformSequenceStatus"] = "Not described"
    elif case == "missing_edit":
        del feature["alternativeSequence"]
    else:
        feature["location"]["start"]["modifier"] = "UNSURE"
    assert isoform_sequence(entry, "P00918", "2", REFERENCE) is None
