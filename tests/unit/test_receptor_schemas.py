"""The receptor record and residue-map row schemas (docs/docking.md, section 3) and their ties.

Every constraint has a good and a bad example. A bad example differs from a good one in the one
thing that is under test, so a constraint that is missing from the schema makes its test fail.
The last tests keep the vocabulary of the schemas and the vocabulary of the library the same.
"""

from __future__ import annotations

import copy
import re

import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema
from rnp.pairs import is_protein_accession
from rnp.receptors import CHECK_NAMES, ISSUE_CODES, RESIDUE_MAP_COLUMNS

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
RECORD = "receptor_record"
ROW = "residue_map_row"


def problems(instance, schema: str) -> list[str]:
    validator = Draft202012Validator(load_schema(schema))
    return [error.message for error in validator.iter_errors(instance)]


def at(record: dict, path: tuple, value):
    """A deep copy of ``record`` with the value at ``path`` replaced."""
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


def without(record: dict, path: tuple):
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return out


def codes(*names: str, undecided: bool = True) -> list[str]:
    return sorted(set(names) | ({"no_decision_recorded"} if undecided else set()))


# --- the schemas --------------------------------------------------------------------------------
@pytest.mark.parametrize("name", [RECORD, ROW])
def test_each_schema_is_a_closed_draft_2020_12_object_with_the_repository_id(name):
    schema = load_schema(name)
    Draft202012Validator.check_schema(schema)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"] == f"{BASE_ID}{name}.schema.json"
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert schema["title"] and schema["description"]


def test_every_object_in_the_record_schema_is_closed():
    fragments = {"if", "then", "else", "contains", "not"}

    def walk(node, where, fragment=False):
        if isinstance(node, dict):
            if node.get("type") == "object" and not fragment:
                assert node.get("additionalProperties") is False, where
                assert node.get("required") == list(node["properties"]), where
            for key, value in node.items():
                walk(value, f"{where}/{key}", fragment or key in fragments)
        elif isinstance(node, list):
            for number, value in enumerate(node):
                walk(value, f"{where}/{number}", fragment)

    walk(load_schema(RECORD), "")


# --- good records -------------------------------------------------------------------------------
REGION = {"entity_beg_seq_id": 1, "uniprot_beg": 21, "length": 40}
OTHER_TARGET = {
    "source": "rcsb",
    "accessions": ["P07751"],
    "isoform": None,
    "source_organism": None,
    "regions": [],
    "mutation_count": None,
}
FILES = {
    "structure": "9ZZZ/9ZZZ.cif",
    "uniprot": "uniprot/P00918.json",
    "rcsb_entry": "9ZZZ/rcsb_entry.json",
    "rcsb_graphql": "9ZZZ/rcsb_graphql.json",
}


def good_record() -> dict:
    return {
        "schema_version": "1.0",
        "construct_review": {
            "alignment_status": "baseline",
            "baseline_segments": [REGION],
            "differences": [],
            "conflict_count": 0,
            "functional_substitutions": [],
            "unresolved": [],
        },
        "receptor_id": "REC-0123456789ab",
        "pair_id": "PAIR-0123456789ab",
        "target_uniprot": "P00918",
        "species": "Homo_sapiens",
        "acquisition": {
            "acquisition_id": "20261224T000000Z_ab12cd34",
            "record_sha256": "a" * 64,
            "files": {role: {"file": file, "sha256": "b" * 64} for role, file in FILES.items()},
        },
        "entry": {
            "pdb_id": "9ZZZ",
            "title": "Synthetic entry",
            "methods": ["X-RAY DIFFRACTION"],
            "resolution_angstrom": 1.8,
            "initial_release_date": "2026-01-02",
            "revision_date": "2026-03-04",
        },
        "chain": {
            "entity_id": "1",
            "label_asym_id": "A",
            "auth_asym_id": "A",
            "description": "Synthetic protein",
            "sequence_length": 40,
            "sequence_sha256": "c" * 64,
            "copies": ["A", "B"],
        },
        "assemblies": [
            {
                "id": "1",
                "oligomeric_details": "dimeric",
                "oligomeric_count": 2,
                "includes_chain": True,
            }
        ],
        "ligands": [{"comp_id": "LIG", "name": "synthetic ligand", "auth_asym_ids": ["C"]}],
        "reference": {
            "uniprot_accession": "P00918",
            "sequence_id": "P00918",
            "reviewed": True,
            "organism": "Homo sapiens",
            "ncbi_taxonomy_id": 9606,
            "sequence_length": 260,
            "sequence_sha256": "d" * 64,
        },
        "declarations": [
            {
                "source": "mmcif",
                "accessions": ["P00918"],
                "isoform": "",
                "source_organism": "Homo sapiens",
                "regions": [REGION],
                "mutation_count": None,
            },
            {
                "source": "rcsb",
                "accessions": ["P00918"],
                "isoform": None,
                "source_organism": "Homo sapiens",
                "regions": [REGION],
                "mutation_count": 0,
            },
        ],
        "alignment": {
            "segments": [REGION],
            "substitutions": [],
            "substitution_count": 0,
            "entity_insertions": [],
            "uniprot_absent": [
                {"beg": 1, "end": 20, "location": "n_terminal"},
                {"beg": 61, "end": 260, "location": "c_terminal"},
            ],
            "aligned_entity_residues": 40,
            "covered_reference_positions": 40,
        },
        "observation": {
            "observed_residues": 40,
            "unobserved": [],
            "alternate_location_residues": 0,
        },
        "site": None,
        "checks": {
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
        },
        "eligibility_status": "needs_review",
        "issue_codes": ["no_decision_recorded"],
        "notes": [],
        "decision_source": "not_recorded",
        "decision_ref": "",
        "rules_version": "",
        "reviewer": "",
        "reason_codes": [],
    }


def recode(record: dict, *names: str) -> dict:
    """Replace every code; an undecided record keeps ``no_decision_recorded``."""
    undecided = record["decision_source"] == "not_recorded"
    return at(record, ("issue_codes",), codes(*names, undecided=undecided))


def _not_applicable(check: str, code: str, record: dict | None = None) -> dict:
    """A record whose species or target is not the pair's, which makes it not applicable."""
    return flagged(record or good_record(), check, "mismatch", code) | {
        "eligibility_status": "not_applicable"
    }


def flagged(record: dict, check: str, value: str, code: str | None) -> dict:
    """Set one check to a value other than ``consistent`` together with the code it stands for."""
    names = [name for name in record["issue_codes"] if name != "no_decision_recorded"]
    return recode(at(record, ("checks", check), value), *(names + ([code] if code else [])))


SUBSTITUTION = {
    "entity_seq_id": 10,
    "auth_seq_num": 30,
    "ins_code": "",
    "pdb_residue": "ALA",
    "uniprot_position": 30,
    "uniprot_residue": "G",
}
TAG = {"beg_seq_id": 1, "end_seq_id": 6, "location": "n_terminal", "sequence": "HHHHHH"}
LINKER = {"beg_seq_id": 20, "end_seq_id": 22, "location": "internal", "sequence": "GSG"}
RECORDED = {
    "decision_source": "recorded",
    "decision_ref": "RDEC-0123456789ab",
    "rules_version": "G10-v1",
    "reviewer": "Researcher",
}


def decided(record: dict, status: str, reasons: list[str], **overrides) -> dict:
    """The record with a recorded decision, optionally with one decision field overridden."""
    out = {**record, **RECORDED, **overrides}
    out["eligibility_status"] = status
    out["reason_codes"] = reasons
    out["issue_codes"] = [name for name in record["issue_codes"] if name != "no_decision_recorded"]
    return out


SITE_RESIDUE = {
    "auth_seq_num": 40,
    "ins_code": "",
    "declared_residue": "HIS",
    "status": "observed",
    "seq_id": 20,
    "uniprot_position": 40,
    "residue": "HIS",
    "name_matches": True,
}
NOT_IN_CHAIN = {
    "auth_seq_num": 99,
    "ins_code": "",
    "declared_residue": "",
    "status": "not_in_chain",
    "seq_id": None,
    "uniprot_position": None,
    "residue": "",
    "name_matches": None,
}


def with_site(record: dict, residues: list[dict], *codes_: str) -> dict:
    status = "observed" if not codes_ else "attention"
    out = at(record, ("site",), {"status": status, "residues": residues})
    out = at(out, ("checks", "site"), status)
    return recode(out, *codes_)


def changed(record: dict, *edits: tuple) -> dict:
    """Apply ``(path, value)`` edits to a copy of ``record``, one after the other."""
    for path, value in edits:
        record = at(record, path, value)
    return record


WITH_SUBSTITUTION = recode(
    changed(
        good_record(),
        (("alignment", "substitutions"), [SUBSTITUTION]),
        (("alignment", "substitution_count"), 1),
        (("declarations", 1, "mutation_count"), 1),
    ),
    "substitutions_present",
)
WITH_TAG = recode(
    changed(good_record(), (("alignment", "entity_insertions"), [TAG])), "terminal_extension"
)
WITH_LINKER = recode(
    changed(good_record(), (("alignment", "entity_insertions"), [LINKER])), "internal_insertion"
)
UNOBSERVED = {"beg_seq_id": 3, "end_seq_id": 4}
WITH_UNOBSERVED = changed(
    good_record(),
    (
        ("observation",),
        {"observed_residues": 38, "unobserved": [UNOBSERVED], "alternate_location_residues": 0},
    ),
)

GOOD = {
    "consistent": good_record(),
    "substitution": WITH_SUBSTITUTION,
    "tag": WITH_TAG,
    "linker": WITH_LINKER,
    "unobserved": WITH_UNOBSERVED,
    "noted": changed(
        good_record(), (("notes",), ["declared alignment differs at entity residue 20"])
    ),
    "species-mismatch": _not_applicable("species", "species_mismatch"),
    "target-undeclared": flagged(
        changed(good_record(), (("declarations",), [])),
        "target",
        "undeclared",
        "target_undeclared",
    ),
    "target-mismatch": _not_applicable(
        "target",
        "target_mismatch",
        record=changed(good_record(), (("declarations",), [OTHER_TARGET])),
    ),
    "target-conflict": flagged(
        changed(good_record(), (("declarations", 1, "accessions"), ["P07751"])),
        "target",
        "conflict",
        "declared_accessions_conflict",
    ),
    "isoform-target": changed(
        good_record(),
        (("target_uniprot",), "P00918-2"),
        (("reference", "sequence_id"), "P00918-2"),
        (("declarations", 0, "isoform"), "2"),
    ),
    "no-resolution": changed(
        good_record(),
        (("entry", "resolution_angstrom"), None),
        (("entry", "methods"), ["SOLUTION NMR"]),
        (("entry", "initial_release_date"), None),
    ),
    "no-ligands-no-assemblies": changed(good_record(), (("ligands",), []), (("assemblies",), [])),
    "recorded-included": decided(WITH_TAG, "included", []),
    "recorded-excluded": decided(WITH_SUBSTITUTION, "excluded", ["active_site_mutated"]),
    "recorded-review": decided(good_record(), "needs_review", ["awaiting_literature"]),
    "site-observed": with_site(good_record(), [SITE_RESIDUE]),
    "site-unobserved": with_site(
        good_record(), [{**SITE_RESIDUE, "status": "unobserved"}], "site_residue_unobserved"
    ),
    "site-not-in-chain": with_site(good_record(), [NOT_IN_CHAIN], "site_residue_not_in_chain"),
    "site-name-mismatch": with_site(
        good_record(),
        [{**SITE_RESIDUE, "residue": "ARG", "name_matches": False}],
        "site_residue_name_mismatch",
    ),
    "site-several": with_site(
        good_record(),
        [
            SITE_RESIDUE,
            {**SITE_RESIDUE, "ins_code": "A", "seq_id": 21, "status": "unobserved"},
        ],
        "site_residue_unobserved",
    ),
}


def holding(path: tuple, *, object_only: bool = False) -> dict:
    """The first good record that has the cell at ``path`` (a dictionary when ``object_only``)."""
    for record in GOOD.values():
        node = record
        try:
            for key in path:
                node = node[key]
        except (KeyError, IndexError, TypeError):
            continue
        if object_only and not isinstance(node, dict):
            continue
        return record
    raise AssertionError(f"no good record has {path}")


@pytest.mark.parametrize("name", sorted(GOOD))
def test_good_records_pass(name):
    assert problems(GOOD[name], RECORD) == []


@pytest.mark.parametrize(
    "check,value,code",
    [
        ("isoform", "differs", "isoform_mismatch"),
        ("isoform", "undeclared", "isoform_undeclared"),
        ("source_organism", "differs", "source_organism_disagrees"),
        ("source_organism", "undeclared", None),
        ("sequence", "differs", "declared_sequence_disagrees"),
        ("sequence", "undeclared", None),
        ("alignment", "differs", "declared_alignment_disagrees"),
        ("alignment", "undeclared", None),
        ("mutation_count", "differs", "declared_mutation_count_disagrees"),
        ("mutation_count", "undeclared", None),
        ("numbering", "differs", "numbering_disagrees"),
        ("numbering", "undeclared", None),
        ("observation", "differs", "unobserved_declaration_disagrees"),
        ("observation", "undeclared", None),
    ],
)
def test_every_check_value_passes_with_its_code(check, value, code):
    assert problems(flagged(good_record(), check, value, code), RECORD) == []


# --- every bad cell changes one thing ------------------------------------------------------------
MALFORMED_IDS = [
    (("receptor_id",), ["", "x", "REC-0123456789AB", "REC-0123456789a", "REC-0123456789abc"]),
    (("pair_id",), ["", "REC-0123456789ab", "PAIR0123456789ab", "PAIR-0123456789AB"]),
    (("decision_ref",), ["x", "RDEC-0123456789AB", "RDEC-0123456789a", "PDEC-0123456789ab"]),
    (("target_uniprot",), ["", "p00918", "P0091", "P009188", "P-2", "P00918-", "P00918-2-3"]),
    (("reference", "sequence_id"), ["", "p00918-2", "P00918-", "P00918-2-3"]),
    (("reference", "uniprot_accession"), ["", "P00918-2", "p00918", "P009188"]),
    (("acquisition", "acquisition_id"), ["", " has space", "a" * 66, "-abc", "a/b"]),
    (("chain", "entity_id"), ["", "one", " 1", "1.0"]),
    (("chain", "label_asym_id"), ["", "A B", "A-B", "A.B"]),
    (("chain", "auth_asym_id"), ["", "A B", "A-B", "A.B"]),
]


@pytest.mark.parametrize(
    "path,values", MALFORMED_IDS, ids=lambda v: "/".join(v) if isinstance(v, tuple) else repr(v)
)
def test_identifier_cells_refuse_malformed_values(path, values):
    for value in values:
        assert problems(at(good_record(), path, value), RECORD), f"{path}: {value!r}"


@pytest.mark.parametrize(
    "path",
    [path for path, _ in MALFORMED_IDS],
    ids=lambda p: "/".join(p),
)
@pytest.mark.parametrize("value", [5, None, True], ids=repr)
def test_identifier_cells_are_strings(path, value):
    assert problems(at(good_record(), path, value), RECORD)


SHA_KEYS = [
    ("acquisition", "record_sha256"),
    *(("acquisition", "files", role, "sha256") for role in FILES),
    ("chain", "sequence_sha256"),
    ("reference", "sequence_sha256"),
]


@pytest.mark.parametrize("path", SHA_KEYS, ids=lambda p: "/".join(p))
@pytest.mark.parametrize("value", ["", "a" * 63, "a" * 65, "A" * 64, "g" * 64, 5], ids=repr)
def test_sha256_cells_refuse_anything_but_64_lower_hex(path, value):
    assert problems(at(good_record(), path, value), RECORD)


@pytest.mark.parametrize("role", sorted(FILES))
@pytest.mark.parametrize("value", ["", "/abs", "C:\\x", "a//b", "../x", "a/../b", "./x", "a\\b"])
def test_frozen_file_paths_are_relative_posix_paths(role, value):
    assert problems(at(good_record(), ("acquisition", "files", role, "file"), value), RECORD)


@pytest.mark.parametrize("value", ["", "9zzz", "9ZZ", "9ZZZZZ", "aZZZ", "9ZZ ", 9, None])
def test_the_pdb_id_is_a_four_character_upper_case_id(value):
    assert problems(at(good_record(), ("entry", "pdb_id"), value), RECORD)


BAD_CELLS = [
    (("schema_version",), "1.1"),
    (("construct_review", "alignment_status"), "unverified"),
    (("construct_review", "baseline_segments"), []),
    (("construct_review", "differences"), [{}]),
    (("construct_review", "functional_substitutions"), [0]),
    (("construct_review", "conflict_count"), -1),
    (("species",), "Homo sapiens"),
    (("species",), "Rattus_norvegicus"),
    (("chain", "sequence_length"), 0),
    (("chain", "sequence_length"), "40"),
    (("chain", "copies"), []),
    (("chain", "copies"), ["A", "A"]),
    (("entry", "methods"), []),
    (("entry", "methods"), ["X-RAY", "X-RAY"]),
    (("entry", "methods"), [""]),
    (("entry", "resolution_angstrom"), 0),
    (("entry", "resolution_angstrom"), -1.5),
    (("entry", "resolution_angstrom"), "1.8"),
    (("entry", "initial_release_date"), "2026-1-2"),
    (("entry", "initial_release_date"), "2026-01-02T00:00:00Z"),
    (("entry", "revision_date"), 20260304),
    (("assemblies", 0, "oligomeric_count"), 0),
    (("assemblies", 0, "oligomeric_count"), "2"),
    (("assemblies", 0, "includes_chain"), "true"),
    (("ligands", 0, "auth_asym_ids"), []),
    (("ligands", 0, "auth_asym_ids"), ["C", "C"]),
    (("ligands", 0, "comp_id"), "LIGAND-WITH-DASH"),
    (("reference", "reviewed"), "yes"),
    (("reference", "organism"), ""),
    (("reference", "ncbi_taxonomy_id"), 0),
    (("reference", "ncbi_taxonomy_id"), "9606"),
    (("declarations",), [good_record()["declarations"][0]] * 3),
    (("declarations", 0, "source"), "uniprot"),
    (("declarations", 0, "accessions"), ["P00918", "P00918"]),
    (("declarations", 0, "isoform"), "P00918-2"),
    (("declarations", 0, "isoform"), "two"),
    (("declarations", 0, "source_organism"), ""),
    (("declarations", 0, "regions"), [REGION, REGION]),
    (("declarations", 0, "mutation_count"), -1),
    (("declarations", 1, "mutation_count"), 1.5),
    (("alignment", "segments"), []),
    (("alignment", "segments", 0, "length"), 0),
    (("alignment", "segments", 0, "entity_beg_seq_id"), 0),
    (("alignment", "segments", 0, "uniprot_beg"), 0),
    (("alignment", "substitution_count"), -1),
    (("alignment", "substitution_count"), "0"),
    (("alignment", "aligned_entity_residues"), 0),
    (("alignment", "covered_reference_positions"), 0),
    (("alignment", "substitutions", 0, "pdb_residue"), "A"),
    (("alignment", "substitutions", 0, "uniprot_residue"), "GLY"),
    (("alignment", "substitutions", 0, "entity_seq_id"), 0),
    (("alignment", "substitutions", 0, "ins_code"), "AB"),
    (("alignment", "entity_insertions", 0, "sequence"), "his6"),
    (("alignment", "entity_insertions", 0, "sequence"), ""),
    (("alignment", "entity_insertions", 0, "location"), "terminal"),
    (("alignment", "entity_insertions", 0, "beg_seq_id"), 0),
    (("alignment", "uniprot_absent", 0, "beg"), 0),
    (("alignment", "uniprot_absent", 0, "location"), "N_terminal"),
    (("observation", "observed_residues"), -1),
    (("observation", "alternate_location_residues"), "0"),
    (("observation", "unobserved", 0, "end_seq_id"), 0),
    (("checks", "species"), "differs"),
    (("checks", "target"), "consistent"),
    (("checks", "site"), "consistent"),
    (("eligibility_status",), "pending"),
    (("notes",), "none"),
    (("notes", 0), ""),
    (("reason_codes",), "none"),
    (("reason_codes", 0), "Active Site"),
    (("reason_codes",), ["a", "a"]),
    (("issue_codes",), ["no_decision_recorded", "no_decision_recorded"]),
    (("issue_codes", 0), "genes_unmapped"),
    (("issue_codes", 0), ""),
    (("site", "residues"), []),
    (("site", "status"), "attention"),
    (("site", "residues", 0, "ins_code"), "AB"),
    (("site", "residues", 0, "declared_residue"), "H"),
    (("site", "residues", 0, "declared_residue"), "hIs"),
    (("site", "residues", 0, "residue"), "his"),
    (("site", "residues", 0, "uniprot_position"), 0),
    (("site", "residues", 0, "seq_id"), 0),
    (("site", "residues", 0, "name_matches"), "yes"),
]


@pytest.mark.parametrize("path,value", BAD_CELLS, ids=lambda v: repr(v))
def test_bad_cells_are_refused(path, value):
    assert problems(at(holding(path), path, value), RECORD)


@pytest.mark.parametrize(
    "changes",
    [
        {"seq_id": None},
        {"residue": ""},
        {"name_matches": None},
    ],
)
def test_a_site_residue_in_the_chain_names_its_residue(changes):
    record = at(GOOD["site-observed"], ("site", "residues", 0), {**SITE_RESIDUE, **changes})
    assert problems(record, RECORD)


@pytest.mark.parametrize(
    "changes",
    [
        {"seq_id": 20},
        {"residue": "HIS"},
        {"name_matches": True},
        {"uniprot_position": 40},
    ],
)
def test_a_site_residue_outside_the_chain_claims_nothing(changes):
    residue = {**NOT_IN_CHAIN, **changes}
    assert problems(at(GOOD["site-not-in-chain"], ("site", "residues", 0), residue), RECORD)


BAD_COMBINATIONS = [
    ("check-without-code", at(good_record(), ("checks", "alignment"), "differs")),
    ("code-without-check", recode(good_record(), "declared_alignment_disagrees")),
    (
        "site-attention-without-site-codes",
        at(
            at(good_record(), ("site",), {"status": "attention", "residues": [SITE_RESIDUE]}),
            ("checks", "site"),
            "attention",
        ),
    ),
    (
        "site-code-without-site",
        recode(good_record(), "site_residue_unobserved"),
    ),
    ("site-null-but-check-observed", at(good_record(), ("checks", "site"), "observed")),
    (
        "site-given-but-check-not-declared",
        at(good_record(), ("site",), {"status": "observed", "residues": [SITE_RESIDUE]}),
    ),
    (
        "site-status-observed-while-a-residue-is-unobserved",
        at(GOOD["site-unobserved"], ("site", "status"), "observed"),
    ),
    ("substitution-code-without-count", recode(good_record(), "substitutions_present")),
    (
        "substitution-count-without-code",
        at(
            at(good_record(), ("alignment", "substitution_count"), 1),
            ("alignment", "substitutions"),
            [SUBSTITUTION],
        ),
    ),
    ("tag-without-code", at(good_record(), ("alignment", "entity_insertions"), [TAG])),
    ("tag-code-without-tag", recode(good_record(), "terminal_extension")),
    ("linker-code-without-linker", recode(good_record(), "internal_insertion")),
    (
        "species-mismatch-that-stays-in-review",
        flagged(good_record(), "species", "mismatch", "species_mismatch"),
    ),
    (
        "not-applicable-without-an-identity-code",
        at(good_record(), ("eligibility_status",), "not_applicable"),
    ),
    (
        "not-applicable-with-a-decision",
        _not_applicable("species", "species_mismatch") | {"decision_source": "recorded"},
    ),
    ("included-without-a-decision", at(good_record(), ("eligibility_status",), "included")),
    ("recorded-without-a-reference", at(good_record(), ("decision_source",), "recorded")),
    (
        "recorded-without-a-reviewer",
        decided(good_record(), "included", [], reviewer=""),
    ),
    (
        "recorded-without-rules",
        decided(good_record(), "included", [], rules_version=""),
    ),
    (
        "undecided-with-a-reference",
        changed(good_record(), (("decision_ref",), "RDEC-0123456789ab")),
    ),
    (
        "decision-reference-of-another-kind",
        decided(good_record(), "included", [], decision_ref="PDEC-0123456789ab"),
    ),
    ("excluded-without-a-reason", decided(WITH_SUBSTITUTION, "excluded", [])),
    ("review-decision-without-a-reason", decided(good_record(), "needs_review", [])),
]


@pytest.mark.parametrize("name,record", BAD_COMBINATIONS)
def test_bad_combinations_are_refused(name, record):
    assert problems(record, RECORD), name


def test_an_included_record_needs_no_reason_code():
    assert problems(decided(good_record(), "included", []), RECORD) == []


OBJECTS = [
    (),
    ("acquisition",),
    ("acquisition", "files"),
    *(("acquisition", "files", role) for role in FILES),
    ("entry",),
    ("chain",),
    ("assemblies", 0),
    ("ligands", 0),
    ("reference",),
    ("declarations", 0),
    ("construct_review",),
    ("alignment",),
    ("alignment", "substitutions", 0),
    ("alignment", "entity_insertions", 0),
    ("alignment", "uniprot_absent", 0),
    ("observation",),
    ("observation", "unobserved", 0),
    ("site",),
    ("site", "residues", 0),
    ("checks",),
]


@pytest.mark.parametrize("path", OBJECTS, ids=lambda p: "/".join(map(str, p)))
def test_every_key_of_every_object_is_required(path):
    record = holding(path, object_only=True)
    node = record
    for key in path:
        node = node[key]
    for key in list(node):
        missing = without(record, (*path, key))
        assert problems(missing, RECORD), f"{path + (key,)} may not be omitted"


@pytest.mark.parametrize("path", OBJECTS, ids=lambda p: "/".join(map(str, p)))
def test_no_object_accepts_an_unknown_key(path):
    record = holding(path, object_only=True)
    assert problems(at(record, (*path, "extra"), 1), RECORD), f"{path} must be closed"


# --- the residue map row -------------------------------------------------------------------------
ROW_GOOD = {
    "receptor_id": "REC-0123456789ab",
    "pair_id": "PAIR-0123456789ab",
    "pdb_id": "9ZZZ",
    "entity_id": "1",
    "label_asym_id": "A",
    "auth_asym_id": "A",
    "seq_id": "1",
    "residue": "HIS",
    "auth_seq_num": "21",
    "ins_code": "",
    "observed": "true",
    "uniprot_position": "1",
    "uniprot_residue": "H",
    "relation": "match",
}


def test_the_row_has_the_columns_in_order_and_so_does_the_library():
    schema = load_schema(ROW)
    assert list(schema["properties"]) == list(RESIDUE_MAP_COLUMNS)
    assert schema["required"] == list(RESIDUE_MAP_COLUMNS)


@pytest.mark.parametrize(
    "changes",
    [
        {},
        {"relation": "substitution", "residue": "ALA", "uniprot_residue": "G"},
        {"relation": "entity_only", "uniprot_position": "", "uniprot_residue": ""},
        {"residue": "MSE", "observed": "false"},
        {"auth_seq_num": "-3", "seq_id": "123", "uniprot_position": "1000"},
        {"auth_seq_num": "0"},
        {"ins_code": "A", "auth_seq_num": "105"},
        {"residue": "UNK"},
    ],
)
def test_good_rows_pass(changes):
    assert problems({**ROW_GOOD, **changes}, ROW) == []


ROW_BAD_CELLS = [
    ("receptor_id", "REC-0123456789AB"),
    ("receptor_id", "PAIR-0123456789ab"),
    ("pair_id", "0123456789ab"),
    ("pdb_id", "9zzz"),
    ("entity_id", "one"),
    ("label_asym_id", "A B"),
    ("auth_asym_id", ""),
    ("seq_id", "0"),
    ("seq_id", "01"),
    ("seq_id", 1),
    ("residue", "his"),
    ("residue", ""),
    ("auth_seq_num", "21A"),
    ("auth_seq_num", "+21"),
    ("auth_seq_num", "-0"),
    ("ins_code", "AB"),
    ("ins_code", "1"),
    ("observed", "True"),
    ("observed", "1"),
    ("uniprot_position", "0"),
    ("uniprot_position", " "),
    ("uniprot_residue", "GLY"),
    ("relation", "deletion"),
    ("extra", "x"),
]


@pytest.mark.parametrize("key,value", ROW_BAD_CELLS, ids=lambda v: repr(v))
def test_bad_cells_in_a_row_are_refused(key, value):
    assert problems({**ROW_GOOD, key: value}, ROW)


@pytest.mark.parametrize("key", list(ROW_GOOD))
def test_every_column_is_required(key):
    assert problems({name: value for name, value in ROW_GOOD.items() if name != key}, ROW)


@pytest.mark.parametrize(
    "changes",
    [
        {"uniprot_position": ""},
        {"uniprot_residue": ""},
        {"relation": "substitution", "uniprot_residue": ""},
        {"relation": "entity_only"},
        {"relation": "entity_only", "uniprot_residue": ""},
        {"relation": "entity_only", "uniprot_position": ""},
    ],
)
def test_a_paired_residue_names_its_reference_position_and_an_unpaired_one_does_not(changes):
    assert problems({**ROW_GOOD, **changes}, ROW)


# --- the schemas and the library share their vocabularies ----------------------------------------
def test_the_issue_codes_of_the_schema_are_those_of_the_library():
    assert sorted(load_schema(RECORD)["$defs"]["issue_code"]["enum"]) == sorted(ISSUE_CODES)


def test_the_checks_of_the_schema_are_those_of_the_library():
    assert list(load_schema(RECORD)["properties"]["checks"]["properties"]) == list(CHECK_NAMES)


def test_the_accession_pattern_accepts_what_the_library_accepts():
    pattern = re.compile(load_schema(RECORD)["$defs"]["protein_accession"]["pattern"])
    for value in ["P00918", "P35354-2", "O14727", "Q05397-12", "A0A023"]:
        assert pattern.fullmatch(value) and is_protein_accession(value), value
    for value in ["p00918", "P35354-", "P3535412", "P-2", "", "P35354-2-3", "P00918 "]:
        assert not pattern.fullmatch(value) and not is_protein_accession(value), value
