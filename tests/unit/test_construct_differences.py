"""Synthetic P1/P2 regressions for construct-difference classification and comparison."""

from __future__ import annotations

import pytest

from rnp.receptors.differences import classify, compare
from rnp.receptors.mmcif import Block, Loop


def _row(
    *,
    align_id: str = "A",
    seq_num: str = "6",
    uniprot_position: str = "6",
    mon_id: str = "ALA",
    db_mon_id: str = "GLY",
    details: str = "ENGINEERED MUTATION",
) -> dict[str, str]:
    return {
        "align_id": align_id,
        "seq_num": seq_num,
        "pdbx_seq_db_seq_num": uniprot_position,
        "mon_id": mon_id,
        "db_mon_id": db_mon_id,
        "details": details,
    }


def _block(rows: list[dict[str, str]], *, include_details: bool = True) -> Block:
    tags = ["align_id", "seq_num", "pdbx_seq_db_seq_num", "mon_id", "db_mon_id"]
    if include_details:
        tags.append("details")
    return Block(
        name="synthetic",
        loops={
            "struct_ref_seq_dif": Loop(
                [f"_struct_ref_seq_dif.{tag}" for tag in tags],
                [[row.get(tag, "") for tag in tags] for row in rows],
            )
        },
    )


def _substitution(
    *,
    entity_seq_id: int = 6,
    uniprot_position: int = 6,
    pdb_residue: str = "ALA",
    uniprot_residue: str = "G",
) -> dict[str, int | str]:
    return {
        "entity_seq_id": entity_seq_id,
        "uniprot_position": uniprot_position,
        "pdb_residue": pdb_residue,
        "uniprot_residue": uniprot_residue,
    }


def test_p1_equal_mutation_count_at_the_wrong_position_is_not_accepted() -> None:
    differences = classify(
        _block([_row(seq_num="7", uniprot_position="7")]),
        {"A"},
    )

    status, warnings = compare(differences, [_substitution()], 1, False)

    assert status == "differs"
    assert warnings == [
        "unverified engineered_mutation at entity 7, UniProt 7",
        "unexplained sequence substitution",
    ]


def test_p1_duplicate_annotations_for_the_same_chain_are_deduplicated() -> None:
    repeated = _row()
    block = _block(
        [
            repeated,
            dict(repeated),
            _row(align_id="A-reference"),
            _row(align_id="other-chain"),
        ]
    )

    differences = classify(block, {"A", "A-reference"})

    assert differences == [
        {
            "kind": "engineered_mutation",
            "details": "ENGINEERED MUTATION",
            "entity_seq_id": 6,
            "uniprot_position": 6,
            "mon_id": "ALA",
            "db_mon_id": "GLY",
        }
    ]
    assert compare(differences, [_substitution()], 1, False) == ("consistent", [])


def test_p2_missing_details_is_unclassified_and_cannot_explain_a_substitution() -> None:
    differences = classify(
        _block(
            [
                _row(
                    seq_num="?",
                    uniprot_position=".",
                )
            ],
            include_details=False,
        ),
        {"A"},
    )

    assert differences == [
        {
            "kind": "unclassified",
            "details": "",
            "entity_seq_id": None,
            "uniprot_position": None,
            "mon_id": "ALA",
            "db_mon_id": "GLY",
        }
    ]
    assert compare(differences, [_substitution()], None, False) == (
        "differs",
        ["unexplained sequence substitution"],
    )


@pytest.mark.parametrize(
    ("details", "kind", "rcsb_count", "review"),
    [
        (" engineered   mutation ", "engineered_mutation", 1, False),
        ("Natural Variant", "variant", 0, False),
        ("sequence conflict", "sequence_conflict", 0, True),
    ],
)
def test_p2_variant_conflict_and_engineered_keep_distinct_meanings(
    details: str,
    kind: str,
    rcsb_count: int,
    review: bool,
) -> None:
    differences = classify(_block([_row(details=details)]), {"A"})

    assert [item["kind"] for item in differences] == [kind]
    assert differences[0]["details"] == details.strip()
    status, warnings = compare(differences, [_substitution()], rcsb_count, False)
    assert status == "consistent"
    expected = ["sequence conflict at entity 6, UniProt 6: review required"] if review else []
    assert warnings == expected


def test_p2_a_substitution_without_annotation_coverage_is_reported() -> None:
    differences = classify(_block([_row()]), {"A"})
    substitutions = [
        _substitution(),
        _substitution(
            entity_seq_id=9,
            uniprot_position=9,
            pdb_residue="SER",
            uniprot_residue="T",
        ),
    ]

    status, warnings = compare(differences, substitutions, 1, False)

    assert status == "differs"
    assert warnings == ["unexplained sequence substitution"]


def test_p2_disputed_alignment_coverage_is_marked_undeclared() -> None:
    differences = classify(_block([_row()]), {"A"})

    status, warnings = compare(differences, [_substitution()], 1, True)

    assert status == "undeclared"
    assert warnings == ["mutation count not comparable: disputed alignment"]
