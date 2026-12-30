"""Synthetic tests for internal consistency of prepared dock atom mappings."""

from __future__ import annotations

import copy
from typing import Any

import pytest
from dock_linked_fixture import synthetic_preparation

from rnp.docking import check_links
from rnp.docking._atom_counts import atom_count_problems
from rnp.errors import InputError

LOCATION = "atom_mapping[synthetic|LSTATE-0123456789ab|CONF-0123456789ab]"


def _prepared_record() -> dict[str, Any]:
    """Prepared record whose source has explicit hydrogen at source index 1."""
    mappings = [
        {
            "source_atom_index": 0,
            "source_atom_id": "C1",
            "mapping_origin": "source_heavy_atom",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 0,
            "pdbqt_atom_index": 0,
            "element": "C",
            "role": "heavy",
            "owner_sdf_atom_index": None,
            "ad4_atom_type": "C",
        },
        {
            "source_atom_index": 2,
            "source_atom_id": "C2",
            "mapping_origin": "source_heavy_atom",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 1,
            "pdbqt_atom_index": 1,
            "element": "C",
            "role": "heavy",
            "owner_sdf_atom_index": None,
            "ad4_atom_type": "C",
        },
        {
            "source_atom_index": 4,
            "source_atom_id": "O1",
            "mapping_origin": "source_heavy_atom",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 2,
            "pdbqt_atom_index": 2,
            "element": "O",
            "role": "heavy",
            "owner_sdf_atom_index": None,
            "ad4_atom_type": "OA",
        },
        {
            "source_atom_index": 1,
            "source_atom_id": "H1",
            "mapping_origin": "source_hydrogen",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 3,
            "pdbqt_atom_index": 3,
            "element": "H",
            "role": "retained_polar_hydrogen",
            "owner_sdf_atom_index": 2,
            "ad4_atom_type": "HD",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "mapping_origin": "added_hydrogen",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 4,
            "pdbqt_atom_index": 0,
            "element": "H",
            "role": "merged_nonpolar_hydrogen",
            "owner_sdf_atom_index": 0,
            "ad4_atom_type": "H",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "mapping_origin": "added_hydrogen",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 5,
            "pdbqt_atom_index": 0,
            "element": "H",
            "role": "merged_nonpolar_hydrogen",
            "owner_sdf_atom_index": 0,
            "ad4_atom_type": "H",
        },
    ]
    return {
        "status": "prepared",
        "atom_counts": {
            "source_heavy_atoms": 3,
            "sdf_atoms": 6,
            "sdf_heavy_atoms": 3,
            "pdbqt_atoms": 4,
            "pdbqt_heavy_atoms": 3,
            "pdbqt_polar_hydrogens": 1,
            "pdbqt_nonpolar_hydrogens": 0,
            "merged_hydrogens": 2,
        },
        "pdbqt_remarks": {
            "smiles_present": True,
            "smiles_idx_present": True,
            "index_map_present": True,
            "h_parent_present": True,
            "smiles": "CCO",
            "smiles_idx": [[1, 1], [2, 2], [3, 3]],
            "index_map": [[1, 1], [2, 2], [3, 3], [4, 4]],
            "h_parent": [[3, 4]],
        },
        "mappings": mappings,
        "sdf_to_pdbqt": [
            {"sdf_atom_index": 0, "pdbqt_atom_index": 0, "role": "heavy"},
            {"sdf_atom_index": 1, "pdbqt_atom_index": 1, "role": "heavy"},
            {"sdf_atom_index": 2, "pdbqt_atom_index": 2, "role": "heavy"},
            {
                "sdf_atom_index": 3,
                "pdbqt_atom_index": 3,
                "role": "retained_polar_hydrogen",
            },
            {
                "sdf_atom_index": 4,
                "pdbqt_atom_index": 0,
                "role": "merged_nonpolar_hydrogen",
            },
            {
                "sdf_atom_index": 5,
                "pdbqt_atom_index": 0,
                "role": "merged_nonpolar_hydrogen",
            },
        ],
        "pdbqt_to_sdf": [
            {
                "pdbqt_atom_index": 0,
                "sdf_atom_index": 0,
                "role": "heavy",
                "merged_hydrogen_sdf_indices": [4, 5],
            },
            {
                "pdbqt_atom_index": 1,
                "sdf_atom_index": 1,
                "role": "heavy",
                "merged_hydrogen_sdf_indices": [],
            },
            {
                "pdbqt_atom_index": 2,
                "sdf_atom_index": 2,
                "role": "heavy",
                "merged_hydrogen_sdf_indices": [],
            },
            {
                "pdbqt_atom_index": 3,
                "sdf_atom_index": 3,
                "role": "retained_polar_hydrogen",
                "merged_hydrogen_sdf_indices": [],
            },
        ],
    }


def _has_problem(problems: list[str], *fragments: str) -> bool:
    return any(all(fragment in problem for fragment in fragments) for problem in problems)


def test_valid_prepared_mapping_allows_sparse_source_indices_and_explicit_hydrogen():
    record = _prepared_record()
    source_indices = [
        row["source_atom_index"]
        for row in record["mappings"]
        if row["source_atom_index"] is not None
    ]
    assert source_indices == [0, 2, 4, 1]
    assert len(source_indices) == record["atom_counts"]["source_heavy_atoms"] + 1
    assert atom_count_problems(record, LOCATION) == []


def test_integer_valued_json_numbers_are_compatible():
    record = _prepared_record()
    for field, value in record["atom_counts"].items():
        record["atom_counts"][field] = float(value)
    for row in record["mappings"]:
        for field in ("sdf_atom_index", "pdbqt_atom_index"):
            row[field] = float(row[field])
        for field in ("source_atom_index", "owner_sdf_atom_index"):
            if row[field] is not None:
                row[field] = float(row[field])

    assert atom_count_problems(record, LOCATION) == []


@pytest.mark.parametrize(
    "counts,mappings",
    [
        (None, []),
        (
            {
                "source_heavy_atoms": 99,
                "sdf_atoms": 99,
                "sdf_heavy_atoms": 99,
                "pdbqt_atoms": 99,
                "pdbqt_heavy_atoms": 99,
            },
            [],
        ),
    ],
)
def test_blocked_records_may_retain_partial_or_missing_counts(counts, mappings):
    record = {"status": "blocked", "atom_counts": counts, "mappings": mappings}
    assert atom_count_problems(record, LOCATION) == []


def test_single_source_heavy_atom_count_change_is_rejected():
    record = _prepared_record()
    record["atom_counts"]["source_heavy_atoms"] = 2

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "atom_counts.source_heavy_atoms", "expected 3", "got 2")


def test_three_heavy_counts_set_to_two_with_deleted_mapping_row_are_rejected():
    record = _prepared_record()
    del record["mappings"][2]
    record["atom_counts"].update(
        {
            "source_heavy_atoms": 2,
            "sdf_atoms": 5,
            "sdf_heavy_atoms": 2,
            "pdbqt_atoms": 3,
            "pdbqt_heavy_atoms": 2,
        }
    )

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "mappings[4].sdf_atom_index", "outside")
    assert _has_problem(problems, "mappings[2].pdbqt_atom_index", "outside")
    assert _has_problem(problems, "mappings[2].owner_sdf_atom_index", "no SDF atom")


@pytest.mark.parametrize(
    "edit,expected",
    [
        (
            lambda record: record["mappings"][1].update({"sdf_atom_index": 0}),
            ("mappings[1].sdf_atom_index", "duplicate SDF index"),
        ),
        (
            lambda record: record["mappings"][1].update({"source_atom_index": 0}),
            ("mappings[1].source_atom_index", "duplicate source index"),
        ),
        (
            lambda record: record["mappings"][3].update({"pdbqt_atom_index": 0}),
            ("mappings[3].pdbqt_atom_index", "duplicate PDBQT atom index"),
        ),
        (
            lambda record: record["mappings"][4].update({"pdbqt_atom_index": 1}),
            ("mappings[4].pdbqt_atom_index", "must equal its owner's PDBQT index"),
        ),
        (
            lambda record: record["mappings"][4].update({"owner_sdf_atom_index": 3}),
            ("mappings[4].owner_sdf_atom_index", "must reference a heavy mapping row"),
        ),
        (
            lambda record: record["mappings"][0].update({"pdbqt_atom_index": 4}),
            ("mappings[0].pdbqt_atom_index", "outside"),
        ),
        (
            lambda record: record["mappings"][0].update({"sdf_atom_index": 6}),
            ("mappings[0].sdf_atom_index", "outside"),
        ),
    ],
)
def test_mapping_index_and_owner_inconsistencies_are_rejected(edit, expected):
    record = _prepared_record()
    edit(record)

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, *expected)


def test_huge_count_does_not_trigger_range_sized_allocation():
    record = _prepared_record()
    record["atom_counts"]["sdf_atoms"] = 10**100
    record["atom_counts"]["pdbqt_atoms"] = 10**100

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "atom_counts.sdf_atoms", "expected 6", f"got {10**100}")
    assert _has_problem(problems, "atom_counts.pdbqt_atoms", "expected 4", f"got {10**100}")


def _link_details(protocol, records):
    with pytest.raises(InputError) as caught:
        check_links(protocol, records)
    return caught.value.details


def test_linked_fixture_declares_protocol_coordinate_tolerance():
    protocol, records, _ = synthetic_preparation()
    tolerance = protocol["tolerances"]["prepared_coordinate_angstrom"]

    for mapping in records["dock_atom_mapping"]:
        reconstruction = mapping["reconstruction"]
        assert (
            reconstruction["declared_coordinate_tolerance_angstrom"] == tolerance
        )
        assert reconstruction["max_coordinate_deviation_angstrom"] == tolerance / 2


def test_check_links_rejects_single_source_heavy_atom_count_change():
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    broken["dock_atom_mapping"][0]["atom_counts"]["source_heavy_atoms"] = 2

    details = _link_details(protocol, broken)

    assert _has_problem(details, "atom_counts.source_heavy_atoms", "expected 3", "got 2")


def test_check_links_rejects_three_heavy_counts_two_and_deleted_mapping_row():
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    mapping = broken["dock_atom_mapping"][0]
    del mapping["mappings"][2]
    mapping["atom_counts"].update(
        {
            "source_heavy_atoms": 2,
            "sdf_atoms": 8,
            "sdf_heavy_atoms": 2,
            "pdbqt_atoms": 3,
            "pdbqt_heavy_atoms": 2,
        }
    )

    details = _link_details(protocol, broken)

    assert _has_problem(details, "sdf_atom_index", "outside")
    assert _has_problem(details, "pdbqt_atom_index", "outside")
    assert _has_problem(details, "owner_sdf_atom_index", "no SDF atom")


@pytest.mark.parametrize(
    "ligand_index",
    [0, 1],
    ids=["candidate", "native_control"],
)
def test_check_links_rejects_explicit_hydrogen_count_mismatch(ligand_index):
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    mapping = broken["dock_atom_mapping"][ligand_index]
    retained = sum(
        row["role"].startswith("retained_") for row in mapping["mappings"]
    )
    mapped_hydrogens = sum(row["element"] == "H" for row in mapping["mappings"])
    assert retained < mapped_hydrogens

    broken["dock_ligand_preparation"][ligand_index]["explicit_hydrogen_count"] = retained

    details = _link_details(protocol, broken)

    assert _has_problem(
        details,
        "explicit_hydrogen_count",
        f"declares {retained}",
        f"{mapped_hydrogens} hydrogen rows",
    )


# --- M3.3.3: five-role counts, AD4 polarity, remark facts and the two indices ------------------
def test_wrong_sdf_atom_index_order_is_rejected():
    record = _prepared_record()
    record["mappings"][1]["sdf_atom_index"] = 2

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "mappings[1].sdf_atom_index", "row position", "got 2")


def test_retained_hydrogen_with_nonpolar_ad4_type_is_rejected():
    record = _prepared_record()
    record["mappings"][3]["ad4_atom_type"] = "H"

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "mappings[3].ad4_atom_type", "to start with HD or HS")


def test_nonpolar_hydrogen_with_polar_ad4_type_is_rejected():
    record = _prepared_record()
    record["mappings"][4]["ad4_atom_type"] = "HD"

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "mappings[4].ad4_atom_type", "to not start with HD or HS")


def test_heavy_row_with_hydrogen_ad4_type_is_rejected():
    record = _prepared_record()
    record["mappings"][0]["ad4_atom_type"] = "HD"

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "mappings[0].ad4_atom_type", "non-hydrogen AD4 atom type")


def test_two_heavy_rows_sharing_a_pdbqt_index_are_rejected():
    record = _prepared_record()
    record["mappings"][1]["pdbqt_atom_index"] = 0

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "mappings[1].pdbqt_atom_index", "duplicate PDBQT atom index")


def test_forward_index_disagreeing_with_a_row_is_rejected():
    record = _prepared_record()
    record["sdf_to_pdbqt"][2]["pdbqt_atom_index"] = 1

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(
        problems, "sdf_to_pdbqt[2].pdbqt_atom_index", "expected 2", "got 1"
    )


def test_forward_index_of_the_wrong_length_is_rejected():
    record = _prepared_record()
    del record["sdf_to_pdbqt"][5]

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "sdf_to_pdbqt", "expected 6 entries", "got 5")


def test_reverse_index_missing_entry_is_rejected():
    record = _prepared_record()
    del record["pdbqt_to_sdf"][2]

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(
        problems, "pdbqt_to_sdf", "expected 4 entries covering PDBQT atoms 0..3", "got 3"
    )


def test_reverse_index_out_of_order_is_rejected():
    record = _prepared_record()
    record["pdbqt_to_sdf"][0], record["pdbqt_to_sdf"][1] = (
        record["pdbqt_to_sdf"][1],
        record["pdbqt_to_sdf"][0],
    )

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "pdbqt_to_sdf[0].pdbqt_atom_index", "expected 0", "got 1")


def test_reverse_index_with_wrong_role_is_rejected():
    record = _prepared_record()
    record["pdbqt_to_sdf"][3]["role"] = "retained_nonpolar_hydrogen"

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(
        problems,
        "pdbqt_to_sdf[3].role",
        "expected 'retained_polar_hydrogen'",
        "got 'retained_nonpolar_hydrogen'",
    )


def test_reverse_index_with_wrong_merged_list_is_rejected():
    record = _prepared_record()
    record["pdbqt_to_sdf"][0]["merged_hydrogen_sdf_indices"] = [4]

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(
        problems, "pdbqt_to_sdf[0].merged_hydrogen_sdf_indices", "expected [4, 5]"
    )


def test_reverse_index_with_a_wrong_sdf_atom_is_rejected():
    record = _prepared_record()
    record["pdbqt_to_sdf"][0]["sdf_atom_index"] = 1

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "pdbqt_to_sdf[0].sdf_atom_index", "expected 0", "got 1")


def test_polar_hydrogen_count_off_by_one_is_rejected():
    record = _prepared_record()
    record["atom_counts"]["pdbqt_polar_hydrogens"] = 2

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(
        problems, "atom_counts.pdbqt_polar_hydrogens", "expected 1", "got 2"
    )


def test_nonpolar_hydrogen_count_off_by_one_is_rejected():
    record = _prepared_record()
    record["atom_counts"]["pdbqt_nonpolar_hydrogens"] = 1

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(
        problems, "atom_counts.pdbqt_nonpolar_hydrogens", "expected 0", "got 1"
    )


def test_merged_hydrogen_count_off_by_one_is_rejected():
    record = _prepared_record()
    record["atom_counts"]["merged_hydrogens"] = 3

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "atom_counts.merged_hydrogens", "expected 2", "got 3")


def test_h_parent_length_must_equal_the_retained_hydrogen_rows():
    record = _prepared_record()
    record["pdbqt_remarks"]["h_parent"] = []

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(
        problems,
        "pdbqt_remarks.h_parent",
        "expected 1 pairs from retained-hydrogen mapping rows",
        "got 0",
    )


def test_smiles_idx_length_must_equal_the_heavy_rows():
    record = _prepared_record()
    record["pdbqt_remarks"]["smiles_idx"] = [[1, 1], [2, 2]]

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(
        problems, "pdbqt_remarks.smiles_idx", "expected 3 pairs from heavy mapping rows", "got 2"
    )


def test_null_remark_facts_are_rejected_on_a_prepared_record():
    record = _prepared_record()
    record["pdbqt_remarks"]["index_map"] = None

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "pdbqt_remarks.index_map", "got None")


def test_index_map_serials_must_cover_each_pdbqt_atom_once():
    record = _prepared_record()
    # (input atom index, PDBQT serial): serial 3 is claimed twice and serial 4 by nobody.
    record["pdbqt_remarks"]["index_map"] = [[1, 1], [2, 2], [3, 3], [4, 3]]

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "pdbqt_remarks.index_map[3]", "appearing once")


def test_index_map_pdbqt_serial_is_the_second_column():
    """Meeko writes (input atom index, PDBQT serial). Merged hydrogens leave gaps in the
    input column, so the input index may exceed the PDBQT atom count while the serials
    still cover 1..n; judging the first column would reject a correct record."""
    record = _prepared_record()
    # SDF atoms 3 and 4 are merged; the retained hydrogen is SDF atom 5 (input 6).
    # Primary rows therefore map inputs 1, 2, 3, 6 onto PDBQT serials 1..4.
    mappings = record["mappings"]
    mappings[3], mappings[4], mappings[5] = mappings[4], mappings[5], mappings[3]
    for position, row in enumerate(mappings):
        row["sdf_atom_index"] = position
    record["sdf_to_pdbqt"] = [
        {
            "sdf_atom_index": row["sdf_atom_index"],
            "pdbqt_atom_index": row["pdbqt_atom_index"],
            "role": row["role"],
        }
        for row in mappings
    ]
    record["pdbqt_to_sdf"][0]["merged_hydrogen_sdf_indices"] = [3, 4]
    record["pdbqt_to_sdf"][3]["sdf_atom_index"] = 5
    record["pdbqt_remarks"]["index_map"] = [[1, 1], [2, 2], [3, 3], [6, 4]]
    assert atom_count_problems(record, LOCATION) == []

    # The same pairs with the serial missing from the second column (two atoms claim
    # serial 3 and no atom claims serial 4) must be rejected on the second column.
    record["pdbqt_remarks"]["index_map"] = [[1, 1], [2, 2], [3, 3], [6, 3]]
    problems = atom_count_problems(record, LOCATION)
    assert _has_problem(problems, "pdbqt_remarks.index_map[3]", "appearing once")

    # A serial beyond the PDBQT atom count is rejected even when the first column is fine.
    record["pdbqt_remarks"]["index_map"] = [[1, 1], [2, 2], [3, 3], [6, 5]]
    assert _has_problem(problems := atom_count_problems(record, LOCATION), "index_map[3]", "1..4")


def test_equivalence_class_member_that_identifies_a_unique_atom_is_rejected():
    record = _prepared_record()
    record["mappings"][4].update(
        {
            "mapping_origin": "equivalent_hydrogen",
            "equivalent_source_atom_ids": ["H2", "C1"],
        }
    )

    problems = atom_count_problems(record, LOCATION)

    assert _has_problem(problems, "equivalent_source_atom_ids", "unique source atom")


def test_check_links_rejects_forward_index_disagreeing_with_a_row():
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    broken["dock_atom_mapping"][0]["sdf_to_pdbqt"][0]["pdbqt_atom_index"] = 1

    details = _link_details(protocol, broken)

    assert _has_problem(details, "sdf_to_pdbqt[0].pdbqt_atom_index", "expected 0")


def test_check_links_rejects_reverse_index_role_change():
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    broken["dock_atom_mapping"][1]["pdbqt_to_sdf"][0]["role"] = "retained_polar_hydrogen"

    details = _link_details(protocol, broken)

    assert _has_problem(details, "pdbqt_to_sdf[0].role", "expected 'heavy'")
