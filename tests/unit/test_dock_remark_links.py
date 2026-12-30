"""Cross-checks for PDBQT REMARK facts in prepared atom mappings."""

from __future__ import annotations

import copy
from typing import Any

import pytest
from dock_linked_fixture import synthetic_preparation

from rnp.docking import check_links
from rnp.errors import InputError


def _link_details(
    protocol: dict[str, Any], records: dict[str, list[dict[str, Any]]]
) -> list[str]:
    with pytest.raises(InputError) as caught:
        check_links(protocol, records)
    return caught.value.details


def _has_problem(problems: list[str], *fragments: str) -> bool:
    return any(all(fragment in problem for fragment in fragments) for problem in problems)


def _two_retained_candidate(
    records: dict[str, list[dict[str, Any]]],
) -> dict[str, Any]:
    """Return the synthetic candidate mapping with one merged H retained as PDBQT atom 4."""
    mapping = copy.deepcopy(records["dock_atom_mapping"][0])
    rows = mapping["mappings"]
    rows[4]["pdbqt_atom_index"] = 4
    rows[4]["role"] = "retained_nonpolar_hydrogen"
    mapping["atom_counts"].update(
        {
            "pdbqt_atoms": 5,
            "pdbqt_polar_hydrogens": 1,
            "pdbqt_nonpolar_hydrogens": 1,
            "merged_hydrogens": 4,
        }
    )
    mapping["sdf_to_pdbqt"][4].update(
        {"pdbqt_atom_index": 4, "role": "retained_nonpolar_hydrogen"}
    )
    mapping["pdbqt_to_sdf"][0]["merged_hydrogen_sdf_indices"] = [5, 6]
    mapping["pdbqt_to_sdf"].append(
        {
            "pdbqt_atom_index": 4,
            "sdf_atom_index": 4,
            "role": "retained_nonpolar_hydrogen",
            "merged_hydrogen_sdf_indices": [],
        }
    )
    mapping["pdbqt_remarks"]["index_map"] = [
        [1, 1],
        [2, 2],
        [3, 3],
        [4, 4],
        [5, 5],
    ]
    mapping["pdbqt_remarks"]["h_parent"] = [[3, 4], [1, 5]]
    return mapping


def test_compliant_linked_fixture_passes_check_links():
    protocol, records, _ = synthetic_preparation()

    check_links(protocol, records)


@pytest.mark.parametrize("field", ["smiles_idx", "index_map", "h_parent"])
def test_first_column_999_is_rejected_for_every_remark_array(field):
    protocol, records, _ = synthetic_preparation()
    records["dock_atom_mapping"][0]["pdbqt_remarks"][field][0][0] = 999

    details = _link_details(protocol, records)

    assert _has_problem(details, f"pdbqt_remarks.{field}", "999")


@pytest.mark.parametrize(
    "pairs,expected",
    [
        (
            [[1, 1], [2, 2], [2, 3]],
            ("pdbqt_remarks.smiles_idx[2].first", "duplicate SMILES atom index 2"),
        ),
        (
            [[1, 1], [2, 1], [3, 3]],
            ("pdbqt_remarks.smiles_idx[1].second", "duplicate PDBQT serial 1"),
        ),
        (
            [[1, 1], [2, 2], [3, 4]],
            ("pdbqt_remarks.smiles_idx[2].second", "does not belong to a heavy mapping row"),
        ),
    ],
    ids=["duplicate-first", "duplicate-serial", "retained-hydrogen-serial"],
)
def test_smiles_idx_must_cover_heavy_atoms_and_their_pdbqt_serials(pairs, expected):
    protocol, records, _ = synthetic_preparation()
    records["dock_atom_mapping"][0]["pdbqt_remarks"]["smiles_idx"] = pairs

    details = _link_details(protocol, records)

    assert _has_problem(details, *expected)


@pytest.mark.parametrize(
    "pairs,expected",
    [
        (
            [[1, 2], [2, 1], [3, 3], [4, 4]],
            ("pdbqt_remarks.index_map[0].second", "expected PDBQT serial 1", "got 2"),
        ),
        (
            [[1, 1], [1, 2], [3, 3], [4, 4]],
            ("pdbqt_remarks.index_map[1].first", "duplicate input atom index 1"),
        ),
        (
            [[1, 1], [2, 2], [3, 3], [4, 3]],
            ("pdbqt_remarks.index_map[3]", "appearing once"),
        ),
        (
            [[1, 1], [2, 2], [3, 3], [5, 4]],
            ("pdbqt_remarks.index_map[3].first", "names a merged hydrogen row"),
        ),
    ],
    ids=["swapped-serials", "duplicate-input", "duplicate-serial", "merged-input"],
)
def test_index_map_is_checked_against_actual_rows(pairs, expected):
    protocol, records, _ = synthetic_preparation()
    records["dock_atom_mapping"][0]["pdbqt_remarks"]["index_map"] = pairs

    details = _link_details(protocol, records)

    assert _has_problem(details, *expected)


def test_h_parent_child_serial_must_name_a_retained_hydrogen():
    protocol, records, _ = synthetic_preparation()
    records["dock_atom_mapping"][0]["pdbqt_remarks"]["h_parent"] = [[3, 1]]

    details = _link_details(protocol, records)

    assert _has_problem(
        details,
        "pdbqt_remarks.h_parent[0].second",
        "names a heavy mapping row, not a retained hydrogen",
    )


def test_h_parent_parent_must_resolve_to_the_hydrogen_owner_via_smiles_idx():
    protocol, records, _ = synthetic_preparation()
    records["dock_atom_mapping"][0]["pdbqt_remarks"]["h_parent"] = [[1, 4]]

    details = _link_details(protocol, records)

    assert _has_problem(
        details,
        "pdbqt_remarks.h_parent[0]",
        "maps to PDBQT serial 1",
        "owner SDF atom 2 is PDBQT serial 3",
    )


def test_h_parent_rejects_a_duplicate_child_serial():
    protocol, records, _ = synthetic_preparation()
    records["dock_atom_mapping"][0] = _two_retained_candidate(records)
    check_links(protocol, records)

    records["dock_atom_mapping"][0]["pdbqt_remarks"]["h_parent"] = [[3, 4], [1, 4]]
    details = _link_details(protocol, records)

    assert _has_problem(
        details,
        "pdbqt_remarks.h_parent[1].second",
        "duplicate retained-hydrogen child serial 4",
    )


def test_h_parent_may_repeat_a_parent_for_two_hydrogens_on_one_owner():
    protocol, records, _ = synthetic_preparation()
    mapping = _two_retained_candidate(records)
    rows = mapping["mappings"]
    rows[3].update(
        {
            "role": "retained_nonpolar_hydrogen",
            "owner_sdf_atom_index": 0,
            "ad4_atom_type": "H",
        }
    )
    mapping["atom_counts"].update(
        {"pdbqt_polar_hydrogens": 0, "pdbqt_nonpolar_hydrogens": 2}
    )
    mapping["sdf_to_pdbqt"][3]["role"] = "retained_nonpolar_hydrogen"
    mapping["pdbqt_to_sdf"][3]["role"] = "retained_nonpolar_hydrogen"
    mapping["pdbqt_remarks"]["h_parent"] = [[1, 4], [1, 5]]
    records["dock_atom_mapping"][0] = mapping

    check_links(protocol, records)
