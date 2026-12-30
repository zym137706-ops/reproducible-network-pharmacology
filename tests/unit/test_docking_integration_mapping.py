"""Synthetic mapping/rebuild/cross-check integration checks."""

from __future__ import annotations

import copy
from typing import Any

import pytest
from test_dock_preparation_schemas import atom_mapping_record

from rnp.docking._integration_mapping import problems
from rnp.errors import InputError

LOCATION = "atom_mapping[STR0001|LSTATE-0123456789ab|CONF-0123456789ab]"


def _trio() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    mapping = copy.deepcopy(atom_mapping_record())
    rebuild = {
        "structure": {
            "atom_count": 4,
            "atoms": [
                {"pdbqt_atom_index": 0, "ad4_atom_type": "C"},
                {"pdbqt_atom_index": 1, "ad4_atom_type": "C"},
                {"pdbqt_atom_index": 2, "ad4_atom_type": "OA"},
                {"pdbqt_atom_index": 3, "ad4_atom_type": "HD"},
            ],
        },
        "remarks": {
            "smiles_present": True,
            "smiles_idx_present": True,
            "h_parent_present": True,
            "index_map_present": True,
            "smiles": "CCO",
            "smiles_atom_count": 3,
            "smiles_idx_pairs": 3,
            "h_parent_pairs": 1,
        },
        "molecule": {
            "atom_count": 4,
            "heavy_atoms": 3,
            "hydrogen_atoms": 1,
            "retained_polar_hydrogens": 1,
            "retained_nonpolar_hydrogens": 0,
            "merged_hydrogens": 5,
            "smiles_idx": [[1, 1], [2, 2], [3, 3]],
            "h_parent": [[3, 4]],
            "atoms": [
                {
                    "pdbqt_atom_index": 0,
                    "element": "C",
                    "retained_hydrogens": 0,
                    "merged_hydrogens": 3,
                },
                {
                    "pdbqt_atom_index": 1,
                    "element": "C",
                    "retained_hydrogens": 0,
                    "merged_hydrogens": 2,
                },
                {
                    "pdbqt_atom_index": 2,
                    "element": "O",
                    "retained_hydrogens": 1,
                    "merged_hydrogens": 0,
                },
                {
                    "pdbqt_atom_index": 3,
                    "element": "H",
                    "retained_hydrogens": 0,
                    "merged_hydrogens": 0,
                },
            ],
        },
    }
    cross = {
        "checks": {
            "heavy_atom_graph_match": {"verdict": "passed"},
            "aromaticity_match": {"evidence": {"ad4_aromatic_carbons": None}},
            "atom_counts_match": {"evidence": {"hydrogen_bookkeeping_mismatches": []}},
        }
    }
    return mapping, rebuild, cross


def _has(found: list[str], *fragments: str) -> bool:
    return any(all(fragment in item for fragment in fragments) for item in found)


def test_consistent_trio_passes():
    assert problems(*_trio(), LOCATION) == []


@pytest.mark.parametrize(
    "field,value,fragment",
    [
        ("smiles_present", False, "pdbqt_remarks.smiles_present"),
        ("smiles_idx_present", False, "pdbqt_remarks.smiles_idx_present"),
        ("index_map_present", False, "pdbqt_remarks.index_map_present"),
        ("smiles", "CCC", "pdbqt_remarks.smiles"),
        ("smiles_idx", [[1, 1], [2, 2], [3, 4]], "pdbqt_remarks.smiles_idx"),
        ("h_parent", [[3, 1]], "pdbqt_remarks.h_parent"),
    ],
)
def test_remark_facts_must_agree_with_the_rebuild(field, value, fragment):
    mapping, rebuild, cross = _trio()
    mapping["pdbqt_remarks"][field] = value
    assert _has(problems(mapping, rebuild, cross, LOCATION), fragment)


def test_h_parent_presence_uses_pair_presence_when_rebuild_has_a_bare_header():
    mapping, rebuild, cross = _trio()
    mapping["pdbqt_remarks"].update({"h_parent_present": False, "h_parent": []})
    rebuild["remarks"].update({"h_parent_present": True, "h_parent_pairs": 0})
    rebuild["molecule"]["h_parent"] = []
    found = problems(mapping, rebuild, cross, LOCATION)
    assert not _has(found, "pdbqt_remarks.h_parent_present")


def test_index_map_length_must_match_rebuild_atom_count():
    mapping, rebuild, cross = _trio()
    mapping["pdbqt_remarks"]["index_map"].pop()
    assert _has(problems(mapping, rebuild, cross, LOCATION), "pdbqt_remarks.index_map")


def test_mapping_ad4_and_element_disagreements_are_refused_when_cross_passed():
    mapping, rebuild, cross = _trio()
    mapping["mappings"][0]["ad4_atom_type"] = "N"
    mapping["mappings"][1]["element"] = "N"
    found = problems(mapping, rebuild, cross, LOCATION)
    assert _has(found, "mappings[0].ad4_atom_type", "'N'", "'C'")
    assert _has(found, "mappings[1].element", "'N'", "'C'")


def test_failed_heavy_graph_and_missing_remarks_preserve_diagnostics():
    mapping, rebuild, cross = _trio()
    mapping["mappings"][0]["ad4_atom_type"] = "N"
    cross["checks"]["heavy_atom_graph_match"]["verdict"] = "failed"
    assert problems(mapping, rebuild, cross, LOCATION) == []

    mapping["pdbqt_remarks"] = None
    assert problems(mapping, rebuild, cross, LOCATION) == []


def test_retained_and_merged_split_is_checked_when_the_total_matches():
    mapping, rebuild, cross = _trio()
    rebuild["molecule"]["atoms"][0].update({"retained_hydrogens": 1, "merged_hydrogens": 2})
    assert _has(
        problems(mapping, rebuild, cross, LOCATION),
        "mapping hydrogen ownership for PDBQT atom 0",
        "1/2",
        "0/3",
    )


@pytest.mark.parametrize("bad_index", [999, 10**100, 1.5])
def test_malformed_mapping_indices_do_not_raise(bad_index):
    mapping, rebuild, cross = _trio()
    mapping["mappings"][0]["pdbqt_atom_index"] = bad_index
    found = problems(mapping, rebuild, cross, LOCATION)
    assert _has(found, "mappings[0].pdbqt_atom_index", repr(bad_index))


def test_integral_float_indices_remain_compatible():
    mapping, rebuild, cross = _trio()
    mapping["mappings"][1]["pdbqt_atom_index"] = 1.0
    assert problems(mapping, rebuild, cross, LOCATION) == []


def test_malformed_hydrogen_owner_index_does_not_raise():
    mapping, rebuild, cross = _trio()
    mapping["mappings"][4]["owner_sdf_atom_index"] = 10**100
    assert isinstance(problems(mapping, rebuild, cross, LOCATION), list)


def _check_links_details():
    from test_docking_links_integration import build_passed_package

    protocol, *_rest, records = build_passed_package()
    return protocol, records


def _details(protocol, records):
    from rnp.docking import check_links

    with pytest.raises(InputError) as caught:
        check_links(protocol, records)
    return caught.value.details


def test_check_links_rejects_mapping_remark_smiles_disagreement():
    protocol, records = _check_links_details()
    records["dock_atom_mapping"][0]["pdbqt_remarks"]["smiles"] = "CCC"
    assert _has(_details(protocol, records), "pdbqt_remarks.smiles")


def test_check_links_rejects_mapping_ad4_type_disagreement():
    protocol, records = _check_links_details()
    records["dock_atom_mapping"][0]["mappings"][0]["ad4_atom_type"] = "N"
    assert _has(_details(protocol, records), "mappings[0].ad4_atom_type")


def test_truncated_molecule_is_a_record_error():
    protocol, records = _check_links_details()
    records["dock_pdbqt_rebuild"][0]["molecule"]["atoms"].pop()
    assert _has(_details(protocol, records), "molecule.atoms")


def test_aromatic_and_hydrogen_evidence_uses_mapped_atoms():
    mapping, rebuild, cross = _trio()
    cross["checks"]["aromaticity_match"]["evidence"]["ad4_aromatic_carbons"] = {
        "atoms_by_sdf_index": [0]
    }
    rebuild["molecule"]["atoms"][0]["merged_hydrogens"] += 1
    found = problems(mapping, rebuild, cross, LOCATION)
    assert _has(found, "ad4_aromatic_carbons")
    assert _has(found, "hydrogen_bookkeeping_mismatches")
