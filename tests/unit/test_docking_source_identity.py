"""Registered-structure source identity regressions for the M3.3.3 atom mapping.

These are synthetic engineering fixtures. Source indices are positions in the original
complete registered SMILES, parsed with its explicit hydrogens retained; fragment selection
does not renumber that input. Nothing here is a G11 decision or biological claim.
"""

from __future__ import annotations

import pytest
from dock_ligand_support import ligand_protocol, registered_source, registry_row

from rnp.docking import build_atom_mapping
from rnp.docking.ligand import prepare_ligand
from rnp.docking.pdbqt import write_ligand_pdbqt

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")


def mapping_for(smiles: str, *, selected_fragment_index: int | None = None):
    """Prepare one synthetic registered ligand and build its atom mapping in memory."""
    changes = {"force_field_optimize": False}
    if selected_fragment_index is not None:
        changes["fragment_policy"] = "select_explicit_fragment"
    protocol = ligand_protocol(**changes)
    preparation = prepare_ligand(
        protocol,
        registered_source(),
        embedding_seed=101,
        registry=[registry_row(smiles)],
        selected_fragment_index=selected_fragment_index,
    )
    assert preparation.record["status"] == "prepared", preparation.record["reason_codes"]
    pdbqt = write_ligand_pdbqt(protocol, preparation)
    assert pdbqt.status == "written", pdbqt.notes
    return preparation, build_atom_mapping(protocol, preparation, pdbqt)


@pytest.mark.parametrize(
    ("smiles", "selected_fragment_index", "expected_heavy_indices"),
    [
        ("O.CCO", 1, [1, 2, 3]),
        ("CCO.O", 0, [0, 1, 2]),
    ],
    ids=["O.CCO-select-1", "CCO.O-select-0"],
)
def test_selected_fragment_keeps_full_input_source_indices(
    smiles, selected_fragment_index, expected_heavy_indices
):
    preparation, mapping = mapping_for(
        smiles, selected_fragment_index=selected_fragment_index
    )
    assert preparation.record["selected_fragment_index"] == selected_fragment_index

    heavy_rows = [row for row in mapping.mapping if row["role"] == "heavy"]
    assert [row["element"] for row in heavy_rows] == ["C", "C", "O"]
    assert [row["source_atom_index"] for row in heavy_rows] == expected_heavy_indices
    assert [row["source_atom_id"] for row in heavy_rows] == [
        f"idx:{index}" for index in expected_heavy_indices
    ]
    hydrogen_rows = [row for row in mapping.mapping if row["element"] == "H"]
    assert hydrogen_rows
    assert all(row["mapping_origin"] == "added_hydrogen" for row in hydrogen_rows)
    assert all(row["source_atom_index"] is None for row in hydrogen_rows)


def test_benzene_and_cyclohexane_keep_distinct_source_identities():
    _, benzene = mapping_for("c1ccccc1")
    _, cyclohexane = mapping_for("C1CCCCC1")

    assert benzene.ligand_state_id != cyclohexane.ligand_state_id
    for mapping, hydrogen_count in ((benzene, 6), (cyclohexane, 12)):
        heavy_rows = [row for row in mapping.mapping if row["role"] == "heavy"]
        assert [row["element"] for row in heavy_rows] == ["C"] * 6
        assert [row["source_atom_index"] for row in heavy_rows] == list(range(6))
        assert [row["source_atom_id"] for row in heavy_rows] == [
            f"idx:{index}" for index in range(6)
        ]
        assert all(row["equivalent_source_atom_ids"] is None for row in heavy_rows)

        hydrogen_rows = [row for row in mapping.mapping if row["element"] == "H"]
        assert len(hydrogen_rows) == hydrogen_count
        assert all(row["mapping_origin"] == "added_hydrogen" for row in hydrogen_rows)
        assert mapping.counts["sdf_atoms"] == 6 + hydrogen_count


def test_fully_explicit_ethanol_uses_original_positions_and_equivalence_classes():
    smiles = "[H]OC([H])([H])C([H])([H])[H]"
    _, mapping = mapping_for(smiles)

    rows = mapping.mapping
    assert [row["sdf_atom_index"] for row in rows] == list(range(9))
    by_source = {row["source_atom_index"]: row for row in rows}
    assert set(by_source) == set(range(9))
    assert {
        index: row["element"] for index, row in by_source.items() if row["role"] == "heavy"
    } == {1: "O", 2: "C", 5: "C"}
    assert all(row["source_atom_id"] == f"idx:{index}" for index, row in by_source.items())

    owner_source_by_hydrogen = {
        index: rows[row["owner_sdf_atom_index"]]["source_atom_index"]
        for index, row in by_source.items()
        if row["element"] == "H"
    }
    assert owner_source_by_hydrogen == {
        0: 1,
        3: 2,
        4: 2,
        6: 5,
        7: 5,
        8: 5,
    }

    assert by_source[0]["mapping_origin"] == "source_hydrogen"
    assert by_source[0]["equivalent_source_atom_ids"] is None
    for indices, expected_class in (
        ((3, 4), ["idx:3", "idx:4"]),
        ((6, 7, 8), ["idx:6", "idx:7", "idx:8"]),
    ):
        for index in indices:
            assert by_source[index]["mapping_origin"] == "equivalent_hydrogen"
            assert by_source[index]["equivalent_source_atom_ids"] == expected_class


def test_partially_explicit_hydrogens_distinguish_source_equivalent_and_added_rows():
    # C([H])([H])CO writes two methyl hydrogens; the third methyl hydrogen and the
    # methylene/hydroxyl hydrogens are added during preparation.
    _, mapping = mapping_for("C([H])([H])CO")

    rows = mapping.mapping
    heavy_rows = [row for row in rows if row["role"] == "heavy"]
    assert [row["element"] for row in heavy_rows] == ["C", "C", "O"]
    assert [row["source_atom_index"] for row in heavy_rows] == [0, 3, 4]
    assert [row["source_atom_id"] for row in heavy_rows] == ["idx:0", "idx:3", "idx:4"]

    source_hydrogens = {
        row["source_atom_index"]: row for row in rows if row["source_atom_index"] in (1, 2)
    }
    assert set(source_hydrogens) == {1, 2}
    for index, row in source_hydrogens.items():
        assert row["mapping_origin"] == "equivalent_hydrogen"
        assert row["source_atom_id"] == f"idx:{index}"
        assert row["equivalent_source_atom_ids"] == ["idx:1", "idx:2"]
        assert rows[row["owner_sdf_atom_index"]]["source_atom_index"] == 0

    added = [row for row in rows if row["mapping_origin"] == "added_hydrogen"]
    assert len(added) == 4
    assert all(row["source_atom_index"] is None for row in added)
    assert all(row["source_atom_id"] is None for row in added)
    assert all(row["equivalent_source_atom_ids"] is None for row in added)
