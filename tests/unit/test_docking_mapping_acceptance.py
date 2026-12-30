"""M3.3.3 joint acceptance: the 28 observed mapping cells against their frozen literals.

Replays the joint acceptance of the seven synthetic samples (``dock_pdbqt_samples``) under
the four allowed ``merge_these_atom_types`` settings through ``build_atom_mapping`` and
asserts the exact observed constants recorded as literals in ``dock_mapping_acceptance``:
the PDBQT SHA-256 (for the default ``["H"]`` setting it must equal the
``dock_pdbqt_samples`` hash, so the two fixtures cannot drift), the role and origin
counts, the per-row source ids and AD4 types, and the whole compact forward and reverse
indexes. The literals are regression constants of the locked dock environment, not a
scientific value: nothing here claims that a mapped ligand binds, is active or was
validated. The module-level importorskip keeps the whole file out of environments without
the optional ``dock`` extra (the Windows development environment); the locked dock
environment (official target, WSL) runs it.
"""

from __future__ import annotations

import re
from collections import Counter

import pytest
from dock_mapping_acceptance import (
    EXPECTATIONS,
    MERGE_SETTINGS,
    ROLE_SHORT_TO_FULL,
    ROLE_SHORTS,
    MappingExpectation,
    build_cell_parts,
    render_table,
)
from dock_pdbqt_samples import SAMPLES, PdbqtSample

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from rnp.config import validate_document  # noqa: E402
from rnp.docking._atom_counts import atom_count_problems  # noqa: E402
from rnp.docking.mapping import AtomMapping  # noqa: E402

_RETAINED_SHORTS = ("H", "RP", "RN")


def cell_id(expectation: MappingExpectation) -> str:
    merge_text = "+".join(expectation.merge) if expectation.merge else "none"
    return f"{expectation.sample_label} merge={merge_text}"


def sample_of(expectation: MappingExpectation) -> PdbqtSample:
    return next(sample for sample in SAMPLES if sample.label == expectation.sample_label)


def reconstruction_evidence(tolerance: float) -> dict[str, object]:
    """The declared all-true reconstruction comparison with fixed coordinate numbers."""
    return {
        "heavy_atom_graph_match": True,
        "bond_orders_match": True,
        "aromaticity_match": True,
        "formal_charges_match": True,
        "partial_charges_valid": True,
        "stereo_match": True,
        "atom_counts_match": True,
        "max_coordinate_deviation_angstrom": 0.001,
        "declared_coordinate_tolerance_angstrom": tolerance,
    }


def forward_literal(mapping: AtomMapping) -> tuple[tuple[int, str], ...]:
    return tuple(
        (entry["pdbqt_atom_index"], ROLE_SHORTS[entry["role"]]) for entry in mapping.forward
    )


def reverse_literal(mapping: AtomMapping) -> tuple[tuple[int, str, tuple[int, ...]], ...]:
    return tuple(
        (
            entry["sdf_atom_index"],
            ROLE_SHORTS[entry["role"]],
            tuple(entry["merged_hydrogen_sdf_indices"]),
        )
        for entry in mapping.reverse
    )


@pytest.mark.parametrize("expectation", EXPECTATIONS, ids=cell_id)
def test_cell_matches_the_observed_literals(expectation: MappingExpectation):
    sample = sample_of(expectation)
    protocol, _, pdbqt, mapping = build_cell_parts(sample, expectation.merge)
    rows = mapping.mapping

    assert isinstance(mapping, AtomMapping)
    assert pdbqt.status == "written"
    assert pdbqt.sha256 == expectation.pdbqt_sha256
    if expectation.merge == ("H",):
        assert pdbqt.sha256 == sample.expected_sha256

    role_counts = Counter(row["role"] for row in rows)
    assert role_counts["heavy"] == expectation.heavy
    assert role_counts["retained_polar_hydrogen"] == expectation.retained_polar
    assert role_counts["retained_nonpolar_hydrogen"] == expectation.retained_nonpolar
    assert role_counts["merged_polar_hydrogen"] == expectation.merged_polar
    assert role_counts["merged_nonpolar_hydrogen"] == expectation.merged_nonpolar

    counts = pdbqt.atom_counts
    assert counts is not None
    assert counts["pdbqt_atoms"] == expectation.pdbqt_atoms
    assert counts["sdf_atoms"] == expectation.sdf_atoms
    assert counts["pdbqt_heavy_atoms"] == expectation.heavy
    assert counts["pdbqt_polar_hydrogens"] == expectation.retained_polar
    assert counts["pdbqt_nonpolar_hydrogens"] == expectation.retained_nonpolar
    assert counts["merged_hydrogens"] == (
        expectation.merged_polar + expectation.merged_nonpolar
    )

    origin_counts = Counter(row["mapping_origin"] for row in rows)
    assert origin_counts["source_hydrogen"] == expectation.source_hydrogen_rows
    assert origin_counts["equivalent_hydrogen"] == expectation.equivalent_hydrogen_rows
    assert origin_counts["added_hydrogen"] == expectation.added_hydrogen_rows

    assert tuple(row["source_atom_id"] for row in rows) == expectation.source_ids
    assert tuple(row["ad4_atom_type"] for row in rows) == expectation.ad4
    assert forward_literal(mapping) == expectation.forward
    assert reverse_literal(mapping) == expectation.reverse
    assert tuple(row["role"] for row in rows) == tuple(
        ROLE_SHORT_TO_FULL[short] for _, short in expectation.forward
    )

    assert [row["sdf_atom_index"] for row in rows] == list(range(expectation.sdf_atoms))
    for row in rows:
        if row["role"] == "heavy":
            assert row["owner_sdf_atom_index"] is None
        else:
            owner = rows[row["owner_sdf_atom_index"]]
            assert owner["role"] == "heavy"
            assert owner["sdf_atom_index"] == row["owner_sdf_atom_index"]
            if row["role"].startswith("merged_"):
                assert row["pdbqt_atom_index"] == owner["pdbqt_atom_index"]
            else:
                assert row["pdbqt_atom_index"] != owner["pdbqt_atom_index"]
        if row["mapping_origin"] == "added_hydrogen":
            assert row["source_atom_index"] is None
        else:
            assert row["source_atom_index"] is not None
        if row["mapping_origin"] == "equivalent_hydrogen":
            assert row["equivalent_source_atom_ids"]
        else:
            assert row["equivalent_source_atom_ids"] is None

    assert mapping.counts == {
        "source_heavy_atoms": expectation.heavy,
        "sdf_atoms": expectation.sdf_atoms,
        "sdf_heavy_atoms": expectation.heavy,
        "pdbqt_atoms": expectation.pdbqt_atoms,
        "pdbqt_heavy_atoms": expectation.heavy,
        "pdbqt_polar_hydrogens": expectation.retained_polar,
        "pdbqt_nonpolar_hydrogens": expectation.retained_nonpolar,
        "merged_hydrogens": expectation.merged_polar + expectation.merged_nonpolar,
    }

    tolerance = protocol["tolerances"]["prepared_coordinate_angstrom"]
    record = mapping.record_with(reconstruction_evidence(tolerance))
    assert record["status"] == "prepared"
    assert record["reason_codes"] == []
    validate_document(record, "dock_atom_mapping", "atom mapping record")
    assert atom_count_problems(record, "atom_mapping[test]") == []


def test_forward_and_reverse_are_mutually_inverse_and_merge_moves_hydrogens_only():
    for sample in SAMPLES:
        heavy_identity_by_merge: dict[tuple[str, ...], list[dict]] = {}
        sdf_indices_by_merge: dict[tuple[str, ...], list[int]] = {}
        for merge in MERGE_SETTINGS:
            _, _, pdbqt, mapping = build_cell_parts(sample, merge)
            rows = mapping.mapping
            counts = pdbqt.atom_counts
            assert counts is not None
            heavy = [row for row in rows if row["role"] == "heavy"]
            retained = [row for row in rows if row["role"].startswith("retained_")]
            merged = [row for row in rows if row["role"].startswith("merged_")]
            assert len(rows) == len(heavy) + len(retained) + len(merged)
            forward = list(mapping.forward)
            assert [entry["sdf_atom_index"] for entry in forward] == list(range(len(rows)))
            primary = sorted(
                entry["pdbqt_atom_index"]
                for entry in forward
                if not entry["role"].startswith("merged_")
            )
            assert primary == list(range(counts["pdbqt_atoms"]))
            assert len(mapping.reverse) == counts["pdbqt_atoms"]
            reverse = {entry["pdbqt_atom_index"]: entry for entry in mapping.reverse}
            assert sorted(reverse) == list(range(counts["pdbqt_atoms"]))
            for index, entry in enumerate(forward):
                target = reverse[entry["pdbqt_atom_index"]]
                if entry["role"].startswith("merged_"):
                    assert index in target["merged_hydrogen_sdf_indices"]
                else:
                    assert target["sdf_atom_index"] == index
                    assert target["role"] == entry["role"]
                assert target["sdf_atom_index"] not in target["merged_hydrogen_sdf_indices"]
            covered: list[int] = []
            for entry in mapping.reverse:
                assert entry["sdf_atom_index"] not in entry["merged_hydrogen_sdf_indices"]
                covered.append(entry["sdf_atom_index"])
                covered.extend(entry["merged_hydrogen_sdf_indices"])
            assert sorted(covered) == list(range(len(rows)))
            # Observed (see dock_mapping_acceptance): merging only moves hydrogens, so
            # every heavy-row field survives across the four settings except the PDBQT
            # index, which is Meeko's own output-tree numbering and follows the hydrogen
            # tree; the SDF atom set itself is untouched.
            heavy_identity_by_merge[merge] = [
                {field: row[field] for field in row if field != "pdbqt_atom_index"}
                for row in heavy
            ]
            sdf_indices_by_merge[merge] = [row["sdf_atom_index"] for row in rows]
        reference = MERGE_SETTINGS[0]
        for merge in MERGE_SETTINGS[1:]:
            assert heavy_identity_by_merge[merge] == heavy_identity_by_merge[reference]
            assert sdf_indices_by_merge[merge] == sdf_indices_by_merge[reference]


def test_fixture_holds_the_complete_seven_by_four_grid_of_literal_cells():
    labels = [sample.label for sample in SAMPLES]
    assert len(EXPECTATIONS) == 28
    assert [(cell.sample_label, cell.merge) for cell in EXPECTATIONS] == [
        (label, merge) for label in labels for merge in MERGE_SETTINGS
    ]
    for cell in EXPECTATIONS:
        assert re.fullmatch(r"[0-9a-f]{64}", cell.pdbqt_sha256)
        assert cell.pdbqt_sha256 != "0" * 64
        assert len(cell.forward) == cell.sdf_atoms
        assert len(cell.reverse) == cell.pdbqt_atoms
        assert len(cell.source_ids) == cell.sdf_atoms
        assert len(cell.ad4) == cell.sdf_atoms
        assert all(short in ROLE_SHORT_TO_FULL for _, short in cell.forward)
        assert all(short in _RETAINED_SHORTS for _, short, _ in cell.reverse)
        assert all(len(set(merged)) == len(merged) for _, _, merged in cell.reverse)
        observed = (
            cell.pdbqt_atoms,
            cell.sdf_atoms,
            cell.heavy,
            cell.retained_polar,
            cell.retained_nonpolar,
            cell.merged_polar,
            cell.merged_nonpolar,
            cell.source_hydrogen_rows,
            cell.equivalent_hydrogen_rows,
            cell.added_hydrogen_rows,
        )
        assert all(count >= 0 for count in observed)  # no placeholder counts
        assert cell.forward and cell.reverse and cell.ad4
        assert all(ad4 for ad4 in cell.ad4)  # no placeholder AD4 types
        assert all(atom_id is None or atom_id for atom_id in cell.source_ids)
        assert cell.pdbqt_atoms == (
            cell.heavy + cell.retained_polar + cell.retained_nonpolar
        )
        assert cell.sdf_atoms == (
            cell.heavy
            + cell.retained_polar
            + cell.retained_nonpolar
            + cell.merged_polar
            + cell.merged_nonpolar
        )
        assert cell.sdf_atoms - cell.heavy == (
            cell.source_hydrogen_rows
            + cell.equivalent_hydrogen_rows
            + cell.added_hydrogen_rows
        )


def test_building_is_deterministic_and_the_rendered_table_is_stable():
    cell = EXPECTATIONS[0]
    assert (cell.sample_label, cell.merge) == ("ethanol", ("H",))
    sample = sample_of(cell)
    builds = [build_cell_parts(sample, cell.merge)[3] for _ in range(3)]
    assert builds[0] == builds[1] == builds[2]
    assert builds[0].forward == builds[1].forward == builds[2].forward
    assert builds[0].reverse == builds[1].reverse == builds[2].reverse

    rows = render_table()
    assert rows == render_table()
    assert len(rows) == len(EXPECTATIONS) + 1
    assert rows[0].startswith("| sample |")
    row = rows[1]
    assert row.startswith("| ethanol |")
    assert cell.pdbqt_sha256[:16] in row
    for line in rows:
        assert re.search(r"\d{4}-\d{2}-\d{2}", line) is None
        assert re.search(r"\d{2}:\d{2}", line) is None
