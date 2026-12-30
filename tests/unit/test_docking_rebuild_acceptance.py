"""M3.3.4 joint acceptance: replay the 28 observed rebuild cells against their literals.

Replays the joint acceptance grid (the seven synthetic samples of ``dock_pdbqt_samples``
under the four allowed ``merge_these_atom_types`` settings of ``dock_mapping_acceptance``)
through ``rebuild_ligand_from_pdbqt`` and asserts the exact observed constants recorded as
literals in ``dock_rebuild_acceptance``: every field of the rebuild report (counts,
charges, canonical SMILES, per-atom types, formal charges, aromaticity, merged-hydrogen
bookkeeping, the bond list, the stereo elements, the torsion tree and TORSDOF), the
schema validity and self-consistency of the report, the returned RDKit molecule (canonical
SMILES, bond list, one 3D conformer at the structure coordinates, one connected
component), and the SHA-256 binding. For the default ``["H"]`` merge setting the hash must
also equal the ``dock_pdbqt_samples`` hash, and every hash must equal the
``dock_mapping_acceptance`` cell of the same sample and merge, so the three fixtures
cannot drift. The literals are regression constants of the locked dock environment, not a
scientific value: nothing here claims that a rebuilt ligand binds, is active or was
validated. The module-level importorskip keeps the whole file out of environments without
the optional ``dock`` extra (the Windows development environment); the locked dock
environment (official target, WSL) runs it.
"""

from __future__ import annotations

import re

import pytest
from dock_mapping_acceptance import EXPECTATIONS as MAPPING_EXPECTATIONS
from dock_mapping_acceptance import MERGE_SETTINGS, build_cell_parts
from dock_pdbqt_samples import SAMPLES, PdbqtSample

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from dock_rebuild_acceptance import (  # noqa: E402
    EXPECTATIONS,
    RebuildExpectation,
    render_table,
)

from rnp.config import validate_document  # noqa: E402
from rnp.docking.rebuild import (  # noqa: E402
    rebuild_ligand_from_pdbqt,
    rebuild_record_problems,
)
from rnp.structures import chem  # noqa: E402

SCHEMA_NAME = "dock_pdbqt_rebuild"


def cell_id(expectation: RebuildExpectation) -> str:
    merge_text = "+".join(expectation.merge) if expectation.merge else "none"
    return f"{expectation.sample_label} merge={merge_text}"


def sample_of(expectation: RebuildExpectation) -> PdbqtSample:
    return next(sample for sample in SAMPLES if sample.label == expectation.sample_label)


def cells_of(sample_label: str) -> list[RebuildExpectation]:
    return [cell for cell in EXPECTATIONS if cell.sample_label == sample_label]


def molecule_bonds(molecule: object) -> tuple[tuple[int, int, str], ...]:
    """The ``(atom_1, atom_2, bond_type)`` triples of an RDKit molecule, record-sorted."""
    bonds = []
    for bond in molecule.GetBonds():
        first, second = sorted((int(bond.GetBeginAtomIdx()), int(bond.GetEndAtomIdx())))
        if bond.GetIsAromatic() or str(bond.GetBondType()) == "AROMATIC":
            bond_type = "aromatic"
        else:
            bond_type = str(bond.GetBondType()).lower()
        bonds.append((first, second, bond_type))
    bonds.sort()
    return tuple(bonds)


def conformer_coordinates(molecule: object) -> tuple[tuple[float, float, float], ...]:
    conformer = molecule.GetConformer()
    return tuple(
        (
            conformer.GetAtomPosition(index).x,
            conformer.GetAtomPosition(index).y,
            conformer.GetAtomPosition(index).z,
        )
        for index in range(molecule.GetNumAtoms())
    )


# --- (a) the 28 cells replay their literals -------------------------------------------------------
@pytest.mark.parametrize("expectation", EXPECTATIONS, ids=cell_id)
def test_cell_rebuild_matches_every_observed_literal(expectation: RebuildExpectation):
    sample = sample_of(expectation)
    _protocol, _preparation, pdbqt, _mapping = build_cell_parts(sample, expectation.merge)
    result = rebuild_ligand_from_pdbqt(pdbqt.pdbqt)
    record = result.record

    assert pdbqt.status == "written"
    assert result.status == "rebuilt"
    assert result.reason_codes == ()
    assert result.notes == ()
    assert tuple(record["notes"]) == expectation.notes == ()
    assert record["status"] == "rebuilt"
    assert record["reason_codes"] == []
    validate_document(record, SCHEMA_NAME, "PDBQT rebuild report")
    assert rebuild_record_problems(record) == []
    assert result.sha256 == pdbqt.sha256 == record["pdbqt_sha256"]
    assert record["pdbqt_sha256"] == expectation.pdbqt_sha256

    molecule = record["molecule"]
    structure = record["structure"]
    tree = structure["torsion_tree"]
    assert expectation.atom_count == molecule["atom_count"]
    assert expectation.bond_count == molecule["bond_count"]
    assert expectation.heavy_atoms == molecule["heavy_atoms"]
    assert expectation.hydrogen_atoms == molecule["hydrogen_atoms"]
    assert expectation.retained_polar_hydrogens == molecule["retained_polar_hydrogens"]
    assert expectation.retained_nonpolar_hydrogens == molecule["retained_nonpolar_hydrogens"]
    assert expectation.merged_hydrogens == molecule["merged_hydrogens"]
    assert expectation.formal_charge == molecule["formal_charge"]
    assert expectation.partial_charge_sum == molecule["partial_charge_sum"]
    assert expectation.smiles == molecule["smiles"]
    assert expectation.atom_types == tuple(row["ad4_atom_type"] for row in structure["atoms"])
    assert expectation.atom_formal_charges == tuple(
        row["formal_charge"] for row in molecule["atoms"]
    )
    assert expectation.atom_aromatic == tuple(row["aromatic"] for row in molecule["atoms"])
    assert expectation.atom_merged == tuple(row["merged_hydrogens"] for row in molecule["atoms"])
    assert expectation.bonds == tuple(
        (bond["atom_1"], bond["atom_2"], bond["bond_type"]) for bond in molecule["bonds"]
    )
    assert expectation.stereo == tuple(
        (element["kind"], tuple(element["atoms"]), element["declared"], element["perceived"])
        for element in molecule["stereo_elements"]
    )
    assert expectation.root == tuple(tree["root"])
    assert expectation.branches == tuple(
        (branch["parent"], branch["first"], len(branch["atoms"])) for branch in tree["branches"]
    )
    assert expectation.torsdof == tree["torsdof"]

    # The returned molecule agrees with the record it was rebuilt into.
    rebuilt = result.molecule
    assert rebuilt is not None
    assert chem.canonical_smiles(rebuilt) == expectation.smiles
    assert molecule_bonds(rebuilt) == expectation.bonds
    assert rebuilt.GetNumConformers() == 1
    assert rebuilt.GetConformer().Is3D()
    assert conformer_coordinates(rebuilt) == tuple(
        (row["x"], row["y"], row["z"]) for row in structure["atoms"]
    )
    assert chem.component_count(rebuilt) == 1


# --- (b) structural observations across cells (observations, not laws) ----------------------------
def test_merge_settings_preserve_molecule_identity_of_one_sample():
    # Observed on this grid: merging hydrogens changes only which hydrogens are explicit,
    # never the molecule identity itself.
    for sample in SAMPLES:
        cells = cells_of(sample.label)
        assert [cell.merge for cell in cells] == list(MERGE_SETTINGS)
        assert len({cell.smiles for cell in cells}) == 1
        assert len({cell.formal_charge for cell in cells}) == 1
        assert len({cell.heavy_atoms for cell in cells}) == 1


def test_atom_count_splits_into_heavy_and_hydrogen_atoms():
    for cell in EXPECTATIONS:
        assert cell.atom_count == cell.heavy_atoms + cell.hydrogen_atoms


def test_hydrogen_total_is_the_same_across_the_merge_settings_of_one_sample():
    # Observed on this grid: every setting accounts for the same total number of
    # hydrogens, split between retained (explicit) and merged (folded into the heavy atom).
    for sample in SAMPLES:
        totals = {
            cell.merge: cell.merged_hydrogens + cell.hydrogen_atoms
            for cell in cells_of(sample.label)
        }
        assert len(set(totals.values())) == 1


def test_branches_are_in_branch_line_order_of_the_pdbqt_text():
    for cell in EXPECTATIONS:
        sample = sample_of(cell)
        _protocol, _preparation, pdbqt, _mapping = build_cell_parts(sample, cell.merge)
        branch_lines = [
            (int(tokens[0]) - 1, int(tokens[1]) - 1)
            for tokens in (
                line.split()[1:3]
                for line in pdbqt.pdbqt.decode("ascii").split("\n")
                if line.startswith("BRANCH ")
            )
        ]
        assert [(parent, first) for parent, first, _atoms in cell.branches] == branch_lines
        assert all(branch[2] >= 1 for branch in cell.branches)


# --- (c) fixture completeness ---------------------------------------------------------------------
def test_fixture_holds_the_complete_seven_by_four_grid_of_literal_cells():
    labels = [sample.label for sample in SAMPLES]
    assert len(EXPECTATIONS) == 28
    assert [(cell.sample_label, cell.merge) for cell in EXPECTATIONS] == [
        (label, merge) for label in labels for merge in MERGE_SETTINGS
    ]
    for cell in EXPECTATIONS:
        assert re.fullmatch(r"[0-9a-f]{64}", cell.pdbqt_sha256)
        assert len(set(cell.pdbqt_sha256)) > 1  # not one repeated character
        counts = (
            cell.atom_count,
            cell.bond_count,
            cell.heavy_atoms,
            cell.hydrogen_atoms,
            cell.retained_polar_hydrogens,
            cell.retained_nonpolar_hydrogens,
            cell.merged_hydrogens,
            cell.torsdof,
        )
        assert all(count >= 0 for count in counts)  # no placeholder counts
        assert isinstance(cell.formal_charge, int)  # a charge, not a count: may be negative
        assert len(cell.atom_types) == cell.atom_count
        assert len(cell.atom_formal_charges) == cell.atom_count
        assert len(cell.atom_aromatic) == cell.atom_count
        assert len(cell.atom_merged) == cell.atom_count
        assert cell.bond_count == len(cell.bonds)
        # Holds for these cells: none of the seven samples carries a Flexibility Score
        # REMARK, so TORSDOF always equals the number of BRANCH lines.
        assert cell.torsdof == len(cell.branches)
        assert len(cell.notes) == 0
        assert all(atom_type for atom_type in cell.atom_types)  # no placeholder AD4 types


def test_hashes_agree_with_the_older_fixtures():
    for cell in EXPECTATIONS:
        sample = sample_of(cell)
        if cell.merge == ("H",):
            assert cell.pdbqt_sha256 == sample.expected_sha256
        mapping_cell = next(
            other
            for other in MAPPING_EXPECTATIONS
            if (other.sample_label, other.merge) == (cell.sample_label, cell.merge)
        )
        assert cell.pdbqt_sha256 == mapping_cell.pdbqt_sha256


# --- (d) determinism ------------------------------------------------------------------------------
def test_rebuild_is_deterministic_and_the_rendered_table_is_stable():
    cell = EXPECTATIONS[0]
    assert (cell.sample_label, cell.merge) == ("ethanol", ("H",))
    sample = sample_of(cell)
    _protocol, _preparation, pdbqt, _mapping = build_cell_parts(sample, cell.merge)
    builds = [rebuild_ligand_from_pdbqt(pdbqt.pdbqt) for _ in range(3)]
    assert builds[0].record == builds[1].record == builds[2].record
    assert builds[0].notes == builds[1].notes == builds[2].notes
    assert builds[0].sha256 == builds[1].sha256 == builds[2].sha256
    molecules = [rebuilt.molecule for rebuilt in builds]
    smiles = [chem.canonical_smiles(molecule) for molecule in molecules]
    assert smiles[0] == smiles[1] == smiles[2]
    coordinates = [conformer_coordinates(molecule) for molecule in molecules]
    assert coordinates[0] == coordinates[1] == coordinates[2]

    rows = render_table()
    assert rows == render_table()
    assert len(rows) == len(EXPECTATIONS) + 1 == 29
    assert rows[0].startswith("| sample |")
    row = rows[1]
    assert row.startswith("| ethanol |")
    assert cell.pdbqt_sha256[:16] in row
    for line in rows:
        assert re.search(r"\d{4}-\d{2}-\d{2}", line) is None
        assert re.search(r"\d{2}:\d{2}", line) is None
