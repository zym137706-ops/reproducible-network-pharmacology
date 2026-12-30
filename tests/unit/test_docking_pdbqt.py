"""M3.3.2 ligand PDBQT generation adapter: protocol-driven in-memory conversion.

Everything here is a synthetic engineering fixture, not a G11 scientific decision, and no
test claims that a written PDBQT binds, is active or was validated. The module-level
importorskip keeps the whole file out of environments without the optional ``dock`` extra
(the Windows development environment); the locked dock environment (official target, WSL)
runs it. ``smarts_atom_count`` is the chem adapter primitive added for the rigidify check;
its unit tests live here and therefore run in the locked dock environment.
"""

from __future__ import annotations

import copy
import hashlib
import importlib.metadata
import re
import subprocess
import sys
from pathlib import Path

import pytest
from dock_ligand_support import (
    frozen_lactate,
    ligand_protocol,
    registered_source,
    registry_row,
)
from test_docking_protocol import synthetic_protocol

from rnp.docking import resolve_ligand_state, validate_protocol
from rnp.docking.ligand import LigandPreparation, prepare_conformer, prepare_ligand
from rnp.docking.pdbqt import (
    PDBQT_COORDINATE_ABS_LIMIT,
    PREPARATION_FIELDS,
    REQUIRED_REMARKS,
    WRITER_CONSTANTS,
    DockUnavailable,
    LigandPdbqt,
    write_ligand_pdbqt,
)
from rnp.errors import InputError
from rnp.structures import StructureError, chem

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

import meeko  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]

#: (sdf_atoms, sdf_heavy_atoms, pdbqt_atoms, pdbqt_polar_hydrogens, pdbqt_nonpolar_hydrogens,
#:  merged_hydrogens)
EXPECTED_COUNTS = {
    "CCO": (9, 3, 4, 1, 0, 5),
    "C[C@H](F)O": (9, 4, 5, 1, 0, 4),
    "c1ccccc1O": (13, 7, 8, 1, 0, 5),
    "C/C=C/C": (12, 4, 4, 0, 0, 8),
}


def text_of(error: BaseException) -> str:
    return "\n".join(
        [getattr(error, "message", str(error)), *getattr(error, "details", [])]
    )


def prepared(smiles: str, seed: int = 101) -> tuple[dict, LigandPreparation]:
    """Prepare one conformer of ``smiles`` under the synthetic ligand protocol."""
    protocol = ligand_protocol()
    row = registry_row(smiles, "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=seed, registry=[row]
    )
    assert preparation.record["status"] == "prepared", preparation.record["reason_codes"]
    return protocol, preparation


def prepared_with_meeko(smiles: str, **meeko_changes) -> tuple[dict, LigandPreparation]:
    """Prepare ``smiles`` under the synthetic protocol with changed Meeko settings."""
    protocol = ligand_protocol()
    protocol["preparation"]["meeko"].update(meeko_changes)
    row = registry_row(smiles, "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    assert preparation.record["status"] == "prepared", preparation.record["reason_codes"]
    return protocol, preparation


def forged_preparation(protocol: dict, molecule) -> LigandPreparation:
    """A preparation whose record, files and molecule agree (synthetic test fixture).

    The record is the real record of a prepared ethanol conformer, so it stays internally
    consistent and the record checks pass; the molecule, the recorded SD-file bytes and the
    recorded hash are rebuilt from ``molecule`` so the evidence checks pass and later
    checks (the molecule preconditions) are reached.
    """
    _, real = prepared("CCO")
    record = copy.deepcopy(real.record)
    name = f"{record['ligand_state_id']}_{record['conformer_id']}"
    sdf = chem.sdf_bytes(molecule, name)
    record["outputs"]["ligand_sdf"] = {
        "path": f"ligands/{name}.sdf",
        "sha256": hashlib.sha256(sdf).hexdigest(),
    }
    return LigandPreparation(
        record=record, files={"ligand_sdf": sdf}, molecule=molecule, notes=()
    )


def hydrocarbon_molecule(smiles: str):
    """One-fragment, explicit-hydrogen molecule with one conformer at the origin."""
    molecule = chem.with_hydrogens(chem.molecule_from_smiles(smiles))
    return chem.with_coordinates(
        molecule, [(0.1 * index, 0.0, 0.0) for index in range(molecule.GetNumAtoms())]
    )


def patched_writer(text: str):
    """Return a ``PDBQTWriterLegacy.write_string`` replacement producing exactly ``text``."""

    def fake(setup, **kwargs):
        return text, True, ""

    return fake


# --- constants -------------------------------------------------------------------------------
def test_module_constants_match_the_protocol_contract():
    protocol = synthetic_protocol()
    settings = protocol["preparation"]["meeko"]
    assert set(PREPARATION_FIELDS) == {
        key for key in settings if key not in WRITER_CONSTANTS
    }
    assert len(PREPARATION_FIELDS) == 14
    assert WRITER_CONSTANTS == {
        "add_index_map": True,
        "remove_smiles": False,
        "bad_charge_ok": False,
    }
    assert REQUIRED_REMARKS == ("SMILES", "SMILES IDX", "INDEX MAP")
    assert PDBQT_COORDINATE_ABS_LIMIT == 999.9995


# --- the chem adapter primitive used by the rigidify check -----------------------------------
def test_smarts_atom_count_counts_pattern_atoms():
    assert chem.smarts_atom_count("[#6]-[#8]") == 2
    assert chem.smarts_atom_count("c1ccccc1") == 6
    assert chem.smarts_atom_count("[C,N]") == 1


@pytest.mark.parametrize("smarts", ["[#6-", "", 7])
def test_smarts_atom_count_refuses_unusable_patterns(smarts):
    with pytest.raises(StructureError):
        chem.smarts_atom_count(smarts)


# --- happy path ------------------------------------------------------------------------------
@pytest.mark.parametrize("smiles", ["CCO", "C[C@H](F)O", "c1ccccc1O", "C/C=C/C"])
def test_written_pdbqt_carries_checked_remarks_and_consistent_counts(smiles):
    protocol, preparation = prepared(smiles)
    result = write_ligand_pdbqt(protocol, preparation)

    assert isinstance(result, LigandPdbqt)
    assert result.status == "written"
    assert result.reason_codes == ()
    assert result.notes == ()
    assert result.pdbqt is not None
    assert result.pdbqt.endswith(b"\n")
    assert b"\r" not in result.pdbqt
    assert result.sha256 == hashlib.sha256(result.pdbqt).hexdigest()

    sdf_atoms, sdf_heavy, pdbqt_atoms, polar, nonpolar, merged = EXPECTED_COUNTS[smiles]
    assert result.atom_counts == {
        "sdf_atoms": sdf_atoms,
        "sdf_heavy_atoms": sdf_heavy,
        "pdbqt_atoms": pdbqt_atoms,
        "pdbqt_heavy_atoms": pdbqt_atoms - polar - nonpolar,
        "pdbqt_polar_hydrogens": polar,
        "pdbqt_nonpolar_hydrogens": nonpolar,
        "merged_hydrogens": merged,
    }
    assert isinstance(result.torsdof, int) and result.torsdof >= 0
    assert result.atom_types == tuple(sorted(set(result.atom_types)))
    assert all(
        not atom_type.startswith(("G", "CG")) and atom_type != "W"
        for atom_type in result.atom_types
    )
    assert result.meeko_version == "0.9.0"
    assert result.meeko_settings == {
        **{field: protocol["preparation"]["meeko"][field] for field in PREPARATION_FIELDS},
        **WRITER_CONSTANTS,
    }

    remarks = result.remarks
    assert remarks["smiles_present"] is True
    assert remarks["smiles_idx_present"] is True
    assert remarks["index_map_present"] is True
    assert remarks["h_parent_present"] is (polar + nonpolar > 0)
    assert isinstance(remarks["smiles"], str) and remarks["smiles"]
    assert len(remarks["smiles_idx"]) == pdbqt_atoms - polar - nonpolar
    assert len(remarks["index_map"]) == pdbqt_atoms
    assert len(remarks["h_parent"]) == polar + nonpolar
    assert f"REMARK SMILES {remarks['smiles']}".encode() in result.pdbqt
    assert b"REMARK SMILES IDX" in result.pdbqt
    assert b"REMARK INDEX MAP" in result.pdbqt
    lines = result.pdbqt.decode("ascii").split("\n")
    if polar + nonpolar > 0:
        assert any(line.startswith("REMARK H PARENT ") for line in lines)
    else:
        assert "REMARK H PARENT" in lines  # the bare header without pairs

    # Sanity check of the bytes through Meeko's own reader (not an atom-mapping proof:
    # reconstruction and comparison are later milestones).
    parsed = meeko.PDBQTMolecule(result.pdbqt.decode("ascii"), skip_typing=True)
    rebuilt = meeko.RDKitMolCreate.from_pdbqt_mol(parsed)
    assert len(rebuilt) == 1
    assert chem.canonical_smiles(rebuilt[0]) == chem.canonical_smiles(preparation.molecule)


def test_same_input_twice_gives_identical_bytes_and_ids():
    protocol, preparation = prepared("CCO")
    first = write_ligand_pdbqt(protocol, preparation)
    second = write_ligand_pdbqt(protocol, preparation)
    assert first.pdbqt == second.pdbqt
    assert first.sha256 == second.sha256
    assert first.remarks == second.remarks


def test_repeat_two_writes_identical_bytes():
    protocol, preparation = prepared("CCCCOCC")
    result = write_ligand_pdbqt(protocol, preparation, repeat=2)
    assert result.status == "written"
    assert result.notes == ()
    assert result.reason_codes == ()
    assert result.pdbqt.endswith(b"\n")


def test_frozen_control_writes_with_untouched_crystal_reference():
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    state = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    preparation = prepare_conformer(state, protocol, 101)
    assert preparation.record["status"] == "prepared"

    reference = state.reference
    conformer = reference.GetConformer()

    def positions():
        return [
            (
                conformer.GetAtomPosition(index).x,
                conformer.GetAtomPosition(index).y,
                conformer.GetAtomPosition(index).z,
            )
            for index in range(reference.GetNumAtoms())
        ]

    before_positions = positions()
    record_before = copy.deepcopy(preparation.record)

    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "written"
    assert result.reason_codes == ()
    assert preparation.record == record_before
    assert positions() == before_positions
    # lactate: 11 modelled atoms, 6 heavy, one retained polar hydrogen
    assert result.atom_counts["sdf_atoms"] == 11
    assert result.atom_counts["sdf_heavy_atoms"] == 6
    assert result.atom_counts["pdbqt_polar_hydrogens"] == 1
    assert result.remarks["h_parent_present"] is True


# --- protocol binding and integrity ----------------------------------------------------------
def test_other_protocol_is_refused_naming_both_ids():
    protocol, preparation = prepared("CCO")
    other = ligand_protocol(force_field="uff")
    with pytest.raises(InputError) as caught:
        write_ligand_pdbqt(other, preparation)
    message = text_of(caught.value)
    assert "different protocol" in message
    assert validate_protocol(protocol) in message
    assert validate_protocol(other) in message


def test_blocked_preparation_is_refused():
    protocol = ligand_protocol()
    row = registry_row("CC(N)C(=O)O", "STR0001")  # stereo unspecified -> blocked ligand
    blocked = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    assert blocked.record["status"] == "blocked"
    with pytest.raises(InputError) as caught:
        write_ligand_pdbqt(protocol, blocked)
    message = text_of(caught.value)
    assert "blocked" in message
    assert "no conformer to convert" in message


def test_molecule_changed_in_place_after_preparation_is_refused():
    protocol, preparation = prepared("CCO")
    recorded = preparation.record["outputs"]["ligand_sdf"]["sha256"]
    preparation.molecule.GetAtomWithIdx(0).SetAtomicNum(7)
    with pytest.raises(InputError) as caught:
        write_ligand_pdbqt(protocol, preparation)
    message = text_of(caught.value)
    assert "no longer matches its recorded SD file" in message
    assert recorded in message


def test_inputs_are_not_mutated_by_the_call():
    protocol, preparation = prepared("CCO")
    record_before = copy.deepcopy(preparation.record)
    protocol_before = copy.deepcopy(protocol)
    molecule = preparation.molecule
    name = (
        f"{preparation.record['ligand_state_id']}_"
        f"{preparation.record['conformer_id']}"
    )
    sdf_before = chem.sdf_bytes(molecule, name)

    result = write_ligand_pdbqt(protocol, preparation, repeat=2)

    assert result.status == "written"
    assert preparation.record == record_before
    assert protocol == protocol_before
    assert chem.sdf_bytes(molecule, name) == sdf_before


# --- environment -----------------------------------------------------------------------------
def test_missing_meeko_raises_dock_unavailable(monkeypatch):
    protocol, preparation = prepared("CCO")
    monkeypatch.setitem(sys.modules, "meeko", None)
    with pytest.raises(DockUnavailable):
        write_ligand_pdbqt(protocol, preparation)


def test_other_meeko_version_is_refused_naming_both_versions(monkeypatch):
    protocol, preparation = prepared("CCO")
    original = importlib.metadata.version

    def fake_version(name):
        return "0.8.0" if name == "meeko" else original(name)

    monkeypatch.setattr(importlib.metadata, "version", fake_version)
    with pytest.raises(InputError) as caught:
        write_ligand_pdbqt(protocol, preparation)
    message = text_of(caught.value)
    assert "0.8.0" in message and "0.9.0" in message
    assert "tool_versions.meeko.version" in message


def test_rdkit_version_mismatch_is_refused_naming_both_versions():
    protocol, preparation = prepared("CCO")
    mismatched = ligand_protocol(rdkit_version="0.0.0-other")
    record = copy.deepcopy(preparation.record)
    # The protocol_id is forged so the binding check passes and the RDKit check is reached.
    record["protocol_id"] = validate_protocol(mismatched)
    forged = LigandPreparation(
        record=record,
        files=preparation.files,
        molecule=preparation.molecule,
        notes=preparation.notes,
    )
    with pytest.raises(InputError) as caught:
        write_ligand_pdbqt(mismatched, forged)
    message = text_of(caught.value)
    assert "0.0.0-other" in message and chem.toolkit_version() in message
    assert "tool_versions.rdkit.version" in message


# --- protocol settings -----------------------------------------------------------------------
def test_rigidify_pair_outside_the_smarts_match_is_refused():
    protocol, preparation = prepared_with_meeko(
        "CCO", rigidify_bonds_smarts=["[#6]-[#8]"], rigidify_bonds_indices=[[0, 9]]
    )
    with pytest.raises(InputError) as caught:
        write_ligand_pdbqt(protocol, preparation)
    message = text_of(caught.value)
    assert "rigidify_bonds_indices" in message
    assert "rigidify_bonds_smarts" in message


def test_unparsable_rigidify_smarts_is_refused():
    protocol, preparation = prepared_with_meeko(
        "CCO", rigidify_bonds_smarts=["[#6-"], rigidify_bonds_indices=[[0, 1]]
    )
    with pytest.raises(InputError) as caught:
        write_ligand_pdbqt(protocol, preparation)
    message = text_of(caught.value)
    assert "rigidify_bonds_smarts" in message


def test_valid_rigidify_pair_writes():
    protocol, preparation = prepared_with_meeko(
        "CCO", rigidify_bonds_smarts=["[#6]-[#8]"], rigidify_bonds_indices=[[0, 1]]
    )
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "written"
    assert result.reason_codes == ()


# --- molecule preconditions ------------------------------------------------------------------
@pytest.mark.parametrize(
    ("mode", "needle"),
    [
        ("no_conformer", "exactly one conformer"),
        ("implicit_hydrogens", "implicit hydrogen"),
        ("two_fragments", "one fragment"),
        ("nan_coordinate", "not finite"),
        ("oversize_coordinate", "fixed-width column range"),
    ],
)
def test_molecule_preconditions_are_refused(mode, needle, monkeypatch):
    protocol, _ = prepared("CCO")
    if mode == "no_conformer":
        molecule = chem.with_hydrogens(chem.molecule_from_smiles("CCO"))
        molecule.RemoveAllConformers()
    elif mode == "implicit_hydrogens":
        from rdkit import Chem

        positioned = hydrocarbon_molecule("CCO")
        molecule = Chem.RemoveHs(Chem.Mol(positioned))
    elif mode == "two_fragments":
        molecule = hydrocarbon_molecule("CCO.CCO")
    else:
        from rdkit.Geometry import Point3D

        molecule = hydrocarbon_molecule("CCO")
        if mode == "nan_coordinate":
            molecule.GetConformer().SetAtomPosition(0, Point3D(float("nan"), 0.0, 0.0))
        else:
            assert 1e5 > PDBQT_COORDINATE_ABS_LIMIT
            molecule.GetConformer().SetAtomPosition(0, Point3D(1e5, 0.0, 0.0))
    if mode in ("no_conformer", "nan_coordinate"):
        # These defects cannot survive the SD-file round trip (a missing conformer is
        # re-created from the written coordinates and RDKit refuses "nan" columns), so
        # the read-back of the recorded bytes is stood in for here.
        monkeypatch.setattr(chem, "molecule_from_sdf", lambda data: molecule)
    preparation = forged_preparation(protocol, molecule)
    with pytest.raises(InputError) as caught:
        write_ligand_pdbqt(protocol, preparation)
    assert needle in text_of(caught.value)


# --- Meeko tool failures ---------------------------------------------------------------------
def test_untypable_molecule_blocks_preparation_failed_with_meeko_error():
    # C[Se]C has no MMFF parameters, so the ligand is prepared without force-field
    # optimisation; the un-typable selenium then fails inside Meeko's writer.
    protocol = ligand_protocol(force_field_optimize=False)
    row = registry_row("C[Se]C", "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    assert preparation.record["status"] == "prepared", preparation.record["reason_codes"]
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "blocked"
    assert result.reason_codes == ("preparation_failed",)
    assert result.pdbqt is None
    assert result.sha256 is None
    assert result.atom_counts is None
    assert result.torsdof is None
    assert result.remarks is None
    assert any("atom number 1" in note for note in result.notes), result.notes
    assert result.meeko_version == "0.9.0"
    assert set(result.meeko_settings) == set(PREPARATION_FIELDS) | set(WRITER_CONSTANTS)


def test_meeko_prepare_exception_blocks_preparation_failed(monkeypatch):
    protocol, preparation = prepared("CCO")

    def boom(self, molecule):
        raise RuntimeError("boom")

    monkeypatch.setattr(meeko.MoleculePreparation, "prepare", boom)
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "blocked"
    assert result.reason_codes == ("preparation_failed",)
    assert any(
        "RuntimeError" in note and "boom" in note for note in result.notes
    ), result.notes


def test_multiple_setups_block_without_picking_one(monkeypatch):
    protocol, preparation = prepared("CCO")
    original = meeko.MoleculePreparation.prepare

    def twice(self, molecule):
        setups = original(self, molecule)
        return [setups[0], setups[0]]

    monkeypatch.setattr(meeko.MoleculePreparation, "prepare", twice)
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "blocked"
    assert result.reason_codes == ("multiple_molecule_setups",)
    assert any("2 molecule setups" in note for note in result.notes)


def test_zero_setups_block_preparation_failed(monkeypatch):
    protocol, preparation = prepared("CCO")
    monkeypatch.setattr(
        meeko.MoleculePreparation, "prepare", lambda self, molecule: []
    )
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "blocked"
    assert result.reason_codes == ("preparation_failed",)
    assert any("no molecule setup" in note for note in result.notes)


# --- pseudo atoms ----------------------------------------------------------------------------
def test_macrocycle_glue_atoms_block_as_unsupported_pseudoatom():
    protocol, preparation = prepared("C1CCCCCCCCCCC1")
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "blocked"
    assert result.reason_codes == ("unsupported_pseudoatom",)
    assert result.pdbqt is None
    assert any("G0" in note and "CG0" in note for note in result.notes), result.notes


def test_rigid_macrocycle_writes_without_pseudo_atoms():
    protocol, preparation = prepared_with_meeko(
        "C1CCCCCCCCCCC1", rigid_macrocycles=True
    )
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "written"
    assert result.reason_codes == ()
    assert all(
        not atom_type.startswith(("G", "CG")) and atom_type != "W"
        for atom_type in result.atom_types
    )


def test_hydrate_blocks_as_unsupported_pseudoatom_naming_water():
    protocol, preparation = prepared_with_meeko("CCO", hydrate=True)
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "blocked"
    assert result.reason_codes == ("unsupported_pseudoatom",)
    assert any("W" in note for note in result.notes), result.notes


# --- REMARK consistency ----------------------------------------------------------------------
def real_written_text(protocol: dict, preparation: LigandPreparation) -> str:
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "written", result.notes
    return result.pdbqt.decode("ascii")


@pytest.mark.parametrize("defect", ["missing", "duplicate", "score", "torsdof"])
def test_macrocycle_exception_requires_matching_setup_evidence(monkeypatch, defect):
    protocol, preparation = prepared_with_meeko("C1CCCCCCCCCCC1", untyped_macrocycles=True)
    raw = real_written_text(protocol, preparation)
    lines = raw.splitlines()
    score, = [line for line in lines if line.startswith("REMARK Flexibility Score:")]
    assert lines[-1] == "TORSDOF 0"
    branches = sum(line.startswith("BRANCH ") for line in lines)
    assert branches > 0
    if defect == "missing":
        lines.remove(score)
        # A missing remark must not let the writer revert to ordinary branch counting.
        lines[-1] = f"TORSDOF {branches}"
    elif defect == "duplicate":
        lines.insert(0, score)
    elif defect == "score":
        lines[lines.index(score)] = f"REMARK Flexibility Score: {float(score.split()[-1])+1:8.3f}"
    else:
        lines[-1] = f"TORSDOF {branches}"
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy, "write_string", patched_writer("\n".join(lines) + "\n")
    )
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "blocked"
    assert result.reason_codes == ("preparation_failed",)
    assert result.pdbqt is None and result.sha256 is None
    assert ("TORSDOF" if defect == "torsdof" else "Flexibility Score") in result.notes[0]


def alter_line(lines: list[str], old: str, new: str) -> list[str]:
    assert old in lines, (old, lines)
    return [new if line == old else line for line in lines]


@pytest.mark.parametrize(
    ("mode", "named"),
    [
        ("drop_smiles", "SMILES"),
        ("empty_smiles", "SMILES"),
        ("drop_smiles_idx", "SMILES IDX"),
        ("truncate_index_map", "INDEX MAP"),
        ("serial_out_of_range", "SMILES IDX"),
        ("drop_h_parent_pair", "H PARENT"),
    ],
)
def test_remark_defects_block_missing_pdbqt_remark(monkeypatch, mode, named):
    protocol, preparation = prepared("CCO")
    text = real_written_text(protocol, preparation)
    lines = text.split("\n")
    smiles_line = next(
        line
        for line in lines
        if line.startswith("REMARK SMILES ") and not line.startswith("REMARK SMILES IDX")
    )
    idx_line = next(line for line in lines if line.startswith("REMARK SMILES IDX"))
    index_map_line = next(line for line in lines if line.startswith("REMARK INDEX MAP"))
    h_parent_line = next(
        line for line in lines if line.startswith("REMARK H PARENT ")
    )
    if mode == "drop_smiles":
        lines = [line for line in lines if line != smiles_line]
    elif mode == "empty_smiles":
        lines = alter_line(lines, smiles_line, "REMARK SMILES ")
    elif mode == "drop_smiles_idx":
        lines = [line for line in lines if not line.startswith("REMARK SMILES IDX")]
    elif mode == "truncate_index_map":
        lines = alter_line(lines, index_map_line, index_map_line[: -len(" 9 4")])
    elif mode == "serial_out_of_range":
        lines = alter_line(lines, idx_line, idx_line[: -len("3 3")] + "3 9")
    else:
        lines = alter_line(lines, h_parent_line, "REMARK H PARENT")
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy, "write_string", patched_writer("\n".join(lines))
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    assert result.pdbqt is None and result.sha256 is None
    assert any(named in note for note in result.notes), result.notes
    assert result.remarks is not None  # partial remark facts are retained
    assert set(result.remarks) == {
        "smiles",
        "smiles_idx",
        "index_map",
        "h_parent",
        "smiles_present",
        "smiles_idx_present",
        "index_map_present",
        "h_parent_present",
    }


def test_merging_all_hydrogens_writes_without_h_parent():
    protocol, preparation = prepared_with_meeko(
        "CCO", merge_these_atom_types=["H", "HD"]
    )
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "written"
    assert result.reason_codes == ()
    assert result.atom_counts["pdbqt_atoms"] == 3
    assert result.atom_counts["pdbqt_heavy_atoms"] == 3
    assert result.atom_counts["pdbqt_polar_hydrogens"] == 0
    assert result.atom_counts["merged_hydrogens"] == 6
    assert result.remarks["h_parent_present"] is False
    assert result.remarks["h_parent"] == []
    assert "REMARK H PARENT" in result.pdbqt.decode("ascii").split("\n")


def test_smiles_idx_may_not_cover_a_retained_polar_hydrogen_serial(monkeypatch):
    protocol, preparation = prepared("CCO")
    lines = real_written_text(protocol, preparation).split("\n")
    idx_line = next(line for line in lines if line.startswith("REMARK SMILES IDX"))
    # Ethanol keeps one polar hydrogen as PDBQT serial 4, which H PARENT already describes.
    lines = alter_line(lines, idx_line, idx_line + " 1 4")
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy, "write_string", patched_writer("\n".join(lines))
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    assert any("SMILES IDX" in note for note in result.notes), result.notes


def test_h_parent_pairs_without_a_retained_polar_hydrogen_are_refused(monkeypatch):
    protocol, preparation = prepared_with_meeko(
        "CCO", merge_these_atom_types=["H", "HD"]
    )
    lines = real_written_text(protocol, preparation).split("\n")
    assert "REMARK H PARENT" in lines  # bare header: every hydrogen was merged
    lines = alter_line(lines, "REMARK H PARENT", "REMARK H PARENT 1 3")
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy, "write_string", patched_writer("\n".join(lines))
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    assert any("H PARENT" in note for note in result.notes), result.notes


@pytest.mark.parametrize("repeat", [0, 3, -1, True, "2", 1.0, None])
def test_repeat_must_be_one_or_two(repeat):
    protocol, preparation = prepared("CCO")
    with pytest.raises(ValueError):
        write_ligand_pdbqt(protocol, preparation, repeat=repeat)


# --- structural validation -------------------------------------------------------------------
@pytest.mark.parametrize(
    ("mode", "needle"),
    [
        ("nan_column", "not finite"),
        ("wide_coordinate", "columns, expected 79"),
        ("unknown_record", "not an allowed PDBQT record type"),
        ("missing_torsdof", "TORSDOF"),
    ],
)
def test_structural_defects_block_preparation_failed(monkeypatch, mode, needle):
    protocol, preparation = prepared("CCO")
    text = real_written_text(protocol, preparation)
    lines = text.split("\n")
    first_atom = next(line for line in lines if line.startswith("ATOM"))
    torsdof_index = next(
        index for index, line in enumerate(lines) if line.startswith("TORSDOF")
    )
    if mode == "nan_column":
        altered = lines[: lines.index(first_atom)] + [
            first_atom[:30] + "     nan" + first_atom[38:]
        ] + lines[lines.index(first_atom) + 1 :]
    elif mode == "wide_coordinate":
        altered = lines[: lines.index(first_atom)] + [
            first_atom[:30] + " -12.3456" + first_atom[38:]
        ] + lines[lines.index(first_atom) + 1 :]
    elif mode == "unknown_record":
        altered = lines[:torsdof_index] + ["FOO  bogus"] + lines[torsdof_index:]
    else:
        altered = [line for line in lines if not line.startswith("TORSDOF")]
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy, "write_string", patched_writer("\n".join(altered))
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("preparation_failed",)
    notes = "\n".join(result.notes)
    assert needle in notes
    assert re.search(r"line \d+", notes), result.notes


# --- repeat determinism ----------------------------------------------------------------------
def test_repeat_two_with_differing_bytes_names_both_hashes(monkeypatch):
    protocol, preparation = prepared("CCO")
    original_write = meeko.PDBQTWriterLegacy.write_string
    returned: list[str] = []

    def alternating(setup, **kwargs):
        text, ok, error = original_write(setup, **kwargs)
        if len(returned) == 1:
            lines = text.split("\n")
            for index, line in enumerate(lines):
                if line.startswith("ATOM"):
                    shifted = float(line[30:38]) + 0.125
                    lines[index] = line[:30] + format(shifted, "8.3f") + line[38:]
                    break
            text = "\n".join(lines)
        returned.append(text)
        return text, ok, error

    monkeypatch.setattr(meeko.PDBQTWriterLegacy, "write_string", alternating)
    with pytest.raises(InputError) as caught:
        write_ligand_pdbqt(protocol, preparation, repeat=2)
    message = text_of(caught.value)
    assert "not reproducible" in message
    first_hash = hashlib.sha256(returned[0].encode("utf-8")).hexdigest()
    second_hash = hashlib.sha256(returned[1].encode("utf-8")).hexdigest()
    assert first_hash != second_hash
    assert first_hash in message and second_hash in message
    assert preparation.record["ligand_state_id"] in message


# --- no disk writes and no import-time Meeko -------------------------------------------------
def test_library_writes_no_files(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)

    def snapshot():
        return sorted(str(path.relative_to(tmp_path)) for path in tmp_path.rglob("*"))

    before = snapshot()
    protocol, preparation = prepared("CCO")
    written = write_ligand_pdbqt(protocol, preparation, repeat=2)
    assert written.status == "written"
    macro, macro_preparation = prepared("C1CCCCCCCCCCC1")
    blocked = write_ligand_pdbqt(macro, macro_preparation)
    assert blocked.status == "blocked"
    assert snapshot() == before == []


def test_docking_package_and_pdbqt_module_import_without_dock_dependencies():
    script = (
        "import sys\n"
        "for name in ('rdkit', 'meeko', 'scipy', 'gemmi', 'tqdm'):\n"
        "    sys.modules[name] = None\n"
        "import rnp.docking\n"
        "import rnp.docking.pdbqt\n"
        "assert 'meeko' not in sys.modules or sys.modules['meeko'] is None\n"
        "print('imported')\n"
    )
    completed = subprocess.run(
        [sys.executable, "-c", script],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "imported"


# --- retained hydrogens of any REMARK H PARENT type (F01) --------------------------------------
def prepared_fast_with_merge(smiles: str, merge: list[str]) -> tuple[dict, LigandPreparation]:
    """Prepare ``smiles`` without force-field optimisation and with ``merge`` (test helper)."""
    protocol = ligand_protocol(force_field_optimize=False)
    protocol["preparation"]["meeko"]["merge_these_atom_types"] = merge
    row = registry_row(smiles, "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    assert preparation.record["status"] == "prepared", preparation.record["reason_codes"]
    return protocol, preparation


@pytest.mark.parametrize(
    (
        "merge",
        "pdbqt_atoms",
        "polar",
        "nonpolar",
        "merged",
        "h_parent_pairs",
        "torsdof",
        "present",
    ),
    [
        (["H"], 4, 1, 0, 5, 1, 1, True),
        (["H", "HD"], 3, 0, 0, 6, 0, 0, False),
        ([], 9, 1, 5, 0, 6, 2, True),
        (["HD"], 8, 0, 5, 1, 5, 1, True),
    ],
)
def test_merge_settings_give_retained_hydrogen_counts(
    merge, pdbqt_atoms, polar, nonpolar, merged, h_parent_pairs, torsdof, present
):
    """Every merge setting writes, and H PARENT holds one pair per retained hydrogen."""
    protocol, preparation = prepared_fast_with_merge("CCO", merge)
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "written", result.notes
    assert result.reason_codes == ()
    assert result.atom_counts == {
        "sdf_atoms": 9,
        "sdf_heavy_atoms": 3,
        "pdbqt_atoms": pdbqt_atoms,
        "pdbqt_heavy_atoms": 3,
        "pdbqt_polar_hydrogens": polar,
        "pdbqt_nonpolar_hydrogens": nonpolar,
        "merged_hydrogens": merged,
    }
    assert result.torsdof == torsdof
    remarks = result.remarks
    assert remarks["h_parent_present"] is present
    assert len(remarks["h_parent"]) == h_parent_pairs
    # SMILES IDX covers the three heavy atoms only; with H PARENT it partitions the atoms.
    assert sorted(pair[0] for pair in remarks["smiles_idx"]) == [1, 2, 3]
    assert sorted(pair[1] for pair in remarks["smiles_idx"]) == sorted(
        set(range(1, pdbqt_atoms + 1)) - {pair[1] for pair in remarks["h_parent"]}
    )
    assert sorted(pair[1] for pair in remarks["index_map"]) == list(
        range(1, pdbqt_atoms + 1)
    )


def test_long_molecule_keeps_all_nonpolar_hydrogens():
    """Hexane under merge ['HD'] retains 14 nonpolar hydrogens; H PARENT wraps over lines."""
    protocol, preparation = prepared_fast_with_merge("CCCCCC", ["HD"])
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "written", result.notes
    assert result.reason_codes == ()
    assert result.atom_counts == {
        "sdf_atoms": 20,
        "sdf_heavy_atoms": 6,
        "pdbqt_atoms": 20,
        "pdbqt_heavy_atoms": 6,
        "pdbqt_polar_hydrogens": 0,
        "pdbqt_nonpolar_hydrogens": 14,
        "merged_hydrogens": 0,
    }
    assert result.torsdof == 5
    remarks = result.remarks
    assert remarks["h_parent_present"] is True
    assert len(remarks["h_parent"]) == 14
    assert len(remarks["smiles_idx"]) == 6
    assert sorted(pair[0] for pair in remarks["smiles_idx"]) == [1, 2, 3, 4, 5, 6]
    lines = result.pdbqt.decode("ascii").split("\n")
    assert sum(1 for line in lines if line.startswith("REMARK H PARENT ")) >= 2


def _rebuild_h_parent_line(line: str, drop_pair: tuple[str, str] | None) -> str:
    """Return the H PARENT line without ``drop_pair`` (test helper over its tokens)."""
    tokens = line.split()
    kept = [
        token
        for position in range(3, len(tokens), 2)
        if (tokens[position], tokens[position + 1]) != drop_pair
        for token in tokens[position : position + 2]
    ]
    return " ".join(tokens[:3] + kept)


@pytest.mark.parametrize(
    ("label", "dropped"),
    [("nonpolar_hydrogen", ("1", "5")), ("polar_hydrogen", ("3", "9"))],
)
def test_dropped_h_parent_pair_of_retained_hydrogen_blocks(monkeypatch, label, dropped):
    """A retained hydrogen (either type) missing from SMILES IDX and H PARENT blocks."""
    protocol, preparation = prepared_fast_with_merge("CCO", [])
    lines = real_written_text(protocol, preparation).split("\n")
    h_parent_line = next(line for line in lines if line.startswith("REMARK H PARENT"))
    lines = alter_line(lines, h_parent_line, _rebuild_h_parent_line(h_parent_line, dropped))
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy, "write_string", patched_writer("\n".join(lines))
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    assert any("H PARENT" in note for note in result.notes), result.notes


@pytest.mark.parametrize(
    ("label", "extra_pair", "needle"),
    [
        ("serial_in_both", " 1 4", "partition the PDBQT atoms"),
        ("non_hydrogen_child", " 1 1", "are not hydrogen-typed"),
    ],
)
def test_bad_h_parent_child_blocks(monkeypatch, label, extra_pair, needle):
    """A child that is also a SMILES IDX atom, or not hydrogen-typed, blocks."""
    protocol, preparation = prepared_fast_with_merge("CCO", [])
    lines = real_written_text(protocol, preparation).split("\n")
    h_parent_line = next(line for line in lines if line.startswith("REMARK H PARENT"))
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy,
        "write_string",
        patched_writer("\n".join(alter_line(lines, h_parent_line, h_parent_line + extra_pair))),
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    assert any(
        "H PARENT" in note and needle in note for note in result.notes
    ), result.notes


# --- SMILES IDX first column and SMILES value (F04) --------------------------------------------
@pytest.mark.parametrize(
    ("idx_value", "needle"),
    [
        ("0 1 2 2 3 3", "below 1"),
        ("1 1 1 2 3 3", "duplicate SMILES atom index"),
        ("4 1 2 2 3 3", "must be exactly"),
    ],
)
def test_smiles_idx_first_column_defects_block(monkeypatch, idx_value, needle):
    protocol, preparation = prepared("CCO")
    lines = real_written_text(protocol, preparation).split("\n")
    idx_line = next(line for line in lines if line.startswith("REMARK SMILES IDX"))
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy,
        "write_string",
        patched_writer("\n".join(alter_line(lines, idx_line, f"REMARK SMILES IDX {idx_value}"))),
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    assert any(
        "SMILES IDX" in note and needle in note for note in result.notes
    ), result.notes


@pytest.mark.parametrize("parent_index", ["0", "9"])
def test_h_parent_parent_index_outside_smiles_idx_blocks(monkeypatch, parent_index):
    protocol, preparation = prepared("CCO")
    lines = real_written_text(protocol, preparation).split("\n")
    h_parent_line = next(line for line in lines if line.startswith("REMARK H PARENT "))
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy,
        "write_string",
        patched_writer(
            "\n".join(
                alter_line(lines, h_parent_line, f"REMARK H PARENT {parent_index} 4")
            )
        ),
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    assert any(
        "H PARENT" in note and "are not REMARK SMILES IDX atom index" in note
        for note in result.notes
    ), result.notes


def test_unparsable_remark_smiles_value_blocks(monkeypatch):
    protocol, preparation = prepared("CCO")
    lines = real_written_text(protocol, preparation).split("\n")
    smiles_line = next(
        line
        for line in lines
        if line.startswith("REMARK SMILES ") and not line.startswith("REMARK SMILES IDX")
    )
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy,
        "write_string",
        patched_writer(
            "\n".join(alter_line(lines, smiles_line, "REMARK SMILES not-a-smiles(("))
        ),
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    assert any(
        "REMARK SMILES" in note and "not a SMILES the toolkit can parse" in note
        for note in result.notes
    ), result.notes


def test_oversized_remark_integer_blocks_as_missing_remark(monkeypatch):
    """A 5000-digit REMARK token is refused as a non-pair, not crashed on in int()."""
    protocol, preparation = prepared("CCO")
    lines = real_written_text(protocol, preparation).split("\n")
    idx_line = next(line for line in lines if line.startswith("REMARK SMILES IDX"))
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy,
        "write_string",
        patched_writer("\n".join(alter_line(lines, idx_line, f"{idx_line} {'9' * 5000} 1"))),
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    assert any(
        "SMILES IDX" in note and "integer pairs" in note for note in result.notes
    ), result.notes


def test_oversized_torsdof_integer_blocks_as_preparation_failed(monkeypatch):
    protocol, preparation = prepared("CCO")
    lines = real_written_text(protocol, preparation).split("\n")
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy,
        "write_string",
        patched_writer("\n".join(alter_line(lines, lines[-2], f"TORSDOF {'9' * 5000}"))),
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("preparation_failed",)
    assert any("TORSDOF" in note for note in result.notes), result.notes


# --- exact record matching and the torsion tree (F05) ------------------------------------------
def altered_structure_lines(lines: list[str], mode: str) -> list[str]:
    """Return ``lines`` with one structural defect of ``mode`` introduced (test helper)."""
    endroot_index = lines.index("ENDROOT")
    branch_line = next(line for line in lines if line.startswith("BRANCH "))
    branch_index = lines.index(branch_line)
    endbranch_line = next(line for line in lines if line.startswith("ENDBRANCH "))
    first_atom = next(line for line in lines if line.startswith("ATOM "))
    branch_first, branch_second = (int(part) for part in branch_line.split()[1:])
    atoms_before_branch = sum(
        1 for line in lines[:branch_index] if line.startswith("ATOM ")
    )
    if mode == "rootjunk":
        return alter_line(lines, "ROOT", "ROOTJUNK")
    if mode == "drop_root":
        return [line for line in lines if line != "ROOT"]
    if mode == "drop_endroot":
        return [line for line in lines if line != "ENDROOT"]
    if mode == "endbranch_altered":
        swapped = f"ENDBRANCH {branch_second:3d} {branch_first:3d}"
        assert swapped != endbranch_line
        return alter_line(lines, endbranch_line, swapped)
    if mode == "branch_b_wrong":
        return alter_line(
            lines, branch_line, f"BRANCH {branch_first:3d} {branch_second + 1:3d}"
        )
    if mode == "branch_a_unwritten":
        unwritten = f"BRANCH {atoms_before_branch + 2:3d} {branch_second:3d}"
        return alter_line(lines, branch_line, unwritten)
    if mode == "atom_outside_branch":
        # the first branch atom line re-used right after ENDROOT: right serial, no branch
        return lines[: endroot_index + 1] + [lines[branch_index + 1]] + lines[endroot_index + 1 :]
    if mode == "first_branch_atom_wrong_serial":
        return alter_line(lines, lines[branch_index + 1], first_atom)
    if mode == "torsdof_wrong":
        return alter_line(lines, lines[-2], f"TORSDOF {int(lines[-2].split()[1]) + 1}")
    if mode == "blank_atom_type":
        return alter_line(lines, first_atom, first_atom[:77] + "  ")
    if mode == "atom_type_inner_whitespace":
        return alter_line(lines, first_atom, first_atom[:77] + "C\t")
    if mode == "branch_spacing":
        return alter_line(lines, branch_line, branch_line.replace("BRANCH   ", "BRANCH  ", 1))
    if mode == "empty_line":
        return lines[: endroot_index + 1] + [""] + lines[endroot_index + 1 :]
    if mode == "text_after_torsdof":
        return lines[:-1] + [lines[-2]]
    raise AssertionError(f"unknown mode {mode}")


@pytest.mark.parametrize(
    ("mode", "needle"),
    [
        ("rootjunk", "is not 'ROOT'"),
        ("drop_root", "is not 'ROOT'"),
        ("drop_endroot", "between ROOT and ENDROOT"),
        ("endbranch_altered", "does not match the innermost open BRANCH"),
        ("branch_b_wrong", "next atom position"),
        ("branch_a_unwritten", "written so far"),
        ("atom_outside_branch", "outside the root and outside any open branch"),
        ("first_branch_atom_wrong_serial", "not the 1-based atom position"),
        ("torsdof_wrong", "does not equal the number of BRANCH lines"),
        ("blank_atom_type", "is empty"),
        ("atom_type_inner_whitespace", "control character U+0009 at column 79"),
        ("branch_spacing", "does not follow Meeko's"),
        ("empty_line", "empty line"),
        ("text_after_torsdof", "TORSDOF appears before the last line"),
    ],
)
def test_structural_text_defects_block_without_raw_exception(monkeypatch, mode, needle):
    protocol, preparation = prepared("CCO")
    lines = altered_structure_lines(real_written_text(protocol, preparation).split("\n"), mode)
    monkeypatch.setattr(
        meeko.PDBQTWriterLegacy, "write_string", patched_writer("\n".join(lines))
    )
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("preparation_failed",)
    notes = "\n".join(result.notes)
    assert needle in notes, result.notes
    assert re.search(r"line \d+", notes), result.notes
