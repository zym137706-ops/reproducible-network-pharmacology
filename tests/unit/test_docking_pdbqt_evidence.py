"""Evidence binding of the ligand PDBQT adapter: the record and the recorded SD bytes.

Regression tests for the two binding defects found by the independent review: the PDBQT
must be a function of the recorded evidence (the molecule is read back from the recorded
SD-file bytes, so an in-memory molecule edit that keeps the recorded bytes identical
cannot change the PDBQT), and the preparation record must be bound to the preparation
(digest snapshot plus internal consistency). Everything here is a synthetic engineering
fixture, not a G11 scientific decision, and no test claims that a written PDBQT binds,
is active or was validated. The module-level importorskip keeps the whole file out of
environments without the optional ``dock`` extra (the Windows development environment);
the locked dock environment (official target, WSL) runs it.
"""

from __future__ import annotations

import contextlib
import copy
import hashlib
import io
import types

import pytest
from dock_ligand_support import (
    ligand_protocol,
    registered_source,
    registry_row,
)

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

import meeko  # noqa: E402

from rnp.docking.ligand import (
    LigandPreparation,
    conformer_id,
    prepare_ligand,
)
from rnp.docking.pdbqt import (
    PREPARATION_FIELDS,
    WRITER_CONSTANTS,
    write_ligand_pdbqt,
)
from rnp.docking.protocol import validate_protocol
from rnp.errors import InputError
from rnp.structures import chem


def text_of(error: BaseException) -> str:
    return "\n".join(
        [getattr(error, "message", str(error)), *getattr(error, "details", [])]
    )


def prepared_ethanol() -> tuple[dict, LigandPreparation]:
    """Prepare ethanol without force-field optimisation, whose coordinates the SDF text
    stores with four decimals while Meeko prints three."""
    protocol = ligand_protocol(force_field_optimize=False)
    row = registry_row("CCO", "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    assert preparation.record["status"] == "prepared", preparation.record["reason_codes"]
    return protocol, preparation


def flip_candidate(preparation: LigandPreparation) -> tuple[int, str, float, float]:
    """Find (atom, axis, v, w) with the same four-decimal text but a different
    three-decimal text: editing v to w leaves the recorded SD bytes unchanged while the
    old full-precision-to-Meeko path would have changed the PDBQT."""
    molecule = preparation.molecule
    conformer = molecule.GetConformer()
    for index in range(molecule.GetNumAtoms()):
        point = conformer.GetAtomPosition(index)
        for axis, value in (("x", point.x), ("y", point.y), ("z", point.z)):
            center = float(f"{value:.4f}")
            for shifted in (center - 1e-5, center + 1e-5):
                if (
                    f"{shifted:.4f}" == f"{value:.4f}"
                    and f"{shifted:.3f}" != f"{value:.3f}"
                ):
                    return index, axis, value, shifted
    raise AssertionError("no rounding-sensitive coordinate in the synthetic molecule")


def move_coordinate(molecule, index: int, axis: str, value: float) -> None:
    from rdkit.Geometry import Point3D

    conformer = molecule.GetConformer()
    point = conformer.GetAtomPosition(index)
    if axis == "x":
        conformer.SetAtomPosition(index, Point3D(value, point.y, point.z))
    elif axis == "y":
        conformer.SetAtomPosition(index, Point3D(point.x, value, point.z))
    else:
        conformer.SetAtomPosition(index, Point3D(point.x, point.y, value))


def rebound(preparation: LigandPreparation, **changes) -> LigandPreparation:
    """A fresh preparation whose record, files and molecule agree (synthetic fixture).

    The record fields named in ``changes`` are replaced, and the recorded SD-file bytes
    and hash are rebuilt from the record and molecule, so the record snapshot and the
    evidence checks pass and the record-content check is reached.
    """
    record = copy.deepcopy(preparation.record)
    record.update(copy.deepcopy(changes))
    molecule = preparation.molecule
    name = f"{record['ligand_state_id']}_{record['conformer_id']}"
    sdf = chem.sdf_bytes(molecule, name)
    record["outputs"]["ligand_sdf"] = {
        "path": f"ligands/{name}.sdf",
        "sha256": hashlib.sha256(sdf).hexdigest(),
    }
    return LigandPreparation(
        record=record, files={"ligand_sdf": sdf}, molecule=molecule, notes=()
    )


def expect_input_error(call, *needles: str) -> str:
    with pytest.raises(InputError) as caught:
        call()
    text = text_of(caught.value)
    for needle in needles:
        assert needle in text, text
    return text


# --- F02: the PDBQT is a function of the recorded evidence -----------------------------------
def test_pdbqt_equals_the_raw_meeko_output_of_the_recorded_evidence():
    protocol, preparation = prepared_ethanol()
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "written", result.notes

    settings = {
        field: protocol["preparation"]["meeko"][field] for field in PREPARATION_FIELDS
    }
    evidence = chem.molecule_from_sdf(preparation.files["ligand_sdf"])
    with (
        contextlib.redirect_stdout(io.StringIO()),
        contextlib.redirect_stderr(io.StringIO()),
    ):
        setups = meeko.MoleculePreparation(**copy.deepcopy(settings)).prepare(
            copy.deepcopy(evidence)
        )
    raw_text, ok, error = meeko.PDBQTWriterLegacy.write_string(
        setups[0], **WRITER_CONSTANTS
    )
    assert ok, error
    assert result.pdbqt == raw_text.encode("utf-8")


def test_molecule_edit_within_rounding_cannot_change_the_pdbqt():
    protocol, preparation = prepared_ethanol()
    untouched = write_ligand_pdbqt(protocol, preparation)
    assert untouched.status == "written", untouched.notes
    index, axis, value, shifted = flip_candidate(preparation)
    assert f"{shifted:.4f}" == f"{value:.4f}"
    assert f"{shifted:.3f}" != f"{value:.3f}"
    sdf_before = preparation.files["ligand_sdf"]
    recorded_before = preparation.record["outputs"]["ligand_sdf"]["sha256"]

    move_coordinate(preparation.molecule, index, axis, shifted)

    # The edit stays inside the recorded four-decimal text, so the recorded evidence is
    # byte for byte unchanged and so is the recorded hash.
    assert preparation.files["ligand_sdf"] == sdf_before
    assert preparation.record["outputs"]["ligand_sdf"]["sha256"] == recorded_before
    edited = write_ligand_pdbqt(protocol, preparation)
    assert edited.status == "written", edited.notes
    assert edited.pdbqt == untouched.pdbqt
    assert edited.sha256 == untouched.sha256


def test_repeat_two_on_an_edited_within_rounding_molecule_gives_identical_bytes():
    protocol, preparation = prepared_ethanol()
    untouched = write_ligand_pdbqt(protocol, preparation)
    index, axis, _, shifted = flip_candidate(preparation)
    move_coordinate(preparation.molecule, index, axis, shifted)
    edited = write_ligand_pdbqt(protocol, preparation, repeat=2)
    assert edited.status == "written", edited.notes
    assert edited.reason_codes == ()
    assert edited.notes == ()
    assert edited.pdbqt == untouched.pdbqt


# --- F02: the recorded evidence is refused when it does not bind -----------------------------
def test_cleared_files_are_refused_naming_the_ligand_sdf_field():
    protocol, preparation = prepared_ethanol()
    preparation.files.clear()
    expect_input_error(
        lambda: write_ligand_pdbqt(protocol, preparation),
        "ligand_preparation.files.ligand_sdf",
    )


def test_replaced_ligand_sdf_bytes_are_refused_naming_both_hashes():
    protocol, preparation = prepared_ethanol()
    recorded = preparation.record["outputs"]["ligand_sdf"]["sha256"]
    replacement = b"not the recorded bytes\n"
    preparation.files["ligand_sdf"] = replacement
    text = expect_input_error(
        lambda: write_ligand_pdbqt(protocol, preparation),
        "outputs.ligand_sdf.sha256",
        recorded,
        hashlib.sha256(replacement).hexdigest(),
    )
    assert "ligand_preparation.files.ligand_sdf" in text


def test_ligand_sdf_of_the_wrong_type_is_refused():
    protocol, preparation = prepared_ethanol()
    preparation.files["ligand_sdf"] = "not bytes"
    expect_input_error(
        lambda: write_ligand_pdbqt(protocol, preparation),
        "ligand_preparation.files.ligand_sdf",
    )


def test_molecule_moved_so_the_sd_file_changes_is_refused():
    protocol, preparation = prepared_ethanol()
    recorded = preparation.record["outputs"]["ligand_sdf"]["sha256"]
    move_coordinate(preparation.molecule, 0, "x", 2.5)
    expect_input_error(
        lambda: write_ligand_pdbqt(protocol, preparation),
        "no longer matches its recorded SD file",
        recorded,
    )


# --- F03: the preparation record is bound to the preparation ---------------------------------
def _edit_seed(_protocol, preparation):
    preparation.record["embedding_seed"] = 999


def _delete_conformer_id(_protocol, preparation):
    del preparation.record["conformer_id"]


def _other_protocol_id(_protocol, preparation):
    preparation.record["protocol_id"] = "PROT-" + "a" * 64


def _charge_model_only_protocol_id(_protocol, preparation):
    other = ligand_protocol()
    other["preparation"]["meeko"]["charge_model"] = "zero"
    preparation.record["protocol_id"] = validate_protocol(other)


def _other_ligand_state_id(_protocol, preparation):
    other_protocol = ligand_protocol(force_field_optimize=False)
    row = registry_row("CCCCOCC", "STR0001")
    other = prepare_ligand(
        other_protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    assert other.record["status"] == "prepared"
    preparation.record["ligand_state_id"] = other.record["ligand_state_id"]


def _net_charge(_protocol, preparation):
    preparation.record["net_charge"] = 1


def _source_structure(_protocol, preparation):
    preparation.record["source_structure"]["smiles"] = "CC"


@pytest.mark.parametrize(
    "edit",
    [
        _edit_seed,
        _delete_conformer_id,
        _other_protocol_id,
        _charge_model_only_protocol_id,
        _other_ligand_state_id,
        _net_charge,
        _source_structure,
    ],
    ids=[
        "embedding_seed",
        "conformer_id_deleted",
        "protocol_id",
        "protocol_id_charge_model_only",
        "ligand_state_id",
        "net_charge",
        "source_structure",
    ],
)
def test_in_place_record_edits_are_refused(edit):
    protocol, preparation = prepared_ethanol()
    edit(protocol, preparation)
    expect_input_error(
        lambda: write_ligand_pdbqt(protocol, preparation),
        "ligand_preparation.record",
    )


def test_seed_999_with_the_old_conformer_id_names_conformer_id():
    protocol, preparation = prepared_ethanol()
    tampered = rebound(preparation, embedding_seed=999)
    text = expect_input_error(
        lambda: write_ligand_pdbqt(protocol, tampered),
        "conformer_id",
    )
    assert text.startswith("ligand preparation record is not consistent")


def test_another_ligands_state_id_names_ligand_state_id():
    protocol, preparation = prepared_ethanol()
    other_protocol = ligand_protocol(force_field_optimize=False)
    row = registry_row("CCCCOCC", "STR0001")
    other = prepare_ligand(
        other_protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    assert other.record["status"] == "prepared"
    assert (
        other.record["ligand_state_id"] != preparation.record["ligand_state_id"]
    )
    swapped = rebound(preparation, ligand_state_id=other.record["ligand_state_id"])
    expect_input_error(
        lambda: write_ligand_pdbqt(protocol, swapped),
        "ligand_state_id",
    )


def test_net_charge_off_by_one_names_net_charge():
    protocol, preparation = prepared_ethanol()
    wrong = rebound(preparation, net_charge=preparation.record["net_charge"] + 1)
    expect_input_error(
        lambda: write_ligand_pdbqt(protocol, wrong),
        "net_charge",
    )


def test_seed_999_with_a_re_derived_conformer_id_is_accepted_when_content_agrees():
    """Documented behaviour: the conversion does not re-run the embedding, so a record
    whose every field is internally consistent is converted; the PDBQT stays a function
    of the recorded SD-file bytes and is identical to the seed-101 result."""
    protocol, preparation = prepared_ethanol()
    untouched = write_ligand_pdbqt(protocol, preparation)
    record = copy.deepcopy(preparation.record)
    record["embedding_seed"] = 999
    record["conformer_id"] = conformer_id(
        record["ligand_state_id"], record["embedding_parameters"], 999
    )
    consistent = rebound(preparation, **record)
    accepted = write_ligand_pdbqt(protocol, consistent)
    assert accepted.status == "written", accepted.notes
    assert accepted.pdbqt == untouched.pdbqt


def test_preparation_without_the_snapshot_attribute_is_refused():
    protocol, preparation = prepared_ethanol()
    snapshotless = types.SimpleNamespace(
        record=copy.deepcopy(preparation.record),
        files=preparation.files,
        molecule=preparation.molecule,
        notes=preparation.notes,
    )
    expect_input_error(
        lambda: write_ligand_pdbqt(protocol, snapshotless),
        "ligand_preparation.record",
    )


def test_non_mapping_record_is_refused():
    protocol, _ = prepared_ethanol()
    forged = LigandPreparation(record="not a mapping", files={}, molecule=None, notes=())
    expect_input_error(
        lambda: write_ligand_pdbqt(protocol, forged),
        "ligand_preparation.record",
    )
