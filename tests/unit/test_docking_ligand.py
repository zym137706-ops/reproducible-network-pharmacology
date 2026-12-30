"""M3.2 ligand states and conformers: protocol-driven resolution and conformer preparation.

The inputs are synthetic fixtures. These tests exercise record fields, reason codes, notes,
determinism and explicit failures only; they do not define G11 scientific parameters and make
no claim that a prepared ligand binds, is active or was validated.
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
import re
from dataclasses import replace

import pytest
from dock_ligand_support import (
    LACTATE_ATOMS,
    copy_coordinates_embed,
    default_atom_rows,
    default_bond_rows,
    default_site_rows,
    frozen_lactate,
    invert_double_bond_embed,
    ligand_protocol,
    mirror_embed,
    registered_source,
    registry_row,
    reverse_keys,
    sdf_atoms_and_coordinates,
)
from dock_linked_fixture import synthetic_preparation

from rnp.config import validate_document
from rnp.docking import check_links, validate_protocol
from rnp.docking.ligand import (
    CONFORMER_DERIVATION,
    STATE_DERIVATION,
    LigandPreparation,
    conformer_id,
    conformer_identity_problems,
    preparation_record_problems,
    prepare_conformer,
    prepare_ligand,
    record_snapshot_sha256,
    resolve_ligand_state,
)
from rnp.errors import InputError
from rnp.structures import ChemUnavailable
from rnp.structures import chem as chem_adapter


@pytest.fixture
def chem():
    try:
        import rdkit  # noqa: F401
    except ImportError:
        if os.environ.get("RNP_REQUIRE_CHEM") == "1":
            pytest.fail("RDKit is required (RNP_REQUIRE_CHEM=1) but is not installed")
        pytest.skip("RDKit is not installed (optional extra 'chem')")


def text_of(error: BaseException) -> str:
    return "\n".join(
        [getattr(error, "message", str(error)), *getattr(error, "details", [])]
    )


def canonical_bytes(value) -> bytes:
    return json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")


# --- registered ethanol and the complete record ---------------------------------------------
def test_registered_ethanol_prepares_every_record_field_and_sdf(chem):
    protocol = ligand_protocol()
    protocol_id = validate_protocol(protocol)
    row = registry_row("CCO", "STR0001")
    source = registered_source()

    preparation = prepare_ligand(
        protocol, source, embedding_seed=101, registry=[row]
    )
    assert isinstance(preparation, LigandPreparation)
    record = preparation.record
    assert record["schema_version"] == "1.0"
    assert record["ligand_source"] == source
    assert re.fullmatch(r"LSTATE-[0-9a-f]{12}", record["ligand_state_id"])
    assert re.fullmatch(r"CONF-[0-9a-f]{12}", record["conformer_id"])
    assert record["protocol_id"] == protocol_id
    assert record["status"] == "prepared"
    assert record["source_structure"] == {
        "smiles": "CCO",
        "inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
        "net_charge": 0,
        "fragment_count": 1,
        "stereo_status": "none_present",
    }
    assert record["protonation_basis"] == "preserve_registered"
    assert record["tautomer_basis"] == "preserve_registered"
    assert record["rule_version"] == "synthetic-only-v1"
    assert record["net_charge"] == 0
    assert record["net_charge_change_declared"] is False
    assert record["selected_fragment_index"] is None
    assert record["stereo_preservation"] == {
        "prepared_stereo_status": "none_present",
        "status": "preserved",
    }
    assert record["explicit_hydrogen_count"] == 6
    assert record["embedding_parameters"] == {
        "force_field_optimize": True,
        "force_field": "mmff94s",
    }
    assert record["embedding_seed"] == 101
    assert record["rotatable_bond_count"] == 0
    assert record["native_control"] is None
    sdf_ref = record["outputs"]["ligand_sdf"]
    name = f"{record['ligand_state_id']}_{record['conformer_id']}"
    assert sdf_ref == {
        "path": f"ligands/{name}.sdf",
        "sha256": hashlib.sha256(preparation.files["ligand_sdf"]).hexdigest(),
    }
    assert record["outputs"]["ligand_pdbqt"] is None
    assert record["outputs"]["crystal_reference"] is None
    assert record["reason_codes"] == []

    assert set(preparation.files) == {"ligand_sdf"}
    sdf_bytes = preparation.files["ligand_sdf"]
    assert sdf_bytes.split(b"\n")[0] == name.encode("utf-8")
    parsed, coordinates = sdf_atoms_and_coordinates(sdf_bytes)
    assert parsed.GetNumAtoms() == 9
    assert len(coordinates) == 9
    assert preparation.molecule is not None
    assert chem_adapter.explicit_hydrogen_count(preparation.molecule) == 6
    assert preparation.molecule.GetNumConformers() == 1

    pdbqt_path = f"ligands/{name}.pdbqt"
    with_pdbqt = preparation.with_pdbqt(
        {"path": pdbqt_path, "sha256": "a" * 64}
    )
    assert with_pdbqt["outputs"]["ligand_pdbqt"] == {
        "path": pdbqt_path,
        "sha256": "a" * 64,
    }
    validate_document(with_pdbqt, "dock_ligand_preparation", "ligand preparation record")
    assert preparation.record["outputs"]["ligand_pdbqt"] is None
    check_links(protocol, {"dock_ligand_preparation": [with_pdbqt]})


def test_prepared_record_links_into_the_full_synthetic_record_set(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    record = preparation.record
    pdbqt_path = f"ligands/{record['ligand_state_id']}_{record['conformer_id']}.pdbqt"
    ligand = preparation.with_pdbqt({"path": pdbqt_path, "sha256": "d" * 64})
    _, fixture, _ = synthetic_preparation(protocol)
    records = copy.deepcopy(fixture)
    state_id = ligand["ligand_state_id"]
    conformer = ligand["conformer_id"]
    ligands = records["dock_ligand_preparation"]
    for index, item in enumerate(ligands):
        if item["ligand_source"]["kind"] == "registered_structure":
            ligands[index] = ligand
    for mapping in records["dock_atom_mapping"]:
        if mapping["ligand_source"]["kind"] == "registered_structure":
            mapping["ligand_state_id"] = state_id
            mapping["conformer_id"] = conformer
            mapping["files"]["ligand_sdf"] = copy.deepcopy(
                ligand["outputs"]["ligand_sdf"]
            )
            mapping["files"]["ligand_pdbqt"] = copy.deepcopy(
                ligand["outputs"]["ligand_pdbqt"]
            )
    for task in records["dock_task"]:
        if task["ligand_source"]["kind"] == "registered_structure":
            task["ligand_state_id"] = state_id
            task["conformer_id"] = conformer
            if "ligand_sdf" in task["input_files"]:
                task["input_files"]["ligand_sdf"] = copy.deepcopy(
                    ligand["outputs"]["ligand_sdf"]
                )
            if "ligand_pdbqt" in task["input_files"]:
                task["input_files"]["ligand_pdbqt"] = copy.deepcopy(
                    ligand["outputs"]["ligand_pdbqt"]
                )
    for box in records["dock_box"]:
        for check in box["ligand_accommodation_checks"]:
            if check["ligand_source"]["kind"] == "registered_structure":
                check["ligand_state_id"] = state_id
                check["conformer_id"] = conformer
    check_links(protocol, records)


def test_descriptor_hashes_canonically_with_the_documented_fields(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])
    assert set(state.descriptor) == {
        "derivation",
        "ligand_source",
        "source_structure",
        "state_smiles",
        "selected_fragment_index",
        "protonation_policy",
        "protonation_rule",
        "tautomer_policy",
        "tautomer_rule",
        "net_charge",
    }
    assert state.descriptor["derivation"] == STATE_DERIVATION
    assert state.descriptor["state_smiles"] == "CCO"
    assert state.ligand_state_id == (
        "LSTATE-" + hashlib.sha256(canonical_bytes(state.descriptor)).hexdigest()[:12]
    )

    parameters = {"force_field_optimize": True, "force_field": "mmff94s"}
    expected_conformer = {
        "derivation": CONFORMER_DERIVATION,
        "ligand_state_id": state.ligand_state_id,
        "embedding_parameters": {
            "force_field_optimize": True,
            "force_field": "mmff94s",
        },
        "embedding_seed": 101,
    }
    assert conformer_id(state.ligand_state_id, parameters, 101) == (
        "CONF-" + hashlib.sha256(canonical_bytes(expected_conformer)).hexdigest()[:12]
    )


def test_custom_directory_and_isolation_of_protocol_key_order(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    before_protocol = copy.deepcopy(protocol)
    before_row = copy.deepcopy(row)
    source = registered_source()
    state = resolve_ligand_state(protocol, source, registry=[row])
    first = prepare_conformer(state, protocol, 101, directory="prepared/ligands")
    assert first.record["outputs"]["ligand_sdf"]["path"].startswith("prepared/ligands/")
    assert protocol == before_protocol
    assert row == before_row

    reordered_protocol = reverse_keys(protocol)
    reordered_source = reverse_keys(source)
    second = prepare_ligand(
        reordered_protocol,
        reordered_source,
        embedding_seed=101,
        registry=[row],
        directory="prepared/ligands",
    )
    assert second.record["ligand_state_id"] == first.record["ligand_state_id"]
    assert second.record["conformer_id"] == first.record["conformer_id"]
    assert second.record == first.record
    assert second.files == first.files


def test_same_seed_is_deterministic_and_repeat_is_identical(chem):
    protocol = ligand_protocol()
    row = registry_row("CCCCOCC", "STR0001")
    first = prepare_ligand(protocol, registered_source(), embedding_seed=101, registry=[row])
    second = prepare_ligand(protocol, registered_source(), embedding_seed=101, registry=[row])
    assert first.record == second.record
    assert first.files == second.files
    assert first.notes == second.notes
    assert first.notes == ()

    repeated = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row], repeat=2
    )
    assert repeated.record == first.record
    assert repeated.files == first.files
    assert "repeat identical" in repeated.notes


def test_different_seed_changes_conformer_id_and_bytes_for_a_flexible_molecule(chem):
    protocol = ligand_protocol()
    row = registry_row("CCCCOCC", "STR0001")
    first = prepare_ligand(protocol, registered_source(), embedding_seed=101, registry=[row])
    second = prepare_ligand(protocol, registered_source(), embedding_seed=202, registry=[row])
    assert first.record["ligand_state_id"] == second.record["ligand_state_id"]
    assert first.record["conformer_id"] != second.record["conformer_id"]
    assert first.files["ligand_sdf"] != second.files["ligand_sdf"]


def test_different_fragment_policy_resolved_state_changes_state_id(chem):
    row = registry_row("CC(=O)[O-].[Na+]", "STR0001")
    blocked_state = resolve_ligand_state(
        ligand_protocol(fragment_policy="block"),
        registered_source(),
        registry=[row],
    )
    selected_state = resolve_ligand_state(
        ligand_protocol(
            fragment_policy="select_explicit_fragment",
            charge_difference_policy="allow_declared_difference",
        ),
        registered_source(),
        registry=[row],
        selected_fragment_index=0,
    )
    assert blocked_state.blocking_reasons == ("fragment_not_selected",)
    assert selected_state.blocking_reasons == ()
    assert blocked_state.selected_fragment_index is None
    assert selected_state.selected_fragment_index == 0
    assert blocked_state.ligand_state_id != selected_state.ligand_state_id


def test_same_molecule_from_registry_and_frozen_control_has_different_state_id(chem):
    protocol = ligand_protocol()
    smiles = "C[C@H](O)C(=O)[O-]"
    row = registry_row(smiles, "STR0001")
    registered_prep = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    frozen, source = frozen_lactate()
    control_prep = prepare_ligand(
        protocol, source, embedding_seed=101, frozen_structure=frozen
    )
    registered_state = resolve_ligand_state(
        protocol, registered_source(), registry=[row]
    )
    control_state = resolve_ligand_state(
        protocol, source, frozen_structure=frozen
    )
    assert registered_state.descriptor["state_smiles"] == smiles
    assert control_state.descriptor["state_smiles"] == smiles
    assert registered_prep.record["ligand_state_id"] != control_prep.record["ligand_state_id"]
    assert registered_prep.record["source_structure"] is not None
    assert control_prep.record["source_structure"] is None
    assert registered_prep.record["native_control"] is None
    assert control_prep.record["native_control"] is not None


# --- stereochemistry ------------------------------------------------------------------------
def test_unspecified_stereo_blocks_under_block_if_unspecified_and_is_defined_under_preserve(
    chem,
):
    row = registry_row("CC(N)C(=O)O", "STR0001")
    blocked = prepare_ligand(
        ligand_protocol(stereo_policy="block_if_unspecified"),
        registered_source(),
        embedding_seed=101,
        registry=[row],
    )
    record = blocked.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["stereo_unspecified"]
    assert record["stereo_preservation"] == {
        "prepared_stereo_status": "not_assessed",
        "status": "not_assessed",
    }
    assert record["embedding_parameters"] == {
        "force_field_optimize": True,
        "force_field": "mmff94s",
    }
    assert record["embedding_seed"] == 101
    assert record["explicit_hydrogen_count"] is None
    assert record["net_charge"] == 0
    assert record["outputs"] == {
        "ligand_sdf": None,
        "ligand_pdbqt": None,
        "crystal_reference": None,
    }
    assert blocked.files == {}
    assert blocked.molecule is None
    assert any("stereo" in note for note in blocked.notes)

    preserved = prepare_ligand(
        ligand_protocol(stereo_policy="preserve_registered"),
        registered_source(),
        embedding_seed=101,
        registry=[row],
    )
    record = preserved.record
    assert record["status"] == "prepared"
    assert record["stereo_preservation"] == {
        "prepared_stereo_status": "defined",
        "status": "preserved",
    }
    assert record["reason_codes"] == []
    assert any(
        "unspecified" in note and "1" in note for note in preserved.notes
    ), preserved.notes


def test_mirrored_embedding_gives_stereo_mismatch_for_a_chiral_centre(monkeypatch, chem):
    monkeypatch.setattr(chem_adapter, "embed", mirror_embed(chem_adapter.embed))
    protocol = ligand_protocol()
    row = registry_row("C[C@H](N)C(=O)O", "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["stereo_mismatch"]
    assert record["stereo_preservation"] == {
        "prepared_stereo_status": "defined",
        "status": "changed",
    }
    assert record["embedding_parameters"] == {
        "force_field_optimize": True,
        "force_field": "mmff94s",
    }
    assert record["embedding_seed"] == 101
    assert record["explicit_hydrogen_count"] == 7
    assert record["outputs"]["ligand_sdf"] is None
    assert preparation.files == {}
    assert preparation.molecule is None
    assert any("stereochemistry changed" in note for note in preparation.notes)


def test_swapped_double_bond_substituents_give_stereo_mismatch(monkeypatch, chem):
    monkeypatch.setattr(
        chem_adapter, "embed", invert_double_bond_embed(chem_adapter.embed)
    )
    protocol = ligand_protocol(force_field_optimize=False)
    row = registry_row("C/C=C/C", "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["stereo_mismatch"]
    assert record["stereo_preservation"]["status"] == "changed"
    assert preparation.files == {}
    assert preparation.molecule is None


def test_control_with_opposite_prepared_stereo_is_stereo_mismatch(monkeypatch, chem):
    monkeypatch.setattr(chem_adapter, "embed", mirror_embed(chem_adapter.embed))
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    preparation = prepare_ligand(
        protocol, source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert "stereo_mismatch" in record["reason_codes"]
    assert record["stereo_preservation"]["status"] == "changed"
    assert preparation.files == {}
    assert preparation.molecule is None


# --- fragments and charge -------------------------------------------------------------------
def test_multifragment_salt_blocks_or_selects_and_checks_charge(chem):
    row = registry_row("CC(=O)[O-].[Na+]", "STR0001")
    blocked = prepare_ligand(
        ligand_protocol(fragment_policy="block"),
        registered_source(),
        embedding_seed=101,
        registry=[row],
    )
    assert blocked.record["status"] == "blocked"
    assert blocked.record["reason_codes"] == ["fragment_not_selected"]
    assert blocked.record["selected_fragment_index"] is None
    assert blocked.record["source_structure"]["fragment_count"] == 2
    assert blocked.record["outputs"]["ligand_sdf"] is None
    assert blocked.files == {}
    assert any("fragment" in note for note in blocked.notes)

    no_index = prepare_ligand(
        ligand_protocol(fragment_policy="select_explicit_fragment"),
        registered_source(),
        embedding_seed=101,
        registry=[row],
    )
    assert no_index.record["status"] == "blocked"
    assert no_index.record["reason_codes"] == ["fragment_not_selected"]
    assert no_index.record["selected_fragment_index"] is None

    charge_blocked = prepare_ligand(
        ligand_protocol(fragment_policy="select_explicit_fragment"),
        registered_source(),
        embedding_seed=101,
        registry=[row],
        selected_fragment_index=0,
    )
    record = charge_blocked.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["net_charge_mismatch"]
    assert record["selected_fragment_index"] == 0
    assert record["net_charge"] == -1
    assert record["net_charge_change_declared"] is False
    assert record["embedding_parameters"] == {
        "force_field_optimize": True,
        "force_field": "mmff94s",
    }
    assert record["embedding_seed"] == 101
    assert record["outputs"]["ligand_sdf"] is None
    assert charge_blocked.files == {}
    assert charge_blocked.molecule is None
    assert any("net_charge" in note or "net charge" in note for note in charge_blocked.notes)

    allowed = prepare_ligand(
        ligand_protocol(
            fragment_policy="select_explicit_fragment",
            charge_difference_policy="allow_declared_difference",
        ),
        registered_source(),
        embedding_seed=101,
        registry=[row],
        selected_fragment_index=0,
    )
    record = allowed.record
    assert record["status"] == "prepared"
    assert record["reason_codes"] == []
    assert record["net_charge"] == -1
    assert record["net_charge_change_declared"] is True
    assert record["selected_fragment_index"] == 0
    assert record["source_structure"]["fragment_count"] == 2
    assert record["source_structure"]["net_charge"] == 0
    assert set(allowed.files) == {"ligand_sdf"}


def test_single_fragment_under_select_policy_prepares_with_no_index(chem):
    preparation = prepare_ligand(
        ligand_protocol(fragment_policy="select_explicit_fragment"),
        registered_source(),
        embedding_seed=101,
        registry=[registry_row("CCO", "STR0001")],
    )
    assert preparation.record["status"] == "prepared"
    assert preparation.record["selected_fragment_index"] is None


@pytest.mark.parametrize("index", [-1, 2, 3, "0", 1.0, True, False])
def test_fragment_index_must_be_a_non_bool_in_range_integer(chem, index):
    row = registry_row("CC(=O)[O-].[Na+]", "STR0001")
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(
            ligand_protocol(fragment_policy="select_explicit_fragment"),
            registered_source(),
            registry=[row],
            selected_fragment_index=index,
        )
    message = text_of(caught.value)
    assert "STR0001" in message and repr(index) in message


def test_fragment_index_under_block_policy_or_for_one_fragment_is_input_error(chem):
    salt_row = registry_row("CC(=O)[O-].[Na+]", "STR0001")
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(
            ligand_protocol(fragment_policy="block"),
            registered_source(),
            registry=[salt_row],
            selected_fragment_index=0,
        )
    message = text_of(caught.value)
    assert "STR0001" in message and "block" in message and "selected_fragment_index" in message

    single_row = registry_row("CCO", "STR0001")
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(
            ligand_protocol(fragment_policy="select_explicit_fragment"),
            registered_source(),
            registry=[single_row],
            selected_fragment_index=0,
        )
    message = text_of(caught.value)
    assert "STR0001" in message and "single-fragment" in message


# --- embedding and force field --------------------------------------------------------------
def test_force_field_without_parameters_blocks_as_unsupported_ligand(chem):
    protocol = ligand_protocol(force_field="mmff94")
    row = registry_row("C[Se]C", "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["unsupported_ligand"]
    assert record["embedding_parameters"] == {
        "force_field_optimize": True,
        "force_field": "mmff94",
    }
    assert record["embedding_seed"] == 101
    assert record["stereo_preservation"]["status"] == "not_assessed"
    assert record["outputs"]["ligand_sdf"] is None
    assert preparation.files == {}
    assert any("mmff94" in note and "parameters" in note for note in preparation.notes)


def test_nonconverged_optimisation_blocks_as_embedding_failed_and_no_optimisation_prepares(chem):
    chain = "CCCCCCCCCCCC(=O)OCCCCCC"
    row = registry_row(chain, "STR0001")
    blocked = prepare_ligand(
        ligand_protocol(force_field_optimize=True),
        registered_source(),
        embedding_seed=101,
        registry=[row],
    )
    record = blocked.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["embedding_failed"]
    assert record["embedding_parameters"] == {
        "force_field_optimize": True,
        "force_field": "mmff94s",
    }
    assert record["embedding_seed"] == 101
    assert record["outputs"]["ligand_sdf"] is None
    assert blocked.files == {}
    assert any("converge" in note for note in blocked.notes)

    prepared = prepare_ligand(
        ligand_protocol(force_field_optimize=False),
        registered_source(),
        embedding_seed=101,
        registry=[row],
    )
    record = prepared.record
    assert record["status"] == "prepared"
    assert record["reason_codes"] == []
    assert record["embedding_parameters"] == {
        "force_field_optimize": False,
        "force_field": None,
    }
    assert record["explicit_hydrogen_count"] > 0
    assert record["rotatable_bond_count"] > 0
    assert set(prepared.files) == {"ligand_sdf"}


@pytest.mark.parametrize("mode", ["false", "raises"])
def test_embedding_failure_blocks_as_embedding_failed(monkeypatch, chem, mode):
    def failing_embed(molecule, seed):
        if mode == "raises":
            raise chem_adapter.StructureError("synthetic embedding failure")
        return False

    monkeypatch.setattr(chem_adapter, "embed", failing_embed)
    preparation = prepare_ligand(
        ligand_protocol(),
        registered_source(),
        embedding_seed=101,
        registry=[registry_row("CCO", "STR0001")],
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["embedding_failed"]
    assert record["embedding_parameters"] == {
        "force_field_optimize": True,
        "force_field": "mmff94s",
    }
    assert record["embedding_seed"] == 101
    assert record["stereo_preservation"] == {
        "prepared_stereo_status": "not_assessed",
        "status": "not_assessed",
    }
    assert record["outputs"]["ligand_sdf"] is None
    assert preparation.files == {}
    assert preparation.molecule is None
    assert any("embedding failed" in note for note in preparation.notes)


# --- frozen control -------------------------------------------------------------------------
def test_prepared_frozen_control_returns_crystal_reference_and_native_facts(chem):
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    preparation = prepare_ligand(
        protocol, source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "prepared"
    assert record["reason_codes"] == []
    assert record["source_structure"] is None
    assert record["ligand_source"] == source
    assert record["protonation_basis"] == "frozen_mmCIF _chem_comp_atom formal charges"
    assert record["tautomer_basis"] == "frozen_mmCIF _chem_comp_bond bond orders"
    assert record["net_charge"] == -1
    native = record["native_control"]
    assert native["heavy_atom_count"] == 6
    assert native["hydrogen_atom_count"] == 5
    assert native["reference_stereo_status"] == "defined"
    assert native["start_conformer_rmsd_angstrom"] > 0
    assert record["explicit_hydrogen_count"] == 5
    assert record["stereo_preservation"] == {
        "prepared_stereo_status": "defined",
        "status": "preserved",
    }
    crystal_ref = record["outputs"]["crystal_reference"]
    assert crystal_ref == {
        "path": "ligands/9ZZZ_LIG_L.crystal.sdf",
        "sha256": hashlib.sha256(preparation.files["crystal_reference"]).hexdigest(),
    }
    assert set(preparation.files) == {"ligand_sdf", "crystal_reference"}
    crystal_molecule, crystal_coordinates = sdf_atoms_and_coordinates(
        preparation.files["crystal_reference"]
    )
    assert preparation.files["crystal_reference"].split(b"\n")[0] == b"9ZZZ_LIG_L"
    assert crystal_molecule.GetNumAtoms() == len(LACTATE_ATOMS)
    for (_, _, _, x, y, z), coordinate in zip(
        LACTATE_ATOMS, crystal_coordinates, strict=True
    ):
        assert coordinate == pytest.approx((x, y, z), abs=1e-3)

    start_molecule, start_coordinates = sdf_atoms_and_coordinates(
        preparation.files["ligand_sdf"]
    )
    assert start_molecule.GetNumAtoms() == crystal_molecule.GetNumAtoms()
    assert any(
        abs(start - crystal) > 0.05
        for start_atom, crystal_atom in zip(
            start_coordinates, crystal_coordinates, strict=True
        )
        for start, crystal in zip(start_atom, crystal_atom, strict=True)
    )


def test_frozen_control_requires_frozen_bytes_and_matching_hash(chem):
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(protocol, source, frozen_structure=None)
    assert "frozen_structure" in text_of(caught.value)

    drifted = dict(source)
    drifted["structure_file_sha256"] = "0" * 64
    with pytest.raises(InputError) as caught:
        prepare_ligand(
            protocol, drifted, embedding_seed=101, frozen_structure=frozen
        )
    message = text_of(caught.value)
    assert "hash drift" in message
    assert "0" * 64 in message
    assert hashlib.sha256(frozen.content).hexdigest() in message


def test_control_missing_bond_loop_is_control_bonds_incomplete(chem):
    protocol = ligand_protocol()
    frozen, source = frozen_lactate(omit_bonds=True)
    preparation = prepare_ligand(
        protocol, source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["control_bonds_incomplete"]
    assert record["source_structure"] is None
    assert record["native_control"] == {
        "heavy_atom_count": 6,
        "hydrogen_atom_count": 5,
        "component_net_charge": -1,
        "reference_stereo_status": "not_assessed",
        "start_conformer_rmsd_angstrom": None,
    }
    assert record["net_charge"] is None
    assert record["explicit_hydrogen_count"] is None
    assert record["embedding_parameters"] == {
        "force_field_optimize": True,
        "force_field": "mmff94s",
    }
    assert record["embedding_seed"] == 101
    assert record["outputs"] == {
        "ligand_sdf": None,
        "ligand_pdbqt": None,
        "crystal_reference": None,
    }
    assert preparation.files == {}
    assert preparation.molecule is None
    assert any("chem_comp_bond" in note for note in preparation.notes)


def test_control_with_heavy_atom_only_crystal_coordinates_prepares(chem):
    sites = [row for row in default_site_rows() if row["type_symbol"] != "H"]
    frozen, source = frozen_lactate(sites=sites)
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "prepared"
    assert record["reason_codes"] == []
    native = record["native_control"]
    assert native["heavy_atom_count"] == 6
    assert native["hydrogen_atom_count"] == 5
    assert native["reference_stereo_status"] == "defined"
    assert native["start_conformer_rmsd_angstrom"] > 0
    assert record["explicit_hydrogen_count"] == 5
    assert record["explicit_hydrogen_count"] == native["hydrogen_atom_count"]
    assert record["stereo_preservation"] == {
        "prepared_stereo_status": "defined",
        "status": "preserved",
    }
    assert set(preparation.files) == {"ligand_sdf", "crystal_reference"}
    crystal_molecule, crystal_coordinates = sdf_atoms_and_coordinates(
        preparation.files["crystal_reference"]
    )
    assert crystal_molecule.GetNumAtoms() == 6
    assert all(atom.GetAtomicNum() != 1 for atom in crystal_molecule.GetAtoms())
    heavy_atoms = [entry for entry in LACTATE_ATOMS if entry[1] != "H"]
    assert len(heavy_atoms) == 6
    for (_, _, _, x, y, z), coordinate in zip(
        heavy_atoms, crystal_coordinates, strict=True
    ):
        assert coordinate == pytest.approx((x, y, z), abs=1e-3)


@pytest.mark.parametrize(
    "cif_kwargs",
    [{"atoms": []}, {"omit_atoms": True}],
    ids=["empty-atom-loop", "atom-category-absent"],
)
def test_control_without_component_atom_rows_blocks_with_null_counts(chem, cif_kwargs):
    frozen, source = frozen_lactate(**cif_kwargs)
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["control_bonds_incomplete"]
    assert record["native_control"] == {
        "heavy_atom_count": None,
        "hydrogen_atom_count": None,
        "component_net_charge": None,
        "reference_stereo_status": "not_assessed",
        "start_conformer_rmsd_angstrom": None,
    }
    assert record["source_structure"] is None
    assert record["net_charge"] is None
    assert record["stereo_preservation"] == {
        "prepared_stereo_status": "not_assessed",
        "status": "not_assessed",
    }
    assert record["explicit_hydrogen_count"] is None
    assert record["embedding_parameters"] == {
        "force_field_optimize": True,
        "force_field": "mmff94s",
    }
    assert record["embedding_seed"] == 101
    assert record["outputs"] == {
        "ligand_sdf": None,
        "ligand_pdbqt": None,
        "crystal_reference": None,
    }
    assert preparation.files == {}
    assert preparation.molecule is None
    assert any("_chem_comp_atom" in note for note in preparation.notes)
    validate_document(record, "dock_ligand_preparation", "ligand preparation record")


def test_control_with_unreadable_component_atom_row_blocks_with_null_counts(chem):
    atoms = default_atom_rows()
    atoms[2]["type_symbol"] = "?"
    frozen, source = frozen_lactate(atoms=atoms)
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["control_bonds_incomplete"]
    assert record["native_control"] == {
        "heavy_atom_count": None,
        "hydrogen_atom_count": None,
        "component_net_charge": None,
        "reference_stereo_status": "not_assessed",
        "start_conformer_rmsd_angstrom": None,
    }
    assert preparation.files == {}
    assert preparation.molecule is None
    assert any(
        "chem_comp_atom row 3" in note and "type_symbol" in note
        for note in preparation.notes
    )
    validate_document(record, "dock_ligand_preparation", "ligand preparation record")


def test_control_component_with_only_hydrogens_blocks_with_null_counts(chem):
    atoms = [
        {"comp_id": "LIG", "atom_id": "H1", "type_symbol": "H", "charge": "0"},
        {"comp_id": "LIG", "atom_id": "H2", "type_symbol": "H", "charge": "0"},
    ]
    bonds = [
        {
            "comp_id": "LIG",
            "atom_id_1": "H1",
            "atom_id_2": "H2",
            "value_order": "SING",
            "pdbx_aromatic_flag": "N",
        }
    ]
    frozen, source = frozen_lactate(atoms=atoms, bonds=bonds, sites=[])
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["control_bonds_incomplete"]
    assert record["native_control"] == {
        "heavy_atom_count": None,
        "hydrogen_atom_count": None,
        "component_net_charge": None,
        "reference_stereo_status": "not_assessed",
        "start_conformer_rmsd_angstrom": None,
    }
    assert preparation.files == {}
    assert preparation.molecule is None
    assert any("heavy atoms" in note for note in preparation.notes)
    validate_document(record, "dock_ligand_preparation", "ligand preparation record")


def test_control_bond_to_unknown_atom_is_control_bonds_incomplete(chem):
    bonds = default_bond_rows()
    bonds.append(
        {
            "comp_id": "LIG",
            "atom_id_1": "C1",
            "atom_id_2": "ZZ",
            "value_order": "SING",
            "pdbx_aromatic_flag": "N",
        }
    )
    frozen, source = frozen_lactate(bonds=bonds)
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["control_bonds_incomplete"]
    assert any("ZZ" in note for note in preparation.notes)


@pytest.mark.parametrize(
    "edit,needle",
    [
        ("altloc", "label_alt_id"),
        ("occupancy", "occupancy"),
    ],
)
def test_control_altloc_or_partial_occupancy_is_unsupported(chem, edit, needle):
    sites = default_site_rows()
    if edit == "altloc":
        sites[0]["label_alt_id"] = "A"
    else:
        sites[0]["occupancy"] = "0.5"
    frozen, source = frozen_lactate(sites=sites)
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["unsupported_ligand"]
    assert record["native_control"]["heavy_atom_count"] == 6
    assert record["native_control"]["hydrogen_atom_count"] == 5
    assert record["native_control"]["reference_stereo_status"] == "not_assessed"
    assert record["native_control"]["start_conformer_rmsd_angstrom"] is None
    assert any(needle in note for note in preparation.notes)


def test_control_missing_heavy_atom_coordinates_is_unsupported(chem):
    sites = [row for row in default_site_rows() if row["label_atom_id"] != "C3"]
    frozen, source = frozen_lactate(sites=sites)
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["unsupported_ligand"]
    assert record["native_control"]["reference_stereo_status"] == "not_assessed"
    assert record["native_control"]["start_conformer_rmsd_angstrom"] is None
    assert any("C3" in note for note in preparation.notes)


@pytest.mark.parametrize("mode", ["other_chain", "omitted"])
def test_control_without_coordinates_for_the_chain_is_unsupported(chem, mode):
    if mode == "other_chain":
        frozen, source = frozen_lactate(sites=default_site_rows(label_asym_id="B"))
    else:
        frozen, source = frozen_lactate(omit_sites=True)
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["unsupported_ligand"]
    assert record["native_control"]["reference_stereo_status"] == "not_assessed"
    assert any("atom_site" in note or "coordinates" in note for note in preparation.notes)


def test_control_start_conformer_coinciding_with_crystal_is_preparation_failed(
    monkeypatch, chem
):
    protocol = ligand_protocol(force_field_optimize=False)
    frozen, source = frozen_lactate()
    state = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    assert state.reference is not None
    monkeypatch.setattr(chem_adapter, "embed", copy_coordinates_embed(state.reference))
    preparation = prepare_conformer(state, protocol, 101)
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["preparation_failed"]
    assert record["native_control"]["start_conformer_rmsd_angstrom"] is None
    assert record["native_control"]["reference_stereo_status"] == "defined"
    assert record["outputs"]["crystal_reference"] is None
    assert preparation.files == {}
    assert preparation.molecule is None
    assert any("coincides" in note for note in preparation.notes)


def test_control_hydrogen_count_mismatch_is_unsupported_ligand(monkeypatch, chem):
    monkeypatch.setattr(chem_adapter, "explicit_hydrogen_count", lambda molecule: 0)
    frozen, source = frozen_lactate()
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert "unsupported_ligand" in record["reason_codes"]
    assert record["explicit_hydrogen_count"] == 0
    assert preparation.files == {}
    assert preparation.molecule is None
    assert any("hydrogen" in note for note in preparation.notes)


# --- unsupported protocol policies and argument checks --------------------------------------
@pytest.mark.parametrize(
    "field,value,changes",
    [
        (
            "protonation_policy",
            "explicit_ph_model",
            {"protonation_policy": "explicit_ph_model"},
        ),
        (
            "protonation_policy",
            "explicit_rule_set",
            {"protonation_policy": "explicit_rule_set"},
        ),
        (
            "tautomer_policy",
            "enumerate_explicit",
            {"tautomer_policy": "enumerate_explicit"},
        ),
    ],
)
def test_unsupported_ligand_policy_is_refused_explicitly(chem, field, value, changes):
    protocol = ligand_protocol(**changes)
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(protocol, registered_source(), registry=[])
    message = text_of(caught.value)
    assert field in message and value in message
    assert "not implemented in this version" in message


def test_unsupported_native_control_source_is_refused_explicitly(chem):
    protocol = ligand_protocol(native_control_source="frozen_mmcif_atom_site")
    frozen, source = frozen_lactate()
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(protocol, source, frozen_structure=frozen)
    message = text_of(caught.value)
    assert "native_control_source" in message
    assert "frozen_mmcif_atom_site" in message
    assert "not implemented in this version" in message


def test_toolkit_version_mismatch_is_refused_naming_both_versions(chem):
    protocol = ligand_protocol()
    installed = chem_adapter.toolkit_version()
    protocol["tool_versions"]["rdkit"]["version"] = "0.0.0-other"
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(
            protocol, registered_source(), registry=[registry_row("CCO", "STR0001")]
        )
    message = text_of(caught.value)
    assert installed in message and "0.0.0-other" in message


def test_invalid_ligand_source_is_an_input_error(chem):
    protocol = ligand_protocol()
    bad_sources = [
        None,
        {},
        {"kind": "other"},
        {"kind": "registered_structure"},
        {"kind": "registered_structure", "structure_id": "bad"},
        {"kind": "frozen_control"},
        {"kind": "registered_structure", "structure_id": "STR0001", "extra": "x"},
    ]
    for bad in bad_sources:
        with pytest.raises(InputError) as caught:
            resolve_ligand_state(protocol, bad, registry=[])
        assert "ligand_source" in text_of(caught.value)


def test_invalid_protocol_propagates_input_error(chem):
    frozen, source = frozen_lactate()
    with pytest.raises(InputError):
        resolve_ligand_state({}, source, frozen_structure=frozen)


@pytest.mark.parametrize("seed", [999, -1, 2**31, True, "101", 101.0])
def test_embedding_seed_must_be_one_of_the_protocol_seeds(chem, seed):
    protocol = ligand_protocol()
    state = resolve_ligand_state(
        protocol, registered_source(), registry=[registry_row("CCO", "STR0001")]
    )
    with pytest.raises(InputError) as caught:
        prepare_conformer(state, protocol, seed)
    message = text_of(caught.value)
    assert "embedding_seed" in message
    assert repr(seed) in message


@pytest.mark.parametrize(
    "directory",
    ["", "/abs", "../x", "a//b", "a\\b", "a/../b", ".", "lig ands", "ligands/", 5],
)
def test_directory_must_match_the_relative_path_pattern(chem, directory):
    protocol = ligand_protocol()
    state = resolve_ligand_state(
        protocol, registered_source(), registry=[registry_row("CCO", "STR0001")]
    )
    with pytest.raises(ValueError):
        prepare_conformer(state, protocol, 101, directory=directory)


@pytest.mark.parametrize("repeat", [0, 3, True, False, 1.0, "2", None])
def test_repeat_must_be_one_or_two(chem, repeat):
    protocol = ligand_protocol()
    state = resolve_ligand_state(
        protocol, registered_source(), registry=[registry_row("CCO", "STR0001")]
    )
    with pytest.raises(ValueError):
        prepare_conformer(state, protocol, 101, repeat=repeat)


# --- registry problems ----------------------------------------------------------------------
def test_missing_or_superseded_or_duplicated_structure_is_input_error(chem):
    protocol = ligand_protocol()
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(
            protocol,
            registered_source("STR9999"),
            registry=[registry_row("CCO", "STR0001")],
        )
    assert "STR9999" in text_of(caught.value)

    superseded = registry_row(
        "CCO", "STR0001", status="superseded", superseded_by="STR0002"
    )
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(protocol, registered_source(), registry=[superseded])
    message = text_of(caught.value)
    assert "STR0001" in message and "current" in message

    duplicate = [
        registry_row("CCO", "STR0001"),
        registry_row("CCO", "STR0001"),
    ]
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(protocol, registered_source(), registry=duplicate)
    assert "STR0001" in text_of(caught.value)


def test_registry_row_that_does_not_reproduce_is_preparation_failed_with_field_named(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    row["inchikey"] = "AAAAAAAAAAAAAA-BBBBBBBBBB-N"
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])
    assert state.blocking_reasons == ("preparation_failed",)
    assert state.descriptor["state_smiles"] is None
    assert state.net_charge is None
    assert state.molecule is None
    preparation = prepare_conformer(state, protocol, 101)
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["preparation_failed"]
    assert record["source_structure"]["inchikey"] == "AAAAAAAAAAAAAA-BBBBBBBBBB-N"
    assert record["net_charge"] is None
    assert record["outputs"]["ligand_sdf"] is None
    assert preparation.files == {}
    assert any("inchikey" in note for note in preparation.notes)

    second = registry_row("CCO", "STR0001")
    second["net_charge"] = "1"
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[second]
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["preparation_failed"]
    assert any("net_charge" in note for note in preparation.notes)


def test_unparseable_smiles_in_registry_row_is_unsupported_ligand(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    row["smiles"] = "C1CC"
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["unsupported_ligand"]
    assert record["source_structure"]["smiles"] == "C1CC"
    assert record["net_charge"] is None
    assert record["explicit_hydrogen_count"] is None
    assert record["embedding_parameters"] == {
        "force_field_optimize": True,
        "force_field": "mmff94s",
    }
    assert record["embedding_seed"] == 101
    assert record["outputs"]["ligand_sdf"] is None
    assert preparation.files == {}
    assert preparation.molecule is None
    assert any(
        "could not describe" in note or "could not parse" in note
        for note in preparation.notes
    )


# --- environment and reproducibility checks -------------------------------------------------
def test_missing_rdkit_raises_chem_unavailable(monkeypatch):
    protocol = ligand_protocol(rdkit_version="2000.1-synthetic")

    def raise_chem_unavailable():
        raise ChemUnavailable()

    monkeypatch.setattr(chem_adapter, "toolkit_version", raise_chem_unavailable)
    with pytest.raises(ChemUnavailable):
        resolve_ligand_state(protocol, registered_source(), registry=[])


def test_repeat_with_a_different_second_run_names_both_hashes(monkeypatch, chem):
    protocol = ligand_protocol()
    row = registry_row("CCCCOCC", "STR0001")
    state = resolve_ligand_state(
        protocol, registered_source(), registry=[row]
    )
    original_embed = chem_adapter.embed
    seeds: list[int] = []

    def alternating_embed(molecule, seed):
        seeds.append(seed)
        if len(seeds) == 1:
            return original_embed(molecule, seed)
        return original_embed(molecule, seed + 1)

    monkeypatch.setattr(chem_adapter, "embed", alternating_embed)
    recorded: list[bytes] = []
    original_sdf = chem_adapter.sdf_bytes

    def recording_sdf(molecule, name):
        data = original_sdf(molecule, name)
        recorded.append(data)
        return data

    monkeypatch.setattr(chem_adapter, "sdf_bytes", recording_sdf)
    with pytest.raises(InputError) as caught:
        prepare_conformer(state, protocol, 101, repeat=2)
    assert len(recorded) == 2
    first_hash = hashlib.sha256(recorded[0]).hexdigest()
    second_hash = hashlib.sha256(recorded[1]).hexdigest()
    assert first_hash != second_hash
    message = text_of(caught.value)
    assert state.ligand_state_id in message
    assert "101" in message
    assert first_hash in message and second_hash in message


def test_library_writes_no_files(monkeypatch, tmp_path, chem):
    monkeypatch.chdir(tmp_path)

    def snapshot():
        return sorted(str(path.relative_to(tmp_path)) for path in tmp_path.rglob("*"))

    before = snapshot()
    protocol = ligand_protocol()
    state = resolve_ligand_state(
        protocol, registered_source(), registry=[registry_row("CCO", "STR0001")]
    )
    preparation = prepare_conformer(state, protocol, 101, directory="ligands")
    assert preparation.record["status"] == "prepared"
    frozen, source = frozen_lactate()
    control = prepare_ligand(
        protocol, source, embedding_seed=101, frozen_structure=frozen
    )
    assert control.record["status"] == "prepared"
    assert snapshot() == before == []


def test_corrupted_record_is_a_library_bug_runtime_error(monkeypatch, chem):
    protocol = ligand_protocol()
    state = resolve_ligand_state(
        protocol, registered_source(), registry=[registry_row("CCO", "STR0001")]
    )
    monkeypatch.setattr(chem_adapter, "explicit_hydrogen_count", lambda molecule: -1)
    with pytest.raises(RuntimeError) as caught:
        prepare_conformer(state, protocol, 101)
    message = str(caught.value)
    assert "explicit_hydrogen_count" in message
    assert "dock_ligand_preparation.schema.json" in message


def test_inputs_are_not_mutated_by_resolution(chem):
    protocol = ligand_protocol()
    source = registered_source()
    row = registry_row("CCO", "STR0001")
    before_protocol = copy.deepcopy(protocol)
    before_source = copy.deepcopy(source)
    before_row = copy.deepcopy(row)
    registry = [row]
    resolve_ligand_state(protocol, source, registry=registry)
    prepare_ligand(protocol, source, embedding_seed=101, registry=registry)
    assert protocol == before_protocol
    assert source == before_source
    assert row == before_row
    assert registry == [before_row]


# --- F01: a state is bound to the protocol it was resolved under -----------------------------
@pytest.mark.parametrize(
    "changes",
    [
        {"stereo_policy": "preserve_registered"},
        {"charge_difference_policy": "allow_declared_difference"},
        {"protonation_policy": "explicit_ph_model"},
    ],
    ids=["stereo-policy", "charge-policy", "unimplemented-protonation"],
)
def test_preparing_under_a_different_protocol_is_refused_naming_both_ids(chem, changes):
    base = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    state = resolve_ligand_state(base, registered_source(), registry=[row])
    assert state.resolved_protocol_id == validate_protocol(base)
    other = ligand_protocol(**changes)
    assert validate_protocol(other) != validate_protocol(base)

    with pytest.raises(InputError) as caught:
        prepare_conformer(state, other, 101)
    message = text_of(caught.value)
    assert "ligand state was resolved under a different protocol" in message
    assert validate_protocol(base) in message
    assert validate_protocol(other) in message
    assert "resolved again" in message


def test_preparing_a_state_under_another_rdkit_version_is_refused(chem):
    base = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    state = resolve_ligand_state(base, registered_source(), registry=[row])
    other = ligand_protocol(rdkit_version="0.0.0-other")
    with pytest.raises(InputError) as caught:
        prepare_conformer(state, other, 101)
    message = text_of(caught.value)
    assert "ligand state was resolved under a different protocol" in message
    assert validate_protocol(base) in message
    assert validate_protocol(other) in message


def test_resolved_state_accepts_the_same_protocol_in_another_key_order(chem):
    protocol = ligand_protocol()
    row = registry_row("CCCCOCC", "STR0001")
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])
    first = prepare_conformer(state, protocol, 101)
    second = prepare_conformer(state, reverse_keys(protocol), 101)
    assert second.record == first.record
    assert second.files == first.files


def test_hand_built_state_with_copied_protocol_id_is_still_re_checked(chem):
    base = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    state = resolve_ligand_state(base, registered_source(), registry=[row])
    unsupported = ligand_protocol(protonation_policy="explicit_ph_model")
    forged = replace(state, resolved_protocol_id=validate_protocol(unsupported))
    with pytest.raises(InputError) as caught:
        prepare_conformer(forged, unsupported, 101)
    message = text_of(caught.value)
    assert "protonation_policy" in message
    assert "not implemented in this version" in message
    assert "different protocol" not in message


def test_prepare_ligand_is_unaffected_by_the_protocol_binding(chem):
    row = registry_row("CC(N)C(=O)O", "STR0001")
    other = ligand_protocol(stereo_policy="preserve_registered")
    preparation = prepare_ligand(
        other, registered_source(), embedding_seed=101, registry=[row]
    )
    assert preparation.record["status"] == "prepared"
    assert preparation.record["protocol_id"] == validate_protocol(other)


# --- F02: a state must still match the identity it was resolved with -------------------------
def test_in_place_molecule_edit_is_refused_by_identity_check(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])
    state.molecule.GetAtomWithIdx(2).SetAtomicNum(7)
    with pytest.raises(InputError) as caught:
        prepare_conformer(state, protocol, 101)
    message = text_of(caught.value)
    assert "ligand state content does not match its identity" in message
    assert "state_smiles" in message


@pytest.mark.parametrize(
    "container,key,value,needle",
    [
        ("source_structure", "net_charge", 7, "nested source data"),
        ("source_structure", "smiles", "CCCO", "nested source data"),
        ("ligand_source", "structure_id", "STR9999", "nested source data"),
        ("descriptor", "state_smiles", "CCC", "state_smiles"),
    ],
    ids=["snapshot-charge", "snapshot-smiles", "ligand-source", "descriptor"],
)
def test_in_place_nested_record_edit_is_refused(chem, container, key, value, needle):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])
    getattr(state, container)[key] = value
    with pytest.raises(InputError) as caught:
        prepare_conformer(state, protocol, 101)
    message = text_of(caught.value)
    assert "ligand state content does not match its identity" in message
    assert needle in message


def test_moleculeless_state_with_edited_nested_data_is_refused(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    row["smiles"] = "C1CC"
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])
    assert state.molecule is None
    state.source_structure["net_charge"] = 7
    with pytest.raises(InputError) as caught:
        prepare_conformer(state, protocol, 101)
    message = text_of(caught.value)
    assert "ligand state content does not match its identity" in message
    assert "nested source data" in message


@pytest.mark.parametrize("mode", ["coordinates", "element"], ids=["moved", "transmuted"])
def test_control_reference_edits_are_refused(chem, mode):
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    state = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    assert state.reference is not None
    assert state.reference_sha256 is not None
    if mode == "coordinates":
        from rdkit.Geometry import Point3D

        state.reference.GetConformer().SetAtomPosition(0, Point3D(9.0, 9.0, 9.0))
    else:
        state.molecule.GetAtomWithIdx(0).SetAtomicNum(7)
    with pytest.raises(InputError) as caught:
        prepare_conformer(state, protocol, 101)
    message = text_of(caught.value)
    assert "frozen control reference does not match its identity" in message
    if mode == "coordinates":
        assert "reference_sha256" in message


def test_control_state_that_lost_its_reference_is_refused(chem):
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    state = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    assert state.reference_sha256 is not None
    object.__setattr__(state, "reference", None)
    with pytest.raises(InputError) as caught:
        prepare_conformer(state, protocol, 101)
    message = text_of(caught.value)
    assert "frozen control reference does not match its identity" in message
    assert "no reference molecule" in message


@pytest.mark.parametrize("text", ["1_0", "\u0661", "1.0", "+1_0"], ids=ascii)
def test_control_charge_text_must_be_a_plain_integer(chem, text):
    atoms = default_atom_rows()
    atoms[5]["charge"] = text
    frozen, source = frozen_lactate(atoms=atoms)
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["control_bonds_incomplete"]
    assert record["native_control"]["component_net_charge"] is None
    assert any("charge" in note for note in preparation.notes), preparation.notes
    validate_document(record, "dock_ligand_preparation", "ligand preparation record")


def test_deep_copied_state_prepares_with_the_same_ids_and_bytes(chem):
    protocol = ligand_protocol()
    row = registry_row("CCCCOCC", "STR0001")
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])
    first = prepare_conformer(state, protocol, 101)
    twin = copy.deepcopy(state)
    second = prepare_conformer(twin, protocol, 101)
    assert second.record == first.record
    assert second.files == first.files

    frozen, source = frozen_lactate()
    control = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    control_first = prepare_conformer(control, protocol, 101)
    control_twin = copy.deepcopy(control)
    assert control_twin.reference_sha256 == control.reference_sha256
    control_second = prepare_conformer(control_twin, protocol, 101)
    assert control_second.record == control_first.record
    assert control_second.files == control_first.files


# --- F03: frozen control block identity and _chem_comp_atom charges ---------------------------
def test_control_block_name_must_match_the_declared_pdb_id(chem):
    protocol = ligand_protocol()
    frozen, source = frozen_lactate(pdb_id="8XXX", block_pdb_id="9ZZZ")
    with pytest.raises(InputError) as caught:
        resolve_ligand_state(protocol, source, frozen_structure=frozen)
    message = text_of(caught.value)
    assert "data_9ZZZ" in message
    assert "data_8XXX" in message

    lower, lower_source = frozen_lactate(pdb_id="9ZZZ", block_pdb_id="9zzz")
    state = resolve_ligand_state(protocol, lower_source, frozen_structure=lower)
    assert state.blocking_reasons == ()
    preparation = prepare_conformer(state, protocol, 101)
    assert preparation.record["status"] == "prepared"


@pytest.mark.parametrize(
    "mode",
    ["question_mark", "dot", "missing_column"],
)
def test_control_unreadable_charge_blocks_with_null_counts(chem, mode):
    atoms = default_atom_rows()
    kwargs: dict = {}
    if mode == "question_mark":
        atoms[5]["charge"] = "?"
    elif mode == "dot":
        atoms[5]["charge"] = "."
    else:
        kwargs["atom_tags"] = ("comp_id", "atom_id", "type_symbol")
    frozen, source = frozen_lactate(atoms=atoms, **kwargs)
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["control_bonds_incomplete"]
    assert record["native_control"] == {
        "heavy_atom_count": None,
        "hydrogen_atom_count": None,
        "component_net_charge": None,
        "reference_stereo_status": "not_assessed",
        "start_conformer_rmsd_angstrom": None,
    }
    assert record["net_charge"] is None
    assert record["explicit_hydrogen_count"] is None
    assert preparation.files == {}
    assert preparation.molecule is None
    if mode == "missing_column":
        assert any("charge column is missing" in note for note in preparation.notes)
    else:
        assert any(
            "chem_comp_atom row 6" in note and "charge" in note
            for note in preparation.notes
        ), preparation.notes
    validate_document(record, "dock_ligand_preparation", "ligand preparation record")


def test_control_with_explicit_zero_charges_prepares(chem):
    atoms = [dict(row, charge="0") for row in default_atom_rows()]
    atoms.append({"comp_id": "LIG", "atom_id": "H6", "type_symbol": "H", "charge": "0"})
    bonds = default_bond_rows()
    bonds.append(
        {
            "comp_id": "LIG",
            "atom_id_1": "O3",
            "atom_id_2": "H6",
            "value_order": "SING",
            "pdbx_aromatic_flag": "N",
        }
    )
    frozen, source = frozen_lactate(atoms=atoms, bonds=bonds)
    preparation = prepare_ligand(
        ligand_protocol(), source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "prepared"
    assert record["reason_codes"] == []
    native = record["native_control"]
    assert native["heavy_atom_count"] == 6
    assert native["hydrogen_atom_count"] == 6
    assert native["component_net_charge"] == 0
    assert record["net_charge"] == 0
    assert record["explicit_hydrogen_count"] == native["hydrogen_atom_count"]


# --- F04: every record carries the planned seed and parameters -------------------------------
def test_blocked_record_carries_the_planned_seed_and_parameters(chem):
    protocol = ligand_protocol()
    row = registry_row("CC(N)C(=O)O", "STR0001")
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])
    assert state.blocking_reasons == ("stereo_unspecified",)
    parameters = {"force_field_optimize": True, "force_field": "mmff94s"}
    preparation = prepare_conformer(state, protocol, 202)
    record = preparation.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["stereo_unspecified"]
    assert record["embedding_parameters"] == parameters
    assert record["embedding_seed"] == 202
    assert record["conformer_id"] == conformer_id(
        state.ligand_state_id, parameters, 202
    )
    assert record["explicit_hydrogen_count"] is None
    assert record["outputs"] == {
        "ligand_sdf": None,
        "ligand_pdbqt": None,
        "crystal_reference": None,
    }
    validate_document(record, "dock_ligand_preparation", "ligand preparation record")

    other = prepare_conformer(state, protocol, 101)
    assert other.record["embedding_seed"] == 101
    assert other.record["conformer_id"] == conformer_id(
        state.ligand_state_id, parameters, 101
    )
    assert other.record["conformer_id"] != record["conformer_id"]
    assert other.record["ligand_state_id"] == record["ligand_state_id"]


# --- F05: the control record carries the _chem_comp_atom charge sum ---------------------------
def test_control_record_carries_component_net_charge_equal_to_net_charge(chem):
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    preparation = prepare_ligand(
        protocol, source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    native = record["native_control"]
    assert native["component_net_charge"] == -1
    assert record["net_charge"] == native["component_net_charge"] == -1


def test_control_with_plus_one_component_charge_records_it(chem):
    protocol = ligand_protocol()
    atoms = [{"comp_id": "LIG", "atom_id": "N1", "type_symbol": "N", "charge": "1"}]
    atoms.extend(
        {"comp_id": "LIG", "atom_id": f"H{i}", "type_symbol": "H", "charge": "0"}
        for i in ("1", "2", "3", "4")
    )
    bonds = [
        {
            "comp_id": "LIG",
            "atom_id_1": "N1",
            "atom_id_2": f"H{i}",
            "value_order": "SING",
            "pdbx_aromatic_flag": "N",
        }
        for i in ("1", "2", "3", "4")
    ]
    sites = [
        {
            "group_pdb": "HETATM",
            "label_atom_id": atom_id,
            "type_symbol": "N" if atom_id == "N1" else "H",
            "cartn_x": f"{1.0 * index:.3f}",
            "cartn_y": "0.000",
            "cartn_z": "0.000",
            "pdbx_pdb_model_num": "1",
            "label_alt_id": ".",
            "label_comp_id": "LIG",
            "label_asym_id": "L",
            "occupancy": "1.0",
        }
        for index, atom_id in enumerate(("N1", "H1", "H2", "H3", "H4"))
    ]
    frozen, source = frozen_lactate(atoms=atoms, bonds=bonds, sites=sites)
    preparation = prepare_ligand(
        protocol, source, embedding_seed=101, frozen_structure=frozen
    )
    record = preparation.record
    assert record["status"] == "prepared"
    assert record["reason_codes"] == []
    native = record["native_control"]
    assert native["component_net_charge"] == 1
    assert record["net_charge"] == native["component_net_charge"] == 1
    with_pdbqt = preparation.with_pdbqt(
        {"path": "ligands/9ZZZ_LIG_L.pdbqt", "sha256": "e" * 64}
    )
    validate_document(with_pdbqt, "dock_ligand_preparation", "ligand preparation record")


# --- F06: the stereo policy judges the selected fragment -------------------------------------
def test_stereo_policy_uses_the_selected_fragment_status(chem):
    mixed = "CCO.CC(N)C(=O)O"
    row = registry_row(mixed, "STR0001")
    info = chem_adapter.describe_smiles(mixed)
    assert info.fragment_count == 2
    assert info.stereo_status == "undefined"
    protocol = ligand_protocol(fragment_policy="select_explicit_fragment")

    ethanol = prepare_ligand(
        protocol,
        registered_source(),
        embedding_seed=101,
        registry=[row],
        selected_fragment_index=0,
    )
    record = ethanol.record
    assert record["status"] == "prepared"
    assert record["reason_codes"] == []
    assert record["selected_fragment_index"] == 0
    assert record["source_structure"] == {
        "smiles": mixed,
        "inchikey": info.inchikey,
        "net_charge": 0,
        "fragment_count": 2,
        "stereo_status": "undefined",
    }
    assert any(
        "fragment 0" in note and "none_present" in note for note in ethanol.notes
    ), ethanol.notes

    alanine = prepare_ligand(
        protocol,
        registered_source(),
        embedding_seed=101,
        registry=[row],
        selected_fragment_index=1,
    )
    record = alanine.record
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["stereo_unspecified"]
    assert record["selected_fragment_index"] == 1
    assert any(
        "fragment 1" in note and "undefined" in note for note in alanine.notes
    ), alanine.notes

    preserved = prepare_ligand(
        ligand_protocol(
            fragment_policy="select_explicit_fragment",
            stereo_policy="preserve_registered",
        ),
        registered_source(),
        embedding_seed=101,
        registry=[row],
        selected_fragment_index=1,
    )
    assert preserved.record["status"] == "prepared"
    assert preserved.record["selected_fragment_index"] == 1


# --- M3.3.2: the preparation record snapshot and the shared record-content helpers -----------
def test_prepared_record_snapshot_is_the_canonical_json_digest(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    expected = hashlib.sha256(canonical_bytes(preparation.record)).hexdigest()
    assert preparation.record_snapshot_sha256 == expected
    assert record_snapshot_sha256(preparation.record) == expected
    # A hand-built preparation around an edited record re-derives the digest, so a
    # changed record no longer matches the digest the original preparation carried.
    record = copy.deepcopy(preparation.record)
    record["embedding_seed"] = 999
    edited = LigandPreparation(
        record=record, files={}, molecule=None, notes=()
    )
    assert edited.record_snapshot_sha256 == hashlib.sha256(canonical_bytes(record)).hexdigest()
    assert edited.record_snapshot_sha256 != preparation.record_snapshot_sha256


def test_blocked_record_snapshot_is_the_canonical_json_digest(chem):
    protocol = ligand_protocol()
    row = registry_row("CC(N)C(=O)O", "STR0001")
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])
    preparation = prepare_conformer(state, protocol, 101)
    assert preparation.record["status"] == "blocked"
    assert preparation.record_snapshot_sha256 == hashlib.sha256(
        canonical_bytes(preparation.record)
    ).hexdigest()


def test_record_content_helpers_accept_the_prepared_registered_record(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    assert conformer_identity_problems(preparation.record) == []
    assert preparation_record_problems(protocol, preparation.record) == []
    assert preparation_record_problems(
        protocol, preparation.record, preparation.molecule
    ) == []


def test_record_content_helpers_accept_the_prepared_control_record(chem):
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    preparation = prepare_ligand(
        protocol, source, embedding_seed=101, frozen_structure=frozen
    )
    assert preparation.record["status"] == "prepared"
    assert preparation.record["net_charge"] == -1  # the charged-ligand path
    assert conformer_identity_problems(preparation.record) == []
    assert preparation_record_problems(protocol, preparation.record) == []
    assert preparation_record_problems(
        protocol, preparation.record, preparation.molecule
    ) == []


def test_record_content_helpers_report_a_tampered_record(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[row]
    )
    seed_only = copy.deepcopy(preparation.record)
    seed_only["embedding_seed"] = 999
    assert conformer_identity_problems(seed_only) != []
    assert preparation_record_problems(protocol, seed_only) != []
    wrong_charge = copy.deepcopy(preparation.record)
    wrong_charge["net_charge"] = wrong_charge["net_charge"] + 1
    # Without a molecule the content-based state identity is skipped, so the wrong
    # charge is only reported when the molecule is checked against the record.
    assert preparation_record_problems(protocol, wrong_charge) == []
    assert (
        preparation_record_problems(
            protocol, wrong_charge, preparation.molecule
        )
        != []
    )
