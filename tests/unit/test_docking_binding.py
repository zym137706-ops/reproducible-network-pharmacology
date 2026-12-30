"""M3.3.3.1 binding and replay guards for the ligand PDBQT adapter.

These are synthetic engineering fixtures. They check that the atom mapping builder
uses a PDBQT result only after binding it to the preparation and replaying
``write_ligand_pdbqt``; they make no claim that a ligand binds or is active.
"""

from __future__ import annotations

import copy
import hashlib
from dataclasses import replace

import pytest
from dock_ligand_support import ligand_protocol, registered_source, registry_row

from rnp.docking import pdbqt as docking_pdbqt
from rnp.docking.ligand import LigandPreparation, prepare_ligand
from rnp.docking.mapping import build_atom_mapping
from rnp.docking.pdbqt import LigandPdbqt, write_ligand_pdbqt
from rnp.docking.protocol import validate_protocol
from rnp.errors import InputError

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")


def text_of(error: BaseException) -> str:
    return "\n".join(
        [getattr(error, "message", str(error)), *getattr(error, "details", [])]
    )


def prepare_and_write(
    *,
    seed: int = 101,
    smiles: str = "CCO",
    merge: list[str] | None = None,
) -> tuple[dict, LigandPreparation, LigandPdbqt]:
    protocol = ligand_protocol(force_field_optimize=False)
    if merge is not None:
        protocol["preparation"]["meeko"]["merge_these_atom_types"] = merge
    preparation = prepare_ligand(
        protocol,
        registered_source(),
        embedding_seed=seed,
        registry=[registry_row(smiles)],
    )
    assert preparation.record["status"] == "prepared", preparation.record["reason_codes"]
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "written", result.notes
    return protocol, preparation, result


@pytest.fixture(scope="module")
def baseline() -> tuple[dict, LigandPreparation, LigandPdbqt]:
    return prepare_and_write()


def test_written_result_binds_protocol_state_conformer_and_sdf_hash(baseline):
    protocol, preparation, result = baseline

    assert result.protocol_id == validate_protocol(protocol)
    assert result.ligand_state_id == preparation.record["ligand_state_id"]
    assert result.conformer_id == preparation.record["conformer_id"]
    assert result.sdf_sha256 == hashlib.sha256(
        preparation.files["ligand_sdf"]
    ).hexdigest()

    mapping = build_atom_mapping(protocol, preparation, result)
    assert mapping.protocol_id == result.protocol_id
    assert mapping.ligand_state_id == result.ligand_state_id
    assert mapping.conformer_id == result.conformer_id
    assert mapping.files["ligand_pdbqt"]["sha256"] == result.sha256


@pytest.mark.parametrize("mode", ["empty", "garbage", "hash", "version"])
def test_tampered_pdbqt_bytes_hash_or_version_are_input_errors(baseline, mode):
    protocol, preparation, result = baseline
    if mode == "empty":
        changed = b""
        forged = replace(
            result, pdbqt=changed, sha256=hashlib.sha256(changed).hexdigest()
        )
        needle = "PDBQT bytes"
    elif mode == "garbage":
        changed = b"not a PDBQT structure\n"
        forged = replace(
            result, pdbqt=changed, sha256=hashlib.sha256(changed).hexdigest()
        )
        needle = "write_ligand_pdbqt replay"
    elif mode == "hash":
        forged = replace(result, sha256="0" * 64)
        needle = "pdbqt.sha256"
    else:
        forged = replace(result, meeko_version="0.0.0")
        needle = "meeko_version"

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, forged)
    assert needle in text_of(caught.value)


@pytest.mark.parametrize(
    ("field", "mutate", "needle"),
    [
        ("torsdof", lambda result: True, "pdbqt.torsdof"),
        ("atom_types", lambda result: list(result.atom_types), "pdbqt.atom_types"),
        (
            "atom_counts",
            lambda result: {**result.atom_counts, "pdbqt_atoms": "4"},
            "pdbqt.atom_counts.pdbqt_atoms",
        ),
        (
            "remarks",
            lambda result: {**copy.deepcopy(result.remarks), "index_map": [[1]]},
            "pdbqt.remarks.index_map",
        ),
        (
            "remarks",
            lambda result: {**copy.deepcopy(result.remarks), "index_map": "garbage"},
            "pdbqt.remarks.index_map",
        ),
        ("remarks", lambda result: None, "pdbqt.remarks"),
    ],
)
def test_strict_pdbqt_metadata_types_never_escape_raw_exceptions(
    baseline, field, mutate, needle
):
    protocol, preparation, result = baseline
    forged = replace(result, **{field: mutate(result)})

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, forged)
    assert needle in text_of(caught.value)


@pytest.mark.parametrize(
    "field",
    ["protocol_id", "ligand_state_id", "conformer_id", "sdf_sha256"],
)
def test_missing_or_changed_binding_field_is_refused(baseline, field):
    protocol, preparation, result = baseline
    forged = replace(result, **{field: ""})

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, forged)
    message = text_of(caught.value)
    assert f"pdbqt.{field}" in message
    assert "bound to this preparation and protocol" in message


def test_legacy_constructor_without_new_binding_fields_is_refused(baseline):
    protocol, preparation, result = baseline
    forged = LigandPdbqt(
        status=result.status,
        pdbqt=result.pdbqt,
        sha256=result.sha256,
        remarks=copy.deepcopy(result.remarks),
        atom_counts=copy.deepcopy(result.atom_counts),
        torsdof=result.torsdof,
        atom_types=result.atom_types,
        meeko_settings=copy.deepcopy(result.meeko_settings),
        meeko_version=result.meeko_version,
        reason_codes=result.reason_codes,
        notes=result.notes,
    )

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, forged)
    message = text_of(caught.value)
    assert "pdbqt.protocol_id" in message
    assert "bound to this preparation and protocol" in message


def test_result_from_another_seed_is_refused(baseline):
    protocol, first_preparation, first_result = baseline
    _, second_preparation, _ = prepare_and_write(seed=202)
    assert (
        first_preparation.record["conformer_id"]
        != second_preparation.record["conformer_id"]
    )

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, second_preparation, first_result)
    message = text_of(caught.value)
    assert "pdbqt.conformer_id" in message
    assert "pdbqt.sdf_sha256" in message


def test_synchronously_swapping_remark_lines_and_metadata_is_refused():
    protocol, preparation, result = prepare_and_write(smiles="CCCCCC", merge=[])
    lines = result.pdbqt.decode("ascii").splitlines()
    index_lines = [
        position
        for position, line in enumerate(lines)
        if line.startswith("REMARK INDEX MAP ")
    ]
    assert len(index_lines) >= 2

    first, second = index_lines[0], index_lines[1]
    lines[first], lines[second] = lines[second], lines[first]
    changed = ("\n".join(lines) + "\n").encode("ascii")
    remarks = copy.deepcopy(result.remarks)
    reordered_pairs: list[list[int]] = []
    for line in lines:
        if not line.startswith("REMARK INDEX MAP "):
            continue
        tokens = line.removeprefix("REMARK INDEX MAP ").split()
        assert len(tokens) % 2 == 0
        reordered_pairs.extend(
            [int(tokens[index]), int(tokens[index + 1])]
            for index in range(0, len(tokens), 2)
        )
    remarks["index_map"] = reordered_pairs
    forged = replace(
        result,
        pdbqt=changed,
        sha256=hashlib.sha256(changed).hexdigest(),
        remarks=remarks,
    )
    assert forged.pdbqt != result.pdbqt
    assert forged.sha256 != result.sha256

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, forged)
    message = text_of(caught.value)
    assert "write_ligand_pdbqt replay" in message
    assert "pdbqt.pdbqt" in message


def test_missing_record_identity_is_an_input_error_not_key_error(baseline):
    protocol, preparation, result = baseline
    record = copy.deepcopy(preparation.record)
    del record["conformer_id"]
    forged = LigandPreparation(
        record=record,
        files=preparation.files,
        molecule=preparation.molecule,
        notes=preparation.notes,
    )

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, forged, result)
    assert "conformer_id" in text_of(caught.value)


def test_sdf_and_pdbqt_path_collision_is_refused(baseline):
    protocol, preparation, result = baseline
    sdf_path = preparation.record["outputs"]["ligand_sdf"]["path"]

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, result, pdbqt_path=sdf_path)
    message = text_of(caught.value)
    assert "conflicts with the ligand SDF path" in message
    assert "files.ligand_sdf.path" in message
    assert "files.ligand_pdbqt.path" in message


def test_replay_runtime_failure_is_wrapped_as_input_error(baseline, monkeypatch):
    protocol, preparation, result = baseline

    def fail(*args, **kwargs):
        raise RuntimeError("replay exploded")

    monkeypatch.setattr(docking_pdbqt, "write_ligand_pdbqt", fail)
    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, result)
    message = text_of(caught.value)
    assert "write_ligand_pdbqt" in message
    assert "replay exploded" in message


def test_blocked_result_still_carries_the_preparation_binding():
    protocol = ligand_protocol()
    preparation = prepare_ligand(
        protocol,
        registered_source(),
        embedding_seed=101,
        registry=[registry_row("[2H]C([2H])([2H])C([2H])([2H])[2H]")],
    )
    assert preparation.record["status"] == "prepared"
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.protocol_id == validate_protocol(protocol)
    assert result.ligand_state_id == preparation.record["ligand_state_id"]
    assert result.conformer_id == preparation.record["conformer_id"]
    assert result.sdf_sha256 == preparation.record["outputs"]["ligand_sdf"]["sha256"]
