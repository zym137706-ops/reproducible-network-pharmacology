"""Additional M3.3.6 integration path tests written by the main reviewer (WSL only)."""

from __future__ import annotations

import copy
import dataclasses

import pytest

pytest.importorskip("meeko")

from dock_ligand_support import registered_source, registry_row  # noqa: E402
from dock_mapping_acceptance import build_cell_parts  # noqa: E402
from dock_pdbqt_samples import SAMPLES  # noqa: E402

from rnp.docking import (  # noqa: E402
    LigandPdbqt,
    check_links,
    integrate_ligand_preparation,
    prepare_ligand,
    replay_ligand_integration,
)
from rnp.errors import InputError  # noqa: E402

ETHANOL = next(s for s in SAMPLES if s.label == "ethanol")
LACTATE = next(s for s in SAMPLES if s.label == "control lactate")


def test_invalid_directory_and_pdbqt_path_raise_input_error_not_runtime_error():
    protocol, preparation, pdbqt, _ = build_cell_parts(ETHANOL, ("H",))
    for kwargs in (
        {"directory": "../outside"},
        {"directory": ""},
        {"directory": "a\\b"},
        {"pdbqt_path": "bad/../path.pdbqt"},
        {"pdbqt_path": preparation.record["outputs"]["ligand_sdf"]["path"]},
    ):
        with pytest.raises(InputError):
            integrate_ligand_preparation(protocol, preparation, pdbqt, **kwargs)


def test_custom_pdbqt_path_is_reflected_consistently_across_records():
    protocol, preparation, pdbqt, _ = build_cell_parts(ETHANOL, ("H",))
    custom = "custom_dir/my_ligand.pdbqt"
    integration = integrate_ligand_preparation(
        protocol, preparation, pdbqt, pdbqt_path=custom
    )
    ref = integration.ligand_record["outputs"]["ligand_pdbqt"]
    assert ref["path"] == custom
    assert integration.mapping_record["files"]["ligand_pdbqt"] == ref
    assert integration.cross_check_record["files"]["ligand_pdbqt"] == ref
    check_links(protocol, integration.link_records())
    # Replaying under a different default directory changes file refs and is rejected
    with pytest.raises(InputError):
        replay_ligand_integration(
            protocol, preparation, pdbqt, integration, directory="other_dir"
        )
    replay_ligand_integration(
        protocol, preparation, pdbqt, integration, pdbqt_path=custom
    )


def test_zero_charge_model_integrates_to_prepared():
    protocol, preparation, _unused, _m = build_cell_parts(ETHANOL, ("H",))
    protocol["preparation"]["meeko"]["charge_model"] = "zero"
    # Re-prepare under the modified protocol so protocol_id and conformer identity match
    preparation = prepare_ligand(
        protocol,
        registered_source(ETHANOL.structure_id),
        embedding_seed=ETHANOL.embedding_seed,
        registry=[registry_row(ETHANOL.smiles, ETHANOL.structure_id)],
    )
    from rnp.docking.pdbqt import write_ligand_pdbqt

    pdbqt = write_ligand_pdbqt(protocol, preparation)
    integration = integrate_ligand_preparation(protocol, preparation, pdbqt)
    assert integration.status == "prepared"
    assert integration.cross_check_record["charge_model"] == "zero"
    assert (
        integration.cross_check_record["checks"]["partial_charges_valid"]["verdict"]
        == "passed"
    )
    check_links(protocol, integration.link_records())


def test_blocked_pdbqt_write_produces_blocked_pair_without_evidence(monkeypatch):
    import rnp.docking.integration as integration_module

    protocol, preparation, pdbqt, _ = build_cell_parts(ETHANOL, ("H",))
    blocked_pdbqt = dataclasses.replace(
        pdbqt,
        status="blocked",
        pdbqt=None,
        sha256=None,
        reason_codes=("preparation_failed",),
    )
    assert isinstance(blocked_pdbqt, LigandPdbqt)
    monkeypatch.setattr(
        integration_module, "write_ligand_pdbqt", lambda *a, **kw: blocked_pdbqt
    )
    result = integrate_ligand_preparation(protocol, preparation, blocked_pdbqt)
    assert result.status == "blocked"
    assert result.cross_check_status is None
    assert result.rebuild_status is None
    assert result.rebuild_record is None
    assert result.cross_check_record is None
    assert result.reason_codes == ("preparation_failed",)
    assert result.ligand_record["status"] == "blocked"
    assert result.ligand_record["outputs"]["ligand_pdbqt"] is None
    assert result.mapping_record["status"] == "blocked"
    assert result.mapping_record["atom_counts"] is None
    assert set(result.link_records()) == {
        "dock_ligand_preparation",
        "dock_atom_mapping",
    }
    check_links(protocol, result.link_records())
    replay_ligand_integration(protocol, preparation, blocked_pdbqt, result)

    tampered = copy.deepcopy(result.link_records())
    tampered["dock_ligand_preparation"][0]["reason_codes"] = ["output_missing"]
    bad_candidate = {
        "ligand_record": tampered["dock_ligand_preparation"][0],
        "mapping_record": result.mapping_record,
        "rebuild_record": None,
        "cross_check_record": None,
    }
    with pytest.raises(InputError):
        replay_ligand_integration(protocol, preparation, blocked_pdbqt, bad_candidate)

    other_codes = dataclasses.replace(
        blocked_pdbqt, reason_codes=("output_missing",)
    )
    with pytest.raises(InputError):
        integrate_ligand_preparation(protocol, preparation, other_codes)


def test_in_place_edit_on_integration_dataclass_record_is_caught_by_replay():
    protocol, preparation, pdbqt, _ = build_cell_parts(ETHANOL, ("H",))
    integration = integrate_ligand_preparation(protocol, preparation, pdbqt)
    # Frozen dataclass, but nested dicts are mutable: replay must not trust identity or snapshot
    integration.ligand_record["tautomer_basis"] = "edited-in-place"
    with pytest.raises(InputError):
        replay_ligand_integration(protocol, preparation, pdbqt, integration)


def test_wrong_explicit_source_atoms_for_frozen_control_refused():
    protocol, preparation, pdbqt, _ = build_cell_parts(LACTATE, ("H",))
    with pytest.raises(InputError):
        integrate_ligand_preparation(
            protocol, preparation, pdbqt, source_atoms=[("BAD_ATOM", "Xx")]
        )
