"""Independent replay boundaries using real synthetic writer outcomes."""

from dataclasses import replace

import pytest

pytest.importorskip("meeko")

from test_docking_pdbqt import prepared, prepared_with_meeko  # noqa: E402

from rnp.config import validate_document  # noqa: E402
from rnp.docking import (  # noqa: E402
    check_links,
    integrate_ligand_preparation,
    replay_ligand_integration,
    write_ligand_pdbqt,
)
from rnp.errors import ConfigError, InputError  # noqa: E402


def test_same_failure_reason_cannot_substitute_another_blocked_write():
    protocol, prep = prepared("C1CCCCCCCCCCC1")
    other, ethanol = prepared_with_meeko("CCO", hydrate=True)
    blocked = write_ligand_pdbqt(protocol, prep)
    swapped = write_ligand_pdbqt(other, ethanol)
    assert blocked.reason_codes == swapped.reason_codes == ("unsupported_pseudoatom",)
    result = integrate_ligand_preparation(protocol, prep, blocked)
    assert result.status == "blocked" and result.rebuild_record is None
    assert replay_ligand_integration(protocol, prep, blocked, result) == result
    with pytest.raises(InputError, match="not bound"):
        replay_ligand_integration(protocol, prep, swapped, result)
    for field, value in (
        ("pdbqt", b"unexpected"),
        ("sha256", "0" * 64),
        ("protocol_id", ""),
        ("conformer_id", ""),
        ("ligand_state_id", ""),
        ("sdf_sha256", "0" * 64),
        ("meeko_settings", {}),
        ("meeko_version", "wrong"),
    ):
        with pytest.raises(InputError) as exc:
            integrate_ligand_preparation(protocol, prep, replace(blocked, **{field: value}))
        assert any(f"pdbqt.{field}" in problem for problem in exc.value.details)


def test_blocked_write_cannot_claim_a_reconstruction_without_pdbqt():
    protocol, prep = prepared("CCO")
    result = integrate_ligand_preparation(protocol, prep, write_ligand_pdbqt(protocol, prep))
    record = result.mapping_record
    record.update(status="blocked", reason_codes=["preparation_failed"])
    validate_document(record, "dock_atom_mapping", "mapping")
    record["files"]["ligand_pdbqt"] = None
    with pytest.raises(ConfigError):
        validate_document(record, "dock_atom_mapping", "mapping")


def test_replay_refuses_outer_status_upgrade_and_individual_field_drift():
    protocol, prep = prepared("[Mg+2]")
    written = write_ligand_pdbqt(protocol, prep)
    result = integrate_ligand_preparation(protocol, prep, written)
    assert result.status == "blocked" and result.cross_check_status == "not_evaluable"
    for field, value in (
        ("status", "prepared"),
        ("cross_check_status", "passed"),
        ("rebuild_status", "failed"),
        ("reason_codes", ()),
        ("notes", ()),
    ):
        with pytest.raises(InputError) as exc:
            replay_ligand_integration(protocol, prep, written, replace(result, **{field: value}))
        assert any(f"candidate.{field}" in problem for problem in exc.value.details)


def test_oversized_candidates_fail_with_a_field_before_schema_or_repr():
    protocol, prep = prepared("CCO")
    written = write_ligand_pdbqt(protocol, prep)
    result = integrate_ligand_preparation(protocol, prep, written)
    result.rebuild_record["structure"]["atom_count"] = 10**5000
    with pytest.raises(InputError) as exc:
        check_links(protocol, result.link_records())
    assert any("atom_count" in problem for problem in exc.value.details)
    with pytest.raises(InputError) as exc:
        replay_ligand_integration(protocol, prep, written, result)
    assert any("rebuild_record.structure.atom_count" in problem for problem in exc.value.details)


def test_charge_accumulation_does_not_overflow_on_invalid_finite_inputs():
    protocol, prep = prepared("CCO")
    result = integrate_ligand_preparation(protocol, prep, write_ligand_pdbqt(protocol, prep))
    for atom in result.rebuild_record["structure"]["atoms"]:
        atom["partial_charge"] = 1e308
    with pytest.raises(InputError) as exc:
        check_links(protocol, result.link_records())
    assert any("partial_charge" in problem for problem in exc.value.details)
