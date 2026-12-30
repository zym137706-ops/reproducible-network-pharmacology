"""M3.3.6 ligand record integration on real written PDBQT cells (Meeko, WSL).

Replays the synthetic fixtures of the locked dock environment through
``rnp.docking.integration``: passed cells across the four merge settings, the real
``[Mg+2]`` ``not_evaluable`` cross-check (Meeko removes or retypes Mg before Gasteiger
charging, so partial charges are not independently recomputable), binding and byte-hash
refusals, the M3.3.5.1 anti-tamper replay (tampering that passes every record's own
self-checks must still be caught), the real ``failed`` propagation through the record
assembly seam, the prepared-task blocking of a blocked pack and determinism.  Nothing here
is a scientific claim: an integrated ``prepared`` result means the recorded evidence was
reproduced and consistently linked under the protocol, nothing more.  The module-level
importorskip keeps the file out of environments without the optional ``dock`` extra (the
Windows development environment); the locked dock environment (official target, WSL) runs
it.
"""

from __future__ import annotations

import copy
import dataclasses
import hashlib
import subprocess
import sys
from types import SimpleNamespace

import pytest
from dock_ligand_support import ligand_protocol, registered_source, registry_row
from dock_linked_fixture import synthetic_preparation
from dock_mapping_acceptance import CONTROL_SOURCE_ATOMS, build_cell_parts
from dock_pdbqt_samples import SAMPLES

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from rnp.config import validate_document  # noqa: E402
from rnp.docking import CHECK_NAMES  # noqa: E402
from rnp.docking._atom_counts import atom_count_problems  # noqa: E402
from rnp.docking.crosscheck import (  # noqa: E402
    _compare_parties,
    cross_check_ligand,  # noqa: E402
    cross_check_record_problems,
)
from rnp.docking.integration import (  # noqa: E402
    _records_from_cross_check,
    integrate_ligand_preparation,
    replay_ligand_integration,
)
from rnp.docking.ligand import prepare_ligand  # noqa: E402
from rnp.docking.links import check_links  # noqa: E402
from rnp.docking.pdbqt import write_ligand_pdbqt  # noqa: E402
from rnp.docking.rebuild import rebuild_ligand_from_pdbqt, rebuild_record_problems  # noqa: E402
from rnp.errors import InputError  # noqa: E402

ETHANOL = next(sample for sample in SAMPLES if sample.label == "ethanol")
FLUOROETHANOL = next(sample for sample in SAMPLES if sample.label == "fluoroethanol")
PHENOL = next(sample for sample in SAMPLES if sample.label == "phenol")
CONTROL_LACTATE = next(sample for sample in SAMPLES if sample.label == "control lactate")

_RECORD_SCHEMAS = {
    "ligand_record": "dock_ligand_preparation",
    "mapping_record": "dock_atom_mapping",
    "rebuild_record": "dock_pdbqt_rebuild",
    "cross_check_record": "dock_cross_check",
}


def _merge_text(merge: tuple[str, ...]) -> str:
    return "+".join(merge) if merge else "none"


def _cell(sample, merge):
    """Prepare, write and map one cell; return ``(protocol, preparation, pdbqt)``."""
    protocol, preparation, pdbqt, _mapping = build_cell_parts(sample, merge)
    return protocol, preparation, pdbqt


def _validate_records(result) -> None:
    for attribute, schema in _RECORD_SCHEMAS.items():
        record = getattr(result, attribute)
        if record is not None:
            validate_document(record, schema, attribute)


def _candidate_of(result) -> dict:
    return {
        "ligand_record": result.ligand_record,
        "mapping_record": result.mapping_record,
        "rebuild_record": result.rebuild_record,
        "cross_check_record": result.cross_check_record,
    }


def _assert_replay_rejects(protocol, preparation, pdbqt, candidate, path_prefix):
    with pytest.raises(InputError) as excinfo:
        replay_ligand_integration(protocol, preparation, pdbqt, candidate)
    assert excinfo.value.message == (
        "ligand integration records do not match full replay from the bound originals"
    )
    assert any(
        detail.startswith(path_prefix) for detail in excinfo.value.details
    ), excinfo.value.details


def _assert_detail(excinfo, fragment):
    """Assert one sorted detail of the raised ``InputError`` contains ``fragment``."""
    assert any(fragment in detail for detail in excinfo.value.details), excinfo.value.details


# --- the passed path ----------------------------------------------------------------------------
_PASSED_CELLS = (
    (ETHANOL, ("H",)),
    (ETHANOL, ("H", "HD")),
    (ETHANOL, ()),
    (FLUOROETHANOL, ("HD",)),
    (PHENOL, ("H",)),
    (CONTROL_LACTATE, ("H",)),
)


@pytest.mark.parametrize(
    ("sample", "merge"),
    _PASSED_CELLS,
    ids=[f"{sample.label}-{_merge_text(merge)}" for sample, merge in _PASSED_CELLS],
)
def test_passed_cells_integrate_link_and_replay(sample, merge):
    protocol, preparation, pdbqt = _cell(sample, merge)
    result = integrate_ligand_preparation(protocol, preparation, pdbqt)
    assert result.status == "prepared"
    assert result.cross_check_status == "passed"
    assert result.rebuild_status == "rebuilt"
    assert result.reason_codes == ()
    assert result.notes == ()
    _validate_records(result)
    assert atom_count_problems(result.mapping_record, "atom_mapping") == []
    if sample.kind == "frozen_control":
        # the integration's internal self-check runs all ligand-side rules via the shared
        # helper without exemptions; direct check_links still enforces M3.1's rule that a
        # frozen control ligand requires its receptor preparation record in the record set
        with pytest.raises(InputError) as excinfo:
            check_links(protocol, result.link_records())
        assert excinfo.value.details
        assert all(
            "frozen control does not match any receptor native_control row" in detail
            for detail in excinfo.value.details
        ), excinfo.value.details
    else:
        check_links(protocol, result.link_records())
    replayed = replay_ligand_integration(protocol, preparation, pdbqt, result)
    assert replayed.ligand_record == result.ligand_record
    assert replayed.mapping_record == result.mapping_record


def test_frozen_control_explicit_source_atoms_equal_the_bound_table():
    protocol, preparation, pdbqt = _cell(CONTROL_LACTATE, ("H",))
    explicit = integrate_ligand_preparation(
        protocol, preparation, pdbqt, source_atoms=CONTROL_SOURCE_ATOMS
    )
    implicit = integrate_ligand_preparation(protocol, preparation, pdbqt)
    assert explicit.ligand_record == implicit.ligand_record
    assert explicit.mapping_record == implicit.mapping_record
    assert explicit.rebuild_record == implicit.rebuild_record
    assert explicit.cross_check_record == implicit.cross_check_record


def test_integration_is_deterministic_and_link_records_are_deep_copies():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    first = integrate_ligand_preparation(protocol, preparation, pdbqt)
    second = integrate_ligand_preparation(protocol, preparation, pdbqt)
    for attribute in _RECORD_SCHEMAS:
        assert getattr(first, attribute) == getattr(second, attribute)
    records = first.link_records()
    records["dock_ligand_preparation"][0]["status"] = "tampered"
    records["dock_atom_mapping"][0]["mappings"].clear()
    records["dock_cross_check"][0]["status"] = "tampered"
    assert first.ligand_record["status"] == "prepared"
    assert first.mapping_record["mappings"]
    assert first.cross_check_record["status"] == "passed"
    assert first.link_records()["dock_ligand_preparation"][0]["status"] == "prepared"


# --- the real not_evaluable path ----------------------------------------------------------------
def test_magnesium_not_evaluable_blocks_both_records_and_replays():
    protocol = ligand_protocol()
    protocol["preparation"]["meeko"]["charge_model"] = "gasteiger"
    preparation = prepare_ligand(
        protocol,
        registered_source("STR0099"),
        embedding_seed=101,
        registry=[registry_row("[Mg+2]", "STR0099")],
    )
    assert preparation.record["status"] == "prepared"
    pdbqt = write_ligand_pdbqt(protocol, preparation)
    assert pdbqt.status == "written"
    cross_check = cross_check_ligand(protocol, preparation, pdbqt, directory="mappings")
    report = cross_check.record
    assert report["status"] == "not_evaluable"
    assert report["reason_codes"] == ["partial_charge_invalid"]
    verdicts = {name: report["checks"][name]["verdict"] for name in CHECK_NAMES}
    assert sum(verdict == "passed" for verdict in verdicts.values()) == 6
    assert verdicts["partial_charges_valid"] == "not_evaluable"
    reconstruction = cross_check.reconstruction()
    assert sum(value is True for value in reconstruction.values()) == 6
    assert reconstruction["partial_charges_valid"] is False
    assert report["coordinates"]["verdict"] == "passed"
    assert report["coordinates"]["max_deviation_angstrom"] == 0.0
    result = integrate_ligand_preparation(protocol, preparation, pdbqt)
    assert result.status == "blocked"
    assert result.cross_check_status == "not_evaluable"
    assert result.rebuild_status == "rebuilt"
    assert "partial_charge_invalid" in result.reason_codes
    assert result.ligand_record["status"] == "blocked"
    assert result.mapping_record["status"] == "blocked"
    for record in (result.ligand_record, result.mapping_record):
        assert "partial_charge_invalid" in record["reason_codes"]
    reference = result.ligand_record["outputs"]["ligand_pdbqt"]
    assert reference is not None
    assert result.mapping_record["files"]["ligand_pdbqt"] == reference
    assert result.cross_check_record["files"]["ligand_pdbqt"] == reference
    _validate_records(result)
    check_links(protocol, result.link_records())
    replay_ligand_integration(protocol, preparation, pdbqt, result)
    replay_ligand_integration(protocol, preparation, pdbqt, _candidate_of(result))


# --- binding and byte-hash refusals ---------------------------------------------------------------
def test_in_place_record_edit_is_refused_by_the_snapshot():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    preparation.record["embedding_seed"] = preparation.record["embedding_seed"] + 1
    with pytest.raises(InputError, match="changed after it was prepared"):
        integrate_ligand_preparation(protocol, preparation, pdbqt)


def test_replaced_record_drift_is_refused_by_the_record_checks():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    drifted_charge = copy.deepcopy(preparation.record)
    drifted_charge["net_charge"] = drifted_charge["net_charge"] + 1
    with pytest.raises(InputError, match="not consistent"):
        integrate_ligand_preparation(
            protocol, dataclasses.replace(preparation, record=drifted_charge), pdbqt
        )
    drifted_conformer = copy.deepcopy(preparation.record)
    drifted_conformer["conformer_id"] = "CONF-" + "0" * 12
    with pytest.raises(InputError, match="not consistent"):
        integrate_ligand_preparation(
            protocol, dataclasses.replace(preparation, record=drifted_conformer), pdbqt
        )


def test_blocked_preparation_record_is_refused():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    blocked = copy.deepcopy(preparation.record)
    blocked["status"] = "blocked"
    blocked["reason_codes"] = ["preparation_failed"]
    tampered = dataclasses.replace(preparation, record=blocked)
    with pytest.raises(InputError) as excinfo:
        integrate_ligand_preparation(protocol, tampered, pdbqt)
    assert any(
        detail.startswith("ligand_preparation.status") for detail in excinfo.value.details
    ), excinfo.value.details


def test_sdf_byte_drift_is_refused():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    files = dict(preparation.files)
    files["ligand_sdf"] = files["ligand_sdf"] + b"\n"
    tampered = dataclasses.replace(preparation, files=files)
    with pytest.raises(InputError) as excinfo:
        integrate_ligand_preparation(protocol, tampered, pdbqt)
    _assert_detail(excinfo, "outputs.ligand_sdf.sha256")


def test_crystal_reference_byte_drift_is_refused():
    protocol, preparation, pdbqt = _cell(CONTROL_LACTATE, ("H",))
    files = dict(preparation.files)
    reference = files["crystal_reference"]
    files["crystal_reference"] = reference[:-1] + bytes([reference[-1] ^ 0x01])
    tampered = dataclasses.replace(preparation, files=files)
    with pytest.raises(InputError) as excinfo:
        integrate_ligand_preparation(protocol, tampered, pdbqt)
    _assert_detail(excinfo, "outputs.crystal_reference.sha256")


def _with_bytes(pdbqt, data):
    """Return a PDBQT result carrying ``data`` with its own correct SHA-256."""
    return dataclasses.replace(pdbqt, pdbqt=data, sha256=hashlib.sha256(data).hexdigest())


def test_tampered_pdbqt_bytes_are_refused_even_with_a_matching_sha256():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    tampered = _with_bytes(pdbqt, pdbqt.pdbqt.replace(b"+0.034", b"+0.035", 1))
    with pytest.raises(InputError) as excinfo:
        integrate_ligand_preparation(protocol, preparation, tampered)
    _assert_detail(excinfo, "pdbqt.pdbqt")


def test_swapped_propanol_pdbqt_is_refused():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    propanol = prepare_ligand(
        protocol,
        registered_source("STR0098"),
        embedding_seed=101,
        registry=[registry_row("CCCO", "STR0098")],
    )
    propanol_pdbqt = write_ligand_pdbqt(protocol, propanol)
    assert propanol_pdbqt.status == "written"
    tampered = _with_bytes(pdbqt, propanol_pdbqt.pdbqt)
    with pytest.raises(InputError) as excinfo:
        integrate_ligand_preparation(protocol, preparation, tampered)
    _assert_detail(excinfo, "pdbqt.pdbqt")


def test_mismatched_pdbqt_binding_fields_are_refused():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    other_protocol = dataclasses.replace(pdbqt, protocol_id="PROT-" + "0" * 64)
    with pytest.raises(InputError) as excinfo:
        integrate_ligand_preparation(protocol, preparation, other_protocol)
    _assert_detail(excinfo, "pdbqt.protocol_id")
    other_sdf = dataclasses.replace(pdbqt, sdf_sha256="0" * 64)
    with pytest.raises(InputError) as excinfo:
        integrate_ligand_preparation(protocol, preparation, other_sdf)
    _assert_detail(excinfo, "pdbqt.sdf_sha256")
    blocked = dataclasses.replace(pdbqt, status="blocked", pdbqt=None, sha256=None)
    with pytest.raises(InputError) as excinfo:
        integrate_ligand_preparation(protocol, preparation, blocked)
    _assert_detail(excinfo, "pdbqt.status")


# --- the anti-tamper replay: self-check-blind tampering -------------------------------------------
def test_replay_catches_cross_check_tampering_that_self_checks_miss():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    result = integrate_ligand_preparation(protocol, preparation, pdbqt)
    candidate = _candidate_of(result)
    candidate["cross_check_record"] = copy.deepcopy(result.cross_check_record)
    candidate["cross_check_record"]["notes"] = ["zzz replay tamper probe"]
    assert candidate["cross_check_record"]["notes"] == sorted(
        set(candidate["cross_check_record"]["notes"])
    )
    assert cross_check_record_problems(candidate["cross_check_record"], "cross_check") == []
    _assert_replay_rejects(
        protocol, preparation, pdbqt, candidate, "cross_check_record.notes"
    )


def test_replay_catches_rebuild_note_tampering_that_self_checks_miss():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    result = integrate_ligand_preparation(protocol, preparation, pdbqt)
    candidate = _candidate_of(result)
    candidate["rebuild_record"] = copy.deepcopy(result.rebuild_record)
    candidate["rebuild_record"]["notes"] = ["zzz replay tamper probe"]
    assert rebuild_record_problems(candidate["rebuild_record"], "pdbqt_rebuild") == []
    _assert_replay_rejects(protocol, preparation, pdbqt, candidate, "rebuild_record.notes")


def test_replay_catches_mapping_reconstruction_tampering():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    result = integrate_ligand_preparation(protocol, preparation, pdbqt)
    tolerance = protocol["tolerances"]["prepared_coordinate_angstrom"]
    candidate = _candidate_of(result)
    candidate["mapping_record"] = copy.deepcopy(result.mapping_record)
    deviation = candidate["mapping_record"]["reconstruction"][
        "max_coordinate_deviation_angstrom"
    ]
    candidate["mapping_record"]["reconstruction"]["max_coordinate_deviation_angstrom"] = (
        min(deviation + 0.0001, tolerance / 2)
    )
    validate_document(
        candidate["mapping_record"], "dock_atom_mapping", "mapping record"
    )
    assert atom_count_problems(candidate["mapping_record"], "atom_mapping") == []
    _assert_replay_rejects(
        protocol,
        preparation,
        pdbqt,
        candidate,
        "mapping_record.reconstruction.max_coordinate_deviation_angstrom",
    )


def test_replay_catches_ligand_basis_tampering():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    result = integrate_ligand_preparation(protocol, preparation, pdbqt)
    candidate = _candidate_of(result)
    candidate["ligand_record"] = copy.deepcopy(result.ligand_record)
    candidate["ligand_record"]["protonation_basis"] = "preserve_registered (replay probe)"
    validate_document(
        candidate["ligand_record"], "dock_ligand_preparation", "ligand record"
    )
    _assert_replay_rejects(
        protocol, preparation, pdbqt, candidate, "ligand_record.protonation_basis"
    )


def test_replay_catches_swapped_cross_check_records_of_another_ligand():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    other_protocol, other_preparation, other_pdbqt = _cell(PHENOL, ("H",))
    result = integrate_ligand_preparation(protocol, preparation, pdbqt)
    other = integrate_ligand_preparation(other_protocol, other_preparation, other_pdbqt)
    candidate = _candidate_of(result)
    candidate["cross_check_record"] = other.cross_check_record
    _assert_replay_rejects(
        protocol, preparation, pdbqt, candidate, "cross_check_record"
    )


def test_replay_catches_magnesium_coordinate_and_rebuild_tampering():
    protocol = ligand_protocol()
    protocol["preparation"]["meeko"]["charge_model"] = "gasteiger"
    preparation = prepare_ligand(
        protocol,
        registered_source("STR0099"),
        embedding_seed=101,
        registry=[registry_row("[Mg+2]", "STR0099")],
    )
    pdbqt = write_ligand_pdbqt(protocol, preparation)
    result = integrate_ligand_preparation(protocol, preparation, pdbqt)
    candidate = _candidate_of(result)
    candidate["cross_check_record"] = copy.deepcopy(result.cross_check_record)
    candidate["cross_check_record"]["coordinates"]["max_deviation_angstrom"] = 0.001
    assert cross_check_record_problems(candidate["cross_check_record"], "cross_check") == []
    _assert_replay_rejects(
        protocol,
        preparation,
        pdbqt,
        candidate,
        "cross_check_record.coordinates.max_deviation_angstrom",
    )
    candidate["rebuild_record"] = copy.deepcopy(result.rebuild_record)
    candidate["rebuild_record"]["notes"] = ["zzz replay tamper probe"]
    assert rebuild_record_problems(candidate["rebuild_record"], "pdbqt_rebuild") == []
    _assert_replay_rejects(protocol, preparation, pdbqt, candidate, "rebuild_record.notes")


def test_replay_rejects_malformed_candidates():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    result = integrate_ligand_preparation(protocol, preparation, pdbqt)
    base = _candidate_of(result)
    with pytest.raises(InputError) as excinfo:
        replay_ligand_integration(protocol, preparation, pdbqt, {**base, "extra": {}})
    _assert_detail(excinfo, "unexpected key(s) ['extra']")
    shortened = {key: value for key, value in base.items() if key != "rebuild_record"}
    with pytest.raises(InputError) as excinfo:
        replay_ligand_integration(protocol, preparation, pdbqt, shortened)
    _assert_detail(excinfo, "missing key(s) ['rebuild_record']")
    null_mapping = dict(base, mapping_record=None)
    with pytest.raises(InputError) as excinfo:
        replay_ligand_integration(protocol, preparation, pdbqt, null_mapping)
    _assert_detail(excinfo, "mapping_record: expected the record mapping, got null")
    list_ligand = dict(base, ligand_record=["not a record"])
    with pytest.raises(InputError) as excinfo:
        replay_ligand_integration(protocol, preparation, pdbqt, list_ligand)
    _assert_detail(excinfo, "ligand_record: expected the record mapping, got list")
    not_a_number = dict(base, mapping_record=copy.deepcopy(result.mapping_record))
    not_a_number["mapping_record"]["atom_counts"]["sdf_atoms"] = float("nan")
    with pytest.raises(InputError) as excinfo:
        replay_ligand_integration(protocol, preparation, pdbqt, not_a_number)
    _assert_detail(excinfo, "mapping_record.atom_counts.sdf_atoms")
    with pytest.raises(InputError, match="expected a LigandIntegration"):
        replay_ligand_integration(protocol, preparation, pdbqt, "not a candidate")


# --- the real failed path and its downstream blocking ---------------------------------------------
def _failed_pack():
    """Return ``(protocol, pack)``: the blocked records of a genuine ``failed`` report.

    The report is produced by ``_compare_parties`` with a real rebuild record mutated to
    ``failed`` (a stand-in like ``test_docking_crosscheck.py`` uses), and the records are
    assembled by the library's own record assembly seam.
    """
    protocol, preparation, pdbqt, mapping = build_cell_parts(ETHANOL, ("H",))
    rebuild = rebuild_ligand_from_pdbqt(pdbqt.pdbqt)
    record = copy.deepcopy(rebuild.record)
    record["status"] = "failed"
    record["molecule"] = None
    record["reason_codes"] = ["stereo_conflict"]
    assert rebuild_record_problems(record) == []
    stand = SimpleNamespace(
        status="failed", reason_codes=("stereo_conflict",), record=record, molecule=None
    )
    report = _compare_parties(protocol, preparation, mapping, stand)
    assert report["status"] == "failed"
    assert cross_check_record_problems(report) == []
    ligand_record, mapping_record = _records_from_cross_check(
        protocol, preparation.record, mapping, report
    )
    assert ligand_record["status"] == "blocked"
    assert mapping_record["status"] == "blocked"
    assert set(report["reason_codes"]) <= set(ligand_record["reason_codes"])
    validate_document(ligand_record, "dock_ligand_preparation", "ligand record")
    validate_document(mapping_record, "dock_atom_mapping", "mapping record")
    assert atom_count_problems(mapping_record, "atom_mapping") == []
    pack = {
        "dock_ligand_preparation": [ligand_record],
        "dock_atom_mapping": [mapping_record],
        "dock_pdbqt_rebuild": [record],
        "dock_cross_check": [report],
    }
    check_links(protocol, pack)
    return protocol, pack


def test_failed_cross_check_blocks_records_that_still_link():
    _failed_pack()


def _prepared_task_for(fixture_records, ligand_record):
    """Return a synthetic prepared task re-bound to ``ligand_record``'s identity."""
    template = next(
        task for task in fixture_records["dock_task"] if task["status"] == "prepared"
    )
    task = copy.deepcopy(template)
    task["ligand_source"] = copy.deepcopy(ligand_record["ligand_source"])
    task["ligand_state_id"] = ligand_record["ligand_state_id"]
    task["conformer_id"] = ligand_record["conformer_id"]
    task["protocol_id"] = ligand_record["protocol_id"]
    task["reason_codes"] = []
    return task


def test_prepared_task_is_blocked_by_a_blocked_pack():
    protocol, pack = _failed_pack()
    ligand_record = pack["dock_ligand_preparation"][0]
    fixture_protocol, fixture_records, _audit = synthetic_preparation()
    task = _prepared_task_for(fixture_records, ligand_record)
    with pytest.raises(InputError) as excinfo:
        check_links(protocol, {**pack, "dock_task": [task]})
    details = excinfo.value.details
    assert any(
        "prepared task requires a prepared ligand preparation record" in detail
        for detail in details
    ), details
    assert any(
        "prepared task requires a prepared atom mapping record" in detail
        for detail in details
    ), details


def test_prepared_task_reports_no_status_problem_on_a_prepared_pack():
    protocol, preparation, pdbqt = _cell(ETHANOL, ("H",))
    result = integrate_ligand_preparation(protocol, preparation, pdbqt)
    fixture_protocol, fixture_records, _audit = synthetic_preparation()
    task = _prepared_task_for(fixture_records, result.ligand_record)
    with pytest.raises(InputError) as excinfo:
        check_links(protocol, {**result.link_records(), "dock_task": [task]})
    details = excinfo.value.details
    assert not any(
        "prepared task requires a prepared ligand preparation record" in detail
        for detail in details
    )
    assert not any(
        "prepared task requires a prepared atom mapping record" in detail
        for detail in details
    )
    # the untouched synthetic fixture stays consistently linked
    check_links(fixture_protocol, fixture_records)


# --- independence from Meeko at import time -------------------------------------------------------
def test_importing_the_integration_module_does_not_import_meeko():
    code = "import sys; import rnp.docking.integration; print('meeko' in sys.modules)"
    completed = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=True,
    )
    assert completed.stdout.strip() == "False"
