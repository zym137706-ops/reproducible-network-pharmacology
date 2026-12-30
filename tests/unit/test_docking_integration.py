"""M3.3.6 record integration seams: synthetic unit tests, no Meeko needed.

Drives ``rnp.docking.integration._records_from_cross_check``, the blocked-record
assemblers and ``_record_differences`` directly.  The cross-check reports are genuine: a
real ``evaluate_cross_check`` run over the synthetic ethanol cell (the preparation and the
independent rebuild need only RDKit, which the development environment has), with real
``failed`` and ``not_evaluable`` variants derived through ``_compare_parties`` from real
mutated rebuilds, exactly like ``test_docking_crosscheck.py`` does.  One genuine ``failed``
report with unreadable structure records covers a blocked record with a ``None`` coordinate
deviation; the ``dock_cross_check`` schema makes a report that is simultaneously
``not_evaluable`` and deviation-less impossible (a missing structure forces a ``failed``
coordinate verdict and a ``failed`` overall status), which the corresponding test
documents.  The module-level subprocess check pins that importing the integration module
never imports Meeko.  Nothing here is a scientific claim: integrated records mean
reproduced, consistently linked evidence, nothing more.
"""

from __future__ import annotations

import copy
import hashlib
import subprocess
import sys
from types import SimpleNamespace

import pytest
from dock_mapping_acceptance import EXPECTATIONS
from dock_pdbqt_samples import SAMPLES, prepare_sample, sample_protocol
from test_docking_rebuild import ETHANOL_H

from rnp.config import validate_document
from rnp.docking._atom_counts import atom_count_problems
from rnp.docking.crosscheck import (
    _compare_parties,
    cross_check_record_problems,
    evaluate_cross_check,
)
from rnp.docking.integration import (
    MAX_LEAF_DIFFERENCES,
    _blocked_ligand_record,
    _blocked_mapping_record,
    _capped_differences,
    _record_differences,
    _records_from_cross_check,
)
from rnp.docking.links import check_links
from rnp.docking.mapping import AtomMapping
from rnp.docking.rebuild import (
    TYPE_ELEMENTS,
    rebuild_ligand_from_pdbqt,
    rebuild_record_problems,
)
from rnp.errors import InputError

ROLE_FULL = {
    "H": "heavy",
    "RP": "retained_polar_hydrogen",
    "RN": "retained_nonpolar_hydrogen",
    "MP": "merged_polar_hydrogen",
    "MN": "merged_nonpolar_hydrogen",
}
#: Owner SDF index of every retained/merged PDBQT atom of the ethanol ("H",) cell.
_OWNER_OF_PDBQT = {0: 0, 1: 1, 2: 2, 3: 2}
_ETHANOL_DATA = ETHANOL_H.encode()


def _build_ethanol_mapping(protocol, record):
    """Return the synthetic ``AtomMapping`` of the ethanol ("H",) cell.

    Rows, indexes, counts and AD4 types are the observed acceptance literals of
    ``dock_mapping_acceptance`` (the Meeko 0.9.0 output of this exact cell); the REMARK
    facts are read from the byte-exact PDBQT text of ``test_docking_rebuild``.  This is an
    engineering fixture of the locked environment, not a scientific decision.
    """
    expectation = EXPECTATIONS[0]
    rows = []
    for index, (pdbqt_index, short) in enumerate(expectation.forward):
        source_id = expectation.source_ids[index]
        role = ROLE_FULL[short]
        rows.append(
            {
                "source_atom_index": int(source_id[4:]) if source_id is not None else None,
                "source_atom_id": source_id,
                "equivalent_source_atom_ids": None,
                "sdf_atom_index": index,
                "pdbqt_atom_index": pdbqt_index,
                "element": TYPE_ELEMENTS[expectation.ad4[index]],
                "role": role,
                "mapping_origin": (
                    "source_heavy_atom" if role == "heavy" else "added_hydrogen"
                ),
                "owner_sdf_atom_index": (
                    None if role == "heavy" else _OWNER_OF_PDBQT[pdbqt_index]
                ),
                "ad4_atom_type": expectation.ad4[index],
            }
        )
    forward = tuple(
        {
            "sdf_atom_index": index,
            "pdbqt_atom_index": pdbqt_index,
            "role": ROLE_FULL[short],
        }
        for index, (pdbqt_index, short) in enumerate(expectation.forward)
    )
    reverse = tuple(
        {
            "pdbqt_atom_index": position,
            "sdf_atom_index": sdf_index,
            "role": ROLE_FULL[short],
            "merged_hydrogen_sdf_indices": list(merged),
        }
        for position, (sdf_index, short, merged) in enumerate(expectation.reverse)
    )
    return AtomMapping(
        record=None,
        mapping=tuple(rows),
        forward=forward,
        reverse=reverse,
        remarks={
            "smiles_present": True,
            "smiles_idx_present": True,
            "index_map_present": True,
            "h_parent_present": True,
            "smiles": "CCO",
            "smiles_idx": [[1, 1], [2, 2], [3, 3]],
            "index_map": [[1, 1], [2, 2], [3, 3], [9, 4]],
            "h_parent": [[3, 4]],
        },
        counts={
            "source_heavy_atoms": expectation.heavy,
            "sdf_atoms": expectation.sdf_atoms,
            "sdf_heavy_atoms": expectation.heavy,
            "pdbqt_atoms": expectation.pdbqt_atoms,
            "pdbqt_heavy_atoms": expectation.heavy,
            "pdbqt_polar_hydrogens": expectation.retained_polar,
            "pdbqt_nonpolar_hydrogens": expectation.retained_nonpolar,
            "merged_hydrogens": expectation.merged_polar + expectation.merged_nonpolar,
        },
        files={
            "ligand_sdf": copy.deepcopy(dict(record["outputs"]["ligand_sdf"])),
            "ligand_pdbqt": {
                "path": (
                    f"mappings/{record['ligand_state_id']}_{record['conformer_id']}.pdbqt"
                ),
                "sha256": hashlib.sha256(_ETHANOL_DATA).hexdigest(),
            },
        },
        ligand_source=copy.deepcopy(dict(record["ligand_source"])),
        ligand_state_id=record["ligand_state_id"],
        conformer_id=record["conformer_id"],
        protocol_id=record["protocol_id"],
        coordinate_tolerance_angstrom=protocol["tolerances"]["prepared_coordinate_angstrom"],
        notes=(),
    )


@pytest.fixture()
def ethanol_cell():
    """``(protocol, preparation, mapping, passed_report, rebuild_record)`` of one cell."""
    sample = SAMPLES[0]
    protocol = sample_protocol(sample)
    preparation = prepare_sample(sample)
    mapping = _build_ethanol_mapping(protocol, preparation.record)
    rebuild = rebuild_ligand_from_pdbqt(_ETHANOL_DATA)
    assert rebuild.status == "rebuilt"
    assert rebuild_record_problems(rebuild.record) == []
    report = evaluate_cross_check(protocol, preparation, mapping, rebuild)
    assert report["status"] == "passed"
    assert cross_check_record_problems(report) == []
    return protocol, preparation, mapping, report, rebuild.record


def _failed_report(protocol, preparation, mapping):
    """Return a genuine ``failed`` cross-check report and its paired rebuild record."""
    rebuild = rebuild_ligand_from_pdbqt(_ETHANOL_DATA)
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
    return report, record


# --- the record assembly seam -------------------------------------------------------------------
def test_passed_report_yields_prepared_records_and_a_linked_pack(ethanol_cell):
    protocol, preparation, mapping, report, rebuild_record = ethanol_cell
    prep_before = copy.deepcopy(preparation.record)
    report_before = copy.deepcopy(report)
    ligand_record, mapping_record = _records_from_cross_check(
        protocol, preparation.record, mapping, report
    )
    assert ligand_record["status"] == "prepared"
    assert ligand_record["reason_codes"] == []
    assert ligand_record["outputs"]["ligand_pdbqt"] == report["files"]["ligand_pdbqt"]
    assert mapping_record["status"] == "prepared"
    assert mapping_record["reason_codes"] == []
    validate_document(ligand_record, "dock_ligand_preparation", "ligand record")
    validate_document(mapping_record, "dock_atom_mapping", "mapping record")
    assert atom_count_problems(mapping_record, "atom_mapping") == []
    # the inputs were never modified in place
    assert preparation.record == prep_before
    assert report == report_before
    check_links(
        protocol,
        {
            "dock_ligand_preparation": [ligand_record],
            "dock_atom_mapping": [mapping_record],
            "dock_pdbqt_rebuild": [rebuild_record],
            "dock_cross_check": [report],
        },
    )


def test_failed_report_propagates_block_and_reason_codes(ethanol_cell):
    protocol, preparation, mapping, _report, _rebuild = ethanol_cell
    report, rebuild_record = _failed_report(protocol, preparation, mapping)
    ligand_record, mapping_record = _records_from_cross_check(
        protocol, preparation.record, mapping, report
    )
    assert ligand_record["status"] == "blocked"
    assert mapping_record["status"] == "blocked"
    assert ligand_record["reason_codes"] == report["reason_codes"]
    assert mapping_record["reason_codes"] == report["reason_codes"]
    validate_document(ligand_record, "dock_ligand_preparation", "ligand record")
    validate_document(mapping_record, "dock_atom_mapping", "mapping record")
    assert atom_count_problems(mapping_record, "atom_mapping") == []
    reconstruction = mapping_record["reconstruction"]
    assert reconstruction["stereo_match"] is False
    assert reconstruction["heavy_atom_graph_match"] is False
    assert reconstruction["partial_charges_valid"] is True
    check_links(
        protocol,
        {
            "dock_ligand_preparation": [ligand_record],
            "dock_atom_mapping": [mapping_record],
            "dock_pdbqt_rebuild": [rebuild_record],
            "dock_cross_check": [report],
        },
    )


def test_not_evaluable_report_blocks_and_never_passes(ethanol_cell):
    """A genuine ``not_evaluable`` report (real missing-REMARK rebuild) blocks."""
    protocol, preparation, mapping, _report, _rebuild = ethanol_cell
    data = _ETHANOL_DATA.replace(b"REMARK SMILES CCO\n", b"")
    negative = rebuild_ligand_from_pdbqt(data)
    assert negative.status == "insufficient_information"
    assert rebuild_record_problems(negative.record) == []
    local_mapping = copy.deepcopy(mapping)
    local_mapping.files["ligand_pdbqt"]["sha256"] = negative.record["pdbqt_sha256"]
    report = _compare_parties(protocol, preparation, local_mapping, negative)
    assert report["status"] == "not_evaluable"
    assert report["reason_codes"] == ["missing_pdbqt_remark"]
    assert cross_check_record_problems(report) == []
    ligand_record, mapping_record = _records_from_cross_check(
        protocol, preparation.record, local_mapping, report
    )
    assert ligand_record["status"] == "blocked"
    assert mapping_record["status"] == "blocked"
    assert ligand_record["reason_codes"] == ["missing_pdbqt_remark"]
    reconstruction = mapping_record["reconstruction"]
    # an unevaluated check is never reported as a match: only the charge check (which the
    # intact structure records still support) and the coordinates stayed evaluated
    assert reconstruction["partial_charges_valid"] is True
    assert reconstruction["atom_counts_match"] is False
    assert reconstruction["stereo_match"] is False
    assert reconstruction["heavy_atom_graph_match"] is False
    assert (
        reconstruction["max_coordinate_deviation_angstrom"]
        == report["coordinates"]["max_deviation_angstrom"]
    )
    validate_document(mapping_record, "dock_atom_mapping", "mapping record")


def test_failed_report_with_null_deviation_blocks_with_null_reconstruction(ethanol_cell):
    """A real unreadable-structure report drives ``max_deviation_angstrom=None``.

    The report is ``failed`` (its structure records are unreadable, so the coordinate
    verdict is ``failed`` with a null deviation); the seam must carry the ``None``
    deviation into the blocked atom-mapping record unchanged.  A report that is at once
    ``not_evaluable`` and deviation-less cannot exist: the cross-check schema forces a
    failed coordinate verdict (and a ``failed`` overall status) whenever the rebuild
    structure is missing, and otherwise requires at least one compared atom.
    """
    protocol, preparation, mapping, _report, _rebuild = ethanol_cell
    data = _ETHANOL_DATA.replace(b"-0.819", b"xx.xxxx")
    broken = rebuild_ligand_from_pdbqt(data)
    assert broken.status == "failed"
    assert broken.record["structure"] is None
    assert rebuild_record_problems(broken.record) == []
    local_mapping = copy.deepcopy(mapping)
    local_mapping.files["ligand_pdbqt"]["sha256"] = broken.record["pdbqt_sha256"]
    report = _compare_parties(protocol, preparation, local_mapping, broken)
    assert report["coordinates"]["max_deviation_angstrom"] is None
    assert cross_check_record_problems(report) == []
    ligand_record, mapping_record = _records_from_cross_check(
        protocol, preparation.record, local_mapping, report
    )
    assert ligand_record["status"] == "blocked"
    assert mapping_record["status"] == "blocked"
    reconstruction = mapping_record["reconstruction"]
    assert reconstruction["max_coordinate_deviation_angstrom"] is None
    assert (
        reconstruction["declared_coordinate_tolerance_angstrom"]
        == protocol["tolerances"]["prepared_coordinate_angstrom"]
    )
    validate_document(mapping_record, "dock_atom_mapping", "mapping record")


def test_seam_rejects_unusable_blocking_evidence(ethanol_cell):
    protocol, preparation, mapping, report, _rebuild = ethanol_cell
    empty = copy.deepcopy(report)
    empty["status"] = "failed"
    empty["reason_codes"] = []
    with pytest.raises(InputError, match="no blocking reason code"):
        _records_from_cross_check(protocol, preparation.record, mapping, empty)
    unknown = copy.deepcopy(report)
    unknown["status"] = "failed"
    unknown["reason_codes"] = ["not_a_reason_code"]
    with pytest.raises(InputError, match="unknown blocking reason codes"):
        _records_from_cross_check(protocol, preparation.record, mapping, unknown)
    bogus = copy.deepcopy(report)
    bogus["status"] = "almost_passed"
    with pytest.raises(InputError, match="status"):
        _records_from_cross_check(protocol, preparation.record, mapping, bogus)


# --- blocked-PDBQT record assembly --------------------------------------------------------------
def test_blocked_records_assemble_into_a_linked_pack(ethanol_cell):
    protocol, preparation, _mapping, _report, _rebuild = ethanol_cell
    codes = ["mapping_incomplete", "output_missing"]
    ligand_record = _blocked_ligand_record(preparation.record, codes)
    mapping_record = _blocked_mapping_record(preparation.record, codes)
    assert ligand_record["status"] == "blocked"
    assert ligand_record["outputs"]["ligand_pdbqt"] is None
    assert ligand_record["reason_codes"] == codes
    assert mapping_record["status"] == "blocked"
    assert mapping_record["atom_counts"] is None
    assert mapping_record["pdbqt_remarks"] is None
    assert mapping_record["reconstruction"] is None
    assert mapping_record["mappings"] == []
    validate_document(ligand_record, "dock_ligand_preparation", "ligand record")
    validate_document(mapping_record, "dock_atom_mapping", "mapping record")
    assert atom_count_problems(mapping_record, "atom_mapping") == []
    check_links(
        protocol,
        {
            "dock_ligand_preparation": [ligand_record],
            "dock_atom_mapping": [mapping_record],
        },
    )


# --- the replay difference function -------------------------------------------------------------
def test_record_differences_distinguishes_bool_int_and_float():
    assert _record_differences({"a": True}, {"a": 1}, "r") == ["r.a: expected True, got 1"]
    assert _record_differences({"a": 1}, {"a": 1.0}, "r") == ["r.a: expected 1, got 1.0"]
    assert _record_differences({"a": 0.0}, {"a": -0.0}, "r") == [
        "r.a: expected 0.0, got -0.0"
    ]
    assert _record_differences({"a": True}, {"a": True}, "r") == []
    assert _record_differences({"a": 1}, {"a": 1}, "r") == []
    assert _record_differences({"a": "1"}, {"a": 1}, "r") == ['r.a: expected \'1\', got 1']


def test_record_differences_reports_nested_paths_and_keys():
    expected = {"a": {"b": [1, {"c": 2}], "d": "x"}}
    actual = {"a": {"b": [1, {"c": 3}], "e": "y"}, "f": 1}
    differences = _record_differences(expected, actual, "r")
    assert differences == [
        "r.a.b[1].c: expected 2, got 3",
        "r.a.d: missing",
        "r.a.e: unexpected key",
        "r.f: unexpected key",
    ]
    assert _record_differences({"l": [1, 2]}, {"l": [1]}, "r") == [
        "r.l: expected 2 item(s), got 1"
    ]


def test_record_differences_renders_unencodable_values_without_raising():
    nan = float("nan")
    differences = _record_differences({"a": 1.0}, {"a": nan}, "r")
    assert len(differences) == 1
    assert differences[0].startswith("r.a: expected 1.0, got nan")
    assert "not canonical JSON" in differences[0]
    assert _record_differences({"a": float("inf")}, {"a": 1.0}, "r") == [
        "r.a: expected inf, got 1.0 (not canonical JSON)"
    ]


def test_record_differences_clips_long_leaf_values():
    long_smiles = "C" * 500
    differences = _record_differences({"s": long_smiles}, {"s": "N"}, "r")
    assert len(differences) == 1
    assert len(differences[0]) < 300
    assert "..." in differences[0]


def test_capped_differences_keeps_the_cap_and_the_exact_count():
    differences = [f"r.leaf{i:03d}" for i in range(MAX_LEAF_DIFFERENCES + 10)]
    capped = _capped_differences(differences, "r")
    assert len(capped) == MAX_LEAF_DIFFERENCES + 1
    assert capped[:MAX_LEAF_DIFFERENCES] == differences[:MAX_LEAF_DIFFERENCES]
    assert capped[-1] == "r: ... (10 more differences)"
    assert _capped_differences(differences[:3], "r") == differences[:3]


# --- the module never imports Meeko -------------------------------------------------------------
def test_importing_the_integration_module_does_not_import_meeko():
    code = "import sys; import rnp.docking.integration; print('meeko' in sys.modules)"
    completed = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=True,
    )
    assert completed.stdout.strip() == "False"
