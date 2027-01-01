"""M3.3.6 link checks over the seven-record evidence chain (Meeko, WSL).

Real cells of ``dock_mapping_acceptance`` provide the ligand, atom-mapping, rebuild and
cross-check records: a ``passed`` package from ``cross_check_ligand`` and real ``failed`` /
``not_evaluable`` packages from ``_compare_parties`` over legally mutated rebuild results
(never a fabricated ``insufficient_information`` report that ``rebuild_record_problems``
would reject). Each tamper test breaks exactly one cross-record link and asserts that
``check_links`` names the broken field. Everything is a synthetic engineering fixture; no
claim about binding, efficacy or validation follows. The module-level importorskip keeps the
file out of environments without the optional ``dock`` extra (Windows); WSL runs it.
"""

from __future__ import annotations

import copy
import hashlib
from types import SimpleNamespace
from typing import Any

import pytest
from dock_mapping_acceptance import build_cell_parts
from dock_pdbqt_samples import SAMPLES

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from rnp.config import validate_document  # noqa: E402
from rnp.docking import (  # noqa: E402
    RECORD_SCHEMAS,
    check_links,
    cross_check_ligand,
    cross_check_record_problems,
)
from rnp.docking.crosscheck import _compare_parties  # noqa: E402
from rnp.docking.links import LINK_RECORD_SCHEMAS  # noqa: E402
from rnp.docking.rebuild import (  # noqa: E402
    rebuild_ligand_from_pdbqt,
    rebuild_record_problems,
)
from rnp.errors import InputError  # noqa: E402

SAMPLES_BY_LABEL = {sample.label: sample for sample in SAMPLES}
SAMPLE_LABEL = "ethanol"
MERGE = ("H",)


def _details(protocol: Any, records: Any) -> list[str]:
    with pytest.raises(InputError) as caught:
        check_links(protocol, records)
    return list(caught.value.details)


def _rendered(protocol: Any, records: Any) -> str:
    details = _details(protocol, records)
    return "\n".join(details)


def _reconstruction_of(report: dict[str, Any]) -> dict[str, Any]:
    """Derive the nine-key comparison exactly as ``CrossCheck.reconstruction`` does."""
    checks = report["checks"]
    coordinates = report["coordinates"]
    return {
        "heavy_atom_graph_match": checks["heavy_atom_graph_match"]["verdict"] == "passed",
        "bond_orders_match": checks["bond_orders_match"]["verdict"] == "passed",
        "aromaticity_match": checks["aromaticity_match"]["verdict"] == "passed",
        "formal_charges_match": checks["formal_charges_match"]["verdict"] == "passed",
        "partial_charges_valid": checks["partial_charges_valid"]["verdict"] == "passed",
        "stereo_match": checks["stereochemistry_match"]["verdict"] == "passed",
        "atom_counts_match": checks["atom_counts_match"]["verdict"] == "passed",
        "max_coordinate_deviation_angstrom": coordinates["max_deviation_angstrom"],
        "declared_coordinate_tolerance_angstrom": coordinates[
            "declared_coordinate_tolerance_angstrom"
        ],
    }


def _blocked_mapping(mapping: Any, report: dict[str, Any]) -> dict[str, Any]:
    """Return the blocked atom-mapping record the cross-check evidence dictates."""
    codes = sorted(set(report["reason_codes"]))
    return mapping.blocked_record(_reconstruction_of(report), codes)


def _blocked_ligand(preparation: Any, report: dict[str, Any]) -> dict[str, Any]:
    """Return the blocked ligand record carrying the cross-check reason codes."""
    record = preparation.with_pdbqt(report["files"]["ligand_pdbqt"])
    record["status"] = "blocked"
    record["reason_codes"] = sorted(set(report["reason_codes"]))
    validate_document(record, "dock_ligand_preparation", "blocked ligand record")
    return record


def build_passed_package():
    """Return ``(protocol, preparation, pdbqt, mapping, cc, records)`` all ``passed``."""
    protocol, preparation, pdbqt, mapping = build_cell_parts(
        SAMPLES_BY_LABEL[SAMPLE_LABEL], MERGE
    )
    cc = cross_check_ligand(protocol, preparation, pdbqt, directory="mappings")
    assert cc.record["status"] == "passed"
    assert cross_check_record_problems(cc.record) == []
    ligand_record = preparation.with_pdbqt(cc.record["files"]["ligand_pdbqt"])
    mapping_record = mapping.record_with(cc.reconstruction())
    rebuild_record = rebuild_ligand_from_pdbqt(pdbqt.pdbqt).record
    assert rebuild_record_problems(rebuild_record) == []
    records = {
        "dock_ligand_preparation": [ligand_record],
        "dock_atom_mapping": [mapping_record],
        "dock_pdbqt_rebuild": [rebuild_record],
        "dock_cross_check": [cc.record],
    }
    return protocol, preparation, pdbqt, mapping, cc, records


def build_failed_package(*, keep_structure: bool, codes: tuple[str, ...]):
    """Return a real ``failed`` package built from a legally mutated rebuild result.

    The rebuild record keeps only evidence the rebuild schema allows a ``failed`` report to
    carry (``molecule`` is always ``None``), so ``rebuild_record_problems`` stays empty and
    ``_compare_parties`` produces a genuine ``failed`` cross-check report.
    """
    protocol, preparation, pdbqt, mapping = build_cell_parts(
        SAMPLES_BY_LABEL[SAMPLE_LABEL], MERGE
    )
    true_rebuild = rebuild_ligand_from_pdbqt(pdbqt.pdbqt)
    record = copy.deepcopy(true_rebuild.record)
    if not keep_structure:
        record["structure"] = None
    record["molecule"] = None
    record["status"] = "failed"
    record["reason_codes"] = list(codes)
    assert rebuild_record_problems(record) == []
    stand = SimpleNamespace(
        status="failed", reason_codes=tuple(codes), record=record, molecule=None
    )
    report = _compare_parties(protocol, preparation, mapping, stand)
    assert report["status"] == "failed"
    assert cross_check_record_problems(report) == []
    records = {
        "dock_ligand_preparation": [_blocked_ligand(preparation, report)],
        "dock_atom_mapping": [_blocked_mapping(mapping, report)],
        "dock_pdbqt_rebuild": [record],
        "dock_cross_check": [report],
    }
    return protocol, preparation, pdbqt, mapping, report, records


def build_not_evaluable_package():
    """Return a real ``not_evaluable`` package from a REMARK-less PDBQT rebuild.

    The bare ``REMARK SMILES`` header line is removed from the written PDBQT (the
    ``REMARK SMILES IDX`` pairs are kept), so the independent rebuild honestly reports
    ``insufficient_information``. Its report is relabelled with the real PDBQT digest only
    so the package is link-consistent for ``check_links``, which never reads bytes;
    ``replay_ligand_integration`` recomputes the digest from the original bytes and would
    refuse such a relabel. That trick is usable in a synthetic test package only.
    """
    protocol, preparation, pdbqt, mapping = build_cell_parts(
        SAMPLES_BY_LABEL[SAMPLE_LABEL], MERGE
    )
    # Drop the whole ``REMARK SMILES <smiles>`` line (the value line); the ``REMARK SMILES
    # IDX`` pair line starts with the same prefix and must survive untouched.
    lines = [
        line
        for line in pdbqt.pdbqt.split(b"\n")
        if not (
            line.rstrip(b"\r").startswith(b"REMARK SMILES")
            and not line.rstrip(b"\r").startswith(b"REMARK SMILES IDX")
        )
    ]
    data = b"\n".join(lines)
    insufficient = rebuild_ligand_from_pdbqt(data)
    assert insufficient.status == "insufficient_information"
    assert rebuild_record_problems(insufficient.record) == []
    record = copy.deepcopy(insufficient.record)
    record["pdbqt_sha256"] = hashlib.sha256(pdbqt.pdbqt).hexdigest()
    stand = SimpleNamespace(
        status="insufficient_information",
        reason_codes=insufficient.reason_codes,
        record=record,
        molecule=None,
    )
    report = _compare_parties(protocol, preparation, mapping, stand)
    assert report["status"] == "not_evaluable"
    assert report["reason_codes"] == ["missing_pdbqt_remark"]
    assert cross_check_record_problems(report) == []
    records = {
        "dock_ligand_preparation": [_blocked_ligand(preparation, report)],
        "dock_atom_mapping": [_blocked_mapping(mapping, report)],
        "dock_pdbqt_rebuild": [record],
        "dock_cross_check": [report],
    }
    return protocol, preparation, pdbqt, mapping, report, records


# --- the positive packages ----------------------------------------------------------------------


def test_link_record_schemas_extend_the_five_preparation_kinds():
    assert LINK_RECORD_SCHEMAS[:7] == RECORD_SCHEMAS + ("dock_pdbqt_rebuild", "dock_cross_check")
    assert len(LINK_RECORD_SCHEMAS) == 14
    assert len(set(LINK_RECORD_SCHEMAS)) == 14


def test_passed_seven_record_package_is_linked():
    protocol, _preparation, _pdbqt, mapping, cc, records = build_passed_package()
    before = copy.deepcopy(records)
    check_links(protocol, records)
    assert records == before
    ligand = records["dock_ligand_preparation"][0]
    assert ligand["status"] == "prepared"
    assert mapping.record is None
    assert cc.record["reason_codes"] == []
    assert records["dock_pdbqt_rebuild"][0]["status"] == "rebuilt"


def test_failed_package_without_structure_is_linked():
    protocol, _preparation, _pdbqt, mapping, report, records = build_failed_package(
        keep_structure=False, codes=("pdbqt_reconstruction_mismatch",)
    )
    check_links(protocol, records)
    ligand = records["dock_ligand_preparation"][0]
    blocked = records["dock_atom_mapping"][0]
    assert ligand["status"] == "blocked"
    assert blocked["status"] == "blocked"
    assert blocked["reason_codes"] == sorted(set(report["reason_codes"]))
    assert blocked["reconstruction"]["max_coordinate_deviation_angstrom"] is None
    assert blocked["reconstruction"]["heavy_atom_graph_match"] is False
    assert blocked["pdbqt_remarks"] is not None


def test_failed_package_with_structure_is_linked():
    protocol, _preparation, _pdbqt, mapping, report, records = build_failed_package(
        keep_structure=True, codes=("stereo_conflict",)
    )
    check_links(protocol, records)
    blocked = records["dock_atom_mapping"][0]
    assert blocked["status"] == "blocked"
    assert blocked["reason_codes"] == sorted(set(report["reason_codes"]))
    assert blocked["reconstruction"]["partial_charges_valid"] is True
    assert blocked["reconstruction"]["stereo_match"] is False
    assert blocked["reconstruction"]["max_coordinate_deviation_angstrom"] is not None


def test_not_evaluable_package_is_linked():
    protocol, _preparation, _pdbqt, mapping, report, records = build_not_evaluable_package()
    check_links(protocol, records)
    ligand = records["dock_ligand_preparation"][0]
    blocked = records["dock_atom_mapping"][0]
    assert ligand["status"] == "blocked"
    assert ligand["reason_codes"] == ["missing_pdbqt_remark"]
    assert blocked["status"] == "blocked"
    assert blocked["reason_codes"] == ["missing_pdbqt_remark"]
    assert blocked["pdbqt_remarks"] is None


# --- pairing refusals ---------------------------------------------------------------------------


def test_unpaired_cross_check_is_refused():
    protocol, *_rest, records = build_passed_package()
    del records["dock_pdbqt_rebuild"]
    assert any(
        "no dock_pdbqt_rebuild report" in detail
        for detail in _details(protocol, records)
    )


def test_cross_check_without_mapping_record_is_refused():
    protocol, *_rest, records = build_passed_package()
    del records["dock_atom_mapping"]
    assert any(
        "exactly one atom mapping record; found 0" in detail
        for detail in _details(protocol, records)
    )


def test_unknown_record_kind_is_still_refused():
    protocol, *_rest, _records = build_passed_package()
    rendered = _rendered(protocol, {"bogus_kind": []})
    assert "bogus_kind" in rendered


# --- tampered cross-check records ---------------------------------------------------------------


def test_tampered_cross_check_pdbqt_path_is_refused():
    protocol, *_rest, records = build_passed_package()
    records["dock_cross_check"][0]["files"]["ligand_pdbqt"]["path"] = "mappings/OTHER.pdbqt"
    assert any(
        "files.ligand_pdbqt" in detail for detail in _details(protocol, records)
    )


def test_tampered_cross_check_pdbqt_sha256_is_refused():
    protocol, *_rest, records = build_passed_package()
    records["dock_cross_check"][0]["files"]["ligand_pdbqt"]["sha256"] = "0" * 64
    assert any(
        "files.ligand_pdbqt" in detail for detail in _details(protocol, records)
    )


def test_tampered_cross_check_protocol_id_is_refused():
    protocol, *_rest, records = build_passed_package()
    records["dock_cross_check"][0]["protocol_id"] = "PROT-" + "0" * 64
    assert any("protocol_id" in detail for detail in _details(protocol, records))


def test_cross_check_charge_model_mismatch_is_refused():
    protocol, *_rest, records = build_passed_package()
    records["dock_cross_check"][0]["charge_model"] = "zero"
    rendered = _rendered(protocol, records)
    assert "charge_model" in rendered


def test_cross_check_tolerance_mismatch_is_refused():
    protocol, *_rest, records = build_passed_package()
    records["dock_cross_check"][0]["coordinates"][
        "declared_coordinate_tolerance_angstrom"
    ] = 0.5
    assert any(
        "coordinates.declared_coordinate_tolerance_angstrom" in detail
        for detail in _details(protocol, records)
    )


def test_corrupt_cross_check_evidence_is_refused():
    protocol, *_rest, records = build_passed_package()
    records["dock_cross_check"][0]["notes"] = ["zz", "aa"]
    assert any(
        detail.startswith("cross_check[") and "notes: expected sorted unique strings" in detail
        for detail in _details(protocol, records)
    )


def test_compared_atoms_mismatch_is_refused():
    protocol, _preparation, _pdbqt, mapping, _cc, records = build_passed_package()
    assert mapping.counts["pdbqt_atoms"] > 1
    records["dock_cross_check"][0]["coordinates"]["compared_atoms"] = 1
    assert any(
        "compared_atoms" in detail for detail in _details(protocol, records)
    )


# --- tampered atom-mapping records --------------------------------------------------------------


def test_reconstruction_disagreeing_with_verdicts_is_refused():
    protocol, *_rest, records = build_failed_package(
        keep_structure=False, codes=("pdbqt_reconstruction_mismatch",)
    )
    records["dock_atom_mapping"][0]["reconstruction"]["heavy_atom_graph_match"] = True
    assert any(
        "reconstruction.heavy_atom_graph_match" in detail
        for detail in _details(protocol, records)
    )


def test_blocked_mapping_with_passed_cross_check_is_refused():
    protocol, *_rest, records = build_passed_package()
    mapping_record = records["dock_atom_mapping"][0]
    mapping_record["status"] = "blocked"
    mapping_record["reason_codes"] = ["preparation_failed"]
    validate_document(mapping_record, "dock_atom_mapping", "tampered mapping record")
    assert any(
        "atom mapping status" in detail for detail in _details(protocol, records)
    )


def test_prepared_mapping_with_failed_cross_check_is_refused():
    protocol, preparation, _pdbqt, mapping, report, records = build_failed_package(
        keep_structure=True, codes=("stereo_conflict",)
    )
    mapping_record = records["dock_atom_mapping"][0]
    reconstruction = mapping_record["reconstruction"]
    for field, value in _reconstruction_of(report).items():
        if type(value) is bool:
            reconstruction[field] = True
        else:
            reconstruction[field] = value
    mapping_record["status"] = "prepared"
    mapping_record["reason_codes"] = []
    validate_document(mapping_record, "dock_atom_mapping", "tampered mapping record")
    details = _details(protocol, records)
    assert any("atom mapping status" in detail for detail in details)
    assert any("reconstruction.heavy_atom_graph_match" in detail for detail in details)


def test_blocked_ligand_status_missing_with_failed_cross_check_is_refused():
    protocol, preparation, _pdbqt, _mapping, report, records = build_failed_package(
        keep_structure=False, codes=("pdbqt_reconstruction_mismatch",)
    )
    ligand_record = preparation.with_pdbqt(report["files"]["ligand_pdbqt"])
    records["dock_ligand_preparation"][0] = ligand_record
    details = _details(protocol, records)
    assert any("ligand preparation status" in detail for detail in details)
    assert any("ligand preparation reason_codes" in detail for detail in details)


def test_missing_reason_code_propagation_is_refused():
    protocol, *_rest, records = build_failed_package(
        keep_structure=True, codes=("stereo_conflict",)
    )
    codes = records["dock_atom_mapping"][0]["reason_codes"]
    assert len(codes) >= 3
    records["dock_atom_mapping"][0]["reason_codes"] = [
        code for code in codes if code != "aromaticity_conflict"
    ]
    assert any(
        "atom mapping reason_codes" in detail and "aromaticity_conflict" in detail
        for detail in _details(protocol, records)
    )


def test_mapping_atom_counts_mismatch_is_refused():
    protocol, *_rest, records = build_failed_package(
        keep_structure=False, codes=("pdbqt_reconstruction_mismatch",)
    )
    records["dock_atom_mapping"][0]["atom_counts"]["pdbqt_atoms"] += 1
    assert any(
        "atom_counts.pdbqt_atoms" in detail for detail in _details(protocol, records)
    )


# --- tampered rebuild records -------------------------------------------------------------------


def test_rebuild_toolkit_version_mismatch_is_refused():
    protocol, *_rest, records = build_passed_package()
    records["dock_pdbqt_rebuild"][0]["toolkit_version"] = "9.9.9"
    assert any(
        "toolkit_version" in detail for detail in _details(protocol, records)
    )


def test_rebuild_summary_status_mismatch_is_refused():
    protocol, _preparation, pdbqt, _mapping, _report, records = build_failed_package(
        keep_structure=True, codes=("stereo_conflict",)
    )
    # The cross-check summary declares a failed rebuild, but the supplied rebuild record is
    # the true ``rebuilt`` report of the same PDBQT bytes: both are internally consistent,
    # only the pairing disagrees.
    records["dock_pdbqt_rebuild"] = [rebuild_ligand_from_pdbqt(pdbqt.pdbqt).record]
    assert any("rebuild.status" in detail for detail in _details(protocol, records))
    assert any("rebuild.molecule_present" in detail for detail in _details(protocol, records))


def test_corrupt_rebuild_evidence_is_refused():
    protocol, *_rest, records = build_passed_package()
    records["dock_pdbqt_rebuild"][0]["structure"]["atom_count"] += 1
    assert any(
        detail.startswith("pdbqt_rebuild[") and "structure.atom_count" in detail
        for detail in _details(protocol, records)
    )


# --- AtomMapping.blocked_record -----------------------------------------------------------------


def test_blocked_record_accepts_false_booleans_and_null_deviation():
    _protocol, _preparation, _pdbqt, mapping, report, _records = build_failed_package(
        keep_structure=False, codes=("pdbqt_reconstruction_mismatch",)
    )
    reconstruction = _reconstruction_of(report)
    record = mapping.blocked_record(
        reconstruction, ("stereo_conflict", "coordinate_mismatch", "stereo_conflict")
    )
    validate_document(record, "dock_atom_mapping", "blocked mapping record")
    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["coordinate_mismatch", "stereo_conflict"]
    assert record["reconstruction"]["max_coordinate_deviation_angstrom"] is None
    assert record["reconstruction"]["heavy_atom_graph_match"] is False
    assert record["pdbqt_remarks"] is not None
    assert record["atom_counts"] == dict(mapping.counts)


def test_blocked_record_accepts_partial_truth_and_over_tolerance_deviation():
    _protocol, _preparation, _pdbqt, mapping, _cc, _records = build_passed_package()
    tolerance = mapping.coordinate_tolerance_angstrom
    reconstruction = {
        "heavy_atom_graph_match": True,
        "bond_orders_match": True,
        "aromaticity_match": True,
        "formal_charges_match": True,
        "partial_charges_valid": False,
        "stereo_match": False,
        "atom_counts_match": True,
        "max_coordinate_deviation_angstrom": 10 * tolerance,
        "declared_coordinate_tolerance_angstrom": tolerance,
    }
    record = mapping.blocked_record(reconstruction, ["partial_charge_invalid"])
    validate_document(record, "dock_atom_mapping", "blocked mapping record")
    assert record["reconstruction"]["max_coordinate_deviation_angstrom"] == 10 * tolerance


def test_blocked_record_accepts_null_reconstruction_and_int_deviation():
    _protocol, _preparation, _pdbqt, mapping, _cc, _records = build_passed_package()
    record = mapping.blocked_record(None, ["preparation_failed"])
    validate_document(record, "dock_atom_mapping", "blocked mapping record")
    assert record["reconstruction"] is None
    reconstruction = {
        "heavy_atom_graph_match": False,
        "bond_orders_match": False,
        "aromaticity_match": False,
        "formal_charges_match": False,
        "partial_charges_valid": False,
        "stereo_match": False,
        "atom_counts_match": False,
        "max_coordinate_deviation_angstrom": 0,
        "declared_coordinate_tolerance_angstrom": None,
    }
    record = mapping.blocked_record(reconstruction, ["preparation_failed"])
    validate_document(record, "dock_atom_mapping", "blocked mapping record")


def test_blocked_record_without_remark_facts_records_null_remarks():
    _protocol, _preparation, _pdbqt, mapping, _cc, _records = build_passed_package()
    record = mapping.blocked_record(None, ["missing_pdbqt_remark"])
    validate_document(record, "dock_atom_mapping", "blocked mapping record")
    assert record["pdbqt_remarks"] is None


@pytest.mark.parametrize(
    "codes",
    [
        [],
        "stereo_conflict",
        b"stereo_conflict",
        ["not_a_code"],
        ["stereo_conflict", 5],
    ],
    ids=["empty", "bare-str", "bare-bytes", "unknown-code", "non-text-entry"],
)
def test_blocked_record_rejects_bad_reason_codes(codes):
    _protocol, _preparation, _pdbqt, mapping, _cc, _records = build_passed_package()
    with pytest.raises(InputError) as caught:
        mapping.blocked_record(None, codes)
    assert any("reason_codes" in detail for detail in caught.value.details)


@pytest.mark.parametrize(
    "mutate, expected_fragment",
    [
        (lambda r: r.pop("stereo_match"), "missing key(s)"),
        (lambda r: r.update(extra_key=True), "unknown key(s)"),
        (lambda r: r.update(stereo_match=None), "is not a boolean"),
        (lambda r: r.update(stereo_match=1), "is not a boolean"),
        (lambda r: r.update(stereo_match=0), "is not a boolean"),
        (lambda r: r.update(max_coordinate_deviation_angstrom=-1.0), "negative"),
        (
            lambda r: r.update(max_coordinate_deviation_angstrom="0.1"),
            "max_coordinate_deviation_angstrom",
        ),
        (lambda r: r.update(declared_coordinate_tolerance_angstrom=0.0), "greater than zero"),
        (
            lambda r: r.update(declared_coordinate_tolerance_angstrom=0.5),
            "does not match protocol",
        ),
    ],
    ids=[
        "missing-key",
        "unknown-key",
        "boolean-none",
        "boolean-one",
        "boolean-zero",
        "negative-deviation",
        "textual-deviation",
        "zero-tolerance",
        "protocol-tolerance-mismatch",
    ],
)
def test_blocked_record_rejects_bad_reconstruction(mutate, expected_fragment):
    _protocol, _preparation, _pdbqt, mapping, _cc, _records = build_passed_package()
    reconstruction = {
        "heavy_atom_graph_match": True,
        "bond_orders_match": True,
        "aromaticity_match": True,
        "formal_charges_match": True,
        "partial_charges_valid": True,
        "stereo_match": True,
        "atom_counts_match": True,
        "max_coordinate_deviation_angstrom": 0.001,
        "declared_coordinate_tolerance_angstrom": mapping.coordinate_tolerance_angstrom,
    }
    mutate(reconstruction)
    with pytest.raises(InputError) as caught:
        mapping.blocked_record(reconstruction, ["preparation_failed"])
    assert any(expected_fragment in detail for detail in caught.value.details)


@pytest.mark.parametrize(
    "reconstruction", [[], "reconstruction", 3], ids=["list", "str", "int"]
)
def test_blocked_record_rejects_non_mapping_reconstruction(reconstruction):
    _protocol, _preparation, _pdbqt, mapping, _cc, _records = build_passed_package()
    with pytest.raises(InputError):
        mapping.blocked_record(reconstruction, ["preparation_failed"])


def test_blocked_record_does_not_modify_its_inputs():
    _protocol, _preparation, _pdbqt, mapping, _cc, _records = build_passed_package()
    reconstruction = {
        "heavy_atom_graph_match": False,
        "bond_orders_match": True,
        "aromaticity_match": False,
        "formal_charges_match": True,
        "partial_charges_valid": False,
        "stereo_match": True,
        "atom_counts_match": False,
        "max_coordinate_deviation_angstrom": None,
        "declared_coordinate_tolerance_angstrom": mapping.coordinate_tolerance_angstrom,
    }
    before = copy.deepcopy(reconstruction)
    codes = ["stereo_conflict", "coordinate_mismatch"]
    record = mapping.blocked_record(reconstruction, codes)
    assert reconstruction == before
    assert codes == ["stereo_conflict", "coordinate_mismatch"]
    assert record["reconstruction"] == before
    assert record["reconstruction"] is not reconstruction
