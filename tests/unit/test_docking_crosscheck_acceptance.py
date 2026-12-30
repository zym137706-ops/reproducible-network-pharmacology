"""M3.3.5 joint acceptance: replay the 28 observed cross-check cells against their literals.

Replays the joint acceptance grid (the seven synthetic samples of ``dock_pdbqt_samples``
under the four allowed ``merge_these_atom_types`` settings of ``dock_mapping_acceptance``)
through ``cross_check_ligand`` and asserts the exact observed constants recorded as literals
in ``dock_crosscheck_acceptance``: the SHA-256 of the canonical JSON of the whole report and
a compact summary of the seven checks, the coordinate comparison and the atom counts. It also
asserts schema validity and self-consistency of the report, the hash binding, the agreement
of the cell PDBQT hash with the ``dock_pdbqt_samples`` and ``dock_rebuild_acceptance``
fixtures, the atom mapping re-derived by the cross-check, the reconstruction seam into the
atom mapping record, determinism and the overall digest of the 28 report digests. The
literals are regression constants of the locked dock environment, not a scientific value:
nothing here claims that a ligand binds, is active or was validated. The module-level
importorskip keeps the whole file out of environments without the optional ``dock`` extra
(the Windows development environment); the locked dock environment (official target, WSL)
runs it.
"""

from __future__ import annotations

import hashlib
import json
import math

import pytest
from dock_crosscheck_acceptance import (
    EXPECTATIONS,
    OVERALL_SHA256,
    CrossCheckCell,
    render_table,
)
from dock_mapping_acceptance import (
    EXPECTATIONS as MAPPING_EXPECTATIONS,
)
from dock_mapping_acceptance import (
    MERGE_SETTINGS,
    build_cell_parts,
)
from dock_pdbqt_samples import SAMPLES, PdbqtSample

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from dock_rebuild_acceptance import (  # noqa: E402
    EXPECTATIONS as REBUILD_EXPECTATIONS,
)

from rnp.config import validate_document  # noqa: E402
from rnp.docking import (  # noqa: E402
    CHECK_NAMES,
    cross_check_ligand,
    cross_check_record_problems,
)

SCHEMA_NAME = "dock_cross_check"
MAPPING_SCHEMA = "dock_atom_mapping"


def cell_id(cell: CrossCheckCell) -> str:
    merge_text = "+".join(cell.merge) if cell.merge else "none"
    return f"{cell.sample_label} merge={merge_text}"


def sample_of(cell: CrossCheckCell) -> PdbqtSample:
    return next(sample for sample in SAMPLES if sample.label == cell.sample_label)


def report_digest(report: dict) -> str:
    payload = json.dumps(
        report, sort_keys=True, separators=(",", ":"), ensure_ascii=False
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _clean(value):
    if isinstance(value, float):
        return 0.0 if value == 0.0 else value
    return value


def observed_summary(report: dict, result) -> dict:
    """The report fields the fixture stores, recomputed from one replay."""
    checks = report["checks"]
    partial = checks["partial_charges_valid"]["evidence"]
    counts = checks["atom_counts_match"]["evidence"]
    aromatic = checks["aromaticity_match"]["evidence"]
    heavy = checks["heavy_atom_graph_match"]["evidence"]
    stereo = checks["stereochemistry_match"]["evidence"]
    coords = report["coordinates"]
    return {
        "report_sha256": report_digest(report),
        "status": report["status"],
        "reason_codes": tuple(report["reason_codes"]),
        "notes": tuple(report["notes"]),
        "check_verdicts": tuple(
            (name, checks[name]["verdict"]) for name in CHECK_NAMES
        ),
        "rebuild_status": report["rebuild"]["status"],
        "rebuild_reason_codes": tuple(report["rebuild"]["reason_codes"]),
        "charge_model": report["charge_model"],
        "ligand_pdbqt_sha256": report["files"]["ligand_pdbqt"]["sha256"],
        "compared_atoms": coords["compared_atoms"],
        "max_deviation_angstrom": _clean(coords["max_deviation_angstrom"]),
        "max_deviation_atoms": (
            coords["max_deviation_atoms"]["pdbqt_atom_index"],
            coords["max_deviation_atoms"]["sdf_atom_index"],
        ),
        "declared_coordinate_tolerance_angstrom": _clean(
            coords["declared_coordinate_tolerance_angstrom"]
        ),
        "min_charge": _clean(partial["min_charge"]),
        "max_charge": _clean(partial["max_charge"]),
        "sum_charge": _clean(partial["sum_charge"]),
        "formal_charge": partial["formal_charge"],
        "net_deviation_from_formal_charge": _clean(
            partial["net_deviation_from_formal_charge"]
        ),
        "model_sum": _clean(partial["model"]["model_sum"]),
        "max_abs_deviation": _clean(partial["model"]["max_abs_deviation"]),
        "deviation_bound": _clean(partial["model"]["deviation_bound"]),
        "source_heavy_atoms": None
        if heavy["source"] is None
        else heavy["source"]["heavy_atoms"],
        "source_heavy_bonds": None
        if heavy["source"] is None
        else heavy["source"]["heavy_bonds"],
        "sdf_heavy_atoms": heavy["sdf"]["heavy_atoms"],
        "sdf_heavy_bonds": heavy["sdf"]["heavy_bonds"],
        "rebuilt_heavy_atoms": heavy["rebuilt"]["heavy_atoms"],
        "rebuilt_heavy_bonds": heavy["rebuilt"]["heavy_bonds"],
        "branch_count": heavy["torsion_tree"]["branch_count"],
        "aromatic_sdf_atoms": aromatic["sdf"]["aromatic_atoms"],
        "aromatic_sdf_bonds": aromatic["sdf"]["aromatic_bonds"],
        "aromatic_rebuilt_atoms": aromatic["rebuilt"]["aromatic_atoms"],
        "aromatic_rebuilt_bonds": aromatic["rebuilt"]["aromatic_bonds"],
        "ad4_aromatic_carbons": len(
            aromatic["ad4_aromatic_carbons"]["atoms_by_sdf_index"]
        ),
        "stereo_source_atoms": () if stereo["source"] is None else tuple(
            tuple(item) for item in stereo["source"]["declared_atoms_by_source_index"]
        ),
        "stereo_source_bonds": () if stereo["source"] is None else tuple(
            tuple(item) for item in stereo["source"]["declared_bonds_by_source_index"]
        ),
        "stereo_sdf_atoms": tuple(
            tuple(item) for item in stereo["sdf"]["perceived_atoms_by_sdf_index"]
        ),
        "stereo_sdf_bonds": tuple(
            tuple(item) for item in stereo["sdf"]["perceived_bonds_by_sdf_index"]
        ),
        "stereo_declared_atoms": tuple(
            tuple(item) for item in stereo["rebuilt"]["declared_atoms_by_sdf_index"]
        ),
        "stereo_declared_bonds": tuple(
            tuple(item) for item in stereo["rebuilt"]["declared_bonds_by_sdf_index"]
        ),
        "stereo_source_undeclared": () if stereo["source_undeclared"] is None else tuple(
            tuple(item) for item in stereo["source_undeclared"]
        ),
        "source_hydrogens": counts["source"]["hydrogens"],
        "record_explicit_hydrogens": counts["record"]["explicit_hydrogen_count"],
        "sdf_atoms": counts["sdf"]["atoms"],
        "sdf_hydrogens": counts["sdf"]["hydrogens"],
        "pdbqt_atoms": counts["pdbqt"]["atoms"],
        "pdbqt_heavy_atoms": counts["pdbqt"]["heavy_atoms"],
        "pdbqt_polar_hydrogens": counts["pdbqt"]["polar_hydrogens"],
        "pdbqt_nonpolar_hydrogens": counts["pdbqt"]["nonpolar_hydrogens"],
        "merged_hydrogens": counts["mapping"]["merged_hydrogens"],
        "unequal_identities": tuple(
            item["name"] for item in counts["identities"] if item["equal"] is False
        ),
        "null_identities": tuple(
            item["name"] for item in counts["identities"] if item["equal"] is None
        ),
        "hydrogen_bookkeeping_mismatches": tuple(
            counts["hydrogen_bookkeeping_mismatches"]
        ),
    }


# --- (a) the 28 cells replay their literals -------------------------------------------------------
@pytest.mark.parametrize("cell", EXPECTATIONS, ids=cell_id)
def test_cell_cross_check_matches_every_observed_literal(cell: CrossCheckCell):
    sample = sample_of(cell)
    protocol, preparation, pdbqt, mapping = build_cell_parts(sample, cell.merge)
    result = cross_check_ligand(protocol, preparation, pdbqt, directory="mappings")
    report = result.record

    validate_document(report, SCHEMA_NAME, "cross-check report")
    assert cross_check_record_problems(report) == []
    assert report_digest(report) == cell.report_sha256
    summary = observed_summary(report, result)
    for key, value in summary.items():
        expected = getattr(cell, key)
        if isinstance(value, float):
            assert math.isclose(value, expected, rel_tol=0.0, abs_tol=0.0), key
        else:
            assert value == expected, key

    counts = report["checks"]["atom_counts_match"]["evidence"]
    if cell.sample_label == "control lactate":
        assert counts["source"] == {"heavy_atoms": 6, "hydrogens": 5}
    else:
        assert counts["source"]["hydrogens"] is None
    assert result.mapping.mapping == mapping.mapping
    assert report["files"] == result.mapping.files
    assert report["files"]["ligand_pdbqt"]["sha256"] == pdbqt.sha256
    assert result.rebuild.sha256 == pdbqt.sha256
    assert result.notes == tuple(report["notes"]) == ()
    assert cell.status == "passed"
    assert cell.reason_codes == ()
    assert cell.check_verdicts == tuple((name, "passed") for name in CHECK_NAMES)
    assert cell.rebuild_status == "rebuilt"
    assert cell.rebuild_reason_codes == ()
    assert cell.unequal_identities == ()
    assert cell.hydrogen_bookkeeping_mismatches == ()
    assert report["coordinates"]["verdict"] == "passed"
    assert report["coordinates"]["max_deviation_angstrom"] <= (
        report["coordinates"]["declared_coordinate_tolerance_angstrom"]
    )
    prepared = result.mapping.record_with(result.reconstruction())
    validate_document(prepared, MAPPING_SCHEMA, "atom mapping record")
    assert prepared["status"] == "prepared"
    assert prepared["reason_codes"] == []
    assert prepared["reconstruction"]["max_coordinate_deviation_angstrom"] == (
        report["coordinates"]["max_deviation_angstrom"]
    )


# --- (b) fixture completeness and cross-fixture agreement ----------------------------------------
def test_fixture_completeness_and_order():
    assert len(EXPECTATIONS) == 28
    expected = [
        (sample.label, merge) for sample in SAMPLES for merge in MERGE_SETTINGS
    ]
    assert [(cell.sample_label, cell.merge) for cell in EXPECTATIONS] == expected
    for cell in EXPECTATIONS:
        assert cell.status == "passed"
        assert cell.reason_codes == ()
        assert cell.notes == ()
        assert cell.check_verdicts == tuple((name, "passed") for name in CHECK_NAMES)
        assert cell.rebuild_status == "rebuilt"
        assert cell.rebuild_reason_codes == ()
        assert cell.charge_model == "gasteiger"
        assert cell.unequal_identities == ()
        assert cell.hydrogen_bookkeeping_mismatches == ()
        assert cell.stereo_source_undeclared == () or cell.stereo_source_undeclared
    assert render_table()[0].startswith("| sample | merge | status |")
    assert len(render_table()) == 29


def test_overall_digest_matches_the_literals():
    payload = json.dumps(
        [cell.report_sha256 for cell in EXPECTATIONS]
    ).encode("utf-8")
    assert hashlib.sha256(payload).hexdigest() == OVERALL_SHA256


def test_pdbqt_hashes_agree_with_the_samples_and_the_other_fixtures():
    rebuild_hashes = {
        (cell.sample_label, cell.merge): cell.pdbqt_sha256
        for cell in REBUILD_EXPECTATIONS
    }
    mapping_hashes = {
        (cell.sample_label, cell.merge): cell.pdbqt_sha256
        for cell in MAPPING_EXPECTATIONS
    }
    for cell in EXPECTATIONS:
        key = (cell.sample_label, cell.merge)
        assert cell.ligand_pdbqt_sha256 == rebuild_hashes[key]
        assert cell.ligand_pdbqt_sha256 == mapping_hashes[key]
        if cell.merge == ("H",):
            assert cell.ligand_pdbqt_sha256 == sample_of(cell).expected_sha256


def test_lactate_rows_carry_the_control_source_and_registered_rows_do_not():
    for cell in EXPECTATIONS:
        if cell.sample_label == "control lactate":
            # The frozen control has no registered source graph (null heavy-graph source);
            # its component heavy and hydrogen counts are the source atom counts.
            assert cell.source_heavy_atoms is None
            assert cell.source_heavy_bonds is None
            assert cell.source_hydrogens == 5
            assert cell.null_identities == ()
            assert cell.stereo_source_atoms == ()
            assert cell.stereo_source_bonds == ()
            assert cell.stereo_sdf_atoms == ((1, "S"),)
        else:
            assert cell.source_heavy_atoms is not None
            assert cell.source_hydrogens is None
            assert cell.null_identities == ("source_hydrogens",)
    assert any(
        cell.stereo_sdf_atoms == ((1, "S"),)
        for cell in EXPECTATIONS
        if cell.sample_label == "fluoroethanol"
    )
    assert any(
        cell.stereo_sdf_bonds == ((1, 2, "STEREOE"),)
        for cell in EXPECTATIONS
        if cell.sample_label == "butene"
    )
    assert all(
        cell.aromatic_sdf_atoms == 6 and cell.ad4_aromatic_carbons == 6
        for cell in EXPECTATIONS
        if cell.sample_label == "phenol"
    )


# --- (c) determinism -----------------------------------------------------------------------------
def test_replayed_cells_are_deterministic():
    for cell in (EXPECTATIONS[0], EXPECTATIONS[8], EXPECTATIONS[14], EXPECTATIONS[24]):
        sample = sample_of(cell)
        protocol, preparation, pdbqt, _mapping = build_cell_parts(sample, cell.merge)
        first = cross_check_ligand(protocol, preparation, pdbqt, directory="mappings")
        second = cross_check_ligand(protocol, preparation, pdbqt, directory="mappings")
        assert first.record == second.record
        assert report_digest(first.record) == cell.report_sha256
        assert first.mapping.mapping == second.mapping.mapping
        assert first.rebuild.record == second.rebuild.record
