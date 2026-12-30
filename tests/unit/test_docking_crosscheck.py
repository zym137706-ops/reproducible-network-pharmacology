"""M3.3.5 seven-item cross-check on real written PDBQT cells (Meeko, WSL).

Replays the synthetic fixtures of the locked dock environment through
``rnp.docking.cross_check_ligand``: the four merge settings of the ethanol sample, the frozen
control lactate, the binding refusal of a tampered record, a real-data negative mutation of the
independent rebuild, the reconstruction seam into the atom mapping record, independence from
Meeko at import time and determinism.  Nothing here is a scientific claim: a passed report means
the written PDBQT represents the prepared SDF molecule as far as the seven checks see it.  The
module-level importorskip keeps the file out of environments without the optional ``dock`` extra
(the Windows development environment); the locked dock environment (official target, WSL) runs it.
"""

from __future__ import annotations

import copy
import dataclasses
import subprocess
import sys
from types import SimpleNamespace

import pytest
from dock_mapping_acceptance import MERGE_SETTINGS, build_cell_parts
from dock_pdbqt_samples import SAMPLES

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from rnp.config import validate_document  # noqa: E402
from rnp.docking import (  # noqa: E402
    CHECK_NAMES,
    cross_check_ligand,
    cross_check_record_problems,
)
from rnp.docking.crosscheck import _compare_parties, evaluate_cross_check  # noqa: E402
from rnp.docking.rebuild import rebuild_ligand_from_pdbqt  # noqa: E402
from rnp.errors import InputError  # noqa: E402

ETHANOL = SAMPLES[0]
CONTROL_LACTATE = SAMPLES[6]


def _merge_text(merge: tuple[str, ...]) -> str:
    return "+".join(merge) if merge else "none"


def _check_cell(sample, merge):
    protocol, preparation, pdbqt, mapping = build_cell_parts(sample, merge)
    result = cross_check_ligand(protocol, preparation, pdbqt, directory="mappings")
    report = result.record
    validate_document(report, "dock_cross_check", "cross-check report")
    assert cross_check_record_problems(report) == []
    assert report["status"] == "passed"
    assert report["reason_codes"] == []
    assert report["notes"] == []
    assert {name: report["checks"][name]["verdict"] for name in CHECK_NAMES} == {
        name: "passed" for name in CHECK_NAMES
    }
    assert report["coordinates"]["verdict"] == "passed"
    assert report["coordinates"]["compared_atoms"] == pdbqt.atom_counts["pdbqt_atoms"]
    assert report["rebuild"]["status"] == "rebuilt"
    assert report["rebuild"]["reason_codes"] == []
    assert report["rebuild"]["pdbqt_sha256"] == pdbqt.sha256
    assert result.rebuild.sha256 == pdbqt.sha256
    assert result.mapping.mapping == mapping.mapping
    assert report["files"] == result.mapping.files
    assert report["files"]["ligand_pdbqt"]["sha256"] == pdbqt.sha256
    return protocol, preparation, pdbqt, mapping, result


@pytest.mark.parametrize("merge", MERGE_SETTINGS, ids=_merge_text)
def test_ethanol_cells_pass_every_check_and_the_reconstruction_seam(merge: tuple[str, ...]):
    protocol, preparation, pdbqt, mapping, result = _check_cell(ETHANOL, merge)
    reconstruction = result.reconstruction()
    assert set(reconstruction) == {
        "heavy_atom_graph_match",
        "bond_orders_match",
        "aromaticity_match",
        "formal_charges_match",
        "partial_charges_valid",
        "stereo_match",
        "atom_counts_match",
        "max_coordinate_deviation_angstrom",
        "declared_coordinate_tolerance_angstrom",
    }
    assert all(
        value is True
        for key, value in reconstruction.items()
        if key
        not in (
            "max_coordinate_deviation_angstrom",
            "declared_coordinate_tolerance_angstrom",
        )
    )
    assert reconstruction["max_coordinate_deviation_angstrom"] == (
        result.record["coordinates"]["max_deviation_angstrom"]
    )
    assert reconstruction["declared_coordinate_tolerance_angstrom"] == (
        mapping.coordinate_tolerance_angstrom
    )
    prepared = mapping.record_with(reconstruction)
    validate_document(prepared, "dock_atom_mapping", "atom mapping record")
    assert prepared["status"] == "prepared"
    assert prepared["reason_codes"] == []
    assert prepared["reconstruction"]["max_coordinate_deviation_angstrom"] == (
        result.record["coordinates"]["max_deviation_angstrom"]
    )
    evidence = result.record["checks"]["atom_counts_match"]["evidence"]
    assert evidence["hydrogen_bookkeeping_mismatches"] == []
    assert all(entry["equal"] is not False for entry in evidence["identities"])


def test_frozen_control_lactate_passes_with_its_source_evidence_null():
    protocol, preparation, pdbqt, mapping, result = _check_cell(CONTROL_LACTATE, ("H",))
    report = result.record
    assert report["ligand_source"]["kind"] == "frozen_control"
    heavy = report["checks"]["heavy_atom_graph_match"]["evidence"]
    assert heavy["source"] is None
    assert heavy["rebuilt"] is not None
    stereo = report["checks"]["stereochemistry_match"]["evidence"]
    assert stereo["source"] is None
    assert stereo["source_undeclared"] is None
    assert stereo["rebuilt"]["perceived_atoms_by_sdf_index"] == [[1, "S"]]
    charges = report["checks"]["formal_charges_match"]["evidence"]
    assert charges["source"] == {
        "net_charge": -1,
        "charged_atoms_by_source_index": None,
    }
    assert charges["sdf"]["net_charge"] == -1
    assert charges["record"]["net_charge"] == -1
    counts = report["checks"]["atom_counts_match"]["evidence"]
    assert counts["source"] == {"heavy_atoms": 6, "hydrogens": 5}
    assert counts["sdf"] == {"atoms": 11, "heavy_atoms": 6, "hydrogens": 5}
    assert counts["mapping"]["source_heavy_atoms"] == 6


def test_evaluate_agrees_with_cross_check_ligand_on_the_same_parties():
    protocol, preparation, pdbqt, mapping, result = _check_cell(ETHANOL, ("H",))
    rebuild = rebuild_ligand_from_pdbqt(pdbqt.pdbqt)
    assert evaluate_cross_check(protocol, preparation, mapping, rebuild) == result.record
    again = cross_check_ligand(protocol, preparation, pdbqt, directory="mappings")
    assert again.record == result.record
    assert again.mapping.mapping == result.mapping.mapping
    assert again.rebuild.record == result.rebuild.record


@pytest.mark.parametrize(
    ("path", "bad"),
    [
        (("status",), "failed"),
        (("reason_codes",), ["stereo_conflict"]),
        (("molecule", "smiles"), "N"),
        (("molecule", "smiles_idx"), []),
        (("molecule", "h_parent"), [[1, 4]]),
        (("structure", "atoms", 0, "x"), 10**5000),
    ],
    ids=["status", "reasons", "smiles", "indices", "hydrogen", "overflow"],
)
def test_public_comparison_rejects_inconsistent_rebuild(path, bad):
    protocol, prep, pdbqt, mapping = build_cell_parts(ETHANOL, ("H",))
    rebuilt = rebuild_ligand_from_pdbqt(pdbqt.pdbqt)
    target = rebuilt.record
    for key in path[:-1]:
        target = target[key]
    target[path[-1]] = bad
    with pytest.raises(InputError, match="inconsistent independent rebuild"):
        evaluate_cross_check(protocol, prep, mapping, rebuilt)


@pytest.mark.parametrize("field", ["status", "reason_codes", "sha256"])
def test_public_comparison_rejects_drift_in_rebuild_envelope(field):
    protocol, prep, pdbqt, mapping = build_cell_parts(ETHANOL, ("H",))
    rebuilt = rebuild_ligand_from_pdbqt(pdbqt.pdbqt)
    bad = {"status": "failed", "reason_codes": ("stereo_conflict",), "sha256": "a" * 64}
    with pytest.raises(InputError, match="inconsistent independent rebuild"):
        changed = dataclasses.replace(rebuilt, **{field: bad[field]})
        evaluate_cross_check(protocol, prep, mapping, changed)


@pytest.mark.parametrize("malformed", [False, True])
def test_public_comparison_retains_genuine_negative_rebuilds(malformed):
    protocol, prep, pdbqt, mapping = build_cell_parts(ETHANOL, ("H",))
    data = pdbqt.pdbqt.replace(b"REMARK SMILES CCO\n", b"")
    if malformed:
        data = data.replace(b"IDX 1", b"IDX X")
    rebuilt = rebuild_ligand_from_pdbqt(data)
    assert rebuilt.status == ("failed" if malformed else "insufficient_information")
    mapping.files["ligand_pdbqt"]["sha256"] = rebuilt.sha256
    report = evaluate_cross_check(protocol, prep, mapping, rebuilt)
    assert report["status"] != "passed"
    assert cross_check_record_problems(report) == []


@pytest.mark.parametrize("key", ["ligand_sdf", "ligand_pdbqt"])
def test_public_comparison_rejects_mismatched_mapping_files(key):
    protocol, prep, pdbqt, mapping = build_cell_parts(ETHANOL, ("H",))
    rebuilt = rebuild_ligand_from_pdbqt(pdbqt.pdbqt)
    mapping.files[key]["sha256"] = "0" * 64
    with pytest.raises(InputError, match="inconsistent independent rebuild"):
        evaluate_cross_check(protocol, prep, mapping, rebuilt)


def test_tampered_preparation_record_is_refused_by_the_binding():
    protocol, preparation, pdbqt, _mapping = build_cell_parts(ETHANOL, ("H",))
    record = copy.deepcopy(preparation.record)
    record["net_charge"] = 1
    tampered = dataclasses.replace(preparation, record=record)
    with pytest.raises(InputError):
        cross_check_ligand(protocol, tampered, pdbqt, directory="mappings")


def test_rebuilt_bond_mutation_on_real_data_fails_only_the_bond_check():
    protocol, preparation, pdbqt, mapping = build_cell_parts(ETHANOL, ())
    rebuild = rebuild_ligand_from_pdbqt(pdbqt.pdbqt)
    record = copy.deepcopy(rebuild.record)
    record["molecule"]["bonds"][0]["bond_type"] = "double"
    mutated = SimpleNamespace(
        status=rebuild.status,
        reason_codes=rebuild.reason_codes,
        record=record,
        molecule=None,
    )
    report = _compare_parties(protocol, preparation, mapping, mutated)
    assert report["status"] == "failed"
    assert report["checks"]["bond_orders_match"]["verdict"] == "failed"
    assert report["checks"]["bond_orders_match"]["reason_codes"] == [
        "pdbqt_reconstruction_mismatch"
    ]
    for name in CHECK_NAMES:
        if name != "bond_orders_match":
            assert report["checks"][name]["verdict"] == "passed", name
    assert report["coordinates"]["verdict"] == "passed"
    assert report["reason_codes"] == ["pdbqt_reconstruction_mismatch"]
    validate_document(report, "dock_cross_check", "cross-check report")
    assert cross_check_record_problems(report) == []


def test_importing_the_cross_check_module_does_not_import_meeko():
    code = (
        "import sys; import rnp.docking.crosscheck; "
        "print('meeko' in sys.modules)"
    )
    completed = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=True,
    )
    assert completed.stdout.strip() == "False"


def test_cross_check_ligand_writes_no_files(tmp_path, monkeypatch):
    protocol, preparation, pdbqt, _mapping = build_cell_parts(ETHANOL, ("H",))
    monkeypatch.chdir(tmp_path)
    cross_check_ligand(protocol, preparation, pdbqt, directory="mappings")
    assert list(tmp_path.iterdir()) == []
