"""M3.3.5 cross-check failure paths on real written cells (Meeko, WSL).

One tampered party at a time on real cells of ``dock_mapping_acceptance``: each of the seven
checks and the coordinate comparison must fail with its own verdict, reason code and a
difference while the other checks stay passed, and the report must stay schema-valid and
internally consistent. Then the rebuild failure and insufficiency paths on real structure
records, and the binding refusals of ``cross_check_ligand`` for tampered or mismatched inputs.
Nothing here is a scientific claim. The module-level importorskip keeps the file out of
environments without the optional ``dock`` extra (Windows); WSL runs it.
"""

from __future__ import annotations

import copy
import dataclasses
from types import SimpleNamespace

import pytest
from dock_ligand_support import ligand_protocol, registered_source, registry_row
from dock_mapping_acceptance import build_cell_parts
from dock_pdbqt_samples import SAMPLES

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

from rnp.config import validate_document  # noqa: E402
from rnp.docking import (  # noqa: E402
    CHECK_NAMES,
    cross_check_ligand,
    cross_check_record_problems,
)
from rnp.docking.crosscheck import _compare_parties  # noqa: E402
from rnp.docking.ligand import prepare_ligand  # noqa: E402
from rnp.docking.pdbqt import write_ligand_pdbqt  # noqa: E402
from rnp.docking.rebuild import rebuild_ligand_from_pdbqt  # noqa: E402
from rnp.errors import InputError  # noqa: E402

SAMPLES_BY_LABEL = {sample.label: sample for sample in SAMPLES}


def real_rebuild(sample_label: str, merge: tuple[str, ...]):
    sample = SAMPLES_BY_LABEL[sample_label]
    protocol, preparation, pdbqt, mapping = build_cell_parts(sample, merge)
    rebuild = rebuild_ligand_from_pdbqt(pdbqt.pdbqt)
    return protocol, preparation, pdbqt, mapping, rebuild


def tampered_rebuild(rebuild, mutate):
    record = copy.deepcopy(rebuild.record)
    mutate(record)
    return SimpleNamespace(
        status=rebuild.status,
        reason_codes=rebuild.reason_codes,
        record=record,
        molecule=None,
    )


def verdicts(report):
    return {name: report["checks"][name]["verdict"] for name in CHECK_NAMES}


def check_report(report):
    validate_document(report, "dock_cross_check", "cross-check report")
    assert cross_check_record_problems(report) == []


def only_failing(report, name):
    assert report["status"] == "failed"
    return verdicts(report) == {
        check: ("failed" if check == name else "passed") for check in CHECK_NAMES
    }


def test_rebuilt_element_mutation_fails_only_the_heavy_graph_check():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild("ethanol", ("H",))

    def mutate(record):
        atoms = record["molecule"]["atoms"]
        index = next(i for i, row in enumerate(atoms) if row["element"] != "H")
        atoms[index]["element"] = "N" if atoms[index]["element"] != "N" else "O"

    report = _compare_parties(
        protocol, preparation, mapping, tampered_rebuild(rebuild, mutate)
    )
    assert only_failing(report, "heavy_atom_graph_match")
    assert report["checks"]["heavy_atom_graph_match"]["reason_codes"] == [
        "pdbqt_reconstruction_mismatch"
    ]
    assert report["coordinates"]["verdict"] == "passed"
    check_report(report)


def test_rebuilt_bond_type_mutation_fails_only_the_bond_orders_check():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild("ethanol", ())

    def mutate(record):
        record["molecule"]["bonds"][0]["bond_type"] = "double"

    report = _compare_parties(
        protocol, preparation, mapping, tampered_rebuild(rebuild, mutate)
    )
    assert only_failing(report, "bond_orders_match")
    assert report["checks"]["bond_orders_match"]["reason_codes"] == [
        "pdbqt_reconstruction_mismatch"
    ]
    check_report(report)


def test_rebuilt_aromatic_flag_mutation_fails_only_the_aromaticity_check():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild("phenol", ("H",))

    def mutate(record):
        atoms = record["molecule"]["atoms"]
        index = next(i for i, row in enumerate(atoms) if row["aromatic"])
        atoms[index]["aromatic"] = False

    report = _compare_parties(
        protocol, preparation, mapping, tampered_rebuild(rebuild, mutate)
    )
    assert only_failing(report, "aromaticity_match")
    assert report["checks"]["aromaticity_match"]["reason_codes"] == [
        "aromaticity_conflict"
    ]
    assert report["reason_codes"] == ["aromaticity_conflict"]
    check_report(report)


def test_record_net_charge_mutation_fails_only_the_formal_charge_check():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild("phenol", ("H",))
    record = copy.deepcopy(preparation.record)
    record["net_charge"] = 1
    preparation = dataclasses.replace(preparation, record=record)
    report = _compare_parties(protocol, preparation, mapping, rebuild)
    assert only_failing(report, "formal_charges_match")
    assert report["checks"]["formal_charges_match"]["reason_codes"] == [
        "pdbqt_reconstruction_mismatch"
    ]
    check_report(report)


def test_written_charge_mutation_fails_only_the_partial_charge_check():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild("phenol", ("H",))

    def mutate(record):
        atom = record["structure"]["atoms"][0]
        atom["partial_charge"] = round(atom["partial_charge"] + 0.01, 3)

    report = _compare_parties(
        protocol, preparation, mapping, tampered_rebuild(rebuild, mutate)
    )
    assert only_failing(report, "partial_charges_valid")
    assert report["checks"]["partial_charges_valid"]["reason_codes"] == [
        "partial_charge_invalid"
    ]
    assert report["checks"]["partial_charges_valid"]["evidence"]["model"]["deviations"]
    assert report["reason_codes"] == ["partial_charge_invalid"]
    check_report(report)


def test_rebuilt_stereo_label_mutation_fails_only_the_stereo_check():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild(
        "fluoroethanol", ("H",)
    )

    def mutate(record):
        element = record["molecule"]["stereo_elements"][0]
        element["declared"] = "R" if element["declared"] != "R" else "S"

    report = _compare_parties(
        protocol, preparation, mapping, tampered_rebuild(rebuild, mutate)
    )
    assert only_failing(report, "stereochemistry_match")
    assert report["checks"]["stereochemistry_match"]["reason_codes"] == [
        "stereo_conflict"
    ]
    assert report["reason_codes"] == ["stereo_conflict"]
    check_report(report)


def test_record_hydrogen_count_mutation_fails_only_the_atom_counts_check():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild("phenol", ("H",))
    record = copy.deepcopy(preparation.record)
    record["explicit_hydrogen_count"] = record["explicit_hydrogen_count"] - 1
    preparation = dataclasses.replace(preparation, record=record)
    report = _compare_parties(protocol, preparation, mapping, rebuild)
    assert only_failing(report, "atom_counts_match")
    assert report["checks"]["atom_counts_match"]["reason_codes"] == [
        "heavy_atom_count_mismatch"
    ]
    check_report(report)


def test_coordinate_mutation_fails_only_the_coordinate_comparison():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild("butene", ("H",))

    def mutate(record):
        atom = record["structure"]["atoms"][0]
        atom["x"] = round(atom["x"] + 0.01, 3)

    report = _compare_parties(
        protocol, preparation, mapping, tampered_rebuild(rebuild, mutate)
    )
    assert verdicts(report) == {name: "passed" for name in CHECK_NAMES}
    assert report["status"] == "failed"
    assert report["coordinates"]["verdict"] == "failed"
    assert report["coordinates"]["reason_codes"] == ["coordinate_mismatch"]
    assert report["coordinates"]["max_deviation_angstrom"] > 0.0025
    assert report["reason_codes"] == ["coordinate_mismatch"]
    check_report(report)


def _status_rebuild(rebuild, status, codes, keep_structure, keep_molecule):
    record = copy.deepcopy(rebuild.record)
    if not keep_structure:
        record["structure"] = None
    if not keep_molecule:
        record["molecule"] = None
    record["status"] = status
    record["reason_codes"] = list(codes)
    return SimpleNamespace(
        status=status, reason_codes=tuple(codes), record=record, molecule=None
    )


def test_failed_rebuild_with_structure_on_real_parties():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild("ethanol", ("H",))
    failed = _status_rebuild(
        rebuild, "failed", ["stereo_conflict"], keep_structure=True, keep_molecule=False
    )
    report = _compare_parties(protocol, preparation, mapping, failed)
    assert report["status"] == "failed"
    assert verdicts(report)["partial_charges_valid"] == "passed"
    assert report["coordinates"]["verdict"] == "passed"
    for name in CHECK_NAMES:
        if name != "partial_charges_valid":
            assert verdicts(report)[name] == "failed", name
    assert report["checks"]["stereochemistry_match"]["reason_codes"] == [
        "stereo_conflict"
    ]
    assert report["checks"]["heavy_atom_graph_match"]["reason_codes"] == [
        "pdbqt_reconstruction_mismatch",
        "stereo_conflict",
    ]
    assert set(report["reason_codes"]) == {
        "aromaticity_conflict",
        "pdbqt_reconstruction_mismatch",
        "stereo_conflict",
    }
    assert report["rebuild"]["molecule_present"] is False
    assert report["rebuild"]["structure_present"] is True
    check_report(report)


def test_failed_rebuild_without_structure_on_real_parties():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild("ethanol", ("H",))
    failed = _status_rebuild(
        rebuild,
        "failed",
        ["pdbqt_reconstruction_mismatch"],
        keep_structure=False,
        keep_molecule=False,
    )
    report = _compare_parties(protocol, preparation, mapping, failed)
    assert report["status"] == "failed"
    assert all(verdicts(report)[name] == "failed" for name in CHECK_NAMES)
    assert report["coordinates"]["verdict"] == "failed"
    assert report["coordinates"]["compared_atoms"] == 0
    assert report["coordinates"]["max_deviation_angstrom"] is None
    assert report["checks"]["partial_charges_valid"]["evidence"]["pdbqt_atoms"] == 0
    assert report["checks"]["atom_counts_match"]["evidence"]["pdbqt"] is None
    assert (
        report["checks"]["heavy_atom_graph_match"]["evidence"]["torsion_tree"] is None
    )
    check_report(report)


def test_insufficient_rebuild_on_real_parties():
    protocol, preparation, _pdbqt, mapping, rebuild = real_rebuild("ethanol", ("H",))
    insufficient = _status_rebuild(
        rebuild,
        "insufficient_information",
        ["missing_pdbqt_remark"],
        keep_structure=True,
        keep_molecule=False,
    )
    report = _compare_parties(protocol, preparation, mapping, insufficient)
    assert report["status"] == "not_evaluable"
    assert report["reason_codes"] == ["missing_pdbqt_remark"]
    assert verdicts(report)["partial_charges_valid"] == "passed"
    assert report["coordinates"]["verdict"] == "passed"
    for name in (
        "heavy_atom_graph_match",
        "bond_orders_match",
        "aromaticity_match",
        "formal_charges_match",
        "stereochemistry_match",
        "atom_counts_match",
    ):
        assert verdicts(report)[name] == "not_evaluable", name
        assert report["checks"][name]["reason_codes"] == ["missing_pdbqt_remark"]
    check_report(report)


def test_cross_check_ligand_refuses_tampered_sdf_bytes():
    sample = SAMPLES_BY_LABEL["ethanol"]
    protocol, preparation, pdbqt, _mapping = build_cell_parts(sample, ("H",))
    sdf = preparation.files["ligand_sdf"]
    tampered = dataclasses.replace(
        preparation, files={"ligand_sdf": sdf[:-1] + (b" \n" if sdf[-1:] != b" " else b"\n")}
    )
    with pytest.raises(InputError):
        cross_check_ligand(protocol, tampered, pdbqt)


def test_cross_check_ligand_refuses_pdbqt_bytes_of_another_cell():
    sample = SAMPLES_BY_LABEL["ethanol"]
    protocol, preparation, _pdbqt, _mapping = build_cell_parts(sample, ("H",))
    _protocol_b, _preparation_b, other_pdbqt, _mapping_b = build_cell_parts(
        sample, ("H", "HD")
    )
    with pytest.raises(InputError):
        cross_check_ligand(protocol, preparation, other_pdbqt)


def test_cross_check_ligand_refuses_a_blocked_pdbqt_result():
    # Isotopic SMILES hydrogens stay explicit in Meeko's REMARK SMILES while SMILES IDX covers
    # only heavy atoms, so the writer blocks the PDBQT; the cross-check refuses a blocked result.
    smiles = "[2H]C([2H])([2H])C([2H])([2H])[2H]"
    protocol = ligand_protocol()
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[registry_row(smiles)]
    )
    blocked = write_ligand_pdbqt(protocol, preparation)
    assert blocked.status == "blocked"
    with pytest.raises(InputError):
        cross_check_ligand(protocol, preparation, blocked)
