"""M3.4.6 receptor output cross-check tests on a real synthetic frozen fixture.

All inputs are synthetic.  Meeko/RDKit are imported lazily by the preparation helper and
this module is skipped on environments without the optional ``dock`` extra.
"""

from __future__ import annotations

import copy
import hashlib
import json
import shutil
from types import SimpleNamespace

import dock_receptor_crosscheck_support as cx
import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pytest

from rnp.config import validate_document
from rnp.docking import receptor_crosscheck as rc
from rnp.docking.receptor_outputs import prepare_receptor
from rnp.errors import InputError

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")


def _assert_consistent(result: rc.ReceptorCrossCheck) -> dict:
    validate_document(
        result.record, "dock_receptor_cross_check", "test_receptor_crosscheck"
    )
    record = result.record
    assert result.status == record["status"]
    union: set[str] = set(record["coordinates"]["reason_codes"])
    failed = record["coordinates"]["verdict"] == "failed"
    unassessed = record["coordinates"]["verdict"] == "not_evaluable"
    for name in rc.CROSS_CHECK_NAMES:
        check = record["checks"][name]
        union.update(check["reason_codes"])
        if check["verdict"] == "passed":
            assert check["reason_codes"] == []
            assert check["differences"] == []
            assert check["difference_count"] == 0
        elif check["verdict"] == "failed":
            failed = True
            assert check["reason_codes"]
            assert check["differences"]
            assert len(check["differences"]) <= 50
            assert check["difference_count"] >= len(check["differences"]) >= 1
        else:
            unassessed = True
            assert check["reason_codes"]
            assert check["differences"] == []
            assert check["difference_count"] == 0
    ordered_union = [
        code for code in rc.RECEPTOR_CROSS_CHECK_REASON_CODES if code in union
    ]
    assert record["reason_codes"] == ordered_union
    if failed:
        assert record["status"] == "failed"
    elif unassessed:
        assert record["status"] == "not_evaluable"
    else:
        assert record["status"] == "passed"
    return record


def _reason_union(record: dict) -> set[str]:
    reasons = set(record["coordinates"]["reason_codes"])
    for name in rc.CROSS_CHECK_NAMES:
        reasons.update(record["checks"][name]["reason_codes"])
    return reasons


@pytest.fixture(scope="module")
def baseline(tmp_path_factory):
    directory = rx.realistic_frozen_directory(
        tmp_path_factory.mktemp("receptor_crosscheck")
    )
    inputs = rx.default_inputs(directory)
    prepared = prepare_receptor(directory, **inputs)
    assert prepared.status == "prepared", prepared.problems
    mapping = cx.build_crosscheck_mapping(directory, inputs, prepared)
    validate_document(mapping, "dock_receptor_atom_mapping", "baseline_mapping")
    return SimpleNamespace(
        directory=directory,
        inputs=inputs,
        prepared=prepared,
        mapping=mapping,
    )


def run_crosscheck(
    baseline,
    *,
    pdb_bytes: bytes | None = None,
    pdbqt_bytes: bytes | None = None,
    mapping: object | None = None,
):
    return rc.cross_check_receptor_outputs(
        baseline.directory,
        pdb_bytes=baseline.prepared.pdb if pdb_bytes is None else pdb_bytes,
        pdbqt_bytes=baseline.prepared.pdbqt if pdbqt_bytes is None else pdbqt_bytes,
        mapping=baseline.mapping if mapping is None else mapping,
        **baseline.inputs,
    )


def build_mapping_for_bytes(
    baseline,
    *,
    pdb_bytes: bytes,
    pdbqt_bytes: bytes,
):
    from rnp.docking.receptor_mapping import build_receptor_mapping

    return build_receptor_mapping(
        baseline.directory,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=pdbqt_bytes,
        **baseline.inputs,
    )


def tamper_residue_chain(
    raw: bytes,
    *,
    chain: str,
    resnum: int,
    resname: str,
    new_chain: str,
) -> bytes:
    trailing = raw.endswith(b"\n")
    lines = raw.decode("ascii").splitlines()
    changed = 0
    for index, line in enumerate(lines):
        if (
            line.startswith("ATOM  ")
            and line[17:20].strip() == resname
            and line[21:22] == chain
            and int(line[22:26].strip()) == resnum
        ):
            lines[index] = line[:21] + new_chain + line[22:]
            changed += 1
    assert changed > 0
    text = "\n".join(lines) + ("\n" if trailing else "")
    return text.encode("ascii")


def test_happy_path_all_checks_pass_and_is_deterministic(baseline):
    first = run_crosscheck(baseline)
    second = run_crosscheck(baseline)
    record = _assert_consistent(first)
    assert first.record == second.record
    assert json.dumps(first.record, sort_keys=True) == json.dumps(
        second.record, sort_keys=True
    )
    assert first.status == "passed"
    assert first.problems == ()
    assert record["reason_codes"] == []
    for name in rc.CROSS_CHECK_NAMES:
        assert record["checks"][name]["verdict"] == "passed"
    coordinates = record["coordinates"]
    assert coordinates["verdict"] == "passed"
    assert coordinates["compared_atoms"] >= 1
    assert coordinates["max_source_to_pdb_angstrom"] <= coordinates[
        "declared_source_tolerance_angstrom"
    ]
    assert coordinates["max_source_to_pdbqt_angstrom"] <= coordinates[
        "declared_source_tolerance_angstrom"
    ]
    assert coordinates["max_pdb_to_pdbqt_angstrom"] <= coordinates[
        "declared_output_tolerance_angstrom"
    ]
    assert record["checks"]["coordinate_comparison"]["evidence"][
        "max_pdb_to_pdbqt_angstrom"
    ] == coordinates["max_pdb_to_pdbqt_angstrom"]
    evidence = record["checks"]["hydrogen_owners_and_merge_counts"]["evidence"]
    assert evidence["template_added_hydrogens_in_output"] > 0
    assert evidence["merged_hydrogens_not_in_output"] > 0
    assert evidence["owners_resolved"] == evidence[
        "template_added_hydrogens_in_output"
    ]
    assert any("partial charges" in note for note in record["notes"])


def test_pdbqt_swap_heavy_atom_names_fails(baseline):
    tampered = cx.swap_pdbqt_atom_names(
        baseline.prepared.pdbqt,
        chain="A",
        resnum=1,
        resname="ALA",
        first="CA",
        second="N",
    )
    result = run_crosscheck(baseline, pdbqt_bytes=tampered)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert _reason_union(record) & {
        "source_heavy_atom_unmapped",
        "index_not_closed",
        "residue_identity_mismatch",
        "template_identity_mismatch",
        "coordinate_mismatch_source_to_pdbqt",
    }


def test_pdbqt_shift_five_hundredths_reports_truthful_maxima(baseline):
    tampered = cx.shift_x(
        baseline.prepared.pdbqt,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="CA",
        delta=0.05,
    )
    result = run_crosscheck(baseline, pdbqt_bytes=tampered)
    record = _assert_consistent(result)
    assert result.status == "failed"
    reasons = _reason_union(record)
    assert "coordinate_mismatch_pdb_to_pdbqt" in reasons
    assert "coordinate_mismatch_source_to_pdbqt" in reasons
    coordinates = record["coordinates"]
    assert coordinates["max_pdb_to_pdbqt_angstrom"] == pytest.approx(0.05, abs=1e-6)
    assert coordinates["max_source_to_pdbqt_angstrom"] == pytest.approx(0.05, abs=1e-6)
    assert coordinates["max_pdb_to_pdbqt_angstrom"] > coordinates[
        "declared_output_tolerance_angstrom"
    ]
    assert coordinates["max_source_to_pdbqt_angstrom"] > coordinates[
        "declared_source_tolerance_angstrom"
    ]
    assert coordinates["max_source_to_pdb_angstrom"] == 0.0


def test_pdbqt_one_tick_shift_fails_output_tolerance(baseline):
    tampered = cx.shift_x(
        baseline.prepared.pdbqt,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="CA",
        delta=0.001,
    )
    result = run_crosscheck(baseline, pdbqt_bytes=tampered)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert "coordinate_mismatch_pdb_to_pdbqt" in _reason_union(record)
    coordinates = record["coordinates"]
    assert coordinates["max_pdb_to_pdbqt_angstrom"] == pytest.approx(0.001, abs=1e-6)
    assert coordinates["max_pdb_to_pdbqt_angstrom"] > coordinates[
        "declared_output_tolerance_angstrom"
    ]
    assert coordinates["declared_output_tolerance_angstrom"] < 0.001


def test_many_coordinate_differences_keep_true_count_and_cap_samples(baseline):
    tampered = cx.shift_all_x(baseline.prepared.pdbqt, 0.05)
    result = run_crosscheck(baseline, pdbqt_bytes=tampered)
    record = _assert_consistent(result)
    assert result.status == "failed"
    coordinate_check = record["checks"]["coordinate_comparison"]
    assert coordinate_check["verdict"] == "failed"
    assert coordinate_check["difference_count"] > 50
    assert len(coordinate_check["differences"]) == 50
    assert record["coordinates"]["compared_atoms"] > 1


def test_pdbqt_deleted_hydrogen_resequenced_fails(baseline):
    tampered = cx.delete_atom_resequence(
        baseline.prepared.pdbqt,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="H",
        pdb=False,
    )
    result = run_crosscheck(baseline, pdbqt_bytes=tampered)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert _reason_union(record) & {
        "atom_count_mismatch",
        "hydrogen_owner_unresolved",
        "index_not_closed",
    }


def test_pdbqt_extra_hydrogen_fails(baseline):
    tampered = cx.add_extra_hydrogen(
        baseline.prepared.pdbqt,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="H",
    )
    result = run_crosscheck(baseline, pdbqt_bytes=tampered)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert _reason_union(record) & {
        "atom_count_mismatch",
        "hydrogen_owner_unresolved",
        "index_not_closed",
    }


def test_pdbqt_atom_type_change_fails_template_identity(baseline):
    tampered = cx.change_pdbqt_atom_type(
        baseline.prepared.pdbqt,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="C",
        new_type="N",
    )
    result = run_crosscheck(baseline, pdbqt_bytes=tampered)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert "template_identity_mismatch" in _reason_union(record)


def test_pure_pdbqt_partial_charge_edit_is_documented_boundary(baseline):
    tampered = cx.alter_pdbqt_charge(
        baseline.prepared.pdbqt,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="C",
        delta=0.5,
    )
    bound_mapping = cx.bind_mapping_to_bytes(
        baseline.mapping, baseline.prepared.pdb, tampered
    )
    result = run_crosscheck(
        baseline, pdbqt_bytes=tampered, mapping=bound_mapping
    )
    record = _assert_consistent(result)
    assert result.status == "passed"
    assert record["reason_codes"] == []
    assert any("partial charges" in note for note in record["notes"])


def test_pdb_renamed_atom_fails(baseline):
    tampered = cx.rename_atom(
        baseline.prepared.pdb,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="CA",
        new_name="CX",
    )
    result = run_crosscheck(baseline, pdb_bytes=tampered)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert _reason_union(record) & {
        "source_heavy_atom_unmapped",
        "template_identity_mismatch",
        "index_not_closed",
    }


def test_pdb_shift_five_hundredths_fails(baseline):
    tampered = cx.shift_x(
        baseline.prepared.pdb,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="CA",
        delta=0.05,
    )
    result = run_crosscheck(baseline, pdb_bytes=tampered)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert "coordinate_mismatch_source_to_pdb" in _reason_union(record)
    assert "coordinate_mismatch_pdb_to_pdbqt" in _reason_union(record)
    assert record["coordinates"]["max_source_to_pdb_angstrom"] == pytest.approx(
        0.05, abs=1e-6
    )


def test_real_mapping_shifted_pdb_coordinate_crosscheck_fails(baseline):
    pdb_bytes = cx.shift_x(
        baseline.prepared.pdb,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="CA",
        delta=0.05,
    )
    mapping_result = build_mapping_for_bytes(
        baseline,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=baseline.prepared.pdbqt,
    )
    assert mapping_result.status == "mapped"
    result = run_crosscheck(
        baseline,
        pdb_bytes=pdb_bytes,
        mapping=mapping_result.record,
    )
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert {
        "coordinate_mismatch_source_to_pdb",
        "coordinate_mismatch_pdb_to_pdbqt",
    } <= _reason_union(record)


def test_pdb_deleted_heavy_atom_resequenced_fails(baseline):
    tampered = cx.delete_atom_resequence(
        baseline.prepared.pdb,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="CB",
        pdb=True,
    )
    result = run_crosscheck(baseline, pdb_bytes=tampered)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert _reason_union(record) & {
        "source_heavy_atom_unmapped",
        "index_not_closed",
        "atom_count_mismatch",
    }


@pytest.mark.parametrize(
    "new_chain,new_resnum",
    [("B", 11), ("W", 201)],
    ids=["retained-instance", "excluded-chain"],
)
def test_cross_instance_identity_tamper_in_both_outputs_fails(
    baseline, new_chain, new_resnum
):
    pdb_bytes, pdbqt_bytes = cx.change_identity_in_both(
        baseline.prepared.pdb,
        baseline.prepared.pdbqt,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="CB",
        new_chain=new_chain,
        new_resnum=new_resnum,
    )
    result = run_crosscheck(
        baseline, pdb_bytes=pdb_bytes, pdbqt_bytes=pdbqt_bytes
    )
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert _reason_union(record) & {
        "residue_identity_mismatch",
        "source_heavy_atom_unmapped",
        "index_not_closed",
    }


def test_mapping_source_to_pdb_swap_without_hash_update_fails(baseline):
    mapping = copy.deepcopy(baseline.mapping)
    keys = sorted(mapping["source_to_pdb"], key=int)[:2]
    mapping["source_to_pdb"][keys[0]], mapping["source_to_pdb"][keys[1]] = (
        mapping["source_to_pdb"][keys[1]],
        mapping["source_to_pdb"][keys[0]],
    )
    validate_document(mapping, "dock_receptor_atom_mapping", "tampered_mapping")
    result = run_crosscheck(baseline, mapping=mapping)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert "mapping_record_invalid" in _reason_union(record)


def test_mapping_pdb_serial_swap_with_recomputed_hash_still_fails(baseline):
    mapping = copy.deepcopy(baseline.mapping)
    heavy = [
        row
        for row in mapping["mappings"]
        if row["role"] == "source_heavy_atom"
        and row["auth_asym_id"] == "A"
        and row["auth_seq_num"] == 1
        and row["comp_id"] == "ALA"
        and row["atom_name"] in {"C", "N"}
    ]
    assert {row["atom_name"] for row in heavy} == {"C", "N"}
    first, second = sorted(heavy, key=lambda row: row["pdb_serial"])
    p1, p2 = first["pdb_serial"], second["pdb_serial"]
    q1, q2 = first["pdbqt_serial"], second["pdbqt_serial"]
    s1, s2 = first["source_row_index"], second["source_row_index"]
    first["pdb_serial"], second["pdb_serial"] = p2, p1
    first["pdb_row_index"], second["pdb_row_index"] = p2, p1
    mapping["source_to_pdb"][str(s1)] = p2
    mapping["source_to_pdb"][str(s2)] = p1
    mapping["pdb_to_source"][p1 - 1] = s2
    mapping["pdb_to_source"][p2 - 1] = s1
    mapping["pdb_to_pdbqt"][p1 - 1] = q2
    mapping["pdb_to_pdbqt"][p2 - 1] = q1
    mapping["mapping_sha256"] = cx.mapping_sha256(mapping)
    validate_document(mapping, "dock_receptor_atom_mapping", "rehashed_mapping")
    result = run_crosscheck(baseline, mapping=mapping)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert record["mapping_sha256"] == mapping["mapping_sha256"]
    assert _reason_union(record) & {
        "mapping_record_invalid",
        "index_not_closed",
        "source_heavy_atom_unmapped",
    }


def test_mapping_identity_mismatch_fails_with_mapping_record_invalid(baseline):
    mapping = copy.deepcopy(baseline.mapping)
    mapping["receptor_id"] = "REC-ffffffffffff"
    validate_document(mapping, "dock_receptor_atom_mapping", "identity_mapping")
    result = run_crosscheck(baseline, mapping=mapping)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert "mapping_record_invalid" in _reason_union(record)


@pytest.mark.parametrize(
    "mutation",
    [
        lambda mapping: mapping.update(assembly_id="other-assembly"),
        lambda mapping: mapping.update(protocol_id="PROT-" + "0" * 64),
        lambda mapping: mapping["source"].update(
            acquisition_record_sha256="0" * 64
        ),
        lambda mapping: mapping["receptor_template_rule"].update(
            content_sha256="0" * 64
        ),
        lambda mapping: mapping["tolerances"].update(
            source_coordinate_angstrom=0.002
        ),
        lambda mapping: mapping["outputs"]["receptor_pdb"].update(
            sha256="0" * 64
        ),
    ],
    ids=[
        "assembly-id",
        "protocol-id",
        "source-sha256",
        "template-rule",
        "tolerances",
        "output-sha256",
    ],
)
def test_other_mapping_identity_mismatches_fail(baseline, mutation):
    mapping = copy.deepcopy(baseline.mapping)
    mutation(mapping)
    validate_document(mapping, "dock_receptor_atom_mapping", "identity_mapping")
    result = run_crosscheck(baseline, mapping=mapping)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert "mapping_record_invalid" in _reason_union(record)


def test_blocked_mapping_still_verifies_clean_outputs(baseline):
    mapping = cx.blocked_mapping_from(baseline.mapping)
    result = run_crosscheck(baseline, mapping=mapping)
    record = _assert_consistent(result)
    assert result.status == "not_evaluable"
    index_closure = record["checks"]["index_closure"]
    assert index_closure["verdict"] == "not_evaluable"
    assert index_closure["reason_codes"] == mapping["reason_codes"]
    assert index_closure["differences"] == []
    assert index_closure["difference_count"] == 0
    assert index_closure["evidence"]["forward_index_entries"] == 0
    assert index_closure["evidence"]["reverse_index_entries"] == 0
    assert index_closure["evidence"]["pdb_rows"] == record["checks"]["atom_counts"][
        "evidence"
    ]["pdb_rows"]
    assert index_closure["evidence"]["pdbqt_rows"] == record["checks"]["atom_counts"][
        "evidence"
    ]["pdbqt_rows"]
    for name in rc.CROSS_CHECK_NAMES:
        expected = "not_evaluable" if name == "index_closure" else "passed"
        assert record["checks"][name]["verdict"] == expected
    hydrogen_evidence = record["checks"]["hydrogen_owners_and_merge_counts"][
        "evidence"
    ]
    assert hydrogen_evidence["owners_resolved"] == hydrogen_evidence[
        "template_added_hydrogens_in_output"
    ]
    assert record["coordinates"]["verdict"] == "passed"
    assert result.problems == (
        "index_closure: " + ", ".join(mapping["reason_codes"]),
    )
    assert record["outputs"] == {
        "receptor_pdb": {
            "path": "receptor/receptor.pdb",
            "sha256": hashlib.sha256(baseline.prepared.pdb).hexdigest(),
        },
        "receptor_pdbqt": {
            "path": "receptor/receptor.pdbqt",
            "sha256": hashlib.sha256(baseline.prepared.pdbqt).hexdigest(),
        },
    }
    assert any(
        "mapping status is blocked" in note
        and "source_heavy_atom_unmapped" in note
        for note in record["notes"]
    )


def test_blocked_mapping_notes_identity_mismatches(baseline):
    mapping = cx.blocked_mapping_from(baseline.mapping)
    mapping["receptor_id"] = "REC-ffffffffffff"
    mapping["assembly_id"] = "other-assembly"
    mapping["protocol_id"] = "PROT-" + "0" * 64
    validate_document(mapping, "dock_receptor_atom_mapping", "blocked_identity")
    result = run_crosscheck(baseline, mapping=mapping)
    record = _assert_consistent(result)
    assert result.status == "not_evaluable"
    notes = "\n".join(record["notes"])
    assert "mapping.receptor_id 'REC-ffffffffffff'" in notes
    assert "mapping.assembly_id 'other-assembly'" in notes
    assert "mapping.protocol_id 'PROT-" in notes


def test_real_blocked_mapping_chain_tamper_fails_residue_identity(baseline):
    pdb_bytes = tamper_residue_chain(
        baseline.prepared.pdb,
        chain="A",
        resnum=1,
        resname="ALA",
        new_chain="Z",
    )
    pdbqt_bytes = tamper_residue_chain(
        baseline.prepared.pdbqt,
        chain="A",
        resnum=1,
        resname="ALA",
        new_chain="Z",
    )
    mapping_result = build_mapping_for_bytes(
        baseline,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=pdbqt_bytes,
    )
    assert mapping_result.status == "blocked"
    result = run_crosscheck(
        baseline,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=pdbqt_bytes,
        mapping=mapping_result.record,
    )
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert "residue_identity_mismatch" in _reason_union(record)
    assert record["checks"]["index_closure"]["verdict"] == "not_evaluable"
    assert result.problems


def test_real_blocked_mapping_deleted_pdbqt_hydrogen_fails_outputs(baseline):
    pdbqt_bytes = cx.delete_atom_resequence(
        baseline.prepared.pdbqt,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="H",
        pdb=False,
    )
    mapping_result = build_mapping_for_bytes(
        baseline,
        pdb_bytes=baseline.prepared.pdb,
        pdbqt_bytes=pdbqt_bytes,
    )
    assert mapping_result.status == "blocked"
    result = run_crosscheck(
        baseline,
        pdbqt_bytes=pdbqt_bytes,
        mapping=mapping_result.record,
    )
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert _reason_union(record) & {
        "atom_count_mismatch",
        "hydrogen_owner_unresolved",
    }
    assert record["checks"]["index_closure"]["verdict"] == "not_evaluable"


def test_real_blocked_mapping_renamed_pdb_hydrogen_fails(baseline):
    pdb_bytes = cx.rename_atom(
        baseline.prepared.pdb,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="H",
        new_name="HX",
    )
    mapping_result = build_mapping_for_bytes(
        baseline,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=baseline.prepared.pdbqt,
    )
    assert mapping_result.status == "blocked"
    result = run_crosscheck(
        baseline,
        pdb_bytes=pdb_bytes,
        mapping=mapping_result.record,
    )
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert _reason_union(record) & {
        "hydrogen_owner_unresolved",
        "template_identity_mismatch",
    }
    assert record["checks"]["index_closure"]["verdict"] == "not_evaluable"


def test_blocked_mapping_shifted_pdb_coordinate_fails_coordinates(baseline):
    pdb_bytes = cx.shift_x(
        baseline.prepared.pdb,
        chain="A",
        resnum=1,
        resname="ALA",
        atom_name="CA",
        delta=0.05,
    )
    mapping = cx.blocked_mapping_from(baseline.mapping)
    result = run_crosscheck(baseline, pdb_bytes=pdb_bytes, mapping=mapping)
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert {
        "coordinate_mismatch_source_to_pdb",
        "coordinate_mismatch_pdb_to_pdbqt",
    } <= _reason_union(record)
    assert record["coordinates"]["verdict"] == "failed"
    assert record["checks"]["index_closure"]["verdict"] == "not_evaluable"


@pytest.mark.parametrize(
    ("merge_types", "expected_rows"),
    [
        (["H"], 79),
        ([], 126),
        (["H", "HD"], 65),
        (["HD"], 112),
    ],
    ids=["merge-H", "merge-none", "merge-H-HD", "merge-HD"],
)
def test_mapped_merge_policy_baselines_pass(
    tmp_path, merge_types, expected_rows
):
    directory = rx.realistic_frozen_directory(tmp_path)
    document = rx.receptor_bundle_document()
    document["mk_prep"]["merge_these_atom_types"] = merge_types
    raw = rx.bundle_bytes(document)
    protocol, template_bytes = rx.bind_template_protocol(
        fx.residue_protocol(), document, raw
    )
    inputs, _, _ = rx.recomputed_inputs(
        directory, protocol, fx.rule_bytes(), template_bytes
    )
    prepared = prepare_receptor(directory, **inputs)
    assert prepared.status == "prepared", prepared.problems
    mapping_result = build_mapping_for_bytes(
        baseline=SimpleNamespace(directory=directory, inputs=inputs),
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
    )
    assert mapping_result.status == "mapped", mapping_result.problems
    assert mapping_result.record["atom_counts"]["pdb_rows"] == expected_rows
    assert mapping_result.record["atom_counts"]["pdbqt_rows"] == expected_rows
    result = rc.cross_check_receptor_outputs(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        mapping=mapping_result.record,
        **inputs,
    )
    record = _assert_consistent(result)
    assert result.status == "passed"
    assert result.problems == ()
    assert all(
        record["checks"][name]["verdict"] == "passed"
        for name in rc.CROSS_CHECK_NAMES
    )
    assert record["checks"]["atom_counts"]["evidence"]["pdb_rows"] == expected_rows
    assert record["checks"]["atom_counts"]["evidence"]["pdbqt_rows"] == expected_rows


@pytest.mark.parametrize(
    "bad_mapping",
    ["not-a-mapping", [1, 2], {"schema_version": "1.0"}],
    ids=["string", "list", "schema-invalid"],
)
def test_invalid_mapping_shape_raises_input_error(baseline, tmp_path, bad_mapping):
    with pytest.raises(InputError):
        rc.cross_check_receptor_outputs(
            tmp_path / "must-not-be-read",
            pdb_bytes=baseline.prepared.pdb,
            pdbqt_bytes=baseline.prepared.pdbqt,
            mapping=bad_mapping,
            **baseline.inputs,
        )


def test_mapping_nonfinite_number_raises_input_error(baseline):
    mapping = copy.deepcopy(baseline.mapping)
    mapping["mappings"][0]["source_coord"]["x"] = float("nan")
    with pytest.raises(InputError):
        run_crosscheck(baseline, mapping=mapping)


@pytest.mark.parametrize(
    "mutator",
    [
        lambda prep: cx.remove_final_end(prep.pdb),
        lambda prep: cx.insert_ter_record(prep.pdb),
        lambda prep: (prep.pdb, cx.prepend_root(prep.pdbqt)),
    ],
    ids=["missing-end", "ter-garbage", "pdbqt-root"],
)
def test_unreadable_output_bytes_are_not_evaluable(baseline, mutator):
    changed = mutator(baseline.prepared)
    if isinstance(changed, bytes):
        pdb_bytes, pdbqt_bytes = changed, baseline.prepared.pdbqt
    else:
        pdb_bytes, pdbqt_bytes = changed
    result = run_crosscheck(
        baseline, pdb_bytes=pdb_bytes, pdbqt_bytes=pdbqt_bytes
    )
    record = _assert_consistent(result)
    assert result.status == "not_evaluable"
    assert record["reason_codes"] == ["output_bytes_unreadable"]
    for name in rc.CROSS_CHECK_NAMES:
        assert record["checks"][name]["verdict"] == "not_evaluable"
        assert record["checks"][name]["reason_codes"] == ["output_bytes_unreadable"]
        assert record["checks"][name]["differences"] == []
    assert record["coordinates"]["verdict"] == "not_evaluable"
    assert record["coordinates"]["reason_codes"] == ["output_bytes_unreadable"]
    assert record["coordinates"]["max_source_to_pdb_angstrom"] is None
    assert record["coordinates"]["max_source_to_pdbqt_angstrom"] is None
    assert record["coordinates"]["max_pdb_to_pdbqt_angstrom"] is None
    assert record["coordinates"]["declared_source_tolerance_angstrom"] == (
        baseline.inputs["protocol"]["tolerances"]["prepared_coordinate_angstrom"]
    )
    assert record["coordinates"]["declared_output_tolerance_angstrom"] == (
        baseline.inputs["protocol"]["tolerances"]["receptor_output_coordinate_angstrom"]
    )
    assert len(result.problems) == len(rc.CROSS_CHECK_NAMES) + 1
    assert result.problems[0] == "source_heavy_atom_bijection: output_bytes_unreadable"
    assert result.problems[-1] == "coordinates: output_bytes_unreadable"


def test_template_bundle_failure_returns_failed_record_not_internal_exception(baseline):
    kwargs = dict(baseline.inputs)
    kwargs["template_bytes"] = b"{}"
    result = rc.cross_check_receptor_outputs(
        baseline.directory,
        pdb_bytes=baseline.prepared.pdb,
        pdbqt_bytes=baseline.prepared.pdbqt,
        mapping=baseline.mapping,
        **kwargs,
    )
    record = _assert_consistent(result)
    assert result.status == "failed"
    assert record["checks"]["template_identity"]["verdict"] == "failed"
    assert "template_identity_mismatch" in record[
        "checks"
    ]["template_identity"]["reason_codes"]
    for name in rc.CROSS_CHECK_NAMES:
        if name != "template_identity":
            assert record["checks"][name]["verdict"] == "not_evaluable"
            assert record["checks"][name]["reason_codes"] == ["mapping_failed"]
    assert result.problems
    assert "template_identity: template_identity_mismatch" in result.problems


def test_upstream_blocked_decisions_return_not_evaluable(tmp_path, baseline):
    spec = fx.with_residue_changes(
        fx.BASE_SPEC, "A", 4, omit_atoms=("SG",)
    )
    directory = rx.realistic_frozen_directory(tmp_path, spec=spec)
    document = rx.receptor_bundle_document()
    raw = rx.bundle_bytes(document)
    protocol, template_bytes = rx.bind_template_protocol(
        fx.residue_protocol(), document, raw
    )
    inputs, component, residue = rx.recomputed_inputs(
        directory, protocol, fx.rule_bytes(), template_bytes
    )
    assert residue.status == "blocked"
    assert component.status == "decided"
    result = rc.cross_check_receptor_outputs(
        directory,
        pdb_bytes=baseline.prepared.pdb,
        pdbqt_bytes=baseline.prepared.pdbqt,
        mapping=baseline.mapping,
        component_candidate=inputs["component_candidate"],
        residue_candidate=inputs["residue_candidate"],
        pdb_id=inputs["pdb_id"],
        accession=inputs["accession"],
        assembly_id=inputs["assembly_id"],
        receptor_id=inputs["receptor_id"],
        protocol=inputs["protocol"],
        rule_bytes=inputs["rule_bytes"],
        component_classes=inputs["component_classes"],
        control_comp_id=inputs["control_comp_id"],
        control_label_asym_id=inputs["control_label_asym_id"],
        template_bytes=inputs["template_bytes"],
    )
    record = _assert_consistent(result)
    assert result.status == "not_evaluable"
    assert record["reason_codes"] == ["mapping_failed"]
    assert all(
        record["checks"][name]["verdict"] == "not_evaluable"
        for name in rc.CROSS_CHECK_NAMES
    )
    assert record["coordinates"]["max_source_to_pdb_angstrom"] is None
    assert len(result.problems) == len(rc.CROSS_CHECK_NAMES) + 1
    assert all(problem.endswith(": mapping_failed") for problem in result.problems)


def test_frozen_structure_hash_drift_raises_input_error(tmp_path, baseline):
    directory = tmp_path / "drifted"
    shutil.copytree(baseline.directory, directory)
    structure = next(directory.rglob("9ZZZ.cif"))
    structure.write_bytes(structure.read_bytes() + b"\n# drift\n")
    with pytest.raises(InputError):
        rc.cross_check_receptor_outputs(
            directory,
            pdb_bytes=baseline.prepared.pdb,
            pdbqt_bytes=baseline.prepared.pdbqt,
            mapping=baseline.mapping,
            **baseline.inputs,
        )


def test_pre_io_input_errors(baseline, tmp_path):
    missing = tmp_path / "not-present"
    base_kwargs = dict(baseline.inputs)
    with pytest.raises(InputError):
        rc.cross_check_receptor_outputs(
            missing,
            pdb_bytes=baseline.prepared.pdb,
            pdbqt_bytes=baseline.prepared.pdbqt,
            mapping=baseline.mapping,
            **{**base_kwargs, "receptor_id": "not-a-receptor"},
        )
    with pytest.raises(InputError):
        rc.cross_check_receptor_outputs(
            missing,
            pdb_bytes=b"",
            pdbqt_bytes=baseline.prepared.pdbqt,
            mapping=baseline.mapping,
            **base_kwargs,
        )
    with pytest.raises(InputError):
        rc.cross_check_receptor_outputs(
            missing,
            pdb_bytes="text",
            pdbqt_bytes=baseline.prepared.pdbqt,
            mapping=baseline.mapping,
            **base_kwargs,
        )
    no_template = copy.deepcopy(base_kwargs["protocol"])
    no_template["preparation"]["receptor"]["receptor_template_rule"] = None
    with pytest.raises(InputError):
        rc.cross_check_receptor_outputs(
            missing,
            pdb_bytes=baseline.prepared.pdb,
            pdbqt_bytes=baseline.prepared.pdbqt,
            mapping=baseline.mapping,
            **{**base_kwargs, "protocol": no_template},
        )
    bad_protocol = copy.deepcopy(base_kwargs["protocol"])
    del bad_protocol["tolerances"]["receptor_output_coordinate_angstrom"]
    with pytest.raises(InputError):
        rc.cross_check_receptor_outputs(
            missing,
            pdb_bytes=baseline.prepared.pdb,
            pdbqt_bytes=baseline.prepared.pdbqt,
            mapping=baseline.mapping,
            **{**base_kwargs, "protocol": bad_protocol},
        )
