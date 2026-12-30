"""Count, identity and coordinate relations of a schema-valid cross-check report."""

from __future__ import annotations

import copy
from types import SimpleNamespace

import pytest
from test_crosscheck import evaluate, make_case, mutated

from rnp.docking._crosscheck_counts import problems


def _preparation_report(case, record):
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    return evaluate(
        SimpleNamespace(
            protocol=case.protocol,
            preparation=preparation,
            mapping=case.mapping,
            rebuild=case.rebuild,
        )
    )


def _rebuild_report(case, status, codes, *, structure, molecule):
    record = copy.deepcopy(case.rebuild.record)
    if not structure:
        record["structure"] = None
    if not molecule:
        record["molecule"] = None
    record["status"] = status
    record["reason_codes"] = list(codes)
    rebuild = SimpleNamespace(
        status=status, reason_codes=tuple(codes), record=record, molecule=None
    )
    return evaluate(
        SimpleNamespace(
            protocol=case.protocol,
            preparation=case.preparation,
            mapping=case.mapping,
            rebuild=rebuild,
        )
    )


def _frozen_report():
    case = make_case("CC")
    record = copy.deepcopy(case.preparation.record)
    record["ligand_source"] = {
        "kind": "frozen_control",
        "pdb_id": "9ZZZ",
        "control_comp_id": "LIG",
        "control_label_asym_id": "A",
        "structure_file_sha256": "0" * 64,
    }
    record["source_structure"] = None
    record["native_control"] = {
        "heavy_atom_count": 2,
        "hydrogen_atom_count": 6,
        "component_net_charge": 0,
    }
    return _preparation_report(case, record)


def _evidence(report):
    return report["checks"]["atom_counts_match"]["evidence"]


def test_problems_accepts_registered_frozen_and_legal_outcome_states():
    case = make_case("CC")
    passed = evaluate(case)
    changed = copy.deepcopy(case.preparation.record)
    changed["explicit_hydrogen_count"] -= 1
    failed_counts = _preparation_report(case, changed)
    insufficient = _rebuild_report(
        case,
        "insufficient_information",
        ["missing_pdbqt_remark"],
        structure=True,
        molecule=False,
    )
    failed_with_structure = _rebuild_report(
        case,
        "failed",
        ["stereo_conflict"],
        structure=True,
        molecule=False,
    )
    failed_without_structure = _rebuild_report(
        case,
        "failed",
        ["pdbqt_reconstruction_mismatch"],
        structure=False,
        molecule=False,
    )
    charge_not_evaluable = evaluate(make_case("[Mg]"))
    coordinate_failure = evaluate(
        mutated(
            case,
            lambda record: record["structure"]["atoms"][0].update(
                x=round(record["structure"]["atoms"][0]["x"] + 0.01, 3)
            ),
        )
    )

    assert failed_counts["checks"]["atom_counts_match"]["verdict"] == "failed"
    assert insufficient["checks"]["atom_counts_match"]["verdict"] == "not_evaluable"
    assert failed_with_structure["checks"]["atom_counts_match"]["verdict"] == "failed"
    assert failed_without_structure["coordinates"]["verdict"] == "failed"
    assert failed_without_structure["coordinates"]["compared_atoms"] == 0
    assert charge_not_evaluable["checks"]["atom_counts_match"]["verdict"] == "passed"
    assert coordinate_failure["coordinates"]["verdict"] == "failed"
    for report in (
        passed,
        _frozen_report(),
        failed_counts,
        insufficient,
        failed_with_structure,
        failed_without_structure,
        charge_not_evaluable,
        coordinate_failure,
    ):
        assert problems(report, "cross_check") == []


@pytest.mark.parametrize(
    "field", ("source_heavy_atoms", "sdf_heavy_atoms", "pdbqt_heavy_atoms")
)
def test_mapping_heavy_counts_must_agree(field):
    report = evaluate(make_case("CC"))
    _evidence(report)["mapping"][field] += 1
    issues = problems(report, "report")
    assert any(
        issue.startswith("report: ") and field in issue and "must be equal" in issue
        for issue in issues
    )


@pytest.mark.parametrize(
    ("field", "expected"),
    (
        ("rows", "mapping: rows does not equal"),
        ("sdf_atoms", "mapping.sdf_atoms"),
        ("pdbqt_atoms", "mapping.pdbqt_atoms"),
    ),
)
def test_mapping_counts_must_satisfy_their_own_identities(field, expected):
    report = evaluate(make_case("CC"))
    _evidence(report)["mapping"][field] += 1
    assert any(expected in issue for issue in problems(report, "report"))


@pytest.mark.parametrize(
    ("path", "expected"),
    (
        (("sdf", "atoms"), "evidence.sdf.atoms"),
        (("pdbqt", "atoms"), "evidence.pdbqt.atoms"),
        (("rebuilt", "atom_count"), "evidence.rebuilt.atom_count"),
        (("rebuilt", "hydrogen_atoms"), "evidence.rebuilt.hydrogen_atoms"),
    ),
)
def test_party_internal_count_identities(path, expected):
    report = evaluate(make_case("CC"))
    target = _evidence(report)
    for key in path[:-1]:
        target = target[key]
    target[path[-1]] += 1
    assert any(expected in issue for issue in problems(report, "report"))


def test_identity_rows_must_match_the_evidence_and_fixed_shape():
    passed = evaluate(make_case("CC"))

    wrong_equal = copy.deepcopy(passed)
    _evidence(wrong_equal)["identities"][0]["equal"] = False
    assert any(
        "identities[sdf_atoms].equal" in issue
        for issue in problems(wrong_equal, "report")
    )

    wrong_value = copy.deepcopy(passed)
    _evidence(wrong_value)["identities"][0]["parties"][0]["value"] = 99
    assert any(
        "identities[sdf_atoms].sdf" in issue
        for issue in problems(wrong_value, "report")
    )

    wrong_order = copy.deepcopy(passed)
    _evidence(wrong_order)["identities"][0]["parties"].reverse()
    assert any(
        "identities[sdf_atoms].parties" in issue
        for issue in problems(wrong_order, "report")
    )

    missing = copy.deepcopy(passed)
    _evidence(missing)["identities"].pop()
    assert any(
        "expected the fixed identity order" in issue
        for issue in problems(missing, "report")
    )


def test_atom_counts_verdict_must_follow_the_evidence_and_rebuild_status():
    case = make_case("CC")
    claim_passed = evaluate(case)
    evidence = _evidence(claim_passed)
    evidence["record"]["explicit_hydrogen_count"] = 5
    for entry in evidence["identities"]:
        for party in entry["parties"]:
            if party["party"] == "record":
                party["value"] = 5
        if entry["name"] == "sdf_hydrogens":
            entry["equal"] = False
    issues = problems(claim_passed, "report")
    assert any(
        "checks.atom_counts_match.verdict" in issue and "'failed'" in issue
        for issue in issues
    )

    claim_failed = copy.deepcopy(_preparation_report(case, {
        **copy.deepcopy(case.preparation.record),
        "explicit_hydrogen_count": 5,
    }))
    evidence = _evidence(claim_failed)
    evidence["record"]["explicit_hydrogen_count"] = 6
    for entry in evidence["identities"]:
        for party in entry["parties"]:
            if party["party"] == "record":
                party["value"] = 6
        if entry["name"] == "sdf_hydrogens":
            entry["equal"] = True
    issues = problems(claim_failed, "report")
    assert any(
        "checks.atom_counts_match.verdict" in issue and "'passed'" in issue
        for issue in issues
    )


def test_hydrogen_bookkeeping_indices_and_mismatch_values():
    case = make_case("CC")
    legal = evaluate(
        mutated(case, lambda record: record["molecule"]["atoms"][0].update(merged_hydrogens=2))
    )
    assert _evidence(legal)["hydrogen_bookkeeping_mismatches"]
    assert problems(legal, "report") == []

    out_of_range = copy.deepcopy(legal)
    _evidence(out_of_range)["hydrogen_bookkeeping_mismatches"][0]["pdbqt_atom_index"] = 99
    assert any(
        "pdbqt_atom_index: 99 is outside 0..1" in issue
        for issue in problems(out_of_range, "report")
    )

    not_a_mismatch = copy.deepcopy(legal)
    entry = _evidence(not_a_mismatch)["hydrogen_bookkeeping_mismatches"][0]
    entry["rebuilt_hydrogens"] = entry["mapping_hydrogens"]
    assert any(
        "mapping_hydrogens and rebuilt_hydrogens are equal" in issue
        for issue in problems(not_a_mismatch, "report")
    )


def test_coordinate_count_and_worst_atom_indices():
    passed = evaluate(make_case("CC"))

    count = copy.deepcopy(passed)
    count["coordinates"]["compared_atoms"] = 3
    assert any(
        "coordinates.compared_atoms: expected 2 from the mapping" in issue
        for issue in problems(count, "report")
    )

    pdbqt_atom = copy.deepcopy(passed)
    pdbqt_atom["coordinates"]["max_deviation_atoms"]["pdbqt_atom_index"] = 2
    assert any(
        "max_deviation_atoms.pdbqt_atom_index: 2 is outside 0..1" in issue
        for issue in problems(pdbqt_atom, "report")
    )

    sdf_atom = copy.deepcopy(passed)
    sdf_atom["coordinates"]["max_deviation_atoms"]["sdf_atom_index"] = 8
    assert any(
        "max_deviation_atoms.sdf_atom_index: 8 is outside 0..7" in issue
        for issue in problems(sdf_atom, "report")
    )


def test_coordinate_verdict_requires_consistent_deviation_fields():
    case = make_case("CC")
    failed = evaluate(
        mutated(
            case,
            lambda record: record["structure"]["atoms"][0].update(
                x=round(record["structure"]["atoms"][0]["x"] + 0.01, 3)
            ),
        )
    )
    missing_atom = copy.deepcopy(failed)
    missing_atom["coordinates"]["max_deviation_atoms"] = None
    assert any(
        "max_deviation_atoms: expected an index pair" in issue
        for issue in problems(missing_atom, "report")
    )

    wrong_count = copy.deepcopy(failed)
    wrong_count["coordinates"]["compared_atoms"] = 1
    assert any(
        "coordinates.compared_atoms: expected 2 from the mapping" in issue
        for issue in problems(wrong_count, "report")
    )

    not_evaluable = copy.deepcopy(failed)
    not_evaluable["coordinates"].update(
        {
            "verdict": "not_evaluable",
            "reason_codes": ["coordinate_mismatch"],
            "differences": [],
        }
    )
    assert any(
        "not_evaluable comparison must have 0 compared atoms" in issue
        for issue in problems(not_evaluable, "report")
    )
