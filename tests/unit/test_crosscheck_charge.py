"""Charge arithmetic, model-deviation and verdict checks for M3.3.5 reports."""

from __future__ import annotations

import copy
from types import SimpleNamespace

import test_crosscheck as fixture

from rnp.config import validate_document
from rnp.docking._crosscheck_charge import problems


def _assert_clean(report):
    assert problems(report, "case") == []


def _assert_problem(report, fragment):
    found = problems(report, "case")
    assert any(fragment in problem for problem in found), found
    assert all(problem.startswith("case: ") for problem in found)


def _rebuild_variant(case, status, reason_codes, structure, molecule):
    record = copy.deepcopy(case.rebuild.record)
    record["structure"] = structure
    record["molecule"] = molecule
    record["status"] = status
    record["reason_codes"] = list(reason_codes)
    rebuild = SimpleNamespace(
        status=status, reason_codes=tuple(reason_codes), record=record, molecule=None
    )
    variant = SimpleNamespace(
        protocol=case.protocol,
        preparation=case.preparation,
        mapping=case.mapping,
        rebuild=rebuild,
    )
    return fixture.evaluate(variant)


def _as_frozen(report):
    frozen = copy.deepcopy(report)
    frozen["ligand_source"] = {
        "kind": "frozen_control",
        "pdb_id": "9ZZZ",
        "control_comp_id": "LIG",
        "control_label_asym_id": "L",
        "structure_file_sha256": "a" * 64,
    }
    frozen["checks"]["formal_charges_match"]["evidence"]["source"][
        "charged_atoms_by_source_index"
    ] = None
    validate_document(frozen, "dock_cross_check", "frozen report")
    return frozen


def test_accepts_passing_failed_and_not_evaluable_synthetic_reports():
    passing = fixture.evaluate(fixture.make_case("CC"))
    _assert_clean(passing)

    zero_protocol = copy.deepcopy(fixture.make_case("CC").protocol)
    zero_protocol["preparation"]["meeko"]["charge_model"] = "zero"
    zero_neutral = fixture.evaluate(fixture.make_case("CC", protocol=zero_protocol))
    zero_charged = fixture.evaluate(
        fixture.make_case("CC(=O)[O-]", protocol=zero_protocol)
    )
    assert zero_charged["checks"]["partial_charges_valid"]["verdict"] == "passed"
    assert zero_charged["checks"]["partial_charges_valid"]["evidence"]["model"][
        "model_sum"
    ] == 0.0
    assert zero_charged["checks"]["partial_charges_valid"]["evidence"][
        "net_deviation_from_formal_charge"
    ] == 1.0

    partial_failed = fixture.evaluate(
        fixture.make_case("CC", written_charge={0: 0.01})
    )
    assert partial_failed["checks"]["partial_charges_valid"]["verdict"] == "failed"

    case = fixture.make_case("CC")
    record = copy.deepcopy(case.preparation.record)
    record["net_charge"] = 1
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    formal_failed = fixture.evaluate(
        SimpleNamespace(
            protocol=case.protocol,
            preparation=preparation,
            mapping=case.mapping,
            rebuild=case.rebuild,
        )
    )
    assert formal_failed["checks"]["formal_charges_match"]["verdict"] == "failed"

    model_unavailable = fixture.evaluate(fixture.make_case("[Mg]"))
    assert (
        model_unavailable["checks"]["partial_charges_valid"]["verdict"]
        == "not_evaluable"
    )

    insufficient = _rebuild_variant(
        case,
        "insufficient_information",
        ["missing_pdbqt_remark"],
        copy.deepcopy(case.rebuild.record["structure"]),
        None,
    )
    assert insufficient["checks"]["formal_charges_match"]["verdict"] == "not_evaluable"
    assert insufficient["checks"]["partial_charges_valid"]["verdict"] == "passed"

    failed_with_structure = _rebuild_variant(
        case,
        "failed",
        ["stereo_conflict"],
        copy.deepcopy(case.rebuild.record["structure"]),
        None,
    )
    assert failed_with_structure["checks"]["formal_charges_match"]["verdict"] == "failed"
    assert failed_with_structure["checks"]["partial_charges_valid"]["verdict"] == "passed"

    failed_without_structure = _rebuild_variant(
        case,
        "failed",
        ["pdbqt_reconstruction_mismatch"],
        None,
        None,
    )
    assert failed_without_structure["checks"]["partial_charges_valid"]["verdict"] == "failed"

    for report in (
        passing,
        zero_neutral,
        zero_charged,
        partial_failed,
        formal_failed,
        model_unavailable,
        insufficient,
        failed_with_structure,
        failed_without_structure,
    ):
        _assert_clean(report)


def test_accepts_frozen_declared_change_and_registered_hidden_atom_mismatch():
    passing = fixture.evaluate(fixture.make_case("CC"))
    frozen = _as_frozen(passing)
    _assert_clean(frozen)

    declared_change = copy.deepcopy(frozen)
    charges = declared_change["checks"]["formal_charges_match"]["evidence"]
    charges["source"]["net_charge"] = None
    charges["record"]["net_charge_change_declared"] = True
    validate_document(declared_change, "dock_cross_check", "declared change report")
    _assert_clean(declared_change)

    hidden_mismatch = copy.deepcopy(passing)
    formal = hidden_mismatch["checks"]["formal_charges_match"]
    formal["evidence"]["source"]["charged_atoms_by_source_index"] = [[0, 1], [1, -1]]
    formal["verdict"] = "failed"
    formal["reason_codes"] = ["pdbqt_reconstruction_mismatch"]
    formal["differences"] = ["source vs sdf: charged atoms [[0, 1], [1, -1]] vs []"]
    hidden_mismatch["status"] = "failed"
    hidden_mismatch["reason_codes"] = ["pdbqt_reconstruction_mismatch"]
    validate_document(hidden_mismatch, "dock_cross_check", "hidden mismatch report")
    _assert_clean(hidden_mismatch)


def test_formal_charge_arithmetic_and_shape_counterexamples():
    passing = fixture.evaluate(fixture.make_case("CC"))

    bad_sum = copy.deepcopy(passing)
    bad_sum["checks"]["formal_charges_match"]["evidence"]["sdf"][
        "charged_atoms_by_sdf_index"
    ] = [[0, 1]]
    _assert_problem(bad_sum, "differs from the sum of the charged atoms")

    duplicate = copy.deepcopy(passing)
    duplicate["checks"]["formal_charges_match"]["evidence"]["sdf"][
        "charged_atoms_by_sdf_index"
    ] = [[0, 1], [0, -1]]
    _assert_problem(duplicate, "duplicate atom index")

    out_of_range = copy.deepcopy(passing)
    out_of_range["checks"]["formal_charges_match"]["evidence"]["sdf"][
        "charged_atoms_by_sdf_index"
    ] = [[99, 1], [100, -1]]
    _assert_problem(out_of_range, "outside the SDF atom range")

    missing_rebuilt = copy.deepcopy(passing)
    missing_rebuilt["checks"]["formal_charges_match"]["evidence"]["rebuilt"] = None
    _assert_problem(missing_rebuilt, "rebuild.molecule_present is true")

    frozen_source_atoms = copy.deepcopy(_as_frozen(passing))
    frozen_source_atoms["checks"]["formal_charges_match"]["evidence"]["source"][
        "charged_atoms_by_source_index"
    ] = []
    _assert_problem(frozen_source_atoms, "expected null for a frozen control")


def test_formal_charge_verdict_counterexamples_respect_comparison_rules():
    passing = fixture.evaluate(fixture.make_case("CC"))

    bad_record_net = copy.deepcopy(passing)
    bad_record_net["checks"]["formal_charges_match"]["evidence"]["record"][
        "net_charge"
    ] = 1
    _assert_problem(bad_record_net, "checks.formal_charges_match.verdict")

    bad_rebuilt_atoms = copy.deepcopy(passing)
    bad_rebuilt_atoms["checks"]["formal_charges_match"]["evidence"]["rebuilt"][
        "charged_atoms_by_sdf_index"
    ] = [[0, 1]]
    _assert_problem(bad_rebuilt_atoms, "checks.formal_charges_match.verdict")

    frozen_null_undeclared = copy.deepcopy(_as_frozen(passing))
    frozen_null_undeclared["checks"]["formal_charges_match"]["evidence"]["source"][
        "net_charge"
    ] = None
    _assert_problem(frozen_null_undeclared, "checks.formal_charges_match.verdict")

    rebuilt_not_evaluable = copy.deepcopy(passing)
    formal = rebuilt_not_evaluable["checks"]["formal_charges_match"]
    formal["verdict"] = "not_evaluable"
    formal["reason_codes"] = ["missing_pdbqt_remark"]
    formal["differences"] = []
    _assert_problem(rebuilt_not_evaluable, "checks.formal_charges_match.verdict")

    frozen_failed_without_difference = copy.deepcopy(_as_frozen(passing))
    frozen_failed_without_difference["checks"]["formal_charges_match"]["verdict"] = "failed"
    _assert_problem(
        frozen_failed_without_difference, "checks.formal_charges_match.verdict"
    )


def test_partial_charge_arithmetic_and_model_deviation_counterexamples():
    passing = fixture.evaluate(fixture.make_case("CC"))

    bad_deviation = copy.deepcopy(passing)
    bad_deviation["checks"]["partial_charges_valid"]["evidence"][
        "net_deviation_from_formal_charge"
    ] = 0.001
    _assert_problem(bad_deviation, "net_deviation_from_formal_charge")

    bad_formal_charge = copy.deepcopy(passing)
    bad_formal_charge["checks"]["partial_charges_valid"]["evidence"][
        "formal_charge"
    ] = 1
    _assert_problem(bad_formal_charge, "partial_charges_valid.evidence.formal_charge")

    bad_sum_range = copy.deepcopy(passing)
    partial = bad_sum_range["checks"]["partial_charges_valid"]["evidence"]
    partial["min_charge"] = 1.0
    partial["max_charge"] = 1.0
    partial["sum_charge"] = 0.0
    partial["net_deviation_from_formal_charge"] = 0.0
    _assert_problem(bad_sum_range, "sum_charge")

    bad_bound = copy.deepcopy(passing)
    bad_bound["checks"]["partial_charges_valid"]["evidence"]["model"][
        "deviation_bound"
    ] = 0.001
    _assert_problem(bad_bound, "deviation_bound")

    bad_max_without_deviations = copy.deepcopy(passing)
    bad_max_without_deviations["checks"]["partial_charges_valid"]["evidence"]["model"][
        "max_abs_deviation"
    ] = 0.01
    _assert_problem(bad_max_without_deviations, "must be non-empty exactly when")

    failed = fixture.evaluate(fixture.make_case("CC", written_charge={0: 0.01}))
    inflated_max = copy.deepcopy(failed)
    inflated_max["checks"]["partial_charges_valid"]["evidence"]["model"][
        "max_abs_deviation"
    ] = 0.5
    _assert_problem(inflated_max, "largest listed deviation")

    sub_bound_entry = copy.deepcopy(failed)
    entry = sub_bound_entry["checks"]["partial_charges_valid"]["evidence"]["model"][
        "deviations"
    ][0]
    entry["expected"] = entry["written"]
    _assert_problem(sub_bound_entry, "does not exceed deviation_bound")

    bad_model_sum = copy.deepcopy(passing)
    bad_model_sum["checks"]["partial_charges_valid"]["evidence"]["model"][
        "model_sum"
    ] = 1.0
    _assert_problem(bad_model_sum, "model_sum")

    zero_protocol = copy.deepcopy(fixture.make_case("CC").protocol)
    zero_protocol["preparation"]["meeko"]["charge_model"] = "zero"
    zero_failed = fixture.evaluate(
        fixture.make_case("CC", protocol=zero_protocol, written_charge={0: 0.01})
    )
    bad_zero_expected = copy.deepcopy(zero_failed)
    bad_zero_expected["checks"]["partial_charges_valid"]["evidence"]["model"][
        "deviations"
    ][0]["expected"] = 0.008
    _assert_problem(bad_zero_expected, "expected charge must be 0.0")


def test_partial_charge_nonfinite_and_verdict_counterexamples():
    passing = fixture.evaluate(fixture.make_case("CC"))

    bad_nonfinite = copy.deepcopy(passing)
    partial = bad_nonfinite["checks"]["partial_charges_valid"]["evidence"]
    partial["non_finite_charges"] = [2, 1]
    _assert_problem(bad_nonfinite, "sorted unique atom indices")
    _assert_problem(bad_nonfinite, "outside the PDBQT atom range")

    nonfinite_sum = copy.deepcopy(passing)
    partial = nonfinite_sum["checks"]["partial_charges_valid"]["evidence"]
    partial["non_finite_charges"] = [0]
    _assert_problem(nonfinite_sum, "must be null without all charges finite")
    _assert_problem(nonfinite_sum, "checks.partial_charges_valid.verdict")

    clean_failed = copy.deepcopy(passing)
    check = clean_failed["checks"]["partial_charges_valid"]
    check["verdict"] = "failed"
    check["reason_codes"] = ["partial_charge_invalid"]
    check["differences"] = ["claimed failure"]
    _assert_problem(clean_failed, "checks.partial_charges_valid.verdict")

    failed_passed = fixture.evaluate(fixture.make_case("CC", written_charge={0: 0.01}))
    check = failed_passed["checks"]["partial_charges_valid"]
    check["verdict"] = "passed"
    check["reason_codes"] = []
    check["differences"] = []
    _assert_problem(failed_passed, "checks.partial_charges_valid.verdict")

    missing_model = fixture.evaluate(fixture.make_case("[Mg]"))
    check = missing_model["checks"]["partial_charges_valid"]
    check["verdict"] = "passed"
    check["reason_codes"] = []
    check["differences"] = []
    _assert_problem(missing_model, "checks.partial_charges_valid.verdict")

    case = fixture.make_case("CC")
    no_structure = _rebuild_variant(
        case,
        "failed",
        ["pdbqt_reconstruction_mismatch"],
        None,
        None,
    )
    check = no_structure["checks"]["partial_charges_valid"]
    check["verdict"] = "not_evaluable"
    check["reason_codes"] = ["partial_charge_invalid"]
    check["differences"] = []
    _assert_problem(no_structure, "checks.partial_charges_valid.verdict")
