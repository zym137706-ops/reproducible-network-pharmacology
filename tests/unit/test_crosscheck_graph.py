"""Internal consistency tests for cross-check graph-family evidence."""

from __future__ import annotations

import copy
from types import SimpleNamespace

import pytest
from test_crosscheck import evaluate, make_case

from rnp.docking._crosscheck_graph import problems

LOCATION = "cross_check[graph]"


def _report(smiles: str) -> dict:
    return evaluate(make_case(smiles))


def _compare(case, rebuild) -> dict:
    return evaluate(
        SimpleNamespace(
            protocol=case.protocol,
            preparation=case.preparation,
            mapping=case.mapping,
            rebuild=rebuild,
        )
    )


def _mutated_rebuild(case, mutate):
    record = copy.deepcopy(case.rebuild.record)
    mutate(record)
    return SimpleNamespace(
        status=case.rebuild.status,
        reason_codes=case.rebuild.reason_codes,
        record=record,
        molecule=None,
    )


def _has_problem(found: list[str], *fragments: str) -> bool:
    return any(all(fragment in problem for fragment in fragments) for problem in found)


@pytest.mark.parametrize("smiles", ["CC", "c1ccccc1", "C[C@H](O)F", "C/C=C/C"])
def test_passing_registered_reports_are_accepted(smiles):
    assert problems(_report(smiles), LOCATION) == []


def test_frozen_control_with_null_source_evidence_is_accepted():
    case = make_case("CC")
    record = case.preparation.record
    record["ligand_source"] = {
        "kind": "frozen_control",
        "pdb_id": "9ZZZ",
        "control_comp_id": "LIG",
        "control_label_asym_id": "A",
        "structure_file_sha256": "0" * 64,
    }
    native = case.mapping.counts
    record["native_control"] = {
        "heavy_atom_count": native["sdf_heavy_atoms"],
        "hydrogen_atom_count": native["merged_hydrogens"],
        "component_net_charge": 0,
        "reference_stereo_status": "none_present",
        "start_conformer_rmsd_angstrom": 0.1,
    }

    report = evaluate(case)

    assert report["status"] == "passed"
    assert report["checks"]["heavy_atom_graph_match"]["evidence"]["source"] is None
    assert report["checks"]["stereochemistry_match"]["evidence"]["source"] is None
    assert report["checks"]["stereochemistry_match"]["evidence"]["source_undeclared"] is None
    assert problems(report, LOCATION) == []


@pytest.mark.parametrize(
    "smiles,mutate",
    [
        ("CC", lambda record: record["molecule"]["atoms"][1].update(element="O")),
        ("CCC", lambda record: record["structure"]["torsion_tree"].update(
            branches=[{"parent": 0, "first": 2, "atoms": [2]}], torsdof=1
        )),
        ("CC", lambda record: record["molecule"]["bonds"][0].update(bond_type="double")),
        ("c1ccccc1", lambda record: record["molecule"]["atoms"][0].update(aromatic=False)),
        (
            "C[C@H](O)F",
            lambda record: record["molecule"]["stereo_elements"][0].update(declared="S"),
        ),
    ],
    ids=["heavy-element", "torsion-edge", "bond-type", "aromatic-flag", "stereo-label"],
)
def test_legitimate_failed_reports_are_not_rejected(smiles, mutate):
    case = make_case(smiles)
    report = _compare(case, _mutated_rebuild(case, mutate))

    assert report["status"] == "failed"
    assert problems(report, LOCATION) == []


def test_legitimate_not_evaluable_report_is_not_rejected():
    case = make_case("C[C@H](O)F")
    record = copy.deepcopy(case.preparation.record)
    record["stereo_preservation"]["status"] = "not_assessed"
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    report = evaluate(
        SimpleNamespace(
            protocol=case.protocol,
            preparation=preparation,
            mapping=case.mapping,
            rebuild=case.rebuild,
        )
    )

    assert report["checks"]["stereochemistry_match"]["verdict"] == "not_evaluable"
    assert problems(report, LOCATION) == []

    structure = copy.deepcopy(case.rebuild.record["structure"])
    rebuild_record = copy.deepcopy(case.rebuild.record)
    rebuild_record.update(
        status="insufficient_information",
        reason_codes=["missing_pdbqt_remark"],
        structure=structure,
        molecule=None,
    )
    insufficient = SimpleNamespace(
        status="insufficient_information",
        reason_codes=("missing_pdbqt_remark",),
        record=rebuild_record,
        molecule=None,
    )
    report = _compare(case, insufficient)
    assert report["status"] == "not_evaluable"
    assert problems(report, LOCATION) == []


def test_out_of_range_indices_in_each_graph_family_are_rejected():
    case = make_case("c1ccccc1")
    report = evaluate(case)
    n_sdf = report["checks"]["atom_counts_match"]["evidence"]["sdf"]["atoms"]

    heavy = copy.deepcopy(report)
    heavy["checks"]["heavy_atom_graph_match"]["evidence"]["sdf"][
        "heavy_bonds_by_sdf_index"
    ][0] = [0, n_sdf]
    found = problems(heavy, LOCATION)
    assert _has_problem(found, "heavy_atom_graph_match", "outside")

    bonds = copy.deepcopy(report)
    bonds["checks"]["bond_orders_match"]["evidence"]["rebuilt"][
        "bonds_by_sdf_index"
    ][0]["atoms"] = [0, n_sdf]
    found = problems(bonds, LOCATION)
    assert _has_problem(found, "bond_orders_match", "outside")

    aromatic = copy.deepcopy(report)
    aromatic["checks"]["aromaticity_match"]["evidence"]["sdf"][
        "aromatic_atoms_by_sdf_index"
    ][-1] = n_sdf
    found = problems(aromatic, LOCATION)
    assert _has_problem(found, "aromaticity_match", "outside")

    stereo = copy.deepcopy(report)
    stereo["checks"]["stereochemistry_match"]["evidence"]["sdf"][
        "perceived_atoms_by_sdf_index"
    ] = [[n_sdf, "R"]]
    found = problems(stereo, LOCATION)
    assert _has_problem(found, "stereochemistry_match", "outside")


def test_forged_pass_with_disagreeing_graph_families_is_rejected():
    heavy_report = _report("CCC")
    heavy = heavy_report["checks"]["heavy_atom_graph_match"]["evidence"]["rebuilt"]
    heavy["heavy_bonds_by_sdf_index"] = [[0, 1], [0, 2]]
    assert _has_problem(
        problems(heavy_report, LOCATION),
        "heavy_atom_graph_match.verdict",
        "expected 'failed'",
    )

    bonds = _report("CC")
    bonds["checks"]["bond_orders_match"]["evidence"]["rebuilt"]["bonds_by_sdf_index"][0][
        "bond_type"
    ] = "double"
    assert _has_problem(
        problems(bonds, LOCATION),
        "bond_orders_match.verdict",
        "expected 'failed'",
    )

    aromatic = _report("c1ccccc1")
    rebuilt_aromatic = aromatic["checks"]["aromaticity_match"]["evidence"]["rebuilt"]
    rebuilt_aromatic["aromatic_atoms_by_sdf_index"] = [0, 1, 2, 3, 4]
    rebuilt_aromatic["aromatic_atoms"] = 5
    assert _has_problem(
        problems(aromatic, LOCATION),
        "aromaticity_match.verdict",
        "expected 'failed'",
    )

    ad4 = _report("c1ccccc1")
    ad4["checks"]["aromaticity_match"]["evidence"]["ad4_aromatic_carbons"][
        "atoms_by_sdf_index"
    ] = [0, 1, 2, 3, 4, 6]
    assert _has_problem(
        problems(ad4, LOCATION),
        "aromaticity_match.verdict",
        "expected 'failed'",
    )

    stereo = _report("C[C@H](O)F")
    rebuilt_stereo = stereo["checks"]["stereochemistry_match"]["evidence"]["rebuilt"]
    rebuilt_stereo["declared_atoms_by_sdf_index"][0][1] = "S"
    assert _has_problem(
        problems(stereo, LOCATION),
        "stereochemistry_match.verdict",
        "expected 'failed'",
    )


def test_aromatic_bond_endpoints_must_be_listed_aromatic_atoms():
    report = _report("c1ccccc1")
    aromatic = report["checks"]["aromaticity_match"]["evidence"]["sdf"]
    aromatic["aromatic_atoms_by_sdf_index"] = [0, 1, 2, 3, 4]
    aromatic["aromatic_atoms"] = 5

    found = problems(report, LOCATION)

    assert _has_problem(
        found,
        "aromatic_bonds_by_sdf_index",
        "absent from the SDF aromatic atom set",
    )


def test_aromatic_and_torsion_tables_must_agree_with_bond_table():
    report = _report("c1ccccc1")
    report["checks"]["bond_orders_match"]["evidence"]["sdf"]["bonds_by_sdf_index"][0][
        "bond_type"
    ] = "single"

    found = problems(report, LOCATION)

    assert _has_problem(
        found,
        "aromaticity_match",
        "aromatic_bonds_by_sdf_index",
        "expected",
    )

    report = _report("CCC")
    tree = report["checks"]["heavy_atom_graph_match"]["evidence"]["torsion_tree"]
    tree.update(branch_count=1, branch_edges_by_sdf_index=[[0, 2]])
    found = problems(report, LOCATION)
    assert _has_problem(
        found,
        "torsion_tree",
        "absent from the SDF bond table for a passed check",
    )


def test_stereo_endpoints_and_source_undeclared_records_are_checked():
    report = _report("C[C@H](O)F")
    stereo = report["checks"]["stereochemistry_match"]["evidence"]
    stereo["sdf"]["perceived_bonds_by_sdf_index"] = [[2, 1, "STEREOE"]]
    found = problems(report, LOCATION)
    assert _has_problem(found, "perceived_bonds_by_sdf_index", "expected endpoints a < b")

    report = _report("CC(O)F")
    stereo = report["checks"]["stereochemistry_match"]["evidence"]
    stereo["source_undeclared"] = [[3, "R"]]
    found = problems(report, LOCATION)
    assert _has_problem(found, "source_undeclared", "absent from the SDF perceived atoms")


def test_mapping_hydrogen_count_and_stereo_status_are_cross_checked():
    report = _report("CC")
    report["checks"]["bond_orders_match"]["evidence"]["sdf"][
        "bonds_to_merged_hydrogens"
    ] = 5
    assert _has_problem(
        problems(report, LOCATION),
        "bonds_to_merged_hydrogens",
        "merged_hydrogens",
    )

    report = _report("C[C@H](O)F")
    report["checks"]["stereochemistry_match"]["evidence"]["record"]["status"] = "changed"
    assert _has_problem(
        problems(report, LOCATION),
        "stereochemistry_match.verdict",
        "expected 'failed'",
    )


def test_passed_checks_require_complete_graph_evidence():
    report = _report("CCC")
    source = report["checks"]["heavy_atom_graph_match"]["evidence"]["source"]
    source["heavy_bonds_by_source_index"] = [[0, 1]]
    source["heavy_bonds"] = 1
    assert _has_problem(
        problems(report, LOCATION),
        "heavy_atom_graph_match.verdict",
        "expected 'failed'",
    )

    report = _report("CCC")
    report["checks"]["heavy_atom_graph_match"]["evidence"]["torsion_tree"] = None
    report["rebuild"]["structure_present"] = False
    assert _has_problem(
        problems(report, LOCATION),
        "heavy_atom_graph_match.verdict",
        "torsion tree evidence",
    )

    report = _report("c1ccccc1")
    report["checks"]["aromaticity_match"]["evidence"]["ad4_aromatic_carbons"] = None
    report["rebuild"]["structure_present"] = False
    assert _has_problem(
        problems(report, LOCATION),
        "aromaticity_match.verdict",
        "AD4 aromatic carbon evidence",
    )

