"""Cross-record evidence checks for M3.3.6.1 (synthetic fixtures, no Meeko)."""

from __future__ import annotations

import copy
from types import SimpleNamespace

import pytest
from test_crosscheck import evaluate, make_case

from rnp.docking import check_links, cross_check_record_problems
from rnp.docking._integration_evidence import problems
from rnp.docking.crosscheck import _compare_parties
from rnp.docking.ligand import conformer_id
from rnp.docking.mapping import AtomMapping
from rnp.docking.rebuild import rebuild_record_problems
from rnp.errors import InputError

LOCATION = "cross_check[synthetic]"


def _reconstruction(report: dict) -> dict:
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


def _valid_rebuild(case) -> dict:
    record = copy.deepcopy(case.rebuild.record)
    molecule = record["molecule"]
    record["remarks"] = {
        "smiles_present": True,
        "smiles_idx_present": True,
        "h_parent_present": bool(molecule["h_parent"]),
        "index_map_present": True,
        "smiles": molecule["smiles"],
        "smiles_atom_count": len(molecule["smiles_idx"]),
        "smiles_idx_pairs": len(molecule["smiles_idx"]),
        "h_parent_pairs": len(molecule["h_parent"]),
    }
    assert rebuild_record_problems(record) == []
    return record


def _linked_records(smiles: str = "CC") -> tuple[dict, dict]:
    case = make_case(smiles)
    cross = copy.deepcopy(evaluate(case))
    rebuild = _valid_rebuild(case)
    ligand = copy.deepcopy(case.preparation.record)
    protocol = case.protocol
    rules = protocol["preparation"]["ligand"]
    parameters = {
        "force_field_optimize": rules["force_field_optimize"],
        "force_field": rules["force_field"],
    }
    seed = rules["embedding_seeds"][0]
    identifier = conformer_id(ligand["ligand_state_id"], parameters, seed)
    ligand.update(
        {
            "rule_version": "synthetic",
            "embedding_parameters": parameters,
            "embedding_seed": seed,
            "rotatable_bond_count": 0,
            "conformer_id": identifier,
            "outputs": {**cross["files"], "crystal_reference": None},
            "reason_codes": [],
        }
    )
    ligand["source_structure"]["inchikey"] = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
    cross["conformer_id"] = identifier

    rows = [copy.deepcopy(dict(row)) for row in case.mapping.mapping]
    molecule = rebuild["molecule"]
    remarks = {
        "smiles_present": True,
        "smiles_idx_present": True,
        "index_map_present": True,
        "h_parent_present": bool(molecule["h_parent"]),
        "smiles": molecule["smiles"],
        "smiles_idx": copy.deepcopy(molecule["smiles_idx"]),
        "index_map": [
            [index + 1, index + 1] for index in range(case.mapping.counts["pdbqt_atoms"])
        ],
        "h_parent": copy.deepcopy(molecule["h_parent"]),
    }
    mapping = AtomMapping(
        record=None,
        mapping=tuple(rows),
        forward=tuple(
            {
                "sdf_atom_index": row["sdf_atom_index"],
                "pdbqt_atom_index": row["pdbqt_atom_index"],
                "role": row["role"],
            }
            for row in rows
        ),
        reverse=tuple(copy.deepcopy(case.mapping.reverse)),
        remarks=remarks,
        counts=dict(case.mapping.counts),
        files=copy.deepcopy(cross["files"]),
        ligand_source=copy.deepcopy(ligand["ligand_source"]),
        ligand_state_id=ligand["ligand_state_id"],
        conformer_id=identifier,
        protocol_id=ligand["protocol_id"],
        coordinate_tolerance_angstrom=protocol["tolerances"]["prepared_coordinate_angstrom"],
        notes=(),
    ).record_with(_reconstruction(cross))
    records = {
        "dock_ligand_preparation": [ligand],
        "dock_atom_mapping": [mapping],
        "dock_pdbqt_rebuild": [rebuild],
        "dock_cross_check": [cross],
    }
    return protocol, records


def _details(protocol: dict, records: dict) -> str:
    with pytest.raises(InputError) as caught:
        check_links(protocol, records)
    return "\n".join(caught.value.details)


def _failed_package(case, status: str) -> tuple[dict, dict]:
    record = copy.deepcopy(case.rebuild.record)
    record["molecule"] = None
    if status == "failed":
        record["status"] = "failed"
        record["reason_codes"] = ["stereo_conflict"]
        codes = ("stereo_conflict",)
    else:
        record["status"] = "insufficient_information"
        record["reason_codes"] = ["missing_pdbqt_remark"]
        codes = ("missing_pdbqt_remark",)
    rebuild = SimpleNamespace(status=status, reason_codes=codes, record=record, molecule=None)
    report = _compare_parties(case.protocol, case.preparation, case.mapping, rebuild)
    assert cross_check_record_problems(report) == []
    return record, report


def test_accepts_passing_failed_insufficient_and_frozen_evidence():
    case = make_case("CC")
    _protocol, records = _linked_records("CC")
    mapping = records["dock_atom_mapping"][0]
    rebuild = records["dock_pdbqt_rebuild"][0]
    cross = records["dock_cross_check"][0]
    assert problems(mapping, rebuild, cross, LOCATION) == []

    for status in ("failed", "insufficient_information"):
        failed_rebuild, failed_cross = _failed_package(case, status)
        assert problems(mapping, failed_rebuild, failed_cross, LOCATION) == []

    frozen_record = copy.deepcopy(case.preparation.record)
    frozen_record["ligand_source"] = {
        "kind": "frozen_control",
        "pdb_id": "9ZZZ",
        "control_comp_id": "LIG",
        "control_label_asym_id": "L",
        "structure_file_sha256": "a" * 64,
    }
    frozen_record["source_structure"] = None
    frozen_record["native_control"] = {
        "heavy_atom_count": case.n_heavy,
        "hydrogen_atom_count": case.mapping.counts["merged_hydrogens"],
        "component_net_charge": 0,
        "reference_stereo_status": "none_present",
        "start_conformer_rmsd_angstrom": 0.1,
    }
    frozen_case = SimpleNamespace(
        protocol=case.protocol,
        preparation=SimpleNamespace(record=frozen_record, files=case.preparation.files),
        mapping=case.mapping,
        rebuild=case.rebuild,
    )
    frozen_cross = evaluate(frozen_case)
    assert frozen_cross["status"] == "passed"
    assert problems(mapping, rebuild, frozen_cross, LOCATION) == []


def test_malformed_indices_do_not_raise():
    mapping = copy.deepcopy(_linked_records("CC")[1]["dock_atom_mapping"][0])
    rebuild = copy.deepcopy(_linked_records("CC")[1]["dock_pdbqt_rebuild"][0])
    cross = copy.deepcopy(_linked_records("CC")[1]["dock_cross_check"][0])
    mapping["mappings"][0].update(
        {"sdf_atom_index": 99, "pdbqt_atom_index": 99, "source_atom_index": 99}
    )
    rebuild["molecule"]["bonds"][0]["atom_1"] = 99
    rebuild["molecule"]["atoms"][0]["pdbqt_atom_index"] = 99
    rebuild["structure"]["torsion_tree"]["branches"] = [{"parent": 99, "first": 0, "atoms": [0]}]
    rebuild["molecule"]["stereo_elements"] = [
        {"kind": "atom", "atoms": [99], "declared": "R", "perceived": "R"}
    ]
    cross["checks"]["heavy_atom_graph_match"]["evidence"]["source"][
        "heavy_bonds_by_source_index"
    ] = [[99, 100]]
    assert isinstance(problems(mapping, rebuild, cross, LOCATION), list)


def test_source_endpoint_and_graph_use_real_mapping():
    _protocol, records = _linked_records("CCC")
    mapping = records["dock_atom_mapping"][0]
    rebuild = records["dock_pdbqt_rebuild"][0]

    endpoint = copy.deepcopy(records["dock_cross_check"][0])
    endpoint["checks"]["heavy_atom_graph_match"]["evidence"]["source"][
        "heavy_bonds_by_source_index"
    ] = [[1, 2], [2, 3]]
    assert cross_check_record_problems(endpoint) == []
    assert any(
        "heavy_bonds_by_source_index" in problem and "no source_heavy_atom mapping" in problem
        for problem in problems(mapping, rebuild, endpoint, LOCATION)
    )

    graph = copy.deepcopy(records["dock_cross_check"][0])
    graph["checks"]["heavy_atom_graph_match"]["evidence"]["source"][
        "heavy_bonds_by_source_index"
    ] = [[0, 2], [1, 2]]
    assert cross_check_record_problems(graph) == []
    assert any(
        "mapped source heavy graph" in problem
        for problem in problems(mapping, rebuild, graph, LOCATION)
    )


def test_rebuild_partial_charge_summary_must_match_cross_evidence():
    _protocol, records = _linked_records("CO")
    mapping = records["dock_atom_mapping"][0]
    rebuild = records["dock_pdbqt_rebuild"][0]
    cross = copy.deepcopy(records["dock_cross_check"][0])
    cross["checks"]["partial_charges_valid"]["evidence"].update(
        {"min_charge": -0.18, "max_charge": 0.18}
    )
    assert cross_check_record_problems(cross) == []
    found = problems(mapping, rebuild, cross, LOCATION)
    assert any("partial_charges_valid.evidence.min_charge" in issue for issue in found)
    assert any("partial_charges_valid.evidence.max_charge" in issue for issue in found)


def test_rebuilt_molecule_evidence_must_match_rebuild_record():
    _protocol, records = _linked_records("CC")
    mapping = records["dock_atom_mapping"][0]
    rebuild = records["dock_pdbqt_rebuild"][0]
    cross = copy.deepcopy(records["dock_cross_check"][0])
    for side in ("sdf", "rebuilt"):
        evidence = cross["checks"]["bond_orders_match"]["evidence"][side]
        evidence["bonds_by_sdf_index"][0]["bond_type"] = "double"
        evidence["by_type"] = {
            "single": 0,
            "double": 1,
            "triple": 0,
            "aromatic": 0,
        }
    assert cross_check_record_problems(cross) == []
    assert any(
        "bond_orders_match.evidence.rebuilt.bonds_by_sdf_index" in problem
        for problem in problems(mapping, rebuild, cross, LOCATION)
    )


def test_check_links_rejects_source_endpoint_tampering():
    protocol, records = _linked_records("CCC")
    check_links(protocol, records)
    records["dock_cross_check"][0]["checks"]["heavy_atom_graph_match"]["evidence"]["source"][
        "heavy_bonds_by_source_index"
    ] = [[1, 2], [2, 3]]
    assert "no source_heavy_atom mapping" in _details(protocol, records)


def test_check_links_rejects_partial_charge_summary_tampering():
    protocol, records = _linked_records("CO")
    check_links(protocol, records)
    records["dock_cross_check"][0]["checks"]["partial_charges_valid"]["evidence"].update(
        {"min_charge": -0.18, "max_charge": 0.18}
    )
    rendered = _details(protocol, records)
    assert "partial_charges_valid.evidence.min_charge" in rendered
    assert "partial_charges_valid.evidence.max_charge" in rendered


def test_check_links_rejects_rebuilt_molecule_evidence_tampering():
    protocol, records = _linked_records("CC")
    check_links(protocol, records)
    for side in ("sdf", "rebuilt"):
        evidence = records["dock_cross_check"][0]["checks"]["bond_orders_match"]["evidence"][side]
        evidence["bonds_by_sdf_index"][0]["bond_type"] = "double"
        evidence["by_type"] = {
            "single": 0,
            "double": 1,
            "triple": 0,
            "aromatic": 0,
        }
    assert "bond_orders_match.evidence.rebuilt.bonds_by_sdf_index" in _details(protocol, records)
