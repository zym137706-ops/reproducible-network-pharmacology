"""M3.3.5 seven-item cross-check: synthetic parties, record checks and schema rules.

These tests run on Windows without Meeko.  They construct small synthetic molecules with RDKit
(through ``rnp.structures.chem``) and duck-typed stand-ins for the ligand preparation and the
atom mapping, with a hand-written rebuild report in which every hydrogen is merged into its heavy
atom.  They exercise the comparison logic of ``rnp.docking.crosscheck``: a passing case, one
failing mutation per check, the not-evaluable paths, the record checker and the report schema.
The real Meeko flow (``cross_check_ligand`` on written PDBQT bytes) is covered by
``test_docking_crosscheck.py`` in the locked dock environment.
"""

from __future__ import annotations

import copy
import hashlib
import math
from types import SimpleNamespace

import pytest
from dock_ligand_support import ligand_protocol

from rnp.config import ConfigError, validate_document
from rnp.docking import (
    CHECK_NAMES,
    CHECK_VERDICTS,
    CrossCheck,
    cross_check_record_problems,
)
from rnp.docking.crosscheck import _compare_parties
from rnp.docking.protocol import validate_protocol
from rnp.errors import InputError
from rnp.structures import chem

SCHEMA = "dock_cross_check"
POLAR_PARENTS = ("N", "O", "F", "P", "S")
SPECIAL_ELEMENTS = ("Mg", "Ca", "Mn", "Fe", "Zn", "Se")
AD4_TYPES = {
    "C": "C",
    "N": "N",
    "O": "OA",
    "S": "S",
    "P": "P",
    "F": "F",
    "Cl": "Cl",
    "Br": "Br",
    "I": "I",
    "B": "B",
    "Si": "Si",
    "Mg": "Mg",
    "Ca": "Ca",
    "Mn": "Mn",
    "Fe": "Fe",
    "Zn": "Zn",
}


def _round3(value):
    rounded = round(float(value), 3)
    return 0.0 if rounded == 0.0 else rounded


def make_case(smiles, *, protocol=None, written_charge=None):
    """Build one synthetic consistent set of parties for ``smiles`` (all hydrogens merged)."""
    protocol = copy.deepcopy(protocol or ligand_protocol())
    protocol_id = validate_protocol(protocol)
    source_molecule = chem.molecule_from_smiles(smiles)
    hydrogenated = chem.with_hydrogens(source_molecule)
    if hydrogenated.GetNumAtoms() > 1:
        assert chem.embed(hydrogenated, 101)
    else:
        hydrogenated = chem.with_coordinates(hydrogenated, [(0.0, 0.0, 0.0)])
    sdf_bytes = chem.sdf_bytes(hydrogenated, "synthetic")
    sdf_mol = chem.molecule_from_sdf(sdf_bytes)
    n_sdf = sdf_mol.GetNumAtoms()
    elements = [atom.GetSymbol() for atom in sdf_mol.GetAtoms()]
    heavy = [i for i in range(n_sdf) if sdf_mol.GetAtomWithIdx(i).GetAtomicNum() > 1]
    assert heavy == list(range(len(heavy)))
    n_heavy = len(heavy)
    conformer = sdf_mol.GetConformer()
    coordinates = [
        (
            conformer.GetAtomPosition(i).x,
            conformer.GetAtomPosition(i).y,
            conformer.GetAtomPosition(i).z,
        )
        for i in range(n_sdf)
    ]
    owners = {}
    for i in range(n_heavy, n_sdf):
        neighbours = sdf_mol.GetAtomWithIdx(i).GetNeighbors()
        assert len(neighbours) == 1
        owners[i] = neighbours[0].GetIdx()
    ad4_types = []
    for i in range(n_heavy):
        atom = sdf_mol.GetAtomWithIdx(i)
        if atom.GetIsAromatic() and atom.GetSymbol() == "C":
            ad4_types.append("A")
        else:
            ad4_types.append(AD4_TYPES[atom.GetSymbol()])
    charge_model = protocol["preparation"]["meeko"]["charge_model"]
    expected = [0.0] * n_heavy
    if charge_model == "gasteiger" and not any(
        element in SPECIAL_ELEMENTS for element in elements
    ):
        model_charges = chem.gasteiger_charges(sdf_mol)
        for i in range(n_sdf):
            owner = i if i < n_heavy else owners[i]
            expected[owner] += model_charges[i]
    written = [_round3(value) for value in expected]
    if written_charge:
        for index, value in written_charge.items():
            written[index] = value
    rows = []
    for i in range(n_heavy):
        rows.append(
            {
                "source_atom_index": i,
                "source_atom_id": f"idx:{i}",
                "equivalent_source_atom_ids": None,
                "sdf_atom_index": i,
                "pdbqt_atom_index": i,
                "element": elements[i],
                "role": "heavy",
                "mapping_origin": "source_heavy_atom",
                "owner_sdf_atom_index": None,
                "ad4_atom_type": ad4_types[i],
            }
        )
    merged_by_pdbqt = {j: [] for j in range(n_heavy)}
    for i in range(n_heavy, n_sdf):
        owner = owners[i]
        polar = elements[owner] in POLAR_PARENTS
        rows.append(
            {
                "source_atom_index": None,
                "source_atom_id": None,
                "equivalent_source_atom_ids": None,
                "sdf_atom_index": i,
                "pdbqt_atom_index": owner,
                "element": "H",
                "role": "merged_polar_hydrogen" if polar else "merged_nonpolar_hydrogen",
                "mapping_origin": "added_hydrogen",
                "owner_sdf_atom_index": owner,
                "ad4_atom_type": "HD" if polar else "H",
            }
        )
        merged_by_pdbqt[owner].append(i)
    rows.sort(key=lambda row: row["sdf_atom_index"])
    reverse = [
        {
            "pdbqt_atom_index": j,
            "sdf_atom_index": j,
            "role": "heavy",
            "merged_hydrogen_sdf_indices": sorted(merged_by_pdbqt[j]),
        }
        for j in range(n_heavy)
    ]
    counts = {
        "source_heavy_atoms": n_heavy,
        "sdf_atoms": n_sdf,
        "sdf_heavy_atoms": n_heavy,
        "pdbqt_atoms": n_heavy,
        "pdbqt_heavy_atoms": n_heavy,
        "pdbqt_polar_hydrogens": 0,
        "pdbqt_nonpolar_hydrogens": 0,
        "merged_hydrogens": n_sdf - n_heavy,
    }
    pdbqt_sha = hashlib.sha256(f"synthetic {smiles}".encode()).hexdigest()
    files = {
        "ligand_sdf": {
            "path": "ligands/LSTATE-0123456789ab_CONF-0123456789ab.sdf",
            "sha256": hashlib.sha256(sdf_bytes).hexdigest(),
        },
        "ligand_pdbqt": {
            "path": "cross_checks/LSTATE-0123456789ab_CONF-0123456789ab.pdbqt",
            "sha256": pdbqt_sha,
        },
    }
    bonds = []
    for bond in sdf_mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a < n_heavy and b < n_heavy:
            kind = "aromatic" if bond.GetIsAromatic() else str(bond.GetBondType()).lower()
            bonds.append({"atom_1": min(a, b), "atom_2": max(a, b), "bond_type": kind})
    bonds.sort(key=lambda entry: (entry["atom_1"], entry["atom_2"]))
    rebuild_atoms = []
    for j in range(n_heavy):
        atom = sdf_mol.GetAtomWithIdx(j)
        rebuild_atoms.append(
            {
                "pdbqt_atom_index": j,
                "element": elements[j],
                "ad4_atom_type": ad4_types[j],
                "formal_charge": int(atom.GetFormalCharge()),
                "aromatic": bool(atom.GetIsAromatic()),
                "retained_hydrogens": 0,
                "merged_hydrogens": len(merged_by_pdbqt[j]),
            }
        )
    stereo_mol = chem.stereo_from_3d_copy(sdf_mol)
    atom_labels = {
        atom.GetIdx(): atom.GetProp("_CIPCode")
        for atom in stereo_mol.GetAtoms()
        if atom.HasProp("_CIPCode")
    }
    bond_labels = {}
    for bond in stereo_mol.GetBonds():
        stereo = str(bond.GetStereo())
        if stereo != "STEREONONE":
            a, b = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            bond_labels[(a, b)] = stereo
    stereo_elements = [
        {"kind": "atom", "atoms": [index], "declared": label, "perceived": label}
        for index, label in sorted(atom_labels.items())
    ] + [
        {
            "kind": "bond",
            "atoms": [pair[0], pair[1]],
            "declared": label,
            "perceived": label,
        }
        for pair, label in sorted(bond_labels.items())
    ]
    formal_charge = sum(int(sdf_mol.GetAtomWithIdx(j).GetFormalCharge()) for j in range(n_heavy))
    structure = {
        "atom_count": n_heavy,
        "atoms": [
            {
                "pdbqt_atom_index": j,
                "ad4_atom_type": ad4_types[j],
                "x": round(coordinates[j][0], 3),
                "y": round(coordinates[j][1], 3),
                "z": round(coordinates[j][2], 3),
                "partial_charge": written[j],
            }
            for j in range(n_heavy)
        ],
        "torsion_tree": {
            "root": list(range(n_heavy)),
            "branches": [],
            "torsdof": 0,
            "flexibility_score": None,
        },
    }
    molecule = {
        "atom_count": n_heavy,
        "heavy_atoms": n_heavy,
        "hydrogen_atoms": 0,
        "retained_polar_hydrogens": 0,
        "retained_nonpolar_hydrogens": 0,
        "merged_hydrogens": n_sdf - n_heavy,
        "bond_count": len(bonds),
        "smiles": chem.canonical_smiles(sdf_mol),
        "formal_charge": formal_charge,
        "partial_charge_sum": _round3(math.fsum(written)),
        "atoms": rebuild_atoms,
        "bonds": bonds,
        "smiles_idx": [[j + 1, j + 1] for j in range(n_heavy)],
        "h_parent": [],
        "stereo_elements": stereo_elements,
    }
    rebuild_record = {
        "schema_version": "1.0",
        "pdbqt_sha256": pdbqt_sha,
        "toolkit_version": chem.toolkit_version(),
        "status": "rebuilt",
        "reason_codes": [],
        "structure": structure,
        "remarks": {},
        "molecule": molecule,
        "notes": [],
    }
    record = {
        "schema_version": "1.0",
        "ligand_source": {"kind": "registered_structure", "structure_id": "STR0001"},
        "ligand_state_id": "LSTATE-0123456789ab",
        "conformer_id": "CONF-0123456789ab",
        "protocol_id": protocol_id,
        "status": "prepared",
        "source_structure": {
            "smiles": smiles,
            "inchikey": "SYNTHETIC",
            "net_charge": formal_charge,
            "fragment_count": 1,
            "stereo_status": "defined" if atom_labels or bond_labels else "none_present",
        },
        "protonation_basis": "synthetic",
        "tautomer_basis": "synthetic",
        "net_charge": formal_charge,
        "net_charge_change_declared": False,
        "selected_fragment_index": None,
        "stereo_preservation": {
            "prepared_stereo_status": "defined" if atom_labels or bond_labels else "none_present",
            "status": "preserved",
        },
        "explicit_hydrogen_count": n_sdf - n_heavy,
        "native_control": None,
        "outputs": {
            "ligand_sdf": copy.deepcopy(files["ligand_sdf"]),
            "ligand_pdbqt": copy.deepcopy(files["ligand_pdbqt"]),
        },
        "reason_codes": [],
    }
    preparation = SimpleNamespace(record=record, files={"ligand_sdf": sdf_bytes})
    mapping = SimpleNamespace(
        mapping=tuple(rows), reverse=tuple(reverse), counts=counts, files=files
    )
    rebuild = SimpleNamespace(
        status="rebuilt", reason_codes=(), record=rebuild_record, molecule=None
    )
    return SimpleNamespace(
        protocol=protocol,
        preparation=preparation,
        mapping=mapping,
        rebuild=rebuild,
        stereo_elements=stereo_elements,
        atom_labels=atom_labels,
        bond_labels=bond_labels,
        n_heavy=n_heavy,
    )


def evaluate(case):
    return _compare_parties(
        case.protocol, case.preparation, case.mapping, case.rebuild
    )


def mutated(case, mutate):
    """Return a copy of ``case`` whose rebuild report was changed by ``mutate``."""
    record = copy.deepcopy(case.rebuild.record)
    mutate(record)
    rebuild = SimpleNamespace(
        status=case.rebuild.status,
        reason_codes=case.rebuild.reason_codes,
        record=record,
        molecule=None,
    )
    return SimpleNamespace(
        protocol=case.protocol,
        preparation=case.preparation,
        mapping=case.mapping,
        rebuild=rebuild,
    )


def verdicts(report):
    return {name: report["checks"][name]["verdict"] for name in CHECK_NAMES}


def assert_valid(report):
    validate_document(report, SCHEMA, "cross-check report")
    assert cross_check_record_problems(report) == []


# --- passing cases ------------------------------------------------------------------------------
def test_synthetic_case_passes_all_seven_checks_and_is_deterministic():
    case = make_case("CC")
    report = evaluate(case)
    assert report["status"] == "passed"
    assert report["reason_codes"] == []
    assert report["notes"] == []
    assert verdicts(report) == {name: "passed" for name in CHECK_NAMES}
    assert report["coordinates"]["verdict"] == "passed"
    assert report["coordinates"]["compared_atoms"] == 2
    assert report["coordinates"]["max_deviation_angstrom"] <= 0.0025
    assert report["charge_model"] == "gasteiger"
    assert CHECK_VERDICTS == ("passed", "failed", "not_evaluable")
    assert report["rebuild"] == {
        "status": "rebuilt",
        "reason_codes": [],
        "pdbqt_sha256": case.rebuild.record["pdbqt_sha256"],
        "toolkit_version": chem.toolkit_version(),
        "structure_present": True,
        "molecule_present": True,
    }
    counts = report["checks"]["atom_counts_match"]["evidence"]
    assert [entry["name"] for entry in counts["identities"]][0] == "sdf_atoms"
    assert all(entry["equal"] is not False for entry in counts["identities"])
    assert counts["hydrogen_bookkeeping_mismatches"] == []
    assert counts["source"] == {"heavy_atoms": 2, "hydrogens": None}
    assert counts["sdf"] == {"atoms": 8, "heavy_atoms": 2, "hydrogens": 6}
    assert counts["mapping"]["merged_hydrogens"] == 6
    assert report["checks"]["heavy_atom_graph_match"]["evidence"]["torsion_tree"] == {
        "branch_count": 0,
        "branch_edges_by_sdf_index": [],
    }
    assert report["checks"]["bond_orders_match"]["evidence"]["sdf"][
        "bonds_to_merged_hydrogens"
    ] == 6
    partial = report["checks"]["partial_charges_valid"]["evidence"]
    assert partial["model"]["method"] == "toolkit_gasteiger"
    assert partial["model"]["deviations"] == []
    assert partial["model"]["deviation_bound"] == 0.0005 + 1e-9
    assert partial["formal_charge"] == 0
    assert_valid(report)
    assert evaluate(case) == report


def test_benzene_aromatic_and_chiral_fluoroethanol_pass():
    benzene = make_case("c1ccccc1")
    report = evaluate(benzene)
    assert report["status"] == "passed"
    aromatic = report["checks"]["aromaticity_match"]["evidence"]
    assert aromatic["sdf"]["aromatic_atoms"] == 6
    assert aromatic["sdf"]["aromatic_bonds"] == 6
    assert aromatic["rebuilt"]["aromatic_atoms"] == 6
    assert aromatic["rebuilt"]["aromatic_bonds"] == 6
    assert aromatic["ad4_aromatic_carbons"]["atoms_by_sdf_index"] == [0, 1, 2, 3, 4, 5]
    assert report["checks"]["bond_orders_match"]["evidence"]["sdf"]["by_type"]["aromatic"] == 6
    assert_valid(report)

    chiral = make_case("C[C@H](O)F")
    report = evaluate(chiral)
    assert report["status"] == "passed"
    label = chiral.atom_labels[1]
    stereo = report["checks"]["stereochemistry_match"]["evidence"]
    assert stereo["source"]["declared_atoms_by_source_index"] == [[1, label]]
    assert stereo["sdf"]["perceived_atoms_by_sdf_index"] == [[1, label]]
    assert stereo["rebuilt"]["declared_atoms_by_sdf_index"] == [[1, label]]
    assert stereo["rebuilt"]["perceived_atoms_by_sdf_index"] == [[1, label]]
    assert stereo["source_undeclared"] == []
    assert report["checks"]["partial_charges_valid"]["evidence"]["non_finite_charges"] == []
    assert_valid(report)


def test_zero_charge_model_passes_and_is_recorded():
    protocol = ligand_protocol()
    protocol["preparation"]["meeko"]["charge_model"] = "zero"
    case = make_case("CC", protocol=protocol)
    report = evaluate(case)
    assert report["status"] == "passed"
    assert report["charge_model"] == "zero"
    partial = report["checks"]["partial_charges_valid"]["evidence"]
    assert partial["charge_model"] == "zero"
    assert partial["model"]["method"] == "zero"
    assert partial["model"]["model_sum"] == 0.0
    assert partial["model"]["max_abs_deviation"] == 0.0
    assert partial["sum_charge"] == 0.0
    assert partial["net_deviation_from_formal_charge"] == 0.0
    assert_valid(report)


# --- one failing mutation per check -------------------------------------------------------------
def test_rebuilt_element_mismatch_fails_only_the_heavy_graph_check():
    case = make_case("CC")
    report = evaluate(mutated(case, lambda r: r["molecule"]["atoms"][1].update(element="O")))
    assert report["status"] == "failed"
    assert verdicts(report) == {
        name: ("failed" if name == "heavy_atom_graph_match" else "passed")
        for name in CHECK_NAMES
    }
    check = report["checks"]["heavy_atom_graph_match"]
    assert check["reason_codes"] == ["pdbqt_reconstruction_mismatch"]
    assert any("rebuilt vs sdf" in text for text in check["differences"])
    assert report["reason_codes"] == ["pdbqt_reconstruction_mismatch"]
    assert_valid(report)


def test_torsion_branch_edge_that_is_not_an_sdf_bond_fails_the_heavy_graph_check():
    case = make_case("CCC")

    def mutate(record):
        record["structure"]["torsion_tree"]["branches"] = [
            {"parent": 0, "first": 2, "atoms": [2]}
        ]
        record["structure"]["torsion_tree"]["torsdof"] = 1

    report = evaluate(mutated(case, mutate))
    assert verdicts(report)["heavy_atom_graph_match"] == "failed"
    check = report["checks"]["heavy_atom_graph_match"]
    assert any("torsion branch 0" in text for text in check["differences"])
    assert {
        name for name, verdict in verdicts(report).items() if verdict != "passed"
    } == {"heavy_atom_graph_match"}
    assert_valid(report)


def test_source_element_mismatch_fails_the_heavy_graph_check():
    case = make_case("CC")
    record = copy.deepcopy(case.preparation.record)
    record["source_structure"]["smiles"] = "NN"
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    report = _compare_parties(case.protocol, preparation, case.mapping, case.rebuild)
    assert report["status"] == "failed"
    check = report["checks"]["heavy_atom_graph_match"]
    assert check["verdict"] == "failed"
    assert any("source heavy atom" in text for text in check["differences"])


def test_bond_type_mismatch_fails_only_the_bond_orders_check():
    case = make_case("CC")
    report = evaluate(
        mutated(case, lambda r: r["molecule"]["bonds"][0].update(bond_type="double"))
    )
    assert verdicts(report) == {
        name: ("failed" if name == "bond_orders_match" else "passed")
        for name in CHECK_NAMES
    }
    check = report["checks"]["bond_orders_match"]
    assert check["reason_codes"] == ["pdbqt_reconstruction_mismatch"]
    assert any("is single in the SDF and double" in text for text in check["differences"])
    assert_valid(report)


def test_aromaticity_mismatch_fails_only_the_aromaticity_check():
    case = make_case("c1ccccc1")
    report = evaluate(
        mutated(case, lambda r: r["molecule"]["atoms"][0].update(aromatic=False))
    )
    assert verdicts(report) == {
        name: ("failed" if name == "aromaticity_match" else "passed")
        for name in CHECK_NAMES
    }
    check = report["checks"]["aromaticity_match"]
    assert check["reason_codes"] == ["aromaticity_conflict"]
    assert report["reason_codes"] == ["aromaticity_conflict"]
    assert_valid(report)


def test_record_net_charge_mismatch_fails_only_the_formal_charge_check():
    case = make_case("CC")
    record = copy.deepcopy(case.preparation.record)
    record["net_charge"] = 1
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    report = _compare_parties(case.protocol, preparation, case.mapping, case.rebuild)
    assert verdicts(report) == {
        name: ("failed" if name == "formal_charges_match" else "passed")
        for name in CHECK_NAMES
    }
    check = report["checks"]["formal_charges_match"]
    assert check["reason_codes"] == ["pdbqt_reconstruction_mismatch"]
    assert any("record vs sdf" in text for text in check["differences"])
    assert_valid(report)


def test_written_charge_outside_the_rounding_bound_fails_only_the_charge_check():
    case = make_case("CC", written_charge={0: 0.01})
    report = evaluate(case)
    assert verdicts(report) == {
        name: ("failed" if name == "partial_charges_valid" else "passed")
        for name in CHECK_NAMES
    }
    check = report["checks"]["partial_charges_valid"]
    assert check["reason_codes"] == ["partial_charge_invalid"]
    assert report["reason_codes"] == ["partial_charge_invalid"]
    deviations = check["evidence"]["model"]["deviations"]
    assert [entry["pdbqt_atom_index"] for entry in deviations] == [0]
    assert check["evidence"]["model"]["max_abs_deviation"] > 0.0005
    assert check["evidence"]["non_finite_charges"] == []
    assert_valid(report)


def test_rebuilt_stereo_label_mismatch_fails_only_the_stereo_check():
    case = make_case("C[C@H](O)F")
    label = case.atom_labels[1]
    other = "S" if label != "S" else "R"

    def mutate(record):
        record["molecule"]["stereo_elements"][0]["declared"] = other

    report = evaluate(mutated(case, mutate))
    assert verdicts(report) == {
        name: ("failed" if name == "stereochemistry_match" else "passed")
        for name in CHECK_NAMES
    }
    check = report["checks"]["stereochemistry_match"]
    assert check["reason_codes"] == ["stereo_conflict"]
    assert report["reason_codes"] == ["stereo_conflict"]
    assert_valid(report)


def test_source_stereo_declaration_mismatch_fails_only_the_stereo_check():
    case = make_case("C[C@H](O)F")
    record = copy.deepcopy(case.preparation.record)
    record["source_structure"]["smiles"] = "C[C@@H](O)F"
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    report = _compare_parties(case.protocol, preparation, case.mapping, case.rebuild)
    assert verdicts(report) == {
        name: ("failed" if name == "stereochemistry_match" else "passed")
        for name in CHECK_NAMES
    }
    check = report["checks"]["stereochemistry_match"]
    assert check["reason_codes"] == ["stereo_conflict"]
    assert any("source vs sdf" in text for text in check["differences"])
    assert_valid(report)


def test_record_stereo_status_changed_fails_the_stereo_check():
    case = make_case("C[C@H](O)F")
    record = copy.deepcopy(case.preparation.record)
    record["stereo_preservation"]["status"] = "changed"
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    report = _compare_parties(case.protocol, preparation, case.mapping, case.rebuild)
    assert verdicts(report)["stereochemistry_match"] == "failed"
    check = report["checks"]["stereochemistry_match"]
    assert check["reason_codes"] == ["stereo_conflict"]
    assert any("changed stereochemistry" in text for text in check["differences"])
    assert_valid(report)


def test_record_stereo_status_not_assessed_is_not_evaluable():
    case = make_case("C[C@H](O)F")
    record = copy.deepcopy(case.preparation.record)
    record["stereo_preservation"]["status"] = "not_assessed"
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    report = _compare_parties(case.protocol, preparation, case.mapping, case.rebuild)
    assert report["status"] == "not_evaluable"
    assert verdicts(report)["stereochemistry_match"] == "not_evaluable"
    assert report["checks"]["stereochemistry_match"]["reason_codes"] == ["stereo_conflict"]
    assert report["reason_codes"] == ["stereo_conflict"]
    assert_valid(report)


def test_record_hydrogen_count_mismatch_fails_only_the_atom_counts_check():
    case = make_case("CC")
    record = copy.deepcopy(case.preparation.record)
    record["explicit_hydrogen_count"] = 5
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    report = _compare_parties(case.protocol, preparation, case.mapping, case.rebuild)
    assert verdicts(report) == {
        name: ("failed" if name == "atom_counts_match" else "passed")
        for name in CHECK_NAMES
    }
    check = report["checks"]["atom_counts_match"]
    assert check["reason_codes"] == ["heavy_atom_count_mismatch"]
    by_name = {
        item["name"]: item for item in check["evidence"]["identities"]
    }
    unequal = {name for name, item in by_name.items() if item["equal"] is False}
    assert unequal == {"sdf_hydrogens"}
    assert by_name["source_hydrogens"]["equal"] is None
    assert by_name["source_hydrogens"]["parties"][0] == {"party": "source", "value": None}
    assert report["reason_codes"] == ["heavy_atom_count_mismatch"]
    assert_valid(report)


def test_rebuilt_hydrogen_bookkeeping_mismatch_fails_the_atom_counts_check():
    case = make_case("CC")
    report = evaluate(
        mutated(case, lambda r: r["molecule"]["atoms"][0].update(merged_hydrogens=2))
    )
    assert verdicts(report) == {
        name: ("failed" if name == "atom_counts_match" else "passed")
        for name in CHECK_NAMES
    }
    check = report["checks"]["atom_counts_match"]
    assert check["reason_codes"] == ["heavy_atom_count_mismatch"]
    assert check["evidence"]["hydrogen_bookkeeping_mismatches"] == [
        {"pdbqt_atom_index": 0, "mapping_hydrogens": 3, "rebuilt_hydrogens": 2}
    ]
    assert_valid(report)


def test_coordinate_deviation_above_tolerance_fails_only_the_coordinate_comparison():
    case = make_case("CC")

    def mutate(record):
        record["structure"]["atoms"][0]["x"] = round(
            record["structure"]["atoms"][0]["x"] + 0.01, 3
        )

    report = evaluate(mutated(case, mutate))
    assert verdicts(report) == {name: "passed" for name in CHECK_NAMES}
    assert report["status"] == "failed"
    assert report["coordinates"]["verdict"] == "failed"
    assert report["coordinates"]["reason_codes"] == ["coordinate_mismatch"]
    assert report["reason_codes"] == ["coordinate_mismatch"]
    assert report["coordinates"]["max_deviation_angstrom"] > 0.0025
    assert report["coordinates"]["max_deviation_atoms"]["pdbqt_atom_index"] == 0
    assert_valid(report)


# --- not-evaluable paths ------------------------------------------------------------------------
def _rebuild_variant(case, status, reason_codes, structure, molecule):
    record = copy.deepcopy(case.rebuild.record)
    record["structure"] = structure
    record["molecule"] = molecule
    record["status"] = status
    record["reason_codes"] = list(reason_codes)
    return SimpleNamespace(
        status=status, reason_codes=tuple(reason_codes), record=record, molecule=None
    )


def test_insufficient_rebuild_marks_the_molecule_checks_not_evaluable():
    case = make_case("CC")
    rebuild = _rebuild_variant(
        case,
        "insufficient_information",
        ["missing_pdbqt_remark"],
        copy.deepcopy(case.rebuild.record["structure"]),
        None,
    )
    report = _compare_parties(
        case.protocol, case.preparation, case.mapping, rebuild
    )
    assert report["status"] == "not_evaluable"
    assert report["reason_codes"] == ["missing_pdbqt_remark"]
    expected_not_evaluable = {
        "heavy_atom_graph_match",
        "bond_orders_match",
        "aromaticity_match",
        "formal_charges_match",
        "stereochemistry_match",
        "atom_counts_match",
    }
    for name in CHECK_NAMES:
        if name in expected_not_evaluable:
            assert report["checks"][name]["verdict"] == "not_evaluable", name
            assert report["checks"][name]["reason_codes"] == ["missing_pdbqt_remark"]
            assert report["checks"][name]["differences"] == []
        else:
            assert report["checks"][name]["verdict"] == "passed", name
    assert report["coordinates"]["verdict"] == "passed"
    assert report["rebuild"]["molecule_present"] is False
    assert report["rebuild"]["structure_present"] is True
    counts = report["checks"]["atom_counts_match"]["evidence"]
    assert counts["rebuilt"] is None
    assert counts["hydrogen_bookkeeping_mismatches"] == []
    assert report["checks"]["heavy_atom_graph_match"]["evidence"]["rebuilt"] is None
    assert_valid(report)


def test_failed_rebuild_with_structure_fails_the_molecule_checks():
    case = make_case("CC")
    rebuild = _rebuild_variant(
        case,
        "failed",
        ["stereo_conflict"],
        copy.deepcopy(case.rebuild.record["structure"]),
        None,
    )
    report = _compare_parties(
        case.protocol, case.preparation, case.mapping, rebuild
    )
    assert report["status"] == "failed"
    for name in CHECK_NAMES:
        verdict = report["checks"][name]["verdict"]
        if name in ("partial_charges_valid",):
            assert verdict == "passed"
        else:
            assert verdict == "failed", name
            assert report["checks"][name]["reason_codes"], name
            assert report["checks"][name]["differences"], name
    assert "stereo_conflict" in report["reason_codes"]
    assert "pdbqt_reconstruction_mismatch" in report["reason_codes"]
    assert "aromaticity_conflict" in report["reason_codes"]
    assert report["checks"]["stereochemistry_match"]["reason_codes"] == ["stereo_conflict"]
    assert report["checks"]["heavy_atom_graph_match"]["reason_codes"] == [
        "pdbqt_reconstruction_mismatch",
        "stereo_conflict",
    ]
    assert report["coordinates"]["verdict"] == "passed"
    assert_valid(report)


def test_failed_rebuild_without_structure_fails_every_check_and_the_coordinates():
    case = make_case("CC")
    rebuild = _rebuild_variant(
        case, "failed", ["pdbqt_reconstruction_mismatch"], None, None
    )
    report = _compare_parties(
        case.protocol, case.preparation, case.mapping, rebuild
    )
    assert report["status"] == "failed"
    assert all(report["checks"][name]["verdict"] == "failed" for name in CHECK_NAMES)
    assert report["coordinates"]["verdict"] == "failed"
    assert report["coordinates"]["compared_atoms"] == 0
    assert report["coordinates"]["max_deviation_angstrom"] is None
    assert report["coordinates"]["max_deviation_atoms"] is None
    assert report["checks"]["partial_charges_valid"]["evidence"]["pdbqt_atoms"] == 0
    assert report["checks"]["partial_charges_valid"]["evidence"]["model"] is None
    assert report["checks"]["atom_counts_match"]["evidence"]["pdbqt"] is None
    assert report["checks"]["heavy_atom_graph_match"]["evidence"]["torsion_tree"] is None
    assert (
        report["checks"]["aromaticity_match"]["evidence"]["ad4_aromatic_carbons"] is None
    )
    assert set(report["reason_codes"]) == {
        "aromaticity_conflict",
        "coordinate_mismatch",
        "partial_charge_invalid",
        "pdbqt_reconstruction_mismatch",
        "stereo_conflict",
    }
    assert_valid(report)


def test_gasteiger_model_with_special_element_is_not_evaluable_with_a_note():
    case = make_case("[Mg]")
    report = evaluate(case)
    assert report["status"] == "not_evaluable"
    assert report["reason_codes"] == ["partial_charge_invalid"]
    assert verdicts(report) == {
        name: ("not_evaluable" if name == "partial_charges_valid" else "passed")
        for name in CHECK_NAMES
    }
    check = report["checks"]["partial_charges_valid"]
    assert check["reason_codes"] == ["partial_charge_invalid"]
    assert check["differences"] == []
    evidence = check["evidence"]
    assert evidence["model"] is None
    assert evidence["charge_model"] == "gasteiger"
    assert evidence["pdbqt_atoms"] == 1
    assert evidence["sum_charge"] == 0.0
    assert report["notes"] == [
        "partial_charges_valid: the Gasteiger model was not recomputed on the SDF molecule: "
        "contains Mg"
    ]
    assert report["coordinates"]["verdict"] == "passed"
    assert_valid(report)


# --- reconstruction seam ------------------------------------------------------------------------
def test_reconstruction_maps_verdicts_to_the_mapping_record_fields():
    case = make_case("CC")
    report = evaluate(case)
    check = CrossCheck(
        record=report, mapping=case.mapping, rebuild=case.rebuild, notes=tuple(report["notes"])
    )
    reconstruction = check.reconstruction()
    assert reconstruction == {
        "heavy_atom_graph_match": True,
        "bond_orders_match": True,
        "aromaticity_match": True,
        "formal_charges_match": True,
        "partial_charges_valid": True,
        "stereo_match": True,
        "atom_counts_match": True,
        "max_coordinate_deviation_angstrom": report["coordinates"]["max_deviation_angstrom"],
        "declared_coordinate_tolerance_angstrom": 0.0025,
    }
    failed = evaluate(
        mutated(case, lambda r: r["molecule"]["bonds"][0].update(bond_type="double"))
    )
    failed_check = CrossCheck(
        record=failed, mapping=case.mapping, rebuild=case.rebuild, notes=()
    )
    assert failed_check.reconstruction()["bond_orders_match"] is False
    assert failed_check.reconstruction()["heavy_atom_graph_match"] is True
    not_evaluable = evaluate(make_case("[Mg]"))
    unevaluated = CrossCheck(
        record=not_evaluable, mapping=case.mapping, rebuild=case.rebuild, notes=()
    )
    assert unevaluated.reconstruction()["partial_charges_valid"] is False
    assert unevaluated.reconstruction()["heavy_atom_graph_match"] is True


# --- record checker -----------------------------------------------------------------------------
def test_record_checker_accepts_passing_reports_and_names_tampered_fields():
    case = make_case("CC")
    report = evaluate(case)
    assert cross_check_record_problems(report) == []
    assert cross_check_record_problems(report, "elsewhere") == []
    tampered = copy.deepcopy(report)
    tampered["reason_codes"] = ["pdbqt_reconstruction_mismatch"]
    problems = cross_check_record_problems(tampered)
    assert any("reason_codes" in problem for problem in problems)
    tampered = copy.deepcopy(report)
    tampered["checks"]["atom_counts_match"]["evidence"]["identities"][0]["equal"] = False
    assert any(
        "identities[sdf_atoms].equal" in problem
        for problem in cross_check_record_problems(tampered)
    )
    tampered = copy.deepcopy(report)
    tampered["checks"]["atom_counts_match"]["evidence"]["identities"][0]["parties"].reverse()
    assert any(
        "identities[sdf_atoms].parties" in problem
        for problem in cross_check_record_problems(tampered)
    )
    tampered = copy.deepcopy(report)
    tampered["checks"]["bond_orders_match"]["evidence"]["sdf"]["by_type"]["single"] = 0
    assert any(
        "bond_orders_match" in problem
        for problem in cross_check_record_problems(tampered)
    )
    tampered = copy.deepcopy(report)
    tampered["files"]["ligand_pdbqt"]["sha256"] = "0" * 64
    assert any(
        "files.ligand_pdbqt.sha256" in problem
        for problem in cross_check_record_problems(tampered)
    )
    tampered = copy.deepcopy(report)
    tampered["notes"] = ["b", "a"]
    assert any("notes" in problem for problem in cross_check_record_problems(tampered))
    tampered = copy.deepcopy(report)
    tampered["checks"]["atom_counts_match"]["evidence"]["sdf"]["atoms"] = 8.0
    assert any(
        "expected an integer, got float" in problem
        for problem in cross_check_record_problems(tampered)
    )


def test_record_checker_checks_deviation_arithmetic():
    case = make_case("CC", written_charge={0: 0.01})
    report = evaluate(case)
    assert cross_check_record_problems(report) == []
    tampered = copy.deepcopy(report)
    tampered["checks"]["partial_charges_valid"]["evidence"]["model"]["max_abs_deviation"] = 0.0
    problems = cross_check_record_problems(tampered)
    assert any("max_abs_deviation" in problem for problem in problems)
    tampered = copy.deepcopy(report)
    tampered["checks"]["partial_charges_valid"]["evidence"]["model"]["deviations"] = []
    problems = cross_check_record_problems(tampered)
    assert any("deviations" in problem for problem in problems)


def test_record_checker_rejects_inconsistent_coordinates_and_counts():
    case = make_case("CC")
    report = evaluate(case)
    tampered = copy.deepcopy(report)
    tampered["coordinates"]["max_deviation_angstrom"] = 0.5
    assert any(
        "coordinates.max_deviation_angstrom" in problem
        for problem in cross_check_record_problems(tampered)
    )
    tampered = copy.deepcopy(report)
    tampered["checks"]["atom_counts_match"]["evidence"]["sdf"]["atoms"] = 9
    assert any(
        "atom_counts_match" in problem
        for problem in cross_check_record_problems(tampered)
    )
    tampered = copy.deepcopy(report)
    tampered["checks"]["atom_counts_match"]["evidence"]["mapping"]["rows"] = 7
    assert any(
        "atom_counts_match" in problem
        for problem in cross_check_record_problems(tampered)
    )


@pytest.mark.parametrize("field,bad", [("model_sum", 10**400), ("max_abs_deviation", -1)])
def test_model_number_schema_and_checker(field, bad):
    report = evaluate(make_case("CC"))
    report["checks"]["partial_charges_valid"]["evidence"]["model"][field] = bad
    with pytest.raises(ConfigError):
        validate_document(report, SCHEMA, "report")
    assert any(field in error for error in cross_check_record_problems(report))


@pytest.mark.parametrize("key", ["pdbqt_atoms", "max_charge", "sum_charge"])
def test_written_charge_evidence_must_be_possible(key):
    report = evaluate(make_case("CCO"))
    evidence = report["checks"]["partial_charges_valid"]["evidence"]
    evidence[key] = 99
    if key == "sum_charge":
        evidence["net_deviation_from_formal_charge"] = 99
    assert cross_check_record_problems(report)


def test_coordinate_deviation_cannot_be_negative_or_overflow():
    report = evaluate(make_case("CC"))
    report["coordinates"]["max_deviation_angstrom"] = -0.1
    with pytest.raises(ConfigError):
        validate_document(report, SCHEMA, "report")
    report["coordinates"]["max_deviation_angstrom"] = 10**5000
    assert any("max_deviation_angstrom" in error for error in cross_check_record_problems(report))


def test_validate_document_refuses_structurally_bad_reports():
    case = make_case("CC")
    report = evaluate(case)
    validate_document(report, SCHEMA, "report")
    bad = dict(report)
    del bad["charge_model"]
    with pytest.raises(ConfigError):
        validate_document(bad, SCHEMA, "report")
    bad = copy.deepcopy(report)
    bad["checks"]["bond_orders_match"]["reason_codes"] = ["pdbqt_reconstruction_mismatch"]
    with pytest.raises(ConfigError):
        validate_document(bad, SCHEMA, "report")
    bad = copy.deepcopy(report)
    bad["checks"]["bond_orders_match"]["verdict"] = "not_evaluable"
    with pytest.raises(ConfigError):
        validate_document(bad, SCHEMA, "report")
    bad = copy.deepcopy(report)
    bad["checks"]["bond_orders_match"]["verdict"] = "failed"
    bad["checks"]["bond_orders_match"]["reason_codes"] = ["pdbqt_reconstruction_mismatch"]
    bad["checks"]["bond_orders_match"]["differences"] = ["x"]
    with pytest.raises(ConfigError):
        validate_document(bad, SCHEMA, "report")
    bad = copy.deepcopy(report)
    bad["status"] = "failed"
    with pytest.raises(ConfigError):
        validate_document(bad, SCHEMA, "report")
    bad = copy.deepcopy(report)
    bad["checks"]["bond_orders_match"]["parties"] = ["sdf", "rebuilt"]
    with pytest.raises(ConfigError):
        validate_document(bad, SCHEMA, "report")
    bad = copy.deepcopy(report)
    bad["notes"] = ["x", "x"]
    with pytest.raises(ConfigError):
        validate_document(bad, SCHEMA, "report")
    bad = copy.deepcopy(report)
    bad["charge_model"] = "espaloma"
    with pytest.raises(ConfigError):
        validate_document(bad, SCHEMA, "report")


# --- input errors --------------------------------------------------------------------------------
def test_evaluate_refuses_mismatched_or_malformed_inputs():
    case = make_case("CC")
    other_protocol = ligand_protocol()
    other_protocol["preparation"]["meeko"]["double_bond_penalty"] = 405
    with pytest.raises(InputError) as caught:
        _compare_parties(
            other_protocol, case.preparation, case.mapping, case.rebuild
        )
    assert "different protocol" in str(caught.value) or "protocol" in str(caught.value)
    preparation = SimpleNamespace(
        record=case.preparation.record, files={"ligand_sdf": "not bytes"}
    )
    with pytest.raises(InputError):
        _compare_parties(case.protocol, preparation, case.mapping, case.rebuild)
    broken = SimpleNamespace(
        mapping=case.mapping.mapping,
        reverse=case.mapping.reverse,
        counts=case.mapping.counts,
        files={},
    )
    with pytest.raises(InputError):
        _compare_parties(case.protocol, case.preparation, broken, case.rebuild)
    rebuild = SimpleNamespace(
        status="unknown", reason_codes=(), record=case.rebuild.record, molecule=None
    )
    with pytest.raises(InputError):
        _compare_parties(case.protocol, case.preparation, case.mapping, rebuild)


# --- chem primitive ------------------------------------------------------------------------------
def test_gasteiger_charges_sum_to_the_formal_charge_and_leave_the_input_unchanged():
    molecule = chem.with_hydrogens(chem.molecule_from_smiles("CCO"))
    charges = chem.gasteiger_charges(molecule)
    assert len(charges) == molecule.GetNumAtoms()
    assert abs(math.fsum(charges)) < 1e-9
    assert all(not atom.HasProp("_GasteigerCharge") for atom in molecule.GetAtoms())
    assert chem.gasteiger_charges(molecule) == charges
    charged = chem.with_hydrogens(chem.molecule_from_smiles("CC(=O)[O-]"))
    assert abs(math.fsum(chem.gasteiger_charges(charged)) + 1.0) < 1e-9


def test_hydrogen_owner_not_bonded_in_the_sdf_fails_the_heavy_graph_check():
    case = make_case("CCO")
    rows = copy.deepcopy(list(case.mapping.mapping))
    hydrogen_rows = [row for row in rows if row["element"] == "H"]
    moved = next(row for row in hydrogen_rows if row["owner_sdf_atom_index"] == 0)
    moved["owner_sdf_atom_index"] = 2
    mapping = SimpleNamespace(
        mapping=tuple(rows),
        reverse=case.mapping.reverse,
        counts=case.mapping.counts,
        files=case.mapping.files,
    )
    report = _compare_parties(case.protocol, case.preparation, mapping, case.rebuild)
    assert report["checks"]["heavy_atom_graph_match"]["verdict"] == "failed"
    assert any(
        "hydrogen row" in text and "not bonded" in text
        for text in report["checks"]["heavy_atom_graph_match"]["differences"]
    )
    assert report["checks"]["atom_counts_match"]["verdict"] == "failed"


def test_malformed_inputs_raise_input_error_and_never_a_report():
    case = make_case("CC")
    bad_counts = dict(case.mapping.counts)
    bad_counts["sdf_atoms"] = 1
    mapping = SimpleNamespace(
        mapping=case.mapping.mapping,
        reverse=case.mapping.reverse,
        counts=bad_counts,
        files=case.mapping.files,
    )
    with pytest.raises(InputError):
        _compare_parties(case.protocol, case.preparation, mapping, case.rebuild)
    no_version = copy.deepcopy(case.rebuild.record)
    no_version["toolkit_version"] = ""
    rebuild = SimpleNamespace(
        status="rebuilt", reason_codes=(), record=no_version, molecule=None
    )
    with pytest.raises(InputError):
        _compare_parties(case.protocol, case.preparation, case.mapping, rebuild)
    no_charge = copy.deepcopy(case.rebuild.record)
    del no_charge["structure"]["atoms"][0]["partial_charge"]
    rebuild = SimpleNamespace(
        status="rebuilt", reason_codes=(), record=no_charge, molecule=None
    )
    with pytest.raises(InputError):
        _compare_parties(case.protocol, case.preparation, case.mapping, rebuild)
    record = copy.deepcopy(case.preparation.record)
    record["ligand_state_id"] = "not-an-id"
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    with pytest.raises(InputError):
        _compare_parties(case.protocol, preparation, case.mapping, case.rebuild)
    record = copy.deepcopy(case.preparation.record)
    record["stereo_preservation"]["status"] = "maybe"
    preparation = SimpleNamespace(record=record, files=case.preparation.files)
    with pytest.raises(InputError):
        _compare_parties(case.protocol, preparation, case.mapping, case.rebuild)
