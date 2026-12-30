"""M3.3.4.1 regression guards for forged rebuild reports (F02/F03).

These tests mutate reports produced from the existing synthetic M3.3.4 PDBQT literals.
F02 covers semantic cross-checks between REMARK facts, the rebuilt molecule and the
torsion tree. F03 covers the required one-based ``molecule.smiles_idx`` and
``molecule.h_parent`` replay arrays. Every semantic mutation is schema-valid, so a
non-empty, field-addressed problem from ``rebuild_record_problems`` is the guard being
tested. No docking result or scientific validation claim is implied.
"""

from __future__ import annotations

import copy

import pytest
from test_docking_rebuild import BUTENE, ETHANOL_H, FLUORO

from rnp.config import load_schema, schema_validator
from rnp.docking.rebuild import (
    STATUS_REBUILT,
    rebuild_ligand_from_pdbqt,
    rebuild_record_problems,
)

SCHEMA_NAME = "dock_pdbqt_rebuild"
SCHEMA = load_schema(SCHEMA_NAME)
VALIDATOR = schema_validator(SCHEMA)


def _record(text: str) -> dict:
    rebuilt = rebuild_ligand_from_pdbqt(text.encode("ascii"))
    assert rebuilt.status == STATUS_REBUILT
    assert rebuild_record_problems(rebuilt.record) == []
    return rebuilt.record


@pytest.fixture(scope="module")
def ethanol_record() -> dict:
    return _record(ETHANOL_H)


@pytest.fixture(scope="module")
def fluoro_record() -> dict:
    return _record(FLUORO)


@pytest.fixture(scope="module")
def butene_record() -> dict:
    return _record(BUTENE)


def _at(record: dict, path: tuple, value) -> dict:
    forged = copy.deepcopy(record)
    node = forged
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return forged


def _without(record: dict, path: tuple[str, ...]) -> dict:
    forged = copy.deepcopy(record)
    node = forged
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return forged


def _assert_report_guard(record: dict, expected_field: str) -> list[str]:
    assert list(VALIDATOR.iter_errors(record)) == []
    problems = rebuild_record_problems(record)
    assert problems, f"rebuild_record_problems accepted a forged report at {expected_field}"
    assert any(expected_field in problem for problem in problems), problems
    return problems


def _bond_map(record: dict) -> dict[tuple[int, int], str]:
    return {
        (bond["atom_1"], bond["atom_2"]): bond["bond_type"]
        for bond in record["molecule"]["bonds"]
    }


# F02: REMARK facts, molecule graph and torsion tree must agree with one another.
def test_remarks_smiles_mismatch_is_located(ethanol_record: dict) -> None:
    forged = _at(ethanol_record, ("remarks", "smiles"), "NNN")

    _assert_report_guard(forged, "remarks.smiles")


def test_molecule_smiles_mismatch_is_located(ethanol_record: dict) -> None:
    forged = _at(ethanol_record, ("molecule", "smiles"), "O")

    _assert_report_guard(forged, "molecule.smiles")


def test_single_bond_relabelled_as_triple_is_located(ethanol_record: dict) -> None:
    bond_index = next(
        index
        for index, bond in enumerate(ethanol_record["molecule"]["bonds"])
        if bond["bond_type"] == "single"
    )
    forged = _at(ethanol_record, ("molecule", "bonds", bond_index, "bond_type"), "triple")

    _assert_report_guard(forged, f"molecule.bonds[{bond_index}]")


def test_chiral_center_moved_to_hydrogen_is_located(fluoro_record: dict) -> None:
    molecule = fluoro_record["molecule"]
    stereo_index, stereo = next(
        (index, element)
        for index, element in enumerate(molecule["stereo_elements"])
        if element["kind"] == "atom"
    )
    center = stereo["atoms"][0]
    hydrogen = next(
        bond["atom_2"] if bond["atom_1"] == center else bond["atom_1"]
        for bond in molecule["bonds"]
        if center in (bond["atom_1"], bond["atom_2"])
        and molecule["atoms"][
            bond["atom_2"] if bond["atom_1"] == center else bond["atom_1"]
        ]["element"]
        == "H"
    )
    forged = _at(
        fluoro_record,
        ("molecule", "stereo_elements", stereo_index, "atoms"),
        [hydrogen],
    )

    _assert_report_guard(forged, f"molecule.stereo_elements[{stereo_index}].atoms")


@pytest.mark.parametrize("target", ["nonbonded", "single"])
def test_bond_stereo_must_point_to_a_double_bond(
    butene_record: dict, target: str
) -> None:
    molecule = butene_record["molecule"]
    stereo_index, stereo = next(
        (index, element)
        for index, element in enumerate(molecule["stereo_elements"])
        if element["kind"] == "bond"
    )
    bonds = _bond_map(butene_record)
    if target == "single":
        pair = next(pair for pair, bond_type in bonds.items() if bond_type == "single")
    else:
        pair = next(
            (first, second)
            for first in range(molecule["atom_count"])
            for second in range(first + 1, molecule["atom_count"])
            if (first, second) not in bonds
        )
    assert pair != tuple(stereo["atoms"])
    forged = _at(
        butene_record,
        ("molecule", "stereo_elements", stereo_index, "atoms"),
        list(pair),
    )

    _assert_report_guard(forged, f"molecule.stereo_elements[{stereo_index}].atoms")


def test_branch_endpoints_must_be_bonded(ethanol_record: dict) -> None:
    branch = ethanol_record["structure"]["torsion_tree"]["branches"][0]
    branch_atoms = set(branch["atoms"])
    bonds = _bond_map(ethanol_record)
    new_parent = next(
        atom
        for atom in ethanol_record["structure"]["torsion_tree"]["root"]
        if atom not in branch_atoms
        and (min(atom, branch["first"]), max(atom, branch["first"])) not in bonds
    )
    assert new_parent != branch["parent"]
    forged = _at(
        ethanol_record,
        ("structure", "torsion_tree", "branches", 0, "parent"),
        new_parent,
    )

    _assert_report_guard(forged, "structure.torsion_tree.branches[0].parent")


def test_h_parent_pair_count_must_match_the_replay_array(ethanol_record: dict) -> None:
    forged = _at(ethanol_record, ("remarks", "h_parent_pairs"), 99)

    _assert_report_guard(forged, "remarks.h_parent_pairs")


# F03: the new replay arrays are one-based, unique and aligned to the rebuilt graph.
@pytest.mark.parametrize("mutation", ["duplicate_smiles_index", "misaligned_serial"])
def test_molecule_smiles_idx_rejects_duplicate_or_misaligned_pairs(
    fluoro_record: dict, mutation: str
) -> None:
    forged = copy.deepcopy(fluoro_record)
    pairs = forged["molecule"]["smiles_idx"]
    if mutation == "duplicate_smiles_index":
        pairs[1][0] = pairs[0][0]
    else:
        atoms = forged["molecule"]["atoms"]
        first, second = next(
            (first, second)
            for first in range(len(pairs))
            for second in range(first + 1, len(pairs))
            if atoms[pairs[first][1] - 1]["element"]
            != atoms[pairs[second][1] - 1]["element"]
        )
        pairs[first][1], pairs[second][1] = pairs[second][1], pairs[first][1]

    _assert_report_guard(forged, "molecule.smiles_idx")


@pytest.mark.parametrize("mutation", ["duplicate_child", "misaligned_parent"])
def test_molecule_h_parent_rejects_duplicate_or_misaligned_pairs(
    fluoro_record: dict, mutation: str
) -> None:
    forged = copy.deepcopy(fluoro_record)
    pairs = forged["molecule"]["h_parent"]
    if mutation == "duplicate_child":
        pairs[1] = copy.deepcopy(pairs[0])
    else:
        atom_count = forged["remarks"]["smiles_atom_count"]
        pairs[0][0] = pairs[0][0] % atom_count + 1

    _assert_report_guard(forged, "molecule.h_parent")


@pytest.mark.parametrize("field", ["smiles_idx", "h_parent"])
def test_schema_requires_the_new_molecule_replay_arrays(
    ethanol_record: dict, field: str
) -> None:
    forged = _without(ethanol_record, ("molecule", field))
    errors = list(VALIDATOR.iter_errors(forged))

    assert any(
        list(error.absolute_path) == ["molecule"] and field in error.message
        for error in errors
    )
    problems = rebuild_record_problems(forged)
    assert problems
    assert any("molecule" in problem and field in problem for problem in problems)


@pytest.mark.parametrize("field", ["smiles_idx", "h_parent"])
def test_new_molecule_replay_arrays_are_one_based(
    ethanol_record: dict, field: str
) -> None:
    for column in (0, 1):
        forged = copy.deepcopy(ethanol_record)
        forged["molecule"][field][0][column] = 0
        errors = list(VALIDATOR.iter_errors(forged))

        assert any(
            list(error.absolute_path)[:2] == ["molecule", field] for error in errors
        ), (column, errors)
        problems = rebuild_record_problems(forged)
        assert problems
        assert any(f"molecule.{field}" in problem for problem in problems)
