"""Guards for the M3.3.4 rebuild report's torsion-tree checks (F03)."""

from __future__ import annotations

import pytest

from rnp.docking.rebuild import _structure_problems

LOCATION = "pdbqt_rebuild"


def _structure(
    *,
    atom_count: int,
    root: list[int],
    branches: list[tuple[int, int, list[int]]],
    torsdof: int,
    flexibility_score: float | int | None = None,
    rows: int | None = None,
) -> dict:
    """Build only the structure fragment consumed by ``_structure_problems``."""
    row_count = atom_count if rows is None else rows
    return {
        "atom_count": atom_count,
        "atoms": [
            {
                "pdbqt_atom_index": index,
                "ad4_atom_type": "C",
                "x": 0.0,
                "y": 0.0,
                "z": 0.0,
                "partial_charge": 0.0,
            }
            for index in range(row_count)
        ],
        "torsion_tree": {
            "root": root,
            "branches": [
                {"parent": parent, "first": first, "atoms": atoms}
                for parent, first, atoms in branches
            ],
            "torsdof": torsdof,
            "flexibility_score": flexibility_score,
        },
    }


def _valid_structure(**overrides) -> dict:
    values = {
        "atom_count": 5,
        "root": [0, 1],
        "branches": [(1, 2, [2]), (2, 3, [3]), (1, 4, [4])],
        "torsdof": 3,
        "flexibility_score": None,
    }
    values.update(overrides)
    return _structure(**values)


def test_zero_based_tree_accepts_nested_and_sibling_parent_groups():
    assert _structure_problems(_valid_structure(), LOCATION) == []


@pytest.mark.parametrize(
    ("root", "branches"),
    [
        ([0], [(0, 1, [1, 3]), (1, 2, [2, 4])]),
        ([1, 0], [(1, 2, [2, 3, 4])]),
        ([0, 2], [(0, 1, [1, 3, 4])]),
        ([0, 1], [(0, 2, [2, 4, 3])]),
        ([0, 1], [(0, 2, [2, 4]), (1, 3, [3])]),
    ],
)
def test_group_order_must_be_possible_in_the_atom_stream(root, branches):
    structure = _valid_structure(root=root, branches=branches, torsdof=len(branches))
    assert _structure_problems(structure, LOCATION)


@pytest.mark.parametrize("member", [-1, 2])
def test_tree_atom_indices_must_be_in_the_zero_based_range(member):
    structure = _structure(
        atom_count=2,
        root=[0, member],
        branches=[(0, 1, [1])],
        torsdof=1,
    )
    problems = _structure_problems(structure, LOCATION)
    assert any("zero-based range 0..1" in problem for problem in problems)


def test_tree_groups_must_cover_each_atom_once():
    duplicated = _structure(
        atom_count=3,
        root=[0, 1],
        branches=[(0, 1, [1])],
        torsdof=1,
    )
    problems = _structure_problems(duplicated, LOCATION)
    assert any("placed more than once" in problem for problem in problems)
    assert any("missing [2]" in problem for problem in problems)

    missing = _structure(
        atom_count=3,
        root=[0],
        branches=[(0, 1, [1])],
        torsdof=1,
    )
    problems = _structure_problems(missing, LOCATION)
    assert any("missing [2]" in problem for problem in problems)


def test_large_atom_count_does_not_materialize_the_expected_range():
    atom_count = 10**12
    structure = _structure(
        atom_count=atom_count,
        rows=1,
        root=[0],
        branches=[],
        torsdof=0,
    )
    problems = _structure_problems(structure, LOCATION)
    assert any("structure.atom_count" in problem for problem in problems)
    assert any(
        f"missing {atom_count - 1} atom(s)" in problem for problem in problems
    )


def test_branch_parent_must_belong_to_a_preceding_open_group():
    later = _structure(
        atom_count=3,
        root=[0],
        branches=[(2, 1, [1]), (0, 2, [2])],
        torsdof=2,
    )
    problems = _structure_problems(later, LOCATION)
    assert any("branches[0].parent" in problem for problem in problems)
    assert any("comes after this branch" in problem for problem in problems)

    own = _structure(
        atom_count=2,
        root=[0],
        branches=[(1, 1, [1])],
        torsdof=1,
    )
    problems = _structure_problems(own, LOCATION)
    assert any("inside its own branch" in problem for problem in problems)

    closed = _structure(
        atom_count=6,
        root=[0, 1, 2],
        branches=[(0, 3, [3]), (0, 4, [4]), (3, 5, [5])],
        torsdof=3,
    )
    problems = _structure_problems(closed, LOCATION)
    assert any("not an open parent group" in problem for problem in problems)


def test_branch_first_atoms_must_follow_branch_line_order():
    structure = _structure(
        atom_count=3,
        root=[0],
        branches=[(0, 2, [2]), (0, 1, [1])],
        torsdof=2,
    )
    problems = _structure_problems(structure, LOCATION)
    assert any("increasing zero-based first-atom order" in problem for problem in problems)


def test_branch_parent_must_be_written_before_its_first_atom():
    structure = _structure(
        atom_count=4,
        root=[0, 3],
        branches=[(3, 1, [1]), (0, 2, [2])],
        torsdof=2,
    )
    problems = _structure_problems(structure, LOCATION)
    assert any("must appear before the branch first atom" in problem for problem in problems)


@pytest.mark.parametrize("score", [0.0, 2.5, -1.0])
def test_numeric_flexibility_score_allows_torsdof_to_differ_from_branch_count(score):
    structure = _structure(
        atom_count=4,
        root=[0, 1],
        branches=[(0, 2, [2]), (0, 3, [3])],
        torsdof=7,
        flexibility_score=score,
    )
    assert _structure_problems(structure, LOCATION) == []


def test_null_flexibility_score_requires_torsdof_to_equal_branch_count():
    structure = _structure(
        atom_count=4,
        root=[0, 1],
        branches=[(0, 2, [2]), (0, 3, [3])],
        torsdof=7,
        flexibility_score=None,
    )
    problems = _structure_problems(structure, LOCATION)
    assert any("structure.torsion_tree.torsdof" in problem for problem in problems)
    assert any("number of branches" in problem for problem in problems)
