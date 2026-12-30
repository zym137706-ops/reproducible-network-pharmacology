"""M3.3.4.1 boundary hardening for the independent PDBQT rebuild.

The PDBQT literal is the synthetic ethanol sample used by the M3.3.4 tests. These cases
pin two boundaries: damaged REMARK evidence takes precedence over missing evidence, and
the report checker never hands an integral float to Python range/index operations.
"""

from __future__ import annotations

import math
from collections.abc import Iterator
from typing import Any

import pytest

from rnp.docking.rebuild import (
    STATUS_FAILED,
    STATUS_INSUFFICIENT_INFORMATION,
    rebuild_ligand_from_pdbqt,
    rebuild_record_problems,
)

_PDBQT_LINES = (
    "REMARK SMILES CCO",
    "REMARK SMILES IDX 1 1 2 2 3 3",
    "REMARK H PARENT 3 4",
    "REMARK INDEX MAP 1 1 2 2 3 3 9 4",
    "ROOT",
    "ATOM      1  C   UNL     1      -0.819   0.382  -0.230  1.00  0.00    +0.034 C ",
    "ATOM      2  C   UNL     1       0.321  -0.613  -0.307  1.00  0.00    +0.152 C ",
    "ENDROOT",
    "BRANCH   2   3",
    "ATOM      3  O   UNL     1       1.500   0.035  -0.764  1.00  0.00    -0.397 OA",
    "ATOM      4  H   UNL     1       1.710   0.741  -0.130  1.00  0.00    +0.210 HD",
    "ENDBRANCH   2   3",
    "TORSDOF 1",
)
_PDBQT = "\n".join(_PDBQT_LINES)
_IDX = "REMARK SMILES IDX 1 1 2 2 3 3"


def _bytes(text: str) -> bytes:
    return text.encode("ascii")


@pytest.mark.parametrize(
    ("text", "note_fragment"),
    (
        (
            _PDBQT.replace("REMARK SMILES CCO\n", "", 1).replace(
                _IDX, "REMARK SMILES IDX 1 1 2 2 3", 1
            ),
            "not a sequence of integer pairs",
        ),
        (
            _PDBQT.replace("REMARK SMILES CCO\n", "", 1).replace(
                _IDX, "REMARK SMILES IDX 1 1 2 2 3 nope", 1
            ),
            "token 'nope' is not an integer",
        ),
        (
            _PDBQT.replace("REMARK SMILES IDX 1 1 2 2 3 3\n", "", 1).replace(
                "REMARK H PARENT 3 4", "REMARK H PARENT 3", 1
            ),
            "not a sequence of integer pairs",
        ),
        (
            _PDBQT.replace("REMARK SMILES IDX 1 1 2 2 3 3\n", "", 1).replace(
                "REMARK H PARENT 3 4", "REMARK H PARENT 3 nope", 1
            ),
            "token 'nope' is not an integer",
        ),
    ),
    ids=("odd-idx-and-no-smiles", "bad-idx-token-and-no-smiles",
         "odd-h-parent-and-no-idx", "bad-h-parent-token-and-no-idx"),
)
def test_malformed_pairs_take_priority_over_missing_remarks(text, note_fragment):
    rebuilt = rebuild_ligand_from_pdbqt(_bytes(text))
    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == ("pdbqt_reconstruction_mismatch",)
    assert rebuilt.molecule is None
    assert rebuild_record_problems(rebuilt.record) == []
    assert any(note_fragment in note for note in rebuilt.notes), rebuilt.notes


@pytest.mark.parametrize(
    ("text", "note_fragment"),
    (
        (
            _PDBQT.replace("REMARK SMILES CCO", "REMARK SMILES C1CC", 1).replace(
                _IDX + "\n", "", 1
            ),
            "not a SMILES the toolkit can parse",
        ),
        (
            _PDBQT.replace("REMARK SMILES CCO", "REMARK SMILES ", 1).replace(
                "REMARK H PARENT 3 4\n", "", 1
            ),
            "the value is empty",
        ),
    ),
    ids=("unparseable-smiles-and-no-idx", "empty-smiles-and-no-h-parent"),
)
def test_unparseable_smiles_takes_priority_over_missing_remarks(text, note_fragment):
    rebuilt = rebuild_ligand_from_pdbqt(_bytes(text))
    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == ("pdbqt_reconstruction_mismatch",)
    assert rebuilt.molecule is None
    assert rebuild_record_problems(rebuilt.record) == []
    assert any(note_fragment in note for note in rebuilt.notes), rebuilt.notes


@pytest.mark.parametrize(
    "text",
    (
        _PDBQT.replace("REMARK SMILES CCO\n", "", 1),
        _PDBQT.replace(_IDX + "\n", "", 1),
        _PDBQT.replace("REMARK H PARENT 3 4\n", "", 1),
        "\n".join(_PDBQT_LINES[4:]),
    ),
    ids=("no-smiles", "no-smiles-idx", "no-h-parent", "no-remarks"),
)
def test_pure_missing_remarks_remain_insufficient(text):
    rebuilt = rebuild_ligand_from_pdbqt(_bytes(text))
    assert rebuilt.status == STATUS_INSUFFICIENT_INFORMATION
    assert rebuilt.reason_codes == ("missing_pdbqt_remark",)
    assert rebuilt.molecule is None
    assert rebuild_record_problems(rebuilt.record) == []


def _record() -> dict[str, Any]:
    """One schema-valid synthetic rebuild report, independent of the generator."""
    return {
        "schema_version": "1.0",
        "pdbqt_sha256": "0" * 64,
        "toolkit_version": "2026.09.1",
        "status": "rebuilt",
        "reason_codes": [],
        "structure": {
            "atom_count": 4,
            "atoms": [
                {
                    "pdbqt_atom_index": 0,
                    "ad4_atom_type": "C",
                    "x": -0.819,
                    "y": 0.382,
                    "z": -0.230,
                    "partial_charge": 0.034,
                },
                {
                    "pdbqt_atom_index": 1,
                    "ad4_atom_type": "C",
                    "x": 0.321,
                    "y": -0.613,
                    "z": -0.307,
                    "partial_charge": 0.152,
                },
                {
                    "pdbqt_atom_index": 2,
                    "ad4_atom_type": "OA",
                    "x": 1.500,
                    "y": 0.035,
                    "z": -0.764,
                    "partial_charge": -0.397,
                },
                {
                    "pdbqt_atom_index": 3,
                    "ad4_atom_type": "HD",
                    "x": 1.710,
                    "y": 0.741,
                    "z": -0.130,
                    "partial_charge": 0.210,
                },
            ],
            "torsion_tree": {
                "root": [0, 1],
                "branches": [{"parent": 1, "first": 2, "atoms": [2, 3]}],
                "torsdof": 1,
                "flexibility_score": None,
            },
        },
        "remarks": {
            "smiles_present": True,
            "smiles_idx_present": True,
            "h_parent_present": True,
            "index_map_present": True,
            "smiles": "CCO",
            "smiles_atom_count": 3,
            "smiles_idx_pairs": 3,
            "h_parent_pairs": 1,
        },
        "molecule": {
            "atom_count": 4,
            "heavy_atoms": 3,
            "hydrogen_atoms": 1,
            "retained_polar_hydrogens": 1,
            "retained_nonpolar_hydrogens": 0,
            "merged_hydrogens": 5,
            "bond_count": 3,
            "smiles": "CCO",
            "formal_charge": 0,
            "partial_charge_sum": -0.001,
            "atoms": [
                {
                    "pdbqt_atom_index": 0,
                    "element": "C",
                    "ad4_atom_type": "C",
                    "formal_charge": 0,
                    "aromatic": False,
                    "retained_hydrogens": 0,
                    "merged_hydrogens": 3,
                },
                {
                    "pdbqt_atom_index": 1,
                    "element": "C",
                    "ad4_atom_type": "C",
                    "formal_charge": 0,
                    "aromatic": False,
                    "retained_hydrogens": 0,
                    "merged_hydrogens": 2,
                },
                {
                    "pdbqt_atom_index": 2,
                    "element": "O",
                    "ad4_atom_type": "OA",
                    "formal_charge": 0,
                    "aromatic": False,
                    "retained_hydrogens": 1,
                    "merged_hydrogens": 0,
                },
                {
                    "pdbqt_atom_index": 3,
                    "element": "H",
                    "ad4_atom_type": "HD",
                    "formal_charge": 0,
                    "aromatic": False,
                    "retained_hydrogens": 0,
                    "merged_hydrogens": 0,
                },
            ],
            "bonds": [
                {"atom_1": 0, "atom_2": 1, "bond_type": "single"},
                {"atom_1": 1, "atom_2": 2, "bond_type": "single"},
                {"atom_1": 2, "atom_2": 3, "bond_type": "single"},
            ],
            "stereo_elements": [],
            "smiles_idx": [[1, 1], [2, 2], [3, 3]],
            "h_parent": [[3, 4]],
        },
        "notes": [],
    }


def _set_path(record: dict[str, Any], path: tuple[str | int, ...], value: Any) -> None:
    node: Any = record
    for part in path[:-1]:
        node = node[part]
    node[path[-1]] = value


def _integer_paths(
    value: Any, prefix: tuple[str | int, ...] = ()
) -> Iterator[tuple[str | int, ...]]:
    if isinstance(value, dict):
        for key, item in value.items():
            yield from _integer_paths(item, (*prefix, key))
    elif isinstance(value, list):
        for index, item in enumerate(value):
            yield from _integer_paths(item, (*prefix, index))
    elif type(value) is int:
        yield prefix


def _path_text(path: tuple[str | int, ...]) -> str:
    text = ""
    for part in path:
        if isinstance(part, int):
            text += f"[{part}]"
        else:
            text = f"{text}.{part}" if text else part
    return text


_INTEGER_PATHS = tuple(_integer_paths(_record()))


@pytest.mark.parametrize("path", _INTEGER_PATHS, ids=_path_text)
def test_every_integer_float_position_is_reported_by_field(path):
    record = _record()
    node: Any = record
    for part in path:
        node = node[part]
    _set_path(record, path, float(node))
    problems = rebuild_record_problems(record)
    field = _path_text(path)
    assert any(
        field in problem and "expected an integer" in problem for problem in problems
    ), (field, problems)


def test_integer_float_in_stereo_element_is_reported_by_field():
    record = _record()
    record["molecule"]["stereo_elements"] = [
        {"kind": "atom", "atoms": [0], "declared": "S", "perceived": "S"}
    ]
    _set_path(record, ("molecule", "stereo_elements", 0, "atoms", 0), 4.0)
    problems = rebuild_record_problems(record)
    assert any(
        "molecule.stereo_elements[0].atoms[0]" in problem
        and "expected an integer" in problem
        for problem in problems
    ), problems


@pytest.mark.parametrize(
    ("path", "value", "field"),
    (
        (("structure", "atoms", 0, "x"), math.nan, "x"),
        (("structure", "atoms", 0, "y"), math.inf, "y"),
        (("structure", "torsion_tree", "flexibility_score"), math.inf, "flexibility_score"),
        (("molecule", "partial_charge_sum"), math.nan, "partial_charge_sum"),
    ),
)
def test_nonfinite_numbers_are_reported_without_exception(path, value, field):
    record = _record()
    _set_path(record, path, value)
    problems = rebuild_record_problems(record)
    assert any(
        field in problem and "non-finite" in problem for problem in problems
    ), problems


def test_coordinates_and_score_remain_number_fields():
    record = _record()
    record["structure"]["atoms"][0]["x"] = 4.0
    record["structure"]["torsion_tree"]["flexibility_score"] = 4.0
    assert rebuild_record_problems(record) == []


@pytest.mark.parametrize(
    "path",
    (
        ("structure", "atom_count"),
        ("molecule", "atom_count"),
    ),
)
def test_oversized_counts_do_not_raise(path):
    record = _record()
    _set_path(record, path, 10**100)
    problems = rebuild_record_problems(record)
    assert any("atom_count" in problem for problem in problems), problems


@pytest.mark.parametrize(
    ("path", "field"),
    (
        (("structure", "torsion_tree", "branches", 0, "parent"), "branches[0].parent"),
        (("molecule", "bonds", 0, "atom_1"), "bonds[0]"),
    ),
)
def test_oversized_indices_are_reported_without_exception(path, field):
    record = _record()
    _set_path(record, path, 10**100)
    problems = rebuild_record_problems(record)
    assert any(field in problem for problem in problems), problems
