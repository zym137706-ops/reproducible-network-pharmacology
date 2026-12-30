"""Text hardening for the independent PDBQT reader and writer-side structure checks.

These synthetic cases need no Meeko installation. They pin Meeko 0.9.0's exact
Flexibility Score record, whole-text control character rejection, and the fixed blank
columns of a 79-character ATOM record on both readers.
"""

from __future__ import annotations

import pytest

from rnp.docking import rebuild as rebuild_module
from rnp.docking.pdbqt import _InvalidStructure, _parse_structure
from rnp.docking.rebuild import STATUS_FAILED, STATUS_REBUILT, rebuild_ligand_from_pdbqt

_ATOM_LINE = (
    "ATOM      1  C   UNL     1       0.000   0.000   0.000  1.00  0.00    +0.000 C "
)
_BASE_LINES = (
    "REMARK SMILES C",
    "REMARK SMILES IDX 1 1",
    "REMARK H PARENT",
    "REMARK INDEX MAP 1 1",
    "ROOT",
    _ATOM_LINE,
    "ENDROOT",
    "TORSDOF 0",
)
_BASE = "\n".join(_BASE_LINES)
_ATOM_FIXED_BLANK_COLUMNS = (5, 6, 12, 17, 21, 27, 28, 29, 30, 67, 68, 77)


def _data(text: str) -> bytes:
    return text.encode("ascii")


def _with_score(score_line: str, *, torsdof: int = 3) -> str:
    return _BASE.replace("ROOT", f"{score_line}\nROOT", 1).replace(
        "TORSDOF 0", f"TORSDOF {torsdof}", 1
    )


@pytest.mark.parametrize(
    ("score_line", "expected"),
    [
        ("REMARK Flexibility Score:   27.500", 27.5),
        ("REMARK Flexibility Score:    0.000", 0.0),
        ("REMARK Flexibility Score:   -1.250", -1.25),
    ],
)
def test_valid_meeko_flexibility_score_is_recorded(score_line, expected):
    text = _with_score(score_line)
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))

    assert rebuilt.status == STATUS_REBUILT
    assert rebuilt.reason_codes == ()
    tree = rebuilt.record["structure"]["torsion_tree"]
    assert tree["flexibility_score"] == expected
    assert tree["torsdof"] == 3
    assert tree["branches"] == []
    assert any("Flexibility Score" in note for note in rebuilt.notes)


def test_absent_flexibility_score_is_recorded_as_null():
    rebuilt = rebuild_ligand_from_pdbqt(_data(_BASE))

    assert rebuilt.status == STATUS_REBUILT
    assert rebuilt.reason_codes == ()
    assert rebuilt.record["structure"]["torsion_tree"]["flexibility_score"] is None


@pytest.mark.parametrize(
    "score_line",
    [
        "REMARK Flexibility ScoreJUNK",
        "REMARK Flexibility Score :   27.500",
        "REMARK Flexibility Score:  27.500",
        "REMARK Flexibility Score: 27.500",
        "REMARK Flexibility Score:   27.5000",
        "REMARK Flexibility Score:   +27.500",
        "REMARK Flexibility Score:   2.75e+01",
        f"REMARK Flexibility Score: {'nan':>8}",
        f"REMARK Flexibility Score: {'inf':>8}",
        f"REMARK Flexibility Score: {'-inf':>8}",
    ],
    ids=[
        "forged-prefix",
        "space-before-colon",
        "old-wrong-width",
        "missing-width",
        "wrong-precision",
        "plus-sign",
        "exponent",
        "nan",
        "inf",
        "negative-inf",
    ],
)
def test_malformed_flexibility_score_fails(score_line):
    text = _BASE.replace("ROOT", f"{score_line}\nROOT", 1)
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))

    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == ("pdbqt_reconstruction_mismatch",)
    assert rebuilt.record["structure"] is None
    assert any("Flexibility Score" in note for note in rebuilt.notes)


def test_duplicate_flexibility_score_fails():
    score_line = "REMARK Flexibility Score:   27.500"
    text = _BASE.replace("ROOT", f"{score_line}\n{score_line}\nROOT", 1)
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))

    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == ("pdbqt_reconstruction_mismatch",)
    assert rebuilt.record["structure"] is None
    assert any("duplicate REMARK Flexibility Score" in note for note in rebuilt.notes)


def test_torsdof_mismatch_without_score_still_fails():
    text = _BASE.replace("TORSDOF 0", "TORSDOF 1", 1)
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))

    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == ("pdbqt_reconstruction_mismatch",)
    assert rebuilt.record["structure"] is None
    assert any("does not equal the number of BRANCH lines" in note for note in rebuilt.notes)


@pytest.mark.parametrize(
    "control",
    ["\r", "\t", "\x00", "\x1b", "\x7f"],
    ids=["cr", "tab", "nul", "escape", "del"],
)
def test_both_readers_reject_control_characters_except_lf(control):
    text = _BASE.replace("REMARK SMILES C", f"REMARK SMILES C{control}", 1)

    with pytest.raises(_InvalidStructure):
        _parse_structure(text, macrocycle=None)
    with pytest.raises(rebuild_module._Defect):
        rebuild_module._read_text(text)
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))
    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == ("pdbqt_reconstruction_mismatch",)
    assert rebuilt.record["structure"] is None


@pytest.mark.parametrize("column", _ATOM_FIXED_BLANK_COLUMNS)
def test_both_readers_reject_damaged_atom_fixed_blank_columns(column):
    damaged = _ATOM_LINE[: column - 1] + "X" + _ATOM_LINE[column:]
    assert len(damaged) == 79
    text = _BASE.replace(_ATOM_LINE, damaged, 1)

    with pytest.raises(_InvalidStructure):
        _parse_structure(text, macrocycle=None)
    with pytest.raises(rebuild_module._Defect):
        rebuild_module._read_text(text)
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))
    assert rebuilt.status == STATUS_FAILED
    assert rebuilt.reason_codes == ("pdbqt_reconstruction_mismatch",)
    assert rebuilt.record["structure"] is None


def test_sixth_atom_column_is_reported_as_a_fixed_blank_column():
    damaged = _ATOM_LINE[:5] + "X" + _ATOM_LINE[6:]
    text = _BASE.replace(_ATOM_LINE, damaged, 1)

    with pytest.raises(_InvalidStructure) as writer_error:
        _parse_structure(text, macrocycle=None)
    assert "ATOM fixed blank column 6" in str(writer_error.value)
    rebuilt = rebuild_ligand_from_pdbqt(_data(text))
    assert rebuilt.status == STATUS_FAILED
    assert any("ATOM fixed blank column 6" in note for note in rebuilt.notes)
