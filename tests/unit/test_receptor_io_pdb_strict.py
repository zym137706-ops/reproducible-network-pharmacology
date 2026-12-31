"""Strict read-back tests for the prepared-receptor PDB parser."""

from __future__ import annotations

import pytest

from rnp.docking._receptor_io import (
    PDB_LINE_WIDTH,
    PdbAtom,
    format_pdb_atom_line,
    parse_pdb_atoms,
)

ATOM_ROWS = (
    (1, "CA", "ALA", "A", 10, "", 12.345, -0.125, 99.999, "C"),
    (2, "N", "GLY", "A", 11, "B", -1.5, 2.25, 0.0, "N"),
    (3, "O", "ALA", "B", -2, "", 0.0, 10.0, -20.0, "O"),
)


def _atom_lines() -> list[str]:
    return [format_pdb_atom_line(*row) for row in ATOM_ROWS]


def _writer_shaped_text() -> str:
    return "\n".join(_atom_lines()) + "\nEND\n"


def _raise_fragments(text: str, *fragments: str) -> None:
    with pytest.raises(ValueError) as caught:
        parse_pdb_atoms(text)
    message = str(caught.value)
    for fragment in fragments:
        assert fragment in message


def test_writer_shaped_text_parses_expected_rows() -> None:
    rows = parse_pdb_atoms(_writer_shaped_text())

    assert rows == [
        PdbAtom(
            serial=1,
            atom_name="CA",
            resname="ALA",
            chain="A",
            resnum=10,
            icode="",
            x=12.345,
            y=-0.125,
            z=99.999,
            element="C",
        ),
        PdbAtom(
            serial=2,
            atom_name="N",
            resname="GLY",
            chain="A",
            resnum=11,
            icode="B",
            x=-1.5,
            y=2.25,
            z=0.0,
            element="N",
        ),
        PdbAtom(
            serial=3,
            atom_name="O",
            resname="ALA",
            chain="B",
            resnum=-2,
            icode="",
            x=0.0,
            y=10.0,
            z=-20.0,
            element="O",
        ),
    ]
    assert all(len(line) == PDB_LINE_WIDTH for line in _atom_lines())


def test_pdb_line_width_is_unchanged() -> None:
    assert PDB_LINE_WIDTH == 79


def test_missing_end_is_rejected_with_line_count() -> None:
    first, second, _third = _atom_lines()

    _raise_fragments(
        f"{first}\n{second}\n",
        "PDB text must end with a single END record",
        "2 lines",
    )


def test_garbage_ter_record_between_atoms_is_rejected() -> None:
    first, second, third = _atom_lines()

    _raise_fragments(
        f"{first}\nTER NOT A REAL RECORD\n{second}\n{third}\nEND\n",
        "line 2",
        "TER records are not part of the prepared-receptor PDB contract",
    )


def test_canonical_ter_record_between_atoms_is_rejected() -> None:
    first, second, third = _atom_lines()
    canonical_ter = f"{'TER   00004      ALA A  10':<80}"
    assert len(canonical_ter) == 80

    _raise_fragments(
        f"{first}\n{canonical_ter}\n{second}\n{third}\nEND\n",
        "line 2",
        "TER records are not part of the prepared-receptor PDB contract",
    )


def test_ter_as_final_line_instead_of_end_is_rejected() -> None:
    first, second, _third = _atom_lines()

    _raise_fragments(
        f"{first}\n{second}\nTER\n",
        "line 3",
        "TER records are not part of the prepared-receptor PDB contract",
    )


def test_atom_row_after_end_is_rejected() -> None:
    first, second, _third = _atom_lines()

    _raise_fragments(
        f"{first}\nEND\n{second}\n",
        "line 2",
        "END must be the final line",
    )


def test_two_end_lines_are_rejected() -> None:
    first, second, _third = _atom_lines()

    _raise_fragments(
        f"{first}\n{second}\nEND\nEND\n",
        "line 3",
        "END must be the final line",
    )


def test_hetatm_row_is_rejected() -> None:
    first, second, third = _atom_lines()
    hetatm = "HETATM" + second[6:]
    assert len(hetatm) == PDB_LINE_WIDTH

    _raise_fragments(
        f"{first}\n{hetatm}\n{third}\nEND\n",
        "line 2",
        "HETATM",
    )


def test_blank_interior_line_is_rejected() -> None:
    first, second, third = _atom_lines()

    _raise_fragments(
        f"{first}\n\n{second}\n{third}\nEND\n",
        "line 2",
        "blank line",
    )


def test_carriage_returns_are_rejected() -> None:
    _raise_fragments(
        _writer_shaped_text().replace("\n", "\r\n"),
        "carriage returns are not allowed",
    )


def test_malformed_atom_row_names_line_number() -> None:
    first, second, _third = _atom_lines()

    _raise_fragments(
        f"{first}\n{second[:-1]}\nEND\n",
        "line 2",
        "79",
    )
