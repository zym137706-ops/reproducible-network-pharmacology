"""Pure-stdlib PDB and rigid-receptor PDBQT formatting and parsing for M3.4.5.

This module is the low-level, dependency-free half of the synthetic dual-output receptor
preparation contract.  It formats fixed-column PDB ``ATOM`` rows with the same serial
numbering and residue identity the Meeko rigid-receptor PDBQT writer uses, parses both
streams strictly, and compares them row by row.  Every field is checked against a closed
shape and range so an unrepresentable value raises ``ValueError`` instead of producing a
truncated or ambiguous line.  It performs no file I/O, imports neither Meeko nor RDKit nor
any other third-party package, and makes no scientific or validation claim.
"""

from __future__ import annotations

import math
import re
from collections.abc import Sequence
from dataclasses import dataclass
from decimal import Context, Decimal, localcontext

#: Fixed width of one prepared PDB ``ATOM`` line written by :func:`format_pdb_atom_line`.
PDB_LINE_WIDTH = 79
#: Fixed width of one Meeko 0.9.0 rigid-receptor PDBQT ``ATOM`` line.
PDBQT_LINE_WIDTH = 79

_ATOM_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_+'*-]{0,3}\Z")
_RESNAME = re.compile(r"^[A-Za-z0-9]{1,3}\Z")
_ELEMENT = re.compile(r"^[A-Za-z]{1,2}\Z")
_ICODE = re.compile(r"^[A-Za-z]?\Z")
_SERIAL_TOKEN = re.compile(r"^[0-9]{1,5}\Z")
_RESNUM_TOKEN = re.compile(r"^-?[0-9]{1,4}\Z")
_COORD_TOKEN = re.compile(r"^-?[0-9]+\.[0-9]{3}\Z")
_CHARGE_TOKEN = re.compile(r"^[+-][0-9]+\.[0-9]{3}\Z")
_PDBQT_ATOM_TYPE = re.compile(r"^[A-Za-z0-9]{1,2}\Z")
_NON_RIGID_KEYWORDS = (
    "ROOT",
    "ENDROOT",
    "BRANCH",
    "TORSDOF",
    "REMARK",
    "END",
    "HETATM",
    "TER",
)


def coordinate_distance(left: Sequence[float], right: Sequence[float]) -> float:
    """Measure a decimal coordinate displacement before rounding to a JSON number.

    The files contain decimal coordinates. Subtracting their binary approximations
    first can put one 0.001 step on either side of the same protocol limit.
    Use the shortest round-trip decimals and isolate arithmetic from caller settings.
    """
    with localcontext(Context(prec=50)):
        squared = sum(
            (Decimal(str(a)) - Decimal(str(b))) ** 2
            for a, b in zip(left, right, strict=True)
        )
        return float(squared.sqrt())


def _render(value: object) -> str:
    """Render a rejected value safely, even for huge integers or odd objects."""
    try:
        return repr(value)
    except (ValueError, RecursionError, TypeError):
        return f"<{type(value).__name__}>"


@dataclass(frozen=True)
class PdbAtom:
    """One parsed fixed-column prepared-PDB ``ATOM`` row."""

    serial: int
    atom_name: str
    resname: str
    chain: str
    resnum: int
    icode: str
    x: float
    y: float
    z: float
    element: str


@dataclass(frozen=True)
class PdbqtAtom:
    """One parsed rigid-receptor PDBQT ``ATOM`` row."""

    serial: int
    atom_name: str
    resname: str
    chain: str
    resnum: int
    icode: str
    x: float
    y: float
    z: float
    charge: float
    atom_type: str


def format_pdb_atom_line(
    serial: int,
    atom_name: str,
    resname: str,
    chain: str,
    resnum: int,
    icode: str,
    x: float,
    y: float,
    z: float,
    element: str,
) -> str:
    """Format one prepared-PDB ``ATOM`` line without a trailing newline.

    The fixed-width layout matches the column slices Meeko 0.9.0 writes for the paired
    rigid-receptor PDBQT so both outputs can be compared field by field.  Every field is
    validated; any value that cannot be represented in its column raises ``ValueError``.
    """
    if type(serial) is not int or not 1 <= serial <= 99999:
        raise ValueError(
            f"serial: expected an integer in 1..99999, got {_render(serial)}"
        )
    if not isinstance(atom_name, str) or _ATOM_NAME.fullmatch(atom_name) is None:
        raise ValueError(
            "atom_name: expected a PDB atom name matching "
            f"^[A-Za-z0-9][A-Za-z0-9_+'*-]{{0,3}}$, got {_render(atom_name)}"
        )
    if not isinstance(resname, str) or _RESNAME.fullmatch(resname) is None:
        raise ValueError(
            f"resname: expected 1..3 ASCII alphanumeric characters, got {_render(resname)}"
        )
    if (
        not isinstance(chain, str)
        or len(chain) != 1
        or not chain.isascii()
        or chain.isspace()
        or chain == ":"
    ):
        raise ValueError(
            f"chain: expected one non-blank ASCII chain character, got {_render(chain)}"
        )
    if type(resnum) is not int or not -999 <= resnum <= 9999:
        raise ValueError(
            f"resnum: expected an integer in -999..9999, got {_render(resnum)}"
        )
    if not isinstance(icode, str) or _ICODE.fullmatch(icode) is None:
        raise ValueError(
            f"icode: expected an empty string or one ASCII letter, got {_render(icode)}"
        )
    coordinates: list[float] = []
    for field, value in (("x", x), ("y", y), ("z", z)):
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"{field}: expected a finite number, got {_render(value)}")
        try:
            number = float(value)
        except (OverflowError, TypeError, ValueError) as error:
            raise ValueError(
                f"{field}: expected a finite number, got {_render(value)}"
            ) from error
        if not math.isfinite(number):
            raise ValueError(f"{field}: expected a finite number, got {_render(value)}")
        if len(f"{number:8.3f}") != 8 or abs(number) > 999.9995:
            raise ValueError(
                f"{field}: {_render(value)} does not fit the 8.3f PDB coordinate field"
            )
        coordinates.append(number)
    if not isinstance(element, str) or _ELEMENT.fullmatch(element) is None:
        raise ValueError(
            f"element: expected 1..2 ASCII letters, got {_render(element)}"
        )
    line = (
        f"ATOM  {serial:5d} {atom_name:>4s} {resname:>3s} {chain:1s}"
        f"{resnum:4d}{icode:1s}   "
        f"{coordinates[0]:8.3f}{coordinates[1]:8.3f}{coordinates[2]:8.3f}"
        f"  1.00  0.00          {element:>2s} "
    )
    if len(line) != PDB_LINE_WIDTH:
        raise RuntimeError(
            f"internal PDB atom line width {len(line)} != {PDB_LINE_WIDTH}"
        )
    if line[76:78].strip() != element.strip():
        raise RuntimeError("internal PDB atom line element column mismatch")
    return line


def _ascii_lines(text: str, what: str) -> list[str]:
    if not isinstance(text, str):
        raise ValueError(f"{what}: expected text, got {type(text).__name__}")
    if "\r" in text:
        raise ValueError(f"{what}: carriage returns are not allowed")
    try:
        text.encode("ascii")
    except UnicodeEncodeError as error:
        raise ValueError(f"{what}: text is not ASCII: {error}") from error
    if not text:
        raise ValueError(f"{what}: text is empty")
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines = lines[:-1]
    return lines


def _check_fixed_columns(line: str, number: int) -> None:
    if (
        line[11] != " "
        or line[20] != " "
        or line[27:30] != "   "
        or line[54:68] != "  1.00  0.00  "
        or any(not 32 <= ord(char) <= 126 for char in line)
    ):
        raise ValueError(f"line {number}: invalid spacing, occupancy or temperature factor")


def _parse_atom_line(line: str, number: int, expected_serial: int) -> PdbAtom:
    if len(line) != PDB_LINE_WIDTH:
        raise ValueError(
            f"line {number}: atom line length {len(line)} is not {PDB_LINE_WIDTH}"
        )
    if line[0:6] != "ATOM  ":
        raise ValueError(f"line {number}: expected an ATOM record")
    _check_fixed_columns(line, number)
    if line[68:76] != " " * 8 or line[78] != " ":
        raise ValueError(f"line {number}: invalid PDB padding")
    serial_token = line[6:11].strip()
    if _SERIAL_TOKEN.fullmatch(serial_token) is None:
        raise ValueError(
            f"line {number}: serial {_render(serial_token)} is not a 1..5 digit token"
        )
    serial = int(serial_token)
    if line[6:11] != f"{serial:5d}":
        raise ValueError(f"line {number}: serial column is not right-aligned")
    if serial != expected_serial:
        raise ValueError(
            f"line {number}: serial {serial} is not sequential; expected {expected_serial}"
        )
    if line[16] != " ":
        raise ValueError(
            f"line {number}: unexpected non-blank altloc column in prepared PDB"
        )
    atom_name = line[12:16].strip()
    if _ATOM_NAME.fullmatch(atom_name) is None:
        raise ValueError(
            f"line {number}: atom_name {_render(atom_name)} is not a valid PDB atom name"
        )
    resname = line[17:20].strip()
    if _RESNAME.fullmatch(resname) is None:
        raise ValueError(
            f"line {number}: resname {_render(resname)} is not 1..3 ASCII "
            "alphanumeric characters"
        )
    chain = line[21:22]
    if chain == " " or chain == ":" or not chain.isascii():
        raise ValueError(f"line {number}: chain {_render(chain)} is blank or invalid")
    resnum_token = line[22:26].strip()
    if _RESNUM_TOKEN.fullmatch(resnum_token) is None:
        raise ValueError(
            f"line {number}: resnum {_render(resnum_token)} is not an integer token"
        )
    resnum = int(resnum_token)
    if not -999 <= resnum <= 9999 or line[22:26] != f"{resnum:4d}":
        raise ValueError(
            f"line {number}: resnum {_render(resnum_token)} is not a canonical "
            "-999..9999 token"
        )
    icode_char = line[26]
    if icode_char == " ":
        icode = ""
    elif icode_char.isascii() and icode_char.isalpha():
        icode = icode_char
    else:
        raise ValueError(
            f"line {number}: icode {_render(icode_char)} is not blank or an ASCII letter"
        )
    coordinates: list[float] = []
    for field, (start, end) in (("x", (30, 38)), ("y", (38, 46)), ("z", (46, 54))):
        token = line[start:end].strip()
        if _COORD_TOKEN.fullmatch(token) is None:
            raise ValueError(
                f"line {number}: {field} coordinate {_render(token)} is not a fixed "
                "3-decimal number"
            )
        value = float(token)
        if not math.isfinite(value):
            raise ValueError(f"line {number}: {field} coordinate is not finite")
        if line[start:end] != f"{value:8.3f}":
            raise ValueError(
                f"line {number}: {field} coordinate {_render(token)} is not right-aligned "
                "in its fixed-width field"
            )
        coordinates.append(value)
    element = line[76:78].strip()
    if _ELEMENT.fullmatch(element) is None:
        raise ValueError(
            f"line {number}: element {_render(element)} is not 1..2 ASCII letters"
        )
    return PdbAtom(
        serial=serial,
        atom_name=atom_name,
        resname=resname,
        chain=chain,
        resnum=resnum,
        icode=icode,
        x=coordinates[0],
        y=coordinates[1],
        z=coordinates[2],
        element=element,
    )


def parse_pdb_atoms(text: str) -> list[PdbAtom]:
    """Parse a prepared-receptor PDB ``ATOM`` stream strictly into :class:`PdbAtom` rows.

    The stream must contain fixed-width ASCII ``ATOM  `` rows followed by exactly one final
    ``END`` line.  ``TER`` records are not part of this contract.  Blank or unsupported
    records, a missing or misplaced ``END``, alternate location labels, non-sequential
    serial numbers and malformed fields raise ``ValueError`` naming the 1-based line number
    where applicable.
    """
    lines = _ascii_lines(text, "PDB text")
    atoms: list[PdbAtom] = []
    end_seen = False
    for number, line in enumerate(lines, 1):
        if line == "":
            raise ValueError(
                f"line {number}: blank line is not allowed in a prepared PDB"
            )
        if line[:3] == "TER":
            raise ValueError(
                f"line {number}: TER records are not part of the prepared-receptor "
                "PDB contract"
            )
        if line.startswith("ATOM  "):
            if end_seen:
                raise ValueError(f"line {number}: atom row after END")
            atoms.append(_parse_atom_line(line, number, len(atoms) + 1))
            continue
        if line == "END":
            if number != len(lines):
                raise ValueError(f"line {number}: END must be the final line")
            end_seen = True
            continue
        raise ValueError(
            f"line {number}: unsupported PDB record {_render(line[:6])}"
        )
    if not end_seen:
        raise ValueError(
            f"PDB text must end with a single END record; got {len(lines)} lines"
        )
    if not atoms:
        raise ValueError("PDB text contains no atom rows")
    return atoms


def parse_rigid_pdbqt_atoms(text: str) -> list[PdbqtAtom]:
    """Parse a rigid-receptor PDBQT ``ATOM`` stream strictly into :class:`PdbqtAtom` rows.

    Meeko's rigid-receptor writer emits only fixed-width 79-column ``ATOM  `` lines with
    no ``ROOT``/``BRANCH``/``TORSDOF``/``REMARK``/``END`` records; any other line, a blank
    line, a non-blank alternate location column or a malformed field raises ``ValueError``
    naming the 1-based line number.
    """
    lines = _ascii_lines(text, "PDBQT text")
    atoms: list[PdbqtAtom] = []
    for number, line in enumerate(lines, 1):
        if line == "":
            raise ValueError(
                f"line {number}: blank line is not allowed in a rigid receptor PDBQT stream"
            )
        if line[0:6] != "ATOM  ":
            prefix = line[0:6].strip()
            if prefix in _NON_RIGID_KEYWORDS:
                raise ValueError(
                    f"line {number}: {prefix} record is not allowed in a rigid receptor "
                    "PDBQT stream"
                )
            raise ValueError(
                f"line {number}: expected a rigid ATOM record, got {_render(prefix)}"
            )
        if len(line) != PDBQT_LINE_WIDTH:
            raise ValueError(
                f"line {number}: atom line length {len(line)} is not {PDBQT_LINE_WIDTH}"
            )
        _check_fixed_columns(line, number)
        if line[76] != " ":
            raise ValueError(f"line {number}: missing PDBQT atom type separator")
        serial_token = line[6:11].strip()
        if _SERIAL_TOKEN.fullmatch(serial_token) is None:
            raise ValueError(
                f"line {number}: serial {_render(serial_token)} is not a 1..5 digit token"
            )
        serial = int(serial_token)
        if line[6:11] != f"{serial:5d}":
            raise ValueError(f"line {number}: serial column is not right-aligned")
        if serial != len(atoms) + 1:
            raise ValueError(
                f"line {number}: serial {serial} is not sequential; "
                f"expected {len(atoms) + 1}"
            )
        if line[16] != " ":
            raise ValueError(
                f"line {number}: unexpected non-blank altloc column in rigid PDBQT"
            )
        atom_name = line[12:16].strip()
        if _ATOM_NAME.fullmatch(atom_name) is None:
            raise ValueError(
                f"line {number}: atom_name {_render(atom_name)} is not a valid PDB atom name"
            )
        resname = line[17:20].strip()
        if _RESNAME.fullmatch(resname) is None:
            raise ValueError(
                f"line {number}: resname {_render(resname)} is not 1..3 ASCII "
                "alphanumeric characters"
            )
        # Meeko 0.9.0 reserves column 13 for four-character names or names
        # starting with a two-letter element. The residue name is left aligned.
        two_letter = len(atom_name) >= 2 and atom_name[0].isalpha() and atom_name[1].islower()
        name_field = atom_name if len(atom_name) == 4 or two_letter else " " + atom_name
        if line[12:16] != f"{name_field:<4}" or line[17:20] != f"{resname:<3}":
            raise ValueError(f"line {number}: invalid PDBQT atom or residue name alignment")
        chain = line[21:22]
        if chain == " " or chain == ":" or not chain.isascii():
            raise ValueError(f"line {number}: chain {_render(chain)} is blank or invalid")
        resnum_token = line[22:26].strip()
        if _RESNUM_TOKEN.fullmatch(resnum_token) is None:
            raise ValueError(
                f"line {number}: resnum {_render(resnum_token)} is not an integer token"
            )
        resnum = int(resnum_token)
        if not -999 <= resnum <= 9999 or line[22:26] != f"{resnum:4d}":
            raise ValueError(
                f"line {number}: resnum {_render(resnum_token)} is not a canonical "
                "-999..9999 token"
            )
        icode_char = line[26]
        if icode_char == " ":
            icode = ""
        elif icode_char.isascii() and icode_char.isalpha():
            icode = icode_char
        else:
            raise ValueError(
                f"line {number}: icode {_render(icode_char)} is not blank or an ASCII letter"
            )
        coordinates: list[float] = []
        for field, (start, end) in (("x", (30, 38)), ("y", (38, 46)), ("z", (46, 54))):
            token = line[start:end].strip()
            if _COORD_TOKEN.fullmatch(token) is None:
                raise ValueError(
                    f"line {number}: {field} coordinate {_render(token)} is not a fixed "
                    "3-decimal number"
                )
            value = float(token)
            if not math.isfinite(value) or abs(value) > 999.9995:
                raise ValueError(
                    f"line {number}: {field} coordinate {_render(token)} is outside the "
                    "finite PDBQT range"
                )
            if line[start:end] != f"{value:8.3f}":
                raise ValueError(
                    f"line {number}: {field} coordinate {_render(token)} is not "
                    "right-aligned in its fixed-width field"
                )
            coordinates.append(value)
        charge_token = line[68:76].strip()
        if _CHARGE_TOKEN.fullmatch(charge_token) is None:
            raise ValueError(
                f"line {number}: charge {_render(charge_token)} is not a signed "
                "3-decimal number"
            )
        charge = float(charge_token)
        if not math.isfinite(charge):
            raise ValueError(f"line {number}: charge is not finite")
        if line[68:76] != f"{charge:+8.3f}":
            raise ValueError(
                f"line {number}: charge {_render(charge_token)} is not right-aligned in "
                "its fixed-width field"
            )
        atom_type = line[77:79].strip()
        if _PDBQT_ATOM_TYPE.fullmatch(atom_type) is None or line[77:79] != f"{atom_type:<2}":
            raise ValueError(
                f"line {number}: atom_type {_render(atom_type)} is empty or invalid"
            )
        atoms.append(
            PdbqtAtom(
                serial=serial,
                atom_name=atom_name,
                resname=resname,
                chain=chain,
                resnum=resnum,
                icode=icode,
                x=coordinates[0],
                y=coordinates[1],
                z=coordinates[2],
                charge=charge,
                atom_type=atom_type,
            )
        )
    if not atoms:
        raise ValueError("PDBQT text contains no atom rows")
    return atoms


def dual_output_differences(
    pdb_atoms: list[PdbAtom], pdbqt_atoms: list[PdbqtAtom]
) -> list[str]:
    """Return deterministic row mismatches between prepared PDB and PDBQT atoms.

    The two outputs agree only when they have the same row count and every row carries
    the same ``(serial, atom_name, resname, chain, resnum, icode)`` and coordinates
    rounded to 3 decimals.  At most 20 mismatch lines are listed, followed by a summary
    line when more rows differ.
    """
    pdb_list = list(pdb_atoms)
    pdbqt_list = list(pdbqt_atoms)
    differences: list[str] = []
    if len(pdb_list) != len(pdbqt_list):
        differences.append(
            f"row count: PDB has {len(pdb_list)} atom(s), PDBQT has {len(pdbqt_list)}"
        )
    mismatches: list[str] = []
    for index in range(min(len(pdb_list), len(pdbqt_list))):
        pdb_atom = pdb_list[index]
        pdbqt_atom = pdbqt_list[index]
        left = (
            pdb_atom.serial,
            pdb_atom.atom_name,
            pdb_atom.resname,
            pdb_atom.chain,
            pdb_atom.resnum,
            pdb_atom.icode,
            round(pdb_atom.x, 3),
            round(pdb_atom.y, 3),
            round(pdb_atom.z, 3),
        )
        right = (
            pdbqt_atom.serial,
            pdbqt_atom.atom_name,
            pdbqt_atom.resname,
            pdbqt_atom.chain,
            pdbqt_atom.resnum,
            pdbqt_atom.icode,
            round(pdbqt_atom.x, 3),
            round(pdbqt_atom.y, 3),
            round(pdbqt_atom.z, 3),
        )
        if left != right:
            mismatches.append(f"row {index + 1}: PDB {left} != PDBQT {right}")
    if len(mismatches) > 20:
        differences.extend(mismatches[:20])
        differences.append(f"... {len(mismatches) - 20} more differing row(s)")
    else:
        differences.extend(mismatches)
    return differences


__all__ = [
    "PDBQT_LINE_WIDTH",
    "PDB_LINE_WIDTH",
    "PdbAtom",
    "PdbqtAtom",
    "dual_output_differences",
    "format_pdb_atom_line",
    "parse_pdb_atoms",
    "parse_rigid_pdbqt_atoms",
]
