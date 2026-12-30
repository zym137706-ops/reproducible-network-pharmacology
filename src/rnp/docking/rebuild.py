"""Independent rebuild of one ligand molecule from PDBQT bytes alone (M3.3.4).

Scope: a pure library that rebuilds a ligand molecule from the exact written PDBQT bytes
and nothing else. The only input is a ``bytes`` object holding the structure records (ATOM
lines, the ROOT/BRANCH/ENDBRANCH torsion tree and the final TORSDOF) and the Meeko-style
REMARK records (``REMARK SMILES``, ``REMARK SMILES IDX``, ``REMARK H PARENT``; ``REMARK
INDEX MAP`` refers to the input molecule and is recorded only as present). The prepared
SD file, the Meeko setup facts and the preparation records are never read here, so a
``rebuilt`` result is independent evidence for the later cross-checks (M3.3.5) and record
integration (M3.3.6). Nothing is written to disk, no command runs, Vina is not used and no
scientific claim is made: a rebuilt molecule means the PDBQT bytes alone were sufficient to
reconstruct a toolkit molecule whose declared and coordinate-perceived stereochemistry
agree, not that the ligand binds, is active or was validated.

The bytes are parsed by this module's own reader, intentionally independent of the
writer-side parser in :mod:`rnp.docking.pdbqt`, and then processed in fixed stages whose
first failure decides the status: S structure records, T atom types, R REMARK presence,
G graph, X stereochemistry. ``failed`` reports name a self-contradiction of the bytes
with ``pdbqt_reconstruction_mismatch``, ``stereo_conflict`` or ``unsupported_pseudoatom``
and keep the partial evidence (structure and REMARK facts) that was read before the
defect; ``insufficient_information`` reports are exactly ``missing_pdbqt_remark`` and mean
the structure records are intact but a REMARK record needed to rebuild the graph is
absent. A caller error (anything but ``bytes``) raises :class:`InputError`; a content
problem is always a report, and the only exception that can escape for any ``bytes`` input
is the ``RuntimeError`` that marks an internally inconsistent report as a library bug.
RDKit is reached only through :mod:`rnp.structures.chem`; Meeko is never imported.

The REMARK integers are untrusted: every SMILES atom index and PDBQT serial is checked
against its range before any atom is looked up, each SMILES atom must appear exactly once
in ``REMARK SMILES IDX``, and a damaged pair keyword (not followed by a space or the end
of the line) is a defect of the bytes, never a present record. A REMARK SMILES may carry
explicit hydrogen atoms (Meeko keeps ``[H]`` for stereo imines and isotopic hydrogens);
they are SMILES atoms like any other. A rebuilt molecule is one connected component, each
of its hydrogens is typed HD/HS exactly when it bonds to N, O, F, P or S, and the report
lists the torsion-tree branches in BRANCH-line order.
"""

from __future__ import annotations

import hashlib
import math
import re
from dataclasses import dataclass
from typing import Any, NamedTuple

from ..config import validate_document
from ..errors import ConfigError, InputError
from ..strict_json import number_problems
from ..structures import chem

SCHEMA_NAME = "dock_pdbqt_rebuild"
STATUS_REBUILT, STATUS_FAILED, STATUS_INSUFFICIENT_INFORMATION = (
    "rebuilt",
    "failed",
    "insufficient_information",
)
REBUILD_STATUSES = (STATUS_REBUILT, STATUS_FAILED, STATUS_INSUFFICIENT_INFORMATION)
REASON_MISSING_REMARK = "missing_pdbqt_remark"
REASON_RECONSTRUCTION_MISMATCH = "pdbqt_reconstruction_mismatch"
REASON_STEREO_CONFLICT = "stereo_conflict"
REASON_UNSUPPORTED_PSEUDOATOM = "unsupported_pseudoatom"
#: Enum order of ``schemas/dock_pdbqt_rebuild.schema.json``; reason codes are always
#: reported sorted in this order.
REBUILD_REASON_CODES = (
    REASON_MISSING_REMARK,
    REASON_RECONSTRUCTION_MISMATCH,
    REASON_STEREO_CONFLICT,
    REASON_UNSUPPORTED_PSEUDOATOM,
)

#: AD4 atom types of Meeko 0.9.0 and the element each type stands for. ``A`` is an
#: aromatic carbon and ``C`` a non-aromatic carbon; the types of every other element do
#: not encode aromaticity. Types starting with ``G`` or ``CG`` (macrocycle glue atoms) and
#: ``W`` (water models) are Meeko pseudo atoms; a type outside this table is unknown.
TYPE_ELEMENTS = {
    "H": "H",
    "HD": "H",
    "HS": "H",
    "C": "C",
    "A": "C",
    "N": "N",
    "NA": "N",
    "O": "O",
    "OA": "O",
    "S": "S",
    "SA": "S",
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

_HYDROGEN_TYPE_PREFIX = "H"
_POLAR_HYDROGEN_TYPES = ("HD", "HS")
_PSEUDO_TYPE_PREFIXES = ("G", "CG")
_PSEUDO_TYPES = ("W",)
#: An ``HD`` hydrogen must bond to one of these elements; an ``H`` hydrogen to none of them.
_HD_PARENT_ELEMENTS = ("N", "O", "F", "P", "S")

_LINE_LENGTH = 79
_REMARK_PREFIX = "REMARK "
_SMILES_KEYWORD = "SMILES"
_SMILES_IDX_KEYWORD = "SMILES IDX"
_INDEX_MAP_KEYWORD = "INDEX MAP"
_H_PARENT_KEYWORD = "H PARENT"
_FLEXIBILITY_SCORE_PREFIX = "REMARK Flexibility Score"
_FLEXIBILITY_SCORE_LINE = _FLEXIBILITY_SCORE_PREFIX + ": "
#: 1-based columns Meeko 0.9.0 always writes as spaces in an ATOM record.
_ATOM_FIXED_BLANK_COLUMNS = (5, 6, 12, 17, 21, 27, 28, 29, 30, 67, 68, 77)
#: One right-aligned ``%3d`` field: 1-2 digits space-padded to width 3, or 3-9 digits.
_BRANCH_INTEGER_TEXT = r"(  [0-9]| [0-9]{2}|[0-9]{3,9})"
_BRANCH_TEXT = re.compile(rf"BRANCH {_BRANCH_INTEGER_TEXT} {_BRANCH_INTEGER_TEXT}\Z")
_ENDBRANCH_TEXT = re.compile(rf"ENDBRANCH {_BRANCH_INTEGER_TEXT} {_BRANCH_INTEGER_TEXT}\Z")
_TORSDOF_TEXT = re.compile(r"TORSDOF ([0-9]{1,9})\Z")
#: REMARK pair tokens are capped at 15 digits (optionally signed) so oversized values are
#: reported as malformed tokens instead of reaching ``int()``.
_INTEGER_TEXT = re.compile(r"[+-]?[0-9]{1,15}")
#: The atom-type column of a recordable ATOM line: 1-2 alphanumeric characters (the
#: record schema cannot carry anything longer).
_ATOM_TYPE_TEXT = re.compile(r"[A-Za-z][A-Za-z0-9]?")


class _Defect(Exception):
    """One line of the PDBQT text violates the structural contract; REMARKs read so far
    stay available as partial evidence."""

    def __init__(self, note: str, remarks: _RemarkTexts) -> None:
        super().__init__(note)
        self.note = note
        self.remarks = remarks


class _RemarkTexts(NamedTuple):
    """The REMARK records found before the structure records began.

    Pair-record tokens are kept with their line numbers so a malformed token can be named;
    ``damaged`` lists the line numbers and keywords of pair-REMARK lines whose keyword is
    damaged (present but not followed by a space or the end of the line).
    """

    smiles_values: tuple[str, ...]
    idx_tokens: tuple[tuple[str, int], ...]
    h_parent_tokens: tuple[tuple[str, int], ...]
    idx_present: bool
    h_parent_present: bool
    index_map_present: bool
    damaged: tuple[tuple[int, str], ...]


class _AtomRead(NamedTuple):
    """One parsed ATOM line: serial, AD4 type, coordinates, charge and its line number."""

    serial: int
    atom_type: str
    x: float
    y: float
    z: float
    partial_charge: float
    line: int


class _BranchRead(NamedTuple):
    """One parsed BRANCH/ENDBRANCH pair: serials as written and the branch's atom serials."""

    parent_serial: int
    first_serial: int
    atom_serials: tuple[int, ...]
    line: int


class _StructureRead(NamedTuple):
    """The validated structure records: atoms, torsion tree and the TORSDOF verdict.

    ``flexibility_score`` is the finite value from the one well-formed Meeko Flexibility
    Score REMARK, or ``None`` when absent. ``torsdof_note`` is set only when that value is
    present and TORSDOF differs from the number of BRANCH lines: the original torsion count
    then cannot be verified from the bytes alone and is recorded with this note instead of
    failing.
    """

    atoms: tuple[_AtomRead, ...]
    root_serials: tuple[int, ...]
    branches: tuple[_BranchRead, ...]
    torsdof: int
    flexibility_score: float | None
    torsdof_note: str | None


class _Outcome(NamedTuple):
    """One rebuild outcome: report fragments and, when rebuilt, the molecule object."""

    status: str
    reason_codes: tuple[str, ...]
    structure: dict[str, Any] | None
    remarks: dict[str, Any]
    molecule_record: dict[str, Any] | None
    molecule: Any | None
    notes: tuple[str, ...]


@dataclass(frozen=True)
class LigandRebuild:
    """The result of rebuilding one ligand molecule from PDBQT bytes alone.

    ``status`` is one of :data:`REBUILD_STATUSES`: ``rebuilt`` carries the RDKit molecule
    (exactly one 3D conformer, stereochemistry perceived from the coordinates) and an empty
    ``reason_codes``; ``failed`` and ``insufficient_information`` carry ``molecule=None``.
    ``record`` is the schema-valid report of ``schemas/dock_pdbqt_rebuild.schema.json``;
    ``notes`` are deterministic diagnostics naming the line or atom; ``sha256`` is the hash
    of the exact input bytes. A ``rebuilt`` result means the bytes alone reconstructed a
    molecule that passed every internal check of this module; it does not mean the ligand
    binds, is active or was validated.
    """

    status: str
    reason_codes: tuple[str, ...]
    record: dict[str, Any]
    molecule: Any | None
    notes: tuple[str, ...]
    sha256: str


# --- the independent reader -------------------------------------------------------------------
def _parse_atom_line(line: str, position: int, number: int) -> _AtomRead:
    """Parse one ATOM line by the exact PDBQT column positions and self-consistency formats.

    This reader is written independently of the writer-side parser but enforces the same
    column contract: 79 columns, a serial column that is the 1-based position and
    reproduces from ``format(serial, "5d")``, coordinate/occupancy/temperature/charge
    columns that each reproduce from their fixed format, and a left-justified 1-2 character
    alphanumeric AD4 type without whitespace.
    """
    if len(line) != _LINE_LENGTH:
        raise ValueError(
            f"line {number}: ATOM line has {len(line)} columns, expected {_LINE_LENGTH}"
        )
    for column in _ATOM_FIXED_BLANK_COLUMNS:
        if line[column - 1] != " ":
            raise ValueError(
                f"line {number}: ATOM fixed blank column {column} contains "
                f"{line[column - 1]!r}, expected a space"
            )
    serial_text = line[6:11]
    try:
        serial = int(serial_text)
    except ValueError:
        raise ValueError(
            f"line {number}: ATOM serial column {serial_text!r} is not an integer"
        ) from None
    if format(serial, "5d") != serial_text:
        raise ValueError(
            f"line {number}: ATOM serial column {serial_text!r} does not reproduce from "
            f"{serial} with the format '5d' (column overflow)"
        )
    if serial != position:
        raise ValueError(
            f"line {number}: ATOM serial {serial} is not the 1-based atom position {position}"
        )
    values: dict[str, float] = {}
    for name, text, spec in (
        ("x", line[30:38], "8.3f"),
        ("y", line[38:46], "8.3f"),
        ("z", line[46:54], "8.3f"),
        ("occupancy", line[54:60], "6.2f"),
        ("temperature", line[60:66], "6.2f"),
        ("charge", line[68:76], "+8.3f"),
    ):
        try:
            value = float(text)
        except ValueError:
            raise ValueError(
                f"line {number}: ATOM {name} column {text!r} is not a number"
            ) from None
        if not math.isfinite(value):
            raise ValueError(f"line {number}: ATOM {name} column {text!r} is not finite")
        if format(value, spec) != text:
            raise ValueError(
                f"line {number}: ATOM {name} column {text!r} does not reproduce from "
                f"{value!r} with the format '{spec}' (column overflow)"
            )
        values[name] = value
    raw_type = line[77:79]
    atom_type = raw_type.strip()
    if not atom_type:
        raise ValueError(f"line {number}: ATOM type column {raw_type!r} is empty")
    if (
        format(atom_type, "<2s") != raw_type
        or any(character.isspace() for character in atom_type)
        or _ATOM_TYPE_TEXT.fullmatch(atom_type) is None
    ):
        raise ValueError(
            f"line {number}: ATOM type column {raw_type!r} is not the left-justified "
            f"1-2 character alphanumeric atom type {atom_type!r}"
        )
    return _AtomRead(
        serial=serial,
        atom_type=atom_type,
        x=values["x"],
        y=values["y"],
        z=values["z"],
        partial_charge=values["charge"],
        line=number,
    )


class _ReaderState:
    """REMARK collection shared by every defect raise site of one reader run."""

    def __init__(self) -> None:
        self.smiles_values: list[str] = []
        self.idx_tokens: list[tuple[str, int]] = []
        self.h_parent_tokens: list[tuple[str, int]] = []
        self.idx_present = False
        self.h_parent_present = False
        self.index_map_present = False
        self.damaged: list[tuple[int, str]] = []

    def snapshot(self) -> _RemarkTexts:
        return _RemarkTexts(
            smiles_values=tuple(self.smiles_values),
            idx_tokens=tuple(self.idx_tokens),
            h_parent_tokens=tuple(self.h_parent_tokens),
            idx_present=self.idx_present,
            h_parent_present=self.h_parent_present,
            index_map_present=self.index_map_present,
            damaged=tuple(self.damaged),
        )

    def defect(self, note: str) -> _Defect:
        return _Defect(note, self.snapshot())


def _read_text(text: str) -> tuple[_RemarkTexts, _StructureRead]:
    """Read the REMARK lines and the structure records; raise ``_Defect`` on the first
    structural violation.

    REMARK lines must come before the structure records; the structure walk follows the
    Meeko torsion-tree rules: a non-empty root, a branch whose first atom is the next ATOM
    line and follows immediately, a branch parent inside the immediately enclosing rigid
    group, ENDBRANCH matching the innermost open branch, nothing open at TORSDOF, TORSDOF
    only as the last line, and no other record types. Without a Flexibility Score REMARK
    the TORSDOF number must equal the number of BRANCH lines.
    """
    if not text.isascii():
        raise _Defect(
            "the PDBQT text is not ASCII", _RemarkTexts((), (), (), False, False, False, ())
        )
    if "\r" in text:
        raise _Defect(
            "the PDBQT text contains a carriage return",
            _RemarkTexts((), (), (), False, False, False, ()),
        )
    for number, line in enumerate(text.split("\n"), start=1):
        for column, character in enumerate(line, start=1):
            codepoint = ord(character)
            if codepoint < 0x20 or codepoint == 0x7F:
                raise _Defect(
                    f"line {number}: control character U+{codepoint:04X} at column "
                    f"{column} is not allowed",
                    _RemarkTexts((), (), (), False, False, False, ()),
                )
    state = _ReaderState()

    def atom_or_defect(line_text: str, position: int, number: int) -> _AtomRead:
        try:
            return _parse_atom_line(line_text, position, number)
        except ValueError as error:
            raise state.defect(str(error)) from error

    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if not lines:
        raise state.defect("the PDBQT text has no lines")
    atoms: list[_AtomRead] = []
    # (parent serial, first serial, slot, BRANCH line number): the slot indexes
    # ``branch_slots`` so the record keeps the branches in BRANCH-line order.
    open_branches: list[tuple[int, int, int, int]] = []
    rigid_groups: list[list[int]] = []
    branch_slots: list[_BranchRead | None] = []
    root_serials: tuple[int, ...] = ()
    structure_started = False
    seen_root = False
    seen_endroot = False
    expected_branch_atom: int | None = None
    flexibility_score: float | None = None
    torsdof: int | None = None
    for number, line in enumerate(lines, start=1):
        if number == len(lines):
            match = _TORSDOF_TEXT.fullmatch(line)
            if match is None:
                raise state.defect(
                    f"line {number}: the last line {line!r} is not the required final "
                    "'TORSDOF <integer>' line"
                )
            if open_branches:
                raise state.defect(
                    f"line {number}: TORSDOF appears while BRANCH {open_branches[-1][0]} "
                    f"{open_branches[-1][1]} is still open"
                )
            torsdof = int(match.group(1))
            break
        if line.startswith(_REMARK_PREFIX):
            if structure_started:
                raise state.defect(
                    f"line {number}: REMARK appears after the structure records began"
                )
            remark = line[len(_REMARK_PREFIX) :]
            pair_matched = False
            for keyword, tokens, present in (
                (_SMILES_IDX_KEYWORD, state.idx_tokens, "idx"),
                (_INDEX_MAP_KEYWORD, None, "index_map"),
                (_H_PARENT_KEYWORD, state.h_parent_tokens, "h_parent"),
            ):
                if remark == keyword or remark.startswith(keyword + " "):
                    if remark != keyword and tokens is not None:
                        tokens.extend(
                            (token, number) for token in remark[len(keyword) + 1 :].split()
                        )
                    # Only an intact keyword marks the record as present.
                    if present == "idx":
                        state.idx_present = True
                    elif present == "index_map":
                        state.index_map_present = True
                    else:
                        state.h_parent_present = True
                    pair_matched = True
                    break
                if remark.startswith(keyword):
                    # A damaged keyword (not followed by a space or the end of the line)
                    # is neither read nor counted as present.
                    state.damaged.append((number, keyword))
                    pair_matched = True
                    break
            if pair_matched:
                continue
            if remark.startswith(_SMILES_KEYWORD + " "):
                state.smiles_values.append(remark[len(_SMILES_KEYWORD) + 1 :])
                continue
            if line.startswith(_FLEXIBILITY_SCORE_PREFIX):
                if flexibility_score is not None:
                    raise state.defect(
                        f"line {number}: duplicate REMARK Flexibility Score; expected "
                        "exactly one"
                    )
                if not line.startswith(_FLEXIBILITY_SCORE_LINE):
                    raise state.defect(
                        f"line {number}: REMARK Flexibility Score line {line!r} does not "
                        "match Meeko's 'REMARK Flexibility Score: %8.3f'"
                    )
                score_text = line[len(_FLEXIBILITY_SCORE_LINE) :]
                try:
                    score = float(score_text)
                except ValueError:
                    raise state.defect(
                        f"line {number}: REMARK Flexibility Score value {score_text!r} "
                        "does not match Meeko's 'REMARK Flexibility Score: %8.3f'"
                    ) from None
                if not math.isfinite(score):
                    raise state.defect(
                        f"line {number}: REMARK Flexibility Score value {score_text!r} "
                        "is not finite"
                    )
                if format(score, "8.3f") != score_text:
                    raise state.defect(
                        f"line {number}: REMARK Flexibility Score line {line!r} does not "
                        "match Meeko's 'REMARK Flexibility Score: %8.3f'"
                    )
                flexibility_score = score
            continue
        if not line:
            raise state.defect(f"line {number}: empty line is not an allowed PDBQT record")
        structure_started = True
        if expected_branch_atom is not None:
            if not line.startswith("ATOM "):
                raise state.defect(
                    f"line {number}: record {line[:6]!r} is not the first ATOM line with "
                    f"serial {expected_branch_atom} that BRANCH {open_branches[-1][0]} "
                    f"{open_branches[-1][1]} requires"
                )
            atom = atom_or_defect(line, len(atoms) + 1, number)
            atoms.append(atom)
            rigid_groups[-1].append(atom.serial)
            expected_branch_atom = None
            continue
        if not seen_root:
            if line != "ROOT":
                raise state.defect(
                    f"line {number}: the first structure record {line[:6]!r} is not 'ROOT'"
                )
            seen_root = True
            rigid_groups.append([])
            continue
        if not seen_endroot:
            if line.startswith("ATOM "):
                atom = atom_or_defect(line, len(atoms) + 1, number)
                atoms.append(atom)
                rigid_groups[-1].append(atom.serial)
            elif line == "ENDROOT":
                if not atoms:
                    raise state.defect(
                        f"line {number}: ENDROOT appears before any root ATOM line"
                    )
                seen_endroot = True
                root_serials = tuple(rigid_groups[-1])
            else:
                raise state.defect(
                    f"line {number}: record {line[:6]!r} is not allowed between ROOT and "
                    "ENDROOT"
                )
            continue
        if line.startswith("ATOM "):
            if not open_branches:
                raise state.defect(
                    f"line {number}: ATOM line appears outside the root and outside any "
                    "open branch"
                )
            atom = atom_or_defect(line, len(atoms) + 1, number)
            atoms.append(atom)
            rigid_groups[-1].append(atom.serial)
            continue
        if line.startswith(("BRANCH ", "ENDBRANCH ")):
            closing = line.startswith("ENDBRANCH ")
            match = (_ENDBRANCH_TEXT if closing else _BRANCH_TEXT).fullmatch(line)
            if match is None:
                raise state.defect(
                    f"line {number}: {'ENDBRANCH' if closing else 'BRANCH'} line {line!r} "
                    "does not follow Meeko's 'BRANCH %3d %3d' spacing"
                )
            first, second = int(match.group(1)), int(match.group(2))
            if closing:
                if not open_branches:
                    raise state.defect(
                        f"line {number}: ENDBRANCH {first} {second} closes no open branch"
                    )
                if (first, second) != open_branches[-1][:2]:
                    raise state.defect(
                        f"line {number}: ENDBRANCH {first} {second} does not match the "
                        f"innermost open BRANCH {open_branches[-1][0]} {open_branches[-1][1]}"
                    )
                slot = open_branches[-1][2]
                branch_slots[slot] = _BranchRead(
                    parent_serial=open_branches[-1][0],
                    first_serial=open_branches[-1][1],
                    atom_serials=tuple(rigid_groups[-1]),
                    line=open_branches[-1][3],
                )
                open_branches.pop()
                rigid_groups.pop()
            else:
                if second != len(atoms) + 1:
                    raise state.defect(
                        f"line {number}: BRANCH {first} {second} names serial {second} as "
                        f"its first atom, but the next atom position is {len(atoms) + 1}"
                    )
                if not 1 <= first <= len(atoms):
                    raise state.defect(
                        f"line {number}: BRANCH parent serial {first} is outside the "
                        f"{len(atoms)} atom(s) written so far"
                    )
                if first not in rigid_groups[-1]:
                    raise state.defect(
                        f"line {number}: BRANCH parent serial {first} is not in the "
                        "immediate parent rigid group"
                    )
                open_branches.append((first, second, len(branch_slots), number))
                branch_slots.append(None)
                rigid_groups.append([])
                expected_branch_atom = second
            continue
        if line.startswith("TORSDOF"):
            raise state.defect(f"line {number}: TORSDOF appears before the last line")
        raise state.defect(
            f"line {number}: record {line[:6]!r} is not an allowed PDBQT record type"
        )
    if not seen_root:
        raise state.defect(f"line {len(lines)}: the text ends without a ROOT record")
    if not seen_endroot:
        raise state.defect(f"line {len(lines)}: TORSDOF appears before ENDROOT closes the root")
    torsdof_note: str | None = None
    branch_count = len(branch_slots)
    if torsdof != branch_count:
        if flexibility_score is not None:
            torsdof_note = (
                f"line {len(lines)}: TORSDOF {torsdof} does not equal the number of BRANCH "
                f"lines ({branch_count}); the Flexibility Score REMARK signals an "
                "original torsion count, which the bytes alone cannot verify"
            )
        else:
            raise state.defect(
                f"line {len(lines)}: TORSDOF {torsdof} does not equal the number of BRANCH "
                f"lines ({branch_count})"
            )
    branches = tuple(branch for branch in branch_slots if branch is not None)
    return state.snapshot(), _StructureRead(
        atoms=tuple(atoms),
        root_serials=root_serials,
        branches=branches,
        torsdof=int(torsdof),
        flexibility_score=flexibility_score,
        torsdof_note=torsdof_note,
    )


# --- report fragments -------------------------------------------------------------------------
def _parsed_smiles(value: str | None) -> tuple[Any | None, int | None, str | None]:
    """Parse one REMARK SMILES value; return (template, atom count, failure reason)."""
    if value is None:
        return None, None, None
    if any(character.isspace() for character in value):
        return None, None, "the value contains whitespace"
    if not value:
        return None, None, "the value is empty"
    try:
        template = chem.molecule_from_smiles_with_hydrogens(value)
    except chem.StructureError as exc:
        return None, None, str(exc)
    return template, int(template.GetNumAtoms()), None


def _pairs(
    tokens: tuple[tuple[str, int], ...], label: str
) -> tuple[list[list[int]] | None, list[str]]:
    """Parse REMARK pair tokens into integer pairs; report why when they are not pairs.

    Tokens must carry at most 15 digits (optionally signed) so oversized values are
    reported as malformed tokens instead of reaching ``int()``.
    """
    notes: list[str] = []
    if len(tokens) % 2 != 0:
        first_line = tokens[0][1] if tokens else 0
        notes.append(
            f"line {first_line}: REMARK {label}: the wrapped lines carry {len(tokens)} "
            "tokens, which is not a sequence of integer pairs"
        )
    for token, number in tokens:
        if _INTEGER_TEXT.fullmatch(token) is None:
            notes.append(
                f"line {number}: REMARK {label}: token {token!r} is not an integer of "
                "at most 15 digits"
            )
    if notes:
        return None, notes
    return (
        [
            [int(tokens[index][0]), int(tokens[index + 1][0])]
            for index in range(0, len(tokens), 2)
        ],
        [],
    )


def _remarks_record(
    raw: _RemarkTexts,
    idx_pair_count: int,
    h_parent_pair_count: int,
    smiles_atom_count: int | None,
) -> dict[str, Any]:
    """Build the report's ``remarks`` object from the raw REMARK facts."""
    smiles_value: str | None = None
    if len(raw.smiles_values) == 1:
        value = raw.smiles_values[0]
        if value and not any(character.isspace() for character in value):
            smiles_value = value
    return {
        "smiles_present": bool(raw.smiles_values),
        "smiles_idx_present": raw.idx_present,
        "h_parent_present": raw.h_parent_present,
        "index_map_present": raw.index_map_present,
        "smiles": smiles_value,
        "smiles_atom_count": smiles_atom_count,
        "smiles_idx_pairs": idx_pair_count,
        "h_parent_pairs": h_parent_pair_count,
    }


def _structure_record(read: _StructureRead) -> dict[str, Any]:
    """Build the report's ``structure`` object from the validated structure records."""
    return {
        "atom_count": len(read.atoms),
        "atoms": [
            {
                "pdbqt_atom_index": index,
                "ad4_atom_type": atom.atom_type,
                "x": atom.x,
                "y": atom.y,
                "z": atom.z,
                "partial_charge": atom.partial_charge,
            }
            for index, atom in enumerate(read.atoms)
        ],
        "torsion_tree": {
            "root": [serial - 1 for serial in read.root_serials],
            "branches": [
                {
                    "parent": branch.parent_serial - 1,
                    "first": branch.first_serial - 1,
                    "atoms": [serial - 1 for serial in branch.atom_serials],
                }
                for branch in read.branches
            ],
            "torsdof": read.torsdof,
            "flexibility_score": read.flexibility_score,
        },
    }


def _sorted_reasons(reason_codes: tuple[str, ...]) -> tuple[str, ...]:
    """Sort reason codes into the fixed enum order of the schema."""
    order = {code: index for index, code in enumerate(REBUILD_REASON_CODES)}
    return tuple(sorted(set(reason_codes), key=order.__getitem__))


def _round_charge(total: float) -> float:
    """Round a partial-charge sum to three decimals, never ``-0.0``."""
    rounded = round(total, 3)
    if rounded == 0.0:
        return 0.0
    return rounded


def _stereo_labels(molecule: Any) -> tuple[dict[int, str], dict[tuple[int, int], str]]:
    """Read the ``_CIPCode`` atom labels and the non-``STEREONONE`` bond stereo labels."""
    atom_labels: dict[int, str] = {}
    for atom in molecule.GetAtoms():
        if atom.HasProp("_CIPCode"):
            atom_labels[int(atom.GetIdx())] = atom.GetProp("_CIPCode")
    bond_labels: dict[tuple[int, int], str] = {}
    for bond in molecule.GetBonds():
        stereo = str(bond.GetStereo())
        if stereo != "STEREONONE":
            first, second = sorted((int(bond.GetBeginAtomIdx()), int(bond.GetEndAtomIdx())))
            bond_labels[(first, second)] = stereo
    return atom_labels, bond_labels


# --- the rebuild stages -----------------------------------------------------------------------
def _failed(
    reason_codes: tuple[str, ...],
    structure: dict[str, Any] | None,
    remarks: dict[str, Any],
    notes: list[str],
) -> _Outcome:
    return _Outcome(
        status=STATUS_FAILED,
        reason_codes=_sorted_reasons(reason_codes),
        structure=structure,
        remarks=remarks,
        molecule_record=None,
        molecule=None,
        notes=tuple(notes),
    )


def _rebuild(text: str) -> _Outcome:
    """Run the fixed rebuild stages over the decoded PDBQT text."""
    # S. Structure records.
    try:
        raw, read = _read_text(text)
    except _Defect as defect:
        template, atom_count, _reason = _parsed_smiles(
            defect.remarks.smiles_values[0] if len(defect.remarks.smiles_values) == 1 else None
        )
        del template
        idx_pairs, _idx_notes = _pairs(defect.remarks.idx_tokens, _SMILES_IDX_KEYWORD)
        h_parent_pairs, _hp_notes = _pairs(defect.remarks.h_parent_tokens, _H_PARENT_KEYWORD)
        remarks = _remarks_record(
            defect.remarks,
            len(idx_pairs) if idx_pairs is not None else 0,
            len(h_parent_pairs) if h_parent_pairs is not None else 0,
            atom_count,
        )
        return _failed(
            (REASON_RECONSTRUCTION_MISMATCH,), None, remarks, [defect.note]
        )
    return _assemble(raw, read)


def _assemble(raw: _RemarkTexts, read: _StructureRead) -> _Outcome:
    """Apply the same graph and stereo rules to parsed bytes and report evidence."""
    notes: list[str] = []
    structure = _structure_record(read)
    atom_count = len(read.atoms)
    if read.torsdof_note is not None:
        notes.append(read.torsdof_note)
    smiles_text = raw.smiles_values[0] if len(raw.smiles_values) == 1 else None
    template, smiles_atom_count, smiles_error = _parsed_smiles(smiles_text)
    idx_pairs, idx_pair_notes = _pairs(raw.idx_tokens, _SMILES_IDX_KEYWORD)
    h_parent_pairs, h_parent_pair_notes = _pairs(raw.h_parent_tokens, _H_PARENT_KEYWORD)
    remarks = _remarks_record(
        raw,
        len(idx_pairs) if idx_pairs is not None else 0,
        len(h_parent_pairs) if h_parent_pairs is not None else 0,
        smiles_atom_count,
    )
    damaged_notes = [
        f"line {number}: REMARK {keyword!r} keyword is damaged; it must be followed by a "
        "space or end the line"
        for number, keyword in raw.damaged
    ]
    # T. Atom types.
    pseudo_seen = False
    unknown_seen = False
    for atom in read.atoms:
        index = atom.serial - 1
        if atom.atom_type.startswith(_PSEUDO_TYPE_PREFIXES) or atom.atom_type in _PSEUDO_TYPES:
            notes.append(
                f"atom {index} (line {atom.line}): unsupported pseudo atom type "
                f"{atom.atom_type!r}; macrocycle glue atoms and waters are outside the "
                "rebuild scope"
            )
            pseudo_seen = True
        elif atom.atom_type not in TYPE_ELEMENTS:
            notes.append(
                f"atom {index} (line {atom.line}): unknown AD4 atom type {atom.atom_type!r}"
            )
            unknown_seen = True
    if pseudo_seen or unknown_seen:
        codes = (
            (REASON_RECONSTRUCTION_MISMATCH,) if unknown_seen else ()
        ) + ((REASON_UNSUPPORTED_PSEUDOATOM,) if pseudo_seen else ())
        return _failed(codes, structure, remarks, notes)
    # R. REMARK records. A damaged pair keyword is a defect of the bytes, an absent record
    # is missing information and a malformed token is a defect again. Damaged keywords come
    # first: the record they damage counts as absent, but it was written.
    malformed_notes = idx_pair_notes + h_parent_pair_notes
    if raw.damaged:
        notes.extend(sorted(damaged_notes))
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    if malformed_notes:
        notes.extend(sorted(malformed_notes))
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    if len(raw.smiles_values) > 1:
        notes.append(
            f"REMARK SMILES: must appear exactly once, found {len(raw.smiles_values)} lines"
        )
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    if smiles_text is not None and template is None:
        if not smiles_text.strip():
            notes.append("REMARK SMILES: the value is empty")
        else:
            notes.append(
                f"REMARK SMILES: the value is not a SMILES the toolkit can parse: "
                f"{smiles_error}"
            )
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    missing_notes: list[str] = []
    if not raw.smiles_values:
        missing_notes.append("REMARK SMILES: no REMARK SMILES line")
    if not raw.idx_present or (idx_pairs is not None and not idx_pairs):
        missing_notes.append("REMARK SMILES IDX: missing or carries no atom pair")
    if idx_pairs and not raw.h_parent_present:
        covered = {serial for _smiles_index, serial in idx_pairs}
        uncovered = [serial for serial in range(1, atom_count + 1) if serial not in covered]
        if uncovered:
            missing_notes.append(
                f"REMARK H PARENT: missing while {len(uncovered)} PDBQT atom(s) are not "
                "covered by REMARK SMILES IDX"
            )
    if missing_notes:
        notes.extend(sorted(missing_notes))
        return _Outcome(
            status=STATUS_INSUFFICIENT_INFORMATION,
            reason_codes=(REASON_MISSING_REMARK,),
            structure=structure,
            remarks=remarks,
            molecule_record=None,
            molecule=None,
            notes=tuple(notes),
        )
    # G. Graph: the REMARK SMILES must describe the same molecule as the ATOM records.
    violations: list[str] = []
    if template is not None:
        smiles_atom_total = int(template.GetNumAtoms())
        if not any(
            template.GetAtomWithIdx(index).GetSymbol() != "H"
            for index in range(smiles_atom_total)
        ):
            violations.append(
                "the REMARK SMILES carries no heavy atom; the rebuild requires at least one"
            )
        try:
            template_fragments = chem.component_count(template)
        except chem.StructureError as exc:
            violations.append(f"the REMARK SMILES cannot be split into fragments: {exc}")
        else:
            if template_fragments != 1:
                violations.append(
                    f"the REMARK SMILES describes {template_fragments} separate fragments; a "
                    "ligand must be one connected molecule"
                )
    if violations:
        notes.extend(sorted(violations))
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    # Range validation comes first: no atom is looked up through an index that was not
    # checked. From here on every SMILES atom index lies in 1..N and every PDBQT serial in
    # 1..atom_count.
    firsts = [pair[0] for pair in idx_pairs]
    serials = [pair[1] for pair in idx_pairs]
    children = [pair[1] for pair in h_parent_pairs]
    parents = [pair[0] for pair in h_parent_pairs]
    duplicate_firsts = sorted({value for value in firsts if firsts.count(value) > 1})
    outside_firsts = sorted(
        {value for value in firsts if not 1 <= value <= smiles_atom_total}
    )
    missing_firsts = sorted(set(range(1, smiles_atom_total + 1)) - set(firsts))
    if duplicate_firsts or outside_firsts or missing_firsts:
        violations.append(
            "REMARK SMILES IDX: SMILES atom indices must be exactly 1.."
            f"{smiles_atom_total} each once; outside that range {outside_firsts}, "
            f"duplicated {duplicate_firsts}, missing {missing_firsts}"
        )
    duplicate_serials = sorted({serial for serial in serials if serials.count(serial) > 1})
    if duplicate_serials:
        violations.append(
            f"REMARK SMILES IDX: duplicate PDBQT serial(s) {duplicate_serials}"
        )
    outside_serials = sorted(
        {serial for serial in serials if not 1 <= serial <= atom_count}
    )
    if outside_serials:
        violations.append(
            f"REMARK SMILES IDX: PDBQT serial(s) {outside_serials} outside "
            f"1..{atom_count}"
        )
    duplicate_children = sorted({child for child in children if children.count(child) > 1})
    if duplicate_children:
        violations.append(
            f"REMARK H PARENT: duplicate child serial(s) {duplicate_children}"
        )
    outside_children = sorted(
        {child for child in children if not 1 <= child <= atom_count}
    )
    if outside_children:
        violations.append(
            f"REMARK H PARENT: child serial(s) {outside_children} outside 1..{atom_count}"
        )
    outside_parents = sorted(
        {parent for parent in parents if not 1 <= parent <= smiles_atom_total}
    )
    if outside_parents:
        violations.append(
            f"REMARK H PARENT: parent SMILES atom index(es) {outside_parents} outside "
            f"1..{smiles_atom_total}"
        )
    if violations:
        notes.extend(sorted(violations))
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    for smiles_index, serial in idx_pairs:
        atom = read.atoms[serial - 1]
        ad4_element = TYPE_ELEMENTS[atom.atom_type]
        template_atom = template.GetAtomWithIdx(smiles_index - 1)
        if template_atom.GetSymbol() != ad4_element:
            violations.append(
                f"atom {atom.serial - 1} (line {atom.line}): AD4 type "
                f"{atom.atom_type!r} names element {ad4_element}, but REMARK SMILES "
                f"atom {smiles_index} is element {template_atom.GetSymbol()}"
            )
        if ad4_element == "C" and template_atom.GetIsAromatic() != (atom.atom_type == "A"):
            violations.append(
                f"atom {atom.serial - 1} (line {atom.line}): carbon aromaticity "
                f"disagrees with AD4 type {atom.atom_type!r} (REMARK SMILES atom "
                f"{smiles_index} is "
                f"{'aromatic' if template_atom.GetIsAromatic() else 'not aromatic'})"
            )
    idx_serial_set = set(serials)
    covered_children = sorted({child for child in set(children) if child in idx_serial_set})
    if covered_children:
        violations.append(
            f"REMARK H PARENT: child serial(s) {covered_children} are REMARK SMILES "
            "IDX atom(s), not retained hydrogens"
        )
    not_hydrogen = sorted(
        {
            child
            for child in set(children)
            if not read.atoms[child - 1].atom_type.startswith(_HYDROGEN_TYPE_PREFIX)
        }
    )
    if not_hydrogen:
        violations.append(
            f"REMARK H PARENT: child serial(s) {not_hydrogen} are not hydrogen-typed "
            "PDBQT atom(s)"
        )
    hydrogen_parents = sorted(
        {
            parent
            for parent in set(parents)
            if template.GetAtomWithIdx(parent - 1).GetSymbol() == "H"
        }
    )
    if hydrogen_parents:
        violations.append(
            f"REMARK H PARENT: parent SMILES atom(s) {hydrogen_parents} are hydrogens"
        )
    union = sorted(idx_serial_set | set(children))
    if union != list(range(1, atom_count + 1)):
        violations.append(
            f"REMARK SMILES IDX and REMARK H PARENT must cover every PDBQT atom "
            f"exactly once (1..{atom_count}); the union is {union}"
        )
    children_by_parent: dict[int, list[int]] = {}
    for parent, child in h_parent_pairs:
        children_by_parent.setdefault(parent, []).append(child)
    for parent in sorted(children_by_parent):
        if parent in hydrogen_parents:
            continue
        template_atom = template.GetAtomWithIdx(parent - 1)
        parent_element = template_atom.GetSymbol()
        parent_children = children_by_parent[parent]
        for child in parent_children:
            child_type = read.atoms[child - 1].atom_type
            if child_type == "HD" and parent_element not in _HD_PARENT_ELEMENTS:
                violations.append(
                    f"REMARK H PARENT: HD child serial {child} is bonded to parent "
                    f"element {parent_element}, which is none of "
                    f"{', '.join(_HD_PARENT_ELEMENTS)}"
                )
            if child_type == "H" and parent_element in _HD_PARENT_ELEMENTS:
                violations.append(
                    f"REMARK H PARENT: nonpolar H child serial {child} is bonded to "
                    f"parent element {parent_element}, which is one of "
                    f"{', '.join(_HD_PARENT_ELEMENTS)}"
                )
        total_hydrogens = int(template_atom.GetTotalNumHs())
        if len(parent_children) > total_hydrogens:
            violations.append(
                f"REMARK H PARENT: parent SMILES atom {parent} carries "
                f"{len(parent_children)} retained hydrogen(s) but the REMARK SMILES "
                f"counts only {total_hydrogens}"
            )
    if violations:
        notes.extend(sorted(violations))
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    # The REMARK SMILES describes the same graph: build the molecule in PDBQT order.
    serial_by_smiles: dict[int, int] = {}
    smiles_by_serial: dict[int, int] = {}
    for smiles_index, serial in idx_pairs:
        serial_by_smiles[smiles_index] = serial
        smiles_by_serial[serial] = smiles_index
    children_by_parent = {}
    for parent, child in h_parent_pairs:
        children_by_parent.setdefault(parent, []).append(child)
    try:
        kekulized = chem.kekulized_copy(template)
    except chem.StructureError as exc:
        notes.append(f"the REMARK SMILES cannot be kekulized: {exc}")
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    atom_specs: list[tuple[str, int, int, int]] = []
    bookkeeping: list[tuple[str, str, int, int]] = []
    for atom in read.atoms:
        smiles_index = smiles_by_serial.get(atom.serial)
        if smiles_index is not None:
            template_atom = template.GetAtomWithIdx(smiles_index - 1)
            element = TYPE_ELEMENTS[atom.atom_type]
            parent_children = len(children_by_parent.get(smiles_index, ()))
            # Retained hydrogens are the explicit hydrogen atoms of the rebuilt graph: the
            # H PARENT children plus hydrogens the REMARK SMILES writes as separate atoms.
            graph_hydrogens = sum(
                1 for neighbour in template_atom.GetNeighbors()
                if neighbour.GetAtomicNum() == 1
            )
            retained = graph_hydrogens + parent_children
            merged = int(template_atom.GetTotalNumHs()) - parent_children
            spec = (
                element,
                int(template_atom.GetFormalCharge()),
                int(template_atom.GetIsotope()),
                merged,
            )
        else:
            element = "H"
            retained = 0
            merged = 0
            spec = (element, 0, 0, 0)
        atom_specs.append(spec)
        bookkeeping.append((element, atom.atom_type, retained, merged))
    bonds: list[tuple[int, int, str]] = []
    for bond in kekulized.GetBonds():
        first = serial_by_smiles[int(bond.GetBeginAtomIdx()) + 1] - 1
        second = serial_by_smiles[int(bond.GetEndAtomIdx()) + 1] - 1
        bonds.append((first, second, str(bond.GetBondType()).lower()))
    for parent, child in h_parent_pairs:
        bonds.append((serial_by_smiles[parent] - 1, child - 1, "single"))
    try:
        molecule = chem.molecule_from_graph(atom_specs, bonds)
        placed = chem.with_coordinates(
            molecule, [(atom.x, atom.y, atom.z) for atom in read.atoms]
        )
    except (chem.StructureError, ValueError) as exc:
        notes.append(f"the rebuilt graph cannot be built as a molecule: {exc}")
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    branch_violations = [
        f"line {branch.line}: BRANCH {branch.parent_serial} {branch.first_serial}: parent "
        f"atom {branch.parent_serial - 1} is not bonded to the first branch atom "
        f"{branch.first_serial - 1} in the rebuilt graph"
        for branch in read.branches
        if placed.GetBondBetweenAtoms(branch.parent_serial - 1, branch.first_serial - 1) is None
    ]
    # Every hydrogen of the rebuilt graph obeys the typing rule whatever REMARK record
    # placed it (an H PARENT child or a SMILES atom): HD/HS bonds to N, O, F, P or S, H to
    # none of them, and a hydrogen has exactly one bond.
    for atom in placed.GetAtoms():
        if atom.GetSymbol() != "H":
            continue
        index = int(atom.GetIdx())
        read_atom = read.atoms[index]
        neighbours = atom.GetNeighbors()
        if len(neighbours) != 1:
            branch_violations.append(
                f"atom {index} (line {read_atom.line}): hydrogen atom carries "
                f"{len(neighbours)} bond(s); a hydrogen must bond to exactly one atom"
            )
            continue
        polar_bond = neighbours[0].GetSymbol() in _HD_PARENT_ELEMENTS
        typed_polar = read_atom.atom_type in _POLAR_HYDROGEN_TYPES
        if typed_polar != polar_bond:
            branch_violations.append(
                f"atom {index} (line {read_atom.line}): AD4 type {read_atom.atom_type!r} "
                f"disagrees with the parent element {neighbours[0].GetSymbol()}; HD bonds "
                f"to one of {', '.join(_HD_PARENT_ELEMENTS)}, H to none of them"
            )
    try:
        placed_fragments = chem.component_count(placed)
    except chem.StructureError as exc:
        branch_violations.append(f"the rebuilt molecule cannot be split into fragments: {exc}")
    else:
        if placed_fragments != 1:
            branch_violations.append(
                f"the rebuilt molecule has {placed_fragments} separate fragment(s); a "
                "ligand must be one connected molecule"
            )

    if branch_violations:
        notes.extend(sorted(branch_violations))
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    # X. Stereochemistry: the coordinates must perceive what the REMARK SMILES declares.
    try:
        declared_molecule = chem.smiles_stereo_copy(template)
        declared_atoms, declared_bonds = _stereo_labels(declared_molecule)
    except chem.StructureError as exc:
        notes.append(f"the REMARK SMILES stereochemistry cannot be assigned: {exc}")
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    declared: dict[tuple[str, tuple[int, ...]], str] = {}
    for index, label in declared_atoms.items():
        declared[("atom", (serial_by_smiles[index + 1] - 1,))] = label
    for (first, second), label in declared_bonds.items():
        pair = tuple(
            sorted((serial_by_smiles[first + 1] - 1, serial_by_smiles[second + 1] - 1))
        )
        declared[("bond", pair)] = label
    try:
        perceived = chem.stereo_from_3d_copy(placed)
        perceived_atoms, perceived_bonds = _stereo_labels(perceived)
    except chem.StructureError as exc:
        notes.append(f"the stereochemistry cannot be perceived from the coordinates: {exc}")
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    perceived_labels: dict[tuple[str, tuple[int, ...]], str] = {}
    for index, label in perceived_atoms.items():
        perceived_labels[("atom", (index,))] = label
    for (first, second), label in perceived_bonds.items():
        perceived_labels[("bond", (first, second))] = label
    stereo_conflicts: list[str] = []
    for key in sorted(set(declared)):
        kind, atoms = key
        got = perceived_labels.get(key)
        if got == declared[key]:
            continue
        where = f"atom {atoms[0]}" if kind == "atom" else f"bond ({atoms[0]}, {atoms[1]})"
        stereo_conflicts.append(
            f"stereo conflict at {where}: REMARK declares {declared[key]}, the "
            f"coordinates give {got if got is not None else 'no label'}"
        )
    if stereo_conflicts:
        notes.extend(sorted(stereo_conflicts))
        return _failed((REASON_STEREO_CONFLICT,), structure, remarks, notes)
    # OK. The rebuilt record and molecule.
    stereo_elements = [
        {
            "kind": kind,
            "atoms": list(atoms),
            "declared": declared.get((kind, atoms)),
            "perceived": perceived_labels.get((kind, atoms)),
        }
        for kind, atoms in sorted(set(declared) | set(perceived_labels))
    ]
    atom_rows = []
    for index, atom in enumerate(perceived.GetAtoms()):
        element, atom_type, retained, merged = bookkeeping[index]
        atom_rows.append(
            {
                "pdbqt_atom_index": index,
                "element": element,
                "ad4_atom_type": atom_type,
                "formal_charge": int(atom.GetFormalCharge()),
                "aromatic": bool(atom.GetIsAromatic()),
                "retained_hydrogens": retained,
                "merged_hydrogens": merged,
            }
        )
    bond_rows = []
    for bond in perceived.GetBonds():
        first, second = sorted((int(bond.GetBeginAtomIdx()), int(bond.GetEndAtomIdx())))
        if bond.GetIsAromatic() or str(bond.GetBondType()) == "AROMATIC":
            bond_type = "aromatic"
        else:
            bond_type = str(bond.GetBondType()).lower()
        bond_rows.append({"atom_1": first, "atom_2": second, "bond_type": bond_type})
    bond_rows.sort(key=lambda row: (row["atom_1"], row["atom_2"]))
    heavy_atoms = sum(1 for row in atom_rows if row["element"] != "H")
    hydrogen_atoms = len(atom_rows) - heavy_atoms
    retained_polar = sum(
        1
        for row in atom_rows
        if row["element"] == "H" and row["ad4_atom_type"] in _POLAR_HYDROGEN_TYPES
    )
    try:
        canonical = chem.canonical_smiles(perceived)
        net_charge = chem.formal_charge(perceived)
    except chem.StructureError as exc:
        notes.append(f"the rebuilt molecule cannot be described: {exc}")
        return _failed((REASON_RECONSTRUCTION_MISMATCH,), structure, remarks, notes)
    molecule_record = {
        "smiles_idx": [list(pair) for pair in idx_pairs],
        "h_parent": [list(pair) for pair in h_parent_pairs],
        "atom_count": len(atom_rows),
        "heavy_atoms": heavy_atoms,
        "hydrogen_atoms": hydrogen_atoms,
        "retained_polar_hydrogens": retained_polar,
        "retained_nonpolar_hydrogens": hydrogen_atoms - retained_polar,
        "merged_hydrogens": sum(row["merged_hydrogens"] for row in atom_rows),
        "bond_count": len(bond_rows),
        "smiles": canonical,
        "formal_charge": net_charge,
        "partial_charge_sum": _round_charge(sum(atom.partial_charge for atom in read.atoms)),
        "atoms": atom_rows,
        "bonds": bond_rows,
        "stereo_elements": stereo_elements,
    }
    return _Outcome(
        status=STATUS_REBUILT,
        reason_codes=(),
        structure=structure,
        remarks=remarks,
        molecule_record=molecule_record,
        molecule=perceived,
        notes=tuple(notes),
    )


# --- the entry point and the report checker ---------------------------------------------------
def rebuild_ligand_from_pdbqt(pdbqt: bytes) -> LigandRebuild:
    """Rebuild one ligand molecule from PDBQT bytes alone; nothing is written to disk.

    The input must be the exact ``bytes`` of one PDBQT text (anything else raises
    :class:`InputError`). The rebuild reads only the structure records and the Meeko-style
    REMARK records carried by those bytes; the prepared SD file, the Meeko setup and the
    preparation records are never read. A caller error raises; a content problem is always
    reported through :class:`LigandRebuild`, and a report that fails its own schema or
    consistency checks is a library bug and raises ``RuntimeError``. RDKit must be
    installed (``ChemUnavailable`` otherwise); Meeko is never needed.
    """
    if not isinstance(pdbqt, bytes):
        raise InputError(
            "pdbqt: expected the PDBQT text as bytes",
            details=[f"pdbqt: expected bytes, got {type(pdbqt).__name__}"],
        )
    digest = hashlib.sha256(pdbqt).hexdigest()
    toolkit_version = chem.toolkit_version()
    try:
        text = pdbqt.decode("ascii")
    except UnicodeDecodeError:
        outcome = _failed(
            (REASON_RECONSTRUCTION_MISMATCH,),
            None,
            _remarks_record(_RemarkTexts((), (), (), False, False, False, ()), 0, 0, None),
            ["the PDBQT bytes are not ASCII text"],
        )
    else:
        outcome = _rebuild(text)
    record: dict[str, Any] = {
        "schema_version": "1.0",
        "pdbqt_sha256": digest,
        "toolkit_version": toolkit_version,
        "status": outcome.status,
        "reason_codes": list(_sorted_reasons(outcome.reason_codes)),
        "structure": outcome.structure,
        "remarks": outcome.remarks,
        "molecule": outcome.molecule_record,
        "notes": sorted(set(outcome.notes)),
    }
    problems = rebuild_record_problems(record, "pdbqt rebuild")
    if problems:
        raise RuntimeError(
            "PDBQT rebuild report fails its schema or its own consistency checks "
            "(library bug): " + "; ".join(problems)
        )
    return LigandRebuild(
        status=record["status"],
        reason_codes=tuple(record["reason_codes"]),
        record=record,
        molecule=outcome.molecule,
        notes=tuple(record["notes"]),
        sha256=digest,
    )


def _structure_problems(structure: dict[str, Any], location: str) -> list[str]:
    """Consistency problems of the ``structure`` object of a schema-valid report."""
    problems: list[str] = []
    atoms = structure["atoms"]
    atom_count = structure["atom_count"]
    if len(atoms) != atom_count:
        problems.append(
            f"{location}: structure.atom_count: expected {len(atoms)} from the atoms list, "
            f"got {atom_count!r}"
        )
    for index, row in enumerate(atoms):
        if row["pdbqt_atom_index"] != index:
            problems.append(
                f"{location}: structure.atoms[{index}].pdbqt_atom_index: expected the row "
                f"position {index}, got {row['pdbqt_atom_index']!r}"
            )
    tree = structure["torsion_tree"]
    owners: dict[int, int] = {}
    seen: set[int] = set()
    member_entries = 0
    groups = [("root", tree["root"], 0)] + [
        (f"branches[{index}]", branch["atoms"], index + 1)
        for index, branch in enumerate(tree["branches"])
    ]
    if tree["root"] != list(range(len(tree["root"]))):
        problems.append(f"{location}: structure.torsion_tree.root: expected initial ATOM order")
    for name, members, group_index in groups:
        if any(a >= b for a, b in zip(members, members[1:], strict=False)):
            problems.append(f"{location}: structure.torsion_tree.{name}: expected ATOM order")
        for member in members:
            member_entries += 1
            if member in seen:
                problems.append(
                    f"{location}: structure.torsion_tree.{name}: atom index {member} is "
                    "placed more than once"
                )
                continue
            seen.add(member)
            if not 0 <= member < atom_count:
                problems.append(
                    f"{location}: structure.torsion_tree.{name}: atom index {member!r} is "
                    f"outside the zero-based range 0..{atom_count - 1}"
                )
                continue
            owners[member] = group_index
    unexpected = sorted(member for member in seen if not 0 <= member < atom_count)
    missing_count = atom_count - len(owners)
    if missing_count > 0 or unexpected:
        if atom_count <= member_entries + len(atoms) + 1:
            missing_text = f"missing {[i for i in range(atom_count) if i not in owners]}"
        else:
            missing_text = f"missing {max(missing_count, 0)} atom(s)"
        problems.append(
            f"{location}: structure.torsion_tree: the root and branch groups must place "
            f"every atom of the zero-based range 0..{atom_count - 1} exactly once; "
            f"{missing_text}, unexpected {unexpected}"
        )
    previous_first: int | None = None
    for index, branch in enumerate(tree["branches"]):
        prefix = f"{location}: structure.torsion_tree.branches[{index}]"
        group_index = index + 1
        members = branch["atoms"]
        first = branch["first"]
        parent = branch["parent"]
        if not members or first != members[0]:
            problems.append(
                f"{prefix}.first: expected the first atom of the branch "
                f"({members[0] if members else None!r}), got {first!r}"
            )
        if previous_first is not None and first <= previous_first:
            problems.append(
                f"{prefix}.first: branches must follow increasing zero-based first-atom "
                f"order; {first!r} does not follow {previous_first!r}"
            )
        previous_first = first
        if parent in members:
            problems.append(f"{prefix}.parent: atom {parent} is inside its own branch")
        if not 0 <= parent < atom_count:
            problems.append(
                f"{prefix}.parent: atom index {parent} is outside "
                f"0..{atom_count - 1}"
            )
            continue
        if 0 <= first < atom_count and parent >= first:
            problems.append(
                f"{prefix}.parent: atom {parent} must appear before the branch first "
                f"atom {first}"
            )
        parent_group = owners.get(parent)
        if parent_group is None:
            problems.append(
                f"{prefix}.parent: atom {parent} is not placed in the root or any branch"
            )
            continue
        if parent_group > group_index:
            problems.append(
                f"{prefix}.parent: atom {parent} belongs to branches[{parent_group - 1}], "
                "which comes after this branch in BRANCH-line order"
            )
            continue
    # Walk the actual ATOM order, including parent atoms after a nested ENDBRANCH.
    # Once a group has closed, neither another member nor a new child may use it.
    if not problems:
        stack = [0]
        for serial in range(len(atoms)):
            group = owners[serial]
            opening = group > 0 and serial == groups[group][1][0]
            target = owners[tree["branches"][group - 1]["parent"]] if opening else group
            while stack and stack[-1] != target:
                stack.pop()
            if not stack:
                field = "parent" if opening else "atoms"
                problems.append(
                    f"{location}: structure.torsion_tree.{groups[group][0]}.{field}: "
                    f"{groups[target][0]} is not an open parent group at atom {serial}"
                )
                break
            if opening:
                stack.append(group)
    if tree["flexibility_score"] is None and tree["torsdof"] != len(tree["branches"]):
        problems.append(
            f"{location}: structure.torsion_tree.torsdof: expected "
            f"{len(tree['branches'])} (the number of branches) when flexibility_score is "
            f"null, got {tree['torsdof']!r}"
        )
    return problems


def _molecule_problems(
    record: dict[str, Any],
    location: str,
) -> list[str]:
    """Consistency problems of the ``molecule`` object of a schema-valid rebuilt report."""
    problems: list[str] = []
    molecule = record["molecule"]
    structure = record["structure"]
    remarks = record["remarks"]
    rows = molecule["atoms"]
    atom_count = molecule["atom_count"]
    if len(rows) != atom_count:
        problems.append(
            f"{location}: molecule.atom_count: expected {len(rows)} from the atoms list, "
            f"got {atom_count!r}"
        )
        return problems
    if structure is not None:
        if structure["atom_count"] != atom_count:
            problems.append(
                f"{location}: molecule.atom_count: expected {structure['atom_count']} from "
                f"the structure records, got {atom_count!r}"
            )
        if len(structure["atoms"]) != len(rows):
            problems.append(f"{location}: molecule.atoms: length differs from structure.atoms")
            return problems
        for index, structure_row in enumerate(structure["atoms"]):
            if structure_row["ad4_atom_type"] != rows[index]["ad4_atom_type"]:
                problems.append(
                    f"{location}: molecule.atoms[{index}].ad4_atom_type: "
                    f"{rows[index]['ad4_atom_type']!r} disagrees with the structure "
                    f"record {structure_row['ad4_atom_type']!r}"
                )
    if remarks["smiles_idx_pairs"] != remarks["smiles_atom_count"]:
        problems.append(
            f"{location}: remarks.smiles_idx_pairs: expected {remarks['smiles_atom_count']!r} "
            f"(one pair per REMARK SMILES atom), got {remarks['smiles_idx_pairs']!r}"
        )
    for index, row in enumerate(rows):
        if row["pdbqt_atom_index"] != index:
            problems.append(
                f"{location}: molecule.atoms[{index}].pdbqt_atom_index: expected the row "
                f"position {index}, got {row['pdbqt_atom_index']!r}"
            )
        element = TYPE_ELEMENTS.get(row["ad4_atom_type"])
        if element is None:
            problems.append(
                f"{location}: molecule.atoms[{index}].ad4_atom_type: unknown AD4 atom type "
                f"{row['ad4_atom_type']!r}"
            )
        elif row["element"] != element:
            problems.append(
                f"{location}: molecule.atoms[{index}].element: expected {element!r} for "
                f"AD4 type {row['ad4_atom_type']!r}, got {row['element']!r}"
            )
        if row["element"] == "C" and row["aromatic"] != (row["ad4_atom_type"] == "A"):
            problems.append(
                f"{location}: molecule.atoms[{index}].aromatic: aromaticity "
                f"{row['aromatic']!r} disagrees with the carbon AD4 type "
                f"{row['ad4_atom_type']!r}"
            )
    heavy_count = sum(1 for row in rows if row["element"] != "H")
    if molecule["heavy_atoms"] != heavy_count:
        problems.append(
            f"{location}: molecule.heavy_atoms: expected {heavy_count} non-hydrogen rows, "
            f"got {molecule['heavy_atoms']!r}"
        )
    if molecule["hydrogen_atoms"] != len(rows) - heavy_count:
        problems.append(
            f"{location}: molecule.hydrogen_atoms: expected {len(rows) - heavy_count} "
            f"hydrogen rows, got {molecule['hydrogen_atoms']!r}"
        )
    polar_count = sum(
        1
        for row in rows
        if row["element"] == "H" and row["ad4_atom_type"] in _POLAR_HYDROGEN_TYPES
    )
    if molecule["retained_polar_hydrogens"] != polar_count:
        problems.append(
            f"{location}: molecule.retained_polar_hydrogens: expected {polar_count} HD/HS "
            f"rows, got {molecule['retained_polar_hydrogens']!r}"
        )
    if molecule["retained_nonpolar_hydrogens"] != molecule["hydrogen_atoms"] - polar_count:
        problems.append(
            f"{location}: molecule.retained_nonpolar_hydrogens: expected "
            f"{molecule['hydrogen_atoms'] - polar_count} non-polar hydrogen rows, got "
            f"{molecule['retained_nonpolar_hydrogens']!r}"
        )
    if molecule["merged_hydrogens"] != sum(row["merged_hydrogens"] for row in rows):
        problems.append(
            f"{location}: molecule.merged_hydrogens: expected "
            f"{sum(row['merged_hydrogens'] for row in rows)} from the atom rows, got "
            f"{molecule['merged_hydrogens']!r}"
        )
    bonds = molecule["bonds"]
    if molecule["bond_count"] != len(bonds):
        problems.append(
            f"{location}: molecule.bond_count: expected {len(bonds)} from the bonds list, "
            f"got {molecule['bond_count']!r}"
        )
    previous: tuple[int, int] | None = None
    seen_bonds: set[tuple[int, int]] = set()
    neighbours: dict[int, list[int]] = {}
    for position, bond in enumerate(bonds):
        prefix = f"{location}: molecule.bonds[{position}]"
        first, second = bond["atom_1"], bond["atom_2"]
        if not 0 <= first < atom_count or not 0 <= second < atom_count:
            problems.append(
                f"{prefix}: atom indices ({first!r}, {second!r}) are outside "
                f"0..{atom_count - 1}"
            )
            continue
        if first >= second:
            problems.append(
                f"{prefix}: atom_1 must be below atom_2, got ({first!r}, {second!r})"
            )
        key = (first, second)
        if previous is not None and key <= previous:
            problems.append(
                f"{prefix}: bonds must be sorted by (atom_1, atom_2); {key} does not "
                f"follow {previous}"
            )
        if key in seen_bonds:
            problems.append(f"{prefix}: duplicate bond {key}")
        seen_bonds.add(key)
        previous = key
        neighbours.setdefault(first, []).append(second)
        neighbours.setdefault(second, []).append(first)
    for i, branch in enumerate(structure["torsion_tree"]["branches"]):
        edge = tuple(sorted((branch["parent"], branch["first"])))
        if edge not in seen_bonds:
            problems.append(
                f"{location}: structure.torsion_tree.branches[{i}].parent: "
                f"branch edge {edge} is absent from molecule.bonds"
            )
    for position, bond in enumerate(bonds):
        first, second = bond["atom_1"], bond["atom_2"]
        if not 0 <= first < atom_count or not 0 <= second < atom_count:
            continue
        if rows[first]["element"] == "H" and rows[second]["element"] == "H":
            problems.append(
                f"{location}: molecule.bonds[{position}]: hydrogen atoms {first} and "
                f"{second} must not be bonded"
            )
    for index, row in enumerate(rows):
        hydrogen_neighbours = sum(
            1 for neighbour in neighbours.get(index, ()) if rows[neighbour]["element"] == "H"
        )
        if row["retained_hydrogens"] != hydrogen_neighbours:
            problems.append(
                f"{location}: molecule.atoms[{index}].retained_hydrogens: "
                f"{row['retained_hydrogens']!r} does not equal the {hydrogen_neighbours} "
                "hydrogen neighbour(s) in bonds"
            )
        if row["element"] == "H" and len(neighbours.get(index, ())) != 1:
            problems.append(
                f"{location}: molecule.atoms[{index}]: a hydrogen row must carry exactly "
                f"one bond, got {len(neighbours.get(index, ()))}"
            )
    if molecule["formal_charge"] != sum(row["formal_charge"] for row in rows):
        problems.append(
            f"{location}: molecule.formal_charge: expected "
            f"{sum(row['formal_charge'] for row in rows)} from the atom rows, got "
            f"{molecule['formal_charge']!r}"
        )
    if structure is not None:
        expected_sum = _round_charge(
            sum(row["partial_charge"] for row in structure["atoms"])
        )
        if molecule["partial_charge_sum"] != expected_sum:
            problems.append(
                f"{location}: molecule.partial_charge_sum: expected {expected_sum!r} from "
                f"the structure charges, got {molecule['partial_charge_sum']!r}"
            )
    keys = [(element["kind"], tuple(element["atoms"])) for element in molecule["stereo_elements"]]
    if keys != sorted(keys):
        problems.append(
            f"{location}: molecule.stereo_elements: elements must be sorted by "
            f"(kind, atoms); got {keys}"
        )
    for index, element in enumerate(molecule["stereo_elements"]):
        prefix = f"{location}: molecule.stereo_elements[{index}]"
        if any(not 0 <= atom < atom_count for atom in element["atoms"]):
            problems.append(
                f"{prefix}.atoms: indices {element['atoms']} are outside 0..{atom_count - 1}"
            )
        if element["kind"] == "bond" and element["atoms"][0] >= element["atoms"][1]:
            problems.append(
                f"{prefix}.atoms: bond indices must be ascending, got {element['atoms']}"
            )
        if element["perceived"] is None:
            problems.append(f"{prefix}.perceived: a rebuilt report perceives every element")
        if element["declared"] is not None and element["declared"] != element["perceived"]:
            problems.append(
                f"{prefix}: declared {element['declared']!r} and perceived "
                f"{element['perceived']!r} disagree on a rebuilt report"
            )
    return problems


def _replay_problems(record: dict[str, Any], location: str) -> list[str]:
    """Replay the graph from the report alone. The original byte digest needs the input."""
    structure, remarks, molecule = record["structure"], record["remarks"], record["molecule"]
    tree = structure["torsion_tree"]

    def tokens(key: str) -> tuple[tuple[str, int], ...]:
        return tuple((str(value), 0) for pair in molecule[key] for value in pair)

    raw = _RemarkTexts(
        smiles_values=(remarks["smiles"],),
        idx_tokens=tokens("smiles_idx"),
        h_parent_tokens=tokens("h_parent"),
        idx_present=remarks["smiles_idx_present"],
        h_parent_present=remarks["h_parent_present"],
        index_map_present=remarks["index_map_present"],
        damaged=(),
    )
    # Convert zero-based report indices back to serials. Line numbers are unavailable.
    read = _StructureRead(
        atoms=tuple(
            _AtomRead(i, row["ad4_atom_type"], row["x"], row["y"], row["z"],
                      row["partial_charge"], 0)
            for i, row in enumerate(structure["atoms"], 1)
        ),
        root_serials=tuple(i + 1 for i in tree["root"]),
        branches=tuple(
            _BranchRead(b["parent"] + 1, b["first"] + 1, tuple(i + 1 for i in b["atoms"]), 0)
            for b in tree["branches"]
        ),
        torsdof=tree["torsdof"],
        torsdof_note=None,
        flexibility_score=tree["flexibility_score"],
    )
    replay = _assemble(raw, read)
    if replay.molecule_record is None:
        return [
            f"{location}: remarks.smiles, molecule.smiles_idx, molecule.h_parent and "
            f"structure.torsion_tree.branches cannot reproduce molecule: {note}"
            for note in replay.notes
        ] or [f"{location}: molecule: replay failed ({replay.status})"]
    problems = []
    for section, expected in (("remarks", replay.remarks), ("molecule", replay.molecule_record)):
        for key, value in expected.items():
            actual = record[section][key]
            if actual == value:
                continue
            path = f"{section}.{key}"
            if isinstance(value, list) and len(value) == len(actual):
                i = next(i for i, item in enumerate(value) if item != actual[i])
                path += f"[{i}]"
                if isinstance(value[i], dict):
                    field = next(k for k, v in value[i].items() if v != actual[i][k])
                    path += f".{field}"
            problems.append(
                f"{location}: {path}: inconsistent with replay from remarks.smiles and indices"
            )
    return problems


def rebuild_record_problems(record: Any, location: str = "pdbqt_rebuild") -> list[str]:
    """Return the problems of one rebuild report beyond its schema, each naming the field.

    The schema itself is validated first (via :func:`rnp.config.validate_document`,
    converting :class:`rnp.errors.ConfigError` into problem strings), so one call tells
    whether a report is trustworthy. When the schema passes, the deeper checks follow:
    strict-JSON numbers, structure indices and torsion tree, REMARK pair counts,
    molecule/structure agreement, element and hydrogen bookkeeping, bond order and
    hydrogen bonding, charge sums and stereochemistry. An empty list means the record is
    internally consistent. Verifying the digest still requires the original bytes.
    """
    problems: list[str] = [f"{location}: {note}" for note in number_problems(record)]
    try:
        validate_document(record, SCHEMA_NAME, f"{location} report")
    except ConfigError as error:
        prefix = f"{location} report: "
        problems.extend(
            f"{location}: {detail[len(prefix):] if detail.startswith(prefix) else detail}"
            for detail in error.details
        )
        return problems

    structure, remarks, molecule = record["structure"], record["remarks"], record["molecule"]
    # JSON Schema accepts 4.0 for an integer. Only these scalar fields allow floats.
    real_fields = {"x", "y", "z", "partial_charge", "partial_charge_sum", "flexibility_score"}

    def check_numbers(value: Any, path: str) -> None:
        if isinstance(value, dict):
            for key, item in value.items():
                if key not in real_fields:
                    check_numbers(item, f"{path}.{key}")
        elif isinstance(value, list):
            for index, item in enumerate(value):
                check_numbers(item, f"{path}[{index}]")
        elif isinstance(value, float):
            problems.append(f"{path}: expected an integer, got float {value!r}")

    check_numbers(record, location)
    if structure is not None:
        for index, row in enumerate(structure["atoms"]):
            for key in ("x", "y", "z", "partial_charge"):
                value = row[key]
                upper = 1000 if key == "partial_charge" else 10000
                if not -1000 < value < upper or round(value, 3) != value:
                    problems.append(
                        f"{location}: structure.atoms[{index}].{key}: "
                        "not representable in the PDBQT field"
                    )
    if problems:
        return problems

    if structure is not None:
        if structure["atom_count"] != len(structure["atoms"]):
            problems.append(
                f"{location}: structure.atom_count: expected {len(structure['atoms'])} "
                f"from the atoms list, got {structure['atom_count']!r}"
            )
        else:
            problems.extend(_structure_problems(structure, location))
    if remarks["smiles_idx_pairs"] > 0 and not remarks["smiles_idx_present"]:
        problems.append(
            f"{location}: remarks.smiles_idx_pairs: pairs are counted but "
            "remarks.smiles_idx_present is false"
        )
    if remarks["h_parent_pairs"] > 0 and not remarks["h_parent_present"]:
        problems.append(
            f"{location}: remarks.h_parent_pairs: pairs are counted but "
            "remarks.h_parent_present is false"
        )
    if molecule is not None:
        problems.extend(_molecule_problems(record, location))
        if not problems:
            problems.extend(_replay_problems(record, location))
    return problems


__all__ = [
    "REASON_MISSING_REMARK",
    "REASON_RECONSTRUCTION_MISMATCH",
    "REASON_STEREO_CONFLICT",
    "REASON_UNSUPPORTED_PSEUDOATOM",
    "REBUILD_REASON_CODES",
    "REBUILD_STATUSES",
    "SCHEMA_NAME",
    "STATUS_FAILED",
    "STATUS_INSUFFICIENT_INFORMATION",
    "STATUS_REBUILT",
    "TYPE_ELEMENTS",
    "LigandRebuild",
    "rebuild_ligand_from_pdbqt",
    "rebuild_record_problems",
]
