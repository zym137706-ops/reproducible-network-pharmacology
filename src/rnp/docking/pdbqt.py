"""In-memory PDBQT generation for one prepared ligand conformer (M3.3.2).

Scope: a library that converts ONE prepared ligand conformer (a ``LigandPreparation``)
into the exact PDBQT bytes, in memory. The molecule handed to Meeko is the one read back
from the preparation's recorded SD-file bytes, so the PDBQT is a function of the recorded
evidence and the protocol: identical recorded evidence always gives identical PDBQT bytes,
an in-memory molecule edit that leaves the recorded SD file unchanged cannot change the
PDBQT, and an edit that does change it is refused. Nothing is written to disk, no
receptor is prepared, no search box is built, no docking is executed and Vina is not used.
This is the only module of the package that imports Meeko, and it does so lazily inside
:func:`write_ligand_pdbqt`; RDKit is reached only through :mod:`rnp.structures.chem`.

Everything chemical is driven by the validated protocol: the 14 ``preparation.meeko``
settings are passed to ``meeko.MoleculePreparation`` unchanged and the three writer settings
are the fixed ``WRITER_CONSTANTS``. Meeko options the protocol does not list keep the Meeko
0.9.0 defaults; they are bound by the locked tool version in ``tool_versions.meeko``, not
chosen here.

First-version structural limits, reported as blocking reasons instead of silently produced
files: text that would contain Meeko macrocycle glue or water pseudo atoms (types matching
``PSEUDO_ATOM_TYPE_PREFIXES`` or ``PSEUDO_ATOM_TYPES``) is blocked as
``unsupported_pseudoatom``, and coordinates outside the fixed-width PDBQT column range
(:data:`PDBQT_COORDINATE_ABS_LIMIT`) are refused before Meeko is called. The generated text
is structurally validated record by record (exact ROOT/ENDROOT lines, ``BRANCH %3d %3d``
torsion-tree pairs, a final TORSDOF equal to the number of branches) and the Meeko REMARK
records a later reversible atom mapping needs (SMILES, SMILES IDX, INDEX MAP, and H PARENT
when a hydrogen of any atom type is retained) are checked and returned as facts.

Non-claims: a ``written`` result means the bytes were produced under the locked protocol and
passed the structural and REMARK checks of this module. It does not mean the ligand binds,
is active or was validated, and no reconstruction or atom mapping is performed here — that
is M3.3.3-M3.3.5.
"""

from __future__ import annotations

import contextlib
import copy
import hashlib
import importlib.metadata
import io
import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any, NamedTuple

from ..errors import InputError
from ..structures import chem
from .ligand import (
    LigandPreparation,
    preparation_record_problems,
    record_snapshot_sha256,
)
from .protocol import validate_protocol

#: The three writer settings the protocol fixes; never researcher choices.
WRITER_CONSTANTS = {"add_index_map": True, "remove_smiles": False, "bad_charge_ok": False}

#: The 14 preparation settings passed to ``meeko.MoleculePreparation`` unchanged.
PREPARATION_FIELDS = (
    "charge_model",
    "merge_these_atom_types",
    "hydrate",
    "flexible_amides",
    "rigidify_bonds_smarts",
    "rigidify_bonds_indices",
    "rigid_macrocycles",
    "untyped_macrocycles",
    "min_ring_size",
    "max_ring_size",
    "keep_chorded_rings",
    "keep_equivalent_rings",
    "double_bond_penalty",
    "macrocycle_allow_A",
)

#: REMARK records every written PDBQT must carry; H PARENT is conditional (retained hydrogens).
REQUIRED_REMARKS = ("SMILES", "SMILES IDX", "INDEX MAP")

#: PDBQT atom type prefixes and names that mark Meeko-added pseudo atoms this version
#: excludes: macrocycle glue atoms (``G*``/``CG*``) and water models (``W``).
PSEUDO_ATOM_TYPE_PREFIXES = ("G", "CG")
PSEUDO_ATOM_TYPES = ("W",)

#: Beyond +/- this value an 8-character fixed-width coordinate column cannot hold sign and
#: value, so Meeko would silently overflow the column; such molecules are refused instead.
PDBQT_COORDINATE_ABS_LIMIT = 999.9995

_HYDROGEN_TYPE_PREFIX = "H"
_POLAR_HYDROGEN_PREFIXES = ("HD", "HS")
#: One right-aligned ``%3d`` field: 1-2 digits space-padded to width 3, or 3-9 digits
#: (captured, whitespace and all, so ``int()`` can read it back).
_BRANCH_INTEGER_TEXT = r"(  [0-9]| [0-9]{2}|[0-9]{3,9})"
_BRANCH_TEXT = re.compile(rf"BRANCH {_BRANCH_INTEGER_TEXT} {_BRANCH_INTEGER_TEXT}\Z")
_ENDBRANCH_TEXT = re.compile(rf"ENDBRANCH {_BRANCH_INTEGER_TEXT} {_BRANCH_INTEGER_TEXT}\Z")
_TORSDOF_TEXT = re.compile(r"TORSDOF ([0-9]{1,9})\Z")
#: REMARK pair tokens are capped at 15 digits so oversized values are refused as non-pairs
#: instead of reaching ``int()`` (which raises past 4300 digits).
_INTEGER_TEXT = re.compile(r"[+-]?[0-9]{1,15}\Z")
_LINE_LENGTH = 79
#: 1-based columns Meeko 0.9.0 always writes as spaces in an ATOM record.
_ATOM_FIXED_BLANK_COLUMNS = (5, 6, 12, 17, 21, 27, 28, 29, 30, 67, 68, 77)
_SMILES_PREFIX = "REMARK SMILES "
_SMILES_IDX_PREFIX = "REMARK SMILES IDX "
_INDEX_MAP_PREFIX = "REMARK INDEX MAP "
_H_PARENT_PREFIX = "REMARK H PARENT "
_FLEXIBILITY_SCORE_PREFIX = "REMARK Flexibility Score"


class DockUnavailable(InputError):
    """Meeko is needed but the optional ``dock`` extra is not installed."""

    def __init__(self) -> None:
        super().__init__(
            "Meeko is not installed, so a ligand PDBQT cannot be generated",
            details=[
                "install the optional extra with: uv sync --extra dock",
                "or, with an installed wheel, install it again with the extra: "
                'pip install "<path to the wheel file>[dock]"',
            ],
        )


@dataclass(frozen=True)
class LigandPdbqt:
    """The result of converting one prepared ligand conformer to PDBQT bytes.

    A ``written`` result carries the exact bytes, their SHA-256, the REMARK facts and the
    atom counts (``sdf_atoms``, ``sdf_heavy_atoms``, ``pdbqt_atoms``, ``pdbqt_heavy_atoms``,
    ``pdbqt_polar_hydrogens``, ``pdbqt_nonpolar_hydrogens`` and ``merged_hydrogens``, the
    SDF hydrogens that are not PDBQT atoms; which hydrogen classes are among them follows
    the protocol's ``merge_these_atom_types``). The ``h_parent`` REMARK facts hold exactly
    one pair per retained hydrogen, so their number equals ``pdbqt_polar_hydrogens +
    pdbqt_nonpolar_hydrogens``. A ``blocked`` result carries ``pdbqt``/``sha256`` of ``None``,
    at least one reason code from the atom-mapping record vocabulary, and either ``None`` or
    whatever partial REMARK facts were obtained before the block. ``meeko_settings`` always
    holds the 17 protocol values (14 settings plus the writer constants) the generation is
    bound by. ``protocol_id``, ``ligand_state_id``, ``conformer_id`` and ``sdf_sha256`` bind
    either outcome to the exact preparation and recorded SD-file bytes it was generated from.
    """

    status: str
    pdbqt: bytes | None
    sha256: str | None
    remarks: dict[str, Any] | None
    atom_counts: dict[str, int] | None
    torsdof: int | None
    atom_types: tuple[str, ...] | None
    meeko_settings: dict[str, Any]
    meeko_version: str
    reason_codes: tuple[str, ...]
    notes: tuple[str, ...]
    protocol_id: str = ""
    ligand_state_id: str = ""
    conformer_id: str = ""
    sdf_sha256: str = ""


class _RunOutcome(NamedTuple):
    """One Meeko prepare/write run: text and facts, or a block with the record vocabulary."""

    text: str | None
    remarks: dict[str, Any] | None
    reason_codes: tuple[str, ...]
    notes: tuple[str, ...]
    atom_types: tuple[str, ...]
    torsdof: int | None


class _InvalidStructure(Exception):
    """One line of the Meeko text violates the structural contract; the note names the line."""

    def __init__(self, note: str) -> None:
        super().__init__(note)
        self.note = note


# --- input validation before Meeko is called -------------------------------------------------
def _validate_rigidify_settings(meeko_input: Mapping[str, Any]) -> None:
    """Refuse rigidify SMARTS that do not parse or index pairs outside the SMARTS match."""
    smarts_list = meeko_input["rigidify_bonds_smarts"]
    index_pairs = meeko_input["rigidify_bonds_indices"]
    for entry, (smarts, pairs) in enumerate(zip(smarts_list, index_pairs, strict=True)):
        try:
            atom_count = chem.smarts_atom_count(smarts)
        except chem.StructureError as exc:
            raise InputError(
                "preparation.meeko.rigidify_bonds_smarts cannot be used for PDBQT generation",
                details=[
                    f"preparation.meeko.rigidify_bonds_smarts.{entry}: the SMARTS pattern "
                    f"{smarts!r} is not usable: {exc}"
                ],
            ) from exc
        for position, index in enumerate(pairs):
            if not 0 <= index < atom_count:
                raise InputError(
                    "preparation.meeko.rigidify_bonds_indices cannot be used for "
                    "PDBQT generation",
                    details=[
                        f"preparation.meeko.rigidify_bonds_indices.{entry}.{position}: index "
                        f"{index!r} is outside the match of rigidify_bonds_smarts.{entry} "
                        f"({smarts!r}), which has {atom_count} atom(s)"
                    ],
                )


def _validate_molecule_preconditions(molecule: Any) -> None:
    """Check Meeko's documented input requirements before calling it."""
    problems: list[str] = []
    conformer_count = molecule.GetNumConformers()
    if conformer_count != 1:
        problems.append(
            f"molecule: Meeko requires exactly one conformer; the molecule has "
            f"{conformer_count}"
        )
    implicit = [atom.GetIdx() for atom in molecule.GetAtoms() if atom.GetNumImplicitHs() > 0]
    if implicit:
        problems.append(
            "molecule: Meeko requires explicit hydrogens; implicit hydrogen(s) on atom "
            "index(es) " + ", ".join(str(index) for index in implicit)
        )
    try:
        fragments = chem.describe_smiles(chem.canonical_smiles(molecule)).fragment_count
    except chem.StructureError as exc:
        problems.append(f"molecule: the toolkit can no longer describe it: {exc}")
    else:
        if fragments != 1:
            problems.append(
                f"molecule: Meeko requires one fragment; the molecule has {fragments}"
            )
    if conformer_count == 1:
        conformer = molecule.GetConformer()
        for index in range(molecule.GetNumAtoms()):
            point = conformer.GetAtomPosition(index)
            for axis, value in (("x", point.x), ("y", point.y), ("z", point.z)):
                if not math.isfinite(value):
                    problems.append(f"molecule: atom {index} coordinate {axis} is not finite")
                elif abs(value) > PDBQT_COORDINATE_ABS_LIMIT:
                    problems.append(
                        f"molecule: atom {index} coordinate {axis} {value!r} is outside the "
                        f"PDBQT fixed-width column range +/-{PDBQT_COORDINATE_ABS_LIMIT}"
                    )
    if problems:
        raise InputError(
            "the prepared molecule does not meet Meeko's input requirements",
            details=sorted(dict.fromkeys(problems)),
        )


# --- Meeko invocation and output checks ------------------------------------------------------
def _pseudo_atom_counts(setup: Any) -> dict[str, int]:
    """Count non-ignored setup atoms that are pseudo atoms or carry an excluded type."""
    counts: dict[str, int] = {}
    for atom in setup.atoms:
        if bool(getattr(atom, "is_ignore", False)):
            continue
        atom_type = str(getattr(atom, "atom_type", ""))
        if (
            bool(getattr(atom, "is_pseudo_atom", False))
            or atom_type.startswith(PSEUDO_ATOM_TYPE_PREFIXES)
            or atom_type in PSEUDO_ATOM_TYPES
        ):
            counts[atom_type] = counts.get(atom_type, 0) + 1
    return counts


def _parse_atom_line(line: str, position: int, number: int) -> tuple[int, str]:
    """Parse one ATOM line by the exact PDBQT column positions and self-consistency formats."""
    if len(line) != _LINE_LENGTH:
        raise _InvalidStructure(
            f"line {number}: ATOM line has {len(line)} columns, expected {_LINE_LENGTH}"
        )
    for column in _ATOM_FIXED_BLANK_COLUMNS:
        if line[column - 1] != " ":
            raise _InvalidStructure(
                f"line {number}: ATOM fixed blank column {column} contains "
                f"{line[column - 1]!r}, expected a space"
            )
    serial_text = line[6:11]
    try:
        serial = int(serial_text)
    except ValueError:
        raise _InvalidStructure(
            f"line {number}: ATOM serial column {serial_text!r} is not an integer"
        ) from None
    if format(serial, "5d") != serial_text:
        raise _InvalidStructure(
            f"line {number}: ATOM serial column {serial_text!r} does not reproduce from "
            f"{serial} with the format '5d' (column overflow)"
        )
    if serial != position:
        raise _InvalidStructure(
            f"line {number}: ATOM serial {serial} is not the 1-based atom position {position}"
        )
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
            raise _InvalidStructure(
                f"line {number}: ATOM {name} column {text!r} is not a number"
            ) from None
        if not math.isfinite(value):
            raise _InvalidStructure(
                f"line {number}: ATOM {name} column {text!r} is not finite"
            )
        if format(value, spec) != text:
            raise _InvalidStructure(
                f"line {number}: ATOM {name} column {text!r} does not reproduce from "
                f"{value!r} with the format '{spec}' (column overflow)"
            )
    raw_type = line[77:79]
    atom_type = raw_type.strip()
    if not atom_type:
        raise _InvalidStructure(f"line {number}: ATOM type column {raw_type!r} is empty")
    if format(atom_type, "<2s") != raw_type or any(
        character.isspace() for character in atom_type
    ):
        raise _InvalidStructure(
            f"line {number}: ATOM type column {raw_type!r} is not the left-justified "
            f"atom type {atom_type!r} without whitespace"
        )
    return serial, atom_type


def _parse_structure(
    text: str, *, macrocycle: tuple[str, int] | None
) -> tuple[tuple[tuple[int, str], ...], int]:
    """Validate the structure; return ((serial, type), ...) per ATOM line and the torsdof.

    Records are matched exactly, not by prefix: ``ROOT``/``ENDROOT`` whole-line,
    ``BRANCH``/``ENDBRANCH`` in Meeko's ``%3d %3d`` spacing, ``ATOM`` by fixed columns,
    ``TORSDOF <integer>`` only as the last line and ``REMARK`` only before the structure.
    The torsion tree must be intact: the root carries at least one ATOM, each branch opens
    onto the next atom serial with that ATOM following immediately, its parent belongs to
    the immediately enclosing rigid group, and it closes as the innermost open branch; no
    branch is open at TORSDOF, and the TORSDOF number equals the number of BRANCH lines
    unless the setup supplies the original macrocycle torsions and matching score.
    """
    if not text.isascii():
        raise _InvalidStructure("the PDBQT text is not ASCII (not UTF-8 text)")
    if "\r" in text:
        raise _InvalidStructure("the PDBQT text contains a carriage return")
    for number, line in enumerate(text.split("\n"), start=1):
        for column, character in enumerate(line, start=1):
            codepoint = ord(character)
            if codepoint < 0x20 or codepoint == 0x7F:
                raise _InvalidStructure(
                    f"line {number}: control character U+{codepoint:04X} at column "
                    f"{column} is not allowed"
                )
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if not lines:
        raise _InvalidStructure("the PDBQT text has no lines")
    atoms: list[tuple[int, str]] = []
    open_branches: list[tuple[int, int]] = []
    rigid_groups: list[set[int]] = []
    branch_count = 0
    flexibility_score_seen = False
    structure_started = False
    seen_root = False
    seen_endroot = False
    expected_branch_atom: int | None = None
    torsdof: int | None = None
    for number, line in enumerate(lines, start=1):
        if number == len(lines):
            match = _TORSDOF_TEXT.fullmatch(line)
            if match is None:
                raise _InvalidStructure(
                    f"line {number}: the last line {line!r} is not the required final "
                    "'TORSDOF <integer>' line"
                )
            if open_branches:
                raise _InvalidStructure(
                    f"line {number}: TORSDOF appears while BRANCH {open_branches[-1][0]} "
                    f"{open_branches[-1][1]} is still open"
                )
            torsdof = int(match.group(1))
            break
        if line.startswith("REMARK "):
            if structure_started:
                raise _InvalidStructure(
                    f"line {number}: REMARK appears after the structure records began"
                )
            if line.startswith(_FLEXIBILITY_SCORE_PREFIX):
                if macrocycle is None or line != macrocycle[0] or flexibility_score_seen:
                    raise _InvalidStructure(
                        f"line {number}: unexpected, inconsistent or duplicate Flexibility Score"
                    )
                flexibility_score_seen = True
            continue
        if not line:
            raise _InvalidStructure(
                f"line {number}: empty line is not an allowed PDBQT record"
            )
        structure_started = True
        if expected_branch_atom is not None:
            if not line.startswith("ATOM "):
                raise _InvalidStructure(
                    f"line {number}: record {line[:6]!r} is not the first ATOM line with "
                    f"serial {expected_branch_atom} that BRANCH {open_branches[-1][0]} "
                    f"{open_branches[-1][1]} requires"
                )
            atom = _parse_atom_line(line, len(atoms) + 1, number)
            atoms.append(atom)
            rigid_groups[-1].add(atom[0])
            expected_branch_atom = None
            continue
        if not seen_root:
            if line != "ROOT":
                raise _InvalidStructure(
                    f"line {number}: the first structure record {line[:6]!r} is not 'ROOT'"
                )
            seen_root = True
            rigid_groups.append(set())
            continue
        if not seen_endroot:
            if line.startswith("ATOM "):
                atom = _parse_atom_line(line, len(atoms) + 1, number)
                atoms.append(atom)
                rigid_groups[-1].add(atom[0])
            elif line == "ENDROOT":
                if not atoms:
                    raise _InvalidStructure(
                        f"line {number}: ENDROOT appears before any root ATOM line"
                    )
                seen_endroot = True
            else:
                raise _InvalidStructure(
                    f"line {number}: record {line[:6]!r} is not allowed between ROOT and "
                    "ENDROOT"
                )
            continue
        if line.startswith("ATOM "):
            if not open_branches:
                raise _InvalidStructure(
                    f"line {number}: ATOM line appears outside the root and outside any "
                    "open branch"
                )
            atom = _parse_atom_line(line, len(atoms) + 1, number)
            atoms.append(atom)
            rigid_groups[-1].add(atom[0])
            continue
        if line.startswith(("BRANCH ", "ENDBRANCH ")):
            closing = line.startswith("ENDBRANCH ")
            match = (_ENDBRANCH_TEXT if closing else _BRANCH_TEXT).fullmatch(line)
            if match is None:
                raise _InvalidStructure(
                    f"line {number}: {'ENDBRANCH' if closing else 'BRANCH'} line {line!r} "
                    "does not follow Meeko's 'BRANCH %3d %3d' spacing"
                )
            first, second = int(match.group(1)), int(match.group(2))
            if closing:
                if not open_branches:
                    raise _InvalidStructure(
                        f"line {number}: ENDBRANCH {first} {second} closes no open branch"
                    )
                if (first, second) != open_branches[-1]:
                    raise _InvalidStructure(
                        f"line {number}: ENDBRANCH {first} {second} does not match the "
                        f"innermost open BRANCH {open_branches[-1][0]} {open_branches[-1][1]}"
                    )
                open_branches.pop()
                rigid_groups.pop()
            else:
                if second != len(atoms) + 1:
                    raise _InvalidStructure(
                        f"line {number}: BRANCH {first} {second} names serial {second} as "
                        f"its first atom, but the next atom position is {len(atoms) + 1}"
                    )
                if not 1 <= first <= len(atoms):
                    raise _InvalidStructure(
                        f"line {number}: BRANCH parent serial {first} is outside the "
                        f"{len(atoms)} atom(s) written so far"
                    )
                if first not in rigid_groups[-1]:
                    raise _InvalidStructure(
                        f"line {number}: BRANCH parent serial {first} is not in the "
                        "immediate parent rigid group"
                    )
                open_branches.append((first, second))
                rigid_groups.append(set())
                branch_count += 1
                expected_branch_atom = second
            continue
        if line.startswith("TORSDOF"):
            raise _InvalidStructure(
                f"line {number}: TORSDOF appears before the last line"
            )
        raise _InvalidStructure(
            f"line {number}: record {line[:6]!r} is not an allowed PDBQT record type"
        )
    if not seen_root:
        raise _InvalidStructure(f"line {len(lines)}: the text ends without a ROOT record")
    if not seen_endroot:
        raise _InvalidStructure(
            f"line {len(lines)}: TORSDOF appears before ENDROOT closes the root"
        )
    if macrocycle is not None:
        if not flexibility_score_seen:
            raise _InvalidStructure(f"line {len(lines)}: missing Flexibility Score before ROOT")
        if torsdof != macrocycle[1]:
            raise _InvalidStructure(
                f"line {len(lines)}: TORSDOF {torsdof} differs from torsions_org {macrocycle[1]}"
            )
    elif torsdof != branch_count:
        raise _InvalidStructure(
            f"line {len(lines)}: TORSDOF {torsdof} does not equal the number of BRANCH "
            f"lines ({branch_count})"
        )
    return tuple(atoms), int(torsdof)


def _integer_pairs(
    tokens: Sequence[str],
    label: str,
    problems: list[str],
) -> list[list[int]] | None:
    """Parse flattened REMARK tokens into integer pairs; note the REMARK when they are not.

    Tokens must carry at most 15 digits (optionally signed), so oversized values are
    reported through the non-pairs problem instead of reaching ``int()``.
    """
    if len(tokens) % 2 != 0 or any(_INTEGER_TEXT.fullmatch(token) is None for token in tokens):
        problems.append(f"REMARK {label}: lines must carry only integer pairs")
        return None
    values = [int(token) for token in tokens]
    return [values[index : index + 2] for index in range(0, len(values), 2)]


def _validate_remarks(
    lines: Sequence[str],
    *,
    atom_count: int,
    hydrogen_serials: Sequence[int],
    molecule_atom_count: int,
) -> tuple[dict[str, Any], list[str]]:
    """Check the REMARK records Meeko must carry for the later reversible atom mapping.

    Returns the REMARK facts (complete when there are no problems) and the problems, each
    naming the REMARK and what is wrong. Meeko wraps long records over several lines with
    the same prefix, so tokens are accumulated per prefix. Pair records require the complete
    keyword followed by a space or the end of the line (empty ``H PARENT`` is valid); damaged
    keywords are reported rather than skipped. ``REMARK SMILES`` must parse and its atom
    count bounds the ``REMARK SMILES IDX`` indices; ``REMARK SMILES IDX`` and ``REMARK H
    PARENT`` must partition the PDBQT atoms into SMILES atoms and retained hydrogens (of any
    atom type).
    """
    problems: list[str] = []
    smiles_values: list[str] = []
    idx_tokens: list[str] = []
    index_map_tokens: list[str] = []
    h_parent_tokens: list[str] = []
    seen_pair_remarks: set[str] = set()
    for number, line in enumerate(lines, start=1):
        matched_pair_remark = False
        for remark, prefix, tokens in (
            ("SMILES IDX", _SMILES_IDX_PREFIX, idx_tokens),
            ("INDEX MAP", _INDEX_MAP_PREFIX, index_map_tokens),
            ("H PARENT", _H_PARENT_PREFIX, h_parent_tokens),
        ):
            keyword = prefix.removesuffix(" ")
            if line == keyword or line.startswith(prefix):
                tokens.extend(line[len(keyword) :].split())
                seen_pair_remarks.add(remark)
                matched_pair_remark = True
                break
            if line.startswith(keyword):
                problems.append(
                    f"REMARK {remark}: line {number} has a damaged keyword; {keyword!r} "
                    "must be followed by a space or end the line"
                )
                matched_pair_remark = True
                break
        if matched_pair_remark:
            continue
        if line.startswith(_SMILES_PREFIX):
            smiles_values.append(line[len(_SMILES_PREFIX) :])

    idx_pairs = _integer_pairs(idx_tokens, "SMILES IDX", problems)
    index_map_pairs = _integer_pairs(index_map_tokens, "INDEX MAP", problems)
    h_parent_pairs = _integer_pairs(h_parent_tokens, "H PARENT", problems)
    idx_serials = [pair[1] for pair in idx_pairs] if idx_pairs is not None else []
    h_parent_serials = [pair[1] for pair in h_parent_pairs] if h_parent_pairs is not None else []
    facts: dict[str, Any] = {
        "smiles": smiles_values[0] if len(smiles_values) == 1 else None,
        "smiles_idx": [list(pair) for pair in idx_pairs] if idx_pairs is not None else [],
        "index_map": [list(pair) for pair in index_map_pairs]
        if index_map_pairs is not None
        else [],
        "h_parent": [list(pair) for pair in h_parent_pairs]
        if h_parent_pairs is not None
        else [],
        "smiles_present": bool(smiles_values),
        "smiles_idx_present": "SMILES IDX" in seen_pair_remarks,
        "index_map_present": "INDEX MAP" in seen_pair_remarks,
        "h_parent_present": len(h_parent_serials) > 0,
    }

    present = {
        "SMILES": facts["smiles_present"],
        "SMILES IDX": facts["smiles_idx_present"],
        "INDEX MAP": facts["index_map_present"],
    }
    for remark in REQUIRED_REMARKS:
        if not present[remark]:
            problems.append(f"REMARK {remark}: missing")
    # R1: exactly one non-empty SMILES value that the toolkit itself can parse.
    smiles_atom_count: int | None = None
    if len(smiles_values) == 1 and smiles_values[0].strip():
        try:
            smiles_atom_count = chem.smiles_atom_count(smiles_values[0].strip())
        except chem.StructureError as exc:
            problems.append(
                f"REMARK SMILES: the value is not a SMILES the toolkit can parse: {exc}"
            )
    if len(smiles_values) > 1 or (len(smiles_values) == 1 and not smiles_values[0].strip()):
        problems.append(
            f"REMARK SMILES: must appear exactly once with a non-empty value; "
            f"found {len(smiles_values)} line(s)"
        )
    # R2: every SMILES atom appears exactly once; the serials name real PDBQT atoms once.
    if idx_pairs is not None:
        if not idx_pairs:
            problems.append("REMARK SMILES IDX: carries no atom pair")
        firsts = [pair[0] for pair in idx_pairs]
        duplicates = sorted({i for i in firsts if firsts.count(i) > 1})
        if duplicates:
            problems.append(f"REMARK SMILES IDX: duplicate SMILES atom index(es) {duplicates}")
        below_one = sorted({i for i in firsts if i < 1})
        if below_one:
            problems.append(f"REMARK SMILES IDX: SMILES atom index(es) {below_one} below 1")
        if smiles_atom_count is not None and sorted(set(firsts)) != list(
            range(1, smiles_atom_count + 1)
        ):
            problems.append(
                f"REMARK SMILES IDX: SMILES atom index(es) must be exactly "
                f"1..{smiles_atom_count} each once; found {sorted(set(firsts))}"
            )
        duplicates = sorted({s for s in idx_serials if idx_serials.count(s) > 1})
        if duplicates:
            problems.append(
                f"REMARK SMILES IDX: duplicate PDBQT serial(s) {duplicates}"
            )
        outside = sorted({s for s in idx_serials if not 1 <= s <= atom_count})
        if outside:
            problems.append(
                f"REMARK SMILES IDX: PDBQT serial(s) {outside} outside 1..{atom_count}"
            )
    # R3: INDEX MAP covers every PDBQT atom once; input indices stay inside the molecule.
    if index_map_pairs is not None:
        serials = [pair[1] for pair in index_map_pairs]
        if sorted(serials) != list(range(1, atom_count + 1)):
            problems.append(
                f"REMARK INDEX MAP: PDBQT serials must be exactly 1..{atom_count} "
                "each once"
            )
        inputs = [pair[0] for pair in index_map_pairs]
        duplicates = sorted({i for i in inputs if inputs.count(i) > 1})
        if duplicates:
            problems.append(f"REMARK INDEX MAP: duplicate input atom index(es) {duplicates}")
        outside = sorted({i for i in inputs if not 1 <= i <= molecule_atom_count})
        if outside:
            problems.append(
                f"REMARK INDEX MAP: input atom index(es) {outside} outside "
                f"1..{molecule_atom_count}"
            )
    # R4: SMILES IDX atoms and H PARENT children partition the PDBQT atoms; every child is
    # a retained hydrogen of any atom type and every parent is a SMILES IDX atom.
    if h_parent_pairs is not None and idx_pairs is not None:
        expected_children = sorted(set(range(1, atom_count + 1)) - set(idx_serials))
        if sorted(h_parent_serials) != expected_children:
            problems.append(
                f"REMARK H PARENT: the child serials must partition the PDBQT atoms with "
                f"REMARK SMILES IDX (expected {expected_children}); found "
                f"{sorted(h_parent_serials)}"
            )
    hydrogen_set = set(hydrogen_serials)
    if h_parent_pairs is not None:
        not_hydrogen = sorted({s for s in h_parent_serials if s not in hydrogen_set})
        if not_hydrogen:
            problems.append(
                f"REMARK H PARENT: child serial(s) {not_hydrogen} are not hydrogen-typed "
                "PDBQT atom(s)"
            )
    if h_parent_pairs is not None and sorted(h_parent_serials) != sorted(hydrogen_serials):
        problems.append(
            f"REMARK H PARENT: must carry exactly one pair per retained hydrogen "
            f"(hydrogen-typed PDBQT serials {sorted(hydrogen_serials)}); found "
            f"{sorted(h_parent_serials)}"
        )
    if h_parent_pairs is not None and idx_pairs is not None:
        idx_firsts = {pair[0] for pair in idx_pairs}
        unknown_parents = sorted(
            {pair[0] for pair in h_parent_pairs if pair[0] not in idx_firsts}
        )
        if unknown_parents:
            problems.append(
                f"REMARK H PARENT: parent index(es) {unknown_parents} are not REMARK "
                "SMILES IDX atom index(es)"
            )
    return facts, problems


def _run_meeko_once(
    meeko_module: Any,
    molecule: Any,
    settings: Mapping[str, Any],
    *,
    molecule_atom_count: int,
    check_remarks: bool,
) -> _RunOutcome:
    """Prepare the molecule copy, write the text and validate it; never raise for tool output."""
    working = copy.deepcopy(molecule)
    with (
        contextlib.redirect_stdout(io.StringIO()),
        contextlib.redirect_stderr(io.StringIO()),
        chem.quiet_toolkit(),
    ):
        try:
            preparation = meeko_module.MoleculePreparation(**copy.deepcopy(dict(settings)))
            setups = preparation.prepare(working)
        except Exception as exc:
            return _RunOutcome(
                None,
                None,
                ("preparation_failed",),
                (
                    f"Meeko MoleculePreparation.prepare raised {type(exc).__name__}: {exc}",
                ),
                (),
                None,
            )
        if not setups:
            return _RunOutcome(
                None,
                None,
                ("preparation_failed",),
                ("Meeko MoleculePreparation.prepare returned no molecule setup",),
                (),
                None,
            )
        if len(setups) > 1:
            return _RunOutcome(
                None,
                None,
                ("multiple_molecule_setups",),
                (
                    f"Meeko MoleculePreparation.prepare returned {len(setups)} molecule "
                    "setups; this version writes one ligand from exactly one setup",
                ),
                (),
                None,
            )
        flagged = _pseudo_atom_counts(setups[0])
        if flagged:
            listing = ", ".join(f"{name} x{count}" for name, count in sorted(flagged.items()))
            return _RunOutcome(
                None,
                None,
                ("unsupported_pseudoatom",),
                (
                    f"unsupported pseudo atom type(s) {listing} "
                    f"({sum(flagged.values())} atom(s)); macrocycle glue atoms and waters "
                    "are outside this version's structural scope",
                ),
                (),
                None,
            )
        try:
            # Capture the original count before the writer can mutate the setup.
            model = setups[0].flexibility_model
            macrocycle = None
            if "torsions_org" in model:
                count, score = model["torsions_org"], model["score"]
                if type(count) is not int or count < 0 or not math.isfinite(score):
                    raise ValueError("invalid Meeko macrocycle torsion count or score")
                macrocycle = (f"{_FLEXIBILITY_SCORE_PREFIX}: {score:8.3f}", count)
            text, ok, error = meeko_module.PDBQTWriterLegacy.write_string(
                setups[0], **WRITER_CONSTANTS
            )
        except Exception as exc:
            return _RunOutcome(
                None,
                None,
                ("preparation_failed",),
                (
                    f"Meeko PDBQTWriterLegacy.write_string raised "
                    f"{type(exc).__name__}: {exc}",
                ),
                (),
                None,
            )
    if not ok or not isinstance(text, str) or not text:
        if error:
            detail = str(error)
        elif not isinstance(text, str) or not text:
            detail = "the written text is empty or not text"
        else:
            detail = "the writer reported failure without an error message"
        return _RunOutcome(
            None,
            None,
            ("preparation_failed",),
            (f"Meeko PDBQTWriterLegacy.write_string failed: {detail}",),
            (),
            None,
        )
    try:
        atoms, torsdof = _parse_structure(text, macrocycle=macrocycle)
    except _InvalidStructure as exc:
        return _RunOutcome(
            None,
            None,
            ("preparation_failed",),
            (f"the Meeko text is structurally invalid: {exc.note}",),
            (),
            None,
        )
    remarks: dict[str, Any] | None = None
    if check_remarks:
        hydrogen_serials = [
            serial for serial, atom_type in atoms if atom_type.startswith(_HYDROGEN_TYPE_PREFIX)
        ]
        facts, problems = _validate_remarks(
            text.split("\n"),
            atom_count=len(atoms),
            hydrogen_serials=hydrogen_serials,
            molecule_atom_count=molecule_atom_count,
        )
        if problems:
            return _RunOutcome(
                None,
                facts,
                ("missing_pdbqt_remark",),
                tuple(sorted(set(problems))),
                (),
                None,
            )
        remarks = facts
    atom_types = tuple(atom_type for _, atom_type in atoms)
    return _RunOutcome(text, remarks, (), (), atom_types, torsdof)


# --- the entry point -------------------------------------------------------------------------
def write_ligand_pdbqt(
    protocol: Any,
    preparation: LigandPreparation,
    *,
    repeat: int = 1,
) -> LigandPdbqt:
    """Convert one prepared ligand conformer into PDBQT bytes; nothing is written to disk.

    The preparation must come from :func:`rnp.docking.ligand.prepare_conformer` under exactly
    this protocol: its record must still match the digest taken when it was returned and be
    internally consistent, and the recorded SD-file bytes must hash to the recorded digest
    and reproduce the in-memory molecule. The molecule handed to Meeko is the one read back
    from the recorded SD-file bytes, so identical recorded evidence always gives identical
    PDBQT bytes: an in-memory molecule edit that leaves the recorded SD file unchanged
    cannot change the PDBQT, and an edit that does change it is refused. Environment
    problems (Meeko missing, or a Meeko or RDKit version that differs from ``tool_versions``),
    input problems and recorded evidence that does not round-trip through the toolkit raise
    :class:`InputError` and are never turned into blocked results; only Meeko tool failures
    produce ``blocked`` results with the atom-mapping record vocabulary. With ``repeat=2``
    the generation runs twice and must give identical bytes. Options the protocol does not
    list keep the locked Meeko 0.9.0 defaults.
    """
    protocol_id_value = validate_protocol(protocol)
    record = getattr(preparation, "record", None)
    if not isinstance(record, Mapping):
        raise InputError(
            "ligand preparation carries no record to bind against",
            details=[
                "ligand_preparation.record: expected a mapping, got "
                f"{type(record).__name__}"
            ],
        )
    # Binding: the record must be the one the preparation was returned with.
    snapshot = getattr(preparation, "record_snapshot_sha256", None)
    digest = record_snapshot_sha256(record)
    if not isinstance(snapshot, str) or snapshot != digest:
        raise InputError(
            "the ligand preparation record was changed after it was prepared (or the "
            "preparation was not produced by prepare_conformer)",
            details=[
                "ligand_preparation.record: the digest recorded with the preparation is "
                f"{snapshot!r}, but the record now hashes to {digest!r}"
            ],
        )
    problems = preparation_record_problems(protocol, record)
    if problems:
        raise InputError("ligand preparation record is not consistent", details=problems)
    if record.get("protocol_id") != protocol_id_value:
        raise InputError(
            "ligand preparation was recorded under a different protocol",
            details=[
                f"ligand_preparation.record.protocol_id: {record.get('protocol_id')!r}",
                f"protocol: this protocol derives {protocol_id_value!r}",
                "the PDBQT must come from a conformer prepared under this protocol",
            ],
        )
    if record.get("status") != "prepared":
        raise InputError(
            f"ligand preparation record status is {record.get('status')!r}; "
            "a PDBQT can only be generated for a prepared conformer",
            details=[
                "ligand_preparation.record.status: a blocked ligand has no conformer to "
                "convert"
            ],
        )
    outputs = record.get("outputs")
    sdf_output = outputs.get("ligand_sdf") if isinstance(outputs, Mapping) else None
    if not isinstance(sdf_output, Mapping) or not isinstance(sdf_output.get("sha256"), str):
        raise InputError(
            "ligand preparation record has no ligand_sdf output to bind against",
            details=["ligand_preparation.record.outputs.ligand_sdf: must be a file reference"],
        )
    if isinstance(repeat, bool) or not isinstance(repeat, int) or repeat not in (1, 2):
        raise ValueError("repeat must be 1 or 2")
    molecule = preparation.molecule
    if molecule is None:
        raise InputError(
            "ligand preparation carries no molecule",
            details=["ligand_preparation.molecule: required for PDBQT generation"],
        )

    # Binding: the recorded SD-file bytes are the evidence the PDBQT is generated from.
    name = f"{record['ligand_state_id']}_{record['conformer_id']}"
    files = getattr(preparation, "files", None)
    sdf = files.get("ligand_sdf") if isinstance(files, Mapping) else None
    if not isinstance(sdf, bytes):
        raise InputError(
            f"ligand {name}: the preparation carries no recorded ligand_sdf bytes",
            details=[
                "ligand_preparation.files.ligand_sdf: expected the recorded SD-file "
                f"bytes, got {type(sdf).__name__ if sdf is not None else 'nothing'}"
            ],
        )
    recorded_sha256 = sdf_output["sha256"]
    recorded_hash = hashlib.sha256(sdf).hexdigest()
    if recorded_hash != recorded_sha256:
        raise InputError(
            f"ligand {name}: the recorded SD-file bytes do not match the recorded hash",
            details=[
                f"outputs.ligand_sdf.sha256: recorded {recorded_sha256!r}, "
                f"ligand_preparation.files.ligand_sdf hashes to {recorded_hash!r}"
            ],
        )
    # Binding: the molecule must still reproduce the recorded SD file byte for byte.
    try:
        molecule_bytes = chem.sdf_bytes(molecule, name)
    except chem.StructureError as exc:
        raise InputError(
            f"ligand {name}: the prepared molecule can no longer be written as an SD file",
            details=[f"outputs.ligand_sdf.sha256: the toolkit failed: {exc}"],
        ) from exc
    if molecule_bytes != sdf:
        raise InputError(
            f"ligand {name}: the prepared molecule no longer matches its recorded SD file",
            details=[
                f"outputs.ligand_sdf.sha256: recorded {recorded_sha256!r}, the molecule "
                f"now hashes to {hashlib.sha256(molecule_bytes).hexdigest()!r}; it was "
                "changed after preparation"
            ],
        )
    # The PDBQT is generated from the recorded evidence, not the in-memory molecule.
    try:
        evidence = chem.molecule_from_sdf(sdf)
    except chem.StructureError as exc:
        raise InputError(
            f"ligand {name}: the recorded SD file cannot be read back as a molecule",
            details=[f"outputs.ligand_sdf: the toolkit failed: {exc}"],
        ) from exc
    try:
        round_trip = chem.sdf_bytes(evidence, name)
    except chem.StructureError as exc:
        raise InputError(
            f"ligand {name}: the recorded SD file does not round-trip through the "
            "toolkit; the environment is not reproducible",
            details=[
                f"tool_versions.rdkit.version: installed RDKit "
                f"{chem.toolkit_version()!r} cannot re-serialize the molecule it read "
                f"back from the recorded SD file: {exc}"
            ],
        ) from exc
    if round_trip != sdf:
        raise InputError(
            f"ligand {name}: the recorded SD file does not round-trip through the "
            "toolkit; the environment is not reproducible",
            details=[
                "tool_versions.rdkit.version: installed RDKit "
                f"{chem.toolkit_version()!r} re-serializes the molecule read back from "
                "the recorded SD file to different bytes"
            ],
        )

    # Environment: Meeko and RDKit must be importable and match the locked protocol versions.
    try:
        import meeko
    except ImportError as exc:
        raise DockUnavailable() from exc
    try:
        meeko_version = importlib.metadata.version("meeko")
    except importlib.metadata.PackageNotFoundError as exc:
        raise DockUnavailable() from exc
    required_meeko = protocol["tool_versions"]["meeko"]["version"]
    if meeko_version != required_meeko:
        raise InputError(
            f"Meeko version {meeko_version!r} does not match the protocol requirement "
            f"{required_meeko!r}",
            details=[
                f"tool_versions.meeko.version: protocol requires {required_meeko!r}; "
                f"installed Meeko is {meeko_version!r}"
            ],
        )
    installed_rdkit = chem.toolkit_version()
    required_rdkit = protocol["tool_versions"]["rdkit"]["version"]
    if installed_rdkit != required_rdkit:
        raise InputError(
            f"RDKit version {installed_rdkit!r} does not match the protocol requirement "
            f"{required_rdkit!r}",
            details=[
                f"tool_versions.rdkit.version: protocol requires {required_rdkit!r}; "
                f"installed RDKit is {installed_rdkit!r}"
            ],
        )

    meeko_input = protocol["preparation"]["meeko"]
    _validate_rigidify_settings(meeko_input)
    _validate_molecule_preconditions(evidence)
    # Binding: the record must also agree with the evidence molecule's content.
    problems = preparation_record_problems(protocol, record, molecule=evidence)
    if problems:
        raise InputError("ligand preparation record is not consistent", details=problems)

    preparation_settings = {field: meeko_input[field] for field in PREPARATION_FIELDS}
    full_settings: dict[str, Any] = {
        **copy.deepcopy(preparation_settings),
        **dict(WRITER_CONSTANTS),
    }
    sdf_atoms = evidence.GetNumAtoms()
    sdf_heavy_atoms = sum(1 for atom in evidence.GetAtoms() if atom.GetAtomicNum() > 1)

    first = _run_meeko_once(
        meeko,
        evidence,
        preparation_settings,
        molecule_atom_count=sdf_atoms,
        check_remarks=True,
    )
    if first.text is None:
        return LigandPdbqt(
            status="blocked",
            pdbqt=None,
            sha256=None,
            remarks=first.remarks,
            atom_counts=None,
            torsdof=None,
            atom_types=None,
            meeko_settings=full_settings,
            meeko_version=meeko_version,
            reason_codes=first.reason_codes,
            notes=first.notes,
            protocol_id=protocol_id_value,
            ligand_state_id=record["ligand_state_id"],
            conformer_id=record["conformer_id"],
            sdf_sha256=recorded_sha256,
        )
    data = first.text.encode("utf-8")
    if repeat == 2:
        second = _run_meeko_once(
            meeko,
            evidence,
            preparation_settings,
            molecule_atom_count=sdf_atoms,
            check_remarks=False,
        )
        if second.text is None:
            raise InputError(
                f"ligand {name}: the repeated PDBQT generation failed "
                f"({', '.join(second.reason_codes)}); the environment is not reproducible",
                details=[
                    f"ligand_state_id: {record['ligand_state_id']}",
                    f"conformer_id: {record['conformer_id']}",
                    *second.notes,
                ],
            )
        second_data = second.text.encode("utf-8")
        if second_data != data:
            raise InputError(
                f"ligand {name}: generating the PDBQT twice gave different bytes; "
                "the environment is not reproducible",
                details=[
                    f"ligand_state_id: {record['ligand_state_id']}",
                    f"conformer_id: {record['conformer_id']}",
                    f"first_sha256: {hashlib.sha256(data).hexdigest()}",
                    f"second_sha256: {hashlib.sha256(second_data).hexdigest()}",
                ],
            )
    atom_types = first.atom_types
    counts = {
        "sdf_atoms": sdf_atoms,
        "sdf_heavy_atoms": sdf_heavy_atoms,
        "pdbqt_atoms": len(atom_types),
        "pdbqt_heavy_atoms": sum(
            1 for atom_type in atom_types if not atom_type.startswith(_HYDROGEN_TYPE_PREFIX)
        ),
        "pdbqt_polar_hydrogens": sum(
            1 for atom_type in atom_types if atom_type.startswith(_POLAR_HYDROGEN_PREFIXES)
        ),
        "pdbqt_nonpolar_hydrogens": sum(
            1
            for atom_type in atom_types
            if atom_type.startswith(_HYDROGEN_TYPE_PREFIX)
            and not atom_type.startswith(_POLAR_HYDROGEN_PREFIXES)
        ),
        "merged_hydrogens": sdf_atoms - len(atom_types),
    }
    return LigandPdbqt(
        status="written",
        pdbqt=data,
        sha256=hashlib.sha256(data).hexdigest(),
        remarks=first.remarks,
        atom_counts=counts,
        torsdof=first.torsdof,
        atom_types=tuple(sorted(set(atom_types))),
        meeko_settings=full_settings,
        meeko_version=meeko_version,
        reason_codes=(),
        notes=(),
        protocol_id=protocol_id_value,
        ligand_state_id=record["ligand_state_id"],
        conformer_id=record["conformer_id"],
        sdf_sha256=recorded_sha256,
    )


# --- setup facts for the atom mapping (M3.3.3) -----------------------------------------------
@dataclass(frozen=True)
class SetupAtomFacts:
    """The Meeko molecule-setup facts for one INPUT atom (0-based, = SDF atom index).

    ``index`` repeats the input atom index (Meeko keeps input order). ``ad4_atom_type`` is
    the setup ``atom_type`` and is kept even for a merged hydrogen, whose own type Meeko
    retains in its setup although the atom is absent from the PDBQT. ``is_merged`` is the
    setup ``is_ignore`` flag. ``parent_index`` is the single graph neighbour of a hydrogen
    (``None`` for a heavy atom). These facts describe the same run that
    :func:`write_ligand_pdbqt` performed, re-derived from the recorded SD-file bytes.
    """

    index: int
    is_hydrogen: bool
    ad4_atom_type: str
    is_merged: bool
    parent_index: int | None
    atomic_num: int


@dataclass(frozen=True)
class SetupFacts:
    """The Meeko setup facts the atom mapping is built from (M3.3.3).

    ``smiles_order`` holds, at position = input atom index, the 1-based index of the atom in
    the SMILES Meeko computes (``get_smiles_and_order``, read before the writer runs) or
    ``None`` for atoms absent from that SMILES (non-isotopic hydrogens; isotopic hydrogens
    are kept by ``Chem.RemoveHs`` and do carry an index). ``atoms`` holds one
    :class:`SetupAtomFacts` per input atom in input order.
    """

    smiles_order: tuple[int | None, ...]
    atoms: tuple[SetupAtomFacts, ...]


def read_setup_facts(protocol: Any, preparation: LigandPreparation) -> SetupFacts:
    """Run Meeko exactly like :func:`write_ligand_pdbqt` and return the per-input-atom facts.

    The molecule handed to Meeko is the one read back from ``preparation.files["ligand_sdf"]``,
    so the facts describe the recorded evidence and not an in-memory object. The protocol is
    validated, the rigidify settings are checked and the molecule preconditions are enforced
    like in the writer; the Meeko/RDKit version checks are not repeated here because the
    caller has just performed them against the same protocol. The setup facts are read before
    any ``write_string`` call, so the writer cannot mutate them. Because a written PDBQT for
    this evidence under this protocol already exists, anything but exactly one successful
    setup means the environment is not reproducible and raises :class:`InputError`.
    """
    validate_protocol(protocol)
    meeko_input = protocol["preparation"]["meeko"]
    _validate_rigidify_settings(meeko_input)
    settings = {field: meeko_input[field] for field in PREPARATION_FIELDS}
    files = getattr(preparation, "files", None)
    sdf = files.get("ligand_sdf") if isinstance(files, Mapping) else None
    if not isinstance(sdf, bytes):
        raise InputError(
            "ligand preparation carries no recorded ligand_sdf bytes to derive setup facts "
            "from",
            details=[
                "ligand_preparation.files.ligand_sdf: expected the recorded SD-file bytes, "
                f"got {type(sdf).__name__ if sdf is not None else 'nothing'}"
            ],
        )
    try:
        evidence = chem.molecule_from_sdf(sdf)
    except chem.StructureError as exc:
        raise InputError(
            "the recorded SD file cannot be read back as a molecule",
            details=[f"ligand_preparation.files.ligand_sdf: the toolkit failed: {exc}"],
        ) from exc
    _validate_molecule_preconditions(evidence)
    try:
        import meeko
    except ImportError as exc:
        raise DockUnavailable() from exc
    molecule_atom_count = evidence.GetNumAtoms()
    with (
        contextlib.redirect_stdout(io.StringIO()),
        contextlib.redirect_stderr(io.StringIO()),
        chem.quiet_toolkit(),
    ):
        try:
            meeko_preparation = meeko.MoleculePreparation(**copy.deepcopy(dict(settings)))
            setups = meeko_preparation.prepare(copy.deepcopy(evidence))
        except Exception as exc:
            raise InputError(
                "reading the Meeko setup facts failed; the environment is not reproducible",
                details=[
                    f"Meeko MoleculePreparation.prepare raised {type(exc).__name__}: {exc}"
                ],
            ) from exc
    if not setups:
        raise InputError(
            "reading the Meeko setup facts failed; the environment is not reproducible",
            details=["Meeko MoleculePreparation.prepare returned no molecule setup"],
        )
    if len(setups) > 1:
        raise InputError(
            "reading the Meeko setup facts failed; the environment is not reproducible",
            details=[
                f"Meeko MoleculePreparation.prepare returned {len(setups)} molecule setups; "
                "exactly one setup is expected for evidence that was already written"
            ],
        )
    setup = setups[0]
    setup_atoms = getattr(setup, "atoms", None)
    if (
        not isinstance(setup_atoms, Sequence)
        or isinstance(setup_atoms, (str, bytes))
        or len(setup_atoms) != molecule_atom_count
    ):
        raise InputError(
            "the Meeko molecule setup does not describe every input atom",
            details=[
                f"setup.atoms: expected one entry per input atom ({molecule_atom_count}), "
                f"got {len(setup_atoms) if setup_atoms is not None else 'nothing'}"
            ],
        )
    try:
        # Read before any write_string call: the writer may mutate the setup.
        _, smiles_index_by_input = setup.get_smiles_and_order()
    except Exception as exc:
        raise InputError(
            "reading the Meeko SMILES order failed; the environment is not reproducible",
            details=[f"setup.get_smiles_and_order raised {type(exc).__name__}: {exc}"],
        ) from exc
    smiles_order = tuple(
        int(smiles_index_by_input[index]) if index in smiles_index_by_input else None
        for index in range(molecule_atom_count)
    )
    atom_facts: list[SetupAtomFacts] = []
    for index, setup_atom in enumerate(setup_atoms):
        if getattr(setup_atom, "index", None) != index:
            raise InputError(
                "the Meeko molecule setup is not in input atom order",
                details=[
                    f"setup.atoms.{index}.index: expected {index}, got "
                    f"{getattr(setup_atom, 'index', None)!r}"
                ],
            )
        atomic_num = int(getattr(setup_atom, "atomic_num", 0))
        if atomic_num != evidence.GetAtomWithIdx(index).GetAtomicNum():
            raise InputError(
                "the Meeko molecule setup disagrees with the recorded evidence",
                details=[
                    f"setup.atoms.{index}.atomic_num: setup {atomic_num}, SDF atom "
                    f"{evidence.GetAtomWithIdx(index).GetAtomicNum()}"
                ],
            )
        is_hydrogen = atomic_num == 1
        neighbours = [int(neighbour) for neighbour in (getattr(setup_atom, "graph", ()) or ())]
        if is_hydrogen:
            if len(neighbours) != 1 or not 0 <= neighbours[0] < molecule_atom_count:
                raise InputError(
                    "the Meeko molecule setup gives a hydrogen without exactly one heavy "
                    "neighbour",
                    details=[
                        f"setup.atoms.{index}.graph: expected one in-range neighbour index, "
                        f"got {neighbours}"
                    ],
                )
            parent_index: int | None = neighbours[0]
        else:
            parent_index = None
        atom_facts.append(
            SetupAtomFacts(
                index=index,
                is_hydrogen=is_hydrogen,
                ad4_atom_type=str(getattr(setup_atom, "atom_type", "")),
                is_merged=bool(getattr(setup_atom, "is_ignore", False)),
                parent_index=parent_index,
                atomic_num=atomic_num,
            )
        )
    return SetupFacts(smiles_order=smiles_order, atoms=tuple(atom_facts))


__all__ = [
    "PDBQT_COORDINATE_ABS_LIMIT",
    "PREPARATION_FIELDS",
    "PSEUDO_ATOM_TYPES",
    "PSEUDO_ATOM_TYPE_PREFIXES",
    "REQUIRED_REMARKS",
    "WRITER_CONSTANTS",
    "DockUnavailable",
    "LigandPdbqt",
    "SetupAtomFacts",
    "SetupFacts",
    "read_setup_facts",
    "write_ligand_pdbqt",
]
