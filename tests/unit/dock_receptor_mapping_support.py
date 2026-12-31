"""Synthetic-only helpers for M3.4.6 receptor atom mapping tests.

The helpers manipulate fixed-width synthetic PDB and PDBQT lines in memory.  They never
write to the frozen fixture directory, never use network resources and import Meeko lazily
only when a caller asks the shared receptor-output support for template data.
"""

from __future__ import annotations

import hashlib
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import Any

import dock_receptor_outputs_support as rx
import dock_residue_support as fx

from rnp.docking._receptor_io import format_pdb_atom_line

__all__ = [
    "append_pdb_atom",
    "encode_pdb",
    "encode_pdbqt",
    "first_hydrogen_serial",
    "pdb_atom_lines",
    "pdbqt_atom_lines",
    "read_atom_site_rows",
    "remove_pdb_atoms",
    "remove_pdbqt_atoms",
    "rename_pdb_atom",
    "rename_template_hydrogen_in_both",
    "resequence_atom_lines",
    "set_pdb_altloc",
    "set_pdb_chain",
    "set_pdb_coordinates",
    "snapshot_tree",
    "swap_ca_coordinates_between_chains",
    "tamper_first_pdbqt_atom_type",
    "unchecked_inputs",
]


def pdb_atom_lines(raw: bytes) -> list[str]:
    """Return synthetic PDB atom lines without the final ``END`` record."""
    lines = raw.decode("ascii").splitlines()
    if not lines or lines[-1] != "END":
        raise ValueError("synthetic PDB fixture must end with END")
    return lines[:-1]


def pdbqt_atom_lines(raw: bytes) -> list[str]:
    """Return synthetic PDBQT atom lines."""
    return raw.decode("ascii").splitlines()


def encode_pdb(lines: Iterable[str]) -> bytes:
    """Encode atom lines as a strict prepared-PDB stream with one final END."""
    return ("\n".join(lines) + "\nEND\n").encode("ascii")


def encode_pdbqt(lines: Iterable[str]) -> bytes:
    """Encode rigid-receptor PDBQT atom lines."""
    values = list(lines)
    return ("\n".join(values) + ("\n" if values else "")).encode("ascii")


def resequence_atom_lines(lines: Iterable[str]) -> list[str]:
    """Rewrite sequential 1-based serials into the fixed serial column."""
    out: list[str] = []
    for serial, line in enumerate(lines, 1):
        out.append(line[:6] + f"{serial:5d}" + line[11:])
    return out


def remove_pdb_atoms(
    raw: bytes, predicate: Callable[[str], bool]
) -> bytes:
    """Remove matching PDB atoms and re-sequence every remaining serial."""
    lines = [line for line in pdb_atom_lines(raw) if not predicate(line)]
    return encode_pdb(resequence_atom_lines(lines))


def remove_pdbqt_atoms(
    raw: bytes, predicate: Callable[[str], bool]
) -> bytes:
    """Remove matching PDBQT atoms and re-sequence every remaining serial."""
    lines = [line for line in pdbqt_atom_lines(raw) if not predicate(line)]
    return encode_pdbqt(resequence_atom_lines(lines))


def append_pdb_atom(
    raw: bytes,
    *,
    atom_name: str,
    resname: str,
    chain: str,
    resnum: int,
    coords: tuple[float, float, float],
    element: str,
) -> bytes:
    """Append one representable fixed-width PDB atom before END."""
    lines = pdb_atom_lines(raw)
    line = format_pdb_atom_line(
        len(lines) + 1,
        atom_name,
        resname,
        chain,
        resnum,
        "",
        coords[0],
        coords[1],
        coords[2],
        element,
    )
    return encode_pdb([*lines, line])


def set_pdb_altloc(raw: bytes, *, position: int, altloc: str) -> bytes:
    """Set the alternate-location column on one 1-based PDB atom row."""
    lines = pdb_atom_lines(raw)
    index = position - 1
    line = lines[index]
    if len(altloc) != 1:
        raise ValueError("synthetic altloc must be one character")
    lines[index] = line[:16] + altloc + line[17:]
    return encode_pdb(lines)


def set_pdb_chain(raw: bytes, *, position: int, chain: str) -> bytes:
    """Set the chain column on one 1-based PDB atom row."""
    lines = pdb_atom_lines(raw)
    index = position - 1
    lines[index] = lines[index][:21] + chain + lines[index][22:]
    return encode_pdb(lines)


def set_pdb_coordinates(
    raw: bytes,
    *,
    position: int,
    coords: tuple[float, float, float],
) -> bytes:
    """Replace one PDB atom's fixed-width coordinates."""
    lines = pdb_atom_lines(raw)
    index = position - 1
    line = lines[index]
    fields = f"{coords[0]:8.3f}{coords[1]:8.3f}{coords[2]:8.3f}"
    lines[index] = line[:30] + fields + line[54:]
    return encode_pdb(lines)


def _atom_name_field(atom_name: str, *, pdbqt: bool) -> str:
    if not pdbqt:
        return f"{atom_name:>4s}"
    two_letter = (
        len(atom_name) >= 2
        and atom_name[0].isalpha()
        and atom_name[1].islower()
    )
    name_field = atom_name if len(atom_name) == 4 or two_letter else " " + atom_name
    return f"{name_field:<4s}"


def rename_pdb_atom(
    raw: bytes,
    *,
    position: int,
    atom_name: str,
) -> bytes:
    """Rename one PDB atom while preserving its fixed-width field."""
    lines = pdb_atom_lines(raw)
    index = position - 1
    lines[index] = (
        lines[index][:12]
        + _atom_name_field(atom_name, pdbqt=False)
        + lines[index][16:]
    )
    return encode_pdb(lines)


def first_hydrogen_serial(
    pdb_bytes: bytes,
    *,
    resname: str = "ALA",
    chain: str = "A",
    resnum: int = 1,
) -> int:
    """Return the serial of the first matching PDB hydrogen atom row."""
    for line in pdb_atom_lines(pdb_bytes):
        if (
            line[17:20].strip() == resname
            and line[21] == chain
            and line[22:26].strip() == str(resnum)
            and line[76:78].strip() == "H"
        ):
            return int(line[6:11].strip())
    raise AssertionError("fixture contains no matching hydrogen row")


def rename_template_hydrogen_in_both(
    pdb_bytes: bytes,
    pdbqt_bytes: bytes,
    *,
    new_name: str = "X1",
) -> tuple[bytes, bytes]:
    """Rename one retained template hydrogen in both output streams."""
    serial = first_hydrogen_serial(pdb_bytes)
    pdb_lines = pdb_atom_lines(pdb_bytes)
    pdbqt_lines = pdbqt_atom_lines(pdbqt_bytes)
    pdb_lines[serial - 1] = (
        pdb_lines[serial - 1][:12]
        + _atom_name_field(new_name, pdbqt=False)
        + pdb_lines[serial - 1][16:]
    )
    pdbqt_lines[serial - 1] = (
        pdbqt_lines[serial - 1][:12]
        + _atom_name_field(new_name, pdbqt=True)
        + pdbqt_lines[serial - 1][16:]
    )
    return encode_pdb(pdb_lines), encode_pdbqt(pdbqt_lines)


def tamper_first_pdbqt_atom_type(raw: bytes, *, atom_type: str = "N") -> bytes:
    """Replace the atom-type columns of the first PDBQT atom row."""
    lines = pdbqt_atom_lines(raw)
    lines[0] = lines[0][:77] + f"{atom_type:<2s}"
    return encode_pdbqt(lines)


def _find_atom_row(
    lines: list[str], *, chain: str, resnum: int, atom_name: str
) -> int:
    for index, line in enumerate(lines):
        if (
            line[21] == chain
            and line[22:26].strip() == str(resnum)
            and line[12:16].strip() == atom_name
        ):
            return index
    raise AssertionError(
        f"fixture contains no {chain}:{resnum} {atom_name} row"
    )


def swap_ca_coordinates_between_chains(
    pdb_bytes: bytes,
    pdbqt_bytes: bytes,
    *,
    left: tuple[str, int] = ("A", 1),
    right: tuple[str, int] = ("B", 11),
) -> tuple[bytes, bytes]:
    """Swap two named atoms' coordinates in both outputs without changing keys."""
    pdb_lines = pdb_atom_lines(pdb_bytes)
    pdbqt_lines = pdbqt_atom_lines(pdbqt_bytes)
    pdb_left = _find_atom_row(
        pdb_lines, chain=left[0], resnum=left[1], atom_name="CA"
    )
    pdb_right = _find_atom_row(
        pdb_lines, chain=right[0], resnum=right[1], atom_name="CA"
    )
    pdbqt_left = _find_atom_row(
        pdbqt_lines, chain=left[0], resnum=left[1], atom_name="CA"
    )
    pdbqt_right = _find_atom_row(
        pdbqt_lines, chain=right[0], resnum=right[1], atom_name="CA"
    )
    for lines, first, second in (
        (pdb_lines, pdb_left, pdb_right),
        (pdbqt_lines, pdbqt_left, pdbqt_right),
    ):
        first_coords = lines[first][30:54]
        second_coords = lines[second][30:54]
        lines[first] = lines[first][:30] + second_coords + lines[first][54:]
        lines[second] = lines[second][:30] + first_coords + lines[second][54:]
    return encode_pdb(pdb_lines), encode_pdbqt(pdbqt_lines)


def read_atom_site_rows(directory: Path) -> list[dict[str, str]]:
    """Read raw ``_atom_site`` rows from the synthetic frozen structure file."""
    lines = fx.structure_path(directory).read_text(encoding="utf-8").splitlines()
    header = next(
        index for index, line in enumerate(lines) if line.startswith("_atom_site.")
    )
    tags: list[str] = []
    cursor = header
    while cursor < len(lines) and lines[cursor].startswith("_atom_site."):
        tags.append(lines[cursor])
        cursor += 1
    rows: list[dict[str, str]] = []
    while cursor < len(lines) and not lines[cursor].startswith("#"):
        values = lines[cursor].split(" ")
        if len(values) != len(tags):
            raise AssertionError(
                f"unexpected synthetic atom_site width on line {cursor + 1}"
            )
        rows.append(dict(zip(tags, values, strict=True)))
        cursor += 1
    return rows


def snapshot_tree(root: Path) -> dict[str, tuple[int, str]]:
    """Return a deterministic size/hash snapshot of every file under ``root``."""
    snapshot: dict[str, tuple[int, str]] = {}
    for path in sorted(root.rglob("*")):
        if path.is_file():
            raw = path.read_bytes()
            snapshot[path.relative_to(root).as_posix()] = (
                len(raw),
                hashlib.sha256(raw).hexdigest(),
            )
    return snapshot


def unchecked_inputs(directory: Path) -> tuple[dict[str, Any], Any, Any]:
    """Recompute upstream candidates without requiring ``decided`` status."""
    document = rx.receptor_bundle_document()
    raw = rx.bundle_bytes(document)
    protocol, template_bytes = rx.bind_template_protocol(
        fx.residue_protocol(), document, raw
    )
    return rx.recomputed_inputs(directory, protocol, fx.rule_bytes(), template_bytes)
