"""Constants, identifiers and request objects of the receptor check (docs/docking.md, section 3).

A receptor is one chain of one PDB entry assessed for one UniProt accession: the facts come
from files frozen by ``rnp acquire`` and are compared offline. Nothing here reads or writes a
file.
"""

from __future__ import annotations

import hashlib
import re
from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any

from ..acquire.endpoints import PDB_ID_REGEX, is_pdb_id
from ..errors import InputError
from ..pairs.model import normalize_accession

RULE_VERSION = "v0.4.0-receptor-check.3"
RESIDUE_MAP_NAME = "residue_map.tsv"
RESIDUE_MAP_COLUMNS = (
    "receptor_id",
    "pair_id",
    "pdb_id",
    "entity_id",
    "label_asym_id",
    "auth_asym_id",
    "seq_id",
    "residue",
    "auth_seq_num",
    "ins_code",
    "observed",
    "uniprot_position",
    "uniprot_residue",
    "relation",
)
RELATIONS = ("match", "substitution", "entity_only")
STATUSES = ("included", "excluded", "needs_review", "not_applicable")
DECLARATION_SOURCES = ("mmcif", "rcsb")

#: Issue codes of the receptor record, a closed vocabulary. ``IDENTITY_CODES`` make a receptor
#: not applicable; every other code is something for a reviewer to weigh.
ISSUE_CODES = (
    "declared_accessions_conflict",
    "declared_alignment_disagrees",
    "declared_mutation_count_disagrees",
    "declared_sequence_disagrees",
    "internal_insertion",
    "isoform_mismatch",
    "isoform_undeclared",
    "no_decision_recorded",
    "numbering_disagrees",
    "site_residue_name_mismatch",
    "site_residue_not_in_chain",
    "site_residue_unobserved",
    "source_organism_disagrees",
    "species_mismatch",
    "substitutions_present",
    "target_mismatch",
    "target_undeclared",
    "terminal_extension",
    "unobserved_declaration_disagrees",
)
IDENTITY_CODES = ("species_mismatch", "target_mismatch")

_TWO_WAY = ("consistent", "mismatch")
_THREE_WAY = ("consistent", "differs", "undeclared")
CHECK_NAMES = (
    "species",
    "target",
    "isoform",
    "source_organism",
    "sequence",
    "alignment",
    "mutation_count",
    "numbering",
    "observation",
    "site",
)
CHECK_VALUES = {
    "species": _TWO_WAY,
    "target": ("declared", "undeclared", "mismatch", "conflict"),
    "isoform": _THREE_WAY,
    "source_organism": _THREE_WAY,
    "sequence": _THREE_WAY,
    "alignment": _THREE_WAY,
    "mutation_count": _THREE_WAY,
    "numbering": _THREE_WAY,
    "observation": _THREE_WAY,
    "site": ("observed", "attention", "not_declared"),
}
#: The one issue code a check value other than ``consistent``/``declared`` stands for.
CHECK_CODES = {
    "species": {"mismatch": "species_mismatch"},
    "target": {
        "undeclared": "target_undeclared",
        "mismatch": "target_mismatch",
        "conflict": "declared_accessions_conflict",
    },
    "isoform": {"differs": "isoform_mismatch", "undeclared": "isoform_undeclared"},
    "source_organism": {"differs": "source_organism_disagrees"},
    "sequence": {"differs": "declared_sequence_disagrees"},
    "alignment": {"differs": "declared_alignment_disagrees"},
    "mutation_count": {"differs": "declared_mutation_count_disagrees"},
    "numbering": {"differs": "numbering_disagrees"},
    "observation": {"differs": "unobserved_declaration_disagrees"},
}
SITE_CODES = {
    "not_in_chain": "site_residue_not_in_chain",
    "unobserved": "site_residue_unobserved",
    "name": "site_residue_name_mismatch",
}

#: Canonical one-letter codes of the twenty residues, as ``pdbx_seq_one_letter_code_can`` uses them.
ONE_LETTER = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}
UNKNOWN_LETTER = "X"

_ID_SEPARATOR = "\x1f"
_PAIR_ID = re.compile(r"PAIR-[0-9a-f]{12}")
_CHAIN = re.compile(r"[A-Za-z0-9]+")
_INS_CODE = re.compile(r"[A-Za-z]?")
_DECLARED_RESIDUE = re.compile(r"[A-Z]{3}")


@dataclass(frozen=True)
class SiteResidue:
    """A residue a researcher declared for the site, by author numbering of the receptor chain."""

    auth_seq_num: int
    ins_code: str = ""
    residue: str = ""


@dataclass(frozen=True)
class ReceptorRequest:
    """One receptor to assess for one pair: a PDB entry, a chain by its author ID, a target."""

    pair_id: str
    pdb_id: str
    target_uniprot: str
    chain: str
    site: tuple[SiteResidue, ...] = ()


@dataclass(frozen=True)
class Assessment:
    """What :func:`rnp.receptors.assess` returns: records, residue-map rows and a summary."""

    records: list[dict[str, Any]]
    residue_map: list[dict[str, str]]
    summary: dict[str, Any]


def receptor_id(*, pdb_id: str, entity_id: str, label_asym_id: str, target_uniprot: str) -> str:
    """``REC-`` plus 12 hex digits over the entry, entity, chain and target (U+001F-joined)."""
    joined = _ID_SEPARATOR.join((pdb_id, entity_id, label_asym_id, target_uniprot))
    return "REC-" + hashlib.sha256(joined.encode("utf-8")).hexdigest()[:12]


def sequence_sha256(sequence: str) -> str:
    """SHA-256 of a one-letter sequence, as ASCII without whitespace."""
    return hashlib.sha256("".join(sequence.split()).encode("ascii")).hexdigest()


def ranges(positions: Iterable[int]) -> list[tuple[int, int]]:
    """Maximal runs of consecutive integers, as (first, last) in increasing order."""
    runs: list[tuple[int, int]] = []
    for position in sorted(set(positions)):
        if runs and position == runs[-1][1] + 1:
            runs[-1] = (runs[-1][0], position)
        else:
            runs.append((position, position))
    return runs


def split_accession(target_uniprot: str) -> tuple[str, str]:
    """The canonical accession and the isoform number ('' for the canonical sequence)."""
    base, _, isoform = target_uniprot.partition("-")
    return base, isoform


def _cell(value: Any) -> str:
    return value.strip() if isinstance(value, str) else ""


def normalize_request(request: ReceptorRequest) -> ReceptorRequest:
    """Validate one request and return it in its canonical form (upper-case identifiers)."""
    where = f"receptor request {request.pair_id!r} {request.pdb_id!r} {request.chain!r}"
    problems: list[str] = []
    pair_id = _cell(request.pair_id)
    if _PAIR_ID.fullmatch(pair_id) is None:
        problems.append(f"pair_id {request.pair_id!r} must match PAIR-[0-9a-f]{{12}}")
    pdb_id = _cell(request.pdb_id).upper()
    if not is_pdb_id(pdb_id):
        problems.append(f"PDB ID {request.pdb_id!r} must match {PDB_ID_REGEX}")
    try:
        target = normalize_accession(_cell(request.target_uniprot))
    except ValueError as error:
        problems.append(f"target_uniprot: {error}")
        target = ""
    if not target and not problems:
        problems.append("target_uniprot is empty")
    chain = _cell(request.chain)
    if _CHAIN.fullmatch(chain) is None:
        problems.append(f"chain {request.chain!r} must be letters or digits")
    site: list[SiteResidue] = []
    seen: set[tuple[int, str]] = set()
    for residue in request.site:
        if isinstance(residue.auth_seq_num, bool) or not isinstance(residue.auth_seq_num, int):
            problems.append(
                f"site residue {residue.auth_seq_num!r}: auth_seq_num must be an integer"
            )
            continue
        label = f"site residue {residue.auth_seq_num}{_cell(residue.ins_code)}"
        ins_code = _cell(residue.ins_code).upper()
        if _INS_CODE.fullmatch(ins_code) is None:
            problems.append(f"{label}: ins_code must be one letter or empty")
            continue
        name = _cell(residue.residue).upper()
        if name and _DECLARED_RESIDUE.fullmatch(name) is None:
            problems.append(f"{label}: residue {residue.residue!r} is not a residue name")
            continue
        if (residue.auth_seq_num, ins_code) in seen:
            problems.append(f"{label} is declared twice")
            continue
        seen.add((residue.auth_seq_num, ins_code))
        site.append(SiteResidue(residue.auth_seq_num, ins_code, name))
    if problems:
        raise InputError(f"invalid {where}", details=problems)
    return ReceptorRequest(pair_id, pdb_id, target, chain, tuple(site))
