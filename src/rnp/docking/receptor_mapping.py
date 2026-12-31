"""Independent receptor atom mapping for M3.4.6 synthetic development.

This module binds a frozen receptor acquisition and its replayed component and residue
decisions to the exact receptor PDB and PDBQT bytes supplied in memory.  It derives one
closed mapping record directly from the frozen structure, the protocol-bound offline
Meeko template bundle and independent strict parses of both output streams; it does not
consume ``ReceptorPreparation.atom_correspondence``.

The mapping independently matches source heavy atoms by residue, element and coordinates.
A unique name can preserve a one-file drift for cross-checking. Remaining
rows must be the exact template-added hydrogens retained by the bound merge policy, and
their owners must resolve to mapped source heavy atoms.  A PDB row and PDBQT row are paired
by serial order.  When one file alone changes an atom name, coordinate or PDBQT atom type,
the record preserves the actual PDB and PDBQT fields where the schema has a slot, allowing
the separate independent cross-check to report the disagreement.  If the correspondence
itself cannot be established, the result is a schema-valid blocked record.

Meeko and RDKit are imported lazily during toolchain checks and template loading. Importing this
module therefore remains safe when the optional ``dock`` dependencies are unavailable.
Nothing is written to disk, no network access occurs, and no binding or validation claim
is made.
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
import re
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..config import validate_document
from ..errors import ConfigError, InputError, describe, safe_text
from ._receptor_io import (
    PdbAtom,
    PdbqtAtom,
    coordinate_distance,
    parse_pdb_atoms,
    parse_rigid_pdbqt_atoms,
)
from .components import (
    _candidate_tree,
    _capped_differences,
    _record_differences,
    replay_component_decisions,
)
from .protocol import validate_protocol
from .receptor_outputs import (
    _OUTPUT_PDB_PATH,
    _OUTPUT_PDBQT_PATH,
    _base_record,
    _Blocked,
    _check_toolchain,
    _collect_input_plan,
    _load_template_bundle,
    _read_atom_rows,
    _structure_block,
)
from .residues import (
    _check_supported_policies,
    _clean_alt,
    _clean_ins,
    _numeric_problems,
    _validate_inputs,
    replay_residue_decisions,
)

#: Closed schema vocabulary of ``dock_receptor_atom_mapping.reason_codes`` in schema order.
RECEPTOR_MAPPING_REASON_CODES: tuple[str, ...] = (
    "altloc_mismatch",
    "atom_count_mismatch",
    "chain_map_not_bijective",
    "excluded_source_atom_present",
    "hydrogen_owner_unresolved",
    "index_not_closed",
    "output_bytes_unreadable",
    "residue_identity_mismatch",
    "source_heavy_atom_unmapped",
    "template_identity_mismatch",
    "mapping_failed",
)

_MAPPING_SCHEMA = "dock_receptor_atom_mapping"
_MAPPING_SNAPSHOT_FIELDS = (
    "chain_map",
    "mappings",
    "source_to_pdb",
    "source_to_pdbqt",
    "pdb_to_source",
    "pdbqt_to_source",
    "pdb_to_pdbqt",
    "hydrogen_accounting",
)
_REASON_INDEX = {
    code: index for index, code in enumerate(RECEPTOR_MAPPING_REASON_CODES)
}
_KEPT_CATEGORIES = ("water", "metal", "cofactor", "other_ligand")
_CHAIN_LABEL = re.compile(r"^[A-Za-z0-9]+\Z")
_ELEMENT_TOKEN = re.compile(r"^[A-Za-z]{1,2}\Z")
_ATOM_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_+'*-]{0,3}\Z")
_ALT_LOCATION = re.compile(r"^[A-Za-z]?\Z")
_PDB_ID = re.compile(r"^[0-9A-Za-z]{4}\Z")
_ACCESSION = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\Z"
)
_ASSEMBLY_ID = re.compile(r"^[^\s](?:[^\t\r\n]*[^\s])?\Z")


@dataclass(frozen=True)
class ReceptorAtomMapping:
    """A schema-valid receptor atom mapping record and its deterministic problems."""

    record: dict[str, Any]
    problems: tuple[str, ...]

    @property
    def status(self) -> str:
        """The record's ``mapped`` or ``blocked`` status."""
        return self.record["status"]


@dataclass(frozen=True)
class _SourceAtom:
    unit_key: str
    row_index: int
    atom_id: str | None
    atom_name: str
    coords: tuple[float, float, float]
    altloc: str
    element: str


@dataclass(frozen=True)
class _SourceCollection:
    by_unit: dict[str, tuple[_SourceAtom, ...]]
    excluded_rows: tuple[
        tuple[int, Mapping[str, Any], tuple[float, float, float]], ...
    ]
    altloc_problems: tuple[str, ...]


@dataclass(frozen=True)
class _TemplateHydrogen:
    atom_name: str
    atom_type: str
    parent_name: str
    merged: bool


@dataclass(frozen=True)
class _TemplateShape:
    meeko_key: str
    heavy_atoms: tuple[tuple[str, str], ...]
    hydrogens: tuple[_TemplateHydrogen, ...]
    retained_by_name: dict[str, _TemplateHydrogen]
    merged_by_name: dict[str, _TemplateHydrogen]


@dataclass(frozen=True)
class _MappedHeavy:
    source_index: int
    source: _SourceAtom
    pdb_index: int
    pdb: PdbAtom
    pdbqt_index: int
    pdbqt: PdbqtAtom


def _clean_problem(problem: Any) -> str:
    try:
        raw = problem if isinstance(problem, str) else str(problem)
    except Exception:
        raw = describe(problem)
    cleaned = " ".join(safe_text(raw).split())
    return cleaned or "unspecified receptor mapping problem"


def _ordered_reasons(reasons: Any) -> list[str]:
    return sorted(
        set(reasons),
        key=lambda code: (_REASON_INDEX.get(code, len(_REASON_INDEX)), code),
    )


def _plain_json_tree(value: Any) -> Any:
    if isinstance(value, Mapping):
        return {key: _plain_json_tree(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain_json_tree(item) for item in value]
    return value


def mapping_snapshot_sha256(payload: Mapping[str, Any]) -> str:
    """Return the SHA-256 of the canonical UTF-8 JSON mapping snapshot.

    The snapshot is the eight-field object named by the mapping schema:
    ``chain_map``, ``mappings``, ``source_to_pdb``, ``source_to_pdbqt``,
    ``pdb_to_source``, ``pdbqt_to_source``, ``pdb_to_pdbqt`` and
    ``hydrogen_accounting``.  JSON is rendered with sorted keys, comma/colon
    separators and UTF-8 encoding (``ensure_ascii=False``).
    """
    if not isinstance(payload, Mapping):
        raise TypeError(
            "mapping payload must be a mapping, "
            f"got {type(payload).__name__}"
        )
    missing = [field for field in _MAPPING_SNAPSHOT_FIELDS if field not in payload]
    if missing:
        raise ValueError(
            "mapping payload is missing snapshot field(s): " + ", ".join(missing)
        )
    snapshot = {
        field: _plain_json_tree(payload[field]) for field in _MAPPING_SNAPSHOT_FIELDS
    }
    try:
        raw = json.dumps(
            snapshot,
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        ).encode("utf-8")
    except (TypeError, ValueError, UnicodeEncodeError) as error:
        raise ValueError(f"mapping snapshot is not canonical JSON: {error}") from error
    return hashlib.sha256(raw).hexdigest()


def _validate_directory(directory: Any) -> None:
    if not isinstance(directory, (str, os.PathLike)):
        raise InputError(
            "directory: expected a filesystem path string or os.PathLike object, "
            f"got {describe(directory)}"
        )
    try:
        root = Path(directory)
    except (TypeError, ValueError, OSError) as error:
        raise InputError(
            "directory: cannot be interpreted as a filesystem path",
            details=[safe_text(str(error))],
        ) from error
    if safe_text(str(root)) != str(root):
        raise InputError(
            "directory: path contains lone surrogates that cannot be encoded as UTF-8"
        )


def _validate_bytes(name: str, value: Any) -> None:
    if type(value) is not bytes or not value:
        raise InputError(
            f"{name}: expected non-empty bytes",
            details=[
                f"{name}: expected non-empty bytes; got {describe(value)}"
            ],
        )


def _validate_entry_arguments(
    *,
    directory: Any,
    pdb_id: Any,
    accession: Any,
    assembly_id: Any,
) -> None:
    _validate_directory(directory)
    if not isinstance(pdb_id, str) or _PDB_ID.fullmatch(pdb_id) is None:
        raise InputError(f"pdb_id {describe(pdb_id)} must match ^[0-9A-Za-z]{{4}}$")
    if not isinstance(accession, str) or _ACCESSION.fullmatch(accession) is None:
        raise InputError(
            f"accession {describe(accession)} must be a canonical UniProt accession "
            f"matching {_ACCESSION.pattern}"
        )
    if (
        not isinstance(assembly_id, str)
        or _ASSEMBLY_ID.fullmatch(assembly_id) is None
        or safe_text(assembly_id) != assembly_id
    ):
        raise InputError(
            f"assembly_id {describe(assembly_id)} must be non-empty single-line UTF-8 text"
        )


def _empty_record(
    base: Mapping[str, Any],
    identity: str,
    template_reference: Mapping[str, Any],
    tolerances: Mapping[str, Any],
) -> dict[str, Any]:
    return {
        "schema_version": "1.0",
        "receptor_id": base["receptor_id"],
        "assembly_id": base["assembly_id"],
        "protocol_id": identity,
        "status": "blocked",
        "source": copy.deepcopy(base["source"]),
        "receptor_template_rule": copy.deepcopy(template_reference),
        "outputs": {"receptor_pdbqt": None, "receptor_pdb": None},
        "tolerances": copy.deepcopy(tolerances),
        "chain_map": [],
        "atom_counts": {
            "source_heavy_atoms": 0,
            "excluded_source_atoms": 0,
            "pdb_rows": 0,
            "pdbqt_rows": 0,
            "mapped_source_heavy_atoms": 0,
            "template_added_hydrogens_in_output": 0,
            "merged_hydrogens_not_in_output": 0,
        },
        "mappings": [],
        "source_to_pdb": {},
        "source_to_pdbqt": {},
        "pdb_to_source": [],
        "pdbqt_to_source": [],
        "pdb_to_pdbqt": [],
        "hydrogen_accounting": {"merged_hydrogens": []},
        "reason_codes": [],
        "mapping_sha256": "",
    }


def _finish(
    record: dict[str, Any],
    problems: Sequence[str],
    reasons: Any,
    location: str,
) -> ReceptorAtomMapping:
    ordered = _ordered_reasons(reasons)
    if ordered:
        record["status"] = "blocked"
        record["reason_codes"] = ordered
        record["outputs"] = {"receptor_pdbqt": None, "receptor_pdb": None}
        record["mappings"] = []
        record["source_to_pdb"] = {}
        record["source_to_pdbqt"] = {}
        record["pdb_to_source"] = []
        record["pdbqt_to_source"] = []
        record["pdb_to_pdbqt"] = []
        record["hydrogen_accounting"] = {"merged_hydrogens": []}
        record["atom_counts"]["pdb_rows"] = 0
        record["atom_counts"]["pdbqt_rows"] = 0
        record["atom_counts"]["mapped_source_heavy_atoms"] = 0
        record["atom_counts"]["template_added_hydrogens_in_output"] = 0
        record["atom_counts"]["merged_hydrogens_not_in_output"] = 0
        effective_problems = list(problems) or [
            f"receptor mapping blocked: {code}" for code in ordered
        ]
    else:
        if problems:
            raise RuntimeError(
                "internal receptor mapping produced problems without a reason code"
            )
        record["status"] = "mapped"
        record["reason_codes"] = []
        effective_problems = []

    record["mapping_sha256"] = mapping_snapshot_sha256(record)
    try:
        validate_document(record, _MAPPING_SCHEMA, location)
    except ConfigError as error:
        details = "; ".join(error.details)
        raise RuntimeError(
            "internal dock_receptor_atom_mapping schema violation: "
            + error.message
            + (f": {details}" if details else "")
        ) from error
    except RecursionError as error:
        raise RuntimeError(
            "internal dock_receptor_atom_mapping schema violation: "
            "record nesting is too deep"
        ) from error

    cleaned = (
        tuple(sorted({_clean_problem(problem) for problem in effective_problems}))
        if ordered
        else ()
    )
    if bool(cleaned) != bool(ordered):
        raise RuntimeError(
            "internal receptor mapping problems must be non-empty exactly when blocked"
        )
    return ReceptorAtomMapping(record=record, problems=cleaned)


def _source_atom_id(raw: Any) -> str | None:
    if raw is None:
        return None
    if isinstance(raw, str) and raw in ("", ".", "?"):
        return None
    return str(raw)


def _collect_source_atoms(
    *,
    plan: Any,
    base: Mapping[str, Any],
    rows: Sequence[tuple[int, Mapping[str, Any], tuple[float, float, float]]],
) -> _SourceCollection:
    retained_labels = {
        row["label_asym_id"] for row in base["retained_protein_chains"]
    }
    alt_selected = {
        (row["label_asym_id"], row["entity_seq_id"]): row["selected_altloc"]
        for row in base["alternate_conformer_decisions"]
        if row["selection"] == "selected"
    }
    kept_occurrences: set[tuple[str, str, int, str]] = set()
    for category in _KEPT_CATEGORIES:
        for row in base["component_decisions"][category]:
            if row["decision"] == "kept":
                kept_occurrences.add(
                    (
                        row["label_asym_id"],
                        row["auth_asym_id"],
                        row["auth_seq_num"],
                        row["ins_code"],
                    )
                )

    unit_by_locator: dict[tuple[Any, ...], tuple[str, Mapping[str, Any]]] = {}
    for unit_key, unit in plan.input_units.items():
        locator = tuple(unit["locator"])
        if locator in unit_by_locator:
            raise _Blocked(
                f"more than one prepared group uses source locator {describe(locator)}"
            )
        unit_by_locator[locator] = (unit_key, unit)

    provisional: dict[str, list[dict[str, Any]]] = defaultdict(list)
    excluded: list[
        tuple[int, Mapping[str, Any], tuple[float, float, float]]
    ] = []
    altloc_problems: list[str] = []
    for index, row, coords in rows:
        label_asym_id = row.get("label_asym_id")
        auth_asym_id = row.get("auth_asym_id")
        try:
            auth_seq_num = int(row.get("auth_seq_id"))  # type: ignore[arg-type]
        except (TypeError, ValueError) as error:
            raise _Blocked(
                f"source atom_site[{index}] has an invalid auth_seq_id"
            ) from error
        ins_code = _clean_ins(row.get("pdbx_pdb_ins_code"))
        alt_id = _clean_alt(row.get("label_alt_id"))
        type_symbol = row.get("type_symbol")
        if ins_code is None or alt_id is None:
            raise _Blocked(
                f"source atom_site[{index}] has an invalid alternate location or "
                "insertion code"
            )
        if not isinstance(type_symbol, str) or _ELEMENT_TOKEN.fullmatch(type_symbol) is None:
            raise _Blocked(
                f"source atom_site[{index}] has an invalid element token"
            )

        if label_asym_id in retained_labels:
            try:
                entity_seq_id = int(row.get("label_seq_id"))  # type: ignore[arg-type]
            except (TypeError, ValueError) as error:
                raise _Blocked(
                    f"source atom_site[{index}] has an invalid label_seq_id"
                ) from error
            locator: tuple[Any, ...] = (label_asym_id, entity_seq_id)
            selected = alt_selected.get(locator)
            if selected is not None:
                retained = alt_id in ("", selected)
            else:
                retained = alt_id == ""
        else:
            locator = (label_asym_id, auth_asym_id, auth_seq_num, ins_code)
            retained = locator in kept_occurrences and alt_id == ""

        heavy = type_symbol.upper() not in ("H", "D")
        if retained and heavy and locator in unit_by_locator:
            unit_key, _unit = unit_by_locator[locator]
            provisional[unit_key].append(
                {
                    "atom_name": row.get("label_atom_id"),
                    "type_symbol": type_symbol,
                    "coords": coords,
                    "row_index": index,
                    "atom_id": _source_atom_id(row.get("id")),
                    "altloc": alt_id,
                }
            )
        elif heavy:
            excluded.append((index, row, coords))

    by_unit: dict[str, tuple[_SourceAtom, ...]] = {}
    for unit_key, unit in plan.input_units.items():
        raw_atoms = provisional.get(unit_key, [])
        written = unit["written_atoms"]
        if len(raw_atoms) != len(written):
            raise _Blocked(
                f"prepared residue {describe(unit_key)} retained {len(written)} "
                f"written atom(s), but the frozen structure yielded {len(raw_atoms)}"
            )
        aligned: list[_SourceAtom] = []
        for raw_atom, expected in zip(raw_atoms, written, strict=True):
            atom_name = raw_atom["atom_name"]
            type_symbol = raw_atom["type_symbol"]
            x, y, z = raw_atom["coords"]
            if (
                atom_name != expected[0]
                or x != expected[1]
                or y != expected[2]
                or z != expected[3]
                or type_symbol != expected[4]
            ):
                raise _Blocked(
                    f"prepared residue {describe(unit_key)} could not be aligned to its "
                    "frozen source heavy atoms"
                )
            if _ALT_LOCATION.fullmatch(raw_atom["altloc"]) is None:
                altloc_problems.append(
                    f"source atom_site[{raw_atom['row_index']}] selected altloc "
                    f"{describe(raw_atom['altloc'])} is not representable in the "
                    "mapping record"
                )
            aligned.append(
                _SourceAtom(
                    unit_key=unit_key,
                    row_index=raw_atom["row_index"],
                    atom_id=raw_atom["atom_id"],
                    atom_name=atom_name,
                    coords=(x, y, z),
                    altloc=raw_atom["altloc"],
                    element=type_symbol,
                )
            )
        by_unit[unit_key] = tuple(aligned)

    return _SourceCollection(
        by_unit=by_unit,
        excluded_rows=tuple(excluded),
        altloc_problems=tuple(altloc_problems),
    )


def _load_template_shapes(
    *,
    template_document: Mapping[str, Any],
    chem_templates: Any,
    plan: Any,
) -> dict[str, _TemplateShape]:
    merged_types = set(template_document["mk_prep"]["merge_these_atom_types"])
    shapes: dict[str, _TemplateShape] = {}
    keys = sorted({unit["meeko_key"] for unit in plan.input_units.values()})
    for key in keys:
        if key not in template_document["residue_templates"]:
            raise _Blocked(
                f"template document has no residue template for {describe(key)}"
            )
        try:
            template = chem_templates.residue_templates[key]
            molecule = template.mol
            names = list(template.atom_names)
            atom_count = molecule.GetNumAtoms()
        except Exception as error:
            raise _Blocked(
                f"Meeko template {describe(key)} cannot expose molecule and atom names: "
                f"{type(error).__name__}: {_clean_problem(error)}"
            ) from error
        document_names = list(template_document["residue_templates"][key]["atom_name"])
        if names != document_names or len(names) != atom_count:
            raise _Blocked(
                f"template {describe(key)} atom names or count differ between the bound "
                "document and Meeko"
            )

        heavy_atoms: list[tuple[str, str]] = []
        hydrogens: list[_TemplateHydrogen] = []
        seen_names: set[str] = set()
        for index, atom_name in enumerate(names):
            if (
                not isinstance(atom_name, str)
                or _ATOM_NAME.fullmatch(atom_name) is None
                or atom_name in seen_names
            ):
                raise _Blocked(
                    f"template {describe(key)} has an invalid or duplicate atom name "
                    f"{describe(atom_name)}"
                )
            seen_names.add(atom_name)
            atom = molecule.GetAtomWithIdx(index)
            element = atom.GetSymbol()
            if (
                not isinstance(element, str)
                or _ELEMENT_TOKEN.fullmatch(element) is None
            ):
                raise _Blocked(
                    f"template {describe(key)} atom {describe(atom_name)} has invalid "
                    f"element {describe(element)}"
                )
            if element == "H":
                heavy_neighbors = [
                    neighbor
                    for neighbor in atom.GetNeighbors()
                    if neighbor.GetSymbol() != "H"
                ]
                if len(heavy_neighbors) != 1:
                    raise _Blocked(
                        f"template {describe(key)} hydrogen {describe(atom_name)} must "
                        "have exactly one heavy-atom neighbor"
                    )
                parent = heavy_neighbors[0]
                parent_index = parent.GetIdx()
                if not 0 <= parent_index < len(names):
                    raise _Blocked(
                        f"template {describe(key)} hydrogen {describe(atom_name)} has an "
                        "out-of-range parent"
                    )
                parent_element = parent.GetSymbol()
                atom_type = (
                    "HD" if parent_element in {"N", "O", "F", "P", "S"} else "H"
                )
                hydrogens.append(
                    _TemplateHydrogen(
                        atom_name=atom_name,
                        atom_type=atom_type,
                        parent_name=names[parent_index],
                        merged=atom_type in merged_types,
                    )
                )
            else:
                heavy_atoms.append((atom_name, element))

        heavy_names = {name for name, _element in heavy_atoms}
        if len(heavy_names) != len(heavy_atoms):
            raise _Blocked(
                f"template {describe(key)} contains duplicate heavy atom names"
            )
        for hydrogen in hydrogens:
            if hydrogen.parent_name not in heavy_names:
                raise _Blocked(
                    f"template {describe(key)} hydrogen {describe(hydrogen.atom_name)} "
                    f"parent {describe(hydrogen.parent_name)} is not a template heavy atom"
                )
        shapes[key] = _TemplateShape(
            meeko_key=key,
            heavy_atoms=tuple(heavy_atoms),
            hydrogens=tuple(hydrogens),
            retained_by_name={
                hydrogen.atom_name: hydrogen
                for hydrogen in hydrogens
                if not hydrogen.merged
            },
            merged_by_name={
                hydrogen.atom_name: hydrogen
                for hydrogen in hydrogens
                if hydrogen.merged
            },
        )
    return shapes


def _template_id_for_unit(
    *,
    unit_key: str,
    unit: Mapping[str, Any],
    base: Mapping[str, Any],
    upstream_residue: Mapping[str, Any],
    template_document: Mapping[str, Any],
) -> str | None:
    by_template_id = {
        entry["template_id"]: entry["meeko_key"]
        for entry in template_document["template_map"]
    }
    explicit: set[str] = set()
    if unit["kind"] == "protein":
        locator = (unit["label_asym_id"], unit["entity_seq_id"])
        for field in ("nonstandard_residue_decisions", "protonation_assignments"):
            for row in base.get(field, ()):
                if (
                    (row.get("label_asym_id"), row.get("entity_seq_id")) == locator
                    and isinstance(row.get("template"), str)
                    and row["template"] in by_template_id
                ):
                    explicit.add(row["template"])
    elif unit["kind"] == "cofactor":
        occurrence = (
            unit["label_asym_id"],
            unit["auth_asym_id"],
            unit["auth_seq_num"],
            unit["ins_code"],
        )
        for row in upstream_residue.get("cofactor_templates", ()):
            if (
                row["label_asym_id"],
                row["auth_asym_id"],
                row["auth_seq_num"],
                row["ins_code"],
            ) == occurrence and isinstance(row.get("template"), str):
                explicit.add(row["template"])

    matching_explicit = {
        template_id
        for template_id in explicit
        if by_template_id.get(template_id) == unit["meeko_key"]
    }
    if len(matching_explicit) == 1:
        return next(iter(matching_explicit))
    if len(matching_explicit) > 1 or explicit:
        raise _Blocked(
            f"residue {describe(unit_key)} has conflicting explicit template identities"
        )

    candidates = {
        entry["template_id"]
        for entry in template_document["template_map"]
        if entry["meeko_key"] == unit["meeko_key"]
    }
    if len(candidates) == 1:
        return next(iter(candidates))
    return None


def _output_row_element(row: PdbAtom | PdbqtAtom) -> str:
    if isinstance(row, PdbAtom):
        return row.element.upper()
    atom_type = row.atom_type
    return {
        "A": "C",
        "NA": "N",
        "OA": "O",
        "SA": "S",
        "H": "H",
        "HD": "H",
    }.get(atom_type.upper(), atom_type.upper())


def _output_coords(row: PdbAtom | PdbqtAtom) -> tuple[float, float, float]:
    return (row.x, row.y, row.z)


def _match_heavy_rows(
    source_atoms: Sequence[_SourceAtom],
    output_rows: Sequence[tuple[int, PdbAtom | PdbqtAtom]],
    *,
    tolerance: float,
) -> tuple[
    dict[int, int],
    list[str],
    list[tuple[int, PdbAtom | PdbqtAtom]],
]:
    assignments: dict[int, int] = {}
    used: set[int] = set()
    failures: list[str] = []

    # Template names can permute existing source names. Resolve each source against
    # the full residue first, so iteration order cannot hide an ambiguous match.
    for source_index, source in enumerate(source_atoms):
        candidates = [
            global_index
            for global_index, row in output_rows
            if _output_row_element(row) == source.element.upper()
            and coordinate_distance(_output_coords(row), source.coords) <= tolerance
        ]
        # Preserve an identifiable one-file drift for independent cross-checking.
        # Both streams must still agree on the row, with at least one in tolerance.
        if not candidates:
            candidates = [
                index for index, row in output_rows if row.atom_name == source.atom_name
            ]
        if len(candidates) == 1 and candidates[0] not in used:
            assignments[source_index] = candidates[0]
            used.add(candidates[0])
        elif not candidates:
            failures.append(
                f"source atom {source.atom_name!r} at row {source.row_index} has no "
                "matching output row"
            )
        else:
            failures.append(
                f"source atom {source.atom_name!r} at row {source.row_index} has "
                f"ambiguous or reused output candidates ({candidates})"
            )

    leftovers = [
        (global_index, row)
        for global_index, row in output_rows
        if global_index not in used
    ]
    return assignments, failures, leftovers


def _matches_excluded_source(
    row: PdbAtom | PdbqtAtom,
    excluded_rows: Sequence[
        tuple[int, Mapping[str, Any], tuple[float, float, float]]
    ],
) -> bool:
    row_element = _output_row_element(row)
    for _index, source_row, _coords in excluded_rows:
        source_name = source_row.get("label_atom_id")
        source_comp = source_row.get("label_comp_id")
        source_element = source_row.get("type_symbol")
        if (
            row.atom_name != source_name
            or row.resname != source_comp
            or not isinstance(source_element, str)
            or row_element != source_element.upper()
        ):
            continue
        try:
            source_resnum = int(source_row.get("auth_seq_id"))
        except (TypeError, ValueError):
            source_resnum = None
        if source_resnum == row.resnum:
            return True
    for _index, source_row, _coords in excluded_rows:
        if (
            row.atom_name == source_row.get("label_atom_id")
            and row.resname == source_row.get("label_comp_id")
        ):
            return True
    return False


def _build_chain_map(
    *,
    plan: Any,
    rows: Sequence[tuple[int, Mapping[str, Any], tuple[float, float, float]]],
) -> tuple[list[dict[str, str]], list[str]]:
    entity_values: dict[str, set[str]] = defaultdict(set)
    for _index, row, _coords in rows:
        label = row.get("label_asym_id")
        raw_entity = row.get("label_entity_id")
        if not isinstance(label, str):
            continue
        if isinstance(raw_entity, bool):
            continue
        if isinstance(raw_entity, int):
            raw_entity = str(raw_entity)
        if (
            isinstance(raw_entity, str)
            and raw_entity not in ("", ".", "?")
        ):
            entity_values[label].add(raw_entity)

    problems: list[str] = []
    entries: dict[
        tuple[str, str, str, str], dict[str, str]
    ] = {}
    for _res_id, unit in plan.input_units.items():
        label = unit["label_asym_id"]
        auth = unit["auth_asym_id"]
        output_chain = unit["pdb_chain"]
        entity_ids = entity_values.get(label, set())
        if len(entity_ids) != 1:
            problems.append(
                f"label_asym_id {describe(label)} has {len(entity_ids)} distinct "
                "label_entity_id value(s); exactly one is required"
            )
            continue
        entity_id = next(iter(entity_ids))
        for field, value in (
            ("label_asym_id", label),
            ("auth_asym_id", auth),
            ("entity_id", entity_id),
            ("output_chain", output_chain),
        ):
            if not isinstance(value, str) or _CHAIN_LABEL.fullmatch(value) is None:
                problems.append(
                    f"chain_map {field} {describe(value)} must match "
                    "^[A-Za-z0-9]+$"
                )
        if problems:
            continue
        entry = {
            "label_asym_id": label,
            "auth_asym_id": auth,
            "entity_id": entity_id,
            "output_chain": output_chain,
        }
        entries[(label, auth, entity_id, output_chain)] = entry
    if problems:
        return [], problems

    chain_map = [entries[key] for key in sorted(entries)]
    by_label: dict[str, set[str]] = defaultdict(set)
    by_output: dict[str, set[str]] = defaultdict(set)
    for entry in chain_map:
        by_label[entry["label_asym_id"]].add(entry["output_chain"])
        by_output[entry["output_chain"]].add(entry["label_asym_id"])
    for label, outputs in sorted(by_label.items()):
        if len(outputs) != 1:
            problems.append(
                f"label_asym_id {describe(label)} maps to multiple output chains "
                f"{describe(sorted(outputs))}"
            )
    for output, labels in sorted(by_output.items()):
        if len(labels) != 1:
            problems.append(
                f"output chain {describe(output)} receives multiple label_asym_id values "
                f"{describe(sorted(labels))}"
            )
    if (
        len(chain_map) != len(by_label)
        or len(chain_map) != len(by_output)
    ):
        problems.append(
            "chain_map is not one-to-one between source chain identities and output chains"
        )
    if problems:
        return [], sorted(set(problems))
    return chain_map, []


def _parse_outputs(
    pdb_bytes: bytes, pdbqt_bytes: bytes
) -> tuple[list[PdbAtom], list[PdbqtAtom]]:
    try:
        pdb_text = pdb_bytes.decode("ascii")
    except UnicodeDecodeError as error:
        raise ValueError(f"receptor PDB bytes are not ASCII: {error}") from error
    try:
        pdbqt_text = pdbqt_bytes.decode("ascii")
    except UnicodeDecodeError as error:
        raise ValueError(f"receptor PDBQT bytes are not ASCII: {error}") from error
    return parse_pdb_atoms(pdb_text), parse_rigid_pdbqt_atoms(pdbqt_text)


def build_receptor_mapping(
    directory,
    *,
    pdb_bytes: bytes,
    pdbqt_bytes: bytes,
    pdb_id: str,
    accession: str,
    assembly_id: str,
    receptor_id: str,
    protocol: Mapping[str, Any],
    rule_bytes: Mapping[tuple[str, str], bytes],
    component_classes: Mapping[str, str],
    control_comp_id: str,
    control_label_asym_id: str,
    component_candidate: Any,
    residue_candidate: Any,
    template_bytes: Any,
    declared_chains: Sequence[Mapping[str, str]] | None = None,
) -> ReceptorAtomMapping:
    """Build an independent receptor atom mapping from frozen inputs and output bytes.

    Protocol, supported receptor policies, bound input identifiers, the non-null template
    rule reference, exact bytes, entry arguments and installed tool versions are
    checked before frozen input I/O. Component and residue candidates are replayed
    in full against the frozen structure.
    A blocked upstream result becomes a schema-valid blocked mapping with
    ``mapping_failed``.  Template bundle failures on the upstream-decided path become a
    blocked record with ``template_identity_mismatch`` (or ``mapping_failed`` when the
    optional Meeko environment itself cannot expose the template).  Outputs that cannot
    be decoded or parsed become ``output_bytes_unreadable``.

    Every source heavy atom must map once in both output streams with closed forward and
    reverse indices.  Template-added hydrogens must be exactly the non-merged hydrogens of
    the bound template, and each must resolve to a mapped source heavy-atom owner.  A
    single-file change that leaves correspondence establishable is preserved in the
    mapping record for the independent cross-check.  Any incomplete correspondence
    returns a blocked record with null output file references and no mapping rows.
    """
    identity = validate_protocol(protocol)
    receptor_policy = protocol["preparation"]["receptor"]
    _check_supported_policies(receptor_policy)
    _validate_inputs(
        receptor_id=receptor_id,
        control_comp_id=control_comp_id,
        control_label_asym_id=control_label_asym_id,
        rule_bytes=rule_bytes,
        component_classes=component_classes,
    )
    template_reference = receptor_policy["receptor_template_rule"]
    if template_reference is None:
        raise InputError(
            "preparation.receptor.receptor_template_rule: no offline receptor template "
            "bundle is bound",
            details=[
                "preparation.receptor.receptor_template_rule: the protocol must bind a "
                "receptor template rule reference before atoms can be mapped"
            ],
        )
    _validate_bytes("pdb_bytes", pdb_bytes)
    _validate_bytes("pdbqt_bytes", pdbqt_bytes)
    _validate_entry_arguments(
        directory=directory,
        pdb_id=pdb_id,
        accession=accession,
        assembly_id=assembly_id,
    )

    _check_toolchain(protocol)
    source_tolerance_value = protocol["tolerances"]["prepared_coordinate_angstrom"]
    output_tolerance_value = protocol["tolerances"]["receptor_output_coordinate_angstrom"]
    source_tolerance = float(source_tolerance_value)
    tolerances = {
        "source_coordinate_angstrom": copy.deepcopy(source_tolerance_value),
        "output_coordinate_angstrom": copy.deepcopy(output_tolerance_value),
    }

    component_result = replay_component_decisions(
        directory,
        pdb_id=pdb_id,
        accession=accession,
        assembly_id=assembly_id,
        receptor_id=receptor_id,
        protocol=protocol,
        rule_bytes=rule_bytes,
        component_classes=component_classes,
        control_comp_id=control_comp_id,
        control_label_asym_id=control_label_asym_id,
        declared_chains=declared_chains,
        candidate=component_candidate,
    )
    residue_result = replay_residue_decisions(
        directory,
        pdb_id=pdb_id,
        accession=accession,
        assembly_id=assembly_id,
        receptor_id=receptor_id,
        protocol=protocol,
        rule_bytes=rule_bytes,
        component_classes=component_classes,
        control_comp_id=control_comp_id,
        control_label_asym_id=control_label_asym_id,
        component_candidate=component_result.record,
        declared_chains=declared_chains,
        candidate=residue_candidate,
    )

    upstream_residue = residue_result.record
    source = upstream_residue["source"]
    structure_file = source["structure_file"]["file"]
    block = _structure_block(directory, pdb_id, accession, source)
    rows = _read_atom_rows(block, structure_file)
    base = _base_record(upstream_residue, identity)
    location = f"receptor_mapping[{receptor_id}/{base['assembly_id']}]"
    record = _empty_record(base, identity, template_reference, tolerances)

    if residue_result.status == "blocked" or component_result.status == "blocked":
        problems = [
            f"upstream component decision: {problem}"
            for problem in component_result.problems
        ]
        problems.extend(
            f"upstream residue decision: {problem}"
            for problem in residue_result.problems
        )
        if not problems:
            problems = ["upstream decisions are blocked"]
        return _finish(record, problems, {"mapping_failed"}, location)

    try:
        template_document, chem_templates = _load_template_bundle(
            template_bytes, template_reference, protocol
        )
    except _Blocked as blocked:
        reason = (
            "mapping_failed"
            if blocked.message.startswith("Meeko receptor preparation failed")
            else "template_identity_mismatch"
        )
        return _finish(record, [blocked.message], {reason}, location)

    try:
        plan = _collect_input_plan(
            base=base,
            upstream_residue=upstream_residue,
            block=block,
            rows=rows,
            source_file=structure_file,
            template_document=template_document,
        )
    except _Blocked as blocked:
        return _finish(record, [blocked.message], {"mapping_failed"}, location)
    try:
        shapes = _load_template_shapes(
            template_document=template_document,
            chem_templates=chem_templates,
            plan=plan,
        )
    except _Blocked as blocked:
        return _finish(
            record,
            [blocked.message],
            {"template_identity_mismatch"},
            location,
        )
    try:
        source_collection = _collect_source_atoms(plan=plan, base=base, rows=rows)
    except _Blocked as blocked:
        return _finish(record, [blocked.message], {"mapping_failed"}, location)

    expected_source_heavy = sum(
        len(unit["written_atoms"]) for unit in plan.input_units.values()
    )
    record["atom_counts"]["source_heavy_atoms"] = expected_source_heavy
    record["atom_counts"]["excluded_source_atoms"] = len(
        source_collection.excluded_rows
    )

    reasons: set[str] = set()
    problems: list[str] = []

    def block(code: str, message: str) -> None:
        reasons.add(code)
        problems.append(message)

    for problem in source_collection.altloc_problems:
        block("altloc_mismatch", problem)

    for unit_key, source_atoms in source_collection.by_unit.items():
        unit = plan.input_units[unit_key]
        shape = shapes[unit["meeko_key"]]
        source_elements = Counter(
            source_atom.element.upper() for source_atom in source_atoms
        )
        template_elements = Counter(
            element.upper() for _name, element in shape.heavy_atoms
        )
        if (
            len(source_atoms) != len(shape.heavy_atoms)
            or source_elements != template_elements
        ):
            block(
                "template_identity_mismatch",
                f"residue {unit_key} source heavy atoms "
                f"({len(source_atoms)} atom(s)) do not match template "
                f"{shape.meeko_key!r} ({len(shape.heavy_atoms)} heavy atom(s))",
            )

    if reasons:
        return _finish(record, problems, reasons, location)

    try:
        pdb_atoms, pdbqt_atoms = _parse_outputs(pdb_bytes, pdbqt_bytes)
    except (UnicodeDecodeError, ValueError) as error:
        return _finish(
            record,
            [f"receptor output bytes cannot be parsed: {_clean_problem(error)}"],
            {"output_bytes_unreadable"},
            location,
        )

    record["atom_counts"]["pdb_rows"] = len(pdb_atoms)
    record["atom_counts"]["pdbqt_rows"] = len(pdbqt_atoms)

    chain_map, chain_problems = _build_chain_map(plan=plan, rows=rows)
    if chain_problems:
        for problem in chain_problems:
            block("chain_map_not_bijective", problem)
        return _finish(record, problems, reasons, location)
    record["chain_map"] = chain_map

    structural_problem = False
    for label, atom_rows in (("PDB", pdb_atoms), ("PDBQT", pdbqt_atoms)):
        for position, row in enumerate(atom_rows, 1):
            key = (row.chain, row.resnum, row.icode)
            if key not in plan.out_key_to_group:
                structural_problem = True
                block(
                    "residue_identity_mismatch",
                    f"{label} row {position} residue {describe(key)} is not a prepared "
                    "receptor group",
                )
                if _matches_excluded_source(row, source_collection.excluded_rows):
                    block(
                        "excluded_source_atom_present",
                        f"{label} row {position} contains excluded source atom "
                        f"{row.resname}:{row.atom_name} at residue {describe(key)}",
                    )

    if len(pdb_atoms) != len(pdbqt_atoms):
        structural_problem = True
        block(
            "atom_count_mismatch",
            f"receptor PDB has {len(pdb_atoms)} atom row(s), while PDBQT has "
            f"{len(pdbqt_atoms)}",
        )
    else:
        for position, (pdb_row, pdbqt_row) in enumerate(
            zip(pdb_atoms, pdbqt_atoms, strict=True), 1
        ):
            pdb_key = (pdb_row.chain, pdb_row.resnum, pdb_row.icode)
            pdbqt_key = (pdbqt_row.chain, pdbqt_row.resnum, pdbqt_row.icode)
            if pdb_key != pdbqt_key:
                structural_problem = True
                block(
                    "residue_identity_mismatch",
                    f"row {position}: PDB residue {describe(pdb_key)} does not match "
                    f"PDBQT residue {describe(pdbqt_key)}",
                )
    if structural_problem:
        return _finish(record, problems, reasons, location)

    global_to_unit: dict[str, dict[str, list[int]]] = {
        unit_key: {"pdb": [], "pdbqt": []} for unit_key in plan.input_units
    }
    for position, pdb_row in enumerate(pdb_atoms):
        key = (pdb_row.chain, pdb_row.resnum, pdb_row.icode)
        unit_key = plan.out_key_to_group[key]
        global_to_unit[unit_key]["pdb"].append(position)
    for position, pdbqt_row in enumerate(pdbqt_atoms):
        key = (pdbqt_row.chain, pdbqt_row.resnum, pdbqt_row.icode)
        unit_key = plan.out_key_to_group[key]
        global_to_unit[unit_key]["pdbqt"].append(position)

    mappings_by_position: dict[int, dict[str, Any]] = {}
    merged_entries: list[dict[str, Any]] = []

    for unit_key in sorted(plan.input_units):
        unit = plan.input_units[unit_key]
        shape = shapes[unit["meeko_key"]]
        try:
            template_id = _template_id_for_unit(
                unit_key=unit_key,
                unit=unit,
                base=base,
                upstream_residue=upstream_residue,
                template_document=template_document,
            )
        except _Blocked as blocked:
            block("template_identity_mismatch", blocked.message)
            continue
        source_atoms = source_collection.by_unit[unit_key]
        pdb_indices = global_to_unit[unit_key]["pdb"]
        pdbqt_indices = global_to_unit[unit_key]["pdbqt"]
        pdb_rows = [(index, pdb_atoms[index]) for index in pdb_indices]
        pdbqt_rows = [(index, pdbqt_atoms[index]) for index in pdbqt_indices]

        pdb_assignments, pdb_failures, pdb_leftovers = _match_heavy_rows(
            source_atoms,
            pdb_rows,
            tolerance=source_tolerance,
        )
        pdbqt_assignments, pdbqt_failures, _pdbqt_leftovers = _match_heavy_rows(
            source_atoms,
            pdbqt_rows,
            tolerance=source_tolerance,
        )
        for failure in pdb_failures:
            block("source_heavy_atom_unmapped", f"{unit_key} PDB: {failure}")
        for failure in pdbqt_failures:
            block("source_heavy_atom_unmapped", f"{unit_key} PDBQT: {failure}")

        mapped_heavy: dict[int, _MappedHeavy] = {}
        for source_index, source_atom in enumerate(source_atoms):
            pdb_index = pdb_assignments.get(source_index)
            pdbqt_index = pdbqt_assignments.get(source_index)
            if pdb_index is None or pdbqt_index is None:
                continue
            if pdb_index != pdbqt_index:
                block(
                    "index_not_closed",
                    f"{unit_key} source atom {source_atom.atom_name!r} maps to PDB "
                    f"position {pdb_index + 1} and PDBQT position {pdbqt_index + 1}",
                )
                continue
            pdb_row = pdb_atoms[pdb_index]
            pdbqt_row = pdbqt_atoms[pdbqt_index]
            pdb_deviation = coordinate_distance(_output_coords(pdb_row), source_atom.coords)
            pdbqt_deviation = coordinate_distance(_output_coords(pdbqt_row), source_atom.coords)
            if (
                pdb_deviation > source_tolerance
                and pdbqt_deviation > source_tolerance
            ):
                block(
                    "source_heavy_atom_unmapped",
                    f"{unit_key} source atom {source_atom.atom_name!r} at row "
                    f"{source_atom.row_index} is displaced in both outputs (PDB "
                    f"{pdb_deviation!r} A, PDBQT {pdbqt_deviation!r} A; limit "
                    f"{source_tolerance!r} A)",
                )
                continue
            mapped_heavy[source_index] = _MappedHeavy(
                source_index=source_index,
                source=source_atom,
                pdb_index=pdb_index,
                pdb=pdb_row,
                pdbqt_index=pdbqt_index,
                pdbqt=pdbqt_row,
            )

        # Hydrogen parents are named in the template namespace only. A source
        # name can refer to another atom after a cyclic or chained rename.
        aliases: dict[str, set[int]] = defaultdict(set)
        for source_index, mapped in mapped_heavy.items():
            aliases[mapped.pdb.atom_name].add(source_index)
            aliases[mapped.pdbqt.atom_name].add(source_index)

        for hydrogen in shape.hydrogens:
            if not hydrogen.merged:
                continue
            owners = aliases.get(hydrogen.parent_name, set())
            if not owners and len(mapped_heavy) < len(source_atoms):
                # An unmapped heavy atom already blocks this residue. Its merged
                # hydrogens have no output rows to diagnose independently.
                continue
            if len(owners) != 1:
                block(
                    "hydrogen_owner_unresolved",
                    f"{unit_key} merged hydrogen {hydrogen.atom_name!r} has no unique "
                    f"source owner for template heavy atom {hydrogen.parent_name!r}",
                )
                continue
            owner_source = source_atoms[next(iter(owners))]
            merged_entries.append(
                {
                    "owner_source_row_index": owner_source.row_index,
                    "meeko_key": shape.meeko_key,
                    "template_atom_name": hydrogen.atom_name,
                    "pdbqt_atom_type": hydrogen.atom_type,
                }
            )

        retained_counts: Counter[str] = Counter()
        for global_index, pdb_row in pdb_leftovers:
            element = pdb_row.element.upper()
            if element not in ("H", "D"):
                if _matches_excluded_source(
                    pdb_row, source_collection.excluded_rows
                ):
                    block(
                        "excluded_source_atom_present",
                        f"{unit_key} PDB contributes excluded source atom "
                        f"{pdb_row.resname}:{pdb_row.atom_name}",
                    )
                else:
                    block(
                        "template_identity_mismatch",
                        f"{unit_key} PDB contains unexpected heavy atom "
                        f"{pdb_row.atom_name!r}",
                    )
                continue
            retained = shape.retained_by_name.get(pdb_row.atom_name)
            merged_template = shape.merged_by_name.get(pdb_row.atom_name)
            if retained is None:
                if merged_template is not None:
                    block(
                        "template_identity_mismatch",
                        f"{unit_key} PDB contains hydrogen {pdb_row.atom_name!r} "
                        f"whose AD4 type {merged_template.atom_type!r} is merged by the "
                        "bound template policy",
                    )
                else:
                    block(
                        "hydrogen_owner_unresolved",
                        f"{unit_key} PDB hydrogen {pdb_row.atom_name!r} is not a "
                        "retained template hydrogen",
                    )
                continue
            retained_counts[retained.atom_name] += 1
            owners = aliases.get(retained.parent_name, set())
            if len(owners) != 1:
                block(
                    "hydrogen_owner_unresolved",
                    f"{unit_key} hydrogen {retained.atom_name!r} has no unique mapped "
                    f"owner for template heavy atom {retained.parent_name!r}",
                )
                continue
            owner_source_index = next(iter(owners))
            owner = mapped_heavy.get(owner_source_index)
            if owner is None:
                block(
                    "hydrogen_owner_unresolved",
                    f"{unit_key} hydrogen {retained.atom_name!r} owner source atom "
                    f"{source_atoms[owner_source_index].atom_name!r} is not mapped",
                )
                continue
            pdbqt_row = pdbqt_atoms[global_index]
            mappings_by_position[global_index] = {
                "source_row_index": owner.source.row_index,
                "source_atom_id": None,
                "source_atom_name": pdb_row.atom_name,
                "source_coord": {
                    "x": pdb_row.x,
                    "y": pdb_row.y,
                    "z": pdb_row.z,
                },
                "source_altloc_id": "",
                "residue_kind": (
                    "protein" if unit["kind"] == "protein" else "non_protein"
                ),
                "label_asym_id": unit["label_asym_id"],
                "entity_seq_id": unit["entity_seq_id"],
                "auth_asym_id": unit["auth_asym_id"],
                "auth_seq_num": unit["auth_seq_num"],
                "ins_code": unit["ins_code"],
                "comp_id": unit["comp_id"],
                "role": "template_added_hydrogen",
                "atom_name": pdb_row.atom_name,
                "element": pdb_row.element,
                "meeko_key": unit["meeko_key"],
                "template_id": template_id,
                "pdbqt_atom_type": pdbqt_row.atom_type,
                "owner_source_row_index": owner.source.row_index,
                "owner_pdb_serial": owner.pdb.serial,
                "owner_pdbqt_serial": owner.pdbqt.serial,
                "pdb_row_index": global_index + 1,
                "pdb_serial": pdb_row.serial,
                "pdb_altloc_id": "",
                "pdbqt_row_index": global_index + 1,
                "pdbqt_serial": pdbqt_row.serial,
                "pdbqt_altloc_id": "",
            }

        for expected_hydrogen in shape.retained_by_name.values():
            count = retained_counts[expected_hydrogen.atom_name]
            if count != 1:
                block(
                    "hydrogen_owner_unresolved",
                    f"{unit_key} retained template hydrogen "
                    f"{expected_hydrogen.atom_name!r} appears {count} time(s) in PDB; "
                    "exactly one is required",
                )

        for mapped in mapped_heavy.values():
            source_atom = mapped.source
            if mapped.pdb_index in mappings_by_position:
                block(
                    "index_not_closed",
                    f"{unit_key} PDB position {mapped.pdb_index + 1} was assigned to "
                    "more than one mapping role",
                )
                continue
            mappings_by_position[mapped.pdb_index] = {
                "source_row_index": source_atom.row_index,
                "source_atom_id": source_atom.atom_id,
                "source_atom_name": source_atom.atom_name,
                "source_coord": {
                    "x": source_atom.coords[0],
                    "y": source_atom.coords[1],
                    "z": source_atom.coords[2],
                },
                "source_altloc_id": source_atom.altloc,
                "residue_kind": (
                    "protein" if unit["kind"] == "protein" else "non_protein"
                ),
                "label_asym_id": unit["label_asym_id"],
                "entity_seq_id": unit["entity_seq_id"],
                "auth_asym_id": unit["auth_asym_id"],
                "auth_seq_num": unit["auth_seq_num"],
                "ins_code": unit["ins_code"],
                "comp_id": unit["comp_id"],
                "role": "source_heavy_atom",
                "atom_name": mapped.pdb.atom_name,
                "element": mapped.pdb.element,
                "meeko_key": unit["meeko_key"],
                "template_id": template_id,
                "pdbqt_atom_type": mapped.pdbqt.atom_type,
                "owner_source_row_index": None,
                "owner_pdb_serial": None,
                "owner_pdbqt_serial": None,
                "pdb_row_index": mapped.pdb_index + 1,
                "pdb_serial": mapped.pdb.serial,
                "pdb_altloc_id": "",
                "pdbqt_row_index": mapped.pdbqt_index + 1,
                "pdbqt_serial": mapped.pdbqt.serial,
                "pdbqt_altloc_id": "",
            }

    if reasons:
        return _finish(record, problems, reasons, location)

    mappings = []
    for position in range(len(pdb_atoms)):
        mapping_row = mappings_by_position.get(position)
        if mapping_row is None:
            block(
                "index_not_closed",
                f"PDB row {position + 1} has no source or template hydrogen mapping",
            )
            continue
        mappings.append(mapping_row)
    if reasons:
        return _finish(record, problems, reasons, location)

    source_to_pdb: dict[str, int] = {}
    source_to_pdbqt: dict[str, int] = {}
    pdb_to_source: list[int | None] = [None] * len(pdb_atoms)
    pdbqt_to_source: list[int | None] = [None] * len(pdbqt_atoms)
    pdb_to_pdbqt = [0] * len(pdb_atoms)
    for mapping_row in mappings:
        pdb_index = mapping_row["pdb_row_index"] - 1
        pdbqt_index = mapping_row["pdbqt_row_index"] - 1
        pdb_to_pdbqt[pdb_index] = mapping_row["pdbqt_serial"]
        if mapping_row["role"] != "source_heavy_atom":
            continue
        source_key = str(mapping_row["source_row_index"])
        if source_key in source_to_pdb:
            block(
                "index_not_closed",
                f"source row {source_key} maps to more than one output atom",
            )
            continue
        source_to_pdb[source_key] = mapping_row["pdb_serial"]
        source_to_pdbqt[source_key] = mapping_row["pdbqt_serial"]
        pdb_to_source[pdb_index] = mapping_row["source_row_index"]
        pdbqt_to_source[pdbqt_index] = mapping_row["source_row_index"]

    expected_source_rows = {
        source_atom.row_index
        for source_atoms in source_collection.by_unit.values()
        for source_atom in source_atoms
    }
    if {int(key) for key in source_to_pdb} != expected_source_rows:
        block(
            "index_not_closed",
            "source_to_pdb does not cover every expected retained source heavy atom",
        )
    if {int(key) for key in source_to_pdbqt} != expected_source_rows:
        block(
            "index_not_closed",
            "source_to_pdbqt does not cover every expected retained source heavy atom",
        )
    if (
        len(pdb_to_source) != len(pdb_atoms)
        or len(pdbqt_to_source) != len(pdbqt_atoms)
        or len(pdb_to_pdbqt) != len(pdb_atoms)
        or any(serial < 1 for serial in pdb_to_pdbqt)
    ):
        block("index_not_closed", "output index arrays are not closed")
    for pdb_index, row in enumerate(mappings):
        if row["pdb_row_index"] != pdb_index + 1:
            block(
                "index_not_closed",
                f"mapping row {pdb_index + 1} has non-sequential PDB row index",
            )
    for key, pdb_serial in source_to_pdb.items():
        if pdb_to_source[pdb_serial - 1] != int(key):
            block(
                "index_not_closed",
                f"pdb_to_source disagrees with source_to_pdb for source row {key}",
            )
        if pdbqt_to_source[source_to_pdbqt[key] - 1] != int(key):
            block(
                "index_not_closed",
                f"pdbqt_to_source disagrees with source_to_pdbqt for source row {key}",
            )
    if reasons:
        return _finish(record, problems, reasons, location)

    source_to_pdb = dict(sorted(source_to_pdb.items(), key=lambda item: int(item[0])))
    source_to_pdbqt = dict(
        sorted(source_to_pdbqt.items(), key=lambda item: int(item[0]))
    )
    merged_entries.sort(
        key=lambda row: (
            row["owner_source_row_index"],
            row["meeko_key"],
            row["template_atom_name"],
            row["pdbqt_atom_type"],
        )
    )
    record["mappings"] = mappings
    record["source_to_pdb"] = source_to_pdb
    record["source_to_pdbqt"] = source_to_pdbqt
    record["pdb_to_source"] = pdb_to_source
    record["pdbqt_to_source"] = pdbqt_to_source
    record["pdb_to_pdbqt"] = pdb_to_pdbqt
    record["hydrogen_accounting"] = {"merged_hydrogens": merged_entries}
    record["atom_counts"]["mapped_source_heavy_atoms"] = len(source_to_pdb)
    record["atom_counts"]["template_added_hydrogens_in_output"] = sum(
        row["role"] == "template_added_hydrogen" for row in mappings
    )
    record["atom_counts"]["merged_hydrogens_not_in_output"] = len(merged_entries)
    record["outputs"] = {
        "receptor_pdbqt": {
            "path": _OUTPUT_PDBQT_PATH,
            "sha256": hashlib.sha256(pdbqt_bytes).hexdigest(),
        },
        "receptor_pdb": {
            "path": _OUTPUT_PDB_PATH,
            "sha256": hashlib.sha256(pdb_bytes).hexdigest(),
        },
    }
    return _finish(record, (), (), location)


def replay_receptor_mapping(
    directory,
    *,
    pdb_bytes: bytes,
    pdbqt_bytes: bytes,
    candidate: Any,
    pdb_id: str,
    accession: str,
    assembly_id: str,
    receptor_id: str,
    protocol: Mapping[str, Any],
    rule_bytes: Mapping[tuple[str, str], bytes],
    component_classes: Mapping[str, str],
    control_comp_id: str,
    control_label_asym_id: str,
    component_candidate: Any,
    residue_candidate: Any,
    template_bytes: Any,
    declared_chains: Sequence[Mapping[str, str]] | None = None,
) -> ReceptorAtomMapping:
    """Recompute receptor mapping and reject a candidate that differs from replay.

    ``candidate`` may be a :class:`ReceptorAtomMapping` (its record, status and problems
    tuple are checked) or a plain mapping of the record alone.  Comparison is leaf by
    leaf through canonical JSON so booleans and integers remain distinct.  Differences
    are path-addressed, capped at 50 leaves plus a remaining-count line, and reject
    non-finite or oversized numbers before schema validation.
    """
    expected = build_receptor_mapping(
        directory,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=pdbqt_bytes,
        pdb_id=pdb_id,
        accession=accession,
        assembly_id=assembly_id,
        receptor_id=receptor_id,
        protocol=protocol,
        rule_bytes=rule_bytes,
        component_classes=component_classes,
        control_comp_id=control_comp_id,
        control_label_asym_id=control_label_asym_id,
        component_candidate=component_candidate,
        residue_candidate=residue_candidate,
        template_bytes=template_bytes,
        declared_chains=declared_chains,
    )
    problems: list[str] = []
    if isinstance(candidate, ReceptorAtomMapping):
        raw = getattr(candidate, "record", None)
        if not isinstance(raw, Mapping):
            raise InputError(
                "candidate.record: expected a receptor mapping record mapping",
                details=[f"candidate.record: got {type(raw).__name__}"],
            )
        try:
            candidate_status = candidate.status
        except Exception:
            candidate_status = None
        if type(candidate_status) is not str or candidate_status != expected.status:
            problems.append(
                f"candidate.status: expected {describe(expected.status)}, got "
                f"{describe(candidate_status)}"
            )
        candidate_problems = getattr(candidate, "problems", None)
        if (
            type(candidate_problems) is not tuple
            or tuple(candidate_problems) != expected.problems
        ):
            problems.append(
                f"candidate.problems: expected {describe(expected.problems)}, got "
                f"{describe(candidate_problems)}"
            )
    elif isinstance(candidate, Mapping):
        raw = candidate
    else:
        raise InputError(
            "candidate: expected a ReceptorAtomMapping value or a receptor mapping "
            "record mapping",
            details=[f"candidate: got {type(candidate).__name__}"],
        )

    try:
        raw = _candidate_tree(raw)
        numeric = sorted(set(_numeric_problems(raw)))
    except RecursionError as error:
        raise InputError("candidate: cyclic or excessively nested record") from error
    if numeric:
        raise InputError(
            "candidate receptor mapping contains invalid numeric values",
            details=numeric,
        )
    try:
        validate_document(raw, _MAPPING_SCHEMA, "candidate")
    except ConfigError as error:
        raise InputError(error.message, details=error.details) from error
    except RecursionError as error:
        raise InputError("candidate: cyclic or excessively nested record") from error

    try:
        differences = _record_differences(expected.record, raw, "candidate")
    except RecursionError as error:
        raise InputError("candidate: cyclic or excessively nested record") from error
    problems.extend(_capped_differences(differences, "candidate"))
    combined = sorted(set(problems))
    if combined:
        raise InputError(
            "candidate receptor mapping does not match full replay from frozen "
            "structure, protocol, template and exact output bytes",
            details=combined,
        )
    return expected


__all__ = [
    "RECEPTOR_MAPPING_REASON_CODES",
    "ReceptorAtomMapping",
    "build_receptor_mapping",
    "mapping_snapshot_sha256",
    "replay_receptor_mapping",
]
