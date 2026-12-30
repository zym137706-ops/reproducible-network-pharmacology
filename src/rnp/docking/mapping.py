"""SDF-to-PDBQT atom mapping for one prepared ligand conformer (M3.3.3).

Scope: a pure library that builds the atom-mapping record for ONE written PDBQT
(:class:`rnp.docking.pdbqt.LigandPdbqt`) of one prepared ligand conformer
(:class:`rnp.docking.ligand.LigandPreparation`), entirely in memory. It reads the recorded
SD-file bytes again, re-derives the Meeko setup facts through
:func:`rnp.docking.pdbqt.read_setup_facts`, cross-checks them against the REMARK facts the
writer recorded, and produces one mapping row per SDF atom. Nothing is written to disk, no
reconstruction is performed and no scientific claim is made: a built mapping means the
correspondence between source, SDF and PDBQT atoms was derived and cross-checked, not that
the ligand binds or that any mechanism was validated.

Roles and origins (see ``schemas/dock_atom_mapping.schema.json``): every row has exactly one
of the five roles in :data:`ROLES`; a retained hydrogen is a PDBQT atom with its own
``pdbqt_atom_index``, a merged hydrogen repeats its owner's index, and polar means the AD4
atom type starts with ``HD`` or ``HS``. The four origins in :data:`MAPPING_ORIGINS` say where
each atom's identity comes from.

Source atoms and correspondence decisions (first-version contract, confirmed with the
researcher):

* Registered structure: the selected fragment keeps the original SMILES atom positions.
  Heavy atoms retain input order through fragment selection and AddHs. Explicit hydrogen
  positions are allocated in source order within each parent, with equivalent source
  hydrogens retaining their full class. Canonical SMILES verifies graph identity only.
* Frozen control: the caller passes the ``_chem_comp_atom`` rows of the control component in
  table order as ``source_atoms`` (the M3.3.6 integration wires this). The prepared SDF
  molecule is built from that same table, so the mapping requires exactly one SDF atom per
  table row with the same element at every position and refuses otherwise (a component whose
  hydrogens are not all modelled has fewer SDF atoms and is refused here as out of scope).
  Heavy-atom rows then carry the mmCIF ``atom_id`` of their row, and a hydrogen row's source
  identity is the row at its SDF position.
* Equivalent hydrogens: only among source hydrogens. Two SDF hydrogens are equivalent when
  both are source hydrogens, share the parent heavy atom and share a symmetry rank
  (``chem.symmetry_ranks`` of the SDF molecule). A class with one member becomes a plain
  ``source_hydrogen`` row. A class with k > 1 members becomes ``equivalent_hydrogen`` rows
  carrying the whole class in ``equivalent_source_atom_ids``; because this tree verifies a
  unique positional correspondence (registered: SDF order equals the hydrogenated source
  graph order; control: SDF order equals the table order), every such row ALSO carries its
  own ``source_atom_index``/``source_atom_id``. The schema allows both forms; this module
  always uses the positional form.

Record seam: a complete schema-valid ``prepared`` mapping record can only exist once
M3.3.4/M3.3.5 supply the reconstruction evidence (the molecule rebuilt from the PDBQT
compared against the SDF). :func:`build_atom_mapping` therefore returns an
:class:`AtomMapping` whose ``record`` is ``None``; ``AtomMapping.record_with`` takes that
externally produced reconstruction mapping, requires every boolean check to pass and both
coordinate values to be present (as the schema does for ``prepared``), and returns the
validated ``prepared`` record. When the cross-check instead blocks the conformer,
``AtomMapping.blocked_record`` takes the declared (possibly partial) reconstruction and the
blocking reason codes and returns the validated ``blocked`` record. Input problems (a
preparation or PDBQT result that does not belong together, tampered REMARK facts, a control
without ``source_atoms``, a source graph that cannot be matched, reconstruction evidence
that fails, unusable blocking evidence) raise :class:`InputError`; the mapping builder
itself never invents a ``blocked`` record on its own.
"""

from __future__ import annotations

import copy
import hashlib
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, fields
from typing import Any

from ..config import load_schema, validate_document
from ..errors import ConfigError, InputError
from ..structures import chem
from . import pdbqt as pdbqt_module
from ._atom_counts import atom_count_problems
from .ligand import LigandPreparation, record_snapshot_sha256
from .links import RECORD_SCHEMAS
from .pdbqt import PREPARATION_FIELDS, WRITER_CONSTANTS, LigandPdbqt
from .protocol import validate_protocol

SCHEMA_NAME = "dock_atom_mapping"
assert SCHEMA_NAME in RECORD_SCHEMAS

ROLE_HEAVY = "heavy"
ROLE_RETAINED_POLAR_HYDROGEN = "retained_polar_hydrogen"
ROLE_RETAINED_NONPOLAR_HYDROGEN = "retained_nonpolar_hydrogen"
ROLE_MERGED_POLAR_HYDROGEN = "merged_polar_hydrogen"
ROLE_MERGED_NONPOLAR_HYDROGEN = "merged_nonpolar_hydrogen"

#: The five roles every mapping row has exactly one of.
ROLES = (
    ROLE_HEAVY,
    ROLE_RETAINED_POLAR_HYDROGEN,
    ROLE_RETAINED_NONPOLAR_HYDROGEN,
    ROLE_MERGED_POLAR_HYDROGEN,
    ROLE_MERGED_NONPOLAR_HYDROGEN,
)
_RETAINED_ROLES = (ROLE_HEAVY, ROLE_RETAINED_POLAR_HYDROGEN, ROLE_RETAINED_NONPOLAR_HYDROGEN)
_MERGED_ROLES = (ROLE_MERGED_POLAR_HYDROGEN, ROLE_MERGED_NONPOLAR_HYDROGEN)

ORIGIN_ADDED_HYDROGEN = "added_hydrogen"
ORIGIN_EQUIVALENT_HYDROGEN = "equivalent_hydrogen"
ORIGIN_SOURCE_HEAVY_ATOM = "source_heavy_atom"
ORIGIN_SOURCE_HYDROGEN = "source_hydrogen"

#: The four origins a mapping row's identity can have.
MAPPING_ORIGINS = (
    ORIGIN_ADDED_HYDROGEN,
    ORIGIN_EQUIVALENT_HYDROGEN,
    ORIGIN_SOURCE_HEAVY_ATOM,
    ORIGIN_SOURCE_HYDROGEN,
)

#: Origins that identify a source hydrogen (as opposed to a source heavy atom or an added one).
SOURCE_HYDROGEN_ORIGINS = frozenset({ORIGIN_EQUIVALENT_HYDROGEN, ORIGIN_SOURCE_HYDROGEN})

#: Deterministic source-atom identity prefix for a registered structure.
SOURCE_ID_PREFIX = "idx:"

_HYDROGEN_ELEMENT = "H"
_POLAR_HYDROGEN_PREFIXES = ("HD", "HS")
_RECONSTRUCTION_BOOLEANS = (
    "heavy_atom_graph_match",
    "bond_orders_match",
    "aromaticity_match",
    "formal_charges_match",
    "partial_charges_valid",
    "stereo_match",
    "atom_counts_match",
)
_RECONSTRUCTION_NUMBERS = (
    "max_coordinate_deviation_angstrom",
    "declared_coordinate_tolerance_angstrom",
)


@dataclass(frozen=True)
class AtomMapping:
    """The built atom mapping of one prepared ligand conformer (M3.3.3).

    ``record`` is ``None``: a complete schema-valid ``prepared`` mapping record requires the
    reconstruction evidence of M3.3.4/M3.3.5, which this builder does not fabricate.
    ``record_with(reconstruction)`` is the seam that returns the validated ``prepared``
    record once that evidence exists, and ``blocked_record(reconstruction, reason_codes)``
    is the seam that returns the validated ``blocked`` record when the cross-check blocks
    the conformer instead. The other fields expose the mapping part as built:
    ``mapping`` rows in SDF order, ``forward`` (``sdf_to_pdbqt``), ``reverse``
    (``pdbqt_to_sdf``), the REMARK facts (``remarks``), the eight atom counts (``counts``),
    the file references (``files``) and deterministic ``notes``.
    ``coordinate_tolerance_angstrom`` is the protocol's
    ``tolerances.prepared_coordinate_angstrom`` and bounds reconstruction evidence.
    """

    record: dict[str, Any] | None
    mapping: tuple[dict[str, Any], ...]
    forward: tuple[dict[str, Any], ...]
    reverse: tuple[dict[str, Any], ...]
    remarks: dict[str, Any]
    counts: dict[str, int]
    files: dict[str, Any]
    ligand_source: dict[str, Any]
    ligand_state_id: str
    conformer_id: str
    protocol_id: str
    coordinate_tolerance_angstrom: float
    notes: tuple[str, ...]

    def record_with(self, reconstruction: Mapping[str, Any]) -> dict[str, Any]:
        """Return the validated ``prepared`` mapping record for ``reconstruction``.

        ``reconstruction`` is the declared comparison of the molecule rebuilt from the PDBQT
        against the prepared SDF (M3.3.4/M3.3.5): exactly the nine schema keys, every boolean
        check true, both coordinate values finite, ``>= 0`` deviation no greater than the
        protocol tolerance, and a ``> 0`` declared tolerance equal to the protocol tolerance.
        Anything else raises :class:`InputError`; a record that still fails its schema or its
        own consistency checks after that is a library bug and raises ``RuntimeError``.
        """
        problems: list[str] = []
        if not isinstance(reconstruction, Mapping):
            raise InputError(
                "reconstruction: expected the declared reconstruction comparison as a mapping",
                details=[f"reconstruction: got {type(reconstruction).__name__}"],
            )
        allowed = set(_RECONSTRUCTION_BOOLEANS) | set(_RECONSTRUCTION_NUMBERS)
        unknown = sorted(set(map(str, reconstruction)) - allowed)
        missing = sorted(allowed - set(map(str, reconstruction)))
        if unknown:
            problems.append(f"reconstruction: unknown key(s) {unknown}")
        if missing:
            problems.append(f"reconstruction: missing key(s) {missing}")
        for field in _RECONSTRUCTION_BOOLEANS:
            value = reconstruction.get(field)
            if value is not True:
                problems.append(
                    f"reconstruction.{field}: {value!r} is not true; a prepared mapping "
                    "record requires every reconstruction check to pass"
                )
        deviation = reconstruction.get("max_coordinate_deviation_angstrom")
        if isinstance(deviation, bool) or not isinstance(deviation, (int, float)):
            problems.append(
                "reconstruction.max_coordinate_deviation_angstrom: "
                f"{deviation!r} is not a number; a prepared mapping record requires it"
            )
        elif not (-float("inf") < deviation < float("inf")):
            problems.append(
                "reconstruction.max_coordinate_deviation_angstrom: "
                f"{deviation!r} is not finite"
            )
        elif deviation < 0:
            problems.append(
                "reconstruction.max_coordinate_deviation_angstrom: "
                f"{deviation!r} is negative"
            )
        elif deviation > self.coordinate_tolerance_angstrom:
            problems.append(
                "reconstruction.max_coordinate_deviation_angstrom: "
                f"{deviation!r} exceeds protocol tolerances.prepared_coordinate_angstrom "
                f"{self.coordinate_tolerance_angstrom!r}"
            )
        tolerance = reconstruction.get("declared_coordinate_tolerance_angstrom")
        if isinstance(tolerance, bool) or not isinstance(tolerance, (int, float)):
            problems.append(
                "reconstruction.declared_coordinate_tolerance_angstrom: "
                f"{tolerance!r} is not a number; a prepared mapping record requires it"
            )
        elif not (-float("inf") < tolerance < float("inf")):
            problems.append(
                "reconstruction.declared_coordinate_tolerance_angstrom: "
                f"{tolerance!r} is not finite"
            )
        elif tolerance <= 0:
            problems.append(
                "reconstruction.declared_coordinate_tolerance_angstrom: "
                f"{tolerance!r} is not greater than zero"
            )
        elif tolerance != self.coordinate_tolerance_angstrom:
            problems.append(
                "reconstruction.declared_coordinate_tolerance_angstrom: "
                f"{tolerance!r} does not match protocol "
                f"tolerances.prepared_coordinate_angstrom "
                f"{self.coordinate_tolerance_angstrom!r}"
            )
        if problems:
            raise InputError(
                "the reconstruction evidence does not support a prepared atom mapping record",
                details=sorted(problems),
            )
        record = {
            "schema_version": "1.0",
            "ligand_source": copy.deepcopy(self.ligand_source),
            "ligand_state_id": self.ligand_state_id,
            "conformer_id": self.conformer_id,
            "protocol_id": self.protocol_id,
            "status": "prepared",
            "files": copy.deepcopy(self.files),
            "atom_counts": dict(self.counts),
            "pdbqt_remarks": copy.deepcopy(self.remarks),
            "mappings": copy.deepcopy([dict(row) for row in self.mapping]),
            "sdf_to_pdbqt": copy.deepcopy([dict(entry) for entry in self.forward]),
            "pdbqt_to_sdf": copy.deepcopy([dict(entry) for entry in self.reverse]),
            "reconstruction": copy.deepcopy(dict(reconstruction)),
            "reason_codes": [],
        }
        try:
            validate_document(record, SCHEMA_NAME, "atom mapping record")
        except ConfigError as error:
            raise RuntimeError(
                "atom mapping record violates dock_atom_mapping.schema.json (library bug): "
                + "; ".join(error.details)
            ) from error
        location = _mapping_location(record)
        count_problems = atom_count_problems(record, location)
        if count_problems:
            raise RuntimeError(
                "atom mapping record fails its own consistency checks (library bug): "
                + "; ".join(count_problems)
            )
        return record

    def blocked_record(
        self,
        reconstruction: Mapping[str, Any] | None,
        reason_codes: Sequence[str],
    ) -> dict[str, Any]:
        """Return the validated ``blocked`` mapping record for blocking evidence.

        ``reason_codes`` is a non-empty sequence of atom-mapping reason codes (duplicates are
        collapsed); the record reports them in alphabetical order. ``reconstruction`` is the
        declared comparison of the molecule rebuilt from the PDBQT against the prepared SDF:
        ``None`` or exactly the nine schema keys. A blocked record may declare each boolean
        check true or false (a real ``bool`` either way), may leave the maximum deviation
        ``None`` when the coordinates could not be compared, and may report any finite
        non-negative deviation -- a failed cross-check is not bounded by the protocol
        tolerance. The declared tolerance is ``None`` or the protocol tolerance. Anything
        else raises :class:`InputError`; a record that still fails its schema or its own
        consistency checks after that is a library bug and raises ``RuntimeError``. When the
        reason codes include ``missing_pdbqt_remark`` the REMARK facts are recorded as
        ``None``, as the schema requires for a mapping built without readable REMARKs.
        """
        if isinstance(reason_codes, (str, bytes, bytearray)) or not isinstance(
            reason_codes, Sequence
        ):
            raise InputError(
                "reason_codes: expected a sequence of atom mapping reason codes",
                details=[f"reason_codes: got {type(reason_codes).__name__}"],
            )
        problems: list[str] = []
        allowed_codes = set(load_schema(SCHEMA_NAME)["$defs"]["reason_code"]["enum"])
        unknown_codes = sorted(set(map(str, reason_codes)) - allowed_codes)
        if unknown_codes:
            problems.append(f"reason_codes: unknown reason code(s) {unknown_codes}")
        if len(reason_codes) == 0:
            problems.append(
                "reason_codes: a blocked mapping record requires at least one reason code"
            )
        if problems:
            raise InputError(
                "the blocking evidence does not support a blocked atom mapping record",
                details=sorted(problems),
            )
        codes = sorted(set(map(str, reason_codes)))
        declared: dict[str, Any] | None
        if reconstruction is None:
            declared = None
        else:
            if not isinstance(reconstruction, Mapping):
                raise InputError(
                    "reconstruction: expected the declared reconstruction comparison as a "
                    "mapping or None",
                    details=[f"reconstruction: got {type(reconstruction).__name__}"],
                )
            allowed_keys = set(_RECONSTRUCTION_BOOLEANS) | set(_RECONSTRUCTION_NUMBERS)
            unknown = sorted(set(map(str, reconstruction)) - allowed_keys)
            missing = sorted(allowed_keys - set(map(str, reconstruction)))
            if unknown:
                problems.append(f"reconstruction: unknown key(s) {unknown}")
            if missing:
                problems.append(f"reconstruction: missing key(s) {missing}")
            for field in _RECONSTRUCTION_BOOLEANS:
                value = reconstruction.get(field)
                if type(value) is not bool:
                    problems.append(
                        f"reconstruction.{field}: {value!r} is not a boolean; a blocked "
                        "mapping record declares each check as true or false"
                    )
            deviation = reconstruction.get("max_coordinate_deviation_angstrom")
            if deviation is not None:
                if isinstance(deviation, bool) or not isinstance(deviation, (int, float)):
                    problems.append(
                        "reconstruction.max_coordinate_deviation_angstrom: "
                        f"{deviation!r} is not a number or None"
                    )
                elif not (-float("inf") < deviation < float("inf")):
                    problems.append(
                        "reconstruction.max_coordinate_deviation_angstrom: "
                        f"{deviation!r} is not finite"
                    )
                elif deviation < 0:
                    problems.append(
                        "reconstruction.max_coordinate_deviation_angstrom: "
                        f"{deviation!r} is negative"
                    )
            tolerance = reconstruction.get("declared_coordinate_tolerance_angstrom")
            if tolerance is not None:
                if isinstance(tolerance, bool) or not isinstance(tolerance, (int, float)):
                    problems.append(
                        "reconstruction.declared_coordinate_tolerance_angstrom: "
                        f"{tolerance!r} is not a number or None"
                    )
                elif not (-float("inf") < tolerance < float("inf")):
                    problems.append(
                        "reconstruction.declared_coordinate_tolerance_angstrom: "
                        f"{tolerance!r} is not finite"
                    )
                elif tolerance <= 0:
                    problems.append(
                        "reconstruction.declared_coordinate_tolerance_angstrom: "
                        f"{tolerance!r} is not greater than zero"
                    )
                elif tolerance != self.coordinate_tolerance_angstrom:
                    problems.append(
                        "reconstruction.declared_coordinate_tolerance_angstrom: "
                        f"{tolerance!r} does not match protocol "
                        f"tolerances.prepared_coordinate_angstrom "
                        f"{self.coordinate_tolerance_angstrom!r}"
                    )
            if problems:
                raise InputError(
                    "the blocking evidence does not support a blocked atom mapping record",
                    details=sorted(problems),
                )
            declared = copy.deepcopy(dict(reconstruction))
        record = {
            "schema_version": "1.0",
            "ligand_source": copy.deepcopy(self.ligand_source),
            "ligand_state_id": self.ligand_state_id,
            "conformer_id": self.conformer_id,
            "protocol_id": self.protocol_id,
            "status": "blocked",
            "files": copy.deepcopy(self.files),
            "atom_counts": dict(self.counts),
            "pdbqt_remarks": (
                None
                if "missing_pdbqt_remark" in codes
                else copy.deepcopy(self.remarks)
            ),
            "mappings": copy.deepcopy([dict(row) for row in self.mapping]),
            "sdf_to_pdbqt": copy.deepcopy([dict(entry) for entry in self.forward]),
            "pdbqt_to_sdf": copy.deepcopy([dict(entry) for entry in self.reverse]),
            "reconstruction": copy.deepcopy(declared) if declared is not None else None,
            "reason_codes": list(codes),
        }
        try:
            validate_document(record, SCHEMA_NAME, "atom mapping record")
        except ConfigError as error:
            raise RuntimeError(
                "atom mapping record violates dock_atom_mapping.schema.json (library bug): "
                + "; ".join(error.details)
            ) from error
        location = _mapping_location(record)
        count_problems = atom_count_problems(record, location)
        if count_problems:
            raise RuntimeError(
                "atom mapping record fails its own consistency checks (library bug): "
                + "; ".join(count_problems)
            )
        return record


def _mapping_location(record: Mapping[str, Any]) -> str:
    """Return the record location the link check uses for atom mapping problems."""
    source = record["ligand_source"]
    identity = (
        source["structure_id"]
        if source["kind"] == "registered_structure"
        else f"frozen_control:{source['pdb_id']}:{source['control_comp_id']}:"
        f"{source['control_label_asym_id']}"
    )
    return f"atom_mapping[{identity}|{record['ligand_state_id']}|{record['conformer_id']}]"


def _verify_element_sequence(
    evidence: Any, expected_elements: Sequence[str], origin: str
) -> None:
    """Refuse unless ``expected_elements`` matches the SDF element sequence position by position."""
    sdf_atoms = evidence.GetNumAtoms()
    if len(expected_elements) != sdf_atoms:
        raise InputError(
            f"{origin} does not reproduce the recorded SDF atom count",
            details=[
                f"{origin}: expected {len(expected_elements)} atom(s), the SDF molecule has "
                f"{sdf_atoms}"
            ],
        )
    mismatches = [
        f"atom {index}: {origin} gives {expected!r}, the SDF molecule gives "
        f"{evidence.GetAtomWithIdx(index).GetSymbol()!r}"
        for index, expected in enumerate(expected_elements)
        if expected != evidence.GetAtomWithIdx(index).GetSymbol()
    ]
    if mismatches:
        more = [f"... {len(mismatches) - 20} more"] if len(mismatches) > 20 else []
        raise InputError(
            f"{origin} does not reproduce the recorded SDF atom order",
            details=mismatches[:20] + more,
        )


def _normalize_symbol(symbol: str) -> str:
    return symbol[:1].upper() + symbol[1:].lower()


def _registered_source_graph(record: Mapping[str, Any]) -> Any:
    """Parse and return the registered source graph recorded with the preparation."""
    source_structure = record.get("source_structure")
    smiles = (
        source_structure.get("smiles") if isinstance(source_structure, Mapping) else None
    )
    if not isinstance(smiles, str) or not smiles:
        raise InputError(
            "ligand preparation record carries no registered state SMILES to derive the "
            "source graph from",
            details=[
                "ligand_preparation.record.source_structure.smiles: must be the registered "
                "state SMILES"
            ],
        )
    try:
        graph = chem.molecule_from_smiles(smiles)
        selected = record.get("selected_fragment_index")
        return graph if selected is None else chem.fragment(graph, selected)
    except (chem.StructureError, ValueError) as exc:
        raise InputError(
            "the registered state SMILES cannot be parsed into the source graph",
            details=[f"ligand_preparation.record.source_structure.smiles: {exc}"],
        ) from exc


def _control_source_atoms(source_atoms: Any) -> list[tuple[str, str]]:
    """Validate the frozen-control component atom table and return normalized rows."""
    if source_atoms is None:
        raise InputError(
            "a frozen control atom mapping requires the component atom table",
            details=[
                "source_atoms: pass the _chem_comp_atom rows of the control component in "
                "table order as (atom_id, type_symbol) pairs; the M3.3.6 integration "
                "provides them from the frozen mmCIF"
            ],
        )
    if isinstance(source_atoms, (str, bytes, bytearray, Mapping)):
        raise InputError(
            "the frozen control source_atoms are not a usable component atom table",
            details=[
                "source_atoms: expected a sequence of (atom_id, type_symbol) pairs, got "
                f"{type(source_atoms).__name__}"
            ],
        )
    problems: list[str] = []
    rows: list[tuple[str, str]] = []
    seen: dict[str, int] = {}
    for position, row in enumerate(source_atoms):
        if isinstance(row, (str, bytes)) or not isinstance(row, Sequence) or len(row) != 2:
            problems.append(
                f"source_atoms.{position}: expected an (atom_id, type_symbol) pair, got "
                f"{row!r}"
            )
            continue
        atom_id, symbol = row
        if not isinstance(atom_id, str) or not atom_id or any(
            character.isspace() for character in atom_id
        ):
            problems.append(
                f"source_atoms.{position}.atom_id: {atom_id!r} must be non-empty text "
                "without whitespace"
            )
        if not isinstance(symbol, str) or not symbol or any(
            character.isspace() for character in symbol
        ):
            problems.append(
                f"source_atoms.{position}.type_symbol: {symbol!r} must be non-empty text "
                "without whitespace"
            )
        else:
            normalized = _normalize_symbol(symbol)
            if normalized == "D":
                problems.append(
                    f"source_atoms.{position}.type_symbol: deuterium is not supported in "
                    "component tables"
                )
        if isinstance(atom_id, str) and atom_id:
            if atom_id in seen:
                problems.append(
                    f"source_atoms.{position}.atom_id: duplicate atom_id {atom_id!r} "
                    f"(first seen at position {seen[atom_id]})"
                )
            else:
                seen[atom_id] = position
        if (
            isinstance(atom_id, str)
            and atom_id
            and isinstance(symbol, str)
            and symbol
            and not any(character.isspace() for character in symbol)
        ):
            rows.append((atom_id, _normalize_symbol(symbol)))
    if rows and all(symbol == _HYDROGEN_ELEMENT for _, symbol in rows):
        problems.append("source_atoms: the component table lists no heavy atom")
    if problems:
        raise InputError(
            "the frozen control source_atoms are not a usable component atom table",
            details=problems,
        )
    return rows


def _source_graph_of(
    record: Mapping[str, Any],
    source_atoms: Any,
    preparation: LigandPreparation | None = None,
) -> tuple[list[str], list[str], list[int], set[int]]:
    """Return (atom ids, elements, heavy positions, hydrogen positions) of the source graph.

    Registered: the state SMILES as parsed, ids ``idx:<position>``. Frozen control: the
    external ``source_atoms`` table must exactly match the ordered ``_chem_comp_atom``
    ``(atom_id, element)`` rows bound to the preparation, and ids are the mmCIF
    ``atom_id`` values.
    """
    kind = record.get("ligand_source", {}).get("kind")
    if kind == "registered_structure":
        source_graph = _registered_source_graph(record)
        elements = [atom.GetSymbol() for atom in source_graph.GetAtoms()]
        atom_count = source_graph.GetNumAtoms()
        ids = [f"{SOURCE_ID_PREFIX}{position}" for position in range(atom_count)]
        heavy = [
            position
            for position in range(atom_count)
            if source_graph.GetAtomWithIdx(position).GetAtomicNum() > 1
        ]
        hydrogens = {
            position for position in range(atom_count) if elements[position] == _HYDROGEN_ELEMENT
        }
        return ids, elements, heavy, hydrogens
    if kind == "frozen_control":
        rows = _control_source_atoms(source_atoms)
        verified = getattr(preparation, "verified_control_source_atoms", None)
        bound = verified() if callable(verified) else None
        if bound is None:
            raise InputError(
                "the frozen control preparation does not bind its component atom table",
                details=[
                    "ligand_preparation.control_source_atoms: expected the ordered "
                    "(id, element) rows parsed from the frozen _chem_comp_atom table; "
                    "prepare the control through prepare_conformer"
                ],
            )
        bound_rows = _control_source_atoms(bound)
        if rows != bound_rows:
            details: list[str] = []
            if len(rows) != len(bound_rows):
                details.append(
                    f"source_atoms: provided {len(rows)} row(s), but the preparation "
                    f"binds {len(bound_rows)} _chem_comp_atom row(s)"
                )
            differences = [
                f"source_atoms[{position}]: provided {provided!r}, but the preparation "
                f"binds {expected!r} from the frozen _chem_comp_atom table"
                for position, (provided, expected) in enumerate(
                    zip(rows, bound_rows, strict=False)
                )
                if provided != expected
            ]
            details.extend(differences[:20])
            if len(differences) > 20:
                details.append(f"... {len(differences) - 20} more difference(s)")
            raise InputError(
                "source_atoms does not match the frozen control _chem_comp_atom table",
                details=details,
            )
        elements = [symbol for _, symbol in bound_rows]
        atom_count = len(bound_rows)
        ids = [atom_id for atom_id, _ in bound_rows]
        heavy = [
            position for position in range(atom_count) if elements[position] != _HYDROGEN_ELEMENT
        ]
        hydrogens = {
            position for position in range(atom_count) if elements[position] == _HYDROGEN_ELEMENT
        }
        return ids, elements, heavy, hydrogens
    raise InputError(
        "ligand_source.kind is not supported by the atom mapping builder",
        details=[
            f"ligand_preparation.record.ligand_source.kind: {kind!r}; expected "
            "'registered_structure' or 'frozen_control'"
        ],
    )


def build_atom_mapping(
    protocol: Any,
    preparation: LigandPreparation,
    pdbqt: LigandPdbqt,
    *,
    source_atoms: Sequence[tuple[str, str]] | None = None,
    directory: str = "mappings",
    pdbqt_path: str | None = None,
) -> AtomMapping:
    """Build the SDF-to-PDBQT atom mapping of one prepared ligand conformer.

    ``preparation`` must be the untouched return value of
    :func:`rnp.docking.ligand.prepare_conformer` under exactly ``protocol``, and ``pdbqt``
    must be a ``written`` result that :func:`rnp.docking.pdbqt.write_ligand_pdbqt` produced
    for the same preparation under the same protocol (same 14 Meeko settings plus writer
    constants). For a frozen control, ``source_atoms`` must carry the ``_chem_comp_atom``
    rows of the control component in table order. The returned :class:`AtomMapping` exposes
    the mapping; call ``AtomMapping.record_with`` with the M3.3.4/M3.3.5 reconstruction
    evidence to obtain the complete ``prepared`` record. Nothing is written to disk.
    """
    protocol_id_value = validate_protocol(protocol)
    missing = object()

    def display(value: Any) -> str:
        return "<missing>" if value is missing else repr(value)

    def strict_equal(left: Any, right: Any) -> bool:
        if type(left) is not type(right):
            return False
        if type(left) is dict:
            return (
                len(left) == len(right)
                and all(type(key) is str and key in right for key in left)
                and all(strict_equal(left[key], right[key]) for key in left)
            )
        if type(left) in (list, tuple):
            return len(left) == len(right) and all(
                strict_equal(left_item, right_item)
                for left_item, right_item in zip(left, right, strict=True)
            )
        return left == right

    record = getattr(preparation, "record", None)
    if not isinstance(record, Mapping):
        raise InputError(
            "ligand preparation carries no record to bind against",
            details=[
                "ligand_preparation.record: expected a mapping, got "
                f"{type(record).__name__}"
            ],
        )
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
    if record.get("protocol_id") != protocol_id_value:
        raise InputError(
            "ligand preparation was recorded under a different protocol",
            details=[
                f"ligand_preparation.record.protocol_id: {record.get('protocol_id')!r}",
                f"protocol: this protocol derives {protocol_id_value!r}",
                "the atom mapping must be built from a conformer prepared under this protocol",
            ],
        )
    if not isinstance(pdbqt, LigandPdbqt):
        raise InputError(
            "pdbqt: expected the LigandPdbqt returned by write_ligand_pdbqt",
            details=[f"pdbqt: got {type(pdbqt).__name__}"],
        )
    status = getattr(pdbqt, "status", missing)
    if type(status) is not str or status != "written":
        raise InputError(
            f"the PDBQT result status is {display(status)}; an atom mapping can only be "
            "built from a written PDBQT",
            details=[
                "pdbqt.status: a blocked result carries no PDBQT atoms to map; the mapping "
                "builder does not produce blocked records"
            ],
        )
    expected_settings = {
        **{field: protocol["preparation"]["meeko"][field] for field in PREPARATION_FIELDS},
        **dict(WRITER_CONSTANTS),
    }
    actual_settings = getattr(pdbqt, "meeko_settings", missing)
    if not strict_equal(actual_settings, expected_settings):
        raise InputError(
            "the PDBQT result was not written under this protocol",
            details=[
                "pdbqt.meeko_settings: the 14 Meeko settings and writer constants of this "
                f"protocol are {expected_settings!r}, but the PDBQT result carries "
                f"{display(actual_settings)}"
            ],
        )
    ligand_state_id_value = record.get("ligand_state_id", missing)
    conformer_id_value = record.get("conformer_id", missing)
    identity_problems: list[str] = []
    if type(ligand_state_id_value) is not str or not ligand_state_id_value:
        identity_problems.append(
            "ligand_preparation.record.ligand_state_id: expected non-empty text, got "
            f"{display(ligand_state_id_value)}"
        )
    if type(conformer_id_value) is not str or not conformer_id_value:
        identity_problems.append(
            "ligand_preparation.record.conformer_id: expected non-empty text, got "
            f"{display(conformer_id_value)}"
        )
    if identity_problems:
        raise InputError("ligand preparation record is not consistent", details=identity_problems)
    outputs = record.get("outputs")
    sdf_output = outputs.get("ligand_sdf") if isinstance(outputs, Mapping) else None
    if not isinstance(sdf_output, Mapping) or type(sdf_output.get("sha256")) is not str:
        raise InputError(
            "ligand preparation record has no ligand_sdf output to bind against",
            details=["ligand_preparation.record.outputs.ligand_sdf: must be a file reference"],
        )
    name = f"{ligand_state_id_value}_{conformer_id_value}"
    files = getattr(preparation, "files", None)
    sdf = files.get("ligand_sdf") if isinstance(files, Mapping) else None
    if not isinstance(sdf, bytes):
        raise InputError(
            f"ligand {name}: the preparation carries no recorded ligand_sdf bytes",
            details=[
                "ligand_preparation.files.ligand_sdf: expected the recorded SD-file bytes, "
                f"got {type(sdf).__name__ if sdf is not None else 'nothing'}"
            ],
        )
    recorded_sha256 = sdf_output["sha256"]
    actual_sha256 = hashlib.sha256(sdf).hexdigest()
    if actual_sha256 != recorded_sha256:
        raise InputError(
            f"ligand {name}: the recorded SD-file bytes do not match the recorded hash",
            details=[
                f"outputs.ligand_sdf.sha256: recorded {recorded_sha256!r}, "
                f"ligand_preparation.files.ligand_sdf hashes to {actual_sha256!r}"
            ],
        )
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
            f"ligand {name}: the recorded SD file does not round-trip through the toolkit",
            details=[f"outputs.ligand_sdf: the toolkit failed: {exc}"],
        ) from exc
    if round_trip != sdf:
        raise InputError(
            f"ligand {name}: the recorded SD file does not round-trip through the toolkit; "
            "the environment is not reproducible",
            details=[
                "outputs.ligand_sdf: the toolkit re-serializes the molecule read back from "
                "the recorded SD file to different bytes"
            ],
        )

    pdbqt_bytes = getattr(pdbqt, "pdbqt", None)
    if type(pdbqt_bytes) is not bytes or not pdbqt_bytes:
        raise InputError("pdbqt.pdbqt: expected non-empty PDBQT bytes")
    if hashlib.sha256(pdbqt_bytes).hexdigest() != getattr(pdbqt, "sha256", None):
        raise InputError("pdbqt.sha256: does not match the supplied PDBQT bytes")

    path_pattern = load_schema(SCHEMA_NAME)["$defs"]["relative_path"]["pattern"]
    if not isinstance(directory, str) or re.fullmatch(path_pattern, directory) is None:
        raise InputError(
            "directory must match the record relative_path pattern",
            details=[
                f"directory: {directory!r}",
                f"expected pattern {path_pattern!r}",
            ],
        )
    if pdbqt_path is not None and (
        not isinstance(pdbqt_path, str) or re.fullmatch(path_pattern, pdbqt_path) is None
    ):
        raise InputError(
            "pdbqt_path must match the record relative_path pattern",
            details=[
                f"pdbqt_path: {pdbqt_path!r}",
                f"expected pattern {path_pattern!r}",
            ],
        )
    pdbqt_file_path = pdbqt_path if pdbqt_path is not None else f"{directory}/{name}.pdbqt"
    sdf_path = sdf_output.get("path", missing)
    if type(sdf_path) is not str or re.fullmatch(path_pattern, sdf_path) is None:
        raise InputError(
            "the ligand SDF path must match the record relative_path pattern",
            details=[
                f"ligand_preparation.record.outputs.ligand_sdf.path: {display(sdf_path)}",
                f"expected pattern {path_pattern!r}",
            ],
        )
    if pdbqt_file_path == sdf_path:
        raise InputError(
            f"ligand {name}: the ligand PDBQT path conflicts with the ligand SDF path",
            details=[
                f"files.ligand_sdf.path: {sdf_path!r}",
                f"files.ligand_pdbqt.path: {pdbqt_file_path!r}",
                "the two output files must use distinct relative paths",
            ],
        )

    binding_expected = {
        "protocol_id": protocol_id_value,
        "ligand_state_id": ligand_state_id_value,
        "conformer_id": conformer_id_value,
        "sdf_sha256": recorded_sha256,
    }

    # Reject malformed pairs before iterating or indexing caller-owned fields. Preserve
    # atom-specific diagnostics for well-formed pairs that disagree with the setup.
    remarks = getattr(pdbqt, "remarks", None)
    if type(remarks) is not dict:
        raise InputError("pdbqt.remarks: expected parsed REMARK facts")
    for field in ("smiles_idx", "index_map", "h_parent"):
        pairs = remarks.get(field)
        if type(pairs) is not list:
            raise InputError(
                f"ligand {name}: the PDBQT result carries malformed REMARK facts",
                details=[
                    f"pdbqt.remarks.{field}: expected a list of integer pairs, got "
                    f"{type(pairs).__name__}"
                ],
            )
        for position, pair in enumerate(pairs):
            if (
                type(pair) is not list
                or len(pair) != 2
                or any(type(value) is not int for value in pair)
            ):
                raise InputError(
                    f"ligand {name}: the PDBQT result carries malformed REMARK facts",
                    details=[
                        f"pdbqt.remarks.{field}[{position}]: expected [int, int], got "
                        f"{display(pair)}"
                    ],
                )

    binding_errors = [
        f"pdbqt.{field}: expected {expected!r}, got {getattr(pdbqt, field, None)!r}"
        for field, expected in binding_expected.items()
        if getattr(pdbqt, field, None) != expected
    ]
    try:
        replayed = pdbqt_module.write_ligand_pdbqt(protocol, preparation)
    except InputError:
        raise
    except Exception as exc:
        raise InputError(f"write_ligand_pdbqt replay failed: {exc}") from exc
    if replayed.status != "written":
        raise InputError("write_ligand_pdbqt replay blocked", details=list(replayed.notes))

    # Compare every field, including exact bytes. Never derive index bounds from untrusted
    # counts. Report nested fields without dumping the PDBQT or molecular data.
    differences = []
    for descriptor in fields(LigandPdbqt):
        key = descriptor.name
        actual = getattr(pdbqt, key, missing)
        expected = getattr(replayed, key)
        if strict_equal(actual, expected):
            continue
        if type(actual) is dict and type(expected) is dict:
            differences.extend(
                f"pdbqt.{key}.{subkey}" for subkey in sorted(expected)
                if not strict_equal(actual.get(subkey, missing), expected[subkey])
            )
            if actual.keys() - expected.keys():
                differences.append(f"pdbqt.{key}: unexpected fields")
        else:
            differences.append(f"pdbqt.{key}")

    sdf_atoms = evidence.GetNumAtoms()
    pdbqt_atoms = replayed.atom_counts["pdbqt_atoms"]
    facts = pdbqt_module.read_setup_facts(protocol, preparation)

    # --- cross-check the REMARK facts against the setup facts ----------------------------------
    pdbqt_index_by_input: dict[int, int] = {}
    for position, pair in enumerate(remarks["index_map"]):
        input_index = int(pair[0]) - 1
        serial = int(pair[1]) - 1
        if not 0 <= input_index < sdf_atoms:
            raise InputError(
                "REMARK INDEX MAP names an input atom outside the recorded evidence",
                details=[
                    f"REMARK INDEX MAP pair {position}: input atom index {input_index} is "
                    f"outside 0..{sdf_atoms - 1}"
                ],
            )
        if input_index in pdbqt_index_by_input:
            raise InputError(
                "REMARK INDEX MAP names an input atom twice",
                details=[
                    f"REMARK INDEX MAP pair {position}: input atom {input_index} was already "
                    f"mapped to PDBQT atom {pdbqt_index_by_input[input_index]}"
                ],
            )
        pdbqt_index_by_input[input_index] = serial
    for atom in facts.atoms:
        if atom.is_merged:
            if atom.index in pdbqt_index_by_input:
                raise InputError(
                    "REMARK INDEX MAP and the Meeko setup disagree",
                    details=[
                        f"REMARK INDEX MAP: input atom {atom.index} maps to PDBQT atom "
                        f"{pdbqt_index_by_input[atom.index]}, but the setup merged this "
                        "hydrogen (is_ignore), so it is not a PDBQT atom"
                    ],
                )
            continue
        if atom.index not in pdbqt_index_by_input:
            raise InputError(
                "REMARK INDEX MAP and the Meeko setup disagree",
                details=[
                    f"REMARK INDEX MAP: the setup keeps input atom {atom.index} "
                    f"(type {atom.ad4_atom_type!r}), but the REMARK carries no pair for it"
                ],
            )
        if not 0 <= pdbqt_index_by_input[atom.index] < pdbqt_atoms:
            raise InputError(
                "REMARK INDEX MAP names a PDBQT atom outside the written PDBQT",
                details=[
                    f"REMARK INDEX MAP: input atom {atom.index} maps to PDBQT atom "
                    f"{pdbqt_index_by_input[atom.index]}, outside 0..{pdbqt_atoms - 1}"
                ],
            )
    smiles_idx_pairs = [(int(pair[0]), int(pair[1])) for pair in remarks["smiles_idx"]]
    for atom in facts.atoms:
        if atom.is_hydrogen:
            continue
        smiles_index = facts.smiles_order[atom.index]
        if smiles_index is None:
            raise InputError(
                "the Meeko setup gives a heavy atom without a SMILES index",
                details=[
                    f"setup.smiles_order: input atom {atom.index} (element "
                    f"{evidence.GetAtomWithIdx(atom.index).GetSymbol()!r}) is absent from "
                    "the setup SMILES order"
                ],
            )
        serials = [pair[1] for pair in smiles_idx_pairs if pair[0] == smiles_index]
        if len(serials) != 1:
            raise InputError(
                "REMARK SMILES IDX and the Meeko setup disagree",
                details=[
                    f"REMARK SMILES IDX: expected exactly one pair for SMILES atom "
                    f"{smiles_index} (input atom {atom.index}), found {len(serials)}"
                ],
            )
        if serials[0] - 1 != pdbqt_index_by_input[atom.index]:
            raise InputError(
                "REMARK SMILES IDX and the Meeko setup disagree",
                details=[
                    f"REMARK SMILES IDX: SMILES atom {smiles_index} maps to PDBQT atom "
                    f"{serials[0]}, but input atom {atom.index} maps to PDBQT atom "
                    f"{pdbqt_index_by_input[atom.index] + 1} via INDEX MAP"
                ],
            )
    retained = [atom for atom in facts.atoms if atom.is_hydrogen and not atom.is_merged]
    h_parent_pairs = [(int(pair[0]), int(pair[1])) for pair in remarks["h_parent"]]
    child_serials = sorted(pair[1] for pair in h_parent_pairs)
    expected_children = sorted(pdbqt_index_by_input[atom.index] + 1 for atom in retained)
    if child_serials != expected_children:
        raise InputError(
            "REMARK H PARENT and the Meeko setup disagree",
            details=[
                f"REMARK H PARENT: the child serials must be exactly the retained hydrogen "
                f"atoms {expected_children} (1-based); found {child_serials}"
            ],
        )
    for atom in retained:
        serial = pdbqt_index_by_input[atom.index] + 1
        parents = [pair[0] for pair in h_parent_pairs if pair[1] == serial]
        parent = facts.atoms[atom.parent_index]
        expected_parent = facts.smiles_order[parent.index]
        if len(parents) != 1 or expected_parent is None or parents[0] != expected_parent:
            raise InputError(
                "REMARK H PARENT and the Meeko setup disagree",
                details=[
                    f"REMARK H PARENT: hydrogen PDBQT atom {serial} (input atom "
                    f"{atom.index}) must name parent SMILES atom {expected_parent!r} "
                    f"(input atom {parent.index}); found {parents}"
                ],
            )
    setup_types = sorted({atom.ad4_atom_type for atom in facts.atoms if not atom.is_merged})
    if list(replayed.atom_types or ()) != setup_types:
        raise InputError(
            "the PDBQT atom types disagree with the Meeko setup",
            details=[
                f"pdbqt.atom_types: the written PDBQT carries {list(replayed.atom_types or ())!r}, "
                f"but the setup atoms kept by Meeko carry {setup_types!r}"
            ],
        )

    if binding_errors:
        raise InputError(
            "the PDBQT result is not bound to this preparation and protocol",
            details=binding_errors,
        )
    if differences:
        raise InputError(
            f"ligand {name}: PDBQT result differs from write_ligand_pdbqt replay",
            details=differences,
        )
    pdbqt = replayed
    counts_reported = replayed.atom_counts
    remarks = replayed.remarks

    # --- source graph and heavy-atom correspondence ---------------------------------------------
    source_ids, source_elements, source_heavy, _ = _source_graph_of(
        record, source_atoms, preparation
    )
    source_atom_count = len(source_elements)
    smiles_index_to_atom: dict[int, int] = {}
    for index in range(sdf_atoms):
        smiles_index = facts.smiles_order[index]
        if smiles_index is None:
            continue
        if smiles_index in smiles_index_to_atom:
            raise InputError(
                "the Meeko setup SMILES order claims one SMILES atom for two input atoms",
                details=[
                    f"setup.smiles_order: input atoms {smiles_index_to_atom[smiles_index]} "
                    f"and {index} both carry SMILES index {smiles_index}"
                ],
            )
        smiles_index_to_atom[smiles_index] = index
    is_registered = record.get("ligand_source", {}).get("kind") == "registered_structure"
    notes: list[str] = []
    if is_registered:
        source_graph = _registered_source_graph(record)
        try:
            meeko_molecule = chem.molecule_from_smiles(remarks["smiles"])
        except chem.StructureError as exc:
            raise InputError(
                "REMARK SMILES cannot be parsed into the Meeko SMILES graph",
                details=[f"pdbqt.remarks.smiles: {remarks['smiles']!r}: {exc}"],
            ) from exc
        if source_atom_count != len(smiles_index_to_atom):
            raise InputError(
                "the source graph cannot be matched: the Meeko SMILES order does not cover "
                "it",
                details=[
                    f"setup.smiles_order: {len(smiles_index_to_atom)} SMILES atom(s) versus "
                    f"{source_atom_count} source atom(s); the atom mapping needs a graph "
                    "match (M3.3.4/M3.3.5 territory beyond this builder's scope otherwise)"
                ],
            )
        try:
            hydrogenated = chem.with_hydrogens(source_graph)
            hydrogenated_elements = [atom.GetSymbol() for atom in hydrogenated.GetAtoms()]
        except chem.StructureError as exc:
            raise InputError(
                "the source graph cannot be matched: hydrogens cannot be added",
                details=[f"source graph: the toolkit failed: {exc}"],
            ) from exc
        _verify_element_sequence(evidence, hydrogenated_elements, "source graph with hydrogens")
        try:
            evidence_smiles = chem.canonical_smiles(evidence)
            source_smiles = chem.canonical_smiles(source_graph)
            meeko_smiles = chem.canonical_smiles(meeko_molecule)
        except chem.StructureError as exc:
            raise InputError(
                "the source graph cannot be matched: the canonical SMILES cannot be written",
                details=[f"source graph: the toolkit failed: {exc}"],
            ) from exc
        if meeko_smiles != source_smiles:
            raise InputError(
                "the source graph cannot be matched: REMARK SMILES describes a different "
                "molecule than the source graph",
                details=[
                    f"source graph canonical SMILES: {source_smiles!r}",
                    f"REMARK SMILES canonical form: {meeko_smiles!r}",
                ],
            )
        if evidence_smiles != source_smiles:
            raise InputError(
                "the source graph cannot be matched: the canonical SMILES of the prepared "
                "SDF molecule differs from the source graph",
                details=[
                    f"source graph canonical SMILES: {source_smiles!r}",
                    f"prepared SDF canonical SMILES: {evidence_smiles!r}",
                ],
            )
        # Ranks can permute symmetric atoms. The preparation pipeline preserves the
        # selected heavy-atom order, so use positions from the original explicit parse.
        try:
            heavy_positions, explicit = chem.source_atom_positions(
                record["source_structure"]["smiles"], record.get("selected_fragment_index")
            )
        except chem.StructureError as exc:
            raise InputError(f"source_structure.smiles: {exc}") from exc
        if len(heavy_positions) != len(source_heavy):
            raise InputError("source_structure.smiles: selected heavy atom count mismatch")
        source_position_by_sdf = dict(zip(source_heavy, heavy_positions, strict=True))
        candidates: dict[int, list[int]] = {}
        for atom in facts.atoms:
            if atom.is_hydrogen:
                parent = source_position_by_sdf[atom.parent_index]
                candidates.setdefault(parent, []).append(atom.index)
        for parent, origins in explicit.items():
            children = candidates.get(parent, [])
            if len(origins) > len(children):
                raise InputError(f"source atom {parent}: too few SDF hydrogens")
            source_position_by_sdf.update(zip(children[:len(origins)], origins, strict=True))
        ids_by_sdf = {
            i: f"{SOURCE_ID_PREFIX}{position}" for i, position in source_position_by_sdf.items()
        }
        notes.append(
            f"source graph: registered state SMILES parsed by the toolkit "
            f"({len(ids_by_sdf)} atom(s), {len(source_heavy)} heavy)"
        )
    else:
        _verify_element_sequence(evidence, source_elements, "frozen control source_atoms")
        source_position_by_sdf = {i: i for i in range(sdf_atoms)}
        ids_by_sdf = dict(enumerate(source_ids))

    # --- hydrogen correspondence and equivalence -------------------------------------------------
    try:
        ranks = chem.symmetry_ranks(evidence)
    except chem.StructureError as exc:
        raise InputError(
            f"ligand {name}: the symmetry ranks of the prepared molecule cannot be computed",
            details=[f"outputs.ligand_sdf: the toolkit failed: {exc}"],
        ) from exc
    source_hydrogen_sdf = {
        index for index in source_position_by_sdf if facts.atoms[index].is_hydrogen
    }
    equivalence_groups: dict[tuple[int, int], list[int]] = {}
    for index in sorted(source_hydrogen_sdf):
        equivalence_groups.setdefault((facts.atoms[index].parent_index, ranks[index]), []).append(
            index
        )
    equivalent_ids: dict[int, list[str]] = {}
    for members in equivalence_groups.values():
        if len(members) > 1:
            ids = sorted(ids_by_sdf[index] for index in members)
            for index in members:
                equivalent_ids[index] = ids
    if any(len(members) > 1 for members in equivalence_groups.values()):
        notes.append(
            "equivalent source hydrogen classes: "
            f"{sum(1 for members in equivalence_groups.values() if len(members) > 1)} "
            "(rows carry the whole class and their positional source identity)"
        )

    # --- rows, counts and indexes ---------------------------------------------------------------
    rows: list[dict[str, Any]] = []
    for index in range(sdf_atoms):
        atom = facts.atoms[index]
        element = evidence.GetAtomWithIdx(index).GetSymbol()
        if not atom.is_hydrogen:
            position = source_position_by_sdf[index]
            rows.append(
                {
                    "source_atom_index": position,
                    "source_atom_id": ids_by_sdf[index],
                    "equivalent_source_atom_ids": None,
                    "sdf_atom_index": index,
                    "pdbqt_atom_index": pdbqt_index_by_input[index],
                    "element": element,
                    "role": ROLE_HEAVY,
                    "mapping_origin": ORIGIN_SOURCE_HEAVY_ATOM,
                    "owner_sdf_atom_index": None,
                    "ad4_atom_type": atom.ad4_atom_type,
                }
            )
            continue
        polar = atom.ad4_atom_type.startswith(_POLAR_HYDROGEN_PREFIXES)
        if atom.is_merged:
            role = ROLE_MERGED_POLAR_HYDROGEN if polar else ROLE_MERGED_NONPOLAR_HYDROGEN
            pdbqt_atom_index = pdbqt_index_by_input[atom.parent_index]
        else:
            role = ROLE_RETAINED_POLAR_HYDROGEN if polar else ROLE_RETAINED_NONPOLAR_HYDROGEN
            pdbqt_atom_index = pdbqt_index_by_input[index]
        if index in source_hydrogen_sdf:
            if index in equivalent_ids:
                origin = ORIGIN_EQUIVALENT_HYDROGEN
                equivalents: list[str] | None = equivalent_ids[index]
            else:
                origin = ORIGIN_SOURCE_HYDROGEN
                equivalents = None
            source_index: int | None = source_position_by_sdf[index]
            source_id: str | None = ids_by_sdf[index]
        else:
            origin = ORIGIN_ADDED_HYDROGEN
            equivalents = None
            source_index = None
            source_id = None
        rows.append(
            {
                "source_atom_index": source_index,
                "source_atom_id": source_id,
                "equivalent_source_atom_ids": list(equivalents) if equivalents else None,
                "sdf_atom_index": index,
                "pdbqt_atom_index": pdbqt_atom_index,
                "element": element,
                "role": role,
                "mapping_origin": origin,
                "owner_sdf_atom_index": atom.parent_index,
                "ad4_atom_type": atom.ad4_atom_type,
            }
        )
    heavy_row_count = sum(1 for row in rows if row["role"] == ROLE_HEAVY)
    retained_polar_count = sum(
        1 for row in rows if row["role"] == ROLE_RETAINED_POLAR_HYDROGEN
    )
    retained_nonpolar_count = sum(
        1 for row in rows if row["role"] == ROLE_RETAINED_NONPOLAR_HYDROGEN
    )
    merged_count = sum(1 for row in rows if row["role"] in _MERGED_ROLES)
    counts = {
        "source_heavy_atoms": heavy_row_count,
        "sdf_atoms": len(rows),
        "sdf_heavy_atoms": heavy_row_count,
        "pdbqt_atoms": len(
            {row["pdbqt_atom_index"] for row in rows if row["role"] in _RETAINED_ROLES}
        ),
        "pdbqt_heavy_atoms": heavy_row_count,
        "pdbqt_polar_hydrogens": retained_polar_count,
        "pdbqt_nonpolar_hydrogens": retained_nonpolar_count,
        "merged_hydrogens": merged_count,
    }
    count_mismatches = [
        f"atom_counts.{field}: the rows give {expected}, the PDBQT result reports "
        f"{counts_reported[field]}"
        for field, expected in counts.items()
        if field in counts_reported and counts_reported[field] != expected
    ]
    if count_mismatches:
        raise InputError(
            "the mapping rows disagree with the PDBQT result atom counts",
            details=count_mismatches,
        )
    forward = tuple(
        {
            "sdf_atom_index": row["sdf_atom_index"],
            "pdbqt_atom_index": row["pdbqt_atom_index"],
            "role": row["role"],
        }
        for row in rows
    )
    primary: dict[int, dict[str, Any]] = {}
    merged_by_pdbqt: dict[int, list[int]] = {}
    for row in rows:
        if row["role"] in _RETAINED_ROLES:
            primary[row["pdbqt_atom_index"]] = row
        else:
            merged_by_pdbqt.setdefault(row["pdbqt_atom_index"], []).append(row["sdf_atom_index"])
    if sorted(primary) != list(range(counts["pdbqt_atoms"])):
        raise InputError(
            "the mapping rows do not cover every PDBQT atom exactly once",
            details=[
                f"pdbqt_atom_index: covered {sorted(primary)}, expected "
                f"{list(range(counts['pdbqt_atoms']))}"
            ],
        )
    reverse = tuple(
        {
            "pdbqt_atom_index": pdbqt_atom_index,
            "sdf_atom_index": primary[pdbqt_atom_index]["sdf_atom_index"],
            "role": primary[pdbqt_atom_index]["role"],
            "merged_hydrogen_sdf_indices": sorted(merged_by_pdbqt.get(pdbqt_atom_index, ())),
        }
        for pdbqt_atom_index in sorted(primary)
    )
    return AtomMapping(
        record=None,
        mapping=tuple(rows),
        forward=forward,
        reverse=reverse,
        remarks=copy.deepcopy(dict(remarks)),
        counts=counts,
        files={
            "ligand_sdf": copy.deepcopy(dict(sdf_output)),
            "ligand_pdbqt": {"path": pdbqt_file_path, "sha256": pdbqt.sha256},
        },
        ligand_source=copy.deepcopy(dict(record["ligand_source"])),
        ligand_state_id=record["ligand_state_id"],
        conformer_id=record["conformer_id"],
        protocol_id=record["protocol_id"],
        coordinate_tolerance_angstrom=protocol["tolerances"]["prepared_coordinate_angstrom"],
        notes=tuple(notes),
    )


__all__ = [
    "MAPPING_ORIGINS",
    "ROLES",
    "SOURCE_HYDROGEN_ORIGINS",
    "SOURCE_ID_PREFIX",
    "AtomMapping",
    "build_atom_mapping",
]
