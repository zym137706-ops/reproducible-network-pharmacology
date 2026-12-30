"""G11 ligand states and conformers (M3.2): a pure library, one conformer per call.

Nothing here writes files or creates directories: the caller receives the prepared molecule and
the exact bytes of its SD-file outputs. ``ligand_state_id`` and ``conformer_id`` are derived
from canonical JSON of their inputs (the ligand source, the resolved state and the embedding
parameters/seed), so the same inputs under the locked RDKit version give the same identifiers
and the same bytes.

Binding and integrity: a resolved ``LigandState`` records the ``protocol_id`` of the protocol it
was resolved under, and :func:`prepare_conformer` refuses any other protocol, re-running the
supported-policy and RDKit-version checks resolution performed. Before embedding or building any
record, the state descriptor is re-derived from the state's actual molecule and nested records
(and for a frozen control the crystal reference is re-fingerprinted from its SMILES, charge and
coordinates), so a molecule or record edited in place after resolution is refused. Every record
the library produces, including a record blocked before embedding, carries the planned
``embedding_seed`` and the protocol ``embedding_parameters``, so ``conformer_id`` stays
re-derivable from every record; the frozen control's ``native_control`` facts also carry the
``_chem_comp_atom`` charge sum as ``component_net_charge``.

Implemented protocol policies: ``protonation_policy=preserve_registered``,
``tautomer_policy=preserve_registered``, ``stereo_policy=block_if_unspecified`` or
``preserve_registered``, ``fragment_policy=block`` or ``select_explicit_fragment`` with an
explicit index, ``charge_difference_policy=block`` or ``allow_declared_difference``, optional
force-field optimisation (``mmff94``, ``mmff94s``, ``uff``), and for a frozen control the
``frozen_mmcif_chem_comp_atom_site`` source. Refused here as not implemented in this version:
``protonation_policy`` values other than ``preserve_registered`` (``explicit_ph_model``,
``explicit_rule_set``), ``tautomer_policy=enumerate_explicit``, and for a frozen control
``native_control_source=frozen_mmcif_atom_site``.

For a frozen G10 native control the docking start conformer is generated independently of the
crystal coordinates (the toolkit embeds it from the component graph); the crystal coordinates
are only returned as a separate reference file and compared by heavy-atom RMSD. No scientific
value is chosen here: every policy comes from the validated protocol. A prepared record means
that files and facts were produced under the protocol, not that the ligand binds, is active,
has a particular effect, or was experimentally validated.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from functools import cache
from typing import Any

from ..config import load_schema, schema_validator, validate_document
from ..errors import InputError
from ..receptors.mmcif import MmcifError, missing, read_mmcf
from ..structures import chem
from .protocol import validate_protocol

STATE_DERIVATION = "ligand_state/1"
CONFORMER_DERIVATION = "conformer/1"
STATE_INTEGRITY_DERIVATION = "ligand_state_integrity/1"
_CONTROL_SOURCE_ATOMS_DERIVATION = "ligand_control_source_atoms/1"
SCHEMA_NAME = "dock_ligand_preparation"

_SUPPORTED_PROTONATION_POLICY = "preserve_registered"
_SUPPORTED_TAUTOMER_POLICY = "preserve_registered"
_SUPPORTED_NATIVE_CONTROL_SOURCE = "frozen_mmcif_chem_comp_atom_site"
_STEREO_STATUSES = ("none_present", "defined", "partially_defined", "undefined")
_REGISTERED_PROTONATION_BASIS = "preserve_registered"
_REGISTERED_TAUTOMER_BASIS = "preserve_registered"
_CONTROL_PROTONATION_BASIS = "frozen_mmCIF _chem_comp_atom formal charges"
_CONTROL_TAUTOMER_BASIS = "frozen_mmCIF _chem_comp_bond bond orders"
#: The only accepted spelling of a formal charge in ``_chem_comp_atom.charge``: plain ASCII
#: digits with an optional sign. ``int()`` alone would also accept ``1_0`` or non-ASCII digits.
_CHARGE_TEXT = re.compile(r"[+-]?[0-9]+")

#: The mmCIF categories and tags read from the frozen structure for a native control.
CONTROL_CATEGORIES = {
    "chem_comp_atom": ("comp_id", "atom_id", "type_symbol", "charge"),
    "chem_comp_bond": (
        "comp_id",
        "atom_id_1",
        "atom_id_2",
        "value_order",
        "pdbx_aromatic_flag",
    ),
    "atom_site": (
        "group_pdb",
        "label_atom_id",
        "type_symbol",
        "cartn_x",
        "cartn_y",
        "cartn_z",
        "pdbx_pdb_model_num",
        "label_alt_id",
        "label_comp_id",
        "label_asym_id",
        "occupancy",
    ),
}


@dataclass(frozen=True)
class FrozenStructure:
    """The exact bytes of one frozen mmCIF file and a label naming where they came from."""

    label: str
    content: bytes


@dataclass(frozen=True)
class LigandState:
    """One resolved ligand state, independent of the embedding seed.

    ``resolved_protocol_id`` is the ``protocol_id`` of the protocol the state was resolved
    under; preparing the state under any other protocol is refused. ``reference_sha256``
    fingerprints the frozen control's crystal reference (its canonical isomeric SMILES, formal
    charge and every atom coordinate, one item per line) so that an in-place edit of the
    reference molecule is detected when the state is prepared. It is ``None`` exactly when
    ``reference`` is ``None``.

    ``control_source_atoms`` is the ordered ``(atom_id, element)`` list read from the
    frozen control's actual ``_chem_comp_atom`` table. It is ``None`` for registered
    structures or when no complete ordered component atom table was parsed.
    """

    ligand_source: dict[str, Any]
    descriptor: dict[str, Any]
    ligand_state_id: str
    resolved_protocol_id: str
    source_structure: dict[str, Any] | None
    molecule: Any | None
    net_charge: int | None
    selected_fragment_index: int | None
    protonation_basis: str
    tautomer_basis: str
    native_control: dict[str, Any] | None
    reference: Any | None
    reference_sha256: str | None
    blocking_reasons: tuple[str, ...]
    notes: tuple[str, ...]
    _integrity_snapshot: str = field(default="", repr=False, compare=False)
    control_source_atoms: tuple[tuple[str, str], ...] | None = field(
        default=None, repr=False, compare=False
    )


@dataclass(frozen=True)
class LigandPreparation:
    """One conformer of one ligand state, with the record and the exact output bytes.

    ``record_snapshot_sha256`` is the SHA-256 digest of the record as it was when
    ``prepare_conformer`` returned the preparation (derived from the record in
    ``__post_init__``, so constructors need not pass it). A record changed afterwards no
    longer matches the digest, which the PDBQT adapter refuses.

    For a frozen control, ``control_source_atoms`` carries the ordered component atom
    table bound to the resolved state, and ``_control_source_atoms_snapshot`` seals that
    binding when the preparation is constructed.
    """

    record: dict[str, Any]
    files: dict[str, bytes]
    molecule: Any | None
    notes: tuple[str, ...]
    record_snapshot_sha256: str = field(default="", repr=False, compare=False)
    control_source_atoms: tuple[tuple[str, str], ...] | None = field(
        default=None, repr=False, compare=False
    )
    _control_source_atoms_snapshot: str = field(
        default="", repr=False, compare=False
    )

    def __post_init__(self) -> None:
        object.__setattr__(
            self, "record_snapshot_sha256", record_snapshot_sha256(self.record)
        )
        # A dataclasses.replace copy must retain the original component binding.
        if not self._control_source_atoms_snapshot:
            object.__setattr__(
                self,
                "_control_source_atoms_snapshot",
                _control_source_atoms_snapshot(self.control_source_atoms),
            )

    def verified_control_source_atoms(
        self,
    ) -> tuple[tuple[str, str], ...] | None:
        """Return the sealed control component atom binding after checking for drift."""
        current = _control_source_atoms_snapshot(self.control_source_atoms)
        recorded = getattr(self, "_control_source_atoms_snapshot", "")
        if not isinstance(recorded, str) or recorded != current:
            raise InputError(
                "the frozen control source-atom binding does not match its "
                "preparation snapshot",
                details=[
                    "ligand_preparation.control_source_atoms: changed after preparation"
                ],
            )
        return self.control_source_atoms

    def with_pdbqt(self, pdbqt: Mapping[str, str]) -> dict[str, Any]:
        """Return a copy of the record with the M3.3 PDBQT file reference, schema-validated."""
        record = copy.deepcopy(self.record)
        record["outputs"]["ligand_pdbqt"] = {
            "path": pdbqt["path"],
            "sha256": pdbqt["sha256"],
        }
        validate_document(record, SCHEMA_NAME, "ligand preparation record")
        return record


# --- canonical identity ---------------------------------------------------------------------
def _canonical_json(document: Any) -> bytes:
    try:
        text = json.dumps(
            document,
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
        return text.encode("utf-8")
    except (TypeError, UnicodeEncodeError, ValueError) as exc:
        raise InputError(
            "docking ligand state or conformer cannot be encoded as canonical JSON",
            details=[str(exc)],
        ) from exc


def _short_id(prefix: str, descriptor: Mapping[str, Any]) -> str:
    return prefix + hashlib.sha256(_canonical_json(descriptor)).hexdigest()[:12]


def _state_integrity_snapshot(state: LigandState) -> str:
    """Encode the non-toolkit state metadata whose integrity is checked at preparation."""
    return _canonical_json(
        {
            "derivation": STATE_INTEGRITY_DERIVATION,
            "ligand_source": state.ligand_source,
            "descriptor": state.descriptor,
            "ligand_state_id": state.ligand_state_id,
            "resolved_protocol_id": state.resolved_protocol_id,
            "source_structure": state.source_structure,
            "net_charge": state.net_charge,
            "selected_fragment_index": state.selected_fragment_index,
            "protonation_basis": state.protonation_basis,
            "tautomer_basis": state.tautomer_basis,
            "native_control": state.native_control,
            "reference_sha256": state.reference_sha256,
            "control_source_atoms": state.control_source_atoms,
            "blocking_reasons": state.blocking_reasons,
            "notes": state.notes,
        }
    ).decode("utf-8")


def _control_source_atoms_snapshot(
    source_atoms: tuple[tuple[str, str], ...] | None,
) -> str:
    return hashlib.sha256(
        _canonical_json(
            {
                "derivation": _CONTROL_SOURCE_ATOMS_DERIVATION,
                "control_source_atoms": source_atoms,
            }
        )
    ).hexdigest()


def conformer_id(
    ligand_state_id: str,
    embedding_parameters: Mapping[str, Any],
    embedding_seed: int,
) -> str:
    """Return the content-derived conformer identifier for one seed and parameter set."""
    if not isinstance(ligand_state_id, str):
        raise ValueError("ligand_state_id must be a string")
    if not isinstance(embedding_parameters, Mapping):
        raise ValueError("embedding_parameters must be a mapping")
    try:
        optimize = embedding_parameters["force_field_optimize"]
        force_field = embedding_parameters["force_field"]
    except (KeyError, TypeError) as exc:
        raise ValueError(f"embedding_parameters is missing {exc}") from exc
    if not isinstance(optimize, bool):
        raise ValueError("embedding_parameters['force_field_optimize'] must be a boolean")
    if force_field is not None and not isinstance(force_field, str):
        raise ValueError("embedding_parameters['force_field'] must be a string or None")
    if isinstance(embedding_seed, bool) or not isinstance(embedding_seed, int):
        raise ValueError("embedding_seed must be an integer")
    descriptor = {
        "derivation": CONFORMER_DERIVATION,
        "ligand_state_id": ligand_state_id,
        "embedding_parameters": {
            "force_field_optimize": optimize,
            "force_field": force_field,
        },
        "embedding_seed": embedding_seed,
    }
    return _short_id("CONF-", descriptor)


def _state_descriptor(
    *,
    ligand_source: Mapping[str, Any],
    source_structure: Mapping[str, Any] | None,
    state_smiles: str | None,
    selected_fragment_index: int | None,
    ligand: Mapping[str, Any],
    net_charge: int | None,
) -> dict[str, Any]:
    """Build the canonical ligand-state descriptor.

    The single place that defines which fields a ``ligand_state_id`` hashes: both
    :func:`resolve_ligand_state` and the identity re-check of :func:`prepare_conformer` build
    the descriptor here, so the two can never drift apart.
    """
    return {
        "derivation": STATE_DERIVATION,
        "ligand_source": copy.deepcopy(dict(ligand_source)),
        "source_structure": copy.deepcopy(dict(source_structure))
        if source_structure is not None
        else None,
        "state_smiles": state_smiles,
        "selected_fragment_index": selected_fragment_index,
        "protonation_policy": ligand["protonation_policy"],
        "protonation_rule": copy.deepcopy(ligand["protonation_rule"]),
        "tautomer_policy": ligand["tautomer_policy"],
        "tautomer_rule": copy.deepcopy(ligand["tautomer_rule"]),
        "net_charge": net_charge,
    }


def _reference_fingerprint(reference: Any) -> str:
    """SHA-256 over one canonical text line per item of the crystal reference.

    The lines are the reference's canonical isomeric SMILES, its formal charge, and then every
    atom coordinate component as ``repr(float)`` in atom order, so any edit of the reference
    molecule or of its coordinates changes the fingerprint.
    """
    lines = [chem.canonical_smiles(reference), str(chem.formal_charge(reference))]
    conformer = reference.GetConformer()
    for index in range(reference.GetNumAtoms()):
        point = conformer.GetAtomPosition(index)
        lines.append(repr(float(point.x)))
        lines.append(repr(float(point.y)))
        lines.append(repr(float(point.z)))
    return hashlib.sha256(("\n".join(lines) + "\n").encode("utf-8")).hexdigest()


# --- protocol and source validation ---------------------------------------------------------
@cache
def _ligand_source_validator() -> Any:
    schema = load_schema(SCHEMA_NAME)
    fragment = {
        "$schema": schema.get("$schema"),
        "$defs": schema["$defs"],
        "$ref": "#/$defs/ligand_source",
    }
    return schema_validator(fragment)


def _location(prefix: str, path: Sequence[Any]) -> str:
    text = ".".join(str(part) for part in path)
    return f"{prefix}.{text}" if text else prefix


def _validate_ligand_source(ligand_source: Any) -> dict[str, Any]:
    problems: list[str] = []
    for error in _ligand_source_validator().iter_errors(ligand_source):
        if error.validator == "oneOf" and error.context:
            for sub in error.context:
                problems.append(
                    f"{_location('ligand_source', sub.absolute_path)}: {sub.message}"
                )
        else:
            problems.append(
                f"{_location('ligand_source', error.absolute_path)}: {error.message}"
            )
    if problems:
        raise InputError("invalid ligand_source", details=sorted(set(problems)))
    return copy.deepcopy(dict(ligand_source))


def _check_supported_policies(ligand: Mapping[str, Any], kind: str) -> None:
    for policy_field, supported in (
        ("protonation_policy", _SUPPORTED_PROTONATION_POLICY),
        ("tautomer_policy", _SUPPORTED_TAUTOMER_POLICY),
    ):
        value = ligand[policy_field]
        if value != supported:
            raise InputError(
                f"preparation.ligand.{policy_field}: policy {value!r} is not implemented in "
                "this version",
                details=[
                    f"preparation.ligand.{policy_field}: {value!r} is not implemented in this "
                    "version; "
                    f"only {supported!r} is supported"
                ],
            )
    if kind == "frozen_control":
        source = ligand["native_control_source"]
        if source != _SUPPORTED_NATIVE_CONTROL_SOURCE:
            raise InputError(
                "preparation.ligand.native_control_source: "
                f"{source!r} is not implemented in this version",
                details=[
                    "preparation.ligand.native_control_source: "
                    f"{source!r} is not implemented in this version; "
                    f"only {_SUPPORTED_NATIVE_CONTROL_SOURCE!r} is supported"
                ],
            )


def _check_toolkit_version(protocol: Mapping[str, Any]) -> None:
    installed = chem.toolkit_version()
    required = protocol["tool_versions"]["rdkit"]["version"]
    if installed != required:
        raise InputError(
            f"RDKit version {installed!r} does not match the protocol requirement {required!r}",
            details=[
                "tool_versions.rdkit.version: protocol requires "
                f"{required!r}; installed RDKit is {installed!r}"
            ],
        )


# --- state identity re-checks ---------------------------------------------------------------
def _check_reference_identity(state: LigandState) -> None:
    """Re-fingerprint the frozen control's crystal reference and refuse any drift.

    Runs before the state-descriptor check, so an edit of the reference molecule (which for a
    control is also the state molecule) is reported against the reference identity.
    """
    reference = state.reference
    if reference is None:
        if state.reference_sha256 is not None:
            raise InputError(
                "frozen control reference does not match its identity",
                details=[
                    "reference: the state records a reference fingerprint but carries no "
                    "reference molecule"
                ],
            )
        return
    problems: list[str] = []
    fingerprint: str | None
    try:
        if reference.GetNumConformers() != 1:
            raise chem.StructureError("the reference does not carry exactly one conformer")
        fingerprint = _reference_fingerprint(reference)
    except chem.StructureError as exc:
        fingerprint = None
        problems.append(f"reference: the toolkit can no longer fingerprint it: {exc}")
    if fingerprint != state.reference_sha256:
        problems.append(
            f"reference_sha256: the state recorded {state.reference_sha256!r}, "
            f"the reference now hashes to {fingerprint!r}"
        )
    try:
        reference_smiles = chem.canonical_smiles(reference)
    except chem.StructureError as exc:
        reference_smiles = None
        problems.append(f"reference: the toolkit can no longer write its SMILES: {exc}")
    try:
        reference_charge = chem.formal_charge(reference)
    except chem.StructureError as exc:
        reference_charge = None
        problems.append(f"reference: the toolkit can no longer read its charge: {exc}")
    molecule = state.molecule
    molecule_smiles: str | None
    if molecule is None:
        molecule_smiles = None
        problems.append(
            "molecule: the state carries no molecule although a crystal reference exists"
        )
    else:
        try:
            molecule_smiles = chem.canonical_smiles(molecule)
        except chem.StructureError as exc:
            molecule_smiles = None
            problems.append(f"molecule: the toolkit can no longer write its SMILES: {exc}")
    if molecule_smiles != reference_smiles:
        problems.append(
            f"canonical_smiles: the reference gives {reference_smiles!r} but the state "
            f"molecule gives {molecule_smiles!r}"
        )
    if reference_charge != state.net_charge:
        problems.append(
            f"net_charge: the reference gives {reference_charge!r} but the state records "
            f"{state.net_charge!r}"
        )
    if problems:
        raise InputError(
            "frozen control reference does not match its identity",
            details=sorted(dict.fromkeys(problems)),
        )


def _check_state_identity(state: LigandState, ligand: Mapping[str, Any]) -> None:
    """Rebuild the state descriptor from the actual molecule and refuse any drift.

    The canonical SMILES and formal charge are recomputed from ``state.molecule`` (both
    ``None`` when the state has none), the nested records are taken from the state, and the
    protonation/tautomer rules come from the protocol the state is bound to by id. A state
    whose molecule or nested records were edited after resolution cannot reproduce its id.
    """
    molecule = state.molecule
    if molecule is None:
        recomputed_smiles = None
        recomputed_charge = None
    else:
        try:
            recomputed_smiles = chem.canonical_smiles(molecule)
            recomputed_charge = chem.formal_charge(molecule)
        except chem.StructureError as exc:
            raise InputError(
                "ligand state content does not match its identity",
                details=[
                    "state_molecule: the toolkit can no longer read the molecule that the "
                    f"state was resolved with: {exc}"
                ],
            ) from exc
    descriptor = _state_descriptor(
        ligand_source=state.ligand_source,
        source_structure=state.source_structure,
        state_smiles=recomputed_smiles,
        selected_fragment_index=state.selected_fragment_index,
        ligand=ligand,
        net_charge=recomputed_charge,
    )
    problems: list[str] = []
    if recomputed_smiles != state.descriptor.get("state_smiles"):
        problems.append(
            f"state_smiles: the descriptor records {state.descriptor.get('state_smiles')!r} "
            f"but the molecule now gives {recomputed_smiles!r}"
        )
    if recomputed_charge != state.net_charge:
        problems.append(
            f"net_charge: the state records {state.net_charge!r} but the molecule now "
            f"gives {recomputed_charge!r}"
        )
    derived = _short_id("LSTATE-", descriptor)
    if derived != state.ligand_state_id:
        if problems:
            problems.append(
                f"ligand_state_id: rebuilding the descriptor gives {derived!r} but the state "
                f"carries {state.ligand_state_id!r}"
            )
        else:
            problems.append(
                f"nested source data: the rebuilt descriptor hashes to {derived!r} but the "
                f"state carries {state.ligand_state_id!r}"
            )
    if problems:
        raise InputError(
            "ligand state content does not match its identity",
            details=sorted(dict.fromkeys(problems)),
        )


def _integrity_differences(recorded: str, current: str) -> list[str]:
    """Return changed metadata paths between two canonical integrity snapshots."""
    before = json.loads(recorded)
    after = json.loads(current)
    differences: list[str] = []

    def compare(left: Any, right: Any, path: str) -> None:
        if isinstance(left, dict) and isinstance(right, dict):
            for key in sorted(set(left) | set(right)):
                child = f"{path}.{key}" if path else key
                if key not in left or key not in right:
                    differences.append(child)
                else:
                    compare(left[key], right[key], child)
            return
        if isinstance(left, list) and isinstance(right, list):
            if len(left) != len(right):
                differences.append(path or "<root>")
                return
            for index, (left_item, right_item) in enumerate(zip(left, right, strict=True)):
                child = f"{path}[{index}]" if path else f"[{index}]"
                compare(left_item, right_item, child)
            return
        if type(left) is not type(right) or left != right:
            differences.append(path or "<root>")

    compare(before, after, "")
    return differences


def _check_state_integrity(state: LigandState) -> None:
    """Refuse metadata changed after resolution without repeating chemical checks."""
    recorded = state._integrity_snapshot
    if not isinstance(recorded, str) or not recorded:
        raise InputError(
            "ligand state integrity snapshot is missing or invalid",
            details=[
                "ligand_state._integrity_snapshot: the state was not sealed by "
                "resolve_ligand_state"
            ],
        )

    problems: list[str] = []
    try:
        current = _state_integrity_snapshot(state)
    except InputError as exc:
        problems.append("state metadata: can no longer be encoded as canonical JSON")
        problems.extend(getattr(exc, "details", ()))
    else:
        if current != recorded:
            try:
                changed = _integrity_differences(recorded, current)
            except (TypeError, ValueError):
                changed = ["<snapshot>: recorded internal snapshot is not canonical JSON"]
            if not changed:
                changed = ["<snapshot>"]
            problems.extend(f"{path}: changed after resolution" for path in changed)

    if problems:
        raise InputError(
            "ligand state integrity snapshot does not match",
            details=sorted(dict.fromkeys(problems)),
        )


# --- registry rows --------------------------------------------------------------------------
def _registry_rows(registry: Any) -> list[Mapping[str, Any]]:
    if registry is None:
        return []
    if isinstance(registry, (str, bytes, bytearray, Mapping)):
        raise InputError(
            "invalid structure registry",
            details=[f"registry: expected a sequence of rows, got {type(registry).__name__}"],
        )
    try:
        rows = list(registry)
    except TypeError as exc:
        raise InputError(
            "invalid structure registry",
            details=[f"registry: expected a sequence of rows, got {type(registry).__name__}"],
        ) from exc
    for index, row in enumerate(rows):
        if not isinstance(row, Mapping):
            raise InputError(
                "invalid structure registry",
                details=[
                    f"registry[{index}]: expected a mapping, got {type(row).__name__}"
                ],
            )
    return rows


def _registry_integer(row: Mapping[str, Any], field: str, problems: list[str]) -> int | None:
    value = row.get(field)
    if isinstance(value, bool):
        problems.append(f"{field}: {value!r} is not an integer")
        return None
    if isinstance(value, int):
        return value
    if isinstance(value, str):
        try:
            return int(value)
        except ValueError:
            problems.append(f"{field}: {value!r} is not an integer")
            return None
    problems.append(f"{field}: {value!r} is not an integer")
    return None


def _select_registry_row(
    rows: Sequence[Mapping[str, Any]], structure_id: str
) -> Mapping[str, Any]:
    matching = [row for row in rows if row.get("structure_id") == structure_id]
    current = [row for row in matching if row.get("status") == "current"]
    if not current:
        if matching:
            statuses = sorted({str(row.get("status")) for row in matching})
            raise InputError(
                f"structure {structure_id} has no current registry row",
                details=[
                    f"structure_id: {structure_id!r} has status {statuses}; "
                    "only a current row can be prepared"
                ],
            )
        raise InputError(
            f"structure {structure_id} is not in the structure registry",
            details=[f"structure_id: {structure_id!r} was not found in the registry"],
        )
    if len(current) > 1:
        raise InputError(
            f"structure {structure_id} has {len(current)} current registry rows",
            details=[
                f"structure_id: {structure_id!r} must have exactly one current row; "
                f"found {len(current)}"
            ],
        )
    return current[0]


def _registered_snapshot(
    row: Mapping[str, Any], structure_id: str
) -> dict[str, Any]:
    problems: list[str] = []
    smiles = row.get("smiles")
    if not isinstance(smiles, str) or not smiles:
        problems.append(f"smiles: {smiles!r} is not a non-empty string")
    inchikey = row.get("inchikey")
    if not isinstance(inchikey, str) or not inchikey:
        problems.append(f"inchikey: {inchikey!r} is not a non-empty string")
    stereo_status = row.get("stereo_status")
    if stereo_status not in _STEREO_STATUSES:
        problems.append(f"stereo_status: {stereo_status!r} is not a known stereo status")
    net_charge = _registry_integer(row, "net_charge", problems)
    fragment_count = _registry_integer(row, "fragment_count", problems)
    if fragment_count is not None and fragment_count < 1:
        problems.append(f"fragment_count: {fragment_count!r} must be at least 1")
    if problems:
        raise InputError(
            f"structure {structure_id}: the registry row is incomplete",
            details=[f"structure {structure_id}: {problem}" for problem in problems],
        )
    return {
        "smiles": smiles,
        "inchikey": inchikey,
        "net_charge": net_charge,
        "fragment_count": fragment_count,
        "stereo_status": stereo_status,
    }


# --- frozen control component ---------------------------------------------------------------
def _row_value(row: Mapping[str, str], tag: str) -> str | None:
    value = row.get(tag)
    if value is None or missing(value):
        return None
    return value


def _normal_symbol(symbol: str) -> str:
    return symbol[:1].upper() + symbol[1:].lower()


def _component_source_atoms(
    atom_rows: Sequence[Mapping[str, str]],
) -> tuple[tuple[str, str], ...] | None:
    """Return the ordered component atom table bound to a frozen control."""
    if not atom_rows:
        return None
    rows: list[tuple[str, str]] = []
    seen: set[str] = set()
    for row in atom_rows:
        atom_id = _row_value(row, "atom_id")
        type_symbol = _row_value(row, "type_symbol")
        if (
            atom_id is None
            or type_symbol is None
            or not atom_id
            or not type_symbol
            or any(character.isspace() for character in atom_id)
            or any(character.isspace() for character in type_symbol)
            or atom_id in seen
        ):
            return None
        seen.add(atom_id)
        rows.append((atom_id, _normal_symbol(type_symbol)))
    return tuple(rows)


def _parse_component(
    atom_rows: Sequence[Mapping[str, str]],
    bond_rows: Sequence[Mapping[str, str]],
    comp_id: str,
    notes: list[str],
) -> tuple[
    list[tuple[str, str, int]] | None,
    list[tuple[str, str, str, bool]] | None,
    int | None,
    int | None,
    int | None,
]:
    """Parse the control component tables.

    Returns ``(atoms, bonds, heavy_count, hydrogen_count, charge_sum)``. ``atoms`` and
    ``bonds`` are ``None`` when the tables are incomplete. ``_chem_comp_atom.charge`` is
    accepted only as integer text: ``?``, ``.`` or a missing ``charge`` column makes the row
    unreadable. The atom counts and the charge sum are integers only when every component atom
    row was readable; when the atom table is absent or any row is unreadable they are all
    ``None``. The reason codes are added by the caller from the returned completeness flags,
    which are expressed by ``None`` plus notes.
    """
    heavy = 0
    hydrogens = 0
    charge_sum = 0
    atoms_ok = bool(atom_rows)
    if not atom_rows:
        notes.append(f"_chem_comp_atom: no rows for comp_id {comp_id!r}")
    if any("charge" not in row for row in atom_rows):
        notes.append("_chem_comp_atom: the charge column is missing")
    atom_ids: set[str] = set()
    atoms: list[tuple[str, str, int]] = []
    for index, row in enumerate(atom_rows, start=1):
        row_problems: list[str] = []
        atom_id = _row_value(row, "atom_id")
        type_symbol = _row_value(row, "type_symbol")
        raw_charge = row.get("charge")
        charge: int | None
        if raw_charge is None:
            # The charge column itself is absent; the category note above covers this.
            charge = None
        elif missing(raw_charge):
            charge = None
            row_problems.append(f"charge {raw_charge!r} is not an integer")
        elif _CHARGE_TEXT.fullmatch(raw_charge) is None:
            charge = None
            row_problems.append(f"charge {raw_charge!r} is not an integer")
        else:
            charge = int(raw_charge)
        if atom_id is None:
            row_problems.append("atom_id is missing")
        elif atom_id in atom_ids:
            row_problems.append(f"duplicate atom_id {atom_id!r}")
        if type_symbol is None:
            row_problems.append("type_symbol is missing")
        if type_symbol is not None:
            if _normal_symbol(type_symbol) == "H":
                hydrogens += 1
            else:
                heavy += 1
        if charge is not None:
            charge_sum += charge
        else:
            atoms_ok = False
        if row_problems:
            atoms_ok = False
            for problem in row_problems:
                notes.append(f"_chem_comp_atom row {index}: {problem}")
        if atom_id is not None and type_symbol is not None and charge is not None:
            atom_ids.add(atom_id)
            atoms.append((atom_id, type_symbol, charge))

    bonds_ok = bool(bond_rows)
    if not bond_rows:
        notes.append(f"chem_comp_bond: no rows for comp_id {comp_id!r}")
    bonds: list[tuple[str, str, str, bool]] = []
    bonded_atoms: set[str] = set()
    for index, row in enumerate(bond_rows, start=1):
        row_problems = []
        atom_1 = _row_value(row, "atom_id_1")
        atom_2 = _row_value(row, "atom_id_2")
        order = _row_value(row, "value_order")
        raw_aromatic_flag = row.get("pdbx_aromatic_flag")
        if atom_1 is None:
            row_problems.append("atom_id_1 is missing")
        elif atom_1 not in atom_ids:
            row_problems.append(f"bond refers to unknown atom id {atom_1!r}")
        if atom_2 is None:
            row_problems.append("atom_id_2 is missing")
        elif atom_2 not in atom_ids:
            row_problems.append(f"bond refers to unknown atom id {atom_2!r}")
        if order is None:
            row_problems.append("value_order is missing")
        if raw_aromatic_flag is None:
            aromatic = False
            row_problems.append("pdbx_aromatic_flag is missing")
        elif missing(raw_aromatic_flag):
            aromatic = False
            row_problems.append(
                f"pdbx_aromatic_flag {raw_aromatic_flag!r} is not Y or N"
            )
        elif raw_aromatic_flag.upper() == "Y":
            aromatic = True
        elif raw_aromatic_flag.upper() == "N":
            aromatic = False
        else:
            aromatic = False
            row_problems.append(
                f"pdbx_aromatic_flag {raw_aromatic_flag!r} is not Y or N"
            )
        if atom_1 == atom_2 and atom_1 is not None:
            row_problems.append(f"bond connects atom {atom_1!r} to itself")
        if row_problems:
            bonds_ok = False
            for problem in row_problems:
                notes.append(f"chem_comp_bond row {index}: {problem}")
        elif atom_1 is not None and atom_2 is not None and order is not None:
            bonds.append((atom_1, atom_2, order, aromatic))
            bonded_atoms.add(atom_1)
            bonded_atoms.add(atom_2)

    if atoms_ok and heavy == 0:
        atoms_ok = False
        notes.append(f"_chem_comp_atom: no heavy atoms for comp_id {comp_id!r}")

    if atoms_ok and bonds_ok:
        unbonded = [atom_id for atom_id, _, _ in atoms if atom_id not in bonded_atoms]
        if unbonded:
            bonds_ok = False
            notes.append(
                "chem_comp_bond: atom(s) without any bond: "
                + ", ".join(repr(atom_id) for atom_id in unbonded)
            )

    result_atoms = atoms if atoms_ok and bonds_ok else None
    result_bonds = bonds if atoms_ok and bonds_ok else None
    heavy_count = heavy if atoms_ok else None
    hydrogen_count = hydrogens if atoms_ok else None
    charge_sum_value = charge_sum if atoms_ok else None
    return result_atoms, result_bonds, heavy_count, hydrogen_count, charge_sum_value


def _parse_sites(
    site_rows: Sequence[Mapping[str, str]],
    atom_ids: set[str],
    heavy_atom_ids: Sequence[str],
    comp_id: str,
    label_asym_id: str,
    notes: list[str],
) -> dict[str, tuple[float, float, float]] | None:
    if not site_rows:
        notes.append(
            f"atom_site: no coordinates for comp_id {comp_id!r} and "
            f"label_asym_id {label_asym_id!r}"
        )
        return None
    coordinates: dict[str, tuple[float, float, float]] = {}
    seen: set[str] = set()
    models: set[str] = set()
    ok = True
    for index, row in enumerate(site_rows, start=1):
        row_problems: list[str] = []
        atom_name = _row_value(row, "label_atom_id")
        if atom_name is None:
            row_problems.append("label_atom_id is missing")
        elif atom_name in seen:
            row_problems.append(f"duplicate label_atom_id {atom_name!r}")
        else:
            seen.add(atom_name)
        if atom_name is not None and atom_name not in atom_ids:
            row_problems.append(
                f"label_atom_id {atom_name!r} is not an atom of component {comp_id!r}"
            )
        alt_id = _row_value(row, "label_alt_id")
        if alt_id is not None:
            row_problems.append(f"label_alt_id {alt_id!r} is present")
        model = _row_value(row, "pdbx_pdb_model_num")
        if model is None:
            row_problems.append("pdbx_pdb_model_num is missing")
        else:
            models.add(model)
        occupancy_text = _row_value(row, "occupancy")
        if occupancy_text is None:
            row_problems.append("occupancy is missing")
        else:
            try:
                occupancy = float(occupancy_text)
            except ValueError:
                row_problems.append(f"occupancy {occupancy_text!r} is not a number")
            else:
                if not math.isfinite(occupancy) or occupancy != 1.0:
                    row_problems.append(f"occupancy {occupancy_text!r} is not 1.0")
        points: list[float] = []
        for axis in ("cartn_x", "cartn_y", "cartn_z"):
            text = _row_value(row, axis)
            if text is None:
                row_problems.append(f"{axis} is missing")
                continue
            try:
                value = float(text)
            except ValueError:
                row_problems.append(f"{axis} {text!r} is not a number")
                continue
            if not math.isfinite(value):
                row_problems.append(f"{axis} {text!r} is not finite")
                continue
            points.append(value)
        if row_problems:
            ok = False
            atom_label = repr(atom_name) if atom_name is not None else "missing"
            for problem in row_problems:
                notes.append(f"atom_site row {index} (label_atom_id {atom_label}): {problem}")
        elif atom_name is not None:
            coordinates[atom_name] = (points[0], points[1], points[2])
    if len(models) > 1:
        ok = False
        notes.append(
            f"atom_site: multiple models {sorted(models)!r} for comp_id {comp_id!r}"
        )
    missing_heavy = [atom_id for atom_id in heavy_atom_ids if atom_id not in coordinates]
    if missing_heavy:
        ok = False
        notes.append(
            "atom_site: missing coordinates for heavy atom(s) "
            + ", ".join(repr(atom_id) for atom_id in missing_heavy)
        )
    if not ok:
        return None
    return coordinates


def _resolve_control(
    protocol: Mapping[str, Any],
    ligand_source: Mapping[str, Any],
    frozen_structure: FrozenStructure | None,
    selected_fragment_index: int | None,
    notes: list[str],
) -> dict[str, Any]:
    reasons: set[str] = set()
    if frozen_structure is None:
        raise InputError(
            "a frozen_control ligand requires the frozen structure bytes",
            details=["frozen_structure: required for ligand_source.kind 'frozen_control'"],
        )
    if not isinstance(frozen_structure, FrozenStructure):
        raise InputError(
            "frozen_structure must be a FrozenStructure",
            details=[
                f"frozen_structure: expected FrozenStructure, got "
                f"{type(frozen_structure).__name__}"
            ],
        )
    if not isinstance(frozen_structure.content, (bytes, bytearray)):
        raise InputError(
            f"{frozen_structure.label}: frozen structure content is not bytes",
        )
    content = bytes(frozen_structure.content)
    expected_sha = ligand_source["structure_file_sha256"]
    actual_sha = hashlib.sha256(content).hexdigest()
    if actual_sha != expected_sha:
        raise InputError(
            f"{frozen_structure.label}: frozen structure hash drift: content is {actual_sha}, "
            f"ligand_source says {expected_sha}",
            details=[
                f"ligand_source.structure_file_sha256: expected {expected_sha!r}, "
                f"content hashed to {actual_sha!r}"
            ],
        )
    if selected_fragment_index is not None:
        raise InputError(
            "frozen_control ligand cannot select a fragment",
            details=[
                f"selected_fragment_index: {selected_fragment_index!r} is not allowed for "
                "a frozen control; a control must be one molecule"
            ],
        )
    try:
        text = content.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise InputError(
            f"{frozen_structure.label}: frozen structure is not UTF-8: {exc}"
        ) from exc
    try:
        block = read_mmcf(text, CONTROL_CATEGORIES)
    except MmcifError as exc:
        raise InputError(
            f"{frozen_structure.label}: not a readable mmCIF file: {exc}"
        ) from exc
    pdb_id = ligand_source["pdb_id"]
    if block.name.upper() != pdb_id.upper():
        raise InputError(
            f"{frozen_structure.label}: the mmCIF block is data_{block.name}, "
            f"not data_{pdb_id}"
        )

    comp_id = ligand_source["control_comp_id"]
    label_asym_id = ligand_source["control_label_asym_id"]
    atom_rows = [
        row for row in block.rows("chem_comp_atom") if row.get("comp_id") == comp_id
    ]
    control_source_atoms = _component_source_atoms(atom_rows)
    bond_rows = [
        row for row in block.rows("chem_comp_bond") if row.get("comp_id") == comp_id
    ]
    atoms, bonds, heavy_count, hydrogen_count, component_charge = _parse_component(
        atom_rows, bond_rows, comp_id, notes
    )
    if atoms is None or bonds is None:
        reasons.add("control_bonds_incomplete")

    component: Any | None = None
    if atoms is not None and bonds is not None:
        try:
            component = chem.molecule_from_component(atoms, bonds)
        except chem.StructureError as exc:
            reasons.add("unsupported_ligand")
            notes.append(f"component {comp_id}: toolkit could not build the molecule: {exc}")
    if component is not None:
        try:
            fragments = chem.describe_smiles(chem.canonical_smiles(component)).fragment_count
        except chem.StructureError as exc:
            reasons.add("unsupported_ligand")
            notes.append(f"component {comp_id}: toolkit could not classify the component: {exc}")
            fragments = None
        if fragments is not None and fragments > 1:
            reasons.add("unsupported_ligand")
            notes.append(
                f"component {comp_id}: {fragments} connected fragments; "
                "a frozen control must be one molecule"
            )
            component = None

    reference: Any | None = None
    reference_status = "not_assessed"
    molecule: Any | None = None
    net_charge: int | None = None
    if component is not None and atoms is not None and bonds is not None:
        site_rows = [
            row
            for row in block.rows("atom_site")
            if row.get("label_comp_id") == comp_id
            and row.get("label_asym_id") == label_asym_id
        ]
        atom_ids = {atom_id for atom_id, _, _ in atoms}
        heavy_atom_ids = [
            atom_id
            for atom_id, symbol, _ in atoms
            if _normal_symbol(symbol) != "H"
        ]
        coordinates = _parse_sites(
            site_rows, atom_ids, heavy_atom_ids, comp_id, label_asym_id, notes
        )
        if coordinates is None:
            reasons.add("unsupported_ligand")
        else:
            reference_atoms = [
                (atom_id, symbol, charge)
                for atom_id, symbol, charge in atoms
                if atom_id in coordinates
            ]
            reference_coordinates = [
                coordinates[atom_id]
                for atom_id, _, _ in reference_atoms
            ]
            reference_bonds = [
                (atom_1, atom_2, order, aromatic)
                for atom_1, atom_2, order, aromatic in bonds
                if atom_1 in coordinates and atom_2 in coordinates
            ]
            try:
                positioned = chem.molecule_from_component(
                    reference_atoms, reference_bonds
                )
                positioned = chem.with_coordinates(positioned, reference_coordinates)
                chem.stereo_from_coordinates(positioned)
            except chem.StructureError as exc:
                reasons.add("unsupported_ligand")
                notes.append(
                    f"component {comp_id}: toolkit could not build the crystal "
                    f"reference: {exc}"
                )
            else:
                reference = positioned
                molecule = positioned
                reference_status = chem.stereo_status(*chem.stereo_counts(reference))
                try:
                    net_charge = chem.formal_charge(reference)
                except chem.StructureError as exc:
                    reasons.add("unsupported_ligand")
                    notes.append(f"component {comp_id}: formal charge failed: {exc}")

    ligand = protocol["preparation"]["ligand"]
    if reference is not None:
        if (
            reference_status in ("undefined", "partially_defined")
            and ligand["stereo_policy"] == "block_if_unspecified"
        ):
            reasons.add("stereo_unspecified")
            notes.append(
                f"control component {comp_id}: reference stereo_status "
                f"{reference_status!r} is not fully specified under stereo_policy "
                "'block_if_unspecified'"
            )
        if (
            net_charge is not None
            and component_charge is not None
            and net_charge != component_charge
            and ligand["charge_difference_policy"] == "block"
        ):
            reasons.add("net_charge_mismatch")
            notes.append(
                f"control component {comp_id}: state net charge {net_charge!r} differs "
                f"from the _chem_comp_atom charge sum {component_charge!r} under "
                "charge_difference_policy 'block'"
            )

    native_control = {
        "heavy_atom_count": heavy_count,
        "hydrogen_atom_count": hydrogen_count,
        "component_net_charge": component_charge,
        "reference_stereo_status": reference_status,
        "start_conformer_rmsd_angstrom": None,
    }
    return {
        "source_structure": None,
        "molecule": molecule,
        "net_charge": net_charge,
        "selected_fragment_index": None,
        "reference": reference,
        "native_control": native_control,
        "control_source_atoms": control_source_atoms,
        "reasons": reasons,
        "protonation_basis": _CONTROL_PROTONATION_BASIS,
        "tautomer_basis": _CONTROL_TAUTOMER_BASIS,
    }


# --- ligand state resolution ----------------------------------------------------------------
def _resolve_registered(
    ligand_source: Mapping[str, Any],
    registry: Sequence[Mapping[str, Any]],
    selected_fragment_index: int | None,
    ligand: Mapping[str, Any],
    notes: list[str],
) -> dict[str, Any]:
    reasons: set[str] = set()
    structure_id = ligand_source["structure_id"]
    row = _select_registry_row(registry, structure_id)
    source_structure = _registered_snapshot(row, structure_id)
    molecule: Any | None = None
    net_charge: int | None = None
    selected: int | None = None

    info: Any | None = None
    try:
        info = chem.describe_smiles(source_structure["smiles"])
    except chem.StructureError as exc:
        reasons.add("unsupported_ligand")
        notes.append(
            f"structure {structure_id}: toolkit could not describe the registered SMILES: {exc}"
        )
    if info is not None:
        differences: list[str] = []
        if info.inchikey != source_structure["inchikey"]:
            differences.append(
                f"inchikey: registry {source_structure['inchikey']!r}, "
                f"toolkit {info.inchikey!r}"
            )
        if info.net_charge != source_structure["net_charge"]:
            differences.append(
                f"net_charge: registry {source_structure['net_charge']!r}, "
                f"toolkit {info.net_charge!r}"
            )
        if info.fragment_count != source_structure["fragment_count"]:
            differences.append(
                f"fragment_count: registry {source_structure['fragment_count']!r}, "
                f"toolkit {info.fragment_count!r}"
            )
        if info.stereo_status != source_structure["stereo_status"]:
            differences.append(
                f"stereo_status: registry {source_structure['stereo_status']!r}, "
                f"toolkit {info.stereo_status!r}"
            )
        if differences:
            reasons.add("preparation_failed")
            for difference in differences:
                notes.append(
                    f"structure {structure_id}: the registry row does not reproduce under "
                    f"the locked toolkit ({difference})"
                )
        else:
            try:
                molecule = chem.molecule_from_smiles(source_structure["smiles"])
            except chem.StructureError as exc:
                reasons.add("unsupported_ligand")
                notes.append(
                    f"structure {structure_id}: toolkit could not build the molecule: {exc}"
                )

    fragment_count = source_structure["fragment_count"]
    policy = ligand["fragment_policy"]
    if policy == "block":
        if selected_fragment_index is not None:
            raise InputError(
                f"structure {structure_id}: selected_fragment_index "
                f"{selected_fragment_index!r} is not allowed under fragment_policy 'block'",
                details=[
                    "preparation.ligand.fragment_policy: 'block' does not accept "
                    "selected_fragment_index"
                ],
            )
    if fragment_count > 1:
        if policy == "block":
            reasons.add("fragment_not_selected")
            notes.append(
                f"structure {structure_id}: {fragment_count} fragments and "
                "fragment_policy 'block' does not select one"
            )
        elif selected_fragment_index is None:
            reasons.add("fragment_not_selected")
            notes.append(
                f"structure {structure_id}: {fragment_count} fragments and no "
                "selected_fragment_index was given"
            )
        else:
            index = selected_fragment_index
            if isinstance(index, bool) or not isinstance(index, int):
                raise InputError(
                    f"structure {structure_id}: selected_fragment_index {index!r} "
                    "must be an integer",
                    details=[
                        f"structure {structure_id}: selected_fragment_index {index!r} "
                        "must be a non-bool integer"
                    ],
                )
            if not 0 <= index < fragment_count:
                raise InputError(
                    f"structure {structure_id}: selected_fragment_index {index!r} "
                    f"is out of range for {fragment_count} fragment(s)",
                    details=[
                        f"structure {structure_id}: selected_fragment_index {index!r} "
                        f"must be in 0..{fragment_count - 1}"
                    ],
                )
            selected = index
            if molecule is not None:
                try:
                    molecule = chem.fragment(molecule, index)
                except chem.StructureError as exc:
                    reasons.add("unsupported_ligand")
                    notes.append(
                        f"structure {structure_id}: toolkit could not select fragment "
                        f"{index}: {exc}"
                    )
                    molecule = None
    elif selected_fragment_index is not None:
        raise InputError(
            f"structure {structure_id}: selected_fragment_index "
            f"{selected_fragment_index!r} is not allowed for a single-fragment structure",
            details=[
                f"structure {structure_id}: the structure has one fragment, so "
                "selected_fragment_index must be None"
            ],
        )

    if molecule is not None:
        stereo_status = source_structure["stereo_status"]
        if selected is not None:
            # The stereo policy judges the selected fragment, not the whole registered
            # structure; the registry snapshot above stays untouched.
            try:
                stereo_status = chem.stereo_status(*chem.stereo_counts(molecule))
            except chem.StructureError as exc:
                stereo_status = None
                reasons.add("unsupported_ligand")
                notes.append(
                    f"structure {structure_id}: toolkit could not assess the stereo of the "
                    f"selected fragment {selected}: {exc}"
                )
            else:
                notes.append(
                    f"structure {structure_id}: selected fragment {selected} has "
                    f"stereo_status {stereo_status!r}"
                )
        if (
            stereo_status in ("undefined", "partially_defined")
            and ligand["stereo_policy"] == "block_if_unspecified"
        ):
            reasons.add("stereo_unspecified")
            notes.append(
                f"structure {structure_id}: stereo_status {stereo_status!r} is not fully "
                "specified under stereo_policy 'block_if_unspecified'"
            )
        try:
            net_charge = chem.formal_charge(molecule)
        except chem.StructureError as exc:
            reasons.add("unsupported_ligand")
            notes.append(f"structure {structure_id}: formal charge failed: {exc}")
            molecule = None
        else:
            if (
                net_charge != source_structure["net_charge"]
                and ligand["charge_difference_policy"] == "block"
            ):
                reasons.add("net_charge_mismatch")
                notes.append(
                    f"structure {structure_id}: state net charge {net_charge!r} differs "
                    f"from the registered net_charge {source_structure['net_charge']!r} "
                    "under charge_difference_policy 'block'"
                )

    return {
        "source_structure": source_structure,
        "molecule": molecule,
        "net_charge": net_charge,
        "selected_fragment_index": selected,
        "reasons": reasons,
        "protonation_basis": _REGISTERED_PROTONATION_BASIS,
        "tautomer_basis": _REGISTERED_TAUTOMER_BASIS,
        "reference": None,
        "native_control": None,
    }


def resolve_ligand_state(
    protocol: Any,
    ligand_source: Any,
    *,
    registry: Sequence[Mapping[str, str]] = (),
    frozen_structure: FrozenStructure | None = None,
    selected_fragment_index: int | None = None,
) -> LigandState:
    """Validate inputs and resolve one ligand state, deciding blocking reasons before embedding.

    The returned state records ``resolved_protocol_id``; preparing it under any other protocol
    is refused, and for a frozen control the crystal reference is fingerprinted so that a
    later in-place edit is detected at preparation time.
    """
    protocol_id_value = validate_protocol(protocol)
    source = _validate_ligand_source(ligand_source)
    ligand = protocol["preparation"]["ligand"]
    kind = source["kind"]
    _check_supported_policies(ligand, kind)
    _check_toolkit_version(protocol)

    notes: list[str] = []
    if kind == "registered_structure":
        rows = _registry_rows(registry)
        resolved = _resolve_registered(
            source, rows, selected_fragment_index, ligand, notes
        )
    else:
        resolved = _resolve_control(
            protocol, source, frozen_structure, selected_fragment_index, notes
        )

    molecule = resolved["molecule"]
    state_smiles: str | None = None
    if molecule is not None:
        try:
            state_smiles = chem.canonical_smiles(molecule)
        except chem.StructureError as exc:
            resolved["reasons"].add("unsupported_ligand")
            notes.append(f"ligand state: toolkit could not write the canonical SMILES: {exc}")

    descriptor = _state_descriptor(
        ligand_source=source,
        source_structure=resolved["source_structure"],
        state_smiles=state_smiles,
        selected_fragment_index=resolved["selected_fragment_index"],
        ligand=ligand,
        net_charge=resolved["net_charge"],
    )
    ligand_state_id = _short_id("LSTATE-", descriptor)
    blocking = tuple(sorted(set(resolved["reasons"])))
    reference = resolved["reference"]
    state = LigandState(
        ligand_source=copy.deepcopy(source),
        descriptor=descriptor,
        ligand_state_id=ligand_state_id,
        resolved_protocol_id=protocol_id_value,
        source_structure=copy.deepcopy(resolved["source_structure"])
        if resolved["source_structure"] is not None
        else None,
        molecule=molecule,
        net_charge=resolved["net_charge"],
        selected_fragment_index=resolved["selected_fragment_index"],
        protonation_basis=resolved["protonation_basis"],
        tautomer_basis=resolved["tautomer_basis"],
        native_control=copy.deepcopy(resolved["native_control"])
        if resolved["native_control"] is not None
        else None,
        control_source_atoms=resolved.get("control_source_atoms"),
        reference=reference,
        reference_sha256=_reference_fingerprint(reference)
        if reference is not None
        else None,
        blocking_reasons=blocking,
        notes=tuple(sorted(set(notes))),
    )
    snapshot = _state_integrity_snapshot(state)
    return replace(
        state,
        _integrity_snapshot=snapshot,
    )


# --- record validation ----------------------------------------------------------------------
@cache
def _intermediate_validator() -> Any:
    schema = copy.deepcopy(load_schema(SCHEMA_NAME))
    for branch in schema["allOf"]:
        condition = branch.get("if", {})
        status = condition.get("properties", {}).get("status", {})
        if status.get("const") == "prepared":
            outputs = branch.get("then", {}).get("properties", {}).get("outputs", {})
            properties = outputs.get("properties", {})
            properties.pop("ligand_pdbqt", None)
    return schema_validator(schema)


def _validate_intermediate(record: Mapping[str, Any]) -> None:
    problems: list[str] = []
    errors = sorted(
        _intermediate_validator().iter_errors(record),
        key=lambda error: (
            tuple(str(part) for part in error.absolute_path),
            error.validator or "",
            error.message,
        ),
    )
    for error in errors:
        path = ".".join(str(part) for part in error.absolute_path) or "<root>"
        problems.append(f"{path}: {error.message}")
    if problems:
        raise RuntimeError(
            "ligand preparation record violates dock_ligand_preparation.schema.json "
            "(library bug): " + "; ".join(dict.fromkeys(problems))
        )


# --- preparation record binding (used by the PDBQT adapter) ----------------------------------
def record_snapshot_sha256(record: Mapping[str, Any]) -> str:
    """Return the SHA-256 digest of the canonical JSON of a preparation record.

    ``LigandPreparation.record_snapshot_sha256`` carries this digest of the record as it
    was when ``prepare_conformer`` returned, so a record edited afterwards no longer
    matches it.
    """
    return hashlib.sha256(_canonical_json(record)).hexdigest()


def conformer_identity_problems(record: Mapping[str, Any]) -> list[str]:
    """Check that the recorded conformer id is the one derived from seed and parameters.

    Returns sorted unique problem strings, each starting with the record field it
    concerns. A record with a null ``embedding_seed`` derives nothing: the schema already
    forces such a record to be blocked. A non-null seed must be a non-boolean Python int;
    malformed input is reported as a problem instead of being skipped or crashing. The
    link check prefixes every problem with the record's location; the problem texts are
    shared with it verbatim.
    """
    seed = record.get("embedding_seed")
    if seed is None:
        return []
    if isinstance(seed, bool) or not isinstance(seed, int):
        return [
            f"embedding_seed: must be a non-boolean Python int; got "
            f"{type(seed).__name__} {seed!r}"
        ]
    parameters = record.get("embedding_parameters")
    if not isinstance(parameters, Mapping):
        return [
            f"embedding_parameters: expected the embedding parameters "
            f"recorded for embedding_seed {seed!r}, got {parameters!r}; the conformer "
            "id cannot be derived"
        ]
    try:
        derived = conformer_id(record.get("ligand_state_id"), parameters, seed)
    except (TypeError, ValueError) as error:
        return [
            f"conformer_id: cannot derive the conformer id for "
            f"embedding_seed {seed!r} from embedding_parameters {parameters!r}: {error}"
        ]
    recorded = record.get("conformer_id")
    if derived == recorded:
        return []
    return [
        f"conformer_id: recorded {recorded!r} does not equal the conformer "
        f"id {derived!r} derived from ligand_state_id {record.get('ligand_state_id')!r}, "
        f"embedding_parameters {parameters!r} and embedding_seed {seed!r}"
    ]


def _state_identity_problems(
    protocol: Mapping[str, Any],
    record: Mapping[str, Any],
    molecule: Any | None,
) -> list[str]:
    """Re-derive the ligand state id and net charge from the record and the molecule.

    The descriptor is rebuilt with :func:`_state_descriptor` from the record's
    ``ligand_source``, ``source_structure`` and ``selected_fragment_index`` and the
    protocol's ``preparation.ligand`` rules; the canonical SMILES and formal charge are
    recomputed from ``molecule``, so the derived ``LSTATE-`` id and the recomputed charge
    can be compared with the record. Without a molecule the content-based part is
    skipped; the PDBQT adapter runs it later on the evidence molecule.
    """
    if molecule is None:
        return []
    preparation = protocol.get("preparation") if isinstance(protocol, Mapping) else None
    ligand = preparation.get("ligand") if isinstance(preparation, Mapping) else None
    if not isinstance(ligand, Mapping):
        return [
            "ligand_state_id: cannot re-derive the state identity because the protocol "
            "carries no preparation.ligand rules"
        ]
    ligand_source = record.get("ligand_source")
    source_structure = record.get("source_structure")
    problems: list[str] = []
    if not isinstance(ligand_source, Mapping):
        problems.append(
            f"ligand_source: expected a mapping, got {type(ligand_source).__name__}; "
            "the ligand state id cannot be re-derived"
        )
    if source_structure is not None and not isinstance(source_structure, Mapping):
        problems.append(
            f"source_structure: expected a mapping or null, got "
            f"{type(source_structure).__name__}; the ligand state id cannot be re-derived"
        )
    if problems:
        return problems
    try:
        state_smiles = chem.canonical_smiles(molecule)
        net_charge = chem.formal_charge(molecule)
    except chem.StructureError as exc:
        return [
            "ligand_state_id: the toolkit can no longer read the prepared molecule: "
            f"{exc}"
        ]
    try:
        descriptor = _state_descriptor(
            ligand_source=ligand_source,
            source_structure=source_structure,
            state_smiles=state_smiles,
            selected_fragment_index=record.get("selected_fragment_index"),
            ligand=ligand,
            net_charge=net_charge,
        )
        derived = _short_id("LSTATE-", descriptor)
    except (KeyError, TypeError, InputError) as exc:
        return [
            "ligand_state_id: cannot rebuild the state descriptor from the record and "
            f"the protocol ligand rules: {exc}"
        ]
    if derived != record.get("ligand_state_id"):
        problems.append(
            f"ligand_state_id: re-deriving it from ligand_source, source_structure, "
            f"selected_fragment_index and the protocol ligand rules gives {derived!r}, "
            f"but the record carries {record.get('ligand_state_id')!r}"
        )
    if net_charge != record.get("net_charge"):
        problems.append(
            f"net_charge: the prepared molecule gives {net_charge!r} but the record "
            f"carries {record.get('net_charge')!r}"
        )
    return problems


def preparation_record_problems(
    protocol: Mapping[str, Any],
    record: Any,
    molecule: Any | None = None,
) -> list[str]:
    """Return every way a ligand preparation record fails its own consistency checks.

    Returns sorted unique problem strings, each starting with the record field it
    concerns: the intermediate-schema violations, the conformer identity (the recorded
    ``conformer_id`` must be the one derived from ``ligand_state_id``, the embedding
    parameters and the seed) and, when a molecule is given, the ligand-state identity
    (the descriptor re-derived from the record and the molecule must reproduce the
    recorded ``ligand_state_id`` and ``net_charge``). Malformed input is reported as a
    problem, never a crash; an empty list means the record is consistent.
    """
    if not isinstance(record, Mapping):
        return [
            f"ligand_preparation.record: expected a mapping, got {type(record).__name__}"
        ]
    problems: list[str] = []
    for error in _intermediate_validator().iter_errors(record):
        path = ".".join(str(part) for part in error.absolute_path) or "<root>"
        problems.append(f"ligand_preparation.record.{path}: {error.message}")
    problems.extend(conformer_identity_problems(record))
    problems.extend(_state_identity_problems(protocol, record, molecule))
    return sorted(set(problems))


# --- conformer preparation ------------------------------------------------------------------
def _rotatable_bond_count(molecule: Any | None) -> int | None:
    if molecule is None:
        return None
    hydrogen_free = chem.molecule_from_smiles(chem.canonical_smiles(molecule))
    return chem.rotatable_bond_count(hydrogen_free)


@cache
def _directory_pattern() -> str:
    return load_schema(SCHEMA_NAME)["$defs"]["relative_path"]["pattern"]


def _validate_prepare_arguments(
    protocol: Mapping[str, Any], embedding_seed: int, directory: str, repeat: int
) -> dict[str, Any]:
    ligand = protocol["preparation"]["ligand"]
    seeds = ligand["embedding_seeds"]
    if (
        isinstance(embedding_seed, bool)
        or not isinstance(embedding_seed, int)
        or embedding_seed not in seeds
    ):
        raise InputError(
            f"embedding_seed {embedding_seed!r} is not one of the protocol embedding seeds",
            details=[f"preparation.ligand.embedding_seeds: {list(seeds)!r}"],
        )
    if isinstance(repeat, bool) or not isinstance(repeat, int) or repeat not in (1, 2):
        raise ValueError("repeat must be 1 or 2")
    if not isinstance(directory, str) or re.fullmatch(_directory_pattern(), directory) is None:
        raise ValueError(
            "directory must match the record relative_path pattern "
            f"{_directory_pattern()!r}"
        )
    return ligand


def _build_record(
    *,
    state: LigandState,
    protocol: Mapping[str, Any],
    protocol_id: str,
    conformer_key: str,
    status: str,
    stereo_preservation: dict[str, str],
    explicit_hydrogen_count: int | None,
    embedding_parameters: dict[str, Any] | None,
    embedding_seed: int | None,
    rotatable_bond_count: int | None,
    native_control: dict[str, Any] | None,
    outputs: dict[str, Any],
    reason_codes: Sequence[str],
) -> dict[str, Any]:
    ligand = protocol["preparation"]["ligand"]
    return {
        "schema_version": "1.0",
        "ligand_source": copy.deepcopy(state.ligand_source),
        "ligand_state_id": state.ligand_state_id,
        "conformer_id": conformer_key,
        "protocol_id": protocol_id,
        "status": status,
        "source_structure": copy.deepcopy(state.source_structure),
        "protonation_basis": state.protonation_basis,
        "tautomer_basis": state.tautomer_basis,
        "rule_version": protocol["protocol_version"],
        "net_charge": state.net_charge,
        "net_charge_change_declared": ligand["charge_difference_policy"]
        == "allow_declared_difference",
        "selected_fragment_index": state.selected_fragment_index,
        "stereo_preservation": stereo_preservation,
        "explicit_hydrogen_count": explicit_hydrogen_count,
        "embedding_parameters": copy.deepcopy(embedding_parameters)
        if embedding_parameters is not None
        else None,
        "embedding_seed": embedding_seed,
        "rotatable_bond_count": rotatable_bond_count,
        "native_control": copy.deepcopy(native_control)
        if native_control is not None
        else None,
        "outputs": copy.deepcopy(outputs),
        "reason_codes": sorted(set(reason_codes)),
    }


def _no_outputs() -> dict[str, Any]:
    return {
        "ligand_sdf": None,
        "ligand_pdbqt": None,
        "crystal_reference": None,
    }


def _run_embedding_once(
    state: LigandState,
    ligand: Mapping[str, Any],
    seed: int,
) -> dict[str, Any]:
    """Run the pre-output embedding pipeline on a fresh explicit-hydrogen copy."""
    notes: list[str] = []
    reasons: set[str] = set()
    molecule = chem.with_hydrogens(state.molecule)
    expected = [element for element in chem.stereo_elements(molecule) if element["specified"]]
    unspecified = [
        element for element in chem.stereo_elements(molecule) if not element["specified"]
    ]
    hydrogen_count = chem.explicit_hydrogen_count(molecule)
    result: dict[str, Any] = {
        "molecule": None,
        "reasons": reasons,
        "notes": notes,
        "stereo_preservation": {
            "prepared_stereo_status": "not_assessed",
            "status": "not_assessed",
        },
        "hydrogen_count": hydrogen_count,
        "rmsd": None,
    }

    try:
        embedded = chem.embed(molecule, seed)
    except chem.StructureError as exc:
        notes.append(f"embedding failed for seed {seed}: {exc}")
        embedded = False
    if not embedded:
        reasons.add("embedding_failed")
        if not any(note.startswith("embedding failed") for note in notes):
            notes.append(f"embedding failed for seed {seed}")
        return result

    if ligand["force_field_optimize"]:
        force_field = ligand["force_field"]
        try:
            code = chem.optimize(molecule, force_field)
        except chem.StructureError as exc:
            code = -1
            notes.append(f"force field {force_field!r} failed: {exc}")
        if code == -1:
            reasons.add("unsupported_ligand")
            notes.append(
                f"force field {force_field!r} has no parameters for this molecule"
            )
            return result
        if code == 1:
            reasons.add("embedding_failed")
            notes.append(
                f"force field {force_field!r} did not converge within the toolkit budget"
            )
            return result
        if code != 0:
            reasons.add("embedding_failed")
            notes.append(
                f"force field {force_field!r} returned unexpected status {code}"
            )
            return result

    try:
        chem.stereo_from_coordinates(molecule)
    except chem.StructureError as exc:
        reasons.add("preparation_failed")
        notes.append(f"stereochemistry could not be assigned from the 3D coordinates: {exc}")
        result["stereo_compared"] = False
        return result

    expected_map = {
        (element["type"], element["center"]): element["descriptor"]
        for element in expected
    }
    actual_map = {
        (element["type"], element["center"]): element["descriptor"]
        for element in chem.stereo_elements(molecule)
    }
    mismatches = [
        f"{key}: expected {descriptor!r}, got {actual_map.get(key)!r}"
        for key, descriptor in sorted(expected_map.items())
        if actual_map.get(key) != descriptor
    ]
    prepared_status = chem.stereo_status(*chem.stereo_counts(molecule))
    if mismatches:
        reasons.add("stereo_mismatch")
        notes.append("prepared stereochemistry changed: " + "; ".join(mismatches))
        result["stereo_preservation"] = {
            "prepared_stereo_status": prepared_status,
            "status": "changed",
        }
    else:
        result["stereo_preservation"] = {
            "prepared_stereo_status": prepared_status,
            "status": "preserved",
        }
    result["stereo_compared"] = True
    if unspecified:
        notes.append(
            f"{len(unspecified)} unspecified stereo element(s) received a seed-dependent "
            "configuration from embedding"
        )

    if state.native_control is not None:
        try:
            rmsd = chem.heavy_atom_rmsd(molecule, state.reference)
        except chem.StructureError as exc:
            reasons.add("preparation_failed")
            notes.append(f"heavy-atom RMSD against the crystal reference failed: {exc}")
            rmsd = None
        else:
            if not (rmsd > 0):
                reasons.add("preparation_failed")
                notes.append(
                    "the start conformer coincides with the crystal coordinates "
                    f"(heavy-atom RMSD {rmsd!r})"
                )
                rmsd = None
        result["rmsd"] = rmsd

    if state.native_control is not None:
        expected_hydrogens = state.native_control["hydrogen_atom_count"]
        actual_hydrogens = chem.explicit_hydrogen_count(molecule)
        if actual_hydrogens != expected_hydrogens:
            reasons.add("unsupported_ligand")
            notes.append(
                f"control component: the prepared molecule has {actual_hydrogens} explicit "
                f"hydrogen(s), but _chem_comp_atom lists {expected_hydrogens}"
            )

    result["molecule"] = molecule
    return result


def prepare_conformer(
    state: LigandState,
    protocol: Any,
    embedding_seed: int,
    *,
    directory: str = "ligands",
    repeat: int = 1,
) -> LigandPreparation:
    """Prepare one conformer of one resolved ligand state; nothing is written to disk.

    The state must have been resolved under exactly this protocol, and its molecule and
    nested records must still reproduce the identity the state was given at resolution; for a
    frozen control the crystal reference is re-fingerprinted as well. Any drift, any other
    protocol, or a protocol whose policies or RDKit version resolution would have refused,
    raises :class:`InputError` before anything is embedded or recorded. Every record,
    including a record blocked before embedding, carries the planned ``embedding_seed`` and
    the protocol ``embedding_parameters``.
    """
    protocol_id = validate_protocol(protocol)
    ligand_source = state.ligand_source
    kind = ligand_source.get("kind") if isinstance(ligand_source, Mapping) else None
    if state.resolved_protocol_id != protocol_id:
        raise InputError(
            "ligand state was resolved under a different protocol",
            details=[
                f"ligand_state.resolved_protocol_id: {state.resolved_protocol_id!r}",
                f"protocol: this protocol derives {protocol_id!r}",
                "the ligand state must be resolved again under this protocol",
            ],
        )
    ligand_rules = protocol["preparation"]["ligand"]
    _check_supported_policies(ligand_rules, kind)
    _check_toolkit_version(protocol)
    _check_reference_identity(state)
    _check_state_identity(state, ligand_rules)
    _check_state_integrity(state)
    ligand = _validate_prepare_arguments(protocol, embedding_seed, directory, repeat)
    embedding_parameters = {
        "force_field_optimize": ligand["force_field_optimize"],
        "force_field": ligand["force_field"],
    }
    conformer_key = conformer_id(
        state.ligand_state_id, embedding_parameters, embedding_seed
    )
    if state.blocking_reasons:
        record = _build_record(
            state=state,
            protocol=protocol,
            protocol_id=protocol_id,
            conformer_key=conformer_key,
            status="blocked",
            stereo_preservation={
                "prepared_stereo_status": "not_assessed",
                "status": "not_assessed",
            },
            explicit_hydrogen_count=None,
            embedding_parameters=embedding_parameters,
            embedding_seed=embedding_seed,
            rotatable_bond_count=_rotatable_bond_count(state.molecule),
            native_control=state.native_control,
            outputs=_no_outputs(),
            reason_codes=state.blocking_reasons,
        )
        _validate_intermediate(record)
        return LigandPreparation(
            record=record,
            files={},
            molecule=None,
            notes=tuple(sorted(set(state.notes))),
            control_source_atoms=state.control_source_atoms,
        )

    if state.molecule is None:
        raise InputError("a ligand state without a molecule cannot be prepared")

    notes: list[str] = list(state.notes)
    first = _run_embedding_once(state, ligand, embedding_seed)
    notes.extend(first["notes"])
    reasons = set(first["reasons"])
    stereo_preservation = first["stereo_preservation"]
    hydrogen_count = first["hydrogen_count"]
    rmsd = first["rmsd"]
    molecule = first["molecule"]

    if reasons or molecule is None:
        return _blocked_after_embedding(
            state=state,
            protocol=protocol,
            protocol_id=protocol_id,
            conformer_key=conformer_key,
            reasons=reasons,
            stereo_preservation=stereo_preservation,
            hydrogen_count=hydrogen_count,
            embedding_parameters=embedding_parameters,
            embedding_seed=embedding_seed,
            rmsd=rmsd,
            notes=notes,
        )

    name = f"{state.ligand_state_id}_{conformer_key}"
    if repeat == 2:
        second = _run_embedding_once(state, ligand, embedding_seed)
        notes.extend(second["notes"])
        if second["reasons"] or second["molecule"] is None:
            detail = ", ".join(sorted(set(second["reasons"]))) or "no molecule"
            raise InputError(
                f"ligand {state.ligand_state_id} seed {embedding_seed}: the repeated "
                f"preparation failed ({detail}); the environment is not reproducible",
                details=[
                    f"ligand_state_id: {state.ligand_state_id}",
                    f"embedding_seed: {embedding_seed}",
                    f"repeat_reasons: {detail}",
                ],
            )
        first_bytes = chem.sdf_bytes(molecule, name)
        second_bytes = chem.sdf_bytes(second["molecule"], name)
        if first_bytes != second_bytes:
            first_sha = hashlib.sha256(first_bytes).hexdigest()
            second_sha = hashlib.sha256(second_bytes).hexdigest()
            raise InputError(
                f"ligand {state.ligand_state_id} seed {embedding_seed}: preparing the "
                "conformer twice gave different SDF bytes; the environment is not reproducible",
                details=[
                    f"ligand_state_id: {state.ligand_state_id}",
                    f"embedding_seed: {embedding_seed}",
                    f"first_sha256: {first_sha}",
                    f"second_sha256: {second_sha}",
                ],
            )
        notes.append("repeat identical")

    sdf = chem.sdf_bytes(molecule, name)
    sdf_path = f"{directory}/{name}.sdf"
    outputs: dict[str, Any] = {
        "ligand_sdf": {
            "path": sdf_path,
            "sha256": hashlib.sha256(sdf).hexdigest(),
        },
        "ligand_pdbqt": None,
        "crystal_reference": None,
    }
    files: dict[str, bytes] = {"ligand_sdf": sdf}
    native_control: dict[str, Any] | None = None
    if state.native_control is not None:
        native_control = copy.deepcopy(state.native_control)
        native_control["start_conformer_rmsd_angstrom"] = rmsd
        pdb_id = state.ligand_source["pdb_id"]
        comp_id = state.ligand_source["control_comp_id"]
        label_asym_id = state.ligand_source["control_label_asym_id"]
        crystal_name = f"{pdb_id}_{comp_id}_{label_asym_id}"
        crystal_bytes = chem.sdf_bytes(state.reference, crystal_name)
        crystal_path = f"{directory}/{crystal_name}.crystal.sdf"
        outputs["crystal_reference"] = {
            "path": crystal_path,
            "sha256": hashlib.sha256(crystal_bytes).hexdigest(),
        }
        files["crystal_reference"] = crystal_bytes

    record = _build_record(
        state=state,
        protocol=protocol,
        protocol_id=protocol_id,
        conformer_key=conformer_key,
        status="prepared",
        stereo_preservation=stereo_preservation,
        explicit_hydrogen_count=hydrogen_count,
        embedding_parameters=embedding_parameters,
        embedding_seed=embedding_seed,
        rotatable_bond_count=_rotatable_bond_count(state.molecule),
        native_control=native_control,
        outputs=outputs,
        reason_codes=[],
    )
    _validate_intermediate(record)
    return LigandPreparation(
        record=record,
        files=files,
        molecule=molecule,
        notes=tuple(sorted(set(notes))),
        control_source_atoms=state.control_source_atoms,
    )


def _blocked_after_embedding(
    *,
    state: LigandState,
    protocol: Mapping[str, Any],
    protocol_id: str,
    conformer_key: str,
    reasons: set[str],
    stereo_preservation: dict[str, str],
    hydrogen_count: int,
    embedding_parameters: dict[str, Any],
    embedding_seed: int,
    rmsd: float | None,
    notes: list[str],
) -> LigandPreparation:
    native_control: dict[str, Any] | None = None
    if state.native_control is not None:
        native_control = copy.deepcopy(state.native_control)
        native_control["start_conformer_rmsd_angstrom"] = rmsd
    record = _build_record(
        state=state,
        protocol=protocol,
        protocol_id=protocol_id,
        conformer_key=conformer_key,
        status="blocked",
        stereo_preservation=stereo_preservation,
        explicit_hydrogen_count=hydrogen_count,
        embedding_parameters=embedding_parameters,
        embedding_seed=embedding_seed,
        rotatable_bond_count=_rotatable_bond_count(state.molecule),
        native_control=native_control,
        outputs=_no_outputs(),
        reason_codes=reasons,
    )
    _validate_intermediate(record)
    return LigandPreparation(
        record=record,
        files={},
        molecule=None,
        notes=tuple(sorted(set(notes))),
        control_source_atoms=state.control_source_atoms,
    )


def prepare_ligand(
    protocol: Any,
    ligand_source: Any,
    *,
    embedding_seed: int,
    registry: Sequence[Mapping[str, str]] = (),
    frozen_structure: FrozenStructure | None = None,
    selected_fragment_index: int | None = None,
    directory: str = "ligands",
    repeat: int = 1,
) -> LigandPreparation:
    """Resolve one ligand state and prepare one conformer of it."""
    state = resolve_ligand_state(
        protocol,
        ligand_source,
        registry=registry,
        frozen_structure=frozen_structure,
        selected_fragment_index=selected_fragment_index,
    )
    return prepare_conformer(
        state,
        protocol,
        embedding_seed,
        directory=directory,
        repeat=repeat,
    )


__all__ = [
    "CONFORMER_DERIVATION",
    "STATE_DERIVATION",
    "FrozenStructure",
    "LigandPreparation",
    "LigandState",
    "conformer_id",
    "conformer_identity_problems",
    "prepare_conformer",
    "prepare_ligand",
    "preparation_record_problems",
    "record_snapshot_sha256",
    "resolve_ligand_state",
]
