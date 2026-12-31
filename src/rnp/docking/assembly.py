"""Deterministic enumeration of one frozen, explicitly declared biological assembly.

This library reads only a structure file already verified by
:func:`rnp.receptors.frozen.open_acquisition`, rechecks the exact structure bytes, derives the
protein and non-protein chain instances named by one assembly's ``pdbx_struct_assembly_gen``
rows, and returns a schema-valid record. It does not prepare a receptor, expand symmetry
operations, cut chains around a pocket, write files, contact the network, or claim that any
chain or assembly supports docking or binding. A blocked result reports observed evidence and
reasons for a later decision; it is not an experimental result.
"""

from __future__ import annotations

import hashlib
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from ..config import validate_document
from ..errors import ConfigError, InputError, describe, safe_text
from ..receptors.frozen import Acquisition, open_acquisition
from ..receptors.mmcif import MmcifError, read_mmcf
from .admission import G10Admission
from .protocol import validate_protocol

SCHEMA_NAME = "dock_assembly_enumeration"
STATUS_ENUMERATED = "enumerated"
STATUS_BLOCKED = "blocked"

PROTEIN_ENTITY_TYPES = frozenset({"polypeptide(L)", "polypeptide(D)"})

#: The mmCIF categories and tags consumed for one assembly enumeration. The reader lower-cases
#: parsed tags, so :data:`_READING_WANTED` adapts these conventional public spellings to it.
ASSEMBLY_WANTED: Mapping[str, tuple[str, ...]] = {
    "entry": ("id",),
    "entity": ("id", "type"),
    "struct_asym": ("id", "entity_id"),
    "pdbx_struct_assembly": (
        "id",
        "details",
        "method_details",
        "oligomeric_details",
        "oligomeric_count",
    ),
    "pdbx_struct_assembly_gen": ("assembly_id", "oper_expression", "asym_id_list"),
    "pdbx_struct_oper_list": ("id", "type", "name", "symmetry_operation"),
    "atom_site": (
        "group_PDB",
        "label_comp_id",
        "label_asym_id",
        "label_entity_id",
        "auth_asym_id",
        "pdbx_PDB_model_num",
    ),
}
_READING_WANTED = {
    category: tuple(tag.lower() for tag in tags)
    for category, tags in ASSEMBLY_WANTED.items()
}

REASON_ASSEMBLY_DRIFT = "assembly_drift"
REASON_INSTANCE_WITHOUT_COORDINATES = "assembly_instance_without_coordinates"
REASON_DECLARED_CHAIN_ABSENT = "declared_chain_absent"
REASON_INSTANCE_IDENTITY_CONFLICT = "instance_identity_conflict"
REASON_MULTIPLE_MODELS = "multiple_models"
REASON_NO_RETAINED_PROTEIN_CHAIN = "no_retained_protein_chain"
REASON_SYMMETRY_EXPANSION_REQUIRED = "symmetry_expansion_required"
REASON_UNKNOWN_ASSEMBLY_INSTANCE = "unknown_assembly_instance"

#: The closed reason-code vocabulary, in the schema and returned records' lexical order.
ASSEMBLY_REASON_CODES: tuple[str, ...] = (
    REASON_ASSEMBLY_DRIFT,
    REASON_INSTANCE_WITHOUT_COORDINATES,
    REASON_DECLARED_CHAIN_ABSENT,
    REASON_INSTANCE_IDENTITY_CONFLICT,
    REASON_MULTIPLE_MODELS,
    REASON_NO_RETAINED_PROTEIN_CHAIN,
    REASON_SYMMETRY_EXPANSION_REQUIRED,
    REASON_UNKNOWN_ASSEMBLY_INSTANCE,
)

_PDB_ID = re.compile(r"^[0-9A-Za-z]{4}\Z")
_ACCESSION = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\Z"
)
_ASSEMBLY_ID = re.compile(r"^[^\s](?:[^\t\r\n]*[^\s])?\Z")
_DIGITS = re.compile(r"^[0-9]+\Z")
_CHAIN_LABEL = re.compile(r"^[A-Za-z0-9]+\Z")
_POSITIVE_INTEGER = re.compile(r"^[1-9][0-9]*\Z")
_DECLARED_KEYS = frozenset({"entity_id", "label_asym_id", "auth_asym_id"})


@dataclass(frozen=True)
class _Observation:
    """One internal finding: the text to report and its closed reason code."""

    text: str
    code: str


@dataclass(frozen=True)
class AssemblyEnumeration:
    """A schema-valid record and its deterministic field-addressed problems."""

    record: dict[str, Any]
    problems: tuple[str, ...]

    @property
    def status(self) -> str:
        """The record's ``enumerated`` or ``blocked`` status."""
        return self.record["status"]

    @property
    def retained_chains(self) -> tuple[dict[str, str], ...]:
        """The retained protein-chain rows in record order."""
        return tuple(self.record["retained_protein_chains"])


def _declared_chain_rows(
    declared_chains: Sequence[Mapping[str, str]] | None,
) -> list[dict[str, str]]:
    """Validate and sort declared chain rows without accepting strings or mappings."""
    if declared_chains is None:
        return []
    if (
        isinstance(declared_chains, (str, Mapping))
        or not isinstance(declared_chains, Sequence)
    ):
        raise InputError("declared_chains must be a sequence of mappings or None")
    rows: list[dict[str, str]] = []
    seen: set[tuple[str, str, str]] = set()
    problems: list[str] = []
    for index, row in enumerate(declared_chains):
        location = f"declared_chains[{index}]"
        if not isinstance(row, Mapping):
            problems.append(f"{location}: expected a mapping")
            continue
        keys = set(row)
        if keys != _DECLARED_KEYS or not all(isinstance(key, str) for key in keys):
            missing = sorted(_DECLARED_KEYS - keys)
            extra = sorted(describe(key) for key in keys - _DECLARED_KEYS)
            fields = []
            if missing:
                fields.append(f"missing {missing!r}")
            if extra:
                fields.append(f"unexpected {extra!r}")
            problems.append(
                f"{location}: exactly entity_id, label_asym_id and auth_asym_id are "
                f"required; {', '.join(fields)}"
            )
            continue
        values = {field: row[field] for field in _DECLARED_KEYS}
        for field, value in values.items():
            pattern = _DIGITS if field == "entity_id" else _CHAIN_LABEL
            if not isinstance(value, str) or pattern.fullmatch(value) is None:
                problems.append(
                    f"{location}.{field}: {describe(value)} is not a valid chain field"
                )
        if any(not isinstance(value, str) for value in values.values()):
            continue
        key = (values["entity_id"], values["label_asym_id"], values["auth_asym_id"])
        if key in seen:
            problems.append(f"{location}: duplicate declared chain {key!r}")
        else:
            seen.add(key)
            rows.append(dict(values))
    if problems:
        raise InputError("invalid declared assembly chains", details=sorted(problems))
    return sorted(rows, key=lambda row: row["label_asym_id"])


def _entry_id(block) -> str | None:
    value = block.value("entry", "id")
    if value is not None:
        return value
    rows = block.rows("entry")
    return rows[0].get("id") if rows else None


def _known(value: str | None) -> bool:
    return value is not None and bool(value.strip()) and value not in ("?", ".")


def _entity_and_instance_maps(
    block,
) -> tuple[dict[str, str], dict[str, str], list[_Observation]]:
    """Read entity identities and struct_asym instance identities, preserving duplicates."""
    observations: list[_Observation] = []
    entities: dict[str, str] = {}
    entity_seen: set[str] = set()
    for row in block.rows("entity"):
        entity_id = row.get("id")
        if (
            _known(entity_id)
            and _DIGITS.fullmatch(entity_id) is None
        ):
            observations.append(
                _Observation(
                    f"_entity: entity_id {entity_id!r} is not a numeric identifier",
                    REASON_INSTANCE_IDENTITY_CONFLICT,
                )
            )
            continue
        if entity_id in entity_seen:
            observations.append(
                _Observation(
                    f"_entity: duplicate entity_id {entity_id!r}",
                    REASON_INSTANCE_IDENTITY_CONFLICT,
                )
            )
            continue
        entity_seen.add(entity_id)
        entity_type = row.get("type")
        if _known(entity_id) and _known(entity_type) and entity_type.strip() == entity_type:
            entities[entity_id] = entity_type
        elif _known(entity_id):
            observations.append(
                _Observation(
                    f"_entity: entity {entity_id!r} has unknown or malformed type "
                    f"{entity_type!r}",
                    REASON_INSTANCE_IDENTITY_CONFLICT,
                )
            )

    struct_instances: dict[str, str] = {}
    instance_seen: set[str] = set()
    for row in block.rows("struct_asym"):
        label = row.get("id")
        if _known(label) and _CHAIN_LABEL.fullmatch(label) is None:
            observations.append(
                _Observation(
                    f"_struct_asym: label_asym_id {label!r} has invalid chain syntax",
                    REASON_INSTANCE_IDENTITY_CONFLICT,
                )
            )
            continue
        if label in instance_seen:
            observations.append(
                _Observation(
                    f"_struct_asym: duplicate label_asym_id {label!r}",
                    REASON_INSTANCE_IDENTITY_CONFLICT,
                )
            )
            continue
        instance_seen.add(label)
        entity_id = row.get("entity_id")
        if _known(label):
            if _known(entity_id) and _DIGITS.fullmatch(entity_id) is not None:
                struct_instances[label] = entity_id
            else:
                observations.append(
                    _Observation(
                        f"_struct_asym: instance {label!r} has invalid entity_id "
                        f"{entity_id!r}",
                        REASON_INSTANCE_IDENTITY_CONFLICT,
                    )
                )
    return entities, struct_instances, observations


def _assembly_rows(
    block, assembly_id: str
) -> tuple[list[dict[str, str]], list[_Observation]]:
    observations: list[_Observation] = []
    if block.has("pdbx_struct_assembly"):
        assembly_present = any(
            row.get("id") == assembly_id for row in block.rows("pdbx_struct_assembly")
        )
    else:
        assembly_present = False
    if not assembly_present:
        observations.append(
            _Observation(
                f"pdbx_struct_assembly: assembly_id {assembly_id!r} is absent",
                REASON_ASSEMBLY_DRIFT,
            )
        )

    if not block.has("pdbx_struct_assembly_gen"):
        observations.append(
            _Observation(
                f"pdbx_struct_assembly_gen: assembly_id {assembly_id!r} has no rows",
                REASON_ASSEMBLY_DRIFT,
            )
        )
        return [], observations
    gen_rows = [
        row
        for row in block.rows("pdbx_struct_assembly_gen")
        if row.get("assembly_id") == assembly_id
    ]
    if not gen_rows:
        observations.append(
            _Observation(
                f"pdbx_struct_assembly_gen: assembly_id {assembly_id!r} has no rows",
                REASON_ASSEMBLY_DRIFT,
            )
        )
    return gen_rows, observations


def _operation_facts(
    block, gen_rows: list[dict[str, str]]
) -> tuple[bool, list[str], list[_Observation]]:
    observations: list[_Observation] = []
    if not gen_rows or not all("oper_expression" in row for row in gen_rows):
        observations.append(
            _Observation(
                "pdbx_struct_assembly_gen: oper_expression column is missing or incomplete",
                REASON_ASSEMBLY_DRIFT,
            )
        )
        return False, [], observations
    raw_expressions = {row["oper_expression"] for row in gen_rows}
    malformed = sorted(
        expression
        for expression in raw_expressions
        if not expression or any(char.isspace() for char in expression)
    )
    if malformed:
        observations.append(
            _Observation(
                "pdbx_struct_assembly_gen.oper_expression: expressions must be non-blank "
                f"single tokens, observed {malformed!r}",
                REASON_ASSEMBLY_DRIFT,
            )
        )
    expressions = sorted(
        expression
        for expression in raw_expressions
        if expression and not any(char.isspace() for char in expression)
    )
    requires_symmetry = any(expression not in ("1", ".") for expression in expressions)
    oper_rows = block.rows("pdbx_struct_oper_list") if block.has("pdbx_struct_oper_list") else []
    identity_ops = [row for row in oper_rows if row.get("id") == "1"]
    if len(identity_ops) != 1 or identity_ops[0].get("type") != "identity operation":
        requires_symmetry = True
    if requires_symmetry:
        observations.append(
            _Observation(
                "pdbx_struct_assembly_gen: symmetry expansion is required or the identity "
                f"operation '1' is unavailable (expressions {expressions!r}, "
                f"oper_list id '1' rows {len(identity_ops)})",
                REASON_SYMMETRY_EXPANSION_REQUIRED,
            )
        )
    return requires_symmetry, expressions, observations


def _listed_labels(
    gen_rows: list[dict[str, str]]
) -> tuple[list[str], list[_Observation]]:
    labels: set[str] = set()
    observations: list[_Observation] = []
    for index, row in enumerate(gen_rows):
        raw = row.get("asym_id_list", "")
        tokens = [token.strip() for token in raw.split(",")]
        if not raw.strip() or all(token in ("", ".", "?") for token in tokens):
            observations.append(
                _Observation(
                    f"pdbx_struct_assembly_gen[{index}].asym_id_list: {raw!r} names no "
                    "usable assembly instance",
                    REASON_ASSEMBLY_DRIFT,
                )
            )
            continue
        labels.update(token for token in tokens if token not in ("", ".", "?"))
    return sorted(labels), observations


def _model_count(block, atom_rows: list[dict[str, str]]) -> int:
    """Return one when no model-number column is present, else the distinct positive values."""
    if not any("pdbx_pdb_model_num" in row for row in atom_rows):
        return 1
    values: set[int] = set()
    for index, row in enumerate(atom_rows):
        token = row.get("pdbx_pdb_model_num", ".")
        if _POSITIVE_INTEGER.fullmatch(token) is None:
            raise InputError(
                f"atom_site[{index}].pdbx_pdb_model_num: {token!r} is not a positive "
                "integer model number"
            )
        values.add(int(token))
    return len(values) or 1


def _instance_facts(
    atom_rows: list[dict[str, str]],
    assembly_instances: Sequence[Mapping[str, str]],
    entities: Mapping[str, str],
) -> tuple[
    list[dict[str, str]], list[dict[str, str]], list[_Observation]
]:
    """Derive stable protein and non-protein identities for the listed known instances."""
    observations: list[_Observation] = []
    rows_by_label: dict[str, list[dict[str, str]]] = {}
    for index, row in enumerate(atom_rows):
        label = row.get("label_asym_id")
        if not _known(label) or _CHAIN_LABEL.fullmatch(label) is None:
            raise InputError(
                f"atom_site[{index}].label_asym_id: {label!r} is not a valid "
                "non-empty chain label"
            )
        rows_by_label.setdefault(label, []).append(row)

    protein_rows: list[dict[str, str]] = []
    other_rows: list[dict[str, str]] = []
    for instance in assembly_instances:
        label = instance["label_asym_id"]
        entity_id = instance["entity_id"]
        location = f"assembly_instances: label_asym_id {label!r}"
        rows = rows_by_label.get(label, [])
        if not rows:
            observations.append(
                _Observation(
                    f"{location} has no _atom_site rows",
                    REASON_INSTANCE_WITHOUT_COORDINATES,
                )
            )
            continue
        entity_type = entities[entity_id]
        for row in rows:
            atom_entity_id = row.get("label_entity_id")
            if not _known(atom_entity_id) or _DIGITS.fullmatch(atom_entity_id) is None:
                observations.append(
                    _Observation(
                        f"{location} has unknown or invalid _atom_site.label_entity_id "
                        f"{atom_entity_id!r}; instance identity must be explicit on "
                        "every atom row",
                        REASON_INSTANCE_IDENTITY_CONFLICT,
                    )
                )
            elif atom_entity_id != entity_id:
                observations.append(
                    _Observation(
                        f"{location} has conflicting _atom_site.label_entity_id "
                        f"{atom_entity_id!r}; _struct_asym says {entity_id!r}",
                        REASON_INSTANCE_IDENTITY_CONFLICT,
                    )
                )

        if entity_type in PROTEIN_ENTITY_TYPES:
            atom_chain_rows = [row for row in rows if row.get("group_pdb") == "ATOM"]
            unknown_auth = [
                row
                for row in atom_chain_rows
                if not _known(row.get("auth_asym_id"))
                or _CHAIN_LABEL.fullmatch(row["auth_asym_id"]) is None
            ]
            auth_values = sorted(
                {
                    row["auth_asym_id"]
                    for row in atom_chain_rows
                    if _known(row.get("auth_asym_id"))
                    and _CHAIN_LABEL.fullmatch(row["auth_asym_id"]) is not None
                }
            )
            if not atom_chain_rows or unknown_auth or len(auth_values) != 1:
                observations.append(
                    _Observation(
                        f"{location} must have ATOM rows with one explicit "
                        f"_atom_site.auth_asym_id per instance (ATOM rows "
                        f"{len(atom_chain_rows)}, unknown auth_asym_id rows "
                        f"{len(unknown_auth)}, observed {auth_values!r})",
                        REASON_INSTANCE_IDENTITY_CONFLICT,
                    )
                )
                continue
            protein_rows.append(
                {
                    "entity_id": entity_id,
                    "label_asym_id": label,
                    "auth_asym_id": auth_values[0],
                }
            )
            continue

        comp_ids = sorted(
            {
                row.get("label_comp_id", "")
                for row in rows
                if _known(row.get("label_comp_id"))
                and row["label_comp_id"].strip() == row["label_comp_id"]
            }
        )
        unknown_comp = [
            row
            for row in rows
            if not _known(row.get("label_comp_id"))
            or row["label_comp_id"].strip() != row["label_comp_id"]
        ]
        if not comp_ids or unknown_comp:
            observations.append(
                _Observation(
                    f"{location} must have explicit _atom_site.label_comp_id values on "
                    f"every atom row (unknown rows {len(unknown_comp)})",
                    REASON_INSTANCE_IDENTITY_CONFLICT,
                )
            )
            continue
        other_rows.append(
            {
                "entity_id": entity_id,
                "label_asym_id": label,
                "comp_ids": comp_ids,
            }
        )

    return (
        sorted(protein_rows, key=lambda row: row["label_asym_id"]),
        sorted(other_rows, key=lambda row: row["label_asym_id"]),
        observations,
    )


def _retained_rows(
    protein_rows: Sequence[Mapping[str, str]],
    declared_rows: Sequence[Mapping[str, str]],
    policy: str,
) -> tuple[list[dict[str, str]], list[_Observation]]:
    """Apply the protocol's chain policy and require every declaration to resolve."""
    observations: list[_Observation] = []
    protein_keys = {
        (row["entity_id"], row["label_asym_id"], row["auth_asym_id"])
        for row in protein_rows
    }
    for index, declared in enumerate(declared_rows):
        key = (declared["entity_id"], declared["label_asym_id"], declared["auth_asym_id"])
        if key not in protein_keys:
            observations.append(
                _Observation(
                    f"declared_chains[{index}]: no protein instance matches entity_id "
                    f"{key[0]!r}, label_asym_id {key[1]!r}, auth_asym_id {key[2]!r}",
                    REASON_DECLARED_CHAIN_ABSENT,
                )
            )

    if policy == "all_assembly_protein_chains":
        retained = [dict(row) for row in protein_rows]
    else:
        declared_keys = {
            (row["entity_id"], row["label_asym_id"], row["auth_asym_id"])
            for row in declared_rows
        } & protein_keys
        retained = [
            dict(row)
            for row in protein_rows
            if (row["entity_id"], row["label_asym_id"], row["auth_asym_id"])
            in declared_keys
        ]
    if not retained:
        observations.append(
            _Observation(
                "protein_chains: no assembly protein instance is retained",
                REASON_NO_RETAINED_PROTEIN_CHAIN,
            )
        )
    return sorted(retained, key=lambda row: row["label_asym_id"]), observations


def _record(
    *,
    pdb_id: str,
    accession: str,
    assembly_id: str,
    identity: str,
    policy: str,
    acquisition: Acquisition,
    structure_file: Mapping[str, str],
    requires_symmetry: bool,
    oper_expressions: Sequence[str],
    assembly_instances: Sequence[Mapping[str, str]],
    protein_rows: Sequence[Mapping[str, str]],
    other_rows: Sequence[Mapping[str, str]],
    model_count: int,
    observations: Sequence[_Observation],
    declared_rows: Sequence[Mapping[str, str]],
) -> AssemblyEnumeration:
    problems = [item.text for item in observations]
    reason_codes = {item.code for item in observations}
    retained_rows, retain_observations = _retained_rows(
        protein_rows, declared_rows, policy
    )
    problems.extend(item.text for item in retain_observations)
    reason_codes.update(item.code for item in retain_observations)
    status = STATUS_BLOCKED if reason_codes else STATUS_ENUMERATED
    if status == STATUS_BLOCKED:
        retained_rows = []
        output_protein_rows: list[dict[str, str]] = []
        output_other_rows: list[dict[str, str]] = []
    else:
        output_protein_rows = [dict(row) for row in protein_rows]
        output_other_rows = [dict(row) for row in other_rows]

    record = {
        "schema_version": "1.0",
        "pdb_id": pdb_id,
        "accession": accession,
        "assembly_id": assembly_id,
        "protocol_id": identity,
        "protein_chain_policy": policy,
        "acquisition_id": acquisition.record["acquisition_id"],
        "acquisition_record_sha256": acquisition.record_sha256,
        "structure_file": dict(structure_file),
        "model_count": model_count,
        "requires_symmetry_expansion": requires_symmetry,
        "oper_expressions": list(oper_expressions),
        "assembly_instances": [dict(row) for row in assembly_instances],
        "protein_chains": output_protein_rows,
        "retained_protein_chains": retained_rows,
        "other_instances": output_other_rows,
        "status": status,
        "reason_codes": sorted(reason_codes),
    }
    location = f"assembly[{pdb_id}/{assembly_id}]"
    prefixed_problems = tuple(
        f"{location}: {problem}" for problem in sorted(set(problems))
    )
    try:
        validate_document(record, SCHEMA_NAME, location)
    except ConfigError as error:
        raise InputError(error.message, details=error.details) from error
    return AssemblyEnumeration(record=record, problems=prefixed_problems)


def _structure_block(acquisition: Acquisition, frozen, pdb_id: str) -> Any:
    """Recheck and parse the exact frozen structure bytes with the assembly contract."""
    structure = frozen.files["structure"]
    path = acquisition.root / structure["file"]
    try:
        raw = path.read_bytes()
    except OSError as error:
        raise InputError(
            f"{path}: cannot read the frozen structure file: {error}"
        ) from error
    digest = hashlib.sha256(raw).hexdigest()
    if digest != structure["sha256"]:
        raise InputError(
            f"{path}: changed since it was frozen (sha256 {digest}, "
            f"the acquisition record says {structure['sha256']})"
        )
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise InputError(f"{path}: not UTF-8: {error}") from error
    try:
        block = read_mmcf(text, _READING_WANTED)
    except MmcifError as error:
        raise InputError(f"{path}: not a readable mmCIF file: {error}") from error
    if block.name.upper() != pdb_id.upper():
        raise InputError(f"{path}: the mmCIF block is data_{block.name}, not data_{pdb_id}")
    entry_id = _entry_id(block)
    if _known(entry_id) and entry_id.upper() != pdb_id.upper():
        raise InputError(f"{path}: _entry.id is {entry_id!r}, not {pdb_id!r}")
    return block


def enumerate_assembly(
    directory,
    *,
    pdb_id: str,
    accession: str,
    assembly_id: str,
    protocol: Mapping[str, Any],
    declared_chains: Sequence[Mapping[str, str]] | None = None,
) -> AssemblyEnumeration:
    """Enumerate one assembly from one already verified frozen acquisition directory.

    ``(1)`` in ``pdbx_struct_assembly_gen.oper_expression`` is always treated as needing
    symmetry expansion, as is any expression other than a solitary ``1`` or ``.``. The
    record describes the frozen evidence only; it does not authorize preparation or docking
    and makes no binding-evidence claim.
    """
    declared_rows = _declared_chain_rows(declared_chains)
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
    identity = validate_protocol(protocol)
    policy = protocol["preparation"]["receptor"]["protein_chain_policy"]
    if policy == "declared_receptor_chain_only" and not declared_rows:
        raise InputError(
            "declared_receptor_chain_only requires at least one declared receptor chain"
        )

    acquisition = open_acquisition(directory)
    frozen = acquisition.item(pdb_id, accession)
    block = _structure_block(acquisition, frozen, pdb_id)

    observations: list[_Observation] = []
    entities, struct_instances, identity_observations = _entity_and_instance_maps(block)
    observations.extend(identity_observations)
    gen_rows, assembly_observations = _assembly_rows(block, assembly_id)
    observations.extend(assembly_observations)
    requires_symmetry, oper_expressions, operation_observations = _operation_facts(
        block, gen_rows
    )
    observations.extend(operation_observations)
    listed_labels, listing_observations = _listed_labels(gen_rows)
    observations.extend(listing_observations)

    assembly_instances: list[dict[str, str]] = []
    for label in listed_labels:
        entity_id = struct_instances.get(label)
        if not _known(entity_id):
            observations.append(
                _Observation(
                    f"assembly_instances: label_asym_id {label!r} is not in _struct_asym",
                    REASON_UNKNOWN_ASSEMBLY_INSTANCE,
                )
            )
            continue
        if entity_id not in entities:
            observations.append(
                _Observation(
                    f"assembly_instances: label_asym_id {label!r} has entity_id "
                    f"{entity_id!r} which is absent from _entity",
                    REASON_UNKNOWN_ASSEMBLY_INSTANCE,
                )
            )
            continue
        assembly_instances.append({"label_asym_id": label, "entity_id": entity_id})
    assembly_instances.sort(key=lambda row: row["label_asym_id"])

    atom_rows = block.rows("atom_site")
    model_count = _model_count(block, atom_rows)
    if model_count > 1:
        observations.append(
            _Observation(
                f"atom_site.pdbx_pdb_model_num: multiple models observed ({model_count})",
                REASON_MULTIPLE_MODELS,
            )
        )

    protein_rows, other_rows, fact_observations = _instance_facts(
        atom_rows, assembly_instances, entities
    )
    observations.extend(fact_observations)
    auth_occurrences: dict[str, list[str]] = {}
    for row in protein_rows:
        auth_occurrences.setdefault(row["auth_asym_id"], []).append(row["label_asym_id"])
    for auth_asym_id, labels in sorted(auth_occurrences.items()):
        if len(labels) > 1:
            observations.append(
                _Observation(
                    "protein_chains: auth_asym_id "
                    f"{auth_asym_id!r} occurs on protein instances {labels!r}",
                    REASON_INSTANCE_IDENTITY_CONFLICT,
                )
            )

    if not protein_rows:
        observations.append(
            _Observation(
                "protein_chains: no assembly protein instance is available",
                REASON_NO_RETAINED_PROTEIN_CHAIN,
            )
        )

    return _record(
        pdb_id=pdb_id,
        accession=accession,
        assembly_id=assembly_id,
        identity=identity,
        policy=policy,
        acquisition=acquisition,
        structure_file=frozen.files["structure"],
        requires_symmetry=requires_symmetry,
        oper_expressions=oper_expressions,
        assembly_instances=assembly_instances,
        protein_rows=protein_rows,
        other_rows=other_rows,
        model_count=model_count,
        observations=observations,
        declared_rows=declared_rows,
    )


def enumerate_admitted_assembly(
    directory,
    admission: G10Admission,
    *,
    pair_id: str,
    receptor_id: str,
    protocol: Mapping[str, Any],
    declared_chains: Sequence[Mapping[str, str]] | None = None,
) -> AssemblyEnumeration:
    """Enumerate the assembly named by one already included G10 admission entry."""
    if not isinstance(admission, G10Admission):
        raise InputError("admission must be a G10Admission")
    entry = admission.require_included(pair_id, receptor_id)
    return enumerate_assembly(
        directory,
        pdb_id=entry["pdb_id"],
        accession=entry["target_uniprot"],
        assembly_id=entry["assembly_id"],
        protocol=protocol,
        declared_chains=declared_chains,
    )


__all__ = [
    "ASSEMBLY_REASON_CODES",
    "ASSEMBLY_WANTED",
    "PROTEIN_ENTITY_TYPES",
    "AssemblyEnumeration",
    "enumerate_admitted_assembly",
    "enumerate_assembly",
]


