"""In-memory dual-output receptor preparation and full replay for M3.4.5.

This module turns an upstream ``decided`` residue decision record plus a protocol-bound
offline Meeko template bundle into two exact byte outputs: a rigid-receptor PDBQT and a
matched prepared PDB.  The frozen acquisition is re-verified and both upstream decision
records are replayed before anything is prepared.  Meeko and RDKit are imported lazily;
the template bundle is closed (``ambiguous={}`` and ``set_template`` covers every input
residue) so no CCD or other network access happens.  Nothing is written to disk, no Vina
docking runs, and no result claims binding, activity or experimental confirmation:
``prepared`` means only that the deterministic preparation contract was satisfied under
the locked protocol and bundle.

All blocked conditions on the upstream-``decided`` path return a schema-valid ``blocked``
record with ``preparation_failed`` and no partial output bytes.  Input and replay
contract violations raise :class:`rnp.errors.InputError`.
"""

from __future__ import annotations

import copy
import hashlib
import importlib.metadata
import json
import math
import re
import string
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from ..config import validate_document
from ..errors import ConfigError, InputError, describe, safe_text
from ..receptors.frozen import open_acquisition
from ..receptors.mmcif import MmcifError, read_mmcf
from ..strict_json import decode_object
from ._numbers import oversized_numbers
from ._receptor_decisions import receptor_decision_problems
from ._receptor_io import (
    coordinate_distance,
    dual_output_differences,
    format_pdb_atom_line,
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
from .residues import (
    RESIDUE_WANTED,
    _check_supported_policies,
    _clean_alt,
    _clean_ins,
    _numeric_problems,
    _scan_atom_site,
    _validate_inputs,
    replay_residue_decisions,
)

#: Closed schema vocabulary of ``dock_receptor_preparation.reason_codes``, lexical order.
RECEPTOR_PREPARATION_REASON_CODES: tuple[str, ...] = (
    "component_decision_blocked",
    "missing_atom_residue_blocked",
    "multiple_models",
    "no_retained_protein_chain",
    "nonstandard_residue_blocked",
    "preparation_failed",
    "symmetry_expansion_required",
    "unresolved_alternate_conformer",
)

_COMPONENT_CATEGORIES = ("water", "metal", "cofactor", "native_control", "other_ligand")
_KEPT_CATEGORIES = ("water", "metal", "cofactor", "other_ligand")
_COMPONENT_KEYS = (
    "comp_id",
    "label_asym_id",
    "auth_asym_id",
    "auth_seq_num",
    "ins_code",
    "decision",
    "reason",
)
_RESIDUE_ARRAYS = (
    "alternate_conformer_decisions",
    "missing_atom_residues",
    "nonstandard_residue_decisions",
    "protonation_assignments",
)
_COORD_TAGS = ("cartn_x", "cartn_y", "cartn_z")
_READING_WANTED: Mapping[str, tuple[str, ...]] = {
    category: tuple(tag.lower() for tag in tags)
    for category, tags in RESIDUE_WANTED.items()
}
_READING_WANTED = {
    **_READING_WANTED,
    "atom_site": (
        *_READING_WANTED["atom_site"],
        *_COORD_TAGS,
        "id",
        "label_entity_id",
    ),
}
_CHAIN_POOL = string.ascii_uppercase + string.digits + string.ascii_lowercase

_OUTPUT_PDB_PATH = "receptor/receptor.pdb"
_OUTPUT_PDBQT_PATH = "receptor/receptor.pdbqt"

_ATOM_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_+'*-]{0,3}\Z")
_PDB_RESNAME = re.compile(r"^[A-Za-z0-9]{1,3}\Z")
_COORDINATE_TOKEN = re.compile(
    r"^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\Z"
)
_CLIP_LIMIT = 400


@dataclass(frozen=True)
class ReceptorPreparation:
    """A schema-valid receptor preparation record with exact in-memory outputs."""

    record: dict[str, Any]
    pdbqt: bytes | None
    pdb: bytes | None
    problems: tuple[str, ...]
    atom_correspondence: tuple[dict[str, Any], ...]

    @property
    def status(self) -> str:
        """The record's ``prepared`` or ``blocked`` status."""
        return self.record["status"]


class _Blocked(Exception):
    """Internal carrier for a blocked preparation reason on the upstream-decided path."""

    def __init__(self, message: str) -> None:
        super().__init__(message)
        self.message = message


@dataclass(frozen=True)
class _InputPlan:
    pdb_text: str
    set_template: dict[str, str]
    input_units: dict[str, dict[str, Any]]
    out_key_to_group: dict[tuple[str, int, str], str]


def _clean_problem(problem: Any) -> str:
    try:
        raw = problem if isinstance(problem, str) else str(problem)
    except Exception:
        raw = describe(problem)
    cleaned = " ".join(safe_text(raw).split())
    return cleaned or "unspecified problem"


def _error_text(error: BaseException) -> str:
    try:
        text = str(error)
    except Exception:
        text = describe(error)
    return _clean_problem(text)


def _input_error_text(error: InputError) -> str:
    text = error.message
    if error.details:
        text += ": " + "; ".join(error.details)
    return text


def _clip(value: Any) -> str:
    text = describe(value)
    if len(text) > _CLIP_LIMIT:
        text = text[:_CLIP_LIMIT] + "..."
    return text


def _finite_positive_number(value: object) -> float | None:
    """Return ``value`` as a finite positive number, or ``None`` if it is not one."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    try:
        number = float(value)
    except (OverflowError, ValueError):
        return None
    return number if math.isfinite(number) and number > 0 else None


def _euclidean_deviation(a: Sequence[float], b: Sequence[float]) -> float:
    """Return Euclidean distance between two three-coordinate points."""
    return coordinate_distance(a, b)


def _check_toolchain(protocol: Mapping[str, Any]) -> None:
    """Require importable Meeko and RDKit matching the locked protocol versions."""
    try:
        import meeko  # noqa: F401
    except ImportError as error:
        raise InputError(
            "Meeko 0.9.0 is required to prepare a receptor; install the optional extra 'dock'",
            details=[
                "install the optional extra with: uv sync --extra dock",
                "or, with an installed wheel, install it again with the extra: "
                'pip install "<path to the wheel file>[dock]"',
            ],
        ) from error
    try:
        meeko_version = importlib.metadata.version("meeko")
    except importlib.metadata.PackageNotFoundError as error:
        raise InputError(
            "Meeko 0.9.0 is required to prepare a receptor; install the optional extra 'dock'",
            details=["meeko distribution metadata was not found"],
        ) from error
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
    from ..structures import chem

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


def _structure_block(
    directory, pdb_id: str, accession: str, source: Mapping[str, Any], *, control_table=False
):
    """Re-verify snapshot identity and parse frozen structure bytes with coordinates."""
    acquisition = open_acquisition(directory)
    frozen = acquisition.item(pdb_id, accession)
    structure = frozen.files["structure"]
    if (
        acquisition.record_sha256 != source["acquisition_record_sha256"]
        or structure != source["structure_file"]
    ):
        raise InputError(
            f"{acquisition.root}: acquisition record or structure changed since assembly "
            f"enumeration for {pdb_id}/{accession}"
        )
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
        wanted = _READING_WANTED
        if control_table:
            wanted = {**wanted, "chem_comp_atom": ("comp_id", "atom_id", "type_symbol")}
        block = read_mmcf(text, wanted)
    except MmcifError as error:
        raise InputError(f"{path}: not a readable mmCIF file: {error}") from error
    if block.name.upper() != pdb_id.upper():
        raise InputError(
            f"{path}: the mmCIF block is data_{describe(block.name)}, "
            f"not data_{describe(pdb_id)}"
        )
    entry_id = block.value("entry", "id")
    if entry_id is None:
        rows = block.rows("entry")
        entry_id = rows[0].get("id") if rows else None
    if (
        entry_id is not None
        and entry_id.strip()
        and entry_id not in ("?", ".")
        and entry_id.upper() != pdb_id.upper()
    ):
        raise InputError(
            f"{path}: _entry.id is {describe(entry_id)}, not {describe(pdb_id)}"
        )
    return block


def _coordinate_value(
    row: Mapping[str, Any], tag: str, source_file: str, index: int
) -> float:
    token = row.get(tag)
    if (
        not isinstance(token, str)
        or _COORDINATE_TOKEN.fullmatch(token.strip()) is None
    ):
        raise InputError(
            f"{source_file}: atom_site[{index}].{tag}: "
            f"{describe(token)} is not a finite number"
        )
    value = float(token)
    if not math.isfinite(value):
        raise InputError(
            f"{source_file}: atom_site[{index}].{tag}: "
            f"{describe(token)} is not a finite number"
        )
    return value


def _read_atom_rows(
    block: Any, source_file: str
) -> list[tuple[int, Mapping[str, Any], tuple[float, float, float]]]:
    """Read every ``atom_site`` row with validated finite coordinates."""
    rows: list[tuple[int, Mapping[str, Any], tuple[float, float, float]]] = []
    for index, row in enumerate(block.rows("atom_site"), 1):
        x = _coordinate_value(row, "cartn_x", source_file, index)
        y = _coordinate_value(row, "cartn_y", source_file, index)
        z = _coordinate_value(row, "cartn_z", source_file, index)
        rows.append((index, row, (x, y, z)))
    return rows


def _base_record(
    upstream_record: Mapping[str, Any], identity: str
) -> dict[str, Any]:
    component_decisions: dict[str, list[dict[str, Any]]] = {}
    for category in _COMPONENT_CATEGORIES:
        component_decisions[category] = [
            {key: copy.deepcopy(row[key]) for key in _COMPONENT_KEYS}
            for row in upstream_record["component_decisions"][category]
        ]
    record: dict[str, Any] = {
        "schema_version": "1.0",
        "receptor_id": upstream_record["receptor_id"],
        "assembly_id": upstream_record["assembly_id"],
        "protocol_id": identity,
        "status": "blocked",
        "source": copy.deepcopy(upstream_record["source"]),
        "retained_protein_chains": copy.deepcopy(
            upstream_record["retained_protein_chains"]
        ),
        "component_decisions": component_decisions,
        "outputs": {"receptor_pdbqt": None, "receptor_pdb": None},
        "reason_codes": [],
    }
    for name in _RESIDUE_ARRAYS:
        record[name] = copy.deepcopy(upstream_record[name])
    return record


def _derive_iff_codes(record: Mapping[str, Any]) -> set[str]:
    """Derive the schema's iff reason codes from the exact row predicates."""
    codes: set[str] = set()
    source = record["source"]
    if source["model_count"] >= 2:
        codes.add("multiple_models")
    if source["requires_symmetry_expansion"] is True:
        codes.add("symmetry_expansion_required")
    if not record["retained_protein_chains"]:
        codes.add("no_retained_protein_chain")
    if any(
        row["selection"] == "unresolved"
        for row in record["alternate_conformer_decisions"]
    ):
        codes.add("unresolved_alternate_conformer")
    if any(
        row["decision"] == "blocked" for row in record["missing_atom_residues"]
    ):
        codes.add("missing_atom_residue_blocked")
    if any(
        row["decision"] == "blocked"
        for row in record["nonstandard_residue_decisions"]
    ):
        codes.add("nonstandard_residue_blocked")
    if any(
        row["decision"] == "blocked"
        for category in _COMPONENT_CATEGORIES
        for row in record["component_decisions"][category]
    ):
        codes.add("component_decision_blocked")
    return codes


def _upstream_failure_codes(base, residue):
    """Project upstream blockers onto the closed preparation vocabulary."""
    codes = _derive_iff_codes(base)
    if (residue["status"] != "blocked" or not codes
            or set(residue["reason_codes"]).difference(RECEPTOR_PREPARATION_REASON_CODES)):
        codes.add("preparation_failed")
    return codes


def _load_template_bundle(
    template_bytes: Any,
    reference: Mapping[str, Any],
    protocol: Mapping[str, Any],
) -> tuple[dict[str, Any], Any]:
    """Validate bound template bundle bytes and build the closed Meeko template set."""
    if not isinstance(template_bytes, bytes) or not template_bytes:
        raise _Blocked("receptor template bundle bytes must be non-empty bytes")
    digest = hashlib.sha256(template_bytes).hexdigest()
    if digest != reference["content_sha256"]:
        raise _Blocked(
            "template bundle content_sha256 does not match protocol "
            "receptor_template_rule binding"
        )
    try:
        document = decode_object(template_bytes, "template_bytes")
    except InputError as error:
        raise _Blocked(
            "receptor template bundle is not strict JSON: "
            f"{_clean_problem(_input_error_text(error))}"
        ) from error
    except RecursionError as error:
        raise _Blocked(
            "receptor template bundle is not strict JSON: nesting is too deep"
        ) from error
    try:
        oversized = oversized_numbers(document, "template_bytes")
    except RecursionError as error:
        raise _Blocked(
            "receptor template bundle exceeds the supported nesting depth"
        ) from error
    if oversized:
        raise _Blocked(
            "receptor template bundle has oversized numbers: "
            + _clean_problem("; ".join(oversized))
        )
    try:
        validate_document(document, "dock_receptor_template", "template_bytes")
    except ConfigError as error:
        text = _input_error_text(error)
        raise _Blocked(
            "receptor template bundle does not match dock_receptor_template.schema.json: "
            f"{_clean_problem(text)}"
        ) from error
    except RecursionError as error:
        raise _Blocked(
            "receptor template bundle exceeds the supported nesting depth"
        ) from error
    for field in ("rule_id", "rule_version"):
        if document[field] != reference[field]:
            raise _Blocked(
                f"template bundle {field} {describe(document[field])} does not match "
                f"protocol binding {describe(reference[field])}"
            )
    required_meeko = protocol["tool_versions"]["meeko"]["version"]
    if document["meeko_version"] != required_meeko:
        raise _Blocked(
            f"template bundle meeko_version {describe(document['meeko_version'])} does "
            f"not match protocol tool_versions.meeko.version {describe(required_meeko)}"
        )
    template_ids = Counter(
        entry["template_id"] for entry in document["template_map"]
    )
    duplicates = sorted(
        template_id for template_id, count in template_ids.items() if count > 1
    )
    if duplicates:
        raise _Blocked(
            f"template_map contains duplicate template_id {describe(duplicates)}"
        )
    comp_ids = Counter(
        entry["comp_id"] for entry in document["comp_id_templates"]
    )
    duplicates = sorted(
        comp_id for comp_id, count in comp_ids.items() if count > 1
    )
    if duplicates:
        raise _Blocked(
            f"comp_id_templates contains duplicate comp_id {describe(duplicates)}"
        )
    residue_templates = document["residue_templates"]
    for map_name, field, entries in (
        ("template_map", "template_id", document["template_map"]),
        ("comp_id_templates", "comp_id", document["comp_id_templates"]),
    ):
        for entry in entries:
            if entry["meeko_key"] not in residue_templates:
                raise _Blocked(
                    f"{map_name} entry {field} {describe(entry[field])} references "
                    f"meeko_key {describe(entry['meeko_key'])} which is missing from "
                    "residue_templates"
                )
    try:
        from meeko import ResidueChemTemplates
    except Exception as error:
        raise _Blocked(
            "Meeko receptor preparation failed ("
            f"{type(error).__name__}): {_error_text(error)}"
        ) from error
    try:
        chem_templates = ResidueChemTemplates.from_dict(
            {
                "residue_templates": copy.deepcopy(document["residue_templates"]),
                "padders": copy.deepcopy(document["padders"]),
                "ambiguous": {},
            }
        )
    except Exception as error:
        raise _Blocked(
            "Meeko residue template bundle could not be loaded "
            f"({type(error).__name__}): {_error_text(error)}"
        ) from error
    return document, chem_templates


def _collect_input_plan(
    *,
    base: Mapping[str, Any],
    upstream_residue: Mapping[str, Any],
    block: Any,
    rows: Sequence[tuple[int, Mapping[str, Any], tuple[float, float, float]]],
    source_file: str,
    template_document: Mapping[str, Any],
) -> _InputPlan:
    retained_labels = {
        row["label_asym_id"] for row in base["retained_protein_chains"]
    }
    residues, _nonprotein_info = _scan_atom_site(block, retained_labels, source_file)
    alt_selected = {
        (row["label_asym_id"], row["entity_seq_id"]): row["selected_altloc"]
        for row in base["alternate_conformer_decisions"]
        if row["selection"] == "selected"
    }
    kept_by_occ: dict[tuple[str, str, int, str], tuple[str, str]] = {}
    for category in _KEPT_CATEGORIES:
        for row in base["component_decisions"][category]:
            if row["decision"] != "kept":
                continue
            occurrence = (
                row["label_asym_id"],
                row["auth_asym_id"],
                row["auth_seq_num"],
                row["ins_code"],
            )
            if occurrence in kept_by_occ:
                raise _Blocked(
                    f"component occurrence {describe(occurrence)} is kept by more than "
                    "one component category"
                )
            kept_by_occ[occurrence] = (category, row["comp_id"])

    protein_atoms: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)
    component_atoms: dict[tuple[str, str, int, str], list[dict[str, Any]]] = defaultdict(
        list
    )
    for index, row, (x, y, z) in rows:
        label_asym_id = row.get("label_asym_id")
        auth_asym_id = row.get("auth_asym_id")
        auth_seq_num = int(row.get("auth_seq_id"))  # type: ignore[arg-type]
        ins_code = _clean_ins(row.get("pdbx_pdb_ins_code"))
        alt_id = _clean_alt(row.get("label_alt_id"))
        atom_name = row.get("label_atom_id")
        type_symbol = row.get("type_symbol")
        comp_id = row.get("label_comp_id")
        if ins_code is None or alt_id is None:
            raise InputError(
                f"{source_file}: atom_site[{index}]: invalid alternate location or "
                "insertion code"
            )
        atom = {
            "atom_name": atom_name,
            "type_symbol": type_symbol,
            "x": x,
            "y": y,
            "z": z,
            "comp_id": comp_id,
            "auth_asym_id": auth_asym_id,
            "auth_seq_num": auth_seq_num,
            "ins_code": ins_code,
            "row_index": index,
        }
        if label_asym_id in retained_labels:
            entity_seq_id = int(row.get("label_seq_id"))  # type: ignore[arg-type]
            locator = (label_asym_id, entity_seq_id)
            if type_symbol.upper() in ("H", "D"):
                continue
            if locator in alt_selected:
                if alt_id not in ("", alt_selected[locator]):
                    continue
            elif alt_id != "":
                continue
            protein_atoms[locator].append(atom)
        else:
            occurrence = (label_asym_id, auth_asym_id, auth_seq_num, ins_code)
            kept = kept_by_occ.get(occurrence)
            if kept is None:
                continue
            if alt_id != "":
                raise _Blocked(
                    f"kept component {describe(kept[1])} at {describe(occurrence)} has "
                    "unresolved non-blank altloc atoms"
                )
            if type_symbol.upper() in ("H", "D"):
                continue
            component_atoms[occurrence].append(atom)

    template_map = {
        entry["template_id"]: entry["meeko_key"]
        for entry in template_document["template_map"]
    }
    comp_id_map = {
        entry["comp_id"]: entry["meeko_key"]
        for entry in template_document["comp_id_templates"]
    }
    # A modified residue can also have a protonation assignment. Meeko accepts
    # one template per monomer, so both explicit decisions must resolve to it.
    protein_templates: dict[tuple[str, int], str] = {}
    for field in ("nonstandard_residue_decisions", "protonation_assignments"):
        for row in base[field]:
            locator = (row["label_asym_id"], row["entity_seq_id"])
            template_id = row["template"]
            if template_id not in template_map:
                raise _Blocked(
                    f"template_map is missing template_id {describe(template_id)} "
                    f"required by residue {describe(locator)} ({field})"
                )
            key = template_map[template_id]
            if locator in protein_templates and protein_templates[locator] != key:
                raise _Blocked(
                    f"residue {describe(locator)} has conflicting modified and protonation "
                    f"templates: {describe(protein_templates[locator])} and {describe(key)}"
                )
            protein_templates[locator] = key

    groups: list[dict[str, Any]] = []
    for locator in sorted(residues):
        residue = residues[locator]
        label_asym_id, entity_seq_id = locator
        comp_id = residue["residue"]
        atoms = protein_atoms.get(locator, [])
        if not atoms:
            raise _Blocked(
                f"residue {describe(locator)} ({comp_id}) has no heavy atoms to prepare"
            )
        auth_values = {atom["auth_asym_id"] for atom in atoms}
        if len(auth_values) != 1:
            raise _Blocked(
                f"residue {describe(locator)} ({comp_id}) has conflicting auth_asym_id "
                f"values {describe(sorted(auth_values))}"
            )
        for atom in atoms:
            if (
                atom["comp_id"] != comp_id
                or atom["auth_seq_num"] != residue["auth_seq_num"]
                or atom["ins_code"] != residue["ins_code"]
            ):
                raise _Blocked(
                    f"residue {describe(locator)} ({comp_id}) atom row "
                    f"atom_site[{atom['row_index']}] does not match the residue identity"
                )
        meeko_key = protein_templates.get(locator, comp_id_map.get(comp_id))
        if meeko_key is None:
            raise _Blocked(
                f"comp_id_templates is missing comp_id {describe(comp_id)} required "
                f"by residue {describe(locator)}"
            )
        groups.append(
            {
                "kind": "protein",
                "locator": locator,
                "label_asym_id": label_asym_id,
                "entity_seq_id": entity_seq_id,
                "auth_asym_id": atoms[0]["auth_asym_id"],
                "auth_seq_num": residue["auth_seq_num"],
                "ins_code": residue["ins_code"],
                "comp_id": comp_id,
                "atoms": atoms,
                "meeko_key": meeko_key,
            }
        )

    cofactor_templates = upstream_residue.get("cofactor_templates", ())
    for occurrence in sorted(kept_by_occ):
        category, comp_id = kept_by_occ[occurrence]
        label_asym_id, auth_asym_id, auth_seq_num, ins_code = occurrence
        atoms = component_atoms.get(occurrence, [])
        if not atoms:
            raise _Blocked(
                f"kept {category} component {describe(comp_id)} at "
                f"{describe(occurrence)} has no heavy atoms to prepare"
            )
        for atom in atoms:
            if atom["comp_id"] != comp_id:
                raise _Blocked(
                    f"kept {category} component {describe(occurrence)} atom row "
                    f"atom_site[{atom['row_index']}] has comp_id "
                    f"{describe(atom['comp_id'])}, expected {describe(comp_id)}"
                )
        if category == "cofactor":
            matching = [
                row
                for row in cofactor_templates
                if (
                    row["label_asym_id"],
                    row["auth_asym_id"],
                    row["auth_seq_num"],
                    row["ins_code"],
                )
                == occurrence
            ]
            if not matching:
                raise _Blocked(
                    f"kept cofactor {describe(occurrence)} has no cofactor template "
                    "decision"
                )
            template_id = matching[0]["template"]
            if not isinstance(template_id, str) or template_id not in template_map:
                raise _Blocked(
                    f"template_map is missing template_id {describe(template_id)} "
                    f"required by cofactor {describe(occurrence)}"
                )
            meeko_key = template_map[template_id]
        else:
            meeko_key = comp_id_map.get(comp_id)
            if meeko_key is None:
                raise _Blocked(
                    f"comp_id_templates is missing comp_id {describe(comp_id)} required "
                    f"by kept {category} component {describe(occurrence)}"
                )
        groups.append(
            {
                "kind": category,
                "locator": occurrence,
                "label_asym_id": label_asym_id,
                "entity_seq_id": None,
                "auth_asym_id": auth_asym_id,
                "auth_seq_num": auth_seq_num,
                "ins_code": ins_code,
                "comp_id": comp_id,
                "atoms": atoms,
                "meeko_key": meeko_key,
            }
        )

    labels = sorted({group["label_asym_id"] for group in groups})
    if len(labels) > len(_CHAIN_POOL):
        raise _Blocked(
            "more than 62 receptor chain labels cannot be represented by unique PDB "
            "chain identifiers"
        )
    auth_by_label: dict[str, set[str]] = defaultdict(set)
    for group in groups:
        auth_by_label[group["label_asym_id"]].add(group["auth_asym_id"])
    chain_for_label: dict[str, str] = {}
    used_chains: set[str] = set()
    for label in labels:
        auth_values = auth_by_label[label]
        preferred = next(iter(auth_values)) if len(auth_values) == 1 else None
        if (
            isinstance(preferred, str)
            and len(preferred) == 1
            and preferred.isascii()
            and preferred.isalnum()
            and preferred not in used_chains
        ):
            chain = preferred
        else:
            chain = next(
                (candidate for candidate in _CHAIN_POOL if candidate not in used_chains),
                None,
            )
            if chain is None:
                raise _Blocked(
                    "no PDB chain identifier remains for the prepared receptor groups"
                )
        chain_for_label[label] = chain
        used_chains.add(chain)

    input_lines: list[str] = []
    input_units: dict[str, dict[str, Any]] = {}
    set_template: dict[str, str] = {}
    out_key_to_group: dict[tuple[str, int, str], str] = {}
    serial = 0
    for group in groups:
        resname = group["comp_id"]
        if not isinstance(resname, str) or _PDB_RESNAME.fullmatch(resname) is None:
            raise _Blocked(
                f"component {describe(resname)} cannot be written in the PDB "
                "3-character resname field"
            )
        pdb_chain = chain_for_label[group["label_asym_id"]]
        resnum = group["auth_seq_num"]
        icode = group["ins_code"]
        meeko_res_id = f"{pdb_chain}:{resnum}{icode}"
        if meeko_res_id in input_units:
            raise _Blocked(
                f"output residue groups {describe(input_units[meeko_res_id]['locator'])} "
                f"and {describe(group['locator'])} collide on Meeko residue key "
                f"{describe(meeko_res_id)}"
            )
        names = [atom["atom_name"] for atom in group["atoms"]]
        if len(set(names)) != len(names):
            raise _Blocked(f"duplicate source atom name in residue {meeko_res_id}")
        written_atoms: list[tuple[str, float, float, float, str]] = []
        for atom in group["atoms"]:
            serial += 1
            try:
                line = format_pdb_atom_line(
                    serial,
                    atom["atom_name"],
                    resname,
                    pdb_chain,
                    resnum,
                    icode,
                    atom["x"],
                    atom["y"],
                    atom["z"],
                    atom["type_symbol"],
                )
            except ValueError as error:
                raise _Blocked(
                    f"prepared receptor PDB row for residue {describe(group['locator'])} "
                    f"cannot be represented: {_clean_problem(str(error))}"
                ) from error
            input_lines.append(line)
            written_atoms.append(
                (
                    atom["atom_name"],
                    atom["x"],
                    atom["y"],
                    atom["z"],
                    atom["type_symbol"],
                )
            )
        input_units[meeko_res_id] = {
            "locator": group["locator"],
            "kind": group["kind"],
            "label_asym_id": group["label_asym_id"],
            "entity_seq_id": group["entity_seq_id"],
            "auth_asym_id": group["auth_asym_id"],
            "auth_seq_num": group["auth_seq_num"],
            "ins_code": group["ins_code"],
            "comp_id": resname,
            "pdb_chain": pdb_chain,
            "resnum": resnum,
            "icode": icode,
            "resname": resname,
            "meeko_key": group["meeko_key"],
            "written_atoms": written_atoms,
        }
        set_template[meeko_res_id] = group["meeko_key"]
        out_key_to_group[(pdb_chain, resnum, icode)] = meeko_res_id
    if not input_lines:
        raise _Blocked("no receptor heavy atoms are available for preparation")
    return _InputPlan(
        pdb_text="\n".join(input_lines) + "\nEND\n",
        set_template=set_template,
        input_units=input_units,
        out_key_to_group=out_key_to_group,
    )


def _split_res_id(res_id: str) -> tuple[str, int, str]:
    parts = res_id.split(":")
    if len(parts) != 2 or not parts[0] or not parts[1]:
        raise _Blocked(f"Meeko receptor residue key {describe(res_id)} is malformed")
    chain, tail = parts
    if tail[-1].isalpha():
        icode = tail[-1]
        number_text = tail[:-1]
    else:
        icode = ""
        number_text = tail
    try:
        resnum = int(number_text)
    except ValueError as error:
        raise _Blocked(
            f"Meeko receptor residue key {describe(res_id)} has no integer residue number"
        ) from error
    return chain, resnum, icode


def _rigid_atom_parameters(
    poly: Any,
    plan: _InputPlan,
    bundle: Mapping[str, Any],
    chem_templates: Any,
) -> tuple[tuple[str, int, str, str], ...]:
    """Check template coverage independently of the writer's ignore flags.

    Return immutable per-row expectations in writer order. Padders have no
    template index and may never contribute atoms to the rigid receptor.
    """
    merged = bundle["mk_prep"]["merge_these_atom_types"]
    expected = []
    for res_id, monomer in poly.get_valid_monomers().items():
        unit = plan.input_units[res_id]
        key = unit["meeko_key"]
        if monomer.residue_template_key != key or monomer.input_resname != unit["resname"]:
            raise _Blocked(f"residue {res_id}: input residue or template differs from {key}")
        names = bundle["residue_templates"][key]["atom_name"]
        template = chem_templates.residue_templates[key].mol
        if (
            list(monomer.atom_names) != names
            or template.GetNumAtoms() != len(names)
            or monomer.rdkit_mol.GetNumAtoms() != len(names)
        ):
            raise _Blocked(f"residue {res_id}: atom names or count differ from template {key}")

        mapped = monomer.molsetup_mapidx
        atoms = monomer.molsetup.atoms
        if (
            len(mapped) != len(names)
            or set(mapped.values()) != set(range(len(names)))
            or any(type(i) is not int or not 0 <= i < len(atoms) for i in mapped)
            or any(type(i) is not int for i in mapped.values())
        ):
            raise _Blocked(f"residue {res_id}: incomplete or duplicate template atom mapping")
        for index, atom in enumerate(atoms):
            if atom.index != index or monomer.is_flexres_atom[index]:
                raise _Blocked(f"residue {res_id}: invalid rigid atom index or flexibility")
            if index not in mapped:
                if not atom.is_ignore:
                    raise _Blocked(f"residue {res_id}: unexpected padding atom in output")
                continue
            r_idx = mapped[index]
            ref = template.GetAtomWithIdx(r_idx)
            element = ref.GetSymbol()
            if (
                atom.atomic_num != ref.GetAtomicNum()
                or monomer.rdkit_mol.GetAtomWithIdx(r_idx).GetSymbol() != element
            ):
                raise _Blocked(f"residue {res_id}: element mismatch for {names[r_idx]}")
            # The locked Meeko AD4 types distinguish polar H by its bonded element.
            if element == "H":
                polar = any(n.GetSymbol() in {"N", "O", "F", "P", "S"} for n in ref.GetNeighbors())
                expected_type = "HD" if polar else "H"
                if atom.atom_type != expected_type or r_idx in monomer.mapidx_to_raw:
                    raise _Blocked(f"residue {res_id}: invalid template hydrogen {names[r_idx]}")
            else:
                type_element = {"A": "C", "NA": "N", "OA": "O", "SA": "S"}.get(
                    atom.atom_type, atom.atom_type
                )
                if type_element != element:
                    raise _Blocked(f"residue {res_id}: atom type mismatch for {names[r_idx]}")
            if atom.is_ignore != (atom.atom_type in merged):
                raise _Blocked(f"residue {res_id}: retention mismatch for {names[r_idx]}")
            if not atom.is_ignore:
                expected.append((res_id, r_idx, atom.atom_type, f"{atom.charge:+8.3f}"))
    return tuple(expected)


def _generate_outputs(
    plan: _InputPlan,
    template_document: Mapping[str, Any],
    chem_templates: Any,
    *,
    source_coordinate_tolerance_angstrom: float,
) -> tuple[bytes, bytes, list[dict[str, Any]]]:
    try:
        from meeko import MoleculePreparation, PDBQTWriterLegacy, Polymer
    except Exception as error:
        raise _Blocked(
            "Meeko receptor preparation failed ("
            f"{type(error).__name__}): {_error_text(error)}"
        ) from error
    mk = template_document["mk_prep"]
    try:
        mk_prep = MoleculePreparation(
            merge_these_atom_types=list(mk["merge_these_atom_types"]),
            compute_charges=True,
            charge_model=mk["charge_model"],
            rigidify_bonds_smarts=[],
            rigidify_bonds_indices=[],
            add_index_map=False,
            remove_smiles=False,
        )
        poly = Polymer.from_pdb_string(
            plan.pdb_text,
            chem_templates=chem_templates,
            mk_prep=mk_prep,
            set_template=dict(plan.set_template),
            residues_to_delete=None,
            allow_bad_res=False,
            bonds_to_delete=None,
            blunt_ends=None,
            wanted_altloc=None,
            default_altloc=None,
            forgive_extra_bonds=False,
            delete_bad_res_from_box_radius=None,
            box_size=None,
            box_center=None,
            adj_padding=False,
        )
        expected = _rigid_atom_parameters(poly, plan, template_document, chem_templates)
        rigid_pdbqt, flex = PDBQTWriterLegacy.write_from_polymer(poly)
        if _rigid_atom_parameters(poly, plan, template_document, chem_templates) != expected:
            raise _Blocked("Meeko writer changed the rigid atom set, types or charges")
    except _Blocked:
        raise
    except Exception as error:
        raise _Blocked(
            "Meeko receptor preparation failed ("
            f"{type(error).__name__}): {_error_text(error)}"
        ) from error

    pdb_lines: list[str] = []
    correspondence: list[dict[str, Any]] = []
    seen_source: set[tuple[str, int]] = set()
    serial = 0
    try:
        if not isinstance(rigid_pdbqt, str):
            raise _Blocked(
                "Meeko receptor preparation failed (TypeError): writer returned "
                f"{type(rigid_pdbqt).__name__}"
            )
        if flex:
            flex_ids = sorted(str(key) for key in flex)
            raise _Blocked(
                "Meeko produced flexible receptor residues; only a rigid receptor is "
                "supported: " + ", ".join(flex_ids)
            )
        ignored = poly.get_ignored_monomers()
        if ignored:
            raise _Blocked(
                "Meeko ignored receptor residues: "
                + ", ".join(sorted(str(key) for key in ignored))
            )
        valid = poly.get_valid_monomers()
        expected_ids = set(plan.input_units)
        observed_ids = set(valid)
        if observed_ids != expected_ids:
            missing = sorted(expected_ids - observed_ids)
            extra = sorted(observed_ids - expected_ids)
            parts: list[str] = []
            if missing:
                parts.append("missing " + ", ".join(missing))
            if extra:
                parts.append("extra " + ", ".join(extra))
            raise _Blocked(
                "Meeko receptor monomer set differs from the input residues: "
                + "; ".join(parts)
            )
        for res_id, monomer in valid.items():
            unit = plan.input_units.get(res_id)
            if unit is None:
                raise _Blocked(
                    f"Meeko receptor residue {res_id} is not a prepared input residue"
                )
            if getattr(monomer, "is_movable", False):
                raise _Blocked(
                    f"Meeko receptor residue {res_id} is movable; only a rigid receptor "
                    "is supported"
                )
            chain, resnum, icode = _split_res_id(res_id)
            if (chain, resnum, icode) != (
                unit["pdb_chain"],
                unit["resnum"],
                unit["icode"],
            ):
                raise _Blocked(
                    f"Meeko receptor residue key {res_id} does not match the prepared "
                    "input residue"
                )
            if plan.out_key_to_group.get((chain, resnum, icode)) != res_id:
                raise _Blocked(
                    f"Meeko receptor residue key {res_id} is not in the prepared output map"
                )
            molsetup = monomer.molsetup
            if molsetup is None:
                raise _Blocked(f"Meeko receptor residue {res_id} has no molecule setup")
            flex_flags = monomer.is_flexres_atom
            if flex_flags is None:
                raise _Blocked(
                    f"Meeko receptor residue {res_id} has no flexibility flags"
                )
            atom_names = monomer.atom_names
            if atom_names is None:
                raise _Blocked(f"Meeko receptor residue {res_id} has no atom names")
            resname = monomer.input_resname
            if (
                not isinstance(resname, str)
                or _PDB_RESNAME.fullmatch(resname) is None
            ):
                raise _Blocked(
                    f"Meeko receptor residue {res_id} has an unrepresentable resname "
                    f"{describe(resname)}"
                )
            for atom_idx, atom in enumerate(molsetup.atoms):
                if atom.is_ignore or flex_flags[atom_idx]:
                    continue
                if atom.index not in monomer.molsetup_mapidx:
                    raise _Blocked(
                        f"Meeko output atom {atom.index} of residue {res_id} has no "
                        "template-to-molecule mapping"
                    )
                r_idx = monomer.molsetup_mapidx[atom.index]
                if (
                    not isinstance(r_idx, int)
                    or isinstance(r_idx, bool)
                    or r_idx < 0
                    or r_idx >= len(atom_names)
                ):
                    raise _Blocked(
                        f"Meeko output atom {atom.index} of residue {res_id} maps outside "
                        "the prepared molecule"
                    )
                raw_idx = monomer.mapidx_to_raw.get(r_idx)
                if raw_idx is not None and (
                    not isinstance(raw_idx, int)
                    or isinstance(raw_idx, bool)
                    or raw_idx < 0
                    or raw_idx >= len(unit["written_atoms"])
                ):
                    raise _Blocked(
                        f"Meeko source atom mapping for residue {res_id} is out of range"
                    )
                atom_name = atom_names[r_idx]
                if (
                    not isinstance(atom_name, str)
                    or _ATOM_NAME.fullmatch(atom_name) is None
                ):
                    raise _Blocked(
                        f"Meeko output atom name {describe(atom_name)} in residue "
                        f"{res_id} is not representable"
                    )
                rdkit_atom = monomer.rdkit_mol.GetAtomWithIdx(r_idx)
                element = rdkit_atom.GetSymbol()
                try:
                    x = float(atom.coord[0])
                    y = float(atom.coord[1])
                    z = float(atom.coord[2])
                except (TypeError, ValueError, IndexError) as error:
                    raise _Blocked(
                        f"Meeko output atom {describe(atom_name)} in residue {res_id} "
                        f"has unreadable coordinates: {_error_text(error)}"
                    ) from error
                if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                    raise _Blocked(
                        f"Meeko output atom {describe(atom_name)} in residue {res_id} "
                        "has non-finite coordinates"
                    )
                if raw_idx is not None:
                    source = unit["written_atoms"][raw_idx]
                    if element.upper() != source[4].upper() or rdkit_atom.GetAtomicNum() == 1:
                        raise _Blocked(
                            f"atom correspondence: source element mismatch for {res_id} "
                            f"atom {describe(source[0])}"
                        )
                    deviation = _euclidean_deviation((x, y, z), source[1:4])
                    if deviation > source_coordinate_tolerance_angstrom:
                        raise _Blocked(
                            "atom correspondence: source coordinate mismatch "
                            "(Euclidean) for residue "
                            f"{res_id} atom {describe(atom_name)} (source atom "
                            f"{describe(source[0])}, deviation {deviation:.4f}; "
                            "limit tolerances.prepared_coordinate_angstrom "
                            f"{source_coordinate_tolerance_angstrom:.6g})"
                        )
                    source_atom_name = source[0]
                    role = "source_atom"
                    source_key = (res_id, raw_idx)
                    if source_key in seen_source:
                        raise _Blocked(
                            "atom correspondence: duplicate source atom mapping for "
                            f"residue {res_id} atom index {raw_idx}"
                        )
                    seen_source.add(source_key)
                else:
                    if rdkit_atom.GetAtomicNum() != 1:
                        raise _Blocked(
                            "atom correspondence: unmapped non-hydrogen output atom "
                            f"{describe(atom_name)} in residue {res_id}"
                        )
                    source_atom_name = None
                    role = "template_added_hydrogen"
                serial += 1
                try:
                    line = format_pdb_atom_line(
                        serial,
                        atom_name,
                        resname,
                        chain,
                        resnum,
                        icode,
                        x,
                        y,
                        z,
                        element,
                    )
                except ValueError as error:
                    raise _Blocked(
                        f"prepared receptor PDB row for residue {res_id} atom "
                        f"{describe(atom_name)} cannot be represented: "
                        f"{_clean_problem(str(error))}"
                    ) from error
                pdb_lines.append(line)
                correspondence.append(
                    {
                        "serial": serial,
                        "atom_name": atom_name,
                        "resname": resname,
                        "chain": chain,
                        "resnum": resnum,
                        "icode": icode,
                        "element": element,
                        "label_asym_id": unit["label_asym_id"],
                        "auth_asym_id": unit["auth_asym_id"],
                        "auth_seq_num": unit["auth_seq_num"],
                        "ins_code": unit["ins_code"],
                        "entity_seq_id": unit["entity_seq_id"],
                        "comp_id": unit["comp_id"],
                        "source_atom_name": source_atom_name,
                        "role": role,
                    }
                )
        expected_source = {
            (res_id, index)
            for res_id, unit in plan.input_units.items()
            for index in range(len(unit["written_atoms"]))
        }
        missing_source = sorted(expected_source - seen_source)
        if missing_source:
            sample = ", ".join(
                f"{res_id}:{plan.input_units[res_id]['written_atoms'][index][0]}"
                for res_id, index in missing_source[:5]
            )
            more = (
                f" (+{len(missing_source) - 5} more)"
                if len(missing_source) > 5
                else ""
            )
            raise _Blocked(
                f"atom correspondence: {len(missing_source)} source heavy atom(s) were "
                f"not mapped to output atoms: {sample}{more}"
            )
        if not pdb_lines:
            raise _Blocked("Meeko receptor preparation produced no output atoms")
        pdb_text = "\n".join(pdb_lines) + "\nEND\n"
        if "\r" in pdb_text or "\r" in rigid_pdbqt:
            raise _Blocked("receptor output contains a carriage return")
        try:
            pdb_bytes = pdb_text.encode("ascii")
        except UnicodeEncodeError as error:
            raise _Blocked(
                f"receptor PDB output is not ASCII: {_error_text(error)}"
            ) from error
        try:
            pdbqt_bytes = rigid_pdbqt.encode("ascii")
        except UnicodeEncodeError as error:
            raise _Blocked(
                f"receptor PDBQT output is not ASCII: {_error_text(error)}"
            ) from error
        try:
            pdb_atoms = parse_pdb_atoms(pdb_text)
            pdbqt_atoms = parse_rigid_pdbqt_atoms(rigid_pdbqt)
        except ValueError as error:
            raise _Blocked(
                "generated receptor output failed structural validation: "
                f"{_error_text(error)}"
            ) from error
        if len(pdb_atoms) != serial or len(pdbqt_atoms) != serial or len(expected) != serial:
            raise _Blocked(
                f"receptor output row counts differ: expected {serial} atom(s), got PDB "
                f"{len(pdb_atoms)} and PDBQT {len(pdbqt_atoms)}"
            )
        for row, (_, _, atom_type, charge) in zip(pdbqt_atoms, expected, strict=True):
            if row.atom_type != atom_type or f"{row.charge:+8.3f}" != charge:
                raise _Blocked(
                    f"PDBQT row {row.serial}: atom type or charge differs from Meeko setup"
                )
        for atom, entry in zip(pdb_atoms, correspondence, strict=True):
            if atom.element != entry["element"]:
                raise _Blocked(f"PDB row {atom.serial}: element differs from template")
        differences = dual_output_differences(pdb_atoms, pdbqt_atoms)
        if differences:
            sample = "; ".join(differences[:5])
            more = f" (+{len(differences) - 5} more)" if len(differences) > 5 else ""
            raise _Blocked(
                f"receptor PDB and PDBQT outputs differ: {sample}{more}"
            )
        for parsed in (*pdb_atoms, *pdbqt_atoms):
            key = (parsed.chain, parsed.resnum, parsed.icode)
            if key not in plan.out_key_to_group:
                raise _Blocked(
                    f"receptor output row {describe(key)} does not belong to a prepared "
                    "receptor group"
                )
    except _Blocked:
        raise
    except Exception as error:
        raise _Blocked(
            "Meeko receptor preparation failed ("
            f"{type(error).__name__}): {_error_text(error)}"
        ) from error
    return pdb_bytes, pdbqt_bytes, correspondence


def _finish(
    record: dict[str, Any],
    problems: Sequence[str],
    location: str,
    *,
    pdb: bytes | None = None,
    pdbqt: bytes | None = None,
    atom_correspondence: tuple[dict[str, Any], ...] = (),
) -> ReceptorPreparation:
    if record.get("status") == "blocked":
        pdb = None
        pdbqt = None
        atom_correspondence = ()
        codes = sorted(set(record.get("reason_codes", ())))
        if not codes:
            codes = ["preparation_failed"]
        record["reason_codes"] = codes
        record["outputs"] = {"receptor_pdbqt": None, "receptor_pdb": None}
    try:
        validate_document(record, "dock_receptor_preparation", location)
    except ConfigError as error:
        details = "; ".join(error.details)
        raise RuntimeError(
            "internal dock_receptor_preparation schema violation: "
            + error.message
            + (f": {details}" if details else "")
        ) from error
    except RecursionError as error:
        raise RuntimeError(
            "internal dock_receptor_preparation schema violation: record nesting too deep"
        ) from error
    semantic = receptor_decision_problems(record)
    if semantic:
        raise RuntimeError(
            "internal dock_receptor_preparation semantic violation: "
            + "; ".join(semantic)
        )
    cleaned = tuple(sorted({_clean_problem(problem) for problem in problems}))
    return ReceptorPreparation(
        record=record,
        pdbqt=pdbqt,
        pdb=pdb,
        problems=cleaned,
        atom_correspondence=tuple(atom_correspondence),
    )


def prepare_receptor(
    directory,
    *,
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
) -> ReceptorPreparation:
    """Prepare one receptor's dual PDB/PDBQT outputs in memory from frozen inputs.

    The protocol, supported receptor policies, input identifiers and bound offline
    template rule reference are checked before any I/O, then the locked Meeko/RDKit
    toolchain.  Upstream component and residue decision candidates are fully replayed
    against the frozen structure.  A blocked upstream record propagates as a schema-valid
    blocked record; any failure on the upstream-decided path (template bundle, template
    mapping, non-representable PDB field, Meeko failure, atom-correspondence or dual-output
    mismatch) returns a blocked record carrying ``preparation_failed`` and no output
    bytes.  A full pass returns byte-identical PDB and PDBQT outputs plus their atom
    correspondence; nothing is written to disk and no binding or efficacy is implied.
    """
    identity = validate_protocol(protocol)
    tolerances = protocol["tolerances"]
    if not isinstance(tolerances, Mapping):
        raise InputError(
            "invalid tolerances",
            details=[
                f"tolerances: expected a mapping; got {type(tolerances).__name__}"
            ],
        )
    tolerance_value = tolerances.get("prepared_coordinate_angstrom")
    source_coordinate_tolerance = _finite_positive_number(tolerance_value)
    if source_coordinate_tolerance is None:
        raise InputError(
            "invalid tolerances.prepared_coordinate_angstrom",
            details=[
                "tolerances.prepared_coordinate_angstrom: must be a finite number "
                f"greater than 0; got {_clip(tolerance_value)}"
            ],
        )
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
                "receptor template rule reference before a receptor can be prepared"
            ],
        )
    _check_toolchain(protocol)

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

    source = residue_result.record["source"]
    structure_file = source["structure_file"]["file"]
    block = _structure_block(directory, pdb_id, accession, source)
    rows = _read_atom_rows(block, structure_file)
    base = _base_record(residue_result.record, identity)
    location = f"receptor_preparation[{receptor_id}/{base['assembly_id']}]"

    if residue_result.status == "blocked" or component_result.status == "blocked":
        codes = _upstream_failure_codes(base, residue_result.record)
        record = base
        record["status"] = "blocked"
        record["reason_codes"] = sorted(codes)
        record["outputs"] = {"receptor_pdbqt": None, "receptor_pdb": None}
        problems = [
            f"upstream residue decision: {problem}"
            for problem in residue_result.problems
        ] or ["upstream residue decisions are blocked"]
        return _finish(record, problems, location)

    try:
        template_document, chem_templates = _load_template_bundle(
            template_bytes, template_reference, protocol
        )
        plan = _collect_input_plan(
            base=base,
            upstream_residue=residue_result.record,
            block=block,
            rows=rows,
            source_file=structure_file,
            template_document=template_document,
        )
        pdb_bytes, pdbqt_bytes, correspondence = _generate_outputs(
            plan,
            template_document,
            chem_templates,
            source_coordinate_tolerance_angstrom=source_coordinate_tolerance,
        )
    except _Blocked as blocked:
        record = base
        record["status"] = "blocked"
        record["reason_codes"] = sorted(
            _derive_iff_codes(base) | {"preparation_failed"}
        )
        record["outputs"] = {"receptor_pdbqt": None, "receptor_pdb": None}
        return _finish(record, [blocked.message], location)

    record = base
    record["status"] = "prepared"
    record["reason_codes"] = []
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
    return _finish(
        record,
        (),
        location,
        pdb=pdb_bytes,
        pdbqt=pdbqt_bytes,
        atom_correspondence=tuple(correspondence),
    )


def _canonical_json_text(value: Any) -> str | None:
    try:
        return json.dumps(
            value,
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
    except (TypeError, ValueError):
        return None


def _bytes_match(actual: Any, expected: bytes | None) -> bool:
    if expected is None:
        return actual is None
    return type(actual) is bytes and actual == expected


def replay_receptor_preparation(
    directory,
    *,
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
    candidate: Any,
) -> ReceptorPreparation:
    """Recompute receptor preparation and reject a candidate that differs from replay.

    ``candidate`` is either a :class:`ReceptorPreparation` value (its record, status,
    problems, exact PDB/PDBQT bytes and atom correspondence are all checked) or its record
    mapping alone (the record schema is checked; output bytes and atom correspondence are
    not part of the record so they cannot be checked for a record-only candidate).  The
    expected result is computed from the frozen structure, protocol, upstream candidates
    and exact template bytes without trusting ``candidate`` first; every leaf is then
    compared through canonical JSON so ``True``/``1`` and ``1``/``1.0`` never compare
    equal.  A matching candidate returns ``expected``.
    """
    expected = prepare_receptor(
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
        component_candidate=component_candidate,
        residue_candidate=residue_candidate,
        template_bytes=template_bytes,
        declared_chains=declared_chains,
    )
    problems: list[str] = []
    if isinstance(candidate, ReceptorPreparation):
        raw = getattr(candidate, "record", None)
        if not isinstance(raw, Mapping):
            raise InputError(
                "candidate.record: expected a receptor preparation record mapping",
                details=[f"candidate.record: got {type(raw).__name__}"],
            )
        try:
            candidate_status = candidate.status
        except Exception:
            candidate_status = None
        if type(candidate_status) is not str or candidate_status != expected.status:
            problems.append(
                f"candidate.status: expected {describe(expected.status)}, got "
                f"{_clip(candidate_status)}"
            )
        candidate_problems = getattr(candidate, "problems", None)
        if (
            type(candidate_problems) is not tuple
            or tuple(candidate_problems) != expected.problems
        ):
            problems.append(
                f"candidate.problems: expected {describe(expected.problems)}, got "
                f"{_clip(candidate_problems)}"
            )
        if not _bytes_match(getattr(candidate, "pdb", None), expected.pdb):
            problems.append("candidate.pdb bytes differ from full replay")
        if not _bytes_match(getattr(candidate, "pdbqt", None), expected.pdbqt):
            problems.append("candidate.pdbqt bytes differ from full replay")
        try:
            candidate_correspondence = _candidate_tree(
                getattr(candidate, "atom_correspondence", None)
            )
            expected_correspondence = _candidate_tree(expected.atom_correspondence)
        except RecursionError as error:
            raise InputError(
                "candidate: cyclic or excessively nested record"
            ) from error
        candidate_text = _canonical_json_text(candidate_correspondence)
        expected_text = _canonical_json_text(expected_correspondence)
        if candidate_text is None or expected_text is None or candidate_text != expected_text:
            problems.append(
                "candidate.atom_correspondence differs from full replay"
            )
    elif isinstance(candidate, Mapping):
        raw = candidate
    else:
        raise InputError(
            "candidate: expected a ReceptorPreparation value or a receptor "
            "preparation record mapping",
            details=[f"candidate: got {type(candidate).__name__}"],
        )

    try:
        raw = _candidate_tree(raw)
        numeric = sorted(set(_numeric_problems(raw)))
    except RecursionError as error:
        raise InputError("candidate: cyclic or excessively nested record") from error
    if numeric:
        raise InputError(
            "candidate receptor preparation contains invalid numeric values",
            details=numeric,
        )
    try:
        validate_document(raw, "dock_receptor_preparation", "candidate")
    except ConfigError as error:
        raise InputError(error.message, details=error.details) from error
    except RecursionError as error:
        raise InputError("candidate: cyclic or excessively nested record") from error

    problems.extend(receptor_decision_problems(raw))
    try:
        differences = _record_differences(expected.record, raw, "candidate")
    except RecursionError as error:
        raise InputError("candidate: cyclic or excessively nested record") from error
    problems.extend(_capped_differences(differences, "candidate"))
    combined = sorted(set(problems))
    if combined:
        raise InputError(
            "candidate receptor preparation does not match full replay from frozen "
            "structure, protocol, rule and template bytes",
            details=combined,
        )
    return expected


__all__ = [
    "RECEPTOR_PREPARATION_REASON_CODES",
    "ReceptorPreparation",
    "prepare_receptor",
    "replay_receptor_preparation",
]
