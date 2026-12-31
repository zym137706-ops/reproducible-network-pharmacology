"""Item-by-item cross-check of receptor PDB/PDBQT outputs against an atom mapping.

The cross-check is synthetic and offline.  It replays the upstream component and residue
decisions, re-verifies the frozen acquisition hashes, independently parses the supplied PDB
and PDBQT bytes, recomputes the source-to-template atom pairing and locked Meeko AD4 atom
types from the frozen input plan and bound offline template bundle, and compares eight named
checks without trusting the supplied output bytes or the mapping's claimed serials as ground
truth.  The returned record is schema-validated before it is exposed.

No docking is run and no result claims binding, biological validation or G11 approval.
PDBQT partial charges are not independently recomputed; a pure charge edit in valid PDBQT
bytes is outside the M3.4.6 checks and is documented in the returned notes.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any

from ..config import validate_document
from ..errors import ConfigError, InputError, safe_text
from ..strict_json import number_problems
from ._numbers import oversized_numbers
from ._receptor_io import (
    PdbAtom,
    PdbqtAtom,
    coordinate_distance,
    parse_pdb_atoms,
    parse_rigid_pdbqt_atoms,
)
from .components import _candidate_tree, replay_component_decisions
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
    _validate_inputs,
    replay_residue_decisions,
)

#: Closed schema vocabulary of ``dock_receptor_cross_check.reason_codes``, in enum order.
RECEPTOR_CROSS_CHECK_REASON_CODES: tuple[str, ...] = (
    "altloc_mismatch",
    "atom_count_mismatch",
    "chain_map_not_bijective",
    "coordinate_mismatch_pdb_to_pdbqt",
    "coordinate_mismatch_source_to_pdb",
    "coordinate_mismatch_source_to_pdbqt",
    "excluded_source_atom_present",
    "hydrogen_owner_unresolved",
    "index_not_closed",
    "mapping_record_invalid",
    "output_bytes_unreadable",
    "residue_identity_mismatch",
    "source_heavy_atom_unmapped",
    "template_identity_mismatch",
    "mapping_failed",
    "tolerance_invalid",
)

#: Required check names in the order of ``checks.required`` in the cross-check schema.
CROSS_CHECK_NAMES: tuple[str, ...] = (
    "source_heavy_atom_bijection",
    "index_closure",
    "residue_component_identity",
    "altloc_consistency",
    "hydrogen_owners_and_merge_counts",
    "template_identity",
    "atom_counts",
    "coordinate_comparison",
)

_REASON_ORDER = {code: index for index, code in enumerate(RECEPTOR_CROSS_CHECK_REASON_CODES)}
_MAPPING_HASH_FIELDS = (
    "chain_map",
    "mappings",
    "source_to_pdb",
    "source_to_pdbqt",
    "pdb_to_source",
    "pdbqt_to_source",
    "pdb_to_pdbqt",
    "hydrogen_accounting",
)
_KEPT_CATEGORIES = ("water", "metal", "cofactor", "other_ligand")
_MAX_DIFFERENCES = 50


@dataclass(frozen=True)
class ReceptorCrossCheck:
    """A schema-valid receptor cross-check record and its internal problems.

    ``problems`` is empty only when the overall status is ``passed``.  For
    ``failed`` and ``not_evaluable`` records it deterministically lists every
    non-passed check in :data:`CROSS_CHECK_NAMES` order, followed by the
    coordinate comparison when that comparison did not pass.
    """

    record: dict[str, Any]
    problems: tuple[str, ...]

    @property
    def status(self) -> str:
        """The record's ``passed``, ``failed`` or ``not_evaluable`` status."""
        return self.record["status"]


@dataclass(frozen=True)
class _ExpectedHeavy:
    source_row_index: int
    source_atom_id: str | None
    source_atom_name: str
    element: str
    coords: tuple[float, float, float]
    source_altloc_id: str
    label_asym_id: str
    entity_seq_id: int | None
    auth_asym_id: str
    auth_seq_num: int
    ins_code: str
    comp_id: str
    output_atom_name: str = ""


@dataclass(frozen=True)
class _ExpectedHydrogen:
    atom_name: str
    parent_atom_name: str
    ad4_type: str
    merged: bool
    owner_source_row_index: int | None


@dataclass(frozen=True)
class _ExpectedGroup:
    meeko_key: str
    template_id: str | None
    residue_kind: str
    locator: tuple[Any, ...]
    comp_id: str
    label_asym_id: str
    entity_seq_id: int | None
    auth_asym_id: str
    auth_seq_num: int
    ins_code: str
    pdb_chain: str
    source_heavy: tuple[_ExpectedHeavy, ...]
    retained_h: tuple[_ExpectedHydrogen, ...]
    merged_h: tuple[_ExpectedHydrogen, ...]
    expected_elements: dict[str, str]
    expected_types: dict[str, str]
    template_problems: tuple[str, ...]


@dataclass(frozen=True)
class _MonomerFacts:
    types_by_index: dict[int, str]
    raw_by_index: dict[int, int | None]


@dataclass(frozen=True)
class _ExpectedModel:
    groups: dict[tuple[str, int, str], _ExpectedGroup]
    groups_by_mapping_key: dict[tuple[Any, ...], _ExpectedGroup]
    source_by_index: dict[int, _ExpectedHeavy]
    excluded_heavy: tuple[_ExpectedHeavy, ...]
    chain_map: tuple[dict[str, str], ...]
    retained_by_locator: dict[tuple[str, int], _ExpectedGroup]


@dataclass
class _Issues:
    codes: set[str]
    differences: list[str]

    @classmethod
    def create(cls) -> _Issues:
        return cls(codes=set(), differences=[])

    def add(self, code: str, difference: str) -> None:
        self.codes.add(code)
        self.differences.append(difference)

    def merge(self, other: _Issues) -> None:
        self.codes.update(other.codes)
        self.differences.extend(other.differences)


def _ordered_codes(codes: Sequence[str] | set[str]) -> list[str]:
    unique = set(codes)
    unknown = sorted(code for code in unique if code not in _REASON_ORDER)
    if unknown:
        raise RuntimeError(f"internal receptor cross-check reason code(s): {unknown}")
    return sorted(unique, key=_REASON_ORDER.__getitem__)


def _clean_difference(value: Any) -> str:
    try:
        raw = value if isinstance(value, str) else str(value)
    except Exception:  # noqa: BLE001 - diagnostics must not escape
        raw = type(value).__name__
    text = " ".join(safe_text(raw).split())
    if len(text) > 500:
        text = text[:497] + "..."
    return text or "unspecified difference"


def _capped_differences(differences: Sequence[str]) -> tuple[list[str], int]:
    unique = sorted({_clean_difference(item) for item in differences})
    return unique[:_MAX_DIFFERENCES], len(unique)


def _empty_evidence(check_name: str) -> dict[str, Any]:
    if check_name == "source_heavy_atom_bijection":
        return {
            "source_heavy_atoms": 0,
            "mapped_source_heavy_atoms": 0,
            "pdb_rows": 0,
            "pdbqt_rows": 0,
            "excluded_source_atoms": 0,
        }
    if check_name == "index_closure":
        return {
            "forward_index_entries": 0,
            "reverse_index_entries": 0,
            "pdb_rows": 0,
            "pdbqt_rows": 0,
        }
    if check_name == "residue_component_identity":
        return {"chain_map_entries": 0, "compared_rows": 0, "mismatches_sampled": 0}
    if check_name == "altloc_consistency":
        return {"compared_rows": 0, "nonblank_output_altlocs": 0}
    if check_name == "hydrogen_owners_and_merge_counts":
        return {
            "template_added_hydrogens_in_output": 0,
            "merged_hydrogens_not_in_output": 0,
            "owners_resolved": 0,
        }
    if check_name == "template_identity":
        return {"compared_residues": 0, "residues_with_template": 0}
    if check_name == "atom_counts":
        return {
            "source_heavy_atoms": 0,
            "pdb_rows": 0,
            "pdbqt_rows": 0,
            "template_added_hydrogens_in_output": 0,
        }
    return {
        "compared_source_to_pdb": 0,
        "compared_source_to_pdbqt": 0,
        "compared_pdb_to_pdbqt": 0,
        "max_source_to_pdb_angstrom": None,
        "max_source_to_pdbqt_angstrom": None,
        "max_pdb_to_pdbqt_angstrom": None,
    }


def _not_evaluable_check(
    check_name: str, reason_codes: Sequence[str], *, evidence: Mapping[str, Any] | None = None
) -> dict[str, Any]:
    codes = _ordered_codes(reason_codes)
    if not codes:
        codes = ["mapping_failed"]
    return {
        "verdict": "not_evaluable",
        "reason_codes": codes,
        "differences": [],
        "difference_count": 0,
        "evidence": dict(evidence) if evidence is not None else _empty_evidence(check_name),
    }


def _evaluated_check(
    check_name: str,
    issues: _Issues,
    evidence: Mapping[str, Any],
) -> dict[str, Any]:
    diffs = list(issues.differences)
    codes = set(issues.codes)
    if codes or diffs:
        if not codes:
            codes.add("mapping_failed")
        if not diffs:
            diffs.append(
                f"{check_name}: failed without an itemized difference for "
                f"{_ordered_codes(codes)}"
            )
        shown, total = _capped_differences(diffs)
        return {
            "verdict": "failed",
            "reason_codes": _ordered_codes(codes),
            "differences": shown,
            "difference_count": total,
            "evidence": dict(evidence),
        }
    return {
        "verdict": "passed",
        "reason_codes": [],
        "differences": [],
        "difference_count": 0,
        "evidence": dict(evidence),
    }


def _blank_coordinates(
    reason_codes: Sequence[str], source_tolerance: float, output_tolerance: float
) -> dict[str, Any]:
    codes = _ordered_codes(reason_codes) or ["mapping_failed"]
    return {
        "verdict": "not_evaluable",
        "reason_codes": codes,
        "differences": [],
        "compared_atoms": 0,
        "max_source_to_pdb_angstrom": None,
        "max_source_to_pdbqt_angstrom": None,
        "max_pdb_to_pdbqt_angstrom": None,
        "declared_source_tolerance_angstrom": source_tolerance,
        "declared_output_tolerance_angstrom": output_tolerance,
    }


def _coordinate_evidence(
    coordinates: Mapping[str, Any],
    compared_source_to_pdb: int,
    compared_source_to_pdbqt: int,
    compared_pdb_to_pdbqt: int,
) -> dict[str, Any]:
    return {
        "compared_source_to_pdb": compared_source_to_pdb,
        "compared_source_to_pdbqt": compared_source_to_pdbqt,
        "compared_pdb_to_pdbqt": compared_pdb_to_pdbqt,
        "max_source_to_pdb_angstrom": coordinates["max_source_to_pdb_angstrom"],
        "max_source_to_pdbqt_angstrom": coordinates["max_source_to_pdbqt_angstrom"],
        "max_pdb_to_pdbqt_angstrom": coordinates["max_pdb_to_pdbqt_angstrom"],
    }


def _coordinate_check(
    coordinates: Mapping[str, Any],
    compared_source_to_pdb: int,
    compared_source_to_pdbqt: int,
    compared_pdb_to_pdbqt: int,
    *,
    difference_count: int = 0,
) -> dict[str, Any]:
    evidence = _coordinate_evidence(
        coordinates,
        compared_source_to_pdb,
        compared_source_to_pdbqt,
        compared_pdb_to_pdbqt,
    )
    verdict = coordinates["verdict"]
    if verdict == "failed":
        return {
            "verdict": "failed",
            "reason_codes": list(coordinates["reason_codes"]),
            "differences": list(coordinates["differences"]),
            "difference_count": max(1, difference_count),
            "evidence": evidence,
        }
    if verdict == "not_evaluable":
        return {
            "verdict": "not_evaluable",
            "reason_codes": list(coordinates["reason_codes"]),
            "differences": [],
            "difference_count": 0,
            "evidence": evidence,
        }
    return {
        "verdict": "passed",
        "reason_codes": [],
        "differences": [],
        "difference_count": 0,
        "evidence": evidence,
    }


def _normalize_notes(notes: Sequence[str]) -> list[str]:
    unique = sorted({_clean_difference(note) for note in notes})
    return unique[:50]


def _nonfinite_number_problems(value: Any, path: str = "record") -> list[str]:
    if isinstance(value, float) and not math.isfinite(value):
        return [f"{path}: non-finite float"]
    if isinstance(value, Mapping):
        return [
            problem
            for key, item in value.items()
            for problem in _nonfinite_number_problems(item, f"{path}.{key}")
        ]
    if isinstance(value, list):
        return [
            problem
            for index, item in enumerate(value)
            for problem in _nonfinite_number_problems(item, f"{path}[{index}]")
        ]
    return []


def _validate_record_and_finish(
    *,
    receptor_id: str,
    assembly_id: str,
    protocol_id: str,
    source: Mapping[str, Any],
    template_reference: Mapping[str, Any],
    outputs: Mapping[str, Any],
    mapping_sha256: str,
    tolerances: Mapping[str, Any],
    coordinates: Mapping[str, Any],
    checks: Mapping[str, Mapping[str, Any]],
    notes: Sequence[str],
) -> ReceptorCrossCheck:
    codes: set[str] = set(coordinates["reason_codes"])
    for name in CROSS_CHECK_NAMES:
        codes.update(checks[name]["reason_codes"])
    top_codes = _ordered_codes(codes)
    verdicts = [coordinates["verdict"], *(checks[name]["verdict"] for name in CROSS_CHECK_NAMES)]
    if "failed" in verdicts:
        status = "failed"
    elif "not_evaluable" in verdicts:
        status = "not_evaluable"
    else:
        status = "passed"
    record: dict[str, Any] = {
        "schema_version": "1.0",
        "receptor_id": receptor_id,
        "assembly_id": assembly_id,
        "protocol_id": protocol_id,
        "status": status,
        "reason_codes": top_codes,
        "source": copy.deepcopy(dict(source)),
        "receptor_template_rule": copy.deepcopy(dict(template_reference)),
        "outputs": copy.deepcopy(dict(outputs)),
        "mapping_sha256": mapping_sha256,
        "tolerances": copy.deepcopy(dict(tolerances)),
        "coordinates": copy.deepcopy(dict(coordinates)),
        "checks": {
            name: copy.deepcopy(dict(checks[name]))
            for name in CROSS_CHECK_NAMES
        },
        "notes": _normalize_notes(notes),
    }
    location = f"receptor_cross_check[{receptor_id}/{assembly_id}]"
    nonfinite = _nonfinite_number_problems(record)
    if nonfinite:
        raise RuntimeError(
            "internal dock_receptor_cross_check numeric violation: "
            + "; ".join(nonfinite)
        )
    try:
        validate_document(record, "dock_receptor_cross_check", location)
    except ConfigError as error:
        details = "; ".join(error.details)
        raise RuntimeError(
            "internal dock_receptor_cross_check schema violation: "
            + error.message
            + (f": {details}" if details else "")
        ) from error
    except RecursionError as error:
        raise RuntimeError(
            "internal dock_receptor_cross_check schema violation: record nesting too deep"
        ) from error
    problems: list[str] = []
    if status != "passed":
        for name in CROSS_CHECK_NAMES:
            check = record["checks"][name]
            if check["verdict"] != "passed":
                problems.append(f"{name}: {', '.join(check['reason_codes'])}")
        if record["coordinates"]["verdict"] != "passed":
            problems.append(
                "coordinates: "
                + ", ".join(record["coordinates"]["reason_codes"])
            )
    return ReceptorCrossCheck(record=record, problems=tuple(problems))


def _finite_positive_tolerance(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise InputError(
            f"invalid tolerances.{name}",
            details=[f"tolerances.{name}: expected a finite positive number; got {value!r}"],
        )
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise InputError(
            f"invalid tolerances.{name}",
            details=[f"tolerances.{name}: expected a finite positive number; got {value!r}"],
        )
    return number


def _require_integer_indices(record: Mapping[str, Any]) -> None:
    """JSON Schema accepts 1.0 as integer, but offsets and serials must be ints."""

    def require_index(value: Any, path: str) -> None:
        if value is not None and type(value) is not int:
            raise InputError(
                f"mapping.{path}: expected an integer index",
                details=[f"mapping.{path}: got {value!r}"],
            )

    for i, row in enumerate(record["mappings"]):
        for key in (
            "source_row_index", "entity_seq_id", "auth_seq_num", "owner_source_row_index",
            "owner_pdb_serial", "owner_pdbqt_serial", "pdb_row_index", "pdb_serial",
            "pdbqt_row_index", "pdbqt_serial",
        ):
            require_index(row[key], f"mappings[{i}].{key}")
    for key in ("source_to_pdb", "source_to_pdbqt"):
        for source, serial in record[key].items():
            require_index(serial, f"{key}[{source!r}]")
    for key in ("pdb_to_source", "pdbqt_to_source", "pdb_to_pdbqt"):
        for i, value in enumerate(record[key]):
            require_index(value, f"{key}[{i}]")
    for i, row in enumerate(record["hydrogen_accounting"]["merged_hydrogens"]):
        require_index(
            row["owner_source_row_index"],
            f"hydrogen_accounting.merged_hydrogens[{i}].owner_source_row_index",
        )


def _validated_mapping(mapping: Any) -> dict[str, Any]:
    if not isinstance(mapping, Mapping):
        raise InputError(
            "mapping: expected a dock_receptor_atom_mapping record mapping",
            details=[f"mapping: got {type(mapping).__name__}"],
        )
    try:
        raw = _candidate_tree(mapping)
        numeric = sorted(
            set(number_problems(raw, ("mapping",)) + oversized_numbers(raw, "mapping"))
        )
    except RecursionError as error:
        raise InputError("mapping: cyclic or excessively nested record") from error
    if numeric:
        raise InputError("mapping contains invalid numeric values", details=numeric)
    try:
        validate_document(raw, "dock_receptor_atom_mapping", "mapping")
    except ConfigError as error:
        raise InputError(error.message, details=error.details) from error
    except RecursionError as error:
        raise InputError("mapping: cyclic or excessively nested record") from error
    _require_integer_indices(raw)
    return raw


def _mapping_sha256(mapping: Mapping[str, Any]) -> str:
    payload = {field: mapping[field] for field in _MAPPING_HASH_FIELDS}
    try:
        encoded = json.dumps(
            payload,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=False,
            allow_nan=False,
        ).encode("utf-8")
    except (TypeError, ValueError, UnicodeEncodeError) as error:
        raise ValueError(f"mapping snapshot is not canonical JSON: {error}") from error
    return hashlib.sha256(encoded).hexdigest()


def _crosscheck_outputs(
    mapping: Mapping[str, Any], pdb_bytes: bytes, pdbqt_bytes: bytes
) -> dict[str, Any]:
    if mapping["status"] == "blocked":
        pdb_path = _OUTPUT_PDB_PATH
        pdbqt_path = _OUTPUT_PDBQT_PATH
    else:
        pdb_path = mapping["outputs"]["receptor_pdb"]["path"]
        pdbqt_path = mapping["outputs"]["receptor_pdbqt"]["path"]
    return {
        "receptor_pdbqt": {
            "path": pdbqt_path,
            "sha256": hashlib.sha256(pdbqt_bytes).hexdigest(),
        },
        "receptor_pdb": {
            "path": pdb_path,
            "sha256": hashlib.sha256(pdb_bytes).hexdigest(),
        },
    }


def _blocked_mapping_reason_codes(mapping: Mapping[str, Any]) -> list[str]:
    translated = {
        code if code in _REASON_ORDER else "mapping_failed"
        for code in mapping["reason_codes"]
    }
    return _ordered_codes(translated) or ["mapping_failed"]


def _blocked_mapping_notes(
    mapping: Mapping[str, Any],
    *,
    receptor_id: str,
    assembly_id: str,
    protocol_id: str,
) -> list[str]:
    notes = [
        "mapping status is blocked with reason_codes "
        f"{list(mapping['reason_codes'])!r}; mapping-bound indices are not evaluable"
    ]
    for field, actual, expected in (
        ("receptor_id", mapping["receptor_id"], receptor_id),
        ("assembly_id", mapping["assembly_id"], assembly_id),
        ("protocol_id", mapping["protocol_id"], protocol_id),
    ):
        if actual != expected:
            notes.append(
                f"mapping status is blocked and mapping.{field} {actual!r} differs "
                f"from {expected!r}"
            )
    return notes


def _mapping_metadata_problems(
    mapping: Mapping[str, Any],
    *,
    receptor_id: str,
    assembly_id: str,
    protocol_id: str,
    source: Mapping[str, Any],
    template_reference: Mapping[str, Any],
    tolerances: Mapping[str, Any],
    pdb_bytes: bytes,
    pdbqt_bytes: bytes,
) -> tuple[_Issues, bool]:
    issues = _Issues.create()
    comparisons = (
        ("receptor_id", mapping["receptor_id"], receptor_id),
        ("assembly_id", mapping["assembly_id"], assembly_id),
        ("protocol_id", mapping["protocol_id"], protocol_id),
    )
    for field, actual, expected in comparisons:
        if actual != expected:
            issues.add(
                "mapping_record_invalid",
                f"mapping_record_invalid: mapping.{field} {actual!r} != {expected!r}",
            )
    if mapping["source"] != source:
        issues.add(
            "mapping_record_invalid",
            "mapping_record_invalid: mapping.source differs from the replayed frozen source",
        )
    if mapping["receptor_template_rule"] != template_reference:
        issues.add(
            "mapping_record_invalid",
            "mapping_record_invalid: mapping.receptor_template_rule differs from the protocol",
        )
    if mapping["tolerances"] != tolerances:
        issues.add(
            "mapping_record_invalid",
            "mapping_record_invalid: mapping.tolerances differs from the protocol tolerances",
        )
    output_refs = mapping["outputs"]
    if output_refs["receptor_pdb"]["sha256"] != hashlib.sha256(pdb_bytes).hexdigest():
        issues.add(
            "mapping_record_invalid",
            "mapping_record_invalid: mapping.outputs.receptor_pdb sha256 differs from "
            "the supplied PDB bytes",
        )
    if output_refs["receptor_pdbqt"]["sha256"] != hashlib.sha256(pdbqt_bytes).hexdigest():
        issues.add(
            "mapping_record_invalid",
            "mapping_record_invalid: mapping.outputs.receptor_pdbqt sha256 differs from "
            "the supplied PDBQT bytes",
        )
    if output_refs["receptor_pdb"]["path"] == output_refs["receptor_pdbqt"]["path"]:
        issues.add(
            "mapping_record_invalid",
            "mapping_record_invalid: PDB and PDBQT output paths are identical",
        )
    if output_refs["receptor_pdb"]["path"] != _OUTPUT_PDB_PATH:
        issues.add(
            "mapping_record_invalid",
            f"mapping_record_invalid: mapping.outputs.receptor_pdb path "
            f"{output_refs['receptor_pdb']['path']!r} is not {_OUTPUT_PDB_PATH!r}",
        )
    if output_refs["receptor_pdbqt"]["path"] != _OUTPUT_PDBQT_PATH:
        issues.add(
            "mapping_record_invalid",
            f"mapping_record_invalid: mapping.outputs.receptor_pdbqt path "
            f"{output_refs['receptor_pdbqt']['path']!r} is not {_OUTPUT_PDBQT_PATH!r}",
        )
    try:
        recomputed = _mapping_sha256(mapping)
    except ValueError as error:
        issues.add(
            "mapping_record_invalid",
            f"mapping_record_invalid: mapping_sha256 cannot be recomputed: {error}",
        )
        return issues, True
    hash_ok = recomputed == mapping["mapping_sha256"]
    if not hash_ok:
        issues.add(
            "mapping_record_invalid",
            "mapping_record_invalid: mapping_sha256 does not match the canonical digest "
            f"of the eight snapshot fields (recomputed {recomputed})",
        )
    return issues, not hash_ok


def _mapping_locator_key(row: Mapping[str, Any]) -> tuple[Any, ...]:
    if row["residue_kind"] == "protein":
        return (
            "protein",
            row["label_asym_id"],
            row["entity_seq_id"],
            row["auth_asym_id"],
            row["auth_seq_num"],
            row["ins_code"],
            row["comp_id"],
        )
    return (
        "non_protein",
        row["label_asym_id"],
        row["auth_asym_id"],
        row["auth_seq_num"],
        row["ins_code"],
        row["comp_id"],
    )


def _group_locator_key(group: _ExpectedGroup) -> tuple[Any, ...]:
    if group.residue_kind == "protein":
        return (
            "protein",
            group.label_asym_id,
            group.entity_seq_id,
            group.auth_asym_id,
            group.auth_seq_num,
            group.ins_code,
            group.comp_id,
        )
    return (
        "non_protein",
        group.label_asym_id,
        group.auth_asym_id,
        group.auth_seq_num,
        group.ins_code,
        group.comp_id,
    )


def _mapping_rows_by_group(
    mapping: Mapping[str, Any], model: _ExpectedModel
) -> tuple[dict[tuple[str, int, str], list[Mapping[str, Any]]], list[Mapping[str, Any]]]:
    grouped: dict[tuple[str, int, str], list[Mapping[str, Any]]] = defaultdict(list)
    unknown: list[Mapping[str, Any]] = []
    for row in mapping["mappings"]:
        group = model.groups_by_mapping_key.get(_mapping_locator_key(row))
        if group is None:
            unknown.append(row)
            continue
        grouped[(group.pdb_chain, group.auth_seq_num, group.ins_code)].append(row)
    return grouped, unknown


def _source_entity_ids(
    rows: Sequence[tuple[int, Mapping[str, Any], tuple[float, float, float]]],
) -> dict[str, str]:
    entities: dict[str, set[str]] = defaultdict(set)
    for _index, row, _coords in rows:
        label = row.get("label_asym_id")
        entity = row.get("label_entity_id")
        if isinstance(label, str) and isinstance(entity, str) and entity not in ("?", "."):
            entities[label].add(entity)
    result: dict[str, str] = {}
    for label, values in entities.items():
        if len(values) == 1:
            result[label] = next(iter(values))
    return result


def _error_text(error: BaseException) -> str:
    try:
        raw = safe_text(str(error))
    except Exception:  # noqa: BLE001 - diagnostics must not escape
        raw = type(error).__name__
    text = " ".join(raw.split())
    return text or type(error).__name__


def _meeko_expected_monomer_facts(
    *,
    plan: Any,
    template_document: Mapping[str, Any],
    chem_templates: Any,
) -> dict[str, _MonomerFacts]:
    """Recompute per-template atom types and source atom pairing with locked Meeko.

    The replayed input plan and hash-bound template bundle are handed to the locked
    Meeko Polymer builder only to obtain the template-index -> atom-type map and the
    template-index -> raw written-atom-index correspondence.  The supplied PDB/PDBQT
    bytes and the mapping record are never consulted.
    """
    try:
        from meeko import MoleculePreparation, Polymer  # noqa: PLC0415
    except Exception as error:  # noqa: BLE001 - optional dependency boundary
        raise _Blocked(
            "Meeko receptor typing failed ("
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
    except Exception as error:  # noqa: BLE001 - Meeko boundary
        raise _Blocked(
            "Meeko receptor typing failed ("
            f"{type(error).__name__}): {_error_text(error)}"
        ) from error

    ignored = poly.get_ignored_monomers()
    if ignored:
        raise _Blocked(
            "Meeko ignored receptor residues while typing: "
            + ", ".join(sorted(str(key) for key in ignored))
        )
    valid = poly.get_valid_monomers()
    if set(valid) != set(plan.input_units):
        raise _Blocked(
            "Meeko typed receptor residues differ from the replayed input plan"
        )
    facts: dict[str, _MonomerFacts] = {}
    for res_id, monomer in valid.items():
        unit = plan.input_units[res_id]
        key = unit["meeko_key"]
        if key not in template_document["residue_templates"]:
            raise _Blocked(
                f"template document has no residue template for {key!r} at {res_id!r}"
            )
        names = list(template_document["residue_templates"][key]["atom_name"])
        if (
            monomer.atom_names is None
            or list(monomer.atom_names) != names
            or monomer.rdkit_mol is None
            or monomer.molsetup is None
        ):
            raise _Blocked(
                f"Meeko monomer for {res_id!r} does not expose the bound template atoms"
            )
        if monomer.rdkit_mol.GetNumAtoms() != len(names):
            raise _Blocked(
                f"Meeko monomer atom count for {res_id!r} differs from template {key!r}"
            )
        atoms = list(monomer.molsetup.atoms)
        mapped = monomer.molsetup_mapidx
        if (
            not isinstance(mapped, Mapping)
            or len(mapped) != len(names)
            or set(mapped.values()) != set(range(len(names)))
            or any(
                type(index) is not int or not 0 <= index < len(atoms)
                for index in mapped
            )
            or any(type(value) is not int for value in mapped.values())
        ):
            raise _Blocked(
                f"Meeko monomer for {res_id!r} has incomplete template atom mapping"
            )
        types_by_index: dict[int, str] = {}
        for position, atom in enumerate(atoms):
            if getattr(atom, "index", None) != position:
                raise _Blocked(
                    f"Meeko setup atom indices for {res_id!r} are not sequential"
                )
            if position not in mapped:
                if not getattr(atom, "is_ignore", False):
                    raise _Blocked(
                        f"Meeko produced an unexpected padding atom for {res_id!r}"
                    )
                continue
            r_idx = mapped[position]
            if r_idx in types_by_index:
                raise _Blocked(
                    f"Meeko produced duplicate template atom mappings for {res_id!r}"
                )
            atom_type = getattr(atom, "atom_type", None)
            if not isinstance(atom_type, str) or not atom_type:
                raise _Blocked(
                    f"Meeko produced an invalid AD4 atom type for {res_id!r}"
                )
            types_by_index[r_idx] = atom_type
        if set(types_by_index) != set(range(len(names))):
            raise _Blocked(
                f"Meeko typing is incomplete for template {key!r} at {res_id!r}"
            )
        raw_mapping = monomer.mapidx_to_raw
        if not isinstance(raw_mapping, Mapping):
            raise _Blocked(
                f"Meeko monomer for {res_id!r} has no source atom mapping"
            )
        raw_by_index: dict[int, int | None] = {}
        for r_idx in range(len(names)):
            raw_idx = raw_mapping.get(r_idx)
            if raw_idx is not None and (
                type(raw_idx) is not int
                or not 0 <= raw_idx < len(unit["written_atoms"])
            ):
                raise _Blocked(
                    f"Meeko source atom mapping for {res_id!r} is out of range"
                )
            raw_by_index[r_idx] = raw_idx
        facts[res_id] = _MonomerFacts(
            types_by_index=types_by_index,
            raw_by_index=raw_by_index,
        )
    return facts


def _find_template_id(
    unit: Mapping[str, Any],
    *,
    base: Mapping[str, Any],
    upstream_residue: Mapping[str, Any],
    template_document: Mapping[str, Any],
) -> str | None:
    template_map = {
        entry["template_id"]: entry["meeko_key"]
        for entry in template_document["template_map"]
    }
    if unit["kind"] == "protein":
        matches: list[str] = []
        locator = unit["locator"]
        for field in ("nonstandard_residue_decisions", "protonation_assignments"):
            for row in base[field]:
                if (row["label_asym_id"], row["entity_seq_id"]) == locator:
                    template_id = row["template"]
                    if not isinstance(template_id, str) or not template_id:
                        raise _Blocked(
                            f"residue {locator!r} has a missing template id in {field}"
                        )
                    matches.append(template_id)
        if len(set(matches)) > 1:
            raise _Blocked(
                f"residue {locator!r} resolves to conflicting template ids {sorted(set(matches))!r}"
            )
        if matches:
            return matches[0]
        candidates = sorted(
            template_id
            for template_id, meeko_key in template_map.items()
            if meeko_key == unit["meeko_key"]
        )
        return candidates[0] if len(candidates) == 1 else None
    if unit["kind"] == "cofactor":
        occurrence = unit["locator"]
        matches = []
        for row in upstream_residue.get("cofactor_templates", ()):
            row_occurrence = (
                row["label_asym_id"],
                row["auth_asym_id"],
                row["auth_seq_num"],
                row["ins_code"],
            )
            if row_occurrence == occurrence:
                template_id = row["template"]
                if not isinstance(template_id, str) or not template_id:
                    raise _Blocked(
                        f"cofactor {occurrence!r} has a missing template id"
                    )
                matches.append(template_id)
        if len(set(matches)) > 1:
            raise _Blocked(
                f"cofactor {occurrence!r} resolves to conflicting template ids "
                f"{sorted(set(matches))!r}"
            )
        if not matches:
            raise _Blocked(f"cofactor {occurrence!r} has no explicit template decision")
        return matches[0]
    return None


def _collect_source_heavy_rows(
    *,
    base: Mapping[str, Any],
    rows: Sequence[tuple[int, Mapping[str, Any], tuple[float, float, float]]],
    source_file: str,
) -> tuple[
    list[_ExpectedHeavy],
    dict[tuple[str, int], list[_ExpectedHeavy]],
    dict[tuple[str, str, int, str], list[_ExpectedHeavy]],
    dict[str, str],
]:
    retained_labels = {
        row["label_asym_id"] for row in base["retained_protein_chains"]
    }
    selected_alt = {
        (row["label_asym_id"], row["entity_seq_id"]): row["selected_altloc"]
        for row in base["alternate_conformer_decisions"]
        if row["selection"] == "selected"
    }
    kept_occurrences: dict[tuple[str, str, int, str], tuple[str, str]] = {}
    for category in _KEPT_CATEGORIES:
        for row in base["component_decisions"][category]:
            if row["decision"] == "kept":
                kept_occurrences[
                    (
                        row["label_asym_id"],
                        row["auth_asym_id"],
                        row["auth_seq_num"],
                        row["ins_code"],
                    )
                ] = (category, row["comp_id"])

    all_heavy: list[_ExpectedHeavy] = []
    protein_by_locator: dict[tuple[str, int], list[_ExpectedHeavy]] = defaultdict(list)
    component_by_occurrence: dict[
        tuple[str, str, int, str], list[_ExpectedHeavy]
    ] = defaultdict(list)
    entity_ids = _source_entity_ids(rows)

    for index, row, (x, y, z) in rows:
        label_asym_id = row.get("label_asym_id")
        auth_asym_id = row.get("auth_asym_id")
        auth_text = row.get("auth_seq_id")
        type_symbol = row.get("type_symbol")
        atom_name = row.get("label_atom_id")
        comp_id = row.get("label_comp_id")
        if not all(
            isinstance(value, str)
            for value in (label_asym_id, auth_asym_id, auth_text, type_symbol, atom_name, comp_id)
        ):
            raise InputError(
                f"{source_file}: atom_site[{index}]: unreadable source atom identity"
            )
        assert isinstance(label_asym_id, str)
        assert isinstance(auth_asym_id, str)
        assert isinstance(auth_text, str)
        assert isinstance(type_symbol, str)
        assert isinstance(atom_name, str)
        assert isinstance(comp_id, str)
        try:
            auth_seq_num = int(auth_text)
        except ValueError as error:
            raise InputError(
                f"{source_file}: atom_site[{index}].auth_seq_id: {auth_text!r} is not an integer"
            ) from error
        altloc = _clean_alt(row.get("label_alt_id"))
        ins_code = _clean_ins(row.get("pdbx_pdb_ins_code"))
        if altloc is None or ins_code is None:
            raise InputError(
                f"{source_file}: atom_site[{index}]: invalid alternate location or insertion code"
            )
        if type_symbol.upper() in {"H", "D"}:
            continue
        raw_id = row.get("id")
        source_atom_id = (
            raw_id if isinstance(raw_id, str) and raw_id not in ("", "?", ".") else None
        )
        entity_seq_id: int | None = None
        if label_asym_id in retained_labels:
            seq_text = row.get("label_seq_id")
            if not isinstance(seq_text, str) or not seq_text.isdigit():
                raise InputError(
                    f"{source_file}: atom_site[{index}].label_seq_id: "
                    f"{seq_text!r} is not a positive integer"
                )
            entity_seq_id = int(seq_text)
        heavy = _ExpectedHeavy(
            source_row_index=index,
            source_atom_id=source_atom_id,
            source_atom_name=atom_name,
            element=type_symbol,
            coords=(float(x), float(y), float(z)),
            source_altloc_id=altloc,
            label_asym_id=label_asym_id,
            entity_seq_id=entity_seq_id,
            auth_asym_id=auth_asym_id,
            auth_seq_num=auth_seq_num,
            ins_code=ins_code,
            comp_id=comp_id,
        )
        all_heavy.append(heavy)

        if label_asym_id in retained_labels:
            assert entity_seq_id is not None
            locator = (label_asym_id, entity_seq_id)
            selected = selected_alt.get(locator)
            if selected is not None:
                if altloc not in ("", selected):
                    continue
            elif altloc != "":
                continue
            protein_by_locator[locator].append(heavy)
        else:
            occurrence = (label_asym_id, auth_asym_id, auth_seq_num, ins_code)
            kept = kept_occurrences.get(occurrence)
            if kept is None or altloc != "":
                continue
            expected_comp = kept[1]
            if comp_id != expected_comp:
                raise InputError(
                    f"{source_file}: atom_site[{index}]: component identity {comp_id!r} "
                    f"does not match kept occurrence {expected_comp!r}"
                )
            component_by_occurrence[occurrence].append(heavy)

    return all_heavy, protein_by_locator, component_by_occurrence, entity_ids


def _build_expected_model(
    *,
    base: Mapping[str, Any],
    upstream_residue: Mapping[str, Any],
    plan: Any,
    rows: Sequence[tuple[int, Mapping[str, Any], tuple[float, float, float]]],
    source_file: str,
    template_document: Mapping[str, Any],
    chem_templates: Any,
) -> _ExpectedModel:
    (
        all_heavy,
        protein_by_locator,
        component_by_occurrence,
        entity_ids,
    ) = _collect_source_heavy_rows(base=base, rows=rows, source_file=source_file)

    retained_entities = {
        row["label_asym_id"]: row["entity_id"]
        for row in base["retained_protein_chains"]
    }
    template_map = {
        entry["template_id"]: entry["meeko_key"]
        for entry in template_document["template_map"]
    }
    comp_id_map = {
        entry["comp_id"]: entry["meeko_key"]
        for entry in template_document["comp_id_templates"]
    }
    merge_types = set(template_document["mk_prep"]["merge_these_atom_types"])
    template_docs = template_document["residue_templates"]

    groups: dict[tuple[str, int, str], _ExpectedGroup] = {}
    groups_by_mapping_key: dict[tuple[Any, ...], _ExpectedGroup] = {}
    retained_by_locator: dict[tuple[str, int], _ExpectedGroup] = {}
    expected_source_indices: set[int] = set()

    meeko_facts = _meeko_expected_monomer_facts(
        plan=plan,
        template_document=template_document,
        chem_templates=chem_templates,
    )

    for res_id, unit in plan.input_units.items():
        key = (unit["pdb_chain"], unit["resnum"], unit["icode"])
        if key in groups:
            raise _Blocked(f"two expected residues share output key {key!r}")
        protein = unit["kind"] == "protein"
        residue_kind = "protein" if protein else "non_protein"
        locator = unit["locator"]
        source_rows = (
            protein_by_locator.get(locator, [])
            if protein
            else component_by_occurrence.get(locator, [])
        )
        source_by_name = {atom.source_atom_name: atom for atom in source_rows}
        if len(source_by_name) != len(source_rows):
            raise _Blocked(
                f"frozen source residue {key!r} has duplicate heavy-atom names"
            )
        expected_source: list[_ExpectedHeavy] = []
        for atom_name, x, y, z, element in unit["written_atoms"]:
            source = source_by_name.get(atom_name)
            if source is None:
                raise _Blocked(
                    f"expected source heavy atom {atom_name!r} at {key!r} was not found "
                    "in the frozen structure"
                )
            if source.element.upper() != str(element).upper():
                raise _Blocked(
                    f"expected source heavy atom {atom_name!r} at {key!r} changed element"
                )
            if any(
                abs(actual - expected) > 1e-9
                for actual, expected in zip(
                    source.coords, (float(x), float(y), float(z)), strict=True
                )
            ):
                raise _Blocked(
                    f"expected source heavy atom {atom_name!r} at {key!r} changed "
                    "coordinates"
                )
            expected_source.append(source)
            expected_source_indices.add(source.source_row_index)

        meeko_key = unit["meeko_key"]
        template_id = _find_template_id(
            unit,
            base=base,
            upstream_residue=upstream_residue,
            template_document=template_document,
        )
        if template_id is not None:
            if template_map.get(template_id) != meeko_key:
                raise _Blocked(
                    f"template_id {template_id!r} does not map to meeko_key "
                    f"{meeko_key!r} for output residue {key!r}"
                )
        elif comp_id_map.get(unit["comp_id"]) != meeko_key:
            raise _Blocked(
                f"comp_id_templates does not map {unit['comp_id']!r} to "
                f"{meeko_key!r} for output residue {key!r}"
            )

        facts = meeko_facts.get(res_id)
        if facts is None:
            raise _Blocked(f"Meeko typing facts are missing for residue {res_id!r}")
        template_problems: list[str] = []
        try:
            loaded_template = chem_templates.residue_templates[meeko_key]
        except Exception as error:  # noqa: BLE001 - Meeko template mapping
            raise _Blocked(
                f"loaded template set has no meeko_key {meeko_key!r} for {key!r}: {error}"
            ) from error
        if meeko_key not in template_docs:
            raise _Blocked(
                f"template bundle has no residue_templates entry for {meeko_key!r}"
            )
        atom_names = list(loaded_template.atom_names)
        mol = loaded_template.mol
        atoms = list(mol.GetAtoms())
        if (
            len(atom_names) != len(atoms)
            or atom_names != list(template_docs[meeko_key]["atom_name"])
        ):
            raise _Blocked(
                f"template {meeko_key!r} atom names or atom count do not match its bound definition"
            )
        if len(set(atom_names)) != len(atom_names):
            raise _Blocked(f"template {meeko_key!r} atom names are not unique")
        template_by_raw: dict[int, int] = {}
        for index, atom in enumerate(atoms):
            atomic_num = int(atom.GetAtomicNum())
            name = atom_names[index]
            raw_idx = facts.raw_by_index.get(index)
            if atomic_num == 1:
                if raw_idx is not None:
                    raise _Blocked(
                        f"template {meeko_key!r} hydrogen {name!r} at {key!r} maps to "
                        "a source heavy atom"
                    )
                continue
            if raw_idx is None:
                raise _Blocked(
                    f"template {meeko_key!r} heavy atom {name!r} at {key!r} has no "
                    "source atom correspondence"
                )
            if raw_idx in template_by_raw:
                raise _Blocked(
                    f"template {meeko_key!r} at {key!r} maps more than one heavy atom "
                    f"to source atom index {raw_idx}"
                )
            template_by_raw[raw_idx] = index
        if len(template_by_raw) != len(expected_source):
            missing_sources = [
                source.source_atom_name
                for raw_idx, source in enumerate(expected_source)
                if raw_idx not in template_by_raw
            ]
            raise _Blocked(
                f"template {meeko_key!r} at {key!r} does not cover source heavy atoms "
                f"{sorted(missing_sources)!r}"
            )

        expected_elements: dict[str, str] = {}
        expected_types: dict[str, str] = {}
        expected_heavy: list[_ExpectedHeavy] = []
        for raw_idx, source in enumerate(expected_source):
            template_index = template_by_raw[raw_idx]
            name = atom_names[template_index]
            template_element = str(atoms[template_index].GetSymbol())
            if template_element.upper() != source.element.upper():
                template_problems.append(
                    f"template {meeko_key!r} heavy atom {name!r} at {key!r} has element "
                    f"{template_element!r}, while source atom "
                    f"{source.source_atom_name!r} has element {source.element!r}"
                )
            atom_type = facts.types_by_index.get(template_index)
            if not isinstance(atom_type, str) or not atom_type:
                raise _Blocked(
                    f"Meeko typing has no AD4 type for template atom {name!r} at {key!r}"
                )
            expected_heavy.append(replace(source, output_atom_name=name))
            expected_elements[name] = template_element
            expected_types[name] = atom_type

        template_heavy_source_by_name = {
            source.output_atom_name: source for source in expected_heavy
        }
        retained_h: list[_ExpectedHydrogen] = []
        merged_h: list[_ExpectedHydrogen] = []
        for index, atom in enumerate(atoms):
            if int(atom.GetAtomicNum()) != 1:
                continue
            name = atom_names[index]
            heavy_neighbors = [
                neighbor.GetIdx()
                for neighbor in atom.GetNeighbors()
                if int(neighbor.GetAtomicNum()) > 1
            ]
            if len(heavy_neighbors) != 1:
                template_problems.append(
                    f"template {meeko_key!r} hydrogen {name!r} must have "
                    f"exactly one heavy neighbor; found {len(heavy_neighbors)}"
                )
                continue
            parent_name = atom_names[heavy_neighbors[0]]
            ad4_type = facts.types_by_index.get(index)
            if not isinstance(ad4_type, str) or not ad4_type:
                raise _Blocked(
                    f"Meeko typing has no AD4 type for template hydrogen {name!r} "
                    f"at {key!r}"
                )
            merged = ad4_type in merge_types
            parent_source = template_heavy_source_by_name.get(parent_name)
            owner_index = (
                parent_source.source_row_index if parent_source is not None else None
            )
            hydrogen = _ExpectedHydrogen(
                atom_name=name,
                parent_atom_name=parent_name,
                ad4_type=ad4_type,
                merged=merged,
                owner_source_row_index=owner_index,
            )
            if parent_source is None:
                template_problems.append(
                    f"template {meeko_key!r} hydrogen {name!r} parent "
                    f"{parent_name!r} is absent from source heavy atoms at {key!r}"
                )
            if merged:
                merged_h.append(hydrogen)
            else:
                retained_h.append(hydrogen)
                expected_elements[name] = "H"
                expected_types[name] = ad4_type

        group = _ExpectedGroup(
            meeko_key=meeko_key,
            template_id=template_id,
            residue_kind=residue_kind,
            locator=tuple(locator) if not protein else (locator[0], locator[1]),
            comp_id=unit["comp_id"],
            label_asym_id=unit["label_asym_id"],
            entity_seq_id=unit["entity_seq_id"],
            auth_asym_id=unit["auth_asym_id"],
            auth_seq_num=unit["auth_seq_num"],
            ins_code=unit["ins_code"],
            pdb_chain=unit["pdb_chain"],
            source_heavy=tuple(expected_heavy),
            retained_h=tuple(retained_h),
            merged_h=tuple(merged_h),
            expected_elements=expected_elements,
            expected_types=expected_types,
            template_problems=tuple(sorted(set(template_problems))),
        )
        groups[key] = group
        groups_by_mapping_key[_group_locator_key(group)] = group
        if protein:
            retained_by_locator[(unit["label_asym_id"], unit["entity_seq_id"])] = group

    excluded_heavy = tuple(
        atom for atom in all_heavy if atom.source_row_index not in expected_source_indices
    )
    source_by_index = {
        atom.source_row_index: atom
        for group in groups.values()
        for atom in group.source_heavy
    }

    groups_by_label: dict[str, list[_ExpectedGroup]] = defaultdict(list)
    for group in groups.values():
        groups_by_label[group.label_asym_id].append(group)
    chain_map: list[dict[str, str]] = []
    for label in sorted(groups_by_label):
        members = groups_by_label[label]
        auth_values = {group.auth_asym_id for group in members}
        output_values = {group.pdb_chain for group in members}
        if len(auth_values) != 1 or len(output_values) != 1:
            raise _Blocked(
                f"output chain label {label!r} does not resolve to exactly one "
                "auth_asym_id and output_chain"
            )
        entity_id = entity_ids.get(label) or retained_entities.get(label)
        if entity_id is None:
            raise _Blocked(f"output chain label {label!r} has no frozen entity_id")
        chain_map.append(
            {
                "label_asym_id": label,
                "auth_asym_id": next(iter(auth_values)),
                "entity_id": entity_id,
                "output_chain": next(iter(output_values)),
            }
        )

    return _ExpectedModel(
        groups=groups,
        groups_by_mapping_key=groups_by_mapping_key,
        source_by_index=source_by_index,
        excluded_heavy=excluded_heavy,
        chain_map=tuple(chain_map),
        retained_by_locator=retained_by_locator,
    )


def _euclidean_distance(
    first: Sequence[Any], second: Sequence[Any]
) -> float:
    """Return Euclidean distance between two finite three-coordinate points."""
    if len(first) != 3 or len(second) != 3:
        raise ValueError("Euclidean distance requires two 3-coordinate points")
    left: list[float] = []
    right: list[float] = []
    for side, values in (("first", first), ("second", second)):
        for value in values:
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(f"{side} coordinate must be a finite number, got {value!r}")
            number = float(value)
            if not math.isfinite(number):
                raise ValueError(f"{side} coordinate must be finite, got {value!r}")
            (left if side == "first" else right).append(number)
    return coordinate_distance(left, right)


def _index_pdb_rows(
    rows: Sequence[PdbAtom],
) -> dict[tuple[str, int, str, str, str], list[PdbAtom]]:
    index: dict[tuple[str, int, str, str, str], list[PdbAtom]] = defaultdict(list)
    for row in rows:
        index[(row.chain, row.resnum, row.icode, row.resname, row.atom_name)].append(row)
    return index


def _index_pdbqt_rows(
    rows: Sequence[PdbqtAtom],
) -> dict[tuple[str, int, str, str, str], list[PdbqtAtom]]:
    index: dict[tuple[str, int, str, str, str], list[PdbqtAtom]] = defaultdict(list)
    for row in rows:
        index[(row.chain, row.resnum, row.icode, row.resname, row.atom_name)].append(row)
    return index


def _group_for_source(model: _ExpectedModel, source_row_index: int) -> _ExpectedGroup | None:
    for group in model.groups.values():
        if any(atom.source_row_index == source_row_index for atom in group.source_heavy):
            return group
    return None


def _mapping_source_rows(
    mapping: Mapping[str, Any],
) -> dict[str, list[Mapping[str, Any]]]:
    rows: dict[str, list[Mapping[str, Any]]] = defaultdict(list)
    for row in mapping["mappings"]:
        if row["role"] == "source_heavy_atom":
            rows[str(row["source_row_index"])].append(row)
    return rows


def _source_coord_problem(row: Mapping[str, Any], source: _ExpectedHeavy) -> str | None:
    coord = row["source_coord"]
    actual = (coord["x"], coord["y"], coord["z"])
    if any(
        isinstance(value, bool) or not isinstance(value, (int, float))
        for value in actual
    ):
        return "mapping source_coord contains a non-number"
    if any(
        abs(float(value) - expected) > 1e-9
        for value, expected in zip(actual, source.coords, strict=True)
    ):
        return (
            f"mapping source_coord {actual!r} differs from frozen source coordinate "
            f"{source.coords!r}"
        )
    return None


def _pdbqt_is_hydrogen_type(atom_type: str) -> bool:
    return atom_type.upper() in {"H", "HD", "HS"}


def _excluded_atom_present(
    excluded: _ExpectedHeavy,
    *,
    model: _ExpectedModel,
    pdb_rows: Sequence[PdbAtom],
    pdbqt_rows: Sequence[PdbqtAtom],
) -> list[str]:
    if excluded.entity_seq_id is not None:
        group = model.retained_by_locator.get(
            (excluded.label_asym_id, excluded.entity_seq_id)
        )
        if group is not None:
            expected_names = {atom.output_atom_name for atom in group.source_heavy}
            if excluded.source_atom_name in expected_names:
                return []
            key = (group.pdb_chain, group.auth_seq_num, group.ins_code)
            found: list[str] = []
            for kind, rows in (("PDB", pdb_rows), ("PDBQT", pdbqt_rows)):
                for row in rows:
                    if (
                        (row.chain, row.resnum, row.icode) == key
                        and row.resname == excluded.comp_id
                        and row.atom_name == excluded.source_atom_name
                    ):
                        found.append(
                            f"excluded source atom {excluded.label_asym_id}:"
                            f"{excluded.auth_seq_num}{excluded.ins_code} "
                            f"{excluded.comp_id}:{excluded.source_atom_name} appears in "
                            f"{kind} row {row.serial}"
                        )
            return found
    chains = {excluded.auth_asym_id, excluded.label_asym_id}
    found = []
    for kind, rows in (("PDB", pdb_rows), ("PDBQT", pdbqt_rows)):
        for row in rows:
            if (
                row.chain in chains
                and row.resnum == excluded.auth_seq_num
                and row.icode == excluded.ins_code
                and row.resname == excluded.comp_id
                and row.atom_name == excluded.source_atom_name
            ):
                found.append(
                    f"excluded source atom {excluded.label_asym_id}/"
                    f"{excluded.auth_asym_id}:{excluded.auth_seq_num}"
                    f"{excluded.ins_code} {excluded.comp_id}:{excluded.source_atom_name} "
                    f"appears in {kind} row {row.serial}"
                )
    return found


def _check_bijection(
    model: _ExpectedModel,
    pdb_rows: Sequence[PdbAtom],
    pdbqt_rows: Sequence[PdbqtAtom],
    mapping: Mapping[str, Any],
    injected: _Issues,
    *,
    mapping_usable: bool = True,
) -> tuple[_Issues, dict[str, Any]]:
    issues = _Issues.create()
    issues.merge(injected)
    pdb_index = _index_pdb_rows(pdb_rows)
    pdbqt_index = _index_pdbqt_rows(pdbqt_rows)
    mapping_by_source = _mapping_source_rows(mapping) if mapping_usable else {}
    mapped = 0

    for group in model.groups.values():
        group_key = (group.pdb_chain, group.auth_seq_num, group.ins_code)
        for source in group.source_heavy:
            matched_mapping: list[Mapping[str, Any]] = []
            mapping_ok = False
            if mapping_usable:
                key_string = str(source.source_row_index)
                matched_mapping = mapping_by_source.get(key_string, [])
                mapping_ok = len(matched_mapping) == 1
                if not matched_mapping:
                    issues.add(
                        "source_heavy_atom_unmapped",
                        f"source heavy atom {group_key} {group.comp_id}:"
                        f"{source.source_atom_name} (source_row_index "
                        f"{source.source_row_index}) has no mapping row",
                    )
                elif len(matched_mapping) > 1:
                    issues.add(
                        "source_heavy_atom_unmapped",
                        f"source heavy atom {group_key} {group.comp_id}:"
                        f"{source.source_atom_name} has {len(matched_mapping)} mapping rows",
                    )
                else:
                    row = matched_mapping[0]
                    checks = (
                        (row["source_atom_id"] == source.source_atom_id, "source_atom_id"),
                        (
                            row["source_atom_name"] == source.source_atom_name,
                            "source_atom_name",
                        ),
                        (
                            row["source_altloc_id"] == source.source_altloc_id,
                            "source_altloc_id",
                        ),
                        (row["residue_kind"] == group.residue_kind, "residue_kind"),
                        (
                            row["label_asym_id"] == source.label_asym_id,
                            "label_asym_id",
                        ),
                        (
                            row["entity_seq_id"] == source.entity_seq_id,
                            "entity_seq_id",
                        ),
                        (
                            row["auth_asym_id"] == source.auth_asym_id,
                            "auth_asym_id",
                        ),
                        (row["auth_seq_num"] == source.auth_seq_num, "auth_seq_num"),
                        (row["ins_code"] == source.ins_code, "ins_code"),
                        (row["comp_id"] == source.comp_id, "comp_id"),
                        (row["atom_name"] == source.output_atom_name, "atom_name"),
                        (
                            row["element"].upper() == source.element.upper(),
                            "element",
                        ),
                    )
                    if not all(ok for ok, _field in checks):
                        failed_fields = [field for ok, field in checks if not ok]
                        issues.add(
                            "source_heavy_atom_unmapped",
                            f"mapping row for source_row_index "
                            f"{source.source_row_index} disagrees with frozen source "
                            f"fields {failed_fields!r}",
                        )
                        mapping_ok = False
                    coord_problem = _source_coord_problem(row, source)
                    if coord_problem is not None:
                        issues.add(
                            "source_heavy_atom_unmapped",
                            f"source_row_index {source.source_row_index}: "
                            f"{coord_problem}",
                        )
                        mapping_ok = False

            logical_key = (
                group_key[0],
                group_key[1],
                group_key[2],
                group.comp_id,
                source.output_atom_name,
            )
            pdb_matches = pdb_index.get(logical_key, [])
            pdbqt_matches = pdbqt_index.get(logical_key, [])
            if len(pdb_matches) != 1:
                issues.add(
                    "source_heavy_atom_unmapped",
                    f"PDB has {len(pdb_matches)} row(s) for expected heavy atom "
                    f"{logical_key!r}; expected one",
                )
            elif pdb_matches[0].element.upper() != source.element.upper():
                issues.add(
                    "source_heavy_atom_unmapped",
                    f"PDB heavy atom {logical_key!r} has element "
                    f"{pdb_matches[0].element!r}, expected {source.element!r}",
                )
                mapping_ok = False
            if len(pdbqt_matches) != 1:
                issues.add(
                    "source_heavy_atom_unmapped",
                    f"PDBQT has {len(pdbqt_matches)} row(s) for expected heavy atom "
                    f"{logical_key!r}; expected one",
                )
            pdb_element_ok = (
                len(pdb_matches) == 1
                and pdb_matches[0].element.upper() == source.element.upper()
            )
            if len(pdb_matches) == 1 and len(pdbqt_matches) == 1 and pdb_element_ok:
                mapped += 1
            if (
                mapping_usable
                and len(pdb_matches) == 1
                and len(pdbqt_matches) == 1
                and mapping_ok
            ):
                row = matched_mapping[0]
                if not (
                    row["pdb_row_index"] == pdb_matches[0].serial
                    and row["pdb_serial"] == pdb_matches[0].serial
                    and row["pdbqt_row_index"] == pdbqt_matches[0].serial
                    and row["pdbqt_serial"] == pdbqt_matches[0].serial
                ):
                    issues.add(
                        "source_heavy_atom_unmapped",
                        f"mapping serials for source_row_index {source.source_row_index} "
                        "do not point to the independently matched PDB/PDBQT rows",
                    )

    if mapping_usable:
        for row in mapping["mappings"]:
            if row["role"] != "source_heavy_atom":
                continue
            if row["source_row_index"] not in model.source_by_index:
                issues.add(
                    "source_heavy_atom_unmapped",
                    f"mapping row source_row_index {row['source_row_index']} is not an "
                    "expected retained source heavy atom",
                )

    for kind, rows in (("PDB", pdb_rows), ("PDBQT", pdbqt_rows)):
        for row in rows:
            group = model.groups.get((row.chain, row.resnum, row.icode))
            if group is None:
                if kind == "PDB":
                    is_heavy = row.element.upper() not in {"H", "D"}
                else:
                    is_heavy = not _pdbqt_is_hydrogen_type(row.atom_type)
                if is_heavy and not any(
                    row.chain in {excluded.auth_asym_id, excluded.label_asym_id}
                    and row.resnum == excluded.auth_seq_num
                    and row.icode == excluded.ins_code
                    and row.resname == excluded.comp_id
                    and row.atom_name == excluded.source_atom_name
                    for excluded in model.excluded_heavy
                ):
                    issues.add(
                        "source_heavy_atom_unmapped",
                        f"{kind} row {row.serial} contains unexpected heavy atom "
                        f"{row.chain}:{row.resnum}{row.icode} "
                        f"{row.resname}:{row.atom_name} outside retained residues",
                    )
                continue
            expected_heavy_names = {atom.output_atom_name for atom in group.source_heavy}
            if row.resname != group.comp_id:
                continue
            if kind == "PDB":
                is_heavy = row.element.upper() not in {"H", "D"}
            else:
                is_heavy = not _pdbqt_is_hydrogen_type(row.atom_type)
            if not is_heavy or row.atom_name in expected_heavy_names:
                continue
            excluded_names = {
                atom.source_atom_name
                for atom in model.excluded_heavy
                if atom.label_asym_id == group.label_asym_id
                and atom.entity_seq_id == group.entity_seq_id
                and atom.comp_id == group.comp_id
            }
            if row.atom_name in excluded_names:
                issues.add(
                    "excluded_source_atom_present",
                    f"{kind} row {row.serial} contains excluded source atom "
                    f"{group.comp_id}:{row.atom_name}",
                )
            else:
                issues.add(
                    "source_heavy_atom_unmapped",
                    f"{kind} row {row.serial} contains unexpected heavy atom "
                    f"{row.chain}:{row.resnum}{row.icode} "
                    f"{row.resname}:{row.atom_name}",
                )

    for excluded in model.excluded_heavy:
        for difference in _excluded_atom_present(
            excluded, model=model, pdb_rows=pdb_rows, pdbqt_rows=pdbqt_rows
        ):
            issues.add("excluded_source_atom_present", difference)

    evidence = {
        "source_heavy_atoms": len(model.source_by_index),
        "mapped_source_heavy_atoms": mapped,
        "pdb_rows": len(pdb_rows),
        "pdbqt_rows": len(pdbqt_rows),
        "excluded_source_atoms": len(model.excluded_heavy),
    }
    return issues, evidence


def _row_matches_output(
    mapping_row: Mapping[str, Any],
    *,
    side: str,
    output_row: PdbAtom | PdbqtAtom,
    chain_by_label: Mapping[str, Mapping[str, Any]],
) -> list[str]:
    problems: list[str] = []
    index_field = "pdb_row_index" if side == "PDB" else "pdbqt_row_index"
    serial_field = "pdb_serial" if side == "PDB" else "pdbqt_serial"
    if mapping_row[index_field] != mapping_row[serial_field]:
        problems.append(
            f"{index_field} {mapping_row[index_field]} != {serial_field} "
            f"{mapping_row[serial_field]}"
        )
    if mapping_row[serial_field] != output_row.serial:
        problems.append(
            f"{serial_field} {mapping_row[serial_field]} != {side} serial "
            f"{output_row.serial}"
        )
    field_pairs = (
        ("atom_name", output_row.atom_name),
        ("comp_id", output_row.resname),
        ("auth_seq_num", output_row.resnum),
        ("ins_code", output_row.icode),
    )
    for mapping_field, output_value in field_pairs:
        if mapping_row[mapping_field] != output_value:
            problems.append(
                f"mapping {mapping_field} {mapping_row[mapping_field]!r} != {side} "
                f"{output_value!r}"
            )
    chain_entry = chain_by_label.get(mapping_row["label_asym_id"])
    if (
        chain_entry is None
        or chain_entry["output_chain"] != output_row.chain
        or chain_entry["auth_asym_id"] != mapping_row["auth_asym_id"]
    ):
        problems.append(
            f"mapping chain identity for label_asym_id "
            f"{mapping_row['label_asym_id']!r} does not resolve to {side} chain "
            f"{output_row.chain!r}"
        )
    return problems


def _check_index_closure(
    pdb_rows: Sequence[PdbAtom],
    pdbqt_rows: Sequence[PdbqtAtom],
    mapping: Mapping[str, Any],
    injected: _Issues,
) -> tuple[_Issues, dict[str, Any]]:
    issues = _Issues.create()
    issues.merge(injected)
    mappings = list(mapping["mappings"])
    n_pdb = len(pdb_rows)
    n_pdbqt = len(pdbqt_rows)
    if len(mappings) != n_pdb or len(mappings) != n_pdbqt:
        issues.add(
            "index_not_closed",
            f"mapping has {len(mappings)} row(s), PDB has {n_pdb}, PDBQT has {n_pdbqt}",
        )

    pdb_serials = [row["pdb_serial"] for row in mappings]
    pdbqt_serials = [row["pdbqt_serial"] for row in mappings]
    pdb_indices = [row["pdb_row_index"] for row in mappings]
    pdbqt_indices = [row["pdbqt_row_index"] for row in mappings]
    if sorted(pdb_serials) != list(range(1, n_pdb + 1)) or sorted(pdb_indices) != list(
        range(1, n_pdb + 1)
    ):
        issues.add(
            "index_not_closed",
            "mapping PDB serials/row indices are not a permutation of "
            f"1..{n_pdb}",
        )
    if sorted(pdbqt_serials) != list(range(1, n_pdbqt + 1)) or sorted(
        pdbqt_indices
    ) != list(range(1, n_pdbqt + 1)):
        issues.add(
            "index_not_closed",
            "mapping PDBQT serials/row indices are not a permutation of "
            f"1..{n_pdbqt}",
        )

    pdb_to_source = list(mapping["pdb_to_source"])
    pdbqt_to_source = list(mapping["pdbqt_to_source"])
    pdb_to_pdbqt = list(mapping["pdb_to_pdbqt"])
    if len(pdb_to_source) != n_pdb:
        issues.add(
            "index_not_closed",
            f"pdb_to_source has {len(pdb_to_source)} entries, expected {n_pdb}",
        )
    if len(pdbqt_to_source) != n_pdbqt:
        issues.add(
            "index_not_closed",
            f"pdbqt_to_source has {len(pdbqt_to_source)} entries, expected {n_pdbqt}",
        )
    if len(pdb_to_pdbqt) != n_pdb or sorted(pdb_to_pdbqt) != list(
        range(1, n_pdbqt + 1)
    ):
        issues.add(
            "index_not_closed",
            "pdb_to_pdbqt is not a permutation of "
            f"1..{n_pdbqt} with length {n_pdb}",
        )

    by_pdb_serial: dict[int, Mapping[str, Any]] = {}
    by_pdbqt_serial: dict[int, Mapping[str, Any]] = {}
    chain_by_label = {
        entry["label_asym_id"]: entry for entry in mapping["chain_map"]
    }
    for position, row in enumerate(mappings):
        pdb_serial = row["pdb_serial"]
        pdbqt_serial = row["pdbqt_serial"]
        if pdb_serial in by_pdb_serial:
            issues.add(
                "index_not_closed",
                f"duplicate mapping pdb_serial {pdb_serial}",
            )
        else:
            by_pdb_serial[pdb_serial] = row
        if pdbqt_serial in by_pdbqt_serial:
            issues.add(
                "index_not_closed",
                f"duplicate mapping pdbqt_serial {pdbqt_serial}",
            )
        else:
            by_pdbqt_serial[pdbqt_serial] = row

        if 1 <= row["pdb_row_index"] <= n_pdb:
            problems = _row_matches_output(
                row,
                side="PDB",
                output_row=pdb_rows[row["pdb_row_index"] - 1],
                chain_by_label=chain_by_label,
            )
            for problem in problems:
                issues.add(
                    "index_not_closed",
                    f"mapping row {position + 1} versus PDB row "
                    f"{row['pdb_row_index']}: {problem}",
                )
        else:
            issues.add(
                "index_not_closed",
                f"mapping row {position + 1} pdb_row_index "
                f"{row['pdb_row_index']} is outside 1..{n_pdb}",
            )
        if 1 <= row["pdbqt_row_index"] <= n_pdbqt:
            problems = _row_matches_output(
                row,
                side="PDBQT",
                output_row=pdbqt_rows[row["pdbqt_row_index"] - 1],
                chain_by_label=chain_by_label,
            )
            for problem in problems:
                issues.add(
                    "index_not_closed",
                    f"mapping row {position + 1} versus PDBQT row "
                    f"{row['pdbqt_row_index']}: {problem}",
                )
        else:
            issues.add(
                "index_not_closed",
                f"mapping row {position + 1} pdbqt_row_index "
                f"{row['pdbqt_row_index']} is outside 1..{n_pdbqt}",
            )

    source_to_pdb = mapping["source_to_pdb"]
    source_to_pdbqt = mapping["source_to_pdbqt"]
    source_heavy_rows = [row for row in mappings if row["role"] == "source_heavy_atom"]
    expected_forward_keys = {str(row["source_row_index"]) for row in source_heavy_rows}
    for field, values in (
        ("source_to_pdb", source_to_pdb),
        ("source_to_pdbqt", source_to_pdbqt),
    ):
        if set(values) != expected_forward_keys:
            issues.add(
                "index_not_closed",
                f"{field} keys do not equal the source_heavy_atom mapping rows",
            )

    for row in mappings:
        if row["role"] == "source_heavy_atom":
            key = str(row["source_row_index"])
            pdb_serial = row["pdb_serial"]
            pdbqt_serial = row["pdbqt_serial"]
            if source_to_pdb.get(key) != pdb_serial:
                issues.add(
                    "index_not_closed",
                    f"source_to_pdb[{key!r}]={source_to_pdb.get(key)!r} does not "
                    f"equal mapping pdb_serial {pdb_serial}",
                )
            if source_to_pdbqt.get(key) != pdbqt_serial:
                issues.add(
                    "index_not_closed",
                    f"source_to_pdbqt[{key!r}]={source_to_pdbqt.get(key)!r} does not "
                    f"equal mapping pdbqt_serial {pdbqt_serial}",
                )
            if 1 <= pdb_serial <= len(pdb_to_source):
                if pdb_to_source[pdb_serial - 1] != row["source_row_index"]:
                    issues.add(
                        "index_not_closed",
                        f"pdb_to_source[{pdb_serial - 1}]="
                        f"{pdb_to_source[pdb_serial - 1]!r} does not equal "
                        f"{row['source_row_index']}",
                    )
            else:
                issues.add(
                    "index_not_closed",
                    f"mapping pdb_serial {pdb_serial} is outside 1..{n_pdb}",
                )
            if 1 <= pdbqt_serial <= len(pdbqt_to_source):
                if pdbqt_to_source[pdbqt_serial - 1] != row["source_row_index"]:
                    issues.add(
                        "index_not_closed",
                        f"pdbqt_to_source[{pdbqt_serial - 1}]="
                        f"{pdbqt_to_source[pdbqt_serial - 1]!r} does not equal "
                        f"{row['source_row_index']}",
                    )
            else:
                issues.add(
                    "index_not_closed",
                    f"mapping pdbqt_serial {pdbqt_serial} is outside 1..{n_pdbqt}",
                )
        else:
            pdb_serial = row["pdb_serial"]
            pdbqt_serial = row["pdbqt_serial"]
            if 1 <= pdb_serial <= len(pdb_to_source) and pdb_to_source[pdb_serial - 1] is not None:
                issues.add(
                    "index_not_closed",
                    f"pdb_to_source[{pdb_serial - 1}] must be null for a "
                    "template_added_hydrogen",
                )
            if (
                1 <= pdbqt_serial <= len(pdbqt_to_source)
                and pdbqt_to_source[pdbqt_serial - 1] is not None
            ):
                issues.add(
                    "index_not_closed",
                    f"pdbqt_to_source[{pdbqt_serial - 1}] must be null for a "
                    "template_added_hydrogen",
                )

    for serial, row in by_pdb_serial.items():
        if 1 <= serial <= len(pdb_to_source):
            expected_reverse = (
                row["source_row_index"]
                if row["role"] == "source_heavy_atom"
                else None
            )
            if pdb_to_source[serial - 1] != expected_reverse:
                issues.add(
                    "index_not_closed",
                    f"pdb_to_source[{serial - 1}] is {pdb_to_source[serial - 1]!r}, "
                    f"expected {expected_reverse!r} from mapping row",
                )
        if 1 <= serial <= len(pdb_to_pdbqt) and pdb_to_pdbqt[serial - 1] != row["pdbqt_serial"]:
            issues.add(
                "index_not_closed",
                f"pdb_to_pdbqt[{serial - 1}]={pdb_to_pdbqt[serial - 1]!r} does not "
                f"equal mapping pdbqt_serial {row['pdbqt_serial']}",
            )

    evidence = {
        "forward_index_entries": len(source_to_pdb) + len(source_to_pdbqt),
        "reverse_index_entries": len(pdb_to_source) + len(pdbqt_to_source),
        "pdb_rows": n_pdb,
        "pdbqt_rows": n_pdbqt,
    }
    return issues, evidence


def _chain_map_bijective(chain_map: Sequence[Mapping[str, Any]]) -> tuple[bool, list[str]]:
    problems: list[str] = []
    seen_labels: set[str] = set()
    seen_outputs: set[str] = set()
    label_details: dict[str, tuple[str, str]] = {}
    for index, row in enumerate(chain_map):
        label = row["label_asym_id"]
        output = row["output_chain"]
        auth = row["auth_asym_id"]
        entity = row["entity_id"]
        if label in seen_labels:
            problems.append(
                f"chain_map[{index}] duplicates label_asym_id {label!r}"
            )
        seen_labels.add(label)
        if output in seen_outputs:
            problems.append(
                f"chain_map[{index}] duplicates output_chain {output!r}"
            )
        seen_outputs.add(output)
        previous = label_details.get(label)
        if previous is not None and previous != (auth, entity):
            problems.append(
                f"chain_map[{index}] maps label_asym_id {label!r} to multiple "
                "auth_asym_id/entity_id pairs"
            )
        label_details[label] = (auth, entity)
    return not problems, problems


def _check_residue_identity(
    model: _ExpectedModel,
    pdb_rows: Sequence[PdbAtom],
    pdbqt_rows: Sequence[PdbqtAtom],
    mapping: Mapping[str, Any],
    injected: _Issues,
    *,
    mapping_usable: bool = True,
) -> tuple[_Issues, dict[str, Any]]:
    issues = _Issues.create()
    issues.merge(injected)
    chain_map = list(mapping["chain_map"]) if mapping_usable else []
    bijective = True
    reverse_chain: dict[str, Mapping[str, Any]] = {}
    if mapping_usable:
        bijective, chain_problems = _chain_map_bijective(chain_map)
        for problem in chain_problems:
            issues.add("chain_map_not_bijective", problem)
        expected_chain = {
            tuple(sorted(entry.items())) for entry in model.chain_map
        }
        actual_chain = {tuple(sorted(entry.items())) for entry in chain_map}
        if expected_chain != actual_chain:
            code = (
                "chain_map_not_bijective"
                if not bijective
                else "residue_identity_mismatch"
            )
            issues.add(
                code,
                f"mapping chain_map {sorted(actual_chain)!r} differs from expected "
                f"{sorted(expected_chain)!r}",
            )
        for entry in chain_map:
            reverse_chain.setdefault(entry["output_chain"], entry)

    for group in model.groups.values():
        group_key = (group.pdb_chain, group.auth_seq_num, group.ins_code)
        pdb_count = sum(
            1
            for row in pdb_rows
            if (row.chain, row.resnum, row.icode) == group_key
            and row.resname == group.comp_id
        )
        pdbqt_count = sum(
            1
            for row in pdbqt_rows
            if (row.chain, row.resnum, row.icode) == group_key
            and row.resname == group.comp_id
        )
        if pdb_count == 0:
            issues.add(
                "residue_identity_mismatch",
                f"expected residue {group_key} {group.comp_id} is absent from PDB",
            )
        if pdbqt_count == 0:
            issues.add(
                "residue_identity_mismatch",
                f"expected residue {group_key} {group.comp_id} is absent from PDBQT",
            )

    expected_atom_names = {
        (group.pdb_chain, group.auth_seq_num, group.ins_code): {
            *(atom.output_atom_name for atom in group.source_heavy),
            *(atom.atom_name for atom in group.retained_h),
        }
        for group in model.groups.values()
    }
    for kind, rows in (("PDB", pdb_rows), ("PDBQT", pdbqt_rows)):
        for row in rows:
            key = (row.chain, row.resnum, row.icode)
            group = model.groups.get(key)
            if group is None:
                issues.add(
                    "residue_identity_mismatch",
                    f"{kind} row {row.serial} residue {key} {row.resname} does not "
                    "resolve to an expected retained residue group",
                )
                continue
            if row.resname != group.comp_id:
                issues.add(
                    "residue_identity_mismatch",
                    f"{kind} row {row.serial} resname {row.resname!r} does not match "
                    f"expected {group.comp_id!r} at {key}",
                )
            if mapping_usable:
                entry = reverse_chain.get(row.chain)
                if (
                    entry is None
                    or entry["label_asym_id"] != group.label_asym_id
                    or entry["auth_asym_id"] != group.auth_asym_id
                    or entry["entity_id"] != next(
                        item["entity_id"]
                        for item in model.chain_map
                        if item["label_asym_id"] == group.label_asym_id
                    )
                ):
                    issues.add(
                        "residue_identity_mismatch",
                        f"{kind} row {row.serial} chain {row.chain!r} is not consistent "
                        "with chain_map for expected label_asym_id "
                        f"{group.label_asym_id!r}",
                    )
            if row.atom_name not in expected_atom_names[key]:
                for other_key, names in expected_atom_names.items():
                    if other_key != key and row.atom_name in names:
                        issues.add(
                            "residue_identity_mismatch",
                            f"{kind} row {row.serial} atom {row.atom_name!r} at {key} "
                            f"matches an expected atom of another residue instance "
                            f"{other_key}",
                        )
                        break

    if mapping_usable:
        for row in mapping["mappings"]:
            if not 1 <= row["pdb_row_index"] <= len(pdb_rows):
                continue
            pdb_row = pdb_rows[row["pdb_row_index"] - 1]
            key = (pdb_row.chain, pdb_row.resnum, pdb_row.icode)
            group = model.groups.get(key)
            if group is None:
                issues.add(
                    "residue_identity_mismatch",
                    f"mapping row for PDB row {pdb_row.serial} points to an unexpected "
                    f"residue {key}",
                )
                continue
            expected_values = {
                "residue_kind": group.residue_kind,
                "label_asym_id": group.label_asym_id,
                "entity_seq_id": group.entity_seq_id,
                "auth_asym_id": group.auth_asym_id,
                "auth_seq_num": group.auth_seq_num,
                "ins_code": group.ins_code,
                "comp_id": group.comp_id,
            }
            for field, expected in expected_values.items():
                if row[field] != expected:
                    code = (
                        "chain_map_not_bijective"
                        if field in {"label_asym_id", "auth_asym_id"}
                        and not bijective
                        else "residue_identity_mismatch"
                    )
                    issues.add(
                        code,
                        f"mapping row for PDB row {pdb_row.serial} has {field} "
                        f"{row[field]!r}, expected {expected!r}",
                    )

    mapping_rows = len(mapping["mappings"]) if mapping_usable else 0
    evidence = {
        "chain_map_entries": len(chain_map),
        "compared_rows": max(len(pdb_rows), len(pdbqt_rows), mapping_rows),
        "mismatches_sampled": min(
            len({_clean_difference(item) for item in issues.differences}),
            _MAX_DIFFERENCES,
        ),
    }
    return issues, evidence


def _check_altloc(
    base: Mapping[str, Any],
    model: _ExpectedModel,
    pdb_rows: Sequence[PdbAtom],
    pdbqt_rows: Sequence[PdbqtAtom],
    mapping: Mapping[str, Any],
    pdb_text: str,
    pdbqt_text: str,
    injected: _Issues,
    *,
    mapping_usable: bool = True,
) -> tuple[_Issues, dict[str, Any]]:
    issues = _Issues.create()
    issues.merge(injected)
    decisions: dict[tuple[str, int], Mapping[str, Any]] = {}
    for row in base["alternate_conformer_decisions"]:
        locator = (row["label_asym_id"], row["entity_seq_id"])
        decisions[locator] = row
        if (
            row["selection"] != "selected"
            or row["selected_altloc"] not in row["altloc_ids"]
        ):
            issues.add(
                "altloc_mismatch",
                f"alternate-conformer decision for {locator} is unresolved or selects "
                f"{row['selected_altloc']!r} outside {row['altloc_ids']!r}",
            )

    mapping_by_source = _mapping_source_rows(mapping) if mapping_usable else {}
    for group in model.groups.values():
        decision = (
            decisions.get((group.label_asym_id, group.entity_seq_id))
            if group.residue_kind == "protein"
            else None
        )
        selected = decision["selected_altloc"] if decision is not None else ""
        for source in group.source_heavy:
            if decision is not None and decision["selection"] == "selected":
                if source.source_altloc_id not in ("", selected):
                    issues.add(
                        "altloc_mismatch",
                        f"source atom {source.source_atom_name!r} at {group.pdb_chain}:"
                        f"{group.auth_seq_num} has altloc {source.source_altloc_id!r}; "
                        f"decided selection is {selected!r}",
                    )
                expected_alt = source.source_altloc_id
            else:
                if source.source_altloc_id != "":
                    issues.add(
                        "altloc_mismatch",
                        f"source atom {source.source_atom_name!r} at {group.pdb_chain}:"
                        f"{group.auth_seq_num} has unresolved altloc "
                        f"{source.source_altloc_id!r}",
                    )
                expected_alt = ""
            if mapping_usable:
                rows = mapping_by_source.get(str(source.source_row_index), [])
                if len(rows) == 1:
                    mapping_row = rows[0]
                    if mapping_row["source_altloc_id"] != expected_alt:
                        issues.add(
                            "altloc_mismatch",
                            f"mapping source_altloc_id "
                            f"{mapping_row['source_altloc_id']!r} for "
                            f"source_row_index {source.source_row_index} != "
                            f"{expected_alt!r}",
                        )
                    if (
                        mapping_row["pdb_altloc_id"] != ""
                        or mapping_row["pdbqt_altloc_id"] != ""
                    ):
                        issues.add(
                            "altloc_mismatch",
                            f"mapping row for source_row_index "
                            f"{source.source_row_index} has a nonblank output altloc id",
                        )

    nonblank_output_altlocs = 0
    for line in pdb_text.splitlines():
        if line.startswith("ATOM  ") and len(line) > 16 and line[16] != " ":
            nonblank_output_altlocs += 1
    for line in pdbqt_text.splitlines():
        if line.startswith("ATOM  ") and len(line) > 16 and line[16] != " ":
            nonblank_output_altlocs += 1
    if mapping_usable:
        nonblank_output_altlocs += sum(
            1
            for row in mapping["mappings"]
            if row["pdb_altloc_id"] != "" or row["pdbqt_altloc_id"] != ""
        )
    if nonblank_output_altlocs:
        issues.add(
            "altloc_mismatch",
            f"{nonblank_output_altlocs} output/mapping row(s) have a nonblank altloc",
        )

    mapping_rows = len(mapping["mappings"]) if mapping_usable else 0
    evidence = {
        "compared_rows": max(len(pdb_rows), len(pdbqt_rows), mapping_rows),
        "nonblank_output_altlocs": nonblank_output_altlocs,
    }
    return issues, evidence


def _group_output_rows(
    model: _ExpectedModel,
    pdb_rows: Sequence[PdbAtom],
    pdbqt_rows: Sequence[PdbqtAtom],
) -> tuple[
    dict[tuple[str, int, str], list[PdbAtom]],
    dict[tuple[str, int, str], list[PdbqtAtom]],
]:
    pdb_grouped: dict[tuple[str, int, str], list[PdbAtom]] = defaultdict(list)
    pdbqt_grouped: dict[tuple[str, int, str], list[PdbqtAtom]] = defaultdict(list)
    for row in pdb_rows:
        key = (row.chain, row.resnum, row.icode)
        if key in model.groups:
            pdb_grouped[key].append(row)
    for row in pdbqt_rows:
        key = (row.chain, row.resnum, row.icode)
        if key in model.groups:
            pdbqt_grouped[key].append(row)
    return pdb_grouped, pdbqt_grouped


def _hydrogen_mapping_coord_matches(
    mapping_row: Mapping[str, Any], pdb_row: PdbAtom
) -> bool:
    coord = mapping_row["source_coord"]
    values = (coord["x"], coord["y"], coord["z"])
    if any(
        isinstance(value, bool)
        or not isinstance(value, (int, float))
        or not math.isfinite(float(value))
        for value in values
    ):
        return False
    return all(
        abs(float(value) - expected) <= 1e-9
        for value, expected in zip(values, (pdb_row.x, pdb_row.y, pdb_row.z), strict=True)
    )


def _check_hydrogens(
    model: _ExpectedModel,
    pdb_rows: Sequence[PdbAtom],
    pdbqt_rows: Sequence[PdbqtAtom],
    mapping: Mapping[str, Any],
    injected: _Issues,
    *,
    mapping_usable: bool = True,
) -> tuple[_Issues, dict[str, Any]]:
    issues = _Issues.create()
    issues.merge(injected)
    if mapping_usable:
        mapping_grouped, unknown_mapping = _mapping_rows_by_group(mapping, model)
    else:
        mapping_grouped, unknown_mapping = {}, []
    pdb_grouped, pdbqt_grouped = _group_output_rows(model, pdb_rows, pdbqt_rows)
    pdb_index = _index_pdb_rows(pdb_rows)
    pdbqt_index = _index_pdbqt_rows(pdbqt_rows)
    owners_resolved = 0
    retained_present_both = 0
    merged_absent = 0

    if mapping_usable:
        for row in unknown_mapping:
            if row["role"] == "template_added_hydrogen":
                issues.add(
                    "hydrogen_owner_unresolved",
                    "mapping template_added_hydrogen row does not resolve to an expected "
                    "residue group",
                )

    for group_key, group in model.groups.items():
        group_rows = mapping_grouped.get(group_key, [])
        retained_by_name = {row.atom_name: row for row in group.retained_h}
        source_by_name = {row.output_atom_name: row for row in group.source_heavy}

        for hydrogen in group.retained_h:
            logical_key = (*group_key, group.comp_id, hydrogen.atom_name)
            pdb_matches = pdb_index.get(logical_key, [])
            pdbqt_matches = pdbqt_index.get(logical_key, [])
            if len(pdb_matches) != 1 or len(pdbqt_matches) != 1:
                issues.add(
                    "hydrogen_owner_unresolved",
                    f"template-added hydrogen {logical_key!r} has {len(pdb_matches)} "
                    f"PDB row(s) and {len(pdbqt_matches)} PDBQT row(s); expected one each",
                )
            else:
                retained_present_both += 1
                if pdb_matches[0].element.upper() not in {"H", "D"}:
                    issues.add(
                        "hydrogen_owner_unresolved",
                        f"PDB hydrogen {logical_key!r} has element "
                        f"{pdb_matches[0].element!r}",
                    )
                if pdbqt_matches[0].atom_type != hydrogen.ad4_type:
                    issues.add(
                        "hydrogen_owner_unresolved",
                        f"PDBQT hydrogen {logical_key!r} has atom type "
                        f"{pdbqt_matches[0].atom_type!r}, expected {hydrogen.ad4_type!r}",
                    )

            owner_index = hydrogen.owner_source_row_index
            parent_source = source_by_name.get(hydrogen.parent_atom_name)
            parent_pdb = pdb_index.get(
                (*group_key, group.comp_id, hydrogen.parent_atom_name), []
            )
            parent_pdbqt = pdbqt_index.get(
                (*group_key, group.comp_id, hydrogen.parent_atom_name), []
            )
            model_owner_ok = (
                owner_index is not None
                and parent_source is not None
                and parent_source.source_row_index == owner_index
                and len(parent_pdb) == 1
                and len(parent_pdbqt) == 1
                and len(pdb_matches) == 1
                and len(pdbqt_matches) == 1
            )
            if not model_owner_ok:
                issues.add(
                    "hydrogen_owner_unresolved",
                    f"hydrogen {hydrogen.atom_name!r} in {group_key} has an unresolved "
                    "frozen-source parent or output parent rows",
                )

            if mapping_usable:
                mapping_matches = [
                    row for row in group_rows if row["atom_name"] == hydrogen.atom_name
                ]
                if len(mapping_matches) != 1:
                    issues.add(
                        "hydrogen_owner_unresolved",
                        f"mapping has {len(mapping_matches)} row(s) for hydrogen "
                        f"{hydrogen.atom_name!r} in {group_key}; expected one",
                    )
                else:
                    mapping_row = mapping_matches[0]
                    owner_ok = model_owner_ok and (
                        mapping_row["role"] == "template_added_hydrogen"
                        and mapping_row["source_row_index"] == owner_index
                        and mapping_row["owner_source_row_index"] == owner_index
                        and mapping_row["owner_pdb_serial"] == parent_pdb[0].serial
                        and mapping_row["owner_pdbqt_serial"] == parent_pdbqt[0].serial
                        and mapping_row["meeko_key"] == group.meeko_key
                        and mapping_row["template_id"] == group.template_id
                        and mapping_row["pdbqt_atom_type"] == hydrogen.ad4_type
                        and mapping_row["source_atom_name"] == hydrogen.atom_name
                        and mapping_row["source_atom_id"] is None
                        and mapping_row["source_altloc_id"] == ""
                        and mapping_row["element"].upper()
                        == group.expected_elements.get(hydrogen.atom_name, "H").upper()
                        and _hydrogen_mapping_coord_matches(
                            mapping_row, pdb_matches[0]
                        )
                        and mapping_row["pdb_serial"] == pdb_matches[0].serial
                        and mapping_row["pdbqt_serial"] == pdbqt_matches[0].serial
                    )
                    if owner_ok:
                        owners_resolved += 1
                    else:
                        issues.add(
                            "hydrogen_owner_unresolved",
                            f"hydrogen {hydrogen.atom_name!r} in {group_key} has "
                            "unresolved mapping owner serials or source row",
                        )
            elif model_owner_ok:
                owners_resolved += 1

        for hydrogen in group.merged_h:
            logical_key = (*group_key, group.comp_id, hydrogen.atom_name)
            present_pdb = bool(pdb_index.get(logical_key))
            present_pdbqt = bool(pdbqt_index.get(logical_key))
            if present_pdb or present_pdbqt:
                issues.add(
                    "hydrogen_owner_unresolved",
                    f"merged hydrogen {logical_key!r} appears in output "
                    f"(PDB={present_pdb}, PDBQT={present_pdbqt})",
                )
            else:
                merged_absent += 1

        for row in pdb_grouped.get(group_key, []):
            if (
                row.element.upper() in {"H", "D"}
                and row.atom_name not in retained_by_name
                and row.resname == group.comp_id
            ):
                issues.add(
                    "hydrogen_owner_unresolved",
                    f"PDB row {row.serial} contains unexpected hydrogen "
                    f"{row.atom_name!r} in {group_key}",
                )
        for row in pdbqt_grouped.get(group_key, []):
            if (
                _pdbqt_is_hydrogen_type(row.atom_type)
                and row.atom_name not in retained_by_name
                and row.resname == group.comp_id
            ):
                issues.add(
                    "hydrogen_owner_unresolved",
                    f"PDBQT row {row.serial} contains unexpected hydrogen "
                    f"{row.atom_name!r} in {group_key}",
                )

    for row in pdb_rows:
        if (
            (row.chain, row.resnum, row.icode) not in model.groups
            and row.element.upper() in {"H", "D"}
        ):
            issues.add(
                "hydrogen_owner_unresolved",
                f"PDB row {row.serial} contains hydrogen in a non-retained residue",
            )
    for row in pdbqt_rows:
        if (
            (row.chain, row.resnum, row.icode) not in model.groups
            and _pdbqt_is_hydrogen_type(row.atom_type)
        ):
            issues.add(
                "hydrogen_owner_unresolved",
                f"PDBQT row {row.serial} contains hydrogen in a non-retained residue",
            )

    if mapping_usable:
        expected_merged = Counter(
            (
                hydrogen.owner_source_row_index,
                group.meeko_key,
                hydrogen.atom_name,
                hydrogen.ad4_type,
            )
            for group in model.groups.values()
            for hydrogen in group.merged_h
        )
        actual_merged = Counter(
            (
                entry["owner_source_row_index"],
                entry["meeko_key"],
                entry["template_atom_name"],
                entry["pdbqt_atom_type"],
            )
            for entry in mapping["hydrogen_accounting"]["merged_hydrogens"]
        )
        if actual_merged != expected_merged:
            issues.add(
                "hydrogen_owner_unresolved",
                "mapping hydrogen_accounting.merged_hydrogens does not equal the "
                "template-derived merged hydrogen multiset",
            )
            if len(mapping["hydrogen_accounting"]["merged_hydrogens"]) != sum(
                expected_merged.values()
            ):
                issues.add(
                    "atom_count_mismatch",
                    "mapping hydrogen_accounting.merged_hydrogens has "
                    f"{len(mapping['hydrogen_accounting']['merged_hydrogens'])} entries, "
                    f"expected {sum(expected_merged.values())}",
                )

        counts = mapping["atom_counts"]
        if counts["template_added_hydrogens_in_output"] != retained_present_both:
            issues.add(
                "atom_count_mismatch",
                "mapping atom_counts.template_added_hydrogens_in_output is "
                f"{counts['template_added_hydrogens_in_output']}, observed "
                f"{retained_present_both}",
            )
        if counts["merged_hydrogens_not_in_output"] != merged_absent:
            issues.add(
                "atom_count_mismatch",
                "mapping atom_counts.merged_hydrogens_not_in_output is "
                f"{counts['merged_hydrogens_not_in_output']}, observed {merged_absent}",
            )

    evidence = {
        "template_added_hydrogens_in_output": retained_present_both,
        "merged_hydrogens_not_in_output": merged_absent,
        "owners_resolved": owners_resolved,
    }
    return issues, evidence


def _check_template_identity(
    model: _ExpectedModel,
    pdb_rows: Sequence[PdbAtom],
    pdbqt_rows: Sequence[PdbqtAtom],
    mapping: Mapping[str, Any],
    injected: _Issues,
    *,
    mapping_usable: bool = True,
) -> tuple[_Issues, dict[str, Any]]:
    issues = _Issues.create()
    issues.merge(injected)
    if mapping_usable:
        mapping_grouped, unknown_mapping = _mapping_rows_by_group(mapping, model)
    else:
        mapping_grouped, unknown_mapping = {}, []
    pdb_grouped, pdbqt_grouped = _group_output_rows(model, pdb_rows, pdbqt_rows)
    pdb_index = _index_pdb_rows(pdb_rows)
    pdbqt_index = _index_pdbqt_rows(pdbqt_rows)

    if mapping_usable and unknown_mapping:
        issues.add(
            "template_identity_mismatch",
            "mapping row does not resolve to an expected template residue",
        )

    for group_key, group in model.groups.items():
        for problem in group.template_problems:
            issues.add("template_identity_mismatch", problem)
        expected_names = [
            *(atom.output_atom_name for atom in group.source_heavy),
            *(atom.atom_name for atom in group.retained_h),
        ]
        expected_counter = Counter(expected_names)
        if mapping_usable:
            expected_roles = {
                **{
                    atom.output_atom_name: "source_heavy_atom"
                    for atom in group.source_heavy
                },
                **{
                    atom.atom_name: "template_added_hydrogen"
                    for atom in group.retained_h
                },
            }
            group_rows = mapping_grouped.get(group_key, [])
            if len(group_rows) != len(expected_names):
                issues.add(
                    "template_identity_mismatch",
                    f"mapping has {len(group_rows)} row(s) for {group_key}, expected "
                    f"{len(expected_names)}",
                )
            for row in group_rows:
                if row["meeko_key"] != group.meeko_key:
                    issues.add(
                        "template_identity_mismatch",
                        f"mapping {group_key} meeko_key {row['meeko_key']!r} != "
                        f"{group.meeko_key!r}",
                    )
                if row["template_id"] != group.template_id:
                    issues.add(
                        "template_identity_mismatch",
                        f"mapping {group_key} template_id {row['template_id']!r} != "
                        f"{group.template_id!r}",
                    )
                if row["comp_id"] != group.comp_id:
                    issues.add(
                        "template_identity_mismatch",
                        f"mapping {group_key} comp_id {row['comp_id']!r} != "
                        f"{group.comp_id!r}",
                    )
                expected_type = group.expected_types.get(row["atom_name"])
                if expected_type is None or row["pdbqt_atom_type"] != expected_type:
                    issues.add(
                        "template_identity_mismatch",
                        f"mapping {group_key} atom {row['atom_name']!r} "
                        f"pdbqt_atom_type {row['pdbqt_atom_type']!r} != expected "
                        f"{expected_type!r}",
                    )
                expected_role = expected_roles.get(row["atom_name"])
                if expected_role is not None and row["role"] != expected_role:
                    issues.add(
                        "template_identity_mismatch",
                        f"mapping {group_key} atom {row['atom_name']!r} role "
                        f"{row['role']!r} != {expected_role!r}",
                    )

        pdb_counter = Counter(
            row.atom_name
            for row in pdb_grouped.get(group_key, [])
            if row.resname == group.comp_id
        )
        pdbqt_counter = Counter(
            row.atom_name
            for row in pdbqt_grouped.get(group_key, [])
            if row.resname == group.comp_id
        )
        if pdb_counter != expected_counter:
            issues.add(
                "template_identity_mismatch",
                f"PDB atom multiset for {group_key} {group.comp_id} is "
                f"{dict(sorted(pdb_counter.items()))!r}, expected "
                f"{dict(sorted(expected_counter.items()))!r}",
            )
        if pdbqt_counter != expected_counter:
            issues.add(
                "template_identity_mismatch",
                f"PDBQT atom multiset for {group_key} {group.comp_id} is "
                f"{dict(sorted(pdbqt_counter.items()))!r}, expected "
                f"{dict(sorted(expected_counter.items()))!r}",
            )

        for atom_name in sorted(expected_counter):
            logical_key = (*group_key, group.comp_id, atom_name)
            pdb_matches = pdb_index.get(logical_key, [])
            pdbqt_matches = pdbqt_index.get(logical_key, [])
            expected_element = group.expected_elements.get(atom_name)
            if (
                len(pdb_matches) == 1
                and expected_element is not None
                and pdb_matches[0].element.upper() != expected_element.upper()
            ):
                issues.add(
                    "template_identity_mismatch",
                    f"PDB atom {logical_key!r} has element "
                    f"{pdb_matches[0].element!r}, expected {expected_element!r}",
                )
            expected_type = group.expected_types.get(atom_name)
            if (
                len(pdbqt_matches) == 1
                and expected_type is not None
                and pdbqt_matches[0].atom_type != expected_type
            ):
                issues.add(
                    "template_identity_mismatch",
                    f"PDBQT atom {logical_key!r} has atom type "
                    f"{pdbqt_matches[0].atom_type!r}, expected {expected_type!r}",
                )

    evidence = {
        "compared_residues": len(model.groups),
        "residues_with_template": len(model.groups),
    }
    return issues, evidence


def _check_atom_counts(
    model: _ExpectedModel,
    pdb_rows: Sequence[PdbAtom],
    pdbqt_rows: Sequence[PdbqtAtom],
    mapping: Mapping[str, Any],
    injected: _Issues,
    *,
    mapping_usable: bool = True,
) -> tuple[_Issues, dict[str, Any]]:
    issues = _Issues.create()
    issues.merge(injected)
    source_heavy = len(model.source_by_index)
    expected_retained_h = sum(len(group.retained_h) for group in model.groups.values())
    expected_total = source_heavy + expected_retained_h
    if len(pdb_rows) != expected_total:
        issues.add(
            "atom_count_mismatch",
            f"PDB has {len(pdb_rows)} rows, expected {expected_total} "
            f"({source_heavy} source heavy + {expected_retained_h} retained template H)",
        )
    if len(pdbqt_rows) != expected_total:
        issues.add(
            "atom_count_mismatch",
            f"PDBQT has {len(pdbqt_rows)} rows, expected {expected_total} "
            f"({source_heavy} source heavy + {expected_retained_h} retained template H)",
        )

    if mapping_usable:
        expected_merged_h = sum(
            len(group.merged_h) for group in model.groups.values()
        )
        counts = mapping["atom_counts"]
        expected_counts = {
            "source_heavy_atoms": source_heavy,
            "excluded_source_atoms": len(model.excluded_heavy),
            "pdb_rows": len(pdb_rows),
            "pdbqt_rows": len(pdbqt_rows),
            "template_added_hydrogens_in_output": expected_retained_h,
            "merged_hydrogens_not_in_output": expected_merged_h,
        }
        for field, expected in expected_counts.items():
            if counts[field] != expected:
                issues.add(
                    "atom_count_mismatch",
                    f"mapping atom_counts.{field} is {counts[field]}, expected "
                    f"{expected}",
                )
        mapped_source_rows = sum(
            1 for row in mapping["mappings"] if row["role"] == "source_heavy_atom"
        )
        template_h_rows = sum(
            1
            for row in mapping["mappings"]
            if row["role"] == "template_added_hydrogen"
        )
        if counts["mapped_source_heavy_atoms"] != mapped_source_rows:
            issues.add(
                "atom_count_mismatch",
                "mapping atom_counts.mapped_source_heavy_atoms is "
                f"{counts['mapped_source_heavy_atoms']}, mapping rows give "
                f"{mapped_source_rows}",
            )
        if mapped_source_rows != source_heavy:
            issues.add(
                "atom_count_mismatch",
                f"mapping has {mapped_source_rows} source_heavy_atom rows, expected "
                f"{source_heavy}",
            )
        if counts["template_added_hydrogens_in_output"] != template_h_rows:
            issues.add(
                "atom_count_mismatch",
                "mapping atom_counts.template_added_hydrogens_in_output is "
                f"{counts['template_added_hydrogens_in_output']}, mapping rows give "
                f"{template_h_rows}",
            )
        if len(mapping["mappings"]) != len(pdb_rows) or len(
            mapping["mappings"]
        ) != len(pdbqt_rows):
            issues.add(
                "atom_count_mismatch",
                f"mapping has {len(mapping['mappings'])} rows, PDB has "
                f"{len(pdb_rows)}, PDBQT has {len(pdbqt_rows)}",
            )
        if len(mapping["mappings"]) != expected_total:
            issues.add(
                "atom_count_mismatch",
                f"mapping has {len(mapping['mappings'])} rows, expected "
                f"{expected_total}",
            )

    evidence = {
        "source_heavy_atoms": source_heavy,
        "pdb_rows": len(pdb_rows),
        "pdbqt_rows": len(pdbqt_rows),
        "template_added_hydrogens_in_output": expected_retained_h,
    }
    return issues, evidence


def _check_coordinates(
    model: _ExpectedModel,
    pdb_rows: Sequence[PdbAtom],
    pdbqt_rows: Sequence[PdbqtAtom],
    mapping: Mapping[str, Any],
    *,
    source_tolerance: float,
    output_tolerance: float,
    declared_source_tolerance: Any,
    declared_output_tolerance: Any,
    injected: _Issues,
    mapping_usable: bool = True,
) -> tuple[dict[str, Any], dict[str, Any]]:
    issues = _Issues.create()
    issues.merge(injected)
    pdb_index = _index_pdb_rows(pdb_rows)
    pdbqt_index = _index_pdbqt_rows(pdbqt_rows)
    mapping_by_source = _mapping_source_rows(mapping) if mapping_usable else {}
    source_to_pdb_distances: list[float] = []
    source_to_pdbqt_distances: list[float] = []
    pdb_to_pdbqt_distances: list[float] = []

    for group in model.groups.values():
        group_key = (group.pdb_chain, group.auth_seq_num, group.ins_code)
        for source in group.source_heavy:
            logical_key = (*group_key, group.comp_id, source.output_atom_name)
            pdb_matches = pdb_index.get(logical_key, [])
            pdbqt_matches = pdbqt_index.get(logical_key, [])
            if len(pdb_matches) == 1:
                row = pdb_matches[0]
                distance = _euclidean_distance(source.coords, (row.x, row.y, row.z))
                source_to_pdb_distances.append(distance)
                if distance > source_tolerance:
                    issues.add(
                        "coordinate_mismatch_source_to_pdb",
                        f"source-to-PDB {logical_key!r} distance {distance!r} > "
                        f"tolerance {source_tolerance!r}",
                    )
            if len(pdbqt_matches) == 1:
                row = pdbqt_matches[0]
                distance = _euclidean_distance(source.coords, (row.x, row.y, row.z))
                source_to_pdbqt_distances.append(distance)
                if distance > source_tolerance:
                    issues.add(
                        "coordinate_mismatch_source_to_pdbqt",
                        f"source-to-PDBQT {logical_key!r} distance {distance!r} > "
                        f"tolerance {source_tolerance!r}",
                    )

            if mapping_usable:
                mapping_rows = mapping_by_source.get(str(source.source_row_index), [])
                if len(mapping_rows) == 1:
                    mapping_row = mapping_rows[0]
                    if (
                        len(pdb_matches) == 1
                        and mapping_row["pdb_serial"] != pdb_matches[0].serial
                    ):
                        issues.add(
                            "mapping_record_invalid",
                            f"mapping pdb_serial for source_row_index "
                            f"{source.source_row_index} is {mapping_row['pdb_serial']}, "
                            f"independent PDB match is serial {pdb_matches[0].serial}",
                        )
                    if (
                        len(pdbqt_matches) == 1
                        and mapping_row["pdbqt_serial"] != pdbqt_matches[0].serial
                    ):
                        issues.add(
                            "mapping_record_invalid",
                            f"mapping pdbqt_serial for source_row_index "
                            f"{source.source_row_index} is "
                            f"{mapping_row['pdbqt_serial']}, independent PDBQT match "
                            f"is serial {pdbqt_matches[0].serial}",
                        )
                    coord_problem = _source_coord_problem(mapping_row, source)
                    if coord_problem is not None:
                        issues.add(
                            "mapping_record_invalid",
                            f"source_row_index {source.source_row_index}: "
                            f"{coord_problem}",
                        )

    pdb_unique: dict[tuple[str, int, str, str, str], PdbAtom] = {}
    pdb_counts: Counter[tuple[str, int, str, str, str]] = Counter()
    for row in pdb_rows:
        key = (row.chain, row.resnum, row.icode, row.resname, row.atom_name)
        pdb_counts[key] += 1
        pdb_unique[key] = row
    pdbqt_unique: dict[tuple[str, int, str, str, str], PdbqtAtom] = {}
    pdbqt_counts: Counter[tuple[str, int, str, str, str]] = Counter()
    for row in pdbqt_rows:
        key = (row.chain, row.resnum, row.icode, row.resname, row.atom_name)
        pdbqt_counts[key] += 1
        pdbqt_unique[key] = row
    for key in sorted(set(pdb_unique) & set(pdbqt_unique)):
        if pdb_counts[key] != 1 or pdbqt_counts[key] != 1:
            continue
        pdb_row = pdb_unique[key]
        pdbqt_row = pdbqt_unique[key]
        distance = _euclidean_distance(
            (pdb_row.x, pdb_row.y, pdb_row.z),
            (pdbqt_row.x, pdbqt_row.y, pdbqt_row.z),
        )
        pdb_to_pdbqt_distances.append(distance)
        if distance > output_tolerance:
            issues.add(
                "coordinate_mismatch_pdb_to_pdbqt",
                f"PDB-to-PDBQT {key!r} distance {distance!r} > tolerance "
                f"{output_tolerance!r}",
            )

    max_source_pdb = (
        max(source_to_pdb_distances) if source_to_pdb_distances else None
    )
    max_source_pdbqt = (
        max(source_to_pdbqt_distances) if source_to_pdbqt_distances else None
    )
    max_pdb_pdbqt = (
        max(pdb_to_pdbqt_distances) if pdb_to_pdbqt_distances else None
    )
    compared_atoms = min(
        len(source_to_pdb_distances), len(source_to_pdbqt_distances)
    )
    maxima = (max_source_pdb, max_source_pdbqt, max_pdb_pdbqt)
    shown, total = _capped_differences(issues.differences)

    if issues.codes or issues.differences:
        if not any(value is not None for value in maxima):
            codes = _ordered_codes(issues.codes) or ["mapping_failed"]
            coordinates = _blank_coordinates(
                codes, declared_source_tolerance, declared_output_tolerance
            )
            coordinate_check = _coordinate_check(
                coordinates, 0, 0, 0, difference_count=0
            )
            return coordinates, coordinate_check
        coordinates = {
            "verdict": "failed",
            "reason_codes": _ordered_codes(issues.codes) or ["mapping_failed"],
            "differences": shown,
            "compared_atoms": compared_atoms,
            "max_source_to_pdb_angstrom": max_source_pdb,
            "max_source_to_pdbqt_angstrom": max_source_pdbqt,
            "max_pdb_to_pdbqt_angstrom": max_pdb_pdbqt,
            "declared_source_tolerance_angstrom": declared_source_tolerance,
            "declared_output_tolerance_angstrom": declared_output_tolerance,
        }
        coordinate_check = _coordinate_check(
            coordinates,
            len(source_to_pdb_distances),
            len(source_to_pdbqt_distances),
            len(pdb_to_pdbqt_distances),
            difference_count=total,
        )
        return coordinates, coordinate_check

    if (
        compared_atoms < 1
        or any(value is None for value in maxima)
        or len(source_to_pdb_distances) == 0
        or len(source_to_pdbqt_distances) == 0
        or len(pdb_to_pdbqt_distances) == 0
    ):
        coordinates = _blank_coordinates(
            ["source_heavy_atom_unmapped"],
            declared_source_tolerance,
            declared_output_tolerance,
        )
        coordinate_check = _coordinate_check(coordinates, 0, 0, 0)
        return coordinates, coordinate_check

    coordinates = {
        "verdict": "passed",
        "reason_codes": [],
        "differences": [],
        "compared_atoms": compared_atoms,
        "max_source_to_pdb_angstrom": max_source_pdb,
        "max_source_to_pdbqt_angstrom": max_source_pdbqt,
        "max_pdb_to_pdbqt_angstrom": max_pdb_pdbqt,
        "declared_source_tolerance_angstrom": declared_source_tolerance,
        "declared_output_tolerance_angstrom": declared_output_tolerance,
    }
    coordinate_check = _coordinate_check(
        coordinates,
        len(source_to_pdb_distances),
        len(source_to_pdbqt_distances),
        len(pdb_to_pdbqt_distances),
    )
    return coordinates, coordinate_check


_BASE_NOTES = (
    "offline structural cross-check only; passed is not binding evidence or G11 approval",
    "PDBQT partial charges are not independently recomputed by M3.4.6; a pure "
    "PDBQT partial-charge edit is outside these checks",
)


def _all_not_evaluable_checks(
    reason_codes: Sequence[str],
) -> dict[str, dict[str, Any]]:
    return {
        name: _not_evaluable_check(name, reason_codes)
        for name in CROSS_CHECK_NAMES
    }


def _not_evaluable_record(
    *,
    receptor_id: str,
    assembly_id: str,
    protocol_id: str,
    source: Mapping[str, Any],
    template_reference: Mapping[str, Any],
    outputs: Mapping[str, Any],
    mapping_sha256: str,
    record_tolerances: Mapping[str, Any],
    reason_codes: Sequence[str],
    notes: Sequence[str],
) -> ReceptorCrossCheck:
    checks = _all_not_evaluable_checks(reason_codes)
    coordinates = _blank_coordinates(
        reason_codes,
        record_tolerances["source_coordinate_angstrom"],
        record_tolerances["output_coordinate_angstrom"],
    )
    coordinate_check = _coordinate_check(coordinates, 0, 0, 0)
    checks["coordinate_comparison"] = coordinate_check
    return _validate_record_and_finish(
        receptor_id=receptor_id,
        assembly_id=assembly_id,
        protocol_id=protocol_id,
        source=source,
        template_reference=template_reference,
        outputs=outputs,
        mapping_sha256=mapping_sha256,
        tolerances=record_tolerances,
        coordinates=coordinates,
        checks=checks,
        notes=notes,
    )


def _template_bundle_failure_record(
    *,
    receptor_id: str,
    assembly_id: str,
    protocol_id: str,
    source: Mapping[str, Any],
    template_reference: Mapping[str, Any],
    outputs: Mapping[str, Any],
    mapping_sha256: str,
    record_tolerances: Mapping[str, Any],
    message: str,
) -> ReceptorCrossCheck:
    checks = _all_not_evaluable_checks(["mapping_failed"])
    template_issues = _Issues.create()
    template_issues.add("template_identity_mismatch", message)
    checks["template_identity"] = _evaluated_check(
        "template_identity",
        template_issues,
        {"compared_residues": 0, "residues_with_template": 0},
    )
    coordinates = _blank_coordinates(
        ["mapping_failed"],
        record_tolerances["source_coordinate_angstrom"],
        record_tolerances["output_coordinate_angstrom"],
    )
    checks["coordinate_comparison"] = _coordinate_check(coordinates, 0, 0, 0)
    return _validate_record_and_finish(
        receptor_id=receptor_id,
        assembly_id=assembly_id,
        protocol_id=protocol_id,
        source=source,
        template_reference=template_reference,
        outputs=outputs,
        mapping_sha256=mapping_sha256,
        tolerances=record_tolerances,
        coordinates=coordinates,
        checks=checks,
        notes=[
            *_BASE_NOTES,
            "template bundle could not be loaded; template_identity failed with "
            "template_identity_mismatch and remaining comparisons are not evaluable",
        ],
    )


def _metadata_injections(metadata: _Issues) -> dict[str, _Issues]:
    targets = (*CROSS_CHECK_NAMES, "coordinates")
    injected = {name: _Issues.create() for name in targets}
    for difference in metadata.differences:
        if "mapping_sha256" in difference:
            selected = targets
        elif "receptor_template_rule" in difference:
            selected = ("index_closure", "template_identity")
        elif "mapping.source" in difference:
            selected = ("index_closure", "residue_component_identity")
        elif "mapping.outputs" in difference:
            selected = ("index_closure", "source_heavy_atom_bijection")
        elif "mapping.tolerances" in difference:
            selected = ("index_closure", "coordinates")
        else:
            selected = ("index_closure",)
        for target in selected:
            injected[target].add("mapping_record_invalid", difference)
    return injected


def cross_check_receptor_outputs(
    directory: Any,
    *,
    pdb_bytes: bytes,
    pdbqt_bytes: bytes,
    mapping: Any,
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
) -> ReceptorCrossCheck:
    """Cross-check one receptor mapping against independent PDB/PDBQT parses.

    Invalid protocol, unsupported receptor policies, invalid inputs, non-byte or empty
    output streams, a missing bound template rule, invalid mapping indices or shape,
    and toolchain mismatches raise :class:`InputError` before frozen input I/O.
    For valid blocked mappings, file comparisons still run against the expected
    model and only index closure is not evaluable. Blocked upstream decisions return
    ``not_evaluable`` reports.
    """
    protocol_id = validate_protocol(protocol)
    protocol_tolerances = protocol["tolerances"]
    source_tolerance_value = protocol_tolerances["prepared_coordinate_angstrom"]
    output_tolerance_value = protocol_tolerances["receptor_output_coordinate_angstrom"]
    source_tolerance = _finite_positive_tolerance(
        source_tolerance_value, "prepared_coordinate_angstrom"
    )
    output_tolerance = _finite_positive_tolerance(
        output_tolerance_value, "receptor_output_coordinate_angstrom"
    )
    if output_tolerance >= 0.001:
        raise InputError(
            "invalid tolerances.receptor_output_coordinate_angstrom",
            details=[
                "tolerances.receptor_output_coordinate_angstrom: must be strictly "
                "less than 0.001 angstrom"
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
                "receptor template rule reference before a receptor can be cross-checked"
            ],
        )
    for field, value in (("pdb_bytes", pdb_bytes), ("pdbqt_bytes", pdbqt_bytes)):
        if type(value) is not bytes or not value:
            raise InputError(
                f"{field}: expected non-empty bytes",
                details=[f"{field}: got {type(value).__name__}"],
            )
    validated_mapping = _validated_mapping(mapping)
    _check_toolchain(protocol)
    record_tolerances = {
        "source_coordinate_angstrom": source_tolerance_value,
        "output_coordinate_angstrom": output_tolerance_value,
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
    source = residue_result.record["source"]
    structure_file = source["structure_file"]["file"]
    block = _structure_block(directory, pdb_id, accession, source)
    rows = _read_atom_rows(block, structure_file)
    outputs = _crosscheck_outputs(validated_mapping, pdb_bytes, pdbqt_bytes)

    try:
        pdb_text = pdb_bytes.decode("ascii")
        pdbqt_text = pdbqt_bytes.decode("ascii")
        pdb_rows = parse_pdb_atoms(pdb_text)
        pdbqt_rows = parse_rigid_pdbqt_atoms(pdbqt_text)
    except (UnicodeDecodeError, ValueError):
        return _not_evaluable_record(
            receptor_id=receptor_id,
            assembly_id=assembly_id,
            protocol_id=protocol_id,
            source=source,
            template_reference=template_reference,
            outputs=outputs,
            mapping_sha256=validated_mapping["mapping_sha256"],
            record_tolerances=record_tolerances,
            reason_codes=("output_bytes_unreadable",),
            notes=[
                *_BASE_NOTES,
                "one or both receptor output byte streams could not be parsed; every "
                "comparison is not evaluable",
            ],
        )

    if component_result.status == "blocked" or residue_result.status == "blocked":
        return _not_evaluable_record(
            receptor_id=receptor_id,
            assembly_id=assembly_id,
            protocol_id=protocol_id,
            source=source,
            template_reference=template_reference,
            outputs=outputs,
            mapping_sha256=validated_mapping["mapping_sha256"],
            record_tolerances=record_tolerances,
            reason_codes=("mapping_failed",),
            notes=[
                *_BASE_NOTES,
                "upstream component or residue decisions are blocked; no cross-check "
                "component was evaluated",
            ],
        )

    base = _base_record(residue_result.record, protocol_id)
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
        model = _build_expected_model(
            base=base,
            upstream_residue=residue_result.record,
            plan=plan,
            rows=rows,
            source_file=structure_file,
            template_document=template_document,
            chem_templates=chem_templates,
        )
    except _Blocked as blocked:
        return _template_bundle_failure_record(
            receptor_id=receptor_id,
            assembly_id=assembly_id,
            protocol_id=protocol_id,
            source=source,
            template_reference=template_reference,
            outputs=outputs,
            mapping_sha256=validated_mapping["mapping_sha256"],
            record_tolerances=record_tolerances,
            message=blocked.message,
        )

    mapping_usable = validated_mapping["status"] != "blocked"
    if mapping_usable:
        metadata_issues, _hash_bad = _mapping_metadata_problems(
            validated_mapping,
            receptor_id=receptor_id,
            assembly_id=assembly_id,
            protocol_id=protocol_id,
            source=source,
            template_reference=template_reference,
            tolerances=record_tolerances,
            pdb_bytes=pdb_bytes,
            pdbqt_bytes=pdbqt_bytes,
        )
        injected = _metadata_injections(metadata_issues)
        if metadata_issues.codes:
            injected["index_closure"].merge(metadata_issues)
    else:
        metadata_issues = _Issues.create()
        injected = _metadata_injections(metadata_issues)

    bijection_issues, bijection_evidence = _check_bijection(
        model,
        pdb_rows,
        pdbqt_rows,
        validated_mapping,
        injected["source_heavy_atom_bijection"],
        mapping_usable=mapping_usable,
    )
    if mapping_usable:
        index_issues, index_evidence = _check_index_closure(
            pdb_rows,
            pdbqt_rows,
            validated_mapping,
            injected["index_closure"],
        )
        index_check = _evaluated_check(
            "index_closure", index_issues, index_evidence
        )
    else:
        index_check = _not_evaluable_check(
            "index_closure",
            _blocked_mapping_reason_codes(validated_mapping),
            evidence={
                "forward_index_entries": 0,
                "reverse_index_entries": 0,
                "pdb_rows": len(pdb_rows),
                "pdbqt_rows": len(pdbqt_rows),
            },
        )
    residue_issues, residue_evidence = _check_residue_identity(
        model,
        pdb_rows,
        pdbqt_rows,
        validated_mapping,
        injected["residue_component_identity"],
        mapping_usable=mapping_usable,
    )
    altloc_issues, altloc_evidence = _check_altloc(
        base,
        model,
        pdb_rows,
        pdbqt_rows,
        validated_mapping,
        pdb_text,
        pdbqt_text,
        injected["altloc_consistency"],
        mapping_usable=mapping_usable,
    )
    hydrogen_issues, hydrogen_evidence = _check_hydrogens(
        model,
        pdb_rows,
        pdbqt_rows,
        validated_mapping,
        injected["hydrogen_owners_and_merge_counts"],
        mapping_usable=mapping_usable,
    )
    template_issues, template_evidence = _check_template_identity(
        model,
        pdb_rows,
        pdbqt_rows,
        validated_mapping,
        injected["template_identity"],
        mapping_usable=mapping_usable,
    )
    counts_issues, counts_evidence = _check_atom_counts(
        model,
        pdb_rows,
        pdbqt_rows,
        validated_mapping,
        injected["atom_counts"],
        mapping_usable=mapping_usable,
    )
    coordinates, coordinate_check = _check_coordinates(
        model,
        pdb_rows,
        pdbqt_rows,
        validated_mapping,
        source_tolerance=source_tolerance,
        output_tolerance=output_tolerance,
        declared_source_tolerance=source_tolerance_value,
        declared_output_tolerance=output_tolerance_value,
        injected=injected["coordinates"],
        mapping_usable=mapping_usable,
    )

    checks = {
        "source_heavy_atom_bijection": _evaluated_check(
            "source_heavy_atom_bijection", bijection_issues, bijection_evidence
        ),
        "index_closure": index_check,
        "residue_component_identity": _evaluated_check(
            "residue_component_identity", residue_issues, residue_evidence
        ),
        "altloc_consistency": _evaluated_check(
            "altloc_consistency", altloc_issues, altloc_evidence
        ),
        "hydrogen_owners_and_merge_counts": _evaluated_check(
            "hydrogen_owners_and_merge_counts", hydrogen_issues, hydrogen_evidence
        ),
        "template_identity": _evaluated_check(
            "template_identity", template_issues, template_evidence
        ),
        "atom_counts": _evaluated_check(
            "atom_counts", counts_issues, counts_evidence
        ),
        "coordinate_comparison": coordinate_check,
    }
    notes = list(_BASE_NOTES)
    if mapping_usable and metadata_issues.codes:
        notes.append(
            "mapping metadata or snapshot hash invalid; mapping_record_invalid is "
            "recorded on the affected checks"
        )
    elif not mapping_usable:
        notes.extend(
            _blocked_mapping_notes(
                validated_mapping,
                receptor_id=receptor_id,
                assembly_id=assembly_id,
                protocol_id=protocol_id,
            )
        )
    return _validate_record_and_finish(
        receptor_id=receptor_id,
        assembly_id=assembly_id,
        protocol_id=protocol_id,
        source=source,
        template_reference=template_reference,
        outputs=outputs,
        mapping_sha256=validated_mapping["mapping_sha256"],
        tolerances=record_tolerances,
        coordinates=coordinates,
        checks=checks,
        notes=notes,
    )


__all__ = [
    "CROSS_CHECK_NAMES",
    "RECEPTOR_CROSS_CHECK_REASON_CODES",
    "ReceptorCrossCheck",
    "cross_check_receptor_outputs",
]
