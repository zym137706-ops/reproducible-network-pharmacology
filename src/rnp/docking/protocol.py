"""Strict validation and content identity for the G11 docking protocol (M3.1).

The protocol is researcher input. Validation never fills a missing value, and the derived
``protocol_id`` is not part of the input document. The identifier is ``PROT-`` followed by the
SHA-256 of the validated document encoded as canonical JSON (UTF-8, sorted keys, no spaces).
"""

from __future__ import annotations

import hashlib
import json
import math
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal
from functools import cache
from pathlib import Path
from typing import Any

import jsonschema

from ..config import load_schema, schema_validator
from ..errors import InputError, describe
from ..strict_json import decode_object, number_problems, oversized_numbers

SCHEMA_NAME = "docking_protocol"
PROTOCOL_ID_PATTERN = r"^PROT-[0-9a-f]{64}$"
CRITERIA = (
    "required_pose_qc",
    "redocking_top1_heavy_atom_rmsd",
    "redocking_best_sampled_heavy_atom_rmsd",
    "docking_score",
)
OUTCOMES = (
    "blocked",
    "failed",
    "partial",
    "not_applicable",
    "not_run",
    "passed",
)
OVERSIZE_ADVISORY_ANGSTROM = 30
OVERSIZE_POLICIES = ("block_over_threshold", "increase_exhaustiveness")
OVERSIZE_ROUNDING = ("ceiling", "floor")
PADDING_DEFINITIONS = ("expand_each_face_by_padding",)
MEEKO_CHARGE_MODELS = ("gasteiger", "zero")
MEEKO_MERGE_ATOM_TYPES = ("H", "HD")
MEEKO_ADD_INDEX_MAP = True
MEEKO_REMOVE_SMILES = False
MEEKO_BAD_CHARGE_OK = False
_RULE_REFERENCE_PATHS = (
    ("preparation", "receptor", "component_rules", "water"),
    ("preparation", "receptor", "component_rules", "metal"),
    ("preparation", "receptor", "component_rules", "cofactor"),
    ("preparation", "receptor", "component_rules", "other_ligand"),
    ("preparation", "receptor", "alternate_location_rule"),
    ("preparation", "receptor", "missing_atom_rule"),
    ("preparation", "receptor", "protonation_rule"),
    ("preparation", "receptor", "modified_residue_rule"),
    ("preparation", "receptor", "receptor_template_rule"),
    ("preparation", "ligand", "protonation_rule"),
    ("preparation", "ligand", "tautomer_rule"),
    ("preparation", "ligand", "fragment_selection_rule"),
    ("preparation", "ligand", "charge_difference_rule"),
)


@cache
def _validator() -> jsonschema.protocols.Validator:
    schema = load_schema(SCHEMA_NAME)
    return schema_validator(schema, format_checker=jsonschema.FormatChecker())


def _location(path: tuple[Any, ...] | list[Any]) -> str:
    return ".".join(part if isinstance(part, str) else describe(part) for part in path) or "<root>"


def _schema_problems(document: Any) -> list[str]:
    problems: list[str] = []
    try:
        errors = sorted(
            _validator().iter_errors(document),
            key=lambda error: (
                tuple(_location([part]) for part in error.absolute_path),
                error.validator or "",
                error.message,
            ),
        )
        for error in errors:
            path = list(error.absolute_path)
            if error.validator == "required" and isinstance(error.instance, dict):
                missing = [name for name in error.validator_value if name not in error.instance]
                for name in missing:
                    problems.append(f"{_location([*path, name])}: is required")
                continue
            problems.append(f"{_location(path)}: {error.message}")
    except (TypeError, ValueError, RecursionError, OverflowError) as error:
        return [f"<root>: schema errors could not be rendered ({type(error).__name__})"]
    return list(dict.fromkeys(problems))


def _embedding_seed_problems(document: Any) -> list[str]:
    if not isinstance(document, dict):
        return []
    preparation = document.get("preparation")
    if not isinstance(preparation, dict):
        return []
    ligand = preparation.get("ligand")
    if not isinstance(ligand, dict):
        return []
    seeds = ligand.get("embedding_seeds")
    if not isinstance(seeds, list):
        return []
    problems: list[str] = []
    for index, seed in enumerate(seeds):
        if isinstance(seed, bool) or not isinstance(seed, int):
            problems.append(
                f"preparation.ligand.embedding_seeds.{index}: must be a non-boolean "
                f"Python int; got {type(seed).__name__} {describe(seed)}"
            )
    return problems


def _meeko_index_problems(document: Any) -> list[str]:
    if not isinstance(document, dict):
        return []
    preparation = document.get("preparation")
    if not isinstance(preparation, dict):
        return []
    meeko = preparation.get("meeko")
    if not isinstance(meeko, dict):
        return []
    pairs = meeko.get("rigidify_bonds_indices")
    if not isinstance(pairs, list):
        return []
    problems: list[str] = []
    for pair_index, pair in enumerate(pairs):
        if not isinstance(pair, list):
            continue
        for atom_index, value in enumerate(pair):
            if isinstance(value, bool) or not isinstance(value, int):
                problems.append(
                    "preparation.meeko.rigidify_bonds_indices."
                    f"{pair_index}.{atom_index}: must be a non-boolean Python int; "
                    f"got {type(value).__name__} {describe(value)}"
                )
    return problems


def _rule_reference_problems(document: dict[str, Any]) -> list[str]:
    """Reject one (rule_id, rule_version) binding more than one content hash."""
    problems: list[str] = []
    by_identity: dict[tuple[str, str], tuple[str, str]] = {}
    for path_parts in _RULE_REFERENCE_PATHS:
        node: Any = document
        for part in path_parts:
            node = node[part]
        if node is None:
            continue
        path = ".".join(path_parts)
        rule_id = node["rule_id"]
        version = node["rule_version"]
        digest = node["content_sha256"]
        identity = (rule_id, version)
        if identity in by_identity:
            first_path, first_digest = by_identity[identity]
            if digest != first_digest:
                problems.append(
                    f"{path}.content_sha256: conflicts with {first_path}.content_sha256 "
                    f"for (rule_id, rule_version) = ({rule_id!r}, {version!r}): "
                    f"first reference uses {first_digest!r}, this reference uses {digest!r}"
                )
        else:
            by_identity[identity] = (path, digest)
    return problems


def _effective_exhaustiveness(exhaustiveness: int, multiplier: float, rounding: str) -> int:
    product = Decimal(repr(multiplier)) * Decimal(exhaustiveness)
    mode = ROUND_CEILING if rounding == "ceiling" else ROUND_FLOOR
    return int(product.to_integral_value(rounding=mode))


def _rank_problems(
    path: str,
    entries: list[dict[str, Any]],
    field: str,
    expected_values: tuple[str, ...],
) -> list[str]:
    problems: list[str] = []
    ranks = [entry["rank"] for entry in entries]
    required_ranks = list(range(1, len(entries) + 1))
    if ranks != required_ranks:
        problems.append(
            f"{path}: ranks must be consecutive from 1 in array order; got {ranks!r}"
        )
    values = [entry[field] for entry in entries]
    repeated = sorted({value for value in values if values.count(value) > 1})
    if repeated:
        problems.append(f"{path}: duplicate {field} values {repeated!r}")
    missing = [value for value in expected_values if value not in values]
    if missing:
        problems.append(f"{path}: missing {field} values {missing!r}")
    return problems


def _cross_field_problems(document: dict[str, Any]) -> list[str]:
    problems = _rank_problems(
        "criteria_ranking.order",
        document["criteria_ranking"]["order"],
        "criterion",
        CRITERIA,
    )
    criteria = {
        entry["criterion"]: entry["rank"] for entry in document["criteria_ranking"]["order"]
    }
    if len(criteria) == len(CRITERIA) and set(criteria) == set(CRITERIA):
        protected = ("required_pose_qc", "redocking_top1_heavy_atom_rmsd")
        secondary = ("redocking_best_sampled_heavy_atom_rmsd", "docking_score")
        for required in protected:
            for weaker in secondary:
                if criteria[required] > criteria[weaker]:
                    problems.append(
                        f"criteria_ranking.order: {required} must rank ahead of {weaker}"
                    )

    top_k = document["criteria_ranking"]["top_k_pose_count"]
    num_modes = document["sampling"]["num_modes"]
    if top_k > num_modes:
        problems.append(
            "criteria_ranking.top_k_pose_count: "
            f"{top_k} exceeds sampling.num_modes ({num_modes})"
        )

    box = document["box"]
    if (
        box["oversize_policy"] == "increase_exhaustiveness"
        and box["oversize_exhaustiveness_rounding"] == "floor"
    ):
        exhaustiveness = document["sampling"]["exhaustiveness"]
        effective = _effective_exhaustiveness(
            exhaustiveness, box["oversize_exhaustiveness_multiplier"], "floor"
        )
        if effective <= exhaustiveness:
            problems.append(
                "box.oversize_exhaustiveness_multiplier: floor rounding gives no increase "
                f"for the declared exhaustiveness ({exhaustiveness})"
            )

    ligand = document["preparation"]["ligand"]
    if ligand["conformer_count"] != len(ligand["embedding_seeds"]):
        problems.append(
            "preparation.ligand.conformer_count: must equal the number of embedding_seeds"
        )

    meeko = document["preparation"]["meeko"]
    if meeko["min_ring_size"] > meeko["max_ring_size"]:
        problems.append(
            "preparation.meeko.min_ring_size: must not exceed max_ring_size"
        )
    smarts = meeko["rigidify_bonds_smarts"]
    indices = meeko["rigidify_bonds_indices"]
    if len(smarts) != len(indices):
        problems.append(
            "preparation.meeko.rigidify_bonds_indices: must have the same length "
            "as rigidify_bonds_smarts"
        )
    for index, pair in enumerate(indices):
        if pair[0] == pair[1]:
            problems.append(
                f"preparation.meeko.rigidify_bonds_indices.{index}: "
                "the two atom indices must be distinct"
            )

    coordinate_tolerance = document["tolerances"]["receptor_output_coordinate_angstrom"]
    if (
        isinstance(coordinate_tolerance, bool)
        or not isinstance(coordinate_tolerance, (int, float))
        or not math.isfinite(coordinate_tolerance)
        or not 0 < coordinate_tolerance < 0.001
    ):
        problems.append(
            "tolerances.receptor_output_coordinate_angstrom: must be a finite non-boolean "
            "number strictly between 0 and 0.001 angstrom"
        )

    precedence = {
        entry["outcome"]: entry["rank"]
        for entry in document["status_summary"]["outcome_precedence"]
    }
    if set(precedence) == set(OUTCOMES) and precedence["passed"] != len(OUTCOMES):
        problems.append(
            "status_summary.outcome_precedence: passed must be last and may not outrank "
            "an incomplete outcome"
        )

    problems.extend(
        _rank_problems(
            "status_summary.outcome_precedence",
            document["status_summary"]["outcome_precedence"],
            "outcome",
            OUTCOMES,
        )
    )
    problems.extend(_rule_reference_problems(document))
    return problems


def _canonical_json(document: dict[str, Any]) -> bytes:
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
            "docking protocol cannot be encoded as canonical JSON",
            details=[str(exc)],
        ) from exc


def _derive_id(document: dict[str, Any]) -> str:
    return "PROT-" + hashlib.sha256(_canonical_json(document)).hexdigest()


def validate_protocol(document: Any) -> str:
    """Strictly validate a docking protocol and return its derived ``protocol_id``.

    The input must not contain ``protocol_id``. Schema violations and cross-field violations
    raise :class:`InputError` with field-addressed details. Missing fields are never defaulted.

    Numbers follow one strict policy for files and Python mappings alike: decimals must be
    exactly the 64-bit float they parse to (no rounding, underflow or overflow), integers are
    exact, equivalent spellings such as ``0.125``, ``0.1250`` and ``1.25e-1`` are one value,
    and an integer ``2`` and a decimal ``2.0`` are different documents (no int/float
    normalization).
    """
    if isinstance(document, dict) and "protocol_id" in document:
        raise InputError(
            "invalid docking protocol",
            details=["protocol_id: derived IDs must not be supplied in the input document"],
        )
    try:
        numeric = sorted(set(number_problems(document) + oversized_numbers(document, "protocol")))
    except RecursionError as error:
        raise InputError(
            "invalid docking protocol",
            details=["protocol: cyclic or excessively nested document"],
        ) from error
    if numeric:
        raise InputError("invalid docking protocol", details=numeric)

    seed_problems = _embedding_seed_problems(document)
    if seed_problems:
        raise InputError("invalid docking protocol", details=seed_problems)

    index_problems = _meeko_index_problems(document)
    if index_problems:
        raise InputError("invalid docking protocol", details=index_problems)

    problems = _schema_problems(document)
    if problems:
        raise InputError(
            f"docking protocol does not match {SCHEMA_NAME}.schema.json",
            details=problems,
        )
    cross_field = _cross_field_problems(document)
    if cross_field:
        raise InputError("docking protocol violates cross-field rules", details=cross_field)
    return _derive_id(document)


def oversize_budget(protocol: Any, largest_side_angstrom: Any) -> dict[str, Any]:
    """Apply a validated protocol's box limits to one box's largest side.

    The protocol is validated first. ``largest_side_angstrom`` must be a finite positive
    number. A side longer than ``box.max_side_angstrom`` blocks under every policy; a side
    above the project advisory is either blocked by policy or prepares a rounded effective
    exhaustiveness computed in exact decimal arithmetic; otherwise the declared exhaustiveness
    stands unchanged.
    """
    validate_protocol(protocol)
    if isinstance(largest_side_angstrom, bool) or not isinstance(
        largest_side_angstrom, (int, float)
    ):
        raise InputError(
            "invalid largest_side_angstrom",
            details=[
                "largest_side_angstrom: must be a positive finite number; "
                f"got {type(largest_side_angstrom).__name__}"
            ],
        )
    if isinstance(largest_side_angstrom, float) and not math.isfinite(largest_side_angstrom):
        raise InputError(
            "invalid largest_side_angstrom",
            details=["largest_side_angstrom: must be finite"],
        )
    if largest_side_angstrom <= 0:
        raise InputError(
            "invalid largest_side_angstrom",
            details=[
                f"largest_side_angstrom: must be greater than 0; got {largest_side_angstrom!r}"
            ],
        )

    box = protocol["box"]
    advisory_exceeded = largest_side_angstrom > box["advisory_threshold_angstrom"]
    if largest_side_angstrom > box["max_side_angstrom"]:
        return {
            "status": "blocked",
            "reason_code": "box_exceeds_max_side",
            "advisory_exceeded": advisory_exceeded,
            "oversize_multiplier": None,
            "rounding": None,
            "effective_exhaustiveness": None,
            "notice": None,
        }
    if advisory_exceeded and box["oversize_policy"] == "block_over_threshold":
        return {
            "status": "blocked",
            "reason_code": "box_oversize_blocked",
            "advisory_exceeded": True,
            "oversize_multiplier": None,
            "rounding": None,
            "effective_exhaustiveness": None,
            "notice": None,
        }
    exhaustiveness = protocol["sampling"]["exhaustiveness"]
    if advisory_exceeded:
        multiplier = box["oversize_exhaustiveness_multiplier"]
        rounding = box["oversize_exhaustiveness_rounding"]
        return {
            "status": "prepared",
            "reason_code": None,
            "advisory_exceeded": True,
            "oversize_multiplier": multiplier,
            "rounding": rounding,
            "effective_exhaustiveness": _effective_exhaustiveness(
                exhaustiveness, multiplier, rounding
            ),
            "notice": "box_side_over_advisory",
        }
    return {
        "status": "prepared",
        "reason_code": None,
        "advisory_exceeded": False,
        "oversize_multiplier": None,
        "rounding": None,
        "effective_exhaustiveness": exhaustiveness,
        "notice": None,
    }


def protocol_id(document: Any) -> str:
    """Validate a docking protocol exactly as :func:`validate_protocol` and return its ID."""
    return validate_protocol(document)


def load_protocol(path: str | Path) -> dict[str, Any]:
    """Read one strict UTF-8 JSON docking protocol, validate it and return the input mapping.

    Duplicate object keys, ``NaN``/``Infinity`` constants and overflowing numbers such as
    ``1e400`` are refused instead of being silently accepted or rounded. Numeric literals
    follow the strict policy of :func:`validate_protocol`: a decimal must be exactly the
    64-bit float it parses to (no rounding, underflow or overflow), integers are exact,
    equivalent spellings such as ``0.125``, ``0.1250`` and ``1.25e-1`` are one value, and an
    integer ``2`` and a decimal ``2.0`` are different documents (no int/float normalization).
    The returned mapping keeps the input shape and does not gain a derived ``protocol_id``
    field.
    """
    protocol_path = Path(path)
    try:
        raw = protocol_path.read_bytes()
    except OSError as exc:
        raise InputError(f"cannot read docking protocol {protocol_path}: {exc}") from exc
    document = decode_object(raw, f"docking protocol {protocol_path}")
    try:
        validate_protocol(document)
    except InputError as exc:
        raise InputError(f"{protocol_path}: {exc.message}", details=exc.details) from exc
    return document


__all__ = [
    "CRITERIA",
    "MEEKO_ADD_INDEX_MAP",
    "MEEKO_BAD_CHARGE_OK",
    "MEEKO_CHARGE_MODELS",
    "MEEKO_MERGE_ATOM_TYPES",
    "MEEKO_REMOVE_SMILES",
    "OUTCOMES",
    "OVERSIZE_ADVISORY_ANGSTROM",
    "OVERSIZE_POLICIES",
    "OVERSIZE_ROUNDING",
    "PADDING_DEFINITIONS",
    "PROTOCOL_ID_PATTERN",
    "SCHEMA_NAME",
    "load_protocol",
    "oversize_budget",
    "protocol_id",
    "validate_protocol",
]
