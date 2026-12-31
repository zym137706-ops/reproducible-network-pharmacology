"""In-memory per-residue decisions and full replay for M3.4.4 synthetic contracts.

This module re-verifies one frozen acquisition and replays the upstream M3.4.3 component
decisions before computing per-residue missing-heavy-atom (Q7 ``block`` only), alternate
conformer, offline protonation, modified-residue and kept-cofactor template decisions.  Rule
bundles are used only after their exact bytes match the protocol-bound SHA-256 and pass
strict JSON and schema validation.  Nothing is written to disk, no network call is made,
neither Meeko nor RDKit is imported, and ``decided`` is not ``prepared``.  These are synthetic
computational decisions only and make no preparation, binding or efficacy claim.
"""

from __future__ import annotations

import copy
import hashlib
import re
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from ..config import validate_document
from ..errors import ConfigError, InputError, describe
from ..receptors.frozen import open_acquisition
from ..receptors.mmcif import MmcifError, read_mmcf
from ..receptors.quality import _SIDE
from ..strict_json import decode_object, number_problems
from ._numbers import oversized_numbers
from ._residue_decisions import residue_decision_problems
from .admission import G10Admission
from .assembly import ASSEMBLY_WANTED
from .components import (
    NON_NATIVE_CATEGORIES,
    _candidate_tree,
    _capped_differences,
    _clip,
    _load_rule,
    _record_differences,
    replay_component_decisions,
)
from .protocol import validate_protocol

SCHEMA_NAME = "dock_residue_decisions"
RULE_SCHEMA_NAME = "dock_residue_rule"

RESIDUE_REASON_CODES = (
    "assembly_blocked",
    "cofactor_template_unavailable",
    "component_decision_blocked",
    "missing_atom_residue_blocked",
    "multiple_models",
    "no_retained_protein_chain",
    "nonstandard_residue_blocked",
    "protonation_template_unavailable",
    "residue_rule_duplicate",
    "residue_rule_hash_mismatch",
    "residue_rule_invalid",
    "residue_rule_missing",
    "symmetry_expansion_required",
    "unresolved_alternate_conformer",
)

#: The mmCIF categories and tags read for residue decisions.  Public spellings follow
#: ``ASSEMBLY_WANTED`` / ``COMPONENT_WANTED``; ``_READING_WANTED`` lower-cases tags.
RESIDUE_WANTED: Mapping[str, tuple[str, ...]] = {
    category: tuple(tags) for category, tags in ASSEMBLY_WANTED.items()
}
_RESIDUE_ATOM_TAGS = (
    "label_atom_id",
    "type_symbol",
    "label_alt_id",
    "label_seq_id",
    "auth_seq_id",
    "pdbx_PDB_ins_code",
)
RESIDUE_WANTED["atom_site"] = (
    *RESIDUE_WANTED["atom_site"],
    *(tag for tag in _RESIDUE_ATOM_TAGS if tag not in RESIDUE_WANTED["atom_site"]),
)
_READING_WANTED = {
    category: tuple(tag.lower() for tag in tags)
    for category, tags in RESIDUE_WANTED.items()
}

_STANDARD_SIDE: Mapping[str, frozenset[str]] = {
    comp_id: frozenset(atoms.split()) for comp_id, atoms in _SIDE.items()
}
_BACKBONE = frozenset({"N", "CA", "C", "O"})
_PROTONATION_REQUIRED = frozenset({"HIS", "CYS"})

_RECEPTOR_ID = re.compile(r"^REC-[0-9a-f]{12}\Z")
_LABEL = re.compile(r"^[A-Za-z0-9]+\Z")
_ATOM_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_+'*-]{0,3}\Z")
_TYPE_SYMBOL = re.compile(r"^[A-Za-z]{1,2}\Z")
_ALT_ID = re.compile(r"^[A-Za-z0-9]\Z")
_LABEL_SEQ_ID = re.compile(r"^[0-9]{1,9}\Z")
_AUTH_SEQ_ID = re.compile(r"^-?[0-9]{1,9}\Z")
_INS_CODE = re.compile(r"^[A-Za-z]\Z")
_COMP_ID = re.compile(r"^[A-Z0-9]{2,8}\Z")

_SUPPORTED_POLICIES: tuple[tuple[str, tuple[str, ...], str], ...] = (
    (
        "missing_atom_policy",
        ("block",),
        "Q7 forbids deleting or completing residues with missing heavy atoms",
    ),
    (
        "alternate_location_policy",
        ("explicit_per_residue",),
        "alternate conformers are resolved only by explicit per-residue offline rules",
    ),
    (
        "protonation_policy",
        ("explicit_per_residue", "locked_template_map"),
        "protonation is assigned only from bound offline template bundles",
    ),
    (
        "modified_residue_policy",
        ("block", "explicit_template_only"),
        "modified residues are either blocked or templated from bound offline rules",
    ),
)


@dataclass(frozen=True)
class ResidueDecisions:
    """A schema-valid residue decisions record and its deterministic problems."""

    record: dict[str, Any]
    problems: tuple[str, ...]

    @property
    def status(self) -> str:
        """The record's ``decided`` or ``blocked`` status (never ``prepared``)."""
        return self.record["status"]


def _check_supported_policies(receptor_policy: Mapping[str, Any]) -> None:
    for field, supported, why in _SUPPORTED_POLICIES:
        value = receptor_policy[field]
        if not isinstance(value, str) or value not in supported:
            raise InputError(
                f"preparation.receptor.{field}: policy {describe(value)} is not "
                "implemented in this version",
                details=[
                    f"preparation.receptor.{field}: policy {describe(value)} is not "
                    f"implemented in this version; only {list(supported)!r} supported; "
                    f"{why}"
                ],
            )


def _validate_inputs(
    *,
    receptor_id: Any,
    control_comp_id: Any,
    control_label_asym_id: Any,
    rule_bytes: Any,
    component_classes: Any,
) -> None:
    problems: list[str] = []
    if not isinstance(receptor_id, str) or _RECEPTOR_ID.fullmatch(receptor_id) is None:
        problems.append(f"receptor_id: {_clip(receptor_id)} must match ^REC-[0-9a-f]{{12}}$")
    for field, value in (
        ("control_comp_id", control_comp_id),
        ("control_label_asym_id", control_label_asym_id),
    ):
        if not isinstance(value, str) or _LABEL.fullmatch(value) is None:
            problems.append(f"{field}: {_clip(value)} must match ^[A-Za-z0-9]+$")
    if not isinstance(rule_bytes, Mapping):
        problems.append(
            "rule_bytes: expected a mapping of (rule_id, rule_version) to bytes; "
            f"got {type(rule_bytes).__name__}"
        )
    if not isinstance(component_classes, Mapping):
        problems.append(
            "component_classes: expected a mapping of comp_id to category; "
            f"got {type(component_classes).__name__}"
        )
    else:
        for key, value in component_classes.items():
            if not isinstance(key, str) or _LABEL.fullmatch(key) is None:
                problems.append(
                    f"component_classes: comp_id {_clip(key)} must match ^[A-Za-z0-9]+$"
                )
            if not isinstance(value, str) or value not in NON_NATIVE_CATEGORIES:
                problems.append(
                    f"component_classes[{_clip(key)}]: category {_clip(value)} must be "
                    f"one of {list(NON_NATIVE_CATEGORIES)}"
                )
    if problems:
        raise InputError(
            "invalid residue decision inputs",
            details=sorted(set(problems)),
        )


def _known(value: str | None) -> bool:
    return value is not None and bool(value.strip()) and value not in ("?", ".")


def _entry_id(block) -> str | None:
    value = block.value("entry", "id")
    if value is not None:
        return value
    rows = block.rows("entry")
    return rows[0].get("id") if rows else None


def _structure_block(directory, pdb_id: str, accession: str, source: Mapping[str, Any]):
    """Re-verify snapshot identity and parse frozen structure bytes for residue rows."""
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
        block = read_mmcf(text, _READING_WANTED)
    except MmcifError as error:
        raise InputError(f"{path}: not a readable mmCIF file: {error}") from error
    if block.name.upper() != pdb_id.upper():
        raise InputError(
            f"{path}: the mmCIF block is data_{describe(block.name)}, "
            f"not data_{describe(pdb_id)}"
        )
    entry_id = _entry_id(block)
    if _known(entry_id) and entry_id.upper() != pdb_id.upper():
        raise InputError(
            f"{path}: _entry.id is {describe(entry_id)}, not {describe(pdb_id)}"
        )
    return block


def _clean_alt(raw: Any) -> str | None:
    if raw is None or raw in ("?", ".", ""):
        return ""
    if isinstance(raw, str) and _ALT_ID.fullmatch(raw) is not None:
        return raw
    return None


def _clean_ins(raw: Any) -> str | None:
    if raw is None or raw in ("?", ".", ""):
        return ""
    if isinstance(raw, str) and _INS_CODE.fullmatch(raw) is not None:
        return raw
    return None


def _collect_nonprotein_heavy(
    row: Mapping[str, Any],
    label_asym_id: Any,
    nonprotein_info: dict[tuple[str, str, int, str], dict[str, Any]],
    source_file: str,
    index: int,
) -> None:
    if not isinstance(label_asym_id, str):
        raise InputError(
            f"{source_file}: atom_site[{index}].label_asym_id: "
            f"{describe(label_asym_id)} must be a string"
        )
    auth_asym_id = row.get("auth_asym_id")
    if not isinstance(auth_asym_id, str):
        raise InputError(
            f"{source_file}: atom_site[{index}].auth_asym_id: "
            f"{describe(auth_asym_id)} must be a string"
        )
    seq_token = row.get("auth_seq_id")
    if not isinstance(seq_token, str) or _AUTH_SEQ_ID.fullmatch(seq_token) is None:
        raise InputError(
            f"{source_file}: atom_site[{index}].auth_seq_id: "
            f"{describe(seq_token)} is not an integer token matching ^-?[0-9]{{1,9}}$"
        )
    alt_raw = row.get("label_alt_id")
    alt_id = _clean_alt(alt_raw)
    if alt_id is None:
        raise InputError(
            f"{source_file}: atom_site[{index}].label_alt_id: "
            f"{describe(alt_raw)} is not ?, . or a single [A-Za-z0-9] character"
        )
    ins_raw = row.get("pdbx_pdb_ins_code")
    ins_code = _clean_ins(ins_raw)
    if ins_code is None:
        raise InputError(
            f"{source_file}: atom_site[{index}].pdbx_PDB_ins_code: "
            f"{describe(ins_raw)} is not ?, . or a single ASCII letter"
        )
    atom_name = row.get("label_atom_id")
    if not isinstance(atom_name, str) or _ATOM_NAME.fullmatch(atom_name) is None:
        raise InputError(
            f"{source_file}: atom_site[{index}].label_atom_id: "
            f"{describe(atom_name)} is not a valid atom name matching "
            "^[A-Za-z0-9][A-Za-z0-9_+'*-]{0,3}$"
        )
    type_symbol = row.get("type_symbol")
    if not isinstance(type_symbol, str) or _TYPE_SYMBOL.fullmatch(type_symbol) is None:
        raise InputError(
            f"{source_file}: atom_site[{index}].type_symbol: "
            f"{describe(type_symbol)} is not an element token matching "
            "^[A-Za-z]{1,2}$"
        )
    key = (label_asym_id, auth_asym_id, int(seq_token), ins_code)
    info = nonprotein_info.setdefault(key, {"heavy": set(), "altloc_ids": set()})
    if alt_id:
        info["altloc_ids"].add(alt_id)
    elif type_symbol.upper() not in ("H", "D"):
        # Only common (non-altloc) heavy atoms are unambiguous without a conformer choice.
        info["heavy"].add(atom_name)


def _scan_atom_site(
    block, retained_labels: set[str], source_file: str
) -> tuple[dict[tuple[str, int], dict[str, Any]], dict[tuple[str, str, int, str], dict[str, Any]]]:
    residues: dict[tuple[str, int], dict[str, Any]] = {}
    nonprotein_info: dict[tuple[str, str, int, str], dict[str, Any]] = {}
    for index, row in enumerate(block.rows("atom_site"), 1):
        label_asym_id = row.get("label_asym_id")
        if label_asym_id not in retained_labels:
            _collect_nonprotein_heavy(
                row, label_asym_id, nonprotein_info, source_file, index
            )
            continue

        atom_name = row.get("label_atom_id")
        if not isinstance(atom_name, str) or _ATOM_NAME.fullmatch(atom_name) is None:
            raise InputError(
                f"{source_file}: atom_site[{index}].label_atom_id: "
                f"{describe(atom_name)} is not a valid atom name matching "
                "^[A-Za-z0-9][A-Za-z0-9_+'*-]{0,3}$"
            )
        type_symbol = row.get("type_symbol")
        if not isinstance(type_symbol, str) or _TYPE_SYMBOL.fullmatch(type_symbol) is None:
            raise InputError(
                f"{source_file}: atom_site[{index}].type_symbol: "
                f"{describe(type_symbol)} is not an element token matching "
                "^[A-Za-z]{1,2}$"
            )
        alt_raw = row.get("label_alt_id")
        alt_id = _clean_alt(alt_raw)
        if alt_id is None:
            raise InputError(
                f"{source_file}: atom_site[{index}].label_alt_id: "
                f"{describe(alt_raw)} is not ?, . or a single [A-Za-z0-9] character"
            )
        seq_token = row.get("label_seq_id")
        if (
            not isinstance(seq_token, str)
            or _LABEL_SEQ_ID.fullmatch(seq_token) is None
            or int(seq_token) < 1
        ):
            raise InputError(
                f"{source_file}: atom_site[{index}].label_seq_id: "
                f"{describe(seq_token)} is not an integer >= 1 matching ^[0-9]{{1,9}}$"
            )
        entity_seq_id = int(seq_token)
        auth_token = row.get("auth_seq_id")
        if not isinstance(auth_token, str) or _AUTH_SEQ_ID.fullmatch(auth_token) is None:
            raise InputError(
                f"{source_file}: atom_site[{index}].auth_seq_id: "
                f"{describe(auth_token)} is not an integer token matching ^-?[0-9]{{1,9}}$"
            )
        auth_seq_num = int(auth_token)
        ins_raw = row.get("pdbx_pdb_ins_code")
        ins_code = _clean_ins(ins_raw)
        if ins_code is None:
            raise InputError(
                f"{source_file}: atom_site[{index}].pdbx_PDB_ins_code: "
                f"{describe(ins_raw)} is not ?, . or a single ASCII letter"
            )
        comp_id = row.get("label_comp_id")
        if not isinstance(comp_id, str) or _COMP_ID.fullmatch(comp_id) is None:
            raise InputError(
                f"{source_file}: atom_site[{index}].label_comp_id: "
                f"{describe(comp_id)} is not a component ID matching ^[A-Z0-9]{{2,8}}$"
            )

        locator = (label_asym_id, entity_seq_id)
        existing = residues.get(locator)
        if existing is None:
            existing = {
                "label_asym_id": label_asym_id,
                "entity_seq_id": entity_seq_id,
                "residue": comp_id,
                "auth_seq_num": auth_seq_num,
                "ins_code": ins_code,
                "seen_atoms": set(),
                "heavy_atoms": set(),
            }
            residues[locator] = existing
        else:
            for field, stored, observed in (
                ("comp_id", existing["residue"], comp_id),
                ("auth_seq_num", existing["auth_seq_num"], auth_seq_num),
                ("ins_code", existing["ins_code"], ins_code),
            ):
                if stored != observed:
                    raise InputError(
                        f"{source_file}: atom_site[{index}]: residue "
                        f"{describe(locator)} has conflicting {field} values "
                        f"{describe(stored)} and {describe(observed)}"
                    )

        atom_key = (atom_name, alt_id)
        if atom_key in existing["seen_atoms"]:
            raise InputError(
                f"{source_file}: atom_site[{index}]: duplicate atom row "
                f"(atom_name={describe(atom_name)}, alt_id={describe(alt_id)}) in "
                f"residue {describe(locator)}"
            )
        existing["seen_atoms"].add(atom_key)
        if type_symbol.upper() not in ("H", "D"):
            existing["heavy_atoms"].add(atom_key)

    return residues, nonprotein_info


def _rule_failure_text(error: InputError) -> str:
    text = error.message
    if error.details:
        text += ": " + "; ".join(error.details)
    return text


def _numeric_problems(raw: Any) -> list[str]:
    """Run both numeric guards and render list positions with [index] notation."""
    number_issues: list[str] = []
    for item in number_problems(raw, ("candidate",)):
        location, sep, rest = item.partition(": ")
        location = re.sub(r"\.(\d+)(?=\.|$)", r"[\1]", location)
        number_issues.append(f"{location}{sep}{rest}")
    return number_issues + oversized_numbers(raw, "candidate")


def _load_residue_rule(
    domain: str,
    ref: Mapping[str, Any] | None,
    rule_bytes: Mapping[Any, Any],
) -> tuple[dict[str, Any] | None, str | None, str | None]:
    """Load one bound residue rule bundle as (document, code, message) or its error."""
    if ref is None:
        return None, None, None
    rule_id = describe(ref["rule_id"])
    rule_version = describe(ref["rule_version"])
    key = (ref["rule_id"], ref["rule_version"])
    payload = rule_bytes.get(key) if isinstance(rule_bytes, Mapping) else None
    if (
        payload is None
        or (isinstance(payload, bytes) and not payload.strip())
    ):
        return None, "residue_rule_missing", (
            f"{domain}: offline rule bytes for rule_id {rule_id} rule_version "
            f"{rule_version} are missing or blank"
        )
    if not isinstance(payload, bytes):
        return None, "residue_rule_invalid", (
            f"{domain}: offline rule payload for {describe(key)} must be bytes; "
            f"got {type(payload).__name__}"
        )
    digest = hashlib.sha256(payload).hexdigest()
    if digest != ref["content_sha256"]:
        return None, "residue_rule_hash_mismatch", (
            f"{domain}: offline rule bytes for {describe(key)} have sha256 "
            f"{describe(digest)}, the protocol binds {describe(ref['content_sha256'])}"
        )

    where = f"rule_bytes[{describe(key)}]"
    try:
        document = decode_object(payload, where)
    except InputError as error:
        return None, "residue_rule_invalid", (
            f"{domain}: offline rule bytes for {describe(key)} are not a strict JSON "
            f"object: {_rule_failure_text(error)}"
        )
    except RecursionError:
        return None, "residue_rule_invalid", (
            f"{domain}: offline rule document for {describe(key)} exceeds nesting depth"
        )

    try:
        numeric = oversized_numbers(document, where)
    except RecursionError:
        return None, "residue_rule_invalid", (
            f"{domain}: offline rule document for {describe(key)} exceeds nesting depth"
        )
    if numeric:
        return None, "residue_rule_invalid", (
            f"{domain}: offline rule document for {describe(key)} has oversized "
            f"numbers: {'; '.join(numeric)}"
        )

    try:
        validate_document(document, RULE_SCHEMA_NAME, where)
    except ConfigError as error:
        return None, "residue_rule_invalid", (
            f"{domain}: offline rule document for {describe(key)} does not match "
            f"{RULE_SCHEMA_NAME}.schema.json: {'; '.join(error.details)}"
        )
    except RecursionError:
        return None, "residue_rule_invalid", (
            f"{domain}: offline rule document for {describe(key)} exceeds nesting depth"
        )

    mismatches: list[str] = []
    for field, expected in (
        ("rule_id", ref["rule_id"]),
        ("rule_version", ref["rule_version"]),
        ("domain", domain),
    ):
        observed = document[field]
        if observed != expected:
            mismatches.append(
                f"{field} expected {describe(expected)} observed {describe(observed)}"
            )
    if mismatches:
        return None, "residue_rule_invalid", (
            f"{domain}: offline rule document identity mismatch for "
            f"{describe(key)}: " + "; ".join(mismatches)
        )

    comp_counts = Counter(entry["comp_id"] for entry in document["comp_id_rules"])
    duplicate_comp_ids = sorted(
        comp_id for comp_id, count in comp_counts.items() if count > 1
    )
    locator_counts = Counter(
        (entry["label_asym_id"], entry["entity_seq_id"])
        for entry in document["instance_rules"]
    )
    duplicate_locators = sorted(
        locator for locator, count in locator_counts.items() if count > 1
    )
    template_counts = Counter(
        entry["template_id"] for entry in document["templates"]
    )
    duplicate_templates = sorted(
        template_id
        for template_id, count in template_counts.items()
        if count > 1
    )
    if duplicate_comp_ids or duplicate_locators or duplicate_templates:
        parts: list[str] = []
        if duplicate_comp_ids:
            parts.append(f"duplicate comp_id_rules comp_id {describe(duplicate_comp_ids)}")
        if duplicate_locators:
            parts.append(
                f"duplicate instance_rules locator {describe(duplicate_locators)}"
            )
        if duplicate_templates:
            parts.append(f"duplicate templates template_id {describe(duplicate_templates)}")
        return None, "residue_rule_duplicate", (
            f"{domain}: offline rule document for {describe(key)} has "
            + "; ".join(parts)
        )
    return document, None, None


def _rule_indexes(
    document: Mapping[str, Any] | None,
) -> tuple[
    dict[tuple[str, int], dict[str, Any]],
    dict[str, dict[str, Any]],
    dict[str, dict[str, Any]],
]:
    if document is None:
        return {}, {}, {}
    inst_index = {
        (entry["label_asym_id"], entry["entity_seq_id"]): entry
        for entry in document["instance_rules"]
    }
    comp_index = {
        entry["comp_id"]: entry for entry in document["comp_id_rules"]
    }
    template_index = {
        entry["template_id"]: entry for entry in document["templates"]
    }
    return inst_index, comp_index, template_index


def _matching_instance(
    inst_index: Mapping[tuple[str, int], Mapping[str, Any]],
    locator: tuple[str, int],
    comp_id: str,
) -> Mapping[str, Any] | None:
    entry = inst_index.get(locator)
    if entry is not None and entry["comp_id"] != comp_id:
        return None
    return entry


def _finished(
    record: dict[str, Any], problems: list[str], location: str
) -> ResidueDecisions:
    try:
        validate_document(record, SCHEMA_NAME, location)
    except ConfigError as error:
        raise InputError(error.message, details=error.details) from error
    semantic = residue_decision_problems(record)
    if semantic:
        raise InputError(
            "residue decisions record fails its semantic guards",
            details=semantic,
        )
    prefixed = {
        f"{location}: {problem.encode('utf-8', errors='backslashreplace').decode('utf-8')}"
        for problem in problems
    }
    return ResidueDecisions(record=record, problems=tuple(sorted(prefixed)))


def _base_record(
    *,
    upstream_record: Mapping[str, Any],
    identity: str,
    receptor_policy: Mapping[str, Any],
) -> dict[str, Any]:
    return {
        "schema_version": "1.0",
        "receptor_id": upstream_record["receptor_id"],
        "pdb_id": upstream_record["pdb_id"],
        "assembly_id": upstream_record["assembly_id"],
        "protocol_id": identity,
        "status": "blocked",
        "source": copy.deepcopy(upstream_record["source"]),
        "retained_protein_chains": copy.deepcopy(
            upstream_record["retained_protein_chains"]
        ),
        "component_decisions": copy.deepcopy(upstream_record["component_decisions"]),
        "rule_references": {
            "alternate_location": copy.deepcopy(
                receptor_policy["alternate_location_rule"]
            ),
            "modified_residue": copy.deepcopy(receptor_policy["modified_residue_rule"]),
            "protonation": copy.deepcopy(receptor_policy["protonation_rule"]),
        },
        "alternate_conformer_decisions": [],
        "missing_atom_residues": [],
        "nonstandard_residue_decisions": [],
        "protonation_assignments": [],
        "cofactor_templates": [],
        "reason_codes": [],
    }


def _add_source_conditions(
    source: Mapping[str, Any],
    retained: list[Mapping[str, Any]],
    problem_codes: set[str],
    problems: list[str],
) -> None:
    """Maintain the three Schema iff code conditions and their diagnostic texts."""
    if source["model_count"] >= 2:
        problem_codes.add("multiple_models")
        problems.append(
            f"source.model_count: multiple models observed ({source['model_count']})"
        )
    if source["requires_symmetry_expansion"] is True:
        problem_codes.add("symmetry_expansion_required")
        problems.append(
            "source.requires_symmetry_expansion: symmetry expansion is required"
        )
    if not retained:
        problem_codes.add("no_retained_protein_chain")
        problems.append("retained_protein_chains: no protein instance is retained")


def _decide_altloc(
    residue: Mapping[str, Any],
    heavy_atoms: set[tuple[str, str]],
    *,
    all_altloc_ids: list[str],
    alt_doc: Mapping[str, Any] | None,
    alt_inst_index: Mapping[tuple[str, int], Mapping[str, Any]],
    alt_err_code: str | None,
    alt_ref: Mapping[str, Any] | None,
) -> tuple[bool, set[str], dict[str, Any] | None, str | None]:
    """Return (proceed, selected_heavy, altloc_row, problem_reason)."""
    altloc_ids = all_altloc_ids
    count = len(altloc_ids)
    if count == 0:
        selected_heavy = {name for name, _ in heavy_atoms}
        return True, selected_heavy, None, None
    if count == 1:
        return (
            False,
            set(),
            None,
            f"single non-blank altloc {altloc_ids[0]} is degenerate without two or more "
            "observed conformers",
        )

    locator = (residue["label_asym_id"], residue["entity_seq_id"])
    comp_id = residue["residue"]
    base = {
        "label_asym_id": locator[0],
        "entity_seq_id": locator[1],
        "auth_seq_num": residue["auth_seq_num"],
        "ins_code": residue["ins_code"],
        "residue": comp_id,
        "altloc_ids": altloc_ids,
    }
    entry = _matching_instance(alt_inst_index, locator, comp_id) if alt_doc is not None else None
    if entry is not None:
        selected = entry["selected_altloc"]
        if selected in altloc_ids:
            assert alt_ref is not None
            row = {
                **base,
                "selection": "selected",
                "selected_altloc": selected,
                "basis": (
                    f"explicit_per_residue offline rule {alt_ref['rule_id']} "
                    f"({alt_ref['rule_version']})"
                ),
            }
            selected_heavy = {
                name for name, aid in heavy_atoms if aid in ("", selected)
            }
            return True, selected_heavy, row, None
        basis = "selected_altloc is not in observed altloc_ids"
    elif alt_err_code is not None:
        basis = f"alternate_location offline rule unavailable ({alt_err_code})"
    else:
        basis = "no explicit_per_residue altloc rule covers this residue"
    row = {**base, "selection": "unresolved", "selected_altloc": None, "basis": basis}
    return False, set(), row, basis


def _decide_protonation(
    *,
    base: Mapping[str, Any],
    locator: tuple[str, int],
    comp_id: str,
    is_req: bool,
    selected_heavy: set[str],
    protonation_policy: str,
    prot_doc: Mapping[str, Any] | None,
    prot_inst_index: Mapping[tuple[str, int], Mapping[str, Any]],
    prot_comp_index: Mapping[str, Mapping[str, Any]],
    prot_templates: Mapping[str, Mapping[str, Any]],
) -> tuple[dict[str, Any] | None, set[str], str | None]:
    """Return (assignment_row, extra_missing, unavailable_reason_to_report)."""
    entry: Mapping[str, Any] | None = None
    if prot_doc is not None:
        entry = _matching_instance(prot_inst_index, locator, comp_id)
        if entry is None and protonation_policy == "locked_template_map":
            entry = prot_comp_index.get(comp_id)

    extra_missing: set[str] = set()
    miss_reason: str | None = None
    if entry is not None:
        template_id = entry["template"]
        catalog = prot_templates.get(template_id)
        if catalog is None:
            miss_reason = f"template {template_id} is not in the rule templates catalog"
        elif catalog["comp_id"] != comp_id:
            miss_reason = (
                f"template {template_id} comp_id {catalog['comp_id']} does not match "
                f"residue {comp_id}"
            )
        else:
            tmiss = set(catalog["heavy_atoms"]) - selected_heavy
            if not tmiss:
                row = {
                    **base,
                    "template": template_id,
                    "basis": f"{protonation_policy} offline template {template_id}",
                }
                return row, extra_missing, None
            extra_missing.update(tmiss)
            miss_reason = (
                f"template {template_id} lacks heavy atoms {', '.join(sorted(tmiss))}"
            )
    elif prot_doc is None:
        miss_reason = "protonation offline rule bundle is unavailable"
    else:
        miss_reason = f"no {protonation_policy} offline rule covers this residue"

    if miss_reason is not None and (is_req or entry is not None):
        return None, extra_missing, miss_reason
    return None, extra_missing, None


def _decide_nonstandard(
    *,
    base: Mapping[str, Any],
    locator: tuple[str, int],
    comp_id: str,
    selected_heavy: set[str],
    modified_policy: str,
    mod_doc: Mapping[str, Any] | None,
    mod_err_code: str | None,
    mod_inst_index: Mapping[tuple[str, int], Mapping[str, Any]],
    mod_comp_index: Mapping[str, Mapping[str, Any]],
    mod_templates: Mapping[str, Mapping[str, Any]],
) -> tuple[dict[str, Any], set[str]]:
    if modified_policy == "block":
        row = {
            **base,
            "decision": "blocked",
            "template": None,
            "basis": "modified_residue_policy=block",
        }
        return row, set()

    entry: Mapping[str, Any] | None = None
    if mod_doc is not None:
        entry = _matching_instance(mod_inst_index, locator, comp_id)
        if entry is None:
            entry = mod_comp_index.get(comp_id)

    extra_missing: set[str] = set()
    if mod_doc is None:
        basis = f"modified_residue offline rule unavailable ({mod_err_code})"
    elif entry is None:
        basis = "no explicit_template_only offline rule covers this nonstandard residue"
    else:
        template_id = entry["template"]
        catalog = mod_templates.get(template_id)
        if catalog is None:
            basis = (
                f"template {template_id} is not in the modified_residue rule "
                "templates catalog"
            )
        elif catalog["comp_id"] != comp_id:
            basis = (
                f"template {template_id} comp_id {catalog['comp_id']} does not match "
                f"residue {comp_id}"
            )
        else:
            tmiss = set(catalog["heavy_atoms"]) - selected_heavy
            if not tmiss:
                row = {
                    **base,
                    "decision": "templated",
                    "template": template_id,
                    "basis": f"explicit_template_only offline template {template_id}",
                }
                return row, extra_missing
            extra_missing.update(tmiss)
            basis = (
                f"offline template {template_id} is missing required heavy atoms: "
                f"{', '.join(sorted(tmiss))}"
            )
    return {**base, "decision": "blocked", "template": None, "basis": basis}, extra_missing


def _cofactor_template_name(
    row: Mapping[str, Any],
    *,
    cofactor_policy: str,
    receptor_policy: Mapping[str, Any],
    rule_bytes: Mapping[Any, Any],
) -> tuple[str | None, dict[str, Any] | None]:
    if cofactor_policy != "explicit_per_component":
        return None, None
    cof_ref = receptor_policy["component_rules"]["cofactor"]
    rule_ref = copy.deepcopy(cof_ref)
    document, failure = _load_rule("cofactor", cof_ref, rule_bytes)
    if failure is not None or document is None:
        return None, rule_ref
    locator = (
        row["label_asym_id"],
        row["auth_asym_id"],
        row["auth_seq_num"],
        row["ins_code"],
    )
    inst_index = {
        (
            entry["label_asym_id"],
            entry["auth_asym_id"],
            entry["auth_seq_num"],
            entry["ins_code"],
        ): entry
        for entry in document["instance_rules"]
    }
    comp_index = {entry["comp_id"]: entry for entry in document["comp_id_rules"]}
    entry = inst_index.get(locator)
    if entry is not None and entry["comp_id"] != row["comp_id"]:
        entry = None
    if entry is None:
        entry = comp_index.get(row["comp_id"])
    return (entry["template"] if entry is not None else None), rule_ref


def decide_residues(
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
    declared_chains: Sequence[Mapping[str, str]] | None = None,
) -> ResidueDecisions:
    """Decide residue-level policies from frozen inputs and bound offline rule bytes.

    The protocol and supported receptor policies are checked before any I/O.  Upstream
    M3.4.3 component decisions are fully replayed against ``component_candidate``; a
    blocked upstream record propagates to a schema-valid blocked residue record.  Missing
    heavy atoms always produce ``decision='blocked'`` rows under Q7.  Nothing is written.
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
    upstream = replay_component_decisions(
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
    location = f"residues[{receptor_id}/{upstream.record['assembly_id']}]"
    record = _base_record(
        upstream_record=upstream.record,
        identity=identity,
        receptor_policy=receptor_policy,
    )
    source = record["source"]
    retained = record["retained_protein_chains"]

    if upstream.status == "blocked":
        problem_codes = {"component_decision_blocked"}
        problems = [
            f"upstream component decision problem: {problem}"
            for problem in upstream.problems
        ] or ["upstream component decisions are blocked"]
        _add_source_conditions(source, retained, problem_codes, problems)
        record["status"] = "blocked"
        record["reason_codes"] = sorted(problem_codes)
        return _finished(record, problems, location)

    block = _structure_block(
        directory, pdb_id, accession, source
    )
    retained_labels = {row["label_asym_id"] for row in retained}
    source_file = source["structure_file"]["file"]
    residues, nonprotein_info = _scan_atom_site(block, retained_labels, source_file)

    seq_by_chain: dict[str, list[int]] = defaultdict(list)
    for label, seq_id in residues:
        seq_by_chain[label].append(seq_id)
    termini: set[tuple[str, int]] = set()
    for label, seq_ids in seq_by_chain.items():
        termini.add((label, min(seq_ids)))
        termini.add((label, max(seq_ids)))

    problem_codes: set[str] = set()
    problems: list[str] = []

    rule_refs = {
        "alternate_location": receptor_policy["alternate_location_rule"],
        "protonation": receptor_policy["protonation_rule"],
        "modified_residue": receptor_policy["modified_residue_rule"],
    }
    loaded_rules: dict[str, tuple[dict[str, Any] | None, str | None]] = {}
    for domain in ("alternate_location", "protonation", "modified_residue"):
        document, code, message = _load_residue_rule(
            domain, rule_refs[domain], rule_bytes
        )
        loaded_rules[domain] = (document, code)
        if code is not None and message is not None:
            problem_codes.add(code)
            problems.append(message)

    alt_doc, alt_err_code = loaded_rules["alternate_location"]
    prot_doc, _ = loaded_rules["protonation"]
    mod_doc, mod_err_code = loaded_rules["modified_residue"]
    alt_inst_index, _, _ = _rule_indexes(alt_doc)
    prot_inst_index, prot_comp_index, prot_templates = _rule_indexes(prot_doc)
    mod_inst_index, mod_comp_index, mod_templates = _rule_indexes(mod_doc)

    alt_ref = rule_refs["alternate_location"]
    protonation_policy = receptor_policy["protonation_policy"]
    modified_policy = receptor_policy["modified_residue_policy"]

    altloc_rows: list[dict[str, Any]] = []
    missing_rows: list[dict[str, Any]] = []
    nonstandard_rows: list[dict[str, Any]] = []
    protonation_rows: list[dict[str, Any]] = []

    for locator in sorted(residues):
        label_asym_id, entity_seq_id = locator
        residue = residues[locator]
        comp_id = residue["residue"]
        heavy_atoms: set[tuple[str, str]] = residue["heavy_atoms"]
        all_altloc_ids = sorted({aid for _, aid in residue["seen_atoms"] if aid != ""})
        missing_set: set[str] = set()
        res_label = f"residue {describe(locator)} ({comp_id})"

        proceed, selected_heavy, alt_row, alt_reason = _decide_altloc(
            residue,
            heavy_atoms,
            all_altloc_ids=all_altloc_ids,
            alt_doc=alt_doc,
            alt_inst_index=alt_inst_index,
            alt_err_code=alt_err_code,
            alt_ref=alt_ref,
        )
        if alt_row is not None:
            altloc_rows.append(alt_row)
        is_req_prot = comp_id in _PROTONATION_REQUIRED or locator in termini
        if not proceed:
            problem_codes.add("unresolved_alternate_conformer")
            problems.append(f"{res_label}: alternate conformer unresolved: {alt_reason}")
            if is_req_prot:
                problem_codes.add("protonation_template_unavailable")
                problems.append(
                    f"{res_label}: required protonation target cannot be assigned "
                    "while its alternate conformer is unresolved"
                )
            continue

        if comp_id in _STANDARD_SIDE:
            required = set(_BACKBONE) | set(_STANDARD_SIDE[comp_id])
            missing_set |= required - selected_heavy

        base = {
            "label_asym_id": label_asym_id,
            "entity_seq_id": entity_seq_id,
            "auth_seq_num": residue["auth_seq_num"],
            "ins_code": residue["ins_code"],
            "residue": comp_id,
        }

        prot_row, prot_missing, prot_miss_reason = _decide_protonation(
            base=base,
            locator=locator,
            comp_id=comp_id,
            is_req=is_req_prot,
            selected_heavy=selected_heavy,
            protonation_policy=protonation_policy,
            prot_doc=prot_doc,
            prot_inst_index=prot_inst_index,
            prot_comp_index=prot_comp_index,
            prot_templates=prot_templates,
        )
        missing_set |= prot_missing
        if prot_row is not None:
            protonation_rows.append(prot_row)
        elif prot_miss_reason is not None:
            problem_codes.add("protonation_template_unavailable")
            problems.append(
                f"{res_label}: protonation template unavailable ({prot_miss_reason})"
            )

        if comp_id not in _STANDARD_SIDE:
            mod_row, mod_missing = _decide_nonstandard(
                base=base,
                locator=locator,
                comp_id=comp_id,
                selected_heavy=selected_heavy,
                modified_policy=modified_policy,
                mod_doc=mod_doc,
                mod_err_code=mod_err_code,
                mod_inst_index=mod_inst_index,
                mod_comp_index=mod_comp_index,
                mod_templates=mod_templates,
            )
            nonstandard_rows.append(mod_row)
            missing_set |= mod_missing
            if mod_row["decision"] == "blocked":
                problem_codes.add("nonstandard_residue_blocked")
                problems.append(
                    f"{res_label}: nonstandard residue blocked ({mod_row['basis']})"
                )

        if missing_set:
            missing_atoms = sorted(missing_set)
            reason = (
                "missing heavy atoms under block policy: " + ", ".join(missing_atoms)
            )
            missing_rows.append(
                {
                    **base,
                    "missing_atoms": missing_atoms,
                    "decision": "blocked",
                    "reason": reason,
                }
            )
            problem_codes.add("missing_atom_residue_blocked")
            problems.append(f"{res_label}: {reason}")

    cofactor_policy = receptor_policy["cofactor_policy"]
    cofactor_rows: list[dict[str, Any]] = []
    kept_cofactors = [
        row
        for row in record["component_decisions"]["cofactor"]
        if row["decision"] == "kept"
    ]
    kept_cofactors.sort(
        key=lambda row: (
            row["label_asym_id"],
            row["auth_asym_id"],
            row["auth_seq_num"],
            row["ins_code"],
        )
    )
    for row in kept_cofactors:
        template_name, cof_rule_ref = _cofactor_template_name(
            row,
            cofactor_policy=cofactor_policy,
            receptor_policy=receptor_policy,
            rule_bytes=rule_bytes,
        )
        occ_key = (
            row["label_asym_id"],
            row["auth_asym_id"],
            row["auth_seq_num"],
            row["ins_code"],
        )
        occ_info = nonprotein_info.get(occ_key, {"heavy": set(), "altloc_ids": set()})
        observed_heavy = occ_info["heavy"]
        cofactor_altloc_ids = sorted(occ_info["altloc_ids"])
        catalog = (
            prot_templates.get(template_name)
            if template_name is not None and prot_doc is not None
            else None
        )
        cof_base = {
            "comp_id": row["comp_id"],
            "label_asym_id": row["label_asym_id"],
            "auth_asym_id": row["auth_asym_id"],
            "auth_seq_num": row["auth_seq_num"],
            "ins_code": row["ins_code"],
            "rule": cof_rule_ref,
        }
        if (
            template_name is not None
            and catalog is not None
            and catalog["comp_id"] == row["comp_id"]
            and not cofactor_altloc_ids
            and set(catalog["heavy_atoms"]) <= observed_heavy
        ):
            cofactor_rows.append(
                {
                    **cof_base,
                    "decision": "templated",
                    "template": template_name,
                }
            )
        else:
            cofactor_rows.append(
                {**cof_base, "decision": "blocked", "template": None}
            )
            problem_codes.add("cofactor_template_unavailable")
            cof_label = describe(
                (
                    row["label_asym_id"],
                    row["auth_seq_num"],
                    row["ins_code"],
                    row["comp_id"],
                )
            )
            detail = f"declared template {describe(template_name)}"
            if cofactor_altloc_ids:
                detail += (
                    f"; cofactor has unresolved altloc labels {describe(cofactor_altloc_ids)}"
                )
            problems.append(f"cofactor {cof_label}: offline template unavailable ({detail})")

    _add_source_conditions(source, retained, problem_codes, problems)
    record["alternate_conformer_decisions"] = sorted(
        altloc_rows, key=lambda row: (row["label_asym_id"], row["entity_seq_id"])
    )
    record["missing_atom_residues"] = sorted(
        missing_rows, key=lambda row: (row["label_asym_id"], row["entity_seq_id"])
    )
    record["nonstandard_residue_decisions"] = sorted(
        nonstandard_rows, key=lambda row: (row["label_asym_id"], row["entity_seq_id"])
    )
    record["protonation_assignments"] = sorted(
        protonation_rows, key=lambda row: (row["label_asym_id"], row["entity_seq_id"])
    )
    record["cofactor_templates"] = sorted(
        cofactor_rows,
        key=lambda row: (
            row["label_asym_id"],
            row["auth_asym_id"],
            row["auth_seq_num"],
            row["ins_code"],
        ),
    )
    reason_codes = sorted(set(problem_codes))
    record["reason_codes"] = reason_codes
    record["status"] = "decided" if not reason_codes else "blocked"
    return _finished(record, problems, location)


def decide_admitted_residues(
    directory,
    admission: G10Admission,
    *,
    pair_id: str,
    receptor_id: str,
    protocol: Mapping[str, Any],
    rule_bytes: Mapping[tuple[str, str], bytes],
    component_classes: Mapping[str, str],
    component_candidate: Any,
    declared_chains: Sequence[Mapping[str, str]] | None = None,
) -> ResidueDecisions:
    """Decide residues for one already included G10 admission entry."""
    if not isinstance(admission, G10Admission):
        raise InputError("admission must be a G10Admission")
    entry = admission.require_included(pair_id, receptor_id)
    return decide_residues(
        directory,
        pdb_id=entry["pdb_id"],
        accession=entry["target_uniprot"],
        assembly_id=entry["assembly_id"],
        receptor_id=entry["receptor_id"],
        protocol=protocol,
        rule_bytes=rule_bytes,
        component_classes=component_classes,
        control_comp_id=entry["control_comp_id"],
        control_label_asym_id=entry["control_label_asym_id"],
        component_candidate=component_candidate,
        declared_chains=declared_chains,
    )


def replay_residue_decisions(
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
    candidate: Any,
    declared_chains: Sequence[Mapping[str, str]] | None = None,
) -> ResidueDecisions:
    """Recompute residue decisions and reject a candidate that differs from replay.

    ``candidate`` is either a :class:`ResidueDecisions` value or its record mapping.
    Nothing in the candidate is trusted: the expected record is computed from the
    frozen structure, protocol and exact rule bytes without reading ``candidate`` first,
    then compared leaf by leaf using canonical JSON so ``True``/``1`` and ``1``/``1.0``
    never compare equal.  A matching candidate returns ``expected``.
    """
    expected = decide_residues(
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
        declared_chains=declared_chains,
    )
    problems: list[str] = []
    if isinstance(candidate, ResidueDecisions):
        raw = getattr(candidate, "record", None)
        if not isinstance(raw, Mapping):
            raise InputError(
                "candidate.record: expected a residue decisions record mapping",
                details=[f"candidate.record: got {type(raw).__name__}"],
            )
        try:
            candidate_status = candidate.status
        except (KeyError, TypeError):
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
    elif isinstance(candidate, Mapping):
        raw = candidate
    else:
        raise InputError(
            "candidate: expected a ResidueDecisions value or a residue decisions "
            "record mapping",
            details=[f"candidate: got {type(candidate).__name__}"],
        )

    try:
        raw = _candidate_tree(raw)
        numeric = sorted(
            set(_numeric_problems(raw))
        )
    except RecursionError as error:
        raise InputError("candidate: cyclic or excessively nested record") from error
    if numeric:
        raise InputError(
            "candidate residue decisions contain invalid numeric values",
            details=numeric,
        )
    try:
        validate_document(raw, SCHEMA_NAME, "candidate")
    except ConfigError as error:
        raise InputError(error.message, details=error.details) from error
    except RecursionError as error:
        raise InputError("candidate: cyclic or excessively nested record") from error

    problems.extend(residue_decision_problems(raw))
    try:
        differences = _record_differences(expected.record, raw, "candidate")
    except RecursionError as error:
        raise InputError("candidate: cyclic or excessively nested record") from error
    problems.extend(_capped_differences(differences, "candidate"))
    combined = sorted(set(problems))
    if combined:
        raise InputError(
            "candidate residue decisions do not match full replay from frozen "
            "structure, protocol and rule bytes",
            details=combined,
        )
    return expected


__all__ = [
    "RESIDUE_REASON_CODES",
    "RESIDUE_WANTED",
    "ResidueDecisions",
    "decide_admitted_residues",
    "decide_residues",
    "replay_residue_decisions",
    "residue_decision_problems",
]
