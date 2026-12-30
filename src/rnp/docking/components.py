"""Per-instance component disposition decisions and full replay (M3.4.3).

This module reads only one frozen acquisition already verified by
:func:`rnp.receptors.frozen.open_acquisition` through
:func:`rnp.docking.assembly.enumerate_assembly`, classifies non-native component occurrences
from the caller's ``component_classes`` mapping, separates the declared native control, and
applies the locked protocol's component policy to each component class.  For an
``explicit_per_component`` class it verifies the exact offline rule bytes bound by the
protocol (SHA-256 and strict JSON decoding) and applies comp_id and per-instance rules
without guessing any chemical classification.  It writes no files, imports neither Meeko
nor RDKit, and claims no preparation, binding or validation.
"""

from __future__ import annotations

import copy
import hashlib
import json
import re
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from ..config import validate_document
from ..errors import ConfigError, InputError, describe
from ..receptors.frozen import open_acquisition
from ..receptors.mmcif import MmcifError, read_mmcf
from ..strict_json import decode_object, number_problems
from ._component_decisions import component_decision_problems
from ._numbers import oversized_numbers
from .admission import G10Admission
from .assembly import ASSEMBLY_WANTED, enumerate_assembly
from .protocol import validate_protocol

SCHEMA_NAME = "dock_component_decisions"
RULE_SCHEMA_NAME = "dock_component_rule"

COMPONENT_CATEGORIES = ("water", "metal", "cofactor", "native_control", "other_ligand")
NON_NATIVE_CATEGORIES = ("water", "metal", "cofactor", "other_ligand")

COMPONENT_REASON_CODES = (
    "assembly_blocked",
    "component_decision_blocked",
    "component_rule_coverage_missing",
    "component_rule_duplicate",
    "component_rule_hash_mismatch",
    "component_rule_invalid",
    "component_rule_missing",
    "critical_cofactor_unexpressed",
    "multiple_models",
    "native_control_absent",
    "no_retained_protein_chain",
    "symmetry_expansion_required",
)

#: The mmCIF categories and tags read for component decisions.  The reader lower-cases
#: parsed tags, so :data:`_READING_WANTED` adapts these public spellings to it.
COMPONENT_WANTED: Mapping[str, tuple[str, ...]] = {
    category: tuple(tags) for category, tags in ASSEMBLY_WANTED.items()
}
COMPONENT_WANTED["atom_site"] = (
    *COMPONENT_WANTED["atom_site"],
    "auth_seq_id",
    "pdbx_PDB_ins_code",
)
_READING_WANTED = {
    category: tuple(tag.lower() for tag in tags)
    for category, tags in COMPONENT_WANTED.items()
}

#: Leaf differences reported per replayed record before a deterministic count line is added.
MAX_LEAF_DIFFERENCES = 50

#: Maximum characters of one rendered leaf difference value.
_CLIP = 120

_RECEPTOR_ID = re.compile(r"^REC-[0-9a-f]{12}\Z")
_CHAIN_LABEL = re.compile(r"^[A-Za-z0-9]+\Z")
_AUTH_SEQ_ID = re.compile(r"^-?[0-9]{1,9}\Z")
_INS_CODE = re.compile(r"^[A-Za-z]\Z")


@dataclass(frozen=True)
class ComponentDecisions:
    """A schema-valid component decisions record and its deterministic problems."""

    record: dict[str, Any]
    problems: tuple[str, ...]

    @property
    def status(self) -> str:
        """The record's ``decided`` or ``blocked`` status."""
        return self.record["status"]


def _known(value: str | None) -> bool:
    return value is not None and bool(value.strip()) and value not in ("?", ".")


def _entry_id(block) -> str | None:
    value = block.value("entry", "id")
    if value is not None:
        return value
    rows = block.rows("entry")
    return rows[0].get("id") if rows else None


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
        if not isinstance(value, str) or _CHAIN_LABEL.fullmatch(value) is None:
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
            if not isinstance(key, str) or _CHAIN_LABEL.fullmatch(key) is None:
                problems.append(
                    f"component_classes: comp_id {_clip(key)} must match ^[A-Za-z0-9]+$"
                )
            if not isinstance(value, str) or value not in NON_NATIVE_CATEGORIES:
                extra = (
                    "; native_control is not a component class"
                    if value == "native_control"
                    else ""
                )
                problems.append(
                    f"component_classes[{_clip(key)}]: category {_clip(value)} must be one of "
                    f"{list(NON_NATIVE_CATEGORIES)}{extra}"
                )
    if problems:
        raise InputError(
            "invalid component decision inputs",
            details=sorted(set(problems)),
        )


def _structure_block(directory, pdb_id: str, accession: str, source: Mapping[str, Any]):
    """Recheck and parse the exact frozen structure bytes for occurrence extraction."""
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
            f"{path}: the mmCIF block is data_{block.name}, not data_{pdb_id}"
        )
    entry_id = _entry_id(block)
    if _known(entry_id) and entry_id.upper() != pdb_id.upper():
        raise InputError(f"{path}: _entry.id is {entry_id!r}, not {pdb_id!r}")
    return block


def _occurrence_key(row: Mapping[str, Any]) -> tuple[str, str, int, str]:
    return (
        row["label_asym_id"],
        row["auth_asym_id"],
        row["auth_seq_num"],
        row["ins_code"],
    )


def _occurrence_text(key: tuple[str, str, int, str]) -> str:
    label, auth, seq, ins = key
    return f"({label!r}, {auth!r}, {seq!r}, {ins!r})"


def _occurrences(
    block, non_protein_labels: set[str], source_file: str
) -> list[dict[str, Any]]:
    """Extract one occurrence per non-protein residue locator from atom_site rows."""
    grouped: dict[tuple[str, str, int, str], dict[str, Any]] = {}
    for index, row in enumerate(block.rows("atom_site"), 1):
        label_asym_id = row.get("label_asym_id")
        if label_asym_id not in non_protein_labels:
            continue
        auth_asym_id = row.get("auth_asym_id")
        if (
            not isinstance(auth_asym_id, str)
            or not _known(auth_asym_id)
            or _CHAIN_LABEL.fullmatch(auth_asym_id) is None
        ):
            raise InputError(
                f"{source_file}: atom_site[{index}].auth_asym_id: {auth_asym_id!r} "
                "is not a valid chain identifier"
            )
        comp_id = row.get("label_comp_id")
        if (
            not isinstance(comp_id, str)
            or not _known(comp_id)
            or _CHAIN_LABEL.fullmatch(comp_id) is None
        ):
            raise InputError(
                f"{source_file}: atom_site[{index}].label_comp_id: {comp_id!r} "
                "is not a valid component identifier"
            )
        seq_token = row.get("auth_seq_id")
        if not isinstance(seq_token, str) or _AUTH_SEQ_ID.fullmatch(seq_token) is None:
            raise InputError(
                f"{source_file}: atom_site[{index}].auth_seq_id: {seq_token!r} "
                "is not an integer token matching ^-?[0-9]{1,9}$"
            )
        auth_seq_num = int(seq_token)
        ins_raw = row.get("pdbx_pdb_ins_code")
        if ins_raw is None or ins_raw in ("?", ".", ""):
            ins_code = ""
        elif isinstance(ins_raw, str) and _INS_CODE.fullmatch(ins_raw) is not None:
            ins_code = ins_raw
        else:
            raise InputError(
                f"{source_file}: atom_site[{index}].pdbx_PDB_ins_code: {ins_raw!r} "
                "is not a single ASCII letter"
            )
        locator = (label_asym_id, auth_asym_id, auth_seq_num, ins_code)
        existing = grouped.get(locator)
        if existing is not None:
            if existing["comp_id"] != comp_id:
                conflicting = sorted({existing["comp_id"], comp_id})
                raise InputError(
                    f"{source_file}: atom_site[{index}]: component occurrence "
                    f"{locator!r} has conflicting comp_id values {conflicting!r}"
                )
            continue
        grouped[locator] = {
            "comp_id": comp_id,
            "label_asym_id": label_asym_id,
            "auth_asym_id": auth_asym_id,
            "auth_seq_num": auth_seq_num,
            "ins_code": ins_code,
        }
    return [grouped[locator] for locator in sorted(grouped)]


def _explicit_row(
    occurrence: Mapping[str, Any],
    *,
    decision: str,
    reason: str,
    policy: str,
    bound_ref: Mapping[str, Any],
) -> dict[str, Any]:
    row = dict(occurrence)
    row["decision"] = decision
    row["reason"] = reason
    row["policy"] = policy
    row["rule"] = copy.deepcopy(dict(bound_ref))
    return row


def _load_rule(
    category: str,
    ref: Mapping[str, Any],
    rule_bytes: Mapping[Any, Any],
) -> tuple[dict[str, Any] | None, tuple[str, str] | None]:
    """Verify one offline rule bundle, returning (document, None) or (None, (code, text))."""
    key = (ref["rule_id"], ref["rule_version"])
    payload = rule_bytes.get(key) if key in rule_bytes else None
    if (
        key not in rule_bytes
        or payload is None
        or (isinstance(payload, bytes) and not payload.strip())
    ):
        return None, (
            "component_rule_missing",
            f"{category}: offline rule bytes for rule_id {ref['rule_id']!r} "
            f"rule_version {ref['rule_version']!r} are missing",
        )
    if not isinstance(payload, bytes):
        return None, (
            "component_rule_invalid",
            f"{category}: offline rule bytes for rule_id {ref['rule_id']!r} "
            f"rule_version {ref['rule_version']!r} must be bytes; "
            f"got {type(payload).__name__}",
        )
    digest = hashlib.sha256(payload).hexdigest()
    if digest != ref["content_sha256"]:
        return None, (
            "component_rule_hash_mismatch",
            f"{category}: offline rule bytes for rule_id {ref['rule_id']!r} "
            f"rule_version {ref['rule_version']!r} have sha256 {digest!r}, "
            f"the protocol binds {ref['content_sha256']!r}",
        )
    where = f"rule_bytes[{key!r}]"
    try:
        document = decode_object(payload, where)
    except InputError as error:
        detail = f"{error.message}"
        if error.details:
            detail += ": " + "; ".join(error.details)
        return None, (
            "component_rule_invalid",
            f"{category}: offline rule bytes for {key!r} are not a strict JSON "
            f"object: {detail}",
        )
    try:
        validate_document(document, RULE_SCHEMA_NAME, where)
    except ConfigError as error:
        details = "; ".join(error.details)
        return None, (
            "component_rule_invalid",
            f"{category}: offline rule document for {key!r} does not match "
            f"{RULE_SCHEMA_NAME}.schema.json: {details}",
        )
    mismatches: list[str] = []
    for field, expected in (
        ("rule_id", ref["rule_id"]),
        ("rule_version", ref["rule_version"]),
        ("category", category),
    ):
        observed = document[field]
        if observed != expected:
            mismatches.append(
                f"{field} expected {expected!r} observed {observed!r}"
            )
    if mismatches:
        return None, (
            "component_rule_invalid",
            f"{category}: offline rule document identity mismatch for {key!r}: "
            + "; ".join(mismatches),
        )
    comp_counts = Counter(
        entry["comp_id"] for entry in document["comp_id_rules"]
    )
    duplicate_comp_ids = sorted(
        comp_id for comp_id, count in comp_counts.items() if count > 1
    )
    locator_counts = Counter(
        (
            entry["label_asym_id"],
            entry["auth_asym_id"],
            entry["auth_seq_num"],
            entry["ins_code"],
        )
        for entry in document["instance_rules"]
    )
    duplicate_locators = sorted(
        locator for locator, count in locator_counts.items() if count > 1
    )
    if duplicate_comp_ids or duplicate_locators:
        parts: list[str] = []
        if duplicate_comp_ids:
            parts.append(
                f"duplicate comp_id_rules comp_id {duplicate_comp_ids!r}"
            )
        if duplicate_locators:
            parts.append(
                f"duplicate instance_rules locator {duplicate_locators!r}"
            )
        return None, (
            "component_rule_duplicate",
            f"{category}: offline rule document for {key!r} has "
            + "; ".join(parts),
        )
    return document, None


def _finished(
    record: dict[str, Any], problems: list[str], location: str
) -> ComponentDecisions:
    try:
        validate_document(record, SCHEMA_NAME, location)
    except ConfigError as error:
        raise InputError(error.message, details=error.details) from error
    semantic = component_decision_problems(record)
    if semantic:
        raise InputError(
            "component decisions record fails its semantic guards",
            details=semantic,
        )
    return ComponentDecisions(
        record=record,
        problems=tuple(sorted(set(problems))),
    )


def decide_components(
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
    declared_chains: Sequence[Mapping[str, str]] | None = None,
) -> ComponentDecisions:
    """Decide every component occurrence of one explicit assembly under one protocol.

    The protocol is validated first and its derived ``protocol_id`` is bound into the
    record.  Non-native component categories come only from ``component_classes`` and the
    native control identity only from ``control_comp_id`` and ``control_label_asym_id``;
    no chemical classification is guessed.  A blocked assembly returns the schema-valid
    blocked record with empty decision arrays and its assembly evidence.  Nothing is
    written to disk and no preparation or binding claim is made.
    """
    identity = validate_protocol(protocol)
    _validate_inputs(
        receptor_id=receptor_id,
        control_comp_id=control_comp_id,
        control_label_asym_id=control_label_asym_id,
        rule_bytes=rule_bytes,
        component_classes=component_classes,
    )
    asm = enumerate_assembly(
        directory,
        pdb_id=pdb_id,
        accession=accession,
        assembly_id=assembly_id,
        protocol=protocol,
        declared_chains=declared_chains,
    )
    location = f"components[{receptor_id}/{assembly_id}]"
    source = {
        "acquisition_id": copy.deepcopy(asm.record["acquisition_id"]),
        "acquisition_record_sha256": copy.deepcopy(
            asm.record["acquisition_record_sha256"]
        ),
        "structure_file": copy.deepcopy(asm.record["structure_file"]),
        "model_count": copy.deepcopy(asm.record["model_count"]),
        "requires_symmetry_expansion": copy.deepcopy(
            asm.record["requires_symmetry_expansion"]
        ),
    }
    retained = copy.deepcopy(asm.record["retained_protein_chains"])
    class_rows = [
        {"comp_id": key, "category": component_classes[key]}
        for key in sorted(component_classes)
    ]
    record: dict[str, Any] = {
        "schema_version": "1.0",
        "receptor_id": receptor_id,
        "pdb_id": pdb_id,
        "assembly_id": assembly_id,
        "protocol_id": identity,
        "status": "blocked" if asm.status == "blocked" else "decided",
        "source": source,
        "native_control_target": {
            "comp_id": control_comp_id,
            "label_asym_id": control_label_asym_id,
        },
        "retained_protein_chains": retained,
        "component_classes": class_rows,
        "component_decisions": {category: [] for category in COMPONENT_CATEGORIES},
        "reason_codes": [],
    }

    if asm.status == "blocked":
        codes = {"assembly_blocked"}
        if source["model_count"] >= 2:
            codes.add("multiple_models")
        if source["requires_symmetry_expansion"] is True:
            codes.add("symmetry_expansion_required")
        if not retained:
            codes.add("no_retained_protein_chain")
        problems = sorted(
            {f"{location}: assembly: {problem}" for problem in asm.problems}
        )
        if not problems:
            problems = [f"{location}: assembly: assembly enumeration is blocked"]
        record["status"] = "blocked"
        record["reason_codes"] = sorted(codes)
        return _finished(record, problems, location)

    block = _structure_block(directory, pdb_id, accession, source)
    non_protein_labels = {
        row["label_asym_id"] for row in asm.record["other_instances"]
    }
    occurrences = _occurrences(
        block,
        non_protein_labels,
        asm.record["structure_file"]["file"],
    )

    native_occs = [
        occ
        for occ in occurrences
        if occ["comp_id"] == control_comp_id
        and occ["label_asym_id"] == control_label_asym_id
    ]
    non_native_occs = [
        occ
        for occ in occurrences
        if not (
            occ["comp_id"] == control_comp_id
            and occ["label_asym_id"] == control_label_asym_id
        )
    ]
    missing_classes = sorted(
        {occ["comp_id"] for occ in non_native_occs} - set(component_classes)
    )
    if missing_classes:
        details = []
        for comp_id in missing_classes:
            labels = sorted(
                {
                    occ["label_asym_id"]
                    for occ in non_native_occs
                    if occ["comp_id"] == comp_id
                }
            )
            details.append(
                f"comp_id {comp_id!r}: observed in label_asym_id {labels!r} is "
                "absent from component_classes"
            )
        raise InputError(
            "unclassified non-native component comp_id values",
            details=details,
        )

    problem_codes: set[str] = set()
    problems: list[str] = []

    native_rows: list[dict[str, Any]] = []
    for occ in native_occs:
        row = dict(occ)
        row["decision"] = "separated"
        row["reason"] = (
            "native control separated from docking receptor and retained separately"
        )
        row["policy"] = "extract_separately"
        row["rule"] = None
        native_rows.append(row)
    if not native_occs:
        problem_codes.add("native_control_absent")
        problems.append(
            "native_control_target: no observed component matches comp_id "
            f"{control_comp_id!r} and label_asym_id {control_label_asym_id!r}"
        )

    by_category: dict[str, list[dict[str, Any]]] = {
        category: [] for category in NON_NATIVE_CATEGORIES
    }
    for occ in non_native_occs:
        by_category[component_classes[occ["comp_id"]]].append(occ)

    component_decisions: dict[str, list[dict[str, Any]]] = {
        "water": [],
        "metal": [],
        "cofactor": [],
        "native_control": native_rows,
        "other_ligand": [],
    }
    receptor_policy = protocol["preparation"]["receptor"]
    for category in NON_NATIVE_CATEGORIES:
        policy = receptor_policy[f"{category}_policy"]
        occs = sorted(by_category[category], key=_occurrence_key)
        if policy == "remove_all":
            for occ in occs:
                row = dict(occ)
                row["decision"] = "removed"
                row["reason"] = (
                    f"{category}_policy=remove_all (self-describing protocol policy)"
                )
                row["policy"] = policy
                row["rule"] = None
                component_decisions[category].append(row)
            continue
        if policy == "retain_all":
            for occ in occs:
                row = dict(occ)
                row["decision"] = "kept"
                row["reason"] = (
                    f"{category}_policy=retain_all (self-describing protocol policy)"
                )
                row["policy"] = policy
                row["rule"] = None
                component_decisions[category].append(row)
            continue
        if policy != "explicit_per_component":
            raise InputError(
                f"unsupported {category}_policy {policy!r} in validated protocol"
            )

        ref = receptor_policy["component_rules"][category]
        bound_ref = {
            "rule_id": ref["rule_id"],
            "rule_version": ref["rule_version"],
            "content_sha256": ref["content_sha256"],
        }
        document, failure = _load_rule(category, ref, rule_bytes)
        if failure is not None:
            code, message = failure
            problem_codes.add(code)
            problems.append(message)
            for occ in occs:
                component_decisions[category].append(
                    _explicit_row(
                        occ,
                        decision="blocked",
                        reason=f"{category} offline rule unusable ({code})",
                        policy=policy,
                        bound_ref=bound_ref,
                    )
                )
            continue

        assert document is not None
        inst_index = {
            (
                entry["label_asym_id"],
                entry["auth_asym_id"],
                entry["auth_seq_num"],
                entry["ins_code"],
            ): entry
            for entry in document["instance_rules"]
        }
        comp_index = {
            entry["comp_id"]: entry for entry in document["comp_id_rules"]
        }
        for occ in occs:
            locator = _occurrence_key(occ)
            entry = inst_index.get(locator)
            if entry is not None and entry["comp_id"] != occ["comp_id"]:
                entry = None
            if entry is None:
                entry = comp_index.get(occ["comp_id"])
            if entry is None:
                component_decisions[category].append(
                    _explicit_row(
                        occ,
                        decision="blocked",
                        reason="no offline rule entry covers this instance",
                        policy=policy,
                        bound_ref=bound_ref,
                    )
                )
                problem_codes.add("component_rule_coverage_missing")
                problems.append(
                    f"{category}: no offline rule entry covers component "
                    f"{occ['comp_id']!r} at occurrence {_occurrence_text(locator)}"
                )
                continue
            decision = entry["decision"]
            reason = entry["reason"]
            if (
                category == "cofactor"
                and entry["critical"] is True
                and entry["template"] is None
            ):
                decision = "blocked"
                reason = (
                    "critical cofactor is not expressible by an offline template"
                )
                problem_codes.add("critical_cofactor_unexpressed")
                problems.append(
                    f"{category}: critical cofactor {occ['comp_id']!r} at "
                    f"occurrence {_occurrence_text(locator)} is not expressible "
                    "by an offline template"
                )
            elif decision == "blocked":
                problems.append(
                    f"{category}: offline rule blocks component "
                    f"{occ['comp_id']!r} at occurrence "
                    f"{_occurrence_text(locator)}: {reason}"
                )
            component_decisions[category].append(
                _explicit_row(
                    occ,
                    decision=decision,
                    reason=reason,
                    policy=policy,
                    bound_ref=bound_ref,
                )
            )

    any_blocked = any(
        row["decision"] == "blocked"
        for category in COMPONENT_CATEGORIES
        for row in component_decisions[category]
    )
    if any_blocked:
        problem_codes.add("component_decision_blocked")
        if not problems:
            problems.append("one or more component decisions are blocked")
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
        problems.append(
            "retained_protein_chains: no assembly protein instance is retained"
        )

    reason_codes = sorted(problem_codes)
    status = "decided" if not reason_codes else "blocked"
    prefixed = sorted(
        {f"{location}: {problem}" for problem in problems}
    )
    record["component_decisions"] = component_decisions
    record["reason_codes"] = reason_codes
    record["status"] = status
    return _finished(record, prefixed, location)


def decide_admitted_components(
    directory,
    admission: G10Admission,
    *,
    pair_id: str,
    receptor_id: str,
    protocol: Mapping[str, Any],
    rule_bytes: Mapping[tuple[str, str], bytes],
    component_classes: Mapping[str, str],
    declared_chains: Sequence[Mapping[str, str]] | None = None,
) -> ComponentDecisions:
    """Decide components for one already included G10 admission entry."""
    if not isinstance(admission, G10Admission):
        raise InputError("admission must be a G10Admission")
    entry = admission.require_included(pair_id, receptor_id)
    return decide_components(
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
        declared_chains=declared_chains,
    )


# --- replay comparison --------------------------------------------------------------------------
def _canonical_json(value: Any) -> str | None:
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


def _clip(value: Any) -> str:
    text = describe(value)
    if len(text) > _CLIP:
        text = text[:_CLIP] + "..."
    return text


def _capped_differences(differences: list[str], path: str) -> list[str]:
    if len(differences) <= MAX_LEAF_DIFFERENCES:
        return differences
    more = len(differences) - MAX_LEAF_DIFFERENCES
    return differences[:MAX_LEAF_DIFFERENCES] + [
        f"{path}: ... ({more} more differences)"
    ]


def _record_differences(expected: Any, actual: Any, path: str) -> list[str]:
    expected_text = _canonical_json(expected)
    actual_text = _canonical_json(actual)
    if (
        expected_text is not None
        and actual_text is not None
        and expected_text == actual_text
    ):
        return []
    if isinstance(expected, Mapping) and isinstance(actual, Mapping):
        expected_by_key = {str(key): key for key in expected}
        actual_by_key = {str(key): key for key in actual}
        differences: list[str] = []
        for key in sorted(set(expected_by_key) | set(actual_by_key)):
            child = f"{path}.{key}"
            if key not in actual_by_key:
                differences.append(f"{child}: missing")
            elif key not in expected_by_key:
                differences.append(f"{child}: unexpected key")
            else:
                differences.extend(
                    _record_differences(
                        expected[expected_by_key[key]],
                        actual[actual_by_key[key]],
                        child,
                    )
                )
        return differences
    if isinstance(expected, (list, tuple)) and isinstance(actual, (list, tuple)):
        differences = []
        if len(expected) != len(actual):
            differences.append(
                f"{path}: expected {len(expected)} item(s), got {len(actual)}"
            )
        for index in range(min(len(expected), len(actual))):
            differences.extend(
                _record_differences(
                    expected[index], actual[index], f"{path}[{index}]"
                )
            )
        return differences
    if expected_text is None or actual_text is None:
        return [
            f"{path}: expected {_clip(expected)}, got {_clip(actual)} "
            "(not canonical JSON)"
        ]
    return [f"{path}: expected {_clip(expected)}, got {_clip(actual)}"]


def _candidate_tree(value: Any) -> Any:
    """Materialize read-only mappings for JSON Schema without coercing keys or numbers."""
    if isinstance(value, Mapping):
        return {key: _candidate_tree(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_candidate_tree(item) for item in value]
    return value


def replay_component_decisions(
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
    declared_chains: Sequence[Mapping[str, str]] | None = None,
    candidate: Any,
) -> ComponentDecisions:
    """Recompute component decisions and reject a candidate that differs from the replay.

    ``candidate`` is either a :class:`ComponentDecisions` value or its record mapping.
    Nothing about the candidate is trusted: decisions are recomputed from the frozen
    structure, the protocol and the exact rule bytes, then compared leaf by leaf using
    canonical JSON so ``True``/``1`` and ``1``/``1.0`` never compare equal.  Any difference
    raises :class:`rnp.errors.InputError` naming the differing paths; a matching candidate
    returns the freshly computed :class:`ComponentDecisions`.
    """
    expected = decide_components(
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
    )
    problems: list[str] = []
    if isinstance(candidate, ComponentDecisions):
        raw = getattr(candidate, "record", None)
        if not isinstance(raw, Mapping):
            raise InputError(
                "candidate.record: expected a component decisions record mapping",
                details=[f"candidate.record: got {type(raw).__name__}"],
            )
        try:
            candidate_status = candidate.status
        except (KeyError, TypeError):
            candidate_status = None
        if type(candidate_status) is not str or candidate_status != expected.status:
            problems.append(
                f"candidate.status: expected {expected.status!r}, got "
                f"{_clip(candidate_status)}"
            )
        candidate_problems = getattr(candidate, "problems", None)
        if (
            type(candidate_problems) is not tuple
            or tuple(candidate_problems) != expected.problems
        ):
            problems.append(
                f"candidate.problems: expected {expected.problems!r}, got "
                f"{_clip(candidate_problems)}"
            )
    elif isinstance(candidate, Mapping):
        raw = candidate
    else:
        raise InputError(
            "candidate: expected a ComponentDecisions value or a component decisions "
            "record mapping",
            details=[f"candidate: got {type(candidate).__name__}"],
        )

    try:
        raw = _candidate_tree(raw)
        numeric = sorted(
            set(
                number_problems(raw, ("candidate",))
                + oversized_numbers(raw, "candidate")
            )
        )
    except RecursionError as error:
        raise InputError("candidate: cyclic or excessively nested record") from error
    if numeric:
        raise InputError(
            "candidate component decisions contain invalid numeric values",
            details=numeric,
        )
    try:
        validate_document(raw, SCHEMA_NAME, "candidate")
    except ConfigError as error:
        raise InputError(error.message, details=error.details) from error

    problems.extend(component_decision_problems(raw))
    differences = _record_differences(expected.record, raw, "candidate")
    problems.extend(_capped_differences(differences, "candidate"))
    combined = sorted(set(problems))
    if combined:
        raise InputError(
            "candidate component decisions do not match full replay from frozen "
            "structure, protocol and rule bytes",
            details=combined,
        )
    return expected


__all__ = [
    "COMPONENT_CATEGORIES",
    "COMPONENT_REASON_CODES",
    "COMPONENT_WANTED",
    "NON_NATIVE_CATEGORIES",
    "ComponentDecisions",
    "component_decision_problems",
    "decide_admitted_components",
    "decide_components",
    "replay_component_decisions",
]
