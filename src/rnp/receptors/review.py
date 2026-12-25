"""Record explicit, snapshot-bound G10 decisions without changing the checked facts."""

from __future__ import annotations

import hashlib
import json
import re
import stat
from collections import Counter, defaultdict
from pathlib import Path

from ..errors import InputError, SchemaViolation
from ..structures.model import schema_problems
from .model import STATUSES, Assessment
from .quality import VERSION, verify_local

_STATUS = {"include": "included", "exclude": "excluded", "needs_review": "needs_review"}
_EVIDENCE_BINDING = (
    "pair_id",
    "receptor_id",
    "receptor_records_sha256",
    "residue_map_sha256",
    "assembly_id",
    "pocket_id",
    "control_comp_id",
    "control_label_asym_id",
    "control_role",
    "site_evidence_refs",
    "local_quality_refs",
    "control_rationale",
)
_REFERENCE_FIELDS = ("site_evidence_refs", "local_quality_refs", "control_rationale")
_ASSESSMENT_FIELDS = ("site_assessment", "local_quality_assessment", "control_assessment")
_PLACEHOLDER_FILLER = frozenset(
    {
        "a",
        "an",
        "and",
        "any",
        "applicable",
        "assessment",
        "available",
        "bar",
        "baz",
        "be",
        "blank",
        "check",
        "checks",
        "control",
        "data",
        "diagnostic",
        "diagnostics",
        "done",
        "dummy",
        "empty",
        "evidence",
        "example",
        "fake",
        "foo",
        "for",
        "here",
        "in",
        "info",
        "information",
        "is",
        "just",
        "local",
        "mock",
        "n",
        "na",
        "nil",
        "no",
        "none",
        "not",
        "null",
        "of",
        "on",
        "only",
        "or",
        "placeholder",
        "quality",
        "rationale",
        "reference",
        "refs",
        "result",
        "results",
        "sample",
        "site",
        "some",
        "synthetic",
        "tbd",
        "test",
        "testing",
        "tests",
        "text",
        "that",
        "the",
        "these",
        "this",
        "those",
        "to",
        "todo",
        "unavailable",
        "unknown",
        "value",
        "values",
        "with",
        "x",
        "xx",
        "xxx",
    }
)
_PLACEHOLDER_PHRASES = frozenset(
    {
        "diagnostic only",
        "for test only",
        "not applicable",
        "test only",
        "to be determined",
        "to be done",
    }
)
_STRONG_START = frozenset({"dummy", "foo", "placeholder", "tbd", "todo", "xxx"})
_ZH_PLACEHOLDERS = frozenset(
    {
        "无",
        "没有",
        "未知",
        "待定",
        "待补",
        "待补充",
        "测试",
        "测试数据",
        "测试文本",
        "占位",
        "占位内容",
        "占位符",
        "暂无",
        "暂无数据",
    }
)


def _key(record):
    return record["pair_id"], record["receptor_id"]


def _reference(row):
    payload = json.dumps([VERSION, row], ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return "RDEC-" + hashlib.sha256(payload.encode("utf-8")).hexdigest()[:12]


def _text_key(text):
    return " ".join(re.findall(r"[^\W_]+", text.casefold()))


def _is_placeholder(text):
    tokens = re.findall(r"[^\W_]+", text.casefold())
    if not tokens:
        return True
    if tokens[0] in _STRONG_START:
        return True
    if all(token in _PLACEHOLDER_FILLER or token in _ZH_PLACEHOLDERS for token in tokens):
        return True
    if "".join(tokens) in _ZH_PLACEHOLDERS:
        return True
    words = " ".join(tokens)
    if any(phrase in words for phrase in _PLACEHOLDER_PHRASES):
        return True
    return False


def _check_texts(row, where, fields, *, required=False):
    placeholder = []
    for field in fields:
        value = row[field]
        if value:
            if _is_placeholder(value):
                placeholder.append(f"{field}: obvious placeholder is not evidence")
        elif required:
            placeholder.append(f"{field}: explanatory text is required")
    if placeholder:
        raise InputError(f"{where}: evidence text is not substantive", details=placeholder)


def _unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def _invalid_constant(token):
    raise ValueError(f"invalid JSON constant {token}")


def _resolve_evidence(decisions, name, where):
    if (
        not name
        or any(ord(char) < 32 for char in name)
        or name.startswith(("/", "\\"))
        or "\\" in name
        or ":" in name
    ):
        raise InputError(
            f"{where}: evidence_file must be a relative path inside the decisions directory"
        )
    parts = name.split("/")
    if any(part in {"", ".", ".."} for part in parts):
        raise InputError(f"{where}: evidence_file rejects path traversal and empty segments")
    root = Path(decisions).resolve().parent
    target = root.joinpath(*parts)
    candidate = root
    for part in parts:
        candidate = candidate / part
        try:
            info = candidate.lstat()
        except FileNotFoundError:
            break
        except OSError as error:
            raise InputError(f"{where}: cannot inspect evidence_file {name!r}: {error}") from error
        if stat.S_ISLNK(info.st_mode):
            raise InputError(f"{where}: evidence_file {name!r} must not use symbolic links")
    try:
        target.resolve(strict=False).relative_to(root)
    except ValueError as error:
        raise InputError(
            f"{where}: evidence_file resolves outside the decisions directory"
        ) from error
    return target


def _validate_evidence(row, where, decisions, register_file, *, conflict=False):
    name = row["evidence_file"]
    digest = row["evidence_sha256"]
    if not name and not digest:
        return
    if not name or not digest:
        raise InputError(f"{where}: evidence_file and evidence_sha256 must be provided together")
    target = _resolve_evidence(decisions, name, where)
    try:
        info = target.lstat()
    except OSError as error:
        raise InputError(f"{where}: cannot inspect evidence_file {name!r}: {error}") from error
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise InputError(
            f"{where}: evidence_file {name!r} must be a regular file without symbolic links"
        )
    try:
        raw = target.read_bytes()
    except OSError as error:
        raise InputError(f"{where}: cannot read evidence_file {name!r}: {error}") from error
    actual = hashlib.sha256(raw).hexdigest()
    if actual != digest:
        raise InputError(
            f"{where}: evidence_file SHA-256 differs from evidence_sha256",
            details=[f"expected {digest}", f"actual {actual}"],
        )
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise InputError(f"{where}: evidence_file {name!r} is not UTF-8: {error}") from error
    try:
        evidence = json.loads(
            text,
            object_pairs_hook=_unique_object,
            parse_constant=_invalid_constant,
        )
    except ValueError as error:
        raise InputError(f"{where}: evidence_file {name!r} is not valid JSON: {error}") from error
    if not isinstance(evidence, dict):
        raise InputError(f"{where}: evidence_file {name!r} must contain one JSON object")
    errors = schema_problems("receptor_evidence", evidence)
    if errors:
        raise InputError(f"{where}: invalid receptor evidence", details=errors)
    mismatches = [
        f"{field}: evidence differs from the decision"
        for field in _EVIDENCE_BINDING
        if evidence[field] != row[field]
    ]
    if mismatches:
        raise InputError(f"{where}: evidence_file does not bind the decision", details=mismatches)
    _check_texts(evidence, f"{where} evidence_file", _REFERENCE_FIELDS)
    _check_texts(evidence, f"{where} evidence_file", _ASSESSMENT_FIELDS, required=True)
    if conflict and row["decision"] == "include":
        field = "sequence_conflict_assessment"
        if field not in evidence:
            raise InputError(f"{where}: {field} required for annotated sequence conflicts")
        _check_texts(evidence, where, (field,), required=True)
        if _text_key(evidence[field]) in {_text_key(evidence[k]) for k in _ASSESSMENT_FIELDS}:
            raise InputError(f"{where}: {field} must be a separate assessment")
    keys = [_text_key(evidence[field]) for field in _ASSESSMENT_FIELDS]
    if len(set(keys)) != len(keys):
        raise InputError(
            f"{where}: evidence_file assessments must be distinct explanatory texts",
            details=list(_ASSESSMENT_FIELDS),
        )
    if register_file is not None:
        register_file(target, digest)


def review(assessment: Assessment, frozen, rows, hashes, path, *, register_file=None):
    """Keep all checked records. Only explicit decisions can advance an eligible receptor."""
    by_key = {_key(record): record for record in assessment.records}
    mappings = defaultdict(dict)
    for row in assessment.residue_map:
        mappings[_key(row)][row["seq_id"]] = row
    decisions = {}
    for number, raw in enumerate(rows, 1):
        where = f"{path} row {number}"
        row = {k: v.strip() if isinstance(v, str) else v for k, v in raw.items()}
        errors = schema_problems("receptor_review_input_row", row)
        if errors:
            raise InputError(f"{where}: invalid G10 decision", details=errors)
        for field, digest in hashes.items():
            if row[field] != digest:
                raise InputError(f"{where}: {field} differs from the verified check")
        key = _key(row)
        if key in decisions:
            raise InputError(f"{where}: duplicate receptor decision for {key}")
        if key not in by_key:
            raise InputError(f"{where}: unknown pair and receptor combination {key}")
        if by_key[key]["eligibility_status"] == "not_applicable":
            raise InputError(f"{where}: {key} is not applicable")
        _check_texts(row, where, _REFERENCE_FIELDS)
        _validate_evidence(
            row,
            where,
            path,
            register_file,
            conflict=bool(by_key[key]["construct_review"]["conflict_count"]),
        )
        reasons = sorted(set(row["reason_codes"].split(";")) - {""})
        row["reason_codes"] = ";".join(reasons)
        decisions[key] = (row, reasons, where)

    reviewed = []
    audit = []
    items = {}
    for original in assessment.records:
        record = dict(original)
        reviewed.append(record)
        key = _key(record)
        if key not in decisions:
            continue
        row, reasons, where = decisions[key]
        details = dict(
            status="not_assessed",
            geometry_status="not_run",
            findings=[],
            site_heavy_atoms=None,
            control_heavy_atoms=None,
            contact_seq_ids=[],
            omitted_seq_ids=[],
            closest_contact_angstrom=None,
            closest_environment_angstrom=None,
        )
        if all(
            row[k]
            for k in (
                "assembly_id",
                "control_label_asym_id",
                "control_comp_id",
                "clash_min_angstrom",
                "contact_max_angstrom",
                "control_kind",
            )
        ):
            item = record["entry"]["pdb_id"], record["reference"]["uniprot_accession"]
            if item not in items:
                items[item] = frozen.item(*item)
            details = verify_local(record, mappings[key], row, items[item])
        if row["decision"] == "include" and details["status"] != "passed":
            raise InputError(f"{where}: cannot include {key}", details=details["findings"])
        ref = _reference(row)
        record.update(
            eligibility_status=_STATUS[row["decision"]],
            decision_source="recorded",
            decision_ref=ref,
            rules_version=row["rules_version"],
            reviewer=row["reviewer"],
            reason_codes=reasons,
            issue_codes=sorted(set(record["issue_codes"]) - {"no_decision_recorded"}),
        )
        errors = schema_problems("receptor_record", record)
        if errors:
            raise SchemaViolation(f"invalid reviewed receptor {key}", details=errors)
        audit.append(dict(decision_ref=ref, input=row, verification=details))
    counts = Counter(r["eligibility_status"] for r in reviewed)
    return (
        reviewed,
        audit,
        dict(
            receptors=len(reviewed),
            recorded=len(audit),
            unrecorded=len(reviewed) - len(audit),
            statuses={s: counts[s] for s in STATUSES},
        ),
    )
