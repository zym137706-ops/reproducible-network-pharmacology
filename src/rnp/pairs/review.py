"""Apply explicit researcher decisions without changing nomination facts."""

from __future__ import annotations

import hashlib
import json
from collections import Counter

from ..errors import InputError, SchemaViolation
from ..structures.model import schema_problems
from .model import STATUS_VALUES, join_codes, split_codes

DECISION_COLUMNS = (
    "pair_id",
    "candidate_pairs_sha256",
    "decision",
    "reason_codes",
    "rules_version",
    "reviewer",
    "disease_evidence_refs",
)
_STATUS = {"include": "included", "exclude": "excluded", "needs_review": "needs_review"}
_BLOCKING = {"submission_not_verified", "gene_unmapped", "gene_mapping_conflict"}


def decision_ref(decision: dict[str, str]) -> str:
    """Hash the canonical decision, including the exact nomination snapshot."""
    data = json.dumps(decision, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return "PDEC-" + hashlib.sha256(data.encode("utf-8")).hexdigest()[:12]


def apply_decisions(
    candidates: list[dict[str, str]],
    decisions: list[dict[str, str]],
    *,
    table_sha256: str,
    filename: str,
) -> list[dict[str, str]]:
    """Return every candidate in nomination order, with only the review fields changed."""
    by_pair = {row["pair_id"]: row for row in candidates}
    recorded = {}
    problems = []
    for number, raw in enumerate(decisions, 1):
        where = f"{filename} row {number}"
        decision = {k: v.strip() for k, v in raw.items()}
        errors = schema_problems("pair_review_input_row", decision)
        if errors:
            problems.extend(f"{where}: {error}" for error in errors)
            continue
        pair = decision["pair_id"]
        candidate = by_pair.get(pair)
        if pair in recorded:
            problems.append(f"{where}: duplicate decision for {pair}")
        elif decision["candidate_pairs_sha256"] != table_sha256:
            problems.append(f"{where}: candidate_pairs_sha256 does not match candidate_pairs.tsv")
        elif candidate is None:
            problems.append(f"{where}: unknown pair_id {pair}")
        elif candidate["eligibility_status"] == "not_applicable":
            problems.append(f"{where}: {pair} has no registered structure and is not applicable")
        else:
            blocked = _BLOCKING.intersection(split_codes(candidate["issue_codes"]))
            if decision["decision"] == "include" and blocked:
                problems.append(
                    f"{where}: cannot include {pair} until resolved: {join_codes(blocked)}"
                )
                continue
            decision["reason_codes"] = join_codes(split_codes(decision["reason_codes"]))
            recorded[pair] = decision
    if problems:
        raise InputError("invalid pair review decisions", details=problems)

    reviewed = []
    for candidate in candidates:
        row = dict(candidate)
        evidence = recorded.get(row["pair_id"])
        if evidence:
            row.update(
                eligibility_status=_STATUS[evidence["decision"]],
                issue_codes=join_codes(
                    set(split_codes(row["issue_codes"])) - {"no_decision_recorded"}
                ),
                decision_source="recorded",
                decision_ref=decision_ref(evidence),
                rules_version=evidence["rules_version"],
                reviewer=evidence["reviewer"],
                reason_codes=evidence["reason_codes"],
                disease_evidence_refs=evidence["disease_evidence_refs"],
            )
        errors = schema_problems("candidate_pairs_row", row)
        if errors:
            raise SchemaViolation(f"invalid reviewed pair {row['pair_id']}", details=errors)
        reviewed.append(row)
    return reviewed


def review_summary(rows: list[dict[str, str]]) -> dict:
    counts = Counter(row["eligibility_status"] for row in rows)
    recorded = sum(row["decision_source"] == "recorded" for row in rows)
    return {
        "pairs": len(rows),
        "recorded": recorded,
        "unrecorded": len(rows) - recorded,
        "statuses": {status: counts[status] for status in STATUS_VALUES},
    }
