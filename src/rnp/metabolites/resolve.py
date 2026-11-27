"""Structure resolution rules for entry B (ADR-0006; task book section 4).

What a lookup means is decided here, over an injected
:class:`~rnp.metabolites.pubchem.PubChemClient`. The caller owns the network
and the output directory; this module only turns answers into decisions.

Priority. An explicit PubChem CID beats an explicit InChIKey, which beats a
name search. An explicit identifier that PubChem does not know, or that names
a structure inconsistent with the feature table, stops the identity:
``explicit_identifier_not_found`` and ``identifier_conflict`` never fall back
to a name search.

MSI level 4. An identity whose occurrences all carry MSI level 4 and no
explicit identifier is not looked up (``msi4_not_attempted``). With an
explicit identifier the structure is fixed by that identifier.

Mass. Every occurrence is compared with the neutral monoisotopic mass RDKit
computes from the candidate SMILES. The result of a name search is accepted
only when the name maps to exactly one structure and every occurrence was
evaluated and lies within the tolerance. Several structures are listed and
none is chosen (``ambiguous_structure``). A mass inside the tolerance excludes
nothing but an isomer: no status here says that a structure is confirmed.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
from decimal import Decimal

from ..errors import InputError
from ..structures import chem
from ..structures.chem import StructureError
from . import mass
from .adducts import AdductRules
from .pubchem import CompoundRecord, LookupUnavailable, PubChemClient

RULE_VERSION = "v0.3.0-structure-resolution"

CANDIDATES_NAME = "resolution_candidates.tsv"
STP_INPUT_NAME = "stp_input.tsv"
COMPOUNDS_DRAFT_NAME = "compounds_draft.tsv"

#: One row per identity, occurrence and candidate, in this column order.
CANDIDATES_COLUMNS: tuple[str, ...] = (
    "metabolite_id",
    "feature_id",
    "name",
    "method",
    "msi_level",
    "candidate_rank",
    "pubchem_cid",
    "inchikey",
    "smiles",
    "formula",
    "neutral_mass",
    "observed_mz",
    "adduct",
    "charge",
    "ppm",
    "mass_status",
    "candidate_status",
    "issue_codes",
)
#: The rows a researcher confirms before running SwissTargetPrediction by hand.
STP_INPUT_COLUMNS: tuple[str, ...] = ("metabolite_id", "name", "smiles")
#: The columns ``rnp ingest compounds`` reads; stp_file and submission_id stay empty.
COMPOUNDS_DRAFT_COLUMNS: tuple[str, ...] = (
    "name",
    "pubchem_cid",
    "smiles",
    "stp_file",
    "submission_id",
    "source",
)
DRAFT_SOURCE = "PubChem"

ACCEPTED = "accepted"
NEEDS_REVIEW = "needs_review"
AMBIGUOUS = "ambiguous_structure"
IDENTIFIER_NOT_FOUND = "explicit_identifier_not_found"
NAME_NOT_FOUND = "name_not_found"
IDENTIFIER_CONFLICT = "identifier_conflict"
MSI4_NOT_ATTEMPTED = "msi4_not_attempted"

#: candidate_status values that send an identity to a researcher (exit 3).
REVIEW_STATUSES = frozenset(
    {NEEDS_REVIEW, AMBIGUOUS, IDENTIFIER_NOT_FOUND, NAME_NOT_FOUND, IDENTIFIER_CONFLICT}
)

METHOD_CID = "pubchem_cid"
METHOD_INCHIKEY = "inchikey"
METHOD_NAME = "name_search"

NAME_SEARCH_NOTE = "name_search_scope"
NAME_SEARCH_MESSAGE = (
    "A PubChem name search returns the CIDs filed under exactly that name; isomers "
    "registered under other names are not enumerated."
)


@dataclass(frozen=True)
class Candidate:
    """One distinct structure (one full InChIKey) a lookup returned."""

    rank: int
    record: CompoundRecord
    neutral_mass: Decimal
    same_key_cids: tuple[int, ...]


@dataclass
class _Outcome:
    """The decision on one metabolite identity."""

    metabolite_id: str
    name: str
    status: str = ""
    method: str = ""
    query: str = ""
    candidates: list[Candidate] = field(default_factory=list)
    retrieval_ids: list[str] = field(default_factory=list)
    checks: dict[tuple[str, int], mass.MassCheck] = field(default_factory=dict)
    notes: list[tuple[str, str, str]] = field(default_factory=list)

    def note(self, level: str, code: str, message: str) -> None:
        self.notes.append((level, code, message))


@dataclass(frozen=True)
class Resolution:
    """Everything the stage writes, in table order."""

    candidate_rows: list[dict[str, str]]
    stp_input_rows: list[dict[str, str]]
    compounds_draft_rows: list[dict[str, str]]
    issues: list[dict[str, object]]
    evidence: list[dict[str, object]]
    notes: list[dict[str, str]]
    retrievals: list[dict[str, object]]
    summary: dict[str, int]

    @property
    def identities_needs_review(self) -> list[str]:
        """Every identity a researcher has to look at, ascending."""
        return sorted(
            {
                row["metabolite_id"]
                for row in self.candidate_rows
                if row["candidate_status"] in REVIEW_STATUSES
            },
            key=_metabolite_number,
        )


def _metabolite_number(metabolite_id: str) -> int:
    return int(metabolite_id[3:]) if metabolite_id[3:].isdigit() else 0


def _codes(codes: set[str]) -> str:
    return ";".join(sorted(codes))


def resolve_identities(
    client: PubChemClient,
    registered_rows: list[dict[str, str]],
    identity_rows: list[dict[str, str]],
    rules: AdductRules,
    *,
    tolerance_ppm: int,
) -> Resolution:
    """Resolve every identity of a metabolites stage; raise nothing for a bad hit."""
    occurrences: dict[str, list[dict[str, str]]] = {}
    for row in registered_rows:
        occurrences.setdefault(row["metabolite_id"], []).append(row)
    known = {row["metabolite_id"] for row in identity_rows}
    orphans = sorted(set(occurrences) - known)
    if orphans:
        raise InputError(
            "metabolite_identities.tsv lacks the identity of some occurrences",
            details=[f"{mid}: {len(occurrences[mid])} occurrence(s)" for mid in orphans],
        )

    outcomes = [
        _resolve_identity(
            identity, occurrences[identity["metabolite_id"]], rules, tolerance_ppm, client
        )
        for identity in sorted(
            identity_rows, key=lambda row: _metabolite_number(row["metabolite_id"])
        )
    ]
    row_number = {row["feature_id"]: number for number, row in enumerate(registered_rows, start=1)}
    candidate_rows = _candidate_rows(outcomes, occurrences)
    issues = _issues(outcomes, occurrences, row_number)
    retrievals = [retrieval.as_audit() for retrieval in client.retrievals]
    summary = _summary(outcomes, occurrences, candidate_rows, retrievals, issues)
    notes: list[dict[str, str]] = []
    if any(outcome.method == METHOD_NAME for outcome in outcomes):
        notes.append({"code": NAME_SEARCH_NOTE, "message": NAME_SEARCH_MESSAGE})
    return Resolution(
        candidate_rows=candidate_rows,
        stp_input_rows=_stp_input_rows(outcomes),
        compounds_draft_rows=_draft_rows(outcomes),
        issues=issues,
        evidence=_evidence(outcomes, occurrences),
        notes=notes,
        retrievals=retrievals,
        summary=summary,
    )


def _resolve_identity(
    identity: dict[str, str],
    rows: list[dict[str, str]],
    rules: AdductRules,
    tolerance_ppm: int,
    client: PubChemClient,
) -> _Outcome:
    outcome = _Outcome(metabolite_id=identity["metabolite_id"], name=identity["name"])
    if identity["identity_status"] == "needs_review":
        outcome.status = NEEDS_REVIEW
        outcome.note(
            "error",
            "identity_conflict",
            f"{outcome.name}: 'rnp metabolites import' already marked this identity "
            "needs_review, so no structure was looked up",
        )
        return outcome

    cids = sorted({row["pubchem_cid"] for row in rows if row["pubchem_cid"]}, key=int)
    keys = sorted({row["inchikey"] for row in rows if row["inchikey"]})
    if cids or keys:
        _resolve_explicit(outcome, rows, cids, keys, rules, tolerance_ppm, client)
    elif all(row["msi_level"] == "4" for row in rows):
        outcome.status = MSI4_NOT_ATTEMPTED
    else:
        _resolve_by_name(outcome, rows, rules, tolerance_ppm, client)
    return outcome


def _resolve_explicit(
    outcome: _Outcome,
    rows: list[dict[str, str]],
    cids: list[str],
    keys: list[str],
    rules: AdductRules,
    tolerance_ppm: int,
    client: PubChemClient,
) -> None:
    name = outcome.name
    if len(cids) > 1 or len(keys) > 1:
        listed = ", ".join(cids) if len(cids) > 1 else ", ".join(keys)
        outcome.status = IDENTIFIER_CONFLICT
        outcome.note(
            "error",
            IDENTIFIER_CONFLICT,
            f"{name}: the occurrences carry conflicting explicit identifiers ({listed})",
        )
        return

    if cids:
        outcome.method, outcome.query = METHOD_CID, cids[0]
        record, retrieval_id = client.cid_properties(int(cids[0]))
        outcome.retrieval_ids.append(retrieval_id)
        if keys and record.inchikey != keys[0]:
            outcome.status = IDENTIFIER_CONFLICT
            outcome.note(
                "error",
                IDENTIFIER_CONFLICT,
                f"{name}: PubChem CID {record.cid} has InChIKey {record.inchikey}, "
                f"the feature table says {keys[0]}",
            )
            return
    else:
        outcome.method, outcome.query = METHOD_INCHIKEY, keys[0]
        found, retrieval_id = client.inchikey_cids(keys[0])
        outcome.retrieval_ids.append(retrieval_id)
        if not found:
            outcome.status = IDENTIFIER_NOT_FOUND
            outcome.note(
                "error",
                IDENTIFIER_NOT_FOUND,
                f"{name}: PubChem has no compound with InChIKey {keys[0]}",
            )
            return
        record, retrieval_id = client.cid_properties(found[0])
        outcome.retrieval_ids.append(retrieval_id)
        if record.inchikey != keys[0]:
            raise LookupUnavailable(
                f"PubChem lists CID {record.cid} under InChIKey {keys[0]}, "
                f"but its property record carries {record.inchikey}"
            )

    if not _consistent(outcome, record):
        outcome.status = IDENTIFIER_CONFLICT
        return
    formulas = sorted(
        {
            row["formula"].replace(" ", "")
            for row in rows
            if row["formula"] and row["formula"].replace(" ", "") != record.formula
        }
    )
    if formulas:
        outcome.status = IDENTIFIER_CONFLICT
        outcome.note(
            "error",
            IDENTIFIER_CONFLICT,
            f"{name}: the feature table gives the formula {formulas[0]}, "
            f"but PubChem CID {record.cid} is {record.formula}",
        )
        return

    outcome.candidates.append(_candidate(1, [record]))
    outcome.status = _decide_on_mass(outcome, rows, rules, tolerance_ppm, name_only=False)


def _resolve_by_name(
    outcome: _Outcome,
    rows: list[dict[str, str]],
    rules: AdductRules,
    tolerance_ppm: int,
    client: PubChemClient,
) -> None:
    name = outcome.name
    outcome.method, outcome.query = METHOD_NAME, name
    cids, retrieval_id = client.name_cids(name)
    outcome.retrieval_ids.append(retrieval_id)
    if not cids:
        outcome.status = NAME_NOT_FOUND
        outcome.note("error", NAME_NOT_FOUND, f"{name}: PubChem has no compound under this name")
        return

    records: list[CompoundRecord] = []
    for cid in cids:
        record, retrieval_id = client.cid_properties(cid)
        records.append(record)
        outcome.retrieval_ids.append(retrieval_id)

    by_key: dict[str, list[CompoundRecord]] = {}
    for record in records:
        by_key.setdefault(record.inchikey, []).append(record)
    for group in by_key.values():
        if not _consistent(outcome, group[0]):
            outcome.status = IDENTIFIER_CONFLICT
            return

    ranked = sorted(by_key.values(), key=lambda group: group[0].cid)
    outcome.candidates = [_candidate(rank, group) for rank, group in enumerate(ranked, start=1)]
    if len(outcome.candidates) > 1:
        for row in rows:
            for candidate in outcome.candidates:
                outcome.checks[(row["feature_id"], candidate.rank)] = mass.evaluate_occurrence(
                    row, candidate.neutral_mass, rules, tolerance_ppm=tolerance_ppm
                )
        outcome.status = AMBIGUOUS
        outcome.note(
            "error",
            AMBIGUOUS,
            f"{name}: PubChem returned {len(records)} CID(s) under this name spanning "
            f"{len(outcome.candidates)} different structures; every candidate is listed "
            "and none is chosen",
        )
        return
    outcome.status = _decide_on_mass(outcome, rows, rules, tolerance_ppm, name_only=True)


def _consistent(outcome: _Outcome, record: CompoundRecord) -> bool:
    """RDKit must read the record's SMILES and derive the record's InChIKey."""
    try:
        info = chem.describe_smiles(record.smiles)
    except StructureError as error:
        outcome.note(
            "error",
            IDENTIFIER_CONFLICT,
            f"{outcome.name}: the SMILES of PubChem CID {record.cid} cannot be read "
            f"({error})",
        )
        return False
    if info.inchikey != record.inchikey:
        outcome.note(
            "error",
            IDENTIFIER_CONFLICT,
            f"{outcome.name}: RDKit derives InChIKey {info.inchikey} from the SMILES of "
            f"PubChem CID {record.cid}, not {record.inchikey}",
        )
        return False
    return True


def _candidate(rank: int, group: list[CompoundRecord]) -> Candidate:
    record = group[0]
    return Candidate(
        rank=rank,
        record=record,
        neutral_mass=mass.neutral_mass(record.smiles),
        same_key_cids=tuple(entry.cid for entry in group),
    )


def _decide_on_mass(
    outcome: _Outcome,
    rows: list[dict[str, str]],
    rules: AdductRules,
    tolerance_ppm: int,
    *,
    name_only: bool,
) -> str:
    """Compare every occurrence with the candidate of rank 1.

    An explicit identifier is overruled by a mass mismatch. A name search is
    accepted only when every occurrence was evaluated and is within tolerance;
    an explicit identifier is accepted with an unevaluable mass.
    """
    blocker = ""
    for row in rows:
        check = mass.evaluate_occurrence(
            row, outcome.candidates[0].neutral_mass, rules, tolerance_ppm=tolerance_ppm
        )
        outcome.checks[(row["feature_id"], 1)] = check
        if check.status == mass.WITHIN_TOLERANCE:
            continue
        if check.status == mass.MASS_MISMATCH:
            blocker = "mass_mismatch"
            break
        if blocker != "mass_mismatch":
            blocker = "mass_not_evaluable"
    if not blocker:
        return ACCEPTED
    if blocker == "mass_mismatch":
        outcome.note(
            "error",
            "mass_mismatch",
            f"{outcome.name}: an occurrence lies outside the {tolerance_ppm} ppm "
            "tolerance, so the structure is not accepted",
        )
    elif not name_only:
        # An explicit identifier fixes the structure; the unevaluated masses are
        # reported per occurrence as warnings by _issues.
        return ACCEPTED
    else:
        outcome.note(
            "error",
            "mass_not_evaluable",
            f"{outcome.name}: a name search is accepted only when every occurrence "
            "has an evaluated mass within the tolerance, so the structure is not accepted",
        )
    return NEEDS_REVIEW


def _candidate_rows(
    outcomes: list[_Outcome], occurrences: dict[str, list[dict[str, str]]]
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for outcome in outcomes:
        for occurrence in occurrences[outcome.metabolite_id]:
            rows.extend(_occurrence_rows(outcome, occurrence))
    rows.sort(
        key=lambda row: (
            _metabolite_number(row["metabolite_id"]),
            row["feature_id"],
            int(row["candidate_rank"] or 0),
        )
    )
    return rows


def _occurrence_rows(outcome: _Outcome, occurrence: dict[str, str]) -> list[dict[str, str]]:
    head = {
        "metabolite_id": outcome.metabolite_id,
        "feature_id": occurrence["feature_id"],
        "name": occurrence["name"],
        "method": outcome.method,
        "msi_level": occurrence["msi_level"],
        "candidate_rank": "",
        "pubchem_cid": "",
        "inchikey": "",
        "smiles": "",
        "formula": "",
        "neutral_mass": "",
        "observed_mz": occurrence["mz"],
        "adduct": occurrence["adduct"],
        "charge": occurrence["charge"],
        "ppm": "",
        "mass_status": "not_evaluated",
        "candidate_status": outcome.status,
        "issue_codes": "",
    }
    shared: set[str] = set()
    if occurrence["msi_level"] == "4" and (occurrence["pubchem_cid"] or occurrence["inchikey"]):
        shared.add("msi4_identifier_supplied")

    if outcome.candidates and outcome.status in {ACCEPTED, NEEDS_REVIEW, AMBIGUOUS}:
        rows = []
        for candidate in outcome.candidates:
            if outcome.status != AMBIGUOUS and candidate.rank != 1:
                continue
            check = outcome.checks[(occurrence["feature_id"], candidate.rank)]
            codes = shared | _mass_codes(check.status)
            if outcome.status == AMBIGUOUS:
                codes.add(AMBIGUOUS)
            rows.append(
                {
                    **head,
                    "candidate_rank": str(candidate.rank),
                    "pubchem_cid": str(candidate.record.cid),
                    "inchikey": candidate.record.inchikey,
                    "smiles": candidate.record.smiles,
                    "formula": candidate.record.formula,
                    "neutral_mass": mass.mass_text(candidate.neutral_mass),
                    "ppm": check.ppm,
                    "mass_status": check.status,
                    "issue_codes": _codes(codes),
                }
            )
        return rows
    if outcome.status in {IDENTIFIER_NOT_FOUND, NAME_NOT_FOUND, IDENTIFIER_CONFLICT}:
        return [
            {
                **head,
                "pubchem_cid": outcome.query if outcome.method == METHOD_CID else "",
                "inchikey": outcome.query if outcome.method == METHOD_INCHIKEY else "",
                "issue_codes": _codes(shared | {outcome.status}),
            }
        ]
    if outcome.status == NEEDS_REVIEW:
        return [{**head, "issue_codes": _codes(shared | {"identity_conflict"})}]
    if outcome.status == MSI4_NOT_ATTEMPTED:
        return [{**head, "issue_codes": MSI4_NOT_ATTEMPTED}]
    raise AssertionError(f"unhandled candidate_status {outcome.status!r}")  # pragma: no cover


def _mass_codes(status: str) -> set[str]:
    codes = {
        mass.MASS_MISMATCH: {"mass_mismatch"},
        mass.MASS_NOT_EVALUABLE: {"mass_not_evaluable"},
    }
    return codes.get(status, set())


def _accepted(outcomes: list[_Outcome]) -> list[_Outcome]:
    return [outcome for outcome in outcomes if outcome.status == ACCEPTED]


def _stp_input_rows(outcomes: list[_Outcome]) -> list[dict[str, str]]:
    return [
        {
            "metabolite_id": outcome.metabolite_id,
            "name": outcome.name,
            "smiles": outcome.candidates[0].record.smiles,
        }
        for outcome in _accepted(outcomes)
    ]


def _draft_rows(outcomes: list[_Outcome]) -> list[dict[str, str]]:
    return [
        {
            "name": outcome.name,
            "pubchem_cid": str(outcome.candidates[0].record.cid),
            "smiles": outcome.candidates[0].record.smiles,
            "stp_file": "",
            "submission_id": "",
            "source": DRAFT_SOURCE,
        }
        for outcome in _accepted(outcomes)
    ]


def _issue(
    level: str, code: str, row: int, metabolite_id: str, message: str
) -> dict[str, object]:
    return {
        "level": level,
        "code": code,
        "source": "structures",
        "row": row,
        "metabolite_id": metabolite_id,
        "message": message,
    }


def _issues(
    outcomes: list[_Outcome],
    occurrences: dict[str, list[dict[str, str]]],
    row_number: dict[str, int],
) -> list[dict[str, object]]:
    issues: list[dict[str, object]] = []
    for outcome in outcomes:
        rows = occurrences[outcome.metabolite_id]
        first = min(row_number[row["feature_id"]] for row in rows)
        for level, code, message in outcome.notes:
            issues.append(_issue(level, code, first, outcome.metabolite_id, message))
        for occurrence in rows:
            number = row_number[occurrence["feature_id"]]
            where = f"{occurrence['feature_id']} ({outcome.name})"
            has_identifier = bool(occurrence["pubchem_cid"] or occurrence["inchikey"])
            if occurrence["msi_level"] == "4" and has_identifier:
                issues.append(
                    _issue(
                        "warning",
                        "msi4_identifier_supplied",
                        number,
                        outcome.metabolite_id,
                        f"{where}: MSI level 4 with an explicit identifier, so the "
                        "structure was fixed by that identifier",
                    )
                )
            if outcome.status == MSI4_NOT_ATTEMPTED:
                issues.append(
                    _issue(
                        "warning",
                        MSI4_NOT_ATTEMPTED,
                        number,
                        outcome.metabolite_id,
                        f"{where}: MSI level 4 and no explicit identifier, so no "
                        "structure was looked up",
                    )
                )
            if not outcome.candidates or outcome.status not in {ACCEPTED, NEEDS_REVIEW}:
                continue
            check = outcome.checks[(occurrence["feature_id"], 1)]
            if check.status == mass.MASS_MISMATCH:
                issues.append(
                    _issue(
                        "error",
                        "mass_mismatch",
                        number,
                        outcome.metabolite_id,
                        f"{where}: the observed m/z {check.observed_mz} ({check.adduct}) "
                        f"is {check.ppm} ppm from the theoretical m/z {check.theoretical_mz}",
                    )
                )
            elif check.status == mass.MASS_NOT_EVALUABLE:
                issues.append(
                    _issue(
                        "warning",
                        "mass_not_evaluable",
                        number,
                        outcome.metabolite_id,
                        f"{where}: {check.detail}",
                    )
                )
    return issues


def _evidence(
    outcomes: list[_Outcome], occurrences: dict[str, list[dict[str, str]]]
) -> list[dict[str, object]]:
    entries: list[dict[str, object]] = []
    for outcome in outcomes:
        if not outcome.method:
            continue
        checks: list[dict[str, object]] = []
        for occurrence in occurrences[outcome.metabolite_id]:
            feature_id = occurrence["feature_id"]
            own = [
                (rank, check)
                for (checked_feature, rank), check in outcome.checks.items()
                if checked_feature == feature_id
            ]
            for rank, check in own or [(0, None)]:
                checks.append(
                    {
                        "feature_id": feature_id,
                        "candidate_rank": "" if check is None else str(rank),
                        "observed_mz": occurrence["mz"],
                        "adduct": occurrence["adduct"],
                        "charge": occurrence["charge"],
                        "theoretical_mz": check.theoretical_mz if check else "",
                        "ppm": check.ppm if check else "",
                        "mass_status": check.status if check else "not_evaluated",
                    }
                )
        entries.append(
            {
                "metabolite_id": outcome.metabolite_id,
                "name": outcome.name,
                "method": outcome.method,
                "query": outcome.query,
                "candidates": [
                    {
                        "candidate_rank": candidate.rank,
                        "pubchem_cid": candidate.record.cid,
                        "inchikey": candidate.record.inchikey,
                        "smiles": candidate.record.smiles,
                        "formula": candidate.record.formula,
                        "title": candidate.record.title,
                        "neutral_mass": mass.mass_text(candidate.neutral_mass),
                        "same_key_cids": list(candidate.same_key_cids),
                    }
                    for candidate in outcome.candidates
                ],
                "retrieval_ids": list(dict.fromkeys(outcome.retrieval_ids)),
                "mass_checks": checks,
            }
        )
    return entries


def _summary(
    outcomes: list[_Outcome],
    occurrences: dict[str, list[dict[str, str]]],
    candidate_rows: list[dict[str, str]],
    retrievals: list[dict[str, object]],
    issues: list[dict[str, object]],
) -> dict[str, int]:
    identities = Counter(outcome.status for outcome in outcomes)
    occurrences_by_status = Counter(
        outcome.status
        for outcome in outcomes
        for _ in occurrences[outcome.metabolite_id]
    )

    def rows(status: str, mass_status: str | None = None) -> int:
        return sum(
            1
            for row in candidate_rows
            if row["candidate_status"] == status
            and (mass_status is None or row["mass_status"] == mass_status)
        )

    def review(counts: Counter) -> int:
        return sum(counts[status] for status in REVIEW_STATUSES)

    return {
        "identities": len(outcomes),
        "occurrences": sum(len(rows_) for rows_ in occurrences.values()),
        "identities_accepted": identities[ACCEPTED],
        "identities_needs_review": review(identities),
        "identities_msi4_not_attempted": identities[MSI4_NOT_ATTEMPTED],
        "occurrences_accepted": occurrences_by_status[ACCEPTED],
        "occurrences_needs_review": review(occurrences_by_status),
        "occurrences_msi4_not_attempted": occurrences_by_status[MSI4_NOT_ATTEMPTED],
        "ambiguous_structures": identities[AMBIGUOUS],
        "mass_mismatches": rows(NEEDS_REVIEW, mass.MASS_MISMATCH),
        "mass_not_evaluable": sum(
            1 for row in candidate_rows if row["mass_status"] == mass.MASS_NOT_EVALUABLE
        ),
        "requests": len(retrievals),
        "errors": sum(1 for issue in issues if issue["level"] == "error"),
        "warnings": sum(1 for issue in issues if issue["level"] == "warning"),
    }


def _count_occurrences(candidate_rows: list[dict[str, str]], statuses: set[str]) -> int:
    return len(
        {
            (row["metabolite_id"], row["feature_id"])
            for row in candidate_rows
            if row["candidate_status"] in statuses
        }
    )


def self_check(resolution: Resolution) -> list[str]:
    """Recompute what the output tables alone determine; return the problems."""
    candidate_rows = resolution.candidate_rows
    problems: list[str] = []

    by_identity: dict[str, set[str]] = {}
    for row in candidate_rows:
        by_identity.setdefault(row["metabolite_id"], set()).add(row["candidate_status"])
    occurrences = {(row["metabolite_id"], row["feature_id"]) for row in candidate_rows}
    recomputed = {
        "identities": len(by_identity),
        "occurrences": len(occurrences),
        "identities_accepted": sum(1 for s in by_identity.values() if s == {ACCEPTED}),
        "identities_needs_review": sum(1 for s in by_identity.values() if s & REVIEW_STATUSES),
        "identities_msi4_not_attempted": sum(
            1 for s in by_identity.values() if s == {MSI4_NOT_ATTEMPTED}
        ),
        "occurrences_accepted": _count_occurrences(candidate_rows, {ACCEPTED}),
        "occurrences_needs_review": _count_occurrences(candidate_rows, REVIEW_STATUSES),
        "occurrences_msi4_not_attempted": _count_occurrences(
            candidate_rows, {MSI4_NOT_ATTEMPTED}
        ),
        "ambiguous_structures": sum(1 for s in by_identity.values() if s == {AMBIGUOUS}),
        "mass_mismatches": sum(
            1
            for r in candidate_rows
            if r["candidate_status"] == NEEDS_REVIEW and r["mass_status"] == mass.MASS_MISMATCH
        ),
        "mass_not_evaluable": sum(
            1 for r in candidate_rows if r["mass_status"] == mass.MASS_NOT_EVALUABLE
        ),
        "requests": len(resolution.retrievals),
    }
    for name, value in recomputed.items():
        if resolution.summary.get(name) != value:
            problems.append(
                f"summary.{name}: the tables count {value}, the summary says "
                f"{resolution.summary.get(name)}"
            )
    problems.extend(_check_retrievals(resolution))
    problems.extend(_check_handoff_tables(resolution))
    return problems


def _check_retrievals(resolution: Resolution) -> list[str]:
    problems: list[str] = []
    ids = [str(entry.get("retrieval_id")) for entry in resolution.retrievals]
    if ids != [f"R{number:04d}" for number in range(1, len(ids) + 1)]:
        problems.append("retrievals: ids are not R0001, R0002, ... in request order")
    known = set(ids)
    for entry in resolution.evidence:
        unknown = sorted(set(entry["retrieval_ids"]) - known)  # type: ignore[arg-type]
        if unknown:
            problems.append(
                f"evidence of {entry['metabolite_id']}: unknown retrieval ids "
                + ", ".join(unknown)
            )
    return problems


def _check_handoff_tables(resolution: Resolution) -> list[str]:
    """stp_input.tsv lists exactly the accepted candidates; the draft mirrors it."""
    problems: list[str] = []
    accepted: dict[str, tuple[str, str, str]] = {}
    for row in resolution.candidate_rows:
        if row["candidate_status"] != ACCEPTED or row["candidate_rank"] != "1":
            continue
        seen = (row["name"], row["smiles"], row["pubchem_cid"])
        if accepted.setdefault(row["metabolite_id"], seen) != seen:
            problems.append(f"{row['metabolite_id']}: accepted rows disagree on the structure")
    from_stp = {
        row["metabolite_id"]: (row["name"], row["smiles"]) for row in resolution.stp_input_rows
    }
    expected = {mid: (value[0], value[1]) for mid, value in accepted.items()}
    if from_stp != expected:
        problems.append(f"{STP_INPUT_NAME} does not list exactly the accepted candidates")
    draft = sorted(
        (row["name"], row["pubchem_cid"], row["smiles"]) for row in resolution.compounds_draft_rows
    )
    if draft != sorted((value[0], value[2], value[1]) for value in accepted.values()):
        problems.append(f"{COMPOUNDS_DRAFT_NAME} does not mirror {STP_INPUT_NAME}")
    return problems
