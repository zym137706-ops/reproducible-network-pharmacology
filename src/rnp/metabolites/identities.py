"""Metabolite identity and occurrence registration for upstream entry B.

Reads an annotated feature table (one row per detected feature) and groups
rows into metabolite identities. The identity key is the normalized compound
name (whitespace-collapsed, casefolded): rows that carry the same name share
one identity and one ``metabolite_id`` even when they belong to different
sample groups. One identity therefore owns one or more *occurrences*.

The stage is purely local: identifiers given on the input rows are echoed
verbatim and nothing is looked up. Every occurrence gets one canonical
neutral mass, taken from the input rows themselves: an explicit
``neutral_mass`` column, or the exact-mass conversion of a complete
``mz``/``adduct``/``charge`` triple against ``rules/adducts.yaml``. That
mass is what the occurrences of one identity are compared with, and
``rnp structures resolve`` carries it into the ppm reconciliation against
candidate structures.

All unusable rows are collected and reported together (row number, reason)
before anything is written; the stage never drops or silently repairs a row.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation

from rnp.errors import InputError
from rnp.io.tables import clean_text
from rnp.metabolites.adducts import AdductRules, neutral_mass_from_mz

#: Version of the identity/occurrence registration rules, recorded in the
#: stage audit so a later re-import can be compared rule-for-rule.
RULE_VERSION = "v0.3.0-metabolite-identity"

TABLE_NAME = "metabolites_registered.tsv"
IDENTITIES_NAME = "metabolite_identities.tsv"
AUDIT_NAME = "metabolites_audit.json"
MANIFEST_NAME = "run_manifest.json"

#: Column order of metabolites_registered.tsv (also the JSON Schema order).
REGISTERED_COLUMNS: tuple[str, ...] = (
    "feature_id",
    "metabolite_id",
    "name",
    "pubchem_cid",
    "inchikey",
    "formula",
    "mz",
    "adduct",
    "charge",
    "ion_mode",
    "neutral_mass",
    "rt_seconds",
    "msi_level",
    "intensity",
    "sample_group",
    "source_record_id",
    "feature_status",
    "issue_codes",
)

#: Column order of metabolite_identities.tsv.
IDENTITIES_COLUMNS: tuple[str, ...] = (
    "metabolite_id",
    "name",
    "formula",
    "neutral_mass",
    "identity_status",
    "n_occurrences",
    "n_groups",
    "issue_codes",
)

#: Input columns that must be non-empty on every row.
REQUIRED_INPUT_COLUMNS: tuple[str, ...] = ("feature_id", "name", "source_record_id")

#: MSI levels the stage accepts. An empty cell becomes ``not_evaluated``;
#: the algorithm never raises an MSI level on its own.
MSI_LEVELS: frozenset[str] = frozenset({"1", "2", "3", "4"})

#: Relative tolerance (ppm) used to decide whether neutral masses seen
#: inside one identity agree. It mirrors the default tolerance of the
#: ``rnp structures resolve`` reconciliation so both stages flag the same
#: disagreements. Not configurable: the import stage stays deterministic.
IDENTITY_MASS_TOLERANCE_PPM = Decimal("10")

_SIGNED_INT = re.compile(r"^[+-]?[0-9]+$")
_UNSIGNED_DECIMAL = re.compile(r"^[0-9]+(\.[0-9]+)?$")
_INCHIKEY = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
_FORMULA = re.compile(r"^(?:[A-Z][a-z]?[0-9]*)+[+-]?$")
_NO_WHITESPACE = re.compile(r"^[^\s]+$")


@dataclass(frozen=True)
class Registration:
    """Registration result for one feature table.

    ``registered_rows`` keeps the input row order (one row per occurrence);
    ``identity_rows`` is ordered by first appearance of the identity name.
    ``issues`` and ``evidence`` follow the ``metabolites_audit`` schema;
    ``notes`` carries deterministic annotations of rule semantics.
    """

    registered_rows: list[dict[str, str]]
    identity_rows: list[dict[str, str]]
    issues: list[dict[str, object]]
    evidence: list[dict[str, object]]
    notes: list[dict[str, str]]
    summary: dict[str, int]


def _bad_decimal(value: str, what: str, row_no: int) -> str:
    return f"row {row_no}: {what} is not a non-negative decimal number: {value!r}"


def _parse_decimal(value: str, what: str, details: list[str], row_no: int) -> Decimal | None:
    if not _UNSIGNED_DECIMAL.match(value):
        details.append(_bad_decimal(value, what, row_no))
        return None
    try:
        return Decimal(value)
    except InvalidOperation:  # pragma: no cover - the regex excludes it
        details.append(_bad_decimal(value, what, row_no))
        return None


def _parse_evidence_refs(raw: str, details: list[str], row_no: int) -> list[str]:
    """Split the free-text evidence_refs cell into a list of strings.

    Accepts a JSON array of strings or a semicolon-separated list; empty
    entries are dropped. A cell that looks like JSON but does not parse is
    a hard error (explicit failure over silent recovery).
    """
    text = clean_text(raw)
    if not text:
        return []
    if text.startswith("["):
        try:
            parsed = json.loads(text)
        except json.JSONDecodeError as exc:
            details.append(f"row {row_no}: evidence_refs looks like JSON but does not parse: {exc}")
            return []
        if not isinstance(parsed, list) or not all(isinstance(item, str) for item in parsed):
            details.append(f"row {row_no}: evidence_refs JSON must be an array of strings")
            return []
        return [clean_text(item) for item in parsed if clean_text(item)]
    return [clean_text(part) for part in text.split(";") if clean_text(part)]


def _identity_key(name: str) -> str:
    """Identity key of a compound name: whitespace-collapsed, casefolded.

    Deliberately not ``rnp.io.tables.name_key``: the identity key only
    normalizes whitespace and case, so ``D-(+)-Gallic acid`` and
    ``gallic acid`` stay different identities until a curator merges them.
    """
    return clean_text(name).casefold()


def _value_rows(members: list[dict[str, object]], field: str) -> list[tuple[str, int]]:
    """Distinct non-empty values of a field with the first row carrying each.

    Used to build deterministic conflict messages such as
    ``formula C7H6O5 (row 2) vs C7H6O6 (row 5)``.
    """
    pairs: list[tuple[str, int]] = []
    seen: set[str] = set()
    for member in members:
        value = str(member[field])
        if value and value not in seen:
            seen.add(value)
            pairs.append((value, int(member["row_no"])))
    return pairs


def _format_mass(mass: Decimal) -> str:
    """Plain decimal text without trailing zeros.

    ``Decimal`` addition keeps the largest operand scale, so a converted mass can
    end in a zero (``169.014246824609 + 1.007276466621`` -> ``170.021523291230``).
    ``normalize`` drops the trailing zero but may switch to exponent notation
    (``100`` -> ``1E+2``); ``format(..., "f")`` renders the normalized value in
    plain notation instead.
    """
    return format(mass.normalize(), "f")


def _canonical_mass(
    neutral_mass: Decimal | None,
    mz: Decimal | None,
    adduct_name: str,
    rules: AdductRules,
) -> Decimal | None:
    """Exact-mass neutral mass of one occurrence, or None when unknown.

    An explicit ``neutral_mass`` column wins over an ``mz`` conversion; an
    unknown adduct never yields a mass.
    """
    if neutral_mass is not None:
        return neutral_mass
    if mz is None:
        return None
    adduct = rules.get(adduct_name)
    if adduct is None:
        return None
    return neutral_mass_from_mz(mz, adduct)


def register_metabolites(rows: list[dict[str, str]], rules: AdductRules) -> Registration:
    """Group feature-table rows into identities and occurrences.

    Raises :class:`rnp.errors.InputError` with one detail per offending row
    when any input cell is unusable; nothing is written in that case.
    """
    if not rows:
        raise InputError("metabolites import: the feature table has no data rows")

    details: list[str] = []
    parsed: list[dict[str, object]] = []
    seen_features: set[str] = set()
    unknown_adducts: dict[str, int] = {}

    for index, raw in enumerate(rows):
        row_no = index + 1

        feature_id = clean_text(raw.get("feature_id", ""))
        if not feature_id:
            details.append(f"row {row_no}: feature_id is empty")
        elif not _NO_WHITESPACE.match(feature_id):
            details.append(f"row {row_no}: feature_id contains whitespace: {feature_id!r}")
        elif feature_id in seen_features:
            details.append(f"row {row_no}: duplicate feature_id: {feature_id}")
        else:
            seen_features.add(feature_id)

        name = clean_text(raw.get("name", ""))
        if not name:
            details.append(f"row {row_no}: name is empty")

        source_record_id = clean_text(raw.get("source_record_id", ""))
        if not source_record_id:
            details.append(f"row {row_no}: source_record_id is empty")
        elif not _NO_WHITESPACE.match(source_record_id):
            details.append(
                f"row {row_no}: source_record_id contains whitespace: {source_record_id!r}"
            )

        pubchem_cid = clean_text(raw.get("pubchem_cid", ""))
        if pubchem_cid and not pubchem_cid.isdigit():
            details.append(f"row {row_no}: pubchem_cid must be numeric: {pubchem_cid!r}")
        inchikey = clean_text(raw.get("inchikey", ""))
        if inchikey and not _INCHIKEY.match(inchikey):
            details.append(
                f"row {row_no}: inchikey is not a standard InChIKey (14-10-1, uppercase):"
                f" {inchikey!r}"
            )

        formula = clean_text(raw.get("formula", ""))
        if formula and not _FORMULA.match(formula):
            details.append(f"row {row_no}: formula is not parseable: {formula!r}")

        mz_text = clean_text(raw.get("mz", ""))
        adduct_name = clean_text(raw.get("adduct", ""))
        charge_text = clean_text(raw.get("charge", ""))
        ion_mode_in = clean_text(raw.get("ion_mode", ""))
        given = [bool(mz_text), bool(adduct_name), bool(charge_text)]
        if any(given) and not all(given):
            details.append(
                f"row {row_no}: mz/adduct/charge must be given together"
                f" (mz={bool(mz_text)}, adduct={bool(adduct_name)}, charge={bool(charge_text)})"
            )

        mz: Decimal | None = None
        charge: int | None = None
        adduct_rule = None
        ion_mode = ""
        if all(given):
            mz = _parse_decimal(mz_text, "mz", details, row_no)
            if not _SIGNED_INT.match(charge_text):
                details.append(f"row {row_no}: charge is not a signed integer: {charge_text!r}")
            else:
                charge = int(charge_text)
                if charge == 0:
                    details.append(f"row {row_no}: charge is zero")
            adduct_rule = rules.get(adduct_name)
            if adduct_rule is None:
                unknown_adducts[adduct_name] = unknown_adducts.get(adduct_name, 0) + 1
                if not ion_mode_in:
                    details.append(
                        f"row {row_no}: adduct {adduct_name!r} is not in rules/adducts.yaml"
                        " and ion_mode is missing: the ion mode cannot be recorded"
                    )
                elif ion_mode_in not in ("positive", "negative"):
                    details.append(
                        f"row {row_no}: ion_mode must be positive or negative: {ion_mode_in!r}"
                    )
                else:
                    ion_mode = ion_mode_in
            else:
                if charge is not None and charge != adduct_rule.charge:
                    details.append(
                        f"row {row_no}: charge {charge} does not match the {adduct_name}"
                        f" rule (expected {adduct_rule.charge})"
                    )
                if ion_mode_in and ion_mode_in != adduct_rule.ion_mode:
                    details.append(
                        f"row {row_no}: ion_mode {ion_mode_in!r} does not match the"
                        f" {adduct_name} rule ({adduct_rule.ion_mode})"
                    )
                ion_mode = adduct_rule.ion_mode
        elif ion_mode_in:
            details.append(
                f"row {row_no}: ion_mode is given without the mz/adduct/charge"
                " triple: it would be lost on output"
            )

        neutral_mass_text = clean_text(raw.get("neutral_mass", ""))
        neutral_mass = (
            _parse_decimal(neutral_mass_text, "neutral_mass", details, row_no)
            if neutral_mass_text
            else None
        )
        rt_seconds = clean_text(raw.get("rt_seconds", ""))
        if rt_seconds:
            _parse_decimal(rt_seconds, "rt_seconds", details, row_no)
        intensity = clean_text(raw.get("intensity", ""))
        if intensity:
            _parse_decimal(intensity, "intensity", details, row_no)

        msi_text = clean_text(raw.get("msi_level", ""))
        if msi_text and msi_text not in MSI_LEVELS:
            details.append(
                f"row {row_no}: msi_level must be 1, 2, 3 or 4"
                f" (empty means not evaluated): {msi_text!r}"
            )
        msi_level = msi_text if msi_text in MSI_LEVELS else "not_evaluated"

        sample_group = clean_text(raw.get("sample_group", ""))
        evidence_refs = _parse_evidence_refs(raw.get("evidence_refs", ""), details, row_no)

        mass = _canonical_mass(neutral_mass, mz, adduct_name, rules)
        parsed.append(
            {
                "row_no": row_no,
                "feature_id": feature_id,
                "name": name,
                "key": _identity_key(name),
                "pubchem_cid": pubchem_cid,
                "inchikey": inchikey,
                "formula": formula,
                "mz": mz_text,
                "adduct": adduct_name,
                "charge": charge_text,
                "ion_mode": ion_mode,
                "neutral_mass": _format_mass(mass) if mass is not None else "",
                "mass": mass,
                "rt_seconds": rt_seconds,
                "msi_level": msi_level,
                "intensity": intensity,
                "sample_group": sample_group,
                "source_record_id": source_record_id,
                "evidence_refs": evidence_refs,
            }
        )

    if details:
        raise InputError(
            "metabolites import: the feature table has unusable rows", details=details
        )

    groups: dict[str, list[dict[str, object]]] = {}
    for item in parsed:
        key = str(item["key"])
        groups.setdefault(key, []).append(item)

    identity_rows: list[dict[str, str]] = []
    registered_rows: list[dict[str, str]] = []
    issues: list[dict[str, object]] = []
    evidence: list[dict[str, object]] = []

    for group_no, members in enumerate(groups.values(), start=1):
        metabolite_id = f"MET{group_no:04d}"
        first = members[0]
        first_name = str(first["name"])
        conflicts: list[str] = []

        formula_pairs = _value_rows(members, "formula")
        if len(formula_pairs) > 1:
            conflicts.append(
                "formula " + " vs ".join(f"{value} (row {row})" for value, row in formula_pairs)
            )
        cid_pairs = _value_rows(members, "pubchem_cid")
        if len(cid_pairs) > 1:
            conflicts.append(
                "pubchem_cid " + " vs ".join(f"{value} (row {row})" for value, row in cid_pairs)
            )
        key_pairs = _value_rows(members, "inchikey")
        if len(key_pairs) > 1:
            conflicts.append(
                "inchikey " + " vs ".join(f"{value} (row {row})" for value, row in key_pairs)
            )

        masses: list[tuple[int, Decimal]] = [
            (int(member["row_no"]), member["mass"])
            for member in members
            if member["mass"] is not None
        ]
        if masses:
            baseline_row, baseline = masses[0]
            for member_row, mass in masses[1:]:
                if baseline != 0:
                    ppm = abs(mass - baseline) / baseline * Decimal("1000000")
                    if ppm <= IDENTITY_MASS_TOLERANCE_PPM:
                        continue
                elif mass == baseline:
                    continue
                conflicts.append(
                    f"neutral mass row {member_row} ({mass}) disagrees with"
                    f" row {baseline_row} ({baseline}) by more than"
                    f" {IDENTITY_MASS_TOLERANCE_PPM} ppm"
                )

        if conflicts:
            issues.append(
                {
                    "level": "error",
                    "code": "identity_conflict",
                    "source": "metabolites",
                    "row": int(first["row_no"]),
                    "metabolite_id": metabolite_id,
                    "message": (
                        f"identity {metabolite_id} ({first_name}): " + "; ".join(conflicts)
                    ),
                }
            )
            status = "needs_review"
        else:
            status = "active"

        canonical = masses[0][1] if masses else None
        identity_rows.append(
            {
                "metabolite_id": metabolite_id,
                "name": first_name,
                "formula": formula_pairs[0][0] if len(formula_pairs) == 1 else "",
                "neutral_mass": (
                    _format_mass(canonical)
                    if (canonical is not None and status == "active")
                    else ""
                ),
                "identity_status": status,
                "n_occurrences": str(len(members)),
                "n_groups": str(
                    len(
                        {
                            str(member["sample_group"])
                            for member in members
                            if member["sample_group"]
                        }
                    )
                ),
                "issue_codes": "identity_conflict" if conflicts else "",
            }
        )

        for member in members:
            warnings: list[str] = []
            if member["msi_level"] == "4":
                if member["pubchem_cid"] or member["inchikey"]:
                    code = "msi4_identifier_supplied"
                    message = (
                        "MSI level 4 with an explicit identifier (pubchem_cid or"
                        " inchikey): the structure will be determined by the"
                        " identifier, not by the name"
                    )
                else:
                    code = "msi4_not_attempted"
                    message = "MSI level 4 with a name only: no structure resolution is attempted"
                warnings.append(code)
                issues.append(
                    {
                        "level": "warning",
                        "code": code,
                        "source": "metabolites",
                        "row": int(member["row_no"]),
                        "metabolite_id": metabolite_id,
                        "message": message,
                    }
                )
            quarantined = status == "needs_review"
            codes = warnings + (["identity_conflict"] if quarantined else [])
            registered_rows.append(
                {
                    "feature_id": str(member["feature_id"]),
                    "metabolite_id": metabolite_id,
                    "name": str(member["name"]),
                    "pubchem_cid": str(member["pubchem_cid"]),
                    "inchikey": str(member["inchikey"]),
                    "formula": str(member["formula"]),
                    "mz": str(member["mz"]),
                    "adduct": str(member["adduct"]),
                    "charge": str(member["charge"]),
                    "ion_mode": str(member["ion_mode"]),
                    "neutral_mass": str(member["neutral_mass"]),
                    "rt_seconds": str(member["rt_seconds"]),
                    "msi_level": str(member["msi_level"]),
                    "intensity": str(member["intensity"]),
                    "sample_group": str(member["sample_group"]),
                    "source_record_id": str(member["source_record_id"]),
                    "feature_status": "quarantined" if quarantined else "accepted",
                    "issue_codes": ";".join(codes),
                }
            )
            if member["evidence_refs"]:
                evidence.append(
                    {
                        "metabolite_id": metabolite_id,
                        "feature_id": str(member["feature_id"]),
                        "refs": list(member["evidence_refs"]),
                    }
                )

    summary: dict[str, int] = {
        "occurrences": len(registered_rows),
        "occurrences_accepted": sum(
            1 for row in registered_rows if row["feature_status"] == "accepted"
        ),
        "occurrences_quarantined": sum(
            1 for row in registered_rows if row["feature_status"] == "quarantined"
        ),
        "occurrences_with_mass": sum(1 for item in parsed if item["mass"] is not None),
        "occurrences_with_explicit_identifier": sum(
            1 for item in parsed if item["pubchem_cid"] or item["inchikey"]
        ),
        "msi4_identifier_supplied": sum(
            1 for row in registered_rows if "msi4_identifier_supplied" in row["issue_codes"]
        ),
        "msi4_not_attempted": sum(
            1 for row in registered_rows if "msi4_not_attempted" in row["issue_codes"]
        ),
        "identities": len(identity_rows),
        "identities_needs_review": sum(
            1 for row in identity_rows if row["identity_status"] == "needs_review"
        ),
        "errors": sum(1 for issue in issues if issue["level"] == "error"),
        "warnings": sum(1 for issue in issues if issue["level"] == "warning"),
    }

    notes: list[dict[str, str]] = [
        {
            "code": "identity_mass_tolerance_ppm",
            "message": (
                "identity-internal neutral mass agreement uses 10 ppm, the same"
                " default tolerance as the resolve stage"
            ),
        }
    ]
    if unknown_adducts:
        listing = ", ".join(
            f"{name_value} x{count}" for name_value, count in sorted(unknown_adducts.items())
        )
        notes.append(
            {
                "code": "unknown_adduct",
                "message": (
                    "adducts not in rules/adducts.yaml were kept without a neutral"
                    f" mass: {listing}"
                ),
            }
        )

    return Registration(
        registered_rows=registered_rows,
        identity_rows=identity_rows,
        issues=issues,
        evidence=evidence,
        notes=notes,
        summary=summary,
    )
