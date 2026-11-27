"""The metabolites import stage: identity/occurrence registration and audit.

``run_metabolites_import`` reads ``inputs.metabolites``, registers identities
and occurrences, writes ``metabolites_registered.tsv``,
``metabolite_identities.tsv`` and ``metabolites_audit.json`` under a staged
run directory, and closes with a ``run_manifest.json``. The stage is purely
local: it never contacts PubChem and never writes a ``compound_id``. That
binding is made after ``rnp structures resolve`` and the manual
SwissTargetPrediction step, when the filled ``compounds_draft.tsv`` has been
ingested and is bridged to the accepted metabolites
(``rnp.metabolites.bridge``).
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

import jsonschema

from ..config import RunConfig, load_schema, validate_document
from ..errors import InputError, SchemaViolation
from ..io.tables import read_table, write_table
from ..output import staged_output
from ..provenance import build_manifest, sha256_file, utc_now_iso, write_json
from .adducts import load_adducts
from .identities import (
    AUDIT_NAME,
    IDENTITIES_COLUMNS,
    IDENTITIES_NAME,
    MANIFEST_NAME,
    REGISTERED_COLUMNS,
    RULE_VERSION,
    TABLE_NAME,
    register_metabolites,
)


def _run_id(config: RunConfig, override: str | None, now: str) -> str:
    if override:
        base = override
    else:
        stamp = now.replace("-", "").replace(":", "")
        base = f"{stamp}_{config.sha256[:8]}"
    return f"{base}_metabolites"


def _validate_rows(rows: list[dict[str, str]], schema_name: str, table: str) -> list[str]:
    """Validate every output row against its row schema; return problem strings."""
    schema = load_schema(schema_name)
    validator = jsonschema.Draft202012Validator(schema)
    problems: list[str] = []
    for index, row in enumerate(rows, start=1):
        label = row.get("feature_id", row.get("metabolite_id", str(index)))
        for error in sorted(validator.iter_errors(row), key=lambda e: list(e.absolute_path)):
            problems.append(f"{table} row {index} ({label}): {error.message}")
    return problems


def _recompute_table_counts(registration) -> dict[str, int]:
    """Counts that follow from the two output tables alone.

    Used by ``_self_check`` as an independent recomputation of the summary.
    All 11 summary counts follow from the two output tables: every
    occurrence carries its canonical neutral mass and its explicit
    identifiers verbatim.
    """
    registered = registration.registered_rows
    identities = registration.identity_rows
    return {
        "occurrences": len(registered),
        "occurrences_accepted": sum(
            1 for row in registered if row["feature_status"] == "accepted"
        ),
        "occurrences_quarantined": sum(
            1 for row in registered if row["feature_status"] == "quarantined"
        ),
        "occurrences_with_mass": sum(1 for row in registered if row["neutral_mass"]),
        "occurrences_with_explicit_identifier": sum(
            1
            for row in registered
            if row["pubchem_cid"] or row["inchikey"]
        ),
        "msi4_identifier_supplied": sum(
            1
            for row in registered
            if "msi4_identifier_supplied" in row["issue_codes"].split(";")
        ),
        "msi4_not_attempted": sum(
            1
            for row in registered
            if "msi4_not_attempted" in row["issue_codes"].split(";")
        ),
        "identities": len(identities),
        "identities_needs_review": sum(
            1 for row in identities if row["identity_status"] == "needs_review"
        ),
        "errors": sum(1 for row in identities if row["issue_codes"] == "identity_conflict"),
        "warnings": sum(
            1
            for row in registered
            for code in row["issue_codes"].split(";")
            if code.startswith("msi4_")
        ),
    }


def _self_check(registration) -> list[str]:
    """Cross-check tables, audit counts and row schemas before anything ships.

    A returned problem list means an internal inconsistency (a bug), not a
    data problem: the caller raises :class:`rnp.errors.SchemaViolation`.
    """
    problems = _validate_rows(
        registration.registered_rows, "metabolites_registered_row", TABLE_NAME
    )
    problems.extend(
        _validate_rows(
            registration.identity_rows, "metabolite_identities_row", IDENTITIES_NAME
        )
    )

    recomputed = _recompute_table_counts(registration)
    for key in sorted(recomputed):
        if recomputed[key] != registration.summary[key]:
            problems.append(
                f"summary field {key}: summary says {registration.summary[key]},"
                f" tables say {recomputed[key]}"
            )

    status_by_id = {
        row["metabolite_id"]: row["identity_status"] for row in registration.identity_rows
    }
    for row in registration.registered_rows:
        expected = (
            "quarantined"
            if status_by_id[row["metabolite_id"]] == "needs_review"
            else "accepted"
        )
        if row["feature_status"] != expected:
            problems.append(
                f"occurrence {row['feature_id']} has feature_status"
                f" {row['feature_status']} but its identity"
                f" {row['metabolite_id']} is {status_by_id[row['metabolite_id']]}"
            )

    table_ids = {row["metabolite_id"] for row in registration.registered_rows}
    identity_ids = {row["metabolite_id"] for row in registration.identity_rows}
    if table_ids != identity_ids:
        problems.append(
            "metabolite_id sets differ between the occurrence table and the identity table"
        )

    if len(status_by_id) != len(registration.identity_rows):
        problems.append("metabolite_id is not unique in metabolite_identities.tsv")

    evidence_ids = {str(item["feature_id"]) for item in registration.evidence}
    row_ids = {row["feature_id"] for row in registration.registered_rows}
    if not evidence_ids <= row_ids:
        problems.append("audit evidence references unknown feature_id values")

    return problems


def _audit(
    *,
    config: RunConfig,
    metabolites_path: Path,
    metabolite_rows: list[dict[str, str]],
    registration,
    stage_status: str,
    registered_sha: str,
    identities_sha: str,
) -> dict[str, Any]:
    """Build the metabolites_audit.json document (schema metabolites_audit)."""
    audit: dict[str, Any] = {
        "schema_version": "1.0",
        "generated_by": "rnp metabolites import",
        "stage_status": stage_status,
        "config": {"path": str(config.path), "sha256": config.sha256},
        "inputs": {
            "metabolites": {
                "path": str(metabolites_path),
                "sha256": sha256_file(metabolites_path),
                "rows": len(metabolite_rows),
            }
        },
        "rule_versions": {"metabolite_identity": RULE_VERSION},
        "summary": dict(registration.summary),
        "issues": list(registration.issues),
        "notes": list(registration.notes),
        "metabolites_registered_sha256": registered_sha,
        "metabolite_identities_sha256": identities_sha,
    }
    if registration.evidence:
        audit["evidence"] = list(registration.evidence)
    return audit


def run_metabolites_import(
    config: RunConfig,
    *,
    run_id: str | None = None,
    force: bool = False,
    now: Callable[[], str] = utc_now_iso,
) -> dict[str, Any]:
    """Run the metabolites import stage and return its summary."""
    if "metabolites" not in config.data["inputs"]:
        raise InputError(
            "the run config has no inputs.metabolites: add it to run this command"
        )
    metabolites_path = config.input_path("metabolites")
    if not metabolites_path.is_file():
        raise InputError(f"inputs.metabolites is not a file: {metabolites_path}")
    rules = load_adducts()
    raw_rows = read_table(metabolites_path)
    if not raw_rows:
        raise InputError(f"{metabolites_path.name}: feature table is empty")

    registration = register_metabolites(raw_rows, rules)
    problems = _self_check(registration)
    if problems:
        raise SchemaViolation(
            "the metabolites stage is internally inconsistent", details=problems
        )

    started_at = now()
    run = _run_id(config, run_id, started_at)
    run_dir = config.output_dir / run
    stage_status = (
        "partial"
        if registration.summary["occurrences_quarantined"]
        else "complete"
    )

    with staged_output(run_dir, force=force) as work:
        write_table(work / TABLE_NAME, registration.registered_rows, list(REGISTERED_COLUMNS))
        registered_sha = sha256_file(work / TABLE_NAME)
        write_table(
            work / IDENTITIES_NAME, registration.identity_rows, list(IDENTITIES_COLUMNS)
        )
        identities_sha = sha256_file(work / IDENTITIES_NAME)

        audit = _audit(
            config=config,
            metabolites_path=metabolites_path,
            metabolite_rows=raw_rows,
            registration=registration,
            stage_status=stage_status,
            registered_sha=registered_sha,
            identities_sha=identities_sha,
        )
        validate_document(audit, "metabolites_audit", "metabolites audit")
        write_json(work / AUDIT_NAME, audit)

        manifest = build_manifest(
            run_id=run,
            command="metabolites import",
            args={"config": str(config.path)},
            config=config,
            inputs=[config.path, metabolites_path],
            parents=[],
            started_at=started_at,
            finished_at=now(),
            exit_code=0 if stage_status == "complete" else 3,
            stage_status=stage_status,
            overwritten=force,
        )
        validate_document(manifest, "run_manifest", "run manifest")
        write_json(work / MANIFEST_NAME, manifest)

    return {
        "status": "ok" if stage_status == "complete" else "partial",
        "stage_status": stage_status,
        "run_id": run,
        "run_dir": str(run_dir),
        "summary": dict(registration.summary),
        "quarantine": [
            row["feature_id"]
            for row in registration.registered_rows
            if row["feature_status"] == "quarantined"
        ],
        "identities_needs_review": [
            row["metabolite_id"]
            for row in registration.identity_rows
            if row["identity_status"] == "needs_review"
        ],
    }
