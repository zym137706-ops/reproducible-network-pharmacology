"""The ``rnp structures resolve`` stage: load, look up, write, verify (entry B).

Every lookup happens in memory first. Only when every identity has been
decided is the stage directory written, so a failed PubChem request leaves no
half-finished run behind (exit 1, nothing written). Identities that need a
researcher are written with their candidates and the audit, and the stage is
``partial`` (exit 3).

``--verify`` reads the audit and hashes the tables and every frozen response
body again. It opens no connection.
"""

from __future__ import annotations

import json
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import jsonschema

from ..acquire.transport import DEFAULT_TIMEOUT, FetchRequest, FetchResponse, urllib_fetcher
from ..config import RunConfig, load_schema, validate_document
from ..errors import InputError, RnpError, SchemaViolation
from ..io.tables import read_table, write_table
from ..output import staged_output
from ..provenance import build_manifest, sha256_file, utc_now_iso, write_json
from ..structures import chem
from .adducts import load_adducts
from .identities import AUDIT_NAME as METABOLITES_AUDIT_NAME
from .identities import IDENTITIES_NAME, MANIFEST_NAME, TABLE_NAME
from .pubchem import ROOT_URL, SERVICE, PubChemClient, extended_path
from .resolve import (
    ACCEPTED,
    CANDIDATES_COLUMNS,
    CANDIDATES_NAME,
    COMPOUNDS_DRAFT_COLUMNS,
    COMPOUNDS_DRAFT_NAME,
    RULE_VERSION,
    STP_INPUT_COLUMNS,
    STP_INPUT_NAME,
    resolve_identities,
    self_check,
)

AUDIT_NAME = "resolution_audit.json"
STAGE_FILES: tuple[str, ...] = (
    CANDIDATES_NAME,
    STP_INPUT_NAME,
    COMPOUNDS_DRAFT_NAME,
    AUDIT_NAME,
    MANIFEST_NAME,
)
METABOLITES_FILES: tuple[str, ...] = (
    TABLE_NAME,
    IDENTITIES_NAME,
    METABOLITES_AUDIT_NAME,
    MANIFEST_NAME,
)

DEFAULT_TOLERANCE_PPM = 10
DEFAULT_CACHE_DIR = "data/cache/pubchem/"

Fetcher = Callable[[FetchRequest], FetchResponse]


@dataclass(frozen=True)
class ResolveOptions:
    """The optional ``resolve`` block of the run config."""

    tolerance_ppm: int
    cache_dir: Path


@dataclass(frozen=True)
class MetabolitesStage:
    """A stage directory written by ``rnp metabolites import``, checked against its audit."""

    directory: Path
    registered_rows: list[dict[str, str]]
    identity_rows: list[dict[str, str]]
    audit: dict[str, Any]
    manifest: dict[str, Any]
    hashes: dict[str, str]

    def path(self, name: str) -> Path:
        return self.directory / name


def resolve_options(config: RunConfig) -> ResolveOptions:
    """Read ``resolve.tolerance_ppm`` and ``resolve.cache_dir`` (defaults apply)."""
    block = config.data.get("resolve", {})
    return ResolveOptions(
        tolerance_ppm=int(block.get("tolerance_ppm", DEFAULT_TOLERANCE_PPM)),
        cache_dir=config.resolve(block.get("cache_dir", DEFAULT_CACHE_DIR)),
    )


def _base_run_id(config: RunConfig, override: str | None, now: str) -> str:
    if override:
        return override
    stamp = now.replace("-", "").replace(":", "")
    return f"{stamp}_{config.sha256[:8]}"


def _read_json(path: Path) -> dict[str, Any]:
    try:
        with path.open("r", encoding="utf-8") as handle:
            document = json.load(handle)
    except (OSError, UnicodeDecodeError, ValueError) as error:
        raise InputError(f"cannot read {path.name}: {error}") from error
    if not isinstance(document, dict):
        raise InputError(f"{path.name} is not a JSON object")
    return document


def _validate_rows(
    rows: list[dict[str, str]], schema_name: str, table: str
) -> list[str]:
    """Validate every row against its row schema; return problem strings."""
    validator = jsonschema.Draft202012Validator(load_schema(schema_name))
    problems: list[str] = []
    for index, row in enumerate(rows, start=1):
        label = row.get("feature_id", row.get("metabolite_id", str(index)))
        for error in sorted(validator.iter_errors(row), key=lambda e: list(e.absolute_path)):
            problems.append(f"{table} row {index} ({label}): {error.message}")
    return problems


def load_metabolites_stage(directory: Path) -> MetabolitesStage:
    """Read the two tables of a metabolites stage and check them against its audit."""
    missing = [name for name in METABOLITES_FILES if not (directory / name).is_file()]
    if missing:
        raise InputError(
            f"not a metabolites stage directory: {directory}",
            details=[f"missing {name}" for name in missing]
            + ["pass the directory written by 'rnp metabolites import'"],
        )
    audit = _read_json(directory / METABOLITES_AUDIT_NAME)
    validate_document(audit, "metabolites_audit", "metabolites audit")
    manifest = _read_json(directory / MANIFEST_NAME)
    validate_document(manifest, "run_manifest", "run manifest")
    problems = _validate_rows(
        read_table(directory / TABLE_NAME), "metabolites_registered_row", TABLE_NAME
    )
    problems += _validate_rows(
        read_table(directory / IDENTITIES_NAME), "metabolite_identities_row", IDENTITIES_NAME
    )
    stage = MetabolitesStage(
        directory=directory,
        registered_rows=read_table(directory / TABLE_NAME),
        identity_rows=read_table(directory / IDENTITIES_NAME),
        audit=audit,
        manifest=manifest,
        hashes={name: sha256_file(directory / name) for name in METABOLITES_FILES},
    )
    if stage.hashes[TABLE_NAME] != audit.get("metabolites_registered_sha256"):
        problems.append(f"{TABLE_NAME} does not match the hash in {METABOLITES_AUDIT_NAME}")
    if stage.hashes[IDENTITIES_NAME] != audit.get("metabolite_identities_sha256"):
        problems.append(f"{IDENTITIES_NAME} does not match the hash in {METABOLITES_AUDIT_NAME}")
    if problems:
        raise InputError(
            f"the metabolites stage is inconsistent with its own audit: {directory}",
            details=problems,
        )
    return stage


def run_structures_resolve(
    config: RunConfig,
    *,
    metabolites_dir: Path,
    run_id: str | None = None,
    force: bool = False,
    fetcher: Fetcher = urllib_fetcher,
    now: Callable[[], str] = utc_now_iso,
    clock: Callable[[], float] = time.monotonic,
    sleep: Callable[[float], None] = time.sleep,
    timeout: float = DEFAULT_TIMEOUT,
) -> dict[str, Any]:
    """Run the resolve stage and return its summary."""
    started_at = now()
    options = resolve_options(config)
    toolkit_version = chem.toolkit_version()  # ChemUnavailable (exit 2) before any request
    rules = load_adducts()
    stage = load_metabolites_stage(Path(metabolites_dir).resolve())

    client = PubChemClient(
        cache_dir=options.cache_dir,
        fetcher=fetcher,
        timeout=timeout,
        now=now,
        clock=clock,
        sleep=sleep,
    )
    resolution = resolve_identities(
        client,
        stage.registered_rows,
        stage.identity_rows,
        rules,
        tolerance_ppm=options.tolerance_ppm,
    )
    problems = self_check(resolution)
    problems += _validate_rows(
        resolution.candidate_rows, "resolution_candidates_row", CANDIDATES_NAME
    )
    problems += _validate_rows(resolution.stp_input_rows, "stp_input_row", STP_INPUT_NAME)
    problems += _validate_rows(
        resolution.compounds_draft_rows, "compounds_draft_row", COMPOUNDS_DRAFT_NAME
    )
    if problems:
        raise SchemaViolation("the structures stage is internally inconsistent", details=problems)

    base = _base_run_id(config, run_id, started_at)
    run = f"{base}_structures"
    run_dir = config.output_dir / run
    stage_status = (
        "complete" if not resolution.identities_needs_review else "partial"
    )

    with staged_output(run_dir, force=force) as work:
        write_table(work / CANDIDATES_NAME, resolution.candidate_rows, list(CANDIDATES_COLUMNS))
        candidates_sha = sha256_file(work / CANDIDATES_NAME)
        write_table(work / STP_INPUT_NAME, resolution.stp_input_rows, list(STP_INPUT_COLUMNS))
        stp_sha = sha256_file(work / STP_INPUT_NAME)
        write_table(
            work / COMPOUNDS_DRAFT_NAME,
            resolution.compounds_draft_rows,
            list(COMPOUNDS_DRAFT_COLUMNS),
        )
        draft_sha = sha256_file(work / COMPOUNDS_DRAFT_NAME)

        audit = _audit(
            config=config,
            stage=stage,
            resolution=resolution,
            stage_status=stage_status,
            options=options,
            client=client,
            toolkit_version=toolkit_version,
            rules_version=rules.schema_version,
            candidates_sha=candidates_sha,
            stp_sha=stp_sha,
            draft_sha=draft_sha,
        )
        validate_document(audit, "resolution_audit", "resolution audit")
        write_json(work / AUDIT_NAME, audit)

        manifest = build_manifest(
            run_id=run,
            command="structures resolve",
            args={
                "config": str(config.path),
                "metabolites": str(stage.directory),
                "tolerance_ppm": options.tolerance_ppm,
                "rule_version": RULE_VERSION,
            },
            config=config,
            inputs=[stage.path(name) for name in METABOLITES_FILES],
            parents=[
                {
                    "stage": "metabolites",
                    "dir": str(stage.directory),
                    "audit": METABOLITES_AUDIT_NAME,
                    "audit_sha256": stage.hashes[METABOLITES_AUDIT_NAME],
                    "stage_status": stage.manifest.get("stage_status"),
                    "status_override": False,
                }
            ],
            started_at=started_at,
            finished_at=now(),
            exit_code=0 if stage_status == "complete" else 3,
            stage_status=stage_status,
            overwritten=force,
        )
        manifest["dependencies"]["rdkit"] = toolkit_version
        validate_document(manifest, "run_manifest", "run manifest")
        write_json(work / MANIFEST_NAME, manifest)

    return {
        "status": "ok" if stage_status == "complete" else "partial",
        "stage_status": stage_status,
        "run_id": run,
        "run_dir": str(run_dir),
        "summary": dict(resolution.summary),
        "identities_needs_review": resolution.identities_needs_review,
    }


def _audit(
    *,
    config: RunConfig,
    stage: MetabolitesStage,
    resolution: Any,
    stage_status: str,
    options: ResolveOptions,
    client: PubChemClient,
    toolkit_version: str,
    rules_version: str,
    candidates_sha: str,
    stp_sha: str,
    draft_sha: str,
) -> dict[str, Any]:
    """Build the resolution_audit.json document (schema resolution_audit)."""
    return {
        "schema_version": "1.0",
        "generated_by": "rnp structures resolve",
        "stage_status": stage_status,
        "config": {"path": str(config.path), "sha256": config.sha256},
        "inputs": {
            "metabolites_registered": {
                "path": str(stage.path(TABLE_NAME)),
                "sha256": stage.hashes[TABLE_NAME],
                "rows": len(stage.registered_rows),
            },
            "metabolite_identities": {
                "path": str(stage.path(IDENTITIES_NAME)),
                "sha256": stage.hashes[IDENTITIES_NAME],
                "rows": len(stage.identity_rows),
            },
            "metabolites_audit": {
                "path": str(stage.path(METABOLITES_AUDIT_NAME)),
                "sha256": stage.hashes[METABOLITES_AUDIT_NAME],
            },
            "metabolites_manifest": {
                "path": str(stage.path(MANIFEST_NAME)),
                "sha256": stage.hashes[MANIFEST_NAME],
            },
        },
        "lookup": {
            "service": SERVICE,
            "root_url": ROOT_URL,
            "tolerance_ppm": options.tolerance_ppm,
            "min_interval_seconds": client.min_interval,
            "user_agent": client.user_agent,
            "cache_dir": str(client.cache_dir.resolve()),
        },
        "rule_versions": {
            "metabolite_identity": stage.audit["rule_versions"]["metabolite_identity"],
            "adduct_rules": rules_version,
            "structure_resolution": RULE_VERSION,
        },
        "toolkit": {"name": chem.TOOLKIT, "version": toolkit_version},
        "summary": dict(resolution.summary),
        "issues": list(resolution.issues),
        "notes": list(resolution.notes),
        "retrievals": list(resolution.retrievals),
        "evidence": list(resolution.evidence),
        "resolution_candidates_sha256": candidates_sha,
        "stp_input_sha256": stp_sha,
        "compounds_draft_sha256": draft_sha,
    }


def verify_resolution(directory: Path) -> list[str]:
    """Offline check of a stage directory against its audit; return the problems."""
    directory = Path(directory)
    missing = [name for name in STAGE_FILES if not (directory / name).is_file()]
    if missing:
        raise InputError(
            f"not a structures stage directory: {directory}",
            details=[f"missing {name}" for name in missing]
            + ["a directory without resolution_audit.json is an interrupted run"],
        )
    problems: list[str] = []
    audit = _read_json(directory / AUDIT_NAME)
    manifest = _read_json(directory / MANIFEST_NAME)
    for document, schema_name, what in (
        (audit, "resolution_audit", "resolution audit"),
        (manifest, "run_manifest", "run manifest"),
    ):
        try:
            validate_document(document, schema_name, what)
        except RnpError as error:
            problems.extend(error.render().splitlines())

    tables: dict[str, list[dict[str, str]]] = {}
    for table, key, schema_name in (
        (CANDIDATES_NAME, "resolution_candidates_sha256", "resolution_candidates_row"),
        (STP_INPUT_NAME, "stp_input_sha256", "stp_input_row"),
        (COMPOUNDS_DRAFT_NAME, "compounds_draft_sha256", "compounds_draft_row"),
    ):
        digest = sha256_file(directory / table)
        if audit.get(key) != digest:
            problems.append(f"{table}: sha256 is {digest}, the audit recorded {audit.get(key)}")
        try:
            rows = read_table(directory / table)
            problems.extend(_validate_rows(rows, schema_name, table))
        except RnpError as error:
            problems.append(error.render())
            rows = []
        tables[table] = rows

    accepted = {
        (row["metabolite_id"], row["name"], row["smiles"])
        for row in tables[CANDIDATES_NAME]
        if row.get("candidate_status") == ACCEPTED
    }
    for row in tables[STP_INPUT_NAME]:
        key = (row.get("metabolite_id", ""), row.get("name", ""), row.get("smiles", ""))
        if key not in accepted:
            problems.append(
                f"{STP_INPUT_NAME}: {key[0] or '?'} is not an accepted candidate"
            )

    lookup = audit.get("lookup") if isinstance(audit.get("lookup"), dict) else {}
    cache_dir = Path(str(lookup.get("cache_dir", ""))).resolve()
    retrievals = audit.get("retrievals") if isinstance(audit.get("retrievals"), list) else []
    for entry in retrievals:
        if not isinstance(entry, dict):
            continue
        label = str(entry.get("retrieval_id", "?"))
        target = (cache_dir / str(entry.get("cache_file", ""))).resolve()
        readable = extended_path(target)
        if not target.is_relative_to(cache_dir) or not readable.is_file():
            problems.append(f"{label}: frozen response is missing: {target}")
            continue
        digest = sha256_file(readable)
        if digest != entry.get("sha256"):
            problems.append(
                f"{label}: {target.name} hashes to {digest}, the audit recorded "
                f"{entry.get('sha256')}"
            )
        size = readable.stat().st_size
        if size != entry.get("size"):
            problems.append(
                f"{label}: {target.name} has {size} bytes, the audit "
                f"recorded {entry.get('size')}"
            )
    return problems
