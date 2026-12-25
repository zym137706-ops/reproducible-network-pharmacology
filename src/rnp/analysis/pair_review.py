"""Review a frozen nomination in a new directory with its own provenance."""

from __future__ import annotations

from pathlib import Path

from ..config import RunConfig, validate_document
from ..errors import InputError
from ..io.tables import write_table
from ..output import staged_output
from ..pairs import PAIR_COLUMNS
from ..pairs.review import DECISION_COLUMNS, apply_decisions, review_summary
from ..provenance import build_manifest, input_records, sha256_file, utc_now_iso, write_json
from ..structures.tables import read_rows
from .pairs import AUDIT, TABLE, _Chain, _derive

REVIEW_TABLE = "reviewed_pairs.tsv"
REVIEW_AUDIT = "pairs_review_audit.json"


def _verified_candidates(chain: _Chain, root: Path):
    audit, manifest = chain.stage(root, "pairs nominate", AUDIT, "pairs_audit")
    if (
        manifest["parents"] != audit["parents"]
        or manifest["inputs"] != audit["inputs"]
        or audit["species"] != chain.config.data["species"]
    ):
        raise InputError(f"{root}: nomination audit, manifest or species disagree")
    table_hash = audit["candidate_pairs_sha256"]
    table = chain.file(root / TABLE, table_hash)
    header, rows = read_rows(table)
    if header != PAIR_COLUMNS:
        raise InputError(f"{table}: expected the nomination columns in schema order")
    args = manifest["args"]
    if any(
        not isinstance(args.get(k), str) or not args[k] for k in ("config", "intersect", "out")
    ):
        raise InputError(f"{root}: missing or invalid paths in nomination manifest")
    if Path(args["out"]).resolve() != root:
        raise InputError(f"{root}: invalid nomination manifest paths")
    if (
        manifest["run_id"] != root.name
        or args.get("config") != audit["config"]["path"]
        or manifest["config"]["path"] != audit["config"]["path"]
    ):
        raise InputError(f"{root}: nomination manifest disagrees with audit")
    # Never trust a re-hashed edited pair table, even if the decision file cites it.
    upstream = _Chain(chain.config, chain.allow_partial)
    expected = _derive(upstream, Path(args["intersect"]).resolve())
    recorded = {Path(i["path"]).resolve(): i["sha256"] for i in audit["inputs"]}
    partial = any(p["status_override"] for p in upstream.parents)
    if (
        upstream.parents != audit["parents"]
        or upstream.hashes != recorded
        or len(recorded) != len(audit["inputs"])
        or partial != (audit["stage_status"] == "partial_override")
        or upstream.bridge != audit["bridge_verification"]
        or expected.summary != audit["summary"]
        or expected.not_pairable != audit["not_pairable"]
    ):
        raise InputError(f"{AUDIT} disagrees with the verified upstream nomination")
    if len(rows) != len(expected.rows):
        raise InputError(f"{TABLE} row count differs from the verified nomination")
    for index, (row, original) in enumerate(zip(rows, expected.rows, strict=True), 1):
        if row != original:
            changed = ", ".join(k for k in PAIR_COLUMNS if row[k] != original[k])
            raise InputError(f"{TABLE} row {index}: differs from nomination in {changed}")
    return rows, table_hash, partial


def _derive_review(chain: _Chain, directory: Path, decisions: Path):
    """Apply the same nomination replay and decision rules at write and verification time."""
    candidates, table_hash, overridden = _verified_candidates(chain, directory)
    decisions = chain.file(decisions)
    header, records = read_rows(decisions)
    if set(header) != set(DECISION_COLUMNS):
        raise InputError(f"{decisions}: expected columns {', '.join(DECISION_COLUMNS)}")
    rows = apply_decisions(candidates, records, table_sha256=table_hash, filename=decisions.name)
    summary = review_summary(rows)
    status = "partial" if summary["statuses"]["needs_review"] else "complete"
    if overridden:
        status = "partial_override"
    return rows, table_hash, summary, status


def verified_review(chain: _Chain, root: Path):
    """Verify the frozen review and replay it from the original nomination and decisions."""
    audit, manifest = chain.stage(root, "pairs review", REVIEW_AUDIT, "pairs_review_audit")
    args = manifest["args"]
    if any(not isinstance(args.get(k), str) or not args[k] for k in ("pairs", "decisions", "out")):
        raise InputError(f"{root}: missing or invalid paths in review manifest")
    if (
        Path(args["out"]).resolve() != root
        or manifest["run_id"] != root.name
        or args.get("config") != audit["config"]["path"]
        or manifest["config"]["path"] != audit["config"]["path"]
        or audit["species"] != chain.config.data["species"]
        or manifest["parents"] != audit["parents"]
        or manifest["inputs"] != audit["inputs"]
    ):
        raise InputError(f"{root}: review audit, manifest or species disagree")
    digest = audit["reviewed_pairs_sha256"]
    table = chain.file(root / REVIEW_TABLE, digest)
    header, rows = read_rows(table)
    if header != PAIR_COLUMNS:
        raise InputError(f"{table}: expected review columns in schema order")
    source = _Chain(chain.config, chain.allow_partial)
    decisions = source.file(Path(args["decisions"]), audit["decisions_sha256"])
    expected, candidate_hash, summary, status = _derive_review(
        source, Path(args["pairs"]).resolve(), decisions
    )
    if (
        source.parents != audit["parents"]
        or candidate_hash != audit["candidate_pairs_sha256"]
        or summary != audit["summary"]
        or status != audit["stage_status"]
        or manifest["exit_code"] != (0 if status == "complete" else 3)
        or (status == "partial_override" and args.get("allow_partial") is not True)
        or input_records(sorted(source.hashes)) != audit["inputs"]
    ):
        raise InputError(f"{REVIEW_AUDIT} disagrees with the verified review")
    if len(rows) != len(expected):
        raise InputError(f"{table}: row count differs from verified review")
    for index, (row, original) in enumerate(zip(rows, expected, strict=True), 1):
        if row != original:
            changed = ", ".join(k for k in PAIR_COLUMNS if row[k] != original[k])
            raise InputError(f"{table} row {index}: differs from verified review in {changed}")
    return rows, digest, summary


def run_review(
    config: RunConfig, directory: Path, decisions: Path, out: Path, *, allow_partial: bool = False
) -> dict:
    """Record decisions only after the nomination and its entire input chain agree."""
    started = utc_now_iso()
    if out.exists():
        raise InputError(f"output already exists: {out}; choose a new --out")
    chain = _Chain(config, allow_partial)
    decisions = decisions.resolve()
    rows, table_hash, summary, status = _derive_review(chain, directory, decisions)
    with staged_output(out) as work:
        write_table(work / REVIEW_TABLE, rows, PAIR_COLUMNS)
        manifest = build_manifest(
            run_id=out.name,
            command="pairs review",
            args={
                "config": str(config.path),
                "pairs": str(directory),
                "decisions": str(decisions),
                "out": str(out),
                "allow_partial": allow_partial,
            },
            config=config,
            inputs=sorted(chain.hashes),
            parents=chain.parents,
            started_at=started,
            finished_at=utc_now_iso(),
            stage_status=status,
            exit_code=0 if status == "complete" else 3,
        )
        if {Path(i["path"]): i["sha256"] for i in manifest["inputs"]} != chain.hashes:
            raise InputError("review inputs changed during execution")
        audit = {
            "schema_version": "1.0",
            "generated_by": "rnp pairs review",
            "stage_status": status,
            "config": {"path": str(config.path), "sha256": config.sha256},
            "species": config.data["species"],
            "parents": chain.parents,
            "inputs": manifest["inputs"],
            "candidate_pairs_sha256": table_hash,
            "decisions_sha256": chain.hashes[decisions],
            "reviewed_pairs_sha256": sha256_file(work / REVIEW_TABLE),
            "summary": summary,
        }
        validate_document(audit, "pairs_review_audit", "pair review audit")
        validate_document(manifest, "run_manifest", "run manifest")
        write_json(work / REVIEW_AUDIT, audit)
        write_json(work / "run_manifest.json", manifest)
    return {"stage_status": status, "run_dir": str(out), "summary": summary}
