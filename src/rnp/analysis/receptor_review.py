"""Verified G10 review of both deterministic receptor check artifacts."""

from __future__ import annotations

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from ..config import RunConfig, load_schema, validate_document
from ..errors import InputError
from ..output import staged_output
from ..provenance import build_manifest, input_records, sha256_file, utc_now_iso, write_json
from ..receptors import RESIDUE_MAP_NAME, RULE_VERSION
from ..receptors.quality import VERSION
from ..receptors.review import review
from ..structures.tables import read_rows
from .pairs import _Chain
from .receptors import AUDIT, RECORDS, derive_check, write_assessment, write_records

REVIEWED = "reviewed_receptors.jsonl"
REVIEW_AUDIT = "receptors_review_audit.json"


def _require_current_rules(root: Path) -> None:
    path = root / AUDIT
    try:
        document = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return
    summary = document.get("summary") if isinstance(document, dict) else None
    if not isinstance(summary, dict):
        return
    recorded = summary.get("rules_version")
    if recorded != RULE_VERSION:
        raise InputError(
            f"{path}: receptor check rules_version {recorded!r} is not current {RULE_VERSION!r}",
            details=[
                "historical audits are not replayed or rewritten; re-run `rnp receptors check` "
                "into a new --out directory"
            ],
        )


def _verified_check(chain: _Chain, root: Path):
    _require_current_rules(root)
    audit, manifest = chain.stage(root, "receptors check", AUDIT, "receptors_audit")
    args = manifest["args"]
    paths = ("review", "requests", "acquisition", "out")
    if any(not isinstance(args.get(k), str) or not args[k] for k in paths):
        raise InputError(f"{root}: missing or invalid receptor check paths")
    if (
        Path(args["out"]).resolve() != root
        or manifest["run_id"] != root.name
        or args.get("config") != audit["config"]["path"]
        or manifest["config"]["path"] != audit["config"]["path"]
        or audit["species"] != chain.config.data["species"]
        or manifest["parents"] != audit["parents"]
        or manifest["inputs"] != audit["inputs"]
    ):
        raise InputError(f"{root}: receptor check audit and manifest disagree")
    outputs = {"receptor_records_sha256": RECORDS, "residue_map_sha256": RESIDUE_MAP_NAME}
    hashes = {k: audit[k] for k in outputs}
    for key, name in outputs.items():
        chain.file(root / name, hashes[key])

    source = _Chain(chain.config, chain.allow_partial)
    result, evidence, status, frozen = derive_check(
        source,
        Path(args["review"]).resolve(),
        Path(args["requests"]).resolve(),
        Path(args["acquisition"]).resolve(),
    )
    if (
        source.parents != audit["parents"]
        or input_records(sorted(source.hashes)) != audit["inputs"]
        or status != audit["stage_status"]
        or any(audit[k] != v for k, v in evidence.items())
        or manifest["exit_code"] != (0 if status == "complete" else 3)
        or (status == "partial_override" and args.get("allow_partial") is not True)
    ):
        raise InputError(f"{AUDIT} disagrees with the verified check")
    # Recreate the exact byte streams, including JSONL order and TSV header, from source facts.
    with TemporaryDirectory() as tmp:
        write_assessment(Path(tmp), result)
        for key, name in outputs.items():
            if sha256_file(Path(tmp) / name) != hashes[key]:
                raise InputError(f"{name} differs from replay of the verified check")
    return result, hashes, frozen


def run_receptor_review(
    config: RunConfig, root: Path, decisions: Path, out: Path, *, allow_partial=False
):
    started = utc_now_iso()
    if out.exists():
        raise InputError(f"output already exists: {out}; choose a new --out")
    chain = _Chain(config, allow_partial)
    result, hashes, frozen = _verified_check(chain, root)
    if out.is_relative_to(frozen.root) or out.is_relative_to(root):
        raise InputError("choose a new output outside the frozen and check directories")
    decisions = chain.file(decisions)
    header, rows = read_rows(decisions)
    columns = load_schema("receptor_review_input_row")["properties"]
    if set(header) != set(columns):
        raise InputError(f"{decisions}: expected columns {', '.join(columns)}")
    records, details, summary = review(
        result,
        frozen,
        rows,
        hashes,
        decisions,
        register_file=chain.file,
    )
    status = "partial" if summary["statuses"]["needs_review"] else "complete"
    if chain.parents[0]["status_override"]:
        status = "partial_override"
    with staged_output(out) as work:
        write_records(work / REVIEWED, records)
        manifest = build_manifest(
            run_id=out.name,
            command="receptors review",
            args={
                "config": str(config.path),
                "receptors": str(root),
                "decisions": str(decisions),
                "out": str(out),
                "allow_partial": allow_partial,
            },
            config=config,
            inputs=sorted(chain.hashes),
            parents=chain.parents,
            started_at=started,
            finished_at=utc_now_iso(),
            exit_code=0 if status == "complete" else 3,
            stage_status=status,
        )
        if {Path(i["path"]): i["sha256"] for i in manifest["inputs"]} != chain.hashes:
            raise InputError("receptor review inputs changed during execution")
        audit = {
            "schema_version": "1.0",
            "generated_by": "rnp receptors review",
            "stage_status": status,
            "config": {"path": str(config.path), "sha256": config.sha256},
            "species": config.data["species"],
            "parents": chain.parents,
            "inputs": manifest["inputs"],
            **hashes,
            "decisions_sha256": chain.hashes[decisions],
            "reviewed_receptors_sha256": sha256_file(work / REVIEWED),
            "verification_version": VERSION,
            "summary": summary,
            "decisions": details,
        }
        validate_document(audit, "receptors_review_audit", "G10 receptor review audit")
        validate_document(manifest, "run_manifest", "run manifest")
        write_json(work / REVIEW_AUDIT, audit)
        write_json(work / "run_manifest.json", manifest)
    return {"stage_status": status, "run_dir": str(out), "summary": summary}
