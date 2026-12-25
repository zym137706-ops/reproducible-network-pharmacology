"""Offline receptor checks against a replayed review and a frozen acquisition."""

from __future__ import annotations

import json
from pathlib import Path
from string import ascii_letters

from ..acquire import RECORD_FILENAME
from ..config import RunConfig, load_schema, validate_document
from ..errors import InputError
from ..io.tables import write_table
from ..output import staged_output
from ..provenance import build_manifest, sha256_file, utc_now_iso, write_json
from ..receptors import (
    RESIDUE_MAP_COLUMNS,
    RESIDUE_MAP_NAME,
    ReceptorRequest,
    SiteResidue,
    assess,
    normalize_request,
    open_acquisition,
)
from ..structures.model import schema_problems
from ..structures.tables import read_rows
from .pair_review import verified_review
from .pairs import _Chain

RECORDS = "receptor_records.jsonl"
AUDIT = "receptors_audit.json"


def _requests(path: Path, included: dict[str, str], digest: str) -> list[ReceptorRequest]:
    header, rows = read_rows(path)
    fields = load_schema("receptor_request_row")["properties"]
    if set(header) != set(fields):
        raise InputError(f"{path}: expected columns {', '.join(fields)}")
    if included and not rows:
        raise InputError(f"{path}: specify at least one included pair")
    requests = []
    seen = set()
    for index, raw in enumerate(rows, 1):
        where = f"{path} row {index}"
        row = {key: value.strip() for key, value in raw.items()}
        errors = schema_problems("receptor_request_row", row)
        if errors:
            raise InputError(f"{where}: invalid receptor request", details=errors)
        if row["reviewed_pairs_sha256"] != digest:
            raise InputError(f"{where}: reviewed_pairs_sha256 does not match reviewed_pairs.tsv")
        pair = row["pair_id"]
        if pair not in included:
            raise InputError(f"{where}: {pair} is not an included pair")
        site = []
        for token in row["site_residues"].split(";") if row["site_residues"] else []:
            label, _, name = token.partition(":")
            number = label.rstrip(ascii_letters)
            site.append(SiteResidue(int(number), label[len(number) :], name))
        try:
            request = normalize_request(
                ReceptorRequest(pair, row["pdb_id"], included[pair], row["chain"], tuple(site))
            )
        except InputError as error:
            raise InputError(f"{where}: {error}", details=error.details) from error
        key = (pair, request.pdb_id, request.chain)
        if key in seen:
            raise InputError(f"{where}: duplicate receptor request for {key}")
        seen.add(key)
        requests.append(request)
    return requests


def derive_check(chain: _Chain, review: Path, requests: Path, acquisition: Path):
    """Replay the check from original evidence, independently of the saved results."""
    config = chain.config
    rows, digest, review_summary = verified_review(chain, review)
    included = {
        row["pair_id"]: row["target_uniprot"]
        for row in rows
        if row["eligibility_status"] == "included"
    }
    requests = chain.file(requests)
    wanted = _requests(requests, included, digest)
    frozen = open_acquisition(acquisition)
    chain.file(acquisition / RECORD_FILENAME, frozen.record_sha256)
    for item in frozen.record["requests"]:
        if item["frozen_file"] is not None:
            chain.file(acquisition / item["frozen_file"], item["sha256"])
    species = config.data["species"]
    result = assess(wanted, acquisition, species=species)
    if any(r["acquisition"]["record_sha256"] != frozen.record_sha256 for r in result.records):
        raise InputError("acquisition changed during receptor assessment")
    status = "partial_override" if chain.parents[0]["status_override"] else "complete"
    evidence = {
        "reviewed_pairs_sha256": digest,
        "requests_sha256": chain.hashes[requests],
        "acquisition_record_sha256": frozen.record_sha256,
        "review_summary": review_summary,
        "unrequested_included_pairs": sorted(set(included) - {r.pair_id for r in wanted}),
        "summary": result.summary,
    }
    return result, evidence, status, frozen


def write_records(path: Path, records):
    with path.open("w", encoding="utf-8", newline="\n") as stream:
        for record in records:
            stream.write(json.dumps(record, ensure_ascii=False, allow_nan=False) + "\n")


def write_assessment(work: Path, result):
    write_records(work / RECORDS, result.records)
    write_table(work / RESIDUE_MAP_NAME, result.residue_map, list(RESIDUE_MAP_COLUMNS))


def run_check(
    config: RunConfig,
    review: Path,
    requests: Path,
    acquisition: Path,
    out: Path,
    *,
    allow_partial: bool = False,
) -> dict:
    """Assess only explicitly requested, included pairs. No receptor admission decision."""
    started = utc_now_iso()
    if out.exists() or out.is_relative_to(acquisition):
        raise InputError(f"choose a new output outside the acquisition directory: {out}")
    chain = _Chain(config, allow_partial)
    result, evidence, status, _ = derive_check(chain, review, requests, acquisition)
    with staged_output(out) as work:
        write_assessment(work, result)
        manifest = build_manifest(
            run_id=out.name,
            command="receptors check",
            args={
                "config": str(config.path),
                "review": str(review),
                "requests": str(requests),
                "acquisition": str(acquisition),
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
            raise InputError("receptor inputs changed during execution")
        audit = {
            "schema_version": "1.0",
            "generated_by": "rnp receptors check",
            "stage_status": status,
            "config": {"path": str(config.path), "sha256": config.sha256},
            "species": config.data["species"],
            "parents": chain.parents,
            "inputs": manifest["inputs"],
            **evidence,
            "receptor_records_sha256": sha256_file(work / RECORDS),
            "residue_map_sha256": sha256_file(work / RESIDUE_MAP_NAME),
        }
        validate_document(audit, "receptors_audit", "receptor check audit")
        validate_document(manifest, "run_manifest", "run manifest")
        write_json(work / AUDIT, audit)
        write_json(work / "run_manifest.json", manifest)
    return {"stage_status": status, "run_dir": str(out), "summary": result.summary}
