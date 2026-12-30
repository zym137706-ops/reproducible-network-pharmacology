"""Verified G10 receptor admission for offline docking preparation.

This module only enumerates receptor combinations already included by the M2.3 G10 review.
It does not create a protocol, select a new receptor, prepare files, or execute docking.
Saved review outputs are never trusted on their own: the complete M2 chain and the G10
decision/evidence replay are recomputed before a combination can be admitted.
"""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Iterator, Mapping
from dataclasses import InitVar, asdict, dataclass
from pathlib import Path
from typing import Any

from ..analysis import receptor_review
from ..analysis.pairs import _Chain
from ..config import RunConfig, load_config, load_schema, validate_document
from ..errors import ConfigError, InputError
from ..provenance import input_records, sha256_file
from ..receptors import review as receptor_decision_review
from ..strict_json import decode_object
from ..structures.tables import read_rows

REVIEWED_RECEPTORS = receptor_review.REVIEWED
REVIEW_AUDIT = receptor_review.REVIEW_AUDIT
RUN_MANIFEST = "run_manifest.json"
_REVIEW_ARGS = {"config", "receptors", "decisions", "out", "allow_partial"}
_DECISION_REF = re.compile(r"RDEC-[0-9a-f]{12}")
_ADMISSION_SEAL = object()


@dataclass(frozen=True)
class _AdmittedEntry:
    pair_id: str
    receptor_id: str
    decision_ref: str
    pdb_id: str
    target_uniprot: str
    species: str
    assembly_id: str
    pocket_id: str
    site_evidence_type: str
    site_residues_json: str
    control_comp_id: str
    control_label_asym_id: str
    receptor_records_sha256: str
    residue_map_sha256: str
    eligibility_status: str = "included"

    def as_dict(self) -> dict[str, Any]:
        row = asdict(self)
        row["site_residues"] = json.loads(row.pop("site_residues_json"))
        return row


@dataclass(frozen=True)
class _RejectedEntry:
    pair_id: str
    receptor_id: str
    eligibility_status: str
    decision_ref: str
    reason_codes: tuple[str, ...]
    issue_codes: tuple[str, ...]
    reasons: tuple[str, ...]

    def as_dict(self) -> dict[str, Any]:
        return {
            "pair_id": self.pair_id,
            "receptor_id": self.receptor_id,
            "eligibility_status": self.eligibility_status,
            "decision_ref": self.decision_ref,
            "reason_codes": list(self.reason_codes),
            "issue_codes": list(self.issue_codes),
            "reasons": list(self.reasons),
        }


@dataclass(frozen=True, slots=True)
class G10Admission(Mapping[str, Any]):
    """Read-only G10 listing whose public values are defensive copies."""

    status: str
    _admitted: tuple[_AdmittedEntry, ...]
    _rejected: tuple[_RejectedEntry, ...]
    _seal: InitVar[object]

    def __post_init__(self, _seal: object) -> None:
        if _seal is not _ADMISSION_SEAL:
            raise TypeError("G10Admission objects are created only by inspect_g10")

    @property
    def admitted(self) -> list[dict[str, Any]]:
        return [entry.as_dict() for entry in self._admitted]

    @property
    def rejected(self) -> list[dict[str, Any]]:
        return [entry.as_dict() for entry in self._rejected]

    def __getitem__(self, key: str) -> Any:
        if key == "status":
            return self.status
        if key == "admitted":
            return self.admitted
        if key == "rejected":
            return self.rejected
        raise KeyError(key)

    def __iter__(self) -> Iterator[str]:
        return iter(("status", "admitted", "rejected"))

    def __len__(self) -> int:
        return 3

    def require_included(self, pair_id: str, receptor_id: str) -> dict[str, Any]:
        """Return a copy of the admitted entry or reject an unadmitted/unknown one."""
        for entry in self._admitted:
            if entry.pair_id != pair_id or entry.receptor_id != receptor_id:
                continue
            if entry.eligibility_status != "included":
                raise InputError(
                    f"G10 receptor combination ({pair_id}, {receptor_id}) is not included"
                )
            if _DECISION_REF.fullmatch(entry.decision_ref) is None:
                raise InputError(
                    f"G10 receptor combination ({pair_id}, {receptor_id}) "
                    "lacks a verified decision_ref"
                )
            return entry.as_dict()

        for entry in self._rejected:
            if entry.pair_id != pair_id or entry.receptor_id != receptor_id:
                continue
            details = [f"eligibility_status: {entry.eligibility_status}"]
            details.extend(entry.reasons)
            raise InputError(
                f"G10 receptor combination ({pair_id}, {receptor_id}) "
                f"is not included: {entry.eligibility_status}",
                details=details,
            )

        raise InputError(f"unknown G10 receptor combination ({pair_id}, {receptor_id})")


def _read_json_object(path: Path) -> tuple[dict[str, Any], bytes]:
    if not path.is_file():
        raise InputError(f"G10 review file not found: {path}")
    try:
        raw = path.read_bytes()
    except OSError as error:
        raise InputError(f"{path}: cannot read file: {error}") from error
    return decode_object(raw, str(path)), raw


def _validate(document: Any, schema: str, what: str) -> None:
    try:
        validate_document(document, schema, what)
    except ConfigError as error:
        raise InputError(error.message, details=error.details) from error


def _verify_manifest_inputs(manifest: dict[str, Any], manifest_path: Path) -> None:
    seen: set[Path] = set()
    for row_number, record in enumerate(manifest["inputs"], 1):
        path = Path(record["path"]).resolve()
        where = f"{manifest_path} input row {row_number} ({path})"
        if path in seen:
            raise InputError(f"{where}: duplicate input path")
        seen.add(path)
        if not path.is_file():
            raise InputError(f"{where}: input file not found")
        try:
            actual_size = path.stat().st_size
            actual_hash = sha256_file(path)
        except OSError as error:
            raise InputError(f"{where}: cannot read input: {error}") from error
        if actual_hash != record["sha256"]:
            raise InputError(
                f"{where}: SHA-256 differs from the G10 manifest",
                details=[f"expected {record['sha256']}", f"actual   {actual_hash}"],
            )
        if "bytes" in record and actual_size != record["bytes"]:
            raise InputError(
                f"{where}: byte count differs from the G10 manifest",
                details=[f"expected {record['bytes']}", f"actual   {actual_size}"],
            )


def _coerce_config(config: RunConfig | str | Path) -> RunConfig:
    """Return a validated config that still agrees with the file on disk.

    A ``RunConfig`` object is reloaded from its recorded path and must equal the fresh read
    (path, raw bytes and parsed data); an in-memory edit is refused even if the file did not
    change. A path is loaded and then bound to the bytes it was parsed from.
    """
    if isinstance(config, RunConfig):
        loaded = config
        try:
            fresh = load_config(loaded.path)
        except ConfigError as error:
            raise InputError(
                f"{loaded.path}: run config cannot be reloaded: {error.message}",
                details=error.details,
            ) from error
        except OSError as error:
            raise InputError(f"{loaded.path}: cannot read run config: {error}") from error
        drifted: list[str] = []
        if fresh.path != loaded.path:
            drifted.append(f"path: object {loaded.path}, file {fresh.path}")
        if fresh.raw != loaded.raw:
            drifted.append("raw bytes differ from the file")
        if fresh.data != loaded.data:
            drifted.append("parsed data differs from the file")
        if drifted:
            raise InputError(
                f"{loaded.path}: run config object differs from a fresh read of the file",
                details=drifted,
            )
        return fresh
    if not isinstance(config, (str, Path)):
        raise InputError("config must be a RunConfig or path to a run config")
    loaded = load_config(config)
    if not loaded.path.is_file():
        raise InputError(f"run config not found: {loaded.path}")
    try:
        actual = sha256_file(loaded.path)
    except OSError as error:
        raise InputError(f"cannot read run config {loaded.path}: {error}") from error
    if actual != loaded.sha256:
        raise InputError(
            f"{loaded.path}: run config changed after it was loaded",
            details=[f"expected {loaded.sha256}", f"actual   {actual}"],
        )
    return loaded


def _jsonl_bytes(records: list[dict[str, Any]]) -> bytes:
    return "".join(
        json.dumps(record, ensure_ascii=False, allow_nan=False) + "\n" for record in records
    ).encode("utf-8")


def _admitted_row(
    record: dict[str, Any],
    decision: dict[str, Any],
    hashes: dict[str, str],
) -> _AdmittedEntry:
    input_row = decision["input"]
    site = record.get("site") or {}
    return _AdmittedEntry(
        pair_id=record["pair_id"],
        receptor_id=record["receptor_id"],
        decision_ref=record["decision_ref"],
        pdb_id=record["entry"]["pdb_id"],
        target_uniprot=record["target_uniprot"],
        species=record["species"],
        assembly_id=input_row["assembly_id"],
        pocket_id=input_row["pocket_id"],
        site_evidence_type=input_row["site_evidence_type"],
        site_residues_json=json.dumps(
            list(site.get("residues", [])), ensure_ascii=False, allow_nan=False
        ),
        control_comp_id=input_row["control_comp_id"],
        control_label_asym_id=input_row["control_label_asym_id"],
        receptor_records_sha256=hashes["receptor_records_sha256"],
        residue_map_sha256=hashes["residue_map_sha256"],
    )


def _rejected_row(record: dict[str, Any]) -> _RejectedEntry:
    reason_codes = sorted(set(record["reason_codes"]))
    issue_codes = sorted(set(record["issue_codes"]))
    return _RejectedEntry(
        pair_id=record["pair_id"],
        receptor_id=record["receptor_id"],
        eligibility_status=record["eligibility_status"],
        decision_ref=record["decision_ref"],
        reason_codes=tuple(reason_codes),
        issue_codes=tuple(issue_codes),
        reasons=tuple(sorted(set(reason_codes) | set(issue_codes))),
    )


def inspect_g10(
    config: RunConfig | str | Path,
    review_dir: str | Path,
    *,
    allow_partial: bool = False,
) -> G10Admission:
    """Verify a G10 review directory and list included and non-included combinations.

    A ``complete`` review is accepted by default. A ``partial`` review (one or more
    receptors remain ``needs_review``) is refused unless ``allow_partial=True`` is
    explicit; when allowed it is only listed with ``status == "partial"`` and those
    combinations remain rejected. ``partial_override`` and incomplete or overridden
    upstream stages are always refused.
    """
    if not isinstance(allow_partial, bool):
        raise InputError("allow_partial must be a boolean")
    loaded = _coerce_config(config)
    root = Path(review_dir).resolve()
    if not root.is_dir():
        raise InputError(f"G10 review directory not found: {root}")

    manifest_path = root / RUN_MANIFEST
    audit_path = root / REVIEW_AUDIT
    reviewed_path = root / REVIEWED_RECEPTORS
    manifest, manifest_raw = _read_json_object(manifest_path)
    audit, audit_raw = _read_json_object(audit_path)
    _validate(manifest, "run_manifest", "G10 review run manifest")
    _validate(audit, "receptors_review_audit", "G10 receptor review audit")

    if not isinstance(audit.get("parents"), list) or len(audit["parents"]) != 1:
        raise InputError(f"{audit_path}: expected exactly one M2.2 check parent")
    if not isinstance(manifest.get("parents"), list) or len(manifest["parents"]) != 1:
        raise InputError(f"{manifest_path}: expected exactly one M2.2 check parent")
    if manifest["command"] != "receptors review":
        raise InputError(
            f"{manifest_path}: expected command 'receptors review', got {manifest['command']!r}"
        )
    if manifest["run_id"] != root.name:
        raise InputError(f"{manifest_path}: run_id does not match G10 directory {root.name!r}")
    if manifest["stage_status"] != audit["stage_status"]:
        raise InputError(f"{audit_path}: G10 audit and manifest stage_status disagree")
    if audit["stage_status"] == "partial_override":
        raise InputError(
            f"{audit_path}: G10 review stage is 'partial_override'; "
            "overridden reviews cannot enter preparation"
        )
    if audit["stage_status"] not in {"complete", "partial"}:
        raise InputError(f"{audit_path}: unsupported G10 stage_status {audit['stage_status']!r}")
    if audit["stage_status"] == "partial" and not allow_partial:
        raise InputError(
            f"{audit_path}: G10 review stage is 'partial', not 'complete'",
            details=[
                "pass allow_partial=True to list the review without admitting partial entries"
            ],
        )
    if manifest["parents"] != audit["parents"] or manifest["inputs"] != audit["inputs"]:
        raise InputError(f"{root}: G10 audit and manifest parents or inputs disagree")
    if manifest["config"]["path"] != audit["config"]["path"]:
        raise InputError(f"{root}: G10 audit and manifest record different config paths")
    if (
        manifest["config"]["path"] != str(loaded.path)
        or audit["config"]["path"] != str(loaded.path)
    ):
        raise InputError(
            f"{root}: G10 config path does not match the current run config",
            details=[
                f"G10 audit: {audit['config']['path']}",
                f"current:   {loaded.path}",
            ],
        )
    if (
        manifest["config"]["sha256"] != loaded.sha256
        or audit["config"]["sha256"] != loaded.sha256
    ):
        raise InputError(f"{root}: the current run config does not match the G10 review")
    if audit["species"] != loaded.data["species"]:
        raise InputError(f"{root}: the current species does not match the G10 review")

    args = manifest["args"]
    if set(args) != _REVIEW_ARGS:
        raise InputError(
            f"{manifest_path}: G10 manifest args must contain exactly {sorted(_REVIEW_ARGS)}"
        )
    path_keys = ("config", "receptors", "decisions", "out")
    if any(not isinstance(args.get(key), str) or not args[key] for key in path_keys):
        raise InputError(f"{manifest_path}: G10 manifest has missing or invalid paths")
    if not isinstance(args.get("allow_partial"), bool):
        raise InputError(f"{manifest_path}: allow_partial must be a boolean")
    if Path(args["out"]).resolve() != root:
        raise InputError(f"{manifest_path}: recorded output directory differs from {root}")
    if args["config"] != str(loaded.path):
        raise InputError(f"{manifest_path}: recorded config path differs from the run config")

    parent = audit["parents"][0]
    check_dir = Path(args["receptors"]).resolve()
    if Path(parent["dir"]).resolve() != check_dir:
        raise InputError(f"{manifest_path}: receptors directory differs from the G10 parent")

    _verify_manifest_inputs(manifest, manifest_path)

    # Always replay with strict upstream state; allow_partial only permits listing
    # needs_review records in a partial G10 review.
    chain = _Chain(loaded, False)
    result, check_hashes, frozen = receptor_review._verified_check(chain, check_dir)
    if chain.parents != audit["parents"]:
        raise InputError(f"{audit_path}: G10 parent disagrees with the replayed M2.2 check")
    for key in ("receptor_records_sha256", "residue_map_sha256"):
        if audit[key] != check_hashes[key]:
            raise InputError(f"{audit_path}: {key} disagrees with the replayed M2.2 check")

    decisions = chain.file(Path(args["decisions"]).resolve(), audit["decisions_sha256"])
    header, rows = read_rows(decisions)
    columns = load_schema("receptor_review_input_row")["properties"]
    if set(header) != set(columns):
        raise InputError(f"{decisions}: expected columns {', '.join(columns)}")

    # Recompute every decision, evidence check, and local geometry result from source files.
    expected_records, expected_details, expected_summary = receptor_decision_review.review(
        result,
        frozen,
        rows,
        check_hashes,
        decisions,
        register_file=chain.file,
    )
    expected_status = "partial" if expected_summary["statuses"]["needs_review"] else "complete"
    if audit["stage_status"] != expected_status:
        raise InputError(
            f"{audit_path}: stage_status disagrees with the replayed G10 review"
        )
    if manifest["exit_code"] != (0 if expected_status == "complete" else 3):
        raise InputError(f"{manifest_path}: exit_code disagrees with the G10 stage status")
    if audit["summary"] != expected_summary:
        raise InputError(f"{audit_path}: summary disagrees with the replayed G10 review")
    if audit["decisions"] != expected_details:
        raise InputError(f"{audit_path}: decisions disagree with the replayed G10 review")
    if not reviewed_path.is_file():
        raise InputError(f"G10 reviewed output not found: {reviewed_path}")
    try:
        reviewed_raw = reviewed_path.read_bytes()
    except OSError as error:
        raise InputError(f"{reviewed_path}: cannot read reviewed receptors: {error}") from error
    actual_reviewed_hash = hashlib.sha256(reviewed_raw).hexdigest()
    if actual_reviewed_hash != audit["reviewed_receptors_sha256"]:
        raise InputError(
            f"{reviewed_path}: SHA-256 differs from the G10 audit",
            details=[
                f"expected {audit['reviewed_receptors_sha256']}",
                f"actual   {actual_reviewed_hash}",
            ],
        )
    expected_raw = _jsonl_bytes(expected_records)
    if reviewed_raw != expected_raw:
        raise InputError(f"{reviewed_path}: differs from replay of the verified G10 review")

    expected_inputs = input_records(sorted(chain.hashes))
    if manifest["inputs"] != expected_inputs:
        raise InputError(f"{manifest_path}: inputs differ from the replayed G10 chain")
    if audit["inputs"] != manifest["inputs"]:
        raise InputError(f"{audit_path}: inputs differ from the G10 manifest")

    # Detect changes during the replay before exposing an admission decision.
    _verify_manifest_inputs(manifest, manifest_path)
    if audit_path.read_bytes() != audit_raw or manifest_path.read_bytes() != manifest_raw:
        raise InputError(f"{root}: G10 review files changed during verification")
    if reviewed_path.read_bytes() != reviewed_raw:
        raise InputError(f"{reviewed_path}: changed during verification")

    decision_by_key = {
        (item["input"]["pair_id"], item["input"]["receptor_id"]): item
        for item in expected_details
    }
    admitted: list[_AdmittedEntry] = []
    rejected: list[_RejectedEntry] = []
    for record in expected_records:
        key = (record["pair_id"], record["receptor_id"])
        if record["eligibility_status"] == "included":
            decision = decision_by_key.get(key)
            if (
                decision is None
                or decision["input"]["decision"] != "include"
                or decision["decision_ref"] != record["decision_ref"]
                or _DECISION_REF.fullmatch(record["decision_ref"]) is None
                or decision["verification"]["status"] != "passed"
            ):
                raise InputError(f"{audit_path}: included receptor lacks passing G10 evidence")
            admitted.append(_admitted_row(record, decision, check_hashes))
        else:
            rejected.append(_rejected_row(record))

    admitted.sort(key=lambda item: (item.pair_id, item.receptor_id, item.pdb_id))
    rejected.sort(key=lambda item: (item.pair_id, item.receptor_id))
    return G10Admission(
        status=expected_status,
        _admitted=tuple(admitted),
        _rejected=tuple(rejected),
        _seal=_ADMISSION_SEAL,
    )


__all__ = ["G10Admission", "inspect_g10"]
