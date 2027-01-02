"""Finalize synthetic preparation after G10 admission and record/link checks by the caller."""

from __future__ import annotations

import json
import platform
import sys
from importlib import metadata
from pathlib import Path
from typing import Any

from ..analysis.pairs import _Chain
from ..analysis.receptor_review import REVIEW_AUDIT, REVIEWED
from ..config import RunConfig, validate_document
from ..errors import InputError
from ..provenance import build_manifest, sha256_file, utc_now_iso, write_json
from .links import LINK_RECORD_SCHEMAS
from .protocol import load_protocol, protocol_id

_TABLES = {
    "dock_receptor_preparation": ("receptors", "receptor_preparations_sha256"),
    "dock_ligand_preparation": ("ligands", "ligand_preparations_sha256"),
    "dock_atom_mapping": ("atom_maps", "atom_maps_sha256"),
    "dock_box": ("boxes", "dock_boxes_sha256"),
    "dock_task": ("tasks", "dock_tasks_sha256"),
}


def _tools() -> list[dict[str, Any]]:
    """Capture the actual environment without importing optional packages or running tools."""
    executable = Path(sys.executable).resolve()
    tools = [
        {
            "name": "python",
            "version": platform.python_version(),
            "binary_path": str(executable),
            "binary_sha256": sha256_file(executable),
        }
    ]
    for name in ("rdkit", "meeko", "scipy", "gemmi", "tqdm"):
        try:
            package = metadata.distribution(name)
        except metadata.PackageNotFoundError:
            continue
        # Python packages have no standalone executable. Bind a native entry
        # module when present, leaving both fields null for pure Python.
        binary = next(
            (
                Path(package.locate_file(file))
                for file in sorted(package.files or [], key=str)
                if file.suffix in {".pyd", ".so"}
                and file.name.split(".")[0] in {"rdBase", "gemmi_ext", "_ccallback_c"}
            ),
            None,
        )
        tools.append(
            {
                "name": name,
                "version": package.version,
                "binary_path": str(binary) if binary else None,
                "binary_sha256": sha256_file(binary) if binary else None,
            }
        )
    return tools


def _write_rows(path: Path, rows: list[dict]) -> None:
    with path.open("xb") as stream:
        for index, row in enumerate(rows, 1):
            try:
                line = json.dumps(
                    row, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":")
                )
                stream.write((line + "\n").encode("utf-8"))
            except (TypeError, ValueError) as exc:
                raise InputError(f"{path}: row {index}: {exc}") from exc


def finish(
    stage: Path,
    out: Path,
    config: RunConfig,
    review_dir: Path,
    protocol: dict,
    protocol_path: Path,
    inputs: list[Path],
    started_at: str,
    records: dict[str, list[dict]],
    plan_path: Path | None = None,
    seal: dict | None = None,
) -> dict:
    """Write all supplied rows, including duplicates, into the caller's staging directory."""
    chain = _Chain(config, allow_partial=False)
    review_dir = review_dir.resolve()
    protocol_path = protocol_path.resolve()
    plan = chain.file(plan_path) if plan_path is not None else None
    review, _ = chain.stage(review_dir, "receptors review", REVIEW_AUDIT, "receptors_review_audit")
    chain.file(review_dir / REVIEWED, review["reviewed_receptors_sha256"])
    chain.file(config.path, config.sha256)
    chain.file(protocol_path)
    for path in inputs:
        chain.file(path)
    identity = protocol_id(protocol)
    if protocol["confirmation_source"]["source_type"] != "synthetic_fixture":
        raise InputError(f"{protocol_path}: dock prepare requires synthetic_fixture")
    if protocol_id(load_protocol(protocol_path)) != identity:
        raise InputError(f"{protocol_path}: protocol differs from preparation")

    unknown = records.keys() - set(LINK_RECORD_SCHEMAS)
    if unknown or "dock_task" not in records:
        raise InputError(f"expected dock_task and known record schemas; unknown: {sorted(unknown)}")
    tasks = records["dock_task"]
    for index, task in enumerate(tasks, 1):
        where = f"{stage / 'dock_task.jsonl'}: row {index}"
        validate_document(task, "dock_task", where)
        if task["protocol_id"] != identity:
            raise InputError(f"{where}: protocol_id differs from preparation")
    summary = {key: len(records.get(kind, [])) for kind, (key, _) in _TABLES.items()}
    for state in ("prepared", "blocked"):
        summary[state] = sum(task["status"] == state for task in tasks)
    roles = {
        role: sum(task["role"] == role for task in tasks)
        for role in ("candidate", "native_reference")
    }
    status = "partial" if summary["blocked"] else "complete"
    for name in ("dock_prepare_audit.json", "run_manifest.json"):
        for path in (stage / name, stage / (name + ".tmp")):
            if path.exists() or path.is_symlink():
                raise InputError(f"refusing to overwrite {path}")
    for kind in LINK_RECORD_SCHEMAS:
        _write_rows(stage / f"{kind}.jsonl", records.get(kind, []))

    manifest = build_manifest(
        run_id=out.name,
        command="dock prepare",
        args={
            "config": str(config.path),
            "review": str(review_dir),
            "protocol": str(protocol_path),
            "plan": str(plan) if plan else None,
            "out": str(out),
            "synthetic_only": True,
        },
        config=config,
        inputs=sorted(chain.hashes),
        parents=chain.parents,
        started_at=started_at,
        finished_at=utc_now_iso(),
        exit_code=3 if summary["blocked"] else 0,
        stage_status=status,
    )
    if {Path(i["path"]): i["sha256"] for i in manifest["inputs"]} != chain.hashes:
        raise InputError("dock prepare inputs changed during execution")
    audit = {
        "schema_version": "1.0",
        "generated_by": "rnp dock prepare",
        "stage_status": status,
        "config": {"path": str(config.path), "sha256": config.sha256},
        "species": config.data["species"],
        "protocol_id": identity,
        "protocol_sha256": chain.hashes[protocol_path],
        "parents": chain.parents,
        "inputs": manifest["inputs"],
        **{field: sha256_file(stage / f"{kind}.jsonl") for kind, (_, field) in _TABLES.items()},
        "tools": _tools(),
        "summary": {**summary, "roles": roles},
        "tasks": [
            {key: task[key] for key in ("task_id", "status", "reason_codes")} for task in tasks
        ],
    }
    validate_document(audit, "dock_prepare_audit", "dock prepare audit")
    write_json(stage / "dock_prepare_audit.json", audit)
    # Copy config references before adding staged artifacts. The manifest cannot hash itself.
    outputs = {
        f"output:{path.relative_to(stage).as_posix()}": sha256_file(path)
        for path in sorted(stage.rglob("*"))
        if path.is_file()
    }
    if outputs.keys() & manifest["references"].keys():
        raise InputError("config references conflict with dock prepare output keys")
    manifest["references"] = {**manifest["references"], **outputs}
    manifest["finished_at_utc"] = utc_now_iso()
    validate_document(manifest, "run_manifest", "run manifest")
    if seal is not None:
        seal.update(json.loads(json.dumps(manifest)))
    write_json(stage / "run_manifest.json", manifest)
    return audit
