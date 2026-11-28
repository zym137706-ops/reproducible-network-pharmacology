#!/usr/bin/env python3
"""Check the files produced by the RCy3 acceptance render.

This is a post-render check, not a substitute for looking at the figures. It verifies
that the renderer emitted every session, image, SVG and audit row, that the recorded
hashes still match, and that the audit agrees with the normalized node/edge tables.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import struct
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree

MANIFEST_COLUMNS = [
    "key",
    "kind",
    "nodes",
    "edges",
    "reference_cys",
    "reference_view",
    "type_map",
    "cyrest_host",
    "cyrest_port",
]
AUDIT_COLUMNS = [
    "Session",
    "Nodes",
    "Edges",
    "Style",
    "Reopened",
    "Node_position_editable",
    "SHA256",
]


class AcceptanceError(Exception):
    """A user-facing acceptance failure (exit 2)."""


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path, required: list[str]) -> list[dict[str, str]]:
    if not path.is_file():
        raise AcceptanceError(f"missing table: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise AcceptanceError(f"empty table: {path}")
        header = [name.strip() for name in reader.fieldnames]
        missing = [name for name in required if name not in header]
        if missing:
            raise AcceptanceError(f"{path}: missing column(s): {', '.join(missing)}")
        if len(header) != len(set(header)):
            raise AcceptanceError(f"{path}: duplicate header")
        rows = []
        for raw in reader:
            if raw is None or all((value or "").strip() == "" for value in raw.values()):
                continue
            rows.append({name: (raw.get(name) or "").strip() for name in header})
    if not rows:
        raise AcceptanceError(f"{path}: no data rows")
    return rows


def count_table_rows(path: Path) -> int:
    rows = read_tsv(path, [])
    return len(rows)


def check_png(path: Path) -> None:
    if not path.is_file() or path.stat().st_size < 100:
        raise AcceptanceError(f"PNG missing or too small: {path}")
    with path.open("rb") as handle:
        header = handle.read(24)
    if header[:8] != b"\x89PNG\r\n\x1a\n":
        raise AcceptanceError(f"not a PNG: {path}")
    width, height = struct.unpack(">II", header[16:24])
    if width < 1 or height < 1:
        raise AcceptanceError(f"PNG has invalid dimensions: {path}")


def check_svg(path: Path) -> None:
    if not path.is_file() or path.stat().st_size < 100:
        raise AcceptanceError(f"SVG missing or too small: {path}")
    try:
        root = ElementTree.parse(path).getroot()
    except ElementTree.ParseError as exc:
        raise AcceptanceError(f"SVG is not XML: {path}: {exc}") from exc
    if root.tag.rsplit("}", 1)[-1] != "svg":
        raise AcceptanceError(f"SVG root is not <svg>: {path}")


def check_cys(path: Path) -> None:
    if not path.is_file() or path.stat().st_size < 100:
        raise AcceptanceError(f".cys missing or too small: {path}")
    try:
        with zipfile.ZipFile(path) as archive:
            names = archive.namelist()
    except zipfile.BadZipFile as exc:
        raise AcceptanceError(f".cys is not a ZIP session: {path}") from exc
    if not any(name.endswith(".xgmml") for name in names):
        raise AcceptanceError(f".cys has no network XGMML: {path}")


def check_type_map(value: str) -> None:
    entries = [entry.strip() for entry in value.split(";") if entry.strip()]
    if len(entries) != 3:
        raise AcceptanceError(f"type_map must contain 3 Type entries: {value!r}")
    for entry in entries:
        if "=" not in entry:
            raise AcceptanceError(f"invalid type_map entry: {entry!r}")
        type_name, raw = entry.split("=", 1)
        fields = [field.strip() for field in raw.split(",")]
        if type_name not in {"Compound", "Target", "Disease"} or len(fields) != 5:
            raise AcceptanceError(f"invalid type_map entry: {entry!r}")
        if not fields[0].isupper() or not fields[1].startswith("#") or len(fields[1]) != 7:
            raise AcceptanceError(f"invalid type_map shape/fill: {entry!r}")
        for number in fields[2:]:
            try:
                if float(number) <= 0:
                    raise ValueError
            except ValueError as exc:
                raise AcceptanceError(f"invalid type_map size: {entry!r}") from exc


def inspect(output_dir: Path) -> dict[str, object]:
    out = output_dir.resolve()
    if not out.is_dir():
        raise AcceptanceError(f"output directory does not exist: {out}")
    resolved_manifest = out / "resolved_manifest.tsv"
    manifest = read_tsv(resolved_manifest, MANIFEST_COLUMNS)
    audit = read_tsv(out / "session_audit.tsv", AUDIT_COLUMNS)
    inputs = read_tsv(out / "input_sha256.tsv", ["Input", "SHA256"])

    if not (out / "R_sessionInfo.txt").is_file():
        raise AcceptanceError("missing R_sessionInfo.txt")
    if "Cytoscape:" not in (out / "R_sessionInfo.txt").read_text(
        encoding="utf-8", errors="replace"
    ):
        raise AcceptanceError("R_sessionInfo.txt does not record a Cytoscape version")

    audit_by_session = {row["Session"]: row for row in audit}
    if len(audit_by_session) != len(audit):
        raise AcceptanceError("session_audit.tsv contains duplicate Session values")
    if len(audit) != len(manifest):
        raise AcceptanceError(
            f"session_audit.tsv has {len(audit)} rows; manifest has {len(manifest)}"
        )

    for row in inputs:
        path = Path(row["Input"])
        if not path.is_file():
            raise AcceptanceError(f"input hash path is missing: {path}")
        actual = sha256(path)
        if actual.lower() != row["SHA256"].lower():
            raise AcceptanceError(f"input hash changed: {path}")

    checked = []
    for row in manifest:
        key = row["key"]
        kind = row["kind"]
        if kind not in {"CTD", "PPI"}:
            raise AcceptanceError(f"unexpected kind for {key}: {kind}")
        check_type_map(row["type_map"])
        if not row["cyrest_host"]:
            raise AcceptanceError(f"empty cyrest_host for {key}")
        try:
            port = int(row["cyrest_port"])
        except ValueError as exc:
            raise AcceptanceError(f"invalid cyrest_port for {key}: {row['cyrest_port']}") from exc
        if not 1 <= port <= 65535:
            raise AcceptanceError(f"cyrest_port out of range for {key}: {port}")

        stem = f"{key}_{kind}_draft"
        session_name = f"{stem}.cys"
        if session_name not in audit_by_session:
            raise AcceptanceError(f"missing audit row: {session_name}")
        session = audit_by_session[session_name]
        expected_style = f"{stem}_{out.name}"
        if session["Style"] != expected_style:
            raise AcceptanceError(
                f"{session_name}: style {session['Style']!r} != {expected_style!r}"
            )
        for column in ("Reopened", "Node_position_editable"):
            if session[column].upper() != "TRUE":
                raise AcceptanceError(f"{session_name}: {column} is not TRUE")
        if int(session["Nodes"]) != count_table_rows(out / f"{stem}_nodes.tsv"):
            raise AcceptanceError(f"{session_name}: node count does not match table")
        if int(session["Edges"]) != count_table_rows(out / f"{stem}_edges.tsv"):
            raise AcceptanceError(f"{session_name}: edge count does not match table")

        for suffix, checker in (
            (".cys", check_cys),
            (".png", check_png),
            (".svg", check_svg),
        ):
            path = out / f"{stem}{suffix}"
            checker(path)
        if sha256(out / session_name).lower() != session["SHA256"].lower():
            raise AcceptanceError(f"{session_name}: recorded SHA256 does not match the file")

        checked.append(
            {
                "key": key,
                "kind": kind,
                "nodes": int(session["Nodes"]),
                "edges": int(session["Edges"]),
                "session": session_name,
            }
        )

    return {
        "status": "ok",
        "output_dir": str(out),
        "sessions": checked,
        "inputs_checked": len(inputs),
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Check RCy3 acceptance output.")
    parser.add_argument("output_dir", type=Path, help="directory produced by render_drafts.R")
    parser.add_argument("--json", action="store_true", help="print a JSON result")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        result = inspect(args.output_dir)
    except AcceptanceError as exc:
        if args.json:
            print(json.dumps({"status": "failed", "error": str(exc)}, ensure_ascii=False))
        else:
            print(f"acceptance failed: {exc}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        print(f"acceptance ok: {result['output_dir']}")
        for item in result["sessions"]:
            print(f"- {item['session']}: {item['nodes']} nodes, {item['edges']} edges")
        print(f"checked {result['inputs_checked']} input hash(es)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
