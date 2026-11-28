#!/usr/bin/env python3
"""Prepare an RCy3 network-drafts manifest from frozen rnp network tables.

This script is a presentation-layer adapter, not an rnp command. It validates the
network tables, writes normalized node/edge tables and a manifest that the
rcy3-network-drafts skill can consume. It never downloads data or edits inputs.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
from collections import Counter
from pathlib import Path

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
CTD_NODE_COLUMNS = ["id", "Type", "Display_label", "name", "MOLID"]
CTD_EDGE_COLUMNS = ["source", "target", "interaction"]
PPI_NODE_COLUMNS = ["id", "name", "Degree"]
PPI_EDGE_COLUMNS = ["source", "target", "interaction", "combined_score"]
KEY_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]*$")
TYPE_NAMES = ("Compound", "Target", "Disease")
DEFAULT_TYPE_MAP = (
    "Compound=ELLIPSE,#E69F00,70,55,12;"
    "Target=RECTANGLE,#56B4E9,50,40,10;"
    "Disease=DIAMOND,#CC79A7,90,70,14"
)
DEFAULT_CYREST_HOST = "127.0.0.1"
DEFAULT_CYREST_PORT = 1234
COLOR_RE = re.compile(r"^#[0-9A-Fa-f]{6}$")
SHAPE_RE = re.compile(r"^[A-Z][A-Z_]*$")
HOST_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9.-]*$")


class ManifestError(Exception):
    """A user-facing input/contract error (exit 2)."""


def read_tsv(path: Path, required: list[str]) -> list[dict[str, str]]:
    if not path.is_file():
        raise ManifestError(f"missing table: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ManifestError(f"empty table: {path}")
        header = [name.strip() for name in reader.fieldnames]
        missing = [name for name in required if name not in header]
        if missing:
            raise ManifestError(f"{path}: missing column(s): {', '.join(missing)}")
        if len(header) != len(set(header)):
            raise ManifestError(f"{path}: duplicate header")
        rows: list[dict[str, str]] = []
        for line_number, raw in enumerate(reader, start=2):
            if raw is None or all((value or "").strip() == "" for value in raw.values()):
                continue
            row = {name: (raw.get(name) or "").strip() for name in header}
            if any("\t" in value for value in row.values()):
                raise ManifestError(f"{path}:{line_number}: tab inside a cell")
            rows.append(row)
    if not rows:
        raise ManifestError(f"{path}: no data rows")
    return rows


def write_tsv(path: Path, rows: list[dict[str, str]], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def rel_posix(path: Path, base: Path) -> str:
    try:
        return Path(os.path.relpath(path, base)).as_posix()
    except ValueError:
        return path.as_posix()


def input_record(path: Path, base: Path, role: str) -> dict[str, str]:
    return {"path": rel_posix(path, base), "sha256": sha256(path), "role": role}


def safe_key(value: str) -> str:
    key = re.sub(r"[^A-Za-z0-9_-]+", "_", value).strip("_")
    if not key:
        key = "figure"
    if not key[0].isalnum():
        key = f"f_{key}"
    return key


def parse_type_map(value: str) -> str:
    """Validate and canonicalize a Type=shape,fill,width,height,font map."""
    entries: dict[str, str] = {}
    for raw_entry in value.split(";"):
        entry = raw_entry.strip()
        if not entry:
            continue
        if entry.count("=") != 1:
            raise ManifestError(f"invalid type_map entry (expected Type=...): {entry}")
        type_name, raw_spec = (part.strip() for part in entry.split("=", 1))
        if type_name not in TYPE_NAMES:
            raise ManifestError(f"unknown type_map Type: {type_name}")
        fields = [field.strip() for field in raw_spec.split(",")]
        if len(fields) != 5:
            raise ManifestError(
                f"type_map {type_name} needs shape,color,width,height,font: {raw_spec}"
            )
        shape, color, width, height, font = fields
        if not SHAPE_RE.fullmatch(shape):
            raise ManifestError(f"invalid type_map shape for {type_name}: {shape}")
        if not COLOR_RE.fullmatch(color):
            raise ManifestError(f"invalid type_map color for {type_name}: {color}")
        for label, number in (("width", width), ("height", height), ("font", font)):
            try:
                numeric = float(number)
            except ValueError as exc:
                raise ManifestError(
                    f"invalid type_map {label} for {type_name}: {number}"
                ) from exc
            if numeric <= 0:
                raise ManifestError(f"type_map {label} for {type_name} must be positive")
        entries[type_name] = ",".join(fields)
    missing = [name for name in TYPE_NAMES if name not in entries]
    if missing:
        raise ManifestError(f"type_map is missing: {', '.join(missing)}")
    return ";".join(f"{name}={entries[name]}" for name in TYPE_NAMES)


def validate_cyrest_host(value: str) -> str:
    if not HOST_RE.fullmatch(value):
        raise ManifestError(f"invalid CyREST host: {value}")
    return value


def validate_cyrest_port(value: int) -> int:
    if not 1 <= value <= 65535:
        raise ManifestError(f"CyREST port out of range: {value}")
    return value


def one_disease(nodes: list[dict[str, str]], path: Path) -> None:
    diseases = [row for row in nodes if row["Type"] == "Disease"]
    if len(diseases) != 1:
        raise ManifestError(f"{path}: expected exactly one Disease node, found {len(diseases)}")


def validate_ctd(
    nodes: list[dict[str, str]],
    edges: list[dict[str, str]],
    attributes: list[dict[str, str]] | None,
    nodes_path: Path,
    edges_path: Path,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    ids: set[str] = set()
    for row in nodes:
        node_id = row["Node"]
        if not node_id:
            raise ManifestError(f"{nodes_path}: empty Node")
        if node_id in ids:
            raise ManifestError(f"{nodes_path}: duplicate Node: {node_id}")
        ids.add(node_id)
        if row["Type"] not in {"Compound", "Target", "Disease"}:
            raise ManifestError(f"{nodes_path}: unexpected Type {row['Type']!r}")
        if not row["Label"]:
            raise ManifestError(f"{nodes_path}: empty Label for {node_id}")
    one_disease(nodes, nodes_path)

    attr_by_node: dict[str, dict[str, str]] = {}
    if attributes is not None:
        for row in attributes:
            node_id = row["Node"]
            if not node_id or node_id not in ids:
                raise ManifestError(f"node_attributes.tsv: unknown Node: {node_id}")
            if node_id in attr_by_node:
                raise ManifestError(f"node_attributes.tsv: duplicate Node: {node_id}")
            attr_by_node[node_id] = row
            declared_type = row.get("Type", "")
            node_type = next(item["Type"] for item in nodes if item["Node"] == node_id)
            if declared_type and declared_type != node_type:
                raise ManifestError(
                    f"node_attributes.tsv: Type mismatch for {node_id}: "
                    f"{declared_type!r} != {node_type!r}"
                )

    normalized_nodes: list[dict[str, str]] = []
    for row in nodes:
        node_id = row["Node"]
        node_type = row["Type"]
        label = row["Label"]
        molid = attr_by_node.get(node_id, {}).get("MOLID", "")
        display_label = molid if node_type == "Compound" and molid else label
        normalized_nodes.append(
            {
                "id": node_id,
                "Type": node_type,
                "Display_label": display_label,
                "name": label,
                "MOLID": molid,
            }
        )

    seen_edges: set[tuple[str, str, str]] = set()
    normalized_edges: list[dict[str, str]] = []
    for row in edges:
        source, target, interaction = row["Source"], row["Target"], row["Interaction"]
        if not source or not target or not interaction:
            raise ManifestError(f"{edges_path}: empty edge field")
        if source == target:
            raise ManifestError(f"{edges_path}: self-loop: {source}")
        if source not in ids or target not in ids:
            raise ManifestError(f"{edges_path}: endpoint missing from nodes: {source} -> {target}")
        key = (source, target, interaction)
        if key in seen_edges:
            raise ManifestError(
                f"{edges_path}: duplicate edge: {source} -> {target} ({interaction})"
            )
        seen_edges.add(key)
        normalized_edges.append(
            {"source": source, "target": target, "interaction": interaction}
        )
    return normalized_nodes, normalized_edges


def validate_ppi(
    nodes: list[dict[str, str]],
    edges: list[dict[str, str]],
    nodes_path: Path,
    edges_path: Path,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    ids: set[str] = set()
    declared_degree: dict[str, str] = {}
    for row in nodes:
        node_id = row["id"]
        if not node_id:
            raise ManifestError(f"{nodes_path}: empty id")
        if node_id in ids:
            raise ManifestError(f"{nodes_path}: duplicate id: {node_id}")
        ids.add(node_id)
        if not row["name"]:
            raise ManifestError(f"{nodes_path}: empty name for {node_id}")
        if row.get("Degree", ""):
            declared_degree[node_id] = row["Degree"]

    seen_edges: set[tuple[str, str]] = set()
    pair_keys: set[tuple[str, str]] = set()
    degree: Counter[str] = Counter()
    normalized_edges: list[dict[str, str]] = []
    scored_edges = 0
    for row in edges:
        source, target, interaction = row["source"], row["target"], row["interaction"]
        if not source or not target or not interaction:
            raise ManifestError(f"{edges_path}: empty edge field")
        if source == target:
            raise ManifestError(f"{edges_path}: self-loop: {source}")
        if source not in ids or target not in ids:
            raise ManifestError(f"{edges_path}: endpoint missing from nodes: {source} -> {target}")
        edge_key = (source, target, interaction)
        pair = tuple(sorted((source, target)))
        if edge_key in seen_edges:
            raise ManifestError(f"{edges_path}: duplicate edge: {source} -> {target}")
        if pair in pair_keys:
            raise ManifestError(f"{edges_path}: duplicate undirected pair: {pair[0]} -- {pair[1]}")
        seen_edges.add(edge_key)
        pair_keys.add(pair)
        degree[source] += 1
        degree[target] += 1
        normalized_edge = {
            "source": source,
            "target": target,
            "interaction": interaction,
        }
        score = row.get("combined_score", "")
        if score:
            try:
                numeric = float(score)
            except ValueError as exc:
                raise ManifestError(f"{edges_path}: invalid combined_score: {score}") from exc
            if not 0.0 <= numeric <= 1.0:
                raise ManifestError(f"{edges_path}: combined_score outside [0, 1]: {score}")
            normalized_edge["combined_score"] = score
            scored_edges += 1
        normalized_edges.append(normalized_edge)

    if scored_edges and scored_edges != len(normalized_edges):
        raise ManifestError(
            f"{edges_path}: combined_score must be present on every edge or omitted"
        )

    normalized_nodes: list[dict[str, str]] = []
    for row in nodes:
        node_id = row["id"]
        actual = degree.get(node_id, 0)
        if node_id in declared_degree:
            try:
                declared = int(declared_degree[node_id])
            except ValueError as exc:
                raise ManifestError(
                    f"{nodes_path}: invalid Degree for {node_id}: {declared_degree[node_id]}"
                ) from exc
            if declared != actual:
                raise ManifestError(
                    f"{nodes_path}: Degree for {node_id} is {declared}, recomputed {actual}"
                )
        normalized_nodes.append({"id": node_id, "name": row["name"], "Degree": str(actual)})
    return normalized_nodes, normalized_edges


def discover_ctd_groups(network_dir: Path, selected: list[str] | None) -> list[tuple[str, Path]]:
    if not network_dir.is_dir():
        raise ManifestError(f"network directory not found: {network_dir}")
    direct = (network_dir / "nodes.tsv").is_file() and (network_dir / "edges.tsv").is_file()
    if direct:
        groups = [(network_dir.name or "all", network_dir)]
    else:
        groups = [
            (child.name, child)
            for child in sorted(network_dir.iterdir())
            if child.is_dir()
            and (child / "nodes.tsv").is_file()
            and (child / "edges.tsv").is_file()
        ]
    if selected:
        wanted = set(selected)
        groups = [(name, path) for name, path in groups if name in wanted]
        missing = wanted - {name for name, _ in groups}
        if missing:
            raise ManifestError(f"network group not found: {', '.join(sorted(missing))}")
    if not groups:
        raise ManifestError(f"no network group with nodes.tsv and edges.tsv under {network_dir}")
    return groups


def build(args: argparse.Namespace) -> None:
    out = Path(args.out).resolve()
    if out.exists():
        raise ManifestError(f"output directory already exists: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)

    type_map = parse_type_map(args.type_map)
    cyrest_host = validate_cyrest_host(args.cyrest_host)
    cyrest_port = validate_cyrest_port(args.cyrest_port)

    reference = Path(args.reference_cys).resolve()
    if not reference.is_file():
        raise ManifestError(f"reference .cys not found: {reference}")
    if reference.suffix.lower() != ".cys":
        raise ManifestError(f"reference must end in .cys: {reference}")

    ctd_groups = []
    if args.network_dir:
        ctd_groups = discover_ctd_groups(Path(args.network_dir).resolve(), args.group)
        if args.key and len(ctd_groups) != 1:
            raise ManifestError("--key can only be used with one network group")

    if not ctd_groups and not (args.ppi_nodes or args.ppi_edges):
        raise ManifestError("provide --network-dir or both --ppi-nodes and --ppi-edges")
    if bool(args.ppi_nodes) != bool(args.ppi_edges):
        raise ManifestError("--ppi-nodes and --ppi-edges must be provided together")

    temp = Path(tempfile.mkdtemp(prefix=".rcy3-manifest-", dir=str(out.parent)))
    try:
        table_dir = temp / "tables"
        table_dir.mkdir()
        rows: list[dict[str, str]] = []
        used_keys: set[str] = set()
        inputs: list[dict[str, str]] = []
        table_counts: list[dict[str, str | int]] = []

        for group_name, group_dir in ctd_groups:
            key = safe_key(args.key or group_name)
            if key in used_keys:
                raise ManifestError(f"duplicate manifest key: {key}")
            used_keys.add(key)
            nodes_path = group_dir / "nodes.tsv"
            edges_path = group_dir / "edges.tsv"
            attrs_path = group_dir / "node_attributes.tsv"
            nodes = read_tsv(nodes_path, ["Node", "Type", "Label"])
            edges = read_tsv(edges_path, ["Source", "Target", "Interaction"])
            attributes = read_tsv(attrs_path, ["Node", "MOLID"]) if attrs_path.is_file() else None
            normalized_nodes, normalized_edges = validate_ctd(
                nodes, edges, attributes, nodes_path, edges_path
            )
            nodes_out = table_dir / f"{key}_nodes.tsv"
            edges_out = table_dir / f"{key}_edges.tsv"
            write_tsv(nodes_out, normalized_nodes, CTD_NODE_COLUMNS)
            write_tsv(edges_out, normalized_edges, CTD_EDGE_COLUMNS)
            rows.append(
                {
                    "key": key,
                    "kind": "CTD",
                    "nodes": rel_posix(nodes_out, temp),
                    "edges": rel_posix(edges_out, temp),
                    "reference_cys": rel_posix(reference, temp),
                    "reference_view": args.reference_view,
                    "type_map": type_map,
                    "cyrest_host": cyrest_host,
                    "cyrest_port": str(cyrest_port),
                }
            )
            inputs.extend(
                [
                    input_record(nodes_path, temp, "ctd_nodes"),
                    input_record(edges_path, temp, "ctd_edges"),
                ]
            )
            if attributes is not None:
                inputs.append(input_record(attrs_path, temp, "ctd_attributes"))
            table_counts.append(
                {
                    "key": key,
                    "kind": "CTD",
                    "nodes": len(normalized_nodes),
                    "edges": len(normalized_edges),
                }
            )

        if args.ppi_nodes and args.ppi_edges:
            key = safe_key(args.ppi_key)
            if key in used_keys:
                raise ManifestError(f"duplicate manifest key: {key}")
            used_keys.add(key)
            ppi_nodes_path = Path(args.ppi_nodes).resolve()
            ppi_edges_path = Path(args.ppi_edges).resolve()
            ppi_nodes = read_tsv(ppi_nodes_path, ["id", "name"])
            ppi_edges = read_tsv(ppi_edges_path, ["source", "target", "interaction"])
            normalized_nodes, normalized_edges = validate_ppi(
                ppi_nodes, ppi_edges, ppi_nodes_path, ppi_edges_path
            )
            nodes_out = table_dir / f"{key}_nodes.tsv"
            edges_out = table_dir / f"{key}_edges.tsv"
            write_tsv(nodes_out, normalized_nodes, PPI_NODE_COLUMNS)
            ppi_edge_columns = list(PPI_EDGE_COLUMNS)
            if not any("combined_score" in row for row in normalized_edges):
                ppi_edge_columns.remove("combined_score")
            write_tsv(edges_out, normalized_edges, ppi_edge_columns)
            rows.append(
                {
                    "key": key,
                    "kind": "PPI",
                    "nodes": rel_posix(nodes_out, temp),
                    "edges": rel_posix(edges_out, temp),
                    "reference_cys": rel_posix(reference, temp),
                    "reference_view": args.reference_view,
                    "type_map": type_map,
                    "cyrest_host": cyrest_host,
                    "cyrest_port": str(cyrest_port),
                }
            )
            inputs.extend(
                [
                    input_record(ppi_nodes_path, temp, "ppi_nodes"),
                    input_record(ppi_edges_path, temp, "ppi_edges"),
                ]
            )
            table_counts.append(
                {
                    "key": key,
                    "kind": "PPI",
                    "nodes": len(normalized_nodes),
                    "edges": len(normalized_edges),
                }
            )

        rows.sort(key=lambda row: (row["key"], row["kind"]))
        manifest_path = temp / "manifest.tsv"
        write_tsv(manifest_path, rows, MANIFEST_COLUMNS)
        manifest_digest = sha256(manifest_path)
        audit = {
            "schema_version": 2,
            "generated_by": "scripts/prepare_rcy3_manifest.py",
            "manifest_sha256": manifest_digest,
            "render": {
                "type_map": type_map,
                "cyrest_host": cyrest_host,
                "cyrest_port": cyrest_port,
            },
            "reference": {
                "path": rel_posix(reference, temp),
                "sha256": sha256(reference),
                "view": args.reference_view,
            },
            "inputs": inputs,
            "tables": table_counts,
        }
        (temp / "manifest_audit.json").write_text(
            json.dumps(audit, indent=2, ensure_ascii=False, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        os.replace(temp, out)
    except Exception:
        shutil.rmtree(temp, ignore_errors=True)
        raise

    print(f"wrote {out / 'manifest.tsv'} ({len(rows)} row(s))")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Prepare a manifest for the rcy3-network-drafts skill."
    )
    parser.add_argument("--network-dir", help="rnp network directory or one group directory")
    parser.add_argument(
        "--group",
        action="append",
        default=None,
        help="network group name (repeatable; default: all groups)",
    )
    parser.add_argument("--key", help="manifest key; only with one network group")
    parser.add_argument("--ppi-nodes", help="optional audited PPI nodes.tsv")
    parser.add_argument("--ppi-edges", help="optional audited PPI edges.tsv")
    parser.add_argument("--ppi-key", default="ppi", help="manifest key for the PPI row")
    parser.add_argument("--reference-cys", required=True, help="real reference Cytoscape .cys")
    parser.add_argument("--reference-view", default="", help="views/<name>.xgmml basename")
    parser.add_argument(
        "--type-map",
        default=DEFAULT_TYPE_MAP,
        help="Type=shape,fill,width,height,font entries separated by ';'",
    )
    parser.add_argument(
        "--cyrest-host",
        default=DEFAULT_CYREST_HOST,
        help="CyREST host written to the manifest",
    )
    parser.add_argument(
        "--cyrest-port",
        type=int,
        default=DEFAULT_CYREST_PORT,
        help="CyREST port written to the manifest",
    )
    parser.add_argument("--out", required=True, help="new output directory")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    try:
        build(parse_args(argv))
    except ManifestError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except Exception as exc:  # pragma: no cover - defensive boundary
        print(f"internal error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
