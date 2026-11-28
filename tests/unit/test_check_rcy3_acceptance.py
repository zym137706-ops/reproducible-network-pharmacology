"""Contract tests for the RCy3 post-render acceptance checker."""

from __future__ import annotations

import base64
import csv
import hashlib
import subprocess
import sys
import zipfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "scripts" / "check_rcy3_acceptance.py"

PNG_1X1 = base64.b64decode(
    "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAQAAAC1HAwCAAAAC0lEQVR42mP8/x8AAwMCAO+/p9sAAAAASUVORK5CYII="
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_tsv(path: Path, columns: list[str], rows: list[list[str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def _make_output(tmp_path: Path) -> Path:
    out = tmp_path / "figures_render"
    out.mkdir()
    nodes = out / "demo_CTD_draft_nodes.tsv"
    edges = out / "demo_CTD_draft_edges.tsv"
    _write_tsv(
        nodes,
        ["id", "Type", "Display_label", "name", "MOLID"],
        [
            ["C1", "Compound", "MOL0001", "Quercetin", "MOL0001"],
            ["C2", "Compound", "MOL0002", "Kaempferol", "MOL0002"],
            ["T1", "Target", "TNF", "TNF", ""],
            ["T2", "Target", "IL6", "IL6", ""],
            ["D1", "Disease", "Fixture disease", "Fixture disease", ""],
        ],
    )
    _write_tsv(
        edges,
        ["source", "target", "interaction"],
        [
            ["C1", "T1", "compound-target"],
            ["C1", "T2", "compound-target"],
            ["C2", "T1", "compound-target"],
            ["T2", "D1", "target-disease"],
        ],
    )
    reference = tmp_path / "reference.cys"
    with zipfile.ZipFile(reference, "w") as archive:
        archive.writestr("networks/reference.xgmml", "<graph/>\n" + "x" * 200)
    session = out / "demo_CTD_draft.cys"
    with zipfile.ZipFile(session, "w") as archive:
        archive.writestr("networks/demo.xgmml", "<graph/>\n" + "x" * 200)
    (out / "demo_CTD_draft.png").write_bytes(PNG_1X1 + b"x" * 100)
    (out / "demo_CTD_draft.svg").write_text(
        '<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10">'
        "<title>acceptance fixture</title></svg>\n",
        encoding="utf-8",
    )
    manifest = out / "resolved_manifest.tsv"
    _write_tsv(
        manifest,
        [
            "key",
            "kind",
            "nodes",
            "edges",
            "reference_cys",
            "reference_view",
            "type_map",
            "cyrest_host",
            "cyrest_port",
        ],
        [
            [
                "demo",
                "CTD",
                str(nodes),
                str(edges),
                str(reference),
                "",
                "Compound=ELLIPSE,#E69F00,70,55,12;"
                "Target=RECTANGLE,#56B4E9,50,40,10;"
                "Disease=DIAMOND,#CC79A7,90,70,14",
                "127.0.0.1",
                "1234",
            ]
        ],
    )
    _write_tsv(
        out / "session_audit.tsv",
        ["Session", "Nodes", "Edges", "Style", "Reopened", "Node_position_editable", "SHA256"],
        [
            [
                session.name,
                "5",
                "4",
                "demo_CTD_draft_figures_render",
                "TRUE",
                "TRUE",
                _sha256(session),
            ]
        ],
    )
    _write_tsv(
        out / "input_sha256.tsv",
        ["Input", "SHA256"],
        [
            [str(manifest), _sha256(manifest)],
            [str(nodes), _sha256(nodes)],
            [str(edges), _sha256(edges)],
            [str(reference), _sha256(reference)],
        ],
    )
    (out / "R_sessionInfo.txt").write_text(
        "Cytoscape: 3.10.5\nR version 4.5.2\nRCy3 2.32.0\n",
        encoding="utf-8",
    )
    return out


def _run(path: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), str(path), "--json"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


def test_acceptance_output_passes(tmp_path: Path) -> None:
    result = _run(_make_output(tmp_path))
    assert result.returncode == 0, result.stderr
    assert '"status": "ok"' in result.stdout


def test_tampered_session_hash_fails(tmp_path: Path) -> None:
    out = _make_output(tmp_path)
    audit = out / "session_audit.tsv"
    text = audit.read_text(encoding="utf-8")
    audit.write_text(text.replace(_sha256(out / "demo_CTD_draft.cys"), "0" * 64), encoding="utf-8")
    result = _run(out)
    assert result.returncode == 2
    assert "recorded SHA256" in result.stdout
