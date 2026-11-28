"""Contract tests for the presentation-layer RCy3 manifest adapter."""

from __future__ import annotations

import csv
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "scripts" / "prepare_rcy3_manifest.py"
FIXTURE = REPO_ROOT / "examples" / "network-figures"


def _run(*args: object) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, args)],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _args(out: Path) -> list[object]:
    return [
        "--network-dir",
        FIXTURE / "network",
        "--ppi-nodes",
        FIXTURE / "ppi" / "nodes.tsv",
        "--ppi-edges",
        FIXTURE / "ppi" / "edges.tsv",
        "--reference-cys",
        FIXTURE / "reference" / "PLACEHOLDER.cys",
        "--out",
        out,
    ]


def test_fixture_manifest_is_stable(tmp_path: Path) -> None:
    out1 = tmp_path / "out1"
    result = _run(*_args(out1))
    assert result.returncode == 0, result.stderr
    assert (out1 / "manifest.tsv").is_file()
    assert (out1 / "manifest_audit.json").is_file()

    manifest = _read_tsv(out1 / "manifest.tsv")
    expected = _read_tsv(FIXTURE / "expected" / "manifest.tsv")
    assert [row["key"] for row in manifest] == [row["key"] for row in expected]
    assert [row["kind"] for row in manifest] == [row["kind"] for row in expected]
    assert [row["nodes"] for row in manifest] == [row["nodes"] for row in expected]
    assert [row["edges"] for row in manifest] == [row["edges"] for row in expected]
    assert [row["reference_view"] for row in manifest] == [
        row["reference_view"] for row in expected
    ]
    assert [row["type_map"] for row in manifest] == [row["type_map"] for row in expected]
    assert [row["cyrest_host"] for row in manifest] == [
        row["cyrest_host"] for row in expected
    ]
    assert [row["cyrest_port"] for row in manifest] == [
        row["cyrest_port"] for row in expected
    ]
    assert [row["key"] for row in manifest] == ["all", "ppi"]
    assert list(manifest[0]) == [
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
    assert all(row["cyrest_host"] == "127.0.0.1" for row in manifest)
    assert all(row["cyrest_port"] == "1234" for row in manifest)
    assert all("Disease=DIAMOND" in row["type_map"] for row in manifest)
    for row in manifest:
        assert row["reference_cys"].endswith("reference/PLACEHOLDER.cys")
        assert row["reference_view"] == ""
        assert not row["nodes"].startswith("/")
        assert (out1 / row["nodes"]).is_file()
        assert (out1 / row["edges"]).is_file()

    ctd_nodes = _read_tsv(out1 / "tables" / "all_nodes.tsv")
    assert [(row["id"], row["Display_label"], row["name"]) for row in ctd_nodes] == [
        ("Quercetin", "MOL0001", "Quercetin"),
        ("Kaempferol", "MOL0002", "Kaempferol"),
        ("PTGS2", "PTGS2", "PTGS2"),
        ("TNF", "TNF", "TNF"),
        ("Fixture disease", "Fixture disease", "Fixture disease"),
    ]
    ctd_edges = _read_tsv(out1 / "tables" / "all_edges.tsv")
    assert len(ctd_edges) == 4
    assert {row["interaction"] for row in ctd_edges} == {
        "compound-target",
        "target-disease",
    }

    ppi_nodes = _read_tsv(out1 / "tables" / "ppi_nodes.tsv")
    assert [(row["id"], row["Degree"]) for row in ppi_nodes] == [
        ("PTGS2", "2"),
        ("TNF", "1"),
        ("ICAM1", "1"),
    ]
    ppi_edges = _read_tsv(out1 / "tables" / "ppi_edges.tsv")
    assert [row["combined_score"] for row in ppi_edges] == ["0.82", "0.71"]

    audit = json.loads((out1 / "manifest_audit.json").read_text(encoding="utf-8"))
    assert audit["schema_version"] == 2
    assert audit["render"] == {
        "type_map": expected[0]["type_map"],
        "cyrest_host": "127.0.0.1",
        "cyrest_port": 1234,
    }
    assert audit["reference"]["view"] == ""
    assert audit["tables"] == [
        {"key": "all", "kind": "CTD", "nodes": 5, "edges": 4},
        {"key": "ppi", "kind": "PPI", "nodes": 3, "edges": 2},
    ]
    assert len(audit["inputs"]) == 5
    assert audit["manifest_sha256"] == hashlib.sha256(
        (out1 / "manifest.tsv").read_bytes()
    ).hexdigest()

    out2 = tmp_path / "out2"
    result = _run(*_args(out2))
    assert result.returncode == 0, result.stderr
    assert (out1 / "manifest.tsv").read_bytes() == (out2 / "manifest.tsv").read_bytes()


def test_type_map_and_cyrest_are_explicit(tmp_path: Path) -> None:
    custom = (
        "Compound=ROUND_RECTANGLE,#FFFFFF,61,51,11;"
        "Target=ELLIPSE,#000000,41,31,9;"
        "Disease=OCTAGON,#123456,81,61,13"
    )
    out = tmp_path / "out"
    result = _run(
        *_args(out),
        "--type-map",
        custom,
        "--cyrest-host",
        "localhost",
        "--cyrest-port",
        4321,
    )
    assert result.returncode == 0, result.stderr
    manifest = _read_tsv(out / "manifest.tsv")
    assert manifest[0]["type_map"] == custom
    assert manifest[0]["cyrest_host"] == "localhost"
    assert manifest[0]["cyrest_port"] == "4321"


def test_invalid_type_map_is_rejected(tmp_path: Path) -> None:
    out = tmp_path / "out"
    result = _run(*_args(out), "--type-map", "Compound=ELLIPSE,#FFFFFF,70,55")
    assert result.returncode == 2
    assert "type_map" in result.stderr
    assert not out.exists()


def test_bad_endpoint_is_rejected_without_output(tmp_path: Path) -> None:
    network = tmp_path / "network"
    shutil.copytree(FIXTURE / "network", network)
    edges = network / "all" / "edges.tsv"
    with edges.open("a", encoding="utf-8", newline="") as handle:
        handle.write("Missing\tPTGS2\tcompound-target\n")
    out = tmp_path / "out"
    result = _run(
        "--network-dir",
        network,
        "--reference-cys",
        FIXTURE / "reference" / "PLACEHOLDER.cys",
        "--out",
        out,
    )
    assert result.returncode == 2
    assert "endpoint missing" in result.stderr
    assert not out.exists()


def test_ppi_degree_mismatch_is_rejected(tmp_path: Path) -> None:
    nodes = tmp_path / "nodes.tsv"
    nodes.write_text(
        "id\tname\tDegree\nPTGS2\tPTGS2\t1\nTNF\tTNF\t1\nICAM1\tICAM1\t1\n",
        encoding="utf-8",
    )
    out = tmp_path / "out"
    result = _run(
        "--ppi-nodes",
        nodes,
        "--ppi-edges",
        FIXTURE / "ppi" / "edges.tsv",
        "--reference-cys",
        FIXTURE / "reference" / "PLACEHOLDER.cys",
        "--out",
        out,
    )
    assert result.returncode == 2
    assert "recomputed" in result.stderr
    assert not out.exists()


def test_ppi_score_column_is_omitted_when_absent(tmp_path: Path) -> None:
    edges = tmp_path / "edges.tsv"
    edges.write_text(
        "source\ttarget\tinteraction\nPTGS2\tTNF\tfunctional\nPTGS2\tICAM1\tfunctional\n",
        encoding="utf-8",
    )
    out = tmp_path / "out"
    result = _run(
        "--ppi-nodes",
        FIXTURE / "ppi" / "nodes.tsv",
        "--ppi-edges",
        edges,
        "--reference-cys",
        FIXTURE / "reference" / "PLACEHOLDER.cys",
        "--out",
        out,
    )
    assert result.returncode == 0, result.stderr
    header = (out / "tables" / "ppi_edges.tsv").read_text(encoding="utf-8").splitlines()[0]
    assert "combined_score" not in header


def test_ppi_partial_score_column_is_rejected(tmp_path: Path) -> None:
    edges = tmp_path / "edges.tsv"
    edges.write_text(
        "source\ttarget\tinteraction\tcombined_score\n"
        "PTGS2\tTNF\tfunctional\t0.82\n"
        "PTGS2\tICAM1\tfunctional\t\n",
        encoding="utf-8",
    )
    out = tmp_path / "out"
    result = _run(
        "--ppi-nodes",
        FIXTURE / "ppi" / "nodes.tsv",
        "--ppi-edges",
        edges,
        "--reference-cys",
        FIXTURE / "reference" / "PLACEHOLDER.cys",
        "--out",
        out,
    )
    assert result.returncode == 2
    assert "every edge or omitted" in result.stderr
    assert not out.exists()


def test_existing_output_is_not_overwritten(tmp_path: Path) -> None:
    out = tmp_path / "out"
    out.mkdir()
    result = _run(*_args(out))
    assert result.returncode == 2
    assert "already exists" in result.stderr
