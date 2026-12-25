"""Offline nomination end to end, including real stage audits and manifest drift."""

import json
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from pairs_support import PTGS2_TWO_RECORDS, TWO_PROTEIN_HGNC, build, export, target
from selection_ingest_support import ALL_FOUR, EVERYTHING_DECIDED, FOUR_OK, downstream, ingest, make

from rnp.cli import main
from rnp.config import load_schema
from rnp.io.tables import read_table
from rnp.pairs import PAIR_COLUMNS
from rnp.provenance import sha256_file


def command(config, directory, *args):
    return ["pairs", "nominate", "--config", str(config), "--intersect", str(directory), *args]


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


@pytest.fixture
def case(tmp_path):
    return build(tmp_path, {"c1.csv": export(*PTGS2_TWO_RECORDS)}, hgnc=TWO_PROTEIN_HGNC)


def test_nomination_audit_manifest_and_repeat(case, tmp_path, capsys):
    args = command(case.config, case.intersect)
    assert main(args) == 0
    root = case.run_dir / "pairs"
    table = root / "candidate_pairs.tsv"
    audit = read(root / "pairs_audit.json")
    validator = Draft202012Validator(load_schema("pairs_audit"))
    validator.validate(audit)
    assert not validator.is_valid(dict(audit, candidate_pairs_sha256="bad"))
    assert audit["candidate_pairs_sha256"] == sha256_file(table)
    assert audit["summary"]["statuses"]["needs_review"] == 2
    assert [r["network_result"] for r in read_table(table)] == ["edge_record", "other_record"]
    manifest = read(root / "run_manifest.json")
    assert manifest["command"] == "pairs nominate"
    assert audit["parents"] == manifest["parents"]
    assert audit["inputs"] == manifest["inputs"]
    assert {p["stage"] for p in manifest["parents"]} == {
        "intersect",
        "ingest stp",
        "ingest compounds",
    }
    for p in manifest["parents"]:
        assert p["audit_sha256"] == sha256_file(Path(p["dir"]) / p["audit"])
    assert main(args) == 2
    assert main([*args, "--out", str(tmp_path / "repeat")]) == 0
    assert table.read_bytes() == (tmp_path / "repeat/candidate_pairs.tsv").read_bytes()
    verify = ["manifest", "--run-dir", str(root), "--check-inputs"]
    assert main(verify) == 0
    capsys.readouterr()
    (case.root / "inputs/stp/c1.csv").write_bytes(b"changed")
    assert main(verify) == 3
    assert "c1.csv" in capsys.readouterr().out


@pytest.mark.parametrize(
    "directory,name",
    [
        ("run_dir", "targets.tsv"),
        ("run_dir", "compounds_registered.tsv"),
        ("intersect", "edges.tsv"),
        ("intersect", "target_exclusions.tsv"),
        ("intersect", "intersection_genes.tsv"),
        ("root", "inputs/stp/c1.csv"),
        ("root", "inputs/hgnc.tsv"),
        ("root", "inputs/disease.txt"),
        ("root", "inputs/log.tsv"),
        ("compounds", "compound_structures.tsv"),
        ("run_dir", "stp_audit.json"),
        ("compounds", "compounds_audit.json"),
        ("root", "run.yaml"),
    ],
)
def test_drift_refused_even_with_override(case, directory, name, capsys):
    path = getattr(case, directory) / name
    with path.open("ab") as f:
        f.write(b"\n")
    assert main(command(case.config, case.intersect, "--allow-partial")) == 2
    assert "unexpected error" not in capsys.readouterr().err
    assert not (case.run_dir / "pairs").exists()


def test_broken_parent_link(case):
    file = case.intersect / "run_manifest.json"
    manifest = read(file)
    manifest["parents"] = []
    file.write_text(json.dumps(manifest), encoding="utf-8")
    assert main(command(case.config, case.intersect)) == 2


@pytest.mark.parametrize("change", ["missing", "command", "status", "inputs", "detached"])
def test_bad_manifest_cannot_be_overridden(case, change):
    file = case.run_dir / "run_manifest.json"
    manifest = read(file)
    if change == "missing":
        file.unlink()
    else:
        if change == "detached":
            manifest["parents"] = []
        else:
            key, value = {
                "command": ("command", "network"),
                "status": ("stage_status", "partial"),
                "inputs": ("inputs", []),
            }[change]
            manifest[key] = value
        file.write_text(json.dumps(manifest), encoding="utf-8")
    assert main(command(case.config, case.intersect, "--allow-partial")) == 2
    assert not (case.run_dir / "pairs").exists()


def test_drift_during_nomination_discards_staged_output(case, monkeypatch):
    from rnp.analysis import pairs

    build_manifest = pairs.build_manifest

    def changed(**kwargs):
        (case.intersect / "edges.tsv").write_bytes(b"changed")
        return build_manifest(**kwargs)

    monkeypatch.setattr(pairs, "build_manifest", changed)
    assert main(command(case.config, case.intersect)) == 2
    assert not (case.run_dir / "pairs").exists()
    assert not list(case.run_dir.glob(".pairs.tmp-*"))


def test_empty_name_only(tmp_path):
    complex_row = target("Complex", "N/A", "P06756&O00570", "0.512")
    case = build(tmp_path, {"c1.csv": export(complex_row)}, structures=False)
    assert main(command(case.config, case.intersect)) == 0
    root = case.run_dir / "pairs"
    assert (root / "candidate_pairs.tsv").read_text(encoding="utf-8-sig").splitlines() == [
        "\t".join(PAIR_COLUMNS)
    ]
    audit = read(root / "pairs_audit.json")
    assert audit["summary"]["pairs"] == 0
    assert audit["not_pairable"][0]["reason"] == "composite_target"


@pytest.mark.parametrize("mode", ["complete", "selection", "compounds"])
def test_selection_and_partial_propagation(tmp_path, mode):
    partial = mode != "complete"
    if partial:
        case = make(tmp_path, ALL_FOUR if mode == "selection" else EVERYTHING_DECIDED)
    else:
        case = make(tmp_path, EVERYTHING_DECIDED, FOUR_OK)
    root = Path(ingest(case)["run_dir"])
    downstream(case, root, allow_partial=partial)
    args = command(case.config, root / "intersect")
    if partial:
        assert main(args) == 2
        assert not (root / "pairs").exists()
        args.append("--allow-partial")
    assert main(args) == (3 if partial else 0)
    audit = read(root / "pairs/pairs_audit.json")
    assert audit["stage_status"] == ("partial_override" if partial else "complete")
    assert any(p["status_override"] for p in audit["parents"]) == partial
    expected = {"CMP0001"} if mode == "selection" else {"CMP0001", "CMP0004"}
    assert {r["compound_id"] for r in read_table(root / "pairs/candidate_pairs.tsv")} == expected
    case.decisions.write_bytes(b"drift")
    assert main([*args, "--out", str(tmp_path / "drift")]) == 2
