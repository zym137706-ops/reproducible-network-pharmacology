"""Offline review -> frozen receptor checks with synthetic records only."""

import json
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from pairs_support import PTGS2_TWO_RECORDS, TWO_PROTEIN_HGNC, build, export
from receptor_support import PDB_ID, freeze, spec
from test_pairs_review import FIELDS, prepare, read

from rnp.analysis import receptors
from rnp.cli import main
from rnp.config import load_schema
from rnp.io.tables import read_table, write_table
from rnp.pairs import PAIR_COLUMNS
from rnp.provenance import sha256_file, write_json
from rnp.receptors import RESIDUE_MAP_COLUMNS

COLUMNS = ["pair_id", "reviewed_pairs_sha256", "pdb_id", "chain", "site_residues"]


def setup_check(tmp_path, mode="normal"):
    c = build(tmp_path, {"c1.csv": export(*PTGS2_TWO_RECORDS)}, hgnc=TWO_PROTEIN_HGNC)
    args, decisions, rows = prepare(c.config, c.run_dir)
    if mode == "partial":
        rows.pop()
    elif mode == "exclude":
        rows[0].update(decision="exclude", reason_codes="other")
    elif mode == "both":
        rows[1].update(decision="include", reason_codes="")
    write_table(decisions, rows, FIELDS)
    assert main(args) == (3 if mode == "partial" else 0)
    review = c.run_dir / "pairs_review"
    table = review / "reviewed_pairs.tsv"
    pair = read_table(table)[0]
    frozen = freeze(tmp_path, spec(accession=pair["target_uniprot"], extra_chains=(("B", "B"),)))
    path = tmp_path / "requests.tsv"
    request = dict(
        pair_id=pair["pair_id"],
        reviewed_pairs_sha256=sha256_file(table),
        pdb_id=PDB_ID,
        chain="A",
        site_residues="104:GLU;109A:LEU;111",
    )
    write_table(path, [] if mode == "exclude" else [request], COLUMNS)
    return (
        [
            "receptors",
            "check",
            "--config",
            str(c.config),
            "--review",
            str(review),
            "--acquisition",
            str(frozen),
            "--requests",
            str(path),
        ],
        review,
        path,
        request,
    )


@pytest.fixture
def check(tmp_path):
    return setup_check(tmp_path)


def test_check_chain_manifest_and_determinism(check, tmp_path):
    args, review, path, request = check
    second = dict(request, chain="B", site_residues="")
    write_table(path, [second, request], COLUMNS)
    assert main(args) == 0
    out = review.parent / "receptors"
    audit = read(out / "receptors_audit.json")
    manifest = read(out / "run_manifest.json")
    records = out / "receptor_records.jsonl"
    mapping = out / "residue_map.tsv"
    data = [json.loads(line) for line in records.read_text(encoding="utf8").splitlines()]
    assert [r["chain"]["auth_asym_id"] for r in data] == ["A", "B"]
    assert [r["checks"]["site"] for r in data] == ["attention", "not_declared"]
    assert all(r["eligibility_status"] == "needs_review" for r in data)
    assert all(r["pair_id"] == request["pair_id"] for r in data)
    rows = read_table(mapping)
    assert list(rows[0]) == list(RESIDUE_MAP_COLUMNS)
    assert {r["receptor_id"] for r in rows} == {r["receptor_id"] for r in data}
    assert audit["summary"]["residue_map_rows"] == len(rows) == 40
    assert audit["review_summary"]["statuses"]["excluded"] == 1
    assert audit["receptor_records_sha256"] == sha256_file(records)
    assert audit["residue_map_sha256"] == sha256_file(mapping)
    assert audit["requests_sha256"] == sha256_file(path)
    assert audit["reviewed_pairs_sha256"] == request["reviewed_pairs_sha256"]
    assert audit["acquisition_record_sha256"] == data[0]["acquisition"]["record_sha256"]
    assert manifest["command"] == "receptors check"
    assert manifest["inputs"] == audit["inputs"]
    assert manifest["parents"] == audit["parents"]
    assert manifest["parents"][0]["audit_sha256"] == sha256_file(review / "pairs_review_audit.json")
    inputs = {Path(i["path"]) for i in manifest["inputs"]}
    assert {
        path,
        review / "reviewed_pairs.tsv",
        review / "run_manifest.json",
        review / "pairs_review_audit.json",
        review.parent / "decisions.tsv",
        review.parent / "pairs" / "candidate_pairs.tsv",
    } <= inputs
    assert {p for p in (tmp_path / "acquisition").rglob("*") if p.is_file()} <= inputs
    for schema, good, bad in [
        ("receptors_audit", audit, dict(audit, residue_map_sha256="bad")),
        ("receptor_request_row", request, dict(request, site_residues="A:104")),
    ]:
        validator = Draft202012Validator(load_schema(schema))
        validator.validate(good)
        assert not validator.is_valid(bad)
    assert main(args) == 2
    verify = ["manifest", "--run-dir", str(out), "--check-inputs"]
    assert main(verify) == 0
    write_table(path, [request, second], COLUMNS)
    assert main(verify) == 3
    other = tmp_path / "second"
    assert main([*args, "--out", str(other)]) == 0
    for f in [records, mapping]:
        assert f.read_bytes() == (other / f.name).read_bytes()


@pytest.mark.parametrize(
    "case",
    [
        "excluded",
        "unknown",
        "hash",
        "duplicate",
        "bad_site",
        "duplicate_site",
        "chain",
        "pdb",
        "empty",
        "header",
    ],
)
def test_invalid_request_fails_without_output(check, case, capsys):
    args, review, path, request = check
    changes = {
        "excluded": dict(pair_id=read_table(review / "reviewed_pairs.tsv")[1]["pair_id"]),
        "unknown": dict(pair_id="PAIR-ffffffffffff"),
        "hash": dict(reviewed_pairs_sha256="0" * 64),
        "bad_site": dict(site_residues="104;bad"),
        "duplicate_site": dict(site_residues="109A;109a"),
        "chain": dict(chain="Z"),
        "pdb": dict(pdb_id="9ABC"),
    }
    request.update(changes.get(case, {}))
    rows = [request]
    if case == "duplicate":
        rows.append(dict(request, pdb_id=PDB_ID.lower()))
    write_table(
        path,
        [] if case == "empty" else rows,
        COLUMNS + ["target_uniprot"] if case == "header" else COLUMNS,
    )
    assert main(args) == 2
    assert not (review.parent / "receptors").exists()
    if case in changes and case not in {"chain", "pdb"}:
        assert "requests.tsv row 1" in capsys.readouterr().err


@pytest.mark.parametrize(
    "case",
    [
        "table",
        "rehash",
        "decisions",
        "nomination",
        "audit",
        "manifest",
        "parent",
        "summary",
        "files",
        "record",
        "inputs",
    ],
)
def test_review_and_acquisition_tampering(check, tmp_path, case, capsys):
    args, review, path, request = check
    table = review / "reviewed_pairs.tsv"
    audit_path = review / "pairs_review_audit.json"
    manifest_path = review / "run_manifest.json"
    audit = read(audit_path)
    manifest = read(manifest_path)
    frozen = tmp_path / "acquisition"
    record = frozen / "acquisition_record.json"
    if case == "rehash":
        rows = read_table(table)
        rows[0]["reviewer"] = "forged"
        write_table(table, rows, PAIR_COLUMNS)
        request["reviewed_pairs_sha256"] = audit["reviewed_pairs_sha256"] = sha256_file(table)
        write_table(path, [request], COLUMNS)
    elif case == "audit":
        audit["decisions_sha256"] = "0" * 64
    elif case == "manifest":
        manifest["command"] = "pairs nominate"
    elif case == "parent":
        audit["parents"][0]["audit_sha256"] = manifest["parents"][0]["audit_sha256"] = "0" * 64
    elif case == "summary":
        audit["summary"]["recorded"] = 77
    elif case == "inputs":
        audit["inputs"].pop()
        manifest["inputs"].pop()
    else:
        target = {
            "files": frozen / read(record)["requests"][0]["frozen_file"],
            "record": record,
            "table": table,
            "decisions": review.parent / "decisions.tsv",
            "nomination": review.parent / "pairs" / "candidate_pairs.tsv",
        }[case]
        target.write_bytes(b"{}" if case == "record" else target.read_bytes() + b"\n")
    write_json(audit_path, audit)
    write_json(manifest_path, manifest)
    assert main(args) == 2
    if case == "rehash":
        assert "differs from verified review" in capsys.readouterr().err
    assert not (review.parent / "receptors").exists()


def test_partial_review_requires_override(tmp_path):
    args, review, _, _ = setup_check(tmp_path, "partial")
    assert main(args) == 2
    assert main([*args, "--allow-partial"]) == 3
    audit = read(review.parent / "receptors" / "receptors_audit.json")
    assert audit["stage_status"] == "partial_override"
    assert audit["parents"][0]["status_override"] is True
    assert audit["summary"]["pairs"] == 1


@pytest.mark.parametrize("mode", ["exclude", "both"])
def test_review_coverage_is_explicit(tmp_path, mode):
    args, review, _, _ = setup_check(tmp_path, mode)
    assert main(args) == 0
    out = review.parent / "receptors"
    audit = read(out / "receptors_audit.json")
    if mode == "exclude":
        assert (out / "receptor_records.jsonl").read_bytes() == b""
        assert read_table(out / "residue_map.tsv") == []
        assert audit["summary"]["receptors"] == 0
    else:
        assert audit["unrequested_included_pairs"] == [
            read_table(review / "reviewed_pairs.tsv")[1]["pair_id"]
        ]


def test_changed_input_during_check_discards_staged_files(check, monkeypatch, capsys):
    args, review, path, _ = check
    original = receptors.build_manifest

    def changed(**kwargs):
        path.write_bytes(path.read_bytes() + b"\n")
        return original(**kwargs)

    monkeypatch.setattr(receptors, "build_manifest", changed)
    assert main(args) == 2
    assert "inputs changed" in capsys.readouterr().err
    assert not (review.parent / "receptors").exists()
    assert not list(review.parent.glob(".receptors.tmp-*"))


def test_output_cannot_pollute_frozen_acquisition(check, tmp_path):
    args, _, _, _ = check
    out = tmp_path / "acquisition" / "results"
    assert main([*args, "--out", str(out)]) == 2
    assert not out.exists()
    assert main(["acquire", "--verify", str(out.parent)]) == 0


def test_override_does_not_admit_pending_pair(tmp_path):
    args, review, path, request = setup_check(tmp_path, "partial")
    request["pair_id"] = read_table(review / "reviewed_pairs.tsv")[1]["pair_id"]
    write_table(path, [request], COLUMNS)
    assert main([*args, "--allow-partial"]) == 2
    assert not (review.parent / "receptors").exists()
