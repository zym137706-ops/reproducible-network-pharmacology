"""Offline pair review using synthetic STP exports and researcher decisions."""

import json
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from pairs_support import PTGS2_TWO_RECORDS, TWO_PROTEIN_HGNC, build, export, target
from selection_ingest_support import ALL_FOUR, downstream, ingest, make

from rnp.cli import main
from rnp.config import load_schema
from rnp.io.tables import read_table, write_table
from rnp.pairs import PAIR_COLUMNS
from rnp.provenance import sha256_file

FIELDS = [
    "pair_id",
    "candidate_pairs_sha256",
    "decision",
    "reason_codes",
    "rules_version",
    "reviewer",
    "disease_evidence_refs",
]


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def prepare(config, run, *, partial=False):
    pairs = run / "pairs"
    extra = ["--allow-partial"] if partial else []
    assert main(
        [
            "pairs",
            "nominate",
            "--config",
            str(config),
            "--intersect",
            str(run / "intersect"),
            *extra,
        ]
    ) == (3 if partial else 0)
    table = pairs / "candidate_pairs.tsv"
    decisions = [
        dict(
            pair_id=r["pair_id"],
            candidate_pairs_sha256=sha256_file(table),
            decision="include" if i == 0 else "exclude",
            reason_codes="b;a" if i else "",
            rules_version="v1",
            reviewer="synthetic",
            disease_evidence_refs="fixture",
        )
        for i, r in enumerate(read_table(table))
    ]
    path = run / "decisions.tsv"
    write_table(path, decisions, FIELDS)
    return (
        [
            "pairs",
            "review",
            "--config",
            str(config),
            "--pairs",
            str(pairs),
            "--decisions",
            str(path),
        ],
        path,
        decisions,
    )


@pytest.fixture
def review(tmp_path):
    c = build(tmp_path, {"c1.csv": export(*PTGS2_TWO_RECORDS)}, hgnc=TWO_PROTEIN_HGNC)
    return prepare(c.config, c.run_dir)


def test_review_chain_and_determinism(review, tmp_path):
    args, path, decisions = review
    table = path.parent / "pairs/candidate_pairs.tsv"
    original = table.read_bytes()
    assert main(args) == 0
    out = path.parent / "pairs_review"
    result = out / "reviewed_pairs.tsv"
    rows = read_table(result)
    assert [r["eligibility_status"] for r in rows] == ["included", "excluded"]
    assert rows[1]["reason_codes"] == "a;b"
    assert all(r["issue_codes"] == "multiple_protein_records" for r in rows)
    assert all(r["decision_ref"].startswith("PDEC-") for r in rows)
    assert len({r["decision_ref"] for r in rows}) == 2
    assert table.read_bytes() == original
    audit = read(out / "pairs_review_audit.json")
    manifest = read(out / "run_manifest.json")
    assert manifest["command"] == "pairs review"
    assert manifest["parents"] == audit["parents"]
    assert manifest["inputs"] == audit["inputs"]
    assert audit["parents"][0]["audit_sha256"] == sha256_file(table.parent / "pairs_audit.json")
    assert audit["reviewed_pairs_sha256"] == sha256_file(result)
    assert audit["decisions_sha256"] == sha256_file(path)
    assert audit["candidate_pairs_sha256"] == sha256_file(table)
    assert audit["summary"]["recorded"] == 2
    for schema, good, bad in [
        ("pair_review_input_row", decisions[0], dict(decisions[0], reviewer="")),
        ("pairs_review_audit", audit, dict(audit, reviewed_pairs_sha256="bad")),
    ]:
        validator = Draft202012Validator(load_schema(schema))
        validator.validate(good)
        assert not validator.is_valid(bad)
    assert main(args) == 2
    verify = ["manifest", "--run-dir", str(out), "--check-inputs"]
    assert main(verify) == 0
    write_table(path, decisions[::-1], FIELDS)
    assert main(verify) == 3
    assert main([*args, "--out", str(tmp_path / "again")]) == 0
    assert (tmp_path / "again/reviewed_pairs.tsv").read_bytes() == result.read_bytes()
    decisions[0]["reviewer"] = "different"
    write_table(path, decisions, FIELDS)
    assert main([*args, "--out", str(tmp_path / "changed")]) == 0
    new = read_table(tmp_path / "changed/reviewed_pairs.tsv")
    assert new[0]["decision_ref"] != rows[0]["decision_ref"]
    assert new[1] == rows[1]


def test_missing_and_explicit_hold_are_distinct(review):
    args, path, decisions = review
    write_table(path, [dict(decisions[0], decision="needs_review", reason_codes="pending")], FIELDS)
    assert main(args) == 3
    out = path.parent / "pairs_review"
    first, second = read_table(out / "reviewed_pairs.tsv")
    assert first["eligibility_status"] == second["eligibility_status"] == "needs_review"
    assert first["decision_ref"] and not second["decision_ref"]
    assert second["decision_source"] == "not_recorded"
    assert read(out / "run_manifest.json")["stage_status"] == "partial"


@pytest.mark.parametrize(
    "change",
    [
        {"pair_id": "PAIR-000000000000"},
        {"candidate_pairs_sha256": "0" * 64},
        {"reviewer": ""},
        {"rules_version": ""},
        {"decision": "exclude", "reason_codes": ""},
        {"decision": "needs_review", "reason_codes": ""},
        {"decision": "bad"},
        {"reason_codes": "x,y"},
        None,
    ],
)
def test_bad_decision_names_file_and_row(review, change, capsys):
    args, path, decisions = review
    if change is None:
        decisions.append(dict(decisions[0], decision="exclude", reason_codes="duplicate"))
    else:
        decisions[0].update(change)
    write_table(path, decisions, FIELDS)
    assert main([*args, "--allow-partial"]) == 2
    err = capsys.readouterr().err
    assert path.name in err and "row" in err
    assert not (path.parent / "pairs_review").exists()


@pytest.mark.parametrize(
    "file",
    [
        "pairs/candidate_pairs.tsv",
        "intersect/edges.tsv",
        "targets.tsv",
        "pairs/run_manifest.json",
        "pairs/pairs_audit.json",
    ],
)
def test_drift_cannot_be_overridden(review, file):
    args, path, _ = review
    changed = path.parent / file
    if file.endswith(".json"):
        data = read(changed)
        data["inputs"] = data["inputs"][1:]
        changed.write_text(json.dumps(data), encoding="utf-8")
    else:
        changed.write_bytes(changed.read_bytes() + b"\n")
    assert main([*args, "--allow-partial"]) == 2
    assert not (path.parent / "pairs_review").exists()


@pytest.mark.parametrize(
    "case", ["run_id", "args_config", "config_path", "missing_args_config"]
)
def test_nomination_manifest_binding_drift_is_rejected(review, case, capsys):
    args, path, _ = review
    manifest_path = path.parent / "pairs/run_manifest.json"
    manifest = read(manifest_path)
    if case == "run_id":
        manifest["run_id"] = "different-run"
    elif case == "args_config":
        manifest["args"]["config"] = "different-config.yaml"
    elif case == "config_path":
        manifest["config"]["path"] = "different-config.yaml"
    else:
        manifest["args"].pop("config")
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    assert main(args) == 2
    assert "nomination manifest" in capsys.readouterr().err
    assert not (path.parent / "pairs_review").exists()


def test_rehashed_candidate_must_still_match_nomination(review):
    args, path, decisions = review
    root = path.parent / "pairs"
    table = root / "candidate_pairs.tsv"
    rows = read_table(table)
    rows[0]["disease_intersection"] = "non_member"
    write_table(table, rows, PAIR_COLUMNS)
    audit = read(root / "pairs_audit.json")
    audit["candidate_pairs_sha256"] = sha256_file(table)
    (root / "pairs_audit.json").write_text(json.dumps(audit), encoding="utf-8")
    write_table(
        path, [dict(r, candidate_pairs_sha256=sha256_file(table)) for r in decisions], FIELDS
    )
    assert main(args) == 2


def test_partial_override_propagates(tmp_path):
    case = make(tmp_path, ALL_FOUR)
    root = Path(ingest(case)["run_dir"])
    downstream(case, root, allow_partial=True)
    args, path, _ = prepare(case.config, root, partial=True)
    assert main(args) == 2
    assert main([*args, "--allow-partial"]) == 3
    audit = read(path.parent / "pairs_review/pairs_review_audit.json")
    assert audit["stage_status"] == "partial_override"
    assert audit["parents"][0]["status_override"]


@pytest.mark.parametrize(
    ("symbol", "protein", "issue"),
    [
        ("EGFR", "P00533", "gene_unmapped"),
        ("ESR1", "P05231", "gene_mapping_conflict"),
        ("CA2", "P00918", "submission_not_verified"),
    ],
)
def test_cannot_include_unresolved_identity(tmp_path, symbol, protein, issue, capsys):
    case = build(
        tmp_path,
        {"c1.csv": export(target("fixture", symbol, protein, "0.5"))},
        logged=[] if issue == "submission_not_verified" else None,
    )
    args, path, decisions = prepare(case.config, case.run_dir)
    assert main(args) == 2
    assert issue in capsys.readouterr().err
    write_table(path, [dict(decisions[0], decision="exclude", reason_codes="unresolved")], FIELDS)
    assert main(args) == 0
    row = read_table(case.run_dir / "pairs_review/reviewed_pairs.tsv")[0]
    assert row["eligibility_status"] == "excluded" and issue in row["issue_codes"]


def test_input_change_during_review_discards_output(review, monkeypatch):
    from rnp.analysis import pair_review

    args, path, _ = review
    original = pair_review.build_manifest

    def drift(**kwargs):
        path.write_bytes(b"changed")
        return original(**kwargs)

    monkeypatch.setattr(pair_review, "build_manifest", drift)
    assert main(args) == 2
    assert not (path.parent / "pairs_review").exists()
    assert not list(path.parent.glob(".pairs_review.tmp-*"))


def test_wrong_header_and_missing_decision_table(review):
    args, path, _ = review
    path.write_text("pair_id\tdecision\n", encoding="utf-8")
    assert main(args) == 2
    path.unlink()
    assert main(args) == 2


def test_invalid_manifest_path_is_an_input_error(review):
    args, path, _ = review
    manifest = path.parent / "pairs/run_manifest.json"
    data = read(manifest)
    data["args"]["intersect"] = []
    manifest.write_text(json.dumps(data), encoding="utf-8")
    assert main(args) == 2
    assert not (path.parent / "pairs_review").exists()


def test_template_and_csv_are_interoperable(review):
    args, path, rows = review
    template = Path(__file__).resolve().parents[2] / "examples/quickstart/pair_decisions.tsv"
    assert template.read_text(encoding="utf-8").splitlines() == ["\t".join(FIELDS)]
    rows[0]["disease_evidence_refs"] = "fixture, figure 1"
    write_table(path, rows, FIELDS[::-1], delimiter=",")
    assert main(args) == 0
    reviewed = read_table(path.parent / "pairs_review/reviewed_pairs.tsv")
    assert reviewed[0]["disease_evidence_refs"] == "fixture, figure 1"


@pytest.mark.parametrize("empty", [True, False])
def test_empty_or_no_structure(tmp_path, empty):
    body = (
        export(target("Complex", "N/A", "P06756&O00570", "0.51"))
        if empty
        else export(*PTGS2_TWO_RECORDS)
    )
    case = build(tmp_path, {"c1.csv": body}, structures=False, hgnc=TWO_PROTEIN_HGNC)
    args, path, _ = prepare(case.config, case.run_dir)
    if not empty:
        assert main(args) == 2
    write_table(path, [], FIELDS)
    assert main(args) == 0
    rows = read_table(case.run_dir / "pairs_review/reviewed_pairs.tsv")
    assert len(rows) == (0 if empty else 2)
    assert all(r["eligibility_status"] == "not_applicable" for r in rows)
