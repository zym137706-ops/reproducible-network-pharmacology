"""End-to-end synthetic G10 case script with editable forms and drift verification."""

import json
import runpy
from pathlib import Path

import pytest
import test_receptor_review

from rnp.cli import main as rnp_main
from rnp.io.tables import read_table, write_table
from rnp.provenance import sha256_file

BINDING_FIELDS = (
    "pair_id",
    "receptor_id",
    "receptor_records_sha256",
    "residue_map_sha256",
)


def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _completed_case(tmp_path, monkeypatch):
    original_args, original_receptors, original_decisions, original_row = (
        test_receptor_review.prepare(tmp_path, monkeypatch)
    )
    original_config = Path(original_args[original_args.index("--config") + 1])
    original_intersect = original_receptors.parent / "intersect"
    original_pair_table = original_receptors.parent / "decisions.tsv"
    original_requests = tmp_path / "requests.tsv"
    original_evidence = original_decisions.parent / original_row["evidence_file"]
    frozen = tmp_path / "acquisition"
    root = tmp_path / "case"

    assert (
        rnp_main(
            [
                "pairs",
                "nominate",
                "--config",
                str(original_config),
                "--intersect",
                str(original_intersect),
                "--out",
                str(root / "pairs"),
            ]
        )
        == 0
    )

    script_main = runpy.run_path("scripts/g10_case.py")["main"]

    def action(name):
        return script_main([name, str(root), str(frozen), "--config", str(original_config)])

    assert action("prepare") == 0
    pair_form = root / "forms" / "pair_decisions.tsv"
    candidates = root / "pairs" / "candidate_pairs.tsv"
    assert [r["pair_id"] for r in read_table(pair_form)] == [
        r["pair_id"] for r in read_table(candidates)
    ]
    for row in read_table(pair_form):
        assert row["candidate_pairs_sha256"] == sha256_file(candidates)
        assert not any(row[k] for k in ("decision", "reviewer", "rules_version"))
    with pytest.raises(SystemExit) as error:
        action("review-pairs")
    assert error.value.code == 2
    assert not (root / "pairs_review").exists()
    pair_form.write_bytes(original_pair_table.read_bytes())
    with pytest.raises(SystemExit, match="Refusing to overwrite"):
        action("prepare")
    assert pair_form.read_bytes() == original_pair_table.read_bytes()

    assert action("review-pairs") == 0
    request_form = root / "forms" / "receptor_requests.tsv"
    (request,) = read_table(request_form)
    assert request["reviewed_pairs_sha256"] == sha256_file(root / "pairs_review/reviewed_pairs.tsv")
    assert not any(request[k] for k in ("chain", "pdb_id", "site_residues"))
    request_form.write_bytes(original_requests.read_bytes())

    assert action("check") == 0
    decision_form = root / "forms" / "receptor_decisions.tsv"
    (decision,) = read_table(decision_form)
    assert {k for k, v in decision.items() if v} == set(BINDING_FIELDS)
    evidence_name = f"{original_row['pair_id']}_{original_row['receptor_id']}.json"
    evidence_form = root / "forms" / "evidence" / evidence_name
    assert evidence_form.is_file()
    assert [path.name for path in (root / "forms" / "evidence").glob("*.json")] == [evidence_name]
    draft_evidence = _read_json(evidence_form)
    assert {k for k, v in draft_evidence.items() if v} == set(BINDING_FIELDS)
    assert {field: draft_evidence[field] for field in BINDING_FIELDS} == {
        field: original_row[field] for field in BINDING_FIELDS
    }

    evidence_form.write_bytes(original_evidence.read_bytes())
    write_table(
        decision_form,
        [
            dict(
                original_row,
                evidence_file=f"evidence/{evidence_name}",
            )
        ],
        test_receptor_review.FIELDS,
    )

    assert action("review-receptors") == 0
    assert action("verify") == 0
    return root, frozen, original_config, script_main


def test_g10_case_runs_to_a_verified_inclusion(tmp_path, monkeypatch):
    root, _, _, _ = _completed_case(tmp_path, monkeypatch)
    reviewed = _read_json(root / "receptors_review" / "reviewed_receptors.jsonl")
    assert reviewed["eligibility_status"] == "included"
    assert reviewed["decision_ref"].startswith("RDEC-")
    audit = _read_json(root / "receptors_review" / "receptors_review_audit.json")
    assert audit["summary"]["statuses"]["included"] == 1


def test_g10_case_verify_detects_final_output_drift(tmp_path, monkeypatch):
    root, frozen, original_config, script_main = _completed_case(tmp_path, monkeypatch)
    reviewed = root / "receptors_review" / "reviewed_receptors.jsonl"
    reviewed.write_bytes(reviewed.read_bytes() + b"\n")
    with pytest.raises(SystemExit):
        script_main(
            [
                "verify",
                str(root),
                str(frozen),
                "--config",
                str(original_config),
            ]
        )
