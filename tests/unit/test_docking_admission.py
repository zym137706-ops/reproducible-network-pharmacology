"""Synthetic G10 admission tests for M3.1; no docking preparation or G11 values."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest
import receptor_support as support
from test_receptor_review import FIELDS, prepare

from rnp.cli import main
from rnp.config import load_config
from rnp.docking import admission as admission_module
from rnp.docking.admission import G10Admission, inspect_g10
from rnp.errors import InputError
from rnp.io.tables import write_table
from rnp.provenance import sha256_file, write_json
from rnp.structures.tables import read_rows


def _read(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf8"))


def _decisions_path(args: list[str]) -> Path:
    return Path(args[args.index("--decisions") + 1])


def _completed_review(tmp_path, monkeypatch, *, multi=False):
    args, check_dir, _, row = prepare(tmp_path, monkeypatch, multi=multi)
    if multi:
        records = _reviewed_records(check_dir / "receptor_records.jsonl")
        other_receptor = next(
            record["receptor_id"]
            for record in records
            if record["receptor_id"] != row["receptor_id"]
        )
        other = dict(
            row,
            receptor_id=other_receptor,
            decision="exclude",
            reason_codes="missing_atoms",
            control_label_asym_id="",
            control_role="other",
            evidence_file="",
            evidence_sha256="",
        )
        write_table(_decisions_path(args), [other, row], FIELDS)
    assert main(args) == 0
    decisions = _decisions_path(args)
    config = load_config(args[args.index("--config") + 1])
    out = check_dir.parent / "receptors_review"
    return args, check_dir, out, config, decisions, row


def _refresh_inputs(manifest: dict, *, base: Path | None = None) -> None:
    for record in manifest["inputs"]:
        path = Path(record["path"])
        if not path.is_absolute() and base is not None:
            path = base / path
        record["sha256"] = sha256_file(path)
        record["bytes"] = path.stat().st_size


def _sync_g10_inputs(out: Path) -> None:
    audit_path = out / "receptors_review_audit.json"
    manifest_path = out / "run_manifest.json"
    audit = _read(audit_path)
    manifest = _read(manifest_path)
    _refresh_inputs(manifest)
    audit["inputs"] = manifest["inputs"]
    write_json(manifest_path, manifest)
    write_json(audit_path, audit)


def _assert_one_admitted_and_one_rejected(config, out: Path, row: dict) -> None:
    result = inspect_g10(config, out)
    assert len(result.admitted) == 1
    assert len(result.rejected) == 1
    assert result.admitted[0]["pair_id"] == row["pair_id"]
    assert result.admitted[0]["receptor_id"] == row["receptor_id"]


def _reviewed_records(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf8").splitlines()]


def test_complete_review_lists_combinations_and_exposes_read_only_copies(tmp_path, monkeypatch):
    args, _, out, config, _, row = _completed_review(tmp_path, monkeypatch, multi=True)
    result = inspect_g10(config, out)

    assert isinstance(result, G10Admission)
    assert result.status == result["status"] == "complete"
    assert len(result.admitted) == 1
    assert len(result.rejected) == 1
    assert result.admitted[0]["pair_id"] == row["pair_id"]
    assert result.admitted[0]["receptor_id"] == row["receptor_id"]
    assert result.admitted[0]["eligibility_status"] == "included"
    assert result.admitted[0]["decision_ref"].startswith("RDEC-")
    assert result.admitted[0]["assembly_id"] == "1"
    assert result.admitted[0]["pocket_id"] == "9ZZZ-GLU104"
    assert result.admitted[0]["site_evidence_type"] == "native_ligand"
    assert result.admitted[0]["control_comp_id"] == "LIG"
    assert result.admitted[0]["control_label_asym_id"] == "L"
    assert result.admitted[0]["site_residues"]

    rejected = result.rejected[0]
    assert rejected["eligibility_status"] == "excluded"
    assert "missing_atoms" in rejected["reasons"]

    selected = result.require_included(row["pair_id"], row["receptor_id"])
    assert selected == result.admitted[0]

    # Public lists and rows are defensive copies and cannot create an admission.
    public = result.admitted
    public[0]["eligibility_status"] = "excluded"
    public[0]["decision_ref"] = "RDEC-000000000000"
    public.clear()
    forged = dict(rejected, eligibility_status="included", decision_ref="RDEC-000000000000")
    result.admitted.append(forged)
    result["admitted"][0]["decision_ref"] = "RDEC-ffffffffffff"

    with pytest.raises(InputError, match="not included"):
        result.require_included(rejected["pair_id"], rejected["receptor_id"])
    with pytest.raises(InputError, match="unknown"):
        result.require_included(row["pair_id"], "REC-ffffffffffff")
    with pytest.raises(InputError, match="unknown"):
        result.require_included("PAIR-ffffffffffff", row["receptor_id"])

    stable = result.require_included(row["pair_id"], row["receptor_id"])
    assert stable["eligibility_status"] == "included"
    assert stable["decision_ref"].startswith("RDEC-")
    assert stable["decision_ref"] != "RDEC-000000000000"

    with pytest.raises(AttributeError):
        result.status = "partial"  # type: ignore[misc]
    with pytest.raises(TypeError):
        G10Admission(status="complete", _admitted=(), _rejected=(), _seal=object())
    assert not hasattr(admission_module, "require_included")


def test_partial_review_is_rejected_by_default_and_only_listed_when_explicit(
    tmp_path, monkeypatch
):
    args, check_dir, out, config, decisions, row = _completed_review(tmp_path, monkeypatch)
    # Re-run into a separate directory with no decisions, producing a legitimate partial review.
    partial = tmp_path / "partial_review"
    write_table(decisions, [], FIELDS)
    assert main([*args, "--out", str(partial)]) == 3
    assert not (out / "reviewed_receptors.jsonl").samefile(partial / "reviewed_receptors.jsonl")

    with pytest.raises(InputError, match="partial") as caught:
        inspect_g10(config, partial)
    assert any("allow_partial=True" in detail for detail in caught.value.details)

    result = inspect_g10(config, partial, allow_partial=True)
    assert result.status == result["status"] == "partial"
    assert result.admitted == []
    assert result.rejected[0]["pair_id"] == row["pair_id"]
    assert result.rejected[0]["eligibility_status"] == "needs_review"
    assert "no_decision_recorded" in result.rejected[0]["reasons"]
    with pytest.raises(InputError, match="needs_review"):
        result.require_included(row["pair_id"], row["receptor_id"])
    assert check_dir


def test_not_applicable_combination_is_listed_with_its_reason(tmp_path, monkeypatch):
    original = support.uniprot_text
    monkeypatch.setattr(
        support,
        "uniprot_text",
        lambda spec: original(replace(spec, taxon_id=10090)),
    )
    args, check_dir, _, row = prepare(tmp_path, monkeypatch)
    decisions = _decisions_path(args)
    write_table(decisions, [], FIELDS)
    assert main(args) == 0
    out = check_dir.parent / "receptors_review"
    result = inspect_g10(load_config(args[args.index("--config") + 1]), out)

    assert result.status == "complete"
    assert result.admitted == []
    assert result.rejected[0]["eligibility_status"] == "not_applicable"
    assert "species_mismatch" in result.rejected[0]["reasons"]
    with pytest.raises(InputError, match="not included"):
        result.require_included(row["pair_id"], row["receptor_id"])


def test_partial_override_remains_forbidden_even_when_allow_partial_is_true(
    tmp_path, monkeypatch
):
    args, check_dir, _, _ = prepare(tmp_path, monkeypatch, mode="partial")
    assert main(args) == 2
    assert main([*args, "--allow-partial"]) == 3
    out = check_dir.parent / "receptors_review"
    config = load_config(args[args.index("--config") + 1])
    with pytest.raises(InputError) as caught:
        inspect_g10(config, out, allow_partial=True)
    assert "partial_override" in str(caught.value)
    assert "not 'complete'" in str(caught.value) or "partial_override" in caught.value.message


def test_config_path_is_bound_not_only_its_hash(tmp_path, monkeypatch):
    _, _, out, config, _, _ = _completed_review(tmp_path, monkeypatch)
    copied = tmp_path / "copied-config.yaml"
    copied.write_bytes(config.path.read_bytes())
    assert sha256_file(copied) == config.sha256
    with pytest.raises(InputError, match="config path"):
        inspect_g10(copied, out)


@pytest.mark.parametrize("target", ["audit", "manifest"])
def test_empty_parent_list_is_rejected_without_indexing(tmp_path, monkeypatch, target):
    _, _, out, config, _, _ = _completed_review(tmp_path, monkeypatch)
    audit_path = out / "receptors_review_audit.json"
    manifest_path = out / "run_manifest.json"
    audit = _read(audit_path)
    manifest = _read(manifest_path)
    if target == "audit":
        audit["parents"] = []
        write_json(audit_path, audit)
    else:
        manifest["parents"] = []
        write_json(manifest_path, manifest)
    with pytest.raises(InputError) as caught:
        inspect_g10(config, out)
    text = " ".join([str(caught.value), *caught.value.details]).lower()
    assert "parent" in text


@pytest.mark.parametrize(
    "case",
    [
        "command",
        "run_id",
        "stage_status",
        "output_path",
        "input_hash",
        "input_bytes",
        "drop_input",
        "config_path",
        "config_sha256",
        "audit_summary",
        "audit_decision",
        "reviewed_hash",
        "parent_audit_hash",
        "extra_input",
    ],
)
def test_tampered_review_manifest_or_audit_is_rejected(tmp_path, monkeypatch, case):
    _, _, out, config, _, _ = _completed_review(tmp_path, monkeypatch, multi=True)
    audit_path = out / "receptors_review_audit.json"
    manifest_path = out / "run_manifest.json"
    audit = _read(audit_path)
    manifest = _read(manifest_path)
    write_manifest = False
    write_audit = False

    if case == "command":
        manifest["command"] = "receptors check"
        write_manifest = True
    elif case == "run_id":
        manifest["run_id"] = "forged-review"
        write_manifest = True
    elif case == "stage_status":
        manifest["stage_status"] = "failed"
        write_manifest = True
    elif case == "output_path":
        manifest["args"]["out"] = str(tmp_path / "somewhere-else")
        write_manifest = True
    elif case == "input_hash":
        manifest["inputs"][0]["sha256"] = "0" * 64
        write_manifest = True
    elif case == "input_bytes":
        manifest["inputs"][0]["bytes"] += 1
        write_manifest = True
    elif case == "drop_input":
        manifest["inputs"].pop()
        write_manifest = True
    elif case == "config_path":
        fake = str(tmp_path / "other.yaml")
        manifest["config"]["path"] = audit["config"]["path"] = fake
        manifest["args"]["config"] = fake
        write_manifest = write_audit = True
    elif case == "config_sha256":
        manifest["config"]["sha256"] = audit["config"]["sha256"] = "0" * 64
        write_manifest = write_audit = True
    elif case == "audit_summary":
        audit["summary"]["receptors"] += 1
        write_audit = True
    elif case == "audit_decision":
        audit["decisions"][0]["decision_ref"] = "RDEC-000000000000"
        write_audit = True
    elif case == "reviewed_hash":
        audit["reviewed_receptors_sha256"] = "0" * 64
        write_audit = True
    elif case == "parent_audit_hash":
        manifest["parents"][0]["audit_sha256"] = "0" * 64
        audit["parents"][0]["audit_sha256"] = "0" * 64
        write_manifest = write_audit = True
    else:
        extra = tmp_path / "extra-input.txt"
        extra.write_text("extra", encoding="utf8")
        record = {
            "path": str(extra.resolve()),
            "sha256": sha256_file(extra),
            "bytes": extra.stat().st_size,
        }
        manifest["inputs"].append(record)
        audit["inputs"].append(dict(record))
        write_manifest = write_audit = True

    if write_manifest:
        write_json(manifest_path, manifest)
    if write_audit:
        write_json(audit_path, audit)
    with pytest.raises(InputError):
        inspect_g10(config, out)


def test_upstream_check_output_tamper_is_rejected_by_manifest_hash(tmp_path, monkeypatch):
    _, check_dir, out, config, _, _ = _completed_review(tmp_path, monkeypatch)
    records = check_dir / "receptor_records.jsonl"
    records.write_bytes(records.read_bytes() + b"\n")
    with pytest.raises(InputError, match="SHA-256"):
        inspect_g10(config, out)


def test_rehashed_upstream_check_output_is_still_rejected_by_replay(tmp_path, monkeypatch):
    _, check_dir, out, config, _, _ = _completed_review(tmp_path, monkeypatch)
    records = check_dir / "receptor_records.jsonl"
    records.write_bytes(records.read_bytes() + b"\n")
    new_hash = sha256_file(records)

    check_audit_path = check_dir / "receptors_audit.json"
    check_audit = _read(check_audit_path)
    check_audit["receptor_records_sha256"] = new_hash
    write_json(check_audit_path, check_audit)

    audit_path = out / "receptors_review_audit.json"
    manifest_path = out / "run_manifest.json"
    audit = _read(audit_path)
    manifest = _read(manifest_path)
    audit["receptor_records_sha256"] = new_hash
    check_audit_hash = sha256_file(check_audit_path)
    audit["parents"][0]["audit_sha256"] = check_audit_hash
    manifest["parents"][0]["audit_sha256"] = check_audit_hash
    _refresh_inputs(manifest)
    audit["inputs"] = manifest["inputs"]
    write_json(manifest_path, manifest)
    write_json(audit_path, audit)

    with pytest.raises(InputError) as caught:
        inspect_g10(config, out)
    assert "receptor_records.jsonl differs from replay" in str(caught.value)


def test_rehashed_forged_review_output_is_rejected_by_replay(tmp_path, monkeypatch):
    _, _, out, config, _, _ = _completed_review(tmp_path, monkeypatch, multi=True)
    reviewed = out / "reviewed_receptors.jsonl"
    records = _reviewed_records(reviewed)
    rejected = next(r for r in records if r["eligibility_status"] == "excluded")
    rejected["eligibility_status"] = "included"
    reviewed.write_text(
        "".join(json.dumps(record, ensure_ascii=False) + "\n" for record in records),
        encoding="utf8",
    )

    audit_path = out / "receptors_review_audit.json"
    audit = _read(audit_path)
    audit["reviewed_receptors_sha256"] = sha256_file(reviewed)
    write_json(audit_path, audit)

    with pytest.raises(InputError, match="differs from replay"):
        inspect_g10(config, out)


def test_rehashed_evidence_change_is_rejected_by_decision_replay(tmp_path, monkeypatch):
    _, _, out, config, decisions, _ = _completed_review(tmp_path, monkeypatch)
    header, rows = read_rows(decisions)
    row = rows[0]
    evidence_path = decisions.parent / row["evidence_file"]
    evidence = _read(evidence_path)
    evidence["pair_id"] = "PAIR-ffffffffffff"
    write_json(evidence_path, evidence)
    row["evidence_sha256"] = sha256_file(evidence_path)
    write_table(decisions, rows, header)

    audit_path = out / "receptors_review_audit.json"
    manifest_path = out / "run_manifest.json"
    audit = _read(audit_path)
    manifest = _read(manifest_path)
    audit["decisions_sha256"] = sha256_file(decisions)
    for item in audit["decisions"]:
        if item["input"]["pair_id"] == row["pair_id"]:
            item["input"] = row
    _refresh_inputs(manifest)
    audit["inputs"] = manifest["inputs"]
    write_json(manifest_path, manifest)
    write_json(audit_path, audit)

    with pytest.raises(InputError, match="evidence_file does not bind"):
        inspect_g10(config, out)


def test_duplicate_command_key_in_parent_manifest_is_rejected(tmp_path, monkeypatch):
    _, check_dir, out, config, _, row = _completed_review(tmp_path, monkeypatch, multi=True)
    _assert_one_admitted_and_one_rejected(config, out, row)

    manifest_path = check_dir / "run_manifest.json"
    manifest = _read(manifest_path)
    text = json.dumps(manifest, indent=2, ensure_ascii=False) + "\n"
    original = f'  "command": {json.dumps(manifest["command"])},'
    assert text.count(original) == 1
    duplicate = original + '\n  "command": "ingest stp",'
    manifest_path.write_text(text.replace(original, duplicate), encoding="utf8")
    _sync_g10_inputs(out)

    with pytest.raises(InputError) as caught:
        inspect_g10(config, out)
    rendered = " ".join([str(caught.value), *caught.value.details])
    assert "not strict JSON" in rendered
    assert "duplicate JSON key 'command'" in rendered


def test_duplicate_key_in_parent_audit_is_rejected(tmp_path, monkeypatch):
    _, check_dir, out, config, _, row = _completed_review(tmp_path, monkeypatch, multi=True)
    _assert_one_admitted_and_one_rejected(config, out, row)

    check_audit_path = check_dir / "receptors_audit.json"
    check_audit = _read(check_audit_path)
    text = json.dumps(check_audit, indent=2, ensure_ascii=False) + "\n"
    original = f'\n  "stage_status": {json.dumps(check_audit["stage_status"])},'
    assert text.count(original) == 1
    duplicate = original + '\n  "stage_status": "partial",'
    check_audit_path.write_text(text.replace(original, duplicate), encoding="utf8")

    parent_hash = sha256_file(check_audit_path)
    audit_path = out / "receptors_review_audit.json"
    manifest_path = out / "run_manifest.json"
    audit = _read(audit_path)
    manifest = _read(manifest_path)
    audit["parents"][0]["audit_sha256"] = parent_hash
    manifest["parents"][0]["audit_sha256"] = parent_hash
    _refresh_inputs(manifest)
    audit["inputs"] = manifest["inputs"]
    write_json(manifest_path, manifest)
    write_json(audit_path, audit)

    with pytest.raises(InputError) as caught:
        inspect_g10(config, out)
    rendered = " ".join([str(caught.value), *caught.value.details])
    assert "not strict JSON" in rendered
    assert "duplicate JSON key 'stage_status'" in rendered


@pytest.mark.parametrize(
    ("old", "new", "problem", "detail"),
    [
        (
            b'"exit_code": 0',
            b'"exit_code": NaN',
            "not strict JSON",
            "invalid JSON constant NaN",
        ),
        (
            b'"exit_code": 0',
            b'"exit_code": 1e400',
            "not strict JSON",
            "non-finite JSON number 1e400",
        ),
        (
            b'"receptors check"',
            b'"receptors \xffcheck"',
            "is not UTF-8",
            "is not UTF-8",
        ),
    ],
    ids=["nan", "overflow", "utf8"],
)
def test_malformed_parent_manifest_is_rejected_even_with_synced_hashes(
    tmp_path, monkeypatch, old, new, problem, detail
):
    _, check_dir, out, config, _, row = _completed_review(tmp_path, monkeypatch, multi=True)
    _assert_one_admitted_and_one_rejected(config, out, row)

    manifest_path = check_dir / "run_manifest.json"
    raw = manifest_path.read_bytes()
    assert old in raw
    manifest_path.write_bytes(raw.replace(old, new, 1))
    _sync_g10_inputs(out)

    with pytest.raises(InputError) as caught:
        inspect_g10(config, out)
    rendered = " ".join([str(caught.value), *caught.value.details])
    assert problem in rendered
    assert detail in rendered


def test_in_memory_drifted_config_data_is_rejected(tmp_path, monkeypatch):
    _, _, out, config, _, row = _completed_review(tmp_path, monkeypatch, multi=True)
    _assert_one_admitted_and_one_rejected(config, out, row)
    config.data["project"] = "drifted-in-memory"
    with pytest.raises(InputError, match="fresh read") as caught:
        inspect_g10(config, out)
    assert any("parsed data" in detail for detail in caught.value.details)


def test_drifted_config_species_is_rejected_even_if_file_hash_matches(tmp_path, monkeypatch):
    _, _, out, config, _, _ = _completed_review(tmp_path, monkeypatch)
    drifted = replace(config, data={**config.data, "species": "Mus_musculus"})
    assert drifted.sha256 == config.sha256
    with pytest.raises(InputError, match="fresh read") as caught:
        inspect_g10(drifted, out)
    assert any("parsed data" in detail for detail in caught.value.details)


def test_config_object_with_drifted_raw_bytes_is_rejected(tmp_path, monkeypatch):
    _, _, out, config, _, _ = _completed_review(tmp_path, monkeypatch)
    drifted = replace(config, raw=config.raw + b"\n")
    with pytest.raises(InputError, match="fresh read") as caught:
        inspect_g10(drifted, out)
    assert any("raw bytes" in detail for detail in caught.value.details)


def test_untouched_config_object_still_admits_same_combination(tmp_path, monkeypatch):
    _, _, out, config, _, row = _completed_review(tmp_path, monkeypatch, multi=True)
    _assert_one_admitted_and_one_rejected(config, out, row)


@pytest.mark.parametrize("damage", ["missing", "invalid"])
def test_config_object_whose_file_stopped_loading_is_refused_as_input_error(
    tmp_path, monkeypatch, damage
):
    _, _, out, config, _, _ = _completed_review(tmp_path, monkeypatch)
    if damage == "missing":
        config.path.unlink()
    else:
        config.path.write_text("project: [unterminated\n", encoding="utf8")
    with pytest.raises(InputError, match="cannot be reloaded") as caught:
        inspect_g10(config, out)
    assert str(config.path) in str(caught.value)
