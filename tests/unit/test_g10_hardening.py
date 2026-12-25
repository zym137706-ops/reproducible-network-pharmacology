"""Focused G10 hardening tests for g10-local-3 traceability and geometry."""

from __future__ import annotations

import copy
import inspect
import json
import os
import stat
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from test_receptor_review import (
    BINDING_FIELDS,
    CONTROL_RATIONALE,
    FIELDS,
    LOCAL_QUALITY_REFS,
    SITE_EVIDENCE_REFS,
    evidence_document,
    prepare,
    read,
)

from rnp.analysis import receptor_review
from rnp.cli import main
from rnp.config import load_schema
from rnp.io.tables import read_table, write_table
from rnp.provenance import sha256_file, write_json
from rnp.receptors import quality
from rnp.receptors.frozen import open_acquisition
from rnp.receptors.quality import verify_local

PLACEHOLDERS = (
    "test",
    "diagnostic only",
    "n/a",
    "N/A",
    "synthetic",
    "placeholder",
    "TBD",
)
REFERENCE_FIELDS = ("site_evidence_refs", "local_quality_refs", "control_rationale")
ASSESSMENT_FIELDS = ("site_assessment", "local_quality_assessment", "control_assessment")


def _validator(schema):
    validator = Draft202012Validator(load_schema(schema))
    Draft202012Validator.check_schema(load_schema(schema))
    return validator


def _local_inputs(root):
    lines = (root / "receptor_records.jsonl").read_text(encoding="utf8").splitlines()
    record = json.loads(lines[0])
    rows = read_table(root / "residue_map.tsv")
    mapping = {row["seq_id"]: row for row in rows if row["receptor_id"] == record["receptor_id"]}
    manifest = read(root / "run_manifest.json")
    frozen = open_acquisition(Path(manifest["args"]["acquisition"])).item(
        record["entry"]["pdb_id"], record["reference"]["uniprot_accession"]
    )
    return record, mapping, frozen


def _rewrite_evidence(path, row, document):
    evidence_path = path.parent / row["evidence_file"]
    write_json(evidence_path, document)
    row["evidence_sha256"] = sha256_file(evidence_path)
    write_table(path, [row], FIELDS)
    return evidence_path


def test_local_verifier_interface_and_positive_geometry_contract(tmp_path, monkeypatch):
    assert quality.VERSION == "g10-local-3"
    assert list(inspect.signature(verify_local).parameters) == [
        "record",
        "mapping",
        "decision",
        "frozen",
    ]
    _, root, _, row = prepare(tmp_path, monkeypatch)
    record, mapping, frozen = _local_inputs(root)
    result = verify_local(record, mapping, row, frozen)
    assert result["status"] == "passed"
    assert result["geometry_status"] == "inspected"
    assert result["site_heavy_atoms"] == 9
    assert result["control_heavy_atoms"] == 2
    assert result["contact_seq_ids"] == [4]
    assert result["omitted_seq_ids"] == []
    assert all(type(seq_id) is int for seq_id in result["contact_seq_ids"])


def test_early_block_is_not_run_with_null_atom_counts_and_empty_sequences(tmp_path, monkeypatch):
    _, root, _, row = prepare(tmp_path, monkeypatch)
    record, mapping, frozen = _local_inputs(root)
    decision = dict(row, control_kind="other")
    result = verify_local(record, mapping, decision, frozen)
    assert result["status"] == "blocked"
    assert result["geometry_status"] == "not_run"
    assert result["site_heavy_atoms"] is None
    assert result["control_heavy_atoms"] is None
    assert result["contact_seq_ids"] == []
    assert result["omitted_seq_ids"] == []


def test_uninspected_review_decision_records_not_run_and_nulls(tmp_path, monkeypatch):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    row.update(
        decision="needs_review",
        reason_codes="awaiting_control_review",
        evidence_file="",
        evidence_sha256="",
        control_role="",
        assembly_id="",
    )
    write_table(path, [row], FIELDS)
    assert main(args) == 3
    audit = read(root.parent / "receptors_review" / "receptors_review_audit.json")
    verification = audit["decisions"][0]["verification"]
    assert verification == {
        "status": "not_assessed",
        "geometry_status": "not_run",
        "findings": [],
        "site_heavy_atoms": None,
        "control_heavy_atoms": None,
        "contact_seq_ids": [],
        "omitted_seq_ids": [],
        "closest_contact_angstrom": None,
        "closest_environment_angstrom": None,
    }


def test_omitted_same_chain_contact_blocks_after_inspection(tmp_path, monkeypatch, capsys):
    args, root, _, row = prepare(tmp_path, monkeypatch, case="omitted_contact")
    record, mapping, frozen = _local_inputs(root)
    result = verify_local(record, mapping, row, frozen)
    assert result["status"] == "blocked"
    assert result["geometry_status"] == "inspected"
    assert result["site_heavy_atoms"] == 9
    assert result["control_heavy_atoms"] == 2
    assert result["contact_seq_ids"] == [4, 6]
    assert result["omitted_seq_ids"] == [6]
    assert "6" in " ".join(result["findings"])

    assert main(args) == 2
    assert "cannot include" in capsys.readouterr().err
    assert not (root.parent / "receptors_review").exists()


def test_alternate_location_contact_is_included_in_contact_discovery(tmp_path, monkeypatch):
    _, root, _, row = prepare(tmp_path, monkeypatch, case="alternate_contact")
    record, mapping, frozen = _local_inputs(root)
    result = verify_local(record, mapping, row, frozen)
    assert result["status"] == "blocked"
    assert result["geometry_status"] == "inspected"
    assert result["contact_seq_ids"] == [4, 6]
    assert result["omitted_seq_ids"] == [6]


@pytest.mark.parametrize("comp", ["EDO", "AKR", "B3P", "GOL", "SO4"])
def test_common_additives_are_blocked_even_with_non_placeholder_refs(tmp_path, monkeypatch, comp):
    args, root, _, row = prepare(tmp_path, monkeypatch, control_comp_id=comp)
    assert row["site_evidence_refs"] == SITE_EVIDENCE_REFS
    assert row["local_quality_refs"] == LOCAL_QUALITY_REFS
    assert row["control_rationale"] == CONTROL_RATIONALE
    assert _validator("receptor_review_input_row").is_valid(row)

    record, mapping, frozen = _local_inputs(root)
    result = verify_local(record, mapping, row, frozen)
    assert result["status"] == "blocked"
    assert result["geometry_status"] == "not_run"
    assert any(comp in finding or "additive" in finding.lower() for finding in result["findings"])

    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()


def test_explicit_additive_exclusion_is_recorded_without_native_claim(tmp_path, monkeypatch):
    args, root, path, row = prepare(tmp_path, monkeypatch, control_comp_id="EDO")
    row.update(
        decision="exclude",
        reason_codes="crystallization_additive",
        control_role="additive",
        evidence_file="",
        evidence_sha256="",
    )
    write_table(path, [row], FIELDS)
    assert main(args) == 0
    out = root.parent / "receptors_review"
    audit = read(out / "receptors_review_audit.json")
    assert audit["decisions"][0]["input"]["control_role"] == "additive"
    assert audit["decisions"][0]["verification"]["status"] == "blocked"
    assert audit["decisions"][0]["verification"]["geometry_status"] == "not_run"
    record = read(out / "reviewed_receptors.jsonl")
    assert record["eligibility_status"] == "excluded"


def test_evidence_hash_is_tracked_in_manifest_and_drift_is_detected(tmp_path, monkeypatch):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    out = tmp_path / "review_out"
    assert main([*args, "--out", str(out)]) == 0
    evidence_path = path.parent / row["evidence_file"]
    manifest = read(out / "run_manifest.json")
    by_path = {Path(item["path"]).resolve(): item["sha256"] for item in manifest["inputs"]}
    assert by_path[evidence_path.resolve()] == row["evidence_sha256"]
    assert evidence_path.resolve() in {
        Path(item["path"]).resolve() for item in read(out / "receptors_review_audit.json")["inputs"]
    }

    verify = ["manifest", "--run-dir", str(out), "--check-inputs"]
    assert main(verify) == 0
    evidence_path.write_bytes(evidence_path.read_bytes() + b"\n")
    assert main(verify) == 3
    second = tmp_path / "second"
    assert main([*args, "--out", str(second)]) == 2
    assert not second.exists()


def test_evidence_change_during_manifest_build_discards_output(tmp_path, monkeypatch):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    evidence_path = path.parent / row["evidence_file"]
    original = receptor_review.build_manifest

    def change(**kwargs):
        evidence_path.write_bytes(evidence_path.read_bytes() + b"\n")
        return original(**kwargs)

    monkeypatch.setattr(receptor_review, "build_manifest", change)
    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()


@pytest.mark.parametrize(
    "case",
    ["missing", "directory", "invalid_utf8", "malformed", "not_object", "duplicate_key"],
)
def test_evidence_file_must_be_regular_utf8_object_json(tmp_path, monkeypatch, case):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    evidence_path = path.parent / row["evidence_file"]
    if case == "missing":
        evidence_path.unlink()
        row["evidence_sha256"] = "0" * 64
    elif case == "directory":
        evidence_path.unlink()
        evidence_path.mkdir()
        row["evidence_sha256"] = "0" * 64
    elif case == "invalid_utf8":
        evidence_path.write_bytes(b"\xff\xfe\x00")
        row["evidence_sha256"] = sha256_file(evidence_path)
    elif case == "malformed":
        evidence_path.write_text("{", encoding="utf8")
        row["evidence_sha256"] = sha256_file(evidence_path)
    elif case == "not_object":
        write_json(evidence_path, [])
        row["evidence_sha256"] = sha256_file(evidence_path)
    else:
        document = json.loads(evidence_path.read_text(encoding="utf8"))
        raw = json.dumps(document, ensure_ascii=False)
        duplicate = f'{{"site_assessment":"duplicate value",{raw[1:]}'
        evidence_path.write_text(duplicate, encoding="utf8")
        row["evidence_sha256"] = sha256_file(evidence_path)
    write_table(path, [row], FIELDS)
    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()


@pytest.mark.parametrize("case", ["absolute", "traversal"])
def test_evidence_file_must_be_relative_to_the_decisions_directory(tmp_path, monkeypatch, case):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    evidence_path = path.parent / row["evidence_file"]
    if case == "absolute":
        row["evidence_file"] = str(evidence_path.resolve())
    else:
        outside = tmp_path / "outside.json"
        outside.write_bytes(evidence_path.read_bytes())
        row["evidence_file"] = "evidence/../outside.json"
        row["evidence_sha256"] = sha256_file(outside)
    write_table(path, [row], FIELDS)
    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()


def test_symbolic_link_to_regular_evidence_file_is_rejected(tmp_path, monkeypatch, capsys):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    evidence_path = path.parent / row["evidence_file"]
    link_path = path.parent / "evidence-link.json"
    try:
        link_path.symlink_to(evidence_path, target_is_directory=False)
    except (OSError, NotImplementedError):
        # Windows without developer mode cannot create symlinks; model the link's lstat
        # and pre-resolution target so the same code path is still exercised.
        original_lstat = Path.lstat
        original_resolve = Path.resolve
        target_resolved = evidence_path.resolve()
        link_key = os.path.normcase(os.path.abspath(link_path))
        link_stat = os.stat_result((stat.S_IFLNK | 0o777, 0, 0, 0, 0, 0, 0, 0, 0, 0))

        def fake_lstat(self):
            if os.path.normcase(os.path.abspath(self)) == link_key:
                return link_stat
            return original_lstat(self)

        def fake_resolve(self, strict=False):
            if os.path.normcase(os.path.abspath(self)) == link_key:
                return target_resolved
            return original_resolve(self, strict=strict)

        monkeypatch.setattr(Path, "lstat", fake_lstat)
        monkeypatch.setattr(Path, "resolve", fake_resolve)

    row["evidence_file"] = link_path.name
    row["evidence_sha256"] = sha256_file(evidence_path)
    write_table(path, [row], FIELDS)
    assert main(args) == 2
    error = capsys.readouterr().err.lower()
    assert "symbolic" in error or "symlink" in error
    assert not (root.parent / "receptors_review").exists()


@pytest.mark.parametrize(
    "field,replacement",
    [
        ("pair_id", "PAIR-ffffffffffff"),
        ("receptor_id", "REC-ffffffffffff"),
        ("receptor_records_sha256", "0" * 64),
        ("residue_map_sha256", "1" * 64),
        ("assembly_id", "2"),
        ("pocket_id", "other-pocket"),
        ("control_comp_id", "XYZ"),
        ("control_label_asym_id", "M"),
        ("control_role", "other"),
        ("site_evidence_refs", SITE_EVIDENCE_REFS + " Secondary pocket note."),
        ("local_quality_refs", LOCAL_QUALITY_REFS + " Secondary geometry note."),
        ("control_rationale", CONTROL_RATIONALE + " Secondary control note."),
    ],
)
def test_evidence_document_must_match_every_bound_decision_field(
    tmp_path, monkeypatch, field, replacement
):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    document = evidence_document(row, **{field: replacement})
    _rewrite_evidence(path, row, document)
    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()


def test_evidence_hash_mismatch_rejects_inclusion(tmp_path, monkeypatch):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    evidence_path = path.parent / row["evidence_file"]
    evidence_path.write_bytes(evidence_path.read_bytes() + b"\n")
    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()


@pytest.mark.parametrize(
    "first,second",
    [
        ("site_assessment", "local_quality_assessment"),
        ("site_assessment", "control_assessment"),
        ("local_quality_assessment", "control_assessment"),
    ],
)
def test_three_evidence_assessments_must_be_distinct(tmp_path, monkeypatch, first, second):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    document = evidence_document(row)
    document[second] = document[first]
    _rewrite_evidence(path, row, document)
    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()


@pytest.mark.parametrize("field", REFERENCE_FIELDS)
@pytest.mark.parametrize("text", PLACEHOLDERS)
def test_input_row_schema_rejects_obvious_placeholders(tmp_path, monkeypatch, field, text):
    _, _, _, row = prepare(tmp_path, monkeypatch)
    assert not _validator("receptor_review_input_row").is_valid(dict(row, **{field: text}))


@pytest.mark.parametrize("field", REFERENCE_FIELDS + ASSESSMENT_FIELDS)
@pytest.mark.parametrize("text", PLACEHOLDERS)
def test_evidence_schema_rejects_obvious_placeholders(tmp_path, monkeypatch, field, text):
    _, _, path, row = prepare(tmp_path, monkeypatch)
    document = read(path.parent / row["evidence_file"])
    assert not _validator("receptor_evidence").is_valid(dict(document, **{field: text}))


@pytest.mark.parametrize(
    "field,text",
    [
        ("site_evidence_refs", "test"),
        ("local_quality_refs", "diagnostic only"),
        ("control_rationale", "N/A"),
        ("site_evidence_refs", "synthetic"),
    ],
)
def test_cli_rejects_placeholder_references_and_rationale(tmp_path, monkeypatch, field, text):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    row[field] = text
    write_table(path, [row], FIELDS)
    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()


@pytest.mark.parametrize("field", ASSESSMENT_FIELDS)
def test_cli_rejects_placeholder_evidence_assessments(tmp_path, monkeypatch, field):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    document = evidence_document(row, **{field: "diagnostic only"})
    _rewrite_evidence(path, row, document)
    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()


def test_short_meaningful_evidence_has_no_arbitrary_length_gate(tmp_path, monkeypatch):
    args, root, path, row = prepare(tmp_path, monkeypatch)
    row.update(
        site_evidence_refs="P1",
        local_quality_refs="Q2",
        control_rationale="GLU104 pocket",
    )
    document = evidence_document(
        row,
        site_assessment="Glu104 pocket",
        local_quality_assessment="full occupancy",
        control_assessment="LIG at site",
    )
    assert _validator("receptor_review_input_row").is_valid(row)
    assert _validator("receptor_evidence").is_valid(document)
    _rewrite_evidence(path, row, document)
    assert main(args) == 0
    assert (root.parent / "receptors_review" / "reviewed_receptors.jsonl").is_file()


def test_control_role_conditions_in_decision_and_evidence_schemas(tmp_path, monkeypatch):
    _, _, path, row = prepare(tmp_path, monkeypatch)
    decision_schema = _validator("receptor_review_input_row")
    for role in ("", "additive", "other"):
        assert not decision_schema.is_valid(dict(row, control_role=role))
    for decision in ("exclude", "needs_review"):
        for role in ("", "additive", "other"):
            candidate = dict(
                row,
                decision=decision,
                reason_codes="not_selected",
                control_role=role,
                evidence_file="",
                evidence_sha256="",
            )
            assert decision_schema.is_valid(candidate), (decision, role)
        assert not decision_schema.is_valid(
            dict(
                row,
                decision=decision,
                reason_codes="not_selected",
                control_role="native_reference",
                evidence_file="",
                evidence_sha256="",
            )
        )

    evidence_schema = _validator("receptor_evidence")
    document = read(path.parent / row["evidence_file"])
    for role in ("", "native_reference", "additive", "other"):
        assert evidence_schema.is_valid(dict(document, control_role=role))
    assert not evidence_schema.is_valid(dict(document, control_role="reference"))


def test_new_input_fields_are_required_and_evidence_sha_is_lowercase(tmp_path, monkeypatch):
    _, _, path, row = prepare(tmp_path, monkeypatch)
    validator = _validator("receptor_review_input_row")
    for field in ("evidence_file", "evidence_sha256", "control_role"):
        assert not validator.is_valid({key: value for key, value in row.items() if key != field})
    assert not validator.is_valid(dict(row, evidence_sha256=row["evidence_sha256"].upper()))
    assert not validator.is_valid(dict(row, evidence_file="../outside.json"))
    assert not validator.is_valid(dict(row, evidence_sha256="0" * 63))

    document = read(path.parent / row["evidence_file"])
    evidence_schema = _validator("receptor_evidence")
    for key in (*BINDING_FIELDS, *ASSESSMENT_FIELDS):
        assert not evidence_schema.is_valid(
            {name: value for name, value in document.items() if name != key}
        ), key
    assert not evidence_schema.is_valid(dict(document, extra="unexpected"))
    assert not evidence_schema.is_valid(dict(document, receptor_records_sha256="A" * 64))


def test_review_audit_schema_requires_geometry_fields_and_null_when_not_run(tmp_path, monkeypatch):
    args, root, _, _ = prepare(tmp_path, monkeypatch)
    out = tmp_path / "audit_out"
    assert main([*args, "--out", str(out)]) == 0
    audit = read(out / "receptors_review_audit.json")
    validator = _validator("receptors_review_audit")
    assert validator.is_valid(audit)

    bad_enum = copy.deepcopy(audit)
    bad_enum["decisions"][0]["verification"]["geometry_status"] = "pending"
    assert not validator.is_valid(bad_enum)

    missing_sequence = copy.deepcopy(audit)
    del missing_sequence["decisions"][0]["verification"]["contact_seq_ids"]
    assert not validator.is_valid(missing_sequence)

    not_run_counts = copy.deepcopy(audit)
    verification = not_run_counts["decisions"][0]["verification"]
    verification["geometry_status"] = "not_run"
    assert not validator.is_valid(not_run_counts)


def test_changed_geometry_synthetic_environment_is_far_from_ligand_by_default(
    tmp_path, monkeypatch
):
    # The positive fixture only reports residue 4 as in contact; default non-site atoms are distant.
    _, root, _, row = prepare(tmp_path, monkeypatch)
    record, mapping, frozen = _local_inputs(root)
    result = verify_local(record, mapping, row, frozen)
    assert result["contact_seq_ids"] == [4]
    assert result["omitted_seq_ids"] == []
    assert result["closest_environment_angstrom"] is not None
    assert result["closest_environment_angstrom"] > float(row["contact_max_angstrom"])
