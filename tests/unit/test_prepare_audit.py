"""Synthetic preparation audit and manifest coverage, using the actual G10 stage chain."""

import json
from pathlib import Path

import pytest
from dock_linked_fixture import synthetic_preparation
from test_docking_admission import _completed_review
from test_receptor_review import FIELDS

from rnp.cli import main
from rnp.config import validate_document
from rnp.docking._prepare_audit import finish
from rnp.docking.links import LINK_RECORD_SCHEMAS
from rnp.errors import InputError
from rnp.io.tables import write_table
from rnp.provenance import sha256_file, write_json


@pytest.fixture
def case(tmp_path, monkeypatch):
    root = tmp_path / "project"
    root.mkdir()
    args, _, _, config, decisions, _ = _completed_review(root, monkeypatch)
    review = tmp_path / "external-review"
    assert main([*args, "--out", str(review)]) == 0
    assert not review.is_relative_to(config.base_dir)
    protocol, records, _ = synthetic_preparation()
    protocol_path = tmp_path / "protocol.json"
    write_json(protocol_path, protocol)
    stage = tmp_path / "work"
    stage.mkdir()
    extra = tmp_path / "rule.bin"
    extra.write_bytes(b"synthetic rule")
    return (
        dict(
            stage=stage,
            out=tmp_path / "final",
            config=config,
            review_dir=review,
            protocol=protocol,
            protocol_path=protocol_path,
            inputs=[extra],
            started_at="2026-12-30T00:00:00Z",
            records=records,
        ),
        args,
        decisions,
    )


@pytest.mark.parametrize("partial", [False, True])
def test_finish(case, partial, monkeypatch):
    kwargs, _, _ = case
    stage = kwargs["stage"]
    records = kwargs["records"]
    if not partial:
        records["dock_task"] = [t for t in records["dock_task"] if t["status"] == "prepared"]
    for rows in records.values():
        rows.extend(rows[:1])
    records["dock_cross_check"] = [{"z": "合成", "a": {"b": 1}}] * 2
    nested = stage / "files" / "ligand.sdf"
    nested.parent.mkdir()
    nested.write_bytes(b"\x00\xff")
    monkeypatch.chdir(stage.parent)
    if partial:
        plan = Path("plan.json")
        write_json(plan, {"source_type": "synthetic_fixture"})
        kwargs["plan_path"] = plan
    audit = finish(**kwargs)
    assert audit == json.loads((stage / "dock_prepare_audit.json").read_bytes())
    manifest = json.loads((stage / "run_manifest.json").read_bytes())
    validate_document(audit, "dock_prepare_audit", "audit")
    validate_document(manifest, "run_manifest", "manifest")
    assert manifest["args"]["plan"] == (str(plan.resolve()) if partial else None)
    assert manifest["run_id"] == "final"
    assert (
        manifest["stage_status"] == audit["stage_status"] == ("partial" if partial else "complete")
    )
    assert manifest["exit_code"] == (3 if partial else 0)
    assert audit["species"] == kwargs["config"].data["species"]
    assert audit["parents"] == manifest["parents"]
    assert audit["parents"][0]["dir"] == str(kwargs["review_dir"])
    assert audit["protocol_sha256"] == sha256_file(kwargs["protocol_path"])
    assert audit["inputs"] == manifest["inputs"]
    paths = {Path(i["path"]) for i in audit["inputs"]}
    assert paths >= {
        kwargs["config"].path,
        kwargs["protocol_path"],
        *kwargs["inputs"],
        *(
            kwargs["review_dir"] / name
            for name in (
                "receptors_review_audit.json",
                "reviewed_receptors.jsonl",
                "run_manifest.json",
            )
        ),
    }
    if partial:
        assert plan.resolve() in paths
    for item in audit["inputs"]:
        assert item["sha256"] == sha256_file(item["path"])
        assert item["bytes"] == Path(item["path"]).stat().st_size
    for tool in audit["tools"]:
        if tool["binary_path"]:
            assert tool["binary_sha256"] == sha256_file(tool["binary_path"])
    assert any(t["name"] == "python" and t["binary_sha256"] for t in audit["tools"])
    for path in stage.rglob("*"):
        if path.is_file() and path.name != "run_manifest.json":
            key = "output:" + path.relative_to(stage).as_posix()
            assert manifest["references"][key] == sha256_file(path)
    for kind in LINK_RECORD_SCHEMAS:
        assert (stage / f"{kind}.jsonl").is_file()
    assert (stage / "dock_box_evidence.jsonl").read_bytes() == b""
    assert (stage / "dock_cross_check.jsonl").read_bytes() == (
        '{"a":{"b":1},"z":"合成"}\n'.encode() * 2
    )
    for kind, count, field in (
        ("dock_receptor_preparation", "receptors", "receptor_preparations"),
        ("dock_ligand_preparation", "ligands", "ligand_preparations"),
        ("dock_atom_mapping", "atom_maps", "atom_maps"),
        ("dock_box", "boxes", "dock_boxes"),
        ("dock_task", "tasks", "dock_tasks"),
    ):
        path = stage / f"{kind}.jsonl"
        assert [json.loads(line) for line in path.read_bytes().splitlines()] == records[kind]
        assert audit[field + "_sha256"] == sha256_file(path)
        assert audit["summary"][count] == len(records[kind])
    tasks = records["dock_task"]
    for role in ("candidate", "native_reference"):
        assert audit["summary"]["roles"][role] == sum(t["role"] == role for t in tasks)
    for status in ("prepared", "blocked"):
        assert audit["summary"][status] == sum(t["status"] == status for t in tasks)
    assert [t["task_id"] for t in audit["tasks"]] == [t["task_id"] for t in tasks]


def test_partial_g10_rejected(case):
    kwargs, args, decisions = case
    write_table(decisions, [], FIELDS)
    kwargs["review_dir"] = kwargs["stage"].parent / "partial"
    assert main([*args, "--out", str(kwargs["review_dir"])]) == 3
    with pytest.raises(InputError, match="partial"):
        finish(**kwargs)
    assert not list(kwargs["stage"].iterdir())


def test_missing_input_rejected(case):
    kwargs, _, _ = case
    kwargs["inputs"].append(kwargs["stage"].parent / "missing.bin")
    with pytest.raises(InputError, match="missing.bin"):
        finish(**kwargs)


@pytest.mark.parametrize("failure", ["protocol", "task", "overwrite", "nonfinite"])
def test_refuses_inconsistent_or_unsafe_output(case, failure):
    kwargs, _, _ = case
    stage = kwargs["stage"]
    manifest = stage / "run_manifest.json"
    if failure == "protocol":
        kwargs["protocol"]["confirmation_source"]["source_type"] = "researcher_record"
        write_json(kwargs["protocol_path"], kwargs["protocol"])
        match = "synthetic_fixture"
    elif failure == "task":
        kwargs["records"]["dock_task"][1]["protocol_id"] = "PROT-" + "0" * 64
        match = "dock_task.jsonl: row 2: protocol_id"
    elif failure == "overwrite":
        manifest.write_bytes(b"existing")
        match = "refusing to overwrite"
    else:
        kwargs["records"]["dock_cross_check"] = [{"value": float("nan")}]
        match = "dock_cross_check.jsonl: row 1"
    with pytest.raises(InputError, match=match):
        finish(**kwargs)
    if failure == "overwrite":
        assert manifest.read_bytes() == b"existing"
    else:
        assert not manifest.exists()
