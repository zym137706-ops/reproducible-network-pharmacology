"""Cross-contract agreement between the G10 admission and the synthetic M3.1 fixture."""

from __future__ import annotations

import json

import pytest
from dock_linked_fixture import synthetic_preparation
from test_docking_protocol import synthetic_protocol
from test_receptor_review import prepare

from rnp import docking
from rnp.cli import main
from rnp.config import validate_document
from rnp.docking import RECORD_SCHEMAS, check_links
from rnp.errors import InputError
from rnp.provenance import sha256_file


def test_review_and_protocol_are_independent_read_only_inputs(tmp_path, monkeypatch):
    args, check, _, choice = prepare(tmp_path, monkeypatch)
    assert main(args) == 0
    root = check.parent / "receptors_review"
    before = {p: sha256_file(p) for p in tmp_path.rglob("*") if p.is_file()}
    review = docking.inspect_g10(args[args.index("--config") + 1], root)
    admitted = review.require_included(choice["pair_id"], choice["receptor_id"])
    assert admitted["pair_id"] == choice["pair_id"]
    with pytest.raises(InputError):
        docking.load_protocol(tmp_path / "absent.json")
    assert before == {p: sha256_file(p) for p in tmp_path.rglob("*") if p.is_file()}

    protocol = synthetic_protocol()
    path = tmp_path / "synthetic.json"
    path.write_text(json.dumps(protocol, indent=4), encoding="utf-8")
    identity = docking.protocol_id(docking.load_protocol(path))
    assert identity == docking.validate_protocol(protocol)
    assert identity != "PROT-" + sha256_file(path)
    assert "protocol_id" not in protocol
    assert not (root.parent / "dock_prepare").exists()


def test_unified_fixture_agrees_with_replayed_g10_admission(tmp_path, monkeypatch):
    args, check, _, choice = prepare(tmp_path, monkeypatch)
    assert main(args) == 0
    root = check.parent / "receptors_review"
    review = docking.inspect_g10(args[args.index("--config") + 1], root)
    admitted = review.require_included(choice["pair_id"], choice["receptor_id"])

    protocol, records, audit = synthetic_preparation()
    identity = docking.validate_protocol(protocol)
    receptor = records["dock_receptor_preparation"][0]
    control_ligand = records["dock_ligand_preparation"][1]
    control_box = records["dock_box"][0]

    assert admitted["pdb_id"] == control_ligand["ligand_source"]["pdb_id"]
    assert (
        admitted["pdb_id"]
        == receptor["source"]["structure_file"]["file"].split("/")[0]
    )
    assert admitted["assembly_id"] == receptor["assembly_id"]
    assert admitted["pocket_id"] == control_box["pocket_id"]
    assert admitted["site_evidence_type"] == control_box["site_evidence_type"]
    assert admitted["control_comp_id"] == control_box["basis"]["control_comp_id"]
    assert (
        admitted["control_label_asym_id"]
        == control_box["basis"]["control_label_asym_id"]
    )
    assert admitted["control_comp_id"] == control_ligand["ligand_source"][
        "control_comp_id"
    ]
    assert admitted["control_label_asym_id"] == control_ligand["ligand_source"][
        "control_label_asym_id"
    ]
    native = receptor["component_decisions"]["native_control"][0]
    assert admitted["control_comp_id"] == native["comp_id"]
    assert admitted["control_label_asym_id"] == native["label_asym_id"]
    rule = protocol["box"]["by_site_evidence_type"][admitted["site_evidence_type"]]
    for field in (
        "algorithm",
        "padding_definition",
        "padding_angstrom",
        "ligand_clearance_angstrom",
    ):
        assert control_box[field] == rule[field]

    for kind in RECORD_SCHEMAS:
        for index, record in enumerate(records[kind]):
            validate_document(record, kind, f"{kind}[{index}]")
    validate_document(audit, "dock_prepare_audit", "dock_prepare_audit")
    check_links(protocol, records)
    assert audit["protocol_id"] == identity
    assert all(
        record["protocol_id"] == identity
        for kind in RECORD_SCHEMAS
        for record in records[kind]
    )
    assert "protocol_id" not in protocol

    path = tmp_path / "synthetic.json"
    path.write_text(json.dumps(protocol, indent=4), encoding="utf-8")
    assert identity != "PROT-" + sha256_file(path)
    assert not (root.parent / "dock_prepare").exists()
