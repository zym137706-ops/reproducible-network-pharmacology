"""M3.4.7 synthetic receptor preparation record integration tests.

The fixture is synthetic and offline. Meeko/RDKit are optional docking dependencies, so
the module skips cleanly when Meeko is unavailable. A prepared integration means only
that the deterministic receptor preparation evidence replayed and linked consistently;
it is not binding evidence or G11 approval.
"""

from __future__ import annotations

import copy
import hashlib
from dataclasses import replace
from pathlib import Path
from typing import Any

import dock_receptor_crosscheck_support as cx
import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pytest

from rnp.docking import (
    ReceptorIntegration,
    check_links,
    integrate_receptor_preparation,
    replay_receptor_integration,
)
from rnp.errors import InputError

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

_UPSTREAM_KINDS = (
    "dock_assembly_enumeration",
    "dock_component_decisions",
    "dock_residue_decisions",
    "dock_receptor_preparation",
    "dock_receptor_atom_mapping",
    "dock_receptor_cross_check",
)
_INTEGRATION_KIND = "dock_receptor_integration"
_LINK_KINDS = (*_UPSTREAM_KINDS, _INTEGRATION_KIND)


@pytest.fixture(scope="module")
def baseline(tmp_path_factory):
    directory = rx.realistic_frozen_directory(tmp_path_factory.mktemp("receptor_integration"))
    inputs = rx.default_inputs(directory)
    result = integrate_receptor_preparation(directory, **inputs)
    assert result.status == "prepared", (result.record, result.problems)
    return directory, inputs, result


def _without_candidates(inputs: dict[str, Any]) -> dict[str, Any]:
    return {
        key: value
        for key, value in inputs.items()
        if key not in {"component_candidate", "residue_candidate"}
    }


def _changed_text(value: str) -> str:
    if not value:
        return "tampered"
    if value[0].isalpha():
        return ("B" if value[0] != "B" else "C") + value[1:]
    return value[:-1] + ("0" if value[-1] != "0" else "1")


def _tampered_record(record: dict[str, Any]) -> dict[str, Any]:
    """Change non-schema-version leaf fields without assuming the new schema shape."""
    changed = copy.deepcopy(record)

    def walk(node: Any) -> bool:
        if isinstance(node, dict):
            for key in sorted(node):
                if key == "schema_version":
                    continue
                value = node[key]
                if isinstance(value, str):
                    node[key] = _changed_text(value)
                    return True
                if walk(value):
                    return True
        elif isinstance(node, list):
            for item in node:
                if isinstance(item, str):
                    item_index = node.index(item)
                    node[item_index] = _changed_text(item)
                    return True
                if walk(item):
                    return True
        return False

    if not walk(changed):
        changed["schema_version"] = "tampered"
    return changed


def _tampered_bytes(raw: bytes) -> bytes:
    data = bytearray(raw)
    for index, byte in enumerate(data):
        if 48 <= byte <= 57:
            data[index] = ord("1") if byte != ord("1") else ord("0")
            return bytes(data)
    data[0] ^= 1
    return bytes(data)


def test_integration_happy_path_links_all_six_upstream_records_and_itself(
    baseline,
) -> None:
    directory, inputs, result = baseline
    assert isinstance(result, ReceptorIntegration)
    assert result.status == "prepared"
    assert result.problems == ()
    assert isinstance(result.record, dict)
    assert isinstance(result.pdb, bytes) and result.pdb
    assert isinstance(result.pdbqt, bytes) and result.pdbqt

    records = result.link_records()
    assert type(records) is dict
    assert set(records) == set(_LINK_KINDS)
    for kind in _LINK_KINDS:
        assert type(records[kind]) is list
        assert len(records[kind]) == 1
        assert type(records[kind][0]) is dict

    expected_statuses = {
        "dock_assembly_enumeration": "enumerated",
        "dock_component_decisions": "decided",
        "dock_residue_decisions": "decided",
        "dock_receptor_preparation": "prepared",
        "dock_receptor_atom_mapping": "mapped",
        "dock_receptor_cross_check": "passed",
    }
    for kind, expected_status in expected_statuses.items():
        assert records[kind][0]["status"] == expected_status

    preparation_outputs = records["dock_receptor_preparation"][0]["outputs"]
    assert preparation_outputs["receptor_pdb"]["sha256"] == hashlib.sha256(result.pdb).hexdigest()
    assert (
        preparation_outputs["receptor_pdbqt"]["sha256"] == hashlib.sha256(result.pdbqt).hexdigest()
    )
    check_links(inputs["protocol"], records)

    replayed = replay_receptor_integration(directory, candidate=result, **inputs)
    assert replayed == result

    copied = result.link_records()
    copied["dock_receptor_preparation"][0]["protocol_id"] = "PROT-" + "0" * 64
    assert result.link_records() == records


def test_integration_auto_generates_omitted_component_and_residue_candidates(
    baseline,
) -> None:
    directory, inputs, explicit = baseline
    automatic = integrate_receptor_preparation(directory, **_without_candidates(inputs))
    assert isinstance(automatic, ReceptorIntegration)
    assert automatic.status == explicit.status == "prepared"
    assert automatic.problems == explicit.problems == ()
    assert automatic.record == explicit.record
    assert automatic.pdb == explicit.pdb
    assert automatic.pdbqt == explicit.pdbqt
    assert automatic.link_records() == explicit.link_records()


def test_replay_rejects_record_field_problem_and_output_byte_tampering(
    baseline,
) -> None:
    directory, inputs, result = baseline
    assert result.pdb is not None and result.pdbqt is not None
    candidates = (
        replace(result, record=_tampered_record(result.record)),
        replace(result, problems=("tampered problem",)),
        replace(result, pdb=_tampered_bytes(result.pdb)),
        replace(result, pdbqt=_tampered_bytes(result.pdbqt)),
    )
    for candidate in candidates:
        assert candidate != result
        with pytest.raises(InputError):
            replay_receptor_integration(directory, candidate=candidate, **inputs)


def test_template_byte_mismatch_blocks_and_replays_exact_candidate(
    baseline,
) -> None:
    directory, good_inputs, prepared = baseline
    mismatched_inputs = copy.deepcopy(good_inputs)
    mismatched_inputs["template_bytes"] += b"\n"

    blocked = integrate_receptor_preparation(directory, **mismatched_inputs)
    assert isinstance(blocked, ReceptorIntegration)
    assert blocked.status == "blocked"
    assert blocked.pdb is None
    assert blocked.pdbqt is None
    assert blocked.problems
    assert blocked.record != prepared.record

    replayed = replay_receptor_integration(directory, candidate=blocked, **mismatched_inputs)
    assert replayed == blocked

    with pytest.raises(InputError):
        replay_receptor_integration(directory, candidate=blocked, **good_inputs)
    with pytest.raises(InputError):
        replay_receptor_integration(directory, candidate=prepared, **mismatched_inputs)


def test_upstream_blocked_chain_integrates_without_outputs_and_replays(
    tmp_path: Path,
) -> None:
    spec = fx.with_residue_changes(fx.BASE_SPEC, "A", 2, omit_atoms=("CB",))
    directory = rx.realistic_frozen_directory(tmp_path / "upstream_blocked", spec=spec)
    bundle = rx.receptor_bundle_document()
    raw_template = rx.bundle_bytes(bundle)
    protocol, template_bytes = rx.bind_template_protocol(
        fx.residue_protocol(), bundle, raw_template
    )
    inputs, component, residue = rx.recomputed_inputs(
        directory, protocol, fx.rule_bytes(), template_bytes
    )
    assert component.status == "decided"
    assert residue.status == "blocked"
    automatic = _without_candidates(inputs)

    blocked = integrate_receptor_preparation(directory, **automatic)
    assert isinstance(blocked, ReceptorIntegration)
    assert blocked.status == "blocked"
    assert blocked.pdb is None
    assert blocked.pdbqt is None
    assert blocked.problems

    records = blocked.link_records()
    assert type(records) is dict
    assert records["dock_component_decisions"][0]["status"] == "decided"
    assert records["dock_residue_decisions"][0]["status"] == "blocked"
    assert records["dock_receptor_preparation"][0]["status"] == "blocked"

    replayed = replay_receptor_integration(directory, candidate=blocked, **automatic)
    assert replayed == blocked


@pytest.mark.parametrize("kind", _LINK_KINDS)
def test_check_links_rejects_tampered_record(baseline, kind: str) -> None:
    _directory, inputs, result = baseline
    records = copy.deepcopy(result.link_records())
    if kind == _INTEGRATION_KIND:
        records[kind][0] = _tampered_record(records[kind][0])
    else:
        records[kind][0]["protocol_id"] = "PROT-" + "0" * 64
    with pytest.raises(InputError):
        check_links(inputs["protocol"], records)


@pytest.mark.parametrize("kind", _LINK_KINDS)
def test_check_links_rejects_deleted_record_kind(baseline, kind: str) -> None:
    _directory, inputs, result = baseline
    records = copy.deepcopy(result.link_records())
    del records[kind]
    with pytest.raises(InputError):
        check_links(inputs["protocol"], records)


@pytest.mark.parametrize("kind", _LINK_KINDS)
def test_check_links_rejects_duplicate_record(baseline, kind: str) -> None:
    _directory, inputs, result = baseline
    records = copy.deepcopy(result.link_records())
    records[kind].append(copy.deepcopy(records[kind][0]))
    with pytest.raises(InputError):
        check_links(inputs["protocol"], records)


@pytest.mark.parametrize("sides", [("pdb",), ("pdb", "pdbqt")])
def test_drift_blocks_final_preparation_even_with_updated_hashes(baseline, monkeypatch, sides):
    from rnp.docking import receptor_integration as ri

    directory, inputs, _ = baseline
    original = ri.prepare_receptor

    def shifted(*args, **kwargs):
        prep = original(*args, **kwargs)
        changes = {}
        for side in sides:
            raw = cx.shift_x(
                getattr(prep, side), chain="A", resnum=1, resname="ALA", atom_name="C", delta=0.02
            )
            changes[side] = raw
            prep.record["outputs"]["receptor_" + side]["sha256"] = hashlib.sha256(raw).hexdigest()
        return replace(prep, **changes)

    monkeypatch.setattr(ri, "prepare_receptor", shifted)
    blocked = integrate_receptor_preparation(directory, **inputs)
    assert blocked.status == "blocked"
    assert blocked.stages["dock_receptor_preparation"]["status"] == "blocked"
    assert "coordinate_mismatch_source_to_pdb" in blocked.reason_codes
    assert blocked.pdb is blocked.pdbqt is None
    assert not any(blocked.record["outputs"].values())
    check_links(inputs["protocol"], blocked.link_records())


@pytest.mark.parametrize("field", ["order", "count", "tolerance", "template"])
def test_rehashed_inconsistencies_are_rejected(baseline, field):
    from rnp.docking._receptor_links import MAPPING, REPORT, digest
    from rnp.docking.receptor_mapping import mapping_snapshot_sha256

    directory, inputs, result = baseline
    bad = copy.deepcopy(result)
    mapping = bad.stages[MAPPING]
    report = bad.stages[REPORT]
    if field == "order":
        mapping["mappings"].reverse()
        mapping["mapping_sha256"] = mapping_snapshot_sha256(mapping)
        report["mapping_sha256"] = mapping["mapping_sha256"]
    elif field == "count":
        report["checks"]["coordinate_comparison"]["evidence"]["compared_pdb_to_pdbqt"] -= 1
    elif field == "tolerance":
        report["coordinates"]["declared_source_tolerance_angstrom"] *= 2
    else:
        for key in ("compared_residues", "residues_with_template"):
            report["checks"]["template_identity"]["evidence"][key] += 1
    for key in (MAPPING, REPORT):
        bad.record["record_sha256"][key] = digest(bad.stages[key])
    with pytest.raises(InputError):
        check_links(inputs["protocol"], bad.link_records())
    with pytest.raises(InputError):
        replay_receptor_integration(directory, candidate=bad, **inputs)


def test_replay_binds_even_unused_rule_bytes(baseline):
    directory, inputs, result = baseline
    changed = copy.deepcopy(inputs)
    rules = changed["rule_bytes"]
    rules[next(key for key in rules if key[0] == "residue-modified")] += b" "
    rebuilt = integrate_receptor_preparation(directory, **changed)
    assert rebuilt.status == "prepared"
    assert rebuilt.stages == result.stages
    with pytest.raises(InputError):
        replay_receptor_integration(directory, candidate=result, **changed)


def _refresh(result):
    from rnp.docking._receptor_links import MAPPING, REPORT, digest
    from rnp.docking.receptor_mapping import mapping_snapshot_sha256

    if MAPPING in result.stages:
        mapping = result.stages[MAPPING]
        mapping["mapping_sha256"] = mapping_snapshot_sha256(mapping)
        result.stages[REPORT]["mapping_sha256"] = mapping["mapping_sha256"]
    for kind, stage in result.stages.items():
        result.record["record_sha256"][kind] = digest(stage)


@pytest.mark.parametrize(
    "change",
    ["inventory", "compound", "protein", "entity", "template", "whole_residue", "cofactor"],
)
def test_rehashed_assembly_and_template_conflicts(baseline, change):
    from rnp.docking._receptor_links import ASSEMBLY, MAPPING

    _, inputs, result = baseline
    bad = copy.deepcopy(result)
    a, m = bad.stages[ASSEMBLY], bad.stages[MAPPING]
    if change == "inventory":
        a["other_instances"].pop()
    elif change == "compound":
        a["other_instances"][0]["comp_ids"] = ["XYZ"]
    elif change == "protein":
        a["protein_chains"].pop()
    elif change == "entity":
        m["chain_map"][-1]["entity_id"] = "999"
    elif change == "template":
        m["mappings"][0]["template_id"] = "WRONG"
    else:
        for row in m["mappings"]:
            if (
                row["label_asym_id"] == "K"
                if change == "cofactor"
                else row["label_asym_id"] == "A" and row["entity_seq_id"] == 1
            ):
                row["template_id"] = "WRONG"
    _refresh(bad)
    with pytest.raises(InputError):
        check_links(inputs["protocol"], bad.link_records())


@pytest.mark.parametrize("override", [dict(assembly_id="99"), dict(rule_bytes={})])
def test_reject_spurious_failure_even_with_matching_reason_union(baseline, override):
    from rnp.docking._receptor_links import PREPARATION

    directory, inputs, _ = baseline
    args = {**_without_candidates(inputs), **override}
    bad = integrate_receptor_preparation(directory, **args)
    assert bad.status == "blocked"
    assert replay_receptor_integration(directory, candidate=bad, **args) == bad
    assert "preparation_failed" not in bad.reason_codes
    for record in (bad.stages[PREPARATION], bad.record):
        record["reason_codes"] = sorted([*record["reason_codes"], "preparation_failed"])
    _refresh(bad)
    with pytest.raises(InputError):
        check_links(inputs["protocol"], bad.link_records())


def test_full_replay_rejects_consistently_rehashed_source_coordinate(baseline):
    from rnp.docking._receptor_links import MAPPING

    directory, inputs, result = baseline
    bad = copy.deepcopy(result)
    bad.stages[MAPPING]["mappings"][0]["source_coord"]["x"] += 0.5
    _refresh(bad)
    check_links(inputs["protocol"], bad.link_records())
    with pytest.raises(InputError, match="differs from replay"):
        replay_receptor_integration(directory, candidate=bad, **inputs)


def test_full_replay_rejects_frozen_file_drift(tmp_path):
    directory = rx.realistic_frozen_directory(tmp_path / "fixture")
    inputs = _without_candidates(rx.default_inputs(directory))
    result = integrate_receptor_preparation(directory, **inputs)
    source = next(directory.rglob("*.cif"))
    source.write_bytes(source.read_bytes() + b" ")
    with pytest.raises(InputError):
        replay_receptor_integration(directory, candidate=result, **inputs)
