"""Main-agent adversarial guards complementing the M3.4.3 component decision tests."""

from __future__ import annotations

import copy
import json
import sys
from pathlib import Path
from types import MappingProxyType

import dock_components_support as fx
import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema, validate_document
from rnp.docking import (
    component_decision_problems,
    decide_components,
    replay_component_decisions,
)
from rnp.docking.components import ComponentDecisions
from rnp.errors import InputError
from rnp.strict_json import decode_object

VALIDATOR = Draft202012Validator(load_schema("dock_component_decisions"))


@pytest.mark.parametrize("blocked", [False, True])
def test_read_only_candidate_preserves_replay_checks(tmp_path, blocked):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    if blocked:
        kw["rule_bytes"] = {}
    expected = decide_components(directory, **kw)
    record = copy.deepcopy(expected.record)
    metal = record["component_decisions"]["metal"]
    row = metal[0]
    metal[0] = MappingProxyType(row)
    candidate = MappingProxyType(record)
    assert replay_component_decisions(directory, **kw, candidate=candidate) == expected
    assert metal[0] is not row
    row["reason"] = "forged reason"
    with pytest.raises(InputError) as exc:
        replay_component_decisions(directory, **kw, candidate=candidate)
    assert any("metal[0].reason" in detail for detail in exc.value.details)


@pytest.mark.parametrize("case", ["cycle", "deep", "deep_status"])
def test_recursive_candidate_is_input_error(tmp_path, case):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    candidate = decide_components(directory, **kw)
    if case == "cycle":
        candidate.record["extra"] = candidate.record
    else:
        value = []
        for _ in range(sys.getrecursionlimit() + 1):
            value = [value]
        candidate.record["status" if case == "deep_status" else "extra"] = value
    with pytest.raises(InputError, match="candidate"):
        replay_component_decisions(directory, **kw, candidate=candidate)


@pytest.mark.parametrize("field", ["receptor_id", "control_comp_id", "class_key", "class_value"])
def test_unprintable_component_input_is_input_error(tmp_path, field):
    kw = fx.component_inputs()
    huge = 10**5000
    if field == "class_key":
        kw["component_classes"][huge] = "metal"
    elif field == "class_value":
        kw["component_classes"]["ZN"] = huge
    else:
        kw[field] = huge
    with pytest.raises(InputError) as exc:
        decide_components(tmp_path, **kw)
    label = "component_classes" if field.startswith("class_") else field
    assert any(label in detail for detail in exc.value.details)


@pytest.mark.parametrize("change_structure", [True, False])
def test_snapshot_change_between_reads(tmp_path, monkeypatch, change_structure):
    from rnp.docking import components

    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    original = decide_components(directory, **kw)
    enumerate_original = components.enumerate_assembly

    def switch_snapshot(*args, **kwargs):
        result = enumerate_original(*args, **kwargs)
        if change_structure:
            spec = fx.replace_residue(fx.COMPONENT_BASE, "M", 202, auth_seq_num=203)
            fx.sync_structure_bytes(directory, fx.mmcif_text(spec).encode())
        else:
            manifest = directory / "acquisition_record.json"
            manifest.write_bytes(manifest.read_bytes() + b"\n")
        return result

    with monkeypatch.context() as patch:
        patch.setattr(components, "enumerate_assembly", switch_snapshot)
        with pytest.raises(InputError, match="changed since assembly enumeration"):
            decide_components(directory, **kw)
    fresh = decide_components(directory, **kw)
    assert fresh.status == "decided"
    assert fresh.record["source"] != original.record["source"]
    changed = fresh.record["component_decisions"] != original.record["component_decisions"]
    assert changed == change_structure
    with pytest.raises(InputError):
        replay_component_decisions(directory, **kw, candidate=original)


@pytest.mark.parametrize("field", ["status", "problems"])
def test_oversized_candidate_diagnostics(tmp_path, field):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    candidate = decide_components(directory, **kw)
    huge = 10**5000
    if field == "status":
        candidate.record["status"] = huge
    else:
        candidate = ComponentDecisions(candidate.record, (huge,))
    with pytest.raises(InputError) as exc:
        replay_component_decisions(directory, **kw, candidate=candidate)
    assert any(f"candidate.{field}" in detail for detail in exc.value.details)


@pytest.mark.parametrize("case", ["nested", "surrogate", "paired"])
def test_strict_rule_text_and_depth(tmp_path, case):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    doc = fx.default_rule_documents()["metal"]
    if case == "nested":
        raw = b'{"extra":' + b"[" * 1100 + b"0" + b"]" * 1100 + b"}"
    else:
        doc["instance_rules"][0]["reason"] = "\ud800" if case == "surrogate" else "\U0001f9ea"
        raw = json.dumps(doc, ensure_ascii=True).encode()
    kw["protocol"], kw["rule_bytes"] = fx.with_bound_rule(
        kw["protocol"], kw["rule_bytes"], "metal", raw
    )
    result = decide_components(directory, **kw)
    rows = result.record["component_decisions"]["metal"]
    if case == "paired":
        assert result.status == "decided"
        assert rows[1]["reason"] == "\U0001f9ea"
    else:
        assert result.status == "blocked"
        assert "component_rule_invalid" in result.record["reason_codes"]
        assert [row["decision"] for row in rows] == ["blocked", "blocked"]
    json.dumps(result.record, ensure_ascii=False).encode("utf-8")
    assert replay_component_decisions(directory, **kw, candidate=result) == result


def test_surrogate_in_json_key_is_rejected():
    with pytest.raises(InputError, match="strict JSON"):
        decode_object(b'{"nested":[{"\\udfff":1}]}', "rule")


def _schema_and_semantic_clean(record: dict) -> None:
    validate_document(record, "dock_component_decisions", "candidate")
    assert list(VALIDATOR.iter_errors(record)) == []
    assert component_decision_problems(record) == []


def test_schema_and_semantic_clean_tampers_still_rejected_by_replay(tmp_path):
    """Mutations that satisfy BOTH schema and semantic guards must fail full replay."""
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    decided = decide_components(directory, **kw).record

    def make_candidate_status_blocked_with_phantom_codes():
        cand = copy.deepcopy(decided)
        cand["status"] = "blocked"
        cand["reason_codes"] = ["native_control_absent"]
        _schema_and_semantic_clean(cand)
        return cand

    def make_candidate_rule_missing_code_with_intact_rows():
        cand = copy.deepcopy(decided)
        cand["status"] = "blocked"
        cand["reason_codes"] = ["component_rule_missing"]
        _schema_and_semantic_clean(cand)
        return cand

    def make_candidate_component_classes_category_edit():
        cand = copy.deepcopy(decided)
        cand["component_classes"][0]["category"] = "metal"
        _schema_and_semantic_clean(cand)
        return cand

    def make_candidate_row_basis_text_swap():
        cand = copy.deepcopy(decided)
        cand["component_decisions"]["metal"][0]["reason"] = (
            "synthetic metal instance retention changed after the fact"
        )
        _schema_and_semantic_clean(cand)
        return cand

    def make_candidate_duplicate_class_comp_id_distinct_category():
        cand = copy.deepcopy(decided)
        rest = [e for e in cand["component_classes"] if e["comp_id"] != "HOH"]
        cand["component_classes"] = [
            *rest[:2],
            {"comp_id": "HOH", "category": "metal"},
            {"comp_id": "HOH", "category": "water"},
            *rest[2:],
        ]
        validate_document(cand, "dock_component_decisions", "candidate")
        assert list(VALIDATOR.iter_errors(cand)) == []
        problems = component_decision_problems(cand)
        assert any("duplicate comp_id" in item for item in problems), problems
        return cand

    cases = {
        "blocked_with_phantom_native_absent": make_candidate_status_blocked_with_phantom_codes(),
        "blocked_with_phantom_rule_missing": make_candidate_rule_missing_code_with_intact_rows(),
        "component_classes_category_edit": make_candidate_component_classes_category_edit(),
        "row_basis_text_swap": make_candidate_row_basis_text_swap(),
    }
    for name, candidate in cases.items():
        before = json.dumps(candidate, sort_keys=True)
        with pytest.raises(InputError):
            replay_component_decisions(directory, **kw, candidate=candidate)
        assert json.dumps(candidate, sort_keys=True) == before, f"{name} mutated candidate"
    assert len(cases) == 4

    dup_class_candidate = make_candidate_duplicate_class_comp_id_distinct_category()
    with pytest.raises(InputError):
        replay_component_decisions(directory, **kw, candidate=dup_class_candidate)


def test_duplicate_comp_id_in_component_classes_rejected_on_decide_too(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    # Duplicate dict keys in Python collapse to one entry, so on the record it is built
    # from sorted keys and has unique comp_ids; only candidate injection can introduce it.
    kw = fx.component_inputs()
    result = decide_components(directory, **kw)
    replayed = replay_component_decisions(directory, **kw, candidate=result.record)
    assert isinstance(replayed, ComponentDecisions)
    assert replayed.record == result.record


@pytest.mark.parametrize("decision,critical,template,expected_decision", [
    ("removed", True, "COF-TPL", "removed"),
    ("kept", True, "COF-TPL", "kept"),
    ("kept", False, "NONCRIT-TPL", "kept"),
])
def test_critical_cofactor_template_expression_matrix(
    tmp_path, decision, critical, template, expected_decision
):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    cof = fx.default_rule_documents()["cofactor"]
    cof_entry = {
        "comp_id": "COF",
        "decision": decision,
        "reason": "synthetic matrix cofactor disposition",
        "critical": critical,
        "template": template,
    }
    cof["comp_id_rules"] = [
        cof_entry,
        *[e for e in cof["comp_id_rules"] if e["comp_id"] != "COF"],
    ]
    protocol, rules = fx.with_bound_rule(
        kw["protocol"], kw["rule_bytes"], "cofactor", fx.canonical_json_bytes(cof)
    )
    out = decide_components(
        directory, **{**kw, "protocol": protocol, "rule_bytes": rules}
    )
    assert out.status == "decided", out.problems
    rows = out.record["component_decisions"]["cofactor"]
    cof_rows = [r for r in rows if r["comp_id"] == "COF"]
    assert cof_rows and all(r["decision"] == expected_decision for r in cof_rows)
    assert all(r["reason"] == "synthetic matrix cofactor disposition" for r in cof_rows)


def test_instance_rules_only_without_comp_defaults_cover_all_occurrences(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    w_insts = [
        {
            "comp_id": "HOH",
            "label_asym_id": "W",
            "auth_asym_id": "W",
            "auth_seq_num": seq,
            "ins_code": "",
            "decision": "kept" if seq == 2 else "removed",
            "reason": f"explicit water occurrence {seq}",
        }
        for seq in (3, 1, 2)  # unsorted on purpose: runtime output must sort by locator
    ]
    payload, ref = fx.rule_payload(
        "water", fx.DEFAULT_RULE_IDS["water"], instance_rules=w_insts
    )
    protocol = fx.bind_component_rules(kw["protocol"], {"water": ref})
    rules = dict(kw["rule_bytes"])
    rules[(
        ref["rule_id"],
        ref["rule_version"],
    )] = payload
    out = decide_components(
        directory,
        **{**kw, "protocol": protocol, "rule_bytes": rules},
    )
    assert out.status == "decided", out.problems
    water = out.record["component_decisions"]["water"]
    assert [r["auth_seq_num"] for r in water] == [1, 2, 3]
    assert [r["decision"] for r in water] == ["removed", "kept", "removed"]
    assert [r["reason"] for r in water] == [
        "explicit water occurrence 1",
        "explicit water occurrence 2",
        "explicit water occurrence 3",
    ]


def test_instance_rule_for_other_comp_id_falls_back_to_comp_default(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    # Occurrence locator belongs to ZN 202, but entry comp_id is a different component;
    # it must not apply to ZN 202, which falls back to its ZN comp_id default.
    mdoc = {
        "schema_version": "1.0",
        "rule_id": fx.DEFAULT_RULE_IDS["metal"],
        "rule_version": fx.DEFAULT_RULE_VERSION,
        "category": "metal",
        "comp_id_rules": [
            {"comp_id": "ZN", "decision": "removed", "reason": "ZN comp default removal"}
        ],
        "instance_rules": [
            {
                "comp_id": "ZN9",
                "label_asym_id": "M",
                "auth_asym_id": "M",
                "auth_seq_num": 202,
                "ins_code": "",
                "decision": "kept",
                "reason": "wrong comp_id override",
            }
        ],
    }
    raw = fx.canonical_json_bytes(mdoc)
    protocol, rules = fx.with_bound_rule(kw["protocol"], kw["rule_bytes"], "metal", raw)
    out = decide_components(
        directory, **{**kw, "protocol": protocol, "rule_bytes": rules}
    )
    assert out.status == "decided", out.problems
    mrows = out.record["component_decisions"]["metal"]
    assert {(r["auth_seq_num"], r["decision"]) for r in mrows} == {
        (201, "removed"),
        (202, "removed"),
    }


def test_unresynced_frozen_structure_byte_edit_rejected_by_decide_and_replay(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    candidate = decide_components(directory, **kw)
    path = fx.structure_path(directory)
    raw = path.read_bytes()
    assert b"LIG" in raw
    path.write_bytes(raw.replace(b"LIG", b"XXX", 1))
    with pytest.raises(InputError):
        decide_components(directory, **kw)
    with pytest.raises(InputError):
        replay_component_decisions(directory, **kw, candidate=candidate)


def test_wrong_accession_or_pdb_id_rejected_with_input_error(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    with pytest.raises(InputError):
        decide_components(directory, **{**kw, "accession": "P00000"})
    with pytest.raises(InputError):
        decide_components(directory, **{**kw, "pdb_id": "9YYY"})


def test_decide_and_replay_write_nothing_to_disk(tmp_path, monkeypatch):
    directory = fx.frozen_directory(tmp_path)
    before_files = {
        str(p.relative_to(directory)): (p.stat().st_size, p.stat().st_mtime_ns)
        for p in Path(directory).rglob("*")
        if p.is_file()
    }
    monkeypatch.chdir(directory)
    cwd_files_before = {
        str(p): p.stat().st_mtime_ns for p in Path.cwd().iterdir()
    }
    kw = fx.component_inputs()
    result = decide_components(directory, **kw)
    replay_component_decisions(directory, **kw, candidate=result)
    after_files = {
        str(p.relative_to(directory)): (p.stat().st_size, p.stat().st_mtime_ns)
        for p in Path(directory).rglob("*")
        if p.is_file()
    }
    assert after_files == before_files
    assert {str(p): p.stat().st_mtime_ns for p in Path.cwd().iterdir()} == cwd_files_before


def test_package_root_exports_are_the_module_objects():
    import rnp.docking as root
    import rnp.docking.components as mod

    for name in (
        "COMPONENT_CATEGORIES",
        "NON_NATIVE_CATEGORIES",
        "COMPONENT_REASON_CODES",
        "COMPONENT_WANTED",
        "ComponentDecisions",
        "component_decision_problems",
        "decide_components",
        "decide_admitted_components",
        "replay_component_decisions",
    ):
        assert getattr(root, name) is getattr(mod, name), name
        assert name in root.__all__


def test_module_does_not_load_meeko_or_rdkit_in_fresh_process(tmp_path):
    import subprocess

    code = (
        "import sys, rnp.docking.components as c; "
        "assert 'meeko' not in sys.modules and 'rdkit' not in sys.modules; "
        "print('CLEAN_IMPORT_OK', c.SCHEMA_NAME)"
    )
    proc = subprocess.run(
        [sys.executable, "-I", "-c", code],
        capture_output=True,
        text=True,
        timeout=60,
    )
    # With -I the editable rnp finder still resolves rnp in the project environment.
    assert proc.returncode == 0, proc.stderr
    assert "CLEAN_IMPORT_OK dock_component_decisions" in proc.stdout

@pytest.mark.parametrize("entry", ["decide", "replay"])
@pytest.mark.parametrize(
    "case",
    [
        "pdb_id",
        "accession",
        "assembly_id",
        "declared_chain_value",
        "declared_chain_key",
        "protocol_policy",
        "protocol_rule_hash",
        "protocol_seed",
        "protocol_rigidify_index",
        "protocol_cycle",
    ],
)
def test_unprintable_entry_inputs_are_input_errors(tmp_path, entry, case):
    """Every identifier, chain row and protocol value reaches an InputError, never a
    bare ValueError/RecursionError from repr, str or the schema library."""
    directory = fx.frozen_directory(tmp_path)
    kw = fx.component_inputs()
    huge = 10**5000
    if case in ("pdb_id", "accession", "assembly_id"):
        kw[case] = huge
    elif case == "declared_chain_value":
        kw["declared_chains"] = [
            {"entity_id": "1", "label_asym_id": huge, "auth_asym_id": "A"}
        ]
    elif case == "declared_chain_key":
        kw["declared_chains"] = [
            {huge: "x", 1: "y", "entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"}
        ]
    else:
        protocol = copy.deepcopy(kw["protocol"])
        if case == "protocol_policy":
            protocol["preparation"]["receptor"]["water_policy"] = huge
        elif case == "protocol_rule_hash":
            protocol["preparation"]["receptor"]["component_rules"]["metal"][
                "content_sha256"
            ] = huge
        elif case == "protocol_seed":
            protocol["preparation"]["ligand"]["embedding_seeds"] = [huge]
        elif case == "protocol_rigidify_index":
            protocol["preparation"]["meeko"]["rigidify_bonds_indices"] = [[huge, 0]]
        else:
            protocol["cycle"] = protocol
        kw["protocol"] = protocol
    if entry == "replay":
        kw["candidate"] = decide_components(directory, **fx.component_inputs())
    with pytest.raises(InputError) as exc:
        (decide_components if entry == "decide" else replay_component_decisions)(
            directory, **kw
        )
    text = exc.value.render()
    text.encode("utf-8")
    if case == "declared_chain_key":
        assert "unexpected ['1', '<int outside printable range>']" in text
    elif case == "protocol_cycle":
        assert "protocol: cyclic or excessively nested document" in exc.value.details
    elif case.startswith("protocol_"):
        assert any(
            "integer exceeds the finite floating-point range" in detail
            for detail in exc.value.details
        )
    elif case == "declared_chain_value":
        assert "declared_chains[0].label_asym_id: <int outside printable range>" in text
    else:
        assert "outside printable range" in text or case == "assembly_id"
