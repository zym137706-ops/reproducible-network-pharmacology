"""Replay, tamper rejection, determinism and runtime guard tests for M3.4.4.

Replay recomputes residue decisions from the frozen acquisition, the locked protocol and
the exact bound rule bytes. Candidate content is never trusted, including Schema-valid
mutations, nested row edits, recursive mappings and oversized numeric values.
"""

from __future__ import annotations

import copy
import subprocess
import sys
from collections.abc import Mapping
from pathlib import Path
from types import MappingProxyType

import dock_residue_support as fx
import pytest

from rnp.config import validate_document
from rnp.docking.components import decide_components
from rnp.docking.residues import (
    ResidueDecisions,
    decide_residues,
    replay_residue_decisions,
    residue_decision_problems,
)
from rnp.errors import ConfigError, InputError

SCHEMA = "dock_residue_decisions"


def canonical(record: Mapping) -> bytes:
    return fx.canonical_json_bytes(record)


def replay(directory, candidate, inputs: dict | None = None) -> ResidueDecisions:
    kwargs = fx.default_inputs(directory) if inputs is None else copy.copy(inputs)
    kwargs["candidate"] = candidate
    return replay_residue_decisions(directory, **kwargs)


def assert_input_error(directory, candidate, inputs: dict | None = None) -> str:
    with pytest.raises(InputError) as caught:
        replay(directory, candidate, inputs)
    rendered = caught.value.render()
    rendered.encode("utf-8")
    return rendered


def freeze_mappings(value):
    if isinstance(value, Mapping):
        return MappingProxyType(
            {key: freeze_mappings(item) for key, item in value.items()}
        )
    if isinstance(value, list):
        return [freeze_mappings(item) for item in value]
    return value


def thaw_mappings(value):
    if isinstance(value, Mapping):
        return {key: thaw_mappings(item) for key, item in value.items()}
    if isinstance(value, list):
        return [thaw_mappings(item) for item in value]
    return value


def bind_document(protocol: dict, rules: dict, slot: str, document: dict) -> tuple[dict, dict]:
    raw = fx.canonical_json_bytes(document)
    return fx.with_bound_rule(protocol, rules, slot, raw)


def sync_component_candidate(directory, inputs: dict) -> dict:
    keys = (
        "pdb_id",
        "accession",
        "assembly_id",
        "receptor_id",
        "protocol",
        "rule_bytes",
        "component_classes",
        "control_comp_id",
        "control_label_asym_id",
    )
    component = decide_components(directory, **{key: inputs[key] for key in keys})
    inputs["component_candidate"] = copy.deepcopy(component.record)
    return inputs


def other_sha256(value: str) -> str:
    return "0" * 64 if value != "0" * 64 else "1" * 64


def decided_case(tmp_path) -> tuple[Path, dict, ResidueDecisions]:
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    expected = decide_residues(directory, **inputs)
    assert expected.status == "decided"
    validate_document(expected.record, SCHEMA, "test")
    assert residue_decision_problems(expected.record) == []
    return directory, inputs, expected


def missing_case(tmp_path) -> tuple[Path, dict, ResidueDecisions]:
    spec = fx.with_residue_changes(fx.BASE_SPEC, "A", 2, omit_atoms=("CB",))
    directory = fx.frozen_directory(tmp_path, spec)
    inputs = fx.default_inputs(directory)
    expected = decide_residues(directory, **inputs)
    assert expected.status == "blocked"
    assert expected.record["missing_atom_residues"]
    return directory, inputs, expected


def modified_case(tmp_path) -> tuple[Path, dict, ResidueDecisions]:
    spec = fx.with_residue_changes(
        fx.BASE_SPEC,
        "A",
        2,
        comp_id="MSE",
        extra_atoms=(("CB", "C"), ("SE", "SE")),
    )
    directory = fx.frozen_directory(tmp_path, spec)
    inputs = fx.default_inputs(directory)
    expected = decide_residues(directory, **inputs)
    assert expected.status == "blocked"
    assert expected.record["nonstandard_residue_decisions"]
    return directory, inputs, expected


def blocked_case(tmp_path, case: str) -> tuple[Path, dict, ResidueDecisions]:
    if case == "missing-atom":
        return missing_case(tmp_path)
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    if case == "altloc-rule-missing":
        ref = inputs["protocol"]["preparation"]["receptor"]["alternate_location_rule"]
        del inputs["rule_bytes"][(ref["rule_id"], ref["rule_version"])]
    elif case == "cofactor-template":
        rules = fx.rule_bytes()
        component = fx.component_rule_documents()["cofactor"]
        entry = next(row for row in component["comp_id_rules"] if row["comp_id"] == "COF")
        entry["critical"] = False
        entry["template"] = None
        protocol, rules = bind_document(inputs["protocol"], rules, "cofactor", component)
        inputs["protocol"] = protocol
        inputs["rule_bytes"] = rules
        sync_component_candidate(directory, inputs)
    elif case == "upstream-component-blocked":
        ref = inputs["protocol"]["preparation"]["receptor"]["component_rules"]["cofactor"]
        del inputs["rule_bytes"][(ref["rule_id"], ref["rule_version"])]
        sync_component_candidate(directory, inputs)
    else:
        raise AssertionError(case)
    expected = decide_residues(directory, **inputs)
    assert expected.status == "blocked"
    return directory, inputs, expected


# --- happy and blocked round trips -------------------------------------------------------------
CANDIDATE_FACTORIES = [
    pytest.param(lambda record, result: dict(record), id="dict-copy"),
    pytest.param(lambda record, result: copy.deepcopy(record), id="deepcopy"),
    pytest.param(
        lambda record, result: copy.deepcopy(result),
        id="residue-decisions-object",
    ),
    pytest.param(
        lambda record, result: ResidueDecisions(copy.deepcopy(record), result.problems),
        id="reconstructed-object",
    ),
]


@pytest.mark.parametrize("factory", CANDIDATE_FACTORIES)
def test_replay_accepts_decided_candidate_and_returns_fresh_result(tmp_path, factory):
    directory, inputs, expected = decided_case(tmp_path)
    candidate = factory(copy.deepcopy(expected.record), expected)
    candidate_record = (
        candidate.record if isinstance(candidate, ResidueDecisions) else candidate
    )
    before = canonical(candidate_record)
    replayed = replay(directory, candidate, inputs)
    assert isinstance(replayed, ResidueDecisions)
    assert replayed is not candidate
    assert replayed.record is not expected.record
    assert replayed.record is not candidate_record
    assert canonical(replayed.record) == canonical(expected.record)
    assert canonical(candidate_record) == before
    assert replayed.status == "decided"
    assert replayed.problems == ()
    validate_document(replayed.record, SCHEMA, "test")
    assert residue_decision_problems(replayed.record) == []


@pytest.mark.parametrize(
    "case",
    [
        "missing-atom",
        "altloc-rule-missing",
        "cofactor-template",
        "upstream-component-blocked",
    ],
)
@pytest.mark.parametrize("as_object", [False, True], ids=["record", "object"])
def test_replay_round_trips_original_blocked_candidates(tmp_path, case, as_object):
    directory, inputs, expected = blocked_case(tmp_path, case)
    assert expected.status == "blocked"
    assert expected.problems
    validate_document(expected.record, SCHEMA, "test")
    assert residue_decision_problems(expected.record) == []
    candidate = copy.deepcopy(expected) if as_object else copy.deepcopy(expected.record)
    replayed = replay(directory, candidate, inputs)
    assert isinstance(replayed, ResidueDecisions)
    assert replayed is not candidate
    assert replayed.record is not expected.record
    assert replayed.status == "blocked"
    assert replayed.problems == expected.problems
    assert canonical(replayed.record) == canonical(expected.record)


# --- top-level and nested field tampering ------------------------------------------------------
def _case_record(tmp_path, kind: str) -> tuple[Path, dict, dict]:
    if kind == "decided":
        directory, inputs, result = decided_case(tmp_path)
    elif kind == "missing":
        directory, inputs, result = missing_case(tmp_path)
    elif kind == "mse":
        directory, inputs, result = modified_case(tmp_path)
    else:
        raise AssertionError(kind)
    return directory, inputs, copy.deepcopy(result.record)


TAMPER_CASES = [
    pytest.param(
        "decided",
        lambda r: r.__setitem__("schema_version", "2.0"),
        False,
        None,
        id="top-schema-version",
    ),
    pytest.param(
        "decided",
        lambda r: r.__setitem__("receptor_id", "REC-ffffffffffff"),
        True,
        True,
        id="top-receptor-id",
    ),
    pytest.param(
        "decided",
        lambda r: r.__setitem__("pdb_id", "8ZZZ"),
        True,
        True,
        id="top-pdb-id",
    ),
    pytest.param(
        "decided",
        lambda r: r.__setitem__("assembly_id", "2"),
        True,
        True,
        id="top-assembly-id",
    ),
    pytest.param(
        "decided",
        lambda r: r.__setitem__("protocol_id", "PROT-" + "0" * 64),
        True,
        True,
        id="top-protocol-id",
    ),
    pytest.param(
        "decided",
        lambda r: r.update(
            {
                "status": "blocked",
                "reason_codes": ["unresolved_alternate_conformer"],
            }
        ),
        True,
        True,
        id="top-status-phantom-code",
    ),
    pytest.param(
        "decided",
        lambda r: r["source"].__setitem__(
            "acquisition_record_sha256",
            other_sha256(r["source"]["acquisition_record_sha256"]),
        ),
        True,
        True,
        id="top-source",
    ),
    pytest.param(
        "decided",
        lambda r: r["retained_protein_chains"][1].__setitem__("auth_asym_id", "Z"),
        True,
        True,
        id="top-retained-protein-chains",
    ),
    pytest.param(
        "decided",
        lambda r: r["component_decisions"]["water"][0].__setitem__(
            "reason", "tampered synthetic water reason"
        ),
        True,
        True,
        id="top-component-decisions-inner-row",
    ),
    pytest.param(
        "decided",
        lambda r: r["rule_references"]["protonation"].__setitem__(
            "content_sha256",
            other_sha256(r["rule_references"]["protonation"]["content_sha256"]),
        ),
        True,
        True,
        id="top-rule-references-hash",
    ),
    pytest.param(
        "decided",
        lambda r: r["alternate_conformer_decisions"][0].__setitem__(
            "basis", "tampered alternate-location basis"
        ),
        True,
        True,
        id="top-alternate-conformer-decisions",
    ),
    pytest.param(
        "missing",
        lambda r: r.__setitem__("missing_atom_residues", []),
        True,
        True,
        id="top-missing-atom-residues",
    ),
    pytest.param(
        "mse",
        lambda r: r.__setitem__("nonstandard_residue_decisions", []),
        True,
        True,
        id="top-nonstandard-residue-decisions",
    ),
    pytest.param(
        "decided",
        lambda r: r["protonation_assignments"][0].__setitem__("template", "ALA-X"),
        True,
        True,
        id="top-protonation-assignments",
    ),
    pytest.param(
        "decided",
        lambda r: r["cofactor_templates"][0].__setitem__("template", "COF-X"),
        True,
        True,
        id="top-cofactor-templates",
    ),
    pytest.param(
        "decided",
        lambda r: r.__setitem__("reason_codes", ["unresolved_alternate_conformer"]),
        False,
        None,
        id="top-reason-codes",
    ),
    pytest.param(
        "decided",
        lambda r: r.__setitem__("extra", 1),
        False,
        None,
        id="top-extra-key",
    ),
    pytest.param(
        "decided",
        lambda r: r["alternate_conformer_decisions"][0].__setitem__(
            "selected_altloc", "B"
        ),
        True,
        True,
        id="nested-selected-altloc",
    ),
    pytest.param(
        "decided",
        lambda r: (
            r["alternate_conformer_decisions"][0].update(
                {"selection": "unresolved", "selected_altloc": None}
            ),
            r.update(
                {
                    "status": "blocked",
                    "reason_codes": ["unresolved_alternate_conformer"],
                }
            ),
        ),
        True,
        True,
        id="nested-altloc-selection-decision",
    ),
    pytest.param(
        "decided",
        lambda r: r["alternate_conformer_decisions"][0].__setitem__(
            "basis", "tampered basis text"
        ),
        True,
        True,
        id="nested-basis",
    ),
    pytest.param(
        "decided",
        lambda r: r["protonation_assignments"][0].__setitem__("template", "ALA-ALT"),
        True,
        True,
        id="nested-template",
    ),
    pytest.param(
        "decided",
        lambda r: r["protonation_assignments"][0].__setitem__(
            "basis", "tampered protonation basis"
        ),
        True,
        True,
        id="nested-protonation-basis",
    ),
    pytest.param(
        "decided",
        lambda r: (
            r["cofactor_templates"][0].update({"decision": "blocked", "template": None}),
            r.update(
                {
                    "status": "blocked",
                    "reason_codes": ["cofactor_template_unavailable"],
                }
            ),
        ),
        True,
        True,
        id="nested-cofactor-decision",
    ),
    pytest.param(
        "decided",
        lambda r: r["cofactor_templates"][0]["rule"].__setitem__(
            "content_sha256",
            other_sha256(r["cofactor_templates"][0]["rule"]["content_sha256"]),
        ),
        True,
        True,
        id="nested-cofactor-rule-hash",
    ),
    pytest.param(
        "missing",
        lambda r: r["missing_atom_residues"][0].__setitem__("missing_atoms", ["OH"]),
        True,
        True,
        id="nested-missing-atoms",
    ),
    pytest.param(
        "missing",
        lambda r: r["missing_atom_residues"][0].__setitem__("decision", "retained"),
        True,
        True,
        id="nested-missing-decision",
    ),
    pytest.param(
        "missing",
        lambda r: r["missing_atom_residues"][0].__setitem__(
            "reason", "tampered missing-atom reason"
        ),
        True,
        True,
        id="nested-reason",
    ),
    pytest.param(
        "mse",
        lambda r: r["nonstandard_residue_decisions"][0].update(
            {"decision": "templated", "template": "MSE-T"}
        ),
        True,
        True,
        id="nested-nonstandard-decision-template",
    ),
    pytest.param(
        "mse",
        lambda r: r["nonstandard_residue_decisions"][0].__setitem__(
            "basis", "tampered nonstandard basis"
        ),
        True,
        True,
        id="nested-nonstandard-basis",
    ),
    pytest.param(
        "decided",
        lambda r: r.update(
            {
                "status": "blocked",
                "reason_codes": [
                    "unresolved_alternate_conformer",
                    "cofactor_template_unavailable",
                ],
            }
        ),
        True,
        False,
        id="nested-reason-codes-order",
    ),
    pytest.param(
        "decided",
        lambda r: r["component_decisions"]["water"][0].__setitem__(
            "decision", "kept"
        ),
        True,
        True,
        id="component-inner-decision",
    ),
]


@pytest.mark.parametrize(
    ("kind", "mutate", "schema_valid", "semantic_clean"),
    TAMPER_CASES,
)
def test_replay_rejects_tampered_record(
    tmp_path, kind, mutate, schema_valid, semantic_clean
):
    directory, inputs, candidate = _case_record(tmp_path, kind)
    mutate(candidate)
    before = copy.deepcopy(candidate)
    if schema_valid:
        validate_document(candidate, SCHEMA, "candidate")
        problems = residue_decision_problems(candidate)
        if semantic_clean:
            assert problems == []
        else:
            assert problems
    else:
        with pytest.raises(ConfigError):
            validate_document(candidate, SCHEMA, "candidate")
    rendered = assert_input_error(directory, candidate, inputs)
    assert rendered
    assert candidate == before


# --- non-JSON numbers and oversized values -----------------------------------------------------
@pytest.mark.parametrize(
    "value",
    [float("nan"), float("inf"), float("-inf"), 10**5000],
    ids=["nan", "infinity", "negative-infinity", "huge-int"],
)
def test_replay_rejects_non_json_or_oversized_numeric_record_value(tmp_path, value):
    directory, inputs, expected = decided_case(tmp_path)
    candidate = copy.deepcopy(expected.record)
    candidate["component_decisions"]["water"][0]["auth_seq_num"] = value
    rendered = assert_input_error(directory, candidate, inputs)
    assert "component_decisions" in rendered
    assert "auth_seq_num" in rendered


def test_replay_rejects_huge_integer_in_reason_codes_with_utf8_render(tmp_path):
    directory, inputs, expected = decided_case(tmp_path)
    candidate = copy.deepcopy(expected.record)
    candidate["reason_codes"] = [10**5000]
    rendered = assert_input_error(directory, candidate, inputs)
    assert "reason_codes[0]" in rendered


# --- recursive, cyclic and malformed candidates ------------------------------------------------
@pytest.mark.parametrize("case", ["cycle", "deep-extra", "deep-status"])
def test_replay_rejects_cyclic_or_excessively_nested_candidate(tmp_path, case):
    directory, inputs, expected = decided_case(tmp_path)
    candidate = copy.deepcopy(expected.record)
    if case == "cycle":
        candidate["extra"] = candidate
    else:
        value = []
        for _ in range(sys.getrecursionlimit() + 1):
            value = [value]
        candidate["status" if case == "deep-status" else "extra"] = value
    with pytest.raises(InputError) as caught:
        replay(directory, candidate, inputs)
    caught.value.render().encode("utf-8")
    assert "candidate" in caught.value.render()


@pytest.mark.parametrize(
    "candidate",
    [None, [1], "str", 42],
    ids=["none", "list", "string", "int"],
)
def test_replay_rejects_non_mapping_candidates(tmp_path, candidate):
    directory, inputs, _ = decided_case(tmp_path)
    with pytest.raises(InputError):
        replay(directory, candidate, inputs)


@pytest.mark.parametrize(
    "key",
    ["status", "source", "component_decisions", "reason_codes"],
)
def test_replay_rejects_candidate_missing_a_top_level_field(tmp_path, key):
    directory, inputs, expected = decided_case(tmp_path)
    candidate = copy.deepcopy(expected.record)
    del candidate[key]
    rendered = assert_input_error(directory, candidate, inputs)
    assert key in rendered


# --- ResidueDecisions object integrity ---------------------------------------------------------
@pytest.mark.parametrize(
    "problems",
    [("forged",), ["forged"]],
    ids=["tuple-forged", "list-not-tuple"],
)
def test_replay_rejects_residue_decisions_with_forged_problems(tmp_path, problems):
    directory, inputs, expected = decided_case(tmp_path)
    candidate = ResidueDecisions(copy.deepcopy(expected.record), problems)
    rendered = assert_input_error(directory, candidate, inputs)
    assert "problems" in rendered or "forged" in rendered


@pytest.mark.parametrize("mode", ["missing-status", "empty-record"])
def test_replay_rejects_residue_decisions_record_losing_structure(tmp_path, mode):
    directory, inputs, expected = decided_case(tmp_path)
    candidate = ResidueDecisions(copy.deepcopy(expected.record), ())
    if mode == "missing-status":
        del candidate.record["status"]
    else:
        candidate.record.clear()
    with pytest.raises(InputError):
        replay(directory, candidate, inputs)
    clean = replay(directory, copy.deepcopy(expected.record), inputs)
    assert canonical(clean.record) == canonical(expected.record)


def test_replay_rejects_in_place_mutated_residue_decisions_record(tmp_path):
    directory, inputs, expected = decided_case(tmp_path)
    candidate = decide_residues(directory, **inputs)
    candidate.record["assembly_id"] = "2"
    rendered = assert_input_error(directory, candidate, inputs)
    assert "assembly_id" in rendered
    fresh = decide_residues(directory, **inputs)
    assert canonical(fresh.record) == canonical(expected.record)
    assert fresh.status == "decided"


# --- read-only mappings ------------------------------------------------------------------------
@pytest.mark.parametrize("blocked", [False, True])
def test_replay_accepts_read_only_nested_mappings_without_mutating_candidate(
    tmp_path, blocked
):
    if blocked:
        directory, inputs, expected = missing_case(tmp_path)
        row_path = ("missing_atom_residues", 0)
    else:
        directory, inputs, expected = decided_case(tmp_path)
        row_path = ("alternate_conformer_decisions", 0)
    candidate = freeze_mappings(copy.deepcopy(expected.record))
    row = candidate[row_path[0]][row_path[1]]
    assert isinstance(candidate, MappingProxyType)
    assert isinstance(row, MappingProxyType)
    before = thaw_mappings(candidate)
    replayed = replay(directory, candidate, inputs)
    assert isinstance(replayed, ResidueDecisions)
    assert canonical(replayed.record) == canonical(expected.record)
    assert thaw_mappings(candidate) == before
    with pytest.raises(TypeError):
        row["basis"] = "forged reason"


# --- cross-input consistency, bool/int distinction and determinism -----------------------------
@pytest.mark.parametrize("value", [0, 1])
def test_replay_distinguishes_boolean_from_integer(tmp_path, value):
    directory, inputs, expected = decided_case(tmp_path)
    candidate = copy.deepcopy(expected.record)
    candidate["source"]["requires_symmetry_expansion"] = value
    rendered = assert_input_error(directory, candidate, inputs)
    assert "requires_symmetry_expansion" in rendered


def test_replay_accepts_extra_rule_bytes_key_consistent_with_decide(tmp_path):
    directory, inputs, expected = decided_case(tmp_path)
    extra_rules = dict(inputs["rule_bytes"])
    extra_rules[("synthetic-unused-rule", "2000.1-synthetic")] = b'{"unused":true}'
    extra_inputs = {**inputs, "rule_bytes": extra_rules}
    still_expected = decide_residues(directory, **extra_inputs)
    assert canonical(still_expected.record) == canonical(expected.record)
    replayed = replay(directory, copy.deepcopy(expected.record), extra_inputs)
    assert canonical(replayed.record) == canonical(expected.record)


def test_replay_rejects_candidate_under_different_bound_rule_bytes(tmp_path):
    directory, inputs, expected = decided_case(tmp_path)
    protocol = inputs["protocol"]
    rules = fx.rule_bytes()
    altloc = fx.residue_rule_documents()["alternate_location"]
    altloc["instance_rules"][0]["selected_altloc"] = "B"
    protocol, rules = bind_document(protocol, rules, "alternate_location", altloc)
    alternate_inputs = {**inputs, "protocol": protocol, "rule_bytes": rules}
    sync_component_candidate(directory, alternate_inputs)
    alternate = decide_residues(directory, **alternate_inputs)
    assert alternate.status == "decided"
    assert canonical(alternate.record) != canonical(expected.record)
    rendered = assert_input_error(
        directory, copy.deepcopy(expected.record), alternate_inputs
    )
    assert rendered


def test_decide_and_replay_are_deterministic_across_fresh_calls(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    first = decide_residues(directory, **fx.default_inputs(directory))
    second = decide_residues(directory, **fx.default_inputs(directory))
    assert first.status == second.status == "decided"
    assert canonical(first.record) == canonical(second.record)
    assert first.problems == second.problems == ()
    replayed = replay(directory, copy.deepcopy(second.record))
    assert canonical(replayed.record) == canonical(first.record)


# --- disk-write and optional-dependency isolation ----------------------------------------------
def test_decide_and_replay_write_nothing_to_disk(tmp_path, monkeypatch):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    monkeypatch.chdir(directory)
    before_files = {
        str(path.relative_to(directory)): (
            path.stat().st_size,
            path.stat().st_mtime_ns,
        )
        for path in directory.rglob("*")
        if path.is_file()
    }
    cwd_before = {str(path): path.stat().st_mtime_ns for path in Path.cwd().iterdir()}

    def forbidden_write(*args, **kwargs):
        raise AssertionError("residue decisions unexpectedly wrote to disk")

    monkeypatch.setattr(Path, "write_bytes", forbidden_write)
    monkeypatch.setattr(Path, "write_text", forbidden_write)
    result = decide_residues(directory, **inputs)
    replayed = replay_residue_decisions(
        directory, **inputs, candidate=result
    )
    assert replayed.status == result.status == "decided"
    after_files = {
        str(path.relative_to(directory)): (
            path.stat().st_size,
            path.stat().st_mtime_ns,
        )
        for path in directory.rglob("*")
        if path.is_file()
    }
    assert after_files == before_files
    assert {str(path): path.stat().st_mtime_ns for path in Path.cwd().iterdir()} == (
        cwd_before
    )


def test_module_imports_do_not_load_meeko_or_rdkit_in_a_fresh_process():
    code = (
        "import sys, rnp.docking, rnp.docking.residues; "
        "assert 'meeko' not in sys.modules and 'rdkit' not in sys.modules; "
        "print('CLEAN_IMPORT_OK')"
    )
    proc = subprocess.run(
        [sys.executable, "-I", "-c", code],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert proc.returncode == 0, proc.stderr
    assert "CLEAN_IMPORT_OK" in proc.stdout
