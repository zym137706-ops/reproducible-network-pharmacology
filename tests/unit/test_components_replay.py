"""Replay, tamper rejection and G10-admission tests for M3.4.3 component decisions.

Every fixture is synthetic. Replay recomputes the expected record from the frozen structure,
protocol and bound offline rule bytes, and compares the candidate leaf by leaf without trusting
any candidate self-check.
"""

from __future__ import annotations

import copy
import json
from dataclasses import replace
from unittest.mock import Mock

import pytest
from dock_components_support import (
    ACCESSION,
    ASSEMBLY_ID,
    COMPONENT_BASE,
    CONTROL_COMP_ID,
    CONTROL_LABEL_ASYM_ID,
    DEFAULT_RULE_IDS,
    DEFAULT_RULE_VERSION,
    PDB_ID,
    RECEPTOR_ID,
    bind_component_rules,
    canonical_json_bytes,
    component_inputs,
    component_protocol,
    frozen_directory,
    rule_bytes,
    rule_payload,
    set_policy,
)

from rnp.config import validate_document
from rnp.docking.admission import G10Admission
from rnp.docking.components import (
    SCHEMA_NAME,
    ComponentDecisions,
    component_decision_problems,
    decide_admitted_components,
    decide_components,
    replay_component_decisions,
)
from rnp.errors import ConfigError, InputError

PAIR_ID = "PAIR-0123456789ab"


def canonical(record: dict) -> bytes:
    return canonical_json_bytes(record)


def guard_canonical(record: dict) -> bytes:
    return json.dumps(
        record,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=True,
    ).encode()


def decide(directory, **overrides):
    kwargs = component_inputs()
    kwargs.update(overrides)
    return decide_components(directory, **kwargs)


def replay(directory, candidate, **overrides):
    kwargs = component_inputs()
    kwargs.update(overrides)
    return replay_component_decisions(directory, candidate=candidate, **kwargs)


def assert_input_error(directory, candidate, **overrides) -> str:
    with pytest.raises(InputError) as caught:
        replay(directory, candidate, **overrides)
    return "\n".join([caught.value.message, *caught.value.details])


def admitted_kwargs() -> dict:
    inputs = component_inputs()
    return {
        "pair_id": PAIR_ID,
        "receptor_id": RECEPTOR_ID,
        "protocol": inputs["protocol"],
        "rule_bytes": inputs["rule_bytes"],
        "component_classes": inputs["component_classes"],
    }


def _blocked_cofactor_inputs() -> dict:
    raw, ref = rule_payload(
        "cofactor",
        DEFAULT_RULE_IDS["cofactor"],
        comp_id_rules=[
            {
                "comp_id": "COF",
                "decision": "kept",
                "reason": "synthetic critical cofactor kept",
                "critical": True,
                "template": None,
            },
            {
                "comp_id": "FAD",
                "decision": "kept",
                "reason": "synthetic optional cofactor kept",
                "critical": False,
                "template": None,
            },
        ],
    )
    protocol = bind_component_rules(component_protocol(), {"cofactor": ref})
    rules = rule_bytes()
    rules[(ref["rule_id"], ref["rule_version"])] = raw
    inputs = component_inputs()
    inputs["protocol"] = protocol
    inputs["rule_bytes"] = rules
    return inputs


def _hash_mismatch_inputs() -> dict:
    raw, _ = rule_payload(
        "metal",
        DEFAULT_RULE_IDS["metal"],
        comp_id_rules=[
            {"comp_id": "ZN", "decision": "kept", "reason": "tampered metal rule"}
        ],
    )
    rules = rule_bytes()
    rules[(DEFAULT_RULE_IDS["metal"], DEFAULT_RULE_VERSION)] = raw
    inputs = component_inputs()
    inputs["rule_bytes"] = rules
    return inputs


@pytest.fixture
def decided_case(tmp_path):
    directory = frozen_directory(tmp_path)
    inputs = component_inputs()
    result = decide_components(directory, **inputs)
    assert result.status == "decided"
    assert result.problems == ()
    validate_document(result.record, SCHEMA_NAME, "test")
    assert component_decision_problems(result.record) == []
    return directory, inputs, copy.deepcopy(result.record)


# --- happy round trips --------------------------------------------------------------------------
CANDIDATE_FACTORIES = [
    pytest.param(lambda record, result: dict(record), id="dict-copy"),
    pytest.param(lambda record, result: copy.deepcopy(record), id="deepcopy"),
    pytest.param(
        lambda record, result: copy.deepcopy(result), id="component-decisions-object"
    ),
    pytest.param(
        lambda record, result: ComponentDecisions(copy.deepcopy(record), result.problems),
        id="reconstructed-object",
    ),
]


@pytest.mark.parametrize("factory", CANDIDATE_FACTORIES)
def test_replay_accepts_decided_candidate_and_returns_fresh_result(tmp_path, factory):
    directory = frozen_directory(tmp_path)
    inputs = component_inputs()
    expected = decide_components(directory, **inputs)
    candidate = factory(copy.deepcopy(expected.record), expected)
    candidate_record = (
        candidate.record if isinstance(candidate, ComponentDecisions) else candidate
    )
    before = canonical(candidate_record)
    replayed = replay(directory, candidate, **inputs)
    assert isinstance(replayed, ComponentDecisions)
    assert replayed is not candidate
    assert replayed.record is not expected.record
    assert replayed.record is not candidate_record
    assert canonical(replayed.record) == canonical(expected.record)
    assert canonical(candidate_record) == before
    assert replayed.status == "decided"
    assert replayed.problems == ()
    validate_document(replayed.record, SCHEMA_NAME, "test")
    assert component_decision_problems(replayed.record) == []


@pytest.mark.parametrize("case", ["critical-cofactor", "rule-hash-mismatch"])
def test_replay_round_trips_blocked_records(tmp_path, case):
    directory = frozen_directory(tmp_path)
    inputs = (
        _blocked_cofactor_inputs()
        if case == "critical-cofactor"
        else _hash_mismatch_inputs()
    )
    expected = decide_components(directory, **inputs)
    assert expected.status == "blocked"
    assert expected.problems
    validate_document(expected.record, SCHEMA_NAME, "test")
    assert component_decision_problems(expected.record) == []
    if case == "critical-cofactor":
        assert expected.record["reason_codes"] == [
            "component_decision_blocked",
            "critical_cofactor_unexpressed",
        ]
    else:
        assert expected.record["reason_codes"] == [
            "component_decision_blocked",
            "component_rule_hash_mismatch",
        ]
    candidates = [
        copy.deepcopy(expected.record),
        copy.deepcopy(expected),
    ]
    for candidate in candidates:
        replayed = replay(directory, candidate, **inputs)
        assert isinstance(replayed, ComponentDecisions)
        assert replayed.status == "blocked"
        assert replayed.problems == expected.problems
        assert canonical(replayed.record) == canonical(expected.record)
        assert replayed.record is not expected.record


# --- tamper rejection: schema-valid / semantic-valid seams --------------------------------------
def test_replay_rejects_flipped_explicit_row_passing_schema_and_semantics(decided_case):
    directory, inputs, baseline = decided_case
    candidate = copy.deepcopy(baseline)
    row = candidate["component_decisions"]["water"][0]
    assert row["policy"] == "explicit_per_component"
    assert row["decision"] == "removed"
    row["decision"] = "kept"
    assert canonical(candidate) != canonical(baseline)
    validate_document(candidate, SCHEMA_NAME, "test")
    assert component_decision_problems(candidate) == []
    rendered = assert_input_error(directory, candidate, **inputs)
    assert "water" in rendered


def test_replay_rejects_changed_reason_passing_schema_and_semantics(decided_case):
    directory, inputs, baseline = decided_case
    candidate = copy.deepcopy(baseline)
    candidate["component_decisions"]["water"][0]["reason"] = (
        "different synthetic water reason"
    )
    assert canonical(candidate) != canonical(baseline)
    validate_document(candidate, SCHEMA_NAME, "test")
    assert component_decision_problems(candidate) == []
    rendered = assert_input_error(directory, candidate, **inputs)
    assert "reason" in rendered


def test_replay_rejects_blocked_native_control_passing_schema_and_semantics(
    decided_case,
):
    directory, inputs, baseline = decided_case
    candidate = copy.deepcopy(baseline)
    candidate["component_decisions"]["native_control"][0]["decision"] = "blocked"
    candidate["status"] = "blocked"
    candidate["reason_codes"] = ["component_decision_blocked"]
    assert canonical(candidate) != canonical(baseline)
    validate_document(candidate, SCHEMA_NAME, "test")
    assert component_decision_problems(candidate) == []
    rendered = assert_input_error(directory, candidate, **inputs)
    assert "native_control" in rendered


def test_replay_rejects_fake_non_native_row_carrying_native_control_target(decided_case):
    directory, inputs, baseline = decided_case
    candidate = copy.deepcopy(baseline)
    fake = {
        "comp_id": "LIG",
        "label_asym_id": "L",
        "auth_asym_id": "C",
        "auth_seq_num": 501,
        "ins_code": "",
        "decision": "removed",
        "reason": "synthetic duplicate native control as ligand",
        "policy": "explicit_per_component",
        "rule": copy.deepcopy(candidate["component_decisions"]["other_ligand"][0]["rule"]),
    }
    candidate["component_decisions"]["other_ligand"].insert(0, fake)
    assert canonical(candidate) != canonical(baseline)
    validate_document(candidate, SCHEMA_NAME, "test")
    assert component_decision_problems(candidate) != []
    rendered = assert_input_error(directory, candidate, **inputs)
    assert rendered


# --- tamper rejection: parametrized mutations ---------------------------------------------------
def _swap_water_rows(record: dict) -> None:
    water = record["component_decisions"]["water"]
    water[0], water[1] = water[1], water[0]


def _append_duplicate_water_row(record: dict) -> None:
    water = record["component_decisions"]["water"]
    water.append(copy.deepcopy(water[0]))


def _append_same_locator_different_decision(record: dict) -> None:
    water = record["component_decisions"]["water"]
    duplicate = copy.deepcopy(water[0])
    duplicate["decision"] = "kept"
    duplicate["reason"] = "synthetic duplicate occurrence decision"
    water.append(duplicate)


def _move_native_row_to_other_ligand(record: dict) -> None:
    native = record["component_decisions"]["native_control"].pop(0)
    record["component_decisions"]["other_ligand"].append(native)


def _set_rule_sha(record: dict) -> None:
    rule = record["component_decisions"]["water"][0]["rule"]
    rule["content_sha256"] = "0" * 64 if rule["content_sha256"] != "0" * 64 else "1" * 64


def _set_protocol_id(record: dict) -> None:
    current = record["protocol_id"]
    record["protocol_id"] = (
        "PROT-" + "0" * 64 if current != "PROT-" + "0" * 64 else "PROT-" + "1" * 64
    )


def _set_source_sha(record: dict, *keys: str) -> None:
    node = record["source"]
    for key in keys[:-1]:
        node = node[key]
    current = node[keys[-1]]
    node[keys[-1]] = "0" * 64 if current != "0" * 64 else "1" * 64


TAMPER_CASES = [
    pytest.param(
        lambda record: record["component_decisions"]["water"].pop(0),
        True,
        True,
        id="omit-water-row",
    ),
    pytest.param(
        _append_duplicate_water_row,
        False,
        None,
        id="duplicate-water-row-exact",
    ),
    pytest.param(
        _append_same_locator_different_decision,
        True,
        False,
        id="duplicate-water-locator-different-decision",
    ),
    pytest.param(
        _move_native_row_to_other_ligand,
        False,
        None,
        id="move-native-row-raw",
    ),
    pytest.param(
        lambda record: record["component_decisions"]["native_control"][0].__setitem__(
            "decision", "kept"
        ),
        False,
        None,
        id="native-decision-kept",
    ),
    pytest.param(
        lambda record: record["component_decisions"]["native_control"][0].__setitem__(
            "policy", "retain_all"
        ),
        False,
        None,
        id="native-policy-retain-all",
    ),
    pytest.param(
        lambda record: record["component_decisions"]["native_control"][0].__setitem__(
            "rule", copy.deepcopy(record["component_decisions"]["water"][0]["rule"])
        ),
        False,
        None,
        id="native-rule-ref",
    ),
    pytest.param(
        lambda record: record["component_decisions"]["water"][0].__setitem__("rule", None),
        False,
        None,
        id="explicit-row-rule-null",
    ),
    pytest.param(
        lambda record: record["component_decisions"]["other_ligand"][0].__setitem__(
            "rule", copy.deepcopy(record["component_decisions"]["water"][0]["rule"])
        ),
        True,
        True,
        id="other-ligand-row-rule-other-ref",
    ),
    pytest.param(
        _set_rule_sha,
        True,
        True,
        id="water-rule-sha-zeros",
    ),
    pytest.param(
        lambda record: record["component_decisions"]["water"][0]["rule"].__setitem__(
            "rule_id", "synthetic-other-water"
        ),
        True,
        True,
        id="water-rule-id-other",
    ),
    pytest.param(
        lambda record: record["component_decisions"]["water"][0]["rule"].__setitem__(
            "rule_version", "2000.2-synthetic"
        ),
        True,
        True,
        id="water-rule-version-other",
    ),
    pytest.param(
        _set_protocol_id,
        True,
        True,
        id="protocol-id-other",
    ),
    pytest.param(
        lambda record: record.__setitem__("assembly_id", "2"),
        True,
        True,
        id="assembly-id-two",
    ),
    pytest.param(
        lambda record: _set_source_sha(record, "acquisition_record_sha256"),
        True,
        True,
        id="acquisition-record-sha-other",
    ),
    pytest.param(
        lambda record: _set_source_sha(record, "structure_file", "sha256"),
        True,
        True,
        id="structure-sha-other",
    ),
    pytest.param(
        lambda record: record["native_control_target"].__setitem__("comp_id", "HOH"),
        True,
        False,
        id="native-target-comp-other",
    ),
    pytest.param(
        lambda record: record["native_control_target"].__setitem__("label_asym_id", "L2"),
        True,
        False,
        id="native-target-label-other",
    ),
    pytest.param(_swap_water_rows, True, False, id="reorder-water-rows"),
    pytest.param(
        lambda record: record.__setitem__("extra", 1),
        False,
        None,
        id="extra-top-level-key",
    ),
    pytest.param(
        lambda record: record.__setitem__("status", "prepared"),
        False,
        None,
        id="status-prepared",
    ),
]


@pytest.mark.parametrize(
    ("mutate", "schema_valid", "semantic_clean"), TAMPER_CASES
)
def test_replay_rejects_tampered_decided_record(
    decided_case, mutate, schema_valid, semantic_clean
):
    directory, inputs, baseline = decided_case
    candidate = copy.deepcopy(baseline)
    mutate(candidate)
    assert canonical(candidate) != canonical(baseline), "mutation was a no-op"
    if schema_valid:
        validate_document(candidate, SCHEMA_NAME, "test")
        problems = component_decision_problems(candidate)
        if semantic_clean:
            assert problems == []
        else:
            assert problems
    else:
        with pytest.raises(ConfigError):
            validate_document(candidate, SCHEMA_NAME, "test")
    rendered = assert_input_error(directory, candidate, **inputs)
    assert rendered


def test_replay_rejects_remove_all_row_with_non_null_rule(tmp_path):
    directory = frozen_directory(tmp_path)
    protocol = set_policy(component_protocol(), "water", "remove_all")
    rules = rule_bytes()
    del rules[(DEFAULT_RULE_IDS["water"], DEFAULT_RULE_VERSION)]
    inputs = {**component_inputs(), "protocol": protocol, "rule_bytes": rules}
    expected = decide_components(directory, **inputs)
    assert expected.status == "decided"
    candidate = copy.deepcopy(expected.record)
    row = candidate["component_decisions"]["water"][0]
    assert row["policy"] == "remove_all"
    assert row["rule"] is None
    row["rule"] = copy.deepcopy(
        candidate["component_decisions"]["metal"][0]["rule"]
    )
    assert canonical(candidate) != canonical(expected.record)
    with pytest.raises(ConfigError):
        validate_document(candidate, SCHEMA_NAME, "test")
    rendered = assert_input_error(directory, candidate, **inputs)
    assert rendered


def test_replay_rejects_reordered_reason_codes_in_blocked_record(tmp_path):
    directory = frozen_directory(tmp_path)
    inputs = _blocked_cofactor_inputs()
    expected = decide_components(directory, **inputs)
    assert expected.status == "blocked"
    baseline = copy.deepcopy(expected.record)
    assert baseline["reason_codes"] == [
        "component_decision_blocked",
        "critical_cofactor_unexpressed",
    ]
    candidate = copy.deepcopy(baseline)
    candidate["reason_codes"] = list(reversed(candidate["reason_codes"]))
    assert canonical(candidate) != canonical(baseline)
    validate_document(candidate, SCHEMA_NAME, "test")
    assert component_decision_problems(candidate) != []
    rendered = assert_input_error(directory, candidate, **inputs)
    assert "reason_codes" in rendered


# --- tamper rejection: non-JSON numbers and malformed containers --------------------------------
@pytest.mark.parametrize(
    "value",
    [float("nan"), float("inf"), float("-inf"), 10**400],
    ids=["nan", "infinity", "negative-infinity", "huge-int"],
)
@pytest.mark.parametrize(
    "path",
    [
        ("component_decisions", "water", 0, "auth_seq_num"),
        ("source", "model_count"),
    ],
    ids=["auth-seq-num", "model-count"],
)
def test_replay_rejects_non_json_numbers_before_schema_rendering(
    decided_case, path, value
):
    directory, inputs, baseline = decided_case
    candidate = copy.deepcopy(baseline)
    node = candidate
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    assert guard_canonical(candidate) != guard_canonical(baseline)
    rendered = assert_input_error(directory, candidate, **inputs)
    assert rendered


@pytest.mark.parametrize(
    "candidate",
    [None, [1], "x", 5, ("a",)],
    ids=["none", "list", "string", "int", "tuple"],
)
def test_replay_rejects_non_mapping_candidates(decided_case, candidate):
    directory, inputs, baseline = decided_case
    with pytest.raises(InputError):
        replay(directory, candidate, **inputs)


@pytest.mark.parametrize(
    "key",
    ["status", "reason_codes", "component_decisions", "source", "protocol_id"],
)
def test_replay_rejects_candidate_missing_a_top_level_field(decided_case, key):
    directory, inputs, baseline = decided_case
    candidate = copy.deepcopy(baseline)
    del candidate[key]
    assert canonical(candidate) != canonical(baseline)
    rendered = assert_input_error(directory, candidate, **inputs)
    assert rendered


# --- ComponentDecisions object integrity --------------------------------------------------------
@pytest.mark.parametrize(
    ("problems", "label"),
    [
        (("bogus",), "tuple-bogus"),
        (["not-a-tuple"], "list-wrong-content"),
        (["bogus", "other"], "list-two"),
    ],
)
def test_replay_rejects_component_decisions_with_wrong_problems(
    decided_case, problems, label
):
    directory, inputs, baseline = decided_case
    candidate = ComponentDecisions(copy.deepcopy(baseline), problems)
    assert isinstance(candidate, ComponentDecisions)
    assert candidate.status == "decided"
    assert tuple(candidate.problems) != ()
    assert component_decision_problems(candidate.record) == []
    rendered = assert_input_error(directory, candidate, **inputs)
    assert "problems" in rendered or "bogus" in rendered or "not-a-tuple" in rendered


def test_replay_rejects_component_decisions_with_mutated_record_in_place(decided_case):
    directory, inputs, baseline = decided_case
    candidate = decide_components(directory, **inputs)
    assert canonical(candidate.record) == canonical(baseline)
    candidate.record["assembly_id"] = "2"
    assert canonical(candidate.record) != canonical(baseline)
    rendered = assert_input_error(directory, candidate, **inputs)
    assert "assembly_id" in rendered
    fresh = decide_components(directory, **inputs)
    assert canonical(fresh.record) == canonical(baseline)
    assert fresh.status == "decided"
    clean = replay(directory, copy.deepcopy(baseline), **inputs)
    assert canonical(clean.record) == canonical(baseline)


@pytest.mark.parametrize("mode", ["clear", "missing-status", "replace-empty"])
def test_replay_rejects_component_decisions_whose_record_lost_required_structure(
    decided_case, mode
):
    directory, inputs, baseline = decided_case
    candidate = ComponentDecisions(copy.deepcopy(baseline), ())
    if mode == "clear":
        candidate.record.clear()
    elif mode == "missing-status":
        del candidate.record["status"]
    else:
        object.__setattr__(candidate, "record", {})
    with pytest.raises(InputError):
        replay(directory, candidate, **inputs)
    # A fresh replay of the untouched baseline still succeeds.
    clean = replay(directory, copy.deepcopy(baseline), **inputs)
    assert canonical(clean.record) == canonical(baseline)


# --- cross-input consistency --------------------------------------------------------------------
def test_replay_rejects_candidate_from_different_rule_bytes(tmp_path):
    directory = frozen_directory(tmp_path)
    inputs = component_inputs()
    candidate = decide_components(directory, **inputs)
    assert candidate.status == "decided"
    raw, ref = rule_payload(
        "water",
        DEFAULT_RULE_IDS["water"],
        comp_id_rules=[
            {"comp_id": "HOH", "decision": "kept", "reason": "synthetic water kept"}
        ],
    )
    alt_protocol = bind_component_rules(inputs["protocol"], {"water": ref})
    alt_rules = dict(inputs["rule_bytes"])
    alt_rules[(ref["rule_id"], ref["rule_version"])] = raw
    alt_inputs = {**inputs, "protocol": alt_protocol, "rule_bytes": alt_rules}
    alternate_expected = decide_components(directory, **alt_inputs)
    assert alternate_expected.status == "decided"
    assert canonical(candidate.record) != canonical(alternate_expected.record)
    rendered = assert_input_error(
        directory, copy.deepcopy(candidate.record), **alt_inputs
    )
    assert rendered


def test_replay_rejects_candidate_from_different_frozen_acquisition(tmp_path):
    first = frozen_directory(tmp_path, name="first")
    second_spec = replace(COMPONENT_BASE, reverse_non_protein=True)
    second = frozen_directory(tmp_path, second_spec, name="second")
    inputs = component_inputs()
    candidate = decide_components(first, **inputs)
    assert candidate.status == "decided"
    rendered = assert_input_error(second, copy.deepcopy(candidate.record), **inputs)
    assert rendered


def test_replay_accepts_extra_rule_bytes_key_consistent_with_decide(tmp_path):
    directory = frozen_directory(tmp_path)
    inputs = component_inputs()
    baseline = decide_components(directory, **inputs)
    assert baseline.status == "decided"
    extra_rules = dict(inputs["rule_bytes"])
    extra_rules[("synthetic-unused-rule", DEFAULT_RULE_VERSION)] = b'{"unused":true}'
    extra_inputs = {**inputs, "rule_bytes": extra_rules}
    expected = decide_components(directory, **extra_inputs)
    assert expected.status == "decided"
    assert canonical(expected.record) == canonical(baseline.record)
    replayed = replay(directory, copy.deepcopy(baseline.record), **extra_inputs)
    assert replayed.status == "decided"
    assert canonical(replayed.record) == canonical(expected.record)


# --- retained-chain target collision ------------------------------------------------------------
@pytest.mark.parametrize("control_comp_id", ["LIG", "ALA"])
def test_decide_rejects_native_control_target_on_retained_chain(tmp_path, control_comp_id):
    directory = frozen_directory(tmp_path)
    with pytest.raises(InputError) as caught:
        decide(
            directory,
            control_comp_id=control_comp_id,
            control_label_asym_id="A",
        )
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "A" in rendered
    assert "retained" in rendered.lower()


# --- G10 admission entry ------------------------------------------------------------------------
@pytest.mark.parametrize(
    "admission",
    [object(), {"status": "complete"}, None],
    ids=["object", "dict", "none"],
)
def test_decide_admitted_components_rejects_non_admission(tmp_path, admission):
    directory = frozen_directory(tmp_path)
    with pytest.raises(InputError) as caught:
        decide_admitted_components(directory, admission, **admitted_kwargs())
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "G10Admission" in rendered


def test_decide_admitted_components_uses_require_included_entry(tmp_path):
    directory = frozen_directory(tmp_path)
    admission = Mock(spec=G10Admission)
    assert isinstance(admission, G10Admission)
    admission.require_included.return_value = {
        "pdb_id": PDB_ID,
        "target_uniprot": ACCESSION,
        "assembly_id": ASSEMBLY_ID,
        "receptor_id": RECEPTOR_ID,
        "control_comp_id": CONTROL_COMP_ID,
        "control_label_asym_id": CONTROL_LABEL_ASYM_ID,
    }
    kwargs = admitted_kwargs()
    result = decide_admitted_components(directory, admission, **kwargs)
    admission.require_included.assert_called_once_with(
        kwargs["pair_id"], kwargs["receptor_id"]
    )
    expected = decide_components(directory, **component_inputs())
    assert isinstance(result, ComponentDecisions)
    assert result.status == "decided"
    assert canonical(result.record) == canonical(expected.record)
    assert result.problems == expected.problems == ()


def test_decide_admitted_components_propagates_require_included_input_error(tmp_path):
    directory = frozen_directory(tmp_path)
    admission = Mock(spec=G10Admission)
    assert isinstance(admission, G10Admission)
    admission.require_included.side_effect = InputError("synthetic not admitted")
    kwargs = admitted_kwargs()
    with pytest.raises(InputError, match="synthetic not admitted"):
        decide_admitted_components(directory, admission, **kwargs)
    admission.require_included.assert_called_once_with(
        kwargs["pair_id"], kwargs["receptor_id"]
    )


# --- package root exports -----------------------------------------------------------------------
def test_package_root_exports_the_nine_public_component_names():
    import rnp.docking as docking
    from rnp.docking import components

    names = (
        "COMPONENT_CATEGORIES",
        "NON_NATIVE_CATEGORIES",
        "COMPONENT_REASON_CODES",
        "COMPONENT_WANTED",
        "ComponentDecisions",
        "component_decision_problems",
        "decide_components",
        "decide_admitted_components",
        "replay_component_decisions",
    )
    for name in names:
        assert hasattr(docking, name), f"rnp.docking does not export {name}"
        assert getattr(docking, name) is getattr(components, name), name
