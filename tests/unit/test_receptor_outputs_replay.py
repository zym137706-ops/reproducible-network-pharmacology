"""M3.4.5 full-replay rejection tests for receptor preparation records and objects.

A candidate receptor preparation record or :class:`ReceptorPreparation` object must match a
fresh full replay from the frozen acquisition, protocol, rule bytes and template bytes
exactly.  These synthetic tests exercise leaf tampering across every top-level field, object
candidate tampering, numeric/canonical edge cases and cross-process determinism.
"""

from __future__ import annotations

import copy
import os
import re
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pytest

from rnp.docking.receptor_outputs import (
    ReceptorPreparation,
    prepare_receptor,
    replay_receptor_preparation,
)
from rnp.errors import InputError

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")


def set_path(record: dict, path: tuple, value) -> dict:
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


def drop_path(record: dict, path: tuple) -> dict:
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return out


def reversed_field(record: dict, field: str) -> dict:
    out = copy.deepcopy(record)
    out[field] = list(reversed(out[field]))
    return out


def removed_item(record: dict, field: str, index: int = 0) -> dict:
    out = copy.deepcopy(record)
    out[field] = [item for position, item in enumerate(out[field]) if position != index]
    return out


def appended_item(record: dict, field: str, item: dict) -> dict:
    out = copy.deepcopy(record)
    out[field] = [*out[field], copy.deepcopy(item)]
    return out


@pytest.fixture(scope="module")
def baseline(tmp_path_factory):
    directory = rx.realistic_frozen_directory(tmp_path_factory.mktemp("replay_default"))
    kwargs = rx.default_inputs(directory)
    result = prepare_receptor(directory, **kwargs)
    assert result.status == "prepared", (result.record.get("reason_codes"), result.problems)
    return directory, kwargs, result


@pytest.fixture(scope="module")
def blocked_baseline(tmp_path_factory):
    spec = fx.with_residue_changes(fx.BASE_SPEC, "A", 2, omit_atoms=("CB",))
    directory = rx.realistic_frozen_directory(
        tmp_path_factory.mktemp("replay_blocked"), spec=spec
    )
    document = rx.receptor_bundle_document()
    raw = rx.bundle_bytes(document)
    protocol, template_bytes = rx.bind_template_protocol(
        fx.residue_protocol(), document, raw
    )
    kwargs, comp, res = rx.recomputed_inputs(
        directory, protocol, fx.rule_bytes(), template_bytes
    )
    assert comp.status == "decided"
    assert res.status == "blocked"
    result = prepare_receptor(directory, **kwargs)
    assert result.status == "blocked"
    assert result.record["reason_codes"] == ["missing_atom_residue_blocked"]
    return directory, kwargs, result


# --- Prepared record tamper matrix ------------------------------------------------------


PREPARED_TAMPERS = [
    ("schema-version", lambda r: set_path(r, ("schema_version",), "2.0")),
    ("receptor-id", lambda r: set_path(r, ("receptor_id",), "REC-ffffffffffff")),
    ("assembly-id", lambda r: set_path(r, ("assembly_id",), "2")),
    ("protocol-id", lambda r: set_path(r, ("protocol_id",), "PROT-" + "0" * 64)),
    ("status-blocked", lambda r: set_path(r, ("status",), "blocked")),
    ("source-acquisition-id", lambda r: set_path(r, ("source", "acquisition_id"), "other")),
    (
        "source-acquisition-sha",
        lambda r: set_path(r, ("source", "acquisition_record_sha256"), "f" * 64),
    ),
    (
        "source-structure-file",
        lambda r: set_path(r, ("source", "structure_file", "file"), "9ZZZ/other.cif"),
    ),
    (
        "source-structure-sha",
        lambda r: set_path(r, ("source", "structure_file", "sha256"), "f" * 64),
    ),
    ("source-model-count", lambda r: set_path(r, ("source", "model_count"), 2)),
    (
        "source-symmetry",
        lambda r: set_path(r, ("source", "requires_symmetry_expansion"), True),
    ),
    ("source-extra-key", lambda r: set_path(r, ("source", "extra"), True)),
    (
        "chain-entity-id",
        lambda r: set_path(r, ("retained_protein_chains", 0, "entity_id"), "9"),
    ),
    (
        "chain-label-asym",
        lambda r: set_path(r, ("retained_protein_chains", 0, "label_asym_id"), "Z"),
    ),
    (
        "chain-auth-asym",
        lambda r: set_path(r, ("retained_protein_chains", 0, "auth_asym_id"), "Z"),
    ),
    ("chains-reversed", lambda r: reversed_field(r, "retained_protein_chains")),
    ("chains-empty", lambda r: set_path(r, ("retained_protein_chains",), [])),
    (
        "water-reason",
        lambda r: set_path(r, ("component_decisions", "water", 0, "reason"), "changed"),
    ),
    (
        "water-decision-kept",
        lambda r: set_path(r, ("component_decisions", "water", 0, "decision"), "kept"),
    ),
    (
        "metal-seq",
        lambda r: set_path(r, ("component_decisions", "metal", 0, "auth_seq_num"), 203),
    ),
    (
        "cofactor-decision-removed",
        lambda r: set_path(r, ("component_decisions", "cofactor", 0, "decision"), "removed"),
    ),
    (
        "cofactor-reason",
        lambda r: set_path(r, ("component_decisions", "cofactor", 0, "reason"), "changed"),
    ),
    (
        "native-control-blocked",
        lambda r: set_path(
            r, ("component_decisions", "native_control", 0, "decision"), "blocked"
        ),
    ),
    (
        "native-control-reason",
        lambda r: set_path(r, ("component_decisions", "native_control", 0, "reason"), "x"),
    ),
    (
        "other-ligand-comp-id",
        lambda r: set_path(r, ("component_decisions", "other_ligand", 0, "comp_id"), "XYZ"),
    ),
    (
        "cofactor-row-removed",
        lambda r: set_path(r, ("component_decisions", "cofactor"), []),
    ),
    (
        "component-category-missing",
        lambda r: drop_path(r, ("component_decisions", "water")),
    ),
    (
        "altloc-selected-swapped",
        lambda r: set_path(
            r, ("alternate_conformer_decisions", 0, "selected_altloc"), "B"
        ),
    ),
    (
        "altloc-basis",
        lambda r: set_path(r, ("alternate_conformer_decisions", 0, "basis"), "changed"),
    ),
    (
        "altloc-ids",
        lambda r: set_path(r, ("alternate_conformer_decisions", 0, "altloc_ids"), ["A", "C"]),
    ),
    (
        "altloc-auth-seq",
        lambda r: set_path(
            r, ("alternate_conformer_decisions", 0, "auth_seq_num"), 99
        ),
    ),
    (
        "altloc-residue",
        lambda r: set_path(r, ("alternate_conformer_decisions", 0, "residue"), "GLY"),
    ),
    (
        "missing-atom-row-added",
        lambda r: appended_item(
            r,
            "missing_atom_residues",
            {
                "label_asym_id": "A",
                "entity_seq_id": 2,
                "auth_seq_num": 2,
                "ins_code": "",
                "residue": "TYR",
                "missing_atoms": ["CB"],
                "decision": "retained",
                "reason": "synthetic retained row",
            },
        ),
    ),
    (
        "nonstandard-row-added",
        lambda r: appended_item(
            r,
            "nonstandard_residue_decisions",
            {
                "label_asym_id": "A",
                "entity_seq_id": 2,
                "auth_seq_num": 2,
                "ins_code": "",
                "residue": "TYR",
                "decision": "templated",
                "template": "ALA-T",
                "basis": "synthetic templated row",
            },
        ),
    ),
    (
        "protonation-template",
        lambda r: set_path(r, ("protonation_assignments", 0, "template"), "ALA-X"),
    ),
    (
        "protonation-basis",
        lambda r: set_path(r, ("protonation_assignments", 0, "basis"), "changed"),
    ),
    (
        "protonation-auth-seq",
        lambda r: set_path(r, ("protonation_assignments", 0, "auth_seq_num"), 77),
    ),
    (
        "protonation-entity-seq",
        lambda r: set_path(r, ("protonation_assignments", 0, "entity_seq_id"), 2),
    ),
    ("protonation-reversed", lambda r: reversed_field(r, "protonation_assignments")),
    (
        "protonation-row-removed",
        lambda r: removed_item(r, "protonation_assignments"),
    ),
    (
        "outputs-pdb-sha",
        lambda r: set_path(r, ("outputs", "receptor_pdb", "sha256"), "0" * 64),
    ),
    (
        "outputs-pdb-path",
        lambda r: set_path(r, ("outputs", "receptor_pdb", "path"), "receptor/other.pdb"),
    ),
    (
        "outputs-pdbqt-sha",
        lambda r: set_path(r, ("outputs", "receptor_pdbqt", "sha256"), "0" * 64),
    ),
    (
        "outputs-path-collision",
        lambda r: set_path(
            r, ("outputs", "receptor_pdbqt", "path"), "receptor/receptor.pdb"
        ),
    ),
    (
        "outputs-pdb-null",
        lambda r: set_path(r, ("outputs", "receptor_pdb"), None),
    ),
    (
        "outputs-pdbqt-null",
        lambda r: set_path(r, ("outputs", "receptor_pdbqt"), None),
    ),
    (
        "outputs-extra-key",
        lambda r: set_path(r, ("outputs", "extra"), None),
    ),
    (
        "reason-codes-nonempty",
        lambda r: set_path(r, ("reason_codes",), ["preparation_failed"]),
    ),
    ("extra-top-level-key", lambda r: set_path(r, ("extra",), 1)),
    ("drop-outputs", lambda r: drop_path(r, ("outputs",))),
    ("drop-source", lambda r: drop_path(r, ("source",))),
    (
        "drop-protonation",
        lambda r: drop_path(r, ("protonation_assignments",)),
    ),
    (
        "component-row-missing-reason",
        lambda r: drop_path(r, ("component_decisions", "water", 0, "reason")),
    ),
]


@pytest.mark.parametrize(
    "name, mutate",
    PREPARED_TAMPERS,
    ids=[name for name, _ in PREPARED_TAMPERS],
)
def test_tampered_prepared_record_is_rejected(baseline, name, mutate):
    directory, kwargs, result = baseline
    tampered = mutate(copy.deepcopy(result.record))
    assert tampered != result.record
    with pytest.raises(InputError):
        replay_receptor_preparation(directory, **kwargs, candidate=tampered)


BLOCKED_TAMPERS = [
    ("schema-version", lambda r: set_path(r, ("schema_version",), "2.0")),
    ("status-prepared", lambda r: set_path(r, ("status",), "prepared")),
    ("reason-codes-empty", lambda r: set_path(r, ("reason_codes",), [])),
    (
        "reason-codes-wrong",
        lambda r: set_path(r, ("reason_codes",), ["component_decision_blocked"]),
    ),
    (
        "reason-codes-extra-failed",
        lambda r: set_path(
            r,
            ("reason_codes",),
            ["missing_atom_residue_blocked", "preparation_failed"],
        ),
    ),
    (
        "missing-row-decision",
        lambda r: set_path(r, ("missing_atom_residues", 0, "decision"), "retained"),
    ),
    (
        "missing-row-reason",
        lambda r: set_path(
            r, ("missing_atom_residues", 0, "reason"), "synthetic changed reason"
        ),
    ),
    (
        "missing-row-atoms",
        lambda r: set_path(r, ("missing_atom_residues", 0, "missing_atoms"), ["CB", "CG"]),
    ),
    (
        "missing-row-seq",
        lambda r: set_path(r, ("missing_atom_residues", 0, "auth_seq_num"), 22),
    ),
    (
        "missing-row-removed-with-preparation-failed",
        lambda r: set_path(
            set_path(r, ("missing_atom_residues",), []),
            ("reason_codes",),
            ["preparation_failed"],
        ),
    ),
    (
        "outputs-fake-pdb",
        lambda r: set_path(
            r,
            ("outputs", "receptor_pdb"),
            {"path": "receptor/receptor.pdb", "sha256": "0" * 64},
        ),
    ),
    (
        "source-acquisition-id",
        lambda r: set_path(r, ("source", "acquisition_id"), "other"),
    ),
    (
        "altloc-basis",
        lambda r: set_path(r, ("alternate_conformer_decisions", 0, "basis"), "changed"),
    ),
]


@pytest.mark.parametrize(
    "name, mutate",
    BLOCKED_TAMPERS,
    ids=[name for name, _ in BLOCKED_TAMPERS],
)
def test_tampered_blocked_record_is_rejected(blocked_baseline, name, mutate):
    directory, kwargs, result = blocked_baseline
    tampered = mutate(copy.deepcopy(result.record))
    assert tampered != result.record
    with pytest.raises(InputError):
        replay_receptor_preparation(directory, **kwargs, candidate=tampered)


def test_blocked_record_baseline_replays(blocked_baseline):
    directory, kwargs, result = blocked_baseline
    replayed = replay_receptor_preparation(directory, **kwargs, candidate=result)
    assert replayed.status == "blocked"
    assert replayed.record == result.record
    assert replayed.pdb is None and replayed.pdbqt is None
    replayed_mapping = replay_receptor_preparation(
        directory, **kwargs, candidate=copy.deepcopy(result.record)
    )
    assert replayed_mapping.record == result.record


# --- Object candidate tampering ---------------------------------------------------------


def test_tampered_candidate_object_fields_are_rejected(baseline):
    directory, kwargs, result = baseline
    first = result.atom_correspondence[0]
    tampers = [
        ("problems", replace(result, problems=("fake",))),
        ("pdb-appended", replace(result, pdb=result.pdb + b"\n")),
        ("pdb-empty", replace(result, pdb=b"")),
        ("pdb-none", replace(result, pdb=None)),
        ("pdbqt-tampered", replace(result, pdbqt=b"tampered")),
        ("pdbqt-appended", replace(result, pdbqt=result.pdbqt + b"\n")),
        ("pdbqt-none", replace(result, pdbqt=None)),
        (
            "correspondence-extra",
            replace(result, atom_correspondence=result.atom_correspondence + (dict(first),)),
        ),
        (
            "correspondence-reversed",
            replace(result, atom_correspondence=tuple(reversed(result.atom_correspondence))),
        ),
        ("correspondence-empty", replace(result, atom_correspondence=())),
        (
            "record-tampered",
            replace(result, record=set_path(result.record, ("assembly_id",), "2")),
        ),
    ]
    for _name, candidate in tampers:
        assert isinstance(candidate, ReceptorPreparation)
        with pytest.raises(InputError):
            replay_receptor_preparation(directory, **kwargs, candidate=candidate)


@pytest.mark.parametrize(
    "candidate",
    [None, 123, "not a record", [], ["record"], object()],
    ids=["none", "int", "str", "empty-list", "list", "object"],
)
def test_invalid_candidate_types_are_rejected(baseline, candidate):
    directory, kwargs, _result = baseline
    with pytest.raises(InputError):
        replay_receptor_preparation(directory, **kwargs, candidate=candidate)


# --- Numeric and canonical edge cases ---------------------------------------------------


def test_float_tamper_that_passes_schema_is_rejected(baseline):
    directory, kwargs, result = baseline
    for path in (
        ("component_decisions", "water", 0, "auth_seq_num"),
        ("protonation_assignments", 0, "entity_seq_id"),
        ("source", "model_count"),
    ):
        out = copy.deepcopy(result.record)
        node = out
        for key in path[:-1]:
            node = node[key]
        assert isinstance(node[path[-1]], int) and not isinstance(node[path[-1]], bool)
        node[path[-1]] = float(node[path[-1]])
        assert isinstance(node[path[-1]], float)
        with pytest.raises(InputError):
            replay_receptor_preparation(directory, **kwargs, candidate=out)


def test_bool_tamper_in_integer_field_is_rejected(baseline):
    directory, kwargs, result = baseline
    for path in (
        ("source", "model_count"),
        ("component_decisions", "water", 0, "auth_seq_num"),
        ("protonation_assignments", 0, "entity_seq_id"),
    ):
        out = copy.deepcopy(result.record)
        node = out
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = True
        with pytest.raises(InputError):
            replay_receptor_preparation(directory, **kwargs, candidate=out)


def test_nan_and_oversized_numbers_are_rejected(baseline):
    directory, kwargs, result = baseline
    cases = [
        set_path(
            result.record,
            ("protonation_assignments", 0, "auth_seq_num"),
            float("nan"),
        ),
        set_path(
            result.record,
            ("protonation_assignments", 0, "entity_seq_id"),
            10**400,
        ),
        set_path(result.record, ("unknown_extra",), float("nan")),
        set_path(result.record, ("unknown_extra",), 10**400),
        set_path(
            result.record,
            ("component_decisions", "water", 0, "auth_seq_num"),
            float("inf"),
        ),
    ]
    for candidate in cases:
        with pytest.raises(InputError):
            replay_receptor_preparation(directory, **kwargs, candidate=candidate)


def test_cyclic_candidate_mapping_raises_input_error(baseline):
    directory, kwargs, result = baseline
    candidate = copy.deepcopy(result.record)
    candidate["self"] = candidate
    with pytest.raises(InputError):
        replay_receptor_preparation(directory, **kwargs, candidate=candidate)


def test_cyclic_candidate_nested_in_list_raises_input_error(baseline):
    directory, kwargs, result = baseline
    candidate = copy.deepcopy(result.record)
    loop: list = []
    loop.append(loop)
    candidate["unknown_loop"] = loop
    with pytest.raises(InputError):
        replay_receptor_preparation(directory, **kwargs, candidate=candidate)


# --- Cross-process determinism ----------------------------------------------------------


SUBPROCESS_SCRIPT = """
import hashlib
import json
import tempfile
from pathlib import Path
import dock_receptor_outputs_support as rx
from rnp.docking.receptor_outputs import prepare_receptor

base = Path(tempfile.mkdtemp(prefix="m345_replay_sub_"))
directory = rx.realistic_frozen_directory(base)
kwargs = rx.default_inputs(directory)
result = prepare_receptor(directory, **kwargs)
assert result.status == "prepared", (result.record.get("reason_codes"), result.problems)
payload = json.dumps(
    result.record, sort_keys=True, separators=(",", ":"), ensure_ascii=False
).encode("utf-8")
print(hashlib.sha256(payload).hexdigest())
print(hashlib.sha256(result.pdb).hexdigest())
print(hashlib.sha256(result.pdbqt).hexdigest())
"""


def test_cross_process_determinism(tmp_path):
    root = Path(__file__).resolve().parents[2]
    env = dict(os.environ)
    existing = env.get("PYTHONPATH", "")
    parts = [str(root / "src"), str(root / "tests" / "unit")]
    if existing:
        parts.append(existing)
    env["PYTHONPATH"] = os.pathsep.join(parts)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    outputs = []
    for seed in ("0", "12345"):
        run_env = dict(env)
        run_env["PYTHONHASHSEED"] = seed
        completed = subprocess.run(
            [sys.executable, "-B", "-c", SUBPROCESS_SCRIPT],
            cwd=str(root),
            env=run_env,
            capture_output=True,
            text=True,
            timeout=300,
        )
        assert completed.returncode == 0, completed.stderr
        hashes = [
            line.strip()
            for line in completed.stdout.splitlines()
            if re.fullmatch(r"[0-9a-f]{64}", line.strip())
        ]
        assert len(hashes) == 3, (completed.stdout, completed.stderr)
        outputs.append(tuple(hashes))
    assert outputs[0] == outputs[1]
