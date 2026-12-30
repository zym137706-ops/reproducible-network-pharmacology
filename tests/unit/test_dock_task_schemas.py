"""M3.1 preparation-output contracts: search box, task and prepare audit.

All examples are synthetic. They check record structure, references and status conditions only;
they do not define G11 scientific values or a real preparation.
"""

from __future__ import annotations

import copy
import json

import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
BOX = "dock_box"
TASK = "dock_task"
AUDIT = "dock_prepare_audit"
SHA = "a" * 64
PROTOCOL = "PROT-" + "b" * 64
RECEPTOR = "REC-0123456789ab"
PAIR = "PAIR-0123456789ab"
LSTATE = "LSTATE-0123456789ab"
CONF = "CONF-0123456789ab"


def problems(instance, schema: str) -> list[str]:
    validator = Draft202012Validator(load_schema(schema))
    return [error.message for error in validator.iter_errors(instance)]


def changed(record: dict, *edits: tuple) -> dict:
    out = copy.deepcopy(record)
    for path, value in edits:
        node = out
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = value
    return out


def without(record: dict, path: tuple) -> dict:
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return out


def file_ref(path: str, digest: str = SHA) -> dict:
    return {"path": path, "sha256": digest}


def control_box() -> dict:
    return {
        "schema_version": "1.0",
        "protocol_id": PROTOCOL,
        "receptor_id": RECEPTOR,
        "pocket_id": "POCKET-SYNTHETIC",
        "site_evidence_type": "native_ligand",
        "units": "angstrom",
        "center_angstrom": {"x": 0.0, "y": 0.0, "z": 0.0},
        "size_angstrom": {"x": 10.0, "y": 10.0, "z": 10.0},
        "algorithm": "control_heavy_atoms_padded_aabb",
        "padding_definition": "expand_each_face_by_padding",
        "padding_angstrom": 2.5,
        "ligand_clearance_angstrom": 0.75,
        "oversize": {
            "advisory_threshold_angstrom": 30,
            "max_side_angstrom": 32.0,
            "largest_side_angstrom": 10.0,
            "advisory_exceeded": False,
        },
        "basis": {
            "kind": "control_atoms",
            "control_comp_id": "LIG",
            "control_label_asym_id": "D",
            "atoms": [
                {
                    "atom_id": "C1",
                    "element": "C",
                    "x_angstrom": -2.5,
                    "y_angstrom": 0.0,
                    "z_angstrom": 0.0,
                },
                {
                    "atom_id": "O1",
                    "element": "O",
                    "x_angstrom": 2.5,
                    "y_angstrom": 0.0,
                    "z_angstrom": 0.0,
                },
            ],
        },
        "ligand_accommodation_checks": [
            {
                "ligand_source": {"kind": "registered_structure", "structure_id": "STR0001"},
                "ligand_state_id": LSTATE,
                "conformer_id": CONF,
                "status": "within_box",
                "extent_angstrom": {"x": 5.0, "y": 4.0, "z": 3.0},
                "remaining_clearance_angstrom": {"x": 1.75, "y": 2.25, "z": 2.75},
                "exceeding_axes": [],
            }
        ],
    }


def site_box() -> dict:
    return changed(
        control_box(),
        (("site_evidence_type",), "pocket_detection"),
        (("algorithm",), "site_residue_heavy_atoms_padded_aabb"),
        (
            ("basis",),
            {
                "kind": "site_residue_atoms",
                "residues": [
                    {
                        "label_asym_id": "A",
                        "auth_seq_num": 42,
                        "ins_code": "",
                        "residue": "HIS",
                    }
                ],
                "atoms": [
                    {
                        "label_asym_id": "A",
                        "auth_seq_num": 42,
                        "ins_code": "",
                        "atom_id": "CA",
                        "element": "C",
                        "x_angstrom": 0.0,
                        "y_angstrom": 0.0,
                        "z_angstrom": 0.0,
                    }
                ],
            },
        ),
    )


def oversize_box() -> dict:
    return changed(
        control_box(),
        (("size_angstrom",), {"x": 34.0, "y": 10.0, "z": 10.0}),
        (
            ("oversize",),
            {
                "advisory_threshold_angstrom": 30,
                "max_side_angstrom": 35.0,
                "largest_side_angstrom": 34.0,
                "advisory_exceeded": True,
            },
        ),
    )


def task_record() -> dict:
    return {
        "schema_version": "1.0",
        "task_id": "TASK-0123456789ab",
        "role": "candidate",
        "pair_id": PAIR,
        "ligand_source": {"kind": "registered_structure", "structure_id": "STR0001"},
        "receptor_id": RECEPTOR,
        "assembly_id": "1",
        "ligand_state_id": LSTATE,
        "conformer_id": CONF,
        "protocol_id": PROTOCOL,
        "pocket_id": "POCKET-SYNTHETIC",
        "box_sha256": SHA,
        "sampling_budget": {
            "exhaustiveness": 3,
            "oversize_multiplier": None,
            "rounding": None,
            "effective_exhaustiveness": 3,
        },
        "status": "prepared",
        "notices": [],
        "reason_codes": [],
        "input_files": {
            "receptor_pdbqt": file_ref("receptors/REC-0123456789ab.pdbqt"),
            "receptor_pdb": file_ref("receptors/REC-0123456789ab.pdb"),
            "ligand_sdf": file_ref("ligands/STR0001.sdf"),
            "ligand_pdbqt": file_ref("ligands/STR0001.pdbqt"),
            "atom_map": file_ref("mappings/STR0001.json"),
        },
    }


def control_task() -> dict:
    return changed(
        task_record(),
        (("role",), "native_reference"),
        (
            ("ligand_source",),
            {
                "kind": "frozen_control",
                "pdb_id": "9ZZZ",
                "control_comp_id": "LIG",
                "control_label_asym_id": "L",
                "structure_file_sha256": "c" * 64,
            },
        ),
        (("input_files", "ligand_sdf"), file_ref("ligands/native_control.sdf")),
        (("input_files", "ligand_pdbqt"), file_ref("ligands/native_control.pdbqt")),
        (("input_files", "atom_map"), file_ref("mappings/native_control.json")),
    )


def oversize_task() -> dict:
    return changed(
        task_record(),
        (
            ("sampling_budget",),
            {
                "exhaustiveness": 3,
                "oversize_multiplier": 2.0,
                "rounding": "ceiling",
                "effective_exhaustiveness": 6,
            },
        ),
        (("notices",), ["box_side_over_advisory"]),
    )


def blocked_oversize_task() -> dict:
    return changed(
        oversize_task(),
        (("status",), "blocked"),
        (("reason_codes",), ["box_side_over_hard_limit"]),
        (("input_files",), {}),
        (("box_sha256",), None),
    )


def blocked_task(*, box_sha256: str | None = None) -> dict:
    return changed(
        task_record(),
        (("status",), "blocked"),
        (("reason_codes",), ["embedding_failed"]),
        (("input_files",), {}),
        (("box_sha256",), box_sha256),
    )


def audit_record() -> dict:
    return {
        "schema_version": "1.0",
        "generated_by": "rnp dock prepare",
        "stage_status": "complete",
        "config": {"path": "run.yaml", "sha256": SHA},
        "species": "Homo_sapiens",
        "protocol_id": PROTOCOL,
        "protocol_sha256": "c" * 64,
        "parents": [
            {
                "stage": "receptors review",
                "dir": "results/synthetic/receptors_review",
                "audit": "receptors_review_audit.json",
                "audit_sha256": "d" * 64,
                "stage_status": "complete",
                "status_override": False,
            }
        ],
        "inputs": [
            {"path": "protocol.json", "sha256": "c" * 64, "bytes": 3},
            {"path": "results/synthetic/receptors_review/reviewed_receptors.jsonl",
             "sha256": "d" * 64, "bytes": 4},
        ],
        "receptor_preparations_sha256": SHA,
        "ligand_preparations_sha256": SHA,
        "atom_maps_sha256": SHA,
        "dock_boxes_sha256": SHA,
        "dock_tasks_sha256": SHA,
        "tools": [
            {
                "name": "synthetic-preparation-helper",
                "version": "0.0.0",
                "binary_path": "tools/synthetic-helper",
                "binary_sha256": SHA,
            }
        ],
        "summary": {
            "tasks": 1,
            "prepared": 1,
            "blocked": 0,
            "roles": {"candidate": 1, "native_reference": 0},
            "receptors": 1,
            "ligands": 1,
            "boxes": 1,
            "atom_maps": 1,
        },
        "tasks": [{"task_id": "TASK-0123456789ab", "status": "prepared", "reason_codes": []}],
    }


def blocked_audit() -> dict:
    return changed(
        audit_record(),
        (("summary", "prepared"), 0),
        (("summary", "blocked"), 1),
        (("summary", "ligands"), 0),
        (("summary", "boxes"), 0),
        (("summary", "atom_maps"), 0),
        (("tools",), []),
        (
            ("tasks",),
            [
                {
                    "task_id": "TASK-0123456789ab",
                    "status": "blocked",
                    "reason_codes": ["embedding_failed"],
                }
            ],
        ),
        (("stage_status",), "partial"),
    )


MAKERS = {BOX: control_box, TASK: task_record, AUDIT: audit_record}


@pytest.mark.parametrize("name", [BOX, TASK, AUDIT])
def test_schema_metadata_and_structural_scope(name):
    schema = load_schema(name)
    Draft202012Validator.check_schema(schema)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"] == f"{BASE_ID}{name}.schema.json"
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert schema["title"] and schema["description"]
    description = schema["description"].lower()
    assert "future runtime checks" in description
    assert "checked by code" not in description and "code verifies" not in description
    assert problems(MAKERS[name](), name) == []


def test_box_algorithms_match_the_protocol_vocabulary():
    protocol_box = load_schema("docking_protocol")["$defs"]["box_algorithm"]["properties"]
    box = load_schema(BOX)["properties"]
    assert box["algorithm"]["enum"] == protocol_box["algorithm"]["enum"]
    assert {"padding_angstrom", "ligand_clearance_angstrom"} <= set(box)


@pytest.mark.parametrize("name,record", [
    (BOX, site_box()),
    (BOX, oversize_box()),
    (TASK, control_task()),
    (TASK, oversize_task()),
    (TASK, blocked_task(box_sha256=None)),
    (TASK, blocked_task(box_sha256=SHA)),
    (TASK, blocked_oversize_task()),
    (AUDIT, blocked_audit()),
    (
        AUDIT,
        changed(
            audit_record(),
            (("stage_status",), "partial_override"),
            (("parents", 0, "stage_status"), "partial"),
            (("parents", 0, "status_override"), True),
        ),
    ),
    (
        AUDIT,
        changed(
            audit_record(),
            (("summary", "tasks"), 0),
            (("summary", "prepared"), 0),
            (("summary", "roles"), {"candidate": 0, "native_reference": 0}),
            (("summary", "receptors"), 0),
            (("summary", "ligands"), 0),
            (("summary", "boxes"), 0),
            (("summary", "atom_maps"), 0),
            (("tools",), []),
            (("tasks",), []),
        ),
    ),
], ids=lambda value: value[0] if isinstance(value, tuple) else "")
def test_good_variants_pass(name, record):
    assert problems(record, name) == []


def object_paths(node, path=()):
    if isinstance(node, dict):
        yield path
        for key, value in node.items():
            yield from object_paths(value, (*path, key))
    elif isinstance(node, list):
        for index, value in enumerate(node):
            yield from object_paths(value, (*path, index))


@pytest.mark.parametrize("name", [BOX, TASK, AUDIT])
def test_every_required_key_is_enforced_and_unknown_keys_are_refused(name):
    record = MAKERS[name]()
    for path in object_paths(record):
        node = record
        for key in path:
            node = node[key]
        for key in node:
            assert problems(without(record, (*path, key)), name), (*path, key)
        assert problems(changed(record, ((*path, "extra"), 1)), name), path


def test_shared_identifiers_follow_existing_and_task_contracts():
    protocol_bad = ["", "PROT-" + "A" * 64, "PROT-" + "a" * 63, "PROT-" + "a" * 65]

    def label12_bad(prefix: str) -> list[str]:
        return [
            "",
            "OTHER-0123456789ab",
            prefix + "A" * 12,
            prefix + "a" * 11,
            prefix + "a" * 13,
        ]

    cases = [
        (BOX, ("protocol_id",), protocol_bad),
        (TASK, ("protocol_id",), protocol_bad),
        (AUDIT, ("protocol_id",), protocol_bad),
        (BOX, ("receptor_id",), label12_bad("REC-")),
        (TASK, ("ligand_source", "structure_id"), ["", "STR1", "str0001", "STR-0001"]),
        (TASK, ("task_id",), label12_bad("TASK-")),
        (TASK, ("pair_id",), label12_bad("PAIR-")),
        (TASK, ("receptor_id",), label12_bad("REC-")),
        (TASK, ("assembly_id",), ["", " 1", "1 ", "a\tb"]),
        (TASK, ("ligand_state_id",), label12_bad("LSTATE-")),
        (TASK, ("conformer_id",), label12_bad("CONF-")),
        (
            BOX,
            ("ligand_accommodation_checks", 0, "ligand_source", "structure_id"),
            ["", "STR1", "str0001", "STR-0001"],
        ),
        (BOX, ("ligand_accommodation_checks", 0, "ligand_state_id"), label12_bad("LSTATE-")),
        (BOX, ("ligand_accommodation_checks", 0, "conformer_id"), label12_bad("CONF-")),
    ]
    for name, path, values in cases:
        for value in values:
            record = changed(MAKERS[name](), (path, value))
            assert problems(record, name), (name, path, value)
        for value in (5, None, True):
            assert problems(changed(MAKERS[name](), (path, value)), name)

    control_cases = [
        (("ligand_source", "pdb_id"), ["", "9ZZ", "zzzz", "9ZZZA", "9ZZ-"]),
        (("ligand_source", "control_comp_id"), ["", "lig", "LIG-1", "LIG 1"]),
        (("ligand_source", "control_label_asym_id"), ["", "L-1", "L 1", "L.1"]),
    ]
    for path, values in control_cases:
        for value in values:
            assert problems(changed(control_task(), (path, value)), TASK), (path, value)
        for value in (5, None, True):
            assert problems(changed(control_task(), (path, value)), TASK), path


def test_sha256_fields_require_64_lowercase_hex_digits():
    task_paths = [
        ("box_sha256",),
        *(("input_files", role, "sha256") for role in task_record()["input_files"]),
    ]
    audit_paths = [
        ("config", "sha256"),
        ("protocol_sha256",),
        ("receptor_preparations_sha256",),
        ("ligand_preparations_sha256",),
        ("atom_maps_sha256",),
        ("dock_boxes_sha256",),
        ("dock_tasks_sha256",),
        ("parents", 0, "audit_sha256"),
        ("inputs", 0, "sha256"),
        ("tools", 0, "binary_sha256"),
    ]
    bad = ["", "a" * 63, "a" * 65, "A" * 64, "g" * 64, 5]
    records = [
        (TASK, task_record(), task_paths),
        (TASK, control_task(), [("ligand_source", "structure_file_sha256")]),
        (AUDIT, audit_record(), audit_paths),
    ]
    for name, record, paths in records:
        for path in paths:
            for value in bad:
                assert problems(changed(record, (path, value)), name), (path, value)


def test_task_status_is_strictly_prepared_or_blocked():
    prepared = task_record()
    for record in [
        changed(prepared, (("status",), "ready")),
        changed(prepared, (("box_sha256",), None)),
        changed(prepared, (("reason_codes",), ["embedding_failed"])),
        without(prepared, ("input_files", "atom_map")),
        changed(prepared, (("input_files", "extra"), file_ref("extra.txt"))),
        changed(prepared, (("role",), "control")),
        changed(prepared, (("reason_codes",), ["Embedding_Failed"])),
        changed(prepared, (("reason_codes",), "embedding_failed")),
        changed(blocked_task(), (("reason_codes",), [])),
        changed(blocked_task(), (("input_files",), task_record()["input_files"])),
        changed(
            blocked_task(),
            (("reason_codes",), ["embedding_failed", "embedding_failed"]),
        ),
        changed(blocked_oversize_task(), (("reason_codes",), [])),
    ]:
        assert problems(record, TASK)
    for role in task_record()["input_files"]:
        assert problems(changed(prepared, (("input_files", role), None)), TASK)


def test_task_input_paths_are_relative_posix_paths():
    bad = ["", "/abs", "C:\\x", "a//b", "../x", "a/../b", "./x", "a\\b"]
    for role in task_record()["input_files"]:
        for value in bad:
            record = changed(task_record(), (("input_files", role, "path"), value))
            assert problems(record, TASK), (role, value)


def test_box_geometry_algorithm_basis_and_accommodation_constraints():
    box = control_box()
    assert problems(changed(box, (("algorithm",), "synthetic_atom_bounds")), BOX)
    assert problems(changed(box, (("algorithm",), "site_residue_heavy_atoms_padded_aabb")), BOX)
    assert problems(changed(site_box(), (("algorithm",), "control_heavy_atoms_padded_aabb")), BOX)
    for path, value in [
        (("units",), "nm"),
        (("size_angstrom", "x"), 0),
        (("size_angstrom", "z"), -1),
        (("center_angstrom", "y"), "0"),
        (("padding_definition",), "Synthetic"),
        (("padding_angstrom",), -0.1),
        (("ligand_clearance_angstrom",), -0.1),
        (("basis", "atoms"), []),
        (("basis", "atoms", 0, "element"), "H"),
        (("basis", "atoms", 0, "atom_id"), ""),
        (("ligand_accommodation_checks", 0, "status"), "fits"),
        (("ligand_accommodation_checks", 0, "extent_angstrom", "x"), -1),
        (("ligand_accommodation_checks", 0, "exceeding_axes"), ["x"]),
        (("ligand_accommodation_checks", 0, "exceeding_axes"), ["w"]),
        (("ligand_accommodation_checks", 0, "extra"), 1),
    ]:
        assert problems(changed(box, (path, value)), BOX), (path, value)
    assert problems(
        changed(site_box(), (("basis", "atoms", 0, "element"), "H")), BOX
    )
    exceeds = changed(
        box,
        (("ligand_accommodation_checks", 0, "status"), "exceeds_box"),
        (("ligand_accommodation_checks", 0, "remaining_clearance_angstrom", "x"), -0.5),
        (("ligand_accommodation_checks", 0, "exceeding_axes"), ["x"]),
    )
    assert problems(exceeds, BOX) == []
    for axes in ([], ["x", "x"]):
        assert problems(changed(exceeds, (("ligand_accommodation_checks", 0,
                                          "exceeding_axes"), axes)), BOX)


def test_audit_status_matches_parent_and_task_counts():
    complete = audit_record()
    partial = blocked_audit()
    override = changed(
        complete,
        (("stage_status",), "partial_override"),
        (("parents", 0, "stage_status"), "partial"),
        (("parents", 0, "status_override"), True),
    )
    bad = [
        changed(complete, (("stage_status",), "failed")),
        changed(complete, (("summary", "blocked"), 1)),
        changed(complete, (("tasks",), [
            {
                "task_id": "TASK-0123456789ab",
                "status": "blocked",
                "reason_codes": ["embedding_failed"],
            }
        ])),
        changed(partial, (("summary", "blocked"), 0)),
        changed(partial, (("tasks",), complete["tasks"])),
        changed(override, (("parents", 0, "status_override"), False)),
        changed(complete, (("stage_status",), "partial_override")),
        changed(complete, (("parents", 0, "status_override"), True)),
        changed(complete, (("parents", 0, "stage_status"), "partial")),
        changed(override, (("parents", 0, "stage_status"), "partial_override")),
        changed(complete, (("summary", "prepared"), 0)),
        changed(complete, (("tools",), [])),
        changed(partial, (("summary", "blocked"), 0)),
        changed(partial, (("tasks",), complete["tasks"])),
        changed(complete, (("tasks",), [
            {
                "task_id": "TASK-0123456789ab",
                "status": "prepared",
                "reason_codes": ["embedding_failed"],
            }
        ])),
        changed(partial, (("tasks",), [
            {"task_id": "TASK-0123456789ab", "status": "blocked", "reason_codes": []}
        ])),
        changed(complete, (("summary", "prepared"), -1)),
        without(complete, ("dock_tasks_sha256",)),
        without(complete, ("inputs",)),
        changed(complete, (("inputs", 0, "bytes"), -1)),
        changed(complete, (("tools", 0, "binary_sha256"), None)),
        changed(blocked_audit(), (("tools",), [{"name": "x", "version": "0",
                                                "binary_path": None, "binary_sha256": SHA}])),
    ]
    for record in bad:
        assert problems(record, AUDIT)


def test_ligand_source_identity_matches_role_and_accommodation_checks():
    task = task_record()
    control = control_task()
    assert problems(task, TASK) == []
    assert problems(control, TASK) == []
    # role and ligand source must agree
    assert problems(changed(task, (("role",), "native_reference")), TASK)
    assert problems(changed(control, (("role",), "candidate")), TASK)
    assert problems(changed(task, (("ligand_source", "kind"), "frozen_control")), TASK)
    assert problems(changed(control, (("ligand_source", "kind"), "registered_structure")), TASK)
    # legacy top-level structure_id is not a task key
    assert problems(changed(task, (("structure_id",), "STR0001")), TASK)
    assert problems(changed(control, (("structure_id",), "STR0001")), TASK)
    # registered ligand shape
    assert problems(without(task, ("ligand_source", "structure_id")), TASK)
    assert problems(changed(task, (("ligand_source", "kind"), "registered_ligand")), TASK)
    assert problems(changed(task, (("ligand_source", "extra"), "x")), TASK)
    # frozen control shape: every field required and constrained
    bad = {
        "kind": ["", "frozen", "registered_structure"],
        "pdb_id": ["", "9ZZ", "9zzz", "9ZZZZ", "9ZZ-"],
        "control_comp_id": ["", "lig", "LIG-1", "LIG 1"],
        "control_label_asym_id": ["", "L-1", "L 1", "L.1"],
        "structure_file_sha256": ["", "c" * 63, "c" * 65, "C" * 64, "g" * 64],
    }
    for field, values in bad.items():
        assert problems(without(control, ("ligand_source", field)), TASK), field
        for value in values:
            record = changed(control, (("ligand_source", field), value))
            assert problems(record, TASK), (field, value)
    assert problems(changed(control, (("ligand_source", "extra"), "x")), TASK)
    # box accommodation checks use the same source-discriminated identity
    box = control_box()
    frozen = control["ligand_source"]
    assert problems(
        changed(box, (("ligand_accommodation_checks", 0, "ligand_source"), frozen)), BOX
    ) == []
    assert problems(
        changed(box, (("ligand_accommodation_checks", 0, "structure_id"), "STR0001")), BOX
    )
    mixed = {"kind": "registered_structure", "structure_id": "STR0001", "pdb_id": "9ZZZ"}
    assert problems(
        changed(box, (("ligand_accommodation_checks", 0, "ligand_source"), mixed)), BOX
    )
    truncated = dict(frozen, pdb_id="9ZZ")
    assert problems(
        changed(box, (("ligand_accommodation_checks", 0, "ligand_source"), truncated)), BOX
    )


def test_shared_ligand_source_definitions_are_identical_between_task_and_box():
    names = ("ligand_source", "registered_ligand", "frozen_control_ligand")
    task_defs = load_schema(TASK)["$defs"]
    box_defs = load_schema(BOX)["$defs"]
    assert [name for name in task_defs if name in names] == list(names)
    assert [name for name in box_defs if name in names] == list(names)
    for name in names:
        assert json.dumps(task_defs[name], indent=2) == json.dumps(box_defs[name], indent=2)


def test_box_site_evidence_padding_and_oversize_constraints():
    for evidence in ("native_ligand", "literature", "pocket_detection"):
        record = changed(control_box(), (("site_evidence_type",), evidence))
        assert problems(record, BOX) == []
    for value in ("", "native", "control_atoms", "pocketDetection", None, 5):
        assert problems(
            changed(control_box(), (("site_evidence_type",), value)), BOX
        ), value
    for value in ("", "synthetic_per_side", "expand_each_side",
                  "Expand_each_face_by_padding", None):
        assert problems(
            changed(control_box(), (("padding_definition",), value)), BOX
        ), value
    box = control_box()
    assert problems(without(box, ("oversize",)), BOX)
    for field in box["oversize"]:
        assert problems(without(box, ("oversize", field)), BOX), field
    assert problems(changed(box, (("oversize", "extra"), 1)), BOX)
    for threshold in (29, 31, "30", None, True):
        record = changed(box, (("oversize", "advisory_threshold_angstrom"), threshold))
        assert problems(record, BOX), threshold
    for field, value in [
        ("advisory_exceeded", "false"),
        ("advisory_exceeded", 0),
        ("advisory_exceeded", None),
        ("max_side_angstrom", 0),
        ("max_side_angstrom", -1),
        ("max_side_angstrom", "32"),
        ("largest_side_angstrom", 0),
        ("largest_side_angstrom", -3),
        ("largest_side_angstrom", "10"),
    ]:
        assert problems(changed(box, (("oversize", field), value)), BOX), (field, value)
    assert problems(oversize_box(), BOX) == []


def test_task_sampling_budget_and_notice_constraints():
    task = task_record()
    assert problems(task, TASK) == []
    for key in task["sampling_budget"]:
        assert problems(without(task, ("sampling_budget", key)), TASK), key
    assert problems(changed(task, (("sampling_budget", "extra"), 1)), TASK)
    assert problems(without(task, ("sampling_budget",)), TASK)
    # oversize_multiplier is null exactly when rounding is null
    assert problems(changed(task, (("sampling_budget", "oversize_multiplier"), 2.0)), TASK)
    assert problems(changed(task, (("sampling_budget", "rounding"), "ceiling")), TASK)
    assert problems(changed(task, (("sampling_budget", "rounding"), "floor")), TASK)
    assert problems(changed(oversize_task(), (("sampling_budget", "rounding"), None)), TASK)
    assert problems(
        changed(oversize_task(), (("sampling_budget", "oversize_multiplier"), None)), TASK
    )
    for multiplier in (1, 1.0, 0.5, 0, -2, "2.0", True):
        assert problems(
            changed(oversize_task(), (("sampling_budget", "oversize_multiplier"), multiplier)),
            TASK,
        ), multiplier
    for field, values in [
        ("exhaustiveness", (0, -1, 3.5, "3", True, None)),
        ("effective_exhaustiveness", (0, -1, 6.5, "6", True, None)),
    ]:
        for value in values:
            assert problems(changed(task, (("sampling_budget", field), value)), TASK), (
                field,
                value,
            )
    assert problems(
        changed(oversize_task(), (("sampling_budget", "rounding"), "round")), TASK
    )

    oversize = oversize_task()
    assert oversize["reason_codes"] == []
    assert problems(oversize, TASK) == []
    assert problems(changed(task, (("notices",), ["box_side_over_advisory"])), TASK)
    assert problems(changed(oversize, (("notices",), [])), TASK)
    assert problems(without(task, ("notices",)), TASK)
    assert problems(changed(task, (("notices",), "box_side_over_advisory")), TASK)
    assert problems(changed(oversize, (("notices",), ["other_notice"])), TASK)
    assert problems(
        changed(
            oversize,
            (("notices",), ["box_side_over_advisory", "box_side_over_advisory"]),
        ),
        TASK,
    )
    blocked = blocked_oversize_task()
    assert blocked["notices"] == ["box_side_over_advisory"]
    assert problems(blocked, TASK) == []
    assert problems(changed(blocked, (("reason_codes",), [])), TASK)
