"""One self-labelled synthetic M3.1 data set whose seven contracts agree by construction.

This is a synthetic engineering fixture only. It is not a G11 scientific decision and does not
authorize preparation or docking. The records are derived from shared constants and the
provided protocol so the receptor, ligands, atom mappings, boxes, tasks and audit describe the
same receptor, control ligand, boxes and sampling budgets. The ligand conformer ids are the
ids really derived from the ligand state id, the protocol embedding parameters and the
protocol seeds; the ligand state id stays the synthetic constant below because it cannot be
derived without RDKit and this fixture must keep running without RDKit. ``MUTATIONS`` carries
60 entries: 48 stay schema-valid on their own and are refused only by the link rules, and 12
are refused by the record's own schema before any link rule runs.
"""

from __future__ import annotations

import copy
import hashlib
import json
from typing import Any

import pytest
from test_dock_preparation_schemas import (
    atom_mapping_record,
    control_atom_mapping_record,
    control_ligand_record,
    file_ref,
    ligand_record,
    native_control,
    receptor_record,
)
from test_docking_protocol import synthetic_protocol

from rnp.docking import oversize_budget, validate_protocol
from rnp.docking.ligand import conformer_id

ENTRY = "9ZZZ"
CONTROL_COMP = "LIG"
CONTROL_CHAIN = "L"
RECEPTOR_ID = "REC-0123456789ab"
ASSEMBLY_ID = "1"
PAIR_ID = "PAIR-0123456789ab"
LIGAND_STATE_ID = "LSTATE-0123456789ab"
CANDIDATE_STRUCTURE_ID = "STR0001"
CONTROL_POCKET_ID = "9ZZZ-GLU104"
WIDE_POCKET_ID = "9ZZZ-GLU104-SITE"
HUGE_POCKET_ID = "9ZZZ-GLU104-WIDE"
FROZEN_FILE = {"file": "9ZZZ/9ZZZ.cif", "sha256": "c" * 64}
TASK_IDS = (
    "TASK-000000000001",
    "TASK-000000000002",
    "TASK-000000000003",
    "TASK-000000000004",
    "TASK-000000000005",
)

# Conformer ids of the default synthetic protocol, derived once at import time from the same
# pure function the ligand library uses; synthetic_preparation() derives them again for any
# protocol it is given, so these constants only feed MUTATIONS, which always mutate the
# default data set.
_DEFAULT_LIGAND_RULES = synthetic_protocol()["preparation"]["ligand"]
_DEFAULT_PARAMETERS = {
    "force_field_optimize": _DEFAULT_LIGAND_RULES["force_field_optimize"],
    "force_field": _DEFAULT_LIGAND_RULES["force_field"],
}
CANDIDATE_CONFORMER_ID = conformer_id(
    LIGAND_STATE_ID,
    _DEFAULT_PARAMETERS,
    _DEFAULT_LIGAND_RULES["embedding_seeds"][0],
)
CONTROL_CONFORMER_ID = conformer_id(
    LIGAND_STATE_ID,
    _DEFAULT_PARAMETERS,
    _DEFAULT_LIGAND_RULES["embedding_seeds"][1],
)
RECEPTOR_SCHEMA = "dock_receptor_preparation"
LIGAND_SCHEMA = "dock_ligand_preparation"
MAPPING_SCHEMA = "dock_atom_mapping"
BOX_SCHEMA = "dock_box"
TASK_SCHEMA = "dock_task"


def _digest(label: str) -> str:
    return hashlib.sha256(f"synthetic-dock-linked-{label}".encode()).hexdigest()


def _canonical_bytes(value: Any) -> bytes:
    return json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")


def _sha256_json(value: Any) -> str:
    return hashlib.sha256(_canonical_bytes(value)).hexdigest()


def _candidate_source() -> dict[str, str]:
    return {"kind": "registered_structure", "structure_id": CANDIDATE_STRUCTURE_ID}


def _control_source() -> dict[str, str]:
    return {
        "kind": "frozen_control",
        "pdb_id": ENTRY,
        "control_comp_id": CONTROL_COMP,
        "control_label_asym_id": CONTROL_CHAIN,
        "structure_file_sha256": FROZEN_FILE["sha256"],
    }


def _receptor_outputs() -> dict[str, dict[str, str]]:
    return {
        "receptor_pdbqt": file_ref("receptor/9ZZZ_A.pdbqt", _digest("receptor_pdbqt")),
        "receptor_pdb": file_ref("receptor/9ZZZ_A.pdb", _digest("receptor_pdb")),
    }


def _candidate_outputs() -> dict[str, Any]:
    return {
        "ligand_sdf": file_ref("ligands/STR0001.sdf", _digest("candidate_sdf")),
        "ligand_pdbqt": file_ref("ligands/STR0001.pdbqt", _digest("candidate_pdbqt")),
        "crystal_reference": None,
    }


def _control_outputs() -> dict[str, Any]:
    return {
        "ligand_sdf": file_ref("ligands/9ZZZ_LIG.sdf", _digest("control_sdf")),
        "ligand_pdbqt": file_ref("ligands/9ZZZ_LIG.pdbqt", _digest("control_pdbqt")),
        "crystal_reference": file_ref(
            "ligands/9ZZZ_LIG_crystal.sdf", _digest("control_crystal_reference")
        ),
    }


ATOM_MAP_FILES = {
    "candidate": file_ref("mappings/STR0001.json", _digest("candidate_atom_map")),
    "control": file_ref("mappings/9ZZZ_LIG.json", _digest("control_atom_map")),
}


def _native_control_row() -> dict[str, Any]:
    return {
        "comp_id": CONTROL_COMP,
        "label_asym_id": CONTROL_CHAIN,
        "auth_asym_id": "C",
        "auth_seq_num": 501,
        "ins_code": "",
        "decision": "separated",
        "reason": "synthetic protocol decision",
    }


def _alternate_row(chain: str, auth_seq_num: int, altloc: str) -> dict[str, Any]:
    return {
        "label_asym_id": chain,
        "entity_seq_id": 5,
        "auth_seq_num": auth_seq_num,
        "ins_code": "",
        "residue": "SER",
        "altloc_ids": ["A", "B"],
        "selection": "selected",
        "selected_altloc": altloc,
        "basis": "synthetic occupancy rule",
    }


def _receptor(identity: str) -> dict[str, Any]:
    base = receptor_record()
    return {
        "schema_version": "1.0",
        "receptor_id": RECEPTOR_ID,
        "assembly_id": ASSEMBLY_ID,
        "protocol_id": identity,
        "status": "prepared",
        "source": {
            "acquisition_id": base["source"]["acquisition_id"],
            "acquisition_record_sha256": base["source"]["acquisition_record_sha256"],
            "structure_file": dict(FROZEN_FILE),
            "model_count": 1,
            "requires_symmetry_expansion": False,
        },
        "retained_protein_chains": [
            {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"},
            {"entity_id": "1", "label_asym_id": "B", "auth_asym_id": "B"},
        ],
        "component_decisions": {
            "water": [],
            "metal": [],
            "cofactor": [],
            "native_control": [_native_control_row()],
            "other_ligand": [],
        },
        "alternate_conformer_decisions": [
            _alternate_row("A", 25, "A"),
            _alternate_row("B", 26, "B"),
        ],
        "missing_atom_residues": [],
        "nonstandard_residue_decisions": [],
        "protonation_assignments": copy.deepcopy(base["protonation_assignments"]),
        "outputs": _receptor_outputs(),
        "reason_codes": [],
    }


def _embedding_parameters(protocol: dict[str, Any]) -> dict[str, Any]:
    rules = protocol["preparation"]["ligand"]
    return {
        "force_field_optimize": rules["force_field_optimize"],
        "force_field": rules["force_field"],
    }


def _charge_declared(protocol: dict[str, Any]) -> bool:
    return (
        protocol["preparation"]["ligand"]["charge_difference_policy"]
        == "allow_declared_difference"
    )


def _candidate_ligand(
    identity: str, protocol: dict[str, Any], seed: int
) -> dict[str, Any]:
    record = ligand_record()
    record["ligand_source"] = _candidate_source()
    record["ligand_state_id"] = LIGAND_STATE_ID
    record["conformer_id"] = conformer_id(
        LIGAND_STATE_ID, _embedding_parameters(protocol), seed
    )
    record["protocol_id"] = identity
    record["status"] = "prepared"
    record["embedding_seed"] = seed
    record["embedding_parameters"] = _embedding_parameters(protocol)
    record["net_charge_change_declared"] = _charge_declared(protocol)
    record["outputs"] = _candidate_outputs()
    record["reason_codes"] = []
    return record


def _control_ligand(
    identity: str, protocol: dict[str, Any], seed: int
) -> dict[str, Any]:
    record = control_ligand_record()
    record["ligand_source"] = _control_source()
    record["ligand_state_id"] = LIGAND_STATE_ID
    record["conformer_id"] = conformer_id(
        LIGAND_STATE_ID, _embedding_parameters(protocol), seed
    )
    record["protocol_id"] = identity
    record["status"] = "prepared"
    record["embedding_seed"] = seed
    record["embedding_parameters"] = _embedding_parameters(protocol)
    record["net_charge_change_declared"] = _charge_declared(protocol)
    record["outputs"] = _control_outputs()
    record["reason_codes"] = []
    return record


def _mapping(
    identity: str,
    source: dict[str, Any],
    conformer: str,
    files: dict[str, Any],
    *,
    control: bool,
    tolerance: float,
) -> dict[str, Any]:
    record = control_atom_mapping_record() if control else atom_mapping_record()
    record["ligand_source"] = copy.deepcopy(source)
    record["ligand_state_id"] = LIGAND_STATE_ID
    record["conformer_id"] = conformer
    record["protocol_id"] = identity
    record["status"] = "prepared"
    record["files"] = {
        "ligand_sdf": copy.deepcopy(files["ligand_sdf"]),
        "ligand_pdbqt": copy.deepcopy(files["ligand_pdbqt"]),
    }
    record["reconstruction"] = {
        "heavy_atom_graph_match": True,
        "bond_orders_match": True,
        "aromaticity_match": True,
        "formal_charges_match": True,
        "partial_charges_valid": True,
        "stereo_match": True,
        "atom_counts_match": True,
        "max_coordinate_deviation_angstrom": tolerance / 2,
        "declared_coordinate_tolerance_angstrom": tolerance,
    }
    record["reason_codes"] = []
    return record


def _accommodation_check(source: dict[str, Any], conformer: str) -> dict[str, Any]:
    return {
        "ligand_source": copy.deepcopy(source),
        "ligand_state_id": LIGAND_STATE_ID,
        "conformer_id": conformer,
        "status": "within_box",
        "extent_angstrom": {"x": 5.0, "y": 4.0, "z": 3.0},
        "remaining_clearance_angstrom": {"x": 1.75, "y": 2.25, "z": 2.75},
        "exceeding_axes": [],
    }


def _control_basis() -> dict[str, Any]:
    return {
        "kind": "control_atoms",
        "control_comp_id": CONTROL_COMP,
        "control_label_asym_id": CONTROL_CHAIN,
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
    }


def _site_basis() -> dict[str, Any]:
    return {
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
    }


def _box(
    protocol: dict[str, Any],
    identity: str,
    *,
    pocket_id: str,
    site_evidence_type: str,
    size: dict[str, float],
    basis: dict[str, Any],
    sources: tuple[dict[str, Any], dict[str, Any]],
    conformers: tuple[str, str],
) -> dict[str, Any]:
    rule = protocol["box"]["by_site_evidence_type"][site_evidence_type]
    advisory = protocol["box"]["advisory_threshold_angstrom"]
    max_side = protocol["box"]["max_side_angstrom"]
    largest = max(size[axis] for axis in ("x", "y", "z"))
    return {
        "schema_version": "1.0",
        "protocol_id": identity,
        "receptor_id": RECEPTOR_ID,
        "pocket_id": pocket_id,
        "site_evidence_type": site_evidence_type,
        "units": "angstrom",
        "center_angstrom": {"x": 0.0, "y": 0.0, "z": 0.0},
        "size_angstrom": dict(size),
        "algorithm": rule["algorithm"],
        "padding_definition": rule["padding_definition"],
        "padding_angstrom": rule["padding_angstrom"],
        "ligand_clearance_angstrom": rule["ligand_clearance_angstrom"],
        "oversize": {
            "advisory_threshold_angstrom": advisory,
            "max_side_angstrom": max_side,
            "largest_side_angstrom": largest,
            "advisory_exceeded": largest > advisory,
        },
        "basis": basis,
        "ligand_accommodation_checks": [
            _accommodation_check(sources[0], conformers[0]),
            _accommodation_check(sources[1], conformers[1]),
        ],
    }


def _task(
    protocol: dict[str, Any],
    identity: str,
    *,
    task_id: str,
    role: str,
    source: dict[str, Any],
    conformer: str,
    box: dict[str, Any],
    box_sha256: str,
    receptor_outputs: dict[str, dict[str, str]],
    ligand_outputs: dict[str, Any],
    atom_map_ref: dict[str, str],
) -> dict[str, Any]:
    expected = oversize_budget(protocol, box["oversize"]["largest_side_angstrom"])
    prepared = expected["status"] == "prepared"
    base = protocol["sampling"]["exhaustiveness"]
    if prepared and expected["advisory_exceeded"]:
        budget = {
            "exhaustiveness": base,
            "oversize_multiplier": expected["oversize_multiplier"],
            "rounding": expected["rounding"],
            "effective_exhaustiveness": expected["effective_exhaustiveness"],
        }
        notices = ["box_side_over_advisory"]
    else:
        budget = {
            "exhaustiveness": base,
            "oversize_multiplier": None,
            "rounding": None,
            "effective_exhaustiveness": base,
        }
        notices = []
    if prepared:
        status = "prepared"
        reason_codes: list[str] = []
        input_files = {
            "receptor_pdbqt": copy.deepcopy(receptor_outputs["receptor_pdbqt"]),
            "receptor_pdb": copy.deepcopy(receptor_outputs["receptor_pdb"]),
            "ligand_sdf": copy.deepcopy(ligand_outputs["ligand_sdf"]),
            "ligand_pdbqt": copy.deepcopy(ligand_outputs["ligand_pdbqt"]),
            "atom_map": copy.deepcopy(atom_map_ref),
        }
    else:
        status = "blocked"
        reason_codes = [expected["reason_code"]]
        input_files = {}
    return {
        "schema_version": "1.0",
        "task_id": task_id,
        "role": role,
        "pair_id": PAIR_ID,
        "ligand_source": copy.deepcopy(source),
        "receptor_id": RECEPTOR_ID,
        "assembly_id": ASSEMBLY_ID,
        "ligand_state_id": LIGAND_STATE_ID,
        "conformer_id": conformer,
        "protocol_id": identity,
        "pocket_id": box["pocket_id"],
        "box_sha256": box_sha256,
        "sampling_budget": budget,
        "status": status,
        "notices": notices,
        "reason_codes": reason_codes,
        "input_files": input_files,
    }


def _tasks(
    protocol: dict[str, Any],
    identity: str,
    boxes: list[dict[str, Any]],
    receptor_outputs: dict[str, dict[str, str]],
    candidate_outputs: dict[str, Any],
    control_outputs: dict[str, Any],
    candidate_conformer: str,
    control_conformer: str,
) -> list[dict[str, Any]]:
    box_hashes = [_sha256_json(box) for box in boxes]
    specs = (
        (
            TASK_IDS[0],
            "candidate",
            _candidate_source(),
            candidate_conformer,
            boxes[0],
            box_hashes[0],
            candidate_outputs,
            ATOM_MAP_FILES["candidate"],
        ),
        (
            TASK_IDS[1],
            "native_reference",
            _control_source(),
            control_conformer,
            boxes[0],
            box_hashes[0],
            control_outputs,
            ATOM_MAP_FILES["control"],
        ),
        (
            TASK_IDS[2],
            "candidate",
            _candidate_source(),
            candidate_conformer,
            boxes[1],
            box_hashes[1],
            candidate_outputs,
            ATOM_MAP_FILES["candidate"],
        ),
        (
            TASK_IDS[3],
            "native_reference",
            _control_source(),
            control_conformer,
            boxes[1],
            box_hashes[1],
            control_outputs,
            ATOM_MAP_FILES["control"],
        ),
        (
            TASK_IDS[4],
            "candidate",
            _candidate_source(),
            candidate_conformer,
            boxes[2],
            box_hashes[2],
            candidate_outputs,
            ATOM_MAP_FILES["candidate"],
        ),
    )
    return [
        _task(
            protocol,
            identity,
            task_id=task_id,
            role=role,
            source=source,
            conformer=conformer,
            box=box,
            box_sha256=box_sha256,
            receptor_outputs=receptor_outputs,
            ligand_outputs=ligand_outputs,
            atom_map_ref=atom_map_ref,
        )
        for (
            task_id,
            role,
            source,
            conformer,
            box,
            box_sha256,
            ligand_outputs,
            atom_map_ref,
        ) in specs
    ]


def _audit(
    identity: str,
    records: dict[str, list[dict[str, Any]]],
    protocol_sha: str,
    protocol_bytes: int,
) -> dict[str, Any]:
    tasks = records[TASK_SCHEMA]
    summary = {
        "tasks": len(tasks),
        "prepared": sum(1 for task in tasks if task["status"] == "prepared"),
        "blocked": sum(1 for task in tasks if task["status"] == "blocked"),
        "roles": {
            "candidate": sum(1 for task in tasks if task["role"] == "candidate"),
            "native_reference": sum(
                1 for task in tasks if task["role"] == "native_reference"
            ),
        },
        "receptors": len(records[RECEPTOR_SCHEMA]),
        "ligands": len(records[LIGAND_SCHEMA]),
        "boxes": len(records[BOX_SCHEMA]),
        "atom_maps": len(records[MAPPING_SCHEMA]),
    }
    return {
        "schema_version": "1.0",
        "generated_by": "rnp dock prepare",
        "stage_status": "partial" if summary["blocked"] else "complete",
        "config": {"path": "run.yaml", "sha256": _digest("config")},
        "species": "Homo_sapiens",
        "protocol_id": identity,
        "protocol_sha256": protocol_sha,
        "parents": [
            {
                "stage": "receptors review",
                "dir": "results/synthetic/receptors_review",
                "audit": "receptors_review_audit.json",
                "audit_sha256": _digest("parent-audit"),
                "stage_status": "complete",
                "status_override": False,
            }
        ],
        "inputs": [
            {
                "path": "protocol.json",
                "sha256": protocol_sha,
                "bytes": protocol_bytes,
            },
            {
                "path": "results/synthetic/receptors_review/reviewed_receptors.jsonl",
                "sha256": _digest("reviewed-receptors"),
                "bytes": 2,
            },
        ],
        "receptor_preparations_sha256": _sha256_json(records[RECEPTOR_SCHEMA]),
        "ligand_preparations_sha256": _sha256_json(records[LIGAND_SCHEMA]),
        "atom_maps_sha256": _sha256_json(records[MAPPING_SCHEMA]),
        "dock_boxes_sha256": _sha256_json(records[BOX_SCHEMA]),
        "dock_tasks_sha256": _sha256_json(records[TASK_SCHEMA]),
        "tools": [
            {
                "name": "synthetic-preparation-helper",
                "version": "0.0.0",
                "binary_path": "tools/synthetic-helper",
                "binary_sha256": _digest("tool-binary"),
            }
        ],
        "summary": summary,
        "tasks": [
            {
                "task_id": task["task_id"],
                "status": task["status"],
                "reason_codes": list(task["reason_codes"]),
            }
            for task in tasks
        ],
    }


def full_assembly_protocol() -> dict[str, Any]:
    """Return the default protocol with every protein chain of the assembly retained.

    Only ``protein_chain_policy`` differs from :func:`synthetic_protocol`, so the receptor
    record built from it keeps both example chains. Its ``protocol_id`` is derived again and
    differs from the default; pass it to :func:`synthetic_preparation` explicitly.
    """
    protocol = synthetic_protocol()
    protocol["preparation"]["receptor"]["protein_chain_policy"] = (
        "all_assembly_protein_chains"
    )
    return protocol


def synthetic_preparation(
    protocol: dict[str, Any] | None = None,
) -> tuple[
    dict[str, Any],
    dict[str, list[dict[str, Any]]],
    dict[str, Any],
]:
    """Return ``(protocol, records, audit)`` as one consistently linked synthetic data set.

    This is a synthetic engineering fixture, not a G11 scientific decision. When ``protocol``
    is omitted, the default protocol keeps only the declared receptor chain, so the receptor
    record lists one retained chain and its derived ``protocol_id`` is unchanged. Tests that
    need the two-chain example pass :func:`full_assembly_protocol` explicitly. Records derive
    from the constants and the protocol so the seven M3.1 contracts agree by construction.
    """
    if protocol is None:
        protocol = synthetic_protocol()
    identity = validate_protocol(protocol)
    canonical = _canonical_bytes(protocol)
    protocol_sha = hashlib.sha256(canonical).hexdigest()
    coordinate_tolerance = protocol["tolerances"]["prepared_coordinate_angstrom"]
    seeds = protocol["preparation"]["ligand"]["embedding_seeds"]
    candidate_seed = seeds[0]
    control_seed = seeds[1] if len(seeds) > 1 else seeds[0]
    parameters = _embedding_parameters(protocol)
    candidate_conformer = conformer_id(LIGAND_STATE_ID, parameters, candidate_seed)
    control_conformer = conformer_id(LIGAND_STATE_ID, parameters, control_seed)
    candidate_source = _candidate_source()
    control_source = _control_source()
    receptor = _receptor(identity)
    chain_policy = protocol["preparation"]["receptor"]["protein_chain_policy"]
    if chain_policy == "declared_receptor_chain_only":
        receptor["retained_protein_chains"] = receptor["retained_protein_chains"][:1]
        receptor["alternate_conformer_decisions"] = receptor["alternate_conformer_decisions"][:1]
    candidate_ligand = _candidate_ligand(identity, protocol, candidate_seed)
    control_ligand = _control_ligand(identity, protocol, control_seed)
    receptors = [receptor]
    ligands = [candidate_ligand, control_ligand]
    mappings = [
        _mapping(
            identity,
            candidate_source,
            candidate_conformer,
            candidate_ligand["outputs"],
            control=False,
            tolerance=coordinate_tolerance,
        ),
        _mapping(
            identity,
            control_source,
            control_conformer,
            control_ligand["outputs"],
            control=True,
            tolerance=coordinate_tolerance,
        ),
    ]
    sources = (candidate_source, control_source)
    conformers = (candidate_conformer, control_conformer)
    boxes = [
        _box(
            protocol,
            identity,
            pocket_id=CONTROL_POCKET_ID,
            site_evidence_type="native_ligand",
            size={"x": 10.0, "y": 10.0, "z": 10.0},
            basis=_control_basis(),
            sources=sources,
            conformers=conformers,
        ),
        _box(
            protocol,
            identity,
            pocket_id=WIDE_POCKET_ID,
            site_evidence_type="literature",
            size={"x": 31.5, "y": 10.0, "z": 10.0},
            basis=_site_basis(),
            sources=sources,
            conformers=conformers,
        ),
        _box(
            protocol,
            identity,
            pocket_id=HUGE_POCKET_ID,
            site_evidence_type="pocket_detection",
            size={"x": 34.0, "y": 10.0, "z": 10.0},
            basis=_site_basis(),
            sources=sources,
            conformers=conformers,
        ),
    ]
    tasks = _tasks(
        protocol,
        identity,
        boxes,
        receptor["outputs"],
        candidate_ligand["outputs"],
        control_ligand["outputs"],
        candidate_conformer,
        control_conformer,
    )
    records = {
        RECEPTOR_SCHEMA: receptors,
        LIGAND_SCHEMA: ligands,
        MAPPING_SCHEMA: mappings,
        BOX_SCHEMA: boxes,
        TASK_SCHEMA: tasks,
    }
    audit = _audit(identity, records, protocol_sha, len(canonical))
    return protocol, records, audit


class _Sentinel:
    def __init__(self, name: str) -> None:
        self.name = name

    def __repr__(self) -> str:
        return self.name


DELETE = _Sentinel("DELETE")
DUPLICATE = _Sentinel("DUPLICATE")


def _param(
    schema_name: str,
    index: int,
    path: tuple[Any, ...],
    value: Any,
    expected: str,
    *,
    id: str,
) -> pytest.ParameterSet:
    return pytest.param(schema_name, index, path, value, expected, id=id)


MUTATIONS = [
    # C1: protocol_id agreement (all five record kinds)
    _param(
        RECEPTOR_SCHEMA,
        0,
        ("protocol_id",),
        "PROT-" + "d" * 64,
        "protocol_id",
        id="C1-protocol-id",
    ),
    # R1: receptor key uniqueness
    _param(
        RECEPTOR_SCHEMA,
        0,
        (),
        DUPLICATE,
        "duplicate receptor key",
        id="R1-duplicate-receptor",
    ),
    # R2: retained chain label uniqueness
    _param(
        RECEPTOR_SCHEMA,
        0,
        ("retained_protein_chains", 1, "label_asym_id"),
        "A",
        "retained_protein_chains.label_asym_id",
        id="R2-duplicate-retained-chain",
    ),
    # R3: residue list chain membership and locator uniqueness
    _param(
        RECEPTOR_SCHEMA,
        0,
        ("protonation_assignments", 0, "label_asym_id"),
        "C",
        "protonation_assignments[0].label_asym_id",
        id="R3-unretained-residue-chain",
    ),
    _param(
        RECEPTOR_SCHEMA,
        0,
        ("alternate_conformer_decisions", 1, "label_asym_id"),
        "A",
        "duplicate residue locator",
        id="R3-duplicate-residue-locator",
    ),
    # G1: ligand key uniqueness
    _param(
        LIGAND_SCHEMA,
        0,
        (),
        DUPLICATE,
        "duplicate ligand key",
        id="G1-duplicate-ligand",
    ),
    # G2: embedding seed belongs to the protocol seeds
    _param(
        LIGAND_SCHEMA,
        0,
        ("embedding_seed",),
        17,
        "embedding_seed",
        id="G2-embedding-seed-outside-protocol",
    ),
    # G3: embedding parameters equal the protocol ligand section
    _param(
        LIGAND_SCHEMA,
        0,
        ("embedding_parameters", "force_field"),
        "uff",
        "embedding_parameters",
        id="G3-embedding-parameters-differ",
    ),
    # G4: net_charge_change_declared equals the protocol policy
    _param(
        LIGAND_SCHEMA,
        0,
        ("net_charge_change_declared",),
        True,
        "net_charge_change_declared",
        id="G4-charge-change-declared-differs",
    ),
    # G5: frozen control matches a receptor file and separated native-control row
    _param(
        LIGAND_SCHEMA,
        1,
        ("ligand_source", "structure_file_sha256"),
        "d" * 64,
        "frozen control does not match",
        id="G5-frozen-control-file-mismatch",
    ),
    # M1: atom mapping key uniqueness and resolution to one ligand record
    _param(
        MAPPING_SCHEMA,
        0,
        ("ligand_state_id",),
        "LSTATE-ffffffffffff",
        "atom mapping key must resolve",
        id="M1-mapping-key-unresolved",
    ),
    _param(
        MAPPING_SCHEMA,
        0,
        (),
        DUPLICATE,
        "duplicate atom mapping key",
        id="M1-duplicate-mapping",
    ),
    # M2: mapping files equal ligand outputs
    _param(
        MAPPING_SCHEMA,
        0,
        ("files", "ligand_sdf", "sha256"),
        "e" * 64,
        "files.ligand_sdf",
        id="M2-mapping-sdf-sha-mismatch",
    ),
    _param(
        MAPPING_SCHEMA,
        0,
        ("files", "ligand_pdbqt", "path"),
        "ligands/OTHER.pdbqt",
        "files.ligand_pdbqt",
        id="M2-mapping-pdbqt-path-mismatch",
    ),
    # M3: registered structures name each source heavy atom 'idx:<source_atom_index>'
    _param(
        MAPPING_SCHEMA,
        0,
        ("mappings", 0, "source_atom_id"),
        "C1",
        "idx:",
        id="M3-registered-heavy-source-id-format",
    ),
    # M4: control source-hydrogen rows may not exceed native_control.hydrogen_atom_count
    # (the control mapping's six hydrogen rows are all source or equivalent, so lowering
    # the declared native hydrogen count is the mutation that breaks the bound)
    _param(
        LIGAND_SCHEMA,
        1,
        ("native_control", "hydrogen_atom_count"),
        5,
        "hydrogen_atom_count",
        id="M4-control-source-hydrogen-rows-exceed-native-count",
    ),
    # B1: box key uniqueness
    _param(
        BOX_SCHEMA,
        0,
        (),
        DUPLICATE,
        "duplicate box key",
        id="B1-duplicate-box",
    ),
    # B2: box follows its protocol site-evidence rule
    _param(
        BOX_SCHEMA,
        0,
        ("padding_angstrom",),
        4.0,
        "padding_angstrom",
        id="B2-padding-differs-from-rule",
    ),
    # B3: oversize summary agrees with protocol and size
    _param(
        BOX_SCHEMA,
        0,
        ("oversize", "largest_side_angstrom"),
        11.0,
        "oversize.largest_side_angstrom",
        id="B3-largest-side-mismatch",
    ),
    _param(
        BOX_SCHEMA,
        0,
        ("oversize", "max_side_angstrom"),
        33.0,
        "oversize.max_side_angstrom",
        id="B3-max-side-mismatch",
    ),
    _param(
        BOX_SCHEMA,
        0,
        ("oversize", "advisory_exceeded"),
        True,
        "oversize.advisory_exceeded",
        id="B3-advisory-exceeded-mismatch",
    ),
    # B4: box receptor exists
    _param(
        BOX_SCHEMA,
        0,
        ("receptor_id",),
        "REC-ffffffffffff",
        "no receptor preparation record",
        id="B4-box-receptor-missing",
    ),
    # B5: box basis refers to receptor control or retained chains
    _param(
        BOX_SCHEMA,
        0,
        ("basis", "control_label_asym_id"),
        "D",
        "separated native_control",
        id="B5-control-chain-not-separated",
    ),
    _param(
        BOX_SCHEMA,
        1,
        ("basis", "residues", 0, "label_asym_id"),
        "Z",
        "basis.residues[0].label_asym_id",
        id="B5-site-residue-chain-not-retained",
    ),
    _param(
        BOX_SCHEMA,
        1,
        ("basis", "atoms", 0, "label_asym_id"),
        "Z",
        "basis.atoms[0].label_asym_id",
        id="B5-site-atom-chain-not-retained",
    ),
    # B6: box accommodation keys resolve and are unique
    _param(
        BOX_SCHEMA,
        0,
        ("ligand_accommodation_checks", 0, "conformer_id"),
        "CONF-ffffffffffff",
        "ligand_accommodation_checks[0]",
        id="B6-accommodation-key-unresolved",
    ),
    _param(
        BOX_SCHEMA,
        0,
        (
            ("ligand_accommodation_checks", 1, "ligand_source"),
            ("ligand_accommodation_checks", 1, "conformer_id"),
        ),
        (
            {"kind": "registered_structure", "structure_id": "STR0001"},
            CANDIDATE_CONFORMER_ID,
        ),
        "duplicate ligand key within box",
        id="B6-duplicate-accommodation-key",
    ),
    # T1: task id uniqueness
    _param(
        TASK_SCHEMA,
        0,
        (),
        DUPLICATE,
        "duplicate task id",
        id="T1-duplicate-task",
    ),
    # T2: task receptor key resolves
    _param(
        TASK_SCHEMA,
        0,
        ("assembly_id",),
        "2",
        "assembly_id",
        id="T2-task-receptor-unresolved",
    ),
    # T3: task ligand key resolves to ligand and atom mapping
    _param(
        TASK_SCHEMA,
        0,
        ("ligand_state_id",),
        "LSTATE-ffffffffffff",
        "ligand preparation record",
        id="T3-task-ligand-unresolved",
    ),
    _param(
        TASK_SCHEMA,
        0,
        ("conformer_id",),
        "CONF-ffffffffffff",
        "atom mapping record",
        id="T3-task-atom-mapping-unresolved",
    ),
    # T4: task box key resolves
    _param(
        TASK_SCHEMA,
        0,
        ("pocket_id",),
        "NOSUCH-POCKET",
        "box record",
        id="T4-task-box-unresolved",
    ),
    # T5: native reference agrees with receptor file and control row
    _param(
        TASK_SCHEMA,
        1,
        ("ligand_source", "structure_file_sha256"),
        "d" * 64,
        "structure_file_sha256",
        id="T5-native-reference-sha-mismatch",
    ),
    _param(
        TASK_SCHEMA,
        1,
        ("ligand_source", "control_label_asym_id"),
        "D",
        "native_control",
        id="T5-native-reference-row-mismatch",
    ),
    # T6: sampling budget closure
    _param(
        TASK_SCHEMA,
        0,
        ("sampling_budget", "exhaustiveness"),
        4,
        "sampling_budget.exhaustiveness",
        id="T6-base-exhaustiveness-mismatch",
    ),
    _param(
        TASK_SCHEMA,
        4,
        ("sampling_budget", "effective_exhaustiveness"),
        4,
        "sampling_budget.effective_exhaustiveness",
        id="T6-blocked-task-effective-exhaustiveness",
    ),
    _param(
        TASK_SCHEMA,
        0,
        ("pocket_id",),
        "9ZZZ-GLU104-WIDE",
        "expected 'blocked'",
        id="T6-prepared-task-on-blocked-box",
    ),
    _param(
        TASK_SCHEMA,
        2,
        ("sampling_budget", "oversize_multiplier"),
        3.0,
        "sampling_budget.oversize_multiplier",
        id="T6-oversize-multiplier-mismatch",
    ),
    _param(
        TASK_SCHEMA,
        2,
        ("sampling_budget", "rounding"),
        "floor",
        "sampling_budget.rounding",
        id="T6-oversize-rounding-mismatch",
    ),
    _param(
        TASK_SCHEMA,
        2,
        ("sampling_budget", "effective_exhaustiveness"),
        7,
        "sampling_budget.effective_exhaustiveness",
        id="T6-oversize-effective-exhaustiveness-mismatch",
    ),
    _param(
        TASK_SCHEMA,
        0,
        ("sampling_budget", "effective_exhaustiveness"),
        4,
        "sampling_budget.effective_exhaustiveness",
        id="T6-below-advisory-effective-exhaustiveness",
    ),
    # T7: prepared task requires prepared records; a single-field status change is
    # schema-refused because a blocked ligand record needs a reason code.
    _param(
        LIGAND_SCHEMA,
        0,
        ("status",),
        "blocked",
        "reason_codes",
        id="schema-refused-T7-ligand-status-blocked",
    ),
    # T8: task input files equal resolved record outputs
    _param(
        TASK_SCHEMA,
        0,
        ("input_files", "receptor_pdbqt", "path"),
        "receptor/OTHER.pdbqt",
        "input_files.receptor_pdbqt",
        id="T8-receptor-pdbqt-path-mismatch",
    ),
    _param(
        TASK_SCHEMA,
        0,
        ("input_files", "receptor_pdb", "sha256"),
        "f" * 64,
        "input_files.receptor_pdb",
        id="T8-receptor-pdb-sha-mismatch",
    ),
    _param(
        TASK_SCHEMA,
        0,
        ("input_files", "ligand_sdf", "path"),
        "ligands/OTHER.sdf",
        "input_files.ligand_sdf",
        id="T8-ligand-sdf-path-mismatch",
    ),
    _param(
        TASK_SCHEMA,
        0,
        ("input_files", "ligand_pdbqt", "sha256"),
        "f" * 64,
        "input_files.ligand_pdbqt",
        id="T8-ligand-pdbqt-sha-mismatch",
    ),
    # N1-N9: M3.2 crystal reference and native control schema rules.
    # Every entry is refused by the record's own schema before any link rule runs.
    _param(
        LIGAND_SCHEMA,
        0,
        ("outputs", "crystal_reference"),
        file_ref("ligands/STR0001_crystal.sdf", _digest("candidate_crystal_reference")),
        "outputs.crystal_reference",
        id="schema-refused-N1-registered-crystal-reference",
    ),
    _param(
        LIGAND_SCHEMA,
        0,
        ("native_control",),
        native_control(),
        "native_control",
        id="schema-refused-N2-registered-native-control",
    ),
    _param(
        LIGAND_SCHEMA,
        1,
        ("native_control",),
        None,
        "native_control",
        id="schema-refused-N3-control-native-control-null",
    ),
    _param(
        LIGAND_SCHEMA,
        1,
        ("outputs", "crystal_reference"),
        None,
        "outputs.crystal_reference",
        id="schema-refused-N4-prepared-control-crystal-reference-null",
    ),
    _param(
        LIGAND_SCHEMA,
        1,
        ("native_control", "start_conformer_rmsd_angstrom"),
        0,
        "start_conformer_rmsd_angstrom",
        id="schema-refused-N5-control-rmsd-zero",
    ),
    _param(
        LIGAND_SCHEMA,
        1,
        ("native_control", "reference_stereo_status"),
        "not_assessed",
        "reference_stereo_status",
        id="schema-refused-N6-prepared-control-stereo-not-assessed",
    ),
    _param(
        LIGAND_SCHEMA,
        1,
        ("embedding_seed",),
        None,
        "embedding_seed",
        id="schema-refused-N7-control-rmsd-without-seed",
    ),
    _param(
        LIGAND_SCHEMA,
        0,
        (("status",), ("reason_codes",)),
        ("blocked", ["stereo_unspecified"]),
        "stereo_preservation.status",
        id="schema-refused-N8-blocked-stereo-unspecified-preserved",
    ),
    _param(
        LIGAND_SCHEMA,
        0,
        (("status",), ("reason_codes",)),
        ("blocked", ["control_bonds_incomplete"]),
        "ligand_source.kind",
        id="schema-refused-N9-blocked-registered-control-bonds-incomplete",
    ),
    _param(
        LIGAND_SCHEMA,
        1,
        ("native_control", "heavy_atom_count"),
        None,
        "native_control.heavy_atom_count",
        id="schema-refused-N10-prepared-control-heavy-count-null",
    ),
    # K1: the conformer id must be the one derived from the recorded seed and parameters.
    # The candidate keeps its old conformer id, so the derivation no longer matches.
    _param(
        LIGAND_SCHEMA,
        0,
        ("embedding_seed",),
        202,
        "conformer_id",
        id="K1-candidate-seed-changed-with-stale-conformer-id",
    ),
    # K2: net charge against the reference charge of the ligand source
    _param(
        LIGAND_SCHEMA,
        0,
        ("net_charge",),
        3,
        "net_charge",
        id="K2-candidate-undeclared-net-charge-mismatch",
    ),
    _param(
        LIGAND_SCHEMA,
        1,
        ("net_charge",),
        3,
        "net_charge",
        id="K2-control-net-charge-vs-component-net-charge-mismatch",
    ),
    # S1: component_net_charge is required in native_control
    _param(
        LIGAND_SCHEMA,
        1,
        ("native_control", "component_net_charge"),
        DELETE,
        "native_control",
        id="schema-refused-S1-control-component-net-charge-missing",
    ),
]


__all__ = [
    "ATOM_MAP_FILES",
    "CANDIDATE_CONFORMER_ID",
    "CONTROL_CONFORMER_ID",
    "DELETE",
    "DUPLICATE",
    "FROZEN_FILE",
    "MUTATIONS",
    "RECEPTOR_ID",
    "synthetic_preparation",
]
