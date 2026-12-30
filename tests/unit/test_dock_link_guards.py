"""Targeted guards for docking task accommodation and Python numeric inputs."""

from __future__ import annotations

import copy
import math
from typing import Any

import pytest
from dock_linked_fixture import synthetic_preparation

from rnp.config import validate_document
from rnp.docking import check_links
from rnp.errors import InputError


def _set_path(record: dict[str, Any], path: tuple[str, ...], value: Any) -> None:
    node = record
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = copy.deepcopy(value)


def _error_text(protocol: dict[str, Any], records: dict[str, list[dict[str, Any]]]) -> str:
    with pytest.raises(InputError) as caught:
        check_links(protocol, records)
    return "\n".join([caught.value.message, *caught.value.details])


def _set_exceeds_box(check: dict[str, Any]) -> None:
    check["status"] = "exceeds_box"
    check["remaining_clearance_angstrom"]["x"] = -0.5
    check["exceeding_axes"] = ["x"]


def _block_task(task: dict[str, Any], reason_code: str) -> None:
    task["status"] = "blocked"
    task["reason_codes"] = [reason_code]
    task["input_files"] = {}


def test_valid_preparations_with_distinct_ligand_sources_pass():
    protocol, records, _ = synthetic_preparation()
    checks = records["dock_box"][0]["ligand_accommodation_checks"]
    ligands = records["dock_ligand_preparation"]

    assert len(checks) == 2
    assert checks[0]["ligand_state_id"] == checks[1]["ligand_state_id"]
    assert checks[0]["conformer_id"] != checks[1]["conformer_id"]
    assert checks[0]["conformer_id"] == ligands[0]["conformer_id"]
    assert checks[1]["conformer_id"] == ligands[1]["conformer_id"]
    assert checks[0]["ligand_source"] != checks[1]["ligand_source"]
    check_links(protocol, records)


def test_prepared_task_rejects_missing_accommodation_check():
    protocol, records, _ = synthetic_preparation()
    task = records["dock_task"][0]
    box = records["dock_box"][0]
    box["ligand_accommodation_checks"] = []
    validate_document(box, "dock_box", "dock_box[0]")

    rendered = _error_text(protocol, records)

    assert task["task_id"] in rendered
    assert "accommodation check" in rendered
    assert "found 0" in rendered


def test_prepared_task_rejects_duplicate_accommodation_check():
    protocol, records, _ = synthetic_preparation()
    task = records["dock_task"][0]
    box = records["dock_box"][0]
    box["ligand_accommodation_checks"].append(
        copy.deepcopy(box["ligand_accommodation_checks"][0])
    )
    validate_document(box, "dock_box", "dock_box[0]")

    rendered = _error_text(protocol, records)

    assert task["task_id"] in rendered
    assert "accommodation check" in rendered
    assert "found 2" in rendered


def test_prepared_task_rejects_exceeds_box_accommodation_check():
    protocol, records, _ = synthetic_preparation()
    task = records["dock_task"][0]
    box = records["dock_box"][0]
    _set_exceeds_box(box["ligand_accommodation_checks"][0])
    validate_document(box, "dock_box", "dock_box[0]")

    rendered = _error_text(protocol, records)

    assert task["task_id"] in rendered
    assert "within_box" in rendered or "exceeds_box" in rendered


def test_prepared_task_does_not_accept_another_ligand_identity():
    protocol, records, _ = synthetic_preparation()
    task = records["dock_task"][0]
    box = records["dock_box"][0]
    control_check = box["ligand_accommodation_checks"][1]
    assert control_check["ligand_state_id"] == task["ligand_state_id"]
    assert control_check["conformer_id"] != task["conformer_id"]
    assert control_check["ligand_source"] != task["ligand_source"]
    box["ligand_accommodation_checks"] = [control_check]
    validate_document(box, "dock_box", "dock_box[0]")

    rendered = _error_text(protocol, records)

    assert task["task_id"] in rendered
    assert "accommodation check" in rendered
    assert "found 0" in rendered


@pytest.mark.parametrize("case", ["missing", "exceeds_box"])
def test_blocked_task_is_not_required_to_have_a_within_box_check(case):
    protocol, records, _ = synthetic_preparation()
    task = records["dock_task"][0]
    box = records["dock_box"][0]
    if case == "missing":
        box["ligand_accommodation_checks"].pop(0)
        _block_task(task, "preparation_failed")
    else:
        _set_exceeds_box(box["ligand_accommodation_checks"][0])
        _block_task(task, "ligand_exceeds_box")
    validate_document(box, "dock_box", "dock_box[0]")
    validate_document(task, "dock_task", "dock_task[0]")

    check_links(protocol, records)


@pytest.mark.parametrize(
    "schema_name,index,path",
    [
        ("dock_receptor_preparation", 0, ("source", "model_count")),
        ("dock_ligand_preparation", 0, ("explicit_hydrogen_count",)),
        ("dock_ligand_preparation", 1, ("native_control", "heavy_atom_count")),
        ("dock_ligand_preparation", 1, ("native_control", "hydrogen_atom_count")),
        (
            "dock_ligand_preparation",
            1,
            ("native_control", "start_conformer_rmsd_angstrom"),
        ),
        ("dock_atom_mapping", 0, ("atom_counts", "sdf_atoms")),
        ("dock_box", 0, ("center_angstrom", "x")),
        ("dock_task", 0, ("sampling_budget", "exhaustiveness")),
    ],
)
@pytest.mark.parametrize(
    "value",
    [math.nan, math.inf, -math.inf],
    ids=["nan", "infinity", "negative_infinity"],
)
def test_check_links_rejects_non_finite_python_numbers(
    schema_name, index, path, value
):
    protocol, records, _ = synthetic_preparation()
    _set_path(records[schema_name][index], path, value)

    rendered = _error_text(protocol, records)

    assert ".".join(path) in rendered
    assert "finite" in rendered.lower()


# --- M3.2.1: conformer identity and net-charge guards -----------------------------------------
def test_stale_conformer_id_is_refused_with_both_ids_and_the_seed():
    protocol, records, _ = synthetic_preparation()
    candidate = records["dock_ligand_preparation"][0]
    stale = "CONF-" + "0" * 12
    _set_path(records["dock_ligand_preparation"][0], ("conformer_id",), stale)

    rendered = _error_text(protocol, records)

    assert "conformer_id" in rendered
    assert candidate["conformer_id"] in rendered
    assert stale in rendered
    assert str(candidate["embedding_seed"]) in rendered


def test_null_seed_record_derives_no_conformer_id():
    protocol, records, _ = synthetic_preparation()
    candidate = copy.deepcopy(records["dock_ligand_preparation"][0])
    candidate.update(
        {
            "status": "blocked",
            "reason_codes": ["embedding_failed"],
            "net_charge": None,
            "stereo_preservation": {
                "prepared_stereo_status": "not_assessed",
                "status": "not_assessed",
            },
            "explicit_hydrogen_count": None,
            "rotatable_bond_count": None,
            "outputs": {
                "ligand_sdf": None,
                "ligand_pdbqt": None,
                "crystal_reference": None,
            },
            "embedding_parameters": None,
            "embedding_seed": None,
        }
    )
    validate_document(candidate, "dock_ligand_preparation", "candidate")

    check_links(protocol, {"dock_ligand_preparation": [candidate]})


def test_registered_net_charge_guard_names_both_values_and_the_policy():
    protocol, records, _ = synthetic_preparation()
    policy = protocol["preparation"]["ligand"]["charge_difference_policy"]
    _set_path(records["dock_ligand_preparation"][0], ("net_charge",), 3)

    rendered = _error_text(protocol, records)

    assert "net_charge" in rendered
    assert "3" in rendered
    assert "source_structure.net_charge=0" in rendered
    assert policy in rendered
    assert "net_charge_mismatch" in rendered


def test_control_net_charge_guard_names_component_net_charge():
    protocol, records, _ = synthetic_preparation()
    _set_path(records["dock_ligand_preparation"][1], ("net_charge",), 3)

    rendered = _error_text(protocol, records)

    assert "native_control.component_net_charge=0" in rendered
    assert "3" in rendered


def test_null_component_net_charge_guard_reports_nothing():
    protocol, records, _ = synthetic_preparation()
    control = copy.deepcopy(records["dock_ligand_preparation"][1])
    _set_path(control, ("status",), "blocked")
    _set_path(control, ("reason_codes",), ["control_bonds_incomplete"])
    _set_path(control, ("net_charge",), 3)
    _set_path(
        control,
        ("stereo_preservation", "prepared_stereo_status"),
        "not_assessed",
    )
    _set_path(control, ("stereo_preservation", "status"), "not_assessed")
    _set_path(control, ("explicit_hydrogen_count",), None)
    _set_path(control, ("rotatable_bond_count",), None)
    _set_path(
        control,
        ("outputs",),
        {"ligand_sdf": None, "ligand_pdbqt": None, "crystal_reference": None},
    )
    _set_path(control, ("native_control", "heavy_atom_count"), None)
    _set_path(control, ("native_control", "hydrogen_atom_count"), None)
    _set_path(control, ("native_control", "component_net_charge"), None)
    _set_path(control, ("native_control", "reference_stereo_status"), "not_assessed")
    _set_path(control, ("native_control", "start_conformer_rmsd_angstrom"), None)
    validate_document(control, "dock_ligand_preparation", "control")

    check_links(
        protocol,
        {
            "dock_receptor_preparation": records["dock_receptor_preparation"],
            "dock_ligand_preparation": [control],
        },
    )


# --- M3.3.3: registered source ids and the control source-hydrogen bound -----------------------
def test_registered_heavy_source_ids_must_use_the_idx_format():
    protocol, records, _ = synthetic_preparation()
    mapping = records["dock_atom_mapping"][0]
    heavy = [row for row in mapping["mappings"] if row["role"] == "heavy"]
    assert all(
        row["source_atom_id"] == f"idx:{row['source_atom_index']}" for row in heavy
    )
    _set_path(mapping, ("mappings", 0, "source_atom_id"), "C1")

    rendered = _error_text(protocol, records)

    assert "mappings[0].source_atom_id" in rendered
    assert "idx:0" in rendered


def test_control_source_hydrogen_rows_may_not_exceed_the_native_hydrogen_count():
    protocol, records, _ = synthetic_preparation()
    mapping = records["dock_atom_mapping"][1]
    origins = {"source_hydrogen", "equivalent_hydrogen"}
    count = sum(row["mapping_origin"] in origins for row in mapping["mappings"])
    native_hydrogens = records["dock_ligand_preparation"][1]["native_control"][
        "hydrogen_atom_count"
    ]
    assert count == native_hydrogens
    _set_path(
        records["dock_ligand_preparation"][1],
        ("native_control", "hydrogen_atom_count"),
        count - 1,
    )

    rendered = _error_text(protocol, records)

    assert "hydrogen_atom_count" in rendered
    assert f"{count} source-hydrogen rows" in rendered


def test_control_source_hydrogen_rows_at_the_native_count_pass():
    protocol, records, _ = synthetic_preparation()
    check_links(protocol, records)
