"""Cross-record link checks for the M3.1 docking preparation contracts."""

from __future__ import annotations

import copy

import pytest
from dock_linked_fixture import (
    DELETE,
    DUPLICATE,
    MUTATIONS,
    full_assembly_protocol,
    synthetic_preparation,
)
from test_docking_protocol import rule, synthetic_protocol

from rnp.config import validate_document
from rnp.docking import RECORD_SCHEMAS, check_links
from rnp.docking.ligand import conformer_id
from rnp.docking.protocol import validate_protocol
from rnp.errors import ConfigError, InputError


def mutate(records, schema_name, index, path, value):
    out = copy.deepcopy(records)
    if value is DUPLICATE:
        out[schema_name].append(copy.deepcopy(out[schema_name][index]))
        return out
    row = out[schema_name][index]
    if value is DELETE:
        node = row
        for key in path[:-1]:
            node = node[key]
        del node[path[-1]]
        return out
    if path and isinstance(path[0], tuple):
        for target, replacement in zip(path, value, strict=True):
            node = row
            for key in target[:-1]:
                node = node[key]
            node[target[-1]] = copy.deepcopy(replacement)
        return out
    node = row
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = copy.deepcopy(value)
    return out


def _details(protocol, records):
    with pytest.raises(InputError) as caught:
        check_links(protocol, records)
    return list(caught.value.details)


@pytest.mark.parametrize("index", [0, 1], ids=["registered", "frozen"])
def test_mapping_reconstruction_uses_protocol_coordinate_limit(index):
    protocol, records, _ = synthetic_preparation()
    limit = protocol["tolerances"]["prepared_coordinate_angstrom"]
    mapping = records["dock_atom_mapping"][index]
    outcome = mapping["reconstruction"]
    outcome["max_coordinate_deviation_angstrom"] = limit
    check_links(protocol, records)
    outcome["max_coordinate_deviation_angstrom"] = 2 * limit
    assert any("max_coordinate_deviation_angstrom" in d for d in _details(protocol, records))
    outcome["declared_coordinate_tolerance_angstrom"] = 3 * limit
    assert any("declared_coordinate_tolerance_angstrom" in d for d in _details(protocol, records))


def test_mapping_rejects_duplicate_source_atom_id_with_distinct_indices():
    protocol, records, _ = synthetic_preparation()
    atoms = records["dock_atom_mapping"][1]["mappings"]
    first, second = [row for row in atoms if row["role"] == "heavy"][:2]
    assert first["source_atom_index"] != second["source_atom_index"]
    second["source_atom_id"] = first["source_atom_id"]
    assert any("source_atom_id" in d for d in _details(protocol, records))


def _case_id(request):
    return str(request.node.callspec.id)


def test_unified_fixture_validates_all_seven_contracts_and_links():
    protocol, records, audit = synthetic_preparation()
    assert set(records) == set(RECORD_SCHEMAS)
    for kind in RECORD_SCHEMAS:
        for index, record in enumerate(records[kind]):
            validate_document(record, kind, f"{kind}[{index}]")
    validate_document(audit, "dock_prepare_audit", "dock_prepare_audit")
    assert validate_protocol(protocol)
    check_links(protocol, records)


def test_unified_fixture_records_cover_every_schema_kind():
    _, records, _ = synthetic_preparation()
    assert len(records["dock_receptor_preparation"]) == 1
    assert len(records["dock_ligand_preparation"]) == 2
    assert len(records["dock_atom_mapping"]) == 2
    assert len(records["dock_box"]) == 3
    assert len(records["dock_task"]) == 5


def test_unified_fixture_budgets_notices_and_blocked_task_derive_from_protocol():
    protocol, records, _ = synthetic_preparation()
    base = protocol["sampling"]["exhaustiveness"]
    control_tasks = records["dock_task"][:2]
    for task in control_tasks:
        assert task["status"] == "prepared"
        assert task["sampling_budget"] == {
            "exhaustiveness": base,
            "oversize_multiplier": None,
            "rounding": None,
            "effective_exhaustiveness": base,
        }
        assert task["notices"] == []
    wide_tasks = records["dock_task"][2:4]
    for task in wide_tasks:
        assert task["status"] == "prepared"
        assert task["sampling_budget"] == {
            "exhaustiveness": base,
            "oversize_multiplier": 2.0,
            "rounding": "ceiling",
            "effective_exhaustiveness": 6,
        }
        assert task["notices"] == ["box_side_over_advisory"]
    blocked = records["dock_task"][4]
    assert blocked["status"] == "blocked"
    assert blocked["reason_codes"] == ["box_exceeds_max_side"]
    assert blocked["box_sha256"] is not None
    assert blocked["input_files"] == {}
    assert blocked["sampling_budget"] == {
        "exhaustiveness": base,
        "oversize_multiplier": None,
        "rounding": None,
        "effective_exhaustiveness": base,
    }
    assert blocked["notices"] == []
    assert len({task["box_sha256"] for task in records["dock_task"]}) == 3


def test_audit_summary_and_tasks_mirror_the_unified_task_rows():
    protocol, records, audit = synthetic_preparation()
    tasks = records["dock_task"]
    assert audit["protocol_id"] == validate_protocol(protocol)
    assert audit["stage_status"] == "partial"
    assert audit["summary"] == {
        "tasks": len(tasks),
        "prepared": sum(1 for task in tasks if task["status"] == "prepared"),
        "blocked": sum(1 for task in tasks if task["status"] == "blocked"),
        "roles": {
            "candidate": sum(1 for task in tasks if task["role"] == "candidate"),
            "native_reference": sum(
                1 for task in tasks if task["role"] == "native_reference"
            ),
        },
        "receptors": len(records["dock_receptor_preparation"]),
        "ligands": len(records["dock_ligand_preparation"]),
        "boxes": len(records["dock_box"]),
        "atom_maps": len(records["dock_atom_mapping"]),
    }
    assert audit["summary"] == {
        "tasks": 5,
        "prepared": 4,
        "blocked": 1,
        "roles": {"candidate": 3, "native_reference": 2},
        "receptors": 1,
        "ligands": 2,
        "boxes": 3,
        "atom_maps": 2,
    }
    assert audit["tasks"] == [
        {
            "task_id": task["task_id"],
            "status": task["status"],
            "reason_codes": task["reason_codes"],
        }
        for task in tasks
    ]


def test_check_links_validates_the_protocol_first():
    protocol, records, _ = synthetic_preparation()
    invalid = copy.deepcopy(protocol)
    invalid["box"]["advisory_threshold_angstrom"] = 31
    with pytest.raises(InputError) as expected:
        validate_protocol(invalid)
    with pytest.raises(InputError) as caught:
        check_links(invalid, records)
    assert caught.value.message == expected.value.message
    assert caught.value.details == expected.value.details


def test_unknown_record_kinds_are_refused_by_name():
    protocol, records, _ = synthetic_preparation()
    unknown = dict(records)
    unknown["dock_other"] = []
    with pytest.raises(InputError) as caught:
        check_links(protocol, unknown)
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "dock_other" in rendered
    with pytest.raises(InputError):
        check_links(protocol, [])


def test_schema_invalid_record_is_refused_with_its_location():
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    broken["dock_box"][1]["protocol_id"] = "not-a-protocol"
    with pytest.raises(InputError) as caught:
        check_links(protocol, broken)
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert "dock_box[1]" in rendered
    assert caught.value.message != "docking preparation records are not consistently linked"


def test_missing_record_kinds_count_as_empty():
    protocol, _, _ = synthetic_preparation()
    check_links(protocol, {})
    check_links(protocol, {"dock_receptor_preparation": []})


# The default fixture keeps one receptor chain, so mutations that need a second chain or a
# second alternate-conformer row select the full assembly explicitly.
FULL_ASSEMBLY_CASES = frozenset(
    {"R2-duplicate-retained-chain", "R3-duplicate-residue-locator"}
)


def _linked_fixture(case_id: str):
    if case_id in FULL_ASSEMBLY_CASES:
        return synthetic_preparation(full_assembly_protocol())
    return synthetic_preparation()


@pytest.mark.parametrize("schema_name,index,path,value,expected", MUTATIONS)
def test_each_mutation_is_refused(
    request, schema_name, index, path, value, expected
):
    protocol, records, _ = _linked_fixture(_case_id(request))
    broken = mutate(records, schema_name, index, path, value)
    case_id = _case_id(request)
    with pytest.raises(InputError) as caught:
        check_links(protocol, broken)
    if case_id.startswith("schema-refused-"):
        assert any(expected in detail for detail in caught.value.details)
    else:
        assert caught.value.message == "docking preparation records are not consistently linked"
        assert any(expected in detail for detail in caught.value.details)


@pytest.mark.parametrize("schema_name,index,path,value,expected", MUTATIONS)
def test_each_mutation_is_link_only_or_explicitly_schema_refused(
    request, schema_name, index, path, value, expected
):
    case_id = _case_id(request)
    _, records, _ = _linked_fixture(case_id)
    broken = mutate(records, schema_name, index, path, value)
    if case_id.startswith("schema-refused-"):
        with pytest.raises(ConfigError):
            for index_, row in enumerate(broken[schema_name]):
                validate_document(row, schema_name, f"{schema_name}[{index_}]")
    else:
        for index_, row in enumerate(broken[schema_name]):
            validate_document(row, schema_name, f"{schema_name}[{index_}]")


# --- the three inconsistencies found by the independent review --------------------------------
def test_review_inconsistency_box_control_chain_d_against_receptor_l():
    protocol, records, _ = synthetic_preparation()
    receptor = records["dock_receptor_preparation"][0]
    assert receptor["component_decisions"]["native_control"][0]["label_asym_id"] == "L"
    assert records["dock_box"][0]["basis"]["control_label_asym_id"] == "L"
    broken = copy.deepcopy(records)
    broken["dock_box"][0]["basis"]["control_label_asym_id"] = "D"
    details = _details(protocol, broken)
    assert any(
        "basis.control_label_asym_id" in detail
        and "separated native_control" in detail
        for detail in details
    )


def test_review_inconsistency_embedding_seed_17_is_not_a_protocol_seed():
    protocol, records, _ = synthetic_preparation()
    assert protocol["preparation"]["ligand"]["embedding_seeds"] == [101, 202]
    assert records["dock_ligand_preparation"][0]["embedding_seed"] == 101
    assert records["dock_ligand_preparation"][1]["embedding_seed"] == 202
    broken = copy.deepcopy(records)
    broken["dock_ligand_preparation"][0]["embedding_seed"] = 17
    details = _details(protocol, broken)
    assert any("embedding_seed" in detail and "17" in detail for detail in details)


def test_review_inconsistency_heavy_atom_count_and_m2_mapping_file_link():
    protocol, records, _ = synthetic_preparation()
    mapping = records["dock_atom_mapping"][0]
    heavy_rows = [row for row in mapping["mappings"] if row["role"] == "heavy"]
    assert len(heavy_rows) == 3
    assert mapping["atom_counts"]["source_heavy_atoms"] == 3
    assert mapping["atom_counts"]["sdf_heavy_atoms"] == len(heavy_rows)
    assert mapping["atom_counts"]["pdbqt_heavy_atoms"] == len(heavy_rows)
    broken = copy.deepcopy(records)
    broken["dock_atom_mapping"][0]["files"]["ligand_sdf"]["path"] = "ligands/OTHER.sdf"
    details = _details(protocol, broken)
    assert any("files.ligand_sdf" in detail for detail in details)


# --- T7 and prepared-control branches that need multi-field fixture edits ---------------------
@pytest.mark.parametrize(
    "schema_name,index,expected_text",
    [
        ("dock_receptor_preparation", 0, "receptor preparation record"),
        ("dock_ligand_preparation", 0, "ligand preparation record"),
        ("dock_atom_mapping", 0, "atom mapping record"),
    ],
)
def test_t7_prepared_task_requires_prepared_records(
    schema_name, index, expected_text
):
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    record = broken[schema_name][index]
    record["status"] = "blocked"
    record["reason_codes"] = ["preparation_failed"]
    validate_document(record, schema_name, f"{schema_name}[{index}]")
    details = _details(protocol, broken)
    assert any(
        "prepared task requires a prepared" in detail and expected_text in detail
        for detail in details
    )


def test_prepared_control_requires_a_separated_native_control_row():
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    receptor = broken["dock_receptor_preparation"][0]
    receptor["status"] = "blocked"
    receptor["reason_codes"] = ["component_decision_blocked"]
    receptor["component_decisions"]["native_control"][0]["decision"] = "blocked"
    validate_document(receptor, "dock_receptor_preparation", "dock_receptor_preparation[0]")
    details = _details(protocol, broken)
    control_ligand = records["dock_ligand_preparation"][1]
    ligand_location = (
        f"ligand[frozen_control:9ZZZ:LIG:L|{control_ligand['ligand_state_id']}|"
        f"{control_ligand['conformer_id']}]"
    )
    assert any(
        detail.startswith(ligand_location)
        and "prepared frozen control requires a separated" in detail
        for detail in details
    )
    task_location = f"task[{records['dock_task'][1]['task_id']}]"
    assert any(
        detail.startswith(task_location)
        and "prepared native_reference requires a separated" in detail
        for detail in details
    )


# --- M3.2.1: conformer identity and net-charge link rules ------------------------------------
def _fixture_embedding_parameters(protocol):
    rules = protocol["preparation"]["ligand"]
    return {
        "force_field_optimize": rules["force_field_optimize"],
        "force_field": rules["force_field"],
    }


def test_fixture_conformer_ids_equal_the_derivation_for_both_ligands():
    protocol, records, _ = synthetic_preparation()
    parameters = _fixture_embedding_parameters(protocol)
    seeds = protocol["preparation"]["ligand"]["embedding_seeds"]
    candidate, control = records["dock_ligand_preparation"]
    assert candidate["embedding_seed"] == seeds[0]
    assert control["embedding_seed"] == seeds[1]
    for record in (candidate, control):
        assert record["conformer_id"] == conformer_id(
            record["ligand_state_id"], parameters, record["embedding_seed"]
        )
    assert candidate["conformer_id"] != control["conformer_id"]


def test_changed_seed_is_refused_naming_both_conformer_ids_and_the_seed():
    protocol, records, _ = synthetic_preparation()
    candidate = records["dock_ligand_preparation"][0]
    broken = copy.deepcopy(records)
    broken["dock_ligand_preparation"][0]["embedding_seed"] = 202
    details = _details(protocol, broken)
    derived = conformer_id(candidate["ligand_state_id"], candidate["embedding_parameters"], 202)
    location = f"ligand[STR0001|{candidate['ligand_state_id']}|{candidate['conformer_id']}]"
    assert any(
        detail.startswith(location)
        and "conformer_id" in detail
        and candidate["conformer_id"] in detail
        and derived in detail
        and "202" in detail
        for detail in details
    )


def test_integer_seed_with_null_parameters_is_refused_at_embedding_parameters():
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
        }
    )
    validate_document(candidate, "dock_ligand_preparation", "candidate")
    details = _details(protocol, {"dock_ligand_preparation": [candidate]})
    assert any(
        ": embedding_parameters:" in detail and "101" in detail for detail in details
    )


def test_blocked_record_with_null_seed_and_null_parameters_is_accepted():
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


def test_parameters_differing_from_the_protocol_are_still_refused():
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    broken["dock_ligand_preparation"][0]["embedding_parameters"]["force_field"] = "uff"
    details = _details(protocol, broken)
    assert any(
        ": embedding_parameters:" in detail and "uff" in detail for detail in details
    )


def test_registered_prepared_net_charge_mismatch_without_declaration_is_refused():
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    broken["dock_ligand_preparation"][0]["net_charge"] = 3
    details = _details(protocol, broken)
    assert any(
        ": net_charge:" in detail
        and "3" in detail
        and "source_structure.net_charge=0" in detail
        and "charge_difference_policy" in detail
        for detail in details
    )


def test_blocked_net_charge_mismatch_with_reason_code_is_accepted():
    protocol, records, _ = synthetic_preparation()
    candidate = copy.deepcopy(records["dock_ligand_preparation"][0])
    candidate["status"] = "blocked"
    candidate["reason_codes"] = ["net_charge_mismatch"]
    candidate["net_charge"] = 3
    validate_document(candidate, "dock_ligand_preparation", "candidate")
    check_links(protocol, {"dock_ligand_preparation": [candidate]})


def test_declared_net_charge_mismatch_under_an_allowing_protocol_is_accepted():
    protocol = synthetic_protocol()
    protocol["preparation"]["ligand"]["charge_difference_policy"] = (
        "allow_declared_difference"
    )
    protocol["preparation"]["ligand"]["charge_difference_rule"] = rule(
        "charge-difference"
    )
    _, records, _ = synthetic_preparation(protocol)
    broken = copy.deepcopy(records)
    broken["dock_ligand_preparation"][0]["net_charge"] = 3
    for index, row in enumerate(broken["dock_ligand_preparation"]):
        validate_document(row, "dock_ligand_preparation", f"ligand[{index}]")
    check_links(protocol, broken)


def test_control_net_charge_mismatch_against_component_net_charge_is_refused():
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    broken["dock_ligand_preparation"][1]["net_charge"] = 3
    details = _details(protocol, broken)
    assert any(
        ": net_charge:" in detail
        and "3" in detail
        and "native_control.component_net_charge=0" in detail
        for detail in details
    )


def test_null_reference_net_charge_reports_nothing():
    protocol, records, _ = synthetic_preparation()
    control = copy.deepcopy(records["dock_ligand_preparation"][1])
    control.update(
        {
            "status": "blocked",
            "reason_codes": ["control_bonds_incomplete"],
            "net_charge": 3,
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
            "native_control": {
                "heavy_atom_count": None,
                "hydrogen_atom_count": None,
                "component_net_charge": None,
                "reference_stereo_status": "not_assessed",
                "start_conformer_rmsd_angstrom": None,
            },
        }
    )
    validate_document(control, "dock_ligand_preparation", "control")
    minimal = {
        "dock_receptor_preparation": records["dock_receptor_preparation"],
        "dock_ligand_preparation": [control],
    }
    check_links(protocol, minimal)

    observed = copy.deepcopy(control)
    observed["native_control"].update(
        {
            "heavy_atom_count": 3,
            "hydrogen_atom_count": 6,
            "component_net_charge": 0,
        }
    )
    validate_document(observed, "dock_ligand_preparation", "observed")
    details = _details(protocol, dict(minimal, dock_ligand_preparation=[observed]))
    assert any(
        ": net_charge:" in detail
        and "3" in detail
        and "native_control.component_net_charge=0" in detail
        for detail in details
    )


# --- read-only and determinism ---------------------------------------------------------------
def test_check_links_is_read_only_and_writes_nothing(tmp_path):
    protocol, records, _ = synthetic_preparation()
    before_protocol = copy.deepcopy(protocol)
    before_records = copy.deepcopy(records)
    before_files = sorted(
        str(path.relative_to(tmp_path)) for path in tmp_path.rglob("*")
    )
    check_links(protocol, records)
    assert protocol == before_protocol
    assert records == before_records
    assert (
        sorted(str(path.relative_to(tmp_path)) for path in tmp_path.rglob("*"))
        == before_files
    )

    broken = copy.deepcopy(records)
    broken["dock_ligand_preparation"][0]["embedding_seed"] = 17
    before_broken = copy.deepcopy(broken)
    with pytest.raises(InputError):
        check_links(protocol, broken)
    assert protocol == before_protocol
    assert broken == before_broken
    assert (
        sorted(str(path.relative_to(tmp_path)) for path in tmp_path.rglob("*"))
        == before_files
    )


def test_equivalent_hydrogen_cannot_belong_to_two_heavy_atoms():
    protocol, records, _ = synthetic_preparation()
    rows = records["dock_atom_mapping"][1]["mappings"]
    rows[7]["equivalent_source_atom_ids"] = ["H2", "H6"]
    assert "different heavy atoms" in str(_details(protocol, records))


@pytest.mark.parametrize(
    ("names", "reason"),
    [
        (["H2", "C1"], "unique source atom"),
        (["H2", "H1"], "unique source atom"),
        (["H2", "H3"], "inconsistent equivalence classes"),
    ],
)
def test_control_equivalent_hydrogen_classes_are_unambiguous(names, reason):
    protocol, records, _ = synthetic_preparation()
    rows = records["dock_atom_mapping"][1]["mappings"]
    rows[4]["equivalent_source_atom_ids"] = names
    assert any(reason in detail for detail in _details(protocol, records))


def test_control_mapping_must_match_native_heavy_count():
    protocol, records, _ = synthetic_preparation()
    records["dock_ligand_preparation"][1]["native_control"]["heavy_atom_count"] = 4
    assert "native_control.heavy_atom_count" in str(_details(protocol, records))


def test_check_links_details_are_deterministic_and_sorted():
    protocol, records, _ = synthetic_preparation()
    broken = copy.deepcopy(records)
    broken["dock_ligand_preparation"][0]["embedding_seed"] = 17
    broken["dock_box"][0]["basis"]["control_label_asym_id"] = "D"
    broken["dock_task"][0]["protocol_id"] = "PROT-" + "d" * 64
    first = _details(protocol, broken)
    second = _details(protocol, broken)
    assert first == second
    assert first == sorted(first)
    assert len(first) >= 3
