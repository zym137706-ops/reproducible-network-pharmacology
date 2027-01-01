"""Cross-schema agreement between the M3.1 docking contracts."""

from __future__ import annotations

import json

from rnp.config import load_schema
from rnp.docking import (
    CHECK_NAMES,
    OVERSIZE_ADVISORY_ANGSTROM,
    OVERSIZE_POLICIES,
    OVERSIZE_ROUNDING,
    PADDING_DEFINITIONS,
    REBUILD_REASON_CODES,
)
from rnp.docking.links import RECORD_SCHEMAS

PROTOCOL = "docking_protocol"
RECEPTOR = "dock_receptor_preparation"
LIGAND = "dock_ligand_preparation"
MAPPING = "dock_atom_mapping"
REBUILD = "dock_pdbqt_rebuild"
CROSS_CHECK = "dock_cross_check"
BOX = "dock_box"
TASK = "dock_task"
RESIDUE_LISTS = (
    "alternate_conformer_decisions",
    "missing_atom_residues",
    "nonstandard_residue_decisions",
    "protonation_assignments",
)


def _rendered(node) -> str:
    return json.dumps(node, ensure_ascii=False, separators=(",", ":"))


def test_ligand_source_definitions_are_identical_across_four_schemas():
    names = ("ligand_source", "registered_ligand", "frozen_control_ligand")
    schemas = [load_schema(name) for name in (TASK, BOX, LIGAND, MAPPING)]
    for name in names:
        rendered = [_rendered(schema["$defs"][name]) for schema in schemas]
        assert len(set(rendered)) == 1, name


def test_sha256_definition_is_identical_across_five_record_schemas():
    rendered = [
        _rendered(load_schema(name)["$defs"]["sha256"]) for name in RECORD_SCHEMAS
    ]
    assert len(set(rendered)) == 1


def test_rebuild_sha256_definition_matches_the_record_schemas():
    rendered = _rendered(load_schema(REBUILD)["$defs"]["sha256"])
    assert all(
        rendered == _rendered(load_schema(name)["$defs"]["sha256"])
        for name in RECORD_SCHEMAS
    )


def test_rebuild_reason_codes_are_mapping_reason_codes():
    mapping_enum = load_schema(MAPPING)["$defs"]["reason_code"]["enum"]
    rebuild_enum = load_schema(REBUILD)["properties"]["reason_codes"]["items"]["enum"]
    assert rebuild_enum == list(REBUILD_REASON_CODES)
    assert set(rebuild_enum) <= set(mapping_enum)


def test_padding_definition_vocabulary_agrees_with_constant_and_box_schema():
    protocol = load_schema(PROTOCOL)
    box = load_schema(BOX)
    protocol_enum = protocol["$defs"]["box_algorithm"]["properties"][
        "padding_definition"
    ]["enum"]
    assert protocol_enum == list(PADDING_DEFINITIONS)
    assert box["properties"]["padding_definition"]["enum"] == list(PADDING_DEFINITIONS)


def test_advisory_threshold_agrees_with_constant_and_box_schema():
    protocol = load_schema(PROTOCOL)
    box = load_schema(BOX)
    threshold = protocol["properties"]["box"]["properties"][
        "advisory_threshold_angstrom"
    ]["const"]
    assert threshold == OVERSIZE_ADVISORY_ANGSTROM
    assert (
        box["properties"]["oversize"]["properties"]["advisory_threshold_angstrom"][
            "const"
        ]
        == threshold
    )


def test_oversize_rounding_vocabulary_agrees_with_constant_and_task_schema():
    protocol = load_schema(PROTOCOL)
    task = load_schema(TASK)
    protocol_enum = protocol["properties"]["box"]["properties"][
        "oversize_exhaustiveness_rounding"
    ]["oneOf"][0]["enum"]
    task_enum = task["properties"]["sampling_budget"]["properties"]["rounding"][
        "oneOf"
    ][0]["enum"]
    assert protocol_enum == list(OVERSIZE_ROUNDING)
    assert task_enum == list(OVERSIZE_ROUNDING)


def test_oversize_policy_vocabulary_agrees_with_constant():
    protocol = load_schema(PROTOCOL)
    assert protocol["properties"]["box"]["properties"]["oversize_policy"][
        "enum"
    ] == list(OVERSIZE_POLICIES)


def test_box_site_evidence_types_match_protocol_box_rules():
    protocol = load_schema(PROTOCOL)
    box = load_schema(BOX)
    rule_keys = list(
        protocol["properties"]["box"]["properties"]["by_site_evidence_type"][
            "properties"
        ]
    )
    assert box["properties"]["site_evidence_type"]["enum"] == rule_keys


def test_box_algorithm_vocabulary_matches_protocol():
    protocol = load_schema(PROTOCOL)
    box = load_schema(BOX)
    assert box["properties"]["algorithm"]["enum"] == protocol["$defs"][
        "box_algorithm"
    ]["properties"]["algorithm"]["enum"]


def test_force_field_vocabulary_matches_between_protocol_and_ligand_schema():
    protocol = load_schema(PROTOCOL)
    ligand = load_schema(LIGAND)
    assert ligand["$defs"]["force_field"]["enum"] == protocol["$defs"][
        "force_field"
    ]["enum"]


def test_label_asym_id_pattern_matches_across_receptor_box_and_residue_map():
    receptor = load_schema(RECEPTOR)
    box = load_schema(BOX)
    expected = load_schema("residue_map_row")["properties"]["label_asym_id"]["pattern"]
    patterns = [
        receptor["properties"][name]["items"]["properties"]["label_asym_id"][
            "pattern"
        ]
        for name in RESIDUE_LISTS
    ]
    patterns.append(
        box["$defs"]["site_residue"]["properties"]["label_asym_id"]["pattern"]
    )
    patterns.append(
        box["$defs"]["site_atom"]["properties"]["label_asym_id"]["pattern"]
    )
    assert all(pattern == expected for pattern in patterns)


def test_task_box_side_over_advisory_notice_matches_vocabulary():
    task = load_schema(TASK)
    assert task["properties"]["notices"]["items"]["enum"] == [
        "box_side_over_advisory"
    ]


def test_task_input_files_roles_equal_receptor_and_ligand_outputs_plus_atom_map():
    task = load_schema(TASK)
    receptor = load_schema(RECEPTOR)
    ligand = load_schema(LIGAND)
    ligand_outputs = set(ligand["properties"]["outputs"]["properties"])
    assert "crystal_reference" in ligand_outputs
    expected = (
        set(receptor["properties"]["outputs"]["properties"])
        | (ligand_outputs - {"crystal_reference"})
        | {"atom_map"}
    )
    assert set(task["properties"]["input_files"]["properties"]) == expected
    assert "crystal_reference" not in task["properties"]["input_files"]["properties"]


def test_cross_check_reason_codes_are_mapping_reason_codes():
    mapping = load_schema(MAPPING)
    cross = load_schema(CROSS_CHECK)
    assert cross["$defs"]["reason_code"]["enum"] == mapping["$defs"]["reason_code"]["enum"]
    assert cross["properties"]["reason_codes"]["items"] == {"$ref": "#/$defs/reason_code"}
    assert cross["properties"]["coordinates"]["properties"]["reason_codes"]["items"] == {
        "$ref": "#/$defs/reason_code"
    }
    for name in CHECK_NAMES:
        items = cross["properties"]["checks"]["properties"][name]["properties"][
            "reason_codes"
        ]["items"]
        assert items == {"$ref": "#/$defs/reason_code"}, name


def test_cross_check_names_equal_the_mapping_reconstruction_booleans():
    cross = load_schema(CROSS_CHECK)
    assert list(cross["properties"]["checks"]["properties"]) == list(CHECK_NAMES)
    assert set(cross["properties"]["checks"]["required"]) == set(CHECK_NAMES)
    mapping = load_schema(MAPPING)
    reconstruction = mapping["properties"]["reconstruction"]["oneOf"][1]["required"]
    booleans = [
        name
        for name in reconstruction
        if name
        not in (
            "max_coordinate_deviation_angstrom",
            "declared_coordinate_tolerance_angstrom",
        )
    ]
    renamed = [
        "stereochemistry_match" if name == "stereo_match" else name for name in booleans
    ]
    assert list(CHECK_NAMES) == renamed


def test_cross_check_shared_definitions_match_the_mapping_schema():
    mapping = load_schema(MAPPING)
    cross = load_schema(CROSS_CHECK)
    for name in (
        "ligand_source",
        "registered_ligand",
        "frozen_control_ligand",
        "relative_path",
        "file_ref",
        "sha256",
    ):
        assert _rendered(cross["$defs"][name]) == _rendered(mapping["$defs"][name]), name


def test_cross_check_rebuild_enums_match_the_rebuild_schema():
    rebuild = load_schema(REBUILD)
    cross = load_schema(CROSS_CHECK)
    summary = cross["properties"]["rebuild"]["properties"]
    assert summary["status"]["enum"] == rebuild["properties"]["status"]["enum"]
    assert (
        summary["reason_codes"]["items"]["enum"]
        == rebuild["properties"]["reason_codes"]["items"]["enum"]
    )
    assert summary["pdbqt_sha256"] == {"$ref": "#/$defs/sha256"}


def test_ligand_reason_codes_cover_mapping_rebuild_and_cross_check_codes():
    ligand_enum = load_schema(LIGAND)["$defs"]["reason_code"]["enum"]
    mapping_enum = load_schema(MAPPING)["$defs"]["reason_code"]["enum"]
    rebuild_enum = load_schema(REBUILD)["properties"]["reason_codes"]["items"]["enum"]
    assert ligand_enum == sorted(set(ligand_enum))
    assert len(ligand_enum) == 19
    assert set(mapping_enum) <= set(ligand_enum)
    assert set(rebuild_enum) <= set(ligand_enum)


def test_link_record_schemas_extend_the_five_record_schemas():
    from jsonschema import Draft202012Validator

    from rnp.docking.links import LINK_RECORD_SCHEMAS

    assert tuple(LINK_RECORD_SCHEMAS[:5]) == tuple(RECORD_SCHEMAS)
    assert tuple(LINK_RECORD_SCHEMAS[5:7]) == (REBUILD, CROSS_CHECK)
    assert LINK_RECORD_SCHEMAS[13:] == ("dock_box_evidence",)
    assert LINK_RECORD_SCHEMAS[7:13] == (
        "dock_assembly_enumeration", "dock_component_decisions", "dock_residue_decisions",
        "dock_receptor_atom_mapping", "dock_receptor_cross_check", "dock_receptor_integration",
    )
    for name in LINK_RECORD_SCHEMAS:
        schema = load_schema(name)
        Draft202012Validator.check_schema(schema)
        assert _rendered(schema["$defs"]["sha256"]) == _rendered(
            load_schema(REBUILD)["$defs"]["sha256"]
        ), name


def test_ligand_propagated_reason_codes_good_and_bad_examples():
    import copy

    import pytest
    from test_dock_preparation_schemas import ligand_record

    from rnp.config import validate_document
    from rnp.errors import ConfigError

    base = ligand_record()
    base["status"] = "blocked"
    extra = sorted(
        set(load_schema(MAPPING)["$defs"]["reason_code"]["enum"])
        - {
            "control_bonds_incomplete",
            "embedding_failed",
            "fragment_not_selected",
            "net_charge_mismatch",
            "stereo_mismatch",
            "stereo_unspecified",
            "unsupported_ligand",
        }
        - {"output_missing", "preparation_failed"}
    )
    assert len(extra) == 10
    for code in extra:
        record = copy.deepcopy(base)
        record["reason_codes"] = [code]
        validate_document(record, LIGAND, "blocked ligand with propagated code")

    for status, codes in (
        ("blocked", ["not_a_reason_code"]),
        ("prepared", ["coordinate_mismatch"]),
    ):
        bad = ligand_record() if status == "prepared" else copy.deepcopy(base)
        bad["reason_codes"] = codes
        with pytest.raises(ConfigError):
            validate_document(bad, LIGAND, "bad ligand reason codes")


def test_blocked_mapping_with_mixed_reconstruction_good_and_bad_examples():
    import copy

    import pytest
    from test_dock_preparation_schemas import atom_mapping_record

    from rnp.config import validate_document
    from rnp.errors import ConfigError

    record = copy.deepcopy(atom_mapping_record())
    record["status"] = "blocked"
    record["reconstruction"]["partial_charges_valid"] = False
    record["reason_codes"] = ["partial_charge_invalid"]
    validate_document(record, MAPPING, "blocked mapping with partial evidence")

    bad = copy.deepcopy(record)
    bad["reason_codes"] = []
    with pytest.raises(ConfigError):
        validate_document(bad, MAPPING, "blocked mapping without reason code")
