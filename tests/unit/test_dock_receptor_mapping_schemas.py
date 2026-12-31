"""Schema contract tests for M3.4.6 receptor mapping and cross-check records.

All examples are synthetic and contain no real receptor data. They exercise the closed
``dock_receptor_atom_mapping`` and ``dock_receptor_cross_check`` contracts without Meeko,
RDKit or filesystem I/O.
"""

from __future__ import annotations

import copy

import pytest

from rnp.config import load_schema, validate_document
from rnp.errors import ConfigError

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
MAPPING_SCHEMA = "dock_receptor_atom_mapping"
CROSS_CHECK_SCHEMA = "dock_receptor_cross_check"

MAPPING_REQUIRED_TOP_LEVEL = (
    "schema_version",
    "receptor_id",
    "assembly_id",
    "protocol_id",
    "status",
    "source",
    "receptor_template_rule",
    "outputs",
    "tolerances",
    "chain_map",
    "atom_counts",
    "mappings",
    "source_to_pdb",
    "source_to_pdbqt",
    "pdb_to_source",
    "pdbqt_to_source",
    "pdb_to_pdbqt",
    "hydrogen_accounting",
    "reason_codes",
    "mapping_sha256",
)

CROSS_CHECK_REQUIRED_TOP_LEVEL = (
    "schema_version",
    "receptor_id",
    "assembly_id",
    "protocol_id",
    "status",
    "reason_codes",
    "source",
    "receptor_template_rule",
    "outputs",
    "mapping_sha256",
    "tolerances",
    "coordinates",
    "checks",
    "notes",
)

CHECK_NAMES = (
    "source_heavy_atom_bijection",
    "index_closure",
    "residue_component_identity",
    "altloc_consistency",
    "hydrogen_owners_and_merge_counts",
    "template_identity",
    "atom_counts",
    "coordinate_comparison",
)

OWNER_FIELDS = (
    "owner_source_row_index",
    "owner_pdb_serial",
    "owner_pdbqt_serial",
)


def at(document: dict, path: tuple, value):
    """Return a deep copy of ``document`` with ``value`` placed at ``path``."""
    out = copy.deepcopy(document)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


def without(document: dict, path: tuple):
    """Return a deep copy of ``document`` without the leaf at ``path``."""
    out = copy.deepcopy(document)
    node = out
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return out


def set_at(path: tuple, value):
    return lambda document: at(document, path, value)


def drop_at(path: tuple):
    return lambda document: without(document, path)


def assert_schema_error(document: dict, schema_name: str, *fragments: str) -> None:
    with pytest.raises(ConfigError) as caught:
        validate_document(document, schema_name, "record")
    assert caught.value.details
    text = "\n".join([caught.value.message, *caught.value.details])
    for fragment in fragments:
        assert fragment in text, text


def mapping_sample_document() -> dict:
    return {
        "schema_version": "1.0",
        "receptor_id": "REC-0123456789ab",
        "assembly_id": "synthetic-assembly-1",
        "protocol_id": "PROT-" + "1" * 64,
        "status": "mapped",
        "source": {
            "acquisition_id": "ACQ-SYNTHETIC-001",
            "acquisition_record_sha256": "2" * 64,
            "structure_file": {
                "file": "structure.cif",
                "sha256": "3" * 64,
            },
            "model_count": 1,
            "requires_symmetry_expansion": False,
        },
        "receptor_template_rule": {
            "rule_id": "synthetic-receptor-template",
            "rule_version": "2000.1-synthetic",
            "content_sha256": "4" * 64,
        },
        "outputs": {
            "receptor_pdbqt": {
                "path": "receptor.pdbqt",
                "sha256": "5" * 64,
            },
            "receptor_pdb": {
                "path": "receptor.pdb",
                "sha256": "6" * 64,
            },
        },
        "tolerances": {
            "source_coordinate_angstrom": 0.001,
            "output_coordinate_angstrom": 0.0005,
        },
        "chain_map": [
            {
                "label_asym_id": "A",
                "auth_asym_id": "A",
                "entity_id": "1",
                "output_chain": "A",
            }
        ],
        "atom_counts": {
            "source_heavy_atoms": 2,
            "excluded_source_atoms": 0,
            "pdb_rows": 3,
            "pdbqt_rows": 3,
            "mapped_source_heavy_atoms": 2,
            "template_added_hydrogens_in_output": 1,
            "merged_hydrogens_not_in_output": 0,
        },
        "mappings": [
            {
                "source_row_index": 1,
                "source_atom_id": "SRC-001",
                "source_atom_name": "CA",
                "source_coord": {"x": 1.0, "y": 2.0, "z": 3.0},
                "source_altloc_id": "",
                "residue_kind": "protein",
                "label_asym_id": "A",
                "entity_seq_id": 1,
                "auth_asym_id": "A",
                "auth_seq_num": 10,
                "ins_code": "",
                "comp_id": "ALA",
                "role": "source_heavy_atom",
                "atom_name": "CA",
                "element": "C",
                "meeko_key": "ALA",
                "template_id": "ALA-T",
                "pdbqt_atom_type": "C",
                "owner_source_row_index": None,
                "owner_pdb_serial": None,
                "owner_pdbqt_serial": None,
                "pdb_row_index": 1,
                "pdb_serial": 1,
                "pdb_altloc_id": "",
                "pdbqt_row_index": 1,
                "pdbqt_serial": 1,
                "pdbqt_altloc_id": "",
            },
            {
                "source_row_index": 2,
                "source_atom_id": "SRC-002",
                "source_atom_name": "N",
                "source_coord": {"x": 2.5, "y": 3.5, "z": 4.5},
                "source_altloc_id": "",
                "residue_kind": "protein",
                "label_asym_id": "A",
                "entity_seq_id": 1,
                "auth_asym_id": "A",
                "auth_seq_num": 10,
                "ins_code": "",
                "comp_id": "ALA",
                "role": "source_heavy_atom",
                "atom_name": "N",
                "element": "N",
                "meeko_key": "ALA",
                "template_id": "ALA-T",
                "pdbqt_atom_type": "N",
                "owner_source_row_index": None,
                "owner_pdb_serial": None,
                "owner_pdbqt_serial": None,
                "pdb_row_index": 2,
                "pdb_serial": 2,
                "pdb_altloc_id": "",
                "pdbqt_row_index": 2,
                "pdbqt_serial": 2,
                "pdbqt_altloc_id": "",
            },
            {
                "source_row_index": 3,
                "source_atom_id": None,
                "source_atom_name": "H",
                "source_coord": {"x": 1.1, "y": 2.1, "z": 3.1},
                "source_altloc_id": "",
                "residue_kind": "protein",
                "label_asym_id": "A",
                "entity_seq_id": 1,
                "auth_asym_id": "A",
                "auth_seq_num": 10,
                "ins_code": "",
                "comp_id": "ALA",
                "role": "template_added_hydrogen",
                "atom_name": "H",
                "element": "H",
                "meeko_key": "ALA",
                "template_id": "ALA-T",
                "pdbqt_atom_type": "HD",
                "owner_source_row_index": 1,
                "owner_pdb_serial": 1,
                "owner_pdbqt_serial": 1,
                "pdb_row_index": 3,
                "pdb_serial": 3,
                "pdb_altloc_id": "",
                "pdbqt_row_index": 3,
                "pdbqt_serial": 3,
                "pdbqt_altloc_id": "",
            },
        ],
        "source_to_pdb": {"1": 1, "2": 2},
        "source_to_pdbqt": {"1": 1, "2": 2},
        "pdb_to_source": [1, 2, None],
        "pdbqt_to_source": [1, 2, None],
        "pdb_to_pdbqt": [1, 2, 3],
        "hydrogen_accounting": {
            "merged_hydrogens": [],
        },
        "reason_codes": [],
        "mapping_sha256": "7" * 64,
    }


def blocked_mapping_document() -> dict:
    document = mapping_sample_document()
    document.update(
        {
            "status": "blocked",
            "outputs": {
                "receptor_pdbqt": None,
                "receptor_pdb": None,
            },
            "chain_map": [],
            "atom_counts": {
                "source_heavy_atoms": 2,
                "excluded_source_atoms": 1,
                "pdb_rows": 0,
                "pdbqt_rows": 0,
                "mapped_source_heavy_atoms": 0,
                "template_added_hydrogens_in_output": 0,
                "merged_hydrogens_not_in_output": 0,
            },
            "mappings": [],
            "source_to_pdb": {},
            "source_to_pdbqt": {},
            "pdb_to_source": [],
            "pdbqt_to_source": [],
            "pdb_to_pdbqt": [],
            "hydrogen_accounting": {"merged_hydrogens": []},
            "reason_codes": ["source_heavy_atom_unmapped"],
            "mapping_sha256": "8" * 64,
        }
    )
    return document


def passed_check() -> dict:
    return {
        "verdict": "passed",
        "reason_codes": [],
        "differences": [],
        "difference_count": 0,
        "evidence": {},
    }


def cross_check_passed_document() -> dict:
    mapping = mapping_sample_document()
    return {
        "schema_version": "1.0",
        "receptor_id": mapping["receptor_id"],
        "assembly_id": mapping["assembly_id"],
        "protocol_id": mapping["protocol_id"],
        "status": "passed",
        "reason_codes": [],
        "source": copy.deepcopy(mapping["source"]),
        "receptor_template_rule": copy.deepcopy(mapping["receptor_template_rule"]),
        "outputs": copy.deepcopy(mapping["outputs"]),
        "mapping_sha256": mapping["mapping_sha256"],
        "tolerances": copy.deepcopy(mapping["tolerances"]),
        "coordinates": {
            "verdict": "passed",
            "reason_codes": [],
            "differences": [],
            "compared_atoms": 2,
            "max_source_to_pdb_angstrom": 0.0001,
            "max_source_to_pdbqt_angstrom": 0.0002,
            "max_pdb_to_pdbqt_angstrom": 0.0003,
            "declared_source_tolerance_angstrom": 0.001,
            "declared_output_tolerance_angstrom": 0.0005,
        },
        "checks": {
            "source_heavy_atom_bijection": {
                **passed_check(),
                "evidence": {
                    "source_heavy_atoms": 2,
                    "mapped_source_heavy_atoms": 2,
                    "pdb_rows": 3,
                    "pdbqt_rows": 3,
                    "excluded_source_atoms": 0,
                },
            },
            "index_closure": {
                **passed_check(),
                "evidence": {
                    "forward_index_entries": 4,
                    "reverse_index_entries": 6,
                    "pdb_rows": 3,
                    "pdbqt_rows": 3,
                },
            },
            "residue_component_identity": {
                **passed_check(),
                "evidence": {
                    "chain_map_entries": 1,
                    "compared_rows": 3,
                    "mismatches_sampled": 0,
                },
            },
            "altloc_consistency": {
                **passed_check(),
                "evidence": {
                    "compared_rows": 3,
                    "nonblank_output_altlocs": 0,
                },
            },
            "hydrogen_owners_and_merge_counts": {
                **passed_check(),
                "evidence": {
                    "template_added_hydrogens_in_output": 1,
                    "merged_hydrogens_not_in_output": 0,
                    "owners_resolved": 1,
                },
            },
            "template_identity": {
                **passed_check(),
                "evidence": {
                    "compared_residues": 1,
                    "residues_with_template": 1,
                },
            },
            "atom_counts": {
                **passed_check(),
                "evidence": {
                    "source_heavy_atoms": 2,
                    "pdb_rows": 3,
                    "pdbqt_rows": 3,
                    "template_added_hydrogens_in_output": 1,
                },
            },
            "coordinate_comparison": {
                **passed_check(),
                "evidence": {
                    "compared_source_to_pdb": 2,
                    "compared_source_to_pdbqt": 2,
                    "compared_pdb_to_pdbqt": 3,
                    "max_source_to_pdb_angstrom": 0.0001,
                    "max_source_to_pdbqt_angstrom": 0.0002,
                    "max_pdb_to_pdbqt_angstrom": 0.0003,
                },
            },
        },
        "notes": [],
    }


def failed_cross_check_document() -> dict:
    document = cross_check_passed_document()
    document["status"] = "failed"
    document["reason_codes"] = ["source_heavy_atom_unmapped"]
    check = document["checks"]["source_heavy_atom_bijection"]
    check.update(
        {
            "verdict": "failed",
            "reason_codes": ["source_heavy_atom_unmapped"],
            "differences": ["source row 2 has no output mapping"],
            "difference_count": 1,
        }
    )
    check["evidence"]["mapped_source_heavy_atoms"] = 1
    return document


def failed_check_document(
    check_name: str,
    *,
    reasons: list[str] | None = None,
    differences: list[str] | None = None,
    difference_count: int = 1,
) -> dict:
    document = cross_check_passed_document()
    document["status"] = "failed"
    document["reason_codes"] = ["source_heavy_atom_unmapped"]
    document["checks"][check_name].update(
        {
            "verdict": "failed",
            "reason_codes": (
                ["source_heavy_atom_unmapped"] if reasons is None else reasons
            ),
            "differences": ["synthetic difference"] if differences is None else differences,
            "difference_count": difference_count,
        }
    )
    return document


def not_evaluable_check_document(check_name: str) -> dict:
    document = cross_check_passed_document()
    document["status"] = "not_evaluable"
    document["reason_codes"] = ["output_bytes_unreadable"]
    document["checks"][check_name].update(
        {
            "verdict": "not_evaluable",
            "reason_codes": ["output_bytes_unreadable"],
            "differences": [],
            "difference_count": 0,
        }
    )
    return document


def first_property(node: dict) -> str:
    return next(iter(node))


def iter_object_schemas(node, path=()):
    if isinstance(node, dict):
        if node.get("type") == "object":
            yield path, node
        for key, value in node.items():
            yield from iter_object_schemas(value, (*path, key))
    elif isinstance(node, list):
        for index, value in enumerate(node):
            yield from iter_object_schemas(value, (*path, str(index)))


# --- Schema metadata and closure -------------------------------------------------------


def test_mapping_schema_metadata_and_closed_shape():
    schema = load_schema(MAPPING_SCHEMA)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"] == f"{BASE_ID}{MAPPING_SCHEMA}.schema.json"
    assert schema["title"] == "Dock receptor atom mapping record"
    assert schema["description"]
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert tuple(schema["required"]) == MAPPING_REQUIRED_TOP_LEVEL
    assert tuple(schema["properties"]) == MAPPING_REQUIRED_TOP_LEVEL
    assert set(schema["$defs"]) == {
        "sha256",
        "rule_reference",
        "relative_path",
        "acquisition_file_ref",
        "file_ref",
        "nullable_file_ref",
        "reason_code",
    }
    assert schema["$defs"]["reason_code"]["enum"] == [
        "altloc_mismatch",
        "atom_count_mismatch",
        "chain_map_not_bijective",
        "excluded_source_atom_present",
        "hydrogen_owner_unresolved",
        "index_not_closed",
        "output_bytes_unreadable",
        "residue_identity_mismatch",
        "source_heavy_atom_unmapped",
        "template_identity_mismatch",
        "mapping_failed",
    ]


def test_cross_check_schema_metadata_and_closed_shape():
    schema = load_schema(CROSS_CHECK_SCHEMA)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"] == f"{BASE_ID}{CROSS_CHECK_SCHEMA}.schema.json"
    assert schema["title"] == "Dock receptor cross-check record"
    assert schema["description"]
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert tuple(schema["required"]) == CROSS_CHECK_REQUIRED_TOP_LEVEL
    assert tuple(schema["properties"]) == CROSS_CHECK_REQUIRED_TOP_LEVEL
    assert set(schema["$defs"]) == {
        "sha256",
        "rule_reference",
        "relative_path",
        "acquisition_file_ref",
        "file_ref",
        "nullable_file_ref",
        "reason_code",
    }
    assert schema["$defs"]["reason_code"]["enum"] == [
        "altloc_mismatch",
        "atom_count_mismatch",
        "chain_map_not_bijective",
        "coordinate_mismatch_pdb_to_pdbqt",
        "coordinate_mismatch_source_to_pdb",
        "coordinate_mismatch_source_to_pdbqt",
        "excluded_source_atom_present",
        "hydrogen_owner_unresolved",
        "index_not_closed",
        "mapping_record_invalid",
        "output_bytes_unreadable",
        "residue_identity_mismatch",
        "source_heavy_atom_unmapped",
        "template_identity_mismatch",
        "mapping_failed",
        "tolerance_invalid",
    ]
    assert tuple(schema["properties"]["checks"]["properties"]) == CHECK_NAMES


@pytest.mark.parametrize("schema_name", [MAPPING_SCHEMA, CROSS_CHECK_SCHEMA])
def test_every_object_schema_is_closed_and_requires_every_property(schema_name):
    schema = load_schema(schema_name)
    checked = 0
    for path, node in iter_object_schemas(schema):
        checked += 1
        if path and path[-1] in {"source_to_pdb", "source_to_pdbqt"}:
            assert node["propertyNames"] == {"pattern": "^[1-9][0-9]{0,9}$"}
            assert node["additionalProperties"] == {"type": "integer", "minimum": 1}
            continue
        assert node["additionalProperties"] is False, path
        assert set(node["required"]) == set(node["properties"]), path
    assert checked >= 10


# --- Positive examples -----------------------------------------------------------------


def test_mapped_mapping_document_validates():
    validate_document(mapping_sample_document(), MAPPING_SCHEMA, "mapping")


def test_blocked_mapping_document_validates():
    validate_document(blocked_mapping_document(), MAPPING_SCHEMA, "mapping")


def test_passed_cross_check_document_validates():
    validate_document(cross_check_passed_document(), CROSS_CHECK_SCHEMA, "cross-check")


def test_failed_cross_check_with_one_failed_check_validates():
    validate_document(failed_cross_check_document(), CROSS_CHECK_SCHEMA, "cross-check")


def test_not_evaluable_cross_check_with_one_unassessed_check_validates():
    document = not_evaluable_check_document("atom_counts")
    validate_document(document, CROSS_CHECK_SCHEMA, "cross-check")


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_failed_cross_check_accepts_each_failed_check(check_name):
    validate_document(
        failed_check_document(check_name),
        CROSS_CHECK_SCHEMA,
        "cross-check",
    )


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_not_evaluable_cross_check_accepts_each_unassessed_check(check_name):
    validate_document(
        not_evaluable_check_document(check_name),
        CROSS_CHECK_SCHEMA,
        "cross-check",
    )


def test_failed_cross_check_due_to_coordinates_validates():
    document = cross_check_passed_document()
    document["status"] = "failed"
    document["reason_codes"] = ["coordinate_mismatch_source_to_pdb"]
    document["coordinates"].update(
        {
            "verdict": "failed",
            "reason_codes": ["coordinate_mismatch_source_to_pdb"],
            "differences": ["source-to-PDB deviation exceeds tolerance"],
            "max_source_to_pdb_angstrom": 0.01,
        }
    )
    validate_document(document, CROSS_CHECK_SCHEMA, "cross-check")


def test_not_evaluable_coordinates_allow_null_maxima():
    document = cross_check_passed_document()
    document["status"] = "not_evaluable"
    document["reason_codes"] = ["output_bytes_unreadable"]
    document["coordinates"].update(
        {
            "verdict": "not_evaluable",
            "reason_codes": ["output_bytes_unreadable"],
            "differences": [],
            "compared_atoms": 0,
            "max_source_to_pdb_angstrom": None,
            "max_source_to_pdbqt_angstrom": None,
            "max_pdb_to_pdbqt_angstrom": None,
        }
    )
    validate_document(document, CROSS_CHECK_SCHEMA, "cross-check")


def test_reason_code_order_is_a_runtime_check_not_a_schema_constraint():
    # Enum order for the top-level sorted union is a runtime requirement. The schema enforces
    # enum membership and uniqueItems, while accepting a non-sorted unique list.
    mapping = blocked_mapping_document()
    mapping["reason_codes"] = ["mapping_failed", "atom_count_mismatch"]
    validate_document(mapping, MAPPING_SCHEMA, "mapping")

    cross_check = failed_cross_check_document()
    cross_check["reason_codes"] = ["template_identity_mismatch", "altloc_mismatch"]
    cross_check["checks"]["source_heavy_atom_bijection"]["reason_codes"] = [
        "template_identity_mismatch",
        "altloc_mismatch",
    ]
    validate_document(cross_check, CROSS_CHECK_SCHEMA, "cross-check")


# --- Mapping negative cases ------------------------------------------------------------


MAPPING_BAD_CASES = [
    (
        "missing-required-field",
        drop_at(("mappings",)),
        ("'mappings' is a required property",),
    ),
    (
        "additional-root-property",
        set_at(("unexpected",), 1),
        ("Additional properties are not allowed", "unexpected"),
    ),
    (
        "wrong-schema-version",
        set_at(("schema_version",), "2.0"),
        ("schema_version",),
    ),
    (
        "mapped-with-reason-code",
        set_at(("reason_codes",), ["mapping_failed"]),
        ("reason_codes", "is expected to be empty"),
    ),
    (
        "mapped-with-empty-mappings",
        set_at(("mappings",), []),
        ("mappings", "should be non-empty"),
    ),
    (
        "mapped-with-null-pdbqt-output",
        set_at(("outputs", "receptor_pdbqt"), None),
        ("outputs.receptor_pdbqt",),
    ),
    (
        "mapped-with-null-pdb-output",
        set_at(("outputs", "receptor_pdb"), None),
        ("outputs.receptor_pdb",),
    ),
    (
        "blocked-with-empty-reason-codes",
        set_at(("reason_codes",), []),
        ("reason_codes", "should be non-empty"),
    ),
    (
        "blocked-with-nonempty-mappings",
        lambda document: at(
            document,
            ("mappings",),
            [copy.deepcopy(mapping_sample_document()["mappings"][0])],
        ),
        ("mappings", "is expected to be empty"),
    ),
    (
        "blocked-with-nonempty-source-to-pdb",
        set_at(("source_to_pdb",), {"1": 1}),
        ("source_to_pdb", "is expected to be empty"),
    ),
    (
        "blocked-with-nonempty-source-to-pdbqt",
        set_at(("source_to_pdbqt",), {"1": 1}),
        ("source_to_pdbqt", "is expected to be empty"),
    ),
    (
        "blocked-with-nonempty-pdb-to-source",
        set_at(("pdb_to_source",), [1]),
        ("pdb_to_source", "is expected to be empty"),
    ),
    (
        "blocked-with-nonempty-pdbqt-to-source",
        set_at(("pdbqt_to_source",), [1]),
        ("pdbqt_to_source", "is expected to be empty"),
    ),
    (
        "blocked-with-nonempty-pdb-to-pdbqt",
        set_at(("pdb_to_pdbqt",), [1]),
        ("pdb_to_pdbqt", "is expected to be empty"),
    ),
    (
        "blocked-with-pdb-rows",
        set_at(("atom_counts", "pdb_rows"), 1),
        ("atom_counts.pdb_rows",),
    ),
    (
        "blocked-with-pdbqt-rows",
        set_at(("atom_counts", "pdbqt_rows"), 1),
        ("atom_counts.pdbqt_rows",),
    ),
    (
        "blocked-with-mapped-heavy-atoms",
        set_at(("atom_counts", "mapped_source_heavy_atoms"), 1),
        ("atom_counts.mapped_source_heavy_atoms",),
    ),
    (
        "blocked-with-template-added-hydrogens",
        set_at(("atom_counts", "template_added_hydrogens_in_output"), 1),
        ("atom_counts.template_added_hydrogens_in_output",),
    ),
    (
        "blocked-with-merged-hydrogen-count",
        set_at(("atom_counts", "merged_hydrogens_not_in_output"), 1),
        ("atom_counts.merged_hydrogens_not_in_output",),
    ),
    (
        "blocked-with-merged-hydrogen-record",
        set_at(
            ("hydrogen_accounting", "merged_hydrogens"),
            [
                {
                    "owner_source_row_index": 1,
                    "meeko_key": "ALA",
                    "template_atom_name": "H1",
                    "pdbqt_atom_type": "HD",
                }
            ],
        ),
        ("hydrogen_accounting.merged_hydrogens", "is expected to be empty"),
    ),
    (
        "nonblank-pdb-altloc",
        set_at(("mappings", 0, "pdb_altloc_id"), "A"),
        ("mappings.0.pdb_altloc_id", "'' was expected"),
    ),
    (
        "nonblank-pdbqt-altloc",
        set_at(("mappings", 0, "pdbqt_altloc_id"), "B"),
        ("mappings.0.pdbqt_altloc_id", "'' was expected"),
    ),
    (
        "output-tolerance-at-bound",
        set_at(("tolerances", "output_coordinate_angstrom"), 0.001),
        ("tolerances.output_coordinate_angstrom",),
    ),
    (
        "output-tolerance-above-bound",
        set_at(("tolerances", "output_coordinate_angstrom"), 0.002),
        ("tolerances.output_coordinate_angstrom",),
    ),
    (
        "source-tolerance-zero",
        set_at(("tolerances", "source_coordinate_angstrom"), 0),
        ("tolerances.source_coordinate_angstrom",),
    ),
    (
        "source-to-pdb-property-name-leading-zero",
        set_at(("source_to_pdb",), {"01": 1}),
        ("source_to_pdb", "does not match"),
    ),
    (
        "source-to-pdb-property-name-nonnumeric",
        set_at(("source_to_pdb",), {"atom": 1}),
        ("source_to_pdb", "does not match"),
    ),
    (
        "source-to-pdbqt-property-name",
        set_at(("source_to_pdbqt",), {"0": 1}),
        ("source_to_pdbqt", "does not match"),
    ),
    (
        "source-to-pdb-zero-target",
        set_at(("source_to_pdb",), {"1": 0}),
        ("source_to_pdb",),
    ),
    (
        "pdb-to-source-zero-index",
        set_at(("pdb_to_source",), [1, 0, None]),
        ("pdb_to_source.1",),
    ),
    (
        "pdbqt-to-source-negative-index",
        set_at(("pdbqt_to_source",), [1, -1, None]),
        ("pdbqt_to_source.1",),
    ),
    (
        "pdb-to-pdbqt-null-index",
        set_at(("pdb_to_pdbqt",), [1, None, 3]),
        ("pdb_to_pdbqt.1",),
    ),
    (
        "duplicate-mapping-reason-codes",
        set_at(("reason_codes",), ["mapping_failed", "mapping_failed"]),
        ("reason_codes", "non-unique"),
    ),
    (
        "unknown-mapping-reason-code",
        set_at(("reason_codes",), ["not_a_reason"]),
        ("reason_codes", "not_a_reason"),
    ),
    (
        "chain-map-output-chain-pattern",
        set_at(("chain_map", 0, "output_chain"), "A-B"),
        ("chain_map.0.output_chain",),
    ),
    (
        "mapping-row-missing-field",
        drop_at(("mappings", 0, "element")),
        ("mappings.0", "'element' is a required property"),
    ),
    (
        "source-coordinate-missing-axis",
        drop_at(("mappings", 0, "source_coord", "z")),
        ("mappings.0.source_coord", "'z' is a required property"),
    ),
    (
        "merged-hydrogen-extra-field",
        lambda document: at(
            document,
            ("hydrogen_accounting", "merged_hydrogens"),
            [
                {
                    "owner_source_row_index": 1,
                    "meeko_key": "ALA",
                    "template_atom_name": "H1",
                    "pdbqt_atom_type": "HD",
                    "unexpected": True,
                }
            ],
        ),
        ("hydrogen_accounting.merged_hydrogens.0", "unexpected"),
    ),
]

MAPPING_MAPPED_BAD_CASES = [
    case for case in MAPPING_BAD_CASES if not case[0].startswith("blocked-")
]
MAPPING_BLOCKED_BAD_CASES = [
    case for case in MAPPING_BAD_CASES if case[0].startswith("blocked-")
]


@pytest.mark.parametrize(
    "name,mutate,fragments",
    MAPPING_MAPPED_BAD_CASES,
    ids=[name for name, _, _ in MAPPING_MAPPED_BAD_CASES],
)
def test_invalid_mapped_or_nonconditional_mapping_documents_are_refused(
    name, mutate, fragments
):
    document = mutate(mapping_sample_document())
    assert_schema_error(document, MAPPING_SCHEMA, *fragments)


@pytest.mark.parametrize("owner_field", OWNER_FIELDS)
def test_template_added_hydrogen_requires_integer_owner_fields(owner_field):
    document = at(mapping_sample_document(), ("mappings", 2, owner_field), None)
    assert_schema_error(
        document,
        MAPPING_SCHEMA,
        f"mappings.2.{owner_field}",
        "is not of type 'integer'",
    )


@pytest.mark.parametrize("owner_field", OWNER_FIELDS)
def test_source_heavy_atom_requires_null_owner_fields(owner_field):
    document = at(mapping_sample_document(), ("mappings", 0, owner_field), 1)
    assert_schema_error(
        document,
        MAPPING_SCHEMA,
        f"mappings.0.{owner_field}",
        "is not of type 'null'",
    )


@pytest.mark.parametrize(
    "name,mutate,fragments",
    MAPPING_BLOCKED_BAD_CASES,
    ids=[name for name, _, _ in MAPPING_BLOCKED_BAD_CASES],
)
def test_blocked_mapping_conditional_errors_are_refused(name, mutate, fragments):
    document = mutate(blocked_mapping_document())
    assert_schema_error(document, MAPPING_SCHEMA, *fragments)


# --- Cross-check negative cases --------------------------------------------------------


CROSS_CHECK_BAD_CASES = [
    (
        "missing-required-field",
        drop_at(("notes",)),
        ("'notes' is a required property",),
    ),
    (
        "additional-root-property",
        set_at(("unexpected",), 1),
        ("Additional properties are not allowed", "unexpected"),
    ),
    (
        "wrong-schema-version",
        set_at(("schema_version",), "2.0"),
        ("schema_version",),
    ),
    (
        "passed-with-top-level-reason-code",
        set_at(("reason_codes",), ["mapping_failed"]),
        ("reason_codes", "is expected to be empty"),
    ),
    (
        "unknown-top-level-reason-code",
        lambda document: at(
            document,
            ("reason_codes",),
            ["not_a_reason"],
        ),
        ("reason_codes", "not_a_reason"),
    ),
    (
        "output-tolerance-at-bound",
        set_at(("tolerances", "output_coordinate_angstrom"), 0.001),
        ("tolerances.output_coordinate_angstrom",),
    ),
    (
        "output-tolerance-above-bound",
        set_at(("tolerances", "output_coordinate_angstrom"), 0.002),
        ("tolerances.output_coordinate_angstrom",),
    ),
    (
        "source-tolerance-zero",
        set_at(("tolerances", "source_coordinate_angstrom"), 0),
        ("tolerances.source_coordinate_angstrom",),
    ),
    (
        "unknown-check-name",
        lambda document: at(
            document,
            ("checks", "unknown_check"),
            copy.deepcopy(document["checks"]["source_heavy_atom_bijection"]),
        ),
        ("checks", "Additional properties are not allowed", "unknown_check"),
    ),
    (
        "passed-coordinate-comparison-with-reason-code",
        set_at(("coordinates", "reason_codes"), ["mapping_failed"]),
        ("coordinates.reason_codes", "is expected to be empty"),
    ),
    (
        "passed-coordinate-comparison-with-zero-compared-atoms",
        set_at(("coordinates", "compared_atoms"), 0),
        ("coordinates.compared_atoms",),
    ),
    (
        "passed-coordinate-comparison-with-null-source-to-pdb",
        set_at(("coordinates", "max_source_to_pdb_angstrom"), None),
        ("coordinates.max_source_to_pdb_angstrom",),
    ),
    (
        "passed-coordinate-comparison-with-null-source-to-pdbqt",
        set_at(("coordinates", "max_source_to_pdbqt_angstrom"), None),
        ("coordinates.max_source_to_pdbqt_angstrom",),
    ),
    (
        "passed-coordinate-comparison-with-null-pdb-to-pdbqt",
        set_at(("coordinates", "max_pdb_to_pdbqt_angstrom"), None),
        ("coordinates.max_pdb_to_pdbqt_angstrom",),
    ),
    (
        "failed-coordinate-comparison-without-any-numeric-maximum",
        lambda document: at(
            at(
                at(
                    at(
                        at(
                            at(
                                at(
                                    at(
                                        at(
                                            document,
                                            ("status",),
                                            "failed",
                                        ),
                                        ("reason_codes",),
                                        ["coordinate_mismatch_source_to_pdb"],
                                    ),
                                    ("coordinates", "verdict"),
                                    "failed",
                                ),
                                ("coordinates", "reason_codes"),
                                ["coordinate_mismatch_source_to_pdb"],
                            ),
                            ("coordinates", "differences"),
                            ["synthetic coordinate mismatch"],
                        ),
                        ("coordinates", "max_source_to_pdb_angstrom"),
                        None,
                    ),
                    ("coordinates", "max_source_to_pdbqt_angstrom"),
                    None,
                ),
                ("coordinates", "max_pdb_to_pdbqt_angstrom"),
                None,
            ),
            ("notes",),
            [],
        ),
        ("coordinates", "not valid under any of the given schemas"),
    ),
    (
        "duplicate-notes",
        set_at(("notes",), ["same", "same"]),
        ("notes", "non-unique"),
    ),
    (
        "too-many-notes",
        set_at(("notes",), [f"note-{index}" for index in range(51)]),
        ("notes", "too long"),
    ),
    (
        "duplicate-top-level-reason-codes",
        lambda document: at(
            document,
            ("reason_codes",),
            ["mapping_failed", "mapping_failed"],
        ),
        ("reason_codes", "non-unique"),
    ),
]


@pytest.mark.parametrize(
    "name,mutate,fragments",
    CROSS_CHECK_BAD_CASES,
    ids=[name for name, _, _ in CROSS_CHECK_BAD_CASES],
)
def test_invalid_passed_cross_check_documents_are_refused(name, mutate, fragments):
    document = mutate(cross_check_passed_document())
    assert_schema_error(document, CROSS_CHECK_SCHEMA, *fragments)


def test_failed_cross_check_requires_reason_codes():
    document = at(failed_cross_check_document(), ("reason_codes",), [])
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "reason_codes",
        "should be non-empty",
    )


def test_failed_cross_check_requires_a_failed_component():
    document = cross_check_passed_document()
    document["status"] = "failed"
    document["reason_codes"] = ["mapping_failed"]
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "not valid under any of the given schemas",
    )


def test_passed_top_level_rejects_failed_check():
    document = failed_check_document("atom_counts")
    document["status"] = "passed"
    document["reason_codes"] = []
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "checks.atom_counts.verdict",
    )


def test_passed_top_level_rejects_failed_coordinates():
    document = cross_check_passed_document()
    document["coordinates"]["verdict"] = "failed"
    document["coordinates"]["reason_codes"] = ["coordinate_mismatch_source_to_pdb"]
    document["coordinates"]["differences"] = ["synthetic mismatch"]
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "coordinates.verdict",
    )


def test_not_evaluable_rejects_failed_check():
    document = failed_check_document("source_heavy_atom_bijection")
    document["status"] = "not_evaluable"
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "checks.source_heavy_atom_bijection.verdict",
    )


def test_not_evaluable_requires_an_unassessed_component():
    document = cross_check_passed_document()
    document["status"] = "not_evaluable"
    document["reason_codes"] = ["output_bytes_unreadable"]
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "not valid under any of the given schemas",
    )


def test_not_evaluable_requires_top_level_reason_codes():
    document = not_evaluable_check_document("source_heavy_atom_bijection")
    document["reason_codes"] = []
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "reason_codes",
        "should be non-empty",
    )


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_passed_check_rejects_reason_code(check_name):
    document = at(
        cross_check_passed_document(),
        ("checks", check_name, "reason_codes"),
        ["mapping_failed"],
    )
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        f"checks.{check_name}.reason_codes",
        "is expected to be empty",
    )


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_failed_check_rejects_empty_differences(check_name):
    document = failed_check_document(check_name, differences=[])
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        f"checks.{check_name}.differences",
        "should be non-empty",
    )


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_failed_check_rejects_empty_reason_codes(check_name):
    document = failed_check_document(check_name, reasons=[])
    document["reason_codes"] = ["mapping_failed"]
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        f"checks.{check_name}.reason_codes",
        "should be non-empty",
    )


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_failed_check_rejects_zero_difference_count(check_name):
    document = failed_check_document(check_name, difference_count=0)
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        f"checks.{check_name}.difference_count",
    )


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_not_evaluable_check_rejects_nonempty_differences(check_name):
    document = not_evaluable_check_document(check_name)
    document["checks"][check_name]["differences"] = ["unexpected difference"]
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        f"checks.{check_name}.differences",
        "is expected to be empty",
    )


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_not_evaluable_check_rejects_nonzero_difference_count(check_name):
    document = not_evaluable_check_document(check_name)
    document["checks"][check_name]["difference_count"] = 1
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        f"checks.{check_name}.difference_count",
        "0 was expected",
    )


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_not_evaluable_check_requires_reason_code(check_name):
    document = not_evaluable_check_document(check_name)
    document["checks"][check_name]["reason_codes"] = []
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        f"checks.{check_name}.reason_codes",
        "should be non-empty",
    )


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_check_evidence_is_closed(check_name):
    document = cross_check_passed_document()
    document["checks"][check_name]["evidence"]["extra"] = 0
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        f"checks.{check_name}.evidence",
        "Additional properties are not allowed",
        "extra",
    )


@pytest.mark.parametrize("check_name", CHECK_NAMES)
def test_check_evidence_requires_every_field(check_name):
    document = cross_check_passed_document()
    evidence = document["checks"][check_name]["evidence"]
    missing = first_property(evidence)
    del evidence[missing]
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        f"checks.{check_name}.evidence",
        f"'{missing}' is a required property",
    )


def test_check_evidence_counts_are_nonnegative_integers():
    document = at(
        cross_check_passed_document(),
        ("checks", "source_heavy_atom_bijection", "evidence", "source_heavy_atoms"),
        -1,
    )
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "checks.source_heavy_atom_bijection.evidence.source_heavy_atoms",
    )


def test_coordinate_comparison_evidence_maxima_are_nonnegative_or_null():
    document = at(
        cross_check_passed_document(),
        (
            "checks",
            "coordinate_comparison",
            "evidence",
            "max_source_to_pdb_angstrom",
        ),
        -0.1,
    )
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "checks.coordinate_comparison.evidence.max_source_to_pdb_angstrom",
    )


def test_check_differences_are_unique_and_bounded():
    document = cross_check_passed_document()
    check = document["checks"]["index_closure"]
    check.update(
        {
            "verdict": "failed",
            "reason_codes": ["index_not_closed"],
            "differences": ["same", "same"],
            "difference_count": 2,
        }
    )
    document["status"] = "failed"
    document["reason_codes"] = ["index_not_closed"]
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "checks.index_closure.differences",
        "non-unique",
    )


def test_coordinate_not_evaluable_requires_reason_and_forbids_differences():
    document = cross_check_passed_document()
    document["status"] = "not_evaluable"
    document["reason_codes"] = ["output_bytes_unreadable"]
    document["coordinates"].update(
        {
            "verdict": "not_evaluable",
            "reason_codes": [],
            "differences": ["unexpected"],
        }
    )
    assert_schema_error(
        document,
        CROSS_CHECK_SCHEMA,
        "coordinates.reason_codes",
        "coordinates.differences",
    )
