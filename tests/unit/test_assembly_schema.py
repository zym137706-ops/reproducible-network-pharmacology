"""M3.4.2 synthetic assembly-enumeration contract and frozen-mmCIF fixture tests.

All structures and records are synthetic. These tests cover record shape, conditional
status rules, deterministic fixture generation and offline frozen-file verification.
"""

from __future__ import annotations

import copy
import hashlib
from dataclasses import replace

import pytest
from dock_assembly_support import (
    BASE,
    AssemblySpec,
    Chain,
    frozen_directory,
    mmcif_text,
)
from jsonschema import Draft202012Validator
from receptor_support import ACCESSION, PDB_ID

from rnp.config import load_schema
from rnp.receptors import open_acquisition
from rnp.receptors.mmcif import read_mmcf

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
SCHEMA = "dock_assembly_enumeration"
SHA = "a" * 64
PROTOCOL = "PROT-" + "b" * 64
REASON_CODES = [
    "assembly_drift",
    "assembly_instance_without_coordinates",
    "declared_chain_absent",
    "instance_identity_conflict",
    "multiple_models",
    "no_retained_protein_chain",
    "symmetry_expansion_required",
    "unknown_assembly_instance",
]


def problems(instance: dict) -> list[str]:
    validator = Draft202012Validator(load_schema(SCHEMA))
    return [error.message for error in validator.iter_errors(instance)]


def changed(record: dict, *edits: tuple[tuple, object]) -> dict:
    out = copy.deepcopy(record)
    for path, value in edits:
        node = out
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = value
    return out


def enumerated_record() -> dict:
    return {
        "schema_version": "1.0",
        "pdb_id": "9ZZZ",
        "accession": "P00918",
        "assembly_id": "1",
        "protocol_id": PROTOCOL,
        "protein_chain_policy": "all_assembly_protein_chains",
        "acquisition_id": "20261224T000000Z_receptortest",
        "acquisition_record_sha256": SHA,
        "structure_file": {
            "file": "9ZZZ/9ZZZ.cif",
            "sha256": "c" * 64,
        },
        "model_count": 1,
        "requires_symmetry_expansion": False,
        "oper_expressions": ["1"],
        "assembly_instances": [
            {"label_asym_id": "A", "entity_id": "1"},
            {"label_asym_id": "B", "entity_id": "1"},
            {"label_asym_id": "L", "entity_id": "2"},
        ],
        "protein_chains": [
            {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"},
            {"entity_id": "1", "label_asym_id": "B", "auth_asym_id": "B"},
        ],
        "retained_protein_chains": [
            {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"},
            {"entity_id": "1", "label_asym_id": "B", "auth_asym_id": "B"},
        ],
        "other_instances": [
            {"entity_id": "2", "label_asym_id": "L", "comp_ids": ["LIG"]},
        ],
        "status": "enumerated",
        "reason_codes": [],
    }


def blocked_record() -> dict:
    return changed(
        enumerated_record(),
        (("status",), "blocked"),
        (("requires_symmetry_expansion",), True),
        (("reason_codes",), ["symmetry_expansion_required"]),
        (("protein_chains",), []),
        (("retained_protein_chains",), []),
        (("other_instances",), []),
    )


def test_schema_is_closed_draft_2020_12_with_repository_metadata():
    schema = load_schema(SCHEMA)
    Draft202012Validator.check_schema(schema)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"] == f"{BASE_ID}{SCHEMA}.schema.json"
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert schema["title"] and schema["description"]
    assert schema["required"] == list(schema["properties"])
    assert schema["required"] == [
        "schema_version",
        "pdb_id",
        "accession",
        "assembly_id",
        "protocol_id",
        "protein_chain_policy",
        "acquisition_id",
        "acquisition_record_sha256",
        "structure_file",
        "model_count",
        "requires_symmetry_expansion",
        "oper_expressions",
        "assembly_instances",
        "protein_chains",
        "retained_protein_chains",
        "other_instances",
        "status",
        "reason_codes",
    ]


def test_shared_contract_definitions_match_receptor_and_acquisition_schemas():
    schema = load_schema(SCHEMA)
    receptor = load_schema("dock_receptor_preparation")
    acquisition = load_schema("acquisition_record")
    source = receptor["properties"]["source"]["properties"]

    assert schema["$defs"]["sha256"] == receptor["$defs"]["sha256"]
    assert (
        schema["$defs"]["acquisition_file_ref"]
        == receptor["$defs"]["acquisition_file_ref"]
    )
    for field in (
        "acquisition_id",
        "acquisition_record_sha256",
        "structure_file",
        "model_count",
        "requires_symmetry_expansion",
    ):
        assert schema["properties"][field] == source[field], field
    assert (
        schema["properties"]["assembly_id"]["pattern"]
        == receptor["properties"]["assembly_id"]["pattern"]
    )
    assert (
        schema["properties"]["protocol_id"]["pattern"]
        == receptor["properties"]["protocol_id"]["pattern"]
    )
    assert (
        schema["properties"]["accession"]["pattern"]
        == acquisition["$defs"]["item"]["properties"]["uniprot_accession"]["pattern"]
    )
    retained_item = receptor["properties"]["retained_protein_chains"]["items"]
    assert schema["properties"]["protein_chains"]["items"] == retained_item
    assert schema["properties"]["retained_protein_chains"]["items"] == retained_item


def test_reason_code_vocabulary_is_exact():
    schema = load_schema(SCHEMA)
    assert schema["$defs"]["reason_code"]["enum"] == REASON_CODES
    assert schema["properties"]["reason_codes"]["items"] == {
        "$ref": "#/$defs/reason_code"
    }


def test_sorted_deduplicated_collections_are_documented():
    schema = load_schema(SCHEMA)
    for field in (
        "oper_expressions",
        "assembly_instances",
        "protein_chains",
        "retained_protein_chains",
        "other_instances",
    ):
        description = schema["properties"][field]["description"].lower()
        assert "sorted" in description, field
        assert schema["properties"][field]["uniqueItems"] is True, field
    other = schema["properties"]["other_instances"]["items"]["properties"]["comp_ids"]
    assert other["uniqueItems"] is True
    assert "sorted" in other["description"].lower()


@pytest.mark.parametrize("maker", [enumerated_record, blocked_record])
def test_good_enumerated_and_blocked_examples_pass(maker):
    assert problems(maker()) == []


def test_every_top_level_key_is_required():
    record = enumerated_record()
    for key in record:
        missing = copy.deepcopy(record)
        del missing[key]
        assert problems(missing), key


def test_every_nested_object_is_closed_and_requires_all_fields():
    cases = [
        (("structure_file",), {"file", "sha256"}),
        (("assembly_instances", 0), {"label_asym_id", "entity_id"}),
        (("protein_chains", 0), {"entity_id", "label_asym_id", "auth_asym_id"}),
        (
            ("retained_protein_chains", 0),
            {"entity_id", "label_asym_id", "auth_asym_id"},
        ),
        (("other_instances", 0), {"entity_id", "label_asym_id", "comp_ids"}),
    ]
    for path, keys in cases:
        for key in keys:
            record = enumerated_record()
            node = record
            for part in path:
                node = node[part]
            del node[key]
            assert problems(record), (*path, key)
        record = enumerated_record()
        node = record
        for part in path:
            node = node[part]
        node["extra"] = "not allowed"
        assert problems(record), (*path, "extra")


def test_sha256_fields_require_64_lowercase_hex_digits():
    bad = ["", "a" * 63, "a" * 65, "A" * 64, "g" * 64, 5]
    for path in (
        ("acquisition_record_sha256",),
        ("structure_file", "sha256"),
    ):
        for value in bad:
            assert problems(changed(enumerated_record(), (path, value))), (path, value)


def test_identifiers_policy_and_numeric_bounds():
    for value in ("9ZZ", "9ZZZZ", "9ZZ-", "9Z Z", "", None):
        assert problems(changed(enumerated_record(), (("pdb_id",), value))), value
    assert problems(changed(enumerated_record(), (("pdb_id",), "9zaz"))) == []

    for value in ("", " 1", "1 ", "a\tb", "a\rb", "a\nb", None):
        assert problems(changed(enumerated_record(), (("assembly_id",), value))), value

    for value in ("P00918-2", "p00918", "P0091", "", None):
        assert problems(changed(enumerated_record(), (("accession",), value))), value

    for value in ("PROT-" + "A" * 64, "PROT-" + "a" * 63, "PROT-" + "a" * 65):
        assert problems(changed(enumerated_record(), (("protocol_id",), value))), value

    for value in ("declared_receptor_chain", "all", None):
        assert problems(
            changed(enumerated_record(), (("protein_chain_policy",), value))
        ), value
    for value in (0, -1, 1.5, True, "1", None):
        assert problems(changed(enumerated_record(), (("model_count",), value))), value
    for value in (0, 1, "true", None):
        assert problems(
            changed(enumerated_record(), (("requires_symmetry_expansion",), value))
        ), value


def test_oper_expressions_are_unique_nonempty_strings_without_whitespace():
    good = changed(enumerated_record(), (("oper_expressions",), ["1", "2", "3-101"]))
    assert problems(good) == []
    assert problems(changed(enumerated_record(), (("oper_expressions",), []))) == []
    for value in (["1", "1"], [""], ["1 2"], ["1\n2"], [1], "1"):
        assert problems(changed(enumerated_record(), (("oper_expressions",), value))), value


def test_assembly_instance_and_chain_rows_enforce_patterns_and_uniqueness():
    good = changed(
        enumerated_record(),
        (("assembly_instances",), [
            {"label_asym_id": "A1", "entity_id": "10"},
            {"label_asym_id": "B2", "entity_id": "11"},
        ]),
    )
    assert problems(good) == []

    duplicate_instance = [
        {"label_asym_id": "A", "entity_id": "1"},
        {"label_asym_id": "A", "entity_id": "1"},
    ]
    for value in (
        duplicate_instance,
        [{"label_asym_id": "A-1", "entity_id": "1"}],
        [{"label_asym_id": "A", "entity_id": "entity-one"}],
        [{"label_asym_id": "A"}],
    ):
        assert problems(changed(enumerated_record(), (("assembly_instances",), value))), value

    chain = {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"}
    duplicate_chains = [chain, copy.deepcopy(chain)]
    for field in ("protein_chains", "retained_protein_chains"):
        assert problems(changed(enumerated_record(), ((field,), duplicate_chains))), field
        assert problems(
            changed(enumerated_record(), ((field,), [{"entity_id": "1"}]))
        ), field


def test_other_instance_comp_ids_are_nonempty_unique_and_nonempty_strings():
    good = changed(
        enumerated_record(),
        (
            ("other_instances",),
            [{"entity_id": "2", "label_asym_id": "L", "comp_ids": ["HOH", "LIG"]}],
        ),
    )
    assert problems(good) == []
    for comp_ids in ([], ["LIG", "LIG"], [""], [1], "LIG"):
        record = changed(
            enumerated_record(),
            (
                ("other_instances",),
                [{"entity_id": "2", "label_asym_id": "L", "comp_ids": comp_ids}],
            ),
        )
        assert problems(record), comp_ids


def test_status_conditionals_enforce_reason_and_instance_arrays():
    bad = [
        ("wrong-schema-version", changed(
            enumerated_record(), (("schema_version",), "2.0")
        )),
        ("unknown-reason", changed(
            blocked_record(), (("reason_codes",), ["not_a_reason"])
        )),
        ("enumerated-with-reason", changed(
            enumerated_record(), (("reason_codes",), ["multiple_models"])
        )),
        ("enumerated-without-retained", changed(
            enumerated_record(), (("retained_protein_chains",), [])
        )),
        ("blocked-without-reason", changed(
            blocked_record(), (("reason_codes",), [])
        )),
        ("blocked-with-protein-chains", changed(
            blocked_record(),
            (("protein_chains",), enumerated_record()["protein_chains"]),
        )),
        ("blocked-with-retained", changed(
            blocked_record(),
            (("retained_protein_chains",), enumerated_record()["retained_protein_chains"]),
        )),
        ("blocked-with-other", changed(
            blocked_record(),
            (("other_instances",), enumerated_record()["other_instances"]),
        )),
        ("duplicate-reason", changed(
            blocked_record(),
            (
                ("reason_codes",),
                ["symmetry_expansion_required", "symmetry_expansion_required"],
            ),
        )),
        ("invalid-status", changed(enumerated_record(), (("status",), "complete"))),
        ("extra-top-level-property", changed(enumerated_record(), (("extra",), 1))),
    ]
    for label, record in bad:
        assert problems(record), label


def test_default_mmcif_is_deterministic_and_minimal_complete():
    text = mmcif_text()
    assert text.encode("utf-8") == mmcif_text(BASE).encode("utf-8")
    block = read_mmcf(text)
    assert block.name == "9ZZZ"
    assert block.value("entry", "id") == "9ZZZ"
    assert len(block.rows("entity")) == 2
    assert len(block.rows("struct_asym")) == 3
    assert len(block.rows("pdbx_struct_assembly_gen")) == 1
    assert len(block.rows("atom_site")) == 5
    assert len(block.rows("pdbx_struct_assembly")) == 1
    assert len(block.rows("pdbx_struct_oper_list")) == 1
    assert not block.has("symmetry")
    assert not block.has("cell")

    assembly = block.rows("pdbx_struct_assembly")[0]
    assert assembly["id"] == "1"
    assert assembly["method_details"] == "?"
    assert assembly["oligomeric_details"] == "global"
    assert assembly["oligomeric_count"] == "2"

    atoms = block.rows("atom_site")
    assert [row["group_pdb"] for row in atoms] == [
        "ATOM",
        "ATOM",
        "ATOM",
        "ATOM",
        "HETATM",
    ]
    assert [row["label_asym_id"] for row in atoms] == ["A", "A", "B", "B", "L"]
    assert atoms[-1]["label_seq_id"] == "."
    assert atoms[-1]["label_comp_id"] == "LIG"


@pytest.mark.parametrize(
    "field,category",
    [
        ("omit_assembly", "pdbx_struct_assembly"),
        ("omit_gen", "pdbx_struct_assembly_gen"),
        ("omit_oper_list", "pdbx_struct_oper_list"),
        ("omit_struct_asym", "struct_asym"),
    ],
)
def test_omit_flags_remove_the_corresponding_category(field, category):
    spec = replace(BASE, **{field: True})
    block = read_mmcf(mmcif_text(spec))
    assert not block.has(category), (field, category)


def test_with_coordinates_false_omits_atom_rows_but_keeps_the_instance():
    spec = replace(
        BASE,
        chains=(
            Chain("A", "1", "A", with_coordinates=False),
            *BASE.chains[1:],
        ),
    )
    block = read_mmcf(mmcif_text(spec))
    assert [row["label_asym_id"] for row in block.rows("atom_site")] == [
        "B",
        "B",
        "L",
    ]
    assert any(row["id"] == "A" for row in block.rows("struct_asym"))


def test_emit_model_column_controls_the_atom_site_model_tag():
    default_block = read_mmcf(mmcif_text())
    default_tags = default_block.loops["atom_site"].tags
    assert "_atom_site.pdbx_pdb_model_num" in default_tags
    assert all(row["pdbx_pdb_model_num"] == "1" for row in default_block.rows("atom_site"))

    without_model = read_mmcf(mmcif_text(replace(BASE, emit_model_column=False)))
    assert all(
        not tag.endswith(".pdbx_pdb_model_num")
        for tag in without_model.loops["atom_site"].tags
    )
    assert all(
        "pdbx_pdb_model_num" not in row for row in without_model.rows("atom_site")
    )


def test_cif_block_override_changes_block_name_only():
    text = mmcif_text(replace(BASE, cif_block="8ABC"))
    block = read_mmcf(text)
    assert block.name == "8ABC"
    assert block.value("entry", "id") == "9ZZZ"


def test_frozen_directory_opens_and_structure_hash_matches_file_bytes(tmp_path):
    out = frozen_directory(tmp_path)
    acquisition = open_acquisition(out)
    frozen = acquisition.item(PDB_ID, ACCESSION)
    structure_ref = frozen.files["structure"]
    raw = (out / structure_ref["file"]).read_bytes()
    assert raw == mmcif_text().encode("utf-8")
    assert structure_ref["sha256"] == hashlib.sha256(raw).hexdigest()
    assert frozen.acquisition_id == acquisition.record["acquisition_id"]


def test_frozen_directory_accepts_an_accession_override(tmp_path):
    out = frozen_directory(tmp_path, name="override", accession="P07751")
    frozen = open_acquisition(out).item("9ZZZ", "P07751")
    assert frozen.accession == "P07751"
    assert frozen.files["uniprot"]["file"] == "uniprot/P07751.json"


def test_fixture_public_signatures_and_defaults_are_stable():
    assert isinstance(BASE, AssemblySpec)
    assert BASE.pdb_id == "9ZZZ"
    assert BASE.accession == "P00918"
    assert BASE.assembly_id == "1"
    assert BASE.chains[0] == Chain("A", "1", "A")
    assert BASE.chains[-1] == Chain("L", "2", "C", residues=("LIG",))
