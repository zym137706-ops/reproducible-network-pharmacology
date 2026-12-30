"""M3.1 preparation-output contracts: receptor, ligand and atom mapping.

The examples are synthetic. They test record shape, status conditions, references and hash
semantics only; they do not define G11 scientific parameters or real preparation behaviour.
"""

from __future__ import annotations

import copy
import json
from collections.abc import Iterator

import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
RECEPTOR = "dock_receptor_preparation"
LIGAND = "dock_ligand_preparation"
MAPPING = "dock_atom_mapping"
H = "a" * 64
PROTOCOL = "PROT-" + "b" * 64
LSTATE = "LSTATE-0123456789ab"
CONF = "CONF-0123456789ab"


def problems(instance, schema: str) -> list[str]:
    validator = Draft202012Validator(load_schema(schema))
    return [error.message for error in validator.iter_errors(instance)]


def fails_at(instance, schema: str, path: tuple) -> bool:
    validator = Draft202012Validator(load_schema(schema))
    return any(tuple(error.absolute_path) == path for error in validator.iter_errors(instance))


def names_field(instance, schema: str, field: str) -> bool:
    """True when some error message anywhere in the error tree names the field.

    Errors under a oneOf are reported by the wrapper, so the field-naming message sits in
    the wrapper's sub-error context rather than at the top level.
    """

    def walk(error) -> Iterator[str]:
        yield error.message
        for sub_error in error.context or ():
            yield from walk(sub_error)

    validator = Draft202012Validator(load_schema(schema))
    return any(
        field in message
        for error in validator.iter_errors(instance)
        for message in walk(error)
    )


def at(record: dict, path: tuple, value):
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


def without(record: dict, path: tuple):
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return out


def changed(record: dict, *edits: tuple) -> dict:
    for path, value in edits:
        if isinstance(path, str):
            path = (path,)
        record = at(record, path, value)
    return record


def blocked(record: dict, *edits: tuple, reasons: list[str]) -> dict:
    return changed(record, *edits, ("status", "blocked"), ("reason_codes", reasons))


def file_ref(path: str, digest: str = H) -> dict:
    return {"path": path, "sha256": digest}


def acquisition_file(file: str, digest: str = H) -> dict:
    return {"file": file, "sha256": digest}


def frozen_control() -> dict:
    return {
        "kind": "frozen_control",
        "pdb_id": "9ZZZ",
        "control_comp_id": "LIG",
        "control_label_asym_id": "L",
        "structure_file_sha256": "c" * 64,
    }


def component(label: str, comp: str, decision: str = "removed") -> dict:
    return {
        "comp_id": comp,
        "label_asym_id": label,
        "auth_asym_id": "C",
        "auth_seq_num": 501,
        "ins_code": "",
        "decision": decision,
        "reason": "synthetic protocol decision",
    }


def receptor_record() -> dict:
    return {
        "schema_version": "1.0",
        "receptor_id": "REC-0123456789ab",
        "assembly_id": "1",
        "protocol_id": PROTOCOL,
        "status": "prepared",
        "source": {
            "acquisition_id": "20261225T000000Z_ab12cd34",
            "acquisition_record_sha256": "b" * 64,
            "structure_file": acquisition_file("9ZZZ/9ZZZ.cif", "c" * 64),
            "model_count": 1,
            "requires_symmetry_expansion": False,
        },
        "retained_protein_chains": [
            {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"}
        ],
        "component_decisions": {
            "water": [component("W1", "HOH")],
            "metal": [],
            "cofactor": [],
            "native_control": [component("L", "LIG", "separated")],
            "other_ligand": [],
        },
        "alternate_conformer_decisions": [
            {
                "label_asym_id": "A",
                "entity_seq_id": 5,
                "auth_seq_num": 25,
                "ins_code": "",
                "residue": "SER",
                "altloc_ids": ["A", "B"],
                "selection": "selected",
                "selected_altloc": "A",
                "basis": "synthetic occupancy rule",
            }
        ],
        "missing_atom_residues": [
            {
                "label_asym_id": "A",
                "entity_seq_id": 7,
                "auth_seq_num": 27,
                "ins_code": "",
                "residue": "LYS",
                "missing_atoms": ["NZ"],
                "decision": "retained",
                "reason": "synthetic protocol permits the observed residue",
            }
        ],
        "nonstandard_residue_decisions": [
            {
                "label_asym_id": "A",
                "entity_seq_id": 8,
                "auth_seq_num": 28,
                "ins_code": "",
                "residue": "MSE",
                "decision": "templated",
                "template": "MET",
                "basis": "synthetic template assignment",
            }
        ],
        "protonation_assignments": [
            {
                "label_asym_id": "A",
                "entity_seq_id": 9,
                "auth_seq_num": 29,
                "ins_code": "",
                "residue": "HIS",
                "template": "HID",
                "basis": "synthetic assignment",
            }
        ],
        "outputs": {
            "receptor_pdbqt": file_ref("receptor/9ZZZ_A.pdbqt"),
            "receptor_pdb": file_ref("receptor/9ZZZ_A.pdb"),
        },
        "reason_codes": [],
    }


def ligand_record() -> dict:
    return {
        "schema_version": "1.0",
        "ligand_source": {"kind": "registered_structure", "structure_id": "STR0001"},
        "ligand_state_id": LSTATE,
        "conformer_id": CONF,
        "protocol_id": PROTOCOL,
        "status": "prepared",
        "source_structure": {
            "smiles": "CCO",
            "inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "net_charge": 0,
            "fragment_count": 1,
            "stereo_status": "none_present",
        },
        "protonation_basis": "synthetic protocol state rule",
        "tautomer_basis": "synthetic protocol tautomer rule",
        "rule_version": "synthetic-rule-1",
        "net_charge": 0,
        "net_charge_change_declared": False,
        "selected_fragment_index": None,
        "stereo_preservation": {
            "prepared_stereo_status": "none_present",
            "status": "preserved",
        },
        "explicit_hydrogen_count": 6,
        "embedding_parameters": {
            "force_field_optimize": False,
            "force_field": None,
        },
        "embedding_seed": 17,
        "rotatable_bond_count": 0,
        "native_control": None,
        "outputs": {
            "ligand_sdf": file_ref("ligands/STR0001.sdf"),
            "ligand_pdbqt": file_ref("ligands/STR0001.pdbqt"),
            "crystal_reference": None,
        },
        "reason_codes": [],
    }


RETAINED_ROLES = ("retained_polar_hydrogen", "retained_nonpolar_hydrogen")
MERGED_ROLES = ("merged_polar_hydrogen", "merged_nonpolar_hydrogen")


def _forward_index(rows: list[dict]) -> list[dict]:
    """The forward SDF to PDBQT index: one entry per mapping row, in row order."""
    return [
        {
            "sdf_atom_index": row["sdf_atom_index"],
            "pdbqt_atom_index": row["pdbqt_atom_index"],
            "role": row["role"],
        }
        for row in rows
    ]


def _reverse_index(rows: list[dict]) -> list[dict]:
    """The reverse PDBQT to SDF index: one entry per PDBQT atom, in PDBQT order."""
    owners: dict[int, dict] = {}
    merged: dict[int, list[int]] = {}
    for row in rows:
        if row["role"] in RETAINED_ROLES or row["role"] == "heavy":
            owners.setdefault(row["pdbqt_atom_index"], row)
        else:
            merged.setdefault(row["pdbqt_atom_index"], []).append(row["sdf_atom_index"])
    return [
        {
            "pdbqt_atom_index": index,
            "sdf_atom_index": owners[index]["sdf_atom_index"],
            "role": owners[index]["role"],
            "merged_hydrogen_sdf_indices": sorted(merged.get(index, [])),
        }
        for index in sorted(owners)
    ]


def _derived_atom_counts(rows: list[dict]) -> dict:
    """The atom counts derived from mapping rows under the M3.3.3 role contract."""
    heavy = sum(row["role"] == "heavy" for row in rows)
    retained_polar = sum(row["role"] == RETAINED_ROLES[0] for row in rows)
    retained_nonpolar = sum(row["role"] == RETAINED_ROLES[1] for row in rows)
    merged = sum(row["role"] in MERGED_ROLES for row in rows)
    return {
        "source_heavy_atoms": heavy,
        "sdf_atoms": len(rows),
        "sdf_heavy_atoms": heavy,
        "pdbqt_atoms": heavy + retained_polar + retained_nonpolar,
        "pdbqt_heavy_atoms": heavy,
        "pdbqt_polar_hydrogens": retained_polar,
        "pdbqt_nonpolar_hydrogens": retained_nonpolar,
        "merged_hydrogens": merged,
    }


def atom_mapping_record() -> dict:
    """Registered ethanol-like case: the registered state SMILES 'CCO' writes no explicit
    hydrogen, so all six SDF hydrogens are added_hydrogen rows. Source ids are the state-graph
    indices 'idx:<n>'. The OH hydrogen is retained with AD4 type HD; the five aliphatic
    hydrogens are merged into their owners."""
    rows = [
        {
            "source_atom_index": 0,
            "source_atom_id": "idx:0",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 0,
            "pdbqt_atom_index": 0,
            "element": "C",
            "role": "heavy",
            "mapping_origin": "source_heavy_atom",
            "owner_sdf_atom_index": None,
            "ad4_atom_type": "C",
        },
        {
            "source_atom_index": 1,
            "source_atom_id": "idx:1",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 1,
            "pdbqt_atom_index": 1,
            "element": "C",
            "role": "heavy",
            "mapping_origin": "source_heavy_atom",
            "owner_sdf_atom_index": None,
            "ad4_atom_type": "C",
        },
        {
            "source_atom_index": 2,
            "source_atom_id": "idx:2",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 2,
            "pdbqt_atom_index": 2,
            "element": "O",
            "role": "heavy",
            "mapping_origin": "source_heavy_atom",
            "owner_sdf_atom_index": None,
            "ad4_atom_type": "OA",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 3,
            "pdbqt_atom_index": 3,
            "element": "H",
            "role": "retained_polar_hydrogen",
            "mapping_origin": "added_hydrogen",
            "owner_sdf_atom_index": 2,
            "ad4_atom_type": "HD",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 4,
            "pdbqt_atom_index": 0,
            "element": "H",
            "role": "merged_nonpolar_hydrogen",
            "mapping_origin": "added_hydrogen",
            "owner_sdf_atom_index": 0,
            "ad4_atom_type": "H",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 5,
            "pdbqt_atom_index": 0,
            "element": "H",
            "role": "merged_nonpolar_hydrogen",
            "mapping_origin": "added_hydrogen",
            "owner_sdf_atom_index": 0,
            "ad4_atom_type": "H",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 6,
            "pdbqt_atom_index": 0,
            "element": "H",
            "role": "merged_nonpolar_hydrogen",
            "mapping_origin": "added_hydrogen",
            "owner_sdf_atom_index": 0,
            "ad4_atom_type": "H",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 7,
            "pdbqt_atom_index": 1,
            "element": "H",
            "role": "merged_nonpolar_hydrogen",
            "mapping_origin": "added_hydrogen",
            "owner_sdf_atom_index": 1,
            "ad4_atom_type": "H",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 8,
            "pdbqt_atom_index": 1,
            "element": "H",
            "role": "merged_nonpolar_hydrogen",
            "mapping_origin": "added_hydrogen",
            "owner_sdf_atom_index": 1,
            "ad4_atom_type": "H",
        },
    ]
    return {
        "schema_version": "1.0",
        "ligand_source": {"kind": "registered_structure", "structure_id": "STR0001"},
        "ligand_state_id": LSTATE,
        "conformer_id": CONF,
        "protocol_id": PROTOCOL,
        "status": "prepared",
        "files": {
            "ligand_sdf": file_ref("ligands/STR0001.sdf"),
            "ligand_pdbqt": file_ref("ligands/STR0001.pdbqt"),
        },
        "atom_counts": _derived_atom_counts(rows),
        "pdbqt_remarks": {
            "smiles_present": True,
            "smiles_idx_present": True,
            "index_map_present": True,
            "h_parent_present": True,
            "smiles": "CCO",
            "smiles_idx": [[1, 1], [2, 2], [3, 3]],
            "index_map": [[1, 1], [2, 2], [3, 3], [4, 4]],
            "h_parent": [[3, 4]],
        },
        "mappings": rows,
        "sdf_to_pdbqt": _forward_index(rows),
        "pdbqt_to_sdf": _reverse_index(rows),
        "reconstruction": {
            "heavy_atom_graph_match": True,
            "bond_orders_match": True,
            "aromaticity_match": True,
            "formal_charges_match": True,
            "partial_charges_valid": True,
            "stereo_match": True,
            "atom_counts_match": True,
            "max_coordinate_deviation_angstrom": 0.02,
            "declared_coordinate_tolerance_angstrom": 0.1,
        },
        "reason_codes": [],
    }


def native_control() -> dict:
    return {
        "heavy_atom_count": 3,
        "hydrogen_atom_count": 6,
        "component_net_charge": 0,
        "reference_stereo_status": "none_present",
        "start_conformer_rmsd_angstrom": 0.125,
    }


def control_ligand_record() -> dict:
    record = copy.deepcopy(ligand_record())
    record["ligand_source"] = frozen_control()
    record["source_structure"] = None
    record["native_control"] = native_control()
    record["outputs"] = {
        "ligand_sdf": file_ref("ligands/9ZZZ_LIG.sdf"),
        "ligand_pdbqt": file_ref("ligands/9ZZZ_LIG.pdbqt"),
        "crystal_reference": file_ref("ligands/9ZZZ_LIG_crystal.sdf"),
    }
    return record


def control_atom_mapping_record() -> dict:
    """Frozen control: the source graph is the mmCIF _chem_comp_atom table of the control
    component, so source ids are atom_ids and source indices are row positions. The component
    table lists the hydrogens explicitly: H1 is a unique source hydrogen, while the symmetric
    H2-H4 and H5-H6 classes cannot be told apart and associate by owner and class only."""
    record = copy.deepcopy(atom_mapping_record())
    record["ligand_source"] = frozen_control()
    record["files"] = {
        "ligand_sdf": file_ref("ligands/9ZZZ_LIG.sdf"),
        "ligand_pdbqt": file_ref("ligands/9ZZZ_LIG.pdbqt"),
    }
    heavy_ids = ("C1", "C2", "O1")
    for row, atom_id in zip(record["mappings"][:3], heavy_ids, strict=True):
        row["source_atom_id"] = atom_id
    polar = record["mappings"][3]
    polar.update(
        {
            "source_atom_index": 3,
            "source_atom_id": "H1",
            "mapping_origin": "source_hydrogen",
        }
    )
    for row in record["mappings"][4:7]:
        row.update(
            {
                "source_atom_index": None,
                "source_atom_id": None,
                "equivalent_source_atom_ids": ["H2", "H3", "H4"],
                "mapping_origin": "equivalent_hydrogen",
            }
        )
    for row in record["mappings"][7:]:
        row.update(
            {
                "source_atom_index": None,
                "source_atom_id": None,
                "equivalent_source_atom_ids": ["H5", "H6"],
                "mapping_origin": "equivalent_hydrogen",
            }
        )
    return record


MAKERS = {RECEPTOR: receptor_record, LIGAND: ligand_record, MAPPING: atom_mapping_record}


SHARED_PATTERNS = [
    (RECEPTOR, "receptor_id", "receptor_record"),
    (RECEPTOR, "protocol_id", "dock_task"),
    (LIGAND, "ligand_state_id", "dock_task"),
    (LIGAND, "conformer_id", "dock_task"),
    (LIGAND, "protocol_id", "dock_task"),
    (MAPPING, "ligand_state_id", "dock_task"),
    (MAPPING, "conformer_id", "dock_task"),
    (MAPPING, "protocol_id", "dock_task"),
]


@pytest.mark.parametrize("name,maker", [(n, MAKERS[n]) for n in MAKERS])
def test_each_schema_is_a_closed_draft_2020_12_object_with_repository_metadata(name, maker):
    schema = load_schema(name)
    Draft202012Validator.check_schema(schema)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"] == f"{BASE_ID}{name}.schema.json"
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert schema["title"] and schema["description"]
    assert problems(maker(), name) == []


@pytest.mark.parametrize("name,field,shared_with", SHARED_PATTERNS)
def test_shared_ids_use_the_same_pattern_as_the_owning_contract(name, field, shared_with):
    assert (
        load_schema(name)["properties"][field]["pattern"]
        == load_schema(shared_with)["properties"][field]["pattern"]
    )


def test_ligand_ids_and_output_roles_match_task_rows():
    task = load_schema("dock_task")
    assert task["properties"]["ligand_state_id"]["pattern"] == r"^LSTATE-[0-9a-f]{12}$"
    assert task["properties"]["conformer_id"]["pattern"] == r"^CONF-[0-9a-f]{12}$"
    task_files = set(task["properties"]["input_files"]["properties"])
    assert set(load_schema(RECEPTOR)["properties"]["outputs"]["properties"]) <= task_files
    ligand_outputs = set(load_schema(LIGAND)["properties"]["outputs"]["properties"])
    assert ligand_outputs - {"crystal_reference"} <= task_files
    assert "crystal_reference" not in task_files


def test_ligand_embedding_vocabulary_and_seed_range_match_the_protocol_contract():
    protocol = load_schema("docking_protocol")
    ligand = load_schema(LIGAND)
    assert ligand["$defs"]["force_field"]["enum"] == protocol["$defs"]["force_field"]["enum"]
    protocol_seed = protocol["$defs"]["seed"]
    ligand_seed = ligand["properties"]["embedding_seed"]
    assert (ligand_seed["minimum"], ligand_seed["maximum"]) == (
        protocol_seed["minimum"],
        protocol_seed["maximum"],
    )


@pytest.mark.parametrize("name,maker", [(n, MAKERS[n]) for n in MAKERS])
def test_future_checks_are_not_described_as_already_implemented(name, maker):
    description = load_schema(name)["description"].lower()
    assert "checked by code" not in description
    assert "code verifies" not in description
    if name == MAPPING:
        # The mapping description instead enumerates exactly the checks check_links already
        # implements and defers reconstruction from the recorded files to a later slice.
        assert "check_links verifies" in description
        assert "later slice" in description
    else:
        assert "future runtime checks" in description


@pytest.mark.parametrize("name,maker", [(n, MAKERS[n]) for n in MAKERS])
def test_every_concrete_object_is_closed_and_has_no_optional_keys(name, maker):
    fragments = {"if", "then", "else", "contains", "not"}

    def walk(node, where, fragment=False):
        if isinstance(node, dict):
            if node.get("type") == "object" and not fragment:
                assert node.get("additionalProperties") is False, where
                assert node.get("required") == list(node["properties"]), where
            for key, value in node.items():
                walk(value, f"{where}/{key}", fragment or key in fragments)
        elif isinstance(node, list):
            for index, value in enumerate(node):
                walk(value, f"{where}/{index}", fragment)

    walk(load_schema(name), "")


@pytest.mark.parametrize("name,maker", [(n, MAKERS[n]) for n in MAKERS])
def test_every_top_level_key_is_required_and_unknown_keys_are_refused(name, maker):
    record = maker()
    for key in record:
        assert problems(without(record, (key,)), name), key
    assert problems(at(record, ("extra",), 1), name)


OBJECT_PATHS = [
    (RECEPTOR, ("source",)),
    (RECEPTOR, ("source", "structure_file")),
    (RECEPTOR, ("retained_protein_chains", 0)),
    (RECEPTOR, ("component_decisions",)),
    (RECEPTOR, ("component_decisions", "water", 0)),
    (RECEPTOR, ("component_decisions", "native_control", 0)),
    (RECEPTOR, ("alternate_conformer_decisions", 0)),
    (RECEPTOR, ("missing_atom_residues", 0)),
    (RECEPTOR, ("nonstandard_residue_decisions", 0)),
    (RECEPTOR, ("protonation_assignments", 0)),
    (RECEPTOR, ("outputs",)),
    (RECEPTOR, ("outputs", "receptor_pdbqt")),
    (LIGAND, ("ligand_source",)),
    (LIGAND, ("source_structure",)),
    (LIGAND, ("stereo_preservation",)),
    (LIGAND, ("embedding_parameters",)),
    (LIGAND, ("outputs",)),
    (LIGAND, ("outputs", "ligand_sdf")),
    (MAPPING, ("ligand_source",)),
    (MAPPING, ("files",)),
    (MAPPING, ("files", "ligand_sdf")),
    (MAPPING, ("atom_counts",)),
    (MAPPING, ("pdbqt_remarks",)),
    (MAPPING, ("mappings", 0)),
    (MAPPING, ("sdf_to_pdbqt", 0)),
    (MAPPING, ("pdbqt_to_sdf", 0)),
    (MAPPING, ("reconstruction",)),
]


@pytest.mark.parametrize("name,path", OBJECT_PATHS, ids=lambda v: str(v))
def test_every_nested_key_is_required_and_every_nested_object_is_closed(name, path):
    record = MAKERS[name]()
    node = record
    for key in path:
        node = node[key]
    for key in node:
        assert problems(without(record, path + (key,)), name), path + (key,)
    assert problems(at(record, path + ("extra",), 1), name)


@pytest.mark.parametrize(
    "name,path,values",
    [
        (
            RECEPTOR,
            ("receptor_id",),
            ["", "PAIR-0123456789ab", "REC-0123456789AB", "REC-123", "REC-0123456789abc"],
        ),
        (
            LIGAND,
            ("ligand_state_id",),
            ["", "CONF-0123456789ab", "LSTATE-0123456789AB", "LSTATE-123", "LSTATE-0123456789abc"],
        ),
        (
            MAPPING,
            ("conformer_id",),
            ["", "LSTATE-0123456789ab", "CONF-0123456789AB", "CONF-123", "CONF-0123456789abc"],
        ),
        (
            LIGAND,
            ("protocol_id",),
            ["", "PROT-" + "A" * 64, "PROT-" + "a" * 63, "PROT-" + "a" * 65],
        ),
        (MAPPING, ("protocol_id",), ["", "PROT-123", "PROT-" + "b" * 65]),
        (RECEPTOR, ("assembly_id",), ["", " 1", "1 ", "a\tb"]),
        (RECEPTOR, ("source", "acquisition_id"), ["", "-run", "a/b", "a" * 66]),
    ],
    ids=lambda value: str(value),
)
def test_identifiers_follow_the_shared_contracts(name, path, values):
    record = MAKERS[name]()
    for value in values:
        assert problems(at(record, path, value), name), value


@pytest.mark.parametrize("name", [RECEPTOR, LIGAND, MAPPING])
def test_identifier_fields_reject_non_strings(name):
    path = {
        RECEPTOR: ("receptor_id",),
        LIGAND: ("ligand_state_id",),
        MAPPING: ("conformer_id",),
    }[name]
    for value in (5, None, True):
        assert problems(at(MAKERS[name](), path, value), name)


SHA_PATHS = [
    (RECEPTOR, ("source", "acquisition_record_sha256")),
    (RECEPTOR, ("source", "structure_file", "sha256")),
    (RECEPTOR, ("outputs", "receptor_pdbqt", "sha256")),
    (RECEPTOR, ("outputs", "receptor_pdb", "sha256")),
    (LIGAND, ("outputs", "ligand_sdf", "sha256")),
    (LIGAND, ("outputs", "ligand_pdbqt", "sha256")),
    (MAPPING, ("files", "ligand_sdf", "sha256")),
    (MAPPING, ("files", "ligand_pdbqt", "sha256")),
]


@pytest.mark.parametrize("name,path", SHA_PATHS, ids=lambda v: str(v))
@pytest.mark.parametrize("value", ["", "a" * 63, "a" * 65, "A" * 64, "g" * 64, 5], ids=repr)
def test_sha256_fields_accept_only_64_lower_hex_digits(name, path, value):
    assert problems(at(MAKERS[name](), path, value), name)


PATH_FIELDS = [
    (RECEPTOR, ("source", "structure_file", "file")),
    (RECEPTOR, ("outputs", "receptor_pdbqt", "path")),
    (RECEPTOR, ("outputs", "receptor_pdb", "path")),
    (LIGAND, ("outputs", "ligand_sdf", "path")),
    (LIGAND, ("outputs", "ligand_pdbqt", "path")),
    (MAPPING, ("files", "ligand_sdf", "path")),
    (MAPPING, ("files", "ligand_pdbqt", "path")),
]


@pytest.mark.parametrize("name,path", PATH_FIELDS, ids=lambda v: str(v))
@pytest.mark.parametrize("value", ["", "/abs", "C:\\x", "a//b", "../x", "a/../b", "./x", "a\\b"])
def test_file_paths_are_relative_posix_paths(name, path, value):
    assert problems(at(MAKERS[name](), path, value), name)


RECEPTOR_BLOCKED = [
    pytest.param(
        blocked(
            receptor_record(),
            (("alternate_conformer_decisions", 0, "selection"), "unresolved"),
            (("alternate_conformer_decisions", 0, "selected_altloc"), None),
            reasons=["unresolved_alternate_conformer"],
        ),
        id="altloc",
    ),
    pytest.param(
        blocked(receptor_record(), (("source", "model_count"), 2), reasons=["multiple_models"]),
        id="models",
    ),
    pytest.param(
        blocked(
            receptor_record(),
            (("source", "requires_symmetry_expansion"), True),
            reasons=["symmetry_expansion_required"],
        ),
        id="symmetry",
    ),
    pytest.param(
        blocked(
            receptor_record(),
            (("component_decisions", "water", 0, "decision"), "blocked"),
            reasons=["component_decision_blocked"],
        ),
        id="component",
    ),
    pytest.param(
        blocked(
            receptor_record(),
            (("missing_atom_residues", 0, "decision"), "blocked"),
            reasons=["missing_atom_residue_blocked"],
        ),
        id="missing-atom",
    ),
    pytest.param(
        blocked(
            receptor_record(),
            (("nonstandard_residue_decisions", 0, "decision"), "blocked"),
            (("nonstandard_residue_decisions", 0, "template"), None),
            reasons=["nonstandard_residue_blocked"],
        ),
        id="nonstandard",
    ),
    pytest.param(
        blocked(
            receptor_record(),
            ("retained_protein_chains", []),
            reasons=["no_retained_protein_chain"],
        ),
        id="no-chain",
    ),
    pytest.param(
        blocked(
            receptor_record(),
            (
                ("outputs",),
                {"receptor_pdbqt": file_ref("receptor/partial.pdbqt"), "receptor_pdb": None},
            ),
            reasons=["preparation_failed"],
        ),
        id="diagnostic-output",
    ),
]


@pytest.mark.parametrize("record", RECEPTOR_BLOCKED)
def test_good_blocked_receptor_records_pass(record):
    assert problems(record, RECEPTOR) == []


RECEPTOR_BAD_CELLS = [
    (("status",), "failed"),
    (("outputs", "receptor_pdb"), None),
    (("retained_protein_chains",), []),
    (("source", "model_count"), 0),
    (("source", "model_count"), 2),
    (("source", "model_count"), "1"),
    (("source", "requires_symmetry_expansion"), "false"),
    (("source", "requires_symmetry_expansion"), True),
    (("component_decisions", "native_control", 0, "decision"), "kept"),
    (("component_decisions", "water", 0, "decision"), "separated"),
    (("alternate_conformer_decisions", 0, "selected_altloc"), None),
    (("alternate_conformer_decisions", 0, "altloc_ids"), ["A"]),
    (("alternate_conformer_decisions", 0, "altloc_ids"), ["A", "A"]),
    (("missing_atom_residues", 0, "missing_atoms"), []),
    (("missing_atom_residues", 0, "missing_atoms"), ["NZ", "NZ"]),
    (("nonstandard_residue_decisions", 0, "template"), None),
    (("protonation_assignments", 0, "basis"), ""),
]


@pytest.mark.parametrize("path,value", RECEPTOR_BAD_CELLS, ids=lambda value: str(value))
def test_bad_receptor_cells_are_refused(path, value):
    assert problems(at(receptor_record(), path, value), RECEPTOR)


RECEPTOR_BAD_RECORDS = [
    pytest.param(at(receptor_record(), ("status",), "blocked"), id="blocked-no-reason"),
    pytest.param(
        at(receptor_record(), ("reason_codes",), ["preparation_failed"]),
        id="prepared-with-reason",
    ),
    pytest.param(
        blocked(
            receptor_record(),
            (("source", "model_count"), 2),
            reasons=["preparation_failed"],
        ),
        id="model-wrong-code",
    ),
    pytest.param(
        blocked(
            receptor_record(),
            (("component_decisions", "water", 0, "decision"), "blocked"),
            reasons=["preparation_failed"],
        ),
        id="component-wrong-code",
    ),
    pytest.param(
        changed(
            receptor_record(),
            (("alternate_conformer_decisions", 0, "selection"), "unresolved"),
            (("alternate_conformer_decisions", 0, "selected_altloc"), None),
        ),
        id="prepared-unresolved-altloc",
    ),
    pytest.param(
        blocked(
            receptor_record(),
            (("nonstandard_residue_decisions", 0, "decision"), "blocked"),
            reasons=["nonstandard_residue_blocked"],
        ),
        id="blocked-with-template",
    ),
    pytest.param(
        blocked(receptor_record(), reasons=["preparation_failed", "preparation_failed"]),
        id="reason-duplicate",
    ),
    pytest.param(
        blocked(receptor_record(), reasons=["other_reason"]),
        id="reason-unknown",
    ),
    pytest.param(
        at(
            receptor_record(),
            ("component_decisions", "water"),
            [component("W1", "HOH")] * 2,
        ),
        id="duplicate-component",
    ),
]


@pytest.mark.parametrize("record", RECEPTOR_BAD_RECORDS)
def test_bad_receptor_records_are_refused(record):
    assert problems(record, RECEPTOR)


LIGAND_BLOCKED = [
    pytest.param(
        blocked(
            ligand_record(),
            (("source_structure", "fragment_count"), 2),
            reasons=["fragment_not_selected"],
        ),
        id="fragment",
    ),
    pytest.param(
        blocked(
            ligand_record(),
            (("stereo_preservation", "prepared_stereo_status"), "defined"),
            (("stereo_preservation", "status"), "changed"),
            reasons=["stereo_mismatch"],
        ),
        id="stereo",
    ),
    pytest.param(
        blocked(
            ligand_record(),
            (("net_charge",), None),
            (("stereo_preservation", "prepared_stereo_status"), "not_assessed"),
            (("stereo_preservation", "status"), "not_assessed"),
            (("explicit_hydrogen_count",), None),
            (("embedding_parameters",), None),
            (("embedding_seed",), None),
            (("rotatable_bond_count",), None),
            (
                ("outputs",),
                {
                    "ligand_sdf": None,
                    "ligand_pdbqt": None,
                    "crystal_reference": None,
                },
            ),
            reasons=["embedding_failed"],
        ),
        id="before-embedding",
    ),
    pytest.param(
        blocked(
            control_ligand_record(),
            (("net_charge",), None),
            (("stereo_preservation", "prepared_stereo_status"), "not_assessed"),
            (("stereo_preservation", "status"), "not_assessed"),
            (("explicit_hydrogen_count",), None),
            (("embedding_parameters",), None),
            (("embedding_seed",), None),
            (("rotatable_bond_count",), None),
            (
                ("native_control",),
                {
                    "heavy_atom_count": 3,
                    "hydrogen_atom_count": 6,
                    "component_net_charge": 0,
                    "reference_stereo_status": "not_assessed",
                    "start_conformer_rmsd_angstrom": None,
                },
            ),
            (
                ("outputs",),
                {
                    "ligand_sdf": None,
                    "ligand_pdbqt": None,
                    "crystal_reference": None,
                },
            ),
            reasons=["embedding_failed"],
        ),
        id="control-before-embedding",
    ),
    pytest.param(
        blocked(
            control_ligand_record(),
            (("net_charge",), None),
            (("stereo_preservation", "prepared_stereo_status"), "not_assessed"),
            (("stereo_preservation", "status"), "not_assessed"),
            (("explicit_hydrogen_count",), None),
            (("embedding_parameters",), None),
            (("embedding_seed",), None),
            (("rotatable_bond_count",), None),
            (
                ("native_control",),
                {
                    "heavy_atom_count": None,
                    "hydrogen_atom_count": None,
                    "component_net_charge": None,
                    "reference_stereo_status": "not_assessed",
                    "start_conformer_rmsd_angstrom": None,
                },
            ),
            (
                ("outputs",),
                {
                    "ligand_sdf": None,
                    "ligand_pdbqt": None,
                    "crystal_reference": None,
                },
            ),
            reasons=["control_bonds_incomplete"],
        ),
        id="control-atom-table-missing",
    ),
    pytest.param(
        blocked(
            control_ligand_record(),
            (("net_charge",), None),
            (("net_charge_change_declared",), True),
            reasons=["control_bonds_incomplete"],
        ),
        id="control-bonds-incomplete",
    ),
    pytest.param(
        blocked(
            ligand_record(),
            (("net_charge",), None),
            (("net_charge_change_declared",), True),
            (("stereo_preservation", "prepared_stereo_status"), "not_assessed"),
            (("stereo_preservation", "status"), "not_assessed"),
            reasons=["stereo_unspecified"],
        ),
        id="declared-charge-blocked-no-charge-stereo-unspecified",
    ),
]


@pytest.mark.parametrize("record", LIGAND_BLOCKED)
def test_good_blocked_ligand_records_pass(record):
    assert problems(record, LIGAND) == []


def test_multifragment_declared_charge_and_optimization_are_representable():
    record = changed(
        ligand_record(),
        (("source_structure", "fragment_count"), 2),
        (("selected_fragment_index",), 1),
        (("net_charge",), 1),
        (("net_charge_change_declared",), True),
        (("embedding_parameters", "force_field_optimize"), True),
        (("embedding_parameters", "force_field"), "uff"),
    )
    assert problems(record, LIGAND) == []


@pytest.mark.parametrize("force_field", ["mmff94", "mmff94s", "uff"])
def test_force_field_optimization_uses_the_protocol_vocabulary(force_field):
    record = changed(
        ligand_record(),
        (("embedding_parameters", "force_field_optimize"), True),
        (("embedding_parameters", "force_field"), force_field),
    )
    assert problems(record, LIGAND) == []


LIGAND_BAD_CELLS = [
    (("status",), "ready"),
    (("net_charge",), None),
    (("explicit_hydrogen_count",), None),
    (("explicit_hydrogen_count",), -1),
    (("embedding_parameters",), None),
    (("embedding_parameters",), {}),
    (("embedding_parameters", "force_field_optimize"), True),
    (("embedding_parameters", "force_field"), "uff"),
    (("embedding_parameters", "force_field"), "other"),
    (("embedding_seed",), None),
    (("embedding_seed",), "17"),
    (("embedding_seed",), -1),
    (("embedding_seed",), 2147483648),
    (("rotatable_bond_count",), None),
    (("rotatable_bond_count",), -1),
    (("outputs", "ligand_sdf"), None),
    (("selected_fragment_index",), 0),
    (("source_structure", "fragment_count"), 0),
    (("source_structure", "fragment_count"), 2),
    (("source_structure", "smiles"), ""),
    (("source_structure", "smiles"), "C C"),
    (("source_structure", "inchikey"), "short"),
    (("source_structure", "net_charge"), "0"),
    (("source_structure", "stereo_status"), "unknown"),
    (("stereo_preservation", "status"), "not_assessed"),
    (("protonation_basis",), ""),
    (("tautomer_basis",), "line one\nline two"),
    (("rule_version",), ""),
]


@pytest.mark.parametrize("path,value", LIGAND_BAD_CELLS, ids=lambda value: str(value))
def test_bad_ligand_cells_are_refused(path, value):
    assert problems(at(ligand_record(), path, value), LIGAND)


LIGAND_BAD_RECORDS = [
    pytest.param(at(ligand_record(), ("status",), "blocked"), id="blocked-no-reason"),
    pytest.param(
        at(ligand_record(), ("reason_codes",), ["preparation_failed"]),
        id="prepared-with-reason",
    ),
    pytest.param(
        changed(ligand_record(), ("net_charge", None), ("net_charge_change_declared", True)),
        id="prepared-declared-change-without-charge",
    ),
    pytest.param(
        blocked(
            ligand_record(),
            (("source_structure", "fragment_count"), 2),
            reasons=["preparation_failed"],
        ),
        id="multifragment-wrong-code",
    ),
    pytest.param(
        changed(
            ligand_record(),
            (("stereo_preservation", "prepared_stereo_status"), "defined"),
            (("stereo_preservation", "status"), "changed"),
        ),
        id="prepared-stereo-changed",
    ),
    pytest.param(
        blocked(ligand_record(), reasons=["stereo_mismatch"]),
        id="stereo-code-with-preserved",
    ),
    pytest.param(
        blocked(ligand_record(), reasons=["preparation_failed", "preparation_failed"]),
        id="reason-duplicate",
    ),
    pytest.param(blocked(ligand_record(), reasons=["other"]), id="reason-unknown"),
]


@pytest.mark.parametrize("record", LIGAND_BAD_RECORDS)
def test_bad_ligand_records_are_refused(record):
    assert problems(record, LIGAND)


def test_native_control_and_crystal_reference_keys_are_required_and_closed():
    record = control_ligand_record()
    for key in record["native_control"]:
        assert fails_at(without(record, ("native_control", key)), LIGAND, ("native_control",))
    assert fails_at(at(record, ("native_control", "extra"), 1), LIGAND, ("native_control",))
    assert fails_at(without(record, ("outputs", "crystal_reference")), LIGAND, ("outputs",))
    assert fails_at(
        at(record, ("outputs", "crystal_reference", "extra"), 1),
        LIGAND,
        ("outputs", "crystal_reference"),
    )


CONTROL_NATIVE_CONTROL_BAD_CELLS = [
    ("heavy_atom_count", 0),
    ("heavy_atom_count", -1),
    ("heavy_atom_count", 1.5),
    ("heavy_atom_count", "3"),
    ("hydrogen_atom_count", -1),
    ("hydrogen_atom_count", 2.5),
    ("reference_stereo_status", "unknown"),
    ("reference_stereo_status", None),
    ("start_conformer_rmsd_angstrom", 0),
    ("start_conformer_rmsd_angstrom", -0.1),
    ("start_conformer_rmsd_angstrom", True),
    ("start_conformer_rmsd_angstrom", False),
    ("start_conformer_rmsd_angstrom", "0.5"),
]


@pytest.mark.parametrize(
    "field,value", CONTROL_NATIVE_CONTROL_BAD_CELLS, ids=lambda value: str(value)
)
def test_bad_native_control_cells_are_refused(field, value):
    record = at(control_ligand_record(), ("native_control", field), value)
    assert fails_at(record, LIGAND, ("native_control",))


def test_native_control_minimum_counts_are_accepted():
    record = changed(
        control_ligand_record(),
        (("native_control", "heavy_atom_count"), 1),
        (("native_control", "hydrogen_atom_count"), 0),
    )
    assert problems(record, LIGAND) == []


def test_component_net_charge_integer_is_accepted():
    record = at(control_ligand_record(), ("native_control", "component_net_charge"), -2)
    assert problems(record, LIGAND) == []


def test_component_net_charge_null_is_accepted_together_with_null_counts():
    record = blocked(
        control_ligand_record(),
        (("native_control", "heavy_atom_count"), None),
        (("native_control", "hydrogen_atom_count"), None),
        (("native_control", "component_net_charge"), None),
        (("native_control", "reference_stereo_status"), "not_assessed"),
        (("native_control", "start_conformer_rmsd_angstrom"), None),
        (("net_charge",), None),
        (("stereo_preservation", "prepared_stereo_status"), "not_assessed"),
        (("stereo_preservation", "status"), "not_assessed"),
        (("explicit_hydrogen_count",), None),
        (("embedding_parameters",), None),
        (("embedding_seed",), None),
        (("rotatable_bond_count",), None),
        (
            ("outputs",),
            {"ligand_sdf": None, "ligand_pdbqt": None, "crystal_reference": None},
        ),
        reasons=["control_bonds_incomplete"],
    )
    assert problems(record, LIGAND) == []


def test_component_net_charge_missing_key_is_refused():
    record = without(control_ligand_record(), ("native_control", "component_net_charge"))
    assert fails_at(record, LIGAND, ("native_control",))


@pytest.mark.parametrize("value", ["0", 1.5, True, False], ids=repr)
def test_component_net_charge_wrong_type_is_refused(value):
    record = at(control_ligand_record(), ("native_control", "component_net_charge"), value)
    assert fails_at(record, LIGAND, ("native_control", "component_net_charge"))


def test_component_net_charge_null_alone_is_refused():
    record = blocked(
        control_ligand_record(),
        (("native_control", "component_net_charge"), None),
        reasons=["control_bonds_incomplete"],
    )
    assert fails_at(record, LIGAND, ("native_control", "component_net_charge"))


def test_component_net_charge_integer_with_null_counts_is_refused():
    record = changed(
        control_ligand_record(),
        (("native_control", "heavy_atom_count"), None),
        (("native_control", "hydrogen_atom_count"), None),
    )
    assert fails_at(record, LIGAND, ("native_control", "component_net_charge"))


def test_assessed_stereo_status_with_null_component_net_charge_is_refused():
    record = blocked(
        control_ligand_record(),
        (("native_control", "component_net_charge"), None),
        reasons=["preparation_failed"],
    )
    assert fails_at(record, LIGAND, ("native_control", "component_net_charge"))


def test_prepared_control_with_null_component_net_charge_is_refused():
    record = at(control_ligand_record(), ("native_control", "component_net_charge"), None)
    assert fails_at(record, LIGAND, ("native_control", "component_net_charge"))


def test_blocked_record_may_carry_the_planned_seed_and_parameters():
    record = blocked(
        ligand_record(),
        (("net_charge",), None),
        (("stereo_preservation", "prepared_stereo_status"), "not_assessed"),
        (("stereo_preservation", "status"), "not_assessed"),
        (("explicit_hydrogen_count",), None),
        (("rotatable_bond_count",), None),
        (
            ("outputs",),
            {"ligand_sdf": None, "ligand_pdbqt": None, "crystal_reference": None},
        ),
        reasons=["preparation_failed"],
    )
    assert record["embedding_seed"] is not None
    assert record["embedding_parameters"] is not None
    assert problems(record, LIGAND) == []


def test_blocked_record_with_null_seed_and_null_parameters_is_accepted():
    record = blocked(
        ligand_record(),
        (("net_charge",), None),
        (("stereo_preservation", "prepared_stereo_status"), "not_assessed"),
        (("stereo_preservation", "status"), "not_assessed"),
        (("explicit_hydrogen_count",), None),
        (("embedding_parameters",), None),
        (("embedding_seed",), None),
        (("rotatable_bond_count",), None),
        (
            ("outputs",),
            {"ligand_sdf": None, "ligand_pdbqt": None, "crystal_reference": None},
        ),
        reasons=["embedding_failed"],
    )
    assert record["embedding_seed"] is None
    assert record["embedding_parameters"] is None
    assert problems(record, LIGAND) == []


CROSS_FIELD_BAD_RECORDS = [
    pytest.param(
        at(ligand_record(), ("native_control",), native_control()),
        ("native_control",),
        id="a-registered-native-control",
    ),
    pytest.param(
        at(
            ligand_record(),
            ("outputs", "crystal_reference"),
            file_ref("ligands/STR0001_crystal.sdf"),
        ),
        ("outputs", "crystal_reference"),
        id="a-registered-crystal-reference",
    ),
    pytest.param(
        at(control_ligand_record(), ("native_control",), None),
        ("native_control",),
        id="b-control-native-control-null",
    ),
    pytest.param(
        at(control_ligand_record(), ("outputs", "crystal_reference"), None),
        ("outputs", "crystal_reference"),
        id="c-prepared-control-crystal-reference-null",
    ),
    pytest.param(
        at(
            control_ligand_record(),
            ("outputs", "crystal_reference"),
            "ligands/9ZZZ_LIG_crystal.sdf",
        ),
        ("outputs", "crystal_reference"),
        id="c-prepared-control-crystal-reference-not-file-ref",
    ),
    pytest.param(
        at(
            control_ligand_record(),
            ("native_control", "reference_stereo_status"),
            "not_assessed",
        ),
        ("native_control", "reference_stereo_status"),
        id="c-prepared-control-stereo-not-assessed",
    ),
    pytest.param(
        at(
            control_ligand_record(),
            ("native_control", "start_conformer_rmsd_angstrom"),
            None,
        ),
        ("native_control", "start_conformer_rmsd_angstrom"),
        id="c-prepared-control-rmsd-null",
    ),
    pytest.param(
        blocked(
            control_ligand_record(),
            (("embedding_seed",), None),
            (("stereo_preservation", "prepared_stereo_status"), "not_assessed"),
            (("stereo_preservation", "status"), "not_assessed"),
            reasons=["preparation_failed"],
        ),
        ("embedding_seed",),
        id="d-rmsd-without-seed",
    ),
    pytest.param(
        blocked(ligand_record(), reasons=["control_bonds_incomplete"]),
        ("ligand_source", "kind"),
        id="e-registered-control-bonds-incomplete",
    ),
    pytest.param(
        blocked(ligand_record(), reasons=["stereo_unspecified"]),
        ("stereo_preservation", "status"),
        id="f-stereo-unspecified-not-assessed",
    ),
    pytest.param(
        changed(
            control_ligand_record(),
            (
                ("native_control",),
                {
                    "heavy_atom_count": None,
                    "hydrogen_atom_count": None,
                    "component_net_charge": None,
                    "reference_stereo_status": "defined",
                    "start_conformer_rmsd_angstrom": 0.125,
                },
            ),
        ),
        ("native_control", "heavy_atom_count"),
        id="c-prepared-control-null-counts",
    ),
    pytest.param(
        blocked(
            control_ligand_record(),
            (
                ("native_control",),
                {
                    "heavy_atom_count": None,
                    "hydrogen_atom_count": None,
                    "component_net_charge": None,
                    "reference_stereo_status": "defined",
                    "start_conformer_rmsd_angstrom": None,
                },
            ),
            reasons=["preparation_failed"],
        ),
        ("native_control", "heavy_atom_count"),
        id="g-assessed-stereo-null-counts",
    ),
    pytest.param(
        blocked(
            control_ligand_record(),
            (
                ("native_control",),
                {
                    "heavy_atom_count": None,
                    "hydrogen_atom_count": 6,
                    "component_net_charge": None,
                    "reference_stereo_status": "not_assessed",
                    "start_conformer_rmsd_angstrom": None,
                },
            ),
            reasons=["control_bonds_incomplete"],
        ),
        ("native_control", "hydrogen_atom_count"),
        id="h-heavy-null-hydrogen-integer",
    ),
    pytest.param(
        blocked(
            control_ligand_record(),
            (
                ("native_control",),
                {
                    "heavy_atom_count": 3,
                    "hydrogen_atom_count": None,
                    "component_net_charge": 0,
                    "reference_stereo_status": "not_assessed",
                    "start_conformer_rmsd_angstrom": None,
                },
            ),
            reasons=["control_bonds_incomplete"],
        ),
        ("native_control", "hydrogen_atom_count"),
        id="h-heavy-integer-hydrogen-null",
    ),
]


@pytest.mark.parametrize("record,path", CROSS_FIELD_BAD_RECORDS)
def test_cross_field_rules_refuse_at_the_expected_path(record, path):
    assert fails_at(record, LIGAND, path)


def test_assessed_reference_stereo_status_requires_both_counts_as_integers():
    record = blocked(
        control_ligand_record(),
        (
            ("native_control",),
            {
                "heavy_atom_count": None,
                "hydrogen_atom_count": None,
                "component_net_charge": None,
                "reference_stereo_status": "defined",
                "start_conformer_rmsd_angstrom": None,
            },
        ),
        reasons=["preparation_failed"],
    )
    assert fails_at(record, LIGAND, ("native_control", "heavy_atom_count"))
    assert fails_at(record, LIGAND, ("native_control", "hydrogen_atom_count"))
    assert fails_at(record, LIGAND, ("native_control", "component_net_charge"))


@pytest.mark.parametrize(
    "status",
    ["none_present", "defined", "partially_defined", "undefined"],
)
def test_prepared_control_accepts_each_assessed_reference_stereo_status(status):
    record = at(control_ligand_record(), ("native_control", "reference_stereo_status"), status)
    assert problems(record, LIGAND) == []


def test_blocked_record_may_declare_charge_change_without_net_charge():
    record = blocked(
        ligand_record(),
        (("net_charge",), None),
        (("net_charge_change_declared",), True),
        reasons=["preparation_failed"],
    )
    assert problems(record, LIGAND) == []


def test_prepared_record_still_requires_net_charge_with_declared_change():
    record = changed(
        ligand_record(),
        ("net_charge", None),
        ("net_charge_change_declared", True),
    )
    assert fails_at(record, LIGAND, ("net_charge",))


def test_new_reason_codes_are_accepted_in_alphabetical_order():
    enum = load_schema(LIGAND)["$defs"]["reason_code"]["enum"]
    assert enum == sorted(enum)
    assert {"control_bonds_incomplete", "stereo_unspecified"} <= set(enum)


@pytest.mark.parametrize(
    "field,value",
    [
        ("path", ""),
        ("path", "/abs"),
        ("path", "../x"),
        ("path", "a\\b"),
        ("sha256", ""),
        ("sha256", "a" * 63),
        ("sha256", "A" * 64),
    ],
    ids=lambda value: repr(value),
)
def test_control_crystal_reference_is_a_relative_hashed_file_ref(field, value):
    record = at(control_ligand_record(), ("outputs", "crystal_reference", field), value)
    assert fails_at(record, LIGAND, ("outputs", "crystal_reference"))


ATOM_MAPPING_BLOCKED = [
    pytest.param(
        blocked(
            atom_mapping_record(),
            (("files", "ligand_pdbqt"), None),
            (("pdbqt_remarks",), None),
            (("mappings",), []),
            (("reconstruction",), None),
            reasons=["mapping_incomplete"],
        ),
        id="partial-evidence",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (("files",), {"ligand_sdf": None, "ligand_pdbqt": None}),
            (("atom_counts",), None),
            (("pdbqt_remarks",), None),
            (("mappings",), []),
            (("reconstruction",), None),
            reasons=["preparation_failed"],
        ),
        id="counts-unavailable",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (("pdbqt_remarks", "smiles_present"), False),
            reasons=["missing_pdbqt_remark"],
        ),
        id="missing-remark",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (("pdbqt_remarks", "smiles_idx_present"), False),
            reasons=["missing_pdbqt_remark"],
        ),
        id="missing-smiles-idx-remark",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (("pdbqt_remarks", "index_map_present"), False),
            reasons=["missing_pdbqt_remark"],
        ),
        id="missing-index-map-remark",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (("pdbqt_remarks", "h_parent_present"), False),
            reasons=["missing_pdbqt_remark"],
        ),
        id="missing-h-parent-for-polar-hydrogen",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (("pdbqt_remarks",), None),
            reasons=["missing_pdbqt_remark"],
        ),
        id="unassessed-remarks",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (
                ("pdbqt_remarks",),
                {
                    "smiles_present": True,
                    "smiles_idx_present": None,
                    "index_map_present": True,
                    "h_parent_present": None,
                    "smiles": None,
                    "smiles_idx": None,
                    "index_map": None,
                    "h_parent": None,
                },
            ),
            reasons=["missing_pdbqt_remark"],
        ),
        id="partial-remarks",
    ),
    pytest.param(
        blocked(
            control_atom_mapping_record(),
            (("files",), {"ligand_sdf": None, "ligand_pdbqt": None}),
            (("atom_counts",), None),
            (("pdbqt_remarks",), None),
            (("mappings",), []),
            (("reconstruction",), None),
            reasons=["preparation_failed"],
        ),
        id="control-counts-unavailable",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (
                ("reconstruction",),
                {
                    "heavy_atom_graph_match": True,
                    "bond_orders_match": None,
                    "aromaticity_match": False,
                    "formal_charges_match": None,
                    "partial_charges_valid": None,
                    "stereo_match": None,
                    "atom_counts_match": None,
                    "max_coordinate_deviation_angstrom": None,
                    "declared_coordinate_tolerance_angstrom": 0.1,
                },
            ),
            reasons=["aromaticity_conflict"],
        ),
        id="partial-reconstruction-aromaticity-conflict",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (
                ("reconstruction",),
                atom_mapping_record()["reconstruction"]
                | {
                    "partial_charges_valid": False,
                    "max_coordinate_deviation_angstrom": None,
                },
            ),
            reasons=["partial_charge_invalid"],
        ),
        id="partial-charge-invalid",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (
                ("reconstruction",),
                atom_mapping_record()["reconstruction"]
                | {"max_coordinate_deviation_angstrom": 0.5},
            ),
            reasons=["coordinate_mismatch"],
        ),
        id="coordinate-mismatch",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (
                ("reconstruction",),
                {
                    "heavy_atom_graph_match": False,
                    "bond_orders_match": None,
                    "aromaticity_match": None,
                    "formal_charges_match": None,
                    "partial_charges_valid": None,
                    "stereo_match": None,
                    "atom_counts_match": None,
                    "max_coordinate_deviation_angstrom": None,
                    "declared_coordinate_tolerance_angstrom": 0.1,
                },
            ),
            reasons=["pdbqt_reconstruction_mismatch"],
        ),
        id="heavy-atom-graph-mismatch",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (
                ("reconstruction", "atom_counts_match"),
                False,
            ),
            reasons=["heavy_atom_count_mismatch"],
        ),
        id="atom-count-mismatch",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (
                ("reconstruction", "stereo_match"),
                False,
            ),
            reasons=["stereo_conflict"],
        ),
        id="stereo-conflict",
    ),
    pytest.param(
        blocked(atom_mapping_record(), reasons=["multiple_molecule_setups"]),
        id="multiple-molecule-setups",
    ),
    pytest.param(
        blocked(atom_mapping_record(), reasons=["unsupported_pseudoatom"]),
        id="unsupported-pseudoatom",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (
                ("pdbqt_remarks",),
                {
                    "smiles_present": False,
                    "smiles_idx_present": False,
                    "index_map_present": False,
                    "h_parent_present": False,
                    "smiles": None,
                    "smiles_idx": None,
                    "index_map": None,
                    "h_parent": None,
                },
            ),
            reasons=["missing_pdbqt_remark"],
        ),
        id="remark-flags-present-facts-null",
    ),
]


@pytest.mark.parametrize("record", ATOM_MAPPING_BLOCKED)
def test_good_blocked_atom_mapping_records_pass(record):
    assert problems(record, MAPPING) == []


ATOM_MAPPING_BAD_CELLS = [
    (("status",), "mapped"),
    (("files", "ligand_sdf"), None),
    (("atom_counts",), None),
    (("pdbqt_remarks",), None),
    (("mappings",), []),
    (("reconstruction",), None),
    (("pdbqt_remarks", "smiles_idx_present"), False),
    (("pdbqt_remarks", "index_map_present"), False),
    (("pdbqt_remarks", "h_parent_present"), False),
    (("pdbqt_remarks", "h_parent_present"), None),
    (("atom_counts", "pdbqt_heavy_atoms"), 0),
    (("mappings", 0, "source_atom_index"), None),
    (("mappings", 0, "source_atom_id"), "  "),
    (("mappings", 0, "mapping_origin"), "added_hydrogen"),
    (("mappings", 0, "owner_sdf_atom_index"), 1),
    (("mappings", 0, "element"), "H"),
    (("mappings", 3, "mapping_origin"), "source_heavy_atom"),
    (("mappings", 3, "equivalent_source_atom_ids"), ["H1"]),
    (("mappings", 3, "owner_sdf_atom_index"), None),
    (("mappings", 3, "element"), "C"),
    (("mappings", 4, "mapping_origin"), "equivalent_hydrogen"),
    (("mappings", 4, "equivalent_source_atom_ids"), ["H2"]),
    (("mappings", 4, "source_atom_index"), 4),
    (("mappings", 4, "pdbqt_atom_index"), -1),
    (("mappings", 0, "element"), "c"),
    (("mappings", 0, "role"), "virtual"),
    (("reconstruction", "heavy_atom_graph_match"), False),
    (("reconstruction", "bond_orders_match"), None),
    (("reconstruction", "aromaticity_match"), False),
    (("reconstruction", "formal_charges_match"), False),
    (("reconstruction", "partial_charges_valid"), False),
    (("reconstruction", "stereo_match"), False),
    (("reconstruction", "atom_counts_match"), False),
    (("reconstruction", "max_coordinate_deviation_angstrom"), None),
    (("reconstruction", "max_coordinate_deviation_angstrom"), -0.01),
    (
        ("reconstruction", "declared_coordinate_tolerance_angstrom"),
        None,
    ),
    (
        ("reconstruction", "declared_coordinate_tolerance_angstrom"),
        0,
    ),
]


@pytest.mark.parametrize("path,value", ATOM_MAPPING_BAD_CELLS, ids=lambda value: str(value))
def test_bad_atom_mapping_cells_are_refused(path, value):
    assert problems(at(atom_mapping_record(), path, value), MAPPING)


ATOM_MAPPING_BAD_RECORDS = [
    pytest.param(at(atom_mapping_record(), ("status",), "blocked"), id="blocked-no-reason"),
    pytest.param(
        at(atom_mapping_record(), ("reason_codes",), ["preparation_failed"]),
        id="prepared-with-reason",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (("pdbqt_remarks", "smiles_present"), False),
            reasons=["mapping_incomplete"],
        ),
        id="missing-remark-wrong-code",
    ),
    pytest.param(
        blocked(
            atom_mapping_record(),
            (("pdbqt_remarks", "h_parent_present"), False),
            reasons=["mapping_incomplete"],
        ),
        id="missing-h-parent-wrong-code",
    ),
    pytest.param(
        blocked(atom_mapping_record(), reasons=["missing_pdbqt_remark"]),
        id="remark-code-without-failure",
    ),
    pytest.param(
        blocked(atom_mapping_record(), reasons=["mapping_incomplete", "mapping_incomplete"]),
        id="reason-duplicate",
    ),
    pytest.param(blocked(atom_mapping_record(), reasons=["other"]), id="reason-unknown"),
    pytest.param(
        at(
            atom_mapping_record(),
            ("mappings",),
            atom_mapping_record()["mappings"] * 2,
        ),
        id="duplicate-mapping-row",
    ),
    pytest.param(
        without(atom_mapping_record(), ("reconstruction",)),
        id="missing-reconstruction",
    ),
]


@pytest.mark.parametrize("record", ATOM_MAPPING_BAD_RECORDS)
def test_bad_atom_mapping_records_are_refused(record):
    assert problems(record, MAPPING)


RECONSTRUCTION_CHECKS = (
    "heavy_atom_graph_match",
    "bond_orders_match",
    "aromaticity_match",
    "formal_charges_match",
    "partial_charges_valid",
    "stereo_match",
    "atom_counts_match",
)


@pytest.mark.parametrize("field", RECONSTRUCTION_CHECKS)
@pytest.mark.parametrize("value", [False, None], ids=["failed", "unassessed"])
def test_prepared_reconstruction_requires_every_check_to_pass(field, value):
    record = at(atom_mapping_record(), ("reconstruction", field), value)
    assert fails_at(record, MAPPING, ("reconstruction", field))


def test_schema_leaves_deviation_tolerance_comparison_to_links():
    record = at(
        atom_mapping_record(),
        ("reconstruction", "max_coordinate_deviation_angstrom"),
        0.5,
    )
    assert problems(record, MAPPING) == []
    reconstruction = load_schema(MAPPING)["properties"]["reconstruction"]["oneOf"][1]
    assert "coordinates_within_tolerance" not in reconstruction["properties"]


def test_schema_leaves_nonpositive_declared_tolerance_as_a_cell_error():
    record = at(
        atom_mapping_record(),
        ("reconstruction", "declared_coordinate_tolerance_angstrom"),
        0,
    )
    assert fails_at(record, MAPPING, ("reconstruction",))


def test_equivalent_hydrogen_may_associate_only_by_owner_and_equivalence_set():
    candidate = atom_mapping_record()
    control = control_atom_mapping_record()
    assert {row["mapping_origin"] for row in candidate["mappings"]} == {
        "source_heavy_atom",
        "added_hydrogen",
    }
    assert {row["mapping_origin"] for row in control["mappings"]} == {
        "source_heavy_atom",
        "source_hydrogen",
        "equivalent_hydrogen",
    }
    row = control["mappings"][4]
    assert row["mapping_origin"] == "equivalent_hydrogen"
    assert row["source_atom_index"] is None
    assert row["source_atom_id"] is None
    assert row["equivalent_source_atom_ids"] == ["H2", "H3", "H4"]
    assert row["owner_sdf_atom_index"] == 0
    assert problems(candidate, MAPPING) == []
    assert problems(control, MAPPING) == []


@pytest.mark.parametrize(
    "edits",
    [
        ((("source_atom_index",), 4),),
        ((("source_atom_id",), "H2"),),
        ((("equivalent_source_atom_ids",), []),),
        ((("equivalent_source_atom_ids",), ["H2", "H2"]),),
    ],
)
def test_equivalent_hydrogen_requires_a_unique_nonempty_equivalence_set(edits):
    record = control_atom_mapping_record()
    for path, value in edits:
        record = at(record, ("mappings", 4) + path, value)
    assert problems(record, MAPPING)


def test_equivalent_hydrogen_may_keep_a_representative_with_its_equivalence_set():
    record = control_atom_mapping_record()
    record = changed(
        record,
        (("mappings", 4, "source_atom_index"), 4),
        (("mappings", 4, "source_atom_id"), "H2"),
    )
    assert problems(record, MAPPING) == []


@pytest.mark.parametrize(
    "field",
    ["source_atom_index", "source_atom_id"],
)
def test_source_hydrogen_requires_unique_source_identity(field):
    record = at(control_atom_mapping_record(), ("mappings", 3, field), None)
    assert fails_at(record, MAPPING, ("mappings", 3, field))


def test_added_hydrogen_has_no_source_parent_and_no_equivalence_set():
    row = atom_mapping_record()["mappings"][3]
    assert row["mapping_origin"] == "added_hydrogen"
    assert row["source_atom_index"] is None
    assert row["source_atom_id"] is None
    assert row["equivalent_source_atom_ids"] is None
    assert row["owner_sdf_atom_index"] == 2


def test_synthetic_non_null_source_atom_ids_are_unique_within_each_mapping():
    for record in (atom_mapping_record(), control_atom_mapping_record()):
        ids = [
            row["source_atom_id"]
            for row in record["mappings"]
            if row["source_atom_id"] is not None
        ]
        assert len(ids) == len(set(ids))


def _merged_only_record() -> dict:
    """Every hydrogen merged: the OH hydrogen becomes a merged_polar_hydrogen row."""
    record = atom_mapping_record()
    rows = copy.deepcopy(record["mappings"])
    rows[3] = {
        "source_atom_index": None,
        "source_atom_id": None,
        "equivalent_source_atom_ids": None,
        "sdf_atom_index": 3,
        "pdbqt_atom_index": 2,
        "element": "H",
        "role": "merged_polar_hydrogen",
        "mapping_origin": "added_hydrogen",
        "owner_sdf_atom_index": 2,
        "ad4_atom_type": "HD",
    }
    record["mappings"] = rows
    record["atom_counts"] = _derived_atom_counts(rows)
    record["sdf_to_pdbqt"] = _forward_index(rows)
    record["pdbqt_to_sdf"] = _reverse_index(rows)
    record["pdbqt_remarks"]["h_parent_present"] = False
    record["pdbqt_remarks"]["h_parent"] = []
    return record


def test_prepared_merged_only_mapping_does_not_require_h_parent():
    record = _merged_only_record()
    assert problems(record, MAPPING) == []


def test_missing_h_parent_reason_is_refused_when_only_merged_hydrogens_exist():
    record = _merged_only_record()
    record = blocked(
        record,
        reasons=["missing_pdbqt_remark"],
    )
    assert problems(record, MAPPING)


def test_prepared_merged_polar_hydrogens_without_h_parent_are_valid():
    record = _merged_only_record()
    roles = {row["role"] for row in record["mappings"]}
    assert "merged_polar_hydrogen" in roles
    assert record["pdbqt_remarks"]["h_parent_present"] is False
    assert problems(record, MAPPING) == []


def _retained_nonpolar_record() -> dict:
    """One methyl hydrogen retained as a PDBQT atom with AD4 type H."""
    record = atom_mapping_record()
    rows = copy.deepcopy(record["mappings"])
    rows[4] = {
        "source_atom_index": None,
        "source_atom_id": None,
        "equivalent_source_atom_ids": None,
        "sdf_atom_index": 4,
        "pdbqt_atom_index": 4,
        "element": "H",
        "role": "retained_nonpolar_hydrogen",
        "mapping_origin": "added_hydrogen",
        "owner_sdf_atom_index": 0,
        "ad4_atom_type": "H",
    }
    record["mappings"] = rows
    record["atom_counts"] = _derived_atom_counts(rows)
    record["sdf_to_pdbqt"] = _forward_index(rows)
    record["pdbqt_to_sdf"] = _reverse_index(rows)
    record["pdbqt_remarks"]["index_map"] = [
        [1, 1],
        [2, 2],
        [3, 3],
        [4, 4],
        [5, 5],
    ]
    record["pdbqt_remarks"]["h_parent"] = [[3, 4], [1, 5]]
    return record


def test_prepared_retained_nonpolar_hydrogen_with_h_parent_is_valid():
    record = _retained_nonpolar_record()
    assert record["atom_counts"]["pdbqt_nonpolar_hydrogens"] == 1
    assert record["pdbqt_remarks"]["h_parent_present"] is True
    assert problems(record, MAPPING) == []


@pytest.mark.parametrize(
    "role",
    [
        "polar_hydrogen",
        "nonpolar_hydrogen",
        "merged_hydrogen",
    ],
    ids=["old-polar", "old-nonpolar", "old-unspecified"],
)
def test_retired_three_role_vocabulary_is_refused(role):
    record = at(atom_mapping_record(), ("mappings", 3, "role"), role)
    assert fails_at(record, MAPPING, ("mappings", 3, "role"))


@pytest.mark.parametrize(
    "role,ad4",
    [
        ("retained_polar_hydrogen", "H"),
        ("merged_polar_hydrogen", "H"),
        ("retained_nonpolar_hydrogen", "HD"),
        ("merged_nonpolar_hydrogen", "HD"),
    ],
    ids=["retained-polar", "merged-polar", "retained-nonpolar", "merged-nonpolar"],
)
def test_role_and_ad4_atom_type_polarity_must_agree(role, ad4):
    record = at(atom_mapping_record(), ("mappings", 4, "role"), role)
    record = at(record, ("mappings", 4, "ad4_atom_type"), ad4)
    assert fails_at(record, MAPPING, ("mappings", 4, "ad4_atom_type"))


def test_added_hydrogen_with_source_identity_is_refused():
    record = at(atom_mapping_record(), ("mappings", 3, "source_atom_id"), "idx:9")
    assert fails_at(record, MAPPING, ("mappings", 3, "source_atom_id"))


@pytest.mark.parametrize("ad4", ["H", "HD", "HS"], ids=["H", "HD", "HS"])
def test_heavy_row_with_a_hydrogen_ad4_atom_type_is_refused(ad4):
    record = at(atom_mapping_record(), ("mappings", 0, "ad4_atom_type"), ad4)
    assert fails_at(record, MAPPING, ("mappings", 0, "ad4_atom_type"))


def test_equivalent_hydrogen_with_an_empty_class_is_refused():
    record = at(
        control_atom_mapping_record(),
        ("mappings", 4, "equivalent_source_atom_ids"),
        [],
    )
    assert fails_at(record, MAPPING, ("mappings", 4, "equivalent_source_atom_ids"))
    for field, value in (
        ("source_atom_index", 4),
        ("source_atom_id", "H2"),
    ):
        record = at(control_atom_mapping_record(), ("mappings", 4, field), value)
        assert names_field(record, MAPPING, field)


@pytest.mark.parametrize("index", [0, 3], ids=["heavy-row", "hydrogen-row"])
def test_ad4_atom_type_is_required_on_every_row(index):
    record = without(atom_mapping_record(), ("mappings", index, "ad4_atom_type"))
    assert fails_at(record, MAPPING, ("mappings", index))
    assert any("ad4_atom_type" in message for message in problems(record, MAPPING))


@pytest.mark.parametrize(
    "field",
    ["pdbqt_polar_hydrogens", "pdbqt_nonpolar_hydrogens", "merged_hydrogens"],
)
def test_new_atom_count_fields_are_required(field):
    record = without(atom_mapping_record(), ("atom_counts", field))
    assert problems(record, MAPPING)
    assert names_field(record, MAPPING, field)


def test_pdbqt_remark_index_map_fact_is_required_and_pair_typed():
    record = without(atom_mapping_record(), ("pdbqt_remarks", "index_map"))
    assert problems(record, MAPPING)
    assert names_field(record, MAPPING, "index_map")
    for index_map in ([[1, 0]], [[1]], [["1", 2]], [[1, 2, 3]], "1,2"):
        record = at(atom_mapping_record(), ("pdbqt_remarks", "index_map"), index_map)
        assert names_field(record, MAPPING, "index_map"), index_map
    record = at(atom_mapping_record(), ("pdbqt_remarks", "h_parent"), [[0, 1]])
    assert names_field(record, MAPPING, "h_parent")


@pytest.mark.parametrize("field", ["sdf_to_pdbqt", "pdbqt_to_sdf"])
def test_prepared_record_requires_both_indices(field):
    record = at(atom_mapping_record(), (field,), None)
    assert fails_at(record, MAPPING, (field,))


def test_prepared_retained_hydrogen_requires_h_parent_present_true():
    record = at(atom_mapping_record(), ("pdbqt_remarks", "h_parent_present"), False)
    assert fails_at(record, MAPPING, ("pdbqt_remarks", "h_parent_present"))
    assert fails_at(record, MAPPING, ("status",))


def test_reverse_index_refuses_merged_roles():
    record = at(
        atom_mapping_record(),
        ("pdbqt_to_sdf", 0, "role"),
        "merged_polar_hydrogen",
    )
    assert problems(record, MAPPING)
    assert names_field(record, MAPPING, "role")


def test_registered_source_ids_are_state_graph_indices_and_control_ids_are_atom_ids():
    for row in atom_mapping_record()["mappings"]:
        if row["role"] == "heavy":
            assert row["source_atom_id"] == f"idx:{row['source_atom_index']}"
    control = control_atom_mapping_record()["mappings"]
    assert [row["source_atom_id"] for row in control if row["role"] == "heavy"] == [
        "C1",
        "C2",
        "O1",
    ]
    assert [row["source_atom_index"] for row in control if row["role"] == "heavy"] == [
        0,
        1,
        2,
    ]
    assert [row["source_atom_id"] for row in control if row["mapping_origin"] ==
            "source_hydrogen"] == ["H1"]


def test_atom_mapping_reason_codes_are_sorted_and_include_m333_additions():
    enum = load_schema(MAPPING)["$defs"]["reason_code"]["enum"]
    assert enum == sorted(enum)
    assert {
        "aromaticity_conflict",
        "coordinate_mismatch",
        "multiple_molecule_setups",
        "partial_charge_invalid",
        "unsupported_pseudoatom",
    } <= set(enum)


REGISTERED_AND_CONTROL = [
    (LIGAND, ligand_record, control_ligand_record),
    (MAPPING, atom_mapping_record, control_atom_mapping_record),
]


@pytest.mark.parametrize("schema,registered,control", REGISTERED_AND_CONTROL)
def test_registered_and_frozen_control_records_pass(schema, registered, control):
    assert problems(registered(), schema) == []
    assert problems(control(), schema) == []


@pytest.mark.parametrize("schema,registered,control", REGISTERED_AND_CONTROL)
def test_bad_ligand_source_identity_is_refused_at_ligand_source(
    schema, registered, control
):
    base = registered()
    frozen = control()
    cases = {
        "kind-unknown": at(base, ("ligand_source", "kind"), "other"),
        "kind-missing": without(base, ("ligand_source", "kind")),
        "structure-missing": without(base, ("ligand_source", "structure_id")),
        "structure-null": at(base, ("ligand_source", "structure_id"), None),
        "structure-empty": at(base, ("ligand_source", "structure_id"), ""),
        "structure-short": at(base, ("ligand_source", "structure_id"), "STR1"),
        "structure-lower": at(base, ("ligand_source", "structure_id"), "str0001"),
        "structure-dash": at(base, ("ligand_source", "structure_id"), "STR-0001"),
        "registered-extra-control-key": at(
            base, ("ligand_source", "control_comp_id"), "LIG"
        ),
        "control-kind-unknown": at(frozen, ("ligand_source", "kind"), "other"),
        "control-kind-missing": without(frozen, ("ligand_source", "kind")),
        "control-extra-structure-key": at(
            frozen, ("ligand_source", "structure_id"), "STR0001"
        ),
    }
    bad_fields = {
        "pdb_id": [None, "", "9ZZ", "ZZZZ", "9zzz"],
        "control_comp_id": [None, "", "lig", "L-G"],
        "control_label_asym_id": [None, "", "A B", "A-B"],
        "structure_file_sha256": [None, "", "c" * 63, "C" * 64],
    }
    for field, values in bad_fields.items():
        cases[f"control-{field}-missing"] = without(frozen, ("ligand_source", field))
        for value in values:
            cases[f"control-{field}-{value!r}"] = at(
                frozen, ("ligand_source", field), value
            )
    for label, record in cases.items():
        assert fails_at(record, schema, ("ligand_source",)), label


@pytest.mark.parametrize("schema,registered,control", REGISTERED_AND_CONTROL)
def test_ligand_source_replaces_top_level_structure_id(schema, registered, control):
    for maker in (registered, control):
        record = maker()
        assert problems(without(record, ("ligand_source",)), schema)
        extra = at(record, ("structure_id",), "STR0001")
        assert fails_at(extra, schema, ())
        assert any("structure_id" in message for message in problems(extra, schema))


def test_source_structure_is_an_object_only_for_registered_ligands():
    registered = ligand_record()
    control = control_ligand_record()
    assert problems(registered, LIGAND) == []
    assert problems(control, LIGAND) == []
    registered_null = at(registered, ("source_structure",), None)
    assert fails_at(registered_null, LIGAND, ("source_structure",))
    control_snapshot = at(control, ("source_structure",), registered["source_structure"])
    assert fails_at(control_snapshot, LIGAND, ("source_structure",))


def test_ligand_source_patterns_match_the_owning_contracts():
    registry = load_schema("structure_registry_row")
    receptor = load_schema("receptor_record")
    box = load_schema("dock_box")
    control_basis = next(
        branch
        for branch in box["properties"]["basis"]["oneOf"]
        if "control_comp_id" in branch.get("properties", {})
    )
    for name in (LIGAND, MAPPING):
        defs = load_schema(name)["$defs"]
        assert (
            defs["registered_ligand"]["properties"]["structure_id"]["pattern"]
            == registry["properties"]["structure_id"]["pattern"]
        )
        assert (
            defs["frozen_control_ligand"]["properties"]["pdb_id"]["pattern"]
            == receptor["properties"]["entry"]["properties"]["pdb_id"]["pattern"]
        )
        assert (
            defs["frozen_control_ligand"]["properties"]["control_comp_id"]["pattern"]
            == control_basis["properties"]["control_comp_id"]["pattern"]
        )
        assert (
            defs["frozen_control_ligand"]["properties"]["control_label_asym_id"][
                "pattern"
            ]
            == control_basis["properties"]["control_label_asym_id"]["pattern"]
        )


def test_ligand_source_definitions_are_identical_in_ligand_and_mapping_schemas():
    ligand_defs = load_schema(LIGAND)["$defs"]
    mapping_defs = load_schema(MAPPING)["$defs"]
    for name in ("ligand_source", "registered_ligand", "frozen_control_ligand"):
        assert json.dumps(ligand_defs[name], indent=2) == json.dumps(
            mapping_defs[name], indent=2
        )


RESIDUE_LISTS = (
    "alternate_conformer_decisions",
    "missing_atom_residues",
    "nonstandard_residue_decisions",
    "protonation_assignments",
)


@pytest.mark.parametrize("list_name", RESIDUE_LISTS)
@pytest.mark.parametrize("value", ["", "A B", "A-B", 5, None], ids=repr)
def test_residue_rows_require_a_label_asym_id(list_name, value):
    path = (list_name, 0, "label_asym_id")
    assert problems(at(receptor_record(), path, value), RECEPTOR)


def test_residue_label_asym_id_pattern_matches_the_residue_map_row():
    expected = load_schema("residue_map_row")["properties"]["label_asym_id"]["pattern"]
    schema = load_schema(RECEPTOR)
    for list_name in RESIDUE_LISTS:
        row = schema["properties"][list_name]["items"]["properties"]["label_asym_id"]
        assert row["pattern"] == expected


def test_two_chain_residue_rows_are_distinguished_by_label_asym_id():
    first = {
        "label_asym_id": "A",
        "entity_seq_id": 5,
        "auth_seq_num": 25,
        "ins_code": "",
        "residue": "SER",
        "altloc_ids": ["A", "B"],
        "selection": "selected",
        "selected_altloc": "A",
        "basis": "synthetic occupancy rule",
    }
    second = dict(first, label_asym_id="B", selected_altloc="B")
    record = changed(
        receptor_record(),
        (
            ("retained_protein_chains",),
            [
                {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"},
                {"entity_id": "1", "label_asym_id": "B", "auth_asym_id": "B"},
            ],
        ),
        (("alternate_conformer_decisions",), [first, second]),
    )
    assert problems(record, RECEPTOR) == []


def test_acquisition_file_ref_matches_the_m2_frozen_file_contract():
    receptor = load_schema(RECEPTOR)
    acquisition = receptor["$defs"]["acquisition_file_ref"]
    frozen = load_schema("receptor_record")["$defs"]["frozen_file"]
    assert acquisition["type"] == "object"
    assert acquisition["additionalProperties"] is False
    assert acquisition["required"] == list(acquisition["properties"]) == ["file", "sha256"]
    expected = "Path relative to the acquisition directory, POSIX separators."
    assert acquisition["properties"]["file"]["description"] == expected
    assert (
        acquisition["properties"]["file"]["description"]
        == frozen["properties"]["file"]["description"]
    )
    assert (
        acquisition["properties"]["file"]["pattern"]
        == frozen["properties"]["file"]["pattern"]
    )
    assert acquisition["properties"]["sha256"] == {"$ref": "#/$defs/sha256"}
    assert list(receptor["$defs"]["file_ref"]["properties"]) == ["path", "sha256"]


def test_receptor_structure_file_uses_the_acquisition_file_key():
    record = receptor_record()
    assert problems(record, RECEPTOR) == []
    assert set(record["source"]["structure_file"]) == {"file", "sha256"}
    with_path = at(record, ("source", "structure_file", "path"), "9ZZZ/9ZZZ.cif")
    assert problems(with_path, RECEPTOR)
    path_only = changed(
        record,
        (("source", "structure_file"), {"path": "9ZZZ/9ZZZ.cif", "sha256": "c" * 64}),
    )
    assert problems(path_only, RECEPTOR)
    assert problems(without(record, ("source", "structure_file", "file")), RECEPTOR)
    for ref in record["outputs"].values():
        assert set(ref) == {"path", "sha256"}
