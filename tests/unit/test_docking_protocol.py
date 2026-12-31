"""Contract tests for the G11 docking protocol and its derived content ID (M3.1)."""

from __future__ import annotations

import copy
import hashlib
import json
import math
import re
from decimal import Decimal
from fractions import Fraction

import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema
from rnp.docking import (
    OVERSIZE_ADVISORY_ANGSTROM as EXPORTED_OVERSIZE_ADVISORY_ANGSTROM,
)
from rnp.docking import oversize_budget as exported_oversize_budget
from rnp.docking.protocol import (
    CRITERIA,
    MEEKO_ADD_INDEX_MAP,
    MEEKO_BAD_CHARGE_OK,
    MEEKO_CHARGE_MODELS,
    MEEKO_MERGE_ATOM_TYPES,
    MEEKO_REMOVE_SMILES,
    OUTCOMES,
    OVERSIZE_ADVISORY_ANGSTROM,
    OVERSIZE_POLICIES,
    OVERSIZE_ROUNDING,
    PADDING_DEFINITIONS,
    PROTOCOL_ID_PATTERN,
    SCHEMA_NAME,
    load_protocol,
    oversize_budget,
    protocol_id,
    validate_protocol,
)
from rnp.errors import InputError

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
MEEKO_FIELDS = (
    "charge_model",
    "merge_these_atom_types",
    "hydrate",
    "flexible_amides",
    "rigidify_bonds_smarts",
    "rigidify_bonds_indices",
    "rigid_macrocycles",
    "untyped_macrocycles",
    "min_ring_size",
    "max_ring_size",
    "keep_chorded_rings",
    "keep_equivalent_rings",
    "double_bond_penalty",
    "macrocycle_allow_A",
    "add_index_map",
    "remove_smiles",
    "bad_charge_ok",
)


def at(document: dict, path: tuple, value):
    """Return a deep copy with ``value`` placed at ``path``."""
    out = copy.deepcopy(document)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


def without(document: dict, path: tuple):
    """Return a deep copy without the leaf at ``path``."""
    out = copy.deepcopy(document)
    node = out
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return out


def details(document) -> str:
    with pytest.raises(InputError) as caught:
        validate_protocol(document)
    return "\n".join([caught.value.message, *caught.value.details])


def rule(name: str, *, version: str = "2000.1-synthetic", sha: str | None = None) -> dict:
    """Return a synthetic rule reference; these identifiers and hashes are test values only."""
    digest = sha if sha is not None else hashlib.sha256(f"synthetic-{name}".encode()).hexdigest()
    return {
        "rule_id": f"synthetic-{name}",
        "rule_version": version,
        "content_sha256": digest,
    }


def synthetic_protocol() -> dict:
    """Return a fresh, self-labelled synthetic fixture; this is not a G11 decision."""
    return {
        "schema_version": "1.0",
        "protocol_version": "synthetic-only-v1",
        "change_reason": "Synthetic contract fixture only; not a G11 research decision.",
        "confirmation_source": {
            "source_type": "synthetic_fixture",
            "reference": "tests/unit/test_docking_protocol.py::synthetic_protocol",
            "confirmed_by": "synthetic-test-fixture",
            "recorded_on": "2000-01-01",
        },
        "preparation": {
            "receptor": {
                "input_format": "mmcif",
                "assembly_mode": "explicit_instances_only",
                "protein_chain_policy": "declared_receptor_chain_only",
                "water_policy": "explicit_per_component",
                "metal_policy": "explicit_per_component",
                "cofactor_policy": "explicit_per_component",
                "other_ligand_policy": "explicit_per_component",
                "component_rules": {
                    "water": rule("component-water"),
                    "metal": rule("component-metal"),
                    "cofactor": rule("component-cofactor"),
                    "other_ligand": rule("component-other-ligand"),
                },
                "native_control_policy": "extract_separately",
                "alternate_location_policy": "explicit_per_residue",
                "alternate_location_rule": rule("alternate-location"),
                "missing_atom_policy": "block",
                "missing_atom_rule": None,
                "protonation_policy": "explicit_per_residue",
                "protonation_rule": rule("receptor-protonation"),
                "modified_residue_policy": "block",
                "modified_residue_rule": None,
                "output_formats": ["pdbqt", "pdb"],
                "receptor_template_rule": None,
            },
            "ligand": {
                "source_structure": "registered_structure",
                "protonation_policy": "explicit_ph_model",
                "protonation_rule": rule("ligand-protonation"),
                "target_ph": 6.8,
                "tautomer_policy": "preserve_registered",
                "tautomer_rule": None,
                "max_states_per_structure": 1,
                "stereo_policy": "block_if_unspecified",
                "fragment_policy": "block",
                "fragment_selection_rule": None,
                "charge_difference_policy": "block",
                "charge_difference_rule": None,
                "conformer_count": 2,
                "embedding_seeds": [101, 202],
                "force_field_optimize": True,
                "force_field": "mmff94s",
                "native_control_source": "frozen_mmcif_chem_comp_atom_site",
                "native_control_bond_policy": "block_if_incomplete",
                "native_control_start_policy": "independently_generated",
            },
            "meeko": {
                "charge_model": "gasteiger",
                "merge_these_atom_types": ["H"],
                "hydrate": False,
                "flexible_amides": False,
                "rigidify_bonds_smarts": [],
                "rigidify_bonds_indices": [],
                "rigid_macrocycles": False,
                "untyped_macrocycles": False,
                "min_ring_size": 7,
                "max_ring_size": 33,
                "keep_chorded_rings": False,
                "keep_equivalent_rings": False,
                "double_bond_penalty": 50,
                "macrocycle_allow_A": False,
                "add_index_map": True,
                "remove_smiles": False,
                "bad_charge_ok": False,
            },
        },
        "tool_versions": {
            "rdkit": {
                "version": "2000.1-synthetic",
                "source": "python_package",
            },
            "meeko": {
                "version": "0.9.0",
                "source": "python_package",
            },
            "vina": {
                "version": "2000.1-synthetic",
                "source": "standalone_binary",
            },
            "posebusters": {
                "version": "2000.1-synthetic",
                "source": "python_package",
            },
        },
        "box": {
            "unit": "angstrom",
            "by_site_evidence_type": {
                "native_ligand": {
                    "algorithm": "control_heavy_atoms_padded_aabb",
                    "padding_definition": "expand_each_face_by_padding",
                    "padding_angstrom": 3.5,
                    "ligand_clearance_angstrom": 1.25,
                },
                "literature": {
                    "algorithm": "site_residue_heavy_atoms_padded_aabb",
                    "padding_definition": "expand_each_face_by_padding",
                    "padding_angstrom": 4.5,
                    "ligand_clearance_angstrom": 1.25,
                },
                "pocket_detection": {
                    "algorithm": "site_residue_heavy_atoms_padded_aabb",
                    "padding_definition": "expand_each_face_by_padding",
                    "padding_angstrom": 4.5,
                    "ligand_clearance_angstrom": 1.25,
                },
            },
            "max_side_angstrom": 32.0,
            "advisory_threshold_angstrom": 30,
            "oversize_policy": "increase_exhaustiveness",
            "oversize_exhaustiveness_multiplier": 2.0,
            "oversize_exhaustiveness_rounding": "ceiling",
        },
        "sampling": {
            "scoring_function": "vina",
            "exhaustiveness": 3,
            "num_modes": 5,
            "energy_range_kcal_per_mol": 4.0,
            "cpu": 2,
            "seeds": [13, 37],
        },
        "criteria_ranking": {
            "order": [
                {"rank": 1, "criterion": "required_pose_qc"},
                {"rank": 2, "criterion": "redocking_top1_heavy_atom_rmsd"},
                {"rank": 3, "criterion": "redocking_best_sampled_heavy_atom_rmsd"},
                {"rank": 4, "criterion": "docking_score"},
            ],
            "top_k_pose_count": 3,
            "top1_heavy_atom_rmsd_max_angstrom": 1.75,
            "best_sampled_heavy_atom_rmsd_max_angstrom": 1.75,
            "require_all_selected_qc_checks": True,
        },
        "tolerances": {
            "score_abs": 0.125,
            "pose_heavy_atom_rmsd_angstrom": 0.05,
            "prepared_coordinate_angstrom": 0.0025,
            "pose_coordinate_angstrom": 0.02,
            "receptor_output_coordinate_angstrom": 0.0005,
        },
        "qc": {
            "required_checks": [
                "bond_lengths",
                "bond_angles",
                "internal_clashes",
                "protein_ligand_clashes",
                "tetrahedral_chirality",
                "stereo_preservation",
            ],
            "failure_is_blocking": True,
            "output_format": "sdf",
            "receptor_input_format": "pdb",
            "record_per_pose": True,
            "posebusters_mode": "redock",
        },
        "status_summary": {
            "ligand_states": "evaluate_each_state_separately",
            "conformers": "evaluate_each_conformer_separately",
            "seeds": "report_each_seed_and_stability",
            "outcome_precedence": [
                {"rank": 1, "outcome": "blocked"},
                {"rank": 2, "outcome": "failed"},
                {"rank": 3, "outcome": "partial"},
                {"rank": 4, "outcome": "not_applicable"},
                {"rank": 5, "outcome": "not_run"},
                {"rank": 6, "outcome": "passed"},
            ],
            "never_promote_incomplete": True,
        },
    }


# --- schema metadata and vocabulary -------------------------------------------------------------
def test_schema_is_closed_draft_2020_12_with_repository_identity():
    schema = load_schema(SCHEMA_NAME)
    Draft202012Validator.check_schema(schema)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"] == f"{BASE_ID}{SCHEMA_NAME}.schema.json"
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert schema["title"] and schema["description"]
    assert "protocol_id" not in schema["properties"]
    assert schema["required"] == list(schema["properties"])


def test_every_object_is_closed_required_and_never_defaulted():
    fragments = {"if", "then", "else", "contains", "not"}

    def walk(node, where, fragment=False):
        if isinstance(node, dict):
            assert "default" not in node, where
            if node.get("type") == "object" and not fragment:
                assert node.get("additionalProperties") is False, where
                assert node.get("required") == list(node["properties"]), where
            for key, value in node.items():
                walk(value, f"{where}/{key}", fragment or key in fragments)
        elif isinstance(node, list):
            for index, value in enumerate(node):
                walk(value, f"{where}/{index}", fragment)

    walk(load_schema(SCHEMA_NAME), "")


def test_schema_closed_vocabularies_match_the_library():
    schema = load_schema(SCHEMA_NAME)
    properties = schema["properties"]
    assert list(properties["tool_versions"]["properties"]) == [
        "rdkit",
        "meeko",
        "vina",
        "posebusters",
    ]
    assert schema["$defs"]["criterion"]["enum"] == list(CRITERIA)
    assert schema["$defs"]["outcome"]["enum"] == list(OUTCOMES)
    assert properties["qc"]["properties"]["required_checks"]["items"]["enum"] == [
        "bond_lengths",
        "bond_angles",
        "internal_clashes",
        "protein_ligand_clashes",
        "tetrahedral_chirality",
        "double_bond_stereo",
        "aromatic_ring_flatness",
        "minimum_distance_to_receptor",
        "stereo_preservation",
    ]
    assert (
        schema["$defs"]["box_algorithm"]["properties"]["padding_definition"]["enum"]
        == list(PADDING_DEFINITIONS)
    )
    box = properties["box"]["properties"]
    assert box["oversize_policy"]["enum"] == list(OVERSIZE_POLICIES)
    assert box["oversize_exhaustiveness_rounding"]["oneOf"][0]["enum"] == list(
        OVERSIZE_ROUNDING
    )
    assert box["advisory_threshold_angstrom"]["const"] == OVERSIZE_ADVISORY_ANGSTROM
    assert OVERSIZE_ADVISORY_ANGSTROM == 30
    assert EXPORTED_OVERSIZE_ADVISORY_ANGSTROM == OVERSIZE_ADVISORY_ANGSTROM
    assert exported_oversize_budget is oversize_budget

    meeko = properties["preparation"]["properties"]["meeko"]
    assert meeko["required"] == list(MEEKO_FIELDS)
    meeko_properties = meeko["properties"]
    assert meeko_properties["charge_model"]["enum"] == list(MEEKO_CHARGE_MODELS)
    assert meeko_properties["merge_these_atom_types"]["items"]["enum"] == list(
        MEEKO_MERGE_ATOM_TYPES
    )
    assert meeko_properties["add_index_map"]["const"] is MEEKO_ADD_INDEX_MAP
    assert meeko_properties["remove_smiles"]["const"] is MEEKO_REMOVE_SMILES
    assert meeko_properties["bad_charge_ok"]["const"] is MEEKO_BAD_CHARGE_OK
    assert MEEKO_ADD_INDEX_MAP is True
    assert MEEKO_REMOVE_SMILES is False
    assert MEEKO_BAD_CHARGE_OK is False


# --- valid synthetic protocol and content identity ---------------------------------------------
def test_synthetic_protocol_is_fresh_self_labelled_and_schema_valid():
    first = synthetic_protocol()
    second = synthetic_protocol()
    assert first == second
    assert first is not second
    first["sampling"]["seeds"].append(99)
    assert second["sampling"]["seeds"] == [13, 37]

    protocol = synthetic_protocol()
    assert protocol["confirmation_source"]["source_type"] == "synthetic_fixture"
    assert "synthetic" in protocol["protocol_version"]
    assert "Synthetic" in protocol["change_reason"]
    assert Draft202012Validator(load_schema(SCHEMA_NAME)).is_valid(protocol)


@pytest.mark.parametrize(
    ("field", "value"), [("version", "0.8.0"), ("source", "standalone_binary")]
)
def test_meeko_requires_confirmed_package(field, value):
    document = synthetic_protocol()
    document["tool_versions"]["meeko"][field] = value
    assert not Draft202012Validator(load_schema(SCHEMA_NAME)).is_valid(document)
    assert f"tool_versions.meeko.{field}" in details(document)


def test_synthetic_fixture_binds_the_confirmed_meeko_version():
    protocol = synthetic_protocol()
    assert protocol["tool_versions"]["meeko"] == {
        "version": "0.9.0",
        "source": "python_package",
    }
    assert protocol["preparation"]["meeko"] == {
        "charge_model": "gasteiger",
        "merge_these_atom_types": ["H"],
        "hydrate": False,
        "flexible_amides": False,
        "rigidify_bonds_smarts": [],
        "rigidify_bonds_indices": [],
        "rigid_macrocycles": False,
        "untyped_macrocycles": False,
        "min_ring_size": 7,
        "max_ring_size": 33,
        "keep_chorded_rings": False,
        "keep_equivalent_rings": False,
        "double_bond_penalty": 50,
        "macrocycle_allow_A": False,
        "add_index_map": True,
        "remove_smiles": False,
        "bad_charge_ok": False,
    }


def test_validate_and_protocol_id_return_the_canonical_content_id():
    protocol = synthetic_protocol()
    original = copy.deepcopy(protocol)
    canonical = json.dumps(
        protocol,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")
    expected = "PROT-" + hashlib.sha256(canonical).hexdigest()

    assert PROTOCOL_ID_PATTERN == r"^PROT-[0-9a-f]{64}$"
    assert validate_protocol(protocol) == expected
    assert protocol_id(protocol) == expected
    assert re.fullmatch(PROTOCOL_ID_PATTERN, expected)
    assert protocol == original

    reordered = dict(reversed(list(protocol.items())))
    assert protocol_id(reordered) == expected
    nested_reordered = copy.deepcopy(protocol)
    meeko = nested_reordered["preparation"]["meeko"]
    nested_reordered["preparation"]["meeko"] = dict(reversed(list(meeko.items())))
    assert protocol_id(nested_reordered) == expected
    changed = at(protocol, ("sampling", "seeds"), [13, 41])
    assert validate_protocol(changed) != expected


@pytest.mark.parametrize("function", [validate_protocol, protocol_id])
def test_derived_protocol_id_must_not_be_supplied_as_input(function):
    protocol = synthetic_protocol()
    protocol["protocol_id"] = validate_protocol(protocol)
    with pytest.raises(InputError) as caught:
        function(protocol)
    assert "protocol_id" in "\n".join([caught.value.message, *caught.value.details])


# --- required fields, closed vocabularies, ranges and cross-field rules ------------------------
@pytest.mark.parametrize(
    "path,field",
    [
        (("preparation",), "preparation"),
        (("preparation", "meeko"), "preparation.meeko"),
        (("sampling", "seeds"), "sampling.seeds"),
        (("tool_versions", "vina", "version"), "tool_versions.vina.version"),
        (("confirmation_source", "confirmed_by"), "confirmation_source.confirmed_by"),
    ],
)
def test_missing_required_fields_are_refused_at_their_path(path, field):
    message = details(without(synthetic_protocol(), path))
    assert f"{field}: is required" in message


@pytest.mark.parametrize("field", MEEKO_FIELDS)
def test_every_meeko_field_is_required_and_field_addressed(field):
    message = details(
        without(synthetic_protocol(), ("preparation", "meeko", field))
    )
    assert f"preparation.meeko.{field}: is required" in message


@pytest.mark.parametrize(
    "path,value,field",
    [
        (("confirmation_source", "source_type"), "verbal", "confirmation_source.source_type"),
        (("sampling", "scoring_function"), "other", "sampling.scoring_function"),
        (("sampling", "exhaustiveness"), 0, "sampling.exhaustiveness"),
        (("sampling", "num_modes"), 0, "sampling.num_modes"),
        (("sampling", "cpu"), 0, "sampling.cpu"),
        (("sampling", "energy_range_kcal_per_mol"), 0, "sampling.energy_range_kcal_per_mol"),
        (("sampling", "seeds"), [0, 37], "sampling.seeds"),
        (("sampling", "seeds"), [-1, 37], "sampling.seeds"),
        (("sampling", "seeds"), [13, 13], "sampling.seeds"),
        (("preparation", "ligand", "embedding_seeds"), [101, 101], "embedding_seeds"),
        (("preparation", "ligand", "conformer_count"), 0, "conformer_count"),
        (("preparation", "ligand", "target_ph"), 14.1, "target_ph"),
        (("preparation", "receptor", "water_policy"), "guess", "water_policy"),
        (("qc", "required_checks"), ["bond_lengths", "bond_lengths"], "qc.required_checks"),
        (("qc", "required_checks"), ["not_a_check"], "qc.required_checks"),
        (("qc", "posebusters_mode"), "other", "qc.posebusters_mode"),
        (("box", "max_side_angstrom"), 0, "box.max_side_angstrom"),
        (("box", "oversize_exhaustiveness_multiplier"), 1, "oversize_exhaustiveness_multiplier"),
        (("preparation", "meeko", "charge_model"), "am1bcc", "preparation.meeko.charge_model"),
        (("preparation", "meeko", "charge_model"), "read", "preparation.meeko.charge_model"),
        (
            ("preparation", "meeko", "charge_model"),
            "espaloma",
            "preparation.meeko.charge_model",
        ),
        (
            ("preparation", "meeko", "merge_these_atom_types"),
            ["C"],
            "preparation.meeko.merge_these_atom_types",
        ),
        (
            ("preparation", "meeko", "merge_these_atom_types"),
            ["H", "H"],
            "preparation.meeko.merge_these_atom_types",
        ),
        (
            ("preparation", "meeko", "merge_these_atom_types"),
            "H",
            "preparation.meeko.merge_these_atom_types",
        ),
        (
            ("preparation", "meeko", "hydrate"),
            "false",
            "preparation.meeko.hydrate",
        ),
        (
            ("preparation", "meeko", "flexible_amides"),
            1,
            "preparation.meeko.flexible_amides",
        ),
        (
            ("preparation", "meeko", "rigidify_bonds_smarts"),
            [""],
            "preparation.meeko.rigidify_bonds_smarts",
        ),
        (
            ("preparation", "meeko", "rigidify_bonds_indices"),
            [[0]],
            "preparation.meeko.rigidify_bonds_indices",
        ),
        (
            ("preparation", "meeko", "rigidify_bonds_indices"),
            [[-1, 1]],
            "preparation.meeko.rigidify_bonds_indices",
        ),
        (
            ("preparation", "meeko", "rigidify_bonds_indices"),
            [[0, 1, 2]],
            "preparation.meeko.rigidify_bonds_indices",
        ),
        (
            ("preparation", "meeko", "rigidify_bonds_indices"),
            [[0, True]],
            "preparation.meeko.rigidify_bonds_indices",
        ),
        (
            ("preparation", "meeko", "rigid_macrocycles"),
            "false",
            "preparation.meeko.rigid_macrocycles",
        ),
        (
            ("preparation", "meeko", "untyped_macrocycles"),
            None,
            "preparation.meeko.untyped_macrocycles",
        ),
        (("preparation", "meeko", "min_ring_size"), 2, "preparation.meeko.min_ring_size"),
        (("preparation", "meeko", "max_ring_size"), 2, "preparation.meeko.max_ring_size"),
        (
            ("preparation", "meeko", "keep_chorded_rings"),
            0,
            "preparation.meeko.keep_chorded_rings",
        ),
        (
            ("preparation", "meeko", "keep_equivalent_rings"),
            [],
            "preparation.meeko.keep_equivalent_rings",
        ),
        (
            ("preparation", "meeko", "double_bond_penalty"),
            -1,
            "preparation.meeko.double_bond_penalty",
        ),
        (
            ("preparation", "meeko", "double_bond_penalty"),
            1.5,
            "preparation.meeko.double_bond_penalty",
        ),
        (
            ("preparation", "meeko", "double_bond_penalty"),
            "50",
            "preparation.meeko.double_bond_penalty",
        ),
        (
            ("preparation", "meeko", "macrocycle_allow_A"),
            1,
            "preparation.meeko.macrocycle_allow_A",
        ),
        (
            ("preparation", "meeko", "add_index_map"),
            False,
            "preparation.meeko.add_index_map",
        ),
        (
            ("preparation", "meeko", "remove_smiles"),
            True,
            "preparation.meeko.remove_smiles",
        ),
        (
            ("preparation", "meeko", "bad_charge_ok"),
            True,
            "preparation.meeko.bad_charge_ok",
        ),
    ],
)
def test_closed_vocabularies_and_ranges_are_refused_at_their_path(path, value, field):
    message = details(at(synthetic_protocol(), path, value))
    assert field in message


@pytest.mark.parametrize(
    "field",
    [
        "score_abs",
        "pose_heavy_atom_rmsd_angstrom",
        "prepared_coordinate_angstrom",
        "pose_coordinate_angstrom",
        "receptor_output_coordinate_angstrom",
    ],
)
@pytest.mark.parametrize("value", [0, -0.01])
def test_non_positive_tolerances_are_refused_at_their_path(field, value):
    message = details(at(synthetic_protocol(), ("tolerances", field), value))
    assert f"tolerances.{field}" in message


def test_receptor_output_coordinate_tolerance_validates_and_derives_a_stable_id():
    first = synthetic_protocol()
    second = synthetic_protocol()
    assert first["tolerances"]["receptor_output_coordinate_angstrom"] == 0.0005
    assert Draft202012Validator(load_schema(SCHEMA_NAME)).is_valid(first)
    derived = validate_protocol(first)
    assert re.fullmatch(PROTOCOL_ID_PATTERN, derived)
    assert validate_protocol(second) == derived
    assert protocol_id(second) == derived


def test_missing_receptor_output_coordinate_tolerance_is_refused_at_its_path():
    message = details(
        without(
            synthetic_protocol(),
            ("tolerances", "receptor_output_coordinate_angstrom"),
        )
    )
    assert "tolerances.receptor_output_coordinate_angstrom: is required" in message


@pytest.mark.parametrize(
    "value",
    [0.001, 0.002, 0, -1, True, math.nan, math.inf, "0.0005"],
)
def test_receptor_output_coordinate_tolerance_is_refused_at_its_path(value):
    message = details(
        at(
            synthetic_protocol(),
            ("tolerances", "receptor_output_coordinate_angstrom"),
            value,
        )
    )
    assert "tolerances.receptor_output_coordinate_angstrom" in message


def test_receptor_output_coordinate_tolerance_accepts_strictly_below_one_tick():
    protocol = at(
        synthetic_protocol(),
        ("tolerances", "receptor_output_coordinate_angstrom"),
        0.0009,
    )
    derived = validate_protocol(protocol)
    assert re.fullmatch(PROTOCOL_ID_PATTERN, derived)
    assert derived != validate_protocol(synthetic_protocol())


def test_criteria_ranking_must_have_consecutive_unique_ranks_and_all_criteria():
    protocol = synthetic_protocol()
    protocol["criteria_ranking"]["order"][0]["rank"] = 2
    message = details(protocol)
    assert "criteria_ranking.order" in message
    assert "consecutive from 1" in message

    protocol = synthetic_protocol()
    order = protocol["criteria_ranking"]["order"]
    order[1]["criterion"] = order[0]["criterion"]
    message = details(protocol)
    assert "criteria_ranking.order" in message
    assert "duplicate criterion" in message
    assert "missing criterion" in message


@pytest.mark.parametrize(
    "weaker",
    ["redocking_best_sampled_heavy_atom_rmsd", "docking_score"],
)
@pytest.mark.parametrize("promoted", ["required_pose_qc", "redocking_top1_heavy_atom_rmsd"])
def test_qc_and_top1_must_rank_ahead_of_best_and_score(weaker, promoted):
    protocol = synthetic_protocol()
    order = protocol["criteria_ranking"]["order"]
    promoted_entry = next(entry for entry in order if entry["criterion"] == promoted)
    weaker_entry = next(entry for entry in order if entry["criterion"] == weaker)
    promoted_entry["criterion"], weaker_entry["criterion"] = weaker, promoted

    message = details(protocol)
    assert "criteria_ranking.order" in message
    assert weaker in message
    assert promoted in message


def test_top_k_must_fit_within_the_declared_pose_count():
    message = details(at(synthetic_protocol(), ("criteria_ranking", "top_k_pose_count"), 6))
    assert "criteria_ranking.top_k_pose_count" in message
    assert "sampling.num_modes" in message


def test_box_block_policy_with_side_over_advisory_and_nulls_is_valid():
    protocol = at(synthetic_protocol(), ("box", "max_side_angstrom"), 40.0)
    protocol = at(protocol, ("box", "oversize_policy"), "block_over_threshold")
    protocol = at(protocol, ("box", "oversize_exhaustiveness_multiplier"), None)
    protocol = at(protocol, ("box", "oversize_exhaustiveness_rounding"), None)
    assert re.fullmatch(PROTOCOL_ID_PATTERN, validate_protocol(protocol))


def test_box_policy_bindings_are_field_addressed():
    block = at(synthetic_protocol(), ("box", "oversize_policy"), "block_over_threshold")
    message = details(at(block, ("box", "oversize_exhaustiveness_rounding"), None))
    assert "box.oversize_exhaustiveness_multiplier" in message

    protocol = at(block, ("box", "oversize_exhaustiveness_multiplier"), None)
    assert "box.oversize_exhaustiveness_rounding" in details(protocol)

    message = details(
        at(synthetic_protocol(), ("box", "oversize_exhaustiveness_multiplier"), None)
    )
    assert "box.oversize_exhaustiveness_multiplier" in message

    message = details(
        at(synthetic_protocol(), ("box", "oversize_exhaustiveness_rounding"), None)
    )
    assert "box.oversize_exhaustiveness_rounding" in message

    message = details(
        at(synthetic_protocol(), ("box", "oversize_exhaustiveness_multiplier"), 1.0)
    )
    assert "box.oversize_exhaustiveness_multiplier" in message


@pytest.mark.parametrize("value", [29, 31, 30.5])
def test_advisory_threshold_is_fixed_at_30(value):
    message = details(
        at(synthetic_protocol(), ("box", "advisory_threshold_angstrom"), value)
    )
    assert "box.advisory_threshold_angstrom" in message


def test_oversize_threshold_field_is_gone():
    message = details(
        at(synthetic_protocol(), ("box", "oversize_threshold_angstrom"), 30.0)
    )
    assert "box" in message
    assert "oversize_threshold_angstrom" in message


def test_box_floor_rounding_must_increase_exhaustiveness():
    protocol = at(synthetic_protocol(), ("box", "oversize_exhaustiveness_multiplier"), 1.05)
    protocol = at(protocol, ("box", "oversize_exhaustiveness_rounding"), "floor")
    protocol = at(protocol, ("sampling", "exhaustiveness"), 8)
    message = details(protocol)
    assert "box.oversize_exhaustiveness_multiplier" in message
    assert "floor rounding gives no increase" in message

    ceiling = at(protocol, ("box", "oversize_exhaustiveness_rounding"), "ceiling")
    assert validate_protocol(ceiling)


@pytest.mark.parametrize("slot", ["native_ligand", "literature", "pocket_detection"])
def test_box_algorithms_require_padding_definition(slot):
    path = ("box", "by_site_evidence_type", slot)
    missing = without(synthetic_protocol(), (*path, "padding_definition"))
    assert f"box.by_site_evidence_type.{slot}.padding_definition" in details(missing)
    invalid = at(synthetic_protocol(), (*path, "padding_definition"), "synthetic_per_side")
    assert f"box.by_site_evidence_type.{slot}.padding_definition" in details(invalid)


def test_status_precedence_must_have_consecutive_unique_ranks_and_all_outcomes():
    protocol = synthetic_protocol()
    precedence = protocol["status_summary"]["outcome_precedence"]
    precedence[0]["rank"] = 2
    message = details(protocol)
    assert "status_summary.outcome_precedence" in message
    assert "consecutive from 1" in message

    protocol = synthetic_protocol()
    precedence = protocol["status_summary"]["outcome_precedence"]
    precedence[1]["outcome"] = precedence[0]["outcome"]
    message = details(protocol)
    assert "duplicate outcome" in message
    assert "missing outcome" in message


def test_passed_cannot_outrank_an_incomplete_outcome():
    protocol = synthetic_protocol()
    precedence = protocol["status_summary"]["outcome_precedence"]
    passed = next(entry for entry in precedence if entry["outcome"] == "passed")
    first = next(entry for entry in precedence if entry["outcome"] == "blocked")
    passed["outcome"], first["outcome"] = first["outcome"], passed["outcome"]

    message = details(protocol)
    assert "status_summary.outcome_precedence" in message
    assert "passed must be last" in message


@pytest.mark.parametrize("recorded_on", ["2000-02-30", "2001-02-29", "2000-13-01"])
def test_confirmation_date_must_be_a_real_calendar_date(recorded_on):
    protocol = at(synthetic_protocol(), ("confirmation_source", "recorded_on"), recorded_on)
    assert "confirmation_source.recorded_on" in details(protocol)


def test_conformer_count_must_equal_the_number_of_embedding_seeds():
    protocol = at(synthetic_protocol(), ("preparation", "ligand", "conformer_count"), 3)
    message = details(protocol)
    assert "preparation.ligand.conformer_count" in message
    assert "embedding_seeds" in message


def test_ligand_conditionals_reject_contradictory_values():
    protocol = at(
        synthetic_protocol(), ("preparation", "ligand", "protonation_policy"), "preserve_registered"
    )
    assert "preparation.ligand.target_ph" in details(protocol)

    protocol = at(synthetic_protocol(), ("preparation", "ligand", "target_ph"), None)
    assert "preparation.ligand.target_ph" in details(protocol)

    protocol = at(
        synthetic_protocol(),
        ("preparation", "ligand", "tautomer_policy"),
        "preserve_registered",
    )
    protocol = at(protocol, ("preparation", "ligand", "max_states_per_structure"), 2)
    assert "max_states_per_structure" in details(protocol)

    protocol = at(synthetic_protocol(), ("preparation", "ligand", "force_field_optimize"), False)
    assert "preparation.ligand.force_field" in details(protocol)

    protocol = at(synthetic_protocol(), ("preparation", "ligand", "force_field"), None)
    assert "preparation.ligand.force_field" in details(protocol)


def test_unknown_keys_and_nonfinite_python_numbers_are_refused():
    message = details(at(synthetic_protocol(), ("sampling", "mystery"), 1))
    assert "sampling" in message
    assert "mystery" in message
    protocol = at(synthetic_protocol(), ("tolerances", "score_abs"), math.nan)
    assert "tolerances.score_abs: non-finite number" in details(protocol)


def test_meeko_object_is_closed_and_has_no_implicit_fields():
    protocol = at(synthetic_protocol(), ("preparation", "meeko", "mystery"), 1)
    message = details(protocol)
    assert "preparation.meeko" in message
    assert "mystery" in message


def test_meeko_rigidify_bonds_are_parallel_and_each_pair_names_two_atoms():
    protocol = at(
        synthetic_protocol(),
        ("preparation", "meeko", "rigidify_bonds_smarts"),
        ["[#6]-[#6]"],
    )
    message = details(protocol)
    assert "preparation.meeko.rigidify_bonds_indices" in message
    assert "same length" in message

    protocol = at(
        synthetic_protocol(),
        ("preparation", "meeko", "rigidify_bonds_indices"),
        [[0, 1]],
    )
    message = details(protocol)
    assert "preparation.meeko.rigidify_bonds_indices" in message
    assert "same length" in message

    paired = at(
        synthetic_protocol(),
        ("preparation", "meeko", "rigidify_bonds_smarts"),
        ["[#6]-[#6]"],
    )
    paired = at(
        paired, ("preparation", "meeko", "rigidify_bonds_indices"), [[0, 1]]
    )
    assert re.fullmatch(PROTOCOL_ID_PATTERN, validate_protocol(paired))

    same_atom = at(
        paired, ("preparation", "meeko", "rigidify_bonds_indices"), [[0, 0]]
    )
    message = details(same_atom)
    assert "preparation.meeko.rigidify_bonds_indices.0" in message
    assert "distinct" in message


def test_meeko_rigidify_indices_may_reuse_local_pairs_for_different_smarts():
    protocol = at(
        synthetic_protocol(),
        ("preparation", "meeko", "rigidify_bonds_smarts"),
        ["[#6]-[#6]", "[#6]=[#6]"],
    )
    protocol = at(
        protocol,
        ("preparation", "meeko", "rigidify_bonds_indices"),
        [[0, 1], [0, 1]],
    )
    assert re.fullmatch(PROTOCOL_ID_PATTERN, validate_protocol(protocol))


@pytest.mark.parametrize("bad_index", [0.0, True, False, "0", None, Decimal("0")])
def test_meeko_rigidify_indices_must_be_true_python_ints(bad_index):
    protocol = at(
        synthetic_protocol(),
        ("preparation", "meeko", "rigidify_bonds_smarts"),
        ["[#6]-[#6]"],
    )
    protocol = at(
        protocol,
        ("preparation", "meeko", "rigidify_bonds_indices"),
        [[bad_index, 1]],
    )
    message = details(protocol)
    assert "preparation.meeko.rigidify_bonds_indices.0.0" in message
    assert "int" in message


def test_load_protocol_refuses_decimal_spelling_for_meeko_atom_indices(tmp_path):
    protocol = at(
        synthetic_protocol(),
        ("preparation", "meeko", "rigidify_bonds_smarts"),
        ["[#6]-[#6]"],
    )
    protocol = at(
        protocol,
        ("preparation", "meeko", "rigidify_bonds_indices"),
        [[0, 1]],
    )
    text = json.dumps(protocol)
    old = '"rigidify_bonds_indices": [[0, 1]]'
    assert old in text
    text = text.replace(old, '"rigidify_bonds_indices": [[0.0, 1]]')
    path = tmp_path / "decimal-index.json"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(InputError) as caught:
        load_protocol(path)
    message = "\n".join([caught.value.message, *caught.value.details])
    assert "preparation.meeko.rigidify_bonds_indices.0.0" in message
    assert "Python int" in message


def test_meeko_ring_size_range_must_be_ordered():
    protocol = at(synthetic_protocol(), ("preparation", "meeko", "min_ring_size"), 34)
    message = details(protocol)
    assert "preparation.meeko.min_ring_size" in message
    assert "max_ring_size" in message


# --- rule bindings (F01) ------------------------------------------------------------------------
@pytest.mark.parametrize(
    "policy_path,rule_path,policy_value",
    [
        (
            ("preparation", "receptor", "water_policy"),
            ("preparation", "receptor", "component_rules", "water"),
            "explicit_per_component",
        ),
        (
            ("preparation", "receptor", "metal_policy"),
            ("preparation", "receptor", "component_rules", "metal"),
            "explicit_per_component",
        ),
        (
            ("preparation", "receptor", "cofactor_policy"),
            ("preparation", "receptor", "component_rules", "cofactor"),
            "explicit_per_component",
        ),
        (
            ("preparation", "receptor", "other_ligand_policy"),
            ("preparation", "receptor", "component_rules", "other_ligand"),
            "explicit_per_component",
        ),
        (
            ("preparation", "receptor", "alternate_location_policy"),
            ("preparation", "receptor", "alternate_location_rule"),
            "explicit_per_residue",
        ),
        (
            ("preparation", "receptor", "missing_atom_policy"),
            ("preparation", "receptor", "missing_atom_rule"),
            "explicit_deletion_only",
        ),
        (
            ("preparation", "receptor", "modified_residue_policy"),
            ("preparation", "receptor", "modified_residue_rule"),
            "explicit_template_only",
        ),
        (
            ("preparation", "ligand", "protonation_policy"),
            ("preparation", "ligand", "protonation_rule"),
            "explicit_ph_model",
        ),
        (
            ("preparation", "ligand", "tautomer_policy"),
            ("preparation", "ligand", "tautomer_rule"),
            "enumerate_explicit",
        ),
        (
            ("preparation", "ligand", "fragment_policy"),
            ("preparation", "ligand", "fragment_selection_rule"),
            "select_explicit_fragment",
        ),
        (
            ("preparation", "ligand", "charge_difference_policy"),
            ("preparation", "ligand", "charge_difference_rule"),
            "allow_declared_difference",
        ),
    ],
)
def test_delegating_policy_requires_a_bound_rule(policy_path, rule_path, policy_value):
    protocol = at(synthetic_protocol(), policy_path, policy_value)
    protocol = at(protocol, rule_path, None)
    message = details(protocol)
    assert ".".join(rule_path) in message


@pytest.mark.parametrize("policy", ["explicit_per_residue", "locked_template_map"])
def test_receptor_protonation_rule_is_always_required(policy):
    protocol = at(
        synthetic_protocol(), ("preparation", "receptor", "protonation_policy"), policy
    )
    protocol = at(protocol, ("preparation", "receptor", "protonation_rule"), None)
    message = details(protocol)
    assert "preparation.receptor.protonation_rule" in message


def test_explicit_rule_set_with_null_target_ph_requires_a_bound_rule():
    protocol = at(
        synthetic_protocol(),
        ("preparation", "ligand", "protonation_policy"),
        "explicit_rule_set",
    )
    protocol = at(protocol, ("preparation", "ligand", "target_ph"), None)
    protocol = at(protocol, ("preparation", "ligand", "protonation_rule"), None)
    message = details(protocol)
    assert "preparation.ligand.protonation_rule" in message

    bound = at(
        protocol,
        ("preparation", "ligand", "protonation_rule"),
        rule("ligand-rule-set"),
    )
    assert validate_protocol(bound)


@pytest.mark.parametrize("slot", ["water", "metal", "cofactor", "other_ligand"])
@pytest.mark.parametrize("policy", ["remove_all", "retain_all"])
def test_self_describing_component_policy_carries_a_null_rule(slot, policy):
    protocol = at(
        synthetic_protocol(), ("preparation", "receptor", f"{slot}_policy"), policy
    )
    message = details(protocol)
    assert f"preparation.receptor.component_rules.{slot}" in message


@pytest.mark.parametrize("policy", ["highest_occupancy", "first_altloc"])
def test_self_describing_alternate_location_policy_carries_a_null_rule(policy):
    protocol = at(
        synthetic_protocol(),
        ("preparation", "receptor", "alternate_location_policy"),
        policy,
    )
    message = details(protocol)
    assert "preparation.receptor.alternate_location_rule" in message


def test_self_describing_policies_with_a_bound_rule_are_refused():
    protocol = at(
        synthetic_protocol(), ("preparation", "receptor", "missing_atom_rule"), rule("missing")
    )
    assert "preparation.receptor.missing_atom_rule" in details(protocol)

    protocol = at(
        synthetic_protocol(),
        ("preparation", "receptor", "modified_residue_rule"),
        rule("modified"),
    )
    assert "preparation.receptor.modified_residue_rule" in details(protocol)

    protocol = at(
        synthetic_protocol(),
        ("preparation", "ligand", "protonation_policy"),
        "preserve_registered",
    )
    protocol = at(protocol, ("preparation", "ligand", "target_ph"), None)
    assert "preparation.ligand.protonation_rule" in details(protocol)

    protocol = at(
        synthetic_protocol(), ("preparation", "ligand", "tautomer_rule"), rule("tautomer")
    )
    assert "preparation.ligand.tautomer_rule" in details(protocol)

    protocol = at(
        synthetic_protocol(),
        ("preparation", "ligand", "fragment_selection_rule"),
        rule("fragment"),
    )
    assert "preparation.ligand.fragment_selection_rule" in details(protocol)

    protocol = at(
        synthetic_protocol(),
        ("preparation", "ligand", "charge_difference_rule"),
        rule("charge"),
    )
    assert "preparation.ligand.charge_difference_rule" in details(protocol)


def test_component_rules_follow_each_policy_independently():
    protocol = synthetic_protocol()
    protocol["preparation"]["receptor"]["water_policy"] = "retain_all"
    protocol["preparation"]["receptor"]["component_rules"]["water"] = None
    assert validate_protocol(protocol)

    protocol["preparation"]["receptor"]["component_rules"]["metal"] = None
    message = details(protocol)
    assert "preparation.receptor.component_rules.metal" in message
    assert "preparation.receptor.component_rules.water" not in message


@pytest.mark.parametrize("rule_id", ["latest", "any", "unknown", "unspecified"])
def test_rule_reference_rejects_placeholder_ids(rule_id):
    bad = rule("placeholder")
    bad["rule_id"] = rule_id
    protocol = at(synthetic_protocol(), ("preparation", "ligand", "protonation_rule"), bad)
    message = details(protocol)
    assert "preparation.ligand.protonation_rule.rule_id" in message


@pytest.mark.parametrize("sha", ["0" * 63, "0" * 65, "A" * 64, "g" * 64])
def test_rule_reference_hash_must_be_lowercase_sha256_hex(sha):
    bad = rule("bad-hash", sha=sha)
    protocol = at(synthetic_protocol(), ("preparation", "ligand", "protonation_rule"), bad)
    message = details(protocol)
    assert "preparation.ligand.protonation_rule.content_sha256" in message


@pytest.mark.parametrize("key", ["rule_id", "rule_version", "content_sha256"])
def test_rule_reference_requires_every_key(key):
    bad = rule("incomplete")
    del bad[key]
    protocol = at(synthetic_protocol(), ("preparation", "ligand", "protonation_rule"), bad)
    message = details(protocol)
    assert f"preparation.ligand.protonation_rule.{key}: is required" in message


def test_rule_reference_is_closed():
    bad = rule("extra")
    bad["note"] = "not allowed"
    protocol = at(synthetic_protocol(), ("preparation", "ligand", "protonation_rule"), bad)
    message = details(protocol)
    assert "preparation.ligand.protonation_rule" in message
    assert "note" in message


def test_rule_reference_version_uses_the_version_label():
    bad = rule("bad-version", version="latest")
    protocol = at(synthetic_protocol(), ("preparation", "receptor", "protonation_rule"), bad)
    message = details(protocol)
    assert "preparation.receptor.protonation_rule.rule_version" in message


def test_changing_a_bound_rule_changes_protocol_id():
    base = synthetic_protocol()
    base_id = validate_protocol(base)

    changed_sha = at(
        base,
        ("preparation", "ligand", "protonation_rule", "content_sha256"),
        "1" * 64,
    )
    assert validate_protocol(changed_sha) != base_id

    changed_version = at(
        base,
        ("preparation", "receptor", "component_rules", "water", "rule_version"),
        "2000.2-synthetic",
    )
    assert validate_protocol(changed_version) != base_id

    changed_id = at(
        base,
        ("preparation", "receptor", "component_rules", "water", "rule_id"),
        "synthetic-other-water",
    )
    assert validate_protocol(changed_id) != base_id


@pytest.mark.parametrize(
    "changes",
    [
        {"charge_model": "zero"},
        {"merge_these_atom_types": ["H", "HD"]},
        {"hydrate": True},
        {"flexible_amides": True},
        {
            "rigidify_bonds_smarts": ["[#6]-[#6]"],
            "rigidify_bonds_indices": [[0, 1]],
        },
        {"rigid_macrocycles": True},
        {"untyped_macrocycles": True},
        {"min_ring_size": 8},
        {"max_ring_size": 34},
        {"keep_chorded_rings": True},
        {"keep_equivalent_rings": True},
        {"double_bond_penalty": 60},
        {"macrocycle_allow_A": True},
    ],
)
def test_changing_meeko_configuration_changes_protocol_id(changes):
    base = synthetic_protocol()
    base_id = validate_protocol(base)
    changed = copy.deepcopy(base)
    changed["preparation"]["meeko"].update(changes)
    assert validate_protocol(changed) != base_id


# --- oversize budget (F05) ----------------------------------------------------------------------
def test_oversize_budget_below_advisory_keeps_declared_exhaustiveness():
    protocol = at(synthetic_protocol(), ("sampling", "exhaustiveness"), 5)
    result = oversize_budget(protocol, 30.0)
    assert result == {
        "status": "prepared",
        "reason_code": None,
        "advisory_exceeded": False,
        "oversize_multiplier": None,
        "rounding": None,
        "effective_exhaustiveness": 5,
        "notice": None,
    }


def test_oversize_budget_above_advisory_with_increase_rounds_the_product():
    protocol = at(synthetic_protocol(), ("box", "oversize_exhaustiveness_multiplier"), 1.25)
    protocol = at(protocol, ("box", "oversize_exhaustiveness_rounding"), "floor")
    protocol = at(protocol, ("sampling", "exhaustiveness"), 10)

    assert oversize_budget(protocol, 31.0) == {
        "status": "prepared",
        "reason_code": None,
        "advisory_exceeded": True,
        "oversize_multiplier": 1.25,
        "rounding": "floor",
        "effective_exhaustiveness": 12,
        "notice": "box_side_over_advisory",
    }

    ceiling = at(protocol, ("box", "oversize_exhaustiveness_rounding"), "ceiling")
    assert oversize_budget(ceiling, 31.0) == {
        "status": "prepared",
        "reason_code": None,
        "advisory_exceeded": True,
        "oversize_multiplier": 1.25,
        "rounding": "ceiling",
        "effective_exhaustiveness": 13,
        "notice": "box_side_over_advisory",
    }


@pytest.mark.parametrize(
    "exhaustiveness,multiplier,rounding,expected",
    [
        (100, 1.13, "floor", 113),
        (25, 1.12, "ceiling", 28),
    ],
)
def test_oversize_budget_uses_exact_decimal_arithmetic(
    exhaustiveness, multiplier, rounding, expected
):
    protocol = at(synthetic_protocol(), ("sampling", "exhaustiveness"), exhaustiveness)
    protocol = at(protocol, ("box", "oversize_exhaustiveness_multiplier"), multiplier)
    protocol = at(protocol, ("box", "oversize_exhaustiveness_rounding"), rounding)
    result = oversize_budget(protocol, 31.0)
    assert result["effective_exhaustiveness"] == expected


def test_oversize_budget_aborts_when_block_policy_meets_the_advisory():
    protocol = at(synthetic_protocol(), ("box", "oversize_policy"), "block_over_threshold")
    protocol = at(protocol, ("box", "oversize_exhaustiveness_multiplier"), None)
    protocol = at(protocol, ("box", "oversize_exhaustiveness_rounding"), None)
    assert oversize_budget(protocol, 31.0) == {
        "status": "blocked",
        "reason_code": "box_oversize_blocked",
        "advisory_exceeded": True,
        "oversize_multiplier": None,
        "rounding": None,
        "effective_exhaustiveness": None,
        "notice": None,
    }
    assert oversize_budget(protocol, 30.0)["status"] == "prepared"


@pytest.mark.parametrize("policy", OVERSIZE_POLICIES)
def test_oversize_budget_blocks_above_the_hard_limit_under_every_policy(policy):
    protocol = at(synthetic_protocol(), ("box", "oversize_policy"), policy)
    if policy == "block_over_threshold":
        protocol = at(protocol, ("box", "oversize_exhaustiveness_multiplier"), None)
        protocol = at(protocol, ("box", "oversize_exhaustiveness_rounding"), None)
    assert oversize_budget(protocol, 33.0) == {
        "status": "blocked",
        "reason_code": "box_exceeds_max_side",
        "advisory_exceeded": True,
        "oversize_multiplier": None,
        "rounding": None,
        "effective_exhaustiveness": None,
        "notice": None,
    }


def test_oversize_budget_blocks_above_max_even_below_the_advisory():
    protocol = at(synthetic_protocol(), ("box", "max_side_angstrom"), 20.0)
    protocol = at(protocol, ("box", "oversize_policy"), "block_over_threshold")
    protocol = at(protocol, ("box", "oversize_exhaustiveness_multiplier"), None)
    protocol = at(protocol, ("box", "oversize_exhaustiveness_rounding"), None)
    result = oversize_budget(protocol, 25.0)
    assert result["status"] == "blocked"
    assert result["reason_code"] == "box_exceeds_max_side"
    assert result["advisory_exceeded"] is False


@pytest.mark.parametrize(
    "value",
    [0, -1, -0.1, math.nan, math.inf, -math.inf, True, False, "30", None, Decimal("30")],
)
def test_oversize_budget_rejects_invalid_largest_side(value):
    with pytest.raises(InputError) as caught:
        oversize_budget(synthetic_protocol(), value)
    message = "\n".join([caught.value.message, *caught.value.details])
    assert "largest_side_angstrom" in message


def test_oversize_budget_validates_the_protocol_first():
    invalid = at(synthetic_protocol(), ("box", "advisory_threshold_angstrom"), 31)
    with pytest.raises(InputError) as caught:
        oversize_budget(invalid, 10.0)
    message = "\n".join([caught.value.message, *caught.value.details])
    assert "box.advisory_threshold_angstrom" in message

    with pytest.raises(InputError) as caught:
        oversize_budget(invalid, -1)
    message = "\n".join([caught.value.message, *caught.value.details])
    assert "box.advisory_threshold_angstrom" in message


# --- non-JSON numeric types in Python mappings (F02) --------------------------------------------
@pytest.mark.parametrize(
    "value,expected",
    [
        (Decimal("0.1"), "numbers must be JSON integers or finite doubles; got Decimal"),
        (Fraction(1, 3), "numbers must be JSON integers or finite doubles; got Fraction"),
        (complex(1, 0), "numbers must be JSON integers or finite doubles; got complex"),
        (math.nan, "non-finite number is not valid JSON"),
        (math.inf, "non-finite number is not valid JSON"),
        (-math.inf, "non-finite number is not valid JSON"),
    ],
)
def test_validate_protocol_refuses_non_json_python_numbers_at_their_path(value, expected):
    message = details(at(synthetic_protocol(), ("tolerances", "score_abs"), value))
    assert "tolerances.score_abs" in message
    assert expected in message


# --- strict JSON loading ------------------------------------------------------------------------
def test_load_protocol_returns_the_validated_mapping_without_a_derived_id(tmp_path):
    protocol = synthetic_protocol()
    path = tmp_path / "protocol.json"
    path.write_text(json.dumps(protocol, indent=2), encoding="utf-8")
    loaded = load_protocol(path)
    assert loaded == protocol
    assert "protocol_id" not in loaded
    assert validate_protocol(loaded) == validate_protocol(protocol)


@pytest.mark.parametrize(
    "case,expected",
    [
        ("duplicate_root", "duplicate JSON key 'schema_version'"),
        ("duplicate_nested", "duplicate JSON key 'seeds'"),
        ("nan", "invalid JSON constant NaN"),
        ("infinity", "invalid JSON constant Infinity"),
        ("negative_infinity", "invalid JSON constant -Infinity"),
        ("overflow", "non-finite JSON number 1e400"),
    ],
)
def test_load_protocol_refuses_duplicate_keys_and_nonfinite_numbers(
    tmp_path, case, expected
):
    text = json.dumps(synthetic_protocol())
    if case == "duplicate_root":
        text = '{"schema_version":"1.0",' + text[1:]
    elif case == "duplicate_nested":
        text = text.replace('"seeds": [13, 37]', '"seeds": [13, 37], "seeds": [13, 37]')
    elif case == "overflow":
        text = text.replace('"score_abs": 0.125', '"score_abs": 1e400')
    else:
        replacement = {"nan": "NaN", "infinity": "Infinity", "negative_infinity": "-Infinity"}
        text = text.replace('"score_abs": 0.125', f'"score_abs": {replacement[case]}')

    path = tmp_path / f"{case}.json"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(InputError) as caught:
        load_protocol(path)
    assert "not strict JSON" in caught.value.message
    assert expected in "\n".join(caught.value.details)


def test_load_protocol_refuses_non_object_invalid_schema_and_unreadable_files(tmp_path):
    root = tmp_path / "list.json"
    root.write_text("[]", encoding="utf-8")
    with pytest.raises(InputError, match="must contain one JSON object"):
        load_protocol(root)

    invalid = at(synthetic_protocol(), ("tolerances", "score_abs"), 0)
    invalid_path = tmp_path / "invalid.json"
    invalid_path.write_text(json.dumps(invalid), encoding="utf-8")
    with pytest.raises(InputError) as caught:
        load_protocol(invalid_path)
    assert "tolerances.score_abs" in "\n".join(caught.value.details)

    missing = tmp_path / "missing.json"
    with pytest.raises(InputError, match="cannot read docking protocol"):
        load_protocol(missing)

    bad_utf8 = tmp_path / "bad-utf8.json"
    bad_utf8.write_bytes(b"\xff\xfe")
    with pytest.raises(InputError, match="is not UTF-8"):
        load_protocol(bad_utf8)


@pytest.mark.parametrize(
    "old,new,expected_path",
    [
        (
            '"target_ph": 6.8',
            '"target_ph": 14.0000000000000001',
            "preparation.ligand.target_ph",
        ),
        (
            '"padding_angstrom": 3.5',
            '"padding_angstrom": -1e-400',
            "box.by_site_evidence_type.native_ligand.padding_angstrom",
        ),
        (
            '"padding_angstrom": 3.5',
            '"padding_angstrom": 1e-400',
            "box.by_site_evidence_type.native_ligand.padding_angstrom",
        ),
        (
            '"seeds": [13, 37]',
            '"seeds": [13.0000000000000001, 37]',
            "sampling.seeds.0",
        ),
        (
            '"exhaustiveness": 3',
            '"exhaustiveness": 3.00000000000000001',
            "sampling.exhaustiveness",
        ),
        (
            '"score_abs": 0.125',
            '"score_abs": 0.12500000000000000001',
            "tolerances.score_abs",
        ),
    ],
)
def test_load_protocol_refuses_lossy_decimal_literals(tmp_path, old, new, expected_path):
    text = json.dumps(synthetic_protocol())
    assert old in text
    path = tmp_path / "lossy.json"
    path.write_text(text.replace(old, new, 1), encoding="utf-8")
    with pytest.raises(InputError) as caught:
        load_protocol(path)
    assert "not strict JSON" in caught.value.message
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert expected_path in rendered


def test_equivalent_decimal_spellings_derive_one_protocol_id(tmp_path):
    base_text = json.dumps(synthetic_protocol())
    ids = set()
    values = set()
    for index, literal in enumerate(("0.125", "0.1250", "1.25e-1")):
        text = base_text.replace(
            '"score_abs": 0.125', f'"score_abs": {literal}', 1
        )
        path = tmp_path / f"spelling-{index}.json"
        path.write_text(text, encoding="utf-8")
        loaded = load_protocol(path)
        values.add(loaded["tolerances"]["score_abs"])
        ids.add(validate_protocol(loaded))
    assert values == {0.125}
    assert ids == {validate_protocol(synthetic_protocol())}


def test_canonical_bytes_reload_to_the_same_protocol_id(tmp_path):
    protocol = synthetic_protocol()
    expected = validate_protocol(protocol)
    canonical = json.dumps(
        protocol,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    )
    path = tmp_path / "canonical.json"
    path.write_text(canonical, encoding="utf-8")
    loaded = load_protocol(path)
    assert loaded == protocol
    assert validate_protocol(loaded) == expected


def test_integer_and_decimal_spelling_are_different_documents(tmp_path):
    integer_document = synthetic_protocol()
    decimal_document = at(integer_document, ("sampling", "exhaustiveness"), 3.0)
    integer_text = json.dumps(integer_document)
    decimal_text = json.dumps(decimal_document)
    assert '"exhaustiveness": 3' in integer_text
    assert '"exhaustiveness": 3.0' in decimal_text

    integer_path = tmp_path / "integer.json"
    integer_path.write_text(integer_text, encoding="utf-8")
    decimal_path = tmp_path / "decimal.json"
    decimal_path.write_text(decimal_text, encoding="utf-8")

    integer_loaded = load_protocol(integer_path)
    decimal_loaded = load_protocol(decimal_path)
    assert type(integer_loaded["sampling"]["exhaustiveness"]) is int
    assert type(decimal_loaded["sampling"]["exhaustiveness"]) is float
    assert validate_protocol(integer_loaded) != validate_protocol(decimal_loaded)

@pytest.mark.parametrize(
    "case, expected",
    [
        (
            "seed",
            "protocol.preparation.ligand.embedding_seeds[0]: integer exceeds the finite "
            "floating-point range",
        ),
        (
            "rigidify",
            "protocol.preparation.meeko.rigidify_bonds_indices[0][0]: integer exceeds the "
            "finite floating-point range",
        ),
        ("mixed_key", "<root>: JSON object keys must be strings"),
        ("cycle", "protocol: cyclic or excessively nested document"),
    ],
)
def test_validate_protocol_refuses_unprintable_numbers_keys_and_cycles(case, expected):
    protocol = synthetic_protocol()
    if case == "seed":
        protocol["preparation"]["ligand"]["embedding_seeds"] = [10**5000]
    elif case == "rigidify":
        protocol["preparation"]["meeko"]["rigidify_bonds_indices"] = [[10**5000, 0]]
    elif case == "mixed_key":
        protocol[1] = "x"
    else:
        protocol["cycle"] = protocol
    with pytest.raises(InputError) as caught:
        validate_protocol(protocol)
    assert expected in caught.value.details


def test_load_protocol_refuses_an_unprintable_integer_from_a_file(tmp_path):
    """A JSON file may legally carry a 5000-digit integer; the strict decoder refuses it
    (Python's own digit limit) as an InputError before validation, never a ValueError."""
    raw = json.dumps(synthetic_protocol())
    assert '"embedding_seeds": [101, 202]' in raw
    path = tmp_path / "protocol.json"
    text = raw.replace(
        '"embedding_seeds": [101, 202]', f'"embedding_seeds": [{"9" * 5000}]'
    )
    path.write_text(text, encoding="utf-8")
    with pytest.raises(InputError) as caught:
        load_protocol(path)
    assert "is not strict JSON" in caught.value.message
    assert any("integer string conversion" in detail for detail in caught.value.details)
