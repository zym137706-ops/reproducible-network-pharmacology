"""Schema contract tests for the M3.4.5 offline receptor template bundle.

The examples here are synthetic and need no Meeko or RDKit installation.  They exercise the
closed ``dock_receptor_template`` schema and the ``receptor_template_rule`` binding slot of
the docking protocol only; runtime Meeko preparation is tested elsewhere.
"""

from __future__ import annotations

import copy

import pytest
from dock_receptor_outputs_support import sample_bundle_document
from test_docking_protocol import synthetic_protocol

from rnp.config import load_schema, validate_document
from rnp.docking.protocol import validate_protocol
from rnp.errors import ConfigError, InputError

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
SCHEMA = "dock_receptor_template"
REQUIRED_TOP_LEVEL = (
    "schema_version",
    "rule_id",
    "rule_version",
    "meeko_version",
    "mk_prep",
    "template_map",
    "comp_id_templates",
    "residue_templates",
    "padders",
)
VALID_TEMPLATE_REF = {
    "rule_id": "synthetic-receptor-template",
    "rule_version": "2000.1-synthetic",
    "content_sha256": "a" * 64,
}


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


BAD_BUNDLES = [
    # top-level shape
    ("missing-schema-version", drop_at(("schema_version",))),
    ("missing-rule-id", drop_at(("rule_id",))),
    ("missing-rule-version", drop_at(("rule_version",))),
    ("missing-meeko-version", drop_at(("meeko_version",))),
    ("missing-mk-prep", drop_at(("mk_prep",))),
    ("missing-template-map", drop_at(("template_map",))),
    ("missing-comp-id-templates", drop_at(("comp_id_templates",))),
    ("missing-residue-templates", drop_at(("residue_templates",))),
    ("missing-padders", drop_at(("padders",))),
    ("extra-top-level-key", set_at(("unexpected",), 1)),
    ("wrong-schema-version", set_at(("schema_version",), "2.0")),
    ("non-string-schema-version", set_at(("schema_version",), 1.0)),
    # rule identity
    ("rule-id-bad-charset", set_at(("rule_id",), "bad id!")),
    ("rule-id-placeholder-latest", set_at(("rule_id",), "latest")),
    ("rule-id-placeholder-unspecified", set_at(("rule_id",), "unspecified")),
    ("rule-id-too-long", set_at(("rule_id",), "a" * 65)),
    ("rule-id-empty", set_at(("rule_id",), "")),
    ("rule-id-non-string", set_at(("rule_id",), 7)),
    ("rule-version-bad-charset", set_at(("rule_version",), "bad version")),
    ("rule-version-placeholder-any", set_at(("rule_version",), "any")),
    ("rule-version-placeholder-unknown", set_at(("rule_version",), "unknown")),
    ("rule-version-too-long", set_at(("rule_version",), "v" * 65)),
    # meeko version
    ("meeko-version-0-8-0", set_at(("meeko_version",), "0.8.0")),
    ("meeko-version-0-9", set_at(("meeko_version",), "0.9")),
    ("meeko-version-non-string", set_at(("meeko_version",), 0.9)),
    # mk_prep
    ("mk-prep-missing-merge", drop_at(("mk_prep", "merge_these_atom_types"))),
    ("mk-prep-missing-charge-model", drop_at(("mk_prep", "charge_model"))),
    ("mk-prep-missing-compute-charges", drop_at(("mk_prep", "compute_charges"))),
    ("mk-prep-extra-key", set_at(("mk_prep", "hydrate"), False)),
    ("mk-prep-compute-charges-false", set_at(("mk_prep", "compute_charges"), False)),
    ("mk-prep-compute-charges-string", set_at(("mk_prep", "compute_charges"), "true")),
    ("mk-prep-charge-model-invalid", set_at(("mk_prep", "charge_model"), "read")),
    ("mk-prep-merge-invalid-atom-type", set_at(("mk_prep", "merge_these_atom_types"), ["OA"])),
    (
        "mk-prep-merge-duplicate-items",
        set_at(("mk_prep", "merge_these_atom_types"), ["H", "H"]),
    ),
    (
        "mk-prep-merge-too-many-items",
        set_at(("mk_prep", "merge_these_atom_types"), ["H", "HD", "H"]),
    ),
    ("mk-prep-merge-not-array", set_at(("mk_prep", "merge_these_atom_types"), "H")),
    # template_map
    ("template-map-not-array", set_at(("template_map",), {"ALA-T": "ALA"})),
    ("template-map-entry-extra-key", set_at(("template_map", 0, "note"), "x")),
    ("template-map-entry-missing-meeko-key", drop_at(("template_map", 0, "meeko_key"))),
    ("template-map-entry-missing-template-id", drop_at(("template_map", 0, "template_id"))),
    ("template-map-bad-meeko-key-charset", set_at(("template_map", 0, "meeko_key"), "bad key")),
    ("template-map-bad-meeko-key-too-long", set_at(("template_map", 0, "meeko_key"), "TOOLONGKEY")),
    ("template-map-empty-meeko-key", set_at(("template_map", 0, "meeko_key"), "")),
    ("template-map-empty-template-id", set_at(("template_map", 0, "template_id"), "")),
    (
        "template-map-bad-template-id-charset",
        set_at(("template_map", 0, "template_id"), "SER-T!"),
    ),
    ("template-map-template-id-too-long", set_at(("template_map", 0, "template_id"), "T" * 65)),
    # comp_id_templates
    ("comp-id-templates-not-array", set_at(("comp_id_templates",), {"XXA": "XXA"})),
    ("comp-id-entry-extra-key", set_at(("comp_id_templates", 0, "note"), "x")),
    ("comp-id-entry-missing-meeko-key", drop_at(("comp_id_templates", 0, "meeko_key"))),
    ("comp-id-entry-missing-comp-id", drop_at(("comp_id_templates", 0, "comp_id"))),
    ("comp-id-too-long", set_at(("comp_id_templates", 0, "comp_id"), "TOOLONGCOMPID")),
    ("comp-id-bad-charset", set_at(("comp_id_templates", 0, "comp_id"), "AB-CD")),
    ("comp-id-empty", set_at(("comp_id_templates", 0, "comp_id"), "")),
    ("comp-id-bad-meeko-key", set_at(("comp_id_templates", 0, "meeko_key"), "bad key")),
    # residue_templates
    ("residue-templates-empty", set_at(("residue_templates",), {})),
    ("residue-templates-not-object", set_at(("residue_templates",), [])),
    ("residue-template-extra-key", set_at(("residue_templates", "XXA", "note"), "x")),
    ("residue-template-missing-smiles", drop_at(("residue_templates", "XXA", "smiles"))),
    ("residue-template-empty-smiles", set_at(("residue_templates", "XXA", "smiles"), "")),
    ("residue-template-non-string-smiles", set_at(("residue_templates", "XXA", "smiles"), 5)),
    ("residue-template-missing-atom-name", drop_at(("residue_templates", "XXA", "atom_name"))),
    ("residue-template-empty-atom-name", set_at(("residue_templates", "XXA", "atom_name"), [])),
    (
        "residue-template-duplicate-atom-name",
        set_at(("residue_templates", "XXA", "atom_name"), ["CA", "CB", "CA"]),
    ),
    (
        "residue-template-atom-name-too-long",
        set_at(("residue_templates", "XXA", "atom_name"), ["TOOLONG"]),
    ),
    (
        "residue-template-atom-name-bad-charset",
        set_at(("residue_templates", "XXA", "atom_name"), ["bad name"]),
    ),
    (
        "residue-template-atom-name-non-string",
        set_at(("residue_templates", "XXA", "atom_name"), [1]),
    ),
    ("residue-template-missing-link-labels", drop_at(("residue_templates", "XXA", "link_labels"))),
    (
        "residue-template-link-labels-not-object",
        set_at(("residue_templates", "XXA", "link_labels"), []),
    ),
    (
        "residue-template-link-labels-non-string-value",
        set_at(("residue_templates", "XXA", "link_labels"), {"0": 1}),
    ),
    # padders
    ("padders-empty", set_at(("padders",), {})),
    ("padders-not-object", set_at(("padders",), [])),
    ("padder-not-object", set_at(("padders", "N-term"), "padder")),
    ("padder-extra-key", set_at(("padders", "N-term", "note"), "x")),
    ("padder-missing-rxn-smarts", drop_at(("padders", "N-term", "rxn_smarts"))),
    ("padder-empty-rxn-smarts", set_at(("padders", "N-term", "rxn_smarts"), "")),
    (
        "padder-missing-adjacent-res-smarts",
        drop_at(("padders", "N-term", "adjacent_res_smarts")),
    ),
    (
        "padder-empty-adjacent-res-smarts",
        set_at(("padders", "N-term", "adjacent_res_smarts"), ""),
    ),
    ("padder-missing-auto-blunt", drop_at(("padders", "N-term", "auto_blunt"))),
    ("padder-auto-blunt-string", set_at(("padders", "N-term", "auto_blunt"), "yes")),
    ("padder-auto-blunt-integer", set_at(("padders", "N-term", "auto_blunt"), 1)),
    ("padder-auto-blunt-null", set_at(("padders", "N-term", "auto_blunt"), None)),
]


def test_schema_is_closed_and_documents_bundle_shape():
    schema = load_schema(SCHEMA)
    assert schema["$id"] == f"{BASE_ID}{SCHEMA}.schema.json"
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert tuple(schema["required"]) == REQUIRED_TOP_LEVEL
    assert tuple(schema["properties"]) == REQUIRED_TOP_LEVEL
    assert schema["properties"]["meeko_version"] == {"const": "0.9.0"}
    assert set(schema["$defs"]) == {
        "version_label",
        "meeko_template",
        "padder",
    }


def test_sample_bundle_document_validates():
    validate_document(sample_bundle_document(), SCHEMA, "bundle")


def test_sample_bundle_document_is_a_fresh_copy_each_call():
    first = sample_bundle_document()
    first["rule_id"] = "mutated"
    first["padders"]["N-term"]["auto_blunt"] = False
    second = sample_bundle_document()
    assert second["rule_id"] == "synthetic-receptor-template"
    assert second["padders"]["N-term"]["auto_blunt"] is True


def test_bundle_copy_with_extra_template_and_padder_validates():
    document = sample_bundle_document()
    document["template_map"].append({"template_id": "XXB-T", "meeko_key": "XXB"})
    document["comp_id_templates"].append({"comp_id": "XXB", "meeko_key": "XXB"})
    document["residue_templates"]["XXB"] = {
        "smiles": "C([H])([H])O[H]",
        "atom_name": ["C1", "HC11", "HC12", "O1", "HO1"],
        "link_labels": {"0": "C-term", "3": "N-term"},
    }
    document["padders"]["dissulfide"] = {
        "rxn_smarts": "[C:1][S:2]>>[C:1][S:2][S:11][C:12]",
        "adjacent_res_smarts": "[S:11][C:12]",
        "auto_blunt": False,
    }
    validate_document(document, SCHEMA, "bundle")


def test_bundle_optional_empty_maps_are_allowed():
    document = sample_bundle_document()
    document["template_map"] = []
    document["comp_id_templates"] = []
    validate_document(document, SCHEMA, "bundle")


def test_duplicate_rows_with_different_meeko_keys_pass_the_schema():
    """Schema ``uniqueItems`` is per whole row; duplicate IDs are a runtime check."""
    template_doc = sample_bundle_document()
    template_doc["template_map"].append({"template_id": "XXA-T", "meeko_key": "XXB"})
    validate_document(template_doc, SCHEMA, "bundle")
    comp_doc = sample_bundle_document()
    comp_doc["comp_id_templates"].append({"comp_id": "XXA", "meeko_key": "XXB"})
    validate_document(comp_doc, SCHEMA, "bundle")


@pytest.mark.parametrize(
    "name, mutate",
    BAD_BUNDLES,
    ids=[name for name, _ in BAD_BUNDLES],
)
def test_invalid_bundle_documents_are_refused(name, mutate):
    document = mutate(sample_bundle_document())
    with pytest.raises(ConfigError) as caught:
        validate_document(document, SCHEMA, "bundle")
    assert caught.value.details


def test_compute_charges_error_names_the_field_path():
    document = at(sample_bundle_document(), ("mk_prep", "compute_charges"), False)
    with pytest.raises(ConfigError) as caught:
        validate_document(document, SCHEMA, "bundle")
    assert any("mk_prep.compute_charges" in detail for detail in caught.value.details)


def test_padder_auto_blunt_error_names_the_field_path():
    document = at(sample_bundle_document(), ("padders", "N-term", "auto_blunt"), "yes")
    with pytest.raises(ConfigError) as caught:
        validate_document(document, SCHEMA, "bundle")
    assert any("padders.N-term.auto_blunt" in detail for detail in caught.value.details)


def test_residue_template_atom_name_error_names_the_field_path():
    document = at(sample_bundle_document(), ("residue_templates", "XXA", "atom_name"), [])
    with pytest.raises(ConfigError) as caught:
        validate_document(document, SCHEMA, "bundle")
    assert any("residue_templates.XXA.atom_name" in detail for detail in caught.value.details)


def test_strict_validate_document_reports_oversized_number_in_bundle():
    document = sample_bundle_document()
    document["mk_prep"]["unexpected_number"] = 10**400
    with pytest.raises(ConfigError):
        validate_document(document, SCHEMA, "bundle")


# --- Protocol binding slot -------------------------------------------------------------


def protocol_with_template_ref(value) -> dict:
    protocol = synthetic_protocol()
    protocol["preparation"]["receptor"]["receptor_template_rule"] = copy.deepcopy(value)
    return protocol


def test_synthetic_protocol_has_null_receptor_template_rule_and_validates():
    protocol = synthetic_protocol()
    assert protocol["preparation"]["receptor"]["receptor_template_rule"] is None
    identity = validate_protocol(protocol)
    assert identity.startswith("PROT-")
    assert len(identity) == 69


def test_valid_receptor_template_rule_is_accepted_and_changes_protocol_id():
    unbound = synthetic_protocol()
    bound = protocol_with_template_ref(VALID_TEMPLATE_REF)
    unbound_id = validate_protocol(unbound)
    bound_id = validate_protocol(bound)
    assert bound_id != unbound_id
    assert bound_id.startswith("PROT-")
    assert len(bound_id) == 69


def test_receptor_template_rule_is_required_by_protocol_schema():
    schema = load_schema("docking_protocol")
    receptor = schema["properties"]["preparation"]["properties"]["receptor"]
    assert "receptor_template_rule" in receptor["required"]
    assert receptor["properties"]["receptor_template_rule"] == {
        "$ref": "#/$defs/nullable_rule_reference"
    }
    protocol = synthetic_protocol()
    del protocol["preparation"]["receptor"]["receptor_template_rule"]
    with pytest.raises(InputError) as caught:
        validate_protocol(protocol)
    assert any("receptor_template_rule" in detail for detail in caught.value.details)


BAD_TEMPLATE_REFS = [
    ("missing-content-sha256", {"rule_id": "r", "rule_version": "1.0"}),
    ("missing-rule-id", {"rule_version": "1.0", "content_sha256": "a" * 64}),
    ("missing-rule-version", {"rule_id": "r", "content_sha256": "a" * 64}),
    ("extra-key", {**VALID_TEMPLATE_REF, "extra": "x"}),
    ("uppercase-sha", {**VALID_TEMPLATE_REF, "content_sha256": "A" * 64}),
    ("short-sha", {**VALID_TEMPLATE_REF, "content_sha256": "a" * 63}),
    ("placeholder-rule-id", {**VALID_TEMPLATE_REF, "rule_id": "latest"}),
    ("placeholder-rule-version", {**VALID_TEMPLATE_REF, "rule_version": "unspecified"}),
    ("non-string-rule-id", {**VALID_TEMPLATE_REF, "rule_id": 7}),
    ("empty-rule-version", {**VALID_TEMPLATE_REF, "rule_version": ""}),
    ("string-instead-of-object", "synthetic-receptor-template"),
    ("list-instead-of-object", []),
]


@pytest.mark.parametrize(
    "name, value",
    BAD_TEMPLATE_REFS,
    ids=[name for name, _ in BAD_TEMPLATE_REFS],
)
def test_invalid_receptor_template_rule_is_refused(name, value):
    protocol = protocol_with_template_ref(value)
    with pytest.raises(InputError) as caught:
        validate_protocol(protocol)
    text = "\n".join([caught.value.message, *caught.value.details])
    assert "receptor_template_rule" in text
