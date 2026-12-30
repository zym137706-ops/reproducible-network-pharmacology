"""Regression tests for exact seed binding and value-based charge links."""

from __future__ import annotations

import copy
import json
from typing import Any

import pytest
from dock_linked_fixture import synthetic_preparation
from test_docking_protocol import synthetic_protocol

from rnp.config import validate_document
from rnp.docking import check_links, validate_protocol
from rnp.docking.protocol import load_protocol
from rnp.errors import InputError
from rnp.strict_json import decode_object


def _rendered(error: InputError) -> str:
    return "\n".join([error.message, *error.details])


def _roundtrip_json(value: Any) -> Any:
    return decode_object(
        json.dumps(value, allow_nan=False).encode("utf-8"),
        "synthetic numeric-binding fixture",
    )


@pytest.mark.parametrize(
    "seed",
    [101.0, True, False],
    ids=["integral-float", "true", "false"],
)
def test_protocol_embedding_seeds_must_be_non_bool_python_ints(seed):
    protocol = synthetic_protocol()
    protocol["preparation"]["ligand"]["embedding_seeds"][0] = seed

    with pytest.raises(InputError) as caught:
        validate_protocol(protocol)

    rendered = _rendered(caught.value)
    assert "preparation.ligand.embedding_seeds.0" in rendered
    assert "non-boolean Python int" in rendered


@pytest.mark.parametrize("literal", ["101.0", "1.01e2"])
def test_strict_json_roundtrip_keeps_float_seed_and_protocol_rejects_it(
    tmp_path, literal
):
    protocol = synthetic_protocol()
    text = json.dumps(protocol, allow_nan=False)
    needle = '"embedding_seeds": [101, 202]'
    assert needle in text
    text = text.replace(needle, f'"embedding_seeds": [{literal}, 202]', 1)

    ordinary = json.loads(text)
    value = ordinary["preparation"]["ligand"]["embedding_seeds"][0]
    assert value == 101.0
    assert type(value) is float

    path = tmp_path / "protocol.json"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(InputError) as caught:
        load_protocol(path)

    rendered = _rendered(caught.value)
    assert "preparation.ligand.embedding_seeds.0" in rendered
    assert "float 101.0" in rendered


@pytest.mark.parametrize(
    "index,literal,identity",
    [
        (0, "101.0", "ligand[STR0001|"),
        (0, "1.01e2", "ligand[STR0001|"),
        (1, "202.0", "ligand[frozen_control:9ZZZ:LIG:L|"),
        (1, "2.02e2", "ligand[frozen_control:9ZZZ:LIG:L|"),
    ],
    ids=[
        "candidate-decimal",
        "candidate-scientific",
        "control-decimal",
        "control-scientific",
    ],
)
def test_candidate_and_frozen_control_float_embedding_seed_is_refused(
    index, literal, identity
):
    protocol, records, _ = synthetic_preparation()
    records["dock_ligand_preparation"][index]["embedding_seed"] = json.loads(literal)
    roundtripped = _roundtrip_json(records)
    seed = roundtripped["dock_ligand_preparation"][index]["embedding_seed"]
    assert type(seed) is float

    with pytest.raises(InputError) as caught:
        check_links(protocol, roundtripped)

    assert caught.value.message == "docking preparation records are not consistently linked"
    matches = [
        detail
        for detail in caught.value.details
        if detail.startswith(identity)
        and ": embedding_seed:" in detail
        and "non-boolean Python int" in detail
    ]
    assert len(matches) == 1
    assert f"float {seed!r}" in matches[0]


@pytest.mark.parametrize(
    "index,reference_path",
    [
        (0, ("source_structure", "net_charge")),
        (1, ("native_control", "component_net_charge")),
    ],
    ids=["candidate", "frozen-control"],
)
@pytest.mark.parametrize(
    "net_charge,reference,expected_pass",
    [
        (1.0, 0, False),
        (0, 1.0, False),
        (0.0, 0, True),
        (0, 0.0, True),
    ],
    ids=[
        "float-record-nonzero",
        "float-reference-nonzero",
        "float-zero-record",
        "float-zero-reference",
    ],
)
def test_candidate_and_frozen_control_charges_compare_by_value(
    index, reference_path, net_charge, reference, expected_pass
):
    protocol, records, _ = synthetic_preparation()
    roundtripped = _roundtrip_json(records)
    ligand = roundtripped["dock_ligand_preparation"][index]
    ligand["net_charge"] = net_charge
    node = ligand
    for key in reference_path[:-1]:
        node = node[key]
    node[reference_path[-1]] = reference
    validate_document(ligand, "dock_ligand_preparation", f"ligand[{index}]")

    if expected_pass:
        check_links(protocol, roundtripped)
        return

    with pytest.raises(InputError) as caught:
        check_links(protocol, roundtripped)
    origin = ".".join(reference_path)
    assert any(
        ": net_charge:" in detail
        and f"{origin}={reference!r}" in detail
        for detail in caught.value.details
    )


def _blocked_candidate_null_seed(records):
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
    return candidate


def _blocked_control_null_seed(records):
    control = copy.deepcopy(records["dock_ligand_preparation"][1])
    control.update(
        {
            "status": "blocked",
            "reason_codes": ["control_bonds_incomplete"],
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
            "native_control": {
                "heavy_atom_count": None,
                "hydrogen_atom_count": None,
                "component_net_charge": None,
                "reference_stereo_status": "not_assessed",
                "start_conformer_rmsd_angstrom": None,
            },
        }
    )
    return control


def test_candidate_blocked_record_keeps_null_seed_semantics():
    protocol, records, _ = synthetic_preparation()
    candidate = _blocked_candidate_null_seed(records)
    validate_document(candidate, "dock_ligand_preparation", "candidate")

    check_links(protocol, {"dock_ligand_preparation": [candidate]})


def test_frozen_control_blocked_record_keeps_null_seed_semantics():
    protocol, records, _ = synthetic_preparation()
    control = _blocked_control_null_seed(records)
    validate_document(control, "dock_ligand_preparation", "control")

    check_links(
        protocol,
        {
            "dock_receptor_preparation": records["dock_receptor_preparation"],
            "dock_ligand_preparation": [control],
        },
    )
