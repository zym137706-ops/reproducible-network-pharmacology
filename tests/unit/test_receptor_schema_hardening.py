"""Synthetic M3.4.1 receptor preparation contract hardening.

These examples exercise record shape only. They use no real receptor, no G11 scientific
decision, no docking execution and no file-system preparation.
"""

from __future__ import annotations

from collections.abc import Iterator
from typing import Any

import pytest
from jsonschema.protocols import Validator
from test_dock_preparation_schemas import at, receptor_record

from rnp.config import load_schema, schema_validator

RECEPTOR = "dock_receptor_preparation"
@pytest.fixture(scope="module")
def validator() -> Validator:
    return schema_validator(load_schema(RECEPTOR))


def errors_at(
    validator: Validator, instance: dict[str, Any], path: tuple[Any, ...]
) -> Iterator[str]:
    return (
        error.message
        for error in validator.iter_errors(instance)
        if tuple(error.absolute_path) == path
    )


def blocked(
    record: dict[str, Any], reason_codes: list[str]
) -> dict[str, Any]:
    return at(at(record, ("status",), "blocked"), ("reason_codes",), reason_codes)


def test_generic_record_shape_is_distinct_from_protocol_authorization(validator: Validator) -> None:
    errors = list(validator.iter_errors(receptor_record()))
    assert errors == []


@pytest.mark.parametrize("name", ["CA", "NZ", "OXT", "SD", "SE"])
def test_missing_heavy_atom_spellings_pass(validator: Validator, name: str) -> None:
    record = at(
        receptor_record(),
        ("missing_atom_residues", 0, "missing_atoms"),
        [name],
    )
    assert validator.is_valid(record)


@pytest.mark.parametrize("name", ["H", "HA", "HB2", "1HZ"])
def test_missing_hydrogen_spellings_are_refused(
    validator: Validator, name: str
) -> None:
    record = at(
        receptor_record(),
        ("missing_atom_residues", 0, "missing_atoms"),
        [name],
    )
    assert not validator.is_valid(record)


@pytest.mark.parametrize("name", ["HG", "2HG"])
def test_metal_spellings_are_refused_as_a_documented_boundary(
    validator: Validator, name: str
) -> None:
    record = at(
        receptor_record(),
        ("missing_atom_residues", 0, "missing_atoms"),
        [name],
    )
    assert not validator.is_valid(record)


def test_missing_heavy_atom_deletion_is_refused(validator: Validator) -> None:
    record = at(
        receptor_record(),
        ("missing_atom_residues", 0, "decision"),
        "removed",
    )
    messages = list(errors_at(validator, record, ("missing_atom_residues", 0, "decision")))
    assert messages
    assert "removed" in messages[0]


def test_missing_heavy_atom_block_state_passes(validator: Validator) -> None:
    record = blocked(
        at(
            receptor_record(),
            ("missing_atom_residues", 0, "decision"),
            "blocked",
        ),
        ["missing_atom_residue_blocked"],
    )
    assert validator.is_valid(record)


def test_blank_nonstandard_template_evidence_is_refused(validator: Validator) -> None:
    record = at(
        receptor_record(),
        ("nonstandard_residue_decisions", 0, "template"),
        " ",
    )
    assert not validator.is_valid(record)


def test_blocked_record_without_a_reason_is_refused(validator: Validator) -> None:
    record = blocked(receptor_record(), [])
    assert not validator.is_valid(record)


def test_prepared_record_with_a_reason_is_refused(validator: Validator) -> None:
    record = at(receptor_record(), ("reason_codes",), ["preparation_failed"])
    assert not validator.is_valid(record)


def test_unresolved_altloc_requires_its_reason(validator: Validator) -> None:
    record = changed_altloc(receptor_record(), "unresolved", None)
    without_reason = blocked(record, [])
    with_reason = blocked(record, ["unresolved_alternate_conformer"])
    assert not validator.is_valid(without_reason)
    assert validator.is_valid(with_reason)


def changed_altloc(
    record: dict[str, Any], selection: str, selected: str | None
) -> dict[str, Any]:
    out = at(record, ("alternate_conformer_decisions", 0, "selection"), selection)
    return at(out, ("alternate_conformer_decisions", 0, "selected_altloc"), selected)


def test_prepared_record_requires_both_outputs(validator: Validator) -> None:
    for name in ("receptor_pdbqt", "receptor_pdb"):
        record = at(receptor_record(), ("outputs", name), None)
        assert not validator.is_valid(record)


@pytest.mark.parametrize(
    ("field", "decision"),
    [("water", "separated"), ("native_control", "kept")],
)
def test_invalid_component_decisions_are_refused(
    validator: Validator, field: str, decision: str
) -> None:
    record = at(
        receptor_record(),
        ("component_decisions", field, 0, "decision"),
        decision,
    )
    assert not validator.is_valid(record)


def test_blank_component_reason_is_refused(validator: Validator) -> None:
    record = at(
        receptor_record(),
        ("component_decisions", "water", 0, "reason"),
        " ",
    )
    assert not validator.is_valid(record)
