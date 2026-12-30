"""Regression tests for ligand state integrity and control bond parsing.

Every input is a synthetic engineering fixture. These tests do not define G11 scientific
parameters and make no claim about binding, activity or experimental validation.
"""

from __future__ import annotations

import hashlib
import os
from dataclasses import replace

import pytest
from dock_ligand_support import (
    control_source,
    default_bond_rows,
    frozen_lactate,
    lactate_cif,
    ligand_protocol,
    registered_source,
    registry_row,
)

from rnp.docking import validate_protocol
from rnp.docking.ligand import (
    FrozenStructure,
    prepare_conformer,
    resolve_ligand_state,
)
from rnp.errors import InputError


@pytest.fixture
def chem():
    try:
        import rdkit  # noqa: F401
    except ImportError:
        if os.environ.get("RNP_REQUIRE_CHEM") == "1":
            pytest.fail("RDKit is required (RNP_REQUIRE_CHEM=1) but is not installed")
        pytest.skip("RDKit is not installed (optional extra 'chem')")


def _error_text(error: BaseException) -> str:
    return "\n".join(
        [getattr(error, "message", str(error)), *getattr(error, "details", [])]
    )


def _without_bond_aromatic_flag_column(text: str) -> str:
    lines: list[str] = []
    in_bond_loop = False
    for line in text.splitlines():
        if line.startswith("_chem_comp_bond."):
            in_bond_loop = True
            if line == "_chem_comp_bond.pdbx_aromatic_flag":
                continue
            lines.append(line)
            continue
        if in_bond_loop:
            if line == "#":
                in_bond_loop = False
            else:
                fields = line.split()
                assert len(fields) == 5, line
                line = " ".join(fields[:-1])
        lines.append(line)
    return "\n".join(lines) + "\n"


def _frozen_from_text(text: str) -> tuple[FrozenStructure, dict[str, str]]:
    content = text.encode("utf-8")
    source = control_source(hashlib.sha256(content).hexdigest())
    return FrozenStructure(label="synthetic:9ZZZ.cif", content=content), source


def test_valid_registered_state_still_prepares(chem):
    protocol = ligand_protocol()
    row = registry_row("CCO", "STR0001")
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])

    preparation = prepare_conformer(state, protocol, 101)

    assert preparation.record["status"] == "prepared"
    assert preparation.record["reason_codes"] == []
    assert set(preparation.files) == {"ligand_sdf"}
    assert preparation.molecule is not None


@pytest.mark.parametrize(
    "field,replacement",
    [
        ("heavy_atom_count", 7),
        ("heavy_atom_count", 6.0),
        ("hydrogen_atom_count", 6),
        ("component_net_charge", 0),
        ("reference_stereo_status", "undefined"),
        ("start_conformer_rmsd_angstrom", 1.25),
    ],
)
def test_in_place_native_control_fact_drift_is_refused(chem, field, replacement):
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    state = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    assert state.native_control is not None
    original = state.native_control[field]
    assert original != replacement or type(original) is not type(replacement)

    state.native_control[field] = replacement

    with pytest.raises(InputError) as caught:
        prepare_conformer(state, protocol, 101)
    assert field in _error_text(caught.value)


def test_clearing_blocking_reasons_is_refused_and_real_blocked_path_is_preserved(chem):
    protocol = ligand_protocol()
    row = registry_row("CC(N)C(=O)O", "STR0001")
    state = resolve_ligand_state(protocol, registered_source(), registry=[row])
    assert state.blocking_reasons == ("stereo_unspecified",)
    assert state.molecule is not None

    blocked = prepare_conformer(state, protocol, 101)
    assert blocked.record["status"] == "blocked"
    assert blocked.record["reason_codes"] == ["stereo_unspecified"]
    assert blocked.files == {}
    assert blocked.molecule is None

    forged = replace(state, blocking_reasons=())
    with pytest.raises(InputError):
        prepare_conformer(forged, protocol, 101)


def test_copying_strict_protocol_id_onto_lenient_state_is_refused(chem):
    strict = ligand_protocol(stereo_policy="block_if_unspecified")
    lenient = ligand_protocol(stereo_policy="preserve_registered")
    row = registry_row("CC(N)C(=O)O", "STR0001")
    strict_state = resolve_ligand_state(strict, registered_source(), registry=[row])
    lenient_state = resolve_ligand_state(lenient, registered_source(), registry=[row])
    assert strict_state.blocking_reasons == ("stereo_unspecified",)
    assert lenient_state.blocking_reasons == ()
    assert lenient_state.molecule is not None

    forged = replace(
        lenient_state,
        resolved_protocol_id=validate_protocol(strict),
    )
    assert forged.resolved_protocol_id == validate_protocol(strict)

    with pytest.raises(InputError):
        prepare_conformer(forged, strict, 101)

    assert (
        prepare_conformer(lenient_state, lenient, 101).record["status"]
        == "prepared"
    )
    strict_preparation = prepare_conformer(strict_state, strict, 101)
    assert strict_preparation.record["status"] == "blocked"
    assert strict_preparation.record["reason_codes"] == ["stereo_unspecified"]


def test_valid_control_bond_aromatic_flags_prepare(chem):
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    state = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    assert state.blocking_reasons == ()

    preparation = prepare_conformer(state, protocol, 101)

    assert preparation.record["status"] == "prepared"
    assert preparation.record["reason_codes"] == []
    assert preparation.record["native_control"]["heavy_atom_count"] == 6
    assert preparation.record["native_control"]["hydrogen_atom_count"] == 5
    assert preparation.record["native_control"]["component_net_charge"] == -1
    assert preparation.record["native_control"]["reference_stereo_status"] == "defined"
    assert preparation.record["native_control"]["start_conformer_rmsd_angstrom"] > 0


@pytest.mark.parametrize(
    "mode",
    ["missing_column", "question_mark", "dot"],
)
def test_invalid_control_bond_aromatic_flag_blocks_and_names_field(chem, mode):
    protocol = ligand_protocol()
    if mode == "missing_column":
        text = _without_bond_aromatic_flag_column(lactate_cif())
        frozen, source = _frozen_from_text(text)
    else:
        bonds = default_bond_rows()
        bonds[0]["pdbx_aromatic_flag"] = "?" if mode == "question_mark" else "."
        frozen, source = frozen_lactate(bonds=bonds)

    state = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    preparation = prepare_conformer(state, protocol, 101)
    record = preparation.record

    assert record["status"] == "blocked"
    assert record["reason_codes"] == ["control_bonds_incomplete"]
    assert "pdbx_aromatic_flag" in "\n".join(preparation.notes)
    assert preparation.files == {}
    assert preparation.molecule is None
