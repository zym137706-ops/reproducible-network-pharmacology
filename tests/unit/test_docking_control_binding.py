"""Frozen-control source-atom binding regressions for ligand preparation and mapping.

All inputs are synthetic engineering fixtures. These checks establish provenance from the
frozen ``_chem_comp_atom`` table to the mapping builder and do not claim binding or activity.
"""

from __future__ import annotations

import copy

import pytest
from dock_ligand_support import (
    LACTATE_ATOMS,
    frozen_lactate,
    ligand_protocol,
    registered_source,
    registry_row,
)

from rnp.docking import build_atom_mapping
from rnp.docking.ligand import (
    LigandPreparation,
    prepare_conformer,
    prepare_ligand,
    resolve_ligand_state,
)
from rnp.docking.pdbqt import write_ligand_pdbqt
from rnp.errors import InputError

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

EXPECTED_SOURCE_ATOMS = tuple(
    (atom_id, symbol) for atom_id, symbol, _, _, _, _ in LACTATE_ATOMS
)


def text_of(error: BaseException) -> str:
    return "\n".join(
        [getattr(error, "message", str(error)), *getattr(error, "details", [])]
    )


def prepared_control() -> tuple[dict, LigandPreparation]:
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    preparation = prepare_ligand(
        protocol, source, embedding_seed=101, frozen_structure=frozen
    )
    assert preparation.record["status"] == "prepared"
    return protocol, preparation


def written(protocol: dict, preparation: LigandPreparation):
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "written", result.notes
    return result


def test_frozen_control_binds_ordered_component_atoms_to_state_and_preparation():
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()

    state = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    preparation = prepare_conformer(state, protocol, 101)

    assert state.control_source_atoms == EXPECTED_SOURCE_ATOMS
    assert preparation.control_source_atoms == EXPECTED_SOURCE_ATOMS
    assert preparation.verified_control_source_atoms() == EXPECTED_SOURCE_ATOMS


def test_blocked_frozen_control_still_binds_the_actual_atom_table():
    protocol = ligand_protocol()
    frozen, source = frozen_lactate(omit_bonds=True)

    state = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    preparation = prepare_ligand(
        protocol, source, embedding_seed=101, frozen_structure=frozen
    )

    assert preparation.record["status"] == "blocked"
    assert state.control_source_atoms == EXPECTED_SOURCE_ATOMS
    assert preparation.control_source_atoms == EXPECTED_SOURCE_ATOMS


def test_registered_structure_does_not_gain_a_control_binding():
    protocol = ligand_protocol()
    state = resolve_ligand_state(
        protocol, registered_source(), registry=[registry_row("CCO")]
    )
    preparation = prepare_conformer(state, protocol, 101)

    assert preparation.record["status"] == "prepared"
    assert state.control_source_atoms is None
    assert preparation.control_source_atoms is None


def test_control_mapping_accepts_the_exact_bound_source_atoms():
    protocol, preparation = prepared_control()
    result = written(protocol, preparation)

    mapping = build_atom_mapping(
        protocol, preparation, result, source_atoms=EXPECTED_SOURCE_ATOMS
    )

    heavy_ids = [
        row["source_atom_id"] for row in mapping.mapping if row["role"] == "heavy"
    ]
    assert heavy_ids == ["C1", "C2", "O1", "C3", "O2", "O3"]


def test_control_mapping_refuses_c1_c2_same_element_exchange():
    protocol, preparation = prepared_control()
    result = written(protocol, preparation)
    swapped = list(EXPECTED_SOURCE_ATOMS)
    swapped[0], swapped[1] = swapped[1], swapped[0]
    assert swapped[0] == ("C2", "C")
    assert swapped[1] == ("C1", "C")

    with pytest.raises(InputError) as caught:
        build_atom_mapping(
            protocol, preparation, result, source_atoms=tuple(swapped)
        )

    message = text_of(caught.value)
    for needle in ("source_atoms", "_chem_comp_atom", "C1", "C2"):
        assert needle in message


def test_control_mapping_refuses_an_unbound_hand_built_preparation():
    protocol, preparation = prepared_control()
    result = written(protocol, preparation)
    legacy = LigandPreparation(
        record=copy.deepcopy(preparation.record),
        files=preparation.files,
        molecule=preparation.molecule,
        notes=preparation.notes,
    )
    assert legacy.control_source_atoms is None

    with pytest.raises(InputError) as caught:
        build_atom_mapping(
            protocol, legacy, result, source_atoms=EXPECTED_SOURCE_ATOMS
        )

    message = text_of(caught.value)
    assert "control_source_atoms" in message
    assert "_chem_comp_atom" in message


def test_state_control_binding_is_snapshot_protected():
    protocol = ligand_protocol()
    frozen, source = frozen_lactate()
    state = resolve_ligand_state(protocol, source, frozen_structure=frozen)
    swapped = list(EXPECTED_SOURCE_ATOMS)
    swapped[0], swapped[1] = swapped[1], swapped[0]
    object.__setattr__(state, "control_source_atoms", tuple(swapped))

    with pytest.raises(InputError) as caught:
        prepare_conformer(state, protocol, 101)

    message = text_of(caught.value)
    assert "control_source_atoms" in message
    assert "changed after resolution" in message


def test_preparation_control_binding_is_snapshot_protected():
    protocol, preparation = prepared_control()
    result = written(protocol, preparation)
    swapped = list(EXPECTED_SOURCE_ATOMS)
    swapped[0], swapped[1] = swapped[1], swapped[0]
    object.__setattr__(preparation, "control_source_atoms", tuple(swapped))

    with pytest.raises(InputError) as caught:
        build_atom_mapping(
            protocol, preparation, result, source_atoms=EXPECTED_SOURCE_ATOMS
        )

    message = text_of(caught.value)
    assert "control_source_atoms" in message
    assert "preparation snapshot" in message


def test_replace_cannot_rebind_both_control_and_caller_table():
    from dataclasses import replace

    protocol, preparation = prepared_control()
    result = written(protocol, preparation)
    swapped = list(EXPECTED_SOURCE_ATOMS)
    swapped[0], swapped[1] = swapped[1], swapped[0]
    altered = replace(preparation, control_source_atoms=tuple(swapped))
    with pytest.raises(InputError):
        build_atom_mapping(protocol, altered, result, source_atoms=swapped)
