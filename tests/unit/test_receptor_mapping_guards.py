"""Regression tests for M3.4.6.2 receptor mapping guards.

Synthetic fixtures only.  The cases cover an installed-vs-declared RDKit version
mismatch after regenerating upstream candidates, and integer-valued floats in mapping
index/serial integer fields after recomputing the mapping digest.
"""

from __future__ import annotations

import copy

import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pytest

from rnp.docking import (
    build_receptor_mapping,
    cross_check_receptor_outputs,
    mapping_snapshot_sha256,
    prepare_receptor,
    replay_receptor_mapping,
)
from rnp.errors import InputError

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")


def _error_text(error: InputError) -> str:
    return "\n".join([error.message, *error.details])


@pytest.fixture(scope="module")
def baseline(tmp_path_factory):
    directory = rx.realistic_frozen_directory(
        tmp_path_factory.mktemp("receptor_mapping_guards")
    )
    inputs = rx.default_inputs(directory)
    prepared = prepare_receptor(directory, **inputs)
    assert prepared.status == "prepared", prepared.problems
    mapping = build_receptor_mapping(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **inputs,
    )
    assert mapping.status == "mapped", mapping.problems
    return directory, inputs, prepared, mapping


def test_rdkit_version_mismatch_end_to_end_raises_input_error(baseline) -> None:
    directory, inputs, prepared, mapping = baseline
    protocol = copy.deepcopy(inputs["protocol"])
    protocol["tool_versions"]["rdkit"]["version"] = "2024.09.1"
    regenerated, component, residue = rx.recomputed_inputs(
        directory,
        protocol,
        fx.rule_bytes(),
        inputs["template_bytes"],
    )
    assert component.status == "decided", component.problems
    assert residue.status == "decided", residue.problems
    kwargs = {
        **regenerated,
        "pdb_bytes": prepared.pdb,
        "pdbqt_bytes": prepared.pdbqt,
    }
    mismatched_mapping = copy.deepcopy(mapping.record)
    mismatched_mapping["protocol_id"] = component.record["protocol_id"]

    operations = (
        lambda: build_receptor_mapping(directory, **kwargs),
        lambda: replay_receptor_mapping(
            directory, candidate=mismatched_mapping, **kwargs
        ),
        lambda: cross_check_receptor_outputs(
            directory, mapping=mismatched_mapping, **kwargs
        ),
    )
    for operation in operations:
        with pytest.raises(InputError) as caught:
            operation()
        assert "tool_versions.rdkit.version" in _error_text(caught.value)


@pytest.mark.parametrize(
    "field",
    ["pdb_row_index", "pdbqt_row_index", "pdb_serial", "pdbqt_serial"],
)
def test_crosscheck_rejects_float_integer_field_with_recomputed_digest(
    baseline,
    field: str,
) -> None:
    directory, inputs, prepared, mapping = baseline
    forged = copy.deepcopy(mapping.record)
    forged["mappings"][0][field] = 1.0
    forged["mapping_sha256"] = mapping_snapshot_sha256(forged)
    assert forged["mapping_sha256"] != mapping.record["mapping_sha256"]

    with pytest.raises(InputError) as caught:
        cross_check_receptor_outputs(
            directory,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            mapping=forged,
            **inputs,
        )
    text = _error_text(caught.value)
    assert f"mappings.0.{field}" in text or f"mappings[0].{field}" in text


@pytest.mark.parametrize(
    "path",
    [
        ("mappings", 0, "source_row_index"),
        ("mappings", 0, "auth_seq_num"),
        ("mappings", 0, "entity_seq_id"),
        ("source_to_pdb", "1"),
        ("source_to_pdbqt", "1"),
        ("pdb_to_source", 0),
        ("pdbqt_to_source", 0),
        ("pdb_to_pdbqt", 0),
        ("hydrogen_accounting", "merged_hydrogens", 0, "owner_source_row_index"),
    ],
)
def test_index_type_guard_also_covers_owners_and_lookup_tables(baseline, path):
    directory, inputs, prepared, mapping = baseline
    forged = copy.deepcopy(mapping.record)
    node = forged
    for field in path[:-1]:
        node = node[field]
    node[path[-1]] = float(node[path[-1]])
    forged["mapping_sha256"] = mapping_snapshot_sha256(forged)
    with pytest.raises(InputError, match=path[0]):
        cross_check_receptor_outputs(
            directory,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            mapping=forged,
            **inputs,
        )
