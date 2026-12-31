"""M3.4.6.2 regression tests for permuted receptor template atom names.

These cases use synthetic frozen structures and hash-bound offline templates only.
They check ALA CA/CB swap and chained rename handling across preparation, mapping,
replay and cross-check, including merged-hydrogen owners and tamper rejection.
"""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Any

import dock_receptor_crosscheck_support as cx
import dock_receptor_mapping_support as mx
import dock_receptor_outputs_support as rx
import pytest

from rnp.docking import (
    build_receptor_mapping,
    cross_check_receptor_outputs,
    mapping_snapshot_sha256,
    prepare_receptor,
    replay_receptor_mapping,
)
from rnp.docking import receptor_crosscheck as rc
from rnp.errors import InputError

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

_SWAP = {"CA": "CB", "CB": "CA"}
_CHAINED = {"CA": "CB", "CB": "CX"}
_ALA_LABELS = ("A", "B")


def _bound_round_trip(
    root: Path,
    rename: dict[str, str],
) -> tuple[Path, dict[str, Any], Any, Any]:
    document = rx.receptor_bundle_document()
    ala = document["residue_templates"]["ALA"]
    ala["atom_name"] = [rename.get(name, name) for name in ala["atom_name"]]
    directory = rx.realistic_frozen_directory(root)
    inputs = rx.default_inputs(directory, bundle=document)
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


def _ala_source_rows(directory: Path) -> dict[tuple[str, str], int]:
    found: dict[tuple[str, str], int] = {}
    for position, row in enumerate(mx.read_atom_site_rows(directory), 1):
        atom_name = row["_atom_site.label_atom_id"]
        label = row["_atom_site.label_asym_id"]
        if (
            row["_atom_site.label_comp_id"] == "ALA"
            and label in _ALA_LABELS
            and row["_atom_site.label_seq_id"] == "1"
            and atom_name in {"CA", "CB"}
        ):
            found[(label, atom_name)] = position
    assert len(found) == 4
    return found


def _ala_merged_owners(mapping: Any) -> dict[int, list[str]]:
    owners: dict[int, list[str]] = {}
    for entry in mapping.record["hydrogen_accounting"]["merged_hydrogens"]:
        if entry["meeko_key"] == "ALA":
            owners.setdefault(entry["owner_source_row_index"], []).append(
                entry["template_atom_name"]
            )
    return {owner: sorted(names) for owner, names in owners.items()}


def _assert_permutation_round_trip(
    case: tuple[Path, dict[str, Any], Any, Any],
    rename: dict[str, str],
) -> None:
    directory, inputs, prepared, mapping = case
    source_rows = _ala_source_rows(directory)

    for label in _ALA_LABELS:
        for source_name, output_name in rename.items():
            prepared_rows = [
                row
                for row in prepared.atom_correspondence
                if row["role"] == "source_atom"
                and row["label_asym_id"] == label
                and row["comp_id"] == "ALA"
                and row["source_atom_name"] == source_name
            ]
            assert len(prepared_rows) == 1
            assert prepared_rows[0]["atom_name"] == output_name

    heavy_rows = {
        row["source_row_index"]: row
        for row in mapping.record["mappings"]
        if row["role"] == "source_heavy_atom"
    }
    for label in _ALA_LABELS:
        for source_name, output_name in rename.items():
            row = heavy_rows[source_rows[(label, source_name)]]
            assert row["source_atom_name"] == source_name
            assert row["atom_name"] == output_name
            assert row["meeko_key"] == "ALA"
            assert row["template_id"] == "ALA-T"

    owners = _ala_merged_owners(mapping)
    for label in _ALA_LABELS:
        assert owners[source_rows[(label, "CA")]] == ["HA"]
        assert owners[source_rows[(label, "CB")]] == ["HB1", "HB2", "HB3"]

    replayed = replay_receptor_mapping(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        candidate=mapping,
        **inputs,
    )
    assert replayed.record == mapping.record

    result = cross_check_receptor_outputs(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        mapping=mapping.record,
        **inputs,
    )
    assert result.status == "passed", result.problems
    assert result.record["reason_codes"] == []
    assert all(
        result.record["checks"][name]["verdict"] == "passed"
        for name in rc.CROSS_CHECK_NAMES
    )
    assert result.record["coordinates"]["verdict"] == "passed"


@pytest.fixture(scope="module")
def swapped_round_trip(tmp_path_factory) -> tuple[Path, dict[str, Any], Any, Any]:
    return _bound_round_trip(tmp_path_factory.mktemp("ala_swap"), _SWAP)


def test_ala_ca_cb_swap_round_trip(swapped_round_trip) -> None:
    _assert_permutation_round_trip(swapped_round_trip, _SWAP)


def test_ala_chained_ca_cb_rename_round_trip(tmp_path: Path) -> None:
    case = _bound_round_trip(tmp_path, _CHAINED)
    _assert_permutation_round_trip(case, _CHAINED)


def test_ala_permutation_tampering_is_blocked(swapped_round_trip) -> None:
    directory, inputs, prepared, mapping = swapped_round_trip

    bad_template_inputs = {
        **inputs,
        "template_bytes": inputs["template_bytes"] + b"\n",
    }
    blocked_prepared = prepare_receptor(directory, **bad_template_inputs)
    assert blocked_prepared.status == "blocked"
    assert "preparation_failed" in blocked_prepared.record["reason_codes"]
    assert blocked_prepared.pdb is None
    assert blocked_prepared.pdbqt is None

    blocked_mapping = build_receptor_mapping(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **bad_template_inputs,
    )
    assert blocked_mapping.status == "blocked"
    assert "template_identity_mismatch" in blocked_mapping.record["reason_codes"]
    assert blocked_mapping.record["mappings"] == []

    source_rows = _ala_source_rows(directory)
    forged = copy.deepcopy(mapping.record)
    merged_entry = next(
        entry
        for entry in forged["hydrogen_accounting"]["merged_hydrogens"]
        if entry["meeko_key"] == "ALA"
        and entry["owner_source_row_index"] == source_rows[("A", "CA")]
    )
    merged_entry["owner_source_row_index"] = source_rows[("A", "CB")]
    forged["mapping_sha256"] = mapping_snapshot_sha256(forged)

    with pytest.raises(InputError):
        replay_receptor_mapping(
            directory,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            candidate=forged,
            **inputs,
        )
    bad_owner = cross_check_receptor_outputs(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        mapping=forged,
        **inputs,
    )
    assert bad_owner.status == "failed"
    assert "hydrogen_owner_unresolved" in bad_owner.record["reason_codes"]

    # Rebind both outputs after renaming to exclude stale hashes as the reason.
    change = dict(chain="A", resnum=1, resname="ALA", atom_name=_SWAP["CA"], new_name="QX")
    tampered = dict(
        inputs,
        pdb_bytes=cx.rename_atom(prepared.pdb, **change),
        pdbqt_bytes=cx.rename_atom(prepared.pdbqt, **change),
    )
    remapped = build_receptor_mapping(directory, **tampered)
    bad_output = cross_check_receptor_outputs(
        directory, mapping=remapped.record, **tampered
    )
    assert bad_output.status == "failed"
    assert bad_output.record["checks"]["template_identity"]["verdict"] == "failed"
