"""Regression tests for the M3.4.6 cross-check review fixes.

Synthetic fixtures only.  These cases cover template-renamed heavy atoms, locked Meeko
AD4 types (including a dehydrogenated thiol sulfur), non-ASCII source atom identifiers
and hydrogen mapping-row declarations.
"""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import dock_receptor_mapping_support as mx
import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pytest

from rnp.config import validate_document
from rnp.docking import (
    build_receptor_mapping,
    cross_check_receptor_outputs,
    mapping_snapshot_sha256,
    prepare_receptor,
)
from rnp.docking import receptor_crosscheck as rc
from rnp.errors import InputError

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")


def _bound_setup(
    directory: Path,
    *,
    bundle: dict | None = None,
) -> tuple[dict, object]:
    document = rx.receptor_bundle_document() if bundle is None else bundle
    raw = rx.bundle_bytes(document)
    protocol, template_bytes = rx.bind_template_protocol(
        fx.residue_protocol(), document, raw
    )
    inputs, component, residue = rx.recomputed_inputs(
        directory, protocol, fx.rule_bytes(), template_bytes
    )
    assert component.status == "decided", component.problems
    assert residue.status == "decided", residue.problems
    prepared = prepare_receptor(directory, **inputs)
    assert prepared.status == "prepared", prepared.problems
    return {**inputs, "template_bytes": template_bytes}, prepared


def _reason_union(record: dict) -> set[str]:
    reasons = set(record["coordinates"]["reason_codes"])
    for name in rc.CROSS_CHECK_NAMES:
        reasons.update(record["checks"][name]["reason_codes"])
    return reasons


def _rename_atom_in_both(
    pdb_bytes: bytes,
    pdbqt_bytes: bytes,
    *,
    chain: str,
    resnum: int,
    old_name: str,
    new_name: str,
) -> tuple[bytes, bytes]:
    pdb_lines = mx.pdb_atom_lines(pdb_bytes)
    pdbqt_lines = mx.pdbqt_atom_lines(pdbqt_bytes)
    for lines, is_pdbqt in ((pdb_lines, False), (pdbqt_lines, True)):
        matches = [
            index
            for index, line in enumerate(lines)
            if line[21] == chain
            and line[22:26].strip() == str(resnum)
            and line[12:16].strip() == old_name
        ]
        assert len(matches) == 1, (chain, resnum, old_name, matches)
        index = matches[0]
        lines[index] = (
            lines[index][:12]
            + mx._atom_name_field(new_name, pdbqt=is_pdbqt)
            + lines[index][16:]
        )
    return mx.encode_pdb(pdb_lines), mx.encode_pdbqt(pdbqt_lines)


def _set_pdbqt_atom_type(
    pdbqt_bytes: bytes,
    *,
    chain: str,
    resnum: int,
    atom_name: str,
    atom_type: str,
) -> bytes:
    lines = mx.pdbqt_atom_lines(pdbqt_bytes)
    matches = [
        index
        for index, line in enumerate(lines)
        if line[21] == chain
        and line[22:26].strip() == str(resnum)
        and line[12:16].strip() == atom_name
    ]
    assert len(matches) == 1, (chain, resnum, atom_name, matches)
    index = matches[0]
    lines[index] = lines[index][:77] + f"{atom_type:<2s}"
    return mx.encode_pdbqt(lines)


def test_template_renamed_heavy_atom_maps_and_crosschecks(
    tmp_path: Path,
) -> None:
    document = rx.receptor_bundle_document()
    names = list(document["residue_templates"]["ALA"]["atom_name"])
    document["residue_templates"]["ALA"]["atom_name"] = [
        "CX" if name == "CB" else name for name in names
    ]
    directory = rx.realistic_frozen_directory(tmp_path / "renamed")
    kwargs, prepared = _bound_setup(directory, bundle=document)

    mapping = build_receptor_mapping(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **kwargs,
    )
    assert mapping.status == "mapped", mapping.problems
    renamed = [
        row
        for row in mapping.record["mappings"]
        if row["role"] == "source_heavy_atom"
        and row["label_asym_id"] == "A"
        and row["entity_seq_id"] == 1
        and row["source_atom_name"] == "CB"
    ]
    assert len(renamed) == 1
    assert renamed[0]["atom_name"] == "CX"

    result = cross_check_receptor_outputs(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        mapping=mapping.record,
        **kwargs,
    )
    validate_document(result.record, "dock_receptor_cross_check", "renamed")
    assert result.status == "passed", result.problems
    assert all(
        result.record["checks"][name]["verdict"] == "passed"
        for name in rc.CROSS_CHECK_NAMES
    )

    # Reverting the output atom to the source name must not pass the renamed template.
    bad_pdb, bad_pdbqt = _rename_atom_in_both(
        prepared.pdb,
        prepared.pdbqt,
        chain="A",
        resnum=1,
        old_name="CX",
        new_name="CB",
    )
    bad_mapping = build_receptor_mapping(
        directory,
        pdb_bytes=bad_pdb,
        pdbqt_bytes=bad_pdbqt,
        **kwargs,
    )
    bad_result = cross_check_receptor_outputs(
        directory,
        pdb_bytes=bad_pdb,
        pdbqt_bytes=bad_pdbqt,
        mapping=bad_mapping.record,
        **kwargs,
    )
    assert bad_result.status == "failed"
    assert bad_result.record["checks"]["template_identity"]["verdict"] == "failed"


def test_locked_meeko_ad4_type_is_used_for_dehydrogenated_sulfur(
    tmp_path: Path,
) -> None:
    document = rx.receptor_bundle_document()
    cys = document["residue_templates"]["CYS"]
    cys["smiles"] = "C(=O)C([H])(N[H])C([H])([H])[S-]"
    cys["atom_name"] = [name for name in cys["atom_name"] if name != "HG"]
    directory = rx.realistic_frozen_directory(tmp_path / "cys")
    kwargs, prepared = _bound_setup(directory, bundle=document)

    mapping = build_receptor_mapping(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **kwargs,
    )
    assert mapping.status == "mapped", mapping.problems
    sulfur = [
        row
        for row in mapping.record["mappings"]
        if row["role"] == "source_heavy_atom" and row["atom_name"] == "SG"
    ]
    assert len(sulfur) == 1
    assert sulfur[0]["pdbqt_atom_type"] == "S"

    result = cross_check_receptor_outputs(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        mapping=mapping.record,
        **kwargs,
    )
    assert result.status == "passed", result.problems

    bad_pdbqt = _set_pdbqt_atom_type(
        prepared.pdbqt,
        chain="A",
        resnum=4,
        atom_name="SG",
        atom_type="SA",
    )
    bad = cross_check_receptor_outputs(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=bad_pdbqt,
        mapping=mapping.record,
        **kwargs,
    )
    assert bad.status == "failed"
    assert "template_identity_mismatch" in _reason_union(bad.record)


def _replace_first_atom_site_id(directory: Path, new_id: str) -> None:
    path = fx.structure_path(directory)
    lines = path.read_text(encoding="utf-8").splitlines()
    header = next(index for index, line in enumerate(lines) if line.startswith("_atom_site."))
    tags: list[str] = []
    cursor = header
    while cursor < len(lines) and lines[cursor].startswith("_atom_site."):
        tags.append(lines[cursor])
        cursor += 1
    column = tags.index("_atom_site.id")
    parts = lines[cursor].split(" ")
    parts[column] = new_id
    lines[cursor] = " ".join(parts)
    fx.sync_structure_bytes(directory, ("\n".join(lines) + "\n").encode("utf-8"))


def test_non_ascii_source_atom_id_uses_canonical_utf8_mapping_digest(
    tmp_path: Path,
) -> None:
    directory = rx.realistic_frozen_directory(tmp_path / "nonascii")
    _replace_first_atom_site_id(directory, "Caf\u00e9")
    kwargs, prepared = _bound_setup(directory)

    mapping = build_receptor_mapping(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **kwargs,
    )
    assert mapping.status == "mapped", mapping.problems
    assert any(
        row["source_atom_id"] == "Caf\u00e9"
        for row in mapping.record["mappings"]
    )
    assert mapping.record["mapping_sha256"] == mapping_snapshot_sha256(
        mapping.record
    )

    result = cross_check_receptor_outputs(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        mapping=mapping.record,
        **kwargs,
    )
    assert result.status == "passed", result.problems

    # The old ensure_ascii=True digest must not be accepted as canonical.
    payload = {
        field: mapping.record[field]
        for field in (
            "chain_map",
            "mappings",
            "source_to_pdb",
            "source_to_pdbqt",
            "pdb_to_source",
            "pdbqt_to_source",
            "pdb_to_pdbqt",
            "hydrogen_accounting",
        )
    }
    legacy_digest = hashlib.sha256(
        json.dumps(
            payload,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=True,
            allow_nan=False,
        ).encode("utf-8")
    ).hexdigest()
    assert legacy_digest != mapping.record["mapping_sha256"]
    forged = copy.deepcopy(mapping.record)
    forged["mapping_sha256"] = legacy_digest
    validate_document(forged, "dock_receptor_atom_mapping", "legacy_digest")
    bad = cross_check_receptor_outputs(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        mapping=forged,
        **kwargs,
    )
    assert bad.status == "failed"
    assert "mapping_record_invalid" in _reason_union(bad.record)


def _hydrogen_row_index(mapping_record: dict) -> int:
    return next(
        index
        for index, row in enumerate(mapping_record["mappings"])
        if row["role"] == "template_added_hydrogen"
    )


@pytest.mark.parametrize(
    "mutator",
    [
        lambda row: row.update(source_coord={"x": 123.0, "y": -45.0, "z": 6.0}),
        lambda row: row.update(source_atom_name="ZZZZ"),
        lambda row: row.update(source_atom_id="99999"),
        lambda row: row.update(source_altloc_id="A"),
        lambda row: row.update(element="D"),
    ],
    ids=[
        "source-coord",
        "source-atom-name",
        "source-atom-id",
        "source-altloc-id",
        "element",
    ],
)
def test_forged_hydrogen_mapping_declarations_are_rejected(
    tmp_path: Path, mutator
) -> None:
    directory = rx.realistic_frozen_directory(tmp_path / "hydrogen")
    kwargs, prepared = _bound_setup(directory)
    mapping = build_receptor_mapping(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **kwargs,
    )
    assert mapping.status == "mapped", mapping.problems
    forged = copy.deepcopy(mapping.record)
    mutator(forged["mappings"][_hydrogen_row_index(forged)])
    forged["mapping_sha256"] = mapping_snapshot_sha256(forged)
    validate_document(forged, "dock_receptor_atom_mapping", "forged_hydrogen")

    result = cross_check_receptor_outputs(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        mapping=forged,
        **kwargs,
    )
    assert result.status == "failed"
    assert "hydrogen_owner_unresolved" in _reason_union(result.record)


def test_mapping_output_paths_must_be_the_fixed_contract_paths(
    tmp_path: Path,
) -> None:
    directory = rx.realistic_frozen_directory(tmp_path / "paths")
    kwargs, prepared = _bound_setup(directory)
    mapping = build_receptor_mapping(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **kwargs,
    )
    assert mapping.status == "mapped", mapping.problems
    forged = copy.deepcopy(mapping.record)
    forged["outputs"]["receptor_pdb"]["path"] = "other/receptor.pdb"
    forged["outputs"]["receptor_pdbqt"]["path"] = "other/receptor.pdbqt"
    forged["mapping_sha256"] = mapping_snapshot_sha256(forged)
    validate_document(forged, "dock_receptor_atom_mapping", "forged_paths")

    result = cross_check_receptor_outputs(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        mapping=forged,
        **kwargs,
    )
    assert result.status == "failed"
    assert "mapping_record_invalid" in _reason_union(result.record)


def test_bytes_subclass_is_rejected_like_the_mapping_builder(
    tmp_path: Path,
) -> None:
    class _Bytes(bytes):
        pass

    directory = rx.realistic_frozen_directory(tmp_path / "bytes")
    kwargs, prepared = _bound_setup(directory)
    mapping = build_receptor_mapping(
        directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **kwargs,
    )
    with pytest.raises(InputError):
        cross_check_receptor_outputs(
            directory,
            pdb_bytes=_Bytes(prepared.pdb),
            pdbqt_bytes=prepared.pdbqt,
            mapping=mapping.record,
            **kwargs,
        )
