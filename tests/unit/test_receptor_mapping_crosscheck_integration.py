"""Cross-module integration and adversarial oracle tests for M3.4.6.

These tests intentionally treat ``build_receptor_mapping`` and
``cross_check_receptor_outputs`` as separate black boxes written to the shared
schema contracts: every scenario runs one through the other on exact output
bytes and independently checks the resulting records against the frozen mmCIF
and the bound offline template bundle.  Synthetic fixtures only; no network, no
disk writes from the libraries, and no G11 or binding claims.
"""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
from typing import Any

import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pytest

from rnp.config import load_schema, validate_document
from rnp.docking import (
    CROSS_CHECK_NAMES,
    RECEPTOR_CROSS_CHECK_REASON_CODES,
    RECEPTOR_MAPPING_REASON_CODES,
    build_receptor_mapping,
    cross_check_receptor_outputs,
    mapping_snapshot_sha256,
    prepare_receptor,
    replay_receptor_mapping,
)
from rnp.docking._receptor_io import parse_pdb_atoms, parse_rigid_pdbqt_atoms
from rnp.errors import InputError, as_json_error
from rnp.receptors.mmcif import read_mmcf

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

_MERGE_CASES = [
    (["H"], 79),
    ([], 126),
    (["H", "HD"], 65),
    (["HD"], 112),
]


def _bound_setup(
    directory: Path,
    *,
    merge: list[str] | None = None,
) -> tuple[dict[str, Any], Any]:
    bundle = rx.receptor_bundle_document()
    if merge is not None:
        bundle["mk_prep"]["merge_these_atom_types"] = list(merge)
    raw = rx.bundle_bytes(bundle)
    protocol, template_bytes = rx.bind_template_protocol(
        fx.residue_protocol(), bundle, raw
    )
    inputs, component, residue = rx.recomputed_inputs(
        directory, protocol, fx.rule_bytes(), template_bytes
    )
    assert component.status == "decided", component.problems
    assert residue.status == "decided", residue.problems
    prep = prepare_receptor(directory, **inputs)
    assert prep.status == "prepared", prep.problems
    return {**inputs, "template_bytes": template_bytes}, prep


def _run_chain(directory: Path, kwargs: dict[str, Any], pdb: bytes, pdbqt: bytes):
    mapping = build_receptor_mapping(
        directory, pdb_bytes=pdb, pdbqt_bytes=pdbqt, **kwargs
    )
    cross = cross_check_receptor_outputs(
        directory,
        pdb_bytes=pdb,
        pdbqt_bytes=pdbqt,
        mapping=mapping.record,
        **kwargs,
    )
    return mapping, cross


def test_public_constants_and_schemas_agree() -> None:
    mapping_schema = load_schema("dock_receptor_atom_mapping")
    cross_schema = load_schema("dock_receptor_cross_check")
    assert RECEPTOR_MAPPING_REASON_CODES == tuple(
        mapping_schema["$defs"]["reason_code"]["enum"]
    )
    assert RECEPTOR_CROSS_CHECK_REASON_CODES == tuple(
        cross_schema["$defs"]["reason_code"]["enum"]
    )
    assert CROSS_CHECK_NAMES == tuple(
        cross_schema["properties"]["checks"]["required"]
    )


@pytest.mark.parametrize(("merge", "expected_rows"), _MERGE_CASES)
def test_real_mapping_feeds_real_crosscheck_all_merge_policies(
    tmp_path: Path, merge: list[str], expected_rows: int
) -> None:
    directory = rx.realistic_frozen_directory(
        tmp_path / ("merge" + "".join(merge) + str(len(merge)))
    )
    kwargs, prep = _bound_setup(directory, merge=merge)
    pdb_rows = parse_pdb_atoms(prep.pdb.decode("ascii"))
    pdbqt_rows = parse_rigid_pdbqt_atoms(prep.pdbqt.decode("ascii"))
    assert len(pdb_rows) == expected_rows
    assert len(pdbqt_rows) == expected_rows

    mapping, cross = _run_chain(directory, kwargs, prep.pdb, prep.pdbqt)
    assert mapping.status == "mapped", mapping.problems
    assert cross.status == "passed", cross.problems
    assert cross.problems == ()
    assert cross.record["reason_codes"] == []
    assert all(
        cross.record["checks"][name]["verdict"] == "passed"
        for name in CROSS_CHECK_NAMES
    )
    validate_document(
        mapping.record, "dock_receptor_atom_mapping", "integration mapping"
    )
    validate_document(
        cross.record, "dock_receptor_cross_check", "integration cross-check"
    )
    assert cross.record["mapping_sha256"] == mapping.record["mapping_sha256"]
    assert mapping.record["atom_counts"]["pdb_rows"] == expected_rows
    assert mapping.record["atom_counts"]["mapped_source_heavy_atoms"] == 65


def test_mapping_independently_recovers_exact_source_rows_and_coords(
    tmp_path: Path,
) -> None:
    """Independent oracle: source_row_index and source_coord match raw atom_site rows."""
    directory = rx.realistic_frozen_directory(tmp_path / "oracle")
    kwargs, prep = _bound_setup(directory)
    mapping = build_receptor_mapping(
        directory, pdb_bytes=prep.pdb, pdbqt_bytes=prep.pdbqt, **kwargs
    )
    assert mapping.status == "mapped", mapping.problems
    record = mapping.record

    block = read_mmcf(
        (directory / "structure" / "model.cif").read_text("utf-8")
        if (directory / "structure" / "model.cif").exists()
        else _find_structure_file(directory),
        {
            "atom_site": (
                "id",
                "label_atom_id",
                "label_asym_id",
                "label_seq_id",
                "auth_asym_id",
                "auth_seq_id",
                "pdbx_pdb_ins_code",
                "label_alt_id",
                "label_comp_id",
                "type_symbol",
                "cartn_x",
                "cartn_y",
                "cartn_z",
            )
        },
    )
    raw_rows = block.rows("atom_site")
    pdb_rows = parse_pdb_atoms(prep.pdb.decode("ascii"))
    pdbqt_rows = parse_rigid_pdbqt_atoms(prep.pdbqt.decode("ascii"))
    assert record["source_to_pdb"].keys() == record["source_to_pdbqt"].keys()
    assert len(record["source_to_pdb"]) == 65

    for row in record["mappings"]:
        if row["role"] != "source_heavy_atom":
            continue
        idx = row["source_row_index"]
        src = raw_rows[idx - 1]
        # Raw mmCIF row identity must agree with the mapped row's identity.
        assert src["label_atom_id"] == row["source_atom_name"]
        assert src["label_asym_id"] == row["label_asym_id"]
        assert src["label_comp_id"] == row["comp_id"]
        assert row["source_altloc_id"] == _clean_alt_test(src.get("label_alt_id"))
        for axis, tag in (("x", "cartn_x"), ("y", "cartn_y"), ("z", "cartn_z")):
            assert abs(row["source_coord"][axis] - float(src[tag])) < 1e-12
        # Forward/reverse indices point at the same serial in the re-parsed bytes.
        skey = str(idx)
        pserial = record["source_to_pdb"][skey]
        qserial = record["source_to_pdbqt"][skey]
        assert record["pdb_to_source"][pserial - 1] == idx
        assert record["pdbqt_to_source"][qserial - 1] == idx
        assert pdb_rows[pserial - 1].serial == pserial
        assert pdbqt_rows[qserial - 1].serial == qserial
        assert record["pdb_to_pdbqt"][pserial - 1] == qserial

    # Chain map is bijective in both directions.
    cm = record["chain_map"]
    assert len({c["label_asym_id"] for c in cm}) == len(cm)
    assert len({c["output_chain"] for c in cm}) == len(cm)


def _clean_alt_test(value: Any) -> str:
    if value in (None, ".", "?"):
        return ""
    return str(value).strip()


def _find_structure_file(directory: Path) -> str:
    for candidate in sorted(directory.rglob("*.cif")):
        if candidate.is_file():
            return candidate.read_text("utf-8")
    raise AssertionError(f"no .cif file found under {directory}")


def _pdb_renumber(lines: list[str], end: bool = True) -> bytes:
    out = []
    n = 0
    for line in lines:
        if line == "END" or line == "":
            continue
        n += 1
        out.append(line[:6] + f"{n:5d}" + line[11:])
    text = "\n".join(out) + ("\nEND\n" if end else "\n")
    return text.encode("ascii")


def _pdbqt_renumber(lines: list[str]) -> bytes:
    out = []
    n = 0
    for line in lines:
        if not line.startswith("ATOM"):
            continue
        n += 1
        out.append(line[:6] + f"{n:5d}" + line[11:])
    return ("\n".join(out) + "\n").encode("ascii")


def test_crosscheck_catches_tamper_even_when_mapping_is_also_rebuilt(
    tmp_path: Path,
) -> None:
    """Attacker mutates outputs and rebuilds a fresh mapping (and hashes) on them."""
    directory = rx.realistic_frozen_directory(tmp_path / "tamper")
    kwargs, prep = _bound_setup(directory)
    pdb_lines = prep.pdb.decode("ascii").splitlines()
    pdbqt_lines = prep.pdbqt.decode("ascii").splitlines()

    scenarios: list[tuple[str, bytes, bytes]] = []

    # 1. Shift one PDB coordinate by 0.05 A (mapping stays mapped for single file).
    mutated_pdb = list(pdb_lines)
    x = float(mutated_pdb[0][30:38]) + 0.05
    mutated_pdb[0] = mutated_pdb[0][:30] + f"{x:8.3f}" + mutated_pdb[0][38:]
    scenarios.append(("pdb_coord_shift", _pdb_renumber(mutated_pdb), prep.pdbqt))

    # 2. Shift one PDBQT coordinate by one minimum tick (0.001 A > 0.0005 tolerance).
    mutated_q = list(pdbqt_lines)
    xq = float(mutated_q[2][30:38]) + 0.001
    mutated_q[2] = mutated_q[2][:30] + f"{xq:8.3f}" + mutated_q[2][38:]
    scenarios.append(("pdbqt_one_tick", prep.pdb, _pdbqt_renumber(mutated_q)))

    # 3. Rename a chain to non-retained chain Z in both outputs.
    both_chain = [
        line[:21] + "Z" + line[22:]
        if line.startswith("ATOM") and line[21] == "A" and int(line[22:26]) == 1
        else line
        for line in pdb_lines
    ]
    both_chain_q = [
        line[:21] + "Z" + line[22:]
        if line.startswith("ATOM") and line[21] == "A" and int(line[22:26]) == 1
        else line
        for line in pdbqt_lines
    ]
    scenarios.append(
        ("chain_to_z_both", _pdb_renumber(both_chain), _pdbqt_renumber(both_chain_q))
    )

    # 4. Delete one hydrogen from PDBQT only.
    h_index = next(
        i
        for i, line in enumerate(pdbqt_lines)
        if line.startswith("ATOM") and line[77:79].strip() in ("H", "HD")
    )
    scenarios.append(
        (
            "delete_hydrogen_pdbqt_only",
            prep.pdb,
            _pdbqt_renumber(pdbqt_lines[:h_index] + pdbqt_lines[h_index + 1 :]),
        )
    )

    for name, pdb, pdbqt in scenarios:
        mapping, cross = _run_chain(directory, kwargs, pdb, pdbqt)
        validate_document(
            mapping.record, "dock_receptor_atom_mapping", name
        )
        validate_document(cross.record, "dock_receptor_cross_check", name)
        assert cross.status == "failed", (
            f"{name}: expected failed, got {cross.status} ({cross.record['reason_codes']})"
        )
        assert cross.record["reason_codes"], name
        assert cross.problems, name
        assert cross.record["status"] == "failed"

    # Explicitly verify max deviations are reported unclamped for coordinate shifts.
    _, shift_cross = _run_chain(
        directory, kwargs, scenarios[1][1], scenarios[1][2]
    )
    assert shift_cross.record["coordinates"]["max_pdb_to_pdbqt_angstrom"] >= 0.0005


def test_mapping_sha256_tamper_with_recomputed_digest_is_still_caught(
    tmp_path: Path,
) -> None:
    directory = rx.realistic_frozen_directory(tmp_path / "hash")
    kwargs, prep = _bound_setup(directory)
    mapping, _ = _run_chain(directory, kwargs, prep.pdb, prep.pdbqt)
    assert mapping.status == "mapped"
    forged = copy.deepcopy(mapping.record)

    # Point a source_to_pdb entry at a different (hydrogen) serial and recompute hash.
    skey = sorted(forged["source_to_pdb"], key=int)[0]
    old_serial = forged["source_to_pdb"][skey]
    wrong_serial = next(
        m["pdb_serial"]
        for m in forged["mappings"]
        if m["role"] == "template_added_hydrogen"
    )
    assert wrong_serial != old_serial
    forged["source_to_pdb"][skey] = wrong_serial
    forged["mapping_sha256"] = mapping_snapshot_sha256(forged)

    cross = cross_check_receptor_outputs(
        directory,
        pdb_bytes=prep.pdb,
        pdbqt_bytes=prep.pdbqt,
        mapping=forged,
        **kwargs,
    )
    assert cross.status == "failed"
    assert "index_not_closed" in cross.record["reason_codes"] or (
        "mapping_record_invalid" in cross.record["reason_codes"]
    )


def test_replay_and_crosscheck_reject_pathological_candidates_with_input_error(
    tmp_path: Path,
) -> None:
    directory = rx.realistic_frozen_directory(tmp_path / "guards")
    kwargs, prep = _bound_setup(directory)
    mapping, _ = _run_chain(directory, kwargs, prep.pdb, prep.pdbqt)
    assert mapping.status == "mapped"
    base = mapping.record

    bad_candidates: list[Any] = []

    r_sur_key = copy.deepcopy(base)
    r_sur_key["source_to_pdb"]["\ud800"] = 1
    bad_candidates.append(("surrogate_key", r_sur_key))

    r_huge = copy.deepcopy(base)
    r_huge["atom_counts"]["pdb_rows"] = 10**5000
    bad_candidates.append(("huge_int", r_huge))

    r_cycle = copy.deepcopy(base)
    r_cycle["mappings"][0]["self"] = r_cycle
    bad_candidates.append(("cycle", r_cycle))

    for _label, candidate in bad_candidates:
        with pytest.raises(InputError) as exc_info:
            replay_receptor_mapping(
                directory,
                pdb_bytes=prep.pdb,
                pdbqt_bytes=prep.pdbqt,
                candidate=candidate,
                **kwargs,
            )
        assert json.dumps(
            as_json_error(exc_info.value), ensure_ascii=False
        ).encode("utf-8")

    with pytest.raises(InputError):
        cross_check_receptor_outputs(
            directory,
            pdb_bytes=prep.pdb,
            pdbqt_bytes=prep.pdbqt,
            mapping={"not": "a mapping record"},
            **kwargs,
        )
    for bad_bytes in (b"", "text"):  # type: ignore[arg-type]
        with pytest.raises(InputError):
            build_receptor_mapping(
                directory,
                pdb_bytes=bad_bytes,
                pdbqt_bytes=prep.pdbqt,
                **kwargs,
            )


def test_outputs_hashes_bind_supplied_bytes(tmp_path: Path) -> None:
    directory = rx.realistic_frozen_directory(tmp_path / "hashbind")
    kwargs, prep = _bound_setup(directory)
    mapping = build_receptor_mapping(
        directory, pdb_bytes=prep.pdb, pdbqt_bytes=prep.pdbqt, **kwargs
    )
    assert mapping.record["outputs"]["receptor_pdb"]["sha256"] == hashlib.sha256(
        prep.pdb
    ).hexdigest()
    assert mapping.record["outputs"]["receptor_pdbqt"]["sha256"] == hashlib.sha256(
        prep.pdbqt
    ).hexdigest()
    # Canonical snapshot JSON is deterministic across processes / key order.
    payload = {k: mapping.record[k] for k in (
        "chain_map",
        "mappings",
        "source_to_pdb",
        "source_to_pdbqt",
        "pdb_to_source",
        "pdbqt_to_source",
        "pdb_to_pdbqt",
        "hydrogen_accounting",
    )}
    text = json.dumps(
        payload, ensure_ascii=False, sort_keys=True, separators=(",", ":")
    )
    assert mapping.record["mapping_sha256"] == hashlib.sha256(
        text.encode("utf-8")
    ).hexdigest()
    again = build_receptor_mapping(
        directory, pdb_bytes=prep.pdb, pdbqt_bytes=prep.pdbqt, **kwargs
    )
    assert again.record == mapping.record
