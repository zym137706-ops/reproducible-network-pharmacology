"""Synthetic helpers for M3.4.6 receptor cross-check tests.

The mapping builder here is deliberately independent of ``rnp.docking.receptor_mapping``
(which is being developed concurrently).  It constructs a schema-valid
``dock_receptor_atom_mapping`` record from frozen source rows, the prepared PDB/PDBQT
bytes, and the bound offline template bundle.  Everything is synthetic.
"""

from __future__ import annotations

import copy
import hashlib
import json
from collections import defaultdict
from collections.abc import Mapping, Sequence
from typing import Any

from rnp.config import validate_document
from rnp.docking._receptor_io import parse_pdb_atoms, parse_rigid_pdbqt_atoms
from rnp.docking.protocol import validate_protocol
from rnp.docking.receptor_outputs import (
    _base_record,
    _collect_input_plan,
    _load_template_bundle,
    _read_atom_rows,
    _structure_block,
)

_HASH_FIELDS = (
    "chain_map",
    "mappings",
    "source_to_pdb",
    "source_to_pdbqt",
    "pdb_to_source",
    "pdbqt_to_source",
    "pdb_to_pdbqt",
    "hydrogen_accounting",
)
_POLAR = {"N", "O", "F", "P", "S"}


def mapping_sha256(mapping: Mapping[str, Any]) -> str:
    """Return the canonical mapping snapshot digest."""
    payload = {field: mapping[field] for field in _HASH_FIELDS}
    raw = json.dumps(
        payload,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _clean_alt(value: Any) -> str:
    if value in (None, "", "?", "."):
        return ""
    return str(value)


def _clean_ins(value: Any) -> str:
    if value in (None, "", "?", "."):
        return ""
    return str(value)


def _template_ad4_type(atom: Any) -> str:
    symbol = str(atom.GetSymbol())
    if int(atom.GetAtomicNum()) == 1:
        polar = any(
            str(neighbor.GetSymbol()) in _POLAR for neighbor in atom.GetNeighbors()
        )
        return "HD" if polar else "H"
    if symbol == "C":
        return "A" if atom.GetIsAromatic() else "C"
    if symbol == "N":
        has_h = any(int(neighbor.GetAtomicNum()) == 1 for neighbor in atom.GetNeighbors())
        return "NA" if atom.GetIsAromatic() and not has_h else "N"
    if symbol == "O":
        return "OA"
    if symbol == "S":
        return "SA"
    if symbol in {"F", "Cl", "Br", "I", "P"}:
        return symbol
    return symbol.upper()


def _template_id_for(
    unit: Mapping[str, Any],
    *,
    base: Mapping[str, Any],
    residue_candidate: Mapping[str, Any],
    template_document: Mapping[str, Any],
) -> str | None:
    template_map = {
        entry["template_id"]: entry["meeko_key"]
        for entry in template_document["template_map"]
    }
    if unit["kind"] == "protein":
        matches: list[str] = []
        locator = unit["locator"]
        for field in ("nonstandard_residue_decisions", "protonation_assignments"):
            for row in base[field]:
                if (row["label_asym_id"], row["entity_seq_id"]) == locator:
                    matches.append(row["template"])
        if len(set(matches)) > 1:
            raise AssertionError(f"conflicting template ids for {locator}: {matches}")
        if matches:
            return matches[0]
        candidates = sorted(
            template_id
            for template_id, meeko_key in template_map.items()
            if meeko_key == unit["meeko_key"]
        )
        return candidates[0] if len(candidates) == 1 else None
    if unit["kind"] == "cofactor":
        occurrence = unit["locator"]
        for row in residue_candidate.get("cofactor_templates", ()):
            row_occ = (
                row["label_asym_id"],
                row["auth_asym_id"],
                row["auth_seq_num"],
                row["ins_code"],
            )
            if row_occ == occurrence:
                return row["template"]
    return None


def _source_rows_for_unit(
    unit: Mapping[str, Any],
    *,
    base: Mapping[str, Any],
    rows: Sequence[tuple[int, Mapping[str, Any], tuple[float, float, float]]],
) -> dict[str, dict[str, Any]]:
    selected_alt = {
        (row["label_asym_id"], row["entity_seq_id"]): row["selected_altloc"]
        for row in base["alternate_conformer_decisions"]
        if row["selection"] == "selected"
    }
    if unit["kind"] == "protein":
        label, entity_seq = unit["locator"]
        selected = selected_alt.get((label, entity_seq))
    else:
        label, auth, auth_seq, ins_code = unit["locator"]
        selected = None
    found: dict[str, dict[str, Any]] = {}
    for index, row, coords in rows:
        if row.get("label_asym_id") != label:
            continue
        type_symbol = row.get("type_symbol")
        if not isinstance(type_symbol, str) or type_symbol.upper() in {"H", "D"}:
            continue
        if unit["kind"] == "protein":
            if row.get("label_seq_id") != str(entity_seq):
                continue
            alt = _clean_alt(row.get("label_alt_id"))
            if selected is not None:
                if alt not in ("", selected):
                    continue
            elif alt != "":
                continue
        else:
            if (
                row.get("auth_asym_id") != auth
                or row.get("auth_seq_id") != str(auth_seq)
                or _clean_ins(row.get("pdbx_pdb_ins_code")) != ins_code
                or _clean_alt(row.get("label_alt_id")) != ""
            ):
                continue
        comp_id = row.get("label_comp_id")
        if comp_id != unit["comp_id"]:
            continue
        atom_name = row.get("label_atom_id")
        if not isinstance(atom_name, str):
            continue
        raw_id = row.get("id")
        found[atom_name] = {
            "source_row_index": index,
            "source_atom_id": (
                raw_id if isinstance(raw_id, str) and raw_id not in ("", "?", ".") else None
            ),
            "source_atom_name": atom_name,
            "element": type_symbol,
            "coords": tuple(float(value) for value in coords),
            "source_altloc_id": _clean_alt(row.get("label_alt_id")),
            "label_asym_id": row.get("label_asym_id"),
            "auth_asym_id": row.get("auth_asym_id"),
            "auth_seq_num": int(row["auth_seq_id"]),
            "ins_code": _clean_ins(row.get("pdbx_pdb_ins_code")),
            "comp_id": comp_id,
        }
    return found


def build_crosscheck_mapping(
    directory: Any,
    inputs: Mapping[str, Any],
    prepared: Any,
) -> dict[str, Any]:
    """Build a schema-valid mapped record for the default synthetic fixture."""
    protocol = inputs["protocol"]
    protocol_id = validate_protocol(protocol)
    residue_candidate = inputs["residue_candidate"]
    base = _base_record(residue_candidate, protocol_id)
    source = copy.deepcopy(residue_candidate["source"])
    structure_file = source["structure_file"]["file"]
    block = _structure_block(
        directory,
        inputs["pdb_id"],
        inputs["accession"],
        source,
    )
    rows = _read_atom_rows(block, structure_file)
    template_document, chem_templates = _load_template_bundle(
        inputs["template_bytes"],
        protocol["preparation"]["receptor"]["receptor_template_rule"],
        protocol,
    )
    plan = _collect_input_plan(
        base=base,
        upstream_residue=residue_candidate,
        block=block,
        rows=rows,
        source_file=structure_file,
        template_document=template_document,
    )
    pdb_rows = parse_pdb_atoms(prepared.pdb.decode("ascii"))
    pdbqt_rows = parse_rigid_pdbqt_atoms(prepared.pdbqt.decode("ascii"))
    if len(pdb_rows) != len(pdbqt_rows):
        raise AssertionError("baseline PDB/PDBQT row counts differ")

    merge_types = set(template_document["mk_prep"]["merge_these_atom_types"])
    groups: dict[tuple[str, int, str], dict[str, Any]] = {}
    expected_source_indices: set[int] = set()
    for unit in plan.input_units.values():
        key = (unit["pdb_chain"], unit["resnum"], unit["icode"])
        source_by_name = _source_rows_for_unit(unit, base=base, rows=rows)
        source_heavy: dict[str, dict[str, Any]] = {}
        for atom_name, *_rest in unit["written_atoms"]:
            if atom_name not in source_by_name:
                raise AssertionError(f"source atom {atom_name!r} missing at {key}")
            source_heavy[atom_name] = source_by_name[atom_name]
            expected_source_indices.add(source_by_name[atom_name]["source_row_index"])
        meeko_key = unit["meeko_key"]
        template_id = _template_id_for(
            unit,
            base=base,
            residue_candidate=residue_candidate,
            template_document=template_document,
        )
        loaded = chem_templates.residue_templates[meeko_key]
        atom_names = list(loaded.atom_names)
        atoms = list(loaded.mol.GetAtoms())
        index_by_name = {name: index for index, name in enumerate(atom_names)}
        retained_h: dict[str, dict[str, Any]] = {}
        merged_h: list[dict[str, Any]] = []
        for index, atom in enumerate(atoms):
            if int(atom.GetAtomicNum()) != 1:
                continue
            neighbors = [
                neighbor.GetIdx()
                for neighbor in atom.GetNeighbors()
                if int(neighbor.GetAtomicNum()) > 1
            ]
            if len(neighbors) != 1:
                raise AssertionError(f"template H {atom_names[index]!r} has {neighbors}")
            parent_name = atom_names[neighbors[0]]
            atom_type = _template_ad4_type(atom)
            parent_source = source_heavy.get(parent_name)
            entry = {
                "atom_name": atom_names[index],
                "parent_atom_name": parent_name,
                "ad4_type": atom_type,
                "owner_source_row_index": (
                    parent_source["source_row_index"] if parent_source else None
                ),
            }
            if atom_type in merge_types:
                merged_h.append(entry)
            else:
                retained_h[atom_names[index]] = entry
        groups[key] = {
            "unit": unit,
            "meeko_key": meeko_key,
            "template_id": template_id,
            "source_heavy": source_heavy,
            "retained_h": retained_h,
            "merged_h": sorted(
                merged_h, key=lambda item: (item["owner_source_row_index"], item["atom_name"])
            ),
            "atom_names": atom_names,
            "atoms": atoms,
            "index_by_name": index_by_name,
        }

    pdb_by_logical: dict[tuple[str, int, str, str, str], Any] = {}
    pdbqt_by_logical: dict[tuple[str, int, str, str, str], Any] = {}
    for row in pdb_rows:
        pdb_by_logical[
            (row.chain, row.resnum, row.icode, row.resname, row.atom_name)
        ] = row
    for row in pdbqt_rows:
        pdbqt_by_logical[
            (row.chain, row.resnum, row.icode, row.resname, row.atom_name)
        ] = row

    mappings: list[dict[str, Any]] = []
    source_to_pdb: dict[str, int] = {}
    source_to_pdbqt: dict[str, int] = {}
    pdb_to_source: list[int | None] = [None] * len(pdb_rows)
    pdbqt_to_source: list[int | None] = [None] * len(pdbqt_rows)
    pdb_to_pdbqt: list[int] = [0] * len(pdb_rows)
    for pdb_row in pdb_rows:
        key = (pdb_row.chain, pdb_row.resnum, pdb_row.icode)
        group = groups[key]
        logical = (
            pdb_row.chain,
            pdb_row.resnum,
            pdb_row.icode,
            pdb_row.resname,
            pdb_row.atom_name,
        )
        pdbqt_row = pdbqt_by_logical.get(logical)
        if pdbqt_row is None:
            raise AssertionError(f"PDBQT has no matching row for {logical}")
        pdb_to_pdbqt[pdb_row.serial - 1] = pdbqt_row.serial
        unit = group["unit"]
        if pdb_row.atom_name in group["source_heavy"]:
            source_atom = group["source_heavy"][pdb_row.atom_name]
            role = "source_heavy_atom"
            source_row_index = source_atom["source_row_index"]
            owner_source = None
            owner_pdb = None
            owner_pdbqt = None
            source_coord = {
                "x": source_atom["coords"][0],
                "y": source_atom["coords"][1],
                "z": source_atom["coords"][2],
            }
            source_atom_id = source_atom["source_atom_id"]
            source_atom_name = source_atom["source_atom_name"]
            source_alt = source_atom["source_altloc_id"]
            source_to_pdb[str(source_row_index)] = pdb_row.serial
            source_to_pdbqt[str(source_row_index)] = pdbqt_row.serial
            pdb_to_source[pdb_row.serial - 1] = source_row_index
            pdbqt_to_source[pdbqt_row.serial - 1] = source_row_index
        else:
            hydrogen = group["retained_h"].get(pdb_row.atom_name)
            if hydrogen is None:
                raise AssertionError(
                    f"output atom {pdb_row.atom_name!r} is neither source heavy nor retained H"
                )
            role = "template_added_hydrogen"
            owner_source = hydrogen["owner_source_row_index"]
            if owner_source is None:
                raise AssertionError("template hydrogen has no source owner")
            parent_name = hydrogen["parent_atom_name"]
            parent_key = (*key, group["unit"]["comp_id"], parent_name)
            owner_pdb_row = pdb_by_logical[parent_key]
            owner_pdbqt_row = pdbqt_by_logical[parent_key]
            source_row_index = owner_source
            owner_pdb = owner_pdb_row.serial
            owner_pdbqt = owner_pdbqt_row.serial
            source_coord = {"x": pdb_row.x, "y": pdb_row.y, "z": pdb_row.z}
            source_atom_id = None
            source_atom_name = pdb_row.atom_name
            source_alt = ""
        mappings.append(
            {
                "source_row_index": source_row_index,
                "source_atom_id": source_atom_id,
                "source_atom_name": source_atom_name,
                "source_coord": source_coord,
                "source_altloc_id": source_alt,
                "residue_kind": "protein" if unit["kind"] == "protein" else "non_protein",
                "label_asym_id": unit["label_asym_id"],
                "entity_seq_id": unit["entity_seq_id"],
                "auth_asym_id": unit["auth_asym_id"],
                "auth_seq_num": unit["auth_seq_num"],
                "ins_code": unit["ins_code"],
                "comp_id": unit["comp_id"],
                "role": role,
                "atom_name": pdb_row.atom_name,
                "element": pdb_row.element,
                "meeko_key": group["meeko_key"],
                "template_id": group["template_id"],
                "pdbqt_atom_type": pdbqt_row.atom_type,
                "owner_source_row_index": owner_source,
                "owner_pdb_serial": owner_pdb,
                "owner_pdbqt_serial": owner_pdbqt,
                "pdb_row_index": pdb_row.serial,
                "pdb_serial": pdb_row.serial,
                "pdb_altloc_id": "",
                "pdbqt_row_index": pdbqt_row.serial,
                "pdbqt_serial": pdbqt_row.serial,
                "pdbqt_altloc_id": "",
            }
        )

    all_heavy_indices = {
        index
        for index, row, _coords in rows
        if str(row.get("type_symbol", "")).upper() not in {"H", "D"}
    }
    excluded_source_atoms = len(all_heavy_indices - expected_source_indices)

    groups_by_label: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for _key, group in groups.items():
        groups_by_label[group["unit"]["label_asym_id"]].append(group)
    retained_entities = {
        row["label_asym_id"]: row["entity_id"]
        for row in base["retained_protein_chains"]
    }
    source_entities: dict[str, str] = {}
    for _index, row, _coords in rows:
        label = row.get("label_asym_id")
        entity = row.get("label_entity_id")
        if isinstance(label, str) and isinstance(entity, str):
            source_entities.setdefault(label, entity)
    chain_map: list[dict[str, str]] = []
    for label in sorted(groups_by_label):
        members = groups_by_label[label]
        chain_map.append(
            {
                "label_asym_id": label,
                "auth_asym_id": members[0]["unit"]["auth_asym_id"],
                "entity_id": retained_entities.get(label) or source_entities[label],
                "output_chain": members[0]["unit"]["pdb_chain"],
            }
        )

    merged_entries = [
        {
            "owner_source_row_index": hydrogen["owner_source_row_index"],
            "meeko_key": group["meeko_key"],
            "template_atom_name": hydrogen["atom_name"],
            "pdbqt_atom_type": hydrogen["ad4_type"],
        }
        for group in groups.values()
        for hydrogen in group["merged_h"]
    ]
    merged_entries.sort(
        key=lambda entry: (
            entry["owner_source_row_index"],
            entry["meeko_key"],
            entry["template_atom_name"],
        )
    )
    source_heavy_count = sum(len(group["source_heavy"]) for group in groups.values())
    retained_h_count = sum(len(group["retained_h"]) for group in groups.values())
    mapping: dict[str, Any] = {
        "schema_version": "1.0",
        "receptor_id": inputs["receptor_id"],
        "assembly_id": inputs["assembly_id"],
        "protocol_id": protocol_id,
        "status": "mapped",
        "source": source,
        "receptor_template_rule": copy.deepcopy(
            protocol["preparation"]["receptor"]["receptor_template_rule"]
        ),
        "outputs": {
            "receptor_pdbqt": {
                "path": prepared.record["outputs"]["receptor_pdbqt"]["path"],
                "sha256": hashlib.sha256(prepared.pdbqt).hexdigest(),
            },
            "receptor_pdb": {
                "path": prepared.record["outputs"]["receptor_pdb"]["path"],
                "sha256": hashlib.sha256(prepared.pdb).hexdigest(),
            },
        },
        "tolerances": {
            "source_coordinate_angstrom": protocol["tolerances"][
                "prepared_coordinate_angstrom"
            ],
            "output_coordinate_angstrom": protocol["tolerances"][
                "receptor_output_coordinate_angstrom"
            ],
        },
        "chain_map": chain_map,
        "atom_counts": {
            "source_heavy_atoms": source_heavy_count,
            "excluded_source_atoms": excluded_source_atoms,
            "pdb_rows": len(pdb_rows),
            "pdbqt_rows": len(pdbqt_rows),
            "mapped_source_heavy_atoms": source_heavy_count,
            "template_added_hydrogens_in_output": retained_h_count,
            "merged_hydrogens_not_in_output": len(merged_entries),
        },
        "mappings": mappings,
        "source_to_pdb": source_to_pdb,
        "source_to_pdbqt": source_to_pdbqt,
        "pdb_to_source": pdb_to_source,
        "pdbqt_to_source": pdbqt_to_source,
        "pdb_to_pdbqt": pdb_to_pdbqt,
        "hydrogen_accounting": {"merged_hydrogens": merged_entries},
        "reason_codes": [],
    }
    mapping["mapping_sha256"] = mapping_sha256(mapping)
    validate_document(mapping, "dock_receptor_atom_mapping", "test_mapping")
    return mapping


def blocked_mapping_from(mapping: Mapping[str, Any]) -> dict[str, Any]:
    """Return a schema-valid blocked mapping carrying the same frozen identity."""
    out = copy.deepcopy(dict(mapping))
    out["status"] = "blocked"
    out["outputs"] = {"receptor_pdbqt": None, "receptor_pdb": None}
    out["chain_map"] = []
    out["atom_counts"] = {
        "source_heavy_atoms": out["atom_counts"]["source_heavy_atoms"],
        "excluded_source_atoms": out["atom_counts"]["excluded_source_atoms"],
        "pdb_rows": 0,
        "pdbqt_rows": 0,
        "mapped_source_heavy_atoms": 0,
        "template_added_hydrogens_in_output": 0,
        "merged_hydrogens_not_in_output": 0,
    }
    out["mappings"] = []
    out["source_to_pdb"] = {}
    out["source_to_pdbqt"] = {}
    out["pdb_to_source"] = []
    out["pdbqt_to_source"] = []
    out["pdb_to_pdbqt"] = []
    out["hydrogen_accounting"] = {"merged_hydrogens": []}
    out["reason_codes"] = ["source_heavy_atom_unmapped"]
    out["mapping_sha256"] = mapping_sha256(out)
    validate_document(out, "dock_receptor_atom_mapping", "test_blocked_mapping")
    return out


def bind_mapping_to_bytes(
    mapping: Mapping[str, Any], pdb_bytes: bytes, pdbqt_bytes: bytes
) -> dict[str, Any]:
    """Return a mapping copy whose output hashes bind the supplied exact bytes."""
    out = copy.deepcopy(dict(mapping))
    out["outputs"]["receptor_pdb"]["sha256"] = hashlib.sha256(pdb_bytes).hexdigest()
    out["outputs"]["receptor_pdbqt"]["sha256"] = hashlib.sha256(
        pdbqt_bytes
    ).hexdigest()
    out["mapping_sha256"] = mapping_sha256(out)
    validate_document(out, "dock_receptor_atom_mapping", "test_bound_mapping")
    return out


def _decode_lines(raw: bytes) -> tuple[list[str], bool]:
    trailing = raw.endswith(b"\n")
    return raw.decode("ascii").splitlines(), trailing


def _encode_lines(lines: Sequence[str], trailing: bool) -> bytes:
    text = "\n".join(lines)
    if trailing:
        text += "\n"
    return text.encode("ascii")


def _match_line(
    line: str,
    *,
    chain: str,
    resnum: int,
    resname: str,
    atom_name: str,
) -> bool:
    return (
        line.startswith("ATOM  ")
        and line[12:16].strip() == atom_name
        and line[17:20].strip() == resname
        and line[21:22] == chain
        and int(line[22:26].strip()) == resnum
    )


def _find_line(
    lines: Sequence[str],
    *,
    chain: str,
    resnum: int,
    resname: str,
    atom_name: str,
) -> int:
    matches = [
        index
        for index, line in enumerate(lines)
        if _match_line(
            line,
            chain=chain,
            resnum=resnum,
            resname=resname,
            atom_name=atom_name,
        )
    ]
    if len(matches) != 1:
        raise AssertionError(
            f"expected one line for {chain}:{resnum} {resname}:{atom_name}, got {matches}"
        )
    return matches[0]


def _resequence(lines: list[str], *, pdb: bool) -> list[str]:
    serial = 0
    out: list[str] = []
    for line in lines:
        if line.startswith("ATOM  "):
            serial += 1
            out.append(line[:6] + f"{serial:5d}" + line[11:])
        else:
            out.append(line)
    if pdb and (not out or out[-1] != "END"):
        raise AssertionError("PDB fixture must retain its END line")
    return out


def rename_atom(
    raw: bytes,
    *,
    chain: str,
    resnum: int,
    resname: str,
    atom_name: str,
    new_name: str,
) -> bytes:
    lines, trailing = _decode_lines(raw)
    index = _find_line(
        lines,
        chain=chain,
        resnum=resnum,
        resname=resname,
        atom_name=atom_name,
    )
    field = f"{new_name:>4s}" if raw.rstrip().endswith(b"END") else f" {new_name:<3s}"
    if len(field) != 4:
        raise AssertionError(f"unrepresentable atom name {new_name!r}")
    lines[index] = lines[index][:12] + field + lines[index][16:]
    return _encode_lines(lines, trailing)


def swap_pdbqt_atom_names(
    raw: bytes,
    *,
    chain: str,
    resnum: int,
    resname: str,
    first: str,
    second: str,
) -> bytes:
    lines, trailing = _decode_lines(raw)
    first_index = _find_line(
        lines, chain=chain, resnum=resnum, resname=resname, atom_name=first
    )
    second_index = _find_line(
        lines, chain=chain, resnum=resnum, resname=resname, atom_name=second
    )
    first_field = lines[first_index][12:16]
    second_field = lines[second_index][12:16]
    lines[first_index] = lines[first_index][:12] + second_field + lines[first_index][16:]
    lines[second_index] = lines[second_index][:12] + first_field + lines[second_index][16:]
    return _encode_lines(lines, trailing)


def shift_x(
    raw: bytes,
    *,
    chain: str,
    resnum: int,
    resname: str,
    atom_name: str,
    delta: float,
) -> bytes:
    lines, trailing = _decode_lines(raw)
    index = _find_line(
        lines,
        chain=chain,
        resnum=resnum,
        resname=resname,
        atom_name=atom_name,
    )
    value = float(lines[index][30:38].strip()) + delta
    field = f"{value:8.3f}"
    if len(field) != 8:
        raise AssertionError("shifted coordinate does not fit PDB field")
    lines[index] = lines[index][:30] + field + lines[index][38:]
    return _encode_lines(lines, trailing)


def delete_atom_resequence(
    raw: bytes,
    *,
    chain: str,
    resnum: int,
    resname: str,
    atom_name: str,
    pdb: bool,
) -> bytes:
    lines, trailing = _decode_lines(raw)
    index = _find_line(
        lines,
        chain=chain,
        resnum=resnum,
        resname=resname,
        atom_name=atom_name,
    )
    del lines[index]
    lines = _resequence(lines, pdb=pdb)
    return _encode_lines(lines, trailing)


def add_extra_hydrogen(
    raw: bytes,
    *,
    chain: str,
    resnum: int,
    resname: str,
    atom_name: str,
) -> bytes:
    lines, trailing = _decode_lines(raw)
    index = _find_line(
        lines,
        chain=chain,
        resnum=resnum,
        resname=resname,
        atom_name=atom_name,
    )
    new_line = lines[index][:6] + f"{len(lines) + 1:5d}" + lines[index][11:]
    lines.append(new_line)
    return _encode_lines(lines, trailing)


def change_pdbqt_atom_type(
    raw: bytes,
    *,
    chain: str,
    resnum: int,
    resname: str,
    atom_name: str,
    new_type: str,
) -> bytes:
    lines, trailing = _decode_lines(raw)
    index = _find_line(
        lines,
        chain=chain,
        resnum=resnum,
        resname=resname,
        atom_name=atom_name,
    )
    lines[index] = lines[index][:77] + f"{new_type:<2s}" + lines[index][79:]
    return _encode_lines(lines, trailing)


def alter_pdbqt_charge(
    raw: bytes,
    *,
    chain: str,
    resnum: int,
    resname: str,
    atom_name: str,
    delta: float,
) -> bytes:
    lines, trailing = _decode_lines(raw)
    index = _find_line(
        lines,
        chain=chain,
        resnum=resnum,
        resname=resname,
        atom_name=atom_name,
    )
    value = float(lines[index][68:76].strip()) + delta
    field = f"{value:+8.3f}"
    if len(field) != 8:
        raise AssertionError("altered charge does not fit PDBQT field")
    lines[index] = lines[index][:68] + field + lines[index][76:]
    return _encode_lines(lines, trailing)


def change_identity_in_both(
    pdb_bytes: bytes,
    pdbqt_bytes: bytes,
    *,
    chain: str,
    resnum: int,
    resname: str,
    atom_name: str,
    new_chain: str,
    new_resnum: int,
) -> tuple[bytes, bytes]:
    outputs: list[bytes] = []
    for raw in (pdb_bytes, pdbqt_bytes):
        lines, trailing = _decode_lines(raw)
        index = _find_line(
            lines,
            chain=chain,
            resnum=resnum,
            resname=resname,
            atom_name=atom_name,
        )
        lines[index] = (
            lines[index][:21]
            + new_chain
            + f"{new_resnum:4d}"
            + lines[index][26:]
        )
        outputs.append(_encode_lines(lines, trailing))
    return outputs[0], outputs[1]


def remove_final_end(pdb_bytes: bytes) -> bytes:
    lines, trailing = _decode_lines(pdb_bytes)
    if not lines or lines[-1] != "END":
        raise AssertionError("baseline PDB does not end with END")
    return _encode_lines(lines[:-1], trailing)


def insert_ter_record(pdb_bytes: bytes) -> bytes:
    lines, trailing = _decode_lines(pdb_bytes)
    lines.insert(1, "TER NOT A REAL RECORD")
    return _encode_lines(lines, trailing)


def prepend_root(pdbqt_bytes: bytes) -> bytes:
    return b"ROOT\n" + pdbqt_bytes


def shift_all_x(raw: bytes, delta: float) -> bytes:
    """Shift the x coordinate of every ATOM row by ``delta``."""
    lines, trailing = _decode_lines(raw)
    for index, line in enumerate(lines):
        if not line.startswith("ATOM  "):
            continue
        value = float(line[30:38].strip()) + delta
        field = f"{value:8.3f}"
        if len(field) != 8:
            raise AssertionError("shifted coordinate does not fit PDB field")
        lines[index] = line[:30] + field + line[38:]
    return _encode_lines(lines, trailing)
