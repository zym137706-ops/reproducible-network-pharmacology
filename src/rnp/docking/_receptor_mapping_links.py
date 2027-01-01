"""Semantic link checks for a receptor preparation and atom mapping record."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping
from typing import Any

from .receptor_crosscheck import _require_integer_indices
from .receptor_mapping import RECEPTOR_MAPPING_REASON_CODES, mapping_snapshot_sha256

_KEPT = ("water", "metal", "cofactor", "other_ligand")
_RESIDUE_LISTS = (
    "alternate_conformer_decisions",
    "missing_atom_residues",
    "nonstandard_residue_decisions",
    "protonation_assignments",
)
_RESIDUE_FIELDS = (
    "residue_kind",
    "label_asym_id",
    "entity_seq_id",
    "auth_asym_id",
    "auth_seq_num",
    "ins_code",
    "comp_id",
)
_H_TYPES = frozenset(("H", "HD"))
_REASON_ORDER = {code: index for index, code in enumerate(RECEPTOR_MAPPING_REASON_CODES)}


def _add(found: list[str], location: str, field: str, detail: str) -> None:
    found.append(f"{location}: {field}: {detail}")


def _digest_problems(mapping: Mapping[str, Any], location: str) -> list[str]:
    found: list[str] = []
    try:
        expected = mapping_snapshot_sha256(mapping)
    except (TypeError, ValueError) as error:
        return [f"{location}: mapping_sha256: cannot recompute digest: {error}"]
    if mapping["mapping_sha256"] != expected:
        _add(found, location, "mapping_sha256", f"expected {expected!r}")
    codes = mapping["reason_codes"]
    if codes != sorted(codes, key=_REASON_ORDER.__getitem__):
        _add(found, location, "reason_codes", "expected mapping-enum order")
    return found


def _count_and_index_problems(
    mapping: Mapping[str, Any],
    heavy: list[Mapping[str, Any]],
    location: str,
) -> list[str]:
    rows, found = mapping["mappings"], []
    total, counts = len(rows), mapping["atom_counts"]
    expected_counts = (
        ("source_heavy_atoms", len(heavy)),
        ("pdb_rows", total),
        ("pdbqt_rows", total),
        ("mapped_source_heavy_atoms", len(heavy)),
        (
            "template_added_hydrogens_in_output",
            sum(row["role"] == "template_added_hydrogen" for row in rows),
        ),
        ("merged_hydrogens_not_in_output", len(mapping["hydrogen_accounting"]["merged_hydrogens"])),
    )
    for field, expected in expected_counts:
        if counts[field] != expected:
            _add(found, location, f"atom_counts.{field}", f"expected {expected}")
    for field in ("pdb_row_index", "pdb_serial", "pdbqt_row_index", "pdbqt_serial"):
        if [row[field] for row in rows] != list(range(1, total + 1)):
            _add(found, location, f"mappings[].{field}", f"expected output order 1..{total}")
    for field, serial_field in (
        ("source_to_pdb", "pdb_serial"),
        ("source_to_pdbqt", "pdbqt_serial"),
    ):
        expected = {str(row["source_row_index"]): row[serial_field] for row in heavy}
        if mapping[field] != expected:
            _add(found, location, field, "must equal the source_heavy_atom rows")
    for field in ("pdb_to_source", "pdbqt_to_source", "pdb_to_pdbqt"):
        if len(mapping[field]) != total:
            _add(found, location, field, f"expected {total} entries")
    if sorted(mapping["pdb_to_pdbqt"]) != list(range(1, total + 1)):
        _add(found, location, "pdb_to_pdbqt", f"not a permutation of 1..{total}")
    for i, row in enumerate(rows):
        source = row["source_row_index"] if row["role"] == "source_heavy_atom" else None
        pdb_serial, pdbqt_serial = row["pdb_serial"], row["pdbqt_serial"]
        for field, pos, expected in (
            ("pdb_to_source", pdb_serial, source),
            ("pdbqt_to_source", pdbqt_serial, source),
            ("pdb_to_pdbqt", pdb_serial, pdbqt_serial),
        ):
            table = mapping[field]
            if not 1 <= pos <= len(table) or table[pos - 1] != expected:
                _add(found, location, f"{field}[{pos - 1}]", f"disagrees with mappings[{i}]")
    return found


def _chain_and_residue_problems(
    mapping: Mapping[str, Any],
    preparation: Mapping[str, Any],
    location: str,
) -> list[str]:
    retained = {row["label_asym_id"]: row for row in preparation["retained_protein_chains"]}
    kept = {
        (
            row["label_asym_id"],
            row["auth_asym_id"],
            row["auth_seq_num"],
            row["ins_code"],
            row["comp_id"],
        )
        for category in _KEPT
        for row in preparation["component_decisions"][category]
        if row["decision"] == "kept"
    }
    labels = set(retained) | {row[0] for row in kept}
    found: list[str] = []
    by_label: dict[str, Mapping[str, Any]] = {}
    outputs: set[str] = set()
    for i, row in enumerate(mapping["chain_map"]):
        label, output = row["label_asym_id"], row["output_chain"]
        if label in by_label:
            _add(found, location, f"chain_map[{i}].label_asym_id", f"duplicate {label!r}")
        by_label.setdefault(label, row)
        if output in outputs:
            _add(found, location, f"chain_map[{i}].output_chain", f"duplicate {output!r}")
        outputs.add(output)
        if label in retained:
            source = retained[label]
            if (row["auth_asym_id"], row["entity_id"]) != (
                source["auth_asym_id"],
                source["entity_id"],
            ):
                _add(found, location, f"chain_map[{i}]", "disagrees with retained chain")
        elif label in labels:
            if {item[1] for item in kept if item[0] == label} != {row["auth_asym_id"]}:
                _add(found, location, f"chain_map[{i}]", "disagrees with kept component")
        else:
            _add(found, location, f"chain_map[{i}].label_asym_id", "not retained/kept")
    for kind, extra in (
        ("missing", labels - set(by_label)),
        ("unexpected", set(by_label) - labels),
    ):
        if extra:
            _add(found, location, "chain_map", f"{kind} labels {sorted(extra)!r}")

    decisions = {
        (row["label_asym_id"], row["entity_seq_id"]): (
            row["auth_seq_num"],
            row["ins_code"],
            row["residue"],
        )
        for field in _RESIDUE_LISTS
        for row in preparation[field]
    }
    altloc = {
        (row["label_asym_id"], row["entity_seq_id"]): row
        for row in preparation["alternate_conformer_decisions"]
    }
    groups: dict[tuple[str, int], tuple[str, int, str, str]] = {}
    for i, row in enumerate(mapping["mappings"]):
        label, prefix = row["label_asym_id"], f"mappings[{i}]"
        chain = by_label.get(label)
        if chain is None or chain["auth_asym_id"] != row["auth_asym_id"]:
            _add(found, location, f"{prefix}.auth_asym_id", "disagrees with chain_map")
        if row["residue_kind"] == "protein":
            source = retained.get(label)
            if source is None or source["auth_asym_id"] != row["auth_asym_id"]:
                _add(found, location, prefix, "not a retained protein chain identity")
            entity_seq_id = row["entity_seq_id"]
            if entity_seq_id is None:
                _add(found, location, f"{prefix}.entity_seq_id", "requires an integer")
            else:
                key = (label, entity_seq_id)
                identity = (
                    row["auth_asym_id"],
                    row["auth_seq_num"],
                    row["ins_code"],
                    row["comp_id"],
                )
                if groups.setdefault(key, identity) != identity:
                    _add(found, location, prefix, f"conflicting residue identity {key!r}")
                expected = decisions.get(key)
                if expected is not None and identity[1:] != expected:
                    _add(found, location, prefix, "residue disagrees with preparation")
            alt = row["source_altloc_id"]
            decision = altloc.get((label, row["entity_seq_id"]))
            selected = (
                decision["selected_altloc"]
                if decision is not None and decision["selection"] == "selected"
                else ""
            )
            allowed = ("", selected)
        else:
            occurrence = (
                label,
                row["auth_asym_id"],
                row["auth_seq_num"],
                row["ins_code"],
                row["comp_id"],
            )
            if row["entity_seq_id"] is not None:
                _add(found, location, f"{prefix}.entity_seq_id", "non-protein requires null")
            if occurrence not in kept:
                _add(found, location, prefix, "non-protein occurrence is not kept")
            alt, allowed = row["source_altloc_id"], ("",)
        if alt not in allowed:
            _add(found, location, f"{prefix}.source_altloc_id", f"{alt!r} not in {allowed!r}")
    for i, row in enumerate(preparation["alternate_conformer_decisions"]):
        if row["selection"] != "selected" or row["selected_altloc"] not in row["altloc_ids"]:
            _add(found, location, f"alternate_conformer_decisions[{i}]", "invalid selection")
    return found


def _hydrogen_problems(
    mapping: Mapping[str, Any],
    heavy_by_source: Mapping[int, list[Mapping[str, Any]]],
    location: str,
) -> list[str]:
    found: list[str] = []
    for i, row in enumerate(mapping["mappings"]):
        if row["role"] != "template_added_hydrogen":
            continue
        owners = heavy_by_source.get(row["owner_source_row_index"], [])
        owner = owners[0] if len(owners) == 1 else None
        bad = [
            field
            for field, ok in (
                ("source_row_index", row["source_row_index"] == row["owner_source_row_index"]),
                ("source_atom_id", row["source_atom_id"] is None),
                ("source_atom_name", row["source_atom_name"] == row["atom_name"]),
                ("source_altloc_id", row["source_altloc_id"] == ""),
                ("element", row["element"].upper() == "H"),
                ("pdbqt_atom_type", row["pdbqt_atom_type"] in _H_TYPES),
                ("owner_source_row_index", owner is not None),
            )
            if not ok
        ]
        if owner is not None:
            bad.extend(field for field in _RESIDUE_FIELDS if row[field] != owner[field])
            bad.extend(
                field
                for field, actual, expected in (
                    ("meeko_key", row["meeko_key"], owner["meeko_key"]),
                    ("template_id", row["template_id"], owner["template_id"]),
                    ("owner_pdb_serial", row["owner_pdb_serial"], owner["pdb_serial"]),
                    ("owner_pdbqt_serial", row["owner_pdbqt_serial"], owner["pdbqt_serial"]),
                )
                if actual != expected
            )
        if bad:
            _add(found, location, f"mappings[{i}]", ", ".join(bad))
    for i, row in enumerate(mapping["hydrogen_accounting"]["merged_hydrogens"]):
        owners = heavy_by_source.get(row["owner_source_row_index"], [])
        owner = owners[0] if len(owners) == 1 else None
        bad = []
        if owner is None:
            bad.append("owner_source_row_index")
        elif row["meeko_key"] != owner["meeko_key"]:
            bad.append("meeko_key")
        if not row["template_atom_name"]:
            bad.append("template_atom_name")
        if row["pdbqt_atom_type"] not in _H_TYPES:
            bad.append("pdbqt_atom_type")
        if bad:
            _add(found, location, f"hydrogen_accounting.merged_hydrogens[{i}]", ", ".join(bad))
    return found


def mapping_problems(mapping: dict[str, Any], preparation: dict[str, Any]) -> list[str]:
    """Return semantic problems in a schema-valid receptor mapping record."""
    location = f"receptor_mapping[{mapping['receptor_id']}/{mapping['assembly_id']}]"
    found = _digest_problems(mapping, location)
    if mapping["status"] != "mapped":
        return sorted(set(found))
    _require_integer_indices(mapping)
    heavy = [row for row in mapping["mappings"] if row["role"] == "source_heavy_atom"]
    by_source: dict[int, list[Mapping[str, Any]]] = defaultdict(list)
    for row in heavy:
        by_source[row["source_row_index"]].append(row)
    for source, rows in by_source.items():
        if len(rows) > 1:
            _add(found, location, "mappings", f"duplicate source heavy row {source}")
    found.extend(_count_and_index_problems(mapping, heavy, location))
    found.extend(_chain_and_residue_problems(mapping, preparation, location))
    found.extend(_hydrogen_problems(mapping, by_source, location))
    return sorted(set(found))


__all__ = ["mapping_problems"]
