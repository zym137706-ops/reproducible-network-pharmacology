"""Cross-record checks between an atom mapping, rebuild report and cross-check."""

from __future__ import annotations

from typing import Any

_PRIMARY_ROLES = frozenset(("heavy", "retained_polar_hydrogen", "retained_nonpolar_hydrogen"))
_RETAINED_ROLES = frozenset(("retained_polar_hydrogen", "retained_nonpolar_hydrogen"))
_MERGED_ROLES = frozenset(("merged_polar_hydrogen", "merged_nonpolar_hydrogen"))
_HYDROGEN_ROLES = _RETAINED_ROLES | _MERGED_ROLES


def _index(value: Any) -> int | None:
    """Return an integer index, tolerating schema-valid integral JSON numbers."""
    if isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value
    if isinstance(value, float) and value.is_integer():
        return int(value)
    return None


def _remark_problems(mapping: dict[str, Any], rebuild: dict[str, Any], location: str) -> list[str]:
    remarks = mapping["pdbqt_remarks"]
    if remarks is None:
        return []
    rebuilt = rebuild["remarks"]
    molecule = rebuild["molecule"]
    structure = rebuild["structure"]
    found: list[str] = []

    for field in ("smiles_present", "smiles_idx_present", "index_map_present"):
        value = remarks[field]
        if value is not None and value != rebuilt[field]:
            found.append(
                f"{location}: pdbqt_remarks.{field}: mapping declares {value!r}, "
                f"rebuild reports {rebuilt[field]!r}"
            )
    h_parent_present = remarks["h_parent_present"]
    expected_h_parent = rebuilt["h_parent_pairs"] > 0
    if h_parent_present is not None and h_parent_present != expected_h_parent:
        found.append(
            f"{location}: pdbqt_remarks.h_parent_present: mapping declares "
            f"{h_parent_present!r}, rebuild pairs make presence {expected_h_parent!r} "
            "(rebuild h_parent_present records the bare header)"
        )
    if remarks["smiles"] is not None and remarks["smiles"] != rebuilt["smiles"]:
        found.append(
            f"{location}: pdbqt_remarks.smiles: mapping carries {remarks['smiles']!r}, "
            f"rebuild reports {rebuilt['smiles']!r}"
        )

    for field, count_field in (
        ("smiles_idx", "smiles_idx_pairs"),
        ("h_parent", "h_parent_pairs"),
    ):
        pairs = remarks[field]
        if pairs is None:
            continue
        if molecule is not None:
            if pairs != molecule[field]:
                found.append(
                    f"{location}: pdbqt_remarks.{field}: mapping pairs {pairs!r} "
                    f"disagree with rebuild.molecule.{field} {molecule[field]!r}"
                )
        elif len(pairs) != rebuilt[count_field]:
            found.append(
                f"{location}: pdbqt_remarks.{field}: mapping has {len(pairs)} pair(s), "
                f"rebuild reports {rebuilt[count_field]}"
            )
    index_map = remarks["index_map"]
    if (
        index_map is not None
        and structure is not None
        and len(index_map) != len(structure["atoms"])
    ):
        found.append(
            f"{location}: pdbqt_remarks.index_map: mapping has {len(index_map)} pair(s), "
            f"rebuild.structure has {len(structure['atoms'])} atom(s)"
        )
    return found


def _mapping_rebuild_problems(
    mapping: dict[str, Any],
    rebuild: dict[str, Any],
    cross: dict[str, Any],
    location: str,
) -> list[str]:
    structure = rebuild["structure"]
    molecule = rebuild["molecule"]
    structure_atoms = None if structure is None else structure["atoms"]
    molecule_atoms = None if molecule is None else molecule["atoms"]
    if structure_atoms is not None and molecule_atoms is not None:
        if len(structure_atoms) != len(molecule_atoms):
            return [f"{location}: rebuild.molecule.atoms: length differs from structure.atoms"]
    limit = len(structure_atoms) if structure_atoms is not None else None
    if limit is None and molecule_atoms is not None:
        limit = len(molecule_atoms)
    heavy_verdict = cross["checks"]["heavy_atom_graph_match"]["verdict"]
    mappings = mapping["mappings"]
    heavy_by_sdf: dict[int, dict[str, Any]] = {}
    found: list[str] = []

    aromatic_indices = []
    for position, row in enumerate(mappings):
        if row["role"] not in _PRIMARY_ROLES:
            continue
        raw_index = row["pdbqt_atom_index"]
        pdbqt_index = _index(raw_index)
        if pdbqt_index is None or (limit is not None and not 0 <= pdbqt_index < limit):
            where = (
                f"outside the {limit} rebuild atom(s)" if limit is not None else "not an integer"
            )
            found.append(
                f"{location}: mappings[{position}].pdbqt_atom_index: {raw_index!r} is {where}"
            )
            continue
        sdf_index = _index(row["sdf_atom_index"])
        if row["role"] == "heavy" and sdf_index is not None:
            heavy_by_sdf.setdefault(sdf_index, row)
        if structure_atoms is not None:
            expected = structure_atoms[pdbqt_index]["ad4_atom_type"]
            if expected == "A" and sdf_index is not None:
                aromatic_indices.append(sdf_index)
            if row["ad4_atom_type"] != expected and heavy_verdict != "failed":
                found.append(
                    f"{location}: mappings[{position}].ad4_atom_type: mapping says "
                    f"{row['ad4_atom_type']!r}, rebuild.structure.atoms[{pdbqt_index}] "
                    f"says {expected!r} while heavy_atom_graph_match is "
                    f"{heavy_verdict!r}"
                )
        if molecule_atoms is not None:
            expected = molecule_atoms[pdbqt_index]["element"]
            if row["element"] != expected and heavy_verdict != "failed":
                found.append(
                    f"{location}: mappings[{position}].element: mapping says "
                    f"{row['element']!r}, rebuild.molecule.atoms[{pdbqt_index}] "
                    f"says {expected!r} while heavy_atom_graph_match is "
                    f"{heavy_verdict!r}"
                )

    aromatic = cross["checks"]["aromaticity_match"]["evidence"]["ad4_aromatic_carbons"]
    if aromatic is not None and aromatic["atoms_by_sdf_index"] != sorted(aromatic_indices):
        found.append(f"{location}: ad4_aromatic_carbons: differs from mapped ATOM types")
    if molecule_atoms is not None:
        bookkeeping = []
        retained: dict[int, int] = {}
        merged: dict[int, int] = {}
        for row in mappings:
            if row["role"] not in _HYDROGEN_ROLES:
                continue
            owner_sdf = _index(row["owner_sdf_atom_index"])
            owner = heavy_by_sdf.get(owner_sdf) if owner_sdf is not None else None
            if owner is None:
                continue
            owner_pdbqt = _index(owner["pdbqt_atom_index"])
            if owner_pdbqt is None or not 0 <= owner_pdbqt < len(molecule_atoms):
                continue
            counts = retained if row["role"] in _RETAINED_ROLES else merged
            counts[owner_pdbqt] = counts.get(owner_pdbqt, 0) + 1
        for index, atom in enumerate(molecule_atoms):
            mapped_retained = retained.get(index, 0)
            mapped_merged = merged.get(index, 0)
            rebuilt_retained = atom["retained_hydrogens"]
            rebuilt_merged = atom["merged_hydrogens"]
            if mapped_retained + mapped_merged != rebuilt_retained + rebuilt_merged:
                bookkeeping.append(
                    {
                        "pdbqt_atom_index": index,
                        "mapping_hydrogens": mapped_retained + mapped_merged,
                        "rebuilt_hydrogens": rebuilt_retained + rebuilt_merged,
                    }
                )
            elif mapped_retained != rebuilt_retained or mapped_merged != rebuilt_merged:
                found.append(
                    f"{location}: mapping hydrogen ownership for PDBQT atom {index}: "
                    f"retained/merged is {mapped_retained}/{mapped_merged}, "
                    f"rebuild.molecule reports {rebuilt_retained}/{rebuilt_merged}"
                )
        evidence = cross["checks"]["atom_counts_match"]["evidence"]
        if bookkeeping != evidence["hydrogen_bookkeeping_mismatches"]:
            found.append(
                f"{location}: hydrogen_bookkeeping_mismatches: differs from mapped ownership"
            )
    return found


def problems(
    mapping: dict[str, Any],
    rebuild: dict[str, Any],
    cross: dict[str, Any],
    location: str,
) -> list[str]:
    """Return field-addressed disagreements among one matched mapping/rebuild/cross trio."""
    found = _remark_problems(mapping, rebuild, location)
    found.extend(_mapping_rebuild_problems(mapping, rebuild, cross, location))
    return sorted(set(found))


__all__ = ["problems"]
