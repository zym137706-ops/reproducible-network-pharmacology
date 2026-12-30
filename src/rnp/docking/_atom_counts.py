"""Internal consistency checks for prepared dock ligand atom mappings."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

_HEAVY = "heavy"
_RETAINED_POLAR = "retained_polar_hydrogen"
_RETAINED_NONPOLAR = "retained_nonpolar_hydrogen"
_MERGED_POLAR = "merged_polar_hydrogen"
_MERGED_NONPOLAR = "merged_nonpolar_hydrogen"
_RETAINED_ROLES = (_RETAINED_POLAR, _RETAINED_NONPOLAR)
_POLAR_ROLES = (_RETAINED_POLAR, _MERGED_POLAR)
_NONPOLAR_ROLES = (_RETAINED_NONPOLAR, _MERGED_NONPOLAR)
_MERGED_PREFIX = "merged_"
_POLAR_TYPE_PREFIXES = ("HD", "HS")
_HYDROGEN_TYPE_PREFIX = "H"
_UNIQUE_ORIGINS = ("source_heavy_atom", "source_hydrogen")


def _polarity_type(ad4: Any) -> bool:
    """True when the AD4 atom type marks a polar hydrogen (HD or HS prefix)."""
    return isinstance(ad4, str) and ad4.startswith(_POLAR_TYPE_PREFIXES)


def atom_count_problems(record: Mapping[str, Any], location: str) -> list[str]:
    """Return count, index, role, owner and index problems for a schema-valid mapping.

    Blocked records may intentionally contain partial evidence and are not checked here.
    Coverage follows from row counts, index uniqueness and upper bounds without allocating
    index-sized containers. Source indices may be sparse or include explicit hydrogens.
    """
    if record["status"] != "prepared":
        return []

    counts = record["atom_counts"]
    mappings = record["mappings"]
    problems: list[str] = []
    rows_by_sdf_index: dict[Any, Mapping[str, Any]] = {}
    owners_by_pdbqt: dict[Any, Mapping[str, Any]] = {}
    merged_by_pdbqt: dict[Any, list[Any]] = {}
    seen_source_indices: set[Any] = set()
    source_ids: set[str] = set()
    unique_ids = {
        row["source_atom_id"] for row in mappings
        if row["mapping_origin"] in _UNIQUE_ORIGINS
    }
    hydrogen_classes: dict[str, tuple[Any, frozenset[str]]] = {}
    seen_pdbqt_entries: set[Any] = set()
    heavy_count = 0
    retained_polar_count = 0
    retained_nonpolar_count = 0
    merged_count = 0

    for index, row in enumerate(mappings):
        prefix = f"{location}: mappings[{index}]"
        role = row["role"]
        if role == _HEAVY:
            heavy_count += 1
        elif role == _RETAINED_POLAR:
            retained_polar_count += 1
        elif role == _RETAINED_NONPOLAR:
            retained_nonpolar_count += 1
        elif isinstance(role, str) and role.startswith(_MERGED_PREFIX):
            merged_count += 1

        ad4 = row["ad4_atom_type"]
        polar_type = _polarity_type(ad4)
        if role == _HEAVY:
            if isinstance(ad4, str) and ad4.startswith(_HYDROGEN_TYPE_PREFIX):
                problems.append(
                    f"{prefix}.ad4_atom_type: heavy role requires a non-hydrogen "
                    f"AD4 atom type, got {ad4!r}"
                )
        elif isinstance(ad4, str):
            if role in _POLAR_ROLES and not polar_type:
                problems.append(
                    f"{prefix}.ad4_atom_type: role {role!r} requires the AD4 atom "
                    f"type to start with HD or HS, got {ad4!r}"
                )
            if role in _NONPOLAR_ROLES and polar_type:
                problems.append(
                    f"{prefix}.ad4_atom_type: role {role!r} requires the AD4 atom "
                    f"type to not start with HD or HS, got {ad4!r}"
                )

        sdf_index = row["sdf_atom_index"]
        if sdf_index != index:
            problems.append(
                f"{prefix}.sdf_atom_index: expected the row position {index}, "
                f"got {sdf_index!r}"
            )
        if sdf_index in rows_by_sdf_index:
            problems.append(
                f"{prefix}.sdf_atom_index: duplicate SDF index {sdf_index}"
            )
        else:
            rows_by_sdf_index[sdf_index] = row
        if sdf_index >= counts["sdf_atoms"]:
            problems.append(
                f"{prefix}.sdf_atom_index: index {sdf_index} is outside "
                f"atom_counts.sdf_atoms range 0..{counts['sdf_atoms'] - 1}"
            )

        source_index = row["source_atom_index"]
        if source_index is not None:
            if source_index in seen_source_indices:
                problems.append(
                    f"{prefix}.source_atom_index: duplicate source index {source_index}"
                )
            else:
                seen_source_indices.add(source_index)

        source_id = row["source_atom_id"]
        if source_id is not None:
            if source_id in source_ids:
                problems.append(f"{prefix}.source_atom_id: duplicate source atom ID {source_id!r}")
            source_ids.add(source_id)

        if row["equivalent_source_atom_ids"] is not None:
            group = frozenset(row["equivalent_source_atom_ids"])
            owner = row["owner_sdf_atom_index"]
            if source_id is not None and source_id not in group:
                problems.append(f"{prefix}.source_atom_id: not in equivalent_source_atom_ids")
            for name in sorted(group):
                field = f"{prefix}.equivalent_source_atom_ids: {name!r}"
                if name in unique_ids:
                    problems.append(f"{field} already identifies a unique source atom")
                previous_owner, previous_group = hydrogen_classes.setdefault(name, (owner, group))
                if previous_owner != owner:
                    problems.append(f"{field} is assigned to different heavy atoms")
                elif previous_group != group:
                    problems.append(f"{field} has inconsistent equivalence classes")

        pdbqt_index = row["pdbqt_atom_index"]
        if pdbqt_index >= counts["pdbqt_atoms"]:
            problems.append(
                f"{prefix}.pdbqt_atom_index: index {pdbqt_index} is outside "
                f"atom_counts.pdbqt_atoms range 0..{counts['pdbqt_atoms'] - 1}"
            )
        if role in _RETAINED_ROLES or role == _HEAVY:
            if pdbqt_index in seen_pdbqt_entries:
                problems.append(
                    f"{prefix}.pdbqt_atom_index: duplicate PDBQT atom index {pdbqt_index}"
                )
            else:
                seen_pdbqt_entries.add(pdbqt_index)
            owners_by_pdbqt.setdefault(pdbqt_index, row)
        elif isinstance(role, str) and role.startswith(_MERGED_PREFIX):
            merged_by_pdbqt.setdefault(pdbqt_index, []).append(row["sdf_atom_index"])

    expected_counts = (
        ("source_heavy_atoms", heavy_count, "heavy mapping rows"),
        ("sdf_atoms", len(mappings), "mapping rows"),
        ("sdf_heavy_atoms", heavy_count, "heavy mapping rows"),
        (
            "pdbqt_atoms",
            heavy_count + retained_polar_count + retained_nonpolar_count,
            "heavy and retained-hydrogen mapping rows",
        ),
        ("pdbqt_heavy_atoms", heavy_count, "heavy mapping rows"),
        (
            "pdbqt_polar_hydrogens",
            retained_polar_count,
            "retained_polar_hydrogen mapping rows",
        ),
        (
            "pdbqt_nonpolar_hydrogens",
            retained_nonpolar_count,
            "retained_nonpolar_hydrogen mapping rows",
        ),
        (
            "merged_hydrogens",
            merged_count,
            "merged polar and merged nonpolar hydrogen mapping rows",
        ),
    )
    for field, expected, basis in expected_counts:
        got = counts[field]
        if got != expected:
            problems.append(
                f"{location}: atom_counts.{field}: expected {expected} from {basis}, got {got}"
            )

    retained_count = retained_polar_count + retained_nonpolar_count
    pdbqt_total = heavy_count + retained_count
    remarks = record["pdbqt_remarks"]
    if remarks is None:
        problems.append(
            f"{location}: pdbqt_remarks: expected the parsed REMARK facts of a prepared "
            "record, got None"
        )
    else:
        facts = (
            ("smiles", None, None, "the REMARK SMILES value"),
            ("smiles_idx", heavy_count, "heavy mapping rows", "the SMILES IDX pairs"),
            ("index_map", pdbqt_total, "the PDBQT atoms", "the INDEX MAP pairs"),
            (
                "h_parent",
                retained_count,
                "retained-hydrogen mapping rows",
                "the H PARENT pairs",
            ),
        )
        for field, expected, count_basis, null_basis in facts:
            value = remarks[field]
            if value is None:
                problems.append(
                    f"{location}: pdbqt_remarks.{field}: expected {null_basis} on a "
                    "prepared record, got None"
                )
            elif expected is not None and len(value) != expected:
                problems.append(
                    f"{location}: pdbqt_remarks.{field}: expected {expected} pairs "
                    f"from {count_basis}, got {len(value)}"
                )
        smiles_serials_by_index = _smiles_idx_problems(
            remarks["smiles_idx"],
            mappings,
            heavy_count,
            pdbqt_total,
            location,
            problems,
        )
        _index_map_problems(
            remarks["index_map"],
            mappings,
            pdbqt_total,
            location,
            problems,
        )
        _h_parent_problems(
            remarks["h_parent"],
            mappings,
            rows_by_sdf_index,
            smiles_serials_by_index,
            pdbqt_total,
            location,
            problems,
        )

    _forward_index_problems(record, mappings, location, problems)
    _reverse_index_problems(
        record, location, problems, owners_by_pdbqt, merged_by_pdbqt, pdbqt_total
    )

    for index, row in enumerate(mappings):
        role = row["role"]
        if role == _HEAVY:
            continue
        prefix = f"{location}: mappings[{index}]"
        owner_index = row["owner_sdf_atom_index"]
        owner = rows_by_sdf_index.get(owner_index)
        if owner is None:
            problems.append(
                f"{prefix}.owner_sdf_atom_index: no SDF atom has index {owner_index}"
            )
            continue
        if owner["role"] != _HEAVY:
            problems.append(
                f"{prefix}.owner_sdf_atom_index: owner index {owner_index} must reference "
                "a heavy mapping row"
            )
            continue
        if (
            isinstance(role, str)
            and role.startswith(_MERGED_PREFIX)
            and row["pdbqt_atom_index"] != owner["pdbqt_atom_index"]
        ):
            problems.append(
                f"{prefix}.pdbqt_atom_index: merged hydrogen must equal its "
                f"owner's PDBQT index {owner['pdbqt_atom_index']!r}, "
                f"got {row['pdbqt_atom_index']!r}"
            )

    return problems


def _integer_like(value: Any) -> bool:
    if isinstance(value, bool):
        return False
    if isinstance(value, int):
        return True
    return isinstance(value, float) and value.is_integer()


def _smiles_idx_problems(
    pairs: Any,
    mappings: list[Mapping[str, Any]],
    heavy_count: int,
    pdbqt_total: int,
    location: str,
    problems: list[str],
) -> dict[Any, list[Any]]:
    """Check SMILES IDX coverage and return its first-column-to-serial index."""
    serials_by_index: dict[Any, list[Any]] = {}
    if not isinstance(pairs, list):
        return serials_by_index
    expected_indices = set(range(1, heavy_count + 1))
    heavy_serials = {
        row["pdbqt_atom_index"] + 1
        for row in mappings
        if row["role"] == _HEAVY
    }
    first_positions: dict[Any, int] = {}
    serial_positions: dict[Any, int] = {}
    for position, pair in enumerate(pairs):
        prefix = f"{location}: pdbqt_remarks.smiles_idx[{position}]"
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            problems.append(f"{prefix}: expected a two-integer pair, got {pair!r}")
            continue
        first, serial = pair
        serials_by_index.setdefault(first, []).append(serial)
        if first in first_positions:
            problems.append(
                f"{prefix}.first: duplicate SMILES atom index {first!r} "
                f"(first seen at {first_positions[first]})"
            )
        else:
            first_positions[first] = position
            if first not in expected_indices:
                problems.append(
                    f"{prefix}.first: SMILES atom index {first!r} is not in "
                    f"the required 1..{heavy_count} coverage"
                )
        if serial in serial_positions:
            problems.append(
                f"{prefix}.second: duplicate PDBQT serial {serial!r} "
                f"(first seen at {serial_positions[serial]})"
            )
        else:
            serial_positions[serial] = position
            if serial not in heavy_serials:
                if (
                    _integer_like(serial)
                    and not 1 <= serial <= pdbqt_total
                ):
                    problems.append(
                        f"{prefix}.second: PDBQT serial {serial!r} is outside "
                        f"1..{pdbqt_total}"
                    )
                else:
                    problems.append(
                        f"{prefix}.second: PDBQT serial {serial!r} does not belong "
                        f"to a heavy mapping row (expected serials "
                        f"{sorted(heavy_serials)!r})"
                    )
    observed_indices = set(first_positions)
    if observed_indices != expected_indices:
        problems.append(
            f"{location}: pdbqt_remarks.smiles_idx: SMILES atom indices must cover "
            f"1..{heavy_count} each once; missing "
            f"{sorted(expected_indices - observed_indices)!r}, unexpected "
            f"{sorted(observed_indices - expected_indices)!r}"
        )
    observed_serials = set(serial_positions)
    if observed_serials != heavy_serials:
        problems.append(
            f"{location}: pdbqt_remarks.smiles_idx: PDBQT serials must cover the heavy "
            f"mapping rows {sorted(heavy_serials)!r} each once; missing "
            f"{sorted(heavy_serials - observed_serials)!r}, unexpected "
            f"{sorted(observed_serials - heavy_serials)!r}"
        )
    return serials_by_index


def _index_map_problems(
    pairs: Any,
    mappings: list[Mapping[str, Any]],
    pdbqt_total: int,
    location: str,
    problems: list[str],
) -> None:
    """Check INDEX MAP against the primary mapping rows, excluding merged hydrogens."""
    if not isinstance(pairs, list):
        return
    primary_roles = (_HEAVY, *_RETAINED_ROLES)
    expected_by_input = {
        row["sdf_atom_index"] + 1: row["pdbqt_atom_index"] + 1
        for row in mappings
        if row["role"] in primary_roles
    }
    expected_pairs = set(expected_by_input.items())
    input_positions: dict[Any, int] = {}
    serial_positions: dict[Any, int] = {}
    observed_pairs: list[tuple[Any, Any]] = []
    for position, pair in enumerate(pairs):
        prefix = f"{location}: pdbqt_remarks.index_map[{position}]"
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            problems.append(f"{prefix}: expected a two-integer pair, got {pair!r}")
            continue
        input_index, serial = pair
        observed_pairs.append((input_index, serial))
        if input_index in input_positions:
            problems.append(
                f"{prefix}.first: duplicate input atom index {input_index!r} "
                f"(first seen at {input_positions[input_index]})"
            )
        else:
            input_positions[input_index] = position
        if (
            not _integer_like(serial)
            or serial in serial_positions
            or not 1 <= serial <= pdbqt_total
        ):
            problems.append(
                f"{prefix}: PDBQT serial (second column) must be an integer in "
                f"1..{pdbqt_total} appearing once, got {serial!r}"
            )
        if _integer_like(serial):
            serial_positions.setdefault(serial, position)
        if input_index not in expected_by_input:
            if _integer_like(input_index) and 1 <= input_index <= len(mappings):
                problems.append(
                    f"{prefix}.first: input atom index {input_index!r} names a merged "
                    "hydrogen row, which is not a PDBQT atom"
                )
            else:
                problems.append(
                    f"{prefix}.first: input atom index {input_index!r} is outside "
                    f"1..{len(mappings)}"
                )
            continue
        expected_serial = expected_by_input[input_index]
        if serial != expected_serial:
            problems.append(
                f"{prefix}.second: expected PDBQT serial {expected_serial} from the "
                f"heavy/retained mapping row at SDF input {input_index!r}, got {serial!r}"
            )
    observed = set(observed_pairs)
    if observed != expected_pairs:
        problems.append(
            f"{location}: pdbqt_remarks.index_map: pairs must match every heavy or "
            "retained-hydrogen mapping row as (sdf_atom_index + 1, "
            "pdbqt_atom_index + 1); missing "
            f"{sorted(expected_pairs - observed)!r}, unexpected "
            f"{sorted(observed - expected_pairs)!r}"
        )


def _h_parent_problems(
    pairs: Any,
    mappings: list[Mapping[str, Any]],
    rows_by_sdf_index: Mapping[Any, Mapping[str, Any]],
    smiles_serials_by_index: Mapping[Any, list[Any]],
    pdbqt_total: int,
    location: str,
    problems: list[str],
) -> None:
    """Check H PARENT children and link each parent to the hydrogen's heavy owner."""
    if not isinstance(pairs, list):
        return
    retained_by_serial: dict[Any, list[Mapping[str, Any]]] = {}
    for row in mappings:
        if row["role"] in _RETAINED_ROLES:
            retained_by_serial.setdefault(row["pdbqt_atom_index"] + 1, []).append(row)
    heavy_serials = {
        row["pdbqt_atom_index"] + 1
        for row in mappings
        if row["role"] == _HEAVY
    }
    child_positions: dict[Any, int] = {}
    for position, pair in enumerate(pairs):
        prefix = f"{location}: pdbqt_remarks.h_parent[{position}]"
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            problems.append(f"{prefix}: expected a two-integer pair, got {pair!r}")
            continue
        parent_index, child_serial = pair
        if child_serial in child_positions:
            problems.append(
                f"{prefix}.second: duplicate retained-hydrogen child serial "
                f"{child_serial!r} (first seen at {child_positions[child_serial]})"
            )
        else:
            child_positions[child_serial] = position
        retained_rows = retained_by_serial.get(child_serial, [])
        if not retained_rows:
            if child_serial in heavy_serials:
                problems.append(
                    f"{prefix}.second: child serial {child_serial!r} names a heavy "
                    "mapping row, not a retained hydrogen"
                )
            elif (
                _integer_like(child_serial)
                and not 1 <= child_serial <= pdbqt_total
            ):
                problems.append(
                    f"{prefix}.second: child serial {child_serial!r} is outside "
                    f"1..{pdbqt_total}"
                )
            else:
                problems.append(
                    f"{prefix}.second: child serial {child_serial!r} does not name "
                    "a retained-hydrogen mapping row"
                )
            continue
        if len(retained_rows) != 1:
            continue
        row = retained_rows[0]
        owner = rows_by_sdf_index.get(row["owner_sdf_atom_index"])
        if owner is None or owner["role"] != _HEAVY:
            continue
        parent_serials = smiles_serials_by_index.get(parent_index, [])
        if not parent_serials:
            problems.append(
                f"{prefix}.first: parent SMILES atom index {parent_index!r} is "
                "not present in REMARK SMILES IDX"
            )
            continue
        if len(parent_serials) != 1:
            problems.append(
                f"{prefix}.first: parent SMILES atom index {parent_index!r} must "
                f"have one REMARK SMILES IDX serial, got {parent_serials!r}"
            )
            continue
        owner_serial = owner["pdbqt_atom_index"] + 1
        if parent_serials[0] != owner_serial:
            problems.append(
                f"{prefix}: parent SMILES atom {parent_index!r} maps to PDBQT "
                f"serial {parent_serials[0]!r}, but child serial {child_serial!r} "
                f"belongs to SDF atom {row['sdf_atom_index']!r}, whose owner SDF "
                f"atom {owner['sdf_atom_index']!r} is PDBQT serial {owner_serial!r}"
            )
    expected_children = set(retained_by_serial)
    observed_children = set(child_positions)
    if observed_children != expected_children:
        problems.append(
            f"{location}: pdbqt_remarks.h_parent: child PDBQT serials must match "
            "the retained-hydrogen mapping rows exactly once; missing "
            f"{sorted(expected_children - observed_children)!r}, unexpected "
            f"{sorted(observed_children - expected_children)!r}"
        )


def _forward_index_problems(
    record: Mapping[str, Any],
    mappings: list[Mapping[str, Any]],
    location: str,
    problems: list[str],
) -> None:
    """The forward index must repeat the mapping rows entry by entry."""
    forward = record["sdf_to_pdbqt"]
    if not isinstance(forward, list):
        problems.append(
            f"{location}: sdf_to_pdbqt: expected one entry per mapping row, "
            f"got {forward!r}"
        )
        return
    if len(forward) != len(mappings):
        problems.append(
            f"{location}: sdf_to_pdbqt: expected {len(mappings)} entries from the "
            f"mapping rows, got {len(forward)}"
        )
        return
    for index, (entry, row) in enumerate(zip(forward, mappings, strict=True)):
        prefix = f"{location}: sdf_to_pdbqt[{index}]"
        expected = (
            ("sdf_atom_index", index),
            ("pdbqt_atom_index", row["pdbqt_atom_index"]),
            ("role", row["role"]),
        )
        for field, value in expected:
            got = entry.get(field) if isinstance(entry, Mapping) else None
            if got != value:
                problems.append(
                    f"{prefix}.{field}: expected {value!r} from mappings[{index}], "
                    f"got {got!r}"
                )


def _reverse_index_problems(
    record: Mapping[str, Any],
    location: str,
    problems: list[str],
    owners_by_pdbqt: Mapping[Any, Mapping[str, Any]],
    merged_by_pdbqt: Mapping[Any, list[Any]],
    pdbqt_total: int,
) -> None:
    """The reverse index must cover every PDBQT atom with its retained row and merged
    hydrogens, in PDBQT order."""
    reverse = record["pdbqt_to_sdf"]
    if not isinstance(reverse, list):
        problems.append(
            f"{location}: pdbqt_to_sdf: expected one entry per PDBQT atom, got {reverse!r}"
        )
        return
    if len(reverse) != pdbqt_total:
        problems.append(
            f"{location}: pdbqt_to_sdf: expected {pdbqt_total} entries covering PDBQT "
            f"atoms 0..{pdbqt_total - 1}, got {len(reverse)}"
        )
        return
    for index, entry in enumerate(reverse):
        prefix = f"{location}: pdbqt_to_sdf[{index}]"
        owner = owners_by_pdbqt.get(index)
        if owner is None:
            problems.append(
                f"{prefix}: no heavy or retained-hydrogen mapping row has PDBQT atom "
                f"index {index}"
            )
            continue
        expected = (
            ("pdbqt_atom_index", index),
            ("sdf_atom_index", owner["sdf_atom_index"]),
            ("role", owner["role"]),
            ("merged_hydrogen_sdf_indices", sorted(merged_by_pdbqt.get(index, []))),
        )
        for field, value in expected:
            got = entry.get(field) if isinstance(entry, Mapping) else None
            if got != value:
                problems.append(
                    f"{prefix}.{field}: expected {value!r} from the mapping rows, "
                    f"got {got!r}"
                )


__all__ = ["atom_count_problems"]
