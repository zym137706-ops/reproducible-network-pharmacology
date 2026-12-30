"""Internal count and coordinate checks for a schema-valid cross-check report.

This module deliberately does not import :mod:`rnp.docking.crosscheck`.
"""

from __future__ import annotations

_IDENTITY_PARTIES = {
    "sdf_atoms": ("sdf", "mapping"),
    "heavy_atoms": ("source", "sdf", "mapping", "pdbqt", "rebuilt"),
    "sdf_hydrogens": ("record", "sdf"),
    "source_hydrogens": ("source", "record", "sdf"),
    "pdbqt_atoms": ("mapping", "pdbqt", "rebuilt"),
    "pdbqt_polar_hydrogens": ("mapping", "pdbqt", "rebuilt"),
    "pdbqt_nonpolar_hydrogens": ("mapping", "pdbqt", "rebuilt"),
    "pdbqt_retained_hydrogens": ("mapping", "pdbqt", "rebuilt"),
    "merged_hydrogens": ("mapping", "rebuilt"),
    "hydrogen_accounting": ("sdf", "mapping", "rebuilt"),
}


def _sum(left: int | None, right: int | None) -> int | None:
    if left is None or right is None:
        return None
    return left + right


def _identity_values(evidence: dict) -> dict[str, dict[str, int | None]]:
    sdf = evidence["sdf"]
    record = evidence["record"]
    source = evidence["source"]
    mapping = evidence["mapping"]
    pdbqt = evidence["pdbqt"]
    rebuilt = evidence["rebuilt"]
    polar = None if pdbqt is None else pdbqt["polar_hydrogens"]
    nonpolar = None if pdbqt is None else pdbqt["nonpolar_hydrogens"]
    return {
        "sdf_atoms": {"sdf": sdf["atoms"], "mapping": mapping["sdf_atoms"]},
        "heavy_atoms": {
            "source": source["heavy_atoms"],
            "sdf": sdf["heavy_atoms"],
            "mapping": mapping["sdf_heavy_atoms"],
            "pdbqt": None if pdbqt is None else pdbqt["heavy_atoms"],
            "rebuilt": None if rebuilt is None else rebuilt["heavy_atoms"],
        },
        "sdf_hydrogens": {
            "record": record["explicit_hydrogen_count"],
            "sdf": sdf["hydrogens"],
        },
        "source_hydrogens": {
            "source": source["hydrogens"],
            "record": record["explicit_hydrogen_count"],
            "sdf": sdf["hydrogens"],
        },
        "pdbqt_atoms": {
            "mapping": mapping["pdbqt_atoms"],
            "pdbqt": None if pdbqt is None else pdbqt["atoms"],
            "rebuilt": None if rebuilt is None else rebuilt["atom_count"],
        },
        "pdbqt_polar_hydrogens": {
            "mapping": mapping["pdbqt_polar_hydrogens"],
            "pdbqt": polar,
            "rebuilt": None if rebuilt is None else rebuilt["retained_polar_hydrogens"],
        },
        "pdbqt_nonpolar_hydrogens": {
            "mapping": mapping["pdbqt_nonpolar_hydrogens"],
            "pdbqt": nonpolar,
            "rebuilt": None if rebuilt is None else rebuilt["retained_nonpolar_hydrogens"],
        },
        "pdbqt_retained_hydrogens": {
            "mapping": (
                mapping["pdbqt_polar_hydrogens"] + mapping["pdbqt_nonpolar_hydrogens"]
            ),
            "pdbqt": _sum(polar, nonpolar),
            "rebuilt": (
                None
                if rebuilt is None
                else rebuilt["retained_polar_hydrogens"]
                + rebuilt["retained_nonpolar_hydrogens"]
            ),
        },
        "merged_hydrogens": {
            "mapping": mapping["merged_hydrogens"],
            "rebuilt": None if rebuilt is None else rebuilt["merged_hydrogens"],
        },
        "hydrogen_accounting": {
            "sdf": sdf["hydrogens"],
            "mapping": (
                mapping["pdbqt_polar_hydrogens"]
                + mapping["pdbqt_nonpolar_hydrogens"]
                + mapping["merged_hydrogens"]
            ),
            "rebuilt": (
                None
                if rebuilt is None
                else rebuilt["retained_polar_hydrogens"]
                + rebuilt["retained_nonpolar_hydrogens"]
                + rebuilt["merged_hydrogens"]
            ),
        },
    }


def _equal(values: list[int | None]) -> bool | None:
    if any(value is None for value in values):
        return None
    return len(set(values)) <= 1


def _count_problems(record: dict, location: str) -> list[str]:
    check = record["checks"]["atom_counts_match"]
    evidence = check["evidence"]
    sdf = evidence["sdf"]
    mapping = evidence["mapping"]
    pdbqt = evidence["pdbqt"]
    rebuilt = evidence["rebuilt"]
    rebuild = record["rebuild"]
    problems: list[str] = []
    base = "checks.atom_counts_match.evidence"

    if sdf["atoms"] != sdf["heavy_atoms"] + sdf["hydrogens"]:
        problems.append(
            f"{location}: {base}.sdf.atoms: does not equal heavy_atoms + hydrogens"
        )
    heavy_values = {
        "source_heavy_atoms": mapping["source_heavy_atoms"],
        "sdf_heavy_atoms": mapping["sdf_heavy_atoms"],
        "pdbqt_heavy_atoms": mapping["pdbqt_heavy_atoms"],
    }
    if len(set(heavy_values.values())) != 1:
        problems.append(
            f"{location}: {base}.mapping: source_heavy_atoms, sdf_heavy_atoms and "
            f"pdbqt_heavy_atoms must be equal, got {heavy_values!r}"
        )
    retained = (
        mapping["pdbqt_polar_hydrogens"] + mapping["pdbqt_nonpolar_hydrogens"]
    )
    if mapping["rows"] != mapping["sdf_atoms"]:
        problems.append(f"{location}: {base}.mapping: rows does not equal sdf_atoms")
    if mapping["sdf_atoms"] != mapping["sdf_heavy_atoms"] + retained + mapping["merged_hydrogens"]:
        problems.append(
            f"{location}: {base}.mapping.sdf_atoms: does not equal sdf_heavy_atoms + "
            "pdbqt_polar_hydrogens + pdbqt_nonpolar_hydrogens + merged_hydrogens"
        )
    if mapping["pdbqt_atoms"] != mapping["pdbqt_heavy_atoms"] + retained:
        problems.append(
            f"{location}: {base}.mapping.pdbqt_atoms: does not equal pdbqt_heavy_atoms + "
            "pdbqt_polar_hydrogens + pdbqt_nonpolar_hydrogens"
        )
    if mapping["rows"] != mapping["pdbqt_heavy_atoms"] + retained + mapping["merged_hydrogens"]:
        problems.append(
            f"{location}: {base}.mapping: rows does not equal the sum of heavy, retained "
            "and merged hydrogens"
        )

    if pdbqt is not None and pdbqt["atoms"] != (
        pdbqt["heavy_atoms"] + pdbqt["polar_hydrogens"] + pdbqt["nonpolar_hydrogens"]
    ):
        problems.append(
            f"{location}: {base}.pdbqt.atoms: does not equal heavy_atoms + "
            "polar_hydrogens + nonpolar_hydrogens"
        )
    if rebuilt is not None:
        if rebuilt["atom_count"] != rebuilt["heavy_atoms"] + rebuilt["hydrogen_atoms"]:
            problems.append(
                f"{location}: {base}.rebuilt.atom_count: does not equal heavy_atoms + "
                "hydrogen_atoms"
            )
        if rebuilt["hydrogen_atoms"] != (
            rebuilt["retained_polar_hydrogens"]
            + rebuilt["retained_nonpolar_hydrogens"]
        ):
            problems.append(
                f"{location}: {base}.rebuilt.hydrogen_atoms: does not equal "
                "retained_polar_hydrogens + retained_nonpolar_hydrogens"
            )

    if (pdbqt is not None) != rebuild["structure_present"]:
        problems.append(
            f"{location}: {base}.pdbqt: must be present exactly when "
            "rebuild.structure_present is true"
        )
    if (rebuilt is not None) != rebuild["molecule_present"]:
        problems.append(
            f"{location}: {base}.rebuilt: must be present exactly when "
            "rebuild.molecule_present is true"
        )

    expected = _identity_values(evidence)
    identities = evidence["identities"]
    names = [entry["name"] for entry in identities]
    if names != list(_IDENTITY_PARTIES):
        problems.append(
            f"{location}: {base}.identities: expected the fixed identity order "
            f"{list(_IDENTITY_PARTIES)}"
        )
    by_name = {entry["name"]: entry for entry in identities}
    for name, expected_parties in _IDENTITY_PARTIES.items():
        entry = by_name.get(name)
        if entry is None:
            continue
        parties = [party["party"] for party in entry["parties"]]
        if tuple(parties) != expected_parties:
            problems.append(
                f"{location}: {base}.identities[{name}].parties: expected parties "
                f"{list(expected_parties)}"
            )
            continue
        values = [party["value"] for party in entry["parties"]]
        expected_equal = _equal(values)
        if entry["equal"] != expected_equal:
            problems.append(
                f"{location}: {base}.identities[{name}].equal: expected {expected_equal!r}"
            )
        for party in entry["parties"]:
            expected_value = expected[name][party["party"]]
            if party["value"] != expected_value:
                problems.append(
                    f"{location}: {base}.identities[{name}].{party['party']}: value "
                    f"{party['value']!r} differs from the evidence value {expected_value!r}"
                )

    bookkeeping = evidence["hydrogen_bookkeeping_mismatches"]
    bookkeeping_path = f"{base}.hydrogen_bookkeeping_mismatches"
    if bookkeeping != sorted(bookkeeping, key=lambda entry: entry["pdbqt_atom_index"]):
        problems.append(
            f"{location}: {bookkeeping_path}: expected sorted by pdbqt_atom_index"
        )
    indices = [entry["pdbqt_atom_index"] for entry in bookkeeping]
    if len(set(indices)) != len(indices):
        problems.append(f"{location}: {bookkeeping_path}: duplicate pdbqt_atom_index")
    if rebuilt is None and bookkeeping:
        problems.append(
            f"{location}: {bookkeeping_path}: must be empty without a rebuilt molecule"
        )
    for entry in bookkeeping:
        index = entry["pdbqt_atom_index"]
        if not 0 <= index < mapping["pdbqt_atoms"]:
            problems.append(
                f"{location}: {bookkeeping_path}: pdbqt_atom_index: {index} is outside "
                f"0..{mapping['pdbqt_atoms'] - 1}"
            )
        rebuilt_hydrogens = entry["rebuilt_hydrogens"]
        if rebuilt is not None and rebuilt_hydrogens is None:
            problems.append(
                f"{location}: {bookkeeping_path}[{index}].rebuilt_hydrogens: expected an "
                "integer when the rebuilt molecule is present"
            )
        if (
            rebuilt_hydrogens is not None
            and entry["mapping_hydrogens"] == rebuilt_hydrogens
        ):
            problems.append(
                f"{location}: {bookkeeping_path}[{index}]: mapping_hydrogens and "
                "rebuilt_hydrogens are equal"
            )

    mismatched = [
        name
        for name, expected_parties in _IDENTITY_PARTIES.items()
        if _equal([expected[name][party] for party in expected_parties]) is False
    ]
    has_differences = bool(mismatched) or bool(bookkeeping)
    status = rebuild["status"]
    if status == "failed" or has_differences:
        expected_verdict = "failed"
    elif status == "insufficient_information":
        expected_verdict = "not_evaluable"
    else:
        expected_verdict = "passed"
    if check["verdict"] != expected_verdict:
        problems.append(
            f"{location}: checks.atom_counts_match.verdict: expected "
            f"{expected_verdict!r} from rebuild status {status!r} and unequal identities "
            f"{mismatched!r}"
        )
    return problems


def _coordinate_problems(record: dict, location: str) -> list[str]:
    evidence = record["checks"]["atom_counts_match"]["evidence"]
    coordinates = record["coordinates"]
    mapping_atoms = evidence["mapping"]["pdbqt_atoms"]
    sdf_atoms = evidence["sdf"]["atoms"]
    verdict = coordinates["verdict"]
    compared = coordinates["compared_atoms"]
    deviation = coordinates["max_deviation_angstrom"]
    worst = coordinates["max_deviation_atoms"]
    tolerance = coordinates["declared_coordinate_tolerance_angstrom"]
    pdbqt = evidence["pdbqt"]
    problems: list[str] = []

    if not (tolerance > 0):
        problems.append(
            f"{location}: coordinates.declared_coordinate_tolerance_angstrom: expected a "
            "positive number"
        )
    if compared > 0:
        if compared != mapping_atoms:
            problems.append(
                f"{location}: coordinates.compared_atoms: expected {mapping_atoms} from "
                f"the mapping, got {compared}"
            )
        if pdbqt is not None and compared != pdbqt["atoms"]:
            problems.append(
                f"{location}: coordinates.compared_atoms: expected {pdbqt['atoms']} from "
                f"the PDBQT evidence, got {compared}"
            )
    if (deviation is None) != (worst is None):
        problems.append(
            f"{location}: coordinates: max_deviation_angstrom and max_deviation_atoms "
            "must be null together or present together"
        )

    if verdict == "passed":
        if compared < 1:
            problems.append(f"{location}: coordinates.compared_atoms: expected at least 1")
        if deviation is None or not (0 <= deviation <= tolerance):
            problems.append(
                f"{location}: coordinates.max_deviation_angstrom: {deviation!r} is outside "
                f"0..{tolerance!r} for a passed comparison"
            )
        if worst is None:
            problems.append(f"{location}: coordinates.max_deviation_atoms: missing")
    elif verdict == "failed":
        if compared == 0:
            if deviation is not None or worst is not None:
                problems.append(
                    f"{location}: coordinates: a failed comparison with 0 compared atoms "
                    "must have null deviation values"
                )
        else:
            if deviation is None or not (deviation > tolerance):
                problems.append(
                    f"{location}: coordinates.max_deviation_angstrom: {deviation!r} does "
                    f"not exceed the tolerance {tolerance!r} for a failed comparison"
                )
            if worst is None:
                problems.append(
                    f"{location}: coordinates.max_deviation_atoms: expected an index pair "
                    "when compared_atoms > 0"
                )
    elif compared != 0 or deviation is not None or worst is not None:
        problems.append(
            f"{location}: coordinates: a not_evaluable comparison must have 0 compared "
            "atoms and null deviation values"
        )

    if worst is not None:
        pdbqt_index = worst["pdbqt_atom_index"]
        sdf_index = worst["sdf_atom_index"]
        if not 0 <= pdbqt_index < mapping_atoms:
            problems.append(
                f"{location}: coordinates.max_deviation_atoms.pdbqt_atom_index: "
                f"{pdbqt_index} is outside 0..{mapping_atoms - 1}"
            )
        if not 0 <= sdf_index < sdf_atoms:
            problems.append(
                f"{location}: coordinates.max_deviation_atoms.sdf_atom_index: "
                f"{sdf_index} is outside 0..{sdf_atoms - 1}"
            )
    return problems


def problems(record: dict, location: str) -> list[str]:
    """Return count, identity and coordinate relationship problems beyond the schema."""
    found = _count_problems(record, location)
    found.extend(_coordinate_problems(record, location))
    return sorted(set(found))


__all__ = ["problems"]
