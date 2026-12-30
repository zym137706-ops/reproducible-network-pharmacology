"""Cross-record checks for one mapping, rebuild report and cross-check report."""

from __future__ import annotations

import math
from typing import Any

_MERGED_ROLES = frozenset(("merged_polar_hydrogen", "merged_nonpolar_hydrogen"))


def _index(value: Any) -> int | None:
    if isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value if value >= 0 else None
    if isinstance(value, float) and value.is_integer() and value >= 0:
        return int(value)
    return None


def _round3(value: float) -> float:
    rounded = round(float(value), 3)
    return 0.0 if rounded == 0.0 else rounded


def _mapping_indexes(
    mapping: dict[str, Any],
) -> tuple[dict[int, int], dict[int, int], set[int]]:
    """Return unambiguous PDBQT->SDF, source->SDF and source-heavy indexes."""
    pdbqt_to_sdf: dict[int, int] = {}
    source_to_sdf: dict[int, int] = {}
    source_heavy: set[int] = set()
    pdbqt_conflicts: set[int] = set()
    source_conflicts: set[int] = set()
    for row in mapping["mappings"]:
        sdf = _index(row["sdf_atom_index"])
        pdbqt = _index(row["pdbqt_atom_index"])
        source = _index(row["source_atom_index"])
        if sdf is None or pdbqt is None:
            continue
        if row["role"] not in _MERGED_ROLES:
            previous = pdbqt_to_sdf.get(pdbqt)
            if previous is not None and previous != sdf:
                pdbqt_conflicts.add(pdbqt)
            else:
                pdbqt_to_sdf[pdbqt] = sdf
        if source is None:
            continue
        previous = source_to_sdf.get(source)
        if previous is not None and previous != sdf:
            source_conflicts.add(source)
        else:
            source_to_sdf[source] = sdf
        if row["role"] == "heavy":
            source_heavy.add(source)
    for index in pdbqt_conflicts:
        pdbqt_to_sdf.pop(index, None)
    for index in source_conflicts:
        source_to_sdf.pop(index, None)
        source_heavy.discard(index)
    return pdbqt_to_sdf, source_to_sdf, source_heavy


def _atoms_by_pdbqt(molecule: dict[str, Any]) -> dict[int, dict[str, Any]] | None:
    atoms: dict[int, dict[str, Any]] = {}
    for atom in molecule["atoms"]:
        index = _index(atom["pdbqt_atom_index"])
        if index is None or index in atoms:
            return None
        atoms[index] = atom
    return atoms


def _mapped_bonds(
    molecule: dict[str, Any],
    atoms: dict[int, dict[str, Any]],
    pdbqt_to_sdf: dict[int, int],
) -> list[tuple[tuple[int, int], str, bool]] | None:
    mapped: list[tuple[tuple[int, int], str, bool]] = []
    seen: set[tuple[int, int]] = set()
    for bond in molecule["bonds"]:
        first, second = _index(bond["atom_1"]), _index(bond["atom_2"])
        if first is None or second is None:
            return None
        first_atom = atoms.get(first)
        second_atom = atoms.get(second)
        sdf_first = pdbqt_to_sdf.get(first)
        sdf_second = pdbqt_to_sdf.get(second)
        if first_atom is None or second_atom is None or sdf_first is None or sdf_second is None:
            return None
        pair = (min(sdf_first, sdf_second), max(sdf_first, sdf_second))
        if pair in seen:
            return None
        seen.add(pair)
        heavy = first_atom["element"] != "H" and second_atom["element"] != "H"
        mapped.append((pair, bond["bond_type"], heavy))
    return sorted(mapped)


def _source_problems(
    cross: dict[str, Any],
    source_to_sdf: dict[int, int],
    source_heavy: set[int],
    location: str,
    found: list[str],
) -> None:
    graph = cross["checks"]["heavy_atom_graph_match"]
    source = graph["evidence"]["source"]
    if source is not None:
        mapped: list[list[int]] = []
        missing = False
        path = "checks.heavy_atom_graph_match.evidence.source.heavy_bonds_by_source_index"
        for position, pair in enumerate(source["heavy_bonds_by_source_index"]):
            first, second = pair
            sdf_first = source_to_sdf.get(first) if first in source_heavy else None
            sdf_second = source_to_sdf.get(second) if second in source_heavy else None
            if sdf_first is None or sdf_second is None:
                found.append(
                    f"{location}: {path}[{position}]: source endpoints {pair!r} have no "
                    "source_heavy_atom mapping to SDF atoms"
                )
                missing = True
            else:
                mapped.append([min(sdf_first, sdf_second), max(sdf_first, sdf_second)])
        if not missing:
            mapped.sort()
            sdf_edges = graph["evidence"]["sdf"]["heavy_bonds_by_sdf_index"]
            if mapped != sdf_edges and graph["verdict"] != "failed":
                found.append(
                    f"{location}: checks.heavy_atom_graph_match.verdict: "
                    f"{graph['verdict']!r} is inconsistent with mapped source heavy graph "
                    f"{mapped!r} and SDF heavy graph {sdf_edges!r}; expected 'failed'"
                )

    formal = cross["checks"]["formal_charges_match"]
    source_charges = formal["evidence"]["source"]["charged_atoms_by_source_index"]
    if source_charges is not None:
        mapped_charges: list[list[int]] = []
        missing = False
        path = "checks.formal_charges_match.evidence.source.charged_atoms_by_source_index"
        for position, entry in enumerate(source_charges):
            sdf = source_to_sdf.get(entry[0])
            if sdf is None:
                found.append(
                    f"{location}: {path}[{position}]: source atom {entry[0]!r} has no "
                    "mapping to an SDF atom"
                )
                missing = True
            else:
                mapped_charges.append([sdf, entry[1]])
        if not missing and not formal["evidence"]["record"]["net_charge_change_declared"]:
            mapped_charges.sort()
            sdf_charges = formal["evidence"]["sdf"]["charged_atoms_by_sdf_index"]
            if mapped_charges != sdf_charges and formal["verdict"] != "failed":
                found.append(
                    f"{location}: checks.formal_charges_match.verdict: "
                    f"{formal['verdict']!r} is inconsistent with mapped source charges "
                    f"{mapped_charges!r} and SDF charges {sdf_charges!r}; expected 'failed'"
                )

    stereo = cross["checks"]["stereochemistry_match"]
    source_stereo = stereo["evidence"]["source"]
    if source_stereo is not None:
        mapped_atoms: list[list[Any]] = []
        mapped_bonds: list[list[Any]] = []
        missing = False
        atom_path = "checks.stereochemistry_match.evidence.source.declared_atoms_by_source_index"
        for position, entry in enumerate(source_stereo["declared_atoms_by_source_index"]):
            sdf = source_to_sdf.get(_index(entry[0]))
            if sdf is None:
                found.append(
                    f"{location}: {atom_path}[{position}]: source atom {entry[0]!r} has "
                    "no mapping to an SDF atom"
                )
                missing = True
            else:
                mapped_atoms.append([sdf, entry[1]])
        bond_path = "checks.stereochemistry_match.evidence.source.declared_bonds_by_source_index"
        for position, entry in enumerate(source_stereo["declared_bonds_by_source_index"]):
            first = source_to_sdf.get(_index(entry[0]))
            second = source_to_sdf.get(_index(entry[1]))
            if first is None or second is None:
                found.append(
                    f"{location}: {bond_path}[{position}]: source endpoints "
                    f"{[entry[0], entry[1]]!r} have no mapping to SDF atoms"
                )
                missing = True
            else:
                mapped_bonds.append([min(first, second), max(first, second), entry[2]])
        if not missing and stereo["evidence"]["record"]["status"] == "preserved":
            sdf_evidence = stereo["evidence"]["sdf"]
            sdf_atoms = dict(sdf_evidence["perceived_atoms_by_sdf_index"])
            sdf_bonds = {
                (entry[0], entry[1]): entry[2]
                for entry in sdf_evidence["perceived_bonds_by_sdf_index"]
            }
            differs = any(sdf_atoms.get(entry[0]) != entry[1] for entry in mapped_atoms)
            differs = differs or any(
                sdf_bonds.get((entry[0], entry[1])) != entry[2] for entry in mapped_bonds
            )
            if differs and stereo["verdict"] != "failed":
                found.append(
                    f"{location}: checks.stereochemistry_match.verdict: "
                    f"{stereo['verdict']!r} is inconsistent with the mapped source stereo; "
                    "expected 'failed'"
                )


def _partial_charge_problems(
    rebuild: dict[str, Any],
    cross: dict[str, Any],
    location: str,
    found: list[str],
) -> None:
    structure = rebuild["structure"]
    if structure is None:
        return
    charges: list[float] = []
    for index, atom in enumerate(structure["atoms"]):
        value = atom["partial_charge"]
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return
        # A signed PDBQT charge occupies eight columns with three decimal places.
        # Reject invalid values before fsum, even when each float alone is finite.
        if not -1000 < value < 1000:
            found.append(
                f"{location}: rebuild.structure.atoms[{index}].partial_charge: "
                "not representable in the PDBQT charge field"
            )
            return
        charges.append(float(value))
    non_finite = sorted(index for index, value in enumerate(charges) if not math.isfinite(value))
    finite = [value for value in charges if math.isfinite(value)]
    expected = {
        "pdbqt_atoms": len(charges),
        "non_finite_charges": non_finite,
        "min_charge": min(finite) if finite else None,
        "max_charge": max(finite) if finite else None,
        "sum_charge": (_round3(math.fsum(finite)) if len(finite) == len(charges) else None),
    }
    evidence = cross["checks"]["partial_charges_valid"]["evidence"]
    for field, value in expected.items():
        if evidence[field] != value:
            found.append(
                f"{location}: checks.partial_charges_valid.evidence.{field}: expected "
                f"{value!r} from rebuild.structure atoms, got {evidence[field]!r}"
            )


def _torsion_problems(
    rebuild: dict[str, Any],
    cross: dict[str, Any],
    pdbqt_to_sdf: dict[int, int],
    location: str,
    found: list[str],
) -> None:
    structure = rebuild["structure"]
    if structure is None:
        return
    actual_tree = cross["checks"]["heavy_atom_graph_match"]["evidence"]["torsion_tree"]
    if actual_tree is not None:
        branches = structure["torsion_tree"]["branches"]
        edges: set[tuple[int, int]] = set()
        for branch in branches:
            first = pdbqt_to_sdf.get(branch["parent"])
            second = pdbqt_to_sdf.get(branch["first"])
            if first is None or second is None:
                return
            edges.add((min(first, second), max(first, second)))
        expected_edges = [list(edge) for edge in sorted(edges)]
        if actual_tree["branch_count"] != len(branches):
            found.append(
                f"{location}: checks.heavy_atom_graph_match.evidence.torsion_tree."
                f"branch_count: expected {len(branches)!r} from rebuild.structure, got "
                f"{actual_tree['branch_count']!r}"
            )
        if actual_tree["branch_edges_by_sdf_index"] != expected_edges:
            found.append(
                f"{location}: checks.heavy_atom_graph_match.evidence.torsion_tree."
                f"branch_edges_by_sdf_index: expected {expected_edges!r} from "
                f"rebuild.structure, got "
                f"{actual_tree['branch_edges_by_sdf_index']!r}"
            )


def _molecule_problems(
    rebuild: dict[str, Any],
    cross: dict[str, Any],
    pdbqt_to_sdf: dict[int, int],
    location: str,
    found: list[str],
) -> None:
    molecule = rebuild["molecule"]
    if molecule is None:
        return
    checks = cross["checks"]

    atoms = _atoms_by_pdbqt(molecule)
    if atoms is None:
        return
    mapped_bonds = _mapped_bonds(molecule, atoms, pdbqt_to_sdf)
    heavy_atoms = sum(atom["element"] != "H" for atom in atoms.values())
    actual_heavy = checks["heavy_atom_graph_match"]["evidence"]["rebuilt"]
    if actual_heavy is not None:
        if actual_heavy["heavy_atoms"] != heavy_atoms:
            found.append(
                f"{location}: checks.heavy_atom_graph_match.evidence.rebuilt.heavy_atoms: "
                f"expected {heavy_atoms!r} from rebuild.molecule, got "
                f"{actual_heavy['heavy_atoms']!r}"
            )
        if mapped_bonds is not None:
            expected = [list(pair) for pair, _kind, heavy in mapped_bonds if heavy]
            if actual_heavy["heavy_bonds_by_sdf_index"] != expected:
                found.append(
                    f"{location}: checks.heavy_atom_graph_match.evidence.rebuilt."
                    f"heavy_bonds_by_sdf_index: expected {expected!r} from "
                    f"rebuild.molecule and mapping, got "
                    f"{actual_heavy['heavy_bonds_by_sdf_index']!r}"
                )

    if mapped_bonds is not None:
        actual_bonds = checks["bond_orders_match"]["evidence"]["rebuilt"]
        expected_bonds = [
            {"atoms": list(pair), "bond_type": kind} for pair, kind, _heavy in mapped_bonds
        ]
        if actual_bonds is not None and actual_bonds["bonds_by_sdf_index"] != expected_bonds:
            found.append(
                f"{location}: checks.bond_orders_match.evidence.rebuilt."
                f"bonds_by_sdf_index: expected {expected_bonds!r} from rebuild.molecule "
                f"and mapping, got {actual_bonds['bonds_by_sdf_index']!r}"
            )

        actual_aromatic = checks["aromaticity_match"]["evidence"]["rebuilt"]
        if actual_aromatic is not None:
            expected_aromatic_bonds = [
                list(pair) for pair, kind, _heavy in mapped_bonds if kind == "aromatic"
            ]
            if actual_aromatic["aromatic_bonds_by_sdf_index"] != expected_aromatic_bonds:
                found.append(
                    f"{location}: checks.aromaticity_match.evidence.rebuilt."
                    f"aromatic_bonds_by_sdf_index: expected "
                    f"{expected_aromatic_bonds!r} from rebuild.molecule and mapping, got "
                    f"{actual_aromatic['aromatic_bonds_by_sdf_index']!r}"
                )

    aromatic_atoms: list[int] = []
    aromatic_ok = True
    for index, atom in sorted(atoms.items()):
        if not atom["aromatic"]:
            continue
        sdf = pdbqt_to_sdf.get(index)
        if sdf is None:
            aromatic_ok = False
            break
        aromatic_atoms.append(sdf)
    actual_aromatic = checks["aromaticity_match"]["evidence"]["rebuilt"]
    if aromatic_ok and actual_aromatic is not None:
        expected = sorted(aromatic_atoms)
        if actual_aromatic["aromatic_atoms_by_sdf_index"] != expected:
            found.append(
                f"{location}: checks.aromaticity_match.evidence.rebuilt."
                f"aromatic_atoms_by_sdf_index: expected {expected!r} from "
                f"rebuild.molecule and mapping, got "
                f"{actual_aromatic['aromatic_atoms_by_sdf_index']!r}"
            )

    actual_formal = checks["formal_charges_match"]["evidence"]["rebuilt"]
    if actual_formal is not None:
        if actual_formal["net_charge"] != molecule["formal_charge"]:
            found.append(
                f"{location}: checks.formal_charges_match.evidence.rebuilt.net_charge: "
                f"expected {molecule['formal_charge']!r} from rebuild.molecule, got "
                f"{actual_formal['net_charge']!r}"
            )
        charged: list[list[int]] = []
        charged_ok = True
        for index, atom in sorted(atoms.items()):
            if atom["formal_charge"] == 0:
                continue
            sdf = pdbqt_to_sdf.get(index)
            if sdf is None:
                charged_ok = False
                break
            charged.append([sdf, atom["formal_charge"]])
        if charged_ok and actual_formal["charged_atoms_by_sdf_index"] != sorted(charged):
            found.append(
                f"{location}: checks.formal_charges_match.evidence.rebuilt."
                f"charged_atoms_by_sdf_index: expected {sorted(charged)!r} from "
                f"rebuild.molecule and mapping, got "
                f"{actual_formal['charged_atoms_by_sdf_index']!r}"
            )

    stereo = _mapped_stereo(molecule, pdbqt_to_sdf)
    actual_stereo = checks["stereochemistry_match"]["evidence"]["rebuilt"]
    if stereo is not None and actual_stereo is not None:
        for field, expected in stereo.items():
            if actual_stereo[field] != expected:
                found.append(
                    f"{location}: checks.stereochemistry_match.evidence.rebuilt.{field}: "
                    f"expected {expected!r} from rebuild.molecule and mapping, got "
                    f"{actual_stereo[field]!r}"
                )


def _mapped_stereo(
    molecule: dict[str, Any], pdbqt_to_sdf: dict[int, int]
) -> dict[str, list[list[Any]]] | None:
    declared_atoms: list[list[Any]] = []
    perceived_atoms: list[list[Any]] = []
    declared_bonds: list[list[Any]] = []
    perceived_bonds: list[list[Any]] = []
    for element in molecule["stereo_elements"]:
        indices = element["atoms"]
        kind = element["kind"]
        if kind == "atom":
            if len(indices) != 1:
                return None
            sdf = pdbqt_to_sdf.get(indices[0])
            if sdf is None:
                return None
            if element["declared"] is not None:
                declared_atoms.append([sdf, element["declared"]])
            if element["perceived"] is not None:
                perceived_atoms.append([sdf, element["perceived"]])
        elif kind == "bond":
            if len(indices) != 2:
                return None
            first = pdbqt_to_sdf.get(indices[0])
            second = pdbqt_to_sdf.get(indices[1])
            if first is None or second is None:
                return None
            pair = [min(first, second), max(first, second)]
            if element["declared"] is not None:
                declared_bonds.append([*pair, element["declared"]])
            if element["perceived"] is not None:
                perceived_bonds.append([*pair, element["perceived"]])
        else:
            return None
    return {
        "declared_atoms_by_sdf_index": sorted(declared_atoms),
        "perceived_atoms_by_sdf_index": sorted(perceived_atoms),
        "declared_bonds_by_sdf_index": sorted(declared_bonds),
        "perceived_bonds_by_sdf_index": sorted(perceived_bonds),
    }


def problems(
    mapping: dict[str, Any],
    rebuild: dict[str, Any],
    cross: dict[str, Any],
    location: str,
) -> list[str]:
    """Return cross-record evidence problems beyond schema and per-record self-checks."""
    found: list[str] = []
    pdbqt_to_sdf, source_to_sdf, source_heavy = _mapping_indexes(mapping)
    _source_problems(cross, source_to_sdf, source_heavy, location, found)
    _partial_charge_problems(rebuild, cross, location, found)
    _torsion_problems(rebuild, cross, pdbqt_to_sdf, location, found)
    _molecule_problems(rebuild, cross, pdbqt_to_sdf, location, found)
    return sorted(set(found))


__all__ = ["problems"]
