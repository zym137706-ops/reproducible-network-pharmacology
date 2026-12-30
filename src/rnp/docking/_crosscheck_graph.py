"""Graph-family consistency checks for schema-valid cross-check reports."""

from __future__ import annotations

from collections import Counter
from typing import Any

_HEAVY = "checks.heavy_atom_graph_match"
_BONDS = "checks.bond_orders_match"
_AROMATIC = "checks.aromaticity_match"
_STEREO = "checks.stereochemistry_match"


def _degree_histogram(vertex_count: int, pairs: set[tuple[int, int]]) -> Counter[int]:
    degrees: Counter[int] = Counter()
    for first, second in pairs:
        degrees[first] += 1
        degrees[second] += 1
    histogram = Counter(degrees.values())
    isolated = vertex_count - len(degrees)
    if isolated:
        histogram[0] = isolated
    return histogram


def _pairs(
    values: list[list[int]],
    bound: int | None,
    path: str,
    add: Any,
) -> set[tuple[int, int]]:
    pairs: set[tuple[int, int]] = set()
    for position, (first, second) in enumerate(values):
        item = f"{path}[{position}]"
        if first >= second:
            add(item, f"expected endpoints a < b, got ({first}, {second})")
        if bound is not None and (
            not 0 <= first < bound or not 0 <= second < bound
        ):
            add(item, f"endpoints ({first}, {second}) are outside the SDF atom range")
        pairs.add((first, second))
    if values != sorted(values):
        add(path, "expected sorted pairs")
    return pairs


def _indices(values: list[int], bound: int, path: str, add: Any) -> set[int]:
    for position, index in enumerate(values):
        if not 0 <= index < bound:
            add(f"{path}[{position}]", f"atom index {index} is outside the SDF atom range")
    return set(values)


def _atom_labels(
    values: list[list[Any]],
    bound: int | None,
    path: str,
    add: Any,
) -> None:
    seen: set[int] = set()
    for position, entry in enumerate(values):
        index = entry[0]
        item = f"{path}[{position}]"
        if bound is not None and not 0 <= index < bound:
            add(item, f"atom index {index} is outside the SDF atom range")
        if index in seen:
            add(item, f"duplicate atom index {index}")
        seen.add(index)


def _stereo_bonds(
    values: list[list[Any]],
    bound: int | None,
    path: str,
    add: Any,
) -> set[tuple[int, int]]:
    pairs: set[tuple[int, int]] = set()
    for position, entry in enumerate(values):
        first, second = entry[0], entry[1]
        item = f"{path}[{position}]"
        if first >= second:
            add(item, f"expected endpoints a < b, got ({first}, {second})")
        if bound is not None and (
            not 0 <= first < bound or not 0 <= second < bound
        ):
            add(item, f"endpoints ({first}, {second}) are outside the SDF atom range")
        pair = (first, second)
        if pair in pairs:
            add(item, f"duplicate bond endpoints {list(pair)}")
        pairs.add(pair)
    return pairs


def _bond_table(
    part: dict[str, Any],
    bound: int,
    path: str,
    add: Any,
) -> dict[tuple[int, int], str]:
    table: dict[tuple[int, int], str] = {}
    for position, entry in enumerate(part["bonds_by_sdf_index"]):
        first, second = entry["atoms"]
        item = f"{path}.bonds_by_sdf_index[{position}].atoms"
        if first >= second:
            add(item, f"expected endpoints a < b, got ({first}, {second})")
        if not 0 <= first < bound or not 0 <= second < bound:
            add(item, f"endpoints ({first}, {second}) are outside the SDF atom range")
        pair = (first, second)
        if pair in table:
            add(item, f"duplicate bond endpoints {list(pair)}")
        table[pair] = entry["bond_type"]
    return table


def _aromatic_pairs(table: dict[tuple[int, int], str]) -> list[list[int]]:
    return [list(pair) for pair in sorted(table) if table[pair] == "aromatic"]


def _expected(
    actual: Any,
    expected: Any,
    path: str,
    add: Any,
) -> None:
    if actual != expected:
        add(path, f"expected {expected!r}, got {actual!r}")


def _verdict_allowed(
    verdict: str,
    allowed: set[str],
    path: str,
    add: Any,
) -> None:
    if verdict not in allowed:
        choices = " or ".join(repr(value) for value in sorted(allowed))
        add(path, f"verdict {verdict!r} is inconsistent with the evidence; expected {choices}")


def _presence(
    value: Any,
    expected_present: bool,
    path: str,
    condition: str,
    add: Any,
) -> None:
    if (value is not None) != expected_present:
        add(path, f"must be present exactly when {condition}")


def problems(record: dict[str, Any], location: str) -> list[str]:
    """Return graph-family consistency problems for a schema-valid cross-check report."""
    found: list[str] = []

    def add(path: str, message: str) -> None:
        found.append(f"{location}: {path}: {message}")

    checks = record["checks"]
    counts = checks["atom_counts_match"]["evidence"]
    n_sdf = counts["sdf"]["atoms"]
    n_pdbqt = counts["mapping"]["pdbqt_atoms"]
    merged_hydrogens = counts["mapping"]["merged_hydrogens"]
    frozen = record["ligand_source"]["kind"] == "frozen_control"
    status = record["rebuild"]["status"]
    has_structure = record["rebuild"]["structure_present"]
    has_molecule = record["rebuild"]["molecule_present"]

    # ---- heavy-atom graph -----------------------------------------------------------------
    heavy_check = checks["heavy_atom_graph_match"]
    heavy = heavy_check["evidence"]
    _presence(heavy["source"], not frozen, f"{_HEAVY}.evidence.source", "not frozen", add)
    _presence(
        heavy["rebuilt"],
        has_molecule,
        f"{_HEAVY}.evidence.rebuilt",
        "rebuild.molecule_present is true",
        add,
    )
    _presence(
        heavy["torsion_tree"],
        has_structure,
        f"{_HEAVY}.evidence.torsion_tree",
        "rebuild.structure_present is true",
        add,
    )

    source_pairs: set[tuple[int, int]] = set()
    if heavy["source"] is not None:
        source = heavy["source"]
        listed = source["heavy_bonds_by_source_index"]
        source_pairs = _pairs(
            listed, None, f"{_HEAVY}.evidence.source.heavy_bonds_by_source_index", add
        )
        _expected(source["heavy_bonds"], len(listed), f"{_HEAVY}.evidence.source.heavy_bonds", add)
        if len({atom for pair in source_pairs for atom in pair}) > source["heavy_atoms"]:
            add(f"{_HEAVY}.evidence.source", "heavy bond endpoints exceed heavy_atoms")

    sdf = heavy["sdf"]
    listed = sdf["heavy_bonds_by_sdf_index"]
    sdf_pairs = _pairs(
        listed, n_sdf, f"{_HEAVY}.evidence.sdf.heavy_bonds_by_sdf_index", add
    )
    _expected(sdf["heavy_bonds"], len(listed), f"{_HEAVY}.evidence.sdf.heavy_bonds", add)
    if len({atom for pair in sdf_pairs for atom in pair}) > sdf["heavy_atoms"]:
        add(f"{_HEAVY}.evidence.sdf", "heavy bond endpoints exceed heavy_atoms")

    rebuilt_pairs: set[tuple[int, int]] = set()
    if heavy["rebuilt"] is not None:
        rebuilt = heavy["rebuilt"]
        listed = rebuilt["heavy_bonds_by_sdf_index"]
        rebuilt_pairs = _pairs(
            listed, n_sdf, f"{_HEAVY}.evidence.rebuilt.heavy_bonds_by_sdf_index", add
        )
        _expected(
            rebuilt["heavy_bonds"],
            len(listed),
            f"{_HEAVY}.evidence.rebuilt.heavy_bonds",
            add,
        )
        if len({atom for pair in rebuilt_pairs for atom in pair}) > rebuilt["heavy_atoms"]:
            add(f"{_HEAVY}.evidence.rebuilt", "heavy bond endpoints exceed heavy_atoms")

    tree = heavy["torsion_tree"]
    tree_edges: set[tuple[int, int]] = set()
    if tree is not None:
        listed = tree["branch_edges_by_sdf_index"]
        tree_edges = _pairs(
            listed,
            n_sdf,
            f"{_HEAVY}.evidence.torsion_tree.branch_edges_by_sdf_index",
            add,
        )
        _expected(
            tree["branch_count"],
            len(listed),
            f"{_HEAVY}.evidence.torsion_tree.branch_count",
            add,
        )

    # ---- bond tables ----------------------------------------------------------------------
    bond_check = checks["bond_orders_match"]
    bond = bond_check["evidence"]
    _presence(
        bond["rebuilt"], has_molecule, f"{_BONDS}.evidence.rebuilt",
        "rebuild.molecule_present is true", add
    )
    sdf_table = _bond_table(bond["sdf"], n_sdf, f"{_BONDS}.evidence.sdf", add)
    rebuilt_table: dict[tuple[int, int], str] = {}
    if bond["rebuilt"] is not None:
        rebuilt_table = _bond_table(
            bond["rebuilt"], n_sdf, f"{_BONDS}.evidence.rebuilt", add
        )
    for name, table in (("sdf", sdf_table), ("rebuilt", rebuilt_table)):
        if table and len({atom for pair in table for atom in pair}) > n_pdbqt:
            add(f"{_BONDS}.evidence.{name}", "bond endpoints exceed mapping.pdbqt_atoms")
    _expected(
        bond["sdf"]["bonds_to_merged_hydrogens"],
        merged_hydrogens,
        f"{_BONDS}.evidence.sdf.bonds_to_merged_hydrogens",
        add,
    )
    if not sdf_pairs <= set(sdf_table):
        add(
            f"{_HEAVY}.evidence.sdf.heavy_bonds_by_sdf_index",
            "contains an edge absent from the SDF bond table",
        )
    if rebuilt_pairs and not rebuilt_pairs <= set(rebuilt_table):
        add(
            f"{_HEAVY}.evidence.rebuilt.heavy_bonds_by_sdf_index",
            "contains an edge absent from the rebuilt bond table",
        )
    if tree_edges - set(sdf_table):
        if heavy_check["verdict"] == "passed":
            add(
                f"{_HEAVY}.evidence.torsion_tree.branch_edges_by_sdf_index",
                "contains an edge absent from the SDF bond table for a passed check",
            )

    source_diff = False
    if heavy["source"] is not None:
        source = heavy["source"]
        source_diff = source["heavy_atoms"] != sdf["heavy_atoms"]
        if not source_diff:
            source_diff = len(source_pairs) != len(sdf_pairs)
        if (
            not source_diff
            and len({atom for pair in source_pairs for atom in pair}) <= source["heavy_atoms"]
        ):
            source_diff = _degree_histogram(
                source["heavy_atoms"], source_pairs
            ) != _degree_histogram(sdf["heavy_atoms"], sdf_pairs)
    rebuilt_diff = heavy["rebuilt"] is not None and (
        heavy["rebuilt"]["heavy_atoms"] != sdf["heavy_atoms"]
        or rebuilt_pairs != sdf_pairs
    )
    heavy_diff = source_diff or rebuilt_diff or bool(tree_edges - set(sdf_table))
    if status == "failed" or heavy_diff:
        allowed = {"failed"}
    elif status == "insufficient_information":
        allowed = {"not_evaluable", "failed"}
    else:
        allowed = {"passed", "failed"}
    _verdict_allowed(heavy_check["verdict"], allowed, f"{_HEAVY}.verdict", add)
    if heavy_check["verdict"] == "passed":
        if not has_molecule or heavy["rebuilt"] is None:
            add(f"{_HEAVY}.verdict", "passed requires rebuilt molecule evidence")
        if tree is None:
            add(f"{_HEAVY}.verdict", "passed requires torsion tree evidence")

    # ---- bond-order verdict ---------------------------------------------------------------
    table_equal = (
        bond["rebuilt"] is not None
        and bond["rebuilt"]["bonds_by_sdf_index"]
        == bond["sdf"]["bonds_by_sdf_index"]
    )
    if status == "failed":
        allowed = {"failed"}
    elif status == "insufficient_information":
        allowed = {"not_evaluable"}
    else:
        allowed = {"passed"} if table_equal else {"failed"}
    _verdict_allowed(bond_check["verdict"], allowed, f"{_BONDS}.verdict", add)

    # ---- aromaticity ----------------------------------------------------------------------
    aromatic_check = checks["aromaticity_match"]
    aromatic = aromatic_check["evidence"]
    _presence(
        aromatic["rebuilt"], has_molecule, f"{_AROMATIC}.evidence.rebuilt",
        "rebuild.molecule_present is true", add
    )
    _presence(
        aromatic["ad4_aromatic_carbons"],
        has_structure,
        f"{_AROMATIC}.evidence.ad4_aromatic_carbons",
        "rebuild.structure_present is true",
        add,
    )
    sdf_aromatic = aromatic["sdf"]
    sdf_aromatic_atoms = _indices(
        sdf_aromatic["aromatic_atoms_by_sdf_index"],
        n_sdf,
        f"{_AROMATIC}.evidence.sdf.aromatic_atoms_by_sdf_index",
        add,
    )
    _pairs(
        sdf_aromatic["aromatic_bonds_by_sdf_index"],
        n_sdf,
        f"{_AROMATIC}.evidence.sdf.aromatic_bonds_by_sdf_index",
        add,
    )
    for position, pair in enumerate(sdf_aromatic["aromatic_bonds_by_sdf_index"]):
        if not set(pair) <= sdf_aromatic_atoms:
            add(
                f"{_AROMATIC}.evidence.sdf.aromatic_bonds_by_sdf_index[{position}]",
                "endpoint is absent from the SDF aromatic atom set",
            )
    _expected(
        sdf_aromatic["aromatic_bonds_by_sdf_index"],
        _aromatic_pairs(sdf_table),
        f"{_AROMATIC}.evidence.sdf.aromatic_bonds_by_sdf_index",
        add,
    )

    rebuilt_aromatic_atoms: set[int] = set()
    if aromatic["rebuilt"] is not None:
        rebuilt_aromatic = aromatic["rebuilt"]
        rebuilt_aromatic_atoms = _indices(
            rebuilt_aromatic["aromatic_atoms_by_sdf_index"],
            n_sdf,
            f"{_AROMATIC}.evidence.rebuilt.aromatic_atoms_by_sdf_index",
            add,
        )
        _pairs(
            rebuilt_aromatic["aromatic_bonds_by_sdf_index"],
            n_sdf,
            f"{_AROMATIC}.evidence.rebuilt.aromatic_bonds_by_sdf_index",
            add,
        )
        _expected(
            rebuilt_aromatic["aromatic_bonds_by_sdf_index"],
            _aromatic_pairs(rebuilt_table),
            f"{_AROMATIC}.evidence.rebuilt.aromatic_bonds_by_sdf_index",
            add,
        )
    ad4_atoms: set[int] = set()
    if aromatic["ad4_aromatic_carbons"] is not None:
        ad4_atoms = _indices(
            aromatic["ad4_aromatic_carbons"]["atoms_by_sdf_index"],
            n_sdf,
            f"{_AROMATIC}.evidence.ad4_aromatic_carbons.atoms_by_sdf_index",
            add,
        )
    aromatic_diff = bool(ad4_atoms - sdf_aromatic_atoms)
    if aromatic["rebuilt"] is not None:
        rebuilt_aromatic = aromatic["rebuilt"]
        aromatic_diff = aromatic_diff or (
            rebuilt_aromatic["aromatic_atoms_by_sdf_index"]
            != sdf_aromatic["aromatic_atoms_by_sdf_index"]
            or rebuilt_aromatic["aromatic_bonds_by_sdf_index"]
            != sdf_aromatic["aromatic_bonds_by_sdf_index"]
        )
    if status == "failed" or aromatic_diff:
        allowed = {"failed"}
    elif status == "insufficient_information":
        allowed = {"not_evaluable", "failed"}
    else:
        allowed = {"passed", "failed"}
    _verdict_allowed(aromatic_check["verdict"], allowed, f"{_AROMATIC}.verdict", add)
    if aromatic_check["verdict"] == "passed":
        if not has_molecule or aromatic["rebuilt"] is None:
            add(f"{_AROMATIC}.verdict", "passed requires rebuilt molecule evidence")
        if aromatic["ad4_aromatic_carbons"] is None:
            add(f"{_AROMATIC}.verdict", "passed requires AD4 aromatic carbon evidence")
        rebuilt_edges = (
            aromatic["rebuilt"]["aromatic_bonds_by_sdf_index"]
            if aromatic["rebuilt"]
            else []
        )
        for pair in rebuilt_edges:
            if not set(pair) <= rebuilt_aromatic_atoms:
                add(
                    f"{_AROMATIC}.evidence.rebuilt.aromatic_bonds_by_sdf_index",
                    "contains an endpoint absent from the rebuilt aromatic atoms",
                )
                break

    # ---- stereochemistry ------------------------------------------------------------------
    stereo_check = checks["stereochemistry_match"]
    stereo = stereo_check["evidence"]
    _presence(stereo["source"], not frozen, f"{_STEREO}.evidence.source", "not frozen", add)
    _presence(
        stereo["source_undeclared"],
        not frozen,
        f"{_STEREO}.evidence.source_undeclared",
        "not frozen",
        add,
    )
    _presence(
        stereo["rebuilt"], has_molecule, f"{_STEREO}.evidence.rebuilt",
        "rebuild.molecule_present is true", add
    )

    if stereo["source"] is not None:
        source = stereo["source"]
        _atom_labels(
            source["declared_atoms_by_source_index"],
            None,
            f"{_STEREO}.evidence.source.declared_atoms_by_source_index",
            add,
        )
        _stereo_bonds(
            source["declared_bonds_by_source_index"],
            None,
            f"{_STEREO}.evidence.source.declared_bonds_by_source_index",
            add,
        )
    sdf_stereo = stereo["sdf"]
    _atom_labels(
        sdf_stereo["perceived_atoms_by_sdf_index"],
        n_sdf,
        f"{_STEREO}.evidence.sdf.perceived_atoms_by_sdf_index",
        add,
    )
    sdf_perceived_bonds = _stereo_bonds(
        sdf_stereo["perceived_bonds_by_sdf_index"],
        n_sdf,
        f"{_STEREO}.evidence.sdf.perceived_bonds_by_sdf_index",
        add,
    )
    if sdf_perceived_bonds - set(sdf_table):
        add(
            f"{_STEREO}.evidence.sdf.perceived_bonds_by_sdf_index",
            "contains a bond absent from the SDF bond table",
        )
    if stereo["source_undeclared"] is not None:
        undeclared = stereo["source_undeclared"]
        _atom_labels(
            undeclared, n_sdf, f"{_STEREO}.evidence.source_undeclared", add
        )
        perceived = {
            (entry[0], entry[1])
            for entry in sdf_stereo["perceived_atoms_by_sdf_index"]
        }
        extra = [entry for entry in undeclared if (entry[0], entry[1]) not in perceived]
        if extra:
            add(
                f"{_STEREO}.evidence.source_undeclared",
                f"contains entries absent from the SDF perceived atoms: {extra}",
            )
    if stereo["rebuilt"] is not None:
        rebuilt_stereo = stereo["rebuilt"]
        for key in ("perceived_atoms_by_sdf_index", "declared_atoms_by_sdf_index"):
            _atom_labels(
                rebuilt_stereo[key], n_sdf, f"{_STEREO}.evidence.rebuilt.{key}", add
            )
        for key in ("perceived_bonds_by_sdf_index", "declared_bonds_by_sdf_index"):
            _stereo_bonds(
                rebuilt_stereo[key], n_sdf, f"{_STEREO}.evidence.rebuilt.{key}", add
            )

    record_stereo = stereo["record"]
    stereo_diff = record_stereo["status"] == "changed"
    if stereo["rebuilt"] is not None:
        for key in ("perceived_atoms_by_sdf_index", "declared_atoms_by_sdf_index"):
            stereo_diff = stereo_diff or (
                stereo["rebuilt"][key] != sdf_stereo["perceived_atoms_by_sdf_index"]
            )
        for key in ("perceived_bonds_by_sdf_index", "declared_bonds_by_sdf_index"):
            stereo_diff = stereo_diff or (
                stereo["rebuilt"][key] != sdf_stereo["perceived_bonds_by_sdf_index"]
            )
    if stereo["source"] is not None and record_stereo["status"] == "preserved":
        source = stereo["source"]
        undeclared_pairs = {
            (entry[0], entry[1]) for entry in (stereo["source_undeclared"] or [])
        }
        remaining = [
            entry
            for entry in sdf_stereo["perceived_atoms_by_sdf_index"]
            if (entry[0], entry[1]) not in undeclared_pairs
        ]
        if Counter(entry[1] for entry in source["declared_atoms_by_source_index"]) != (
            Counter(entry[1] for entry in remaining)
        ):
            stereo_diff = True
        sdf_labels = Counter(
            entry[-1] for entry in sdf_stereo["perceived_bonds_by_sdf_index"]
        )
        if any(
            count > sdf_labels[label]
            for label, count in Counter(
                entry[-1] for entry in source["declared_bonds_by_source_index"]
            ).items()
        ):
            stereo_diff = True
    if status == "failed" or stereo_diff or record_stereo["status"] == "changed":
        allowed = {"failed"}
    elif record_stereo["status"] == "not_assessed":
        allowed = {"not_evaluable"}
    elif status == "insufficient_information":
        allowed = {"not_evaluable", "failed"}
    elif frozen:
        allowed = {"passed"}
    else:
        allowed = {"passed", "failed"}
    _verdict_allowed(stereo_check["verdict"], allowed, f"{_STEREO}.verdict", add)
    if stereo_check["verdict"] == "passed":
        if not has_molecule or stereo["rebuilt"] is None:
            add(f"{_STEREO}.verdict", "passed requires rebuilt molecule evidence")
        else:
            rebuilt_pairs = {
                (entry[0], entry[1])
                for key in (
                    "perceived_bonds_by_sdf_index",
                    "declared_bonds_by_sdf_index",
                )
                for entry in stereo["rebuilt"][key]
            }
            if rebuilt_pairs - set(rebuilt_table):
                add(
                    f"{_STEREO}.evidence.rebuilt",
                    "contains a stereo bond absent from the rebuilt bond table",
                )

    return sorted(set(found))


__all__ = ["problems"]
