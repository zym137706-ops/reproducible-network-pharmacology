"""In-memory semantic checks for a schema-valid receptor cross-check report.

The caller validates both inputs and checks outputs, protocol binding, the mapping
digest and cross-record identity fields.  This module checks the eight checks and the
coordinate comparison, evidence counts, diagnostics and report/mapping count agreement.
"""

from __future__ import annotations

from typing import Any

from .receptor_crosscheck import CROSS_CHECK_NAMES as _CHECK_NAMES
from .receptor_crosscheck import RECEPTOR_CROSS_CHECK_REASON_CODES as _REASON_CODES

_DIFFERENCE_LIMIT = 50
_MAXIMA = (
    "max_source_to_pdb_angstrom",
    "max_source_to_pdbqt_angstrom",
    "max_pdb_to_pdbqt_angstrom",
)


def _diagnostics(path: str, item: dict[str, Any], counted: bool, problems: list[str]) -> None:
    codes = item["reason_codes"]
    ordered = [code for code in _REASON_CODES if code in codes]
    if codes != ordered:
        problems.append(
            f"{path}.reason_codes: expected unique codes in the closed enum order {ordered!r}"
        )

    differences = item["differences"]
    if differences != sorted(set(differences)):
        problems.append(f"{path}.differences: expected sorted unique strings")

    verdict = item["verdict"]
    if verdict == "passed":
        if codes or differences:
            problems.append(f"{path}: passed requires no reason codes or differences")
    elif verdict == "failed":
        if not codes or not differences:
            problems.append(f"{path}: failed requires reason codes and differences")
    elif verdict == "not_evaluable":
        if not codes or differences:
            problems.append(f"{path}: not_evaluable requires reason codes and no differences")

    if counted:
        count = item["difference_count"]
        if verdict == "passed" and count != 0:
            problems.append(f"{path}.difference_count: expected 0 for passed")
        elif verdict == "failed" and count < 1:
            problems.append(f"{path}.difference_count: expected at least 1 for failed")
        elif verdict == "not_evaluable" and count != 0:
            problems.append(f"{path}.difference_count: expected 0 for not_evaluable")
        if len(differences) < _DIFFERENCE_LIMIT and count != len(differences):
            problems.append(
                f"{path}.difference_count: expected {len(differences)} from the "
                f"{len(differences)} listed difference(s), got {count}"
            )
        elif count < len(differences):
            problems.append(
                f"{path}.difference_count: {count} is below the "
                f"{len(differences)} listed difference(s)"
            )


def _ordered_mapping_reasons(mapping: dict[str, Any]) -> list[str]:
    translated = {
        code if code in _REASON_CODES else "mapping_failed" for code in mapping["reason_codes"]
    }
    return [code for code in _REASON_CODES if code in translated] or ["mapping_failed"]


def report_problems(report: dict, mapping: dict) -> list[str]:
    """Return field-addressed semantic problems for a schema-valid report/mapping pair."""
    location = f"receptor_cross_check[{report['receptor_id']}/{report['assembly_id']}]"
    problems: list[str] = []

    def add(path: str, message: str) -> None:
        problems.append(f"{location}: {path}: {message}")

    def expect(path: str, actual: Any, expected: Any, basis: str) -> None:
        if actual != expected:
            add(path, f"expected {expected!r} from {basis}, got {actual!r}")

    checks = report["checks"]
    coordinates = report["coordinates"]
    for name in _CHECK_NAMES:
        _diagnostics(f"{location}: checks.{name}", checks[name], True, problems)
    _diagnostics(f"{location}: coordinates", coordinates, False, problems)

    all_codes = set(coordinates["reason_codes"])
    for name in _CHECK_NAMES:
        all_codes.update(checks[name]["reason_codes"])
    expected_top = [code for code in _REASON_CODES if code in all_codes]
    expect("reason_codes", report["reason_codes"], expected_top, "the check reason union")

    verdicts = [
        coordinates["verdict"],
        *(checks[name]["verdict"] for name in _CHECK_NAMES),
    ]
    expected_status = (
        "failed"
        if "failed" in verdicts
        else "not_evaluable"
        if "not_evaluable" in verdicts
        else "passed"
    )
    expect("status", report["status"], expected_status, "the verdicts")
    if report["notes"] != sorted(set(report["notes"])):
        add("notes", "expected sorted unique strings")

    global_not_evaluable = coordinates["verdict"] == "not_evaluable" and (
        all(checks[name]["verdict"] == "not_evaluable" for name in _CHECK_NAMES)
        or (
            checks["template_identity"]["verdict"] == "failed"
            and all(
                checks[name]["verdict"] == "not_evaluable"
                for name in _CHECK_NAMES
                if name != "template_identity"
            )
        )
    )

    ev = {name: checks[name]["evidence"] for name in _CHECK_NAMES}
    bijection = ev["source_heavy_atom_bijection"]
    index = ev["index_closure"]
    residue = ev["residue_component_identity"]
    altloc = ev["altloc_consistency"]
    hydrogen = ev["hydrogen_owners_and_merge_counts"]
    template = ev["template_identity"]
    atom_counts = ev["atom_counts"]

    if global_not_evaluable:
        for name in _CHECK_NAMES[:-1]:
            for field, value in ev[name].items():
                if value != 0:
                    add(
                        f"checks.{name}.evidence.{field}",
                        f"expected 0 when nothing was evaluated, got {value!r}",
                    )
        coordinate_evidence = ev["coordinate_comparison"]
        for field in (
            "compared_source_to_pdb",
            "compared_source_to_pdbqt",
            "compared_pdb_to_pdbqt",
        ):
            if coordinate_evidence[field] != 0:
                add(
                    f"checks.coordinate_comparison.evidence.{field}",
                    "expected 0 when nothing was evaluated",
                )
        for field in _MAXIMA:
            if coordinate_evidence[field] is not None:
                add(
                    f"checks.coordinate_comparison.evidence.{field}",
                    "expected null when nothing was evaluated",
                )
    else:
        for name in (
            "source_heavy_atom_bijection",
            "residue_component_identity",
            "altloc_consistency",
            "hydrogen_owners_and_merge_counts",
            "template_identity",
            "atom_counts",
        ):
            if checks[name]["verdict"] == "not_evaluable":
                add(
                    f"checks.{name}.verdict",
                    "not_evaluable is valid only for an unevaluated report",
                )

        mapped = mapping["status"] == "mapped"
        if report["status"] == "passed" and not mapped:
            add("status", "passed requires a mapped atom-mapping record")

        for path, actual, expected, basis in (
            (
                "checks.atom_counts.evidence.pdb_rows",
                atom_counts["pdb_rows"],
                bijection["pdb_rows"],
                "source_heavy_atom_bijection",
            ),
            (
                "checks.atom_counts.evidence.pdbqt_rows",
                atom_counts["pdbqt_rows"],
                bijection["pdbqt_rows"],
                "source_heavy_atom_bijection",
            ),
            (
                "checks.index_closure.evidence.pdb_rows",
                index["pdb_rows"],
                atom_counts["pdb_rows"],
                "atom_counts",
            ),
            (
                "checks.index_closure.evidence.pdbqt_rows",
                index["pdbqt_rows"],
                atom_counts["pdbqt_rows"],
                "atom_counts",
            ),
            (
                "checks.atom_counts.evidence.source_heavy_atoms",
                atom_counts["source_heavy_atoms"],
                bijection["source_heavy_atoms"],
                "source_heavy_atom_bijection",
            ),
        ):
            expect(path, actual, expected, basis)

        compared_rows = max(
            atom_counts["pdb_rows"],
            atom_counts["pdbqt_rows"],
            len(mapping["mappings"]) if mapped else 0,
        )
        expect(
            "checks.residue_component_identity.evidence.compared_rows",
            residue["compared_rows"],
            compared_rows,
            "output and mapping rows",
        )
        expect(
            "checks.altloc_consistency.evidence.compared_rows",
            altloc["compared_rows"],
            compared_rows,
            "output and mapping rows",
        )
        expect(
            "checks.residue_component_identity.evidence.mismatches_sampled",
            residue["mismatches_sampled"],
            len(checks["residue_component_identity"]["differences"]),
            "the listed differences",
        )
        expect(
            "checks.residue_component_identity.evidence.chain_map_entries",
            residue["chain_map_entries"],
            len(mapping["chain_map"]) if mapped else 0,
            "the mapping chain_map",
        )
        expect(
            "checks.altloc_consistency.evidence.nonblank_output_altlocs",
            altloc["nonblank_output_altlocs"],
            (
                sum(
                    row["pdb_altloc_id"] != "" or row["pdbqt_altloc_id"] != ""
                    for row in mapping["mappings"]
                )
                if mapped
                else 0
            ),
            "the mapping rows",
        )
        expect(
            "checks.index_closure.evidence.forward_index_entries",
            index["forward_index_entries"],
            (len(mapping["source_to_pdb"]) + len(mapping["source_to_pdbqt"]) if mapped else 0),
            "the mapping forward indices",
        )
        expect(
            "checks.index_closure.evidence.reverse_index_entries",
            index["reverse_index_entries"],
            (len(mapping["pdb_to_source"]) + len(mapping["pdbqt_to_source"]) if mapped else 0),
            "the mapping reverse indices",
        )

        if mapped:
            if checks["index_closure"]["verdict"] == "not_evaluable":
                add(
                    "checks.index_closure.verdict",
                    "a mapped record must be evaluable outside a globally unevaluated report",
                )
        else:
            if checks["index_closure"]["verdict"] != "not_evaluable":
                add(
                    "checks.index_closure.verdict",
                    "a blocked mapping requires not_evaluable",
                )
            expect(
                "checks.index_closure.reason_codes",
                checks["index_closure"]["reason_codes"],
                _ordered_mapping_reasons(mapping),
                "the blocked mapping reasons",
            )

        for path, value, upper, basis in (
            (
                "checks.source_heavy_atom_bijection.evidence.mapped_source_heavy_atoms",
                bijection["mapped_source_heavy_atoms"],
                bijection["source_heavy_atoms"],
                "source_heavy_atoms",
            ),
            (
                "checks.source_heavy_atom_bijection.evidence.mapped_source_heavy_atoms",
                bijection["mapped_source_heavy_atoms"],
                min(atom_counts["pdb_rows"], atom_counts["pdbqt_rows"]),
                "the smaller output row count",
            ),
            (
                "checks.hydrogen_owners_and_merge_counts.evidence.owners_resolved",
                hydrogen["owners_resolved"],
                hydrogen["template_added_hydrogens_in_output"],
                "template_added_hydrogens_in_output",
            ),
            (
                "checks.hydrogen_owners_and_merge_counts.evidence."
                "template_added_hydrogens_in_output",
                hydrogen["template_added_hydrogens_in_output"],
                min(atom_counts["pdb_rows"], atom_counts["pdbqt_rows"]),
                "the smaller output row count",
            ),
            (
                "checks.template_identity.evidence.residues_with_template",
                template["residues_with_template"],
                template["compared_residues"],
                "compared_residues",
            ),
        ):
            if value > upper:
                add(path, f"{value} cannot exceed {basis} {upper}")

        if checks["source_heavy_atom_bijection"]["verdict"] == "passed":
            expect(
                "checks.source_heavy_atom_bijection.evidence.mapped_source_heavy_atoms",
                bijection["mapped_source_heavy_atoms"],
                bijection["source_heavy_atoms"],
                "a passed bijection",
            )
        if checks["altloc_consistency"]["verdict"] == "passed":
            expect(
                "checks.altloc_consistency.evidence.nonblank_output_altlocs",
                altloc["nonblank_output_altlocs"],
                0,
                "a passed altloc check",
            )
        if checks["hydrogen_owners_and_merge_counts"]["verdict"] == "passed":
            expect(
                "checks.hydrogen_owners_and_merge_counts.evidence.owners_resolved",
                hydrogen["owners_resolved"],
                hydrogen["template_added_hydrogens_in_output"],
                "a passed hydrogen check",
            )
        if checks["template_identity"]["verdict"] == "passed":
            expect(
                "checks.template_identity.evidence.residues_with_template",
                template["residues_with_template"],
                template["compared_residues"],
                "a passed template check",
            )
        if checks["atom_counts"]["verdict"] == "passed":
            total = (
                atom_counts["source_heavy_atoms"]
                + atom_counts["template_added_hydrogens_in_output"]
            )
            expect(
                "checks.atom_counts.evidence.pdb_rows",
                atom_counts["pdb_rows"],
                total,
                "source heavy plus template-added hydrogen counts",
            )
            expect(
                "checks.atom_counts.evidence.pdbqt_rows",
                atom_counts["pdbqt_rows"],
                total,
                "source heavy plus template-added hydrogen counts",
            )
            if mapped:
                counts = mapping["atom_counts"]
                for field, expected in (
                    ("source_heavy_atoms", atom_counts["source_heavy_atoms"]),
                    ("excluded_source_atoms", bijection["excluded_source_atoms"]),
                    ("pdb_rows", atom_counts["pdb_rows"]),
                    ("pdbqt_rows", atom_counts["pdbqt_rows"]),
                    ("mapped_source_heavy_atoms", atom_counts["source_heavy_atoms"]),
                    (
                        "template_added_hydrogens_in_output",
                        atom_counts["template_added_hydrogens_in_output"],
                    ),
                ):
                    expect(
                        f"mapping.atom_counts.{field}",
                        counts[field],
                        expected,
                        "a passed atom-count check",
                    )
                expect(
                    "mapping.mappings",
                    len(mapping["mappings"]),
                    atom_counts["pdb_rows"],
                    "a passed atom-count check",
                )
                expect(
                    "mapping.mappings",
                    len(mapping["mappings"]),
                    atom_counts["pdbqt_rows"],
                    "a passed atom-count check",
                )

        if checks["index_closure"]["verdict"] == "passed" and mapped:
            source_rows = sum(row["role"] == "source_heavy_atom" for row in mapping["mappings"])
            expect(
                "checks.index_closure.evidence.forward_index_entries",
                index["forward_index_entries"],
                2 * source_rows,
                "a passed index closure",
            )
            expect(
                "checks.index_closure.evidence.reverse_index_entries",
                index["reverse_index_entries"],
                atom_counts["pdb_rows"] + atom_counts["pdbqt_rows"],
                "a passed index closure",
            )
            for row_count in (index["pdb_rows"], index["pdbqt_rows"]):
                expect(
                    "mapping.mappings",
                    len(mapping["mappings"]),
                    row_count,
                    "a passed index closure",
                )

        if checks["hydrogen_owners_and_merge_counts"]["verdict"] == "passed" and mapped:
            expect(
                "mapping.atom_counts.template_added_hydrogens_in_output",
                mapping["atom_counts"]["template_added_hydrogens_in_output"],
                hydrogen["template_added_hydrogens_in_output"],
                "a passed hydrogen check",
            )
            expect(
                "mapping.atom_counts.merged_hydrogens_not_in_output",
                mapping["atom_counts"]["merged_hydrogens_not_in_output"],
                hydrogen["merged_hydrogens_not_in_output"],
                "a passed hydrogen check",
            )

    coordinate_check = checks["coordinate_comparison"]
    coordinate_evidence = coordinate_check["evidence"]
    for field in ("verdict", "reason_codes", "differences"):
        expect(
            f"checks.coordinate_comparison.{field}",
            coordinate_check[field],
            coordinates[field],
            "the top-level coordinates",
        )
    for field in _MAXIMA:
        expect(
            f"checks.coordinate_comparison.evidence.{field}",
            coordinate_evidence[field],
            coordinates[field],
            "the top-level coordinates",
        )

    source_count = coordinate_evidence["compared_source_to_pdb"]
    source_pdbqt_count = coordinate_evidence["compared_source_to_pdbqt"]
    pair_count = coordinate_evidence["compared_pdb_to_pdbqt"]
    expect(
        "coordinates.compared_atoms",
        coordinates["compared_atoms"],
        min(source_count, source_pdbqt_count),
        "the source comparison counts",
    )
    for count_field, max_field in (
        ("compared_source_to_pdb", "max_source_to_pdb_angstrom"),
        ("compared_source_to_pdbqt", "max_source_to_pdbqt_angstrom"),
        ("compared_pdb_to_pdbqt", "max_pdb_to_pdbqt_angstrom"),
    ):
        if (coordinate_evidence[count_field] == 0) != (coordinate_evidence[max_field] is None):
            add(
                f"checks.coordinate_comparison.evidence.{max_field}",
                f"must be null exactly when {count_field} is zero",
            )

    if not global_not_evaluable:
        for path, actual, upper in (
            (
                "checks.coordinate_comparison.evidence.compared_source_to_pdb",
                source_count,
                atom_counts["source_heavy_atoms"],
            ),
            (
                "checks.coordinate_comparison.evidence.compared_source_to_pdbqt",
                source_pdbqt_count,
                atom_counts["source_heavy_atoms"],
            ),
            (
                "checks.coordinate_comparison.evidence.compared_pdb_to_pdbqt",
                pair_count,
                min(atom_counts["pdb_rows"], atom_counts["pdbqt_rows"]),
            ),
        ):
            if coordinates["verdict"] == "passed" and actual != upper:
                add(path, f"expected complete comparison of {upper} atoms")
            elif actual > upper:
                add(path, f"{actual} cannot exceed {upper}")

    source_tolerance = coordinates["declared_source_tolerance_angstrom"]
    output_tolerance = coordinates["declared_output_tolerance_angstrom"]
    if coordinates["verdict"] == "passed":
        if min(source_count, source_pdbqt_count, pair_count) < 1:
            add("coordinates", "a passed comparison requires positive comparison counts")
        for field, limit in (
            ("max_source_to_pdb_angstrom", source_tolerance),
            ("max_source_to_pdbqt_angstrom", source_tolerance),
            ("max_pdb_to_pdbqt_angstrom", output_tolerance),
        ):
            value = coordinates[field]
            if value is None or not 0 <= value <= limit:
                add(
                    f"coordinates.{field}",
                    f"a passed comparison requires 0 <= value <= {limit!r}",
                )
    elif coordinates["verdict"] == "not_evaluable":
        if coordinates["compared_atoms"] != 0 or any(
            coordinates[field] is not None for field in _MAXIMA
        ):
            add(
                "coordinates",
                "not_evaluable requires 0 compared atoms and null maxima",
            )

    for code, field, limit in (
        (
            "coordinate_mismatch_source_to_pdb",
            "max_source_to_pdb_angstrom",
            source_tolerance,
        ),
        (
            "coordinate_mismatch_source_to_pdbqt",
            "max_source_to_pdbqt_angstrom",
            source_tolerance,
        ),
        (
            "coordinate_mismatch_pdb_to_pdbqt",
            "max_pdb_to_pdbqt_angstrom",
            output_tolerance,
        ),
    ):
        value = coordinates[field]
        if (code in coordinates["reason_codes"]) != (value is not None and value > limit):
            add(
                f"coordinates.reason_codes.{code}",
                f"must be present exactly when {field} exceeds tolerance {limit!r}",
            )

    return sorted(set(problems))


__all__ = ["report_problems"]
