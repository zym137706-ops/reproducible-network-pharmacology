"""Semantic guards for a schema-valid receptor preparation record.

This module is part of the synthetic M3.4.1 contract only.  It checks one
``dock_receptor_preparation`` record after JSON Schema validation and performs no file I/O,
receptor generation, docking execution or scientific-evidence assessment.  It also does not
expand the schema: callers decide how these problems are integrated.
"""

from collections.abc import Mapping
from typing import Any

_COMPONENT_CATEGORIES = (
    "water",
    "metal",
    "cofactor",
    "native_control",
    "other_ligand",
)

_RESIDUE_LISTS = (
    "alternate_conformer_decisions",
    "missing_atom_residues",
    "nonstandard_residue_decisions",
    "protonation_assignments",
)


def _component_occurrence(row: Mapping[str, Any]) -> tuple[Any, ...]:
    """Return the mmCIF occurrence identity without classifying component type."""
    return (
        row["label_asym_id"],
        row["auth_asym_id"],
        row["auth_seq_num"],
        row["ins_code"],
    )


def _component_problems(record: Mapping[str, Any], retained: set[str]) -> list[str]:
    problems: list[str] = []
    by_occurrence: dict[tuple[Any, ...], list[tuple[str, Mapping[str, Any]]]] = {}

    for category in _COMPONENT_CATEGORIES:
        for index, row in enumerate(record["component_decisions"][category]):
            location = f"component_decisions.{category}[{index}]"
            label = row["label_asym_id"]
            if label in retained:
                problems.append(
                    f"{location}.label_asym_id: chain {label!r} conflicts with a "
                    "retained protein chain; components must use a separate instance"
                )

            occurrence = _component_occurrence(row)
            by_occurrence.setdefault(occurrence, []).append((category, row))

    for occurrence, entries in by_occurrence.items():
        if len(entries) == 1:
            continue
        label, auth, seq, ins = occurrence
        occurrence_name = f"({label!r}, {auth!r}, {seq!r}, {ins!r})"
        categories = sorted(category for category, _ in entries)
        problems.append(
            f"component_decisions: component occurrence {occurrence_name} is "
            f"repeated in categories {categories!r}"
        )

        comp_ids = sorted({str(row["comp_id"]) for _, row in entries})
        if len(comp_ids) > 1:
            problems.append(
                f"component_decisions: component occurrence {occurrence_name} "
                f"conflicts on comp_id {comp_ids!r}"
            )

        decisions = sorted({(category, str(row["decision"])) for category, row in entries})
        if len(decisions) > 1:
            problems.append(
                f"component_decisions: component occurrence {occurrence_name} "
                f"has conflicting decisions {decisions!r}"
            )

    return problems


def _chain_problems(record: Mapping[str, Any]) -> list[str]:
    problems: list[str] = []
    seen_labels: set[str] = set()
    identities: dict[str, set[tuple[str, str]]] = {}

    for chain in record["retained_protein_chains"]:
        label = chain["label_asym_id"]
        if label in seen_labels:
            problems.append(
                "retained_protein_chains.label_asym_id: "
                f"duplicate label_asym_id {label!r}"
            )
        seen_labels.add(label)

        identity = (chain["entity_id"], chain["auth_asym_id"])
        chain_identities = identities.setdefault(label, set())
        chain_identities.add(identity)
        if len(chain_identities) > 1:
            problems.append(
                "retained_protein_chains.label_asym_id: label "
                f"{label!r} maps to conflicting identities "
                f"{sorted(chain_identities)!r}"
            )

    return problems


def _residue_problems(record: Mapping[str, Any], retained: set[str]) -> list[str]:
    problems: list[str] = []

    # The entity locator and author-coordinate locator must agree in both
    # directions.  Separate tables can legitimately carry decisions for the
    # same residue, but only when all three identity fields agree.
    by_author: dict[
        tuple[str, int, str],
        dict[str, dict[Any, list[str]]],
    ] = {}
    by_locator: dict[
        tuple[str, int],
        dict[str, dict[Any, list[str]]],
    ] = {}

    for list_name in _RESIDUE_LISTS:
        seen_locators: set[tuple[str, int]] = set()
        for index, row in enumerate(record[list_name]):
            row_location = f"{list_name}[{index}]"
            label = row["label_asym_id"]
            if label not in retained:
                problems.append(
                    f"{list_name}[{index}].label_asym_id: "
                    f"chain {label!r} is not a retained protein chain"
                )

            locator = (label, row["entity_seq_id"])
            if locator in seen_locators:
                problems.append(
                    f"{list_name}[{index}].entity_seq_id: "
                    "duplicate residue locator (label_asym_id, entity_seq_id) "
                    f"within {list_name}"
                )
            seen_locators.add(locator)

            author_key = (label, row["auth_seq_num"], row["ins_code"])
            author_values = by_author.setdefault(author_key, {})
            for field in ("entity_seq_id", "residue"):
                author_values.setdefault(field, {}).setdefault(row[field], []).append(row_location)

            locator_values = by_locator.setdefault(locator, {})
            for field in ("auth_seq_num", "ins_code", "residue"):
                locator_values.setdefault(field, {}).setdefault(row[field], []).append(row_location)

    problems.extend(
        _identity_conflict_problems(
            by_author,
            ("label_asym_id", "auth_seq_num", "ins_code"),
        )
    )
    problems.extend(
        _identity_conflict_problems(
            by_locator,
            ("label_asym_id", "entity_seq_id"),
        )
    )

    return problems


def _identity_conflict_problems(
    groups: dict[tuple[Any, ...], dict[str, dict[Any, list[str]]]],
    key_fields: tuple[str, ...],
) -> list[str]:
    problems: list[str] = []
    for key, fields in groups.items():
        key_text = ", ".join(
            f"{field}={value!r}" for field, value in zip(key_fields, key, strict=True)
        )
        for field, values in fields.items():
            if len(values) <= 1:
                continue
            value_text = ", ".join(
                f"{value!r} at {sorted(value_locations)!r}"
                for value, value_locations in sorted(values.items(), key=lambda item: repr(item[0]))
            )
            first_location = min(
                location for value_locations in values.values() for location in value_locations
            )
            problems.append(
                f"{first_location}: conflicting residue {field} for {key_text}; "
                f"observed {value_text}"
            )
    return problems


def _alternate_problems(record: Mapping[str, Any]) -> list[str]:
    problems: list[str] = []
    for index, row in enumerate(record["alternate_conformer_decisions"]):
        selected = row["selected_altloc"]
        if row["selection"] == "selected" and selected not in row["altloc_ids"]:
            problems.append(
                f"alternate_conformer_decisions[{index}].selected_altloc: "
                f"{selected!r} is not in altloc_ids {row['altloc_ids']!r}"
            )
    return problems


def _output_problems(record: Mapping[str, Any]) -> list[str]:
    outputs = record["outputs"]
    pdbqt = outputs["receptor_pdbqt"]
    pdb = outputs["receptor_pdb"]
    if pdbqt is None or pdb is None:
        return []

    if pdbqt["path"] == pdb["path"]:
        return [
            "outputs: receptor_pdbqt and receptor_pdb conflict on path "
            f"{pdbqt['path']!r}; the two formats need distinct output references"
        ]
    return []


def receptor_decision_problems(record: Mapping[str, Any]) -> list[str]:
    """Return semantic problems in one schema-valid receptor preparation record.

    The caller must first validate the record against ``dock_receptor_preparation``.
    The returned details are deterministic and address fields where a snapshot can be
    altered without changing its formally valid shape.  Checks cover retained-chain
    identity, component-instance reuse across classes and at one occurrence, bidirectional
    residue identity agreement, selected alternate-conformer membership, a dual-output path
    collision, and reason-code ordering.

    ``blocked`` remains broader than item-level failures: a record blocked solely for
    ``preparation_failed`` and without diagnostic output references is valid here.  The
    schema already enforces the status and reason-code consequences of explicit blocked or
    unresolved items, so this function does not turn that contract into duplicate status
    rules.
    """
    retained = {chain["label_asym_id"] for chain in record["retained_protein_chains"]}
    problems: list[str] = []
    problems.extend(_chain_problems(record))
    problems.extend(_component_problems(record, retained))
    problems.extend(_residue_problems(record, retained))
    problems.extend(_alternate_problems(record))
    problems.extend(_output_problems(record))

    reason_codes = record["reason_codes"]
    if reason_codes != sorted(reason_codes):
        problems.append(
            "reason_codes: expected lexical schema "
            f"order, got {list(reason_codes)!r}"
        )
    location = f"receptor[{record['receptor_id']}/{record['assembly_id']}]"
    return [f"{location}: {item}" for item in sorted(set(problems))]


__all__ = ["receptor_decision_problems"]
