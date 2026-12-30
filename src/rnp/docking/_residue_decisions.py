"""Semantic guards for a schema-valid residue decisions record (M3.4.4).

This module checks one ``dock_residue_decisions`` record after JSON Schema validation.  It
performs no file I/O, rule decoding or receptor preparation, and it does not expand the
schema: callers decide how these problems are reported.  Exact agreement between the record
and the frozen structure, protocol and offline rule bytes is established only by full replay.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from ..errors import describe

_RESIDUE_LISTS = (
    "alternate_conformer_decisions",
    "missing_atom_residues",
    "nonstandard_residue_decisions",
    "protonation_assignments",
)


def _residue_locator(row: Mapping[str, Any]) -> tuple[str, int]:
    return row["label_asym_id"], row["entity_seq_id"]


def _cofactor_locator(row: Mapping[str, Any]) -> tuple[str, str, int, str]:
    return (
        row["label_asym_id"],
        row["auth_asym_id"],
        row["auth_seq_num"],
        row["ins_code"],
    )


def _order_and_chain_problems(
    record: Mapping[str, Any], retained: set[str]
) -> list[str]:
    problems: list[str] = []
    for list_name in _RESIDUE_LISTS:
        previous: tuple[str, int] | None = None
        for index, row in enumerate(record[list_name]):
            location = f"{list_name}[{index}]"
            locator = _residue_locator(row)
            if previous is not None and locator <= previous:
                problems.append(
                    f"{location}: residue locator {describe(locator)} is not in "
                    "strictly increasing (label_asym_id, entity_seq_id) order"
                )
            previous = locator
            label = row["label_asym_id"]
            if label not in retained:
                problems.append(
                    f"{location}.label_asym_id: chain {describe(label)} is not a "
                    "retained protein chain"
                )

    previous_cofactor: tuple[str, str, int, str] | None = None
    for index, row in enumerate(record["cofactor_templates"]):
        location = f"cofactor_templates[{index}]"
        locator = _cofactor_locator(row)
        if previous_cofactor is not None and locator <= previous_cofactor:
            problems.append(
                f"{location}: cofactor locator {describe(locator)} is not in "
                "strictly increasing occurrence order"
            )
        previous_cofactor = locator
        label = row["label_asym_id"]
        if label in retained:
            problems.append(
                f"{location}.label_asym_id: chain {describe(label)} conflicts with a "
                "retained protein chain"
            )
    return problems


def _identity_problems(record: Mapping[str, Any]) -> list[str]:
    by_locator: dict[tuple[str, int], dict[str, dict[Any, list[str]]]] = {}
    for list_name in _RESIDUE_LISTS:
        for index, row in enumerate(record[list_name]):
            locator = _residue_locator(row)
            entry = by_locator.setdefault(locator, {})
            for field in ("residue", "auth_seq_num", "ins_code"):
                entry.setdefault(field, {}).setdefault(row[field], []).append(
                    f"{list_name}[{index}]"
                )

    problems: list[str] = []
    for locator in sorted(by_locator):
        fields = by_locator[locator]
        for field in ("residue", "auth_seq_num", "ins_code"):
            values = fields.get(field, {})
            if len(values) <= 1:
                continue
            observed = ", ".join(
                f"{describe(value)} at {sorted(locations)!r}"
                for value, locations in sorted(
                    values.items(), key=lambda item: describe(item[0])
                )
            )
            first_location = min(
                location for locations in values.values() for location in locations
            )
            problems.append(
                f"{first_location}: conflicting residue {field} for "
                f"{describe(locator)}; observed {observed}"
            )
    return problems


def _alternate_problems(record: Mapping[str, Any]) -> list[str]:
    problems: list[str] = []
    for index, row in enumerate(record["alternate_conformer_decisions"]):
        selection = row["selection"]
        selected = row["selected_altloc"]
        if selection == "selected" and selected not in row["altloc_ids"]:
            problems.append(
                f"alternate_conformer_decisions[{index}].selected_altloc: "
                f"{describe(selected)} is not in altloc_ids "
                f"{describe(row['altloc_ids'])}"
            )
        elif selection == "unresolved" and selected is not None:
            problems.append(
                f"alternate_conformer_decisions[{index}].selected_altloc: expected "
                f"null for unresolved selection, got {describe(selected)}"
            )
    return problems


def _reason_code_problems(record: Mapping[str, Any]) -> list[str]:
    codes = set(record["reason_codes"])
    problems: list[str] = []
    if (
        any(
            row["selection"] == "unresolved"
            for row in record["alternate_conformer_decisions"]
        )
        and "unresolved_alternate_conformer" not in codes
    ):
        problems.append(
            "reason_codes: unresolved alternate conformer decisions require "
            "unresolved_alternate_conformer"
        )
    if record["missing_atom_residues"] and "missing_atom_residue_blocked" not in codes:
        problems.append(
            "reason_codes: non-empty missing_atom_residues requires "
            "missing_atom_residue_blocked"
        )
    if (
        any(row["decision"] == "blocked" for row in record["nonstandard_residue_decisions"])
        and "nonstandard_residue_blocked" not in codes
    ):
        problems.append(
            "reason_codes: blocked nonstandard residue decisions require "
            "nonstandard_residue_blocked"
        )
    if (
        any(row["decision"] == "blocked" for row in record["cofactor_templates"])
        and "cofactor_template_unavailable" not in codes
    ):
        problems.append(
            "reason_codes: blocked cofactor template rows require "
            "cofactor_template_unavailable"
        )
    return problems


def residue_decision_problems(record: Mapping[str, Any]) -> list[str]:
    """Return semantic problems in one schema-valid residue decisions record.

    The caller must first validate the record against ``dock_residue_decisions``.
    Checks cover lexical reason-code order, strictly increasing and unique locators in
    every decision list, cross-list residue identity agreement, retained-chain membership
    and separation, alternate-conformer selection consistency, and one-way reason-code
    containment for unresolved or blocked residue/component dispositions.  Exact equality
    with a fresh computation is left to full replay.
    """
    retained = {
        chain["label_asym_id"] for chain in record["retained_protein_chains"]
    }
    problems: list[str] = []
    reason_codes = record["reason_codes"]
    if reason_codes != sorted(reason_codes):
        problems.append(
            f"reason_codes: expected lexical schema order, got {describe(reason_codes)}"
        )
    problems.extend(_order_and_chain_problems(record, retained))
    problems.extend(_identity_problems(record))
    problems.extend(_alternate_problems(record))
    problems.extend(_reason_code_problems(record))
    location = f"residues[{record['receptor_id']}/{record['assembly_id']}]"
    return [f"{location}: {item}" for item in sorted(set(problems))]


__all__ = ["residue_decision_problems"]
