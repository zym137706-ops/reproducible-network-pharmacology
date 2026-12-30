"""Semantic guards for a schema-valid component decisions record.

This module checks one ``dock_component_decisions`` record after JSON Schema validation.  It
performs no file I/O, rule decoding, component classification or docking preparation, and it
does not expand the schema: callers decide how these problems are reported.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

_CATEGORIES = (
    "water",
    "metal",
    "cofactor",
    "native_control",
    "other_ligand",
)


def _occurrence(row: Mapping[str, Any]) -> tuple[Any, ...]:
    """Return the mmCIF occurrence identity of one component row."""
    return (
        row["label_asym_id"],
        row["auth_asym_id"],
        row["auth_seq_num"],
        row["ins_code"],
    )


def _occurrence_text(occurrence: tuple[Any, ...]) -> str:
    label, auth, seq, ins = occurrence
    return f"({label!r}, {auth!r}, {seq!r}, {ins!r})"


def _class_problems(record: Mapping[str, Any]) -> list[str]:
    problems: list[str] = []
    comp_ids = [entry["comp_id"] for entry in record["component_classes"]]
    if comp_ids != sorted(comp_ids):
        problems.append(
            f"component_classes: expected sorted comp_id order, got {comp_ids!r}"
        )
    duplicates = sorted({comp_id for comp_id in comp_ids if comp_ids.count(comp_id) > 1})
    if duplicates:
        problems.append(f"component_classes: duplicate comp_id {duplicates!r}")
    return problems


def _decision_problems(
    record: Mapping[str, Any], retained: set[str]
) -> list[str]:
    problems: list[str] = []
    target = record["native_control_target"]
    target_comp_id = target["comp_id"]
    target_label = target["label_asym_id"]
    target_pair = (target_comp_id, target_label)
    if target_label in retained:
        problems.append(
            "native_control_target.label_asym_id: "
            f"{target_label!r} conflicts with a retained protein chain"
        )

    by_occurrence: dict[tuple[Any, ...], list[tuple[str, int, Mapping[str, Any]]]] = {}
    decisions = record["component_decisions"]
    for category in _CATEGORIES:
        rows = decisions[category]
        previous: tuple[Any, ...] | None = None
        for index, row in enumerate(rows):
            location = f"component_decisions.{category}[{index}]"
            occurrence = _occurrence(row)
            if previous is not None and occurrence <= previous:
                problems.append(
                    f"{location}: component occurrence {_occurrence_text(occurrence)} "
                    "is not in strictly increasing locator order"
                )
            previous = occurrence

            label = row["label_asym_id"]
            if label in retained:
                problems.append(
                    f"{location}.label_asym_id: chain {label!r} conflicts with a "
                    "retained protein chain"
                )

            by_occurrence.setdefault(occurrence, []).append((category, index, row))
            if category == "native_control":
                if (
                    row["comp_id"] != target_comp_id
                    or row["label_asym_id"] != target_label
                ):
                    problems.append(
                        f"{location}: native_control row (comp_id "
                        f"{row['comp_id']!r}, label_asym_id {row['label_asym_id']!r}) "
                        f"does not match native_control_target {target_pair!r}"
                    )
                continue

            if (row["comp_id"], row["label_asym_id"]) == target_pair:
                problems.append(
                    f"{location}: component matches the native control target "
                    f"{target_pair!r}; native control must be classified only as "
                    "native_control"
                )
            policy = row["policy"]
            decision = row["decision"]
            if policy == "remove_all" and decision not in ("removed", "blocked"):
                problems.append(
                    f"{location}: policy remove_all requires decision removed or blocked, "
                    f"got {decision!r}"
                )
            elif policy == "retain_all" and decision not in ("kept", "blocked"):
                problems.append(
                    f"{location}: policy retain_all requires decision kept or blocked, "
                    f"got {decision!r}"
                )

    for occurrence, entries in by_occurrence.items():
        if len(entries) == 1:
            continue
        locations = ", ".join(
            f"component_decisions.{category}[{index}]"
            for category, index, _ in entries
        )
        occurrence_name = _occurrence_text(occurrence)
        categories = sorted({category for category, _, _ in entries})
        problems.append(
            f"component_decisions: component occurrence {occurrence_name} is repeated "
            f"in categories {categories!r} at {locations}"
        )
        comp_ids = sorted({str(row["comp_id"]) for _, _, row in entries})
        if len(comp_ids) > 1:
            problems.append(
                f"component_decisions: component occurrence {occurrence_name} "
                f"conflicts on comp_id {comp_ids!r}"
            )
    return problems


def component_decision_problems(record: Mapping[str, Any]) -> list[str]:
    """Return semantic problems in one schema-valid component decisions record.

    The caller must first validate the record against ``dock_component_decisions``.  The
    returned details are deterministic and field-addressed.  Checks cover reason-code order,
    component class ordering and uniqueness, per-category occurrence ordering, one component
    row per occurrence across all five categories, separation from retained protein chains,
    native-control identity, native-control classification in non-native categories, and
    policy/decision consistency for self-describing policies.
    """
    retained = {
        chain["label_asym_id"]
        for chain in record["retained_protein_chains"]
    }
    problems: list[str] = []
    reason_codes = record["reason_codes"]
    if reason_codes != sorted(reason_codes):
        problems.append(
            f"reason_codes: expected lexical schema order, got {list(reason_codes)!r}"
        )
    problems.extend(_class_problems(record))
    problems.extend(_decision_problems(record, retained))
    location = f"components[{record['receptor_id']}/{record['assembly_id']}]"
    return [f"{location}: {item}" for item in sorted(set(problems))]


__all__ = ["component_decision_problems"]
