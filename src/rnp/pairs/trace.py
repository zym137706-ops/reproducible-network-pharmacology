"""Trace a candidate pair back through the records it stands on."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from ..analysis.compounds_link import CHECKED_SUBMISSIONS
from ..analysis.intersect import target_exclusion_reason
from ..errors import InputError
from ..io.tables import clean_text
from .model import (
    NominationInputs,
    format_probability,
    index_by,
    normalize_accession,
    pair_id,
    prediction_index,
    prediction_problems,
    split_codes,
    submission_problems,
)

#: What locates a prediction row: compound, export file and row number.
RowKey = tuple[str, str, int]


def trace_pair(row: dict[str, str], inputs: NominationInputs) -> dict[str, Any]:
    """Return every record a candidate-pair row is traced back through, or name the broken links.

    The chain is ``compound_id`` → ``structure_id`` → ``submission_id`` and its submission-log
    row → the prediction rows by export file and row number → the protein; for entry B also
    ``compound_id`` → ``metabolite_id`` → its feature occurrences. Every link must resolve and
    agree with the row, and the row's own counts must agree with the records it lists. Otherwise
    an :class:`~rnp.errors.InputError` names each problem.
    """
    chain, problems = _trace(row, inputs)
    if problems:
        raise InputError(
            f"pair {clean_text(row.get('pair_id')) or '?'} cannot be traced back to its records",
            details=problems,
        )
    return chain


def _trace(row: dict[str, str], inputs: NominationInputs) -> tuple[dict[str, Any], list[str]]:
    """Return the chain of one pair and the problems found while resolving it."""
    problems: list[str] = []

    def cell(key: str) -> str:
        return clean_text(row.get(key, ""))

    compound_id = cell("compound_id")
    structure_id = cell("structure_id")
    submission_id = cell("submission_id")
    species = cell("species")
    accession = cell("target_uniprot")
    metabolite_id = cell("metabolite_id")
    source_file = cell("source_file")
    codes = set(split_codes(cell("issue_codes")))

    # --- the identity cells are the id ---------------------------------------------------
    expected = pair_id(
        compound_id=compound_id,
        structure_id=structure_id,
        target_uniprot=accession,
        species=species,
    )
    if cell("pair_id") != expected:
        problems.append(
            f"pair_id is {cell('pair_id')!r}; the identity cells of this row give {expected!r}"
        )
    if species != inputs.species:
        problems.append(f"species is {species!r}; the run is {inputs.species!r}")

    # --- the compound ------------------------------------------------------------------
    registered = _index(inputs.compounds, "compound_id", "compounds_registered.tsv", problems)
    compound = registered.get(compound_id)
    if compound is None:
        problems.append(f"compound_id {compound_id!r} is not a registered compound")
    else:
        registered_group = clean_text(compound.get("group")) or "all"
        if cell("group") != registered_group:
            problems.append(
                f"group is {cell('group')!r} in the pair; the compound is registered in "
                f"group {registered_group!r}"
            )
        for name, actual in (
            ("structure_id", structure_id),
            ("submission_id", submission_id),
        ):
            registered_value = clean_text(compound.get(name, ""))
            if actual != registered_value:
                problems.append(
                    f"{name} is {actual!r} in the pair; compounds_registered.tsv has "
                    f"{registered_value!r}"
                )

    # --- the structure and the submission --------------------------------------------------
    structure = None
    status = ""
    if inputs.compound_structures is not None:
        structures = _index(
            inputs.compound_structures, "compound_id", "compound_structures.tsv", problems
        )
        structure = structures.get(compound_id)
        status = clean_text(structure.get("submission_status")) if structure else ""
        if structure_id:
            if structure is None:
                problems.append(
                    f"structure_id {structure_id!r} is not registered: the compounds stage has "
                    f"no row for compound {compound_id!r}"
                )
            elif structure["structure_id"] != structure_id or (
                clean_text(structure.get("structure_status")) != "registered"
            ):
                problems.append(
                    f"the compounds stage has structure {structure['structure_id']!r} "
                    f"({clean_text(structure.get('structure_status'))}) for compound "
                    f"{compound_id!r}; the pair names {structure_id!r}"
                )
    verified = bool(submission_id) and status in CHECKED_SUBMISSIONS
    if ("submission_not_verified" in codes) == verified:
        state = "is not verified against a submission log" if not verified else "is verified"
        problems.append(
            f"the submission {submission_id!r} {state}, but issue_codes "
            f"{'holds' if verified else 'lacks'} submission_not_verified"
        )

    log = None
    if inputs.submission_log is not None:
        logs = _index(inputs.submission_log, "stp_file", "submission log", problems)
        stp_file = clean_text(compound.get("stp_file", "")) if compound else ""
        log = logs.get(stp_file) if stp_file else None
    if compound is not None:
        problems.extend(submission_problems(compound, structure, log, inputs.species))

    # --- the prediction rows -----------------------------------------------------------------
    targets = prediction_index(inputs.targets)
    listed = _row_numbers(cell("prediction_rows"))
    if listed is None:
        problems.append(f"prediction_rows {cell('prediction_rows')!r} is not a list of row numbers")
        listed = []
    else:
        if len(listed) != len(set(listed)) or listed != sorted(listed):
            problems.append(f"prediction_rows {cell('prediction_rows')!r} is not sorted and unique")
        if cell("n_prediction_rows") != str(len(listed)):
            problems.append(
                f"n_prediction_rows is {cell('n_prediction_rows')!r}, but the pair lists "
                f"{len(listed)} prediction rows"
            )
    prediction_rows: list[dict[str, Any]] = []
    for number in listed:
        target = targets.get((compound_id, source_file, number))
        if target is None:
            problems.append(
                f"{source_file} row {number} is not a prediction row of compound {compound_id!r}"
            )
            continue
        reason = target_exclusion_reason(target)
        if reason:
            problems.append(f"{source_file} row {number} is excluded: {reason}")
            continue
        if compound is not None:
            problems.extend(
                f"{source_file} row {number}: {error}"
                for error in prediction_problems(target, compound)
            )
        protein = _protein_of(target)
        if protein != accession:
            problems.append(
                f"{source_file} row {number} is the prediction of protein {protein!r}, "
                f"not of {accession!r}"
            )
            continue
        prediction_rows.append(target)
    for (owner, file_name, number), target in targets.items():
        if owner != compound_id or target_exclusion_reason(target):
            continue
        if _protein_of(target) == accession and (file_name != source_file or number not in listed):
            problems.append(
                f"{file_name} row {number} is a prediction of protein {accession!r}, but the "
                "pair does not list it"
            )
    if prediction_rows:
        highest = format_probability(max(float(item["probability"]) for item in prediction_rows))
        if cell("max_probability") != highest:
            problems.append(
                f"max_probability is {cell('max_probability')!r}; the highest probability of "
                f"the listed rows is {highest!r}"
            )

    # --- entry B: the metabolite and its features --------------------------------------------
    map_row = None
    occurrences: list[dict[str, str]] = []
    if inputs.metabolite_map is not None:
        bridged = _index(
            inputs.metabolite_map, "compound_id", "metabolite_compound_map.tsv", problems
        )
        map_row = bridged.get(compound_id)
        if map_row is None:
            if metabolite_id:
                problems.append(
                    f"metabolite_id {metabolite_id!r}: compound {compound_id!r} is not bridged "
                    "from any metabolite"
                )
        elif clean_text(map_row["metabolite_id"]) != metabolite_id:
            problems.append(
                f"compound {compound_id!r} is bridged from metabolite "
                f"{map_row['metabolite_id']!r}; the pair names {metabolite_id!r}"
            )
        if inputs.metabolites_registered is not None and metabolite_id:
            occurrences = [
                item
                for item in inputs.metabolites_registered
                if clean_text(item.get("metabolite_id", "")) == metabolite_id
            ]
            if not occurrences:
                problems.append(
                    f"metabolite {metabolite_id!r} has no occurrence in metabolites_registered.tsv"
                )

    chain: dict[str, Any] = {
        "pair_id": cell("pair_id"),
        "group": cell("group"),
        "compound_id": compound_id,
        "structure_id": structure_id,
        "submission_id": submission_id,
        "species": species,
        "target_uniprot": accession,
        "metabolite_id": metabolite_id,
        "compound": compound,
        "structure": structure,
        "submission_log": log,
        "prediction_rows": prediction_rows,
        "metabolite_map": map_row,
        "metabolite_occurrences": occurrences,
    }
    return chain, problems


def _row_numbers(value: str) -> list[int] | None:
    """Return the row numbers of a prediction_rows cell, or None when it is not such a list."""
    numbers: list[int] = []
    for number in split_codes(value):
        if not (number.isascii() and number.isdigit()):
            return None
        numbers.append(int(number))
    return numbers


def _protein_of(target: dict[str, Any]) -> str:
    """Return the protein of a prediction row: its accession, or the cell when it is not one."""
    try:
        return normalize_accession(target.get("uniprot_id", ""))
    except ValueError:
        return clean_text(target.get("uniprot_id", ""))


def _index(
    rows: Sequence[dict[str, Any]], key: str, name: str, problems: list[str]
) -> dict[Any, dict[str, Any]]:
    """Index rows by a column, turning a repeated key into a problem instead of an error."""
    try:
        return index_by(rows, key, name)
    except InputError as exc:
        problems.extend(f"{exc.message}: {detail}" for detail in exc.details)
        return {}


__all__ = ["trace_pair"]
