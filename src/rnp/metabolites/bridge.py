"""The metabolite to compound bridge of entry B (task book section 4.5).

``compounds_draft.tsv`` leaves ``stp_file`` and ``submission_id`` for the
researcher to fill in after running SwissTargetPrediction by hand. Once the
filled table has been ingested with ``rnp ingest compounds``, this module
joins three tables into ``metabolite_compound_map.tsv``:

* the accepted proposals (``stp_input.tsv``) give the ``metabolite_id`` of a
  compound, joined on the exact ``(name, smiles)`` pair of the proposal;
* the compound stage (``compound_structures.tsv``) gives the ``compound_id``,
  joined on ``stp_file``.

The join key is never the name alone: two metabolites can share a name. Any
ambiguity or missing key is an :class:`~rnp.errors.InputError`; the bridge is
a library function, not a third command.
"""

from __future__ import annotations

from ..errors import InputError
from ..io.tables import clean_text

MAP_COLUMNS: tuple[str, ...] = ("metabolite_id", "compound_id", "name", "stp_file")
MAP_NAME = "metabolite_compound_map.tsv"


def build_compound_map(
    draft_rows: list[dict[str, str]],
    stp_input_rows: list[dict[str, str]],
    compound_rows: list[dict[str, str]],
) -> list[dict[str, str]]:
    """Join filled draft rows to their metabolite and their registered compound."""
    problems: list[str] = []

    proposals: dict[tuple[str, str], str] = {}
    for index, row in enumerate(stp_input_rows, start=1):
        key = (clean_text(row.get("name", "")), clean_text(row.get("smiles", "")))
        if key in proposals:
            problems.append(
                f"stp_input row {index}: {key[0]} is proposed twice with the same SMILES"
            )
        proposals[key] = clean_text(row.get("metabolite_id", ""))

    compounds: dict[str, str] = {}
    for index, row in enumerate(compound_rows, start=1):
        stp_file = clean_text(row.get("stp_file", ""))
        if not stp_file:
            continue
        if stp_file in compounds:
            problems.append(
                f"compound row {index}: stp_file {stp_file!r} names two compounds"
                f" ({compounds[stp_file]} and {row.get('compound_id', '')})"
            )
        compounds[stp_file] = clean_text(row.get("compound_id", ""))

    joined: list[tuple[str, dict[str, str]]] = []
    for index, row in enumerate(draft_rows, start=1):
        name = clean_text(row.get("name", ""))
        stp_file = clean_text(row.get("stp_file", ""))
        where = f"compounds_draft row {index} ({name})"
        if not stp_file:
            problems.append(f"{where}: stp_file is empty; run SwissTargetPrediction and fill it in")
            continue
        metabolite_id = proposals.get((name, clean_text(row.get("smiles", ""))))
        if metabolite_id is None:
            problems.append(f"{where}: no accepted proposal has this name and SMILES")
        compound_id = compounds.get(stp_file)
        if compound_id is None:
            problems.append(f"{where}: no registered compound has stp_file {stp_file!r}")
        if metabolite_id is None or compound_id is None:
            continue
        joined.append(
            (
                metabolite_id,
                {
                    "metabolite_id": metabolite_id,
                    "compound_id": compound_id,
                    "name": name,
                    "stp_file": stp_file,
                },
            )
        )

    if problems:
        raise InputError("the metabolite to compound bridge is ambiguous", details=problems)
    return [row for _, row in sorted(joined, key=lambda item: item[0])]
