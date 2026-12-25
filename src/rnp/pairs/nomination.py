"""Nomination of compound–protein candidate pairs (v0.4.0, milestone M1).

A candidate pair is one registered compound with one registered structure and one protein (one
UniProt accession) in one species. :func:`nominate` derives the pairs of an analysis from the
audited tables of the stages before it and from nothing else: the prediction rows of
``targets.tsv``, the registered compounds, and the edges, exclusions and intersection genes of
``rnp intersect``. It opens no file and writes nothing.

Two rules carry the design (docs/docking.md, section 2.1):

* Identity is content. ``pair_id`` is derived from the compound, the structure, the protein and
  the species, so the order of the inputs changes nothing, and every pair is traced back through
  its own columns by :func:`rnp.pairs.trace_pair`.
* The intersection keeps one record per compound and gene, the one with the highest probability.
  The nomination goes back to the prediction rows instead: every protein record of the gene
  becomes its own pair with its own evidence, and each pair states whether it is the record its
  network edge was built from. Nothing of the intersection is changed.

A pair is proposed, never admitted: without a recorded decision it is ``needs_review``, or
``not_applicable`` when the run has no structure for the compound. A predicted association is
not a validated mechanism, and nothing here says which pairs are suitable for docking.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from decimal import Decimal, InvalidOperation
from typing import Any

from ..analysis.compounds_link import CHECKED_SUBMISSIONS
from ..errors import InputError
from ..io.tables import clean_text
from ..normalize.hgnc import GeneMapper
from ..structures.model import schema_problems
from .model import (
    EXCLUDED_FROM_NETWORK,
    ISSUE_CODES,
    NETWORK_RESULTS,
    NOT_PAIRABLE_REASONS,
    RULE_VERSION,
    SPECIES,
    STATUS_VALUES,
    Linked,
    Nomination,
    NominationInputs,
    edge_key,
    format_probability,
    index_by,
    join_codes,
    linked_rows,
    pair_id,
    row_sort_key,
    split_codes,
)
from .trace import RowKey, trace_pair

__all__ = [
    "RowKey",
    "check_nomination",
    "nominate",
    "summarize",
]


def _derived_fields(first: Linked, members: set[tuple[str, str]]) -> dict[str, str]:
    """Use the earliest eligible export row for mapping details, independent of input order."""
    return {
        "hgnc_id": first.mapped.hgnc_id if first.gene else "",
        "mapping_status": first.mapped.mapping_status,
        "mapping_conflict": "true" if first.mapped.mapping_conflict else "false",
        "ambiguous_symbols": first.mapped.ambiguous_symbols,
        "disease_intersection": (
            "not_evaluated"
            if not first.gene
            else "member"
            if (first.group, first.gene) in members
            else "non_member"
        ),
    }


def nominate(inputs: NominationInputs, mapper: GeneMapper) -> Nomination:
    """Derive the candidate pairs of an analysis. Nothing is admitted here.

    Every prediction row that carries one protein becomes evidence of exactly one pair; the
    rows that cannot form one are returned with the reason instead of being dropped. The rows of
    one protein must agree on one gene mapping; otherwise the nomination is refused with the
    rows, because the gene of the protein has to be resolved first (review gate G3).
    """
    if inputs.species not in SPECIES:
        raise InputError(
            f"unsupported species {inputs.species!r}",
            details=["candidate pairs are defined for " + " and ".join(SPECIES)],
        )
    registered = index_by(inputs.compounds, "compound_id", "compounds_registered.tsv")
    structures = (
        {}
        if inputs.compound_structures is None
        else index_by(inputs.compound_structures, "compound_id", "compound_structures.tsv")
    )
    bridged = (
        {}
        if inputs.metabolite_map is None
        else index_by(inputs.metabolite_map, "compound_id", "metabolite_compound_map.tsv")
    )
    edges = index_by(inputs.edges, edge_key, "edges.tsv")
    members = {
        (clean_text(item["group"]), clean_text(item["gene"])) for item in inputs.intersection_genes
    }
    linked, refused = linked_rows(inputs, mapper)

    records: dict[tuple[str, str], list[Linked]] = {}
    for item in linked:
        records.setdefault((item.compound_id, item.accession), []).append(item)

    rows: list[dict[str, str]] = []
    codes_of: list[set[str]] = []
    for (compound_id, accession), items in records.items():
        items.sort(key=lambda item: item.row_number)
        first = items[0]
        outcomes = {
            (item.mapped.gene_symbol, item.mapped.hgnc_id, item.mapped.mapping_conflict)
            for item in items
        }
        if len(outcomes) != 1:
            raise InputError(
                f"the prediction rows of protein {accession} (compound {compound_id!r}) do not "
                "agree on one gene",
                details=[
                    f"{item.source_file} row {item.row_number}: " + _mapping_label(item)
                    for item in items
                ]
                + ["resolve the gene of this protein (review gate G3) before nominating pairs"],
            )
        gene = first.gene
        conflict = first.mapped.mapping_conflict
        compound = registered[compound_id]
        structure_id = clean_text(compound.get("structure_id", ""))
        submission_id = clean_text(first.row.get("submission_id", ""))
        structure = structures.get(compound_id)
        numbers = sorted({item.row_number for item in items})

        codes = {"no_decision_recorded"}
        if not structure_id:
            codes.add("structure_undetermined")
        if (
            not submission_id
            or structure is None
            or clean_text(structure.get("submission_status")) not in CHECKED_SUBMISSIONS
        ):
            codes.add("submission_not_verified")
        if not gene:
            codes.add("gene_mapping_conflict" if conflict else "gene_unmapped")
        edge = edges.get((first.group, compound_id, gene)) if gene else None
        if gene and edge is None:
            raise InputError(
                "the prediction rows and the intersection do not belong to the same run",
                details=[
                    f"compound {compound_id!r} in group {first.group!r}: protein {accession} maps "
                    f"to gene {gene!r}, but the intersection has no edge for it",
                    "re-run rnp intersect on this targets.tsv before nominating pairs",
                ],
            )
        if gene:
            is_edge_record = any(_is_edge_record(item.row, edge) for item in items)
            network_result = "edge_record" if is_edge_record else "other_record"
        else:
            network_result = "none"
        rows.append(
            {
                "pair_id": pair_id(
                    compound_id=compound_id,
                    structure_id=structure_id,
                    target_uniprot=accession,
                    species=inputs.species,
                ),
                "group": first.group,
                "compound_id": compound_id,
                "structure_id": structure_id,
                "submission_id": submission_id,
                "species": inputs.species,
                "target_uniprot": accession,
                "metabolite_id": (
                    clean_text(bridged[compound_id]["metabolite_id"])
                    if compound_id in bridged
                    else ""
                ),
                "source_file": first.source_file,
                "prediction_rows": ";".join(str(number) for number in numbers),
                "n_prediction_rows": str(len(numbers)),
                "max_probability": format_probability(
                    max(float(item.row["probability"]) for item in items)
                ),
                "gene": gene,
                **_derived_fields(first, members),
                "n_protein_records": "1",
                "network_result": network_result,
                "eligibility_status": "needs_review" if structure_id else "not_applicable",
                "issue_codes": "",
                "decision_source": "not_recorded",
                "decision_ref": "",
                "rules_version": "",
                "reviewer": "",
                "reason_codes": "",
                "disease_evidence_refs": "",
            }
        )
        codes_of.append(codes)

    # A gene can be carried by several proteins of the same compound: each is its own pair, and
    # each states how many protein records the gene has.
    proteins: dict[tuple[str, str, str], set[str]] = {}
    for row in rows:
        if row["gene"]:
            key = (row["group"], row["compound_id"], row["gene"])
            proteins.setdefault(key, set()).add(row["target_uniprot"])
    for row, codes in zip(rows, codes_of, strict=True):
        if row["gene"]:
            count = len(proteins[(row["group"], row["compound_id"], row["gene"])])
            row["n_protein_records"] = str(count)
            if count > 1:
                codes.add("multiple_protein_records")
        row["issue_codes"] = join_codes(codes)
    rows.sort(key=row_sort_key)
    return Nomination(
        rows=rows,
        not_pairable=sorted(
            refused,
            key=lambda item: (item["compound_id"], item["source_file"], int(item["row_number"])),
        ),
        summary=summarize(rows, refused),
    )


def summarize(
    rows: Sequence[dict[str, str]], not_pairable: Sequence[dict[str, str]]
) -> dict[str, Any]:
    """Count the pairs and account for every prediction row that could not become one."""
    refused = {reason: 0 for reason in NOT_PAIRABLE_REASONS}
    for item in not_pairable:
        refused[item["reason"]] += 1
    several = [
        (row["group"], row["compound_id"], row["gene"])
        for row in rows
        if int(row["n_protein_records"]) > 1
    ]
    return {
        "pairs": len(rows),
        "prediction_rows_in_pairs": sum(int(row["n_prediction_rows"]) for row in rows),
        "not_pairable": refused,
        "statuses": {
            status: sum(1 for row in rows if row["eligibility_status"] == status)
            for status in STATUS_VALUES
        },
        "network_results": {
            value: sum(1 for row in rows if row["network_result"] == value)
            for value in NETWORK_RESULTS
        },
        "disease_members": sum(1 for row in rows if row["disease_intersection"] == "member"),
        "genes_with_multiple_protein_records": len(set(several)),
        "pairs_with_multiple_protein_records": len(several),
        "issue_counts": {
            code: sum(1 for row in rows if code in split_codes(row["issue_codes"]))
            for code in ISSUE_CODES
        },
        "rules_version": RULE_VERSION,
    }


def check_nomination(
    rows: Sequence[dict[str, str]], inputs: NominationInputs, mapper: GeneMapper
) -> list[str]:
    """Return the problems that make candidate pairs disagree with the tables they come from.

    Three things are checked. Each row is schema-valid and is traced back through its own
    columns (:func:`rnp.pairs.trace_pair`). Every prediction row is accounted for: it is the
    evidence of exactly one pair, or it is a row the intersection excluded or that cannot form a
    pair. And the table agrees with the intersection: each network edge was built from exactly
    one listed prediction row, a pair that names a gene has no excluded row, and the number of
    protein records of a gene is the one the prediction rows give.
    """
    if inputs.species not in SPECIES:
        return [f"unsupported species {inputs.species!r}"]
    problems: list[str] = []
    by_id: dict[str, dict[str, str]] = {}
    valid = True
    for number, row in enumerate(rows, start=1):
        pair = clean_text(row.get("pair_id")) or f"<row {number}>"
        found = schema_problems("candidate_pairs_row", row)
        valid = valid and not found
        problems.extend(f"pair {pair} (row {number}): {problem}" for problem in found)
        try:
            trace_pair(row, inputs)
        except InputError as exc:
            problems.extend(f"pair {pair} (row {number}): {detail}" for detail in exc.details)
        by_id[pair] = dict(row)
    ids = Counter(clean_text(row.get("pair_id")) for row in rows)
    problems.extend(
        f"pair_id {value!r} appears {count} times"
        for value, count in sorted(ids.items())
        if count > 1 and value
    )
    if valid and list(rows) != sorted(rows, key=row_sort_key):
        problems.append("the rows are not in the table order (group, compound, gene, protein)")

    try:
        linked, refused = linked_rows(inputs, mapper)
    except InputError as exc:
        return [*problems, exc.message, *exc.details]
    pairable = {item.key: item for item in linked}
    excluded = {
        (item["compound_id"], item["source_file"], int(item["row_number"])): item["reason"]
        for item in refused
    }
    raw: dict[RowKey, dict[str, Any]] = {}
    for target in inputs.targets:
        key = _key_of(target)
        if key[2]:
            raw[key] = target
    listed: dict[RowKey, list[str]] = {}
    for row in rows:
        pair = clean_text(row.get("pair_id"))
        for text in split_codes(clean_text(row.get("prediction_rows"))):
            number = int(text) if _is_row_number(text) else 0
            key = (clean_text(row.get("compound_id")), clean_text(row.get("source_file")), number)
            listed.setdefault(key, []).append(pair)
    network_excluded = {
        (
            clean_text(item.get("compound_id")),
            clean_text(item.get("source_file")),
            _number(item),
        )
        for item in inputs.exclusions
        if clean_text(item.get("reason")) == EXCLUDED_FROM_NETWORK and _number(item)
    }
    problems.extend(_accounting_problems(listed, by_id, pairable, excluded, network_excluded))
    members = {
        (clean_text(item["group"]), clean_text(item["gene"])) for item in inputs.intersection_genes
    }
    first_by_protein: dict[tuple[str, str], Linked] = {}
    for item in sorted(linked, key=lambda item: item.row_number):
        first_by_protein.setdefault((item.compound_id, item.accession), item)
    for pair, row in by_id.items():
        first = first_by_protein.get(
            (clean_text(row.get("compound_id")), clean_text(row.get("target_uniprot")))
        )
        if first is None:
            continue
        for field, expected in _derived_fields(first, members).items():
            if clean_text(row.get(field)) != expected:
                problems.append(
                    f"pair {pair}: {field} is {row.get(field)!r}; "
                    f"{_label(first.key)} and the intersection give {expected!r}"
                )
    problems.extend(
        _intersection_problems(
            rows, listed, pairable, excluded, raw, inputs.edges, inputs.exclusions
        )
    )
    problems.extend(_protein_count_problems(rows, linked))
    return problems


def _accounting_problems(
    listed: dict[RowKey, list[str]],
    by_id: dict[str, dict[str, str]],
    pairable: dict[RowKey, Linked],
    excluded: dict[RowKey, str],
    network_excluded: set[RowKey],
) -> list[str]:
    """Return where the listed prediction rows and the pairs that list them disagree."""
    problems: list[str] = []
    for key, owners in listed.items():
        if key not in pairable:
            state = excluded.get(key, "not a prediction row that can form a pair")
            problems.append(f"{_label(key)} is listed by pair {owners[0]}, but it is {state}")
        elif len(owners) > 1:
            problems.append(f"{_label(key)} is listed by several pairs: {', '.join(owners)}")
    for key, item in pairable.items():
        owners = listed.get(key, [])
        if not owners:
            problems.append(
                f"{_label(key)}: the prediction of protein {item.accession} belongs to no pair"
            )
            continue
        gene = clean_text(by_id.get(owners[0], {}).get("gene"))
        if item.gene != gene:
            problems.append(
                f"{_label(key)} maps to gene {item.gene or '<none>'!r}; "
                f"pair {owners[0]} names {gene or '<none>'!r}"
            )
        if gene and key in excluded:
            problems.append(
                f"pair {owners[0]} names gene {gene!r}, but its prediction row {_label(key)} "
                f"is excluded from the intersection ({excluded[key]})"
            )
        if not item.gene and key not in network_excluded:
            problems.append(
                f"pair {owners[0]} has no gene, but its prediction row {_label(key)} is not "
                "excluded from the intersection"
            )
    return problems


def _intersection_problems(
    rows: Sequence[dict[str, str]],
    listed: dict[RowKey, list[str]],
    pairable: dict[RowKey, Linked],
    excluded: dict[RowKey, str],
    raw: dict[RowKey, dict[str, Any]],
    edges: Sequence[dict[str, str]],
    exclusions: Sequence[dict[str, str]],
) -> list[str]:
    """Return where the pairs disagree with the edges and the exclusions of the intersection."""
    problems: list[str] = []
    by_gene: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        gene = clean_text(row.get("gene"))
        if gene:
            key = (clean_text(row.get("group")), clean_text(row.get("compound_id")), gene)
            by_gene.setdefault(key, []).append(dict(row))

    seen: set[tuple[str, str, str]] = set()
    for edge in edges:
        key = edge_key(edge)
        scope = f"group {key[0]!r}, compound {key[1]!r} and gene {key[2]!r}"
        where = f"the edge of {scope}"
        if key in seen:
            problems.append(f"edges.tsv has more than one edge of {scope}")
            continue
        seen.add(key)
        records = [
            row
            for row in by_gene.get(key, [])
            if clean_text(row.get("network_result")) == "edge_record"
        ]
        protein = clean_text(edge.get("uniprot_id"))
        if not protein:
            if records:
                problems.append(
                    f"{where} was built from a prediction row without a UniProt ID, but pair "
                    f"{records[0]['pair_id']} claims to be its record"
                )
            continue
        if len(records) != 1:
            problems.append(
                f"{where} was built from protein {protein!r}, but {len(records)} pairs claim "
                "to be its record"
            )
            continue
        record = clean_text(records[0].get("pair_id"))
        keys = [item for item, owners in listed.items() if owners == [record]]
        if not any(_is_edge_record(raw[item], edge) for item in keys if item in raw):
            problems.append(
                f"{where} was built from a prediction row that pair {record} does not list, "
                "although it claims to be the record of that edge"
            )
    for key, group_rows in by_gene.items():
        if key not in seen:
            names = ", ".join(sorted(clean_text(row.get("pair_id")) for row in group_rows))
            problems.append(
                f"the intersection has no edge of group {key[0]!r}, compound {key[1]!r} and "
                f"gene {key[2]!r}, but pairs {names} name it"
            )

    for exclusion in exclusions:
        key = _key_of(exclusion)
        reason = clean_text(exclusion.get("reason"))
        if not key[2] or key not in raw:
            problems.append(
                "target_exclusions.tsv lists a row that is not in targets.tsv: "
                f"compound {key[0]!r}, {key[1] or '<no file>'} row {key[2] or '?'}"
            )
            continue
        if reason in ("composite_target", "multi_symbol_common_name"):
            if excluded.get(key) != reason:
                found = excluded.get(key, "a row that can form a pair")
                problems.append(
                    f"target_exclusions.tsv excludes {_label(key)} as {reason}; the prediction "
                    f"rows make it {found}"
                )
        elif reason == EXCLUDED_FROM_NETWORK:
            continue  # the accounting above tied these rows to the pairs without a gene
        else:
            problems.append(
                f"target_exclusions.tsv excludes {_label(key)} with an unknown reason {reason!r}"
            )
    return problems


def _protein_count_problems(rows: Sequence[dict[str, str]], linked: Sequence[Linked]) -> list[str]:
    """Return the pairs whose count of protein records is not the one the prediction rows give."""
    proteins: dict[tuple[str, str, str], set[str]] = {}
    for item in linked:
        if item.gene:
            proteins.setdefault((item.group, item.compound_id, item.gene), set()).add(
                item.accession
            )
    problems: list[str] = []
    for row in rows:
        gene = clean_text(row.get("gene"))
        if not gene:
            continue
        key = (clean_text(row.get("group")), clean_text(row.get("compound_id")), gene)
        expected = len(proteins.get(key, set()))
        if clean_text(row.get("n_protein_records")) != str(expected):
            problems.append(
                f"pair {clean_text(row.get('pair_id'))}: n_protein_records is "
                f"{clean_text(row.get('n_protein_records'))!r}; the prediction rows give "
                f"{expected} protein record{'' if expected == 1 else 's'} for gene {gene!r} of "
                f"compound {key[1]!r} in group {key[0]!r}"
            )
    return problems


def _is_edge_record(row: dict[str, Any], edge: dict[str, Any]) -> bool:
    """True when a prediction row is the record the network edge was built from.

    Check the export and submission binding as well as the four prediction fields.
    """
    try:
        # targets.tsv uses .10g, while edges.tsv serializes the parsed float (1 -> 1.0).
        probability = Decimal(str(row["probability"]))
        edge_probability = Decimal(str(edge["probability"]))
    except (KeyError, InvalidOperation):
        return False
    return (
        clean_text(row.get("source_file")) == clean_text(edge.get("source_file"))
        and clean_text(row.get("submission_id")) == clean_text(edge.get("submission_id"))
        and clean_text(row.get("target")) == clean_text(edge.get("target_raw"))
        and clean_text(row.get("common_name")) == clean_text(edge.get("common_name_raw"))
        and clean_text(row.get("uniprot_id")) == clean_text(edge.get("uniprot_id"))
        and probability.is_finite()
        and edge_probability.is_finite()
        and probability == edge_probability
    )


def _mapping_label(item: Linked) -> str:
    """Return how one prediction row mapped, for the message that refuses a split protein."""
    if item.mapped.mapping_conflict:
        return f"a conflict between {item.mapped.gene_symbol!r} and the accession"
    return f"gene {item.mapped.gene_symbol!r}" if item.mapped.gene_symbol else "no gene"


def _is_row_number(text: str) -> bool:
    return text.isascii() and text.isdigit() and int(text) > 0


def _number(row: dict[str, Any]) -> int:
    """Return the row number a targets.tsv or exclusions row carries, or 0 when it has none."""
    text = clean_text(row.get("row_number"))
    return int(text) if _is_row_number(text) else 0


def _key_of(row: dict[str, Any]) -> RowKey:
    """Return what a targets.tsv or exclusions row says locates it."""
    return (clean_text(row.get("compound_id")), clean_text(row.get("source_file")), _number(row))


def _label(key: RowKey) -> str:
    return f"{key[1]} row {key[2]} of compound {key[0]!r}"
