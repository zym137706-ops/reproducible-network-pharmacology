"""Identity and inputs of the candidate-pair nomination (v0.4.0, milestone M1).

A candidate pair is one registered compound with one registered structure and one protein (one
UniProt accession) in one species. This module holds what the nomination, the traceability check
and the agreement check share: the column contract, the content id, the protein accession rule,
and the classification of the prediction rows exactly as the intersection performed it.
"""

from __future__ import annotations

import hashlib
import re
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from typing import Any

from ..acquire.endpoints import is_uniprot_accession
from ..analysis.compounds_link import CHECKED_SUBMISSIONS
from ..analysis.intersect import classify_target
from ..errors import InputError
from ..io.tables import clean_text
from ..normalize.hgnc import GeneMapper, MapResult
from ..structures.submissions import species_label

RULE_VERSION = "v0.4.0-pair-nomination"
SPECIES = ("Homo_sapiens", "Mus_musculus")
PAIR_COLUMNS = [
    "pair_id",
    "group",
    "compound_id",
    "structure_id",
    "submission_id",
    "species",
    "target_uniprot",
    "metabolite_id",
    "source_file",
    "prediction_rows",
    "n_prediction_rows",
    "max_probability",
    "gene",
    "hgnc_id",
    "mapping_status",
    "mapping_conflict",
    "ambiguous_symbols",
    "n_protein_records",
    "network_result",
    "disease_intersection",
    "eligibility_status",
    "issue_codes",
    "decision_source",
    "decision_ref",
    "rules_version",
    "reviewer",
    "reason_codes",
    "disease_evidence_refs",
]
#: The stable codes of ``issue_codes``. They name the facts of a nomination; none of them is a
#: judgement on the pair.
ISSUE_CODES = (
    "gene_mapping_conflict",
    "gene_unmapped",
    "multiple_protein_records",
    "no_decision_recorded",
    "structure_undetermined",
    "submission_not_verified",
)
#: Why a prediction row cannot form a pair. The first two are the intersection's own reasons for
#: leaving a record out of the single-gene tables (review gate G4); the third is a row without a
#: protein to name.
NOT_PAIRABLE_REASONS = (
    "composite_target",
    "multi_symbol_common_name",
    "missing_uniprot_accession",
)
#: The intersection's reason for a row that carries a protein but no usable gene.
EXCLUDED_FROM_NETWORK = "unmapped_or_conflicting_gene"
STATUS_VALUES = ("included", "excluded", "needs_review", "not_applicable")
NETWORK_RESULTS = ("edge_record", "other_record", "none")

_ID_SEPARATOR = "\x1f"
_ISOFORM = re.compile(r"[0-9]+")


@dataclass(frozen=True)
class NominationInputs:
    """The audited tables a nomination is derived from, as they were read; nothing is opened here.

    ``targets``, ``compounds``, ``edges``, ``exclusions`` and ``intersection_genes`` are the rows
    of ``targets.tsv``, ``compounds_registered.tsv``, ``edges.tsv``, ``target_exclusions.tsv`` and
    ``intersection_genes.tsv``. ``compound_structures`` (rows of compound_structures.tsv) and
    ``submission_log`` (rows of the log) are None when the ingest ran without a compounds stage.
    ``metabolite_map`` (rows of metabolite_compound_map.tsv) and ``metabolites_registered`` (rows
    of metabolites_registered.tsv) are the entry-B tables and None for entry A.
    """

    targets: Sequence[dict[str, Any]]
    compounds: Sequence[dict[str, str]]
    edges: Sequence[dict[str, str]]
    exclusions: Sequence[dict[str, str]]
    intersection_genes: Sequence[dict[str, str]]
    species: str
    compound_structures: Sequence[dict[str, str]] | None = None
    metabolite_map: Sequence[dict[str, str]] | None = None
    metabolites_registered: Sequence[dict[str, str]] | None = None
    submission_log: Sequence[dict[str, str]] | None = None


@dataclass(frozen=True)
class Nomination:
    """The derived candidate pairs and the accounting of every prediction row."""

    rows: list[dict[str, str]]
    #: Every prediction row that cannot form a pair, with its reason.
    not_pairable: list[dict[str, str]]
    summary: dict[str, Any]


@dataclass(frozen=True)
class Linked:
    """A prediction row that can form a pair, with the protein and the gene it resolved to."""

    row: dict[str, Any]
    compound_id: str
    group: str
    row_number: int
    mapped: MapResult
    accession: str

    @property
    def source_file(self) -> str:
        return clean_text(self.row["source_file"])

    @property
    def key(self) -> tuple[str, str, int]:
        """Return what locates the row: compound, export file and row number."""
        return (self.compound_id, self.source_file, self.row_number)

    @property
    def gene(self) -> str:
        """Return the approved gene symbol, or '' when the row did not map or conflicted."""
        if self.mapped.gene_symbol and not self.mapped.mapping_conflict:
            return self.mapped.gene_symbol
        return ""


def pair_id(*, compound_id: str, structure_id: str, target_uniprot: str, species: str) -> str:
    """Return the content id of a pair: the prefix PAIR- and twelve hex digits.

    The digest is taken over compound_id, structure_id, target_uniprot and species, in this
    order. The same pair has the same id in every run, whatever the order of the rows, and a
    pair whose structure or protein changes is another pair.
    """
    values = (compound_id, structure_id, target_uniprot, species)
    digest = hashlib.sha256(_ID_SEPARATOR.join(values).encode("utf-8")).hexdigest()
    return "PAIR-" + digest[:12]


def is_protein_accession(value: str) -> bool:
    """True for exactly one UniProt accession, with or without an isoform suffix."""
    base, separator, isoform = value.partition("-")
    return is_uniprot_accession(base) and (not separator or _ISOFORM.fullmatch(isoform) is not None)


def normalize_accession(value: Any) -> str:
    """Return the accession of a prediction row: upper case, or '' when the cell is empty.

    Only ASCII is upper-cased. A non-ASCII character must reach the check unchanged: str.upper()
    maps some of them onto valid-looking letters, which would silently turn one identifier into
    another. Raises ValueError when the cell is not one accession.
    """
    text = clean_text(value)
    accession = text.upper() if text.isascii() else text
    if accession and not is_protein_accession(accession):
        raise ValueError(f"{text!r} is not one UniProt accession")
    return accession


def row_number_of(row: dict[str, Any]) -> int:
    """Return the row number a prediction row carries in targets.tsv."""
    try:
        return int(clean_text(row["row_number"]))
    except (KeyError, TypeError, ValueError) as exc:
        where = clean_text(row.get("source_file")) or "<no file>"
        raise InputError(
            f"{where}: prediction row without a usable row_number",
            details=[f"row_number is {row.get('row_number')!r}"],
        ) from exc


def format_probability(value: Any) -> str:
    """Return a probability the way the result tables write it: up to 10 significant digits."""
    return f"{float(value):.10g}"


def join_codes(codes: Iterable[str]) -> str:
    """Return the codes sorted, without repeats, joined by semicolons."""
    return ";".join(sorted({code for code in codes if code}))


def split_codes(value: str) -> list[str]:
    """Return the codes of a semicolon-joined cell, in its order; an empty cell is no code."""
    return [code for code in clean_text(value).split(";") if code]


def row_sort_key(row: dict[str, str]) -> tuple[str, ...]:
    """Return the order of candidate_pairs.tsv: group, compound, gene, protein."""
    return (
        row["group"].casefold(),
        row["group"],
        row["compound_id"],
        row["gene"],
        row["target_uniprot"],
    )


def index_by(
    rows: Iterable[dict[str, Any]], key: str | Callable[[dict[str, Any]], Any], name: str
) -> dict[Any, dict[str, Any]]:
    """Index rows by a column or a key function; a repeated key is refused."""
    index: dict[Any, dict[str, Any]] = {}
    for row in rows:
        value = key(row) if callable(key) else clean_text(row.get(key, ""))
        if value in index:
            raise InputError(
                f"{name} repeats {value!r}",
                details=["the nomination needs every value once; fix the table"],
            )
        index[value] = row
    return index


def edge_key(edge: dict[str, Any]) -> tuple[str, str, str]:
    """Return what locates a network edge: group, compound and gene."""
    return (clean_text(edge["group"]), clean_text(edge["compound_id"]), clean_text(edge["gene"]))


def prediction_index(
    rows: Sequence[dict[str, Any]],
) -> dict[tuple[str, str, int], dict[str, Any]]:
    """Refuse duplicate export locations before classification, including excluded rows."""
    result = {}
    for row in rows:
        compound = clean_text(row.get("compound_id"))
        source = clean_text(row.get("source_file"))
        number = row_number_of(row)
        key = (compound, source, number)
        if key in result:
            raise InputError(
                "duplicate prediction in targets.tsv",
                details=[f"{source} row {number}: duplicate prediction for compound {compound!r}"],
            )
        result[key] = row
    return result


def submission_problems(
    compound: dict[str, str],
    structure: dict[str, str] | None,
    log: dict[str, str] | None,
    species: str,
) -> list[str]:
    """Compare the stage records in memory. The CLI checks the export bytes separately."""
    if structure is None:
        return ["missing compound_structures.tsv record"] if compound.get("structure_id") else []
    problems = []
    name = clean_text(compound.get("stp_file"))
    if clean_text(structure.get("stp_file")) != name:
        problems.append(f"compound_structures.tsv stp_file disagrees with {name!r}")
    if clean_text(structure.get("submission_status")) not in CHECKED_SUBMISSIONS:
        return problems
    if not log:
        return [*problems, f"submission log has no row for verified export {name!r}"]
    if clean_text(log.get("species")) != species_label(species):
        problems.append(f"submission log of {name!r} disagrees with species {species!r}")
    if clean_text(log.get("submitted_structure")) != clean_text(structure.get("smiles")):
        problems.append(f"submission log of {name!r}: submitted_structure disagrees with smiles")
    declared = clean_text(log.get("result_sha256"))
    actual = clean_text(structure.get("export_sha256"))
    undeclared = "submission_hash_not_declared" in split_codes(structure.get("issue_codes", ""))
    if not actual or (not declared) != undeclared or (declared and declared != actual):
        problems.append(
            f"submission log of {name!r}: result_sha256 disagrees with export_sha256 "
            "or submission_hash_not_declared"
        )
    return problems


def prediction_problems(row: dict[str, Any], compound: dict[str, str]) -> list[str]:
    """Check every prediction, including the non-leading rows of one protein."""
    problems = []
    name = clean_text(compound.get("stp_file"))
    if name and clean_text(row.get("source_file")) != name:
        problems.append(f"source_file differs from registered stp_file {name!r}")
    if clean_text(row.get("submission_id")) != clean_text(compound.get("submission_id")):
        problems.append("submission_id differs from compounds_registered.tsv")
    return problems


def linked_rows(
    inputs: NominationInputs, mapper: GeneMapper
) -> tuple[list[Linked], list[dict[str, str]]]:
    """Classify every prediction row of targets.tsv the way the intersection did.

    Returns the rows that can form a pair, each with its protein accession, and the rows that
    cannot, each with the reason. The compound registry is read as in the intersection: a row of
    an unregistered compound, or a UniProt ID that is not one accession, is refused with its file
    and row.
    """
    registered = index_by(inputs.compounds, "compound_id", "compounds_registered.tsv")
    linked: list[Linked] = []
    refused: list[dict[str, str]] = []
    malformed: list[str] = []
    structures = index_by(
        inputs.compound_structures or (), "compound_id", "compound_structures.tsv"
    )
    logs = index_by(inputs.submission_log or (), "stp_file", "submission log")
    checked = set()
    for (compound_id, source_file, row_number), row in prediction_index(inputs.targets).items():
        compound = registered.get(compound_id)
        where = f"{clean_text(row.get('source_file'))} row {clean_text(row.get('row_number'))}"
        if compound is None:
            raise InputError(
                "targets.tsv has a prediction row of an unregistered compound",
                details=[f"{where}: compound {compound_id!r}"],
            )
        group = clean_text(row.get("group")) or clean_text(compound.get("group")) or "all"
        errors = prediction_problems(row, compound)
        if compound_id not in checked:
            errors.extend(
                submission_problems(
                    compound,
                    structures.get(compound_id),
                    logs.get(clean_text(compound.get("stp_file"))),
                    inputs.species,
                )
            )
            checked.add(compound_id)
        if errors:
            raise InputError(
                "inconsistent submission records",
                details=[f"{where}: {error}" for error in errors],
            )
        entry = {
            "compound_id": compound_id,
            "group": group,
            "source_file": source_file,
            "row_number": str(row_number),
        }
        mapped, reason = classify_target(row, mapper)
        if reason in ("composite_target", "multi_symbol_common_name"):
            refused.append({**entry, "reason": reason})
            continue
        try:
            accession = normalize_accession(row.get("uniprot_id", ""))
        except ValueError:
            malformed.append(f"{source_file} row {row_number}: {accession_error(row)}")
            continue
        if not accession:
            refused.append({**entry, "reason": "missing_uniprot_accession"})
            continue
        assert mapped is not None  # only a composite or multi-symbol row has no mapping
        linked.append(Linked(row, compound_id, group, row_number, mapped, accession))
    if malformed:
        raise InputError(
            "targets.tsv has prediction rows whose UniProt ID is not one accession",
            details=[
                *malformed,
                "a pair needs one protein: correct the UniProt ID before nominating pairs",
            ],
        )
    return linked, refused


def accession_error(row: dict[str, Any]) -> str:
    """Return the message that names the UniProt ID a prediction row got wrong."""
    return f"{clean_text(row.get('uniprot_id'))!r} is not one UniProt accession"


__all__ = [
    "EXCLUDED_FROM_NETWORK",
    "ISSUE_CODES",
    "NETWORK_RESULTS",
    "NOT_PAIRABLE_REASONS",
    "PAIR_COLUMNS",
    "RULE_VERSION",
    "SPECIES",
    "STATUS_VALUES",
    "Linked",
    "Nomination",
    "NominationInputs",
    "edge_key",
    "format_probability",
    "index_by",
    "is_protein_accession",
    "join_codes",
    "linked_rows",
    "normalize_accession",
    "pair_id",
    "row_number_of",
    "row_sort_key",
    "split_codes",
]
