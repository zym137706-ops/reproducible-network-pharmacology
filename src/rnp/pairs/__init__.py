"""Candidate compound–protein pairs (v0.4.0, milestone M1): nomination, identity, traceability.

The library derives ``candidate_pairs.tsv`` from the audited tables of the stages before it
(:func:`nominate`), traces every pair back through its own columns (:func:`trace_pair`) and
checks a table against those tables (:func:`check_nomination`). It opens no file and writes
nothing. The offline stage in ``rnp.analysis.pairs`` wraps it for ``rnp pairs nominate``.
The review stage in ``rnp.analysis.pair_review`` records explicit decisions using
``rnp.pairs.review``. The contract is docs/docking.md, sections 2.1–2.3.
"""

from .model import (
    EXCLUDED_FROM_NETWORK,
    ISSUE_CODES,
    NETWORK_RESULTS,
    NOT_PAIRABLE_REASONS,
    PAIR_COLUMNS,
    RULE_VERSION,
    SPECIES,
    STATUS_VALUES,
    Linked,
    Nomination,
    NominationInputs,
    edge_key,
    format_probability,
    index_by,
    is_protein_accession,
    join_codes,
    linked_rows,
    normalize_accession,
    pair_id,
    row_number_of,
    row_sort_key,
    split_codes,
)
from .nomination import RowKey, check_nomination, nominate, summarize
from .trace import trace_pair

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
    "RowKey",
    "check_nomination",
    "edge_key",
    "format_probability",
    "index_by",
    "is_protein_accession",
    "join_codes",
    "linked_rows",
    "nominate",
    "normalize_accession",
    "pair_id",
    "row_number_of",
    "row_sort_key",
    "split_codes",
    "summarize",
    "trace_pair",
]
