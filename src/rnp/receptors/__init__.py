"""Receptor assessment for reviewed candidate pairs (v0.4.0 M2; docs/docking.md, section 3).

The library behind ``rnp receptors check``. It reads only what ``rnp acquire`` froze:
after checking every frozen file against ``acquisition_record.json`` it describes one PDB chain
residue by residue, aligns it to the UniProt sequence of the pair's target and compares what it
derived with what the files declare. It reports and never admits a receptor; the G10 decision
is recorded separately. The analysis stage handles file outputs.
"""

from __future__ import annotations

from .assess import assess, summarize
from .frozen import FrozenFiles, open_acquisition
from .mapping import align
from .model import (
    CHECK_CODES,
    CHECK_NAMES,
    CHECK_VALUES,
    DECLARATION_SOURCES,
    IDENTITY_CODES,
    ISSUE_CODES,
    RELATIONS,
    RESIDUE_MAP_COLUMNS,
    RESIDUE_MAP_NAME,
    RULE_VERSION,
    SITE_CODES,
    STATUSES,
    Assessment,
    ReceptorRequest,
    SiteResidue,
    normalize_request,
    receptor_id,
    sequence_sha256,
)

__all__ = [
    "CHECK_CODES",
    "CHECK_NAMES",
    "CHECK_VALUES",
    "DECLARATION_SOURCES",
    "IDENTITY_CODES",
    "ISSUE_CODES",
    "RELATIONS",
    "RESIDUE_MAP_COLUMNS",
    "RESIDUE_MAP_NAME",
    "RULE_VERSION",
    "SITE_CODES",
    "STATUSES",
    "Assessment",
    "FrozenFiles",
    "ReceptorRequest",
    "SiteResidue",
    "align",
    "assess",
    "normalize_request",
    "open_acquisition",
    "receptor_id",
    "sequence_sha256",
    "summarize",
]
