"""Read the frozen UniProt record: its sequence, its organism and the sequences of its isoforms.

The record is the JSON of ``rest.uniprot.org/uniprotkb/<accession>.json`` as ``rnp acquire``
froze it. Positions are 1-based, as in UniProt.
"""

from __future__ import annotations

import re
from typing import Any

from ..errors import InputError

_LETTERS = re.compile(r"[A-Z]+")
_ALTERNATIVE_PRODUCTS = "ALTERNATIVE PRODUCTS"
_ALTERNATIVE_SEQUENCE = "Alternative sequence"


def _sequence(entry: dict[str, Any], accession: str) -> str:
    sequence = entry.get("sequence")
    value = sequence.get("value") if isinstance(sequence, dict) else None
    if not isinstance(value, str) or _LETTERS.fullmatch(value) is None:
        raise InputError(
            f"UniProt record {accession}: the sequence is missing or is not one-letter text"
        )
    if sequence.get("length") != len(value):
        raise InputError(
            f"UniProt record {accession}: sequence.length says {sequence.get('length')}, "
            f"the sequence has {len(value)} residues"
        )
    return value


def uniprot_facts(entry: dict[str, Any], accession: str) -> dict[str, Any]:
    """Sequence, organism, taxon and review status of a frozen UniProt record."""
    organism = entry.get("organism")
    name = organism.get("scientificName") if isinstance(organism, dict) else None
    if not isinstance(name, str) or not name.strip():
        raise InputError(f"UniProt record {accession}: the organism has no scientific name")
    taxon = organism.get("taxonId")
    if taxon is not None and (type(taxon) is not int or taxon < 1):
        raise InputError(f"UniProt record {accession}: invalid organism.taxonId {taxon!r}")
    kind = entry.get("entryType")
    return {
        "sequence": _sequence(entry, accession),
        "organism": name.strip(),
        "ncbi_taxonomy_id": taxon,
        "reviewed": isinstance(kind, str) and kind.startswith("UniProtKB reviewed"),
    }


def _position(location: Any, edge: str) -> int | None:
    value = location.get(edge) if isinstance(location, dict) else None
    if not isinstance(value, dict) or value.get("modifier", "EXACT") != "EXACT":
        return None
    number = value.get("value")
    if isinstance(number, bool) or not isinstance(number, int):
        return None
    return number


def functional_changes(entry, substitutions, shifted_isoform):
    """Only exact canonical feature coordinates can be compared directly."""
    changed = {s["uniprot_position"] for s in substitutions}
    hits = set()
    uncertain = False
    if changed:
        for feature in entry.get("features") or []:
            if not isinstance(feature, dict) or feature.get("type") not in {
                "Active site",
                "Binding site",
                "Site",
            }:
                continue
            location = feature.get("location")
            start, end = _position(location, "start"), _position(location, "end")
            if shifted_isoform or start is None or end is None or end < start:
                uncertain = True
            else:
                hits.update(n for n in changed if start <= n <= end)
    return sorted(hits), uncertain


def isoform_sequence(
    entry: dict[str, Any], accession: str, number: str, canonical: str
) -> tuple[str, tuple[tuple[int, int], ...]] | None:
    """The sequence of isoform ``accession-number`` and the canonical ranges it edits.

    UniProt describes an isoform by the ``Alternative sequence`` features that apply to it; the
    sequence is the canonical one with those ranges replaced. None comes back when the record
    does not describe the isoform, or not in a form that can be applied without a choice.
    """
    wanted = f"{accession}-{number}"
    matches = []
    comments = entry.get("comments")
    for comment in comments if isinstance(comments, list) else []:
        if not isinstance(comment, dict) or comment.get("commentType") != _ALTERNATIVE_PRODUCTS:
            continue
        isoforms = comment.get("isoforms")
        for isoform in isoforms if isinstance(isoforms, list) else []:
            ids = isoform.get("isoformIds") if isinstance(isoform, dict) else None
            if isinstance(ids, list) and wanted in ids:
                matches.append(isoform)
    if len(matches) != 1:
        return None
    status = matches[0].get("isoformSequenceStatus")
    feature_ids = matches[0].get("sequenceIds", [])
    if status == "Displayed" and feature_ids == []:
        return canonical, ()
    if status not in (None, "Described") or not isinstance(feature_ids, list) or not feature_ids:
        return None
    if not all(isinstance(item, str) and item.strip() for item in feature_ids):
        return None
    features = entry.get("features")
    by_id = {}
    for feature in features if isinstance(features, list) else []:
        if not isinstance(feature, dict) or feature.get("type") != _ALTERNATIVE_SEQUENCE:
            continue
        key = feature.get("featureId")
        if key in feature_ids:
            if key in by_id:
                return None
            by_id[key] = feature
    edits: list[tuple[int, int, str]] = []
    for feature_id in feature_ids:
        feature = by_id.get(feature_id)
        if feature is None:
            return None
        location = feature.get("location")
        start, end = _position(location, "start"), _position(location, "end")
        if start is None or end is None or not 1 <= start <= end <= len(canonical):
            return None
        edit = feature.get("alternativeSequence")
        if not isinstance(edit, dict) or edit.get("originalSequence") != canonical[start - 1 : end]:
            return None
        alternatives = edit.get("alternativeSequences", [])
        if not isinstance(alternatives, list) or len(alternatives) > 1:
            return None
        text = alternatives[0] if alternatives else ""
        if not isinstance(text, str) or (text and _LETTERS.fullmatch(text) is None):
            return None
        edits.append((start, end, text))
    edits.sort()
    consecutive = zip(edits, edits[1:], strict=False)
    if any(next_start <= end for (_, end, _), (next_start, _, _) in consecutive):
        return None
    sequence = canonical
    for start, end, text in reversed(edits):
        sequence = sequence[: start - 1] + text + sequence[end:]
    return sequence, tuple((start, end) for start, end, _ in edits)
