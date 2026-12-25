"""Separate typed sequence annotations from coordinate-derived substitutions."""

from .model import ONE_LETTER

_KINDS = {
    "ENGINEERED MUTATION": "engineered_mutation",
    "CONFLICT": "sequence_conflict",
    "SEQUENCE CONFLICT": "sequence_conflict",
    "VARIANT": "variant",
    "NATURAL VARIANT": "variant",
    "CLONING ARTIFACT": "cloning_artifact",
    "EXPRESSION TAG": "cloning_artifact",
    "INSERTION": "insertion",
    "DELETION": "deletion",
    "ENGINEERED DELETION": "deletion",
}


def _number(value):
    return int(value) if value.isdecimal() and int(value) > 0 else None


def classify(block, align_ids):
    """Keep source wording, deduplicating identical annotations within this chain."""
    unique = {}
    for row in block.rows("struct_ref_seq_dif"):
        if row["align_id"].strip() not in align_ids:
            continue
        details = row.get("details", "").strip()
        item = dict(
            kind=_KINDS.get(" ".join(details.upper().split()), "unclassified"),
            details=details,
            entity_seq_id=_number(row.get("seq_num", "").strip()),
            uniprot_position=_number(row.get("pdbx_seq_db_seq_num", "").strip()),
            mon_id=row.get("mon_id", "").strip().upper(),
            db_mon_id=row.get("db_mon_id", "").strip().upper(),
        )
        unique[tuple(item.values())] = item
    return list(unique.values())


def compare(differences, substitutions, rcsb_count, incomplete):
    """Compare annotations by position and residue identity before accepting any count."""
    actual = {
        (s["entity_seq_id"], s["uniprot_position"], s["pdb_residue"], s["uniprot_residue"])
        for s in substitutions
    }
    explained = set()
    engineered = set()
    conflicts = []
    problems = []
    for d in differences:
        kind = d["kind"]
        if kind not in {"engineered_mutation", "variant", "sequence_conflict"}:
            continue
        key = (
            d["entity_seq_id"],
            d["uniprot_position"],
            d["mon_id"],
            ONE_LETTER.get(d["db_mon_id"]),
        )
        if kind == "engineered_mutation":
            engineered.add(key)
        if kind == "sequence_conflict":
            conflicts.append(
                f"sequence conflict at entity {key[0]}, UniProt {key[1]}: review required"
            )
        if key not in actual or key in explained:
            problems.append(f"unverified {kind} at entity {key[0]}, UniProt {key[1]}")
        else:
            explained.add(key)
    if incomplete:
        return "undeclared", conflicts + problems + [
            "mutation count not comparable: disputed alignment"
        ]
    if rcsb_count is not None and rcsb_count != len(engineered):
        problems.append(
            f"mutation count: mmcif labels {len(engineered)} engineered, rcsb reports {rcsb_count}"
        )
    if actual != explained:
        problems.append("unexplained sequence substitution")
    if problems:
        return "differs", conflicts + problems
    if rcsb_count is None and not differences:
        return "undeclared", conflicts
    return "consistent", conflicts
