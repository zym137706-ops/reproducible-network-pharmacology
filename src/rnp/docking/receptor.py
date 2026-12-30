"""Synthetic M3.4.1 contract checks. No structure parsing or preparation."""

from __future__ import annotations

from collections.abc import Mapping
from hashlib import sha256
from typing import Any

from ..errors import InputError
from .links import check_links


def validate_receptor_contract(
    protocol: Any,
    record: Any,
    *,
    rule_bytes: Mapping[tuple[str, str], bytes],
) -> str:
    """Check one synthetic record and the exact offline receptor rule bundle.

    Return the linked protocol ID even for a consistently blocked record. This
    checks rule identity, not the meaning of the bytes or assembly completeness.
    It grants no G11 authorization.
    """
    check_links(protocol, {"dock_receptor_preparation": [record]})
    problems: list[str] = []
    if protocol["confirmation_source"]["source_type"] != "synthetic_fixture":
        problems.append("confirmation_source.source_type: expected synthetic_fixture")
    policy = protocol["preparation"]["receptor"]
    required = {
        "protein_chain_policy": "all_assembly_protein_chains",
        "alternate_location_policy": "explicit_per_residue",
        "missing_atom_policy": "block",
        **{f"{kind}_policy": "explicit_per_component" for kind in policy["component_rules"]},
    }
    for field, expected in required.items():
        if policy[field] != expected:
            problems.append(f"preparation.receptor.{field}: expected {expected}")

    outputs = record["outputs"]
    if record["status"] == "prepared" and (
        outputs["receptor_pdbqt"]["sha256"] == outputs["receptor_pdb"]["sha256"]
    ):
        problems.append("outputs: prepared PDB and PDBQT must not identify identical bytes")

    if not isinstance(rule_bytes, Mapping):
        raise InputError("rule_bytes must map (rule_id, rule_version) to bytes")
    refs = {
        **{f"component_rules.{k}": v for k, v in policy["component_rules"].items()},
        **{k: v for k, v in policy.items() if k.endswith("_rule")},
    }
    keys = set()
    for field, ref in refs.items():
        if ref is None:
            continue
        key = (ref["rule_id"], ref["rule_version"])
        keys.add(key)
        payload = rule_bytes.get(key)
        if not isinstance(payload, bytes) or not payload.strip():
            problems.append(f"{field}: missing or empty rule_bytes for {key!r}")
        elif sha256(payload).hexdigest() != ref["content_sha256"]:
            problems.append(f"{field}.content_sha256: rule_bytes mismatch for {key!r}")
    for key in set(rule_bytes) - keys:
        problems.append(f"rule_bytes: unexpected reference {key!r}")
    if problems:
        raise InputError("invalid synthetic receptor contract", details=sorted(problems))
    return record["protocol_id"]
