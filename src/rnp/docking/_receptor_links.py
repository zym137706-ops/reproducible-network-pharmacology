"""Pure structural checks for complete synthetic receptor evidence sets."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from typing import Any

from ..errors import InputError

ASSEMBLY = "dock_assembly_enumeration"
COMPONENT = "dock_component_decisions"
RESIDUE = "dock_residue_decisions"
PREPARATION = "dock_receptor_preparation"
MAPPING = "dock_receptor_atom_mapping"
REPORT = "dock_receptor_cross_check"
SUMMARY = "dock_receptor_integration"
STAGES = (ASSEMBLY, COMPONENT, RESIDUE, PREPARATION, MAPPING, REPORT)
RECEPTOR_EVIDENCE_SCHEMAS = (ASSEMBLY, COMPONENT, RESIDUE, MAPPING, REPORT, SUMMARY)


def digest(value: Any) -> str:
    try:
        text = json.dumps(
            value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False
        )
        return hashlib.sha256(text.encode()).hexdigest()
    except (TypeError, ValueError, RecursionError) as exc:
        raise InputError("receptor evidence must be canonical UTF-8 JSON") from exc


def binding_reasons(policy, rules, template_hash):
    refs = [
        *policy["component_rules"].values(),
        *(
            ref
            for name, ref in policy.items()
            if name.endswith("_rule") and name != "receptor_template_rule"
        ),
    ]
    reasons = set()
    if any(ref and ref not in rules for ref in refs):
        reasons.add("rule_bytes_mismatch")
    template = policy["receptor_template_rule"]
    if not template or template_hash != template["content_sha256"]:
        reasons.add("template_bytes_mismatch")
    return reasons


def reasons_for(stages, policy, rules, template_hash):
    codes = binding_reasons(policy, rules, template_hash)
    for stage in stages.values():
        codes.update(stage["reason_codes"])
    return sorted(codes)


def _inventory_problems(assembly, component):
    """Reconcile chain inventories and component identities at assembly granularity."""
    decisions = [row for rows in component["component_decisions"].values() for row in rows]
    if assembly["status"] == "blocked":
        return ["blocked assembly has component decisions"] if decisions else []
    issues = []
    proteins = assembly["protein_chains"]
    others = assembly["other_instances"]
    inventory = sorted((row["label_asym_id"], row["entity_id"]) for row in proteins + others)
    instances = [(row["label_asym_id"], row["entity_id"]) for row in assembly["assembly_instances"]]
    if inventory != instances or len({label for label, _ in instances}) != len(instances):
        issues.append("assembly_instances disagree with chain inventories")
    for key in ("protein_chains", "other_instances", "retained_protein_chains"):
        rows = assembly[key]
        if rows != sorted(rows, key=lambda row: row["label_asym_id"]):
            issues.append(f"assembly.{key}: not in label order")
    retained = assembly["retained_protein_chains"]
    if assembly["protein_chain_policy"] == "all_assembly_protein_chains":
        if retained != proteins:
            issues.append("assembly.retained_protein_chains: expected every protein chain")
    elif any(row not in proteins for row in retained):
        issues.append("assembly.retained_protein_chains: unknown protein chain")
    observed = {(row["label_asym_id"], row["comp_id"]) for row in decisions}
    expected = {(row["label_asym_id"], comp) for row in others for comp in row["comp_ids"]}
    if observed != expected or any(
        row["comp_ids"] != sorted(set(row["comp_ids"])) for row in others
    ):
        issues.append("assembly.other_instances: inconsistent component inventory")
    if any(op not in ("1", ".") for op in assembly["oper_expressions"]):
        issues.append("assembly.oper_expressions: expansion required")
    return issues


def _mapped_identity_problems(assembly, residue, mapping):
    """Bind output identities to the enumerated entities and explicit template choices."""
    issues = []
    entities = {row["label_asym_id"]: row["entity_id"] for row in assembly["assembly_instances"]}
    for i, row in enumerate(mapping["chain_map"]):
        if entities.get(row["label_asym_id"]) != row["entity_id"]:
            issues.append(f"chain_map[{i}].entity_id: disagrees with assembly")

    def key(row):
        return row["label_asym_id"], row["auth_seq_num"], row["ins_code"]

    choices = {}
    for field in ("nonstandard_residue_decisions", "protonation_assignments", "cofactor_templates"):
        for row in residue[field]:
            if row.get("template"):
                choices.setdefault(key(row), set()).add(row["template"])
    assigned = {}
    for i, row in enumerate(mapping["mappings"]):
        unit = key(row)
        identity = row["template_id"], row["meeko_key"]
        if assigned.setdefault(unit, identity) != identity or (
            unit in choices and row["template_id"] not in choices[unit]
        ):
            issues.append(f"mappings[{i}].template_id: inconsistent residue template")
    if choices.keys() - assigned.keys():
        issues.append("mappings: missing explicitly templated residue")
    return issues


def _compare(stages, summary, protocol):
    from ._component_decisions import component_decision_problems
    from ._residue_decisions import residue_decision_problems
    from .receptor_outputs import _base_record, _upstream_failure_codes

    a, c, r, p = (stages[k] for k in STAGES[:4])
    policy = protocol["preparation"]["receptor"]
    issues = component_decision_problems(c) + residue_decision_problems(r)

    def same(field, actual, expected):
        if actual != expected:
            issues.append(f"{field}: inconsistent receptor evidence")

    rules = summary["rule_hashes"]
    keys = [(row["rule_id"], row["rule_version"]) for row in rules]
    same("rule_hashes", keys, sorted(set(keys)))
    codes = reasons_for(stages, policy, rules, summary["template_sha256"])
    same("reason_codes", summary["reason_codes"], codes)
    same("status", summary["status"], "blocked" if codes else "prepared")
    same("status", p["status"], summary["status"])
    same("outputs", summary["outputs"], p["outputs"] if not codes else dict.fromkeys(p["outputs"]))
    for kind in STAGES:
        actual = digest(stages[kind]) if kind in stages else None
        same(f"record_sha256.{kind}", summary["record_sha256"][kind], actual)
    same("assembly.assembly_id", a["assembly_id"], p["assembly_id"])
    same("assembly.protein_chain_policy", a["protein_chain_policy"], policy["protein_chain_policy"])
    same("assembly.source", {k: a[k] for k in p["source"]}, p["source"])
    same(
        "assembly.retained_protein_chains",
        a["retained_protein_chains"],
        p["retained_protein_chains"],
    )
    issues.extend(_inventory_problems(a, c))
    same("component.pdb_id", c["pdb_id"], a["pdb_id"])
    same("residue.pdb_id", r["pdb_id"], a["pdb_id"])
    for key in ("source", "retained_protein_chains", "component_decisions"):
        same(f"component.{key}", c[key], r[key])
    for field, ref in r["rule_references"].items():
        same(f"residue.rule_references.{field}", ref, policy[field + "_rule"])
    for category, rows in c["component_decisions"].items():
        for row in rows:
            same(f"{category}.policy", row["policy"], policy[category + "_policy"])
            same(f"{category}.rule", row["rule"], policy["component_rules"].get(category))
    for key, value in _base_record(r, p["protocol_id"]).items():
        if key not in ("status", "outputs", "reason_codes"):
            same(f"preparation.{key}", p[key], value)
    same("assembly_blocked", "assembly_blocked" in c["reason_codes"], a["status"] == "blocked")
    if c["status"] == "blocked":
        same("residue.status", r["status"], "blocked")
    if r["status"] == "blocked":
        same("preparation.status", p["status"], "blocked")
    if MAPPING not in stages:
        same("preparation.status", p["status"], "blocked")
        same("preparation.outputs", p["outputs"], dict.fromkeys(p["outputs"]))
        expected = (
            sorted(_upstream_failure_codes(p, r))
            if r["status"] == "blocked"
            else ["preparation_failed"]
        )
        same("preparation.reason_codes", p["reason_codes"], expected)
        return issues

    from ._receptor_mapping_links import mapping_problems
    from ._receptor_report_links import report_problems
    from .receptor_outputs import _OUTPUT_PDB_PATH, _OUTPUT_PDBQT_PATH

    m, report = stages[MAPPING], stages[REPORT]
    same("residue.status", r["status"], "decided")
    same("report.mapping_sha256", report["mapping_sha256"], m["mapping_sha256"])
    tol = protocol["tolerances"]
    for label, row in (("mapping", m), ("report", report)):
        same(f"{label}.source", row["source"], p["source"])
        same(
            f"{label}.receptor_template_rule",
            row["receptor_template_rule"],
            policy["receptor_template_rule"],
        )
        same(
            f"{label}.tolerances",
            row["tolerances"],
            {
                "source_coordinate_angstrom": tol["prepared_coordinate_angstrom"],
                "output_coordinate_angstrom": tol["receptor_output_coordinate_angstrom"],
            },
        )
    for side in ("source", "output"):
        key = f"declared_{side}_tolerance_angstrom"
        same(
            f"coordinates.{key}",
            report["coordinates"][key],
            m["tolerances"][f"{side}_coordinate_angstrom"],
        )
    template = report["checks"]["template_identity"]
    if m["status"] == "mapped" and template["verdict"] == "passed":
        residues = {
            (row["label_asym_id"], row["auth_seq_num"], row["ins_code"]) for row in m["mappings"]
        }
        same(
            "template_identity.compared_residues",
            template["evidence"]["compared_residues"],
            len(residues),
        )
    same("report.outputs", report["outputs"], p["outputs"])
    for name, path in (("receptor_pdb", _OUTPUT_PDB_PATH), ("receptor_pdbqt", _OUTPUT_PDBQT_PATH)):
        same(f"outputs.{name}.path", (p["outputs"][name] or {}).get("path"), path)
    if m["status"] == "mapped":
        same("mapping.outputs", m["outputs"], p["outputs"])
        issues.extend(_mapped_identity_problems(a, r, m))
    elif report["status"] == "passed":
        issues.append("blocked mapping cannot have a passed report")
    if codes:
        same("preparation.reason_codes", p["reason_codes"], ["preparation_failed"])
        if not (
            m["reason_codes"]
            or report["reason_codes"]
            or binding_reasons(policy, rules, summary["template_sha256"])
        ):
            issues.append("blocked preparation lacks a blocking evidence record")
    issues.extend(mapping_problems(m, p))
    issues.extend(report_problems(report, m))
    return issues


def receptor_evidence_problems(protocol: Mapping[str, Any], checked: dict) -> list[str]:
    """Link by receptor key. An assembly snapshot can serve multiple receptors."""
    if not any(checked[k] for k in RECEPTOR_EVIDENCE_SCHEMAS):
        return []
    if protocol["confirmation_source"]["source_type"] != "synthetic_fixture":
        return ["receptor integration requires synthetic_fixture"]
    issues = []
    assemblies = {}
    for a in checked[ASSEMBLY]:
        key = digest(a)
        if key in assemblies:
            issues.append("duplicate dock_assembly_enumeration")
        assemblies[key] = a
    used = set()
    groups = {}
    for kind in (*STAGES[1:], SUMMARY):
        for record in checked[kind]:
            key = record["receptor_id"], record["assembly_id"]
            group = groups.setdefault(key, {})
            if kind in group:
                issues.append(f"duplicate {kind} for {key!r}")
            group[kind] = record
    for key, group in groups.items():
        if set(group) == {PREPARATION}:
            continue
        summary = group.pop(SUMMARY, None)
        label = f"receptor_integration[{key[0]}/{key[1]}]"
        if not summary:
            issues.append(f"{label}: missing {SUMMARY}")
            continue
        ref = summary["record_sha256"][ASSEMBLY]
        if ref in assemblies:
            group[ASSEMBLY] = assemblies[ref]
            used.add(ref)
        missing = set(STAGES[:4]) - group.keys()
        if MAPPING in group or REPORT in group or summary["status"] == "prepared":
            missing |= {MAPPING, REPORT} - group.keys()
        if missing:
            issues.append(f"{label}: missing records {sorted(missing)}")
            continue
        issues.extend(f"{label}: {msg}" for msg in _compare(group, summary, protocol))
    if assemblies.keys() - used:
        issues.append("unlinked dock_assembly_enumeration")
    return issues
