"""Offline synthetic receptor integration and exact replay (M3.4.7)."""

from __future__ import annotations

import copy
import hashlib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from ..errors import InputError
from ._receptor_links import (
    ASSEMBLY,
    COMPONENT,
    MAPPING,
    PREPARATION,
    REPORT,
    RESIDUE,
    STAGES,
    SUMMARY,
    digest,
    reasons_for,
)
from .assembly import enumerate_assembly
from .components import (
    _candidate_tree,
    _capped_differences,
    _record_differences,
    decide_components,
    replay_component_decisions,
)
from .links import check_links
from .protocol import validate_protocol
from .receptor_crosscheck import cross_check_receptor_outputs
from .receptor_mapping import build_receptor_mapping
from .receptor_outputs import _check_toolchain, prepare_receptor
from .residues import decide_residues, replay_residue_decisions


@dataclass(frozen=True)
class ReceptorIntegration:
    """One summary with stage evidence and, only on success, exact output bytes."""

    record: dict
    stages: dict[str, dict]
    problems: tuple[str, ...]
    pdb: bytes | None
    pdbqt: bytes | None

    @property
    def status(self) -> str:
        return self.record["status"]

    @property
    def reason_codes(self) -> tuple[str, ...]:
        return tuple(self.record["reason_codes"])

    def link_records(self) -> dict[str, list[dict]]:
        """Return an independent record set suitable for check_links."""
        return {k: [copy.deepcopy(v)] for k, v in {**self.stages, SUMMARY: self.record}.items()}


def _rule_hashes(rules):
    if not isinstance(rules, Mapping):
        raise InputError("rule_bytes must map (rule_id, rule_version) to bytes")
    rows = []
    for key, raw in rules.items():
        if (
            type(key) is not tuple
            or len(key) != 2
            or not all(isinstance(part, str) and part.strip() for part in key)
            or type(raw) is not bytes
        ):
            raise InputError("rule_bytes must map (rule_id, rule_version) to exact bytes")
        rows.append(
            dict(
                rule_id=key[0], rule_version=key[1], content_sha256=hashlib.sha256(raw).hexdigest()
            )
        )
    return sorted(rows, key=lambda row: (row["rule_id"], row["rule_version"]))


def integrate_receptor_preparation(
    directory,
    *,
    pdb_id: str,
    accession: str,
    assembly_id: str,
    receptor_id: str,
    protocol: Mapping[str, Any],
    rule_bytes: Mapping[tuple[str, str], bytes],
    component_classes: Mapping[str, str],
    control_comp_id: str,
    control_label_asym_id: str,
    template_bytes: bytes,
    declared_chains: Sequence[Mapping[str, str]] | None = None,
    component_candidate: Any = None,
    residue_candidate: Any = None,
) -> ReceptorIntegration:
    """Rebuild every stage from a synthetic acquisition. Optional candidates must replay."""
    identity = validate_protocol(protocol)
    if protocol["confirmation_source"]["source_type"] != "synthetic_fixture":
        raise InputError("confirmation_source.source_type: expected synthetic_fixture")
    policy = protocol["preparation"]["receptor"]
    if not policy["receptor_template_rule"] or type(template_bytes) is not bytes:
        raise InputError("template_bytes and a bound receptor_template_rule are required")
    rules = _rule_hashes(rule_bytes)
    template_hash = hashlib.sha256(template_bytes).hexdigest()
    _check_toolchain(protocol)
    args = dict(
        pdb_id=pdb_id,
        accession=accession,
        assembly_id=assembly_id,
        protocol=protocol,
        declared_chains=declared_chains,
    )
    assembly = enumerate_assembly(directory, **args)
    args.update(
        receptor_id=receptor_id,
        rule_bytes=rule_bytes,
        component_classes=component_classes,
        control_comp_id=control_comp_id,
        control_label_asym_id=control_label_asym_id,
    )
    if component_candidate is None:
        component = decide_components(directory, **args)
    else:
        component = replay_component_decisions(directory, candidate=component_candidate, **args)
    args.update(component_candidate=component.record)
    if residue_candidate is None:
        residue = decide_residues(directory, **args)
    else:
        residue = replay_residue_decisions(directory, candidate=residue_candidate, **args)
    args.update(residue_candidate=residue.record, template_bytes=template_bytes)
    prep = prepare_receptor(directory, **args)
    preparation = copy.deepcopy(prep.record)
    stages = {
        ASSEMBLY: assembly.record,
        COMPONENT: component.record,
        RESIDUE: residue.record,
        PREPARATION: preparation,
    }
    problems = [problem for obj in (assembly, component, residue, prep) for problem in obj.problems]
    if prep.status == "prepared":
        args.update(pdb_bytes=prep.pdb, pdbqt_bytes=prep.pdbqt)
        mapping = build_receptor_mapping(directory, **args)
        report = cross_check_receptor_outputs(directory, mapping=mapping.record, **args)
        stages[MAPPING] = mapping.record
        stages[REPORT] = report.record
        problems.extend(mapping.problems)
        problems.extend(report.problems)

    codes = reasons_for(stages, policy, rules, template_hash)
    if codes and prep.status == "prepared":
        # Preserve diagnostic hashes while preventing any task from using this receptor.
        preparation.update(status="blocked", reason_codes=["preparation_failed"])
        codes = reasons_for(stages, policy, rules, template_hash)
    record = dict(
        schema_version="1.0",
        receptor_id=receptor_id,
        assembly_id=assembly_id,
        protocol_id=identity,
        status=preparation["status"],
        reason_codes=codes,
        record_sha256={k: digest(stages[k]) if k in stages else None for k in STAGES},
        rule_hashes=rules,
        template_sha256=template_hash,
        declared_chains_sha256=digest(_candidate_tree(list(declared_chains or ()))),
        outputs=dict.fromkeys(preparation["outputs"])
        if codes
        else copy.deepcopy(preparation["outputs"]),
    )
    result = ReceptorIntegration(
        record,
        stages,
        tuple(sorted(set(problems or codes))),
        None if codes else prep.pdb,
        None if codes else prep.pdbqt,
    )
    check_links(protocol, result.link_records())
    return result


def replay_receptor_integration(
    directory, *, candidate: ReceptorIntegration, **inputs: Any
) -> ReceptorIntegration:
    """Reject any difference from a fresh integration, including blocked diagnostics."""
    if type(candidate) is not ReceptorIntegration:
        raise InputError("candidate must be a ReceptorIntegration with original output bytes")
    try:
        check_links(inputs["protocol"], candidate.link_records())
    except (AttributeError, RecursionError, ValueError, TypeError, KeyError) as error:
        raise InputError("invalid receptor integration candidate") from error
    expected = integrate_receptor_preparation(directory, **inputs)
    differences = []
    for field in ("pdb", "pdbqt", "problems"):
        actual, wanted = getattr(candidate, field), getattr(expected, field)
        if type(actual) is not type(wanted) or actual != wanted:
            differences.append(f"candidate.{field}: differs from replay")
    for field in ("record", "stages"):
        actual, wanted = getattr(candidate, field), getattr(expected, field)
        try:
            differences.extend(_record_differences(wanted, actual, f"candidate.{field}"))
        except (RecursionError, ValueError, TypeError) as error:
            raise InputError(f"candidate.{field}: invalid JSON tree") from error
    if differences:
        raise InputError(
            "receptor integration differs from replay",
            details=_capped_differences(differences, "candidate"),
        )
    return expected
