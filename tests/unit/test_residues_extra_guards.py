"""Main-agent adversarial guards for M3.4.4 residue decisions and replay."""

from __future__ import annotations

import copy
from pathlib import Path

import dock_residue_support as fx
import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema
from rnp.docking import (
    decide_components,
    decide_residues,
    replay_residue_decisions,
    residue_decision_problems,
)
from rnp.errors import InputError

VALIDATOR = Draft202012Validator(load_schema("dock_residue_decisions"))


def _rewrite_structure(directory: Path, text: str) -> None:
    fx.sync_structure_bytes(directory, (text + "\n").encode("utf-8"))


def _cof_with_split_altlocs(directory: Path) -> None:
    """Put C1 only in conformer A and O1 only in conformer B of kept cofactor COF."""
    lines = []
    for line in fx.mmcif_text().splitlines():
        parts = line.split()
        if len(parts) > 8 and parts[5] == "COF" and parts[6] == "K":
            parts[4] = "A" if parts[2] == "C1" else "B"
            line = " ".join(parts)
        lines.append(line)
    _rewrite_structure(directory, "\n".join(lines))


def _add_hydrogen_altloc_on_tyr(text: str) -> str:
    """Give TYR (chain A, label_seq_id 2) hydrogen-only altloc labels A and B."""
    out = []
    inserted = False
    for line in text.splitlines():
        out.append(line)
        parts = line.split()
        if (
            not inserted
            and len(parts) > 8
            and parts[5] == "TYR"
            and parts[6] == "A"
            and parts[8] == "2"
        ):
            for atom_id, alt in (("9001", "A"), ("9002", "B")):
                clone = list(parts)
                clone[1] = atom_id
                clone[2] = "HD1"
                clone[3] = "H"
                clone[4] = alt
                out.append(" ".join(clone))
            inserted = True
    assert inserted
    return "\n".join(out)


def test_cofactor_template_cannot_mix_atoms_across_unresolved_conformers(tmp_path):
    """Regression: C1 in A plus O1 in B must never be summed into a complete template."""
    directory = fx.frozen_directory(tmp_path)
    _cof_with_split_altlocs(directory)
    kw = fx.default_inputs(directory)
    # Upstream M3.4.3 keys occurrences by residue locator, so its decision is unchanged.
    upstream = decide_components(directory, **{k: kw[k] for k in (
        "pdb_id", "accession", "assembly_id", "receptor_id", "protocol",
        "rule_bytes", "component_classes", "control_comp_id", "control_label_asym_id",
    )})
    assert upstream.status == "decided"

    result = decide_residues(directory, **kw)
    assert result.status == "blocked"
    assert result.record["status"] == "blocked"
    assert result.record["reason_codes"] == ["cofactor_template_unavailable"]
    cof = result.record["cofactor_templates"]
    assert len(cof) == 1
    assert cof[0]["decision"] == "blocked"
    assert cof[0]["template"] is None
    assert any("unresolved altloc labels" in detail for detail in result.problems)
    assert list(VALIDATOR.iter_errors(result.record)) == []
    assert replay_residue_decisions(directory, **kw, candidate=result) == result


def test_hydrogen_only_altloc_labels_are_decided_and_replayed(tmp_path):
    """Regression: altloc labels carried only on H rows must not silently pass."""
    directory = fx.frozen_directory(tmp_path)
    _rewrite_structure(
        directory, _add_hydrogen_altloc_on_tyr(fx.mmcif_text())
    )
    kw = fx.default_inputs(directory)
    unresolved = decide_residues(directory, **kw)
    assert unresolved.status == "blocked"
    assert unresolved.record["reason_codes"] == ["unresolved_alternate_conformer"]
    alt_rows = unresolved.record["alternate_conformer_decisions"]
    tyr_rows = [row for row in alt_rows if row["residue"] == "TYR"]
    assert len(tyr_rows) == 1
    assert tyr_rows[0]["label_asym_id"] == "A"
    assert tyr_rows[0]["entity_seq_id"] == 2
    assert tyr_rows[0]["altloc_ids"] == ["A", "B"]
    assert tyr_rows[0]["selection"] == "unresolved"
    assert tyr_rows[0]["selected_altloc"] is None
    assert replay_residue_decisions(directory, **kw, candidate=unresolved) == unresolved

    # Once an explicit rule selects A for that residue, the record becomes decided.
    docs = fx.residue_rule_documents()
    alt_doc = copy.deepcopy(docs["alternate_location"])
    alt_doc["instance_rules"].append(
        {
            "label_asym_id": "A",
            "entity_seq_id": 2,
            "comp_id": "TYR",
            "selected_altloc": "A",
        }
    )
    alt_doc["instance_rules"].sort(
        key=lambda entry: (entry["label_asym_id"], entry["entity_seq_id"])
    )
    protocol, rb = fx.with_bound_rule(
        kw["protocol"],
        kw["rule_bytes"],
        "alternate_location",
        fx.canonical_json_bytes(alt_doc),
    )
    kw2 = dict(kw, protocol=protocol, rule_bytes=rb)
    comp_kw = {
        k: kw2[k]
        for k in (
            "pdb_id",
            "accession",
            "assembly_id",
            "receptor_id",
            "protocol",
            "rule_bytes",
            "component_classes",
            "control_comp_id",
            "control_label_asym_id",
        )
    }
    kw2["component_candidate"] = decide_components(directory, **comp_kw).record
    decided = decide_residues(directory, **kw2)
    assert decided.status == "decided"
    selected = [
        row for row in decided.record["alternate_conformer_decisions"]
        if row["residue"] == "TYR"
    ][0]
    assert selected["selection"] == "selected"
    assert selected["selected_altloc"] == "A"
    assert replay_residue_decisions(directory, **kw2, candidate=decided.record) == decided


@pytest.mark.parametrize("case", ["unsorted", "chain_conflict", "cofactor_on_chain"])
def test_semantic_guards_reject_schema_valid_inconsistent_records(tmp_path, case):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.default_inputs(directory)
    result = decide_residues(directory, **kw)
    record = copy.deepcopy(result.record)
    if case == "unsorted":
        rows = record["protonation_assignments"]
        rows[0], rows[-1] = rows[-1], rows[0]
        expected_fragment = "strictly increasing"
    elif case == "chain_conflict":
        record["protonation_assignments"].append(
            dict(record["protonation_assignments"][0], auth_seq_num=9999)
        )
        record["status"] = "blocked"
        record["reason_codes"] = ["residue_rule_invalid"]
        expected_fragment = "conflicting residue auth_seq_num"
    else:
        record["cofactor_templates"] = [
            {
                "comp_id": "COF",
                "label_asym_id": "A",
                "auth_asym_id": "K",
                "auth_seq_num": 301,
                "ins_code": "",
                "decision": "templated",
                "template": "COF-T",
                "rule": None,
            }
        ]
        expected_fragment = "conflicts with a retained protein chain"
    assert list(VALIDATOR.iter_errors(record)) == []
    problems = residue_decision_problems(record)
    assert problems
    if expected_fragment is not None:
        assert any(expected_fragment in detail for detail in problems)
    with pytest.raises(InputError):
        replay_residue_decisions(directory, **kw, candidate=record)
