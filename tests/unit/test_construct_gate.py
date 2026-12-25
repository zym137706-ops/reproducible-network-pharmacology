"""G10 construct risks are separate from identity, contact and geometry checks."""

import pytest
from test_g10_hardening import _local_inputs, _rewrite_evidence
from test_receptor_review import evidence_document, prepare

from rnp.errors import InputError
from rnp.receptors.quality import verify_local
from rnp.receptors.review import _validate_evidence
from rnp.receptors.uniprot import functional_changes


def test_functional_substitutions_and_uncertain_isoform():
    entry = {
        "features": [
            {"type": "Active site", "location": {"start": {"value": 404}, "end": {"value": 404}}},
            {"type": "Binding site", "location": {"start": {"value": 30}, "end": {"value": 32}}},
            {"type": "Helix", "location": {"start": {"value": 336}, "end": {"value": 339}}},
        ]
    }
    changes = [{"uniprot_position": n} for n in (404, 31, 336)]
    assert functional_changes(entry, changes, False) == ([31, 404], False)
    assert functional_changes(entry, changes, True) == ([], True)
    entry["features"][0]["location"]["start"]["modifier"] = "UNKNOWN"
    assert functional_changes(entry, changes, False) == ([31], True)


def test_construct_gate_does_not_confuse_geometry_with_conflict_review(tmp_path, monkeypatch):
    _, root, path, row = prepare(tmp_path, monkeypatch)
    record, mapping, frozen = _local_inputs(root)
    construct = record["construct_review"]
    construct["conflict_count"] = 1
    assert verify_local(record, mapping, row, frozen)["status"] == "passed"
    with pytest.raises(InputError, match="sequence_conflict_assessment"):
        _validate_evidence(row, "case", path, None, conflict=True)
    for text in ("TODO", evidence_document(row)["site_assessment"]):
        _rewrite_evidence(path, row, evidence_document(row, sequence_conflict_assessment=text))
        with pytest.raises(InputError):
            _validate_evidence(row, "case", path, None, conflict=True)
    _rewrite_evidence(
        path,
        row,
        evidence_document(
            row,
            sequence_conflict_assessment="Residue 8 lies outside the declared site.",
        ),
    )
    _validate_evidence(row, "case", path, None, conflict=True)
    construct["functional_substitutions"] = [404]
    result = verify_local(record, mapping, row, frozen)
    assert result["status"] == "blocked"
    assert "substitution at functional UniProt position 404" in result["findings"]
    construct["functional_substitutions"] = []
    construct["unresolved"] = ["ambiguous or disputed reference alignment"]
    assert verify_local(record, mapping, row, frozen)["geometry_status"] == "not_run"
    construct["unresolved"] = []
    mapping["4"]["relation"] = "substitution"
    assert verify_local(record, mapping, row, frozen)["status"] == "blocked"


@pytest.mark.parametrize("kind,count", [("conflict", 0), ("engineered mutation", 1)])
def test_frozen_annotation_class_survives_assessment(tmp_path, kind, count):
    from dataclasses import replace

    from test_receptors_assess import SUB, record_for

    sp = replace(SUB, rcsb_mutation_count=count, typed_diffs=(("ALA", "GLY", 6, 6, kind),))
    record = record_for(tmp_path, sp)
    assert record["alignment"]["substitution_count"] == 1
    assert record["checks"]["mutation_count"] == "consistent"
    assert record["declarations"][0]["mutation_count"] == count
    facts = record["construct_review"]
    assert facts["conflict_count"] == 1 - count
    assert facts["differences"][0]["entity_seq_id"] == 6
    assert facts["differences"][0]["uniprot_position"] == 6
    assert not facts["unresolved"]
