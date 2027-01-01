"""Schema and offline rejection gates, independent of optional chemistry packages."""

import copy

import pytest
from test_dock_receptor_mapping_schemas import mapping_sample_document

from rnp.config import validate_document
from rnp.docking._receptor_links import MAPPING, REPORT, STAGES, SUMMARY
from rnp.errors import ConfigError


def summary():
    mapping = mapping_sample_document()
    return {
        **{
            key: mapping[key]
            for key in ("schema_version", "receptor_id", "assembly_id", "protocol_id", "outputs")
        },
        "status": "prepared",
        "reason_codes": [],
        "record_sha256": {key: "a" * 64 for key in STAGES},
        "rule_hashes": [mapping["receptor_template_rule"]],
        "template_sha256": "b" * 64,
        "declared_chains_sha256": "c" * 64,
    }


@pytest.mark.parametrize("kind", STAGES)
def test_prepared_requires_every_record_digest(kind):
    value = summary()
    validate_document(value, SUMMARY, "summary")
    for invalid in (None, "bad", True):
        value["record_sha256"][kind] = invalid
        with pytest.raises(ConfigError):
            validate_document(value, SUMMARY, "summary")


def test_blocked_summary_requires_reasons_and_no_output():
    value = summary()
    value["status"] = "blocked"
    value["reason_codes"] = ["preparation_failed"]
    for key in (MAPPING, REPORT):
        value["record_sha256"][key] = None
    with pytest.raises(ConfigError):
        validate_document(value, SUMMARY, "summary")
    value["outputs"] = dict.fromkeys(value["outputs"])
    validate_document(value, SUMMARY, "summary")
    partial = copy.deepcopy(value)
    partial["record_sha256"][REPORT] = "a" * 64
    with pytest.raises(ConfigError):
        validate_document(partial, SUMMARY, "summary")
    for codes in ([], ["unknown"], ["preparation_failed"] * 2):
        with pytest.raises(ConfigError):
            validate_document(dict(value, reason_codes=codes), SUMMARY, "summary")


@pytest.mark.parametrize("field", list(summary()))
def test_summary_is_closed_and_all_fields_are_required(field):
    value = summary()
    bad = copy.deepcopy(value)
    bad.pop(field)
    with pytest.raises(ConfigError):
        validate_document(bad, SUMMARY, "summary")
    with pytest.raises(ConfigError):
        validate_document(dict(value, unexpected=True), SUMMARY, "summary")
